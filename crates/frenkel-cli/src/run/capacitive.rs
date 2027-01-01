//! `[capacitive]` of `frenkel-cli run`: each segment is one call of
//! `frenkel::compliance` (`discharge_with` or `discharge_spot_with`, then the
//! `continue_*` forms); this module only reads the section, joins the
//! segments and sums their accounts.

use std::borrow::Cow;

use frenkel::compliance::{
    continue_discharge_spot_with, continue_discharge_with, discharge_spot_with, discharge_with,
    governing_limit, stop_index, CoupledDischarge, CoupledState, GoverningLimit, StopCriterion,
    ANALYTIC_REGRESSION_ONLY, MODEL_PREDICTION,
};
use frenkel::conduction::post_breakdown::{BarrierTable, PathBarrierSpot};
use frenkel::growth::{GrowthLaw, SpotHeating, Trajectory, ValidityLimits};
use frenkel::parameter::Parameter;
use frenkel::stress::capacitive::{CapacitiveSource, Recharge, CAPACITANCE_UNIT, INDUCTANCE_UNIT};

use super::reported_user;
use crate::error::CliError;
use crate::input::{CapacitiveSection, Number, RechargeSection};
use crate::output::{
    CapacitiveEnergy, CapacitiveLimit, CapacitiveSegment, CapacitiveState, CapacitiveSummary,
    Column, ReportedParameter,
};

/// What the section adds to the report: summary, parameters, CSV columns.
type CapacitiveOutput = (
    CapacitiveSummary,
    Vec<ReportedParameter>,
    Vec<(Cow<'static, str>, Column)>,
);

fn invalid(key: &str, e: impl std::fmt::Display) -> CliError {
    CliError::Invalid(format!("{key}: {e}"))
}

fn recharge_branch(
    reported: &mut Vec<ReportedParameter>,
    key: &str,
    r: Option<RechargeSection>,
) -> Result<Option<Recharge>, CliError> {
    r.map(|r| {
        let v = reported_user(reported, &format!("{key}.v_supply_v"), r.v_supply_v, "V")?;
        let res = reported_user(
            reported,
            &format!("{key}.r_charge_ohm"),
            r.r_charge_ohm,
            "ohm",
        )?;
        Recharge::new(v, res).map_err(|e| invalid(key, e))
    })
    .transpose()
}

/// Runs every segment of `[capacitive]`.
pub(super) fn run_capacitive(s: &CapacitiveSection) -> Result<CapacitiveOutput, CliError> {
    let mut reported = Vec::new();
    let mut user = |key: &str, n: Number, unit: &'static str| {
        reported_user(&mut reported, &format!("capacitive.{key}"), n, unit)
    };
    let c = user("c_f", s.c_f, CAPACITANCE_UNIT)?;
    let v0 = user("v0_v", s.v0_v, "V")?;
    let r = user("r_series_ohm", s.r_series_ohm, "ohm")?;
    let l = match s.l_series_h {
        Some(n) => user("l_series_h", n, INDUCTANCE_UNIT)?,
        None => Parameter::assumed(0.0, INDUCTANCE_UNIT),
    };
    let g0 = user("g_initial_s", s.g_initial_s, "S")?.value();
    let g_p = match s.g_parallel_s {
        Some(n) => user("g_parallel_s", n, "S")?.value(),
        None => 0.0,
    };
    let t_ox = user("t_ox_m", s.t_ox_m, "m")?.value();
    let d0 = user("d0_m2_s", s.d0_m2_s, "m^2/s")?;
    let e_a = user("e_a_j", s.e_a_j, "J")?;
    let f1 = user("f1", s.f1, "1")?;
    let t0 = user("temperature_k", s.temperature_k, "K")?.value();
    let r_th = user("r_th_k_w", s.r_th_k_w, "K/W")?.value();
    let f2 = user("f2", s.f2, "1")?;
    let t_obs = user("t_obs_s", s.t_obs_s, "s")?.value();
    let stop_eps = user("stop_eps", s.stop_eps, "1")?.value();
    let t_warn = user("t_warn_k", s.t_warn_k, "K")?.value();
    let i_runaway = user("i_runaway_a", s.i_runaway_a, "A")?.value();
    let max_radius = user("max_radius_m", s.max_radius_m, "m")?.value();
    let dt = user("dt_s", s.dt_s, "s")?.value();

    let law = GrowthLaw::new(d0, e_a, f1, t_ox).map_err(|e| invalid("capacitive growth law", e))?;
    let heating = SpotHeating::new(t0, r_th, f2).map_err(|e| invalid("capacitive heating", e))?;
    let limits = ValidityLimits::new(t_warn, i_runaway, max_radius)
        .map_err(|e| invalid("capacitive validity limits", e))?;
    let stop = StopCriterion::new(t_obs, stop_eps).map_err(|e| invalid("capacitive stop", e))?;

    let barrier = match &s.barrier {
        Some(b) => {
            let table =
                BarrierTable::new(b.points.clone(), b.provenance.clone(), b.rel_uncertainty)
                    .map_err(|e| invalid("capacitive.barrier", e))?;
            for (i, &(v, a)) in b.points.iter().enumerate() {
                for (name, x, unit) in [("voltage_v", v, "V"), ("current_a", a, "A")] {
                    let key = format!("capacitive.barrier.points[{i}].{name}");
                    let n = Number {
                        value: x,
                        uncertainty: None,
                    };
                    reported_user(&mut reported, &key, n, unit)?;
                }
            }
            let n = Number {
                value: b.rel_uncertainty,
                uncertainty: None,
            };
            reported_user(&mut reported, "capacitive.barrier.rel_uncertainty", n, "1")?;
            Some(table)
        }
        None => None,
    };
    // The spot variants only when there is something for them to add.
    let use_spot = barrier.is_some() || s.g_parallel_s.is_some();
    let path = |g: f64, barrier| {
        PathBarrierSpot::new(1.0 / g, barrier).map_err(|e| invalid("capacitive.g_initial_s", e))
    };
    let source = |v: Parameter, recharge| {
        CapacitiveSource::new(c, v, r, l, recharge).map_err(|e| invalid("[capacitive] source", e))
    };

    // The first segment, from a freshly charged source.
    let run = |k: usize, e: frenkel::compliance::CoupledError| {
        CliError::Run(format!("[capacitive] segment {k}: {e}"))
    };
    let steps_of = |n: u64| {
        usize::try_from(n).map_err(|_| CliError::Invalid("capacitive: steps is too large".into()))
    };
    let first_recharge = recharge_branch(&mut reported, "capacitive.recharge", s.recharge)?;
    let first_source = source(v0, first_recharge)?;
    let rate = |t, v| law.alpha(t, v);
    let steps = steps_of(s.steps)?;
    // One spot holds the table for every segment: a continuation reads the
    // table of its spot only, its path being that of `start`.
    let spot = use_spot.then(|| path(g0, barrier)).transpose()?;
    let first = match &spot {
        Some(spot) => {
            discharge_spot_with(&first_source, rate, &heating, spot, g_p, dt, steps, &limits)
        }
        None => discharge_with(&first_source, rate, &heating, g0, dt, steps, &limits),
    }
    .map_err(|e| run(0, e))?;

    let mut segments: Vec<CoupledDischarge> = vec![first];
    let mut reset_work = vec![0.0];
    // The same work as signed storage terms, for the cumulative account: a
    // rounded per-boundary difference can already have lost the small part.
    let mut reset_terms = Vec::new();
    for (i, p) in s.pulses.iter().enumerate() {
        let key = format!("capacitive.pulses[{i}]");
        let prev = segments.last().expect("the first segment");
        let pause = match p.pause_s {
            Some(n) => reported_user(&mut reported, &format!("{key}.pause_s"), n, "s")?.value(),
            None => 0.0,
        };
        let reset_to = match p.v0_v {
            Some(n) => Some(reported_user(&mut reported, &format!("{key}.v0_v"), n, "V")?.value()),
            None => None,
        };
        let start: CoupledState = match reset_to {
            Some(v) => prev.end.recharged(v, pause),
            None => prev.end.after_pause(pause),
        }
        .map_err(|e| invalid(&key, e))?;
        let dt = match p.dt_s {
            Some(n) => reported_user(&mut reported, &format!("{key}.dt_s"), n, "s")?.value(),
            None => dt,
        };
        let recharge = recharge_branch(&mut reported, &format!("{key}.recharge"), p.recharge)?;
        // A continued segment reads the voltage of `start`, not `V0`.
        let src = source(v0, recharge)?;
        let steps = steps_of(p.steps)?;
        let next = match &spot {
            Some(spot) => {
                // `1 / start.g_bd` is checked as for a fresh spot; the table
                // stays in `spot`.
                path(start.g_bd, None)?;
                continue_discharge_spot_with(
                    &start, &src, rate, &heating, spot, g_p, dt, steps, &limits,
                )
            }
            None => continue_discharge_with(&start, &src, rate, &heating, dt, steps, &limits),
        }
        .map_err(|e| run(i + 1, e))?;
        // The capacitor storage the voltage reset added (negative if it
        // removed some); zero when the voltage is carried over. The inductor
        // energy is unchanged and left out: in a difference of total stored
        // energies it can round the reset away.
        let (before, after) = (prev.end.cap_voltage, start.cap_voltage);
        reset_work.push(0.5 * c.value() * (after - before) * (after + before));
        reset_terms.extend(storage_terms(c.value(), after));
        reset_terms.extend(storage_terms(c.value(), before).map(|x| -x));
        segments.push(next);
    }

    let summary = summarise(s, &segments, &reset_work, &reset_terms, &stop)?;
    let columns = columns(&segments);
    refuse_non_finite(&summary, &columns)?;
    Ok((summary, reported, columns))
}

/// Refuses a result that a finite input drove out of `f64` range: the report
/// holds finite numbers only, and JSON would write any other as `null`.
fn refuse_non_finite(
    summary: &CapacitiveSummary,
    columns: &[(Cow<'static, str>, Column)],
) -> Result<(), CliError> {
    let refuse = |field: &str| {
        Err(CliError::Run(format!(
            "[capacitive] {field}: the result is not a finite number"
        )))
    };
    // Absent optional fields are skipped, so a `null` is a non-finite number.
    let json = serde_json::to_value(summary)
        .map_err(|e| CliError::Run(format!("[capacitive] summary: {e}")))?;
    if let Some(field) = first_null(&json, "capacitive") {
        return refuse(&field);
    }
    for (name, column) in columns {
        if matches!(column, Column::Float(v) if v.iter().any(|x| !x.is_finite())) {
            return refuse(&format!("samples.csv column {name}"));
        }
    }
    Ok(())
}

/// The path of the first `null` in `v`.
fn first_null(v: &serde_json::Value, path: &str) -> Option<String> {
    use serde_json::Value;
    match v {
        Value::Null => Some(path.to_owned()),
        Value::Array(a) => a
            .iter()
            .enumerate()
            .find_map(|(i, x)| first_null(x, &format!("{path}[{i}]"))),
        Value::Object(o) => o
            .iter()
            .find_map(|(k, x)| first_null(x, &format!("{path}.{k}"))),
        _ => None,
    }
}

fn peak_temperature(t: &Trajectory) -> f64 {
    t.samples.iter().map(|x| x.t_spot).fold(0.0, f64::max)
}

/// The sum of `values` to within an ulp of the exact result, by the
/// error-free partials of Shewchuk (Discrete Comput. Geom. 18, 305, 1997):
/// large terms that cancel do not round away a small one, nor turn its sign.
/// A non-finite term or an overflow gives a non-finite result.
fn exact_sum(values: impl IntoIterator<Item = f64>) -> f64 {
    let mut partials: Vec<f64> = Vec::new();
    for mut x in values {
        let mut kept = 0;
        for j in 0..partials.len() {
            let mut y = partials[j];
            if x.abs() < y.abs() {
                std::mem::swap(&mut x, &mut y);
            }
            let hi = x + y;
            let lo = y - (hi - x);
            if lo != 0.0 {
                partials[kept] = lo;
                kept += 1;
            }
            x = hi;
        }
        partials.truncate(kept);
        partials.push(x);
    }
    partials.iter().sum()
}

/// `C v^2 / 2` as terms for [`exact_sum`]: the rounded products and their
/// fused-multiply-add rounding errors, so that the difference of two nearly
/// equal or very unequal storage energies survives.
fn storage_terms(c: f64, v: f64) -> [f64; 3] {
    let half = 0.5 * c;
    let square = v * v;
    let square_error = v.mul_add(v, -square);
    let product = half * square;
    [product, half.mul_add(square, -product), half * square_error]
}

/// The joined history and the cumulative account.
fn summarise(
    s: &CapacitiveSection,
    segments: &[CoupledDischarge],
    reset_work: &[f64],
    reset_terms: &[f64],
    stop: &StopCriterion,
) -> Result<CapacitiveSummary, CliError> {
    let history = Trajectory {
        samples: segments
            .iter()
            .flat_map(|d| d.trajectory.samples.iter().copied())
            .collect(),
    };
    let stopped = stop_index(&history, stop)
        .map_err(|e| CliError::Run(format!("[capacitive] stop: {e}")))?
        .map(|k| history.samples[k]);
    let sum = |f: fn(&CoupledDischarge) -> f64| exact_sum(segments.iter().map(f));
    let max = |f: fn(&CoupledDischarge) -> f64| segments.iter().map(f).fold(0.0, f64::max);
    let first = &segments[0];
    let last = &segments[segments.len() - 1];
    let mut energy = CapacitiveEnergy {
        initial: first.initial_energy,
        supplied: sum(|d| d.supplied_energy),
        reset_work: exact_sum(reset_terms.iter().copied()),
        delivered: sum(|d| d.delivered_energy),
        series_loss: sum(|d| d.series_dissipation),
        charge_loss: sum(|d| d.charge_dissipation),
        final_capacitor: last.remaining_energy,
        final_inductor: last.inductor_energy,
        residual: 0.0,
    };
    // One sum over every term, not over the rounded totals above.
    let spent = segments.iter().flat_map(|d| {
        [
            d.delivered_energy,
            d.series_dissipation,
            d.charge_dissipation,
        ]
    });
    energy.residual = exact_sum(
        [energy.initial]
            .into_iter()
            .chain(segments.iter().map(|d| d.supplied_energy))
            .chain(reset_terms.iter().copied())
            .chain(spent.map(|x| -x))
            .chain([-energy.final_capacitor, -energy.final_inductor]),
    );
    // `governing_limit` is undefined without a series resistance, or without
    // growth at the first sample: it is then left out.
    let r = s.r_series_ohm.value;
    let alpha = history.samples[0].alpha;
    let limit = if r > 0.0 && alpha > 0.0 {
        let g = governing_limit(r, s.c_f.value, alpha)
            .map_err(|e| CliError::Run(format!("[capacitive] governing_limit: {e}")))?;
        Some(CapacitiveLimit {
            tau_c: g.tau_c,
            tau_growth: g.tau_growth,
            ratio: g.ratio,
            governing: match g.governing {
                GoverningLimit::StoredEnergy => "stored_energy",
                GoverningLimit::CurrentLimit => "current_limit",
            }
            .to_owned(),
        })
    } else {
        None
    };
    let end = last.end;
    Ok(CapacitiveSummary {
        label: MODEL_PREDICTION.to_owned(),
        validation: ANALYTIC_REGRESSION_ONLY.to_owned(),
        barrier_provenance: s.barrier.as_ref().map(|b| b.provenance.clone()),
        segments: segments
            .iter()
            .zip(reset_work)
            .map(|(d, &reset_work)| CapacitiveSegment {
                start_time: d.start.t,
                end_time: d.end.t,
                steps: (d.trajectory.samples.len() - 1) as u64,
                reset_work,
                initial_energy: d.initial_energy,
                supplied: d.supplied_energy,
                delivered: d.delivered_energy,
                series_loss: d.series_dissipation,
                charge_loss: d.charge_dissipation,
                remaining: d.remaining_energy,
                inductor: d.inductor_energy,
                energy_residual: d.energy_residual(),
                peak_current: d.peak_current,
                peak_path_current: d.peak_path_current,
                peak_temperature: peak_temperature(&d.trajectory),
            })
            .collect(),
        final_state: CapacitiveState {
            time: end.t,
            conductance: end.g_bd,
            resistance: 1.0 / end.g_bd,
            capacitor_voltage: end.cap_voltage,
            inductor_current: end.inductor_current,
        },
        peak_current: max(|d| d.peak_current),
        peak_path_current: max(|d| d.peak_path_current),
        peak_temperature: peak_temperature(&history),
        continuity_residual: max(|d| d.continuity_residual),
        stopped: stopped.is_some(),
        t_stop: stopped.map(|x| x.t),
        final_spot_resistance: stopped.map(|x| 1.0 / x.g_bd),
        governing_limit: limit,
        energy,
        out_of_range: history.samples.iter().any(|x| x.flags.any()),
    })
}

/// The time series: every sample of every segment, so a boundary appears
/// twice (the end of one segment and the start of the next).
fn columns(segments: &[CoupledDischarge]) -> Vec<(Cow<'static, str>, Column)> {
    let samples = || segments.iter().flat_map(|d| d.trajectory.samples.iter());
    let float = |v: Vec<f64>| Column::Float(v);
    let joined = |f: fn(&CoupledDischarge) -> &Vec<f64>| {
        float(segments.iter().flat_map(|d| f(d).iter().copied()).collect())
    };
    vec![
        (
            "segment".into(),
            Column::OptionalIndex(
                segments
                    .iter()
                    .enumerate()
                    .flat_map(|(k, d)| d.trajectory.samples.iter().map(move |_| Some(k)))
                    .collect(),
            ),
        ),
        ("t".into(), float(samples().map(|x| x.t).collect())),
        ("v_cap".into(), joined(|d| &d.cap_voltage)),
        ("i_loop".into(), joined(|d| &d.source_current)),
        ("i_path".into(), joined(|d| &d.path_current)),
        ("g_bd".into(), float(samples().map(|x| x.g_bd).collect())),
        (
            "v_spot".into(),
            float(samples().map(|x| x.v_spot).collect()),
        ),
        (
            "t_spot".into(),
            float(samples().map(|x| x.t_spot).collect()),
        ),
        ("alpha".into(), float(samples().map(|x| x.alpha).collect())),
        (
            "out_of_range".into(),
            Column::Flag(samples().map(|x| x.flags.any()).collect()),
        ),
    ]
}

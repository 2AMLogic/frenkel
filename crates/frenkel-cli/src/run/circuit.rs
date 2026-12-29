//! The `[circuit]` section and the `closed_loop` stress of `frenkel-cli run`.
//!
//! [`run_circuit`] grows one spot in column (0, 0) of the lattice through
//! the series resistance or the current limit of `[circuit]`, and reports its
//! regime class and its final spot at the stop; with `ensemble_samples`, it
//! grows the spots of a seeded ensemble on the breakdown paths of a
//! percolation run instead, and reports their quantiles and the read-out of
//! the median member. [`run_loop`] runs `stress.mode = "closed_loop"`: per
//! sample, pulse, read the current of the `[circuit]` stack and spot, then
//! stop, repeat or step the voltage.
//!
//! Both read the stack of `[circuit]` through [`ReadStack`], built once from
//! the numbers of the section, so the two cannot disagree about it. Each
//! runner returns what the section adds to the report: its summary, the
//! parameters it reports and, for the loop, its CSV columns.
//! [`super::execute`] collects them. Nothing here is a public path of the
//! crate.

use std::borrow::Cow;

use frenkel::compliance::{
    final_spot, read_out, summarise, EnsembleMember, FinalSpot, StackCircuit, StopCriterion,
    DEFAULT_QUANTILES,
};
use frenkel::conduction::qpc::{BranchThreshold, QuantumPointContact, SpotBranch};
use frenkel::conduction::stack::{Drive, SeriesCircuit, Spot, SpotModel, StackIv, StackState};
use frenkel::conduction::ConductionLayer;
use frenkel::fields::Layer;
use frenkel::growth::{classify, GrowthLaw, Regime, RegimeCriteria, SpotHeating, ValidityLimits};
use frenkel::integrator::{self, Problem};
use frenkel::lattice::Lattice;
use frenkel::parameter::{Parameter, Source};
use frenkel::percolation;
use frenkel::rng::run_samples;
use frenkel::stress::closed_loop::{
    delivered_energy, run_closed_loop, summarise as summarise_loop, LoopConfig, LoopError,
    LoopOutcome, Termination,
};
use frenkel::stress::schedule::{Schedule, ScheduledStress, Segment, Terminal};

use super::{build_law, reported_user};
use crate::error::CliError;
use crate::input::{
    CircuitSection, CircuitSpotLaw, IntegratorSection, Number, RateLawSection, StressSection,
};
use crate::output::{
    CircuitSummary, ClosedLoopSummary, Column, EnsembleSummary, Quantile, ReadOut, ReadOutPoint,
    ReportedParameter,
};

/// A grown spot: its regime class, its final spot and whether a validity flag was set.
type Grown = (frenkel::growth::Classification, Option<FinalSpot>, bool);

/// A user number with a name under `circuit.`, reported as a user parameter.
fn get_opt(
    n: Option<Number>,
    key: &str,
    reported: &mut Vec<ReportedParameter>,
) -> Result<f64, CliError> {
    let n = n.expect("checked by the caller");
    let unit = if key.starts_with("read_voltage") {
        "V"
    } else {
        "1"
    };
    reported_user(reported, &format!("circuit.{key}"), n, unit).map(|p| p.value())
}

/// Runs `count` seeded spots of `[circuit]`, one per sample of the M1
/// percolation run `seed`: sample `i` grows the spot on that sample's
/// breakdown path. The only thing that differs between members is that path
/// (`frenkel::compliance`, "Ensembles"). Members are returned in sample
/// order by `frenkel::rng::run_samples` and reduced sequentially, so the
/// summary is identical on any thread count.
fn run_ensemble<G>(
    lattice: &Lattice,
    rule: crate::input::NeighbourRule,
    seed: u64,
    count: u64,
    grow: &G,
    stack: &StackIv,
    read_voltages: Option<[f64; 2]>,
) -> Result<EnsembleSummary, CliError>
where
    G: Fn(&[u32]) -> Result<Grown, CliError> + Sync,
{
    let results = frenkel::rng::run_samples(0, count, |i| {
        let sample = percolation::run_sample(lattice, rule.to_library(), seed, i);
        grow(&sample.path).map(|(class, spot, _)| (sample.path, class, spot))
    })
    .map_err(|e| CliError::Invalid(format!("circuit.ensemble_samples: {e}")))?;
    let mut paths = Vec::with_capacity(results.len());
    let mut members = Vec::with_capacity(results.len());
    for r in results {
        let (path, class, spot) = r?;
        paths.push(path);
        members.push(EnsembleMember {
            regime: class.regime,
            spot,
        });
    }
    let s = summarise(&members, &DEFAULT_QUANTILES)
        .map_err(|e| CliError::Run(format!("[circuit] ensemble: {e}")))?;
    let read = match (read_voltages, s.median_member) {
        (Some(v), Some(i)) => {
            let spot = members[i].spot.expect("the median member stopped");
            let pts = read_out(stack, &[], &paths[i], spot.g_bd, &v)
                .map_err(|e| CliError::Run(format!("[circuit] read-out: {e}")))?;
            let point = |bias: f64, p: &frenkel::conduction::stack::IvPoint| ReadOutPoint {
                voltage: bias,
                total_current: p.i_total,
                spot_current: p.i_spot,
                spot_voltage: p.v_c,
                branch: p.branch.map(|b| {
                    match b {
                        SpotBranch::Qpc => "qpc",
                        SpotBranch::Ohmic => "ohmic",
                    }
                    .to_owned()
                }),
            };
            Some(ReadOut {
                member: i as u64,
                low: point(v[0], &pts[0]),
                high: point(v[1], &pts[1]),
            })
        }
        _ => None,
    };
    Ok(EnsembleSummary {
        seed,
        runs: s.runs as u64,
        stopped: s.stopped as u64,
        quantiles: s
            .resistance_quantiles
            .iter()
            .map(|&(p, r)| Quantile { p, resistance: r })
            .collect(),
        fraction_stable_soft: s.fraction_soft,
        fraction_progressive: s.fraction_progressive,
        fraction_hard: s.fraction_hard,
        read_out: read,
    })
}

/// The conduction model of a `[circuit]`: its film, series resistor and
/// spot contact, as the numbers the section gives. Built once for the spot
/// growth of `[circuit]` and for the read current of a `closed_loop` stress,
/// so the two cannot disagree about the stack.
#[derive(Debug, Clone, Copy)]
struct ReadStack {
    temperature: f64,
    eps_r: f64,
    barrier_offset: f64,
    mass_ratio: f64,
    series_resistance: f64,
    spot_law: CircuitSpotLaw,
    qpc_modes: Option<f64>,
    qpc_phi: f64,
    qpc_alpha: f64,
    branch_cutoff: f64,
}

impl ReadStack {
    /// The stack on `lattice`. The film carries no conduction mechanism of
    /// its own, as in `[circuit]`: current flows through the spot.
    fn build(&self, lattice: Lattice) -> Result<StackIv, CliError> {
        let assumed = |v: f64, u: &'static str| Parameter::assumed(v, u);
        let invalid = |what: &str, e: &dyn std::fmt::Display| {
            CliError::Invalid(format!("[circuit] {what}: {e}"))
        };
        let film = ConductionLayer::from_ev(
            Layer::new(lattice.thickness().value(), self.eps_r),
            self.barrier_offset,
            Source::Assumed,
            self.mass_ratio,
            Source::Assumed,
        )
        .map_err(|e| invalid("film", &e))?;
        let circuit = SeriesCircuit::new(assumed(self.series_resistance, "ohm"), assumed(0.0, "S"))
            .map_err(|e| invalid("series_resistance", &e))?;
        let qpc = QuantumPointContact::new(
            // The coupled contact derives its mode count and ignores this argument.
            assumed(self.qpc_modes.unwrap_or(1.0), "1"),
            assumed(self.qpc_phi, "J"),
            assumed(self.qpc_alpha, "1/J"),
        )
        .map_err(|e| invalid("qpc", &e))?;
        let threshold = BranchThreshold::new(assumed(self.branch_cutoff, "1"))
            .map_err(|e| invalid("branch_cutoff", &e))?;
        let model = match self.spot_law {
            CircuitSpotLaw::Fixed => SpotModel::new(qpc, threshold),
            CircuitSpotLaw::Coupled => SpotModel::coupled(qpc, threshold),
        };
        Ok(
            StackIv::new(vec![film], lattice, Vec::new(), self.temperature, circuit)
                .map_err(|e| invalid("stack", &e))?
                .with_spot_model(model),
        )
    }
}

/// Runs `[circuit]`: grows a spot in column (0, 0) of the lattice through the
/// source resistance or current limit, and reports it at the stop.
///
/// The film has no pre-breakdown channel and no defects other than the
/// spot's own column, so the resistance is the spot's alone.
pub(super) fn run_circuit(
    c: &CircuitSection,
    lattice: Lattice,
    rule: crate::input::NeighbourRule,
) -> Result<(CircuitSummary, Vec<ReportedParameter>), CliError> {
    let mut reported = Vec::new();
    let mut get = |key: &str| -> Result<f64, CliError> {
        let (_, unit, _, n) = c
            .entries()
            .into_iter()
            .find(|e| e.0 == key)
            .expect("a key of the section");
        let n = n.expect("checked by Input::parse");
        reported_user(&mut reported, &format!("circuit.{key}"), n, unit).map(|p| p.value())
    };
    let voltage = get("voltage")?;
    let temperature = get("temperature")?;
    let eps_r = get("eps_r")?;
    let barrier = get("barrier_offset")?;
    let mass = get("mass_ratio")?;
    let (d0, e_a, f1) = (get("D0")?, get("E_a")?, get("f1")?);
    let (r_th, f2) = (get("r_th")?, get("f2")?);
    let (modes, phi, alpha, cutoff) = (
        c.qpc_modes.map(|_| get("qpc_modes")).transpose()?,
        get("qpc_phi")?,
        get("qpc_alpha")?,
        get("branch_cutoff")?,
    );
    let (g0, dt) = (get("g_initial")?, get("dt")?);
    let (t_obs, stop_eps) = (get("t_obs")?, get("stop_eps")?);
    let (i_fail, hard_fraction) = (get("i_fail")?, get("hard_fraction")?);
    let (t_warn, i_runaway, max_radius) = (get("t_warn")?, get("i_runaway")?, get("max_radius")?);
    let r_s = if c.series_resistance.is_some() {
        get("series_resistance")?
    } else {
        0.0
    };
    let compliance = if c.compliance_current.is_some() {
        Some(get("compliance_current")?)
    } else {
        None
    };
    let steps = usize::try_from(c.steps.expect("checked by Input::parse"))
        .map_err(|_| CliError::Invalid("circuit.steps is too large".into()))?;
    let read_voltages = match (c.read_voltage_low, c.read_voltage_high) {
        (Some(_), Some(_)) => Some([
            get_opt(c.read_voltage_low, "read_voltage_low", &mut reported)?,
            get_opt(c.read_voltage_high, "read_voltage_high", &mut reported)?,
        ]),
        _ => None,
    };

    let assumed = |v: f64, u: &'static str| Parameter::assumed(v, u);
    let invalid =
        |what: &str, e: &dyn std::fmt::Display| CliError::Invalid(format!("[circuit] {what}: {e}"));
    let t_ox = lattice.thickness().value();
    let stack = ReadStack {
        temperature,
        eps_r,
        barrier_offset: barrier,
        mass_ratio: mass,
        series_resistance: r_s,
        spot_law: c.spot_law.unwrap_or_default(),
        qpc_modes: modes,
        qpc_phi: phi,
        qpc_alpha: alpha,
        branch_cutoff: cutoff,
    }
    .build(lattice)?;
    let (_, _, nz) = lattice.dims();
    let path: Vec<u32> = (0..nz)
        .map(|k| {
            lattice
                .index(0, 0, k)
                .expect("column (0, 0) is in the lattice")
        })
        .collect();
    let drive = match compliance {
        Some(i_target) => Drive::Current {
            i_target,
            v_max: voltage,
        },
        None => Drive::Voltage(voltage),
    };
    let law = GrowthLaw::new(
        assumed(d0, "m^2/s"),
        assumed(e_a, "J"),
        assumed(f1, "1"),
        t_ox,
    )
    .map_err(|e| invalid("growth law", &e))?;
    let heating = SpotHeating::new(temperature, r_th, assumed(f2, "1"))
        .map_err(|e| invalid("heating", &e))?;
    let limits = ValidityLimits::new(t_warn, i_runaway, max_radius)
        .map_err(|e| invalid("validity limits", &e))?;
    let run = |e: frenkel::growth::GrowthError| CliError::Run(format!("[circuit]: {e}"));
    let criteria = RegimeCriteria {
        i_fail,
        t_obs,
        hard_fraction,
        stall_eps: stop_eps,
    };
    let stop = StopCriterion::new(t_obs, stop_eps).map_err(|e| invalid("stop", &e))?;
    // One spot, grown on `path` through the circuit: its class and final spot.
    let grow = |path: &[u32]| -> Result<Grown, CliError> {
        let sc = StackCircuit::new(&stack, &[], path, drive);
        let traj = law
            .simulate(&heating, |g| sc.state(g), g0, dt, steps, &limits)
            .map_err(run)?;
        let class = classify(&traj, &criteria).map_err(|e| {
            CliError::Run(format!(
                "[circuit]: {e} (the run must last at least t_obs = {t_obs} s: raise steps or dt)"
            ))
        })?;
        let spot = final_spot(&traj, &stop, &sc).map_err(run)?;
        let flagged = traj.samples.iter().any(|s| s.flags.any());
        Ok((class, spot, flagged))
    };
    let (class, spot, out_of_range) = grow(&path)?;
    let ensemble = match (c.ensemble_samples, c.ensemble_seed) {
        (Some(count), Some(seed)) => Some(run_ensemble(
            &lattice,
            rule,
            seed,
            count,
            &grow,
            &stack,
            read_voltages,
        )?),
        _ => None,
    };
    let regime = match class.regime {
        Regime::StableSoft => "stable_soft",
        Regime::Progressive => "progressive",
        Regime::Hard => "hard",
    };
    let summary = CircuitSummary {
        spot_law: c.spot_law,
        drive: if compliance.is_some() {
            "compliance"
        } else {
            "voltage"
        }
        .to_owned(),
        series_resistance: r_s,
        compliance_current: compliance,
        regime: regime.to_owned(),
        t_fail: class.t_fail,
        stopped: spot.is_some(),
        t_stop: spot.map(|f| f.t_stop),
        final_spot_conductance: spot.map(|f| f.g_bd),
        final_spot_resistance: spot.map(|f| f.r_spot),
        final_spot_current: spot.map(|f| f.point.i_spot),
        final_spot_voltage: spot.map(|f| f.point.v_c),
        branch: spot.and_then(|f| f.branch()).map(|b| {
            match b {
                SpotBranch::Qpc => "qpc",
                SpotBranch::Ohmic => "ohmic",
            }
            .to_owned()
        }),
        steps: steps as u64,
        out_of_range,
        ensemble,
    };
    Ok((summary, reported))
}

/// What a `closed_loop` stress adds to the report: its summary, its
/// parameters and its CSV columns.
type LoopOutput = (
    ClosedLoopSummary,
    Vec<ReportedParameter>,
    Vec<(Cow<'static, str>, Column)>,
);

/// The input key a [`LoopError`] is about.
fn loop_error(e: &LoopError) -> CliError {
    match e {
        LoopError::CapZero => CliError::Invalid("stress.cap: must be at least 1".into()),
        LoopError::Parameter(name) => {
            CliError::Invalid(format!("stress.{name}: `{name}` is out of range"))
        }
        LoopError::VoltageCeiling { pulse } => CliError::Invalid(format!(
            "stress.v_max: pulse {pulse} would leave (0, v_max]: check stress.v_first, \
             stress.v_step and stress.cap"
        )),
        LoopError::ThresholdBelowBackground => CliError::Invalid(
            "stress.threshold: at or below the read current of the undamaged stack".into(),
        ),
        LoopError::Read(m) => CliError::Run(format!("[circuit] read current: {m}")),
        LoopError::Schedule(e) => CliError::Run(format!("stress: {e}")),
    }
}

/// Runs `stress.mode = "closed_loop"`: per sample, pulse, read the current of
/// the `[circuit]` stack and spot, then stop, repeat or step the voltage.
///
/// Samples run in parallel and are reduced in sample order, so the report is
/// the same on any thread count.
pub(super) fn run_loop(
    lattice: Lattice,
    rule: crate::input::NeighbourRule,
    r: &RateLawSection,
    s: &StressSection,
    i: &IntegratorSection,
    c: &CircuitSection,
) -> Result<LoopOutput, CliError> {
    let t_ox = lattice.thickness().value();
    let (law, mut reported) = build_law(r, t_ox)?;
    let given = "checked by Input::parse";
    let mut user = |key: &str, n: Option<Number>, unit: &'static str| -> Result<f64, CliError> {
        reported_user(&mut reported, key, n.expect(given), unit).map(|p| p.value())
    };
    let temperature = user("stress.temperature", s.temperature, "K")?;
    let on = user("stress.on", s.on, "s")?;
    let off = user("stress.off", s.off, "s")?;
    let v_first = user("stress.v_first", s.v_first, "V")?;
    let v_step = match s.v_step {
        Some(n) => user("stress.v_step", Some(n), "V")?,
        None => 0.0,
    };
    let v_max = user("stress.v_max", s.v_max, "V")?;
    let v_read = user("stress.v_read", s.v_read, "V")?;
    let threshold = user("stress.threshold", s.threshold, "A")?;
    let cap = s.cap.expect(given);
    let termination = match s.termination.as_deref() {
        Some("after_crossing") => Termination::AfterCrossing {
            delay: user("stress.delay", s.delay, "s")?,
        },
        _ => Termination::EndOfPulse,
    };
    let cfg = LoopConfig {
        on,
        off,
        v_first,
        v_step,
        v_max,
        v_read,
        threshold,
        cap,
        termination,
    };

    // The read current: the stack of `[circuit]` with the defects present and,
    // once they percolate, the spot at its initial conductance.
    let value = |key: &str| -> f64 {
        c.entries()
            .into_iter()
            .find(|e| e.0 == key)
            .and_then(|e| e.3)
            .expect(given)
            .value
    };
    let stack = ReadStack {
        temperature: value("temperature"),
        eps_r: value("eps_r"),
        barrier_offset: value("barrier_offset"),
        mass_ratio: value("mass_ratio"),
        series_resistance: c.series_resistance.map_or(0.0, |n| n.value),
        spot_law: c.spot_law.unwrap_or_default(),
        qpc_modes: c.qpc_modes.map(|n| n.value),
        qpc_phi: value("qpc_phi"),
        qpc_alpha: value("qpc_alpha"),
        branch_cutoff: value("branch_cutoff"),
    }
    .build(lattice)?;
    let g_spot = value("g_initial");
    fn state<'a>(defects: &'a [u32], spot: Option<&'a [u32]>, g_spot: f64) -> StackState<'a> {
        StackState {
            defects,
            spot: spot.map(|path| Spot { path, g_spot }),
        }
    }
    let read = |d: &[u32], sp: Option<&[u32]>, v: f64| {
        stack
            .at_stack_voltage(&state(d, sp, g_spot), v)
            .map(|pt| pt.i_total.abs())
            .map_err(|e| e.to_string())
    };
    // The terminal current at a pulse voltage, through the series resistor.
    let terminal = |d: &[u32], sp: Option<&[u32]>, v: f64| {
        stack
            .solve(&state(d, sp, g_spot), Drive::Voltage(v))
            .map(|pt| pt.i_total.abs())
            .map_err(|e| e.to_string())
    };

    // Refuse what the integrator would refuse before the samples run, so the
    // closure below cannot fail on it. The loop's own pulses are held
    // segments like this one; their values are checked, with the key named,
    // by `run_closed_loop`.
    let probe = Schedule::new(vec![held(1.0, 1.0)])
        .map_err(|e| CliError::Invalid(format!("stress: {e}")))?;
    let refused = |e: &dyn std::fmt::Display| CliError::Invalid(format!("stress: {e}"));
    ScheduledStress::new(&probe, t_ox, temperature)
        .map_err(|e| refused(&e))
        .and_then(|st| {
            Problem::new(lattice, rule.to_library(), law.as_ref(), &st)
                .map(|_| ())
                .map_err(|e| CliError::Run(format!("[integrator]: {e}")))
        })?;

    let first = i.first_sample.unwrap_or(0);
    let lib_rule = rule.to_library();
    let run_one = |sample: u32| -> Result<(LoopOutcome, f64), LoopError> {
        let run = |schedule: &Schedule| {
            let st = ScheduledStress::new(schedule, t_ox, temperature)
                .expect("the stress was checked before the run");
            let problem = Problem::new(lattice, lib_rule, law.as_ref(), &st)
                .expect("the problem was checked before the run");
            integrator::run_sample_with_events(&problem, i.seed, sample)
        };
        let outcome = run_closed_loop(&cfg, lattice, lib_rule, &run, &read)?;
        let energy = delivered_energy(&outcome, lattice, lib_rule, &terminal)?;
        Ok((outcome, energy))
    };
    let runs = run_samples(first, i.samples, run_one)
        .map_err(|e| CliError::Run(format!("[integrator]: {e}")))?;
    // The first error in sample order, whatever the thread count.
    let runs = runs
        .into_iter()
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| loop_error(&e))?;
    let (outcomes, energies): (Vec<LoopOutcome>, Vec<f64>) = runs.into_iter().unzip();

    let levels = DEFAULT_QUANTILES;
    let sum = summarise_loop(&outcomes, &levels).map_err(|e| loop_error(&e))?;
    let count = outcomes.len() as f64;
    // Sequential, in sample order: independent of the thread count.
    let mean_delivered_energy = energies.iter().sum::<f64>() / count;
    let summary = ClosedLoopSummary {
        law: r.law_name().name().to_owned(),
        spot_law: c.spot_law,
        seed: i.seed,
        first_sample: first,
        samples: sum.samples,
        cap,
        read_voltage: v_read,
        threshold,
        termination: s
            .termination
            .clone()
            .unwrap_or_else(|| "end_of_pulse".to_owned()),
        detected: sum.detected,
        undetected_fraction: sum.undetected_fraction,
        interval: "wilson_95".to_owned(),
        undetected_lower: sum.undetected_interval.map(|i| i.lower),
        undetected_upper: sum.undetected_interval.map(|i| i.upper),
        pulses_to_detection: sum.pulses_to_detection,
        resistance_quantiles: sum
            .resistance_quantiles
            .iter()
            .map(|&(p, resistance)| Quantile { p, resistance })
            .collect(),
        full_cap_stress_time: sum.full_cap_stress_time,
        mean_delivered_energy,
    };

    // The columns of an open-loop run, so that the report of a threshold no
    // current reaches can be read against the schedule report, then the
    // loop's own. A sample without breakdown is censored at the end of the
    // emitted schedule.
    let volume = lattice.volume();
    let end_of = |o: &LoopOutcome| {
        if o.detected_at.is_some() {
            o.end_of_stress
        } else {
            cap as f64 * (on + off)
        }
    };
    let columns: Vec<(Cow<'static, str>, Column)> = vec![
        (
            "sample".into(),
            Column::Index(outcomes.iter().map(|o| o.result.sample).collect()),
        ),
        (
            "defects".into(),
            Column::Count(outcomes.iter().map(|o| o.result.defects).collect()),
        ),
        (
            "N_BD".into(),
            Column::Float(
                outcomes
                    .iter()
                    .map(|o| f64::from(o.result.defects) / volume)
                    .collect(),
            ),
        ),
        (
            "t_BD".into(),
            Column::Float(
                outcomes
                    .iter()
                    .map(|o| o.result.t_bd.unwrap_or_else(|| end_of(o)))
                    .collect(),
            ),
        ),
        (
            "censored".into(),
            Column::Flag(outcomes.iter().map(|o| o.result.t_bd.is_none()).collect()),
        ),
        (
            "pulses".into(),
            Column::OptionalIndex(
                outcomes
                    .iter()
                    .map(|o| {
                        o.detected_at
                            .map(|k| usize::try_from(k).unwrap_or(usize::MAX))
                    })
                    .collect(),
            ),
        ),
        (
            "stress_time".into(),
            Column::Float(outcomes.iter().map(|o| o.stress_time).collect()),
        ),
        (
            "read_resistance".into(),
            Column::OptionalFloat(outcomes.iter().map(|o| o.resistance).collect()),
        ),
        ("delivered_energy".into(), Column::Float(energies)),
    ];
    Ok((summary, reported, columns))
}

/// A held pulse (conductor 0 at `v`, conductor 1 at 0 V) of `duration` s.
fn held(v: f64, duration: f64) -> Segment {
    Segment::new(duration, [Terminal::held(v), Terminal::held(0.0)])
}

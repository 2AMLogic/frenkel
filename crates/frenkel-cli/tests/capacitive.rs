//! `[capacitive]` (M5/M6, #898): every CSV sample and summary number against
//! direct calls of `frenkel::compliance`. Inputs are illustrative
//! (`assumed`), not material data.

use frenkel::compliance::{
    continue_discharge_spot_with, continue_discharge_with, discharge_spot_with, discharge_with,
    governing_limit, stop_index, CoupledDischarge, GoverningLimit, StopCriterion,
    ANALYTIC_REGRESSION_ONLY, MODEL_PREDICTION,
};
use frenkel::conduction::post_breakdown::{BarrierTable, PathBarrierSpot};
use frenkel::growth::{GrowthLaw, RegimeCriteria, SpotHeating, Trajectory, ValidityLimits};
use frenkel::parameter::{unit, Parameter};
use frenkel::stress::capacitive::{CapacitiveSource, Recharge, CAPACITANCE_UNIT, INDUCTANCE_UNIT};
use frenkel_cli::run::run_text;
use frenkel_cli::CliError;

const T_OX: f64 = 2e-9;
const E_A: f64 = 8.01088317e-20;
const V0: f64 = 2.0;
const T_OBS: f64 = 1.0;
const STOP_EPS: f64 = 5e-2;

fn p(v: f64, u: &'static str) -> Parameter {
    Parameter::assumed(v, u)
}

/// The physics of one case.
#[derive(Clone, Copy)]
struct Case {
    c: f64,
    r: f64,
    l: f64,
    g0: f64,
    d0: f64,
    r_th: f64,
    dt: f64,
    steps: usize,
}

/// `L = 0`, growing visibly over 0.18 s.
const RC: Case = Case {
    c: 1e-5,
    r: 1e2,
    l: 0.0,
    g0: 1e-6,
    d0: 1.1e-15,
    r_th: 2e8,
    dt: 3e-4,
    steps: 600,
};

/// Underdamped: `R_t / 2L = 5e5 /s` below `1 / sqrt(LC) = 1e6 rad/s`.
const RLC: Case = Case {
    c: 1e-6,
    r: 0.5,
    l: 1e-6,
    g0: 2.0,
    d0: 1e-10,
    r_th: 1e3,
    dt: 5e-9,
    steps: 2000,
};

impl Case {
    fn toml(&self) -> String {
        let Self {
            c,
            r,
            l,
            g0,
            d0,
            r_th,
            dt,
            steps,
        } = *self;
        format!(
            "schema_version = 1\n[capacitive]\nc_f = {c:e}\nv0_v = {V0:e}\n\
             r_series_ohm = {r:e}\nl_series_h = {l:e}\ng_initial_s = {g0:e}\n\
             t_ox_m = {T_OX:e}\nd0_m2_s = {d0:e}\ne_a_j = {E_A:e}\nf1 = 1.0\n\
             temperature_k = 300.0\nr_th_k_w = {r_th:e}\nf2 = 0.5\n\
             t_obs_s = {T_OBS:e}\nstop_eps = {STOP_EPS:e}\nt_warn_k = 1500.0\n\
             i_runaway_a = 1e-3\nmax_radius_m = 1e-9\ndt_s = {dt:e}\nsteps = {steps}\n"
        )
    }

    fn source(&self, recharge: Option<Recharge>) -> CapacitiveSource {
        CapacitiveSource::new(
            p(self.c, CAPACITANCE_UNIT),
            p(V0, unit::VOLTAGE),
            p(self.r, unit::RESISTANCE),
            p(self.l, INDUCTANCE_UNIT),
            recharge,
        )
        .unwrap()
    }

    fn law(&self) -> GrowthLaw {
        GrowthLaw::new(p(self.d0, "m^2/s"), p(E_A, "J"), p(1.0, "1"), T_OX).unwrap()
    }

    fn heating(&self) -> SpotHeating {
        SpotHeating::new(300.0, self.r_th, p(0.5, "1")).unwrap()
    }

    fn first(&self, recharge: Option<Recharge>) -> CoupledDischarge {
        let law = self.law();
        discharge_with(
            &self.source(recharge),
            |t, v| law.alpha(t, v),
            &self.heating(),
            self.g0,
            self.dt,
            self.steps,
            &limits(),
        )
        .unwrap()
    }

    fn next(
        &self,
        start: &frenkel::compliance::CoupledState,
        recharge: Option<Recharge>,
        dt: f64,
        steps: usize,
    ) -> CoupledDischarge {
        let law = self.law();
        continue_discharge_with(
            start,
            &self.source(recharge),
            |t, v| law.alpha(t, v),
            &self.heating(),
            dt,
            steps,
            &limits(),
        )
        .unwrap()
    }
}

fn limits() -> ValidityLimits {
    ValidityLimits::new(1500.0, 1e-3, 1e-9).unwrap()
}

fn close(a: f64, b: f64, scale: f64, what: &str) {
    assert!((a - b).abs() <= 1e-12 * scale, "{what}: {a} against {b}");
}

/// Runs `text` and checks every CSV cell and summary number against the
/// library `segments`. Returns the summary block.
fn compare(text: &str, case: &Case, segments: &[CoupledDischarge]) -> serde_json::Value {
    let report = run_text(text).unwrap();
    let csv = report.samples_csv();
    let mut lines = csv.lines();
    assert_eq!(
        lines.next().unwrap(),
        "segment,t,v_cap,i_loop,i_path,g_bd,v_spot,t_spot,alpha,out_of_range"
    );
    for (k, d) in segments.iter().enumerate() {
        for (j, s) in d.trajectory.samples.iter().enumerate() {
            let row: Vec<&str> = lines.next().unwrap().split(',').collect();
            assert_eq!(row[0].parse::<usize>().unwrap(), k);
            let want = [
                s.t,
                d.cap_voltage[j],
                d.source_current[j],
                d.path_current[j],
                s.g_bd,
                s.v_spot,
                s.t_spot,
                s.alpha,
            ];
            for (col, (cell, want)) in row[1..9].iter().zip(want).enumerate() {
                let got: f64 = cell.parse().unwrap();
                assert_eq!(
                    got.to_bits(),
                    want.to_bits(),
                    "segment {k} row {j} col {col}"
                );
            }
            assert_eq!(row[9], s.flags.any().to_string());
        }
    }
    assert!(lines.next().is_none());

    let json: serde_json::Value = serde_json::from_str(&report.summary_json()).unwrap();
    let c = json["capacitive"].clone();
    let num = |v: &serde_json::Value| v.as_f64().unwrap();
    let last = segments.last().unwrap();
    let f = &c["final_state"];
    assert_eq!(num(&f["time"]), last.end.t);
    assert_eq!(num(&f["conductance"]), last.end.g_bd);
    assert_eq!(num(&f["capacitor_voltage"]), last.end.cap_voltage);
    assert_eq!(num(&f["inductor_current"]), last.end.inductor_current);
    let max = |it: &mut dyn Iterator<Item = f64>| it.fold(0.0, f64::max);
    assert_eq!(
        num(&c["peak_current"]),
        max(&mut segments.iter().map(|d| d.peak_current))
    );
    assert_eq!(
        num(&c["peak_path_current"]),
        max(&mut segments.iter().map(|d| d.peak_path_current))
    );
    let history = Trajectory {
        samples: segments
            .iter()
            .flat_map(|d| d.trajectory.samples.clone())
            .collect(),
    };
    assert_eq!(
        num(&c["peak_temperature"]),
        max(&mut history.samples.iter().map(|s| s.t_spot))
    );
    let stop = StopCriterion::new(T_OBS, STOP_EPS).unwrap();
    match stop_index(&history, &stop).unwrap() {
        Some(k) => {
            assert_eq!(c["stopped"], true);
            assert_eq!(num(&c["t_stop"]), history.samples[k].t);
            assert_eq!(
                num(&c["final_spot_resistance"]),
                1.0 / history.samples[k].g_bd
            );
        }
        None => {
            assert_eq!(c["stopped"], false);
            assert!(c.get("t_stop").is_none());
            assert!(c.get("final_spot_resistance").is_none());
        }
    }
    let alpha = history.samples[0].alpha;
    if alpha > 0.0 {
        let g = governing_limit(case.r, case.c, alpha).unwrap();
        assert_eq!(num(&c["governing_limit"]["ratio"]), g.ratio);
        assert_eq!(num(&c["governing_limit"]["tau_c"]), g.tau_c);
        assert_eq!(num(&c["governing_limit"]["tau_growth"]), g.tau_growth);
        let name = match g.governing {
            GoverningLimit::StoredEnergy => "stored_energy",
            GoverningLimit::CurrentLimit => "current_limit",
        };
        assert_eq!(c["governing_limit"]["governing"], name);
    } else {
        assert!(c.get("governing_limit").is_none());
    }
    // The library's own report carries the two labels.
    let library = segments[0]
        .report(
            &stop,
            &RegimeCriteria {
                i_fail: 1.0,
                t_obs: segments[0].end.t,
                hard_fraction: 0.5,
                stall_eps: STOP_EPS,
            },
        )
        .unwrap();
    assert_eq!(c["label"], library.label);
    assert_eq!(c["validation"], library.validation);
    assert_eq!(library.label, MODEL_PREDICTION);
    assert_eq!(library.validation, ANALYTIC_REGRESSION_ONLY);

    // The cumulative account: initial storage once, and the residual is the
    // sum of the segments'.
    let e = &c["energy"];
    let scale = segments[0].initial_energy;
    assert_eq!(num(&e["initial"]), scale);
    let sum = |f: fn(&CoupledDischarge) -> f64| segments.iter().map(f).sum::<f64>();
    for (key, want) in [
        ("supplied", sum(|d| d.supplied_energy)),
        ("delivered", sum(|d| d.delivered_energy)),
        ("series_loss", sum(|d| d.series_dissipation)),
        ("charge_loss", sum(|d| d.charge_dissipation)),
    ] {
        close(num(&e[key]), want, want.abs(), key);
    }
    assert_eq!(num(&e["final_capacitor"]), last.remaining_energy);
    assert_eq!(num(&e["final_inductor"]), last.inductor_energy);
    let reset: f64 = segments
        .windows(2)
        .map(|w| w[1].initial_energy - w[0].remaining_energy - w[0].inductor_energy)
        .sum();
    close(num(&e["reset_work"]), reset, scale, "reset work");
    close(
        num(&e["residual"]),
        sum(CoupledDischarge::energy_residual),
        scale,
        "cumulative residual",
    );
    assert!(num(&e["residual"]).abs() < 1e-5 * scale);
    for (got, d) in c["segments"].as_array().unwrap().iter().zip(segments) {
        assert_eq!(num(&got["start_time"]), d.start.t);
        assert_eq!(num(&got["end_time"]), d.end.t);
        assert_eq!(num(&got["energy_residual"]), d.energy_residual());
    }
    c
}

#[test]
fn zero_inductance_matches_the_library() {
    let d = RC.first(None);
    assert!(d.end.g_bd > 2.0 * RC.g0, "the spot must grow");
    let c = compare(&RC.toml(), &RC, &[d]);
    assert!(c.get("governing_limit").is_some());
    // The default inductance is zero.
    let omitted = RC.toml().replace("l_series_h = 0e0\n", "");
    assert!(!omitted.contains("l_series_h"));
    compare(&omitted, &RC, &[RC.first(None)]);
}

#[test]
fn underdamped_rlc_matches_the_library() {
    let d = RLC.first(None);
    assert!(d.source_current.iter().any(|&i| i < -0.1), "must ring");
    assert!(d.end.g_bd > 1.01 * RLC.g0, "the spot must grow");
    let c = compare(&RLC.toml(), &RLC, &[d]);
    // No current yet at the first sample, so alpha is zero there: the
    // library's stop criterion holds at once, and R C alpha is undefined.
    assert_eq!(c["t_stop"], 0.0);
}

/// Pause with the voltage carried, then a voltage reset with a supply on,
/// then a reset downwards with a longer step.
fn pulsed(case: &Case) -> (String, Vec<CoupledDischarge>) {
    let dt = case.dt;
    let text = format!(
        "{}[[capacitive.pulses]]\npause_s = 2.5e-1\nsteps = 100\n\
         [[capacitive.pulses]]\nv0_v = 2.5\nsteps = 200\n\
         recharge = {{ v_supply_v = 1.5, r_charge_ohm = 1e3 }}\n\
         [[capacitive.pulses]]\npause_s = 1e-3\nv0_v = 0.5\nsteps = 50\ndt_s = {:e}\n",
        case.toml(),
        2.0 * dt
    );
    let supply = Recharge::new(p(1.5, unit::VOLTAGE), p(1e3, unit::RESISTANCE)).unwrap();
    let a = case.first(None);
    let b = case.next(&a.end.after_pause(0.25).unwrap(), None, dt, 100);
    let c = case.next(&b.end.recharged(2.5, 0.0).unwrap(), Some(supply), dt, 200);
    let d = case.next(&c.end.recharged(0.5, 1e-3).unwrap(), None, 2.0 * dt, 50);
    (text, vec![a, b, c, d])
}

#[test]
fn continued_pulses_match_the_library() {
    for case in [
        RC,
        Case {
            // Cut while the loop still rings, so current crosses a boundary.
            steps: 300,
            ..RLC
        },
    ] {
        let (text, segments) = pulsed(&case);
        if case.l > 0.0 {
            assert!(segments[0].end.inductor_current.abs() > 0.1);
            assert_eq!(
                segments[1].start.inductor_current,
                segments[0].end.inductor_current
            );
        }
        assert_eq!(segments[1].start.g_bd, segments[0].end.g_bd);
        assert_eq!(segments[1].start.t, segments[0].end.t + 0.25);
        let c = compare(&text, &case, &segments);
        assert!(c["energy"]["reset_work"].as_f64().unwrap() != 0.0);
        assert!(c["energy"]["supplied"].as_f64().unwrap() != 0.0);
        assert!(c["energy"]["charge_loss"].as_f64().unwrap() > 0.0);
    }
}

#[test]
fn a_first_segment_supply_matches_the_library() {
    let text = format!(
        "{}[capacitive.recharge]\nv_supply_v = 1.0\nr_charge_ohm = 1e4\n",
        RC.toml()
    );
    let supply = Recharge::new(p(1.0, unit::VOLTAGE), p(1e4, unit::RESISTANCE)).unwrap();
    compare(&text, &RC, &[RC.first(Some(supply))]);
}

#[test]
fn a_barrier_case_matches_the_spot_variants() {
    let points: Vec<(f64, f64)> = (-120..=120)
        .map(|k| {
            let v = f64::from(k) * 0.05;
            (v, 1.0e-6 * (v / 0.3).sinh())
        })
        .collect();
    let toml_points: Vec<String> = points
        .iter()
        .map(|(v, i)| format!("[{v:e}, {i:e}]"))
        .collect();
    let g_p = 1e-7;
    let case = RC;
    let text = format!(
        "{}g_parallel_s = {g_p:e}\n\
         [capacitive.barrier]\npoints = [{}]\n\
         provenance = \"assumed: synthetic sinh fixture\"\nrel_uncertainty = 0.1\n\
         [[capacitive.pulses]]\npause_s = 1.0\nv0_v = -1.5\nsteps = 100\n",
        case.toml(),
        toml_points.join(", ")
    );
    let table = BarrierTable::new(points, "assumed: synthetic sinh fixture", 0.1).unwrap();
    let law = case.law();
    let spot = PathBarrierSpot::new(1.0 / case.g0, Some(table.clone())).unwrap();
    let a = discharge_spot_with(
        &case.source(None),
        |t, v| law.alpha(t, v),
        &case.heating(),
        &spot,
        g_p,
        case.dt,
        case.steps,
        &limits(),
    )
    .unwrap();
    let start = a.end.recharged(-1.5, 1.0).unwrap();
    let spot = PathBarrierSpot::new(1.0 / start.g_bd, Some(table)).unwrap();
    let b = continue_discharge_spot_with(
        &start,
        &case.source(None),
        |t, v| law.alpha(t, v),
        &case.heating(),
        &spot,
        g_p,
        case.dt,
        100,
        &limits(),
    )
    .unwrap();
    assert!(a.path_current != a.source_current, "leakage must show");
    let c = compare(&text, &case, &[a, b]);
    assert_eq!(c["barrier_provenance"], "assumed: synthetic sinh fixture");
}

fn invalid(text: &str) -> String {
    match run_text(text) {
        Err(CliError::Invalid(m) | CliError::Parse(m)) => m,
        other => panic!("expected a refusal, got {other:?}"),
    }
}

#[test]
fn invalid_inputs_are_refused() {
    let base = RC.toml();
    let with = |key: &str, value: &str| {
        base.lines()
            .map(|l| {
                if l.starts_with(&format!("{key} = ")) {
                    format!("{key} = {value}\n")
                } else {
                    format!("{l}\n")
                }
            })
            .collect::<String>()
    };
    for (key, value) in [
        ("c_f", "0.0"),
        ("v0_v", "0.0"),
        ("r_series_ohm", "-1.0"),
        ("l_series_h", "-1.0"),
        ("g_initial_s", "0.0"),
        ("dt_s", "0.0"),
        ("dt_s", "-1e-3"),
        ("dt_s", "nan"),
        ("steps", "0"),
        ("temperature_k", "inf"),
        ("t_obs_s", "0.0"),
        ("f2", "2.0"),
    ] {
        let m = invalid(&with(key, value));
        assert!(m.contains("capacitive"), "{key} = {value}: {m}");
    }
    // Unknown keys, at every level.
    let pulse = "[[capacitive.pulses]]\nsteps = 1\n";
    for extra in [
        "typo = 1.0\n".to_owned(),
        "c_f_extra = { value = 1.0 }\n".to_owned(),
        "[capacitive.recharge]\nv_supply_v = 1.0\nr_charge_ohm = 1.0\ntypo = 1\n".to_owned(),
        "[capacitive.barrier]\npoints = [[0.0, 0.0], [1.0, 1.0]]\nprovenance = \"a\"\n\
         rel_uncertainty = 0.0\ntypo = 1\n"
            .to_owned(),
        format!("{pulse}typo = 1\n"),
        format!("{pulse}pause_s = {{ value = 1.0, typo = 1 }}\n"),
        format!("{pulse}recharge = {{ v_supply_v = 1.0, r_charge_ohm = 1.0, typo = 1 }}\n"),
    ] {
        let m = invalid(&format!("{base}{extra}"));
        assert!(m.contains("unknown field") || m.contains("typo"), "{m}");
    }
    for (extra, key) in [
        (format!("{pulse}pause_s = -1.0\n"), "pulses[0].pause_s"),
        (format!("{pulse}dt_s = 0.0\n"), "pulses[0].dt_s"),
        (
            "[[capacitive.pulses]]\nsteps = 0\n".to_owned(),
            "pulses[0].steps",
        ),
        (
            "[capacitive.recharge]\nv_supply_v = 1.0\nr_charge_ohm = 0.0\n".to_owned(),
            "recharge.r_charge_ohm",
        ),
        (
            "[capacitive.barrier]\npoints = [[0.0, 0.0]]\nprovenance = \"a\"\n\
             rel_uncertainty = 0.0\n"
                .to_owned(),
            "capacitive.barrier",
        ),
        (
            "[lattice]\narea = 1e-18\nthickness = 2e-9\n".to_owned(),
            "cannot be combined with [lattice]",
        ),
    ] {
        let m = invalid(&format!("{base}{extra}"));
        assert!(m.contains(key), "{key}: {m}");
    }
}

#[test]
fn the_first_conflict_in_a_fixed_order_is_named() {
    let base = RC.toml();
    let low_tail = "[low_tail]\ntime = 1.0\n";
    let model_selection = "[model_selection]\ntimes = [1.0]\ncensored = [false]\nvoltage = [1.0]\n";
    let m = invalid(&format!("{base}{low_tail}{model_selection}"));
    assert!(m.contains("cannot be combined with [low_tail]"), "{m}");
    assert!(!m.contains("[model_selection]"), "{m}");
    let m = invalid(&format!("{base}{model_selection}"));
    assert!(
        m.contains("cannot be combined with [model_selection]"),
        "{m}"
    );
    let recovery = "[recovery]\ncapture_rate = 1.0e8\non_field = 1.0e9\noff_field = 0.0\n\
                    period = 1.0\nduty = 0.5\ntemperature = 398.15\nseed = 1\nsamples = 1\n";
    let m = invalid(&format!("{base}{recovery}"));
    assert!(
        m.contains("[capacitive] cannot be combined with [recovery]"),
        "{m}"
    );
}

/// `reset_work` of each segment.
fn reset_works(text: &str) -> Vec<f64> {
    let report = run_text(text).unwrap();
    let json: serde_json::Value = serde_json::from_str(&report.summary_json()).unwrap();
    json["capacitive"]["segments"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| s["reset_work"].as_f64().unwrap())
        .collect()
}

#[test]
fn reset_work_is_the_change_in_capacitor_storage() {
    // The inductor energy left in the loop dwarfs both reset energies.
    let case = Case { steps: 300, ..RLC };
    let text = format!(
        "{}[[capacitive.pulses]]\nv0_v = 0.0\nsteps = 1\ndt_s = 1e-18\n\
         [[capacitive.pulses]]\nv0_v = 1e-9\nsteps = 1\n",
        case.toml()
    );
    let a = case.first(None);
    let b = case.next(&a.end.recharged(0.0, 0.0).unwrap(), None, 1e-18, 1);
    assert!(b.inductor_energy > 1e-9);
    let storage = |v: f64| 0.5 * case.c * v * v;
    let want = [
        0.0,
        -storage(a.end.cap_voltage),
        storage(1e-9) - storage(b.end.cap_voltage),
    ];
    let got = reset_works(&text);
    assert_eq!(got.len(), want.len());
    for (got, want) in got.iter().zip(want) {
        close(*got, want, want.abs(), "reset work");
    }
    assert!(got[2] > 0.0);
}

#[test]
fn a_pause_does_no_reset_work() {
    let text = format!(
        "{}[capacitive.barrier]\npoints = [[-100.0, -100.0], [0.0, 0.0], [100.0, 100.0]]\n\
         provenance = \"assumed: synthetic linear fixture\"\nrel_uncertainty = 0.0\n\
         [[capacitive.pulses]]\npause_s = 1e-3\nsteps = 1\ndt_s = 1e-18\n",
        Case { steps: 300, ..RLC }.toml()
    );
    assert_eq!(reset_works(&text), [0.0, 0.0]);
}

#[test]
fn unrepresentable_results_are_refused() {
    let one_step = Case { steps: 1, ..RC }.toml();
    let failure = |text: &str| match run_text(text) {
        Err(CliError::Run(m)) => m,
        other => panic!("expected a failed run, got {other:?}"),
    };
    // A subnormal initial alpha: its reciprocal overflows.
    let slow = one_step
        .replace("temperature_k = 300.0", "temperature_k = 8.2")
        .replace("v0_v = 2e0", "v0_v = 1e-3")
        .replace(&format!("t_ox_m = {T_OX:e}"), "t_ox_m = 1e-6");
    let m = failure(&slow);
    assert!(m.contains("capacitive.governing_limit.tau_growth"), "{m}");
    // A stored energy beyond `f64`.
    let huge = one_step.replace("c_f = 1e-5", "c_f = 1e308");
    let m = failure(&huge);
    assert!(m.contains("capacitive.energy."), "{m}");
}

#[test]
fn cancelling_resets_do_not_hide_a_small_withdrawal() {
    // Withdraw the small first charge, then add and remove 2 V.
    let mut text = RC
        .toml()
        .replace("v0_v = 2e0", "v0_v = 1e-8")
        .replace("l_series_h = 0e0", "l_series_h = 1e-2")
        .replace("dt_s = 3e-4", "dt_s = 1e-18")
        .replace("steps = 600", "steps = 1");
    for v in [0.0, 2.0, 0.0] {
        text += &format!("[[capacitive.pulses]]\nv0_v = {v:e}\nsteps = 1\n");
    }
    let report = run_text(&text).unwrap();
    let json: serde_json::Value = serde_json::from_str(&report.summary_json()).unwrap();
    let c = &json["capacitive"];
    let num = |v: &serde_json::Value| v.as_f64().unwrap();
    let work = |k: usize| num(&c["segments"][k]["reset_work"]);
    assert!(work(1) < 0.0 && work(2) > 1e-6);
    assert_eq!(work(2), -work(3));
    close(
        num(&c["energy"]["reset_work"]),
        work(1),
        work(1).abs(),
        "cumulative reset work",
    );
    let scale = num(&c["energy"]["initial"]);
    assert!(num(&c["energy"]["residual"]).abs() <= 1e-12 * scale);
}

/// A short, barely growing RC case from `v0`, followed by one pulse per entry
/// of `pulses` (each the TOML after the header).
fn pulse_train(v0: &str, edits: &[(&str, &str)], pulses: &[String]) -> serde_json::Value {
    let mut text = Case { steps: 1, ..RC }
        .toml()
        .replace("v0_v = 2e0", &format!("v0_v = {v0}"));
    for (from, to) in edits {
        assert!(text.contains(from), "{from}");
        text = text.replace(from, to);
    }
    for pulse in pulses {
        text += &format!("[[capacitive.pulses]]\nsteps = 1\n{pulse}\n");
    }
    let report = run_text(&text).unwrap();
    let json: serde_json::Value = serde_json::from_str(&report.summary_json()).unwrap();
    json["capacitive"].clone()
}

#[test]
fn a_direct_reset_keeps_the_initial_storage() {
    // 1e-8 V to 2 V to 0 V: the net work is minus the first small storage,
    // which the first boundary alone rounds away.
    let c = pulse_train(
        "1e-8",
        &[
            ("l_series_h = 0e0", "l_series_h = 1e-2"),
            ("dt_s = 3e-4", "dt_s = 1e-18"),
        ],
        &["v0_v = 2.0".to_owned(), "v0_v = 0.0".to_owned()],
    );
    let num = |v: &serde_json::Value| v.as_f64().unwrap();
    let initial = 0.5 * RC.c * 1e-8 * 1e-8;
    assert_eq!(num(&c["energy"]["initial"]), initial);
    close(
        num(&c["energy"]["reset_work"]),
        -initial,
        initial,
        "reset work",
    );
    assert!(num(&c["energy"]["residual"]).abs() <= 1e-12 * initial);
}

#[test]
fn large_supply_work_that_cancels_keeps_the_net_sign() {
    let supply = "recharge = { v_supply_v = 1.0, r_charge_ohm = 1e4 }";
    let mut pulses = vec![format!("v0_v = 1.00000005\ndt_s = 1e-12\n{supply}"); 8];
    pulses.push(format!("v0_v = 0.0\ndt_s = 1e-3\n{supply}"));
    let c = pulse_train(
        "2.0",
        &[
            ("g_initial_s = 1e-6", "g_initial_s = 1e-18"),
            ("dt_s = 3e-4", "dt_s = 1e-3"),
            (
                "steps = 1\n",
                "steps = 1\nrecharge = { v_supply_v = 1.0, r_charge_ohm = 1e4 }\n",
            ),
        ],
        &pulses,
    );
    let num = |v: &serde_json::Value| v.as_f64().unwrap();
    // An exact oracle: every segment value is an integer multiple of 2^-130.
    let scale = 2f64.powi(130);
    let units: i128 = c["segments"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| {
            let x = num(&s["supplied"]) * scale;
            assert_eq!(x.fract(), 0.0);
            x as i128
        })
        .sum();
    let want = units as f64 / scale;
    assert!(want < 0.0, "{want}");
    close(num(&c["energy"]["supplied"]), want, want.abs(), "supplied");
}

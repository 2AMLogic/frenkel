//! Closed-loop pulsed stress (`frenkel::stress::closed_loop`, #361; design
//! note `docs/design/m9-closed-loop.md`). Checked here:
//!
//! - a threshold that is never met reproduces the open-loop schedule bit for
//!   bit (constant pulses and a hand-written staircase);
//! - the pulses to detection follow from the open-loop `t_BD` by
//!   `k = ⌊t_BD / P⌋ + 1` (note, section 4), sample by sample;
//! - bisection on the prefix length finds the same crossing as a linear scan;
//! - in-pulse termination at the crossing spares the rest of the pulse at the
//!   constant post-breakdown current (note, section 5);
//! - typed errors: cap of zero, voltage ceiling, threshold below background;
//! - the summary, and bit-identical results on 1, 2 and 8 threads.
//!
//! Every law, stack and pulse parameter is illustrative and `assumed`
//! (`docs/data-provenance.md`), as in `tests/conduction_stack.rs`.

mod common;

use common::{lattice, p, rel};
use frenkel::conduction::qpc::{BranchThreshold, QuantumPointContact};
use frenkel::conduction::stack::{Drive, SeriesCircuit, Spot, SpotModel, StackIv, StackState};
use frenkel::conduction::{Conduction, ConductionLayer, DirectTunnelling, TrapAssistedTunnelling};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE};
use frenkel::fields::Layer;
use frenkel::integrator::{run_sample_with_events, Problem};
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::Source;
use frenkel::stress::closed_loop::{
    delivered_energy, run_closed_loop, summarise, LoopConfig, LoopError, LoopOutcome, Termination,
};
use frenkel::stress::schedule::{repeat, Schedule, ScheduledStress, Segment, Terminal};
use frenkel::testing::assert_identical_across_threads;
use rayon::prelude::*;

const Q: f64 = ELEMENTARY_CHARGE.value();
const M0: f64 = ELECTRON_MASS.value();
const T_OX: f64 = 2.0e-9;
const T_HOT: f64 = 413.15;
const SEED: u64 = 9;
const SAMPLES: u32 = 24;
/// Pulse voltage, V: with the power law's `n = 44` a few pulses break most
/// samples down.
const V_PULSE: f64 = 4.0;
const V_READ: f64 = 1.0;
const R_SERIES: f64 = 1.0e3;

fn lat() -> Lattice {
    lattice(4, 2)
}

fn stack() -> StackIv {
    let layers = vec![ConductionLayer::from_ev(
        Layer::new(T_OX, 3.9),
        3.0,
        Source::Assumed,
        0.5,
        Source::Assumed,
    )
    .unwrap()];
    let mechanisms: Vec<Box<dyn Conduction>> = vec![
        Box::new(DirectTunnelling::new(p(5.0 * Q, "J"), p(M0, "kg")).unwrap()),
        Box::new(
            TrapAssistedTunnelling::new(p(2.5 * Q, "J"), p(1e13, "1/s"), p(1.0e-9, "m")).unwrap(),
        ),
    ];
    let qpc = QuantumPointContact::new(p(1.0, "1"), p(0.1 * Q, "J"), p(20.0 / Q, "1/J")).unwrap();
    StackIv::new(
        layers,
        lat(),
        mechanisms,
        300.0,
        SeriesCircuit::new(p(R_SERIES, "ohm"), p(0.0, "S")).unwrap(),
    )
    .unwrap()
    .with_spot_model(SpotModel::new(
        qpc,
        BranchThreshold::new(p(1.0, "1")).unwrap(),
    ))
}

/// The conductance of the spot once the path has formed, S: the quantum
/// point contact's zero-bias value.
fn g_spot() -> f64 {
    QuantumPointContact::new(p(1.0, "1"), p(0.1 * Q, "J"), p(20.0 / Q, "1/J"))
        .unwrap()
        .zero_bias_conductance()
}

fn state<'a>(defects: &'a [u32], spot: Option<&'a [u32]>) -> StackState<'a> {
    StackState {
        defects,
        spot: spot.map(|path| Spot {
            path,
            g_spot: g_spot(),
        }),
    }
}

/// Current across the stack at bias `v` (the read), no series resistance.
fn read(stack: &StackIv) -> impl Fn(&[u32], Option<&[u32]>, f64) -> Result<f64, String> + '_ {
    move |d, s, v| {
        stack
            .at_stack_voltage(&state(d, s), v)
            .map(|pt| pt.i_total.abs())
            .map_err(|e| e.to_string())
    }
}

/// Terminal current at the pulse voltage through the series resistor.
fn terminal(stack: &StackIv) -> impl Fn(&[u32], Option<&[u32]>, f64) -> Result<f64, String> + '_ {
    move |d, s, v| {
        stack
            .solve(&state(d, s), Drive::Voltage(v))
            .map(|pt| pt.i_total.abs())
            .map_err(|e| e.to_string())
    }
}

fn run_schedule(
    sample: u32,
) -> impl Fn(
    &Schedule,
) -> (
    frenkel::integrator::SampleResult,
    Vec<frenkel::integrator::Event>,
) {
    move |s| {
        let pl = PowerLaw::new(T_OX).unwrap();
        let st = ScheduledStress::new(s, T_OX, T_HOT).unwrap();
        let prob = Problem::new(lat(), NeighbourRule::Face, &pl, &st).unwrap();
        run_sample_with_events(&prob, SEED, sample)
    }
}

/// A threshold half-way (geometric mean) between the undamaged and the
/// broken-down read current.
fn mid_threshold(stack: &StackIv) -> f64 {
    let r = read(stack);
    // A one-cell-wide path through column (0, 0).
    let path: Vec<u32> = (0..lat().layers())
        .map(|k| lat().index(0, 0, k).unwrap())
        .collect();
    let low = r(&[], None, V_READ).unwrap();
    let high = r(&path, Some(&path), V_READ).unwrap();
    assert!(high > 1e3 * low, "no gap: {low:e} to {high:e}");
    (low * high).sqrt()
}

fn config(stack: &StackIv) -> LoopConfig {
    LoopConfig {
        on: T_ON,
        off: T_ON,
        v_first: V_PULSE,
        v_step: 0.0,
        v_max: 6.0,
        v_read: V_READ,
        threshold: mid_threshold(stack),
        cap: 12,
        termination: Termination::EndOfPulse,
    }
}

/// On-time of a pulse, s.
const T_ON: f64 = 0.1;

fn held(v: f64, d: f64) -> Segment {
    Segment::new(d, [Terminal::held(v), Terminal::held(0.0)])
}

fn closed(stack: &StackIv, cfg: &LoopConfig, sample: u32) -> LoopOutcome {
    run_closed_loop(
        cfg,
        lat(),
        NeighbourRule::Face,
        &run_schedule(sample),
        &read(stack),
    )
    .unwrap()
}

fn bits(r: &frenkel::integrator::SampleResult) -> Vec<u64> {
    vec![
        u64::from(r.sample),
        r.t_bd.map_or(u64::MAX, f64::to_bits),
        u64::from(r.defects),
        r.last_defect.map_or(u64::MAX, u64::from),
    ]
}

/// A threshold no current reaches.
const NEVER: f64 = 1.0e6;

fn never(stack: &StackIv) -> LoopConfig {
    LoopConfig {
        threshold: NEVER,
        ..config(stack)
    }
}

#[test]
fn threshold_never_met_reproduces_the_open_loop_schedule_bit_for_bit() {
    let s = stack();
    // Constant pulses: `repeat([on, off], cap)`.
    let cfg = never(&s);
    let body = [held(V_PULSE, T_ON), held(0.0, T_ON)];
    let open = Schedule::new(repeat(&body, cfg.cap).unwrap()).unwrap();
    // A staircase, written out by hand.
    let step_cfg = LoopConfig {
        v_step: 0.05,
        cap: 6,
        ..cfg
    };
    // The rule is additive, `v += step`, so the staircase accumulates.
    let mut segs = Vec::new();
    let mut v = V_PULSE;
    for _ in 0..step_cfg.cap {
        segs.push(held(v, T_ON));
        segs.push(held(0.0, T_ON));
        v += 0.05;
    }
    let staircase = Schedule::new(segs).unwrap();
    for sample in 0..8 {
        let o = closed(&s, &cfg, sample);
        assert_eq!(o.detected_at, None);
        assert_eq!(o.schedule, open);
        let (r, _) = run_schedule(sample)(&open);
        assert_eq!(bits(&o.result), bits(&r), "constant, sample {sample}");
        let o = closed(&s, &step_cfg, sample);
        assert_eq!(o.schedule, staircase);
        let (r, _) = run_schedule(sample)(&staircase);
        assert_eq!(bits(&o.result), bits(&r), "staircase, sample {sample}");
        assert!(rel(o.stress_time, T_ON * step_cfg.cap as f64) <= 1e-15);
    }
}

#[test]
fn pulses_to_detection_follows_the_open_loop_t_bd() {
    let s = stack();
    let cfg = config(&s);
    let period = cfg.on + cfg.off;
    let body = [held(V_PULSE, T_ON), held(0.0, T_ON)];
    let open = Schedule::new(repeat(&body, cfg.cap).unwrap()).unwrap();
    let mut seen = std::collections::BTreeSet::new();
    for sample in 0..SAMPLES {
        let (r, _) = run_schedule(sample)(&open);
        let t_bd = r.t_bd.expect("every sample breaks down within the cap");
        let k = (t_bd / period).floor() as u64 + 1;
        let o = closed(&s, &cfg, sample);
        assert_eq!(o.detected_at, Some(k), "sample {sample}, t_BD {t_bd:e}");
        seen.insert(k);
        // With a smaller cap the sample is undetected exactly when k > cap.
        for cap in [1, 2, 3] {
            let small = closed(&s, &LoopConfig { cap, ..cfg }, sample);
            assert_eq!(small.detected_at, (k <= cap).then_some(k), "cap {cap}");
        }
    }
    assert!(seen.len() >= 3, "pulse counts do not spread: {seen:?}");
}

#[test]
fn bisection_finds_the_crossing_a_linear_scan_finds() {
    let s = stack();
    let cfg = config(&s);
    let r = read(&s);
    for sample in 0..SAMPLES {
        let o = closed(&s, &cfg, sample);
        let cells: Vec<u32> = o.events.iter().map(|e| e.cell).collect();
        let at = |j: usize| {
            let spot = (j == cells.len())
                .then_some(o.spot_path.as_deref())
                .flatten();
            r(&cells[..j], spot, V_READ).unwrap()
        };
        // The current does not decrease as defects are added.
        let mut prev = at(0);
        for j in 1..=cells.len() {
            let cur = at(j);
            assert!(
                cur >= prev,
                "sample {sample}, prefix {j}: {cur:e} < {prev:e}"
            );
            prev = cur;
        }
        let first = (1..=cells.len()).find(|&j| at(j) >= cfg.threshold).unwrap();
        assert_eq!(o.crossing_time, Some(o.events[first - 1].time));
    }
}

#[test]
fn stopping_at_the_crossing_spares_the_rest_of_the_pulse() {
    let s = stack();
    let cfg = config(&s);
    let cut = LoopConfig {
        termination: Termination::AfterCrossing { delay: 0.0 },
        ..cfg
    };
    let late = LoopConfig {
        termination: Termination::AfterCrossing { delay: 10.0 * T_ON },
        ..cfg
    };
    let cur = terminal(&s);
    let mut checked = 0;
    for sample in 0..SAMPLES {
        let full = closed(&s, &cfg, sample);
        let stopped = closed(&s, &cut, sample);
        let delayed = closed(&s, &late, sample);
        assert_eq!(stopped.detected_at, full.detected_at);
        // A delay longer than the rest of the pulse leaves the pulse whole.
        assert_eq!(delayed.pulses, full.pulses);
        assert_eq!(delayed.schedule, full.schedule);
        // An uncut run keeps its events whole; a cut run keeps only those
        // up to the end of stress, crossing event included at `delay = 0`.
        assert_eq!(delayed.events, full.events);
        assert!(stopped
            .events
            .iter()
            .all(|e| e.time <= stopped.end_of_stress));
        let t_cross = full.crossing_time.unwrap();
        assert_eq!(stopped.crossing_time, Some(t_cross));
        assert_eq!(stopped.events.last().map(|e| e.time), Some(t_cross));
        let last = *full.pulses.last().unwrap();
        let spared = last.on_end - t_cross;
        // The threshold is crossed by the breakdown itself here.
        let path = full.spot_path.as_deref().expect("breakdown");
        assert_eq!(Some(t_cross), full.result.t_bd);
        let cells: Vec<u32> = full.events.iter().map(|e| e.cell).collect();
        let i_post = cur(&cells, Some(path), last.voltage).unwrap();
        let e_full = delivered_energy(&full, lat(), NeighbourRule::Face, &cur).unwrap();
        let e_cut = delivered_energy(&stopped, lat(), NeighbourRule::Face, &cur).unwrap();
        let predicted = last.voltage * i_post * spared;
        assert!(e_cut < e_full);
        assert!(
            rel(e_full - e_cut, predicted) <= 1e-9,
            "sample {sample}: {:e} vs {predicted:e}",
            e_full - e_cut
        );
        assert!(stopped.stress_time < full.stress_time);
        checked += 1;
    }
    assert_eq!(checked, SAMPLES);
}

#[test]
fn bad_configurations_are_typed_errors() {
    let s = stack();
    let cfg = config(&s);
    let go = |c: &LoopConfig| {
        run_closed_loop(c, lat(), NeighbourRule::Face, &run_schedule(0), &read(&s))
    };
    assert_eq!(
        go(&LoopConfig { cap: 0, ..cfg }).unwrap_err(),
        LoopError::CapZero
    );
    assert_eq!(
        go(&LoopConfig {
            threshold: 1.0e-300,
            ..cfg
        })
        .unwrap_err(),
        LoopError::ThresholdBelowBackground
    );
    // 4, 5, 6 V is within a 6 V ceiling; the fourth pulse, 7 V, is not.
    assert_eq!(
        go(&LoopConfig {
            v_step: 1.0,
            cap: 5,
            ..never(&s)
        })
        .unwrap_err(),
        LoopError::VoltageCeiling { pulse: 4 }
    );
    assert!(matches!(
        go(&LoopConfig { on: 0.0, ..cfg }),
        Err(LoopError::Parameter("on"))
    ));
    assert!(matches!(
        go(&LoopConfig {
            termination: Termination::AfterCrossing { delay: -1.0 },
            ..cfg
        }),
        Err(LoopError::Parameter("delay"))
    ));
}

#[test]
fn summary_counts_and_interval() {
    let s = stack();
    let cfg = LoopConfig {
        cap: 2,
        ..config(&s)
    };
    let outcomes: Vec<LoopOutcome> = (0..SAMPLES).map(|i| closed(&s, &cfg, i)).collect();
    let sum = summarise(&outcomes, &[0.05, 0.5, 0.95]).unwrap();
    assert_eq!(sum.samples, u64::from(SAMPLES));
    assert_eq!(sum.detected, sum.pulses_to_detection.len() as u64);
    assert!(sum.detected > 0 && sum.detected < sum.samples, "{sum:?}");
    let f = sum.undetected_fraction.unwrap();
    assert!((f - (sum.samples - sum.detected) as f64 / sum.samples as f64).abs() < 1e-15);
    let ci = sum.undetected_interval.unwrap();
    assert!(ci.lower <= f && f <= ci.upper);
    assert!(sum.pulses_to_detection.windows(2).all(|w| w[0] <= w[1]));
    assert!(sum.pulses_to_detection.iter().all(|&k| k <= cfg.cap));
    assert_eq!(sum.full_cap_stress_time, Some(T_ON * cfg.cap as f64));
    assert_eq!(sum.resistance_quantiles.len(), 3);
    assert_eq!(
        summarise(&outcomes, &[1.5]).unwrap_err(),
        LoopError::Parameter("quantile level")
    );
}

#[test]
fn results_are_bit_identical_on_1_2_and_8_threads() {
    let s = stack();
    let cfg = LoopConfig {
        termination: Termination::AfterCrossing { delay: 0.0 },
        ..config(&s)
    };
    let out = assert_identical_across_threads(&[1, 2, 8], || {
        (0..SAMPLES)
            .into_par_iter()
            .map(|i| {
                let o = closed(&s, &cfg, i);
                (
                    o.detected_at,
                    o.crossing_time.map(f64::to_bits),
                    o.resistance.map(f64::to_bits),
                    o.stress_time.to_bits(),
                )
            })
            .collect::<Vec<_>>()
    });
    assert_eq!(out.len(), SAMPLES as usize);
}

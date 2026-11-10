//! Bias schedules (`frenkel::stress::schedule`) through the time integrator.
//!
//! Design note `docs/design/m2-kinetics.md`, section 6. Checked here:
//!
//! - constant voltage and ramp written as one-segment schedules reproduce
//!   #30's `ConstantVoltage` and `VoltageRamp` bit for bit (`t_BD`, `Q_BD`,
//!   `k`, last defect), on the closed-form, quadrature and next-reaction
//!   paths, over several seeds: unconditionally when the segment is
//!   open-ended (#145), and for a finite segment that ends after `2 t_BD`
//!   and `37 / g(0)`;
//! - a pulse train followed by an open-ended hold or ramp runs to breakdown
//!   with `end_time() = +∞`;
//! - a two-segment schedule carries state across the boundary: `Γ` is
//!   continuous, the defect order and the defects before the boundary are
//!   unchanged, temperature is the same, and CV-then-CV at one voltage gives
//!   the single-segment `t_BD` to [`SPLIT_VS_SINGLE`] (assumed);
//! - bipolar pulse trains run for the E model and the power law. The
//!   polarity convention (the drive carries `|V|`, so a negative bias ages
//!   the oxide as a positive one does) is `assumed`: the bipolar train gives
//!   the unipolar result bit for bit, and the closed-form `Γ` of a
//!   triangular bipolar train matches quadrature;
//! - compliance is inert, a very short segment runs, and the
//!   next-reaction path refuses a schedule with a linear segment;
//! - results are bit-identical on 1, 2 and 8 threads;
//! - a peak reached only at the left limit of a boundary (a ramp ending in a
//!   jump) is reported out of range, and schedules without such a jump
//!   report what they did before (#141).
//!
//! Every law parameter and stress value here is illustrative and `assumed`
//! (`docs/data-provenance.md`), except those the power-law and
//! hydrogen-release modules ship with their own provenance.

mod common;

use common::{flatten, rel_to as rel};
use frenkel::integrator::{
    run, run_sample_with_events, IntegratorError, Path, Problem, SampleResult, Stress,
    QUADRATURE_ORDER, QUADRATURE_PANELS,
};
use frenkel::integrator_validation::thermochemical as e_model;
use frenkel::kinetics::hydrogen_release::HydrogenRelease;
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::kinetics::{
    Bounds, Drive, DriveKind, GenerationRate, NamedParameter, Quantity, Validity,
};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::numerics::GaussLegendre;
use frenkel::parameter::{Parameter, Source};
use frenkel::stress::schedule::{Schedule, ScheduledStress, Segment, Terminal};
use frenkel::stress::{ConstantVoltage, VoltageRamp};
use frenkel::testing::assert_f64_bits_identical_across_threads;

/// Relative agreement required between the `t_BD` of a CV-then-CV schedule
/// at one voltage and the single-segment CV `t_BD`. Assumed: the split
/// changes only the rounding of `Γ` at the boundary and the root solve
/// (`TIME_REL_TOL` = 1e-13) dominates, so this leaves a hundredfold margin.
const SPLIT_VS_SINGLE: f64 = 1.0e-11;

/// Relative agreement required between a closed-form schedule `Γ` and the
/// integrator's quadrature. Assumed: as `CLOSED_VS_QUADRATURE` in
/// `tests/stress_modes.rs`.
const CLOSED_VS_QUADRATURE: f64 = 1.0e-11;

/// Duration of a one-segment schedule standing in for an unbounded #30
/// stress, s: `2^20`, far beyond every `t_BD` here, and a power of two so
/// the ramp rates below round-trip exactly.
const LONG: f64 = 1_048_576.0;

/// Oxide thickness, m: 2 layers of 1 nm cells.
const T_OX: f64 = 2.0e-9;

/// Temperature of the power law and hydrogen release, K: their `T_ref`.
const T_HOT: f64 = 413.15;

/// Temperature of the E model, K: its `T_ref` below.
const T_E: f64 = 400.0;

const SAMPLES: u64 = 64;

fn power_law() -> PowerLaw {
    PowerLaw::new(T_OX).unwrap()
}

/// Illustrative 1/E parameters, as in `tests/stress_modes.rs`.
fn one_over_e() -> OneOverE {
    OneOverE::new(1.0, 1.0e9, 5.0e9)
}

fn stress(schedule: &Schedule, temperature: f64) -> ScheduledStress {
    ScheduledStress::new(schedule, T_OX, temperature).unwrap()
}

fn held(v: f64, duration: f64) -> Segment {
    Segment::new(duration, [Terminal::held(v), Terminal::held(0.0)])
}

fn linear(start: f64, end: f64, duration: f64) -> Segment {
    Segment::new(
        duration,
        [Terminal::Driven { start, end }, Terminal::held(0.0)],
    )
}

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

fn max_t_bd(rs: &[SampleResult]) -> f64 {
    rs.iter().map(|r| r.t_bd.unwrap()).fold(0.0, f64::max)
}

fn median_t_bd(rs: &[SampleResult]) -> f64 {
    let mut t: Vec<f64> = rs.iter().map(|r| r.t_bd.unwrap()).collect();
    t.sort_by(f64::total_cmp);
    t[t.len() / 2]
}

/// The duration of a finite one-segment schedule that stands in for an
/// unbounded #30 stress whose rate at `t = 0` is `g0`: the smallest power of
/// two at least [`LONG`] and `64 / g0`. The integrator's root solve starts
/// its bracket at `E / g(0)` (at most `36.8 / g(0)`, clamped to a finite end
/// of the stress), so the end must lie beyond that as well as beyond
/// `2 t_BD`. An open-ended schedule needs none of this.
fn outlasting(g0: f64) -> f64 {
    let mut d = LONG;
    while d < 64.0 / g0 {
        d *= 2.0;
    }
    d
}

/// How the one-segment schedule standing in for a #30 stress ends.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum End {
    /// Open-ended (#145): the same problem as #30's, unconditionally.
    Open,
    /// Finite, at [`outlasting`]: the same `t_BD` under its conditions.
    Outlasting,
}

/// The seeds every bit-identity comparison runs.
const SEEDS: [u64; 3] = [9, 1, 0x5EED_0145];

/// The one-segment schedule for #30's constant voltage `v` whose rate at
/// `t = 0` is `g0`.
fn cv_schedule(end: End, v: f64, g0: f64) -> Schedule {
    let d = match end {
        End::Open => f64::INFINITY,
        End::Outlasting => outlasting(g0),
    };
    Schedule::constant_voltage(v, d).unwrap()
}

/// The one-segment schedule for #30's ramp from `v0` at `rate` whose rate
/// at `t = 0` is `g0`.
fn ramp_schedule(end: End, v0: f64, rate: f64, g0: f64) -> Schedule {
    match end {
        End::Open => Schedule::new(vec![Segment::new(
            f64::INFINITY,
            [Terminal::Ramping { start: v0, rate }, Terminal::held(0.0)],
        )])
        .unwrap(),
        End::Outlasting => {
            // The rate (end - start) / duration must be the ramp rate exactly.
            let d = outlasting(g0);
            let v1 = v0 + rate * d;
            assert_eq!(((v1 - v0) / d).to_bits(), rate.to_bits(), "V0 {v0}");
            Schedule::voltage_ramp(v0, v1, d).unwrap()
        }
    }
}

/// Runs #30's problem `a` and the schedule's problem `b`, whose stress ends
/// at `end`, over [`SEEDS`] and asserts bit-identical results. For a finite
/// schedule, every sample must also break down well inside it.
fn assert_same_bits(a: &Problem<'_>, b: &Problem<'_>, end: f64, what: &str) {
    for seed in SEEDS {
        let ra = run(a, seed, 0, SAMPLES).unwrap();
        let rb = run(b, seed, 0, SAMPLES).unwrap();
        assert!(
            end == f64::INFINITY || 2.0 * max_t_bd(&ra) <= end,
            "{what}: duration too short"
        );
        assert_eq!(
            bits(&flatten(&ra, None)),
            bits(&flatten(&rb, None)),
            "{what}, seed {seed}"
        );
    }
}

/// A one-segment schedule against #30's `ConstantVoltage` and `VoltageRamp`
/// on the closed-form, quadrature and next-reaction paths.
fn one_segment_reproduces_constant_voltage_and_ramp(end: End) {
    let l = lattice(6);
    let face = NeighbourRule::Face;
    let pl = power_law();
    let em = e_model();
    let oe = one_over_e();
    let hr = HydrogenRelease::new();
    let check_end = |s: &ScheduledStress| {
        assert_eq!(s.end_time() == f64::INFINITY, end == End::Open, "{end:?}");
    };

    // Constant voltage: closed form (power law, E model), quadrature (1/E).
    for (law, v, temp) in [
        (&pl as &dyn GenerationRate, 4.0, T_HOT),
        (&em as &dyn GenerationRate, 1.0, T_E),
        (&oe as &dyn GenerationRate, 2.0, 300.0),
    ] {
        let cv = ConstantVoltage::new(v, T_OX, temp).with_current_density(5.0);
        let g0 = law.rate(&cv.fixed_drive());
        let s = stress(&cv_schedule(end, v, g0), temp).with_current_density(5.0);
        check_end(&s);
        assert!(s.is_piecewise_constant());
        let a = Problem::new(l, face, law, &cv).unwrap();
        let b = Problem::new(l, face, law, &s).unwrap();
        assert_same_bits(&a, &b, s.end_time(), law.name());
    }
    let cv = ConstantVoltage::new(4.0, T_OX, T_HOT);
    let s = stress(&cv_schedule(end, 4.0, pl.rate(&cv.fixed_drive())), T_HOT);
    let (g_cv, g_s) = (cv.cumulative(&pl), s.power_law_cumulative(&pl));
    let a = Problem::new(l, face, &pl, &cv)
        .unwrap()
        .with_cumulative(&g_cv);
    let b = Problem::new(l, face, &pl, &s)
        .unwrap()
        .with_cumulative(&g_s);
    assert_same_bits(&a, &b, s.end_time(), "CV power law, closed form");
    let cv = ConstantVoltage::new(1.0, T_OX, T_E);
    let s = stress(&cv_schedule(end, 1.0, em.rate(&cv.fixed_drive())), T_E);
    let (g_cv, g_s) = (cv.cumulative(&em), s.thermochemical_e_cumulative(&em));
    let a = Problem::new(l, face, &em, &cv)
        .unwrap()
        .with_cumulative(&g_cv);
    let b = Problem::new(l, face, &em, &s)
        .unwrap()
        .with_cumulative(&g_s);
    assert_same_bits(&a, &b, s.end_time(), "CV E model, closed form");

    // Constant voltage, current-driven hydrogen release: next-reaction path.
    let cv = ConstantVoltage::new(2.5, T_OX, T_HOT).with_current_density(1.0e4);
    let s = stress(&cv_schedule(end, 2.5, hr.rate(&cv.fixed_drive())), T_HOT)
        .with_current_density(1.0e4);
    let a = Problem::new(l, face, &hr, &cv).unwrap();
    let b = Problem::new(l, face, &hr, &s).unwrap();
    assert_eq!(b.path(), Path::NextReaction);
    assert_same_bits(&a, &b, s.end_time(), "CV hydrogen release");

    // Ramps: closed form (power law, E model) and quadrature (1/E).
    for (v0, rate, temp) in [(2.0, 0.5, T_HOT), (0.6, 0.2, T_E), (1.0, 0.5, 300.0)] {
        let ramp = VoltageRamp::new(v0, rate, T_OX, temp);
        let law: &dyn GenerationRate = match temp {
            T_HOT => &pl,
            T_E => &em,
            _ => &oe,
        };
        let g0 = law.rate(&ramp.drive(0.0, 0));
        let s = stress(&ramp_schedule(end, v0, rate, g0), temp);
        check_end(&s);
        assert!(!s.is_piecewise_constant());
        for t in [0.0, 0.3, 2.0, 7.5] {
            assert_eq!(s.drive(t, 0), ramp.drive(t, 0));
        }
        let a = Problem::new(l, face, law, &ramp).unwrap();
        let b = Problem::new(l, face, law, &s).unwrap();
        assert_same_bits(
            &a,
            &b,
            s.end_time(),
            &format!("ramp {}, quadrature", law.name()),
        );
        if temp == T_HOT {
            let (g_r, g_s) = (ramp.power_law_cumulative(&pl), s.power_law_cumulative(&pl));
            let a = Problem::new(l, face, &pl, &ramp)
                .unwrap()
                .with_cumulative(&g_r);
            let b = Problem::new(l, face, &pl, &s)
                .unwrap()
                .with_cumulative(&g_s);
            assert_same_bits(&a, &b, s.end_time(), "ramp power law, closed form");
        } else if temp == T_E {
            let g_r = ramp.thermochemical_e_cumulative(&em);
            let g_s = s.thermochemical_e_cumulative(&em);
            let a = Problem::new(l, face, &em, &ramp)
                .unwrap()
                .with_cumulative(&g_r);
            let b = Problem::new(l, face, &em, &s)
                .unwrap()
                .with_cumulative(&g_s);
            assert_same_bits(&a, &b, s.end_time(), "ramp E model, closed form");
        }
    }
}

/// `lateral x lateral` columns of two 1 nm layers (`t_ox` = 2 nm).
fn lattice(lateral: u32) -> Lattice {
    common::lattice(lateral, 2)
}

#[test]
fn open_ended_one_segment_schedules_reproduce_constant_voltage_and_ramp_bit_for_bit() {
    one_segment_reproduces_constant_voltage_and_ramp(End::Open);
}

#[test]
fn outlasting_one_segment_schedules_reproduce_constant_voltage_and_ramp_bit_for_bit() {
    one_segment_reproduces_constant_voltage_and_ramp(End::Outlasting);
}

#[test]
fn two_segments_carry_state_across_the_boundary() {
    let l = lattice(6);
    let face = NeighbourRule::Face;
    let pl = power_law();
    let hr = HydrogenRelease::new();

    // Boundary at the median CV t_BD, so samples break on both sides.
    let cv = ConstantVoltage::new(4.0, T_OX, T_HOT).with_current_density(2.0);
    let single = run(&Problem::new(l, face, &pl, &cv).unwrap(), 3, 0, SAMPLES).unwrap();
    let b = median_t_bd(&single);
    let split = stress(
        &Schedule::new(vec![held(4.0, b), held(4.0, LONG)]).unwrap(),
        T_HOT,
    )
    .with_current_density(2.0);
    assert_eq!(split.breakpoints(), &[b]);

    // Γ is continuous at the boundary (bit for bit with the one-segment
    // schedule that stops there) and does not restart.
    let first = stress(&Schedule::constant_voltage(4.0, b).unwrap(), T_HOT);
    let g_split = split.power_law_cumulative(&pl);
    let g_first = first.power_law_cumulative(&pl);
    let before = b - b * f64::EPSILON;
    assert_eq!(g_split(b).to_bits(), g_first(b).to_bits());
    assert_eq!(g_split(before).to_bits(), g_first(before).to_bits());
    assert!(g_split(before) <= g_split(b) && g_split(b) < g_split(2.0 * b));
    assert!(rel(g_split(2.0 * b), 2.0 * g_split(b)) <= 1e-14);
    // Temperature (and the whole drive here) is the same either side.
    assert_eq!(split.drive(before, 0), split.drive(b, 0));

    // CV-then-CV at one voltage gives the single-segment t_BD, closed form
    // and quadrature.
    let check = |p: &Problem<'_>, what: &str| {
        let rs = run(p, 3, 0, SAMPLES).unwrap();
        let (mut early, mut late) = (0, 0);
        for (x, y) in rs.iter().zip(&single) {
            assert_eq!(x.defects, y.defects, "{what}");
            assert_eq!(x.last_defect, y.last_defect, "{what}");
            let (tx, ty) = (x.t_bd.unwrap(), y.t_bd.unwrap());
            assert!(rel(tx, ty) <= SPLIT_VS_SINGLE, "{what}: {tx} vs {ty}");
            assert!(rel(x.q_bd.unwrap(), y.q_bd.unwrap()) <= SPLIT_VS_SINGLE);
            if ty < b {
                early += 1;
            } else {
                late += 1;
            }
        }
        assert!(early > 0 && late > 0, "{what}: boundary not inside the run");
    };
    check(&Problem::new(l, face, &pl, &split).unwrap(), "quadrature");
    check(
        &Problem::new(l, face, &pl, &split)
            .unwrap()
            .with_cumulative(&g_split),
        "closed form",
    );

    // A different second segment: the defects before the boundary, and the
    // order in which cells become defects, are unchanged.
    let step = stress(
        &Schedule::new(vec![held(4.0, b), held(5.0, LONG)]).unwrap(),
        T_HOT,
    );
    let p_step = Problem::new(l, face, &pl, &step).unwrap();
    let p_cv = Problem::new(l, face, &pl, &cv).unwrap();
    for sample in 0..16 {
        let (_, ev_step) = run_sample_with_events(&p_step, 3, sample);
        let (_, ev_cv) = run_sample_with_events(&p_cv, 3, sample);
        let n = ev_step.len().min(ev_cv.len());
        let cells = |ev: &[frenkel::integrator::Event]| -> Vec<u32> {
            ev[..n].iter().map(|e| e.cell).collect()
        };
        assert_eq!(cells(&ev_step), cells(&ev_cv));
        let before_b = |ev: &[frenkel::integrator::Event]| -> Vec<(u64, u32)> {
            ev.iter()
                .filter(|e| e.time < b)
                .map(|e| (e.time.to_bits(), e.cell))
                .collect()
        };
        assert_eq!(before_b(&ev_step), before_b(&ev_cv), "sample {sample}");
    }

    // Next-reaction path, boundary exactly at a sample's t_BD: the sample
    // breaks at the boundary, in the first segment, bit for bit.
    let cv = ConstantVoltage::new(2.5, T_OX, T_HOT).with_current_density(1.0e4);
    let p_cv = Problem::new(l, face, &hr, &cv).unwrap();
    let r_cv = run(&p_cv, 3, 0, SAMPLES).unwrap();
    let t0 = r_cv[0].t_bd.unwrap();
    let at = stress(
        &Schedule::new(vec![held(2.5, t0), held(3.0, LONG)]).unwrap(),
        T_HOT,
    )
    .with_current_density(1.0e4);
    let p_at = Problem::new(l, face, &hr, &at).unwrap();
    assert_eq!(p_at.path(), Path::NextReaction);
    let r_at = run(&p_at, 3, 0, 1).unwrap();
    assert_eq!(r_at[0].t_bd.unwrap().to_bits(), t0.to_bits());
    assert_eq!(r_at[0].last_defect, r_cv[0].last_defect);
    // CV-then-CV at one voltage on the next-reaction path.
    let split = stress(
        &Schedule::new(vec![held(2.5, median_t_bd(&r_cv)), held(2.5, LONG)]).unwrap(),
        T_HOT,
    )
    .with_current_density(1.0e4);
    let rs = run(&Problem::new(l, face, &hr, &split).unwrap(), 3, 0, SAMPLES).unwrap();
    for (x, y) in rs.iter().zip(&r_cv) {
        assert_eq!(x.last_defect, y.last_defect);
        assert!(rel(x.t_bd.unwrap(), y.t_bd.unwrap()) <= SPLIT_VS_SINGLE);
    }
}

/// `n` segments of `d` alternating in sign (`bipolar`) or not, the last
/// one [`LONG`]; magnitude `v`.
fn square_train(v: f64, d: f64, n: usize, bipolar: bool) -> Schedule {
    let segs = (0..n)
        .map(|k| {
            let sign = if bipolar && k % 2 == 1 { -1.0 } else { 1.0 };
            held(sign * v, if k + 1 == n { LONG } else { d })
        })
        .collect();
    Schedule::new(segs).unwrap()
}

#[test]
fn bipolar_pulse_trains_run_with_the_magnitude_convention() {
    let l = lattice(6);
    let face = NeighbourRule::Face;
    let pl = power_law();
    let em = e_model();

    // Polarity convention (assumed): a bipolar square train gives the
    // unipolar result bit for bit, as does driving conductor 1 instead.
    for (law, v, temp) in [
        (&pl as &dyn GenerationRate, 4.0, T_HOT),
        (&em as &dyn GenerationRate, 1.0, T_E),
    ] {
        let cv = ConstantVoltage::new(v, T_OX, temp);
        let d =
            median_t_bd(&run(&Problem::new(l, face, law, &cv).unwrap(), 5, 0, SAMPLES).unwrap())
                / 3.0;
        let uni = stress(&square_train(v, d, 5, false), temp);
        let bi = stress(&square_train(v, d, 5, true), temp);
        assert!(bi.is_piecewise_constant());
        assert_eq!(bi.bias(1.5 * d), -v);
        let swapped = Schedule::new(vec![Segment::new(
            LONG,
            [Terminal::held(0.0), Terminal::held(v)],
        )])
        .unwrap();
        let swapped = stress(&swapped, temp);
        assert_eq!(swapped.bias(1.0), -v);
        let one = stress(&Schedule::constant_voltage(v, LONG).unwrap(), temp);
        let res = |s: &ScheduledStress| {
            let p = Problem::new(l, face, law, s).unwrap();
            let rs = run(&p, 5, 0, SAMPLES).unwrap();
            assert!(rs.iter().all(|r| r.t_bd.is_some()), "{}", law.name());
            bits(&flatten(&rs, None))
        };
        assert_eq!(res(&uni), res(&bi), "{}", law.name());
        assert_eq!(res(&one), res(&swapped), "{}", law.name());
    }

    // A triangular bipolar train (+, then -) of linear segments, each
    // falling segment ending at 0 V: the closed-form Γ against quadrature,
    // and breakdown with both.
    let tri = |v: f64, d: f64| {
        Schedule::new(vec![
            linear(0.0, v, d),
            linear(v, 0.0, d),
            linear(0.0, -v, d),
            linear(-v, 0.0, d),
            linear(0.0, v, d),
            held(v, LONG),
        ])
        .unwrap()
    };
    let check = |law: &dyn GenerationRate,
                 s: &ScheduledStress,
                 gamma: &(dyn Fn(f64) -> f64 + Sync),
                 what: &str| {
        let gl = GaussLegendre::new(QUADRATURE_ORDER).unwrap();
        let bps: Vec<f64> = s.breakpoints().to_vec();
        for &t in &[0.3, 1.0, 1.7, 2.0, 2.5, 3.0, 4.0, 5.5, 8.0] {
            // Quadrature cut at the boundaries, as the integrator does.
            let mut edges = vec![0.0];
            edges.extend(bps.iter().copied().filter(|&b| b < t));
            edges.push(t);
            let mut q = 0.0;
            for w in edges.windows(2) {
                #[allow(clippy::cast_precision_loss)]
                let h = (w[1] - w[0]) / QUADRATURE_PANELS as f64;
                for p in 0..QUADRATURE_PANELS {
                    #[allow(clippy::cast_precision_loss)]
                    let lo = w[0] + h * p as f64;
                    q += gl.integrate(|x| law.rate(&s.drive(x, 0)), lo, lo + h);
                }
            }
            let c = gamma(t);
            assert!(
                rel(c, q) <= CLOSED_VS_QUADRATURE,
                "{what} t {t}: {c} vs {q}"
            );
        }
        let closed = Problem::new(lattice(6), face, law, s)
            .unwrap()
            .with_cumulative(gamma);
        let quad = Problem::new(lattice(6), face, law, s).unwrap();
        let a = run(&closed, 6, 0, SAMPLES).unwrap();
        let b = run(&quad, 6, 0, SAMPLES).unwrap();
        for (x, y) in a.iter().zip(&b) {
            assert_eq!(x.last_defect, y.last_defect, "{what}");
            let (tx, ty) = (x.t_bd.unwrap(), y.t_bd.unwrap());
            assert!(rel(tx, ty) <= CLOSED_VS_QUADRATURE, "{what}: {tx} vs {ty}");
        }
    };
    let s = stress(&tri(4.0, 1.0), T_HOT);
    assert_eq!(s.bias(2.5), -2.0);
    let g = s.power_law_cumulative(&pl);
    check(&pl, &s, &g, "power law");
    let s = stress(&tri(1.0, 1.0), T_E);
    let g = s.thermochemical_e_cumulative(&em);
    check(&em, &s, &g, "E model");
}

#[test]
fn pulse_train_then_open_ended_segment_runs_to_breakdown() {
    let l = lattice(6);
    let face = NeighbourRule::Face;
    let pl = power_law();

    // CV split at the median t_BD, the second half open-ended: the
    // single-segment t_BD to SPLIT_VS_SINGLE, every sample broken down.
    let cv = ConstantVoltage::new(4.0, T_OX, T_HOT);
    let single = run(&Problem::new(l, face, &pl, &cv).unwrap(), 5, 0, SAMPLES).unwrap();
    let b = median_t_bd(&single);
    let split = stress(
        &Schedule::new(vec![held(4.0, b), held(4.0, f64::INFINITY)]).unwrap(),
        T_HOT,
    );
    assert_eq!(split.end_time(), f64::INFINITY);
    assert_eq!(split.breakpoints(), &[b]);
    let g = split.power_law_cumulative(&pl);
    let p = Problem::new(l, face, &pl, &split)
        .unwrap()
        .with_cumulative(&g);
    for (x, y) in run(&p, 5, 0, SAMPLES).unwrap().iter().zip(&single) {
        assert_eq!(x.last_defect, y.last_defect);
        let (tx, ty) = (x.t_bd.unwrap(), y.t_bd.unwrap());
        assert!(rel(tx, ty) <= SPLIT_VS_SINGLE, "{tx} vs {ty}");
    }

    // A bipolar train at a low bias, then an open-ended ramp: every sample
    // breaks down in the ramp, and the closed-form Γ matches quadrature.
    let train = Schedule::new(vec![
        held(1.0, 0.5),
        held(-1.0, 0.5),
        held(1.0, 0.5),
        Segment::new(
            f64::INFINITY,
            [
                Terminal::Ramping {
                    start: 2.0,
                    rate: 0.5,
                },
                Terminal::held(0.0),
            ],
        ),
    ])
    .unwrap();
    let s = stress(&train, T_HOT);
    let g = s.power_law_cumulative(&pl);
    let quad = run(&Problem::new(l, face, &pl, &s).unwrap(), 5, 0, SAMPLES).unwrap();
    let closed = run(
        &Problem::new(l, face, &pl, &s).unwrap().with_cumulative(&g),
        5,
        0,
        SAMPLES,
    )
    .unwrap();
    for (x, y) in closed.iter().zip(&quad) {
        let (tx, ty) = (x.t_bd.unwrap(), y.t_bd.unwrap());
        assert!(rel(tx, ty) <= CLOSED_VS_QUADRATURE, "{tx} vs {ty}");
        assert!(tx > 1.5, "breaks down in the open-ended ramp");
        assert!(s.breakdown_bias(x).unwrap() > 2.0);
    }
}

#[test]
fn an_open_ended_hold_with_no_rate_neither_panics_nor_breaks_down() {
    let l = lattice(6);
    let face = NeighbourRule::Face;
    let pl = power_law();

    // A pulse, then rest forever: the stress is read at t = +inf (the
    // root bracket and the quadrature midpoint overflow), where a held
    // bias is v0, not v0 + 0 * inf = NaN.
    let pulse_then_rest =
        Schedule::new(vec![held(1.0, 1.0e-30), held(0.0, f64::INFINITY)]).unwrap();
    let s = stress(&pulse_then_rest, T_HOT);
    assert_eq!(s.bias(f64::INFINITY), 0.0);
    let g = s.power_law_cumulative(&pl);
    assert!(!g(f64::INFINITY).is_nan());
    let quad = run(&Problem::new(l, face, &pl, &s).unwrap(), 5, 0, SAMPLES).unwrap();
    let closed = run(
        &Problem::new(l, face, &pl, &s).unwrap().with_cumulative(&g),
        5,
        0,
        SAMPLES,
    )
    .unwrap();
    for r in quad.iter().chain(&closed) {
        assert_eq!(r.t_bd, None);
    }

    // A low-bias open tail whose rate underflows to zero: the same.
    let tail = Schedule::new(vec![held(1.0, 1.0e-30), held(1.0e-200, f64::INFINITY)]).unwrap();
    let s = stress(&tail, T_HOT);
    assert_eq!(s.bias(f64::INFINITY), 1.0e-200);
    let g = s.power_law_cumulative(&pl);
    assert!(!g(f64::INFINITY).is_nan());
    let quad = run(&Problem::new(l, face, &pl, &s).unwrap(), 5, 0, SAMPLES).unwrap();
    let closed = run(
        &Problem::new(l, face, &pl, &s).unwrap().with_cumulative(&g),
        5,
        0,
        SAMPLES,
    )
    .unwrap();
    for r in quad.iter().chain(&closed) {
        assert_eq!(r.t_bd, None);
    }
}

#[test]
fn compliance_is_inert_and_short_segments_run() {
    let l = lattice(6);
    let face = NeighbourRule::Face;
    let pl = power_law();
    let plain = stress(&square_train(4.0, 0.5, 4, true), T_HOT);
    let with = Schedule::new(
        square_train(4.0, 0.5, 4, true)
            .segments()
            .iter()
            .map(|s| s.clone().with_compliance(1e-6))
            .collect(),
    )
    .unwrap();
    assert_eq!(with.segments()[2].compliance(), Some(1e-6));
    let with = stress(&with, T_HOT);
    let res = |s: &ScheduledStress| {
        bits(&flatten(
            &run(&Problem::new(l, face, &pl, s).unwrap(), 1, 0, SAMPLES).unwrap(),
            None,
        ))
    };
    assert_eq!(res(&plain), res(&with));

    // A 1 ns segment at 6 V between two 4 V segments.
    let short = stress(
        &Schedule::new(vec![held(4.0, 0.25), held(6.0, 1e-9), held(4.0, LONG)]).unwrap(),
        T_HOT,
    );
    assert_eq!(short.breakpoints().len(), 2);
    assert_eq!(short.drive(0.25, 0).voltage, Some(6.0));
    assert_eq!(short.drive(0.25 + 1e-9, 0).voltage, Some(4.0));
    let g = short.power_law_cumulative(&pl);
    let rs = run(
        &Problem::new(l, face, &pl, &short)
            .unwrap()
            .with_cumulative(&g),
        1,
        0,
        SAMPLES,
    )
    .unwrap();
    assert!(rs.iter().all(|r| r.t_bd.is_some_and(f64::is_finite)));
}

#[test]
fn next_reaction_path_needs_constant_segments() {
    let l = lattice(6);
    let face = NeighbourRule::Face;
    let hr = HydrogenRelease::new();
    let train = stress(&square_train(2.5, 1e-3, 6, true), T_HOT).with_current_density(1.0e4);
    let p = Problem::new(l, face, &hr, &train).unwrap();
    assert_eq!(p.path(), Path::NextReaction);
    let rs = run(&p, 2, 0, SAMPLES).unwrap();
    assert!(rs.iter().all(|r| r.t_bd.is_some()));
    let ramped = stress(
        &Schedule::new(vec![held(2.5, 1.0), linear(2.5, 3.0, 1.0)]).unwrap(),
        T_HOT,
    )
    .with_current_density(1.0e4);
    assert_eq!(
        Problem::new(l, face, &hr, &ramped).unwrap_err(),
        IntegratorError::NotPiecewiseConstant
    );
}

#[test]
fn schedules_are_bit_identical_on_1_2_and_8_threads() {
    const N: u64 = 256;
    let l = lattice(6);
    let face = NeighbourRule::Face;
    let pl = power_law();
    let em = e_model();
    let oe = one_over_e();
    let hr = HydrogenRelease::new();

    let s = stress(&square_train(4.0, 0.05, 6, true), T_HOT).with_current_density(2.0);
    let g = s.power_law_cumulative(&pl);
    let p = Problem::new(l, face, &pl, &s).unwrap().with_cumulative(&g);
    assert_f64_bits_identical_across_threads(|| flatten(&run(&p, 7, 0, N).unwrap(), None));

    let s = stress(
        &Schedule::new(vec![
            linear(0.0, 1.0, 0.5),
            linear(-1.0, 0.0, 0.5),
            held(1.0, LONG),
        ])
        .unwrap(),
        T_E,
    );
    let g = s.thermochemical_e_cumulative(&em);
    let p = Problem::new(l, face, &em, &s).unwrap().with_cumulative(&g);
    assert_f64_bits_identical_across_threads(|| {
        flatten(&run(&p, u64::MAX, u32::MAX - 255, N).unwrap(), None)
    });

    // A bipolar train, then an open-ended ramp.
    let s = stress(
        &Schedule::new(vec![
            held(4.0, 0.05),
            held(-4.0, 0.05),
            Segment::new(
                f64::INFINITY,
                [
                    Terminal::Ramping {
                        start: 3.0,
                        rate: 1.0,
                    },
                    Terminal::held(0.0),
                ],
            ),
        ])
        .unwrap(),
        T_HOT,
    );
    let g = s.power_law_cumulative(&pl);
    let p = Problem::new(l, face, &pl, &s).unwrap().with_cumulative(&g);
    assert_f64_bits_identical_across_threads(|| flatten(&run(&p, 11, 0, N).unwrap(), None));

    let s = stress(&square_train(2.0, 0.1, 4, true), 300.0);
    let p = Problem::new(l, face, &oe, &s).unwrap();
    assert_f64_bits_identical_across_threads(|| flatten(&run(&p, 0, 0, N).unwrap(), None));

    let s = stress(&square_train(2.5, 1e-3, 6, true), T_HOT).with_current_density(1.0e4);
    let p = Problem::new(l, face, &hr, &s).unwrap();
    assert_f64_bits_identical_across_threads(|| flatten(&run(&p, 1, 0, N).unwrap(), None));
}

/// A separable law valid up to [`VMAX`] across the stack, with rate
/// `LAMBDA (1 + V / 1 V)`: illustrative and `assumed`, only its validity
/// matters here.
struct ValidToFive {
    params: [NamedParameter; 1],
}

/// Upper validity limit of [`ValidToFive`], V (assumed).
const VMAX: f64 = 5.0;

/// Rate scale of [`ValidToFive`], 1/s (assumed): small enough that no
/// sample breaks down within the schedules below, so each runs to its end.
const LAMBDA: f64 = 1.0e-12;

impl ValidToFive {
    fn new() -> Self {
        Self {
            params: [NamedParameter {
                name: "lambda_ref",
                parameter: Parameter::new(LAMBDA, "1/s", Source::Assumed, None),
            }],
        }
    }
}

impl GenerationRate for ValidToFive {
    fn name(&self) -> &'static str {
        "valid-to-five"
    }
    fn drive_kind(&self) -> DriveKind {
        DriveKind::Voltage
    }
    fn rate(&self, drive: &Drive) -> f64 {
        LAMBDA * (1.0 + drive.voltage.expect("checked"))
    }
    fn is_separable(&self) -> bool {
        true
    }
    fn parameters(&self) -> &[NamedParameter] {
        &self.params
    }
    fn validity(&self) -> Validity {
        Validity {
            voltage: Bounds::new(None, Some(VMAX)),
            ..Validity::UNBOUNDED
        }
    }
}

/// The voltages reported out of range by every sample of `schedule`, which
/// must all run to the end of the stress.
fn reported_voltages(schedule: &Schedule) -> Vec<Vec<f64>> {
    let law = ValidToFive::new();
    let s = stress(schedule, 300.0);
    let p = Problem::new(lattice(4), NeighbourRule::Face, &law, &s).unwrap();
    assert_eq!(p.path(), Path::TimeChange);
    run(&p, 3, 0, 16)
        .unwrap()
        .iter()
        .map(|r| {
            assert_eq!(r.t_bd, None);
            assert!(r.stress_failure.is_none());
            r.out_of_range
                .iter()
                .filter(|o| o.quantity == Quantity::Voltage)
                .map(|o| o.value)
                .collect()
        })
        .collect()
}

#[test]
fn a_peak_at_the_left_limit_of_a_boundary_is_reported() {
    // Ramp 0 -> 6 V, then 0 V: 6 V exists only as t -> 1⁻ (#141).
    let ramp_then_drop = Schedule::new(vec![linear(0.0, 6.0, 1.0), held(0.0, 1.0)]).unwrap();
    let s = stress(&ramp_then_drop, 300.0);
    assert_eq!(s.drive(1.0, 0).voltage, Some(0.0));
    assert_eq!(s.drive_before(1.0, 0).voltage, Some(6.0));
    for r in reported_voltages(&ramp_then_drop) {
        assert_eq!(r, [6.0]);
    }

    // A first segment ending at a boundary into a rising ramp: the left
    // limit is the first segment's end, here in range.
    let s = stress(
        &Schedule::new(vec![linear(1.0, 4.0, 1.0), linear(2.0, 4.5, 1.0)]).unwrap(),
        300.0,
    );
    assert_eq!(s.drive_before(1.0, 0).voltage, Some(4.0));
    assert_eq!(s.drive(1.0, 0).voltage, Some(2.0));
    // Inside a segment and at the end of the last one, the left limit is
    // the drive itself.
    for t in [0.0, 0.5, 1.5, 2.0, 3.0] {
        assert_eq!(s.drive_before(t, 0), s.drive(t, 0), "t = {t}");
    }

    // A jump with equal limits: one value, checked once, in range.
    let s = stress(
        &Schedule::new(vec![linear(1.0, 3.0, 1.0), linear(3.0, 1.0, 1.0)]).unwrap(),
        300.0,
    );
    assert_eq!(s.drive_before(1.0, 0), s.drive(1.0, 0));
}

#[test]
fn schedules_without_a_left_limit_peak_report_as_before() {
    // Constant, ramp and constant-segment schedules: the right limit at
    // each boundary already bounds every segment, so nothing new is found.
    for schedule in [
        Schedule::constant_voltage(4.0, 2.0).unwrap(),
        Schedule::voltage_ramp(1.0, 4.5, 2.0).unwrap(),
        Schedule::new(vec![held(4.0, 1.0), held(-3.0, 1.0), held(2.0, 1.0)]).unwrap(),
        Schedule::new(vec![linear(1.0, 4.0, 1.0), linear(4.0, 2.0, 1.0)]).unwrap(),
    ] {
        assert!(reported_voltages(&schedule).iter().all(Vec::is_empty));
    }
    // Out of range at a right limit is reported as before, once.
    let s = Schedule::new(vec![held(4.0, 1.0), held(7.0, 1.0), held(2.0, 1.0)]).unwrap();
    for r in reported_voltages(&s) {
        assert_eq!(r, [7.0]);
    }
}

// ---------------------------------------------------------------------
// #341: repeats, per-segment temperature, failure by segment, order.
// ---------------------------------------------------------------------

use frenkel::dbm_stats::{Proportion, Z_95};
use frenkel::stress::schedule::{failure_by_segment, repeat, ScheduleError, MAX_SEGMENTS};
use frenkel::stress::PulsedStress;

/// The `t_BD` of every sample, `None` if censored.
fn t_bds(rs: &[SampleResult]) -> Vec<Option<f64>> {
    rs.iter().map(|r| r.t_bd).collect()
}

/// A power of two at most `x`.
fn pow2_floor(x: f64) -> f64 {
    2.0_f64.powi(x.log2().floor() as i32)
}

#[test]
fn repeat_expands_to_ordinary_segments_and_is_capped() {
    let body = [held(2.0, 1.0), held(1.0, 2.0)];
    let r = repeat(&body, 3).unwrap();
    assert_eq!(r.len(), 6);
    assert_eq!(&r[2..4], &body);
    let s = Schedule::new(r).unwrap();
    assert_eq!(s.segment_ends(), &[1.0, 3.0, 4.0, 6.0, 7.0, 9.0]);
    assert_eq!(repeat(&body, 0), Err(ScheduleError::RepeatZero));
    assert_eq!(
        repeat(&body, (MAX_SEGMENTS / 2) as u64 + 1),
        Err(ScheduleError::TooManySegments)
    );
    assert_eq!(repeat(&body, u64::MAX), Err(ScheduleError::TooManySegments));
    assert_eq!(
        repeat(&body, (MAX_SEGMENTS / 2) as u64).unwrap().len(),
        MAX_SEGMENTS
    );
    // The cap also holds for a schedule built directly.
    let many = vec![held(1.0, 1.0); MAX_SEGMENTS + 1];
    assert_eq!(Schedule::new(many), Err(ScheduleError::TooManySegments));
    // An open-ended segment cannot be repeated: it would not be the last.
    let open = [held(1.0, f64::INFINITY)];
    assert_eq!(
        Schedule::new(repeat(&open, 2).unwrap()),
        Err(ScheduleError::Duration { segment: 0 })
    );
}

#[test]
fn a_segment_temperature_is_validated_and_used_for_that_segment() {
    for t in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            Schedule::new(vec![held(1.0, 1.0), held(1.0, 1.0).with_temperature(t)]),
            Err(ScheduleError::Temperature { segment: 1 })
        );
    }
    let s = Schedule::new(vec![held(3.0, 1.0), held(3.0, 1.0).with_temperature(450.0)]).unwrap();
    let st = stress(&s, 400.0);
    assert_eq!(st.drive(0.5, 0).temperature, 400.0);
    assert_eq!(st.drive(1.5, 0).temperature, 450.0);
    assert_eq!(st.drive_before(1.0, 0).temperature, 400.0);
    // Γ stays additive across the temperature step: the second segment's
    // contribution is the one-segment schedule's at its own temperature.
    let pl = power_law();
    let g = st.power_law_cumulative(&pl);
    let hot = stress(&Schedule::constant_voltage(3.0, 1.0).unwrap(), 450.0);
    let cold = stress(&Schedule::constant_voltage(3.0, 1.0).unwrap(), 400.0);
    let (gh, gc) = (
        hot.power_law_cumulative(&pl),
        cold.power_law_cumulative(&pl),
    );
    assert!(rel(g(2.0), gc(1.0) + gh(1.0)) <= 1e-14);
    assert!(gh(1.0) > gc(1.0));
}

/// Order independence for a law with no recovery: the hazard depends on
/// time only through `Γ`, which is a sum over segments, so the failure
/// fraction at the end of two segments does not depend on their order.
/// Estimated with common random numbers the broken-down set is the same
/// sample for sample (up to rounding at the end); with independent seeds the
/// two fractions agree within their combined statistical error.
#[test]
fn failure_fraction_after_two_segments_does_not_depend_on_their_order() {
    const N: u64 = 256;
    let l = lattice(6);
    let face = NeighbourRule::Face;
    let pl = power_law();

    let cv = ConstantVoltage::new(4.0, T_OX, T_HOT);
    let b = median_t_bd(&run(&Problem::new(l, face, &pl, &cv).unwrap(), 3, 0, SAMPLES).unwrap());
    // Segment A: 4 V for 0.5 b. Segment B: 3 V, long enough that its Γ is
    // 0.5 of the median Γ at 4 V; the schedule ends at the median Γ.
    let unit = |v: f64| {
        stress(&Schedule::constant_voltage(v, 1.0).unwrap(), T_HOT).power_law_cumulative(&pl)(1.0)
    };
    let d_b = 0.5 * b * unit(4.0) / unit(3.0);
    let (a, bb) = (held(4.0, 0.5 * b), held(3.0, d_b));
    let fraction = |first: &Segment, second: &Segment, seed: u64| {
        let s = stress(
            &Schedule::new(vec![first.clone(), second.clone()]).unwrap(),
            T_HOT,
        );
        let g = s.power_law_cumulative(&pl);
        let p = Problem::new(l, face, &pl, &s).unwrap().with_cumulative(&g);
        let rs = run(&p, seed, 0, N).unwrap();
        rs.iter().filter(|r| r.t_bd.is_some()).count() as u64
    };
    // Same random numbers: the same samples fail (one may differ at the
    // rounding of the very end).
    let (ab, ba) = (fraction(&a, &bb, 9), fraction(&bb, &a, 9));
    assert!(ab.abs_diff(ba) <= 1, "same seed: {ab} vs {ba}");
    assert!(ab > N / 10 && ab < N - N / 10, "informative fraction: {ab}");
    // Independent random numbers: within 4 standard errors of a difference.
    let (ab, ba) = (fraction(&a, &bb, 21), fraction(&bb, &a, 22));
    let p = (ab + ba) as f64 / (2.0 * N as f64);
    let se = (2.0 * p * (1.0 - p) / N as f64).sqrt();
    assert!(
        (ab as f64 - ba as f64).abs() / N as f64 <= 4.0 * se,
        "independent seeds: {ab} vs {ba}"
    );
}

#[test]
fn failure_by_segment_counts_to_the_segment_the_time_belongs_to() {
    let s = Schedule::new(vec![held(1.0, 1.0), held(1.0, 1.0), held(1.0, 2.0)]).unwrap();
    // 1.0 is a boundary: it belongs to segment 1, so it is not failed by the
    // end of segment 0.
    let t = [Some(0.5), Some(1.0), Some(1.5), Some(3.9), None];
    let (rows, seg) = failure_by_segment(&s, &t);
    assert_eq!(seg, vec![Some(0), Some(1), Some(1), Some(2), None]);
    let failed: Vec<u64> = rows.iter().map(|r| r.failed).collect();
    assert_eq!(failed, vec![1, 3, 4]);
    assert_eq!(
        rows.iter().map(|r| r.end).collect::<Vec<_>>(),
        vec![1.0, 2.0, 4.0]
    );
    assert!(rows.iter().all(|r| r.samples == 5));
    let w = Proportion {
        successes: 4,
        trials: 5,
    }
    .wilson(Z_95)
    .unwrap();
    assert_eq!(rows[2].interval, Some(w));
    assert_eq!(rows[2].fraction, Some(0.8));
    // No samples: no fraction, no interval.
    let (rows, seg) = failure_by_segment(&s, &[]);
    assert!(seg.is_empty());
    assert!(rows
        .iter()
        .all(|r| r.fraction.is_none() && r.interval.is_none()));
    // An open-ended last segment has no censoring: every sample breaks down.
    let open = Schedule::new(vec![held(1.0, 1.0), held(1.0, f64::INFINITY)]).unwrap();
    let (rows, _) = failure_by_segment(&open, &[Some(0.5), Some(7.0)]);
    assert_eq!(rows[1].end, f64::INFINITY);
    assert_eq!(rows[1].failed, 2);
}

/// A schedule that restates a `PulsedStress` (dyadic period and duty, so
/// the edges `k P + D P` and `(k + 1) P` of the pulse and the running
/// sum of the schedule's durations are the same doubles) reproduces it bit
/// for bit, on the integrator's quadrature path.
#[test]
fn a_schedule_restating_a_pulsed_stress_reproduces_it_bit_for_bit() {
    let l = lattice(6);
    let face = NeighbourRule::Face;
    let pl = power_law();
    let cv = ConstantVoltage::new(4.0, T_OX, T_HOT);
    let b = median_t_bd(&run(&Problem::new(l, face, &pl, &cv).unwrap(), 3, 0, SAMPLES).unwrap());
    let period = pow2_floor(b / 6.0);
    let periods = 16_usize;
    let horizon = period * periods as f64;
    let pulsed = PulsedStress::new(period, 0.5, 4.0, 1.0, T_OX, T_HOT, horizon).unwrap();
    let body = [held(4.0, 0.5 * period), held(1.0, 0.5 * period)];
    let sched = stress(
        &Schedule::new(repeat(&body, periods as u64).unwrap()).unwrap(),
        T_HOT,
    );
    assert_eq!(sched.breakpoints(), pulsed.breakpoints());
    assert_eq!(sched.end_time(), pulsed.end_time());
    for seed in [1, 2, 3] {
        let a = run(&Problem::new(l, face, &pl, &pulsed).unwrap(), seed, 0, 128).unwrap();
        let s = run(&Problem::new(l, face, &pl, &sched).unwrap(), seed, 0, 128).unwrap();
        assert!(a.iter().any(|r| r.t_bd.is_some()), "informative run");
        assert_eq!(
            bits(&flatten(&a, None)),
            bits(&flatten(&s, None)),
            "seed {seed}"
        );
        assert_eq!(
            a.iter().map(|r| r.t_bd.is_some()).collect::<Vec<_>>(),
            s.iter().map(|r| r.t_bd.is_some()).collect::<Vec<_>>()
        );
    }
}

/// With the closed forms the two stresses sum `Γ` in a different order
/// (`PulsedStress::cumulative` forms `g_on (n D P + …) + g_off (…)`, the
/// schedule accumulates segment by segment), so bit identity is not
/// expected; the measured difference is bounded here. Measured (design note
/// §5): over the 43 samples that broke down in both runs, 41 agree exactly and
/// the largest relative difference is 3.6089e-16, about 1.6 `f64::EPSILON`;
/// the bound is 1e-15, a margin of about 2.8 over that.
#[test]
fn closed_form_schedule_matches_the_pulsed_closed_form_to_rounding() {
    const CLOSED_PULSED: f64 = 1.0e-15;
    let l = lattice(6);
    let face = NeighbourRule::Face;
    let pl = power_law();
    let cv = ConstantVoltage::new(4.0, T_OX, T_HOT);
    let b = median_t_bd(&run(&Problem::new(l, face, &pl, &cv).unwrap(), 3, 0, SAMPLES).unwrap());
    let period = 0.1234567 * b;
    let periods = 40_usize;
    let pulsed =
        PulsedStress::new(period, 0.3, 4.0, 1.0, T_OX, T_HOT, period * periods as f64).unwrap();
    let body = [held(4.0, 0.3 * period), held(1.0, 0.7 * period)];
    let sched = stress(
        &Schedule::new(repeat(&body, periods as u64).unwrap()).unwrap(),
        T_HOT,
    );
    let (gp, gs) = (pulsed.cumulative(&pl), sched.power_law_cumulative(&pl));
    let a = run(
        &Problem::new(l, face, &pl, &pulsed)
            .unwrap()
            .with_cumulative(&gp),
        4,
        0,
        64,
    )
    .unwrap();
    let s = run(
        &Problem::new(l, face, &pl, &sched)
            .unwrap()
            .with_cumulative(&gs),
        4,
        0,
        64,
    )
    .unwrap();
    let mut compared = 0;
    for (x, y) in a.iter().zip(&s) {
        // Edges differ in the last bits, so a sample within rounding of the
        // end could flip; compare those that broke down in both.
        if let (Some(tx), Some(ty)) = (x.t_bd, y.t_bd) {
            assert!(rel(tx, ty) <= CLOSED_PULSED, "{tx} vs {ty}");
            compared += 1;
        }
    }
    assert!(compared > 32, "only {compared} compared");
}

#[test]
fn schedules_with_repeats_and_temperatures_are_bit_identical_on_1_2_and_8_threads() {
    const N: u64 = 256;
    let l = lattice(6);
    let pl = power_law();
    let body = [
        held(4.0, 0.02),
        held(2.0, 0.5).with_temperature(T_HOT + 20.0),
    ];
    let mut segs = repeat(&body, 4).unwrap();
    segs.push(held(3.0, LONG).with_temperature(T_HOT));
    let s = stress(&Schedule::new(segs).unwrap(), T_HOT);
    let g = s.power_law_cumulative(&pl);
    let p = Problem::new(l, NeighbourRule::Face, &pl, &s)
        .unwrap()
        .with_cumulative(&g);
    assert_f64_bits_identical_across_threads(|| flatten(&run(&p, 5, 0, N).unwrap(), None));
    // The failure report is a function of the samples alone.
    assert_f64_bits_identical_across_threads(|| {
        let rs = run(&p, 5, 0, N).unwrap();
        let (rows, _) = failure_by_segment(
            &Schedule::new(repeat(&body, 4).unwrap()).unwrap(),
            &t_bds(&rs),
        );
        rows.iter()
            .flat_map(|r| [r.fraction.unwrap_or(f64::NAN), r.interval.unwrap().lower])
            .collect::<Vec<_>>()
    });
}

/// The equivalent-time conversion between two voltages at one temperature
/// (`docs/design/m9-schedule.md`, section 4): a dwell `d_b` at `V_b` does
/// the damage of `d_a = d_b (V_b / V_a)^n` at `V_a` under the power law
/// (Wu et al. 2002, Eq. (4), `n = 44`), and
/// `d_a = d_b exp(γ (E_b − E_a))` under the E model (McPherson and Mogul
/// 1998, Eqs. (25) and (27), `γ = p_eff / kT`), because `Γ = g d` in a
/// constant segment and `g` is the law's rate.
#[test]
fn equivalent_time_conversions_match_the_closed_form_gamma() {
    let pl = power_law();
    let (va, vb, db) = (4.0_f64, 3.0_f64, 2.0_f64);
    let n = frenkel::kinetics::power_law::N_REF.value();
    let gamma_at = |v: f64, d: f64| {
        stress(&Schedule::constant_voltage(v, d).unwrap(), T_HOT).power_law_cumulative(&pl)(d)
    };
    let da = db * (vb / va).powf(n);
    assert!(rel(gamma_at(va, da), gamma_at(vb, db)) <= 1e-12);

    let em = e_model();
    let (va, vb) = (1.0_f64, 0.5_f64);
    let gamma = em.gamma(T_E);
    let da = db * (gamma * (vb - va) / T_OX).exp();
    let gamma_e = |v: f64, d: f64| {
        stress(&Schedule::constant_voltage(v, d).unwrap(), T_E).thermochemical_e_cumulative(&em)(d)
    };
    assert!(rel(gamma_e(va, da), gamma_e(vb, db)) <= 1e-12);
}

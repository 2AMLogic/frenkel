//! Unipolar pulsed stress (`frenkel::stress::PulsedStress`, M9 first slice).
//!
//! Checked here:
//!
//! - the edges are exact, and the drive is right-continuous with a left
//!   limit (`drive_before`) at each edge;
//! - the closed-form `Γ` equals the integrator's quadrature over the same
//!   breakpoints;
//! - the duty-cycle factor: with `g(V_off) = 0`, no recovery and no
//!   frequency term, `t_BD = t_DC / D` for `P ≪ t_DC / D`. Per sample, with
//!   shared random numbers, `−D (1 − D) P ≤ D t_pulsed − t_DC ≤ 0`; over many
//!   samples the mean ratio agrees with `1 / D` within its standard error.
//!   This is the first factor of McPherson, AIP Advances 13, 055217 (2023),
//!   Eq. (20) (mark `[unchecked]`, see `docs/data-provenance.md`);
//! - `D = 1` is the constant voltage, bit for bit;
//! - results are bit-identical on 1, 2 and 8 threads.
//!
//! All stress values and the period are illustrative and `assumed`
//! (`docs/data-provenance.md`).

mod common;

use frenkel::integrator::{run, Problem, Stress};
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::kinetics::GenerationRate;
use frenkel::lattice::NeighbourRule;
use frenkel::stress::{ConstantVoltage, PulsedStress};
use frenkel::testing::assert_f64_bits_identical_across_threads;

const T_OX: f64 = 2.0e-9;
const T_HOT: f64 = 413.15;
const V_ON: f64 = 4.0;

fn law() -> PowerLaw {
    PowerLaw::new(T_OX).unwrap()
}

/// Period, s, small against `t_DC / D` (`t_DC` is 0.05 to 0.5 s here).
/// Assumed.
const PERIOD: f64 = 1.0e-3;

/// Horizon, s: far past every breakdown time, and 60 000 edges at `PERIOD`.
/// Assumed.
const HORIZON: f64 = 30.0;

const SAMPLES: u64 = 400;

/// Confidence of the statistical check: 3.5 standard errors of the
/// difference (two-sided level about 5e-4 per duty). Assumed.
const Z: f64 = 3.5;

fn pulsed(duty: f64) -> PulsedStress {
    PulsedStress::new(PERIOD, duty, V_ON, 0.0, T_OX, T_HOT, HORIZON).unwrap()
}

/// `t_BD` of `SAMPLES` samples with the closed-form `Γ` (the quadrature over
/// 60 000 edges is checked against it in
/// `closed_form_gamma_matches_the_quadrature`).
fn t_bds(stress: &dyn Stress, gamma: &(dyn Fn(f64) -> f64 + Sync), seed: u64) -> Vec<f64> {
    let law = law();
    let p = Problem::new(common::lattice(6, 2), NeighbourRule::Face, &law, stress)
        .unwrap()
        .with_cumulative(gamma);
    run(&p, seed, 0, SAMPLES)
        .unwrap()
        .iter()
        .map(|r| r.t_bd.expect("breaks down before the horizon"))
        .collect()
}

fn mean_and_se(x: &[f64]) -> (f64, f64) {
    #[allow(clippy::cast_precision_loss)]
    let n = x.len() as f64;
    let m = x.iter().sum::<f64>() / n;
    let var = x.iter().map(|v| (v - m).powi(2)).sum::<f64>() / (n - 1.0);
    (m, (var / n).sqrt())
}

#[test]
fn edges_are_exact_and_the_drive_jumps_at_them() {
    let s = PulsedStress::new(0.1, 0.3, 4.0, 1.0, T_OX, T_HOT, 1.0).unwrap();
    let b = s.breakpoints();
    // Falling at k P + D P, rising at (k + 1) P, each from the integer k.
    for (k, pair) in (0_u32..).zip(b.chunks(2)) {
        let kf = f64::from(k);
        assert_eq!(pair[0].to_bits(), (kf * 0.1 + 0.3 * 0.1).to_bits());
        if let Some(rise) = pair.get(1) {
            assert_eq!(rise.to_bits(), ((kf + 1.0) * 0.1).to_bits());
        }
    }
    assert!(b.windows(2).all(|w| w[0] < w[1]));
    assert!(b.iter().all(|&e| e > 0.0 && e < 1.0));
    // 10 periods, each with a falling and a rising edge, minus the edges at
    // or after the horizon: the last rising edge is 1.0 itself.
    assert_eq!(b.len(), 19);
    assert_eq!(s.end_time(), 1.0);
    for &e in b {
        let (before, after) = (s.drive_before(e, 0), s.drive(e, 0));
        assert_ne!(before.voltage, after.voltage, "edge {e}");
        // Just either side of the edge the drive is the same.
        let below = f64::from_bits(e.to_bits() - 1);
        assert_eq!(s.drive(below, 0).voltage, before.voltage);
        assert_eq!(s.drive_before(below, 0).voltage, before.voltage);
    }
    assert_eq!(s.drive(0.0, 0).voltage, Some(4.0));
    assert_eq!(s.drive(b[0], 0).voltage, Some(1.0));
    assert_eq!(s.drive_before(b[0], 0).voltage, Some(4.0));
    assert_eq!(s.drive(b[1], 0).voltage, Some(4.0));
    assert_eq!(s.drive_before(b[1], 0).voltage, Some(1.0));
    assert_eq!(s.drive(b[0], 0).field, Some(1.0 / T_OX));
}

#[test]
fn invalid_input_is_an_error() {
    let new = |p, d, on, off, h| PulsedStress::new(p, d, on, off, T_OX, T_HOT, h);
    assert_eq!(new(0.0, 0.5, 4.0, 0.0, 1.0).unwrap_err().name, "period");
    assert_eq!(new(-1.0, 0.5, 4.0, 0.0, 1.0).unwrap_err().name, "period");
    assert_eq!(
        new(f64::NAN, 0.5, 4.0, 0.0, 1.0).unwrap_err().name,
        "period"
    );
    assert_eq!(new(1.0, 0.0, 4.0, 0.0, 1.0).unwrap_err().name, "duty");
    assert_eq!(new(1.0, 1.5, 4.0, 0.0, 1.0).unwrap_err().name, "duty");
    assert_eq!(new(1.0, f64::NAN, 4.0, 0.0, 1.0).unwrap_err().name, "duty");
    assert_eq!(new(1.0, 0.5, -4.0, 0.0, 1.0).unwrap_err().name, "V_on");
    assert_eq!(
        new(1.0, 0.5, 4.0, f64::INFINITY, 1.0).unwrap_err().name,
        "V_off"
    );
    assert_eq!(new(1.0, 0.5, 4.0, 0.0, 0.0).unwrap_err().name, "horizon");
    assert_eq!(
        new(1.0, 0.5, 4.0, 0.0, f64::INFINITY).unwrap_err().name,
        "horizon"
    );
    assert_eq!(
        PulsedStress::new(1.0, 0.5, 4.0, 0.0, 0.0, T_HOT, 1.0)
            .unwrap_err()
            .name,
        "t_ox"
    );
    assert_eq!(
        PulsedStress::new(1.0, 0.5, 4.0, 0.0, T_OX, 0.0, 1.0)
            .unwrap_err()
            .name,
        "T"
    );
    // Edge-count cap: 100 000 edges is 50 000 periods.
    assert!(new(1.0, 0.5, 4.0, 0.0, 49_999.0).is_ok());
    assert_eq!(
        new(1.0, 0.5, 4.0, 0.0, 50_001.0).unwrap_err().name,
        "horizon"
    );
    // An on time that vanishes against the period does not resolve.
    assert_eq!(new(1.0, 1.0e-300, 4.0, 0.0, 10.0).unwrap_err().name, "duty");
}

#[test]
fn closed_form_gamma_matches_the_quadrature() {
    let law = law();
    let s = PulsedStress::new(0.1, 0.4, 4.0, 2.0, T_OX, T_HOT, 5.0).unwrap();
    let gamma = s.cumulative(&law);
    let (g_on, g_off) = (law.rate(&s.drive(0.0, 0)), law.rate(&s.drive(0.15, 0)));
    assert!(g_on > g_off && g_off > 0.0);
    // One whole period, and into the next on and off phases.
    let period = 0.1;
    assert!(common::rel(gamma(period), g_on * 0.04 + g_off * 0.06) < 1e-14);
    assert!(common::rel(gamma(0.02), g_on * 0.02) < 1e-14);
    assert!(common::rel(gamma(0.17), g_on * 0.08 + g_off * 0.09) < 1e-14);
    assert_eq!(gamma(0.0), 0.0);
    // Through t_BD: quadrature over the edges against the closed form.
    let quad = Problem::new(common::lattice(6, 2), NeighbourRule::Face, &law, &s).unwrap();
    let closed = Problem::new(common::lattice(6, 2), NeighbourRule::Face, &law, &s)
        .unwrap()
        .with_cumulative(&gamma);
    let a = run(&quad, 3, 0, 16).unwrap();
    let b = run(&closed, 3, 0, 16).unwrap();
    for (x, y) in a.iter().zip(&b) {
        let (x, y) = (x.t_bd.unwrap(), y.t_bd.unwrap());
        assert!(common::rel(x, y) < 1e-9, "{x} vs {y}");
    }
}

#[test]
fn full_duty_is_the_constant_voltage_bit_for_bit() {
    let law = law();
    let cv = ConstantVoltage::new(V_ON, T_OX, T_HOT);
    let s = pulsed(1.0);
    assert!(s.breakpoints().is_empty());
    let (g_cv, g_p) = (cv.cumulative(&law), s.cumulative(&law));
    let a = Problem::new(common::lattice(6, 2), NeighbourRule::Face, &law, &cv)
        .unwrap()
        .with_cumulative(&g_cv);
    let b = Problem::new(common::lattice(6, 2), NeighbourRule::Face, &law, &s)
        .unwrap()
        .with_cumulative(&g_p);
    let (ra, rb) = (run(&a, 9, 0, 32).unwrap(), run(&b, 9, 0, 32).unwrap());
    for (x, y) in ra.iter().zip(&rb) {
        assert_eq!(x.t_bd.unwrap().to_bits(), y.t_bd.unwrap().to_bits());
    }
}

#[test]
fn breakdown_on_an_edge_and_a_horizon_inside_a_period() {
    let law = law();
    let cv = ConstantVoltage::new(V_ON, T_OX, T_HOT);
    let t_dc = t_bds(&cv, &cv.cumulative(&law), 5)[0];
    // On time D P a hair (1e-6 relative) above t_DC: the breakdown is just
    // before the first falling edge. A hair below: Γ stops short of the
    // threshold at that edge, sits flat through the off time, and the sample
    // breaks down a hair into the next on phase, at about 2 t_DC. An edge
    // placed with a time-step error of that size would swap the two.
    for (scale, expected) in [(1.0 + 1.0e-6, t_dc), (1.0 - 1.0e-6, 2.0 * t_dc)] {
        let s = PulsedStress::new(2.0 * scale * t_dc, 0.5, V_ON, 0.0, T_OX, T_HOT, 10.0).unwrap();
        let p = Problem::new(common::lattice(6, 2), NeighbourRule::Face, &law, &s).unwrap();
        let t = run(&p, 5, 0, 1).unwrap()[0].t_bd.unwrap();
        assert!(
            common::rel(t, expected) < 1e-5,
            "{scale}: {t} vs {expected}"
        );
    }
    // A horizon that ends mid-period, before the breakdown: not broken down.
    let s = PulsedStress::new(0.1, 0.5, V_ON, 0.0, T_OX, T_HOT, 0.025).unwrap();
    let p = Problem::new(common::lattice(6, 2), NeighbourRule::Face, &law, &s).unwrap();
    assert_eq!(run(&p, 5, 0, 1).unwrap()[0].t_bd, None);
}

#[test]
fn duty_cycle_factor_per_sample_and_in_the_mean() {
    let cv = ConstantVoltage::new(V_ON, T_OX, T_HOT);
    let law = law();
    let g_dc = cv.cumulative(&law);
    let dc = t_bds(&cv, &g_dc, 11);
    let dc_other = t_bds(&cv, &g_dc, 12);
    for duty in [0.1, 0.3, 0.5, 0.7, 0.9] {
        let s = pulsed(duty);
        let g = s.cumulative(&law);
        // Common random numbers: the same seed, so sample i has the same
        // variates, and breakdown happens at the same accumulated on time
        // `t_DC`. The on time by `t` is `D t + s(t)` with the sawtooth
        // `s = (1 - D) r` for `r <= D P` and `D P - D r` after, `r = t mod P`,
        // so `0 <= s <= D (1 - D) P`. Hence `D t_pulsed - t_DC = -s` lies in
        // `[-D (1 - D) P, 0]` (to the root-solve tolerance, 1e-9 relative).
        let same = t_bds(&s, &g, 11);
        let bound = duty * (1.0 - duty) * PERIOD;
        for (tp, td) in same.iter().zip(&dc) {
            let excess = duty * tp - td;
            let slack = 1.0e-9 * td;
            assert!(
                excess <= slack && excess >= -bound - slack,
                "D {duty}: excess {excess:e}, bound {bound:e}"
            );
        }
        // Independent seeds: mean `D t_pulsed` against mean `t_DC`, to
        // `Z` standard errors of the difference.
        let (mp, sp) = mean_and_se(&t_bds(&s, &g, 13));
        let (md, sd) = mean_and_se(&dc_other);
        let se = (duty * duty * sp * sp + sd * sd).sqrt();
        assert!(
            (duty * mp - md).abs() <= Z * se + duty * (1.0 - duty) * PERIOD,
            "D {duty}: {} vs {md}, se {se}",
            duty * mp
        );
    }
}

#[test]
fn pulsed_runs_are_bit_identical_across_thread_counts() {
    let law = law();
    let s = pulsed(0.3);
    let g = s.cumulative(&law);
    let out = assert_f64_bits_identical_across_threads(|| t_bds(&s, &g, 21));
    assert_eq!(out.len() as u64, SAMPLES);
}

//! The frequency term of pulsed stress (`frenkel::stress::FrequencyTerm`,
//! M9 clause (b)): McPherson, AIP Advances 13, 055217 (2023),
//! doi:10.1063/5.0150268, Eqs. (16), (18)-(20) and Fig. 19 (mark `[read]`).
//!
//! Checked here:
//!
//! - **A** (no Monte Carlo): the lifetime ratio the code gives, from the
//!   thermochemical-E rate at the scaled field, equals Eq. (20)'s
//!   exponential, which this file codes independently;
//! - **B** (the acceptance test): at 125 C and 50 % duty the log-log slope of
//!   the Monte Carlo mean `t_BD` from 1 kHz to 1 GHz is within 3.5 standard
//!   errors of Eq. (20)'s slope at 6, 8, 10 and 12 MV/cm;
//! - **C** (no Monte Carlo): Eq. (20)'s slopes are within 0.01 of Fig. 19's
//!   m = 0.14, 0.19, 0.24, 0.29. B and C are separate checks: the Monte Carlo
//!   noise of B is not added to the 0.01 band of C;
//! - the off state, the 1/D identity with the term on, `D = 1`, the refused
//!   ranges and laws, and bit-identity on 1, 2 and 8 threads.
//!
//! The exponent `n` is calibrated to the only data the paper compares with
//! (Arabi 2022, secondhand), so this checks the implementation, not the
//! physics. All other inputs are illustrative and `assumed`
//! (`docs/data-provenance.md`).

mod common;

use frenkel::constants::{BOLTZMANN, ELEMENTARY_CHARGE};
use frenkel::integrator::{run, Problem, Stress};
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::kinetics::thermochemical_e::ThermochemicalE;
use frenkel::kinetics::GenerationRate;
use frenkel::lattice::NeighbourRule;
use frenkel::stress::{FrequencyTerm, PulsedStress, MCPHERSON2023_P0};
use frenkel::testing::assert_f64_bits_identical_across_threads;

const T_OX: f64 = 2.0e-9;
/// 125 C.
const T: f64 = 398.15;
const DUTY: f64 = 0.5;
const F0: f64 = 1.0e3;
const F_MAX: f64 = 1.0e9;
/// Horizon, s: far past every breakdown time (the longest is well under
/// 1e4 s). Assumed.
const HORIZON: f64 = 1.0e6;
const FIELDS_MV_CM: [f64; 4] = [6.0, 8.0, 10.0, 12.0];
/// Fig. 19's slopes, read from the figure.
const FIG19_M: [f64; 4] = [0.14, 0.19, 0.24, 0.29];
/// Eq. (20)'s slopes as the issue states them (hand arithmetic, checked
/// below against the formula).
const EQ20_M: [f64; 4] = [0.148, 0.197, 0.247, 0.296];

/// Assumed: from a measured spread, see `sample_spread_is_measured`.
const SAMPLES: u64 = 400;
const Z: f64 = 3.5;

fn volts(mv_cm: f64) -> f64 {
    mv_cm * 1.0e8 * T_OX
}

fn dh0() -> f64 {
    // 2.4 eV, the value of McPherson 2023 as recorded on #213.
    2.4 * ELEMENTARY_CHARGE.value()
}

/// The law for the term: `L = L(f0)`, `p0` of the paper. `lambda_ref` is a
/// calibration constant that cancels in every ratio (`assumed`, 1/s) and
/// `E_ref`, `T_ref` are set to the test condition so the rate at `f0` is
/// `lambda_ref`.
fn law(term: &FrequencyTerm, field: f64) -> ThermochemicalE {
    ThermochemicalE::new(
        common::p(1.0, "1/s"),
        common::p(field, "V/m"),
        common::p(T, "K"),
        common::p(dh0(), "J"),
        MCPHERSON2023_P0,
        term.reference_local_field_factor(),
    )
    .unwrap()
}

fn pulsed(freq: f64, duty: f64, mv_cm: f64, term: &FrequencyTerm) -> PulsedStress {
    PulsedStress::without_edges(1.0 / freq, duty, volts(mv_cm), 0.0, T_OX, T, HORIZON)
        .unwrap()
        .with_frequency_term(*term)
        .unwrap()
}

/// Eq. (20)'s exponential, coded from the paper independently of the
/// library: `exp{eps_r [1 - (f0/f)^n] p0 E / (3 kT)}`.
fn eq20_factor(freq: f64, mv_cm: f64) -> f64 {
    let (eps, n) = (4.0, 0.01);
    let p0_e = MCPHERSON2023_P0.value() * mv_cm * 1.0e8;
    (eps * (1.0 - (F0 / freq).powf(n)) * p0_e / (3.0 * BOLTZMANN.value() * T)).exp()
}

fn eq20_slope(mv_cm: f64) -> f64 {
    eq20_factor(F_MAX, mv_cm).ln() / (F_MAX / F0).ln()
}

fn t_bds(s: &PulsedStress, law: &ThermochemicalE, seed: u64) -> Vec<f64> {
    let gamma = s.cumulative(law);
    let p = Problem::new(common::lattice(6, 2), NeighbourRule::Face, law, s)
        .unwrap()
        .with_cumulative(&gamma);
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
fn test_a_code_ratio_equals_eq_20() {
    let term = FrequencyTerm::mcpherson_2023();
    for mv_cm in FIELDS_MV_CM {
        let law = law(&term, mv_cm * 1.0e8);
        let g_f0 = law.rate(&pulsed(F0, DUTY, mv_cm, &term).drive(0.0, 0));
        for f in [1.0e3, 1.0e4, 1.0e6, 1.0e8, F_MAX] {
            let g_f = law.rate(&pulsed(f, DUTY, mv_cm, &term).drive(0.0, 0));
            let ratio = g_f0 / g_f; // lifetime ratio, t(f) / t(f0)
            let want = eq20_factor(f, mv_cm);
            assert!(
                common::rel(ratio, want) < 1e-10,
                "{mv_cm} MV/cm, {f} Hz: {ratio} vs {want}"
            );
        }
    }
}

#[test]
fn test_c_eq_20_slopes_are_within_0_01_of_fig_19() {
    for ((mv_cm, fig), stated) in FIELDS_MV_CM.iter().zip(FIG19_M).zip(EQ20_M) {
        let m = eq20_slope(*mv_cm);
        println!("{mv_cm} MV/cm: Eq. (20) slope {m:.4}, Fig. 19 {fig}");
        assert!((m - fig).abs() <= 0.01, "{mv_cm}: {m} vs {fig}");
        assert!((m - stated).abs() < 5e-4, "{mv_cm}: {m} vs {stated}");
    }
}

/// Mean `t_BD` at `freq` and its standard error.
fn mean_tf(freq: f64, mv_cm: f64, seed: u64) -> (f64, f64) {
    let term = FrequencyTerm::mcpherson_2023();
    let law = law(&term, mv_cm * 1.0e8);
    mean_and_se(&t_bds(&pulsed(freq, DUTY, mv_cm, &term), &law, seed))
}

#[test]
fn sample_spread_is_measured() {
    // The coefficient of variation of `t_BD` sets the sample count: the
    // slope's standard error is about `sqrt(2) CV / sqrt(N) / ln(1e6)`.
    let (m, se) = mean_tf(F0, 6.0, 41);
    #[allow(clippy::cast_precision_loss)]
    let cv = se * (SAMPLES as f64).sqrt() / m;
    let slope_se = 2.0_f64.sqrt() * se / m / (F_MAX / F0).ln();
    println!("CV of t_BD {cv:.3}; slope standard error {slope_se:.4} at N = {SAMPLES}");
    assert!(slope_se < 0.01, "too few samples: slope se {slope_se}");
}

#[test]
fn test_b_monte_carlo_slope_matches_eq_20() {
    for mv_cm in FIELDS_MV_CM {
        // Independent seeds at the two ends: the standard error of the slope
        // then comes from the two means (conservative against the shared
        // random numbers, which would cancel most of the noise).
        let (m1, s1) = mean_tf(F0, mv_cm, 31);
        let (m2, s2) = mean_tf(F_MAX, mv_cm, 32);
        let ln_f = (F_MAX / F0).ln();
        let slope = (m2 / m1).ln() / ln_f;
        let se = ((s1 / m1).powi(2) + (s2 / m2).powi(2)).sqrt() / ln_f;
        let want = eq20_slope(mv_cm);
        println!("{mv_cm} MV/cm: slope {slope:.4} +- {se:.4}, Eq. (20) {want:.4}");
        assert!(
            (slope - want).abs() <= Z * se,
            "{mv_cm} MV/cm: {slope} vs {want}, se {se}"
        );
    }
}

#[test]
fn off_state_generation_is_negligible() {
    let term = FrequencyTerm::mcpherson_2023();
    for mv_cm in [6.0, 12.0] {
        let law = law(&term, mv_cm * 1.0e8);
        let s = pulsed(F0, DUTY, mv_cm, &term);
        let (on, off) = (s.drive(0.0, 0), s.drive(0.75e-3, 0));
        assert_eq!(off.field, Some(0.0));
        let ratio = law.rate(&off) / law.rate(&on);
        // `g_off / g_on = exp(-p_eff E / kT)`, `p_eff = 13.6 e A`.
        let want = (-law.gamma(T) * on.field.unwrap()).exp();
        println!("{mv_cm} MV/cm: g_off/g_on = {ratio:e}");
        assert!(common::rel(ratio, want) < 1e-9, "{ratio:e} vs {want:e}");
        assert!(ratio < 1e-10);
    }
}

#[test]
fn one_over_d_holds_per_sample_with_the_term_on() {
    let term = FrequencyTerm::mcpherson_2023();
    let (freq, mv_cm) = (1.0e6, 6.0);
    let law = law(&term, mv_cm * 1.0e8);
    // `D = 1` with the term on is the DC reference at the scaled field.
    let dc = pulsed(freq, 1.0, mv_cm, &term);
    let s = pulsed(freq, DUTY, mv_cm, &term);
    let t_dc = t_bds(&dc, &law, 11);
    let t_p = t_bds(&s, &law, 11);
    let bound = DUTY * (1.0 - DUTY) / freq;
    for (tp, td) in t_p.iter().zip(&t_dc) {
        let excess = DUTY * tp - td;
        let slack = 1.0e-9 * td;
        assert!(
            excess <= slack && excess >= -bound - slack,
            "excess {excess:e}, bound {bound:e}"
        );
    }
}

#[test]
fn full_duty_is_constant_at_the_scaled_field() {
    let term = FrequencyTerm::mcpherson_2023();
    let s = pulsed(1.0e9, 1.0, 12.0, &term);
    assert!(s.breakpoints().is_empty());
    let want = 1.2e9 * term.field_scale(1.0e9);
    for t in [0.0, 1.0e-9, 0.37, 5.0e3] {
        assert_eq!(s.drive(t, 0).field, Some(want));
        assert_eq!(s.drive_before(t, 0).field, Some(want));
        assert_eq!(s.drive(t, 0).voltage, Some(volts(12.0)));
    }
    let law = law(&term, 1.2e9);
    let g = law.rate(&s.drive(0.0, 0));
    assert_eq!(s.cumulative(&law)(2.5), g * 2.5);
}

#[test]
fn term_is_off_by_default_and_changes_nothing() {
    let plain = PulsedStress::new(0.1, 0.3, 4.0, 1.0, T_OX, T, 1.0).unwrap();
    assert!(plain.frequency_term().is_none());
    assert_eq!(plain.drive(0.0, 0).field, Some(4.0 / T_OX));
}

#[test]
fn scale_is_one_at_f0_and_falls_with_frequency() {
    let term = FrequencyTerm::mcpherson_2023();
    assert_eq!(term.field_scale(F0), 1.0);
    assert_eq!(term.reference_local_field_factor().value(), 2.0);
    let s: Vec<f64> = [1.0e4, 1.0e6, F_MAX]
        .iter()
        .map(|&f| term.field_scale(f))
        .collect();
    assert!(s.windows(2).all(|w| w[1] < w[0]) && s[0] < 1.0);
    // Eq. (16) at 1 GHz: 4 * (1e-6)^0.01.
    assert!(common::rel(term.permittivity(F_MAX), 4.0 * 1.0e-6_f64.powf(0.01)) < 1e-14);
}

#[test]
fn frequencies_outside_the_fitted_range_are_refused() {
    let term = FrequencyTerm::mcpherson_2023();
    let build = |period: f64| {
        PulsedStress::without_edges(period, 0.5, 4.0, 0.0, T_OX, T, 1.0)
            .unwrap()
            .with_frequency_term(term)
    };
    assert_eq!(build(2.0e-3).unwrap_err().name, "period"); // 500 Hz < f0
    assert_eq!(build(0.5e-9).unwrap_err().name, "period"); // 2 GHz
    assert!(build(1.0e-3).is_ok());
    assert!(build(1.0e-9).is_ok());
    let twice = build(1.0e-6).unwrap().with_frequency_term(term);
    assert_eq!(twice.unwrap_err().name, "frequency");
}

#[test]
fn bad_parameters_are_refused() {
    let ok = FrequencyTerm::mcpherson_2023();
    let p = common::p;
    let bad = |e, f, n| FrequencyTerm::new(e, f, n).unwrap_err().name;
    assert_eq!(bad(p(0.0, "1"), p(1e3, "Hz"), p(0.01, "1")), "eps_r");
    assert_eq!(bad(p(4.0, "1"), p(1e3, "kHz"), p(0.01, "1")), "f0");
    assert_eq!(bad(p(4.0, "1"), p(1e3, "Hz"), p(-0.1, "1")), "n");
    assert!(FrequencyTerm::new(p(4.0, "1"), p(1e3, "Hz"), p(0.01, "1")).is_ok());
    assert_eq!(ok.n(), 0.01);
}

#[test]
#[should_panic(expected = "does not read it")]
fn a_voltage_law_with_the_term_on_is_refused() {
    let term = FrequencyTerm::mcpherson_2023();
    let s = pulsed(1.0e6, 0.5, 6.0, &term);
    let power = PowerLaw::new(T_OX).unwrap();
    let _ = s.cumulative(&power);
}

#[test]
fn edgeless_stress_matches_the_edged_one_away_from_edges() {
    let (period, duty) = (1.0e-3, 0.3);
    let a = PulsedStress::new(period, duty, 4.0, 1.0, T_OX, T, 0.5).unwrap();
    let b = PulsedStress::without_edges(period, duty, 4.0, 1.0, T_OX, T, 0.5).unwrap();
    assert!(b.breakpoints().is_empty() && !b.is_piecewise_constant());
    for k in 0..400_u32 {
        let t = (f64::from(k) + 0.37) * 0.00123;
        assert_eq!(a.drive(t, 0), b.drive(t, 0), "t {t}");
        assert_eq!(a.drive_before(t, 0), b.drive_before(t, 0), "t {t}");
    }
    assert_eq!(a.drive(0.0, 0), b.drive(0.0, 0));
    // Left limit at an edge.
    assert_eq!(b.drive_before(0.3e-3, 0).voltage, Some(4.0));
    assert_eq!(b.drive_before(1.0e-3, 0).voltage, Some(1.0));
    let law = PowerLaw::new(T_OX).unwrap();
    let (ga, gb) = (a.cumulative(&law), b.cumulative(&law));
    for t in [0.0, 0.1e-3, 0.45e-3, 7.3e-3, 0.4] {
        assert_eq!(ga(t), gb(t));
    }
}

#[test]
fn runs_are_bit_identical_across_thread_counts() {
    let term = FrequencyTerm::mcpherson_2023();
    let law = law(&term, 1.0e9);
    let s = pulsed(1.0e6, DUTY, 10.0, &term);
    let out = assert_f64_bits_identical_across_threads(|| t_bds(&s, &law, 21));
    assert_eq!(out.len() as u64, SAMPLES);
}

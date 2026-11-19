//! Capacitive discharge through a growing spot (`frenkel::compliance::discharge`,
//! issue #371; `docs/design/m5-thermal.md` section 4, "Capacitive discharge").
//!
//! References are the textbook series RC / RLC closed forms and the ohmic
//! divider of Eq. M, computed in the test, never simulator output. Every input
//! is illustrative (`Source::Assumed`); every result is a model prediction
//! (`frenkel::compliance::MODEL_PREDICTION`), not a reproduction of data.

mod common;

use common::p;
use frenkel::compliance::{
    discharge, discharge_with, governing_limit, CoupledDischarge, CoupledError, GoverningLimit,
    StopCriterion, MODEL_PREDICTION,
};
use frenkel::constants::ELEMENTARY_CHARGE;
use frenkel::growth::{
    GrowthError, GrowthLaw, OhmicDivider, Regime, RegimeCriteria, SpotHeating, ValidityLimits,
};
use frenkel::parameter::unit;
use frenkel::stress::capacitive::{CapacitiveSource, Load, CAPACITANCE_UNIT, INDUCTANCE_UNIT};
use frenkel::testing::{assert_f64_bits_identical_across_threads, rel_err_ref};

const Q: f64 = ELEMENTARY_CHARGE.value();
const KB: f64 = 1.380_649e-23;
const T_OX: f64 = 2e-9;
const V0: f64 = 2.0;
const G0: f64 = 1e-6;
const R_TH: f64 = 2e8;

fn source(c: f64, r: f64, l: f64) -> CapacitiveSource {
    CapacitiveSource::new(
        p(c, CAPACITANCE_UNIT),
        p(V0, unit::VOLTAGE),
        p(r, unit::RESISTANCE),
        p(l, INDUCTANCE_UNIT),
        None,
    )
    .unwrap()
}

/// Growth inputs as in `tests/compliance.rs` (`E_a` 0.5 eV, `D(1000 K)` =
/// 1e-17 m^2/s, `f1` = 1, `f2` = 0.5); test inputs only.
fn law() -> GrowthLaw {
    let e_a = 0.5 * Q;
    let d0 = 1e-17 * (e_a / (KB * 1000.0)).exp();
    GrowthLaw::new(p(d0, "m^2/s"), p(e_a, "J"), p(1.0, "1"), T_OX).unwrap()
}

fn heating() -> SpotHeating {
    SpotHeating::new(300.0, R_TH, p(0.5, "1")).unwrap()
}

fn limits() -> ValidityLimits {
    ValidityLimits::new(1500.0, 1e-3, 1e-9).unwrap()
}

fn run(c: f64, r: f64, l: f64, dt: f64, steps: usize) -> CoupledDischarge {
    discharge(
        &source(c, r, l),
        &law(),
        &heating(),
        G0,
        dt,
        steps,
        &limits(),
    )
    .unwrap()
}

/// A heating so weak that temperature plays no part (for the fixed-spot checks).
fn cold() -> SpotHeating {
    SpotHeating::new(300.0, 1e-3, p(0.5, "1")).unwrap()
}

/// A spot held at fixed resistance: the growth rate is zero.
fn fixed_spot(s: &CapacitiveSource, g_spot: f64, dt: f64, steps: usize) -> CoupledDischarge {
    discharge_with(s, |_, _| Ok(0.0), &cold(), g_spot, dt, steps, &limits()).unwrap()
}

// --- Limiting case: a fixed spot reproduces the RC / RLC result of #369 ----

#[test]
fn fixed_spot_reproduces_the_rc_closed_form() {
    let (r, r_spot, c) = (50.0, 150.0, 1e-6);
    let tau = (r + r_spot) * c;
    let dt = tau / 200.0;
    let d = fixed_spot(&source(c, r, 0.0), 1.0 / r_spot, dt, 2000);
    for (k, smp) in d.trajectory.samples.iter().enumerate() {
        let t = smp.t;
        let v = V0 * (-t / tau).exp();
        assert!((d.cap_voltage[k] - v).abs() < 1e-9 * V0, "v at {t}");
        assert!(
            (smp.i_bd - v / (r + r_spot)).abs() < 1e-9 * V0 / (r + r_spot),
            "i at {t}"
        );
        assert!(
            (smp.v_spot - v * r_spot / (r + r_spot)).abs() < 1e-9 * V0,
            "v_spot at {t}"
        );
        assert!(
            (smp.g_bd - 1.0 / r_spot).abs() < 1e-12 / r_spot,
            "G_BD must not move"
        );
    }
    // The delivered energy is the spot's share of C V0^2 / 2.
    let e0 = 0.5 * c * V0 * V0;
    let exact =
        e0 * r_spot / (r + r_spot) * (1.0 - (-2.0 * d.trajectory.samples[2000].t / tau).exp());
    assert!(rel_err_ref(d.delivered_energy, exact) < 1e-8);
}

#[test]
fn fixed_spot_reproduces_the_underdamped_rlc_closed_form() {
    // R_t = 1 ohm, L = C = 1e-6: alpha = 5e5 /s < w0 = 1e6 rad/s.
    let (r, r_spot, l, c): (f64, f64, f64, f64) = (0.5, 0.5, 1e-6, 1e-6);
    let alpha = (r + r_spot) / (2.0 * l);
    let w0 = 1.0 / (l * c).sqrt();
    let wd = (w0 * w0 - alpha * alpha).sqrt();
    let dt = 2e-9;
    let d = fixed_spot(&source(c, r, l), 1.0 / r_spot, dt, 5000);
    let z0 = (l / c).sqrt();
    for (k, smp) in d.trajectory.samples.iter().enumerate() {
        let t = smp.t;
        let env = (-alpha * t).exp();
        let v = V0 * env * ((wd * t).cos() + alpha / wd * (wd * t).sin());
        let i = V0 / (l * wd) * env * (wd * t).sin();
        assert!((d.cap_voltage[k] - v).abs() < 1e-7 * V0, "v at {t}");
        assert!((smp.i_bd - i).abs() * z0 < 1e-7 * V0, "i at {t}");
    }
    assert!(d.energy_residual().abs() < 1e-9 * d.initial_energy);
}

#[test]
fn fixed_spot_matches_the_source_discharge_itself() {
    let (r, r_spot, c) = (50.0, 150.0, 1e-6);
    let s = source(c, r, 0.0);
    let dt = (r + r_spot) * c / 200.0;
    let coupled = fixed_spot(&s, 1.0 / r_spot, dt, 800);
    let alone = s
        .discharge(Load::Resistance(p(r_spot, unit::RESISTANCE)), dt, 800)
        .unwrap();
    assert!(rel_err_ref(coupled.delivered_energy, alone.delivered_energy) < 1e-10);
    assert!(rel_err_ref(coupled.peak_current, alone.peak_current) < 1e-10);
    for (a, b) in coupled.trajectory.samples.iter().zip(&alone.samples) {
        assert!((a.i_bd - b.current).abs() < 1e-10 * alone.peak_current);
    }
}

// --- Energy balance with the coupled spot ----------------------------------

/// Checks `delivered + series = initial - remaining - inductor` and the
/// residual, for one coupled run.
fn assert_energy_balance(d: &CoupledDischarge, what: &str) {
    assert!(
        d.delivered_fraction() > 0.5,
        "{what}: the capacitor must be mostly drained"
    );
    let stored_change = d.initial_energy - d.remaining_energy - d.inductor_energy;
    let spent = d.delivered_energy + d.series_dissipation;
    assert!(
        rel_err_ref(spent, stored_change) < 1e-5,
        "{what}: delivered + series {spent} against stored-energy change {stored_change}"
    );
    assert!(
        d.energy_residual().abs() < 1e-5 * d.initial_energy,
        "{what}"
    );
}

#[test]
fn delivered_energy_equals_the_stored_energy_change() {
    // Without inductance: a spot that grows by a factor 3 while it drains C.
    let d = run(1e-5, 1e2, 0.0, 3e-4, 1500);
    assert!(g_end(&d) > 3.0 * G0, "the spot must have grown");
    assert_energy_balance(&d, "L = 0");

    // With inductance. The step resolves L / R_t at the start, 1 ns (RK4 is
    // explicit), so the run starts from a lower spot resistance and a weaker
    // heating to keep the growth time scale.
    let weak = SpotHeating::new(300.0, 2e5, p(0.5, "1")).unwrap();
    let d = discharge(
        &source(1e-4, 10.0, 1e-3),
        &law(),
        &weak,
        1e-3,
        3e-7,
        330_000,
        &limits(),
    )
    .unwrap();
    assert!(g_end(&d) > 1.05e-3, "the spot must have grown");
    assert_energy_balance(&d, "L = 1 mH");
}

// --- Composition with the current limit ------------------------------------

/// The ideal source behind the same series resistance: Eq. M's divider.
fn ideal_source_g(r: f64, t_end: f64, dt: f64) -> f64 {
    let div = OhmicDivider::new(V0, 1.0 / r, 0.0).unwrap();
    let steps = (t_end / dt).round() as usize;
    let tr = law()
        .simulate(&heating(), |g| div.state(g), G0, dt, steps, &limits())
        .unwrap();
    tr.samples[steps].g_bd
}

const T_END: f64 = 0.5;

fn run_to_end(c: f64, r: f64) -> CoupledDischarge {
    let dt = (r * c / 3.0).min(1e-3);
    run(c, r, 0.0, dt, (T_END / dt).round() as usize)
}

fn g_end(d: &CoupledDischarge) -> f64 {
    d.trajectory.samples.last().unwrap().g_bd
}

fn alpha0(d: &CoupledDischarge) -> f64 {
    d.trajectory.samples[0].alpha
}

#[test]
fn the_current_limit_governs_a_large_capacitance_behind_a_tight_limit() {
    // R = 10 kohm: ceiling V0 / R = 0.2 mA. C = 0.1 F holds its charge.
    let (c, r) = (1e-1, 1e4);
    let d = run_to_end(c, r);
    let cmp = governing_limit(r, c, alpha0(&d)).unwrap();
    assert_eq!(
        cmp.governing,
        GoverningLimit::CurrentLimit,
        "ratio {}",
        cmp.ratio
    );
    assert!(d.delivered_fraction() < 1e-3, "the capacitor stays charged");
    // The spot follows the ideal source behind the same resistance.
    let ideal = ideal_source_g(r, T_END, 1e-3);
    assert!(
        rel_err_ref(g_end(&d), ideal) < 1e-2,
        "{} against {ideal}",
        g_end(&d)
    );
    assert!(
        d.peak_current < V0 / r,
        "the current stays under the ceiling"
    );
}

#[test]
fn the_stored_energy_governs_a_small_capacitance_behind_a_loose_limit() {
    // R = 100 ohm: ceiling 20 mA, never approached. C = 10 nF is drained
    // long before the spot grows.
    let (c, r) = (1e-8, 1e2);
    let d = run_to_end(c, r);
    let cmp = governing_limit(r, c, alpha0(&d)).unwrap();
    assert_eq!(
        cmp.governing,
        GoverningLimit::StoredEnergy,
        "ratio {}",
        cmp.ratio
    );
    assert!(d.delivered_fraction() > 0.99, "the capacitor is drained");
    assert!(g_end(&d) < 1.02 * G0, "growth is cut off by the energy");
    let ideal = ideal_source_g(r, T_END, 1e-3);
    assert!(
        g_end(&d) < 1e-3 * ideal,
        "far below the current-limit result"
    );
    assert!(
        d.peak_current < 1e-3 * V0 / r,
        "the ceiling is never reached"
    );
}

#[test]
fn each_limit_governs_in_its_own_regime_both_ways_round() {
    // Small C behind a tight limit is energy governed; large C behind a loose
    // limit is current governed: the two off-diagonal cases.
    for (c, r, want) in [
        (1e-8, 1e4, GoverningLimit::StoredEnergy),
        (1e-1, 1e2, GoverningLimit::CurrentLimit),
    ] {
        let d = run_to_end(c, r);
        let cmp = governing_limit(r, c, alpha0(&d)).unwrap();
        assert_eq!(cmp.governing, want, "C = {c}, R = {r}, ratio {}", cmp.ratio);
        let ideal = ideal_source_g(r, T_END, 1e-3);
        match want {
            GoverningLimit::StoredEnergy => {
                assert!(d.delivered_fraction() > 0.9);
                assert!(g_end(&d) < 1e-3 * ideal);
            }
            GoverningLimit::CurrentLimit => {
                assert!(d.delivered_fraction() < 0.1);
                assert!(rel_err_ref(g_end(&d), ideal) < 5e-2);
            }
        }
    }
}

#[test]
fn growth_rises_with_capacitance_from_energy_to_current_governed() {
    // The manual check of the issue: sweep C at a fixed current limit.
    let r = 1e4;
    let ends: Vec<f64> = [1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-1]
        .iter()
        .map(|&c| g_end(&run_to_end(c, r)))
        .collect();
    for w in ends.windows(2) {
        assert!(w[1] > w[0], "final conductance must rise with C: {ends:?}");
    }
    let ideal = ideal_source_g(r, T_END, 1e-3);
    assert!(ends[0] < 1.02 * G0, "smallest C: no growth");
    assert!(
        rel_err_ref(ends[ends.len() - 1], ideal) < 1e-2,
        "largest C: the ideal source"
    );
}

#[test]
fn governing_limit_is_the_ratio_of_r_c_to_the_growth_time() {
    let g = governing_limit(1e4, 1e-6, 10.0).unwrap();
    assert!((g.tau_c - 1e-2).abs() < 1e-18 && (g.tau_growth - 0.1).abs() < 1e-15);
    assert!((g.ratio - 0.1).abs() < 1e-12);
    assert_eq!(g.governing, GoverningLimit::StoredEnergy);
    assert_eq!(
        governing_limit(1e4, 1e-3, 10.0).unwrap().governing,
        GoverningLimit::CurrentLimit
    );
    assert!(matches!(
        governing_limit(0.0, 1e-6, 10.0),
        Err(GrowthError::NotPositive("R"))
    ));
    assert!(matches!(
        governing_limit(1.0, f64::NAN, 10.0),
        Err(GrowthError::NotFinite("C"))
    ));
    assert!(matches!(
        governing_limit(1.0, 1.0, -1.0),
        Err(GrowthError::NotPositive("alpha"))
    ));
}

// --- Report: energy, peak current, final resistance, regime ----------------

fn criteria() -> RegimeCriteria {
    RegimeCriteria {
        i_fail: 1e-4,
        t_obs: 0.1,
        hard_fraction: 0.5,
        stall_eps: 5e-2,
    }
}

#[test]
fn report_carries_the_four_quantities_and_the_model_prediction_label() {
    let stop = StopCriterion::new(0.1, 5e-2).unwrap();
    // Energy governed: stalls near its starting resistance, soft.
    let soft = run_to_end(1e-8, 1e4).report(&stop, &criteria()).unwrap();
    assert_eq!(soft.regime, Regime::StableSoft);
    assert!(soft.t_fail.is_none());
    assert!(rel_err_ref(soft.r_spot_final.unwrap(), 1.0 / G0) < 2e-2);
    assert!(soft.delivered_energy > 0.0 && soft.peak_current > 0.0);
    assert_eq!(soft.label, MODEL_PREDICTION);
    // Current governed: the failure current is reached early in the window.
    let hard = run_to_end(1e-1, 1e4).report(&stop, &criteria()).unwrap();
    assert_eq!(hard.regime, Regime::Hard);
    assert!(hard.t_fail.unwrap() < 0.05);
    assert_eq!(hard.label, MODEL_PREDICTION);
}

// --- Edge cases -------------------------------------------------------------

#[test]
fn vanishing_capacitance_recovers_no_growth() {
    // C -> 0: the capacitor is drained in R C = 1 ns, long before 1 / alpha.
    let c = 1e-13;
    let dt = 1e4 * c / 3.0;
    let d = run(c, 1e4, 0.0, dt, 30_000);
    assert!(d.delivered_fraction() > 0.99);
    assert!(rel_err_ref(g_end(&d), G0) < 1e-5, "G_BD must not move");
    assert!(d.energy_residual().abs() < 1e-8 * d.initial_energy);
}

#[test]
fn growing_capacitance_converges_to_the_ideal_source() {
    // C -> infinity: the error against the ideal source falls with 1 / C.
    let r = 1e4;
    let ideal = ideal_source_g(r, T_END, 1e-3);
    let errs: Vec<f64> = [1e-3, 1e-2, 1e-1]
        .iter()
        .map(|&c| rel_err_ref(g_end(&run_to_end(c, r)), ideal))
        .collect();
    assert!(errs[1] < errs[0] && errs[2] < errs[1], "{errs:?}");
    assert!(errs[2] < 1e-2, "{errs:?}");
}

#[test]
fn inputs_out_of_range_are_refused() {
    let s = source(1e-6, 1e4, 0.0);
    let go = |g0: f64, dt: f64| discharge(&s, &law(), &heating(), g0, dt, 10, &limits());
    assert!(matches!(
        go(0.0, 1e-3),
        Err(CoupledError::Growth(GrowthError::NotPositive("G_BD0")))
    ));
    assert!(matches!(
        go(G0, f64::NAN,),
        Err(CoupledError::Growth(GrowthError::NotFinite("dt")))
    ));
    let negative = CapacitiveSource::new(
        p(1e-6, CAPACITANCE_UNIT),
        p(-1.0, unit::VOLTAGE),
        p(1e4, unit::RESISTANCE),
        p(0.0, INDUCTANCE_UNIT),
        None,
    )
    .unwrap();
    assert!(matches!(
        discharge(&negative, &law(), &heating(), G0, 1e-3, 10, &limits()),
        Err(CoupledError::Capacitive(_))
    ));
    // An error of the rate reaches the caller unchanged.
    let e = discharge_with(
        &s,
        |_, _| Err(GrowthError::Negative("probe")),
        &heating(),
        G0,
        1e-3,
        10,
        &limits(),
    );
    assert_eq!(e, Err(CoupledError::Growth(GrowthError::Negative("probe"))));
}

// --- Determinism -------------------------------------------------------------

#[test]
fn a_capacitance_sweep_is_bit_identical_on_1_2_and_8_threads() {
    let out = assert_f64_bits_identical_across_threads(|| {
        frenkel::rng::run_samples(0, 8, |k| {
            let c = 1e-8 * 10f64.powf(f64::from(k) * 0.5);
            let d = run_to_end(c, 1e4);
            let last = d.trajectory.samples.last().unwrap();
            vec![
                last.g_bd,
                last.i_bd,
                d.peak_current,
                d.delivered_energy,
                d.remaining_energy,
                d.energy_residual(),
            ]
        })
        .unwrap()
        .concat()
    });
    assert_eq!(out.len(), 8 * 6);
}

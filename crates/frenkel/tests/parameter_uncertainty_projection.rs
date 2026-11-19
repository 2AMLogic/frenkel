//! Declared parameter uncertainty in lifetime projections and voltage ratings
//! (M11, issue #405, part of #402).
//!
//! Checked here: with nothing declared the existing outputs are unchanged and
//! the inputs are named as treated exact; a declared `σ_τ` moves the interval
//! by the analytic amount; the power-law exponent reproduces the closed-form
//! parameter interval of the rated bias; the sensitivity rows match central
//! finite differences of the library's own output; the combined interval of a
//! projection covers 95 ± 2 % on synthetic data with a perturbed `τ`; declared
//! but unused inputs are reported; the spread across rate laws stays a
//! separate line.
//!
//! Tolerances: 1e-12 relative where `ln y` is exactly linear in the input
//! (`τ`); 1e-9 where the finite-difference stencil of the primitive has
//! truncation error (`n`, `1/n`: about `4 (h/n)^4`, 1e-11); 1e-6 against the
//! library's own output at a coarser step (`h = 1e-5`).

use frenkel::comparison::{Law, OXIDE_THICKNESS, TEMPERATURE};
use frenkel::rating::{rate, Limit, Rating, Request, TEST_REFERENCE};
use frenkel::rating_uncertainty::{
    rate_with_uncertainty, render_uncertainty as render_rating, Declared as RatingDeclared,
    RatingUncertaintyError, EXPONENT, REFERENCE_FRACTION,
};
use frenkel::rng::{standard_normal, stream};
use frenkel::stats::model_selection::{cells, draw, Cell};
use frenkel::stats::projection::{project, Observations, Target, UseCondition, Z_95};
use frenkel::stats::projection_uncertainty::{
    project_with_uncertainty, render_uncertainty, status_of, Declared, ProjectionUncertaintyError,
    FRACTION, TAU,
};
use frenkel::stats::uncertainty::{Alternative, InputStatus, UncertaintyError};
use frenkel::stress::schedule::Schedule;
use frenkel::testing::within_ref;

// ------------------------------------------------------------ projection

fn cell(law: Law, ratio: f64, n: usize) -> Cell {
    cells()
        .into_iter()
        .find(|c| c.law == law && c.ratio == ratio && c.n == n)
        .expect("cell exists")
}

const TARGET: Target = Target {
    fraction: 0.01,
    life: 0.1,
};

fn use_with(tau: f64) -> UseCondition {
    UseCondition {
        voltage: 3.0,
        temperature_factor: tau,
        area_ratio: 1.0,
    }
}

fn data_of(s: &frenkel::stats::model_selection::Sample) -> Observations<'_> {
    Observations {
        times: &s.times,
        censored: &s.censored,
        voltage: &s.voltage,
    }
}

#[test]
fn nothing_declared_leaves_the_projection_unchanged_and_says_what_is_exact() {
    let s = draw(&cell(Law::OneOverE, 1.5, 100), 1);
    let (data, u) = (data_of(&s), use_with(0.7));
    let plain = project(&data, &u, &TARGET).unwrap();
    let r = project_with_uncertainty(&data, &u, &TARGET, &Declared::default()).unwrap();
    assert_eq!(r.projection, plain);
    for (l, p) in r.laws.iter().zip(&plain.laws) {
        assert_eq!(l.life.to_bits(), p.life.to_bits());
        assert_eq!(l.fit_interval, p.interval);
        assert_eq!(l.combined_interval, p.interval);
        assert!(l.parameter_interval.is_none());
        assert_eq!(l.propagation.treated_exact(), [TAU, FRACTION]);
        assert_eq!(status_of(l, TAU), Some(InputStatus::AssumedNoUncertainty));
    }
    let text = render_uncertainty(&r);
    assert!(text.contains("none declared") && text.contains("treated exact: temperature factor"));
}

#[test]
fn declared_sigma_on_tau_moves_the_interval_by_the_analytic_amount() {
    let s = draw(&cell(Law::OneOverE, 1.5, 100), 1);
    let (tau, sigma) = (0.7, 0.07);
    let (data, u) = (data_of(&s), use_with(tau));
    let d = Declared {
        temperature_factor_sigma: Some(sigma),
        ..Declared::default()
    };
    let r = project_with_uncertainty(&data, &u, &TARGET, &d).unwrap();
    // ln life = ln tau + const: the sd of ln life is sigma / tau.
    let sd = sigma / tau;
    for l in &r.laws {
        let p = &l.propagation;
        assert!(
            within_ref(p.parameter_sd(), sd, 1e-12),
            "{}",
            p.parameter_sd()
        );
        assert!(within_ref(p.inputs[0].sensitivity, 1.0, 1e-12));
        assert_eq!(p.dominant, Some(TAU));
        let pi = l.parameter_interval.unwrap();
        assert!(within_ref(pi.lower, l.life * (-Z_95 * sd).exp(), 1e-12));
        assert!(within_ref(pi.upper, l.life * (Z_95 * sd).exp(), 1e-12));
        // Combined: variances add; the fit interval is untouched.
        let half = (l.fit_interval.upper / l.fit_interval.lower).ln() / (2.0 * Z_95);
        let comb = (half * half + sd * sd).sqrt();
        assert!(within_ref(
            l.combined_interval.upper,
            l.life * (Z_95 * comb).exp(),
            1e-9
        ));
        assert!(l.combined_interval.upper > l.fit_interval.upper);
        let plain = r.projection.laws.iter().find(|x| x.law == l.law).unwrap();
        assert_eq!(l.fit_interval, plain.interval);
    }
}

#[test]
fn sensitivities_match_central_differences_of_the_library_output() {
    let s = draw(&cell(Law::PowerLaw, 1.5, 100), 2);
    let (tau, h) = (0.7, 1.0e-5);
    let data = data_of(&s);
    let d = Declared {
        temperature_factor_sigma: Some(0.05),
        fraction_sigma: Some(0.002),
        ..Declared::default()
    };
    let r = project_with_uncertainty(&data, &use_with(tau), &TARGET, &d).unwrap();
    let life_at = |tau: f64, f: f64, law: Law| {
        let t = Target {
            fraction: f,
            ..TARGET
        };
        project(&data, &use_with(tau), &t)
            .unwrap()
            .laws
            .into_iter()
            .find(|l| l.law == law)
            .unwrap()
            .life
            .ln()
    };
    for l in &r.laws {
        let d_fraction = (life_at(tau, TARGET.fraction + h, l.law)
            - life_at(tau, TARGET.fraction - h, l.law))
            / (2.0 * h);
        let d_ln_tau = (life_at(tau * h.exp(), TARGET.fraction, l.law)
            - life_at(tau * (-h).exp(), TARGET.fraction, l.law))
            / (2.0 * h);
        let rows = &l.propagation.inputs;
        assert!(
            within_ref(rows[1].sensitivity, d_fraction, 1e-6),
            "{d_fraction}"
        );
        assert!(
            within_ref(rows[0].sensitivity, d_ln_tau, 1e-6),
            "{d_ln_tau}"
        );
    }
}

#[test]
fn spread_across_laws_stays_a_separate_line() {
    let s = draw(&cell(Law::PowerLaw, 1.05, 30), 3);
    let u = UseCondition {
        voltage: 1.0,
        temperature_factor: 1.0,
        area_ratio: 1.0,
    };
    let d = Declared {
        temperature_factor_sigma: Some(0.1),
        ..Declared::default()
    };
    let r = project_with_uncertainty(&data_of(&s), &u, &TARGET, &d).unwrap();
    // The laws disagree; the parameter interval does not absorb that.
    let text = render_uncertainty(&r);
    assert!(text.contains("Spread across rate laws (not parameter uncertainty)"));
    let a = r.laws[0].parameter_interval.unwrap();
    assert!(within_ref(
        a.upper / a.lower,
        (2.0 * Z_95 * 0.1_f64).exp(),
        1e-9
    ));
}

#[test]
fn edge_cases_are_reported_not_dropped() {
    let s = draw(&cell(Law::OneOverE, 1.5, 100), 1);
    let (data, u) = (data_of(&s), use_with(0.7));
    // sigma = 0 is exact, with no parameter interval.
    let zero = Declared {
        temperature_factor_sigma: Some(0.0),
        ..Declared::default()
    };
    let r = project_with_uncertainty(&data, &u, &TARGET, &zero).unwrap();
    assert_eq!(status_of(&r.laws[0], TAU), Some(InputStatus::Exact));
    assert!(r.laws[0].parameter_interval.is_none());
    // A set of one alternative is a zero-width range.
    let alt = [Alternative {
        value: 0.5,
        citation: "doi:alt-a",
    }];
    let one = Declared {
        temperature_factor_alternatives: &alt,
        ..Declared::default()
    };
    let r = project_with_uncertainty(&data, &u, &TARGET, &one).unwrap();
    let sp = r.laws[0].propagation.spreads[0];
    assert_eq!(sp.low.1, sp.high.1);
    assert!(
        r.laws[0].parameter_interval.is_none(),
        "a range is not a variance"
    );
    assert!(render_uncertainty(&r).contains("a range, not in the intervals"));
    // An invalid declaration is a typed error.
    let bad = Declared {
        temperature_factor_sigma: Some(-1.0),
        ..Declared::default()
    };
    assert_eq!(
        project_with_uncertainty(&data, &u, &TARGET, &bad).unwrap_err(),
        ProjectionUncertaintyError::Uncertainty(UncertaintyError::InvalidUncertainty(TAU))
    );
}

/// Coverage of the combined interval: per replicate the true `τ*` is drawn
/// `τ0 exp(σ z)` around the declared `τ0`, and the true life at the use point
/// is `τ*` times the generating law's life at `τ = 1`. 1000 replicates.
fn combined_coverage(law: Law, replicate_count: u32) -> (f64, f64) {
    const TAU0: f64 = 0.8;
    const SIGMA_LN: f64 = 0.1;
    let c = cell(law, 1.5, 100);
    let u = UseCondition {
        voltage: frenkel::stats::projection::STUDY_USE_VOLTAGE,
        temperature_factor: TAU0,
        area_ratio: 1.0,
    };
    let target = Target {
        fraction: frenkel::stats::projection::STUDY_FRACTION,
        life: 0.1,
    };
    let base = frenkel::stats::projection::true_life(law);
    let d = Declared {
        temperature_factor_sigma: Some(TAU0 * SIGMA_LN),
        ..Declared::default()
    };
    let (mut covered, mut ok, mut failures) = (0_u32, 0_u32, 0_usize);
    for r in 0..replicate_count {
        let s = draw(&c, r);
        let Ok(out) = project_with_uncertainty(&data_of(&s), &u, &target, &d) else {
            continue;
        };
        let mut rng = stream(0x5441_555f_434f_5645, r, c.id);
        let truth = base * TAU0 * (SIGMA_LN * standard_normal(&mut rng)).exp();
        let l = out.laws.iter().find(|l| l.law == law).unwrap();
        ok += 1;
        failures += s.censored.iter().filter(|&&x| !x).count();
        covered +=
            u32::from(l.combined_interval.lower <= truth && truth <= l.combined_interval.upper);
    }
    (
        f64::from(covered) / f64::from(ok),
        failures as f64 / f64::from(ok),
    )
}

#[test]
fn combined_interval_covers_in_the_band_with_a_perturbed_temperature_factor() {
    for law in [Law::OneOverE, Law::PowerLaw] {
        let (coverage, mean_failures) = combined_coverage(law, 1000);
        assert!(mean_failures >= 30.0, "{law:?}: {mean_failures}");
        assert!(
            (coverage - 0.95).abs() <= 0.02,
            "{law:?}: coverage {coverage}"
        );
    }
}

#[test]
fn projection_with_uncertainty_is_deterministic() {
    let s = draw(&cell(Law::PowerLaw, 1.5, 100), 2);
    let d = Declared {
        temperature_factor_sigma: Some(0.05),
        fraction_sigma: Some(0.002),
        ..Declared::default()
    };
    let go = || project_with_uncertainty(&data_of(&s), &use_with(0.7), &TARGET, &d).unwrap();
    let a = go();
    let hs: Vec<_> = (0..4)
        .map(|_| std::thread::scope(|sc| sc.spawn(go).join().unwrap()))
        .collect();
    for h in hs {
        assert_eq!(h, a);
    }
}

// ---------------------------------------------------------------- rating

const AREA: f64 = 1.0e-8;
const FRACTION_TARGET: f64 = 1.0e-6;
const BETA: f64 = 1.7;
const BUDGET: f64 = 1.0e5;

fn request(schedule: &Schedule) -> Request<'_> {
    Request {
        oxide_thickness: OXIDE_THICKNESS.value(),
        temperature: TEMPERATURE.value(),
        area: AREA,
        fraction: FRACTION_TARGET,
        beta: BETA,
        schedule,
        reference: TEST_REFERENCE,
    }
}

fn bias(r: &Rating) -> f64 {
    r.limit.peak_bias().unwrap_or_else(|| panic!("{r:?}"))
}

#[test]
fn rating_with_nothing_declared_is_unchanged_and_says_what_is_exact() {
    let sched = Schedule::constant_voltage(3.0, BUDGET).unwrap();
    let req = request(&sched);
    let plain = rate(&req).unwrap();
    let u = rate_with_uncertainty(&req, &RatingDeclared::default()).unwrap();
    for (l, p) in u.laws.iter().zip(&plain) {
        assert_eq!(&l.rating, p);
        assert!(l.parameter_interval.is_none());
        let prop = l.propagation.as_ref().expect("all four laws have a limit");
        assert!(within_ref(prop.nominal, bias(p), 1e-10), "{:?}", p.law);
        assert!(prop.treated_exact().contains(&REFERENCE_FRACTION));
    }
    let text = render_rating(&u);
    assert!(text.contains("treated exact") && text.contains("none declared"));
}

#[test]
fn power_law_nominal_closed_form_equals_the_rating() {
    let sched = Schedule::constant_voltage(3.0, BUDGET).unwrap();
    let req = request(&sched);
    let plain = rate(&req).unwrap();
    let u = rate_with_uncertainty(&req, &RatingDeclared::default()).unwrap();
    let pl = u
        .laws
        .iter()
        .find(|l| l.rating.law == Law::PowerLaw)
        .unwrap();
    let nominal = pl.propagation.as_ref().unwrap().nominal;
    let expect = bias(plain.iter().find(|r| r.law == Law::PowerLaw).unwrap());
    assert!(within_ref(nominal, expect, 1e-10), "{nominal} {expect}");
}

#[test]
fn power_law_exponent_reproduces_the_analytic_parameter_interval() {
    // ln V = ln V_ref + (ln t_ref + ln Q - ln t) / n  (module documentation of
    // rating_uncertainty), so dln V/dn = -ln(V/V_ref) / n and, with only sigma_n
    // declared, sd(ln V) = sigma_n |ln(V/V_ref)| / n.
    let sched = Schedule::constant_voltage(3.0, BUDGET).unwrap();
    let req = request(&sched);
    let sigma_n = 1.5;
    let d = RatingDeclared {
        exponent_sigma: Some(sigma_n),
        ..RatingDeclared::default()
    };
    let u = rate_with_uncertainty(&req, &d).unwrap();
    let pl = u
        .laws
        .iter()
        .find(|l| l.rating.law == Law::PowerLaw)
        .unwrap();
    let p = pl.propagation.as_ref().unwrap();
    let n = 44.0;
    let v = p.nominal;
    let analytic = sigma_n * (v / TEST_REFERENCE.voltage).ln().abs() / n;
    assert!(
        within_ref(p.parameter_sd(), analytic, 1e-9),
        "{} {analytic}",
        p.parameter_sd()
    );
    let i = pl.parameter_interval.unwrap();
    assert!(within_ref(i.upper, v * (Z_95 * analytic).exp(), 1e-9));
    assert!(within_ref(i.lower, v * (-Z_95 * analytic).exp(), 1e-9));
    assert_eq!(p.dominant, Some(EXPONENT));
    // The other laws do not use n: reported, and no interval from it.
    for l in u.laws.iter().filter(|l| l.rating.law != Law::PowerLaw) {
        assert_eq!(l.unused, [EXPONENT]);
        assert!(l.parameter_interval.is_none());
    }
    assert!(pl.unused.is_empty());
    assert!(render_rating(&u).contains("unused declarations: exponent n"));
}

#[test]
fn reference_fraction_sensitivity_matches_central_differences_for_every_law() {
    let sched = Schedule::constant_voltage(3.0, BUDGET).unwrap();
    let req = request(&sched);
    let sigma = 0.02;
    let d = RatingDeclared {
        reference_fraction_sigma: Some(sigma),
        ..RatingDeclared::default()
    };
    let u = rate_with_uncertainty(&req, &d).unwrap();
    let h = 1.0e-4;
    let at = |f: f64| {
        let mut r = req;
        r.reference.fraction = f;
        rate(&r).unwrap()
    };
    let (hi, lo) = (
        at(TEST_REFERENCE.fraction + h),
        at(TEST_REFERENCE.fraction - h),
    );
    for (k, l) in u.laws.iter().enumerate() {
        let fd = (bias(&hi[k]).ln() - bias(&lo[k]).ln()) / (2.0 * h);
        let row = &l.propagation.as_ref().unwrap().inputs[0];
        assert!(
            within_ref(row.sensitivity, fd, 1e-5),
            "{:?}: {} vs {fd}",
            l.rating.law,
            row.sensitivity
        );
        assert_eq!(
            l.propagation.as_ref().unwrap().dominant,
            Some(REFERENCE_FRACTION)
        );
        assert!(l.parameter_interval.unwrap().lower < bias(&l.rating));
        assert!(matches!(l.rating.limit, Limit::Found { .. }));
    }
}

#[test]
fn rating_edge_cases() {
    let sched = Schedule::constant_voltage(3.0, BUDGET).unwrap();
    let req = request(&sched);
    // sigma_n = 0 is exact.
    let zero = RatingDeclared {
        exponent_sigma: Some(0.0),
        ..RatingDeclared::default()
    };
    let u = rate_with_uncertainty(&req, &zero).unwrap();
    let p = u.laws[2].propagation.as_ref().unwrap();
    assert_eq!(p.inputs[1].status, InputStatus::Exact);
    // An exponent with a ramp budget is refused, not silently ignored.
    let ramp = Schedule::voltage_ramp(1.0, 3.0, BUDGET).unwrap();
    let d = RatingDeclared {
        exponent_sigma: Some(1.0),
        ..RatingDeclared::default()
    };
    assert_eq!(
        rate_with_uncertainty(&request(&ramp), &d).unwrap_err(),
        RatingUncertaintyError::ExponentNeedsHeldBudget
    );
    // A ramp with only the fraction declared still works.
    let f = RatingDeclared {
        reference_fraction_sigma: Some(0.01),
        ..RatingDeclared::default()
    };
    assert!(rate_with_uncertainty(&request(&ramp), &f).is_ok());
}

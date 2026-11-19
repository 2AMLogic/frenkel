//! Acceptance tests of `frenkel::stats::low_tail` (issue #352).

use frenkel::stats::low_tail::{
    failure_probability, low_tail, regime_warnings, IntervalBasis, Query, RegimeWarning,
    METHOD_WEIBULL_ANALYTIC,
};
use frenkel::stats::weibull::{fit, scale_cdf_to_area, Weibull};
use frenkel::stats::weibull_coverage::{
    cells, draw, nominal_standard_error, Scheme, ETA, PASS_HIGH, PASS_LOW, REPLICATES,
};
use frenkel::testing::rel_err_ref;

fn q(time: f64, area_ratio: f64) -> Query {
    Query {
        time,
        area_ratio,
        t_ox: None,
        layers: None,
    }
}

const X: [f64; 10] = [3.1, 0.9, 2.2, 1.7, 2.8, 1.2, 2.0, 1.5, 2.4, 1.9];

/// `F = 1e-9` against the series `h - h²/2 + h³/6` of `-expm1(-h)`,
/// `h = 1e-9`, worked by hand: `9.999999995000000001666...e-10` (the f64 nearest it is `9.999999995e-10`).
#[test]
fn one_in_a_billion_matches_the_closed_form() {
    let expected = 9.999_999_995e-10;
    // β = 2, η = 1: h = t² = 1e-9.
    let w = Weibull::new(2.0, 1.0).unwrap();
    let f = failure_probability(&w, 1e-9f64.sqrt(), 1.0).unwrap();
    assert!(rel_err_ref(f, expected) < 1e-12, "f={f:e}");
    // β = 1.5, η = 3: h = (t/3)^1.5 = 1e-9 at t = 3e-6.
    let w = Weibull::new(1.5, 3.0).unwrap();
    let f = failure_probability(&w, 3e-6, 1.0).unwrap();
    assert!(rel_err_ref(f, expected) < 1e-12, "f={f:e}");
    // Area ratio 4 at h1 = 2.5e-10: h = 1e-9.
    let w = Weibull::new(2.0, 1.0).unwrap();
    let f = failure_probability(&w, (2.5e-10f64).sqrt(), 4.0).unwrap();
    assert!(rel_err_ref(f, expected) < 1e-12, "f={f:e}");
}

#[test]
fn area_scaling_is_the_weakest_link_law() {
    let fitted = fit(&X, &[]).unwrap();
    let w = fitted.distribution();
    // A time at which the 1x probability is about 1e-9.
    let t = w.quantile(1e-9);
    let f1 = failure_probability(&w, t, 1.0).unwrap();
    assert!(rel_err_ref(f1, 1e-9) < 1e-9);
    let f10 = failure_probability(&w, t, 10.0).unwrap();
    let expected = scale_cdf_to_area(f1, 10.0).unwrap();
    assert!(
        rel_err_ref(f10, expected) < 1e-12,
        "{f10:e} vs {expected:e}"
    );
    // The same through the whole estimate, on a moderate probability too.
    let t = w.quantile(0.02);
    let one = low_tail(&X, &[], &q(t, 1.0), IntervalBasis::Profile).unwrap();
    let ten = low_tail(&X, &[], &q(t, 10.0), IntervalBasis::Profile).unwrap();
    let expected = scale_cdf_to_area(one.probability, 10.0).unwrap();
    assert!(rel_err_ref(ten.probability, expected) < 1e-12);
    assert_eq!(ten.method, METHOD_WEIBULL_ANALYTIC);
    assert_eq!(ten.effective_samples, 10.0);
    // A smaller device fails less.
    let small = low_tail(&X, &[], &q(t, 0.01), IntervalBasis::Profile).unwrap();
    assert!(small.probability < one.probability);
    let expected = scale_cdf_to_area(one.probability, 0.01).unwrap();
    assert!(rel_err_ref(small.probability, expected) < 1e-12);
}

/// Coverage of the 95 % interval on `F = 0.01` within the study's pass band
/// (`PASS_LOW..=PASS_HIGH`, about two nominal standard errors), over the complete-sample
/// cells of the existing coverage study (same cells, same seeded `draw`).
#[test]
fn interval_covers_the_true_probability_at_the_nominal_rate() {
    let se = nominal_standard_error(REPLICATES);
    for cell in cells().iter().filter(|c| c.scheme == Scheme::Complete) {
        let truth = Weibull::new(cell.beta, ETA).unwrap();
        let t = truth.quantile(0.01);
        let (mut covered, mut ok) = (0u32, 0u32);
        for r in 0..REPLICATES {
            let (x, c) = draw(cell, r);
            let Ok(lt) = low_tail(&x, &c, &q(t, 1.0), IntervalBasis::Profile) else {
                continue;
            };
            ok += 1;
            assert!(lt.interval.lower <= lt.probability && lt.probability <= lt.interval.upper);
            if lt.interval.contains(0.01) {
                covered += 1;
            }
        }
        let cov = f64::from(covered) / f64::from(ok);
        eprintln!(
            "n={} beta={} coverage={cov:.4} (se {se:.4})",
            cell.n, cell.beta
        );
        assert!(
            (PASS_LOW..=PASS_HIGH).contains(&cov),
            "n={} beta={}: coverage {cov} outside the study band (nominal se {se})",
            cell.n,
            cell.beta
        );
    }
}

#[test]
fn joint_region_is_conservative() {
    let w = fit(&X, &[]).unwrap().distribution();
    let t = w.quantile(0.01);
    let p = low_tail(&X, &[], &q(t, 1.0), IntervalBasis::Profile).unwrap();
    let j = low_tail(&X, &[], &q(t, 1.0), IntervalBasis::JointRegion).unwrap();
    assert!(j.interval.lower <= p.interval.lower);
    assert!(j.interval.upper >= p.interval.upper);
    assert!(j.interval.upper > p.interval.upper || j.interval.lower < p.interval.lower);
}

#[test]
fn extrapolated_flag_follows_one_over_n() {
    let w = fit(&X, &[]).unwrap().distribution();
    let n = X.len() as f64;
    // F̂ = 0.05 < 1/n = 0.1: extrapolated; F̂ = 0.5: not.
    let below = low_tail(&X, &[], &q(w.quantile(0.05), 1.0), IntervalBasis::Profile).unwrap();
    assert!(below.probability < 1.0 / n && below.extrapolated);
    let above = low_tail(&X, &[], &q(w.quantile(0.5), 1.0), IntervalBasis::Profile).unwrap();
    assert!(above.probability > 1.0 / n && !above.extrapolated);
    // Just either side of the threshold.
    let at = |p: f64| low_tail(&X, &[], &q(w.quantile(p), 1.0), IntervalBasis::Profile).unwrap();
    assert!(at(0.0999).extrapolated);
    assert!(!at(0.1001).extrapolated);
}

#[test]
fn regime_warnings_fire_in_each_regime_and_not_inside_the_measured_range() {
    let run = |t_ox: Option<f64>, layers: Option<usize>| {
        let query = Query {
            time: 2.0,
            area_ratio: 1.0,
            t_ox,
            layers,
        };
        low_tail(&X, &[], &query, IntervalBasis::Profile)
            .unwrap()
            .warnings
    };
    // Inside the measured range: 3.5 nm single layer, β of X is in 1..10.
    assert!(run(Some(3.5e-9), Some(1)).is_empty());
    assert!(run(None, None).is_empty());
    assert_eq!(run(Some(1.5e-9), Some(1)), [RegimeWarning::ThinOxide]);
    assert_eq!(run(Some(12e-9), Some(1)), [RegimeWarning::ThickOxide]);
    assert_eq!(run(Some(3.5e-9), Some(2)), [RegimeWarning::MultilayerStack]);
    // β regimes, from the slope alone.
    assert_eq!(
        regime_warnings(Some(3.5e-9), Some(1), 0.9),
        [RegimeWarning::BetaBelowMeasured]
    );
    assert_eq!(
        regime_warnings(Some(3.5e-9), Some(1), 10.5),
        [RegimeWarning::BetaAboveMeasured]
    );
    // Boundaries: the thresholds themselves are inside the measured range.
    assert!(regime_warnings(Some(2.0e-9), Some(1), 1.0).is_empty());
    assert!(regime_warnings(Some(10.8e-9), Some(1), 10.0).is_empty());
    for w in [
        RegimeWarning::ThinOxide,
        RegimeWarning::ThickOxide,
        RegimeWarning::MultilayerStack,
        RegimeWarning::BetaBelowMeasured,
        RegimeWarning::BetaAboveMeasured,
    ] {
        assert!(!w.code().is_empty() && !w.message().is_empty());
    }
}

#[test]
fn edges_zero_one_censored_and_unbounded_eta() {
    // F -> 1.
    let late = low_tail(&X, &[], &q(1e6, 1.0), IntervalBasis::Profile).unwrap();
    assert_eq!(late.probability, 1.0);
    assert_eq!(late.interval.upper, 1.0);
    assert!(late.interval.lower > 0.99);
    // F -> 0 (underflow of the hazard).
    let early = low_tail(&X, &[], &q(1e-300, 1.0), IntervalBasis::Profile).unwrap();
    assert!(early.probability < 1e-200 && early.extrapolated);
    assert!(early.interval.lower >= 0.0 && early.interval.lower <= early.probability);
    assert!(early.interval.upper.is_finite());

    // Censored fit.
    let c = [
        false, false, true, false, true, false, false, false, true, false,
    ];
    let w = fit(&X, &c).unwrap().distribution();
    let lt = low_tail(&X, &c, &q(w.quantile(0.01), 1.0), IntervalBasis::Profile).unwrap();
    assert!((lt.probability - 0.01).abs() < 1e-12);
    assert!(lt.interval.lower < 0.01 && 0.01 < lt.interval.upper);
    assert_eq!(lt.effective_samples, 10.0);

    // A fit whose η upper bound is +∞ still gives a finite interval in [0, 1].
    let x = [1.0, 5.0, 5.0, 5.0, 5.0];
    let cc = [false, true, true, true, true];
    let f = fit(&x, &cc).unwrap();
    assert!(f.eta_bounds.upper.is_infinite());
    let lt = low_tail(&x, &cc, &q(2.0, 1.0), IntervalBasis::Profile).unwrap();
    let i = lt.interval;
    assert!(i.lower.is_finite() && i.upper.is_finite());
    assert!(0.0 <= i.lower && i.lower <= lt.probability && lt.probability <= i.upper);
    assert!(i.upper <= 1.0);
}

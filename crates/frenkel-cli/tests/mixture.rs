//! `[mixture]` (#882): the verdicts, the area scaling, the `[integrator]`
//! data source and the refusals. The shipped example is checked against the
//! library in `examples.rs`.

use frenkel::stats::mixture::{fit_bimodal, MixtureError};
use frenkel::stats::weibull::Weibull;
use frenkel::testing::DEFAULT_THREAD_COUNTS;
use frenkel_cli::output::Column;
use frenkel_cli::run::{run_text, run_text_threads};

fn example(name: &str) -> String {
    let p = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples")
        .join(name);
    std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

/// The `n` mid-point quantiles of one Weibull: a unimodal sample.
fn unimodal(n: u32) -> Vec<f64> {
    let w = Weibull::new(3.0, 5.0).unwrap();
    (0..n)
        .map(|k| w.quantile((f64::from(k) + 0.5) / f64::from(n)))
        .collect()
}

fn input(samples: &[f64], rest: &str) -> String {
    format!("schema_version = 1\n[mixture]\nsamples = {samples:?}\n{rest}")
}

fn refusal(text: &str) -> String {
    match run_text(text) {
        Err(e) => e.to_string(),
        Ok(_) => panic!("accepted: {text}"),
    }
}

#[test]
fn a_unimodal_sample_is_not_bimodal_and_succeeds() {
    let x = unimodal(60);
    let Err(MixtureError::NotBimodal(want)) = fit_bimodal(&x, &[]) else {
        panic!("the library should refuse this sample");
    };
    let text = input(&x, "[mixture.area_scaling]\narea_ratio = 10.0\n");
    let report = run_text(&text).unwrap();
    let s = report.summary.mixture.as_ref().unwrap();
    assert_eq!(s.verdict, "not_bimodal");
    assert!(s.reason.is_some());
    assert_eq!((s.n, s.failures), (60, 60));
    assert_eq!(s.single_aic.to_bits(), want.single_aic.to_bits());
    assert_eq!(s.mixture_aic, want.mixture_aic);
    let single = s.single.unwrap();
    assert_eq!(single.beta.to_bits(), want.single.beta.to_bits());
    assert_eq!(single.eta.to_bits(), want.single.eta.to_bits());
    assert!(s.p.is_none() && s.intrinsic.is_none() && s.log_likelihood.is_none());
    let area = s.area_scaling.as_ref().unwrap();
    assert!(!area.available && area.scaled.is_none() && area.reason.is_some());
    for n in DEFAULT_THREAD_COUNTS {
        let got = run_text_threads(&text, Some(n)).unwrap();
        assert_eq!(got.summary_json(), report.summary_json());
    }
}

#[test]
fn area_ratio_one_returns_the_unscaled_values() {
    let text = example("mixture.toml").replace("source_area = 1.0e-12", "source_area = 1.0e-11");
    let s = run_text(&text).unwrap().summary.mixture.unwrap();
    let scaled = s.area_scaling.unwrap().scaled.unwrap();
    let close = |a: f64, b: f64| assert!((a / b - 1.0).abs() < 1e-12, "{a} {b}");
    assert_eq!(scaled.p.to_bits(), s.p.unwrap().to_bits());
    close(scaled.intrinsic.eta, s.intrinsic.unwrap().eta);
    close(scaled.extrinsic.eta, s.extrinsic.unwrap().eta);
}

#[test]
fn unbounded_sides_are_null() {
    use frenkel::stats::weibull::Interval;
    use frenkel_cli::output::mixture::MixtureBounds;
    let b = MixtureBounds::from(Interval {
        lower: 0.0,
        upper: f64::INFINITY,
    });
    assert_eq!(
        serde_json::to_string(&b).unwrap(),
        r#"{"lower":0.0,"upper":null}"#
    );
}

/// `examples/integrator.toml` with a `[mixture]` and no samples of its own.
fn integrator_input() -> String {
    format!("{}\n[mixture]\n", example("integrator.toml"))
}

#[test]
fn integrator_output_is_fitted_and_left_unchanged() {
    let plain = run_text(&example("integrator.toml")).unwrap();
    assert!(plain.summary.mixture.is_none());
    assert!(!plain.summary_json().contains("mixture"));
    let report = run_text(&integrator_input()).unwrap();
    assert_eq!(report.samples_csv(), plain.samples_csv());

    let column = |name: &str| {
        &report
            .samples
            .columns
            .iter()
            .find(|(h, _)| h == name)
            .unwrap()
            .1
    };
    let (Column::Float(t_bd), Column::Flag(censored)) = (column("t_BD"), column("censored")) else {
        panic!("column types");
    };
    let s = report.summary.mixture.as_ref().unwrap();
    assert_eq!(s.data_source, "integrator");
    assert_eq!(s.n, t_bd.len());
    match fit_bimodal(t_bd, censored) {
        Ok(fit) => assert_eq!(s.p.map(f64::to_bits), Some(fit.p.to_bits())),
        Err(MixtureError::NotBimodal(n)) => {
            assert_eq!(s.single_aic.to_bits(), n.single_aic.to_bits());
        }
        Err(e) => panic!("{e}"),
    }
    for n in DEFAULT_THREAD_COUNTS {
        let got = run_text_threads(&integrator_input(), Some(n)).unwrap();
        assert_eq!(got.summary_json(), report.summary_json());
        assert_eq!(got.samples_csv(), report.samples_csv());
    }
}

#[test]
fn a_population_run_is_fitted_too() {
    let text = format!("{}\n[mixture]\n", example("population.toml"));
    let s = run_text(&text).unwrap().summary.mixture.unwrap();
    assert_eq!(s.data_source, "integrator");
}

#[test]
fn an_infinite_censoring_time_is_refused() {
    // At 0 V no defect is ever generated, and the stress has no end.
    let text = integrator_input().replace("voltage = 4.5", "voltage = 0.0");
    let e = refusal(&text);
    assert!(e.contains("never broke down"), "{e}");
}

#[test]
fn an_unrepresentable_estimate_is_refused() {
    // Finite input whose fitted scale overflows.
    let mut x: Vec<f64> = (1..=8).map(|k| f64::from(k) / 8.0 * 1e308).collect();
    x.resize(32, 1e308);
    let censored: Vec<bool> = (0..32).map(|k| k >= 8).collect();
    let e = refusal(&input(&x, &format!("censored = {censored:?}\n")));
    assert!(e.contains("outside the floating-point range"), "{e}");
}

#[test]
fn unit_area_scaling_keeps_a_quantile_between_separated_modes() {
    // A quarter of the values from one mode, the rest a thousand times later:
    // the CDF is flat at 0.25, so one rounding step of the weight moves the
    // quantile by nearly sixfold.
    let group = |n: u32, eta: f64| {
        (0..n).map(move |k| eta * (-(-(f64::from(k) + 0.5) / f64::from(n)).ln_1p()).powf(1.0 / 8.0))
    };
    let x: Vec<f64> = group(16, 1.0).chain(group(48, 1000.0)).collect();
    let text = input(
        &x,
        "[mixture.area_scaling]\narea_ratio = 1.0\nquantiles = [0.25]\n",
    );
    let s = run_text(&text).unwrap().summary.mixture.unwrap();
    let scaled = s.area_scaling.unwrap().scaled.unwrap();
    assert_eq!(scaled.p.to_bits(), s.p.unwrap().to_bits());
    // Independent 110-digit inversion of the unscaled fitted modes.
    let got = scaled.at_quantiles[0].value;
    assert!((got / 1.601_319_466 - 1.0).abs() < 1e-6, "{got}");
}

#[test]
fn an_overflowing_bound_is_refused_not_unbounded() {
    let mut x: Vec<f64> = (1..=8).map(|k| f64::from(k) / 8.0).collect();
    x.resize(10, 1.0);
    let censored: Vec<bool> = (0..10).map(|k| k >= 8).collect();
    let rest = format!("censored = {censored:?}\n");
    let s = run_text(&input(&x, &rest))
        .unwrap()
        .summary
        .mixture
        .unwrap();
    let upper = s.single.unwrap().eta_bounds_95.upper.unwrap();
    assert!((upper / 1.343_673_397_4 - 1.0).abs() < 1e-8, "{upper}");
    // The same data in a unit where only that bound overflows.
    let big: Vec<f64> = x.iter().map(|v| v * 1.55e308).collect();
    let e = refusal(&input(&big, &rest));
    assert!(e.contains("outside the floating-point range"), "{e}");
}

#[test]
fn bad_input_is_refused() {
    let ok = unimodal(10);
    for (text, needle) in [
        (input(&unimodal(7), ""), "need at least 8"),
        (input(&ok, "censored = [true]\n"), "censored has 1 entries"),
        (input(&[1.0, -2.0], ""), "positive and finite"),
        (input(&[1.0, 0.0], ""), "positive and finite"),
        (
            "schema_version = 1\n[mixture]\nsamples = [1.0, inf]\n".into(),
            "positive and finite",
        ),
        (input(&ok, "sample_count = 3\n"), "sample_count"),
        (input(&ok, "[mixture.area_scaling]\nratio = 2.0\n"), "ratio"),
        (input(&ok, "[mixture.area_scaling]\n"), "exactly one of"),
        (
            input(&ok, "[mixture.area_scaling]\ntarget_area = 1.0e-9\n"),
            "exactly one of",
        ),
        (
            input(&ok, "[mixture.area_scaling]\narea_ratio = 0.0\n"),
            "area_ratio",
        ),
        (
            input(&ok, "[mixture.area_scaling]\narea_ratio=2\nvalues=[0.0]\n"),
            "values[0]",
        ),
        (
            input(
                &ok,
                "[mixture.area_scaling]\narea_ratio=2\nquantiles=[1.0]\n",
            ),
            "quantiles[0]",
        ),
        (
            input(&ok, "[weibull]\nsamples = [1.0, 2.0]\n"),
            "weibull.samples",
        ),
        ("schema_version = 1\n[mixture]\n".into(), "needs it"),
        (
            "schema_version = 1\n[mixture]\ncensored = [true]\n".into(),
            "applies to `samples` only",
        ),
        (
            format!("{}samples = [1.0, 2.0]\n", integrator_input()),
            "cannot be combined with [integrator]",
        ),
        (
            format!("{}quantity = \"Q_BD\"\n", integrator_input()),
            "must be \"t_BD\"",
        ),
        (
            integrator_input().replace("seed = 1", "seed = 1\ntable = \"quantiles\""),
            "quantile table",
        ),
    ] {
        let e = refusal(&text);
        assert!(e.contains(needle), "{text}: {e}");
    }
}

//! Runs every committed example through the CLI front end, and checks the
//! output against the library and across thread counts.

use std::path::Path;

use frenkel::conduction::qpc::{BranchThreshold, QuantumPointContact, SpotBranch};
use frenkel::conduction::stack::{
    Drive, GroupInjection, SeriesCircuit, Spot, SpotModel, StackIv, StackState,
};
use frenkel::conduction::{Conduction, ConductionLayer, DirectTunnelling};
use frenkel::fields::{self, Geometry, Layer};
use frenkel::integrator::{self, Problem};
use frenkel::kinetics::injection_energy::InjectionEnergy;
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::kinetics::GenerationRate;
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::stack::{self, Stack, StackLayer};
use frenkel::stats::low_tail::Query;
use frenkel::stats::low_tail_uncertainty::Declarations;
use frenkel::stats::weibull;
use frenkel::stress::{ConstantVoltage, PulsedStress};
use frenkel::testing::{assert_identical_across_threads, DEFAULT_THREAD_COUNTS};
use frenkel_cli::output::{Report, ReportedParameter};
use frenkel_cli::run::{run_text, write_report};
use frenkel_cli::CliError;

fn example(name: &str) -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples")
        .join(name);
    std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

/// Writes `report` to a fresh temporary directory named for `name`, reads
/// `summary.json` and `samples.csv` back as a consumer would, removes the
/// directory, and returns the parsed summary and the CSV text.
///
/// The writer creates `samples.csv` only when the report declares sample
/// columns, so a missing file is `None`; any other I/O error names the path.
fn report_on_disk(name: &str, report: &Report) -> (serde_json::Value, Option<String>) {
    let dir = std::env::temp_dir().join(format!("frenkel-cli-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    write_report(report, &dir).unwrap();
    let read = |file: &Path| {
        std::fs::read_to_string(file).unwrap_or_else(|e| panic!("{}: {e}", file.display()))
    };
    let json = serde_json::from_str(&read(&dir.join("summary.json"))).unwrap();
    let samples = dir.join("samples.csv");
    let csv = match std::fs::read_to_string(&samples) {
        Ok(csv) => Some(csv),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => None,
        Err(e) => panic!("{}: {e}", samples.display()),
    };
    let _ = std::fs::remove_dir_all(&dir);
    (json, csv)
}

#[test]
fn each_example_runs_and_writes_parseable_output() {
    for name in ["percolation.toml", "weibull.toml"] {
        let report = run_text(&example(name)).unwrap_or_else(|e| panic!("{name}: {e}"));
        let (json, csv) = report_on_disk(name, &report);
        assert_eq!(json["schema_version"], 1);
        assert!(json["weibull"]["beta"].as_f64().unwrap() > 0.0);
        let csv = csv.unwrap_or_else(|| panic!("{name}: no samples.csv"));
        let mut lines = csv.lines();
        let header: Vec<&str> = lines.next().unwrap().split(',').collect();
        assert!(lines.clone().count() > 0);
        for l in lines {
            assert_eq!(l.split(',').count(), header.len());
        }
    }
}

fn n_bd_from_csv(csv: &str) -> Vec<u64> {
    let mut lines = csv.lines();
    let header: Vec<&str> = lines.next().unwrap().split(',').collect();
    let col = header.iter().position(|h| *h == "N_BD").unwrap();
    lines
        .map(|l| {
            l.split(',')
                .nth(col)
                .unwrap()
                .parse::<f64>()
                .unwrap()
                .to_bits()
        })
        .collect()
}

#[test]
fn percolation_matches_the_library_bit_for_bit() {
    let report = run_text(&example("percolation.toml")).unwrap();
    let lattice = Lattice::from_parameters(
        Parameter::assumed(1.0e-9, "m"),
        Parameter::assumed(6.4e-17, "m^2"),
        Parameter::assumed(4.0e-9, "m"),
    )
    .unwrap();
    let lib = frenkel::percolation::run(&lattice, NeighbourRule::Face, 1, 0, 64).unwrap();
    let want: Vec<u64> = lib.iter().map(|r| r.n_bd.to_bits()).collect();
    // Through the CSV text: shortest round-trip formatting keeps every bit.
    assert_eq!(n_bd_from_csv(&report.samples_csv()), want);
    // The Weibull fit is of the same numbers.
    let n_bd: Vec<f64> = lib.iter().map(|r| r.n_bd).collect();
    let fit = weibull::fit(&n_bd, &[]).unwrap();
    let w = report.summary.weibull.as_ref().unwrap();
    assert_eq!(w.beta.to_bits(), fit.beta.to_bits());
    assert_eq!(w.eta.to_bits(), fit.eta.to_bits());
}

#[test]
fn weibull_example_matches_the_library_fit() {
    let report = run_text(&example("weibull.toml")).unwrap();
    let x = [12.0, 15.5, 18.2, 21.0, 24.4, 30.1, 36.8, 50.0];
    let c = [false, false, false, false, false, false, false, true];
    let fit = weibull::fit(&x, &c).unwrap();
    let w = report.summary.weibull.as_ref().unwrap();
    assert_eq!(w.beta.to_bits(), fit.beta.to_bits());
    assert_eq!(w.eta.to_bits(), fit.eta.to_bits());
    assert_eq!(w.failures, 7);
    let csv = report.samples_csv();
    assert!(csv.starts_with("sample,t_BD,censored\n"));
    assert!(
        csv.trim_end().ends_with(",true"),
        "censored sample is explicit"
    );
}

#[test]
fn mixture_example_matches_the_library() {
    use frenkel::stats::mixture::{fit_bimodal, scale_modes_to_area};
    let text = example("mixture.toml");
    let report = run_text(&text).unwrap();
    let input = frenkel_cli::input::Input::parse(&text).unwrap();
    let m = input.mixture.unwrap();
    let (x, c) = (m.samples.unwrap(), m.censored.unwrap());
    let fit = fit_bimodal(&x, &c).unwrap();
    let (json, csv) = report_on_disk("mixture.toml", &report);
    assert!(csv.unwrap().starts_with("sample,t_BD,censored\n"));
    let s = report.summary.mixture.clone().unwrap();
    assert_eq!(s.verdict, "bimodal");
    assert_eq!(s.data_source, "user");
    assert_eq!((s.n, s.failures), (fit.n, fit.failures));
    let bits = f64::to_bits;
    assert_eq!(s.p.map(bits), Some(bits(fit.p)));
    assert_eq!(s.p_bounds_95, Some(fit.p_bounds.into()));
    for (got, w, beta, eta) in [
        (
            s.intrinsic,
            fit.intrinsic,
            fit.beta_i_bounds,
            fit.eta_i_bounds,
        ),
        (
            s.extrinsic,
            fit.extrinsic,
            fit.beta_e_bounds,
            fit.eta_e_bounds,
        ),
    ] {
        let got = got.unwrap();
        assert_eq!(bits(got.beta), bits(w.beta));
        assert_eq!(bits(got.eta), bits(w.eta));
        assert_eq!(got.beta_bounds_95, beta.into());
        assert_eq!(got.eta_bounds_95, eta.into());
    }
    assert_eq!(s.bounds_regular, Some(fit.bounds_regular));
    assert_eq!(s.log_likelihood.map(bits), Some(bits(fit.log_likelihood)));
    assert_eq!(s.mixture_aic.map(bits), Some(bits(fit.aic)));
    assert_eq!(bits(s.single_aic), bits(fit.single_aic));

    let area = s.area_scaling.unwrap();
    let ratio = 1.0e-11 / 1.0e-12;
    assert_eq!(bits(area.area_ratio), bits(ratio));
    let want = scale_modes_to_area(&fit, ratio).unwrap();
    let got = area.scaled.unwrap();
    assert_eq!(got.weight_rule_source, "assumed");
    assert_eq!(bits(got.p), bits(want.p));
    assert_eq!(bits(got.intrinsic.eta), bits(want.intrinsic.eta));
    assert_eq!(bits(got.extrinsic.eta), bits(want.extrinsic.eta));
    assert_eq!(got.at_values.len(), 3);
    for v in got.at_values {
        assert_eq!(bits(v.probability), bits(want.cdf(v.value)));
    }
    assert_eq!(got.at_quantiles.len(), 2);
    for q in got.at_quantiles {
        assert_eq!(bits(q.value), bits(want.quantile(q.p).unwrap()));
    }
    assert_eq!(json["mixture"]["verdict"], "bimodal");

    let threads = |n| {
        let r = frenkel_cli::run::run_text_threads(&text, Some(n)).unwrap();
        (r.summary_json(), r.samples_csv())
    };
    for n in DEFAULT_THREAD_COUNTS {
        assert_eq!(threads(n), (report.summary_json(), report.samples_csv()));
    }
}

#[test]
fn low_tail_example_matches_the_library() {
    use frenkel::stats::low_tail::{low_tail, IntervalBasis, Query};
    let report = run_text(&example("low_tail.toml")).unwrap();
    let x = [12.0, 15.5, 18.2, 21.0, 24.4, 30.1, 36.8, 50.0];
    let c = [false, false, false, false, false, false, false, true];
    let query = Query {
        time: 0.5,
        area_ratio: 0.01,
        t_ox: Some(1.5e-9),
        layers: Some(1),
    };
    let lt = low_tail(&x, &c, &query, IntervalBasis::Profile).unwrap();
    let s = report.summary.low_tail.as_ref().unwrap();
    assert_eq!(s.probability.to_bits(), lt.probability.to_bits());
    assert_eq!(s.interval_95.lower.to_bits(), lt.interval.lower.to_bits());
    assert_eq!(s.interval_95.upper.to_bits(), lt.interval.upper.to_bits());
    assert_eq!(s.method, "weibull-analytic");
    assert_eq!(s.effective_samples, 8.0);
    assert!(s.extrapolated, "F = {} is below 1/8", s.probability);
    let codes: Vec<&str> = s.warnings.iter().map(|w| w.code.as_str()).collect();
    assert_eq!(codes, ["thin-oxide"]);

    let (json, _) = report_on_disk("low-tail", &report);
    let l = &json["low_tail"];
    for key in [
        "time",
        "area_ratio",
        "probability",
        "interval_95",
        "method",
        "effective_samples",
        "extrapolated",
        "warnings",
    ] {
        assert!(!l[key].is_null(), "summary.json low_tail.{key}");
    }
    assert_eq!(l["warnings"][0]["code"], "thin-oxide");
}

#[test]
fn low_tail_splitting_example_matches_the_library() {
    use frenkel::percolation::splitting::{estimate, SplittingConfig};
    // Fewer particles than the committed example, for test time; the keys
    // are the same.
    let text = example("low_tail_splitting.toml").replace("20000", "500");
    let report = run_text(&text).unwrap();
    let a0 = Parameter::assumed(1.0e-9, "m");
    let area = Parameter::assumed(6.4e-17, "m^2");
    let t_ox = Parameter::assumed(4.0e-9, "m");
    let lattice = Lattice::from_parameters(a0, area, t_ox).unwrap();
    let config = SplittingConfig {
        defects: 4,
        roots: 40,
        particles: 500,
        levels: SplittingConfig::default_levels(&lattice),
    };
    let lt = estimate(&lattice, NeighbourRule::Face, 11, &config).unwrap();
    let s = report.summary.low_tail.as_ref().unwrap();
    assert_eq!(s.probability.to_bits(), lt.probability.to_bits());
    assert_eq!(s.interval_95.lower.to_bits(), lt.interval.lower.to_bits());
    assert_eq!(s.interval_95.upper.to_bits(), lt.interval.upper.to_bits());
    assert_eq!(
        s.effective_samples.to_bits(),
        lt.effective_samples.to_bits()
    );
    assert_eq!(s.method, "multilevel-splitting");
    assert_eq!(
        (s.defects, s.roots, s.particles),
        (Some(4), Some(40), Some(500))
    );
    assert!(s.time.is_none() && s.area_ratio.is_none());

    let (json, _) = report_on_disk("low-tail-splitting", &report);
    let l = &json["low_tail"];
    for key in [
        "probability",
        "interval_95",
        "method",
        "effective_samples",
        "extrapolated",
        "warnings",
        "defects",
        "roots",
        "particles",
    ] {
        assert!(!l[key].is_null(), "summary.json low_tail.{key}");
    }
    assert!(l["time"].is_null() && l["area_ratio"].is_null());

    // Bit-identical on 1, 2 and 8 threads, through the CLI front end.
    let bits = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        let r = run_text(&text).unwrap();
        let s = r.summary.low_tail.unwrap();
        (s.probability.to_bits(), s.interval_95.upper.to_bits())
    });
    assert_eq!(bits.0, lt.probability.to_bits());
}

/// Issue #549: the `lattice.*` provenance rows survive an inert `[circuit]`.
///
/// `[lattice]` was built, and its parameters reported, at four call sites in
/// `run::execute`, each with its own hand-written "report once" guard. The
/// splitting branch suppressed its report whenever a `[circuit]` *section*
/// existed, while the circuit branch reported only when the circuit was
/// *active* (`CircuitSection::is_active`: `series_resistance` or
/// `compliance_current`). An inactive `[circuit]` fell through both and
/// emptied the `parameters` array, which `docs/data-provenance.md` makes a
/// first-class output.
#[test]
fn an_inert_circuit_keeps_the_lattice_parameters() {
    let text = example("low_tail_splitting.toml").replace("20000", "500");
    // `voltage` alone leaves the circuit inactive: no spot is grown, so the
    // run computes exactly what it does without the section.
    let with_circuit = format!("{text}\n[circuit]\nvoltage = 5.0\n");

    let lattice_rows = |text: &str| -> Vec<ReportedParameter> {
        run_text(text)
            .unwrap_or_else(|e| panic!("{e}"))
            .summary
            .parameters
            .into_iter()
            .filter(|p| p.name.starts_with("lattice."))
            .collect()
    };
    let plain = lattice_rows(&text);
    let inert = lattice_rows(&with_circuit);

    assert_eq!(
        plain.iter().map(|p| p.name.as_str()).collect::<Vec<&str>>(),
        ["lattice.a0", "lattice.area", "lattice.thickness"],
        "the example itself must report the lattice"
    );
    assert_eq!(
        inert, plain,
        "an inactive [circuit] changes no physics and must not drop the \
         lattice provenance rows"
    );
}

#[test]
fn low_tail_splitting_input_errors() {
    let base = example("low_tail_splitting.toml");
    let e = err(&base.replace("defects = 4 ", "#"));
    assert!(e.contains("low_tail.defects"), "{e}");
    let e = err(&base.replace(
        "seed = 11",
        "time = 1.0
seed = 11",
    ));
    assert!(e.contains("low_tail.time"), "{e}");
    let e = err(&base.replace("roots = 40 ", "roots = 1 #"));
    assert!(e.contains("roots"), "{e}");
    let e = err(&base.replace("particles = 20000 ", "levels = [3, 2] #"));
    assert!(e.contains("levels"), "{e}");
    // The splitting keys do not apply to the analytic route.
    let e = err(
        "schema_version = 1\n[weibull]\nsamples=[1.0,2.0,3.0]\n[low_tail]\ntime=1.0\ndefects=3\n",
    );
    assert!(e.contains("low_tail.defects"), "{e}");
    // No [lattice]: the section cannot run.
    let e = err(
        "schema_version = 1\n[low_tail]\nmethod = \"multilevel-splitting\"\nseed=1\ndefects=3\n",
    );
    assert!(e.contains("go together") || e.contains("[lattice]"), "{e}");
}

#[test]
fn low_tail_input_errors() {
    let base = "schema_version = 1\n[weibull]\nsamples=[1.0,2.0,3.0]\n";
    let e = err("schema_version = 1\n[weibull]\nsamples=[1.0,2.0]\n[low_tail]\ntime=-1.0\n");
    assert!(e.contains("low_tail.time"), "{e}");
    let e = err(&format!("{base}[low_tail]\ntime=1.0\narea_ratio=0.0\n"));
    assert!(e.contains("low_tail.area_ratio"), "{e}");
    let e = err(&format!("{base}[low_tail]\ntime=1.0\nlayers=0\n"));
    assert!(e.contains("low_tail.layers"), "{e}");
    let e = err(
        "schema_version = 1\n[weibull]\nquantity=\"Q_BD\"\nsamples=[1.0,2.0,3.0]\n[low_tail]\ntime=1.0\n"
    );
    assert!(e.contains("t_BD"), "{e}");
}

#[test]
fn low_tail_without_declarations_only_gains_the_exact_statement() {
    use frenkel::stats::low_tail::{low_tail, IntervalBasis, Query};
    let report = run_text(&example("low_tail.toml")).unwrap();
    let s = report.summary.low_tail.as_ref().unwrap();
    let u = s.uncertainty.as_ref().unwrap();
    assert_eq!(u.treated_exact, ["extension-slope", "area-ratio", "time"]);
    assert!(u.parameter_interval_95.is_none() && u.combined_interval_95.is_none());
    // Every existing field is the library's, bit for bit.
    let x = [12.0, 15.5, 18.2, 21.0, 24.4, 30.1, 36.8, 50.0];
    let c = [false, false, false, false, false, false, false, true];
    let q = Query {
        time: 0.5,
        area_ratio: 0.01,
        t_ox: Some(1.5e-9),
        layers: Some(1),
    };
    let lt = low_tail(&x, &c, &q, IntervalBasis::Profile).unwrap();
    assert_eq!(s.probability.to_bits(), lt.probability.to_bits());
    // The JSON: the block holds only the two statement keys.
    let json: serde_json::Value = serde_json::from_str(&report.summary_json()).unwrap();
    let keys: Vec<&String> = json["low_tail"]["uncertainty"]
        .as_object()
        .unwrap()
        .keys()
        .collect();
    assert_eq!(keys, ["statement", "treated_exact"]);
}

#[test]
fn low_tail_uncertainty_example_has_three_intervals_and_a_dominant_input() {
    let plain = run_text(&example("low_tail.toml")).unwrap();
    let report = run_text(&example("low_tail_uncertainty.toml")).unwrap();
    let s = report.summary.low_tail.as_ref().unwrap();
    let u = s.uncertainty.as_ref().unwrap();
    let sampling = u.sampling_interval_95.unwrap();
    let param = u.parameter_interval_95.unwrap();
    let comb = u.combined_interval_95.unwrap();
    assert_eq!(sampling.lower.to_bits(), s.interval_95.lower.to_bits());
    assert_eq!(sampling.upper.to_bits(), s.interval_95.upper.to_bits());
    assert!(param.upper > param.lower);
    assert!(comb.lower <= sampling.lower && comb.upper >= sampling.upper);
    assert_eq!(u.dominant_input.as_deref(), Some("extension-slope"));
    let alt = u.alternatives.as_ref().unwrap();
    assert!(alt.low.probability <= alt.high.probability);
    assert_eq!(u.inputs.len(), 3);
    assert_eq!(u.treated_exact, ["time"]);
    assert!(plain.summary.low_tail.is_some());
}

fn uncertainty_example_declarations() -> Declarations<'static> {
    use frenkel::stats::uncertainty::Alternative;
    Declarations {
        slope_alternatives: vec![
            Alternative {
                value: 1.80,
                citation: "Wu2002",
            },
            Alternative {
                value: 1.55,
                citation: "Degraeve1995 (replotted in OConnor2005 Fig. 3.8)",
            },
        ],
        area_ratio_relative: Some(0.1),
        ..Declarations::default()
    }
}

fn assert_analytic_low_tail_is_the_library(
    report: &Report,
    x: &[f64],
    c: &[bool],
    query: &Query,
    decl: Option<&Declarations<'_>>,
) {
    use frenkel::stats::low_tail::{low_tail, IntervalBasis, LowTail};
    use frenkel::stats::low_tail_uncertainty::low_tail_uncertainty;
    let s = report.summary.low_tail.as_ref().unwrap();
    let u = s.uncertainty.as_ref().unwrap();
    let bits = |what: &str, got: f64, want: f64| {
        assert_eq!(got.to_bits(), want.to_bits(), "{what}: {got:e} vs {want:e}");
    };
    let base = |lt: &LowTail| {
        assert_eq!(s.method, "weibull-analytic");
        bits(
            "effective samples",
            s.effective_samples,
            lt.effective_samples,
        );
        bits("probability", s.probability, lt.probability);
        bits("interval lower", s.interval_95.lower, lt.interval.lower);
        bits("interval upper", s.interval_95.upper, lt.interval.upper);
        assert_eq!(s.extrapolated, lt.extrapolated);
        let codes: Vec<&str> = s.warnings.iter().map(|w| w.code.as_str()).collect();
        let want: Vec<&str> = lt.warnings.iter().map(|w| w.code()).collect();
        assert_eq!(codes, want);
    };
    let Some(decl) = decl else {
        base(&low_tail(x, c, query, IntervalBasis::Profile).unwrap());
        assert!(
            u.sampling_interval_95.is_none()
                && u.parameter_interval_95.is_none()
                && u.combined_interval_95.is_none()
        );
        return;
    };
    let r = low_tail_uncertainty(x, c, query, IntervalBasis::Profile, decl).unwrap();
    base(&r.base);
    let sampling = u.sampling_interval_95.unwrap();
    bits(
        "sampling lower",
        sampling.lower,
        r.sampling_interval().lower,
    );
    bits(
        "sampling upper",
        sampling.upper,
        r.sampling_interval().upper,
    );
    let param = u.parameter_interval_95.unwrap();
    bits("parameter lower", param.lower, r.parameter_interval.lower);
    bits("parameter upper", param.upper, r.parameter_interval.upper);
    let comb = u.combined_interval_95.unwrap();
    bits("combined lower", comb.lower, r.combined_interval.lower);
    bits("combined upper", comb.upper, r.combined_interval.upper);
    let alt = u.alternatives.as_ref().unwrap();
    let a = r.alternatives.unwrap();
    for (cli, lib) in [(&alt.low, a.low), (&alt.high, a.high)] {
        bits("alternative probability", cli.probability, lib.0);
        assert_eq!(
            (cli.value, cli.source.as_str()),
            (lib.1.value, lib.1.citation)
        );
    }
}

#[test]
fn low_tail_uncertainty_example_matches_the_library() {
    let report = run_text(&example("low_tail_uncertainty.toml")).unwrap();
    let x = [12.0, 15.5, 18.2, 21.0, 24.4, 30.1, 36.8, 50.0];
    let c = [false, false, false, false, false, false, false, true];
    let query = Query {
        time: 0.5,
        area_ratio: 0.01,
        t_ox: Some(3.0e-9),
        layers: Some(1),
    };
    assert_analytic_low_tail_is_the_library(
        &report,
        &x,
        &c,
        &query,
        Some(&uncertainty_example_declarations()),
    );
}

#[test]
fn analytic_low_tail_on_complete_samples_matches_the_library() {
    let x = [12.0, 15.5, 18.2, 21.0, 24.4, 30.1, 36.8, 50.0];
    let censored = "censored = [false, false, false, false, false, false, false, true]\n";
    for (name, t_ox, decl) in [
        ("low_tail.toml", 1.5e-9, None),
        (
            "low_tail_uncertainty.toml",
            3.0e-9,
            Some(uncertainty_example_declarations()),
        ),
    ] {
        let original = example(name);
        let text = original.replacen(censored, "", 1);
        assert_ne!(text, original, "{name}: the censored line is gone");
        let report = run_text(&text).unwrap();
        let query = Query {
            time: 0.5,
            area_ratio: 0.01,
            t_ox: Some(t_ox),
            layers: Some(1),
        };
        assert_analytic_low_tail_is_the_library(&report, &x, &[], &query, decl.as_ref());
        assert!(
            !report.samples_csv().contains(",true"),
            "{name}: every sample is a failure"
        );
    }
}

#[test]
fn a_low_tail_request_leaves_the_fit_summary_and_the_samples_unchanged() {
    let plain = run_text(&example("weibull.toml")).unwrap();
    assert!(plain.summary.low_tail.is_none());
    for name in ["low_tail.toml", "low_tail_uncertainty.toml"] {
        let report = run_text(&example(name)).unwrap();
        assert!(report.summary.low_tail.is_some(), "{name}");
        assert_eq!(
            report.summary.weibull, plain.summary.weibull,
            "{name}: fit summary"
        );
        assert_eq!(
            report.samples_csv(),
            plain.samples_csv(),
            "{name}: samples.csv"
        );
    }
}

#[test]
fn uncertainty_declarations_are_refused_naming_the_key() {
    let base = "schema_version = 1\n[weibull]\nsamples=[1.0,2.0,3.0,4.0]\n\
                [low_tail]\ntime=1.0\n";
    for (decl, key) in [
        ("[uncertainty]\nbogus=1\n", "bogus"),
        (
            "[uncertainty.extension-slope]\nsigma=-0.1\n",
            "extension-slope.sigma",
        ),
        (
            "[uncertainty.extension-slope]\nsigma=nan\n",
            "extension-slope.sigma",
        ),
        ("[uncertainty.extension-slope]\n", "extension-slope"),
        (
            "[uncertainty.extension-slope]\nalternatives=[]\n",
            "extension-slope.alternatives",
        ),
        (
            "[uncertainty.extension-slope]\nalternatives=[{value=1.0}]\n",
            "alternatives[0] needs a non-empty source",
        ),
        (
            "[uncertainty.extension-slope]\nalternatives=[{value=1.0, source=\" \"}]\n",
            "alternatives[0] needs a non-empty source",
        ),
        (
            "[uncertainty.area-ratio]\nrelative_sigma=-1.0\n",
            "area-ratio.relative_sigma",
        ),
        (
            "[uncertainty.time]\n",
            "uncertainty.time needs relative_sigma",
        ),
        (
            "[uncertainty]\nanchor_quantile=1.5\n",
            "uncertainty.anchor_quantile",
        ),
        ("[uncertainty.tau]\nsigma=1.0\n", "tau"),
    ] {
        let e = err(&format!("{base}{decl}"));
        assert!(e.contains(key), "{decl:?}: {e}");
    }
}

#[test]
fn zero_sigma_is_exact_and_an_unused_declaration_does_not_fail() {
    let base = "schema_version = 1\n[weibull]\nsamples=[12.0,15.5,18.2,21.0,24.4,30.1]\n\
                [low_tail]\ntime=0.5\narea_ratio=0.5\n";
    let r = run_text(&format!("{base}[uncertainty.extension-slope]\nsigma=0.0\n")).unwrap();
    let u = r.summary.low_tail.unwrap().uncertainty.unwrap();
    assert!(u.treated_exact.contains(&"extension-slope".to_owned()));
    // [uncertainty] with no analytic [low_tail]: warned about, not refused.
    let r = run_text(
        "schema_version = 1\n[weibull]\nsamples=[1.0,2.0,3.0]\n\
         [uncertainty.time]\nrelative_sigma=0.1\n",
    )
    .unwrap();
    assert!(r.summary.low_tail.is_none());
}

fn assert_output_identical_across_threads(text: &str) -> (String, String) {
    assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        let r = run_text(text).unwrap();
        (r.summary_json(), r.samples_csv())
    })
}

#[test]
fn output_is_identical_on_1_2_and_8_threads() {
    assert_output_identical_across_threads(&example("percolation.toml"));
}

fn err(text: &str) -> String {
    match run_text(text) {
        Ok(_) => panic!("expected an error"),
        Err(e) => e.to_string(),
    }
}

#[test]
fn schema_version_errors_name_the_supported_versions() {
    let missing = err("[weibull]\nsamples=[1.0,2.0]\n");
    assert!(missing.contains("schema_version") && missing.contains("supported versions: 1"));
    let bad = err("schema_version = 2\n[weibull]\nsamples=[1.0,2.0]\n");
    assert!(bad.contains("unsupported") && bad.contains("supported versions: 1"));
    let text = err("schema_version = \"1\"\n");
    assert!(text.contains("supported versions: 1"));
}

#[test]
fn unknown_keys_and_future_sections_are_rejected() {
    let typo = err("schema_version = 1\n[weibull]\nsamples=[1.0,2.0]\nsample_count = 3\n");
    assert!(typo.contains("sample_count"), "{typo}");
    let later = err("schema_version = 1\n[fieldmap]\n[weibull]\nsamples=[1.0,2.0]\n");
    assert!(later.contains("fieldmap"), "{later}");
    let nested =
        err(&example("percolation.toml")
            .replace("area =", "area = { value = 6.4e-17, bogus = 1 } #"));
    assert!(nested.contains("bogus"), "{nested}");
}

#[test]
fn invalid_requests_are_refused() {
    // Nothing to run.
    assert!(err("schema_version = 1\n").contains("nothing to run"));
    // Lattice without percolation.
    let t = example("percolation.toml");
    let lattice_only = "schema_version = 1\n[lattice]\narea = 6.4e-17\nthickness = 4.0e-9\n\
                        [weibull]\nsamples = [1.0, 2.0]\n";
    assert!(err(lattice_only).contains("go together"));
    // Zero samples.
    assert!(err(&t.replace("samples = 64", "samples = 0")).contains("at least 1"));
    // Non-finite and bad uncertainty.
    assert!(err(&t.replace("area = 6.4e-17", "area = nan")).contains("finite"));
    assert!(err(&t.replace(
        "area = 6.4e-17",
        "area = { value = 6.4e-17, uncertainty = -1.0 }"
    ))
    .contains("uncertainty"));
    // Geometry the library refuses.
    assert!(err(&t.replace("thickness = 4.0e-9", "thickness = 4.5e-9")).contains("[lattice]"));
    // Weibull data problems.
    assert!(err("schema_version = 1\n[weibull]\nsamples=[1.0]\n").contains("[weibull]"));
    assert!(
        err("schema_version = 1\n[weibull]\nsamples=[1.0,2.0]\ncensored=[true]\n")
            .contains("entries")
    );
    assert!(err("schema_version = 1\n[weibull]\nsamples=[1.0,-2.0]\n").contains("positive"));
    assert!(
        err("schema_version = 1\n[weibull]\nsamples=[1.0,2.0]\ncensored=[true,true]\n")
            .contains("[weibull]")
    );
    // Weibull of percolation needs percolation.
    assert!(err("schema_version = 1\n[weibull]\n").contains("[percolation]"));
    // Data and percolation cannot be mixed.
    assert!(err(&format!("{t}\n").replace(
        "[weibull]             # no `samples`: fits the percolation N_BD",
        "[weibull]\nsamples=[1.0,2.0]"
    ))
    .contains("cannot be combined"));
}

#[test]
fn provenance_distinguishes_user_values_from_library_defaults() {
    let report = run_text(&example("percolation.toml")).unwrap();
    let json: serde_json::Value = serde_json::from_str(&report.summary_json()).unwrap();
    let params = json["parameters"].as_array().unwrap();
    let get = |n: &str| params.iter().find(|p| p["name"] == n).unwrap();
    assert_eq!(get("lattice.area")["source"], "user");
    assert_eq!(get("lattice.thickness")["source"], "user");
    // a0 is not in the example: the library default keeps its own source.
    assert_eq!(get("lattice.a0")["source"], "assumed");
    assert_eq!(get("lattice.a0")["unit"], "m");
    assert_eq!(get("lattice.a0")["uncertainty"], serde_json::Value::Null);

    // With and without an uncertainty; a user a0 overrides the default.
    let t = example("percolation.toml").replace(
        "area = 6.4e-17",
        "a0 = { value = 1.0e-9, uncertainty = 1.0e-11 }\narea = 6.4e-17",
    );
    let json: serde_json::Value =
        serde_json::from_str(&run_text(&t).unwrap().summary_json()).unwrap();
    let a0 = json["parameters"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["name"] == "lattice.a0")
        .unwrap()
        .clone();
    assert_eq!(a0["source"], "user");
    assert_eq!(a0["uncertainty"], 1.0e-11);
}

#[test]
fn floats_round_trip_at_full_precision() {
    let x = 0.1_f64 + 0.2; // 0.30000000000000004
    let t = format!(
        "schema_version = 1\n[weibull]\nsamples = [{x:?}, 0.5, 0.75]\nquantity = \"Q_BD\"\n"
    );
    let report = run_text(&t).unwrap();
    let csv = report.samples_csv();
    let cell = csv.lines().nth(1).unwrap().split(',').nth(1).unwrap();
    assert_eq!(cell.parse::<f64>().unwrap().to_bits(), x.to_bits());
}

#[test]
fn error_type_is_displayed_without_a_prefix() {
    // `main` adds `error: `; the message itself must not.
    let e = CliError::Invalid("x".into());
    assert_eq!(e.to_string(), "x");
}

// ---- #216: [rate_law], [stress], [integrator] and [stack] ----

/// The CSV column `name` as text cells.
fn column(csv: &str, name: &str) -> Vec<String> {
    let mut lines = csv.lines();
    let header: Vec<&str> = lines.next().unwrap().split(',').collect();
    let col = header
        .iter()
        .position(|h| *h == name)
        .unwrap_or_else(|| panic!("no column {name} in {header:?}"));
    lines
        .map(|l| l.split(',').nth(col).unwrap().to_owned())
        .collect()
}

fn bits(cells: &[String]) -> Vec<u64> {
    cells
        .iter()
        .map(|c| c.parse::<f64>().unwrap().to_bits())
        .collect()
}

fn param<'a>(json: &'a serde_json::Value, name: &str) -> &'a serde_json::Value {
    json["parameters"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["name"] == name)
        .unwrap_or_else(|| panic!("no parameter {name}"))
}

fn summary(text: &str) -> serde_json::Value {
    serde_json::from_str(&run_text(text).unwrap().summary_json()).unwrap()
}

#[test]
fn new_examples_run_and_write_parseable_output() {
    let report = run_text(&example("integrator.toml")).unwrap();
    let (json, csv) = report_on_disk("integrator.toml", &report);
    assert_eq!(json["integrator"]["broken_down"], 64);
    let csv = csv.expect("integrator.toml: samples.csv");
    assert!(
        csv.starts_with("sample,defects,N_BD,t_BD,Q_BD,censored\n"),
        "{csv}"
    );
    assert_eq!(csv.lines().count(), 65);

    let report = run_text(&example("stack.toml")).unwrap();
    let (json, csv) = report_on_disk("stack.toml", &report);
    assert_eq!(json["stack"]["field"].as_array().unwrap().len(), 2);
    // No per-sample rows: no samples.csv.
    assert!(csv.is_none());

    for (name, header, key) in [
        (
            "pulsed.toml",
            "sample,defects,N_BD,t_BD,censored\n",
            "integrator",
        ),
        (
            "stack_mc.toml",
            "sample,layer,t_BD,censored,defects_0,defects_1\n",
            "stack_mc",
        ),
    ] {
        let report = run_text(&example(name)).unwrap_or_else(|e| panic!("{name}: {e}"));
        let (json, csv) = report_on_disk(name, &report);
        assert_eq!(json["schema_version"], 1);
        assert_eq!(json[key]["samples"], 64, "{name}");
        let csv = csv.unwrap_or_else(|| panic!("{name}: no samples.csv"));
        assert!(csv.starts_with(header), "{name}: {csv}");
        assert_eq!(csv.lines().count(), 65, "{name}");
    }
}

/// The library problem of `examples/integrator.toml`, run directly.
fn integrator_example_on_the_library() -> Vec<integrator::SampleResult> {
    let lattice = Lattice::from_parameters(
        Parameter::assumed(1.0e-9, "m"),
        Parameter::assumed(6.4e-17, "m^2"),
        Parameter::assumed(3.0e-9, "m"),
    )
    .unwrap();
    let law = PowerLaw::new(3.0e-9).unwrap();
    let stress = ConstantVoltage::new(4.5, 3.0e-9, 398.15).with_current_density(1.0e2);
    let problem = Problem::new(lattice, NeighbourRule::Face, &law, &stress).unwrap();
    integrator::run(&problem, 1, 0, 64).unwrap()
}

#[test]
fn integrator_cli_matches_library_bit_for_bit() {
    let csv = run_text(&example("integrator.toml")).unwrap().samples_csv();
    let lib = integrator_example_on_the_library();
    assert!(lib.iter().all(|r| r.t_bd.is_some()));
    let t_bd: Vec<u64> = lib.iter().map(|r| r.t_bd.unwrap().to_bits()).collect();
    let q_bd: Vec<u64> = lib.iter().map(|r| r.q_bd.unwrap().to_bits()).collect();
    // N_BD = defects / volume, as frenkel::percolation reports it.
    let lattice_volume = Lattice::from_parameters(
        Parameter::assumed(1.0e-9, "m"),
        Parameter::assumed(6.4e-17, "m^2"),
        Parameter::assumed(3.0e-9, "m"),
    )
    .unwrap()
    .volume();
    let n_bd: Vec<u64> = lib
        .iter()
        .map(|r| (f64::from(r.defects) / lattice_volume).to_bits())
        .collect();
    let defects: Vec<String> = lib.iter().map(|r| r.defects.to_string()).collect();
    assert_eq!(bits(&column(&csv, "t_BD")), t_bd);
    assert_eq!(bits(&column(&csv, "Q_BD")), q_bd);
    assert_eq!(bits(&column(&csv, "N_BD")), n_bd);
    assert_eq!(column(&csv, "defects"), defects);
    assert!(column(&csv, "censored").iter().all(|c| c == "false"));
}

#[test]
fn integrator_cli_is_identical_on_1_2_and_8_threads() {
    let (json, csv) = assert_output_identical_across_threads(&example("integrator.toml"));
    // And the per-thread output is the library's.
    let lib = integrator_example_on_the_library();
    let t_bd: Vec<u64> = lib.iter().map(|r| r.t_bd.unwrap().to_bits()).collect();
    assert_eq!(bits(&column(&csv, "t_BD")), t_bd);
    assert!(json.contains("\"integrator\""));
}

#[test]
fn stack_cli_matches_solve_stack() {
    let check = |text: &str, layers: &[Layer], v: f64, sheet: &[f64]| {
        let report = run_text(text).unwrap();
        let got = report.summary.stack.as_ref().unwrap();
        let want = fields::solve_stack(layers, v, sheet).unwrap();
        let b = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        assert_eq!(b(&got.field), b(&want.field));
        assert_eq!(b(&got.voltage_drop), b(&want.voltage_drop));
        assert_eq!(
            got.capacitance_per_area.unwrap().to_bits(),
            want.capacitance_per_area.to_bits()
        );
        assert!(got.capacitance_per_length.is_none());
        assert!(got.geometry.is_none());
        let iface = |f: &[(f64, f64)]| {
            f.iter()
                .flat_map(|p| [p.0.to_bits(), p.1.to_bits()])
                .collect::<Vec<_>>()
        };
        assert_eq!(
            iface(
                &got.interface_field
                    .iter()
                    .map(|f| (f.below, f.above))
                    .collect::<Vec<_>>()
            ),
            iface(
                &want
                    .interface_field
                    .iter()
                    .map(|f| (f.below, f.above))
                    .collect::<Vec<_>>()
            )
        );
        // Through the JSON text too, read as a consumer would: shortest
        // round-trip keeps every bit, and serde_json's `float_roundtrip`
        // parser (enabled for the tests) rounds correctly.
        let json: serde_json::Value = serde_json::from_str(&report.summary_json()).unwrap();
        let stack = &json["stack"];
        let floats = |v: &serde_json::Value| {
            v.as_array()
                .unwrap()
                .iter()
                .map(|x| x.as_f64().unwrap().to_bits())
                .collect::<Vec<_>>()
        };
        assert_eq!(floats(&stack["field"]), b(&want.field));
        assert_eq!(floats(&stack["voltage_drop"]), b(&want.voltage_drop));
        assert_eq!(
            stack["capacitance_per_area"].as_f64().unwrap().to_bits(),
            want.capacitance_per_area.to_bits()
        );
        let iface_json: Vec<u64> = stack["interface_field"]
            .as_array()
            .unwrap()
            .iter()
            .flat_map(|f| {
                [
                    f["below"].as_f64().unwrap().to_bits(),
                    f["above"].as_f64().unwrap().to_bits(),
                ]
            })
            .collect();
        assert_eq!(
            iface_json,
            iface(
                &want
                    .interface_field
                    .iter()
                    .map(|f| (f.below, f.above))
                    .collect::<Vec<_>>()
            )
        );
    };
    let layers = [Layer::new(1.0e-9, 3.9), Layer::new(2.0e-9, 22.0)];
    check(&example("stack.toml"), &layers, 1.5, &[]);
    let charged =
        example("stack.toml").replace("# sheet_charge = [0.0]", "sheet_charge = [-1.0e-2]");
    check(&charged, &layers, 1.5, &[-1.0e-2]);
}

#[test]
fn integrator_provenance_marks_user_values_and_keeps_library_sources() {
    let json = summary(&example("integrator.toml"));
    assert_eq!(param(&json, "stress.voltage")["source"], "user");
    assert_eq!(param(&json, "stress.temperature")["unit"], "K");
    // Library defaults keep their own source.
    assert_eq!(param(&json, "rate_law.lambda_ref")["source"], "assumed");
    assert_eq!(param(&json, "rate_law.E_a_ref")["source"], "assumed");
    assert_eq!(param(&json, "rate_law.n_ref")["source"], "citation");
    assert_eq!(
        param(&json, "rate_law.n_ref")["reference"],
        "doi:10.1147/rd.462.0287"
    );
    assert_eq!(param(&json, "rate_law.n")["source"], "formula");
    // lambda_ref is assumed: uncalibrated.
    assert_eq!(json["integrator"]["time_calibrated"], false);

    // A user E_a_ref with an uncertainty replaces the default.
    let t = example("integrator.toml").replace(
        "# E_a_ref = 1.602176634e-19",
        "E_a_ref = { value = 1.2e-19, uncertainty = 1.0e-20 }",
    );
    let json = summary(&t);
    let e_a = param(&json, "rate_law.E_a_ref");
    assert_eq!(e_a["source"], "user");
    assert_eq!(e_a["uncertainty"], 1.0e-20);
    assert_eq!(e_a["unit"], "J");
    let n = json["parameters"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|p| p["name"] == "rate_law.E_a_ref")
        .count();
    assert_eq!(n, 1, "reported once");
}

/// `examples/integrator.toml` with its `[rate_law]` and `[stress]` replaced.
fn with_law_and_stress(law: &str, stress: &str) -> String {
    format!(
        "schema_version = 1\n[lattice]\narea = 6.4e-17\nthickness = 3.0e-9\n\
         [rate_law]\n{law}\n[stress]\n{stress}\n[integrator]\nseed = 2\nsamples = 8\n"
    )
}

#[test]
fn every_law_and_mode_runs() {
    let cv = "mode = \"constant_voltage\"\nvoltage = 3.0\ntemperature = 300.0";
    let tce = "law = \"thermochemical_e\"\nlambda_ref = 1.0\nE_ref = 1.0e9\nT_ref = 300.0\n\
               dH0 = 3.2e-19\np0 = 2.1e-28\nL = 1.0";
    let json = summary(&with_law_and_stress(tce, cv));
    assert_eq!(json["integrator"]["path"], "time_change");
    assert_eq!(param(&json, "rate_law.dH0")["source"], "user");
    assert_eq!(param(&json, "rate_law.p0")["unit"], "C m");
    // A user lambda_ref is `assumed` inside the library: uncalibrated.
    assert_eq!(json["integrator"]["time_calibrated"], false);

    let ooe = "law = \"one_over_e\"\nlambda_ref = 1.0\nE_ref = 1.0e9\nG = 3.5e9";
    let ramp = "mode = \"voltage_ramp\"\nv0 = 2.0\nramp_rate = 1.0e3\ntemperature = 300.0";
    let json = summary(&with_law_and_stress(ooe, ramp));
    assert_eq!(json["integrator"]["stress"], "voltage_ramp");
    assert_eq!(param(&json, "rate_law.G")["source"], "user");

    // Hydrogen release reads the current density and runs on the
    // next-reaction path; its exponent keeps its citation.
    let hr = "law = \"hydrogen_release\"";
    let cvj = format!("{cv}\ncurrent_density = 1.0e4");
    let text = with_law_and_stress(hr, &cvj);
    let json = summary(&text);
    assert_eq!(json["integrator"]["path"], "next_reaction");
    assert_eq!(param(&json, "rate_law.m")["source"], "citation");
    assert!(run_text(&text).unwrap().samples_csv().contains(",Q_BD,"));
    // ... and without a current density the library refuses it.
    assert!(err(&with_law_and_stress(hr, cv)).contains("[integrator]"));

    // A schedule: a hold, then an open-ended ramp.
    let sched = "mode = \"schedule\"\ntemperature = 300.0\nsegments = [\n\
                 { duration = 1.0e-3, start = 3.0 },\n{ start = 3.0, rate = 1.0e3 },\n]";
    let json = summary(&with_law_and_stress("law = \"power_law\"", sched));
    assert_eq!(json["integrator"]["stress"], "schedule");
    assert_eq!(param(&json, "stress.segments[1].rate")["unit"], "V/s");
}

#[test]
fn a_sample_stopped_before_breakdown_is_censored_at_the_stress_end() {
    // A schedule that ends long before any sample can break down.
    let sched = "mode = \"schedule\"\ntemperature = 300.0\n\
                 segments = [{ duration = 1.0e-30, start = 3.0, end = 3.0 }]";
    let text = with_law_and_stress("law = \"power_law\"", sched);
    let report = run_text(&text).unwrap();
    let csv = report.samples_csv();
    assert!(column(&csv, "censored").iter().all(|c| c == "true"));
    assert!(column(&csv, "t_BD")
        .iter()
        .all(|c| c.parse::<f64>().unwrap() == 1.0e-30));
    assert_eq!(report.summary.integrator.as_ref().unwrap().broken_down, 0);
    // With a current density, Q_BD is an empty cell: no breakdown, no charge.
    let text = with_law_and_stress(
        "law = \"power_law\"",
        &format!("{sched}\ncurrent_density = 1.0"),
    );
    let csv = run_text(&text).unwrap().samples_csv();
    assert!(column(&csv, "Q_BD").iter().all(String::is_empty));
}

/// Every `null` in `summary.json` is an absent `uncertainty`: no float in it
/// was non-finite (serde_json writes a non-finite `f64` as `null`).
fn assert_summary_has_no_non_finite_number(json: &serde_json::Value, path: &str) {
    match json {
        serde_json::Value::Null => assert!(
            path.ends_with(".uncertainty"),
            "null at {path}: a non-finite number in summary.json"
        ),
        serde_json::Value::Number(n) => {
            assert!(n.as_f64().is_some_and(f64::is_finite), "{path}: {n}");
        }
        serde_json::Value::Array(a) => {
            for (i, v) in a.iter().enumerate() {
                assert_summary_has_no_non_finite_number(v, &format!("{path}[{i}]"));
            }
        }
        serde_json::Value::Object(o) => {
            for (k, v) in o {
                assert_summary_has_no_non_finite_number(v, &format!("{path}.{k}"));
            }
        }
        serde_json::Value::Bool(_) | serde_json::Value::String(_) => {}
    }
}

#[test]
fn a_sample_that_never_breaks_down_is_censored_at_infinity() {
    // Under an open-ended stress whose rate stays zero the sample never
    // breaks down: `t_BD = inf`, `censored = true` (docs/design/m6-cli.md).
    // Stress for 1 ps, then rest at 0 V for good: the power law's rate is 0
    // at E = 0.
    let rest = "mode = \"schedule\"\ntemperature = 300.0\ncurrent_density = 1.0\n\
                segments = [{ duration = 1.0e-12, start = 4.0 }, { start = 0.0 }]";
    // A constant 0 V.
    let zero = "mode = \"constant_voltage\"\nvoltage = 0.0\ntemperature = 300.0";
    for stress in [rest, zero] {
        let report = run_text(&with_law_and_stress("law = \"power_law\"", stress)).unwrap();
        let csv = report.samples_csv();
        let t_bd = column(&csv, "t_BD");
        assert!(t_bd.iter().all(|c| c == "inf"), "{stress}\n{csv}");
        assert!(t_bd
            .iter()
            .all(|c| c.parse::<f64>().unwrap() == f64::INFINITY));
        assert!(column(&csv, "censored").iter().all(|c| c == "true"));
        // In the JSON it is only the count: valid JSON, every number finite.
        let json: serde_json::Value = serde_json::from_str(&report.summary_json()).unwrap();
        assert_eq!(json["integrator"]["broken_down"], 0);
        assert_eq!(json["integrator"]["samples"], 8);
        assert_summary_has_no_non_finite_number(&json, "summary");
    }
    // The rest schedule sets a current density: no breakdown, no charge.
    let csv = run_text(&with_law_and_stress("law = \"power_law\"", rest))
        .unwrap()
        .samples_csv();
    assert!(column(&csv, "Q_BD").iter().all(String::is_empty));
}

#[test]
fn integrator_and_stack_errors_name_the_key_path() {
    let cv = "mode = \"constant_voltage\"\nvoltage = 3.0\ntemperature = 300.0";
    // Unsupported law and mode.
    let e = err(&with_law_and_stress("law = \"e_model\"", cv));
    assert!(
        e.contains("rate_law.law") && e.contains("e_model") && e.contains("power_law"),
        "{e}"
    );
    let e = err(&with_law_and_stress(
        "law = \"power_law\"",
        "mode = \"dc\"\ntemperature = 300.0",
    ));
    assert!(
        e.contains("stress.mode") && e.contains("constant_voltage"),
        "{e}"
    );
    // Missing selector.
    assert!(err(&with_law_and_stress("", cv)).contains("`rate_law.law` is required"));
    // Missing key the law or mode needs.
    let e = err(&with_law_and_stress(
        "law = \"one_over_e\"\nlambda_ref = 1.0\nE_ref = 1.0e9",
        cv,
    ));
    assert!(e.contains("`rate_law.G` is required"), "{e}");
    let e = err(&with_law_and_stress(
        "law = \"power_law\"",
        "mode = \"voltage_ramp\"\nv0 = 2.0\ntemperature = 300.0",
    ));
    assert!(e.contains("`stress.ramp_rate` is required"), "{e}");
    let e = err(&with_law_and_stress(
        "law = \"power_law\"",
        "mode = \"constant_voltage\"\nvoltage = 3.0",
    ));
    assert!(e.contains("`stress.temperature` is required"), "{e}");
    // A key of another law or mode.
    let e = err(&with_law_and_stress("law = \"power_law\"\nG = 1.0", cv));
    assert!(e.contains("`rate_law.G` does not apply"), "{e}");
    let e = err(&with_law_and_stress(
        "law = \"power_law\"",
        &format!("{cv}\nramp_rate = 1.0"),
    ));
    assert!(e.contains("`stress.ramp_rate` does not apply"), "{e}");
    // Unknown key: deny_unknown_fields.
    let e = err(&with_law_and_stress(
        "law = \"power_law\"\nlamda_ref = 1.0",
        cv,
    ));
    assert!(e.contains("lamda_ref"), "{e}");
    // Missing serde-required key: the parser names the table and the field.
    let e = err(&with_law_and_stress("law = \"power_law\"", cv).replace("seed = 2\n", ""));
    assert!(e.contains("[integrator]") && e.contains("seed"), "{e}");
    // Values the library refuses name the input key.
    let e = err(&with_law_and_stress(
        "law = \"power_law\"",
        "mode = \"constant_voltage\"\nvoltage = -1.0\ntemperature = 300.0",
    ));
    assert!(e.starts_with("stress.voltage"), "{e}");
    let e = err(&with_law_and_stress(
        "law = \"one_over_e\"\nlambda_ref = -1.0\nE_ref = 1.0e9\nG = 1.0e9",
        cv,
    ));
    assert!(e.starts_with("rate_law.lambda_ref"), "{e}");
    let e = err(&with_law_and_stress("law = \"power_law\"", cv).replace("3.0e-9", "6.0e-9"));
    assert!(e.contains("lattice.thickness"), "{e}");
    // Schedule shape.
    let e = err(&with_law_and_stress(
        "law = \"power_law\"",
        "mode = \"schedule\"\ntemperature = 300.0\nsegments = [{ start = 3.0 }, { start = 3.0 }]",
    ));
    assert!(e.contains("stress.segments[0].duration"), "{e}");
    let e = err(&with_law_and_stress(
        "law = \"power_law\"",
        "mode = \"schedule\"\ntemperature = 300.0\nsegments = [{ start = 3.0, end = 4.0 }]",
    ));
    assert!(e.contains("stress.segments"), "{e}");
    // Sections that go together.
    let e = err(&with_law_and_stress("law = \"power_law\"", cv)
        .replace("[integrator]\nseed = 2\nsamples = 8\n", ""));
    assert!(e.contains("[integrator] is missing"), "{e}");
    let e = err(&format!(
        "{}[percolation]\nseed = 1\nsamples = 2\n",
        with_law_and_stress("law = \"power_law\"", cv)
    ));
    assert!(e.contains("cannot be combined"), "{e}");
    let e =
        err(&with_law_and_stress("law = \"power_law\"", cv).replace("samples = 8", "samples = 0"));
    assert!(e.contains("integrator.samples"), "{e}");
    // Pulsed stress.
    let pulsed = "mode = \"pulsed\"\ntemperature = 300.0\nperiod = 1e-3\nduty = 0.5\n\
                  v_on = 3.0\nv_off = 0.0\nhorizon = 1.0";
    run_text(&with_law_and_stress("law = \"power_law\"", pulsed)).unwrap();
    for key in ["period", "duty", "v_on", "v_off", "horizon"] {
        let missing: String = pulsed
            .lines()
            .filter(|l| !l.starts_with(key))
            .collect::<Vec<_>>()
            .join("\n");
        let e = err(&with_law_and_stress("law = \"power_law\"", &missing));
        assert!(
            e.contains(&format!("`stress.{key}` is required")),
            "{key}: {e}"
        );
    }
    let e = err(&with_law_and_stress(
        "law = \"power_law\"",
        &format!("{cv}\nperiod = 1e-3"),
    ));
    assert!(e.contains("`stress.period` does not apply"), "{e}");
    let e = err(&with_law_and_stress(
        "law = \"power_law\"",
        &format!("{pulsed}\ncurrent_density = 1.0"),
    ));
    assert!(e.contains("`stress.current_density` does not apply"), "{e}");
    let e = err(&with_law_and_stress(
        "law = \"power_law\"",
        &pulsed.replace("duty = 0.5", "duty = 0.0"),
    ));
    assert!(e.starts_with("stress.duty"), "{e}");
    let e = err(&with_law_and_stress(
        "law = \"power_law\"",
        &pulsed.replace("horizon = 1.0", "horizon = 1.0e3"),
    ));
    assert!(
        e.starts_with("stress.horizon") && e.contains("MAX_PULSE_EDGES"),
        "{e}"
    );
    let e = err(&with_law_and_stress(
        "law = \"power_law\"",
        &pulsed.replace("v_on = 3.0", "v_on = -3.0"),
    ));
    assert!(e.starts_with("stress.v_on"), "{e}");
    // Stack.
    let e = err("schema_version = 1\n[stack]\nvoltage = 1.0\nlayers = [{ thickness = 1e-9 }]\n");
    assert!(e.contains("eps_r"), "{e}");
    let e = err("schema_version = 1\n[stack]\nvoltage = 1.0\nlayers = []\n");
    assert!(e.contains("[stack]"), "{e}");
    let e = err(
        "schema_version = 1\n[stack]\nvoltage = 1.0\nlayers = [{ thickness = nan, eps_r = 3.9 }]\n",
    );
    assert!(e.contains("stack.layers[0].thickness"), "{e}");
}

/// The two inputs #211 shipped, verbatim. Schema additions are new optional
/// sections only, so these keep parsing under `schema_version = 1` and give
/// the same output as before.
const PERCOLATION_211: &str = "\
schema_version = 1

[lattice]
area = 6.4e-17        # m^2   (sqrt(A)/a0 = 8 cells)
thickness = 4.0e-9    # m     (t_ox/a0 = 4 layers)
neighbour_rule = \"face\"

[percolation]
seed = 1
samples = 64

[weibull]             # no `samples`: fits the percolation N_BD
";

const WEIBULL_211: &str = "\
schema_version = 1

[weibull]
quantity = \"t_BD\"     # t_BD (s), Q_BD (C/m^2) or N_BD (m^-3)
samples  = [12.0, 15.5, 18.2, 21.0, 24.4, 30.1, 36.8, 50.0]
censored = [false, false, false, false, false, false, false, true]
";

#[test]
fn inputs_from_211_still_parse_and_add_no_new_output() {
    for text in [PERCOLATION_211, WEIBULL_211] {
        let report = run_text(text).unwrap();
        let json: serde_json::Value = serde_json::from_str(&report.summary_json()).unwrap();
        assert_eq!(json["schema_version"], 1);
        assert!(json.get("integrator").is_none() && json.get("stack").is_none());
    }
    let csv = run_text(PERCOLATION_211).unwrap().samples_csv();
    assert!(csv.starts_with("sample,defects,N_BD\n"));
    assert_eq!(
        run_text(PERCOLATION_211).unwrap(),
        run_text(&example("percolation.toml")).unwrap()
    );
}

/// The library run of `examples/pulsed.toml`.
fn pulsed_example_on_the_library() -> (Vec<integrator::SampleResult>, f64) {
    let lattice = Lattice::from_parameters(
        Parameter::assumed(1.0e-9, "m"),
        Parameter::assumed(6.4e-17, "m^2"),
        Parameter::assumed(3.0e-9, "m"),
    )
    .unwrap();
    let law = PowerLaw::new(3.0e-9).unwrap();
    let stress = PulsedStress::new(1.0e-3, 0.5, 4.5, 0.0, 3.0e-9, 398.15, 10.0).unwrap();
    let problem = Problem::new(lattice, NeighbourRule::Face, &law, &stress).unwrap();
    (
        integrator::run(&problem, 1, 0, 64).unwrap(),
        lattice.volume(),
    )
}

#[test]
fn pulsed_cli_matches_library_bit_for_bit() {
    let csv = run_text(&example("pulsed.toml")).unwrap().samples_csv();
    let (lib, volume) = pulsed_example_on_the_library();
    assert!(lib.iter().all(|r| r.t_bd.is_some()));
    let t_bd: Vec<u64> = lib.iter().map(|r| r.t_bd.unwrap().to_bits()).collect();
    let n_bd: Vec<u64> = lib
        .iter()
        .map(|r| (f64::from(r.defects) / volume).to_bits())
        .collect();
    assert_eq!(bits(&column(&csv, "t_BD")), t_bd);
    assert_eq!(bits(&column(&csv, "N_BD")), n_bd);
    assert!(
        csv.starts_with("sample,defects,N_BD,t_BD,censored\n"),
        "no Q_BD"
    );
    let json = summary(&example("pulsed.toml"));
    assert_eq!(json["integrator"]["stress"], "pulsed");
    for (key, value) in [
        ("stress.period", 1.0e-3),
        ("stress.duty", 0.5),
        ("stress.v_on", 4.5),
        ("stress.v_off", 0.0),
        ("stress.horizon", 10.0),
    ] {
        let p = param(&json, key);
        assert_eq!(p["source"], "user", "{key}");
        assert_eq!(p["value"].as_f64().unwrap().to_bits(), f64::to_bits(value));
    }
}

#[test]
fn pulsed_edge_cases() {
    let with = |stress: &str| with_law_and_stress("law = \"power_law\"", stress);
    // duty = 1: no edges, the constant voltage v_on.
    let pulsed = with(
        "mode = \"pulsed\"\ntemperature = 300.0\nperiod = 1e-3\nduty = 1.0\n\
         v_on = 4.5\nv_off = 0.0\nhorizon = 1.0e6",
    );
    let constant = with("mode = \"constant_voltage\"\ntemperature = 300.0\nvoltage = 4.5");
    let (p, c) = (run_text(&pulsed).unwrap(), run_text(&constant).unwrap());
    assert_eq!(
        column(&p.samples_csv(), "t_BD"),
        column(&c.samples_csv(), "t_BD")
    );
    // A pulse train that stops before any breakdown: censored at the horizon.
    let short = with(
        "mode = \"pulsed\"\ntemperature = 300.0\nperiod = 1e-9\nduty = 0.5\n\
         v_on = 1.0\nv_off = 0.0\nhorizon = 1.0e-6",
    );
    let csv = run_text(&short).unwrap().samples_csv();
    assert!(column(&csv, "censored").iter().all(|c| c == "true"));
    assert!(column(&csv, "t_BD").iter().all(|t| t == "1e-6"), "{csv}");
}

#[test]
fn pulsed_cli_is_identical_on_1_2_and_8_threads() {
    let (json, csv) = assert_output_identical_across_threads(&example("pulsed.toml"));
    let (lib, _) = pulsed_example_on_the_library();
    let t_bd: Vec<u64> = lib.iter().map(|r| r.t_bd.unwrap().to_bits()).collect();
    assert_eq!(bits(&column(&csv, "t_BD")), t_bd);
    assert!(json.contains("\"pulsed\""));
}

/// The library run of `examples/stack_mc.toml`, censored at `end_time`.
fn stack_mc_example_on_the_library(end_time: f64) -> Vec<stack::StackSample> {
    let layer = |t: f64, eps_r: f64| StackLayer {
        lattice: Lattice::from_parameters(
            Parameter::assumed(1.0e-9, "m"),
            Parameter::assumed(6.4e-17, "m^2"),
            Parameter::assumed(t, "m"),
        )
        .unwrap(),
        eps_r,
    };
    let layers = [layer(2.0e-9, 5.0), layer(3.0e-9, 3.9)];
    let law = OneOverE::try_new(1.0e-3, 5.0e8, 3.0e9).unwrap();
    let s = Stack::new(
        &layers,
        NeighbourRule::Face,
        &[&law, &law],
        2.0,
        398.15,
        end_time,
    )
    .unwrap();
    stack::run(&s, 1, 0, 64).unwrap()
}

#[test]
fn stack_mc_cli_matches_library_bit_for_bit() {
    let csv = run_text(&example("stack_mc.toml")).unwrap().samples_csv();
    let lib = stack_mc_example_on_the_library(1.0e6);
    let t_bd: Vec<u64> = lib.iter().map(|r| r.t_bd.unwrap().to_bits()).collect();
    let layer: Vec<String> = lib.iter().map(|r| r.layer.unwrap().to_string()).collect();
    assert_eq!(bits(&column(&csv, "t_BD")), t_bd);
    assert_eq!(column(&csv, "layer"), layer);
    assert!(column(&csv, "censored").iter().all(|c| c == "false"));
    for i in 0..2 {
        let defects: Vec<String> = lib
            .iter()
            .map(|r| r.layer_results[i].defects.to_string())
            .collect();
        assert_eq!(column(&csv, &format!("defects_{i}")), defects);
    }
    // Both layers are exercised, so the column is not trivially constant.
    assert!(layer.iter().any(|l| l == "0") && layer.iter().any(|l| l == "1"));
    let json = summary(&example("stack_mc.toml"));
    let counts = json["stack_mc"]["failing_layer_counts"].as_array().unwrap();
    for (i, c) in counts.iter().enumerate() {
        let want = lib.iter().filter(|r| r.layer == Some(i)).count();
        assert_eq!(c.as_u64().unwrap() as usize, want);
    }
    assert_eq!(json["stack_mc"]["broken_down"], 64);
    assert_eq!(json["stack_mc"]["layer_field"].as_array().unwrap().len(), 2);
    let p = param(&json, "stack_mc.layers[1].thickness");
    assert_eq!(p["source"], "user");
    assert_eq!(param(&json, "stack_mc.layers[0].a0")["source"], "assumed");
    assert_summary_has_no_non_finite_number(&json, "summary");
}

#[test]
fn stack_mc_cli_is_identical_on_1_2_and_8_threads() {
    let (json, csv) = assert_output_identical_across_threads(&example("stack_mc.toml"));
    let lib = stack_mc_example_on_the_library(1.0e6);
    let t_bd: Vec<u64> = lib.iter().map(|r| r.t_bd.unwrap().to_bits()).collect();
    assert_eq!(bits(&column(&csv, "t_BD")), t_bd);
    assert!(json.contains("\"stack_mc\""));
}

/// `examples/stack_mc.toml` with `[stack_mc]` keys replaced.
fn stack_mc_text(head: &str, layers: &str) -> String {
    format!(
        "schema_version = 1\n[rate_law]\nlaw = \"one_over_e\"\nlambda_ref = 1.0e-3\n\
         E_ref = 5.0e8\nG = 3.0e9\n[stack_mc]\n{head}\nseed = 1\nsamples = 4\n\
         layers = [{layers}]\n"
    )
}

const TWO_LAYERS: &str = "{ area = 6.4e-17, thickness = 2.0e-9, eps_r = 5.0 }, \
                          { area = 6.4e-17, thickness = 3.0e-9, eps_r = 3.9 }";

#[test]
fn stack_mc_censored_samples_have_no_layer() {
    // Censored at a finite end time: t_BD is that time, `layer` is empty.
    let text = stack_mc_text(
        "voltage = 0.5\ntemperature = 300.0\nend_time = 1.0e-3",
        TWO_LAYERS,
    );
    let report = run_text(&text).unwrap();
    let csv = report.samples_csv();
    assert!(
        column(&csv, "censored").iter().all(|c| c == "true"),
        "{csv}"
    );
    assert!(column(&csv, "layer").iter().all(String::is_empty), "{csv}");
    assert!(column(&csv, "t_BD").iter().all(|t| t == "1e-3"), "{csv}");
    let json: serde_json::Value = serde_json::from_str(&report.summary_json()).unwrap();
    assert_eq!(json["stack_mc"]["broken_down"], 0);
    assert_summary_has_no_non_finite_number(&json, "summary");
    // No end time and no rate: `inf`, as for the integrator (#216).
    let text = stack_mc_text("voltage = 0.0\ntemperature = 300.0", TWO_LAYERS);
    let csv = run_text(&text).unwrap().samples_csv();
    assert!(column(&csv, "t_BD").iter().all(|t| t == "inf"), "{csv}");
    assert!(
        column(&csv, "censored").iter().all(|c| c == "true"),
        "{csv}"
    );
    assert!(column(&csv, "layer").iter().all(String::is_empty), "{csv}");
}

#[test]
fn stack_mc_breakdown_total_is_the_uncensored_samples_and_the_layer_count_sum() {
    let text = example("stack_mc.toml").replace("end_time = 1.0e6", "end_time = 5.2e2");
    assert_ne!(text, example("stack_mc.toml"));
    let report = run_text(&text).unwrap();
    let csv = report.samples_csv();
    let lib = stack_mc_example_on_the_library(5.2e2);
    let censored = column(&csv, "censored");
    assert_eq!(
        censored,
        lib.iter()
            .map(|r| r.t_bd.is_none().to_string())
            .collect::<Vec<_>>()
    );
    let layer = column(&csv, "layer");
    assert_eq!(
        layer,
        lib.iter()
            .map(|r| r.layer.map_or_else(String::new, |l| l.to_string()))
            .collect::<Vec<_>>()
    );
    assert_eq!(
        bits(&column(&csv, "t_BD")),
        lib.iter()
            .map(|r| r.t_bd.unwrap_or(5.2e2).to_bits())
            .collect::<Vec<_>>()
    );
    let uncensored = censored.iter().filter(|c| *c == "false").count();
    assert!(uncensored > 0 && uncensored < lib.len(), "{censored:?}");
    assert!(
        [0, 1]
            .iter()
            .all(|i| lib.iter().any(|r| r.layer == Some(*i))),
        "{layer:?}"
    );
    assert_eq!(uncensored, lib.iter().filter(|r| r.t_bd.is_some()).count());

    let json: serde_json::Value = serde_json::from_str(&report.summary_json()).unwrap();
    let s = &json["stack_mc"];
    let counts: Vec<usize> = s["failing_layer_counts"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| c.as_u64().unwrap() as usize)
        .collect();
    let total = s["broken_down"].as_u64().unwrap() as usize;
    assert_eq!(total, uncensored);
    assert_eq!(counts.iter().sum::<usize>(), total, "{counts:?}");
    for (i, c) in counts.iter().enumerate() {
        assert_eq!(*c, layer.iter().filter(|l| **l == i.to_string()).count());
    }
    let of_broken_down: Vec<f64> = s["failing_layer_fractions_of_broken_down"]
        .as_array()
        .unwrap()
        .iter()
        .map(|f| f.as_f64().unwrap())
        .collect();
    for (f, c) in of_broken_down.iter().zip(&counts) {
        assert_eq!(*f, *c as f64 / total as f64);
    }
    assert_summary_has_no_non_finite_number(&json, "summary");
    assert_output_identical_across_threads(&text);
}

/// Two layers where layer 1 has its own rate law, 1000 times slower than
/// the top-level one that layer 0 inherits.
const OWN_LAW_LAYERS: &str = "{ area = 6.4e-17, thickness = 2.0e-9, eps_r = 5.0 }, \
     { area = 6.4e-17, thickness = 3.0e-9, eps_r = 3.9, rate_law = { law = \"one_over_e\", \
     lambda_ref = 1.0e-6, E_ref = 5.0e8, G = 3.0e9 } }";

#[test]
fn stack_mc_layer_with_its_own_law_matches_the_library_per_layer_laws() {
    let head = "voltage = 2.0\ntemperature = 398.15";
    let text = stack_mc_text(head, OWN_LAW_LAYERS);
    let csv = run_text(&text).unwrap().samples_csv();
    let layer = |t: f64, eps_r: f64| StackLayer {
        lattice: Lattice::from_parameters(
            Parameter::assumed(1.0e-9, "m"),
            Parameter::assumed(6.4e-17, "m^2"),
            Parameter::assumed(t, "m"),
        )
        .unwrap(),
        eps_r,
    };
    let layers = [layer(2.0e-9, 5.0), layer(3.0e-9, 3.9)];
    let top = OneOverE::try_new(1.0e-3, 5.0e8, 3.0e9).unwrap();
    let own = OneOverE::try_new(1.0e-6, 5.0e8, 3.0e9).unwrap();
    let s = Stack::new(
        &layers,
        NeighbourRule::Face,
        &[&top, &own],
        2.0,
        398.15,
        f64::INFINITY,
    )
    .unwrap();
    let lib = stack::run(&s, 1, 0, 4).unwrap();
    let t_bd: Vec<u64> = lib.iter().map(|r| r.t_bd.unwrap().to_bits()).collect();
    assert_eq!(bits(&column(&csv, "t_BD")), t_bd);
    // The slow layer 1 essentially never fails first.
    assert!(column(&csv, "layer").iter().all(|l| l == "0"));

    let json = summary(&text);
    assert_eq!(
        json["stack_mc"]["failing_layer_counts"],
        serde_json::json!([4, 0])
    );
    assert_eq!(
        json["stack_mc"]["failing_layer_fractions"],
        serde_json::json!([1.0, 0.0])
    );
    assert_eq!(
        json["stack_mc"]["failing_layer_fractions_of_broken_down"],
        serde_json::json!([1.0, 0.0])
    );
    assert_eq!(
        json["stack_mc"]["layer_laws"],
        serde_json::json!(["one_over_e", "one_over_e"])
    );
    let p = param(&json, "stack_mc.layers[1].rate_law.lambda_ref");
    assert_eq!(p["source"], "user");
    // The top-level law is still reported, for the layer that inherits it.
    assert_eq!(param(&json, "rate_law.lambda_ref")["source"], "user");
    assert_summary_has_no_non_finite_number(&json, "summary");

    // Identical across threads, with a per-layer law.
    assert_output_identical_across_threads(&text);
}

#[test]
fn stack_mc_fractions_of_a_run_with_no_breakdown_are_zero() {
    let text = stack_mc_text(
        "voltage = 0.5\ntemperature = 300.0\nend_time = 1.0e-3",
        TWO_LAYERS,
    );
    let json = summary(&text);
    assert_eq!(
        json["stack_mc"]["failing_layer_fractions"],
        serde_json::json!([0.0, 0.0])
    );
    assert_eq!(
        json["stack_mc"]["failing_layer_fractions_of_broken_down"],
        serde_json::json!([0.0, 0.0])
    );
}

#[test]
fn stack_mc_refuses_a_negative_voltage_naming_the_key() {
    let e = err(&stack_mc_text(
        "voltage = -2.0\ntemperature = 300.0",
        TWO_LAYERS,
    ));
    assert!(
        e.contains("stack_mc.voltage") && e.contains("negative"),
        "{e}"
    );
    // The magnitude of the same voltage still runs.
    run_text(&stack_mc_text(
        "voltage = 2.0\ntemperature = 300.0",
        TWO_LAYERS,
    ))
    .unwrap();
}

#[test]
fn stack_mc_power_law_refusal_names_only_laws_that_run_there() {
    let e = err(
        &stack_mc_text("voltage = 2.0\ntemperature = 300.0", TWO_LAYERS)
            .replace("law = \"one_over_e\"", "law = \"power_law\""),
    );
    assert!(
        e.contains("power_law") && !e.contains("hydrogen_release"),
        "{e}"
    );
}

#[test]
fn stack_mc_power_law_refusal_is_one_message_for_the_default_law_and_an_override() {
    let head = "voltage = 2.0\ntemperature = 300.0";
    let top = err(&format!(
        "schema_version = 1\n[rate_law]\nlaw = \"power_law\"\n[stack_mc]\n{head}\nseed = 1\n\
         samples = 4\nlayers = [{TWO_LAYERS}]\n"
    ));
    let plain = "{ area = 6.4e-17, thickness = 3.0e-9, eps_r = 3.9 }";
    let own = "{ area = 6.4e-17, thickness = 2.0e-9, eps_r = 5.0, \
               rate_law = { law = \"power_law\" } }";
    for (i, layers) in [format!("{own}, {plain}"), format!("{plain}, {own}")]
        .into_iter()
        .enumerate()
    {
        let e = err(&stack_mc_text(head, &layers));
        let key = format!("stack_mc.layers[{i}].rate_law.law");
        assert!(e.contains(&key), "{e}");
        assert_eq!(e.replace(&key, "rate_law.law"), top);
    }
}

#[test]
fn stack_mc_layer_law_errors_name_the_layer_key() {
    let head = "voltage = 2.0\ntemperature = 300.0";
    let layers = |law: &str| {
        format!("{{ area = 6.4e-17, thickness = 2.0e-9, eps_r = 5.0, rate_law = {{ {law} }} }}")
    };
    let e = err(&stack_mc_text(head, &layers("law = \"power_law\"")));
    assert!(
        e.contains("stack_mc.layers[0].rate_law.law") && e.contains("power_law"),
        "{e}"
    );
    let e = err(&stack_mc_text(
        head,
        &layers("law = \"one_over_e\", lambda_ref = 1.0e-3"),
    ));
    assert!(e.contains("stack_mc.layers[0].rate_law.E_ref"), "{e}");
    let e = err(&stack_mc_text(
        head,
        &layers("law = \"hydrogen_release\", G = 1.0e9"),
    ));
    assert!(e.contains("stack_mc.layers[0].rate_law.G"), "{e}");
    let e = err(&stack_mc_text(head, &layers("lambda_ref = 1.0e-3")));
    assert!(e.contains("stack_mc.layers[0].rate_law.law"), "{e}");
}

#[test]
fn a_one_layer_stack_mc_is_the_integrator_run_of_that_layer() {
    let text = stack_mc_text(
        "voltage = 1.5\ntemperature = 300.0",
        "{ area = 6.4e-17, thickness = 3.0e-9, eps_r = 3.9 }",
    );
    let csv = run_text(&text).unwrap().samples_csv();
    let lattice = Lattice::from_parameters(
        Parameter::assumed(1.0e-9, "m"),
        Parameter::assumed(6.4e-17, "m^2"),
        Parameter::assumed(3.0e-9, "m"),
    )
    .unwrap();
    let law = OneOverE::try_new(1.0e-3, 5.0e8, 3.0e9).unwrap();
    let stress = ConstantVoltage::new(1.5, 3.0e-9, 300.0);
    let problem = Problem::new(lattice, NeighbourRule::Face, &law, &stress).unwrap();
    // Layer 0 keeps the run's seed (`stack::layer_seed`).
    let lib = integrator::run(&problem, 1, 0, 4).unwrap();
    let t_bd: Vec<u64> = lib.iter().map(|r| r.t_bd.unwrap().to_bits()).collect();
    assert_eq!(bits(&column(&csv, "t_BD")), t_bd);
    assert!(column(&csv, "layer").iter().all(|l| l == "0"));
}

#[test]
fn stack_mc_errors_name_the_key_path() {
    let head = "voltage = 2.0\ntemperature = 300.0";
    run_text(&stack_mc_text(head, TWO_LAYERS)).unwrap();
    // The power law is one thickness: refused, naming the key.
    let e = err(&stack_mc_text(head, TWO_LAYERS).replace(
        "law = \"one_over_e\"\nlambda_ref = 1.0e-3\nE_ref = 5.0e8\nG = 3.0e9",
        "law = \"power_law\"",
    ));
    assert!(e.contains("rate_law.law") && e.contains("power_law"), "{e}");
    // Needs [rate_law]; excludes the sections with their own table.
    let e = err(&format!(
        "schema_version = 1\n[stack_mc]\n{head}\nseed = 1\nsamples = 4\nlayers = [{TWO_LAYERS}]\n"
    ));
    assert!(e.contains("[stack_mc] needs [rate_law]"), "{e}");
    let e = err(&format!(
        "{}[lattice]\narea = 6.4e-17\nthickness = 3.0e-9\n[percolation]\nseed = 1\nsamples = 2\n",
        stack_mc_text(head, TWO_LAYERS)
    ));
    assert!(
        e.contains("[stack_mc] cannot be combined with [lattice]"),
        "{e}"
    );
    let e = err(&format!(
        "{}[weibull]\nsamples = [1.0, 2.0]\n",
        stack_mc_text(head, TWO_LAYERS)
    ));
    assert!(e.contains("weibull.samples cannot be combined"), "{e}");
    // Values.
    let e = err(&stack_mc_text("voltage = 2.0", TWO_LAYERS));
    assert!(e.contains("temperature"), "{e}");
    let e = err(&stack_mc_text(
        &format!("{head}\nend_time = 0.0"),
        TWO_LAYERS,
    ));
    assert!(e.contains("stack_mc.end_time"), "{e}");
    let e = err(&stack_mc_text(head, ""));
    assert!(e.contains("stack_mc.layers"), "{e}");
    let e = err(&stack_mc_text(
        head,
        "{ area = 6.4e-17, thickness = 2.0e-9 }",
    ));
    assert!(e.contains("eps_r"), "{e}");
    let e = err(&stack_mc_text(
        head,
        "{ area = 6.4e-17, thickness = nan, eps_r = 3.9 }",
    ));
    assert!(e.contains("stack_mc.layers[0].thickness"), "{e}");
    let e = err(&stack_mc_text(head, TWO_LAYERS).replace("samples = 4", "samples = 0"));
    assert!(e.contains("stack_mc.samples"), "{e}");
    // A layer whose sqrt(area)/a0 is not an integer: the library refuses it,
    // and the message names the layer.
    let e = err(&stack_mc_text(
        head,
        &format!("{TWO_LAYERS}, {{ area = 6.5e-17, thickness = 2.0e-9, eps_r = 3.9 }}"),
    ));
    assert!(e.contains("[stack_mc].layers[2]"), "{e}");
    // A law that needs a current density, which the stack does not set: the
    // library's refusal is printed against the layer.
    let e = err(&stack_mc_text(head, TWO_LAYERS).replace(
        "law = \"one_over_e\"\nlambda_ref = 1.0e-3\nE_ref = 5.0e8\nG = 3.0e9",
        "law = \"hydrogen_release\"",
    ));
    assert!(e.contains("[stack_mc]"), "{e}");
    // Unknown key.
    let e = err(&stack_mc_text(&format!("{head}\nvolts = 1.0"), TWO_LAYERS));
    assert!(e.contains("volts"), "{e}");
}

#[test]
fn stack_mc_summary_paths_and_errors_preserve_layer_order_and_sample_range() {
    let json = summary(&example("stack_mc.toml"));
    assert_eq!(
        json["stack_mc"]["paths"],
        serde_json::json!(["time_change", "time_change"])
    );

    let head = "voltage = 2.0\ntemperature = 300.0";
    let missing_on_layer_1 = "{ area = 6.4e-17, thickness = 2.0e-9, eps_r = 5.0 }, \
        { area = 6.4e-17, thickness = 3.0e-9, eps_r = 3.9, \
        rate_law = { law = \"hydrogen_release\" } }";
    let e = err(&stack_mc_text(head, missing_on_layer_1));
    assert!(
        e.contains("[stack_mc].layers[1]") && e.contains("current density"),
        "{e}"
    );

    let overflow = stack_mc_text(&format!("{head}\nfirst_sample = {}", u32::MAX), TWO_LAYERS);
    let e = err(&overflow);
    assert!(
        e.contains("[stack_mc]") && e.contains("TooManySamples"),
        "{e}"
    );
}

/// `examples/integrator.toml` with an `[initial_defects]` section appended.
fn integrator_with(section: &str) -> String {
    format!("{}\n{section}\n", example("integrator.toml"))
}

#[test]
fn initial_defects_section_empty_is_bit_identical_and_a_density_shifts_the_run() {
    let plain = run_text(&example("integrator.toml")).unwrap().samples_csv();
    for section in [
        "[initial_defects]\ncells = []",
        "[initial_defects]\ndensity = 0.0",
        "[initial_defects]\nlayer_density = [0.0, 0.0, 0.0]",
    ] {
        let csv = run_text(&integrator_with(section)).unwrap().samples_csv();
        assert_eq!(csv, plain, "{section}");
    }
    // 1e-3 defects per cell (a0 = 1 nm; assumed, illustrative).
    let seeded = run_text(&integrator_with(
        "[initial_defects]\nkind = \"trapped_charge\"\ndensity = 1.0e24",
    ))
    .unwrap();
    assert_ne!(seeded.samples_csv(), plain);
    let json = seeded.summary_json();
    assert!(json.contains("initial_defects.density"), "{json}");
}

#[test]
fn initial_defects_section_is_checked() {
    for section in [
        "[initial_defects]",
        "[initial_defects]\ndensity = 1.0e24\ncells = [1]",
        "[initial_defects]\nkind = \"charged\"\ndensity = 1.0e24",
        "[initial_defects]\ndensity = -1.0",
        "[initial_defects]\ndensity = 1.0e28",
        "[initial_defects]\nlayer_density = [0.0]",
        "[initial_defects]\ncells = [0, 0]",
        "[initial_defects]\ncells = [99999]",
    ] {
        assert!(run_text(&integrator_with(section)).is_err(), "{section}");
    }
    // It goes with [integrator].
    let alone = "schema_version = 1\n[initial_defects]\ndensity = 1.0e24\n";
    assert!(run_text(alone).is_err());
}

#[test]
fn radiation_section_zero_dose_is_bit_identical_and_a_dose_shifts_the_run() {
    let plain = run_text(&example("integrator.toml")).unwrap().samples_csv();
    // Zero dose, with or without an anneal: no radiation input.
    for section in [
        "[radiation]\ndose_gy = [0.0, 0.0, 0.0]\nyield_per_gy = 1.0e21",
        "[radiation]\ndose_gy = [0.0, 0.0, 0.0]\nyield_per_gy = 1.0e21\nanneal_fraction = 0.5",
        // A full anneal removes everything generated.
        "[radiation]\ndose_gy = [5.0, 5.0, 5.0]\nyield_per_gy = 1.0e21\nanneal_fraction = 1.0",
    ] {
        let csv = run_text(&integrator_with(section)).unwrap().samples_csv();
        assert_eq!(csv, plain, "{section}");
    }
    // 1e-3 per cell per Gy at 10 Gy (a0 = 1 nm; assumed, illustrative).
    let dosed = run_text(&integrator_with(
        "[radiation]\ndose_gy = [10.0, 10.0, 10.0]\nyield_per_gy = 1.0e24",
    ))
    .unwrap();
    assert_ne!(dosed.samples_csv(), plain);
    assert!(dosed.summary_json().contains("radiation.yield_per_gy"));
}

#[test]
fn radiation_section_is_checked() {
    for section in [
        "[radiation]\ndose_gy = [1.0, 1.0, 1.0]",
        "[radiation]\ndose_gy = [-1.0, 0.0, 0.0]\nyield_per_gy = 1.0e21",
        "[radiation]\ndose_gy = [1.0]\nyield_per_gy = 1.0e21",
        "[radiation]\ndose_gy = [1.0, 1.0, 1.0]\nyield_per_gy = -1.0",
        "[radiation]\ndose_gy = [1.0, 1.0, 1.0]\nyield_per_gy = 1.0e21\nanneal_fraction = 1.5",
        "[radiation]\nkind = \"charged\"\ndose_gy = [1.0, 1.0, 1.0]\nyield_per_gy = 1.0e21",
        // Two starting populations at once.
        "[radiation]\ndose_gy = [1.0, 1.0, 1.0]\nyield_per_gy = 1.0e21\n[initial_defects]\ndensity = 1.0e24",
    ] {
        assert!(run_text(&integrator_with(section)).is_err(), "{section}");
    }
    let alone = "schema_version = 1\n[radiation]\ndose_gy = [1.0]\nyield_per_gy = 1.0e21\n";
    assert!(run_text(alone).is_err());
}

// ---- #341: schedule repeats, per-segment temperature, failure by segment ----

/// The `integrator.schedule.segments` rows of a summary as
/// `(failed, samples)`.
fn schedule_rows(json: &serde_json::Value) -> Vec<(u64, u64)> {
    json["integrator"]["schedule"]["segments"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| {
            (
                s["failed"].as_u64().unwrap(),
                s["samples"].as_u64().unwrap(),
            )
        })
        .collect()
}

#[test]
fn schedule_examples_report_both_orders_side_by_side() {
    let a = summary(&example("schedule.toml"));
    let b = summary(&example("schedule_reversed.toml"));
    let (ra, rb) = (schedule_rows(&a), schedule_rows(&b));
    // Three pulses are six segments, plus the dwell, in either order.
    assert_eq!((ra.len(), rb.len()), (7, 7));
    // Same seed, no recovery: the same samples have failed at the end.
    assert_eq!(ra[6], rb[6]);
    assert!(ra[6].0 > 0 && ra[6].0 < ra[6].1, "informative end: {ra:?}");
    // Not at the boundaries: the dwell first has failed far fewer by its end
    // than the pulses first have by theirs.
    assert!(ra[0].0 < rb[0].0 || ra[5].0 != rb[5].0);
    assert_ne!(ra, rb);
    // Fractions are non-decreasing and carry an interval that contains them.
    for json in [&a, &b] {
        let segs = json["integrator"]["schedule"]["segments"]
            .as_array()
            .unwrap();
        let mut last = 0.0;
        for s in segs {
            let f = s["fraction"].as_f64().unwrap();
            assert!(f >= last);
            last = f;
            assert!(s["lower"].as_f64().unwrap() <= f && f <= s["upper"].as_f64().unwrap());
        }
        assert_eq!(json["integrator"]["schedule"]["interval"], "wilson_95");
        assert!(
            json["integrator"]["schedule"]["censored_at"]
                .as_f64()
                .unwrap()
                > 40.0
        );
        // The segment 6 end is the end of the schedule: censored there.
        assert!(segs[6]["end"].as_f64().unwrap() > 40.0);
    }
    // Per-sample failing segment: empty only for a censored sample.
    let report = run_text(&example("schedule.toml")).unwrap();
    let csv = report.samples_csv();
    let (seg, cens) = (column(&csv, "segment"), column(&csv, "censored"));
    for (s, c) in seg.iter().zip(&cens) {
        assert_eq!(s.is_empty(), c == "true");
        if let Ok(k) = s.parse::<usize>() {
            assert!(k < 7);
        }
    }
    // Segments reported per source key: the group is reported once.
    assert_eq!(param(&a, "stress.segments[1].temperature")["unit"], "K");
    assert_eq!(param(&a, "stress.segments[0].repeat")["value"], 3.0);
}

#[test]
fn schedule_examples_are_identical_on_1_2_and_8_threads() {
    for name in ["schedule.toml", "schedule_reversed.toml"] {
        assert_output_identical_across_threads(&example(name));
    }
}

#[test]
fn schedule_repeat_equals_the_segments_written_out() {
    let sched =
        |segs: &str| format!("mode = \"schedule\"\ntemperature = 398.15\nsegments = [{segs}]");
    let law = "law = \"power_law\"";
    let pulse = "{ duration = 1.0e-3, start = 4.5 }, { duration = 1.0e-3, start = 0.0 }";
    let grouped = sched(&format!(
        "{{ repeat = 2, segments = [{pulse}] }}, {{ duration = 1.0, start = 3.5 }}"
    ));
    let written = sched(&format!(
        "{pulse}, {pulse}, {{ duration = 1.0, start = 3.5 }}"
    ));
    let a = run_text(&with_law_and_stress(law, &grouped)).unwrap();
    let b = run_text(&with_law_and_stress(law, &written)).unwrap();
    assert_eq!(a.samples_csv(), b.samples_csv());
    // A repeated single segment.
    let single = sched("{ repeat = 3, duration = 1.0e-3, start = 4.5 }");
    let single3 = sched(
        "{ duration = 1.0e-3, start = 4.5 }, { duration = 1.0e-3, start = 4.5 }, \
                         { duration = 1.0e-3, start = 4.5 }",
    );
    let a = run_text(&with_law_and_stress(law, &single)).unwrap();
    let b = run_text(&with_law_and_stress(law, &single3)).unwrap();
    assert_eq!(a.samples_csv(), b.samples_csv());
}

#[test]
fn schedule_refusals_are_clear() {
    let law = "law = \"power_law\"";
    let sched = |segs: &str| {
        with_law_and_stress(
            law,
            &format!("mode = \"schedule\"\ntemperature = 398.15\nsegments = [{segs}]"),
        )
    };
    let seg = "{ duration = 1.0e-3, start = 3.0 }";
    for repeat in ["0", "-1", "1.5", "nan"] {
        let e = err(&sched(&format!(
            "{{ repeat = {repeat}, duration = 1.0e-3, start = 3.0 }}"
        )));
        assert!(e.contains("segments[0].repeat"), "{repeat}: {e}");
    }
    // Over the expanded-segment cap.
    let e = err(&sched(&format!(
        "{{ repeat = 1000000, segments = [{seg}] }}"
    )));
    assert!(e.contains("more than") && e.contains("segments"), "{e}");
    // An open-ended segment cannot be repeated.
    let e = err(&sched("{ repeat = 2, start = 3.0 }"));
    assert!(e.contains("stress.segments"), "{e}");
    // A bad per-segment temperature.
    let e = err(&sched(
        "{ duration = 1.0e-3, start = 3.0, temperature = -5.0 }, { start = 3.0 }",
    ));
    assert!(e.contains("temperature must be finite and positive"), "{e}");
    // A group takes no segment keys, and needs entries.
    let e = err(&sched(&format!("{{ start = 3.0, segments = [{seg}] }}")));
    assert!(e.contains("does not apply to a group"), "{e}");
    let e = err(&sched("{ segments = [] }"));
    assert!(e.contains("at least one segment"), "{e}");
    // A segment still needs `start`; only the last may omit its duration,
    // and the last of a nested group counts only if its group is last.
    let e = err(&sched("{ duration = 1.0 }"));
    assert!(e.contains("start"), "{e}");
    let e = err(&sched(&format!(
        "{{ segments = [{seg}, {{ start = 3.0 }}] }}, {seg}"
    )));
    assert!(e.contains("duration"), "{e}");
    // The frequency term and recovery do not compose with a schedule.
    for key in ["frequency", "recovery", "period"] {
        let text = with_law_and_stress(
            law,
            &format!("mode = \"schedule\"\ntemperature = 398.15\n{key} = 1.0\nsegments = [{seg}]"),
        );
        let e = err(&text);
        assert!(e.contains(key), "{key}: {e}");
    }
}

/// The one-column coupled example and its fixed-contact counterpart, each
/// paired with the corresponding library stack.
fn spot_law_cases() -> [(&'static str, String, StackIv); 2] {
    let coupled = example("circuit_coupled.toml");
    let fixed = coupled.replace(
        "spot_law = \"coupled\"",
        "spot_law = \"fixed\"\nqpc_modes = 1.0",
    );
    let p = Parameter::assumed;
    let qpc = QuantumPointContact::new(
        p(1.0, "1"),
        p(1.602176634e-20, "J"),
        p(1.2483018148921526e20, "1/J"),
    )
    .unwrap();
    let cutoff = BranchThreshold::new(p(1.0, "1")).unwrap();
    [
        ("coupled", coupled, SpotModel::coupled(qpc, cutoff)),
        ("fixed", fixed, SpotModel::new(qpc, cutoff)),
    ]
    .map(|(name, text, model)| {
        let lattice =
            Lattice::from_parameters(p(1e-9, "m"), p(1e-18, "m^2"), p(2e-9, "m")).unwrap();
        let film = ConductionLayer::from_ev(
            Layer::new(2e-9, 3.9),
            3.0,
            Source::Assumed,
            0.5,
            Source::Assumed,
        )
        .unwrap();
        let series = SeriesCircuit::new(p(1e3, "ohm"), p(0.0, "S")).unwrap();
        let stack = StackIv::new(vec![film], lattice, vec![], 300.0, series)
            .unwrap()
            .with_spot_model(model);
        (name, text, stack)
    })
}

#[test]
fn circuit_spot_laws_match_library_growth_and_ensemble_read_out() {
    use frenkel::compliance::{final_spot, read_out, StackCircuit, StopCriterion};
    use frenkel::growth::{GrowthLaw, SpotHeating, ValidityLimits};

    let conductances = spot_law_cases().map(|(name, text, stack)| {
        let json = summary(&text);
        let c = &json["circuit"];
        assert_eq!(c["spot_law"], name);
        let params = json["parameters"].as_array().unwrap();
        assert_eq!(
            params.iter().any(|p| p["name"] == "circuit.qpc_modes"),
            name == "fixed"
        );

        // Every ensemble member percolates on this same two-cell column.
        let path = [0, 1];
        let drive = Drive::Current {
            i_target: 1e-5,
            v_max: 4.0,
        };
        let sc = StackCircuit::new(&stack, &[], &path, drive);
        let p = Parameter::assumed;
        let growth = GrowthLaw::new(
            p(3.310465701425233e-15, "m^2/s"),
            p(8.01088317e-20, "J"),
            p(1.0, "1"),
            2e-9,
        )
        .unwrap();
        let heating = SpotHeating::new(300.0, 2e7, p(0.5, "1")).unwrap();
        let limits = ValidityLimits::new(1500.0, 1e-3, 1e-9).unwrap();
        let traj = growth
            .simulate(&heating, |g| sc.state(g), 1e-6, 0.05, 200, &limits)
            .unwrap();
        let spot = final_spot(&traj, &StopCriterion::new(1.0, 0.05).unwrap(), &sc)
            .unwrap()
            .unwrap();
        assert_eq!(spot.branch(), Some(SpotBranch::Qpc));
        assert_eq!(c["branch"], "qpc");
        assert_eq!(c["final_spot_conductance"], spot.g_bd);
        assert_eq!(c["final_spot_resistance"], spot.r_spot);
        let ensemble = &c["ensemble"];
        assert_eq!(ensemble["stopped"], 2);
        assert_eq!(ensemble["quantiles"][1]["resistance"], spot.r_spot);
        let points = read_out(&stack, &[], &path, spot.g_bd, &[0.1, 2.0]).unwrap();
        for (key, point) in ["low", "high"].into_iter().zip(points) {
            assert_eq!(ensemble["read_out"][key]["branch"], "qpc");
            assert_eq!(ensemble["read_out"][key]["total_current"], point.i_total);
        }
        spot.g_bd
    });
    assert_ne!(conductances[0], conductances[1]);
}

#[test]
fn closed_loop_spot_laws_match_library_read_current_and_energy() {
    // One pulse. The film conducts only from breakdown to the pulse end.
    const PULSE: &str = r#"
[rate_law]
law = "power_law"

[stress]
mode = "closed_loop"
temperature = 413.15
on = 1.0
off = 0.0
v_first = 4.0
v_max = 4.0
v_read = 1.0
threshold = 5e-7
cap = 1

[integrator]
seed = 9
samples = 1
"#;
    let readings = spot_law_cases().map(|(name, text, stack)| {
        let report = run_text(&(text + PULSE)).unwrap();
        let json: serde_json::Value = serde_json::from_str(&report.summary_json()).unwrap();
        let summary = &json["closed_loop"];
        assert_eq!(summary["spot_law"], name);
        assert_eq!(summary["law"], "power_law");
        assert_eq!(summary["detected"], 1);
        let state = StackState {
            defects: &[0, 1],
            spot: Some(Spot {
                path: &[0, 1],
                g_spot: 1e-6,
            }),
        };
        let read = stack.at_stack_voltage(&state, 1.0).unwrap();
        assert_eq!(read.branch, Some(SpotBranch::Qpc));
        let resistance = 1.0 / read.i_total;
        assert_eq!(summary["resistance_quantiles"][1]["resistance"], resistance);
        let csv = report.samples_csv();
        let t_bd: f64 = column(&csv, "t_BD")[0].parse().unwrap();
        let pulse = stack.solve(&state, Drive::Voltage(4.0)).unwrap();
        let energy = 4.0 * pulse.i_total * (1.0 - t_bd);
        assert!(energy > 0.0);
        assert_eq!(summary["mean_delivered_energy"], energy);
        assert_eq!(bits(&column(&csv, "delivered_energy")), [energy.to_bits()]);
        assert_eq!(
            bits(&column(&csv, "read_resistance")),
            [resistance.to_bits()]
        );
        (resistance, energy)
    });
    assert_ne!(readings[0].0, readings[1].0);
    assert_ne!(readings[0].1, readings[1].1);
}

// ---- stress.mode = "closed_loop" (#414) --------------------------------

/// `closed_loop.toml` with `key = value` replaced in the first table that
/// holds `key` at the start of a line, or with `extra` added to `[stress]`.
fn loop_with(key: &str, value: &str) -> String {
    let prefix = format!("{key} = ");
    let text = example("closed_loop.toml");
    let mut found = false;
    let out = text
        .lines()
        .map(|l| {
            if !found && l.starts_with(&prefix) {
                found = true;
                format!("{key} = {value}")
            } else {
                l.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join("\n");
    assert!(found, "no `{key}` in closed_loop.toml");
    out
}

/// The `[stress]` key added after `mode`.
fn loop_adding(line: &str) -> String {
    example("closed_loop.toml").replace(
        "mode = \"closed_loop\"\n",
        &format!("mode = \"closed_loop\"\n{line}\n"),
    )
}

#[test]
fn closed_loop_example_reports_every_summary_field() {
    let j = summary(&example("closed_loop.toml"));
    let c = &j["closed_loop"];
    assert!(c.get("spot_law").is_none());
    assert_eq!(c["samples"], 24);
    assert_eq!(c["cap"], 12);
    assert_eq!(c["interval"], "wilson_95");
    assert_eq!(c["termination"], "end_of_pulse");
    // Pulses to detection: one per detected sample, ascending.
    let pulses: Vec<u64> = c["pulses_to_detection"]
        .as_array()
        .unwrap()
        .iter()
        .map(|p| p.as_u64().unwrap())
        .collect();
    assert_eq!(pulses.len() as u64, c["detected"].as_u64().unwrap());
    assert!(pulses.windows(2).all(|w| w[0] <= w[1]));
    assert!(pulses.iter().all(|&k| (1..=12).contains(&k)));
    // The fraction undetected with its Wilson interval.
    let f = c["undetected_fraction"].as_f64().unwrap();
    let (lo, hi) = (
        c["undetected_lower"].as_f64().unwrap(),
        c["undetected_upper"].as_f64().unwrap(),
    );
    assert!(lo <= f && f <= hi, "{lo} {f} {hi}");
    // Read-resistance quantiles, and the delivered energy.
    assert_eq!(c["resistance_quantiles"].as_array().unwrap().len(), 3);
    assert!(c["mean_delivered_energy"].as_f64().unwrap() > 0.0);
    // No sample used the full cap here, so there is no such stress time.
    assert!(c.get("full_cap_stress_time").is_none());
    // The section is a loop run, not an integrator run, and the circuit
    // section is reported beside it.
    assert!(j.get("integrator").is_none());
    assert!(j["circuit"]["final_spot_resistance"].as_f64().unwrap() > 0.0);
    // The loop's values are the user's.
    let params = j["parameters"].as_array().unwrap();
    for key in [
        "stress.on",
        "stress.v_first",
        "stress.threshold",
        "stress.v_read",
    ] {
        assert!(
            params
                .iter()
                .any(|p| p["name"] == key && p["source"] == "user"),
            "{key}"
        );
    }
}

#[test]
fn explicit_fixed_matches_the_legacy_closed_loop_report() {
    let input = example("closed_loop.toml");
    let legacy = run_text(&input).unwrap();
    let mut fixed =
        run_text(&input.replace("[circuit]\n", "[circuit]\nspot_law = \"fixed\"\n")).unwrap();
    // Only the two explicit selections are additional fields.
    fixed.summary.circuit.as_mut().unwrap().spot_law = None;
    fixed.summary.closed_loop.as_mut().unwrap().spot_law = None;
    assert_eq!(fixed.summary_json(), legacy.summary_json());
    assert_eq!(fixed.samples_csv(), legacy.samples_csv());
}

#[test]
fn inputs_without_loop_keys_report_without_a_loop() {
    for name in ["schedule.toml", "pulsed.toml", "circuit.toml"] {
        let j = summary(&example(name));
        assert!(j.get("closed_loop").is_none(), "{name}");
    }
}

#[test]
fn an_unreachable_threshold_reproduces_the_open_loop_schedule() {
    let closed = run_text(&loop_with("threshold", "1.0e6")).unwrap();
    let j: serde_json::Value = serde_json::from_str(&closed.summary_json()).unwrap();
    let c = &j["closed_loop"];
    assert_eq!(c["detected"], 0);
    assert_eq!(c["undetected_fraction"].as_f64().unwrap(), 1.0);
    // 12 pulses of 0.1 s on, 0.1 s off.
    assert!((c["full_cap_stress_time"].as_f64().unwrap() - 1.2).abs() < 1e-12);

    let open = example("closed_loop.toml")
        .replace("mode = \"closed_loop\"", "mode = \"schedule\"")
        .lines()
        .filter(|l| {
            ![
                "on = ",
                "off = ",
                "v_first = ",
                "v_step = ",
                "v_max = ",
                "v_read = ",
                "threshold = ",
                "cap = ",
                "termination = ",
            ]
            .iter()
            .any(|p| l.starts_with(p))
        })
        .map(str::to_owned)
        .collect::<Vec<_>>()
        .join("\n")
        .replace(
            "temperature = 413.15  # K",
            "temperature = 413.15  # K\nsegments = [{ repeat = 12, segments = [\
             { duration = 0.1, start = 4.0 }, { duration = 0.1, start = 0.0 }] }]",
        );
    let open = run_text(&open).unwrap();
    // The first five columns (sample, defects, N_BD, t_BD, censored) are
    // those of the open-loop schedule report, bit for bit.
    let take = |csv: String| -> Vec<String> {
        csv.lines()
            .map(|l| l.split(',').take(5).collect::<Vec<_>>().join(","))
            .collect()
    };
    let a = take(closed.samples_csv());
    let b = take(open.samples_csv());
    assert_eq!(a.len(), 25);
    assert_eq!(a, b);
}

#[test]
fn closed_loop_is_identical_on_1_2_and_8_threads() {
    // Detected, undetected and a stepped voltage all in one ensemble.
    for text in [
        example("closed_loop.toml"),
        loop_with("threshold", "1.0e6"),
        loop_with("v_step", "0.1"),
        loop_with("termination", "\"after_crossing\"")
            .replace("[integrator]", "delay = 0.0\n\n[integrator]"),
    ] {
        let out = assert_output_identical_across_threads(&text);
        assert!(out.0.contains("\"closed_loop\""));
    }
}

#[test]
fn a_cut_pulse_stops_sooner_and_delivers_less() {
    let end = summary(&example("closed_loop.toml"));
    let cut = summary(
        &loop_with("termination", "\"after_crossing\"")
            .replace("[integrator]", "delay = 0.0\n\n[integrator]"),
    );
    let (e, c) = (&end["closed_loop"], &cut["closed_loop"]);
    assert_eq!(c["termination"], "after_crossing");
    // Same samples, same pulses to detection; the cut spares the rest of the
    // detecting pulse at the post-breakdown current.
    assert_eq!(e["pulses_to_detection"], c["pulses_to_detection"]);
    assert!(
        c["mean_delivered_energy"].as_f64().unwrap() < e["mean_delivered_energy"].as_f64().unwrap()
    );
}

#[test]
fn closed_loop_refusals_name_the_key() {
    // A missing required key, and a key of another mode.
    let text = example("closed_loop.toml")
        .lines()
        .filter(|l| !l.starts_with("v_read = "))
        .collect::<Vec<_>>()
        .join("\n");
    let e = err(&text);
    assert!(e.contains("stress.v_read") && e.contains("required"), "{e}");
    let e = err(&loop_adding("duty = 0.5"));
    assert!(
        e.contains("stress.duty") && e.contains("closed_loop"),
        "{e}"
    );
    let e = err(&loop_adding("current_density = 1.0"));
    assert!(e.contains("stress.current_density"), "{e}");
    // The termination rule and its delay go together.
    let e = err(&loop_with("termination", "\"after_crossing\""));
    assert!(e.contains("stress.delay") && e.contains("required"), "{e}");
    let e = err(&loop_adding("delay = 0.01"));
    assert!(e.contains("stress.delay"), "{e}");
    let e = err(&loop_with("termination", "\"sometime\""));
    assert!(e.contains("stress.termination"), "{e}");
    // The cap: zero, and one the sample table cannot hold.
    let e = err(&loop_with("cap", "0"));
    assert!(e.contains("stress.cap"), "{e}");
    let e = err(&loop_with("cap", "5000000000"));
    assert!(e.contains("stress.cap"), "{e}");
    // Out-of-range values come back from the library named by their key.
    for (key, value) in [
        ("on", "0.0"),
        ("off", "-0.1"),
        ("v_first", "0.0"),
        ("v_read", "0.0"),
        ("threshold", "0.0"),
    ] {
        let e = err(&loop_with(key, value));
        assert!(e.contains(&format!("stress.{key}")), "{key}: {e}");
    }
    let e = err(&loop_with("v_max", "3.0"));
    assert!(e.contains("stress.v_max"), "{e}");
    // A step past the ceiling is an error, not a clamp.
    let e = err(&loop_with("v_step", "3.0"));
    assert!(e.contains("stress.v_max") && e.contains("pulse"), "{e}");
    let e = err(&loop_with("v_step", "-4.0"));
    assert!(e.contains("stress.v_max"), "{e}");
    // The read current needs the [circuit] stack.
    let text = example("closed_loop.toml")
        .split("# The conduction model")
        .next()
        .unwrap()
        .to_owned();
    let e = err(&text);
    assert!(e.contains("[circuit]"), "{e}");
}

// ---- #752: coaxial cylindrical geometry in [stack] ----

#[test]
fn stack_cli_coaxial_cylindrical_matches_closed_form_and_preserves_planar() {
    let planar = run_text(&example("stack.toml")).unwrap();
    let planar_explicit =
        run_text(&example("stack.toml").replace("[stack]", "[stack]\ngeometry = \"planar\""))
            .unwrap();
    assert_eq!(planar.summary_json(), planar_explicit.summary_json());
    let planar_json: serde_json::Value = serde_json::from_str(&planar.summary_json()).unwrap();
    let ps = &planar_json["stack"];
    assert!(ps.get("geometry").is_none());
    assert!(ps.get("r_inner").is_none());
    assert!(ps.get("capacitance_per_length").is_none());
    assert!(ps.get("shell_radii").is_none());
    assert!(ps.get("boundary_potential").is_none());
    assert!(ps.get("shell_boundary_field").is_none());
    assert!(ps["capacitance_per_area"].as_f64().is_some());

    let coaxial_toml = "\
schema_version = 1

[stack]
geometry = \"coaxial_cylindrical\"
r_inner = 10.0e-9
voltage = 1.5
layers = [
  { thickness = 1.0e-9, eps_r = 3.9 },
  { thickness = 2.0e-9, eps_r = 22.0 },
]
";
    let report = run_text(coaxial_toml).unwrap();
    let (json, csv) = report_on_disk("stack-coaxial", &report);
    assert!(csv.is_none(), "coaxial [stack] writes no samples.csv");
    assert_summary_has_no_non_finite_number(&json, "summary");

    let s = &json["stack"];
    assert_eq!(s["geometry"], "coaxial_cylindrical");
    assert_eq!(s["r_inner"].as_f64().unwrap(), 10.0e-9);
    assert_eq!(s["voltage"].as_f64().unwrap(), 1.5);
    assert!(s.get("capacitance_per_area").is_none());
    assert!(s.get("field").is_none());

    let r0 = 10.0e-9_f64;
    let r1 = r0 + 1.0e-9;
    let r2 = r1 + 2.0e-9;
    let s_factor = (1.0e-9 / r0).ln_1p() / 3.9 + (2.0e-9 / r1).ln_1p() / 22.0;
    let c_per_l = 2.0 * std::f64::consts::PI * fields::EPS0 / s_factor;
    let e0_in = 1.5 / (3.9 * r0 * s_factor);
    let e0_out = 1.5 / (3.9 * r1 * s_factor);
    let e1_in = 1.5 / (22.0 * r1 * s_factor);
    let e1_out = 1.5 / (22.0 * r2 * s_factor);

    let c_got = s["capacitance_per_length"].as_f64().unwrap();
    assert!(
        frenkel::testing::rel_err(c_got, c_per_l) < 1e-13,
        "C/L mismatch: got {c_got}, want {c_per_l}"
    );
    let sbf = s["shell_boundary_field"].as_array().unwrap();
    assert_eq!(sbf.len(), 2);
    assert!(frenkel::testing::rel_err(sbf[0]["inner"].as_f64().unwrap(), e0_in) < 1e-13);
    assert!(frenkel::testing::rel_err(sbf[0]["outer"].as_f64().unwrap(), e0_out) < 1e-13);
    assert!(frenkel::testing::rel_err(sbf[1]["inner"].as_f64().unwrap(), e1_in) < 1e-13);
    assert!(frenkel::testing::rel_err(sbf[1]["outer"].as_f64().unwrap(), e1_out) < 1e-13);

    let iface = s["interface_field"].as_array().unwrap();
    assert_eq!(iface.len(), 1);
    assert!(frenkel::testing::rel_err(iface[0]["below"].as_f64().unwrap(), e0_out) < 1e-13);
    assert!(frenkel::testing::rel_err(iface[0]["above"].as_f64().unwrap(), e1_in) < 1e-13);

    let p_r_inner = param(&json, "stack.r_inner");
    assert_eq!(p_r_inner["source"], "user");
    assert_eq!(p_r_inner["unit"], "m");
    assert_eq!(p_r_inner["value"].as_f64().unwrap(), 10.0e-9);

    // Bit-for-bit equality against the library coaxial solver (in memory and
    // through JSON round-trip), across positive, negative and zero voltage.
    let layers = [Layer::new(1.0e-9, 3.9), Layer::new(2.0e-9, 22.0)];
    let bits_vec = |xs: &[f64]| xs.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    for v in [1.5, -1.5, 0.0] {
        let toml = coaxial_toml.replace("voltage = 1.5", &format!("voltage = {v}"));
        let rep = run_text(&toml).unwrap();
        let got = rep.summary.stack.as_ref().unwrap();
        let want =
            fields::solve_coaxial_stack_uncharged(&layers, Parameter::assumed(10.0e-9, "m"), v)
                .unwrap();
        assert_eq!(
            got.capacitance_per_length.unwrap().to_bits(),
            want.capacitance_per_length.to_bits()
        );
        assert!(got.capacitance_per_area.is_none());
        assert_eq!(bits_vec(&got.voltage_drop), bits_vec(&want.voltage_drop));
        assert_eq!(
            bits_vec(got.boundary_potential.as_ref().unwrap()),
            bits_vec(&want.boundary_potential)
        );
        assert_eq!(
            bits_vec(got.shell_radii.as_ref().unwrap()),
            bits_vec(&want.shell_radii)
        );
        let got_sbf: Vec<u64> = got
            .shell_boundary_field
            .as_ref()
            .unwrap()
            .iter()
            .flat_map(|f| [f.inner.to_bits(), f.outer.to_bits()])
            .collect();
        let want_sbf: Vec<u64> = want
            .shell_boundary_field
            .iter()
            .flat_map(|f| [f.inner.to_bits(), f.outer.to_bits()])
            .collect();
        assert_eq!(got_sbf, want_sbf);

        let j: serde_json::Value = serde_json::from_str(&rep.summary_json()).unwrap();
        assert_summary_has_no_non_finite_number(&j, "summary");
        assert_eq!(
            j["stack"]["capacitance_per_length"]
                .as_f64()
                .unwrap()
                .to_bits(),
            want.capacitance_per_length.to_bits()
        );
    }

    // Uncertainty on r_inner is preserved in parameters.
    let with_unc = coaxial_toml.replace(
        "r_inner = 10.0e-9",
        "r_inner = { value = 10.0e-9, uncertainty = 1.0e-10 }",
    );
    let json_unc = summary(&with_unc);
    assert_eq!(param(&json_unc, "stack.r_inner")["uncertainty"], 1.0e-10);

    let (json_det, _) = assert_output_identical_across_threads(coaxial_toml);
    assert_eq!(json_det, report.summary_json());
}

#[test]
fn stack_cli_coaxial_validation_rejects_bad_radius_and_sheet_charge() {
    let base = |extra: &str| {
        format!(
            "schema_version = 1\n[stack]\nvoltage = 1.5\n{extra}\
             layers = [{{ thickness = 1.0e-9, eps_r = 3.9 }}, {{ thickness = 2.0e-9, eps_r = 22.0 }}]\n"
        )
    };
    let e = err(&base("geometry = \"spherical\"\n"));
    assert!(
        e.contains("stack.geometry") && e.contains("coaxial_cylindrical"),
        "{e}"
    );
    let e = err(&base("geometry = \"coaxial_cylindrical\"\n"));
    assert!(e.contains("stack.r_inner"), "{e}");
    let e = err(&base("r_inner = 10.0e-9\n"));
    assert!(e.contains("stack.r_inner"), "{e}");
    let e = err(&base("geometry = \"planar\"\nr_inner = 10.0e-9\n"));
    assert!(e.contains("stack.r_inner"), "{e}");
    for bad in [
        "0.0",
        "-1.0e-9",
        "nan",
        "inf",
        "-inf",
        "{ value = 10.0e-9, uncertainty = -1.0e-10 }",
    ] {
        let e = err(&base(&format!(
            "geometry = \"coaxial_cylindrical\"\nr_inner = {bad}\n"
        )));
        assert!(e.contains("stack.r_inner"), "{bad}: {e}");
    }
    let e = err(&base(
        "geometry = \"coaxial_cylindrical\"\nr_inner = 10.0e-9\nsheet_charge = [1.0e-3]\n",
    ));
    assert!(e.contains("stack.sheet_charge"), "{e}");

    let zero_charge = run_text(&base(
        "geometry = \"coaxial_cylindrical\"\nr_inner = 10.0e-9\nsheet_charge = [0.0]\n",
    ))
    .unwrap();
    let no_charge = run_text(&base(
        "geometry = \"coaxial_cylindrical\"\nr_inner = 10.0e-9\n",
    ))
    .unwrap();
    assert_eq!(zero_charge.summary.stack, no_charge.summary.stack);
}

// ---- #774: the committed coaxial example ----

#[test]
fn stack_coaxial_example_matches_the_library_and_is_identical_across_threads() {
    // `examples/stack_coaxial.toml` through the CLI front end: a parseable
    // coaxial `StackSummary`, no samples.csv, the library solve bit for bit
    // in memory and through JSON, and the same serialized summary on 1, 2
    // and 8 threads.
    let text = example("stack_coaxial.toml");
    let report = run_text(&text).unwrap();
    let (json, csv) = report_on_disk("stack_coaxial", &report);
    assert!(csv.is_none(), "a coaxial [stack] writes no samples.csv");
    assert_summary_has_no_non_finite_number(&json, "summary");
    assert_eq!(json["schema_version"], 1);
    let s = &json["stack"];
    assert_eq!(s["geometry"], "coaxial_cylindrical");
    assert_eq!(s["r_inner"].as_f64().unwrap(), 10.0e-9);
    assert_eq!(s["voltage"].as_f64().unwrap(), 1.5);
    assert!(s.get("capacitance_per_area").is_none());
    assert!(s.get("field").is_none());

    // The closed form from the radii: S = sum_i ln(r_{i+1} / r_i) / eps_i,
    // C/L = 2 pi eps0 / S; the shell drops sum to the applied voltage; the
    // field falls outward through the inner shell.
    let (r0, r1, r2) = (10.0e-9_f64, 11.0e-9, 13.0e-9);
    let s_factor = (r1 / r0).ln() / 3.9 + (r2 / r1).ln() / 22.0;
    let c_per_l = 2.0 * std::f64::consts::PI * fields::EPS0 / s_factor;
    assert!(
        frenkel::testing::rel_err(s["capacitance_per_length"].as_f64().unwrap(), c_per_l) < 1e-13
    );
    let drops: Vec<f64> = s["voltage_drop"]
        .as_array()
        .unwrap()
        .iter()
        .map(|d| d.as_f64().unwrap())
        .collect();
    assert_eq!(drops.len(), 2);
    assert!((drops.iter().sum::<f64>() - 1.5).abs() < 1e-12);
    for (key, n) in [
        ("shell_radii", 3),
        ("boundary_potential", 3),
        ("shell_boundary_field", 2),
        ("interface_field", 1),
    ] {
        assert_eq!(s[key].as_array().unwrap().len(), n, "{key}");
    }
    let sbf = s["shell_boundary_field"].as_array().unwrap();
    assert!(sbf[0]["inner"].as_f64().unwrap() > sbf[0]["outer"].as_f64().unwrap());

    // Bit for bit the library solve, in memory and through JSON.
    let layers = [Layer::new(1.0e-9, 3.9), Layer::new(2.0e-9, 22.0)];
    let want =
        fields::solve_coaxial_stack_uncharged(&layers, Parameter::assumed(10.0e-9, "m"), 1.5)
            .unwrap();
    let got = report.summary.stack.as_ref().unwrap();
    assert_eq!(got.geometry.as_deref(), Some("coaxial_cylindrical"));
    assert_eq!(got.r_inner, Some(10.0e-9));
    assert!(got.capacitance_per_area.is_none() && got.field.is_empty());
    assert_eq!(
        got.capacitance_per_length.unwrap().to_bits(),
        want.capacitance_per_length.to_bits()
    );
    let bits_vec = |xs: &[f64]| xs.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    assert_eq!(bits_vec(&got.voltage_drop), bits_vec(&want.voltage_drop));
    assert_eq!(
        bits_vec(got.shell_radii.as_ref().unwrap()),
        bits_vec(&want.shell_radii)
    );
    assert_eq!(
        bits_vec(got.boundary_potential.as_ref().unwrap()),
        bits_vec(&want.boundary_potential)
    );
    let got_sbf: Vec<u64> = got
        .shell_boundary_field
        .as_ref()
        .unwrap()
        .iter()
        .flat_map(|f| [f.inner.to_bits(), f.outer.to_bits()])
        .collect();
    let want_sbf: Vec<u64> = want
        .shell_boundary_field
        .iter()
        .flat_map(|f| [f.inner.to_bits(), f.outer.to_bits()])
        .collect();
    assert_eq!(got_sbf, want_sbf);
    let p = param(&json, "stack.r_inner");
    assert_eq!(p["source"], "user");
    assert_eq!(p["unit"], "m");

    // Identical serialized summaries on 1, 2 and 8 threads.
    let (json_det, csv_det) = assert_output_identical_across_threads(&text);
    assert_eq!(json_det, report.summary_json());
    assert_eq!(csv_det, report.samples_csv());
}

// ---- #754: coaxial cylindrical geometry in [stack_mc] ----

fn assumed(v: f64, unit: &'static str) -> Parameter {
    Parameter::assumed(v, unit)
}

fn geometry(r_inner: f64) -> Geometry {
    Geometry::coaxial_cylindrical(assumed(r_inner, "m"))
}

/// `examples/stack_mc.toml` on the library, planar or around `r_inner`.
fn stack_mc_around(r_inner: Option<f64>) -> Vec<stack::StackSample> {
    let layer = |t: f64, eps_r: f64| StackLayer {
        lattice: Lattice::from_parameters(
            assumed(1.0e-9, "m"),
            assumed(6.4e-17, "m^2"),
            assumed(t, "m"),
        )
        .unwrap(),
        eps_r,
    };
    let layers = [layer(2.0e-9, 5.0), layer(3.0e-9, 3.9)];
    let law = OneOverE::try_new(1.0e-3, 5.0e8, 3.0e9).unwrap();
    let s = Stack::new(
        &layers,
        NeighbourRule::Face,
        &[&law, &law],
        2.0,
        398.15,
        1.0e6,
    )
    .unwrap();
    let s = match r_inner {
        None => s,
        Some(r) => s.with_geometry(geometry(r)).unwrap(),
    };
    stack::run(&s, 1, 0, 64).unwrap()
}

/// `examples/stack_mc_polarity.toml` around `r_inner` on the library: the
/// conduction solve and the breakdown stack in the same geometry.
fn stack_mc_polarity_around(r_inner: f64, v: f64) -> (Vec<stack::StackSample>, GroupInjection) {
    let conduction_layer = |t: f64, eps_r: f64, phi: f64, mass: f64| {
        ConductionLayer::from_ev(
            Layer::new(t, eps_r),
            phi,
            Source::Assumed,
            mass,
            Source::Assumed,
        )
        .unwrap()
    };
    let lattice = |t: f64| {
        Lattice::from_parameters(
            assumed(1.0e-9, "m"),
            assumed(1.6e-17, "m^2"),
            assumed(t, "m"),
        )
        .unwrap()
    };
    let dt = DirectTunnelling::new(
        assumed(8.01088317e-19, "J"),
        assumed(9.1093837139e-31, "kg"),
    )
    .unwrap();
    let mechanisms: Vec<Box<dyn Conduction>> = vec![Box::new(dt)];
    let iv = StackIv::new(
        vec![
            conduction_layer(2.0e-9, 3.9, 3.0, 0.5),
            conduction_layer(2.0e-9, 20.0, 1.5, 0.3),
        ],
        lattice(4.0e-9),
        mechanisms,
        413.15,
        SeriesCircuit::new(assumed(0.0, "ohm"), assumed(0.0, "S")).unwrap(),
    )
    .unwrap()
    .with_geometry(geometry(r_inner));
    let solve = iv
        .injection_by_group(
            &StackState {
                defects: &[],
                spot: None,
            },
            v,
            &[1, 1],
        )
        .unwrap();
    let layer = |eps_r: f64| StackLayer {
        lattice: lattice(2.0e-9),
        eps_r,
    };
    let law = InjectionEnergy::new();
    let laws: [&dyn GenerationRate; 2] = [&law, &law];
    let s = Stack::new(
        &[layer(3.9), layer(20.0)],
        NeighbourRule::Face,
        &laws,
        v,
        413.15,
        f64::INFINITY,
    )
    .unwrap()
    .with_geometry(geometry(r_inner))
    .unwrap()
    .with_conduction(&solve)
    .unwrap();
    (stack::run(&s, 1, 0, 64).unwrap(), solve)
}

fn all_paths_per_cell_hazards(json: &serde_json::Value) -> bool {
    let paths = json["stack_mc"]["paths"].as_array().unwrap();
    !paths.is_empty() && paths.iter().all(|p| p == "per_cell_hazards")
}

#[test]
fn stack_mc_cli_coaxial_matches_the_library_and_preserves_planar() {
    let planar = run_text(&example("stack_mc.toml")).unwrap();
    let explicit = run_text(
        &example("stack_mc.toml").replace("[stack_mc]\n", "[stack_mc]\ngeometry = \"planar\"\n"),
    )
    .unwrap();
    assert_eq!(planar.summary_json(), explicit.summary_json());
    assert_eq!(planar.samples_csv(), explicit.samples_csv());
    let json: serde_json::Value = serde_json::from_str(&planar.summary_json()).unwrap();
    let s = &json["stack_mc"];
    assert!(s.get("geometry").is_none() && s.get("r_inner").is_none());
    assert!(json["parameters"]
        .as_array()
        .unwrap()
        .iter()
        .all(|p| p["name"] != "stack_mc.r_inner"));
    assert!(!all_paths_per_cell_hazards(&json));

    // Without conduction: the sub-slab drives of the stack's own radial
    // solve, bit for bit the library's, and the same on 1, 2 and 8 threads.
    let coaxial_toml = example("stack_mc.toml").replace(
        "[stack_mc]\n",
        "[stack_mc]\ngeometry = \"coaxial_cylindrical\"\nr_inner = 10.0e-9\n",
    );
    let report = run_text(&coaxial_toml).unwrap();
    let (json, csv) = report_on_disk("stack_mc-coaxial", &report);
    let csv = csv.expect("stack_mc writes samples.csv");
    assert_summary_has_no_non_finite_number(&json, "summary");
    let s = &json["stack_mc"];
    assert_eq!(s["geometry"], "coaxial_cylindrical");
    assert_eq!(s["r_inner"].as_f64().unwrap(), 10.0e-9);
    assert!(all_paths_per_cell_hazards(&json));
    let p = param(&json, "stack_mc.r_inner");
    assert_eq!(p["source"], "user");
    assert_eq!(p["unit"], "m");
    assert_eq!(p["value"].as_f64().unwrap(), 10.0e-9);
    let lib = stack_mc_around(Some(10.0e-9));
    assert_eq!(
        bits(&column(&csv, "t_BD")),
        lib.iter()
            .map(|r| r.t_bd.unwrap_or(1.0e6).to_bits())
            .collect::<Vec<_>>()
    );
    assert_eq!(
        column(&csv, "layer"),
        lib.iter()
            .map(|r| r.layer.unwrap().to_string())
            .collect::<Vec<_>>()
    );
    for i in 0..2 {
        assert_eq!(
            column(&csv, &format!("defects_{i}")),
            lib.iter()
                .map(|r| r.layer_results[i].defects.to_string())
                .collect::<Vec<_>>()
        );
    }
    let (json_det, csv_det) = assert_output_identical_across_threads(&coaxial_toml);
    assert_eq!(json_det, report.summary_json());
    assert_eq!(csv_det, csv);
    // The geometry moves the answer: the field falls with the radius and the
    // volume grows, so no sample keeps its planar time.
    let planar_csv = run_text(&example("stack_mc.toml")).unwrap().samples_csv();
    assert_ne!(
        bits(&column(&csv, "t_BD")),
        bits(&column(&planar_csv, "t_BD"))
    );
    // Uncertainty on the radius is preserved.
    let with_unc = coaxial_toml.replace(
        "r_inner = 10.0e-9",
        "r_inner = { value = 10.0e-9, uncertainty = 1.0e-10 }",
    );
    assert_eq!(
        param(&summary(&with_unc), "stack_mc.r_inner")["uncertainty"],
        1.0e-10
    );
}

#[test]
fn stack_mc_cli_coaxial_conduction_feeds_the_depth_drives() {
    // With `[stack_mc.conduction]` the solve runs in the same geometry and
    // its radial solution, built-in field included, is what the cells read.
    let base = example("stack_mc_polarity.toml");
    let coaxial_toml = base.replace(
        "[stack_mc]\n",
        "[stack_mc]\ngeometry = \"coaxial_cylindrical\"\nr_inner = 20.0e-9\n",
    );
    for v in [2.0, -2.0] {
        let text = coaxial_toml.replace("voltage = 2.0 ", &format!("voltage = {v:?} "));
        let report = run_text(&text).unwrap();
        let (json, csv) = report_on_disk("stack_mc-coaxial-conduction", &report);
        let csv = csv.expect("stack_mc writes samples.csv");
        assert_summary_has_no_non_finite_number(&json, "summary");
        let s = &json["stack_mc"];
        assert_eq!(s["geometry"], "coaxial_cylindrical");
        assert_eq!(s["r_inner"].as_f64().unwrap(), 20.0e-9);
        assert!(all_paths_per_cell_hazards(&json));
        let (lib, solve) = stack_mc_polarity_around(20.0e-9, v);
        assert_eq!(
            bits(&column(&csv, "t_BD")),
            lib.iter()
                .map(|r| r.t_bd.unwrap().to_bits())
                .collect::<Vec<_>>()
        );
        assert_eq!(
            column(&csv, "layer"),
            lib.iter()
                .map(|r| r.layer.unwrap().to_string())
                .collect::<Vec<_>>()
        );
        let fields = s["layer_field"].as_array().unwrap();
        for (f, &want) in fields.iter().zip(&solve.field) {
            assert_eq!(f.as_f64().unwrap().to_bits(), want.to_bits());
        }
        assert!(s["conduction"]["median_t_bd"].as_f64().is_some());
    }
    // Planar keeps its results: the polarity example is unchanged by an
    // explicit planar geometry, with and without conduction.
    let plain = run_text(&base).unwrap();
    let explicit =
        run_text(&base.replace("[stack_mc]\n", "[stack_mc]\ngeometry = \"planar\"\n")).unwrap();
    assert_eq!(plain.summary_json(), explicit.summary_json());
    assert_eq!(plain.samples_csv(), explicit.samples_csv());
    assert!(!all_paths_per_cell_hazards(
        &serde_json::from_str(&plain.summary_json()).unwrap()
    ));
    let (json_det, _) = assert_output_identical_across_threads(&coaxial_toml);
    assert_eq!(json_det, run_text(&coaxial_toml).unwrap().summary_json());
}

#[test]
fn stack_mc_cli_coaxial_conduction_reports_cell_rates_and_yield_branches() {
    use frenkel::kinetics::hydrogen_release::HydrogenRelease;
    use frenkel::kinetics::{Drive, GenerationRate};
    use frenkel::testing::within_ref;

    let input = |voltage: f64, depths: u32| {
        format!(
            r#"
schema_version = 1
[rate_law]
law = "hydrogen_release"
[stack_mc]
geometry = "coaxial_cylindrical"
r_inner = 20e-9
voltage = {voltage}
temperature = 413.15
seed = 754
samples = 4
layers = [{{ area = 4e-18, a0 = 1e-9, thickness = {depths}e-9, eps_r = 3.9, barrier_offset = 3.0, mass_ratio = 0.5 }}]
[stack_mc.conduction]
mechanisms = [{{ kind = "direct_tunnelling", fermi_energy = 8.01088317e-19, transverse_mass = 9.1093837139e-31 }}]
"#
        )
    };

    let json = summary(&input(5.0, 3));
    let conduction = &json["stack_mc"]["conduction"];
    let layer = &conduction["layers"]["layer_0"];
    assert_eq!(layer["yield_branch"], "power_law");
    assert!(layer.get("yield_branches").is_none());
    let flags = layer["out_of_range"].as_array().unwrap();
    assert!(flags
        .iter()
        .any(|f| f.as_str().unwrap().starts_with("voltage ")));
    assert_eq!(layer["out_of_range_count"], flags.len());

    let law = HydrogenRelease::new();
    let j = conduction["current_density"].as_f64().unwrap();
    let expected_rate = (0..3)
        .map(|k| {
            let radius = 20.0 + f64::from(k);
            let drop = 5.0 * (1.0 / radius).ln_1p() / (3.0_f64 / 20.0).ln_1p();
            let weight = (radius + 0.5) / 20.0;
            weight
                * law.rate(
                    &Drive::new(413.15)
                        .with_voltage(drop)
                        .with_current_density(j),
                )
        })
        .sum::<f64>()
        / 3.0;
    assert!(expected_rate > 0.0);
    assert!(within_ref(
        layer["rate"].as_f64().unwrap(),
        expected_rate,
        1.0e-12
    ));

    let json = summary(&input(7.0, 2));
    let layer = &json["stack_mc"]["conduction"]["layers"]["layer_0"];
    assert!(layer.get("yield_branch").is_none());
    assert_eq!(
        layer["yield_branches"],
        serde_json::json!(["tabulated_high_energy", "power_law"])
    );
}

#[test]
fn stack_mc_cli_coaxial_validation_names_the_keys() {
    let base = |extra: &str| {
        stack_mc_text(
            "voltage = 2.0\ntemperature = 398.15",
            "{ area = 6.4e-17, thickness = 2.0e-9, eps_r = 5.0 }, \
             { area = 6.4e-17, thickness = 3.0e-9, eps_r = 3.9 }",
        )
        .replace("[stack_mc]\n", &format!("[stack_mc]\n{extra}"))
    };
    let e = err(&base("geometry = \"spherical\"\n"));
    assert!(
        e.contains("stack_mc.geometry") && e.contains("coaxial_cylindrical"),
        "{e}"
    );
    let e = err(&base("geometry = \"coaxial_cylindrical\"\n"));
    assert!(e.contains("stack_mc.r_inner"), "{e}");
    let e = err(&base("r_inner = 10.0e-9\n"));
    assert!(e.contains("stack_mc.r_inner"), "{e}");
    let e = err(&base("geometry = \"planar\"\nr_inner = 10.0e-9\n"));
    assert!(e.contains("stack_mc.r_inner"), "{e}");
    for bad in [
        "0.0",
        "-1.0e-9",
        "nan",
        "inf",
        "-inf",
        "{ value = 10.0e-9, uncertainty = -1.0e-10 }",
    ] {
        let e = err(&base(&format!(
            "geometry = \"coaxial_cylindrical\"\nr_inner = {bad}\n"
        )));
        assert!(e.contains("stack_mc.r_inner"), "{bad}: {e}");
    }
    // A valid radius runs.
    run_text(&base(
        "geometry = \"coaxial_cylindrical\"\nr_inner = 10.0e-9\n",
    ))
    .unwrap();

    // Image-force lowering is planar only: refused with the coaxial
    // geometry by the key path, accepted with the planar one.
    let conduction = |extra: &str| {
        format!(
            "schema_version = 1\n[rate_law]\nlaw = \"injection_energy\"\n[stack_mc]\n\
             {extra}voltage = 2.0\ntemperature = 413.15\nseed = 1\nsamples = 4\nlayers = [\n\
             {{ area = 1.6e-17, thickness = 2.0e-9, eps_r = 3.9, barrier_offset = 3.0, \
             mass_ratio = 0.5 }},\n\
             {{ area = 1.6e-17, thickness = 2.0e-9, eps_r = 20.0, barrier_offset = 1.5, \
             mass_ratio = 0.3 }},\n]\n\
             [stack_mc.conduction]\nmechanisms = [{{ kind = \"direct_tunnelling\", \
             fermi_energy = 8.01088317e-19, transverse_mass = 9.1093837139e-31 }}]\n\
             image_force = {{ optical_permittivity = 2.5 }}\n"
        )
    };
    let coaxial = "geometry = \"coaxial_cylindrical\"\nr_inner = 20.0e-9\n";
    let e = err(&conduction(coaxial));
    assert!(
        e.contains("stack_mc.conduction.image_force") && e.contains("planar"),
        "{e}"
    );
    run_text(&conduction("")).unwrap();
}

//! Runs every committed example through the CLI front end, and checks the
//! output against the library and across thread counts.

use std::path::{Path, PathBuf};

use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::stats::weibull;
use frenkel::testing::{on_threads, DEFAULT_THREAD_COUNTS};
use frenkel_cli::run::{run_text, write_report};
use frenkel_cli::CliError;

fn example(name: &str) -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples")
        .join(name);
    std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("frenkel-cli-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

#[test]
fn each_example_runs_and_writes_parseable_output() {
    for name in ["percolation.toml", "weibull.toml"] {
        let report = run_text(&example(name)).unwrap_or_else(|e| panic!("{name}: {e}"));
        let dir = tmp(name);
        write_report(&report, &dir).unwrap();
        let json: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(dir.join("summary.json")).unwrap())
                .unwrap();
        assert_eq!(json["schema_version"], 1);
        assert!(json["weibull"]["beta"].as_f64().unwrap() > 0.0);
        let csv = std::fs::read_to_string(dir.join("samples.csv")).unwrap();
        let mut lines = csv.lines();
        let header: Vec<&str> = lines.next().unwrap().split(',').collect();
        assert!(lines.clone().count() > 0);
        for l in lines {
            assert_eq!(l.split(',').count(), header.len());
        }
        let _ = std::fs::remove_dir_all(dir);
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
        Parameter::new(1.0e-9, "m", Source::Assumed, None),
        Parameter::new(6.4e-17, "m^2", Source::Assumed, None),
        Parameter::new(4.0e-9, "m", Source::Assumed, None),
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
fn output_is_identical_on_1_2_and_8_threads() {
    let text = example("percolation.toml");
    let outputs: Vec<(String, String)> = DEFAULT_THREAD_COUNTS
        .iter()
        .map(|&n| {
            let r = on_threads(n, || run_text(&text).unwrap());
            (r.summary_json(), r.samples_csv())
        })
        .collect();
    assert!(outputs.windows(2).all(|w| w[0] == w[1]));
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
    let stack = err("schema_version = 1\n[stack]\n[weibull]\nsamples=[1.0,2.0]\n");
    assert!(stack.contains("stack"), "{stack}");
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

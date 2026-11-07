//! Runs every committed example through the CLI front end, and checks the
//! output against the library and across thread counts.

use std::path::{Path, PathBuf};

use frenkel::fields::{self, Layer};
use frenkel::integrator::{self, Problem};
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::stats::weibull;
use frenkel::stress::ConstantVoltage;
use frenkel::testing::{assert_identical_across_threads, on_threads, DEFAULT_THREAD_COUNTS};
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
    let dir = tmp("integrator.toml");
    write_report(&report, &dir).unwrap();
    let json: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("summary.json")).unwrap()).unwrap();
    assert_eq!(json["integrator"]["broken_down"], 64);
    let csv = std::fs::read_to_string(dir.join("samples.csv")).unwrap();
    assert!(
        csv.starts_with("sample,defects,N_BD,t_BD,Q_BD,censored\n"),
        "{csv}"
    );
    assert_eq!(csv.lines().count(), 65);
    let _ = std::fs::remove_dir_all(dir);

    let report = run_text(&example("stack.toml")).unwrap();
    let dir = tmp("stack.toml");
    write_report(&report, &dir).unwrap();
    let json: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("summary.json")).unwrap()).unwrap();
    assert_eq!(json["stack"]["field"].as_array().unwrap().len(), 2);
    // No per-sample rows: no samples.csv.
    assert!(!dir.join("samples.csv").exists());
    let _ = std::fs::remove_dir_all(dir);
}

/// The library problem of `examples/integrator.toml`, run directly.
fn integrator_example_on_the_library() -> Vec<integrator::SampleResult> {
    let lattice = Lattice::from_parameters(
        Parameter::new(1.0e-9, "m", Source::Assumed, None),
        Parameter::new(6.4e-17, "m^2", Source::Assumed, None),
        Parameter::new(3.0e-9, "m", Source::Assumed, None),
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
        Parameter::new(1.0e-9, "m", Source::Assumed, None),
        Parameter::new(6.4e-17, "m^2", Source::Assumed, None),
        Parameter::new(3.0e-9, "m", Source::Assumed, None),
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
    let text = example("integrator.toml");
    let (json, csv) = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        let r = run_text(&text).unwrap();
        (r.summary_json(), r.samples_csv())
    });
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
            got.capacitance_per_area.to_bits(),
            want.capacitance_per_area.to_bits()
        );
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

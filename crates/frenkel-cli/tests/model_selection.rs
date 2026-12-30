//! `[model_selection]` (#899): the report equals direct
//! `frenkel::stats::model_selection` calls bit for bit, ties are reported as
//! ties, and unusable input is refused by name.

use std::fs;
use std::path::Path;
use std::process::Command;

use frenkel::comparison::Law;
use frenkel::stats::model_selection::{covariate, fit, FitError, StressFit, TIE_TOL};
use frenkel_cli::run::{run_text, write_report};
use serde_json::Value;

const TIMES: [f64; 12] = [
    41.0, 77.0, 118.0, 150.0, 9.0, 17.5, 26.0, 33.0, 2.1, 4.4, 6.0, 8.0,
];
const CENSORED: [bool; 12] = [
    false, false, false, true, false, false, false, true, false, false, false, true,
];
const VOLTAGE: [f64; 12] = [2.6, 2.6, 2.6, 2.6, 3.0, 3.0, 3.0, 3.0, 3.4, 3.4, 3.4, 3.4];

fn input(times: &[f64], censored: &[bool], voltage: &[f64], extra: &str) -> String {
    format!(
        "schema_version = 1\n[model_selection]\ntimes = {times:?}\ncensored = {censored:?}\n\
         voltage = {voltage:?}\n{extra}\n"
    )
}

fn good(extra: &str) -> String {
    input(&TIMES, &CENSORED, &VOLTAGE, extra)
}

fn law_id(law: Law) -> &'static str {
    match law {
        Law::ThermochemicalE => "thermochemical_e",
        Law::OneOverE => "one_over_e",
        Law::PowerLaw => "power_law",
        Law::HydrogenRelease => "hydrogen_release",
    }
}

fn direct(law: Law) -> StressFit {
    let x: Vec<f64> = VOLTAGE.iter().map(|&v| covariate(law, v)).collect();
    fit(&TIMES, &CENSORED, &x).unwrap()
}

fn bits(got: &Value, expected: f64) {
    assert!(expected.is_finite());
    assert_eq!(got.as_f64().unwrap().to_bits(), expected.to_bits());
}

/// Checks summary and CSV against the library for `laws`, in that order.
fn check(text: &str, laws: &[Law]) {
    let report = run_text(text).unwrap();
    let json: Value = serde_json::from_str(&report.summary_json()).unwrap();
    let block = &json["model_selection"];
    let dir = std::env::temp_dir().join(format!(
        "frenkel-model-selection-{}-{}",
        std::process::id(),
        laws.iter()
            .map(|&l| law_id(l))
            .collect::<Vec<_>>()
            .join("-")
    ));
    write_report(&report, &dir).unwrap();
    let csv = fs::read_to_string(dir.join("model_selection.csv")).unwrap();
    assert!(!dir.join("samples.csv").exists());
    fs::remove_dir_all(&dir).unwrap();

    let fits: Vec<StressFit> = laws.iter().map(|&l| direct(l)).collect();
    let min_aic = fits
        .iter()
        .map(StressFit::aic)
        .fold(f64::INFINITY, f64::min);
    let min_bic = fits
        .iter()
        .map(StressFit::bic)
        .fold(f64::INFINITY, f64::min);
    let mut lines = csv.lines();
    assert_eq!(
        lines.next().unwrap(),
        "law,beta,intercept,slope,k,n,failures,log_likelihood,aic,delta_aic,bic,delta_bic,best"
    );
    let rows = block["laws"].as_array().unwrap();
    assert_eq!(rows.len(), laws.len());
    let mut best = Vec::new();
    for ((row, &law), f) in rows.iter().zip(laws).zip(&fits) {
        let cells: Vec<&str> = lines.next().unwrap().split(',').collect();
        assert_eq!(row["law"], law_id(law));
        assert_eq!(cells[0], law_id(law));
        for (i, key, expected) in [
            (4, "k", f.parameters()),
            (5, "n", f.n),
            (6, "failures", f.failures),
        ] {
            assert_eq!(row[key], expected);
            assert_eq!(cells[i].parse::<usize>().unwrap(), expected);
        }
        assert_eq!((f.n, f.failures, f.parameters()), (12, 9, 3));
        for (i, key, expected) in [
            (1, "beta", f.beta),
            (2, "intercept", f.intercept),
            (3, "slope", f.slope),
            (7, "log_likelihood", f.log_likelihood),
            (8, "aic", f.aic()),
            (9, "delta_aic", f.aic() - min_aic),
            (10, "bic", f.bic()),
            (11, "delta_bic", f.bic() - min_bic),
        ] {
            bits(&row[key], expected);
            assert_eq!(
                cells[i].parse::<f64>().unwrap().to_bits(),
                expected.to_bits()
            );
        }
        let is_best = f.aic() - min_aic <= TIE_TOL;
        assert_eq!(cells[12], is_best.to_string());
        if is_best {
            best.push(law_id(law));
        }
    }
    assert!(lines.next().is_none());
    assert_eq!(block["best"], serde_json::json!(best));
    bits(&block["tie_tolerance"], TIE_TOL);
}

#[test]
fn example_compares_all_four_laws_by_default() {
    check(
        include_str!("../../../examples/model_selection.toml"),
        &Law::ALL,
    );
}

#[test]
fn a_stack_run_removes_the_previous_runs_comparison_csv() {
    let dir = std::env::temp_dir().join(format!(
        "frenkel-model-selection-rerun-{}",
        std::process::id()
    ));
    let examples = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples");
    let run = |example: &str| {
        let output = Command::new(env!("CARGO_BIN_EXE_frenkel-cli"))
            .current_dir(&examples)
            .args(["run", example, "-o"])
            .arg(&dir)
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
    };
    let csv = dir.join("model_selection.csv");
    run("model_selection.toml");
    assert!(csv.is_file());
    run("stack.toml");
    let summary: Value =
        serde_json::from_slice(&fs::read(dir.join("summary.json")).unwrap()).unwrap();
    assert!(summary["stack"].is_object());
    assert!(summary.get("model_selection").is_none());
    assert!(!csv.try_exists().unwrap());
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn a_subset_keeps_its_order_and_deltas_are_within_it() {
    check(
        &good("laws = [\"one_over_e\", \"thermochemical_e\"]"),
        &[Law::OneOverE, Law::ThermochemicalE],
    );
}

#[test]
fn the_shared_fit_is_reported_under_each_requested_label() {
    use Law::{HydrogenRelease, OneOverE, PowerLaw};
    for laws in [
        &[HydrogenRelease, PowerLaw][..],
        &[PowerLaw, OneOverE, HydrogenRelease],
        &[HydrogenRelease],
    ] {
        let ids: Vec<&str> = laws.iter().map(|&l| law_id(l)).collect();
        check(&good(&format!("laws = {ids:?}")), laws);
    }
}

#[test]
fn parameter_count_uses_each_laws_distinct_covariates() {
    // These adjacent voltages give the same V / t_ox but distinct t_ox / V.
    let v = 3.2_f64;
    let text = input(
        &[1.0, 2.0, 1.0, 2.0],
        &[false; 4],
        &[v, v, v.next_up(), v.next_up()],
        r#"laws = ["thermochemical_e", "one_over_e"]"#,
    );
    let rows = run_text(&text)
        .unwrap()
        .summary
        .model_selection
        .unwrap()
        .laws;
    assert_eq!(rows[0].k, 2);
    assert_eq!(rows[1].k, 3);
}

#[test]
fn a_power_law_win_is_a_tie_with_hydrogen_release() {
    // Scales that follow V^-30 exactly, the same spread at each level.
    let times: Vec<f64> = VOLTAGE
        .iter()
        .enumerate()
        .map(|(i, v)| [0.5, 0.9, 1.2, 1.5][i % 4] * (v / 3.0_f64).powi(-30))
        .collect();
    let text = input(&times, &CENSORED, &VOLTAGE, "");
    let report = run_text(&text).unwrap();
    let block = report.summary.model_selection.unwrap();
    assert_eq!(block.best, ["power_law", "hydrogen_release"]);
}

fn error(text: &str) -> String {
    run_text(text).unwrap_err().to_string()
}

#[test]
fn unusable_input_is_refused_naming_the_key() {
    let with_time = |v: f64| {
        let mut t = TIMES;
        t[2] = v;
        input(&t, &CENSORED, &VOLTAGE, "")
    };
    let with_voltage = |v: f64| {
        let mut x = VOLTAGE;
        x[1] = v;
        input(&TIMES, &CENSORED, &x, "")
    };
    for bad in [0.0, -1.0] {
        assert!(error(&with_time(bad)).contains("model_selection.times[2]"));
        assert!(error(&with_voltage(bad)).contains("model_selection.voltage[1]"));
    }
    for bad in ["inf", "nan"] {
        let t = with_time(123_456.0).replace("123456.0", bad);
        assert!(error(&t).contains("model_selection.times[2]"));
        let v = with_voltage(123_456.0).replace("123456.0", bad);
        assert!(error(&v).contains("model_selection.voltage[1]"));
    }
    for text in [
        input(&TIMES[1..], &CENSORED, &VOLTAGE, ""),
        input(&TIMES, &CENSORED[1..], &VOLTAGE, ""),
        input(&TIMES, &CENSORED, &VOLTAGE[1..], ""),
        input(&[], &[], &[], ""),
    ] {
        let e = error(&text);
        assert!(e.contains("model_selection.times"), "{e}");
        assert!(e.contains("equal lengths"), "{e}");
    }
    let e = error(&input(&TIMES, &CENSORED, &[3.0; 12], ""));
    assert!(e.contains("model_selection.voltage"), "{e}");
    assert!(e.contains("two distinct"), "{e}");
    for laws in [
        "[]",
        "[\"power_law\", \"power_law\"]",
        "[\"sqrt_e\"]",
        "[\"linear_e\"]",
    ] {
        let e = error(&good(&format!("laws = {laws}")));
        assert!(e.contains("model_selection.laws"), "{laws}: {e}");
    }
}

#[test]
fn a_failed_fit_fails_the_run_with_the_library_message() {
    // Every observation of the highest level censored.
    let mut censored = CENSORED;
    censored[8..].fill(true);
    let e = error(&input(&TIMES, &censored, &VOLTAGE, ""));
    assert!(e.contains(&FitError::LevelAllCensored.to_string()), "{e}");

    // One exact time per level on a straight line: no finite maximum.
    let e = error(&input(&[10.0, 1.0], &[false, false], &[2.0, 3.0], ""));
    assert!(e.contains(&FitError::Degenerate.to_string()), "{e}");

    // The first requested law is the one named, shared fit or not.
    let e = error(&input(
        &[10.0, 1.0],
        &[false, false],
        &[2.0, 3.0],
        r#"laws = ["hydrogen_release", "power_law"]"#,
    ));
    let expected = format!("hydrogen_release: {}", FitError::Degenerate);
    assert!(e.contains(&expected), "{e}");
}

#[test]
fn a_censored_voltage_is_detected_even_when_covariates_round_together() {
    let v = 3.569_f64;
    let text = input(
        &[1.0, 2.0, 1.0, 2.0],
        &[false, false, true, true],
        &[v, v, v.next_up(), v.next_up()],
        "",
    );
    let e = error(&text);
    assert!(e.contains(&FitError::LevelAllCensored.to_string()), "{e}");
    assert!(e.contains(&v.next_up().to_string()), "{e}");
}

#[test]
fn it_is_a_run_on_its_own_and_named_in_the_nothing_to_run_list() {
    assert!(error("schema_version = 1\n").contains("[model_selection]"));
}

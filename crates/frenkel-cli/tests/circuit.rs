//! `[circuit]` (M5/M6): a spot grown through a current limit or a series
//! resistor, reported at the stop of its growth.

use std::path::Path;

use frenkel::testing::{assert_identical_across_threads, DEFAULT_THREAD_COUNTS};
use frenkel_cli::input::{CircuitSpotLaw, Input, Number};
use frenkel_cli::run::{execute, run_text};
use frenkel_cli::CliError;

fn example() -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/circuit.toml");
    std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

/// The example with `key = value` replaced in its `[circuit]` table.
fn with(key: &str, value: &str) -> String {
    let prefix = format!("{key} = ");
    example()
        .lines()
        .map(|l| {
            if l.starts_with(&prefix) {
                format!("{key} = {value}")
            } else {
                l.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join("\n")
}

fn summary(text: &str) -> serde_json::Value {
    serde_json::from_str(&run_text(text).unwrap().summary_json()).unwrap()
}

#[test]
fn the_example_reports_final_resistance_and_regime() {
    let c = &summary(&example())["circuit"];
    assert!(c.get("spot_law").is_none());
    assert_eq!(c["drive"], "compliance");
    assert_eq!(c["stopped"], true);
    assert!(c["final_spot_resistance"].as_f64().unwrap() > 0.0);
    assert!(["stable_soft", "progressive", "hard"].contains(&c["regime"].as_str().unwrap()));
    // The input values are reported as the user's.
    let params = summary(&example())["parameters"].clone();
    assert!(params
        .as_array()
        .unwrap()
        .iter()
        .any(|p| p["name"] == "circuit.compliance_current" && p["source"] == "user"));
}

#[test]
fn a_lower_compliance_gives_a_higher_final_resistance() {
    let r = |ic: &str| {
        summary(&with("compliance_current", ic))["circuit"]["final_spot_resistance"]
            .as_f64()
            .unwrap()
    };
    let (low, mid, high) = (r("1.0e-5"), r("3.0e-5"), r("1.0e-4"));
    assert!(low > mid && mid > high, "{low} {mid} {high}");
}

#[test]
fn a_series_resistor_drive_runs() {
    let text = example()
        .replace("compliance_current = 1.0e-5", "series_resistance = 1.0e5")
        .replace("voltage = 100.0", "voltage = 2.0")
        .replace("r_th = 2.0e7", "r_th = 2.0e8");
    let c = &summary(&text)["circuit"];
    assert_eq!(c["drive"], "voltage");
    assert_eq!(c["series_resistance"], 1.0e5);
    assert!(c.get("compliance_current").is_none());
}

#[test]
fn circuit_is_identical_on_1_2_and_8_threads() {
    let text = example();
    let json = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        run_text(&text).unwrap().summary_json()
    });
    assert!(json.contains("\"final_spot_resistance\""));
    assert!(json.contains("\"ensemble\""));
}

#[test]
fn an_ideal_source_leaves_the_output_unchanged() {
    let text = example()
        .lines()
        .filter(|l| !l.starts_with("compliance_current") && !l.starts_with("qpc_modes"))
        .collect::<Vec<_>>()
        .join("\n");
    let json = summary(&text);
    assert!(json.get("circuit").is_none());
}

fn invalid(text: &str) -> String {
    match run_text(text) {
        Err(CliError::Invalid(m)) => m,
        Err(CliError::Parse(m)) => m,
        other => panic!("expected a refusal, got {other:?}"),
    }
}

#[test]
fn zero_and_negative_values_are_refused() {
    for v in ["0.0", "-1.0e-5"] {
        let m = invalid(&with("compliance_current", v));
        assert!(
            m.contains("circuit.compliance_current must be positive"),
            "{m}"
        );
    }
    let text = example().replace("compliance_current = 1.0e-5", "series_resistance = -5.0");
    assert!(invalid(&text).contains("circuit.series_resistance must be positive"));
}

#[test]
fn unknown_keys_and_missing_keys_are_refused() {
    let text = format!("{}\nshunt = 1.0\n", example());
    assert!(invalid(&text).contains("shunt"));
    let text = example().replace("f2 = 0.5", "");
    assert!(invalid(&text).contains("`circuit.f2` is required"));
}

#[test]
fn spot_law_and_mode_count_must_agree() {
    for value in ["\"unknown\"", "{ coupled = {} }"] {
        let text = example().replace("qpc_modes = 1.0", &format!("spot_law = {value}"));
        assert!(invalid(&text).contains("spot_law"));
    }

    for fixed in ["", "spot_law = \"fixed\""] {
        let text = example().replace("qpc_modes = 1.0", fixed);
        assert!(invalid(&text).contains("`circuit.qpc_modes` is required"));
    }
    let text = format!("{}\nspot_law = \"coupled\"\n", example());
    assert!(invalid(&text).contains("circuit.qpc_modes"));
}

#[test]
fn execute_rejects_inconsistent_spot_law_and_mode_count() {
    let modes = Number {
        value: 7.0,
        uncertainty: None,
    };
    for text in [
        include_str!("../../../examples/circuit_coupled.toml"),
        include_str!("../../../examples/closed_loop.toml"),
    ] {
        let parsed = Input::parse(text).unwrap();
        for (law, modes, expected) in [
            (None, None, "`circuit.qpc_modes` is required"),
            (
                Some(CircuitSpotLaw::Fixed),
                None,
                "`circuit.qpc_modes` is required",
            ),
            (
                Some(CircuitSpotLaw::Coupled),
                Some(modes),
                "omit `circuit.qpc_modes`",
            ),
        ] {
            let mut input = parsed.clone();
            let circuit = input.circuit.as_mut().unwrap();
            circuit.spot_law = law;
            circuit.qpc_modes = modes;

            let Err(error) = execute(&input) else {
                panic!("expected {expected} for {law:?}");
            };
            assert!(
                matches!(&error, CliError::Invalid(message) if message.contains(expected)),
                "{error}"
            );
        }
    }
}

#[test]
fn circuit_needs_a_lattice_and_excludes_stack_mc() {
    let text = example().replace("[lattice]", "[unused]");
    assert!(run_text(&text).is_err());
    let text = format!(
        "{}\n[rate_law]\nlaw = \"hydrogen_release\"\n[stack_mc]\nvoltage = 2.0\ntemperature = 300.0\nseed = 1\nsamples = 1\nlayers = [{{ area = 6.4e-17, thickness = 2.0e-9, eps_r = 5.0 }}]\n",
        example()
    );
    // [stack_mc] refuses the [lattice] that [circuit] needs, so either message is right.
    assert!(invalid(&text).contains("[stack_mc] cannot be combined with"));
}

#[test]
fn ensemble_reports_ordered_quantiles_and_regime_fractions() {
    let c = &summary(&example())["circuit"];
    let e = &c["ensemble"];
    assert_eq!(e["runs"], 8);
    let q: Vec<f64> = e["quantiles"]
        .as_array()
        .unwrap()
        .iter()
        .map(|q| q["resistance"].as_f64().unwrap())
        .collect();
    assert_eq!(q.len(), 3);
    assert!(q[0] <= q[1] && q[1] <= q[2], "{q:?}");
    let sum: f64 = [
        "fraction_stable_soft",
        "fraction_progressive",
        "fraction_hard",
    ]
    .iter()
    .map(|k| e[k].as_f64().unwrap())
    .sum();
    assert!((sum - 1.0).abs() < 1e-12);
    let r = &e["read_out"];
    assert!(r["low"]["voltage"].as_f64().unwrap() < r["high"]["voltage"].as_f64().unwrap());
    assert!(
        r["high"]["total_current"].as_f64().unwrap() > r["low"]["total_current"].as_f64().unwrap()
    );
}

#[test]
fn ensemble_keys_are_checked() {
    let one = with("ensemble_samples", "0");
    assert!(invalid(&one).contains("ensemble_samples must be at least 1"));
    let lone: String = example()
        .lines()
        .filter(|l| !l.starts_with("ensemble_seed"))
        .collect::<Vec<_>>()
        .join("\n");
    assert!(invalid(&lone).contains("go together"));
}

//! End-to-end checks of the M11 projection report against the library.

use std::fs;
use std::process::Command;

use frenkel::comparison::Law;
use frenkel::stats::projection::{
    project, MaxVoltage, NoLimit, Observations, Statement, Target, UseCondition,
};
use frenkel::stats::projection_profile::{project_profile, Level, UseProfile};
use serde_json::{json, Value};

const EXAMPLE: &str = include_str!("../../../examples/projection.toml");

fn law_id(law: Law) -> &'static str {
    match law {
        Law::ThermochemicalE => "thermochemical_e",
        Law::OneOverE => "one_over_e",
        Law::PowerLaw => "power_law",
        Law::HydrogenRelease => "hydrogen_release",
    }
}

fn bits(got: &Value, expected: f64) {
    assert!(expected.is_finite());
    assert_eq!(got.as_f64().unwrap().to_bits(), expected.to_bits());
}

/// Read the rows independently of the CLI schema. The JSON reader uses
/// serde_json's float_roundtrip feature.
fn check_projection(text: &str, p: &Value) {
    let input: toml::Table = toml::from_str(text).unwrap();
    let t = &input["projection"];
    let number = |key: &str| t[key].as_float().unwrap();
    let data = Observations {
        times: &t["times"].clone().try_into::<Vec<f64>>().unwrap(),
        censored: &t["censored"].clone().try_into::<Vec<bool>>().unwrap(),
        voltage: &t["voltage"].clone().try_into::<Vec<f64>>().unwrap(),
    };
    let use_condition = UseCondition {
        voltage: number("use_voltage"),
        area_ratio: number("area_ratio"),
        temperature_factor: number("temperature_factor"),
    };
    let target = Target {
        fraction: number("target_fraction"),
        life: number("target_life"),
    };
    let expected = project(&data, &use_condition, &target).unwrap();
    for key in [
        "use_voltage",
        "area_ratio",
        "target_fraction",
        "target_life",
    ] {
        bits(&p[key], number(key));
    }
    let factor = &p["temperature_factor"];
    bits(&factor["value"], use_condition.temperature_factor);
    assert_eq!(factor["source"], "user");
    assert_eq!(factor["treated_exact"], true);
    let laws = p["laws"].as_array().unwrap();
    assert_eq!(laws.len(), Law::ALL.len());
    for (row, l) in laws.iter().zip(expected.laws) {
        assert_eq!(row["law"], law_id(l.law));
        let fit = &row["fit"];
        assert_eq!(fit["n"], l.fit.n);
        assert_eq!(fit["failures"], l.fit.failures);
        assert_eq!(fit["levels"], l.fit.levels);
        bits(&fit["beta"], l.fit.beta);
        bits(&fit["slope"], l.fit.slope);
        bits(&fit["intercept"], l.fit.intercept);
        bits(&fit["log_likelihood"], l.fit.log_likelihood);
        bits(&row["delta_aic"], l.delta_aic);
        assert_eq!(row["candidate"], l.candidate);
        bits(&row["life"], l.life);
        bits(&row["interval_95"]["lower"], l.interval.lower);
        bits(&row["interval_95"]["upper"], l.interval.upper);
        bits(&row["life_over_longest"], l.life_over_longest);
        let max = &row["max_voltage"];
        match l.max_voltage {
            MaxVoltage::Limit(v) => bits(&max["limit"], v),
            MaxVoltage::NoLimit(reason) => {
                let name = match reason {
                    NoLimit::BracketTop => "bracket_top",
                    NoLimit::BracketBottom => "bracket_bottom",
                    NoLimit::NotDecreasing => "not_decreasing",
                };
                assert_eq!(*max, json!({"no_limit": name}));
            }
        }
    }
    let x = &p["extrapolation"];
    let e = expected.extrapolation;
    bits(&x["voltage_over_highest"], e.voltage_over_highest);
    bits(&x["voltage_over_lowest"], e.voltage_over_lowest);
    bits(&x["longest_observed"], e.longest_observed);
    bits(&x["fraction_at_test_area"], e.fraction_at_test_area);
    bits(&x["lowest_observed_fraction"], e.lowest_observed_fraction);
    bits(&x["fraction_over_lowest"], e.fraction_over_lowest);
    let s = &p["statement"];
    match expected.statement {
        Statement::Agree {
            law,
            life,
            low,
            high,
        } => {
            assert_eq!(s["kind"], "agree");
            assert_eq!(s["law"], law_id(law));
            bits(&s["life"], life);
            bits(&s["low"], low);
            bits(&s["high"], high);
        }
        Statement::Disagree { lives, ratio } => {
            assert_eq!(s["kind"], "disagree");
            assert!(s.get("life").is_none());
            bits(&s["ratio"], ratio);
            let rows = s["lives"].as_array().unwrap();
            assert_eq!(rows.len(), lives.len());
            for (row, (law, life)) in rows.iter().zip(lives) {
                assert_eq!(row["law"], law_id(law));
                bits(&row["life"], life);
            }
        }
    }
}

/// Run the binary in a fresh directory, including its exit status and stderr.
fn cli(text: &str, threads: usize, success: bool) -> (Vec<u8>, String) {
    let dir = std::env::temp_dir().join(format!(
        "frenkel-projection-{}-{:?}",
        std::process::id(),
        std::thread::current().id()
    ));
    // A test that panicked earlier in this process may have left it behind.
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir(&dir).unwrap();
    fs::write(dir.join("input.toml"), text).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_frenkel-cli"))
        .current_dir(&dir)
        .args(["run", "input.toml", "--threads", &threads.to_string()])
        .output()
        .unwrap();
    let stderr = String::from_utf8(out.stderr).unwrap();
    let summary = fs::read(dir.join("summary.json"));
    fs::remove_dir_all(dir).unwrap();
    assert_eq!(out.status.success(), success, "{text}\n{stderr}");
    let bytes = if success {
        summary.unwrap()
    } else {
        assert!(summary.is_err());
        Vec::new()
    };
    (bytes, stderr)
}

#[test]
fn standalone_projection_reports_disagreement_only_when_needed() {
    for (voltage, kind) in [("3.0", "agree"), ("1.0", "disagree")] {
        let text = EXAMPLE.replace("use_voltage = 3.0", &format!("use_voltage = {voltage}"));
        let (bytes, stderr) = cli(&text, 1, true);
        let json: Value = serde_json::from_slice(&bytes).unwrap();
        assert_eq!(json["schema_version"], 1);
        let p = &json["projection"];
        check_projection(&text, p);
        assert_eq!(p["statement"]["kind"], kind);
        if kind == "disagree" {
            assert_eq!(p["statement"]["lives"].as_array().unwrap().len(), 4);
            assert_eq!(stderr.lines().count(), 1);
            assert!(stderr.contains("disagree"));
            assert!(!stderr.contains(char::is_numeric));
        } else {
            assert!(p["laws"][0]["max_voltage"]["limit"].is_number());
            assert!(stderr.is_empty(), "{stderr}");
        }
        for n in [1, 2, 8] {
            assert_eq!(cli(&text, n, true).0, bytes);
        }
    }
}

fn projection(input: &toml::Table) -> Value {
    let text = toml::to_string(input).unwrap();
    let json: Value = serde_json::from_slice(&cli(&text, 2, true).0).unwrap();
    let p = &json["projection"];
    check_projection(&text, p);
    p.clone()
}

#[test]
fn rejected_laws_stay_in_the_report_but_out_of_the_statement() {
    let mut input: toml::Table = toml::from_str(EXAMPLE).unwrap();
    let voltages = input["projection"]["voltage"].as_array_mut().unwrap();
    for (level, voltage) in voltages.chunks_mut(6).zip([1.0, 2.0, 10.0]) {
        level.fill(voltage.into());
    }
    input["projection"]["use_voltage"] = 0.5.into();
    let p = projection(&input);
    assert_eq!(p["laws"][0]["candidate"], false);
    assert_eq!(p["statement"]["lives"].as_array().unwrap().len(), 3);
}

#[test]
fn voltage_labels_affect_the_fit_and_unavailable_limits_are_named() {
    let mut input: toml::Table = toml::from_str(EXAMPLE).unwrap();
    let before = projection(&input);
    input["projection"]["voltage"]
        .as_array_mut()
        .unwrap()
        .swap(0, 12);
    let after = projection(&input);
    assert_ne!(before["laws"][0]["fit"], after["laws"][0]["fit"]);

    let mut input: toml::Table = toml::from_str(EXAMPLE).unwrap();
    input["projection"]["area_ratio"] = 2.5.into();
    input["projection"]["temperature_factor"] = 1.2.into();
    input["projection"]["target_fraction"] = 0.01.into();
    for (life, reason) in [(1e-100, "bracket_top"), (1e100, "bracket_bottom")] {
        input["projection"]["target_life"] = life.into();
        let p = projection(&input);
        assert_eq!(p["laws"][0]["max_voltage"]["no_limit"], reason);
    }
    input["projection"]["voltage"]
        .as_array_mut()
        .unwrap()
        .reverse();
    let p = projection(&input);
    assert_eq!(p["laws"][0]["max_voltage"]["no_limit"], "not_decreasing");
}

fn refused(input: &toml::Table, key: &str) {
    let text = toml::to_string(input).unwrap();
    let (_, stderr) = cli(&text, 1, false);
    assert!(stderr.contains(key), "missing {key} in {stderr} for {text}");
}

#[test]
fn invalid_observation_rows_name_the_projection_key() {
    let example: toml::Table = toml::from_str(EXAMPLE).unwrap();
    for key in ["times", "voltage", "censored"] {
        let mut input = example.clone();
        input["projection"][key].as_array_mut().unwrap().pop();
        refused(&input, &format!("projection.{key}"));
    }
    let mut empty = example.clone();
    for key in ["times", "voltage", "censored"] {
        empty["projection"][key].as_array_mut().unwrap().clear();
    }
    refused(&empty, "projection.times");
    let mut one_level = example.clone();
    one_level["projection"]["voltage"]
        .as_array_mut()
        .unwrap()
        .fill(3.0.into());
    refused(&one_level, "projection.voltage");
    for n in [6, 18] {
        let mut input = example.clone();
        input["projection"]["censored"].as_array_mut().unwrap()[..n].fill(true.into());
        refused(&input, "projection.censored");
    }
}

#[test]
fn invalid_numbers_name_the_projection_key() {
    let example: toml::Table = toml::from_str(EXAMPLE).unwrap();
    for v in [0.0, -1.0, f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
        for key in ["times", "voltage"] {
            let mut input = example.clone();
            input["projection"][key][2] = v.into();
            refused(&input, &format!("projection.{key}[2]"));
        }
        for key in [
            "use_voltage",
            "area_ratio",
            "temperature_factor",
            "target_life",
            "target_fraction",
        ] {
            let mut input = example.clone();
            input["projection"][key] = v.into();
            refused(&input, &format!("projection.{key}"));
        }
    }
    for v in [1.0, 1.01] {
        let mut input = example.clone();
        input["projection"]["target_fraction"] = v.into();
        refused(&input, "projection.target_fraction");
    }
}

#[test]
fn overflow_is_an_error_before_writing_the_report() {
    let mut input: toml::Table = toml::from_str(EXAMPLE).unwrap();
    // The smaller factor leaves the point estimate finite.
    for (factor, field) in [(6e307, "interval_95.upper"), (1e308, "life")] {
        input["projection"]["temperature_factor"] = factor.into();
        refused(&input, &format!("non-finite {field}"));
    }
}

#[test]
fn uncertainty_is_refused_even_with_an_analytic_low_tail() {
    let mut input: toml::Table = toml::from_str(EXAMPLE).unwrap();
    input.insert("uncertainty".into(), toml::Table::new().into());
    refused(&input, "uncertainty");
    let mut combined: toml::Table =
        toml::from_str(include_str!("../../../examples/low_tail_uncertainty.toml")).unwrap();
    combined.insert("projection".into(), input["projection"].clone());
    refused(&combined, "uncertainty");
    combined.remove("uncertainty");
    projection(&combined);
}

// --- duty-cycled profiles (#870) ---

fn example_table() -> toml::Table {
    toml::from_str(EXAMPLE).unwrap()
}

/// The example with its scalar use voltage replaced by `levels` of
/// `(voltage, fraction)`.
fn profile_input(levels: &[(f64, f64)], period: Option<f64>) -> toml::Table {
    let mut input = example_table();
    let t = input["projection"].as_table_mut().unwrap();
    t.remove("use_voltage");
    t.remove("target_life");
    let rows = levels
        .iter()
        .map(|&(voltage, fraction)| {
            toml::Value::Table(toml::Table::from_iter([
                ("voltage".to_owned(), voltage.into()),
                ("fraction".to_owned(), fraction.into()),
            ]))
        })
        .collect();
    t.insert("levels".into(), toml::Value::Array(rows));
    if let Some(p) = period {
        t.insert("period".into(), p.into());
    }
    input
}

/// Run the profile and compare its whole block with the library's result.
fn check_profile(levels: &[(f64, f64)], period: Option<f64>) -> Value {
    let mut input = profile_input(levels, period);
    input["projection"]["area_ratio"] = 2.5.into();
    input["projection"]["temperature_factor"] = 1.2.into();
    let text = toml::to_string(&input).unwrap();
    let (bytes, _) = cli(&text, 1, true);
    assert_eq!(cli(&text, 8, true).0, bytes);
    let json: Value = serde_json::from_slice(&bytes).unwrap();
    let p = &json["projection"];

    let t = &input["projection"];
    let data = Observations {
        times: &t["times"].clone().try_into::<Vec<f64>>().unwrap(),
        censored: &t["censored"].clone().try_into::<Vec<bool>>().unwrap(),
        voltage: &t["voltage"].clone().try_into::<Vec<f64>>().unwrap(),
    };
    let library: Vec<Level> = levels
        .iter()
        .map(|&(voltage, fraction)| Level { voltage, fraction })
        .collect();
    let profile = UseProfile {
        levels: &library,
        period,
        temperature_factor: 1.2,
        area_ratio: 2.5,
    };
    let expected = project_profile(&data, &profile, 0.1).unwrap();

    for key in ["use_voltage", "target_life"] {
        assert!(p.get(key).is_none(), "{key}");
    }
    let rows = p["levels"].as_array().unwrap();
    assert_eq!(rows.len(), levels.len());
    for (row, &(voltage, fraction)) in rows.iter().zip(levels) {
        bits(&row["voltage"], voltage);
        bits(&row["fraction"], fraction);
    }
    match period {
        Some(period) => bits(&p["period"], period),
        None => assert!(p.get("period").is_none()),
    }
    bits(&p["area_ratio"], 2.5);
    bits(&p["target_fraction"], 0.1);
    bits(&p["temperature_factor"]["value"], 1.2);
    let laws = p["laws"].as_array().unwrap();
    assert_eq!(laws.len(), Law::ALL.len());
    for (row, l) in laws.iter().zip(&expected.laws) {
        assert_eq!(row["law"], law_id(l.law));
        assert!(row.get("max_voltage").is_none());
        let fit = &row["fit"];
        assert_eq!(fit["n"], l.fit.n);
        assert_eq!(fit["failures"], l.fit.failures);
        assert_eq!(fit["levels"], l.fit.levels);
        bits(&fit["beta"], l.fit.beta);
        bits(&fit["slope"], l.fit.slope);
        bits(&fit["intercept"], l.fit.intercept);
        bits(&fit["log_likelihood"], l.fit.log_likelihood);
        bits(&row["delta_aic"], l.delta_aic);
        assert_eq!(row["candidate"], l.candidate);
        bits(&row["effective_scale"], l.effective_scale);
        bits(&row["life"], l.life);
        bits(&row["interval_95"]["lower"], l.interval.lower);
        bits(&row["interval_95"]["upper"], l.interval.upper);
        bits(&row["life_over_longest"], l.life_over_longest);
        match l.period_average_bound {
            Some(b) => bits(&row["period_average_bound"], b),
            None => assert!(row.get("period_average_bound").is_none()),
        }
    }
    let x = &p["extrapolation"];
    let e = expected.extrapolation;
    bits(&x["highest_over_highest"], e.highest_over_highest);
    bits(&x["lowest_over_lowest"], e.lowest_over_lowest);
    bits(&x["longest_observed"], e.longest_observed);
    bits(&x["fraction_at_test_area"], e.fraction_at_test_area);
    bits(&x["lowest_observed_fraction"], e.lowest_observed_fraction);
    bits(&x["fraction_over_lowest"], e.fraction_over_lowest);
    let s = &p["statement"];
    match expected.statement {
        Statement::Agree {
            law,
            life,
            low,
            high,
        } => {
            assert_eq!(s["kind"], "agree");
            assert_eq!(s["law"], law_id(law));
            bits(&s["life"], life);
            bits(&s["low"], low);
            bits(&s["high"], high);
        }
        Statement::Disagree { lives, ratio } => {
            assert_eq!(s["kind"], "disagree");
            bits(&s["ratio"], ratio);
            let rows = s["lives"].as_array().unwrap();
            assert_eq!(rows.len(), lives.len());
            for (row, (law, life)) in rows.iter().zip(lives) {
                assert_eq!(row["law"], law_id(law));
                bits(&row["life"], life);
            }
        }
    }
    p.clone()
}

#[test]
fn multi_level_profiles_match_the_library() {
    for levels in [
        &[(3.0, 0.25), (0.0, 0.75)][..],
        // An inactive 5 V level must not enter the extrapolation ratios.
        &[(3.2, 0.1), (2.8, 0.6), (5.0, 0.0), (0.0, 0.3)][..],
        // Far below the data, where the laws disagree.
        &[(1.0, 0.5), (0.9, 0.5)][..],
    ] {
        for period in [None, Some(1e-3)] {
            check_profile(levels, period);
        }
    }
    let p = check_profile(&[(3.2, 0.5), (2.8, 0.5), (5.0, 0.0)], None);
    bits(&p["extrapolation"]["highest_over_highest"], 3.2 / 3.1);
    bits(&p["extrapolation"]["lowest_over_lowest"], 2.8 / 2.9);
}

fn summary(input: &toml::Table) -> Value {
    let text = toml::to_string(input).unwrap();
    let json: Value = serde_json::from_slice(&cli(&text, 1, true).0).unwrap();
    json["projection"].clone()
}

#[test]
fn one_level_is_the_scalar_projection_bit_for_bit() {
    for voltage in [3.0, 1.0] {
        let mut input = example_table();
        input["projection"]["use_voltage"] = voltage.into();
        let scalar = summary(&input);
        let profile = summary(&profile_input(&[(voltage, 1.0)], Some(0.5)));
        for i in 0..Law::ALL.len() {
            let (a, b) = (&scalar["laws"][i], &profile["laws"][i]);
            bits(&b["life"], a["life"].as_f64().unwrap());
            for end in ["lower", "upper"] {
                bits(
                    &b["interval_95"][end],
                    a["interval_95"][end].as_f64().unwrap(),
                );
            }
            // Computed zero: reported, not omitted.
            bits(&b["period_average_bound"], 0.0);
        }
        assert_eq!(scalar["statement"], profile["statement"]);
    }
}

#[test]
fn on_off_duty_scales_life_and_bounds_the_partial_cycle() {
    let scalar = summary(&example_table());
    let period = 0.01;
    for duty in [1e-3, 0.25, 0.6, 0.999] {
        let p = summary(&profile_input(
            &[(3.0, duty), (0.0, 1.0 - duty)],
            Some(period),
        ));
        for i in 0..Law::ALL.len() {
            let life = p["laws"][i]["life"].as_f64().unwrap();
            let want = scalar["laws"][i]["life"].as_f64().unwrap() / duty;
            assert!((life / want - 1.0).abs() <= 1e-12, "{life} {want}");
            let bound = p["laws"][i]["period_average_bound"].as_f64().unwrap();
            let want = (1.0 - duty) * period / life;
            assert!((bound / want - 1.0).abs() <= 1e-12, "{bound} {want}");
        }
    }
}

#[test]
fn target_life_is_validated_but_unused_by_a_profile() {
    let mut input = profile_input(&[(3.0, 0.25), (0.0, 0.75)], Some(0.01));
    let without = summary(&input);
    input["projection"]
        .as_table_mut()
        .unwrap()
        .insert("target_life".into(), 123.0.into());
    assert_eq!(summary(&input), without);
    input["projection"]["target_life"] = (-1.0).into();
    refused(&input, "projection.target_life");
}

#[test]
fn invalid_profiles_and_selectors_are_refused() {
    let good = [(3.0, 0.25), (0.0, 0.75)];
    let selector = "exactly one of projection.use_voltage and projection.levels";

    let mut both = profile_input(&good, None);
    both["projection"]
        .as_table_mut()
        .unwrap()
        .insert("use_voltage".into(), 3.0.into());
    refused(&both, selector);
    let mut neither = example_table();
    neither["projection"]
        .as_table_mut()
        .unwrap()
        .remove("use_voltage");
    refused(&neither, selector);
    let mut scalar_period = example_table();
    scalar_period["projection"]
        .as_table_mut()
        .unwrap()
        .insert("period".into(), 1.0.into());
    refused(&scalar_period, "projection.period needs projection.levels");
    let mut no_target = example_table();
    no_target["projection"]
        .as_table_mut()
        .unwrap()
        .remove("target_life");
    refused(&no_target, "projection.target_life is required");

    refused(
        &profile_input(&[], None),
        "projection.levels must not be empty",
    );
    for v in [-1.0, f64::INFINITY, f64::NAN] {
        refused(
            &profile_input(&[(3.0, 1.0), (v, 0.0)], None),
            "projection.levels[1].voltage",
        );
        refused(
            &profile_input(&[(3.0, 1.0), (0.0, v)], None),
            "projection.levels[1].fraction",
        );
    }
    for f in [0.74, 0.76, 0.75 + 1e-8] {
        refused(&profile_input(&[(3.0, 0.25), (0.0, f)], None), "sum to 1");
    }
    summary(&profile_input(&[(3.0, 0.25), (0.0, 0.75 + 1e-10)], None));
    for levels in [&[(0.0, 1.0)][..], &[(0.0, 1.0), (3.0, 0.0)][..]] {
        refused(&profile_input(levels, None), "positive voltage");
    }
    for p in [0.0, -1.0, f64::INFINITY, f64::NAN] {
        refused(&profile_input(&good, Some(p)), "projection.period");
    }
    let mut unknown = profile_input(&good, None);
    unknown["projection"]["levels"][0]
        .as_table_mut()
        .unwrap()
        .insert("duty".into(), 1.0.into());
    refused(&unknown, "duty");
    // The common checks still apply to a profile.
    let mut input = profile_input(&good, None);
    input["projection"]["target_fraction"] = 1.0.into();
    refused(&input, "projection.target_fraction");
}

#[test]
fn profile_overflow_names_the_field() {
    let levels = [(3.0, 0.25), (0.0, 0.75)];
    for (factor, field) in [(1.5e307, "interval_95.upper"), (1e308, "life")] {
        let mut input = profile_input(&levels, None);
        input["projection"]["temperature_factor"] = factor.into();
        refused(&input, &format!("non-finite {field}"));
    }
    let mut input = profile_input(&levels, Some(1e308));
    input["projection"]["temperature_factor"] = 1e-10.into();
    refused(&input, "non-finite period_average_bound");
    // Long observations far below the tested voltage, with a small factor:
    // the life is finite but the scale before the factor is not.
    let mut input = profile_input(&[(1.0, 1.0)], None);
    for t in input["projection"]["times"].as_array_mut().unwrap() {
        *t = (t.as_float().unwrap() * 1e300).into();
    }
    input["projection"]["temperature_factor"] = 1e-300.into();
    refused(&input, "non-finite effective_scale");
}

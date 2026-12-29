//! End-to-end checks of the M11 projection report against the library.

use std::fs;
use std::process::Command;

use frenkel::comparison::Law;
use frenkel::stats::projection::{
    project, MaxVoltage, NoLimit, Observations, Statement, Target, UseCondition, Z_95,
};
use frenkel::stats::projection_profile::{max_profile_voltage, project_profile, Level, UseProfile};
use frenkel::stats::projection_uncertainty::{project_with_uncertainty, Declared};
use frenkel::stats::uncertainty::{Alternative, Scale, INDEPENDENCE};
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
    let declared = t
        .get("uncertainty")
        .and_then(|u| u.get("temperature_factor"));
    let exact = declared.is_none_or(|d| {
        d.get("alternatives").is_none() && d.get("sigma").is_none_or(|s| s.as_float() == Some(0.0))
    });
    assert_eq!(factor["treated_exact"], exact);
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

/// The library declaration of the `[projection.uncertainty]` of `input`,
/// compared field by field with the report `p`.
fn check_uncertainty(input: &toml::Table, p: &Value) {
    let t = &input["projection"];
    let number = |key: &str| t[key].as_float().unwrap();
    let data = Observations {
        times: &t["times"].clone().try_into::<Vec<f64>>().unwrap(),
        censored: &t["censored"].clone().try_into::<Vec<bool>>().unwrap(),
        voltage: &t["voltage"].clone().try_into::<Vec<f64>>().unwrap(),
    };
    let declared = |key: &str| {
        let d = t["uncertainty"].get(key);
        let sigma = d.and_then(|d| d.get("sigma")).and_then(|v| v.as_float());
        let alternatives: Vec<Alternative<'_>> = d
            .and_then(|d| d.get("alternatives"))
            .and_then(|a| a.as_array())
            .into_iter()
            .flatten()
            .map(|a| Alternative {
                value: a["value"].as_float().unwrap(),
                citation: a["source"].as_str().unwrap(),
            })
            .collect();
        (sigma, alternatives)
    };
    let (tau_sigma, tau) = declared("temperature_factor");
    let (fraction_sigma, fraction) = declared("target_fraction");
    let expected = project_with_uncertainty(
        &data,
        &UseCondition {
            voltage: number("use_voltage"),
            area_ratio: number("area_ratio"),
            temperature_factor: number("temperature_factor"),
        },
        &Target {
            fraction: number("target_fraction"),
            life: number("target_life"),
        },
        &Declared {
            temperature_factor_sigma: tau_sigma,
            temperature_factor_alternatives: &tau,
            fraction_sigma,
            fraction_alternatives: &fraction,
        },
    )
    .unwrap();
    assert_eq!(p["independence"], INDEPENDENCE);
    let rows = p["laws"].as_array().unwrap();
    assert_eq!(rows.len(), expected.laws.len());
    for (row, l) in rows.iter().zip(&expected.laws) {
        bits(&row["interval_95"]["lower"], l.fit_interval.lower);
        bits(&row["interval_95"]["upper"], l.fit_interval.upper);
        match l.parameter_interval {
            Some(i) => {
                bits(&row["parameter_interval"]["lower"], i.lower);
                bits(&row["parameter_interval"]["upper"], i.upper);
            }
            None => assert!(row.get("parameter_interval").is_none()),
        }
        bits(
            &row["combined_interval"]["lower"],
            l.combined_interval.lower,
        );
        bits(
            &row["combined_interval"]["upper"],
            l.combined_interval.upper,
        );
        let u = &l.propagation;
        assert_eq!(
            row.get("dominant_input").and_then(Value::as_str),
            u.dominant
        );
        assert_eq!(row["treated_exact"], json!(u.treated_exact()));
        assert_eq!(row["first_order_adequate"], u.first_order_adequate());
        let inputs = row["inputs"].as_array().unwrap();
        assert_eq!(inputs.len(), u.inputs.len());
        for (got, r) in inputs.iter().zip(&u.inputs) {
            assert_eq!(got["name"], r.name);
            assert_eq!(got["status"], r.status.label());
            let scale = match r.scale {
                Scale::Log => "log",
                Scale::Linear => "linear",
            };
            assert_eq!(got["scale"], scale);
            bits(&got["sensitivity"], r.sensitivity);
            bits(&got["variance"], r.variance);
            bits(&got["curvature_ratio"], r.curvature_ratio);
        }
        let ranges = row["alternatives"].as_array().unwrap();
        assert_eq!(ranges.len(), u.spreads.len());
        for (got, s) in ranges.iter().zip(&u.spreads) {
            assert_eq!(got["input"], s.input);
            for (end, (life, a)) in [("low", s.low), ("high", s.high)] {
                bits(&got[end]["life"], life);
                bits(&got[end]["value"], a.value);
                assert_eq!(got[end]["source"], a.citation);
            }
        }
    }
}

/// The example with `declaration` as its `[projection.uncertainty]`.
fn declaring(declaration: &str) -> toml::Table {
    let mut input: toml::Table = toml::from_str(EXAMPLE).unwrap();
    input["projection"].as_table_mut().unwrap().insert(
        "uncertainty".into(),
        toml::from_str::<toml::Table>(declaration).unwrap().into(),
    );
    input
}

const TAU_ALTERNATIVES: &str = "temperature_factor.alternatives = [\
    { value = 0.8, source = \"key-a\" }, { value = 1.5, source = \"key-b\" }]\n";
const FRACTION_ALTERNATIVES: &str =
    "target_fraction.alternatives = [{ value = 0.01, source = \"key-c\" }]\n";

#[test]
fn declared_uncertainty_matches_the_library() {
    for declaration in [
        "temperature_factor.sigma = 0.2\ntarget_fraction.sigma = 0.01\n".to_owned(),
        format!("temperature_factor.sigma = 0.2\n{TAU_ALTERNATIVES}{FRACTION_ALTERNATIVES}"),
        format!("{TAU_ALTERNATIVES}{FRACTION_ALTERNATIVES}"),
        "temperature_factor.sigma = 0.0\n".to_owned(),
        "target_fraction.sigma = 0.02\n".to_owned(),
    ] {
        let input = declaring(&declaration);
        check_uncertainty(&input, &projection(&input));
    }
}

#[test]
fn without_a_positive_sigma_the_combined_interval_is_the_fit_interval() {
    let plain = projection(&toml::from_str(EXAMPLE).unwrap());
    assert!(plain.get("independence").is_none());
    assert!(plain["laws"][0].get("combined_interval").is_none());
    for (declaration, exact) in [
        (TAU_ALTERNATIVES, false),
        ("temperature_factor.sigma = 0.0\n", true),
    ] {
        let p = projection(&declaring(declaration));
        assert_eq!(p["temperature_factor"]["treated_exact"], exact);
        for (row, before) in p["laws"]
            .as_array()
            .unwrap()
            .iter()
            .zip(plain["laws"].as_array().unwrap())
        {
            assert!(row.get("parameter_interval").is_none());
            for end in ["lower", "upper"] {
                let fit = before["interval_95"][end].as_f64().unwrap();
                bits(&row["interval_95"][end], fit);
                bits(&row["combined_interval"][end], fit);
            }
        }
        assert_eq!(p["statement"], plain["statement"]);
    }
}

#[test]
fn invalid_declarations_name_the_key() {
    refused(&declaring(""), "projection.uncertainty");
    for name in ["temperature_factor", "target_fraction"] {
        let key = format!("projection.uncertainty.{name}");
        refused(&declaring(&format!("[{name}]\n")), &key);
        for sigma in ["-0.1", "inf", "nan"] {
            let text = format!("{name}.sigma = {sigma}\n");
            refused(&declaring(&text), &format!("{key}.sigma"));
        }
        refused(
            &declaring(&format!("{name}.alternatives = []\n")),
            &format!("{key}.alternatives"),
        );
        for entry in [
            "{ source = \"k\" }",
            "{ value = 0.5 }",
            "{ value = 0.5, source = \" \" }",
            "{ value = 0.0, source = \"k\" }",
            "{ value = -1.0, source = \"k\" }",
            "{ value = inf, source = \"k\" }",
            "{ value = nan, source = \"k\" }",
        ] {
            refused(
                &declaring(&format!("{name}.alternatives = [{entry}]\n")),
                &format!("{key}.alternatives[0]"),
            );
        }
    }
    refused(
        &declaring("target_fraction.alternatives = [{ value = 1.0, source = \"k\" }]\n"),
        "projection.uncertainty.target_fraction.alternatives[0].value",
    );
}

#[test]
fn temperature_uncertainty_depends_on_relative_scale() {
    for factor in [1.0, 1e-200, 1e200] {
        for relative_sigma in [0.1_f64, 0.5] {
            let mut input = declaring(&format!(
                "temperature_factor.sigma = {:e}",
                factor * relative_sigma
            ));
            input["projection"]["temperature_factor"] = factor.into();
            let p = projection(&input);
            for row in p["laws"].as_array().unwrap() {
                let tau = &row["inputs"][0];
                assert_eq!(tau["name"], "temperature factor");
                let variance = tau["variance"].as_f64().unwrap();
                let curvature = tau["curvature_ratio"].as_f64().unwrap();
                assert!((variance - relative_sigma.powi(2)).abs() < 1e-9, "{tau}");
                assert!((curvature - relative_sigma).abs() < 1e-6, "{tau}");
                assert_eq!(row["first_order_adequate"], relative_sigma < 0.2);
                assert_eq!(row["dominant_input"], "temperature factor");

                let life = row["life"].as_f64().unwrap();
                let interval = &row["parameter_interval"];
                let lower = interval["lower"].as_f64().unwrap() / life;
                let upper = interval["upper"].as_f64().unwrap() / life;
                let half_width = Z_95 * relative_sigma;
                assert!((lower - (-half_width).exp()).abs() < 1e-9, "{interval}");
                assert!((upper - half_width.exp()).abs() < 1e-9, "{interval}");
                assert!(
                    row["combined_interval"]["upper"].as_f64().unwrap()
                        > row["interval_95"]["upper"].as_f64().unwrap()
                );
            }
        }
    }
}

#[test]
fn a_large_temperature_factor_does_not_hide_an_overflowing_interval() {
    let mut input = declaring("temperature_factor.sigma = 1.5e202\n");
    input["projection"]["temperature_factor"] = 1e200.into();
    refused(&input, "non-finite parameter_interval.upper");
}

#[test]
fn a_declaration_that_overflows_or_leaves_the_domain_writes_no_report() {
    for (declaration, message) in [
        // An interval overflows; the variance itself overflows.
        ("temperature_factor.sigma = 1e3\n", "parameter_interval"),
        ("temperature_factor.sigma = 1e308\n", "parameter_interval"),
        // The finite-difference step follows sigma out of (0, 1).
        ("target_fraction.sigma = 1e300\n", "projection.uncertainty"),
        ("target_fraction.sigma = 100.0\n", "projection.uncertainty"),
        (
            "temperature_factor.alternatives = [{ value = 1e308, source = \"k\" }]\n",
            "projection.uncertainty",
        ),
    ] {
        refused(&declaring(declaration), message);
    }
}

/// The example with every time multiplied by `scale`.
fn scaled_times(declaration: &str, scale: f64, factor: f64) -> toml::Table {
    let mut input = declaring(declaration);
    for t in input["projection"]["times"].as_array_mut().unwrap() {
        *t = (t.as_float().unwrap() * scale).into();
    }
    input["projection"]["temperature_factor"] = factor.into();
    input
}

#[test]
fn a_life_too_small_to_perturb_keeps_the_temperature_uncertainty() {
    // Lives near 2e-322: scaled by the finite-difference step they round to
    // the same number, yet the sensitivity to the factor is still 1.
    let input = scaled_times("temperature_factor.sigma = 1e-201\n", 1e-122, 1e-200);
    for row in projection(&input)["laws"].as_array().unwrap() {
        let tau = &row["inputs"][0];
        assert_eq!(tau["sensitivity"], 1.0);
        assert!((tau["variance"].as_f64().unwrap() - 0.01).abs() < 1e-12);
        assert!(row.get("parameter_interval").is_some());
    }
    for (sigma, scale, factor) in [
        ("1e100", 1e-122, 1e-200),
        // Here the perturbed factor itself rounds back.
        ("1e-316", 1.0, 1e-322),
    ] {
        let declaration = format!("temperature_factor.sigma = {sigma}\n");
        refused(
            &scaled_times(&declaration, scale, factor),
            "parameter_interval",
        );
    }
}

#[test]
fn only_the_final_bounds_have_to_be_representable() {
    // exp(±z·363) overflows before it is scaled by the life.
    let mut wide = declaring("temperature_factor.sigma = 3.63\n");
    wide["projection"]["temperature_factor"] = 0.01.into();
    // The factor times the area and voltage terms overflows before the
    // fraction is applied.
    let mut large = declaring("temperature_factor.sigma = 0.0\n");
    large["projection"]["temperature_factor"] = 4e307.into();
    // The ratio of the fit bounds overflows.
    let mut far = declaring("temperature_factor.sigma = 0.01\n");
    let p = far["projection"].as_table_mut().unwrap();
    let times: Vec<f64> = [1.0, 2.0, 3.0, 4.0].repeat(3);
    let voltage: Vec<f64> = [2.9, 3.0, 3.1].iter().flat_map(|&v| [v; 4]).collect();
    p.insert("times".into(), times.into());
    p.insert("censored".into(), vec![false; 12].into());
    p.insert("voltage".into(), voltage.into());
    p.insert("use_voltage".into(), 150.0.into());

    for input in [wide, large, far] {
        for row in projection(&input)["laws"].as_array().unwrap() {
            for name in ["combined_interval", "parameter_interval"] {
                let Some(interval) = row.get(name) else {
                    continue;
                };
                for end in ["lower", "upper"] {
                    let v = interval[end].as_f64().unwrap();
                    assert!(v.is_finite() && v > 0.0, "{name}.{end}: {v}");
                }
            }
        }
    }
}

#[test]
fn the_fraction_sensitivity_is_accurate_next_to_one() {
    // At the second value a step relative to F leaves (0, 1) behind.
    for fraction in [0.998_f64, 0.998_003_992_015_967_9] {
        let mut input =
            declaring("temperature_factor.sigma = 0.0003\ntarget_fraction.sigma = 1e-5\n");
        input["projection"]["target_fraction"] = fraction.into();
        for row in projection(&input)["laws"].as_array().unwrap() {
            let beta = row["fit"]["beta"].as_f64().unwrap();
            let expected = 1.0 / (beta * (1.0 - fraction) * -(-fraction).ln_1p());
            let got = &row["inputs"][1];
            assert_eq!(got["name"], "fraction");
            let sensitivity = got["sensitivity"].as_f64().unwrap();
            assert!((sensitivity / expected - 1.0).abs() < 1e-12, "{got}");
            let variance = got["variance"].as_f64().unwrap();
            assert!((variance / (expected * 1e-5).powi(2) - 1.0).abs() < 1e-12);
            let dominant = if variance > row["inputs"][0]["variance"].as_f64().unwrap() {
                "fraction"
            } else {
                "temperature factor"
            };
            assert_eq!(row["dominant_input"], dominant);
        }
    }
}

#[test]
fn an_alternative_fraction_whose_hazard_per_area_underflows_has_a_life() {
    let declaration = "target_fraction.alternatives = [{ value = 1e-320, source = \"k\" }]\n";
    let unit = projection(&declaring(declaration));
    let mut input = declaring(declaration);
    input["projection"]["area_ratio"] = 1e4.into();
    let large = projection(&input);
    for (row, at_unit) in large["laws"]
        .as_array()
        .unwrap()
        .iter()
        .zip(unit["laws"].as_array().unwrap())
    {
        let beta = row["fit"]["beta"].as_f64().unwrap();
        let life = row["alternatives"][0]["low"]["life"].as_f64().unwrap();
        let reference = at_unit["alternatives"][0]["low"]["life"].as_f64().unwrap();
        let expected = reference * 1e4_f64.powf(-1.0 / beta);
        assert!((life / expected - 1.0).abs() < 1e-9, "{row}");
    }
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

/// Run the profile with a target and compare the solve fields with the
/// library's, and the rest of the block with the run without a target.
/// Returns the four `max_voltage` objects.
fn check_solve(data: &toml::Table, levels: &[(f64, f64)], target_life: f64) -> Vec<Value> {
    let mut input = profile_input(levels, Some(1e-3));
    let t = input["projection"].as_table_mut().unwrap();
    for key in ["times", "censored", "voltage"] {
        t.insert(key.into(), data["projection"][key].clone());
    }
    t.insert("area_ratio".into(), 2.5.into());
    t.insert("temperature_factor".into(), 1.2.into());
    let mut without = summary(&input);
    input["projection"]
        .as_table_mut()
        .unwrap()
        .insert("target_life".into(), target_life.into());
    let text = toml::to_string(&input).unwrap();
    let (bytes, _) = cli(&text, 1, true);
    for threads in [2, 8] {
        assert_eq!(cli(&text, threads, true).0, bytes, "{threads}");
    }
    let json: Value = serde_json::from_slice(&bytes).unwrap();
    let mut p = json["projection"].clone();

    let t = &input["projection"];
    let observations = Observations {
        times: &t["times"].clone().try_into::<Vec<f64>>().unwrap(),
        censored: &t["censored"].clone().try_into::<Vec<bool>>().unwrap(),
        voltage: &t["voltage"].clone().try_into::<Vec<f64>>().unwrap(),
    };
    let library: Vec<Level> = levels
        .iter()
        .map(|&(voltage, fraction)| Level { voltage, fraction })
        .collect();
    let expected = max_profile_voltage(
        &observations,
        &UseProfile {
            levels: &library,
            period: Some(1e-3),
            temperature_factor: 1.2,
            area_ratio: 2.5,
        },
        &Target {
            fraction: 0.1,
            life: target_life,
        },
    )
    .unwrap();
    let peak = levels
        .iter()
        .filter(|(v, f)| *v > 0.0 && *f > 0.0)
        .map(|l| l.0)
        .fold(0.0, f64::max);

    bits(&p["target_life"], target_life);
    p.as_object_mut().unwrap().remove("target_life").unwrap();
    let mut solved = Vec::new();
    for (row, l) in p["laws"].as_array_mut().unwrap().iter_mut().zip(&expected) {
        assert_eq!(row["law"], law_id(l.law));
        assert_eq!(row["candidate"], l.candidate);
        let got = row.as_object_mut().unwrap().remove("max_voltage").unwrap();
        match l.max_voltage {
            MaxVoltage::Limit(v) => {
                assert_eq!(got.as_object().unwrap().len(), 2, "{got}");
                bits(&got["limit"], v);
                bits(&got["scale"], v / peak);
                assert!(v / peak > 0.0);
            }
            MaxVoltage::NoLimit(reason) => {
                let id = match reason {
                    NoLimit::BracketTop => "bracket_top",
                    NoLimit::BracketBottom => "bracket_bottom",
                    NoLimit::NotDecreasing => "not_decreasing",
                };
                assert_eq!(got, serde_json::json!({ "no_limit": id }));
            }
        }
        solved.push(got);
    }
    assert_eq!(solved.len(), Law::ALL.len());
    // Nothing else moves, and without a target there are no solve fields.
    assert!(without.get("target_life").is_none());
    for row in without["laws"].as_array_mut().unwrap() {
        assert!(row.get("max_voltage").is_none());
    }
    assert_eq!(p, without);
    solved
}

#[test]
fn a_profile_target_gives_the_library_voltage_limits() {
    // The 5 V row has no duty, so the multiplier is over 3.2 V.
    let levels = [(3.2, 0.1), (2.8, 0.6), (5.0, 0.0), (0.0, 0.3)];
    let data = example_table();
    for solved in check_solve(&data, &levels, 1.0) {
        assert!(solved.get("limit").is_some(), "{solved}");
    }
    for (life, reason) in [(1e-30, "bracket_top"), (1e30, "bracket_bottom")] {
        for solved in check_solve(&data, &levels, life) {
            assert_eq!(solved["no_limit"], reason);
        }
    }
    // Times that grow with voltage.
    let mut rising = example_table();
    rising["projection"]["voltage"]
        .as_array_mut()
        .unwrap()
        .reverse();
    for solved in check_solve(&rising, &levels, 1.0) {
        assert_eq!(solved["no_limit"], "not_decreasing");
    }
    let mut input = profile_input(&levels, None);
    input["projection"]
        .as_table_mut()
        .unwrap()
        .insert("target_life".into(), (-1.0).into());
    refused(&input, "projection.target_life");
}

#[test]
fn one_level_has_the_scalar_voltage_limit() {
    for life in [0.1, 1e-30, 1e30] {
        let solved = check_solve(&example_table(), &[(3.0, 1.0)], life);
        // `check_solve` uses these factors.
        let mut input = example_table();
        input["projection"]["target_life"] = life.into();
        input["projection"]["area_ratio"] = 2.5.into();
        input["projection"]["temperature_factor"] = 1.2.into();
        let matched = summary(&input);
        for (row, got) in matched["laws"].as_array().unwrap().iter().zip(&solved) {
            let want = &row["max_voltage"];
            match want["limit"].as_f64() {
                Some(v) => assert!((got["limit"].as_f64().unwrap() - v).abs() <= 2e-12),
                None => assert_eq!(got["no_limit"], want["no_limit"]),
            }
        }
    }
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

/// A profile input with these uncensored observations and unit factors.
fn far_from_data(times: &[f64], voltage: &[f64], levels: &[(f64, f64)]) -> toml::Table {
    let mut input = profile_input(levels, None);
    let t = input["projection"].as_table_mut().unwrap();
    t.insert("times".into(), times.to_vec().into());
    t.insert("voltage".into(), voltage.to_vec().into());
    t.insert("censored".into(), vec![false; times.len()].into());
    input
}

#[test]
fn tiny_voltage_scales_respect_the_solved_peak() {
    fn one_over_e(report: &Value) -> &Value {
        report["laws"]
            .as_array()
            .unwrap()
            .iter()
            .find(|row| row["law"] == "one_over_e")
            .unwrap()
    }
    let profile = |peak, low| {
        far_from_data(
            &[4.0, 1.0, 3.8],
            &[1e-100, 1e-80, 1e-60],
            &[(peak, 0.5), (low, 0.5)],
        )
    };
    // Set the target to the forward life at the lower bracket endpoint.
    let limit = 2.5e-101;
    let life = one_over_e(&summary(&profile(limit, 0.0)))["life"]
        .as_f64()
        .unwrap();
    let with_target = |peak| {
        let mut input = profile(peak, 1e-60);
        // The forward report succeeds even when the solve cannot report a scale.
        summary(&input);
        input["projection"]
            .as_table_mut()
            .unwrap()
            .insert("target_life".into(), life.into());
        input
    };
    refused(&with_target(1e240), "max_voltage.scale rounds to zero");
    let smallest = 0.0_f64.next_up();
    let exact_peak = limit / smallest;
    for peak in [8e222, 3e222, exact_peak.next_up().next_up()] {
        refused(
            &with_target(peak),
            "max_voltage.scale rounds the peak above the solved limit",
        );
    }

    // The smallest positive multiplier is usable when it reproduces the limit.
    let solved = summary(&with_target(exact_peak));
    let max = &one_over_e(&solved)["max_voltage"];
    bits(&max["scale"], smallest);
    bits(&max["limit"], limit);
    let scale = max["scale"].as_f64().unwrap();
    let applied = summary(&profile(exact_peak * scale, 1e-60 * scale));
    bits(&one_over_e(&applied)["life"], life);

    // One floating-point step above this limit is within relative roundoff.
    let nearby = summary(&with_target(exact_peak.next_up()));
    bits(&one_over_e(&nearby)["max_voltage"]["scale"], smallest);
}

#[test]
fn overflowing_voltage_scale_names_the_field() {
    let mut input = far_from_data(
        &[1.0, 1.1, 8.0, 8.8, 0.5, 0.55],
        &[1e-155, 1e-155, 1e-70, 1e-70, 100.0, 100.0],
        &[(1e-308, 1.0)],
    );
    summary(&input);
    input["projection"]
        .as_table_mut()
        .unwrap()
        .insert("target_life".into(), 0.2.into());
    refused(&input, "non-finite max_voltage.scale");
}

#[test]
fn a_profile_refuses_declared_uncertainty() {
    let mut input = profile_input(&[(3.0, 0.25), (0.0, 0.75)], None);
    let declared = declaring("temperature_factor.sigma = 0.2\n");
    input["projection"].as_table_mut().unwrap().insert(
        "uncertainty".into(),
        declared["projection"]["uncertainty"].clone(),
    );
    refused(
        &input,
        "projection.uncertainty needs projection.use_voltage",
    );
}

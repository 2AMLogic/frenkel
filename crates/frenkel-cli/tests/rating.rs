//! End-to-end checks of `[rating]` (#877): the binary's `summary.json`
//! against `frenkel::rating` and `frenkel::rating_uncertainty`, bit for bit.

use std::fs;
use std::process::Command;

use frenkel::comparison::{self, Law};
use frenkel::parameter::Source;
use frenkel::rating::{rate, Limit, NoLimit, Rating, Reference, Request};
use frenkel::rating_uncertainty::{rate_with_uncertainty, Declared, LawBias};
use frenkel::stats::uncertainty::Alternative;
use frenkel::stress::schedule::{Schedule, Segment, Terminal};
use frenkel_cli::run::run_text;
use frenkel_cli::CliError;
use serde_json::Value;

const EXAMPLE: &str = include_str!("../../../examples/rating.toml");
const TEN_YEARS: f64 = 315_576_000.0;

fn input(segments: &str, extra: &str) -> String {
    format!(
        "schema_version = 1\n\
         [rating]\nbeta = 1.5\narea = 1.0e-12\nfraction = 1.0e-4\nsegments = {segments}\n\
         [rating.reference]\nvoltage = 3.5\ntime = 1000.0\narea = 1.0e-12\nfraction = 0.5\n\
         {extra}"
    )
}

fn held(voltage: f64, duration: f64) -> (String, Schedule) {
    (
        format!("[{{ duration = {duration:e}, start = {voltage:e} }}]"),
        schedule(&[(duration, voltage, voltage)]),
    )
}

/// A budget built independently of the CLI schema: `(duration, start, end)`.
fn schedule(segments: &[(f64, f64, f64)]) -> Schedule {
    let segments = segments
        .iter()
        .map(|&(d, start, end)| {
            Segment::new(d, [Terminal::Driven { start, end }, Terminal::held(0.0)])
        })
        .collect::<Vec<_>>();
    Schedule::new(segments).unwrap()
}

fn request(schedule: &Schedule) -> Request<'_> {
    Request {
        oxide_thickness: comparison::OXIDE_THICKNESS.value(),
        temperature: comparison::TEMPERATURE.value(),
        area: 1.0e-12,
        fraction: 1.0e-4,
        beta: 1.5,
        schedule,
        reference: Reference {
            voltage: 3.5,
            time: 1000.0,
            area: 1.0e-12,
            fraction: 0.5,
            source: Source::Assumed,
        },
    }
}

/// Runs the binary; the summary, or the error text. A failed run must not
/// leave a `summary.json`.
fn binary(name: &str, text: &str) -> Result<Value, String> {
    let dir = std::env::temp_dir().join(format!("frenkel-rating-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let toml = dir.join("input.toml");
    fs::write(&toml, text).unwrap();
    let out = dir.join("out");
    let run = Command::new(env!("CARGO_BIN_EXE_frenkel-cli"))
        .arg("run")
        .arg(&toml)
        .arg("-o")
        .arg(&out)
        .output()
        .unwrap();
    let result = if run.status.success() {
        let json = fs::read_to_string(out.join("summary.json")).unwrap();
        Ok(serde_json::from_str(&json).unwrap())
    } else {
        assert!(!out.join("summary.json").exists(), "{name}");
        Err(String::from_utf8_lossy(&run.stderr).into_owned())
    };
    let _ = fs::remove_dir_all(&dir);
    result
}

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

fn reason(n: NoLimit) -> &'static str {
    match n {
        NoLimit::BracketTop => "bracket_top",
        NoLimit::BracketBottom => "bracket_bottom",
        NoLimit::FieldLimit => "field_limit",
    }
}

fn check_rating(got: &Value, want: &Rating) {
    assert_eq!(got["law"], law_id(want.law));
    assert_eq!(got["bounds_read"], want.bounds_read);
    let flags: Vec<String> = want.out_of_range.iter().map(ToString::to_string).collect();
    assert_eq!(got["out_of_range"], serde_json::json!(flags));
    match want.limit {
        Limit::Found {
            scale,
            peak_bias,
            field,
        } => {
            bits(&got["limit"]["found"]["scale"], scale);
            bits(&got["limit"]["found"]["peak_bias"], peak_bias);
            bits(&got["limit"]["found"]["field"], field);
        }
        Limit::NoLimit(n) => assert_eq!(got["limit"]["no_limit"], reason(n)),
    }
}

#[test]
fn nominal_summaries_match_the_library_for_held_and_multi_segment_budgets() {
    let fixtures = [
        ("held", held(1.0, TEN_YEARS)),
        (
            "multi",
            (
                "[{ duration = 1.0e7, start = 1.0 }, \
                  { duration = 100.0, start = 1.0, end = 1.5 }, \
                  { repeat = 2, segments = [{ duration = 1000.0, start = 1.2, rate = 1.0e-4 }] }]"
                    .to_owned(),
                schedule(&[
                    (1.0e7, 1.0, 1.0),
                    (100.0, 1.0, 1.5),
                    (1000.0, 1.2, 1.2 + 1.0e-4 * 1000.0),
                    (1000.0, 1.2, 1.2 + 1.0e-4 * 1000.0),
                ]),
            ),
        ),
    ];
    for (name, (segments, schedule)) in fixtures {
        // The rate form is its own terminal in the library.
        let schedule = if name == "multi" {
            let mut s = schedule.segments()[..2].to_vec();
            let ramping = Segment::new(
                1000.0,
                [
                    Terminal::Ramping {
                        start: 1.2,
                        rate: 1.0e-4,
                    },
                    Terminal::held(0.0),
                ],
            );
            s.extend([ramping.clone(), ramping]);
            Schedule::new(s).unwrap()
        } else {
            schedule
        };
        let summary = binary(name, &input(&segments, "")).unwrap();
        let got = &summary["rating"];
        bits(&got["oxide_thickness"], 2.67e-9);
        bits(&got["temperature"], 413.15);
        assert_eq!(got["reference"]["source"], "assumed");
        assert!(got.get("independence").is_none());
        let want = rate(&request(&schedule)).unwrap();
        for ((got, want), law) in got["laws"]
            .as_array()
            .unwrap()
            .iter()
            .zip(&want)
            .zip(Law::ALL)
        {
            assert_eq!(want.law, law);
            assert!(want.limit.peak_bias().is_some());
            assert!(got.get("propagation").is_none());
            check_rating(got, want);
        }
    }
}

#[test]
fn a_sourced_reference_is_reported_with_its_source() {
    let (segments, _) = held(1.0, TEN_YEARS);
    let text = input(&segments, "source = \"doi:example\"\n");
    let summary = binary("sourced", &text).unwrap();
    assert_eq!(summary["rating"]["reference"]["source"], "citation");
    assert_eq!(summary["rating"]["reference"]["reference"], "doi:example");
}

#[test]
fn no_limit_rows_keep_the_library_reason_and_unused_list() {
    let mut seen = std::collections::BTreeSet::new();
    for (name, (segments, schedule)) in [
        ("top", held(1.0e-6, 1.0)),
        ("bottom", held(1.0e6, TEN_YEARS)),
        ("short", held(1.0, 1.0e-30)),
    ] {
        let extra = "[rating.uncertainty]\nexponent = { sigma = 1.0 }\n";
        let summary = binary(name, &input(&segments, extra)).unwrap();
        let declared = Declared {
            exponent_sigma: Some(1.0),
            ..Declared::default()
        };
        let want = rate_with_uncertainty(&request(&schedule), &declared).unwrap();
        for (got, want) in summary["rating"]["laws"]
            .as_array()
            .unwrap()
            .iter()
            .zip(&want.laws)
        {
            check_rating(got, &want.rating);
            assert_eq!(got["unused"], serde_json::json!(want.unused));
            if let Limit::NoLimit(n) = want.rating.limit {
                seen.insert(reason(n));
                assert_eq!(got["propagation"], Value::Null);
                assert_eq!(got["parameter_interval"], Value::Null);
            }
        }
    }
    assert_eq!(
        seen.into_iter().collect::<Vec<_>>(),
        ["bracket_bottom", "bracket_top", "field_limit"]
    );
}

fn check_uncertainty(got: &Value, want: &LawBias, sources: &[(f64, &str)]) {
    check_rating(got, &want.rating);
    assert_eq!(got["unused"], serde_json::json!(want.unused));
    match want.parameter_interval {
        Some(i) => {
            bits(&got["parameter_interval"]["lower"], i.lower);
            bits(&got["parameter_interval"]["upper"], i.upper);
        }
        None => assert_eq!(got["parameter_interval"], Value::Null),
    }
    let p = want.propagation.as_ref().unwrap();
    let g = &got["propagation"];
    bits(&g["nominal"], p.nominal);
    bits(&g["parameter_variance"], p.parameter_variance);
    assert_eq!(g["dominant"], serde_json::json!(p.dominant));
    assert_eq!(g["treated_exact"], serde_json::json!(p.treated_exact()));
    assert_eq!(g["first_order_adequate"], p.first_order_adequate());
    let inputs = g["inputs"].as_array().unwrap();
    assert_eq!(inputs.len(), p.inputs.len());
    for (g, w) in inputs.iter().zip(&p.inputs) {
        assert_eq!(g["name"], w.name);
        assert_eq!(g["status"], w.status.label());
        assert_eq!(g["scale"], "linear");
        bits(&g["sensitivity"], w.sensitivity);
        bits(&g["variance"], w.variance);
    }
    let spreads = g["alternatives"].as_array().unwrap();
    assert_eq!(spreads.len(), p.spreads.len());
    for (g, w) in spreads.iter().zip(&p.spreads) {
        assert_eq!(g["input"], w.input);
        for (end, (rated, alternative)) in [("low", w.low), ("high", w.high)] {
            bits(&g[end]["rated_bias"], rated);
            bits(&g[end]["value"], alternative.value);
            let source = sources.iter().find(|s| s.0 == alternative.value).unwrap().1;
            assert_eq!(g[end]["source"], source);
        }
    }
}

fn alternatives(values: &[f64]) -> Vec<Alternative<'static>> {
    values
        .iter()
        .map(|&value| Alternative {
            value,
            citation: "test",
        })
        .collect()
}

const SOURCES: [(f64, &str); 4] = [(0.4, "a"), (0.6, "b"), (40.0, "c"), (48.0, "d")];
const FRACTIONS: &str =
    "alternatives = [{ value = 0.4, source = \"a\" }, { value = 0.6, source = \"b\" }]";
const EXPONENTS: &str =
    "alternatives = [{ value = 40.0, source = \"c\" }, { value = 48.0, source = \"d\" }]";

#[test]
fn uncertainty_matches_the_library_on_held_multi_segment_and_ramp_budgets() {
    let fraction = alternatives(&[0.4, 0.6]);
    let exponent = alternatives(&[40.0, 48.0]);
    let (segments, budget) = held(1.0, TEN_YEARS);
    let both = format!(
        "[rating.uncertainty]\nreference_fraction = {{ sigma = 0.05, {FRACTIONS} }}\n\
         exponent = {{ sigma = 1.0, {EXPONENTS} }}\n"
    );
    let alone =
        format!("[rating.uncertainty]\nreference_fraction = {{ sigma = 0.05, {FRACTIONS} }}\n");
    let fixtures = [
        ("held-both", segments, budget, both, true),
        (
            "multi-fraction",
            "[{ duration = 1.0e7, start = 1.0 }, { duration = 100.0, start = 1.5 }]".to_owned(),
            schedule(&[(1.0e7, 1.0, 1.0), (100.0, 1.5, 1.5)]),
            alone.clone(),
            false,
        ),
        (
            "ramp-fraction",
            "[{ duration = 1.0e7, start = 0.0, end = 1.0 }]".to_owned(),
            schedule(&[(1.0e7, 0.0, 1.0)]),
            alone,
            false,
        ),
    ];
    for (name, segments, budget, extra, with_exponent) in fixtures {
        let declared = Declared {
            reference_fraction_sigma: Some(0.05),
            reference_fraction_alternatives: &fraction,
            exponent_sigma: with_exponent.then_some(1.0),
            exponent_alternatives: if with_exponent { &exponent } else { &[] },
        };
        let summary = binary(name, &input(&segments, &extra)).unwrap();
        let want = rate_with_uncertainty(&request(&budget), &declared).unwrap();
        for (got, want) in summary["rating"]["laws"]
            .as_array()
            .unwrap()
            .iter()
            .zip(&want.laws)
        {
            check_uncertainty(got, want, &SOURCES);
            let unused = with_exponent && want.rating.law != Law::PowerLaw;
            assert_eq!(want.unused.is_empty(), !unused);
        }
    }
}

#[test]
fn zero_sigma_or_alternatives_only_has_no_interval() {
    let (segments, _) = held(1.0, TEN_YEARS);
    for (name, declaration) in [
        ("zero", "exponent = { sigma = 0.0 }".to_owned()),
        ("alternatives", format!("exponent = {{ {EXPONENTS} }}")),
    ] {
        let extra = format!("[rating.uncertainty]\n{declaration}\n");
        let summary = binary(name, &input(&segments, &extra)).unwrap();
        for law in summary["rating"]["laws"].as_array().unwrap() {
            assert_eq!(law["parameter_interval"], Value::Null, "{name}");
        }
    }
}

fn invalid(text: &str, needle: &str) {
    match run_text(text) {
        Err(CliError::Invalid(m)) => assert!(m.contains(needle), "{needle}: {m}"),
        other => panic!("{needle}: {other:?}"),
    }
}

#[test]
fn domain_failures_name_the_key() {
    let (segments, _) = held(1.0, TEN_YEARS);
    let base = input(&segments, "");
    for (from, key) in [
        ("beta = 1.5", "rating.beta"),
        ("area = 1.0e-12\nfraction = 1.0e-4", "rating.area"),
        ("fraction = 1.0e-4", "rating.fraction"),
        ("voltage = 3.5", "rating.reference.voltage"),
        ("time = 1000.0", "rating.reference.time"),
        ("area = 1.0e-12\nfraction = 0.5", "rating.reference.area"),
        ("fraction = 0.5", "rating.reference.fraction"),
    ] {
        let name = from.split(' ').next().unwrap();
        for value in ["0.0", "-1.0", "inf", "nan"] {
            let rest = from
                .split_once('\n')
                .map_or(String::new(), |r| format!("\n{}", r.1));
            let text = base.replacen(from, &format!("{name} = {value}{rest}"), 1);
            assert_ne!(text, base);
            invalid(&text, key);
        }
    }
    invalid(
        &base.replace("fraction = 0.5", "fraction = 1.0"),
        "rating.reference.fraction",
    );
    invalid(
        &base.replace("voltage = 3.5", "voltage = 1.0e308"),
        "rating.reference.voltage",
    );
    invalid(
        &format!("{base}source = \" \"\n"),
        "rating.reference.source",
    );
    for (budget, needle) in [
        ("[]", "rating.segments"),
        ("[{ start = 1.0 }]", "rating.segments[0].duration"),
        ("[{ duration = 1.0, start = 0.0 }]", "rating.segments"),
        ("[{ duration = -1.0, start = 1.0 }]", "rating.segments"),
        (
            "[{ duration = 1.0, start = -1.0, end = 1.0 }]",
            "rating.segments",
        ),
        (
            "[{ duration = 1.0, start = 1.0, temperature = 300.0 }]",
            "rating.segments[0].temperature",
        ),
        (
            "[{ duration = 1.0, start = { value = 1.0, uncertainty = 0.1 } }]",
            "rating.segments[0].start",
        ),
    ] {
        invalid(&input(budget, ""), needle);
    }
    for (declaration, needle) in [
        ("reference_fraction = {}", "reference_fraction needs"),
        (
            "reference_fraction = { sigma = -1.0 }",
            "reference_fraction.sigma",
        ),
        ("exponent = { sigma = inf }", "exponent.sigma"),
        ("exponent = { alternatives = [] }", "exponent.alternatives"),
        (
            "exponent = { alternatives = [{ value = 40.0, source = \" \" }] }",
            "exponent.alternatives[0]",
        ),
        (
            "reference_fraction = { alternatives = [{ value = 1.0, source = \"a\" }] }",
            "reference_fraction.alternatives[0].value",
        ),
        (
            "exponent = { alternatives = [{ value = 0.0, source = \"a\" }] }",
            "exponent.alternatives[0].value",
        ),
        (
            "exponent = { alternatives = [{ value = inf, source = \"a\" }] }",
            "exponent.alternatives[0].value",
        ),
        // Propagation overflows.
        ("reference_fraction = { sigma = 1.0e300 }", "[rating"),
    ] {
        invalid(
            &input(&segments, &format!("[rating.uncertainty]\n{declaration}\n")),
            needle,
        );
    }
}

#[test]
fn an_exponent_declaration_needs_one_held_segment() {
    for budget in [
        "[{ duration = 1.0e7, start = 0.5, end = 1.0 }]",
        "[{ duration = 1.0e7, start = 1.0 }, { duration = 1.0, start = 1.0 }]",
    ] {
        for declaration in [
            "sigma = 1.0".to_owned(),
            "sigma = 0.0".to_owned(),
            EXPONENTS.to_owned(),
        ] {
            let extra = format!("[rating.uncertainty]\nexponent = {{ {declaration} }}\n");
            invalid(&input(budget, &extra), "one held segment");
        }
    }
}

#[test]
fn top_level_uncertainty_is_refused_with_rating() {
    let low_tail = include_str!("../../../examples/low_tail_uncertainty.toml");
    let rating = input(&held(1.0, TEN_YEARS).0, "");
    let rating = rating.strip_prefix("schema_version = 1\n").unwrap();
    invalid(
        &format!("{low_tail}\n{rating}"),
        "cannot be combined with [rating]",
    );
    invalid(
        &format!("schema_version = 1\n[uncertainty]\n{rating}"),
        "cannot be combined with [rating]",
    );
}

#[test]
fn the_example_runs_and_other_inputs_have_no_rating_block() {
    let summary = binary("example", EXAMPLE).unwrap();
    assert_eq!(summary["rating"]["laws"].as_array().unwrap().len(), 4);
    assert_eq!(
        summary["rating"]["independence"],
        frenkel::rating_uncertainty::INDEPENDENCE
    );
    let other = run_text(include_str!("../../../examples/weibull.toml")).unwrap();
    assert!(!other.summary_json().contains("\"rating\""));
}

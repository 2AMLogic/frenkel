//! `[gap]` through the schema, the library and the two output files: the
//! CSV is `frenkel::gap::run` bit for bit for both geometries, the Weibull
//! block is the library's fit of the same observations, the output does not
//! depend on the thread count, and every refusal names its keys. Geometry,
//! law and voltage are illustrative and `assumed`
//! (`docs/data-provenance.md`, "gap test inputs").

use frenkel::gap::{self, Gap, GapGeometry, GapSample};
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::kinetics::thermochemical_e::ThermochemicalE;
use frenkel::kinetics::GenerationRate;
use frenkel::lattice::NeighbourRule;
use frenkel::parameter::Parameter;
use frenkel::stats::weibull;
use frenkel::testing::{assert_identical_across_threads, DEFAULT_THREAD_COUNTS};
use frenkel_cli::run::{run_text, write_report};
use serde_json::Value;

const EXAMPLE: &str = include_str!("../../../examples/gap.toml");

const ONE_OVER_E: &str = "law = \"one_over_e\"\nlambda_ref = 1.0e-3\nE_ref = 5.0e8\nG = 3.0e9";
const THERMOCHEMICAL_E: &str = "law = \"thermochemical_e\"\nlambda_ref = 1.0\nE_ref = 1.0e9\n\
                                T_ref = 300.0\ndH0 = 3.2e-19\np0 = 2.1e-28\nL = 1.0";

/// A lateral gap of 3 tiles of `4 x 4` columns, 4 nm spacing with a spread.
const LATERAL: &str = "geometry = \"lateral\"\nspacing = 4.0e-9\nspread = 5.0e-10\n\
                       tile_cells = 4\nlength = 1.2e-8\nthickness = 4.0e-9\nvoltage = 5.0\n\
                       temperature = 300.0\nseed = 1\nsamples = 64\n";
/// A vertical gap of the same facing area (`1.2e-8 * 4.0e-9`) as the
/// lateral one.
const VERTICAL: &str = "geometry = \"vertical\"\nspacing = 4.0e-9\nspread = 5.0e-10\n\
                        tile_cells = 4\narea = 4.8e-17\neps_r = 3.9\nvoltage = 5.0\n\
                        temperature = 300.0\nseed = 1\nsamples = 64\n";

fn gap_input(law: &str, section: &str) -> String {
    format!("schema_version = 1\n[rate_law]\n{law}\n[gap]\n{section}\n")
}

/// The library geometry of `LATERAL` or `VERTICAL`, at `spread`.
fn geometry(section: &str, spread: f64) -> GapGeometry {
    if section.contains("lateral") {
        GapGeometry::lateral(1.0e-9, 4.0e-9, 1.2e-8, 4.0e-9, 4, spread).unwrap()
    } else {
        GapGeometry::vertical(1.0e-9, 4.0e-9, 4.8e-17, 3.9, 4, spread).unwrap()
    }
}

fn one_over_e() -> OneOverE {
    OneOverE::try_new(1.0e-3, 5.0e8, 3.0e9).unwrap()
}

fn thermochemical_e() -> ThermochemicalE {
    ThermochemicalE::new(
        Parameter::assumed(1.0, "1/s"),
        Parameter::assumed(1.0e9, "V/m"),
        Parameter::assumed(300.0, "K"),
        Parameter::assumed(3.2e-19, "J"),
        Parameter::assumed(2.1e-28, "C m"),
        Parameter::assumed(1.0, "1"),
    )
    .unwrap()
}

fn library(
    geometry: GapGeometry,
    law: &dyn GenerationRate,
    end: f64,
    seed: u64,
    first: u32,
    count: u64,
) -> Vec<GapSample> {
    let gap = Gap::new(geometry, NeighbourRule::Face, law, 5.0, 300.0, end).unwrap();
    gap::run(&gap, seed, first, count).unwrap()
}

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

fn err(text: &str) -> String {
    match run_text(text) {
        Ok(_) => panic!("expected an error"),
        Err(e) => e.to_string(),
    }
}

fn summary(text: &str) -> Value {
    serde_json::from_str(&run_text(text).unwrap().summary_json()).unwrap()
}

fn param<'a>(json: &'a Value, name: &str) -> &'a Value {
    json["parameters"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["name"] == name)
        .unwrap_or_else(|| panic!("no parameter {name}"))
}

fn has_param(json: &Value, name: &str) -> bool {
    json["parameters"]
        .as_array()
        .unwrap()
        .iter()
        .any(|p| p["name"] == name)
}

/// No float in the summary is non-finite (serde_json writes a non-finite
/// `f64` as `null`); the one `null` is an absent `uncertainty`.
fn assert_finite(json: &Value, path: &str) {
    match json {
        Value::Null => assert!(
            path.ends_with(".uncertainty"),
            "null at {path}: a non-finite number in summary.json"
        ),
        Value::Number(n) => assert!(n.as_f64().is_some_and(f64::is_finite), "{path}: {n}"),
        Value::Array(a) => {
            for (i, v) in a.iter().enumerate() {
                assert_finite(v, &format!("{path}[{i}]"));
            }
        }
        Value::Object(o) => {
            for (k, v) in o {
                assert_finite(v, &format!("{path}.{k}"));
            }
        }
        Value::Bool(_) | Value::String(_) => {}
    }
}

/// The CSV against the library: indices, `t_BD` bits, censoring and the
/// winning tile, row by row in sample order.
fn assert_matches_library(csv: &str, lib: &[GapSample], end: f64) {
    assert!(csv.starts_with("sample,tile,t_BD,censored\n"));
    assert_eq!(csv.lines().count(), lib.len() + 1);
    assert_eq!(
        column(csv, "sample"),
        lib.iter().map(|s| s.sample.to_string()).collect::<Vec<_>>()
    );
    assert_eq!(
        bits(&column(csv, "t_BD")),
        lib.iter()
            .map(|s| s.t_bd.unwrap_or(end).to_bits())
            .collect::<Vec<_>>()
    );
    assert_eq!(
        column(csv, "censored"),
        lib.iter()
            .map(|s| s.t_bd.is_none().to_string())
            .collect::<Vec<_>>()
    );
    assert_eq!(
        column(csv, "tile"),
        lib.iter()
            .map(|s| s.tile.map_or_else(String::new, |t| t.to_string()))
            .collect::<Vec<_>>()
    );
}

fn observations(lib: &[GapSample], end: f64) -> (Vec<f64>, Vec<bool>) {
    (
        lib.iter().map(|s| s.t_bd.unwrap_or(end)).collect(),
        lib.iter().map(|s| s.t_bd.is_none()).collect(),
    )
}

/// The `gap.weibull` block against the library fit of the same observations.
fn assert_fit_is_the_library(json: &Value, times: &[f64], censored: &[bool]) {
    let fit = weibull::fit(times, censored).unwrap();
    let w = &json["gap"]["weibull"];
    assert_eq!(w["available"], true);
    assert!(w.get("reason").is_none());
    let f = &w["fit"];
    assert_eq!(f["data_source"], "gap");
    assert_eq!(f["quantity"], "t_BD");
    assert_eq!(f["unit"], "s");
    assert_eq!(f["n"], fit.n);
    assert_eq!(f["failures"], fit.failures);
    for (key, want) in [
        ("beta", fit.beta),
        ("eta", fit.eta),
        ("log_likelihood", fit.log_likelihood),
    ] {
        assert_eq!(f[key].as_f64().unwrap().to_bits(), want.to_bits(), "{key}");
    }
    for (key, bound) in [
        ("beta_bounds_95", fit.beta_bounds),
        ("eta_bounds_95", fit.eta_bounds),
    ] {
        assert_eq!(
            f[key]["lower"].as_f64().unwrap().to_bits(),
            bound.lower.to_bits()
        );
        assert_eq!(
            f[key]["upper"].as_f64().unwrap().to_bits(),
            bound.upper.to_bits()
        );
    }
    // `eta` is the characteristic life t_63: the fitted fraction below it.
    assert!((fit.distribution().cdf(fit.eta) - 0.632).abs() < 0.001);
}

#[test]
fn example_runs_and_reports_the_assumed_spread_and_the_fit() {
    let report = run_text(EXAMPLE).unwrap();
    let dir = std::env::temp_dir().join(format!("frenkel-cli-gap-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    write_report(&report, &dir).unwrap();
    let json: Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("summary.json")).unwrap()).unwrap();
    let csv = std::fs::read_to_string(dir.join("samples.csv")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);

    assert_eq!(csv.lines().count(), 65);
    let gap = &json["gap"];
    assert_eq!(gap["geometry"], "lateral");
    assert_eq!(gap["law"], "one_over_e");
    assert_eq!(gap["tiles"], 3);
    assert_eq!(gap["tile_cells"], 4);
    assert_eq!(gap["mean_spacing_cells"], 4);
    assert_eq!(gap["max_spacing_cells"], 7);
    assert_eq!(gap["voltage"], 5.0);
    assert_eq!(gap["temperature"], 300.0);
    assert!(gap.get("end_time").is_none());
    assert_eq!(gap["seed"], 1);
    assert_eq!(gap["first_sample"], 0);
    assert_eq!(gap["samples"], 64);
    assert_eq!(gap["neighbour_rule"], "face");
    assert_eq!(gap["broken_down"], 64);
    assert_eq!(gap["censored"], 0);
    // A user lambda_ref is `assumed` inside the library: uncalibrated.
    assert_eq!(gap["time_calibrated"], false);
    assert_eq!(gap["weibull"]["available"], true);
    // The spacing distribution is an assumption, so its spread is reported
    // `assumed` although the user stated it; the geometry is the user's.
    assert_eq!(param(&json, "gap.spread")["source"], "assumed");
    assert_eq!(param(&json, "gap.spread")["value"], 5.0e-10);
    assert_eq!(param(&json, "gap.spread")["unit"], "m");
    assert_eq!(param(&json, "gap.a0")["source"], "assumed");
    for key in ["spacing", "length", "thickness", "voltage", "temperature"] {
        assert_eq!(param(&json, &format!("gap.{key}"))["source"], "user");
    }
    assert!(!has_param(&json, "gap.end_time"));
    assert!(!has_param(&json, "gap.tile_cells"));
    assert_finite(&json, "summary");

    // The example is the library run of its own inputs, and its fit is the
    // library fit of those observations.
    let lib = library(
        geometry(LATERAL, 5.0e-10),
        &one_over_e(),
        f64::INFINITY,
        1,
        0,
        64,
    );
    assert_matches_library(&csv, &lib, f64::INFINITY);
    let (times, censored) = observations(&lib, f64::INFINITY);
    assert_fit_is_the_library(&json, &times, &censored);
    // Several tiles win, so the column is not constant.
    let mut distinct = std::collections::BTreeSet::new();
    distinct.extend(column(&csv, "tile"));
    assert!(distinct.len() >= 2, "{distinct:?}");
}

#[test]
fn both_geometries_match_the_library_bit_for_bit_with_spread_and_without() {
    let one = one_over_e();
    for (section, name) in [(LATERAL, "lateral"), (VERTICAL, "vertical")] {
        let report = run_text(&gap_input(ONE_OVER_E, section)).unwrap();
        let json: Value = serde_json::from_str(&report.summary_json()).unwrap();
        let lib = library(geometry(section, 5.0e-10), &one, f64::INFINITY, 1, 0, 64);
        assert_matches_library(&report.samples_csv(), &lib, f64::INFINITY);
        let (times, censored) = observations(&lib, f64::INFINITY);
        assert_fit_is_the_library(&json, &times, &censored);
        assert_finite(&json, "summary");
        assert_eq!(json["gap"]["geometry"], name);
        assert_eq!(json["gap"]["max_spacing_cells"], 7);

        // Zero spread is one spacing class, and a different run.
        let uniform = gap_input(
            ONE_OVER_E,
            &section.replace("spread = 5.0e-10", "spread = 0.0"),
        );
        let report_uniform = run_text(&uniform).unwrap();
        assert_ne!(report_uniform.samples_csv(), report.samples_csv());
        let lib_uniform = library(geometry(section, 0.0), &one, f64::INFINITY, 1, 0, 64);
        assert_matches_library(&report_uniform.samples_csv(), &lib_uniform, f64::INFINITY);
        let json_uniform: Value = serde_json::from_str(&report_uniform.summary_json()).unwrap();
        assert_eq!(json_uniform["gap"]["max_spacing_cells"], 4);
        assert_eq!(param(&json_uniform, "gap.spread")["value"], 0.0);
        assert_eq!(param(&json_uniform, "gap.spread")["source"], "assumed");

        // An absent spread is the uniform gap too.
        let absent = gap_input(ONE_OVER_E, &section.replace("spread = 5.0e-10\n", ""));
        let report_absent = run_text(&absent).unwrap();
        assert_eq!(report_absent.samples_csv(), report_uniform.samples_csv());
    }
    // The vertical geometry reports its own keys and none of the lateral's.
    // (Its field is `V / (eps_r * s / eps_r)` through the 1-D solver, which
    // is `V / s` to within a rounding, so its samples are the lateral's to
    // within an ulp, not bit for bit: the CLI reports the library's bits.)
    let json = summary(&gap_input(ONE_OVER_E, VERTICAL));
    assert_eq!(param(&json, "gap.area")["unit"], "m^2");
    assert_eq!(param(&json, "gap.eps_r")["unit"], "1");
    assert!(!has_param(&json, "gap.length"));
    assert!(!has_param(&json, "gap.thickness"));
}

#[test]
fn a_finite_end_time_censors_the_survivors_and_still_matches_the_library() {
    let one = one_over_e();
    let end = 2.0;
    for section in [LATERAL, VERTICAL] {
        let text = gap_input(
            ONE_OVER_E,
            &format!("{section}end_time = {end}\nfirst_sample = 7\n")
                .replace("seed = 1", "seed = 9"),
        );
        let report = run_text(&text).unwrap();
        let csv = report.samples_csv();
        let lib = library(geometry(section, 5.0e-10), &one, end, 9, 7, 64);
        assert_matches_library(&csv, &lib, end);
        let censored = column(&csv, "censored");
        assert!(
            censored.iter().any(|c| c == "true") && censored.iter().any(|c| c == "false"),
            "some samples survive {end} s and some do not: {csv}"
        );
        for row in csv.lines().skip(1) {
            let cells: Vec<&str> = row.split(',').collect();
            if cells[3] == "true" {
                assert_eq!(cells[1], "", "a censored sample has no tile");
                assert_eq!(cells[2].parse::<f64>().unwrap(), end);
            } else {
                assert!(!cells[1].is_empty());
                assert!(cells[2].parse::<f64>().unwrap() < end);
            }
        }
        let json: Value = serde_json::from_str(&report.summary_json()).unwrap();
        let gap = &json["gap"];
        assert_eq!(gap["end_time"], end);
        assert_eq!(gap["first_sample"], 7);
        assert_eq!(gap["seed"], 9);
        assert_eq!(param(&json, "gap.end_time")["unit"], "s");
        let n_censored = censored.iter().filter(|c| *c == "true").count();
        assert_eq!(gap["censored"], n_censored);
        assert_eq!(gap["broken_down"], 64 - n_censored);
        let (times, flags) = observations(&lib, end);
        assert!(flags.contains(&true));
        assert_fit_is_the_library(&json, &times, &flags);
        assert_finite(&json, "summary");
    }
}

#[test]
fn the_thermochemical_law_runs_on_both_geometries_like_the_library() {
    let law = thermochemical_e();
    for section in [LATERAL, VERTICAL] {
        let report = run_text(&gap_input(THERMOCHEMICAL_E, section)).unwrap();
        let lib = library(geometry(section, 5.0e-10), &law, f64::INFINITY, 1, 0, 64);
        assert_matches_library(&report.samples_csv(), &lib, f64::INFINITY);
        let json: Value = serde_json::from_str(&report.summary_json()).unwrap();
        assert_eq!(json["gap"]["law"], "thermochemical_e");
        assert_eq!(json["gap"]["time_calibrated"], false);
        assert_eq!(param(&json, "rate_law.dH0")["source"], "user");
    }
}

#[test]
fn a_fit_that_is_unavailable_says_why_and_keeps_the_samples_and_censoring() {
    let zero = |section: &str| {
        gap_input(
            ONE_OVER_E,
            &section.replace("voltage = 5.0", "voltage = 0.0"),
        )
    };

    // Every sample censored at a finite end time: no failure term.
    let report = run_text(&zero(&format!("{LATERAL}end_time = 1.0\n"))).unwrap();
    let json: Value = serde_json::from_str(&report.summary_json()).unwrap();
    let w = &json["gap"]["weibull"];
    assert_eq!(w["available"], false);
    assert!(w.get("fit").is_none());
    assert!(w["reason"].as_str().unwrap().contains("censored"), "{w}");
    assert_eq!(json["gap"]["broken_down"], 0);
    assert_eq!(json["gap"]["censored"], 64);
    assert_eq!(json["gap"]["samples"], 64);
    let t_bd = column(&report.samples_csv(), "t_BD");
    assert!(t_bd.iter().all(|t| t.parse::<f64>().unwrap() == 1.0));
    assert_finite(&json, "summary");

    // One sample: too few for a fit.
    let one = gap_input(ONE_OVER_E, &LATERAL.replace("samples = 64", "samples = 1"));
    let json = summary(&one);
    assert_eq!(json["gap"]["weibull"]["available"], false);
    assert!(json["gap"]["weibull"]["reason"]
        .as_str()
        .unwrap()
        .contains("too few samples"));
    assert_eq!(json["gap"]["broken_down"], 1);

    // No end time and no breakdown: `inf` rows cannot be fitted, and the
    // reason says which key gives them a censoring time.
    let report = run_text(&zero(LATERAL)).unwrap();
    let csv = report.samples_csv();
    assert!(column(&csv, "t_BD").iter().all(|t| t == "inf"));
    assert!(column(&csv, "censored").iter().all(|c| c == "true"));
    assert!(column(&csv, "tile").iter().all(String::is_empty));
    let json: Value = serde_json::from_str(&report.summary_json()).unwrap();
    let gap = &json["gap"];
    assert!(gap.get("end_time").is_none());
    assert_eq!(gap["censored"], 64);
    assert_eq!(gap["weibull"]["available"], false);
    let reason = gap["weibull"]["reason"].as_str().unwrap();
    assert!(reason.contains("gap.end_time"), "{reason}");
    assert_finite(&json, "summary");
}

#[test]
fn output_is_identical_on_1_2_and_8_threads_for_both_geometries() {
    let one = one_over_e();
    for section in [LATERAL, VERTICAL] {
        for end in [f64::INFINITY, 2.0] {
            let text = match end.is_finite() {
                true => gap_input(ONE_OVER_E, &format!("{section}end_time = {end}\n")),
                false => gap_input(ONE_OVER_E, section),
            };
            let (json, csv) = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
                let r = run_text(&text).unwrap();
                (r.summary_json(), r.samples_csv())
            });
            let lib = library(geometry(section, 5.0e-10), &one, end, 1, 0, 64);
            assert_matches_library(&csv, &lib, end);
            assert!(json.contains("\"gap\""));
        }
    }
}

#[test]
fn a_gap_run_at_the_top_of_the_sample_range_matches_the_library() {
    let first = u32::MAX - 7;
    let text = gap_input(
        ONE_OVER_E,
        &LATERAL.replace(
            "samples = 64",
            &format!("samples = 8\nfirst_sample = {first}"),
        ),
    );
    let csv = run_text(&text).unwrap().samples_csv();
    let lib = library(
        geometry(LATERAL, 5.0e-10),
        &one_over_e(),
        f64::INFINITY,
        1,
        first,
        8,
    );
    assert_matches_library(&csv, &lib, f64::INFINITY);
}

#[test]
fn gap_refusals_name_the_key_path() {
    let base = gap_input(ONE_OVER_E, LATERAL);
    run_text(&base).unwrap();
    let lateral = |replace: &str, with: &str| base.replace(replace, with);
    let vertical =
        |replace: &str, with: &str| gap_input(ONE_OVER_E, VERTICAL).replace(replace, with);

    // Geometry: required, known, and its keys.
    let e = err(&lateral("geometry = \"lateral\"\n", ""));
    assert!(e.contains("`gap.geometry` is required"), "{e}");
    let e = err(&lateral(
        "geometry = \"lateral\"",
        "geometry = \"diagonal\"",
    ));
    assert!(
        e.contains("gap.geometry") && e.contains("lateral, vertical"),
        "{e}"
    );
    let e = err(&lateral(
        "tile_cells = 4",
        "area = 4.8e-17\neps_r = 3.9\ntile_cells = 4",
    ));
    assert!(
        e.contains("`gap.area` does not apply when `gap.geometry = \"lateral\"`"),
        "{e}"
    );
    let e = err(&vertical(
        "tile_cells = 4",
        "length = 1.2e-8\ntile_cells = 4",
    ));
    assert!(
        e.contains("`gap.length` does not apply when `gap.geometry = \"vertical\"`"),
        "{e}"
    );
    let e = err(&lateral("thickness = 4.0e-9\n", ""));
    assert!(
        e.contains("`gap.thickness` is required when `gap.geometry = \"lateral\"`"),
        "{e}"
    );
    let e = err(&vertical("eps_r = 3.9\n", ""));
    assert!(
        e.contains("`gap.eps_r` is required when `gap.geometry = \"vertical\"`"),
        "{e}"
    );

    // Spacing not a whole number of cells, and below one cell (with no
    // spread, which the library checks against the spacing first).
    for bad in ["2.5e-9", "0.4e-9"] {
        let e = err(&lateral(
            "spacing = 4.0e-9\nspread = 5.0e-10\n",
            &format!("spacing = {bad}\n"),
        ));
        assert!(
            e.contains("`gap.spacing` must be a whole number of `gap.a0` cells"),
            "{bad}: {e}"
        );
    }
    // With a spread, the spread is checked against the mean first.
    let e = err(&lateral("spacing = 4.0e-9", "spacing = 0.4e-9"));
    assert!(
        e.contains("`gap.spread` must not exceed `gap.spacing`"),
        "{e}"
    );
    // The tile count: an integer of at least one.
    let e = err(&lateral("tile_cells = 4", "tile_cells = 2.5"));
    assert!(e.contains("tile_cells"), "{e}");
    let e = err(&lateral("tile_cells = 4", "tile_cells = 0"));
    assert!(e.contains("gap.tile_cells must be at least 1"), "{e}");
    // Facing area not a whole number of tiles, and below one: both keys.
    for bad in ["1.0e-8", "2.0e-9"] {
        let e = err(&lateral("length = 1.2e-8", &format!("length = {bad}")));
        for k in ["gap.length", "gap.thickness", "gap.tile_cells"] {
            assert!(e.contains(k), "{bad}: {e}");
        }
    }
    let e = err(&vertical("area = 4.8e-17", "area = 3.0e-17"));
    assert!(
        e.contains("`gap.area`") && e.contains("gap.tile_cells"),
        "{e}"
    );
    // Spread above the mean, and negative.
    let e = err(&lateral("spread = 5.0e-10", "spread = 5.0e-9"));
    assert!(
        e.contains("`gap.spread` must not exceed `gap.spacing`"),
        "{e}"
    );
    let e = err(&lateral("spread = 5.0e-10", "spread = -1.0"));
    assert!(e.contains("`gap.spread` must not be negative"), "{e}");
    // The sample range.
    let e = err(&lateral(
        "samples = 64",
        "first_sample = 4294967295\nsamples = 64",
    ));
    assert!(
        e.contains("gap.first_sample") && e.contains("gap.samples") && e.contains("go past"),
        "{e}"
    );
    let e = err(&lateral("samples = 64", "samples = 0"));
    assert!(e.contains("gap.samples must be at least 1"), "{e}");
    // Stress.
    let e = err(&lateral("voltage = 5.0", "voltage = -5.0"));
    assert!(e.contains("gap.voltage must not be negative"), "{e}");
    let e = err(&lateral(
        "voltage = 5.0\n",
        "voltage = 5.0\nend_time = 0.0\n",
    ));
    assert!(e.contains("gap.end_time must be positive"), "{e}");
    // Finite and positive values.
    for (key, line, bad) in [
        ("spacing", "spacing = 4.0e-9", "nan"),
        ("spacing", "spacing = 4.0e-9", "0.0"),
        ("length", "length = 1.2e-8", "-1.0"),
        ("thickness", "thickness = 4.0e-9", "0.0"),
        ("voltage", "voltage = 5.0", "inf"),
    ] {
        let e = err(&lateral(line, &format!("{key} = {bad}")));
        assert!(e.contains(&format!("gap.{key}")), "{line} -> {bad}: {e}");
    }
    for (bad, message) in [
        ("0.0", "`gap.a0` must be positive and finite"),
        ("nan", "gap.a0 must be finite"),
    ] {
        let e = err(&lateral(
            "tile_cells = 4",
            &format!("a0 = {bad}\ntile_cells = 4"),
        ));
        assert!(e.contains(message), "{e}");
    }
    let e = err(&vertical("area = 4.8e-17", "area = 0.0"));
    assert!(e.contains("`gap.area` must be positive and finite"), "{e}");
    let e = err(&vertical("eps_r = 3.9", "eps_r = inf"));
    assert!(e.contains("gap.eps_r must be finite"), "{e}");
    let e = err(&vertical("eps_r = 3.9", "eps_r = -1.0"));
    assert!(e.contains("`gap.eps_r` must be positive and finite"), "{e}");
    // A user a0 rescales the cells: here 4 nm is 4/3 of one, refused with
    // both keys.
    let e = err(&lateral("tile_cells = 4", "a0 = 3.0e-9\ntile_cells = 4"));
    assert!(
        e.contains("`gap.spacing` must be a whole number of `gap.a0` cells"),
        "{e}"
    );
    // Unknown key.
    let e = err(&lateral("tile_cells = 4", "tile_cells = 4\nvolts = 1.0"));
    assert!(e.contains("volts"), "{e}");
}

#[test]
fn a_gap_needs_a_law_its_drive_can_run() {
    let e = err(&format!("schema_version = 1\n[gap]\n{LATERAL}"));
    assert!(e.contains("[gap] needs [rate_law]"), "{e}");
    for (law, why) in [
        ("power_law", "one oxide thickness"),
        ("hydrogen_release", "current density"),
        (
            "injection_energy",
            "flux and the energy of [stack_mc.conduction]",
        ),
    ] {
        let text = gap_input(ONE_OVER_E, LATERAL).replace(ONE_OVER_E, &format!("law = \"{law}\""));
        let e = err(&text);
        assert!(
            e.contains(&format!("`rate_law.law = \"{law}\"`"))
                && e.contains("[gap]")
                && e.contains(why)
                && e.contains("use thermochemical_e, one_over_e, sqrt_e or impact_damage"),
            "{law}: {e}"
        );
    }
    // An unsupported law names the supported ones, as everywhere.
    let e = err(&gap_input(ONE_OVER_E, LATERAL).replace("one_over_e", "wrong_law"));
    assert!(
        e.contains("rate_law.law") && e.contains("thermochemical_e"),
        "{e}"
    );
    // The law's own keys are checked for the gap too.
    let e = err(&gap_input(ONE_OVER_E, LATERAL).replace("G = 3.0e9\n", ""));
    assert!(e.contains("rate_law.G"), "{e}");
    let e = err(&gap_input(ONE_OVER_E, LATERAL).replace("G = 3.0e9", "G = nan"));
    assert!(e.contains("rate_law.G must be finite"), "{e}");
}

#[test]
fn a_gap_refuses_every_section_that_would_write_a_second_table_or_cannot_apply() {
    let base = gap_input(ONE_OVER_E, LATERAL);
    let lattice = "[lattice]\narea = 6.4e-17\nthickness = 4.0e-9\n";
    let growth = include_str!("../../../examples/growth.toml").replace("schema_version = 1\n", "");
    for (name, section) in [
        ("[lattice]", lattice.to_owned()),
        (
            "[percolation]",
            format!("{lattice}[percolation]\nseed = 1\nsamples = 2\n"),
        ),
        (
            "[integrator]",
            format!(
                "{lattice}[integrator]\nseed = 1\nsamples = 2\n[stress]\nmode = \
                 \"constant_voltage\"\nvoltage = 1.0\ntemperature = 300.0\n"
            ),
        ),
        (
            "[stress]",
            "[stress]\nmode = \"constant_voltage\"\nvoltage = 1.0\ntemperature = 300.0\n"
                .to_owned(),
        ),
        (
            "[stack_mc]",
            "[stack_mc]\nvoltage = 2.0\ntemperature = 300.0\nseed = 1\nsamples = 2\nlayers = \
             [{ area = 6.4e-17, thickness = 2.0e-9, eps_r = 5.0 }]\n"
                .to_owned(),
        ),
        (
            "weibull.samples",
            "[weibull]\nsamples = [1.0, 2.0]\n".to_owned(),
        ),
        ("[growth]", growth),
        (
            "[circuit]",
            "[circuit]\nseries_resistance = 100.0\nvoltage = 1.0\ntemperature = 300.0\n".to_owned(),
        ),
        (
            "[initial_defects]",
            "[initial_defects]\ndensity = 1.0e20\n".to_owned(),
        ),
        (
            "[radiation]",
            "[radiation]\ndose_gy = [0.0]\nyield_per_gy = 1.0e-3\n".to_owned(),
        ),
        (
            "[population]",
            "[population]\nthickness_spread = 0.1\n".to_owned(),
        ),
    ] {
        let e = err(&format!("{base}{section}"));
        assert!(
            e.contains(&format!("[gap] cannot be combined with {name}")),
            "{name}: {e}"
        );
    }

    // Sections that write no table may run beside a gap.
    let stack =
        format!("{base}[stack]\nvoltage = 1.5\nlayers = [{{ thickness = 1.0e-9, eps_r = 3.9 }}]\n");
    let json = summary(&stack);
    assert!(json.get("stack").is_some() && json.get("gap").is_some());
    let projection = format!(
        "{base}{}",
        include_str!("../../../examples/projection.toml").replace("schema_version = 1\n", "")
    );
    let json = summary(&projection);
    assert!(json.get("projection").is_some() && json.get("gap").is_some());

    // Nothing to run names the section; an input without a gap reports
    // without one.
    assert!(err("schema_version = 1\n").contains("[gap]"));
    let json = summary(include_str!("../../../examples/stack_mc.toml"));
    assert!(json.get("gap").is_none());
}

#[test]
fn gap_parameters_report_an_explicit_a0_and_an_end_time() {
    let text = gap_input(
        ONE_OVER_E,
        &format!("{VERTICAL}a0 = {{ value = 1.0e-9, uncertainty = 1.0e-11 }}\nend_time = 1.0e6\n"),
    );
    let json = summary(&text);
    let a0 = param(&json, "gap.a0");
    assert_eq!(a0["source"], "user");
    assert_eq!(a0["uncertainty"], 1.0e-11);
    let end = param(&json, "gap.end_time");
    assert_eq!(end["source"], "user");
    assert_eq!(end["unit"], "s");
    assert_eq!(json["gap"]["end_time"], 1.0e6);

    // A finer cell edge: 8 cells of spacing and 12 tiles, as the library.
    let finer = gap_input(ONE_OVER_E, &format!("{LATERAL}a0 = 0.5e-9\n"));
    let report = run_text(&finer).unwrap();
    let json: Value = serde_json::from_str(&report.summary_json()).unwrap();
    assert_eq!(json["gap"]["mean_spacing_cells"], 8);
    assert_eq!(json["gap"]["max_spacing_cells"], 14);
    assert_eq!(json["gap"]["tiles"], 12);
    assert_eq!(param(&json, "gap.a0")["source"], "user");
    let lib = library(
        GapGeometry::lateral(0.5e-9, 4.0e-9, 1.2e-8, 4.0e-9, 4, 5.0e-10).unwrap(),
        &one_over_e(),
        f64::INFINITY,
        1,
        0,
        64,
    );
    assert_matches_library(&report.samples_csv(), &lib, f64::INFINITY);
}

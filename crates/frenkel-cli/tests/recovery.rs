//! `[recovery]` (M9, #887): the report equals direct `frenkel::recovery`
//! calls bit for bit, the example reproduces the documented ratio, and every
//! input the section does not cover is refused by name.

use std::path::Path;

use frenkel::compliance::quantile;
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::recovery::{run, Cycle, RecoveryModel, RecoveryStress, ReversedField};
use frenkel::testing::{assert_identical_across_threads, DEFAULT_THREAD_COUNTS};
use frenkel::validation::SWEEP_A0;
use frenkel_cli::output::T_BD_QUANTILE_LEVELS;
use frenkel_cli::run::{run_text, run_text_threads};
use serde_json::Value;

mod common;
use common::{example, summary};

/// The example with `from` replaced by `to`.
fn with(from: &str, to: &str) -> String {
    let text = example("recovery.toml");
    assert!(text.contains(from), "the example has no `{from}`");
    text.replace(from, to)
}

fn lattice() -> Lattice {
    Lattice::from_parameters(
        SWEEP_A0,
        frenkel::parameter::Parameter::assumed(3.6e-17, "m^2"),
        frenkel::parameter::Parameter::assumed(3.0e-9, "m"),
    )
    .unwrap()
}

/// The sorted times of a direct library run, divided by `scale`.
fn library(
    model: &RecoveryModel,
    period: f64,
    duty: f64,
    fields: (f64, f64),
    scale: f64,
) -> Vec<f64> {
    let stress = RecoveryStress::new(period, duty, fields.0, fields.1, 398.15).unwrap();
    let cycle = Cycle::new(model, &stress).unwrap();
    let mut t: Vec<f64> = run(&lattice(), NeighbourRule::Face, &cycle, 1, 0, 100)
        .unwrap()
        .into_iter()
        .map(|s| s.t_bd.expect("breaks down") / scale)
        .collect();
    t.sort_by(f64::total_cmp);
    t
}

fn assert_matches_library(text: &str, model: &RecoveryModel, fields: (f64, f64)) {
    let (on, off) = (2.0e-11_f64, 5.0e-12_f64);
    let period = on + off;
    let duty = on / period;
    let pulsed = library(model, period, duty, fields, 1.0);
    let identity = library(model, period, 1.0, fields, duty);
    for n in DEFAULT_THREAD_COUNTS {
        let report = run_text_threads(text, Some(n)).unwrap();
        let r = report.summary.recovery.as_ref().unwrap();
        assert_eq!(r.quantiles.len(), T_BD_QUANTILE_LEVELS.len());
        for (q, p) in r.quantiles.iter().zip(T_BD_QUANTILE_LEVELS) {
            let (a, b) = (
                quantile(&pulsed, p).unwrap(),
                quantile(&identity, p).unwrap(),
            );
            assert_eq!(q.p, p);
            assert_eq!(q.t_bd.unwrap().to_bits(), a.to_bits());
            assert_eq!(q.duty_identity_t_bd.unwrap().to_bits(), b.to_bits());
            assert_eq!(
                q.ratio_to_duty_identity.unwrap().to_bits(),
                (a / b).to_bits()
            );
        }
    }
}

#[test]
fn the_report_is_the_library_run_bit_for_bit_on_any_thread_count() {
    let model = RecoveryModel::new(1.0e8).unwrap();
    assert_matches_library(&example("recovery.toml"), &model, (1.0e9, 0.0));
    let bipolar = with("off_field = 0.0 ", "off_field = -1.0e9 ").replace(
        "reversed_field = \"literal\"",
        "reversed_field = \"magnitude\"",
    );
    assert_matches_library(
        &bipolar,
        &model.with_reversed(ReversedField::Magnitude),
        (1.0e9, -1.0e9),
    );
    assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        let r = run_text(&example("recovery.toml")).unwrap();
        (r.summary_json(), r.samples_csv())
    });
}

#[test]
fn the_example_pins_the_ratio_to_the_duty_identity() {
    let s = summary(&example("recovery.toml"));
    let r = &s["recovery"];
    assert_eq!(r["percolated"], 100);
    assert_eq!(r["never_percolated"], 0);
    assert!(r["reference"].as_str().unwrap().contains("recovery ON"));
    for q in r["quantiles"].as_array().unwrap() {
        let ratio = q["ratio_to_duty_identity"].as_f64().unwrap();
        assert!((ratio - 0.8114).abs() < 1.0e-3, "{ratio}");
    }
    assert_eq!(r["reversed_field"], "literal");
    assert_eq!(r["reversed_field_source"], "assumed");
    let parameter = |name: &str| {
        s["parameters"]
            .as_array()
            .unwrap()
            .iter()
            .find(|p| p["name"] == name)
            .unwrap_or_else(|| panic!("no {name}"))
    };
    assert_eq!(parameter("recovery.capture_rate")["source"], "assumed");
    assert_eq!(parameter("recovery.on_field")["source"], "user");
    for name in ["nu0", "dH0_1", "p0_1", "dH0_2", "p0_2", "eps_r"] {
        let p = parameter(&format!("recovery.{name}"));
        assert_eq!(p["source"], "citation");
        assert_eq!(p["reference"], "doi:10.1063/5.0150268");
    }
}

#[test]
fn period_and_duty_are_the_other_form_of_the_wave() {
    let text = with("on_time = 2.0e-11 ", "period = 2.5e-11 ")
        .replace("off_time = 5.0e-12 ", "duty = 0.8 ");
    let s = summary(&text);
    assert_eq!(s["recovery"]["duty"], 0.8);
    let ratio = s["recovery"]["quantiles"][3]["ratio_to_duty_identity"]
        .as_f64()
        .unwrap();
    assert!((ratio - 0.8114).abs() < 1.0e-3, "{ratio}");
}

#[test]
fn a_sample_that_never_percolates_is_reported() {
    // At 10 K and zero field k_AB underflows to zero: no cell ever leaves A.
    let text = with("on_field = 1.0e9 ", "on_field = 0.0 ")
        .replace("temperature = 398.15", "temperature = 10.0");
    let report = run_text(&text).unwrap();
    let r = report.summary.recovery.as_ref().unwrap();
    assert_eq!((r.percolated, r.never_percolated), (0, 100));
    assert_eq!(r.duty_identity_never_percolated, 100);
    assert!(r.quantiles.iter().all(|q| q.t_bd.is_none()
        && q.duty_identity_t_bd.is_none()
        && q.ratio_to_duty_identity.is_none()));
    let csv = report.samples_csv();
    assert_eq!(csv.lines().nth(1).unwrap(), "0,0,inf,,true");
    let json: Value = serde_json::from_str(&report.summary_json()).unwrap();
    for q in json["recovery"]["quantiles"].as_array().unwrap() {
        assert_eq!(q.as_object().unwrap().len(), 1, "only `p`: {q}");
    }
}

/// The run is refused and the message contains every one of `names`.
fn refused(text: &str, names: &[&str]) {
    let e = run_text(text).expect_err("accepted").to_string();
    for name in names {
        assert!(e.contains(name), "`{name}` not in: {e}");
    }
}

#[test]
fn unknown_and_missing_keys_are_refused() {
    refused(
        &with("seed = 1", "seed = 1\nrecovery = true"),
        &["recovery"],
    );
    refused(&with("seed = 1", "seed = 1\nhorizon = 1.0"), &["horizon"]);
    refused(&with("capture_rate = 1.0e8", ""), &["capture_rate"]);
    refused(&with("off_field = 0.0 ", ""), &["off_field"]);
}

#[test]
fn out_of_range_values_are_refused() {
    let c = "capture_rate = 1.0e8";
    for bad in ["0.0", "-1.0", "inf"] {
        refused(
            &with(c, &format!("capture_rate = {bad}")),
            &["recovery.capture_rate"],
        );
    }
    let t = "temperature = 398.15";
    for bad in ["0.0", "-5.0"] {
        refused(
            &with(t, &format!("temperature = {bad}")),
            &["recovery.temperature"],
        );
    }
    refused(
        &with("on_time = 2.0e-11 ", "on_time = 0.0 "),
        &["recovery.on_time"],
    );
    refused(
        &with("off_time = 5.0e-12 ", "off_time = -1.0e-12 "),
        &["recovery.off_time"],
    );
    let wave = |period: &str, duty: &str| {
        with("on_time = 2.0e-11 ", &format!("period = {period} "))
            .replace("off_time = 5.0e-12 ", &format!("duty = {duty} "))
    };
    for bad in ["0.0", "-1.0e-11"] {
        refused(&wave(bad, "0.5"), &["recovery.period"]);
    }
    for bad in ["0.0", "1.5", "-0.5"] {
        refused(&wave("1.0e-11", bad), &["recovery.duty"]);
    }
    refused(
        &with("on_time = 2.0e-11 ", "period = 2.0e-11 "),
        &["recovery.off_time", "recovery.duty"],
    );
    refused(
        &with("seed = 1", "seed = 1\nperiod = 1.0e-11\nduty = 0.5"),
        &["recovery.on_time", "recovery.period"],
    );
    refused(&with("samples = 100", "samples = 0"), &["recovery.samples"]);
    refused(
        &with("\"literal\"", "\"signed\""),
        &["recovery.reversed_field"],
    );
    refused(
        &with("on_field = 1.0e9 ", "on_field = 1.0e12 "),
        &["recovery.on_field"],
    );
}

#[test]
fn a_stress_without_time_scale_separation_is_refused() {
    // k_AB / k_BA rises with a positive field: at 30 MV/cm it exceeds 1.
    let text = with("on_field = 1.0e9 ", "on_field = 3.0e9 ");
    refused(&text, &["k_AB / (k_BA + c)", "recovery.capture_rate"]);
}

/// The least that deserialises as a `[model_selection]` section.
const MODEL_SELECTION: &str =
    "[model_selection]\ntimes = [1.0]\ncensored = [false]\nvoltage = [1.0]";

#[test]
fn every_other_section_is_refused() {
    let appended = |section: &str| format!("{}\n{section}\n", example("recovery.toml"));
    for (name, section) in [
        ("[percolation]", "[percolation]\nseed = 1\nsamples = 2"),
        ("[weibull]", "[weibull]\nsamples = [1.0, 2.0]"),
        ("[mixture]", "[mixture]\nsamples = [1.0, 2.0]"),
        (
            "[projection]",
            "[projection]\ntimes = [1.0]\ncensored = [false]\nvoltage = [1.0]\n\
             area_ratio = 1.0\ntemperature_factor = 1.0\ntarget_fraction = 0.1",
        ),
        ("[model_selection]", MODEL_SELECTION),
        ("[low_tail]", "[low_tail]\ntime = 1.0"),
        ("[uncertainty]", "[uncertainty]"),
        (
            "[rating]",
            "[rating]\nbeta = 1.0\narea = 1.0\nfraction = 0.1\nsegments = []\n\
             reference = { voltage = 1.0, time = 1.0, area = 1.0, fraction = 0.5 }",
        ),
        ("[rate_law]", "[rate_law]\nlaw = \"power_law\""),
        ("[stress]", "[stress]\nmode = \"pulsed\""),
        ("[integrator]", "[integrator]\nseed = 1\nsamples = 2"),
        ("[population]", "[population]"),
        ("[initial_defects]", "[initial_defects]\ndensity = 1.0"),
        ("[radiation]", "[radiation]\nyield_per_gy = 1.0"),
        ("[stack]", "[stack]\nvoltage = 1.0"),
        (
            "[stack_mc]",
            "[stack_mc]\nvoltage = 1.0\ntemperature = 300.0\nseed = 1\nsamples = 1",
        ),
        (
            "[gap]",
            "[gap]\nspacing = 1.0e-9\ntile_cells = 1\nvoltage = 1.0\ntemperature = 300.0\n\
             seed = 1\nsamples = 1",
        ),
        ("[circuit]", "[circuit]"),
        (
            "[network]",
            "[network]\nsource_voltage = 1.0\nsource_resistance = 1.0\n\
             segment_resistance = 1.0",
        ),
    ] {
        refused(&appended(section), &["[recovery]", name]);
    }
    refused(
        &appended("[stress]\nmode = \"pulsed\"\n[stress.frequency_term]"),
        &["stress.frequency_term", "[recovery]"],
    );
}

#[test]
fn model_selection_is_reported_before_low_tail() {
    let text = format!(
        "{}\n[low_tail]\ntime = 1.0\n{MODEL_SELECTION}\n",
        example("recovery.toml")
    );
    let e = run_text(&text).expect_err("accepted").to_string();
    assert!(
        e.contains("[recovery] cannot be combined with [model_selection]"),
        "{e}"
    );
    assert!(!e.contains("[low_tail]"), "{e}");
}

#[test]
fn growth_and_a_missing_lattice_are_refused() {
    let growth = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/growth.toml"),
    )
    .unwrap()
    .replace("schema_version = 1", "");
    refused(
        &format!("{}\n{growth}", example("recovery.toml")),
        &["[recovery]", "[growth]"],
    );
    let no_lattice = with("[lattice]\n", "")
        .replace("area = 3.6e-17       # m^2\n", "")
        .replace("thickness = 3.0e-9   # m\n", "");
    refused(&no_lattice, &["[recovery]", "[lattice]"]);
}

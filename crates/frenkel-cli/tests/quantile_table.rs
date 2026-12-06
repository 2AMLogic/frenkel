//! The quantile table of `[integrator]` (#697): `table = "quantiles"` keeps
//! no per-sample table and reports streaming quantiles of `t_BD` in
//! `summary.json`, `quantile_capacity` sizes the sketch, and the input
//! validation refuses the combinations the table cannot serve, naming both
//! keys. With neither key the output is what it was.
//!
//! The reference values are the library's on the problem of
//! `examples/integrator.toml`: `integrator::run` sorted, through
//! `compliance::quantile`, when nothing has compacted, and
//! `integrator::run_quantiles` otherwise. Every input is the example's
//! (`assumed`, `docs/data-provenance.md`); the sample counts and capacities
//! below are test-only.

use std::path::{Path, PathBuf};

use frenkel::compliance::quantile;
use frenkel::integrator::{run, run_quantiles, Problem};
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::Parameter;
use frenkel::stress::ConstantVoltage;
use frenkel::testing::{assert_identical_across_threads, DEFAULT_THREAD_COUNTS};
use frenkel_cli::run::{run_text, write_report};
use frenkel_cli::CliError;

/// The probability levels `t_bd_quantiles` reports, and no others.
const LEVELS: [f64; 7] = [0.001, 0.01, 0.1, 0.5, 0.9, 0.99, 0.999];

fn example(name: &str) -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples")
        .join(name);
    std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

/// `example` with the first `from` replaced by `to`; `from` must be there.
fn with(name: &str, from: &str, to: &str) -> String {
    replaced(&example(name), from, to)
}

/// `text` with the first `from` replaced by `to`; `from` must be there.
fn replaced(text: &str, from: &str, to: &str) -> String {
    assert!(text.contains(from), "no `{from}` in {text}");
    text.replacen(from, to, 1)
}

/// `examples/integrator.toml` with `keys` added to its `[integrator]`.
fn integrator_with(keys: &str) -> String {
    with(
        "integrator.toml",
        "samples = 64\n",
        &format!("samples = 64\n{keys}\n"),
    )
}

/// The message of a refused input; panics if the run succeeds.
fn refused(text: &str) -> String {
    match run_text(text) {
        Ok(_) => panic!("the input was accepted"),
        Err(CliError::Invalid(m)) => m,
        Err(e) => panic!("expected a refusal of the input, got `{e}`"),
    }
}

/// `summary.json` of the run of `text`, parsed.
fn summary(text: &str) -> serde_json::Value {
    serde_json::from_str(&run_text(text).unwrap().summary_json()).unwrap()
}

/// The `t_bd_quantiles` block of `json`: its `capacity`,
/// `rank_error_bound` and `quantile_rank_error_bound`, and its rows as
/// `(p, t_bd)` with the bits of `t_bd`.
fn reported(json: &serde_json::Value) -> (u64, u64, u64, Vec<(f64, u64)>) {
    let q = &json["integrator"]["t_bd_quantiles"];
    let rows = q["quantiles"]
        .as_array()
        .unwrap_or_else(|| panic!("no quantile rows in {q}"));
    (
        q["capacity"].as_u64().expect("capacity"),
        q["rank_error_bound"].as_u64().expect("rank_error_bound"),
        q["quantile_rank_error_bound"]
            .as_u64()
            .expect("quantile_rank_error_bound"),
        rows.iter()
            .map(|r| {
                (
                    r["p"].as_f64().expect("p"),
                    r["t_bd"].as_f64().expect("t_bd").to_bits(),
                )
            })
            .collect(),
    )
}

/// The library problem of `examples/integrator.toml`.
fn example_problem() -> (Lattice, PowerLaw, ConstantVoltage) {
    let lattice = Lattice::from_parameters(
        Parameter::assumed(1.0e-9, "m"),
        Parameter::assumed(6.4e-17, "m^2"),
        Parameter::assumed(3.0e-9, "m"),
    )
    .unwrap();
    let law = PowerLaw::new(3.0e-9).unwrap();
    let stress = ConstantVoltage::new(4.5, 3.0e-9, 398.15).with_current_density(1.0e2);
    (lattice, law, stress)
}

/// Writes the report of the run of `text` to a fresh temporary directory,
/// as `frenkel-cli run` does, and returns `summary.json` parsed and the
/// `samples.csv` text if one was written.
fn on_disk(name: &str, text: &str) -> (serde_json::Value, Option<String>) {
    let dir = temp_dir(name);
    write_report(&run_text(text).unwrap(), &dir).unwrap();
    let summary: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.join("summary.json")).unwrap()).unwrap();
    // The writer creates `samples.csv` only when the report declares
    // sample columns, so a missing file is `None`; any other I/O error
    // names the path.
    let samples = dir.join("samples.csv");
    let csv = match std::fs::read_to_string(&samples) {
        Ok(csv) => Some(csv),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => None,
        Err(e) => panic!("{}: {e}", samples.display()),
    };
    let _ = std::fs::remove_dir_all(&dir);
    (summary, csv)
}

fn temp_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("frenkel-cli-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// The `integrator` block of `text` without its quantiles.
fn block_without_quantiles(text: &str) -> serde_json::Value {
    let mut json = summary(text);
    json["integrator"]
        .as_object_mut()
        .expect("an integrator block")
        .remove("t_bd_quantiles");
    json["integrator"].take()
}

#[test]
fn a_quantile_table_run_reports_t_bd_quantiles_and_writes_no_samples_csv() {
    let text = integrator_with("table = \"quantiles\"");
    let report = run_text(&text).unwrap();
    assert!(report.samples_csv().is_empty());
    let (json, csv) = on_disk("quantile-table", &text);
    assert!(csv.is_none(), "a quantile table writes no samples.csv");

    let (capacity, bound, query, rows) = reported(&json);
    assert_eq!(capacity, 1024);
    // 64 samples at a capacity of 1024: nothing has compacted, so the
    // sketch is the exact sample and its bounds are zero.
    assert_eq!((bound, query), (0, 0));
    let levels: Vec<f64> = rows.iter().map(|r| r.0).collect();
    assert_eq!(levels, LEVELS);

    // Each value is the exact type-7 quantile of the library's `t_BD`: the
    // example's problem on `integrator::run`, sorted, through
    // `compliance::quantile`.
    let (lattice, law, stress) = example_problem();
    let p = Problem::new(lattice, NeighbourRule::Face, &law, &stress).unwrap();
    let mut t_bd: Vec<f64> = run(&p, 1, 0, 64)
        .unwrap()
        .into_iter()
        .map(|r| r.t_bd.expect("the example breaks down"))
        .collect();
    t_bd.sort_unstable_by(f64::total_cmp);
    for (&p, (_, bits)) in LEVELS.iter().zip(&rows) {
        assert_eq!(quantile(&t_bd, p).unwrap().to_bits(), *bits, "p = {p}");
    }

    // Everything else in the block is what the default table reports.
    assert_eq!(
        block_without_quantiles(&text),
        summary(&example("integrator.toml"))["integrator"],
    );
}

/// The default output carries no quantiles: the key is absent, not `null`.
#[test]
fn a_sample_table_run_reports_no_t_bd_quantiles() {
    let text = example("integrator.toml");
    assert!(!run_text(&text)
        .unwrap()
        .summary_json()
        .contains("t_bd_quantiles"));
    assert!(summary(&text)["integrator"].get("t_bd_quantiles").is_none());
}

#[test]
fn a_custom_capacity_reaches_the_library() {
    // Enough samples to compact a sketch of capacity 64, so the reported
    // bounds and quantiles are the library's realised ones.
    let samples = 5_000;
    let text = integrator_with("table = \"quantiles\"\nquantile_capacity = 64")
        .replace("samples = 64", &format!("samples = {samples}"));
    assert!(text.contains(&format!("samples = {samples}")));

    let (lattice, law, stress) = example_problem();
    let p = Problem::new(lattice, NeighbourRule::Face, &law, &stress).unwrap();
    let q = run_quantiles(&p, 1, 0, samples, 64).unwrap();
    assert!(q.sketch.rank_error_bound() > 0, "the sketch compacted");

    let json = summary(&text);
    let (capacity, bound, query, rows) = reported(&json);
    assert_eq!(capacity, 64);
    assert_eq!(bound, q.sketch.rank_error_bound());
    assert_eq!(query, q.sketch.quantile_rank_error_bound());
    assert_eq!(json["integrator"]["samples"], samples);
    assert_eq!(json["integrator"]["broken_down"], q.broken_down);
    assert_eq!(json["integrator"]["time_calibrated"], q.time_calibrated);
    let levels: Vec<f64> = rows.iter().map(|r| r.0).collect();
    assert_eq!(levels, LEVELS);
    for &p in &LEVELS {
        assert_eq!(
            rows.iter().find(|r| r.0 == p).unwrap().1,
            q.sketch.quantile(p).unwrap().to_bits(),
            "p = {p}"
        );
    }
}

#[test]
fn a_run_with_no_breakdown_reports_no_quantile() {
    // A constant 0 V: the rate is zero for good, no sample breaks down.
    let text = integrator_with("table = \"quantiles\"").replace("voltage = 4.5", "voltage = 0.0");
    let json = summary(&text);
    assert_eq!(json["integrator"]["broken_down"], 0);
    let (capacity, bound, query, rows) = reported(&json);
    assert_eq!((capacity, bound, query), (1024, 0, 0));
    assert!(rows.is_empty(), "{rows:?}");
}

/// `constant_voltage`, `voltage_ramp` and `pulsed` take the quantile table,
/// and their block without the quantiles is the one the sample table reports.
#[test]
fn the_open_loop_stress_modes_take_the_quantile_table() {
    let cv = "mode = \"constant_voltage\"     # constant_voltage, voltage_ramp, schedule\n\
              voltage = 4.5                 # V\n";
    let ramp = "mode = \"voltage_ramp\"\nv0 = 3.0\nramp_rate = 1.0\n";
    // The sample-table input of each stress, and the same with the table key.
    let cv_table = integrator_with("table = \"quantiles\"");
    for (table, quantile_table) in [
        (example("integrator.toml"), cv_table.clone()),
        (
            with("integrator.toml", cv, ramp),
            replaced(&cv_table, cv, ramp),
        ),
        (
            example("pulsed.toml"),
            with(
                "pulsed.toml",
                "samples = 64\n",
                "samples = 64\ntable = \"quantiles\"\n",
            ),
        ),
    ] {
        let json = summary(&quantile_table);
        assert!(!reported(&json).3.is_empty(), "{quantile_table}");
        assert_eq!(
            block_without_quantiles(&quantile_table),
            summary(&table)["integrator"],
            "{quantile_table}"
        );
    }
}

#[test]
fn the_quantile_table_is_refused_with_the_modes_it_cannot_serve() {
    // A schedule reports the fraction failed by each segment boundary,
    // which needs the `t_BD` of every sample, the censored ones included.
    let msg = refused(&with(
        "schedule.toml",
        "samples = 256\n",
        "samples = 256\ntable = \"quantiles\"\n",
    ));
    assert!(
        msg.contains("integrator.table") && msg.contains("stress.mode"),
        "{msg}"
    );
    assert!(msg.contains("schedule") && msg.contains("segment"), "{msg}");
    // A closed loop emits its own schedule and its own report.
    let msg = refused(&with(
        "closed_loop.toml",
        "samples = 24\n",
        "samples = 24\ntable = \"quantiles\"\n",
    ));
    assert!(
        msg.contains("integrator.table") && msg.contains("stress.mode"),
        "{msg}"
    );
    assert!(msg.contains("closed_loop"), "{msg}");
}

#[test]
fn quantile_capacity_needs_the_quantile_table() {
    for keys in [
        "quantile_capacity = 512\n".to_owned(),
        "table = \"samples\"\nquantile_capacity = 512\n".to_owned(),
    ] {
        let msg = refused(&integrator_with(&keys));
        assert!(
            msg.contains("integrator.quantile_capacity") && msg.contains("integrator.table"),
            "{keys}: {msg}"
        );
    }
}

#[test]
fn the_quantile_table_keys_are_validated() {
    let msg = refused(&integrator_with("table = \"quantile\"\n"));
    assert!(
        msg.contains("integrator.table")
            && msg.contains("quantile")
            && msg.contains("samples")
            && msg.contains("quantiles"),
        "{msg}"
    );
    for bad in ["0", "1", "3", "1001", "2.5", "-4"] {
        let msg = refused(&integrator_with(&format!(
            "table = \"quantiles\"\nquantile_capacity = {bad}\n"
        )));
        assert!(
            msg.contains("integrator.quantile_capacity")
                && msg.contains("even integer of at least 2")
                && msg.contains(bad),
            "{bad}: {msg}"
        );
    }
    let msg = refused(&integrator_with(
        "table = \"quantiles\"\nquantile_capacity = 1.0e16\n",
    ));
    assert!(
        msg.contains("integrator.quantile_capacity") && msg.contains("too large"),
        "{msg}"
    );
    let msg = refused(&integrator_with(
        "table = \"quantiles\"\nquantile_capacity = { value = 1024, uncertainty = 4 }\n",
    ));
    assert!(msg.contains("integrator.quantile_capacity"), "{msg}");
    assert!(msg.contains("bare number"), "{msg}");
    // The smallest capacity is accepted.
    let ok = integrator_with("table = \"quantiles\"\nquantile_capacity = 2\n");
    assert_eq!(reported(&summary(&ok)).0, 2);
}

#[test]
fn quantile_table_output_is_identical_on_1_2_and_8_threads() {
    // A capacity of 16 compacts long before 64 samples, so the shard merge
    // is in the answer.
    let text = integrator_with("table = \"quantiles\"\nquantile_capacity = 16");
    let (json, csv) = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        let r = run_text(&text).unwrap();
        (r.summary_json(), r.samples_csv())
    });
    assert!(csv.is_empty());
    assert!(json.contains("\"quantile_rank_error_bound\""));
    assert!(reported(&serde_json::from_str(&json).unwrap()).1 > 0);
}

/// The binary refuses the combinations on the command line, as the input
/// validation does in process: a non-zero exit and `error: <message>` on
/// stderr, naming both keys.
#[test]
fn the_binary_refuses_the_combinations_naming_both_keys() {
    let dir = temp_dir("quantile-refusal");
    let input = dir.join("input.toml");
    for (text, keys) in [
        (
            with(
                "schedule.toml",
                "samples = 256\n",
                "samples = 256\ntable = \"quantiles\"\n",
            ),
            ["integrator.table", "stress.mode"],
        ),
        (
            integrator_with("quantile_capacity = 512\n"),
            ["integrator.quantile_capacity", "integrator.table"],
        ),
    ] {
        std::fs::write(&input, &text).unwrap();
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_frenkel-cli"))
            .arg("run")
            .arg(&input)
            .arg("-o")
            .arg(dir.join("out"))
            .output()
            .unwrap();
        assert!(!out.status.success(), "the binary accepted the input");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(stderr.starts_with("error: "), "{stderr}");
        for key in keys {
            assert!(stderr.contains(key), "{key} missing from `{stderr}`");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

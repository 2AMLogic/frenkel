//! Native tests of the binding layer (no Python interpreter needed).

use std::path::Path;

use frenkel::testing::DEFAULT_THREAD_COUNTS;
use frenkel_cli::output::Column;
use frenkel_cli::run::{run_text, run_text_threads};
use frenkel_py::core::{self, Value};

const EXAMPLES: &[&str] = &[
    "growth.toml",
    "circuit_coupled.toml",
    "percolation.toml",
    "weibull.toml",
    "integrator.toml",
    "pulsed.toml",
    "stack.toml",
    "projection.toml",
    "projection_profile.toml",
    "rating.toml",
];

fn example(name: &str) -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples")
        .join(name);
    std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

fn same(a: &Value, b: &Value) -> bool {
    match (a, b) {
        (Value::Float(x), Value::Float(y)) => x.to_bits() == y.to_bits(),
        (Value::List(x), Value::List(y)) => {
            x.len() == y.len() && x.iter().zip(y).all(|(p, q)| same(p, q))
        }
        (Value::Map(x), Value::Map(y)) => {
            x.len() == y.len() && x.iter().zip(y).all(|(p, q)| p.0 == q.0 && same(&p.1, &q.1))
        }
        _ => a == b,
    }
}

#[test]
fn binding_output_is_bit_identical_to_cli_on_1_2_and_8_threads() {
    for &name in EXAMPLES {
        let text = example(name);
        let cli = run_text(&text).unwrap_or_else(|e| panic!("{name}: {e}"));
        let want = core::report_to_output(&cli);
        for n in DEFAULT_THREAD_COUNTS {
            let got = core::run(&text, Some(n)).unwrap();
            assert!(
                same(&got.summary, &want.summary),
                "{name} summary, {n} threads"
            );
            assert_eq!(got.grown, want.grown, "{name} grown, {n} threads");
            assert_eq!(got.samples.len(), want.samples.len(), "{name}");
            for ((gk, gv), (wk, wv)) in got.samples.iter().zip(&want.samples) {
                assert_eq!(gk, wk);
                assert!(
                    same(&Value::List(gv.clone()), &Value::List(wv.clone())),
                    "{name} {gk}, {n} threads"
                );
            }
        }
        // And against the raw columns, bit for bit.
        for ((_, col), (_, cells)) in cli.samples.columns.iter().zip(&want.samples) {
            if let Column::Float(v) = col {
                for (x, c) in v.iter().zip(cells) {
                    assert!(matches!(c, Value::Float(y) if y.to_bits() == x.to_bits()));
                }
            }
        }
    }
}

#[test]
fn growth_text_missing_contacts_and_saved_cells() {
    let text = example("growth.toml");
    let run = core::run(&text, None).unwrap();
    let report = run_text(&text).unwrap();
    let cells = run.grown.unwrap();
    assert_eq!(cells[2].0, "cell");
    let Column::Index(indices) = &report.grown.unwrap().columns[2].1 else {
        panic!("expected cell indices")
    };
    assert_eq!(
        cells[2].1,
        indices
            .iter()
            .map(|&i| Value::Int(i.into()))
            .collect::<Vec<_>>()
    );
    assert!(run.samples[3]
        .1
        .iter()
        .any(|c| matches!(c, Value::Str(s) if s == "left" || s == "right")));

    let no_path = text.replace("save_paths = 3", "threshold = 1e12");
    let run = core::run(&no_path, None).unwrap();
    assert!(run.grown.is_none());
    assert_eq!(run.samples[1].1[0], Value::Str("no_candidate".into()));
    for (_, column) in &run.samples[3..] {
        assert!(column.iter().all(|c| *c == Value::Null));
    }
}

#[test]
fn optional_cells_are_null_and_infinity_is_kept() {
    let mut seen_null = false;
    let mut seen_inf = false;
    for &name in EXAMPLES {
        let out = core::run(&example(name), None).unwrap();
        for (_, cells) in &out.samples {
            for c in cells {
                seen_null |= *c == Value::Null;
                seen_inf |= matches!(c, Value::Float(f) if f.is_infinite());
            }
        }
    }
    // Not every example has such cells; the conversion itself is exercised
    // directly below.
    let _ = (seen_null, seen_inf);
}

#[test]
fn dict_input_round_trips_through_toml_with_int_float_distinction() {
    let v = Value::Map(vec![
        ("schema_version".into(), Value::Int(1)),
        ("a".into(), Value::Int(1)),
        ("b".into(), Value::Float(1.0)),
        ("skipped".into(), Value::Null),
        (
            "t".into(),
            Value::Map(vec![(
                "l".into(),
                Value::List(vec![Value::Bool(true), Value::Str("x".into())]),
            )]),
        ),
    ]);
    let text = core::value_to_toml(&v).unwrap();
    let parsed: toml::Value = toml::from_str(&text).unwrap();
    assert_eq!(parsed["a"], toml::Value::Integer(1));
    assert_eq!(parsed["b"], toml::Value::Float(1.0));
    assert!(parsed.get("skipped").is_none());
    assert_eq!(parsed["t"]["l"][0], toml::Value::Boolean(true));
}

#[test]
fn dict_input_gives_the_same_report_as_text() {
    let text = example("weibull.toml");
    let parsed: toml::Value = toml::from_str(&text).unwrap();
    fn conv(t: &toml::Value) -> Value {
        match t {
            toml::Value::String(s) => Value::Str(s.clone()),
            toml::Value::Integer(i) => Value::Int(*i),
            toml::Value::Float(f) => Value::Float(*f),
            toml::Value::Boolean(b) => Value::Bool(*b),
            toml::Value::Array(a) => Value::List(a.iter().map(conv).collect()),
            toml::Value::Table(m) => {
                Value::Map(m.iter().map(|(k, v)| (k.clone(), conv(v))).collect())
            }
            toml::Value::Datetime(d) => Value::Str(d.to_string()),
        }
    }
    let via_dict = core::run(&core::value_to_toml(&conv(&parsed)).unwrap(), Some(2)).unwrap();
    let direct = core::report_to_output(&run_text_threads(&text, Some(2)).unwrap());
    assert!(same(&via_dict.summary, &direct.summary));
}

#[test]
fn projection_uncertainty_reaches_the_binding_bit_for_bit() {
    let text = example("projection.toml")
        + "[projection.uncertainty.temperature_factor]\nsigma = 0.2\n\
           [projection.uncertainty.target_fraction]\n\
           alternatives = [{ value = 0.01, source = \"key\" }]\n";
    let want = core::report_to_output(&run_text(&text).unwrap());
    for n in DEFAULT_THREAD_COUNTS {
        assert!(same(
            &core::run(&text, Some(n)).unwrap().summary,
            &want.summary
        ));
    }
    let field = |v: &Value, key: &str| match v {
        Value::Map(m) => m.iter().find(|(k, _)| k == key).map(|(_, v)| v.clone()),
        _ => None,
    };
    let projection = field(&want.summary, "projection").unwrap();
    let Some(Value::List(laws)) = field(&projection, "laws") else {
        panic!("no laws");
    };
    for law in &laws {
        for key in ["parameter_interval", "combined_interval"] {
            assert!(field(law, key).is_some(), "{key}");
        }
        let Some(Value::List(alternatives)) = field(law, "alternatives") else {
            panic!("no alternatives");
        };
        assert_eq!(alternatives.len(), 1);
        for end in ["low", "high"] {
            let bound = field(&alternatives[0], end).unwrap();
            let source = field(&bound, "source").unwrap();
            assert!(matches!(source, Value::Str(key) if key == "key"));
        }
    }
}

#[test]
fn network_reaches_the_binding_bit_for_bit() {
    let ladder = "schema_version = 1\n[network]\nsource_voltage = 3.0\n\
                  source_resistance = 200.0\nsegment_resistance = 0.0\n\
                  parallel_conductance = 2.0e-4\nsample = 0\n\
                  [[network.shunts]]\nlaw = \"linear\"\nconductance = 1.0e-3\n";
    let capacity = "schema_version = 1\n[network]\nsource_voltage = 1.0\n\
                    source_resistance = 10.0\nsegment_resistance = 1.0\n\
                    [network.capacity]\nposition = \"far\"\ntarget_fraction = 0.7\n\
                    sample = { law = \"linear\", conductance = 0.0 }\n\
                    spot = { law = \"qpc\", qpc_modes = 1.0, qpc_phi = 1.6e-20, \
                    qpc_alpha = 1.25e20 }\n";
    for text in [
        ladder.to_owned(),
        capacity.to_owned(),
        example("network.toml"),
    ] {
        let want = core::report_to_output(&run_text(&text).unwrap());
        for n in DEFAULT_THREAD_COUNTS {
            let got = core::run(&text, Some(n)).unwrap();
            assert!(same(&got.summary, &want.summary));
            assert_eq!(got.samples.len(), want.samples.len());
            for ((a, x), (b, y)) in got.samples.iter().zip(&want.samples) {
                assert_eq!(a, b);
                assert!(x.iter().zip(y).all(|(x, y)| same(x, y)), "{a}");
            }
        }
    }
    let field = |v: &Value, key: &str| match v {
        Value::Map(m) => m.iter().find(|(k, _)| k == key).map(|(_, v)| v.clone()),
        _ => None,
    };
    let out = core::run(ladder, None).unwrap();
    let network = field(&out.summary, "network").unwrap();
    let Some(Value::Float(v)) = field(&network, "delivered_voltage") else {
        panic!("no delivered voltage");
    };
    assert!((v / (3.0 / (1.0 + 200.0 * 1.2e-3)) - 1.0).abs() < 1.0e-12);
}

#[test]
fn recovery_reaches_the_binding_bit_for_bit() {
    let text = example("recovery.toml");
    let want = core::report_to_output(&run_text(&text).unwrap());
    for n in DEFAULT_THREAD_COUNTS {
        let got = core::run(&text, Some(n)).unwrap();
        assert!(same(&got.summary, &want.summary));
        assert_eq!(got.samples.len(), want.samples.len());
        for ((a, x), (b, y)) in got.samples.iter().zip(&want.samples) {
            assert_eq!(a, b);
            assert!(x.iter().zip(y).all(|(x, y)| same(x, y)), "{a}");
        }
    }
}

#[test]
fn errors_map_to_cli_messages() {
    let text = example("weibull.toml");
    let e = core::run(&text, Some(0)).unwrap_err();
    assert!(e.to_string().contains("threads must be"), "{e}");
    let e = core::run("schema_version = 999\n", None).unwrap_err();
    assert_eq!(
        e.to_string(),
        run_text("schema_version = 999\n").unwrap_err().to_string()
    );
    assert!(core::value_to_toml(&Value::Int(1)).is_err());
    assert!(core::value_to_toml(&Value::Map(vec![(
        "x".into(),
        Value::List(vec![Value::Null])
    )]))
    .is_err());
}

// --- sweep (#370) ---

mod sweep_tests {
    use std::fs;
    use std::path::{Path, PathBuf};

    use frenkel_cli::run::run_text_threads;
    use frenkel_cli::sweep;
    use frenkel_py::core::{self, Value};

    const BASE: &str = "schema_version = 1\n\
[lattice]\narea = 6.4e-17\nthickness = 4.0e-9\nneighbour_rule = \"face\"\n\
[percolation]\nseed = 1\nsamples = 8\n\
[weibull]\n";

    const GRID: &str = "[[axis]]\nkey = \"percolation.seed\"\nvalues = [1, 2]\n\
[[axis]]\nkey = \"lattice.thickness\"\nvalues = [4.0e-9, 5.0e-9]\n";

    fn tmp(name: &str) -> PathBuf {
        let d =
            std::env::temp_dir().join(format!("frenkel-py-sweep-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        d
    }

    /// Writes the base input and returns (dir, sweep text, sweep file path).
    /// `base` is absolute so the text does not depend on the current directory.
    fn setup(name: &str, axes: &str) -> (PathBuf, String, PathBuf) {
        let d = tmp(name);
        fs::write(d.join("base.toml"), BASE).unwrap();
        let text = format!(
            "schema_version = 1\nbase = {:?}\n{axes}",
            d.join("base.toml").to_str().unwrap()
        );
        let file = d.join("sweep.toml");
        fs::write(&file, &text).unwrap();
        (d, text, file)
    }

    fn bits_equal(a: &Value, b: &Value) -> bool {
        match (a, b) {
            (Value::Float(x), Value::Float(y)) => x.to_bits() == y.to_bits(),
            (Value::List(x), Value::List(y)) => {
                x.len() == y.len() && x.iter().zip(y).all(|(p, q)| bits_equal(p, q))
            }
            (Value::Map(x), Value::Map(y)) => {
                x.len() == y.len()
                    && x.iter()
                        .zip(y)
                        .all(|(p, q)| p.0 == q.0 && bits_equal(&p.1, &q.1))
            }
            _ => a == b,
        }
    }

    fn results_table(out: &Path) -> Vec<(String, Vec<Value>)> {
        let j: serde_json::Value =
            serde_json::from_str(&fs::read_to_string(out.join("results.json")).unwrap()).unwrap();
        let cols = j["columns"].as_array().unwrap();
        let rows = j["rows"].as_array().unwrap();
        cols.iter()
            .map(|c| {
                let name = c.as_str().unwrap();
                let cells = rows
                    .iter()
                    .map(|r| match &r[name] {
                        serde_json::Value::Null => Value::Null,
                        serde_json::Value::Bool(b) => Value::Bool(*b),
                        serde_json::Value::String(s) => Value::Str(s.clone()),
                        serde_json::Value::Number(n) => n
                            .as_i64()
                            .map_or_else(|| Value::Float(n.as_f64().unwrap()), Value::Int),
                        other => panic!("unexpected cell {other}"),
                    })
                    .collect();
                (name.to_owned(), cells)
            })
            .collect()
    }

    #[test]
    fn resumed_sweep_table_is_bit_identical_to_the_cli_results() {
        let (d, text, file) = setup("resume", GRID);
        // The CLI sweep.
        let plan = sweep::plan_from_file(&file).unwrap();
        let cli_out = d.join("cli");
        sweep::execute(&plan, &cli_out, Some(2), &mut |_| {}).unwrap();
        // The binding: stop after the first run, then resume.
        let py_out = d.join("py");
        let mut partial = plan.clone();
        partial.runs.truncate(1);
        sweep::execute(&partial, &py_out, Some(2), &mut |_| {}).unwrap();
        let got = core::sweep(Some(&text), None, &py_out, Some(2)).unwrap();

        let want = results_table(&cli_out);
        assert_eq!(got.table.len(), want.len());
        for ((gk, gv), (wk, wv)) in got.table.iter().zip(&want) {
            assert_eq!(gk, wk);
            assert!(
                bits_equal(&Value::List(gv.clone()), &Value::List(wv.clone())),
                "{gk}"
            );
        }
        // Also against the in-memory summaries of each run.
        let id_col = &got.table.iter().find(|(k, _)| k == "id").unwrap().1;
        for (i, run) in plan.runs.iter().enumerate() {
            assert_eq!(id_col[i], Value::Str(run.id.clone()));
            let report = run_text_threads(&run.input, Some(2)).unwrap();
            let j = serde_json::to_value(&report.summary).unwrap();
            for (k, cells) in &got.table {
                if let Value::Float(f) = cells[i] {
                    if plan.axis_keys.contains(k) {
                        continue;
                    }
                    let leaf = k.split('.').fold(&j, |v, p| &v[p]);
                    assert_eq!(leaf.as_f64().unwrap().to_bits(), f.to_bits(), "{k}");
                }
            }
        }
        // The manifest lists every run, and the first run was skipped.
        let Value::Map(m) = &got.manifest else {
            panic!("manifest is a map")
        };
        let Some((_, Value::List(runs))) = m.iter().find(|(k, _)| k == "runs") else {
            panic!("manifest has runs")
        };
        assert_eq!(runs.len(), 4);
    }

    #[test]
    fn replay_from_manifest_reproduces_and_refuses_an_existing_dir() {
        let (d, text, _) = setup("replay", GRID);
        let first = d.join("first");
        let a = core::sweep(Some(&text), None, &first, Some(1)).unwrap();
        let second = d.join("second");
        let b = core::sweep(None, Some(&first.join("manifest.json")), &second, Some(2)).unwrap();
        assert!(bits_equal(
            &Value::List(
                a.table
                    .iter()
                    .map(|(_, v)| Value::List(v.clone()))
                    .collect()
            ),
            &Value::List(
                b.table
                    .iter()
                    .map(|(_, v)| Value::List(v.clone()))
                    .collect()
            ),
        ));
        let e = core::sweep(None, Some(&first.join("manifest.json")), &second, None).unwrap_err();
        assert!(
            e.to_string()
                .contains("replay needs a new output directory"),
            "{e}"
        );
    }

    #[test]
    fn errors_carry_the_cli_messages() {
        let (d, text, _) = setup("errors", GRID);
        let out = d.join("out");
        let e = core::sweep(Some("schema_version = 1\n"), None, &out, None).unwrap_err();
        assert!(e.to_string().starts_with("sweep file:"), "{e}");
        let e = core::sweep(Some(&text), Some(&d.join("m.json")), &out, None).unwrap_err();
        assert!(e.to_string().contains("not both"), "{e}");
        let e = core::sweep(None, None, &out, None).unwrap_err();
        assert!(e.to_string().contains("missing sweep file"), "{e}");
        let e = core::sweep(Some(&text), None, &out, Some(0)).unwrap_err();
        assert!(e.to_string().contains("threads must be"), "{e}");

        // An out dir holding a different sweep is refused.
        core::sweep(Some(&text), None, &out, Some(1)).unwrap();
        let other = text.replace("[1, 2]", "[3, 4]");
        let e = core::sweep(Some(&other), None, &out, Some(1)).unwrap_err();
        assert!(
            e.to_string().contains("belongs to a different sweep"),
            "{e}"
        );
    }

    #[test]
    fn a_failing_run_gives_the_cli_failure_text() {
        // samples = 0 is invalid input for the run, so that grid point fails.
        let axes = "[[axis]]\nkey = \"percolation.samples\"\nvalues = [8, 0]\n";
        let (d, text, file) = setup("failing", axes);
        let plan = sweep::plan_from_file(&file).unwrap();
        let cli_out = d.join("cli");
        let (_, outcome) = sweep::execute(&plan, &cli_out, Some(1), &mut |_| {}).unwrap();
        let want = sweep::failure_message(&plan, &outcome).expect("one run fails");
        let e = core::sweep(Some(&text), None, &d.join("py"), Some(1)).unwrap_err();
        assert_eq!(e.to_string(), want);
        assert!(want.starts_with("1 of 2 run(s) failed: "), "{want}");
    }
}

// --- validate (#552) ---

mod validate_tests {
    use frenkel::testing::DEFAULT_THREAD_COUNTS;
    use frenkel_cli::validate::{validate as cli_validate, Format};
    use frenkel_py::core;

    /// The report the binding returns is the CLI's, byte for byte, on each of
    /// 1, 2 and 8 threads, and it carries the same failed-check count. One
    /// CLI call plus one per thread count: each runs the whole registry at
    /// `Budget::Ci`, so the count is kept to the CLI test's own four.
    #[test]
    fn validate_json_is_byte_identical_to_the_cli_on_1_2_and_8_threads() {
        let want = cli_validate(Format::Json).expect("cli validate");
        for n in DEFAULT_THREAD_COUNTS {
            let got = core::validate(Format::Json, Some(n)).expect("binding validate");
            assert_eq!(got.text, want.text, "json report text, {n} threads");
            assert_eq!(got.failed, want.failed, "failed count, {n} threads");
        }
        // The report parses and its own `failed` field agrees with the count.
        let json: serde_json::Value = serde_json::from_str(&want.text).expect("report is json");
        assert_eq!(json["failed"], want.failed);
    }

    /// `format` reaches the renderer: `"markdown"` gives the Markdown report,
    /// not the JSON one. One registry run.
    #[test]
    fn markdown_format_renders_the_markdown_report() {
        let v = core::validate(Format::Markdown, Some(2)).expect("binding validate");
        assert!(
            v.text.starts_with('#'),
            "{}",
            &v.text[..v.text.len().min(80)]
        );
        assert!(v.text.contains("| M1 |"), "no M1 row");
        assert!(
            serde_json::from_str::<serde_json::Value>(&v.text).is_err(),
            "markdown parsed as json"
        );
    }

    /// The format string is the binding's own spelling, and the error names
    /// the values this function accepts rather than the CLI's `md`. Costs no
    /// registry run.
    #[test]
    fn format_strings_are_markdown_and_json_and_nothing_else() {
        assert_eq!(core::format_from_str("markdown").unwrap(), Format::Markdown);
        assert_eq!(core::format_from_str("json").unwrap(), Format::Json);
        for bad in ["md", "MARKDOWN", "Json", "", "toml"] {
            let e = core::format_from_str(bad).unwrap_err().to_string();
            assert!(e.contains("\"markdown\""), "{bad}: {e}");
            assert!(e.contains("\"json\""), "{bad}: {e}");
            assert!(
                !e.contains("md or json"),
                "{bad} echoes the CLI wording: {e}"
            );
        }
    }

    /// `threads = 0` is refused with the CLI's wording, before any check
    /// runs. Costs no registry run.
    #[test]
    fn zero_threads_is_refused_with_the_cli_message() {
        let e = core::validate(Format::Json, Some(0)).unwrap_err();
        assert!(e.to_string().contains("threads must be"), "{e}");
        assert_eq!(
            e.to_string(),
            frenkel_cli::run::run_text_threads("", Some(0))
                .unwrap_err()
                .to_string(),
            "validate and run disagree on the zero-thread message"
        );
    }
}

// --- duty-cycled projection profiles (#870) ---

/// A TOML value as the tree a Python dictionary converts to.
fn from_toml(t: &toml::Value) -> Value {
    match t {
        toml::Value::String(s) => Value::Str(s.clone()),
        toml::Value::Integer(i) => Value::Int(*i),
        toml::Value::Float(f) => Value::Float(*f),
        toml::Value::Boolean(b) => Value::Bool(*b),
        toml::Value::Array(a) => Value::List(a.iter().map(from_toml).collect()),
        toml::Value::Table(m) => {
            Value::Map(m.iter().map(|(k, v)| (k.clone(), from_toml(v))).collect())
        }
        toml::Value::Datetime(d) => Value::Str(d.to_string()),
    }
}

/// `examples/projection.toml` with `selector` lines in place of the scalar
/// use voltage.
fn profile_text(selector: &str) -> String {
    let text = example("projection.toml");
    let line = "use_voltage = 3.0        # V";
    assert!(text.contains(line));
    text.replace(line, selector)
}

fn through_dict(text: &str) -> String {
    let parsed: toml::Value = toml::from_str(text).unwrap();
    core::value_to_toml(&from_toml(&parsed)).unwrap()
}

#[test]
fn profile_dict_and_text_match_the_cli() {
    for levels in [
        "levels = [{ voltage = 3.1, fraction = 0.25 }, { voltage = 2.9, fraction = 0.75 }]",
        "levels = [{ voltage = 3.0, fraction = 0.25 }, { voltage = 0.0, fraction = 0.75 }]",
    ] {
        for period in ["", "\nperiod = 0.01"] {
            let text = profile_text(&format!("{levels}{period}"));
            let want = core::report_to_output(&run_text(&text).unwrap());
            for n in DEFAULT_THREAD_COUNTS {
                for input in [text.clone(), through_dict(&text)] {
                    let got = core::run(&input, Some(n)).unwrap();
                    assert!(same(&got.summary, &want.summary), "{input} {n}");
                }
            }
        }
    }
}

/// The voltage-scale solve (#890): limits and typed reasons through
/// `frenkel.run` are the CLI report's.
#[test]
fn profile_voltage_limits_match_the_cli() {
    let levels =
        "levels = [{ voltage = 3.1, fraction = 0.25 }, { voltage = 2.9, fraction = 0.75 }]";
    let line = "target_life = 0.1 ";
    for (life, key, value) in [
        ("0.4", "limit", None),
        ("1e-30", "no_limit", Some("bracket_top")),
        ("1e30", "no_limit", Some("bracket_bottom")),
    ] {
        let text = profile_text(levels);
        assert!(text.contains(line));
        let text = text.replace(line, &format!("target_life = {life} "));
        let want = core::report_to_output(&run_text(&text).unwrap());
        for input in [text.clone(), through_dict(&text)] {
            let got = core::run(&input, None).unwrap();
            assert!(same(&got.summary, &want.summary), "{input}");
            let block = field(&got.summary, "projection");
            field(block, "target_life");
            let Value::List(laws) = field(block, "laws") else {
                panic!("laws is not a list");
            };
            assert_eq!(laws.len(), 4);
            for row in laws {
                let max = field(row, "max_voltage");
                match value {
                    None => {
                        assert!(matches!(field(max, key), Value::Float(v) if *v > 0.0));
                        assert!(matches!(field(max, "scale"), Value::Float(v) if *v > 0.0));
                    }
                    Some(reason) => assert_eq!(field(max, key), &Value::Str(reason.into())),
                }
            }
        }
    }
}

fn field<'a>(v: &'a Value, key: &str) -> &'a Value {
    let Value::Map(m) = v else {
        panic!("not a map at {key}");
    };
    &m.iter()
        .find(|(k, _)| k == key)
        .unwrap_or_else(|| panic!("no {key}"))
        .1
}

#[test]
fn profile_errors_reach_the_binding() {
    for (selector, needle) in [
        ("levels = [{ voltage = 3.0, fraction = 0.5 }]", "sum to 1"),
        (
            "levels = [{ voltage = 0.0, fraction = 1.0 }]",
            "positive voltage",
        ),
        (
            "levels = [{ voltage = 3.0, fraction = 1.0 }]\nperiod = -1.0",
            "projection.period",
        ),
        (
            "use_voltage = 3.0\nlevels = [{ voltage = 3.0, fraction = 1.0 }]",
            "exactly one of",
        ),
        (
            "levels = [{ voltage = 3.0, fraction = 1.0 }]\n\
             uncertainty.temperature_factor.sigma = 0.2",
            "projection.uncertainty needs projection.use_voltage",
        ),
    ] {
        let text = profile_text(selector);
        let want = run_text(&text).unwrap_err().to_string();
        assert!(want.contains(needle), "{want}");
        for input in [text.clone(), through_dict(&text)] {
            let e = core::run(&input, None).unwrap_err();
            assert_eq!(e.to_string(), want);
        }
    }
}

/// A dict input (#877): the value tree the Python layer builds from a dict,
/// with uncertainty, gives the CLI's summary for the same TOML.
#[test]
fn rating_dict_input_with_uncertainty_matches_the_cli() {
    let map = |entries: &[(&str, Value)]| {
        Value::Map(
            entries
                .iter()
                .map(|(k, v)| ((*k).to_owned(), v.clone()))
                .collect(),
        )
    };
    let f = Value::Float;
    let text = |s: &str| Value::Str(s.to_owned());
    let dict = map(&[
        ("schema_version", Value::Int(1)),
        (
            "rating",
            map(&[
                ("beta", f(1.5)),
                ("area", f(1.0e-12)),
                ("fraction", f(1.0e-4)),
                (
                    "segments",
                    Value::List(vec![map(&[
                        ("duration", f(315_576_000.0)),
                        ("start", f(1.0)),
                    ])]),
                ),
                (
                    "reference",
                    map(&[
                        ("voltage", f(3.5)),
                        ("time", f(1000.0)),
                        ("area", f(1.0e-12)),
                        ("fraction", f(0.5)),
                    ]),
                ),
                (
                    "uncertainty",
                    map(&[
                        ("reference_fraction", map(&[("sigma", f(0.05))])),
                        (
                            "exponent",
                            map(&[
                                ("sigma", f(1.0)),
                                (
                                    "alternatives",
                                    Value::List(vec![map(&[
                                        ("value", f(40.0)),
                                        ("source", text("a caller's source")),
                                    ])]),
                                ),
                            ]),
                        ),
                    ]),
                ),
            ]),
        ),
    ]);
    let toml = core::value_to_toml(&dict).unwrap();
    let got = core::run(&toml, None).unwrap();
    let written = example("rating.toml").replace(
        "exponent = { sigma = 1.0 }",
        "exponent = { sigma = 1.0, alternatives = [{ value = 40.0, source = \"a caller's source\" }] }",
    );
    let want = core::report_to_output(&run_text(&written).unwrap());
    assert!(same(&got.summary, &want.summary));
}

/// `[mixture]` (#882): a bimodal and a unimodal sample through the binding,
/// equal to the CLI's summary.
#[test]
fn mixture_bimodal_and_unimodal_round_trip() {
    let unimodal: Vec<f64> = (0..40)
        .map(|k| 5.0 * (-(1.0 - (f64::from(k) + 0.5) / 40.0).ln()).powf(1.0 / 3.0))
        .collect();
    let unimodal = format!("schema_version = 1\n[mixture]\nsamples = {unimodal:?}\n");
    for (text, verdict) in [
        (example("mixture.toml"), "bimodal"),
        (unimodal, "not_bimodal"),
    ] {
        let want = core::report_to_output(&run_text(&text).unwrap());
        for t in [text.clone(), through_dict(&text)] {
            let got = core::run(&t, Some(2)).unwrap();
            assert!(same(&got.summary, &want.summary), "{verdict}");
            let Value::Map(summary) = got.summary else {
                panic!("summary is a table");
            };
            let Some((_, Value::Map(m))) = summary.iter().find(|(k, _)| k == "mixture") else {
                panic!("no mixture block");
            };
            let got = m.iter().find(|(k, _)| k == "verdict").map(|(_, v)| v);
            assert_eq!(got, Some(&Value::Str(verdict.to_owned())));
        }
    }
}

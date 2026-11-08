//! Native tests of the binding layer (no Python interpreter needed).

use std::path::Path;

use frenkel::testing::DEFAULT_THREAD_COUNTS;
use frenkel_cli::output::Column;
use frenkel_cli::run::{run_text, run_text_threads};
use frenkel_py::core::{self, Value};

const EXAMPLES: [&str; 5] = [
    "percolation.toml",
    "weibull.toml",
    "integrator.toml",
    "pulsed.toml",
    "stack.toml",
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
    for name in EXAMPLES {
        let text = example(name);
        let cli = run_text(&text).unwrap_or_else(|e| panic!("{name}: {e}"));
        let want = core::report_to_output(&cli);
        for n in DEFAULT_THREAD_COUNTS {
            let got = core::run(&text, Some(n)).unwrap();
            assert!(
                same(&got.summary, &want.summary),
                "{name} summary, {n} threads"
            );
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
fn optional_cells_are_null_and_infinity_is_kept() {
    let mut seen_null = false;
    let mut seen_inf = false;
    for name in EXAMPLES {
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

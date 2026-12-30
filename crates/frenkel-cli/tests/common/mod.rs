//! Helpers shared by the integration tests (`mod common;`).
//!
//! Each test crate compiles this module on its own and uses a subset.
#![allow(dead_code)]

use std::path::Path;

use frenkel_cli::run::run_text;
use serde_json::Value;

/// The text of the file `name` in `examples/`.
pub fn example(name: &str) -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../examples")
        .join(name);
    std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

/// Runs the input `text` and parses its `summary.json`.
pub fn summary(text: &str) -> Value {
    serde_json::from_str(&run_text(text).unwrap().summary_json()).unwrap()
}

/// The error message of an input that must be refused.
pub fn err(text: &str) -> String {
    match run_text(text) {
        Ok(_) => panic!("expected an error"),
        Err(e) => e.to_string(),
    }
}

/// The cells of the column `name` of `csv`.
pub fn column(csv: &str, name: &str) -> Vec<String> {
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

/// The entry `name` of the `parameters` array of a summary.
pub fn param<'a>(json: &'a Value, name: &str) -> &'a Value {
    json["parameters"]
        .as_array()
        .unwrap()
        .iter()
        .find(|p| p["name"] == name)
        .unwrap_or_else(|| panic!("no parameter {name}"))
}

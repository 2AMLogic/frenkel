//! The pyo3-free half of the bindings: input normalisation and the
//! `Report` -> plain value tree conversion. The input is parsed and run by
//! `frenkel-cli` (`run_text_threads`); nothing here re-implements it.

use frenkel_cli::output::{Column, Report};
use frenkel_cli::run::run_text_threads;
use frenkel_cli::CliError;

/// A plain value tree, the common ground between Rust and Python objects.
#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    /// `None` / absent cell.
    Null,
    /// Boolean.
    Bool(bool),
    /// Integer (kept distinct from `Float`: TOML `1` vs `1.0`).
    Int(i64),
    /// Float, including `inf`.
    Float(f64),
    /// String.
    Str(String),
    /// List.
    List(Vec<Value>),
    /// Table with string keys, in order.
    Map(Vec<(String, Value)>),
}

/// The result of a run as plain values.
#[derive(Debug, Clone, PartialEq)]
pub struct RunOutput {
    /// Same content as `summary.json`.
    pub summary: Value,
    /// Column name to cells; absent optional cells are `Null`.
    pub samples: Vec<(String, Vec<Value>)>,
}

/// Serialises a value tree to TOML text for the CLI's parser. `Null` entries
/// of a table are skipped (TOML has no null); a `Null` in a list is refused.
///
/// # Errors
///
/// [`CliError::Invalid`] for a non-table root, a null in a list, or a value
/// TOML cannot hold (non-finite float).
pub fn value_to_toml(v: &Value) -> Result<String, CliError> {
    let Value::Map(_) = v else {
        return Err(CliError::Invalid("input must be a table".to_owned()));
    };
    let t = to_toml_value(v)?.ok_or_else(|| CliError::Invalid("empty input".to_owned()))?;
    toml::to_string(&t).map_err(|e| CliError::Invalid(format!("input: {e}")))
}

fn to_toml_value(v: &Value) -> Result<Option<toml::Value>, CliError> {
    Ok(Some(match v {
        Value::Null => return Ok(None),
        Value::Bool(b) => toml::Value::Boolean(*b),
        Value::Int(i) => toml::Value::Integer(*i),
        Value::Float(f) => toml::Value::Float(*f),
        Value::Str(s) => toml::Value::String(s.clone()),
        Value::List(items) => {
            let mut out = Vec::with_capacity(items.len());
            for i in items {
                out.push(
                    to_toml_value(i)?
                        .ok_or_else(|| CliError::Invalid("input: null inside a list".to_owned()))?,
                );
            }
            toml::Value::Array(out)
        }
        Value::Map(entries) => {
            let mut t = toml::map::Map::new();
            for (k, x) in entries {
                if let Some(x) = to_toml_value(x)? {
                    t.insert(k.clone(), x);
                }
            }
            toml::Value::Table(t)
        }
    }))
}

fn from_json(j: &serde_json::Value) -> Value {
    match j {
        serde_json::Value::Null => Value::Null,
        serde_json::Value::Bool(b) => Value::Bool(*b),
        serde_json::Value::Number(n) => n
            .as_i64()
            .map_or_else(|| Value::Float(n.as_f64().unwrap_or(f64::NAN)), Value::Int),
        serde_json::Value::String(s) => Value::Str(s.clone()),
        serde_json::Value::Array(a) => Value::List(a.iter().map(from_json).collect()),
        serde_json::Value::Object(o) => {
            Value::Map(o.iter().map(|(k, x)| (k.clone(), from_json(x))).collect())
        }
    }
}

fn column_cells(c: &Column) -> Vec<Value> {
    match c {
        Column::Index(v) | Column::Count(v) => {
            v.iter().map(|x| Value::Int(i64::from(*x))).collect()
        }
        Column::OptionalIndex(v) => v
            .iter()
            .map(|x| {
                x.map_or(Value::Null, |i| {
                    Value::Int(i64::try_from(i).unwrap_or(i64::MAX))
                })
            })
            .collect(),
        Column::Float(v) => v.iter().map(|x| Value::Float(*x)).collect(),
        Column::OptionalFloat(v) => v
            .iter()
            .map(|x| x.map_or(Value::Null, Value::Float))
            .collect(),
        Column::Flag(v) => v.iter().map(|x| Value::Bool(*x)).collect(),
    }
}

/// Converts a report to plain values.
///
/// # Panics
///
/// Never: the summary serialises to JSON (see `Report::summary_json`).
#[must_use]
pub fn report_to_output(report: &Report) -> RunOutput {
    let j = serde_json::to_value(&report.summary).expect("summary serialises");
    RunOutput {
        summary: from_json(&j),
        samples: report
            .samples
            .columns
            .iter()
            .map(|(h, c)| (h.to_string(), column_cells(c)))
            .collect(),
    }
}

/// Runs TOML `text` on `threads` workers (`None`: global pool).
///
/// # Errors
///
/// Any [`CliError`] from parsing or running.
pub fn run(text: &str, threads: Option<usize>) -> Result<RunOutput, CliError> {
    Ok(report_to_output(&run_text_threads(text, threads)?))
}

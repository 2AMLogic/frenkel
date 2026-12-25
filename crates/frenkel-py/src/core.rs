//! The pyo3-free half of the bindings: input normalisation and the
//! `Report` -> plain value tree conversion. The input is parsed and run by
//! `frenkel-cli` (`run_text_threads`); nothing here re-implements it. The
//! validation registry is likewise `frenkel-cli`'s (`validate_threads`), at
//! the same `Budget::Ci` the command line uses.

use std::path::Path;

use frenkel_cli::output::{Column, Report, SampleTable};
use frenkel_cli::run::run_text_threads;
use frenkel_cli::validate::{validate_threads, Format, Validation};
use frenkel_cli::{sweep as cli_sweep, CliError};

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
    /// Same columns as `grown.csv` when growth paths were requested.
    pub grown: Option<Vec<(String, Vec<Value>)>>,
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
        Column::Text(v) => v
            .iter()
            .map(|x| x.clone().map_or(Value::Null, Value::Str))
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
    let columns = |table: &SampleTable| {
        table
            .columns
            .iter()
            .map(|(h, c)| (h.to_string(), column_cells(c)))
            .collect()
    };
    RunOutput {
        summary: from_json(&j),
        samples: columns(&report.samples),
        grown: report.grown.as_ref().map(columns),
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

/// The result of a sweep as plain values.
#[derive(Debug, Clone, PartialEq)]
pub struct SweepOutput {
    /// Column name to cells, in the order of `results.json`.
    pub table: Vec<(String, Vec<Value>)>,
    /// Same content as `manifest.json`.
    pub manifest: Value,
}

fn read_json(path: &Path) -> Result<serde_json::Value, CliError> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| CliError::Invalid(format!("{}: {e}", path.display())))?;
    serde_json::from_str(&text).map_err(|e| CliError::Invalid(format!("{}: {e}", path.display())))
}

/// Column-major table from the `results.json` the sweep driver wrote.
fn table_from_results(j: &serde_json::Value) -> Result<Vec<(String, Vec<Value>)>, CliError> {
    let bad = || CliError::Invalid("results.json: unexpected layout".to_owned());
    let columns = j["columns"].as_array().ok_or_else(bad)?;
    let rows = j["rows"].as_array().ok_or_else(bad)?;
    columns
        .iter()
        .map(|c| {
            let name = c.as_str().ok_or_else(bad)?;
            let cells = rows.iter().map(|r| from_json(&r[name])).collect();
            Ok((name.to_owned(), cells))
        })
        .collect()
}

/// Runs a sweep like `frenkel-cli sweep`, or replays a manifest like
/// `frenkel-cli sweep --from-manifest`, into `out_dir`, and returns the
/// collected table and the manifest.
///
/// Exactly one of `spec` (sweep-file TOML text, whose `base` is read
/// relative to the current directory) and `from_manifest` is given. Resume
/// is the driver's: runs whose outputs verify are skipped.
///
/// # Errors
///
/// The CLI's error for the same input, with the CLI's message: usage errors,
/// an invalid spec, an `out_dir` holding a different sweep, failed runs
/// (the table and manifest are still written to `out_dir`), or a replay
/// that differs from the manifest.
pub fn sweep(
    spec: Option<&str>,
    from_manifest: Option<&Path>,
    out_dir: &Path,
    threads: Option<usize>,
) -> Result<SweepOutput, CliError> {
    if threads == Some(0) {
        return Err(CliError::Usage(
            "threads must be a positive integer".to_owned(),
        ));
    }
    let mut progress = |_: &str| {};
    match (spec, from_manifest) {
        (Some(_), Some(_)) => Err(CliError::Usage(
            "give a sweep file or from_manifest, not both".to_owned(),
        )),
        (None, None) => Err(CliError::Usage("missing sweep file".to_owned())),
        (Some(text), None) => {
            let plan = cli_sweep::plan_from_text(text, Path::new(""))?;
            let (_, outcome) = cli_sweep::execute(&plan, out_dir, threads, &mut progress)?;
            if let Some(m) = cli_sweep::failure_message(&plan, &outcome) {
                return Err(CliError::Run(m));
            }
            collect(out_dir)
        }
        (None, Some(m)) => {
            let r = cli_sweep::replay(m, out_dir, threads, &mut progress)?;
            if let Some(msg) = cli_sweep::mismatch_message(&r) {
                return Err(CliError::Run(msg));
            }
            collect(out_dir)
        }
    }
}

fn collect(out_dir: &Path) -> Result<SweepOutput, CliError> {
    Ok(SweepOutput {
        table: table_from_results(&read_json(&out_dir.join("results.json"))?)?,
        manifest: from_json(&read_json(&out_dir.join("manifest.json"))?),
    })
}

// --- validate (#552) ---

/// Maps the binding's `format` string to a [`Format`].
///
/// The binding spells the formats in full (`"markdown"`, `"json"`) where the
/// command line takes `md`; the error names the values accepted here rather
/// than the CLI's, so it cannot suggest a spelling this function refuses.
///
/// # Errors
///
/// [`CliError::Usage`] for any other string.
pub fn format_from_str(format: &str) -> Result<Format, CliError> {
    match format {
        "markdown" => Ok(Format::Markdown),
        "json" => Ok(Format::Json),
        other => Err(CliError::Usage(format!(
            "format must be \"markdown\" or \"json\", not {other:?}"
        ))),
    }
}

/// Runs the validation registry like `frenkel-cli validate`, at the same
/// CI-sized budget, and returns the rendered report with the number of
/// failed checks.
///
/// The registry, the budget and the renderers are `frenkel-cli`'s
/// ([`validate_threads`]); nothing here re-implements them, so the text is
/// byte-identical to the report the command line writes for the same build.
/// The thread count changes no byte of it.
///
/// Unlike [`sweep`], a failing check is **not** an error: the command line
/// writes the report to disk before it exits non-zero, and this function has
/// nowhere to write it, so the verdict is carried back in
/// [`Validation::failed`] instead of being raised. A caller checks
/// `failed > 0`.
///
/// # Errors
///
/// [`CliError::Run`] if a library call fails, if the pool cannot be built,
/// or if `threads == Some(0)`.
pub fn validate(format: Format, threads: Option<usize>) -> Result<Validation, CliError> {
    validate_threads(format, threads)
}

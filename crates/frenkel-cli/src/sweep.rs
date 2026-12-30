//! The sweep driver: a base input plus named axes, expanded to a grid of
//! runs, with a manifest, resume, replay and a collected table. The contract
//! is in `docs/design/m6-cli.md`, "Sweep".
//!
//! Every run uses the same runner as `frenkel-cli run`, with its resolved
//! input and the damage export captured when the grid was planned.

use std::collections::{BTreeMap, HashMap};
use std::path::Path;
use std::time::Instant;

use serde::{Deserialize, Serialize};

use crate::error::CliError;
use crate::input::Input;
use crate::run::structure::read_structure_file;
use crate::run::{execute_with_files, read_export_file, write_report};
use crate::sha256_hex;

/// `manifest_version` written and accepted.
pub const MANIFEST_VERSION: u32 = 1;
/// `schema_version` of the sweep file.
pub const SWEEP_SCHEMA_VERSION: i64 = 1;
/// Length of a run id, in hex digits of the input's SHA-256.
const ID_LEN: usize = 12;
/// The commit the CLI was built from (`build.rs`).
const COMMIT: &str = env!("FRENKEL_CLI_COMMIT");
/// Output files of a run that the manifest hashes.
const OUTPUT_FILES: [&str; 4] = [
    "summary.json",
    "samples.csv",
    "grown.csv",
    "model_selection.csv",
];

fn io_err(what: &Path, e: &std::io::Error) -> CliError {
    CliError::Io(format!("{}: {e}", what.display()))
}

/// Process CPU time in seconds (user + system, all threads), read from
/// `/proc/self/stat` (`USER_HZ` is 100 on Linux). `None` where that file is
/// missing: the crate forbids `unsafe`, so there is no syscall wrapper.
fn process_cpu_seconds() -> Option<f64> {
    let s = std::fs::read_to_string("/proc/self/stat").ok()?;
    let rest = s.rsplit_once(')')?.1;
    let f: Vec<&str> = rest.split_whitespace().collect();
    // Fields 14 and 15 (utime, stime); `rest` starts at field 3.
    let user: u64 = f.get(11)?.parse().ok()?;
    let sys: u64 = f.get(12)?.parse().ok()?;
    #[allow(clippy::cast_precision_loss)]
    Some((user + sys) as f64 / 100.0)
}

/// The sweep file, `schema_version = 1`.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct SweepFile {
    schema_version: i64,
    /// Base input, relative to the sweep file.
    base: String,
    #[serde(default)]
    axis: Vec<AxisSpec>,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct AxisSpec {
    key: String,
    values: Vec<toml::Value>,
}

/// Original UTF-8 export bytes, or the failure to obtain them at planning time.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ExportSnapshot {
    /// Complete export, including the producer header.
    Csv(String),
    /// Affected grid points replay the same file read failure.
    ReadError(String),
}

impl ExportSnapshot {
    fn fingerprint(&self) -> String {
        match self {
            Self::Csv(csv) => sha256_hex(csv.as_bytes()),
            Self::ReadError(error) => format!("error-{}", sha256_hex(error.as_bytes())),
        }
    }
}

/// Original text of a structure file, or the failure to obtain it at
/// planning time.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum StructureSnapshot {
    /// The complete file.
    Json(String),
    /// Affected grid points replay the same file read failure.
    ReadError(String),
}

impl StructureSnapshot {
    fn fingerprint(&self) -> String {
        match self {
            Self::Json(text) => sha256_hex(text.as_bytes()),
            Self::ReadError(error) => format!("error-{}", sha256_hex(error.as_bytes())),
        }
    }
}

/// The structure files an input refers to, `[stack]` first.
fn structure_paths(table: &toml::Table) -> impl Iterator<Item = &str> {
    ["stack", "stack_mc"]
        .into_iter()
        .filter_map(|section| table.get(section)?.get("structure")?.as_str())
}

fn export_path(table: &toml::Table) -> Option<&str> {
    table.get("radiation")?.get("damage_export")?.as_str()
}

/// The hash of the resolved text and of every file it refers to (the damage
/// export, then the structure files).
fn input_hash<'a>(input: &str, fingerprints: impl IntoIterator<Item = &'a str>) -> String {
    let mut all = input.to_owned();
    for hash in fingerprints {
        all.push('\0');
        all.push_str(hash);
    }
    sha256_hex(all.as_bytes())
}

/// One run of the grid.
#[derive(Debug, Clone)]
pub struct PlannedRun {
    /// First 12 hex digits of the input hash.
    pub id: String,
    /// Position in the grid (declared axis order, last axis fastest).
    pub index: usize,
    /// The axis values of this run, by axis key.
    pub axes: BTreeMap<String, serde_json::Value>,
    /// The resolved input text.
    pub input: String,
    /// Hash of the resolved text and its captured files, if any.
    pub input_hash: String,
}

/// The expanded grid.
#[derive(Debug, Clone)]
pub struct Plan {
    /// Hash of the base, axes and referenced exports.
    pub sweep_hash: String,
    /// Axis keys in declared order.
    pub axis_keys: Vec<String>,
    /// The runs in grid order.
    pub runs: Vec<PlannedRun>,
    /// One snapshot per export path as written in the resolved inputs.
    damage_exports: BTreeMap<String, ExportSnapshot>,
    /// One snapshot per structure-file path as written.
    structure_files: BTreeMap<String, StructureSnapshot>,
}

/// Sets the parsed dotted path in `table`, creating missing tables on the way.
fn set_path(
    table: &mut toml::Table,
    key: &str,
    parts: &[toml_edit::Key],
    value: toml::Value,
) -> Result<(), CliError> {
    let (last, parents) = parts.split_last().expect("validated non-empty path");
    let mut cur = table;
    for p in parents {
        let p = p.get();
        let next = cur
            .entry(p.to_owned())
            .or_insert_with(|| toml::Value::Table(toml::Table::new()));
        cur = next.as_table_mut().ok_or_else(|| {
            CliError::Invalid(format!(
                "axis `{key}`: `{p}` in the base input is not a table"
            ))
        })?;
    }
    cur.insert(last.get().to_owned(), value);
    Ok(())
}

fn to_json(v: &toml::Value) -> serde_json::Value {
    serde_json::to_value(v).expect("a TOML value converts to JSON")
}

/// Expands `base` and `axes` to the Cartesian grid.
fn expand(base: &toml::Table, axes: &[AxisSpec], base_dir: &Path) -> Result<Plan, CliError> {
    let mut paths = Vec::with_capacity(axes.len());
    for a in axes {
        let path = toml_edit::Key::parse(&a.key).map_err(|e| {
            CliError::Invalid(format!("axis `{}`: invalid TOML dotted path: {e}", a.key))
        })?;
        if path.is_empty() || path.iter().any(|part| part.get().is_empty()) {
            return Err(CliError::Invalid(format!(
                "axis `{}`: key must be a dotted path with no empty part",
                a.key
            )));
        }
        if paths.contains(&path) {
            return Err(CliError::Invalid(format!(
                "axis `{}` is declared twice",
                a.key
            )));
        }
        paths.push(path);
        if a.values.is_empty() {
            return Err(CliError::Invalid(format!("axis `{}` has no values", a.key)));
        }
    }
    let mut canonical =
        toml::to_string(base).map_err(|e| CliError::Invalid(format!("base input: {e}")))?;
    for a in axes {
        let vals: Vec<serde_json::Value> = a.values.iter().map(to_json).collect();
        canonical.push_str(&format!(
            "\n[axis] {} = {}",
            a.key,
            serde_json::Value::Array(vals)
        ));
    }
    let mut damage_exports = BTreeMap::new();
    let mut fingerprints = BTreeMap::new();
    let mut structure_files = BTreeMap::new();
    let mut structure_hashes: BTreeMap<String, String> = BTreeMap::new();

    let total: usize = axes
        .iter()
        .try_fold(1_usize, |n, a| n.checked_mul(a.values.len()))
        .ok_or_else(|| CliError::Invalid("the grid has too many runs".to_owned()))?;
    let mut runs: Vec<PlannedRun> = Vec::with_capacity(total);
    let mut by_id: HashMap<String, usize> = HashMap::new();
    for index in 0..total {
        let mut rem = index;
        let mut picks = vec![0_usize; axes.len()];
        for (slot, a) in picks.iter_mut().zip(axes).rev() {
            *slot = rem % a.values.len();
            rem /= a.values.len();
        }
        let mut table = base.clone();
        let mut axis_values = BTreeMap::new();
        for ((a, path), &p) in axes.iter().zip(&paths).zip(&picks) {
            set_path(&mut table, &a.key, path, a.values[p].clone())?;
            axis_values.insert(a.key.clone(), to_json(&a.values[p]));
        }
        let input = toml::to_string(&table)
            .map_err(|e| CliError::Invalid(format!("resolved input of run {index}: {e}")))?;
        // Capture each path once, after applying axes and before computing identity.
        let fingerprint = export_path(&table).map(|path| {
            fingerprints
                .entry(path.to_owned())
                .or_insert_with(|| {
                    let snapshot = match read_export_file(path, Some(base_dir)) {
                        Ok(csv) => ExportSnapshot::Csv(csv),
                        Err(e) => ExportSnapshot::ReadError(e.to_string()),
                    };
                    let hash = snapshot.fingerprint();
                    damage_exports.insert(path.to_owned(), snapshot);
                    hash
                })
                .as_str()
        });
        for path in structure_paths(&table) {
            structure_hashes.entry(path.to_owned()).or_insert_with(|| {
                let snapshot = match read_structure_file(path, Some(base_dir)) {
                    Ok(text) => StructureSnapshot::Json(text),
                    Err(e) => StructureSnapshot::ReadError(e.to_string()),
                };
                let hash = snapshot.fingerprint();
                structure_files.insert(path.to_owned(), snapshot);
                hash
            });
        }
        let structures = structure_paths(&table).map(|p| structure_hashes[p].as_str());
        let input_hash = input_hash(&input, fingerprint.into_iter().chain(structures));
        let id = input_hash[..ID_LEN].to_owned();
        if let Some(&first) = by_id.get(&id) {
            let keys: Vec<&str> = axes.iter().map(|a| a.key.as_str()).collect();
            return Err(CliError::Invalid(format!(
                "grid points {first} and {index} resolve to the same input (id {id}); \
                 duplicate values on axes [{}]",
                keys.join(", ")
            )));
        }
        by_id.insert(id.clone(), index);
        runs.push(PlannedRun {
            id,
            index,
            axes: axis_values,
            input,
            input_hash,
        });
    }
    for (path, hash) in fingerprints {
        canonical.push_str(&format!("\0{path}\0{hash}"));
    }
    for (path, hash) in structure_hashes {
        canonical.push_str(&format!("\0{path}\0{hash}"));
    }
    Ok(Plan {
        sweep_hash: sha256_hex(canonical.as_bytes()),
        damage_exports,
        structure_files,
        axis_keys: axes.iter().map(|a| a.key.clone()).collect(),
        runs,
    })
}

/// Reads the sweep file at `path` and its base input, and expands the grid.
///
/// # Errors
///
/// A file that cannot be read, a malformed or unsupported sweep file, a bad
/// axis path, or duplicate grid points.
pub fn plan_from_file(path: &Path) -> Result<Plan, CliError> {
    let text = std::fs::read_to_string(path).map_err(|e| io_err(path, &e))?;
    plan_from_text(&text, path.parent().unwrap_or_else(|| Path::new("")))
}

/// Parses sweep-file `text`, reads its base input (the `base` key, relative
/// to `base_dir`) and expands the grid. [`plan_from_file`] is this with the
/// file's directory as `base_dir`.
///
/// # Errors
///
/// A malformed or unsupported sweep file, a base input that cannot be read
/// or parsed, a bad axis path, or duplicate grid points.
pub fn plan_from_text(text: &str, base_dir: &Path) -> Result<Plan, CliError> {
    let spec: SweepFile = toml::from_str(text)
        .map_err(|e| CliError::Invalid(format!("sweep file: {}", e.to_string().trim_end())))?;
    if spec.schema_version != SWEEP_SCHEMA_VERSION {
        return Err(CliError::SchemaVersion(format!(
            "sweep file: schema_version {} is not supported (expected {SWEEP_SCHEMA_VERSION})",
            spec.schema_version
        )));
    }
    let base_path = base_dir.join(&spec.base);
    let base_text = std::fs::read_to_string(&base_path).map_err(|e| io_err(&base_path, &e))?;
    let base: toml::Table = toml::from_str(&base_text).map_err(|e| {
        CliError::Parse(format!(
            "{}: {}",
            base_path.display(),
            e.to_string().trim_end()
        ))
    })?;
    expand(
        &base,
        &spec.axis,
        base_path.parent().unwrap_or_else(|| Path::new("")),
    )
}

/// The engine that wrote a manifest.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Engine {
    /// `frenkel::version()`.
    pub version: String,
    /// Git commit of the build, or `unknown`.
    pub commit: String,
}

/// One run in the manifest.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RunEntry {
    /// Content-addressed id.
    pub id: String,
    /// Grid position.
    pub index: usize,
    /// Axis values of the run.
    pub axes: BTreeMap<String, serde_json::Value>,
    /// SHA-256 of the resolved input, including its export fingerprint when present.
    pub input_hash: String,
    /// The resolved input text, so a replay needs the manifest alone.
    pub input: String,
    /// `seed`, `first_sample` and `samples` of each of `percolation`,
    /// `integrator`, `stack_mc`, `growth` and `gap` the input has (`null`
    /// when absent).
    pub seeds: BTreeMap<String, BTreeMap<String, serde_json::Value>>,
    /// `ok` or `failed`.
    pub status: String,
    /// The message of a failed run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
    /// SHA-256 of each output file written, by file name.
    pub output_hashes: BTreeMap<String, String>,
    /// Wall-clock seconds.
    pub wall_s: f64,
    /// Process CPU seconds (all threads), `null` where unavailable.
    pub cpu_s: Option<f64>,
}

/// `manifest.json`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Manifest {
    /// [`MANIFEST_VERSION`].
    pub manifest_version: u32,
    /// The engine.
    pub engine: Engine,
    /// Hash of the sweep spec, base and referenced exports.
    pub sweep_hash: String,
    /// `--threads` as passed, `null` when not.
    pub threads: Option<usize>,
    /// Axis keys in declared order.
    pub axis_keys: Vec<String>,
    /// The runs finished so far, in grid order.
    pub runs: Vec<RunEntry>,
    /// Export contents shared by all runs using the same path.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub damage_exports: BTreeMap<String, ExportSnapshot>,
    /// Structure-file contents shared by all runs using the same path.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub structure_files: BTreeMap<String, StructureSnapshot>,
}

/// What a sweep did.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SweepOutcome {
    /// Ids computed in this invocation.
    pub computed: Vec<String>,
    /// Ids skipped because their outputs verified.
    pub skipped: Vec<String>,
    /// Ids and messages of runs that failed.
    pub failed: Vec<(String, String)>,
}

fn seeds_of(input: &str) -> BTreeMap<String, BTreeMap<String, serde_json::Value>> {
    let mut out = BTreeMap::new();
    let Ok(table) = toml::from_str::<toml::Table>(input) else {
        return out;
    };
    for section in ["percolation", "integrator", "stack_mc", "growth", "gap"] {
        if let Some(t) = table.get(section).and_then(toml::Value::as_table) {
            let m = ["seed", "first_sample", "samples"]
                .iter()
                .map(|k| {
                    let v = t.get(*k).map_or(serde_json::Value::Null, to_json);
                    ((*k).to_owned(), v)
                })
                .collect();
            out.insert(section.to_owned(), m);
        }
    }
    out
}

/// Writes `text` to `path` through a temporary file and a rename.
fn write_atomic(path: &Path, text: &str) -> Result<(), CliError> {
    let mut tmp = path.as_os_str().to_owned();
    tmp.push(".tmp");
    let tmp = std::path::PathBuf::from(tmp);
    std::fs::write(&tmp, text).map_err(|e| io_err(&tmp, &e))?;
    std::fs::rename(&tmp, path).map_err(|e| io_err(path, &e))
}

fn run_dir(out: &Path, id: &str) -> std::path::PathBuf {
    out.join("runs").join(id)
}

/// Whether the run's recorded outputs are on disk and hash as recorded.
fn verified(out: &Path, e: &RunEntry, planned: &PlannedRun) -> bool {
    if e.status != "ok" || e.input_hash != planned.input_hash || e.input != planned.input {
        return false;
    }
    if !e.output_hashes.contains_key("summary.json") {
        return false;
    }
    e.output_hashes.iter().all(|(name, h)| {
        std::fs::read(run_dir(out, &e.id).join(name)).is_ok_and(|b| sha256_hex(&b) == *h)
    })
}

fn compute(
    out: &Path,
    run: &PlannedRun,
    threads: Option<usize>,
    exports: &BTreeMap<String, ExportSnapshot>,
    structures: &BTreeMap<String, StructureSnapshot>,
) -> Result<RunEntry, CliError> {
    let dir = run_dir(out, &run.id);
    std::fs::create_dir_all(&dir).map_err(|e| io_err(&dir, &e))?;
    // A failed rerun must not leave the outputs of an earlier attempt.
    for f in OUTPUT_FILES {
        let p = dir.join(f);
        if p.exists() {
            std::fs::remove_file(&p).map_err(|e| io_err(&p, &e))?;
        }
    }
    let cpu0 = process_cpu_seconds();
    let t0 = Instant::now();
    let result = crate::threads::run_on(threads, || {
        execute_with_files(
            &Input::parse(&run.input)?,
            |path| match exports.get(path) {
                Some(ExportSnapshot::Csv(csv)) => Ok(std::borrow::Cow::Borrowed(csv)),
                Some(ExportSnapshot::ReadError(error)) => Err(CliError::Io(error.clone())),
                None => Err(CliError::Invalid(format!(
                    "missing captured damage export `{path}`"
                ))),
            },
            |path| match structures.get(path) {
                Some(StructureSnapshot::Json(text)) => Ok(std::borrow::Cow::Borrowed(text)),
                Some(StructureSnapshot::ReadError(error)) => Err(CliError::Io(error.clone())),
                None => Err(CliError::Invalid(format!(
                    "missing captured structure file `{path}`"
                ))),
            },
        )
    });
    let wall_s = t0.elapsed().as_secs_f64();
    let cpu_s = cpu0.zip(process_cpu_seconds()).map(|(a, b)| b - a);
    let mut entry = RunEntry {
        id: run.id.clone(),
        index: run.index,
        axes: run.axes.clone(),
        input_hash: run.input_hash.clone(),
        input: run.input.clone(),
        seeds: seeds_of(&run.input),
        status: "ok".to_owned(),
        error: None,
        output_hashes: BTreeMap::new(),
        wall_s,
        cpu_s,
    };
    match result {
        Ok(report) => {
            write_report(&report, &dir)?;
            for f in OUTPUT_FILES {
                let p = dir.join(f);
                if p.exists() {
                    let bytes = std::fs::read(&p).map_err(|e| io_err(&p, &e))?;
                    entry.output_hashes.insert(f.to_owned(), sha256_hex(&bytes));
                }
            }
        }
        Err(e) => {
            entry.status = "failed".to_owned();
            entry.error = Some(e.to_string());
        }
    }
    Ok(entry)
}

/// Flattens the scalar leaves (number, bool, string) of `v` under dotted
/// paths. Arrays and nulls are skipped.
fn flatten(prefix: &str, v: &serde_json::Value, out: &mut BTreeMap<String, serde_json::Value>) {
    match v {
        serde_json::Value::Object(m) => {
            for (k, x) in m {
                let key = if prefix.is_empty() {
                    k.clone()
                } else {
                    format!("{prefix}.{k}")
                };
                flatten(&key, x, out);
            }
        }
        serde_json::Value::Number(_)
        | serde_json::Value::Bool(_)
        | serde_json::Value::String(_) => {
            out.insert(prefix.to_owned(), v.clone());
        }
        serde_json::Value::Array(_) | serde_json::Value::Null => {}
    }
}

/// A CSV cell: integers as written, floats shortest-round-trip (`{:e}`, as
/// in `samples.csv`), text quoted only when it needs it.
fn csv_cell(v: Option<&serde_json::Value>) -> String {
    match v {
        None | Some(serde_json::Value::Null) => String::new(),
        Some(serde_json::Value::Bool(b)) => b.to_string(),
        Some(serde_json::Value::Number(n)) => {
            if n.is_i64() || n.is_u64() {
                n.to_string()
            } else {
                format!("{:e}", n.as_f64().expect("a JSON number is an f64"))
            }
        }
        Some(serde_json::Value::String(s)) => crate::output::csv_text(s).into_owned(),
        Some(other) => other.to_string(),
    }
}

/// Rewrites `results.csv` and `results.json` from the run directories.
fn write_results(out: &Path, axis_keys: &[String], entries: &[RunEntry]) -> Result<(), CliError> {
    let mut fixed: Vec<String> = vec!["id".to_owned(), "index".to_owned()];
    fixed.extend(axis_keys.iter().cloned());
    let mut columns = fixed.clone();
    let mut rows: Vec<BTreeMap<String, serde_json::Value>> = Vec::with_capacity(entries.len());
    for e in entries {
        let mut row: BTreeMap<String, serde_json::Value> = BTreeMap::new();
        row.insert("id".to_owned(), serde_json::Value::String(e.id.clone()));
        row.insert("index".to_owned(), serde_json::Value::from(e.index));
        for (k, v) in &e.axes {
            row.insert(k.clone(), v.clone());
        }
        if e.status == "ok" {
            let path = run_dir(out, &e.id).join("summary.json");
            let summary = std::fs::read_to_string(&path)
                .ok()
                .and_then(|t| serde_json::from_str::<serde_json::Value>(&t).ok());
            if let Some(s) = summary {
                let mut leaves = BTreeMap::new();
                flatten("", &s, &mut leaves);
                for (k, v) in leaves {
                    // An axis column wins over a summary leaf of the same name.
                    if fixed.contains(&k) {
                        continue;
                    }
                    if !columns.contains(&k) {
                        columns.push(k.clone());
                    }
                    row.insert(k, v);
                }
            }
        }
        rows.push(row);
    }

    let mut csv = columns.join(",");
    csv.push('\n');
    for row in &rows {
        let cells: Vec<String> = columns.iter().map(|c| csv_cell(row.get(c))).collect();
        csv.push_str(&cells.join(","));
        csv.push('\n');
    }
    let json_rows: Vec<serde_json::Value> = rows
        .iter()
        .map(|row| {
            let m: serde_json::Map<String, serde_json::Value> = columns
                .iter()
                .map(|c| {
                    (
                        c.clone(),
                        row.get(c).cloned().unwrap_or(serde_json::Value::Null),
                    )
                })
                .collect();
            serde_json::Value::Object(m)
        })
        .collect();
    let json = serde_json::json!({ "columns": columns, "rows": json_rows });
    let mut json_text = serde_json::to_string_pretty(&json).expect("table serialises");
    json_text.push('\n');
    write_atomic(&out.join("results.csv"), &csv)?;
    write_atomic(&out.join("results.json"), &json_text)
}

fn write_state(
    out: &Path,
    manifest: &mut Manifest,
    current: &[Option<RunEntry>],
) -> Result<(), CliError> {
    manifest.runs = current.iter().flatten().cloned().collect();
    let mut text = serde_json::to_string_pretty(manifest).expect("manifest serialises");
    text.push('\n');
    write_atomic(&out.join("manifest.json"), &text)?;
    write_results(out, &manifest.axis_keys, &manifest.runs)
}

/// Reads and checks `manifest.json`.
///
/// # Errors
///
/// A file that cannot be read or parsed, or an unsupported `manifest_version`.
pub fn read_manifest(path: &Path) -> Result<Manifest, CliError> {
    let text = std::fs::read_to_string(path).map_err(|e| io_err(path, &e))?;
    let m: Manifest = serde_json::from_str(&text)
        .map_err(|e| CliError::Invalid(format!("{}: {e}", path.display())))?;
    if m.manifest_version != MANIFEST_VERSION {
        return Err(CliError::SchemaVersion(format!(
            "{}: manifest_version {} is not supported (expected {MANIFEST_VERSION})",
            path.display(),
            m.manifest_version
        )));
    }
    Ok(m)
}

/// Runs `plan` into `out`, skipping runs whose recorded outputs verify.
///
/// The manifest and the table are rewritten after every run, so a killed
/// sweep leaves a consistent state. `progress` gets one line per run.
///
/// # Errors
///
/// A directory or file that cannot be written, or an existing manifest in
/// `out` from a different sweep. A run that fails is recorded in the
/// manifest and the outcome, not returned as an error.
pub fn execute(
    plan: &Plan,
    out: &Path,
    threads: Option<usize>,
    progress: &mut dyn FnMut(&str),
) -> Result<(Manifest, SweepOutcome), CliError> {
    std::fs::create_dir_all(out.join("runs")).map_err(|e| io_err(out, &e))?;
    let manifest_path = out.join("manifest.json");
    let prior = if manifest_path.exists() {
        let m = read_manifest(&manifest_path)?;
        if m.sweep_hash != plan.sweep_hash {
            return Err(CliError::Invalid(format!(
                "{} belongs to a different sweep (sweep_hash {} there, {} here); \
                 use a new output directory",
                manifest_path.display(),
                m.sweep_hash,
                plan.sweep_hash
            )));
        }
        Some(m)
    } else {
        None
    };
    let mut manifest = Manifest {
        manifest_version: MANIFEST_VERSION,
        engine: Engine {
            version: frenkel::version().to_owned(),
            commit: COMMIT.to_owned(),
        },
        sweep_hash: plan.sweep_hash.clone(),
        threads,
        axis_keys: plan.axis_keys.clone(),
        runs: Vec::new(),
        damage_exports: plan.damage_exports.clone(),
        structure_files: plan.structure_files.clone(),
    };
    // Entries of an earlier attempt stay in the manifest until their run is
    // reached, so a second interruption does not forget them.
    let mut current: Vec<Option<RunEntry>> = plan
        .runs
        .iter()
        .map(|r| {
            prior
                .as_ref()
                .and_then(|m| m.runs.iter().find(|e| e.id == r.id))
                .cloned()
        })
        .collect();
    let mut outcome = SweepOutcome::default();
    let n = plan.runs.len();
    for (i, run) in plan.runs.iter().enumerate() {
        let label = format!("[{}/{n}] {}", i + 1, run.id);
        if current[i].as_ref().is_some_and(|e| verified(out, e, run)) {
            progress(&format!("{label} skipped (outputs verified)"));
            outcome.skipped.push(run.id.clone());
            continue;
        }
        current[i] = None;
        let entry = compute(
            out,
            run,
            threads,
            &plan.damage_exports,
            &plan.structure_files,
        )?;
        if entry.status == "ok" {
            progress(&format!("{label} ok ({:.3} s)", entry.wall_s));
            outcome.computed.push(run.id.clone());
        } else {
            let msg = entry.error.clone().unwrap_or_default();
            progress(&format!("{label} FAILED: {msg}"));
            outcome.computed.push(run.id.clone());
            outcome.failed.push((run.id.clone(), msg));
        }
        current[i] = Some(entry);
        write_state(out, &mut manifest, &current)?;
    }
    // Also covers a sweep whose every run was skipped.
    write_state(out, &mut manifest, &current)?;
    Ok((manifest, outcome))
}

/// Result of [`replay`].
#[derive(Debug)]
pub struct ReplayOutcome {
    /// What the re-run did.
    pub sweep: SweepOutcome,
    /// One line per run whose result differs from the manifest.
    pub mismatches: Vec<String>,
}

/// Re-runs every run of the manifest at `manifest_path` from its inline
/// resolved input into the new directory `out` and compares the outputs.
///
/// # Errors
///
/// An unreadable or inconsistent manifest, an `out` that already holds a
/// manifest, or a file that cannot be written. Differences are returned in
/// [`ReplayOutcome::mismatches`].
pub fn replay(
    manifest_path: &Path,
    out: &Path,
    threads: Option<usize>,
    progress: &mut dyn FnMut(&str),
) -> Result<ReplayOutcome, CliError> {
    let old = read_manifest(manifest_path)?;
    let target = out.join("manifest.json");
    if target.exists() {
        return Err(CliError::Invalid(format!(
            "{} already exists; replay needs a new output directory",
            target.display()
        )));
    }
    let fingerprints: BTreeMap<_, _> = old
        .damage_exports
        .iter()
        .map(|(path, snapshot)| (path.as_str(), snapshot.fingerprint()))
        .collect();
    let structures: BTreeMap<_, _> = old
        .structure_files
        .iter()
        .map(|(path, snapshot)| (path.as_str(), snapshot.fingerprint()))
        .collect();
    let mut runs = Vec::with_capacity(old.runs.len());
    for e in &old.runs {
        let table: toml::Table = toml::from_str(&e.input)
            .map_err(|err| CliError::Invalid(format!("manifest run {}: {err}", e.id)))?;
        let fingerprint = export_path(&table)
            .map(|path| {
                fingerprints.get(path).map(String::as_str).ok_or_else(|| {
                    CliError::Invalid(format!(
                        "manifest run {}: missing captured damage export `{path}`",
                        e.id
                    ))
                })
            })
            .transpose()?;
        let structure_hashes = structure_paths(&table)
            .map(|path| {
                structures.get(path).map(String::as_str).ok_or_else(|| {
                    CliError::Invalid(format!(
                        "manifest run {}: missing captured structure file `{path}`",
                        e.id
                    ))
                })
            })
            .collect::<Result<Vec<_>, _>>()?;
        let hash = input_hash(&e.input, fingerprint.into_iter().chain(structure_hashes));
        if hash != e.input_hash || hash[..ID_LEN] != e.id {
            return Err(CliError::Invalid(format!(
                "manifest run {}: the inline input or captured files do not match its input_hash or id",
                e.id
            )));
        }
        runs.push(PlannedRun {
            id: e.id.clone(),
            index: e.index,
            axes: e.axes.clone(),
            input: e.input.clone(),
            input_hash: hash,
        });
    }
    let plan = Plan {
        sweep_hash: old.sweep_hash.clone(),
        damage_exports: old.damage_exports,
        structure_files: old.structure_files,
        axis_keys: old.axis_keys.clone(),
        runs,
    };
    let (new, sweep) = execute(&plan, out, threads, progress)?;
    let mut mismatches = Vec::new();
    for e in &old.runs {
        let Some(n) = new.runs.iter().find(|n| n.id == e.id) else {
            mismatches.push(format!("run {}: missing from the replay", e.id));
            continue;
        };
        if n.status != e.status || n.error != e.error {
            mismatches.push(format!(
                "run {}: status {} ({}) in the manifest, {} ({}) in the replay",
                e.id,
                e.status,
                e.error.as_deref().unwrap_or("-"),
                n.status,
                n.error.as_deref().unwrap_or("-")
            ));
        }
        let names: std::collections::BTreeSet<&String> = e
            .output_hashes
            .keys()
            .chain(n.output_hashes.keys())
            .collect();
        for f in names {
            let (a, b) = (e.output_hashes.get(f), n.output_hashes.get(f));
            if a != b {
                mismatches.push(format!(
                    "run {}: {f} hash {} in the manifest, {} in the replay",
                    e.id,
                    a.map_or("absent", String::as_str),
                    b.map_or("absent", String::as_str)
                ));
            }
        }
    }
    Ok(ReplayOutcome { sweep, mismatches })
}

/// The error text of a sweep with failed runs (`None` when none failed).
/// Shared by the CLI and the Python binding.
#[must_use]
pub fn failure_message(plan: &Plan, outcome: &SweepOutcome) -> Option<String> {
    if outcome.failed.is_empty() {
        return None;
    }
    Some(format!(
        "{} of {} run(s) failed: {}",
        outcome.failed.len(),
        plan.runs.len(),
        outcome
            .failed
            .iter()
            .map(|(id, _)| id.as_str())
            .collect::<Vec<_>>()
            .join(", ")
    ))
}

/// The error text of a replay that differs from its manifest (`None` when it
/// reproduces every recorded output). Shared by the CLI and the Python
/// binding.
#[must_use]
pub fn mismatch_message(outcome: &ReplayOutcome) -> Option<String> {
    if outcome.mismatches.is_empty() {
        return None;
    }
    Some(format!(
        "replay: {} difference(s) from the manifest",
        outcome.mismatches.len()
    ))
}

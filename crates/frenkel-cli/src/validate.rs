//! `frenkel-cli validate`: runs the validation registry of
//! `frenkel::validation_report` at the CI budget and writes one report.
//! The design is in `docs/design/m6-cli.md`.

use std::path::Path;

use frenkel::validation_report::{
    checks, render_json, render_markdown, Budget, Verdict, PROVENANCE,
};

use crate::CliError;

/// The report format.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    /// Markdown (`validation-report.md`).
    Markdown,
    /// JSON (`validation-report.json`).
    Json,
}

impl Format {
    /// The file name the report is written to.
    #[must_use]
    pub const fn file_name(self) -> &'static str {
        match self {
            Self::Markdown => "validation-report.md",
            Self::Json => "validation-report.json",
        }
    }
}

/// The rendered report and how many checks failed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Validation {
    /// The report text.
    pub text: String,
    /// Checks whose verdict is FAIL.
    pub failed: usize,
}

/// Runs every check at the CI budget and renders the report.
///
/// # Errors
///
/// [`CliError::Run`] if a library call fails.
pub fn validate(format: Format) -> Result<Validation, CliError> {
    let budget = Budget::Ci;
    let list = checks(budget).map_err(|e| CliError::Run(e.to_string()))?;
    let failed = list.iter().filter(|c| c.verdict() == Verdict::Fail).count();
    let text = match format {
        Format::Markdown => render_markdown(&list, budget, PROVENANCE),
        Format::Json => render_json(&list, budget, PROVENANCE),
    };
    Ok(Validation { text, failed })
}

/// Like [`validate`], on a dedicated thread pool of `threads` workers
/// (`None`: the global pool). The thread count changes no byte of the report
/// (`docs/design/m6-cli.md`, "`validate`"); this is the shared entry point of
/// `main.rs` and the Python binding, as [`crate::run::run_text_threads`] is
/// for `run`.
///
/// # Errors
///
/// Any [`CliError`] from [`validate`]; [`CliError::Run`] if the pool cannot
/// be built or `threads == Some(0)`.
pub fn validate_threads(format: Format, threads: Option<usize>) -> Result<Validation, CliError> {
    match threads {
        None => validate(format),
        Some(0) => Err(CliError::Run(
            "threads must be a positive integer".to_owned(),
        )),
        Some(n) => rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .map_err(|e| CliError::Run(format!("thread pool: {e}")))?
            .install(|| validate(format)),
    }
}

/// Writes the report to `dir` (created if missing).
///
/// # Errors
///
/// [`CliError::Io`] if the file cannot be written.
pub fn write_validation(v: &Validation, format: Format, dir: &Path) -> Result<(), CliError> {
    let io = |p: &Path, e: std::io::Error| CliError::Io(format!("{}: {e}", p.display()));
    std::fs::create_dir_all(dir).map_err(|e| io(dir, e))?;
    let path = dir.join(format.file_name());
    std::fs::write(&path, &v.text).map_err(|e| io(&path, e))
}

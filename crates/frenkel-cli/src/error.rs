//! The one error type of `frenkel-cli`.
//!
//! Each variant has a stable, human-readable message; `main` prints it as
//! `error: <message>` and exits non-zero (`docs/design/m6-cli.md`).

use std::fmt;

/// Why a run failed.
#[derive(Debug)]
pub enum CliError {
    /// Command-line usage error.
    Usage(String),
    /// A file could not be read or written.
    Io(String),
    /// The TOML is malformed or does not match the schema. The text carries
    /// the line, column and key from the parser.
    Parse(String),
    /// `schema_version` is missing or not supported.
    SchemaVersion(String),
    /// A value or a combination of sections is refused.
    Invalid(String),
    /// The library refused the request or the run failed.
    Run(String),
}

impl fmt::Display for CliError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Usage(m)
            | Self::Io(m)
            | Self::SchemaVersion(m)
            | Self::Invalid(m)
            | Self::Run(m) => f.write_str(m),
            Self::Parse(m) => write!(f, "invalid input: {}", m.trim_end()),
        }
    }
}

impl std::error::Error for CliError {}

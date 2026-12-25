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

impl From<frenkel::population::PopulationError> for CliError {
    fn from(error: frenkel::population::PopulationError) -> Self {
        use frenkel::population::PopulationError as E;
        match error {
            E::BadParameter { name: "field", .. } => Self::Invalid(
                "[population] needs a positive finite field from stress.voltage / lattice.thickness".into(),
            ),
            E::BadParameter { name, .. } | E::SpreadTooLarge { name, .. } => {
                Self::Invalid(format!("population.{name}: {error}"))
            }
            E::BelowOneCell { .. } | E::Lattice(_) => {
                Self::Run(format!("population.area_spread: {error}"))
            }
            E::Integrator(_) | E::TooManySamples(_) => Self::Run(format!("[population]: {error}")),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::CliError;
    use frenkel::population::PopulationError;

    #[test]
    fn area_below_one_cell_names_the_key_and_sample() {
        let error = CliError::from(PopulationError::BelowOneCell { sample: 17 }).to_string();
        assert!(error.contains("population.area_spread"), "{error}");
        assert!(error.contains("sample 17"), "{error}");
    }
}

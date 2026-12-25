//! Schema-v1 DBM input with named conductors in lexicographic order.

use std::collections::BTreeMap;

use frenkel::numerics::stencil::Grid;
use serde::Deserialize;

use super::{check_number, Number};
use crate::CliError;

/// Bound the per-worker field arrays before expanding even one rectangle.
const MAX_CELLS: usize = 262_144;
const MAX_SAVED_PATHS: usize = 16;

/// One rectangular conductor, pinned at a voltage or floating with a charge.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GrowthConductor {
    /// Included lower corner in cells.
    pub min: [usize; 3],
    /// Excluded upper corner in cells.
    pub max: [usize; 3],
    /// Fixed voltage (V).
    pub voltage: Option<Number>,
    /// Net charge (C) instead of a fixed voltage.
    pub charge: Option<Number>,
}

/// A finite channel. Omitting the table selects the ideal channel.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GrowthChannel {
    /// Conductivity of a grown cell (S/m).
    pub conductivity: Number,
    /// Conductivity of the dielectric (S/m).
    pub dielectric_conductivity: Number,
}

/// A field-driven breakdown-path ensemble from `[growth]`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GrowthSection {
    /// Grid width in cells.
    pub nx: usize,
    /// Grid height in cells.
    pub ny: usize,
    /// Grid depth in cells (1 for 2-D).
    pub nz: usize,
    /// Cell edge (m).
    pub h: Number,
    /// Conductors in library index order.
    pub conductors: BTreeMap<String, GrowthConductor>,
    /// Where the path starts.
    pub origin: String,
    /// Contacts that stop growth. Absent means all except the origin.
    pub stop_on: Option<Vec<String>>,
    /// Growth exponent.
    pub eta: Number,
    /// Maximum number of cells to grow.
    pub max_steps: u32,
    /// Threshold field (V/m).
    pub threshold: Option<Number>,
    /// Conductivities for a finite channel.
    pub channel: Option<GrowthChannel>,
    /// Ideal-mode charge limit (C).
    pub charge_budget: Option<Number>,
    /// Ideal-mode energy limit (J).
    pub energy_budget: Option<Number>,
    /// Ideal-mode permittivity (F/m).
    pub permittivity: Option<Number>,
    /// Relative tolerance of the stencil solve.
    pub tolerance: Option<Number>,
    /// Random seed.
    pub seed: u64,
    /// Number of paths to grow.
    pub samples: u64,
    /// First sample index.
    #[serde(default)]
    pub first_sample: u32,
    /// Number of initial samples whose grown cells to save.
    #[serde(default)]
    pub save_paths: usize,
}

impl GrowthSection {
    pub(crate) fn grid(&self) -> Result<Grid, CliError> {
        check_number("growth.h", self.h)?;
        if self.h.value <= 0.0 {
            return Err(CliError::Invalid("growth.h must be positive".into()));
        }
        // Grid::new uses checked multiplication and allocates no cell storage.
        Grid::new(self.nx, self.ny, self.nz, self.h.value)
            .ok()
            .filter(|grid| grid.cell_count() <= MAX_CELLS)
            .ok_or_else(|| CliError::Invalid(format!(
                "growth.nx, growth.ny and growth.nz must be positive with product at most {MAX_CELLS} cells"
            )))
    }

    pub(super) fn validate(&self) -> Result<(), CliError> {
        self.grid()?;
        if self.samples == 0 {
            return Err(CliError::Invalid(
                "growth.samples must be at least 1".into(),
            ));
        }
        if self.save_paths > MAX_SAVED_PATHS || self.save_paths as u64 > self.samples {
            return Err(CliError::Invalid(format!(
                "growth.save_paths must be at most {MAX_SAVED_PATHS} and at most growth.samples"
            )));
        }
        if let Some(t) = self.tolerance {
            check_number("growth.tolerance", t)?;
            if t.value <= 0.0 {
                return Err(CliError::Invalid(
                    "growth.tolerance must be positive".into(),
                ));
            }
        }
        for (name, c) in &self.conductors {
            let key = format!("growth.conductors.{name}");
            // Keep dotted sweep keys and the resulting CSV headers unambiguous.
            if name.is_empty()
                || !name
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-'))
            {
                return Err(CliError::Invalid(format!(
                    "{key}: use a nonempty conductor name with ASCII letters, digits, _ or -"
                )));
            }
            if c.voltage.is_some() == c.charge.is_some() {
                return Err(CliError::Invalid(format!(
                    "{key}: give exactly one of voltage or charge"
                )));
            }
            for (i, limit) in [self.nx, self.ny, self.nz].into_iter().enumerate() {
                if c.min[i] >= c.max[i] || c.max[i] > limit {
                    return Err(CliError::Invalid(format!(
                        "{key}: need min[{i}] < max[{i}] <= {limit} for a nonempty box inside the grid"
                    )));
                }
            }
        }
        Ok(())
    }
}

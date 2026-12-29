//! frenkel: a clean-room engine for simulating dielectric breakdown.
//!
//! This crate is the library half of the workspace. Physics lands here from
//! milestone M1 onward; see `docs/roadmap.md`.
//! Enable the `structure` Cargo feature to read shared dielectric structure files.

#![forbid(unsafe_code)]

pub mod comparison;
pub mod compliance;
pub mod compliance_validation;
pub mod conduction;
pub mod constants;
pub mod dbm;
pub mod dbm_landing;
pub mod dbm_second_path;
pub mod dbm_stats;
pub mod dbm_validation;
#[cfg(feature = "fieldmap")]
pub mod edge_validation;
#[cfg(feature = "fieldmap")]
pub mod fieldmap;
pub mod fields;
pub mod gap;
pub mod growth;
pub mod initial_defects;
pub mod integrator;
pub mod integrator_validation;
pub mod kinetics;
pub mod lattice;
pub mod markdown_table;
pub mod materials;
mod mem;
pub mod network;
pub mod numerics;
pub mod parameter;
pub mod percolation;
pub mod percolation_landing;
pub mod population;
pub mod projection_pulsed_validation;
pub mod pulsed_validation;
pub mod radiation;
pub mod rating;
pub mod rating_uncertainty;
pub mod recovery;
pub mod rng;
pub mod stack;
pub mod stack_validation;
pub mod stats;
pub mod stress;
#[cfg(feature = "structure")]
pub mod structure;
pub mod testing;
pub mod thermal;
pub mod trend_validation;
pub mod validation;
pub mod validation_report;

/// Returns the crate version string, as set in the workspace manifest.
///
/// ```
/// assert!(!frenkel::version().is_empty());
/// ```
#[must_use]
pub fn version() -> &'static str {
    env!("CARGO_PKG_VERSION")
}

#[cfg(test)]
mod tests {
    use super::version;

    #[test]
    fn version_is_nonempty() {
        assert!(!version().is_empty());
    }
}

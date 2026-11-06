//! Physical constants, as [`Parameter`]s with source and uncertainty.
//!
//! This is the one physical-constants block in frenkel
//! (`docs/design/m0-constants.md`). Milestones M2 to M5 import from here and
//! define no constants of their own.
//!
//! The **values** come from `lindhard::constants` through the pinned
//! `lindhard` dependency (Tier A table in `CONTRIBUTING.md`; decision in
//! `docs/architecture.md`), so frenkel keeps no second table of digits. This
//! module adds what `lindhard` carries only as prose: the unit, the source and
//! the standard uncertainty, in a form a program can read.
//!
//! Source for every constant: CODATA 2022 recommended values, P. J. Mohr,
//! D. B. Newell, B. N. Taylor and E. Tiesinga, "CODATA recommended values of
//! the fundamental physical constants: 2022", Rev. Mod. Phys. 97, 025002
//! (2025), doi:10.1103/RevModPhys.97.025002. Each has a row in
//! `docs/data-provenance.md`. `q`, `ħ` and `k_B` are exact under the 2019 SI;
//! `m0` and `ε0` carry the CODATA standard uncertainty.
//!
//! The electronvolt is `q` joules: `lindhard::units::J_PER_EV` is
//! [`ELEMENTARY_CHARGE`]'s value, so no separate constant is kept for it.
//!
//! ```
//! use frenkel::constants::{BOLTZMANN, ELEMENTARY_CHARGE};
//!
//! // Thermal voltage k_B T / q at 300 K, in volts.
//! let vt = BOLTZMANN.value() * 300.0 / ELEMENTARY_CHARGE.value();
//! assert!((vt - 0.025_852).abs() < 1e-6);
//! assert!(BOLTZMANN.is_exact());
//! ```

use crate::parameter::{Parameter, Source};
use lindhard::constants as lc;

/// The citation key of CODATA 2022, as it appears in the Source column of
/// `docs/data-provenance.md`.
pub const CODATA_2022: &str = "doi:10.1103/RevModPhys.97.025002";

/// Boltzmann constant `k_B`, J/K. CODATA 2022: 1.380 649e-23 (exact).
pub const BOLTZMANN: Parameter = Parameter::new(
    lc::BOLTZMANN,
    "J/K",
    Source::Citation(CODATA_2022),
    Some(0.0),
);

/// Elementary charge `q`, C. CODATA 2022: 1.602 176 634e-19 (exact).
pub const ELEMENTARY_CHARGE: Parameter = Parameter::new(
    lc::ELEMENTARY_CHARGE,
    "C",
    Source::Citation(CODATA_2022),
    Some(0.0),
);

/// Reduced Planck constant `ħ = h / 2π`, J s. CODATA 2022:
/// 1.054 571 817...e-34 (exact, since `h` is exact).
pub const HBAR: Parameter =
    Parameter::new(lc::HBAR, "J s", Source::Citation(CODATA_2022), Some(0.0));

/// Free-electron mass `m0`, kg. CODATA 2022: 9.109 383 7139(28)e-31, standard
/// uncertainty 2.8e-40 kg.
pub const ELECTRON_MASS: Parameter = Parameter::new(
    lc::ELECTRON_MASS,
    "kg",
    Source::Citation(CODATA_2022),
    Some(2.8e-40),
);

/// Vacuum permittivity `ε0`, F/m. CODATA 2022: 8.854 187 8188(14)e-12,
/// standard uncertainty 1.4e-21 F/m.
pub const VACUUM_PERMITTIVITY: Parameter = Parameter::new(
    lc::VACUUM_PERMITTIVITY,
    "F/m",
    Source::Citation(CODATA_2022),
    Some(1.4e-21),
);

#[cfg(test)]
mod tests {
    use super::*;

    /// Every constant with the name of its row in `docs/data-provenance.md`.
    const ALL: [(&str, Parameter); 5] = [
        ("`BOLTZMANN`", BOLTZMANN),
        ("`ELEMENTARY_CHARGE`", ELEMENTARY_CHARGE),
        ("`HBAR`", HBAR),
        ("`ELECTRON_MASS`", ELECTRON_MASS),
        ("`VACUUM_PERMITTIVITY`", VACUUM_PERMITTIVITY),
    ];

    /// Stored values against NIST's listing of the 2022 CODATA adjustment,
    /// <https://physics.nist.gov/cuu/Constants/Table/allascii.txt> (rows
    /// "Boltzmann constant", "elementary charge", "reduced Planck constant",
    /// "electron mass", "vacuum electric permittivity"). A change of the
    /// `lindhard` pin that changed a value fails here.
    #[test]
    fn values_match_codata_2022_listing() {
        assert_eq!(BOLTZMANN.value(), 1.380_649e-23);
        assert_eq!(ELEMENTARY_CHARGE.value(), 1.602_176_634e-19);
        assert_eq!(ELECTRON_MASS.value(), 9.109_383_713_9e-31);
        assert_eq!(VACUUM_PERMITTIVITY.value(), 8.854_187_818_8e-12);
        // The listing truncates the exact value of hbar.
        assert!((HBAR.value() / 1.054_571_817e-34 - 1.0).abs() < 1e-9);
    }

    #[test]
    fn units_and_uncertainties() {
        assert_eq!(BOLTZMANN.unit(), "J/K");
        assert_eq!(ELEMENTARY_CHARGE.unit(), "C");
        assert_eq!(HBAR.unit(), "J s");
        assert_eq!(ELECTRON_MASS.unit(), "kg");
        assert_eq!(VACUUM_PERMITTIVITY.unit(), "F/m");
        for p in [BOLTZMANN, ELEMENTARY_CHARGE, HBAR] {
            assert!(p.is_exact());
        }
        assert_eq!(ELECTRON_MASS.uncertainty(), Some(2.8e-40));
        assert_eq!(VACUUM_PERMITTIVITY.uncertainty(), Some(1.4e-21));
        // CODATA 2022 relative standard uncertainties: 3.1e-10 and 1.6e-10.
        let rel_me = ELECTRON_MASS.relative_uncertainty().unwrap();
        let rel_eps = VACUUM_PERMITTIVITY.relative_uncertainty().unwrap();
        assert!((rel_me / 3.1e-10 - 1.0).abs() < 0.05, "{rel_me}");
        assert!((rel_eps / 1.6e-10 - 1.0).abs() < 0.05, "{rel_eps}");
    }

    #[test]
    fn electronvolt_is_elementary_charge() {
        assert_eq!(lindhard::units::J_PER_EV, ELEMENTARY_CHARGE.value());
    }

    #[test]
    fn fields_eps0_is_this_constant() {
        assert_eq!(
            crate::fields::EPS0.to_bits(),
            VACUUM_PERMITTIVITY.value().to_bits()
        );
    }

    /// Each constant has a row in `docs/data-provenance.md`, and the row's
    /// Source cell carries the constant's citation key.
    #[test]
    fn every_constant_has_a_provenance_row() {
        let doc = include_str!("../../../docs/data-provenance.md");
        for (name, p) in ALL {
            assert!(!p.is_assumed());
            let Source::Citation(key) = p.source() else {
                panic!("{name} is not cited");
            };
            let row = doc
                .lines()
                .find(|l| l.starts_with(&format!("| {name}")))
                .unwrap_or_else(|| panic!("no provenance row for {name}"));
            assert!(row.contains(key), "row for {name} lacks {key}");
            assert!(row.contains("constants.rs"), "row for {name}: {row}");
        }
    }
}

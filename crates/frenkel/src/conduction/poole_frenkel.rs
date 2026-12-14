//! Poole–Frenkel emission from field-lowered Coulombic traps (design note
//! `docs/design/m4-conduction.md` section 2.3).
//!
//! ```text
//! J = q (μ N_c) F exp( -(φ_T - s β sqrt(F)) / (k_B T) )
//! β = sqrt(q^3 / (π ε_PF)),   ε_PF = ε_r,opt ε0
//! ```
//!
//! `φ_T` is the trap depth below the conduction band (J), `ε_r,opt` the
//! optical (high-frequency) relative permittivity, `μ N_c` one prefactor
//! (mobility times effective density of states, `1/(V m s)`), `F` the field
//! magnitude in the layer, and `s` the lowering factor ([`Lowering`]).
//!
//! # Sources
//!
//! - J. Frenkel, Phys. Rev. 54, 647 (1938). \[unchecked\]: not read for this
//!   implementation, so no equation number is quoted.
//! - The `sqrt(F)` lowering is \[re-derived\] in the design note, section 2.3:
//!   the maximum of `−q²/(4π ε_PF x) − qFx` is lowered by exactly
//!   `β sqrt(F)` for an isolated Coulomb centre (`s = 1`), and by half that
//!   for an image-charge barrier at an electrode (`s = 1/2`, the Schottky
//!   form). The derived `β` carries [`Source::Formula`] pointing at that
//!   section.
//!
//! # Regime and what is left out
//!
//! - **Single layer only.** The field is the field of the one layer. Bulk
//!   emission in one layer of a stack, and how it combines with the other
//!   layers in series, is not decided here (the combined I–V is #18), so a
//!   multilayer profile returns [`ConductionError::OutsideRegime`].
//! - **Planar only (issue #753).** The formula takes one uniform field, `F`
//!   for the whole layer. In a coaxial shell the field falls as `1 / r` and
//!   a local-field form integrated over the shell is not decided here, so a
//!   coaxial profile returns [`ConductionError::PlanarOnlyOption`] rather
//!   than a value at the mean field.
//! - **Lowering below the trap depth.** The formula is for a barrier lowered
//!   but not removed. When `s β sqrt(F) >= φ_T` the barrier is gone and this
//!   returns [`ConductionError::OutsideRegime`].
//! - No native trap density parameter: the design note's section 2.3 table
//!   lists one, but the equation has no slot for it (`μ N_c` absorbs it), so
//!   none is added.
//! - The PF/TAT double counting in a defect-containing column is an accepted
//!   error (design note section 9, item 2). Defects are ignored here.
//! - `V = 0` gives exactly `0.0` (the factor `F` is zero).
//!
//! # Electrode orientation
//!
//! Bulk emission depends on the field magnitude only, `F = |V| / t` for one
//! layer, so the result is the same whichever electrode is the cathode
//! (`V > 0`: the electrode at `z = L` of the [`PotentialProfile`];
//! `V < 0`: the electrode at `z = 0`), and `J(−V) = J(V)`. No integral is
//! taken along `z`, so no cathode-origin coordinate is needed.

use crate::conduction::{
    positive_parameter, ColumnDefect, Conduction, ConductionError, PotentialProfile,
};
use crate::constants;
use crate::fields::Geometry;
use crate::parameter::{Parameter, Source};

/// Formula reference of `β`.
pub const PF_FORMULA: &str = "docs/design/m4-conduction.md s2.3";

const NAME: &str = "Poole-Frenkel";

/// The barrier-lowering factor `s` of design note section 2.3, an explicit
/// switch rather than a hidden constant.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum Lowering {
    /// `s = 1`: an isolated Coulomb centre (a trap charged when empty and
    /// neutral when filled). The default.
    #[default]
    CoulombCentre,
    /// `s = 1/2`: the image-charge (Schottky) barrier at an electrode.
    Schottky,
}

impl Lowering {
    /// The factor `s`: `1` or `1/2`.
    #[must_use]
    pub const fn factor(self) -> f64 {
        match self {
            Self::CoulombCentre => 1.0,
            Self::Schottky => 0.5,
        }
    }
}

/// Poole–Frenkel emission (design note section 2.3).
///
/// All three parameters are [`Parameter`]s supplied by the caller; frenkel
/// holds no default values for them (design note section 2.3: each is
/// `assumed` until a sourced value is chosen per material).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PooleFrenkel {
    trap_depth: Parameter,
    optical_permittivity: Parameter,
    mobility_dos: Parameter,
    lowering: Lowering,
}

impl PooleFrenkel {
    /// Builds the mechanism.
    ///
    /// - `trap_depth`: `φ_T`, unit `"J"`, strictly positive.
    /// - `optical_permittivity`: `ε_r,opt`, unit `"1"`, strictly positive.
    /// - `mobility_dos`: `μ N_c`, unit `"1/(V m s)"`, strictly positive.
    ///
    /// # Errors
    ///
    /// [`ConductionError::WrongUnit`] for a wrong unit label and
    /// [`ConductionError::InvalidParameter`] for a value that is not strictly
    /// positive.
    pub fn new(
        trap_depth: Parameter,
        optical_permittivity: Parameter,
        mobility_dos: Parameter,
        lowering: Lowering,
    ) -> Result<Self, ConductionError> {
        Ok(Self {
            trap_depth: positive_parameter(trap_depth, "J", "trap_depth")?,
            optical_permittivity: positive_parameter(
                optical_permittivity,
                "1",
                "optical_permittivity",
            )?,
            mobility_dos: positive_parameter(mobility_dos, "1/(V m s)", "mobility_dos")?,
            lowering,
        })
    }

    /// The trap depth `φ_T`, in J.
    #[must_use]
    pub const fn trap_depth(&self) -> Parameter {
        self.trap_depth
    }

    /// The optical relative permittivity `ε_r,opt`.
    #[must_use]
    pub const fn optical_permittivity(&self) -> Parameter {
        self.optical_permittivity
    }

    /// The prefactor `μ N_c`, in `1/(V m s)`.
    #[must_use]
    pub const fn mobility_dos(&self) -> Parameter {
        self.mobility_dos
    }

    /// The lowering switch.
    #[must_use]
    pub const fn lowering(&self) -> Lowering {
        self.lowering
    }

    /// `β = sqrt(q^3 / (π ε_r,opt ε0))`, in `J (m/V)^(1/2)`, with source
    /// [`Source::Formula`]`(`[`PF_FORMULA`]`)`. The lowering is `s β sqrt(F)`.
    #[must_use]
    pub fn beta(&self) -> Parameter {
        let q = constants::ELEMENTARY_CHARGE.value();
        let eps = self.optical_permittivity.value() * constants::VACUUM_PERMITTIVITY.value();
        let b = (q * q * q / (std::f64::consts::PI * eps)).sqrt();
        Parameter::new(b, "J (m/V)^(1/2)", Source::Formula(PF_FORMULA), None)
    }

    /// The current density at field magnitude `field` (V/m, non-negative)
    /// and temperature `temperature` (K, positive), in A/m^2.
    ///
    /// # Errors
    ///
    /// [`ConductionError::OutsideRegime`] when the lowering `s β sqrt(F)`
    /// reaches or exceeds `φ_T`.
    pub fn current_density_at_field(
        &self,
        field: f64,
        temperature: f64,
    ) -> Result<f64, ConductionError> {
        let f = field.abs();
        if f == 0.0 {
            return Ok(0.0);
        }
        let q = constants::ELEMENTARY_CHARGE.value();
        let kt = constants::BOLTZMANN.value() * temperature;
        let lowering = self.lowering.factor() * self.beta().value() * f.sqrt();
        let activation = self.trap_depth.value() - lowering;
        if activation <= 0.0 {
            return Err(ConductionError::OutsideRegime {
                mechanism: NAME,
                reason: "barrier lowering reaches the trap depth",
            });
        }
        Ok(q * self.mobility_dos.value() * f * (-activation / kt).exp())
    }
}

impl Conduction for PooleFrenkel {
    fn check_geometry(&self, geometry: Geometry) -> Result<(), ConductionError> {
        if geometry != Geometry::Planar {
            return Err(ConductionError::PlanarOnlyOption {
                option: "Poole-Frenkel (one uniform field per layer)",
            });
        }
        Ok(())
    }

    /// `J = q μN_c F exp(-(φ_T - s β sqrt F)/(k_B T))` in A/m^2 with
    /// `F = |V|/t` of the one layer; exactly `0.0` at `V = 0`.
    fn current_density_checked(
        &self,
        profile: &PotentialProfile,
        _defects: &[ColumnDefect],
        temperature: f64,
    ) -> Result<f64, ConductionError> {
        self.check_geometry(profile.geometry())?;
        let segs = profile.segments();
        if segs.len() != 1 {
            return Err(ConductionError::OutsideRegime {
                mechanism: NAME,
                reason: "single-layer profile required",
            });
        }
        let field = segs[0].slope().abs() / constants::ELEMENTARY_CHARGE.value();
        self.current_density_at_field(field, temperature)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parameter::UnitMismatch;

    const Q: f64 = constants::ELEMENTARY_CHARGE.value();

    // Illustrative (assumed) values for tests only, not material data.
    fn pf(lowering: Lowering) -> PooleFrenkel {
        PooleFrenkel::new(
            Parameter::assumed(1.0 * Q, "J"),
            Parameter::assumed(4.0, "1"),
            Parameter::assumed(1e20, "1/(V m s)"),
            lowering,
        )
        .unwrap()
    }

    #[test]
    fn parameters_are_validated() {
        let ok = Parameter::assumed(1.0, "1");
        let bad_unit = PooleFrenkel::new(
            Parameter::assumed(1.0, "eV"),
            ok,
            Parameter::assumed(1.0, "1/(V m s)"),
            Lowering::CoulombCentre,
        );
        assert!(matches!(
            bad_unit,
            Err(ConductionError::WrongUnit(UnitMismatch {
                expected: "J",
                ..
            }))
        ));
        let bad_value = PooleFrenkel::new(
            Parameter::assumed(1e-19, "J"),
            Parameter::assumed(0.0, "1"),
            Parameter::assumed(1.0, "1/(V m s)"),
            Lowering::CoulombCentre,
        );
        assert!(matches!(
            bad_value,
            Err(ConductionError::InvalidParameter {
                name: "optical_permittivity",
                ..
            })
        ));
    }

    #[test]
    fn beta_matches_the_closed_form() {
        let m = pf(Lowering::CoulombCentre);
        let eps = 4.0 * constants::VACUUM_PERMITTIVITY.value();
        let b = (Q.powi(3) / (std::f64::consts::PI * eps)).sqrt();
        assert!((m.beta().value() - b).abs() <= 1e-14 * b);
        assert_eq!(m.beta().source(), Source::Formula(PF_FORMULA));
        assert_eq!(Lowering::default(), Lowering::CoulombCentre);
        assert_eq!(Lowering::Schottky.factor(), 0.5);
    }

    #[test]
    fn lowering_past_the_trap_depth_is_refused() {
        let m = pf(Lowering::CoulombCentre);
        // s beta sqrt(F) = phi_T at F = (phi_T / beta)^2.
        let f_c = (m.trap_depth().value() / m.beta().value()).powi(2);
        assert!(m.current_density_at_field(0.5 * f_c, 300.0).is_ok());
        assert!(matches!(
            m.current_density_at_field(1.01 * f_c, 300.0),
            Err(ConductionError::OutsideRegime { .. })
        ));
        assert_eq!(m.current_density_at_field(0.0, 300.0), Ok(0.0));
    }
}

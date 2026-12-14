//! Fowler–Nordheim tunnelling through a triangular barrier (design note
//! `docs/design/m4-conduction.md` section 2.1).
//!
//! ```text
//! J = A F^2 exp(-B / F)
//! A = q^3 m0 / (16 π^2 ħ m_ox φ_B)
//! B = 4 sqrt(2 m_ox) φ_B^(3/2) / (3 ħ q)
//! ```
//!
//! with `φ_B` the barrier at the injecting interface in J, `m_ox` the
//! tunnelling effective mass of the layer, `F` the oxide field in V/m and
//! `m0` the free-electron mass (the electrode supply mass).
//!
//! # Sources
//!
//! - R. H. Fowler and L. Nordheim, Proc. R. Soc. A 119, 173 (1928).
//!   \[unchecked\]
//! - M. Lenzlinger and E. H. Snow, J. Appl. Phys. 40, 278 (1969),
//!   doi:10.1063/1.1657043. **\[read\]** (Theory section, pp. 279–280,
//!   unnumbered equations, and pp. 280–282, Figs. 3–8): for emission into a
//!   dielectric with gap effective mass `m*` (`m_ox` here) and free-electron
//!   electrode mass `m` (`m0`), p. 280 writes
//!   `J = (q^3 E^2 m / (8 π h Φ m*)) [1 / t^2(y)] [π c k T / sin(π c k T)]
//!   exp{-[4 (2 m*)^(1/2) Φ^(3/2) / (3 ħ q E)] v(y)}` with
//!   `c = 2 (2 m* Φ)^(1/2) t(y) / (ħ q E)` and image-force parameter
//!   `y = (1 / Φ) (q^3 E / (4 π ε_r ε0))^(1/2)` (`ε_r = 3.9`). With `h = 2 π ħ`
//!   and `t(y) = v(y) = 1` at `T -> 0`, `A` and `B` equal the equations above
//!   term for term. Measured on dry-O2 thermal SiO2 (`t_ox = 64` to `500 nm`,
//!   nominal `100 nm`, `E` about `4.5` to `10 MV/cm`, `J = 1e-10` to
//!   `1e-5 A/cm^2` after `2 h` pre-conditioning drift of ~`10x`): FN-slope
//!   fits give `m*/m = 0.42` (Si, `Φ = 3.25 eV`), `0.39` (Al, `3.2 eV`) and
//!   `0.48` (Mg, `2.4 eV`), while absolute currents sit `5` to `10x` below
//!   the formula and `80` to `420 K` temperature data require `m*/m = 0.96`
//!   (Si) and `0.94` (Al).
//! - The equations above are also \[re-derived\] in the design note, section
//!   2.1 (`B` from the WKB exponent of the triangular barrier, `A` from the
//!   zero-temperature limit of the Tsu–Esaki integral with an electrode mass
//!   `m0`), and the derived coefficients carry [`Source::Formula`] pointing at
//!   the design note.
//!
//! # Regime and what is left out
//!
//! - **Single layer only.** `A` and `B` are defined for one barrier of one
//!   mass. A multilayer profile returns [`ConductionError::OutsideRegime`];
//!   the direct-tunnelling integral ([`super::direct_tunnelling`]) handles
//!   stacks.
//! - **Triangular barrier only.** The barrier is triangular when the electron
//!   at the cathode Fermi level exits into the oxide conduction band before
//!   the anode, i.e. `q |V_ox| > φ_B`. For `q |V_ox| <= φ_B` (including
//!   equality) the barrier is trapezoidal and this returns
//!   [`ConductionError::OutsideRegime`]. So does `φ_B <= 0` (no barrier).
//! - **No image-force lowering and no temperature factor.** The temperature
//!   argument of [`Conduction`] is accepted and ignored. A value of `m_ox`
//!   fitted to measured FN slopes depends on whether those corrections were
//!   applied (design note section 2.1, "Checked in #37"); this form applies
//!   neither, so an `m_ox` fitted with them is not interchangeable here.
//! - `V = 0` returns exactly `0.0` (no field, no current), before the regime
//!   check.
//!
//! # Electrode orientation
//!
//! The formula is written from the cathode (design note 2.1:
//! `U = φ_B − qFz` with `z` measured from the cathode). On a
//! [`PotentialProfile`] (`z = 0` at the electrode at `V`, `U = 0` at the
//! Fermi level of the electrode at `z = L`):
//!
//! - `V > 0`: the cathode is the electrode at `z = L` with Fermi level `0`,
//!   so `φ_B = U(L)`; the cathode-origin distance is `L − z`.
//! - `V < 0`: the cathode is the electrode at `z = 0` with Fermi level
//!   `−qV`, so `φ_B = U(0) + qV`; the cathode-origin distance is `z`.
//!
//! For one layer both give `φ_B` equal to the layer's barrier offset, and
//! `F = |V| / t_ox`, so `J(−V) = J(V)`. The orientation helper is private to
//! the M4 mechanisms; the map is stated in the design note
//! `docs/design/m4-conduction.md` section 1 ("Two coordinates").
//!
//! # Coaxial cylindrical shells (issue #753)
//!
//! A coaxial single-shell profile ([`PotentialProfile::coaxial`]) has no
//! uniform field, so the closed form does not hold as written, and
//! [`FowlerNordheim::coefficients`] refuses it. The radial path,
//! [`FowlerNordheim::radial_coefficients`], keeps the WKB picture:
//!
//! ```text
//! J = A F_inj^2 exp(−S),   S = 2 ∫ κ dr  at the cathode Fermi level
//! ```
//!
//! `S` is the radial WKB action over the shell (crate-private
//! `conduction::wkb`, the one shared with the other tunnelling channels) and
//! `F_inj` the local field magnitude at the injecting shell boundary,
//! `|dU/dz| / q` there ([`PotentialProfile::local_slope`]). `A` is the same
//! prefactor as above: it is the supply of the emitting electrode, a property
//! of its surface, not of the barrier beyond it. The current density is
//! referred to that injecting shell boundary (the type docs of
//! [`PotentialProfile`]). This form is \[re-derived\]: the derivation of the
//! design note, section 2.1, with the barrier exponent replaced by the exact
//! radial action; no paper on emission from a cylindrical surface was read.
//! As `r_inner -> inf`, `F_inj -> F` and `S -> B / F`, so the radial path
//! tends to the closed form with an `O(L / r_inner)` difference (tested).
//! The regime checks are those of the closed form: one layer, a barrier at
//! the injecting interface, and the anode-side barrier below the cathode
//! Fermi level.

use crate::conduction::injection::Cathode;
use crate::conduction::wkb;
use crate::conduction::{ColumnDefect, Conduction, ConductionError, PotentialProfile};
use crate::constants;
use crate::numerics::GaussLegendre;
use crate::parameter::{Parameter, Source};

/// Formula reference of `A` and `B`.
pub const FN_FORMULA: &str = "docs/design/m4-conduction.md s2.1";

/// Formula reference of the radial path (module docs).
pub const FN_RADIAL_FORMULA: &str = "docs/design/m4-conduction.md s18";

/// Gauss–Legendre order of the radial WKB action of
/// [`FowlerNordheim::radial_coefficients`], the default `space_order` of
/// [`super::DtQuadrature`]. Numerical, not physical.
const RADIAL_ACTION_ORDER: usize = 16;

const NAME: &str = "Fowler-Nordheim";

/// The Fowler–Nordheim prefactor `A = q^3 m0 / (16 π^2 ħ m_ox φ_B)`, in
/// A/V^2, for a barrier `phi_b` in J and a mass `m_ox` in kg (design note
/// section 2.1, \[re-derived\]). No range check; see
/// [`FowlerNordheim::coefficients`].
#[must_use]
pub fn prefactor_a(phi_b: f64, m_ox: f64) -> f64 {
    let q = constants::ELEMENTARY_CHARGE.value();
    let hbar = constants::HBAR.value();
    let m0 = constants::ELECTRON_MASS.value();
    let pi = std::f64::consts::PI;
    q * q * q * m0 / (16.0 * pi * pi * hbar * m_ox * phi_b)
}

/// The Fowler–Nordheim slope `B = 4 sqrt(2 m_ox) φ_B^(3/2) / (3 ħ q)`, in
/// V/m, for a barrier `phi_b` in J and a mass `m_ox` in kg (design note
/// section 2.1, \[re-derived\]). No range check.
#[must_use]
pub fn slope_b(phi_b: f64, m_ox: f64) -> f64 {
    let q = constants::ELEMENTARY_CHARGE.value();
    let hbar = constants::HBAR.value();
    4.0 * (2.0 * m_ox).sqrt() * phi_b.powf(1.5) / (3.0 * hbar * q)
}

/// The quantities of the closed form for one biased single-layer profile.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FnCoefficients {
    /// Barrier at the injecting interface `φ_B`, in J (read from the profile).
    pub barrier: f64,
    /// Effective mass `m_ox` of the layer, in kg (read from the profile).
    pub effective_mass: f64,
    /// Oxide field magnitude `F = q|V_ox| / (q t_ox)`, in V/m.
    pub field: f64,
    /// `A`, in A/V^2, with source [`Source::Formula`]`(`[`FN_FORMULA`]`)`.
    pub a: Parameter,
    /// `B`, in V/m, with source [`Source::Formula`]`(`[`FN_FORMULA`]`)`.
    pub b: Parameter,
}

/// The quantities of the radial Fowler–Nordheim path for one biased
/// single-shell coaxial profile (module docs, "Coaxial cylindrical shells").
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FnRadialCoefficients {
    /// Barrier at the injecting shell boundary `φ_B`, in J (read from the
    /// profile).
    pub barrier: f64,
    /// Effective mass `m_ox` of the shell, in kg (read from the profile).
    pub effective_mass: f64,
    /// Local field magnitude `F_inj = |dU/dz| / q` at the injecting shell
    /// boundary, in V/m.
    pub field: f64,
    /// Radial WKB action `2 ∫ κ dr` at the cathode Fermi level,
    /// dimensionless: the exponent of the transmission.
    pub action: f64,
    /// `A`, in A/V^2, with source
    /// [`Source::Formula`]`(`[`FN_RADIAL_FORMULA`]`)`.
    pub a: Parameter,
}

/// Fowler–Nordheim tunnelling (design note section 2.1).
///
/// Holds no data: the barrier `φ_B` and the mass `m_ox` are read from the
/// [`PotentialProfile`] (they are owned by its
/// [`crate::conduction::ConductionLayer`]), and the supply mass is
/// [`constants::ELECTRON_MASS`]. See the module docs for the regime and the
/// electrode orientation. Defects are ignored (this is the defect-free
/// background).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct FowlerNordheim;

impl FowlerNordheim {
    /// `φ_B`, `m_ox`, `F`, `A` and `B` for a biased single-layer planar
    /// profile.
    ///
    /// # Errors
    ///
    /// [`ConductionError::OutsideRegime`] for a multilayer profile, for
    /// `V = 0`, for `φ_B <= 0`, and for `q |V_ox| <= φ_B` (trapezoidal
    /// barrier); [`ConductionError::PlanarOnlyOption`] for a coaxial
    /// profile, whose field is not uniform (use
    /// [`Self::radial_coefficients`]).
    pub fn coefficients(
        &self,
        profile: &PotentialProfile,
    ) -> Result<FnCoefficients, ConductionError> {
        let segs = profile.segments();
        if segs.len() != 1 {
            return Err(outside("single-layer profile required"));
        }
        if profile.is_coaxial() {
            return Err(ConductionError::PlanarOnlyOption {
                option: "FowlerNordheim::coefficients (the closed form; radial_coefficients for a coaxial profile)",
            });
        }
        let seg = segs[0];
        let cathode = Cathode::of(profile).ok_or_else(|| outside("zero applied voltage"))?;
        if cathode.barrier <= 0.0 {
            return Err(outside("no barrier: phi_B <= 0"));
        }
        // q|V_ox| <= phi_B  <=>  the barrier at the anode interface is still at
        // or above the cathode Fermi level (trapezoidal).
        if cathode.anode_side_barrier >= 0.0 {
            return Err(outside("trapezoidal barrier: q|V_ox| <= phi_B"));
        }
        let q = constants::ELEMENTARY_CHARGE.value();
        let field = seg.slope().abs() / q;
        let m_ox = seg.effective_mass;
        let phi = cathode.barrier;
        let a = Parameter::try_new(
            prefactor_a(phi, m_ox),
            "A/V^2",
            Source::Formula(FN_FORMULA),
            None,
        )
        .map_err(|_| ConductionError::NonFiniteResult)?;
        let b = Parameter::try_new(slope_b(phi, m_ox), "V/m", Source::Formula(FN_FORMULA), None)
            .map_err(|_| ConductionError::NonFiniteResult)?;
        Ok(FnCoefficients {
            barrier: phi,
            effective_mass: m_ox,
            field,
            a,
            b,
        })
    }

    /// `φ_B`, `m_ox`, `F_inj`, the radial WKB action and `A` for a biased
    /// single-shell coaxial profile (module docs, "Coaxial cylindrical
    /// shells"). The action is `2 ∫ κ dr` at the cathode Fermi level over
    /// the whole shell, evaluated with the shared WKB integral in a
    /// [`GaussLegendre`] rule of order 16; `F_inj` is the local field at the
    /// injecting shell boundary, the inner one for `V < 0` and the outer one
    /// for `V > 0`.
    ///
    /// # Errors
    ///
    /// [`ConductionError::OutsideRegime`] for a multilayer or a planar
    /// profile, for `V = 0`, for `φ_B <= 0`, and for `q |V_ox| <= φ_B`
    /// (trapezoidal barrier).
    pub fn radial_coefficients(
        &self,
        profile: &PotentialProfile,
    ) -> Result<FnRadialCoefficients, ConductionError> {
        let segs = profile.segments();
        if segs.len() != 1 {
            return Err(outside("single-layer profile required"));
        }
        if !profile.is_coaxial() {
            return Err(outside("coaxial profile required"));
        }
        let Some(cathode) = Cathode::of(profile) else {
            return Err(outside("zero applied voltage"));
        };
        if cathode.barrier <= 0.0 {
            return Err(outside("no barrier: phi_B <= 0"));
        }
        // q|V_ox| <= phi_B  <=>  the barrier at the anode interface is still
        // at or above the cathode Fermi level (trapezoidal).
        if cathode.anode_side_barrier >= 0.0 {
            return Err(outside("trapezoidal barrier: q|V_ox| <= phi_B"));
        }
        let q = constants::ELEMENTARY_CHARGE.value();
        let thickness = profile.thickness();
        let at = if cathode.at_far_end { thickness } else { 0.0 };
        let field = profile.local_slope(at)?.abs() / q;
        let m_ox = segs[0].effective_mass;
        let phi = cathode.barrier;
        let rule = GaussLegendre::new(RADIAL_ACTION_ORDER).map_err(|_| {
            ConductionError::InvalidParameter {
                name: "radial_action_order",
                value: RADIAL_ACTION_ORDER as f64,
            }
        })?;
        let action = wkb::wkb_exponent(profile, cathode.fermi_level, 0.0, thickness, &rule);
        let a = Parameter::try_new(
            prefactor_a(phi, m_ox),
            "A/V^2",
            Source::Formula(FN_RADIAL_FORMULA),
            None,
        )
        .map_err(|_| ConductionError::NonFiniteResult)?;
        Ok(FnRadialCoefficients {
            barrier: phi,
            effective_mass: m_ox,
            field,
            action,
            a,
        })
    }
}

fn outside(reason: &'static str) -> ConductionError {
    ConductionError::OutsideRegime {
        mechanism: NAME,
        reason,
    }
}

impl Conduction for FowlerNordheim {
    /// `J = A F^2 exp(-B/F)` in A/m^2 for a planar profile and
    /// `A F_inj^2 exp(-S)` with the radial WKB action `S` for a coaxial one,
    /// non-negative; exactly `0.0` at `V = 0`. The temperature and the
    /// defects are not used.
    fn current_density_checked(
        &self,
        profile: &PotentialProfile,
        _defects: &[ColumnDefect],
        _temperature: f64,
    ) -> Result<f64, ConductionError> {
        if profile.segments().len() != 1 {
            return Err(outside("single-layer profile required"));
        }
        if Cathode::of(profile).is_none() {
            return Ok(0.0);
        }
        if profile.is_coaxial() {
            let c = self.radial_coefficients(profile)?;
            let f = c.field;
            return Ok(c.a.value() * f * f * (-c.action).exp());
        }
        let c = self.coefficients(profile)?;
        let f = c.field;
        Ok(c.a.value() * f * f * (-c.b.value() / f).exp())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conduction::ConductionLayer;
    use crate::fields::{solve_stack_uncharged, Layer};

    const Q: f64 = constants::ELEMENTARY_CHARGE.value();
    const M0: f64 = constants::ELECTRON_MASS.value();

    // Illustrative (assumed) values for tests only, not material data.
    fn one_layer(t: f64, phi_ev: f64, m: f64, v: f64) -> PotentialProfile {
        let l = ConductionLayer::from_ev(
            Layer::new(t, 3.9),
            phi_ev,
            Source::Assumed,
            m,
            Source::Assumed,
        )
        .unwrap();
        let sol = solve_stack_uncharged(&[l.layer()], v).unwrap();
        PotentialProfile::new(&[l], &sol).unwrap()
    }

    #[test]
    fn coefficients_carry_the_formula_source() {
        let c = FowlerNordheim
            .coefficients(&one_layer(5e-9, 3.0, 0.5, 6.0))
            .unwrap();
        assert_eq!(c.a.source(), Source::Formula(FN_FORMULA));
        assert_eq!(c.b.unit(), "V/m");
        assert!((c.barrier / Q - 3.0).abs() < 1e-12);
        assert!((c.field - 6.0 / 5e-9).abs() < 1e-6 * c.field);
        assert_eq!(c.effective_mass, 0.5 * M0);
    }

    #[test]
    fn zero_bias_is_zero_and_multilayer_is_refused() {
        let p = one_layer(5e-9, 3.0, 0.5, 0.0);
        assert_eq!(FowlerNordheim.current_density(&p, &[], 300.0), Ok(0.0));
        let ls = [
            ConductionLayer::from_ev(
                Layer::new(2e-9, 3.9),
                3.0,
                Source::Assumed,
                0.5,
                Source::Assumed,
            )
            .unwrap(),
            ConductionLayer::from_ev(
                Layer::new(2e-9, 9.0),
                2.0,
                Source::Assumed,
                0.3,
                Source::Assumed,
            )
            .unwrap(),
        ];
        let sol = solve_stack_uncharged(&[ls[0].layer(), ls[1].layer()], 8.0).unwrap();
        let p2 = PotentialProfile::new(&ls, &sol).unwrap();
        assert!(matches!(
            FowlerNordheim.current_density(&p2, &[], 300.0),
            Err(ConductionError::OutsideRegime { .. })
        ));
    }
}

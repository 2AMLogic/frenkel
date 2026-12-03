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

use crate::conduction::injection::Cathode;
use crate::conduction::{ColumnDefect, Conduction, ConductionError, PotentialProfile};
use crate::constants;
use crate::parameter::{Parameter, Source};

/// Formula reference of `A` and `B`.
pub const FN_FORMULA: &str = "docs/design/m4-conduction.md s2.1";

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
    /// `φ_B`, `m_ox`, `F`, `A` and `B` for a biased single-layer profile.
    ///
    /// # Errors
    ///
    /// [`ConductionError::OutsideRegime`] for a multilayer profile, for
    /// `V = 0`, for `φ_B <= 0`, and for `q |V_ox| <= φ_B` (trapezoidal
    /// barrier).
    pub fn coefficients(
        &self,
        profile: &PotentialProfile,
    ) -> Result<FnCoefficients, ConductionError> {
        let segs = profile.segments();
        if segs.len() != 1 {
            return Err(outside("single-layer profile required"));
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
}

fn outside(reason: &'static str) -> ConductionError {
    ConductionError::OutsideRegime {
        mechanism: NAME,
        reason,
    }
}

impl Conduction for FowlerNordheim {
    /// `J = A F^2 exp(-B/F)` in A/m^2, non-negative; exactly `0.0` at
    /// `V = 0`. The temperature and the defects are not used.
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

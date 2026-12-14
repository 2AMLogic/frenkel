//! The band diagram of one column: the conduction-layer, electrode-offset,
//! interface-step and piecewise-linear potential-profile types that the
//! mechanisms of [`super`] take as input ([`ConductionLayer`],
//! [`ElectrodeOffsets`], [`InterfaceSteps`], [`Segment`] and
//! [`PotentialProfile`]), with the consistency tolerance
//! [`SOLUTION_CONSISTENCY_TOLERANCE`] of the profile's stack-solution check.
//!
//! This is a private submodule of [`super`]: every public item here is
//! re-exported there, so every public path stays `crate::conduction::*`. The
//! coordinate, the zero of energy and the sign convention that the docs of
//! [`PotentialProfile`] call "the module docs" are those of [`super`], with
//! the textbook source of the band diagram and the design note
//! `docs/design/m4-conduction.md` (sections 1, 5 and 11). The source of each
//! input is cited on its item; this module adds no equation of its own.
//!
//! The three fields of [`PotentialProfile`] are `pub(super)` so that
//! [`super::image_force`] can give the type its inherent methods, the barrier
//! heights and the image-force refinement, without a public accessor for the
//! raw pieces. The fourth, `radial`, is the coaxial cylindrical shape of the
//! pieces (issue #753): `None` for a planar profile, whose every result then
//! is bit for bit what it was before.

use super::injection::Cathode;
use super::ConductionError;
use crate::constants;
use crate::fields::{
    solve_coaxial_stack_uncharged, solve_stack_uncharged, CoaxialStackSolution, Geometry,
    GeometrySolution, Layer, StackSolution,
};
use crate::parameter::{unit, Parameter, Source};

/// Relative tolerance of the check that `field * thickness` equals the
/// solution's voltage drop in each layer. A pure consistency check, not a
/// physical quantity: [`crate::fields::solve_stack`] computes the drop as
/// exactly `field * thickness`, so a solution of the same stack agrees bit for
/// bit, and the tolerance only has to absorb a caller's own rounding while
/// still rejecting a solution of a different stack.
pub const SOLUTION_CONSISTENCY_TOLERANCE: f64 = 1e-9;

/// One layer of a stack with its conduction data.
///
/// Holds the [`crate::fields::Layer`] (thickness, relative permittivity) unchanged
/// and adds the two quantities M4 owns (design note section 11):
///
/// - `affinity_offset`: the barrier offset `ΔE` of the layer, the energy of
///   its conduction-band edge above the electrode Fermi level at zero field,
///   in J. For the injecting interface this is the barrier height `φ_B` of
///   design note section 2. It may be negative.
/// - `effective_mass`: the tunnelling effective mass `m_ox` in the layer, in
///   kg, finite and strictly positive.
///
/// Both are [`Parameter`]s, so each carries a source; a value nobody has
/// sourced is [`Source::Assumed`] (design note sections 2 and 7: every
/// barrier and mass is `assumed` until an implementation issue sources it).
///
/// Optionally the layer also carries valence-band inputs for hole conduction
/// ([`Self::with_valence_band`]): the hole barrier height and the hole
/// tunnelling mass. A layer without them is electron-only, and every result
/// of an electron-only stack is unchanged by their existence.
///
/// Thickness and permittivity are not checked here; [`crate::fields::solve_stack`]
/// validates them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConductionLayer {
    layer: Layer,
    affinity_offset: Parameter,
    effective_mass: Parameter,
    valence: Option<ValenceBand>,
}

/// The hole inputs of a [`ConductionLayer`].
#[derive(Debug, Clone, Copy, PartialEq)]
struct ValenceBand {
    /// Energy of the layer's valence-band edge below the electrode Fermi
    /// level at zero field, in J: the hole barrier height `φ_h`.
    offset: Parameter,
    /// Hole tunnelling effective mass, in kg.
    mass: Parameter,
}

impl ConductionLayer {
    /// Builds a conduction layer from SI parameters.
    ///
    /// `affinity_offset` must have the unit `"J"` and `effective_mass` the
    /// unit `"kg"`.
    ///
    /// # Errors
    ///
    /// [`ConductionError::WrongUnit`] for a wrong unit label, and
    /// [`ConductionError::InvalidEffectiveMass`] for a mass that is not
    /// strictly positive. (A [`Parameter`] is always finite.)
    pub fn new(
        layer: Layer,
        affinity_offset: Parameter,
        effective_mass: Parameter,
    ) -> Result<Self, ConductionError> {
        affinity_offset.expect_unit("affinity_offset", unit::ENERGY)?;
        let m = effective_mass.expect_unit("effective_mass", unit::MASS)?;
        if !(m.is_finite() && m > 0.0) {
            return Err(ConductionError::InvalidEffectiveMass(m));
        }
        Ok(Self {
            layer,
            affinity_offset,
            effective_mass,
            valence: None,
        })
    }

    /// The same layer with valence-band inputs for hole conduction.
    ///
    /// `hole_offset` (unit `"J"`) is the hole barrier height `φ_h`: the energy
    /// by which the layer's valence-band edge lies **below** the electrode
    /// Fermi level at zero field, so that a hole, whose energy is minus an
    /// electron's, sees a barrier `φ_h` just as an electron sees `ΔE`. For a
    /// layer with conduction-band offset `ΔE` and band gap `E_g` between
    /// electrodes of the same metal, `φ_h = E_g - ΔE` \[textbook\]: S. M. Sze
    /// and K. K. Ng, *Physics of Semiconductor Devices*, 3rd ed. (Wiley,
    /// 2007), chapter 4. `hole_mass` (unit `"kg"`) is the hole tunnelling
    /// mass, strictly positive.
    ///
    /// # Errors
    ///
    /// [`ConductionError::WrongUnit`] for a wrong unit label and
    /// [`ConductionError::InvalidEffectiveMass`] for a mass that is not
    /// strictly positive.
    pub fn with_valence_band(
        self,
        hole_offset: Parameter,
        hole_mass: Parameter,
    ) -> Result<Self, ConductionError> {
        hole_offset.expect_unit("hole_offset", unit::ENERGY)?;
        let m = hole_mass.expect_unit("hole_mass", unit::MASS)?;
        if !(m.is_finite() && m > 0.0) {
            return Err(ConductionError::InvalidEffectiveMass(m));
        }
        Ok(Self {
            valence: Some(ValenceBand {
                offset: hole_offset,
                mass: hole_mass,
            }),
            ..self
        })
    }

    /// [`Self::with_valence_band`] from a hole barrier in eV and a mass as a
    /// ratio to the free-electron mass, converted as in [`Self::from_ev`].
    /// No uncertainty is stated on either result.
    ///
    /// # Errors
    ///
    /// [`ConductionError::InvalidAffinityOffset`] for a non-finite offset and
    /// [`ConductionError::InvalidEffectiveMass`] for a ratio that is not
    /// finite and strictly positive.
    pub fn with_valence_band_ev(
        self,
        hole_offset_ev: f64,
        offset_source: Source,
        hole_mass_ratio: f64,
        mass_source: Source,
    ) -> Result<Self, ConductionError> {
        let offset_j = hole_offset_ev * constants::ELEMENTARY_CHARGE.value();
        let mass_kg = hole_mass_ratio * constants::ELECTRON_MASS.value();
        let offset = Parameter::try_new(offset_j, unit::ENERGY, offset_source, None)
            .map_err(|_| ConductionError::InvalidAffinityOffset(offset_j))?;
        if !(mass_kg.is_finite() && mass_kg > 0.0) {
            return Err(ConductionError::InvalidEffectiveMass(mass_kg));
        }
        let mass = Parameter::try_new(mass_kg, unit::MASS, mass_source, None)
            .map_err(|_| ConductionError::InvalidEffectiveMass(mass_kg))?;
        self.with_valence_band(offset, mass)
    }

    /// The hole barrier height `φ_h`, in J, when valence-band inputs are set.
    #[must_use]
    pub fn hole_offset(&self) -> Option<Parameter> {
        self.valence.map(|v| v.offset)
    }

    /// The hole tunnelling mass, in kg, when valence-band inputs are set.
    #[must_use]
    pub fn hole_mass(&self) -> Option<Parameter> {
        self.valence.map(|v| v.mass)
    }

    /// The electron-like view of the layer's hole problem: the same geometry
    /// with the hole barrier as `affinity_offset` and the hole mass as
    /// `effective_mass`, or `None` without valence-band inputs. A hole sees
    /// the potential energy `-E`, so the hole problem under bias `V` is the
    /// electron problem of this view under `-V`.
    pub(crate) fn hole_view(&self) -> Option<Self> {
        self.valence.map(|v| Self {
            layer: self.layer,
            affinity_offset: v.offset,
            effective_mass: v.mass,
            valence: None,
        })
    }

    /// Builds a conduction layer from an offset in eV and a mass as a ratio
    /// to the free-electron mass `m0`.
    ///
    /// The offset is converted with `1 eV = q J` ([`constants::ELEMENTARY_CHARGE`])
    /// and the mass with [`constants::ELECTRON_MASS`]; no other constant is
    /// used. No uncertainty is stated on either result.
    ///
    /// # Errors
    ///
    /// [`ConductionError::InvalidAffinityOffset`] for a non-finite offset and
    /// [`ConductionError::InvalidEffectiveMass`] for a ratio that is not
    /// finite and strictly positive (the value in the error is in SI).
    pub fn from_ev(
        layer: Layer,
        offset_ev: f64,
        offset_source: Source,
        mass_ratio: f64,
        mass_source: Source,
    ) -> Result<Self, ConductionError> {
        let offset_j = offset_ev * constants::ELEMENTARY_CHARGE.value();
        let mass_kg = mass_ratio * constants::ELECTRON_MASS.value();
        let affinity_offset = Parameter::try_new(offset_j, unit::ENERGY, offset_source, None)
            .map_err(|_| ConductionError::InvalidAffinityOffset(offset_j))?;
        if !(mass_kg.is_finite() && mass_kg > 0.0) {
            return Err(ConductionError::InvalidEffectiveMass(mass_kg));
        }
        let effective_mass = Parameter::try_new(mass_kg, unit::MASS, mass_source, None)
            .map_err(|_| ConductionError::InvalidEffectiveMass(mass_kg))?;
        Self::new(layer, affinity_offset, effective_mass)
    }

    /// The geometry and dielectric data, as given to [`crate::fields::solve_stack`].
    #[must_use]
    pub const fn layer(&self) -> Layer {
        self.layer
    }

    /// The barrier offset `ΔE`, in J.
    #[must_use]
    pub const fn affinity_offset(&self) -> Parameter {
        self.affinity_offset
    }

    /// The tunnelling effective mass, in kg.
    #[must_use]
    pub const fn effective_mass(&self) -> Parameter {
        self.effective_mass
    }
}

/// The barrier shift of each electrode, for a stack whose two electrodes are
/// not the same metal (design note `docs/design/m4-conduction.md`, section 1).
///
/// `at_origin` belongs to the electrode at `z = 0` and `at_far_end` to the one
/// at `z = L`. Each is the amount, in J, by which the barrier between that
/// electrode and its adjoining layer exceeds the layer's
/// [`ConductionLayer::affinity_offset`], so that the barrier height of the
/// `z = 0` interface is `ΔE_0 + at_origin` and that of the `z = L` interface
/// is `ΔE_{n-1} + at_far_end`. In the textbook MIS band diagram this is the
/// metal work function `Φ_M` measured from a common reference (the work
/// function of the metal the layer offsets were quoted for), so a value may be
/// negative. \[textbook\]: S. M. Sze and K. K. Ng, *Physics of Semiconductor
/// Devices*, 3rd ed. (Wiley, 2007), chapter 4.
///
/// Unequal shifts mean the two electrodes sit at different Fermi levels in
/// vacuum, which at equal terminal potential leaves the flat-band voltage
/// `V_fb = (at_origin - at_far_end) / q` across the stack. The built-in field
/// that follows enters the [`PotentialProfile`] as the uncharged stack solve
/// at `-V_fb`, the rise `at_far_end - at_origin`, so an uncharged stack under
/// an applied `V` carries the field of a single solve at `V - V_fb` and the
/// two cancel at `V = V_fb` (see [`PotentialProfile::with_electrodes`]; with
/// [`InterfaceSteps`] the rise also carries their sum, see
/// [`PotentialProfile::with_interface_steps`]); equal shifts only raise every
/// barrier by the same amount.
///
/// Both are [`Parameter`]s, so each carries a source; a value nobody has
/// sourced is [`Source::Assumed`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ElectrodeOffsets {
    at_origin: Parameter,
    at_far_end: Parameter,
}

impl ElectrodeOffsets {
    /// Builds the offsets from SI parameters, both with the unit `"J"`.
    ///
    /// # Errors
    ///
    /// [`ConductionError::WrongUnit`] for a wrong unit label.
    pub fn new(at_origin: Parameter, at_far_end: Parameter) -> Result<Self, ConductionError> {
        at_origin.expect_unit("electrode_offset_origin", unit::ENERGY)?;
        at_far_end.expect_unit("electrode_offset_far_end", unit::ENERGY)?;
        Ok(Self {
            at_origin,
            at_far_end,
        })
    }

    /// Builds the offsets from values in eV, converted with `1 eV = q J`
    /// ([`constants::ELEMENTARY_CHARGE`]). No uncertainty is stated.
    ///
    /// # Errors
    ///
    /// [`ConductionError::InvalidAffinityOffset`] for a non-finite value (the
    /// value in the error is in J).
    pub fn from_ev(
        at_origin_ev: f64,
        origin_source: Source,
        at_far_end_ev: f64,
        far_end_source: Source,
    ) -> Result<Self, ConductionError> {
        let q = constants::ELEMENTARY_CHARGE.value();
        let make = |ev: f64, source| {
            Parameter::try_new(ev * q, unit::ENERGY, source, None)
                .map_err(|_| ConductionError::InvalidAffinityOffset(ev * q))
        };
        Self::new(
            make(at_origin_ev, origin_source)?,
            make(at_far_end_ev, far_end_source)?,
        )
    }

    /// The shift of the electrode at `z = 0`, in J.
    #[must_use]
    pub const fn at_origin(&self) -> Parameter {
        self.at_origin
    }

    /// The shift of the electrode at `z = L`, in J.
    #[must_use]
    pub const fn at_far_end(&self) -> Parameter {
        self.at_far_end
    }
}

/// A signed potential-energy step at each internal interface of a stack, for
/// the band-lineup deviation of an interface (an interface dipole) that the
/// bulk [`ConductionLayer::affinity_offset`] values do not describe.
///
/// A stack of `n` layers has `n - 1` internal interfaces and takes `n - 1`
/// steps; step `j` sits between layer `j` and layer `j + 1`. It is the energy,
/// in J, by which `U` on the far-end (`z`-larger) side exceeds `U` on the
/// near side, beyond the difference of the two layers' barrier offsets, so a
/// positive step raises the barrier an electron meets going towards increasing
/// `z` and lowers it going towards decreasing `z`. The steps at the two
/// electrode interfaces are the [`ElectrodeOffsets`] and are not repeated here.
///
/// Every step is a [`Parameter`] and carries its [`Source`]; there is no
/// default and nothing here is fitted. The effect of a step is exactly that of
/// adding it to the offsets of all layers beyond the interface and subtracting
/// it from the far-end electrode shift; this type exists so that the number
/// has a source of its own.
#[derive(Debug, Clone, PartialEq)]
pub struct InterfaceSteps {
    steps: Vec<Parameter>,
}

impl InterfaceSteps {
    /// Builds the steps from SI parameters, each with the unit `"J"`.
    ///
    /// # Errors
    ///
    /// [`ConductionError::WrongUnit`] for a wrong unit label and
    /// [`ConductionError::InvalidAffinityOffset`] for a non-finite value.
    pub fn new(steps: Vec<Parameter>) -> Result<Self, ConductionError> {
        for p in &steps {
            let v = p.expect_unit("interface_step", unit::ENERGY)?;
            if !v.is_finite() {
                return Err(ConductionError::InvalidAffinityOffset(v));
            }
        }
        Ok(Self { steps })
    }

    /// Builds the steps from `(value in eV, source)` pairs, converted with
    /// `1 eV = q J`. No uncertainty is stated.
    ///
    /// # Errors
    ///
    /// [`ConductionError::InvalidAffinityOffset`] for a non-finite value (the
    /// value in the error is in J).
    pub fn from_ev(steps_ev: &[(f64, Source)]) -> Result<Self, ConductionError> {
        let q = constants::ELEMENTARY_CHARGE.value();
        let steps = steps_ev
            .iter()
            .map(|&(ev, source)| {
                Parameter::try_new(ev * q, unit::ENERGY, source, None)
                    .map_err(|_| ConductionError::InvalidAffinityOffset(ev * q))
            })
            .collect::<Result<Vec<_>, _>>()?;
        Self::new(steps)
    }

    /// The steps, in J, in increasing `z`.
    #[must_use]
    pub fn steps(&self) -> &[Parameter] {
        &self.steps
    }

    /// The number of steps.
    #[must_use]
    pub fn len(&self) -> usize {
        self.steps.len()
    }

    /// True for no steps (the only valid input for a one-layer stack).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.steps.is_empty()
    }

    /// Checks that there is one step per internal interface of `layers`
    /// layers.
    ///
    /// # Errors
    ///
    /// [`ConductionError::InterfaceStepCount`] otherwise.
    pub fn check_count(&self, layers: usize) -> Result<(), ConductionError> {
        let interfaces = layers.saturating_sub(1);
        if self.steps.len() == interfaces {
            Ok(())
        } else {
            Err(ConductionError::InterfaceStepCount {
                interfaces,
                steps: self.steps.len(),
            })
        }
    }
}

/// One piece of a [`PotentialProfile`]: a whole layer, or one interval of a
/// layer refined by [`PotentialProfile::with_image_force`].
///
/// The stored end values `u_start`, `u_end` are `U` on this layer's side of
/// each interface. In a planar profile `U` is linear between them, so an
/// integral of any function of `U` over the layer can run on this interval
/// alone, for example with [`crate::numerics::GaussLegendre::integrate`]. In
/// a coaxial profile ([`PotentialProfile::coaxial`]) the piece is a shell and
/// `U` is affine in `ln r` instead: [`Self::value`] is the planar shape only,
/// [`PotentialProfile::value`] is right for either.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Segment {
    /// Index of the layer (same order as the stack solve).
    pub layer: usize,
    /// Lower end of the layer, in m.
    pub z_start: f64,
    /// Upper end of the layer, in m.
    pub z_end: f64,
    /// `U` at `z_start`, on this layer's side of the interface, in J.
    pub u_start: f64,
    /// `U` at `z_end`, on this layer's side of the interface, in J.
    pub u_end: f64,
    /// Effective mass in the layer, in kg.
    pub effective_mass: f64,
}

impl Segment {
    /// `U` at `z` by linear interpolation; `z` is not range-checked.
    #[must_use]
    pub fn value(&self, z: f64) -> f64 {
        let s = (z - self.z_start) / (self.z_end - self.z_start);
        self.u_start + (self.u_end - self.u_start) * s
    }

    /// The slope `dU/dz` in the layer, in J/m (equal to `q E` of the layer).
    #[must_use]
    pub fn slope(&self) -> f64 {
        (self.u_end - self.u_start) / (self.z_end - self.z_start)
    }

    /// `U` at `z` on the coaxial (logarithmic) shape of this piece, in J.
    ///
    /// `r_start` is the inner radius of the shell and `log_term` its
    /// `k = ln_1p(d / r_start)`. With `t = ln_1p((z - z_start) / r_start)`
    /// the potential of a charge-free shell is affine in `t`
    /// ([`crate::fields::CoaxialStackSolution::potential_in_shell`]), so
    ///
    /// ```text
    /// U(z) = u_start - (u_start - u_end) * t / k
    /// ```
    ///
    /// which is [`Self::value`] as `r_start -> inf` (`t / k -> (z - z_start) / d`).
    /// Both logarithms are `ln_1p` of a small ratio, so a thin shell far from
    /// the axis keeps full precision. The stored end values are returned
    /// exactly at the ends.
    #[must_use]
    pub(super) fn log_value(&self, z: f64, r_start: f64, log_term: f64) -> f64 {
        if z == self.z_start {
            return self.u_start;
        }
        if z == self.z_end {
            return self.u_end;
        }
        let t = ((z - self.z_start) / r_start).ln_1p();
        self.u_start - (self.u_start - self.u_end) * (t / log_term)
    }
}

/// The coaxial cylindrical shape of a [`PotentialProfile`] (issue #753).
#[derive(Debug, Clone, PartialEq)]
pub(super) struct Radial {
    /// The [`Geometry::CoaxialCylindrical`] value, with the provenance of
    /// `r_inner`.
    geometry: Geometry,
    /// Signed terminal voltage of the radial solve, excluding built-in fields.
    voltage: f64,
    /// Inner electrode radius `r_0`, in m.
    r_inner: f64,
    /// `k_j = ln_1p(d_j / r_j)` of each piece, with `r_j = r_0 + z_start`
    /// its inner radius.
    log_terms: Vec<f64>,
    /// Signed drop across each shell, including the built-in field, in V.
    voltage_drop: Vec<f64>,
}

impl Radial {
    /// The inner electrode radius `r_0`, in m.
    pub(super) const fn r_inner(&self) -> f64 {
        self.r_inner
    }

    /// The logarithmic term `k_j` of piece `piece`.
    pub(super) fn log_term(&self, piece: usize) -> f64 {
        self.log_terms[piece]
    }

    /// [`Segment::log_value`] on piece `piece`.
    fn value(&self, piece: usize, seg: &Segment, z: f64) -> f64 {
        seg.log_value(z, self.r_inner + seg.z_start, self.log_terms[piece])
    }

    /// `q E_r(r) = q ΔV_j / (k_j r)` from the electrostatic solve. Subtracting
    /// the barrier energies at the shell ends would lose small voltage drops.
    fn slope(&self, piece: usize, z: f64) -> f64 {
        let r = self.r_inner + z;
        constants::ELEMENTARY_CHARGE.value()
            * (self.voltage_drop[piece] / (self.log_terms[piece] * r))
    }
}

/// The electron potential energy `U(z)` along one column, in J.
///
/// Exactly piecewise linear in a planar stack: one [`Segment`] per layer,
/// with a step at each interface equal to the difference of the barrier
/// offsets. Exactly piecewise logarithmic in a coaxial cylindrical one
/// ([`Self::coaxial`]; see "Coaxial cylindrical shells"). There is no grid
/// and no discretisation parameter. See the module docs for the coordinate,
/// the zero of energy and the sign convention.
///
/// The profile depends only on the conduction layers and one stack solution
/// ([`StackSolution`], or [`CoaxialStackSolution`] for a coaxial stack). A
/// non-uniform geometry (design note section 5, M3 input 2) can therefore
/// supply one solution per column once M3 fixes how per-cell fields are
/// sampled; that interface is not defined here.
///
/// # Coaxial cylindrical shells (issue #753)
///
/// Built from the shared charge-free radial solve of [`crate::fields`]
/// (issue #752) by [`Self::coaxial`] or [`Self::with_geometry`]. `z` is the
/// radial depth outward from the inner electrode, the electrode at the
/// applied potential `V`: `z = 0` is `r = r_inner` and `z = L` is `r_outer`,
/// the grounded electrode. In shell `j` the electrostatic potential follows
/// the logarithmic form of the radial solution, so with `r_j = r_inner +
/// z_start` and `k_j = ln_1p(d_j / r_j)`
///
/// ```text
/// U(z) = u_start - (u_start - u_end) * ln_1p((z - z_start) / r_j) / k_j
/// ```
///
/// and the local slope `dU/dz = q E_r(r)` falls as `1 / r` within a shell
/// ([`Self::local_slope`]); the [`Segment::slope`] of a shell is its mean
/// over the radial path. The cathode convention is unchanged: for `V > 0`
/// the outer electrode injects and electrons travel inwards, for `V < 0` the
/// inner one injects. The two electrodes are not each other's mirror image
/// (their radii differ), so even a symmetric layer stack carries different
/// currents at `V` and `-V`, by `O(L / r_inner)`.
///
/// **Reference surface of the current density.** A mechanism's `J` is
/// referred to the injecting shell boundary, the cathode surface of radius
/// [`Self::cathode_radius`]. In a steady state the current per unit axial
/// length is the same at every radius, `I/L = 2 pi r J(r)`, so the density at
/// another radius `r` is `J(r) = (r_cathode / r) J`.
#[derive(Debug, Clone, PartialEq)]
pub struct PotentialProfile {
    /// `n + 1` layer boundaries, from `0` to the total thickness.
    pub(super) boundaries: Vec<f64>,
    pub(super) segments: Vec<Segment>,
    /// `qV`, the rise of `U` from `z = 0` to `z = L` caused by the applied
    /// voltage alone, in J (excludes any built-in field of the electrodes).
    /// Kept so that a refined or lowered copy ([`Self::with_image_force`])
    /// still reports the applied bias.
    pub(super) bias_energy: f64,
    /// The rise of the built-in potential energy over the stack,
    /// `w_far - w_origin - sum(steps)` in J: the second solve of unequal
    /// electrodes and of the interface steps. `0.0` without either.
    pub(super) built_in_rise: f64,
    /// The coaxial cylindrical shape of the pieces; `None` for a planar
    /// profile.
    pub(super) radial: Option<Radial>,
}

/// The electrostatic solution a [`PotentialProfile`] is built from: the
/// per-layer fields of a planar stack, or the shell boundaries of a
/// charge-free coaxial one.
enum Shape<'a> {
    /// [`StackSolution`] of the planar stack.
    Planar(&'a StackSolution),
    /// [`CoaxialStackSolution`] of the shell stack.
    Coaxial(&'a CoaxialStackSolution),
}

impl PotentialProfile {
    /// Builds the profile from the conduction layers and the solution of the
    /// same stack under the applied bias.
    ///
    /// `layers[i].layer()` must be the `i`-th layer passed to the stack
    /// solve. The fields are taken from `solution.field`; nothing is solved
    /// here.
    ///
    /// # Errors
    ///
    /// [`ConductionError::EmptyStack`] for no layers,
    /// [`ConductionError::LayerCountMismatch`] when `solution` has a different
    /// number of fields or voltage drops,
    /// [`ConductionError::InvalidThickness`] for a layer thickness that is
    /// not finite and positive (a layer [`crate::fields::solve_stack`] would
    /// have refused), [`ConductionError::InconsistentSolution`] when
    /// `field * thickness` differs from the voltage drop of a layer by more
    /// than [`SOLUTION_CONSISTENCY_TOLERANCE`] (a solution of a different
    /// stack), and [`ConductionError::NonFiniteProfile`] when a value of `U`
    /// is not finite.
    pub fn new(
        layers: &[ConductionLayer],
        solution: &StackSolution,
    ) -> Result<Self, ConductionError> {
        Self::build(layers, Shape::Planar(solution), None, None)
    }

    /// Like [`Self::new`], for electrodes with different barrier shifts.
    ///
    /// `solution` is still the stack solved under the applied voltage `V`
    /// alone. The built-in contribution is a second pass of the same uncharged
    /// stack solve ([`solve_stack_uncharged`], linear in the voltage), divided
    /// over the layers for the rise `at_far_end - at_origin` — that is, a
    /// solve at `-V_fb` for the flat-band voltage
    /// `V_fb = (at_origin - at_far_end) / q` of [`ElectrodeOffsets`] — and its
    /// field is added to each layer's. Both solves being linear in the
    /// voltage, they add: an uncharged stack carries the field of a single
    /// solve at `V - V_fb`, the electrostatic part of `U` rises by
    /// `qV + (at_far_end - at_origin)` from `z = 0` to `z = L`, and the
    /// applied and built-in fields cancel at `V = V_fb`. That cancellation is
    /// what makes `V_fb` the flat-band voltage, and it is zero field rather
    /// than a flat band edge: the built-in solve leaves every
    /// [`ConductionLayer::affinity_offset`] alone (each layer is raised by the
    /// same `at_far_end`), so a step of `ΔE_i - ΔE_{i-1}` remains at every
    /// internal interface at `V = V_fb`.
    ///
    /// Then every `U` is raised by `at_far_end`, so the barrier at the
    /// `z = L` interface is `ΔE + at_far_end`
    /// and that at the `z = 0` interface `ΔE + at_origin`, each measured from
    /// the Fermi level of its own electrode. The Fermi levels do not move: they
    /// stay at `0` and `-qV`, so [`Self::applied_voltage`] is still `V`, and
    /// at `V = 0` no mechanism has a cathode and every one returns exactly
    /// `0.0` (no net current at equilibrium) even though the built-in field is
    /// not zero.
    ///
    /// # Errors
    ///
    /// Those of [`Self::new`], and [`ConductionError::Field`] when the layers
    /// are not a stack [`solve_stack_uncharged`] accepts (a permittivity that
    /// is not finite and positive).
    pub fn with_electrodes(
        layers: &[ConductionLayer],
        solution: &StackSolution,
        electrodes: &ElectrodeOffsets,
    ) -> Result<Self, ConductionError> {
        Self::build(layers, Shape::Planar(solution), Some(electrodes), None)
    }

    /// Like [`Self::with_electrodes`] (or [`Self::new`] for `electrodes =
    /// None`), with a potential step at each internal interface
    /// ([`InterfaceSteps`]).
    ///
    /// With `c_i = s_0 + ... + s_{i-1}` and `S` the sum of all steps, layer
    /// `i` has its offset raised by `c_i + (w_far - S)` (`w_far` is the
    /// far-end electrode shift, zero without electrodes), and the built-in
    /// potential is solved for the rise `w_far - w_origin - S`. The electrode
    /// barriers are then `ΔE_0 + w_origin` and `ΔE_{n-1} + w_far` as without
    /// steps, the Fermi levels stay at `0` and `-qV`, and the steps enter the
    /// profile through the built-in field alone. All steps zero is the profile
    /// of [`Self::with_electrodes`] bit for bit.
    ///
    /// # Errors
    ///
    /// Those of [`Self::with_electrodes`], and
    /// [`ConductionError::InterfaceStepCount`] when `steps` does not have one
    /// entry per internal interface.
    pub fn with_interface_steps(
        layers: &[ConductionLayer],
        solution: &StackSolution,
        electrodes: Option<&ElectrodeOffsets>,
        steps: &InterfaceSteps,
    ) -> Result<Self, ConductionError> {
        Self::build(layers, Shape::Planar(solution), electrodes, Some(steps))
    }

    /// Builds the profile of a charge-free coaxial cylindrical shell stack
    /// from the conduction layers and the shared radial solution
    /// ([`crate::fields::solve_coaxial_stack_uncharged`]) of the same stack
    /// under the applied bias (issue #753).
    ///
    /// `layers[i].layer()` must be the `i`-th shell passed to the radial
    /// solve, inner to outer: `z = 0` is the inner electrode at `V` and
    /// `z = L` the grounded outer electrode. In each shell `U` follows the
    /// logarithmic potential (the type docs). As with [`Self::new`], nothing
    /// is solved here.
    ///
    /// # Errors
    ///
    /// [`ConductionError::EmptyStack`] for no layers,
    /// [`ConductionError::LayerCountMismatch`] when `solution` has a
    /// different number of shells or per-shell voltage drops,
    /// [`ConductionError::BoundaryCountMismatch`] for the wrong number of
    /// boundary potentials, [`ConductionError::InvalidThickness`] for
    /// a layer thickness that is not finite and positive,
    /// [`ConductionError::InconsistentSolution`] when a shell of `solution`
    /// differs in thickness or permittivity from the conduction layer of the
    /// same index (a solution of a different stack), and
    /// [`ConductionError::NonFiniteProfile`] when a value of `U` is not
    /// finite.
    pub fn coaxial(
        layers: &[ConductionLayer],
        solution: &CoaxialStackSolution,
    ) -> Result<Self, ConductionError> {
        Self::build(layers, Shape::Coaxial(solution), None, None)
    }

    /// Builds the profile for the geometry `solution` was solved in
    /// ([`crate::fields::solve_stack_uncharged_with_geometry`]), with the
    /// optional [`ElectrodeOffsets`] and [`InterfaceSteps`]. A planar
    /// solution gives [`Self::with_interface_steps`] (and so [`Self::new`]
    /// and [`Self::with_electrodes`] for the `None`s); a coaxial one gives
    /// the same construction on the logarithmic shells, where the built-in
    /// field of unequal electrodes is the radial solve at `-V_fb` and so
    /// divides over the shells as the applied voltage does.
    ///
    /// # Errors
    ///
    /// As [`Self::with_interface_steps`] for a planar solution and as
    /// [`Self::coaxial`] (with [`ConductionError::InterfaceStepCount`] and
    /// [`ConductionError::Field`]) for a coaxial one.
    pub fn with_geometry(
        layers: &[ConductionLayer],
        solution: &GeometrySolution,
        electrodes: Option<&ElectrodeOffsets>,
        steps: Option<&InterfaceSteps>,
    ) -> Result<Self, ConductionError> {
        match solution {
            GeometrySolution::Planar(sol) => match (electrodes, steps) {
                (e, Some(st)) => Self::build(layers, Shape::Planar(sol), e, Some(st)),
                (Some(e), None) => Self::build(layers, Shape::Planar(sol), Some(e), None),
                (None, None) => Self::build(layers, Shape::Planar(sol), None, None),
            },
            GeometrySolution::CoaxialCylindrical(sol) => {
                Self::build(layers, Shape::Coaxial(sol), electrodes, steps)
            }
        }
    }

    fn build(
        layers: &[ConductionLayer],
        shape: Shape<'_>,
        electrodes: Option<&ElectrodeOffsets>,
        steps: Option<&InterfaceSteps>,
    ) -> Result<Self, ConductionError> {
        if layers.is_empty() {
            return Err(ConductionError::EmptyStack);
        }
        match &shape {
            Shape::Planar(solution) => {
                if solution.field.len() != layers.len() {
                    return Err(ConductionError::LayerCountMismatch {
                        layers: layers.len(),
                        fields: solution.field.len(),
                    });
                }
                if solution.voltage_drop.len() != layers.len() {
                    return Err(ConductionError::LayerCountMismatch {
                        layers: layers.len(),
                        fields: solution.voltage_drop.len(),
                    });
                }
            }
            Shape::Coaxial(solution) => {
                if solution.layers().len() != layers.len() {
                    return Err(ConductionError::LayerCountMismatch {
                        layers: layers.len(),
                        fields: solution.layers().len(),
                    });
                }
                if !solution.voltage.is_finite() {
                    return Err(ConductionError::NonFiniteProfile);
                }
                if solution.boundary_potential.len() != layers.len() + 1 {
                    return Err(ConductionError::BoundaryCountMismatch {
                        expected: layers.len() + 1,
                        actual: solution.boundary_potential.len(),
                    });
                }
                if solution.voltage_drop.len() != layers.len() {
                    return Err(ConductionError::LayerCountMismatch {
                        layers: layers.len(),
                        fields: solution.voltage_drop.len(),
                    });
                }
            }
        }
        for (i, l) in layers.iter().enumerate() {
            let t = l.layer.thickness;
            if !(t.is_finite() && t > 0.0) {
                return Err(ConductionError::InvalidThickness {
                    layer: i,
                    thickness: t,
                });
            }
        }
        match &shape {
            Shape::Planar(solution) => {
                for (i, l) in layers.iter().enumerate() {
                    let drop = solution.field[i] * l.layer.thickness;
                    let given = solution.voltage_drop[i];
                    let scale = drop.abs().max(given.abs());
                    // `==` admits equal infinities, which then fail as non-finite.
                    let consistent = drop == given
                        || (drop - given).abs() <= SOLUTION_CONSISTENCY_TOLERANCE * scale;
                    if !consistent {
                        return Err(ConductionError::InconsistentSolution { layer: i });
                    }
                }
            }
            // A radial solve has no per-shell field to compare with: the
            // solution carries its shells, so a mismatch of thickness or
            // permittivity is a solution of another stack.
            Shape::Coaxial(solution) => {
                for (i, l) in layers.iter().enumerate() {
                    if solution.layers()[i] != l.layer() {
                        return Err(ConductionError::InconsistentSolution { layer: i });
                    }
                }
            }
        }
        let q = constants::ELEMENTARY_CHARGE.value();

        let mut boundaries = Vec::with_capacity(layers.len() + 1);
        boundaries.push(0.0);
        let mut z = 0.0;
        for l in layers {
            z += l.layer.thickness;
            boundaries.push(z);
        }

        // `n + 1` values of `-q phi` at the boundaries, `U_pot(L)` exactly 0.
        let n = layers.len();
        let (u_pot, mut radial_drop) = match &shape {
            // phi(L) = 0 and phi(z_i) = sum_{j >= i} E_j t_j, accumulated
            // from the grounded end.
            Shape::Planar(solution) => {
                let mut u_pot = vec![0.0; n + 1];
                for i in (0..n).rev() {
                    u_pot[i] = u_pot[i + 1] - q * solution.field[i] * layers[i].layer.thickness;
                }
                (u_pot, Vec::new())
            }
            // phi at each shell boundary, as the radial solution reports it
            // (`phi(r_n) = 0`).
            Shape::Coaxial(solution) => (
                solution
                    .boundary_potential
                    .iter()
                    .map(|phi| -q * phi)
                    .collect(),
                solution.voltage_drop.clone(),
            ),
        };

        // Keep the planar bias convention. The radial solve supplies the
        // signed voltage directly, even below the precision of a barrier offset.
        let bias_energy: f64 = match &shape {
            Shape::Coaxial(sol) => q * sol.voltage,
            Shape::Planar(_) => layers
                .iter()
                .enumerate()
                .map(|(i, l)| {
                    let offset = l.affinity_offset.value();
                    (offset + u_pot[i + 1]) - (offset + u_pot[i])
                })
                .sum(),
        };

        // Electrode offsets (module docs): `w_far` raises every barrier, and
        // the built-in potential energy `u_bi` (`U_bi(L) = 0`, a rise of
        // `w_far - w_origin` over the stack) tilts the profile, so that
        // `U(0) - (-qV) = ΔE_0 + w_origin` and `U(L) = ΔE_{n-1} + w_far`. The
        // shift joins the layer offset first, so equal electrodes leave the
        // `z = 0` / `z = L` mirror symmetry of the arithmetic intact.
        //
        // Interface steps (`with_interface_steps`): `c[i]` is the sum of the
        // steps below layer `i`, `total` the sum of all of them.
        let mut c = vec![0.0; n];
        let mut total = 0.0;
        if let Some(st) = steps {
            st.check_count(n)?;
            for (i, s) in st.steps.iter().enumerate() {
                total += s.value();
                c[i + 1] = total;
            }
        }
        let has_steps = steps.is_some();
        let mut w_far = 0.0;
        let mut rise_bi = 0.0;
        let mut u_bi: Option<Vec<f64>> = None;
        if electrodes.is_some() || has_steps {
            let (w_origin, wf) =
                electrodes.map_or((0.0, 0.0), |e| (e.at_origin.value(), e.at_far_end.value()));
            w_far = wf - total;
            rise_bi = wf - w_origin - total;
            if rise_bi != 0.0 {
                let geo: Vec<Layer> = layers.iter().map(ConductionLayer::layer).collect();
                let mut u = vec![0.0; n + 1];
                match &shape {
                    Shape::Planar(_) => {
                        let bi = solve_stack_uncharged(&geo, rise_bi / q)
                            .map_err(ConductionError::Field)?;
                        for i in (0..n).rev() {
                            u[i] = u[i + 1] - q * bi.field[i] * layers[i].layer.thickness;
                        }
                    }
                    // The built-in field divides over the shells as the
                    // applied voltage does: the same radial solve at `-V_fb`.
                    Shape::Coaxial(sol) => {
                        let bi = solve_coaxial_stack_uncharged(
                            &geo,
                            sol.r_inner_parameter(),
                            rise_bi / q,
                        )
                        .map_err(ConductionError::Field)?;
                        for (drop, built_in) in radial_drop.iter_mut().zip(bi.voltage_drop) {
                            *drop += built_in;
                        }
                        for (i, phi) in bi.boundary_potential[..n].iter().enumerate() {
                            u[i] = -q * phi;
                        }
                    }
                }
                u_bi = Some(u);
            }
        }

        let segments: Vec<Segment> = layers
            .iter()
            .enumerate()
            .map(|(i, l)| {
                let offset = if electrodes.is_some() || has_steps {
                    l.affinity_offset.value() + (c[i] + w_far)
                } else {
                    l.affinity_offset.value()
                };
                let (mut u_start, mut u_end) = (offset + u_pot[i], offset + u_pot[i + 1]);
                if let Some(u) = &u_bi {
                    u_start += u[i];
                    u_end += u[i + 1];
                }
                Segment {
                    layer: i,
                    z_start: boundaries[i],
                    z_end: boundaries[i + 1],
                    u_start,
                    u_end,
                    effective_mass: l.effective_mass.value(),
                }
            })
            .collect();

        let finite = boundaries.iter().all(|b| b.is_finite())
            && radial_drop.iter().all(|v| v.is_finite())
            && segments
                .iter()
                .all(|s| s.u_start.is_finite() && s.u_end.is_finite());
        if !finite {
            return Err(ConductionError::NonFiniteProfile);
        }
        // The logarithmic term of each shell, `ln_1p(d_j / r_j)` with the
        // running inner radius the radial solve used.
        let radial = match &shape {
            Shape::Planar(_) => None,
            Shape::Coaxial(sol) => Some(Radial {
                geometry: sol.geometry(),
                voltage: sol.voltage,
                r_inner: sol.r_inner,
                voltage_drop: radial_drop,
                log_terms: (0..n)
                    .map(|i| {
                        let r_j = sol.r_inner + boundaries[i];
                        (layers[i].layer.thickness / r_j).ln_1p()
                    })
                    .collect(),
            }),
        };
        Ok(Self {
            boundaries,
            segments,
            bias_energy,
            built_in_rise: rise_bi,
            radial,
        })
    }

    /// Total thickness `L` of the column, in m.
    #[must_use]
    pub fn thickness(&self) -> f64 {
        self.boundaries[self.boundaries.len() - 1]
    }

    /// The `n + 1` layer boundaries, from `0` to [`Self::thickness`], in m.
    #[must_use]
    pub fn boundaries(&self) -> &[f64] {
        &self.boundaries
    }

    /// The segments, one per layer, in increasing `z`.
    #[must_use]
    pub fn segments(&self) -> &[Segment] {
        &self.segments
    }

    /// The index of the layer containing `z`.
    ///
    /// A point exactly on an interface belongs to the layer above it (larger
    /// `z`), except `z = L`, which belongs to the last layer. So `U` and the
    /// effective mass are right-continuous at interfaces.
    ///
    /// # Errors
    ///
    /// [`ConductionError::OutsideStack`] when `z` is not finite or lies
    /// outside `[0, L]`. There is no clamp.
    pub fn layer_index(&self, z: f64) -> Result<usize, ConductionError> {
        if !(z.is_finite() && z >= 0.0 && z <= self.thickness()) {
            return Err(ConductionError::OutsideStack(z));
        }
        // Number of interior boundaries at or below z.
        let interior = &self.boundaries[1..self.boundaries.len() - 1];
        let piece = interior.partition_point(|&b| b <= z);
        // One piece per layer, except in a profile refined by
        // `with_image_force`, whose pieces name their layer.
        Ok(self.segments[piece].layer)
    }

    /// `U(z)`, in J, with the interface rule of [`Self::layer_index`]: the
    /// linear piece of a planar profile, the logarithmic shell of a coaxial
    /// one.
    ///
    /// # Errors
    ///
    /// [`ConductionError::OutsideStack`] when `z` is outside `[0, L]`.
    pub fn value(&self, z: f64) -> Result<f64, ConductionError> {
        self.layer_index(z)?;
        let piece = self.piece_index(z);
        let seg = &self.segments[piece];
        Ok(match &self.radial {
            None => seg.value(z),
            Some(radial) => radial.value(piece, seg, z),
        })
    }

    /// Mean electric field in a profile segment, including any built-in field.
    pub(super) fn mean_field(&self, piece: usize) -> f64 {
        let seg = &self.segments[piece];
        match &self.radial {
            Some(radial) => radial.voltage_drop[piece] / (seg.z_end - seg.z_start),
            None => seg.slope() / constants::ELEMENTARY_CHARGE.value(),
        }
    }

    /// The slope `dU/dz` at `z`, in J/m, with the interface rule of
    /// [`Self::layer_index`]: the constant slope of the layer in a planar
    /// profile and, in a coaxial one, the local slope `q E_r(r)` of the
    /// logarithmic potential, which falls as `1 / r` within a shell.
    ///
    /// # Errors
    ///
    /// [`ConductionError::OutsideStack`] when `z` is outside `[0, L]`.
    pub fn local_slope(&self, z: f64) -> Result<f64, ConductionError> {
        self.layer_index(z)?;
        let piece = self.piece_index(z);
        let seg = &self.segments[piece];
        Ok(match &self.radial {
            None => seg.slope(),
            Some(radial) => radial.slope(piece, z),
        })
    }

    /// The [`Geometry`] of the stack: the [`Geometry::CoaxialCylindrical`]
    /// value, with its inner radius, for a coaxial profile
    /// ([`Self::coaxial`]) and [`Geometry::Planar`] otherwise.
    #[must_use]
    pub fn geometry(&self) -> Geometry {
        self.radial
            .as_ref()
            .map_or(Geometry::Planar, |r| r.geometry)
    }

    /// True for a coaxial cylindrical profile ([`Self::geometry`]).
    #[must_use]
    pub fn is_coaxial(&self) -> bool {
        self.radial.is_some()
    }

    /// The radius of the injecting electrode of a coaxial profile, in m: the
    /// reference surface of its current density. It is `r_inner` when the
    /// inner electrode is the cathode (`V < 0`) and `r_outer` when the outer
    /// one is (`V > 0`); `None` for a planar profile or at zero applied
    /// voltage, when there is no cathode.
    ///
    /// The current per unit axial length through that surface is
    /// `2 pi r_cathode J` for a mechanism's `J`, and the density at another
    /// radius `r` is `J(r) = (r_cathode / r) J`.
    #[must_use]
    pub fn cathode_radius(&self) -> Option<f64> {
        let radial = self.radial.as_ref()?;
        let cathode = Cathode::of(self)?;
        Some(if cathode.at_far_end {
            radial.r_inner + self.thickness()
        } else {
            radial.r_inner
        })
    }

    /// The effective mass at `z`, in kg, with the interface rule of
    /// [`Self::layer_index`].
    ///
    /// # Errors
    ///
    /// [`ConductionError::OutsideStack`] when `z` is outside `[0, L]`.
    pub fn effective_mass(&self, z: f64) -> Result<f64, ConductionError> {
        self.layer_index(z)?;
        Ok(self.segments[self.piece_index(z)].effective_mass)
    }

    /// The applied voltage `V = φ(0) − φ(L)`, in V, recovered from the
    /// profile: the potential part of `U` rises by `qV` from `z = 0` to
    /// `z = L` (the offsets cancel within each segment). The built-in field of
    /// [`ElectrodeOffsets`] is not counted: this is the terminal voltage.
    #[must_use]
    pub fn applied_voltage(&self) -> f64 {
        match &self.radial {
            Some(radial) => radial.voltage,
            None => self.bias_energy / constants::ELEMENTARY_CHARGE.value(),
        }
    }

    /// `qV`, the rise of `U` caused by the applied voltage alone, in J. Its
    /// sign picks the cathode (`injection`); the built-in field of
    /// [`ElectrodeOffsets`] is not part of it.
    pub(crate) fn bias_energy(&self) -> f64 {
        self.bias_energy
    }

    /// The signed voltage the electrostatic potential of the profile adds up
    /// to, in V: [`Self::applied_voltage`] plus the built-in rise of unequal
    /// electrodes and interface steps, `(w_far - w_origin - sum(steps)) / q`.
    /// Both solves being linear in the voltage, a stack solve at this bias
    /// gives the potential of the profile, the applied and the built-in field
    /// together (issue #754: the depth-dependent drives of a coaxial
    /// breakdown run read it).
    pub(super) fn effective_bias(&self) -> f64 {
        self.applied_voltage() + self.built_in_rise / constants::ELEMENTARY_CHARGE.value()
    }

    /// Index into [`Self::segments`] of the piece containing `z` (same
    /// interface rule as [`Self::layer_index`]; `z` already range-checked).
    fn piece_index(&self, z: f64) -> usize {
        let interior = &self.boundaries[1..self.boundaries.len() - 1];
        interior.partition_point(|&b| b <= z)
    }
}

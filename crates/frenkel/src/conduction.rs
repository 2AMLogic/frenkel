//! Conduction interface for one column of a stack (milestone M4).
//!
//! The shared types that every M4 mechanism (Fowler–Nordheim and direct
//! tunnelling, Poole–Frenkel, trap-assisted tunnelling, the post-breakdown
//! spot) uses. The specification is `docs/design/m4-conduction.md`, sections
//! 1, 5 and 11. This module defines:
//!
//! - [`ConductionLayer`]: a [`crate::fields::Layer`] plus the conduction data of that
//!   layer, the barrier (electron-affinity) offset and the effective mass.
//! - [`PotentialProfile`]: the electron potential energy `U(z)` along one
//!   column, exactly piecewise linear, built from a [`StackSolution`].
//! - [`ElectrodeOffsets`]: optional barrier shifts of the two electrodes.
//! - [`semiconductor`]: a doped semiconductor electrode (#472).
//! - [`ColumnDefect`]: the position of one defect in a column.
//! - [`Conduction`]: the calling convention of a mechanism, current density
//!   from `(profile, defects, temperature)`.
//!
//! The pre-breakdown mechanisms of design note sections 2.1 to 2.3 (#14) are
//! submodules: [`fowler_nordheim`], [`direct_tunnelling`] and
//! [`poole_frenkel`]. Trap-assisted tunnelling (section 2.4, #15) is
//! [`silc`], the post-breakdown spot (sections 3.1 and 3.2, #16) is [`qpc`],
//! and [`stack`] (section 4, #18) combines them into the stack I–V with the
//! series circuit and the voltage- and current-driven solves.
//!
//! It defines no stack, no field solve and no numerical routine. The layer
//! geometry and dielectric data, their validation and the per-layer field are
//! owned by [`crate::fields`] (design note section 11), and quadrature and
//! root finding by [`crate::numerics`] (design note section 8).
//!
//! # Units
//!
//! SI throughout: lengths in m, energies in J, masses in kg, temperature in K,
//! current density in A/m^2. The design note (section 1) says "energies in J
//! (eV at the interface of the parameter type)". The reading implemented here
//! is that the [`Parameter`] itself holds J, since a `Parameter` is an SI
//! `f64` whose unit is a label (`crate::parameter`, section "Units"), and eV
//! appear only in the convenience constructor [`ConductionLayer::from_ev`],
//! which converts with [`constants::ELEMENTARY_CHARGE`].
//!
//! # Coordinate and sign convention
//!
//! `z` is the coordinate `x` of [`crate::fields`]: `z = 0` is the electrode at
//! the applied potential `V`, `z = L` (the total thickness) is the electrode
//! at 0, and layer `i` of the profile is layer `i` of the stack solve. There
//! is no second coordinate system.
//!
//! `U(z)` is the potential energy of an electron, `U(z) = ΔE_i − q φ(z)`,
//! where `ΔE_i` is the barrier offset of the layer containing `z` and `φ(z)`
//! the electrostatic potential (`φ(0) = V`, `φ(L) = 0`). The zero of energy is
//! the Fermi level of the grounded electrode at `z = L`, so `U` includes the
//! applied voltage: the Fermi level of the electrode at `z = 0` sits at
//! `−qV`. In layer `i` the slope is `dU/dz = q E_i`, with `E_i` from
//! [`StackSolution::field`].
//!
//! Unequal electrodes: [`ElectrodeOffsets`] gives each electrode a barrier
//! shift `w_origin` (at `z = 0`) and `w_far` (at `z = L`), its work function
//! from a common reference, taken by [`PotentialProfile::with_electrodes`].
//! The Fermi levels stay at `0` and `−qV`, the barrier of each interface
//! changes by its electrode's shift, and a built-in field is added to every
//! layer: an uncharged stack solve for the rise `w_far − w_origin`, that is a
//! solve at `−V_fb` for the flat-band voltage
//! `V_fb = (w_origin − w_far) / q`. Being linear in the voltage it adds to
//! the applied one, so an uncharged stack carries the field of a single solve
//! at `V − V_fb` and the applied and built-in fields cancel at `V = V_fb`.
//! That is zero field, not a flat band edge: the barrier offsets `ΔE_i` are
//! untouched, so their steps remain at the internal interfaces. Without
//! offsets [`PotentialProfile::new`] is unchanged.
//!
//! Interface steps: [`InterfaceSteps`] gives each internal interface a signed
//! potential step `s_j` (an interface dipole), taken by
//! [`PotentialProfile::with_interface_steps`]. `U` on the far-end (`z`-larger)
//! side of the interface between layers `j` and `j + 1` is raised by `s_j`
//! relative to the near side, on top of the difference of the barrier offsets.
//! The barrier heights at the two electrodes stay what [`ElectrodeOffsets`]
//! says, so the sum of the steps tilts the built-in potential (design note
//! `docs/design/m4-conduction.md`, "Interface steps"). A step at an electrode
//! interface is [`ElectrodeOffsets`] itself.
//!
//! Design note section 1: a positive field means electrons are injected from
//! the cathode (the electrode at lower potential) towards the anode. For
//! `V > 0` the cathode is the electrode at `z = L`; electrons move towards
//! decreasing `z`, and the potential part `−q φ` drops by `qV` from the
//! cathode to the anode. For `V < 0` the roles of the electrodes swap. The
//! sign of the terminal current is fixed at the stack-I–V level, in
//! [`stack`] (#18; design note section 9, open question 6): positive for
//! `V > 0`, negative for `V < 0`. Mechanisms return a non-negative magnitude.
//!
//! The band diagram itself (conduction-band edge offset by the barrier height
//! and tilted by the field) is the standard textbook construction, e.g.
//! S. M. Sze and K. K. Ng, *Physics of Semiconductor Devices*, 3rd ed. (Wiley,
//! 2007), chapter 4 (MIS band diagrams). \[textbook\]
//!
//! # Determinism
//!
//! Every type here is plain data with no interior mutability, and a
//! [`Conduction`] mechanism takes `&self` and is `Sync`, so columns can be
//! evaluated in parallel with results independent of the thread count.
//!
//! ```
//! use frenkel::conduction::{ConductionLayer, PotentialProfile};
//! use frenkel::fields::{solve_stack_uncharged, Layer};
//! use frenkel::parameter::Source;
//!
//! // Illustrative (assumed) values: one 5 nm layer, 3 eV barrier, 0.5 m0.
//! let layer = Layer::new(5e-9, 3.9);
//! let cl = ConductionLayer::from_ev(layer, 3.0, Source::Assumed, 0.5, Source::Assumed).unwrap();
//! let sol = solve_stack_uncharged(&[layer], 1.0).unwrap();
//! let profile = PotentialProfile::new(&[cl], &sol).unwrap();
//! assert_eq!(profile.thickness(), 5e-9);
//! ```

use std::fmt;

pub mod direct_tunnelling;
pub mod fowler_nordheim;
pub mod graded;
pub mod image_force;
mod injection;
pub mod poole_frenkel;
pub mod semiconductor;

pub use direct_tunnelling::{DirectTunnelling, DtQuadrature, DtWindow, SupplyContacts};
pub use fowler_nordheim::{FnCoefficients, FowlerNordheim};
pub use graded::{GradedLayer, Grading};
pub use image_force::{BarrierHeights, ImageForce};
pub use poole_frenkel::{Lowering, PooleFrenkel};

use crate::constants;
use crate::fields::{solve_stack_uncharged, FieldError, Layer, StackSolution};
use crate::parameter::{unit, Parameter, Source, UnitMismatch};

/// Why a conduction type could not be built or a current not evaluated.
///
/// Non-exhaustive: mechanism issues (#14, #15, #16) may add variants.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ConductionError {
    /// The barrier offset is not finite, in J.
    InvalidAffinityOffset(f64),
    /// The effective mass is not finite and strictly positive, in kg.
    InvalidEffectiveMass(f64),
    /// A [`Parameter`] carries a unit label other than the one expected.
    WrongUnit(UnitMismatch),
    /// The profile was given no layers.
    EmptyStack,
    /// The number of conduction layers differs from the number of fields in
    /// the [`StackSolution`].
    LayerCountMismatch {
        /// Number of conduction layers.
        layers: usize,
        /// Number of per-layer fields in the solution.
        fields: usize,
    },
    /// A value of `U` came out non-finite.
    NonFiniteProfile,
    /// A layer thickness is not finite and strictly positive, in m.
    InvalidThickness {
        /// Index of the layer.
        layer: usize,
        /// The rejected thickness, in m.
        thickness: f64,
    },
    /// The [`StackSolution`] does not belong to the stack: in `layer`, the
    /// field times the thickness disagrees with the solution's voltage drop
    /// beyond [`SOLUTION_CONSISTENCY_TOLERANCE`], or the solution has no
    /// voltage drop for it.
    InconsistentSolution {
        /// Index of the first inconsistent layer.
        layer: usize,
    },
    /// A position lies outside `[0, L]` or is not finite, in m.
    OutsideStack(f64),
    /// A defect position is not finite or lies outside the stack.
    InvalidDefect {
        /// Index of the defect in the slice.
        index: usize,
        /// The rejected position, in m.
        z: f64,
    },
    /// The temperature is not finite and strictly positive, in K.
    InvalidTemperature(f64),
    /// A mechanism returned a non-finite current density.
    NonFiniteResult,
    /// The profile or bias lies outside the regime in which a mechanism's
    /// formula holds (for example Fowler–Nordheim below the triangular-barrier
    /// threshold, or a single-layer formula given a multilayer profile).
    OutsideRegime {
        /// The mechanism that refused.
        mechanism: &'static str,
        /// Which condition failed.
        reason: &'static str,
    },
    /// A mechanism parameter is out of range (for example a mass or a
    /// permittivity that is not strictly positive), in its SI unit.
    InvalidParameter {
        /// The parameter's name.
        name: &'static str,
        /// The rejected value.
        value: f64,
    },
    /// The built-in field of the electrode offsets could not be solved for
    /// the stack ([`PotentialProfile::with_electrodes`]).
    Field(FieldError),
    /// A hole solve was asked for on a stack in which some layer has no
    /// valence-band inputs ([`ConductionLayer::with_valence_band`]); a layer
    /// cannot be given a default hole barrier.
    MissingValenceBand {
        /// Index of the first layer without valence-band inputs.
        layer: usize,
    },
    /// A hole solve was asked for on a stack with electrode offsets
    /// ([`ElectrodeOffsets`]), which shift conduction-band barriers only. How
    /// an electrode's work function enters the hole barrier is not modelled.
    HolesWithElectrodeOffsets,
    /// A hole solve was asked for on a stack with interface steps
    /// ([`InterfaceSteps`]), which shift conduction-band edges only. How an
    /// interface dipole enters the valence band is not modelled.
    HolesWithInterfaceSteps,
    /// A hole solve was asked for on a stack with a semiconductor electrode
    /// ([`StackIv::with_semiconductor`]), whose valence-band (hole) supply is
    /// not modelled.
    HolesWithSemiconductor,
    /// The number of interface steps is not one fewer than the number of
    /// layers ([`InterfaceSteps`]).
    InterfaceStepCount {
        /// Number of internal interfaces, `layers - 1`.
        interfaces: usize,
        /// Number of steps given.
        steps: usize,
    },
    /// An adaptive energy window reached its hard cap without the omitted
    /// tail being shown negligible (issue #521): the value the integral
    /// would return there is a lower bound of unknown depth, not a result.
    /// An exact window (`DirectTunnelling::with_quadrature`) never raises
    /// this — it reports the truncation through its window flag instead.
    EnergyWindow {
        /// The window the integral had reached when it gave up, in units of
        /// `k_B T` above the cathode Fermi level.
        window_kt: f64,
    },
}

impl fmt::Display for ConductionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::InvalidAffinityOffset(v) => write!(f, "barrier offset {v} J is not finite"),
            Self::InvalidEffectiveMass(v) => {
                write!(f, "effective mass {v} kg is not finite and positive")
            }
            Self::WrongUnit(e) => fmt::Display::fmt(&e, f),
            Self::EmptyStack => write!(f, "the stack has no layers"),
            Self::LayerCountMismatch { layers, fields } => write!(
                f,
                "{layers} conduction layers but {fields} per-layer fields in the stack solution"
            ),
            Self::NonFiniteProfile => write!(f, "the potential profile is not finite"),
            Self::InvalidThickness { layer, thickness } => write!(
                f,
                "layer {layer}: thickness {thickness} m is not finite and positive"
            ),
            Self::InconsistentSolution { layer } => write!(
                f,
                "layer {layer}: the stack solution does not match the layer thickness"
            ),
            Self::OutsideStack(z) => write!(f, "position {z} m is outside the stack"),
            Self::InvalidDefect { index, z } => {
                write!(f, "defect {index}: position {z} m is outside the stack")
            }
            Self::InvalidTemperature(t) => {
                write!(f, "temperature {t} K is not finite and positive")
            }
            Self::NonFiniteResult => write!(f, "the current density is not finite"),
            Self::OutsideRegime { mechanism, reason } => {
                write!(
                    f,
                    "{mechanism}: outside the regime of the formula: {reason}"
                )
            }
            Self::InvalidParameter { name, value } => {
                write!(f, "parameter {name} = {value} is out of range")
            }
            Self::Field(e) => write!(f, "built-in field of the electrodes: {e}"),
            Self::MissingValenceBand { layer } => {
                write!(f, "layer {layer}: no valence-band inputs for the hole solve")
            }
            Self::HolesWithElectrodeOffsets => write!(
                f,
                "the hole solve does not support electrode offsets (they shift conduction-band barriers only)"
            ),
            Self::HolesWithInterfaceSteps => write!(
                f,
                "the hole solve does not support interface steps (they shift conduction-band edges only)"
            ),
            Self::HolesWithSemiconductor => write!(
                f,
                "the hole solve does not support a semiconductor electrode (its valence-band supply is not modelled)"
            ),
            Self::InterfaceStepCount { interfaces, steps } => write!(
                f,
                "{steps} interface steps for {interfaces} internal interfaces"
            ),
            Self::EnergyWindow { window_kt } => write!(
                f,
                "the energy window reached its cap of {window_kt} k_B T with the \
                 omitted tail not shown negligible: the value would be a lower \
                 bound, not a result (give an explicit window to accept it)"
            ),
        }
    }
}

impl std::error::Error for ConductionError {}

impl From<UnitMismatch> for ConductionError {
    fn from(e: UnitMismatch) -> Self {
        Self::WrongUnit(e)
    }
}

/// Checks the unit label of a conduction parameter and that it is strictly
/// positive. Shared by the mechanisms that take such parameters.
pub(crate) fn positive_parameter(
    p: Parameter,
    unit: &'static str,
    name: &'static str,
) -> Result<Parameter, ConductionError> {
    let value = p.expect_unit(name, unit)?;
    if value > 0.0 {
        Ok(p)
    } else {
        Err(ConductionError::InvalidParameter { name, value })
    }
}

/// `ln(1 + e^y)` without overflow or loss of precision for large `|y|`.
///
/// Written as `max(y, 0) + ln(1 + e^{-|y|})`, so the exponential is at most
/// 1. Shared by the mechanisms whose rate or supply function is a softplus.
pub(super) fn softplus(y: f64) -> f64 {
    y.max(0.0) + (-y.abs()).exp().ln_1p()
}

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

/// One linear piece of a [`PotentialProfile`]: a whole layer.
///
/// `U` is linear on `[z_start, z_end]`, so an integral of any function of
/// `U` over the layer can run on this interval alone, for example with
/// [`crate::numerics::GaussLegendre::integrate`].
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
}

/// The electron potential energy `U(z)` along one column, in J.
///
/// Exactly piecewise linear: one [`Segment`] per layer, with a step at each
/// interface equal to the difference of the barrier offsets. There is no grid
/// and no discretisation parameter. See the module docs for the coordinate,
/// the zero of energy and the sign convention.
///
/// The profile depends only on the conduction layers and one
/// [`StackSolution`]. A non-uniform geometry (design note section 5, M3
/// input 2) can therefore supply one `StackSolution` per column once M3
/// fixes how per-cell fields are sampled; that interface is not defined here.
#[derive(Debug, Clone, PartialEq)]
pub struct PotentialProfile {
    /// `n + 1` layer boundaries, from `0` to the total thickness.
    boundaries: Vec<f64>,
    segments: Vec<Segment>,
    /// `qV`, the rise of `U` from `z = 0` to `z = L` caused by the applied
    /// voltage alone, in J (excludes any built-in field of the electrodes).
    /// Kept so that a refined or lowered copy ([`Self::with_image_force`])
    /// still reports the applied bias.
    bias_energy: f64,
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
        Self::build(layers, solution, None, None)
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
        Self::build(layers, solution, Some(electrodes), None)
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
        Self::build(layers, solution, electrodes, Some(steps))
    }

    fn build(
        layers: &[ConductionLayer],
        solution: &StackSolution,
        electrodes: Option<&ElectrodeOffsets>,
        steps: Option<&InterfaceSteps>,
    ) -> Result<Self, ConductionError> {
        if layers.is_empty() {
            return Err(ConductionError::EmptyStack);
        }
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
        for (i, l) in layers.iter().enumerate() {
            let t = l.layer.thickness;
            if !(t.is_finite() && t > 0.0) {
                return Err(ConductionError::InvalidThickness {
                    layer: i,
                    thickness: t,
                });
            }
        }
        for (i, l) in layers.iter().enumerate() {
            let drop = solution.field[i] * l.layer.thickness;
            let given = solution.voltage_drop[i];
            let scale = drop.abs().max(given.abs());
            // `==` admits equal infinities, which then fail as non-finite.
            let consistent =
                drop == given || (drop - given).abs() <= SOLUTION_CONSISTENCY_TOLERANCE * scale;
            if !consistent {
                return Err(ConductionError::InconsistentSolution { layer: i });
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

        // -q phi at each boundary. phi(L) = 0 and phi(z_i) = sum_{j >= i}
        // E_j t_j, accumulated from the grounded end so U_pot(L) is exactly 0.
        let n = layers.len();
        let mut u_pot = vec![0.0; n + 1];
        for i in (0..n).rev() {
            u_pot[i] = u_pot[i + 1] - q * solution.field[i] * layers[i].layer.thickness;
        }

        // The rise caused by the applied voltage alone: the sum of the
        // per-layer rises of `offset + u_pot`, before any electrode offset.
        let bias_energy: f64 = layers
            .iter()
            .enumerate()
            .map(|(i, l)| {
                let offset = l.affinity_offset.value();
                (offset + u_pot[i + 1]) - (offset + u_pot[i])
            })
            .sum();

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
        let mut u_bi: Option<Vec<f64>> = None;
        if electrodes.is_some() || has_steps {
            let (w_origin, wf) =
                electrodes.map_or((0.0, 0.0), |e| (e.at_origin.value(), e.at_far_end.value()));
            w_far = wf - total;
            let rise_bi = wf - w_origin - total;
            if rise_bi != 0.0 {
                let geo: Vec<Layer> = layers.iter().map(ConductionLayer::layer).collect();
                let bi =
                    solve_stack_uncharged(&geo, rise_bi / q).map_err(ConductionError::Field)?;
                let mut u = vec![0.0; n + 1];
                for i in (0..n).rev() {
                    u[i] = u[i + 1] - q * bi.field[i] * layers[i].layer.thickness;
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
            && segments
                .iter()
                .all(|s| s.u_start.is_finite() && s.u_end.is_finite());
        if !finite {
            return Err(ConductionError::NonFiniteProfile);
        }
        Ok(Self {
            boundaries,
            segments,
            bias_energy,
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

    /// `U(z)`, in J, with the interface rule of [`Self::layer_index`].
    ///
    /// # Errors
    ///
    /// [`ConductionError::OutsideStack`] when `z` is outside `[0, L]`.
    pub fn value(&self, z: f64) -> Result<f64, ConductionError> {
        self.layer_index(z)?;
        Ok(self.segments[self.piece_index(z)].value(z))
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
        self.bias_energy / constants::ELEMENTARY_CHARGE.value()
    }

    /// `qV`, the rise of `U` caused by the applied voltage alone, in J. Its
    /// sign picks the cathode (`injection`); the built-in field of
    /// [`ElectrodeOffsets`] is not part of it.
    pub(crate) fn bias_energy(&self) -> f64 {
        self.bias_energy
    }

    /// Index into [`Self::segments`] of the piece containing `z` (same
    /// interface rule as [`Self::layer_index`]; `z` already range-checked).
    fn piece_index(&self, z: f64) -> usize {
        let interior = &self.boundaries[1..self.boundaries.len() - 1];
        interior.partition_point(|&b| b <= z)
    }
}

/// One defect in a column, as M4 sees it: its position `z` in m.
///
/// This is the M4-side view of a defective cell. M1 (#5) describes a defect
/// by its cell `(ix, iy, k)` on the lattice; the column is `(ix, iy)` and the
/// position follows from the layer index `k` and the cell size (design note
/// section 2.4 places the trap at the cell centre). M1 fixes no Rust type yet
/// (design note section 5), so this type is deliberately minimal and a later
/// issue bridges the two. `z` uses the [`PotentialProfile`] coordinate and
/// must lie in `[0, L]`; a defect exactly on an interface belongs to the
/// layer above it ([`PotentialProfile::layer_index`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ColumnDefect {
    /// Position along the column, in m.
    pub z: f64,
}

impl ColumnDefect {
    /// A defect at `z`, in m. Checked against the profile by
    /// [`Conduction::current_density`].
    #[must_use]
    pub const fn new(z: f64) -> Self {
        Self { z }
    }
}

/// Checks a temperature in K: finite and strictly positive.
///
/// # Errors
///
/// [`ConductionError::InvalidTemperature`] otherwise.
pub fn check_temperature(temperature: f64) -> Result<f64, ConductionError> {
    if temperature.is_finite() && temperature > 0.0 {
        Ok(temperature)
    } else {
        Err(ConductionError::InvalidTemperature(temperature))
    }
}

/// Checks that every defect lies in the stack described by `profile`.
///
/// # Errors
///
/// [`ConductionError::InvalidDefect`] for the first defect whose position is
/// not finite or is outside `[0, L]`.
pub fn check_defects(
    profile: &PotentialProfile,
    defects: &[ColumnDefect],
) -> Result<(), ConductionError> {
    for (index, d) in defects.iter().enumerate() {
        if profile.layer_index(d.z).is_err() {
            return Err(ConductionError::InvalidDefect { index, z: d.z });
        }
    }
    Ok(())
}

/// A conduction mechanism: the current density of one column.
///
/// The current density `J` is in A/m^2, positive for electron flow from the
/// cathode to the anode (design note section 1). Mechanisms are pure: they
/// take `&self`, are `Sync`, and hold no statics or interior mutability, so a
/// column's result does not depend on which thread computes it or how many
/// threads run.
///
/// Implement [`Conduction::current_density_checked`]. Callers use
/// [`Conduction::current_density`], which validates the inputs first; an
/// implementation should not override it.
pub trait Conduction: Sync {
    /// The current density for inputs already validated by
    /// [`Conduction::current_density`]: `temperature` is finite and positive
    /// and every defect lies in `[0, L]`.
    ///
    /// # Errors
    ///
    /// Any [`ConductionError`] the mechanism needs to report.
    fn current_density_checked(
        &self,
        profile: &PotentialProfile,
        defects: &[ColumnDefect],
        temperature: f64,
    ) -> Result<f64, ConductionError>;

    /// [`Conduction::current_density_checked`] with the carrier supply limited
    /// to energies at or above `supply_floor`, in J from the cathode Fermi
    /// level on the profile's carrier-energy scale (issue #512). The default
    /// ignores the floor: only a mechanism with a supply integral over
    /// energy ([`DirectTunnelling`]) overrides it; the others keep their
    /// present behaviour.
    ///
    /// # Errors
    ///
    /// As [`Conduction::current_density_checked`].
    fn current_density_checked_floored(
        &self,
        profile: &PotentialProfile,
        defects: &[ColumnDefect],
        temperature: f64,
        supply_floor: Option<f64>,
    ) -> Result<f64, ConductionError> {
        let _ = supply_floor;
        self.current_density_checked(profile, defects, temperature)
    }

    /// [`Conduction::current_density_checked`] with the contact chemical
    /// potentials of [`SupplyContacts`] (issue #516). The default keeps only
    /// the floor, as [`Conduction::current_density_checked_floored`]: only a
    /// mechanism with a supply integral ([`DirectTunnelling`]) uses the
    /// shifts.
    ///
    /// # Errors
    ///
    /// As [`Conduction::current_density_checked`].
    fn current_density_checked_contacts(
        &self,
        profile: &PotentialProfile,
        defects: &[ColumnDefect],
        temperature: f64,
        contacts: &SupplyContacts,
    ) -> Result<f64, ConductionError> {
        self.current_density_checked_floored(profile, defects, temperature, contacts.floor)
    }

    /// [`Conduction::current_density`] with contact chemical potentials, see
    /// [`Conduction::current_density_checked_contacts`].
    ///
    /// # Errors
    ///
    /// As [`Conduction::current_density`].
    fn current_density_contacts(
        &self,
        profile: &PotentialProfile,
        defects: &[ColumnDefect],
        temperature: f64,
        contacts: &SupplyContacts,
    ) -> Result<f64, ConductionError> {
        check_temperature(temperature)?;
        check_defects(profile, defects)?;
        let j = self.current_density_checked_contacts(profile, defects, temperature, contacts)?;
        if j.is_finite() {
            Ok(j)
        } else {
            Err(ConductionError::NonFiniteResult)
        }
    }

    /// [`Conduction::current_density_contacts`] together with the
    /// energy-window report of [`DirectTunnelling`] (issue #521): the window
    /// the mechanism integrated over, in the [`DtWindow`] of
    /// `DirectTunnelling::current_density_with_window`, and whether the
    /// omitted part of the integral was not shown negligible. The current is
    /// the same value [`Conduction::current_density_contacts`] returns. The
    /// default reports no window: only [`DirectTunnelling`] integrates over
    /// an energy window.
    ///
    /// # Errors
    ///
    /// As [`Conduction::current_density_contacts`].
    fn current_density_contacts_with_window(
        &self,
        profile: &PotentialProfile,
        defects: &[ColumnDefect],
        temperature: f64,
        contacts: &SupplyContacts,
    ) -> Result<(f64, Option<DtWindow>), ConductionError> {
        let j = self.current_density_contacts(profile, defects, temperature, contacts)?;
        Ok((j, None))
    }

    /// [`Conduction::current_density`] with a supply floor, see
    /// [`Conduction::current_density_checked_floored`]. `None` is
    /// bit-identical to [`Conduction::current_density`].
    ///
    /// # Errors
    ///
    /// As [`Conduction::current_density`].
    fn current_density_floored(
        &self,
        profile: &PotentialProfile,
        defects: &[ColumnDefect],
        temperature: f64,
        supply_floor: Option<f64>,
    ) -> Result<f64, ConductionError> {
        check_temperature(temperature)?;
        check_defects(profile, defects)?;
        let j =
            self.current_density_checked_floored(profile, defects, temperature, supply_floor)?;
        if j.is_finite() {
            Ok(j)
        } else {
            Err(ConductionError::NonFiniteResult)
        }
    }

    /// The current density of the column with potential profile `profile`,
    /// defects `defects` and temperature `temperature` in K.
    ///
    /// An empty `defects` slice is valid and means background conduction
    /// only.
    ///
    /// # Errors
    ///
    /// [`ConductionError::InvalidTemperature`] for a temperature that is not
    /// finite and positive, [`ConductionError::InvalidDefect`] for a defect
    /// outside the stack, [`ConductionError::NonFiniteResult`] if the
    /// mechanism returns a non-finite value, and any error of the mechanism.
    fn current_density(
        &self,
        profile: &PotentialProfile,
        defects: &[ColumnDefect],
        temperature: f64,
    ) -> Result<f64, ConductionError> {
        check_temperature(temperature)?;
        check_defects(profile, defects)?;
        let j = self.current_density_checked(profile, defects, temperature)?;
        if j.is_finite() {
            Ok(j)
        } else {
            Err(ConductionError::NonFiniteResult)
        }
    }
}

// Trap-assisted tunnelling through generated defects (design note section
// 2.4, #15).
pub mod silc;

pub use silc::TrapAssistedTunnelling;

// Post-breakdown conduction of the spot: the quantum point contact and the
// choice between it and an ohmic spot (design note sections 3.1 and 3.2, #16).
pub mod post_breakdown;
pub mod qpc;

// The WKB exponent shared by the tunnelling channels (#122).
mod wkb;

// The stack I–V: the channels above on one circuit with the spot, the series
// resistance and the voltage- and current-driven solves (design note section
// 4, #18).
pub mod stack;

pub use stack::{
    Drive, EnergyLoss, IvPoint, SeriesCircuit, Spot, SpotModel, StackError, StackIv, StackState,
};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fields::{solve_stack, solve_stack_uncharged};
    use crate::numerics::GaussLegendre;
    use crate::testing::rel_err;

    const Q: f64 = constants::ELEMENTARY_CHARGE.value();
    const M0: f64 = constants::ELECTRON_MASS.value();

    #[test]
    fn softplus_is_stable() {
        assert_eq!(softplus(1000.0), 1000.0);
        assert_eq!(softplus(-1000.0), 0.0);
        assert!((softplus(0.0) - 2f64.ln()).abs() < 1e-15);
    }

    // Illustrative (assumed) values for tests only, not material data: the
    // two-layer stack of the `fields.rs` tests with made-up offsets and masses.
    fn two_layer() -> Vec<ConductionLayer> {
        vec![
            ConductionLayer::from_ev(
                Layer::new(5e-9, 3.9),
                3.1,
                Source::Assumed,
                0.5,
                Source::Assumed,
            )
            .unwrap(),
            ConductionLayer::from_ev(
                Layer::new(3e-9, 20.0),
                1.5,
                Source::Assumed,
                0.2,
                Source::Assumed,
            )
            .unwrap(),
        ]
    }

    fn geometry(layers: &[ConductionLayer]) -> Vec<Layer> {
        layers.iter().map(ConductionLayer::layer).collect()
    }

    fn profile(layers: &[ConductionLayer], v: f64) -> PotentialProfile {
        let sol = solve_stack_uncharged(&geometry(layers), v).unwrap();
        PotentialProfile::new(layers, &sol).unwrap()
    }

    #[test]
    fn from_ev_converts_with_the_constants() {
        let l = ConductionLayer::from_ev(
            Layer::new(1e-9, 4.0),
            3.2,
            Source::Assumed,
            0.42,
            Source::Assumed,
        )
        .unwrap();
        assert_eq!(l.affinity_offset().value(), 3.2 * Q);
        assert_eq!(l.affinity_offset().unit(), "J");
        assert_eq!(l.effective_mass().value(), 0.42 * M0);
        assert_eq!(l.effective_mass().unit(), "kg");
        assert!(l.affinity_offset().is_assumed());
        assert!(l.effective_mass().is_assumed());
        assert_eq!(l.layer(), Layer::new(1e-9, 4.0));
        // Same as building from SI parameters directly.
        let si = ConductionLayer::new(
            Layer::new(1e-9, 4.0),
            Parameter::assumed(3.2 * Q, "J"),
            Parameter::assumed(0.42 * M0, "kg"),
        )
        .unwrap();
        assert_eq!(l, si);
    }

    #[test]
    fn cited_source_is_kept() {
        let l = ConductionLayer::from_ev(
            Layer::new(1e-9, 4.0),
            1.0,
            Source::Formula("m4-conduction.md s2.1"),
            1.0,
            Source::Assumed,
        )
        .unwrap();
        assert!(!l.affinity_offset().is_assumed());
        assert!(l.effective_mass().is_assumed());
    }

    #[test]
    fn negative_offset_is_allowed() {
        assert!(ConductionLayer::from_ev(
            Layer::new(1e-9, 4.0),
            -0.3,
            Source::Assumed,
            1.0,
            Source::Assumed
        )
        .is_ok());
    }

    #[test]
    fn invalid_offset_is_rejected() {
        for e in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(matches!(
                ConductionLayer::from_ev(
                    Layer::new(1e-9, 4.0),
                    e,
                    Source::Assumed,
                    1.0,
                    Source::Assumed
                ),
                Err(ConductionError::InvalidAffinityOffset(_))
            ));
        }
    }

    #[test]
    fn invalid_mass_is_rejected() {
        for m in [0.0, -0.5, f64::NAN, f64::INFINITY] {
            assert!(matches!(
                ConductionLayer::from_ev(
                    Layer::new(1e-9, 4.0),
                    1.0,
                    Source::Assumed,
                    m,
                    Source::Assumed
                ),
                Err(ConductionError::InvalidEffectiveMass(_))
            ));
        }
        let bad = ConductionLayer::new(
            Layer::new(1e-9, 4.0),
            Parameter::assumed(1.0, "J"),
            Parameter::assumed(-1e-31, "kg"),
        );
        assert!(matches!(bad, Err(ConductionError::InvalidEffectiveMass(_))));
    }

    #[test]
    fn wrong_unit_is_rejected() {
        let ev = ConductionLayer::new(
            Layer::new(1e-9, 4.0),
            Parameter::assumed(3.0, "eV"),
            Parameter::assumed(M0, "kg"),
        );
        assert_eq!(
            ev,
            Err(ConductionError::WrongUnit(UnitMismatch {
                name: "affinity_offset",
                expected: "J",
                found: "eV"
            }))
        );
        let ratio = ConductionLayer::new(
            Layer::new(1e-9, 4.0),
            Parameter::assumed(3.0 * Q, "J"),
            Parameter::assumed(0.5, "1"),
        );
        assert!(matches!(
            ratio,
            Err(ConductionError::WrongUnit(UnitMismatch {
                name: "effective_mass",
                expected: "kg",
                ..
            }))
        ));
    }

    #[test]
    fn single_layer_is_a_straight_line_dropping_by_qv() {
        let v = 2.0;
        let layers = [ConductionLayer::from_ev(
            Layer::new(4e-9, 9.0),
            3.0,
            Source::Assumed,
            0.5,
            Source::Assumed,
        )
        .unwrap()];
        let p = profile(&layers, v);
        assert_eq!(p.boundaries(), &[0.0, 4e-9]);
        assert_eq!(p.segments().len(), 1);
        let s = p.segments()[0];
        let offset = 3.0 * Q;
        // Grounded electrode (cathode for V > 0) at z = L: U = offset.
        assert_eq!(s.u_end, offset);
        // Potential part rises by qV towards z = L, i.e. drops by qV from the
        // cathode to the anode.
        assert!(rel_err(s.u_end - s.u_start, Q * v) <= 1e-12);
        // Slope is q E = q V / t.
        assert!(rel_err(s.slope(), Q * v / 4e-9) <= 1e-12);
        // Straight line: the midpoint is the mean of the ends.
        let mid = p.value(2e-9).unwrap();
        assert!(rel_err(mid, 0.5 * (s.u_start + s.u_end)) <= 1e-12);
        assert!(rel_err(p.applied_voltage(), v) <= 1e-12);
    }

    #[test]
    fn two_layer_slopes_and_step() {
        let layers = two_layer();
        let v = 1.5;
        let sol = solve_stack_uncharged(&geometry(&layers), v).unwrap();
        let p = PotentialProfile::new(&layers, &sol).unwrap();
        let segs = p.segments();
        for (s, e) in segs.iter().zip(&sol.field) {
            assert!(rel_err(s.slope(), Q * e) <= 1e-12);
        }
        // Step at the interface equals the offset difference.
        let step = segs[1].u_start - segs[0].u_end;
        assert!(rel_err(step, (1.5 - 3.1) * Q) <= 1e-12);
        // value() at the interface is on the upper layer's side.
        assert_eq!(p.value(5e-9).unwrap(), segs[1].u_start);
        assert_eq!(p.layer_index(5e-9).unwrap(), 1);
        assert_eq!(p.effective_mass(5e-9).unwrap(), 0.2 * M0);
        assert_eq!(p.effective_mass(1e-9).unwrap(), 0.5 * M0);
        // Total potential-energy rise across the stack is qV.
        let pot_rise: f64 = segs.iter().map(|s| s.u_end - s.u_start).sum();
        assert!(rel_err(pot_rise, Q * v) <= 1e-12);
        assert!(rel_err(p.applied_voltage(), v) <= 1e-12);
        assert!(rel_err(p.thickness(), 8e-9) <= 1e-15);
    }

    #[test]
    fn interface_charge_changes_slopes_through_the_solution() {
        let layers = two_layer();
        let sol = solve_stack(&geometry(&layers), 1.0, &[1e-3]).unwrap();
        let p = PotentialProfile::new(&layers, &sol).unwrap();
        for (s, e) in p.segments().iter().zip(&sol.field) {
            assert!(rel_err(s.slope(), Q * e) <= 1e-12);
        }
    }

    #[test]
    fn zero_bias_is_flat_apart_from_offsets() {
        let layers = two_layer();
        let p = profile(&layers, 0.0);
        for (s, l) in p.segments().iter().zip(&layers) {
            assert_eq!(s.u_start, l.affinity_offset().value());
            assert_eq!(s.u_end, l.affinity_offset().value());
        }
        assert_eq!(p.applied_voltage(), 0.0);
    }

    #[test]
    fn negative_bias_reverses_the_tilt() {
        let layers = two_layer();
        let pos = profile(&layers, 1.0);
        let neg = profile(&layers, -1.0);
        for (a, b) in pos.segments().iter().zip(neg.segments()) {
            assert!(rel_err(a.slope(), -b.slope()) <= 1e-12);
            assert!(b.slope() < 0.0);
        }
        assert!(rel_err(neg.applied_voltage(), -1.0) <= 1e-12);
    }

    #[test]
    fn outside_the_stack_is_an_error() {
        let p = profile(&two_layer(), 1.0);
        let l = p.thickness();
        for z in [-1e-12, l * (1.0 + 1e-9), f64::NAN, f64::INFINITY] {
            assert!(matches!(p.value(z), Err(ConductionError::OutsideStack(_))));
        }
        assert_eq!(p.layer_index(0.0).unwrap(), 0);
        assert_eq!(p.layer_index(l).unwrap(), 1);
        assert_eq!(p.value(l).unwrap(), p.segments()[1].u_end);
    }

    #[test]
    fn profile_input_errors() {
        let layers = two_layer();
        let sol = solve_stack_uncharged(&geometry(&layers), 1.0).unwrap();
        assert_eq!(
            PotentialProfile::new(&[], &sol),
            Err(ConductionError::EmptyStack)
        );
        assert_eq!(
            PotentialProfile::new(&layers[..1], &sol),
            Err(ConductionError::LayerCountMismatch {
                layers: 1,
                fields: 2
            })
        );
        // A zero, negative or NaN thickness is its own error.
        let one = solve_stack_uncharged(&[Layer::new(1e-9, 4.0)], 1.0).unwrap();
        for t in [f64::NAN, 0.0, -1e-9] {
            let bad = [ConductionLayer::from_ev(
                Layer::new(t, 4.0),
                1.0,
                Source::Assumed,
                1.0,
                Source::Assumed,
            )
            .unwrap()];
            assert!(matches!(
                PotentialProfile::new(&bad, &one),
                Err(ConductionError::InvalidThickness { layer: 0, .. })
            ));
        }
        // A solution of a stack with other thicknesses, same layer count.
        let other = [Layer::new(2e-9, 4.0), Layer::new(3e-9, 9.0)];
        let foreign = solve_stack_uncharged(&other, 1.0).unwrap();
        assert!(matches!(
            PotentialProfile::new(&layers, &foreign),
            Err(ConductionError::InconsistentSolution { .. })
        ));
        // A truncated voltage drop is an error, not an out-of-bounds index.
        let mut short = sol.clone();
        short.voltage_drop.pop();
        assert!(PotentialProfile::new(&layers, &short).is_err());
        // A non-finite field is the only way left to a non-finite profile.
        let mut inf = one.clone();
        inf.field[0] = f64::INFINITY;
        inf.voltage_drop[0] = f64::INFINITY;
        let single = [ConductionLayer::from_ev(
            Layer::new(1e-9, 4.0),
            1.0,
            Source::Assumed,
            1.0,
            Source::Assumed,
        )
        .unwrap()];
        assert_eq!(
            PotentialProfile::new(&single, &inf),
            Err(ConductionError::NonFiniteProfile)
        );
    }

    #[test]
    fn profile_accepts_zero_bias_and_thin_layers() {
        let layers = [ConductionLayer::from_ev(
            Layer::new(1e-10, 4.0),
            1.0,
            Source::Assumed,
            1.0,
            Source::Assumed,
        )
        .unwrap()];
        for v in [0.0, 1.0] {
            let sol = solve_stack_uncharged(&[Layer::new(1e-10, 4.0)], v).unwrap();
            assert!(PotentialProfile::new(&layers, &sol).is_ok());
        }
    }

    #[test]
    fn segment_integral_is_the_trapezoid_area() {
        let p = profile(&two_layer(), 1.7);
        let gl = GaussLegendre::new(4).unwrap();
        for s in p.segments() {
            let quad = gl.integrate(|z| s.value(z), s.z_start, s.z_end);
            let trap = 0.5 * (s.u_start + s.u_end) * (s.z_end - s.z_start);
            assert!(rel_err(quad, trap) <= 1e-12, "{quad} vs {trap}");
        }
    }

    /// A trivial mechanism for the trait tests: a background plus a fixed
    /// amount per defect. Not physics.
    struct PerDefect {
        background: f64,
        per_defect: f64,
    }

    impl Conduction for PerDefect {
        fn current_density_checked(
            &self,
            _profile: &PotentialProfile,
            defects: &[ColumnDefect],
            _temperature: f64,
        ) -> Result<f64, ConductionError> {
            Ok(self.background + self.per_defect * defects.len() as f64)
        }
    }

    fn assert_sync<T: Sync>() {}

    #[test]
    fn trait_accepts_empty_and_single_defect_lists() {
        assert_sync::<PerDefect>();
        let p = profile(&two_layer(), 1.0);
        let m = PerDefect {
            background: 1.0,
            per_defect: 2.0,
        };
        assert_eq!(m.current_density(&p, &[], 300.0), Ok(1.0));
        assert_eq!(
            m.current_density(&p, &[ColumnDefect::new(2e-9)], 300.0),
            Ok(3.0)
        );
        // A defect exactly on the interface is in the stack.
        assert_eq!(
            m.current_density(&p, &[ColumnDefect::new(5e-9)], 300.0),
            Ok(3.0)
        );
        let dyn_m: &dyn Conduction = &m;
        assert_eq!(dyn_m.current_density(&p, &[], 1.0), Ok(1.0));
    }

    #[test]
    fn trait_rejects_bad_temperature() {
        let p = profile(&two_layer(), 1.0);
        let m = PerDefect {
            background: 1.0,
            per_defect: 0.0,
        };
        for t in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(matches!(
                m.current_density(&p, &[], t),
                Err(ConductionError::InvalidTemperature(_))
            ));
        }
    }

    #[test]
    fn trait_rejects_defect_outside_the_stack_and_non_finite_result() {
        let p = profile(&two_layer(), 1.0);
        let m = PerDefect {
            background: 0.0,
            per_defect: 1.0,
        };
        assert!(matches!(
            m.current_density(
                &p,
                &[ColumnDefect::new(1e-9), ColumnDefect::new(9e-9)],
                300.0
            ),
            Err(ConductionError::InvalidDefect { index: 1, .. })
        ));
        let inf = PerDefect {
            background: f64::INFINITY,
            per_defect: 0.0,
        };
        assert_eq!(
            inf.current_density(&p, &[], 300.0),
            Err(ConductionError::NonFiniteResult)
        );
    }

    #[test]
    fn errors_display() {
        assert_eq!(
            ConductionError::InvalidTemperature(-1.0).to_string(),
            "temperature -1 K is not finite and positive"
        );
    }
}

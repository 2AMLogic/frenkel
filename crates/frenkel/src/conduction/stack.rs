//! The stack I–V before, during and after breakdown (milestone M4).
//!
//! The specification is `docs/design/m4-conduction.md`, sections 1, 3.2, 4
//! and 5. This module puts the M4 channels on one circuit, **once**: the
//! per-column pre-breakdown sum over the M1 defect set, the breakdown spot in
//! parallel with the intact columns, a linear parallel conductance `G_P`, the
//! series resistance `R_s`, and the voltage- and current-driven solves. M5's
//! growth and compliance runs (#24, #32) and M2's constant-current stress
//! (#45) call it and build no divider of their own (decisions #39 and #41).
//!
//! # The circuit
//!
//! ```text
//!   V ──R_s──┬── Σ_{c not in spot} a0² J_c(V_c)    (intact columns, parallel)
//!            ├── G_P V_c                           (parallel leakage)
//!            └── I_spot(V_c)                       (the spot, after breakdown)
//!
//!   I_tot(V_c) = I_cols(V_c) + G_P V_c + I_spot(V_c)
//!   V          = V_c + R_s I_tot(V_c)
//! ```
//!
//! `V_c` is the voltage across the stack (and across the spot, `V_spot`), `V`
//! the terminal voltage. Kirchhoff's laws give the two lines \[textbook\]. The
//! topology (series `G_S = 1/R_s`, parallel `G_P`, spot `G_BD`) is the one of
//! E. Miranda, D. Jiménez and J. Suñé, Appl. Phys. Lett. 98, 253504 (2011),
//! Fig. 1, as transcribed in `docs/design/m5-thermal.md` section 2.1, which
//! marks it \[read\]. This module was written from that note, not from the
//! paper, so it claims no mark of its own for the paper. The closed-form
//! divider for an ohmic spot (the M5 note's Eq. M, its own derivation, not a
//! numbered equation of the paper) is an independent check of the solve in
//! `tests/conduction_stack.rs`; it is not a second implementation.
//!
//! - **Columns** (design note section 4). At `V_c` one [`PotentialProfile`] is
//!   built (`solve_stack_uncharged`, then [`PotentialProfile::new`]) and every
//!   column `c` gets `J_c = Σ_mechanisms current_density(profile, defects of
//!   c, T)`. The channels are **added**, a deliberate approximation of the
//!   note. `I_cols = sign(V_c) a0² Σ_c J_c`.
//! - **Spot** (design note sections 3.2 and 4). The columns crossed by the
//!   breakdown path (distinct `(ix, iy)`) are removed from the sum together
//!   with their defects, and `I_spot(V_c)` is added once, however many columns
//!   the path crosses. The branch is #16's selector,
//!   [`BranchThreshold::select`] on the spot's small-signal conductance
//!   `g_spot`: [`SpotBranch::Qpc`] uses [`QuantumPointContact::current`] and
//!   [`SpotBranch::Ohmic`] uses [`ohmic_current`] with `R_spot = 1/g_spot`,
//!   or evaluates `g_spot V_c` directly if the resistance overflows.
//!   On the QPC branch `g_spot` only selects the branch: it is **not** forced
//!   equal to the contact's own [`QuantumPointContact::zero_bias_conductance`]
//!   (keeping them consistent is the caller's). How a spot size or a path maps
//!   to the QPC's `N`, `phi_rel` and `alpha` is not defined by the design note
//!   (section 5) and is not done here. The opt-in [`SpotLaw::Coupled`]
//!   ([`SpotModel::coupled`], #857) changes only that: below the cut-off the
//!   current is [`QuantumPointContact::coupled_current`] at `g_spot`, the
//!   same barrier with its mode count set so that the zero-bias conductance
//!   is the grown `g_spot` (`docs/design/m5-coupled-spot.md`).
//! - **Step at breakdown.** Adding the spot changes the current by
//!   `I_spot(V) − (current of the removed columns)`, not by exactly `I_spot`:
//!   the removed columns carried their background and their TAT current.
//!
//! # Which mechanisms
//!
//! The caller passes the pre-breakdown mechanisms as `Box<dyn Conduction>`.
//! The intended set is [`super::DirectTunnelling`], [`super::PooleFrenkel`]
//! and [`super::TrapAssistedTunnelling`]. **Do not add
//! [`super::FowlerNordheim`]**: the direct-tunnelling integral contains the
//! Fowler–Nordheim regime, and the closed form is a check only (design note
//! section 4, "FN/DT are one mechanism"); it also refuses biases below the
//! triangular-barrier field. [`super::PooleFrenkel`] is a single-layer formula
//! and refuses a multilayer stack. An empty mechanism list is valid (the
//! columns then carry no current). The TAT channel holds its own cell size;
//! it must be the lattice's `a0`, which the stack cannot check through a
//! trait object.
//!
//! # The M1 bridge
//!
//! [`cell_column_defect`] maps an M1 cell to a column and a [`ColumnDefect`]:
//! cell `(ix, iy, k) = lattice.coords(c)` is the defect
//! `ColumnDefect { z: (k + 1/2) a0 }` in column `(ix, iy)`. Layer `k = 0` is
//! the cell at the profile's `z = 0` electrode, the electrode at the applied
//! potential; [`Lattice`] calls that layer the one touching the "top"
//! electrode. This is the **provisional convention** of design note section
//! 5, item 1, settled for now by #88 (PR #93) and stated in the conduction
//! module docs; only this function changes if M1 fixes another orientation.
//! The defect set is a slice of cells in insertion order, e.g.
//! [`crate::percolation::Detector::defects`] or a prefix of the
//! [`crate::percolation::DefectOrder`] draw, which answers design note open
//! question 4 (the defect set at an arbitrary time is a prefix).
//!
//! # Sign convention (design note section 9, open question 6)
//!
//! The terminal current is positive for `V > 0` and negative for `V < 0`.
//! Mechanisms return a non-negative magnitude (the [`Conduction`] trait docs);
//! the stack multiplies the column sum by `sign(V_c)`. `I_QPC` and `G_P V_c`
//! are odd by construction. The profile is built for the signed `V_c`, so an
//! asymmetric stack gets its own, different current at `−V`: the cathode
//! switches, and each mechanism orients itself (#14, #15, #88).
//!
//! # Drive modes and the solve
//!
//! - [`Drive::Voltage`]: with `R_s = 0`, `V_c = V` and nothing is solved.
//!   Otherwise `V_c` is the root of `g(V_c) = V_c + R_s I_tot(V_c) − V` in the
//!   bracket `[0, V]`: `g(0) = −V` and `g(V) = R_s I_tot(V)` has the sign of
//!   `V`, so the bracket is always valid.
//! - [`Drive::Current`]: `V_c` is the root of `I_tot(V_c) − I_target` between
//!   `0` and `±v_max` (the sign of `I_target`). The series drop at the
//!   imposed current must fit in the terminal voltage `V = V_c + R_s I_target`.
//!   `|I_tot(±v_max)| < |I_target|` is [`StackError::TargetUnreachable`],
//!   never a wrong value. `v_max` has no default.
//!
//! Both use [`crate::numerics::bisect`], the one root finder of the crate
//! (design note section 8), through its relative stop
//! [`crate::numerics::bisect_rel`]: the bracket is halved until its half-width
//! is at most [`SOLVE_RELATIVE_TOLERANCE`] times the current `|V_c|`, with an
//! absolute floor of [`SOLVE_ABSOLUTE_FLOOR`], and at most
//! [`SOLVE_MAX_ITER`] halvings. A root far below the bracket width (a
//! conducting spot driven at a small current) is thus located to its own
//! relative accuracy. If the midpoint overflows or misses the drive tolerance,
//! the solver tries the endpoints of the final bracket and refines within it
//! for a representable point. A relative residual above [`RESIDUAL_TOLERANCE`]
//! is [`StackError::NoRoot`]. The root is unique when `I_tot` is continuous
//! and non-decreasing in `V_c` (see the next section).
//!
//! # Continuity and monotonicity of the channels
//!
//! Measured on a grid in `tests/conduction_stack.rs`, not assumed:
//!
//! - The QPC is strictly increasing and exactly odd (#16), the ohmic branch
//!   and `G_P V_c` are linear. The coupled contact ([`SpotLaw::Coupled`])
//!   is too, at every grown conductance: its differential conductance is at
//!   least `g_spot e^{-u}` (`super::qpc`, "The coupled contact"). Direct
//!   tunnelling and Poole–Frenkel increase with `|V_c|` and vanish at
//!   `V_c = 0`. A stack of these alone gives a unique root in both drive
//!   modes.
//! - **The trap-assisted tunnelling channel is continuous but not
//!   guaranteed monotone.** Since #131 it carries the electrode occupation
//!   factor `f_c − f_a` ([`super::silc`], "Equation"), so it is exactly zero
//!   at `V_c = 0`, linear through it, and `I_tot` no longer jumps there (the
//!   #15 form tended to `q ν / 2` per trap and made `I_tot` jump). The
//!   channel alone can still **fall** with `|V_c|` over a bias range: once a
//!   trap's level drops below the cathode Fermi level its factor saturates
//!   and the cathode-to-trap barrier keeps growing as the trap rides the
//!   band ([`super::silc`], "Limitations", with the measured example).
//!   Measured in `tests/conduction_stack.rs` on a 3 nm, 3 eV layer: with
//!   1 eV traps (about 2 eV above the cathode Fermi level) TAT is orders of
//!   magnitude below direct tunnelling and Poole–Frenkel and `I_tot` is
//!   strictly increasing on the grid, defects included; with 2.5 eV traps
//!   TAT dominates and `I_tot` **falls** with `|V_c|` over roughly 1.3 to
//!   2.3 V. So the occupation factor removed the jump, not the
//!   non-monotonicity. A voltage-driven solve is unaffected while
//!   `1 + R_s dI_tot/dV_c > 0`. A current-driven target in a falling range
//!   has several roots and bisection returns one of them (which one is not
//!   specified); since `I_tot` is continuous it does not end on a jump. The
//!   residual check stays as the guard that reports [`StackError::NoRoot`]
//!   if a solve ever ends away from a root.
//!
//! `V = 0` and `I_target = 0` give exactly `0.0` currents (no mechanism is
//! evaluated). A non-finite `V`, `I_target` or `v_max` is an error.
//!
//! # Determinism
//!
//! The defective columns are evaluated in parallel (rayon) into a `Vec` in
//! column-index order and then summed sequentially, as
//! [`crate::percolation::run`] does, so the result is bit-identical on any
//! thread count. Everything else is sequential and pure.
//!
//! # Sources
//!
//! Kirchhoff's laws and the Landauer formula: \[textbook\]. Circuit topology:
//! Miranda, Jiménez and Suñé (2011), through the M5 note, as above. The QPC
//! law: as marked in [`super::qpc`]; pre-breakdown laws: as marked in their
//! modules. This module introduces no physical equation of its own and no
//! constant.
//!
//! ```
//! use frenkel::conduction::stack::{Drive, SeriesCircuit, StackIv, StackState};
//! use frenkel::conduction::{Conduction, ConductionLayer, DirectTunnelling};
//! use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE};
//! use frenkel::fields::Layer;
//! use frenkel::lattice::Lattice;
//! use frenkel::parameter::{Parameter, Source};
//!
//! // Illustrative (assumed) values, not material data: a 2 x 2 x 3 lattice
//! // of 1 nm cells, one 3 nm layer with a 3 eV barrier and 0.5 m0.
//! let p = Parameter::assumed;
//! let lattice = Lattice::from_parameters(p(1e-9, "m"), p(4e-18, "m^2"), p(3e-9, "m")).unwrap();
//! let layer = ConductionLayer::from_ev(Layer::new(3e-9, 3.9), 3.0, Source::Assumed, 0.5, Source::Assumed)
//!     .unwrap();
//! let q = ELEMENTARY_CHARGE.value();
//! let dt = DirectTunnelling::new(p(5.0 * q, "J"), p(ELECTRON_MASS.value(), "kg")).unwrap();
//! let mechanisms: Vec<Box<dyn Conduction>> = vec![Box::new(dt)];
//! let circuit = SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).unwrap();
//! let stack = StackIv::new(vec![layer], lattice, mechanisms, 300.0, circuit).unwrap();
//!
//! let fresh = StackState { defects: &[], spot: None };
//! let up = stack.solve(&fresh, Drive::Voltage(1.0)).unwrap();
//! let down = stack.solve(&fresh, Drive::Voltage(-1.0)).unwrap();
//! assert!(up.i_total > 0.0 && down.i_total < 0.0);
//! assert_eq!(up.i_spot, 0.0);
//! assert_eq!(stack.solve(&fresh, Drive::Voltage(0.0)).unwrap().i_total, 0.0);
//! ```

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

#[cfg(feature = "parallel")]
use rayon::prelude::*;

use crate::conduction::injection::Cathode;
use crate::conduction::qpc::{
    ohmic_current, BranchThreshold, QpcError, QuantumPointContact, SpotBranch,
};
use crate::conduction::semiconductor::{SemiconductorElectrode, SemiconductorError, SurfaceState};
use crate::conduction::{
    check_temperature, ColumnDefect, Conduction, ConductionError, ConductionLayer,
    DirectTunnelling, ElectrodeOffsets, ImageForce, InterfaceSteps, PotentialProfile,
    SupplyContacts,
};
use crate::constants::{ELEMENTARY_CHARGE, VACUUM_PERMITTIVITY};
use crate::fields::{
    solve_stack_uncharged_with_geometry, validate_r_inner, FieldError, Geometry, GeometrySolution,
    Layer,
};
use crate::lattice::{Lattice, INTEGER_TOLERANCE};
use crate::numerics::roots::bisect_rel_with_residual;
use crate::numerics::{saturate_inf, RootError};
use crate::parameter::{unit, Parameter, UnitMismatch};

mod injection;

pub use injection::{EnergyLoss, GroupInjection, Injection};

/// Relative tolerance of the bracketed solves on `V_c`: bisection stops when
/// the half-width of the bracket is at most this fraction of `|V_c|` (or at
/// [`SOLVE_ABSOLUTE_FLOOR`], whichever is larger). A root far below the
/// bracket width (a conducting spot driven at a small current) thus keeps its
/// relative accuracy. Numerical, not physical.
pub const SOLVE_RELATIVE_TOLERANCE: f64 = 1e-15;

/// Absolute floor of the bracketed solves on `V_c`, in volts: far below any
/// physical bias, it only ends the search when the root is exactly (or
/// indistinguishably from) zero. Numerical, not physical.
pub const SOLVE_ABSOLUTE_FLOOR: f64 = 1e-30;

/// Iteration cap of the bracketed solves. Bisection reaches
/// [`SOLVE_RELATIVE_TOLERANCE`] in about 50 halvings for a root of the order
/// of the bracket, and in about 100 down to [`SOLVE_ABSOLUTE_FLOOR`], so the
/// cap is never reached for a bracket of a few volts. Numerical, not physical.
pub const SOLVE_MAX_ITER: usize = 200;

/// Largest relative residual a bracketed solve accepts: `|I_tot − I_target|`
/// against `|I_target|` ([`Drive::Current`]), or `|V_c + R_s I_tot − V|`
/// against `|V|` ([`Drive::Voltage`]). On a continuous `I_tot` the residual
/// at the returned `V_c` is many orders smaller. A larger one means bisection
/// converged onto a **jump** of `I_tot` that straddles the target, and the
/// solve returns [`StackError::NoRoot`] instead of a wrong value (module
/// docs, "Continuity and monotonicity of the channels"). Numerical, not
/// physical.
pub const RESIDUAL_TOLERANCE: f64 = 1e-6;

/// Why a stack could not be built or an operating point not found.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum StackError {
    /// No conduction layers were given.
    EmptyStack,
    /// The conduction layers' total thickness differs from the lattice
    /// thickness by more than [`INTEGER_TOLERANCE`] (relative), in m.
    ThicknessMismatch {
        /// Sum of the layer thicknesses.
        layers: f64,
        /// [`Lattice::thickness`].
        lattice: f64,
    },
    /// The layer groups of [`StackIv::injection_by_group`] do not add up to
    /// the conduction layers (or a group is empty).
    GroupMismatch {
        /// Sum of the group sizes.
        groups: usize,
        /// Number of conduction layers.
        layers: usize,
    },
    /// A circuit [`Parameter`] carries the wrong unit label.
    WrongUnit(UnitMismatch),
    /// The series resistance is negative (a [`Parameter`] is always finite),
    /// in ohm.
    InvalidSeriesResistance(f64),
    /// The parallel conductance is negative, in S.
    InvalidParallelConductance(f64),
    /// The terminal (or stack) voltage is not finite, in V.
    InvalidVoltage(f64),
    /// A loss length is not strictly positive, in m, or the relaxed energy is
    /// negative, in J ([`EnergyLoss`]).
    InvalidEnergyLoss(f64),
    /// [`EnergyLoss`] has a different number of loss lengths than the stack
    /// has layers.
    EnergyLossLayerCount {
        /// Number of loss lengths given.
        given: usize,
        /// Number of layers of the stack.
        layers: usize,
    },
    /// The target current is not finite, in A.
    InvalidCurrent(f64),
    /// The voltage bound of a current-driven solve is not finite and
    /// strictly positive, in V.
    InvalidVoltageBound(f64),
    /// A defect or path cell is not a cell of the lattice.
    CellOutsideLattice {
        /// The cell index.
        cell: u32,
        /// The lattice's cell count.
        cell_count: u32,
    },
    /// The same cell appears twice in the defect list.
    DuplicateDefect(u32),
    /// The spot's breakdown path has no cells.
    EmptySpotPath,
    /// A spot was given but no [`SpotModel`] is set
    /// ([`StackIv::with_spot_model`]).
    NoSpotModel,
    /// `|I_tot(±v_max)|` is below `|I_target|`: the target is not reached
    /// within the voltage bound.
    TargetUnreachable {
        /// The requested current, in A.
        i_target: f64,
        /// The current at the bound, in A.
        i_at_bound: f64,
    },
    /// The bracketed solve converged onto a jump of `I_tot(V_c)`: the residual
    /// at the returned point exceeds [`RESIDUAL_TOLERANCE`], so there is no
    /// root where bisection ended (module docs, "Continuity and monotonicity
    /// of the channels").
    NoRoot {
        /// Where the solve ended, in V.
        v_c: f64,
        /// The relative residual there.
        residual: f64,
    },
    /// A total current came out non-finite.
    NonFiniteCurrent,
    /// A conduction mechanism or the profile refused, unchanged.
    Conduction(ConductionError),
    /// The spot model refused, unchanged.
    Qpc(QpcError),
    /// The semiconductor electrode refused, unchanged.
    Semiconductor(SemiconductorError),
    /// The stack field solve refused, unchanged.
    Field(FieldError),
    /// A planar-only option of the stack was selected together with a
    /// coaxial cylindrical geometry ([`StackIv::with_geometry`]); `option`
    /// names it. Reported when the stack is evaluated.
    PlanarOnlyOption {
        /// The option that was selected.
        option: &'static str,
    },
    /// The root finder failed for a reason other than a stored model error.
    Root(RootError),
}

impl fmt::Display for StackError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::EmptyStack => write!(f, "the stack has no layers"),
            Self::ThicknessMismatch { layers, lattice } => write!(
                f,
                "layer thicknesses sum to {layers} m but the lattice is {lattice} m thick"
            ),
            Self::GroupMismatch { groups, layers } => write!(
                f,
                "layer groups add up to {groups} conduction layers, the stack has {layers}"
            ),
            Self::WrongUnit(e) => fmt::Display::fmt(&e, f),
            Self::InvalidSeriesResistance(r) => {
                write!(f, "series resistance {r} ohm is negative")
            }
            Self::InvalidParallelConductance(g) => {
                write!(f, "parallel conductance {g} S is negative")
            }
            Self::InvalidVoltage(v) => write!(f, "voltage {v} V is not finite"),
            Self::InvalidEnergyLoss(x) => write!(
                f,
                "energy-loss parameter {x} is not valid (loss length > 0 m, relaxed energy >= 0 J)"
            ),
            Self::EnergyLossLayerCount { given, layers } => write!(
                f,
                "{given} loss lengths given for a stack of {layers} layers"
            ),
            Self::InvalidCurrent(i) => write!(f, "target current {i} A is not finite"),
            Self::InvalidVoltageBound(v) => {
                write!(f, "voltage bound {v} V is not finite and positive")
            }
            Self::CellOutsideLattice { cell, cell_count } => write!(
                f,
                "cell {cell} is outside the lattice of {cell_count} cells"
            ),
            Self::DuplicateDefect(c) => write!(f, "cell {c} is listed twice as a defect"),
            Self::EmptySpotPath => write!(f, "the spot's breakdown path is empty"),
            Self::NoSpotModel => write!(f, "a spot was given but no spot model is set"),
            Self::TargetUnreachable {
                i_target,
                i_at_bound,
            } => write!(
                f,
                "target current {i_target} A not reached: {i_at_bound} A at the voltage bound"
            ),
            Self::NoRoot { v_c, residual } => write!(
                f,
                "the solve ended on a jump of the stack current at V_c = {v_c} V \
                 (relative residual {residual})"
            ),
            Self::NonFiniteCurrent => write!(f, "the stack current is not finite"),
            Self::Conduction(e) => write!(f, "conduction: {e}"),
            Self::Qpc(e) => write!(f, "spot: {e}"),
            Self::Field(e) => write!(f, "field solve: {e}"),
            Self::PlanarOnlyOption { option } => write!(
                f,
                "{option} is defined for planar stacks only, not for a coaxial cylindrical one"
            ),
            Self::Semiconductor(e) => write!(f, "semiconductor electrode: {e}"),
            Self::Root(e) => write!(f, "root finder: {e}"),
        }
    }
}

impl std::error::Error for StackError {}

impl From<UnitMismatch> for StackError {
    fn from(e: UnitMismatch) -> Self {
        Self::WrongUnit(e)
    }
}

impl From<SemiconductorError> for StackError {
    fn from(e: SemiconductorError) -> Self {
        Self::Semiconductor(e)
    }
}

impl From<ConductionError> for StackError {
    fn from(e: ConductionError) -> Self {
        Self::Conduction(e)
    }
}

impl From<QpcError> for StackError {
    fn from(e: QpcError) -> Self {
        Self::Qpc(e)
    }
}

impl From<FieldError> for StackError {
    fn from(e: FieldError) -> Self {
        Self::Field(e)
    }
}

/// The series element and the parallel leakage of the circuit (module docs).
///
/// - `r_series`: `R_s = 1/G_S`, unit `"ohm"`, `≥ 0`. `0` is an ideal source:
///   `V_c = V` and no root is found.
/// - `g_parallel`: `G_P`, unit `"S"`, `≥ 0`, a linear conductance across the
///   stack, `I_P = G_P V_c`.
///
/// Neither has a default; both are caller inputs, `assumed` unless the caller
/// sources them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SeriesCircuit {
    r_series: Parameter,
    g_parallel: Parameter,
}

impl SeriesCircuit {
    /// Builds the circuit.
    ///
    /// # Errors
    ///
    /// [`StackError::WrongUnit`] for a unit other than `"ohm"` / `"S"`,
    /// [`StackError::InvalidSeriesResistance`] or
    /// [`StackError::InvalidParallelConductance`] for a negative value. A
    /// [`Parameter`] is always finite ([`Parameter::try_new`] refuses
    /// anything else), so a non-finite value cannot reach this point.
    pub fn new(r_series: Parameter, g_parallel: Parameter) -> Result<Self, StackError> {
        r_series.expect_unit("r_series", unit::RESISTANCE)?;
        g_parallel.expect_unit("g_parallel", unit::CONDUCTANCE)?;
        // `!(x >= 0)` also catches a NaN, should one ever get through.
        if !(r_series.value() >= 0.0 && r_series.value().is_finite()) {
            return Err(StackError::InvalidSeriesResistance(r_series.value()));
        }
        if !(g_parallel.value() >= 0.0 && g_parallel.value().is_finite()) {
            return Err(StackError::InvalidParallelConductance(g_parallel.value()));
        }
        Ok(Self {
            r_series,
            g_parallel,
        })
    }

    /// `R_s`, in ohm.
    #[must_use]
    pub const fn r_series(&self) -> Parameter {
        self.r_series
    }

    /// `G_P`, in S.
    #[must_use]
    pub const fn g_parallel(&self) -> Parameter {
        self.g_parallel
    }
}

/// Which formula the spot's [`SpotBranch::Qpc`] branch uses.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SpotLaw {
    /// The fixed contact: [`QuantumPointContact::current`] of the stored
    /// contact, whatever the spot's conductance, which only selects the
    /// branch. The default; what every M4 and M5 run used before #857.
    Fixed,
    /// The coupled contact of `docs/design/m5-coupled-spot.md` (#857):
    /// [`QuantumPointContact::coupled_current`], the same barrier with its
    /// mode count set so that the zero-bias conductance is the spot's
    /// conductance `G_spot`. An explicit opt-in ([`SpotModel::coupled`]).
    /// The ohmic branch and the branch selection are unchanged.
    Coupled,
}

/// The spot's conduction laws: #16's contact and branch cut-off, and which
/// contact formula applies below the cut-off ([`SpotLaw`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpotModel {
    qpc: QuantumPointContact,
    threshold: BranchThreshold,
    law: SpotLaw,
}

impl SpotModel {
    /// The QPC used on the [`SpotBranch::Qpc`] branch and the cut-off
    /// `g_c` of [`BranchThreshold::select`], with the fixed contact
    /// ([`SpotLaw::Fixed`]): the legacy law, bit-identical to every run
    /// before #857.
    #[must_use]
    pub const fn new(qpc: QuantumPointContact, threshold: BranchThreshold) -> Self {
        Self {
            qpc,
            threshold,
            law: SpotLaw::Fixed,
        }
    }

    /// The same contact and cut-off with the coupled contact
    /// ([`SpotLaw::Coupled`], #857): below the cut-off the spot's current is
    /// [`QuantumPointContact::coupled_current`] at the spot's conductance,
    /// so its zero-bias conductance is the grown `G_spot`; at and above the
    /// cut-off the spot is ohmic, as before. The contact's own mode count is
    /// not used. Design note: `docs/design/m5-coupled-spot.md`.
    #[must_use]
    pub const fn coupled(qpc: QuantumPointContact, threshold: BranchThreshold) -> Self {
        Self {
            qpc,
            threshold,
            law: SpotLaw::Coupled,
        }
    }

    /// Which contact formula the QPC branch uses.
    #[must_use]
    pub const fn law(&self) -> SpotLaw {
        self.law
    }

    /// The contact.
    #[must_use]
    pub const fn qpc(&self) -> QuantumPointContact {
        self.qpc
    }

    /// The cut-off.
    #[must_use]
    pub const fn threshold(&self) -> BranchThreshold {
        self.threshold
    }

    /// The spot current at `V_c` for a spot of conductance `g_spot` on
    /// `branch`, in A.
    fn current(&self, branch: SpotBranch, g_spot: f64, v_c: f64) -> Result<f64, QpcError> {
        match (branch, self.law) {
            (SpotBranch::Qpc, SpotLaw::Fixed) => self.qpc.current(v_c),
            (SpotBranch::Qpc, SpotLaw::Coupled) => self.qpc.coupled_current(g_spot, v_c),
            (SpotBranch::Ohmic, _) => {
                let resistance = 1.0 / g_spot;
                if resistance.is_finite() {
                    ohmic_current(resistance, v_c)
                } else {
                    // A subnormal conductance can have an overflowing
                    // reciprocal. Its product with finite v_c always fits.
                    Ok(g_spot * v_c)
                }
            }
        }
    }
}

/// The breakdown spot of the present state.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Spot<'a> {
    /// The breakdown path, M1 cells (e.g. [`crate::percolation::SampleResult::path`]).
    /// Every column it crosses is replaced by the spot.
    pub path: &'a [u32],
    /// The spot's small-signal conductance, in S (supplied by M5). Selects the
    /// branch, and is the conductance of the ohmic branch. With the coupled
    /// law ([`SpotModel::coupled`]) it is also the zero-bias conductance of
    /// the QPC branch.
    pub g_spot: f64,
}

/// One instantaneous state of the stack: the defect set and, after
/// breakdown, the spot.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StackState<'a> {
    /// M1 defect cells, in insertion order, distinct.
    pub defects: &'a [u32],
    /// The spot, `None` before breakdown.
    pub spot: Option<Spot<'a>>,
}

/// How the circuit is driven.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Drive {
    /// A terminal voltage `V`, in V.
    Voltage(f64),
    /// A terminal current `i_target` (A), searched for with `|V_c| ≤ v_max`
    /// (V, finite and positive; the sign follows `i_target`).
    Current {
        /// The target current, in A.
        i_target: f64,
        /// Bound on `|V_c|`, in V. No default.
        v_max: f64,
    },
}

/// One operating point of the circuit. Currents in A, voltages in V.
///
/// `v_c` and `i_spot` are what M5's growth law reads: `V_spot = V − I R_s =
/// v_c` and `I_BD = i_spot`, so M5 never recomputes the divider.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IvPoint {
    /// Terminal voltage `V`. For [`Drive::Voltage`] the driven value; else
    /// `v_c + R_s i_total`, using the imposed current if the root residual
    /// would overflow the series drop.
    pub v_terminal: f64,
    /// Voltage across the stack and the spot, `V_c`.
    pub v_c: f64,
    /// `i_columns + i_parallel + i_spot`.
    pub i_total: f64,
    /// Current of the intact columns.
    pub i_columns: f64,
    /// `G_P V_c`.
    pub i_parallel: f64,
    /// Current of the spot, `0.0` before breakdown.
    pub i_spot: f64,
    /// The spot's branch, `None` before breakdown.
    pub branch: Option<SpotBranch>,
}

/// The M1 bridge: the column `(ix, iy)` and the [`ColumnDefect`] of cell
/// `cell`, `z = (k + 1/2) a0` with `k` the cell's layer.
///
/// Layer `k = 0` is the cell at the profile's `z = 0` electrode (the
/// electrode at the applied potential, the lattice's "top"). That is the
/// provisional convention of design note section 5, item 1, settled for now
/// by #88 (PR #93); see the module docs.
///
/// # Errors
///
/// [`StackError::CellOutsideLattice`] for a cell that is not in the lattice
/// (checked before [`Lattice::coords`], which would panic).
pub fn cell_column_defect(
    lattice: &Lattice,
    cell: u32,
) -> Result<((u32, u32), ColumnDefect), StackError> {
    let cell_count = lattice.cell_count();
    if cell >= cell_count {
        return Err(StackError::CellOutsideLattice { cell, cell_count });
    }
    let (ix, iy, k) = lattice.coords(cell);
    let z = (f64::from(k) + 0.5) * lattice.a0().value();
    Ok(((ix, iy), ColumnDefect::new(z)))
}

/// A [`StackState`] checked against the lattice and arranged by column.
struct Prepared {
    /// Defect lists of the intact defective columns, in column-index order.
    defective: Vec<Vec<ColumnDefect>>,
    /// Number of intact columns without defects.
    clean: u64,
    /// The spot's branch and conductance.
    spot: Option<(SpotBranch, f64)>,
}

/// The stack I–V: layers, lattice, mechanisms, temperature and circuit. See
/// the module documentation.
pub struct StackIv {
    layers: Vec<ConductionLayer>,
    geometry: Vec<Layer>,
    /// The coordinate geometry of the stack ([`StackIv::with_geometry`]):
    /// planar by default, or coaxial cylindrical shells.
    symmetry: Geometry,
    lattice: Lattice,
    mechanisms: Vec<Box<dyn Conduction>>,
    temperature: f64,
    circuit: SeriesCircuit,
    spot_model: Option<SpotModel>,
    electrodes: Option<ElectrodeOffsets>,
    image_force: Option<(ImageForce, usize)>,
    holes: Option<DirectTunnelling>,
    semiconductor: Option<SemiconductorGate>,
    interface_steps: Option<InterfaceSteps>,
    energy_loss: Option<EnergyLoss>,
}

/// Which end of the stack the semiconductor electrode is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SemiconductorSide {
    /// The semiconductor is at `z = 0`, the gate at `z = L`.
    AtOrigin,
    /// The semiconductor is at `z = L`, the gate at `z = 0`.
    AtFarEnd,
}

/// A semiconductor electrode in the stack, with the gate it faces.
#[derive(Debug, Clone, Copy, PartialEq)]
struct SemiconductorGate {
    electrode: SemiconductorElectrode,
    side: SemiconductorSide,
    gate_work_function: f64,
}

impl fmt::Debug for StackIv {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("StackIv")
            .field("layers", &self.layers)
            .field("lattice", &self.lattice)
            .field("mechanisms", &self.mechanisms.len())
            .field("temperature", &self.temperature)
            .field("circuit", &self.circuit)
            .field("spot_model", &self.spot_model)
            .field("electrodes", &self.electrodes)
            .field("image_force", &self.image_force)
            .field("holes", &self.holes.is_some())
            .field("interface_steps", &self.interface_steps)
            .field("energy_loss", &self.energy_loss)
            .finish()
    }
}

impl StackIv {
    /// Builds the stack with no spot model; add one with
    /// [`Self::with_spot_model`] before evaluating a state with a spot.
    ///
    /// - `layers`: the conduction layers, from the `z = 0` electrode; their
    ///   total thickness must equal [`Lattice::thickness`] to
    ///   [`INTEGER_TOLERANCE`] (relative).
    /// - `mechanisms`: the pre-breakdown channels; may be empty. Use direct
    ///   tunnelling, Poole–Frenkel and trap-assisted tunnelling, **not**
    ///   Fowler–Nordheim (module docs, "Which mechanisms").
    /// - `temperature`: in K, finite and positive.
    ///
    /// # Errors
    ///
    /// [`StackError::EmptyStack`], [`StackError::ThicknessMismatch`], and
    /// [`StackError::Conduction`] wrapping
    /// [`ConductionError::InvalidTemperature`].
    pub fn new(
        layers: Vec<ConductionLayer>,
        lattice: Lattice,
        mechanisms: Vec<Box<dyn Conduction>>,
        temperature: f64,
        circuit: SeriesCircuit,
    ) -> Result<Self, StackError> {
        if layers.is_empty() {
            return Err(StackError::EmptyStack);
        }
        check_temperature(temperature)?;
        let total: f64 = layers.iter().map(|l| l.layer().thickness).sum();
        let expected = lattice.thickness().value();
        if !(total.is_finite() && (total - expected).abs() <= INTEGER_TOLERANCE * expected) {
            return Err(StackError::ThicknessMismatch {
                layers: total,
                lattice: expected,
            });
        }
        let geometry = layers.iter().map(ConductionLayer::layer).collect();
        Ok(Self {
            layers,
            geometry,
            symmetry: Geometry::Planar,
            lattice,
            mechanisms,
            temperature,
            circuit,
            spot_model: None,
            electrodes: None,
            image_force: None,
            holes: None,
            semiconductor: None,
            interface_steps: None,
            energy_loss: None,
        })
    }

    /// The same stack with a hole channel: direct tunnelling of holes through
    /// the valence-band profile, reported by [`Self::hole_current_density`]
    /// and [`Self::injection`]. `tunnelling` carries the electrode Fermi
    /// energy and transverse mass of the hole supply. Every layer must have
    /// valence-band inputs ([`ConductionLayer::with_valence_band`]) and the
    /// stack no [`ElectrodeOffsets`] when a hole quantity is asked for.
    ///
    /// The hole channel is **not** added to `i_total` or `i_columns` of
    /// [`IvPoint`]: those, and every electron result, are unchanged by it.
    #[must_use]
    pub fn with_holes(self, tunnelling: DirectTunnelling) -> Self {
        Self {
            holes: Some(tunnelling),
            ..self
        }
    }

    /// The same stack in a coaxial cylindrical geometry
    /// ([`Geometry::CoaxialCylindrical`], issue #753): the layers become
    /// concentric shells, inner to outer, around the inner electrode at the
    /// stack voltage `v_c`, and the profile of every column is the shared
    /// radial solution of [`crate::fields`] (issue #752). Without this call
    /// the stack is planar and every result is unchanged.
    /// The inner radius is validated when the stack is evaluated, including
    /// at zero bias.
    ///
    /// The direct-tunnelling and trap-assisted channels then integrate the
    /// radial WKB action along the radial distance, and Fowler–Nordheim, as a
    /// mechanism, takes its radial path (see [`super::fowler_nordheim`]).
    /// **Reference surface of the current density:** a mechanism's `J` is
    /// referred to the injecting shell boundary, the cathode (`v_c < 0`: the
    /// inner electrode, `r_inner`; `v_c > 0`: the outer one, `r_outer`). The
    /// columns are summed with the lateral area `a0²` of the lattice as in a
    /// planar stack, so [`IvPoint::i_columns`] is the current through a
    /// patch of the cathode surface of the lattice's area; the current per
    /// unit axial length of the whole circumference is `2π r_cathode J`,
    /// with `J` the column density and `r_cathode` the
    /// [`PotentialProfile::cathode_radius`] of the stack's profile.
    ///
    /// The two electrodes are not each other's mirror image, so a symmetric
    /// layer stack gives different currents at `v_c` and `−v_c`, by
    /// `O(L / r_inner)`; the mirror shortcut of [`Self::injection_by_group`]
    /// is not taken.
    ///
    /// **Planar-only options are refused when the stack is evaluated**, with
    /// [`StackError::PlanarOnlyOption`]: image-force lowering
    /// ([`Self::with_image_force`]), whose image potential is the planar
    /// two-electrode form, and a semiconductor electrode
    /// ([`Self::with_semiconductor`]), whose electrostatics is planar. The
    /// Poole–Frenkel mechanism refuses a coaxial profile through
    /// [`StackError::Conduction`].
    #[must_use]
    pub fn with_geometry(self, geometry: Geometry) -> Self {
        Self {
            symmetry: geometry,
            ..self
        }
    }

    /// The coordinate geometry of the stack: [`Geometry::Planar`] unless
    /// [`Self::with_geometry`] was called.
    #[must_use]
    pub fn geometry(&self) -> Geometry {
        self.symmetry
    }

    /// The same stack with the spot's conduction laws set.
    #[must_use]
    pub fn with_spot_model(self, spot_model: SpotModel) -> Self {
        Self {
            spot_model: Some(spot_model),
            ..self
        }
    }

    /// The same stack with electrodes of different barrier shifts
    /// ([`ElectrodeOffsets`]); without this call both electrodes are the
    /// reference metal and results are unchanged.
    #[must_use]
    pub fn with_electrodes(self, electrodes: ElectrodeOffsets) -> Self {
        Self {
            electrodes: Some(electrodes),
            ..self
        }
    }

    /// The same stack with the image-force lowering of the barrier
    /// ([`ImageForce`]) applied to the profile the conduction mechanisms see,
    /// as `pieces` piecewise-linear intervals
    /// ([`PotentialProfile::with_image_force`]). The fields and the delivered
    /// energies of [`Self::injection`] are read from the profile without the
    /// lowering. Without this call results are unchanged.
    ///
    /// Planar only: with a coaxial geometry ([`Self::with_geometry`]) every
    /// evaluation returns [`StackError::PlanarOnlyOption`] (issue #753).
    #[must_use]
    pub fn with_image_force(self, model: ImageForce, pieces: usize) -> Self {
        Self {
            image_force: Some((model, pieces)),
            ..self
        }
    }

    /// The same stack with one electrode a doped semiconductor (issue #472;
    /// [`crate::conduction::semiconductor`]).
    ///
    /// `v_c` of every method is then the voltage between the two ends of the
    /// stack, the gate and the semiconductor bulk, and only the dielectric
    /// part `V_ox = V − V_fb − ψ_s` of it drives the stack. The built-in field
    /// (the flat-band voltage) enters through [`ElectrodeOffsets`] set here,
    /// which replaces any set by [`Self::with_electrodes`]: the layer barrier
    /// offsets are taken as quoted for a reference metal of work function
    /// `reference_work_function` (J), so the gate's shift is `Φ_M − Φ_ref` and
    /// the semiconductor's `Φ_S − Φ_ref`.
    ///
    /// The supply at the semiconductor is from its conduction band, whose
    /// edge sits at its flat-band distance `E_c − E_F` from the Fermi level at
    /// the surface. When the semiconductor is the anode, the energy delivered
    /// there is referred to that band edge: it is `q|V_ox|` plus the energy
    /// the carrier had at the cathode, minus `E_c − E_F`, and floored at 0.
    /// Without this call results are unchanged. The result composes with
    /// [`Self::with_interface_steps`], which adds its steps to the same
    /// profile.
    ///
    /// With [`Self::with_holes`] the hole supply is taken from the valence
    /// band (issue #474): the hole problem is the electron problem of the
    /// layers' hole view with the electrode shifts reversed in sign, and the
    /// energy a hole delivers at the semiconductor is referred to its valence
    /// edge, `E_F − E_v`. When the semiconductor is the hole **source**, its
    /// supply integral starts at that edge (#510; see the `semiconductor`
    /// module docs, "Hole and electron supply", for the prefactor mass and
    /// what is omitted). The electron supply is still a metal Fermi sea.
    ///
    /// The profile is built at the drive parameter `V − ψ_s`, whose sign can
    /// differ from that of `V` for `0 < |V| < |V_fb|` (the dielectric drop is
    /// `V − V_fb − ψ_s`, a different quantity). The hole source is the contact
    /// of lower electron chemical potential, fixed by the sign of `V` (issue
    /// #520), so the current there is computed with the contacts in their true
    /// order and the transmission of the profile as built; it is not an
    /// equilibrium-exact result, and `V = 0` itself gives zero.
    ///
    /// # Errors
    ///
    /// [`StackError::Conduction`] for a wrong unit label of a work function.
    /// With a coaxial geometry ([`Self::with_geometry`]) the electrode is
    /// planar only, and every evaluation returns [`StackError::PlanarOnlyOption`]
    /// (issue #753).
    pub fn with_semiconductor(
        self,
        electrode: SemiconductorElectrode,
        side: SemiconductorSide,
        gate_work_function: Parameter,
        reference_work_function: Parameter,
    ) -> Result<Self, StackError> {
        gate_work_function.expect_unit("gate_work_function", unit::ENERGY)?;
        reference_work_function.expect_unit("reference_work_function", unit::ENERGY)?;
        let r = reference_work_function.value();
        let g = gate_work_function.value() - r;
        let sc = electrode.work_function(self.temperature) - r;
        let (o, f) = match side {
            SemiconductorSide::AtOrigin => (sc, g),
            SemiconductorSide::AtFarEnd => (g, sc),
        };
        let q = ELEMENTARY_CHARGE.value();
        let offsets = ElectrodeOffsets::from_ev(
            o / q,
            gate_work_function.source(),
            f / q,
            gate_work_function.source(),
        )?;
        Ok(Self {
            electrodes: Some(offsets),
            semiconductor: Some(SemiconductorGate {
                electrode,
                side,
                gate_work_function: gate_work_function.value(),
            }),
            ..self
        })
    }

    /// The same stack with a potential step at each internal interface
    /// ([`InterfaceSteps`]); without this call results are unchanged.
    ///
    /// # Errors
    ///
    /// [`StackError::Conduction`] wrapping
    /// [`ConductionError::InterfaceStepCount`] when `steps` does not have one
    /// entry per internal interface.
    pub fn with_interface_steps(self, steps: InterfaceSteps) -> Result<Self, StackError> {
        steps.check_count(self.layers.len())?;
        Ok(Self {
            interface_steps: Some(steps),
            ..self
        })
    }

    /// The same stack with the energy loss of the injected carriers set
    /// ([`EnergyLoss`]); without this call the delivered energy is ballistic
    /// and results are unchanged.
    ///
    /// # Errors
    ///
    /// [`StackError::EnergyLossLayerCount`] when `loss` does not have one
    /// loss length per layer.
    pub fn with_energy_loss(self, loss: EnergyLoss) -> Result<Self, StackError> {
        if loss.loss_lengths().len() != self.layers.len() {
            return Err(StackError::EnergyLossLayerCount {
                given: loss.loss_lengths().len(),
                layers: self.layers.len(),
            });
        }
        Ok(Self {
            energy_loss: Some(loss),
            ..self
        })
    }

    /// Series capacitance per area of the dielectric stack, F/m^2.
    fn oxide_capacitance(&self) -> f64 {
        let inv: f64 = self
            .geometry
            .iter()
            .map(|l| l.thickness / (l.eps_r * VACUUM_PERMITTIVITY.value()))
            .sum();
        1.0 / inv
    }

    /// Surface potential, dielectric voltage and flat-band voltage at stack
    /// voltage `v_c`, or `None` without a semiconductor electrode
    /// ([`Self::with_semiconductor`]). The gate voltage is `v_c` with the
    /// gate at `z = 0` and `−v_c` with the gate at `z = L`.
    ///
    /// # Errors
    ///
    /// [`StackError::InvalidVoltage`] for a non-finite `v_c`, a geometry
    /// error for an incompatible option, or [`StackError::Semiconductor`].
    pub fn semiconductor_state(&self, v_c: f64) -> Result<Option<SurfaceState>, StackError> {
        if !v_c.is_finite() {
            return Err(StackError::InvalidVoltage(v_c));
        }
        self.check_symmetry_options()?;
        let Some(g) = &self.semiconductor else {
            return Ok(None);
        };
        let v_gate = match g.side {
            SemiconductorSide::AtFarEnd => v_c,
            SemiconductorSide::AtOrigin => -v_c,
        };
        Ok(Some(g.electrode.surface_state(
            v_gate,
            self.oxide_capacitance(),
            g.gate_work_function,
            self.temperature,
        )?))
    }

    /// The voltage the profile is built at: `v_c` for metal electrodes, and
    /// `v_c − ψ_s` (gate at `z = 0`) or `v_c + ψ_s` (gate at `z = L`) with a
    /// semiconductor, so that the dielectric drop is `V_ox`.
    fn profile_voltage(&self, v_c: f64) -> Result<f64, StackError> {
        Ok(
            match (&self.semiconductor, self.semiconductor_state(v_c)?) {
                (Some(g), Some(st)) => match g.side {
                    SemiconductorSide::AtFarEnd => v_c - st.surface_potential,
                    SemiconductorSide::AtOrigin => v_c + st.surface_potential,
                },
                _ => v_c,
            },
        )
    }

    /// The lattice.
    #[must_use]
    pub const fn lattice(&self) -> &Lattice {
        &self.lattice
    }

    /// The circuit.
    #[must_use]
    pub const fn circuit(&self) -> SeriesCircuit {
        self.circuit
    }

    /// The spot model, if set.
    #[must_use]
    pub const fn spot_model(&self) -> Option<SpotModel> {
        self.spot_model
    }

    /// The temperature, in K.
    #[must_use]
    pub const fn temperature(&self) -> f64 {
        self.temperature
    }

    /// Checks `state` and arranges its defects by column.
    fn prepare(&self, state: &StackState<'_>) -> Result<Prepared, StackError> {
        self.check_symmetry_options()?;
        let (nx, ny, _) = self.lattice.dims();
        let column_of = |(ix, iy): (u32, u32)| u64::from(ix) + u64::from(nx) * u64::from(iy);

        let mut spot_columns = BTreeSet::new();
        let spot = match state.spot {
            None => None,
            Some(s) => {
                let model = self.spot_model.ok_or(StackError::NoSpotModel)?;
                if s.path.is_empty() {
                    return Err(StackError::EmptySpotPath);
                }
                for &cell in s.path {
                    let (col, _) = cell_column_defect(&self.lattice, cell)?;
                    spot_columns.insert(column_of(col));
                }
                Some((model.threshold.select(s.g_spot)?, s.g_spot))
            }
        };

        let mut seen = BTreeSet::new();
        let mut columns: BTreeMap<u64, Vec<ColumnDefect>> = BTreeMap::new();
        for &cell in state.defects {
            let (col, defect) = cell_column_defect(&self.lattice, cell)?;
            if !seen.insert(cell) {
                return Err(StackError::DuplicateDefect(cell));
            }
            let c = column_of(col);
            if !spot_columns.contains(&c) {
                columns.entry(c).or_default().push(defect);
            }
        }
        let all = u64::from(nx) * u64::from(ny);
        let clean = all - spot_columns.len() as u64 - columns.len() as u64;
        Ok(Prepared {
            defective: columns.into_values().collect(),
            clean,
            spot,
        })
    }

    /// The potential profile of the stack at stack voltage `v_c`, in the
    /// geometry of the stack ([`Self::with_geometry`]).
    fn profile(&self, v_c: f64) -> Result<PotentialProfile, StackError> {
        let sol = self.solve_fields(self.profile_voltage(v_c)?)?;
        Self::profile_over(
            &self.layers,
            &sol,
            self.electrodes.as_ref(),
            self.interface_steps.as_ref(),
        )
    }

    /// The uncharged stack solve at `voltage`, in the geometry of the stack.
    fn solve_fields(&self, voltage: f64) -> Result<GeometrySolution, StackError> {
        Ok(solve_stack_uncharged_with_geometry(
            &self.geometry,
            self.symmetry,
            voltage,
        )?)
    }

    /// The profile of conduction layers `layers` over the stack solve `sol`
    /// (in the geometry it was solved in), with the electrode offsets and the
    /// interface steps.
    fn profile_over(
        layers: &[ConductionLayer],
        sol: &GeometrySolution,
        electrodes: Option<&ElectrodeOffsets>,
        steps: Option<&InterfaceSteps>,
    ) -> Result<PotentialProfile, StackError> {
        Ok(PotentialProfile::with_geometry(
            layers, sol, electrodes, steps,
        )?)
    }

    /// Checks the geometry, stack options and mechanisms before evaluating any bias.
    fn check_symmetry_options(&self) -> Result<(), StackError> {
        if let Geometry::CoaxialCylindrical { r_inner } = self.symmetry {
            validate_r_inner(r_inner)?;
            if self.image_force.is_some() {
                return Err(StackError::PlanarOnlyOption {
                    option: "image-force lowering (StackIv::with_image_force)",
                });
            }
            if self.semiconductor.is_some() {
                return Err(StackError::PlanarOnlyOption {
                    option: "semiconductor electrode (StackIv::with_semiconductor)",
                });
            }
        }
        for mechanism in &self.mechanisms {
            mechanism.check_geometry(self.symmetry)?;
        }
        Ok(())
    }

    /// The profile the conduction mechanisms integrate over: [`Self::profile`]
    /// with the image-force lowering if one is set.
    fn current_profile(&self, v_c: f64) -> Result<PotentialProfile, StackError> {
        let profile = self.profile(v_c)?;
        Ok(match &self.image_force {
            Some((model, pieces)) => profile.with_image_force(model, *pieces)?,
            None => profile,
        })
    }

    /// The profile and supply contacts the conduction mechanisms see at
    /// stack voltage `v_c`: [`Self::current_profile`] plus the contacts the
    /// cathode side selects (`hole = false`). One definition of the pair,
    /// shared by [`Self::point`]'s solve and [`Self::mechanism_windows`]'s
    /// report, so the reported windows are always the windows behind the
    /// current the solve computed on the same pair.
    fn current_profile_and_contacts(
        &self,
        v_c: f64,
    ) -> Result<(PotentialProfile, SupplyContacts), StackError> {
        self.check_symmetry_options()?;
        let profile = self.current_profile(v_c)?;
        let contacts = match Cathode::of(&profile) {
            Some(c) => self
                .supply_contacts(c.at_far_end, v_c, false)?
                .unwrap_or_default(),
            None => SupplyContacts::default(),
        };
        Ok((profile, contacts))
    }

    /// The contact side of the supply integral of one carrier's problem
    /// (issue #516, building on the floors of #510 and #512); `None` without a
    /// semiconductor electrode, which leaves metal results bit-identical.
    ///
    /// The profile is built at the dielectric voltage `V_ox` (the barrier
    /// shape), so its Fermi levels are `q V_ox` apart while the contacts are
    /// `q V` apart. The difference `Δ = q (V − V_ox)` for electrons (`−Δ` for
    /// holes, whose problem is built at `−V_ox` under `−V`) is carried as a
    /// shift of the **semiconductor's** chemical potential, on the same
    /// reference as the profile and the surface band edges: `+Δ` for a
    /// semiconductor at `z = L`, `−Δ` at `z = 0` (the profile rise is `U(L) −
    /// U(0)` at the Fermi levels). The surface band edges keep their bulk
    /// distance from the profile's Fermi level of that electrode, so
    /// re-referencing to the true chemical potential moves the band edge of a
    /// semiconductor source by the band bending, which is the surface
    /// population's response to it. A metal source and destination are
    /// untouched. Sources: Gehring, TU Wien dissertation (2003), sections
    /// 3.3.1 and 3.4.1 (Eq. 3.19, Eq. 3.47), and for the bulk edge distance
    /// section 3.2 and Schleich, TU Wien dissertation (2022), section 4.5.1,
    /// as cited in `docs/data-provenance.md`; all \[abstract\] here (HTML read
    /// by a reviewer, not by the author of this code).
    ///
    /// The floor is the bulk distance of the carrier's band edge from the
    /// Fermi level when the semiconductor is the source (issues #510, #512),
    /// and, for holes whose destination is the semiconductor, its receiving
    /// valence edge `(E_F − E_v) + qψ_s − qV_g` (issue #513) from the metal
    /// source's chemical potential. `hole` selects the sign of `Δ`.
    fn supply_contacts(
        &self,
        source_at_far_end: bool,
        v_c: f64,
        hole: bool,
    ) -> Result<Option<SupplyContacts>, StackError> {
        let Some(g) = self.semiconductor.as_ref() else {
            return Ok(None);
        };
        let q = ELEMENTARY_CHARGE.value();
        let delta = q * (v_c - self.profile_voltage(v_c)?) * if hole { -1.0 } else { 1.0 };
        let sc_shift = match g.side {
            SemiconductorSide::AtFarEnd => delta,
            SemiconductorSide::AtOrigin => -delta,
        };
        let source_is_semiconductor = matches!(
            (g.side, source_at_far_end),
            (SemiconductorSide::AtFarEnd, true) | (SemiconductorSide::AtOrigin, false)
        );
        if source_is_semiconductor {
            let edge = if hole {
                g.electrode.fermi_above_valence_band(self.temperature)
            } else {
                g.electrode.conduction_band_above_fermi(self.temperature)
            };
            return Ok(Some(SupplyContacts {
                floor: Some(edge),
                source_shift: sc_shift,
                destination_shift: 0.0,
            }));
        }
        // Semiconductor destination: the shift carries the contact separation;
        // for holes the floor is also the receiving valence edge (issue #513),
        // `(E_F - E_v) + q psi_s - q V_g` from the (metal) source's chemical
        // potential, `V_g` the gate voltage (gate minus semiconductor bulk).
        // The electron destination keeps the metal Fermi sea.
        let floor = if hole {
            match self.semiconductor_state(v_c)? {
                Some(st) => {
                    let v_gate = match g.side {
                        SemiconductorSide::AtFarEnd => v_c,
                        SemiconductorSide::AtOrigin => -v_c,
                    };
                    let edge = g.electrode.fermi_above_valence_band(self.temperature);
                    Some(edge + q * (st.surface_potential - v_gate))
                }
                None => None,
            }
        } else {
            None
        };
        Ok(Some(SupplyContacts {
            floor,
            source_shift: 0.0,
            destination_shift: sc_shift,
        }))
    }

    /// `Σ_mechanisms J` of one column, in A/m^2 (non-negative magnitudes).
    fn column_density(
        &self,
        profile: &PotentialProfile,
        defects: &[ColumnDefect],
        contacts: &SupplyContacts,
    ) -> Result<f64, ConductionError> {
        let mut j = 0.0;
        for m in &self.mechanisms {
            j += m.current_density_contacts(profile, defects, self.temperature, contacts)?;
        }
        Ok(j)
    }

    /// The operating point at stack voltage `v_c` for a prepared state.
    fn point(&self, prep: &Prepared, v_c: f64) -> Result<IvPoint, StackError> {
        let branch = prep.spot.map(|(b, _)| b);
        if v_c == 0.0 {
            return Ok(IvPoint {
                v_terminal: 0.0,
                v_c: 0.0,
                i_total: 0.0,
                i_columns: 0.0,
                i_parallel: 0.0,
                i_spot: 0.0,
                branch,
            });
        }
        let i_columns = if self.mechanisms.is_empty() {
            0.0
        } else {
            let (profile, contacts) = self.current_profile_and_contacts(v_c)?;
            // Count equal densities before multiplying. A defect that leaves
            // a column's current unchanged must preserve the total bit for
            // bit, even at the strict reachability bound. The ordered map
            // also fixes the sum order when other columns differ.
            let mut counts = BTreeMap::new();
            if prep.clean > 0 {
                let j = self.column_density(&profile, &[], &contacts)?;
                counts.insert(j.to_bits(), prep.clean);
            }
            // Collect in column order so errors are deterministic too.
            #[cfg(feature = "parallel")]
            let per_column: Vec<Result<f64, ConductionError>> = prep
                .defective
                .par_iter()
                .map(|d| self.column_density(&profile, d, &contacts))
                .collect();
            #[cfg(not(feature = "parallel"))]
            let per_column: Vec<Result<f64, ConductionError>> = prep
                .defective
                .iter()
                .map(|d| self.column_density(&profile, d, &contacts))
                .collect();
            for j in per_column {
                *counts.entry(j?.to_bits()).or_default() += 1;
            }
            // The number of columns is bounded by the u32 cell count.
            #[allow(clippy::cast_precision_loss)]
            let sum: f64 = counts
                .into_iter()
                .map(|(bits, count)| count as f64 * f64::from_bits(bits))
                .sum();
            let a0 = self.lattice.a0().value();
            let magnitude = a0 * a0 * sum;
            if v_c < 0.0 {
                -magnitude
            } else {
                magnitude
            }
        };
        let i_parallel = self.circuit.g_parallel.value() * v_c;
        let i_spot = match (prep.spot, self.spot_model) {
            (Some((b, g)), Some(model)) => model.current(b, g, v_c)?,
            _ => 0.0,
        };
        let i_total = i_columns + i_parallel + i_spot;
        if !i_total.is_finite() {
            return Err(StackError::NonFiniteCurrent);
        }
        let v_terminal = v_c + self.circuit.r_series.value() * i_total;
        Ok(IvPoint {
            v_terminal,
            v_c,
            i_total,
            i_columns,
            i_parallel,
            i_spot,
            branch,
        })
    }

    /// The operating point at a given stack voltage `V_c` (no solve):
    /// `i_total = I_tot(V_c)` and `v_terminal = V_c + R_s i_total`.
    /// The current depends only on the imposed stack voltage. A finite
    /// current is returned even if the required terminal voltage overflows,
    /// in which case `v_terminal` is the signed infinity of the series drop.
    ///
    /// # Errors
    ///
    /// [`StackError::InvalidVoltage`] for a non-finite `v_c`, an invalid
    /// state (see [`Self::solve`]), and any model error, unchanged.
    pub fn at_stack_voltage(
        &self,
        state: &StackState<'_>,
        v_c: f64,
    ) -> Result<IvPoint, StackError> {
        if !v_c.is_finite() {
            return Err(StackError::InvalidVoltage(v_c));
        }
        let prep = self.prepare(state)?;
        self.point(&prep, v_c)
    }

    /// The read-bias resistance `R_read = V_read / |I_tot(V_read)|` of
    /// `state`, in ohm, with `V_read` the voltage across the stack and the
    /// spot ([`Self::at_stack_voltage`]; no series resistance is applied).
    ///
    /// The same quantity for an intact, a stressed (defects, no spot) and a
    /// broken-down (defects and spot) state, so the three compare directly.
    /// An intact film with no mechanism carrying current gives `+inf`.
    ///
    /// # Errors
    ///
    /// [`StackError::InvalidVoltage`] for a `v_read` that is not finite and
    /// nonzero; otherwise as [`Self::at_stack_voltage`].
    pub fn read_resistance(&self, state: &StackState<'_>, v_read: f64) -> Result<f64, StackError> {
        if !v_read.is_finite() || v_read == 0.0 {
            return Err(StackError::InvalidVoltage(v_read));
        }
        let i = self.at_stack_voltage(state, v_read)?.i_total;
        Ok(v_read.abs() / i.abs())
    }

    /// Solve for the drive quantity and verify its residual at the returned
    /// point. An overflow has the sign of the stack voltage and can bracket
    /// a finite target. Other model errors propagate out of the root finder.
    fn bisect_point(
        &self,
        prep: &Prepared,
        bound: f64,
        target: f64,
        quantity: impl Fn(&IvPoint) -> f64,
    ) -> Result<IvPoint, StackError> {
        let residual = |p: &IvPoint| (quantity(p) - target) / target.abs();
        let mut error = None;
        let mut last_point = None;
        let root = bisect_rel_with_residual(
            |v_c| match self.point(prep, v_c) {
                Ok(p) => {
                    last_point = Some(p);
                    saturate_inf(residual(&p))
                }
                Err(e) if is_current_overflow(&e) => f64::MAX.copysign(v_c),
                Err(e) => {
                    error = Some(e);
                    f64::NAN
                }
            },
            0.0,
            bound,
            SOLVE_ABSOLUTE_FLOOR,
            SOLVE_RELATIVE_TOLERANCE,
            SOLVE_MAX_ITER,
            Some(RESIDUAL_TOLERANCE),
        );
        if let Some(e) = error {
            return Err(e);
        }
        let v_c = root.map_err(StackError::Root)?;
        let point = match last_point {
            Some(p) if p.v_c == v_c => p,
            _ => self.point(prep, v_c)?,
        };
        let residual = residual(&point).abs();
        if residual <= RESIDUAL_TOLERANCE {
            Ok(point)
        } else {
            Err(StackError::NoRoot { v_c, residual })
        }
    }

    /// The operating point of `state` under `drive` (module docs, "Drive
    /// modes and the solve").
    ///
    /// # Errors
    ///
    /// - [`StackError::InvalidVoltage`] for a non-finite voltage drive or
    ///   an overflowing terminal voltage at the imposed current,
    ///   [`StackError::InvalidCurrent`] for a non-finite current drive, or
    ///   [`StackError::InvalidVoltageBound`] for a bound that is not finite
    ///   and positive;
    /// - [`StackError::CellOutsideLattice`], [`StackError::DuplicateDefect`],
    ///   [`StackError::EmptySpotPath`], [`StackError::NoSpotModel`], and
    ///   [`StackError::Qpc`] for a `g_spot` that is negative or not finite;
    /// - [`StackError::TargetUnreachable`] when the current target is not
    ///   reached within `v_max`, and [`StackError::NoRoot`] when bisection
    ///   ended on a jump of `I_tot` rather than a root;
    /// - any mechanism, field or spot error, unchanged, and
    ///   [`StackError::NonFiniteCurrent`] for an overflowing current.
    pub fn solve(&self, state: &StackState<'_>, drive: Drive) -> Result<IvPoint, StackError> {
        match drive {
            Drive::Voltage(v) => {
                if !v.is_finite() {
                    return Err(StackError::InvalidVoltage(v));
                }
                let prep = self.prepare(state)?;
                let mut p = if self.circuit.r_series.value() == 0.0 || v == 0.0 {
                    self.point(&prep, v)?
                } else {
                    self.bisect_point(&prep, v, v, |p| p.v_terminal)?
                };
                p.v_terminal = v;
                Ok(p)
            }
            Drive::Current { i_target, v_max } => {
                if !i_target.is_finite() {
                    return Err(StackError::InvalidCurrent(i_target));
                }
                if !(v_max.is_finite() && v_max > 0.0) {
                    return Err(StackError::InvalidVoltageBound(v_max));
                }
                let prep = self.prepare(state)?;
                if i_target == 0.0 {
                    return self.point(&prep, 0.0);
                }
                let current_at = |v_c| match self.point(&prep, v_c) {
                    Ok(p) => Ok(p.i_total),
                    Err(e) if is_current_overflow(&e) => Ok(f64::INFINITY.copysign(v_c)),
                    Err(e) => Err(e),
                };
                let mut bound = v_max.copysign(i_target);
                let i_at_bound = current_at(bound)?;
                if i_at_bound.abs() < i_target.abs() {
                    return Err(StackError::TargetUnreachable {
                        i_target,
                        i_at_bound,
                    });
                }

                let series_drop = self.circuit.r_series.value() * i_target;
                if !series_drop.is_finite() {
                    return Err(StackError::InvalidVoltage(series_drop));
                }
                let terminal_at_bound = bound + series_drop;
                if !terminal_at_bound.is_finite() {
                    bound = voltage_headroom(v_max, series_drop.abs()).copysign(i_target);
                    if current_at(bound)?.abs() < i_target.abs() {
                        return Err(StackError::InvalidVoltage(terminal_at_bound));
                    }
                }
                let mut p = self.bisect_point(&prep, bound, i_target, |p| p.i_total)?;
                // The imposed drop fits everywhere in the bracket. Use it if
                // the current residual carries the computed drop past overflow.
                if !p.v_terminal.is_finite() {
                    p.v_terminal = p.v_c + series_drop;
                }
                Ok(p)
            }
        }
    }
}

/// Largest nonnegative stack voltage for which adding the finite series
/// drop still rounds to a finite terminal voltage. Called only if the sum
/// at `v_max` overflows. Nonnegative floats are ordered by their bit patterns,
/// so at most 63 additions locate the last usable float, even when the drop
/// itself is MAX and small stack voltages round away.
fn voltage_headroom(v_max: f64, series_drop: f64) -> f64 {
    let mut finite = 0_u64;
    let mut overflow = v_max.to_bits();
    while overflow - finite > 1 {
        let mid = finite.midpoint(overflow);
        if (f64::from_bits(mid) + series_drop).is_finite() {
            finite = mid;
        } else {
            overflow = mid;
        }
    }
    f64::from_bits(finite)
}

/// Whether `e` says that a current is too large for `f64`.
fn is_current_overflow(e: &StackError) -> bool {
    matches!(
        e,
        StackError::NonFiniteCurrent | StackError::Qpc(QpcError::NonFiniteResult)
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lattice(n: u32, layers: u32) -> Lattice {
        crate::testing::lattice_with(1e-9, n, layers).unwrap()
    }

    #[test]
    fn bridge_places_the_trap_at_the_cell_centre() {
        let l = lattice(3, 4);
        for k in 0..4 {
            let cell = l.index(2, 1, k).unwrap();
            let ((ix, iy), d) = cell_column_defect(&l, cell).unwrap();
            assert_eq!((ix, iy), (2, 1));
            assert_eq!(d.z, (f64::from(k) + 0.5) * 1e-9);
        }
        assert_eq!(
            cell_column_defect(&l, l.cell_count()),
            Err(StackError::CellOutsideLattice {
                cell: 36,
                cell_count: 36
            })
        );
    }

    #[test]
    fn circuit_rejects_wrong_units_and_negatives() {
        let p = Parameter::assumed;
        assert!(SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).is_ok());
        assert!(matches!(
            SeriesCircuit::new(p(1.0, "kohm"), p(0.0, "S")),
            Err(StackError::WrongUnit(UnitMismatch {
                name: "r_series",
                ..
            }))
        ));
        assert_eq!(
            SeriesCircuit::new(p(-1.0, "ohm"), p(0.0, "S")),
            Err(StackError::InvalidSeriesResistance(-1.0))
        );
        assert_eq!(
            SeriesCircuit::new(p(1.0, "ohm"), p(-1e-9, "S")),
            Err(StackError::InvalidParallelConductance(-1e-9))
        );
    }

    #[test]
    fn errors_display() {
        assert!(StackError::NoSpotModel.to_string().contains("spot model"));
        let e = StackError::Conduction(ConductionError::InvalidTemperature(-1.0));
        assert!(e.to_string().contains("temperature"));
    }

    #[test]
    fn mechanism_windows_report_the_solve_clean_column() {
        // Issue #583: the summary's guarantee is that `mechanism_windows`
        // reports the windows behind the current the solve reports. Both
        // halves derive the profile and the contacts through one helper and
        // apply one mirror rule; this pins the profile half of the pair bit
        // for bit, so un-sharing the profile fails here instead of drifting
        // silently. The contacts half is pinned separately on a
        // semiconductor stack (see
        // `the_solve_and_the_report_share_the_contacts`), and the mirror
        // rule is shared structurally but not discriminated by this test:
        // `window_kt_used` is a doubling-quantized multiple of `w0` and
        // `truncated` a bool, so the rounding difference the mirror rule
        // exists to remove cannot move either.
        // The fixture mirrors `tests/conduction_dt_window.rs`: one flat
        // 20 nm layer of 4 eV barrier, mass 0.3, permittivity 10 —
        // illustrative values (`Source::Assumed`), not material data.
        use crate::constants::ELECTRON_MASS;
        use crate::parameter::Source;

        let p = Parameter::assumed;
        let dt = DirectTunnelling::new(
            p(4.0 * ELEMENTARY_CHARGE.value(), "J"),
            p(0.3 * ELECTRON_MASS.value(), "kg"),
        )
        .unwrap();
        let layers = vec![ConductionLayer::from_ev(
            Layer::new(20e-9, 10.0),
            4.0,
            Source::Assumed,
            0.3,
            Source::Assumed,
        )
        .unwrap()];
        let mechanisms: Vec<Box<dyn Conduction>> = vec![Box::new(dt)];
        let circuit = SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).unwrap();
        let stack = StackIv::new(
            layers,
            crate::testing::lattice_with(1e-9, 3, 20).unwrap(),
            mechanisms,
            300.0,
            circuit,
        )
        .unwrap();
        let fresh = StackState {
            defects: &[],
            spot: None,
        };

        // At `-V` on this symmetric stack both halves evaluate the mirrored
        // `+V`: the solve through `injection_by_group`'s shortcut, the
        // report through `mechanism_windows`'s. The mechanism current of
        // that evaluation on the shared pair, scaled by the cell area
        // exactly as `point` and `injection` scale it, is the solve's
        // clean-column current density bit for bit.
        let v = 0.1;
        let (profile, contacts) = stack.current_profile_and_contacts(v).unwrap();
        let (j, w) = stack.mechanisms[0]
            .current_density_contacts_with_window(&profile, &[], stack.temperature, &contacts)
            .unwrap();
        assert!(j > 0.0, "{j}");
        let w = w.expect("direct tunnelling has a window");
        let a0 = stack.lattice.a0().value();
        let (nx, ny, _) = stack.lattice.dims();
        let area = a0 * a0 * f64::from(nx) * f64::from(ny);
        // `point` sums `clean * j_clean` over the columns; a fresh state
        // leaves every one of the `nx * ny` columns clean.
        let expected = a0 * a0 * (f64::from(nx) * f64::from(ny) * j) / area;
        let solve = stack.injection_by_group(&fresh, -v, &[1]).unwrap();
        assert_eq!(solve.current_density.to_bits(), expected.to_bits());

        // And the window the report hands back at `-V` is the one computed
        // on the `+V` evaluation above, bit for bit. These two fields are
        // quantized (see the comment at the top), so this pins the pairing
        // but does not by itself discriminate the mirror rule.
        let reported =
            &stack.mechanism_windows(-v, &[1]).unwrap()[0].expect("direct tunnelling has a window");
        assert_eq!(
            w.window_kt_used.to_bits(),
            reported.window_kt_used.to_bits()
        );
        assert_eq!(w.truncated, reported.truncated);
    }

    #[test]
    fn the_solve_and_the_report_share_the_contacts() {
        // The contacts half of the pair: without a semiconductor electrode
        // `supply_contacts` returns `None` and both sides of the equality
        // above fall back to `SupplyContacts::default()`, so a change to the
        // contacts derivation could not move it. On this stack — a
        // semiconductor electrode makes `current_profile_and_contacts`
        // return real `SupplyContacts` — the solve at `+V` must be the
        // current of the shared pair, scaled exactly as `point` and
        // `injection` scale it. A semiconductor stack is not
        // mirror-symmetric, so there is no mirror half here and `+V` is
        // evaluated as-is. The fixture follows
        // `tests/stack_conduction.rs`'s semiconductor electrode: silicon,
        // illustrative values (`Source::Assumed`), not material data.
        use crate::conduction::semiconductor::{Doping, DENSITY_UNIT};
        use crate::constants::ELECTRON_MASS;
        use crate::parameter::Source;

        let q = ELEMENTARY_CHARGE.value();
        let si = SemiconductorElectrode::new(
            Parameter::assumed(1.12 * q, "J"),
            Parameter::assumed(4.05 * q, "J"),
            Doping::P,
            Parameter::assumed(1e21, DENSITY_UNIT), // non-degenerate at 413 K: the Fermi level is >= 3 kT inside the gap
            Parameter::assumed(11.7, "1"),
            Parameter::assumed(1.0e16, DENSITY_UNIT),
        )
        .unwrap();
        let gate = Parameter::assumed(si.work_function(413.15), "J");
        let p = Parameter::assumed;
        let dt =
            DirectTunnelling::new(p(4.0 * q, "J"), p(0.3 * ELECTRON_MASS.value(), "kg")).unwrap();
        let layers = vec![ConductionLayer::from_ev(
            Layer::new(20e-9, 10.0),
            4.0,
            Source::Assumed,
            0.3,
            Source::Assumed,
        )
        .unwrap()];
        let mechanisms: Vec<Box<dyn Conduction>> = vec![Box::new(dt)];
        let circuit = SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).unwrap();
        let stack = StackIv::new(
            layers,
            crate::testing::lattice_with(1e-9, 3, 20).unwrap(),
            mechanisms,
            413.15,
            circuit,
        )
        .unwrap()
        .with_semiconductor(si, SemiconductorSide::AtFarEnd, gate, gate)
        .unwrap();
        let fresh = StackState {
            defects: &[],
            spot: None,
        };

        let v = 2.0;
        let (profile, contacts) = stack.current_profile_and_contacts(v).unwrap();
        let (j, _) = stack.mechanisms[0]
            .current_density_contacts_with_window(&profile, &[], stack.temperature, &contacts)
            .unwrap();
        assert!(j > 0.0, "{j}");
        let a0 = stack.lattice.a0().value();
        let (nx, ny, _) = stack.lattice.dims();
        let area = a0 * a0 * f64::from(nx) * f64::from(ny);
        // `point` sums `clean * j_clean` over the columns; a fresh state
        // leaves every one of the `nx * ny` columns clean.
        let expected = a0 * a0 * (f64::from(nx) * f64::from(ny) * j) / area;
        let solve = stack.injection_by_group(&fresh, v, &[1]).unwrap();
        assert_eq!(solve.current_density.to_bits(), expected.to_bits());
    }
}

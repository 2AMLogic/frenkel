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
//!   [`SpotBranch::Ohmic`] uses [`ohmic_current`] with `R_spot = 1/g_spot`.
//!   On the QPC branch `g_spot` only selects the branch: it is **not** forced
//!   equal to the contact's own [`QuantumPointContact::zero_bias_conductance`]
//!   (keeping them consistent is the caller's). How a spot size or a path maps
//!   to the QPC's `N`, `phi_rel` and `alpha` is not defined by the design note
//!   (section 5) and is not done here.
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
//!   `0` and `±v_max` (the sign of `I_target`), and `V = V_c + R_s I_tot`.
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
//! relative accuracy. The point found is then checked: a relative
//! residual above [`RESIDUAL_TOLERANCE`] is [`StackError::NoRoot`]. The root
//! is unique when `I_tot` is continuous and non-decreasing in `V_c`; see the
//! next section for which channels are.
//!
//! # Continuity and monotonicity of the channels
//!
//! Measured on a grid in `tests/conduction_stack.rs`, not assumed:
//!
//! - The QPC is strictly increasing and exactly odd (#16), the ohmic branch
//!   and `G_P V_c` are linear. Direct tunnelling and Poole–Frenkel increase
//!   with `|V_c|` and vanish at `V_c = 0`. A stack of these alone gives a
//!   unique root in both drive modes.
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

use rayon::prelude::*;

use crate::conduction::injection::Cathode;
use crate::conduction::qpc::{
    ohmic_current, BranchThreshold, QpcError, QuantumPointContact, SpotBranch,
};
use crate::conduction::semiconductor::{SemiconductorElectrode, SemiconductorError, SurfaceState};
use crate::conduction::{
    check_temperature, ColumnDefect, Conduction, ConductionError, ConductionLayer,
    DirectTunnelling, DtWindow, ElectrodeOffsets, ImageForce, InterfaceSteps, PotentialProfile,
    SupplyContacts,
};
use crate::constants::{ELEMENTARY_CHARGE, VACUUM_PERMITTIVITY};
use crate::fields::{solve_stack_uncharged, FieldError, Layer};
use crate::lattice::{Lattice, INTEGER_TOLERANCE};
use crate::numerics::{bisect_rel, RootError};
use crate::parameter::{unit, Parameter, UnitMismatch};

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

/// The spot's conduction laws: #16's contact and branch cut-off.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpotModel {
    qpc: QuantumPointContact,
    threshold: BranchThreshold,
}

impl SpotModel {
    /// The QPC used on the [`SpotBranch::Qpc`] branch and the cut-off
    /// `g_c` of [`BranchThreshold::select`].
    #[must_use]
    pub const fn new(qpc: QuantumPointContact, threshold: BranchThreshold) -> Self {
        Self { qpc, threshold }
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
        match branch {
            SpotBranch::Qpc => self.qpc.current(v_c),
            // `g_spot >= g_c G0 > 0` on this branch, so `1 / g_spot` is finite
            // and positive.
            SpotBranch::Ohmic => ohmic_current(1.0 / g_spot, v_c),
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
    /// branch, and is the conductance of the ohmic branch.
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
    /// `v_c + R_s i_total`.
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

/// What a polarity-dependent generation law reads from the conduction solve,
/// at one stack voltage (issue #444; design note `docs/design/m2-kinetics.md`,
/// section 6).
///
/// Ballistic transport is assumed, as in the source of the law (Suñé and Wu
/// 2004, p. 087601-2): a carrier injected at the cathode Fermi level `E_F,c`
/// keeps its total energy, so its kinetic energy above the conduction-band
/// edge `U(z)` is `E_F,c − U(z)`.
///
/// - `flux` is the injected carrier flux at the cathode, `|I_columns| / (q A)`
///   in 1/(m² s), with `A` the lateral area of the lattice and `I_columns`
///   the current of the intact columns ([`IvPoint::i_columns`]); the cathode
///   is the electrode at lower potential ([`crate::conduction`], "Coordinate
///   and sign convention"). The spot and `G_P` are not injected flux.
/// - `layer_energy[k]` is the energy, in J, delivered at the anode-side
///   interface of layer `k` (layer 0 is at the `z = 0` electrode, as for
///   [`cell_column_defect`]): `q|V_c|` for the layer that touches the anode
///   (the `E_max` of the source), and for an internal interface the energy
///   above the band edge of the layer the carriers enter, `E_F,c − U`,
///   floored at 0 (a carrier below that band edge delivers nothing). The use
///   of an internal interface for the layer behind it is an extension of the
///   source's single-oxide picture and is `unverified`.
///
///   With an [`EnergyLoss`] set on the stack ([`StackIv::with_energy_loss`])
///   `layer_energy` is the loss-corrected energy; without one it equals
///   `ballistic_energy` bit for bit.
/// - `ballistic_energy[k]` is the same quantity under the ballistic
///   assumption alone, for comparison with `layer_energy`.
#[derive(Debug, Clone, PartialEq)]
pub struct Injection {
    /// The stack voltage, V.
    pub v_c: f64,
    /// Carrier flux injected at the cathode, 1/(m² s).
    pub flux: f64,
    /// Delivered energy per layer, J, in layer order (loss-corrected when the
    /// stack has an [`EnergyLoss`]).
    pub layer_energy: Vec<f64>,
    /// The signed field of each layer, V/m, in layer order: the slope of the
    /// potential-energy profile divided by `q`. It is the field of the same
    /// profile the current is computed on, so it includes the built-in field
    /// of unequal electrodes ([`ElectrodeOffsets`]). Image-force lowering is
    /// not part of it (it is a correction to the barrier seen by a carrier,
    /// not a field of the dielectric).
    pub layer_field: Vec<f64>,
    /// The current density of the intact columns, A/m^2, non-negative
    /// (`|i_columns| / A`, `A` the lateral area of the lattice).
    pub current_density: f64,
    /// True when the cathode is the electrode at `z = L`.
    pub cathode_at_far_end: bool,
    /// Hole flux injected at the hole source (the anode), `J_h / q` in
    /// 1/(m² s), of the defect-free background over the whole lateral area
    /// (the spot is not removed). `0.0` when the stack has no hole channel
    /// ([`StackIv::with_holes`]) and at `V = 0`.
    pub hole_flux: f64,
    /// The energy the holes deliver per layer, J, in layer order: the
    /// convention of `layer_energy` applied to the hole problem, which is the
    /// electron problem of the hole view under `-V` (a hole's energy is minus
    /// an electron's). So the entry of layer `k` is the kinetic energy above
    /// the valence-band edge of the layer the holes enter (floored at 0), and
    /// `q|V_c|` for the layer that touches the hole sink. As for electrons,
    /// ballistic transport and the use of an internal interface for the layer
    /// behind it are `unverified` extensions of the single-oxide picture of
    /// Suñé and Wu (2004). All zero without a hole channel.
    pub hole_layer_energy: Vec<f64>,
    /// Ballistic delivered energy per layer, J, in layer order.
    pub ballistic_energy: Vec<f64>,
}

/// [`Injection`] aggregated over user layers: a graded layer expanded into
/// sub-layers is one entry. See [`StackIv::injection_by_group`].
#[derive(Debug, Clone, PartialEq)]
pub struct GroupInjection {
    /// The stack voltage, V.
    pub v_c: f64,
    /// Carrier flux injected at the cathode, 1/(m² s).
    pub flux: f64,
    /// Current density of the intact columns, A/m^2, non-negative.
    pub current_density: f64,
    /// Mean signed field of each group, V/m: the potential-energy drop across
    /// the group over `q` and its thickness (the field itself for a uniform
    /// layer).
    pub field: Vec<f64>,
    /// Energy delivered at the anode-side interface of each group, J: the
    /// entry of the group's sub-layer that touches the anode side.
    pub energy: Vec<f64>,
}

/// Energy loss of the injected carriers in the conduction band, an optional
/// correction to the ballistic delivered energy of [`Injection`].
///
/// Model (`assumed`; no source gives a form for it): a carrier that has
/// crossed a path of layers `j` of thickness `d_j` and energy-loss length
/// `ℓ_j` has relaxed a fraction `1 − exp(−τ)` of the way from its ballistic
/// energy `E_b` toward the relaxed energy `E_∞`, with the optical depth
/// `τ = Σ_j d_j/ℓ_j`. That is the solution of `dE/ds = −(E − E_∞)/ℓ` for
/// a constant `ℓ` per layer, integrated along the path from the cathode to
/// the anode-side interface of the layer in question, all of that layer
/// included:
///
/// `E = E_∞' + (E_b − E_∞') exp(−τ)`, with `E_∞' = min(E_∞, E_b)`
///
/// so loss never raises the energy. For `τ → 0` the result is `E_b`
/// (ballistic); for `τ → ∞` it is `E_∞'`, which does not depend on the bias
/// whenever `E_b ≥ E_∞`. The motivation is the statement of Suñé and Wu 2004
/// (p. 087601-2) that `E_max = qV_G` holds only for `T_ox` below about 3 nm.
/// The ballistic energy `E_b` of an internal interface is the one of
/// [`Injection`], not `q|V|`, and is relaxed from its own value.
#[derive(Debug, Clone, PartialEq)]
pub struct EnergyLoss {
    loss_lengths: Vec<Parameter>,
    relaxed_energy: Parameter,
}

impl EnergyLoss {
    /// Builds the loss model: one loss length `ℓ` per layer (unit `"m"`,
    /// strictly positive, `assumed` until calibrated) and the relaxed energy
    /// `E_∞` (unit `"J"`, not negative). A very long `ℓ` is the ballistic
    /// limit; the ballistic default is to set no [`EnergyLoss`] at all.
    ///
    /// # Errors
    ///
    /// [`StackError::WrongUnit`] for a wrong unit label,
    /// [`StackError::InvalidEnergyLoss`] for a non-positive loss length or a
    /// negative relaxed energy.
    pub fn new(
        loss_lengths: Vec<Parameter>,
        relaxed_energy: Parameter,
    ) -> Result<Self, StackError> {
        for l in &loss_lengths {
            l.expect_unit("loss_length", unit::LENGTH)?;
            if l.value() <= 0.0 {
                return Err(StackError::InvalidEnergyLoss(l.value()));
            }
        }
        relaxed_energy.expect_unit("relaxed_energy", unit::ENERGY)?;
        if relaxed_energy.value() < 0.0 {
            return Err(StackError::InvalidEnergyLoss(relaxed_energy.value()));
        }
        Ok(Self {
            loss_lengths,
            relaxed_energy,
        })
    }

    /// The loss length of each layer, in layer order.
    #[must_use]
    pub fn loss_lengths(&self) -> &[Parameter] {
        &self.loss_lengths
    }

    /// The relaxed energy `E_∞`, in J.
    #[must_use]
    pub const fn relaxed_energy(&self) -> Parameter {
        self.relaxed_energy
    }

    /// The energy after an optical depth `tau` from the ballistic `e_b`.
    fn relax(&self, e_b: f64, tau: f64) -> f64 {
        let floor = self.relaxed_energy.value().min(e_b);
        floor + (e_b - floor) * (-tau).exp()
    }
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

/// The energy the carriers of `cathode` deliver at the far-side interface of
/// each layer of `profile`, written into `out` (one entry per layer); see
/// [`Injection`].
fn delivered_energies(
    profile: &PotentialProfile,
    cathode: &Cathode,
    anode_edge: f64,
    out: &mut [f64],
) {
    let segs = profile.segments();
    for (k, e) in out.iter_mut().enumerate() {
        // The layer behind the anode-side interface of layer `k`, or the
        // anode electrode itself, where the carriers have `q|V|` above its
        // Fermi level (Suñé and Wu 2004, `E_max`).
        let downstream = if cathode.at_far_end {
            k.checked_sub(1).map(|j| segs[j].u_end)
        } else {
            segs.get(k + 1).map(|s| s.u_start)
        };
        *e = match downstream {
            None => (cathode.bias_energy - anode_edge).max(0.0),
            Some(u) => (cathode.fermi_level - u).max(0.0),
        };
    }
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

/// The hole problem at one stack voltage, solved once for both of its
/// readers ([`StackIv::hole_current_density`] and [`StackIv::injection`]).
struct HoleSolution {
    /// The valence-band profile of the hole view.
    profile: PotentialProfile,
    /// True when the source of the holes is the electrode at `z = L`.
    source_at_far_end: bool,
    /// The tunnelling current density in A/m², unsigned.
    current_density: f64,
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
        if loss.loss_lengths.len() != self.layers.len() {
            return Err(StackError::EnergyLossLayerCount {
                given: loss.loss_lengths.len(),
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
    /// [`StackError::InvalidVoltage`] for a non-finite `v_c`, and
    /// [`StackError::Semiconductor`].
    pub fn semiconductor_state(&self, v_c: f64) -> Result<Option<SurfaceState>, StackError> {
        if !v_c.is_finite() {
            return Err(StackError::InvalidVoltage(v_c));
        }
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

    /// The potential profile of the stack at stack voltage `v_c`.
    fn profile(&self, v_c: f64) -> Result<PotentialProfile, StackError> {
        let sol = solve_stack_uncharged(&self.geometry, self.profile_voltage(v_c)?)?;
        Ok(match (&self.electrodes, &self.interface_steps) {
            (e, Some(st)) => {
                PotentialProfile::with_interface_steps(&self.layers, &sol, e.as_ref(), st)?
            }
            (Some(e), None) => PotentialProfile::with_electrodes(&self.layers, &sol, e)?,
            (None, None) => PotentialProfile::new(&self.layers, &sol)?,
        })
    }

    /// True when the layers read from `z = L` are the layers read from
    /// `z = 0`, the two electrodes are equal, and there is neither a
    /// semiconductor electrode (its surface potential differs between
    /// accumulation and depletion), nor an interface step (signed and
    /// directional), nor a hole channel (the shortcut reverses only the
    /// electron-side quantities).
    fn is_mirror_symmetric(&self) -> bool {
        if self.semiconductor.is_some() || self.interface_steps.is_some() || self.holes.is_some() {
            return false;
        }
        let equal_electrodes = self
            .electrodes
            .is_none_or(|e| e.at_origin().value() == e.at_far_end().value());
        equal_electrodes && self.layers.iter().eq(self.layers.iter().rev())
    }

    /// The stack-side half of the mirror shortcut that
    /// [`Self::injection_by_group`] and [`Self::mechanism_windows`] apply: a
    /// negative drive on a stack that is its own mirror image under the same
    /// `groups` partition is evaluated at `-v_c` and read from the other
    /// electrode, which makes the two signs bit-identical instead of equal
    /// to the rounding of the profile arithmetic. Callers add the state-side
    /// conditions they can see: `injection_by_group` also requires a
    /// defect-free, spot-free state (defects break the symmetry), while the
    /// defect-free report of `mechanism_windows` has no state to check.
    fn mirror_shortcut(&self, v_c: f64, groups: &[usize]) -> bool {
        v_c < 0.0 && self.is_mirror_symmetric() && groups.iter().eq(groups.iter().rev())
    }

    /// The `groups` partition check of [`Self::injection_by_group`] and
    /// [`Self::mechanism_windows`]: no zero counts, and the counts add up
    /// to the number of conduction layers.
    fn check_groups(&self, groups: &[usize]) -> Result<(), StackError> {
        if groups.contains(&0) || groups.iter().sum::<usize>() != self.layers.len() {
            return Err(StackError::GroupMismatch {
                groups: groups.iter().sum(),
                layers: self.layers.len(),
            });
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
        let profile = self.current_profile(v_c)?;
        let contacts = match Cathode::of(&profile) {
            Some(c) => self
                .supply_contacts(c.at_far_end, v_c, false)?
                .unwrap_or_default(),
            None => SupplyContacts::default(),
        };
        Ok((profile, contacts))
    }

    /// [`Self::injection`] aggregated over user layers. `groups[g]` is the
    /// number of consecutive conduction layers (sub-layers of a
    /// [`crate::conduction::GradedLayer`]) that make up user layer `g`, in
    /// order from the `z = 0` electrode; the counts must add up to the number
    /// of conduction layers.
    ///
    /// One solve gives the current, the flux, the fields and the energies, so
    /// a law fed from them sees the built-in field of unequal electrodes.
    ///
    /// # Errors
    ///
    /// [`StackError::GroupMismatch`] for counts that do not add up, and as
    /// [`Self::injection`].
    pub fn injection_by_group(
        &self,
        state: &StackState<'_>,
        v_c: f64,
        groups: &[usize],
    ) -> Result<GroupInjection, StackError> {
        self.check_groups(groups)?;
        // A stack that is its own mirror image, with no defects, gives at
        // `-V` the result at `+V` read from the other electrode. Evaluating
        // it so makes the two signs bit-identical instead of equal to the
        // rounding of the profile arithmetic.
        if self.mirror_shortcut(v_c, groups) && state.defects.is_empty() && state.spot.is_none() {
            let mut g = self.injection_by_group(state, -v_c, groups)?;
            g.v_c = v_c;
            g.field.reverse();
            g.field.iter_mut().for_each(|f| *f = -*f);
            g.energy.reverse();
            return Ok(g);
        }
        let inj = self.injection(state, v_c)?;
        let mut field = Vec::with_capacity(groups.len());
        let mut energy = Vec::with_capacity(groups.len());
        let mut first = 0;
        for &n in groups {
            let range = first..first + n;
            // The mean field is the potential drop over the thickness: for
            // one layer it is that layer's field exactly.
            let (mut drop, mut thickness) = (0.0, 0.0);
            for k in range.clone() {
                let t = self.geometry[k].thickness;
                drop += inj.layer_field[k] * t;
                thickness += t;
            }
            field.push(if n == 1 {
                inj.layer_field[first]
            } else {
                drop / thickness
            });
            // The anode-side interface of the group is its lower face when
            // the cathode is at the far end, its upper face otherwise.
            let k = if inj.cathode_at_far_end {
                first
            } else {
                first + n - 1
            };
            energy.push(inj.layer_energy[k]);
            first += n;
        }
        Ok(GroupInjection {
            v_c,
            flux: inj.flux,
            current_density: inj.current_density,
            field,
            energy,
        })
    }

    /// The energy-window report of each pre-breakdown mechanism for the
    /// defect-free column at the stack voltage `v_c`, in mechanism order
    /// (`None` for a mechanism without an energy window; issue #521). The
    /// same profile, contacts and mirror-symmetry rule as
    /// [`Self::injection_by_group`] run, so these are the windows behind the
    /// current density that solve reports. The I–V sweep itself does not
    /// call this: the operating-point search has no reader for the report,
    /// and each call would cost one extra evaluation per mechanism per
    /// point.
    ///
    /// The report is always the defect-free column: it takes no
    /// [`StackState`], and its mirror rule has no defects/spot condition. A
    /// [`Self::injection_by_group`] solve that ran with defects (or a spot)
    /// at a negative voltage on a mirror-symmetric stack skips the shortcut
    /// and evaluates at `-|V|`, while this report still mirrors to `+|V|`:
    /// pair the two only on a fresh state, as the CLI does.
    ///
    /// # Errors
    ///
    /// [`StackError::GroupMismatch`] for counts that do not add up, and as
    /// [`Conduction::current_density_contacts_with_window`].
    pub fn mechanism_windows(
        &self,
        v_c: f64,
        groups: &[usize],
    ) -> Result<Vec<Option<DtWindow>>, StackError> {
        self.check_groups(groups)?;
        // The mirror rule of `injection_by_group`, so a symmetric stack at
        // `-V` reports the windows of the `+V` evaluation it actually runs.
        let v = if self.mirror_shortcut(v_c, groups) {
            -v_c
        } else {
            v_c
        };
        let (profile, contacts) = self.current_profile_and_contacts(v)?;
        self.mechanisms
            .iter()
            .map(|m| {
                Ok(m.current_density_contacts_with_window(
                    &profile,
                    &[],
                    self.temperature,
                    &contacts,
                )?
                .1)
            })
            .collect()
    }

    /// The hole problem's profile at stack voltage `v_c`, and its tunnelling
    /// mechanism; `None` without [`Self::with_holes`].
    ///
    /// A hole's potential energy is minus an electron's, so the hole problem
    /// under `V` is the electron problem of the layers' hole view
    /// ([`ConductionLayer::hole_view`]) under `-V`: the source of holes is the
    /// anode, and the existing profile, supply function and WKB code are
    /// reused unchanged (no second quadrature).
    fn hole_problem(
        &self,
        v_c: f64,
    ) -> Result<Option<(&DirectTunnelling, PotentialProfile)>, StackError> {
        let Some(dt) = &self.holes else {
            return Ok(None);
        };
        // Electrode offsets shift conduction-band barriers only; the
        // semiconductor case below supplies the matching valence-side shift.
        if self.electrodes.is_some() && self.semiconductor.is_none() {
            return Err(ConductionError::HolesWithElectrodeOffsets.into());
        }
        if self.interface_steps.is_some() {
            return Err(ConductionError::HolesWithInterfaceSteps.into());
        }
        let mut views = Vec::with_capacity(self.layers.len());
        for (i, l) in self.layers.iter().enumerate() {
            views.push(
                l.hole_view()
                    .ok_or(ConductionError::MissingValenceBand { layer: i })?,
            );
        }
        if let (Some(_), Some(e)) = (&self.semiconductor, &self.electrodes) {
            // A barrier measured from an electrode's Fermi level to a band
            // edge: raising the electrode work function by `s` raises the
            // electron barrier by `s` and lowers the hole barrier (to the
            // valence edge) by `s`. The hole view therefore takes the offsets
            // with the sign reversed, under the reversed dielectric voltage.
            // [textbook]: S. M. Sze and K. K. Ng, *Physics of Semiconductor
            // Devices*, 3rd ed. (Wiley, 2007), chapter 4.
            let flip = |p: Parameter| {
                Parameter::try_new(-p.value(), unit::ENERGY, p.source(), None)
                    .map_err(|_| ConductionError::InvalidAffinityOffset(-p.value()))
            };
            let hole_offsets = ElectrodeOffsets::new(flip(e.at_origin())?, flip(e.at_far_end())?)?;
            let sol = solve_stack_uncharged(&self.geometry, -self.profile_voltage(v_c)?)?;
            return Ok(Some((
                dt,
                PotentialProfile::with_electrodes(&views, &sol, &hole_offsets)?,
            )));
        }
        let sol = solve_stack_uncharged(&self.geometry, -v_c)?;
        Ok(Some((dt, PotentialProfile::new(&views, &sol)?)))
    }

    /// The hole problem at stack voltage `v_c` solved once for both of its
    /// readers: the profile, the side of its source and the unsigned
    /// tunnelling current density in A/m²; `None` without [`Self::with_holes`].
    ///
    /// The hole source is the contact of lower electron chemical potential,
    /// `z = L` for `v_c < 0`: fixed by the terminal voltage, not by the sign
    /// of the profile's drive parameter (issue #520). One definition of the
    /// source and its supply contacts, so the injected hole flux is always
    /// the flux behind the reported current.
    ///
    /// # Errors
    ///
    /// As [`Self::hole_problem`] and [`Self::supply_contacts`], and any
    /// tunnelling model error, unchanged.
    fn hole_solution(&self, v_c: f64) -> Result<Option<HoleSolution>, StackError> {
        let Some((dt, profile)) = self.hole_problem(v_c)? else {
            return Ok(None);
        };
        let source_at_far_end = v_c < 0.0;
        let contacts = self
            .supply_contacts(source_at_far_end, v_c, true)?
            .unwrap_or_default();
        let current_density =
            dt.current_density_from_side(&profile, self.temperature, source_at_far_end, &contacts)?;
        Ok(Some(HoleSolution {
            profile,
            source_at_far_end,
            current_density,
        }))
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

    /// The hole tunnelling current density at stack voltage `v_c`, in A/m²,
    /// of the defect-free background: positive for `v_c > 0` and negative for
    /// `v_c < 0` (the direction of the hole current, as for the electron
    /// current), exactly `0.0` at `v_c = 0` and without [`Self::with_holes`].
    ///
    /// # Errors
    ///
    /// [`StackError::InvalidVoltage`] for a non-finite `v_c`,
    /// [`ConductionError::MissingValenceBand`] for a layer without hole
    /// inputs, [`ConductionError::HolesWithSemiconductor`],
    /// [`ConductionError::HolesWithElectrodeOffsets`],
    /// [`ConductionError::HolesWithInterfaceSteps`], and any model
    /// error, unchanged.
    pub fn hole_current_density(&self, v_c: f64) -> Result<f64, StackError> {
        if !v_c.is_finite() {
            return Err(StackError::InvalidVoltage(v_c));
        }
        if v_c == 0.0 {
            return Ok(0.0);
        }
        let Some(holes) = self.hole_solution(v_c)? else {
            return Ok(0.0);
        };
        Ok(v_c.signum() * holes.current_density)
    }

    /// What the conduction solve delivers to a generation law at stack
    /// voltage `v_c` for `state`: the carrier flux injected at the cathode and
    /// the energy the carriers deliver at the anode-side interface of each
    /// layer (see [`Injection`]). `v_c = 0` gives zero flux and zero energies.
    ///
    /// # Errors
    ///
    /// [`StackError::InvalidVoltage`] for a non-finite `v_c`, an invalid
    /// state, and any model error, unchanged (see [`Self::at_stack_voltage`]).
    pub fn injection(&self, state: &StackState<'_>, v_c: f64) -> Result<Injection, StackError> {
        let point = self.at_stack_voltage(state, v_c)?;
        let n = self.layers.len();
        let mut inj = Injection {
            v_c,
            flux: 0.0,
            layer_energy: vec![0.0; n],
            layer_field: vec![0.0; n],
            current_density: 0.0,
            cathode_at_far_end: false,
            hole_flux: 0.0,
            hole_layer_energy: vec![0.0; n],
            ballistic_energy: vec![0.0; n],
        };
        if v_c == 0.0 {
            return Ok(inj);
        }
        let profile = self.profile(v_c)?;
        let q = ELEMENTARY_CHARGE.value();
        for (f, s) in inj.layer_field.iter_mut().zip(profile.segments()) {
            *f = s.slope() / q;
        }
        // No electron cathode (zero profile drive) leaves the electron
        // quantities at zero but not the holes, whose source is fixed by the
        // terminal voltage (issue #520).
        if let Some(cathode) = Cathode::of(&profile) {
            inj.cathode_at_far_end = cathode.at_far_end;
            let (nx, ny, _) = self.lattice.dims();
            let a0 = self.lattice.a0().value();
            let area = a0 * a0 * f64::from(nx) * f64::from(ny);
            inj.current_density = point.i_columns.abs() / area;
            inj.flux = point.i_columns.abs() / (q * area);
            // Referred to the band edge when the anode is the semiconductor:
            // `E_F,c - E_c` at its surface.
            let anode_edge = self.semiconductor.map_or(0.0, |g| {
                let anode_is_semiconductor = matches!(
                    (g.side, cathode.at_far_end),
                    (SemiconductorSide::AtOrigin, true) | (SemiconductorSide::AtFarEnd, false)
                );
                if anode_is_semiconductor {
                    g.electrode.conduction_band_above_fermi(self.temperature)
                } else {
                    0.0
                }
            });
            delivered_energies(&profile, &cathode, anode_edge, &mut inj.ballistic_energy);
            inj.layer_energy.clone_from(&inj.ballistic_energy);
            if let Some(loss) = &self.energy_loss {
                // Optical depth from the cathode to the anode-side interface of
                // layer `k`, the layer itself included.
                let depth = |j: usize| self.geometry[j].thickness / loss.loss_lengths[j].value();
                for (k, e) in inj.layer_energy.iter_mut().enumerate() {
                    let tau: f64 = if cathode.at_far_end {
                        (k..n).map(depth).sum()
                    } else {
                        (0..=k).map(depth).sum()
                    };
                    *e = loss.relax(inj.ballistic_energy[k], tau);
                }
            }
        }
        if let Some(holes) = self.hole_solution(v_c)? {
            inj.hole_flux = holes.current_density / ELEMENTARY_CHARGE.value();
            // One reference on both sides of the zero-profile-drive point:
            // the energy carried is measured on the profile's own scale, as
            // the signed separation of the electrodes' Fermi levels, clipped
            // at zero (`max(q(psi_s - V), 0)` for a metal receiver at the
            // origin with the semiconductor at the far end), as at the side
            // the profile's drive picks. A source that is the profile's anode
            // has a non-positive separation there, so the energies tend to
            // zero as the drive parameter does, from both sides. The previous
            // head applied the contact shifts on one side of `V*` only, which
            // jumped the reference by `q psi_s`. This is a profile-reference
            // separation, not the separation of the true contact chemical
            // potentials.
            let hole_source = Cathode::at_side(&holes.profile, holes.source_at_far_end);
            // Referred to the valence edge when the destination of the
            // holes is the semiconductor: `E_F - E_v` at its surface.
            let hole_anode_edge = self.semiconductor.map_or(0.0, |g| {
                let destination_is_semiconductor = matches!(
                    (g.side, hole_source.at_far_end),
                    (SemiconductorSide::AtOrigin, true) | (SemiconductorSide::AtFarEnd, false)
                );
                if destination_is_semiconductor {
                    g.electrode.fermi_above_valence_band(self.temperature)
                } else {
                    0.0
                }
            });
            delivered_energies(
                &holes.profile,
                &hole_source,
                hole_anode_edge,
                &mut inj.hole_layer_energy,
            );
        }
        Ok(inj)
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
            let j_clean = if prep.clean > 0 {
                self.column_density(&profile, &[], &contacts)?
            } else {
                0.0
            };
            // Parallel map into a Vec in column order, then a sequential sum:
            // bit-identical on any thread count.
            let per_column: Vec<Result<f64, ConductionError>> = prep
                .defective
                .par_iter()
                .map(|d| self.column_density(&profile, d, &contacts))
                .collect();
            #[allow(clippy::cast_precision_loss)]
            let mut sum = prep.clean as f64 * j_clean;
            for j in per_column {
                sum += j?;
            }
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

    /// Bisection on `f` built from [`Self::point`]. A model error inside `f`
    /// is stored (first one wins), `NaN` is handed to the root finder, and
    /// the stored error is returned instead of the generic
    /// [`RootError::NonFinite`].
    fn bisect_point<F>(&self, prep: &Prepared, f: F, lo: f64, hi: f64) -> Result<f64, StackError>
    where
        F: Fn(&IvPoint) -> f64,
    {
        let mut stored: Option<StackError> = None;
        let root = bisect_rel(
            |v_c| match self.point(prep, v_c) {
                Ok(p) => f(&p),
                Err(e) => {
                    stored.get_or_insert(e);
                    f64::NAN
                }
            },
            lo,
            hi,
            SOLVE_ABSOLUTE_FLOOR,
            SOLVE_RELATIVE_TOLERANCE,
            SOLVE_MAX_ITER,
        );
        if let Some(e) = stored {
            return Err(e);
        }
        root.map_err(StackError::Root)
    }

    /// The operating point of `state` under `drive` (module docs, "Drive
    /// modes and the solve").
    ///
    /// # Errors
    ///
    /// - [`StackError::InvalidVoltage`], [`StackError::InvalidCurrent`] or
    ///   [`StackError::InvalidVoltageBound`] for a non-finite drive or a bound
    ///   that is not finite and positive;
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
                let r_s = self.circuit.r_series.value();
                let v_c = if r_s == 0.0 || v == 0.0 {
                    v
                } else {
                    self.bisect_point(&prep, |p| p.v_c + r_s * p.i_total - v, 0.0, v)?
                };
                let mut p = self.point(&prep, v_c)?;
                let residual = (p.v_terminal - v).abs() / v.abs();
                if v != 0.0 && residual > RESIDUAL_TOLERANCE {
                    return Err(StackError::NoRoot { v_c, residual });
                }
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
                let bound = v_max.copysign(i_target);
                let at_bound = self.point(&prep, bound)?;
                if at_bound.i_total.abs() < i_target.abs() {
                    return Err(StackError::TargetUnreachable {
                        i_target,
                        i_at_bound: at_bound.i_total,
                    });
                }
                let v_c = self.bisect_point(&prep, |p| p.i_total - i_target, 0.0, bound)?;
                let p = self.point(&prep, v_c)?;
                let residual = (p.i_total - i_target).abs() / i_target.abs();
                if residual > RESIDUAL_TOLERANCE {
                    return Err(StackError::NoRoot { v_c, residual });
                }
                Ok(p)
            }
        }
    }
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

//! N-conductor field map: driven and floating conductors on the cell
//! lattice, and the generation rates under that bias set (milestone M3).
//!
//! [`super::field_map`] solves two electrodes. This module takes any number
//! of [`Conductor`]s, each a set of lattice cells and/or boundary planes,
//! each driven at its own potential or floating with a given net charge. The
//! cell field is the same cell-averaged `|E|` as the two-electrode map, on
//! the same lattice-aligned mesh (`docs/design/m3-fields.md`, decision (c)).
//!
//! # Method
//!
//! All solves go through the public API of `geode-fem`
//! (`geode_core::assembly::electrostatic`), taken by the pinned reference in
//! `CONTRIBUTING.md`. No solver is written here.
//!
//! 1. If any conductor floats: assemble with every conductor as a Dirichlet
//!    electrode and extract the `N x N` Maxwell capacitance matrix with
//!    `extract_capacitance` (`N` unit-potential solves). Solve
//!    `V_F = C_FF^-1 (Q_F - C_FD V_D)` ([`solve_floating_potentials`], whose
//!    module documents the physics and its textbook source).
//! 2. One forward solve with every conductor, the floating ones now at
//!    `V_F`, as Dirichlet electrodes. Cost: `N + 1` solves.
//! 3. The charge on every conductor is read back from the final solve as the
//!    reaction charge `sum over its nodes of (K phi)`, with the full
//!    stiffness `K` that `geode-fem` keeps for its energy method. Each
//!    floating conductor's charge must equal the requested `Q_F` to within
//!    [`CHARGE_TOLERANCE`]; this is the guard on the sign and index
//!    convention of step 1.
//!
//! There is no separate ground: every Dirichlet node belongs to a conductor,
//! and the side walls are natural boundaries (zero normal field). The
//! potential reference is therefore whatever the driven potentials say, and
//! the charges of all conductors sum to zero.
//!
//! # Units and the vacuum permittivity
//!
//! SI: lengths in m, potentials in V, charges in C (total per conductor,
//! not per area), capacitances in F, fields in V/m. `geode-fem` carries its
//! own vacuum permittivity, `EPS_0 = 8.8541878128e-12` F/m (the CODATA 2018
//! value), while [`crate::constants::VACUUM_PERMITTIVITY`] is CODATA 2022
//! (8.8541878188e-12 F/m). The capacitances and charges here therefore use
//! the 2018 value: a relative offset of `6.8e-10` against a formula written
//! with [`crate::fields::EPS0`]. Fields under driven conductors alone do not
//! depend on `eps0`; a charged floating conductor's potential does, through
//! `Q_F / C`.
//!
//! # Determinism
//!
//! The solves run on a one-thread rayon pool (the crate's shared
//! `fieldmap::deterministic` helper), so the map is bit-identical
//! whatever pool the caller runs it on. The sparse LU of `geode-core`
//! factorises on the current pool (faer's `rayon` feature is on in
//! `geode-core`'s manifest, default features or not), and it was measured
//! **not** bit-identical between 1 and 2 threads on a 12 x 12 x 4 lattice
//! at `refine = 2` (5625 nodes), for this map and for [`super::field_map`]
//! alike. `geode-core` is taken without its default features since #816,
//! which changes nothing here: that leaves the parallel factorisation on,
//! and the pool is what makes the solve serial ("Pin moved" in
//! `docs/design/m3-fields.md`). Parallel work belongs to the Monte Carlo
//! samples (`docs/architecture.md`, "Parallelism model"), not inside one
//! solve.
//!
//! # Rates
//!
//! [`MultiElectrodeMap::rates`] feeds the cell fields to a field-driven
//! [`GenerationRate`]. A voltage-driven law (for example the power law) is
//! refused: with more than two terminals there is no single stack voltage,
//! and choosing one per cell is a modelling decision left to the caller.
//!
//! # Example
//!
//! ```
//! use frenkel::fieldmap::conductors::{Conductor, Plane};
//! use frenkel::fieldmap::multi_electrode::{multi_electrode_map, MultiElectrodeSpec};
//! use frenkel::lattice::Lattice;
//! use frenkel::parameter::Parameter;
//!
//! let p = Parameter::assumed;
//! // 2 x 2 columns, 3 layers of 1 nm; layer 1 is a neutral floating plate.
//! let lattice = Lattice::from_parameters(p(1.0e-9, "m"), p(4.0e-18, "m^2"), p(3.0e-9, "m"))
//!     .unwrap();
//! let plate: Vec<u32> = (4..8).collect();
//! let conductors = vec![
//!     Conductor::driven("top", 1.0).with_plane(Plane::Top),
//!     Conductor::floating("plate", 0.0).with_cells(plate),
//!     Conductor::driven("bottom", 0.0).with_plane(Plane::Bottom),
//! ];
//! let map = multi_electrode_map(&MultiElectrodeSpec::new(lattice, vec![3.9; 3], conductors))
//!     .unwrap();
//! // Equal gaps and permittivities: the plate sits at V / 2.
//! assert!((map.potentials()[1] - 0.5).abs() < 1e-9);
//! ```

use std::fmt;

use geode_core::assembly::electrostatic::{
    assemble_electrostatic, extract_capacitance, recover_e_field, Electrode, ElectrostaticSystem,
};

use super::conductors::{
    solve_floating_potentials, Conductor, ConductorKind, FloatingSolveError, Plane, ResistiveTie,
    TieError,
};
use super::{
    check_mesh_size, deterministic, lattice_mesh, magnitude, CellFields, FieldMapError, LatticeMesh,
};
use crate::kinetics::{rates_from_drives, Drive, DriveKind, GenerationRate};
use crate::lattice::Lattice;

/// What to solve: the lattice, the permittivity of each layer, the mesh
/// refinement and the conductors.
#[derive(Debug, Clone, PartialEq)]
pub struct MultiElectrodeSpec {
    /// The cells. Cells named by a conductor are conductor; the rest are
    /// dielectric.
    pub lattice: Lattice,
    /// Relative permittivity of each layer, from layer 0 down; one entry
    /// per layer (conductor cells ignore theirs).
    pub eps_r: Vec<f64>,
    /// Mesh refinement: each cell edge is split into this many parts.
    pub refine: u32,
    /// The conductors. At least one must be driven.
    pub conductors: Vec<Conductor>,
}

impl MultiElectrodeSpec {
    /// A specification with `refine = 1`.
    #[must_use]
    pub fn new(lattice: Lattice, eps_r: Vec<f64>, conductors: Vec<Conductor>) -> Self {
        Self {
            lattice,
            eps_r,
            refine: 1,
            conductors,
        }
    }

    /// Sets the mesh refinement.
    #[must_use]
    pub fn with_refine(mut self, refine: u32) -> Self {
        self.refine = refine;
        self
    }
}

/// Why an N-conductor map or its rates could not be computed.
#[derive(Debug, Clone, PartialEq)]
pub enum MultiElectrodeError {
    /// An error shared with the two-electrode map (refinement, permittivity,
    /// size, solver, missing drive).
    Map(FieldMapError),
    /// A conductor names a cell outside the lattice.
    CellOutOfRange {
        /// Conductor index.
        conductor: usize,
        /// The cell index given.
        cell: u32,
    },
    /// A conductor has neither cells nor planes.
    EmptyConductor {
        /// Conductor index.
        conductor: usize,
    },
    /// A driven potential or floating charge is not finite.
    BadValue {
        /// Conductor index.
        conductor: usize,
    },
    /// Two conductors share a mesh node (they touch or overlap).
    ConductorsTouch {
        /// The lower conductor index.
        first: usize,
        /// The higher conductor index.
        second: usize,
    },
    /// A floating conductor touches no dielectric cell.
    NoCapacitivePath {
        /// Conductor index.
        conductor: usize,
    },
    /// The floating potentials could not be solved (no driven conductor, or
    /// a singular `C_FF`).
    Floating(FloatingSolveError),
    /// The charge read back from the final solve differs from the requested
    /// charge of a floating conductor by more than [`CHARGE_TOLERANCE`].
    ChargeMismatch {
        /// Conductor index.
        conductor: usize,
        /// Requested charge, C.
        requested: f64,
        /// Charge from the final solve, C.
        computed: f64,
    },
    /// A voltage-driven rate law was given; a multi-terminal map has no
    /// single stack voltage (module documentation).
    NoStackVoltage,
    /// The one-thread pool for the solves could not be built.
    ThreadPool(String),
    /// A tie response was asked of a conductor that is not floating.
    NotFloating {
        /// Conductor index.
        conductor: usize,
    },
    /// A tie response was asked for a drive that is not a driven conductor.
    NotDriven {
        /// Conductor index.
        conductor: usize,
    },
    /// A tie response needs exactly one floating conductor; with several, the
    /// others' potentials follow the tied one and the single-node network of
    /// [`ResistiveTie`] no longer applies.
    SeveralFloating,
    /// The tie network or its drive waveform is invalid.
    Tie(TieError),
}

impl fmt::Display for MultiElectrodeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Map(e) => e.fmt(f),
            Self::CellOutOfRange { conductor, cell } => {
                write!(f, "conductor {conductor} names cell {cell} outside the lattice")
            }
            Self::EmptyConductor { conductor } => {
                write!(f, "conductor {conductor} has no cells and no planes")
            }
            Self::BadValue { conductor } => {
                write!(f, "conductor {conductor} has a non-finite potential or charge")
            }
            Self::ConductorsTouch { first, second } => {
                write!(f, "conductors {first} and {second} touch")
            }
            Self::NoCapacitivePath { conductor } => {
                write!(f, "floating conductor {conductor} touches no dielectric")
            }
            Self::Floating(e) => e.fmt(f),
            Self::ChargeMismatch {
                conductor,
                requested,
                computed,
            } => write!(
                f,
                "floating conductor {conductor}: charge {computed} C from the solve, {requested} C requested"
            ),
            Self::ThreadPool(e) => write!(f, "could not build the solver thread pool: {e}"),
            Self::NotFloating { conductor } => write!(f, "conductor {conductor} is not floating"),
            Self::NotDriven { conductor } => write!(f, "conductor {conductor} is not driven"),
            Self::SeveralFloating => {
                write!(f, "a tie response needs exactly one floating conductor")
            }
            Self::Tie(e) => e.fmt(f),
            Self::NoStackVoltage => write!(
                f,
                "a multi-terminal map has no single stack voltage for a voltage-driven law"
            ),
        }
    }
}

impl std::error::Error for MultiElectrodeError {}

impl From<FieldMapError> for MultiElectrodeError {
    fn from(e: FieldMapError) -> Self {
        Self::Map(e)
    }
}

impl From<TieError> for MultiElectrodeError {
    fn from(e: TieError) -> Self {
        Self::Tie(e)
    }
}

impl From<FloatingSolveError> for MultiElectrodeError {
    fn from(e: FloatingSolveError) -> Self {
        Self::Floating(e)
    }
}

/// Relative tolerance of the floating-charge check (step 3 of the module
/// documentation), against `|Q_F| + sum_j |C_Fj V_j|`, the size of the terms
/// that cancel. The solves are direct (sparse LU), so the check passes at
/// rounding level on the meshes tested; `1e-8` leaves room for the
/// conditioning of larger meshes while still catching a wrong sign or index,
/// which is an error of order one.
pub const CHARGE_TOLERANCE: f64 = 1.0e-8;

/// A face of a lattice cell, named by the lattice-index step to the neighbour
/// across it: `NegZ` is toward layer `z - 1` (up), `PosZ` toward `z + 1`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Face {
    /// Neighbour at `x - 1`.
    NegX,
    /// Neighbour at `x + 1`.
    PosX,
    /// Neighbour at `y - 1`.
    NegY,
    /// Neighbour at `y + 1`.
    PosY,
    /// Neighbour at `z - 1`.
    NegZ,
    /// Neighbour at `z + 1`.
    PosZ,
}

const FACES: [Face; 6] = [
    Face::NegX,
    Face::PosX,
    Face::NegY,
    Face::PosY,
    Face::NegZ,
    Face::PosZ,
];

/// One gap around a floating conductor: the dielectric cells that share a
/// face with the conductor on one side.
///
/// Adjacency is by cell faces of the lattice (6-neighbourhood). A conductor
/// cell contributes its neighbour across each face that is a dielectric
/// cell; a covered boundary plane contributes the layer under
/// [`Plane::Top`] (face [`Face::PosZ`]) or over [`Plane::Bottom`] (face
/// [`Face::NegZ`]). Cells are grouped by the face they touch, so a plate in
/// the middle of a stack has a [`Face::NegZ`] gap (the layer above it, whose
/// cells lie at `z - 1`) and a [`Face::PosZ`] gap (the layer below).
#[derive(Debug, Clone, PartialEq)]
pub struct GapField {
    /// The conductor face the gap cells touch.
    pub face: Face,
    /// Number of dielectric cells in the gap.
    pub cells: usize,
    /// The largest cell-averaged `|E|` in the gap, V/m.
    pub peak_field: f64,
    /// The lattice index of the cell with the peak (the lowest index on a
    /// tie).
    pub peak_cell: u32,
}

/// What a floating conductor settled at: its potential, its row of the
/// capacitance matrix and the field in the gaps around it.
#[derive(Debug, Clone, PartialEq)]
pub struct FloatingReport {
    /// Conductor index, in specification order.
    pub conductor: usize,
    /// The conductor's name.
    pub name: String,
    /// The solved potential, V.
    pub potential: f64,
    /// The Maxwell entries `C_Fj` of its capacitance-matrix row to each
    /// driven conductor `j`, as `(j, F)`. Coupling entries are `<= 0`.
    pub capacitance_to_driven: Vec<(usize, f64)>,
    /// The gaps, in [`Face`] order; faces with no dielectric neighbour are
    /// absent.
    pub gaps: Vec<GapField>,
}

/// The solved map: per-cell fields, conductor potentials and charges.
#[derive(Debug, Clone, PartialEq)]
pub struct MultiElectrodeMap {
    conductors: Vec<Conductor>,
    cells: CellFields,
    potentials: Vec<f64>,
    charges: Vec<f64>,
    capacitance: Option<Vec<Vec<f64>>>,
    scales_linearly: bool,
}

impl MultiElectrodeMap {
    /// The lattice the cells belong to.
    #[must_use]
    pub const fn lattice(&self) -> &Lattice {
        self.cells.lattice()
    }

    /// Cell-averaged `|E|` in V/m of cell `index`, or `None` inside a
    /// conductor.
    ///
    /// # Panics
    ///
    /// Panics if `index` is not a cell of the lattice.
    #[must_use]
    pub fn get(&self, index: u32) -> Option<f64> {
        self.cells.get(index)
    }

    /// All cells, in lattice order.
    ///
    /// Passed to [`crate::integrator::Problem::with_fields`], the map is
    /// rescaled by the stress's field over time, which is exact only when
    /// [`Self::scales_linearly`] holds; check it first (see there).
    #[must_use]
    pub fn as_slice(&self) -> &[Option<f64>] {
        self.cells.as_slice()
    }

    /// Whether every cell field is proportional to one applied voltage:
    /// every floating conductor is uncharged (`Q_F = 0`) and at most one
    /// driven conductor is at a non-zero potential.
    ///
    /// The fields are linear in the driven potentials and the floating
    /// charges together, by superposition in the linear electrostatic
    /// problem: the field vector of cell `i` is
    /// `sum_j a_ij V_j + sum_F b_iF Q_F` over the driven `j` and floating
    /// `F` conductors (`|E|` is then cell-averaged). Scaling a single applied voltage `V` by `c`
    /// therefore scales every `E_i` by `c` only when no other term is
    /// present. A charged floating conductor makes `E_i` affine in `V`
    /// (`a_i V + b_i Q_F`), and a second driven potential that does not
    /// follow the stress (a fixed gate bias beside a ramped drain) does the
    /// same. [`crate::integrator::Problem::with_fields`] reads the map as the
    /// field at the stress's starting field and rescales it by `E(t) /
    /// E_ref`; when this returns `false` that is valid only while the stress
    /// stays at `E_ref`, and re-solving the map per time step is M4's.
    ///
    /// Conservative: a map whose several driven potentials are all meant to
    /// scale with the stress is reported `false`, since the map cannot know
    /// that; the caller who knows it may still pass the map.
    #[must_use]
    pub const fn scales_linearly(&self) -> bool {
        self.scales_linearly
    }

    /// The largest single-tetrahedron `|E|`, V/m; a diagnostic only (see
    /// [`CellFields::max_tet_field`]).
    #[must_use]
    pub const fn max_tet_field(&self) -> f64 {
        self.cells.max_tet_field()
    }

    /// The potential of each conductor, V, in specification order: the
    /// given value for a driven one, the solved one for a floating one.
    #[must_use]
    pub fn potentials(&self) -> &[f64] {
        &self.potentials
    }

    /// The net charge of each conductor from the final solve, C, in
    /// specification order.
    #[must_use]
    pub fn charges(&self) -> &[f64] {
        &self.charges
    }

    /// The Maxwell capacitance matrix, F, rows and columns in specification
    /// order. `None` when no conductor floats (it is not computed then).
    #[must_use]
    pub fn capacitance(&self) -> Option<&[Vec<f64>]> {
        self.capacitance.as_deref()
    }

    /// One [`FloatingReport`] per floating conductor, in specification order:
    /// potential, capacitance-matrix row to the driven conductors and the
    /// peak field in each surrounding gap ([`GapField`]). Empty when no
    /// conductor floats.
    #[must_use]
    pub fn floating_reports(&self) -> Vec<FloatingReport> {
        let Some(cap) = &self.capacitance else {
            return Vec::new();
        };
        let lattice = self.cells.lattice();
        let (nx, ny, nz) = lattice.dims();
        let mut reports = Vec::new();
        for (i, c) in self.conductors.iter().enumerate() {
            if !matches!(c.kind, ConductorKind::Floating { .. }) {
                continue;
            }
            let capacitance_to_driven = self
                .conductors
                .iter()
                .enumerate()
                .filter(|(_, d)| matches!(d.kind, ConductorKind::Driven { .. }))
                .map(|(j, _)| (j, cap[i][j]))
                .collect();
            // (face, dielectric cell) pairs, from the conductor's cells and
            // planes; cells sorted so the peak tie-break is deterministic.
            let mut touched: Vec<(Face, u32)> = Vec::new();
            let mut own = c.cells.clone();
            own.sort_unstable();
            own.dedup();
            for &cell in &own {
                let (x, y, z) = lattice.coords(cell);
                for face in FACES {
                    let nb = match face {
                        Face::NegX => x.checked_sub(1).map(|x| (x, y, z)),
                        Face::PosX => Some((x + 1, y, z)),
                        Face::NegY => y.checked_sub(1).map(|y| (x, y, z)),
                        Face::PosY => Some((x, y + 1, z)),
                        Face::NegZ => z.checked_sub(1).map(|z| (x, y, z)),
                        Face::PosZ => Some((x, y, z + 1)),
                    };
                    if let Some((x, y, z)) = nb {
                        if x < nx && y < ny && z < nz {
                            touched.push((face, lattice.index(x, y, z).expect("in range")));
                        }
                    }
                }
            }
            for plane in &c.planes {
                let (z, face) = match plane {
                    Plane::Top => (0, Face::PosZ),
                    Plane::Bottom => (nz - 1, Face::NegZ),
                };
                for y in 0..ny {
                    for x in 0..nx {
                        touched.push((face, lattice.index(x, y, z).expect("in range")));
                    }
                }
            }
            let mut gaps = Vec::new();
            for face in FACES {
                let mut gap: Option<GapField> = None;
                let mut cells: Vec<u32> = touched
                    .iter()
                    .filter(|(f, _)| *f == face)
                    .map(|&(_, cell)| cell)
                    .collect();
                cells.sort_unstable();
                cells.dedup();
                for cell in cells {
                    let Some(e) = self.cells.get(cell) else {
                        continue; // a conductor cell is not a gap
                    };
                    match &mut gap {
                        None => {
                            gap = Some(GapField {
                                face,
                                cells: 1,
                                peak_field: e,
                                peak_cell: cell,
                            });
                        }
                        Some(g) => {
                            g.cells += 1;
                            if e > g.peak_field {
                                g.peak_field = e;
                                g.peak_cell = cell;
                            }
                        }
                    }
                }
                gaps.extend(gap);
            }
            reports.push(FloatingReport {
                conductor: i,
                name: c.name.clone(),
                potential: self.potentials[i],
                capacitance_to_driven,
                gaps,
            });
        }
        reports
    }

    /// The potential at time `t` (s) of the one floating conductor, when it
    /// is tied to a fixed potential through `tie` (resistance and capacitance
    /// to ground), while the driven conductor `drive` follows `waveform`
    /// (`(time, V)` points joined by lines; see [`ResistiveTie::response`]).
    ///
    /// The field capacitances are those of this map's solve, so no field is
    /// re-solved in time: the geometry is fixed and the dielectrics are
    /// linear, and the transient is the lumped network of [`ResistiveTie`].
    /// The charge requested for the floating conductor in the specification
    /// plays no part (the tie sets the DC level). Other driven conductors
    /// are constants.
    ///
    /// # Errors
    ///
    /// [`MultiElectrodeError::NotFloating`] if `conductor` is not the
    /// floating conductor, [`MultiElectrodeError::SeveralFloating`] if more
    /// than one floats, [`MultiElectrodeError::NotDriven`] if `drive` is not
    /// driven, and [`MultiElectrodeError::Tie`] for a bad network, waveform
    /// or time.
    pub fn tie_response(
        &self,
        conductor: usize,
        tie: &ResistiveTie,
        drive: usize,
        waveform: &[(f64, f64)],
        t: f64,
    ) -> Result<f64, MultiElectrodeError> {
        let kind = |i: usize| self.conductors.get(i).map(|c| c.kind);
        if !matches!(kind(conductor), Some(ConductorKind::Floating { .. })) {
            return Err(MultiElectrodeError::NotFloating { conductor });
        }
        if self
            .conductors
            .iter()
            .filter(|c| matches!(c.kind, ConductorKind::Floating { .. }))
            .count()
            > 1
        {
            return Err(MultiElectrodeError::SeveralFloating);
        }
        if !matches!(kind(drive), Some(ConductorKind::Driven { .. })) {
            return Err(MultiElectrodeError::NotDriven { conductor: drive });
        }
        let cap = self
            .capacitance
            .as_ref()
            .expect("a floating conductor implies a capacitance matrix");
        Ok(tie.response(
            cap[conductor][conductor],
            cap[conductor][drive],
            waveform,
            t,
        )?)
    }

    /// One [`Drive`] per cell at `temperature` (K), carrying the cell field.
    /// `None` for a conductor cell.
    #[must_use]
    pub fn drives(&self, temperature: f64) -> Vec<Option<Drive>> {
        self.cells.drives(temperature)
    }

    /// The generation rate of each cell, 1/s, `None` for a conductor cell.
    ///
    /// # Errors
    ///
    /// [`MultiElectrodeError::NoStackVoltage`] for a law that reads a
    /// voltage; [`FieldMapError::MissingDrive`] (wrapped) for a law that
    /// needs a current density.
    pub fn rates(
        &self,
        law: &dyn GenerationRate,
        temperature: f64,
    ) -> Result<Vec<Option<f64>>, MultiElectrodeError> {
        let kind = law.drive_kind();
        if matches!(kind, DriveKind::Voltage | DriveKind::VoltageAndCurrent) {
            return Err(MultiElectrodeError::NoStackVoltage);
        }
        rates_from_drives(law, &self.drives(temperature)).map_err(|m| FieldMapError::from(m).into())
    }
}

fn validate(spec: &MultiElectrodeSpec) -> Result<(), MultiElectrodeError> {
    if spec.refine == 0 {
        return Err(FieldMapError::ZeroRefine.into());
    }
    check_mesh_size(&spec.lattice, spec.refine)?;
    let layers = spec.lattice.dims().2;
    if spec.eps_r.len() != layers as usize {
        return Err(FieldMapError::PermittivityCount {
            got: spec.eps_r.len(),
            layers,
        }
        .into());
    }
    if let Some(&bad) = spec.eps_r.iter().find(|e| !(e.is_finite() && **e > 0.0)) {
        return Err(FieldMapError::BadPermittivity(bad).into());
    }
    let cells = spec.lattice.cell_count();
    for (i, c) in spec.conductors.iter().enumerate() {
        if c.cells.is_empty() && c.planes.is_empty() {
            return Err(MultiElectrodeError::EmptyConductor { conductor: i });
        }
        if let Some(&cell) = c.cells.iter().find(|&&cell| cell >= cells) {
            return Err(MultiElectrodeError::CellOutOfRange { conductor: i, cell });
        }
        let value = match c.kind {
            ConductorKind::Driven { potential } => potential,
            ConductorKind::Floating { charge } => charge,
        };
        if !value.is_finite() {
            return Err(MultiElectrodeError::BadValue { conductor: i });
        }
    }
    Ok(())
}

/// The sorted node set of each conductor, and the conductor owning each
/// mesh node (`None` for a free node).
type ConductorNodes = (Vec<Vec<u32>>, Vec<Option<usize>>);

/// The sorted node set of each conductor, and the owner of each node.
fn conductor_nodes(
    spec: &MultiElectrodeSpec,
    mesh: &LatticeMesh,
) -> Result<ConductorNodes, MultiElectrodeError> {
    let mut owner: Vec<Option<usize>> = vec![None; mesh.mesh.nodes.len()];
    let mut sets = Vec::with_capacity(spec.conductors.len());
    for (i, c) in spec.conductors.iter().enumerate() {
        let mut nodes: Vec<u32> = Vec::new();
        for &cell in &c.cells {
            nodes.extend(mesh.cell_nodes(cell));
        }
        for plane in &c.planes {
            nodes.extend(mesh.plane(match plane {
                Plane::Top => 0,
                Plane::Bottom => mesh.fine[2],
            }));
        }
        nodes.sort_unstable();
        nodes.dedup();
        for &n in &nodes {
            match owner[n as usize] {
                Some(first) => {
                    return Err(MultiElectrodeError::ConductorsTouch { first, second: i });
                }
                None => owner[n as usize] = Some(i),
            }
        }
        sets.push(nodes);
    }
    Ok((sets, owner))
}

/// The net charge on each conductor: `sum over its nodes of (K phi)`, with
/// the full stiffness `K` (SI, so the result is in C).
fn reaction_charges(
    system: &ElectrostaticSystem,
    phi: &[f64],
    owner: &[Option<usize>],
    n: usize,
) -> Vec<f64> {
    let k = system.k_full.as_ref();
    let (col_ptr, row_idx, val) = (k.col_ptr(), k.row_idx(), k.val());
    let mut q = vec![0.0; n];
    for (j, &phi_j) in phi.iter().enumerate() {
        for p in col_ptr[j]..col_ptr[j + 1] {
            if let Some(c) = owner[row_idx[p]] {
                q[c] += val[p] * phi_j;
            }
        }
    }
    q
}

/// Solves the N-conductor problem and returns the cell-averaged field, the
/// potential and the charge of every conductor.
///
/// # Errors
///
/// A [`MultiElectrodeError`] for an invalid specification, a floating
/// conductor with no capacitive path, a solver failure, or a failed charge
/// check.
///
/// # Panics
///
/// Does not panic for a specification that passes validation; it panics only
/// if the solver breaks its own contract on field or potential length.
pub fn multi_electrode_map(
    spec: &MultiElectrodeSpec,
) -> Result<MultiElectrodeMap, MultiElectrodeError> {
    validate(spec)?;
    // One-thread pool (module documentation, "Determinism").
    deterministic(|| solve(spec)).map_err(|e| MultiElectrodeError::ThreadPool(e.to_string()))?
}

/// [`multi_electrode_map`] after validation, on the current pool.
fn solve(spec: &MultiElectrodeSpec) -> Result<MultiElectrodeMap, MultiElectrodeError> {
    let lattice = spec.lattice;
    let n = spec.conductors.len();

    let mut conductor_cell = vec![false; lattice.cell_count() as usize];
    for c in &spec.conductors {
        for &cell in &c.cells {
            conductor_cell[cell as usize] = true;
        }
    }
    let (nx, ny, _) = lattice.dims();
    let (nx, ny) = (nx as usize, ny as usize);
    let mesh = lattice_mesh(&lattice, spec.refine, |x, y, z| {
        !conductor_cell[x + nx * (y + ny * z)]
    });
    // Permittivity of each tetrahedron, cell by cell as `field_map` does.
    let mut eps_tet: Vec<f64> = Vec::with_capacity(mesh.mesh.n_tets());
    for (c, start) in mesh.cell_start.iter().enumerate() {
        if start.is_some() {
            eps_tet.extend(std::iter::repeat_n(
                spec.eps_r[c / (nx * ny)],
                mesh.per_cell,
            ));
        }
    }
    let (node_sets, owner) = conductor_nodes(spec, &mesh)?;

    // A floating conductor must touch at least one dielectric tetrahedron.
    let mut touches = vec![false; n];
    for tet in &mesh.mesh.tets {
        for &v in tet {
            if let Some(c) = owner[v as usize] {
                touches[c] = true;
            }
        }
    }
    for (i, c) in spec.conductors.iter().enumerate() {
        if matches!(c.kind, ConductorKind::Floating { .. }) && !touches[i] {
            return Err(MultiElectrodeError::NoCapacitivePath { conductor: i });
        }
    }

    let kinds: Vec<ConductorKind> = spec.conductors.iter().map(|c| c.kind).collect();
    if !kinds
        .iter()
        .any(|k| matches!(k, ConductorKind::Driven { .. }))
    {
        return Err(FloatingSolveError::NoDriven.into());
    }
    let electrodes = |potentials: &[f64]| -> Vec<Electrode> {
        spec.conductors
            .iter()
            .zip(&node_sets)
            .zip(potentials)
            .map(|((c, nodes), &v)| Electrode {
                name: c.name.clone(),
                nodes: nodes.clone(),
                voltage: v,
            })
            .collect()
    };
    let rho = vec![0.0; mesh.mesh.n_tets()];
    let solver = |e| MultiElectrodeError::Map(FieldMapError::Solver(e));

    // Step 1: floating potentials from the Maxwell matrix.
    let any_floating = kinds
        .iter()
        .any(|k| matches!(k, ConductorKind::Floating { .. }));
    let (potentials, capacitance) = if any_floating {
        let unit = electrodes(&vec![0.0; n]);
        let system =
            assemble_electrostatic(&mesh.mesh, &eps_tet, &rho, &unit, &[]).map_err(solver)?;
        let cap =
            extract_capacitance(&system, &mesh.mesh, &eps_tet, &unit, &[], &[]).map_err(solver)?;
        let v = solve_floating_potentials(&cap.c, &kinds)?;
        (v, Some(cap.c))
    } else {
        let v = kinds
            .iter()
            .map(|k| match k {
                ConductorKind::Driven { potential } => *potential,
                ConductorKind::Floating { .. } => unreachable!("no floating conductor"),
            })
            .collect();
        (v, None)
    };

    // Step 2: the forward solve with every conductor pinned.
    let system = assemble_electrostatic(&mesh.mesh, &eps_tet, &rho, &electrodes(&potentials), &[])
        .map_err(solver)?;
    let phi = system.solve().map_err(solver)?;

    // Step 3: the charge check on every floating conductor.
    let charges = reaction_charges(&system, &phi, &owner, n);
    if let Some(c) = &capacitance {
        for (i, kind) in kinds.iter().enumerate() {
            if let ConductorKind::Floating { charge } = *kind {
                let scale: f64 = charge.abs()
                    + c[i]
                        .iter()
                        .zip(&potentials)
                        .map(|(cij, vj)| (cij * vj).abs())
                        .sum::<f64>();
                if (charges[i] - charge).abs() > CHARGE_TOLERANCE * scale {
                    return Err(MultiElectrodeError::ChargeMismatch {
                        conductor: i,
                        requested: charge,
                        computed: charges[i],
                    });
                }
            }
        }
    }

    let scales_linearly = kinds.iter().all(|k| match *k {
        ConductorKind::Floating { charge } => charge == 0.0,
        ConductorKind::Driven { .. } => true,
    }) && kinds
        .iter()
        .filter(|k| matches!(**k, ConductorKind::Driven { potential } if potential != 0.0))
        .count()
        <= 1;

    let e = recover_e_field(&mesh.mesh, &phi);
    let max_tet_field = e.iter().map(magnitude).fold(0.0, f64::max);
    let fields = mesh.cell_mean_magnitude(&e);
    Ok(MultiElectrodeMap {
        conductors: spec.conductors.clone(),
        cells: CellFields {
            lattice,
            // Never read: `MultiElectrodeMap` offers no voltage-carrying
            // drive (a multi-terminal map has no single stack voltage).
            voltage: 0.0,
            fields,
            max_tet_field,
        },
        potentials,
        charges,
        capacitance,
        scales_linearly,
    })
}

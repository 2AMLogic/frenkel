//! Two-electrode field map on the cell lattice, and its coupling to the
//! generation rate (milestone M3).
//!
//! The dielectric fills the cells of a [`Lattice`]. The bottom electrode is
//! the plane under the last layer, held at 0 V. The top electrode is the plane
//! over layer 0, held at the applied voltage, except where a per-column
//! [`FieldMapSpec::recess`] lowers it: the cells above the lowered surface are
//! conductor and carry no field. A recess is a step in the top electrode, the
//! geometry of trial 3 in `docs/design/m3-fields.md`. The side walls are
//! natural boundaries (zero normal field), so cells within about one gap of a
//! wall are affected by them.
//!
//! # Method
//!
//! The Poisson problem `-div(eps0 eps_r grad phi) = 0` is solved with the
//! P1 finite-element assembly and sparse solve of the sibling engine
//! `geode-fem` (`geode_core::assembly::electrostatic`), taken by the pinned
//! reference in the Tier A table of `CONTRIBUTING.md`. No solver is written
//! here. The mesh is built here, aligned with the lattice: each lattice cell
//! is `refine^3` equal hexahedra, each split into six tetrahedra along the
//! main diagonal (the conforming Kuhn split of the design note, "Reproducing
//! the trials"). A cell therefore holds whole tetrahedra of equal volume.
//!
//! # Cell averages
//!
//! `geode-fem` returns one constant field per tetrahedron. The value a cell
//! reports is the plain mean of the field **magnitude** `|E|` over the
//! tetrahedra of that cell. That is the scalar the rate laws read
//! ([`Drive::field`]). It is a modelling choice: the mean of `|E|` and the
//! magnitude of the mean vector differ near a corner. It is never a point
//! value, because the field at a convex conductor corner is singular
//! (`|E| ~ r^(-1/3)`, Jackson, *Classical Electrodynamics*, 3rd ed., section
//! 2.11, unchecked) and a point value would depend on the mesh. The mean over
//! a cell stays finite and converges under refinement.
//!
//! # Units
//!
//! SI throughout: lengths in m, voltage in V, field in V/m. The solver
//! carries the vacuum permittivity itself.
//!
//! # Example
//!
//! ```
//! use frenkel::fieldmap::{FieldMapSpec, field_map};
//! use frenkel::lattice::Lattice;
//! use frenkel::parameter::{Parameter, Source};
//!
//! let p = |v, u| Parameter::new(v, u, Source::Assumed, None);
//! let lattice = Lattice::from_parameters(p(1.0e-9, "m"), p(9.0e-18, "m^2"), p(2.0e-9, "m"))
//!     .unwrap();
//! let map = field_map(&FieldMapSpec::new(lattice, vec![3.9, 3.9], 1.0)).unwrap();
//! // A parallel plate: V / gap = 1 V / 2 nm = 5e8 V/m in every cell.
//! let e = map.get(0).unwrap();
//! assert!((e - 5.0e8).abs() < 1e-6 * 5.0e8);
//! ```

use std::fmt;

use geode_core::assembly::electrostatic::{
    assemble_electrostatic, recover_e_field, Electrode, ElectrostaticError,
};
use geode_core::mesh::TetMesh;

use crate::kinetics::{Drive, GenerationRate, MissingDrive};
use crate::lattice::Lattice;

/// What to solve: the lattice, the permittivity of each layer, the applied
/// voltage and the shape of the top electrode.
#[derive(Debug, Clone, PartialEq)]
pub struct FieldMapSpec {
    /// The cells that hold the dielectric. Layer 0 touches the top electrode.
    pub lattice: Lattice,
    /// Relative permittivity of each layer, from layer 0 down; its length
    /// must equal the number of layers.
    pub eps_r: Vec<f64>,
    /// Voltage of the top electrode relative to the bottom one, V.
    pub voltage: f64,
    /// Mesh refinement: each cell edge is split into this many parts. At
    /// least 1.
    pub refine: u32,
    /// Per-column recess of the top electrode, in layers, indexed
    /// `x + nx * y`. The cells of layers `0..recess` in that column are
    /// conductor. `None` is a flat top electrode.
    pub recess: Option<Vec<u32>>,
}

impl FieldMapSpec {
    /// A flat top electrode, `refine = 1`.
    #[must_use]
    pub fn new(lattice: Lattice, eps_r: Vec<f64>, voltage: f64) -> Self {
        Self {
            lattice,
            eps_r,
            voltage,
            refine: 1,
            recess: None,
        }
    }

    /// Sets the mesh refinement.
    #[must_use]
    pub fn with_refine(mut self, refine: u32) -> Self {
        self.refine = refine;
        self
    }

    /// Sets the per-column recess of the top electrode (see
    /// [`FieldMapSpec::recess`]).
    #[must_use]
    pub fn with_recess(mut self, recess: Vec<u32>) -> Self {
        self.recess = Some(recess);
        self
    }
}

/// Why a field map or its rates could not be computed.
#[derive(Debug, Clone, PartialEq)]
pub enum FieldMapError {
    /// `refine` is zero.
    ZeroRefine,
    /// `eps_r` does not have one entry per layer.
    PermittivityCount {
        /// Entries given.
        got: usize,
        /// Layers in the lattice.
        layers: u32,
    },
    /// A relative permittivity is not finite and positive.
    BadPermittivity(f64),
    /// The voltage is not finite.
    BadVoltage(f64),
    /// `recess` does not have one entry per lateral column.
    RecessCount {
        /// Entries given.
        got: usize,
        /// Columns in the lattice, `nx * ny`.
        columns: usize,
    },
    /// The mask leaves no dielectric cell between the electrodes in some
    /// column (a recess of every layer).
    NoDielectric {
        /// The column, `x + nx * y`.
        column: usize,
    },
    /// The mesh would exceed the node or element index range.
    TooLarge,
    /// The field solver refused the problem.
    Solver(ElectrostaticError),
    /// The one-thread rayon pool the solve runs on could not be built.
    ThreadPool(String),
    /// The rate law needs a drive entry the map does not supply.
    MissingDrive(MissingDrive),
}

impl fmt::Display for FieldMapError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ZeroRefine => write!(f, "mesh refinement must be at least 1"),
            Self::PermittivityCount { got, layers } => {
                write!(f, "{got} permittivities for {layers} layers")
            }
            Self::BadPermittivity(v) => {
                write!(
                    f,
                    "relative permittivity must be finite and positive, got {v}"
                )
            }
            Self::BadVoltage(v) => write!(f, "voltage must be finite, got {v}"),
            Self::RecessCount { got, columns } => {
                write!(f, "{got} recess entries for {columns} columns")
            }
            Self::NoDielectric { column } => {
                write!(
                    f,
                    "column {column} has no dielectric cell left under the recess"
                )
            }
            Self::TooLarge => write!(f, "mesh exceeds the index range of the field solver"),
            Self::Solver(e) => write!(f, "field solver: {e}"),
            Self::ThreadPool(e) => write!(f, "solver thread pool: {e}"),
            Self::MissingDrive(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for FieldMapError {}

impl From<MissingDrive> for FieldMapError {
    fn from(e: MissingDrive) -> Self {
        Self::MissingDrive(e)
    }
}

/// The field of every cell, indexed like the lattice (`x + nx (y + ny z)`).
#[derive(Debug, Clone, PartialEq)]
pub struct CellFields {
    lattice: Lattice,
    voltage: f64,
    fields: Vec<Option<f64>>,
    max_tet_field: f64,
}

impl CellFields {
    /// The lattice the cells belong to.
    #[must_use]
    pub const fn lattice(&self) -> &Lattice {
        &self.lattice
    }

    /// Cell-averaged `|E|` in V/m of cell `index`, or `None` inside a
    /// conductor.
    ///
    /// # Panics
    ///
    /// Panics if `index` is not a cell of the lattice.
    #[must_use]
    pub fn get(&self, index: u32) -> Option<f64> {
        self.fields[index as usize]
    }

    /// The largest `|E|` over single tetrahedra, V/m. A diagnostic only: near
    /// a convex conductor corner it grows without bound under refinement, so
    /// it is never fed to a rate law (module documentation).
    #[must_use]
    pub const fn max_tet_field(&self) -> f64 {
        self.max_tet_field
    }

    /// All cells, in lattice order.
    #[must_use]
    pub fn as_slice(&self) -> &[Option<f64>] {
        &self.fields
    }

    /// One [`Drive`] per cell at `temperature` (K), carrying the cell field.
    /// `None` for a conductor cell.
    #[must_use]
    pub fn drives(&self, temperature: f64) -> Vec<Option<Drive>> {
        self.fields
            .iter()
            .map(|f| f.map(|e| Drive::new(temperature).with_field(e)))
            .collect()
    }

    /// As [`CellFields::drives`], and each drive also carries the applied
    /// voltage.
    #[must_use]
    pub fn drives_with_voltage(&self, temperature: f64) -> Vec<Option<Drive>> {
        self.fields
            .iter()
            .map(|f| {
                f.map(|e| {
                    Drive::new(temperature)
                        .with_field(e)
                        .with_voltage(self.voltage)
                })
            })
            .collect()
    }

    /// The generation rate of each cell, 1/s, `None` for a conductor cell.
    ///
    /// The integrator that consumes the rates is M2's; this stops at the
    /// per-cell rates.
    ///
    /// # Errors
    ///
    /// [`FieldMapError::MissingDrive`] if the law's
    /// [`GenerationRate::drive_kind`] needs an entry the map does not
    /// supply (a current density, or a voltage for a field-only map).
    pub fn rates(
        &self,
        law: &dyn GenerationRate,
        temperature: f64,
    ) -> Result<Vec<Option<f64>>, FieldMapError> {
        let drives = self.drives_with_voltage(temperature);
        if let Some(first) = drives.iter().flatten().next() {
            law.drive_kind().check(first)?;
        }
        Ok(drives
            .iter()
            .map(|d| d.as_ref().map(|d| law.rate(d)))
            .collect())
    }
}

/// Six tetrahedra of a hexahedron: the six axis orders of a path from corner
/// `000` to corner `111` (Kuhn split, conforming).
const AXIS_ORDERS: [[usize; 3]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];

fn validate(spec: &FieldMapSpec) -> Result<(), FieldMapError> {
    let (nx, ny, nz) = spec.lattice.dims();
    if spec.refine == 0 {
        return Err(FieldMapError::ZeroRefine);
    }
    if spec.eps_r.len() != nz as usize {
        return Err(FieldMapError::PermittivityCount {
            got: spec.eps_r.len(),
            layers: nz,
        });
    }
    if let Some(&bad) = spec.eps_r.iter().find(|e| !(e.is_finite() && **e > 0.0)) {
        return Err(FieldMapError::BadPermittivity(bad));
    }
    if !spec.voltage.is_finite() {
        return Err(FieldMapError::BadVoltage(spec.voltage));
    }
    if let Some(recess) = &spec.recess {
        let columns = nx as usize * ny as usize;
        if recess.len() != columns {
            return Err(FieldMapError::RecessCount {
                got: recess.len(),
                columns,
            });
        }
        if let Some(column) = recess.iter().position(|&r| r >= nz) {
            return Err(FieldMapError::NoDielectric { column });
        }
    }
    // Node and tetrahedron counts must fit the solver's u32 indices.
    let m = u64::from(spec.refine);
    let nodes = (u64::from(nx) * m + 1) * (u64::from(ny) * m + 1) * (u64::from(nz) * m + 1);
    let tets = 6 * u64::from(nx) * u64::from(ny) * u64::from(nz) * m * m * m;
    if nodes > u64::from(u32::MAX) || tets > u64::from(u32::MAX) {
        return Err(FieldMapError::TooLarge);
    }
    Ok(())
}

/// Solves the two-electrode problem and returns the cell-averaged field.
///
/// # Errors
///
/// A [`FieldMapError`] for an invalid specification or a solver failure.
///
/// # Panics
///
/// Does not panic for any specification that passes validation; it panics
/// only if the solver breaks its own contract on field length.
pub fn field_map(spec: &FieldMapSpec) -> Result<CellFields, FieldMapError> {
    validate(spec)?;
    let lattice = spec.lattice;
    let (nx, ny, nz) = lattice.dims();
    let (nx, ny, nz) = (nx as usize, ny as usize, nz as usize);
    let m = spec.refine as usize;
    let h = lattice.a0().value() / m as f64;
    let (fx, fy, fz) = (nx * m, ny * m, nz * m);
    let node = |i: usize, j: usize, k: usize| -> u32 {
        // Within u32 by `validate`.
        #[allow(clippy::cast_possible_truncation)]
        let n = (i + (fx + 1) * (j + (fy + 1) * k)) as u32;
        n
    };
    let recess_of = |x: usize, y: usize| -> usize {
        spec.recess.as_ref().map_or(0, |r| r[x + nx * y] as usize)
    };

    let mut nodes = Vec::with_capacity((fx + 1) * (fy + 1) * (fz + 1));
    for k in 0..=fz {
        for j in 0..=fy {
            for i in 0..=fx {
                nodes.push([i as f64 * h, j as f64 * h, k as f64 * h]);
            }
        }
    }

    // Tetrahedra of the dielectric cells only, cell by cell in lattice order,
    // so the tetrahedra of one cell are contiguous.
    let per_cell = 6 * m * m * m;
    let mut tets: Vec<[u32; 4]> = Vec::new();
    let mut eps_tet: Vec<f64> = Vec::new();
    let mut cell_start: Vec<Option<usize>> = vec![None; nx * ny * nz];
    for z in 0..nz {
        for y in 0..ny {
            for x in 0..nx {
                if z < recess_of(x, y) {
                    continue;
                }
                cell_start[x + nx * (y + ny * z)] = Some(tets.len());
                for sk in 0..m {
                    for sj in 0..m {
                        for si in 0..m {
                            let o = [x * m + si, y * m + sj, z * m + sk];
                            for order in AXIS_ORDERS {
                                let mut c = o;
                                let mut tet = [node(c[0], c[1], c[2]); 4];
                                for (n, axis) in order.iter().enumerate() {
                                    c[*axis] += 1;
                                    tet[n + 1] = node(c[0], c[1], c[2]);
                                }
                                tets.push(tet);
                                eps_tet.push(spec.eps_r[z]);
                            }
                        }
                    }
                }
            }
        }
    }

    // Top electrode: every node on or inside the conductor, i.e. at or above
    // the lowered surface of any adjacent fine column. Bottom: the last plane.
    let mut top = Vec::new();
    for j in 0..=fy {
        for i in 0..=fx {
            let mut depth = 0;
            for cj in [j.checked_sub(1), (j < fy).then_some(j)]
                .into_iter()
                .flatten()
            {
                for ci in [i.checked_sub(1), (i < fx).then_some(i)]
                    .into_iter()
                    .flatten()
                {
                    depth = depth.max(recess_of(ci / m, cj / m) * m);
                }
            }
            for k in 0..=depth {
                top.push(node(i, j, k));
            }
        }
    }
    let mut bottom = Vec::with_capacity((fx + 1) * (fy + 1));
    for j in 0..=fy {
        for i in 0..=fx {
            bottom.push(node(i, j, fz));
        }
    }

    let mesh = TetMesh {
        nodes,
        tets,
        physical_groups: std::collections::BTreeMap::new(),
    };
    let rho = vec![0.0; mesh.n_tets()];
    let electrodes = [Electrode {
        name: "top".to_owned(),
        nodes: top,
        voltage: spec.voltage,
    }];
    // Assembly, solve and recovery run on a one-thread pool of their own, so
    // the map does not depend on the caller's pool: faer's parallel sparse LU
    // (`geode-core`'s default `faer-parallel` feature) is not bit-reproducible
    // across thread counts on larger meshes (docs/design/m3-fields.md, (b)).
    let e = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .map_err(|err| FieldMapError::ThreadPool(err.to_string()))?
        .install(|| {
            let system = assemble_electrostatic(&mesh, &eps_tet, &rho, &electrodes, &bottom)
                .map_err(FieldMapError::Solver)?;
            let phi = system.solve().map_err(FieldMapError::Solver)?;
            Ok::<_, FieldMapError>(recover_e_field(&mesh, &phi))
        })?;

    let magnitude = |v: &[f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    let max_tet_field = e.iter().map(magnitude).fold(0.0, f64::max);
    let fields = cell_start
        .iter()
        .map(|start| {
            start.map(|s| {
                let sum: f64 = e[s..s + per_cell].iter().map(magnitude).sum();
                sum / per_cell as f64
            })
        })
        .collect();
    Ok(CellFields {
        lattice,
        voltage: spec.voltage,
        fields,
        max_tet_field,
    })
}

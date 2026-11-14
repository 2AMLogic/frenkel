//! Steady current flow through a dielectric that holds a finite-conductivity
//! region: a broken path that is no longer an ideal conductor (milestone M3,
//! issue #58).
//!
//! The design note is `docs/design/m3-conducting-path.md`. It gives the
//! formulation and settles when a finite channel conductivity changes the
//! answer at all. It also gives the analytic references the tests use and the
//! measured range of usable conductivity ratios.
//!
//! # Model
//!
//! Every cell of the [`Lattice`] carries a conductivity `sigma` (S/m), given
//! per cell by the caller. The cells of a broken path take the channel value
//! and the intact dielectric takes a small leak value. Between the two plane
//! electrodes of [`crate::fieldmap`] (top at `voltage`, bottom at 0 V, natural
//! side walls), the steady state satisfies charge conservation and Ohm's law,
//!
//! ```text
//! div J = 0,   J = sigma E,   E = -grad phi   =>   div(sigma grad phi) = 0,
//! ```
//!
//! with `phi` and the normal current `sigma dphi/dn` continuous across every
//! jump in `sigma`. This is the textbook steady-conduction problem, derived in
//! the design note (**\[textbook\]**). In steady state the field depends only on
//! the conductivities. The permittivity sets only the free charge that builds
//! up on the interfaces, and that charge is not computed here.
//!
//! A channel attached to one electrode carries current only through the
//! leaky dielectric around it. Its voltage drop, and so its tip field,
//! therefore depends on the ratio `sigma_channel / sigma_dielectric`. As that
//! ratio grows, the solution tends to the equipotential extension of the
//! electrode, which is the recess geometry of
//! [`crate::fieldmap::FieldMapSpec::recess`].
//!
//! # Method
//!
//! `div(sigma grad phi) = 0` is the same self-adjoint operator as the
//! electrostatic one, with `sigma` per tetrahedron where `eps_r` goes. It is
//! assembled and solved by `geode_core::assembly::electrostatic` on the
//! lattice-aligned mesh that [`crate::fieldmap`] builds. No solver and no
//! second mesh are written here. `geode-fem` uses the same route for its own
//! conduction solve (`assembly/current_path.rs` at the pinned commit). The
//! solver is handed `sigma / max(sigma)`. The solution does not depend on a
//! common scale of the coefficient.
//!
//! The current into each electrode is the Galerkin (weak) terminal current:
//! the sum, over the electrode's nodes, of the residual
//! `r_i = sum_t sigma_t integral_t grad(lambda_i) . grad(phi)` of the
//! assembled operator. The element integral is `geode_core`'s
//! `tet_p1_local`, the routine the assembly itself uses. The free-node
//! residuals vanish, so the currents into the two electrodes sum to zero up
//! to round-off.
//!
//! # Outputs
//!
//! - [`ConductingSolution::potential`]: cell-mean potential (exact volume
//!   mean of the P1 field). A path is a list of cells, and its tip is the
//!   cell the caller calls the tip ([`ConductingSolution::path_potentials`]).
//! - [`ConductingSolution::node_potential`]: the potential at a node of the
//!   fine mesh.
//! - [`ConductingSolution::field`]: cell-mean `|E|`, the same average as
//!   [`CellFields`]. [`ConductingSolution::dielectric_fields`] marks the
//!   channel cells as conductor and feeds `GenerationRate` through
//!   [`CellFields::rates`].
//! - [`ConductingSolution::current_into`]: net current into each electrode.
//!
//! # Units
//!
//! SI: lengths in m, voltage in V, conductivity in S/m, field in V/m, current
//! in A.
//!
//! # Example
//!
//! ```
//! use frenkel::fieldmap::conducting::{conducting_map, ConductingSpec, Terminal};
//! use frenkel::lattice::Lattice;
//! use frenkel::parameter::Parameter;
//!
//! let p = Parameter::assumed;
//! let lattice = Lattice::from_parameters(p(1.0e-9, "m"), p(1.0e-18, "m^2"), p(2.0e-9, "m"))
//!     .unwrap();
//! // One column of two cells, both at 1 S/m: a resistor of 2 nm / (1 S/m * 1 nm^2).
//! let sol = conducting_map(&ConductingSpec::new(lattice, vec![1.0, 1.0], 1.0)).unwrap();
//! let r = 2.0e-9 / 1.0e-18;
//! assert!((sol.current_into(Terminal::Bottom) - 1.0 / r).abs() < 1e-9 / r);
//! assert!((sol.potential(0) - 0.75).abs() < 1e-12);
//! ```

use std::fmt;

use geode_core::assembly::electrostatic::{
    assemble_electrostatic, recover_e_field, tet_p1_local, Electrode,
};

use super::{check_mesh_size, lattice_mesh, magnitude, CellFields, FieldMapError};
use crate::lattice::Lattice;

/// What to solve: the lattice, the conductivity of every cell, the applied
/// voltage and the mesh refinement.
#[derive(Debug, Clone, PartialEq)]
pub struct ConductingSpec {
    /// The cells. Layer 0 touches the top electrode.
    pub lattice: Lattice,
    /// Conductivity of each cell in S/m, indexed like the lattice
    /// (`x + nx (y + ny z)`). Every entry must be finite and positive.
    /// The dielectric leak conductivity is an input here like the channel
    /// value. frenkel supplies no default for either.
    pub sigma: Vec<f64>,
    /// Voltage of the top electrode relative to the bottom one, V.
    pub voltage: f64,
    /// Mesh refinement: each cell edge is split into this many parts. At
    /// least 1.
    pub refine: u32,
}

impl ConductingSpec {
    /// `refine = 1`.
    #[must_use]
    pub const fn new(lattice: Lattice, sigma: Vec<f64>, voltage: f64) -> Self {
        Self {
            lattice,
            sigma,
            voltage,
            refine: 1,
        }
    }

    /// Sets the mesh refinement.
    #[must_use]
    pub const fn with_refine(mut self, refine: u32) -> Self {
        self.refine = refine;
        self
    }
}

/// Why a conducting-path solve could not be done.
#[derive(Debug, Clone, PartialEq)]
pub enum ConductingError {
    /// `sigma` does not have one entry per cell.
    ConductivityCount {
        /// Entries given.
        got: usize,
        /// Cells in the lattice.
        cells: usize,
    },
    /// A conductivity is not finite and positive. A zero entry would leave
    /// part of the domain undetermined, which is why the design note keeps a
    /// leak conductivity in the dielectric.
    BadConductivity {
        /// The cell.
        index: usize,
        /// The value given.
        value: f64,
    },
    /// The shared field-map checks (refinement, voltage, mesh size) or the
    /// solver failed.
    FieldMap(FieldMapError),
}

impl fmt::Display for ConductingError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ConductivityCount { got, cells } => {
                write!(f, "{got} conductivities for {cells} cells")
            }
            Self::BadConductivity { index, value } => write!(
                f,
                "conductivity of cell {index} must be finite and positive, got {value}"
            ),
            Self::FieldMap(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for ConductingError {}

impl From<FieldMapError> for ConductingError {
    fn from(e: FieldMapError) -> Self {
        Self::FieldMap(e)
    }
}

/// One of the two plane electrodes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Terminal {
    /// The electrode over layer 0, at the applied voltage.
    Top,
    /// The electrode under the last layer, at 0 V.
    Bottom,
}

/// The solved potential, field and electrode currents.
#[derive(Debug, Clone, PartialEq)]
pub struct ConductingSolution {
    lattice: Lattice,
    voltage: f64,
    sigma: Vec<f64>,
    fine: [usize; 3],
    phi: Vec<f64>,
    potentials: Vec<f64>,
    fields: Vec<f64>,
    max_tet_field: f64,
    current_top: f64,
    current_bottom: f64,
}

impl ConductingSolution {
    /// The lattice the cells belong to.
    #[must_use]
    pub const fn lattice(&self) -> &Lattice {
        &self.lattice
    }

    /// Volume-mean potential of cell `index`, V.
    ///
    /// # Panics
    ///
    /// Panics if `index` is not a cell of the lattice.
    #[must_use]
    pub fn potential(&self, index: u32) -> f64 {
        self.potentials[index as usize]
    }

    /// The cell-mean potentials of a path given as a list of cells, in the
    /// order given. The last entry is the potential at the path's tip.
    ///
    /// # Panics
    ///
    /// Panics if an index is not a cell of the lattice.
    #[must_use]
    pub fn path_potentials(&self, path: &[u32]) -> Vec<f64> {
        path.iter().map(|&i| self.potential(i)).collect()
    }

    /// Potential at fine-mesh node `(i, j, k)`, V, or `None` outside the
    /// mesh. A node of the fine mesh sits at `(i, j, k) * a0 / refine`, and
    /// `k = 0` is the top electrode.
    #[must_use]
    pub fn node_potential(&self, i: usize, j: usize, k: usize) -> Option<f64> {
        let [fx, fy, fz] = self.fine;
        (i <= fx && j <= fy && k <= fz).then(|| self.phi[i + (fx + 1) * (j + (fy + 1) * k)])
    }

    /// Cell-averaged `|E|` of cell `index`, V/m: the plain mean over its
    /// tetrahedra, as in [`CellFields`]. Inside a channel this is the
    /// ohmic drop per length, `|J| / sigma`.
    ///
    /// # Panics
    ///
    /// Panics if `index` is not a cell of the lattice.
    #[must_use]
    pub fn field(&self, index: u32) -> f64 {
        self.fields[index as usize]
    }

    /// All cell-averaged `|E|`, in lattice order.
    #[must_use]
    pub fn fields(&self) -> &[f64] {
        &self.fields
    }

    /// The largest `|E|` over single tetrahedra, V/m. A diagnostic only, as
    /// [`CellFields::max_tet_field`].
    #[must_use]
    pub const fn max_tet_field(&self) -> f64 {
        self.max_tet_field
    }

    /// Net current into `terminal` from the cells, A: the Galerkin terminal
    /// current (module documentation). For a positive voltage the bottom
    /// electrode receives a positive current and the top one an equal
    /// negative one.
    #[must_use]
    pub const fn current_into(&self, terminal: Terminal) -> f64 {
        match terminal {
            Terminal::Top => self.current_top,
            Terminal::Bottom => self.current_bottom,
        }
    }

    /// The fields as a [`CellFields`] in which every cell with
    /// `sigma >= channel_sigma` counts as conductor (`None`), so the
    /// `GenerationRate` coupling of [`CellFields::rates`] sees the
    /// dielectric cells only. The applied voltage is carried over.
    #[must_use]
    pub fn dielectric_fields(&self, channel_sigma: f64) -> CellFields {
        let fields = self
            .fields
            .iter()
            .zip(&self.sigma)
            .map(|(&e, &s)| (s < channel_sigma).then_some(e))
            .collect();
        CellFields {
            lattice: self.lattice,
            voltage: self.voltage,
            fields,
            max_tet_field: self.max_tet_field,
        }
    }
}

fn validate(spec: &ConductingSpec) -> Result<(), ConductingError> {
    if spec.refine == 0 {
        return Err(FieldMapError::ZeroRefine.into());
    }
    if !spec.voltage.is_finite() {
        return Err(FieldMapError::BadVoltage(spec.voltage).into());
    }
    let cells = spec.lattice.cell_count() as usize;
    if spec.sigma.len() != cells {
        return Err(ConductingError::ConductivityCount {
            got: spec.sigma.len(),
            cells,
        });
    }
    if let Some((index, &value)) = spec
        .sigma
        .iter()
        .enumerate()
        .find(|(_, s)| !(s.is_finite() && **s > 0.0))
    {
        return Err(ConductingError::BadConductivity { index, value });
    }
    check_mesh_size(&spec.lattice, spec.refine)?;
    Ok(())
}

/// Solves `div(sigma grad phi) = 0` between the two plane electrodes and
/// returns the potential, the cell fields and the electrode currents.
///
/// # Errors
///
/// A [`ConductingError`] for an invalid specification or a solver failure.
///
/// # Panics
///
/// Does not panic for a specification that passes validation; it panics
/// only if the solver breaks its own contract on output length.
pub fn conducting_map(spec: &ConductingSpec) -> Result<ConductingSolution, ConductingError> {
    validate(spec)?;
    let lattice = spec.lattice;
    let lm = lattice_mesh(&lattice, spec.refine, |_, _, _| true);
    let mesh = &lm.mesh;
    let fz = lm.fine[2];

    // Conductivity per tetrahedron, scaled to at most 1. Every cell is kept,
    // so cell `c` owns tetrahedra `c * per_cell ..`.
    let scale = spec.sigma.iter().copied().fold(0.0, f64::max);
    let mut sigma_tet = Vec::with_capacity(mesh.n_tets());
    for &s in &spec.sigma {
        sigma_tet.extend(std::iter::repeat_n(s / scale, lm.per_cell));
    }

    let top = lm.plane(0);
    let bottom = lm.plane(fz);
    let rho = vec![0.0; mesh.n_tets()];
    let electrodes = [Electrode {
        name: "top".to_owned(),
        nodes: top.clone(),
        voltage: spec.voltage,
    }];
    let system = assemble_electrostatic(mesh, &sigma_tet, &rho, &electrodes, &bottom)
        .map_err(FieldMapError::Solver)?;
    let phi = system.solve().map_err(FieldMapError::Solver)?;
    let e = recover_e_field(mesh, &phi);

    // Galerkin residual of every node, in the scaled conductivity (serial,
    // fixed order, so the sum is the same at any thread count).
    //
    // This re-applies the element operator rather than reading
    // `ElectrostaticSystem::k_full`, which carries the same operator up to
    // `eps0` and which `multi_electrode::reaction_charges` does read. The
    // difference is deliberate, not an oversight: at an electrode the channel
    // touches the terminal current is cancellation-limited, and summing
    // element by element keeps digits the scaled-matrix read loses (measured,
    // the two disagree by order unity at a conductivity ratio of `1e16`).
    // The measurement and its caveats are in
    // `docs/design/m3-conducting-path.md`, "Usable ratio range".
    let mut residual = vec![0.0; mesh.n_nodes()];
    for (tet, &s) in mesh.tets.iter().zip(&sigma_tet) {
        let coords = tet.map(|n| mesh.nodes[n as usize]);
        let (k_local, _, _) = tet_p1_local(&coords);
        for p in 0..4 {
            let flux: f64 = (0..4).map(|q| k_local[p][q] * phi[tet[q] as usize]).sum();
            residual[tet[p] as usize] += s * flux;
        }
    }
    // The residual summed over an electrode is the current leaving it into
    // the cells; the current into it is minus that.
    let into = |nodes: &[u32]| -> f64 {
        -scale * nodes.iter().map(|&n| residual[n as usize]).sum::<f64>()
    };
    let current_top = into(&top);
    let current_bottom = into(&bottom);

    let potentials = (0..lattice.cell_count() as usize)
        .map(|c| {
            let s = c * lm.per_cell;
            let sum: f64 = mesh.tets[s..s + lm.per_cell]
                .iter()
                .map(|t| t.iter().map(|&n| phi[n as usize]).sum::<f64>() / 4.0)
                .sum();
            sum / lm.per_cell as f64
        })
        .collect();
    let fields = lm.cell_mean_magnitude(&e).into_iter().flatten().collect();
    let max_tet_field = e.iter().map(magnitude).fold(0.0, f64::max);
    Ok(ConductingSolution {
        lattice,
        voltage: spec.voltage,
        sigma: spec.sigma.clone(),
        fine: lm.fine,
        phi,
        potentials,
        fields,
        max_tet_field,
        current_top,
        current_bottom,
    })
}

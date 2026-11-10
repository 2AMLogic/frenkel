//! A starting defect population (M1 start state).
//!
//! A film is not defect-free when the stress begins: processing leaves a
//! population of defects, and the cell-based percolation model
//! ([`crate::percolation`]) can start from it. [`InitialDefects`] states that
//! population as one of three inputs, each with a [`DefectKind`]:
//!
//! - [`InitialDefects::uniform`]: a volume density `n0` (m^-3), the same in
//!   every cell;
//! - [`InitialDefects::by_layer`]: one density per lattice layer, a depth
//!   profile piecewise constant over the layers `k = 0 .. nz` (layer 0 touches
//!   the top electrode, layer `nz - 1` the bottom one, [`Lattice`]);
//! - [`InitialDefects::cells`]: an explicit list of defective cells, the
//!   per-cell map (a cluster, a map read from a transport or process model).
//!
//! # Resolution
//!
//! [`InitialDefects::resolve`] turns the input into the sorted list of
//! defective cells of one sample. A density `n` gives each cell the
//! probability `p = n a0^3` (`a0` the cell size), and the cell is defective if
//! one uniform variate `u < p`. Cells are independent, so the number of
//! seeded cells is binomial `(N, p)` for the `N` cells of a uniform lattice.
//! The variate of cell `c` is the first draw of
//! `rng::stream(derived_seed(seed), sample, c)`. The key has no purpose field
//! ([`crate::rng`], "Keying"), so the seed is mixed with a fixed tag
//! ([`derived_seed`]): the draw never shares a stream with
//! [`crate::percolation::DefectOrder`] or the integrator's variates, and no
//! new generator is introduced. The draw is a pure function of
//! `(seed, sample, cell)`, so it does not depend on the thread count.
//!
//! A density of exactly zero draws nothing, and an empty map seeds nothing,
//! so the run is then the same code path with the same defect set as one
//! without this input (tested to be bit-identical).
//!
//! The density is a model input, `assumed` unless the caller cites a
//! measurement. It carries no unit conversion beyond `n a0^3`.
//!
//! # What the seeded cells do
//!
//! [`Problem::with_initial_defects`](crate::integrator::Problem::with_initial_defects)
//! adds the resolved cells to the [`Detector`](crate::percolation::Detector)
//! before the first event. They count toward the connected-path test and are
//! left out of the generation order, so no seeded cell generates again. If
//! the seeded cells already connect the electrodes, the sample breaks down at
//! `t = 0` (density 1 is the extreme case).
//!
//! The conduction side takes the same cells: [`crate::conduction::stack`]'s
//! `cell_column_defect` maps a slice of cells (the seeded cells, followed by
//! the generated ones) to the defects of the trap-assisted channel, so the
//! pre-breakdown current includes the initial defects with no second
//! pathway. With no seeded cells the slice is the same as without this
//! input, hence the same current.
//!
//! # Analytic shift
//!
//! Seed each of `N` cells independently with probability `p`, then add the
//! remaining cells in uniformly random order. Given `m` seeded cells, the
//! seeded set is a uniform random `m`-subset, and every further defect
//! extends it by a uniformly random vacant cell, so the set after `j` more
//! defects is a uniform random `(m + j)`-subset. A uniform `s`-subset
//! is what the unseeded model has after `s` defects. So the **total** defect
//! count at breakdown, seeded plus generated, has the distribution of the
//! unseeded breakdown count `k`, apart from the samples that break down at
//! `t = 0` because `m` already percolates. The generated count is therefore
//! `k - m`, and its mean is lower by `E[m] = p N` (when `p N` is small against
//! `k`, so that the truncation is negligible):
//!
//! ```text
//! E[generated at breakdown] = E[k] - p N .
//! ```
//!
//! For one layer the first defect breaks down, so the fraction of samples
//! that break down at `t = 0` is exactly `1 - (1 - p)^N`. Both statements are
//! tested (`crates/frenkel/tests/initial_defects.rs`) with their tolerance,
//! four standard errors.

use std::fmt;

use crate::lattice::Lattice;
use crate::rng::{mix64, stream, uniform};

/// The kind of a seeded defect. In this slice every kind counts the same
/// toward the percolation path and the trap-assisted current; the kind is
/// carried so that charge-dependent effects (design note
/// `docs/design/m9-trapped-charge.md`) can act on it without a new input.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DefectKind {
    /// A neutral trap.
    NeutralTrap,
    /// A trap holding charge.
    TrappedCharge,
}

/// The population of an [`InitialDefects`] input.
#[derive(Debug, Clone, PartialEq)]
enum Population {
    Uniform(f64),
    ByLayer(Vec<f64>),
    Cells(Vec<u32>),
}

/// Why an initial-defect input was refused.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum InitialDefectsError {
    /// A density (m^-3) is not finite and non-negative.
    BadDensity {
        /// The layer, or `None` for a uniform density.
        layer: Option<usize>,
        /// The value.
        value: f64,
    },
    /// A density gives a per-cell probability `n a0^3` above 1.
    DensityAboveOne {
        /// The layer, or `None` for a uniform density.
        layer: Option<usize>,
        /// The density, m^-3.
        value: f64,
        /// The per-cell probability `n a0^3`.
        per_cell: f64,
    },
    /// The depth profile does not have one density per layer.
    LayerCount {
        /// Layers of the lattice.
        expected: usize,
        /// Densities given.
        found: usize,
    },
    /// A mapped cell is not a cell of the lattice.
    CellOutsideLattice {
        /// The cell index.
        cell: u32,
        /// Cells in the lattice.
        cells: u32,
    },
    /// A mapped cell is listed twice.
    DuplicateCell(u32),
}

impl fmt::Display for InitialDefectsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let place = |layer: &Option<usize>| match layer {
            Some(l) => format!("layer {l}"),
            None => "the uniform density".to_string(),
        };
        match self {
            Self::BadDensity { layer, value } => write!(
                f,
                "initial defect density {value} m^-3 of {} is not finite and non-negative",
                place(layer)
            ),
            Self::DensityAboveOne {
                layer,
                value,
                per_cell,
            } => write!(
                f,
                "initial defect density {value} m^-3 of {} is {per_cell} defects per cell, above 1",
                place(layer)
            ),
            Self::LayerCount { expected, found } => {
                write!(f, "{found} layer densities for {expected} layers")
            }
            Self::CellOutsideLattice { cell, cells } => {
                write!(
                    f,
                    "initial defect cell {cell} is outside the {cells}-cell lattice"
                )
            }
            Self::DuplicateCell(cell) => write!(f, "initial defect cell {cell} is listed twice"),
        }
    }
}

impl std::error::Error for InitialDefectsError {}

/// The seed of the initial-defect draws: a mix of the run seed and a fixed
/// domain tag, so that it never keys the same stream as
/// [`crate::percolation::DefectOrder`] or the integrator.
#[must_use]
pub const fn derived_seed(seed: u64) -> u64 {
    mix64(seed ^ 0x494E_4954_4445_4643)
}

/// An initial defect population. See the module documentation.
///
/// ```
/// use frenkel::initial_defects::{DefectKind, InitialDefects};
///
/// // A density of 0 seeds nothing; an empty map seeds nothing.
/// assert!(InitialDefects::uniform(DefectKind::NeutralTrap, 0.0).is_empty());
/// assert!(InitialDefects::cells(DefectKind::NeutralTrap, vec![]).is_empty());
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct InitialDefects {
    kind: DefectKind,
    population: Population,
}

impl InitialDefects {
    /// The same density `density` (m^-3) in every cell.
    #[must_use]
    pub const fn uniform(kind: DefectKind, density: f64) -> Self {
        Self {
            kind,
            population: Population::Uniform(density),
        }
    }

    /// One density (m^-3) per lattice layer, from layer 0 (top electrode) to
    /// layer `nz - 1` (bottom electrode).
    #[must_use]
    pub const fn by_layer(kind: DefectKind, densities: Vec<f64>) -> Self {
        Self {
            kind,
            population: Population::ByLayer(densities),
        }
    }

    /// An explicit set of defective cells (lattice indices, any order).
    #[must_use]
    pub const fn cells(kind: DefectKind, cells: Vec<u32>) -> Self {
        Self {
            kind,
            population: Population::Cells(cells),
        }
    }

    /// The defect kind.
    #[must_use]
    pub const fn kind(&self) -> DefectKind {
        self.kind
    }

    /// True if the input seeds no cell for any lattice: a zero density
    /// (or all-zero profile) or an empty map.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        match &self.population {
            Population::Uniform(d) => *d == 0.0,
            Population::ByLayer(v) => v.iter().all(|&d| d == 0.0),
            Population::Cells(c) => c.is_empty(),
        }
    }

    /// Checks the input against `lattice`.
    ///
    /// # Errors
    ///
    /// [`InitialDefectsError`] for a density that is not finite and
    /// non-negative or exceeds one defect per cell, a profile of the wrong
    /// length, a cell outside the lattice, or a repeated cell.
    pub fn validate(&self, lattice: &Lattice) -> Result<(), InitialDefectsError> {
        let a3 = lattice.a0().value().powi(3);
        let check = |layer: Option<usize>, density: f64| {
            if !(density.is_finite() && density >= 0.0) {
                return Err(InitialDefectsError::BadDensity {
                    layer,
                    value: density,
                });
            }
            let per_cell = density * a3;
            if per_cell > 1.0 {
                return Err(InitialDefectsError::DensityAboveOne {
                    layer,
                    value: density,
                    per_cell,
                });
            }
            Ok(())
        };
        match &self.population {
            Population::Uniform(d) => check(None, *d),
            Population::ByLayer(v) => {
                let expected = lattice.layers() as usize;
                if v.len() != expected {
                    return Err(InitialDefectsError::LayerCount {
                        expected,
                        found: v.len(),
                    });
                }
                v.iter()
                    .enumerate()
                    .try_for_each(|(k, &d)| check(Some(k), d))
            }
            Population::Cells(cells) => {
                let n = lattice.cell_count();
                let mut seen = cells.clone();
                if let Some(&cell) = cells.iter().find(|&&c| c >= n) {
                    return Err(InitialDefectsError::CellOutsideLattice { cell, cells: n });
                }
                seen.sort_unstable();
                match seen.windows(2).find(|w| w[0] == w[1]) {
                    Some(w) => Err(InitialDefectsError::DuplicateCell(w[0])),
                    None => Ok(()),
                }
            }
        }
    }

    /// The defective cells of `sample` in the run `seed`, ascending, after
    /// [`InitialDefects::validate`]. A pure function of `(seed, sample)`.
    ///
    /// # Errors
    ///
    /// The errors of [`InitialDefects::validate`].
    pub fn resolve(
        &self,
        lattice: &Lattice,
        seed: u64,
        sample: u32,
    ) -> Result<Vec<u32>, InitialDefectsError> {
        self.validate(lattice)?;
        let a3 = lattice.a0().value().powi(3);
        let draw = |per_cell: f64, cell: u32| {
            uniform(&mut stream(derived_seed(seed), sample, cell)) < per_cell
        };
        Ok(match &self.population {
            Population::Uniform(d) if *d == 0.0 => Vec::new(),
            Population::Uniform(d) => {
                let p = d * a3;
                (0..lattice.cell_count()).filter(|&c| draw(p, c)).collect()
            }
            Population::ByLayer(v) => {
                let (nx, ny, _) = lattice.dims();
                let per_layer = nx * ny;
                // The lattice index is `(z * ny + y) * nx + x`, so a layer is
                // a contiguous run of `nx ny` indices.
                let mut out = Vec::new();
                for (k, &d) in v.iter().enumerate() {
                    if d == 0.0 {
                        continue;
                    }
                    let p = d * a3;
                    let first = u32::try_from(k).expect("layers fit u32") * per_layer;
                    out.extend((first..first + per_layer).filter(|&c| draw(p, c)));
                }
                out
            }
            Population::Cells(c) => {
                let mut out = c.clone();
                out.sort_unstable();
                out
            }
        })
    }
}

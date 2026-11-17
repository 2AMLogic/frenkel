//! The cell-lattice stencil solver: the single owner of
//! `m u - div(c grad u) = s` on a regular grid of cubic cells.
//!
//! `docs/design/m7-growth.md` section 2 ("One owner") assigns every solve of
//! the operator `div(c grad u)` on the cell lattice to one stencil solver
//! with a per-cell coefficient and a pinned set: the growth loop's field
//! (`c = sigma` or `eps`), the steady heat field (`c = kappa`), and, through
//! the non-negative diagonal `m`, an implicit time step of the heat equation
//! (`docs/design/m5-thermal.md` section 3, "Option C revisited"). The solver
//! names no physical quantity, so each caller passes its own coefficient.
//!
//! # Discretisation
//!
//! Cell-centred finite volumes on cubic cells of edge `h` (S. V. Patankar,
//! *Numerical Heat Transfer and Fluid Flow* (Hemisphere, 1980), chapter 4
//! **\[textbook\]**). Integrating `-div(c grad u)` over a free cell `i` and
//! approximating each face flux by a two-point difference gives the 7-point
//! (3-D) stencil
//!
//! `sum_j (c_ij / h^2) (u_i - u_j) + m_i u_i = s_i`,
//!
//! the sum over the face neighbours `j` inside the grid. Dividing by the cell
//! volume `h^3` keeps every term per unit volume, so `s` is a volumetric
//! source (for heat, W/m^3) and `m` has the unit of `c / h^2`.
//!
//! - **Face coefficient.** Between two free cells it is the harmonic mean
//!   `c_ij = 2 c_i c_j / (c_i + c_j)`, which keeps the flux continuous across
//!   a jump in `c` at the face (Patankar 1980, chapter 4). Derivation: the
//!   two half-cells of length `h / 2` are resistances `h / (2 c_i)` and
//!   `h / (2 c_j)` in series, whose sum is `h / c_ij`.
//! - **Pinned cells** hold the value given to them (a Dirichlet value at the
//!   cell centre: an electrode, a grown path, a heat sink). The face to a
//!   pinned neighbour uses the free cell's coefficient over the whole centre
//!   distance `h`, so the coefficient passed for a pinned cell is not read.
//! - **Outer faces** of the grid carry no flux (homogeneous Neumann). A
//!   fixed value on the outside is expressed by pinning the outermost cells.
//!
//! # Solution
//!
//! With the pinned values moved to the right-hand side, the system on the
//! free cells is symmetric (the face coefficients are) and positive definite
//! when every connected set of free cells touches a pinned cell or has a
//! positive `m`. It is solved by conjugate gradients with a diagonal (Jacobi)
//! preconditioner (M. R. Hestenes and E. Stiefel, J. Res. Natl. Bur. Stand.
//! 49, 409 (1952), doi:10.6028/jres.049.044 **\[textbook\]**; the
//! preconditioned form as in Y. Saad, *Iterative Methods for Sparse Linear
//! Systems*, 2nd ed. (SIAM, 2003), chapter 9 **\[textbook\]**). Every
//! loop and every reduction runs sequentially in cell-index order, so the
//! result is bit-identical on any thread count. An initial guess warm-starts
//! the iteration, as the growth loop needs.
//!
//! Cells are numbered `index = x + nx (y + ny z)`, the numbering of the M1
//! cell lattice.
//!
//! # Floating conductor
//!
//! [`solve_floating`] holds one set of pinned cells at a common unknown
//! potential `V_F` fixed by its net charge, the lattice analogue of
//! `V_F = C_FF^-1 (Q_F - C_FD V_D)` of the field-map solve
//! (`crate::fieldmap::conductors`; one floating set, so `C_FF` is a scalar).
//! The operator is linear, so the solution is the superposition
//! `u = u0 + V_F w`: `u0` solves the problem with the floating cells at 0 and
//! the given sources and pins, `w` the homogeneous problem with every other
//! pin at 0 and the floating cells at 1. The charge of the set is the face
//! flux out of it, `Q(u) = sum c_j h (V_F - u_j)` over its faces to free
//! cells `j` (the face coefficient of a pinned neighbour is the free cell's,
//! as in the solve), so `Q(u) = Q(u0) + V_F Q(w)` and
//! `V_F = (Q_F - Q(u0)) / Q(w)`, with `Q(w) > 0` the self-capacitance of the
//! set in the units of `c h`. Multiplying by the permittivity gives coulombs
//! when `c = 1` is the relative weight of a uniform dielectric. Two
//! sequential solves, so the result is as deterministic as [`solve`].

use std::fmt;

/// Why a stencil solve was refused or failed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum StencilError {
    /// The grid has a zero dimension, more cells than `usize` holds, or a
    /// spacing that is not a positive finite number.
    InvalidGrid,
    /// An input slice does not have one entry per cell.
    LengthMismatch {
        /// Which input.
        name: &'static str,
        /// The number of cells.
        expected: usize,
        /// The slice length.
        found: usize,
    },
    /// An input entry is NaN or infinite.
    NotFinite {
        /// Which input.
        name: &'static str,
        /// The cell.
        cell: usize,
    },
    /// A coefficient of a free cell is not strictly positive.
    NotPositive {
        /// Which input.
        name: &'static str,
        /// The cell.
        cell: usize,
    },
    /// A diagonal shift entry is negative.
    Negative {
        /// Which input.
        name: &'static str,
        /// The cell.
        cell: usize,
    },
    /// No cell is pinned and no shift is positive, so the operator has the
    /// constants in its null space and the solution is not unique.
    Singular,
    /// A floating set is empty, names a cell outside the grid or a free cell,
    /// has no free face neighbour, or its net charge is not finite
    /// ([`solve_floating`]).
    InvalidFloating,
    /// The iteration stopped at the iteration limit above the tolerance.
    NotConverged {
        /// Iterations performed.
        iterations: usize,
        /// `|b - A u| / |b|` at the last iterate.
        relative_residual: f64,
    },
}

impl fmt::Display for StencilError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidGrid => f.write_str("grid dimensions and spacing must be positive"),
            Self::LengthMismatch {
                name,
                expected,
                found,
            } => write!(f, "{name} has {found} entries, the grid has {expected} cells"),
            Self::NotFinite { name, cell } => write!(f, "{name} at cell {cell} is not finite"),
            Self::NotPositive { name, cell } => {
                write!(f, "{name} at cell {cell} must be positive")
            }
            Self::Negative { name, cell } => write!(f, "{name} at cell {cell} is negative"),
            Self::Singular => f.write_str("no pinned cell and no positive shift: singular"),
            Self::InvalidFloating => f.write_str(
                "floating set must be non-empty pinned cells of the grid with a free neighbour, \
                 and its charge finite",
            ),
            Self::NotConverged {
                iterations,
                relative_residual,
            } => write!(
                f,
                "not converged after {iterations} iterations (relative residual {relative_residual:e})"
            ),
        }
    }
}

impl std::error::Error for StencilError {}

/// A regular grid of `nx * ny * nz` cubic cells of edge `h` (m).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Grid {
    nx: usize,
    ny: usize,
    nz: usize,
    h: f64,
}

impl Grid {
    /// A grid of `nx * ny * nz` cells of edge `h`.
    ///
    /// # Errors
    ///
    /// [`StencilError::InvalidGrid`] if a dimension is zero, the cell count
    /// overflows `usize`, or `h` is not a positive finite number.
    pub fn new(nx: usize, ny: usize, nz: usize, h: f64) -> Result<Self, StencilError> {
        let count = nx.checked_mul(ny).and_then(|n| n.checked_mul(nz));
        if count.is_none_or(|n| n == 0) || !(h.is_finite() && h > 0.0) {
            return Err(StencilError::InvalidGrid);
        }
        Ok(Self { nx, ny, nz, h })
    }

    /// The dimensions `(nx, ny, nz)`.
    #[must_use]
    pub const fn dims(&self) -> (usize, usize, usize) {
        (self.nx, self.ny, self.nz)
    }

    /// The cell edge `h` (m).
    #[must_use]
    pub const fn spacing(&self) -> f64 {
        self.h
    }

    /// The number of cells.
    #[must_use]
    pub const fn cell_count(&self) -> usize {
        self.nx * self.ny * self.nz
    }

    /// The index `x + nx (y + ny z)` of cell `(x, y, z)`, or `None` outside
    /// the grid.
    #[must_use]
    pub const fn index(&self, x: usize, y: usize, z: usize) -> Option<usize> {
        if x < self.nx && y < self.ny && z < self.nz {
            Some(x + self.nx * (y + self.ny * z))
        } else {
            None
        }
    }

    /// The coordinates `(x, y, z)` of cell `index`.
    ///
    /// # Panics
    ///
    /// Panics if `index` is not a cell of this grid.
    #[must_use]
    pub fn coords(&self, index: usize) -> (usize, usize, usize) {
        assert!(index < self.cell_count(), "cell {index} outside grid");
        let x = index % self.nx;
        let rest = index / self.nx;
        (x, rest % self.ny, rest / self.ny)
    }

    /// The face neighbours of `index` inside the grid, in the fixed order
    /// `-x, +x, -y, +y, -z, +z`.
    ///
    /// # Panics
    ///
    /// Panics if `index` is not a cell of this grid.
    pub fn neighbours(&self, index: usize) -> impl Iterator<Item = usize> {
        let (x, y, z) = self.coords(index);
        let (nx, ny, nz) = (self.nx, self.ny, self.nz);
        let plane = nx * ny;
        [
            (x > 0).then(|| index - 1),
            (x + 1 < nx).then(|| index + 1),
            (y > 0).then(|| index - nx),
            (y + 1 < ny).then(|| index + nx),
            (z > 0).then(|| index - plane),
            (z + 1 < nz).then(|| index + plane),
        ]
        .into_iter()
        .flatten()
    }
}

/// The inputs of one solve, one entry per cell of the grid.
#[derive(Debug, Clone, Copy)]
pub struct Problem<'a> {
    /// The coefficient `c` of each cell; positive and finite on free cells,
    /// not read on pinned cells.
    pub coefficient: &'a [f64],
    /// The non-negative diagonal `m` (unit of `c / h^2`), or `None` for
    /// zero everywhere. Not read on pinned cells.
    pub shift: Option<&'a [f64]>,
    /// The volumetric source `s`. Not read on pinned cells.
    pub source: &'a [f64],
    /// `Some(value)` for a pinned cell, `None` for a free one.
    pub pinned: &'a [Option<f64>],
}

/// Stopping rule of the iteration.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Settings {
    /// Stop when `|b - A u| <= tolerance |b|` (Euclidean norms over the free
    /// cells).
    pub tolerance: f64,
    /// Fail with [`StencilError::NotConverged`] after this many iterations.
    pub max_iterations: usize,
}

impl Default for Settings {
    /// `tolerance = 1e-12`, `max_iterations = 100_000`: numerical settings,
    /// not physics.
    fn default() -> Self {
        Self {
            tolerance: 1e-12,
            max_iterations: 100_000,
        }
    }
}

/// The result of a solve.
#[derive(Debug, Clone, PartialEq)]
pub struct Solution {
    /// `u` on every cell; pinned cells hold their pinned value.
    pub values: Vec<f64>,
    /// Iterations performed.
    pub iterations: usize,
    /// `|b - A u| / |b|` at the returned iterate (0 when `b = 0`).
    pub relative_residual: f64,
}

fn check_len(name: &'static str, expected: usize, found: usize) -> Result<(), StencilError> {
    if expected == found {
        Ok(())
    } else {
        Err(StencilError::LengthMismatch {
            name,
            expected,
            found,
        })
    }
}

fn finite(name: &'static str, cell: usize, x: f64) -> Result<f64, StencilError> {
    if x.is_finite() {
        Ok(x)
    } else {
        Err(StencilError::NotFinite { name, cell })
    }
}

/// The face coefficient between free cell `i` and neighbour `j`, divided by
/// `h^2`.
fn face(problem: &Problem<'_>, i: usize, j: usize, inv_h2: f64) -> f64 {
    let ci = problem.coefficient[i];
    let cij = if problem.pinned[j].is_some() {
        ci
    } else {
        let cj = problem.coefficient[j];
        2.0 * ci * cj / (ci + cj)
    };
    cij * inv_h2
}

/// `A u` on the free cells; entries of pinned cells are left at zero.
/// Pinned entries of `u` must be zero (their values live in `b`).
fn apply(grid: &Grid, problem: &Problem<'_>, diag: &[f64], u: &[f64], out: &mut [f64]) {
    let inv_h2 = 1.0 / (grid.h * grid.h);
    for i in 0..grid.cell_count() {
        if problem.pinned[i].is_some() {
            out[i] = 0.0;
            continue;
        }
        let mut acc = diag[i] * u[i];
        for j in grid.neighbours(i) {
            if problem.pinned[j].is_none() {
                acc -= face(problem, i, j, inv_h2) * u[j];
            }
        }
        out[i] = acc;
    }
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Solves `m u - div(c grad u) = s` on `grid` with the pinned cells held,
/// starting from `initial` (or zero) on the free cells.
///
/// See the module documentation for the discretisation, the boundary
/// conditions and the iteration. The result is a pure function of the inputs.
///
/// # Errors
///
/// [`StencilError::LengthMismatch`] if a slice (including `initial`) does not
/// have one entry per cell; [`StencilError::NotFinite`],
/// [`StencilError::NotPositive`] or [`StencilError::Negative`] for an invalid
/// entry; [`StencilError::Singular`] if no cell is pinned and no shift is
/// positive; [`StencilError::NotConverged`] at the iteration limit.
pub fn solve(
    grid: &Grid,
    problem: &Problem<'_>,
    initial: Option<&[f64]>,
    settings: Settings,
) -> Result<Solution, StencilError> {
    let n = grid.cell_count();
    check_len("coefficient", n, problem.coefficient.len())?;
    check_len("source", n, problem.source.len())?;
    check_len("pinned", n, problem.pinned.len())?;
    if let Some(m) = problem.shift {
        check_len("shift", n, m.len())?;
    }
    if let Some(u0) = initial {
        check_len("initial", n, u0.len())?;
    }

    let mut any_anchor = false;
    for i in 0..n {
        if let Some(v) = problem.pinned[i] {
            finite("pinned", i, v)?;
            any_anchor = true;
            continue;
        }
        let c = finite("coefficient", i, problem.coefficient[i])?;
        if c <= 0.0 {
            return Err(StencilError::NotPositive {
                name: "coefficient",
                cell: i,
            });
        }
        finite("source", i, problem.source[i])?;
        if let Some(m) = problem.shift {
            let mi = finite("shift", i, m[i])?;
            if mi < 0.0 {
                return Err(StencilError::Negative {
                    name: "shift",
                    cell: i,
                });
            }
            any_anchor |= mi > 0.0;
        }
        if let Some(u0) = initial {
            finite("initial", i, u0[i])?;
        }
    }
    if !any_anchor {
        return Err(StencilError::Singular);
    }

    // Diagonal and right-hand side, pinned values moved to b.
    let inv_h2 = 1.0 / (grid.h * grid.h);
    let mut diag = vec![0.0; n];
    let mut b = vec![0.0; n];
    for i in 0..n {
        if problem.pinned[i].is_some() {
            continue;
        }
        let mut d = problem.shift.map_or(0.0, |m| m[i]);
        let mut rhs = problem.source[i];
        for j in grid.neighbours(i) {
            let g = face(problem, i, j, inv_h2);
            d += g;
            if let Some(v) = problem.pinned[j] {
                rhs += g * v;
            }
        }
        diag[i] = d;
        b[i] = rhs;
    }

    let mut u = vec![0.0; n];
    if let Some(u0) = initial {
        for i in 0..n {
            if problem.pinned[i].is_none() {
                u[i] = u0[i];
            }
        }
    }
    let finish = |mut u: Vec<f64>, iterations: usize, relative_residual: f64| {
        for (ui, p) in u.iter_mut().zip(problem.pinned) {
            if let Some(v) = p {
                *ui = *v;
            }
        }
        Solution {
            values: u,
            iterations,
            relative_residual,
        }
    };

    let b_norm = dot(&b, &b).sqrt();
    if b_norm == 0.0 {
        // Positive definite with b = 0: the unique solution is zero.
        return Ok(finish(vec![0.0; n], 0, 0.0));
    }

    // Preconditioned conjugate gradients (Saad 2003, chapter 9).
    let mut r = vec![0.0; n];
    apply(grid, problem, &diag, &u, &mut r);
    for i in 0..n {
        r[i] = b[i] - r[i];
    }
    let precondition = |r: &[f64], z: &mut [f64]| {
        for i in 0..n {
            z[i] = if diag[i] > 0.0 { r[i] / diag[i] } else { 0.0 };
        }
    };
    let mut z = vec![0.0; n];
    precondition(&r, &mut z);
    let mut p = z.clone();
    let mut ap = vec![0.0; n];
    let mut rz = dot(&r, &z);
    let mut residual = dot(&r, &r).sqrt() / b_norm;
    let mut iterations = 0;
    while residual > settings.tolerance {
        if iterations >= settings.max_iterations {
            return Err(StencilError::NotConverged {
                iterations,
                relative_residual: residual,
            });
        }
        apply(grid, problem, &diag, &p, &mut ap);
        let pap = dot(&p, &ap);
        if pap.is_nan() || pap <= 0.0 {
            // Breakdown: p is in the null space of A (a free region with no
            // anchor) or round-off has exhausted the search space.
            return Err(StencilError::NotConverged {
                iterations,
                relative_residual: residual,
            });
        }
        let alpha = rz / pap;
        for i in 0..n {
            u[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        precondition(&r, &mut z);
        let rz_next = dot(&r, &z);
        let beta = rz_next / rz;
        rz = rz_next;
        for i in 0..n {
            p[i] = z[i] + beta * p[i];
        }
        residual = dot(&r, &r).sqrt() / b_norm;
        iterations += 1;
    }
    Ok(finish(u, iterations, residual))
}

/// The result of [`solve_floating`].
#[derive(Debug, Clone, PartialEq)]
pub struct FloatingSolution {
    /// `u` on every cell; fixed pins hold their value, the floating cells
    /// hold `potential`.
    pub solution: Solution,
    /// The solved potential `V_F` of the floating set.
    pub potential: f64,
}

/// The face flux `sum c_j h (V_F - u_j)` out of the `floating` cells into
/// free cells, in the order of `floating`.
fn floating_flux(grid: &Grid, problem: &Problem<'_>, floating: &[usize], u: &[f64]) -> f64 {
    let h = grid.h;
    let mut q = 0.0;
    for &f in floating {
        for j in grid.neighbours(f) {
            if problem.pinned[j].is_none() {
                q += problem.coefficient[j] * h * (u[f] - u[j]);
            }
        }
    }
    q
}

/// Solves as [`solve`], with the pinned cells listed in `floating` held at
/// one common potential `V_F` chosen so that the net charge of the set is
/// `charge` (module documentation, "Floating conductor"). The pinned values
/// of the floating cells in `problem` are not read; every other pin is a
/// fixed potential.
///
/// `charge` is in the unit of `c h` times the potential (`c = 1`: cell edge
/// times volts). `initial` warm-starts the solve of `u0` only.
///
/// # Errors
///
/// [`StencilError::InvalidFloating`] for an empty set, a cell outside the
/// grid or not pinned, a set with no free neighbour, or a non-finite
/// `charge`; otherwise those of [`solve`].
pub fn solve_floating(
    grid: &Grid,
    problem: &Problem<'_>,
    floating: &[usize],
    charge: f64,
    initial: Option<&[f64]>,
    settings: Settings,
) -> Result<FloatingSolution, StencilError> {
    let n = grid.cell_count();
    check_len("pinned", n, problem.pinned.len())?;
    check_len("coefficient", n, problem.coefficient.len())?;
    if floating.is_empty()
        || !charge.is_finite()
        || floating
            .iter()
            .any(|&f| f >= n || problem.pinned[f].is_none())
        || !floating
            .iter()
            .any(|&f| grid.neighbours(f).any(|j| problem.pinned[j].is_none()))
    {
        return Err(StencilError::InvalidFloating);
    }

    let mut pinned0 = problem.pinned.to_vec();
    for &f in floating {
        pinned0[f] = Some(0.0);
    }
    let first = solve(
        grid,
        &Problem {
            pinned: &pinned0,
            ..*problem
        },
        initial,
        settings,
    )?;

    let mut pinned_w: Vec<Option<f64>> = problem.pinned.iter().map(|p| p.map(|_| 0.0)).collect();
    for &f in floating {
        pinned_w[f] = Some(1.0);
    }
    let zero = vec![0.0; n];
    let unit = solve(
        grid,
        &Problem {
            shift: problem.shift,
            source: &zero,
            pinned: &pinned_w,
            coefficient: problem.coefficient,
        },
        None,
        settings,
    )?;

    let q0 = floating_flux(grid, problem, floating, &first.values);
    let qw = floating_flux(grid, problem, floating, &unit.values);
    if !(qw.is_finite() && qw > 0.0) {
        return Err(StencilError::InvalidFloating);
    }
    let potential = (charge - q0) / qw;
    let values: Vec<f64> = (0..n)
        .map(|i| {
            if problem.pinned[i].is_none() {
                first.values[i] + potential * unit.values[i]
            } else if floating.contains(&i) {
                potential
            } else {
                first.values[i]
            }
        })
        .collect();
    Ok(FloatingSolution {
        solution: Solution {
            values,
            iterations: first.iterations + unit.iterations,
            relative_residual: first.relative_residual.max(unit.relative_residual),
        },
        potential,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn line(n: usize, h: f64) -> Grid {
        Grid::new(1, 1, n, h).unwrap()
    }

    #[test]
    fn grid_indexing_round_trips() {
        let g = Grid::new(3, 4, 5, 1.0).unwrap();
        for i in 0..g.cell_count() {
            let (x, y, z) = g.coords(i);
            assert_eq!(g.index(x, y, z), Some(i));
        }
        assert_eq!(g.index(3, 0, 0), None);
        let centre = g.index(1, 1, 1).unwrap();
        assert_eq!(g.neighbours(centre).count(), 6);
        assert_eq!(g.neighbours(0).count(), 3);
    }

    #[test]
    fn invalid_grids_are_refused() {
        assert_eq!(Grid::new(0, 1, 1, 1.0), Err(StencilError::InvalidGrid));
        assert_eq!(Grid::new(1, 1, 1, 0.0), Err(StencilError::InvalidGrid));
        assert_eq!(Grid::new(1, 1, 1, f64::NAN), Err(StencilError::InvalidGrid));
        assert_eq!(
            Grid::new(usize::MAX, 2, 1, 1.0),
            Err(StencilError::InvalidGrid)
        );
    }

    #[test]
    fn linear_profile_between_pinned_ends_is_exact() {
        // No source: u is linear between the pinned centres.
        let g = line(12, 0.5);
        let n = g.cell_count();
        let mut pinned = vec![None; n];
        pinned[0] = Some(1.0);
        pinned[n - 1] = Some(-2.0);
        let c = vec![3.0; n];
        let s = vec![0.0; n];
        let sol = solve(
            &g,
            &Problem {
                coefficient: &c,
                shift: None,
                source: &s,
                pinned: &pinned,
            },
            None,
            Settings::default(),
        )
        .unwrap();
        for (k, u) in sol.values.iter().enumerate() {
            let want = 1.0 - 3.0 * k as f64 / (n - 1) as f64;
            assert!((u - want).abs() < 1e-12, "cell {k}: {u} vs {want}");
        }
    }

    #[test]
    fn warm_start_from_the_solution_takes_no_iteration() {
        let g = line(8, 1.0);
        let n = g.cell_count();
        let mut pinned = vec![None; n];
        pinned[0] = Some(0.0);
        let c = vec![1.0; n];
        let s = vec![1.0; n];
        let p = Problem {
            coefficient: &c,
            shift: None,
            source: &s,
            pinned: &pinned,
        };
        let first = solve(&g, &p, None, Settings::default()).unwrap();
        assert!(first.iterations > 0);
        let again = solve(&g, &p, Some(&first.values), Settings::default()).unwrap();
        assert!(again.iterations <= 1);
    }

    #[test]
    fn shift_alone_anchors_the_system() {
        // m u = s with no neighbours' coupling of a uniform field.
        let g = Grid::new(3, 3, 3, 1.0).unwrap();
        let n = g.cell_count();
        let c = vec![1.0; n];
        let m = vec![2.0; n];
        let s = vec![4.0; n];
        let pinned = vec![None; n];
        let sol = solve(
            &g,
            &Problem {
                coefficient: &c,
                shift: Some(&m),
                source: &s,
                pinned: &pinned,
            },
            None,
            Settings::default(),
        )
        .unwrap();
        assert!(sol.values.iter().all(|u| (u - 2.0).abs() < 1e-12));
    }

    #[test]
    fn invalid_problems_are_refused() {
        let g = line(4, 1.0);
        let c = vec![1.0; 4];
        let s = vec![0.0; 4];
        let free = vec![None; 4];
        let p = Problem {
            coefficient: &c,
            shift: None,
            source: &s,
            pinned: &free,
        };
        assert_eq!(
            solve(&g, &p, None, Settings::default()),
            Err(StencilError::Singular)
        );
        let pinned = vec![Some(0.0), None, None, None];
        let short = vec![1.0; 3];
        let bad_len = Problem {
            coefficient: &short,
            ..p
        };
        assert!(matches!(
            solve(&g, &bad_len, None, Settings::default()),
            Err(StencilError::LengthMismatch { .. })
        ));
        let zero_c = vec![1.0, 0.0, 1.0, 1.0];
        let bad_c = Problem {
            coefficient: &zero_c,
            pinned: &pinned,
            ..p
        };
        assert_eq!(
            solve(&g, &bad_c, None, Settings::default()),
            Err(StencilError::NotPositive {
                name: "coefficient",
                cell: 1
            })
        );
        let neg = vec![0.0, 0.0, -1.0, 0.0];
        let bad_m = Problem {
            shift: Some(&neg),
            pinned: &pinned,
            ..p
        };
        assert_eq!(
            solve(&g, &bad_m, None, Settings::default()),
            Err(StencilError::Negative {
                name: "shift",
                cell: 2
            })
        );
        let nan_s = vec![0.0, f64::NAN, 0.0, 0.0];
        let bad_s = Problem {
            source: &nan_s,
            pinned: &pinned,
            ..p
        };
        assert_eq!(
            solve(&g, &bad_s, None, Settings::default()),
            Err(StencilError::NotFinite {
                name: "source",
                cell: 1
            })
        );
    }

    #[test]
    fn iteration_limit_is_reported() {
        let g = line(50, 1.0);
        let n = g.cell_count();
        let mut pinned = vec![None; n];
        pinned[0] = Some(0.0);
        let c = vec![1.0; n];
        let s = vec![1.0; n];
        let err = solve(
            &g,
            &Problem {
                coefficient: &c,
                shift: None,
                source: &s,
                pinned: &pinned,
            },
            None,
            Settings {
                tolerance: 1e-14,
                max_iterations: 2,
            },
        )
        .unwrap_err();
        assert!(matches!(
            err,
            StencilError::NotConverged { iterations: 2, .. }
        ));
    }

    #[test]
    fn floating_cell_on_a_line_sits_at_the_capacitive_divider_value() {
        // 0 V -- 4 free cells -- F -- 2 free cells -- 1 V, unit c, h = 1:
        // the faces are resistances 5 and 3 (centre distances), so a
        // floating node with zero charge sits at 5 / (5 + 3)... measured from
        // the 0 V end: V_F = 5 / 8.
        let g = line(9, 1.0);
        let mut pinned = vec![None; 9];
        pinned[0] = Some(0.0);
        pinned[5] = Some(123.0); // floating: value not read
        pinned[8] = Some(1.0);
        let c = vec![1.0; 9];
        let s = vec![0.0; 9];
        let p = Problem {
            coefficient: &c,
            shift: None,
            source: &s,
            pinned: &pinned,
        };
        let sol = solve_floating(&g, &p, &[5], 0.0, None, Settings::default()).unwrap();
        assert!(
            (sol.potential - 5.0 / 8.0).abs() < 1e-10,
            "{}",
            sol.potential
        );
        assert_eq!(sol.solution.values[5], sol.potential);
        // Net charge: flux out through the two faces is zero.
        let q = floating_flux(&g, &p, &[5], &sol.solution.values);
        assert!(q.abs() < 1e-10, "{q}");
        // A charge Q raises V_F by Q / Q(w) = Q / (1/5 + 1/3) .. in units of c h.
        let charged = solve_floating(&g, &p, &[5], 0.2, None, Settings::default()).unwrap();
        let cw = 1.0 / 5.0 + 1.0 / 3.0;
        assert!((charged.potential - (5.0 / 8.0 + 0.2 / cw)).abs() < 1e-10);
    }

    #[test]
    fn floating_set_is_validated() {
        let g = line(4, 1.0);
        let c = vec![1.0; 4];
        let s = vec![0.0; 4];
        let pinned = vec![Some(0.0), None, None, Some(1.0)];
        let p = Problem {
            coefficient: &c,
            shift: None,
            source: &s,
            pinned: &pinned,
        };
        let go = |f: &[usize], q: f64| solve_floating(&g, &p, f, q, None, Settings::default());
        assert_eq!(go(&[], 0.0), Err(StencilError::InvalidFloating));
        assert_eq!(go(&[1], 0.0), Err(StencilError::InvalidFloating));
        assert_eq!(go(&[9], 0.0), Err(StencilError::InvalidFloating));
        assert_eq!(go(&[0], f64::NAN), Err(StencilError::InvalidFloating));
    }
}

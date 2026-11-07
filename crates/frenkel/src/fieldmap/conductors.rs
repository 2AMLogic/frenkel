//! Conductors of an N-electrode field map, and the potentials of floating
//! conductors from the Maxwell capacitance matrix.
//!
//! A conductor is a set of lattice cells and/or the top and bottom boundary
//! planes, held at one potential. It is either **driven** (its potential is
//! given) or **floating** (its net charge is given, default zero, and its
//! potential is solved for). [`super::multi_electrode`] meshes the geometry
//! and runs the solves; this module holds the data type and the small dense
//! elimination.
//!
//! # Physics
//!
//! For `N` conductors in a linear dielectric with no free volume charge,
//! the charge on conductor `i` is linear in the conductor potentials,
//!
//! ```text
//! Q_i = sum_j C_ij V_j
//! ```
//!
//! with the coefficients of capacitance `C_ij` (the Maxwell capacitance
//! matrix): `C_ij` is the charge on `i` when conductor `j` is at unit
//! potential and every other conductor at zero. `C` is symmetric, and the
//! stored energy `W = (1/2) sum_ij C_ij V_i V_j` is non-negative, so `C` is
//! positive semi-definite. **\[textbook\]**: J. D. Jackson, *Classical
//! Electrodynamics*, 3rd ed. (Wiley, 1999), section 1.11 (coefficients of
//! capacitance and electrostatic energy); L. D. Landau and E. M. Lifshitz,
//! *Electrodynamics of Continuous Media*, 2nd ed. (Pergamon, 1984), section
//! 2. The relations are derived here from superposition and the energy; the
//! section numbers were not checked against a copy of either book.
//!
//! Partition the conductors into the driven set `D` and the floating set
//! `F`. The rows of `F` give `Q_F = C_FD V_D + C_FF V_F`, so
//!
//! ```text
//! V_F = C_FF^-1 (Q_F - C_FD V_D).
//! ```
//!
//! `C_FF` is a principal submatrix of `C`. `x^T C_FF x` is twice the energy
//! of the field with the floating conductors at `x` and the driven ones at
//! zero; it vanishes only if the field vanishes, which forces `x = 0`
//! whenever every floating conductor is joined to some driven conductor
//! through the dielectric. Then `C_FF` is positive definite and a Cholesky
//! factorisation succeeds. A floating conductor (or a group of them) with no
//! capacitive path to a driven one makes `C_FF` singular: its potential is
//! not fixed by its charge, and [`solve_floating_potentials`] returns
//! [`FloatingSolveError::Singular`] rather than a number.
//!
//! The matrix itself comes from `geode-fem`'s `extract_capacitance`
//! (energy method, `C_ij = phi_i^T K phi_j`), taken by the pinned reference
//! in `CONTRIBUTING.md`. Its module documentation for the dual bound
//! (`electrostatic_dual.rs`) describes the same elimination of a floating
//! conductor as the Schur complement `C_ii - C_if^2 / C_ff`.
//!
//! # Motivation
//!
//! Breakdown of a multi-terminal device depends on the bias of more than two
//! terminals; for example, where along a MOSFET channel the breakdown spot
//! forms changes its circuit impact. B. Kaczer, R. Degraeve, M. Rasras,
//! K. Van de Mieroop, P. J. Roussel and G. Groeseneken, IEEE Trans. Electron
//! Devices 49(3), 500 (2002). **\[unchecked\]**: cited for the motivation
//! only; no equation or number is taken from it.

use std::fmt;

/// Which constraint fixes a conductor.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ConductorKind {
    /// Held at `potential`, V.
    Driven {
        /// The potential, V.
        potential: f64,
    },
    /// Carries the net `charge`, C (total, not per area); its potential is
    /// solved for.
    Floating {
        /// The net charge, C.
        charge: f64,
    },
}

/// A boundary plane of the lattice that a conductor may cover.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Plane {
    /// The plane over layer 0 (the top electrode of [`super::field_map`]).
    Top,
    /// The plane under the last layer (the bottom electrode).
    Bottom,
}

/// One conductor: its constraint and the region it fills.
///
/// Plain data, so later variants (a finite-conductivity region) can be added
/// beside [`ConductorKind`] without changing the geometry.
#[derive(Debug, Clone, PartialEq)]
pub struct Conductor {
    /// A name for error messages and for `geode-fem`'s capacitance matrix.
    pub name: String,
    /// Driven or floating.
    pub kind: ConductorKind,
    /// Lattice cells (index `x + nx (y + ny z)`) that are conductor. These
    /// cells carry no field.
    pub cells: Vec<u32>,
    /// Boundary planes the conductor covers.
    pub planes: Vec<Plane>,
}

impl Conductor {
    /// A driven conductor at `potential` (V), with no region yet.
    #[must_use]
    pub fn driven(name: impl Into<String>, potential: f64) -> Self {
        Self {
            name: name.into(),
            kind: ConductorKind::Driven { potential },
            cells: Vec::new(),
            planes: Vec::new(),
        }
    }

    /// A floating conductor with net `charge` (C), with no region yet.
    #[must_use]
    pub fn floating(name: impl Into<String>, charge: f64) -> Self {
        Self {
            name: name.into(),
            kind: ConductorKind::Floating { charge },
            cells: Vec::new(),
            planes: Vec::new(),
        }
    }

    /// Adds lattice cells to the region.
    #[must_use]
    pub fn with_cells(mut self, cells: impl IntoIterator<Item = u32>) -> Self {
        self.cells.extend(cells);
        self
    }

    /// Adds a boundary plane to the region.
    #[must_use]
    pub fn with_plane(mut self, plane: Plane) -> Self {
        self.planes.push(plane);
        self
    }
}

/// Why the floating potentials could not be solved.
#[derive(Debug, Clone, PartialEq)]
pub enum FloatingSolveError {
    /// The matrix is not `N x N` for `N` conductors.
    Shape,
    /// No conductor is driven, so no potential is fixed.
    NoDriven,
    /// `C_FF` is singular or not positive definite: the floating conductor
    /// at this index (into the conductor list) has no capacitive path to a
    /// driven conductor.
    Singular {
        /// Index of the conductor where the factorisation broke down.
        conductor: usize,
    },
}

impl fmt::Display for FloatingSolveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Shape => write!(f, "capacitance matrix does not match the conductors"),
            Self::NoDriven => write!(f, "no conductor is driven"),
            Self::Singular { conductor } => write!(
                f,
                "floating conductor {conductor} has no capacitive path to a driven conductor"
            ),
        }
    }
}

impl std::error::Error for FloatingSolveError {}

/// Relative pivot floor of the Cholesky factorisation of `C_FF`: a pivot
/// below this times the largest diagonal entry of `C_FF` is a singular
/// matrix. The energy-method matrix is accurate to about machine precision
/// relative to its diagonal, so a true null direction leaves a pivot near
/// `1e-16`; a physical one is not smaller than the weakest coupling ratio.
pub const PIVOT_FLOOR: f64 = 1.0e-10;

/// The potential of every conductor: the given one for a driven conductor,
/// `V_F = C_FF^-1 (Q_F - C_FD V_D)` for the floating ones (module
/// documentation).
///
/// `c` is the `N x N` Maxwell capacitance matrix (F), rows and columns in
/// the order of `kinds`.
///
/// # Errors
///
/// [`FloatingSolveError::Shape`] for a matrix of the wrong size,
/// [`FloatingSolveError::NoDriven`] if nothing is driven, and
/// [`FloatingSolveError::Singular`] if `C_FF` is singular.
pub fn solve_floating_potentials(
    c: &[Vec<f64>],
    kinds: &[ConductorKind],
) -> Result<Vec<f64>, FloatingSolveError> {
    let n = kinds.len();
    if c.len() != n || c.iter().any(|row| row.len() != n) {
        return Err(FloatingSolveError::Shape);
    }
    let mut potentials = vec![0.0; n];
    let mut floating = Vec::new();
    let mut any_driven = false;
    for (i, kind) in kinds.iter().enumerate() {
        match kind {
            ConductorKind::Driven { potential } => {
                potentials[i] = *potential;
                any_driven = true;
            }
            ConductorKind::Floating { .. } => floating.push(i),
        }
    }
    if !any_driven {
        return Err(FloatingSolveError::NoDriven);
    }
    if floating.is_empty() {
        return Ok(potentials);
    }

    // Right-hand side Q_F - C_FD V_D.
    let rhs: Vec<f64> = floating
        .iter()
        .map(|&f| {
            let ConductorKind::Floating { charge } = kinds[f] else {
                unreachable!("index collected as floating")
            };
            let coupled: f64 = kinds
                .iter()
                .enumerate()
                .filter_map(|(j, k)| match k {
                    ConductorKind::Driven { potential } => Some(c[f][j] * potential),
                    ConductorKind::Floating { .. } => None,
                })
                .sum();
            charge - coupled
        })
        .collect();

    // Cholesky factorisation C_FF = L L^T, row by row.
    let m = floating.len();
    let scale = floating.iter().map(|&f| c[f][f].abs()).fold(0.0, f64::max);
    let mut l = vec![vec![0.0; m]; m];
    for i in 0..m {
        for j in 0..=i {
            let dot: f64 = l[i][..j].iter().zip(&l[j][..j]).map(|(a, b)| a * b).sum();
            let s = c[floating[i]][floating[j]] - dot;
            if i == j {
                if s.is_nan() || s <= PIVOT_FLOOR * scale {
                    return Err(FloatingSolveError::Singular {
                        conductor: floating[i],
                    });
                }
                l[i][i] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    // Forward then back substitution.
    let mut y = vec![0.0; m];
    for i in 0..m {
        let s: f64 = (0..i).map(|k| l[i][k] * y[k]).sum();
        y[i] = (rhs[i] - s) / l[i][i];
    }
    let mut x = vec![0.0; m];
    for i in (0..m).rev() {
        let s: f64 = (i + 1..m).map(|k| l[k][i] * x[k]).sum();
        x[i] = (y[i] - s) / l[i][i];
    }
    for (k, &f) in floating.iter().enumerate() {
        potentials[f] = x[k];
    }
    Ok(potentials)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * b.abs().max(1.0)
    }

    #[test]
    fn series_capacitors_by_hand() {
        // Top (V = 2) -- c_t -- floating -- c_b -- bottom (0); no other
        // coupling. Row sums are zero (no separate ground).
        let (ct, cb) = (3.0, 1.0);
        let c = vec![
            vec![ct, -ct, 0.0],
            vec![-ct, ct + cb, -cb],
            vec![0.0, -cb, cb],
        ];
        let kinds = [
            ConductorKind::Driven { potential: 2.0 },
            ConductorKind::Floating { charge: 0.5 },
            ConductorKind::Driven { potential: 0.0 },
        ];
        let v = solve_floating_potentials(&c, &kinds).unwrap();
        assert!(close(v[1], (0.5 + ct * 2.0) / (ct + cb)));
        assert_eq!((v[0], v[2]), (2.0, 0.0));
    }

    #[test]
    fn two_floating_conductors_satisfy_their_charges() {
        let c = vec![
            vec![2.0, -2.0, 0.0, 0.0],
            vec![-2.0, 3.0, -1.0, 0.0],
            vec![0.0, -1.0, 5.0, -4.0],
            vec![0.0, 0.0, -4.0, 4.0],
        ];
        let q = [0.3, -0.7];
        let kinds = [
            ConductorKind::Driven { potential: 1.0 },
            ConductorKind::Floating { charge: q[0] },
            ConductorKind::Floating { charge: q[1] },
            ConductorKind::Driven { potential: -0.5 },
        ];
        let v = solve_floating_potentials(&c, &kinds).unwrap();
        for (k, i) in [1, 2].into_iter().enumerate() {
            let got: f64 = (0..4).map(|j| c[i][j] * v[j]).sum();
            assert!(close(got, q[k]), "{got} vs {}", q[k]);
        }
    }

    #[test]
    fn a_floating_pair_with_no_path_to_a_driven_conductor_is_singular() {
        // Conductors 1 and 2 couple only to each other.
        let c = vec![
            vec![1.0, 0.0, 0.0],
            vec![0.0, 2.0, -2.0],
            vec![0.0, -2.0, 2.0],
        ];
        let kinds = [
            ConductorKind::Driven { potential: 1.0 },
            ConductorKind::Floating { charge: 0.0 },
            ConductorKind::Floating { charge: 0.0 },
        ];
        assert_eq!(
            solve_floating_potentials(&c, &kinds),
            Err(FloatingSolveError::Singular { conductor: 2 })
        );
        // A zero diagonal (a conductor touching no dielectric).
        let c = vec![vec![1.0, 0.0], vec![0.0, 0.0]];
        let kinds = [
            ConductorKind::Driven { potential: 1.0 },
            ConductorKind::Floating { charge: 0.0 },
        ];
        assert_eq!(
            solve_floating_potentials(&c, &kinds),
            Err(FloatingSolveError::Singular { conductor: 1 })
        );
    }

    #[test]
    fn shape_and_driven_checks() {
        let kinds = [ConductorKind::Floating { charge: 0.0 }];
        assert_eq!(
            solve_floating_potentials(&[vec![1.0]], &kinds),
            Err(FloatingSolveError::NoDriven)
        );
        assert_eq!(
            solve_floating_potentials(&[vec![1.0, 0.0]], &kinds),
            Err(FloatingSolveError::Shape)
        );
    }
}

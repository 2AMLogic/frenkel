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

/// A conductor tied to a fixed potential through a finite resistance, with a
/// capacitance to ground: the transient lumped network of a floating
/// conductor that is not quite floating.
///
/// The conductor is solved as a floating one (the capacitances `C_FF` and
/// `C_FD` come from the field solve, [`super::multi_electrode`]); this type
/// carries the three network elements and integrates the node equation.
/// A tie is not a [`ConductorKind`] because its DC limit is a driven
/// conductor at `potential`, while its transient needs the capacitances of the
/// floating solve.
///
/// # Network
///
/// Node `F` has the field capacitances of the solve, `Q_F = C_FF V + sum_j
/// C_Fj V_j` over the driven conductors `j` (Maxwell convention, so the
/// off-diagonal `C_Fj` are `<= 0`), a capacitance `C_g` to ground (0 V, the
/// reference of the driven potentials) and a resistor `R` to the fixed
/// potential `V_t`. Charge conservation on `F` gives
///
/// ```text
/// d/dt (Q_F + C_g V) = (V_t - V) / R
/// C_tot dV/dt = (V_t - V) / R - sum_j C_Fj dV_j/dt,    C_tot = C_FF + C_g.
/// ```
///
/// The last term is the capacitive coupling `+ |C_Fj| dV_j/dt` of the drive
/// into the node. With `tau = R C_tot`, `k_j = -C_Fj / C_tot` and `x = V -
/// V_t` this is `dx/dt = -x / tau + k dV_D/dt`, and a drive that is
/// piecewise linear in time integrates exactly: over a segment of slope `m`
/// and length `d`,
///
/// ```text
/// x(t + d) = x(t) e^(-d/tau) + k m tau (1 - e^(-d/tau)),
/// ```
///
/// and a step `dV` adds `k dV` at once (the capacitive divider). A step
/// therefore gives `V(t) = V_t + k dV e^(-t/tau)`.
///
/// Before the first waveform point the node rests at `V_t` (no DC current
/// flows through the capacitors). Only one driven conductor may change in
/// time; the others are constants and do not enter the transient.
///
/// **\[textbook\]**: the first-order RC network and the charge-conservation
/// node equation, for example P. Horowitz and W. Hill, *The Art of
/// Electronics*, 3rd ed. (Cambridge University Press, 2015), the chapter on
/// capacitors and RC circuits; the section number was not checked against a
/// copy **\[unchecked\]**. The equations are derived above from charge
/// conservation, not taken from the book.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ResistiveTie {
    /// The potential the conductor is tied to, V.
    pub potential: f64,
    /// The tie resistance, ohm; finite and positive.
    pub resistance: f64,
    /// The capacitance to ground, F; finite and non-negative.
    pub ground_capacitance: f64,
}

/// Why a tie response could not be computed.
#[derive(Debug, Clone, PartialEq)]
pub enum TieError {
    /// The resistance is not finite and positive.
    BadResistance,
    /// The ground capacitance is negative or not finite, or `C_FF + C_g` is
    /// not positive.
    BadCapacitance,
    /// The waveform has no point, a non-finite value, or times that are not
    /// non-decreasing.
    BadWaveform,
    /// The requested time is before the first waveform point or not finite.
    BadTime,
}

impl fmt::Display for TieError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::BadResistance => write!(f, "tie resistance must be finite and positive"),
            Self::BadCapacitance => write!(f, "tie capacitances must be finite and positive"),
            Self::BadWaveform => write!(
                f,
                "drive waveform needs finite points with non-decreasing times"
            ),
            Self::BadTime => write!(f, "time is before the waveform start or not finite"),
        }
    }
}

impl std::error::Error for TieError {}

impl ResistiveTie {
    /// The time constant `R (C_FF + C_g)`, s, for the field self-capacitance
    /// `c_ff` (F).
    ///
    /// # Errors
    ///
    /// [`TieError`] for a bad resistance or capacitance.
    pub fn time_constant(&self, c_ff: f64) -> Result<f64, TieError> {
        if !(self.resistance.is_finite() && self.resistance > 0.0) {
            return Err(TieError::BadResistance);
        }
        let c_tot = c_ff + self.ground_capacitance;
        if !(self.ground_capacitance.is_finite()
            && self.ground_capacitance >= 0.0
            && c_tot.is_finite()
            && c_tot > 0.0)
        {
            return Err(TieError::BadCapacitance);
        }
        Ok(self.resistance * c_tot)
    }

    /// The potential of the conductor at time `t` (s), for the drive
    /// `waveform` of one driven conductor given as `(time, potential)` points
    /// joined by straight lines (two points at one time make a step), held
    /// constant after the last point. A step takes effect for times after its
    /// own time, so `t` at the step reads the value just before it.
    ///
    /// `c_ff` is the self-capacitance `C_FF` and `c_fd` the Maxwell entry
    /// `C_Fj` to the driven conductor (`<= 0`), both in F (type
    /// documentation).
    ///
    /// # Errors
    ///
    /// [`TieError`] for a bad network element, waveform or time.
    pub fn response(
        &self,
        c_ff: f64,
        c_fd: f64,
        waveform: &[(f64, f64)],
        t: f64,
    ) -> Result<f64, TieError> {
        let tau = self.time_constant(c_ff)?;
        let k = -c_fd / (c_ff + self.ground_capacitance);
        if !k.is_finite() {
            return Err(TieError::BadCapacitance);
        }
        let ordered = waveform
            .windows(2)
            .all(|w| w[1].0 >= w[0].0 && w[1].0.is_finite());
        if waveform.is_empty()
            || !ordered
            || waveform
                .iter()
                .any(|&(a, b)| !(a.is_finite() && b.is_finite()))
        {
            return Err(TieError::BadWaveform);
        }
        if !t.is_finite() || t < waveform[0].0 {
            return Err(TieError::BadTime);
        }
        let mut x = 0.0;
        for w in waveform.windows(2) {
            let ((t0, v0), (t1, v1)) = (w[0], w[1]);
            if t0 >= t {
                break;
            }
            if t1 == t0 {
                x += k * (v1 - v0);
                continue;
            }
            let d = t1.min(t) - t0;
            let slope = (v1 - v0) / (t1 - t0);
            let decay = (-d / tau).exp();
            x = x * decay + k * slope * tau * -(-d / tau).exp_m1();
        }
        // After the last point the drive is constant and `x` relaxes.
        let (t_last, _) = waveform[waveform.len() - 1];
        if t > t_last {
            x *= (-(t - t_last) / tau).exp();
        }
        Ok(self.potential + x)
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
    use crate::testing::within_ref;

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
        assert!(within_ref(v[1], (0.5 + ct * 2.0) / (ct + cb), 1e-12));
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
            assert!(within_ref(got, q[k], 1e-12), "{got} vs {}", q[k]);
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

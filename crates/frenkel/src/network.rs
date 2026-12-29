//! The external network of a stress experiment (M4): a driven line that
//! carries leaking and broken-down shunt elements, and the voltage it
//! delivers to the stressed sample.
//!
//! A stressed film is rarely alone on its supply. The node that stresses it is
//! shared with other elements that conduct. With a finite source and line
//! resistance those shunts lower the delivered voltage, and breakdown time is
//! steep in that voltage. This is the external circuit of a stress experiment,
//! in the sense of series-resistance effects in the breakdown literature. It
//! is not a circuit simulator.
//!
//! # Model
//!
//! A ladder of `n` nodes `0..n`. Node 0 is fed from a source `V_src` through
//! the source resistance `R_s` of a [`SeriesCircuit`] (the one series element
//! of the crate, `conduction::stack`); consecutive nodes are joined by a line
//! segment of resistance `r_seg`. Node `k` carries one [`Shunt`]. One node is
//! the stressed sample; its shunt is the sample's own pre-breakdown leakage
//! (the sample is evaluated at its pre-breakdown state; feedback of its
//! growing leakage during stress is out of scope). The `g_parallel` of the
//! `SeriesCircuit` is a linear conductance across the stack, so it is added
//! at the sample node.
//!
//! Kirchhoff's current law at node `k`, with `g_l = 1/r_seg` and
//! `g_s = 1/R_s`:
//!
//! ```text
//! g_l (2 v_k - v_{k-1} - v_{k+1}) + i_k(v_k) = g_s (V_src - v_0) δ_{k0}
//! ```
//!
//! (end nodes lose the missing neighbour's term). This is the standard
//! resistor-ladder (discrete cable) equation \[textbook\].
//!
//! # Solution
//!
//! - All shunts linear and `r_seg = 0` (one shared node): the closed-form
//!   divider `v = V_src / (1 + R_s G)`, `G` the total shunt conductance.
//! - `r_seg = 0` with a nonlinear shunt: the scalar equation
//!   `v + R_s Σ i_k(v) - V_src = 0` by [`bisect_rel`]. It is bracketed by
//!   `[0, V_src]` because every shunt current is odd in `v` and non-negative
//!   for `v ≥ 0`.
//! - `r_seg > 0`: Newton's method on the whole node-voltage vector. The
//!   Jacobian is tridiagonal, so each step is one [`solve_tridiagonal`]. The
//!   step is halved while it does not reduce the largest residual. Failure to
//!   converge is an error, never a value. For linear shunts the first step is
//!   exact.
//!
//! The issue text speaks of one node voltage per position; that is exact
//! only for the lumped case, where it is the scalar solve above. With line
//! resistance every node differs, hence the vector Newton.
//!
//! The delivered voltage is the constant drive of the integrator
//! ([`crate::integrator::ConstantStress`]).
//!
//! # Largest N
//!
//! [`UniformLine`] is a line with `N` identical spot shunts and one sample,
//! at either end of the line. Its segment resistance is fixed, so adding a
//! spot adds a node and a segment. For non-negative shunt conductance the
//! delivered fraction then falls monotonically with `N` (Rayleigh's
//! monotonicity law for resistive networks \[textbook\]), and
//! [`UniformLine::largest_n`] finds the largest `N` meeting a target
//! fraction by doubling then integer bisection, and refuses (it does not cap)
//! when its bound is hit. In the lumped limit it reproduces
//! `N_max = floor((1/f - 1) / (R_s g))`.
//!
//! # Determinism and sources
//!
//! Every function is a pure function of its inputs, with no random numbers or
//! threads, so equal inputs give bit-identical outputs on any thread count.
//! Spot resistances come from a caller-supplied list (the caller draws them
//! with the crate's seeded streams). No physical constant is introduced;
//! every input is a caller [`Parameter`], `assumed` unless the caller sources
//! it. The QPC and ohmic spot I–V are those of
//! [`crate::conduction::qpc`].

use core::fmt;

use crate::conduction::qpc::{ohmic_current, QpcError, QuantumPointContact};
use crate::conduction::stack::{SeriesCircuit, StackError};
use crate::numerics::{bisect_rel, solve_tridiagonal, RootError};
use crate::parameter::{unit, Parameter, UnitMismatch};

/// Largest relative node-voltage update (to `V_src`) accepted as converged.
const NEWTON_RTOL: f64 = 1.0e-13;
/// Newton iteration cap.
const NEWTON_MAX_ITER: usize = 200;
/// Halvings of a Newton step before it is accepted anyway.
const MAX_HALVINGS: usize = 40;

/// Why a network solve failed.
#[derive(Debug, Clone, PartialEq)]
pub enum NetworkError {
    /// An input was out of its domain; the text names it.
    Invalid(&'static str),
    /// A parameter had the wrong unit.
    WrongUnit(UnitMismatch),
    /// The sample node is not in the ladder.
    SampleOutOfRange {
        /// The requested node.
        sample: usize,
        /// The number of nodes.
        nodes: usize,
    },
    /// A shunt current or the iteration produced a non-finite value.
    NonFinite,
    /// The tridiagonal Jacobian was singular.
    Singular,
    /// Newton's method did not converge.
    NoConvergence {
        /// Iterations spent.
        iterations: usize,
        /// Largest residual current at the last iterate, in A.
        residual: f64,
    },
    /// `largest_n` found the target still met at the search bound.
    BoundReached {
        /// The bound on `N`.
        n_limit: usize,
    },
    /// A QPC shunt failed.
    Qpc(QpcError),
    /// The series circuit was refused.
    Stack(StackError),
    /// The lumped root finder failed.
    Root(RootError),
}

impl fmt::Display for NetworkError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid(what) => write!(f, "invalid network input: {what}"),
            Self::WrongUnit(e) => write!(f, "{e}"),
            Self::SampleOutOfRange { sample, nodes } => {
                write!(f, "sample node {sample} is not among the {nodes} nodes")
            }
            Self::NonFinite => f.write_str("non-finite value in the network solve"),
            Self::Singular => f.write_str("singular tridiagonal Jacobian"),
            Self::NoConvergence {
                iterations,
                residual,
            } => write!(
                f,
                "Newton iteration did not converge in {iterations} steps \
                 (largest residual {residual} A)"
            ),
            Self::BoundReached { n_limit } => write!(
                f,
                "the target fraction is still met at N = {n_limit}: no largest N below the bound"
            ),
            Self::Qpc(e) => write!(f, "spot: {e}"),
            Self::Stack(e) => write!(f, "series circuit: {e}"),
            Self::Root(e) => write!(f, "root finder: {e}"),
        }
    }
}

impl std::error::Error for NetworkError {}

impl From<QpcError> for NetworkError {
    fn from(e: QpcError) -> Self {
        Self::Qpc(e)
    }
}

impl From<RootError> for NetworkError {
    fn from(e: RootError) -> Self {
        Self::Root(e)
    }
}

impl From<UnitMismatch> for NetworkError {
    fn from(e: UnitMismatch) -> Self {
        Self::WrongUnit(e)
    }
}

/// The current law of an intact-film leakage element: `i(v)` in A for the
/// voltage `v` in V across it, odd in `v` and non-negative for `v ≥ 0`.
pub type FilmLaw<'a> = &'a (dyn Fn(f64) -> Result<f64, NetworkError> + Sync);

/// One shunt element on a node.
#[derive(Clone, Copy)]
pub enum Shunt<'a> {
    /// No conduction.
    Open,
    /// A linear conductance `g` (S, `≥ 0`).
    Linear(f64),
    /// A broken spot on the ohmic branch, `R_spot` (ohm, `> 0`): the
    /// post-breakdown I–V of [`ohmic_current`].
    Ohmic(f64),
    /// A broken spot on the quantum-point-contact branch.
    Qpc(QuantumPointContact),
    /// An intact film: any leakage law (for example a current density of
    /// [`crate::conduction`] times the electrode area).
    Film(FilmLaw<'a>),
}

impl fmt::Debug for Shunt<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Open => f.write_str("Open"),
            Self::Linear(g) => write!(f, "Linear({g})"),
            Self::Ohmic(r) => write!(f, "Ohmic({r})"),
            Self::Qpc(q) => write!(f, "Qpc({q:?})"),
            Self::Film(_) => f.write_str("Film(..)"),
        }
    }
}

impl Shunt<'_> {
    fn is_linear(&self) -> bool {
        matches!(self, Self::Open | Self::Linear(_) | Self::Ohmic(_))
    }

    fn validate(&self) -> Result<(), NetworkError> {
        match *self {
            Self::Linear(g) if !(g >= 0.0 && g.is_finite()) => {
                Err(NetworkError::Invalid("shunt conductance"))
            }
            Self::Ohmic(r) if !(r > 0.0 && r.is_finite()) => {
                Err(NetworkError::Invalid("spot resistance"))
            }
            _ => Ok(()),
        }
    }

    /// The current at `v`, in A.
    fn current(&self, v: f64) -> Result<f64, NetworkError> {
        let i = match *self {
            Self::Open => 0.0,
            Self::Linear(g) => g * v,
            Self::Ohmic(r) => ohmic_current(r, v)?,
            Self::Qpc(q) => q.current(v)?,
            Self::Film(law) => law(v)?,
        };
        if i.is_finite() {
            Ok(i)
        } else {
            Err(NetworkError::NonFinite)
        }
    }

    /// `di/dv` at `v`: exact for the linear shunts, a central difference
    /// for the others (an inexact Jacobian only slows Newton's method; the
    /// convergence test is on the true residual).
    fn conductance(&self, v: f64) -> Result<f64, NetworkError> {
        match *self {
            Self::Open => Ok(0.0),
            Self::Linear(g) => Ok(g),
            Self::Ohmic(r) => Ok(1.0 / r),
            Self::Qpc(_) | Self::Film(_) => {
                let h = 1.0e-6 * v.abs().max(1.0e-3);
                let g = (self.current(v + h)? - self.current(v - h)?) / (2.0 * h);
                Ok(g.max(0.0))
            }
        }
    }
}

/// The result of a ladder solve.
#[derive(Debug, Clone, PartialEq)]
pub struct Solution {
    /// The node voltages, in V, node 0 first.
    pub voltages: Vec<f64>,
    /// The voltage delivered to the stressed sample, in V.
    pub delivered: f64,
    /// Newton iterations (0 for a closed-form or scalar solve).
    pub iterations: usize,
    /// Largest Kirchhoff residual over the nodes, in A.
    pub residual: f64,
}

/// A driven ladder (module documentation).
#[derive(Debug, Clone)]
pub struct Ladder<'a> {
    circuit: SeriesCircuit,
    r_segment: f64,
    shunts: Vec<Shunt<'a>>,
    sample: usize,
}

impl<'a> Ladder<'a> {
    /// Builds a ladder.
    ///
    /// - `circuit`: the source resistance and the sample's parallel leakage.
    /// - `r_segment`: the line resistance between adjacent nodes, unit
    ///   `"ohm"`, `≥ 0`; `0` is a shared node (lumped).
    /// - `shunts`: one per node, at least one.
    /// - `sample`: the index of the stressed-sample node.
    ///
    /// # Errors
    ///
    /// [`NetworkError::WrongUnit`], [`NetworkError::Invalid`] or
    /// [`NetworkError::SampleOutOfRange`].
    pub fn new(
        circuit: SeriesCircuit,
        r_segment: Parameter,
        shunts: Vec<Shunt<'a>>,
        sample: usize,
    ) -> Result<Self, NetworkError> {
        r_segment.expect_unit("r_segment", unit::RESISTANCE)?;
        let r = r_segment.value();
        if !(r >= 0.0 && r.is_finite()) {
            return Err(NetworkError::Invalid("segment resistance"));
        }
        if shunts.is_empty() {
            return Err(NetworkError::Invalid("a ladder needs at least one node"));
        }
        if sample >= shunts.len() {
            return Err(NetworkError::SampleOutOfRange {
                sample,
                nodes: shunts.len(),
            });
        }
        for s in &shunts {
            s.validate()?;
        }
        Ok(Self {
            circuit,
            r_segment: r,
            shunts,
            sample,
        })
    }

    /// The current into the shunt at node `k`, with the sample's parallel
    /// leakage added.
    fn node_current(&self, k: usize, v: f64) -> Result<f64, NetworkError> {
        let mut i = self.shunts[k].current(v)?;
        if k == self.sample {
            i += self.circuit.g_parallel().value() * v;
        }
        Ok(i)
    }

    fn node_conductance(&self, k: usize, v: f64) -> Result<f64, NetworkError> {
        let mut g = self.shunts[k].conductance(v)?;
        if k == self.sample {
            g += self.circuit.g_parallel().value();
        }
        Ok(g)
    }

    /// Solves for the node voltages at the source voltage `v_src` (V,
    /// finite, `≥ 0`).
    ///
    /// # Errors
    ///
    /// [`NetworkError::Invalid`] for a bad `v_src`,
    /// [`NetworkError::NoConvergence`], [`NetworkError::Singular`],
    /// [`NetworkError::NonFinite`] or an error of a shunt law.
    pub fn solve(&self, v_src: f64) -> Result<Solution, NetworkError> {
        if !(v_src >= 0.0 && v_src.is_finite()) {
            return Err(NetworkError::Invalid("source voltage"));
        }
        if self.r_segment == 0.0 {
            self.solve_lumped(v_src)
        } else {
            self.solve_distributed(v_src)
        }
    }

    fn solve_lumped(&self, v_src: f64) -> Result<Solution, NetworkError> {
        let n = self.shunts.len();
        let rs = self.circuit.r_series().value();
        let v = if v_src == 0.0 {
            0.0
        } else if self.shunts.iter().all(Shunt::is_linear) {
            // The closed-form divider.
            let mut g = self.circuit.g_parallel().value();
            for s in &self.shunts {
                g += s.conductance(0.0)?;
            }
            v_src / (1.0 + rs * g)
        } else {
            let total = |v: f64| -> f64 {
                let mut sum = 0.0;
                for k in 0..n {
                    match self.node_current(k, v) {
                        Ok(i) => sum += i,
                        Err(_) => return f64::NAN,
                    }
                }
                v + rs * sum - v_src
            };
            if rs == 0.0 {
                v_src
            } else {
                bisect_rel(total, 0.0, v_src, f64::MIN_POSITIVE, 1.0e-15, 2000)?
            }
        };
        let voltages = vec![v; n];
        let mut residual: f64 = 0.0;
        if rs > 0.0 {
            let mut sum = 0.0;
            for k in 0..n {
                sum += self.node_current(k, v)?;
            }
            residual = (sum - (v_src - v) / rs).abs();
        }
        Ok(Solution {
            voltages,
            delivered: v,
            iterations: 0,
            residual,
        })
    }

    /// `F_k` at `v`: net current leaving node `k` minus the source current.
    fn residuals(&self, v: &[f64], v_src: f64) -> Result<Vec<f64>, NetworkError> {
        let n = v.len();
        let gl = 1.0 / self.r_segment;
        let rs = self.circuit.r_series().value();
        let mut f = Vec::with_capacity(n);
        for k in 0..n {
            let mut x = self.node_current(k, v[k])?;
            if k > 0 {
                x += gl * (v[k] - v[k - 1]);
            }
            if k + 1 < n {
                x += gl * (v[k] - v[k + 1]);
            }
            if k == 0 {
                x = if rs > 0.0 {
                    x - (v_src - v[0]) / rs
                } else {
                    // Ideal source: node 0 is held; the row is `v_0 - V_src`.
                    v[0] - v_src
                };
            }
            if !x.is_finite() {
                return Err(NetworkError::NonFinite);
            }
            f.push(x);
        }
        Ok(f)
    }

    fn solve_distributed(&self, v_src: f64) -> Result<Solution, NetworkError> {
        let n = self.shunts.len();
        let gl = 1.0 / self.r_segment;
        let rs = self.circuit.r_series().value();
        let mut v = vec![v_src; n];
        let mut f = self.residuals(&v, v_src)?;
        let norm = |f: &[f64]| f.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        let mut iterations = 0;
        loop {
            let mut diag = Vec::with_capacity(n);
            for (k, vk) in v.iter().enumerate() {
                let mut d = self.node_conductance(k, *vk)?;
                if k > 0 {
                    d += gl;
                }
                if k + 1 < n {
                    d += gl;
                }
                if k == 0 {
                    d = if rs > 0.0 { d + 1.0 / rs } else { 1.0 };
                }
                diag.push(d);
            }
            let mut upper = vec![-gl; n - 1];
            if rs == 0.0 && n > 1 {
                upper[0] = 0.0;
            }
            let lower = vec![-gl; n - 1];
            let neg: Vec<f64> = f.iter().map(|x| -x).collect();
            let dv =
                solve_tridiagonal(&lower, &diag, &upper, &neg).ok_or(NetworkError::Singular)?;
            let step = dv.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
            let f0 = norm(&f);
            let mut lambda = 1.0;
            let mut trial = v.clone();
            let mut accepted = None;
            for _ in 0..=MAX_HALVINGS {
                for k in 0..n {
                    // Voltages stay non-negative: shunts are defined there.
                    trial[k] = (v[k] + lambda * dv[k]).max(0.0);
                }
                if let Ok(ft) = self.residuals(&trial, v_src) {
                    if norm(&ft) <= f0 || step <= NEWTON_RTOL * v_src {
                        accepted = Some(ft);
                        break;
                    }
                }
                lambda *= 0.5;
            }
            let Some(f_trial) = accepted else {
                return Err(NetworkError::NoConvergence {
                    iterations,
                    residual: f0,
                });
            };
            v.copy_from_slice(&trial);
            f = f_trial;
            iterations += 1;
            if lambda * step <= NEWTON_RTOL * v_src.max(f64::MIN_POSITIVE) {
                break;
            }
            if iterations >= NEWTON_MAX_ITER {
                return Err(NetworkError::NoConvergence {
                    iterations,
                    residual: norm(&f),
                });
            }
        }
        let residual = norm(&f);
        Ok(Solution {
            delivered: v[self.sample],
            voltages: v,
            iterations,
            residual,
        })
    }

    /// The current into each node's shunt at the node voltages of
    /// `solution`, in A, node 0 first. The sample's parallel leakage is not
    /// included: it is `g_parallel * solution.delivered`.
    ///
    /// # Errors
    ///
    /// [`NetworkError::Invalid`] if `solution` has another number of nodes,
    /// [`NetworkError::NonFinite`] or an error of a shunt law.
    pub fn shunt_currents(&self, solution: &Solution) -> Result<Vec<f64>, NetworkError> {
        if solution.voltages.len() != self.shunts.len() {
            return Err(NetworkError::Invalid("solution of another ladder"));
        }
        self.shunts
            .iter()
            .zip(&solution.voltages)
            .map(|(s, &v)| s.current(v))
            .collect()
    }

    /// The delivered fraction `V_sample / V_src` at `v_src` (V, `> 0`).
    ///
    /// # Errors
    ///
    /// As [`Self::solve`]; `v_src` must be positive.
    pub fn delivered_fraction(&self, v_src: f64) -> Result<f64, NetworkError> {
        if v_src.is_nan() || v_src <= 0.0 {
            return Err(NetworkError::Invalid("source voltage"));
        }
        Ok(self.solve(v_src)?.delivered / v_src)
    }
}

/// Where the sample sits on a [`UniformLine`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SamplePosition {
    /// At the source end of the line, node 0.
    Near,
    /// At the far end, after all the spots.
    Far,
}

/// A line of `N` identical spot shunts and one sample, with a fixed segment
/// resistance (module documentation, "Largest N").
#[derive(Debug, Clone, Copy)]
pub struct UniformLine<'a> {
    /// Source resistance and the sample's parallel leakage.
    pub circuit: SeriesCircuit,
    /// Line resistance between adjacent nodes, `"ohm"`.
    pub r_segment: Parameter,
    /// The sample's own leakage.
    pub sample: Shunt<'a>,
    /// Each of the `N` other shunts.
    pub spot: Shunt<'a>,
    /// Where the sample sits.
    pub position: SamplePosition,
    /// The source voltage, V, `> 0`.
    pub v_src: f64,
}

impl UniformLine<'_> {
    /// The ladder of this line with `n` spots: `n + 1` nodes, the sample at
    /// node 0 ([`SamplePosition::Near`]) or `n` ([`SamplePosition::Far`]).
    ///
    /// # Errors
    ///
    /// As [`Ladder::new`].
    pub fn ladder(&self, n: usize) -> Result<Ladder<'_>, NetworkError> {
        let mut shunts = vec![self.spot; n + 1];
        let at = match self.position {
            SamplePosition::Near => 0,
            SamplePosition::Far => n,
        };
        shunts[at] = self.sample;
        Ladder::new(self.circuit, self.r_segment, shunts, at)
    }

    /// The delivered fraction with `n` spots on the line.
    ///
    /// # Errors
    ///
    /// As [`Ladder::solve`].
    pub fn delivered_fraction(&self, n: usize) -> Result<f64, NetworkError> {
        self.ladder(n)?.delivered_fraction(self.v_src)
    }

    /// The largest `N ≤ n_limit` for which the delivered fraction is at
    /// least `target` (in `(0, 1]`), `None` if even `N = 0` misses it.
    ///
    /// # Errors
    ///
    /// [`NetworkError::BoundReached`] if the target is still met at
    /// `n_limit` (the result is refused, not capped),
    /// [`NetworkError::Invalid`] for a bad target, and any solve error.
    pub fn largest_n(&self, target: f64, n_limit: usize) -> Result<Option<usize>, NetworkError> {
        if !(target > 0.0 && target <= 1.0) {
            return Err(NetworkError::Invalid("target fraction"));
        }
        let meets =
            |n: usize| -> Result<bool, NetworkError> { Ok(self.delivered_fraction(n)? >= target) };
        if !meets(0)? {
            return Ok(None);
        }
        // Double until the target fails or the bound is hit.
        let mut lo = 0;
        let mut hi = 1;
        loop {
            if hi > n_limit {
                if meets(n_limit)? {
                    return Err(NetworkError::BoundReached { n_limit });
                }
                hi = n_limit;
                break;
            }
            if !meets(hi)? {
                break;
            }
            lo = hi;
            hi = hi.saturating_mul(2);
        }
        // `lo` meets, `hi` fails.
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            if meets(mid)? {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Ok(Some(lo))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn circuit(rs: f64, gp: f64) -> SeriesCircuit {
        SeriesCircuit::new(Parameter::assumed(rs, "ohm"), Parameter::assumed(gp, "S")).unwrap()
    }

    #[test]
    fn rejects_bad_inputs() {
        let c = circuit(1.0, 0.0);
        let r = |x| Parameter::assumed(x, "ohm");
        assert!(Ladder::new(c, r(-1.0), vec![Shunt::Open], 0).is_err());
        assert!(Ladder::new(c, r(0.0), vec![], 0).is_err());
        assert!(Ladder::new(c, r(0.0), vec![Shunt::Open], 1).is_err());
        assert!(Ladder::new(c, r(0.0), vec![Shunt::Linear(-1.0)], 0).is_err());
        assert!(Ladder::new(c, Parameter::assumed(1.0, "S"), vec![Shunt::Open], 0).is_err());
        let l = Ladder::new(c, r(0.0), vec![Shunt::Open], 0).unwrap();
        assert!(l.solve(-1.0).is_err());
    }

    #[test]
    fn single_node_and_ideal_source() {
        let r0 = Parameter::assumed(0.0, "ohm");
        let l = Ladder::new(circuit(0.0, 0.0), r0, vec![Shunt::Linear(1.0)], 0).unwrap();
        assert_eq!(l.solve(3.0).unwrap().delivered, 3.0);
        let l = Ladder::new(
            circuit(0.0, 0.0),
            Parameter::assumed(2.0, "ohm"),
            vec![Shunt::Linear(1.0); 3],
            2,
        )
        .unwrap();
        let s = l.solve(3.0).unwrap();
        assert_eq!(s.voltages[0], 3.0);
        assert!(s.voltages[2] < 3.0);
    }
}

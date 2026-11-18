//! Post-breakdown conduction with a surviving barrier: an ohmic conductive
//! path in series with a residual interface or dielectric barrier between
//! dissimilar electrodes (milestone M4, issue #590).
//!
//! The specification is `docs/design/m4-post-breakdown-barrier.md`. Read it
//! first: it says what is measured, what is fitted and what is assumed.
//!
//! The spot laws of [`super::qpc`] are exactly odd in the contact voltage.
//! This module adds an optional law whose I–V is not: the barrier element is
//! a **caller-supplied measured I–V table** with explicit validity bounds, in
//! series with an ohmic path of resistance `R_path`. No predictive law for how
//! the barrier evolves is taken from a source that was read, so none is
//! implemented (design note section 3); the output says so through
//! [`BarrierTable::provenance`].
//!
//! # The series solve
//!
//! The barrier table is piecewise linear in the barrier voltage `V_b` with
//! strictly increasing current `I_b(V_b)`. The terminal voltage is
//! `V = V_b + R_path I_b(V_b)`, which is strictly increasing in `V_b`, so a
//! given `V` has exactly one root. It is piecewise linear as well, so the root
//! is found in closed form on the one segment that brackets `V`; there is no
//! iteration and no step size. A `V` that needs a barrier voltage outside the
//! table bounds is [`PostBreakdownError::OutOfDomain`], never an
//! extrapolation.
//!
//! The same current flows through both elements (continuity), and the powers
//! `I V_path` and `I V_b` sum to `I V` up to rounding.
//!
//! # What this module does not do
//!
//! It does not evolve the barrier with stress (design note section 3), carry a
//! state through the transient of [`crate::compliance`], or reproduce a
//! measured data set. Those are later stages of #590.

use std::fmt;

use super::qpc::ohmic_current;
use super::qpc::QpcError;

/// Errors of the post-breakdown barrier law.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PostBreakdownError {
    /// The path resistance is not finite and strictly positive, in ohm.
    InvalidPathResistance(f64),
    /// The terminal voltage is not finite, in V.
    InvalidVoltage(f64),
    /// The table has fewer than two points.
    TableTooShort(usize),
    /// A table entry is not finite.
    NonFiniteEntry,
    /// The table voltages are not strictly increasing.
    VoltagesNotIncreasing,
    /// The table currents are not strictly increasing, so the barrier is not
    /// a passive element with a unique series solve.
    CurrentsNotIncreasing,
    /// The table has no point at `V = 0` with `I = 0`: equilibrium would
    /// carry current.
    NoEquilibriumPoint,
    /// The relative uncertainty is not finite and non-negative.
    InvalidUncertainty(f64),
    /// The provenance text is empty.
    EmptyProvenance,
    /// The voltage needs a barrier voltage outside the table bounds
    /// `[lo, hi]`.
    OutOfDomain {
        /// The terminal voltage asked for, in V.
        v: f64,
        /// The lowest terminal voltage the table covers, in V.
        lo: f64,
        /// The highest terminal voltage the table covers, in V.
        hi: f64,
    },
    /// The ohmic limit failed.
    Ohmic(QpcError),
}

impl fmt::Display for PostBreakdownError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidPathResistance(r) => {
                write!(f, "path resistance {r} ohm is not finite and positive")
            }
            Self::InvalidVoltage(v) => write!(f, "terminal voltage {v} V is not finite"),
            Self::TableTooShort(n) => write!(f, "barrier table has {n} points, need at least 2"),
            Self::NonFiniteEntry => write!(f, "barrier table has a non-finite entry"),
            Self::VoltagesNotIncreasing => {
                write!(f, "barrier table voltages are not strictly increasing")
            }
            Self::CurrentsNotIncreasing => {
                write!(f, "barrier table currents are not strictly increasing")
            }
            Self::NoEquilibriumPoint => {
                write!(f, "barrier table has no point at V = 0 with I = 0")
            }
            Self::InvalidUncertainty(u) => {
                write!(f, "relative uncertainty {u} is not finite and non-negative")
            }
            Self::EmptyProvenance => write!(f, "barrier table provenance is empty"),
            Self::OutOfDomain { v, lo, hi } => write!(
                f,
                "terminal voltage {v} V is outside the table's validity range [{lo}, {hi}] V"
            ),
            Self::Ohmic(e) => write!(f, "ohmic limit: {e}"),
        }
    }
}

impl std::error::Error for PostBreakdownError {}

impl From<QpcError> for PostBreakdownError {
    fn from(e: QpcError) -> Self {
        Self::Ohmic(e)
    }
}

/// A caller-supplied measured I–V table of the surviving barrier, with its
/// provenance and uncertainty (design note section 3).
///
/// The table is `(V_b, I_b)` pairs in V and A, strictly increasing in both,
/// containing the point `(0, 0)`. Its first and last voltages are the
/// validity bounds: nothing outside them is evaluated.
#[derive(Debug, Clone, PartialEq)]
pub struct BarrierTable {
    points: Vec<(f64, f64)>,
    provenance: String,
    rel_uncertainty: f64,
}

impl BarrierTable {
    /// Builds a table.
    ///
    /// `provenance` says where the pairs come from (a measurement and its
    /// conditions, or `assumed: <reason>`); `rel_uncertainty` is the relative
    /// standard uncertainty of the currents, retained and reported, not
    /// propagated.
    ///
    /// # Errors
    ///
    /// See [`PostBreakdownError`]: fewer than two points, a non-finite entry,
    /// voltages or currents not strictly increasing, no `(0, 0)` point, an
    /// invalid uncertainty or an empty provenance.
    pub fn new(
        points: Vec<(f64, f64)>,
        provenance: impl Into<String>,
        rel_uncertainty: f64,
    ) -> Result<Self, PostBreakdownError> {
        let provenance = provenance.into();
        if points.len() < 2 {
            return Err(PostBreakdownError::TableTooShort(points.len()));
        }
        if points
            .iter()
            .any(|&(v, i)| !(v.is_finite() && i.is_finite()))
        {
            return Err(PostBreakdownError::NonFiniteEntry);
        }
        if points.windows(2).any(|w| w[1].0 <= w[0].0) {
            return Err(PostBreakdownError::VoltagesNotIncreasing);
        }
        if points.windows(2).any(|w| w[1].1 <= w[0].1) {
            return Err(PostBreakdownError::CurrentsNotIncreasing);
        }
        if !points.iter().any(|&(v, i)| v == 0.0 && i == 0.0) {
            return Err(PostBreakdownError::NoEquilibriumPoint);
        }
        if !(rel_uncertainty.is_finite() && rel_uncertainty >= 0.0) {
            return Err(PostBreakdownError::InvalidUncertainty(rel_uncertainty));
        }
        if provenance.trim().is_empty() {
            return Err(PostBreakdownError::EmptyProvenance);
        }
        Ok(Self {
            points,
            provenance,
            rel_uncertainty,
        })
    }

    /// The table with the electrodes swapped: `I'(V) = −I(−V)`.
    #[must_use]
    pub fn mirrored(&self) -> Self {
        let points = self.points.iter().rev().map(|&(v, i)| (-v, -i)).collect();
        Self {
            points,
            provenance: self.provenance.clone(),
            rel_uncertainty: self.rel_uncertainty,
        }
    }

    /// The terminal-voltage bounds `(f(first), f(last))` of the series solve
    /// with path resistance `r` (`f = V_b + r I_b`), in V.
    pub(crate) fn series_bounds(&self, r: f64) -> (f64, f64) {
        let f = |&(vb, ib): &(f64, f64)| vb + r * ib;
        (f(&self.points[0]), f(&self.points[self.points.len() - 1]))
    }

    /// The series solve at terminal voltage `v` with path resistance `r`:
    /// `(I, V_b)`. The one implementation behind [`PathBarrierSpot::at`] and
    /// the transient of `crate::compliance`, where `r` follows the growing
    /// path.
    ///
    /// # Errors
    ///
    /// [`PostBreakdownError::OutOfDomain`] if `v` needs a barrier voltage
    /// outside the table bounds.
    pub(crate) fn series_at(&self, r: f64, v: f64) -> Result<(f64, f64), PostBreakdownError> {
        if v == 0.0 {
            return Ok((0.0, 0.0));
        }
        // f_k = V_b,k + R I_b,k: strictly increasing at the knots.
        let f = |&(vb, ib): &(f64, f64)| vb + r * ib;
        let pts = &self.points;
        let (lo, hi) = self.series_bounds(r);
        if v < lo || v > hi {
            return Err(PostBreakdownError::OutOfDomain { v, lo, hi });
        }
        // First knot with f > v, clamped so that [k-1, k] is a valid segment.
        let k = pts.partition_point(|p| f(p) <= v).clamp(1, pts.len() - 1);
        let (p0, p1) = (pts[k - 1], pts[k]);
        let t = (v - f(&p0)) / (f(&p1) - f(&p0));
        Ok((p0.1 + t * (p1.1 - p0.1), p0.0 + t * (p1.0 - p0.0)))
    }

    /// The validity bounds `(V_lo, V_hi)` on the barrier voltage, in V.
    #[must_use]
    pub fn bounds(&self) -> (f64, f64) {
        (self.points[0].0, self.points[self.points.len() - 1].0)
    }

    /// Where the table came from, as given.
    #[must_use]
    pub fn provenance(&self) -> &str {
        &self.provenance
    }

    /// The relative standard uncertainty of the currents, as given.
    #[must_use]
    pub const fn rel_uncertainty(&self) -> f64 {
        self.rel_uncertainty
    }
}

/// One operating point of the spot, with the division between its elements.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpotPoint {
    /// The terminal voltage across path and barrier, in V.
    pub v_total: f64,
    /// The current through both elements, in A.
    pub current: f64,
    /// The voltage across the ohmic path, in V.
    pub v_path: f64,
    /// The voltage across the barrier, in V (zero with no barrier).
    pub v_barrier: f64,
    /// The power in the path, `I V_path`, in W.
    pub power_path: f64,
    /// The power in the barrier, `I V_b`, in W.
    pub power_barrier: f64,
    /// Whether the barrier's transport law is inside its validity range.
    /// Always `true` in a returned point: leaving the range is an error.
    pub barrier_in_range: bool,
    /// Whether the ohmic path is inside its validity range. The path has no
    /// declared bound, so this is always `true`; it is carried so that every
    /// transport law has a flag.
    pub path_in_range: bool,
}

/// The two polarities of the spot at one voltage magnitude, with provenance.
#[derive(Debug, Clone, PartialEq)]
pub struct PolarityReport {
    /// The operating point at `+V`.
    pub plus: SpotPoint,
    /// The operating point at `−V`.
    pub minus: SpotPoint,
    /// `I(+V) / |I(−V)|`, the forward/reverse ratio; `None` at `V = 0`.
    pub ratio: Option<f64>,
    /// How the barrier law was obtained; `None` with no barrier.
    pub provenance: Option<String>,
    /// The relative uncertainty of the barrier currents; `None` with no
    /// barrier.
    pub rel_uncertainty: Option<f64>,
}

/// An ohmic path in series with an optional surviving barrier.
///
/// With no barrier it is the ohmic spot of [`ohmic_current`] exactly.
#[derive(Debug, Clone, PartialEq)]
pub struct PathBarrierSpot {
    r_path: f64,
    barrier: Option<BarrierTable>,
}

impl PathBarrierSpot {
    /// Builds the spot from the path resistance `R_path` (ohm, `> 0`) and the
    /// barrier, if one survives.
    ///
    /// # Errors
    ///
    /// [`PostBreakdownError::InvalidPathResistance`] unless `R_path` is finite
    /// and strictly positive.
    pub fn new(r_path: f64, barrier: Option<BarrierTable>) -> Result<Self, PostBreakdownError> {
        if !(r_path.is_finite() && r_path > 0.0) {
            return Err(PostBreakdownError::InvalidPathResistance(r_path));
        }
        Ok(Self { r_path, barrier })
    }

    /// The path resistance `R_path`, in ohm.
    #[must_use]
    pub const fn r_path(&self) -> f64 {
        self.r_path
    }

    /// The surviving barrier, if any.
    #[must_use]
    pub const fn barrier(&self) -> Option<&BarrierTable> {
        self.barrier.as_ref()
    }

    /// The same spot with the electrodes swapped (the barrier mirrored).
    #[must_use]
    pub fn mirrored(&self) -> Self {
        Self {
            r_path: self.r_path,
            barrier: self.barrier.as_ref().map(BarrierTable::mirrored),
        }
    }

    /// The operating point at the terminal voltage `v` (V).
    ///
    /// # Errors
    ///
    /// [`PostBreakdownError::InvalidVoltage`] for a non-finite `v`,
    /// [`PostBreakdownError::OutOfDomain`] if `v` needs a barrier voltage
    /// outside the table bounds, and [`PostBreakdownError::Ohmic`] from the
    /// ohmic limit.
    pub fn at(&self, v: f64) -> Result<SpotPoint, PostBreakdownError> {
        if !v.is_finite() {
            return Err(PostBreakdownError::InvalidVoltage(v));
        }
        let Some(table) = &self.barrier else {
            let current = ohmic_current(self.r_path, v)?;
            return Ok(point(v, current, v, 0.0));
        };
        if v == 0.0 {
            return Ok(point(0.0, 0.0, 0.0, 0.0));
        }
        let (current, v_barrier) = table.series_at(self.r_path, v)?;
        Ok(point(v, current, current * self.r_path, v_barrier))
    }

    /// The report at `+v` and `−v`, `v ≥ 0`.
    ///
    /// # Errors
    ///
    /// As [`Self::at`], for either polarity.
    pub fn polarity_report(&self, v: f64) -> Result<PolarityReport, PostBreakdownError> {
        let v = v.abs();
        let plus = self.at(v)?;
        let minus = self.at(-v)?;
        let ratio = (v != 0.0).then(|| plus.current / minus.current.abs());
        Ok(PolarityReport {
            plus,
            minus,
            ratio,
            provenance: self.barrier.as_ref().map(|b| b.provenance.clone()),
            rel_uncertainty: self.barrier.as_ref().map(|b| b.rel_uncertainty),
        })
    }
}

fn point(v_total: f64, current: f64, v_path: f64, v_barrier: f64) -> SpotPoint {
    SpotPoint {
        v_total,
        current,
        v_path,
        v_barrier,
        power_path: current * v_path,
        power_barrier: current * v_barrier,
        barrier_in_range: true,
        path_in_range: true,
    }
}

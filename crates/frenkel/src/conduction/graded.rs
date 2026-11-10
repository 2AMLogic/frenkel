//! Graded layers: a layer whose barrier offset, tunnelling mass and relative
//! permittivity vary with position (design note `docs/design/m4-conduction.md`
//! section 13, #445).
//!
//! A graded layer is not a new integrator. It is expanded into many thin
//! uniform [`ConductionLayer`]s, each carrying the value of the three
//! quantities at its midpoint, and the expansion is handed to
//! [`crate::fields::solve_stack`] and [`crate::conduction::PotentialProfile::new`] like any other
//! stack. Two consequences:
//!
//! - The field is consistent with the varying permittivity because the stack
//!   solve enforces continuity of `D = ε0 ε_r(z) E` across every thin
//!   sub-layer. Without space charge `D` is the same in all of them, so
//!   `E(z) = D / (ε0 ε_r(z))` and `∫E dz = V` holds exactly for the sum over
//!   sub-layers (the textbook series-capacitor result, \[textbook\]).
//! - The WKB exponent, the Tsu–Esaki supply and the quadrature are the
//!   existing ones, unchanged.
//!
//! The profile of a quantity across the layer is the quadratic
//!
//! ```text
//! f(s) = start + (end − start) s + 4 bow s (1 − s),   s = (z − z0) / t ∈ [0, 1]
//! ```
//!
//! which is linear for `bow = 0`, and for `start = end` a symmetric parabolic
//! crest (`bow > 0`) or sag (`bow < 0`) with extremum `start + bow` at the
//! middle. A nonzero `bow` against `end − start` reverses the gradient inside
//! the layer. The form is a modelling choice, not a published law: the choice
//! of grading is the caller's, and each value is `Source::Assumed` unless the
//! caller says otherwise.
//!
//! # Discretisation error
//!
//! A sub-layer is uniform, so the band edge is a staircase with step
//! `|ΔE| / n` per sub-layer. Sampling at the midpoint makes the quantity
//! second-order accurate in the sub-layer width, but the staircase in the WKB
//! exponent converges at first order in `1 / n` near a turning point. The
//! convergence is tested in `tests/conduction_graded.rs`; the caller picks
//! `sub_pieces`.

use crate::conduction::{ConductionError, ConductionLayer};
use crate::fields::Layer;
use crate::parameter::Source;

/// A quantity varying across a layer as a quadratic in the fractional
/// position `s ∈ [0, 1]`. See the module docs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Grading {
    /// Value at the `z`-lower face of the layer.
    pub start: f64,
    /// Value at the `z`-upper face of the layer.
    pub end: f64,
    /// Parabolic part: the departure from the straight line at the middle.
    pub bow: f64,
}

impl Grading {
    /// A constant `value` (zero gradient).
    #[must_use]
    pub const fn uniform(value: f64) -> Self {
        Self {
            start: value,
            end: value,
            bow: 0.0,
        }
    }

    /// A straight line from `start` to `end`.
    #[must_use]
    pub const fn linear(start: f64, end: f64) -> Self {
        Self {
            start,
            end,
            bow: 0.0,
        }
    }

    /// A symmetric parabola with `edge` at both faces and `edge + bow` at the
    /// middle.
    #[must_use]
    pub const fn parabolic(edge: f64, bow: f64) -> Self {
        Self {
            start: edge,
            end: edge,
            bow,
        }
    }

    /// The value at fractional position `s`.
    #[must_use]
    pub fn at(&self, s: f64) -> f64 {
        self.start + (self.end - self.start) * s + 4.0 * self.bow * s * (1.0 - s)
    }

    fn is_finite(&self) -> bool {
        self.start.is_finite() && self.end.is_finite() && self.bow.is_finite()
    }
}

/// One graded layer: thickness, three [`Grading`]s and the number of uniform
/// sub-layers it is expanded into.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GradedLayer {
    thickness: f64,
    affinity_ev: Grading,
    mass_ratio: Grading,
    eps_r: Grading,
    sub_pieces: usize,
    source: Source,
}

impl GradedLayer {
    /// A graded layer of total `thickness` (m).
    ///
    /// `affinity_ev` is the barrier offset in eV, `mass_ratio` the tunnelling
    /// mass in units of `m0` and `eps_r` the relative permittivity.
    /// `sub_pieces` is the number of uniform sub-layers (at least 1). `source`
    /// labels the offset and mass of every sub-layer.
    ///
    /// # Errors
    ///
    /// [`ConductionError::InvalidThickness`] for a thickness that is not
    /// finite and positive, and [`ConductionError::InvalidParameter`] for
    /// `sub_pieces = 0` or a non-finite grading.
    pub fn new(
        thickness: f64,
        affinity_ev: Grading,
        mass_ratio: Grading,
        eps_r: Grading,
        sub_pieces: usize,
        source: Source,
    ) -> Result<Self, ConductionError> {
        if !(thickness.is_finite() && thickness > 0.0) {
            return Err(ConductionError::InvalidThickness {
                layer: 0,
                thickness,
            });
        }
        if sub_pieces == 0 {
            return Err(ConductionError::InvalidParameter {
                name: "sub_pieces",
                value: 0.0,
            });
        }
        for (name, g) in [
            ("affinity_ev", affinity_ev),
            ("mass_ratio", mass_ratio),
            ("eps_r", eps_r),
        ] {
            if !g.is_finite() {
                return Err(ConductionError::InvalidParameter {
                    name,
                    value: f64::NAN,
                });
            }
        }
        Ok(Self {
            thickness,
            affinity_ev,
            mass_ratio,
            eps_r,
            sub_pieces,
            source,
        })
    }

    /// The number of uniform sub-layers.
    #[must_use]
    pub const fn sub_pieces(&self) -> usize {
        self.sub_pieces
    }

    /// Expands into `sub_pieces` equal-thickness uniform layers, each with the
    /// three quantities sampled at its midpoint, in increasing `z`.
    ///
    /// # Errors
    ///
    /// [`ConductionError::InvalidParameter`] when the permittivity at a
    /// midpoint is not strictly positive, and
    /// [`ConductionError::InvalidEffectiveMass`] for a mass that is not.
    pub fn expand(&self) -> Result<Vec<ConductionLayer>, ConductionError> {
        let n = self.sub_pieces;
        let t = self.thickness / n as f64;
        (0..n)
            .map(|k| {
                let s = (k as f64 + 0.5) / n as f64;
                let eps = self.eps_r.at(s);
                if !(eps.is_finite() && eps > 0.0) {
                    return Err(ConductionError::InvalidParameter {
                        name: "eps_r",
                        value: eps,
                    });
                }
                ConductionLayer::from_ev(
                    Layer::new(t, eps),
                    self.affinity_ev.at(s),
                    self.source,
                    self.mass_ratio.at(s),
                    self.source,
                )
            })
            .collect()
    }
}

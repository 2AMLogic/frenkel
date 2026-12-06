//! Post-breakdown conduction of the broken spot: the quantum point contact
//! (QPC) and the choice between the QPC and an ohmic spot (milestone M4).
//!
//! The specification is `docs/design/m4-conduction.md`, sections 3.1 and 3.2.
//! The spot is not a column: it has no `z` coordinate, no potential profile
//! and no defects, so it does not use the per-column [`super::Conduction`]
//! trait. It is plain functions of the voltage `V_c` across the contact,
//! returning a current in A:
//!
//! - [`QuantumPointContact::current`]: the Landauer current `I_QPC(V_c)` of
//!   `N` modes through a barrier with a logistic transmission.
//! - [`ohmic_current`]: `I = V_c / R_spot`.
//! - [`BranchThreshold::select`]: which of the two applies, from the spot's
//!   conductance, `Qpc` if `G_spot < g_c G0` and `Ohmic` otherwise.
//!
//! # What this module does not do
//!
//! The spot sits in series with a resistance `R_s` (electrodes and access
//! region), so the terminal voltage is `V = V_c + I R_s`. That series element,
//! its bracketed solve and the voltage- and current-driven modes are built
//! once, in [`super::stack`] (#18; design note section 4, "Series element
//! and drive modes"). Nothing here takes `R_s` or finds a root: both branches
//! are evaluated at a given `V_c`. The spot's growth, and which breakdown mode
//! occurred, are M5's (design note section 3.2, decision #41). The `Qpc` or
//! `Ohmic` branch is a choice between two formulas, not a breakdown mode.
//!
//! # The QPC current
//!
//! Zero temperature, a symmetric split of the bias between the two electrodes
//! (their Fermi levels at `E_F ± q V_c / 2`), `N` modes in parallel, each with
//! the logistic transmission of a smooth barrier of height `Φ` and curvature
//! `α`, `T(E) = 1 / (1 + exp(−α (E − Φ)))`. The Landauer integral over the
//! bias window is closed form:
//!
//! ```text
//! I_QPC(V_c) = (2 q N / (h α)) · ln[ (1 + e^{α (E_F − Φ + q V_c/2)})
//!                                  / (1 + e^{α (E_F − Φ − q V_c/2)}) ]
//! G0 = 2 q² / h
//! ```
//!
//! with `h = 2π ħ` from [`constants::HBAR`] and `q` from
//! [`constants::ELEMENTARY_CHARGE`]. The spin factor 2 is included, so for
//! `α → ∞` each open mode carries `G0`.
//!
//! `E_F` and `Φ` enter only through their difference, so they cannot be set
//! apart and one parameter replaces them: `phi_rel = Φ − E_F` (J), the height
//! of the barrier top above the Fermi level at zero bias. Write
//! `x = α (E_F − Φ) = −α · phi_rel` and `u = α q V_c / 2`. Then
//!
//! - the zero-bias conductance is `N G0 σ(x)`, with `σ(x) = 1/(1 + e^{−x})`
//!   (the derivative of the closed form at `V_c = 0`;
//!   [`QuantumPointContact::zero_bias_conductance`]);
//! - `I_QPC` is exactly odd in `V_c` (the symmetric split) and `0` at
//!   `V_c = 0`;
//! - `I_QPC` is strictly increasing in `V_c`: its derivative is
//!   `(N G0 / 2) (σ(x + u) + σ(x − u)) > 0` for `N > 0`. So the series solve
//!   of [`super::stack`] (#18), `V = V_c + I_QPC(V_c) R_s` with `R_s ≥ 0`, has exactly one root;
//! - for a deep barrier (`e^{x + u} ≪ 1`) it tends to
//!   `I0 sinh(α_V V_c)` with `I0 = (4 q N / (h α)) e^{x}` and `α_V = α q / 2`,
//!   with a relative error of first order in `e^{x + u}` (design note 3.1,
//!   settled in #37); for an open barrier (`x ≫ u`) it tends to the ohmic
//!   `N G0 V_c`.
//!
//! The current has the sign of `V_c`. The sign of the terminal current is
//! fixed at the stack-I–V level (#18; design note section 9, open question 6).
//!
//! ## Numerics
//!
//! The bracket is evaluated without overflow or cancellation for any finite
//! `x` and `u`. With `u = |α q V_c / 2|` and `L(x, u)` the logarithm above:
//!
//! - if `x + u ≤ 0` (the whole window below the barrier top),
//!   `L = ln_1p( e^{x+u} (1 − e^{−2u}) / (1 + e^{x−u}) )`, every exponential at
//!   most 1 and no difference of nearly equal numbers;
//! - if `x − u ≥ 0` (the whole window above it), `L(x, u) = 2u − L(−x, u)`,
//!   which reduces to the first case;
//! - otherwise `L = l(x + u) − l(x − u)` with
//!   `l(y) = ln(1 + e^y) = max(y, 0) + ln_1p(e^{−|y|})`.
//!
//! The sign of `V_c` is applied last, so `I_QPC(−V_c) = −I_QPC(V_c)` holds
//! bit for bit, and `V_c = 0` gives exactly `0.0`. There is no quadrature and
//! no root finder.
//!
//! # Sources
//!
//! Citation marks as in `CONTRIBUTING.md`, "Citation marks".
//!
//! - The Landauer formula for a two-terminal constriction: \[textbook\],
//!   derived in the design note, section 3.1.
//! - The closed form above and its `sinh` limit: \[re-derived\] in the design
//!   note, section 3.1 (#37).
//! - E. Miranda and J. Suñé, "Electron transport through broken down
//!   ultra-thin SiO2 layers in MOS devices", Microelectron. Reliab. 44, 1
//!   (2004), doi:10.1016/j.microrel.2003.08.005: \[unchecked\]. The full text
//!   was not obtainable in #16 (no open-access copy); only the bibliographic
//!   record was seen. No equation number is claimed from it.
//! - S. Lombardo, J. H. Stathis, B. P. Linder, K. L. Pey, F. Palumbo and
//!   C. H. Tung, "Dielectric breakdown mechanisms in gate oxides",
//!   J. Appl. Phys. 98, 121301 (2005),
//!   doi:10.1063/1.2147714: \[read\] (#702). It motivates two conduction
//!   branches (a low-conductance nonlinear spot and a nearly ohmic one) and
//!   no more: p. 121301-30 lists the candidate spot models, among them "a
//!   quantum point contact whose size is smaller than the Fermi wavelength
//!   of the cathode electrons", without a criterion for switching between
//!   them. So it gives no better cut-off than a conductance threshold and
//!   `g_c` stays `assumed`.
//!
//! No parameter here has a sourced value: `N`, `phi_rel`, `α` and `g_c` are
//! caller inputs, `assumed` until a paper is read (provenance rows for the
//! illustrative values used in tests are in `docs/data-provenance.md`).
//! [`CONDUCTANCE_QUANTUM`] is computed from CODATA constants.
//!
//! # Determinism
//!
//! Every type is plain `Copy` data with no interior mutability, and every
//! function is pure, so the result does not depend on the thread count.
//!
//! ```
//! use frenkel::conduction::qpc::{BranchThreshold, QuantumPointContact, SpotBranch, CONDUCTANCE_QUANTUM};
//! use frenkel::constants::ELEMENTARY_CHARGE;
//! use frenkel::parameter::Parameter;
//!
//! // Illustrative (assumed) values: one mode, barrier 0.1 eV above E_F,
//! // curvature 20 per eV, cut-off at one G0.
//! let ev = ELEMENTARY_CHARGE.value();
//! let qpc = QuantumPointContact::new(
//!     Parameter::assumed(1.0, "1"),
//!     Parameter::assumed(0.1 * ev, "J"),
//!     Parameter::assumed(20.0 / ev, "1/J"),
//! )
//! .unwrap();
//! let i = qpc.current(0.2).unwrap();
//! assert!(i > 0.0);
//! assert_eq!(qpc.current(-0.2).unwrap(), -i);
//! assert_eq!(qpc.current(0.0).unwrap(), 0.0);
//!
//! let cut = BranchThreshold::new(Parameter::assumed(1.0, "1")).unwrap();
//! let g0 = CONDUCTANCE_QUANTUM.value();
//! assert_eq!(cut.select(0.5 * g0).unwrap(), SpotBranch::Qpc);
//! assert_eq!(cut.select(2.0 * g0).unwrap(), SpotBranch::Ohmic);
//! ```

use std::f64::consts::PI;
use std::fmt;

use crate::conduction::softplus;
use crate::constants;
use crate::parameter::{Parameter, Source, UnitMismatch};

/// The conductance quantum `G0 = 2 q² / h = q² / (π ħ)`, in S.
///
/// Computed from [`constants::ELEMENTARY_CHARGE`] and [`constants::HBAR`]
/// (CODATA 2022, both exact in the SI), so it is exact up to `f64` rounding.
/// Design note section 3.1; provenance row in `docs/data-provenance.md`.
pub const CONDUCTANCE_QUANTUM: Parameter = Parameter::new(
    constants::ELEMENTARY_CHARGE.value() * constants::ELEMENTARY_CHARGE.value()
        / (PI * constants::HBAR.value()),
    "S",
    Source::Formula("docs/design/m4-conduction.md s3.1"),
    Some(0.0),
);

/// Relative tolerance on [`CONDUCTANCE_QUANTUM`] against `2 q^2 / h`: both are
/// computed from the same exact constants, so they agree to rounding. Shared
/// by the unit test, `crates/frenkel/tests/conduction_qpc.rs` and the
/// validation report. Numerical, not physical.
pub const CONDUCTANCE_QUANTUM_REL_TOL: f64 = 1e-15;

/// Relative tolerance on the zero-bias conductance `I(V) / V` read at
/// `u =` [`ZERO_BIAS_U`] against `N G0 sigma(x)`; the difference is `O(u^2)`
/// (`crates/frenkel/tests/conduction_qpc.rs`). Numerical, not physical.
pub const ZERO_BIAS_REL_TOL: f64 = 1e-9;

/// Mode counts of the zero-bias check. Illustrative, `assumed`.
pub const ZERO_BIAS_MODES: [f64; 3] = [1.0, 2.0, 2.5];

/// Barrier arguments `x = alpha (E_F - Phi)` of the zero-bias check.
/// Illustrative, `assumed`.
pub const ZERO_BIAS_X: [f64; 8] = [-12.0, -6.0, -2.0, -0.3, 0.0, 0.7, 3.0, 9.0];

/// Barrier curvature of the zero-bias check, in 1/eV. Illustrative,
/// `assumed`.
pub const ZERO_BIAS_ALPHA_PER_EV: f64 = 20.0;

/// The window `u = alpha q V / 2` at which the zero-bias check reads the
/// conductance.
pub const ZERO_BIAS_U: f64 = 1e-6;

/// Why a spot model could not be built or a current not evaluated.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum QpcError {
    /// A [`Parameter`] carries a unit label other than the one expected.
    WrongUnit(UnitMismatch),
    /// The mode count `N` is negative.
    InvalidModes(f64),
    /// The curvature `α` is not strictly positive, in 1/J.
    InvalidCurvature(f64),
    /// The cut-off `g_c` is not strictly positive (units of `G0`).
    InvalidCutoff(f64),
    /// The contact voltage is not finite, in V.
    InvalidVoltage(f64),
    /// The spot conductance is not finite or is negative, in S.
    InvalidSpotConductance(f64),
    /// The spot resistance is not finite and strictly positive, in ohm.
    InvalidSpotResistance(f64),
    /// The current came out non-finite (an input beyond the range of `f64`).
    NonFiniteResult,
}

impl fmt::Display for QpcError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::WrongUnit(e) => fmt::Display::fmt(&e, f),
            Self::InvalidModes(n) => write!(f, "mode count {n} is negative"),
            Self::InvalidCurvature(a) => {
                write!(f, "barrier curvature {a} 1/J is not strictly positive")
            }
            Self::InvalidCutoff(g) => {
                write!(f, "cut-off g_c = {g} G0 is not strictly positive")
            }
            Self::InvalidVoltage(v) => write!(f, "contact voltage {v} V is not finite"),
            Self::InvalidSpotConductance(g) => {
                write!(f, "spot conductance {g} S is not finite and non-negative")
            }
            Self::InvalidSpotResistance(r) => {
                write!(f, "spot resistance {r} ohm is not finite and positive")
            }
            Self::NonFiniteResult => write!(f, "the spot current is not finite"),
        }
    }
}

impl std::error::Error for QpcError {}

impl From<UnitMismatch> for QpcError {
    fn from(e: UnitMismatch) -> Self {
        Self::WrongUnit(e)
    }
}

/// A quantum point contact: `N` modes through a barrier with a logistic
/// transmission (design note section 3.1). See the module documentation for
/// the formula, its assumptions and its sources.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct QuantumPointContact {
    modes: Parameter,
    phi_rel: Parameter,
    alpha: Parameter,
}

impl QuantumPointContact {
    /// Builds a contact.
    ///
    /// - `modes`: the number of conducting modes `N`, unit `"1"`, `≥ 0`. It
    ///   is a real number (an effective mode count); `0` gives zero current.
    /// - `phi_rel`: `Φ − E_F`, the barrier top above the Fermi level at zero
    ///   bias, unit `"J"`, any sign (negative is an open barrier).
    /// - `alpha`: the curvature `α` of the logistic transmission, unit
    ///   `"1/J"`, `> 0`. Large `α` is a sharp barrier.
    ///
    /// # Errors
    ///
    /// [`QpcError::WrongUnit`] for a wrong unit label,
    /// [`QpcError::InvalidModes`] for a negative `N` and
    /// [`QpcError::InvalidCurvature`] for `α ≤ 0`.
    pub fn new(modes: Parameter, phi_rel: Parameter, alpha: Parameter) -> Result<Self, QpcError> {
        modes.expect_unit("modes", "1")?;
        phi_rel.expect_unit("phi_rel", "J")?;
        alpha.expect_unit("alpha", "1/J")?;
        if modes.value() < 0.0 {
            return Err(QpcError::InvalidModes(modes.value()));
        }
        if alpha.value() <= 0.0 {
            return Err(QpcError::InvalidCurvature(alpha.value()));
        }
        Ok(Self {
            modes,
            phi_rel,
            alpha,
        })
    }

    /// The mode count `N`.
    #[must_use]
    pub const fn modes(&self) -> Parameter {
        self.modes
    }

    /// `phi_rel = Φ − E_F`, in J.
    #[must_use]
    pub const fn phi_rel(&self) -> Parameter {
        self.phi_rel
    }

    /// The curvature `α`, in 1/J.
    #[must_use]
    pub const fn alpha(&self) -> Parameter {
        self.alpha
    }

    /// `x = α (E_F − Φ) = −α · phi_rel`, dimensionless. May be infinite for
    /// extreme inputs, which [`Self::current`] treats as a fully closed or
    /// fully open barrier.
    fn x(&self) -> f64 {
        -self.alpha.value() * self.phi_rel.value()
    }

    /// The zero-bias conductance `N G0 σ(α (E_F − Φ))`, in S, the derivative
    /// of [`Self::current`] at `V_c = 0`. With `α (E_F − Φ)` large and
    /// positive it tends to `N G0`; large and negative, to zero.
    #[must_use]
    pub fn zero_bias_conductance(&self) -> f64 {
        self.modes.value() * CONDUCTANCE_QUANTUM.value() * logistic(self.x())
    }

    /// The current `I_QPC(V_c)`, in A, through the contact at the voltage
    /// `V_c` (V) across it. Exactly odd in `V_c`, `0.0` at `V_c = 0`, and
    /// strictly increasing for `N > 0`; see the module documentation.
    ///
    /// # Errors
    ///
    /// [`QpcError::InvalidVoltage`] for a non-finite `V_c`, and
    /// [`QpcError::NonFiniteResult`] if the current overflows `f64`.
    pub fn current(&self, v_c: f64) -> Result<f64, QpcError> {
        if !v_c.is_finite() {
            return Err(QpcError::InvalidVoltage(v_c));
        }
        let q = constants::ELEMENTARY_CHARGE.value();
        let alpha = self.alpha.value();
        let u = alpha * q * v_c.abs() / 2.0;
        // 2 q N / (h α) with h = 2π ħ.
        let prefactor = q * self.modes.value() / (PI * constants::HBAR.value() * alpha);
        let magnitude = prefactor * window(self.x(), u);
        if !magnitude.is_finite() {
            return Err(QpcError::NonFiniteResult);
        }
        Ok(if v_c < 0.0 { -magnitude } else { magnitude })
    }
}

/// `σ(x) = 1 / (1 + e^{−x})`, without overflow for any `x`.
fn logistic(x: f64) -> f64 {
    if x >= 0.0 {
        1.0 / (1.0 + (-x).exp())
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

/// `ln[(1 + e^{x+u}) / (1 + e^{x−u})]` for `x + u ≤ 0`: every exponential is
/// at most 1, and the difference `e^{x+u} − e^{x−u}` is formed as
/// `e^{x+u} (1 − e^{−2u})` with `expm1`, so there is no cancellation.
fn window_below(x: f64, u: f64) -> f64 {
    let num = (x + u).exp() * -(-2.0 * u).exp_m1();
    (num / (1.0 + (x - u).exp())).ln_1p()
}

/// `L(x, u) = ln[(1 + e^{x+u}) / (1 + e^{x−u})]` for `u ≥ 0`, accurate for
/// all finite `x` and `u` (module documentation, "Numerics").
fn window(x: f64, u: f64) -> f64 {
    if u == 0.0 {
        0.0
    } else if x + u <= 0.0 {
        window_below(x, u)
    } else if x - u >= 0.0 {
        // ln(1 + e^y) = y + ln(1 + e^{−y}) on both terms.
        2.0 * u - window_below(-x, u)
    } else {
        softplus(x + u) - softplus(x - u)
    }
}

/// The current of an ohmic spot, `I = V_c / R_spot`, in A (design note
/// section 3.2). `R_spot` (ohm) is a plain input, produced by M5 from its
/// growth state.
///
/// # Errors
///
/// [`QpcError::InvalidSpotResistance`] unless `R_spot` is finite and strictly
/// positive, [`QpcError::InvalidVoltage`] for a non-finite `V_c`, and
/// [`QpcError::NonFiniteResult`] if the quotient overflows.
pub fn ohmic_current(r_spot: f64, v_c: f64) -> Result<f64, QpcError> {
    if !(r_spot.is_finite() && r_spot > 0.0) {
        return Err(QpcError::InvalidSpotResistance(r_spot));
    }
    if !v_c.is_finite() {
        return Err(QpcError::InvalidVoltage(v_c));
    }
    let i = v_c / r_spot;
    if i.is_finite() {
        Ok(i)
    } else {
        Err(QpcError::NonFiniteResult)
    }
}

/// The conduction law that applies to the spot (design note section 3.2).
///
/// A choice between two formulas at the spot's present conductance. It is
/// not a breakdown mode: those are M5's (decision #41).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum SpotBranch {
    /// The quantum point contact, [`QuantumPointContact::current`].
    Qpc,
    /// The ohmic spot, [`ohmic_current`].
    Ohmic,
}

/// The cut-off `g_c` between the two branches, in units of `G0`.
///
/// `g_c` has no sourced value: it is a modelling cut-off, `assumed`, and an
/// input (design note section 3.2). Whether Lombardo et al. (2005,
/// \[unchecked\]) give a better criterion than a conductance threshold is open;
/// see the module documentation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BranchThreshold {
    g_c: Parameter,
}

impl BranchThreshold {
    /// Builds the cut-off from `g_c` (unit `"1"`, in units of `G0`, `> 0`).
    ///
    /// # Errors
    ///
    /// [`QpcError::WrongUnit`] for a unit other than `"1"` and
    /// [`QpcError::InvalidCutoff`] for `g_c ≤ 0`.
    pub fn new(g_c: Parameter) -> Result<Self, QpcError> {
        g_c.expect_unit("g_c", "1")?;
        if g_c.value() <= 0.0 {
            return Err(QpcError::InvalidCutoff(g_c.value()));
        }
        Ok(Self { g_c })
    }

    /// The cut-off `g_c`, in units of `G0`.
    #[must_use]
    pub const fn g_c(&self) -> Parameter {
        self.g_c
    }

    /// The cut-off conductance `g_c · G0`, in S.
    #[must_use]
    pub fn conductance(&self) -> f64 {
        self.g_c.value() * CONDUCTANCE_QUANTUM.value()
    }

    /// The branch for a spot of small-signal conductance `G_spot` (S):
    /// [`SpotBranch::Qpc`] if `G_spot < g_c · G0`, [`SpotBranch::Ohmic`]
    /// otherwise. **A spot exactly at the cut-off, `G_spot == g_c · G0`
    /// (as computed by [`Self::conductance`]), is `Ohmic`.**
    ///
    /// # Errors
    ///
    /// [`QpcError::InvalidSpotConductance`] for a `G_spot` that is not finite
    /// or is negative. An invalid input is an error, never a branch.
    pub fn select(&self, g_spot: f64) -> Result<SpotBranch, QpcError> {
        if !(g_spot.is_finite() && g_spot >= 0.0) {
            return Err(QpcError::InvalidSpotConductance(g_spot));
        }
        Ok(if g_spot < self.conductance() {
            SpotBranch::Qpc
        } else {
            SpotBranch::Ohmic
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The plain formula. Its `ln` of a ratio near 1 carries an absolute
    /// error of a few `f64::EPSILON`, hence the absolute part of the
    /// tolerance below.
    fn window_direct(x: f64, u: f64) -> f64 {
        ((1.0 + (x + u).exp()) / (1.0 + (x - u).exp())).ln()
    }

    #[test]
    fn window_pieces_agree_with_the_direct_formula() {
        for &x in &[-6.0, -2.0, -0.5, 0.0, 0.3, 1.5, 4.0, 7.0] {
            for &u in &[0.01, 0.2, 0.5, 1.0, 3.0, 6.0, 9.0] {
                let (w, d) = (window(x, u), window_direct(x, u));
                assert!(
                    (w - d).abs() <= 1e-13 * d.abs() + 8.0 * f64::EPSILON,
                    "x={x} u={u}: {w} vs {d}"
                );
            }
        }
    }

    #[test]
    fn window_mirror_identity() {
        // L(x, u) + L(−x, u) = 2u, exactly as derived.
        for &x in &[-3.0, -0.4, 0.0, 0.4, 3.0] {
            for &u in &[0.1, 1.0, 5.0] {
                let s = window(x, u) + window(-x, u);
                assert!((s - 2.0 * u).abs() <= 1e-14 * 2.0 * u, "x={x} u={u}");
            }
        }
    }

    #[test]
    fn window_is_finite_at_extreme_arguments() {
        for &x in &[
            -1e300,
            -800.0,
            800.0,
            1e300,
            f64::NEG_INFINITY,
            f64::INFINITY,
        ] {
            for &u in &[1e-300, 1e-8, 1.0, 800.0] {
                let w = window(x, u);
                assert!(w.is_finite() && w >= 0.0, "x={x} u={u}: {w}");
            }
        }
        assert_eq!(window(f64::NEG_INFINITY, 1.0), 0.0);
        assert_eq!(window(f64::INFINITY, 1.0), 2.0);
    }

    #[test]
    fn logistic_limits() {
        assert_eq!(logistic(0.0), 0.5);
        assert_eq!(logistic(f64::INFINITY), 1.0);
        assert_eq!(logistic(f64::NEG_INFINITY), 0.0);
        assert!((logistic(-800.0)).is_finite());
    }

    #[test]
    fn conductance_quantum_is_two_q_squared_over_h() {
        let q = constants::ELEMENTARY_CHARGE.value();
        let h = 2.0 * PI * constants::HBAR.value();
        let g0 = 2.0 * q * q / h;
        assert!((CONDUCTANCE_QUANTUM.value() / g0 - 1.0).abs() < CONDUCTANCE_QUANTUM_REL_TOL);
        assert_eq!(CONDUCTANCE_QUANTUM.unit(), "S");
        // About 7.748e-5 S (1 / 12906.4 ohm).
        assert!((CONDUCTANCE_QUANTUM.value() - 7.748_091_7e-5).abs() < 1e-12);
    }

    #[test]
    fn errors_display() {
        let e = QpcError::InvalidSpotConductance(f64::NAN);
        assert!(e.to_string().contains("spot conductance"));
        let e = QpcError::WrongUnit(UnitMismatch {
            name: "alpha",
            expected: "1/J",
            found: "1/eV",
        });
        assert!(e.to_string().contains("alpha"));
    }
}

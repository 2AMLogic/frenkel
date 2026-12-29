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
//! - [`QuantumPointContact::coupled_current`] (opt-in, #857): the same
//!   barrier with its mode count set so that the zero-bias conductance is a
//!   grown conductance `G_BD`; see "The coupled contact".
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
//! # The coupled contact (#857)
//!
//! M5 grows a spot conductance `G_BD` (Miranda, Jiménez and Suñé 2011, Eq. 1,
//! as recorded in `docs/design/m5-thermal.md` section 2.1, \[read\] there) and
//! hands it to the spot as `G_spot`. On the fixed contact above, `G_spot`
//! only selects the branch; the current is the contact's own. The coupled
//! contact makes the grown conductance the contact's zero-bias conductance by
//! setting the mode count, the one parameter of the three that is geometric
//! (the width of the constriction), and keeping `phi_rel` and `alpha`:
//!
//! ```text
//! N(G_BD) = G_BD / (G0 sigma(x)),     x = -alpha phi_rel
//! I(V_c; G_BD) = (q N / (pi hbar alpha)) L(x, u) = G_BD V_c · L(x, u) / (2 u sigma(x))
//! ```
//!
//! with `L(x, u) = ln[(1 + e^{x+u}) / (1 + e^{x-u})]` as above. So, for every
//! finite `G_BD >= 0`:
//!
//! - the slope at zero bias is exactly `G_BD`
//!   ([`QuantumPointContact::coupled_differential_conductance`] at `V_c = 0`,
//!   `G_BD [sigma(x+u) + sigma(x-u)] / (2 sigma(x))`), as it is on the ohmic
//!   branch: `G_spot` is the small-signal conductance on both branches;
//! - `I` is exactly odd, `0.0` at `V_c = 0`, strictly increasing and `I > 0`
//!   for `V_c > 0` when `G_BD > 0`;
//! - the shape `F(x, u) = L / (2 u sigma(x))` does not depend on `G_BD`:
//!   `I = G_BD V_c F`. `F -> 1` as `u -> 0`, `F = sinh(u) / u` for a closed
//!   barrier (`x -> -inf`, the `sinh` limit above with `I0 = G_BD / alpha_V`)
//!   and `F = 1` for an open one (`x -> +inf`). Between, a barrier above
//!   `E_F` (`x < 0`) carries more than the ohmic `G_BD V_c` at finite bias
//!   for the same zero-bias conductance, by a factor that grows with `u`.
//!
//! [`QuantumPointContact::coupled_modes`] is `N(G_BD)`. The derivation, the
//! alternatives and the trade-offs are in `docs/design/m5-coupled-spot.md`.
//! The branch cut-off and the ohmic branch are unchanged
//! ([`super::stack`], "Spot"): the coupled contact applies below `g_c G0`
//! only, and at the cut-off the zero-bias conductance is continuous while the
//! finite-bias current steps by `F`. No parameter is added: `phi_rel` and
//! `alpha` are the contact's, `assumed` as before.
//!
//! At fixed `x < 0`, `F` grows like `sinh(u) / u` while `u << -x` and tends
//! to the constant `1 / (2 sigma(x))` for `u >> -x`.
//!
//! The ratio `L / sigma(x)` is formed as `(1 + e^{-x}) L` in an arrangement
//! that keeps the closed-barrier limit: as `x -> -inf` both `L` and
//! `sigma(x)` underflow on their own, while `e^u (1 + e^{x}) (1 - e^{-2u}) /
//! (1 + e^{x-u})` does not. The exponential scale is applied along with
//! `G_BD`. When `2u` overflows, the mean transmission is evaluated from
//! the fraction of the energy window above the barrier. The differential
//! conductance uses the mean of the two endpoint transmissions, normalized
//! by `sigma(x)`. For `x < 0` it keeps the exponential scale of the
//! transmission ratios until the final product with `G_BD`.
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
//! [`CONDUCTANCE_QUANTUM`] is computed from CODATA constants. The coupled
//! contact adds the assignment `N = G_BD / (G0 σ(x))`, which is this
//! repository's decision (`docs/design/m5-coupled-spot.md`), not a quoted
//! equation; its ingredients are the closed form above and the conductance
//! Miranda et al. (2011) grow.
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
//!
//! // The coupled contact: the same barrier, grown to 3 G0 at zero bias. Its
//! // mode count exceeds 3 because the barrier top is above E_F.
//! let g = 3.0 * g0;
//! assert!(qpc.coupled_modes(g).unwrap() > 3.0);
//! assert_eq!(qpc.coupled_current(g, 0.0).unwrap(), 0.0);
//! let i = qpc.coupled_current(g, 0.2).unwrap();
//! assert!(i > g * 0.2, "supra-ohmic: the barrier is above E_F");
//! assert_eq!(qpc.coupled_current(g, -0.2).unwrap(), -i);
//! for g in [0.0, 0.5 * g0, g, 1e6 * g0] {
//!     let slope = qpc.coupled_differential_conductance(g, 0.0).unwrap();
//!     assert_eq!(slope, g);
//! }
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
    /// The current or differential conductance is outside the range of `f64`.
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
            Self::NonFiniteResult => write!(
                f,
                "the spot current or differential conductance is not finite"
            ),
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

    /// The mode count of the coupled contact, `N(G_BD) = G_BD / (G0 σ(x))`:
    /// the number of modes that give this contact's barrier the zero-bias
    /// conductance `g_bd` (S), the grown spot conductance (module docs, "The
    /// coupled contact"). `g_bd = 0` gives `0`, whatever the barrier. The
    /// count is `+inf` only where it does not fit in `f64`, which a closed
    /// barrier (`x` very negative) reaches at a small `g_bd`; the current
    /// ([`Self::coupled_current`]) does not go through the count.
    ///
    /// # Errors
    ///
    /// [`QpcError::InvalidSpotConductance`] for a `g_bd` that is negative or
    /// not finite.
    pub fn coupled_modes(&self, g_bd: f64) -> Result<f64, QpcError> {
        self.check_coupled(g_bd, 0.0)?;
        let x = self.x();
        let g0 = CONDUCTANCE_QUANTUM.value();
        Ok(if g_bd == 0.0 {
            g_bd
        } else if x >= 0.0 {
            g_bd / (g0 * logistic(x))
        } else {
            // 1 / sigma(x) = e^{-x} (1 + e^x).
            scaled_product(&[g_bd, 1.0 + x.exp()], g0, -x)
        })
    }

    /// The current of the coupled contact at `v_c` (V) for a grown
    /// conductance `g_bd` (S), in A: the barrier of this contact with
    /// `N = g_bd / (G0 σ(x))` modes, so that `I(V_c; g_bd) = g_bd V_c L(x,
    /// u) / (2 u σ(x))` (module docs, "The coupled contact"). Its slope at
    /// `v_c = 0` is exactly `g_bd`; it is exactly odd, `0.0` at `v_c = 0`,
    /// and strictly increasing for `g_bd > 0`. At finite bias it exceeds
    /// the ohmic `g_bd v_c` when the barrier top is above `E_F` (`x < 0`),
    /// equals it at `x = 0` or for an open barrier, and is below it for
    /// `0 < x`. The current is exactly proportional to `g_bd`, so `g_bd = 0`
    /// is `0.0` at every finite bias, whatever the barrier.
    ///
    /// # Errors
    ///
    /// [`QpcError::InvalidSpotConductance`] for a `g_bd` that is negative or
    /// not finite, [`QpcError::InvalidVoltage`] for a non-finite `v_c`, and
    /// [`QpcError::NonFiniteResult`] if the current overflows `f64`.
    pub fn coupled_current(&self, g_bd: f64, v_c: f64) -> Result<f64, QpcError> {
        self.check_coupled(g_bd, v_c)?;
        let u = u_of(self.alpha.value(), v_c);
        // The shape `F = L / (2 u sigma(x))` is `1 + O(u^2)`. No factor is
        // multiplied out ahead of the others ([`scaled_product`]).
        let x = self.x();
        let magnitude = if g_bd == 0.0 || x == 0.0 || u < OHMIC_U {
            g_bd * v_c.abs()
        } else if u > f64::MAX / 2.0 {
            // The full width 2u cannot be represented. Work in joules, where
            // the fraction of the window above the barrier is bounded. The
            // softplus correction to that fraction is at most ln(2)/(2u).
            let half_energy = (0.5 * constants::ELEMENTARY_CHARGE.value()) * v_c.abs();
            let barrier = self.phi_rel.value();
            if barrier >= half_energy {
                // x <= -u: L/sigma(x) grows at least as fast as sinh(u).
                // Even the smallest positive g_bd overflows at this width.
                return Err(QpcError::NonFiniteResult);
            }
            let fraction = 0.5 * ((half_energy - barrier.max(-half_energy)) / half_energy);
            let m = fraction * (1.0 + (-x.abs()).exp());
            scaled_product(&[g_bd, v_c.abs(), m], 1.0, (-x).max(0.0))
        } else {
            let (m, k) = window_over_sigma(x, u);
            let mut shape = m / (2.0 * u);
            if x > 0.0 {
                // `F <= 1` above `x = 0` (there `k = 0`): rounding must not
                // carry a representable current past `f64::MAX`.
                shape = shape.min(1.0);
            }
            scaled_product(&[g_bd, v_c.abs(), shape], 1.0, k)
        };
        if !magnitude.is_finite() {
            return Err(QpcError::NonFiniteResult);
        }
        Ok(if v_c < 0.0 { -magnitude } else { magnitude })
    }

    /// The differential conductance `dI / dV_c` of [`Self::coupled_current`]
    /// at `v_c` (V), in S: `g_bd [σ(x + u) + σ(x − u)] / (2 σ(x))`, which is
    /// exactly `g_bd` at `v_c = 0` and even in `v_c`. It is at least `g_bd
    /// e^{-u}`, so the coupled current is strictly increasing for `g_bd > 0`.
    ///
    /// # Errors
    ///
    /// [`QpcError::InvalidSpotConductance`] for a `g_bd` that is negative or
    /// not finite, [`QpcError::InvalidVoltage`] for a non-finite `v_c`, and
    /// [`QpcError::NonFiniteResult`] if the differential conductance overflows
    /// `f64`. Near the edge of a steep barrier the slope can overflow while
    /// the integrated current is still finite.
    pub fn coupled_differential_conductance(&self, g_bd: f64, v_c: f64) -> Result<f64, QpcError> {
        self.check_coupled(g_bd, v_c)?;
        let u = u_of(self.alpha.value(), v_c);
        let x = self.x();
        if g_bd == 0.0 || x == 0.0 || u < OHMIC_U {
            return Ok(g_bd);
        }
        if x > 0.0 {
            // sigma(x) >= 1/2, so the endpoint mean can be normalized
            // directly. Subtract energies before scaling the lower endpoint:
            // x and u can both overflow while their difference has a sign.
            let lower_energy = (-0.5 * constants::ELEMENTARY_CHARGE.value())
                .mul_add(v_c.abs(), -self.phi_rel.value());
            let mean = 0.5 * (logistic(x + u) + logistic(self.alpha.value() * lower_energy));
            return Ok(g_bd * (mean / logistic(x)).min(1.0));
        }
        // The two ratios are summed at a common exponent and `g_bd` is applied
        // to the sum: halving it into each term first would round a subnormal
        // conductance away.
        let (m_up, k_up) = sigma_ratio(x, u);
        let (m_down, k_down) = sigma_ratio(x, -u);
        let k = k_up.max(k_down);
        let sum = m_up * (k_up - k).exp() + m_down * (k_down - k).exp();
        let d = scaled_product(&[0.5, g_bd, sum], 1.0, k);
        if d.is_finite() {
            Ok(d)
        } else {
            Err(QpcError::NonFiniteResult)
        }
    }

    /// The checks shared by the coupled current and its derivative.
    fn check_coupled(&self, g_bd: f64, v_c: f64) -> Result<(), QpcError> {
        if !(g_bd.is_finite() && g_bd >= 0.0) {
            return Err(QpcError::InvalidSpotConductance(g_bd));
        }
        if !v_c.is_finite() {
            return Err(QpcError::InvalidVoltage(v_c));
        }
        Ok(())
    }
}

/// `u = alpha q |V| / 2`, the half-width of the bias window in units of the
/// barrier curvature.
fn u_of(alpha: f64, v_c: f64) -> f64 {
    let v = v_c.abs();
    // Apply q/2 to the larger factor first, so only the final product can
    // overflow and a small factor retains its scale.
    (alpha.max(v) * (0.5 * constants::ELEMENTARY_CHARGE.value())) * alpha.min(v)
}

/// `ln(1 + y) / y` for `y >= 0`, which is `1` at `y = 0` and lies in
/// `[ln 2, 1]`. Multiplied by a product that contains `y` as a factor, it
/// replaces `ln_1p(y)` where that product would otherwise under- or
/// overflow on its own (module docs, "The coupled contact").
fn ln_1p_over(y: f64) -> f64 {
    if y == 0.0 {
        1.0
    } else {
        y.ln_1p() / y
    }
}

/// Below this `u` the coupled shape `F` and its derivative are `1` to double
/// precision (`F - 1 = O(u^2)`), so the coupled contact is evaluated as
/// ohmic there. This also avoids a subnormal `u`. Numerical, not physical.
const OHMIC_U: f64 = 1e-9;

/// `a = m 2^e` with `m` in `[1, 2)`, for a finite `a > 0`.
fn split_binary(a: f64) -> (f64, i64) {
    // A subnormal is first scaled into the normal range.
    let (a, shift) = if a < f64::MIN_POSITIVE {
        (a * pow2(54), -54)
    } else {
        (a, 0)
    };
    let bits = a.to_bits();
    let e = (bits >> 52) as i64 - 1023;
    let m = f64::from_bits((bits & ((1 << 52) - 1)) | (1023 << 52));
    (m, e + shift)
}

/// `2^e` for `-1022 <= e <= 1023`.
fn pow2(e: i64) -> f64 {
    f64::from_bits(((1023 + e) as u64) << 52)
}

/// `(a_1 a_2 ... a_n / divisor) e^k` for factors `a_i >= 0` and `divisor > 0`,
/// without intermediate overflow or underflow: binary exponents are collected
/// apart from the mantissas, so the result leaves the range of `f64` only if
/// the value itself does.
fn scaled_product(factors: &[f64], divisor: f64, k: f64) -> f64 {
    if factors.contains(&0.0) {
        return 0.0;
    }
    if !(k.is_finite() && divisor.is_finite() && factors.iter().all(|a| a.is_finite())) {
        return factors.iter().product::<f64>() / divisor * k.exp();
    }
    let (mut m, d) = split_binary(divisor);
    m = 1.0 / m;
    let mut e = -d;
    for &a in factors {
        let (ma, ea) = split_binary(a);
        m *= ma;
        e += ea;
    }
    // e^k = 2^n e^r. `ln 2` is split so that `n LN2_HI` is exact.
    const LN2_HI: f64 = f64::from_bits(0x3fe6_2e42_fee0_0000);
    const LN2_LO: f64 = f64::from_bits(0x3dea_39ef_3579_3c76);
    // Beyond this `k` no product of a few `f64` factors is in range.
    let k = k.clamp(-1e5, 1e5);
    let n = (k / std::f64::consts::LN_2).round();
    let (m, em) = split_binary(m * ((k - n * LN2_HI) - n * LN2_LO).exp());
    let mut e = (e + em + n as i64).clamp(-2200, 2200);
    let mut y = m;
    while e > 1023 {
        y *= pow2(1023);
        e -= 1023;
    }
    // Stay normal until the last factor, so that rounding happens once.
    while e < -1022 {
        y *= pow2(-969);
        e += 969;
    }
    y * pow2(e)
}

/// `L(x, u) / σ(x)`, the bias window of [`window`] divided by the zero-bias
/// transmission, for `u > 0`, as `(m, k)` with the value `m e^k`, so that the
/// caller can apply the exponential after the factors that compensate it.
/// Formed as `(1 + e^{-x}) L` piecewise. Below the barrier top (`x + u <=
/// 0`), `L = ln_1p(y)` with `y = e^{x+u}(1 − e^{-2u}) / (1 + e^{x-u})`, and
/// `(1 + e^{-x}) y = e^u (1 + e^x)(1 − e^{-2u}) / (1 + e^{x-u})`, so that a
/// closed barrier (`x -> -inf`, when `L` and `σ(x)` underflow separately)
/// keeps the finite limit `e^u (1 − e^{-2u})`. In a narrow window that
/// straddles the barrier top (`u <= 1`), the two softplus terms of
/// [`window`] are nearly equal and their difference cancels; there `L =
/// ln_1p(σ(x − u) (e^{2u} − 1))`, the same ratio with nothing subtracted.
fn window_over_sigma(x: f64, u: f64) -> (f64, f64) {
    if x + u <= 0.0 {
        let below = -(-2.0 * u).exp_m1();
        let y = (x + u).exp() * below / (1.0 + (x - u).exp());
        let m = (1.0 + x.exp()) * below / (1.0 + (x - u).exp()) * ln_1p_over(y);
        (m, u)
    } else if x - u >= 0.0 {
        ((1.0 + (-x).exp()) * (2.0 * u - window_below(-x, u)), 0.0)
    } else {
        let l = if u <= 1.0 {
            (logistic(x - u) * (2.0 * u).exp_m1()).ln_1p()
        } else {
            softplus(x + u) - softplus(x - u)
        };
        // 1 + e^{-x} = e^{max(-x, 0)} (1 + e^{-|x|}).
        ((1.0 + (-x.abs()).exp()) * l, (-x).max(0.0))
    }
}

/// `σ(x + d) / σ(x) = (1 + e^{-x}) / (1 + e^{-x-d})`, as `(m, k)` with the
/// value `m e^k`. Each of `1 + e^{-z}` is `e^{max(-z, 0)} (1 + e^{-|z|})`,
/// so `m` lies in `[1/2, 2]` and nothing overflows here. `k` is formed by
/// cases, which keeps it exact in the limits `x -> -inf` (`k = d`, the
/// closed barrier) and `x -> +inf` (`k = 0`, the open one).
fn sigma_ratio(x: f64, d: f64) -> (f64, f64) {
    let y = x + d;
    let m = (1.0 + (-x.abs()).exp()) / (1.0 + (-y.abs()).exp());
    let k = match (x < 0.0, y < 0.0) {
        (true, true) => d,
        (true, false) => -x,
        (false, true) => y,
        (false, false) => 0.0,
    };
    (m, k)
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
/// input (design note section 3.2). Lombardo et al. (2005, \[read\] (#702)) give
/// no better criterion than a conductance threshold; see the module
/// documentation.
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

    /// [`window_over_sigma`] and [`sigma_ratio`] with their exponential
    /// applied.
    fn over_sigma(x: f64, u: f64) -> f64 {
        let (m, k) = window_over_sigma(x, u);
        scaled_product(&[m], 1.0, k)
    }

    fn ratio(x: f64, d: f64) -> f64 {
        let (m, k) = sigma_ratio(x, d);
        scaled_product(&[m], 1.0, k)
    }

    fn direct_over_sigma(x: f64, u: f64) -> f64 {
        window(x, u) / logistic(x)
    }

    #[test]
    fn window_over_sigma_agrees_with_the_ratio_where_both_are_finite() {
        for &x in &[-60.0, -30.0, -12.0, -2.0, -0.3, 0.0, 0.7, 3.0, 9.0, 30.0] {
            for &u in &[1e-12, 1e-6, 0.01, 0.2, 0.5, 1.0, 3.0, 6.0, 9.0] {
                let (w, d) = (over_sigma(x, u), direct_over_sigma(x, u));
                assert!(
                    (w - d).abs() <= 1e-13 * d.abs() + 1e-15,
                    "x={x} u={u}: {w} vs {d}"
                );
            }
        }
    }

    #[test]
    fn window_over_sigma_keeps_the_closed_and_open_limits() {
        for &u in &[1e-8, 0.1, 1.0, 5.0, 20.0] {
            let closed = over_sigma(f64::NEG_INFINITY, u);
            assert!(
                (closed / (2.0 * u.sinh()) - 1.0).abs() < 1e-13,
                "u={u}: {closed}"
            );
            assert_eq!(over_sigma(f64::INFINITY, u), 2.0 * u);
        }
        // Below the underflow of `sigma(x)` on its own: the ratio is finite.
        for &x in &[-800.0, -1e300, f64::NEG_INFINITY] {
            for &u in &[0.5, 2.0] {
                assert!(
                    (over_sigma(x, u) / (2.0 * u.sinh()) - 1.0).abs() < 1e-12,
                    "x={x} u={u}"
                );
            }
        }
        assert_eq!(over_sigma(f64::NEG_INFINITY, 0.0), 0.0);
    }

    #[test]
    fn sigma_ratio_keeps_the_limits() {
        for &d in &[-3.0, -0.5, 0.0, 0.5, 3.0] {
            let x = 1.3;
            assert!(
                (ratio(x, d) - logistic(x + d) / logistic(x)).abs() < 1e-15,
                "d={d}"
            );
            assert!((ratio(f64::NEG_INFINITY, d) - d.exp()).abs() < 1e-15);
            assert_eq!(ratio(f64::INFINITY, d), 1.0);
            assert!((ratio(-800.0, d) / d.exp() - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn sigma_ratio_stays_finite_beyond_the_overflow_of_the_exponential() {
        // `x < 0` with `x + d` above 709: `e^d` and `e^{x+d}` overflow
        // together, but the ratio `sigma(x + d) / sigma(x)` is about
        // `1 / sigma(x)`, finite.
        for &x in &[-20.0, -2.0, -0.3] {
            for &d in &[600.0, 709.0, 712.0, 800.0, 2000.0, 1e300] {
                let (r, truth) = (ratio(x, d), logistic(x + d) / logistic(x));
                assert!(r.is_finite(), "x={x} d={d}: {r}");
                assert!(
                    (r / truth - 1.0).abs() < 1e-15,
                    "x={x} d={d}: {r} vs {truth}"
                );
            }
        }
        // An open barrier far below `E_F` on the other side.
        let r = ratio(800.0, -900.0);
        assert!((r / logistic(-100.0) - 1.0).abs() < 1e-15, "{r}");
        // Where the ratio itself overflows (`sigma(x)` underflowed) it is an
        // infinity, never a NaN; below that it is the finite `e^d`.
        for &d in &[800.0, 900.0, 2000.0] {
            assert_eq!(ratio(-800.0, d), f64::INFINITY);
            assert_eq!(ratio(f64::NEG_INFINITY, d), d.exp());
        }
        assert!((ratio(-800.0, 700.0) / 700.0f64.exp() - 1.0).abs() < 1e-12);
    }

    fn contact(alpha_per_ev: f64, x: f64) -> QuantumPointContact {
        let alpha = alpha_per_ev / constants::ELEMENTARY_CHARGE.value();
        QuantumPointContact::new(
            Parameter::assumed(1.0, "1"),
            Parameter::assumed(-x / alpha, "J"),
            Parameter::assumed(alpha, "1/J"),
        )
        .unwrap()
    }

    #[test]
    fn coupled_current_matches_the_rescaled_fixed_contact() {
        // N(G) G0 sigma(x) is G to rounding, and the coupled current is the
        // fixed contact's current at that mode count.
        for &x in &ZERO_BIAS_X {
            let c = contact(ZERO_BIAS_ALPHA_PER_EV, x);
            for &g0s in &[1e-3, 0.5, 3.0, 250.0, 1e6] {
                let g = g0s * CONDUCTANCE_QUANTUM.value();
                let n = c.coupled_modes(g).unwrap();
                let rescaled =
                    QuantumPointContact::new(Parameter::assumed(n, "1"), c.phi_rel(), c.alpha())
                        .unwrap();
                assert!(
                    (rescaled.zero_bias_conductance() / g - 1.0).abs() < 1e-14,
                    "x={x}: {} vs {g}",
                    rescaled.zero_bias_conductance()
                );
                for &v in &[1e-3, 0.05, 0.2, 1.0, 2.5] {
                    let a = c.coupled_current(g, v).unwrap();
                    let b = rescaled.current(v).unwrap();
                    assert!(
                        (a / b - 1.0).abs() < 1e-13,
                        "x={x} g={g0s} v={v}: {a} vs {b}"
                    );
                }
            }
        }
    }

    #[test]
    fn coupled_contact_has_the_grown_slope_and_its_limits() {
        let g0 = CONDUCTANCE_QUANTUM.value();
        for &x in &ZERO_BIAS_X {
            let c = contact(ZERO_BIAS_ALPHA_PER_EV, x);
            for &g0s in &[0.0, 1e-3, 1.0, 7.0, 1e6] {
                let g = g0s * g0;
                assert_eq!(c.coupled_differential_conductance(g, 0.0).unwrap(), g);
                assert_eq!(c.coupled_current(g, 0.0).unwrap(), 0.0);
                let v = ZERO_BIAS_U / (ZERO_BIAS_ALPHA_PER_EV / 2.0);
                let slope = c.coupled_current(g, v).unwrap() / v;
                if g > 0.0 {
                    assert!(
                        (slope / g - 1.0).abs() < ZERO_BIAS_REL_TOL,
                        "x={x}: {slope} vs {g}"
                    );
                } else {
                    assert_eq!(slope, 0.0);
                }
                let d = c.coupled_differential_conductance(g, 0.3).unwrap();
                assert_eq!(d, c.coupled_differential_conductance(g, -0.3).unwrap());
                assert!(d >= g * (-3.0f64).exp(), "x={x}: {d} vs {g}");
            }
        }
        // Closed barrier: the sinh law G V sinh(u) / u with u = alpha q V / 2,
        // where `sigma(x)` has underflowed and the mode count with it.
        let deep = contact(1e4, -1e5);
        let (g, v) = (3.0 * g0, 1e-3);
        let u = 1e4 * v / 2.0;
        let expected = g * v * u.sinh() / u;
        assert!(
            (deep.coupled_current(g, v).unwrap() / expected - 1.0).abs() < 1e-12,
            "{} vs {expected}",
            deep.coupled_current(g, v).unwrap()
        );
        assert!(deep.coupled_modes(g).unwrap().is_infinite());
        // Open barrier: ohmic at the grown conductance.
        let open = contact(1e4, 1e5);
        for &v in &[0.1, 1.0, 2.5] {
            assert!((open.coupled_current(g, v).unwrap() / (g * v) - 1.0).abs() < 1e-12);
        }
        // A barrier top at E_F is exactly ohmic, with two modes per G0.
        let mid = contact(ZERO_BIAS_ALPHA_PER_EV, 0.0);
        for &v in &[0.1, 1.0, 2.5] {
            assert!((mid.coupled_current(g, v).unwrap() / (g * v) - 1.0).abs() < 1e-14);
        }
        assert!((mid.coupled_modes(g).unwrap() * g0 / (2.0 * g) - 1.0).abs() < 1e-15);
    }

    #[test]
    fn coupled_contact_is_odd_and_increasing() {
        for &x in &[-20.0, -2.0, 0.0, 3.0, 40.0] {
            let c = contact(ZERO_BIAS_ALPHA_PER_EV, x);
            let g = 50.0 * CONDUCTANCE_QUANTUM.value();
            assert_eq!(c.coupled_current(g, -0.0).unwrap(), 0.0);
            let mut last = f64::NEG_INFINITY;
            for k in -500..=500 {
                let v = f64::from(k) * 0.004;
                let i = c.coupled_current(g, v).unwrap();
                assert!(i > last, "x={x} v={v}: {i} <= {last}");
                last = i;
            }
            for k in 1..=300 {
                let v = f64::from(k) * 0.01;
                let i = c.coupled_current(g, v).unwrap();
                assert_eq!(c.coupled_current(g, -v).unwrap().to_bits(), (-i).to_bits());
            }
        }
    }

    #[test]
    fn coupled_contact_checks_its_inputs() {
        let c = contact(ZERO_BIAS_ALPHA_PER_EV, -2.0);
        assert_eq!(
            c.coupled_current(-1.0, 0.1),
            Err(QpcError::InvalidSpotConductance(-1.0))
        );
        assert!(matches!(
            c.coupled_current(f64::NAN, 0.1),
            Err(QpcError::InvalidSpotConductance(_))
        ));
        assert_eq!(
            c.coupled_differential_conductance(1.0, f64::INFINITY),
            Err(QpcError::InvalidVoltage(f64::INFINITY))
        );
        assert_eq!(
            c.coupled_current(1e300, 1e300),
            Err(QpcError::NonFiniteResult)
        );
        assert_eq!(c.coupled_current(0.0, 1.0), Ok(0.0));
    }
}

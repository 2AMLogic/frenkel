//! Recovery of metastable defects under pulsed and bipolar stress (M9,
//! clause c). Design note: `docs/design/m9-recovery.md`.
//!
//! # What is modelled
//!
//! The two-state defect model of J. W. McPherson, "Physical model for the
//! frequency dependence of time-dependent dielectric breakdown (TDDB)",
//! *AIP Advances* 13, 055217 (2023), doi:10.1063/5.0150268, Eqs. (10), (11),
//! (21) (**\[read\]**). A normal bond (A) goes to a metastable state (B) at
//! `k_AB`, B goes back to A at `k_BA`, and B becomes permanent (P, a
//! percolation site) when it captures an electron:
//!
//! ```text
//! k_AB = ν0 exp[−(ΔH0(1) − p0(1) (2 + ε_r)/3 · E) / kT]      Eq. (10)
//! k_BA = ν0 exp[−(ΔH0(2) − p0(2) (2 + ε_r)/3 · E) / kT]      Eq. (11)
//! ```
//!
//! The capture rate `c` is **assumed**: the paper ties stabilisation to
//! electron capture and gives no rate.
//!
//! # What is not modelled
//!
//! Recovery of **trapped charge** is a different model and is not this one.
//! Nor is any recovery of a permanent site (P), the frequency term of
//! Eq. (20) (#235), or interaction between cells.
//!
//! # Method
//!
//! Each cell is an independent three-state chain with piecewise-constant
//! rates. Only permanent cells enter the [`Detector`], so A and B need no
//! bookkeeping there. With `k_AB ≪ k_BA + c` (checked, [`SEPARATION`]) the
//! A–B subsystem relaxes in about `1/(k_AB + k_BA + c)`, far faster than a
//! cell fails. Its occupancy `p_B(t)` then obeys the linear equation
//! `dp/dt = k_AB − Λ p`, `Λ = k_AB + k_BA + c`, whose solution on a constant
//! phase is closed form, and a cell becomes permanent at the hazard
//! `h(t) = c p_B(t)`. The periodic state of `p_B` is the fixed point of the
//! on and off phases, exact in closed form. The cumulative hazard `H(t)` is
//! `n H_P + H_partial(r)`, so a cell's failure time is `H⁻¹(E)` with
//! `E ~ Exp(1)` for any number of periods, with no walk over periods and no
//! use of [`MAX_PULSE_EDGES`](crate::stress::MAX_PULSE_EDGES). Neglected: the
//! first `~1/Λ` of the run (the start-up transient of `p_B`) and the
//! depletion of A, both of relative size `k_AB/(k_BA + c)`.
//!
//! The recovery draws use a seed derived from the run seed
//! ([`derived_seed`]), distinct from [`crate::percolation::DefectOrder`] and
//! the integrator.

use crate::constants::{BOLTZMANN, ELEMENTARY_CHARGE};
use crate::kinetics::InvalidParameter;
use crate::lattice::{Lattice, NeighbourRule};
use crate::parameter::{Parameter, Source};
use crate::percolation::Detector;
use crate::rng::{run_samples, stream, uniform, TooManySamples};

/// Citation key of McPherson 2023, as in `docs/data-provenance.md`.
pub const MCPHERSON_2023: &str = "doi:10.1063/5.0150268";

/// Attempt frequency `ν0`, 1/s. McPherson 2023, Eqs. (10), (11).
pub const NU0: Parameter = Parameter::new(1.0e13, "1/s", Source::Citation(MCPHERSON_2023), None);
/// `ΔH0(1)`, eV (A to B). McPherson 2023, Eq. (10) (the paper's refs 38/39).
pub const DH0_1: Parameter = Parameter::new(2.4, "eV", Source::Citation(MCPHERSON_2023), None);
/// `p0(1)`, e·Å (A to B). McPherson 2023, Eq. (10) (the paper's refs 38/39).
pub const P0_1: Parameter = Parameter::new(6.8, "e A", Source::Citation(MCPHERSON_2023), None);
/// `ΔH0(2)`, eV (B to A). McPherson 2023, Eq. (11).
pub const DH0_2: Parameter = Parameter::new(0.2, "eV", Source::Citation(MCPHERSON_2023), None);
/// `p0(2)`, e·Å (B to A). McPherson 2023, Eq. (11).
pub const P0_2: Parameter = Parameter::new(3.0, "e A", Source::Citation(MCPHERSON_2023), None);
/// Relative permittivity of SiO2, `ε_r`. McPherson 2023, Table I.
pub const EPS_R: Parameter = Parameter::new(3.9, "1", Source::Citation(MCPHERSON_2023), None);

/// Largest `k_AB / (k_BA + c)` the model accepts in any phase. `assumed`: it
/// bounds the neglected relative error (module documentation).
pub const SEPARATION: f64 = 1.0e-3;

/// How Eqs. (10) and (11) are read at a reversed field `E < 0`. The paper
/// treats `E_ox` as a positive magnitude and does not say.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReversedField {
    /// Insert the signed `E` in both equations: a reversed field raises the
    /// barriers. `assumed`.
    Literal,
    /// Use `|E|`: the field is symmetric in sign. `assumed`; the sensitivity
    /// case.
    Magnitude,
}

/// The rates `k_AB`, `k_BA` and `c` at one field, 1/s.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rates {
    /// A to B, Eq. (10).
    pub k_ab: f64,
    /// B to A, Eq. (11); zero when recovery is off.
    pub k_ba: f64,
    /// B to permanent (assumed).
    pub capture: f64,
}

impl Rates {
    fn lambda(&self) -> f64 {
        self.k_ab + self.k_ba + self.capture
    }
}

/// The parameters of the recovery model.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RecoveryModel {
    /// Stabilisation (capture) rate `c`, 1/s: **assumed**.
    pub capture: Parameter,
    /// Recovery on. Off sets `k_BA = 0` (no recovery).
    pub recovery: bool,
    /// Reading of the equations at `E < 0`.
    pub reversed: ReversedField,
}

impl RecoveryModel {
    /// The paper's constants with capture rate `c` (1/s, assumed), recovery
    /// on, signed field.
    ///
    /// # Errors
    ///
    /// [`InvalidParameter`] if `c` is not finite and positive.
    pub fn new(capture_rate: f64) -> Result<Self, InvalidParameter> {
        if !(capture_rate.is_finite() && capture_rate > 0.0) {
            return Err(InvalidParameter {
                name: "c",
                reason: "must be finite and positive",
            });
        }
        Ok(Self {
            capture: Parameter::new(capture_rate, "1/s", Source::Assumed, None),
            recovery: true,
            reversed: ReversedField::Literal,
        })
    }

    /// The same with recovery switched off or on.
    #[must_use]
    pub const fn with_recovery(mut self, on: bool) -> Self {
        self.recovery = on;
        self
    }

    /// The same with another reading of reversed fields.
    #[must_use]
    pub const fn with_reversed(mut self, r: ReversedField) -> Self {
        self.reversed = r;
        self
    }

    fn arrhenius(dh_ev: f64, p_ea: f64, field: f64, temperature: f64) -> f64 {
        let kt_ev = BOLTZMANN.value() * temperature / ELEMENTARY_CHARGE.value();
        let l = (2.0 + EPS_R.value()) / 3.0;
        // e·Å · V/m = 1e-10 eV.
        let drive = p_ea * l * field * 1.0e-10;
        NU0.value() * (-(dh_ev - drive) / kt_ev).exp()
    }

    /// The rates at signed field `field` (V/m) and temperature `t` (K).
    #[must_use]
    pub fn rates(&self, field: f64, t: f64) -> Rates {
        let e = match self.reversed {
            ReversedField::Literal => field,
            ReversedField::Magnitude => field.abs(),
        };
        Rates {
            k_ab: Self::arrhenius(DH0_1.value(), P0_1.value(), e, t),
            k_ba: if self.recovery {
                Self::arrhenius(DH0_2.value(), P0_2.value(), e, t)
            } else {
                0.0
            },
            capture: self.capture.value(),
        }
    }
}

/// `1 − (1 − e^{−x})/x`, accurate for small `x`.
fn one_minus_phi(x: f64) -> f64 {
    if x < 1.0e-2 {
        x * (0.5 - x * (1.0 / 6.0 - x * (1.0 / 24.0 - x * (1.0 / 120.0 - x / 720.0))))
    } else {
        1.0 - (-(-x).exp_m1()) / x
    }
}

/// A square-wave field at one temperature, for the recovery model: period,
/// duty, signed on and off fields (V/m). Unlike
/// [`PulsedStress`](crate::stress::PulsedStress), the off field may be
/// negative (bipolar).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RecoveryStress {
    period: f64,
    duty: f64,
    e_on: f64,
    e_off: f64,
    temperature: f64,
}

impl RecoveryStress {
    /// Period (s), duty in `(0, 1]`, signed fields `e_on`, `e_off` (V/m),
    /// temperature (K).
    ///
    /// # Errors
    ///
    /// [`InvalidParameter`] for a non-finite field, a non-positive period or
    /// temperature, or a duty outside `(0, 1]`.
    pub fn new(
        period: f64,
        duty: f64,
        e_on: f64,
        e_off: f64,
        temperature: f64,
    ) -> Result<Self, InvalidParameter> {
        let bad = |name, reason| Err(InvalidParameter { name, reason });
        if !(period.is_finite() && period > 0.0) {
            return bad("period", "must be finite and positive");
        }
        if !(duty.is_finite() && duty > 0.0 && duty <= 1.0) {
            return bad("duty", "must be in (0, 1]");
        }
        if !(e_on.is_finite() && e_off.is_finite()) {
            return bad("field", "must be finite");
        }
        if !(temperature.is_finite() && temperature > 0.0) {
            return bad("T", "must be finite and positive");
        }
        Ok(Self {
            period,
            duty,
            e_on,
            e_off,
            temperature,
        })
    }

    /// The same wave with another off field.
    #[must_use]
    pub const fn with_off_field(mut self, e_off: f64) -> Self {
        self.e_off = e_off;
        self
    }
}

/// Why a [`Cycle`] was refused.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CycleError {
    /// An input is out of range.
    Parameter(InvalidParameter),
    /// `k_AB > SEPARATION (k_BA + c)` in a phase: the A and B populations do
    /// not separate from the failure time scale and the model does not hold.
    NoSeparation {
        /// `k_AB / (k_BA + c)`.
        ratio: f64,
    },
}

impl std::fmt::Display for CycleError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Parameter(e) => write!(f, "{e}"),
            Self::NoSeparation { ratio } => write!(
                f,
                "k_AB / (k_BA + c) = {ratio:e} exceeds {SEPARATION:e}: no time-scale separation"
            ),
        }
    }
}

impl std::error::Error for CycleError {}

/// Closed-form hazard of one cell over a periodic wave: the periodic state of
/// `p_B` and the cumulative hazard `H(t)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cycle {
    period: f64,
    t_on: f64,
    t_off: f64,
    on: Rates,
    off: Rates,
    /// `p_B` at the start of the on phase, periodic state.
    p_start: f64,
    /// Cumulative hazard over one period.
    h_period: f64,
}

impl Cycle {
    /// Builds the cycle of `stress` under `model`.
    ///
    /// # Errors
    ///
    /// [`CycleError::NoSeparation`] if a phase violates [`SEPARATION`].
    pub fn new(model: &RecoveryModel, stress: &RecoveryStress) -> Result<Self, CycleError> {
        let t_on = stress.duty * stress.period;
        let t_off = stress.period - t_on;
        let on = model.rates(stress.e_on, stress.temperature);
        let off = model.rates(stress.e_off, stress.temperature);
        for (r, len) in [(on, t_on), (off, t_off)] {
            let ratio = r.k_ab / (r.k_ba + r.capture);
            if len > 0.0 && ratio > SEPARATION {
                return Err(CycleError::NoSeparation { ratio });
            }
        }
        let mut c = Self {
            period: stress.period,
            t_on,
            t_off,
            on,
            off,
            p_start: 0.0,
            h_period: 0.0,
        };
        c.p_start = if t_off > 0.0 {
            let a_off = (-off.lambda() * t_off).exp();
            let (pi_on, pi_off) = (on.k_ab / on.lambda(), off.k_ab / off.lambda());
            let denom = -(-(on.lambda() * t_on + off.lambda() * t_off)).exp_m1();
            (pi_off * -(-off.lambda() * t_off).exp_m1()
                + a_off * pi_on * -(-on.lambda() * t_on).exp_m1())
                / denom
        } else {
            on.k_ab / on.lambda()
        };
        c.h_period = c.partial(stress.period);
        Ok(c)
    }

    /// `(∫ p_B ds, p_B at the end)` over a phase of length `s` from `p`.
    fn phase(p: f64, r: &Rates, s: f64) -> (f64, f64) {
        let lam = r.lambda();
        let pi = r.k_ab / lam;
        let x = lam * s;
        let a = (-x).exp();
        let one_minus_a = -(-x).exp_m1();
        // ∫ = p (1 − a)/Λ + π (s − (1 − a)/Λ)
        let integral = p * one_minus_a / lam + pi * s * one_minus_phi(x);
        (integral, pi + (p - pi) * a)
    }

    /// Cumulative hazard `H(r)` for an offset `r` in `[0, period]`.
    fn partial(&self, r: f64) -> f64 {
        let (i_on, _) = Self::phase(self.p_start, &self.on, r.min(self.t_on));
        if r <= self.t_on {
            return self.on.capture * i_on;
        }
        let (i_on_full, p_end_on) = Self::phase(self.p_start, &self.on, self.t_on);
        let (i_off, _) = Self::phase(p_end_on, &self.off, r - self.t_on);
        self.on.capture * i_on_full + self.off.capture * i_off
    }

    /// Occupancy `p_B` at the start of the on phase in the periodic state,
    /// which is also its value at the end of the off phase.
    #[must_use]
    pub const fn occupancy_at_period_start(&self) -> f64 {
        self.p_start
    }

    /// Equilibrium occupancy of the off field, `k_AB / (k_AB + k_BA + c)`.
    #[must_use]
    pub fn off_equilibrium(&self) -> f64 {
        self.off.k_ab / self.off.lambda()
    }

    /// Cumulative hazard `H(t)` of one cell at time `t` (s).
    #[must_use]
    pub fn cumulative_hazard(&self, t: f64) -> f64 {
        let n = (t / self.period).floor();
        n * self.h_period + self.partial(t - n * self.period)
    }

    /// Hazard per period `H_P`.
    #[must_use]
    pub const fn hazard_per_period(&self) -> f64 {
        self.h_period
    }

    /// The time at which `H(t) = e` (`e ≥ 0`): a cell's failure time for
    /// the exponential variate `e`. Infinite if the cell never fails.
    #[must_use]
    pub fn invert(&self, e: f64) -> f64 {
        if self.h_period <= 0.0 {
            return f64::INFINITY;
        }
        let n = (e / self.h_period).floor();
        let rem = (e - n * self.h_period).max(0.0);
        // A fixed 80 halvings, not `numerics::bisect_rel`: this is a total
        // function inside the per-cell Monte Carlo draw (no error path, and
        // `rem = 0` or a `rem` at `H_P` after rounding must still give a
        // time), and its result is part of the pinned H⁻¹ stream.
        let (mut lo, mut hi) = (0.0, self.period);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if self.partial(mid) < rem {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        n * self.period + hi
    }

    /// Mean failure time of one cell, `E[H⁻¹(Exp(1))]`: the period times the
    /// mean of `1 / H_P` plus the half-period average, approximately
    /// `period / H_P` when `H_P ≪ 1` (the slow-frequency closed form).
    #[must_use]
    pub fn mean_cell_lifetime(&self) -> f64 {
        self.period / self.h_period
    }
}

/// The seed of the recovery draws, a mix of the run seed and a fixed domain
/// tag, so that it never keys the same stream as
/// [`DefectOrder`](crate::percolation::DefectOrder) or the integrator.
#[must_use]
pub const fn derived_seed(seed: u64) -> u64 {
    crate::rng::mix64(seed ^ 0x5245_434F_5645_5259)
}

/// The outcome of one sample.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RecoverySample {
    /// Sample index.
    pub sample: u32,
    /// Breakdown time, s; `None` if the lattice never percolates.
    pub t_bd: Option<f64>,
    /// Permanent cells at breakdown.
    pub defects: u32,
}

/// One sample: every cell draws `E_i ~ Exp(1)` from
/// `stream(derived_seed(seed), sample, i)` and becomes permanent at
/// `H⁻¹(E_i)`; cells enter the [`Detector`] in that order.
#[must_use]
pub fn run_sample(
    lattice: &Lattice,
    rule: NeighbourRule,
    cycle: &Cycle,
    seed: u64,
    sample: u32,
) -> RecoverySample {
    let dseed = derived_seed(seed);
    let mut times: Vec<(f64, u32)> = (0..lattice.cell_count())
        .map(|i| {
            let u = uniform(&mut stream(dseed, sample, i));
            (cycle.invert(-(-u).ln_1p()), i)
        })
        .collect();
    times.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut det = Detector::new(*lattice, rule);
    for (t, i) in times {
        if !t.is_finite() {
            break;
        }
        if det.add(i) {
            return RecoverySample {
                sample,
                t_bd: Some(t),
                defects: det.defect_count(),
            };
        }
    }
    RecoverySample {
        sample,
        t_bd: None,
        defects: det.defect_count(),
    }
}

/// Samples `first .. first + count` in parallel, in sample order,
/// bit-identical on any thread count.
///
/// # Errors
///
/// [`TooManySamples`] past `u32::MAX`.
pub fn run(
    lattice: &Lattice,
    rule: NeighbourRule,
    cycle: &Cycle,
    seed: u64,
    first: u32,
    count: u64,
) -> Result<Vec<RecoverySample>, TooManySamples> {
    run_samples(first, count, |s| run_sample(lattice, rule, cycle, seed, s))
}

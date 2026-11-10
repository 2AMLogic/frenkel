//! A capacitive (energy-limited) stress source: a charged capacitance `C`
//! with series resistance `R` and inductance `L` discharging into a fixed
//! load, with an optional recharge branch.
//!
//! This is the standard series RLC circuit (**\[textbook\]**, for example any
//! circuits text's treatment of the source-free series RLC): with the
//! capacitor voltage `v` and the loop current `i`, and `R_t = R + R_load`,
//!
//! ```text
//! C dv/dt = −i + (V_s − v) / R_charge        (the recharge term only if on)
//! L di/dt = v − R_t i
//! ```
//!
//! With the recharge branch off, `α = R_t / (2L)` and `ω0 = 1/√(LC)` give the
//! three textbook cases: underdamped (`α < ω0`), critically damped
//! (`α = ω0`) and overdamped (`α > ω0`). With `L = 0` the loop equation is
//! algebraic, `i = v / R_t`, and `v` decays as `exp(−t / (R_t C))`. With the
//! load open (`i = 0`) and the recharge on, `v` relaxes to `V_s` with time
//! constant `R_charge C`.
//!
//! # Integration
//!
//! [`CapacitiveSource::discharge`] steps the system with
//! [`crate::numerics::ode::integrate_rk4`], a fixed step `h` the caller
//! chooses. [`CapacitiveSource::suggested_step`] returns a step that resolves
//! the fastest time scale; a stiff ratio of scales needs `h` small enough for
//! the fastest one (RK4 is explicit), and the step used is reported in
//! [`Discharge::step`].
//!
//! The state also carries the energy delivered to the load and dissipated in
//! `R` and `R_charge`, and the energy drawn from the supply, each integrated
//! as its own state, so the energy balance in [`Discharge::energy_residual`]
//! is a check on the integration and not true by construction.
//!
//! The derivative `CapacitiveSource::state_derivative` is `pub(crate)`
//! so a coupled solver can step the source one step at a time.
//!
//! # Determinism
//!
//! No random numbers are drawn and the source is plain `Copy` data, so a
//! result is a pure function of its inputs.
//!
//! # Provenance
//!
//! Every field is a [`Parameter`]. A value used for illustration is
//! [`crate::parameter::Source::Assumed`]; no magnitude here is a claim about data.

use std::fmt;

use crate::kinetics::InvalidParameter;
use crate::numerics::ode::{integrate_rk4, OdeError};
use crate::parameter::{unit, Parameter, UnitMismatch};

/// Unit label for a capacitance, farad.
pub const CAPACITANCE_UNIT: &str = "F";
/// Unit label for an inductance, henry.
pub const INDUCTANCE_UNIT: &str = "H";

/// Index of each quantity in the integrator's state vector.
pub(crate) const V: usize = 0; // capacitor voltage
pub(crate) const I: usize = 1; // loop current (ignored when L = 0 or the load is open)
pub(crate) const E_LOAD: usize = 2; // energy delivered to the load
pub(crate) const E_SERIES: usize = 3; // energy dissipated in R
pub(crate) const E_SUPPLY: usize = 4; // energy drawn from the recharge supply
pub(crate) const E_CHARGE: usize = 5; // energy dissipated in R_charge
pub(crate) const N: usize = 6;

/// Why a [`CapacitiveSource`] or its discharge was refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CapacitiveError {
    /// An input is out of range.
    Parameter(InvalidParameter),
    /// A [`Parameter`] carries the wrong unit label.
    WrongUnit(UnitMismatch),
    /// `L = 0` and `R + R_load = 0`: an ideal short with no state to evolve.
    Singular,
    /// The integrator refused (bad step, or a non-finite state).
    Ode(OdeError),
}

impl fmt::Display for CapacitiveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Parameter(e) => write!(f, "{e}"),
            Self::WrongUnit(e) => write!(f, "{e}"),
            Self::Singular => f.write_str("L = 0 and R + R_load = 0: the loop is an ideal short"),
            Self::Ode(e) => write!(f, "capacitive discharge integration: {e:?}"),
        }
    }
}

impl std::error::Error for CapacitiveError {}

impl From<UnitMismatch> for CapacitiveError {
    fn from(e: UnitMismatch) -> Self {
        Self::WrongUnit(e)
    }
}

impl From<OdeError> for CapacitiveError {
    fn from(e: OdeError) -> Self {
        Self::Ode(e)
    }
}

fn require(ok: bool, name: &'static str, reason: &'static str) -> Result<(), CapacitiveError> {
    if ok {
        Ok(())
    } else {
        Err(CapacitiveError::Parameter(InvalidParameter {
            name,
            reason,
        }))
    }
}

/// The recharge branch: a supply `V_s` charging the capacitor through
/// `R_charge`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Recharge {
    v_supply: Parameter,
    r_charge: Parameter,
}

impl Recharge {
    /// Builds the branch.
    ///
    /// # Errors
    ///
    /// [`CapacitiveError::WrongUnit`] for a wrong unit label;
    /// [`CapacitiveError::Parameter`] if `v_supply` is not finite or
    /// `r_charge` is not finite and positive.
    pub fn new(v_supply: Parameter, r_charge: Parameter) -> Result<Self, CapacitiveError> {
        v_supply.expect_unit("V_s", unit::VOLTAGE)?;
        r_charge.expect_unit("R_charge", unit::RESISTANCE)?;
        require(v_supply.value().is_finite(), "V_s", "must be finite")?;
        require(
            r_charge.value().is_finite() && r_charge.value() > 0.0,
            "R_charge",
            "must be finite and positive",
        )?;
        Ok(Self { v_supply, r_charge })
    }

    /// The supply voltage `V_s`.
    #[must_use]
    pub const fn v_supply(&self) -> Parameter {
        self.v_supply
    }

    /// The charging resistance `R_charge`.
    #[must_use]
    pub const fn r_charge(&self) -> Parameter {
        self.r_charge
    }
}

/// The load the capacitor discharges into.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Load {
    /// A fixed resistance (finite, non-negative).
    Resistance(Parameter),
    /// No load (conductance zero): no loop current flows.
    Open,
}

/// A charged capacitance with series `R` and `L` and an optional recharge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CapacitiveSource {
    c: Parameter,
    v0: Parameter,
    r: Parameter,
    l: Parameter,
    recharge: Option<Recharge>,
}

impl CapacitiveSource {
    /// Builds a source: `C` charged to `V0`, series `R` and `L`.
    ///
    /// `R = 0` with `L > 0` is a valid pure LC loop; `L = 0` reduces the loop
    /// to the algebraic RC form.
    ///
    /// # Errors
    ///
    /// [`CapacitiveError::WrongUnit`] for a wrong unit label;
    /// [`CapacitiveError::Parameter`] if `C` is not finite and positive, `V0`
    /// is not finite, or `R` or `L` is not finite and non-negative.
    pub fn new(
        c: Parameter,
        v0: Parameter,
        r: Parameter,
        l: Parameter,
        recharge: Option<Recharge>,
    ) -> Result<Self, CapacitiveError> {
        c.expect_unit("C", CAPACITANCE_UNIT)?;
        v0.expect_unit("V0", unit::VOLTAGE)?;
        r.expect_unit("R", unit::RESISTANCE)?;
        l.expect_unit("L", INDUCTANCE_UNIT)?;
        require(
            c.value().is_finite() && c.value() > 0.0,
            "C",
            "must be finite and positive",
        )?;
        require(v0.value().is_finite(), "V0", "must be finite")?;
        require(
            r.value().is_finite() && r.value() >= 0.0,
            "R",
            "must be finite and non-negative",
        )?;
        require(
            l.value().is_finite() && l.value() >= 0.0,
            "L",
            "must be finite and non-negative",
        )?;
        Ok(Self {
            c,
            v0,
            r,
            l,
            recharge,
        })
    }

    /// The capacitance `C`.
    #[must_use]
    pub const fn c(&self) -> Parameter {
        self.c
    }

    /// The initial capacitor voltage `V0`.
    #[must_use]
    pub const fn v0(&self) -> Parameter {
        self.v0
    }

    /// The series resistance `R`.
    #[must_use]
    pub const fn r(&self) -> Parameter {
        self.r
    }

    /// The series inductance `L`.
    #[must_use]
    pub const fn l(&self) -> Parameter {
        self.l
    }

    /// The recharge branch, if on.
    #[must_use]
    pub const fn recharge(&self) -> Option<Recharge> {
        self.recharge
    }

    /// The initially stored energy `C V0² / 2`, in joules.
    #[must_use]
    pub fn initial_energy(&self) -> f64 {
        0.5 * self.c.value() * self.v0.value() * self.v0.value()
    }

    /// Total loop resistance `R + R_load`, or `None` for an open load.
    fn loop_resistance(&self, load: Load) -> Result<Option<f64>, CapacitiveError> {
        match load {
            Load::Open => Ok(None),
            Load::Resistance(rl) => {
                rl.expect_unit("R_load", unit::RESISTANCE)?;
                require(
                    rl.value().is_finite() && rl.value() >= 0.0,
                    "R_load",
                    "must be finite and non-negative",
                )?;
                if self.l.value() == 0.0 && self.r.value() + rl.value() == 0.0 {
                    return Err(CapacitiveError::Singular);
                }
                Ok(Some(self.r.value() + rl.value()))
            }
        }
    }

    /// The loop current for state `y`: algebraic `v / R_t` when `L = 0`, the
    /// state `i` otherwise, and zero for an open load.
    pub(crate) fn current(&self, rt: Option<f64>, y: &[f64; N]) -> f64 {
        match rt {
            None => 0.0,
            Some(rt) if self.l.value() == 0.0 => y[V] / rt,
            Some(_) => y[I],
        }
    }

    /// The state derivative `dy/dt` for `y = [v, i, E_load, E_R, E_supply,
    /// E_R_charge]`, with `rt = R + R_load` (`None` for an open load).
    ///
    /// `pub(crate)` so that a coupled solver can step the source itself
    /// (`integrate_rk4` is only the closed discharge).
    pub(crate) fn state_derivative(&self, rt: Option<f64>, y: &[f64; N]) -> [f64; N] {
        let i = self.current(rt, y);
        let (i_s, p_supply, p_charge) = match self.recharge {
            Some(rc) => {
                let i_s = (rc.v_supply.value() - y[V]) / rc.r_charge.value();
                (
                    i_s,
                    rc.v_supply.value() * i_s,
                    i_s * i_s * rc.r_charge.value(),
                )
            }
            None => (0.0, 0.0, 0.0),
        };
        let mut d = [0.0; N];
        d[V] = (i_s - i) / self.c.value();
        d[I] = match rt {
            Some(rt) if self.l.value() > 0.0 => (y[V] - rt * i) / self.l.value(),
            _ => 0.0,
        };
        let rt_load = rt.map_or(0.0, |rt| rt - self.r.value());
        d[E_LOAD] = i * i * rt_load;
        d[E_SERIES] = i * i * self.r.value();
        d[E_SUPPLY] = p_supply;
        d[E_CHARGE] = p_charge;
        d
    }

    /// A step that resolves the fastest time scale of the loop, `1/20` of the
    /// shortest of `R_t C`, `√(LC)`, `L / R_t` and `R_charge C` that applies.
    ///
    /// # Errors
    ///
    /// As [`CapacitiveSource::discharge`] for the load.
    pub fn suggested_step(&self, load: Load) -> Result<f64, CapacitiveError> {
        let rt = self.loop_resistance(load)?;
        let (c, l) = (self.c.value(), self.l.value());
        let mut fastest = f64::INFINITY;
        let mut note = |t: f64| {
            if t.is_finite() && t > 0.0 {
                fastest = fastest.min(t);
            }
        };
        if let Some(rt) = rt {
            note(rt * c);
            if l > 0.0 {
                note((l * c).sqrt());
                note(l / rt);
            }
        }
        if let Some(rc) = self.recharge {
            note(rc.r_charge.value() * c);
        }
        if fastest.is_finite() {
            Ok(fastest / 20.0)
        } else {
            // Open load, no recharge: nothing evolves; any step will do.
            Ok(1.0)
        }
    }

    /// Discharges into `load` for `steps` RK4 steps of size `h` seconds.
    ///
    /// Starts at `v = V0`, `i = 0`.
    ///
    /// # Errors
    ///
    /// [`CapacitiveError::Singular`] for an ideal short;
    /// [`CapacitiveError::WrongUnit`] / [`CapacitiveError::Parameter`] for a
    /// bad load; [`CapacitiveError::Ode`] for a bad step or a non-finite
    /// state.
    pub fn discharge(
        &self,
        load: Load,
        h: f64,
        steps: usize,
    ) -> Result<Discharge, CapacitiveError> {
        let rt = self.loop_resistance(load)?;
        let mut y0 = [0.0; N];
        y0[V] = self.v0.value();
        let states = integrate_rk4(|_, y| self.state_derivative(rt, y), 0.0, y0, h, steps)?;

        let samples: Vec<Sample> = states
            .iter()
            .enumerate()
            .map(|(k, y)| Sample {
                time: (k as f64) * h,
                current: self.current(rt, y),
                voltage: y[V],
            })
            .collect();
        let peak_current = samples.iter().fold(0.0_f64, |m, s| m.max(s.current.abs()));
        let last = states[steps];
        let i_end = self.current(rt, &last);
        Ok(Discharge {
            step: h,
            samples,
            peak_current,
            delivered_energy: last[E_LOAD],
            series_dissipation: last[E_SERIES],
            supplied_energy: last[E_SUPPLY],
            charge_dissipation: last[E_CHARGE],
            remaining_energy: 0.5 * self.c.value() * last[V] * last[V],
            inductor_energy: 0.5 * self.l.value() * i_end * i_end,
            initial_energy: self.initial_energy(),
        })
    }
}

/// One sample of a discharge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sample {
    /// Time since the start of the discharge, seconds.
    pub time: f64,
    /// Loop current into the load, amperes.
    pub current: f64,
    /// Capacitor voltage, volts.
    pub voltage: f64,
}

/// The result of [`CapacitiveSource::discharge`].
#[derive(Debug, Clone, PartialEq)]
pub struct Discharge {
    /// The RK4 step used, seconds.
    pub step: f64,
    /// `steps + 1` samples at `k * step`.
    pub samples: Vec<Sample>,
    /// Largest `|i|` over the samples, amperes.
    pub peak_current: f64,
    /// Energy delivered to the load, joules.
    pub delivered_energy: f64,
    /// Energy dissipated in the series resistance `R`, joules.
    pub series_dissipation: f64,
    /// Energy drawn from the recharge supply (zero with the recharge off).
    pub supplied_energy: f64,
    /// Energy dissipated in `R_charge` (zero with the recharge off).
    pub charge_dissipation: f64,
    /// Energy left in the capacitor at the end, joules.
    pub remaining_energy: f64,
    /// Energy left in the inductor at the end, joules.
    pub inductor_energy: f64,
    /// The initial stored energy `C V0² / 2`, joules.
    pub initial_energy: f64,
}

impl Discharge {
    /// `initial + supplied − (delivered + dissipated + remaining)`, joules:
    /// zero in exact arithmetic, so its size is the integration error.
    #[must_use]
    pub fn energy_residual(&self) -> f64 {
        self.initial_energy + self.supplied_energy
            - (self.delivered_energy
                + self.series_dissipation
                + self.charge_dissipation
                + self.remaining_energy
                + self.inductor_energy)
    }
}

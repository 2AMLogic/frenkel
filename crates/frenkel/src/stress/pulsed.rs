//! Unipolar pulsed stress (M9): the square wave of [`PulsedStress`], with
//! [`MAX_PULSE_EDGES`] as its numerical guard, and the McPherson 2023
//! frequency term on its on-state field, [`FrequencyTerm`] with the bond
//! dipole moment [`MCPHERSON2023_P0`].
//!
//! This is a private submodule of [`super`]: every public item here is
//! re-exported there, so the public paths stay `crate::stress::*`. The
//! model, what it assumes and its sources are documented on the items (the
//! duty-cycle factor and the closed form `Γ(t)` on [`PulsedStress`]; Eq. (16)
//! and Eqs. (18)–(19) of McPherson, *AIP Advances* 13, 055217 (2023) on
//! [`FrequencyTerm`]), and `docs/data-provenance.md` has the rows.

use super::{check_common, require};
use crate::integrator::Stress;
use crate::kinetics::{Drive, DriveKind, GenerationRate, InvalidParameter};
use crate::parameter::{Parameter, Source};

/// The most breakpoints (on and off edges) a [`PulsedStress`] will
/// precompute. `assumed`: a numerical guard against a horizon that is many
/// orders of magnitude longer than the period, not a physical quantity.
pub const MAX_PULSE_EDGES: usize = 100_000;

/// `p0 = 6.8 e·Å` in C m: the bond dipole moment of the thermochemical-E law
/// for the frequency term, from refs. 38 and 39 of McPherson, AIP Advances
/// 13, 055217 (2023), as stated in the issue that scopes it (#235; the
/// equations are verified on #213). Build the law with this `p0` and with
/// [`FrequencyTerm::reference_local_field_factor`] as `L`, so that
/// `p_eff = p0 L = 13.6 e·Å`.
pub const MCPHERSON2023_P0: Parameter = Parameter::new(
    6.8 * 1.602_176_634e-29,
    "C m",
    Source::Citation("doi:10.1063/5.0150268 (refs. 38, 39)"),
    None,
);

/// The frequency term of McPherson, "Physical model for the frequency
/// dependence of time-dependent dielectric breakdown (TDDB)", *AIP Advances*
/// 13, 055217 (2023), doi:10.1063/5.0150268 (**\[read\]**), Eqs. (16),
/// (18)–(19), as a scale factor on the on-state field of a
/// [`PulsedStress`].
///
/// The permittivity falls with frequency as a fractional power law,
/// Eq. (16): `ε_r(f) = ε_r(f0) (f0 / f)^n`. The local field of Eqs.
/// (18)–(19) is `E_loc = L E_ox` with `L = (2 + ε_r) / 3`, so against a law
/// built with `L(f0)` the on-state field is scaled by
///
/// ```text
/// s(f) = L(f) / L(f0) = (2 + ε_r(f)) / (2 + ε_r(f0)).
/// ```
///
/// Eq. (20)'s exponential factor is **not** coded: it emerges from the
/// law's `exp(p0 L E / kT)` at the scaled field,
/// `p_eff (1 − s) = p0 ε_r(f0) (1 − (f0/f)^n) / 3`.
///
/// The parameters are `n = 0.01` (chosen by McPherson 2023 to match the
/// cumulative on-time `T_BD ∝ f^0.3` NMOS data of M. Arabi et al., IRPS 2022,
/// paper P25, doi:10.1109/IRPS48227.2022.9764503, **\[read\]**, the only data
/// McPherson 2023 compares with; Arabi et al. measure 28 nm FDSOI NMOS/PMOS
/// from 1 kHz to 1 GHz at 125 °C and 2.6–3.2 V and do not state `n = 0.01` or
/// Eq. (16) themselves), `ε_r(f0) = 4` (Table I) and `f0 = 1 kHz` (read from
/// Fig. 19). Because `n` is calibrated to that data, a comparison with Fig. 19
/// checks the implementation, not the physics.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FrequencyTerm {
    eps_r: Parameter,
    f0: Parameter,
    n: Parameter,
}

impl FrequencyTerm {
    /// The top of the fitted range, Hz (McPherson 2023 Fig. 19, 1 GHz).
    pub const MAX_FREQUENCY: f64 = 1.0e9;

    /// A term from `ε_r(f0)` (unit `"1"`, `> 0`), `f0` (unit `"Hz"`,
    /// `0 < f0 ≤ 1 GHz`) and `n` (unit `"1"`, `≥ 0`).
    ///
    /// # Errors
    ///
    /// [`InvalidParameter`] naming the first parameter with a wrong unit
    /// label or an out-of-range value.
    pub fn new(eps_r: Parameter, f0: Parameter, n: Parameter) -> Result<Self, InvalidParameter> {
        for (name, unit, p, ok, reason) in [
            ("eps_r", "1", eps_r, eps_r.value() > 0.0, "out of range"),
            (
                "f0",
                "Hz",
                f0,
                f0.value() > 0.0 && f0.value() <= Self::MAX_FREQUENCY,
                "must be in (0, 1 GHz]",
            ),
            ("n", "1", n, n.value() >= 0.0, "out of range"),
        ] {
            require(
                p.unit() == unit,
                name,
                "unit label differs from the expected",
            )?;
            require(ok, name, reason)?;
        }
        Ok(Self { eps_r, f0, n })
    }

    /// The values of McPherson 2023: `ε_r(f0) = 4`, `f0 = 1 kHz`,
    /// `n = 0.01`.
    #[must_use]
    pub const fn mcpherson_2023() -> Self {
        Self {
            eps_r: Parameter::new(
                4.0,
                "1",
                Source::Citation("doi:10.1063/5.0150268 (Table I)"),
                None,
            ),
            f0: Parameter::new(
                1.0e3,
                "Hz",
                Source::Citation("doi:10.1063/5.0150268 (read from Fig. 19)"),
                None,
            ),
            n: Parameter::new(
                0.01,
                "1",
                Source::Citation("doi:10.1063/5.0150268 (calibrated to Arabi 2022)"),
                None,
            ),
        }
    }

    /// `ε_r(f0)`, `f0` and `n` with their units and sources, in that order,
    /// named as [`FrequencyTerm::new`] names them.
    #[must_use]
    pub const fn parameters(&self) -> [(&'static str, Parameter); 3] {
        [("eps_r", self.eps_r), ("f0", self.f0), ("n", self.n)]
    }

    /// `f0`, Hz.
    #[must_use]
    pub const fn f0(&self) -> f64 {
        self.f0.value()
    }

    /// The exponent `n`.
    #[must_use]
    pub const fn n(&self) -> f64 {
        self.n.value()
    }

    /// `ε_r(f0)`.
    #[must_use]
    pub const fn eps_r_f0(&self) -> f64 {
        self.eps_r.value()
    }

    /// Eq. (16): `ε_r(f) = ε_r(f0) (f0 / f)^n`.
    #[must_use]
    pub fn permittivity(&self, frequency: f64) -> f64 {
        self.eps_r.value() * (self.f0.value() / frequency).powf(self.n.value())
    }

    /// `L(f) = (2 + ε_r(f)) / 3` (Eqs. (18)–(19)).
    #[must_use]
    pub fn local_field_factor(&self, frequency: f64) -> f64 {
        (2.0 + self.permittivity(frequency)) / 3.0
    }

    /// `L(f0)`, the `L` parameter of the [`ThermochemicalE`](crate::kinetics::thermochemical_e::ThermochemicalE) the term scales
    /// (2 for `ε_r = 4`).
    #[must_use]
    pub fn reference_local_field_factor(&self) -> Parameter {
        Parameter::new(
            self.local_field_factor(self.f0.value()),
            "1",
            Source::Formula("doi:10.1063/5.0150268 Eqs. (18)-(19): (2 + eps_r(f0)) / 3"),
            None,
        )
    }

    /// `s(f) = L(f) / L(f0)`, the factor on the on-state field.
    #[must_use]
    pub fn field_scale(&self, frequency: f64) -> f64 {
        self.local_field_factor(frequency) / self.local_field_factor(self.f0.value())
    }
}

/// Unipolar pulsed stress: a square wave of period `P`, duty cycle `D`
/// (the on fraction), on voltage `V_on` and off voltage `V_off`, held at
/// temperature `T` over a finite horizon. The wave starts on at `t = 0`.
///
/// The drive is piecewise constant, so the integrator needs no time step:
/// every edge is a breakpoint ([`Stress::breakpoints`]) and `Γ` is integrated
/// (separable path) or the clock rescaled (next-reaction path) exactly per
/// segment. The edges are `k P` (rising, `k ≥ 1`) and `k P + D P` (falling),
/// each computed by one multiplication and one addition from the integer `k`,
/// so no rounding accumulates across periods.
///
/// [`Stress::drive`] is right-continuous (the value after the edge);
/// [`Stress::drive_before`] returns the left limit.
///
/// # Duty-cycle factor
///
/// With no recovery and no frequency term, and a law with `g(V_off) = 0`,
/// only the on time accumulates damage: `Γ(t) = g_on · t_on(t)`, so for
/// `P ≪ t_DC / D` the time to failure is `t_DC / D`, where `t_DC` is the
/// constant-voltage value at `V_on`. This is the first factor of McPherson,
/// "Physical model for the frequency dependence of time-dependent dielectric
/// breakdown (TDDB)", *AIP Advances* 13, 055217 (2023),
/// doi:10.1063/5.0150268, Eq. (20), `(t_on + t_off) / t_on = 1 / D`
/// (**\[read\]**: the paper is recorded as read in `docs/roadmap.md`,
/// reference list, for Eqs. (16)–(21); the factor itself is
/// **\[textbook\]**, derived here). The frequency term of
/// that equation and any recovery kinetics are not modelled. With a nonzero
/// off rate the exact factor is `1 / (D + (1 − D) g_off / g_on)`.
///
/// Within one period `Γ` is a sawtooth about the line `g_on D t`, so a
/// breakdown time differs from `t_DC / D` by at most `(1 − D) P`.
///
/// ```
/// use frenkel::integrator::Stress;
/// use frenkel::stress::PulsedStress;
///
/// let s = PulsedStress::new(1.0, 0.25, 4.0, 0.0, 2.0e-9, 300.0, 10.0).unwrap();
/// assert_eq!(s.drive(0.1, 0).voltage, Some(4.0));
/// assert_eq!(s.drive(0.25, 0).voltage, Some(0.0)); // right-continuous
/// assert_eq!(s.drive_before(0.25, 0).voltage, Some(4.0)); // left limit
/// assert_eq!(&s.breakpoints()[..3], &[0.25, 1.0, 1.25]);
/// assert!(s.is_piecewise_constant());
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct PulsedStress {
    period: f64,
    duty: f64,
    on: Drive,
    off: Drive,
    horizon: f64,
    /// Strictly increasing edges in `(0, horizon)`, alternating falling,
    /// rising, falling, ... (the wave starts on). Empty for `duty = 1`, and
    /// empty (not materialised) for [`PulsedStress::without_edges`].
    edges: Vec<f64>,
    /// False for [`PulsedStress::without_edges`]: the phase is then computed
    /// from `t`, and `edges` is empty whatever the horizon.
    materialised: bool,
    frequency: Option<FrequencyTerm>,
}

impl PulsedStress {
    /// A pulsed stress of period `period` (s), duty cycle `duty` in `(0, 1]`,
    /// on and off voltages `v_on`, `v_off` (V), across an oxide of thickness
    /// `oxide_thickness` (m) at temperature `temperature` (K), ending at
    /// `horizon` (s).
    ///
    /// # Errors
    ///
    /// [`InvalidParameter`] for the first of `period` (not finite and
    /// positive), `duty` (outside `(0, 1]`), `V_on`, `V_off` (not finite and
    /// non-negative), `t_ox`, `T`, `horizon` (not finite and positive) that
    /// is out of range; for a horizon that gives more than
    /// [`MAX_PULSE_EDGES`] edges; and for edges that do not resolve in `f64`
    /// (`D P` or `(1 − D) P` too small against `k P` to give distinct,
    /// increasing edges). Nothing is clamped. `duty = 1` has no edges and is
    /// the constant voltage `V_on`.
    pub fn new(
        period: f64,
        duty: f64,
        v_on: f64,
        v_off: f64,
        oxide_thickness: f64,
        temperature: f64,
        horizon: f64,
    ) -> Result<Self, InvalidParameter> {
        Self::build(
            period,
            duty,
            v_on,
            v_off,
            oxide_thickness,
            temperature,
            horizon,
            true,
        )
    }

    /// As [`PulsedStress::new`], but the edges are not materialised: there is
    /// no [`MAX_PULSE_EDGES`] limit and [`Stress::breakpoints`] is empty, so
    /// a horizon of any number of periods is cheap. The phase of
    /// [`Stress::drive`] is computed from `t` as `r = t − ⌊t/P⌋ P`, on while
    /// `r < D P`, so at an edge it can differ from [`PulsedStress::new`]'s by
    /// the rounding of that subtraction.
    ///
    /// This is for a run with the closed form
    /// [`PulsedStress::cumulative`], passed to
    /// [`Problem::with_cumulative`](crate::integrator::Problem::with_cumulative),
    /// on the separable path. Without the closed form the integrator would integrate `Γ`
    /// over no breakpoints and get a wrong answer, so do not omit it.
    /// [`Stress::is_piecewise_constant`] is false, so the next-reaction and
    /// per-cell-hazard paths, which need the edges, refuse this stress.
    ///
    /// # Errors
    ///
    /// As [`PulsedStress::new`], without the edge-count and edge-resolution
    /// errors.
    pub fn without_edges(
        period: f64,
        duty: f64,
        v_on: f64,
        v_off: f64,
        oxide_thickness: f64,
        temperature: f64,
        horizon: f64,
    ) -> Result<Self, InvalidParameter> {
        Self::build(
            period,
            duty,
            v_on,
            v_off,
            oxide_thickness,
            temperature,
            horizon,
            false,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn build(
        period: f64,
        duty: f64,
        v_on: f64,
        v_off: f64,
        oxide_thickness: f64,
        temperature: f64,
        horizon: f64,
        materialise: bool,
    ) -> Result<Self, InvalidParameter> {
        require(
            period.is_finite() && period > 0.0,
            "period",
            "must be finite and positive",
        )?;
        require(
            duty.is_finite() && duty > 0.0 && duty <= 1.0,
            "duty",
            "must be in (0, 1]",
        )?;
        require(
            v_on.is_finite() && v_on >= 0.0,
            "V_on",
            "must be finite and non-negative",
        )?;
        require(
            v_off.is_finite() && v_off >= 0.0,
            "V_off",
            "must be finite and non-negative",
        )?;
        check_common(oxide_thickness, temperature)?;
        require(
            horizon.is_finite() && horizon > 0.0,
            "horizon",
            "must be finite and positive",
        )?;
        let drive = |v: f64| {
            Drive::new(temperature)
                .with_voltage(v)
                .with_field(v / oxide_thickness)
        };
        let edges = if duty == 1.0 || !materialise {
            Vec::new()
        } else {
            Self::edges(period, duty, horizon)?
        };
        Ok(Self {
            period,
            duty,
            on: drive(v_on),
            off: drive(v_off),
            horizon,
            edges,
            materialised: materialise,
            frequency: None,
        })
    }

    /// Turns the frequency term on, at the frequency `1 / P`.
    ///
    /// The on-state field becomes `s(f) E_ox` with `E_ox = V_on / t_ox` and
    /// `s(f) = `[`FrequencyTerm::field_scale`]; the off state and the
    /// voltage are unchanged. The wave is a field, so this is for a law that
    /// reads [`Drive::field`] built with the local-field factor
    /// [`FrequencyTerm::reference_local_field_factor`]; a law that reads
    /// only the voltage (the power law) is not affected by the term, and
    /// [`PulsedStress::cumulative`] refuses it. [`Drive::field`] then holds
    /// the *effective* field `s(f) V_on / t_ox`, and the validity of the law
    /// is checked against that.
    ///
    /// # Errors
    ///
    /// [`InvalidParameter`] if a term is already set, or `1 / P` is outside
    /// `f0 ≤ f ≤` [`FrequencyTerm::MAX_FREQUENCY`] (to a relative `1e-9`):
    /// Eq. (16) is fitted only from 1 kHz to 1 GHz, and below `f0`
    /// `s > 1`, which nothing supports.
    pub fn with_frequency_term(mut self, term: FrequencyTerm) -> Result<Self, InvalidParameter> {
        require(
            self.frequency.is_none(),
            "frequency",
            "a frequency term is already set",
        )?;
        let f = 1.0 / self.period;
        let slack = 1.0e-9;
        require(
            f >= term.f0() * (1.0 - slack) && f <= FrequencyTerm::MAX_FREQUENCY * (1.0 + slack),
            "period",
            "1 / period must lie in [f0, 1 GHz], the range of McPherson 2023 Fig. 19",
        )?;
        let scale = term.field_scale(f.clamp(term.f0(), FrequencyTerm::MAX_FREQUENCY));
        self.on.field = self.on.field.map(|e| e * scale);
        self.frequency = Some(term);
        Ok(self)
    }

    /// The frequency term, if set.
    #[must_use]
    pub const fn frequency_term(&self) -> Option<&FrequencyTerm> {
        self.frequency.as_ref()
    }

    /// The edges below `horizon`: falling `k P + D P`, rising `(k + 1) P`.
    fn edges(period: f64, duty: f64, horizon: f64) -> Result<Vec<f64>, InvalidParameter> {
        let too_many = InvalidParameter {
            name: "horizon",
            reason: "gives more than MAX_PULSE_EDGES edges",
        };
        let unresolved = InvalidParameter {
            name: "duty",
            reason: "on and off times must resolve against the period in f64",
        };
        let on_time = duty * period;
        let mut edges = Vec::new();
        let mut k = 0.0_f64;
        loop {
            // Counted in f64 so that a huge horizon cannot overflow an
            // integer; the loop stops at the cap long before `k` loses
            // integer resolution.
            for edge in [k * period + on_time, (k + 1.0) * period] {
                if edge >= horizon {
                    return Ok(edges);
                }
                if edges.len() == MAX_PULSE_EDGES {
                    return Err(too_many);
                }
                if edges.last().is_some_and(|&last| edge <= last) || edge <= 0.0 {
                    return Err(unresolved);
                }
                edges.push(edge);
            }
            k += 1.0;
        }
    }

    /// The period, s.
    #[must_use]
    pub const fn period(&self) -> f64 {
        self.period
    }

    /// The duty cycle (on fraction).
    #[must_use]
    pub const fn duty(&self) -> f64 {
        self.duty
    }

    /// True if the wave is on just after `t` (right-continuous).
    fn is_on_after(&self, t: f64) -> bool {
        if self.materialised {
            self.edges.partition_point(|&e| e <= t) % 2 == 0
        } else {
            self.duty == 1.0 || self.phase(t) < self.duty * self.period
        }
    }

    /// `t − ⌊t/P⌋ P`, for the stress without materialised edges.
    fn phase(&self, t: f64) -> f64 {
        let t = t.max(0.0);
        t - (t / self.period).floor() * self.period
    }

    /// The closed form `Γ(t)` of any separable `law` under this stress,
    /// for [`Problem::with_cumulative`](crate::integrator::Problem::with_cumulative):
    /// with `n = ⌊t / P⌋` whole periods and `r = t − n P`,
    ///
    /// ```text
    /// Γ(t) = g_on (n D P + min(r, D P)) + g_off (n (1 − D) P + max(r − D P, 0))
    /// ```
    ///
    /// For `duty = 1` it is `g_on t`, bit for bit [`ConstantVoltage`](super::ConstantVoltage)'s.
    /// It is continuous in `t`; its value at an edge differs from the
    /// integrator's quadrature only by rounding. With the frequency term on,
    /// `g_on` is the law's rate at the scaled field.
    ///
    /// # Panics
    ///
    /// If the frequency term is on and `law` does not read the field
    /// ([`DriveKind::Field`] or [`DriveKind::FieldAndCurrent`]): the term
    /// scales only the field, so such a law would silently ignore it.
    pub fn cumulative(&self, law: &dyn GenerationRate) -> impl Fn(f64) -> f64 + Sync + Copy {
        assert!(
            self.frequency.is_none()
                || matches!(
                    law.drive_kind(),
                    DriveKind::Field | DriveKind::FieldAndCurrent
                ),
            "the frequency term scales the field; this law does not read it"
        );
        let g_on = law.rate(&self.on);
        let g_off = law.rate(&self.off);
        let (period, duty) = (self.period, self.duty);
        let on_time = duty * period;
        move |t: f64| {
            let t = t.max(0.0);
            if duty == 1.0 {
                return g_on * t;
            }
            let n = (t / period).floor();
            let r = t - n * period;
            g_on * (n * on_time + r.min(on_time))
                + g_off * (n * (period - on_time) + (r - on_time).max(0.0))
        }
    }
}

impl Stress for PulsedStress {
    fn drive(&self, t: f64, _defects: u32) -> Drive {
        if self.is_on_after(t) {
            self.on
        } else {
            self.off
        }
    }

    /// At an edge, the value before it; elsewhere [`Stress::drive`].
    fn drive_before(&self, t: f64, _defects: u32) -> Drive {
        if !self.materialised {
            let r = self.phase(t);
            let on = self.duty == 1.0 || t <= 0.0 || (r > 0.0 && r <= self.duty * self.period);
            return if on { self.on } else { self.off };
        }
        let n = self.edges.partition_point(|&e| e <= t);
        let before = if n > 0 && self.edges[n - 1] == t {
            n - 1
        } else {
            n
        };
        if before % 2 == 0 {
            self.on
        } else {
            self.off
        }
    }

    fn is_piecewise_constant(&self) -> bool {
        self.materialised
    }

    fn breakpoints(&self) -> &[f64] {
        &self.edges
    }

    fn end_time(&self) -> f64 {
        self.horizon
    }
}

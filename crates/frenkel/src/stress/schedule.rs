//! Bias schedules: a stress written as an ordered list of segments, each
//! giving a potential for every conductor over a duration (#61).
//!
//! Design: `docs/design/m2-kinetics.md`, section 6 ("Bias schedules"). A
//! [`Schedule`] is plain data: one [`Terminal`] per conductor per
//! [`Segment`], `Driven { start, end }` (linear in time across the segment,
//! constant when `start == end`), `Ramping { start, rate }` (linear at a
//! given rate) or `Floating`, a duration and an optional current compliance.
//! A [`ScheduledStress`] is a schedule set on the M2
//! two-conductor stack, ready for the integrator: it is an
//! [`integrator::Stress`](crate::integrator::Stress), so the integrator reads
//! `Drive(t)` and, for a separable law, the cumulative
//! `Γ(t) = ∫₀ᵗ g(t′) dt′` through it.
//!
//! # Linear segments
//!
//! A segment is linear in time, not constant, so that a voltage ramp is one
//! segment and the constant-voltage and ramp stresses of #30 are one-segment
//! schedules ([`Schedule::constant_voltage`], [`Schedule::voltage_ramp`]).
//! Every segment of a [`ScheduledStress`] is evaluated by a [`VoltageRamp`]
//! in the segment's own time `τ = t − t_k`: the drive and the closed-form
//! `Γ` of each segment are #30's, not a second implementation, and a ramp
//! with rate zero is #30's constant voltage bit for bit.
//!
//! # Open-ended last segment
//!
//! The last segment may have duration `f64::INFINITY` (#145): it runs until
//! breakdown, and [`Stress::end_time`] is `+∞`, as for #30's modes. An
//! infinite duration on any other segment is refused
//! ([`ScheduleError::Duration`]). An open-ended segment cannot ramp between
//! two potentials, since it has no end; a conductor in it is held
//! ([`Terminal::held`]), ramps at a given rate ([`Terminal::Ramping`]) or
//! floats. M2 also refuses an open-ended segment whose bias falls towards
//! `0 V` ([`ScheduleError::OpenEndedFall`]): it would cross zero.
//!
//! A one-segment open-ended schedule is #30's `ConstantVoltage` or
//! `VoltageRamp` as the same problem, so it reproduces #30's `t_BD` bit for
//! bit unconditionally (`crates/frenkel/tests/stress_schedule.rs`):
//! `Schedule::constant_voltage(v, f64::INFINITY)`, or one open-ended segment
//! with `Ramping { start: v0, rate }` on conductor 0 against conductor 1
//! held at `0 V`. A *finite* one-segment schedule reproduces it only under
//! two conditions. The segment must end after `2 t_BD` of every sample and
//! after `37 / g(0)`: the integrator's root solve starts its bracket at
//! `E / g(0)` (`E ≤ 53 ln 2 ≈ 36.7`) and clamps it at a finite end of the
//! stress, so an earlier end changes the bracket and the last bits of
//! `t_BD`. And for a `Driven` ramp, `(V_end − V_start) / duration` must be
//! the ramp rate exactly (a `Ramping` terminal carries the rate itself).
//!
//! # `Γ` across segments
//!
//! `Γ` accumulates; it does not restart at a boundary. With segment `k`
//! starting at `t_k` and its own closed form `γ_k(τ)`,
//!
//! ```text
//! Γ(t) = Γ_k + γ_k(t − t_k),   Γ_{k+1} = Γ_k + γ_k(d_k),   Γ_0 = 0
//! ```
//!
//! **\[textbook\]**: the integral of a piecewise function is the sum of its
//! pieces. The offsets `Γ_k` are summed once, in segment order, when the
//! closure is built, so `Γ` is continuous at each boundary bit for bit (the
//! left limit `Γ_k + γ_k(d_k)` is the same sum as `Γ_{k+1} + γ_{k+1}(0)`).
//! Closed forms: [`ScheduledStress::power_law_cumulative`] and
//! [`ScheduledStress::thermochemical_e_cumulative`]. Any other separable law
//! uses the integrator's fixed-order quadrature, which is cut at the segment
//! boundaries ([`Stress::breakpoints`]).
//!
//! Validity at a boundary: [`Stress::drive`] is right-continuous, so
//! `drive(b)` at a boundary `b` is the start of the next segment. The end of
//! the segment that finishes at `b`, which a linear segment ending in a jump
//! reaches only as `t → b⁻`, is [`Stress::drive_before`], and the integrator
//! checks validity at both (#141). A ramp to 6 V followed by 0 V therefore
//! reports the 6 V peak against a law valid to 5 V.
//!
//! # State across a boundary
//!
//! The integrator holds one variate per cell for the whole sample and one
//! consumed hazard shared by every vacant cell, so a boundary changes only
//! the rate. The defect set (every cell with `E_i ≤ Γ(t)`), and with it the
//! broken region, which in M2 is the percolation path that ends the sample,
//! is the same just before and just after a boundary. Temperature is not
//! state in M2: it is an input of each segment ("Temperature per segment"
//! below), and updating it from Joule heating is M5 (#21, #60).
//!
//! # Temperature per segment
//!
//! A segment may carry its own temperature ([`Segment::with_temperature`]);
//! without one it takes the setpoint given to [`ScheduledStress::new`]. The
//! drive of the segment, and its closed-form `γ_k`, are evaluated at that
//! temperature, and `Γ` stays additive across a temperature step: what is
//! carried across the boundary is the accumulated `Γ`, not the elapsed time.
//! For a separable law the hazard of a cell is `λ(t) = g(drive(t))` and
//! `Γ(t) = ∫ g`, so the defect set `{E_i ≤ Γ(t)}` depends on the history only
//! through `Γ`, and `Γ` is a sum over segments whatever each `g` is. See
//! `docs/design/m9-schedule.md` for the argument under each M2 law.
//!
//! # Repeats
//!
//! [`repeat`] writes a body of segments several times in a row; the copies
//! are ordinary segments, so every check of [`Schedule::new`] applies to
//! each, and the expanded count is capped at [`MAX_SEGMENTS`].
//!
//! # Failure by segment
//!
//! [`failure_by_segment`] reads the fraction of samples that have failed by
//! the end of every segment, with a Wilson interval, from the samples'
//! `t_BD`.
//!
//! # What M2 can run
//!
//! A schedule may hold any number of conductors and floating entries; that
//! is the shape the N-conductor field map (#57) reads. M2 has only the
//! uniform field of a two-electrode stack, `E = V / t_ox` with
//! `V = φ₀ − φ₁` (conductor 0 against conductor 1). [`ScheduledStress::new`]
//! refuses a floating entry or a conductor count other than two with a
//! typed [`ScheduleError`]; it solves no field. It also refuses a segment
//! whose bias changes sign inside it: write a sign change as two segments
//! that meet at `0 V`, so that `|V|` is linear within every segment.
//!
//! # Polarity: assumed
//!
//! The drive carries the magnitudes `|V|` and `|E| = |V| / t_ox`, so a
//! negative bias ages the oxide exactly as a positive one of the same size.
//! This convention is `assumed`. The sources were checked on 2026-11-06
//! (#140; design note, section 6). For the power law, Wu et al. (2002)
//! \[read\] makes no statement that `n` or the voltage acceleration depends
//! on polarity, so the convention is consistent with the source but not
//! confirmed by it. For the thermochemical E model, McPherson and Mogul
//! (1998) \[read\] (#96) work with the field magnitude and make no
//! statement that the rate depends on its sign, so the convention is again
//! consistent with the source but not confirmed by it. Hydrogen release reads `|V|` from its own source
//! ([`crate::kinetics::hydrogen_release`]), where `|V|` is the electron
//! energy only for the accumulation polarity (design note, section 2.4). No
//! source makes a law polarity-dependent, so the sign is not carried
//! through the drive.
//!
//! # Compliance: carried, inert
//!
//! A segment may carry a current compliance (A). It is validated and
//! stored, and nothing reads it in M2: enforcing it needs the stack's
//! current (M4) and the compliance circuit (M5).
//!
//! # Determinism
//!
//! A [`ScheduledStress`] is immutable once built, has no interior
//! mutability and draws no random numbers. Segment lookup is a binary
//! search on the cumulative end times stored at construction, never a
//! running sum, so a time maps to the same segment on every thread.

use std::fmt;

use super::{check_common, check_current_density, VoltageRamp};
use crate::dbm_stats::{Interval, Proportion, Z_95};
use crate::integrator::{SampleResult, Stress};
use crate::kinetics::power_law::PowerLaw;
use crate::kinetics::thermochemical_e::ThermochemicalE;
use crate::kinetics::{Drive, InvalidParameter};

/// What one conductor does during a [`Segment`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Terminal {
    /// Driven to a potential (V) that moves linearly from `start` at the
    /// beginning of the segment to `end` at its end.
    Driven {
        /// Potential at the start of the segment, V.
        start: f64,
        /// Potential at the end of the segment, V.
        end: f64,
    },
    /// Driven to a potential (V) that starts at `start` at the beginning of
    /// the segment and moves at `rate` (V/s): `start + rate · τ` in the
    /// segment's own time `τ`. The form an open-ended segment uses for a
    /// ramp (module documentation); it is valid in a finite segment too.
    Ramping {
        /// Potential at the start of the segment, V.
        start: f64,
        /// Rate of change of the potential, V/s.
        rate: f64,
    },
    /// Not driven: the potential follows from the field solve (#57).
    Floating,
}

impl Terminal {
    /// Driven and held at `potential` (V) for the whole segment.
    #[must_use]
    pub const fn held(potential: f64) -> Self {
        Self::Driven {
            start: potential,
            end: potential,
        }
    }
}

/// One segment of a [`Schedule`]: a duration, one [`Terminal`] per
/// conductor and an optional current compliance. Validated by
/// [`Schedule::new`].
#[derive(Debug, Clone, PartialEq)]
pub struct Segment {
    duration: f64,
    terminals: Vec<Terminal>,
    compliance: Option<f64>,
    temperature: Option<f64>,
}

impl Segment {
    /// A segment of `duration` (s) with one entry per conductor. The last
    /// segment of a schedule may have `duration = f64::INFINITY`: it runs
    /// until breakdown (module documentation).
    #[must_use]
    pub fn new(duration: f64, terminals: impl Into<Vec<Terminal>>) -> Self {
        Self {
            duration,
            terminals: terminals.into(),
            compliance: None,
            temperature: None,
        }
    }

    /// Sets the temperature (K) of this segment, in place of the setpoint
    /// given to [`ScheduledStress::new`] (module documentation, "Temperature
    /// per segment").
    #[must_use]
    pub const fn with_temperature(mut self, temperature: f64) -> Self {
        self.temperature = Some(temperature);
        self
    }

    /// The segment's own temperature, K, if set.
    #[must_use]
    pub const fn temperature(&self) -> Option<f64> {
        self.temperature
    }

    /// Sets the current compliance (A). Carried and validated, not enforced
    /// in M2 (module documentation).
    #[must_use]
    pub const fn with_compliance(mut self, current: f64) -> Self {
        self.compliance = Some(current);
        self
    }

    /// The duration, s.
    #[must_use]
    pub const fn duration(&self) -> f64 {
        self.duration
    }

    /// One entry per conductor.
    #[must_use]
    pub fn terminals(&self) -> &[Terminal] {
        &self.terminals
    }

    /// The current compliance, A, if set. Inert in M2.
    #[must_use]
    pub const fn compliance(&self) -> Option<f64> {
        self.compliance
    }
}

/// Why a [`Schedule`] or a [`ScheduledStress`] was refused. `segment` and
/// `conductor` are 0-based indices.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ScheduleError {
    /// The schedule has no segments.
    Empty,
    /// A segment has no conductor entries.
    NoConductors {
        /// The segment.
        segment: usize,
    },
    /// A segment's conductor count differs from the first segment's.
    ConductorCount {
        /// The segment.
        segment: usize,
        /// The first segment's count.
        expected: usize,
        /// This segment's count.
        found: usize,
    },
    /// A duration is NaN or not positive, or is infinite on a segment other
    /// than the last.
    Duration {
        /// The segment.
        segment: usize,
    },
    /// A finite segment's end time does not lie strictly after its start in
    /// `f64` (the duration is lost to rounding), or is not finite.
    EndTime {
        /// The segment.
        segment: usize,
    },
    /// A driven potential or rate is not finite.
    Potential {
        /// The segment.
        segment: usize,
        /// The conductor.
        conductor: usize,
    },
    /// An open-ended segment drives a conductor `Driven { start, end }` with
    /// `start != end`: a ramp to an end it never reaches. Use
    /// [`Terminal::Ramping`].
    OpenEndedRamp {
        /// The segment.
        segment: usize,
        /// The conductor.
        conductor: usize,
    },
    /// A compliance is not finite and positive.
    Compliance {
        /// The segment.
        segment: usize,
    },
    /// A segment's own temperature is not finite and positive.
    Temperature {
        /// The segment.
        segment: usize,
    },
    /// A repeat count is zero.
    RepeatZero,
    /// The schedule, or a repeated group, would hold more than
    /// [`MAX_SEGMENTS`] segments once expanded.
    TooManySegments,
    /// M2: a floating conductor needs the field solve of #57.
    Floating {
        /// The segment.
        segment: usize,
        /// The conductor.
        conductor: usize,
    },
    /// M2: the uniform-field stack has exactly two conductors.
    NotTwoConductors {
        /// The schedule's conductor count.
        found: usize,
    },
    /// M2: the bias `φ₀ − φ₁`, or its rate over the segment, is not finite.
    Bias {
        /// The segment.
        segment: usize,
    },
    /// M2: the bias changes sign inside a segment.
    CrossesZero {
        /// The segment.
        segment: usize,
    },
    /// M2: the bias of an open-ended segment falls towards `0 V`, so it
    /// would cross zero.
    OpenEndedFall {
        /// The segment.
        segment: usize,
    },
    /// M2: an oxide thickness, temperature or current density the stress
    /// cannot use.
    Parameter(InvalidParameter),
}

impl fmt::Display for ScheduleError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => f.write_str("a schedule needs at least one segment"),
            Self::NoConductors { segment } => {
                write!(f, "segment {segment} has no conductor entries")
            }
            Self::ConductorCount {
                segment,
                expected,
                found,
            } => write!(
                f,
                "segment {segment} has {found} conductors, the first segment has {expected}"
            ),
            Self::Duration { segment } => write!(
                f,
                "segment {segment}: duration must be positive, and finite except on the \
                 last segment"
            ),
            Self::EndTime { segment } => write!(
                f,
                "segment {segment}: end time is not finite or not after its start"
            ),
            Self::Potential { segment, conductor } => write!(
                f,
                "segment {segment}, conductor {conductor}: potential and rate must be finite"
            ),
            Self::OpenEndedRamp { segment, conductor } => write!(
                f,
                "segment {segment}, conductor {conductor}: an open-ended segment cannot ramp \
                 to an end potential; use Terminal::Ramping"
            ),
            Self::Compliance { segment } => write!(
                f,
                "segment {segment}: compliance must be finite and positive"
            ),
            Self::Temperature { segment } => write!(
                f,
                "segment {segment}: temperature must be finite and positive"
            ),
            Self::RepeatZero => f.write_str("a repeat count must be at least 1"),
            Self::TooManySegments => write!(
                f,
                "the schedule would hold more than {MAX_SEGMENTS} segments once repeats are \
                 expanded"
            ),
            Self::Floating { segment, conductor } => write!(
                f,
                "segment {segment}, conductor {conductor}: a floating conductor needs the \
                 field solve (#57), which M2 does not have"
            ),
            Self::NotTwoConductors { found } => write!(
                f,
                "M2 runs a two-conductor stack; the schedule has {found} conductors"
            ),
            Self::Bias { segment } => write!(f, "segment {segment}: bias is not finite"),
            Self::CrossesZero { segment } => write!(
                f,
                "segment {segment}: the bias changes sign; split it at 0 V into two segments"
            ),
            Self::OpenEndedFall { segment } => write!(
                f,
                "segment {segment}: the open-ended segment's bias falls towards 0 V and \
                 would cross it"
            ),
            Self::Parameter(p) => write!(f, "{p}"),
        }
    }
}

impl std::error::Error for ScheduleError {}

impl From<InvalidParameter> for ScheduleError {
    fn from(p: InvalidParameter) -> Self {
        Self::Parameter(p)
    }
}

/// The most segments a [`Schedule`] may hold, and the most a [`repeat`] may
/// expand to: the counterpart of
/// [`MAX_PULSE_EDGES`](super::MAX_PULSE_EDGES) for pulses.
pub const MAX_SEGMENTS: usize = 100_000;

/// `body` written `count` times in a row: the expansion of a repeated
/// segment or group, before [`Schedule::new`] checks every copy as an
/// ordinary segment.
///
/// # Errors
///
/// [`ScheduleError::RepeatZero`] for `count = 0`;
/// [`ScheduleError::TooManySegments`] if the result would exceed
/// [`MAX_SEGMENTS`].
pub fn repeat(body: &[Segment], count: u64) -> Result<Vec<Segment>, ScheduleError> {
    if count == 0 {
        return Err(ScheduleError::RepeatZero);
    }
    let total = usize::try_from(count)
        .ok()
        .and_then(|c| c.checked_mul(body.len()))
        .filter(|&n| n <= MAX_SEGMENTS)
        .ok_or(ScheduleError::TooManySegments)?;
    let mut out = Vec::with_capacity(total);
    for _ in 0..count {
        out.extend_from_slice(body);
    }
    Ok(out)
}

/// The segment containing `t`, from the cumulative end times `ends`.
/// Segment `k` covers `[t_k, t_{k+1})`; a time at a boundary belongs to the
/// segment that starts there. Times before 0 map to the first segment,
/// times at or past the end to the last.
fn segment_at(ends: &[f64], t: f64) -> usize {
    ends.partition_point(|&e| e <= t).min(ends.len() - 1)
}

/// An ordered, non-empty list of [`Segment`]s with the same conductor count.
/// Immutable once built.
///
/// ```
/// use frenkel::stress::schedule::{Schedule, Segment, Terminal};
///
/// // A unipolar pulse: 2 V for 1 ms, then 0 V for 1 ms.
/// let s = Schedule::new(vec![
///     Segment::new(1e-3, [Terminal::held(2.0), Terminal::held(0.0)]),
///     Segment::new(1e-3, [Terminal::held(0.0), Terminal::held(0.0)]),
/// ])
/// .unwrap();
/// assert_eq!(s.conductors(), 2);
/// assert_eq!(s.end_time(), 2e-3);
/// assert_eq!(s.segment_at(1e-3), 1);
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Schedule {
    segments: Vec<Segment>,
    ends: Vec<f64>,
}

impl Schedule {
    /// Validates `segments` and stores their cumulative end times once.
    ///
    /// # Errors
    ///
    /// The first of: [`ScheduleError::Empty`]; for each segment in order,
    /// [`ScheduleError::NoConductors`], [`ScheduleError::ConductorCount`],
    /// [`ScheduleError::Duration`], [`ScheduleError::Potential`],
    /// [`ScheduleError::OpenEndedRamp`], [`ScheduleError::Compliance`],
    /// [`ScheduleError::Temperature`], [`ScheduleError::EndTime`];
    /// [`ScheduleError::TooManySegments`] before any of them for more than
    /// [`MAX_SEGMENTS`] segments.
    pub fn new(segments: Vec<Segment>) -> Result<Self, ScheduleError> {
        let expected = segments
            .first()
            .ok_or(ScheduleError::Empty)?
            .terminals
            .len();
        if segments.len() > MAX_SEGMENTS {
            return Err(ScheduleError::TooManySegments);
        }
        let last = segments.len() - 1;
        let mut ends = Vec::with_capacity(segments.len());
        let mut start = 0.0_f64;
        for (segment, s) in segments.iter().enumerate() {
            let found = s.terminals.len();
            if found == 0 {
                return Err(ScheduleError::NoConductors { segment });
            }
            if found != expected {
                return Err(ScheduleError::ConductorCount {
                    segment,
                    expected,
                    found,
                });
            }
            // `+∞` is open-ended, allowed on the last segment only.
            let open = s.duration == f64::INFINITY;
            if !(s.duration > 0.0 && (s.duration.is_finite() || (open && segment == last))) {
                return Err(ScheduleError::Duration { segment });
            }
            for (conductor, t) in s.terminals.iter().enumerate() {
                match *t {
                    Terminal::Driven { start, end } => {
                        if !(start.is_finite() && end.is_finite()) {
                            return Err(ScheduleError::Potential { segment, conductor });
                        }
                        if open && start != end {
                            return Err(ScheduleError::OpenEndedRamp { segment, conductor });
                        }
                    }
                    Terminal::Ramping { start, rate } => {
                        if !(start.is_finite() && rate.is_finite()) {
                            return Err(ScheduleError::Potential { segment, conductor });
                        }
                    }
                    Terminal::Floating => {}
                }
            }
            if let Some(c) = s.compliance {
                if !(c.is_finite() && c > 0.0) {
                    return Err(ScheduleError::Compliance { segment });
                }
            }
            if let Some(t) = s.temperature {
                if !(t.is_finite() && t > 0.0) {
                    return Err(ScheduleError::Temperature { segment });
                }
            }
            let end = start + s.duration;
            if !(open || (end.is_finite() && end > start)) {
                return Err(ScheduleError::EndTime { segment });
            }
            ends.push(end);
            start = end;
        }
        Ok(Self { segments, ends })
    }

    /// One segment of `duration` (s) holding conductor 0 at `voltage` (V)
    /// against conductor 1 at 0 V: #30's constant voltage as a schedule.
    /// With `duration = f64::INFINITY` it is open-ended and the same problem
    /// as #30's `ConstantVoltage` (module documentation).
    ///
    /// # Errors
    ///
    /// As [`Schedule::new`].
    pub fn constant_voltage(voltage: f64, duration: f64) -> Result<Self, ScheduleError> {
        Self::voltage_ramp(voltage, voltage, duration)
    }

    /// One segment of `duration` (s) taking conductor 0 linearly from
    /// `start` to `end` (V) against conductor 1 at 0 V: #30's voltage ramp
    /// as a schedule, with ramp rate `(end − start) / duration`. For an
    /// open-ended ramp, write one segment of duration `f64::INFINITY` with
    /// [`Terminal::Ramping`] (module documentation).
    ///
    /// # Errors
    ///
    /// As [`Schedule::new`]; [`ScheduleError::OpenEndedRamp`] for an
    /// infinite `duration` with `start != end`.
    pub fn voltage_ramp(start: f64, end: f64, duration: f64) -> Result<Self, ScheduleError> {
        Self::new(vec![Segment::new(
            duration,
            [Terminal::Driven { start, end }, Terminal::held(0.0)],
        )])
    }

    /// The segments, in order.
    #[must_use]
    pub fn segments(&self) -> &[Segment] {
        &self.segments
    }

    /// The number of conductors (the same in every segment).
    #[must_use]
    pub fn conductors(&self) -> usize {
        self.segments[0].terminals.len()
    }

    /// The cumulative end time of each segment, s, strictly increasing. The
    /// last is `+∞` for an open-ended last segment.
    #[must_use]
    pub fn segment_ends(&self) -> &[f64] {
        &self.ends
    }

    /// The end of the last segment, s: when the stress stops, `+∞` for an
    /// open-ended last segment.
    #[must_use]
    pub fn end_time(&self) -> f64 {
        self.ends[self.ends.len() - 1]
    }

    /// The index of the segment containing `t` (s). A boundary time belongs
    /// to the segment that starts there; times before 0 map to the first
    /// segment and times at or past [`Schedule::end_time`] to the last.
    #[must_use]
    pub fn segment_at(&self, t: f64) -> usize {
        segment_at(&self.ends, t)
    }
}

/// The fraction of samples that have failed by the end of one segment.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SegmentFailure {
    /// The segment, 0-based.
    pub segment: usize,
    /// The end of the segment, s: `+∞` for an open-ended last segment.
    pub end: f64,
    /// Samples whose `t_BD` falls in this segment or an earlier one.
    pub failed: u64,
    /// All samples.
    pub samples: u64,
    /// `failed / samples`; `None` with no samples.
    pub fraction: Option<f64>,
    /// The 95 % Wilson score interval of the fraction
    /// ([`Proportion::wilson`] at [`Z_95`]); `None` with no samples.
    pub interval: Option<Interval>,
}

/// The failure fraction at the end of every segment of `schedule`, from the
/// breakdown times `t_bd` (`None` for a sample that did not break down), and
/// the segment in which each sample failed.
///
/// A sample counts as failed by the end `t_k` of segment `k` if the segment
/// containing its `t_BD` is `k` or earlier, that is, if `t_BD < t_k`: a
/// boundary time belongs to the segment that starts there
/// ([`Schedule::segment_at`]), and the count agrees with the reported
/// segment. The last entry, at the end of the schedule, counts every sample
/// that broke down; a sample that did not is censored there (its entry in
/// the second return value is `None`).
#[must_use]
pub fn failure_by_segment(
    schedule: &Schedule,
    t_bd: &[Option<f64>],
) -> (Vec<SegmentFailure>, Vec<Option<usize>>) {
    let samples = t_bd.len() as u64;
    let failing: Vec<Option<usize>> = t_bd
        .iter()
        .map(|t| t.map(|t| schedule.segment_at(t)))
        .collect();
    let mut per_segment = vec![0_u64; schedule.segments.len()];
    for k in failing.iter().flatten() {
        per_segment[*k] += 1;
    }
    let mut failed = 0_u64;
    let rows = schedule
        .ends
        .iter()
        .zip(per_segment)
        .enumerate()
        .map(|(segment, (&end, n))| {
            failed += n;
            let p = Proportion {
                successes: failed,
                trials: samples,
            };
            SegmentFailure {
                segment,
                end,
                failed,
                samples,
                fraction: p.estimate(),
                interval: p.wilson(Z_95),
            }
        })
        .collect();
    (rows, failing)
}

/// The M2 bias `V = φ₀ − φ₁` of segment `segment`, as #30's ramp of the
/// magnitude: `(|V(0)|, sign, d|V|/dτ)`.
///
/// A finite segment with only `Driven` entries takes the rate
/// `(|V_end| − |V_start|) / duration`, as built in #61. Otherwise each driven
/// entry is a start and a rate (`Driven` gives `(end − start) / duration`,
/// which is zero in an open-ended segment, where `start == end`), and the
/// bias rate is their difference, carried exactly.
fn bias_of(segment: usize, s: &Segment) -> Result<(f64, f64, f64), ScheduleError> {
    let open = s.duration == f64::INFINITY;
    let entry = |conductor: usize| match s.terminals[conductor] {
        Terminal::Driven { start, end } => Ok((start, end, None)),
        Terminal::Ramping { start, rate } => Ok((start, start, Some(rate))),
        Terminal::Floating => Err(ScheduleError::Floating { segment, conductor }),
    };
    let (a, b) = (entry(0)?, entry(1)?);
    if !open && a.2.is_none() && b.2.is_none() {
        let (v_start, v_end) = (a.0 - b.0, a.1 - b.1);
        if !(v_start.is_finite() && v_end.is_finite()) {
            return Err(ScheduleError::Bias { segment });
        }
        if (v_start < 0.0 && v_end > 0.0) || (v_start > 0.0 && v_end < 0.0) {
            return Err(ScheduleError::CrossesZero { segment });
        }
        let sign = if v_start < 0.0 || v_end < 0.0 {
            -1.0
        } else {
            1.0
        };
        let (m_start, m_end) = (v_start.abs(), v_end.abs());
        let ramp_rate = (m_end - m_start) / s.duration;
        if !ramp_rate.is_finite() {
            return Err(ScheduleError::Bias { segment });
        }
        return Ok((m_start, sign, ramp_rate));
    }
    let rate = |e: (f64, f64, Option<f64>)| e.2.unwrap_or((e.1 - e.0) / s.duration);
    let v_start = a.0 - b.0;
    let v_rate = rate(a) - rate(b);
    if !(v_start.is_finite() && v_rate.is_finite()) {
        return Err(ScheduleError::Bias { segment });
    }
    let falls = (v_start > 0.0 && v_rate < 0.0) || (v_start < 0.0 && v_rate > 0.0);
    let negative = if open {
        if falls {
            return Err(ScheduleError::OpenEndedFall { segment });
        }
        v_start < 0.0 || (v_start == 0.0 && v_rate < 0.0)
    } else {
        let v_end = v_start + v_rate * s.duration;
        if !v_end.is_finite() {
            return Err(ScheduleError::Bias { segment });
        }
        if (v_start < 0.0 && v_end > 0.0) || (v_start > 0.0 && v_end < 0.0) {
            return Err(ScheduleError::CrossesZero { segment });
        }
        v_start < 0.0 || v_end < 0.0
    };
    let sign = if negative { -1.0 } else { 1.0 };
    // `+0.0` for a held bias of either sign, as on the `Driven` path.
    let ramp_rate = if v_rate == 0.0 { 0.0 } else { sign * v_rate };
    Ok((v_start.abs(), sign, ramp_rate))
}

/// One segment of a [`ScheduledStress`]: #30's ramp in the segment's own
/// time, for the magnitude `|V|`, and the sign of the bias.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Piece {
    start: f64,
    duration: f64,
    sign: f64,
    ramp: VoltageRamp,
}

impl Piece {
    /// The segment's own time `τ = t − t_k`, clamped to `[0, d_k]` and kept
    /// finite, so a held open-ended segment never evaluates `v₀ + 0·∞`. The
    /// cap sits on the upper bound, not on the result, so it changes nothing
    /// for a finite `d_k` and a NaN time still propagates as NaN.
    fn local(&self, t: f64) -> f64 {
        (t - self.start).clamp(0.0, self.duration.min(f64::MAX))
    }
}

/// A [`Schedule`] on the M2 two-conductor stack: a uniform field
/// `|E| = |V| / t_ox` with `V = φ₀ − φ₁`, temperature held at its setpoint
/// and an optional static current density. Implements
/// [`Stress`] for the integrator.
///
/// Past a finite [`Stress::end_time`] the stress has stopped: [`Stress::drive`]
/// returns the final drive (the integrator reads it there only to check
/// validity) and the cumulative closed forms stay at `Γ(end)`.
///
/// ```
/// use frenkel::integrator::Stress;
/// use frenkel::stress::schedule::{Schedule, ScheduledStress, Segment, Terminal};
///
/// // Bipolar: +3 V then -3 V, 1 s each, on a 2 nm oxide at 300 K.
/// let s = Schedule::new(vec![
///     Segment::new(1.0, [Terminal::held(3.0), Terminal::held(0.0)]),
///     Segment::new(1.0, [Terminal::held(-3.0), Terminal::held(0.0)]),
/// ])
/// .unwrap();
/// let stress = ScheduledStress::new(&s, 2.0e-9, 300.0).unwrap();
/// assert_eq!(stress.bias(0.5), 3.0);
/// assert_eq!(stress.bias(1.5), -3.0);
/// // The drive carries the magnitude (polarity convention: assumed).
/// assert_eq!(stress.drive(1.5, 0).voltage, Some(3.0));
/// assert_eq!(stress.breakpoints(), &[1.0]);
/// assert_eq!(stress.end_time(), 2.0);
/// assert!(stress.is_piecewise_constant());
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct ScheduledStress {
    pieces: Vec<Piece>,
    ends: Vec<f64>,
}

impl ScheduledStress {
    /// Sets `schedule` across an oxide of thickness `oxide_thickness` (m)
    /// at temperature `temperature` (K).
    ///
    /// # Errors
    ///
    /// [`ScheduleError::NotTwoConductors`] unless the schedule has two
    /// conductors; [`ScheduleError::Parameter`] for a `t_ox` or `T` that is
    /// not finite and positive; then, per segment in order,
    /// [`ScheduleError::Floating`], [`ScheduleError::Bias`],
    /// [`ScheduleError::CrossesZero`] and, for an open-ended last segment,
    /// [`ScheduleError::OpenEndedFall`] (module documentation).
    pub fn new(
        schedule: &Schedule,
        oxide_thickness: f64,
        temperature: f64,
    ) -> Result<Self, ScheduleError> {
        let found = schedule.conductors();
        if found != 2 {
            return Err(ScheduleError::NotTwoConductors { found });
        }
        check_common(oxide_thickness, temperature)?;
        let mut pieces = Vec::with_capacity(schedule.segments.len());
        let mut start = 0.0;
        for (segment, (s, &end_time)) in schedule.segments.iter().zip(&schedule.ends).enumerate() {
            let (m_start, sign, ramp_rate) = bias_of(segment, s)?;
            // A falling ramp is built here although `VoltageRamp::try_new`
            // refuses one: the segment stops at |V| = 0, so the voltage
            // never crosses zero, and #30's closed forms hold for R < 0.
            let ramp = VoltageRamp {
                v0: m_start,
                ramp_rate,
                oxide_thickness,
                temperature: s.temperature.unwrap_or(temperature),
                current_density: None,
            };
            pieces.push(Piece {
                start,
                duration: s.duration,
                sign,
                ramp,
            });
            start = end_time;
        }
        Ok(Self {
            pieces,
            ends: schedule.ends.clone(),
        })
    }

    /// Adds a static current density `j` (A/m²), the same at every `t`.
    ///
    /// # Panics
    ///
    /// Where [`ScheduledStress::try_with_current_density`] returns an error.
    #[must_use]
    pub fn with_current_density(self, j: f64) -> Self {
        self.try_with_current_density(j)
            .unwrap_or_else(|e| panic!("{e}"))
    }

    /// The fallible form of [`ScheduledStress::with_current_density`].
    ///
    /// # Errors
    ///
    /// [`ScheduleError::Parameter`] named `J` unless `j` is finite and
    /// non-negative.
    pub fn try_with_current_density(mut self, j: f64) -> Result<Self, ScheduleError> {
        check_current_density(j)?;
        for p in &mut self.pieces {
            p.ramp.current_density = Some(j);
        }
        Ok(self)
    }

    fn piece(&self, t: f64) -> &Piece {
        &self.pieces[segment_at(&self.ends, t)]
    }

    /// The index of the segment containing `t` (s), as
    /// [`Schedule::segment_at`].
    #[must_use]
    pub fn segment_at(&self, t: f64) -> usize {
        segment_at(&self.ends, t)
    }

    /// The signed bias `V(t) = φ₀ − φ₁`, V.
    #[must_use]
    pub fn bias(&self, t: f64) -> f64 {
        let p = self.piece(t);
        p.sign * p.ramp.voltage(p.local(t)).max(0.0)
    }

    /// The signed bias at breakdown, `V(t_BD)`, V, or `None` if the sample
    /// did not break down. As uncalibrated as `t_BD`
    /// ([`SampleResult::time_calibrated`]).
    #[must_use]
    pub fn breakdown_bias(&self, result: &SampleResult) -> Option<f64> {
        result.t_bd.map(|t| self.bias(t))
    }

    /// The closed-form `Γ(t)` of the power law through the schedule: #30's
    /// ramp closed form per segment, accumulated (module documentation).
    /// For [`Problem::with_cumulative`](crate::integrator::Problem::with_cumulative).
    pub fn power_law_cumulative<'a>(&self, law: &'a PowerLaw) -> impl Fn(f64) -> f64 + Sync + 'a {
        let parts: Vec<_> = self
            .pieces
            .iter()
            .map(|p| p.ramp.power_law_cumulative(law))
            .collect();
        self.chain(parts)
    }

    /// The closed-form `Γ(t)` of the thermochemical E model through the
    /// schedule: #30's ramp closed form per segment, accumulated (module
    /// documentation). For
    /// [`Problem::with_cumulative`](crate::integrator::Problem::with_cumulative).
    pub fn thermochemical_e_cumulative<'a>(
        &self,
        law: &'a ThermochemicalE,
    ) -> impl Fn(f64) -> f64 + Sync + 'a {
        let parts: Vec<_> = self
            .pieces
            .iter()
            .map(|p| p.ramp.thermochemical_e_cumulative(law))
            .collect();
        self.chain(parts)
    }

    /// `Γ(t) = Γ_k + γ_k(t − t_k)` from the per-segment closed forms
    /// `parts`, with the offsets `Γ_k` summed once, in segment order.
    fn chain<'a, F>(&self, parts: Vec<F>) -> impl Fn(f64) -> f64 + Sync + 'a
    where
        F: Fn(f64) -> f64 + Sync + 'a,
    {
        let pieces = self.pieces.clone();
        let ends = self.ends.clone();
        let mut offsets = Vec::with_capacity(parts.len());
        let mut acc = 0.0_f64;
        // The last segment's own `Γ` at its end is never an offset, and is
        // not evaluated: an open-ended segment has no end.
        let last = parts.len() - 1;
        for (k, (p, f)) in pieces.iter().zip(&parts).enumerate() {
            offsets.push(acc);
            if k < last {
                acc += f(p.duration);
            }
        }
        move |t: f64| {
            if t <= 0.0 {
                return 0.0;
            }
            let k = segment_at(&ends, t);
            offsets[k] + parts[k](pieces[k].local(t))
        }
    }
}

/// #30's ramp drive of `p` at its own time `tau`, with `|V|` clamped at
/// zero, so a segment that falls to `0 V` gives no negative magnitude from
/// rounding at its end.
fn piece_drive(p: &Piece, tau: f64) -> Drive {
    let mut d = p.ramp.drive(tau, 0);
    if d.voltage.is_some_and(|v| v < 0.0) {
        d.voltage = Some(0.0);
        d.field = Some(0.0);
    }
    d
}

impl Stress for ScheduledStress {
    /// #30's ramp drive of the segment containing `t`, in the segment's own
    /// time. `|V|` is clamped at zero, so a segment that falls to `0 V`
    /// gives no negative magnitude from rounding at its end.
    fn drive(&self, t: f64, _defects: u32) -> Drive {
        let p = self.piece(t);
        piece_drive(p, p.local(t))
    }

    /// At a segment boundary `t_{k+1}`, the end value of segment `k`, the
    /// one that finishes there, evaluated at its own time `τ = d_k` (#141).
    /// Everywhere else the drive is continuous and this is
    /// [`Stress::drive`].
    fn drive_before(&self, t: f64, defects: u32) -> Drive {
        let k = self.ends.partition_point(|&e| e < t);
        if k + 1 < self.ends.len() && self.ends[k] == t {
            let p = &self.pieces[k];
            piece_drive(p, p.duration)
        } else {
            self.drive(t, defects)
        }
    }

    /// True when every segment holds its bias constant.
    fn is_piecewise_constant(&self) -> bool {
        self.pieces.iter().all(|p| p.ramp.ramp_rate() == 0.0)
    }

    /// The segment boundaries: every cumulative end time but the last.
    fn breakpoints(&self) -> &[f64] {
        &self.ends[..self.ends.len() - 1]
    }

    /// The end of the last segment.
    fn end_time(&self) -> f64 {
        self.ends[self.ends.len() - 1]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn two(a: Terminal) -> [Terminal; 2] {
        [a, Terminal::held(0.0)]
    }

    #[test]
    fn construction_refuses_bad_schedules() {
        let ok = || Segment::new(1.0, two(Terminal::held(1.0)));
        assert_eq!(Schedule::new(vec![]), Err(ScheduleError::Empty));
        assert_eq!(
            Schedule::new(vec![Segment::new(1.0, [])]),
            Err(ScheduleError::NoConductors { segment: 0 })
        );
        assert_eq!(
            Schedule::new(vec![ok(), Segment::new(1.0, [Terminal::held(1.0)])]),
            Err(ScheduleError::ConductorCount {
                segment: 1,
                expected: 2,
                found: 1
            })
        );
        for d in [0.0, -1.0, f64::NAN, f64::NEG_INFINITY] {
            assert_eq!(
                Schedule::new(vec![ok(), Segment::new(d, two(Terminal::held(1.0)))]),
                Err(ScheduleError::Duration { segment: 1 })
            );
        }
        // Open-ended is allowed on the last segment only.
        let open = || Segment::new(f64::INFINITY, two(Terminal::held(1.0)));
        assert_eq!(
            Schedule::new(vec![open(), ok()]),
            Err(ScheduleError::Duration { segment: 0 })
        );
        assert_eq!(
            Schedule::new(vec![ok(), open(), ok()]),
            Err(ScheduleError::Duration { segment: 1 })
        );
        assert_eq!(
            Schedule::new(vec![open(), open()]),
            Err(ScheduleError::Duration { segment: 0 })
        );
        // An open-ended segment cannot ramp to an end potential.
        assert_eq!(
            Schedule::voltage_ramp(1.0, 2.0, f64::INFINITY),
            Err(ScheduleError::OpenEndedRamp {
                segment: 0,
                conductor: 0
            })
        );
        for (start, rate) in [(f64::NAN, 1.0), (1.0, f64::INFINITY), (1.0, f64::NAN)] {
            assert_eq!(
                Schedule::new(vec![Segment::new(
                    1.0,
                    [Terminal::held(0.0), Terminal::Ramping { start, rate }]
                )]),
                Err(ScheduleError::Potential {
                    segment: 0,
                    conductor: 1
                })
            );
        }
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let bad = Terminal::Driven { start: 1.0, end: v };
            assert_eq!(
                Schedule::new(vec![Segment::new(1.0, [Terminal::held(0.0), bad])]),
                Err(ScheduleError::Potential {
                    segment: 0,
                    conductor: 1
                })
            );
        }
        for c in [0.0, -1e-3, f64::NAN, f64::INFINITY] {
            assert_eq!(
                Schedule::new(vec![ok().with_compliance(c)]),
                Err(ScheduleError::Compliance { segment: 0 })
            );
        }
        // A duration lost to rounding against its start time, and an end
        // time that overflows.
        assert_eq!(
            Schedule::new(vec![ok(), Segment::new(1e-30, two(Terminal::held(1.0)))]),
            Err(ScheduleError::EndTime { segment: 1 })
        );
        let big = Segment::new(f64::MAX, two(Terminal::held(1.0)));
        assert_eq!(
            Schedule::new(vec![big.clone(), big]),
            Err(ScheduleError::EndTime { segment: 1 })
        );
    }

    #[test]
    fn compliance_and_floating_entries_are_carried() {
        let s = Schedule::new(vec![Segment::new(
            1.0,
            [Terminal::held(1.0), Terminal::Floating, Terminal::held(0.0)],
        )
        .with_compliance(1e-3)])
        .unwrap();
        assert_eq!(s.conductors(), 3);
        assert_eq!(s.segments()[0].compliance(), Some(1e-3));
        assert_eq!(s.segments()[0].terminals()[1], Terminal::Floating);
    }

    #[test]
    fn m2_refuses_what_it_cannot_run() {
        let three = Schedule::new(vec![Segment::new(
            1.0,
            [
                Terminal::held(1.0),
                Terminal::held(0.0),
                Terminal::held(0.0),
            ],
        )])
        .unwrap();
        assert_eq!(
            ScheduledStress::new(&three, 2e-9, 300.0),
            Err(ScheduleError::NotTwoConductors { found: 3 })
        );
        let floating = Schedule::new(vec![
            Segment::new(1.0, two(Terminal::held(1.0))),
            Segment::new(1.0, [Terminal::held(1.0), Terminal::Floating]),
        ])
        .unwrap();
        assert_eq!(
            ScheduledStress::new(&floating, 2e-9, 300.0),
            Err(ScheduleError::Floating {
                segment: 1,
                conductor: 1
            })
        );
        let crossing = Schedule::voltage_ramp(1.0, -1.0, 1.0).unwrap();
        assert_eq!(
            ScheduledStress::new(&crossing, 2e-9, 300.0),
            Err(ScheduleError::CrossesZero { segment: 0 })
        );
        let overflow = Schedule::new(vec![Segment::new(
            1.0,
            [Terminal::held(f64::MAX), Terminal::held(-f64::MAX)],
        )])
        .unwrap();
        assert_eq!(
            ScheduledStress::new(&overflow, 2e-9, 300.0),
            Err(ScheduleError::Bias { segment: 0 })
        );
        let cv = Schedule::constant_voltage(1.0, 1.0).unwrap();
        assert!(matches!(
            ScheduledStress::new(&cv, 0.0, 300.0),
            Err(ScheduleError::Parameter(InvalidParameter {
                name: "t_ox",
                ..
            }))
        ));
        let s = ScheduledStress::new(&cv, 2e-9, 300.0).unwrap();
        assert!(matches!(
            s.try_with_current_density(-1.0),
            Err(ScheduleError::Parameter(InvalidParameter { name: "J", .. }))
        ));
    }

    #[test]
    fn boundaries_belong_to_the_next_segment() {
        let s = Schedule::new(vec![
            Segment::new(1.0, two(Terminal::held(1.0))),
            Segment::new(2.0, two(Terminal::held(-2.0))),
            Segment::new(
                1.0,
                two(Terminal::Driven {
                    start: 0.0,
                    end: 4.0,
                }),
            ),
        ])
        .unwrap();
        assert_eq!(s.segment_ends(), &[1.0, 3.0, 4.0]);
        let st = ScheduledStress::new(&s, 2e-9, 300.0).unwrap();
        for (t, k, v) in [
            (-1.0, 0, 1.0),
            (0.0, 0, 1.0),
            (0.999, 0, 1.0),
            (1.0, 1, -2.0),
            (3.0, 2, 0.0),
            (3.5, 2, 2.0),
            (4.0, 2, 4.0),
            (10.0, 2, 4.0),
        ] {
            assert_eq!(st.segment_at(t), k, "t {t}");
            assert_eq!(st.bias(t), v, "t {t}");
            assert_eq!(st.drive(t, 0).voltage, Some(v.abs()), "t {t}");
            assert_eq!(st.drive(t, 0).temperature, 300.0);
        }
        assert_eq!(st.breakpoints(), &[1.0, 3.0]);
        assert_eq!(st.end_time(), 4.0);
        assert!(!st.is_piecewise_constant());
    }

    #[test]
    fn piece_local_propagates_nan_and_caps_infinity() {
        let ramp = VoltageRamp::new(1.0, 0.0, 2e-9, 300.0);
        let piece = |duration: f64| Piece {
            start: 1.0,
            duration,
            sign: 1.0,
            ramp,
        };
        for d in [2.0, f64::INFINITY] {
            assert!(piece(d).local(f64::NAN).is_nan());
        }
        assert_eq!(piece(f64::INFINITY).local(f64::INFINITY), f64::MAX);
        assert_eq!(piece(2.0).local(f64::INFINITY), 2.0);
        assert_eq!(piece(2.0).local(0.0), 0.0);
        assert_eq!(piece(2.0).local(2.5), 1.5);
    }

    #[test]
    fn open_ended_last_segment() {
        let ramp = |start: f64, rate: f64| Terminal::Ramping { start, rate };
        let s = Schedule::new(vec![
            Segment::new(1.0, two(Terminal::held(2.0))),
            Segment::new(1.0, two(Terminal::held(0.0))),
            Segment::new(f64::INFINITY, two(ramp(1.0, 0.25))),
        ])
        .unwrap();
        assert_eq!(s.segment_ends(), &[1.0, 2.0, f64::INFINITY]);
        assert_eq!(s.end_time(), f64::INFINITY);
        assert_eq!(s.segment_at(f64::INFINITY), 2);
        let st = ScheduledStress::new(&s, 2e-9, 300.0).unwrap();
        assert_eq!(st.end_time(), f64::INFINITY);
        assert_eq!(st.breakpoints(), &[1.0, 2.0]);
        assert_eq!(st.bias(1.5), 0.0);
        assert_eq!(st.bias(6.0), 2.0);
        assert_eq!(st.bias(1e6), 1.0 + 0.25 * (1e6 - 2.0));

        // Held or rising open-ended segments of either sign run; a falling
        // one is refused, as is a ramp on the grounded side that drives the
        // bias towards 0 V.
        for (a, b, ok, v) in [
            (Terminal::held(3.0), Terminal::held(0.0), true, 3.0),
            (Terminal::held(-3.0), Terminal::held(0.0), true, -3.0),
            (ramp(0.0, -1.0), Terminal::held(0.0), true, -4.0),
            (ramp(-1.0, -1.0), Terminal::held(0.0), true, -5.0),
            (Terminal::held(0.0), ramp(0.0, 1.0), true, -4.0),
            (ramp(1.0, -1.0), Terminal::held(0.0), false, 0.0),
            (ramp(-1.0, 1.0), Terminal::held(0.0), false, 0.0),
            (Terminal::held(1.0), ramp(0.0, 1.0), false, 0.0),
        ] {
            let s = Schedule::new(vec![Segment::new(f64::INFINITY, [a, b])]).unwrap();
            let st = ScheduledStress::new(&s, 2e-9, 300.0);
            if ok {
                let st = st.unwrap();
                assert_eq!(st.bias(4.0), v, "{a:?} {b:?}");
                assert_eq!(st.drive(4.0, 0).voltage, Some(v.abs()));
                assert_eq!(
                    st.is_piecewise_constant(),
                    matches!(a, Terminal::Driven { .. }) && matches!(b, Terminal::Driven { .. })
                );
            } else {
                assert_eq!(st, Err(ScheduleError::OpenEndedFall { segment: 0 }));
            }
        }

        // The power-law and E-model closed forms take an open-ended segment.
        let pl = PowerLaw::new(2e-9).unwrap();
        let g = st.power_law_cumulative(&pl);
        assert!(g(1e3).is_finite() && g(1e3) > g(10.0) && g(10.0) > g(1.5));
    }

    #[test]
    fn ramping_terminal_in_a_finite_segment() {
        // The rate is carried exactly; a ramp that crosses zero is refused.
        let s = Schedule::new(vec![Segment::new(
            0.7,
            [
                Terminal::Ramping {
                    start: 0.3,
                    rate: 0.1,
                },
                Terminal::held(0.0),
            ],
        )])
        .unwrap();
        let st = ScheduledStress::new(&s, 2e-9, 300.0).unwrap();
        assert_eq!(st.bias(0.5), 0.3 + 0.1 * 0.5);
        let crossing = Schedule::new(vec![Segment::new(
            1.0,
            [
                Terminal::Ramping {
                    start: 0.5,
                    rate: -1.0,
                },
                Terminal::held(0.0),
            ],
        )])
        .unwrap();
        assert_eq!(
            ScheduledStress::new(&crossing, 2e-9, 300.0),
            Err(ScheduleError::CrossesZero { segment: 0 })
        );
    }

    #[test]
    fn falling_segment_never_gives_a_negative_magnitude() {
        // 0.3 V down to 0 over 0.7 s: the ramp rate does not round-trip.
        let s = Schedule::new(vec![Segment::new(
            0.7,
            two(Terminal::Driven {
                start: -0.3,
                end: 0.0,
            }),
        )])
        .unwrap();
        let st = ScheduledStress::new(&s, 2e-9, 300.0).unwrap();
        let d = st.drive(0.7, 0);
        assert!(d.voltage.unwrap() >= 0.0 && d.field.unwrap() >= 0.0);
        assert!(st.bias(0.7) <= 0.0);
        assert_eq!(st.bias(0.0), -0.3);
    }
}

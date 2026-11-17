//! Closed-loop pulsed stress: pulse, read the low-bias current, then stop,
//! repeat or step the voltage (#361).
//!
//! Design: `docs/design/m9-closed-loop.md`. The controller is **not** a
//! second integrator. It emits ordinary [`Segment`]s for the schedule of
//! [`super::schedule`] one pulse at a time, hands each prefix schedule to the
//! integrator through a caller-supplied closure, and reads the defect events
//! that come back. `Γ` is carried by the integrator across segments exactly
//! as for an open-loop schedule, so a controller that takes no action emits
//! the open-loop segments and gets the open-loop result bit for bit.
//!
//! # Where the measured current comes from
//!
//! The damage state of a sample at time `t` is the set of defect events with
//! `time ≤ t` ([`Event`]), in the order they occurred. The caller supplies a
//! [`ReadCurrent`], the current at the read bias of a stack in that state
//! (for M4's stack: [`StackIv::at_stack_voltage`](crate::conduction::stack::StackIv::at_stack_voltage)
//! on a [`StackState`](crate::conduction::stack::StackState) with the defect
//! list and, once the defect set percolates, the breakdown spot on the path
//! of [`Detector::breakdown_path`]). No current proxy is introduced here, so
//! this module adds no data row to `docs/data-provenance.md`.
//!
//! # Monotone current, crossing time
//!
//! The current changes only at a defect event, so it is a step function of
//! time and the crossing time is the time of an event, not a root of a
//! continuous function. The crossing event is found by bisection on the
//! prefix length, which assumes the read current does not decrease as defects
//! are added; that is an assumption of M4's model that `tests/stress_closed_loop.rs`
//! checks against a linear scan for the stack used there. A caller whose
//! current is not monotone gets the first prefix that bisection lands on,
//! which is a crossing but not necessarily the first.
//!
//! # Determinism
//!
//! Everything here is sequential and draws no random numbers. A run over
//! samples is thread-count independent when each sample's closures are
//! (the integrator's are) and the outcomes are reduced in sample order.

use std::fmt;

use super::schedule::{Schedule, ScheduleError, Segment, Terminal};
use crate::compliance::quantile;
use crate::dbm_stats::{Interval, Proportion, Z_95};
use crate::integrator::{Event, SampleResult};
use crate::lattice::{Lattice, NeighbourRule};
use crate::percolation::Detector;

/// What happens to a pulse in which the current crosses the threshold.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Termination {
    /// The pulse runs to its end and the read after it detects the crossing.
    EndOfPulse,
    /// The pulse ends `delay` seconds after the current crosses the
    /// threshold (zero: stop at the crossing). A pulse that would end sooner
    /// is not lengthened.
    AfterCrossing {
        /// Delay after the crossing, s, finite and non-negative.
        delay: f64,
    },
}

/// The pulse train and the rule that steps it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LoopConfig {
    /// On-time of a pulse, s, finite and positive.
    pub on: f64,
    /// Rest at 0 V after each pulse, s, finite and non-negative (0: none).
    pub off: f64,
    /// Voltage of the first pulse, V, finite and positive.
    pub v_first: f64,
    /// Additive step of the voltage after a pulse that did not detect, V,
    /// finite (0: constant pulses).
    pub v_step: f64,
    /// Ceiling on a pulse voltage, V: a step past it is an error, not a clamp.
    pub v_max: f64,
    /// Read bias, V, finite and positive.
    pub v_read: f64,
    /// Detection threshold on the read current, A, finite and positive.
    pub threshold: f64,
    /// Cap on the number of pulses, at least 1.
    pub cap: u64,
    /// In-pulse termination rule.
    pub termination: Termination,
}

/// An error of the controller.
#[derive(Debug, Clone, PartialEq)]
pub enum LoopError {
    /// A cap of zero pulses.
    CapZero,
    /// A named configuration value that is not finite or out of range.
    Parameter(&'static str),
    /// A pulse voltage past `v_max` (or not positive); the 1-based pulse.
    VoltageCeiling {
        /// The pulse.
        pulse: u64,
    },
    /// The read current of an undamaged sample already meets the threshold.
    ThresholdBelowBackground,
    /// The read current closure failed.
    Read(String),
    /// The emitted schedule was refused.
    Schedule(ScheduleError),
}

impl fmt::Display for LoopError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::CapZero => write!(f, "the pulse cap must be at least 1"),
            Self::Parameter(n) => write!(f, "`{n}` is out of range"),
            Self::VoltageCeiling { pulse } => {
                write!(f, "pulse {pulse} would leave (0, v_max]")
            }
            Self::ThresholdBelowBackground => {
                write!(f, "the threshold is at or below the undamaged read current")
            }
            Self::Read(m) => write!(f, "read current: {m}"),
            Self::Schedule(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for LoopError {}

impl From<ScheduleError> for LoopError {
    fn from(e: ScheduleError) -> Self {
        Self::Schedule(e)
    }
}

impl LoopConfig {
    fn check(&self) -> Result<(), LoopError> {
        if self.cap == 0 {
            return Err(LoopError::CapZero);
        }
        let pos = |x: f64, n| {
            (x.is_finite() && x > 0.0)
                .then_some(())
                .ok_or(LoopError::Parameter(n))
        };
        pos(self.on, "on")?;
        pos(self.v_first, "v_first")?;
        pos(self.v_max, "v_max")?;
        pos(self.v_read, "v_read")?;
        pos(self.threshold, "threshold")?;
        if !(self.off.is_finite() && self.off >= 0.0) {
            return Err(LoopError::Parameter("off"));
        }
        if !self.v_step.is_finite() {
            return Err(LoopError::Parameter("v_step"));
        }
        if let Termination::AfterCrossing { delay } = self.termination {
            if !(delay.is_finite() && delay >= 0.0) {
                return Err(LoopError::Parameter("delay"));
            }
        }
        Ok(())
    }
}

/// The current (A) at bias `v` (V) of a sample whose defects are `defects`
/// (in event order) and whose breakdown spot, if it has formed, lies on
/// `spot_path`. See the module documentation.
pub type ReadCurrent<'a> = dyn Fn(&[u32], Option<&[u32]>, f64) -> Result<f64, String> + 'a;

/// Runs the integrator on a schedule and returns the sample's result with its
/// defect events (for example [`crate::integrator::run_sample_with_events`]
/// on a [`Problem`](crate::integrator::Problem) built on a
/// [`ScheduledStress`](super::schedule::ScheduledStress) of that schedule).
pub type RunSchedule<'a> = dyn Fn(&Schedule) -> (SampleResult, Vec<Event>) + 'a;

/// One emitted pulse.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PulseRecord {
    /// Voltage, V.
    pub voltage: f64,
    /// Start of the pulse, s of schedule time.
    pub start: f64,
    /// End of the on-time, s: `start + on`, or the in-pulse termination time.
    pub on_end: f64,
    /// Length of the on-time, s: `on`, or the shortened one of an in-pulse
    /// termination. Kept so sums of on-times do not subtract two clock times.
    pub on_time: f64,
}

/// The outcome of one sample.
#[derive(Debug, Clone, PartialEq)]
pub struct LoopOutcome {
    /// The 1-based pulse after (or in) which the threshold was met, or
    /// `None` if the cap was reached without detection.
    pub detected_at: Option<u64>,
    /// Schedule time of the crossing event, s.
    pub crossing_time: Option<f64>,
    /// The emitted pulses.
    pub pulses: Vec<PulseRecord>,
    /// The emitted schedule.
    pub schedule: Schedule,
    /// The integrator's result for the emitted schedule. For an in-pulse
    /// termination at the crossing itself (`delay = 0`) its `t_bd` may be
    /// `None` by rounding of the cut; [`LoopOutcome::events`] is
    /// authoritative.
    pub result: SampleResult,
    /// The defect events up to the end of the last emitted pulse (and
    /// breakdown): every event has `time <= end_of_stress`, including when
    /// the detecting pulse is cut.
    pub events: Vec<Event>,
    /// Total on-time of the emitted pulses, s.
    pub stress_time: f64,
    /// Read bias resistance `v_read / I` at the end of the last emitted
    /// pulse, ohm; `None` for a zero current.
    pub resistance: Option<f64>,
    /// End of the last emitted on-time, s.
    pub end_of_stress: f64,
    /// Breakdown spot path at the end of the stress, if the defect set had
    /// percolated.
    pub spot_path: Option<Vec<u32>>,
}

fn held(v: f64, duration: f64) -> Segment {
    Segment::new(duration, [Terminal::held(v), Terminal::held(0.0)])
}

/// The state at the end of `t_end`: defects with `time ≤ t_end`, and the
/// breakdown path if they percolate.
fn state_at(
    events: &[Event],
    t_end: f64,
    lattice: Lattice,
    rule: NeighbourRule,
) -> (Vec<u32>, Option<Vec<u32>>) {
    let mut det = Detector::new(lattice, rule);
    let mut cells = Vec::new();
    for e in events.iter().take_while(|e| e.time <= t_end) {
        cells.push(e.cell);
        det.add(e.cell);
    }
    (cells, det.breakdown_path())
}

/// Runs the closed loop on one sample.
///
/// After pulse `k` (voltage `v_first + (k − 1) v_step`) the read current is
/// compared with the threshold. At or above it the sample is detected and the
/// loop stops; below it the next pulse follows, up to `cap`. With
/// [`Termination::AfterCrossing`] the detecting pulse is cut `delay` after the
/// crossing event.
///
/// # Errors
///
/// [`LoopError::CapZero`] for a cap of zero, [`LoopError::Parameter`] for a
/// bad configuration value, [`LoopError::VoltageCeiling`] if a pulse voltage
/// is not in `(0, v_max]`, [`LoopError::ThresholdBelowBackground`] if the
/// undamaged sample already meets the threshold, and the errors of the read
/// closure and of [`Schedule::new`].
pub fn run_closed_loop(
    cfg: &LoopConfig,
    lattice: Lattice,
    rule: NeighbourRule,
    run: &RunSchedule<'_>,
    read: &ReadCurrent<'_>,
) -> Result<LoopOutcome, LoopError> {
    cfg.check()?;
    let current = |defects: &[u32], path: Option<&[u32]>| {
        read(defects, path, cfg.v_read).map_err(LoopError::Read)
    };
    if current(&[], None)? >= cfg.threshold {
        return Err(LoopError::ThresholdBelowBackground);
    }
    let period = cfg.on + cfg.off;
    let mut segments: Vec<Segment> = Vec::new();
    let mut pulses: Vec<PulseRecord> = Vec::new();
    let mut voltage = cfg.v_first;
    for k in 1..=cfg.cap {
        if !(voltage > 0.0 && voltage <= cfg.v_max) {
            return Err(LoopError::VoltageCeiling { pulse: k });
        }
        let start = (k - 1) as f64 * period;
        segments.push(held(voltage, cfg.on));
        if cfg.off > 0.0 {
            segments.push(held(0.0, cfg.off));
        }
        let schedule = Schedule::new(segments.clone())?;
        let (result, mut events) = run(&schedule);
        pulses.push(PulseRecord {
            voltage,
            start,
            on_end: start + cfg.on,
            on_time: cfg.on,
        });

        // Spot path, if the events percolate (breakdown is the last event).
        let mut det = Detector::new(lattice, rule);
        let cells: Vec<u32> = events.iter().map(|e| e.cell).collect();
        for &c in &cells {
            det.add(c);
        }
        let path = det.breakdown_path();
        let at = |j: usize| -> Result<f64, LoopError> {
            let spot = if j == cells.len() {
                path.as_deref()
            } else {
                None
            };
            current(&cells[..j], spot)
        };
        let detected = !cells.is_empty() && at(cells.len())? >= cfg.threshold;
        if !detected {
            if k < cfg.cap {
                voltage += cfg.v_step;
                continue;
            }
            let (defects, spot_path) = state_at(&events, f64::INFINITY, lattice, rule);
            let resistance = resistance_of(cfg, &defects, spot_path.as_deref(), read)?;
            let end_of_stress = pulses[pulses.len() - 1].on_end;
            return Ok(LoopOutcome {
                detected_at: None,
                crossing_time: None,
                stress_time: pulses.iter().map(|p| p.on_time).sum(),
                pulses,
                schedule,
                result,
                events,
                resistance,
                end_of_stress,
                spot_path,
            });
        }

        // Smallest prefix whose current meets the threshold (bisection).
        let (mut lo, mut hi) = (0_usize, cells.len()); // at(lo) < th <= at(hi)
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            if at(mid)? >= cfg.threshold {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        let t_cross = events[hi - 1].time;
        let mut final_schedule = schedule;
        let mut final_result = result;
        let mut end_of_stress = start + cfg.on;
        if let Termination::AfterCrossing { delay } = cfg.termination {
            let t_end = t_cross + delay;
            if t_end < start + cfg.on {
                end_of_stress = t_end;
                let last = pulses.len() - 1;
                pulses[last].on_end = t_end;
                pulses[last].on_time = t_end - start;
                let mut cut = segments.clone();
                let idx = cut.len() - if cfg.off > 0.0 { 2 } else { 1 };
                cut[idx] = held(voltage, t_end - start);
                final_schedule = Schedule::new(cut)?;
                final_result = run(&final_schedule).0;
                // Events are time-sorted; drop those after the cut (the
                // crossing event at `t_end` when `delay = 0` is kept).
                events.truncate(events.partition_point(|e| e.time <= t_end));
            }
        }
        let (defects, spot_path) = state_at(&events, end_of_stress, lattice, rule);
        let resistance = resistance_of(cfg, &defects, spot_path.as_deref(), read)?;
        return Ok(LoopOutcome {
            detected_at: Some(k),
            crossing_time: Some(t_cross),
            stress_time: pulses.iter().map(|p| p.on_time).sum(),
            pulses,
            schedule: final_schedule,
            result: final_result,
            events,
            resistance,
            end_of_stress,
            spot_path,
        });
    }
    unreachable!("cap >= 1 and the last pulse returns")
}

fn resistance_of(
    cfg: &LoopConfig,
    defects: &[u32],
    spot: Option<&[u32]>,
    read: &ReadCurrent<'_>,
) -> Result<Option<f64>, LoopError> {
    let i = read(defects, spot, cfg.v_read).map_err(LoopError::Read)?;
    Ok((i != 0.0 && i.is_finite()).then(|| cfg.v_read / i.abs()))
}

/// The energy (J) delivered by the pulses of `outcome`: the sum over pulses
/// of `V ∫ I dt` over the on-time, with `I` the terminal current at the pulse
/// voltage from `current` (defects, spot path, voltage), constant between
/// defect events. The rest at 0 V delivers none.
///
/// # Errors
///
/// [`LoopError::Read`] if `current` fails.
pub fn delivered_energy(
    outcome: &LoopOutcome,
    lattice: Lattice,
    rule: NeighbourRule,
    current: &ReadCurrent<'_>,
) -> Result<f64, LoopError> {
    let mut total = 0.0;
    for p in &outcome.pulses {
        // Breakpoints inside the pulse: event times strictly inside.
        let mut t0 = p.start;
        let mut times: Vec<f64> = outcome
            .events
            .iter()
            .map(|e| e.time)
            .filter(|&t| t > p.start && t < p.on_end)
            .collect();
        times.push(p.on_end);
        for t1 in times {
            // The state on (t0, t1] holds the events with time <= t0.
            let (defects, spot) = state_at(&outcome.events, t0, lattice, rule);
            let i = current(&defects, spot.as_deref(), p.voltage).map_err(LoopError::Read)?;
            total += p.voltage * i * (t1 - t0);
            t0 = t1;
        }
    }
    Ok(total)
}

/// Summary of an ensemble of [`LoopOutcome`]s.
#[derive(Debug, Clone, PartialEq)]
pub struct LoopSummary {
    /// Samples.
    pub samples: u64,
    /// Samples detected within the cap.
    pub detected: u64,
    /// Fraction undetected at the cap, with its 95 % Wilson interval.
    pub undetected_fraction: Option<f64>,
    /// 95 % Wilson interval of the undetected fraction.
    pub undetected_interval: Option<Interval>,
    /// Pulses to detection of every detected sample, ascending.
    pub pulses_to_detection: Vec<u64>,
    /// `(p, R)` quantiles (type 7) of the read resistance at the end of
    /// stress over the detected samples.
    pub resistance_quantiles: Vec<(f64, f64)>,
    /// Stress time (s) of a sample that used the full cap (the first such
    /// sample's), `None` if none did.
    pub full_cap_stress_time: Option<f64>,
}

/// Reduces `outcomes` (in sample order) at quantile `levels`.
///
/// # Errors
///
/// [`LoopError::Parameter`] for a level outside `[0, 1]`.
pub fn summarise(outcomes: &[LoopOutcome], levels: &[f64]) -> Result<LoopSummary, LoopError> {
    if levels.iter().any(|p| !(0.0..=1.0).contains(p)) {
        return Err(LoopError::Parameter("quantile level"));
    }
    let samples = outcomes.len() as u64;
    let mut pulses_to_detection: Vec<u64> = outcomes.iter().filter_map(|o| o.detected_at).collect();
    pulses_to_detection.sort_unstable();
    let detected = pulses_to_detection.len() as u64;
    let undetected = Proportion {
        successes: samples - detected,
        trials: samples,
    };
    let mut r: Vec<f64> = outcomes
        .iter()
        .filter(|o| o.detected_at.is_some())
        .filter_map(|o| o.resistance)
        .collect();
    r.sort_by(f64::total_cmp);
    Ok(LoopSummary {
        samples,
        detected,
        undetected_fraction: undetected.estimate(),
        undetected_interval: undetected.wilson(Z_95),
        pulses_to_detection,
        resistance_quantiles: levels
            .iter()
            .filter_map(|&p| quantile(&r, p).map(|q| (p, q)))
            .collect(),
        full_cap_stress_time: outcomes
            .iter()
            .find(|o| o.detected_at.is_none())
            .map(|o| o.stress_time),
    })
}

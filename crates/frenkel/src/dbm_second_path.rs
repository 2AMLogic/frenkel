//! M7: a second growth from an existing first path, on the three-conductor
//! geometry of [`crate::dbm_landing`] (issue #368, part 2).
//!
//! The question: after a first path has grown from the origin electrode and
//! landed on one conductor (`T` or `C`), does a later growth from the same
//! grown set reach the other one? There is no new growth routine
//! (`docs/design/m7-growth.md`, section 7): the second run is an ordinary
//! [`dbm::run_with`] whose origin conductor is the original origin cells
//! **plus the first path's cells** (`DbmRecord::grown`), stopping on contact
//! with the other conductor only ([`StopSet::Only`]).
//!
//! # The rule for the first path's conductivity
//!
//! **Modelling choice, not a sourced law.** The first path is an *ideal*
//! conductor held at the origin's potential `V_O`, and its contact with the
//! conductor it landed on is **not** a short: that conductor keeps its own
//! potential (each electrode is a stiff source). A short would put the origin
//! net and the landed conductor at one potential, and with `V_O` and `V_C`
//! different there is no bias left to grow in. A finite first-path
//! conductivity ([`dbm::Channel::Finite`]) is not used: `dbm::run_with` has no
//! input for a pre-grown set, so a finite first path cannot be expressed
//! without a new growth routine, which the growth loop's single-owner rule
//! excludes. The ideal rule is the limit of a first path far more conductive
//! than the dielectric; the report says that the result is for that limit.
//!
//! # The stopping rule that makes the question non-trivial
//!
//! With no threshold a growth always ends on a conductor: it can only fail by
//! the step limit, so the second path reaches the other conductor in every
//! run and the probability is 1 by construction. A threshold field `E_c`
//! (`DbmSpec::threshold`, section 4 of the design note) lets a growth stall
//! ([`StopReason::NoCandidate`]) when no candidate cell has `E >= E_c`. The
//! threshold is given as the ratio `E_c / E_0` to the uniform-gap field
//! `E_0 = |V_O - V_C| / (d_C h)`, `d_C` the rows from the origin row to the
//! counter row ([`threshold_field`]); it applies to both runs. It is an
//! assumed input, not a material value.
//!
//! # Randomness
//!
//!
//! Sample `s` of the first run draws from `(seed, s, step)`; the second run
//! from `(derived_seed(seed), s, step)`. The streams carry no purpose field
//! (`crate::rng`), so the second run must not share the first's seed.
//!
//! Every geometry, seed and run count is a test input, `assumed`
//! (`docs/data-provenance.md`, row "`dbm_second_path` inputs").

use std::fmt::Write as _;

use crate::dbm::{self, DbmOptions, DbmSpec, StopReason, StopSet};
use crate::dbm_landing::{
    base_geometry, first_contact, landing_spec, mirrored_geometry, LandingError, LandingGeometry,
    Outcome, COUNTER, THIRD,
};
use crate::dbm_stats::{Proportion, StatsError, Z_95};
use crate::parameter::{unit, Parameter, Source};
use crate::rng::{mix64, run_samples};
use crate::stats::summary::mean_and_standard_error;

/// Mixed into the seed of the second run (an arbitrary constant; only the
/// requirement that the second run's seed differ from the first's matters).
const SECOND_PATH_TAG: u64 = 0x0368_5EC0_4D9A_7400;

/// The seed of the second run for the first run's `seed`. A bijection of
/// `seed ^ tag`, so distinct seeds give distinct second seeds.
#[must_use]
pub const fn derived_seed(seed: u64) -> u64 {
    mix64(seed ^ SECOND_PATH_TAG)
}

/// `spec` with the first path's cells added to the origin conductor and the
/// stop set reduced to `target`.
///
/// # Panics
///
/// Panics if `target` is not a conductor of `spec` other than the origin.
#[must_use]
pub fn second_spec(spec: &DbmSpec, first_path: &[u32], target: u32) -> DbmSpec {
    assert!(
        (target as usize) < spec.conductors.len() && target as usize != spec.origin,
        "target must be a conductor other than the origin"
    );
    let mut next = spec.clone();
    next.conductors[spec.origin]
        .cells
        .extend_from_slice(first_path);
    next.stop_on = StopSet::Only(vec![target as usize]);
    next
}

/// One sample: the first-contact outcome and, when the first path landed on
/// exactly one of `T` and `C`, the second growth towards the other.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SampleResult {
    /// The first run's first-contact outcome.
    pub first: Outcome,
    /// The second run, if the first landed on `T` alone or `C` alone:
    /// `(reached the other conductor, steps grown)`.
    pub second: Option<(bool, u32)>,
}

/// Runs sample `sample` of `seed` on `spec` (a [`landing_spec`]): the first
/// growth, then the second.
///
/// # Errors
///
/// A [`dbm::DbmError`] from either run.
pub fn run_sample(
    spec: &DbmSpec,
    options: &DbmOptions,
    seed: u64,
    sample: u32,
) -> Result<SampleResult, dbm::DbmError> {
    let first = dbm::run_with(spec, options, seed, sample)?;
    let outcome = first_contact(&first);
    let target = match outcome {
        Outcome::Third => COUNTER,
        Outcome::Counter => THIRD,
        Outcome::Both | Outcome::Neither => {
            return Ok(SampleResult {
                first: outcome,
                second: None,
            })
        }
    };
    let next = second_spec(spec, &first.grown, target);
    let second = dbm::run_with(&next, options, derived_seed(seed), sample)?;
    let reached =
        second.stop == StopReason::Contact && second.contacts.iter().any(|c| c.conductor == target);
    Ok(SampleResult {
        first: outcome,
        second: Some((reached, second.steps)),
    })
}

/// The second-growth statistics for one first-contact outcome.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Second {
    /// Samples whose first path landed on this conductor alone.
    pub first_runs: u64,
    /// Of those, the second growth reached the other conductor.
    pub reached: Proportion,
    /// Steps of the second growth: mean and standard error over the samples
    /// that reached (`None` below two).
    pub steps_reached: Option<(f64, f64)>,
}

/// The reduced ensemble of one geometry.
#[derive(Debug, Clone, PartialEq)]
pub struct SecondPathResult {
    /// The geometry.
    pub geometry: LandingGeometry,
    /// `E_c / E_0`, or `None` for no threshold.
    pub threshold_ratio: Option<f64>,
    /// Samples.
    pub runs: u64,
    /// First path landed on `T` alone.
    pub first_third: Proportion,
    /// First path landed on `C` alone.
    pub first_counter: Proportion,
    /// First contact with both in one step.
    pub first_both: Proportion,
    /// No first contact.
    pub first_neither: Proportion,
    /// After a first landing on `T`: the second growth towards `C`.
    pub after_third: Second,
    /// After a first landing on `C`: the second growth towards `T`.
    pub after_counter: Second,
}

/// Why [`run_second_path`] failed.
#[derive(Debug, Clone, PartialEq)]
pub enum SecondPathError {
    /// The geometry is invalid.
    Landing(LandingError),
    /// A run failed.
    Stats(StatsError),
}

impl std::fmt::Display for SecondPathError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Landing(e) => e.fmt(f),
            Self::Stats(e) => write!(f, "second-path ensemble failed: {e:?}"),
        }
    }
}

impl std::error::Error for SecondPathError {}

impl From<LandingError> for SecondPathError {
    fn from(e: LandingError) -> Self {
        Self::Landing(e)
    }
}

fn second_stats(samples: &[SampleResult], first: Outcome) -> Second {
    let rows: Vec<(bool, u32)> = samples
        .iter()
        .filter(|s| s.first == first)
        .filter_map(|s| s.second)
        .collect();
    let steps: Vec<f64> = rows
        .iter()
        .filter(|r| r.0)
        .map(|r| f64::from(r.1))
        .collect();
    Second {
        first_runs: rows.len() as u64,
        reached: Proportion {
            successes: steps.len() as u64,
            trials: rows.len() as u64,
        },
        steps_reached: (steps.len() >= 2).then(|| mean_and_standard_error(&steps)),
    }
}

/// The threshold field (V/m) for `ratio = E_c / E_0` (module documentation,
/// "The stopping rule").
#[must_use]
pub fn threshold_field(g: &LandingGeometry, ratio: f64) -> f64 {
    let rows = (g.ny - 1 - g.origin_y) as f64;
    ratio * (g.v_origin - g.v_counter).abs() / (rows * crate::dbm_landing::CELL_EDGE)
}

/// Runs samples `0 .. runs` of `seed` on `g`: a first growth and, after a
/// single-conductor landing, a second. `threshold_ratio` is `E_c / E_0`
/// ([`threshold_field`]), or `None` for no threshold.
///
/// # Errors
///
/// A [`SecondPathError`] for an invalid geometry or a failed run.
pub fn run_second_path(
    g: &LandingGeometry,
    threshold_ratio: Option<f64>,
    seed: u64,
    runs: u64,
) -> Result<SecondPathResult, SecondPathError> {
    let mut spec = landing_spec(g)?;
    spec.threshold = threshold_ratio
        .map(|r| Parameter::new(threshold_field(g, r), unit::FIELD, Source::Assumed, None));
    let options = DbmOptions::default();
    let results = run_samples(0, runs, |s| (s, run_sample(&spec, &options, seed, s)))
        .map_err(|e| SecondPathError::Stats(e.into()))?;
    let samples: Vec<SampleResult> = results
        .into_iter()
        .map(|(sample, r)| {
            r.map_err(|error| SecondPathError::Stats(StatsError::Run { sample, error }))
        })
        .collect::<Result<_, _>>()?;
    let count = |o: Outcome| Proportion {
        successes: samples.iter().filter(|s| s.first == o).count() as u64,
        trials: runs,
    };
    Ok(SecondPathResult {
        geometry: *g,
        threshold_ratio,
        runs,
        first_third: count(Outcome::Third),
        first_counter: count(Outcome::Counter),
        first_both: count(Outcome::Both),
        first_neither: count(Outcome::Neither),
        after_third: second_stats(&samples, Outcome::Third),
        after_counter: second_stats(&samples, Outcome::Counter),
    })
}

/// A labelled point of the report's sweep: the geometry and `E_c / E_0`.
pub type Point = (String, LandingGeometry, Option<f64>);

/// The points of the report: the base geometry without a threshold and with
/// `E_c / E_0` = 1, 2, 3, a nearer and a farther third conductor, a second
/// growth exponent, and the mirrored geometry.
#[must_use]
pub fn sweep() -> Vec<Point> {
    let b = base_geometry();
    let mut points = vec![("base, eta = 1, no threshold".to_string(), b, None)];
    for ratio in [1.0, 2.0, 3.0] {
        points.push((format!("base, eta = 1, E_c/E_0 = {ratio}"), b, Some(ratio)));
    }
    let near = LandingGeometry { dx: 4, dy: 1, ..b };
    let far = LandingGeometry { dx: 12, ..b };
    for ratio in [2.0, 3.0] {
        points.push((
            format!("near, eta = 1, E_c/E_0 = {ratio}"),
            near,
            Some(ratio),
        ));
        points.push((format!("far, eta = 1, E_c/E_0 = {ratio}"), far, Some(ratio)));
    }
    points.push((
        "base, eta = 2, E_c/E_0 = 2".to_string(),
        LandingGeometry { eta: 2.0, ..b },
        Some(2.0),
    ));
    points.push((
        "mirrored, eta = 1, E_c/E_0 = 1".to_string(),
        mirrored_geometry(1.0),
        Some(1.0),
    ));
    points
}

/// Runs per point of the report.
pub const REPORT_RUNS: u64 = 200;

/// The blocks of `docs/reports/m7-landing-percolation-second-path.md` that
/// this module generates.
pub const REPORT_BLOCKS: [&str; 1] = ["second_path"];

/// The Markdown body of report block `name`: seed `368_400 + i` for point
/// `i`, [`REPORT_RUNS`] runs per point. `None` for an unknown name.
///
/// # Errors
///
/// As [`run_second_path`].
pub fn report_block(name: &str) -> Result<Option<String>, SecondPathError> {
    if name != "second_path" {
        return Ok(None);
    }
    let rows: Vec<(String, SecondPathResult)> = sweep()
        .into_iter()
        .enumerate()
        .map(|(i, (label, g, ratio))| {
            Ok((
                label,
                run_second_path(&g, ratio, 368_400 + i as u64, REPORT_RUNS)?,
            ))
        })
        .collect::<Result<_, SecondPathError>>()?;
    Ok(Some(render(&rows)))
}

fn wilson(p: Proportion) -> String {
    match (p.estimate(), p.wilson(Z_95)) {
        (Some(e), Some(i)) => format!("{e:.3} [{:.3}, {:.3}]", i.lower, i.upper),
        _ => "n/a".to_string(),
    }
}

fn steps(s: &Second) -> String {
    s.steps_reached
        .map_or("n/a".to_string(), |(m, se)| format!("{m:.1} ± {se:.1}"))
}

/// The Markdown table of the second-growth statistics beside the
/// first-contact probabilities of the same ensemble.
#[must_use]
pub fn render(rows: &[(String, SecondPathResult)]) -> String {
    let mut s = String::from(
        "| point | runs | first: `P(third only)` | first: `P(counter only)` | after third: runs | after third: `P(second reaches C)` | after third: steps | after counter: runs | after counter: `P(second reaches T)` | after counter: steps |\n\
         |---|---|---|---|---|---|---|---|---|---|\n",
    );
    for (label, r) in rows {
        writeln!(
            s,
            "| {label} | {} | {} | {} | {} | {} | {} | {} | {} | {} |",
            r.runs,
            wilson(r.first_third),
            wilson(r.first_counter),
            r.after_third.first_runs,
            wilson(r.after_third.reached),
            steps(&r.after_third),
            r.after_counter.first_runs,
            wilson(r.after_counter.reached),
            steps(&r.after_counter),
        )
        .unwrap();
    }
    s
}

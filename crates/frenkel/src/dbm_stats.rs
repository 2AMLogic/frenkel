//! Monte Carlo statistics over many DBM growth runs (M7; issue #64).
//!
//! [`crate::dbm::run`] grows one breakdown path. This module runs many of
//! them and reduces the records to the quantities M7's done-when asks for:
//! the probability of each contact outcome with its statistical error, and
//! the fractal dimension of the grown cluster.
//!
//! # Ensembles and determinism
//!
//! [`run_ensemble`] runs samples `first .. first + count` of one seed through
//! [`crate::rng::run_samples`], the per-sample driver every frenkel Monte
//! Carlo uses (`docs/design/m7-growth.md`, section 3). A run is a pure
//! function of `(seed, sample, spec)`, and `run_samples` returns the records
//! in sample order, so the record vector is bit-identical on any thread
//! count. Every reduction below walks that vector sequentially in sample
//! order (never in thread-arrival order), so its floating-point results are
//! bit-identical too. No new random stream, tally or determinism machinery is
//! added here (`CLAUDE.md`, "a block is designed once").
//!
//! # Contact probability and its interval
//!
//! The outcome of a run is the set of conductors its path touched
//! ([`crate::dbm::DbmRecord::contacts`]). Over `n` runs an outcome seen `k`
//! times has probability estimate `k / n`, reported with a Wilson score
//! interval ([`Proportion::wilson`]).
//!
//! **Wilson interval** **\[textbook\]**. With `p_hat = k / n` and the normal
//! quantile `z`, the interval is the set of `p` for which the score test
//! does not reject, `|p_hat - p| <= z sqrt(p (1 - p) / n)`. Squaring gives a
//! quadratic in `p` whose roots are
//!
//! `p = (p_hat + z^2 / (2n) +- z sqrt(p_hat (1 - p_hat) / n + z^2 / (4 n^2))) / (1 + z^2 / n)`.
//!
//! Both roots lie in `[0, 1]` for any `k` (at `k = 0` the lower root is
//! exactly 0 in exact arithmetic, at `k = n` the upper root is exactly 1), so
//! the interval never leaves the unit interval, unlike the Wald interval
//! `p_hat +- z sqrt(p_hat (1 - p_hat) / n)`, which collapses to a point at
//! `k = 0` and `k = n`. The form is E. B. Wilson, "Probable inference, the
//! law of succession, and statistical inference", J. Am. Stat. Assoc. 22,
//! 209 (1927), doi:10.1080/01621459.1927.10502953, **\[unchecked\]** as a
//! citation: the interval is re-derived above, not taken from the paper.
//!
//! **Half-width and run count.** The Wilson half-width is
//! `z sqrt(n p_hat (1 - p_hat) + z^2 / 4) / (n + z^2)`. It is largest at
//! `p_hat = 1/2`, where it is `(z / 2) / sqrt(n + z^2)`, so a requested
//! half-width `w` is met for every outcome once `n >= z^2 / (4 w^2) - z^2`
//! ([`runs_for_half_width`]). A run count that cannot meet a requested
//! half-width is reported by [`Proportion::precision`], with the half-width
//! actually achieved; it is never silently accepted.
//!
//! # Fractal dimension: radius of gyration
//!
//! For a cluster of `N` cells (the origin conductor's cells plus the first
//! `N - N_0` grown cells) the radius of gyration is
//! `R_g(N)^2 = (1/N) sum_i |r_i - r_cm|^2` over the cell centres, in units of
//! the cell edge. A fractal of dimension `D` has `N ~ R_g^D`, so
//! `ln R_g = nu ln N + c` with `nu = 1 / D` (**\[textbook\]**: the
//! mass-radius relation that defines a mass fractal dimension). A DBM run
//! adds one cell per step, so a single run gives `R_g(N)` for every `N` it
//! reaches.
//!
//! The estimator ([`gyration_dimension`]):
//!
//! 1. For each run, `R_g(N)` at the log-spaced masses of a
//!    [`GyrationWindow`] `[N_min, N_max]`. The sums are kept in exact
//!    integer arithmetic (cell coordinates relative to the first origin
//!    cell), so `R_g` is the correctly rounded square root of an exactly
//!    computed ratio.
//! 2. `nu_s` of run `s` is the ordinary least-squares slope of `ln R_g` on
//!    `ln N` over the window. `ln N` is the regressor because `N` is exact;
//!    regressing `ln N` on the noisy `ln R_g` instead would attenuate the
//!    slope (regression dilution, **\[textbook\]**).
//! 3. Over `n` runs, `nu_bar` is the mean of the `nu_s` and its standard
//!    error is `s_nu / sqrt(n)`, with `s_nu` the sample standard deviation:
//!    the uncertainty comes from the spread across seeds, not from the
//!    regression error of one run (the runs are independent; the masses of
//!    one run are not).
//! 4. `D = 1 / nu_bar`, with standard error `SE_D = SE_nu / nu_bar^2` (first
//!    order propagation, **\[textbook\]**).
//!
//! Rejected: box counting. It adds a box-size window on top of the mass
//! window, and at the cluster sizes a test can afford (hundreds to a few
//! thousand cells) the box sizes span about one decade, so the fit has few
//! points and its value depends on how the boxes are aligned with the
//! cluster. The radius of gyration uses every cell of the cluster at every
//! mass and needs no alignment choice.
//!
//! # Finite-size extrapolation (issue #188)
//!
//! A finite cluster has an effective dimension that drifts with its mass.
//! For 2-D off-lattice DLA, R. C. Ball, N. E. Bowler, L. M. Sander and
//! E. Somfai, "Off-lattice noise reduction and the ultimate scaling of
//! diffusion-limited aggregation in two dimensions", Phys. Rev. E 66,
//! 026109 (2002), doi:10.1103/PhysRevE.66.026109, arXiv:cond-mat/0108252v2,
//! **\[read\]** (arXiv full text), fit every characteristic length with
//! `R(N) = R_hat N^(1/D) (1 + R_tilde N^-nu)` and a single correction
//! exponent `nu = 0.33 +- 0.06` (their Eq. (6), Fig. 3 and Table II). The
//! local dimension `d ln N / d ln R` of that form is
//! `D (1 + R_tilde N^-nu) / (1 + (1 - nu D) R_tilde N^-nu)`, which to first
//! order in the correction is `D + a N^-nu` with `a = nu D^2 R_tilde`
//! (**\[textbook\]**, a derivative of the form above).
//!
//! [`local_dimensions`] measures `D_k` on a ladder of mass sub-windows (the
//! estimator above, window by window) and [`LocalDimensions::extrapolate`]
//! fits `D_k = D_inf + a N_k^-x` by ordinary least squares, with `N_k` the
//! geometric mean of window `k`'s ends. `x` is either fixed (at the
//! published 0.33) or chosen from a grid by least squares. Standard errors
//! are delete-one jackknife over runs (**\[textbook\]**: the variance
//! estimate `(n - 1)/n sum_i (theta_(i) - theta_bar)^2` over the `n`
//! estimates `theta_(i)` that leave run `i` out). The jackknife carries
//! the correlation between overlapping windows and, for a free `x`, the
//! variance of choosing it. Every sum walks runs and windows in order, so
//! the fit is bit-identical on any thread count.
//!
//! # Matched comparison (issue #188)
//!
//! [`rms_gyration_dimension`] takes the ensemble average of the squared
//! radius before the root, about the seed or about the centre of mass. With
//! the seed it is the `R_gyr` of Ball et al. (2002) (Table II: "gyration
//! radius `R_gyr = sqrt((1/N) sum_N' <r^2>_N')`", `r` measured from the
//! seed). Their fitted coefficients then predict what off-lattice DLA gives
//! for the same estimator and the same masses
//! (`crate::dbm_validation::dla_effective_dimension`).
//!
//! # Lattice anisotropy (issue #188)
//!
//! [`fourfold_harmonic`] measures the 4-fold angular harmonic
//! `<cos 4 theta>` of the grown cells about the seed, run by run. An
//! isotropic set gives 0. Growth that favours the lattice axes gives a
//! positive value, and growth that favours the diagonals gives a negative
//! one. `cos 4 theta` is formed from exact integers
//! ([`cos_4theta`]), not from a trigonometric function.

use std::collections::BTreeMap;
use std::fmt;

use crate::dbm::{self, DbmError, DbmOptions, DbmRecord, DbmSpec};
use crate::rng::{self, TooManySamples};

mod dimension;

pub use dimension::{
    cos_4theta, fourfold_harmonic, gyration_dimension, largest_extent, local_dimensions,
    rms_gyration_dimension, CorrectionExponent, DimensionEstimate, FourfoldHarmonic,
    GyrationCentre, GyrationWindow, LocalDimensions, RmsDimension, SizeExtrapolation,
};

/// The 0.975 quantile of the standard normal distribution, the `z` of a
/// two-sided 95 % interval, to double precision (**\[textbook\]**; the
/// inverse of the standard normal distribution function at 0.975,
/// 1.959963984540054...).
pub const Z_95: f64 = 1.959_963_984_540_054;

/// Why an ensemble or a reduction failed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum StatsError {
    /// The sample indices of the ensemble go past `u32::MAX`.
    TooManySamples(TooManySamples),
    /// A run failed; the lowest failing sample index is reported.
    Run {
        /// The sample index.
        sample: u32,
        /// The error of that run.
        error: DbmError,
    },
    /// A reduction was asked of no runs, or of too few: the dimension
    /// estimate needs at least two for a spread.
    TooFewRuns {
        /// Runs given.
        runs: usize,
        /// Runs needed.
        needed: usize,
    },
    /// A gyration window is not `2 <= n_min < n_max` with at least two
    /// distinct masses.
    InvalidWindow,
    /// The origin conductor has more cells than `n_min`, so the window
    /// starts before the first grown cell.
    WindowBelowOrigin {
        /// Cells of the origin conductor.
        origin_cells: usize,
        /// The window's smallest mass.
        n_min: u32,
    },
    /// A run grew fewer cells than the window's largest mass needs.
    RunTooShort {
        /// Index of the run in the record slice.
        run: usize,
        /// Length of the run's `grown` list: the cells it actually grew,
        /// the quantity checked against `needed` (not `DbmRecord::steps`).
        grown: usize,
        /// Cells the window needs.
        needed: u32,
    },
    /// A requested half-width is not in `(0, 1/2]`, or `z` is not positive
    /// and finite.
    InvalidPrecision,
}

impl fmt::Display for StatsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TooManySamples(e) => write!(f, "{e}"),
            Self::Run { sample, error } => write!(f, "sample {sample}: {error}"),
            Self::TooFewRuns { runs, needed } => {
                write!(f, "{runs} runs given, at least {needed} needed")
            }
            Self::InvalidWindow => {
                f.write_str("gyration window must have 2 <= n_min < n_max and two masses")
            }
            Self::WindowBelowOrigin {
                origin_cells,
                n_min,
            } => write!(
                f,
                "window starts at mass {n_min}, below the {origin_cells} origin cells"
            ),
            Self::RunTooShort { run, grown, needed } => {
                write!(f, "run {run} grew {grown} cells, the window needs {needed}")
            }
            Self::InvalidPrecision => {
                f.write_str("half-width must be in (0, 1/2] and z positive and finite")
            }
        }
    }
}

impl std::error::Error for StatsError {}

impl From<TooManySamples> for StatsError {
    fn from(e: TooManySamples) -> Self {
        Self::TooManySamples(e)
    }
}

/// Runs samples `first .. first + count` of `seed` in parallel and returns
/// their records in sample order.
///
/// Bit-identical on any thread count (module documentation). The growth
/// seed must not be shared with another consumer of the same
/// `(seed, sample)`, such as defect generation ([`dbm::run`]).
///
/// # Errors
///
/// [`StatsError::TooManySamples`] if a sample index would pass `u32::MAX`,
/// and [`StatsError::Run`] for the lowest-indexed sample whose run fails.
pub fn run_ensemble(
    spec: &DbmSpec,
    seed: u64,
    first: u32,
    count: u64,
) -> Result<Vec<DbmRecord>, StatsError> {
    run_ensemble_with(spec, &DbmOptions::default(), seed, first, count)
}

/// As [`run_ensemble`], with the slice-2 `options` (channel, budgets and
/// permittivity) of [`dbm::run_with`]. With the default options it is
/// [`run_ensemble`], bit for bit.
///
/// # Errors
///
/// As [`run_ensemble`].
pub fn run_ensemble_with(
    spec: &DbmSpec,
    options: &DbmOptions,
    seed: u64,
    first: u32,
    count: u64,
) -> Result<Vec<DbmRecord>, StatsError> {
    let results = rng::run_samples(first, count, |s| (s, dbm::run_with(spec, options, seed, s)))?;
    results
        .into_iter()
        .map(|(sample, r)| r.map_err(|error| StatsError::Run { sample, error }))
        .collect()
}

/// A count of successes in independent trials.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Proportion {
    /// Trials with the outcome.
    pub successes: u64,
    /// All trials.
    pub trials: u64,
}

/// A two-sided interval `[lower, upper]` for a probability.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Interval {
    /// Lower bound, in `[0, 1]`.
    pub lower: f64,
    /// Upper bound, in `[0, 1]`.
    pub upper: f64,
}

impl Interval {
    /// `(upper - lower) / 2`.
    #[must_use]
    pub fn half_width(&self) -> f64 {
        0.5 * (self.upper - self.lower)
    }
}

/// Whether a run count met a requested interval half-width.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PrecisionReport {
    /// The half-width asked for.
    pub requested: f64,
    /// The Wilson half-width achieved at the observed proportion.
    pub achieved: f64,
    /// `achieved <= requested`.
    pub met: bool,
    /// Runs that meet `requested` at every proportion
    /// ([`runs_for_half_width`]).
    pub runs_needed: u64,
}

impl Proportion {
    /// The estimate `successes / trials`, or `None` with no trials.
    #[must_use]
    pub fn estimate(&self) -> Option<f64> {
        (self.trials > 0).then(|| self.successes as f64 / self.trials as f64)
    }

    /// The Wilson score interval at normal quantile `z` (module
    /// documentation), clamped to `[0, 1]` against rounding, with the exact
    /// endpoint 0 at `k = 0` and 1 at `k = n`. `None` with no trials.
    #[must_use]
    pub fn wilson(&self, z: f64) -> Option<Interval> {
        let p = self.estimate()?;
        let n = self.trials as f64;
        let z2 = z * z;
        let denom = 1.0 + z2 / n;
        let centre = (p + z2 / (2.0 * n)) / denom;
        let half = z * (p * (1.0 - p) / n + z2 / (4.0 * n * n)).sqrt() / denom;
        // The exact endpoints at k = 0 and k = n (module documentation),
        // which rounding would otherwise miss by an ulp.
        let lower = if self.successes == 0 {
            0.0
        } else {
            (centre - half).max(0.0)
        };
        let upper = if self.successes == self.trials {
            1.0
        } else {
            (centre + half).min(1.0)
        };
        Some(Interval { lower, upper })
    }

    /// The estimate and its Wilson interval at [`Z_95`] as report text,
    /// `"{estimate}{separator}[{lower}, {upper}]"` with `precision` decimals;
    /// `None` with no trials, so a caller picks its own zero-trial policy.
    #[must_use]
    pub fn wilson_cell(&self, precision: usize, separator: &str) -> Option<String> {
        let estimate = self.estimate()?;
        let i = self.wilson(Z_95)?;
        Some(format!(
            "{estimate:.precision$}{separator}[{:.precision$}, {:.precision$}]",
            i.lower, i.upper
        ))
    }

    /// Compares the Wilson half-width at `z` with `requested`.
    ///
    /// # Errors
    ///
    /// [`StatsError::TooFewRuns`] with no trials, and
    /// [`StatsError::InvalidPrecision`] for a half-width outside `(0, 1/2]`
    /// or a `z` that is not positive and finite.
    pub fn precision(&self, requested: f64, z: f64) -> Result<PrecisionReport, StatsError> {
        let runs_needed = runs_for_half_width(requested, z)?;
        let interval = self
            .wilson(z)
            .ok_or(StatsError::TooFewRuns { runs: 0, needed: 1 })?;
        let achieved = interval.half_width();
        Ok(PrecisionReport {
            requested,
            achieved,
            met: achieved <= requested,
            runs_needed,
        })
    }
}

/// The run count `n` at which the Wilson half-width at `z` is at most
/// `half_width` for every observed proportion: the smallest `n >= 1` with
/// `(z / 2) / sqrt(n + z^2) <= half_width` (module documentation).
///
/// # Errors
///
/// [`StatsError::InvalidPrecision`] for a half-width outside `(0, 1/2]` or a
/// `z` that is not positive and finite.
pub fn runs_for_half_width(half_width: f64, z: f64) -> Result<u64, StatsError> {
    if !(half_width > 0.0 && half_width <= 0.5 && z.is_finite() && z > 0.0) {
        return Err(StatsError::InvalidPrecision);
    }
    let worst = |n: u64| 0.5 * z / (n as f64 + z * z).sqrt();
    // The closed form, then a check against rounding at the boundary.
    let estimate = (z * z / (4.0 * half_width * half_width) - z * z)
        .ceil()
        .max(1.0);
    let mut n = estimate as u64;
    while n > 1 && worst(n - 1) <= half_width {
        n -= 1;
    }
    while worst(n) > half_width {
        n += 1;
    }
    Ok(n)
}

/// The probability of one contact outcome.
#[derive(Debug, Clone, PartialEq)]
pub struct OutcomeProbability {
    /// The conductors touched, ascending; empty for a run that touched none.
    pub conductors: Vec<u32>,
    /// Runs with exactly this outcome, of all runs.
    pub proportion: Proportion,
    /// Its Wilson interval at [`Z_95`].
    pub interval: Interval,
}

/// The distribution of contact outcomes over an ensemble.
#[derive(Debug, Clone, PartialEq)]
pub struct ContactStatistics {
    /// Runs reduced.
    pub runs: u64,
    /// Every outcome seen, ordered by its conductor list.
    pub outcomes: Vec<OutcomeProbability>,
}

impl ContactStatistics {
    /// The outcome with exactly `conductors` touched (ascending), or a zero
    /// count if it was never seen.
    #[must_use]
    pub fn outcome(&self, conductors: &[u32]) -> Proportion {
        self.outcomes
            .iter()
            .find(|o| o.conductors == conductors)
            .map_or(
                Proportion {
                    successes: 0,
                    trials: self.runs,
                },
                |o| o.proportion,
            )
    }
}

/// The conductors a run touched, ascending.
fn touched_set(record: &DbmRecord) -> Vec<u32> {
    let mut set: Vec<u32> = record.contacts.iter().map(|c| c.conductor).collect();
    set.sort_unstable();
    set.dedup();
    set
}

/// Reduces `records` to the probability of each contact outcome, in record
/// order, with 95 % Wilson intervals.
///
/// # Errors
///
/// [`StatsError::TooFewRuns`] for an empty slice.
pub fn contact_statistics(records: &[DbmRecord]) -> Result<ContactStatistics, StatsError> {
    if records.is_empty() {
        return Err(StatsError::TooFewRuns { runs: 0, needed: 1 });
    }
    let mut counts: BTreeMap<Vec<u32>, u64> = BTreeMap::new();
    for r in records {
        *counts.entry(touched_set(r)).or_insert(0) += 1;
    }
    let runs = records.len() as u64;
    let outcomes = counts
        .into_iter()
        .map(|(conductors, successes)| {
            let proportion = Proportion {
                successes,
                trials: runs,
            };
            let interval = proportion.wilson(Z_95).expect("runs > 0");
            OutcomeProbability {
                conductors,
                proportion,
                interval,
            }
        })
        .collect();
    Ok(ContactStatistics { runs, outcomes })
}

/// The runs whose path touched `conductor` (alone or with others).
#[must_use]
pub fn touched(records: &[DbmRecord], conductor: u32) -> Proportion {
    let successes = records
        .iter()
        .filter(|r| r.contacts.iter().any(|c| c.conductor == conductor))
        .count() as u64;
    Proportion {
        successes,
        trials: records.len() as u64,
    }
}

/// The verdict of [`monotone_increase`].
#[derive(Debug, Clone, PartialEq)]
pub struct MonotoneCheck {
    /// For each adjacent pair `(i, i + 1)`, `(p_{i+1} - p_i) / SE`, with
    /// `SE` the standard error of the difference; `0` where both
    /// proportions are 0 or both are 1 (no spread, no change).
    pub adjacent_z: Vec<f64>,
    /// `(p_last - p_first) / SE` of the first-to-last change.
    pub overall_z: f64,
    /// No adjacent pair reverses by more than 2 standard errors, and the
    /// first-to-last rise exceeds 3 standard errors.
    pub holds: bool,
}

/// The standard score of `b - a` for two independent proportions, with the
/// unpooled standard error `sqrt(p_a (1 - p_a) / n_a + p_b (1 - p_b) / n_b)`
/// (**\[textbook\]**). Zero when the difference and its error are both zero;
/// infinite (with the sign of the difference) when only the error is.
fn difference_z(a: Proportion, b: Proportion) -> f64 {
    let pa = a.estimate().unwrap_or(0.0);
    let pb = b.estimate().unwrap_or(0.0);
    let var = pa * (1.0 - pa) / a.trials.max(1) as f64 + pb * (1.0 - pb) / b.trials.max(1) as f64;
    let diff = pb - pa;
    if var > 0.0 {
        diff / var.sqrt()
    } else if diff == 0.0 {
        0.0
    } else {
        diff.signum() * f64::INFINITY
    }
}

/// Checks that a sequence of proportions rises monotonically within its
/// statistical error (issue #64): no adjacent pair falls by more than
/// 2 standard errors of their difference, and the last exceeds the first by
/// more than 3 standard errors.
///
/// # Errors
///
/// [`StatsError::TooFewRuns`] for fewer than two points or a point with no
/// trials.
pub fn monotone_increase(points: &[Proportion]) -> Result<MonotoneCheck, StatsError> {
    if points.len() < 2 {
        return Err(StatsError::TooFewRuns {
            runs: points.len(),
            needed: 2,
        });
    }
    if points.iter().any(|p| p.trials == 0) {
        return Err(StatsError::TooFewRuns { runs: 0, needed: 1 });
    }
    let adjacent_z: Vec<f64> = points
        .windows(2)
        .map(|w| difference_z(w[0], w[1]))
        .collect();
    let overall_z = difference_z(points[0], points[points.len() - 1]);
    let holds = adjacent_z.iter().all(|&z| z >= -2.0) && overall_z > 3.0;
    Ok(MonotoneCheck {
        adjacent_z,
        overall_z,
        holds,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn wilson_matches_the_closed_form_and_stays_in_the_unit_interval() {
        // k = 0 and k = n: the interval touches 0 (resp. 1) and has
        // half-width z^2 / (2 (n + z^2)) (module documentation).
        let z = Z_95;
        for n in [1_u64, 10, 400] {
            let zero = Proportion {
                successes: 0,
                trials: n,
            }
            .wilson(z)
            .unwrap();
            let all = Proportion {
                successes: n,
                trials: n,
            }
            .wilson(z)
            .unwrap();
            let width = z * z / (n as f64 + z * z);
            assert_eq!(zero.lower, 0.0);
            assert!((zero.upper - width).abs() < 1e-14);
            assert_eq!(all.upper, 1.0);
            assert!((all.lower - (1.0 - width)).abs() < 1e-14);
        }
        assert!(Proportion {
            successes: 0,
            trials: 0
        }
        .wilson(z)
        .is_none());
    }

    #[test]
    fn worst_case_run_count_is_tight() {
        for w in [0.5, 0.1, 0.05, 0.01, 0.003] {
            let n = runs_for_half_width(w, Z_95).unwrap();
            let worst = |n: u64| 0.5 * Z_95 / (n as f64 + Z_95 * Z_95).sqrt();
            assert!(worst(n) <= w);
            assert!(n == 1 || worst(n - 1) > w, "w = {w}: {n} is not the least");
        }
        // z^2 / (4 w^2) - z^2 at w = 0.05: 384.15 - 3.84 = 380.3.
        assert_eq!(runs_for_half_width(0.05, Z_95).unwrap(), 381);
        assert_eq!(
            runs_for_half_width(0.0, Z_95),
            Err(StatsError::InvalidPrecision)
        );
        assert_eq!(
            runs_for_half_width(0.6, Z_95),
            Err(StatsError::InvalidPrecision)
        );
    }

    #[test]
    fn monotone_check_follows_the_stated_criterion() {
        let p = |k| Proportion {
            successes: k,
            trials: 100,
        };
        let rising = monotone_increase(&[p(10), p(30), p(28), p(60), p(90)]).unwrap();
        assert!(rising.holds, "{rising:?}");
        // 50 -> 30 is a fall of about 2.9 standard errors.
        let reversed = monotone_increase(&[p(10), p(50), p(30), p(60), p(90)]).unwrap();
        assert!(!reversed.holds);
        assert!(reversed.adjacent_z[1] < -2.0);
        // A flat sequence has no overall rise.
        let flat = monotone_increase(&[p(50), p(52), p(49)]).unwrap();
        assert!(!flat.holds);
        // Proportions at 0 and 1 stay defined.
        let ends = monotone_increase(&[p(0), p(0), p(100)]).unwrap();
        assert_eq!(ends.adjacent_z[0], 0.0);
        assert!(ends.overall_z.is_infinite() && ends.holds);
    }
}

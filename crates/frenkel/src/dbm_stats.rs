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

use std::collections::BTreeMap;
use std::fmt;

use crate::dbm::{self, DbmError, DbmRecord, DbmSpec};
use crate::numerics::stencil::Grid;
use crate::rng::{self, TooManySamples};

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
    let results = rng::run_samples(first, count, |s| (s, dbm::run(spec, seed, s)))?;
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

/// The mass window of the gyration fit: `points` masses, log-spaced from
/// `n_min` to `n_max` cells and rounded to integers (repeats dropped).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GyrationWindow {
    /// The smallest mass, in cells (origin cells included).
    pub n_min: u32,
    /// The largest mass, in cells (origin cells included).
    pub n_max: u32,
    /// Masses asked for, before repeats are dropped.
    pub points: u32,
}

impl GyrationWindow {
    /// The masses of the window, ascending and distinct.
    ///
    /// # Errors
    ///
    /// [`StatsError::InvalidWindow`] unless `2 <= n_min < n_max` and at
    /// least two distinct masses result.
    pub fn masses(&self) -> Result<Vec<u32>, StatsError> {
        if self.n_min < 2 || self.n_min >= self.n_max || self.points < 2 {
            return Err(StatsError::InvalidWindow);
        }
        let (lo, hi) = (f64::from(self.n_min), f64::from(self.n_max));
        let last = f64::from(self.points - 1);
        let mut out: Vec<u32> = (0..self.points)
            .map(|i| {
                if i == 0 {
                    self.n_min
                } else if i == self.points - 1 {
                    self.n_max
                } else {
                    // lo (hi / lo)^(i / last), in [lo, hi]; rounding to an
                    // integer absorbs any last-bit difference of `powf`
                    // except at an exact half, which these ratios do not
                    // produce for the windows used here.
                    (lo * (hi / lo).powf(f64::from(i) / last)).round() as u32
                }
            })
            .collect();
        out.dedup();
        if out.len() < 2 {
            return Err(StatsError::InvalidWindow);
        }
        Ok(out)
    }
}

/// The radius of gyration (in cell edges) of the cluster made of
/// `origin_cells` and the first grown cells of `grown`, at each of
/// `masses` (ascending, each at least `origin_cells.len()` and at most
/// `origin_cells.len() + grown.len()`).
///
/// # Panics
///
/// Panics if a mass is out of that range or the masses are not ascending.
#[must_use]
pub fn gyration_radii(
    grid: &Grid,
    origin_cells: &[u32],
    grown: &[u32],
    masses: &[u32],
) -> Vec<f64> {
    let (x0, y0, z0) = grid.coords(origin_cells[0] as usize);
    let rel = |cell: u32| -> [i64; 3] {
        let (x, y, z) = grid.coords(cell as usize);
        [
            x as i64 - x0 as i64,
            y as i64 - y0 as i64,
            z as i64 - z0 as i64,
        ]
    };
    let mut sum = [0_i128; 3];
    let mut sum_sq = 0_i128;
    let mut mass = 0_u64;
    let add = |cell: u32, sum: &mut [i128; 3], sum_sq: &mut i128, mass: &mut u64| {
        let r = rel(cell);
        for d in 0..3 {
            sum[d] += i128::from(r[d]);
            *sum_sq += i128::from(r[d] * r[d]);
        }
        *mass += 1;
    };
    for &c in origin_cells {
        add(c, &mut sum, &mut sum_sq, &mut mass);
    }
    let mut next = 0_usize;
    let mut out = Vec::with_capacity(masses.len());
    for &m in masses {
        let m = u64::from(m);
        assert!(m >= mass, "masses must be ascending and cover the origin");
        while mass < m {
            add(grown[next], &mut sum, &mut sum_sq, &mut mass);
            next += 1;
        }
        // N^2 R_g^2 = N sum |r|^2 - |sum r|^2, exact in integers.
        let n = i128::from(mass);
        let num = n * sum_sq - (sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2]);
        out.push(((num as f64) / ((n * n) as f64)).sqrt());
    }
    out
}

/// The fractal-dimension estimate of [`gyration_dimension`].
#[derive(Debug, Clone, PartialEq)]
pub struct DimensionEstimate {
    /// The masses of the fit.
    pub masses: Vec<u32>,
    /// `nu_s`, the slope of `ln R_g` on `ln N`, per run in record order.
    pub nu_per_run: Vec<f64>,
    /// The mean of `nu_per_run`.
    pub nu: f64,
    /// The standard error of `nu`: sample standard deviation over
    /// `sqrt(runs)`.
    pub nu_standard_error: f64,
    /// `D = 1 / nu`.
    pub dimension: f64,
    /// `SE_D = SE_nu / nu^2`.
    pub dimension_standard_error: f64,
    /// The ensemble mean of `R_g` at each mass, in cell edges.
    pub mean_radius: Vec<f64>,
}

impl DimensionEstimate {
    /// Runs reduced.
    #[must_use]
    pub fn runs(&self) -> usize {
        self.nu_per_run.len()
    }
}

/// The least-squares slope of `y` on `x`, summed in order.
fn ols_slope(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len() as f64;
    let mx = x.iter().sum::<f64>() / n;
    let my = y.iter().sum::<f64>() / n;
    let mut sxy = 0.0;
    let mut sxx = 0.0;
    for (a, b) in x.iter().zip(y) {
        sxy += (a - mx) * (b - my);
        sxx += (a - mx) * (a - mx);
    }
    sxy / sxx
}

/// The radius-of-gyration estimate of the fractal dimension over `records`
/// (module documentation), in record order.
///
/// `origin_cells` are the cells of the origin conductor the runs grew from;
/// they count towards the mass.
///
/// # Errors
///
/// [`StatsError::InvalidWindow`] for a bad window,
/// [`StatsError::WindowBelowOrigin`] if `n_min` is below the origin's cell
/// count, [`StatsError::TooFewRuns`] for fewer than two records, and
/// [`StatsError::RunTooShort`] for a run that did not reach `n_max`.
pub fn gyration_dimension(
    grid: &Grid,
    origin_cells: &[u32],
    records: &[DbmRecord],
    window: GyrationWindow,
) -> Result<DimensionEstimate, StatsError> {
    let masses = window.masses()?;
    let mut origin: Vec<u32> = origin_cells.to_vec();
    origin.sort_unstable();
    origin.dedup();
    if origin.is_empty() || origin.len() > window.n_min as usize {
        return Err(StatsError::WindowBelowOrigin {
            origin_cells: origin.len(),
            n_min: window.n_min,
        });
    }
    if records.len() < 2 {
        return Err(StatsError::TooFewRuns {
            runs: records.len(),
            needed: 2,
        });
    }
    // origin.len() <= n_min <= u32::MAX.
    let needed = window.n_max - origin.len() as u32;
    let ln_n: Vec<f64> = masses.iter().map(|&m| f64::from(m).ln()).collect();
    let mut nu_per_run = Vec::with_capacity(records.len());
    let mut radius_sum = vec![0.0_f64; masses.len()];
    for (run, r) in records.iter().enumerate() {
        if (r.grown.len() as u64) < u64::from(needed) {
            return Err(StatsError::RunTooShort {
                run,
                grown: r.grown.len(),
                needed,
            });
        }
        let radii = gyration_radii(grid, &origin, &r.grown, &masses);
        for (s, rg) in radius_sum.iter_mut().zip(&radii) {
            *s += rg;
        }
        let ln_r: Vec<f64> = radii.iter().map(|rg| rg.ln()).collect();
        nu_per_run.push(ols_slope(&ln_n, &ln_r));
    }
    let n = nu_per_run.len() as f64;
    let nu = nu_per_run.iter().sum::<f64>() / n;
    let var = nu_per_run.iter().map(|v| (v - nu) * (v - nu)).sum::<f64>() / (n - 1.0);
    let nu_standard_error = (var / n).sqrt();
    Ok(DimensionEstimate {
        masses,
        nu_per_run,
        nu,
        nu_standard_error,
        dimension: 1.0 / nu,
        dimension_standard_error: nu_standard_error / (nu * nu),
        mean_radius: radius_sum.iter().map(|s| s / n).collect(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dbm::StopReason;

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
    fn run_too_short_reports_the_grown_length_not_the_step_count() {
        let grid = Grid::new(8, 8, 1, 1.0).unwrap();
        let id = |x, y| grid.index(x, y, 0).unwrap() as u32;
        // `steps` deliberately disagrees with `grown.len()` (2).
        let record = DbmRecord {
            stop: StopReason::StepLimit,
            steps: 99,
            grown: vec![id(1, 0), id(2, 0)],
            chosen_field: vec![1.0, 1.0],
            contacts: Vec::new(),
        };
        let window = GyrationWindow {
            n_min: 2,
            n_max: 10,
            points: 3,
        };
        let err =
            gyration_dimension(&grid, &[id(0, 0)], &[record.clone(), record], window).unwrap_err();
        assert_eq!(
            err,
            StatsError::RunTooShort {
                run: 0,
                grown: 2,
                needed: 9
            }
        );
    }

    #[test]
    fn gyration_radius_of_a_square_and_a_line() {
        let grid = Grid::new(8, 8, 1, 1.0).unwrap();
        let id = |x, y| grid.index(x, y, 0).unwrap() as u32;
        // A 2 x 2 square: every centre is sqrt(2) / 2 from the middle.
        let r = gyration_radii(&grid, &[id(3, 3)], &[id(4, 3), id(3, 4), id(4, 4)], &[4]);
        assert!((r[0] - 0.5_f64.sqrt()).abs() < 1e-15);
        // A line of L cells: R_g^2 = (L^2 - 1) / 12.
        let line: Vec<u32> = (1..8).map(|x| id(x, 0)).collect();
        let r = gyration_radii(&grid, &[id(0, 0)], &line, &[2, 5, 8]);
        for (rg, l) in r.iter().zip([2.0_f64, 5.0, 8.0]) {
            assert!((rg - ((l * l - 1.0) / 12.0).sqrt()).abs() < 1e-15);
        }
    }

    #[test]
    fn window_masses_are_log_spaced_and_distinct() {
        let w = GyrationWindow {
            n_min: 10,
            n_max: 1000,
            points: 3,
        };
        assert_eq!(w.masses().unwrap(), [10, 100, 1000]);
        let dense = GyrationWindow {
            n_min: 2,
            n_max: 4,
            points: 10,
        };
        assert_eq!(dense.masses().unwrap(), [2, 3, 4]);
        for bad in [(1, 10, 4), (10, 10, 4), (10, 20, 1)] {
            let w = GyrationWindow {
                n_min: bad.0,
                n_max: bad.1,
                points: bad.2,
            };
            assert_eq!(w.masses(), Err(StatsError::InvalidWindow));
        }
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

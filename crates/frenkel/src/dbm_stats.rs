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

/// The dimensions of one ensemble on a ladder of mass sub-windows, the input
/// of the finite-size extrapolation ([`LocalDimensions::extrapolate`]).
///
/// Window `k` gives the per-run slopes `nu_s` of [`gyration_dimension`] over
/// that window alone; its local dimension is `D_k = 1 / mean_s(nu_s)` and its
/// mass is the geometric mean `sqrt(n_min n_max)` of the window's ends.
#[derive(Debug, Clone, PartialEq)]
pub struct LocalDimensions {
    /// The sub-windows, in the order given.
    pub windows: Vec<GyrationWindow>,
    /// `sqrt(n_min n_max)` of each window, in cells.
    pub mass: Vec<f64>,
    /// `nu_s` per run (outer, record order) and window (inner).
    pub nu_per_run: Vec<Vec<f64>>,
}

/// The exponent `x` of the correction `a N^-x` in
/// [`LocalDimensions::extrapolate`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CorrectionExponent {
    /// `x` held at this value.
    Fixed(f64),
    /// `x` chosen by least squares from `points` equally spaced values in
    /// `[lo, hi]` (both ends included); the first minimum in ascending `x`
    /// wins, so the choice is deterministic.
    Free {
        /// Smallest `x` tried.
        lo: f64,
        /// Largest `x` tried.
        hi: f64,
        /// Values tried, at least 2.
        points: u32,
    },
}

/// The fit `D(N) = D_inf + a N^-x` of [`LocalDimensions::extrapolate`], with
/// delete-one jackknife standard errors over runs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SizeExtrapolation {
    /// The exponent `x` used (fixed, or the least-squares choice).
    pub exponent: f64,
    /// Jackknife standard error of `x`; `None` for a fixed exponent.
    pub exponent_standard_error: Option<f64>,
    /// For a free exponent, whether the choice sits at an end of its range
    /// (the fit does not determine `x` inside the range).
    pub exponent_at_bound: bool,
    /// `D_inf`, the dimension extrapolated to `N -> infinity`.
    pub dimension: f64,
    /// Jackknife standard error of `D_inf`.
    pub dimension_standard_error: f64,
    /// The amplitude `a`.
    pub amplitude: f64,
    /// Jackknife standard error of `a`.
    pub amplitude_standard_error: f64,
}

/// One fit of `D_k = D_inf + a N_k^-x` at a fixed `x`: `(D_inf, a, rss)`.
fn fit_at(mass: &[f64], dims: &[f64], x: f64) -> (f64, f64, f64) {
    let u: Vec<f64> = mass.iter().map(|m| m.powf(-x)).collect();
    let a = ols_slope(&u, dims);
    let n = u.len() as f64;
    let d_inf = dims.iter().sum::<f64>() / n - a * u.iter().sum::<f64>() / n;
    let rss = u
        .iter()
        .zip(dims)
        .map(|(ui, d)| {
            let r = d - d_inf - a * ui;
            r * r
        })
        .sum();
    (d_inf, a, rss)
}

impl LocalDimensions {
    /// Runs reduced.
    #[must_use]
    pub fn runs(&self) -> usize {
        self.nu_per_run.len()
    }

    /// The local dimensions `D_k` over every run except `skip`, summed in
    /// record order.
    fn dimensions_without(&self, skip: Option<usize>) -> Vec<f64> {
        (0..self.windows.len())
            .map(|k| {
                let mut sum = 0.0;
                let mut count = 0.0;
                for (s, row) in self.nu_per_run.iter().enumerate() {
                    if Some(s) != skip {
                        sum += row[k];
                        count += 1.0;
                    }
                }
                count / sum
            })
            .collect()
    }

    /// `D_k` of each window and its standard error `s_nu / (sqrt(n) nu^2)`,
    /// as in [`gyration_dimension`].
    #[must_use]
    pub fn dimensions(&self) -> Vec<(f64, f64)> {
        let n = self.runs() as f64;
        (0..self.windows.len())
            .map(|k| {
                let nu = self.nu_per_run.iter().map(|r| r[k]).sum::<f64>() / n;
                let var = self
                    .nu_per_run
                    .iter()
                    .map(|r| (r[k] - nu) * (r[k] - nu))
                    .sum::<f64>()
                    / (n - 1.0);
                (1.0 / nu, (var / n).sqrt() / (nu * nu))
            })
            .collect()
    }

    /// `(x, D_inf, a)` of the fit over every run except `skip`.
    fn fit_without(&self, skip: Option<usize>, exponent: CorrectionExponent) -> (f64, f64, f64) {
        let dims = self.dimensions_without(skip);
        match exponent {
            CorrectionExponent::Fixed(x) => {
                let (d, a, _) = fit_at(&self.mass, &dims, x);
                (x, d, a)
            }
            CorrectionExponent::Free { lo, hi, points } => {
                let last = f64::from(points - 1);
                let mut best = (f64::INFINITY, lo, 0.0, 0.0);
                for i in 0..points {
                    let x = lo + (hi - lo) * f64::from(i) / last;
                    let (d, a, rss) = fit_at(&self.mass, &dims, x);
                    if rss < best.0 {
                        best = (rss, x, d, a);
                    }
                }
                (best.1, best.2, best.3)
            }
        }
    }

    /// Fits `D_k = D_inf + a N_k^-x` by ordinary least squares over the
    /// windows (unweighted), at a fixed or a least-squares `x` (module
    /// documentation, "Finite-size extrapolation"). Standard errors are
    /// delete-one jackknife over runs, which carries the correlation
    /// between overlapping windows and the choice of `x`.
    ///
    /// # Errors
    ///
    /// [`StatsError::TooFewRuns`] for fewer than 3 runs, and
    /// [`StatsError::InvalidWindow`] for fewer than 3 windows, a mass that
    /// is not above 1, a fixed `x` that is not positive and finite, or a
    /// free range that is not `0 < lo < hi` with at least 2 points.
    pub fn extrapolate(
        &self,
        exponent: CorrectionExponent,
    ) -> Result<SizeExtrapolation, StatsError> {
        let n = self.runs();
        if n < 3 {
            return Err(StatsError::TooFewRuns { runs: n, needed: 3 });
        }
        let valid = match exponent {
            CorrectionExponent::Fixed(x) => x.is_finite() && x > 0.0,
            CorrectionExponent::Free { lo, hi, points } => {
                lo.is_finite() && hi.is_finite() && lo > 0.0 && lo < hi && points >= 2
            }
        };
        if !valid
            || self.windows.len() < 3
            || self.mass.len() != self.windows.len()
            || self.mass.iter().any(|&m| m.is_nan() || m <= 1.0)
        {
            return Err(StatsError::InvalidWindow);
        }
        let (x, d, a) = self.fit_without(None, exponent);
        let reps: Vec<(f64, f64, f64)> = (0..n)
            .map(|s| self.fit_without(Some(s), exponent))
            .collect();
        let jack = |f: fn(&(f64, f64, f64)) -> f64| {
            let nf = n as f64;
            let mean = reps.iter().map(f).sum::<f64>() / nf;
            let ss = reps
                .iter()
                .map(|r| (f(r) - mean) * (f(r) - mean))
                .sum::<f64>();
            ((nf - 1.0) / nf * ss).sqrt()
        };
        let (exponent_standard_error, exponent_at_bound) = match exponent {
            CorrectionExponent::Fixed(_) => (None, false),
            CorrectionExponent::Free { lo, hi, .. } => (Some(jack(|r| r.0)), x == lo || x == hi),
        };
        Ok(SizeExtrapolation {
            exponent: x,
            exponent_standard_error,
            exponent_at_bound,
            dimension: d,
            dimension_standard_error: jack(|r| r.1),
            amplitude: a,
            amplitude_standard_error: jack(|r| r.2),
        })
    }
}

/// The local dimensions of `records` on each of `windows` (see
/// [`LocalDimensions`]), in record order.
///
/// # Errors
///
/// As [`gyration_dimension`] for each window, and
/// [`StatsError::InvalidWindow`] for an empty window list.
pub fn local_dimensions(
    grid: &Grid,
    origin_cells: &[u32],
    records: &[DbmRecord],
    windows: &[GyrationWindow],
) -> Result<LocalDimensions, StatsError> {
    if windows.is_empty() {
        return Err(StatsError::InvalidWindow);
    }
    let mut nu_per_run = vec![Vec::with_capacity(windows.len()); records.len()];
    for w in windows {
        let e = gyration_dimension(grid, origin_cells, records, *w)?;
        for (row, nu) in nu_per_run.iter_mut().zip(e.nu_per_run) {
            row.push(nu);
        }
    }
    Ok(LocalDimensions {
        windows: windows.to_vec(),
        mass: windows
            .iter()
            .map(|w| (f64::from(w.n_min) * f64::from(w.n_max)).sqrt())
            .collect(),
        nu_per_run,
    })
}

/// The 4-fold angular harmonic of an ensemble's grown cells: the mean over
/// runs of `<cos 4 theta>`, with its standard error over runs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FourfoldHarmonic {
    /// The mass the harmonic is taken at (origin cells included).
    pub mass: u32,
    /// The mean over runs.
    pub mean: f64,
    /// Sample standard deviation over runs, over `sqrt(runs)`.
    pub standard_error: f64,
}

/// `cos 4 theta` of the offset `(x, y)`, from exact integers:
/// `(x^4 - 6 x^2 y^2 + y^4) / (x^2 + y^2)^2`, one correctly rounded
/// division (no trigonometric function, so no platform-dependent last bit).
/// `None` at the origin.
#[must_use]
pub fn cos_4theta(x: i64, y: i64) -> Option<f64> {
    let (x2, y2) = (i128::from(x * x), i128::from(y * y));
    let r2 = x2 + y2;
    (r2 > 0).then(|| ((x2 * x2 - 6 * x2 * y2 + y2 * y2) as f64) / ((r2 * r2) as f64))
}

/// The 4-fold harmonic of the grown cells (the first `mass - origin` of each
/// run), with `theta` the angle in the `x`-`y` plane about the first origin
/// cell (module documentation, "Lattice anisotropy"). A cell at the first
/// origin cell itself is skipped.
///
/// # Errors
///
/// [`StatsError::TooFewRuns`] for fewer than two records,
/// [`StatsError::WindowBelowOrigin`] if `mass` does not exceed the origin's
/// cell count, and [`StatsError::RunTooShort`] for a run that did not reach
/// `mass`.
pub fn fourfold_harmonic(
    grid: &Grid,
    origin_cells: &[u32],
    records: &[DbmRecord],
    mass: u32,
) -> Result<FourfoldHarmonic, StatsError> {
    let mut origin: Vec<u32> = origin_cells.to_vec();
    origin.sort_unstable();
    origin.dedup();
    if origin.is_empty() || origin.len() >= mass as usize {
        return Err(StatsError::WindowBelowOrigin {
            origin_cells: origin.len(),
            n_min: mass,
        });
    }
    if records.len() < 2 {
        return Err(StatsError::TooFewRuns {
            runs: records.len(),
            needed: 2,
        });
    }
    let needed = mass - origin.len() as u32;
    let (x0, y0, _) = grid.coords(origin_cells[0] as usize);
    let mut per_run = Vec::with_capacity(records.len());
    for (run, r) in records.iter().enumerate() {
        if (r.grown.len() as u64) < u64::from(needed) {
            return Err(StatsError::RunTooShort {
                run,
                grown: r.grown.len(),
                needed,
            });
        }
        let mut sum = 0.0;
        let mut count = 0.0;
        for &c in &r.grown[..needed as usize] {
            let (x, y, _) = grid.coords(c as usize);
            if let Some(v) = cos_4theta(x as i64 - x0 as i64, y as i64 - y0 as i64) {
                sum += v;
                count += 1.0;
            }
        }
        per_run.push(sum / count);
    }
    let n = per_run.len() as f64;
    let mean = per_run.iter().sum::<f64>() / n;
    let var = per_run.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (n - 1.0);
    Ok(FourfoldHarmonic {
        mass,
        mean,
        standard_error: (var / n).sqrt(),
    })
}

/// The largest distance (in cell edges) from the first origin cell to a
/// grown cell, over the first `mass - origin` grown cells of every run.
///
/// # Panics
///
/// Panics if a run has fewer grown cells than that.
#[must_use]
pub fn largest_extent(grid: &Grid, origin_cells: &[u32], records: &[DbmRecord], mass: u32) -> f64 {
    let mut origin: Vec<u32> = origin_cells.to_vec();
    origin.sort_unstable();
    origin.dedup();
    let needed = (mass as usize).saturating_sub(origin.len());
    let (x0, y0, z0) = grid.coords(origin_cells[0] as usize);
    let mut best = 0_i64;
    for r in records {
        for &c in &r.grown[..needed] {
            let (x, y, z) = grid.coords(c as usize);
            let d = [
                x as i64 - x0 as i64,
                y as i64 - y0 as i64,
                z as i64 - z0 as i64,
            ];
            best = best.max(d.iter().map(|v| v * v).sum());
        }
    }
    (best as f64).sqrt()
}

/// The centre about which [`rms_gyration_dimension`] measures distances.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GyrationCentre {
    /// The first origin cell (the seed), fixed through the growth.
    Seed,
    /// The centre of mass of the cluster at each mass.
    CentreOfMass,
}

/// The ensemble root-mean-square radius and its dimension
/// ([`rms_gyration_dimension`]).
#[derive(Debug, Clone, PartialEq)]
pub struct RmsDimension {
    /// The centre used.
    pub centre: GyrationCentre,
    /// The masses of the fit.
    pub masses: Vec<u32>,
    /// `sqrt(<R^2>)` over runs at each mass, in cell edges.
    pub rms_radius: Vec<f64>,
    /// `1 / slope` of `ln sqrt(<R^2>)` on `ln N`.
    pub dimension: f64,
    /// Delete-one jackknife standard error of `dimension` over runs.
    pub dimension_standard_error: f64,
}

/// Per-run squared radii `(about the seed, about the centre of mass)` at
/// each of `masses`, from exact integer sums.
fn squared_radii(grid: &Grid, origin: &[u32], grown: &[u32], masses: &[u32]) -> Vec<(f64, f64)> {
    let (x0, y0, z0) = grid.coords(origin[0] as usize);
    let rel = |cell: u32| -> [i128; 3] {
        let (x, y, z) = grid.coords(cell as usize);
        [
            x as i128 - x0 as i128,
            y as i128 - y0 as i128,
            z as i128 - z0 as i128,
        ]
    };
    let cells = origin.iter().chain(grown.iter());
    let mut sum = [0_i128; 3];
    let mut sum_sq = 0_i128;
    let mut mass = 0_u32;
    let mut out = Vec::with_capacity(masses.len());
    let mut wanted = masses.iter().peekable();
    for &c in cells {
        let r = rel(c);
        for d in 0..3 {
            sum[d] += r[d];
            sum_sq += r[d] * r[d];
        }
        mass += 1;
        while wanted.peek() == Some(&&mass) {
            wanted.next();
            let n = i128::from(mass);
            let cm = n * sum_sq - (sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2]);
            out.push((sum_sq as f64 / n as f64, cm as f64 / (n * n) as f64));
        }
        if wanted.peek().is_none() {
            break;
        }
    }
    out
}

/// The dimension of the ensemble root-mean-square radius: at each mass `N`,
/// `R(N)^2 = <(1/N) sum_i |r_i - c|^2>` averaged over runs, with `c` the seed
/// or the centre of mass; `D = 1 / slope` of `ln R` on `ln N` (ordinary
/// least squares, exact `N` as regressor), with a delete-one jackknife
/// standard error over runs.
///
/// With [`GyrationCentre::Seed`] this is the gyration radius `R_gyr` of the
/// correction-to-scaling analysis of Ball, Bowler, Sander and Somfai (module
/// documentation, "Matched comparison"): the ensemble average is taken
/// before the root, and distances are measured from the seed.
///
/// # Errors
///
/// As [`gyration_dimension`] (`masses` must be ascending, distinct, at least
/// 2, start at or above the origin's cell count and be reached by every run).
pub fn rms_gyration_dimension(
    grid: &Grid,
    origin_cells: &[u32],
    records: &[DbmRecord],
    masses: &[u32],
    centre: GyrationCentre,
) -> Result<RmsDimension, StatsError> {
    if masses.len() < 2 || masses.windows(2).any(|w| w[0] >= w[1]) {
        return Err(StatsError::InvalidWindow);
    }
    let mut origin: Vec<u32> = origin_cells.to_vec();
    origin.sort_unstable();
    origin.dedup();
    if origin.is_empty() || origin.len() > masses[0] as usize {
        return Err(StatsError::WindowBelowOrigin {
            origin_cells: origin.len(),
            n_min: masses[0],
        });
    }
    if records.len() < 3 {
        return Err(StatsError::TooFewRuns {
            runs: records.len(),
            needed: 3,
        });
    }
    let needed = masses[masses.len() - 1] - origin.len() as u32;
    let mut sq: Vec<Vec<f64>> = Vec::with_capacity(records.len());
    for (run, r) in records.iter().enumerate() {
        if (r.grown.len() as u64) < u64::from(needed) {
            return Err(StatsError::RunTooShort {
                run,
                grown: r.grown.len(),
                needed,
            });
        }
        sq.push(
            squared_radii(grid, &origin, &r.grown, masses)
                .into_iter()
                .map(|(seed, cm)| match centre {
                    GyrationCentre::Seed => seed,
                    GyrationCentre::CentreOfMass => cm,
                })
                .collect(),
        );
    }
    let ln_n: Vec<f64> = masses.iter().map(|&m| f64::from(m).ln()).collect();
    let rms_without = |skip: Option<usize>| -> Vec<f64> {
        (0..masses.len())
            .map(|k| {
                let mut s = 0.0;
                let mut c = 0.0;
                for (i, row) in sq.iter().enumerate() {
                    if Some(i) != skip {
                        s += row[k];
                        c += 1.0;
                    }
                }
                (s / c).sqrt()
            })
            .collect()
    };
    let dim = |rms: &[f64]| {
        let ln_r: Vec<f64> = rms.iter().map(|r| r.ln()).collect();
        1.0 / ols_slope(&ln_n, &ln_r)
    };
    let rms_radius = rms_without(None);
    let dimension = dim(&rms_radius);
    let n = records.len();
    let reps: Vec<f64> = (0..n).map(|s| dim(&rms_without(Some(s)))).collect();
    let nf = n as f64;
    let mean = reps.iter().sum::<f64>() / nf;
    let ss = reps.iter().map(|r| (r - mean) * (r - mean)).sum::<f64>();
    Ok(RmsDimension {
        centre,
        masses: masses.to_vec(),
        rms_radius,
        dimension,
        dimension_standard_error: ((nf - 1.0) / nf * ss).sqrt(),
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

    /// Synthetic local dimensions with known `D_inf`, `a` and `x`, plus a
    /// deterministic per-run perturbation that averages to zero.
    fn synthetic(d_inf: f64, a: f64, x: f64, runs: usize) -> LocalDimensions {
        let windows: Vec<GyrationWindow> = [25_u32, 50, 100, 200, 400, 800, 1600, 3200]
            .iter()
            .map(|&lo| GyrationWindow {
                n_min: lo,
                n_max: 2 * lo,
                points: 4,
            })
            .collect();
        let mass: Vec<f64> = windows
            .iter()
            .map(|w| (f64::from(w.n_min) * f64::from(w.n_max)).sqrt())
            .collect();
        let nu_per_run = (0..runs)
            .map(|s| {
                let sign = if s % 2 == 0 { 1.0 } else { -1.0 };
                mass.iter()
                    .enumerate()
                    .map(|(k, m)| {
                        let nu = 1.0 / (d_inf + a * m.powf(-x));
                        nu * (1.0 + sign * 1e-3 * (1.0 + 0.1 * k as f64))
                    })
                    .collect()
            })
            .collect();
        LocalDimensions {
            windows,
            mass,
            nu_per_run,
        }
    }

    #[test]
    fn extrapolation_recovers_a_known_limit_and_exponent() {
        let l = synthetic(1.712, 0.3, 0.33, 40);
        let fixed = l.extrapolate(CorrectionExponent::Fixed(0.33)).unwrap();
        assert!((fixed.dimension - 1.712).abs() < 2e-5, "{fixed:?}");
        assert!((fixed.amplitude - 0.3).abs() < 2e-3, "{fixed:?}");
        assert!(fixed.dimension_standard_error > 0.0 && fixed.dimension_standard_error < 1e-3);
        assert_eq!(fixed.exponent_standard_error, None);
        let free = l
            .extrapolate(CorrectionExponent::Free {
                lo: 0.05,
                hi: 2.0,
                points: 196,
            })
            .unwrap();
        assert!((free.exponent - 0.33).abs() < 0.015, "{free:?}");
        assert!(!free.exponent_at_bound);
        assert!((free.dimension - 1.712).abs() < 1e-3, "{free:?}");
        // The wrong fixed exponent biases the limit.
        let wrong = l.extrapolate(CorrectionExponent::Fixed(1.0)).unwrap();
        assert!((wrong.dimension - 1.712).abs() > 5e-3);
        // Refusals.
        assert_eq!(
            l.extrapolate(CorrectionExponent::Fixed(0.0)),
            Err(StatsError::InvalidWindow)
        );
        assert!(matches!(
            synthetic(1.7, 0.1, 0.33, 2).extrapolate(CorrectionExponent::Fixed(0.33)),
            Err(StatsError::TooFewRuns { .. })
        ));
    }

    #[test]
    fn cos_4theta_is_exact_on_axes_and_diagonals() {
        assert_eq!(cos_4theta(0, 0), None);
        for (x, y) in [(3, 0), (0, -2), (-5, 0)] {
            assert_eq!(cos_4theta(x, y), Some(1.0));
        }
        for (x, y) in [(1, 1), (-4, 4), (2, -2)] {
            assert_eq!(cos_4theta(x, y), Some(-1.0));
        }
        // (2, 1): (16 - 24 + 1) / 25.
        assert_eq!(cos_4theta(2, 1), Some(-7.0 / 25.0));
    }

    #[test]
    fn squared_radii_about_seed_and_centre_of_mass() {
        let grid = Grid::new(8, 1, 1, 1.0).unwrap();
        let line: Vec<u32> = (1..8).collect();
        let r = squared_radii(&grid, &[0], &line, &[2, 5, 8]);
        for ((seed, cm), l) in r.iter().zip([2.0_f64, 5.0, 8.0]) {
            // Seed at one end: (1/L) sum_{i<L} i^2 = (L - 1)(2L - 1) / 6.
            assert!((seed - (l - 1.0) * (2.0 * l - 1.0) / 6.0).abs() < 1e-12);
            assert!((cm - (l * l - 1.0) / 12.0).abs() < 1e-12);
        }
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
            path_resistance: Vec::new(),
            terminal_charge: Vec::new(),
            energy: None,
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

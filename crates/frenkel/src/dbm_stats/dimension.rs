//! Cluster geometry and fractal-dimension estimators for DBM clusters:
//! the radius-of-gyration dimension, finite-size sub-window extrapolation,
//! the four-fold angular harmonic, the cluster extent and the ensemble RMS
//! gyration dimension. Re-exported by [`crate::dbm_stats`], whose module
//! documentation describes the method and cites its sources.

use super::StatsError;
use crate::dbm::DbmRecord;
use crate::numerics::line_fit;
use crate::numerics::stencil::Grid;
use crate::stats::summary::mean_and_standard_error;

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

/// The least-squares slope of `y` on `x` ([`line_fit`]). Every caller fits at
/// least two distinct abscissae, so the degenerate `None` is unreachable; it
/// maps to NaN so that it could not pass unnoticed.
fn ols_slope(x: &[f64], y: &[f64]) -> f64 {
    line_fit(x, y).map_or(f64::NAN, |f| f.slope)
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
        // The radius about the centre of mass is the root of the second
        // entry of each `squared_radii` pair.
        let radii: Vec<f64> = squared_radii(grid, &origin, &r.grown, &masses)
            .iter()
            .map(|&(_, about_centre_of_mass)| about_centre_of_mass.sqrt())
            .collect();
        for (s, rg) in radius_sum.iter_mut().zip(&radii) {
            *s += rg;
        }
        let ln_r: Vec<f64> = radii.iter().map(|rg| rg.ln()).collect();
        nu_per_run.push(ols_slope(&ln_n, &ln_r));
    }
    let n = nu_per_run.len() as f64;
    let (nu, nu_standard_error) = mean_and_standard_error(&nu_per_run);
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
        (0..self.windows.len())
            .map(|k| {
                let column: Vec<f64> = self.nu_per_run.iter().map(|r| r[k]).collect();
                let (nu, se) = mean_and_standard_error(&column);
                (1.0 / nu, se / (nu * nu))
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
    let (mean, standard_error) = mean_and_standard_error(&per_run);
    Ok(FourfoldHarmonic {
        mass,
        mean,
        standard_error,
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
        let r = squared_radii(&grid, &[id(3, 3)], &[id(4, 3), id(3, 4), id(4, 4)], &[4]);
        assert!((r[0].1.sqrt() - 0.5_f64.sqrt()).abs() < 1e-15);
        // A line of L cells: R_g^2 = (L^2 - 1) / 12.
        let line: Vec<u32> = (1..8).map(|x| id(x, 0)).collect();
        let r = squared_radii(&grid, &[id(0, 0)], &line, &[2, 5, 8]);
        for (&(_, rg2), l) in r.iter().zip([2.0_f64, 5.0, 8.0]) {
            assert!((rg2.sqrt() - ((l * l - 1.0) / 12.0).sqrt()).abs() < 1e-15);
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
}

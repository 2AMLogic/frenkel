//! M1 validation: the column-spanning reference model, the seeded sweep that
//! compares the percolation core with it, and the comparison with measured
//! Weibull slopes (issue #7).
//!
//! The method, the results and every discrepancy are written up in
//! `docs/validation/percolation.md`. The generator is
//! `crates/frenkel/examples/percolation_validation.rs`; it only calls the
//! functions here. Citation marks follow `CONTRIBUTING.md`.
//!
//! # The column model (derived here)
//!
//! The reference is derived in this repository, not taken from a paper. The
//! cell-based relation `β ∝ t_ox/a0` is attributed in the literature to
//! Degraeve et al. 1998 (IEEE Trans. Electron Devices 45, 904), Stathis 1999
//! (J. Appl. Phys. 86, 5757) and Suñé 2001 (IEEE Electron Device Lett. 22,
//! 296), all **\[unchecked\]**: none was read, so no formula and no neighbour
//! rule here is attributed to them.
//!
//! Take a lattice of `M = nx·ny` columns of `n = nz` cells, `K = M n` cells
//! in all, and place `k` defects uniformly without replacement (the order of
//! [`crate::percolation::DefectOrder`]). The **column event** is that some
//! column has all `n` of its cells defective. Let `A_c` be the event that
//! column `c` is full. For a set `J` of `j` columns,
//! `P(∩_{c∈J} A_c) = C(K - jn, k - jn) / C(K, k)` (the `jn` cells are all
//! among the `k` defects). Inclusion-exclusion over the `C(M, j)` sets of
//! size `j` gives \[textbook\]
//!
//! ```text
//! S(k) = P(no column full | k) = Σ_{j=0}^{min(M, ⌊k/n⌋)} (-1)^j C(M, j) C(K - jn, k - jn) / C(K, k).
//! ```
//!
//! If instead every cell is defective independently with probability `p`
//! (the Bernoulli ensemble), the columns are independent and
//! `S_p(p) = (1 - p^n)^M` exactly. The two ensembles are tied by binomial
//! mixing, `S_p(p) = Σ_k C(K, k) p^k (1-p)^(K-k) S(k)`, which the unit tests
//! check. For large `M` the fraction `k/K` concentrates at `p`, and
//!
//! ```text
//! S(k) → (1 - p^n)^M ≈ exp(-M p^n),   p = k/K,
//! ```
//!
//! a Weibull in `p` with slope `β = n` and scale `p* = M^(-1/n)`. The area
//! enters only through `M ∝ A/a0²`, which is weakest-link area scaling
//! ([`crate::stats::weibull::Weibull::scaled_to_area`]).
//!
//! **Why it is a bound.** A full column is a chain of face-sharing cells from
//! layer 0 to layer `n - 1`, so it is a spanning path under every
//! [`NeighbourRule`]. On the same defect order the simulator therefore breaks
//! down no later than the first full column: `k_sim ≤ k_col` sample by
//! sample, and `S_sim(k) ≤ S(k)` for every `k`. The sweep checks the
//! pathwise inequality exactly ([`column_breakdown`]) and the distributional
//! one against the analytic `S(k)`.
//!
//! # Numerics
//!
//! [`ColumnModel::survival`] sums the alternating series term by term. The
//! terms are built by the exact ratio
//!
//! ```text
//! T_{j+1}/T_j = (M - j)/(j + 1) · Π_{i=0}^{n-1} (k - jn - i)/(K - jn - i),
//! ```
//!
//! so no factorial or `ln Γ` is evaluated. The ratio decreases in `j` (each
//! factor does), so the terms rise to one peak and then fall; after the peak
//! the series is alternating with decreasing terms and the truncation error
//! is at most the first omitted term. The sum is compensated (Neumaier,
//! ZAMM 54, 39 (1974) \[unchecked\]; the algorithm is \[textbook\]). The
//! function keeps a worst-case rounding-error bound (every rounding of every
//! term counted at full size) and refuses
//! ([`ValidationError::Cancellation`]) when the bound exceeds
//! [`SURVIVAL_TOLERANCE`]: near the peak the terms are about `e^λ` with
//! `λ = M p^n`, while the sum is about `e^-λ`, so the cancellation grows like
//! `e^(2λ)`. The values the sweep needs have `S` above about `1/N` for `N`
//! samples, where the bound stays below 1e-8. The tolerance, 1e-6, is four
//! orders below the smallest statistical threshold the sweep applies (the
//! DKW `ε ≈ 0.03` at 2000 samples), so a survival value that passes it
//! cannot change a check.
//!
//! # Statistical checks
//!
//! The empirical distribution of `N` samples is compared with an exact
//! distribution by the Dvoretzky-Kiefer-Wolfowitz inequality with Massart's
//! constant, `P(sup_k |F_N - F| > ε) ≤ 2 exp(-2 N ε²)` and the one-sided
//! `P(sup_k (F_N - F) > ε) ≤ exp(-2 N ε²)` \[textbook\]; source: P. Massart,
//! Ann. Probab. 18, 1269 (1990) \[unchecked\]. It holds for discrete
//! distributions too (it is conservative there). At level
//! [`CHECK_ALPHA`] = 0.05 a single point fails by chance with probability at
//! most 0.05, so a sweep of many points is read in aggregate.
//!
//! # Determinism
//!
//! Every per-sample computation is a parallel map collected in sample order
//! ([`crate::percolation::run`] and [`column_breakdown`]); everything after
//! that is sequential. The CSV output is therefore byte-identical on any
//! thread count (tested in `crates/frenkel/tests/percolation_validation.rs`).

use std::collections::BTreeMap;
use std::fmt;
use std::io::{self, Write};

use rayon::prelude::*;

use crate::lattice::{Lattice, LatticeError, NeighbourRule};
use crate::parameter::{Parameter, Source};
use crate::percolation::{self, DefectOrder, PercolationError};
use crate::stats::weibull::{self, Weibull, WeibullFit};

/// Largest rounding-error bound [`ColumnModel::survival`] accepts, as an
/// absolute error on a probability.
pub const SURVIVAL_TOLERANCE: f64 = 1e-6;

/// Significance level of the distribution checks (DKW inequality).
pub const CHECK_ALPHA: f64 = 0.05;

/// Base seed of the committed sweep. Each point derives its own seed from
/// it ([`SweepPoint::seed`]).
pub const SWEEP_SEED: u64 = 0x0007_5EED;

/// Samples per point of the committed sweep.
pub const SWEEP_SAMPLES: u32 = 2000;

/// Lateral sides (cells) of the committed sweep. The area is `side²` cells,
/// `M = side²` columns.
pub const SWEEP_SIDES: [u32; 5] = [4, 8, 16, 32, 64];

/// Layer counts `n = t_ox/a0` of the committed sweep.
pub const SWEEP_LAYERS: [u32; 10] = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10];

/// Cell edge of the sweep lattices, in m. Illustrative (`assumed`): the
/// statistics of `k` depend on the cell counts only, not on `a0`.
pub const SWEEP_A0: Parameter = Parameter::new(1.0e-9, "m", Source::Assumed, None);

/// Unit roundoff of `f64`, `2^-53`.
const UNIT_ROUNDOFF: f64 = f64::EPSILON / 2.0;

/// Why a validation function refused or failed.
#[derive(Debug, Clone, PartialEq)]
pub enum ValidationError {
    /// A scalar argument is outside its domain (named in the payload).
    InvalidArgument(&'static str),
    /// [`ColumnModel::survival`] at `k` would lose more than
    /// [`SURVIVAL_TOLERANCE`] to cancellation.
    Cancellation {
        /// Defect count asked for.
        k: u32,
        /// The rounding-error bound that exceeded the tolerance.
        error_bound: f64,
    },
    /// A sweep lattice was refused.
    Lattice(LatticeError),
    /// A percolation run was refused.
    Percolation(PercolationError),
}

impl fmt::Display for ValidationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidArgument(what) => write!(f, "invalid argument: {what}"),
            Self::Cancellation { k, error_bound } => write!(
                f,
                "column survival at k = {k}: error bound {error_bound:e} exceeds {SURVIVAL_TOLERANCE:e}"
            ),
            Self::Lattice(e) => write!(f, "lattice: {e}"),
            Self::Percolation(e) => write!(f, "percolation: {e}"),
        }
    }
}

impl std::error::Error for ValidationError {}

impl From<LatticeError> for ValidationError {
    fn from(e: LatticeError) -> Self {
        Self::Lattice(e)
    }
}

impl From<PercolationError> for ValidationError {
    fn from(e: PercolationError) -> Self {
        Self::Percolation(e)
    }
}

/// Neumaier's compensated sum.
#[derive(Debug, Default, Clone, Copy)]
struct CompensatedSum {
    sum: f64,
    compensation: f64,
}

impl CompensatedSum {
    fn add(&mut self, x: f64) {
        let t = self.sum + x;
        if self.sum.abs() >= x.abs() {
            self.compensation += (self.sum - t) + x;
        } else {
            self.compensation += (x - t) + self.sum;
        }
        self.sum = t;
    }

    fn value(self) -> f64 {
        self.sum + self.compensation
    }
}

/// The column-spanning reference model for `M` columns of `n` cells. See the
/// module documentation for the event and the derivation.
///
/// ```
/// use frenkel::validation::ColumnModel;
///
/// let col = ColumnModel::new(16, 3).unwrap();
/// assert_eq!(col.survival(2).unwrap(), 1.0); // k < n: no column can be full
/// assert_eq!(col.slope(), 3.0);
/// assert!((col.scale_fraction() - 16f64.powf(-1.0 / 3.0)).abs() < 1e-15);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ColumnModel {
    columns: u32,
    layers: u32,
}

impl ColumnModel {
    /// The model for `columns` columns of `layers` cells.
    ///
    /// # Errors
    ///
    /// [`ValidationError::InvalidArgument`] if either count is zero or the
    /// cell count exceeds `u32::MAX`.
    pub fn new(columns: u32, layers: u32) -> Result<Self, ValidationError> {
        if columns == 0 || layers == 0 {
            return Err(ValidationError::InvalidArgument(
                "columns and layers must be positive",
            ));
        }
        if u64::from(columns) * u64::from(layers) > u64::from(u32::MAX) {
            return Err(ValidationError::InvalidArgument(
                "cell count exceeds u32::MAX",
            ));
        }
        Ok(Self { columns, layers })
    }

    /// The model for a lattice: `M = nx·ny`, `n = nz`.
    #[must_use]
    pub const fn for_lattice(lattice: &Lattice) -> Self {
        let (nx, ny, nz) = lattice.dims();
        Self {
            columns: nx * ny,
            layers: nz,
        }
    }

    /// `M`, the number of columns.
    #[must_use]
    pub const fn columns(&self) -> u32 {
        self.columns
    }

    /// `n`, the cells per column (layers).
    #[must_use]
    pub const fn layers(&self) -> u32 {
        self.layers
    }

    /// `K = M n`, the number of cells.
    #[must_use]
    pub const fn cells(&self) -> u32 {
        self.columns * self.layers
    }

    /// `S(k) = P(no column full | k defects)`, exact, by inclusion-exclusion.
    /// See the module documentation for the evaluation and its error bound.
    ///
    /// # Errors
    ///
    /// - [`ValidationError::InvalidArgument`] if `k > K`;
    /// - [`ValidationError::Cancellation`] if the rounding-error bound
    ///   exceeds [`SURVIVAL_TOLERANCE`].
    pub fn survival(&self, k: u32) -> Result<f64, ValidationError> {
        let n = u64::from(self.layers);
        let m = u64::from(self.columns);
        let total = u64::from(self.cells());
        let kk = u64::from(k);
        if kk > total {
            return Err(ValidationError::InvalidArgument("k exceeds the cell count"));
        }
        if kk < n {
            return Ok(1.0);
        }
        if n == 1 {
            // Every defect fills its one-cell column.
            return Ok(0.0);
        }
        let j_max = m.min(kk / n);
        let mut sum = CompensatedSum::default();
        sum.add(1.0);
        let mut abs_sum = 1.0;
        let mut error = 0.0;
        let mut term = 1.0_f64;
        let mut j = 0_u64;
        while j < j_max {
            let a = total - j * n;
            let b = kk - j * n;
            #[allow(clippy::cast_precision_loss)]
            let mut ratio = (m - j) as f64 / (j + 1) as f64;
            for i in 0..n {
                #[allow(clippy::cast_precision_loss)]
                {
                    ratio *= (b - i) as f64 / (a - i) as f64;
                }
            }
            term *= ratio;
            j += 1;
            if !term.is_finite() {
                return Err(ValidationError::Cancellation {
                    k,
                    error_bound: f64::INFINITY,
                });
            }
            if term == 0.0 {
                break;
            }
            sum.add(if j % 2 == 1 { -term } else { term });
            abs_sum += term;
            // Each ratio carries 2n + 2 roundings; term j has carried j of
            // them.
            #[allow(clippy::cast_precision_loss)]
            let roundings = (j * (2 * n + 2)) as f64;
            error += term * roundings * UNIT_ROUNDOFF;
            if ratio < 1.0 && term < 1e-17 * abs_sum {
                // Past the peak: alternating, decreasing; the rest is below
                // the next term, itself below this one.
                error += term;
                break;
            }
        }
        error += 4.0 * abs_sum * UNIT_ROUNDOFF;
        if error > SURVIVAL_TOLERANCE {
            return Err(ValidationError::Cancellation {
                k,
                error_bound: error,
            });
        }
        Ok(sum.value().clamp(0.0, 1.0))
    }

    /// The large-`M` limit `(1 - p^n)^M` at defect fraction `p`, which is
    /// also the exact survival of the Bernoulli ensemble. `NaN` outside
    /// `[0, 1]`.
    #[must_use]
    pub fn survival_limit(&self, p: f64) -> f64 {
        if !(0.0..=1.0).contains(&p) {
            return f64::NAN;
        }
        let pn = p.powi(i32::try_from(self.layers).unwrap_or(i32::MAX));
        (f64::from(self.columns) * (-pn).ln_1p()).exp()
    }

    /// Weibull slope of the limit, `β = n`.
    #[must_use]
    pub fn slope(&self) -> f64 {
        f64::from(self.layers)
    }

    /// Weibull scale of the limit in defect fraction, `p* = M^(-1/n)`.
    #[must_use]
    pub fn scale_fraction(&self) -> f64 {
        f64::from(self.columns).powf(-1.0 / f64::from(self.layers))
    }

    /// The smallest `k` with `1 - S(k) ≥ f`: the `f` quantile of the column
    /// breakdown count. Found by a galloping search from the limit's
    /// quantile, then bisection (`S` is non-increasing in `k`).
    ///
    /// # Errors
    ///
    /// [`ValidationError::InvalidArgument`] unless `0 < f < 1`; any error of
    /// [`ColumnModel::survival`] on the way.
    pub fn quantile(&self, f: f64) -> Result<u32, ValidationError> {
        if !(f > 0.0 && f < 1.0) {
            return Err(ValidationError::InvalidArgument("f must lie in (0, 1)"));
        }
        let target = 1.0 - f;
        let total = self.cells();
        let n = self.layers;
        // S(n - 1) = 1 > target.
        let mut lo = n - 1;
        let p_guess = (-(-f).ln_1p() / f64::from(self.columns)).powf(1.0 / f64::from(n));
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let guess = ((p_guess * f64::from(total)).ceil() as u32).clamp(n, total);
        let mut hi = guess;
        if self.survival(hi)? > target {
            lo = hi;
            loop {
                hi = hi.saturating_add((hi / 4).max(1)).min(total);
                if self.survival(hi)? <= target {
                    break;
                }
                lo = hi;
            }
        }
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            if self.survival(mid)? <= target {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        Ok(hi)
    }
}

/// Spanning paths of exactly `n` cells that start at one interior top-layer
/// cell under `rule`: `c^(n-1)`, with `c` the neighbours one layer down (1
/// for `Face`, 5 for `FaceEdge`, 9 for `FaceEdgeCorner`). Derived here: a
/// path of `n` cells crosses `n` layers only if every step goes one layer
/// down, and each step has `c` choices away from the lateral boundary.
#[must_use]
pub fn minimal_paths_per_cell(rule: NeighbourRule, layers: u32) -> f64 {
    let c: f64 = match rule {
        NeighbourRule::Face => 1.0,
        NeighbourRule::FaceEdge => 5.0,
        NeighbourRule::FaceEdgeCorner => 9.0,
    };
    c.powi(i32::try_from(layers.saturating_sub(1)).unwrap_or(i32::MAX))
}

/// Leading-order scale estimate (fraction) for any rule, derived here: at
/// small `p` the expected number of fully defective minimal paths is about
/// `M c^(n-1) p^n` (lateral boundaries ignored), and taking breakdown as
/// Poisson in that count gives `S ≈ exp(-M c^(n-1) p^n)`, a Weibull with
/// `β = n` and scale `(M c^(n-1))^(-1/n)`. For `Face` it equals the column
/// limit [`ColumnModel::scale_fraction`]. An estimate, not a bound: longer
/// paths add to the hazard and boundary cells have fewer paths.
#[must_use]
pub fn minimal_path_scale_fraction(rule: NeighbourRule, columns: u32, layers: u32) -> f64 {
    (f64::from(columns) * minimal_paths_per_cell(rule, layers)).powf(-1.0 / f64::from(layers))
}

/// The defect count at which the first column of `lattice` becomes full,
/// for sample `sample` of the run `seed`, on the same
/// [`DefectOrder`] the simulator draws. Reference side of the pathwise bound
/// `k_sim ≤ k_col` (module documentation); not a simulator mode.
#[must_use]
pub fn column_breakdown(lattice: &Lattice, seed: u64, sample: u32) -> u32 {
    let (nx, ny, nz) = lattice.dims();
    let columns = nx * ny;
    let mut filled = vec![0_u32; columns as usize];
    let mut count = 0;
    for cell in DefectOrder::new(seed, sample, lattice.cell_count()) {
        count += 1;
        let c = (cell % columns) as usize;
        filled[c] += 1;
        if filled[c] == nz {
            return count;
        }
    }
    unreachable!("a fully defective lattice has full columns")
}

/// One point of the sweep: a square lattice of `side × side` columns of
/// `layers` cells, and a neighbour rule.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SweepPoint {
    /// Lateral side in cells.
    pub side: u32,
    /// Layers `n = t_ox/a0`.
    pub layers: u32,
    /// Neighbour rule of the simulator.
    pub rule: NeighbourRule,
}

impl SweepPoint {
    /// The lattice, with cell edge [`SWEEP_A0`].
    ///
    /// # Errors
    ///
    /// A [`LatticeError`] from [`Lattice::from_parameters`].
    pub fn lattice(&self) -> Result<Lattice, ValidationError> {
        let a0 = SWEEP_A0.value();
        let side = f64::from(self.side) * a0;
        Ok(Lattice::from_parameters(
            SWEEP_A0,
            Parameter::new(side * side, "m^2", Source::Assumed, None),
            Parameter::new(f64::from(self.layers) * a0, "m", Source::Assumed, None),
        )?)
    }

    /// This point's seed: `base` XOR a packing of `(side, layers, rule)`,
    /// so points do not share random streams and a point's result does not
    /// depend on which other points are in the grid.
    #[must_use]
    pub fn seed(&self, base: u64) -> u64 {
        let rule = NeighbourRule::ALL
            .iter()
            .position(|&r| r == self.rule)
            .unwrap_or(0) as u64;
        base ^ ((u64::from(self.side) << 40) | (u64::from(self.layers) << 8) | rule)
    }
}

/// The points of `sides × layers` under every rule, ordered by rule, then
/// side, then layers.
#[must_use]
pub fn grid(sides: &[u32], layers: &[u32]) -> Vec<SweepPoint> {
    let mut out = Vec::new();
    for rule in NeighbourRule::ALL {
        for &side in sides {
            for &n in layers {
                out.push(SweepPoint {
                    side,
                    layers: n,
                    rule,
                });
            }
        }
    }
    out
}

/// What one sweep point gave. Fractions are `p = k/K`.
#[derive(Debug, Clone, PartialEq)]
pub struct PointResult {
    /// The point.
    pub point: SweepPoint,
    /// Samples run.
    pub samples: u32,
    /// The reference model of this lattice.
    pub column: ColumnModel,
    /// Smallest simulated `k`.
    pub k_min: u32,
    /// Largest simulated `k`.
    pub k_max: u32,
    /// Mean simulated `k`, summed in sample order.
    pub k_mean: f64,
    /// Weibull fit of the simulated `k`, or `None` where the likelihood has
    /// no finite maximum (every `k` equal, as at `n = 1`).
    pub fit: Option<WeibullFit>,
    /// Weakest-link prediction of this point's scale (fraction) from the
    /// largest side of the same `n` and rule, filled in by [`sweep`].
    pub eta_area_scaled: Option<f64>,
    /// `k_sim ≤ k_col` held for every sample.
    pub pathwise_bound: bool,
    /// `sup_k (S_sim(k) - S(k))`, the largest excess of the simulated
    /// survival over the column survival.
    pub dominance_excess: f64,
    /// `sup_k |S_colMC(k) - S(k)|`: the Monte Carlo column breakdown
    /// against the analytic `S(k)`.
    pub column_distance: f64,
    /// Column `k` quantiles at 10 %, `1 - 1/e` and 90 %.
    pub column_quantiles: [u32; 3],
}

impl PointResult {
    /// One-sided DKW threshold at [`CHECK_ALPHA`] for this sample size.
    #[must_use]
    pub fn dkw_one_sided(&self) -> f64 {
        (CHECK_ALPHA.recip().ln() / (2.0 * f64::from(self.samples))).sqrt()
    }

    /// Two-sided DKW threshold at [`CHECK_ALPHA`] for this sample size.
    #[must_use]
    pub fn dkw_two_sided(&self) -> f64 {
        ((2.0 / CHECK_ALPHA).ln() / (2.0 * f64::from(self.samples))).sqrt()
    }

    /// The distributional bound `S_sim ≤ S` holds within the one-sided DKW
    /// threshold.
    #[must_use]
    pub fn dominance_holds(&self) -> bool {
        self.dominance_excess <= self.dkw_one_sided()
    }

    /// The Monte Carlo column breakdown agrees with the analytic `S(k)`
    /// within the two-sided DKW threshold.
    #[must_use]
    pub fn column_agrees(&self) -> bool {
        self.column_distance <= self.dkw_two_sided()
    }

    /// The scale bound: the lower 95 % bound of the fitted `η` is at most the
    /// column `1 - 1/e` quantile. `None` without a fit.
    #[must_use]
    pub fn eta_bound_holds(&self) -> Option<bool> {
        self.fit
            .map(|f| f.eta_bounds.lower <= f64::from(self.column_quantiles[1]))
    }

    /// Weibull slope of the exact column distribution from its 10 % and
    /// 90 % points: `Δ ln(-ln S) / Δ ln k`. `None` when the two points
    /// coincide (as at `n = 1`).
    ///
    /// # Errors
    ///
    /// Any error of [`ColumnModel::survival`].
    pub fn column_quantile_slope(&self) -> Result<Option<f64>, ValidationError> {
        let [k10, _, k90] = self.column_quantiles;
        if k90 <= k10 {
            return Ok(None);
        }
        let (s10, s90) = (self.column.survival(k10)?, self.column.survival(k90)?);
        if !(s10 > 0.0 && s10 < 1.0 && s90 > 0.0 && s90 < 1.0) {
            return Ok(None);
        }
        let y = |s: f64| (-s.ln()).ln();
        Ok(Some(
            (y(s90) - y(s10)) / (f64::from(k90).ln() - f64::from(k10).ln()),
        ))
    }
}

/// Memoised `S(k)` of one model.
struct SurvivalCache<'a> {
    model: &'a ColumnModel,
    values: BTreeMap<u32, f64>,
}

impl SurvivalCache<'_> {
    fn get(&mut self, k: u32) -> Result<f64, ValidationError> {
        if let Some(&v) = self.values.get(&k) {
            return Ok(v);
        }
        let v = self.model.survival(k)?;
        self.values.insert(k, v);
        Ok(v)
    }
}

/// Distinct values of a sorted slice with the count of entries `≥` each.
fn at_least_counts(sorted: &[u32]) -> Vec<(u32, usize)> {
    let mut out = Vec::new();
    let n = sorted.len();
    let mut i = 0;
    while i < n {
        out.push((sorted[i], n - i));
        let v = sorted[i];
        while i < n && sorted[i] == v {
            i += 1;
        }
    }
    out
}

/// `sup_k (S_emp(k) - S(k))` for the empirical survival of `sorted`.
///
/// `S_emp` is constant on `[v_i, v_{i+1} - 1]` between distinct values and
/// `S` is non-increasing, so the supremum on each piece is at its right end;
/// the last piece has `S_emp = 0` and adds nothing.
fn excess_over(sorted: &[u32], cache: &mut SurvivalCache<'_>) -> Result<f64, ValidationError> {
    #[allow(clippy::cast_precision_loss)]
    let n = sorted.len() as f64;
    let mut sup = f64::NEG_INFINITY;
    for (v, at_least) in at_least_counts(sorted) {
        // S_emp(v - 1) = #{k ≥ v} / N.
        #[allow(clippy::cast_precision_loss)]
        let s_emp = at_least as f64 / n;
        let s = cache.get(v - 1)?;
        sup = sup.max(s_emp - s);
    }
    Ok(sup)
}

/// `sup_k |S_emp(k) - S(k)|`: on each piece of constant `S_emp` the extremes
/// of `S` are at the two ends.
fn distance_to(sorted: &[u32], cache: &mut SurvivalCache<'_>) -> Result<f64, ValidationError> {
    #[allow(clippy::cast_precision_loss)]
    let n = sorted.len() as f64;
    let counts = at_least_counts(sorted);
    let mut sup: f64 = 0.0;
    for (i, &(v, at_least)) in counts.iter().enumerate() {
        #[allow(clippy::cast_precision_loss)]
        let before = at_least as f64 / n; // S_emp on the piece ending at v - 1
        sup = sup.max((before - cache.get(v - 1)?).abs());
        let after = counts.get(i + 1).map_or(0.0, |&(_, c)| {
            #[allow(clippy::cast_precision_loss)]
            let c = c as f64;
            c / n
        }); // S_emp on the piece starting at v
        sup = sup.max((after - cache.get(v)?).abs());
    }
    Ok(sup)
}

/// Runs one sweep point: `samples` simulated breakdowns from
/// [`percolation::run`] with the point's seed, the column breakdown of the
/// same samples, the fit and the checks. [`PointResult::eta_area_scaled`] is
/// left `None`; [`sweep`] fills it.
///
/// # Errors
///
/// [`ValidationError::InvalidArgument`] for fewer than 2 samples; a lattice,
/// percolation or survival error.
pub fn evaluate(
    point: SweepPoint,
    base_seed: u64,
    samples: u32,
) -> Result<PointResult, ValidationError> {
    if samples < 2 {
        return Err(ValidationError::InvalidArgument("need at least 2 samples"));
    }
    let lattice = point.lattice()?;
    let seed = point.seed(base_seed);
    let column = ColumnModel::for_lattice(&lattice);
    let sim: Vec<u32> = percolation::run(&lattice, point.rule, seed, 0, u64::from(samples))?
        .into_iter()
        .map(|r| r.defects)
        .collect();
    let col: Vec<u32> = (0..samples)
        .into_par_iter()
        .map(|s| column_breakdown(&lattice, seed, s))
        .collect();
    let pathwise_bound = sim.iter().zip(&col).all(|(&a, &b)| a <= b);
    let k_mean = sim.iter().map(|&k| f64::from(k)).sum::<f64>() / f64::from(samples);
    let as_f64: Vec<f64> = sim.iter().map(|&k| f64::from(k)).collect();
    let fit = match weibull::fit(&as_f64, &[]) {
        Ok(f) => Some(f),
        Err(weibull::WeibullError::Degenerate) => None,
        Err(_) => return Err(ValidationError::InvalidArgument("Weibull fit failed")),
    };
    let mut sim_sorted = sim.clone();
    sim_sorted.sort_unstable();
    let mut col_sorted = col;
    col_sorted.sort_unstable();
    let mut cache = SurvivalCache {
        model: &column,
        values: BTreeMap::new(),
    };
    let dominance_excess = excess_over(&sim_sorted, &mut cache)?;
    let column_distance = distance_to(&col_sorted, &mut cache)?;
    let column_quantiles = [
        column.quantile(0.1)?,
        column.quantile(1.0 - (-1.0_f64).exp())?,
        column.quantile(0.9)?,
    ];
    Ok(PointResult {
        point,
        samples,
        column,
        k_min: sim_sorted[0],
        k_max: sim_sorted[sim_sorted.len() - 1],
        k_mean,
        fit,
        eta_area_scaled: None,
        pathwise_bound,
        dominance_excess,
        column_distance,
        column_quantiles,
    })
}

/// Runs every point in order and fills [`PointResult::eta_area_scaled`]:
/// for each point, the fit of the largest side with the same `n` and rule,
/// as a Weibull in `p = k/K`, moved to this point's column count with
/// [`Weibull::scaled_to_area`].
///
/// # Errors
///
/// Any error of [`evaluate`].
pub fn sweep(
    points: &[SweepPoint],
    base_seed: u64,
    samples: u32,
) -> Result<Vec<PointResult>, ValidationError> {
    let mut results = points
        .iter()
        .map(|&p| evaluate(p, base_seed, samples))
        .collect::<Result<Vec<_>, _>>()?;
    let reference: Vec<Option<(f64, Weibull)>> = results
        .iter()
        .map(|r| {
            results
                .iter()
                .filter(|o| o.point.layers == r.point.layers && o.point.rule == r.point.rule)
                .max_by_key(|o| o.point.side)
                .and_then(|big| {
                    big.fit.map(|f| {
                        (
                            f64::from(big.column.columns()),
                            Weibull {
                                beta: f.beta,
                                eta: f.eta / f64::from(big.column.cells()),
                            },
                        )
                    })
                })
        })
        .collect();
    for (r, reference) in results.iter_mut().zip(reference) {
        r.eta_area_scaled = reference.and_then(|(m_ref, w)| {
            w.scaled_to_area(f64::from(r.column.columns()) / m_ref)
                .ok()
                .map(|s| s.eta)
        });
    }
    Ok(results)
}

/// Header of the sweep CSV, one column per [`write_sweep_csv`] field.
pub const SWEEP_CSV_HEADER: &str = "rule,side,columns,layers,cells,samples,k_min,k_max,k_mean,\
beta,beta_lo,beta_hi,eta_p,eta_p_lo,eta_p_hi,eta_p_area_scaled,\
col_beta_limit,col_beta_q,col_eta_p_limit,col_eta_p_exact,minpath_eta_p,\
eta_bound_ok,pathwise_ok,dominance_excess,dkw_one_sided,dominance_ok,\
col_mc_distance,dkw_two_sided,col_mc_ok";

fn opt(v: Option<f64>, f: impl Fn(f64) -> String) -> String {
    v.map_or_else(String::new, f)
}

fn sci(x: f64) -> String {
    format!("{x:.4e}")
}

fn fixed(x: f64) -> String {
    format!("{x:.4}")
}

/// One CSV row (no newline) of a point result.
///
/// # Errors
///
/// Any error of [`PointResult::column_quantile_slope`].
pub fn sweep_csv_row(r: &PointResult) -> Result<String, ValidationError> {
    let cells = f64::from(r.column.cells());
    let fit = r.fit;
    let frac = |x: f64| sci(x / cells);
    let fields = [
        format!("{:?}", r.point.rule),
        r.point.side.to_string(),
        r.column.columns().to_string(),
        r.point.layers.to_string(),
        r.column.cells().to_string(),
        r.samples.to_string(),
        r.k_min.to_string(),
        r.k_max.to_string(),
        fixed(r.k_mean),
        opt(fit.map(|f| f.beta), fixed),
        opt(fit.map(|f| f.beta_bounds.lower), fixed),
        opt(fit.map(|f| f.beta_bounds.upper), fixed),
        opt(fit.map(|f| f.eta), frac),
        opt(fit.map(|f| f.eta_bounds.lower), frac),
        opt(fit.map(|f| f.eta_bounds.upper), frac),
        opt(r.eta_area_scaled, sci),
        fixed(r.column.slope()),
        opt(r.column_quantile_slope()?, fixed),
        sci(r.column.scale_fraction()),
        frac(f64::from(r.column_quantiles[1])),
        sci(minimal_path_scale_fraction(
            r.point.rule,
            r.column.columns(),
            r.point.layers,
        )),
        r.eta_bound_holds()
            .map_or_else(String::new, |b| b.to_string()),
        r.pathwise_bound.to_string(),
        fixed(r.dominance_excess),
        fixed(r.dkw_one_sided()),
        r.dominance_holds().to_string(),
        fixed(r.column_distance),
        fixed(r.dkw_two_sided()),
        r.column_agrees().to_string(),
    ];
    Ok(fields.join(","))
}

/// Writes the sweep CSV: [`SWEEP_CSV_HEADER`], then one row per result.
///
/// # Errors
///
/// An I/O error, or an error of [`sweep_csv_row`] (reported as
/// [`io::ErrorKind::InvalidData`]).
pub fn write_sweep_csv<W: Write>(results: &[PointResult], mut out: W) -> io::Result<()> {
    writeln!(out, "{SWEEP_CSV_HEADER}")?;
    for r in results {
        let row = sweep_csv_row(r).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
        writeln!(out, "{row}")?;
    }
    Ok(())
}

/// A measured Weibull slope against thickness, read from a `β(t_ox)` row
/// of `docs/data-provenance.md`.
#[derive(Debug, Clone, PartialEq)]
pub struct MeasuredBeta {
    /// The series key (`Wu2002`, `Degraeve1995`, ...), as in the row name.
    pub series: String,
    /// Thickness (physical or EOT, as the row says), in nm.
    pub thickness_nm: f64,
    /// The measured slope `β_t`.
    pub beta: f64,
}

/// The measured series compared in the validation (issue #7): Wu2002
/// (SiO2, \[read\]), Degraeve1995 (SiO2, \[secondhand\] via OConnor2005)
/// and Nicollian2007 (SiON, EOT, \[read\]).
pub const MEASURED_SERIES: [&str; 3] = ["Wu2002", "Degraeve1995", "Nicollian2007"];

/// Reads every row whose name starts with `β(t_ox) ` from the provenance
/// table. The name gives the series (up to the first comma) and the
/// thickness (`t_ox = x nm`, `EOT = x nm` or `EOT = x Å`); the value cell
/// gives `β`. Rows that do not parse are skipped.
#[must_use]
pub fn parse_measured(provenance_md: &str) -> Vec<MeasuredBeta> {
    const PREFIX: &str = "β(t_ox) ";
    let mut out = Vec::new();
    for line in provenance_md.lines() {
        let cells: Vec<&str> = line.split('|').map(str::trim).collect();
        if cells.len() < 3 {
            continue;
        }
        let Some(name) = cells[1].strip_prefix(PREFIX) else {
            continue;
        };
        let Some((series, rest)) = name.split_once(',') else {
            continue;
        };
        let Some(eq) = rest.find("= ") else {
            continue;
        };
        let mut words = rest[eq + 2..].split_whitespace();
        let (Some(num), Some(unit)) = (words.next(), words.next()) else {
            continue;
        };
        let Ok(x) = num.parse::<f64>() else {
            continue;
        };
        // A repeated abscissa carries a `, point k of n` suffix, so the unit
        // can be followed by a comma.
        let thickness_nm = match unit.trim_end_matches(',') {
            "nm" => x,
            "Å" => x / 10.0,
            _ => continue,
        };
        let Ok(beta) = cells[2].parse::<f64>() else {
            continue;
        };
        out.push(MeasuredBeta {
            series: series.to_string(),
            thickness_nm,
            beta,
        });
    }
    out
}

/// An unweighted least-squares line `y = slope x + intercept`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LineFit {
    /// Slope.
    pub slope: f64,
    /// Intercept.
    pub intercept: f64,
    /// Number of points.
    pub points: usize,
    /// Smallest `x`.
    pub x_min: f64,
    /// Largest `x`.
    pub x_max: f64,
}

impl LineFit {
    /// Where the line crosses `y = 0`, `-intercept/slope`.
    #[must_use]
    pub fn x_intercept(&self) -> f64 {
        -self.intercept / self.slope
    }
}

/// Unweighted least squares \[textbook\], summed in input order. `None`
/// for fewer than two points or no spread in `x`.
#[must_use]
pub fn line_fit(xs: &[f64], ys: &[f64]) -> Option<LineFit> {
    if xs.len() != ys.len() || xs.len() < 2 {
        return None;
    }
    #[allow(clippy::cast_precision_loss)]
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let sxx: f64 = xs.iter().map(|x| (x - mx) * (x - mx)).sum();
    let sxy: f64 = xs.iter().zip(ys).map(|(x, y)| (x - mx) * (y - my)).sum();
    if sxx <= 0.0 {
        return None;
    }
    let slope = sxy / sxx;
    Some(LineFit {
        slope,
        intercept: my - slope * mx,
        points: xs.len(),
        x_min: xs.iter().copied().fold(f64::INFINITY, f64::min),
        x_max: xs.iter().copied().fold(f64::NEG_INFINITY, f64::max),
    })
}

/// The trap-generation exponents `m` in `N(t) ∝ t^m` the comparison uses,
/// as inputs (never fitted). Rows in `docs/data-provenance.md`.
///
/// - 0.26: Nicollian2007, §4.8.4 \[read\] (SiON).
/// - 0.5 and 0.7: the ends of "m = 0.5–0.7 for 1.5–2.5 nm SiO2" as quoted by
///   OConnor2005, §4.4 \[read\].
/// - 1: the limiting case, `assumed`.
pub const TRAP_EXPONENTS: [Parameter; 4] = [
    Parameter::new(
        0.26,
        "1",
        Source::Citation("doi:10.3990/1.9789036525633"),
        None,
    ),
    Parameter::new(0.5, "1", Source::Citation("doras.dcu.ie/18132"), None),
    Parameter::new(0.7, "1", Source::Citation("doras.dcu.ie/18132"), None),
    Parameter::new(1.0, "1", Source::Assumed, None),
];

/// A model relation `β_N = slope · n + intercept` between the slope of the
/// defect-count distribution and the layer count.
#[derive(Debug, Clone, PartialEq)]
pub struct ModelLine {
    /// `column` for the analytic limit `β = n`, or the rule's name for a
    /// line fitted to the sweep.
    pub model: String,
    /// The line.
    pub line: LineFit,
}

/// The model lines: the column limit (`β = n`, exact) and, per rule, the
/// least-squares line of simulated `β_N` against `n` at the largest side in
/// `results`, over the points with a fit and `n ≥ 2`.
#[must_use]
pub fn model_lines(results: &[PointResult]) -> Vec<ModelLine> {
    let mut out = vec![ModelLine {
        model: "column".to_string(),
        line: LineFit {
            slope: 1.0,
            intercept: 0.0,
            points: 0,
            x_min: 1.0,
            x_max: f64::INFINITY,
        },
    }];
    let Some(side) = results.iter().map(|r| r.point.side).max() else {
        return out;
    };
    for rule in NeighbourRule::ALL {
        let (xs, ys): (Vec<f64>, Vec<f64>) = results
            .iter()
            .filter(|r| r.point.rule == rule && r.point.side == side && r.point.layers >= 2)
            .filter_map(|r| r.fit.map(|f| (f64::from(r.point.layers), f.beta)))
            .unzip();
        if let Some(line) = line_fit(&xs, &ys) {
            out.push(ModelLine {
                model: format!("{rule:?}"),
                line,
            });
        }
    }
    out
}

/// One row of the `a0` table: a measured series, a model line and an `m`.
#[derive(Debug, Clone, PartialEq)]
pub struct A0Row {
    /// Measured series key.
    pub series: String,
    /// Least-squares line of measured `β_t` against thickness (nm).
    pub measured: LineFit,
    /// The model line.
    pub model: ModelLine,
    /// The exponent `m`.
    pub m: f64,
    /// `a0 = m · s_model / s_measured`, in nm: the cell size at which
    /// `β_t = m β_N(t_ox/a0)` has the measured slope.
    pub a0_nm: f64,
    /// Thickness (nm) at which the model's `β_t` reaches 0,
    /// `-c_model a0 / s_model`, to compare with the measured
    /// [`LineFit::x_intercept`].
    pub model_zero_nm: f64,
}

/// The `a0` table: every series in [`MEASURED_SERIES`] found in `measured`,
/// against every model line, for every `m` in [`TRAP_EXPONENTS`]. Nothing is
/// fitted to the measurement except the measured series' own line.
#[must_use]
pub fn a0_table(measured: &[MeasuredBeta], lines: &[ModelLine]) -> Vec<A0Row> {
    let mut out = Vec::new();
    for series in MEASURED_SERIES {
        let (xs, ys): (Vec<f64>, Vec<f64>) = measured
            .iter()
            .filter(|m| m.series == series)
            .map(|m| (m.thickness_nm, m.beta))
            .unzip();
        let Some(meas) = line_fit(&xs, &ys) else {
            continue;
        };
        for model in lines {
            for m in TRAP_EXPONENTS {
                let a0 = m.value() * model.line.slope / meas.slope;
                out.push(A0Row {
                    series: series.to_string(),
                    measured: meas,
                    model: model.clone(),
                    m: m.value(),
                    a0_nm: a0,
                    model_zero_nm: -model.line.intercept * a0 / model.line.slope,
                });
            }
        }
    }
    out
}

/// Header of the `a0` CSV.
pub const A0_CSV_HEADER: &str = "series,points,t_min_nm,t_max_nm,meas_slope_per_nm,meas_intercept,\
meas_zero_nm,model,model_slope,model_intercept,m,a0_nm,model_zero_nm";

/// Writes the `a0` CSV: [`A0_CSV_HEADER`], then one row per [`A0Row`].
///
/// # Errors
///
/// An I/O error.
pub fn write_a0_csv<W: Write>(rows: &[A0Row], mut out: W) -> io::Result<()> {
    writeln!(out, "{A0_CSV_HEADER}")?;
    for r in rows {
        writeln!(
            out,
            "{},{},{:.2},{:.2},{:.4},{:.4},{:.4},{},{:.4},{:.4},{:.2},{:.4},{:.4}",
            r.series,
            r.measured.points,
            r.measured.x_min,
            r.measured.x_max,
            r.measured.slope,
            r.measured.intercept,
            r.measured.x_intercept(),
            r.model.model,
            r.model.line.slope,
            r.model.line.intercept,
            r.m,
            r.a0_nm,
            r.model_zero_nm,
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{at_least_counts, line_fit, parse_measured, ColumnModel, ValidationError};

    /// `C(a, b)` as f64 by the product formula (small arguments only).
    fn binom(a: u32, b: u32) -> f64 {
        if b > a {
            return 0.0;
        }
        (0..b).fold(1.0, |acc, i| acc * f64::from(a - i) / f64::from(i + 1))
    }

    #[test]
    fn one_layer_breaks_down_at_the_first_defect() {
        let col = ColumnModel::new(25, 1).unwrap();
        assert_eq!(col.survival(0).unwrap(), 1.0);
        for k in 1..=25 {
            assert_eq!(col.survival(k).unwrap(), 0.0);
        }
    }

    #[test]
    fn fewer_defects_than_layers_never_break_down() {
        for n in 2..=10 {
            let col = ColumnModel::new(9, n).unwrap();
            for k in 0..n {
                assert_eq!(col.survival(k).unwrap(), 1.0);
            }
        }
    }

    #[test]
    fn single_column_is_full_only_when_every_cell_is() {
        // M = 1: S = 1 - [k >= n] C(K-n, k-n)/C(K, k), and K = n.
        for n in 1..=12 {
            let col = ColumnModel::new(1, n).unwrap();
            for k in 0..=n {
                let full = if k >= n {
                    binom(n - n, k - n) / binom(n, k)
                } else {
                    0.0
                };
                assert_eq!(col.survival(k).unwrap(), 1.0 - full, "n {n} k {k}");
            }
        }
    }

    #[test]
    fn two_columns_match_direct_counting() {
        // M = 2: S = 1 - [2 C(2n - n, k - n) - C(0, k - 2n)] / C(2n, k).
        for n in 2..=8 {
            let col = ColumnModel::new(2, n).unwrap();
            for k in 0..=2 * n {
                let one = if k >= n { binom(n, k - n) } else { 0.0 };
                let both = if k == 2 * n { 1.0 } else { 0.0 };
                let expect = 1.0 - (2.0 * one - both) / binom(2 * n, k);
                let got = col.survival(k).unwrap();
                assert!((got - expect).abs() < 1e-14, "n {n} k {k}: {got} {expect}");
            }
        }
    }

    #[test]
    fn binomial_mixture_gives_the_bernoulli_survival_exactly() {
        // S_p(p) = Σ_k C(K,k) p^k (1-p)^(K-k) S(k) = (1 - p^n)^M.
        for (m, n) in [(4, 2), (9, 3), (6, 4), (16, 2)] {
            let col = ColumnModel::new(m, n).unwrap();
            let total = col.cells();
            for p in [0.05_f64, 0.2, 0.5, 0.8] {
                let mix: f64 = (0..=total)
                    .map(|k| {
                        binom(total, k)
                            * p.powi(i32::try_from(k).unwrap())
                            * (1.0 - p).powi(i32::try_from(total - k).unwrap())
                            * col.survival(k).unwrap()
                    })
                    .sum();
                let exact = col.survival_limit(p);
                assert!(
                    (mix - exact).abs() < 1e-12,
                    "M {m} n {n} p {p}: {mix} {exact}"
                );
            }
        }
    }

    #[test]
    fn large_m_approaches_the_limit() {
        // At fixed p the gap to (1 - p^n)^M shrinks as M grows.
        let n = 3;
        let mut previous = f64::INFINITY;
        for side in [8_u32, 32, 128, 512] {
            let col = ColumnModel::new(side * side, n).unwrap();
            // p at which the limit is 1/2.
            let p = (std::f64::consts::LN_2 / f64::from(col.columns())).powf(1.0 / 3.0);
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let k = (p * f64::from(col.cells())).round() as u32;
            let pk = f64::from(k) / f64::from(col.cells());
            let gap = (col.survival(k).unwrap() - col.survival_limit(pk)).abs();
            assert!(gap < previous, "side {side}: gap {gap} >= {previous}");
            previous = gap;
        }
        assert!(previous < 2e-3, "{previous}");
    }

    #[test]
    fn survival_is_monotone_and_quantiles_bracket() {
        let col = ColumnModel::new(64, 5).unwrap();
        let mut last = 1.0;
        for k in 0..=200 {
            let s = col.survival(k).unwrap();
            assert!(s <= last + 1e-15, "k {k}");
            last = s;
        }
        for f in [0.1, 0.5, 1.0 - (-1.0_f64).exp(), 0.9] {
            let q = col.quantile(f).unwrap();
            assert!(col.survival(q).unwrap() <= 1.0 - f);
            assert!(col.survival(q - 1).unwrap() > 1.0 - f);
        }
    }

    #[test]
    fn cancellation_is_refused_not_returned() {
        // Far in the tail S ~ exp(-M p^n) with M p^n in the hundreds.
        let col = ColumnModel::new(4096, 2).unwrap();
        assert!(matches!(
            col.survival(4000),
            Err(ValidationError::Cancellation { .. })
        ));
        assert!(col.survival(8193).is_err());
    }

    #[test]
    fn limit_parameters() {
        let col = ColumnModel::new(4096, 4).unwrap();
        assert_eq!(col.slope(), 4.0);
        assert!((col.scale_fraction() - 0.125).abs() < 1e-15);
        assert!(col.survival_limit(1.5).is_nan());
        assert!(ColumnModel::new(0, 3).is_err());
        assert!(ColumnModel::new(3, 0).is_err());
    }

    #[test]
    fn minimal_path_counts() {
        use super::{minimal_path_scale_fraction, minimal_paths_per_cell};
        use crate::lattice::NeighbourRule;
        assert_eq!(minimal_paths_per_cell(NeighbourRule::Face, 7), 1.0);
        assert_eq!(minimal_paths_per_cell(NeighbourRule::FaceEdge, 3), 25.0);
        assert_eq!(
            minimal_paths_per_cell(NeighbourRule::FaceEdgeCorner, 1),
            1.0
        );
        let col = ColumnModel::new(100, 4).unwrap();
        assert!(
            (minimal_path_scale_fraction(NeighbourRule::Face, 100, 4) - col.scale_fraction()).abs()
                < 1e-15
        );
    }

    #[test]
    fn counts_of_distinct_values() {
        assert_eq!(
            at_least_counts(&[1, 1, 2, 5, 5, 5]),
            vec![(1, 6), (2, 4), (5, 3)]
        );
    }

    #[test]
    fn line_fit_recovers_a_line() {
        let xs = [1.0, 2.0, 3.0, 4.0];
        let ys: Vec<f64> = xs.iter().map(|x| 2.0 * x - 1.0).collect();
        let f = line_fit(&xs, &ys).unwrap();
        assert!((f.slope - 2.0).abs() < 1e-14);
        assert!((f.intercept + 1.0).abs() < 1e-14);
        assert!((f.x_intercept() - 0.5).abs() < 1e-14);
        assert!(line_fit(&[1.0], &[1.0]).is_none());
        assert!(line_fit(&[1.0, 1.0], &[1.0, 2.0]).is_none());
    }

    #[test]
    fn parses_provenance_rows() {
        let md = "\
| β(t_ox) Wu2002, t_ox = 1.18 nm (n-FET) | 0.91 | 1 | x |
| β(t_ox) Nicollian2007, EOT = 9.9 Å (SiON) | 1.11 | 1 | x |
| β range OConnor2005, SiON | 1.5–2.4 | 1 | x |
| β(t_ox) OConnor2005, EOT = 1.11 nm (cap) | 1.93 | 1 | x |
| β(t_ox) Bad, t_ox = x nm | 1 | 1 | x |";
        let rows = parse_measured(md);
        assert_eq!(rows.len(), 3);
        assert_eq!(rows[0].series, "Wu2002");
        assert!((rows[0].thickness_nm - 1.18).abs() < 1e-15);
        assert!((rows[1].thickness_nm - 0.99).abs() < 1e-15);
        assert_eq!(rows[2].series, "OConnor2005");
        assert!((rows[2].beta - 1.93).abs() < 1e-15);
    }
}

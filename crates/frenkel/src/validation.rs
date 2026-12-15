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
//! Degraeve et al. 1998 (IEEE Trans. Electron Devices 45, 904,
//! **\[unchecked\]**), to Stathis 1999 (J. Appl. Phys. 86, 5757) and to
//! Suñé 2001 (IEEE Electron Device Lett. 22, 296, doi:10.1109/55.924847);
//! the last two are **\[read\]** (#702). Suñé 2001 builds the same column
//! event (Sec. II, pp. 296–297: Eqs. (3)–(5), and Eq. (9), `β = α t_ox/a0`).
//! The derivation below was made without it, and no formula and no neighbour
//! rule here is attributed to any of the three. The paper's own equations
//! are a reference in the comparison below (issue #768).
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
//! # Comparison with Suñé 2001 (issue #768)
//!
//! Suñé 2001's model is the column model with independent cells: Eq. (3)
//! `1 - (1 - F^n)^M`, Eq. (4) its Weibit and Eq. (5) the Poisson form
//! `W = ln M + n ln F` \[read\], with `n = t_ox/a0` and `M = A/a0²` (Eq. (6)).
//! With `F = (Q/Q0)^α` (Eq. (7)) the slope in the injected charge is Eq. (9),
//! `β = α n`. The fitted values of its Fig. 2 are [`SUNE_2001_SETS`] and
//! [`SUNE_2001_T_INT`].
//!
//! The sweep and column model share the same lattice geometry.
//! [`slope_rows`] maps each point to the oxide `t_ox = n a0`, `A = M a0²`
//! of each fitted set and compares the simulated slope on the charge axis,
//! `α β_N`, with Eq. (9).
//! [`weibit_rows`] compares the empirical Weibit of the breakdown fraction
//! at three percentiles with three column references: Eq. (5)
//! ([`ColumnModel::weibit_poisson`]), Eqs. (3)–(4)
//! ([`ColumnModel::weibit_independent`]) and the exact fixed-count `S(k)`,
//! which is the sweep's own ensemble. The results are in
//! `docs/validation/percolation.md`, section 11.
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

use crate::lattice::{Lattice, LatticeError, NeighbourRule};
pub use crate::numerics::linear::{line_fit, LineFit};
use crate::parameter::{Parameter, Source};
use crate::percolation::{self, DefectOrder, PercolationError};
use crate::stats::weibull::{self, Interval, Weibull, WeibullFit};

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
pub const SWEEP_A0: Parameter = Parameter::assumed(1.0e-9, "m");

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

    /// The Weibit of the Poisson approximation `1 - exp(-M p^n)` at defect
    /// fraction `p`: Suñé 2001 Eq. (5), `W = ln M + n ln p` \[read\], a
    /// straight line of slope `n` in `ln p` through `W = 0` at
    /// [`ColumnModel::scale_fraction`]. `NaN` for `p` outside `(0, 1]`.
    #[must_use]
    pub fn weibit_poisson(&self, p: f64) -> f64 {
        if !(0.0..=1.0).contains(&p) || p == 0.0 {
            return f64::NAN;
        }
        f64::from(self.columns).ln() + f64::from(self.layers) * p.ln()
    }

    /// The defect fraction at Weibit `w` under Eq. (5),
    /// `exp((w - ln M)/n)`, the inverse of [`ColumnModel::weibit_poisson`].
    #[must_use]
    pub fn quantile_fraction_poisson(&self, w: f64) -> f64 {
        ((w - f64::from(self.columns).ln()) / f64::from(self.layers)).exp()
    }

    /// The Weibit of the independent-cell survival `(1 - p^n)^M` at
    /// defect fraction `p`: Suñé 2001 Eqs. (3)-(4), `W = ln(-M ln(1 - p^n))`
    /// \[read\], exact when every cell is defective independently with
    /// probability `p` ([`ColumnModel::survival_limit`]). `NaN` for `p`
    /// outside `(0, 1]`; `+inf` at `p = 1`, where every column is full.
    #[must_use]
    pub fn weibit_independent(&self, p: f64) -> f64 {
        if !(0.0..=1.0).contains(&p) || p == 0.0 {
            return f64::NAN;
        }
        let log_m = f64::from(self.columns).ln();
        let log_pn = f64::from(self.layers) * p.ln();
        if log_pn < f64::EPSILON.ln() {
            // Below machine epsilon, -ln(1 - p^n) agrees with p^n to
            // working precision. Keep its logarithm even if p^n underflows.
            return log_m + log_pn;
        }
        let log_one_minus_pn = if log_pn < -std::f64::consts::LN_2 {
            (-log_pn.exp()).ln_1p()
        } else {
            (-log_pn.exp_m1()).ln()
        };
        log_m + (-log_one_minus_pn).ln()
    }

    /// The defect fraction at Weibit `w` under Eqs. (3)-(4),
    /// `(1 - exp(-exp(w)/M))^(1/n)`, the inverse of
    /// [`ColumnModel::weibit_independent`].
    #[must_use]
    pub fn quantile_fraction_independent(&self, w: f64) -> f64 {
        let log_hazard = w - f64::from(self.columns).ln();
        let log_pn = if log_hazard < f64::EPSILON.ln() {
            // For a tiny hazard h, 1 - exp(-h) agrees with h to working precision.
            log_hazard
        } else {
            (-(-log_hazard.exp()).exp_m1()).ln()
        };
        (log_pn / f64::from(self.layers)).exp()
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
            Parameter::assumed(side * side, "m^2"),
            Parameter::assumed(f64::from(self.layers) * a0, "m"),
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
    /// The simulated breakdown counts `k_sim`, ascending: the empirical
    /// distribution the Weibit comparisons read ([`weibit_rows`]).
    pub k_sorted: Vec<u32>,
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
    let col: Vec<u32> = crate::rng::run_samples(0, u64::from(samples), |s| {
        column_breakdown(&lattice, seed, s)
    })
    .expect("samples fits u32");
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
        k_sorted: sim_sorted,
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

/// [`fixed`], empty when the value is not finite.
fn fin(x: f64) -> String {
    if x.is_finite() {
        fixed(x)
    } else {
        String::new()
    }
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
    Parameter::assumed(1.0, "1"),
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

/// Citation key of J. Suñé, "New physics-based analytic approach to the
/// thin-oxide breakdown statistics", IEEE Electron Device Lett. 22(6),
/// 296–298 (2001) \[read\] (#702): the source of every value in
/// [`SUNE_2001_SETS`] and of [`SUNE_2001_T_INT`] (Sec. II, pp. 296–297,
/// and Fig. 2).
pub const SUNE_2001: &str = "doi:10.1109/55.924847";

/// The Weibit of a survival `S`: `W = ln(-ln S)`, the vertical axis of a
/// Weibull plot (`ln(-ln(1 - F))` of a failure probability `F`). `NaN` for
/// `S` outside `(0, 1)`, where no finite Weibit exists.
///
/// ```
/// use frenkel::validation::weibit;
/// assert!((weibit((-1.0_f64).exp()) - 0.0).abs() < 1e-12);
/// assert!(weibit(0.0).is_nan());
/// ```
#[must_use]
pub fn weibit(survival: f64) -> f64 {
    if !(0.0..=1.0).contains(&survival) || survival == 0.0 || survival == 1.0 {
        return f64::NAN;
    }
    (-survival.ln()).ln()
}

/// The survival of a Weibit `W`, `S = exp(-exp W)`: the inverse of
/// [`weibit`].
#[must_use]
pub fn weibit_survival(w: f64) -> f64 {
    (-w.exp()).exp()
}

/// A cell size and a cell-level exponent as fitted by Suñé 2001 (Fig. 2,
/// p. 297) to the measured Weibull slopes of Wu, Stathis and Han 2000.
///
/// In Eq. (9), `β = α t_ox/a0`, the two sets of [`SUNE_2001_SETS`] are one
/// line in `t_ox`. They differ in the lattice a physical oxide maps to:
/// `n = t_ox/a0` layers of cells of edge `a0`, so the smaller cell gives
/// twice the layers and four times the columns.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FittedCell {
    /// The set's name in the CSV output.
    pub label: &'static str,
    /// The lattice constant `a0`, the edge of a cubic cell.
    pub a0: Parameter,
    /// The exponent `α` of the cell failure law `F = (Q/Q0)^α` (Eq. (7)).
    pub alpha: Parameter,
}

/// Suñé 2001's two fitted sets (Fig. 2, p. 297): `a0 = 2.34 nm` at `α = 1`
/// and `a0 = 1.17 nm` at `α = 0.5`. Reference values of the M1 comparison
/// (#768); neither is adopted as frenkel's `a0`. Rows in
/// `docs/data-provenance.md`.
pub const SUNE_2001_SETS: [FittedCell; 2] = [
    FittedCell {
        label: "a0_2.34nm_alpha_1",
        a0: Parameter::new(2.34e-9, "m", Source::Citation(SUNE_2001), None),
        alpha: Parameter::new(1.0, "1", Source::Citation(SUNE_2001), None),
    },
    FittedCell {
        label: "a0_1.17nm_alpha_0.5",
        a0: Parameter::new(1.17e-9, "m", Source::Citation(SUNE_2001), None),
        alpha: Parameter::new(0.5, "1", Source::Citation(SUNE_2001), None),
    },
];

/// The interfacial thickness `t_int` of Suñé 2001's Fig. 2 fit (p. 297):
/// the measured slopes follow `β = α (t_ox + t_int)/a0`, so an oxide behaves
/// as if it were thicker than `t_ox` by `t_int`. A lattice of `n` layers is
/// the Fig. 2 oxide `n a0 - t_int` thick.
pub const SUNE_2001_T_INT: Parameter =
    Parameter::new(1.23e-9, "m", Source::Citation(SUNE_2001), None);

impl FittedCell {
    /// Eq. (9) at thickness `t_ox` (m): `α t_ox/a0`.
    #[must_use]
    pub fn slope_eq9(&self, t_ox: f64) -> f64 {
        self.alpha.value() * t_ox / self.a0.value()
    }

    /// The measured line of Fig. 2 at thickness `t_ox` (m):
    /// `α (t_ox + t_int)/a0`.
    #[must_use]
    pub fn slope_fig2(&self, t_ox: f64) -> f64 {
        self.alpha.value() * (t_ox + SUNE_2001_T_INT.value()) / self.a0.value()
    }

    /// The oxide with `layers` cells per column under Eq. (6), `n a0`.
    #[must_use]
    pub fn thickness_eq9(&self, layers: u32) -> f64 {
        f64::from(layers) * self.a0.value()
    }

    /// The oxide with `layers` effective cells per column under Fig. 2,
    /// `n a0 - t_int`.
    #[must_use]
    pub fn thickness_fig2(&self, layers: u32) -> f64 {
        f64::from(layers) * self.a0.value() - SUNE_2001_T_INT.value()
    }

    /// The area of `columns` cells, `M a0²`.
    #[must_use]
    pub fn area(&self, columns: u32) -> f64 {
        f64::from(columns) * self.a0.value().powi(2)
    }
}

/// One fitted set's reading of one sweep point on the charge axis of Suñé
/// 2001. M1 has no charge axis: a breakdown at defect fraction `p = k/K`
/// is one at `Q ∝ p^(1/α)` (Eq. (7)), so the simulated Weibull slope
/// against `ln Q` is `α` times the slope [`PointResult::fit`] gives against
/// `ln k`.
#[derive(Debug, Clone, PartialEq)]
pub struct SlopeRow {
    /// The fitted set.
    pub set: FittedCell,
    /// The sweep point.
    pub point: SweepPoint,
    /// Samples run.
    pub samples: u32,
    /// Thickness under Eq. (6), `t_ox = n a0` (m).
    pub thickness_eq9: f64,
    /// Thickness under Fig. 2, `t_ox = n a0 - t_int` (m).
    pub thickness_fig2: f64,
    /// Area `A = M a0²` (m²).
    pub area: f64,
    /// The simulated slope against `ln Q`, `α β_N`; `None` without a fit.
    pub beta_sim: Option<f64>,
    /// `α` times the secant slope of the empirical Weibit through its 10 %
    /// and 90 % points ([`weibit_secant_slope`]); the slope a Weibull plot
    /// of the samples shows, against the fitted [`SlopeRow::beta_sim`].
    /// `None` when the two quantiles coincide or either Weibit is undefined.
    pub beta_secant: Option<f64>,
    /// 95 % bounds of [`SlopeRow::beta_sim`].
    pub beta_bounds: Option<Interval>,
    /// Eq. (9) at [`SlopeRow::thickness_eq9`]: `α n`.
    pub beta_eq9: f64,
    /// The Fig. 2 line at [`SlopeRow::thickness_eq9`]: `α (n + t_int/a0)`.
    pub beta_fig2: f64,
}

impl SlopeRow {
    /// The 95 % bounds of the simulated slope contain Eq. (9). `None`
    /// without a fit.
    #[must_use]
    pub fn agrees_eq9(&self) -> Option<bool> {
        self.beta_bounds.map(|b| b.contains(self.beta_eq9))
    }

    /// The 95 % bounds of the simulated slope contain the Fig. 2 line at
    /// `t_ox = n a0`. `None` without a fit.
    #[must_use]
    pub fn agrees_fig2(&self) -> Option<bool> {
        self.beta_bounds.map(|b| b.contains(self.beta_fig2))
    }
}

/// [`SlopeRow`]s of one point, one per set of [`SUNE_2001_SETS`], in order.
/// An error of [`weibit_rows`] leaves [`SlopeRow::beta_secant`] `None`.
#[must_use]
pub fn slope_rows(r: &PointResult) -> Vec<SlopeRow> {
    let secant = weibit_rows(r)
        .ok()
        .and_then(|rows| weibit_secant_slope(&rows));
    SUNE_2001_SETS
        .iter()
        .map(|&set| {
            let alpha = set.alpha.value();
            let t_ox = set.thickness_eq9(r.point.layers);
            SlopeRow {
                set,
                point: r.point,
                samples: r.samples,
                thickness_eq9: t_ox,
                thickness_fig2: set.thickness_fig2(r.point.layers),
                area: set.area(r.column.columns()),
                beta_sim: r.fit.map(|f| alpha * f.beta),
                beta_secant: secant.map(|b| alpha * b),
                beta_bounds: r.fit.map(|f| Interval {
                    lower: alpha * f.beta_bounds.lower,
                    upper: alpha * f.beta_bounds.upper,
                }),
                beta_eq9: set.slope_eq9(t_ox),
                beta_fig2: set.slope_fig2(t_ox),
            }
        })
        .collect()
}

/// Header of the Suñé 2001 slope CSV, one column per [`write_sune_slope_csv`]
/// field.
pub const SUNE_SLOPE_CSV_HEADER: &str = "set,rule,side,columns,layers,samples,a0_nm,alpha,\
t_ox_eq9_nm,t_ox_fig2_nm,area_cm2,beta_sim,beta_secant,beta_lo,beta_hi,beta_eq9,beta_fig2,eq9_ok,\
fig2_ok";

/// Writes the Suñé 2001 slope CSV: [`SUNE_SLOPE_CSV_HEADER`], then one row
/// per [`SlopeRow`].
///
/// # Errors
///
/// An I/O error.
pub fn write_sune_slope_csv<W: Write>(rows: &[SlopeRow], mut out: W) -> io::Result<()> {
    writeln!(out, "{SUNE_SLOPE_CSV_HEADER}")?;
    for r in rows {
        writeln!(
            out,
            "{},{:?},{},{},{},{},{:.4},{:.2},{:.4},{:.4},{:.4e},{},{},{},{},{:.4},{:.4},{},{}",
            r.set.label,
            r.point.rule,
            r.point.side,
            r.point.side * r.point.side,
            r.point.layers,
            r.samples,
            r.set.a0.value() * 1.0e9,
            r.set.alpha.value(),
            r.thickness_eq9 * 1.0e9,
            r.thickness_fig2 * 1.0e9,
            r.area * 1.0e4,
            opt(r.beta_sim, fixed),
            opt(r.beta_secant, fixed),
            opt(r.beta_bounds.map(|b| b.lower), fixed),
            opt(r.beta_bounds.map(|b| b.upper), fixed),
            r.beta_eq9,
            r.beta_fig2,
            r.agrees_eq9().map_or_else(String::new, |b| b.to_string()),
            r.agrees_fig2().map_or_else(String::new, |b| b.to_string()),
        )?;
    }
    Ok(())
}

/// Percentiles at which the Weibit is compared with the column references:
/// 10 %, `1 - 1/e` (to the last bit, as [`PointResult::column_quantiles`] has
/// it) and 90 %.
pub const SUNE_PERCENTILES: [f64; 3] = [0.1, 0.632_120_558_828_557_7, 0.9];

/// A column-model reference for the Weibit of the simulated breakdown
/// fraction, from the paper's approximation to the sweep's own ensemble.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ColumnReference {
    /// Suñé 2001 Eq. (5): the Poisson approximation `1 - exp(-M p^n)` to
    /// Eq. (3), whose Weibit is `ln M + n ln p`.
    Poisson,
    /// Suñé 2001 Eqs. (3)-(4): independent cells, `1 - (1 - p^n)^M`.
    Independent,
    /// The exact fixed-count survival [`ColumnModel::survival`] `S(k)`: the
    /// sweep's ensemble, with exactly `k` defects.
    FixedCount,
}

impl ColumnReference {
    /// The references, in the order [`WeibitRow`] indexes them.
    pub const ALL: [Self; 3] = [Self::Poisson, Self::Independent, Self::FixedCount];

    /// Position in [`ColumnReference::ALL`].
    #[must_use]
    pub const fn index(self) -> usize {
        match self {
            Self::Poisson => 0,
            Self::Independent => 1,
            Self::FixedCount => 2,
        }
    }

    /// The reference's tag in the CSV output.
    #[must_use]
    pub const fn tag(self) -> &'static str {
        match self {
            Self::Poisson => "eq5",
            Self::Independent => "eq3",
            Self::FixedCount => "col",
        }
    }
}

/// The Weibit of one sweep point at one percentile of [`SUNE_PERCENTILES`],
/// against the three column references.
///
/// Each row is anchored at the **empirical** quantile `k̂`, the smallest
/// defect count at which the survival of the simulated counts is at most
/// `1 - f`. The empirical Weibit uses the observed survival at `k̂`, which
/// can differ from the nominal survival `1 - f` because counts are discrete.
/// Each reference is evaluated at the same `k̂`: its survival is compared
/// with the empirical one under the two-sided DKW threshold, and its Weibit
/// with the empirical one.
#[derive(Debug, Clone, PartialEq)]
pub struct WeibitRow {
    /// The sweep point.
    pub point: SweepPoint,
    /// Samples run.
    pub samples: u32,
    /// The percentile `f`.
    pub percentile: f64,
    /// `W_f = ln(-ln(1 - f))`: the Weibit of the percentile itself.
    pub weibit: f64,
    /// The model behind the references.
    pub column: ColumnModel,
    /// The empirical quantile: the smallest `k` with `S_emp(k) <= 1 - f`.
    pub k_empirical: u32,
    /// The empirical survival at `k̂`.
    pub survival_empirical: f64,
    /// Each reference's survival at `k̂`, in [`ColumnReference::ALL`] order.
    pub survival: [f64; 3],
    /// Every simulated count is equal: the empirical Weibit is undefined.
    pub degenerate: bool,
}

impl WeibitRow {
    /// Two-sided DKW threshold at [`CHECK_ALPHA`] for this sample size.
    #[must_use]
    pub fn dkw_two_sided(&self) -> f64 {
        ((2.0 / CHECK_ALPHA).ln() / (2.0 * f64::from(self.samples))).sqrt()
    }

    /// The reference's Weibit at `k̂`. The analytic references are evaluated
    /// directly in Weibit space. The fixed-count reference gives `NaN` when
    /// its survival is 0 or 1.
    #[must_use]
    pub fn reference_weibit(&self, reference: ColumnReference) -> f64 {
        let p = f64::from(self.k_empirical) / f64::from(self.column.cells());
        match reference {
            ColumnReference::Poisson => self.column.weibit_poisson(p),
            ColumnReference::Independent => self.column.weibit_independent(p),
            ColumnReference::FixedCount => weibit(self.survival[reference.index()]),
        }
    }

    /// The empirical Weibit at `k̂`; `None` when the empirical survival there
    /// is 0 or 1, or the point is degenerate.
    #[must_use]
    pub fn empirical_weibit(&self) -> Option<f64> {
        if self.degenerate {
            return None;
        }
        let w = weibit(self.survival_empirical);
        (!w.is_nan()).then_some(w)
    }

    /// Empirical minus reference Weibit at `k̂`; `None` when either is
    /// undefined.
    #[must_use]
    pub fn delta_weibit(&self, reference: ColumnReference) -> Option<f64> {
        let d = self.empirical_weibit()? - self.reference_weibit(reference);
        d.is_finite().then_some(d)
    }

    /// Reference minus empirical survival at `k̂`.
    #[must_use]
    pub fn delta_survival(&self, reference: ColumnReference) -> f64 {
        self.survival[reference.index()] - self.survival_empirical
    }

    /// The reference's survival at `k̂` is within the two-sided DKW threshold
    /// of the empirical survival. `None` when the point is degenerate.
    #[must_use]
    pub fn agrees(&self, reference: ColumnReference) -> Option<bool> {
        if self.degenerate {
            return None;
        }
        Some(self.delta_survival(reference).abs() <= self.dkw_two_sided())
    }

    /// The Weibit shift of the Poisson approximation at this percentile,
    /// `W_3(p) - W_5(p)` at the Eq. (5) quantile fraction `p`:
    /// `ln(-ln(1 - x)/x)` with `x = e^(W_f)/M`. It depends on `M` only.
    #[must_use]
    pub fn poisson_shift(&self) -> f64 {
        let p = self.column.quantile_fraction_poisson(self.weibit);
        self.column.weibit_independent(p) - self.column.weibit_poisson(p)
    }

    /// The Weibit shift of the sweep's fixed defect count at this percentile:
    /// the Weibit of the exact `S(k)` minus that of the independent-cell
    /// survival, both at the exact column quantile `k`. `NaN` where `S(k)`
    /// is 0, as at one layer.
    ///
    /// # Errors
    ///
    /// Any error of [`ColumnModel::quantile`].
    pub fn fixed_count_shift(&self) -> Result<f64, ValidationError> {
        let k = self.column.quantile(self.percentile)?;
        Ok(weibit(self.column.survival(k)?)
            - self
                .column
                .weibit_independent(f64::from(k) / f64::from(self.column.cells())))
    }
}

/// [`WeibitRow`]s of one point, one per percentile of [`SUNE_PERCENTILES`].
///
/// # Errors
///
/// [`ValidationError::InvalidArgument`] for an empty [`PointResult::k_sorted`].
pub fn weibit_rows(r: &PointResult) -> Result<Vec<WeibitRow>, ValidationError> {
    let Some(&last) = r.k_sorted.last() else {
        return Err(ValidationError::InvalidArgument("no samples"));
    };
    let cells = f64::from(r.column.cells());
    let samples = f64::from(r.samples);
    let degenerate = r.k_sorted[0] == last;
    let mut rows = Vec::with_capacity(SUNE_PERCENTILES.len());
    for &f in &SUNE_PERCENTILES {
        let w = weibit(1.0 - f);
        // The smallest m with m/N >= f: its order statistic is the smallest
        // k with #{k_i <= k} >= f N, that is S_emp(k) <= 1 - f.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let mut m = (f * samples).ceil() as usize;
        #[allow(clippy::cast_precision_loss)]
        let ratio = |m: usize| m as f64 / samples;
        while m > 1 && ratio(m - 1) >= f {
            m -= 1;
        }
        while ratio(m) < f {
            m += 1;
        }
        let k_empirical = r.k_sorted[m - 1];
        let fraction = f64::from(k_empirical) / cells;
        let survival = [
            weibit_survival(r.column.weibit_poisson(fraction)),
            r.column.survival_limit(fraction),
            r.column.survival(k_empirical)?,
        ];
        // S_emp(k) = P(k_sim > k) = #{k_i > k} / N.
        let at_most = r.k_sorted.partition_point(|&x| x <= k_empirical);
        #[allow(clippy::cast_precision_loss)]
        let survival_empirical = (r.k_sorted.len() - at_most) as f64 / samples;
        rows.push(WeibitRow {
            point: r.point,
            samples: r.samples,
            percentile: f,
            weibit: w,
            column: r.column,
            k_empirical,
            survival_empirical,
            survival,
            degenerate,
        });
    }
    Ok(rows)
}

/// The secant Weibull slope of one point through its empirical 10 % and
/// 90 % points: `ΔW / Δ ln p̂`, with `p̂ = k̂/K` ([`WeibitRow::k_empirical`]).
/// Uses the observed Weibits at the two counts. `None` without both rows,
/// when the two quantiles coincide or either observed Weibit is undefined.
#[must_use]
pub fn weibit_secant_slope(rows: &[WeibitRow]) -> Option<f64> {
    let at = |f: f64| rows.iter().find(|r| r.percentile == f);
    let (first, last) = (at(SUNE_PERCENTILES[0])?, at(SUNE_PERCENTILES[2])?);
    let (k0, k1) = (first.k_empirical, last.k_empirical);
    let delta_weibit = last.empirical_weibit()? - first.empirical_weibit()?;
    (k0 > 0 && k0 < k1).then(|| delta_weibit / (f64::from(k1) / f64::from(k0)).ln())
}

/// Header of the Suñé 2001 Weibit CSV, one column per [`write_sune_weibit_csv`]
/// field. `weibit` is the nominal percentile Weibit, `k_emp` is the empirical
/// quantile, and `S_emp` is the empirical survival there. For each reference
/// (`eq5`, `eq3`, `col`) follow its survival at
/// `k_emp`, the excess `dS` of that over the empirical survival, the excess
/// `dW` of the empirical Weibit over the reference's and the DKW decision.
pub const SUNE_WEIBIT_CSV_HEADER: &str = "rule,side,columns,layers,samples,percentile,weibit,\
degenerate,k_emp,S_emp,S_eq5,dS_eq5,W_eq5,dW_eq5,eq5_ok,S_eq3,dS_eq3,W_eq3,dW_eq3,eq3_ok,\
S_col,dS_col,W_col,dW_col,col_ok,poisson_dW,fixed_dW,dkw_two_sided";

/// Writes the Suñé 2001 Weibit CSV: [`SUNE_WEIBIT_CSV_HEADER`], then one row
/// per [`WeibitRow`].
///
/// # Errors
///
/// An I/O error, or an error of [`WeibitRow::fixed_count_shift`] (reported as
/// [`io::ErrorKind::InvalidData`]).
pub fn write_sune_weibit_csv<W: Write>(rows: &[WeibitRow], mut out: W) -> io::Result<()> {
    writeln!(out, "{SUNE_WEIBIT_CSV_HEADER}")?;
    for r in rows {
        let f = |reference: ColumnReference| {
            let w_ref = r.reference_weibit(reference);
            format!(
                "{:.4},{},{},{},{}",
                r.survival[reference.index()],
                fin(r.delta_survival(reference)),
                fin(w_ref),
                opt(r.delta_weibit(reference), fixed),
                r.agrees(reference)
                    .map_or_else(String::new, |b| b.to_string()),
            )
        };
        writeln!(
            out,
            "{:?},{},{},{},{},{:.4},{:.4},{},{},{:.4},{},{},{},{},{},{}",
            r.point.rule,
            r.point.side,
            r.point.side * r.point.side,
            r.point.layers,
            r.samples,
            r.percentile,
            r.weibit,
            r.degenerate,
            r.k_empirical,
            r.survival_empirical,
            f(ColumnReference::Poisson),
            f(ColumnReference::Independent),
            f(ColumnReference::FixedCount),
            fin(r.poisson_shift()),
            fin(r
                .fixed_count_shift()
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?),
            fin(r.dkw_two_sided()),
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

    #[test]
    fn weibit_round_trips_through_the_survival() {
        use super::{weibit, weibit_survival};
        assert!((weibit_survival(0.0) - (-1.0_f64).exp()).abs() < 1e-15);
        for w in [-3.0_f64, -1.0, 0.0, 0.5, 2.0] {
            assert!((weibit(weibit_survival(w)) - w).abs() < 1e-12, "{w}");
        }
        assert!(weibit(0.0).is_nan());
        assert!(weibit(1.0).is_nan());
        assert!(weibit(1.5).is_nan());
    }

    #[test]
    fn eq5_weibit_has_slope_n_and_intercept_ln_m() {
        let col = ColumnModel::new(4096, 4).unwrap();
        for p in [0.05_f64, 0.1, 0.2] {
            let d = 1e-6;
            let slope =
                (col.weibit_poisson(p * (1.0 + d)) - col.weibit_poisson(p)) / (1.0 + d).ln();
            assert!((slope - 4.0).abs() < 1e-6, "slope {slope}");
            assert!((col.weibit_poisson(p) - (4096.0_f64.ln() + 4.0 * p.ln())).abs() < 1e-12);
            assert!(
                (col.quantile_fraction_poisson(col.weibit_poisson(p)) - p).abs() < 1e-12,
                "inverse at {p}"
            );
        }
        assert!((col.weibit_poisson(col.scale_fraction())).abs() < 1e-12);
        assert!((col.quantile_fraction_poisson(0.0) - col.scale_fraction()).abs() < 1e-12);
        assert!(col.weibit_poisson(0.0).is_nan());
        assert!(col.weibit_poisson(1.5).is_nan());
    }

    #[test]
    fn eq3_independent_cells_reduce_to_eq5_as_m_grows() {
        // W_3 - W_5 = ln(-ln(1 - x)/x) with x = p^n; at the Eq. (5) 63.2 %
        // point x = 1/M.
        let mut previous = f64::INFINITY;
        for m in [16_u32, 256, 4096] {
            let col = ColumnModel::new(m, 3).unwrap();
            let p = col.scale_fraction();
            let shift = col.weibit_independent(p) - col.weibit_poisson(p);
            let x = 1.0 / f64::from(m);
            let closed = (-(-x).ln_1p() / x).ln();
            assert!((shift - closed).abs() < 1e-12, "M {m}: {shift} {closed}");
            assert!(shift < previous, "M {m}: {shift}");
            previous = shift;
            let q = col.quantile_fraction_independent(col.weibit_independent(p));
            assert!((q - p).abs() < 1e-12);
        }
        assert!((previous - 1.22e-4).abs() < 1e-6, "{previous}");
        // The exact independent-cell survival is the Bernoulli limit.
        let col = ColumnModel::new(100, 2).unwrap();
        assert!((col.survival_limit(0.3) - 0.91_f64.powi(100)).abs() < 1e-14);
    }

    #[test]
    fn independent_weibit_stays_finite_when_column_probability_underflows() {
        let col = ColumnModel::new(16, 256).unwrap();
        let p = 0.01_f64;
        let expected = 16.0_f64.ln() + 256.0 * p.ln();
        let w = col.weibit_independent(p);
        assert!((w - expected).abs() < 1e-12, "Weibit {w}");
        assert!((col.quantile_fraction_independent(w) - p).abs() < 1e-15);
        assert_eq!(col.weibit_independent(1.0), f64::INFINITY);
        assert!(col.weibit_independent(0.0).is_nan());
    }

    #[test]
    fn both_fitted_sets_give_the_same_measured_line() {
        use super::{SUNE_2001_SETS, SUNE_2001_T_INT};
        for set in &SUNE_2001_SETS {
            let a0 = set.a0.value();
            let alpha = set.alpha.value();
            // Eq. (9): beta = alpha t_ox / a0 at t_ox = n a0 is alpha n.
            for n in [1_u32, 2, 5] {
                let t = f64::from(n) * a0;
                assert!((alpha * t / a0 - f64::from(n) * alpha).abs() < 1e-12);
            }
            // Fig. 2: the measured line (t_ox + t_int)/2.34 nm, whichever set.
            let t = 2.0e-9;
            let beta_fig2 = alpha * (t + SUNE_2001_T_INT.value()) / a0;
            assert!((beta_fig2 - 3.23 / 2.34).abs() < 1e-12, "{set:?}");
            // A lattice of n layers is the Fig. 2 oxide n a0 - t_int thick.
            let t = 3.0 * a0 - SUNE_2001_T_INT.value();
            assert!((alpha * (t + SUNE_2001_T_INT.value()) / a0 - 3.0 * alpha).abs() < 1e-12);
        }
        assert!((SUNE_2001_SETS[0].a0.value() - 2.34e-9).abs() < 1e-20);
        assert!((SUNE_2001_SETS[1].a0.value() - 1.17e-9).abs() < 1e-20);
        assert!((SUNE_2001_SETS[1].alpha.value() - 0.5).abs() < 1e-15);
        assert!(!SUNE_2001_T_INT.is_assumed());
    }

    #[test]
    fn slope_rows_map_the_sweep_onto_thickness_and_area() {
        use super::{slope_rows, SweepPoint};
        use crate::lattice::NeighbourRule;
        use crate::stats::weibull::Interval;
        let r = super::evaluate(
            SweepPoint {
                side: 4,
                layers: 2,
                rule: NeighbourRule::Face,
            },
            super::SWEEP_SEED,
            200,
        )
        .unwrap();
        let rows = slope_rows(&r);
        assert_eq!(rows.len(), 2);
        assert!((rows[0].thickness_eq9 - 4.68e-9).abs() < 1e-15);
        assert!((rows[0].thickness_fig2 - 3.45e-9).abs() < 1e-14);
        assert!((rows[0].area - 16.0 * 2.34e-9_f64.powi(2)).abs() < 1e-25);
        assert!((rows[0].beta_eq9 - 2.0).abs() < 1e-12);
        assert!((rows[0].beta_fig2 - 5.91 / 2.34).abs() < 1e-12);
        assert!((rows[0].beta_sim.unwrap() - r.fit.unwrap().beta).abs() < 1e-12);
        assert!((rows[1].thickness_eq9 - 2.34e-9).abs() < 1e-15);
        assert!((rows[1].thickness_fig2 - 1.11e-9).abs() < 1e-14);
        assert!((rows[1].area - 16.0 * 1.17e-9_f64.powi(2)).abs() < 1e-25);
        assert!((rows[1].beta_eq9 - 1.0).abs() < 1e-12);
        assert!((rows[1].beta_fig2 - 3.57 / 2.34).abs() < 1e-12);
        assert!((rows[1].beta_sim.unwrap() - 0.5 * r.fit.unwrap().beta).abs() < 1e-12);
        // Eq. (9) and Fig. 2 differ by alpha t_int / a0 = t_int / 2.34 nm.
        for row in &rows {
            assert!((row.beta_fig2 - row.beta_eq9 - 1.23 / 2.34).abs() < 1e-12);
            let alpha = row.set.alpha.value();
            let b = r.fit.unwrap().beta_bounds;
            // Side 4 at two layers is well above the column slope.
            assert_eq!(row.agrees_eq9(), Some(false));
            assert_eq!(
                row.agrees_fig2(),
                Some(
                    Interval {
                        lower: alpha * b.lower,
                        upper: alpha * b.upper
                    }
                    .contains(row.beta_fig2)
                )
            );
        }
    }

    #[test]
    fn one_layer_is_degenerate_on_the_charge_axis_too() {
        use super::{slope_rows, weibit_rows, SweepPoint};
        use crate::lattice::NeighbourRule;
        let r = super::evaluate(
            SweepPoint {
                side: 4,
                layers: 1,
                rule: NeighbourRule::Face,
            },
            super::SWEEP_SEED,
            50,
        )
        .unwrap();
        for row in slope_rows(&r) {
            assert!(row.beta_sim.is_none());
            assert!(row.beta_bounds.is_none());
            assert_eq!(row.agrees_eq9(), None);
            assert_eq!(row.agrees_fig2(), None);
            assert!((row.beta_eq9 - row.set.alpha.value()).abs() < 1e-12);
        }
        let rows = weibit_rows(&r).unwrap();
        assert_eq!(rows.len(), 3);
        for row in &rows {
            assert!(row.degenerate);
            assert_eq!(row.empirical_weibit(), None);
            assert_eq!(row.delta_weibit(super::ColumnReference::FixedCount), None);
            // Every sample breaks down at the first defect: the empirical
            // survival is 0 wherever a reference still survives.
            assert_eq!(row.survival_empirical, 0.0);
            assert_eq!(row.k_empirical, 1);
            assert!(row.survival[0] > 0.3 && row.survival[1] > 0.3);
        }
    }

    #[test]
    fn weibit_rows_compare_with_the_three_column_references() {
        use super::{weibit_rows, ColumnReference, SweepPoint, SUNE_PERCENTILES};
        use crate::lattice::NeighbourRule;
        let point = SweepPoint {
            side: 16,
            layers: 3,
            rule: NeighbourRule::Face,
        };
        let r = super::evaluate(point, super::SWEEP_SEED, 500).unwrap();
        let rows = weibit_rows(&r).unwrap();
        assert_eq!(rows.len(), 3);
        assert_eq!(SUNE_PERCENTILES[1], 1.0 - (-1.0_f64).exp());
        let cells = f64::from(r.column.cells());
        let n = f64::from(r.samples);
        for (row, &f) in rows.iter().zip(&SUNE_PERCENTILES) {
            assert!((row.percentile - f).abs() < 1e-15);
            assert!((row.weibit - super::weibit(1.0 - f)).abs() < 1e-12);
            assert!(!row.degenerate);
            let k = row.k_empirical;
            let at_most = r.k_sorted.partition_point(|&x| x <= k);
            let emp = (r.k_sorted.len() - at_most) as f64 / n;
            assert_eq!(row.survival_empirical, emp);
            // The empirical quantile: S_emp(k) <= 1 - f < S_emp(k - 1).
            assert!(emp <= 1.0 - f);
            let above = r.k_sorted.partition_point(|&x| x < k);
            assert!(((r.k_sorted.len() - above) as f64 / n) > 1.0 - f);
            // Eq. (5) is exp(-M p^n); Eqs. (3)-(4) are (1 - p^n)^M; the
            // fixed count is the exact S(k).
            let p = f64::from(k) / cells;
            assert!(
                (row.survival[0] - (-(f64::from(r.column.columns()) * p.powi(3))).exp()).abs()
                    < 1e-12
            );
            assert!((row.survival[1] - r.column.survival_limit(p)).abs() < 1e-12);
            assert!((row.survival[2] - r.column.survival(k).unwrap()).abs() < 1e-15);
            assert!(row.survival[0] > row.survival[1]);
            for reference in ColumnReference::ALL {
                let s = row.survival[reference.index()];
                let d = row.delta_weibit(reference).unwrap();
                assert!((d - (super::weibit(emp) - super::weibit(s))).abs() < 1e-12);
                assert_eq!(
                    row.agrees(reference),
                    Some((s - emp).abs() <= row.dkw_two_sided())
                );
            }
            // Poisson: shift ln(-ln(1 - x)/x) at x = e^W / M; fixed count:
            // small compared with the DKW band in Weibit at this side.
            let x = row.weibit.exp() / f64::from(r.column.columns());
            assert!((row.poisson_shift() - (-(-x).ln_1p() / x).ln()).abs() < 1e-12);
            assert!(row.poisson_shift() > 0.0 && row.poisson_shift() < 0.01);
            assert!(row.fixed_count_shift().unwrap().abs() < 0.05);
        }
        let secant = super::weibit_secant_slope(&rows).unwrap();
        // p̂_10 = 52/768 and p̂_90 = 129/768 in this sample.
        let expected = (super::weibit(rows[2].survival_empirical)
            - super::weibit(rows[0].survival_empirical))
            / (129.0_f64 / 52.0).ln();
        assert!((secant - expected).abs() < 1e-12);
        assert!((secant - 3.0).abs() < 0.6, "secant slope {secant}");
        assert_eq!(super::weibit_secant_slope(&rows[..2]), None);
        let mut rows = rows;
        rows[2].survival_empirical = 0.0;
        assert_eq!(super::weibit_secant_slope(&rows), None);
    }

    #[test]
    fn analytic_reference_weibits_survive_rounding_of_survival_to_one() {
        use super::{weibit_rows, ColumnReference, SweepPoint};
        let r = super::evaluate(
            SweepPoint {
                side: 16,
                layers: 20,
                rule: crate::lattice::NeighbourRule::FaceEdgeCorner,
            },
            super::SWEEP_SEED,
            100,
        )
        .unwrap();
        let rows = weibit_rows(&r).unwrap();
        let row = &rows[1];
        assert_eq!(row.k_empirical, 592);
        assert_eq!(row.survival_empirical, 0.35);
        let w = 256.0_f64.ln() + 20.0 * (592.0_f64 / 5120.0).ln();
        for reference in [ColumnReference::Poisson, ColumnReference::Independent] {
            assert_eq!(row.survival[reference.index()], 1.0);
            assert!((row.reference_weibit(reference) - w).abs() < 1e-12);
            assert!(
                (row.delta_weibit(reference).unwrap() - (super::weibit(0.35) - w)).abs() < 1e-12
            );
            assert_eq!(row.agrees(reference), Some(false));
        }
        let mut csv = Vec::new();
        super::write_sune_weibit_csv(&rows, &mut csv).unwrap();
        let line = std::str::from_utf8(&csv).unwrap().lines().nth(2).unwrap();
        let fields: Vec<_> = line.split(',').collect();
        for index in [12, 17] {
            assert!((fields[index].parse::<f64>().unwrap() - w).abs() <= 0.000_05);
        }
    }

    #[test]
    fn poisson_and_fixed_count_shifts_shrink_with_area() {
        use super::{weibit_rows, SweepPoint};
        use crate::lattice::NeighbourRule;
        let mut previous_poisson = f64::INFINITY;
        let mut previous_fixed = f64::INFINITY;
        for side in [4_u32, 16, 64] {
            let point = SweepPoint {
                side,
                layers: 4,
                rule: NeighbourRule::Face,
            };
            let r = super::evaluate(point, super::SWEEP_SEED, 100).unwrap();
            let row = &weibit_rows(&r).unwrap()[1];
            let poisson = row.poisson_shift();
            let fixed = row.fixed_count_shift().unwrap();
            assert!(poisson < previous_poisson, "side {side}: {poisson}");
            assert!(fixed.abs() < previous_fixed.abs(), "side {side}: {fixed}");
            previous_poisson = poisson;
            previous_fixed = fixed;
        }
        assert!(
            (previous_poisson - 1.22e-4).abs() < 2e-6,
            "{previous_poisson}"
        );
        assert!(previous_fixed.abs() < 5e-3, "{previous_fixed}");
    }

    #[test]
    fn column_samples_agree_with_the_fixed_count_reference() {
        // Samples drawn from the column model itself pass the fixed-count
        // reference at every percentile, and the Bernoulli references too
        // once the lattice is large.
        use super::{
            column_breakdown, weibit_rows, ColumnModel, ColumnReference, PointResult, SweepPoint,
        };
        let point = SweepPoint {
            side: 32,
            layers: 3,
            rule: crate::lattice::NeighbourRule::Face,
        };
        let lattice = point.lattice().unwrap();
        let column = ColumnModel::for_lattice(&lattice);
        let mut k_sorted: Vec<u32> =
            crate::rng::run_samples(0, 2000, |s| column_breakdown(&lattice, 7, s))
                .expect("fits u32");
        k_sorted.sort_unstable();
        let r = PointResult {
            point,
            samples: 2000,
            column,
            k_min: k_sorted[0],
            k_max: k_sorted[k_sorted.len() - 1],
            k_mean: 0.0,
            fit: None,
            eta_area_scaled: None,
            pathwise_bound: true,
            dominance_excess: 0.0,
            column_distance: 0.0,
            column_quantiles: [
                column.quantile(0.1).unwrap(),
                column.quantile(1.0 - (-1.0_f64).exp()).unwrap(),
                column.quantile(0.9).unwrap(),
            ],
            k_sorted,
        };
        for row in weibit_rows(&r).unwrap() {
            for reference in ColumnReference::ALL {
                assert_eq!(row.agrees(reference), Some(true), "{reference:?}");
            }
        }
    }

    #[test]
    fn sune_csv_rows_match_the_calculated_values() {
        use super::{
            slope_rows, weibit_rows, ColumnReference, SweepPoint, SUNE_SLOPE_CSV_HEADER,
            SUNE_WEIBIT_CSV_HEADER,
        };
        use crate::lattice::NeighbourRule;
        let r = super::evaluate(
            SweepPoint {
                side: 8,
                layers: 2,
                rule: NeighbourRule::Face,
            },
            super::SWEEP_SEED,
            super::SWEEP_SAMPLES,
        )
        .unwrap();
        let check_number = |field: &str, expected: f64| {
            let parsed = field.parse::<f64>().unwrap();
            assert!(
                (parsed - expected).abs() <= 0.000_05,
                "{parsed} vs {expected}"
            );
        };
        let slopes = slope_rows(&r);
        let mut s = Vec::new();
        super::write_sune_slope_csv(&slopes, &mut s).unwrap();
        let lines: Vec<&str> = std::str::from_utf8(&s).unwrap().lines().collect();
        assert_eq!(lines.len(), 3);
        assert_eq!(lines[0], SUNE_SLOPE_CSV_HEADER);
        for (line, row) in lines[1..].iter().zip(&slopes) {
            let fields: Vec<_> = line.split(',').collect();
            assert_eq!(fields.len(), SUNE_SLOPE_CSV_HEADER.split(',').count());
            check_number(fields[12], row.beta_secant.unwrap());
            check_number(fields[15], row.beta_eq9);
            check_number(fields[16], row.beta_fig2);
        }
        let weibits = weibit_rows(&r).unwrap();
        let mut w = Vec::new();
        super::write_sune_weibit_csv(&weibits, &mut w).unwrap();
        let lines: Vec<&str> = std::str::from_utf8(&w).unwrap().lines().collect();
        assert_eq!(lines.len(), 4);
        assert_eq!(lines[0], SUNE_WEIBIT_CSV_HEADER);
        for (line, row) in lines[1..].iter().zip(&weibits) {
            let fields: Vec<_> = line.split(',').collect();
            assert_eq!(fields.len(), SUNE_WEIBIT_CSV_HEADER.split(',').count());
            for reference in ColumnReference::ALL {
                let start = 10 + 5 * reference.index();
                check_number(fields[start + 1], row.delta_survival(reference));
                check_number(fields[start + 2], row.reference_weibit(reference));
                check_number(fields[start + 3], row.delta_weibit(reference).unwrap());
                assert_eq!(
                    fields[start + 4],
                    row.agrees(reference).unwrap().to_string()
                );
            }
        }
        for row in &weibits[1..] {
            assert_eq!(row.agrees(ColumnReference::Poisson), Some(false));
            assert_eq!(row.agrees(ColumnReference::Independent), Some(false));
            assert_eq!(row.agrees(ColumnReference::FixedCount), Some(true));
        }
    }
}

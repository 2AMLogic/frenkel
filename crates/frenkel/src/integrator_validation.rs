//! M10 validation cases of the time integrator: the cases and statistics
//! behind `crates/frenkel/tests/integrator_binned.rs` and
//! `crates/frenkel/tests/integrator_analytic.rs`, and behind the `M10` rows of
//! [`crate::validation_report`].
//!
//! Each statistic here is a distributional check against a textbook
//! reference, not against a paper value:
//!
//! - [`binned_vs_per_cell_ks`]: the two-sample Kolmogorov-Smirnov statistic
//!   `D` of `t_BD` and `Q_BD` of [`Path::BinnedHazards`] against
//!   [`Path::PerCellHazards`]. Critical value [`ks_critical`]:
//!   `c sqrt((n + m) / (n m))` with `c = sqrt(-ln(alpha / 2) / 2)`, which is
//!   [`KS_COEFFICIENT`] = 1.9495 at `alpha` = 0.001 (two-sample KS test,
//!   \[textbook\]).
//! - [`FirstEvents::chi_square`]: which cell fires first, against
//!   `r_i / Σ r`, the minimum of independent exponentials of rates `r_i`
//!   \[textbook\]. Critical value [`CHI_SQUARE_7_CRITICAL`], the chi-square
//!   quantile at `1 - alpha`, `alpha` = 0.001, 7 degrees of freedom
//!   \[textbook\].
//! - [`FirstEvents::mean_time_z`]: the first-event time is `Exp(Σ r)`, whose
//!   standard deviation equals its mean `1 / Σ r`, so
//!   `z = (mean − μ) / (μ / sqrt(N))`; critical value [`Z_CRITICAL`], the
//!   two-sided standard-normal quantile at `alpha` = 0.001 \[textbook\].
//! - [`one_layer_exponential_z`]: with `K` cells of constant rate `λ` in one
//!   layer the first defect breaks down, `t_BD ~ Exp(K λ)`, tested with the
//!   same `z` against the critical value [`ONE_LAYER_Z_CRITICAL`].
//!
//! Every constant is illustrative and `assumed` (`docs/data-provenance.md`,
//! rows "M10 integrator validation inputs" and "M10 one-layer exponential
//! inputs"). The significance levels are those of one test with a fixed
//! sample count and fixed seeds, so each statistic is a fixed computation.

use crate::constants::BOLTZMANN;
use crate::integrator::{
    run, run_sample_with_events, ConstantStress, Event, IntegratorError, Path, Problem,
    SampleResult, Stress,
};
use crate::kinetics::one_over_e::OneOverE;
use crate::kinetics::thermochemical_e::ThermochemicalE;
use crate::kinetics::{Drive, DriveKind, FieldScaling, GenerationRate, NamedParameter, Validity};
use crate::lattice::{Lattice, NeighbourRule};
use crate::parameter::Parameter;

/// Cell edge (m) of the binned-selection cases.
pub const A0: f64 = 0.5e-9;

/// Reference temperature (K) of the binned-selection cases.
pub const T_REF: f64 = 400.0;

/// The coefficient `c = sqrt(-ln(alpha / 2) / 2)` of the two-sample
/// Kolmogorov-Smirnov critical value at `alpha` = 0.001 (\[textbook\]).
pub const KS_COEFFICIENT: f64 = 1.9495;

/// Samples on each path of the KS case.
pub const KS_SAMPLES: u64 = 3000;

/// Seed of the default path in the KS case.
pub const KS_SEED_DEFAULT: u64 = 1;

/// Seed of the binned path in the KS case (disjoint from
/// [`KS_SEED_DEFAULT`], design `docs/design/m10-events.md` section 5.5).
pub const KS_SEED_BINNED: u64 = 2;

/// The 0.999 quantile of the chi-square distribution with 7 degrees of
/// freedom (\[textbook\]): the critical value at `alpha` = 0.001.
pub const CHI_SQUARE_7_CRITICAL: f64 = 24.322;

/// The 0.9995 quantile of the standard normal distribution (\[textbook\]): the
/// two-sided critical value of `|z|` at `alpha` = 0.001.
pub const Z_CRITICAL: f64 = 3.2905;

/// Critical value of `|z|` of the one-layer exponential case.
pub const ONE_LAYER_Z_CRITICAL: f64 = 4.0;

/// Temperatures (K) of the eight cells of the first-event cases: 2 x 2 x 2
/// cells, all different over 300 to 800 K; 16 bins of 31.25 K put the four
/// coldest cells (300 to 330 K) in one bin, so proposals there are rejected
/// at a rate up to about 1/3. Cells 0 to 3 form the bottom layer, so the
/// first event never breaks down, and before it the drive is the one at zero
/// defects: the first event is the minimum of independent exponentials of
/// rates `r_i`.
pub const FIRST_TEMPS: [f64; 8] = [300.0, 310.0, 320.0, 600.0, 330.0, 340.0, 700.0, 800.0];

/// Samples of the first-event cases.
pub const FIRST_SAMPLES: u32 = 20_000;

/// Seed of the first-event cases.
pub const FIRST_SEED: u64 = 243;

/// Rate (1/s) of the one-layer exponential case's 1/E law at its reference
/// field.
pub const LAMBDA: f64 = 0.5;

/// Reference field (V/m) of the one-layer exponential case.
pub const E_REF: f64 = 1.0e9;

/// Samples of the one-layer exponential case.
pub const ONE_LAYER_SAMPLES: u32 = 4000;

/// Seed of the one-layer exponential case.
pub const ONE_LAYER_SEED: u64 = 11;

/// Why a case could not be run (a library call failed, not a check).
#[derive(Debug, Clone, PartialEq)]
pub struct CaseError(pub String);

impl std::fmt::Display for CaseError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for CaseError {}

impl From<IntegratorError> for CaseError {
    fn from(e: IntegratorError) -> Self {
        Self(format!("integrator: {e}"))
    }
}

/// `lateral x lateral` columns of `layers` cells of side `a0` (m).
///
/// # Errors
///
/// [`CaseError`] if the lattice is refused.
pub fn lattice_with(a0: f64, lateral: u32, layers: u32) -> Result<Lattice, CaseError> {
    crate::testing::lattice_with(a0, lateral, layers)
        .map_err(|e| CaseError(format!("lattice: {e:?}")))
}

/// `T = T_REF − 20 + 90 / (1 + r²)`, `r` the distance from the centre in
/// cells (as `m10_integrator_cost.rs` and `integrator_thermal.rs`).
#[must_use]
pub fn hot_spot(l: &Lattice) -> Vec<f64> {
    let (nx, ny, nz) = l.dims();
    let centre = |n: u32| f64::from(n - 1) / 2.0;
    (0..l.cell_count())
        .map(|c| {
            let (x, y, z) = l.coords(c);
            let r2 = (f64::from(x) - centre(nx)).powi(2)
                + (f64::from(y) - centre(ny)).powi(2)
                + (f64::from(z) - centre(nz)).powi(2);
            T_REF - 20.0 + 90.0 / (1.0 + r2)
        })
        .collect()
}

/// The thermochemical E law of the binned-selection cases.
///
/// # Panics
///
/// Never: the parameters are fixed and valid.
#[must_use]
pub fn thermochemical() -> ThermochemicalE {
    let k = BOLTZMANN.value();
    ThermochemicalE::new(
        Parameter::assumed(1.0, "1/s"),
        Parameter::assumed(5.0e8, "V/m"),
        Parameter::assumed(400.0, "K"),
        Parameter::assumed(k * 2.0e4, "J"),
        Parameter::assumed(k * 1.0e-6, "C m"),
        Parameter::assumed(1.0, "1"),
    )
    .expect("fixed valid parameters")
}

/// Case (b)'s stress: the field rises with the defect count,
/// `E = e0 + 0.8e8 n / K` V/m, and so does the current density,
/// `J = 1 + 0.5 n / K` A/m², so that `Q_BD` is not `t_BD`.
#[derive(Debug, Clone, Copy)]
pub struct Rising {
    /// Cell count `K`.
    pub cells: u32,
    /// Field (V/m) at zero defects.
    pub e0: f64,
}

impl Stress for Rising {
    fn drive(&self, _t: f64, n: u32) -> Drive {
        let x = f64::from(n) / f64::from(self.cells);
        Drive::new(T_REF)
            .with_field(self.e0 + 0.8e8 * x)
            .with_current_density(1.0 + 0.5 * x)
    }
    fn is_state_dependent(&self) -> bool {
        true
    }
    fn is_piecewise_constant(&self) -> bool {
        true
    }
}

/// A state-dependent field stress: both the field and the current density
/// rise linearly with the defect fraction `x = n / K`,
/// `E = e0 + e_slope x` V/m and `J = j0 + j_slope x` A/m², at one
/// temperature. Piecewise constant, so the next-reaction paths apply.
#[derive(Debug, Clone, Copy)]
pub struct FieldFeedback {
    /// Cell count `K`.
    pub cells: u32,
    /// Temperature (K).
    pub temperature: f64,
    /// Field (V/m) at zero defects.
    pub e0: f64,
    /// Rise of the field (V/m) from zero to all cells defective.
    pub e_slope: f64,
    /// Current density (A/m²) at zero defects.
    pub j0: f64,
    /// Rise of the current density (A/m²) from zero to all cells defective.
    pub j_slope: f64,
}

impl FieldFeedback {
    /// The field `e0 + e_slope n / K` at `T_REF` and a constant 1 A/m².
    #[must_use]
    pub fn new(cells: u32, e0: f64, e_slope: f64) -> Self {
        Self {
            cells,
            temperature: T_REF,
            e0,
            e_slope,
            j0: 1.0,
            j_slope: 0.0,
        }
    }
}

impl Stress for FieldFeedback {
    fn drive(&self, _t: f64, n: u32) -> Drive {
        let x = f64::from(n) / f64::from(self.cells);
        Drive::new(self.temperature)
            .with_field(self.e0 + self.e_slope * x)
            .with_current_density(self.j0 + self.j_slope * x)
    }
    fn is_state_dependent(&self) -> bool {
        true
    }
    fn is_piecewise_constant(&self) -> bool {
        true
    }
}

/// A linear field ramp `E(t) = e0 + slope t` at one temperature, with an
/// optional constant current density. Not piecewise constant.
#[derive(Debug, Clone, Copy)]
pub struct FieldRamp {
    /// Temperature (K).
    pub temperature: f64,
    /// Field (V/m) at `t = 0`.
    pub e0: f64,
    /// Rise of the field (V/m per second).
    pub slope: f64,
    /// Constant current density (A/m²), if the case reads one.
    pub j: Option<f64>,
}

impl FieldRamp {
    /// `E(t) = e0 + slope t` at `T_REF`, with no current density.
    #[must_use]
    pub fn new(e0: f64, slope: f64) -> Self {
        Self {
            temperature: T_REF,
            e0,
            slope,
            j: None,
        }
    }
}

impl Stress for FieldRamp {
    fn drive(&self, t: f64, _: u32) -> Drive {
        let d = Drive::new(self.temperature).with_field(self.e0 + self.slope * t);
        self.j.map_or(d, |j| d.with_current_density(j))
    }
    fn is_piecewise_constant(&self) -> bool {
        false
    }
}

/// Constant drive `a` until `at`, then `b`: a piecewise-constant stress with
/// one breakpoint.
#[derive(Debug, Clone, Copy)]
pub struct Step {
    /// The drive before `at`.
    pub a: Drive,
    /// The drive from `at` on.
    pub b: Drive,
    /// The breakpoint (s).
    pub at: [f64; 1],
}

impl Stress for Step {
    fn drive(&self, t: f64, _: u32) -> Drive {
        if t < self.at[0] {
            self.a
        } else {
            self.b
        }
    }
    fn is_piecewise_constant(&self) -> bool {
        true
    }
    fn breakpoints(&self) -> &[f64] {
        &self.at
    }
}

/// A test law: `rate = (E / 1e9 V/m) · shape(T)`, `General` in `T`, with
/// a monotonicity declaration and a field scaling chosen per test.
pub struct TestLaw {
    shape: Box<dyn Fn(f64) -> f64 + Send + Sync>,
    monotone: bool,
    separable: bool,
    /// Exponent of a power-law field scaling, or `None` for `General`.
    pub field_power: Option<f64>,
    /// Reference field of the field factor, V/m.
    field_ref: f64,
    /// Constant prefactor of the rate, 1/s.
    prefactor: f64,
    /// Whether a power-law field factor is declared as
    /// [`FieldScaling::PowerLaw`] (otherwise `General`).
    declare_power: bool,
    params: [NamedParameter; 0],
}

impl TestLaw {
    /// A law with the temperature factor `shape` and the monotonicity
    /// declaration `monotone`.
    #[must_use]
    pub fn new(shape: impl Fn(f64) -> f64 + Send + Sync + 'static, monotone: bool) -> Self {
        Self {
            shape: Box::new(shape),
            monotone,
            separable: false,
            field_power: None,
            field_ref: 1.0e9,
            prefactor: 1.0,
            declare_power: true,
            params: [],
        }
    }

    /// A pure field power law, `rate = prefactor (E / field_ref)^exponent`
    /// per second, with no temperature dependence, declared separable and
    /// as [`FieldScaling::PowerLaw`]. Assumed constants; a test law, not a
    /// physics model.
    #[must_use]
    pub fn power_law(exponent: f64, field_ref: f64, prefactor: f64) -> Self {
        let mut law = Self::new(|_| 1.0, false);
        law.field_power = Some(exponent);
        law.field_ref = field_ref;
        law.prefactor = prefactor;
        law
    }

    /// Keeps the power-law rate but declares the field scaling `General`,
    /// so the integrator takes its per-cell path.
    #[must_use]
    pub fn undeclared_scaling(mut self) -> Self {
        self.declare_power = false;
        self
    }

    /// Declares the law separable in `E` and `T` although its field
    /// scaling is `General`.
    #[must_use]
    pub fn separable(mut self) -> Self {
        self.separable = true;
        self
    }
}

impl GenerationRate for TestLaw {
    fn name(&self) -> &'static str {
        "binned test law"
    }
    fn drive_kind(&self) -> DriveKind {
        DriveKind::Field
    }
    fn rate(&self, d: &Drive) -> f64 {
        let e = d.field.expect("checked") / self.field_ref;
        let e = self.field_power.map_or(e, |n| e.powf(n));
        self.prefactor * e * (self.shape)(d.temperature)
    }
    fn is_separable(&self) -> bool {
        self.separable || self.field_power.is_some()
    }
    fn field_scaling(&self) -> FieldScaling {
        self.field_power
            .filter(|_| self.declare_power)
            .map_or(FieldScaling::General, |exponent| FieldScaling::PowerLaw {
                exponent,
            })
    }
    fn monotone_in_temperature(&self) -> bool {
        self.monotone
    }
    fn parameters(&self) -> &[NamedParameter] {
        &self.params
    }
    fn validity(&self) -> Validity {
        Validity::UNBOUNDED
    }
}

/// `(T / 400 K)^4`: rising in `T`, a spread of about 50 over 300 to 800 K.
#[must_use]
pub fn quartic(t: f64) -> f64 {
    (t / T_REF).powi(4)
}

/// The binned problem on `l`.
///
/// # Errors
///
/// [`IntegratorError`] if the opt-in is refused.
pub fn binned<'a>(
    l: Lattice,
    law: &'a dyn GenerationRate,
    stress: &'a dyn Stress,
    temps: &'a [f64],
) -> Result<Problem<'a>, IntegratorError> {
    Problem::new(l, NeighbourRule::Face, law, stress)?
        .with_temperatures(temps)?
        .with_binned_selection()
}

/// The largest gap between the empirical distribution functions of `a` and
/// `b` (the two-sample Kolmogorov-Smirnov statistic, \[textbook\]).
#[must_use]
pub fn ks_statistic(mut a: Vec<f64>, mut b: Vec<f64>) -> f64 {
    a.sort_by(f64::total_cmp);
    b.sort_by(f64::total_cmp);
    #[allow(clippy::cast_precision_loss)]
    let (na, nb) = (a.len() as f64, b.len() as f64);
    let (mut i, mut j, mut d) = (0, 0, 0.0_f64);
    while i < a.len() && j < b.len() {
        let x = a[i].min(b[j]);
        while i < a.len() && a[i] <= x {
            i += 1;
        }
        while j < b.len() && b[j] <= x {
            j += 1;
        }
        #[allow(clippy::cast_precision_loss)]
        let gap = (i as f64 / na - j as f64 / nb).abs();
        d = d.max(gap);
    }
    d
}

/// The two-sample KS critical value at `alpha` = 0.001 for two samples of
/// `n` each: `KS_COEFFICIENT · sqrt(2 n / n²)`.
#[must_use]
pub fn ks_critical(n: u64) -> f64 {
    #[allow(clippy::cast_precision_loss)]
    let c = KS_COEFFICIENT * ((2 * n) as f64 / (n * n) as f64).sqrt();
    c
}

/// Case (b) on 6 x 6 x 4 cells, hot-spot temperatures and the rising field:
/// [`KS_SAMPLES`] samples on each path, the default `PerCellHazards` with
/// seed [`KS_SEED_DEFAULT`] and the binned path with [`KS_SEED_BINNED`]
/// (disjoint). Returns the larger of the two-sample KS statistics of `t_BD`
/// and `Q_BD`.
///
/// # Errors
///
/// [`CaseError`] if a library call is refused, a sample does not break down,
/// or the default problem is not on [`Path::PerCellHazards`].
pub fn binned_vs_per_cell_ks() -> Result<f64, CaseError> {
    let l = lattice_with(A0, 6, 4)?;
    let temps = hot_spot(&l);
    let law = thermochemical();
    let s = Rising {
        cells: l.cell_count(),
        e0: 6.0e8,
    };
    let default = Problem::new(l, NeighbourRule::Face, &law, &s)?.with_temperatures(&temps)?;
    if default.path() != Path::PerCellHazards {
        return Err(CaseError(
            "the default path is not PerCellHazards".to_owned(),
        ));
    }
    let opt_in = binned(l, &law, &s, &temps)?;
    let a = run(&default, KS_SEED_DEFAULT, 0, KS_SAMPLES)?;
    let b = run(&opt_in, KS_SEED_BINNED, 0, KS_SAMPLES)?;
    let take = |rs: &[SampleResult], q: bool| -> Result<Vec<f64>, CaseError> {
        rs.iter()
            .map(|r| {
                if q { r.q_bd } else { r.t_bd }
                    .ok_or_else(|| CaseError("a sample did not break down".to_owned()))
            })
            .collect()
    };
    let mut d: f64 = 0.0;
    for q in [false, true] {
        d = d.max(ks_statistic(take(&a, q)?, take(&b, q)?));
    }
    Ok(d)
}

/// The first event of each of [`FIRST_SAMPLES`] samples of the binned path
/// on 2 x 2 x 2 cells at [`FIRST_TEMPS`], and the cell rates `r_i`.
#[derive(Debug, Clone, PartialEq)]
pub struct FirstEvents {
    /// The first event of each sample.
    pub first: Vec<Event>,
    /// The rate of each cell at zero defects (1/s).
    pub rates: Vec<f64>,
}

impl FirstEvents {
    /// Runs the case.
    ///
    /// # Errors
    ///
    /// [`CaseError`] if a library call is refused or a sample has no event.
    pub fn run() -> Result<Self, CaseError> {
        let l = lattice_with(A0, 2, 2)?;
        let law = TestLaw::new(quartic, true);
        let s = Rising {
            cells: l.cell_count(),
            e0: 6.0e8,
        };
        let p = binned(l, &law, &s, &FIRST_TEMPS)?;
        let d = s.drive(0.0, 0);
        let rates = FIRST_TEMPS
            .iter()
            .map(|&temperature| law.rate(&Drive { temperature, ..d }))
            .collect();
        let first = (0..FIRST_SAMPLES)
            .map(|sample| {
                run_sample_with_events(&p, FIRST_SEED, sample)
                    .1
                    .first()
                    .copied()
                    .ok_or_else(|| CaseError("a sample has no event".to_owned()))
            })
            .collect::<Result<_, _>>()?;
        Ok(Self { first, rates })
    }

    /// Counts of samples whose first event is each cell.
    #[must_use]
    pub fn counts(&self) -> [u32; 8] {
        let mut counts = [0_u32; 8];
        for e in &self.first {
            counts[e.cell as usize] += 1;
        }
        counts
    }

    /// Chi-square (7 degrees of freedom) of the first-event cell counts
    /// against `r_i / Σ r`. The smallest expected count is about 190.
    #[must_use]
    pub fn chi_square(&self) -> f64 {
        let total: f64 = self.rates.iter().sum();
        self.rates
            .iter()
            .zip(self.counts())
            .map(|(r, c)| {
                let expected = f64::from(FIRST_SAMPLES) * r / total;
                (f64::from(c) - expected).powi(2) / expected
            })
            .sum()
    }

    /// The mean first-event time `1 / Σ r` and the sample mean.
    #[must_use]
    pub fn mean_time(&self) -> (f64, f64) {
        let mu = 1.0 / self.rates.iter().sum::<f64>();
        let n = f64::from(FIRST_SAMPLES);
        (mu, self.first.iter().map(|e| e.time).sum::<f64>() / n)
    }

    /// `z = (mean − μ) / (μ / sqrt(N))` of the mean first-event time.
    #[must_use]
    pub fn mean_time_z(&self) -> f64 {
        let times: Vec<f64> = self.first.iter().map(|e| e.time).collect();
        exponential_mean_z(&times, self.mean_time().0)
    }
}

/// `z = (mean − μ) / (μ / sqrt(n))` of the mean `t_BD` of
/// [`ONE_LAYER_SAMPLES`] samples on 8 x 8 x 1 cells at the constant rate
/// [`LAMBDA`], against `μ = 1 / (K λ)`; `t_BD ~ Exp(K λ)` has a standard
/// deviation equal to its mean. Uses the closed-form `Γ(t) = λ t`.
///
/// # Errors
///
/// [`CaseError`] if a library call is refused or a sample does not break
/// down.
pub fn one_layer_exponential_z() -> Result<f64, CaseError> {
    let law = OneOverE::new(LAMBDA, E_REF, 5.0e9);
    let s = ConstantStress(
        Drive::new(300.0)
            .with_field(E_REF)
            .with_current_density(1.0),
    );
    let l = lattice_with(1.0e-9, 8, 1)?;
    let k = f64::from(l.cell_count());
    let gamma = |t: f64| LAMBDA * t;
    let p = Problem::new(l, NeighbourRule::Face, &law, &s)?.with_cumulative(&gamma);
    let rs = run(&p, ONE_LAYER_SEED, 0, u64::from(ONE_LAYER_SAMPLES))?;
    let t = rs
        .iter()
        .map(|r| {
            r.t_bd
                .ok_or_else(|| CaseError("a sample did not break down".to_owned()))
        })
        .collect::<Result<Vec<f64>, _>>()?;
    Ok(exponential_mean_z(&t, 1.0 / (k * LAMBDA)))
}

/// `z = (mean − μ) / (μ / sqrt(n))` of `samples` that should be `Exp(1/μ)`:
/// the standard deviation equals the mean, so the standard error of the mean
/// is `μ / sqrt(n)`.
#[must_use]
pub fn exponential_mean_z(samples: &[f64], mu: f64) -> f64 {
    #[allow(clippy::cast_precision_loss)]
    let n = samples.len() as f64;
    (samples.iter().sum::<f64>() / n - mu) / (mu / n.sqrt())
}

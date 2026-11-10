//! Sample-to-sample variation and an extrinsic sub-population (M1, M8).
//!
//! Design, distributions and the derivation of the predicted broadening:
//! `docs/design/m1-m8-population.md`. Every sample of
//! [`crate::integrator::run`] is the same lattice under the same field and
//! differs only in its defect-generation variates. A real population also
//! varies in thickness, area and edge shape, and has a small extrinsic
//! sub-population that fails early. This module draws that variation per
//! sample, runs the unchanged integrator on it, and reports the failure
//! fraction against time by mode.
//!
//! # What varies, and how it reaches the integrator
//!
//! - **Thickness** `t_i = t_0 r_i`, `r_i = 1 + σ_t z` (normal). The lattice
//!   keeps its integer layer count; the thickness enters through the field,
//!   `E_i = E_0 / r_i` at the constant voltage (a constant-voltage stress
//!   with the same voltage, so a voltage-driven law is unchanged).
//! - **Area** `A_i = A_0 a_i`, `a_i = 1 + σ_A z`. Lateral cell counts are
//!   integers, so the sample gets `n_i = round(n_0 √a_i)` columns per side
//!   (a new [`Lattice`], not a rescaled field). The realised area ratio is
//!   `(n_i / n_0)²`, reported in [`SampleDraw::area_ratio`].
//! - **Edge enhancement** `β_i = 1 + σ_β |z|` (half-normal, so `β ≥ 1`):
//!   the field of every cell in a lateral-boundary column is multiplied by
//!   `β_i`.
//! - **Roughness** (within-sample): each column `c` is thinned by
//!   `ρ_c = σ_r |z_c|` (half-normal, independent per column; no spatial
//!   correlation), so its field is `E_i / (1 − ρ_c)`.
//! - **Extrinsic mode**: with probability `f_ext` a sample is extrinsic and
//!   carries an effective thinning `τ`, a field factor `1 / (1 − τ)`.
//!
//! Every spread is [`Source::Assumed`]: no read source fixes a form
//! (`docs/data-provenance.md`). Nothing is clamped: a spread that could make
//! a thickness, area or local thickness non-positive is refused at
//! construction ([`PopulationError::SpreadTooLarge`]).
//!
//! # Streams
//!
//! The draws come from [`crate::rng::stream`] under seeds derived from the run
//! seed ([`domain_seed`]), so they never share a `(seed, sample)` with the
//! defect-generation streams of the integrator, which use the run seed
//! itself. Adding variation does not move the defect sequence, and a sample's
//! draws depend on `(seed, sample)` alone: results are bit-identical on any
//! thread count. With every spread `0` and `f_ext = 0` no field map is set
//! and the run is [`crate::integrator::run`] itself, bit for bit.

use crate::integrator::{self, IntegratorError, Problem, SampleResult, Stress};
use crate::kinetics::{Drive, GenerationRate};
use crate::lattice::{Lattice, LatticeError, NeighbourRule};
use crate::parameter::{Parameter, Source};
use crate::rng::{mix64, run_samples, stream, uniform, ParticleRng, TooManySamples};

/// Largest `|z|` a standard-normal draw by Box–Muller from two 53-bit
/// uniforms can take: `√(−2 ln 2⁻⁵³) = 8.58…`, rounded up. A spread `σ` with
/// `σ · Z_MAX ≥ 1` could make `1 − σ|z|` non-positive and is refused.
pub const Z_MAX: f64 = 8.6;

/// Offset of the seed domains from the layer indices of
/// [`crate::stack::layer_seed`] (`"POPU"` in ASCII).
const DOMAIN_BASE: u64 = 0x504f_5055;
const DOMAIN_SAMPLE: u64 = 0;
pub(crate) const DOMAIN_ROUGHNESS: u64 = 1;

/// Stream indices (the `cell` argument) of the per-sample draws.
const K_THICKNESS: u32 = 0;
const K_AREA: u32 = 1;
const K_EDGE: u32 = 2;
const K_EXTRINSIC: u32 = 3;

/// The seed of draw domain `domain`: `seed ^ mix64(DOMAIN_BASE + domain)`.
/// Distinct from `seed` itself (which the integrator's defect streams use),
/// and for a fixed `seed` distinct for distinct domains.
#[must_use]
pub const fn domain_seed(seed: u64, domain: u64) -> u64 {
    seed ^ mix64(DOMAIN_BASE + domain)
}

/// Standard normal `z = √(−2 ln u₁) cos(2π u₂)` from two uniforms of `rng`
/// (Box and Muller 1958, **\[textbook\]**), with `u₁ = 1 − uniform` in
/// `(0, 1]` so the logarithm is finite. `|z| ≤` [`Z_MAX`].
fn normal(rng: &mut ParticleRng) -> f64 {
    let u1 = 1.0 - uniform(rng);
    let u2 = uniform(rng);
    (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
}

/// The stated distributions of a population. All dimensionless, all
/// [`Source::Assumed`] (see [`PopulationSpec::parameters`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PopulationSpec {
    /// Relative standard deviation `σ_t` of the thickness (normal).
    pub thickness_spread: f64,
    /// Relative standard deviation `σ_A` of the area (normal).
    pub area_spread: f64,
    /// Scale `σ_β` of the edge enhancement `β = 1 + σ_β |z|`.
    pub edge_spread: f64,
    /// Scale `σ_r` of the local thinning `ρ = σ_r |z|`, per column.
    pub roughness: f64,
    /// Fraction `f_ext` of extrinsic samples, in `[0, 1]`.
    pub extrinsic_fraction: f64,
    /// Effective thinning `τ` of an extrinsic sample, in `[0, 1)`.
    pub extrinsic_thinning: f64,
}

/// Why a population could not be set up or run.
#[derive(Debug, Clone, PartialEq)]
pub enum PopulationError {
    /// A parameter is not finite, or outside its range.
    BadParameter {
        /// The parameter's name.
        name: &'static str,
        /// The value given.
        value: f64,
    },
    /// `σ · Z_MAX ≥ 1`: a draw could make a thickness, area or local
    /// thickness non-positive. Refused, never clamped.
    SpreadTooLarge {
        /// The parameter's name.
        name: &'static str,
        /// The value given.
        value: f64,
    },
    /// A sample's area rounds to fewer than one lateral cell per side.
    BelowOneCell {
        /// The sample.
        sample: u32,
    },
    /// The sample's lattice was refused.
    Lattice(LatticeError),
    /// The integrator refused the sample's problem.
    Integrator(IntegratorError),
    /// The sample indices go past `u32::MAX`.
    TooManySamples(TooManySamples),
}

impl std::fmt::Display for PopulationError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::BadParameter { name, value } => {
                write!(f, "population parameter {name} = {value} is out of range")
            }
            Self::SpreadTooLarge { name, value } => write!(
                f,
                "population spread {name} = {value} is too large: a draw could make a \
                 thickness or area non-positive (need spread * {Z_MAX} < 1)"
            ),
            Self::BelowOneCell { sample } => {
                write!(
                    f,
                    "sample {sample}: the drawn area is below one lateral cell"
                )
            }
            Self::Lattice(e) => write!(f, "sample lattice refused: {e}"),
            Self::Integrator(e) => write!(f, "integrator refused a sample: {e}"),
            Self::TooManySamples(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for PopulationError {}

impl PopulationSpec {
    /// No variation and no extrinsic samples: reproduces
    /// [`crate::integrator::run`] bit for bit.
    #[must_use]
    pub const fn none() -> Self {
        Self {
            thickness_spread: 0.0,
            area_spread: 0.0,
            edge_spread: 0.0,
            roughness: 0.0,
            extrinsic_fraction: 0.0,
            extrinsic_thinning: 0.0,
        }
    }

    /// True if every spread is `0` and `f_ext = 0`.
    #[must_use]
    pub fn is_uniform(&self) -> bool {
        self.thickness_spread == 0.0
            && self.area_spread == 0.0
            && self.edge_spread == 0.0
            && self.roughness == 0.0
            && self.extrinsic_fraction == 0.0
    }

    /// Every parameter with its [`Source::Assumed`] provenance, by name.
    #[must_use]
    pub fn parameters(&self) -> Vec<(&'static str, Parameter)> {
        let p = |v: f64| Parameter::new(v, "1", Source::Assumed, None);
        vec![
            ("thickness_spread", p(self.thickness_spread)),
            ("area_spread", p(self.area_spread)),
            ("edge_spread", p(self.edge_spread)),
            ("roughness", p(self.roughness)),
            ("extrinsic_fraction", p(self.extrinsic_fraction)),
            ("extrinsic_thinning", p(self.extrinsic_thinning)),
        ]
    }

    /// Checks the ranges.
    ///
    /// # Errors
    ///
    /// [`PopulationError::BadParameter`] for a value that is not finite, a
    /// negative spread, `f_ext` outside `[0, 1]` or `τ` outside `[0, 1)`;
    /// [`PopulationError::SpreadTooLarge`] for `σ_t`, `σ_A` or `σ_r` with
    /// `σ · Z_MAX ≥ 1`.
    pub fn validate(&self) -> Result<(), PopulationError> {
        let bad = |name, value| Err(PopulationError::BadParameter { name, value });
        for (name, value) in [
            ("thickness_spread", self.thickness_spread),
            ("area_spread", self.area_spread),
            ("edge_spread", self.edge_spread),
            ("roughness", self.roughness),
        ] {
            if !(value.is_finite() && value >= 0.0) {
                return bad(name, value);
            }
        }
        let f = self.extrinsic_fraction;
        if !(f.is_finite() && (0.0..=1.0).contains(&f)) {
            return bad("extrinsic_fraction", f);
        }
        let tau = self.extrinsic_thinning;
        if !(tau.is_finite() && (0.0..1.0).contains(&tau)) {
            return bad("extrinsic_thinning", tau);
        }
        for (name, value) in [
            ("thickness_spread", self.thickness_spread),
            ("area_spread", self.area_spread),
            ("roughness", self.roughness),
        ] {
            if value * Z_MAX >= 1.0 {
                return Err(PopulationError::SpreadTooLarge { name, value });
            }
        }
        Ok(())
    }

    /// The per-sample draws of sample `sample` in the run `seed`: a function
    /// of `(seed, sample)` and the spec alone. This is also the point at
    /// which another runner (a stack) takes the same population.
    #[must_use]
    pub fn draw(&self, seed: u64, sample: u32) -> SampleDraw {
        let s = domain_seed(seed, DOMAIN_SAMPLE);
        let one = |k: u32, spread: f64, f: fn(f64, &mut ParticleRng) -> f64| {
            if spread == 0.0 {
                1.0
            } else {
                f(spread, &mut stream(s, sample, k))
            }
        };
        let thickness_ratio = one(K_THICKNESS, self.thickness_spread, |sd, r| {
            sd.mul_add(normal(r), 1.0)
        });
        let area_target = one(K_AREA, self.area_spread, |sd, r| sd.mul_add(normal(r), 1.0));
        let edge_enhancement = one(K_EDGE, self.edge_spread, |sd, r| {
            sd.mul_add(normal(r).abs(), 1.0)
        });
        let extrinsic = self.extrinsic_fraction > 0.0
            && uniform(&mut stream(s, sample, K_EXTRINSIC)) < self.extrinsic_fraction;
        SampleDraw {
            sample,
            extrinsic,
            thickness_ratio,
            area_target,
            area_ratio: area_target,
            lateral_cells: None,
            edge_enhancement,
        }
    }
}

/// One sample's draws.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SampleDraw {
    /// The sample index.
    pub sample: u32,
    /// True if the sample is in the extrinsic mode.
    pub extrinsic: bool,
    /// `r = t / t_0`.
    pub thickness_ratio: f64,
    /// The drawn area ratio `a`, before rounding to whole lateral cells.
    pub area_target: f64,
    /// The realised area ratio `(n / n_0)²` after rounding; equal to
    /// [`SampleDraw::area_target`] until the lattice is built.
    pub area_ratio: f64,
    /// Lateral cells per side after rounding, once the lattice is built.
    pub lateral_cells: Option<u32>,
    /// `β ≥ 1`, the field factor of the lateral-boundary columns.
    pub edge_enhancement: f64,
}

/// One sample of a population: its draws and the integrator's result.
#[derive(Debug, Clone, PartialEq)]
pub struct PopulationSample {
    /// The draws that defined the sample.
    pub draw: SampleDraw,
    /// The integrator's result.
    pub result: SampleResult,
}

/// Constant drive, ending at `end`.
struct Constant {
    drive: Drive,
    end: f64,
}

impl Stress for Constant {
    fn drive(&self, _t: f64, _defects: u32) -> Drive {
        self.drive
    }
    fn is_piecewise_constant(&self) -> bool {
        true
    }
    fn end_time(&self) -> f64 {
        self.end
    }
}

/// A population on one lattice under a constant drive.
///
/// `drive` carries the nominal field `E_0` (V/m) and, for a voltage-driven
/// law, the voltage; the temperature is the sample's. A sample of thickness
/// ratio `r` sees `E_0 / r` at the same voltage.
pub struct Population<'a> {
    spec: PopulationSpec,
    lattice: Lattice,
    rule: NeighbourRule,
    law: &'a dyn GenerationRate,
    drive: Drive,
    end_time: f64,
}

impl<'a> Population<'a> {
    /// Sets up a population.
    ///
    /// # Errors
    ///
    /// [`PopulationError`] from [`PopulationSpec::validate`], or
    /// [`PopulationError::BadParameter`] (name `"field"`) for a population
    /// that varies the field but whose `drive` sets none.
    pub fn new(
        spec: PopulationSpec,
        lattice: Lattice,
        rule: NeighbourRule,
        law: &'a dyn GenerationRate,
        drive: Drive,
        end_time: f64,
    ) -> Result<Self, PopulationError> {
        spec.validate()?;
        if !spec.is_uniform() || spec.extrinsic_thinning > 0.0 {
            match drive.field {
                Some(e) if e.is_finite() && e > 0.0 => {}
                other => {
                    return Err(PopulationError::BadParameter {
                        name: "field",
                        value: other.unwrap_or(f64::NAN),
                    })
                }
            }
        }
        Ok(Self {
            spec,
            lattice,
            rule,
            law,
            drive,
            end_time,
        })
    }

    /// The spec.
    #[must_use]
    pub const fn spec(&self) -> &PopulationSpec {
        &self.spec
    }

    /// The lattice of sample `draw`: the base lattice, or one with the
    /// rounded lateral size. Fills `lateral_cells` and `area_ratio`.
    fn lattice_for(&self, draw: &mut SampleDraw) -> Result<Lattice, PopulationError> {
        let (lattice, cells, ratio) = sample_lattice(
            &self.lattice,
            self.spec.area_spread,
            draw.sample,
            draw.area_target,
        )?;
        draw.lateral_cells = Some(cells);
        draw.area_ratio = ratio;
        Ok(lattice)
    }

    /// Runs sample `sample` of the run `seed`.
    ///
    /// # Errors
    ///
    /// [`PopulationError`] for a sample whose area is below one cell, whose
    /// lattice or problem the lattice or integrator refuse.
    pub fn run_sample(&self, seed: u64, sample: u32) -> Result<PopulationSample, PopulationError> {
        let mut draw = self.spec.draw(seed, sample);
        let lattice = self.lattice_for(&mut draw)?;
        let thin = if draw.extrinsic {
            1.0 - self.spec.extrinsic_thinning
        } else {
            1.0
        };
        let scale = draw.thickness_ratio * thin;
        let mut drive = self.drive;
        if scale != 1.0 {
            // scale > 0: validated spreads and tau < 1.
            drive.field = drive.field.map(|e| e / scale);
        }
        let stress = Constant {
            drive,
            end: self.end_time,
        };
        let local = self.spec.roughness > 0.0 || draw.edge_enhancement != 1.0;
        let fields = local.then(|| {
            let e = drive.field.expect("checked in Population::new");
            cell_fields(
                &lattice,
                e,
                draw.edge_enhancement,
                self.spec.roughness,
                domain_seed(seed, DOMAIN_ROUGHNESS),
                draw.sample,
            )
        });
        let mut problem = Problem::new(lattice, self.rule, self.law, &stress)
            .map_err(PopulationError::Integrator)?;
        if let Some(f) = fields.as_deref() {
            problem = problem
                .with_fields(f)
                .map_err(PopulationError::Integrator)?;
        }
        let result = integrator::run_sample(&problem, seed, sample);
        Ok(PopulationSample { draw, result })
    }

    /// Runs samples `first .. first + count` in parallel; results are in
    /// sample order and bit-identical on any thread count.
    ///
    /// # Errors
    ///
    /// The first [`PopulationError`] in sample order, or
    /// [`PopulationError::TooManySamples`].
    pub fn run(
        &self,
        seed: u64,
        first: u32,
        count: u64,
    ) -> Result<Vec<PopulationSample>, PopulationError> {
        run_samples(first, count, |s| self.run_sample(seed, s))
            .map_err(PopulationError::TooManySamples)?
            .into_iter()
            .collect()
    }
}

/// The lattice a sample of target area ratio `area_target` runs on, from the
/// base lattice `base`: `base` itself if `area_spread` is 0 or the rounded
/// lateral size equals it, else a lattice of `n = round(n_0 sqrt(a))` columns
/// per side. Returns the lattice, `n`, and the realised area ratio
/// `(n / n_0)^2`. Shared by [`Population`] and
/// [`crate::stack::StackPopulation`] (each layer rounds separately).
///
/// # Errors
///
/// [`PopulationError::BelowOneCell`] (naming `sample`) if `n < 1`, or
/// [`PopulationError::Lattice`].
pub(crate) fn sample_lattice(
    base: &Lattice,
    area_spread: f64,
    sample: u32,
    area_target: f64,
) -> Result<(Lattice, u32, f64), PopulationError> {
    let (n0, _, _) = base.dims();
    if area_spread == 0.0 {
        return Ok((*base, n0, 1.0));
    }
    let n = (f64::from(n0) * area_target.sqrt()).round();
    if n < 1.0 {
        return Err(PopulationError::BelowOneCell { sample });
    }
    // 1 <= n <= n0 * sqrt(1 + Z_MAX * sigma) < 2^32 for any lattice
    // that fits u32 cells.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let n = n as u32;
    let ratio = (f64::from(n) / f64::from(n0)).powi(2);
    if n == n0 {
        return Ok((*base, n, ratio));
    }
    let side = f64::from(n) * base.a0().value();
    let area = Parameter::new(side * side, "m^2", base.area().source(), None);
    let lattice = Lattice::from_parameters(base.a0(), area, base.thickness())
        .map_err(PopulationError::Lattice)?;
    Ok((lattice, n, ratio))
}

/// The field of every cell of `lattice`: the sample field `e` times the edge
/// enhancement `beta` on the lateral-boundary columns, divided by `1 - rho_c`
/// per column with `rho_c = roughness |z|` drawn from the streams of
/// `rough_seed` (keyed `(rough_seed, sample, column)`). Shared by
/// [`Population`] and [`crate::stack::StackPopulation`].
pub(crate) fn cell_fields(
    lattice: &Lattice,
    e: f64,
    beta: f64,
    roughness: f64,
    rough_seed: u64,
    sample: u32,
) -> Vec<Option<f64>> {
    let (nx, ny, nz) = lattice.dims();
    let mut out = Vec::with_capacity(lattice.cell_count() as usize);
    // Columns first, in cell order z-major: build one column's factor
    // per (x, y), then repeat over layers by index order of Lattice.
    let col: Vec<f64> = (0..nx * ny)
        .map(|c| {
            let (x, y) = (c % nx, c / nx);
            let edge = x == 0 || y == 0 || x + 1 == nx || y + 1 == ny;
            let mut f = if edge { beta } else { 1.0 };
            if roughness > 0.0 {
                let rho = roughness * normal(&mut stream(rough_seed, sample, c)).abs();
                f /= 1.0 - rho;
            }
            f
        })
        .collect();
    for _ in 0..nz {
        out.extend(col.iter().map(|&f| Some(e * f)));
    }
    out
}

/// Population failure fraction against time, by mode.
#[derive(Debug, Clone, PartialEq)]
pub struct FailureFractions {
    /// The times (s), as given.
    pub times: Vec<f64>,
    /// Intrinsic samples, and `F_int(t)` at each time (`None` if there are
    /// no intrinsic samples).
    pub intrinsic_count: usize,
    /// `F_int(t) = #{intrinsic with t_BD ≤ t} / #intrinsic`.
    pub intrinsic: Vec<Option<f64>>,
    /// Extrinsic samples.
    pub extrinsic_count: usize,
    /// `F_ext(t)`, as for intrinsic.
    pub extrinsic: Vec<Option<f64>>,
    /// `F(t) = #{t_BD ≤ t} / #samples` over all samples (`None` for an
    /// empty population); equals
    /// `(1 − f̂) F_int + f̂ F_ext` with `f̂` the realised extrinsic fraction.
    pub combined: Vec<Option<f64>>,
}

/// The failure fraction of `samples` at each of `times`, for intrinsic
/// samples, extrinsic samples and all together. A sample with no breakdown
/// (right-censored) never counts as failed.
#[must_use]
pub fn failure_fractions(samples: &[PopulationSample], times: &[f64]) -> FailureFractions {
    failure_fractions_by(samples, times, |s| s.draw.extrinsic, |s| s.result.t_bd)
}

/// [`failure_fractions`] over any sample type, through a view of it: whether
/// the sample is extrinsic and its breakdown time (`None` if censored).
/// [`crate::stack::StackPopulationSample`] takes the same statistics here.
#[must_use]
pub fn failure_fractions_by<T>(
    samples: &[T],
    times: &[f64],
    extrinsic: impl Fn(&T) -> bool,
    t_bd: impl Fn(&T) -> Option<f64>,
) -> FailureFractions {
    let count = |pick: &dyn Fn(&T) -> bool, t: f64| {
        samples
            .iter()
            .filter(|s| pick(s) && t_bd(s).is_some_and(|b| b <= t))
            .count()
    };
    let total = |pick: &dyn Fn(&T) -> bool| samples.iter().filter(|s| pick(s)).count();
    let is_int = |s: &T| !extrinsic(s);
    let all = |_: &T| true;
    let series = |pick: &dyn Fn(&T) -> bool| {
        let n = total(pick);
        #[allow(clippy::cast_precision_loss)]
        times
            .iter()
            .map(|&t| (n > 0).then(|| count(pick, t) as f64 / n as f64))
            .collect::<Vec<_>>()
    };
    FailureFractions {
        times: times.to_vec(),
        intrinsic_count: total(&is_int),
        intrinsic: series(&is_int),
        extrinsic_count: total(&extrinsic),
        extrinsic: series(&extrinsic),
        combined: series(&all),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kinetics::{Bounds, DriveKind, FieldScaling, NamedParameter, Validity};
    use crate::testing::{assert_identical_across_threads, lattice_with};

    const N_EXP: f64 = 3.0;
    const E0: f64 = 1.0e9;

    /// `rate = λ (E / E0)^3`, field-driven, separable, power-law scaling.
    struct Cubic {
        params: [NamedParameter; 1],
    }

    impl Cubic {
        fn new() -> Self {
            Self {
                params: [NamedParameter {
                    name: "lambda_ref",
                    parameter: Parameter::new(1.0e-2, "1/s", Source::Assumed, None),
                }],
            }
        }
    }

    impl GenerationRate for Cubic {
        fn name(&self) -> &'static str {
            "cubic"
        }
        fn drive_kind(&self) -> DriveKind {
            DriveKind::Field
        }
        fn rate(&self, drive: &Drive) -> f64 {
            1.0e-2 * (drive.field.expect("checked") / E0).powf(N_EXP)
        }
        fn is_separable(&self) -> bool {
            true
        }
        fn field_scaling(&self) -> FieldScaling {
            FieldScaling::PowerLaw { exponent: N_EXP }
        }
        fn parameters(&self) -> &[NamedParameter] {
            &self.params
        }
        fn validity(&self) -> Validity {
            Validity {
                field: Bounds::new(None, None),
                ..Validity::UNBOUNDED
            }
        }
    }

    fn drive() -> Drive {
        Drive::new(300.0).with_field(E0)
    }

    fn pop<'a>(spec: PopulationSpec, law: &'a Cubic, lateral: u32) -> Population<'a> {
        let lat = lattice_with(1.0e-9, lateral, 4).unwrap();
        Population::new(
            spec,
            lat,
            NeighbourRule::default(),
            law,
            drive(),
            f64::INFINITY,
        )
        .unwrap()
    }

    fn ln_t(s: &[PopulationSample]) -> Vec<f64> {
        s.iter().map(|x| x.result.t_bd.unwrap().ln()).collect()
    }

    fn variance(v: &[f64]) -> f64 {
        let m = v.iter().sum::<f64>() / v.len() as f64;
        v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (v.len() as f64 - 1.0)
    }

    #[test]
    fn zero_variation_is_the_plain_run_bit_for_bit() {
        let law = Cubic::new();
        let p = pop(PopulationSpec::none(), &law, 6);
        let got = p.run(11, 0, 64).unwrap();
        let stress = integrator::ConstantStress(drive());
        let problem = Problem::new(p.lattice, p.rule, &law, &stress).unwrap();
        let plain = integrator::run(&problem, 11, 0, 64).unwrap();
        for (g, r) in got.iter().zip(&plain) {
            assert_eq!(&g.result, r);
            assert_eq!(g.result.t_bd.unwrap().to_bits(), r.t_bd.unwrap().to_bits());
            assert!(!g.draw.extrinsic);
        }
    }

    #[test]
    fn thickness_variation_leaves_the_defect_sequence_alone() {
        // With only the thickness varied every cell's rate is scaled by one
        // factor, so ln t_BD shifts by exactly -ln(rate ratio) per sample:
        // the variates (the defect sequence) are the plain run's.
        let law = Cubic::new();
        let spec = PopulationSpec {
            thickness_spread: 0.05,
            ..PopulationSpec::none()
        };
        let p = pop(spec, &law, 5);
        let base = pop(PopulationSpec::none(), &law, 5).run(3, 0, 200).unwrap();
        let var = p.run(3, 0, 200).unwrap();
        for (b, v) in base.iter().zip(&var) {
            let shifted = law.rate(&drive())
                / law.rate(&Drive::new(300.0).with_field(E0 / v.draw.thickness_ratio));
            let want = b.result.t_bd.unwrap() * shifted;
            let got = v.result.t_bd.unwrap();
            assert!((got - want).abs() <= 1e-9 * want, "{got} vs {want}");
        }
    }

    #[test]
    fn thickness_spread_broadens_by_the_rate_law_prediction() {
        // ln t_BD,i = ln t_BD,0,i + n ln r_i, so over N samples the extra
        // variance of ln t_BD is n^2 Var(ln r) with Var(ln r) = sigma_t^2 (1 +
        // O(sigma_t^2)). The sample variance of N draws has relative standard
        // error sqrt(2 / (N - 1)); the test allows four of them.
        let law = Cubic::new();
        let sigma = 0.02;
        let n = 4000u64;
        let spec = PopulationSpec {
            thickness_spread: sigma,
            ..PopulationSpec::none()
        };
        let base = ln_t(&pop(PopulationSpec::none(), &law, 4).run(5, 0, n).unwrap());
        let var = ln_t(&pop(spec, &law, 4).run(5, 0, n).unwrap());
        let diff: Vec<f64> = var.iter().zip(&base).map(|(a, b)| a - b).collect();
        let predicted = (N_EXP * sigma).powi(2);
        let tol = 4.0 * (2.0 / (n as f64 - 1.0)).sqrt();
        let got = variance(&diff);
        assert!(
            (got / predicted - 1.0).abs() < tol + 3.0 * sigma * sigma,
            "extra variance {got} vs predicted {predicted} (tol {tol})"
        );
        // And the population is wider than the plain one by about that much.
        assert!(variance(&var) > variance(&base));
    }

    #[test]
    fn bit_identical_on_1_2_and_8_threads() {
        let law = Cubic::new();
        let spec = PopulationSpec {
            thickness_spread: 0.03,
            area_spread: 0.1,
            edge_spread: 0.1,
            roughness: 0.02,
            extrinsic_fraction: 0.2,
            extrinsic_thinning: 0.1,
        };
        let p = pop(spec, &law, 8);
        let bits = assert_identical_across_threads(&[1, 2, 8], || {
            p.run(9, 0, 64)
                .unwrap()
                .iter()
                .map(|s| {
                    (
                        s.result.t_bd.map(f64::to_bits),
                        s.draw.lateral_cells,
                        s.draw.extrinsic,
                    )
                })
                .collect::<Vec<_>>()
        });
        assert_eq!(bits.len(), 64);
    }

    #[test]
    fn extrinsic_fraction_is_recovered_within_binomial_error() {
        let law = Cubic::new();
        let (f, n) = (0.2, 4000u64);
        let spec = PopulationSpec {
            extrinsic_fraction: f,
            extrinsic_thinning: 0.1,
            ..PopulationSpec::none()
        };
        let s = pop(spec, &law, 3).run(21, 0, n).unwrap();
        let ext = s.iter().filter(|x| x.draw.extrinsic).count() as f64;
        let se = (f * (1.0 - f) / n as f64).sqrt();
        assert!((ext / n as f64 - f).abs() < 4.0 * se, "{ext}");
        // Extrinsic samples fail earlier (thinned: field x 1/0.9).
        let ff = failure_fractions(&s, &[]);
        assert_eq!(ff.intrinsic_count + ff.extrinsic_count, s.len());
    }

    #[test]
    fn all_extrinsic_equals_the_plain_run_at_the_thinned_field() {
        let law = Cubic::new();
        let spec = PopulationSpec {
            extrinsic_fraction: 1.0,
            extrinsic_thinning: 0.25,
            ..PopulationSpec::none()
        };
        let p = pop(spec, &law, 4);
        let got = p.run(2, 0, 16).unwrap();
        let stress = integrator::ConstantStress(Drive::new(300.0).with_field(E0 / 0.75));
        let problem = Problem::new(p.lattice, p.rule, &law, &stress).unwrap();
        let plain = integrator::run(&problem, 2, 0, 16).unwrap();
        for (g, r) in got.iter().zip(&plain) {
            assert!(g.draw.extrinsic);
            assert_eq!(&g.result, r);
        }
    }

    #[test]
    fn roughness_and_edge_enhancement_never_delay_breakdown() {
        let law = Cubic::new();
        let base = pop(PopulationSpec::none(), &law, 6).run(4, 0, 100).unwrap();
        for spec in [
            PopulationSpec {
                roughness: 0.05,
                ..PopulationSpec::none()
            },
            PopulationSpec {
                edge_spread: 0.3,
                ..PopulationSpec::none()
            },
        ] {
            let got = pop(spec, &law, 6).run(4, 0, 100).unwrap();
            let mut earlier = 0;
            for (b, g) in base.iter().zip(&got) {
                let (b, g) = (b.result.t_bd.unwrap(), g.result.t_bd.unwrap());
                assert!(g <= b * (1.0 + 1e-12), "{g} > {b}");
                earlier += usize::from(g < b);
            }
            assert!(earlier > 50, "only {earlier} samples moved");
        }
    }

    #[test]
    fn area_varies_the_lateral_cells_and_edge_cases_refuse() {
        let law = Cubic::new();
        let spec = PopulationSpec {
            area_spread: 0.1,
            ..PopulationSpec::none()
        };
        let s = pop(spec, &law, 30).run(8, 0, 50).unwrap();
        let cells: std::collections::HashSet<_> =
            s.iter().map(|x| x.draw.lateral_cells.unwrap()).collect();
        assert!(cells.len() > 3);
        for x in &s {
            let n = f64::from(x.draw.lateral_cells.unwrap());
            assert_eq!(x.draw.area_ratio, (n / 30.0).powi(2));
        }
        // Very large spread: refused at construction, not clamped.
        for bad in [
            PopulationSpec {
                thickness_spread: 0.2,
                ..PopulationSpec::none()
            },
            PopulationSpec {
                area_spread: 0.2,
                ..PopulationSpec::none()
            },
            PopulationSpec {
                roughness: 0.2,
                ..PopulationSpec::none()
            },
        ] {
            assert!(matches!(
                bad.validate(),
                Err(PopulationError::SpreadTooLarge { .. })
            ));
        }
        let bad = PopulationSpec {
            extrinsic_fraction: 1.5,
            ..PopulationSpec::none()
        };
        assert!(matches!(
            bad.validate(),
            Err(PopulationError::BadParameter { .. })
        ));
    }

    #[test]
    fn draws_are_bounded_and_do_not_use_the_defect_streams() {
        assert_ne!(domain_seed(7, DOMAIN_SAMPLE), 7);
        assert_ne!(
            domain_seed(7, DOMAIN_SAMPLE),
            domain_seed(7, DOMAIN_ROUGHNESS)
        );
        let spec = PopulationSpec {
            thickness_spread: 0.1,
            ..PopulationSpec::none()
        };
        for s in 0..20_000 {
            let r = spec.draw(1, s).thickness_ratio;
            assert!(r > 0.0 && (r - 1.0).abs() <= 0.1 * Z_MAX);
        }
    }

    #[test]
    fn failure_fractions_by_mode() {
        let law = Cubic::new();
        let spec = PopulationSpec {
            extrinsic_fraction: 0.5,
            extrinsic_thinning: 0.3,
            ..PopulationSpec::none()
        };
        let s = pop(spec, &law, 4).run(6, 0, 400).unwrap();
        let tmax = s.iter().map(|x| x.result.t_bd.unwrap()).fold(0.0, f64::max);
        let ff = failure_fractions(&s, &[0.0, tmax * 1.01]);
        assert_eq!(ff.combined, vec![Some(0.0), Some(1.0)]);
        assert_eq!(ff.intrinsic, vec![Some(0.0), Some(1.0)]);
        // Thinned samples are earlier on average: at the median of all the
        // extrinsic fraction failed exceeds the intrinsic one.
        let mut t: Vec<f64> = s.iter().map(|x| x.result.t_bd.unwrap()).collect();
        t.sort_by(f64::total_cmp);
        let ff = failure_fractions(&s, &[t[t.len() / 2]]);
        assert!(ff.extrinsic[0].unwrap() > ff.intrinsic[0].unwrap());
        let f = ff.extrinsic_count as f64 / s.len() as f64;
        let mix = (1.0 - f) * ff.intrinsic[0].unwrap() + f * ff.extrinsic[0].unwrap();
        assert!((mix - ff.combined[0].unwrap()).abs() < 1e-12);
        assert!(failure_fractions(&[], &[1.0]).combined == vec![None]);
    }
}

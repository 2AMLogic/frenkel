//! The M8 stack cases: the case parameters, the test rate law and the checks
//! shared by `crates/frenkel/tests/stack_weibull.rs`, `stack_interlayer.rs`,
//! `stack_determinism.rs`, `multi_electrode_stack.rs` and the validation
//! report ([`crate::validation_report`]).
//!
//! Sources, all of them derivations, none a digitised curve or simulator
//! output: the product rule `S_stack(t) = prod_i S_i(t)` for independent
//! layers (a textbook result of weakest-link statistics,
//! `docs/design/m8-stacks.md`, section 3), the thin-layer field share
//! `E_0 = V eps_1 / (eps_1 t_0 + eps_0 t_1)` of clause (c)
//! (`docs/design/m8-stacks.md`, section 6) and the series capacitor divider
//! of a floating plate (`docs/design/m3-fields.md`). Clause (c) is a
//! direction only: the thin-layer fraction rises as its permittivity falls,
//! and no number is taken from the literature. Every input is illustrative
//! (`Source::Assumed`); rows: `docs/data-provenance.md`, "`stack` test inputs
//! (#212)" and "M3 multi-electrode stack test inputs".

use crate::fieldmap::conductors::{Conductor, Plane};
use crate::fieldmap::multi_electrode::{multi_electrode_map, MultiElectrodeSpec};
use crate::fields::EPS0;
use crate::integrator;
use crate::kinetics::{Drive, DriveKind, GenerationRate, NamedParameter, Validity};
use crate::lattice::{Lattice, NeighbourRule};
use crate::numerics::linear::line_fit;
use crate::parameter::{Parameter, Source};
use crate::stack::{run, Stack, StackLayer};
use crate::stats::weibull::weibull_plot;
use crate::testing::{on_threads, DEFAULT_THREAD_COUNTS};

/// Exponent `n` of the test rate law `(E / 1 GV/m)^n` per second. A stub, not
/// a physics model (`docs/design/m8-stacks.md`, section 3).
pub const EXPONENT: f64 = 4.0;
/// Applied voltage of the stack cases, in V.
pub const VOLTAGE: f64 = 5.0;
/// Temperature of the stack cases, in K.
pub const TEMPERATURE: f64 = 300.0;
/// Columns per lateral side of every layer (`SIDE x SIDE` columns).
pub const SIDE: u32 = 6;
/// Samples per Monte Carlo run of the survival, curvature and interlayer
/// cases.
pub const SAMPLES: u64 = 4000;
/// Seed of the bilayer stack run (`docs/design/m8-stacks.md`, section 3).
pub const STACK_SEED: u64 = 212_001;
/// Seed of the independent single-layer run of the thick layer
/// (`docs/design/m8-stacks.md`, section 3).
pub const LAYER_SEED: u64 = 212_002;
/// Seed of the interlayer sweep's stack runs (`docs/design/m8-stacks.md`,
/// section 6).
pub const SWEEP_SEED: u64 = 240_001;
/// Seed of the interlayer sweep's independent thick-layer run
/// (`docs/design/m8-stacks.md`, section 6).
pub const THICK_SEED: u64 = 240_002;
/// Largest accepted |z| of a survival difference, in standard errors
/// (`docs/design/m8-stacks.md`, section 3).
pub const Z_MAX: f64 = 4.0;
/// Smallest accepted rise of the Weibull plot slope from the 2-20 % to the
/// 80-98 % range of the failures (`docs/design/m8-stacks.md`, section 3).
pub const CURVATURE_MIN: f64 = 1.0;
/// Largest accepted difference between measured and predicted plot slope
/// (`docs/design/m8-stacks.md`, section 3).
pub const SLOPE_TOL: f64 = 0.15;
/// The ends of the interlayer sweep must differ by more than this many
/// standard errors (`docs/design/m8-stacks.md`, section 6).
pub const RISE_Z_MIN: f64 = 4.0;
/// The thin layer's relative permittivity along the interlayer sweep, from
/// the strongest thin layer to the weakest (`docs/design/m8-stacks.md`,
/// section 6). The per-cell rate ratio `g(E_0) / g(E_1) = (EPS_THICK /
/// eps_0)^4` runs from 1/256 to 0.62.
pub const EPS_SWEEP: [f64; 5] = [32.0, 24.0, 16.0, 12.0, 9.0];
/// Relative permittivity of the thick layer of the interlayer sweep
/// (`docs/design/m8-stacks.md`, section 6).
pub const EPS_THICK: f64 = 8.0;
/// Cells across the thick layer in the main interlayer sweep
/// (`docs/design/m8-stacks.md`, section 6).
pub const THICK_CELLS: u32 = 4;
/// Relative permittivities of the floating-plate stack's four layers, plate
/// layer (index 1) included (its own entry is unused): `docs/design/m3-fields.md`.
pub const FLOATING_EPS: [f64; 4] = [3.9, 1.0, 7.5, 7.5];
/// Applied voltage of the floating-plate stack, in V (`docs/design/m3-fields.md`).
pub const FLOATING_V: f64 = 1.2;
/// Columns per lateral side of the floating-plate stack
/// (`docs/design/m3-fields.md`).
pub const FLOATING_N: u32 = 4;
/// Relative tolerance of the floating-plate divider: the plate fills a whole
/// layer, the problem is exactly 1-D and only solver rounding remains
/// (`docs/design/m3-fields.md`).
pub const DIVIDER_TOL: f64 = 1e-9;
/// Samples per determinism run (`docs/architecture.md`, "Parallelism model").
pub const DETERMINISM_SAMPLES: u64 = 256;
/// Seeds of the determinism runs (`docs/architecture.md`, "Parallelism
/// model").
pub const DETERMINISM_SEEDS: [u64; 3] = [0, 1, u64::MAX];

/// Edge of a cell, in m (`docs/data-provenance.md`, "`stack` test inputs").
const CELL: f64 = 1.0e-9;

/// Why a check could not be evaluated (a library call failed).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StackCheckError(pub String);

fn err(what: &str, e: impl std::fmt::Debug) -> StackCheckError {
    StackCheckError(format!("{what}: {e:?}"))
}

fn assumed(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

/// `lateral x lateral` columns of `layers` cells of 1 nm.
///
/// # Panics
///
/// Never for positive arguments.
#[must_use]
pub fn lattice(lateral: u32, layers: u32) -> Lattice {
    let side = f64::from(lateral) * CELL;
    Lattice::from_parameters(
        assumed(CELL, "m"),
        assumed(side * side, "m^2"),
        assumed(f64::from(layers) * CELL, "m"),
    )
    .expect("valid lattice")
}

/// The per-cell rate `(E / 1 GV/m)^EXPONENT`, in 1/s, at `field` (V/m): the
/// test stub law of every stack case.
#[must_use]
pub fn rate_of(field: f64) -> f64 {
    (field / 1.0e9).powf(EXPONENT)
}

/// The stub law as a [`GenerationRate`]: `rate = (E / 1 GV/m)^4` per second,
/// a field power law, not a physics model.
#[derive(Debug, Clone, Copy)]
pub struct PowerLaw {
    params: [NamedParameter; 1],
}

impl PowerLaw {
    /// The stub law.
    #[must_use]
    pub fn new() -> Self {
        Self {
            params: [NamedParameter {
                name: "lambda_ref",
                parameter: assumed(1.0, "1/s"),
            }],
        }
    }
}

impl Default for PowerLaw {
    fn default() -> Self {
        Self::new()
    }
}

impl GenerationRate for PowerLaw {
    fn name(&self) -> &'static str {
        "field power-law stub"
    }
    fn drive_kind(&self) -> DriveKind {
        DriveKind::Field
    }
    fn rate(&self, d: &Drive) -> f64 {
        rate_of(d.field.expect("checked"))
    }
    fn is_separable(&self) -> bool {
        true
    }
    fn parameters(&self) -> &[NamedParameter] {
        &self.params
    }
    fn validity(&self) -> Validity {
        Validity::UNBOUNDED
    }
}

/// A thin layer of 1 cell (permittivity 8) on a layer of 4 cells (4).
fn bilayer() -> [StackLayer; 2] {
    [
        StackLayer {
            lattice: lattice(SIDE, 1),
            eps_r: 8.0,
        },
        StackLayer {
            lattice: lattice(SIDE, 4),
            eps_r: 4.0,
        },
    ]
}

fn survival(sorted: &[f64], t: f64) -> f64 {
    let below = sorted.partition_point(|&x| x <= t);
    1.0 - below as f64 / sorted.len() as f64
}

fn se(s: f64, n: usize) -> f64 {
    (s * (1.0 - s) / n as f64).sqrt()
}

/// Least-squares slope of `y` on `x`.
fn slope(pts: &[(f64, f64)]) -> Result<f64, StackCheckError> {
    let (x, y): (Vec<f64>, Vec<f64>) = pts.iter().copied().unzip();
    line_fit(&x, &y)
        .map(|f| f.slope)
        .ok_or_else(|| StackCheckError("slope: line fit failed".to_owned()))
}

/// What the bilayer Monte Carlo gives against the product rule.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BilayerResult {
    /// Largest `|z|` of the stack survival against the product of the layer
    /// survivals, over the quantiles 0.05, 0.1, 0.25, 0.5, 0.75, 0.9 and
    /// 0.95; compared with [`Z_MAX`].
    pub max_z: f64,
    /// Measured rise of the Weibull plot slope from the 2-20 % to the 80-98 %
    /// range of the failures; compared with [`CURVATURE_MIN`].
    pub slope_rise: f64,
    /// The same rise for the product-rule prediction.
    pub predicted_slope_rise: f64,
    /// Larger of the two |measured - predicted| plot slopes (low range, high
    /// range); compared with [`SLOPE_TOL`].
    pub slope_gap: f64,
}

/// The bilayer Monte Carlo against the product rule
/// `S_stack = S_a S_b` (`docs/design/m8-stacks.md`, section 3).
///
/// The thin layer is exact (`S_a = exp(-N g t)`); the thick one is a
/// single-layer Monte Carlo under [`LAYER_SEED`], never the stack's own
/// samples. Runs `2 * SAMPLES` samples.
///
/// # Errors
///
/// [`StackCheckError`] if a library call fails.
pub fn bilayer_result() -> Result<BilayerResult, StackCheckError> {
    let law = PowerLaw::new();
    let layers = bilayer();
    let stack = Stack::new(
        &layers,
        NeighbourRule::Face,
        &law,
        VOLTAGE,
        TEMPERATURE,
        f64::INFINITY,
    )
    .map_err(|e| err("bilayer stack", e))?;
    let lambda_a = f64::from(SIDE * SIDE) * rate_of(stack.layer_fields()[0]);
    let times = |v: Vec<Option<f64>>| -> Result<Vec<f64>, StackCheckError> {
        let mut t = v
            .into_iter()
            .map(|t| t.ok_or_else(|| StackCheckError("a sample did not break down".to_owned())))
            .collect::<Result<Vec<f64>, _>>()?;
        t.sort_by(f64::total_cmp);
        Ok(t)
    };
    let t_stack = times(
        run(&stack, STACK_SEED, 0, SAMPLES)
            .map_err(|e| err("bilayer run", e))?
            .into_iter()
            .map(|s| s.t_bd)
            .collect(),
    )?;
    let problems = stack.problems().map_err(|e| err("bilayer problems", e))?;
    let t_thick = times(
        integrator::run(&problems[1], LAYER_SEED, 0, SAMPLES)
            .map_err(|e| err("thick-layer run", e))?
            .into_iter()
            .map(|s| s.t_bd)
            .collect(),
    )?;

    let n = SAMPLES as usize;
    let mut max_z = 0.0_f64;
    for q in [0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95] {
        let t = t_stack[(q * n as f64) as usize];
        let s_stack = survival(&t_stack, t);
        let s_a = (-lambda_a * t).exp();
        let s_b = survival(&t_thick, t);
        let predicted = s_a * s_b;
        // The thin layer is exact; the thick one carries its own error.
        let e = (se(s_stack, n).powi(2) + (s_a * se(s_b, n)).powi(2)).sqrt();
        max_z = max_z.max(((s_stack - predicted) / e).abs());
    }

    let plot = weibull_plot(&t_stack, &[]).map_err(|e| err("weibull plot", e))?;
    let (mut low, mut high, mut low_pred, mut high_pred) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for pt in &plot {
        let (Some(f), Some(y)) = (pt.f, pt.ln_neg_ln_1mf) else {
            continue;
        };
        let s_b = survival(&t_thick, pt.x);
        if s_b <= 0.0 {
            continue;
        }
        let y_pred = (lambda_a * pt.x - s_b.ln()).ln();
        if (0.02..=0.2).contains(&f) {
            low.push((pt.ln_x, y));
            low_pred.push((pt.ln_x, y_pred));
        } else if (0.8..=0.98).contains(&f) {
            high.push((pt.ln_x, y));
            high_pred.push((pt.ln_x, y_pred));
        }
    }
    if low.len() <= n / 10 || high.len() <= n / 10 {
        return Err(StackCheckError(
            "too few plot points in the low or high range".to_owned(),
        ));
    }
    let (s_lo, s_hi) = (slope(&low)?, slope(&high)?);
    let (p_lo, p_hi) = (slope(&low_pred)?, slope(&high_pred)?);
    Ok(BilayerResult {
        max_z,
        slope_rise: s_hi - s_lo,
        predicted_slope_rise: p_hi - p_lo,
        slope_gap: (s_lo - p_lo).abs().max((s_hi - p_hi).abs()),
    })
}

/// The interlayer sweep's bilayer: a one-cell thin layer of permittivity
/// `eps_0` on a thick layer of `thick_cells` cells and [`EPS_THICK`].
fn sweep_stack(law: &PowerLaw, eps_0: f64, thick_cells: u32) -> Result<Stack<'_>, StackCheckError> {
    let layers = [
        StackLayer {
            lattice: lattice(SIDE, 1),
            eps_r: eps_0,
        },
        StackLayer {
            lattice: lattice(SIDE, thick_cells),
            eps_r: EPS_THICK,
        },
    ];
    Stack::new(
        &layers,
        NeighbourRule::Face,
        law,
        VOLTAGE,
        TEMPERATURE,
        f64::INFINITY,
    )
    .map_err(|e| err("interlayer stack", e))
}

/// What the interlayer sweep gives (clause (c), direction only).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct InterlayerResult {
    /// Samples that break down in the thin layer at one point of the sweep
    /// but not at a later (weaker) one, over every pair of points. Exactly
    /// zero, since every point shares the seed.
    pub monotone_violations: usize,
    /// Rise of the thin-layer fraction from the first to the last point of
    /// the sweep, in standard errors; compared with [`RISE_Z_MIN`].
    pub rise_z: f64,
}

/// The thin-layer fraction along the interlayer sweep
/// (`docs/design/m8-stacks.md`, section 6): per-sample monotonicity and the
/// rise between the ends. Runs `EPS_SWEEP.len() * SAMPLES` samples.
///
/// # Errors
///
/// [`StackCheckError`] if a library call fails or a sample is censored.
pub fn interlayer_result() -> Result<InterlayerResult, StackCheckError> {
    let law = PowerLaw::new();
    let mut sweep: Vec<Vec<Option<usize>>> = Vec::new();
    for &eps_0 in &EPS_SWEEP {
        let s = sweep_stack(&law, eps_0, THICK_CELLS)?;
        let layers: Vec<Option<usize>> = run(&s, SWEEP_SEED, 0, SAMPLES)
            .map_err(|e| err("interlayer run", e))?
            .into_iter()
            .map(|r| r.layer)
            .collect();
        if layers.iter().any(Option::is_none) {
            return Err(StackCheckError(
                "a sample was censored without an end time".to_owned(),
            ));
        }
        sweep.push(layers);
    }
    let mut monotone_violations = 0;
    for i in 0..sweep.len() {
        for j in i + 1..sweep.len() {
            monotone_violations += sweep[i]
                .iter()
                .zip(&sweep[j])
                .filter(|&(&a, &b)| a == Some(0) && b != Some(0))
                .count();
        }
    }
    let fraction = |layers: &[Option<usize>]| {
        let n = layers.len() as f64;
        let f = layers.iter().filter(|&&l| l == Some(0)).count() as f64 / n;
        (f, (f * (1.0 - f) / n).sqrt())
    };
    let (lo, se_lo) = fraction(&sweep[0]);
    let (hi, se_hi) = fraction(&sweep[sweep.len() - 1]);
    // The fractions share variates and are positively correlated, so the sum
    // of their variances overstates the variance of the difference.
    let rise_z = (hi - lo) / (se_lo.powi(2) + se_hi.powi(2)).sqrt();
    Ok(InterlayerResult {
        monotone_violations,
        rise_z,
    })
}

/// Every cell of layer `z`.
fn layer_cells(l: &Lattice, z: u32) -> Vec<u32> {
    let (nx, ny, _) = l.dims();
    (0..ny)
        .flat_map(|y| (0..nx).map(move |x| (x, y)))
        .map(|(x, y)| l.index(x, y, z).expect("cell in range"))
        .collect()
}

/// Relative difference between the potential of a neutral floating plate in
/// layer 1 of four and the series capacitor divider `V c_top / (c_top +
/// c_bot)` (`docs/design/m3-fields.md`): `d_top` = 1 nm (permittivity 3.9),
/// `d_bot` = 2 nm (7.5). Compared with [`DIVIDER_TOL`].
///
/// # Errors
///
/// [`StackCheckError`] if the field map fails.
pub fn floating_plate_divider_error() -> Result<f64, StackCheckError> {
    let l = lattice(FLOATING_N, 4);
    let conductors = vec![
        Conductor::driven("top", FLOATING_V).with_plane(Plane::Top),
        Conductor::floating("plate", 0.0).with_cells(layer_cells(&l, 1)),
        Conductor::driven("bottom", 0.0).with_plane(Plane::Bottom),
    ];
    let spec = MultiElectrodeSpec::new(l, FLOATING_EPS.to_vec(), conductors);
    let map = multi_electrode_map(&spec).map_err(|e| err("floating-plate map", e))?;
    let c_top = EPS0 * 3.9 / CELL;
    let c_bot = EPS0 * 7.5 / (2.0 * CELL);
    let v_f = FLOATING_V * c_top / (c_top + c_bot);
    Ok((map.potentials()[1] - v_f).abs() / v_f.abs())
}

/// Number of samples (over [`DETERMINISM_SEEDS`]) of the bilayer run that
/// differ in a bit between the first of [`DEFAULT_THREAD_COUNTS`] and any
/// other: `t_BD`, the first layer to break down and each layer's `t_BD`
/// (`docs/architecture.md`, "Parallelism model").
///
/// # Errors
///
/// [`StackCheckError`] if a library call fails.
pub fn determinism_differences() -> Result<usize, StackCheckError> {
    let law = PowerLaw::new();
    let layers = bilayer();
    let stack = Stack::new(
        &layers,
        NeighbourRule::Face,
        &law,
        VOLTAGE,
        TEMPERATURE,
        f64::INFINITY,
    )
    .map_err(|e| err("determinism stack", e))?;
    let bits = |t: Option<f64>| t.map_or(u64::MAX, f64::to_bits);
    let mut differing = 0;
    for seed in DETERMINISM_SEEDS {
        let rows_on = |threads: usize| {
            on_threads(threads, || {
                run(&stack, seed, 0, DETERMINISM_SAMPLES).map(|rs| {
                    rs.into_iter()
                        .map(|s| {
                            (
                                s.sample,
                                s.layer,
                                bits(s.t_bd),
                                s.layer_results
                                    .iter()
                                    .map(|r| bits(r.t_bd))
                                    .collect::<Vec<u64>>(),
                            )
                        })
                        .collect::<Vec<_>>()
                })
            })
            .map_err(|e| err("determinism run", e))
        };
        let reference = rows_on(DEFAULT_THREAD_COUNTS[0])?;
        for &threads in &DEFAULT_THREAD_COUNTS[1..] {
            let rows = rows_on(threads)?;
            differing += reference.iter().zip(&rows).filter(|(a, b)| a != b).count();
            differing += reference.len().abs_diff(rows.len());
        }
    }
    Ok(differing)
}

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
//!
//! The coaxial cylindrical cases (#774) are the same kind of check on the
//! radial solve of [`crate::fields`] (issue #752) and the radial sub-slab
//! hazards of [`crate::stack`] (issue #754): Gauss's law in a charge-free
//! shell stack, the closed form `C/L = 2 pi eps0 / S` derived in the `fields`
//! module documentation, the first-order approach to the planar stack
//! (`docs/design/m8-stacks.md`, section 14) and the thread determinism of the
//! radial path. Row: "Coaxial cylindrical validation inputs (#774)". The
//! fixtures are those of
//! `crates/frenkel/src/fields.rs` (`coaxial_multilayer_matches_closed_form_and_conservation`,
//! `coaxial_large_radius_sweep_converges_to_planar_at_first_order`),
//! `crates/frenkel/tests/stack_radial.rs`
//! (`field_driven_median_approaches_the_planar_result_at_first_order`) and
//! `crates/frenkel/tests/conduction_stack.rs`
//! (`radial_current_densities_converge_to_planar_at_first_order`), at a
//! report-sized budget.

use crate::conduction::{Conduction, ConductionLayer, DirectTunnelling, PotentialProfile};
use crate::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE};
#[cfg(feature = "fieldmap")]
use crate::fieldmap::conductors::{Conductor, Plane};
#[cfg(feature = "fieldmap")]
use crate::fieldmap::multi_electrode::{multi_electrode_map, MultiElectrodeSpec};
use crate::fields::{self, Geometry, Layer, EPS0};
use crate::integrator;
use crate::integrator_validation::TestLaw;
use crate::lattice::{Lattice, NeighbourRule};
use crate::numerics::linear::line_fit;
use crate::parameter::{unit, Parameter, Source};
use crate::stack::{run, Stack, StackLayer, StackSample};
use crate::stats::weibull::weibull_plot;
use crate::testing::{on_threads, rel_err, DEFAULT_THREAD_COUNTS};
use std::f64::consts::TAU;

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

/// Why a check could not be evaluated (a library call failed or its output was invalid).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StackCheckError(pub String);

fn err(what: &str, e: impl std::fmt::Debug) -> StackCheckError {
    StackCheckError(format!("{what}: {e:?}"))
}

/// `lateral x lateral` columns of `layers` cells of 1 nm.
///
/// # Panics
///
/// Never for positive arguments.
#[must_use]
pub fn lattice(lateral: u32, layers: u32) -> Lattice {
    crate::testing::lattice_with(CELL, lateral, layers).expect("valid lattice")
}

/// The per-cell rate `(E / 1 GV/m)^EXPONENT`, in 1/s, at `field` (V/m): the
/// test stub law of every stack case.
#[must_use]
pub fn rate_of(field: f64) -> f64 {
    (field / 1.0e9).powf(EXPONENT)
}

/// The stub law as a [`GenerationRate`](crate::kinetics::GenerationRate): `rate = (E / 1 GV/m)^4` per second,
/// a field power law, not a physics model. Its field scaling is left
/// undeclared (`General`), so the stack runs take the per-cell path.
#[must_use]
pub fn power_law() -> TestLaw {
    TestLaw::power_law(EXPONENT, 1.0e9, 1.0).undeclared_scaling()
}

/// A thin layer of 1 cell (permittivity 8) on a layer of 4 cells (4): the
/// bilayer of [`bilayer_result`].
#[must_use]
pub fn bilayer() -> [StackLayer; 2] {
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

/// Empirical survival `P(T > t)` of the ascending `sorted` times.
#[must_use]
pub fn survival(sorted: &[f64], t: f64) -> f64 {
    let below = sorted.partition_point(|&x| x <= t);
    1.0 - below as f64 / sorted.len() as f64
}

/// Binomial standard error of a survival estimate `s` from `n` samples.
#[must_use]
pub fn se(s: f64, n: usize) -> f64 {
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
    let law = power_law();
    let layers = bilayer();
    let stack = Stack::new(
        &layers,
        NeighbourRule::Face,
        &[&law, &law],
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
fn sweep_stack(law: &TestLaw, eps_0: f64, thick_cells: u32) -> Result<Stack<'_>, StackCheckError> {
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
        &[law, law],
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
    let law = power_law();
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
#[cfg(feature = "fieldmap")]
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
#[cfg(feature = "fieldmap")]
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
/// other. Compares the sample index, `t_BD`, the first layer to break down,
/// and each layer's `t_BD` and defect count (`docs/architecture.md`,
/// "Parallelism model").
///
/// # Errors
///
/// [`StackCheckError`] if the `parallel` feature is disabled or a library call fails.
pub fn determinism_differences() -> Result<usize, StackCheckError> {
    let law = power_law();
    let stack = Stack::new(
        &bilayer(),
        NeighbourRule::Face,
        &[&law, &law],
        VOLTAGE,
        TEMPERATURE,
        f64::INFINITY,
    )
    .map_err(|e| err("determinism stack", e))?;
    differing_samples(&stack)
}

/// Count sample differences against the first thread count for each seed.
fn differing_samples(stack: &Stack<'_>) -> Result<usize, StackCheckError> {
    if !cfg!(feature = "parallel") {
        return Err(StackCheckError(
            "comparing stack samples across thread counts requires the parallel feature".to_owned(),
        ));
    }
    let mut differing = 0;
    for seed in DETERMINISM_SEEDS {
        let rows_on = |threads: usize| {
            on_threads(threads, || run(stack, seed, 0, DETERMINISM_SAMPLES))
                .map_err(|e| err("determinism run", e))
        };
        let reference = rows_on(DEFAULT_THREAD_COUNTS[0])?;
        for &threads in &DEFAULT_THREAD_COUNTS[1..] {
            let rows = rows_on(threads)?;
            differing += count_sample_differences(&reference, &rows);
        }
    }
    Ok(differing)
}

fn count_sample_differences(reference: &[StackSample], rows: &[StackSample]) -> usize {
    let layer_values = |r: &integrator::SampleResult| (r.t_bd.map(f64::to_bits), r.defects);
    let changed = reference
        .iter()
        .zip(rows)
        .filter(|(a, b)| {
            a.sample != b.sample
                || a.layer != b.layer
                || a.t_bd.map(f64::to_bits) != b.t_bd.map(f64::to_bits)
                || a.layer_results
                    .iter()
                    .map(layer_values)
                    .ne(b.layer_results.iter().map(layer_values))
        })
        .count();
    changed + reference.len().abs_diff(rows.len())
}

// ---- Coaxial cylindrical shells (#774) ----

/// The electrostatics report stack, inner to outer: the five-layer test stack
/// of `crates/frenkel/src/fields.rs` (`docs/data-provenance.md`, "Example
/// layer thicknesses and relative permittivities"), four permittivity jumps.
pub const COAXIAL_STACK: [Layer; 5] = [
    Layer::new(1.0e-9, 3.9),
    Layer::new(2.5e-9, 25.0),
    Layer::new(0.7e-9, 7.5),
    Layer::new(4.0e-9, 11.7),
    Layer::new(1.5e-9, 80.0),
];
/// Applied voltage of the electrostatics report stack, in V, on the inner
/// electrode.
pub const COAXIAL_VOLTAGE: f64 = 2.3;
/// Inner radius of the electrostatics report stack, in m: about its total
/// thickness of 9.7 nm, so the closed form differs from the planar one by
/// `O(1)`.
pub const COAXIAL_R_INNER: f64 = 10.0e-9;
/// Largest accepted relative jump of `r eps E` across a shell boundary, and
/// relative error of `C/L` against the closed form: rounding of `ln_1p`
/// against `ln` of the ratio, a few ulp.
pub const COAXIAL_REL_TOL: f64 = 1.0e-12;
/// Largest accepted difference between the sum of the shell drops and the
/// applied voltage, in V: rounding of five sums and products.
pub const COAXIAL_VOLTAGE_TOL: f64 = 1.0e-12;
/// `r_inner / d` of the planar-limit sweep, `d` the total stack thickness:
/// the capacitance per area `(C/L) / (2 pi r_inner)` approaches the planar
/// `C/A` as `d / r_inner` falls (`fields` module documentation, "Coaxial
/// cylindrical model").
pub const COAXIAL_PLANAR_RADII: [f64; 5] = [10.0, 1.0e2, 1.0e3, 1.0e4, 1.0e5];
/// Largest accepted relative error of the capacitance per area, per unit
/// `d / r_inner`, over [`COAXIAL_PLANAR_RADII`]
/// (`coaxial_large_radius_sweep_converges_to_planar_at_first_order` bounds
/// it by `2 d / r_inner`).
pub const COAXIAL_FIRST_ORDER_FACTOR: f64 = 2.0;

/// What the coaxial solve gives against Gauss's law and the closed form.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoaxialElectrostaticsResult {
    /// Largest relative jump of `r eps_j E_j(r)` across the `N - 1` shell
    /// boundaries; compared with [`COAXIAL_REL_TOL`].
    pub displacement_jump: f64,
    /// The sum of the reported shell drops, in V; compared with the applied
    /// voltage within [`COAXIAL_VOLTAGE_TOL`].
    pub voltage_sum: f64,
    /// `|C/L - C_closed| / C_closed` with
    /// `C_closed = 2 pi eps0 / sum_i ln(r_{i+1} / r_i) / eps_i` from the radii
    /// themselves; compared with [`COAXIAL_REL_TOL`].
    pub capacitance_error: f64,
    /// Largest relative error of the capacitance per area
    /// `(C/L) / (2 pi r_inner)` against the planar `C/A`, per unit
    /// `d / r_inner`, over [`COAXIAL_PLANAR_RADII`]; compared with
    /// [`COAXIAL_FIRST_ORDER_FACTOR`].
    pub planar_error_per_order: f64,
}

/// The coaxial solve against Gauss's law and the closed forms (`fields`
/// module documentation, "Coaxial cylindrical model"): the radial
/// displacement `r eps_j E_j(r)` is conserved across every shell boundary of
/// a charge-free stack, the shell drops sum to the applied voltage, `C/L`
/// equals `2 pi eps0 / sum_i ln(r_{i+1} / r_i) / eps_i` with the logarithms
/// taken of the radii rather than through `ln_1p`, and the capacitance per
/// area `(C/L) / (2 pi r_inner)` approaches the planar `C/A` in proportion
/// to `d / r_inner`. Calls [`fields::solve_coaxial_stack_uncharged`] and
/// [`fields::solve_stack_uncharged`]; no Monte Carlo.
///
/// # Errors
///
/// [`StackCheckError`] if a solve fails or a measurement is missing or invalid.
pub fn coaxial_electrostatics_result() -> Result<CoaxialElectrostaticsResult, StackCheckError> {
    let fe = |what: &'static str| move |e: fields::FieldError| err(what, e);
    let r_param = |r: f64| Parameter::assumed(r, unit::LENGTH);
    let layers = &COAXIAL_STACK;
    let v = COAXIAL_VOLTAGE;
    let sol = fields::solve_coaxial_stack_uncharged(layers, r_param(COAXIAL_R_INNER), v)
        .map_err(fe("coaxial solve"))?;

    let displacement_jump = coaxial_displacement_jump(&sol)?;

    // The independent closed form from the radii r_0, r_1, ..., r_n.
    let (mut radii, mut r) = (vec![COAXIAL_R_INNER], COAXIAL_R_INNER);
    for l in layers {
        r += l.thickness;
        radii.push(r);
    }
    let s: f64 = layers
        .iter()
        .zip(radii.windows(2))
        .map(|(l, w)| (w[1] / w[0]).ln() / l.eps_r)
        .sum();
    let c_closed = TAU * EPS0 / s;
    let capacitance_error = rel_err(sol.capacitance_per_length, c_closed);

    let planar = fields::solve_stack_uncharged(layers, v).map_err(fe("planar solve"))?;
    let d: f64 = layers.iter().map(|l| l.thickness).sum();
    let capacitances_per_area = COAXIAL_PLANAR_RADII
        .iter()
        .map(|&ratio| {
            let r_inner = ratio * d;
            fields::solve_coaxial_stack_uncharged(layers, r_param(r_inner), v)
                .map(|far| far.capacitance_per_length / (TAU * r_inner))
                .map_err(fe("coaxial planar-limit solve"))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let planar_error_per_order =
        coaxial_planar_limit_error(planar.capacitance_per_area, &capacitances_per_area)?;

    Ok(CoaxialElectrostaticsResult {
        displacement_jump,
        voltage_sum: sol.voltage_drop.iter().sum(),
        capacitance_error,
        planar_error_per_order,
    })
}

fn coaxial_displacement_jump(sol: &fields::CoaxialStackSolution) -> Result<f64, StackCheckError> {
    let layers = &COAXIAL_STACK;
    let interfaces = layers.len() - 1;
    let radii = layers.len() + 1;
    if sol.interface_field.len() != interfaces || sol.shell_radii.len() != radii {
        return Err(StackCheckError(format!(
            "coaxial displacement: expected {interfaces} interface fields and {radii} shell radii, got {} and {}",
            sol.interface_field.len(),
            sol.shell_radii.len(),
        )));
    }

    let mut largest = 0.0_f64;
    for (i, (field, pair)) in sol
        .interface_field
        .iter()
        .zip(layers.windows(2))
        .enumerate()
    {
        let r = sol.shell_radii[i + 1];
        let below = r * pair[0].eps_r * field.below;
        let above = r * pair[1].eps_r * field.above;
        let error = rel_err(below, above);
        if !(below.is_finite() && above.is_finite() && error.is_finite()) {
            return Err(StackCheckError(format!(
                "coaxial displacement: non-finite value at interface {}",
                i + 1,
            )));
        }
        largest = largest.max(error);
    }
    Ok(largest)
}

fn coaxial_planar_limit_error(
    planar_capacitance_per_area: f64,
    capacitances_per_area: &[f64],
) -> Result<f64, StackCheckError> {
    let expected = COAXIAL_PLANAR_RADII.len();
    if capacitances_per_area.len() != expected {
        return Err(StackCheckError(format!(
            "coaxial planar limit: expected {expected} capacitances, got {}",
            capacitances_per_area.len(),
        )));
    }

    let mut largest = 0.0_f64;
    for (&c_area, ratio) in capacitances_per_area.iter().zip(COAXIAL_PLANAR_RADII) {
        let error = rel_err(c_area, planar_capacitance_per_area) * ratio;
        if !(c_area.is_finite() && planar_capacitance_per_area.is_finite() && error.is_finite()) {
            return Err(StackCheckError(format!(
                "coaxial planar limit: non-finite value at r_inner / d = {ratio}",
            )));
        }
        largest = largest.max(error);
    }
    Ok(largest)
}

/// Cells through the shell of the radial Monte Carlo report fixture, each of
/// the 1 nm cell edge; the shell is `4 nm` of relative permittivity 4.
pub const COAXIAL_SHELL_CELLS: u32 = 4;
/// Relative permittivity of the shell of the radial Monte Carlo report
/// fixture.
pub const COAXIAL_SHELL_EPS: f64 = 4.0;
/// Inner radius of the near case, in total thicknesses `d`: equal to the
/// thickness, so the field at the inner electrode is `1 / ln 2` times the
/// planar one and that at the outer electrode `1 / (2 ln 2)`.
pub const COAXIAL_NEAR_RADIUS: f64 = 1.0;
/// Inner radius of the far case, in total thicknesses: `d / r_inner = 0.01`,
/// the planar limit at first order.
pub const COAXIAL_FAR_RADIUS: f64 = 100.0;
/// Smallest accepted relative drop of the median time to breakdown at
/// [`COAXIAL_NEAR_RADIUS`] below the planar median.
pub const COAXIAL_MEDIAN_DROP_MIN: f64 = 0.1;
/// Largest accepted relative difference of the median time to breakdown at
/// [`COAXIAL_FAR_RADIUS`] from the planar median.
pub const COAXIAL_MEDIAN_REL_TOL: f64 = 0.01;
/// Seed of the radial Monte Carlo report runs.
pub const COAXIAL_SEED: u64 = 774_001;

/// The radial Monte Carlo report fixture: one shell of [`COAXIAL_SHELL_CELLS`]
/// cells, [`SIDE`] columns per side, at [`VOLTAGE`] and [`TEMPERATURE`].
fn coaxial_shell() -> [StackLayer; 1] {
    [StackLayer {
        lattice: lattice(SIDE, COAXIAL_SHELL_CELLS),
        eps_r: COAXIAL_SHELL_EPS,
    }]
}

/// The radial Monte Carlo report fixture, planar (`r_inner` `None`) or
/// coaxial around `r_inner` (in m).
fn coaxial_fixture(law: &TestLaw, r_inner: Option<f64>) -> Result<Stack<'_>, StackCheckError> {
    let layers = coaxial_shell();
    let stack = Stack::new(
        &layers,
        NeighbourRule::Face,
        &[law],
        VOLTAGE,
        TEMPERATURE,
        f64::INFINITY,
    )
    .map_err(|e| err("coaxial stack", e))?;
    match r_inner {
        None => Ok(stack),
        Some(r) => stack
            .with_geometry(Geometry::coaxial_cylindrical(Parameter::assumed(
                r,
                unit::LENGTH,
            )))
            .map_err(|e| err("coaxial geometry", e)),
    }
}

/// The median of the breakdown times of `samples` (`sorted[n / 2]` of the
/// ascending times); every sample must have broken down.
fn median_time(samples: &[StackSample]) -> Result<f64, StackCheckError> {
    let mut times: Vec<f64> = samples
        .iter()
        .map(|s| {
            s.t_bd
                .ok_or_else(|| StackCheckError("a sample did not break down".to_owned()))
        })
        .collect::<Result<_, _>>()?;
    if times.is_empty() {
        return Err(StackCheckError("the run returned no samples".to_owned()));
    }
    times.sort_by(f64::total_cmp);
    Ok(times[times.len() / 2])
}

/// What the radial Monte Carlo gives against the planar stack.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoaxialMedianResult {
    /// `t_coaxial / t_planar - 1` of the medians at [`COAXIAL_NEAR_RADIUS`]:
    /// negative, and below `-COAXIAL_MEDIAN_DROP_MIN`.
    pub near: f64,
    /// `t_coaxial / t_planar - 1` of the medians at [`COAXIAL_FAR_RADIUS`]:
    /// compared with [`COAXIAL_MEDIAN_REL_TOL`] in absolute value.
    pub far: f64,
}

/// The radial per-layer Monte Carlo against the planar stack
/// (`docs/design/m8-stacks.md`, section 14, "Convergence to planar"): the
/// same shell, law, voltage, temperature, reference area (the lattice's, on
/// the inner electrode), seed and sample indices in both geometries, so the
/// two runs share their variates. The field-sensitive stub law
/// `(E / 1 GV/m)^4` makes the higher field at the inner electrode dominate
/// at the small radius. Runs `3 * SAMPLES` samples of [`SIDE`] x [`SIDE`] x
/// [`COAXIAL_SHELL_CELLS`] cells.
///
/// # Errors
///
/// [`StackCheckError`] if a library call fails or a sample is censored.
pub fn coaxial_median_result() -> Result<CoaxialMedianResult, StackCheckError> {
    let law = power_law();
    let d = f64::from(COAXIAL_SHELL_CELLS) * CELL;
    let median_at = |r_inner: Option<f64>| -> Result<f64, StackCheckError> {
        let stack = coaxial_fixture(&law, r_inner)?;
        let samples = run(&stack, COAXIAL_SEED, 0, SAMPLES).map_err(|e| err("coaxial run", e))?;
        median_time(&samples)
    };
    let t_planar = median_at(None)?;
    let ratio = |r: f64| median_at(Some(r)).map(|t| t / t_planar - 1.0);
    Ok(CoaxialMedianResult {
        near: ratio(COAXIAL_NEAR_RADIUS * d)?,
        far: ratio(COAXIAL_FAR_RADIUS * d)?,
    })
}

/// Number of samples (over [`DETERMINISM_SEEDS`]) of the coaxial run at
/// [`COAXIAL_NEAR_RADIUS`] that differ in a bit between the first of
/// [`DEFAULT_THREAD_COUNTS`] and any other. Compares the same sample fields
/// as [`determinism_differences`]. The path is the radial sub-slab hazards of
/// `docs/design/m8-stacks.md`, section 14 (`Path::PerCellHazards`).
///
/// # Errors
///
/// [`StackCheckError`] if the `parallel` feature is disabled or a library call fails.
pub fn coaxial_determinism_differences() -> Result<usize, StackCheckError> {
    let law = power_law();
    let d = f64::from(COAXIAL_SHELL_CELLS) * CELL;
    let stack = coaxial_fixture(&law, Some(COAXIAL_NEAR_RADIUS * d))?;
    differing_samples(&stack)
}

/// Thickness of the tunnelling shell of the current-density report case, in m.
pub const COAXIAL_TUNNELLING_THICKNESS: f64 = 4.0e-9;
/// Relative permittivity of the tunnelling shell of the current-density
/// report case.
pub const COAXIAL_TUNNELLING_EPS: f64 = 3.9;
/// Barrier offset of the tunnelling shell of the current-density report
/// case, in eV.
pub const COAXIAL_BARRIER_EV: f64 = 3.0;
/// Effective mass of the tunnelling shell of the current-density report
/// case, in units of `m0`.
pub const COAXIAL_MASS_RATIO: f64 = 0.5;
/// Electrode Fermi energy of the direct-tunnelling mechanism of the
/// current-density report case, in eV.
pub const COAXIAL_FERMI_EV: f64 = 5.0;
/// Inner-injecting bias of the current-density report case, in V: negative,
/// so the inner electrode is the cathode and the current density is referred
/// to `r_inner`.
pub const COAXIAL_TUNNELLING_VOLTAGE: f64 = -1.0;
/// Inner radius of the near current-density case, in shell thicknesses.
pub const COAXIAL_CURRENT_NEAR_RADIUS: f64 = 1.0;
/// Inner radius of the far current-density case, in shell thicknesses: the
/// difference from the planar current density is `O(L / r_inner)`, and below
/// [`COAXIAL_CURRENT_REL_TOL`] here.
pub const COAXIAL_CURRENT_FAR_RADIUS: f64 = 320.0;
/// Smallest accepted relative rise of the current density at the injecting
/// inner surface at [`COAXIAL_CURRENT_NEAR_RADIUS`] over the planar one.
pub const COAXIAL_CURRENT_RISE_MIN: f64 = 0.25;
/// Largest accepted relative difference of the current density at
/// [`COAXIAL_CURRENT_FAR_RADIUS`] from the planar one.
pub const COAXIAL_CURRENT_REL_TOL: f64 = 0.01;

/// What the radial direct-tunnelling current gives against the planar stack.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoaxialCurrentResult {
    /// `J_inner / J_planar - 1` at [`COAXIAL_CURRENT_NEAR_RADIUS`]; above
    /// [`COAXIAL_CURRENT_RISE_MIN`].
    pub near: f64,
    /// `J_inner / J_planar - 1` at [`COAXIAL_CURRENT_FAR_RADIUS`]; compared
    /// with [`COAXIAL_CURRENT_REL_TOL`] in absolute value.
    pub far: f64,
}

/// The radial direct-tunnelling current density against the planar one
/// (`docs/design/m4-conduction.md`, section 18): one shell of
/// [`COAXIAL_TUNNELLING_THICKNESS`] under the inner-injecting bias
/// [`COAXIAL_TUNNELLING_VOLTAGE`], so the reference surface of the radial
/// current density is the inner electrode
/// ([`PotentialProfile::cathode_radius`] is `r_inner`). The inner boundary
/// has the higher field and the thinner barrier, so the current rises at the
/// small radius, and it approaches the planar result as `L / r_inner` falls
/// (`radial_current_densities_converge_to_planar_at_first_order`). No Monte
/// Carlo.
///
/// # Errors
///
/// [`StackCheckError`] if a library call fails.
pub fn coaxial_current_result() -> Result<CoaxialCurrentResult, StackCheckError> {
    let ce = |what: &'static str| move |e: crate::conduction::ConductionError| err(what, e);
    let fe = |what: &'static str| move |e: fields::FieldError| err(what, e);
    let layer = ConductionLayer::from_ev(
        Layer::new(COAXIAL_TUNNELLING_THICKNESS, COAXIAL_TUNNELLING_EPS),
        COAXIAL_BARRIER_EV,
        Source::Assumed,
        COAXIAL_MASS_RATIO,
        Source::Assumed,
    )
    .map_err(ce("tunnelling layer"))?;
    let layers = [layer];
    let dt = DirectTunnelling::new(
        Parameter::assumed(COAXIAL_FERMI_EV * ELEMENTARY_CHARGE.value(), unit::ENERGY),
        Parameter::assumed(ELECTRON_MASS.value(), unit::MASS),
    )
    .map_err(ce("direct tunnelling"))?;
    let v = COAXIAL_TUNNELLING_VOLTAGE;
    let planar = PotentialProfile::new(
        &layers,
        &fields::solve_stack_uncharged(&[layer.layer()], v).map_err(fe("planar solve"))?,
    )
    .map_err(ce("planar profile"))?;
    let j_planar = dt
        .current_density(&planar, &[], TEMPERATURE)
        .map_err(ce("planar current"))?;
    let j_inner = |ratio: f64| -> Result<f64, StackCheckError> {
        let r_inner = ratio * COAXIAL_TUNNELLING_THICKNESS;
        let sol = fields::solve_coaxial_stack_uncharged(
            &[layer.layer()],
            Parameter::assumed(r_inner, unit::LENGTH),
            v,
        )
        .map_err(fe("coaxial solve"))?;
        let radial = PotentialProfile::coaxial(&layers, &sol).map_err(ce("radial profile"))?;
        if radial.cathode_radius() != Some(r_inner) {
            return Err(StackCheckError(format!(
                "the cathode is not the inner electrode: {:?}",
                radial.cathode_radius()
            )));
        }
        dt.current_density(&radial, &[], TEMPERATURE)
            .map_err(ce("radial current"))
    };
    let ratio = |r: f64| j_inner(r).map(|j| j / j_planar - 1.0);
    Ok(CoaxialCurrentResult {
        near: ratio(COAXIAL_CURRENT_NEAR_RADIUS)?,
        far: ratio(COAXIAL_CURRENT_FAR_RADIUS)?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(not(feature = "parallel"))]
    #[test]
    fn thread_determinism_helpers_report_parallel_is_unavailable() {
        for result in [determinism_differences(), coaxial_determinism_differences()] {
            assert!(result.unwrap_err().0.contains("parallel feature"));
        }
    }

    #[test]
    fn coaxial_determinism_counts_a_changed_layer_defect_count() {
        let law = power_law();
        let radius = COAXIAL_NEAR_RADIUS * f64::from(COAXIAL_SHELL_CELLS) * CELL;
        let stack = coaxial_fixture(&law, Some(radius)).unwrap();
        let reference = run(&stack, DETERMINISM_SEEDS[0], 0, 2).unwrap();
        let mut rows = reference.clone();
        assert_eq!(count_sample_differences(&reference, &rows), 0);

        rows[0].layer_results[0].defects += 1;
        assert_eq!(count_sample_differences(&reference, &rows), 1);
    }

    #[test]
    fn coaxial_displacement_requires_every_interface_and_finite_values() {
        let sol = fields::solve_coaxial_stack_uncharged(
            &COAXIAL_STACK,
            Parameter::assumed(COAXIAL_R_INNER, unit::LENGTH),
            COAXIAL_VOLTAGE,
        )
        .unwrap();
        assert!(coaxial_displacement_jump(&sol).unwrap() <= COAXIAL_REL_TOL);

        let mut missing = sol.clone();
        missing.interface_field.clear();
        assert!(coaxial_displacement_jump(&missing).is_err());

        let mut missing = sol.clone();
        missing.shell_radii.pop();
        assert!(coaxial_displacement_jump(&missing).is_err());

        let mut invalid = sol;
        invalid.interface_field[0].below = f64::NAN;
        assert!(coaxial_displacement_jump(&invalid).is_err());

        invalid.interface_field[0].below = f64::INFINITY;
        invalid.interface_field[0].above = f64::INFINITY;
        assert!(coaxial_displacement_jump(&invalid).is_err());
    }

    #[test]
    fn coaxial_planar_limit_requires_every_radius_and_finite_errors() {
        let values = [1.0; COAXIAL_PLANAR_RADII.len()];
        assert_eq!(coaxial_planar_limit_error(1.0, &values).unwrap(), 0.0);
        assert!(coaxial_planar_limit_error(1.0, &values[1..]).is_err());

        let mut invalid = values;
        invalid[0] = f64::NAN;
        assert!(coaxial_planar_limit_error(1.0, &invalid).is_err());
        invalid.fill(f64::NAN);
        assert!(coaxial_planar_limit_error(1.0, &invalid).is_err());
    }
}

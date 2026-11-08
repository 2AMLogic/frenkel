//! Weakening the interlayer moves the breakdown into it (M8, clause c;
//! `docs/design/m8-stacks.md`, section 6).
//!
//! The thin layer (layer 0, one cell, in the interlayer's place) has its
//! relative permittivity `eps_0` lowered through `Stack::new` while the thick
//! layer (layer 1, `eps_r` 8) is unchanged. A lower `eps_0` puts a larger
//! share of the voltage across the thin layer (`E_0 = V eps_1 / (eps_1 t_0 +
//! eps_0 t_1)` rises and `E_1` falls), so it is weaker. The test counts the
//! samples whose first layer to break down (`StackSample::layer`) is the thin
//! layer. Every run is without an end time, so no sample is censored and the
//! denominator is all samples; a censored sample (`layer == None`) would be
//! left out of it.
//!
//! All sweep points run under the same seed, so they share their random
//! variates: each cell's variate is the same at every point and only the
//! rates change. With one separable law under constant stress, a layer's
//! time to breakdown scales as `1 / g` in every sample, so lowering `eps_0`
//! moves `t_0` earlier and `t_1` later sample by sample. "Thin layer first"
//! can then only switch from false to true along the sweep, and the test
//! asserts that exactly, per sample. Adjacent fractions are therefore
//! positively correlated, not independent.
//!
//! References:
//!
//! - one-cell thin layer on a one-cell thick layer: both are exponential, and
//!   the fraction is exactly `g(E_0) / (g(E_0) + g(E_1))`, with no Monte
//!   Carlo error on the reference side;
//! - one-cell thin layer on the four-cell thick layer: `P(layer 0 first) =
//!   int f_0 S_1 dt` for independent layers, with `f_0 = lambda_0
//!   exp(-lambda_0 t)` exact (`lambda_0 = N g_0`), which is `E[1 -
//!   exp(-lambda_0 T_1)]` over the thick layer's time to breakdown `T_1`.
//!   `T_1` comes from a single-layer Monte Carlo of the thick layer at the
//!   same field under a **different seed**, never from the stack's own
//!   samples.
//!
//! No comparison is made with Bersuker et al. (IEDM 2008), whose full text
//! was not read: only the direction (the interlayer controls the breakdown)
//! is cited, from the abstract. All inputs are illustrative and `assumed`
//! (`docs/data-provenance.md`, "stack test inputs").

mod common;
#[path = "common/interlayer.rs"]
mod interlayer;

use frenkel::integrator;
use frenkel::stack;
use interlayer::{lambda_0, rate_of, PowerLaw, EPS_THICK, THICK_CELLS};

/// The thin layer's relative permittivity, from the strongest thin layer to
/// the weakest. The per-cell rate ratio `g(E_0) / g(E_1) = (EPS_THICK /
/// eps_0)^4` runs from 1/256 to 0.62, a factor of 160.
const EPS_SWEEP: [f64; 5] = [32.0, 24.0, 16.0, 12.0, 9.0];
const SAMPLES: u64 = 4000;
const STACK_SEED: u64 = 240_001;
const THICK_SEED: u64 = 240_002;
/// Largest accepted |z| of the Monte Carlo against a reference.
const Z_MAX: f64 = 4.0;
/// The ends of the sweep must differ by more than this many standard errors.
const RISE_Z_MIN: f64 = 4.0;

/// The first layer to break down in each sample, at each point of the sweep.
fn first_layers(law: &PowerLaw, thick_cells: u32) -> Vec<Vec<Option<usize>>> {
    EPS_SWEEP
        .iter()
        .map(|&eps_0| {
            let s = interlayer::stack(law, eps_0, thick_cells, f64::INFINITY);
            let layers: Vec<Option<usize>> = stack::run(&s, STACK_SEED, 0, SAMPLES)
                .unwrap()
                .into_iter()
                .map(|r| r.layer)
                .collect();
            assert!(
                layers.iter().all(Option::is_some),
                "no end time: nothing is censored"
            );
            layers
        })
        .collect()
}

/// Fraction of the samples that broke down in the thin layer, and its
/// binomial standard error.
fn fraction(layers: &[Option<usize>]) -> (f64, f64) {
    let n = layers.len() as f64;
    let f = layers.iter().filter(|&&l| l == Some(0)).count() as f64 / n;
    (f, (f * (1.0 - f) / n).sqrt())
}

/// Every sample that breaks down in the thin layer at one point of the sweep
/// does so at every later (weaker) point, so the count never falls.
fn assert_monotone_per_sample(sweep: &[Vec<Option<usize>>]) {
    for i in 0..sweep.len() {
        for j in i + 1..sweep.len() {
            let violations = sweep[i]
                .iter()
                .zip(&sweep[j])
                .filter(|&(&a, &b)| a == Some(0) && b != Some(0))
                .count();
            assert_eq!(
                violations, 0,
                "eps_0 {} -> {}: {violations} samples left the thin layer",
                EPS_SWEEP[i], EPS_SWEEP[j]
            );
        }
    }
    let counts: Vec<usize> = sweep
        .iter()
        .map(|l| l.iter().filter(|&&x| x == Some(0)).count())
        .collect();
    println!("thin-layer counts along the sweep: {counts:?}");
    assert!(counts.windows(2).all(|w| w[0] <= w[1]), "{counts:?}");
}

#[test]
fn a_lower_thin_layer_eps_r_raises_its_field_share() {
    let law = PowerLaw::new();
    let fields: Vec<[f64; 2]> = EPS_SWEEP
        .iter()
        .map(|&eps_0| {
            let s = interlayer::stack(&law, eps_0, THICK_CELLS, f64::INFINITY);
            [s.layer_fields()[0], s.layer_fields()[1]]
        })
        .collect();
    for w in fields.windows(2) {
        assert!(w[1][0] > w[0][0] && w[1][1] < w[0][1], "{w:?}");
    }
    // E_0 / E_1 = EPS_THICK / eps_0 for the uncharged stack.
    for (f, &eps_0) in fields.iter().zip(&EPS_SWEEP) {
        let ratio = f[0] / f[1];
        assert!((ratio / (EPS_THICK / eps_0) - 1.0).abs() < 1e-12, "{ratio}");
    }
    let ratio = |f: &[f64; 2]| rate_of(f[0]) / rate_of(f[1]);
    let span = ratio(&fields[fields.len() - 1]) / ratio(&fields[0]);
    assert!(span > 10.0, "rate ratio spans a factor of {span}");
}

#[test]
fn the_thin_layer_fraction_rises_as_its_eps_r_falls() {
    let law = PowerLaw::new();
    let sweep = first_layers(&law, THICK_CELLS);
    assert_monotone_per_sample(&sweep);
    // The ends also differ beyond noise. The two fractions share variates
    // and are positively correlated, so the sum of their variances
    // overstates the variance of the difference: the test is conservative.
    let (lo, se_lo) = fraction(&sweep[0]);
    let (hi, se_hi) = fraction(&sweep[sweep.len() - 1]);
    let rise = (hi - lo) / (se_lo.powi(2) + se_hi.powi(2)).sqrt();
    assert!(rise > RISE_Z_MIN, "ends: {lo} -> {hi}, rise = {rise}");
    // The sweep covers both regimes, so the rise is not a saturated edge.
    assert!(lo < 0.5 && hi > 0.5, "{lo} {hi}");
}

#[test]
fn one_cell_on_one_cell_matches_the_exact_ratio() {
    let law = PowerLaw::new();
    let sweep = first_layers(&law, 1);
    assert_monotone_per_sample(&sweep);
    for (layers, &eps_0) in sweep.iter().zip(&EPS_SWEEP) {
        let s = interlayer::stack(&law, eps_0, 1, f64::INFINITY);
        let (g0, g1) = (rate_of(s.layer_fields()[0]), rate_of(s.layer_fields()[1]));
        let exact = g0 / (g0 + g1);
        let (f, _) = fraction(layers);
        // The reference is exact: the binomial error of the exact p alone.
        let se = (exact * (1.0 - exact) / layers.len() as f64).sqrt();
        let z = (f - exact) / se;
        println!("one/one eps_0 = {eps_0}: thin fraction {f:.4}, exact {exact:.4}, z = {z:.2}");
        assert!(
            z.abs() < Z_MAX,
            "eps_0 {eps_0}: {f} vs exact {exact}, z = {z}"
        );
    }
}

#[test]
fn the_thin_layer_fraction_matches_the_closed_form() {
    let law = PowerLaw::new();
    let sweep = first_layers(&law, THICK_CELLS);
    for (layers, &eps_0) in sweep.iter().zip(&EPS_SWEEP) {
        let s = interlayer::stack(&law, eps_0, THICK_CELLS, f64::INFINITY);
        let problems = s.problems().unwrap();
        // The thick layer alone, at its field in this stack, under its own seed.
        let thick: Vec<f64> = integrator::run(&problems[1], THICK_SEED, 0, SAMPLES)
            .unwrap()
            .into_iter()
            .map(|r| r.t_bd.expect("no end time: every sample breaks down"))
            .collect();
        let n = thick.len() as f64;
        let l0 = lambda_0(&s);
        let terms: Vec<f64> = thick.iter().map(|&t| 1.0 - (-l0 * t).exp()).collect();
        let predicted = terms.iter().sum::<f64>() / n;
        let var = terms.iter().map(|x| (x - predicted).powi(2)).sum::<f64>() / (n - 1.0);
        let se_pred = (var / n).sqrt();
        let (f, se) = fraction(layers);
        // The stack run and the thick-layer run are independent.
        let z = (f - predicted) / (se.powi(2) + se_pred.powi(2)).sqrt();
        println!(
            "eps_0 = {eps_0}: thin fraction {f:.4} +- {se:.4}, closed form {predicted:.4} +- {se_pred:.4}, z = {z:.2}"
        );
        assert!(
            z.abs() < Z_MAX,
            "eps_0 {eps_0}: {f} vs {predicted}, z = {z}"
        );
    }
}

//! Weakening the interlayer moves the breakdown into it (M8, clause c;
//! `docs/design/m8-stacks.md`, section 6).
//!
//! The interlayer (layer 0, one cell thick) has its rate prefactor `c_0`
//! scaled over more than a decade while the high-k layer (layer 1, four
//! cells) is unchanged, and the test counts the samples whose first layer to
//! break down (`StackSample::layer`) is the interlayer. Every run is without
//! an end time, so no sample is censored and the denominator is all samples;
//! a censored sample (`layer == None`) would be left out of it.
//!
//! The reference is `P(layer 0 first) = int f_0 S_1 dt` for independent
//! layers, with the interlayer exact (`f_0 = lambda_0 exp(-lambda_0 t)`,
//! `lambda_0 = N g_0`), which is `E[1 - exp(-lambda_0 T_1)]` over the high-k
//! layer's time to breakdown `T_1`. `T_1` comes from a single-layer Monte
//! Carlo under a **different seed**, never from the stack's own samples.
//!
//! No comparison is made with Bersuker et al. (IEDM 2008), whose full text
//! was not read: only the direction (the interlayer controls the breakdown)
//! is cited, from the abstract. All inputs are illustrative and `assumed`
//! (`docs/data-provenance.md`, "stack test inputs").

mod common;
#[path = "common/interlayer.rs"]
mod interlayer;

use frenkel::integrator;
use frenkel::rng::run_samples;
use frenkel::stack;
use interlayer::Interlayer;

/// The interlayer prefactors `c_0` (the high-k layer's is 1): a decade and a
/// half, from an interlayer much stronger than the high-k layer to a much
/// weaker one.
const PREFACTORS: [f64; 5] = [0.1, 0.3, 1.0, 3.0, 10.0];
const SAMPLES: u64 = 4000;
const STACK_SEED: u64 = 240_001;
const THICK_SEED: u64 = 240_002;
/// Largest accepted |z| of the Monte Carlo against the closed form.
const Z_MAX: f64 = 4.0;
/// The ends of the sweep must differ by more than this many standard errors.
const RISE_Z_MIN: f64 = 4.0;
/// A step of the sweep may fall by at most this many standard errors of the
/// difference of its two fractions (they are independent binomial estimates,
/// so adjacent steps close together are allowed to be within noise).
const STEP_FALL_Z_MAX: f64 = 2.0;

struct Point {
    c0: f64,
    /// Fraction of the samples that broke down in the interlayer.
    fraction: f64,
    se: f64,
    /// The closed form and its standard error.
    predicted: f64,
    se_pred: f64,
}

/// Sorted-agnostic `t_BD` of the high-k layer alone, under its own seed.
fn thick_times() -> Vec<f64> {
    let model = Interlayer::new(1.0, f64::INFINITY);
    let problems = model.problems();
    integrator::run(&problems[1], THICK_SEED, 0, SAMPLES)
        .unwrap()
        .into_iter()
        .map(|s| s.t_bd.expect("no end time: every sample breaks down"))
        .collect()
}

fn sweep() -> Vec<Point> {
    let thick = thick_times();
    let n = thick.len() as f64;
    PREFACTORS
        .iter()
        .map(|&c0| {
            let model = Interlayer::new(c0, f64::INFINITY);
            let problems = model.problems();
            let layers: Vec<Option<usize>> = run_samples(0, SAMPLES, |s| {
                stack::run_sample(&problems, STACK_SEED, s).layer
            })
            .unwrap();
            let broke = layers.iter().filter(|l| l.is_some()).count();
            assert_eq!(broke as u64, SAMPLES, "no end time: nothing is censored");
            let k = layers.iter().filter(|&&l| l == Some(0)).count() as f64;
            let fraction = k / broke as f64;
            let se = (fraction * (1.0 - fraction) / broke as f64).sqrt();

            let lambda_0 = model.lambda_0(c0);
            let terms: Vec<f64> = thick.iter().map(|&t| 1.0 - (-lambda_0 * t).exp()).collect();
            let predicted = terms.iter().sum::<f64>() / n;
            let var = terms.iter().map(|x| (x - predicted).powi(2)).sum::<f64>() / (n - 1.0);
            let se_pred = (var / n).sqrt();
            println!(
                "c0 = {c0}: interlayer fraction {fraction:.4} +- {se:.4}, closed form {predicted:.4} +- {se_pred:.4}"
            );
            Point {
                c0,
                fraction,
                se,
                predicted,
                se_pred,
            }
        })
        .collect()
}

#[test]
fn the_interlayer_fraction_rises_as_the_interlayer_weakens() {
    let pts = sweep();
    // Adjacent steps may be within noise: a step passes unless the fraction
    // falls by more than STEP_FALL_Z_MAX standard errors of the difference.
    for w in pts.windows(2) {
        let se = (w[0].se.powi(2) + w[1].se.powi(2)).sqrt();
        let z = (w[1].fraction - w[0].fraction) / se;
        assert!(
            z > -STEP_FALL_Z_MAX,
            "c0 {} -> {}: fraction {} -> {}, z = {z}",
            w[0].c0,
            w[1].c0,
            w[0].fraction,
            w[1].fraction
        );
    }
    let (lo, hi) = (&pts[0], &pts[pts.len() - 1]);
    let se = (lo.se.powi(2) + hi.se.powi(2)).sqrt();
    let rise = (hi.fraction - lo.fraction) / se;
    assert!(
        rise > RISE_Z_MIN,
        "ends: {} -> {}, rise = {rise} standard errors",
        lo.fraction,
        hi.fraction
    );
    // The sweep covers both regimes, so the rise is not a saturated edge.
    assert!(lo.fraction < 0.5 && hi.fraction > 0.5);
}

#[test]
fn the_interlayer_fraction_matches_the_closed_form() {
    for pt in sweep() {
        let err = (pt.se.powi(2) + pt.se_pred.powi(2)).sqrt();
        let z = (pt.fraction - pt.predicted) / err;
        assert!(
            z.abs() < Z_MAX,
            "c0 {}: Monte Carlo {}, closed form {}, z = {z}",
            pt.c0,
            pt.fraction,
            pt.predicted
        );
    }
}

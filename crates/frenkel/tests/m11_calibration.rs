//! M11 clause (c), first slice: a Bayesian fit of `λ_ref` on synthetic data
//! (`docs/design/m11-calibration.md`).
//!
//! Under a uniform, time-constant stress the breakdown time of a sample is
//! `t_BD = S / λ_ref`, where `S` is the time at `λ_ref = 1` for the same
//! random numbers. The likelihood of `λ_ref` therefore needs the law of `S`,
//! estimated once, and no Monte Carlo inside the sampler. This file shows
//!
//! 1. the scaling through `integrator::run` (and that a time-varying stress
//!    breaks it);
//! 2. a grid posterior in `ln λ_ref` from synthetic, right-censored times at
//!    a known `λ_ref`, whose 95 % credible interval contains the maximum
//!    likelihood value, the `stats::weibull::fit` value and the true value;
//! 3. that the posterior summary is bit-identical on 1, 2 and 8 threads.
//!
//! The geometry, law constants, seeds and sample sizes are illustrative and
//! `assumed` (`docs/data-provenance.md`). One seed is one replicate: this is
//! a demonstration of the method, not a coverage study (that is
//! `docs/reports/m11-coverage.md`).

mod common;

use frenkel::integrator::{run, ConstantStress, Problem, Stress};
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::kinetics::Drive;
use frenkel::lattice::NeighbourRule;
use frenkel::stats::weibull;
use frenkel::testing::assert_f64_bits_identical_across_threads;

const E_REF: f64 = 1.0e9;
const G: f64 = 5.0e9;
const LAMBDA_TRUE: f64 = 3.7e-3;
const SIDE: u32 = 6;
/// Samples that estimate the law of `S` (one run, at `λ_ref = 1`).
const REF_SAMPLES: u64 = 1000;
const REF_SEED: u64 = 11;
/// Synthetic data: samples drawn at `LAMBDA_TRUE`, from an independent seed.
const DATA_SAMPLES: u64 = 120;
const DATA_SEED: u64 = 12;
/// Type I censoring: runs still intact at this quantile of the true law
/// are stopped there.
const CENSOR_QUANTILE: f64 = 0.85;
/// Grid in `ln λ_ref`: `GRID` points over `± HALF_WIDTH` around the start.
const GRID: usize = 4001;
const HALF_WIDTH: f64 = 1.5;

/// `t_BD` of `count` samples of the 1/E law at `lambda_ref`, constant field
/// `E_REF` (so the rate is `lambda_ref`).
fn times(lambda_ref: f64, seed: u64, count: u64) -> Vec<f64> {
    let law = OneOverE::new(lambda_ref, E_REF, G);
    let s = ConstantStress(Drive::new(300.0).with_field(E_REF));
    let p = Problem::new(common::lattice(SIDE, SIDE), NeighbourRule::Face, &law, &s).unwrap();
    run(&p, seed, 0, count)
        .unwrap()
        .iter()
        .map(|r| r.t_bd.expect("constant stress always breaks down"))
        .collect()
}

#[test]
fn lambda_ref_is_a_pure_time_scale_under_constant_stress() {
    let base = times(1.0e-2, 5, 32);
    for c in [0.25, 3.0, 40.0] {
        let scaled = times(c * 1.0e-2, 5, 32);
        for (a, b) in base.iter().zip(&scaled) {
            assert!(
                common::rel(c * b, *a) < 1e-9,
                "c = {c}: c*t(c*lambda) = {} vs t(lambda) = {a}",
                c * b
            );
        }
    }
}

/// A field that ramps in time, `E(t) = E_REF (1 + t / tau)`. Not a pure
/// scale: the clock `tau` does not scale with `λ_ref`.
struct RampStress {
    tau: f64,
}

impl Stress for RampStress {
    fn drive(&self, t: f64, _defects: u32) -> Drive {
        Drive::new(300.0).with_field(E_REF * (1.0 + t / self.tau))
    }
    fn is_piecewise_constant(&self) -> bool {
        false
    }
}

#[test]
fn a_time_varying_stress_is_not_a_pure_scale() {
    let lambda0 = 1.0e-2;
    let c = 4.0;
    let stress = RampStress { tau: 1.0 / lambda0 };
    let t = |lambda: f64| -> Vec<f64> {
        let law = OneOverE::new(lambda, E_REF, G);
        let p = Problem::new(
            common::lattice(SIDE, SIDE),
            NeighbourRule::Face,
            &law,
            &stress,
        )
        .unwrap();
        run(&p, 5, 0, 32)
            .unwrap()
            .iter()
            .map(|r| r.t_bd.unwrap())
            .collect()
    };
    let base = t(lambda0);
    let scaled = t(c * lambda0);
    let worst = base
        .iter()
        .zip(&scaled)
        .map(|(a, b)| common::rel(c * b, *a))
        .fold(0.0_f64, f64::max);
    assert!(worst > 0.05, "ramp looked like a pure scale: {worst}");
}

/// Posterior summary of `λ_ref` (all in `λ_ref` units, not `ln`).
#[derive(Debug, Clone, Copy)]
struct Summary {
    ml: f64,
    lo: f64,
    hi: f64,
    mean: f64,
}

impl Summary {
    fn flat(&self) -> [f64; 4] {
        [self.ml, self.lo, self.hi, self.mean]
    }
}

/// `ln L(λ)` of `data` (`(time, censored)`), with `S ~ Weibull(β_S, η_S)` so
/// that `t = S / λ ~ Weibull(β_S, η_S / λ)`.
fn log_lik(data: &[(f64, bool)], beta_s: f64, eta_s: f64, lambda: f64) -> f64 {
    let scale = eta_s / lambda;
    data.iter()
        .map(|&(t, censored)| {
            let z = (t / scale).powf(beta_s);
            if censored {
                -z
            } else {
                beta_s.ln() - scale.ln() + (beta_s - 1.0) * (t / scale).ln() - z
            }
        })
        .sum()
}

/// Grid posterior in `u = ln λ` with the prior flat in `u`
/// (`p(λ) ∝ 1/λ`, the scale-invariant prior; `docs/design/m11-calibration.md`
/// section 5). Equal-tailed 95 % interval by linear interpolation of the
/// cumulative sum. Sequential, so deterministic.
fn posterior(data: &[(f64, bool)], beta_s: f64, eta_s: f64, centre: f64) -> Summary {
    let u0 = centre.ln();
    let du = 2.0 * HALF_WIDTH / (GRID - 1) as f64;
    let us: Vec<f64> = (0..GRID).map(|i| u0 - HALF_WIDTH + du * i as f64).collect();
    let ll: Vec<f64> = us
        .iter()
        .map(|u| log_lik(data, beta_s, eta_s, u.exp()))
        .collect();
    let (imax, &llmax) = ll
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.partial_cmp(b.1).unwrap())
        .unwrap();
    assert!(
        imax > 0 && imax < GRID - 1,
        "grid does not bracket the mode"
    );
    let w: Vec<f64> = ll.iter().map(|l| (l - llmax).exp()).collect();
    let total: f64 = w.iter().sum();
    let mean_u = w.iter().zip(&us).map(|(w, u)| w * u).sum::<f64>() / total;
    let quantile = |p: f64| {
        let mut acc = 0.0;
        for i in 0..GRID {
            let next = acc + w[i] / total;
            if next >= p {
                let frac = if w[i] > 0.0 {
                    (p - acc) / (w[i] / total)
                } else {
                    0.0
                };
                return us[i] - du + du * frac;
            }
            acc = next;
        }
        us[GRID - 1]
    };
    Summary {
        ml: us[imax].exp(),
        lo: quantile(0.025).exp(),
        hi: quantile(0.975).exp(),
        mean: mean_u.exp(),
    }
}

/// The whole pipeline: the one reference run, the synthetic data, the fit
/// of `S`, the posterior. Returns the summary, the `weibull::fit` estimate
/// of `λ_ref` and the fit of `S`.
fn pipeline() -> (Summary, f64, weibull::WeibullFit) {
    let s_times = times(1.0, REF_SEED, REF_SAMPLES);
    let s_fit = weibull::fit(&s_times, &[]).unwrap();

    let raw = times(LAMBDA_TRUE, DATA_SEED, DATA_SAMPLES);
    let horizon = s_fit.distribution().quantile(CENSOR_QUANTILE) / LAMBDA_TRUE;
    let data: Vec<(f64, bool)> = raw
        .iter()
        .map(|&t| {
            if t > horizon {
                (horizon, true)
            } else {
                (t, false)
            }
        })
        .collect();
    let ts: Vec<f64> = data.iter().map(|d| d.0).collect();
    let cens: Vec<bool> = data.iter().map(|d| d.1).collect();
    let d_fit = weibull::fit(&ts, &cens).unwrap();
    assert!(d_fit.failures >= 30 && d_fit.failures < data.len());

    // Start the grid at the fit-based value; the posterior does not use it.
    let lambda_fit = s_fit.eta / d_fit.eta;
    let post = posterior(&data, s_fit.beta, s_fit.eta, lambda_fit);
    (post, lambda_fit, s_fit)
}

#[test]
fn credible_interval_contains_the_ml_value_and_the_truth() {
    let (post, lambda_fit, _) = pipeline();
    println!("{post:?} fit {lambda_fit} true {LAMBDA_TRUE}");
    assert!(post.lo < post.ml && post.ml < post.hi, "{post:?}");
    assert!(
        post.lo <= lambda_fit && lambda_fit <= post.hi,
        "weibull::fit value {lambda_fit} outside {post:?}"
    );
    assert!(
        post.lo <= LAMBDA_TRUE && LAMBDA_TRUE <= post.hi,
        "true {LAMBDA_TRUE} outside {post:?}"
    );
    // A flat prior in ln λ: the interval is not absurdly wide.
    assert!(post.hi / post.lo < 1.6, "{post:?}");
}

#[test]
fn an_error_in_the_law_of_s_is_a_pure_scale_on_the_posterior() {
    // η_S enters the likelihood only through λ / η_S, so shifting it by r
    // shifts the posterior by exactly r: the reference run's error in η_S
    // is a multiplicative bias on λ_ref, nothing else.
    let (post, lambda_fit, s_fit) = pipeline();
    let raw = times(LAMBDA_TRUE, DATA_SEED, DATA_SAMPLES);
    let horizon = s_fit.distribution().quantile(CENSOR_QUANTILE) / LAMBDA_TRUE;
    let data: Vec<(f64, bool)> = raw
        .iter()
        .map(|&t| {
            if t > horizon {
                (horizon, true)
            } else {
                (t, false)
            }
        })
        .collect();
    let r = 1.05;
    let shifted = posterior(&data, s_fit.beta, s_fit.eta * r, lambda_fit * r);
    for (a, b) in post.flat().iter().zip(shifted.flat()) {
        assert!(common::rel(b, a * r) < 1e-9, "{a} * {r} vs {b}");
    }
}

#[test]
fn posterior_summary_is_bit_identical_on_1_2_and_8_threads() {
    let v = assert_f64_bits_identical_across_threads(|| {
        let (post, lambda_fit, s_fit) = pipeline();
        let mut out = post.flat().to_vec();
        out.extend([lambda_fit, s_fit.beta, s_fit.eta]);
        out
    });
    assert_eq!(v.len(), 7);
    assert!(v.iter().all(|x| x.is_finite() && *x > 0.0));
}

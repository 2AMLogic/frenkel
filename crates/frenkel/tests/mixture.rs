//! Two-mode Weibull mixture (`stats::mixture`, milestone M11): recovery of a
//! closed-form mixture, measured coverage of the profile-likelihood bounds,
//! per-mode area scaling, censored and degenerate input, and determinism
//! across thread counts.
//!
//! Print the coverage table with
//! `cargo test -p frenkel --test mixture coverage -- --nocapture`.
//!
//! Every seed, parameter, size and fraction below is an `assumed` synthetic
//! test input (`docs/data-provenance.md`, row "`stats::mixture` inputs").

use frenkel::rng::{run_samples, stream, uniform};
use frenkel::stats::mixture::{fit_bimodal, scale_modes_to_area, MixtureError, NotBimodalReason};
use frenkel::stats::weibull::{scale_cdf_to_area, Weibull};
use frenkel::testing::assert_f64_bits_identical_across_threads;

/// Study seed ("MIXTURE1" in ASCII bytes).
const SEED: u64 = 0x4d49_5854_5552_4531;

#[derive(Clone, Copy)]
struct Cell {
    n: usize,
    p: f64,
    /// `η_i / η_e`.
    separation: f64,
    /// Expected censored fraction (Type I), 0 for complete samples.
    censored: f64,
}

const BETA_I: f64 = 4.0;
const BETA_E: f64 = 1.5;
const ETA_E: f64 = 1.0;

fn modes(c: &Cell) -> (Weibull, Weibull) {
    (
        Weibull::new(BETA_I, ETA_E * c.separation).unwrap(),
        Weibull::new(BETA_E, ETA_E).unwrap(),
    )
}

fn mixture_cdf(c: &Cell, x: f64) -> f64 {
    let (i, e) = modes(c);
    (1.0 - c.p) * i.cdf(x) + c.p * e.cdf(x)
}

/// Quantile of the mixture by bisection on `ln x`.
fn mixture_quantile(c: &Cell, u: f64) -> f64 {
    let (mut lo, mut hi) = (-30.0_f64, 30.0_f64);
    for _ in 0..200 {
        let m = 0.5 * (lo + hi);
        if mixture_cdf(c, m.exp()) < u {
            lo = m;
        } else {
            hi = m;
        }
    }
    (0.5 * (lo + hi)).exp()
}

/// One replicate: the samples (Type I censored if the cell asks) drawn from
/// the keyed stream `(SEED, replicate, cell index)`.
fn draw(c: &Cell, cell: u32, replicate: u32) -> (Vec<f64>, Vec<bool>) {
    let (i, e) = modes(c);
    let mut rng = stream(SEED, replicate, cell);
    let stop = (c.censored > 0.0).then(|| mixture_quantile(c, 1.0 - c.censored));
    let mut x = Vec::with_capacity(c.n);
    let mut cens = Vec::with_capacity(c.n);
    for _ in 0..c.n {
        let extrinsic = uniform(&mut rng) < c.p;
        let u = uniform(&mut rng);
        let v = if extrinsic {
            e.quantile(u)
        } else {
            i.quantile(u)
        };
        match stop {
            Some(s) if v > s => {
                x.push(s);
                cens.push(true);
            }
            _ => {
                x.push(v);
                cens.push(false);
            }
        }
    }
    (x, cens)
}

/// Tally of one cell: replicates whose bounds cover each true parameter, and
/// fits refused as not bimodal or with unbounded (irregular) intervals.
#[derive(Debug, Default, Clone, Copy, PartialEq)]
struct Tally {
    replicates: u32,
    fitted: u32,
    not_bimodal: u32,
    other_error: u32,
    irregular: u32,
    /// Coverage counts: p, β_i, η_i, β_e, η_e.
    covers: [u32; 5],
    /// Sum of the point estimates, for the mean relative error.
    sum_rel_err: [f64; 5],
}

fn run_cell(c: &Cell, cell: u32, replicates: u32) -> Tally {
    let truth = {
        let (i, e) = modes(c);
        [c.p, i.beta, i.eta, e.beta, e.eta]
    };
    let rows = run_samples(0, u64::from(replicates), |r| {
        let (x, cens) = draw(c, cell, r);
        fit_bimodal(&x, &cens)
    })
    .unwrap();
    let mut t = Tally {
        replicates,
        ..Tally::default()
    };
    for row in rows {
        match row {
            Ok(f) => {
                t.fitted += 1;
                t.irregular += u32::from(!f.bounds_regular);
                let b = [
                    f.p_bounds,
                    f.beta_i_bounds,
                    f.eta_i_bounds,
                    f.beta_e_bounds,
                    f.eta_e_bounds,
                ];
                let est = [
                    f.p,
                    f.intrinsic.beta,
                    f.intrinsic.eta,
                    f.extrinsic.beta,
                    f.extrinsic.eta,
                ];
                for k in 0..5 {
                    t.covers[k] += u32::from(b[k].contains(truth[k]));
                    t.sum_rel_err[k] += (est[k] / truth[k] - 1.0).abs();
                }
            }
            Err(MixtureError::NotBimodal(_)) => t.not_bimodal += 1,
            Err(_) => t.other_error += 1,
        }
    }
    t
}

const REPLICATES: u32 = 200;

fn cells() -> Vec<Cell> {
    let mut v = Vec::new();
    for &n in &[100usize, 300] {
        for &p in &[0.1, 0.3] {
            for &separation in &[10.0, 3.0] {
                v.push(Cell {
                    n,
                    p,
                    separation,
                    censored: 0.0,
                });
            }
        }
    }
    for &p in &[0.1, 0.3] {
        v.push(Cell {
            n: 300,
            p,
            separation: 10.0,
            censored: 0.3,
        });
    }
    v
}

/// The full sweep (about four minutes on two cores). Run with
/// `cargo test -p frenkel --test mixture coverage_sweep_full -- --ignored --nocapture`;
/// its output is the table in `docs/weibull-statistics.md` section 7.
#[test]
#[ignore = "minutes of CPU; regenerates the coverage table of the doc note"]
fn coverage_sweep_full() {
    print_coverage(&cells(), REPLICATES);
}

/// Reduced sweep kept in the default run: two cells, a handful of replicates.
/// It checks that the machinery runs and counts, not the coverage level (20
/// replicates cannot resolve 95 %).
#[test]
fn coverage_sweep_reduced_runs() {
    let cs = cells();
    let two = [cs[4], cs[8]];
    for (k, c) in two.iter().enumerate() {
        let t = run_cell(c, 50 + k as u32, 12);
        assert_eq!(t.fitted + t.not_bimodal + t.other_error, 12);
        assert_eq!(t.other_error, 0);
        assert!(t.fitted >= 10, "{t:?}");
    }
}

fn print_coverage(cs: &[Cell], replicates: u32) {
    println!(
        "| n | p | η_i/η_e | censored | fitted | not bimodal | irregular | cover p | β_i | η_i | β_e | η_e |"
    );
    println!("|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|");
    for (k, c) in cs.iter().enumerate() {
        let t = run_cell(c, k as u32, replicates);
        // Coverage over all replicates: a refused fit does not cover.
        let cov = |j: usize| f64::from(t.covers[j]) / f64::from(t.replicates);
        println!(
            "| {} | {} | {} | {} | {} | {} | {} | {:.3} | {:.3} | {:.3} | {:.3} | {:.3} |",
            c.n,
            c.p,
            c.separation,
            c.censored,
            t.fitted,
            t.not_bimodal,
            t.irregular,
            cov(0),
            cov(1),
            cov(2),
            cov(3),
            cov(4)
        );
        assert_eq!(t.other_error, 0, "unexpected error class in cell {k}");
    }
}

#[test]
fn closed_form_mixture_recovered_inside_the_intervals() {
    let c = Cell {
        n: 400,
        p: 0.2,
        separation: 10.0,
        censored: 0.0,
    };
    let (i, e) = modes(&c);
    // The quantile grid of the mixture itself: no sampling noise.
    let x: Vec<f64> = (0..c.n)
        .map(|k| mixture_quantile(&c, (k as f64 + 0.5) / c.n as f64))
        .collect();
    let f = fit_bimodal(&x, &[]).unwrap();
    assert!(f.extrinsic.eta < f.intrinsic.eta, "label rule");
    assert!(f.p_bounds.contains(c.p));
    assert!(f.beta_i_bounds.contains(i.beta) && f.eta_i_bounds.contains(i.eta));
    assert!(f.beta_e_bounds.contains(e.beta) && f.eta_e_bounds.contains(e.eta));
    assert!(f.bounds_regular);
    assert!(f.aic < f.single_aic);
}

#[test]
fn censored_mixture_is_recovered() {
    let c = Cell {
        n: 400,
        p: 0.2,
        separation: 10.0,
        censored: 0.3,
    };
    let (x, cens) = draw(&c, 99, 0);
    assert!(cens.iter().any(|&b| b));
    let f = fit_bimodal(&x, &cens).unwrap();
    assert!((f.p - 0.2).abs() < 0.1, "p = {}", f.p);
    assert!((f.extrinsic.eta / ETA_E - 1.0).abs() < 0.3);
    assert!((f.intrinsic.eta / (ETA_E * 10.0) - 1.0).abs() < 0.2);
}

#[test]
fn single_mode_input_is_typed_not_bimodal() {
    let w = Weibull::new(3.0, 5.0).unwrap();
    let n = 80;
    let x: Vec<f64> = (0..n)
        .map(|k| w.quantile((k as f64 + 0.5) / n as f64))
        .collect();
    match fit_bimodal(&x, &[]) {
        Err(MixtureError::NotBimodal(nb)) => {
            assert_eq!(nb.reason, NotBimodalReason::SelectionPrefersSingle);
            assert!((nb.single.beta / 3.0 - 1.0).abs() < 0.2);
        }
        other => panic!("expected NotBimodal, got {other:?}"),
    }
}

#[test]
fn fully_overlapping_modes_are_not_reported_as_bimodal() {
    let c = Cell {
        n: 100,
        p: 0.3,
        separation: 1.0,
        censored: 0.0,
    };
    let (x, cens) = draw(&c, 98, 0);
    assert!(matches!(
        fit_bimodal(&x, &cens),
        Err(MixtureError::NotBimodal(_))
    ));
}

#[test]
fn tiny_extrinsic_fraction_is_reported_not_hidden() {
    // p = 0.01 of 100: about one extrinsic failure. Either the fit declines
    // (typed), or it returns intervals that say they are irregular; it never
    // returns a regular interval set around a mode of under two failures.
    let c = Cell {
        n: 100,
        p: 0.01,
        separation: 10.0,
        censored: 0.0,
    };
    for r in 0..10 {
        let (x, cens) = draw(&c, 97, r);
        match fit_bimodal(&x, &cens) {
            Err(MixtureError::NotBimodal(_)) => {}
            Ok(f) => assert!(f.p * f.n as f64 >= 1.5, "p = {}", f.p),
            Err(e) => panic!("unexpected {e}"),
        }
    }
}

#[test]
fn all_censored_is_an_error() {
    let x = vec![1.0; 20];
    assert!(fit_bimodal(&x, &[true; 20]).is_err());
}

fn sample_fit() -> frenkel::stats::mixture::BimodalFit {
    let c = Cell {
        n: 300,
        p: 0.2,
        separation: 8.0,
        censored: 0.0,
    };
    let (x, cens) = draw(&c, 96, 0);
    fit_bimodal(&x, &cens).unwrap()
}

#[test]
fn area_scaling_identity_at_ratio_one() {
    let f = sample_fit();
    let s = scale_modes_to_area(&f, 1.0).unwrap();
    assert_eq!(s.p, f.p);
    assert_eq!(s.intrinsic, f.intrinsic);
    assert_eq!(s.extrinsic, f.extrinsic);
    for x in [0.3, 1.0, 3.0, 9.0] {
        assert!((s.cdf(x) - f.cdf(x)).abs() < 1e-12);
    }
}

#[test]
fn area_scaling_of_each_mode_follows_the_weakest_link_rule() {
    let f = sample_fit();
    for r in [0.25, 0.5, 2.0, 10.0, 1000.0] {
        let s = scale_modes_to_area(&f, r).unwrap();
        assert_eq!(s.intrinsic, f.intrinsic.scaled_to_area(r).unwrap());
        assert_eq!(s.extrinsic, f.extrinsic.scaled_to_area(r).unwrap());
        // Points at fixed multiples of each mode's own scale, so `F` stays
        // away from 1: comparing through `F` loses `1e-16 / (1 - F)`.
        for (mode, scaled) in [(f.intrinsic, s.intrinsic), (f.extrinsic, s.extrinsic)] {
            for m in [0.1, 0.5, 1.0, 1.4] {
                let x = m * mode.eta;
                let want = scale_cdf_to_area(mode.cdf(x), r).unwrap();
                assert!(
                    (scaled.cdf(x) - want).abs() < 1e-12,
                    "r={r} x={x} got={} want={want}",
                    scaled.cdf(x)
                );
            }
        }
        // The weight rule: p' = 1 - (1-p)^r.
        assert!((s.p - (1.0 - (1.0 - f.p).powf(r))).abs() < 1e-12);
    }
}

#[test]
fn scaled_curve_is_the_rebuilt_mixture_of_the_scaled_modes() {
    let f = sample_fit();
    for r in [0.5, 3.0, 40.0] {
        let s = scale_modes_to_area(&f, r).unwrap();
        for x in [0.1, 0.5, 1.5, 4.0, 10.0] {
            let want = (1.0 - s.p) * s.intrinsic.cdf(x) + s.p * s.extrinsic.cdf(x);
            assert!((s.cdf(x) - want).abs() < 1e-12);
        }
    }
}

#[test]
fn area_ratios_compose() {
    let f = sample_fit();
    let (r1, r2) = (3.0, 0.4);
    let twice = scale_modes_to_area(&f, r1).unwrap().scaled(r2).unwrap();
    let once = scale_modes_to_area(&f, r1 * r2).unwrap();
    assert!((twice.p - once.p).abs() < 1e-12);
    assert!((twice.area_ratio - once.area_ratio).abs() < 1e-15);
    assert!((twice.intrinsic.eta / once.intrinsic.eta - 1.0).abs() < 1e-12);
    assert!((twice.extrinsic.eta / once.extrinsic.eta - 1.0).abs() < 1e-12);
    for x in [0.2, 1.0, 5.0] {
        assert!((twice.cdf(x) - once.cdf(x)).abs() < 1e-12);
    }
}

#[test]
fn invalid_area_ratio_is_refused() {
    let f = sample_fit();
    for r in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            scale_modes_to_area(&f, r),
            Err(MixtureError::InvalidArgument(_))
        ));
    }
}

#[test]
fn fit_is_bit_identical_on_1_2_and_8_threads() {
    let c = Cell {
        n: 150,
        p: 0.2,
        separation: 8.0,
        censored: 0.2,
    };
    let out = assert_f64_bits_identical_across_threads(|| {
        let rows = run_samples(0, 6, |r| {
            let (x, cens) = draw(&c, 95, r);
            fit_bimodal(&x, &cens)
        })
        .unwrap();
        let mut v = Vec::new();
        for row in rows {
            match row {
                Ok(f) => {
                    let (p, bi, ei, be, ee) = f.parameters();
                    v.extend([
                        p,
                        bi,
                        ei,
                        be,
                        ee,
                        f.log_likelihood,
                        f.p_bounds.lower,
                        f.p_bounds.upper,
                        f.eta_e_bounds.lower,
                        f.eta_e_bounds.upper,
                    ]);
                }
                Err(_) => v.push(f64::NAN),
            }
        }
        v
    });
    assert!(!out.is_empty());
}

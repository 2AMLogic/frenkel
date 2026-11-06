//! Weibull statistics: seeded recovery sweep, censoring, plot CSV, area
//! scaling and edge cases (issue #6). Method: `docs/weibull-statistics.md`.
//!
//! The sweep prints its coverage and error table; run it with
//! `cargo test -p frenkel --test weibull -- --nocapture` to read the numbers
//! quoted in the doc note.

use frenkel::rng::{stream, uniform};
use frenkel::stats::weibull::{
    fit, scale_cdf_to_area, weibull_plot, write_plot_csv, Weibull, WeibullError, CONFIDENCE_LEVEL,
    PLOT_CSV_HEADER,
};
use frenkel::testing::assert_f64_bits_identical_across_threads;
use rayon::prelude::*;

const SEED: u64 = 0x5745_4942_554c_4c00; // "WEIBULL\0"
const ETA: f64 = 2.0;
const BETAS: [f64; 3] = [1.0, 2.0, 5.0];
const SIZES: [usize; 4] = [10, 30, 100, 1000];
/// Fraction right-censored (in expectation) in the censored cells.
const CENSORED_FRACTION: f64 = 0.3;
/// Replicates per sweep cell.
const REPLICATES: u32 = 500;
/// Half-width of the accepted coverage range, in binomial standard deviations.
const COVERAGE_SIGMAS: f64 = 4.0;

/// One synthetic sample of size `n` from `Weibull(beta, ETA)`, drawn by
/// inverse transform from the keyed stream `(SEED, replicate, cell)`. With
/// `censor`, values above the stop `c = η(-ln q)^(1/β)` (`q` the censored
/// fraction) are recorded as `c` and flagged: Type I right-censoring.
fn draw(beta: f64, n: usize, censor: bool, replicate: u32, cell: u32) -> (Vec<f64>, Vec<bool>) {
    let w = Weibull::new(beta, ETA).unwrap();
    let stop = w.quantile(1.0 - CENSORED_FRACTION);
    let mut rng = stream(SEED, replicate, cell);
    let mut x = Vec::with_capacity(n);
    let mut c = Vec::with_capacity(n);
    for _ in 0..n {
        // Midpoint of the 2^-53 grid cell: p in (0, 1), never 0 or 1.
        let p = uniform(&mut rng) + f64::EPSILON / 4.0;
        let v = w.quantile(p);
        if censor && v > stop {
            x.push(stop);
            c.push(true);
        } else {
            x.push(v);
            c.push(false);
        }
    }
    (x, c)
}

/// Per replicate: `[β̂, η̂, β covered, η covered]` (flags as 0/1).
fn run_cell(beta: f64, n: usize, censor: bool, cell: u32, replicates: u32) -> Vec<[f64; 4]> {
    (0..replicates)
        .into_par_iter()
        .map(|r| {
            let (x, c) = draw(beta, n, censor, r, cell);
            let f = fit(&x, &c).expect("fit");
            [
                f.beta,
                f.eta,
                f64::from(u8::from(f.beta_bounds.contains(beta))),
                f64::from(u8::from(f.eta_bounds.contains(ETA))),
            ]
        })
        .collect()
}

struct CellSummary {
    beta: f64,
    n: usize,
    censor: bool,
    cover_beta: f64,
    cover_eta: f64,
    rel_rms_beta: f64,
    rel_bias_beta: f64,
}

fn summarise(beta: f64, n: usize, censor: bool, rows: &[[f64; 4]]) -> CellSummary {
    let m = rows.len() as f64;
    let rel: Vec<f64> = rows.iter().map(|r| r[0] / beta - 1.0).collect();
    CellSummary {
        beta,
        n,
        censor,
        cover_beta: rows.iter().map(|r| r[2]).sum::<f64>() / m,
        cover_eta: rows.iter().map(|r| r[3]).sum::<f64>() / m,
        rel_rms_beta: (rel.iter().map(|e| e * e).sum::<f64>() / m).sqrt(),
        rel_bias_beta: rel.iter().sum::<f64>() / m,
    }
}

fn cell_id(bi: usize, ni: usize, censor: bool) -> u32 {
    (bi * 100 + ni * 10 + usize::from(censor)) as u32
}

/// The acceptance criterion: with `REPLICATES` independent replicates the
/// count of covering intervals is Binomial(R, 0.95) if the bounds are exact,
/// so the coverage must lie within `COVERAGE_SIGMAS` binomial standard
/// deviations of 0.95. The fixed seed makes the test deterministic.
#[test]
fn sweep_recovers_beta_and_eta_within_bounds() {
    let p = CONFIDENCE_LEVEL;
    let sigma = (p * (1.0 - p) / f64::from(REPLICATES)).sqrt();
    let (lo, hi) = (p - COVERAGE_SIGMAS * sigma, p + COVERAGE_SIGMAS * sigma);
    println!(
        "coverage accepted in [{lo:.4}, {hi:.4}] ({REPLICATES} replicates per cell, \
         {COVERAGE_SIGMAS} sigma)"
    );
    println!(
        "beta    n  censored  cover_beta  cover_eta  rms_rel_err_beta  bias_rel_beta  0.78/sqrt(n)"
    );
    let mut summaries = Vec::new();
    for censor in [false, true] {
        for (bi, &beta) in BETAS.iter().enumerate() {
            for (ni, &n) in SIZES.iter().enumerate() {
                let rows = run_cell(beta, n, censor, cell_id(bi, ni, censor), REPLICATES);
                let s = summarise(beta, n, censor, &rows);
                println!(
                    "{:4} {:5}  {:8}  {:10.3}  {:9.3}  {:16.4}  {:13.4}  {:12.4}",
                    s.beta,
                    s.n,
                    s.censor,
                    s.cover_beta,
                    s.cover_eta,
                    s.rel_rms_beta,
                    s.rel_bias_beta,
                    0.78 / (s.n as f64).sqrt()
                );
                summaries.push(s);
            }
        }
    }
    for s in &summaries {
        for (what, cov) in [("beta", s.cover_beta), ("eta", s.cover_eta)] {
            assert!(
                (lo..=hi).contains(&cov),
                "{what} coverage {cov} outside [{lo}, {hi}] at beta={} n={} censored={}",
                s.beta,
                s.n,
                s.censor
            );
        }
    }
    // β̂ error shrinks with n in every (β, censoring) row.
    for row in summaries.chunks(SIZES.len()) {
        for pair in row.windows(2) {
            assert!(
                pair[1].rel_rms_beta < pair[0].rel_rms_beta,
                "rms error of beta-hat did not shrink from n={} to n={} (beta={}, censored={})",
                pair[0].n,
                pair[1].n,
                pair[0].beta,
                pair[0].censor
            );
        }
    }
}

#[test]
fn sweep_is_bit_identical_on_1_2_and_8_threads() {
    let out = assert_f64_bits_identical_across_threads(|| {
        let mut v = Vec::new();
        for censor in [false, true] {
            for (ni, &n) in SIZES[..2].iter().enumerate() {
                for row in run_cell(2.0, n, censor, cell_id(1, ni, censor), 40) {
                    v.extend_from_slice(&row);
                }
            }
        }
        v
    });
    assert_eq!(out.len(), 2 * 2 * 40 * 4);
}

#[test]
fn rejects_bad_input_with_typed_errors() {
    assert_eq!(fit(&[], &[]), Err(WeibullError::TooFewSamples { n: 0 }));
    assert_eq!(fit(&[1.0], &[]), Err(WeibullError::TooFewSamples { n: 1 }));
    assert_eq!(
        fit(&[1.0, 0.0, 2.0], &[]),
        Err(WeibullError::InvalidSample { index: 1 })
    );
    assert_eq!(
        fit(&[1.0, -2.0], &[]),
        Err(WeibullError::InvalidSample { index: 1 })
    );
    assert_eq!(
        fit(&[f64::NAN, 2.0], &[]),
        Err(WeibullError::InvalidSample { index: 0 })
    );
    assert_eq!(
        fit(&[1.0, f64::INFINITY], &[]),
        Err(WeibullError::InvalidSample { index: 1 })
    );
    assert_eq!(
        fit(&[1.0, 2.0], &[true, true]),
        Err(WeibullError::AllCensored)
    );
    assert_eq!(
        fit(&[1.0, 2.0], &[true]),
        Err(WeibullError::LengthMismatch {
            samples: 2,
            censored: 1
        })
    );
}

#[test]
fn flat_likelihood_is_degenerate() {
    // All values equal: β̂ → ∞.
    assert_eq!(fit(&[1.5; 5], &[]), Err(WeibullError::Degenerate));
    // Every failure at the largest value, censored values below it.
    assert_eq!(
        fit(&[1.0, 2.0, 2.0], &[true, false, false]),
        Err(WeibullError::Degenerate)
    );
}

#[test]
fn two_samples_fit() {
    let f = fit(&[1.0, 2.0], &[]).unwrap();
    assert!(f.beta.is_finite() && f.beta > 0.0);
    assert!(f.beta_bounds.contains(f.beta) && f.eta_bounds.contains(f.eta));
    assert!(f.beta_bounds.lower > 0.0 && f.beta_bounds.upper > f.beta);
    // One failure and one later stop is still a finite fit.
    let f = fit(&[1.0, 2.0], &[false, true]).unwrap();
    assert_eq!(f.failures, 1);
    assert!(f.beta.is_finite());
}

#[test]
fn ties_are_accepted() {
    let x = [1.0, 1.0, 1.5, 1.5, 1.5, 2.0, 2.5, 2.5];
    let f = fit(&x, &[]).unwrap();
    assert!(f.beta.is_finite() && f.beta_bounds.contains(f.beta));
    let p = weibull_plot(&x, &[]).unwrap();
    let ranks: Vec<f64> = p.iter().map(|q| q.rank.unwrap()).collect();
    assert_eq!(ranks, [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]);
}

/// Slopes near 1 and well above the sweep's: coverage over 100 replicates of
/// n = 100 must be within `COVERAGE_SIGMAS` binomial deviations of 0.95.
#[test]
fn extreme_slopes_are_recovered() {
    const R: u32 = 100;
    let p = CONFIDENCE_LEVEL;
    let lo = p - COVERAGE_SIGMAS * (p * (1.0 - p) / f64::from(R)).sqrt();
    for (cell, beta) in [(900, 1.05), (901, 12.0), (902, 30.0)] {
        let rows = run_cell(beta, 100, false, cell, R);
        let s = summarise(beta, 100, false, &rows);
        assert!(
            s.cover_beta >= lo && s.cover_eta >= lo,
            "beta={beta}: coverage beta {} eta {} below {lo}",
            s.cover_beta,
            s.cover_eta
        );
        assert!(s.rel_rms_beta < 0.2, "beta={beta}: rms {}", s.rel_rms_beta);
    }
}

#[test]
fn censored_values_below_every_failure() {
    // Runs stopped early, before any breakdown: they only add exposure.
    let (mut x, mut c) = draw(3.0, 50, false, 0, 903);
    let min = x.iter().copied().fold(f64::INFINITY, f64::min);
    for k in 0..5 {
        x.push(min * (0.5 + 0.05 * f64::from(k)));
        c.push(true);
    }
    let f = fit(&x, &c).unwrap();
    assert_eq!(f.failures, 50);
    assert!(
        f.beta_bounds.contains(3.0) && f.eta_bounds.contains(ETA),
        "{f:?}"
    );
}

#[test]
fn censoring_flags_change_the_fit() {
    let (x, _) = draw(2.0, 30, false, 0, 904);
    let complete = fit(&x, &[]).unwrap();
    let mut c = vec![false; x.len()];
    c[0] = true;
    let censored = fit(&x, &c).unwrap();
    assert_eq!(fit(&x, &vec![false; x.len()]).unwrap(), complete);
    assert_ne!(complete, censored);
    assert!(censored.eta > complete.eta || censored.beta != complete.beta);
}

fn parse_csv(text: &str) -> Vec<Vec<String>> {
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some(PLOT_CSV_HEADER));
    lines
        .map(|l| l.split(',').map(str::to_owned).collect())
        .collect()
}

fn num(s: &str) -> f64 {
    s.parse().unwrap()
}

#[test]
fn plot_csv_complete_sample_hand_computed() {
    let x = [3.0, 1.0, 2.0];
    let mut buf = Vec::new();
    write_plot_csv(&weibull_plot(&x, &[]).unwrap(), &mut buf).unwrap();
    let rows = parse_csv(std::str::from_utf8(&buf).unwrap());
    assert_eq!(PLOT_CSV_HEADER, "x,rank,F,ln_x,ln_neg_ln_1mF,censored");
    assert_eq!(rows.len(), 3);
    // Benard: F_i = (i - 0.3)/(n + 0.4) with n = 3.
    let expect_f = [0.7 / 3.4, 1.7 / 3.4, 2.7 / 3.4];
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(row.len(), 6);
        let xi = (i + 1) as f64;
        assert_eq!(num(&row[0]), xi);
        assert_eq!(num(&row[1]), xi);
        assert!((num(&row[2]) - expect_f[i]).abs() < 1e-15);
        assert!((num(&row[3]) - xi.ln()).abs() < 1e-15);
        let y = (-(1.0 - expect_f[i]).ln()).ln();
        assert!((num(&row[4]) - y).abs() < 1e-14);
        assert_eq!(row[5], "0");
    }
}

#[test]
fn plot_csv_censored_sample_hand_computed() {
    // n = 4, sorted: 1 (fail), 2 (censored), 3 (fail), 4 (fail).
    // Johnson: rank = prev + (n + 1 - prev)/(1 + reverse rank)
    //   x=1: 0 + 5/5 = 1;  x=3: 1 + 4/3 = 7/3;  x=4: 7/3 + (8/3)/2 = 11/3.
    let x = [4.0, 2.0, 1.0, 3.0];
    let c = [false, true, false, false];
    let mut buf = Vec::new();
    write_plot_csv(&weibull_plot(&x, &c).unwrap(), &mut buf).unwrap();
    let rows = parse_csv(std::str::from_utf8(&buf).unwrap());
    assert_eq!(rows.len(), 4);
    let expect = [
        (1.0, Some(1.0)),
        (2.0, None),
        (3.0, Some(7.0 / 3.0)),
        (4.0, Some(11.0 / 3.0)),
    ];
    for (row, (xv, rank)) in rows.iter().zip(expect) {
        assert_eq!(num(&row[0]), xv);
        match rank {
            Some(r) => {
                assert!((num(&row[1]) - r).abs() < 1e-14);
                let f = (r - 0.3) / 4.4;
                assert!((num(&row[2]) - f).abs() < 1e-14);
                assert!((num(&row[4]) - (-(1.0 - f).ln()).ln()).abs() < 1e-13);
                assert_eq!(row[5], "0");
            }
            None => {
                assert_eq!((&*row[1], &*row[2], &*row[4], &*row[5]), ("", "", "", "1"));
            }
        }
    }
}

#[test]
fn plot_puts_failures_before_tied_censored_values() {
    let p = weibull_plot(&[2.0, 2.0, 1.0], &[true, false, false]).unwrap();
    assert!(!p[1].censored && p[2].censored);
}

#[test]
fn area_scaling_matches_closed_form() {
    for &f in &[0.0, 1e-6, 0.01, 0.1, 0.5, 0.9, 0.999, 1.0] {
        for &ratio in &[0.01, 0.5, 1.0, 2.0, 10.0, 1e3] {
            let got = scale_cdf_to_area(f, ratio).unwrap();
            let closed = 1.0 - (1.0 - f).powf(ratio);
            assert!(
                (got - closed).abs() <= 1e-12,
                "F={f} ratio={ratio}: {got} vs {closed}"
            );
        }
    }
}

#[test]
fn area_scaling_eta_form_agrees_with_f_form() {
    for &(beta, eta) in &[(1.0, 1.0), (2.5, 3.0), (10.0, 0.4)] {
        let w = Weibull::new(beta, eta).unwrap();
        for &ratio in &[0.1, 2.0, 100.0] {
            let w2 = w.scaled_to_area(ratio).unwrap();
            assert_eq!(w2.beta, beta);
            assert!((w2.eta - eta * (1.0 / ratio).powf(1.0 / beta)).abs() < 1e-12 * eta);
            for &x in &[0.1 * eta, 0.5 * eta, eta, 2.0 * eta] {
                let a = w2.cdf(x);
                let b = scale_cdf_to_area(w.cdf(x), ratio).unwrap();
                assert!((a - b).abs() <= 1e-12, "{a} vs {b}");
            }
        }
    }
}

#[test]
fn area_scaling_rejects_bad_arguments() {
    assert!(scale_cdf_to_area(-0.1, 2.0).is_err());
    assert!(scale_cdf_to_area(1.1, 2.0).is_err());
    assert!(scale_cdf_to_area(0.5, 0.0).is_err());
    assert!(scale_cdf_to_area(0.5, f64::NAN).is_err());
    assert!(Weibull::new(1.0, 1.0)
        .unwrap()
        .scaled_to_area(-1.0)
        .is_err());
}

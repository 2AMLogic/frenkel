//! Multilevel-splitting estimate of `P(N_BD <= k)` (`frenkel::percolation::splitting`).
//!
//! Geometry is illustrative (`a0` = 1 nm, `Source::Assumed`;
//! `docs/data-provenance.md`). The brute-force reference is this crate's own
//! [`run`], not another simulator.

mod common;

use common::lattice;
use frenkel::lattice::NeighbourRule;
use frenkel::percolation::run;
use frenkel::percolation::splitting::{
    estimate, particle_seed, SplittingConfig, SplittingError, MIN_SURVIVORS,
};
use frenkel::stats::low_tail::{RegimeWarning, METHOD_MULTILEVEL_SPLITTING};
use frenkel::stats::weibull::scale_cdf_to_area;
use frenkel::testing::{assert_identical_across_threads, DEFAULT_THREAD_COUNTS};

const RULE: NeighbourRule = NeighbourRule::Face;
const BRUTE_SAMPLES: u64 = 100_000;
const Z: f64 = 1.96;

fn cfg(l: &frenkel::lattice::Lattice, k: u32, roots: u32, particles: u32) -> SplittingConfig {
    SplittingConfig {
        defects: k,
        roots,
        particles,
        levels: SplittingConfig::default_levels(l),
    }
}

/// Sorted defect counts of the brute-force samples.
fn brute_defects(l: &frenkel::lattice::Lattice, seed: u64) -> Vec<u32> {
    let mut d: Vec<u32> = run(l, RULE, seed, 0, BRUTE_SAMPLES)
        .unwrap()
        .iter()
        .map(|r| r.defects)
        .collect();
    d.sort_unstable();
    d
}

/// Fraction of `d` at or below `k`, and its binomial standard error.
fn brute_p(d: &[u32], k: u32) -> (f64, f64) {
    let n = d.len() as f64;
    let p = d.iter().filter(|&&x| x <= k).count() as f64 / n;
    (p, (p * (1.0 - p) / n).sqrt())
}

fn assert_agree(a: (f64, f64), b: (f64, f64), what: &str) {
    let tol = Z * a.1.hypot(b.1);
    assert!(
        (a.0 - b.0).abs() <= tol,
        "{what}: {} vs {} (tol {tol})",
        a.0,
        b.0
    );
}

fn se(t: &frenkel::stats::low_tail::LowTail) -> f64 {
    (t.interval.upper - t.interval.lower) / (2.0 * Z)
}

#[test]
fn agrees_with_brute_force_at_1e_2_and_1e_3() {
    let l = lattice(8, 4);
    let d = brute_defects(&l, 1000);
    for quantile in [0.01, 0.001] {
        let k = d[(quantile * BRUTE_SAMPLES as f64) as usize];
        let bf = brute_p(&d, k);
        let t = estimate(&l, RULE, 7, &cfg(&l, k, 40, 400)).unwrap();
        assert_eq!(t.method, METHOD_MULTILEVEL_SPLITTING);
        assert_agree((t.probability, se(&t)), bf, &format!("k = {k}"));
        assert!(t.interval.lower <= t.probability && t.probability <= t.interval.upper);
        assert!(t.effective_samples > 0.0);
    }
}

#[test]
fn reaches_the_exact_minimum_path_probability_near_1e_7() {
    // With the face rule the only breakdown path of nz defects is a straight
    // column, so P(N_BD <= nz) = nx ny / C(N, nz) exactly.
    let l = lattice(8, 4);
    let n = f64::from(l.cell_count());
    let exact = 64.0 / (n * (n - 1.0) * (n - 2.0) * (n - 3.0) / 24.0);
    assert!(exact > 3.0e-7 && exact < 4.0e-7);
    let t = estimate(&l, RULE, 11, &cfg(&l, 4, 40, 20_000)).unwrap();
    assert!(
        t.interval.lower <= exact && exact <= t.interval.upper,
        "{exact} outside [{}, {}] (estimate {})",
        t.interval.lower,
        t.interval.upper,
        t.probability
    );
    assert!(
        t.interval.upper < 1.0e-6,
        "interval too wide: {:?}",
        t.interval
    );
}

/// `P(Bin(n, q) = k)`.
fn binomial_pmf(n: u32, q: f64, k: u32) -> f64 {
    let ln_fact = |m: u32| (1..=m).map(|i| f64::from(i).ln()).sum::<f64>();
    (ln_fact(n) - ln_fact(k) - ln_fact(n - k)
        + f64::from(k) * q.ln()
        + f64::from(n - k) * (1.0 - q).ln())
    .exp()
}

/// `P(breakdown by the time each cell is defective independently with
/// probability q)`: `sum_k Bin(k; N, q) P_k`, with `P_k` from splitting on a
/// grid of `k` (every `step`-th, log-linear in between) over the window that
/// carries the weight. Returns the value and its standard error (independent
/// grid runs, so the variances add).
fn poissonized(l: &frenkel::lattice::Lattice, q: f64, step: u32, seed: u64) -> (f64, f64) {
    let n = l.cell_count();
    let mean = f64::from(n) * q;
    let sd = (mean * (1.0 - q)).sqrt();
    let kmax = ((mean + 6.0 * sd) as u32).min(n);
    let nz = l.layers();
    let grid: Vec<u32> = (nz..kmax).step_by(step as usize).chain([kmax]).collect();
    let runs: Vec<(f64, f64)> = grid
        .iter()
        .map(|&k| {
            let t = estimate(l, RULE, seed ^ u64::from(k), &cfg(l, k, 20, 150)).unwrap();
            (t.probability, se(&t))
        })
        .collect();
    let (mut p, mut var) = (0.0, 0.0);
    for k in 0..=n {
        // Weight of k below the first grid point is negligible and counted 0
        // (P_k = 0 for k < nz).
        let Some(i) = grid.iter().rposition(|&g| g <= k) else {
            continue;
        };
        let w = binomial_pmf(n, q, k);
        if i + 1 == grid.len() {
            p += w * runs[i].0;
            var += (w * runs[i].1).powi(2);
            continue;
        }
        let (k0, k1) = (grid[i], grid[i + 1]);
        let f = f64::from(k - k0) / f64::from(k1 - k0);
        let (a, b) = (runs[i], runs[i + 1]);
        // Log-linear interpolation of P_k; the se interpolates linearly.
        let pk = if a.0 > 0.0 && b.0 > 0.0 {
            (a.0.ln() * (1.0 - f) + b.0.ln() * f).exp()
        } else {
            a.0 * (1.0 - f) + b.0 * f
        };
        p += w * pk;
        var += (w * (a.1 * (1.0 - f) + b.1 * f)).powi(2);
    }
    (p, var.sqrt())
}

#[test]
fn area_scaling_is_consistent_with_weakest_link() {
    // The weakest-link law holds for independent cells, i.e. at a stated
    // defect probability q (the time domain), not at a fixed defect count:
    // a lattice of 4x the area at 4x the count has more count fluctuation
    // per sub-area, and its probability is measurably higher (0.0073 against
    // 0.0042 at k = 17 -> 68, docs/validation/splitting.md). So both
    // lattices are compared at the same q.
    let small = lattice(8, 4);
    let big = lattice(16, 4);
    let q = 0.06;
    let ps = poissonized(&small, q, 2, 21);
    let pb = poissonized(&big, q, 4, 22);
    let scaled = scale_cdf_to_area(ps.0, 4.0).unwrap();
    // dF/dp = 4 (1 - p)^3 ~ 4 at small p. The weakest-link law is exact only
    // for 4 independent sub-areas; the big lattice also has paths across the
    // sub-area borders (<= 10 % on brute force at this q), covered by the
    // 25 % relative allowance below on top of the combined interval.
    let tol = Z * pb.1.hypot(4.0 * ps.1) + 0.25 * scaled;
    assert!(
        (pb.0 - scaled).abs() <= tol,
        "4x area: {} vs scaled {scaled} (tol {tol})",
        pb.0
    );
}

#[test]
fn one_level_reduces_to_brute_force() {
    let l = lattice(8, 4);
    let d = brute_defects(&l, 1000);
    let k = d[(0.01 * BRUTE_SAMPLES as f64) as usize];
    let c = SplittingConfig {
        levels: Vec::new(),
        ..cfg(&l, k, 100, 1000)
    };
    let t = estimate(&l, RULE, 3, &c).unwrap();
    assert_agree((t.probability, se(&t)), brute_p(&d, k), "one level");
}

#[test]
fn bit_identical_on_1_2_and_8_threads() {
    let l = lattice(8, 4);
    let c = cfg(&l, 6, 16, 100);
    let bits = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        let t = estimate(&l, RULE, 5, &c).unwrap();
        (
            t.probability.to_bits(),
            t.interval.lower.to_bits(),
            t.interval.upper.to_bits(),
            t.effective_samples.to_bits(),
            t.extrapolated,
        )
    });
    assert!(f64::from_bits(bits.0) > 0.0);
}

#[test]
fn no_survivors_warns_and_returns_no_information() {
    // Four defects cannot break down a 4-layer lattice unless they form a
    // column; with 1 particle per level nothing survives on this seed set.
    let l = lattice(8, 4);
    let t = estimate(&l, RULE, 1, &cfg(&l, 4, 2, 1)).unwrap();
    assert_eq!(t.probability, 0.0);
    assert_eq!((t.interval.lower, t.interval.upper), (0.0, 1.0));
    assert!(t.extrapolated);
    assert_eq!(t.warnings, [RegimeWarning::SparseLevels]);
    assert_eq!(t.effective_samples, 0.0);
}

#[test]
fn few_survivors_warn() {
    let l = lattice(8, 4);
    let t = estimate(&l, RULE, 1, &cfg(&l, 4, 4, MIN_SURVIVORS as u32)).unwrap();
    assert!(t.extrapolated);
    assert!(t.warnings.contains(&RegimeWarning::SparseLevels));
}

#[test]
fn well_supported_levels_do_not_warn() {
    let l = lattice(8, 4);
    let t = estimate(&l, RULE, 1, &cfg(&l, 40, 8, 200)).unwrap();
    assert!(!t.extrapolated && t.warnings.is_empty());
}

#[test]
fn certain_event_gives_one() {
    // All cells defective by step k = cell count: breakdown is certain.
    let l = lattice(2, 2);
    let t = estimate(&l, RULE, 1, &cfg(&l, l.cell_count(), 3, 10)).unwrap();
    assert_eq!(t.probability, 1.0);
}

#[test]
fn single_layer_breaks_at_the_first_defect() {
    let l = lattice(4, 1);
    let c = SplittingConfig {
        defects: 1,
        roots: 2,
        particles: 3,
        levels: Vec::new(),
    };
    assert_eq!(estimate(&l, RULE, 1, &c).unwrap().probability, 1.0);
}

#[test]
fn refuses_bad_arguments() {
    let l = lattice(8, 4);
    let ok = cfg(&l, 6, 2, 10);
    let bad = |c: SplittingConfig| {
        assert!(matches!(
            estimate(&l, RULE, 1, &c),
            Err(SplittingError::InvalidArgument(_))
        ));
    };
    bad(SplittingConfig {
        defects: 0,
        ..ok.clone()
    });
    bad(SplittingConfig {
        defects: 257,
        ..ok.clone()
    });
    bad(SplittingConfig {
        roots: 1,
        ..ok.clone()
    });
    bad(SplittingConfig {
        particles: 0,
        ..ok.clone()
    });
    bad(SplittingConfig {
        levels: vec![3, 2],
        ..ok.clone()
    });
    bad(SplittingConfig {
        levels: vec![1],
        ..ok.clone()
    });
    bad(SplittingConfig {
        levels: vec![4],
        ..ok
    });
}

#[test]
fn no_two_particles_share_a_stream_key() {
    let mut seen = std::collections::HashSet::new();
    for seed in [0, 1, u64::MAX] {
        for root in 0..4 {
            for level in 0..4 {
                for child in 0..64 {
                    let s = particle_seed(seed, root, level, child);
                    assert!(seen.insert((seed != 0 && seed != 1, s, seed, root, level, child)));
                    assert_ne!(s, seed);
                }
            }
        }
    }
    let seeds: std::collections::HashSet<u64> = seen.iter().map(|t| t.1).collect();
    assert_eq!(seeds.len(), seen.len(), "derived seeds collide");
}

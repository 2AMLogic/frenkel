//! Thread-count determinism of a toy parallel Monte Carlo workload.
//!
//! The workload has the shape later milestones use: one keyed stream per
//! `(sample, cell)`, parallel work over samples, and a floating-point reduction
//! whose summation order is fixed by a thread-independent chunk size. The
//! reduction is deliberately order-sensitive (mixed magnitudes), so a
//! scheduling-dependent merge would show up as a bit difference.

use frenkel::rng::{stream, uniform};
use frenkel::testing::assert_f64_bits_identical_across_threads;
use rayon::prelude::*;

const SAMPLES: u32 = 512;
const CELLS: u32 = 64;
/// Fixed, independent of the thread count.
const CHUNK: usize = 50;

/// Per-sample statistic: a sum of cell draws with widely varying scale.
fn sample_value(seed: u64, sample: u32) -> f64 {
    (0..CELLS)
        .map(|cell| {
            let mut rng = stream(seed, sample, cell);
            let u = uniform(&mut rng);
            u * 10f64.powi((cell % 12) as i32 - 6)
        })
        .sum()
}

/// Returns the per-sample values and, last, their chunked total.
fn workload(seed: u64) -> Vec<f64> {
    let samples: Vec<u32> = (0..SAMPLES).collect();
    let chunk_sums: Vec<f64> = samples
        .par_chunks(CHUNK)
        .map(|chunk| chunk.iter().map(|&s| sample_value(seed, s)).sum::<f64>())
        .collect();
    let mut out: Vec<f64> = samples.par_iter().map(|&s| sample_value(seed, s)).collect();
    // Merge chunk sums sequentially, in chunk order.
    out.push(chunk_sums.iter().sum());
    out
}

#[test]
fn toy_workload_is_bit_identical_on_1_2_and_8_threads() {
    for seed in [0, 1, u64::MAX] {
        let out = assert_f64_bits_identical_across_threads(|| workload(seed));
        assert_eq!(out.len(), SAMPLES as usize + 1);
    }
}

#[test]
fn different_seeds_give_different_results() {
    let a = assert_f64_bits_identical_across_threads(|| workload(1));
    let b = assert_f64_bits_identical_across_threads(|| workload(2));
    assert_ne!(
        a.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
        b.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
    );
}

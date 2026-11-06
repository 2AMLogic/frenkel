//! Test helpers shared by every milestone that adds parallel Monte Carlo code.
//!
//! Determinism across thread counts is a tested invariant of frenkel
//! (`CLAUDE.md`). A milestone checks it by wrapping its seeded workload in
//! [`assert_f64_bits_identical_across_threads`] (or the generic
//! [`assert_identical_across_threads`]), which runs the workload on 1, 2 and 8
//! rayon threads and fails unless the results are bit for bit equal. Floats are
//! compared by `f64::to_bits`, never by tolerance.

use std::fmt::Debug;

/// Thread counts the determinism check runs on by default.
pub const DEFAULT_THREAD_COUNTS: [usize; 3] = [1, 2, 8];

/// Runs `f` on a fresh rayon pool of exactly `threads` threads.
///
/// # Panics
///
/// Panics if `threads` is zero or the pool cannot be built.
pub fn on_threads<T: Send>(threads: usize, f: impl FnOnce() -> T + Send) -> T {
    assert!(threads > 0, "thread count must be positive");
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("rayon pool")
        .install(f)
}

/// Runs `workload` on each of `thread_counts` and asserts every result equals
/// the first. Returns that result.
///
/// Use [`assert_f64_bits_identical_across_threads`] for floating-point output.
///
/// # Panics
///
/// Panics if `thread_counts` is empty or any two results differ.
pub fn assert_identical_across_threads<T, F>(thread_counts: &[usize], workload: F) -> T
where
    T: Eq + Debug + Send,
    F: Fn() -> T + Sync,
{
    let (&first, rest) = thread_counts
        .split_first()
        .expect("at least one thread count");
    let reference = on_threads(first, &workload);
    for &n in rest {
        let got = on_threads(n, &workload);
        assert_eq!(
            reference, got,
            "result on {n} threads differs from the result on {first} thread(s)"
        );
    }
    reference
}

/// [`assert_identical_across_threads`] on [`DEFAULT_THREAD_COUNTS`] for a
/// workload that returns floats, compared bit for bit (`f64::to_bits`).
/// Returns the reference result.
///
/// # Panics
///
/// Panics if any two runs differ in length or in the bits of any value.
pub fn assert_f64_bits_identical_across_threads<F>(workload: F) -> Vec<f64>
where
    F: Fn() -> Vec<f64> + Sync,
{
    let bits = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        workload()
            .into_iter()
            .map(f64::to_bits)
            .collect::<Vec<u64>>()
    });
    bits.into_iter().map(f64::from_bits).collect()
}

#[cfg(test)]
mod tests {
    use super::{assert_identical_across_threads, on_threads};

    #[test]
    fn on_threads_uses_the_requested_pool_size() {
        for n in [1, 2, 8] {
            assert_eq!(on_threads(n, rayon::current_num_threads), n);
        }
    }

    #[test]
    #[should_panic(expected = "differs")]
    fn detects_a_thread_dependent_result() {
        assert_identical_across_threads(&[1, 2], rayon::current_num_threads);
    }
}

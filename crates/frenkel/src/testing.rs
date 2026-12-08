//! Test helpers shared by every milestone that adds parallel Monte Carlo code.
//!
//! Determinism across thread counts is a tested invariant of frenkel
//! (`CLAUDE.md`). A milestone checks it by wrapping its seeded workload in
//! [`assert_f64_bits_identical_across_threads`] (or the generic
//! [`assert_identical_across_threads`]), which runs the workload on 1, 2 and 8
//! rayon threads and fails unless the results are bit for bit equal. Floats are
//! compared by `f64::to_bits`, never by tolerance.
//!
//! The module also holds the relative-difference helpers the tests of the
//! other modules share ([`rel_err`], [`rel_err_ref`], [`within_ref`]). They
//! serve checks against a hand-worked or closed-form value, where a tolerance
//! is the honest comparison.
//!
//! It also holds the one definition of the embedded report block
//! ([`render_block`], [`assert_embedded_block`]): the marker format an example
//! writes into a report under `docs/reports/` and the test that parses it back
//! share one function, so they cannot drift apart.

use std::fmt::Debug;

use crate::lattice::{Lattice, LatticeError};
use crate::parameter::Parameter;

/// `lateral x lateral` columns of `layers` cells of side `a0` (m), every
/// parameter [`Source::Assumed`](crate::parameter::Source::Assumed) with no reference.
///
/// The one definition of the cubic test lattice: the validation modules, the
/// unit tests, the integration tests and the examples all build theirs here.
///
/// # Errors
///
/// [`LatticeError`] if the lattice is refused.
pub fn lattice_with(a0: f64, lateral: u32, layers: u32) -> Result<Lattice, LatticeError> {
    let assumed = |v: f64, unit: &'static str| Parameter::assumed(v, unit);
    let side = f64::from(lateral) * a0;
    Lattice::from_parameters(
        assumed(a0, "m"),
        assumed(side * side, "m^2"),
        assumed(f64::from(layers) * a0, "m"),
    )
}

/// Symmetric relative difference `|a - b| / max(|a|, |b|)`; `0` when `a == b`
/// (so `0` against `0` is `0`, not `NaN`).
#[must_use]
pub fn rel_err(a: f64, b: f64) -> f64 {
    if a == b {
        0.0
    } else {
        (a - b).abs() / a.abs().max(b.abs())
    }
}

/// Relative difference to the reference `b` alone: `|a - b| / |b|`.
///
/// `NaN` or infinite when `b` is zero; use [`rel_err`] where the reference
/// can vanish.
#[must_use]
pub fn rel_err_ref(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// `|a - b| <= tol * |b|`: `a` agrees with the reference `b` to relative
/// tolerance `tol`. Written as a product, not through [`rel_err_ref`], so a
/// zero reference accepts only an exact match instead of yielding `NaN`.
#[must_use]
pub fn within_ref(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol * b.abs()
}

/// Thread counts the determinism check runs on by default.
pub const DEFAULT_THREAD_COUNTS: [usize; 3] = [1, 2, 8];

/// Runs `f` on a fresh rayon pool of exactly `threads` threads (or
/// sequentially when the `parallel` feature is disabled).
///
/// # Panics
///
/// Panics if `threads` is zero or the pool cannot be built.
#[cfg(feature = "parallel")]
pub fn on_threads<T: Send>(threads: usize, f: impl FnOnce() -> T + Send) -> T {
    assert!(threads > 0, "thread count must be positive");
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("rayon pool")
        .install(f)
}

/// Sequential fallback for `on_threads` when `parallel` is disabled.
///
/// # Panics
///
/// Panics if `threads` is zero.
#[cfg(not(feature = "parallel"))]
pub fn on_threads<T: Send>(threads: usize, f: impl FnOnce() -> T + Send) -> T {
    assert!(threads > 0, "thread count must be positive");
    f()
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

/// The begin marker line of the report block `name`, newline included.
fn begin_marker(prefix: &str, example: &str, name: &str) -> String {
    format!(
        "<!-- {prefix}{name}:begin generated by `cargo run --release --example {example}`; do not edit by hand -->\n"
    )
}

/// The end marker line of the report block `name`, without a newline.
fn end_marker(prefix: &str, name: &str) -> String {
    format!("<!-- {prefix}{name}:end -->")
}

/// The text an example prints for the report block `name`: the begin marker,
/// `body`, and the end marker, each marker on its own line.
///
/// `prefix` is the report's marker prefix (for example `m7-`) and `example`
/// is the name of the example that regenerates it.
#[must_use]
pub fn render_block(prefix: &str, example: &str, name: &str, body: &str) -> String {
    format!(
        "{}{body}{}\n",
        begin_marker(prefix, example, name),
        end_marker(prefix, name)
    )
}

/// The block `name` of `report`, between the marker comments written by
/// [`render_block`].
///
/// # Panics
///
/// Panics if a marker is missing from `report`.
#[must_use]
pub fn embedded_block<'a>(report: &'a str, prefix: &str, example: &str, name: &str) -> &'a str {
    let begin = begin_marker(prefix, example, name);
    let end = end_marker(prefix, name);
    let start = report
        .find(&begin)
        .unwrap_or_else(|| panic!("begin marker of {name} in the report"))
        + begin.len();
    let stop = report
        .find(&end)
        .unwrap_or_else(|| panic!("end marker of {name} in the report"));
    &report[start..stop]
}

/// Asserts that the block `name` of `report` equals `generated` byte for byte.
///
/// `report_path` appears only in the failure message, which tells the reader
/// how to regenerate the block.
///
/// # Panics
///
/// Panics if a marker is missing from `report` or the block differs.
pub fn assert_embedded_block(
    report: &str,
    prefix: &str,
    example: &str,
    report_path: &str,
    name: &str,
    generated: &str,
) {
    let embedded = embedded_block(report, prefix, example, name);
    assert!(
        embedded == generated,
        "{report_path} block {name} is stale; regenerate it with \
         `cargo run --release --example {example} -- {name}`.\n--- embedded\n{embedded}\n--- generated\n{generated}"
    );
}

#[cfg(all(test, feature = "parallel"))]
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

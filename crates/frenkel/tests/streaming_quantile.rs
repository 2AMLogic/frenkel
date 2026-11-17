//! M10 clause (d): streaming quantiles against an exact sort, within the
//! sketch's stated bound, and bit-identical on 1, 2 and 8 threads.
//!
//! The sample is a fixed-seed Weibull stream drawn in blocks of
//! [`DRAW_BLOCK`] through [`frenkel::rng`], so draw `i` is the same value
//! whatever the shard count, the thread count or the order the shards are
//! visited in. Every input here is test-only and `assumed`
//! (`docs/data-provenance.md`, row "`streaming_quantile` test inputs").
//!
//! The assertions are the two forms the source's guarantee actually takes
//! (`crates/frenkel/src/stats/streaming_quantile.rs`, module documentation):
//! the rank-query form `|R̂(x) − R(x)| ≤ Δ` and the quantile-query form
//! `|R(q̂(p)) − (n − 1) p| ≤ Δ + w_max − 1`. The **value** difference against
//! `compliance::quantile` is only reported, never asserted: the same rank
//! error is a tiny value error near the median and a large one in the low
//! tail, so a value tolerance would pass vacuously or fail spuriously.

use frenkel::compliance::quantile;
use frenkel::rng::{open_unit_uniform, stream};
use frenkel::stats::streaming_quantile::{
    capacity_for, stated_rank_error_bound, StreamingQuantile,
};
use frenkel::stats::weibull::Weibull;
use frenkel::testing::assert_f64_bits_identical_across_threads;

/// Seed of the draws (assumed).
const SEED: u64 = 0x5110_0551;
/// Weibull slope of the test sample (assumed).
const BETA: f64 = 1.4;
/// Weibull scale of the test sample, s (assumed).
const ETA: f64 = 1.0e3;
/// Compactor capacity — the sketch's accuracy setting (assumed). Chosen so
/// the stated rank error at [`N_FULL`] is at most [`EPSILON`]; asserted in
/// `the_capacity_meets_the_target_rank_error`.
const K: usize = 1024;
/// Target rank error the capacity is chosen for, as a fraction of `n`
/// (assumed).
const EPSILON: f64 = 0.01;
/// Shards the parallel sketch is built from. **A constant**, never
/// `rayon::current_num_threads()`: a shard count that moved with the thread
/// count would give a different compaction history on 1, 2 and 8 threads.
const SHARDS: usize = 16;
/// Draws per keyed stream. Fixes the draw of index `i` independently of how
/// the stream is cut into shards.
const DRAW_BLOCK: u64 = 1024;
/// Probability levels checked, spanning the low tail a Weibull plot cares
/// about and both ends of the range.
const LEVELS: [f64; 11] = [
    0.0, 0.0001, 0.001, 0.01, 0.05, 0.1, 0.5, 0.9, 0.99, 0.999, 1.0,
];

/// Stream length of the tests that run by default.
const N_SMALL: u64 = 100_000;
/// Stream length clause (d) is checked at.
const N_FULL: u64 = 1_000_000;

/// The test distribution.
fn weibull() -> Weibull {
    Weibull::new(BETA, ETA).expect("valid Weibull")
}

/// Blocks a stream of `n` draws is cut into.
fn blocks(n: u64) -> u64 {
    n.div_ceil(DRAW_BLOCK)
}

/// The draws of block `b` of an `n`-draw stream, in index order.
///
/// Block `b` takes its uniforms from the single stream `(SEED, b, 0)`, so a
/// draw depends on its index alone.
fn block(w: &Weibull, b: u64, n: u64) -> Vec<f64> {
    let first = b * DRAW_BLOCK;
    let count = DRAW_BLOCK.min(n - first);
    let mut rng = stream(SEED, u32::try_from(b).expect("block index fits u32"), 0);
    (0..count)
        .map(|_| w.quantile(open_unit_uniform(&mut rng)))
        .collect()
}

/// The blocks shard `s` of `SHARDS` owns: a contiguous, thread-independent
/// range of block indices.
fn shard_blocks(s: usize, n: u64) -> std::ops::Range<u64> {
    let b = blocks(n);
    let s = s as u64;
    let shards = SHARDS as u64;
    (b * s) / shards..(b * (s + 1)) / shards
}

/// The whole stream, in index order.
fn sample(n: u64) -> Vec<f64> {
    let w = weibull();
    (0..blocks(n)).flat_map(|b| block(&w, b, n)).collect()
}

/// A sketch fed the whole stream one value at a time.
fn sequential(n: u64) -> StreamingQuantile {
    let w = weibull();
    let mut sketch = StreamingQuantile::new(K).expect("valid capacity");
    for b in 0..blocks(n) {
        sketch.extend(block(&w, b, n)).expect("finite draws");
    }
    sketch
}

/// A sketch built from [`SHARDS`] sub-streams in parallel and merged in shard
/// order.
fn sharded(n: u64) -> StreamingQuantile {
    let w = weibull();
    StreamingQuantile::from_shards(K, SHARDS, |s| {
        shard_blocks(s, n)
            .flat_map(|b| block(&w, b, n))
            .collect::<Vec<_>>()
            .into_iter()
    })
    .expect("valid shard build")
}

/// The sorted exact sample.
fn sorted(n: u64) -> Vec<f64> {
    let mut v = sample(n);
    v.sort_unstable_by(f64::total_cmp);
    v
}

/// Number of values of `sorted` strictly below `x` — the true rank.
fn true_rank(sorted: &[f64], x: f64) -> u64 {
    sorted.partition_point(|&y| y < x) as u64
}

/// Asserts both forms of the bound on `sketch` against the exact `sorted`,
/// and reports the value differences.
fn check_bound(sketch: &StreamingQuantile, sorted: &[f64], what: &str) {
    let n = sorted.len() as u64;
    assert_eq!(sketch.len(), n, "{what}: the sketch saw every draw");

    let delta = sketch.rank_error_bound();
    let stated = stated_rank_error_bound(n, K);
    assert!(
        delta as f64 <= stated,
        "{what}: the realised bound {delta} exceeds the stated closed form {stated}"
    );
    let query = sketch.quantile_rank_error_bound();

    println!(
        "{what}: n = {n}, k = {K}, levels = {}, retained = {}, Δ = {delta} ({:.4} n), \
         query bound = {query} ({:.4} n), stated = {stated:.0} ({:.4} n)",
        sketch.levels(),
        sketch.retained(),
        delta as f64 / n as f64,
        query as f64 / n as f64,
        stated / n as f64,
    );

    for p in LEVELS {
        // Rank-query form: the sketch's estimate of the rank of a value.
        let exact = quantile(sorted, p).expect("exact quantile");
        let estimated = sketch.rank_estimate(exact);
        let truth = true_rank(sorted, exact);
        let err = estimated.abs_diff(truth);
        assert!(
            err <= delta,
            "{what}: rank estimate of the exact p = {p} quantile is off by {err} > Δ = {delta}"
        );

        // Quantile-query form: the true rank of the sketch's answer.
        let answer = sketch.quantile(p).expect("sketch quantile");
        let target = ((n - 1) as f64 * p).round() as u64;
        let rank = true_rank(sorted, answer);
        let shift = rank.abs_diff(target);
        assert!(
            shift <= query,
            "{what}: the p = {p} answer {answer} has true rank {rank}, \
             {shift} from the target {target} > {query}"
        );

        // Reported, never asserted: the value difference.
        println!(
            "  p = {p:<7} exact = {exact:.6e} sketch = {answer:.6e} \
             rank err = {err:<6} rank shift = {shift:<6} value rel = {:.3e}",
            (answer - exact).abs() / exact.abs().max(f64::MIN_POSITIVE)
        );
    }
}

#[test]
fn sequential_sketch_is_within_the_stated_bound_at_1e5() {
    let sorted = sorted(N_SMALL);
    check_bound(&sequential(N_SMALL), &sorted, "sequential, 1e5");
}

#[test]
fn sharded_sketch_is_within_the_stated_bound_at_1e5() {
    let sorted = sorted(N_SMALL);
    check_bound(&sharded(N_SMALL), &sorted, "sharded, 1e5");
}

#[test]
fn sequential_sketch_is_within_the_stated_bound_at_1e6() {
    let sorted = sorted(N_FULL);
    check_bound(&sequential(N_FULL), &sorted, "sequential, 1e6");
}

#[test]
fn sharded_sketch_is_within_the_stated_bound_at_1e6() {
    let sorted = sorted(N_FULL);
    check_bound(&sharded(N_FULL), &sorted, "sharded, 1e6");
}

#[test]
fn sharded_sketch_is_bit_identical_on_1_2_and_8_threads() {
    let answers = assert_f64_bits_identical_across_threads(|| {
        let sketch = sharded(N_SMALL);
        let mut out: Vec<f64> = LEVELS
            .iter()
            .map(|&p| sketch.quantile(p).expect("sketch quantile"))
            .collect();
        out.push(sketch.retained() as f64);
        out.push(sketch.rank_error_bound() as f64);
        out
    });
    assert_eq!(answers.len(), LEVELS.len() + 2);
}

#[test]
fn sharded_sketch_is_bit_identical_on_1_2_and_8_threads_at_1e6() {
    let answers = assert_f64_bits_identical_across_threads(|| {
        let sketch = sharded(N_FULL);
        LEVELS
            .iter()
            .map(|&p| sketch.quantile(p).expect("sketch quantile"))
            .collect()
    });
    assert_eq!(answers.len(), LEVELS.len());
}

#[test]
fn the_capacity_meets_the_target_rank_error() {
    assert!(
        stated_rank_error_bound(N_FULL, K) <= EPSILON * N_FULL as f64,
        "k = {K} states {} at n = {N_FULL}, above the {EPSILON} n target",
        stated_rank_error_bound(N_FULL, K)
    );
    // `capacity_for` is the inverse: the smallest capacity that reaches the
    // target. `K` is a round number at or above it.
    let minimal = capacity_for(EPSILON, N_FULL).expect("a capacity reaches 1 % at 1e6");
    assert!(
        minimal <= K,
        "the minimal capacity {minimal} exceeds K = {K}"
    );
    println!("k = {K}; the minimal capacity for {EPSILON} n at n = {N_FULL} is {minimal}");
}

#[test]
fn retained_size_is_within_the_stated_space() {
    let small = sequential(N_SMALL);
    let full = sequential(N_FULL);

    // The stated space is k items per level, over at most
    // floor(log2(n / k)) + 1 levels that can compact, plus the top level the
    // last compaction creates.
    for (n, s) in [(N_SMALL, &small), (N_FULL, &full)] {
        assert!(
            s.retained() <= K * s.levels(),
            "n = {n}: retained {} exceeds k × levels = {}",
            s.retained(),
            K * s.levels()
        );
        let allowed = (n as f64 / K as f64).log2().floor() as usize + 2;
        assert!(
            s.levels() <= allowed,
            "n = {n}: {} levels, more than the {allowed} the stated space allows",
            s.levels()
        );
    }

    // Logarithmic in n: a tenfold stream grows the retained set by at most
    // the levels it adds, never by a factor of ten.
    let added = full.levels().saturating_sub(small.levels());
    assert!(
        full.retained() <= small.retained() + K * added,
        "retained grew from {} to {}, more than the {added} levels added allow",
        small.retained(),
        full.retained()
    );
    println!(
        "retained: {} items at n = {N_SMALL} ({} levels), {} items at n = {N_FULL} ({} levels)",
        small.retained(),
        small.levels(),
        full.retained(),
        full.levels()
    );
}

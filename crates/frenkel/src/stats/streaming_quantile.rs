//! Streaming quantiles of a breakdown sample in bounded memory (M10).
//!
//! # What this is
//!
//! A **compactor hierarchy**: the data structure of Z. Karnin, K. Lang and
//! E. Liberty, "Optimal quantile approximation in streams", FOCS 2016, 71,
//! doi:10.1109/FOCS.2016.17 (arXiv 1603.05346), **\[read\]** (v2, 5 Apr 2016).
//! Level `h` holds items that each stand for `w_h = 2^h` values of the stream.
//! A level that reaches its capacity `k` is *compacted*: its items are sorted
//! and every second one is promoted to level `h + 1`, where each promoted item
//! carries twice the weight. The paper's §2: a single compaction of a
//! weight-`w` compactor changes the rank of any query by at most `w`,
//! whatever the capacity.
//!
//! This module builds the **deterministic** scheme, the one the paper states
//! in §1.2 as an extension of the earlier construction of Manku,
//! Rajagopalan and Lindsay (**\[secondhand\]**: named only as Karnin, Lang
//! and Liberty report it, and no number is taken from it): equal capacities
//! `k` at every level, and a worst-case rank error of at most
//!
//! ```text
//! n log₂(n / k) / k
//! ```
//!
//! for a stream of `n` values, in `O(k log₂(n / k))` retained items.
//! [`stated_rank_error_bound`] evaluates it as `n (⌊log₂(n / k)⌋ + 1) / k`,
//! the same expression with the level count rounded the safe way: the
//! re-derivation below counts the levels that can compact at all, and there
//! are `⌊log₂(n / k)⌋ + 1` of them, one more than `log₂(n / k)` when that is
//! a whole number.
//!
//! # Why the deterministic scheme, and not the paper's own result
//!
//! The paper's contribution is the *randomized* hierarchy: capacities decay
//! geometrically (`k_h = ⌈k c^(H − h)⌉ + 1` for `c ∈ (0.5, 1)`, proof of
//! Theorem 1) and each compaction keeps the odd or the even items with equal
//! probability, which buys `O((1/ε)√log(1/δ))` space (Theorem 1 and
//! Corollary 1, both mergeable) instead of `O((1/ε) log²(εn))`. Its guarantee
//! is probabilistic: rank error at most `εn` **with probability `1 − δ`**
//! (Eqs. (3) and (4)).
//!
//! Roadmap M10 clause (d) asks that "streaming quantiles agree with an exact
//! sort within the sketch's stated bound". A probabilistic bound cannot be
//! asserted as an invariant — a test of it is a test of one draw of a random
//! event, and under geometrically decaying capacities the worst case over the
//! coin flips is far worse than the bound. The deterministic scheme's bound
//! holds for **every** stream, so clause (d) becomes a real assertion.
//!
//! The price is the extra `log` factor in space: equal capacities keep `k`
//! items at each of the `log₂(n / k)` levels, where decaying capacities keep
//! `O(k)` items in total. Measured at `k` = 1024 and `n` = 10⁶ that is 3136
//! `f64`s, 25 kB, against a sketch of some hundreds of items for a
//! comparable error — immaterial at the sample counts frenkel runs, and the
//! gap only matters as `ε` falls.
//!
//! The bound is also re-derived here, so the number does not rest on the
//! reading alone. A compaction at level `h` consumes `k` items of weight
//! `2^h`, so it moves `k · 2^h` of the stream's `n` units of weight up one
//! level for good; hence level `h` compacts at most `m_h ≤ n / (k 2^h)` times.
//! Each of those compactions moves any rank by at most `w_h = 2^h` (§2), so
//! the total is at most `Σ_h m_h 2^h`. Level `h + 1` receives `k 2^h` of
//! weight from every compaction at level `h`, so `m_h 2^h ≤ m_(h−1) 2^(h−1)`
//! and each level contributes at most `m_0 ≤ n / k`. A level can compact at
//! all only if `k 2^h ≤ n`, so there are at most `H = ⌊log₂(n / k)⌋ + 1` of
//! them and the total is at most `H n / k`.
//! [`StreamingQuantile::rank_error_bound`] returns the realised
//! `Σ_h m_h 2^h`, which is what the tests assert against;
//! [`stated_rank_error_bound`] returns the closed form above.
//!
//! # No randomness, and determinism across thread counts
//!
//! Nothing here draws from [`crate::rng`]. The paper's coin flip is the only
//! randomness in the construction, and the deterministic scheme replaces it
//! with the parity of the level's own compaction counter: compaction `m` at
//! level `h` keeps the items at even indices when `m` is even and at odd
//! indices when `m` is odd. That is the deterministic counterpart of §2's
//! random parity choice — it alternates which side of each retained pair is
//! kept, so the systematic bias of a fixed parity cancels between successive
//! compactions, and the worst-case bound above is untouched either way. A
//! sketch is therefore a pure function of the values it was fed, the order
//! they arrived in and `k`.
//!
//! Thread-count determinism (`CLAUDE.md`) needs one more thing of the caller:
//! the **number of sub-streams must not move with the thread count**. A
//! sketch built per rayon worker has a different compaction history on 1, 2
//! and 8 threads however carefully the parts are merged.
//! [`StreamingQuantile::from_shards`] takes the shard count as an explicit
//! argument for that reason, streams the shards in parallel on the current
//! pool and merges them in **shard index order**, never completion order. The
//! precedent is the thread-independent `CHUNK` of
//! `crates/frenkel/tests/determinism.rs`.
//!
//! # The bound's form: rank, not value
//!
//! The guarantee is on **rank**. [`StreamingQuantile::rank_estimate`] of any
//! value is within [`StreamingQuantile::rank_error_bound`] of the true number
//! of stream values below it. `|q̂(p) − q_exact(p)|` is *not* bounded: on a
//! Weibull sample the same rank error is a tiny value error near the median
//! and a large one in the low tail, which is exactly where a Weibull plot is
//! most interesting. So the honest claim of this block is the rank bound, and
//! the tests assert the rank and only report the value difference.
//!
//! # What it is not for
//!
//! A sketch **cannot** feed [`super::weibull::fit`], [`super::mixture`] or
//! [`super::model_selection`]. Those are censored maximum-likelihood fits over
//! the whole sample, and they need every value with its censoring flag, not a
//! weighted summary of the order statistics. M11 keeps reading samples.
//! [`super::weibull::weibull_plot`] is likewise one row per sample and cannot
//! be a sketch output; a Weibull plot of a sketched run is drawn by the caller
//! from [`StreamingQuantile::quantile`] at a chosen set of probabilities.
//!
//! # Example
//!
//! ```
//! use frenkel::stats::streaming_quantile::StreamingQuantile;
//!
//! let mut sketch = StreamingQuantile::new(64).unwrap();
//! for i in 1..=10_000u32 {
//!     sketch.push(f64::from(i)).unwrap();
//! }
//! let median = sketch.quantile(0.5).unwrap();
//! // The values are 1 .. 10000 at unit spacing, so a rank error of r is a
//! // value error of r: the exact median 5000.5 is within the sketch's own
//! // quantile-query bound, plus the one step from rank to value.
//! let bound = sketch.quantile_rank_error_bound() as f64 + 1.0;
//! assert!((median - 5000.5).abs() <= bound, "{median} off by more than {bound}");
//! ```

#[cfg(feature = "parallel")]
use rayon::prelude::*;

/// Why a sketch refused its input.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum StreamingQuantileError {
    /// The compactor capacity is odd, or below 2. An odd capacity cannot be
    /// halved without changing the total weight the sketch stands for.
    InvalidCapacity {
        /// The capacity asked for.
        k: usize,
    },
    /// A pushed value is NaN or infinite. The sketch orders its items, and a
    /// NaN has no place in a total order of stream values.
    InvalidSample {
        /// The offending value.
        value: f64,
    },
    /// Two sketches of different capacities were merged.
    CapacityMismatch {
        /// Capacity of the sketch merged into.
        into: usize,
        /// Capacity of the sketch merged from.
        from: usize,
    },
    /// A shard count of zero.
    InvalidShards,
}

impl std::fmt::Display for StreamingQuantileError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidCapacity { k } => {
                write!(f, "compactor capacity {k} is not even and at least 2")
            }
            Self::InvalidSample { value } => write!(f, "sample {value} is not finite"),
            Self::CapacityMismatch { into, from } => {
                write!(f, "cannot merge capacity {from} into capacity {into}")
            }
            Self::InvalidShards => f.write_str("shard count must be positive"),
        }
    }
}

impl std::error::Error for StreamingQuantileError {}

/// The stated worst-case rank error of the deterministic compactor hierarchy
/// of capacity `k` on a stream of `n` values:
/// `n (⌊log₂(n / k)⌋ + 1) / k`, and `0` while `n < k` (nothing has been
/// compacted yet, so the sketch is exact).
///
/// The boundary is `n < k`, not `n <= k`: [`StreamingQuantile::push`] compacts
/// a level once it holds `k` items, so the `k`-th value already compacts level
/// 0 and the sketch is no longer exact. The closed form is correct there —
/// `k (⌊log₂ 1⌋ + 1) / k = 1` — so only values below the capacity short-circuit.
///
/// Karnin, Lang and Liberty 2016, §1.2, re-derived in the module
/// documentation. [`StreamingQuantile::rank_error_bound`] is the realised
/// error bound of a particular history and never exceeds this.
#[must_use]
pub fn stated_rank_error_bound(n: u64, k: usize) -> f64 {
    if k == 0 || n < k as u64 {
        return 0.0;
    }
    let n = n as f64;
    let k = k as f64;
    // Levels that can compact at all: `h` with `k 2^h <= n`.
    let levels = (n / k).log2().floor() + 1.0;
    n * levels / k
}

/// Smallest even capacity `k >= 2` whose [`stated_rank_error_bound`] on a
/// stream of `n` values is at most `epsilon * n`, or `None` if `epsilon` is
/// not in `(0, 1]` or no `k` up to `n` reaches it.
///
/// The inverse of [`stated_rank_error_bound`], for a caller who knows the rank
/// error it needs rather than the capacity.
#[must_use]
pub fn capacity_for(epsilon: f64, n: u64) -> Option<usize> {
    if !(epsilon.is_finite() && epsilon > 0.0 && epsilon <= 1.0) {
        return None;
    }
    let target = epsilon * n as f64;
    let mut k = 2usize;
    while (k as u64) <= n.max(2) {
        if stated_rank_error_bound(n, k) <= target {
            return Some(k);
        }
        k += 2;
    }
    None
}

/// A streaming quantile sketch: a deterministic compactor hierarchy.
///
/// Feed it with [`StreamingQuantile::push`] or
/// [`StreamingQuantile::extend`], query it with
/// [`StreamingQuantile::quantile`] or [`StreamingQuantile::rank_estimate`],
/// and combine two with [`StreamingQuantile::merge`]. See the module
/// documentation for the guarantee and its form.
#[derive(Debug, Clone, PartialEq)]
pub struct StreamingQuantile {
    /// Compactor capacity, even and at least 2.
    k: usize,
    /// `levels[h]` holds the items of weight `2^h`. Always at least one level.
    levels: Vec<Vec<f64>>,
    /// `compactions[h]` counts the compactions level `h` has performed, over
    /// this sketch's whole history including the histories merged into it.
    compactions: Vec<u64>,
    /// Values accepted, over the same history.
    n: u64,
}

impl StreamingQuantile {
    /// A sketch of compactor capacity `k`.
    ///
    /// Larger `k` costs `k` items per level and divides the rank error by
    /// `k`; [`capacity_for`] picks one from a target error.
    ///
    /// # Errors
    ///
    /// [`StreamingQuantileError::InvalidCapacity`] unless `k` is even and at
    /// least 2.
    pub fn new(k: usize) -> Result<Self, StreamingQuantileError> {
        if k < 2 || !k.is_multiple_of(2) {
            return Err(StreamingQuantileError::InvalidCapacity { k });
        }
        Ok(Self {
            k,
            levels: vec![Vec::new()],
            compactions: vec![0],
            n: 0,
        })
    }

    /// Accepts one value of the stream.
    ///
    /// Any finite value is accepted, including zero, a negative value and a
    /// repeat: the sketch is a rank structure over a total order and needs no
    /// more of its input than that. ([`super::weibull::fit`] refuses a
    /// non-positive sample because its log-likelihood has no value there;
    /// that is a property of the fit, not of the ordering.)
    ///
    /// # Errors
    ///
    /// [`StreamingQuantileError::InvalidSample`] if `t` is NaN or infinite.
    pub fn push(&mut self, t: f64) -> Result<(), StreamingQuantileError> {
        if !t.is_finite() {
            return Err(StreamingQuantileError::InvalidSample { value: t });
        }
        self.n += 1;
        self.levels[0].push(t);
        // Only level 0 grew, so the cascade stops at the first level that is
        // still under capacity.
        let mut h = 0;
        while h < self.levels.len() && self.levels[h].len() >= self.k {
            self.compact(h);
            h += 1;
        }
        Ok(())
    }

    /// Accepts every value of `values`, in the order they arrive.
    ///
    /// # Errors
    ///
    /// As [`StreamingQuantile::push`]. The values before the offending one
    /// have already been accepted.
    pub fn extend<I: IntoIterator<Item = f64>>(
        &mut self,
        values: I,
    ) -> Result<(), StreamingQuantileError> {
        for t in values {
            self.push(t)?;
        }
        Ok(())
    }

    /// Compacts level `h`: sorts it, promotes every second item to level
    /// `h + 1` at twice the weight, and leaves at most one item behind.
    ///
    /// Only an even-sized prefix is compacted, so the total weight
    /// `Σ_h 2^h |levels[h]|` stays exactly [`StreamingQuantile::len`]. The
    /// parity kept alternates with the level's compaction counter (module
    /// documentation).
    fn compact(&mut self, h: usize) {
        if h + 1 == self.levels.len() {
            self.levels.push(Vec::new());
            self.compactions.push(0);
        }
        let mut items = std::mem::take(&mut self.levels[h]);
        items.sort_unstable_by(f64::total_cmp);
        // Keep the odd part out of the compaction so the weight is conserved.
        let even = items.len() - items.len() % 2;
        let offset = usize::try_from(self.compactions[h] % 2).expect("0 or 1");
        for i in (offset..even).step_by(2) {
            self.levels[h + 1].push(items[i]);
        }
        self.levels[h].extend_from_slice(&items[even..]);
        self.compactions[h] += 1;
    }

    /// Compacts every over-capacity level from the bottom up. Used after a
    /// merge, where more than one level can be over capacity at once.
    fn rebalance(&mut self) {
        let mut h = 0;
        while h < self.levels.len() {
            while self.levels[h].len() >= self.k {
                self.compact(h);
            }
            h += 1;
        }
    }

    /// Values accepted.
    #[must_use]
    pub const fn len(&self) -> u64 {
        self.n
    }

    /// Whether no value has been accepted.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.n == 0
    }

    /// The compactor capacity.
    #[must_use]
    pub const fn capacity(&self) -> usize {
        self.k
    }

    /// Items retained — the sketch's memory, in `f64`s.
    #[must_use]
    pub fn retained(&self) -> usize {
        self.levels.iter().map(Vec::len).sum()
    }

    /// Compactor levels held. The highest level's items weigh
    /// `2^(levels() − 1)` each.
    #[must_use]
    pub fn levels(&self) -> usize {
        self.levels.len()
    }

    /// Compactions performed by each level, lowest first, over this sketch's
    /// whole history (merged histories included).
    #[must_use]
    pub fn compactions(&self) -> &[u64] {
        &self.compactions
    }

    /// The realised rank-error bound `Δ = Σ_h m_h 2^h` of this sketch's
    /// history: [`StreamingQuantile::rank_estimate`] of any value is within
    /// `Δ` of the true number of accepted values below it.
    ///
    /// Each compaction at level `h` moves any rank by at most `2^h` (Karnin,
    /// Lang and Liberty 2016, §2), and the errors of a merge add, because the
    /// estimate of the merged sketch is the sum of the two estimates. Never
    /// exceeds [`stated_rank_error_bound`] of
    /// [`StreamingQuantile::len`] and [`StreamingQuantile::capacity`].
    #[must_use]
    pub fn rank_error_bound(&self) -> u64 {
        self.compactions
            .iter()
            .enumerate()
            .map(|(h, &m)| m.saturating_mul(1u64 << h.min(63)))
            .fold(0u64, u64::saturating_add)
    }

    /// The heaviest weight any retained item carries, `0` when empty.
    #[must_use]
    pub fn heaviest_weight(&self) -> u64 {
        self.levels
            .iter()
            .enumerate()
            .filter(|(_, items)| !items.is_empty())
            .map(|(h, _)| 1u64 << h.min(63))
            .max()
            .unwrap_or(0)
    }

    /// The rank-error bound of a **quantile** query:
    /// `Δ + w_max − 1`, with `Δ` = [`StreamingQuantile::rank_error_bound`]
    /// and `w_max` = [`StreamingQuantile::heaviest_weight`].
    ///
    /// Inverting the rank estimate costs the extra `w_max − 1`.
    /// [`StreamingQuantile::quantile`] returns the retained item `v` whose
    /// weight interval covers the target rank `j`, so the sketch's own
    /// estimate `R̂(v)` lies in `[j − w(v) + 1, j]`, and `|R̂(v) − R(v)| ≤ Δ`
    /// then puts the true rank `R(v)` in `[j − w(v) + 1 − Δ, j + Δ]`.
    #[must_use]
    pub fn quantile_rank_error_bound(&self) -> u64 {
        self.rank_error_bound() + self.heaviest_weight().saturating_sub(1)
    }

    /// Estimated number of accepted values strictly below `x`: the weighted
    /// count of retained items below `x`.
    ///
    /// Within [`StreamingQuantile::rank_error_bound`] of the true count. `0`
    /// for a NaN `x`, which no retained item compares below.
    #[must_use]
    pub fn rank_estimate(&self, x: f64) -> u64 {
        self.levels
            .iter()
            .enumerate()
            .map(|(h, items)| {
                let below = items.iter().filter(|&&v| v < x).count() as u64;
                below * (1u64 << h.min(63))
            })
            .sum()
    }

    /// The retained items as `(value, weight)` pairs, ascending by value,
    /// ties by weight. A total order, so the result does not depend on the
    /// sort's stability.
    fn weighted_sorted(&self) -> Vec<(f64, u64)> {
        let mut out: Vec<(f64, u64)> = self
            .levels
            .iter()
            .enumerate()
            .flat_map(|(h, items)| {
                let w = 1u64 << h.min(63);
                items.iter().map(move |&v| (v, w))
            })
            .collect();
        out.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        out
    }

    /// The value at order index `j` (0-based) of the weighted multiset
    /// `items`, whose weights sum to [`StreamingQuantile::len`].
    fn order_statistic(items: &[(f64, u64)], j: u64) -> Option<f64> {
        let mut seen = 0u64;
        for &(v, w) in items {
            seen += w;
            if j < seen {
                return Some(v);
            }
        }
        None
    }

    /// The quantile of probability `p`, by the **same convention** as
    /// [`crate::compliance::quantile`] (Hyndman and Fan type 7, cited there):
    /// `h = (n − 1) p` and `Q = x_⌊h⌋ + (h − ⌊h⌋)(x_⌊h⌋₊₁ − x_⌊h⌋)`, applied
    /// to the weighted multiset the sketch retains.
    ///
    /// That multiset has total weight exactly `n`
    /// ([`StreamingQuantile::len`]), so the two functions are comparable
    /// without a second definition: the sketch's answer and
    /// `compliance::quantile` of the exact sorted sample are the same
    /// functional of two multisets of the same size. The difference between
    /// them is bounded on **rank**, not on value — see the module
    /// documentation.
    ///
    /// Returns `None` for an empty sketch or `p` outside `[0, 1]`.
    #[must_use]
    pub fn quantile(&self, p: f64) -> Option<f64> {
        if self.n == 0 || !(0.0..=1.0).contains(&p) {
            return None;
        }
        let items = self.weighted_sorted();
        let h = (self.n - 1) as f64 * p;
        let lo = h.floor();
        // `h` is in [0, n − 1], so the cast is exact.
        let i = lo as u64;
        let frac = h - lo;
        let x_i = Self::order_statistic(&items, i)?;
        let x_hi = Self::order_statistic(&items, (i + 1).min(self.n - 1))?;
        Some(frac.mul_add(x_hi - x_i, x_i))
    }

    /// Merges `other` into `self`: level-wise, then compacts from the bottom
    /// up.
    ///
    /// The result stands for the union of the two streams. Its rank error is
    /// bounded by the sum of the two histories' bounds plus the compactions
    /// the merge itself performs, which is what
    /// [`StreamingQuantile::rank_error_bound`] returns after this call: the
    /// merged estimate of any value is the sum of the two sketches' estimates,
    /// so their errors add.
    ///
    /// Merging is **not** the same as feeding the values in sequence: the
    /// compaction history differs, so the two give different (each
    /// in-bound) answers. Merge in a fixed order — see
    /// [`StreamingQuantile::from_shards`].
    ///
    /// # Errors
    ///
    /// [`StreamingQuantileError::CapacityMismatch`] if the capacities differ.
    pub fn merge(&mut self, other: &Self) -> Result<(), StreamingQuantileError> {
        if other.k != self.k {
            return Err(StreamingQuantileError::CapacityMismatch {
                into: self.k,
                from: other.k,
            });
        }
        while self.levels.len() < other.levels.len() {
            self.levels.push(Vec::new());
            self.compactions.push(0);
        }
        for (h, items) in other.levels.iter().enumerate() {
            self.levels[h].extend_from_slice(items);
            self.compactions[h] += other.compactions[h];
        }
        self.n += other.n;
        self.rebalance();
        Ok(())
    }

    /// Streams `shards` sub-streams in parallel on the current rayon pool and
    /// merges the sub-sketches in **shard index order**.
    ///
    /// `stream(s)` yields the values of shard `s`. The caller fixes `shards`;
    /// it must **not** be derived from the thread count, or the compaction
    /// history — and so the answer — moves with it. With a fixed `shards` and
    /// a shard decomposition fixed by value index, the result is bit-identical
    /// on any thread count, which is roadmap M10 clause (d).
    ///
    /// # Errors
    ///
    /// [`StreamingQuantileError::InvalidShards`] for `shards == 0`, otherwise
    /// as [`StreamingQuantile::new`] and [`StreamingQuantile::push`].
    pub fn from_shards<F, I>(
        k: usize,
        shards: usize,
        stream: F,
    ) -> Result<Self, StreamingQuantileError>
    where
        F: Fn(usize) -> I + Sync + Send,
        I: Iterator<Item = f64>,
    {
        if shards == 0 {
            return Err(StreamingQuantileError::InvalidShards);
        }
        // `collect` into a Vec keeps shard order, whatever order the shards
        // finish in.
        let build_shard = |s: usize| -> Result<Self, StreamingQuantileError> {
            let mut part = Self::new(k)?;
            part.extend(stream(s))?;
            Ok(part)
        };
        #[cfg(feature = "parallel")]
        let parts = (0..shards)
            .into_par_iter()
            .map(build_shard)
            .collect::<Result<Vec<Self>, StreamingQuantileError>>()?;
        #[cfg(not(feature = "parallel"))]
        let parts = (0..shards)
            .map(build_shard)
            .collect::<Result<Vec<Self>, StreamingQuantileError>>()?;
        let mut out = Self::new(k)?;
        for part in &parts {
            out.merge(part)?;
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::{capacity_for, stated_rank_error_bound, StreamingQuantile, StreamingQuantileError};
    use crate::compliance::quantile;

    /// A sketch of capacity `k` fed `1 ..= n`.
    fn ramp(k: usize, n: u32) -> StreamingQuantile {
        let mut s = StreamingQuantile::new(k).unwrap();
        s.extend((1..=n).map(f64::from)).unwrap();
        s
    }

    /// The total weight the sketch stands for, which must equal `len`:
    /// every retained item is finite, so `rank_estimate(+inf)` counts all of
    /// them with their weights.
    fn total_weight(s: &StreamingQuantile) -> u64 {
        s.rank_estimate(f64::INFINITY)
    }

    #[test]
    fn capacity_must_be_even_and_at_least_two() {
        for k in [0usize, 1, 3, 255] {
            assert_eq!(
                StreamingQuantile::new(k).unwrap_err(),
                StreamingQuantileError::InvalidCapacity { k }
            );
        }
        assert!(StreamingQuantile::new(2).is_ok());
    }

    #[test]
    fn an_empty_sketch_answers_nothing() {
        let s = StreamingQuantile::new(4).unwrap();
        assert!(s.is_empty());
        assert_eq!(s.len(), 0);
        assert_eq!(s.quantile(0.5), None);
        assert_eq!(s.rank_estimate(1.0), 0);
        assert_eq!(s.rank_error_bound(), 0);
        assert_eq!(s.heaviest_weight(), 0);
    }

    #[test]
    fn one_value_is_every_quantile() {
        let mut s = StreamingQuantile::new(4).unwrap();
        s.push(7.5).unwrap();
        for p in [0.0, 0.25, 0.5, 1.0] {
            assert_eq!(s.quantile(p), Some(7.5));
        }
        assert_eq!(s.quantile(-0.1), None);
        assert_eq!(s.quantile(1.1), None);
        assert_eq!(s.quantile(f64::NAN), None);
    }

    #[test]
    fn a_non_finite_sample_is_refused() {
        let mut s = StreamingQuantile::new(4).unwrap();
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            // Compared by variant: a NaN payload is not equal to itself.
            assert!(
                matches!(
                    s.push(bad),
                    Err(StreamingQuantileError::InvalidSample { .. })
                ),
                "{bad} was accepted"
            );
        }
        assert_eq!(s.len(), 0);
        // Zero and a negative value are accepted: the sketch only orders.
        s.push(0.0).unwrap();
        s.push(-3.0).unwrap();
        assert_eq!(s.quantile(0.0), Some(-3.0));
    }

    #[test]
    fn below_the_capacity_the_sketch_is_exact() {
        // Nothing has compacted, so the retained multiset is the sample and
        // the answer must equal `compliance::quantile` bit for bit.
        let s = ramp(16, 15);
        let exact: Vec<f64> = (1..=15).map(f64::from).collect();
        assert_eq!(s.rank_error_bound(), 0);
        assert_eq!(s.retained(), 15);
        for p in [0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0] {
            assert_eq!(s.quantile(p), quantile(&exact, p), "p = {p}");
        }
    }

    #[test]
    fn the_total_weight_is_always_the_count() {
        for n in [1u32, 2, 7, 8, 9, 100, 1000, 4097] {
            let s = ramp(4, n);
            assert_eq!(
                total_weight(&s),
                u64::from(n),
                "weight is not conserved at n = {n}"
            );
        }
    }

    #[test]
    fn the_realised_bound_never_exceeds_the_stated_one() {
        for k in [4usize, 16, 64] {
            // `n == k` is where the first compaction lands (level 0 fills on
            // the `k`-th push), and `n == k + 1` is the first stream the closed
            // form covers; both are swept per `k` because a bound that is only
            // checked well above the capacity cannot catch an error at it.
            let boundary = [k as u32, k as u32 + 1];
            for n in boundary.into_iter().chain([100u32, 1000, 10_000]) {
                let s = ramp(k, n);
                assert!(
                    s.rank_error_bound() as f64 <= stated_rank_error_bound(u64::from(n), k),
                    "n = {n}, k = {k}: {} > {}",
                    s.rank_error_bound(),
                    stated_rank_error_bound(u64::from(n), k)
                );
            }
        }
    }

    #[test]
    fn the_rank_bound_holds_on_a_ramp() {
        let n = 20_000u32;
        let s = ramp(32, n);
        let delta = s.rank_error_bound();
        // The exact rank of the value `x` in `1 ..= n` is `x - 1`.
        for x in [1u32, 2, 100, 5_000, 10_000, 19_999, 20_000] {
            let truth = u64::from(x - 1);
            assert!(
                s.rank_estimate(f64::from(x)).abs_diff(truth) <= delta,
                "rank of {x} is off by more than {delta}"
            );
        }
    }

    #[test]
    fn a_duplicate_heavy_stream_is_in_bound() {
        // Ten distinct values, a thousand of each, pushed interleaved.
        let mut s = StreamingQuantile::new(8).unwrap();
        for _ in 0..1000 {
            for v in 0..10u32 {
                s.push(f64::from(v)).unwrap();
            }
        }
        assert_eq!(s.len(), 10_000);
        assert_eq!(total_weight(&s), 10_000);
        let delta = s.rank_error_bound();
        for v in 0..10u64 {
            let truth = v * 1000;
            assert!(
                s.rank_estimate(v as f64).abs_diff(truth) <= delta,
                "rank of {v} is off by more than {delta}"
            );
        }
        // Every answer is one of the values that was pushed.
        for p in [0.0, 0.5, 1.0] {
            let q = s.quantile(p).unwrap();
            assert!((0.0..=9.0).contains(&q), "{q}");
        }
    }

    #[test]
    fn merging_an_empty_sketch_changes_nothing() {
        let mut s = ramp(8, 500);
        let before = s.clone();
        s.merge(&StreamingQuantile::new(8).unwrap()).unwrap();
        assert_eq!(s, before);

        let mut empty = StreamingQuantile::new(8).unwrap();
        empty.merge(&before).unwrap();
        assert_eq!(empty.len(), before.len());
        assert_eq!(empty.quantile(0.5), before.quantile(0.5));
    }

    #[test]
    fn merging_different_capacities_is_refused() {
        let mut a = StreamingQuantile::new(4).unwrap();
        let b = StreamingQuantile::new(8).unwrap();
        assert_eq!(
            a.merge(&b).unwrap_err(),
            StreamingQuantileError::CapacityMismatch { into: 4, from: 8 }
        );
    }

    #[test]
    fn a_merge_conserves_weight_and_stays_in_bound() {
        let a = ramp(8, 3_000);
        let mut b = StreamingQuantile::new(8).unwrap();
        b.extend((3_001..=7_000u32).map(f64::from)).unwrap();
        let mut merged = a.clone();
        merged.merge(&b).unwrap();

        assert_eq!(merged.len(), 7_000);
        assert_eq!(total_weight(&merged), 7_000);
        let delta = merged.rank_error_bound();
        assert!(delta >= a.rank_error_bound() + b.rank_error_bound());
        for x in [1u32, 2_999, 3_000, 3_001, 6_999, 7_000] {
            let truth = u64::from(x - 1);
            assert!(
                merged.rank_estimate(f64::from(x)).abs_diff(truth) <= delta,
                "merged rank of {x} is off by more than {delta}"
            );
        }
    }

    #[test]
    fn from_shards_needs_a_positive_shard_count() {
        assert_eq!(
            StreamingQuantile::from_shards(8, 0, |_| std::iter::empty()).unwrap_err(),
            StreamingQuantileError::InvalidShards
        );
    }

    #[test]
    fn from_shards_sees_every_value() {
        let s = StreamingQuantile::from_shards(8, 4, |shard| {
            let first = shard as u32 * 250 + 1;
            (first..first + 250).map(f64::from)
        })
        .unwrap();
        assert_eq!(s.len(), 1000);
        assert_eq!(total_weight(&s), 1000);
    }

    #[test]
    fn capacity_for_inverts_the_stated_bound() {
        let n = 1_000_000u64;
        for eps in [0.5, 0.1, 0.01, 0.001] {
            let k = capacity_for(eps, n).unwrap();
            assert!(k >= 2 && k.is_multiple_of(2), "k = {k}");
            assert!(stated_rank_error_bound(n, k) <= eps * n as f64);
            // Minimal: the next capacity down misses the target.
            if k > 2 {
                assert!(stated_rank_error_bound(n, k - 2) > eps * n as f64);
            }
        }
        assert_eq!(capacity_for(0.0, n), None);
        assert_eq!(capacity_for(1.5, n), None);
        assert_eq!(capacity_for(f64::NAN, n), None);
    }

    #[test]
    fn the_stated_bound_is_zero_only_below_the_capacity() {
        assert_eq!(stated_rank_error_bound(0, 16), 0.0);
        // `n < k`: no level can hold `k` items yet, so nothing has compacted.
        assert_eq!(stated_rank_error_bound(15, 16), 0.0);
        // `n == k`: the `k`-th push compacts level 0, which shifts a rank by
        // `2^0 = 1`. The closed form gives `k (⌊log₂ 1⌋ + 1) / k = 1`.
        assert_eq!(stated_rank_error_bound(16, 16), 1.0);
        assert_eq!(ramp(16, 16).rank_error_bound(), 1);
        assert!(stated_rank_error_bound(1_000_000, 16) > 0.0);
    }
}

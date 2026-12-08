//! Streaming quantiles of a run ([`run_quantiles`]): every sample's `t_BD`
//! is folded into a
//! [`StreamingQuantile`](crate::stats::streaming_quantile::StreamingQuantile)
//! as it comes out of the integrator, so a run needs no per-sample table.
//!
//! [`run`](super::run) returns a [`SampleResult`](super::SampleResult) per
//! sample, and what its caller keeps grows with the sample count.
//! [`run_quantiles`] runs each sample through the same
//! [`integrate_sample`](super::integrate_sample) — the same variates, the
//! same path, and the same bits for `t_BD` — and folds the result into one
//! sketch and four tallies at once; a [`SampleResult`] is dropped as soon as
//! it is folded in. What the run keeps is the sketch, `O(k log₂(n / k))`
//! values for `n` broken-down samples at capacity `k` (the module
//! documentation of [`crate::stats::streaming_quantile`]), and until the
//! shards are merged their own sketches: at most [`SHARDS`], each bounded
//! the same way at its shard's size. Nothing grows with the sample count.
//!
//! # The quantiles are of the broken-down samples
//!
//! A sample that does not break down ([`SampleResult::t_bd`] is `None`: the
//! stress ended, its rate stayed zero, or the stress had no operating point)
//! is **counted and not pushed**. The sketch is an order structure over
//! finite values and refuses any other
//! ([`InvalidSample`](crate::stats::streaming_quantile::StreamingQuantileError::InvalidSample)),
//! and a censored sample has no time to breakdown to place in that order:
//! the stress end time that a per-sample table writes in its `t_BD` cell is
//! where observation stopped.
//! So [`StreamingQuantile::quantile`] of [`QuantileRun::sketch`] is a
//! quantile of the **broken-down** subset, and says nothing about how many
//! samples never broke down: [`QuantileRun::broken_down`] against
//! [`QuantileRun::samples`] does. A fit over the censored likelihood (a
//! Weibull fit, [`crate::stats::weibull::fit`]) still needs every sample.
//!
//! # Determinism: a fixed shard count
//!
//! A sketch is a pure function of the values it was fed, their order and
//! `k`, but not of how they were split into sub-sketches that are then
//! merged: merging is not feeding in sequence. The shard count is therefore
//! the constant [`SHARDS`], capped at the sample count, and never
//! `rayon::current_num_threads()` — the rule
//! [`StreamingQuantile::from_shards`] states. Shards are contiguous ranges
//! of the run's own sample offsets, in sample order; each runs its samples
//! in order on one thread; the parts are collected in shard index order,
//! whatever order they finish in, and merged in that order. The result is
//! bit-identical on any thread count
//! (`crates/frenkel/tests/streaming_integrator.rs`).

#[cfg(feature = "parallel")]
use rayon::prelude::*;

use super::{
    check_cumulative, gauss_legendre, seeded_sample, IntegratorError, Problem, SampleResult,
};
use crate::kinetics::OutOfRange;
use crate::rng::last_sample_index;
use crate::stats::streaming_quantile::StreamingQuantile;

/// The shards [`run_quantiles`] cuts a run into, capped at the sample
/// count. **A constant, never `rayon::current_num_threads()`**: a count that
/// moved with the thread count would give the sketch a different compaction
/// history on 1, 2 and 8 threads. Numerical parameter, `assumed`
/// (`docs/data-provenance.md`): it splits the work, and changes nothing in
/// the answer but the sketch's compaction history, as any capacity below
/// the sample count does.
const SHARDS: u64 = 64;

/// The outcome of [`run_quantiles`]: the quantile sketch of the
/// broken-down samples, and the tallies of the whole run.
#[derive(Debug, Clone, PartialEq)]
pub struct QuantileRun {
    /// `t_BD` (s) of the broken-down samples only, in a sketch of the
    /// capacity asked for. A censored sample is counted and not pushed
    /// (module documentation).
    pub sketch: StreamingQuantile,
    /// Samples run.
    pub samples: u64,
    /// Samples that broke down before the stress ended: the values the
    /// sketch holds.
    pub broken_down: u64,
    /// [`SampleResult::time_calibrated`] of every sample, and true when
    /// there is none.
    pub time_calibrated: bool,
    /// Every quantity found outside the law's validity in any sample, once
    /// each: its first occurrence in sample order, as
    /// [`SampleResult::out_of_range`] reports it within a sample.
    pub out_of_range: Vec<OutOfRange>,
}

impl QuantileRun {
    /// A run of no samples, with an empty sketch of capacity `k`.
    fn empty(k: usize) -> Result<Self, IntegratorError> {
        Ok(Self {
            sketch: StreamingQuantile::new(k).map_err(IntegratorError::Quantile)?,
            samples: 0,
            broken_down: 0,
            time_calibrated: true,
            out_of_range: Vec::new(),
        })
    }

    /// Folds one sample in. The caller lets the result go afterwards.
    fn fold(&mut self, r: SampleResult) -> Result<(), IntegratorError> {
        self.samples += 1;
        if let Some(t) = r.t_bd {
            self.sketch.push(t).map_err(IntegratorError::Quantile)?;
            self.broken_down += 1;
        }
        self.time_calibrated &= r.time_calibrated;
        self.keep_first(&r.out_of_range);
        Ok(())
    }

    /// Folds a later part of the same run in: the sketch by
    /// [`StreamingQuantile::merge`], the tallies as over the samples of the
    /// two parts in order.
    fn absorb(&mut self, later: &Self) -> Result<(), IntegratorError> {
        self.sketch
            .merge(&later.sketch)
            .map_err(IntegratorError::Quantile)?;
        self.samples += later.samples;
        self.broken_down += later.broken_down;
        self.time_calibrated &= later.time_calibrated;
        self.keep_first(&later.out_of_range);
        Ok(())
    }

    /// Records each out-of-range quantity of `found` that is not recorded
    /// yet; `found` is in the order its samples were found in.
    fn keep_first(&mut self, found: &[OutOfRange]) {
        for o in found {
            if !self.out_of_range.iter().any(|f| f.quantity == o.quantity) {
                self.out_of_range.push(*o);
            }
        }
    }
}

/// The sample offsets of shard `j` of `shards` over `count` samples: a
/// contiguous range, and the shards tile `0 .. count` in index order.
fn shard_range(count: u64, shards: u64, j: u64) -> std::ops::Range<u64> {
    (j * count / shards)..((j + 1) * count / shards)
}

/// Runs samples `first .. first + count` of the run `seed` as
/// [`run`](super::run) does, and keeps quantiles of `t_BD` instead of a
/// result per sample.
///
/// Every sample is integrated exactly as [`run`](super::run) integrates
/// it, and folded into a [`StreamingQuantile`] of capacity `k` as soon as
/// it is done: no [`SampleResult`] outlives its own sample. **The quantiles
/// are of the broken-down samples.** A sample with `t_bd == None` is
/// counted in [`QuantileRun::samples`] and not pushed, because the sketch
/// refuses a value that is not finite and a censored sample has no time to
/// breakdown.
///
/// The run is cut into a fixed number of contiguous shards, capped at
/// `count`; the shards run in parallel, each in sample order, and are merged
/// in shard index order, so the result is bit-identical on any thread count.
/// The shard count is never the thread count (module documentation,
/// "Determinism").
///
/// # Errors
///
/// As [`run`](super::run): [`IntegratorError::CumulativeReference`] before
/// any sample runs, and [`IntegratorError::TooManySamples`] if a sample
/// index would exceed `u32::MAX`. [`IntegratorError::Quantile`] if `k` is
/// odd or below 2, or if a `t_BD` is not finite, which no integration path
/// produces.
pub fn run_quantiles(
    problem: &Problem<'_>,
    seed: u64,
    first: u32,
    count: u64,
    k: usize,
) -> Result<QuantileRun, IntegratorError> {
    let gl = gauss_legendre();
    check_cumulative(problem, &gl)?;
    let last = last_sample_index(first, count)
        .map_err(|_| IntegratorError::TooManySamples { first, count })?;
    if last.is_none() {
        return QuantileRun::empty(k);
    }
    let shards = SHARDS.min(count);
    // `collect` into a Vec keeps shard order, whatever order the shards
    // finish in.
    let fold_shard = |j: u64| -> Result<QuantileRun, IntegratorError> {
        let mut part = QuantileRun::empty(k)?;
        for offset in shard_range(count, shards, j) {
            let sample = first + u32::try_from(offset).expect("checked: the last index fits u32");
            let r = seeded_sample(problem, &gl, seed, sample);
            part.fold(r)?;
        }
        Ok(part)
    };
    #[cfg(feature = "parallel")]
    let parts = (0..shards)
        .into_par_iter()
        .map(fold_shard)
        .collect::<Result<Vec<QuantileRun>, IntegratorError>>()?;
    #[cfg(not(feature = "parallel"))]
    let parts = (0..shards)
        .map(fold_shard)
        .collect::<Result<Vec<QuantileRun>, IntegratorError>>()?;
    let mut out = QuantileRun::empty(k)?;
    for part in &parts {
        out.absorb(part)?;
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::{run_quantiles, shard_range, SHARDS};
    use crate::integrator::{run, ConstantStress, IntegratorError, Problem};
    use crate::kinetics::power_law::PowerLaw;
    use crate::kinetics::Drive;
    use crate::lattice::NeighbourRule;
    use crate::stats::streaming_quantile::StreamingQuantileError;
    use crate::stress::ConstantVoltage;

    fn problem() -> (crate::lattice::Lattice, PowerLaw, ConstantVoltage) {
        let lattice = crate::testing::lattice_with(1.0e-9, 4, 2).unwrap();
        let law = PowerLaw::new(2.0e-9).unwrap();
        let stress = ConstantVoltage::new(4.0, 2.0e-9, 398.15);
        (lattice, law, stress)
    }

    #[test]
    fn shards_tile_the_run_in_sample_order() {
        for count in [0u64, 1, 7, 63, 64, 65, 1_000, u64::from(u32::MAX) + 1] {
            let shards = SHARDS.min(count);
            let mut offset = 0;
            for j in 0..shards {
                let range = shard_range(count, shards, j);
                assert_eq!(range.start, offset, "count {count}, shard {j}");
                assert!(!range.is_empty(), "count {count}, shard {j}");
                offset = range.end;
            }
            assert_eq!(offset, count, "count {count}");
        }
    }

    #[test]
    fn an_empty_run_holds_no_sample() {
        let (lattice, law, stress) = problem();
        let p = Problem::new(lattice, NeighbourRule::Face, &law, &stress).unwrap();
        let q = run_quantiles(&p, 1, 0, 0, 64).unwrap();
        assert_eq!(q.samples, 0);
        assert_eq!(q.broken_down, 0);
        assert!(q.time_calibrated);
        assert!(q.out_of_range.is_empty());
        assert!(q.sketch.is_empty());
    }

    #[test]
    fn a_run_past_the_last_sample_index_is_refused() {
        let (lattice, law, stress) = problem();
        let p = Problem::new(lattice, NeighbourRule::Face, &law, &stress).unwrap();
        assert_eq!(
            run_quantiles(&p, 1, u32::MAX, 2, 64),
            Err(IntegratorError::TooManySamples {
                first: u32::MAX,
                count: 2,
            })
        );
        // A count that overflows `u64` when added to `first` is refused too,
        // not wrapped past the guard.
        let error = IntegratorError::TooManySamples {
            first: 2,
            count: u64::MAX,
        };
        assert_eq!(run_quantiles(&p, 1, 2, u64::MAX, 64).unwrap_err(), error);
        assert_eq!(run(&p, 1, 2, u64::MAX).unwrap_err(), error);
    }

    /// A sample that never breaks down is counted and not pushed: the
    /// sketch stays empty while the run counts every sample.
    #[test]
    fn censored_samples_are_counted_and_not_pushed() {
        let (lattice, law, _) = problem();
        let stress = ConstantStress(Drive::new(398.15).with_voltage(0.0));
        let p = Problem::new(lattice, NeighbourRule::Face, &law, &stress).unwrap();
        let q = run_quantiles(&p, 1, 0, 200, 64).unwrap();
        assert_eq!(q.samples, 200);
        assert_eq!(q.broken_down, 0);
        assert!(q.sketch.is_empty());
        assert_eq!(q.sketch.quantile(0.5), None);
    }

    #[test]
    fn an_odd_capacity_is_refused() {
        let (lattice, law, stress) = problem();
        let p = Problem::new(lattice, NeighbourRule::Face, &law, &stress).unwrap();
        for count in [0, 16] {
            assert_eq!(
                run_quantiles(&p, 1, 0, count, 63),
                Err(IntegratorError::Quantile(
                    StreamingQuantileError::InvalidCapacity { k: 63 }
                ))
            );
        }
    }
}

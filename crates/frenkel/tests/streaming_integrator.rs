//! #697: `integrator::run_quantiles` against `integrator::run`.
//!
//! The sketch must agree with an exact sort of `run`'s broken-down `t_BD`
//! through `compliance::quantile` within the sketch's own bound at every
//! level the CLI reports; the tallies must be what `run` gives; a censored
//! sample must be counted and not pushed; and the whole result must be
//! bit-identical on 1, 2 and 8 threads.
//!
//! The problem is the lattice, law and stress of `examples/integrator.toml`
//! (8 x 8 x 3 cells of 1 nm, the power law of Wu et al. 2002 at 4.5 V and
//! 398.15 K). Its inputs and the seeds, sample counts, capacity, ramp and
//! levels below are test-only and `assumed` (`docs/data-provenance.md`, row
//! "`streaming_integrator` test inputs").
//!
//! The bound is on **rank**, never on value (module documentation of
//! `stats::streaming_quantile`), so it is asserted in ranks; the value
//! differences against the exact quantiles are printed, not asserted.

mod common;

use frenkel::compliance::quantile;
use frenkel::integrator::{run, run_quantiles, ConstantStress, Problem, QuantileRun, SampleResult};
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::kinetics::OutOfRange;
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::Parameter;
use frenkel::stats::streaming_quantile::{stated_rank_error_bound, StreamingQuantile};
use frenkel::stress::{ConstantVoltage, VoltageRamp};
use frenkel::testing::{assert_identical_across_threads, DEFAULT_THREAD_COUNTS};

/// Seed, that of `examples/integrator.toml` (assumed).
const SEED: u64 = 1;
/// Samples of the comparison against `run` (assumed).
const SAMPLES: u64 = 20_000;
/// Compactor capacity of the comparison (assumed). Small enough that a run
/// of [`SAMPLES`] compacts at several levels, so the order the shards are
/// merged in is visible in the answer.
const K: usize = 64;
/// The levels checked: the seven the CLI reports in `t_bd_quantiles`
/// (`T_BD_QUANTILE_LEVELS` of `frenkel-cli`, which this crate cannot
/// import) and both ends of the range.
const LEVELS: [f64; 9] = [0.0, 0.001, 0.01, 0.1, 0.5, 0.9, 0.99, 0.999, 1.0];
/// Ramp rate of the out-of-range run, V/s (assumed). Fast enough that
/// about 30 % of [`RAMP_SAMPLES`] break down above 6.0 V, the top of the
/// power law's validated voltage range, and the rest below it.
const RAMP_RATE: f64 = 1.0e7;
/// Samples of the out-of-range run (assumed).
const RAMP_SAMPLES: u64 = 4_000;

/// The lattice, law and stress of `examples/integrator.toml`.
fn example() -> (Lattice, PowerLaw, ConstantVoltage) {
    let lattice = Lattice::from_parameters(
        Parameter::assumed(1.0e-9, "m"),
        Parameter::assumed(6.4e-17, "m^2"),
        Parameter::assumed(3.0e-9, "m"),
    )
    .unwrap();
    let law = PowerLaw::new(3.0e-9).unwrap();
    let stress = ConstantVoltage::new(4.5, 3.0e-9, 398.15).with_current_density(1.0e2);
    (lattice, law, stress)
}

/// The broken-down `t_BD` of `results`, ascending.
fn sorted_t_bd(results: &[SampleResult]) -> Vec<f64> {
    let mut v: Vec<f64> = results.iter().filter_map(|r| r.t_bd).collect();
    v.sort_unstable_by(f64::total_cmp);
    v
}

/// Number of values of `sorted` strictly below `x`: the exact rank.
fn true_rank(sorted: &[f64], x: f64) -> u64 {
    sorted.partition_point(|&y| y < x) as u64
}

/// The first occurrence of each out-of-range quantity, in sample order.
fn first_out_of_range(results: &[SampleResult]) -> Vec<OutOfRange> {
    let mut out: Vec<OutOfRange> = Vec::new();
    for o in results.iter().flat_map(|r| &r.out_of_range) {
        if !out.iter().any(|f| f.quantity == o.quantity) {
            out.push(*o);
        }
    }
    out
}

/// The tallies of `q` are those of `results`, and the sketch holds the
/// broken-down `t_BD` and nothing else.
fn assert_tallies(q: &QuantileRun, results: &[SampleResult]) {
    assert_eq!(q.samples, results.len() as u64);
    assert_eq!(
        q.broken_down,
        results.iter().filter(|r| r.t_bd.is_some()).count() as u64
    );
    assert_eq!(q.time_calibrated, results.iter().all(|r| r.time_calibrated));
    assert_eq!(q.out_of_range, first_out_of_range(results));
    assert_eq!(q.sketch.capacity(), K);
    assert_eq!(
        q.sketch.len(),
        q.broken_down,
        "the sketch holds every broken-down t_BD and nothing else"
    );
}

/// Both forms of the sketch's guarantee, against the exact `exact` (the
/// sorted broken-down `t_BD`), at every level.
fn assert_within_bound(sketch: &StreamingQuantile, exact: &[f64]) {
    let n = exact.len() as u64;
    assert_eq!(sketch.len(), n);
    let delta = sketch.rank_error_bound();
    let query = sketch.quantile_rank_error_bound();
    let stated = stated_rank_error_bound(n, K);
    assert!(
        delta as f64 <= stated,
        "the realised bound {delta} exceeds the stated {stated}"
    );
    println!(
        "n = {n}, k = {K}, levels = {}, retained = {}, delta = {delta} ({:.3} n), \
         quantile bound = {query} ({:.3} n)",
        sketch.levels(),
        sketch.retained(),
        delta as f64 / n as f64,
        query as f64 / n as f64,
    );
    for p in LEVELS {
        let x = quantile(exact, p).expect("the exact sample is not empty");
        // Rank query: the sketch's estimate of the rank of the exact quantile.
        let rank = true_rank(exact, x);
        let err = sketch.rank_estimate(x).abs_diff(rank);
        assert!(
            err <= delta,
            "p = {p}: the rank of the exact quantile is estimated {err} off, \
             more than delta = {delta}"
        );
        // Quantile query: the exact rank of the sketch's answer, against the
        // rank it interpolates at, `(n - 1) p` rounded down.
        let answer = sketch.quantile(p).expect("the sketch is not empty");
        let rank = true_rank(exact, answer);
        let target = ((n - 1) as f64 * p).floor() as u64;
        let shift = rank.abs_diff(target);
        assert!(
            shift <= query,
            "p = {p}: the answer {answer:e} has exact rank {rank}, {shift} from the \
             target {target}, more than quantile_rank_error_bound() = {query}"
        );
        println!(
            "  p = {p:<5} exact = {x:.6e} sketch = {answer:.6e} rank err = {err:<4} \
             rank shift = {shift:<4} value rel = {:.3e}",
            (answer - x).abs() / x.abs().max(f64::MIN_POSITIVE),
        );
    }
}

/// Every field of a [`QuantileRun`] as an `Eq` value, for the thread check.
#[derive(Debug, PartialEq, Eq)]
struct Fingerprint {
    samples: u64,
    broken_down: u64,
    time_calibrated: bool,
    /// The state of the sketch.
    sketch: SketchState,
    /// The bits of the answer at every checked level.
    quantiles: Vec<u64>,
    /// The out-of-range reports, as their messages.
    out_of_range: Vec<String>,
}

/// The state of a [`StreamingQuantile`]: everything but the values it
/// retains.
#[derive(Debug, PartialEq, Eq)]
struct SketchState {
    len: u64,
    rank_error_bound: u64,
    quantile_rank_error_bound: u64,
    heaviest_weight: u64,
    retained: u64,
    levels: u64,
    /// The compactions of each level, lowest first.
    compactions: Vec<u64>,
}

fn fingerprint(q: &QuantileRun) -> Fingerprint {
    Fingerprint {
        samples: q.samples,
        broken_down: q.broken_down,
        time_calibrated: q.time_calibrated,
        sketch: SketchState {
            len: q.sketch.len(),
            rank_error_bound: q.sketch.rank_error_bound(),
            quantile_rank_error_bound: q.sketch.quantile_rank_error_bound(),
            heaviest_weight: q.sketch.heaviest_weight(),
            retained: q.sketch.retained() as u64,
            levels: q.sketch.levels() as u64,
            compactions: q.sketch.compactions().to_vec(),
        },
        quantiles: LEVELS
            .iter()
            .map(|&p| {
                q.sketch
                    .quantile(p)
                    .expect("a broken-down sample")
                    .to_bits()
            })
            .collect(),
        out_of_range: q.out_of_range.iter().map(ToString::to_string).collect(),
    }
}

#[test]
fn run_quantiles_agrees_with_run_within_the_rank_bound() {
    let (lattice, law, stress) = example();
    let p = Problem::new(lattice, NeighbourRule::Face, &law, &stress).unwrap();
    let results = run(&p, SEED, 0, SAMPLES).unwrap();
    let q = run_quantiles(&p, SEED, 0, SAMPLES, K).unwrap();
    assert_tallies(&q, &results);
    assert_within_bound(&q.sketch, &sorted_t_bd(&results));
}

#[test]
fn censored_samples_are_counted_and_not_pushed() {
    let (lattice, law, stress) = example();
    let open = Problem::new(lattice, NeighbourRule::Face, &law, &stress).unwrap();
    // The same drive, stopped where 30 % of the open-ended run has broken
    // down: every later sample is censored at the end of the stress.
    let samples = 4_000;
    let t_bd = sorted_t_bd(&run(&open, SEED, 0, samples).unwrap());
    let end = t_bd[t_bd.len() * 3 / 10];
    let ended = ConstantStress(stress.fixed_drive()).until(end);
    let p = Problem::new(lattice, NeighbourRule::Face, &law, &ended).unwrap();
    let results = run(&p, SEED, 0, samples).unwrap();
    let q = run_quantiles(&p, SEED, 0, samples, K).unwrap();

    assert!(q.broken_down > 0 && q.broken_down < q.samples);
    assert_tallies(&q, &results);
    assert_within_bound(&q.sketch, &sorted_t_bd(&results));
}

#[test]
fn out_of_range_is_the_first_occurrence_in_sample_order() {
    let (lattice, law, _) = example();
    // A ramp fast enough to carry part of the run past the top of the
    // power law's validated voltage range (6.0 V) before it breaks down.
    let ramp = VoltageRamp::new(4.0, RAMP_RATE, 3.0e-9, 398.15);
    let p = Problem::new(lattice, NeighbourRule::Face, &law, &ramp).unwrap();
    let results = run(&p, SEED, 0, RAMP_SAMPLES).unwrap();
    let q = run_quantiles(&p, SEED, 0, RAMP_SAMPLES, K).unwrap();

    let outside = results
        .iter()
        .filter(|r| !r.out_of_range.is_empty())
        .count();
    println!("ramp: {outside} of {} samples out of range", results.len());
    assert!(outside > 0 && outside < results.len());
    // The reported value is the sample's own breakdown voltage, so the first
    // occurrence is a particular sample's, not a constant of the stress.
    let voltages: Vec<f64> = results
        .iter()
        .flat_map(|r| &r.out_of_range)
        .map(|o| o.value)
        .collect();
    assert!(voltages.iter().any(|&v| v != voltages[0]));
    assert_tallies(&q, &results);
    assert_within_bound(&q.sketch, &sorted_t_bd(&results));
}

#[test]
fn a_short_run_from_a_nonzero_first_sample_is_the_same_run() {
    let (lattice, law, stress) = example();
    let p = Problem::new(lattice, NeighbourRule::Face, &law, &stress).unwrap();
    let count = 7;
    for first in [1_000, u32::MAX - (count - 1)] {
        let results = run(&p, SEED, first, u64::from(count)).unwrap();
        let q = run_quantiles(&p, SEED, first, u64::from(count), K).unwrap();
        assert_tallies(&q, &results);
        // Fewer values than the capacity: nothing has compacted, so every
        // answer is the exact quantile, bit for bit.
        assert_eq!(q.sketch.rank_error_bound(), 0);
        let exact = sorted_t_bd(&results);
        for p in LEVELS {
            assert_eq!(
                q.sketch.quantile(p),
                quantile(&exact, p),
                "first = {first}, p = {p}"
            );
        }
    }
}

#[test]
fn run_quantiles_is_bit_identical_on_1_2_and_8_threads() {
    let (lattice, law, stress) = example();
    let p = Problem::new(lattice, NeighbourRule::Face, &law, &stress).unwrap();
    let reference = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        fingerprint(&run_quantiles(&p, SEED, 0, SAMPLES, K).unwrap())
    });
    // The run compacted at more than one level, so a shard count that moved
    // with the thread count would change the answer.
    assert!(reference.sketch.rank_error_bound > 0);
    assert!(reference.sketch.levels > 1, "{:?}", reference.sketch);
}

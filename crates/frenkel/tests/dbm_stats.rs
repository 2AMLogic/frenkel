//! M7 statistics and validation of DBM growth (issue #64).
//!
//! - Determinism: ensembles, their contact statistics and their dimension
//!   estimate are bit-identical on 1, 2 and 8 threads (`CLAUDE.md`).
//! - Wilson intervals against the score equation they solve, at 0 and 1,
//!   and a run count too low for a requested half-width.
//! - The three-conductor sweep: P(third conductor) rises monotonically as
//!   `V3` moves away from the origin's potential; the floating row points
//!   to the landing sweep (issue #365).
//! - The reduced radial fractal-dimension case meets the pass criterion
//!   against the 2-D DLA value at its low power; the full case, which fails
//!   it, its size analysis (issue #188) and the rim check are `#[ignore]`d
//!   for their cost.
//! - The generated blocks of `docs/reports/m7-dbm-statistics.md` equal the
//!   library's output byte for byte.
//!
//! Every input is test-only and `assumed` (`docs/data-provenance.md`, row
//! "`dbm_validation` inputs").

use std::sync::OnceLock;

use frenkel::dbm::{Contact, DbmRecord, StopReason};
use frenkel::dbm_stats::{
    contact_statistics, fourfold_harmonic, gyration_dimension, local_dimensions,
    rms_gyration_dimension, run_ensemble, runs_for_half_width, CorrectionExponent, GyrationCentre,
    GyrationWindow, Proportion, StatsError, Z_95,
};
use frenkel::dbm_validation::{
    discriminate, merge_shards, parse_shard, radial_spec, reduce_radial_with_size, render_radial,
    render_resolve, render_rim_check, render_shard, render_size, render_sweep, run_radial,
    run_radial_with_size, run_shard, run_sweep, sweep_case, three_conductor_spec, Discrimination,
    RadialCase, RadialResult, ShardError, ShardRecords, SizeAnalysis, SizeCase, SweepResult, D_DLA,
    D_EFFECTIVE_LATTICE, FLOATING_IN_LANDING, RADIAL_CI, RADIAL_CI_MAX_SE, RADIAL_FULL,
    RADIAL_RESOLVE, RIM_CHECK, SIZE_FULL,
};
use frenkel::testing::{
    assert_embedded_block, assert_identical_across_threads, embedded_block, DEFAULT_THREAD_COUNTS,
};

const REPORT: &str = include_str!("../../../docs/reports/m7-dbm-statistics.md");

fn assert_block(name: &str, generated: &str) {
    assert_embedded_block(
        REPORT,
        "m7-",
        "m7_dbm_statistics",
        "docs/reports/m7-dbm-statistics.md",
        name,
        generated,
    );
}

fn sweep() -> &'static SweepResult {
    static SWEEP: OnceLock<SweepResult> = OnceLock::new();
    SWEEP.get_or_init(|| run_sweep(&sweep_case()).unwrap())
}

fn radial_ci() -> &'static RadialResult {
    static RADIAL: OnceLock<RadialResult> = OnceLock::new();
    RADIAL.get_or_init(|| run_radial(&RADIAL_CI).unwrap())
}

type Key = (StopReason, u32, Vec<u32>, Vec<Contact>, Vec<u64>);

fn key(r: &DbmRecord) -> Key {
    (
        r.stop,
        r.steps,
        r.grown.clone(),
        r.contacts.clone(),
        r.chosen_field.iter().map(|e| e.to_bits()).collect(),
    )
}

/// A small radial case for the determinism test.
const RADIAL_TINY: RadialCase = RadialCase {
    outer_radius: 12,
    window: GyrationWindow {
        n_min: 5,
        n_max: 30,
        points: 6,
    },
    seed: 64_200,
    runs: 6,
};

#[test]
fn ensembles_and_reductions_are_bit_identical_on_1_2_and_8_threads() {
    let out = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        // Three-conductor ensemble: records and outcome statistics.
        let spec = three_conductor_spec(-0.5);
        let records = run_ensemble(&spec, 64_300, 0, 32).unwrap();
        let stats = contact_statistics(&records).unwrap();
        let outcomes: Vec<(Vec<u32>, u64, u64, u64)> = stats
            .outcomes
            .iter()
            .map(|o| {
                (
                    o.conductors.clone(),
                    o.proportion.successes,
                    o.interval.lower.to_bits(),
                    o.interval.upper.to_bits(),
                )
            })
            .collect();
        // Radial ensemble: records and every number of the estimate.
        let rspec = radial_spec(&RADIAL_TINY);
        let rrecords = run_ensemble(&rspec, RADIAL_TINY.seed, 0, RADIAL_TINY.runs).unwrap();
        let est = gyration_dimension(
            &rspec.grid,
            &rspec.conductors[0].cells,
            &rrecords,
            RADIAL_TINY.window,
        )
        .unwrap();
        let mut bits: Vec<u64> = est.nu_per_run.iter().map(|v| v.to_bits()).collect();
        bits.extend(est.mean_radius.iter().map(|v| v.to_bits()));
        bits.extend(
            [
                est.nu,
                est.nu_standard_error,
                est.dimension,
                est.dimension_standard_error,
            ]
            .map(f64::to_bits),
        );
        // The #188 reductions: local dimensions and their extrapolation
        // (fixed and free exponent), the ensemble-rms dimension and the
        // 4-fold harmonic.
        let ladder: Vec<GyrationWindow> = [(5, 10), (7, 14), (10, 20), (15, 30)]
            .iter()
            .map(|&(n_min, n_max)| GyrationWindow {
                n_min,
                n_max,
                points: 4,
            })
            .collect();
        let origin = &rspec.conductors[0].cells;
        let local = local_dimensions(&rspec.grid, origin, &rrecords, &ladder).unwrap();
        for x in [
            CorrectionExponent::Fixed(0.33),
            CorrectionExponent::Free {
                lo: 0.05,
                hi: 2.0,
                points: 40,
            },
        ] {
            let f = local.extrapolate(x).unwrap();
            bits.extend(
                [
                    f.exponent,
                    f.dimension,
                    f.dimension_standard_error,
                    f.amplitude,
                    f.amplitude_standard_error,
                ]
                .map(f64::to_bits),
            );
        }
        let masses = RADIAL_TINY.window.masses().unwrap();
        for c in [GyrationCentre::Seed, GyrationCentre::CentreOfMass] {
            let r = rms_gyration_dimension(&rspec.grid, origin, &rrecords, &masses, c).unwrap();
            bits.push(r.dimension.to_bits());
            bits.push(r.dimension_standard_error.to_bits());
        }
        let h = fourfold_harmonic(&rspec.grid, origin, &rrecords, 30).unwrap();
        bits.extend([h.mean, h.standard_error].map(f64::to_bits));
        (
            records.iter().map(key).collect::<Vec<Key>>(),
            outcomes,
            rrecords.iter().map(key).collect::<Vec<Key>>(),
            bits,
        )
    });
    assert_eq!(out.0.len(), 32);
    assert_eq!(out.2.len() as u64, RADIAL_TINY.runs);
    assert!(out.1.iter().map(|o| o.1).sum::<u64>() == 32);
}

#[test]
fn ensemble_records_are_the_single_runs_in_sample_order() {
    let spec = three_conductor_spec(0.0);
    let records = run_ensemble(&spec, 64_400, 5, 4).unwrap();
    for (i, r) in records.iter().enumerate() {
        assert_eq!(r, &frenkel::dbm::run(&spec, 64_400, 5 + i as u32).unwrap());
    }
    assert!(matches!(
        run_ensemble(&spec, 0, u32::MAX, 2),
        Err(StatsError::TooManySamples(_))
    ));
}

#[test]
fn wilson_bounds_solve_the_score_equation() {
    // At each bound p, |p_hat - p| = z sqrt(p (1 - p) / n).
    for (k, n) in [(50_u64, 100_u64), (3, 40), (1, 1), (399, 400)] {
        let prop = Proportion {
            successes: k,
            trials: n,
        };
        let p_hat = k as f64 / n as f64;
        let i = prop.wilson(Z_95).unwrap();
        for p in [i.lower, i.upper] {
            let lhs = (p_hat - p).abs();
            let rhs = Z_95 * (p * (1.0 - p) / n as f64).sqrt();
            assert!(
                (lhs - rhs).abs() < 1e-12,
                "k = {k}, n = {n}: {lhs} vs {rhs}"
            );
        }
        assert!(i.lower <= p_hat && p_hat <= i.upper);
    }
    // k = 50, n = 100: [0.40383..., 0.59616...].
    let i = Proportion {
        successes: 50,
        trials: 100,
    }
    .wilson(Z_95)
    .unwrap();
    assert!((i.lower - 0.403_831_530_365_995_6).abs() < 1e-12);
    assert!((i.upper - 0.596_168_469_634_004_4).abs() < 1e-12);
}

#[test]
fn a_run_count_too_low_for_the_requested_half_width_is_reported() {
    // The symmetric sweep point (V3 = 0): P(third) near 1/2, 400 runs.
    let p = sweep().points[2].third;
    assert_eq!(p.trials, 400);
    let tight = p.precision(0.02, Z_95).unwrap();
    assert!(!tight.met);
    assert!(tight.achieved > 0.045 && tight.achieved < 0.05, "{tight:?}");
    // z^2 / (4 w^2) - z^2 = 2397.07 at w = 0.02.
    assert_eq!(tight.runs_needed, 2398);
    assert_eq!(runs_for_half_width(0.02, Z_95).unwrap(), 2398);
    let loose = p.precision(0.05, Z_95).unwrap();
    assert!(loose.met && loose.achieved <= 0.05);
    assert_eq!(p.precision(0.0, Z_95), Err(StatsError::InvalidPrecision));
}

#[test]
fn third_conductor_contact_rises_monotonically_with_its_bias() {
    let s = sweep();
    assert!(s.points.len() >= 5);
    assert!(s.monotone.holds, "{:?}", s.monotone);
    for p in &s.points {
        // Every run reached one of the two rows.
        assert_eq!(p.third.successes + p.counter.successes, p.third.trials);
        assert_eq!(p.neither.successes, 0);
        for q in [p.third, p.counter] {
            let i = q.wilson(Z_95).unwrap();
            assert!(0.0 <= i.lower && i.upper <= 1.0);
        }
    }
    // V3 = 1 V equals the origin's potential: the third row is never
    // reached, and the interval still stays in [0, 1] with lower bound 0.
    let first = s.points[0].third;
    assert_eq!(first.successes, 0);
    assert_eq!(first.wilson(Z_95).unwrap().lower, 0.0);
    // V3 = 0 is the symmetric case: P(third) within its interval of 1/2.
    let mid = s.points[2].third.wilson(Z_95).unwrap();
    assert!(mid.lower < 0.5 && 0.5 < mid.upper, "{mid:?}");
}

#[test]
fn floating_third_conductor_is_pointed_to_the_landing_sweep() {
    let block = embedded_block(REPORT, "m7-", "m7_dbm_statistics", "sweep");
    assert!(block.contains("| floating |"));
    assert!(block.contains(FLOATING_IN_LANDING));
}

#[test]
fn sweep_block_of_the_report_is_the_library_output() {
    assert_block("sweep", &render_sweep(sweep()));
}

/// The issue's criterion on the reduced case. At 24 runs its standard
/// error (about 0.044) is four times the full case's, so this is a
/// regression check on the pipeline, not evidence of agreement: the full
/// case (`docs/reports/m7-dbm-statistics.md`) gives `D = 1.752 +- 0.010`
/// and fails the same criterion.
#[test]
fn reduced_radial_case_meets_the_dimension_criterion() {
    let r = radial_ci();
    let e = &r.estimate;
    assert_eq!(e.runs() as u64, RADIAL_CI.runs);
    // Every run reached n_max without touching the rim (else RunTooShort).
    let (dev, bound) = r.criterion();
    assert!(
        dev <= bound,
        "D = {} +- {}, |D - {D_DLA}| = {dev} > {bound}",
        e.dimension,
        e.dimension_standard_error
    );
    // The criterion must not pass vacuously: the reduced case's standard
    // error is about 0.044 (above), so 0.06 leaves ~35 % margin while
    // still failing a pipeline whose error has blown up.
    assert!(e.dimension_standard_error < RADIAL_CI_MAX_SE, "{e:?}");
    assert!(e.mean_radius.windows(2).all(|w| w[0] < w[1]));
}

/// Printed values must sit away from a rounding boundary of their last
/// digit, so a last-bit difference of `ln` between platforms cannot change
/// the report: at least `MARGIN` of a last-digit unit.
const MARGIN: f64 = 1e-6;

fn assert_clear_of_rounding(x: f64, decimals: i32) {
    let scaled = x * 10f64.powi(decimals);
    let frac = scaled - scaled.floor();
    assert!(
        (frac - 0.5).abs() > MARGIN,
        "{x} sits on a rounding boundary at {decimals} decimals"
    );
}

#[test]
fn radial_ci_block_of_the_report_is_the_library_output() {
    let r = radial_ci();
    let e = &r.estimate;
    for &v in &e.mean_radius {
        assert_clear_of_rounding(v, 3);
    }
    assert_clear_of_rounding(e.nu, 4);
    assert_clear_of_rounding(e.nu_standard_error, 4);
    assert_clear_of_rounding(e.dimension, 3);
    assert_clear_of_rounding(e.dimension_standard_error, 3);
    let (dev, bound) = r.criterion();
    assert_clear_of_rounding(dev, 3);
    assert_clear_of_rounding(bound, 3);
    assert_block("radial-ci", &render_radial(r));
}

/// The full radial case (issue #64) and its size analysis (issue #188),
/// from one ensemble. Every printed number of both blocks is checked to sit
/// clear of a rounding boundary.
#[test]
#[ignore = "full radial case: about 13 minutes on 16 threads in a release build"]
fn radial_full_and_size_blocks_of_the_report_are_the_library_output() {
    let (r, size) = run_radial_with_size(&RADIAL_FULL, &SIZE_FULL).unwrap();
    let (dev, bound) = r.criterion();
    eprintln!(
        "D = {} +- {} (|D - {D_DLA}| = {dev}, bound {bound})",
        r.estimate.dimension, r.estimate.dimension_standard_error
    );
    eprintln!("{size:#?}");
    assert_block("radial-full", &render_radial(&r));
    assert_block("radial-size", &render_size(&size));
    // The rim stays at least 4 R_g away at the largest mass (issue #188).
    let rg = r.estimate.mean_radius[r.estimate.mean_radius.len() - 1];
    assert!(RADIAL_FULL.outer_radius as f64 >= 4.0 * rg, "{rg}");
    assert!(size.extent < RADIAL_FULL.outer_radius as f64);
    for e in &size.cutoffs {
        assert_clear_of_rounding(e.dimension, 3);
        assert_clear_of_rounding(e.dimension_standard_error, 3);
    }
    for (d, se) in size.local.dimensions() {
        assert_clear_of_rounding(d, 3);
        assert_clear_of_rounding(se, 3);
    }
    for f in [size.fixed, size.free] {
        assert_clear_of_rounding(f.dimension, 3);
        assert_clear_of_rounding(f.dimension_standard_error, 3);
    }
    assert_clear_of_rounding(size.fixed.amplitude, 3);
    assert_clear_of_rounding(size.fixed.amplitude_standard_error, 3);
    let (dev, bound) = size.extrapolated_criterion();
    assert_clear_of_rounding(dev, 3);
    assert_clear_of_rounding(bound, 3);
    for rms in [&size.seed_rms, &size.centre_rms] {
        assert_clear_of_rounding(rms.dimension, 3);
        assert_clear_of_rounding(rms.dimension_standard_error, 3);
    }
    for &(_, ours, dla) in &size.offsets {
        assert_clear_of_rounding(ours, 3);
        assert_clear_of_rounding(dla, 3);
    }
    for h in &size.harmonics {
        assert_clear_of_rounding(h.mean, 3);
        assert_clear_of_rounding(h.standard_error, 3);
    }
}

#[test]
#[ignore = "rim check: about 2 minutes on 16 threads in a release build"]
fn rim_check_block_of_the_report_is_the_library_output() {
    let results: Vec<RadialResult> = RIM_CHECK.iter().map(|c| run_radial(c).unwrap()).collect();
    assert_block("rim-check", &render_rim_check(&results));
}

// ---------------------------------------------------------------------------
// Issue #196: the sharded ensemble that tells D_inf = 1.712 from 1.752.
// ---------------------------------------------------------------------------

/// A small radial case for the shard tests: the same shape as the real one,
/// sized so a whole ensemble runs in a CI test rather than in hours.
const RADIAL_SPLIT: RadialCase = RadialCase {
    outer_radius: 12,
    window: GyrationWindow {
        n_min: 5,
        n_max: 30,
        points: 6,
    },
    seed: 196_900,
    runs: 9,
};

/// Three **unequal** shards covering `RADIAL_SPLIT` exactly once. Unequal on
/// purpose: an equal split would still pass if the merge ignored the headers
/// and simply concatenated the files in the order given.
const SPLIT: [(u32, u64); 3] = [(0, 2), (2, 3), (5, 4)];

/// The shard length the `#[ignore]`d regeneration below uses: 1300 runs in
/// seven of 163 and a last of 159. The live campaign split the same 1300 into
/// four of 163 and four of 162 (`docs/reports/m7-dbm-statistics.md`, section
/// 3.3). Deliberately a *different* split: the reduction may not depend on it,
/// which is what `merged_shards_reduce_exactly_as_one_contiguous_ensemble`
/// proves on a case small enough to check on every `cargo test`.
const RESOLVE_SHARD: u64 = 163;

const fn win(n_min: u32, n_max: u32, points: u32) -> GyrationWindow {
    GyrationWindow {
        n_min,
        n_max,
        points,
    }
}

/// The size analysis of `RADIAL_SPLIT`, shaped like `SIZE_FULL` but inside a
/// 5-to-30-cell window.
const SIZE_SPLIT: SizeCase = SizeCase {
    cutoffs: &[win(5, 15, 4), win(10, 30, 4)],
    ladder: &[win(5, 10, 4), win(7, 14, 4), win(10, 20, 4), win(15, 30, 4)],
    harmonic_masses: &[15, 30],
    offset_masses: &[10, 20, 30],
};

/// Runs `SPLIT` and parses the shards back.
fn split_shards() -> Vec<ShardRecords> {
    SPLIT
        .iter()
        .map(|&(first, count)| {
            parse_shard(&run_shard(&RADIAL_SPLIT, first, count).unwrap()).unwrap()
        })
        .collect()
}

/// The same ensemble run in one piece, for the shards to be compared against.
fn contiguous_split() -> Vec<DbmRecord> {
    let spec = radial_spec(&RADIAL_SPLIT);
    run_ensemble(&spec, RADIAL_SPLIT.seed, 0, RADIAL_SPLIT.runs).unwrap()
}

/// Records carrying only the grown cells, as `merge_shards` reconstructs them.
fn records_from_grown(grown: &[Vec<u32>]) -> Vec<DbmRecord> {
    grown
        .iter()
        .map(|g| DbmRecord {
            stop: StopReason::StepLimit,
            steps: g.len() as u32,
            grown: g.clone(),
            chosen_field: Vec::new(),
            contacts: Vec::new(),
            path_resistance: Vec::new(),
            terminal_charge: Vec::new(),
            energy: None,
        })
        .collect()
}

/// The claim the whole sharded campaign rests on: a set of sample sub-ranges,
/// merged in sample order, is the same ensemble as one contiguous run — in
/// the grown cells, and in every number the reduction prints. The two sides
/// enter through different public paths, the shards through
/// `reduce_radial_with_size` and the whole through `run_radial_with_size`,
/// so a change confined to either entry point cannot escape this test.
#[test]
fn merged_shards_reduce_exactly_as_one_contiguous_ensemble() {
    let (case, merged) = merge_shards(split_shards()).unwrap();
    assert_eq!(case, RADIAL_SPLIT);
    let whole = contiguous_split();
    assert_eq!(merged.len(), whole.len());
    assert_eq!(merged.len() as u64, RADIAL_SPLIT.runs);
    for (m, w) in merged.iter().zip(&whole) {
        assert_eq!(m.grown, w.grown);
        assert_eq!(m.steps as usize, w.grown.len());
    }
    let from_shards = reduce_radial_with_size(&case, &SIZE_SPLIT, &merged).unwrap();
    let from_whole = run_radial_with_size(&RADIAL_SPLIT, &SIZE_SPLIT).unwrap();
    // The rendered block rounds, so it is checked byte for byte AND the
    // numbers behind it are compared by bits: either alone could pass while
    // the other differs.
    assert_eq!(
        render_resolve(&from_shards.0, &from_shards.1),
        render_resolve(&from_whole.0, &from_whole.1)
    );
    let bits = |x: &(RadialResult, SizeAnalysis)| {
        let mut v: Vec<u64> =
            x.0.estimate
                .nu_per_run
                .iter()
                .map(|f| f.to_bits())
                .collect();
        v.extend(
            [
                x.0.estimate.nu,
                x.0.estimate.dimension,
                x.0.estimate.dimension_standard_error,
                x.1.fixed.dimension,
                x.1.fixed.dimension_standard_error,
                x.1.free.dimension,
                x.1.seed_rms.dimension,
                x.1.centre_rms.dimension,
                x.1.extent,
            ]
            .map(f64::to_bits),
        );
        v
    };
    assert_eq!(bits(&from_shards), bits(&from_whole));
}

/// The ruling's gate: the shard-and-merge path, end to end, is bit-identical
/// on 1, 2 and 8 threads — the records a shard writes and the block the merge
/// prints.
#[test]
fn shard_and_merge_are_bit_identical_on_1_2_and_8_threads() {
    let out = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        let texts: Vec<String> = SPLIT
            .iter()
            .map(|&(first, count)| run_shard(&RADIAL_SPLIT, first, count).unwrap())
            .collect();
        let shards = texts.iter().map(|t| parse_shard(t).unwrap()).collect();
        let (case, records) = merge_shards(shards).unwrap();
        let (r, size) = reduce_radial_with_size(&case, &SIZE_SPLIT, &records).unwrap();
        (texts, render_resolve(&r, &size))
    });
    assert_eq!(out.0.len(), SPLIT.len());
    assert!(
        out.1.contains("**Discrimination at 2 sigma.**"),
        "{}",
        out.1
    );
}

/// A shard set that is not an exact cover of `0 .. runs` is refused, rather
/// than reduced as a smaller ensemble nobody asked for.
#[test]
fn a_shard_cover_that_is_not_exact_is_refused() {
    let shards = split_shards();
    // A gap in the middle.
    let mut gapped = shards.clone();
    gapped.remove(1);
    assert_eq!(merge_shards(gapped), Err(ShardError::Gap(2)));
    // Short: the cover stops before `runs`.
    let mut short = shards.clone();
    short.pop();
    assert_eq!(merge_shards(short), Err(ShardError::Gap(5)));
    // The same shard twice.
    let mut doubled = shards.clone();
    doubled.push(shards[1].clone());
    assert_eq!(merge_shards(doubled), Err(ShardError::Overlap(2)));
    // Shards of two different cases.
    let mut other = shards.clone();
    other[0].case.seed += 1;
    assert_eq!(merge_shards(other), Err(ShardError::CaseMismatch));
    // Order does not matter, so long as the cover is exact.
    let mut shuffled = shards.clone();
    shuffled.reverse();
    assert_eq!(
        merge_shards(shuffled).unwrap().1.len() as u64,
        RADIAL_SPLIT.runs
    );
}

/// An empty or out-of-range sample range is refused at the shard, before any
/// growth runs, so a mis-sharded campaign cannot burn an instance producing
/// records that will not merge.
#[test]
fn an_empty_or_out_of_range_shard_is_refused() {
    for (first, count) in [(0, 0), (0, RADIAL_SPLIT.runs + 1), (8, 2), (9, 1)] {
        assert_eq!(
            run_shard(&RADIAL_SPLIT, first, count),
            Err(ShardError::Range {
                first,
                count,
                runs: RADIAL_SPLIT.runs,
            }),
            "({first}, {count}) should be refused"
        );
    }
}

/// Shard records survive the round trip, and text that is not shard records
/// is refused rather than half-read.
#[test]
fn shard_records_round_trip_and_bad_text_is_refused() {
    let text = run_shard(&RADIAL_SPLIT, 2, 3).unwrap();
    let parsed = parse_shard(&text).unwrap();
    assert_eq!(parsed.case, RADIAL_SPLIT);
    assert_eq!(parsed.first, 2);
    assert_eq!(parsed.grown.len(), 3);
    assert_eq!(
        render_shard(&RADIAL_SPLIT, 2, &records_from_grown(&parsed.grown)).unwrap(),
        text
    );
    assert_eq!(parse_shard("nonsense"), Err(ShardError::NotShardRecords));
    assert_eq!(parse_shard(""), Err(ShardError::NotShardRecords));
    // Truncated: the header promises three runs and one follows.
    let truncated: String = text.lines().take(10).map(|l| format!("{l}\n")).collect();
    assert!(matches!(parse_shard(&truncated), Err(ShardError::Line(_))));
    // A record line out of sample order.
    let scrambled = text.replace("\n3 ", "\n7 ");
    assert!(matches!(parse_shard(&scrambled), Err(ShardError::Line(_))));
    // A header that is not an integer.
    let bad_header = text.replace("\nseed 196900\n", "\nseed many\n");
    assert_eq!(parse_shard(&bad_header), Err(ShardError::Line(6)));
}

/// A run whose path reached the rim is an error naming its sample, not a
/// dropped sample (report section 3).
#[test]
fn a_run_that_reached_the_rim_is_refused_by_name() {
    // A rim so close that the cluster cannot reach the window's largest mass.
    let tight = RadialCase {
        outer_radius: 4,
        window: win(5, 30, 6),
        seed: 196_901,
        runs: 3,
    };
    match run_shard(&tight, 1, 2) {
        Err(ShardError::StoppedEarly {
            sample,
            grown,
            needed,
        }) => {
            assert!((1..3).contains(&sample), "{sample}");
            assert!(grown < needed as usize, "{grown} vs {needed}");
            assert_eq!(needed, tight.window.n_max - 1);
        }
        other => panic!("expected StoppedEarly, got {other:?}"),
    }
}

/// The discriminating case is `RADIAL_FULL`'s geometry at a fresh seed, its
/// run count resolves the 0.040 gap, and each verdict is reachable.
#[test]
fn the_discriminating_case_resolves_1_712_from_1_752() {
    assert_eq!(RADIAL_RESOLVE.outer_radius, RADIAL_FULL.outer_radius);
    assert_eq!(RADIAL_RESOLVE.window, RADIAL_FULL.window);
    assert_eq!(RADIAL_RESOLVE.runs, 1300);
    for used in [
        RADIAL_CI.seed,
        RADIAL_FULL.seed,
        RIM_CHECK[0].seed,
        RIM_CHECK[1].seed,
        RADIAL_TINY.seed,
        RADIAL_SPLIT.seed,
        sweep_case().seed,
        192_001,
        64_300,
        64_400,
    ] {
        assert_ne!(RADIAL_RESOLVE.seed, used);
    }
    // 64 runs gave SE 0.046 and the error falls as 1 / sqrt(runs), so 1300
    // runs land near the 0.010 that a 2-sigma test of a 0.040 gap needs.
    let projected = 0.046 * (64.0 / RADIAL_RESOLVE.runs as f64).sqrt();
    assert!((0.009..0.011).contains(&projected), "{projected}");
    // The three outcomes the issue names, plus the fourth that the arithmetic
    // allows. Only `DlaOnly` closes M7's dimension clause.
    for (d_inf, want) in [
        (D_DLA, Discrimination::DlaOnly),
        (D_EFFECTIVE_LATTICE, Discrimination::EffectiveOnly),
        (
            0.5 * (D_DLA + D_EFFECTIVE_LATTICE),
            Discrimination::Inconclusive,
        ),
        (1.3, Discrimination::Neither),
    ] {
        assert_eq!(
            discriminate(d_inf, projected).outcome,
            want,
            "D_inf = {d_inf}"
        );
    }
    // At 64 runs' error nothing is resolved: that is why this issue exists.
    assert_eq!(
        discriminate(1.723, 0.046).outcome,
        Discrimination::Inconclusive
    );
}

/// The `radial-resolve` block of the report, from the 1300-run ensemble, run
/// through the same shard and merge path the live campaign used.
///
/// `#[ignore]`d like `radial-full`'s check, and for the same reason: the
/// ensemble is about 4.5 hours on 16 threads in a release build (the live run
/// took it in parallel shards on a batch fleet; see the report).
#[test]
#[ignore = "the 1300-run ensemble: about 4.5 hours on 16 threads in a release build"]
fn radial_resolve_block_of_the_report_is_the_library_output() {
    let shards: Vec<ShardRecords> = (0..RADIAL_RESOLVE.runs)
        .step_by(RESOLVE_SHARD as usize)
        .map(|first| {
            let first = first as u32;
            let count = RESOLVE_SHARD.min(RADIAL_RESOLVE.runs - u64::from(first));
            parse_shard(&run_shard(&RADIAL_RESOLVE, first, count).unwrap()).unwrap()
        })
        .collect();
    let (case, records) = merge_shards(shards).unwrap();
    let (r, size) = reduce_radial_with_size(&case, &SIZE_FULL, &records).unwrap();
    let t = size.discrimination();
    eprintln!(
        "D_inf = {} +- {}; {:?}",
        size.fixed.dimension, size.fixed.dimension_standard_error, t
    );
    for v in [
        r.estimate.nu,
        r.estimate.nu_standard_error,
        r.estimate.dimension,
        r.estimate.dimension_standard_error,
        size.fixed.dimension,
        size.fixed.dimension_standard_error,
        size.fixed.amplitude,
        size.fixed.amplitude_standard_error,
        size.free.dimension,
        size.free.dimension_standard_error,
        t.dla.0,
        t.dla.1,
        t.effective.0,
        t.effective.1,
    ] {
        assert_clear_of_rounding(v, 3);
    }
    assert_clear_of_rounding(r.estimate.nu, 4);
    assert_clear_of_rounding(r.estimate.nu_standard_error, 4);
    for (d, se) in size.local.dimensions() {
        assert_clear_of_rounding(d, 3);
        assert_clear_of_rounding(se, 3);
    }
    // No run reached the rim; a run that did would already have been refused
    // by `run_shard`, naming its sample.
    assert!(
        size.extent < RADIAL_RESOLVE.outer_radius as f64,
        "{}",
        size.extent
    );
    assert_block("radial-resolve", &render_resolve(&r, &size));
}

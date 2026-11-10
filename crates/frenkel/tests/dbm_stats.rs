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
    radial_spec, render_radial, render_rim_check, render_size, render_sweep, run_radial,
    run_radial_with_size, run_sweep, sweep_case, three_conductor_spec, RadialCase, RadialResult,
    SweepResult, D_DLA, FLOATING_IN_LANDING, RADIAL_CI, RADIAL_CI_MAX_SE, RADIAL_FULL, RIM_CHECK,
    SIZE_FULL,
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

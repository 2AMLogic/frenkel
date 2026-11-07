//! DBM growth records are a pure function of `(seed, sample, spec)`:
//! identical on repeat and bit-identical on 1, 2 and 8 threads (`CLAUDE.md`).
//!
//! The run itself is single-threaded; samples run in parallel through
//! `rng::run_samples`, which is where a thread-count dependence would show.
//! Inputs are test-only (`docs/data-provenance.md`, row "`dbm` test inputs").

use frenkel::dbm::{
    run, Conductor, Contact, DbmRecord, DbmSpec, StopReason, StopSet, EXPONENT_UNIT, VOLTAGE_UNIT,
};
use frenkel::numerics::stencil::{Grid, Settings};
use frenkel::parameter::{Parameter, Source};
use frenkel::rng::run_samples;
use frenkel::testing::{
    assert_f64_bits_identical_across_threads, assert_identical_across_threads,
    DEFAULT_THREAD_COUNTS,
};

const SEED: u64 = 63_002;
const SAMPLES: u64 = 6;

/// Radial 2-D case: a 1 V point at the centre of a 16 x 16 grid whose rim
/// is grounded.
fn radial() -> DbmSpec {
    let n = 16;
    let grid = Grid::new(n, n, 1, 1e-9).unwrap();
    let centre = grid.index(8, 8, 0).unwrap() as u32;
    let rim = (0..grid.cell_count())
        .filter(|&i| {
            let (x, y, _) = grid.coords(i);
            x == 0 || y == 0 || x == n - 1 || y == n - 1
        })
        .map(|i| i as u32)
        .collect();
    let volts = |v| Parameter::new(v, VOLTAGE_UNIT, Source::Assumed, None);
    DbmSpec {
        grid,
        conductors: vec![
            Conductor {
                cells: vec![centre],
                voltage: volts(1.0),
            },
            Conductor {
                cells: rim,
                voltage: volts(0.0),
            },
        ],
        origin: 0,
        eta: Parameter::new(1.0, EXPONENT_UNIT, Source::Assumed, None),
        threshold: None,
        max_steps: 30,
        stop_on: StopSet::AllButOrigin,
        solver: Settings::default(),
    }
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

fn records() -> Vec<DbmRecord> {
    let spec = radial();
    run_samples(0, SAMPLES, |s| run(&spec, SEED, s).unwrap()).unwrap()
}

#[test]
fn records_are_bit_identical_on_1_2_and_8_threads() {
    let keys = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || {
        records().iter().map(key).collect::<Vec<Key>>()
    });
    assert_eq!(keys.len() as u64, SAMPLES);
    let fields = assert_f64_bits_identical_across_threads(|| {
        records().into_iter().flat_map(|r| r.chosen_field).collect()
    });
    assert!(!fields.is_empty());
}

#[test]
fn a_fixed_seed_and_sample_repeat_and_different_samples_differ() {
    let spec = radial();
    let a = run(&spec, SEED, 3).unwrap();
    let b = run(&spec, SEED, 3).unwrap();
    assert_eq!(key(&a), key(&b));
    assert_eq!(a, b);
    assert!(a.steps > 0);

    let others: Vec<Key> = (0..SAMPLES as u32)
        .filter(|&s| s != 3)
        .map(|s| key(&run(&spec, SEED, s).unwrap()))
        .collect();
    assert!(others.iter().all(|k| k.2 != a.grown), "a sample repeated");
    assert_ne!(key(&run(&spec, SEED + 1, 3).unwrap()), key(&a), "seed");
}

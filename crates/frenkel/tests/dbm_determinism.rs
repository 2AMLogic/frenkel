//! DBM growth records are a pure function of `(seed, sample, spec)`:
//! identical on repeat and bit-identical on 1, 2 and 8 threads (`CLAUDE.md`).
//!
//! The run itself is single-threaded; samples run in parallel through
//! `rng::run_samples`, which is where a thread-count dependence would show.
//! Inputs are test-only (`docs/data-provenance.md`, rows "`dbm` test inputs"
//! and "`dbm` slice-2 test inputs").

use frenkel::dbm::{
    run, run_with, Channel, Conductor, Contact, DbmOptions, DbmRecord, DbmSpec, StopReason,
    StopSet, CONDUCTIVITY_UNIT, EXPONENT_UNIT, PERMITTIVITY_UNIT, VOLTAGE_UNIT,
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

/// The radial records of samples `0..SAMPLES` (seed `SEED`) and of sample 3
/// at `SEED + 1`, as bit patterns, recorded on `main` at `ea34bd7` (before
/// issue #178): FNV-1a (64-bit) over stop, steps, grown cells, contacts and
/// chosen-field bits. `Channel::Ideal` with no budget must reproduce it.
const SLICE_1_FINGERPRINT: u64 = 0x1e23_e295_e05d_cc69;

#[test]
fn ideal_mode_records_are_bit_identical_to_slice_1() {
    let mut hash = 0xcbf2_9ce4_8422_2325_u64;
    let mut eat = |x: u64| {
        for b in x.to_le_bytes() {
            hash ^= u64::from(b);
            hash = hash.wrapping_mul(0x0100_0000_01b3);
        }
    };
    let spec = radial();
    let mut recs = records();
    recs.push(run(&spec, SEED + 1, 3).unwrap());
    for r in &recs {
        for b in format!("{:?}", r.stop).bytes() {
            eat(u64::from(b));
        }
        eat(u64::from(r.steps));
        r.grown.iter().for_each(|&g| eat(u64::from(g)));
        r.chosen_field.iter().for_each(|e| eat(e.to_bits()));
        for c in &r.contacts {
            eat(u64::from(c.conductor));
            eat(u64::from(c.step));
        }
    }
    assert_eq!(hash, SLICE_1_FINGERPRINT, "{hash:#018x}");
}

/// Slice 2 (#178): a finite channel (`ratio` 10) with the path resistances,
/// and an ideal path with the terminal charges and energy, compared by bit
/// pattern on 1, 2 and 8 threads.
fn slice_2_bits(options: &DbmOptions) -> Vec<f64> {
    let spec = radial();
    let recs = run_samples(0, SAMPLES, |s| run_with(&spec, options, SEED, s).unwrap()).unwrap();
    let mut out = Vec::new();
    for r in recs {
        out.push(f64::from(r.steps));
        out.extend(r.grown.iter().map(|&g| f64::from(g)));
        out.extend(r.chosen_field);
        for c in &r.contacts {
            out.push(f64::from(c.conductor));
            out.push(f64::from(c.step));
        }
        for &(k, ohm) in &r.path_resistance {
            out.push(f64::from(k));
            out.push(ohm);
        }
        out.extend(r.terminal_charge);
        out.extend(r.energy);
    }
    out
}

#[test]
fn slice_2_records_are_bit_identical_on_1_2_and_8_threads() {
    let p = |v, unit| Parameter::new(v, unit, Source::Assumed, None);
    let finite = DbmOptions {
        channel: Channel::Finite {
            channel: p(1e-5, CONDUCTIVITY_UNIT),
            dielectric: p(1e-6, CONDUCTIVITY_UNIT),
        },
        ..DbmOptions::default()
    };
    let bits = assert_f64_bits_identical_across_threads(|| slice_2_bits(&finite));
    assert!(!bits.is_empty());
    // A path reaching the rim records its resistance.
    let spec = radial();
    let any_r = (0..SAMPLES as u32).any(|s| {
        !run_with(&spec, &finite, SEED, s)
            .unwrap()
            .path_resistance
            .is_empty()
    });
    assert!(any_r, "no sample reached the rim");

    let charged = DbmOptions {
        permittivity: Some(p(1e-11, PERMITTIVITY_UNIT)),
        ..DbmOptions::default()
    };
    let bits = assert_f64_bits_identical_across_threads(|| slice_2_bits(&charged));
    assert!(!bits.is_empty());
    // The charges are post-processing: the growth equals the plain run.
    let a = run_with(&spec, &charged, SEED, 2).unwrap();
    let b = run(&spec, SEED, 2).unwrap();
    assert_eq!(key(&a), key(&b));
    assert_eq!(a.terminal_charge.len(), 2);
}

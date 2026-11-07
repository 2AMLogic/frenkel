//! M3 done-when, second clause (issue #210): on a geometry with an edge, the
//! breakdown statistics shift toward the enhanced-field region by the amount
//! the field ratio and the rate law predict.
//!
//! **Observable: the first defect of each sample.** With a static per-cell
//! field map the cells are independent exponential clocks, cell `i` with rate
//! `lambda w_i`, `w_i = (E_i / E_ref)^n`. The first clock to ring is cell `i`
//! with probability `w_i / sum_j w_j` exactly (the minimum of independent
//! exponentials, **\[textbook\]**), whatever the percolation criterion. The
//! last defect is not used: under percolation it is biased toward the cell
//! that completes the path, and no closed form applies.
//!
//! The prediction takes the weights from the map's own cell fields and the
//! law's declared exponent, never from simulator output; the fraction of
//! first defects in a region is compared with `sum_{i in R} w_i / sum_i w_i`
//! at a 95 % Wilson interval. Inputs are `assumed`
//! (`docs/data-provenance.md`, "M3 edge localisation inputs").

use frenkel::dbm_stats::{Proportion, Z_95};
use frenkel::fieldmap::{field_map, FieldMapSpec};
use frenkel::integrator::{run_sample_with_events, ConstantStress, Problem};
use frenkel::kinetics::{
    Bounds, Drive, DriveKind, FieldScaling, GenerationRate, NamedParameter, Validity,
};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::rng::run_samples;
use frenkel::testing::assert_identical_across_threads;
use frenkel::testing::DEFAULT_THREAD_COUNTS;

const SIDE: u32 = 12;
const LAYERS: u32 = 3;
/// Columns with `x >= STEP` are recessed by one cell: the narrow gap.
const STEP: u32 = 6;
const EXPONENT: f64 = 6.0;
const E_REF: f64 = 5.0e8;
const SEED: u64 = 210_001;
const RUNS: u64 = 4000;

fn assumed(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

fn lattice() -> Lattice {
    let a0 = 1.0e-9;
    let s = f64::from(SIDE) * a0;
    Lattice::from_parameters(
        assumed(a0, "m"),
        assumed(s * s, "m^2"),
        assumed(f64::from(LAYERS) * a0, "m"),
    )
    .unwrap()
}

fn spec(recessed: bool) -> FieldMapSpec {
    let spec = FieldMapSpec::new(lattice(), vec![3.9; LAYERS as usize], 1.0).with_refine(1);
    if recessed {
        spec.with_recess(
            (0..SIDE * SIDE)
                .map(|c| u32::from(c % SIDE >= STEP))
                .collect(),
        )
    } else {
        spec
    }
}

/// `rate = (E / E_ref)^n`, a power law in the field. Assumed.
struct PowerStub {
    exponent: f64,
}

impl GenerationRate for PowerStub {
    fn name(&self) -> &'static str {
        "power-stub"
    }
    fn drive_kind(&self) -> DriveKind {
        DriveKind::Field
    }
    fn rate(&self, d: &Drive) -> f64 {
        (d.field.unwrap() / E_REF).powf(self.exponent)
    }
    fn is_separable(&self) -> bool {
        true
    }
    fn field_scaling(&self) -> FieldScaling {
        FieldScaling::PowerLaw {
            exponent: self.exponent,
        }
    }
    fn parameters(&self) -> &[NamedParameter] {
        &[]
    }
    fn validity(&self) -> Validity {
        Validity {
            field: Bounds::UNBOUNDED,
            ..Validity::UNBOUNDED
        }
    }
}

/// The cell of the first defect of each of `RUNS` samples, from the
/// integrator, on the map of `spec`.
fn first_defects(spec: &FieldMapSpec) -> Vec<u32> {
    let map = field_map(spec).unwrap();
    let law = PowerStub { exponent: EXPONENT };
    let stress = ConstantStress(Drive::new(300.0).with_field(E_REF));
    let problem = Problem::new(lattice(), NeighbourRule::Face, &law, &stress)
        .unwrap()
        .with_fields(map.as_slice())
        .unwrap();
    run_samples(0, RUNS, |s| {
        let (_, events) = run_sample_with_events(&problem, SEED, s);
        events.first().expect("every sample has a defect").cell
    })
    .unwrap()
}

/// `sum_{i in R} w_i / sum_i w_i` with `w_i = (E_i / E_ref)^n` from the map's
/// own cell fields (`None` cells are conductor, weight 0). R is `x >= STEP`.
fn predicted(spec: &FieldMapSpec, exponent: f64) -> f64 {
    let map = field_map(spec).unwrap();
    let l = lattice();
    let (mut region, mut all) = (0.0, 0.0);
    for c in 0..l.cell_count() {
        if let Some(e) = map.get(c) {
            let w = (e / E_REF).powf(exponent);
            all += w;
            if l.coords(c).0 >= STEP {
                region += w;
            }
        }
    }
    region / all
}

fn observed(cells: &[u32]) -> Proportion {
    let l = lattice();
    Proportion {
        successes: cells.iter().filter(|&&c| l.coords(c).0 >= STEP).count() as u64,
        trials: cells.len() as u64,
    }
}

#[test]
fn breakdown_shifts_toward_the_enhanced_field_region() {
    let s = spec(true);
    let cells = first_defects(&s);
    let obs = observed(&cells);
    let iv = obs.wilson(Z_95).unwrap();
    let want = predicted(&s, EXPONENT);
    println!(
        "observed {:?} = {:.4} in [{:.4}, {:.4}], predicted {want:.4}",
        obs,
        obs.estimate().unwrap(),
        iv.lower,
        iv.upper
    );
    assert!(iv.lower <= want && want <= iv.upper);
    // A deliberately wrong exponent is rejected by the same check.
    for wrong in [EXPONENT - 3.0, EXPONENT + 3.0] {
        let w = predicted(&s, wrong);
        println!("wrong exponent {wrong}: predicted {w:.4}");
        assert!(w < iv.lower || w > iv.upper, "exponent {wrong}: {w}");
    }
    // Without the recess the cell-count fraction is exactly one half.
    let flat = predicted(&spec(false), EXPONENT);
    println!("flat map predicted {flat:.4}");
    assert!((flat - 0.5).abs() < 1e-9, "{flat}");
}

#[test]
fn a_flat_map_gives_the_cell_count_fraction() {
    let s = spec(false);
    let obs = observed(&first_defects(&s));
    let iv = obs.wilson(Z_95).unwrap();
    assert!(iv.lower <= 0.5 && 0.5 <= iv.upper, "{iv:?}");
}

#[test]
fn the_record_set_is_bit_identical_across_thread_counts() {
    let s = spec(true);
    let out = assert_identical_across_threads(&DEFAULT_THREAD_COUNTS, || first_defects(&s));
    assert_eq!(out.len() as u64, RUNS);
}

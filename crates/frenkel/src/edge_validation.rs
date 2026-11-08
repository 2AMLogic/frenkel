//! The M3 edge-localisation case: the geometry, rate law and run count shared
//! by `crates/frenkel/tests/fieldmap_breakdown_location.rs` and the validation
//! report ([`crate::validation_report`]), so a report row and the test can not
//! disagree about the case.
//!
//! **Observable: the first defect of each sample.** With a static per-cell
//! field map the cells are independent exponential clocks, cell `i` with rate
//! `lambda w_i`, `w_i = (E_i / E_ref)^n`. The first clock to ring is cell `i`
//! with probability `w_i / sum_j w_j` exactly: the minimum of independent
//! exponentials (a textbook result, no paper is cited for it). The prediction
//! takes the weights from the map's own cell fields and the law's declared
//! exponent, never from simulator output. Every input is `assumed`
//! (`docs/data-provenance.md`, "M3 edge localisation inputs"), and the rate
//! law has the shape of a power law in the field, not a physics model.

use crate::dbm_stats::Proportion;
use crate::fieldmap::{field_map, FieldMapError, FieldMapSpec};
use crate::integrator::{run_sample_with_events, ConstantStress, Problem};
use crate::kinetics::{
    Bounds, Drive, DriveKind, FieldScaling, GenerationRate, NamedParameter, Validity,
};
use crate::lattice::{Lattice, NeighbourRule};
use crate::parameter::{Parameter, Source};
use crate::rng::run_samples;

/// Lateral side of the lattice, in cells.
pub const SIDE: u32 = 12;
/// Layers of the lattice.
pub const LAYERS: u32 = 3;
/// Columns with `x >= STEP` are recessed by one cell: the narrow gap.
pub const STEP: u32 = 6;
/// Exponent `n` of the power-law stub.
pub const EXPONENT: f64 = 6.0;
/// Reference field `E_ref` of the stub, in V/m.
pub const E_REF: f64 = 5.0e8;
/// Master seed of the run.
pub const SEED: u64 = 210_001;
/// Samples (first defects) per run.
pub const RUNS: u64 = 4000;
/// Cell edge, in m.
pub const A0: f64 = 1.0e-9;
/// Tolerance on the flat-map prediction `1/2` (a sum of finitely many
/// floating-point weights; numerical, not physical).
pub const FLAT_TOL: f64 = 1e-9;
/// The two exponents the check must reject, as offsets from [`EXPONENT`].
pub const WRONG_EXPONENT_OFFSETS: [f64; 2] = [-3.0, 3.0];

/// A `lateral x lateral x layers` lattice of cells of edge [`A0`].
///
/// # Panics
///
/// Never for the arguments used here (positive sizes).
#[must_use]
pub fn lattice(lateral: u32, layers: u32) -> Lattice {
    let a = |v: f64, unit: &'static str| Parameter::new(v, unit, Source::Assumed, None);
    let side = f64::from(lateral) * A0;
    Lattice::from_parameters(
        a(A0, "m"),
        a(side * side, "m^2"),
        a(f64::from(layers) * A0, "m"),
    )
    .expect("positive sizes")
}

/// The field-map specification of the case, with or without the recess.
#[must_use]
pub fn spec(recessed: bool) -> FieldMapSpec {
    let spec =
        FieldMapSpec::new(lattice(SIDE, LAYERS), vec![3.9; LAYERS as usize], 1.0).with_refine(1);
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

/// The cell of the first defect of each of [`RUNS`] samples, from the
/// integrator, on the map of `spec`.
///
/// # Errors
///
/// [`FieldMapError`] if the map can not be built, as a message.
///
/// # Panics
///
/// If a library call on the fixed case fails or a sample has no defect.
pub fn first_defects(spec: &FieldMapSpec) -> Result<Vec<u32>, FieldMapError> {
    let map = field_map(spec)?;
    let law = PowerStub { exponent: EXPONENT };
    let stress = ConstantStress(Drive::new(300.0).with_field(E_REF));
    let problem = Problem::new(lattice(SIDE, LAYERS), NeighbourRule::Face, &law, &stress)
        .unwrap()
        .with_fields(map.as_slice())
        .unwrap();
    Ok(run_samples(0, RUNS, |s| {
        let (_, events) = run_sample_with_events(&problem, SEED, s);
        events.first().expect("every sample has a defect").cell
    })
    .unwrap())
}

/// `sum_{i in R} w_i / sum_i w_i` with `w_i = (E_i / E_ref)^n` from the map's
/// own cell fields (`None` cells are conductor, weight 0). `R` is `x >= STEP`.
///
/// # Errors
///
/// [`FieldMapError`] if the map can not be built.
pub fn predicted(spec: &FieldMapSpec, exponent: f64) -> Result<f64, FieldMapError> {
    let map = field_map(spec)?;
    let l = lattice(SIDE, LAYERS);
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
    Ok(region / all)
}

/// The share of `cells` in the region `x >= STEP`.
#[must_use]
pub fn observed(cells: &[u32]) -> Proportion {
    let l = lattice(SIDE, LAYERS);
    Proportion {
        successes: cells.iter().filter(|&&c| l.coords(c).0 >= STEP).count() as u64,
        trials: cells.len() as u64,
    }
}

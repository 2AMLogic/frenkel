//! Thread-count determinism of the integrator under a per-cell temperature
//! (issue #66).
//!
//! The whole chain runs inside the workload: a steady heat solve with a
//! central point source on a 6 x 6 x 6 film between two electrode planes,
//! the lattice temperatures, the weights (or per-cell hazards), the key
//! ordering and the root solve. It must give the same bits on 1, 2 and 8
//! threads for seeds 0, 1 and `u64::MAX`, on the weighted time-change and
//! next-reaction paths, on the per-cell-hazard path and on the per-cell
//! time change of a ramp (#173, with its early-exit bound; fewer samples
//! there, as each costs one root solve per cell solved) and on the per-cell
//! hazards under a state-dependent stress (#180, at the exact `delta = 0`
//! and at a lagged `delta > 0`; fewer samples, as each event refreshes
//! every cell). The heat solve is sequential and fixed-order
//! (`docs/design/m5-thermal.md`), and ties break by `(key, cell)`, so no new
//! ordering rule is involved. Every constant is illustrative and `assumed`
//! (`docs/data-provenance.md`, "thermal coupling test inputs").

use frenkel::constants::BOLTZMANN;
use frenkel::integrator::{run, ConstantStress, Path, Problem, Stress};
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::kinetics::thermochemical_e::ThermochemicalE;
use frenkel::kinetics::{Drive, GenerationRate};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::numerics::stencil::Grid;
use frenkel::parameter::{Parameter, Source};
use frenkel::testing::assert_f64_bits_identical_across_threads;
use frenkel::thermal::coupling::LatticeOnGrid;
use frenkel::thermal::field::{Cell, HeatField, Material};

const A0: f64 = 0.5e-9;
const SIDE: u32 = 6;
const SAMPLES: u64 = 256;
const SEEDS: [u64; 3] = [0, 1, u64::MAX];

fn assumed(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

fn lattice() -> Lattice {
    let s = f64::from(SIDE) * A0;
    Lattice::from_parameters(assumed(A0, "m"), assumed(s * s, "m^2"), assumed(s, "m")).unwrap()
}

/// Steady temperatures of the lattice cells with `power` (W) in a central
/// cell, the electrode planes held at 400 K.
fn temperatures(power: f64) -> Vec<f64> {
    let n = SIDE as usize;
    let nz = n + 2;
    let grid = Grid::new(n, n, nz, A0).unwrap();
    let plane = n * n;
    let cells = (0..grid.cell_count())
        .map(|i| {
            if i < plane || i >= plane * (nz - 1) {
                Cell::Sink(400.0)
            } else {
                Cell::Medium(0)
            }
        })
        .collect();
    let film = Material::new(assumed(1.4, "W/(m K)"), assumed(2.0e6, "J/(m^3 K)")).unwrap();
    let heat = HeatField::new(grid, vec![film], cells).unwrap();
    let map = LatticeOnGrid::new(lattice(), &heat, 1).unwrap();
    let c = SIDE / 2;
    let centre = map.grid_index(lattice().index(c, c, c).unwrap());
    let t = heat
        .steady(&heat.point_source(centre, power).unwrap())
        .unwrap();
    map.lattice_temperatures(&t).unwrap()
}

fn workload(law: &dyn GenerationRate, stress: &dyn Stress, path: Path, seed: u64) -> Vec<f64> {
    workload_n(law, stress, path, seed, SAMPLES)
}

fn workload_n(
    law: &dyn GenerationRate,
    stress: &dyn Stress,
    path: Path,
    seed: u64,
    samples: u64,
) -> Vec<f64> {
    let temps = temperatures(1.0e-7);
    let p = Problem::new(lattice(), NeighbourRule::Face, law, stress)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap();
    assert_eq!(p.path(), path);
    let mut out: Vec<f64> = temps.clone();
    out.extend(p.weights().unwrap_or_default());
    for r in run(&p, seed, 0, samples).unwrap() {
        out.extend([
            f64::from(r.sample),
            f64::from(r.defects),
            r.last_defect.map_or(-1.0, f64::from),
            r.t_bd.unwrap_or(-1.0),
            r.q_bd.unwrap_or(-1.0),
        ]);
    }
    out
}

#[test]
fn weighted_path_is_bit_identical_on_1_2_and_8_threads() {
    let law = PowerLaw::new(2.0e-9).unwrap();
    let s = ConstantStress(
        Drive::new(400.0)
            .with_voltage(3.6)
            .with_current_density(1.0),
    );
    for seed in SEEDS {
        let v =
            assert_f64_bits_identical_across_threads(|| workload(&law, &s, Path::TimeChange, seed));
        assert!(v.iter().all(|x| x.is_finite()));
    }
}

/// The voltage rises with the defect count, `V = 3.4 + 0.4 n / K`: a
/// state-dependent stress, so the power law takes the next-reaction path
/// (as `Feedback` in `integrator_thermal.rs`).
struct Feedback;

impl Stress for Feedback {
    fn drive(&self, _t: f64, n: u32) -> Drive {
        Drive::new(400.0)
            .with_voltage(3.4 + 0.4 * f64::from(n) / f64::from(lattice().cell_count()))
            .with_current_density(1.0)
    }
    fn is_state_dependent(&self) -> bool {
        true
    }
    fn is_piecewise_constant(&self) -> bool {
        true
    }
}

#[test]
fn weighted_next_reaction_path_is_bit_identical_on_1_2_and_8_threads() {
    let law = PowerLaw::new(2.0e-9).unwrap();
    for seed in SEEDS {
        let v = assert_f64_bits_identical_across_threads(|| {
            workload(&law, &Feedback, Path::NextReaction, seed)
        });
        assert!(v.iter().all(|x| x.is_finite()));
    }
}

fn thermochemical() -> ThermochemicalE {
    let k = BOLTZMANN.value();
    ThermochemicalE::new(
        assumed(1.0, "1/s"),
        assumed(5.0e8, "V/m"),
        assumed(400.0, "K"),
        assumed(k * 2.0e4, "J"),
        assumed(k * 1.0e-6, "C m"),
        assumed(1.0, "1"),
    )
    .unwrap()
}

#[test]
fn per_cell_hazard_path_is_bit_identical_on_1_2_and_8_threads() {
    let law = thermochemical();
    let s = ConstantStress(
        Drive::new(400.0)
            .with_field(6.0e8)
            .with_current_density(1.0),
    );
    for seed in SEEDS {
        assert_f64_bits_identical_across_threads(|| workload(&law, &s, Path::PerCellHazards, seed));
    }
}

/// `E = 6e8 V/m (1 + t / 0.1 s)`, `J = 1 A/m^2`: a ramp.
struct FieldRamp;

impl Stress for FieldRamp {
    fn drive(&self, t: f64, _: u32) -> Drive {
        Drive::new(400.0)
            .with_field(6.0e8 * (1.0 + t / 0.1))
            .with_current_density(1.0)
    }
    fn is_piecewise_constant(&self) -> bool {
        false
    }
}

#[test]
fn per_cell_time_change_path_is_bit_identical_on_1_2_and_8_threads() {
    let law = thermochemical();
    for seed in SEEDS {
        let v = assert_f64_bits_identical_across_threads(|| {
            workload_n(&law, &FieldRamp, Path::PerCellTimeChange, seed, 32)
        });
        assert!(v.iter().all(|x| x.is_finite()));
    }
}

/// `E = 6e8 V/m (1 + n / 4K)`, `J = 1 A/m^2`: the field rises with the
/// defect count.
struct FieldFeedback;

impl Stress for FieldFeedback {
    fn drive(&self, _t: f64, n: u32) -> Drive {
        let cells = f64::from(SIDE * SIDE * SIDE);
        Drive::new(400.0)
            .with_field(6.0e8 * (1.0 + f64::from(n) / (4.0 * cells)))
            .with_current_density(1.0)
    }
    fn is_state_dependent(&self) -> bool {
        true
    }
    fn is_piecewise_constant(&self) -> bool {
        true
    }
}

fn feedback_workload(delta: f64, seed: u64) -> Vec<f64> {
    let law = thermochemical();
    let temps = temperatures(1.0e-7);
    let p = Problem::new(lattice(), NeighbourRule::Face, &law, &FieldFeedback)
        .unwrap()
        .with_temperatures(&temps)
        .unwrap()
        .with_refresh_tolerance(delta)
        .unwrap();
    assert_eq!(p.path(), Path::PerCellHazards);
    let mut out = Vec::new();
    for r in run(&p, seed, 0, 32).unwrap() {
        out.extend([
            f64::from(r.sample),
            f64::from(r.defects),
            r.last_defect.map_or(-1.0, f64::from),
            r.t_bd.unwrap_or(-1.0),
            r.q_bd.unwrap_or(-1.0),
        ]);
    }
    out
}

#[test]
fn per_cell_hazards_under_a_state_dependent_stress_are_bit_identical_on_1_2_and_8_threads() {
    for delta in [0.0, 0.01] {
        for seed in SEEDS {
            let v = assert_f64_bits_identical_across_threads(|| feedback_workload(delta, seed));
            assert!(v.iter().all(|x| x.is_finite()));
        }
    }
}

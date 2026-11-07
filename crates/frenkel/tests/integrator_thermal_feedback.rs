//! Joule-power feedback into the temperature field (issue #172;
//! `docs/design/m5-thermal.md`, "Joule-power feedback").
//!
//! The loop under test: defects change the injected power `P`, a heat solve
//! turns the defect-dependent power into `T_i`, and the integrator refreshes
//! every vacant cell's rate when `P` has moved by more than `epsilon_P`
//! (relative) since the last refresh. The oracle is `epsilon_P = 0`, which
//! refreshes at every event that changes `P`: one heat solve per event, the
//! fully coupled case. The conduction model is replaced here by an ohmic
//! stand-in `P = V^2 G0 (1 + a n)` (`n` defects) so the test isolates the
//! refresh rule; M4's operating point enters through the same two methods.
//! The injected power stays in the central cell, so only its size changes;
//! a power that also moves in space is a different case (design note
//! section 3). Every constant is illustrative and `assumed`
//! (`docs/data-provenance.md`, "thermal coupling test inputs").

use std::sync::atomic::{AtomicUsize, Ordering};

use frenkel::constants::BOLTZMANN;
use frenkel::integrator::{
    run, run_sample_with_events, ConstantStress, Event, IntegratorError, JouleFeedback, Path,
    Problem, SampleResult, StressFailure,
};
use frenkel::kinetics::thermochemical_e::ThermochemicalE;
use frenkel::kinetics::Drive;
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::numerics::stencil::Grid;
use frenkel::parameter::{Parameter, Source};
use frenkel::testing::assert_f64_bits_identical_across_threads;
use frenkel::thermal::coupling::LatticeOnGrid;
use frenkel::thermal::field::{Cell, HeatField, Material};

const A0: f64 = 0.5e-9;
const SIDE: u32 = 4;
/// Power at zero defects, W (assumed).
const P0: f64 = 2.0e-7;
/// Relative rise of the conductance per defect (assumed).
const GROWTH: f64 = 0.02;
const SEEDS: [u64; 3] = [0, 1, u64::MAX];

fn assumed(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

fn lattice() -> Lattice {
    let s = f64::from(SIDE) * A0;
    Lattice::from_parameters(assumed(A0, "m"), assumed(s * s, "m^2"), assumed(s, "m")).unwrap()
}

/// Ohmic stand-in for M4 plus the real heat solve; counts the solves.
struct Joule {
    heat: HeatField,
    map: LatticeOnGrid,
    scale: f64,
    solves: AtomicUsize,
}

impl Joule {
    fn new(scale: f64) -> Self {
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
        Self {
            heat,
            map,
            scale,
            solves: AtomicUsize::new(0),
        }
    }

    fn field(&self, defects: &[u32]) -> Vec<f64> {
        let p = self.scale * P0 * (1.0 + GROWTH * defects.len() as f64);
        let c = SIDE / 2;
        let centre = self.map.lattice().index(c, c, c).unwrap();
        let q = self
            .heat
            .point_source(self.map.grid_index(centre), p)
            .unwrap();
        self.map
            .lattice_temperatures(&self.heat.steady(&q).unwrap())
            .unwrap()
    }

    fn solves(&self) -> usize {
        self.solves.load(Ordering::Relaxed)
    }
}

impl JouleFeedback for Joule {
    fn power(&self, _drive: &Drive, defects: &[u32]) -> Result<f64, StressFailure> {
        Ok(self.scale * P0 * (1.0 + GROWTH * defects.len() as f64))
    }

    fn temperatures(
        &self,
        _drive: &Drive,
        defects: &[u32],
        out: &mut [f64],
    ) -> Result<(), StressFailure> {
        self.solves.fetch_add(1, Ordering::Relaxed);
        out.copy_from_slice(&self.field(defects));
        Ok(())
    }
}

fn law() -> ThermochemicalE {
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

fn stress() -> ConstantStress {
    ConstantStress(
        Drive::new(400.0)
            .with_field(6.0e8)
            .with_current_density(1.0),
    )
}

/// One sample at threshold `eps`; the events, the result and the heat solves
/// it cost.
fn one(eps: f64, scale: f64, seed: u64, sample: u32) -> (SampleResult, Vec<Event>, usize) {
    let joule = Joule::new(scale);
    let (law, s) = (law(), stress());
    let start = joule.field(&[]);
    let p = Problem::new(lattice(), NeighbourRule::Face, &law, &s)
        .unwrap()
        .with_temperatures(&start)
        .unwrap()
        .with_joule_feedback(&joule, eps)
        .unwrap();
    assert_eq!(p.path(), Path::PerCellHazards);
    let before = joule.solves();
    let (r, ev) = run_sample_with_events(&p, seed, sample);
    (r, ev, joule.solves() - before)
}

#[test]
fn zero_threshold_is_one_heat_solve_per_event() {
    let (r, ev, solves) = one(0.0, 1.0, 0, 0);
    assert!(r.t_bd.is_some());
    // Every event but the last (breakdown) is followed by a refresh.
    assert_eq!(solves, ev.len() - 1);
}

/// Worst relative `t_BD` error over 8 samples at threshold `eps` against the
/// reference `epsilon_P = 0`, the heat solves spent and the reference's, and
/// whether every defect set (as a set) equals the reference's.
fn against_reference(eps: f64, scale: f64) -> (f64, usize, usize, bool) {
    let set = |ev: &[Event]| {
        let mut c: Vec<u32> = ev.iter().map(|e| e.cell).collect();
        c.sort_unstable();
        c
    };
    let (mut worst, mut ref_solves, mut solves, mut same) = (0.0_f64, 0, 0, true);
    for sample in 0..8 {
        let (r0, e0, s0) = one(0.0, scale, 7, sample);
        let (r, e, s) = one(eps, scale, 7, sample);
        ref_solves += s0;
        solves += s;
        let (t0, t) = (r0.t_bd.unwrap(), r.t_bd.unwrap());
        worst = worst.max((t - t0).abs() / t0);
        same &= set(&e) == set(&e0);
    }
    (worst, solves, ref_solves, same)
}

#[test]
fn threshold_converges_to_the_fully_coupled_reference() {
    // Observable: t_BD of each of 8 samples (fixed seed) and the final
    // defect set. Tolerance: `t_BD` within 1.5 `epsilon_P` (relative);
    // exact (the same set and the same bits) once epsilon_P is below the
    // power step of one event, `GROWTH / (1 + GROWTH n)` >= 1.1% for the
    // defect counts reached.
    for scale in [1.0, 0.1] {
        let mut last = f64::INFINITY;
        for eps in [0.2, 0.1, 0.05, 0.02, 0.01] {
            let (err, solves, reference, same) = against_reference(eps, scale);
            println!(
                "scale {scale} eps {eps}: t_BD error {err:.3e}, solves {solves}/{reference}, \
                 same set {same}"
            );
            // The error does not grow as the threshold shrinks, and the
            // splitting run never costs more than the reference.
            assert!(
                err <= last * 1.0001,
                "scale {scale} eps {eps}: {err} > {last}"
            );
            assert!(solves <= reference);
            last = err;
            if eps <= 0.01 {
                assert_eq!(err, 0.0);
                assert!(same);
                assert_eq!(solves, reference);
            }
            // First order in the threshold: measured 1.0 to 1.4 times
            // `epsilon_P` at scale 1 (design note section 3).
            assert!(err <= 1.5 * eps, "scale {scale} eps {eps}: {err}");
        }
        // At a coarse threshold the cheap path saves most of the solves.
        let (_, solves, reference, _) = against_reference(0.2, scale);
        assert!(solves * 4 < reference, "{solves} of {reference}");
    }
}

#[test]
fn zero_feedback_is_bit_identical_to_the_static_field() {
    // q = 0 injects no power, so the field never changes from the start
    // field (here a non-uniform one): the run must equal the #171
    // static-field run bit for bit, and cost no heat solve.
    let joule = Joule::new(0.0);
    let (law, s) = (law(), stress());
    let start = Joule::new(1.0).field(&[]);
    let base = Problem::new(lattice(), NeighbourRule::Face, &law, &s)
        .unwrap()
        .with_temperatures(&start)
        .unwrap();
    assert_eq!(base.path(), Path::PerCellHazards);
    let fed = base.with_joule_feedback(&joule, 0.0).unwrap();
    for seed in SEEDS {
        for sample in 0..8 {
            let (a, ea) = run_sample_with_events(&base, seed, sample);
            let (b, eb) = run_sample_with_events(&fed, seed, sample);
            assert_eq!(a.t_bd.map(f64::to_bits), b.t_bd.map(f64::to_bits));
            assert_eq!(a.q_bd.map(f64::to_bits), b.q_bd.map(f64::to_bits));
            assert_eq!(ea, eb);
        }
    }
    // P = 0 never moves: no refresh and no division by zero.
    assert_eq!(joule.solves(), 0);
}

#[test]
fn refused_without_a_field_or_with_a_bad_threshold() {
    let joule = Joule::new(1.0);
    let (law, s) = (law(), stress());
    let p = Problem::new(lattice(), NeighbourRule::Face, &law, &s).unwrap();
    assert_eq!(
        p.with_joule_feedback(&joule, 0.1).unwrap_err(),
        IntegratorError::FeedbackNeedsTemperatures
    );
    let start = joule.field(&[]);
    let p = p.with_temperatures(&start).unwrap();
    assert!(matches!(
        p.with_joule_feedback(&joule, -1.0),
        Err(IntegratorError::BadPowerThreshold(_))
    ));
    assert!(matches!(
        p.with_joule_feedback(&joule, f64::NAN),
        Err(IntegratorError::BadPowerThreshold(_))
    ));
}

fn workload(eps: f64, seed: u64) -> Vec<f64> {
    let joule = Joule::new(1.0);
    let (law, s) = (law(), stress());
    let start = joule.field(&[]);
    let p = Problem::new(lattice(), NeighbourRule::Face, &law, &s)
        .unwrap()
        .with_temperatures(&start)
        .unwrap()
        .with_joule_feedback(&joule, eps)
        .unwrap();
    let mut out = Vec::new();
    for r in run(&p, seed, 0, 16).unwrap() {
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
fn feedback_is_bit_identical_on_1_2_and_8_threads() {
    for seed in SEEDS {
        for eps in [0.0, 0.05] {
            let v = assert_f64_bits_identical_across_threads(|| workload(eps, seed));
            assert!(v.iter().all(|x| x.is_finite()));
        }
    }
}

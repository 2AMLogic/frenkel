//! A starting defect population (`frenkel::initial_defects`, issue #398).
//!
//! Every reference value is computed in the test from the closed forms of the
//! model (`initial_defects` module documentation, "Analytic shift"). The
//! geometry, law constants and starting densities are illustrative and
//! `assumed` (`docs/data-provenance.md`).

mod common;

use frenkel::conduction::silc::TrapAssistedTunnelling;
use frenkel::conduction::stack::cell_column_defect;
use frenkel::conduction::{Conduction, ConductionLayer, PotentialProfile};
use frenkel::fields::{solve_stack_uncharged, Layer};
use frenkel::initial_defects::{DefectKind, InitialDefects, InitialDefectsError};
use frenkel::integrator::{
    run, run_sample_with_events, ConstantStress, IntegratorError, Path, Problem, SampleResult,
};
use frenkel::integrator_validation::thermochemical;
use frenkel::kinetics::hydrogen_release::HydrogenRelease;
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::kinetics::{Drive, GenerationRate};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::percolation::{DefectOrder, Detector};
use frenkel::stats::summary::mean_and_standard_error;
use frenkel::testing::assert_f64_bits_identical_across_threads;

const A3: f64 = common::A0 * common::A0 * common::A0;
const KIND: DefectKind = DefectKind::NeutralTrap;

/// The density (m^-3) that gives `p` defects per cell.
fn density(p: f64) -> f64 {
    p / A3
}

fn flatten(results: &[SampleResult]) -> Vec<f64> {
    results
        .iter()
        .flat_map(|r| {
            [
                f64::from(r.sample),
                f64::from(r.defects),
                r.last_defect.map_or(-1.0, f64::from),
                r.t_bd.unwrap_or(-1.0),
                r.q_bd.unwrap_or(-1.0),
            ]
        })
        .collect()
}

fn one_over_e_stress() -> (OneOverE, ConstantStress) {
    (
        OneOverE::new(1.0, 1.0e9, 5.0e9),
        ConstantStress(
            Drive::new(300.0)
                .with_field(1.0e9)
                .with_current_density(1.0),
        ),
    )
}

fn hydrogen_stress() -> (HydrogenRelease, ConstantStress) {
    (
        HydrogenRelease::new(),
        ConstantStress(
            Drive::new(413.15)
                .with_voltage(2.5)
                .with_current_density(1.0e4),
        ),
    )
}

#[test]
fn zero_or_empty_input_is_bit_identical_to_no_input_on_1_2_and_8_threads() {
    let lattice = common::lattice(6, 6);
    let none = [
        InitialDefects::uniform(KIND, 0.0),
        InitialDefects::by_layer(KIND, vec![0.0; 6]),
        InitialDefects::cells(KIND, vec![]),
    ];
    let (law1, s1) = one_over_e_stress();
    let (law2, s2) = hydrogen_stress();
    let lambda = law1.rate(&s1.0);
    let gamma = move |t: f64| lambda * t;
    let base1 = Problem::new(lattice, NeighbourRule::Face, &law1, &s1)
        .unwrap()
        .with_cumulative(&gamma);
    let base2 = Problem::new(lattice, NeighbourRule::Face, &law2, &s2).unwrap();
    assert_eq!(base1.path(), Path::TimeChange);
    assert_eq!(base2.path(), Path::NextReaction);
    for base in [base1, base2] {
        for seed in [0, 1, u64::MAX] {
            let want = flatten(&run(&base, seed, 0, 64).unwrap());
            for input in &none {
                assert!(input.is_empty());
                let p = base.with_initial_defects(input).unwrap();
                let got = assert_f64_bits_identical_across_threads(|| {
                    flatten(&run(&p, seed, 0, 64).unwrap())
                });
                let same = want
                    .iter()
                    .zip(&got)
                    .all(|(a, b)| a.to_bits() == b.to_bits());
                assert!(same && want.len() == got.len(), "{input:?}");
            }
        }
    }
}

#[test]
fn a_seeded_run_is_bit_identical_on_1_2_and_8_threads() {
    let lattice = common::lattice(6, 6);
    let input = InitialDefects::uniform(KIND, density(0.01));
    let (law1, s1) = one_over_e_stress();
    let (law2, s2) = hydrogen_stress();
    for p in [
        Problem::new(lattice, NeighbourRule::Face, &law1, &s1).unwrap(),
        Problem::new(lattice, NeighbourRule::Face, &law2, &s2).unwrap(),
    ] {
        let p = p.with_initial_defects(&input).unwrap();
        for seed in [0, 1, u64::MAX] {
            let v = assert_f64_bits_identical_across_threads(|| {
                flatten(&run(&p, seed, 0, 128).unwrap())
            });
            assert_eq!(v.len(), 5 * 128);
        }
    }
}

/// One layer: the first defect breaks down, so a sample breaks down at
/// `t = 0` exactly when some cell is seeded, with probability `1 - (1-p)^N`.
#[test]
fn one_layer_fraction_broken_at_zero_is_one_minus_q_to_the_n() {
    let lattice = common::lattice(4, 1); // N = 16
    let n = f64::from(lattice.cell_count());
    let p: f64 = 0.05;
    let want = 1.0 - (1.0 - p).powf(n);
    let input = InitialDefects::uniform(KIND, density(p));
    let samples = 4000_u32;
    let (law1, s1) = one_over_e_stress();
    let (law2, s2) = hydrogen_stress();
    for prob in [
        Problem::new(lattice, NeighbourRule::Face, &law1, &s1).unwrap(),
        Problem::new(lattice, NeighbourRule::Face, &law2, &s2).unwrap(),
    ] {
        let prob = prob.with_initial_defects(&input).unwrap();
        let results = run(&prob, 11, 0, u64::from(samples)).unwrap();
        let zero = results.iter().filter(|r| r.t_bd == Some(0.0)).count();
        let got = zero as f64 / f64::from(samples);
        let sigma = (want * (1.0 - want) / f64::from(samples)).sqrt();
        println!(
            "fraction at t = 0: {got:.4}, analytic {want:.4}, 4 sigma {:.4}",
            4.0 * sigma
        );
        assert!((got - want).abs() < 4.0 * sigma);
        // The others break down later, on a generated defect.
        assert!(results
            .iter()
            .filter(|r| r.t_bd != Some(0.0))
            .all(|r| r.t_bd.is_some_and(|t| t > 0.0) && r.defects >= 1));
    }
}

/// The total defect count at breakdown keeps the unseeded distribution, so
/// the generated count is lower by `p N` on average.
#[test]
fn generated_defects_at_breakdown_drop_by_the_mean_seeded_count() {
    let lattice = common::lattice(8, 6);
    let n = f64::from(lattice.cell_count());
    let p = 0.02;
    let input = InitialDefects::uniform(KIND, density(p));
    let samples = 3000_u32;
    let rule = NeighbourRule::Face;
    let mut plain = Vec::new();
    let mut generated = Vec::new();
    for s in 0..samples {
        let mut d = Detector::new(lattice, rule);
        let k = DefectOrder::new(5, s, lattice.cell_count())
            .take_while(|&c| !d.add(c))
            .count()
            + 1;
        plain.push(k as f64);
        let seeded = input.resolve(&lattice, 5, s).unwrap();
        let mut d = Detector::seeded(lattice, rule, &seeded);
        let mut g = 0_u32;
        if !d.is_broken_down() {
            for c in DefectOrder::new(5, s, lattice.cell_count()) {
                if d.is_defective(c) {
                    continue;
                }
                g += 1;
                if d.add(c) {
                    break;
                }
            }
        }
        generated.push(f64::from(g));
    }
    let (m0, e0) = mean_and_standard_error(&plain);
    let (m1, e1) = mean_and_standard_error(&generated);
    let want = m0 - p * n;
    let tol = 4.0 * (e0 * e0 + e1 * e1).sqrt();
    println!("E[k] {m0:.2}, E[generated] {m1:.2}, E[k] - pN {want:.2}, tol {tol:.2}");
    assert!((m1 - want).abs() < tol);
}

#[test]
fn invalid_inputs_are_refused_with_a_typed_error() {
    let lattice = common::lattice(3, 4); // 36 cells, 4 layers
    let (law, s) = one_over_e_stress();
    let base = Problem::new(lattice, NeighbourRule::Face, &law, &s).unwrap();
    let refused = |input: InitialDefects| match base.with_initial_defects(&input) {
        Err(IntegratorError::InitialDefects(e)) => e,
        other => panic!("expected a refusal, got {other:?}"),
    };
    assert!(matches!(
        refused(InitialDefects::uniform(KIND, -1.0)),
        InitialDefectsError::BadDensity { layer: None, .. }
    ));
    assert!(matches!(
        refused(InitialDefects::uniform(KIND, f64::NAN)),
        InitialDefectsError::BadDensity { .. }
    ));
    assert!(matches!(
        refused(InitialDefects::uniform(KIND, density(1.5))),
        InitialDefectsError::DensityAboveOne { layer: None, .. }
    ));
    assert!(matches!(
        refused(InitialDefects::by_layer(KIND, vec![0.0; 3])),
        InitialDefectsError::LayerCount {
            expected: 4,
            found: 3
        }
    ));
    assert!(matches!(
        refused(InitialDefects::by_layer(
            KIND,
            vec![0.0, density(0.5), density(2.0), 0.0]
        )),
        InitialDefectsError::DensityAboveOne { layer: Some(2), .. }
    ));
    assert_eq!(
        refused(InitialDefects::cells(KIND, vec![0, 36])),
        InitialDefectsError::CellOutsideLattice {
            cell: 36,
            cells: 36
        }
    );
    assert_eq!(
        refused(InitialDefects::cells(KIND, vec![3, 7, 3])),
        InitialDefectsError::DuplicateCell(3)
    );
}

#[test]
fn density_one_and_a_spanning_column_break_down_at_zero() {
    let lattice = common::lattice(3, 4);
    let (law1, s1) = one_over_e_stress();
    let (law2, s2) = hydrogen_stress();
    let full = InitialDefects::uniform(KIND, density(1.0));
    let column = InitialDefects::cells(
        KIND,
        (0..4).map(|k| lattice.index(1, 2, k).unwrap()).collect(),
    );
    for prob in [
        Problem::new(lattice, NeighbourRule::Face, &law1, &s1).unwrap(),
        Problem::new(lattice, NeighbourRule::Face, &law2, &s2).unwrap(),
    ] {
        for (input, count) in [(&full, lattice.cell_count()), (&column, 4)] {
            let p = prob.with_initial_defects(input).unwrap();
            let r = run(&p, 3, 0, 4).unwrap();
            for r in r {
                assert_eq!(r.t_bd, Some(0.0));
                assert_eq!(r.q_bd, Some(0.0));
                assert_eq!(r.defects, count);
                assert!(r.last_defect.is_some());
            }
        }
    }
}

#[test]
fn seeded_cells_count_toward_the_path_and_never_generate_again() {
    let lattice = common::lattice(4, 5);
    // Three of the four cells of a column: one layer short of spanning.
    let col = |k| lattice.index(2, 1, k).unwrap();
    let seeded = vec![col(0), col(1), col(2), col(3)];
    let input = InitialDefects::cells(KIND, seeded.clone());
    let (law, s) = hydrogen_stress();
    let p = Problem::new(lattice, NeighbourRule::Face, &law, &s)
        .unwrap()
        .with_initial_defects(&input)
        .unwrap();
    for sample in 0..32 {
        let (r, events) = run_sample_with_events(&p, 9, sample);
        // The path needs only the last layer of that column, or any other
        // chain: the generated defects end it, and none repeats a seeded cell.
        assert!(r.t_bd.is_some_and(|t| t > 0.0));
        assert!(events.iter().all(|e| !seeded.contains(&e.cell)));
        assert_eq!(r.defects as usize, seeded.len() + events.len());
        // Starting from 4 seeded cells of a chain of 5 breaks down no later
        // than the unseeded sample, which needs a whole chain.
        let plain = Problem::new(lattice, NeighbourRule::Face, &law, &s).unwrap();
        let (r0, _) = run_sample_with_events(&plain, 9, sample);
        assert!(r.t_bd.unwrap() <= r0.t_bd.unwrap());
    }
}

#[test]
fn a_depth_profile_seeds_only_its_layers_including_the_interfaces() {
    let lattice = common::lattice(5, 4);
    let per_layer = 25_u32;
    for layers in [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
        [0.0, 1.0, 1.0, 0.0],
    ] {
        let input = InitialDefects::by_layer(KIND, layers.iter().map(|&p| density(p)).collect());
        let cells = input.resolve(&lattice, 2, 0).unwrap();
        let want: u32 = layers.iter().map(|&p| p as u32 * per_layer).sum();
        assert_eq!(cells.len() as u32, want);
        for &c in &cells {
            let (_, _, k) = lattice.coords(c);
            assert!(layers[k as usize] > 0.0);
        }
        assert!(cells.windows(2).all(|w| w[0] < w[1]));
    }
    // A fully defective first layer does not break a 4-layer film down.
    let (law, s) = hydrogen_stress();
    let input = InitialDefects::by_layer(KIND, vec![density(1.0), 0.0, 0.0, 0.0]);
    let p = Problem::new(lattice, NeighbourRule::Face, &law, &s)
        .unwrap()
        .with_initial_defects(&input)
        .unwrap();
    assert!(run(&p, 1, 0, 8)
        .unwrap()
        .iter()
        .all(|r| r.t_bd.is_some_and(|t| t > 0.0)));
}

#[test]
fn resolution_is_a_pure_function_of_seed_and_sample() {
    let lattice = common::lattice(6, 6);
    let input = InitialDefects::uniform(KIND, density(0.1));
    let a = input.resolve(&lattice, 4, 7).unwrap();
    assert_eq!(a, input.resolve(&lattice, 4, 7).unwrap());
    assert_ne!(a, input.resolve(&lattice, 4, 8).unwrap());
    assert_ne!(a, input.resolve(&lattice, 5, 7).unwrap());
    assert!(!a.is_empty());
}

#[test]
fn a_path_without_a_seeded_start_is_refused_either_way_round() {
    let lattice = common::lattice(3, 3);
    let law = thermochemical();
    let s = ConstantStress(
        Drive::new(400.0)
            .with_field(6.0e8)
            .with_current_density(1.0),
    );
    let n = lattice.cell_count() as usize;
    let temps: Vec<f64> = (0..n).map(|i| 400.0 + i as f64).collect();
    let input = InitialDefects::uniform(KIND, density(0.01));
    let empty = InitialDefects::cells(KIND, vec![]);
    let base = Problem::new(lattice, NeighbourRule::Face, &law, &s).unwrap();
    let thermal = base.with_temperatures(&temps).unwrap();
    assert_eq!(thermal.path(), Path::PerCellHazards);
    assert!(matches!(
        thermal.with_initial_defects(&input),
        Err(IntegratorError::InitialDefectsPath(Path::PerCellHazards))
    ));
    let seeded = base.with_initial_defects(&input).unwrap();
    assert!(matches!(
        seeded.with_temperatures(&temps),
        Err(IntegratorError::InitialDefectsPath(Path::PerCellHazards))
    ));
    // An empty input is not a seeded start, so it is accepted on any path.
    assert!(thermal.with_initial_defects(&empty).is_ok());
}

/// Trap-assisted conduction of the seeded cells (design note
/// `docs/design/m4-conduction.md`, section 2.4), through the M1 bridge
/// `cell_column_defect`.
#[test]
fn leakage_includes_the_seeded_cells_and_is_unchanged_without_them() {
    let lattice = common::lattice(3, 4);
    let layer = ConductionLayer::from_ev(
        Layer::new(4e-9, 3.9),
        3.0,
        Source::Assumed,
        0.5,
        Source::Assumed,
    )
    .unwrap();
    let sol = solve_stack_uncharged(&[layer.layer()], 2.0).unwrap();
    let profile = PotentialProfile::new(&[layer], &sol).unwrap();
    let tat = TrapAssistedTunnelling::new(
        Parameter::new(
            1.0 * frenkel::constants::ELEMENTARY_CHARGE.value(),
            "J",
            Source::Assumed,
            None,
        ),
        Parameter::new(1e13, "1/s", Source::Assumed, None),
        Parameter::new(common::A0, "m", Source::Assumed, None),
    )
    .unwrap();
    let column_current = |input: &InitialDefects, column: (u32, u32)| {
        let defects: Vec<_> = input
            .resolve(&lattice, 1, 0)
            .unwrap()
            .into_iter()
            .map(|c| cell_column_defect(&lattice, c).unwrap())
            .filter(|&(col, _)| col == column)
            .map(|(_, d)| d)
            .collect();
        tat.current_density(&profile, &defects, 300.0).unwrap()
    };
    let background = tat.current_density(&profile, &[], 300.0).unwrap();
    // Zero initial defects: today's current, bit for bit, in every column.
    for input in [
        InitialDefects::uniform(KIND, 0.0),
        InitialDefects::cells(KIND, vec![]),
    ] {
        for x in 0..3 {
            for y in 0..3 {
                assert_eq!(
                    column_current(&input, (x, y)).to_bits(),
                    background.to_bits()
                );
            }
        }
    }
    // One seeded trap raises the current of its column and of no other.
    let cell = lattice.index(1, 2, 1).unwrap();
    let one = InitialDefects::cells(KIND, vec![cell]);
    assert!(column_current(&one, (1, 2)) > background);
    assert_eq!(column_current(&one, (0, 0)).to_bits(), background.to_bits());
    let _: &Lattice = &lattice;
}

//! Breakdown detector, neighbour rules, defect order and breakdown path (M1).
//!
//! The lattice sizes below are illustrative test geometry (`a0` = 1 nm,
//! `Source::Assumed`), not material data; see `docs/data-provenance.md`.

use std::collections::{HashSet, VecDeque};

use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::percolation::{run_sample, DefectOrder, Detector};
use proptest::prelude::*;

const A0: f64 = 1.0e-9;

fn lattice(lateral: u32, layers: u32) -> Lattice {
    let side = f64::from(lateral) * A0;
    Lattice::from_parameters(
        Parameter::new(A0, "m", Source::Assumed, None),
        Parameter::new(side * side, "m^2", Source::Assumed, None),
        Parameter::new(f64::from(layers) * A0, "m", Source::Assumed, None),
    )
    .unwrap()
}

/// Breakdown check from scratch: flood fill over `defective` from layer 0.
fn spans(l: &Lattice, rule: NeighbourRule, defective: &HashSet<u32>) -> bool {
    shortest_path_len(l, rule, defective).is_some()
}

/// Brute-force BFS: number of cells on a shortest spanning path, if any.
fn shortest_path_len(l: &Lattice, rule: NeighbourRule, defective: &HashSet<u32>) -> Option<usize> {
    let mut dist = std::collections::HashMap::new();
    let mut queue = VecDeque::new();
    for &c in defective {
        if l.touches_top(c) {
            dist.insert(c, 1usize);
            queue.push_back(c);
        }
    }
    let mut best: Option<usize> = None;
    while let Some(c) = queue.pop_front() {
        let d = dist[&c];
        if l.touches_bottom(c) {
            best = Some(best.map_or(d, |b| b.min(d)));
        }
        for nb in l.neighbours(c, rule) {
            if defective.contains(&nb) && !dist.contains_key(&nb) {
                dist.insert(nb, d + 1);
                queue.push_back(nb);
            }
        }
    }
    best
}

/// Breakdown index (1-based defect count) of `order` by flood fill after
/// every defect.
fn flood_fill_breakdown_index(l: &Lattice, rule: NeighbourRule, order: &[u32]) -> u32 {
    let mut set = HashSet::new();
    for (i, &c) in order.iter().enumerate() {
        set.insert(c);
        if spans(l, rule, &set) {
            return u32::try_from(i + 1).unwrap();
        }
    }
    panic!("a fully defective lattice must span");
}

fn union_find_breakdown_index(l: &Lattice, rule: NeighbourRule, order: &[u32]) -> u32 {
    let mut d = Detector::new(*l, rule);
    for &c in order {
        if d.add(c) {
            return d.defect_count();
        }
    }
    panic!("a fully defective lattice must span");
}

/// Checks the path invariants against the detector's defect set.
fn check_path(d: &Detector, path: &[u32]) {
    let l = d.lattice();
    assert!(!path.is_empty());
    assert!(l.touches_top(path[0]), "path starts in layer 0");
    assert!(
        l.touches_bottom(*path.last().unwrap()),
        "path ends in the last layer"
    );
    assert!(
        path.iter().all(|&c| d.is_defective(c)),
        "only defective cells"
    );
    for w in path.windows(2) {
        assert!(
            l.neighbours(w[0], d.rule()).any(|n| n == w[1]),
            "{} and {} are not neighbours under {:?}",
            w[0],
            w[1],
            d.rule()
        );
    }
    let distinct: HashSet<u32> = path.iter().copied().collect();
    assert_eq!(distinct.len(), path.len(), "no repeated cells");
    let defective: HashSet<u32> = d.defects().iter().copied().collect();
    assert_eq!(
        Some(path.len()),
        shortest_path_len(l, d.rule(), &defective),
        "path is shortest"
    );
}

#[test]
fn one_layer_breaks_down_at_the_first_defect() {
    let l = lattice(5, 1);
    for rule in NeighbourRule::ALL {
        for sample in 0..50 {
            let r = run_sample(&l, rule, 11, sample);
            assert_eq!(r.defects, 1);
            assert_eq!(r.path, vec![r.last_defect]);
        }
    }
}

#[test]
fn single_column_breaks_down_when_full() {
    // nx = ny = 1: only the full column connects the electrodes.
    let l = lattice(1, 7);
    for rule in NeighbourRule::ALL {
        for sample in 0..20 {
            let r = run_sample(&l, rule, 5, sample);
            assert_eq!(r.defects, 7);
            assert_eq!(r.path, (0..7).collect::<Vec<_>>());
        }
    }
}

#[test]
fn hand_built_full_column_breaks_down_exactly_at_the_last_cell() {
    let l = lattice(4, 6);
    for rule in NeighbourRule::ALL {
        let mut d = Detector::new(l, rule);
        // Add the column at (2, 1) out of layer order; the last added is z = 3.
        let zs = [0, 5, 1, 4, 2, 3];
        for (i, &z) in zs.iter().enumerate() {
            let broke = d.add(l.index(2, 1, z).unwrap());
            assert_eq!(broke, i == zs.len() - 1, "{rule:?} step {i}");
        }
        let path = d.breakdown_path().unwrap();
        assert_eq!(
            path,
            (0..6)
                .map(|z| l.index(2, 1, z).unwrap())
                .collect::<Vec<_>>()
        );
        check_path(&d, &path);
    }
}

#[test]
fn no_spanning_cluster_never_breaks_down() {
    // Every cell defective except the whole of layer 2: no rule can bridge a
    // missing layer.
    let l = lattice(4, 5);
    for rule in NeighbourRule::ALL {
        let mut d = Detector::new(l, rule);
        for c in 0..l.cell_count() {
            if l.coords(c).2 != 2 {
                assert!(!d.add(c));
            }
        }
        assert!(!d.is_broken_down());
        assert_eq!(d.breakdown_path(), None);
        // Re-adding a defective cell changes nothing.
        assert!(!d.add(0));
        assert_eq!(d.defect_count(), 4 * 4 * 4);
    }
}

fn breaks(l: Lattice, rule: NeighbourRule, cells: &[(u32, u32, u32)]) -> bool {
    let mut d = Detector::new(l, rule);
    let mut broke = false;
    for &(x, y, z) in cells {
        broke = d.add(l.index(x, y, z).unwrap());
    }
    if broke {
        check_path(&d, &d.breakdown_path().unwrap());
    }
    broke
}

#[test]
fn edge_diagonal_separates_face_from_face_edge() {
    let l = lattice(3, 3);
    // Each step is an edge diagonal (two non-zero offsets).
    let cells = [(0, 0, 0), (1, 0, 1), (2, 0, 2)];
    assert!(!breaks(l, NeighbourRule::Face, &cells));
    assert!(breaks(l, NeighbourRule::FaceEdge, &cells));
    assert!(breaks(l, NeighbourRule::FaceEdgeCorner, &cells));
}

#[test]
fn corner_diagonal_separates_face_edge_from_face_edge_corner() {
    let l = lattice(3, 3);
    // Each step is a corner diagonal (three non-zero offsets).
    let cells = [(0, 0, 0), (1, 1, 1), (2, 2, 2)];
    assert!(!breaks(l, NeighbourRule::Face, &cells));
    assert!(!breaks(l, NeighbourRule::FaceEdge, &cells));
    assert!(breaks(l, NeighbourRule::FaceEdgeCorner, &cells));
}

#[test]
fn defect_order_is_a_permutation() {
    for (lateral, layers) in [(1, 1), (2, 3), (5, 4)] {
        let n = lattice(lateral, layers).cell_count();
        for sample in [0, 1, u32::MAX] {
            let order: Vec<u32> = DefectOrder::new(9, sample, n).collect();
            assert_eq!(order.len(), n as usize);
            let mut sorted = order.clone();
            sorted.sort_unstable();
            assert_eq!(sorted, (0..n).collect::<Vec<_>>());
        }
    }
}

#[test]
fn partial_order_has_distinct_cells() {
    let order: Vec<u32> = DefectOrder::new(1, 2, 1_000_000).take(5000).collect();
    let distinct: HashSet<u32> = order.iter().copied().collect();
    assert_eq!(distinct.len(), order.len());
    assert!(order.iter().all(|&c| c < 1_000_000));
}

#[test]
fn defect_order_depends_on_seed_and_sample() {
    let a: Vec<u32> = DefectOrder::new(1, 0, 100).collect();
    assert_ne!(a, DefectOrder::new(2, 0, 100).collect::<Vec<_>>());
    assert_ne!(a, DefectOrder::new(1, 1, 100).collect::<Vec<_>>());
    assert_eq!(a, DefectOrder::new(1, 0, 100).collect::<Vec<_>>());
}

/// Chi-square test that the first defect is uniform over the 8 cells of a
/// 2 x 2 x 2 lattice, at a fixed seed over 16 000 samples. The bound 24.32 is
/// the 0.999 quantile of the chi-square distribution with 7 degrees of
/// freedom, so a correct shuffle fails this (deterministic) test with
/// probability 0.001 over the choice of seed; seed 2024 passes.
#[test]
fn first_defect_is_uniform() {
    const CELLS: u32 = 8;
    const SAMPLES: u32 = 16_000;
    for position in [0usize, 3] {
        let mut counts = [0u32; CELLS as usize];
        for s in 0..SAMPLES {
            let cell = DefectOrder::new(2024, s, CELLS).nth(position).unwrap();
            counts[cell as usize] += 1;
        }
        let expected = f64::from(SAMPLES) / f64::from(CELLS);
        let chi2: f64 = counts
            .iter()
            .map(|&c| (f64::from(c) - expected).powi(2) / expected)
            .sum();
        assert!(
            chi2 < 24.32,
            "position {position}: chi2 = {chi2}, counts {counts:?}"
        );
    }
}

#[test]
fn sampled_paths_satisfy_the_invariants() {
    let l = lattice(6, 5);
    for rule in NeighbourRule::ALL {
        for sample in 0..40 {
            let r = run_sample(&l, rule, 77, sample);
            let order: Vec<u32> = DefectOrder::new(77, sample, l.cell_count())
                .take(r.defects as usize)
                .collect();
            let mut d = Detector::new(l, rule);
            for &c in &order {
                d.add(c);
            }
            assert!(d.is_broken_down());
            assert_eq!(*order.last().unwrap(), r.last_defect);
            check_path(&d, &r.path);
            assert!(
                r.path.contains(&r.last_defect),
                "path contains the last defect"
            );
            let expected_n_bd = f64::from(r.defects) / l.volume();
            assert_eq!(r.n_bd.to_bits(), expected_n_bd.to_bits());
        }
    }
}

fn small_lattice_and_order() -> impl Strategy<Value = (u32, u32, Vec<u32>)> {
    (1u32..=4, 1u32..=4).prop_flat_map(|(lateral, layers)| {
        let n = lateral * lateral * layers;
        (
            Just(lateral),
            Just(layers),
            Just((0..n).collect::<Vec<u32>>()).prop_shuffle(),
        )
    })
}

proptest! {
    /// Union-find breakdown index equals the from-scratch flood-fill index for
    /// every rule, and a larger neighbourhood never breaks down later.
    #[test]
    fn union_find_matches_flood_fill((lateral, layers, order) in small_lattice_and_order()) {
        let l = lattice(lateral, layers);
        let mut previous = u32::MAX;
        for rule in NeighbourRule::ALL {
            let uf = union_find_breakdown_index(&l, rule, &order);
            let ff = flood_fill_breakdown_index(&l, rule, &order);
            prop_assert_eq!(uf, ff, "{:?}", rule);
            prop_assert!(uf <= previous, "{:?} broke down later than a smaller rule", rule);
            previous = uf;
        }
    }

    /// The path is contiguous, spans, is defective, is shortest and contains
    /// the last defect, on random small lattices and orders.
    #[test]
    fn path_is_shortest_and_contains_last_defect((lateral, layers, order) in small_lattice_and_order()) {
        let l = lattice(lateral, layers);
        for rule in NeighbourRule::ALL {
            let mut d = Detector::new(l, rule);
            let mut last = None;
            for &c in &order {
                last = Some(c);
                if d.add(c) {
                    break;
                }
            }
            let path = d.breakdown_path().unwrap();
            check_path(&d, &path);
            prop_assert!(path.contains(&last.unwrap()));
        }
    }
}

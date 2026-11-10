//! A rate law per layer (M8, #438; `docs/design/m8-stacks.md`, section 10).
//!
//! References are exact where a one-cell layer allows it: a layer one cell
//! thick breaks down at its first defect, so it is exponential with rate
//! `N g(E)` for `N` columns and a constant per-cell rate `g`; two such layers
//! under independent streams give `P(layer 0 first) = N g_0 / (N g_0 + N g_1)`
//! (textbook, competing exponentials). The laws are test stubs,
//! `rate = prefactor (E / 1 GV/m)^4` per second, not physics models; every
//! number is illustrative and `assumed` (`docs/data-provenance.md`, "stack
//! test inputs" and "per-layer law test inputs").

mod common;

use common::lattice;
use frenkel::integrator_validation::TestLaw;
use frenkel::kinetics::GenerationRate;
use frenkel::lattice::NeighbourRule;
use frenkel::stack::{run, Stack, StackError, StackLayer};
use frenkel::stack_validation::{
    power_law, rate_of, EXPONENT, SAMPLES, SIDE, STACK_SEED, TEMPERATURE, VOLTAGE,
};
use frenkel::stats::weibull::fit;

fn law(prefactor: f64) -> TestLaw {
    TestLaw::power_law(EXPONENT, 1.0e9, prefactor).undeclared_scaling()
}

fn one_cell(eps_r: f64) -> StackLayer {
    StackLayer {
        lattice: lattice(SIDE, 1),
        eps_r,
    }
}

fn stack<'a>(layers: &[StackLayer], laws: &[&'a dyn GenerationRate]) -> Stack<'a> {
    Stack::new(
        layers,
        NeighbourRule::Face,
        laws,
        VOLTAGE,
        TEMPERATURE,
        f64::INFINITY,
    )
    .unwrap()
}

#[test]
fn separate_identical_laws_reproduce_the_shared_law_bit_for_bit() {
    let layers = [
        one_cell(8.0),
        StackLayer {
            lattice: lattice(SIDE, 4),
            eps_r: 4.0,
        },
    ];
    let shared = power_law();
    let (a, b) = (power_law(), power_law());
    let s1 = stack(&layers, &[&shared, &shared]);
    let s2 = stack(&layers, &[&a, &b]);
    let r1 = run(&s1, 7, 0, 64).unwrap();
    let r2 = run(&s2, 7, 0, 64).unwrap();
    assert_eq!(r1, r2);
}

#[test]
fn two_identical_layers_with_their_own_laws_follow_the_product_rule() {
    // Same field in both layers, rate 2 N g: exponential, eta = 1 / (2 N g).
    let (a, b) = (power_law(), power_law());
    let st = stack(&[one_cell(8.0), one_cell(8.0)], &[&a, &b]);
    let g = rate_of(st.layer_fields()[0]);
    let eta_single = 1.0 / (f64::from(SIDE * SIDE) * g);
    let t: Vec<f64> = run(&st, STACK_SEED, 0, SAMPLES)
        .unwrap()
        .into_iter()
        .map(|s| s.t_bd.unwrap())
        .collect();
    let f = fit(&t, &[]).unwrap();
    assert!(f.beta_bounds.contains(1.0), "beta {:?}", f.beta_bounds);
    assert!(
        f.eta_bounds.contains(eta_single / 2.0),
        "eta {:?} vs {}",
        f.eta_bounds,
        eta_single / 2.0
    );
}

#[test]
fn a_layer_with_rate_zero_leaves_the_other_layer_alone() {
    let (live, dead) = (law(1.0), law(0.0));
    let st = stack(&[one_cell(8.0), one_cell(4.0)], &[&live, &dead]);
    let g0 = rate_of(st.layer_fields()[0]);
    let eta0 = 1.0 / (f64::from(SIDE * SIDE) * g0);
    let samples = run(&st, STACK_SEED, 0, SAMPLES).unwrap();
    assert!(samples.iter().all(|s| s.layer == Some(0)));
    let t: Vec<f64> = samples.iter().map(|s| s.t_bd.unwrap()).collect();
    let f = fit(&t, &[]).unwrap();
    assert!(f.beta_bounds.contains(1.0), "beta {:?}", f.beta_bounds);
    assert!(
        f.eta_bounds.contains(eta0),
        "eta {:?} vs {eta0}",
        f.eta_bounds
    );
}

#[test]
fn the_first_layer_to_fail_follows_the_competing_exponentials() {
    // Layer 0 is `ratio` times as ready to generate defects as layer 1.
    let mut previous = 0.0;
    for ratio in [0.1, 1.0, 10.0] {
        let (l0, l1) = (law(ratio), law(1.0));
        let st = stack(&[one_cell(8.0), one_cell(4.0)], &[&l0, &l1]);
        let f = st.layer_fields();
        let (r0, r1) = (ratio * rate_of(f[0]), rate_of(f[1]));
        let want = r0 / (r0 + r1);
        let n = SAMPLES as f64;
        let first = run(&st, STACK_SEED, 0, SAMPLES)
            .unwrap()
            .iter()
            .filter(|s| s.layer == Some(0))
            .count() as f64
            / n;
        let se = (want * (1.0 - want) / n).sqrt();
        assert!(
            (first - want).abs() < 4.0 * se,
            "ratio {ratio}: {first} vs {want}"
        );
        assert!(first > previous, "fraction must rise with the layer's rate");
        previous = first;
    }
}

#[test]
fn a_law_count_other_than_the_layer_count_is_refused() {
    let l = power_law();
    let layers = [one_cell(8.0), one_cell(4.0)];
    let d: &dyn GenerationRate = &l;
    for laws in [&[d][..], &[d, d, d][..]] {
        let r = Stack::new(
            &layers,
            NeighbourRule::Face,
            laws,
            VOLTAGE,
            TEMPERATURE,
            f64::INFINITY,
        );
        assert!(matches!(
            r,
            Err(StackError::LawCount { layers: 2, laws: n }) if n == laws.len()
        ));
    }
}

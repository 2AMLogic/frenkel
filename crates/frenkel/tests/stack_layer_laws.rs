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

/// Relative permittivities of the interfacial SiO2 layer (stoichiometric) and
/// of the high-k layer, as in stack #1 of Padovani and La Torraca 2023
/// (doi:10.1016/j.mee.2023.112080, Table 4) [read]. Only these two numbers
/// and the field division come from the paper; the rate laws are stubs.
const EPS_SIO2: f64 = 3.9;
const EPS_HIGH_K: f64 = 21.0;
/// Rate prefactor of the high-k stub law, 1/s at 1 GV/m, chosen so that the
/// first layer to fail changes along the sweep (assumed, not a measurement).
const HIGH_K_PREFACTOR: f64 = 200.0;

#[test]
fn bilayer_interlayer_sweep_matches_the_analytic_field_division() {
    // Consistency check, not a published reproduction: the paper's own
    // simulations come from a closed simulator and are not reference data
    // here (`docs/literature/sio2-high-k-bilayer.md`).
    // E_1 = V / [d1 + d2 eps1/eps2] for the SiO2 layer; E_2 = E_1 eps1/eps2.
    let d = common::A0;
    let (sio2, hk) = (law(1.0), law(HIGH_K_PREFACTOR));
    let mut previous = 2.0;
    let mut first = Vec::new();
    for n_sio2 in 1..=4_u32 {
        let layers = [
            StackLayer {
                lattice: lattice(SIDE, n_sio2),
                eps_r: EPS_SIO2,
            },
            one_cell(EPS_HIGH_K),
        ];
        let st = stack(&layers, &[&sio2, &hk]);
        let e0 = VOLTAGE / (f64::from(n_sio2) * d + d * EPS_SIO2 / EPS_HIGH_K);
        let e1 = e0 * EPS_SIO2 / EPS_HIGH_K;
        let f = st.layer_fields();
        assert!((f[0] - e0).abs() < 1e-6 * e0, "{n_sio2}: {} vs {e0}", f[0]);
        assert!((f[1] - e1).abs() < 1e-6 * e1, "{n_sio2}: {} vs {e1}", f[1]);
        let samples = run(&st, STACK_SEED, 0, SAMPLES).unwrap();
        let n = SAMPLES as f64;
        let frac = samples.iter().filter(|s| s.layer == Some(0)).count() as f64 / n;
        if n_sio2 == 1 {
            // Both layers one cell thick: competing exponentials, exact.
            let (r0, r1) = (rate_of(e0), HIGH_K_PREFACTOR * rate_of(e1));
            let want = r0 / (r0 + r1);
            let se = (want * (1.0 - want) / n).sqrt();
            assert!((frac - want).abs() < 4.0 * se, "{frac} vs {want}");
        }
        // A thicker SiO2 layer lowers both fields and needs more defects in
        // a column, so it fails first no more often.
        assert!(frac <= previous, "n_sio2 {n_sio2}: {frac} > {previous}");
        previous = frac;
        first.push(frac);
    }
    // The first layer to fail changes along the sweep.
    assert!(first[0] > 0.5, "{first:?}");
    assert!(first[3] < 0.5, "{first:?}");
}

#[test]
fn the_published_degradation_index_arithmetic_is_reproduced() {
    // DI = (F_BD,IL / F_BD,HK) (kappa_IL / kappa_HK), Padovani and La Torraca
    // 2023, eq. (6), Table 4 [read]: 0.7 for stack #1, 1.07 for stack #2.
    let di = |kappa_il: f64| (15.0 / 4.0) * kappa_il / 21.0;
    assert!((di(3.9) - 0.7).abs() < 0.01);
    assert!((di(6.0) - 1.07).abs() < 0.01);
    assert!(di(3.9) < 1.0 && di(6.0) > 1.0);
}

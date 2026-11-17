//! The two-layer weakest-link Monte Carlo against the product rule
//! `S_stack(t) = prod_i S_i(t)` (`docs/design/m8-stacks.md`, section 3).
//!
//! The reference is built from independent pieces, never from the stack's own
//! layer samples:
//!
//! - a layer one cell thick breaks down at its first defect, so its survival
//!   is exact: `S(t) = exp(-N g t)` for `N` columns and a constant per-cell
//!   rate `g` (section 4 of the note);
//! - a thicker layer has no closed form here (the column model of
//!   `docs/validation/percolation.md` is a bound), so its survival is that of
//!   a single-layer Monte Carlo under a **different seed** (a second,
//!   independent run of the integrator on the same layer).
//!
//! The rate law is a test stub, `rate = (E / 1 GV/m)^n` per second: a power
//! law in the field, not a physics model. Every number here is illustrative
//! and `assumed` (`docs/data-provenance.md`, "stack test inputs").

mod common;

use common::lattice;
use frenkel::integrator;
use frenkel::lattice::NeighbourRule;
use frenkel::stack::{run, Stack, StackLayer};
use frenkel::stack_validation::{
    bilayer, bilayer_result, power_law, rate_of, CURVATURE_MIN, SAMPLES, SIDE, SLOPE_TOL,
    STACK_SEED, TEMPERATURE, VOLTAGE, Z_MAX,
};
use frenkel::stats::weibull::fit;

#[test]
fn stack_survival_is_the_product_of_the_layer_survivals() {
    let r = bilayer_result().unwrap();
    assert!(r.max_z < Z_MAX, "max |z| = {}", r.max_z);
}

#[test]
fn the_bilayer_weibull_plot_is_curved_as_the_product_rule_says() {
    let r = bilayer_result().unwrap();
    // Curvature: a straight Weibull line would have equal slopes. The thin
    // layer alone has slope 1; the thick layer is steeper, and the stack
    // goes from one towards the other.
    assert!(r.slope_rise > CURVATURE_MIN, "rise {}", r.slope_rise);
    assert!(
        r.predicted_slope_rise > CURVATURE_MIN,
        "predicted rise {}",
        r.predicted_slope_rise
    );
    assert!(r.slope_gap < SLOPE_TOL, "slope gap {}", r.slope_gap);
}

#[test]
fn equal_layers_keep_the_slope_and_scale_eta_by_the_product_rule() {
    // Two identical one-cell layers carry the same field and each breaks
    // down at its first defect, so the stack is exponential (beta = 1) with
    // rate 2 N g: eta = 1 / (2 N g), half the single layer's.
    let law = power_law();
    let one = StackLayer {
        lattice: lattice(SIDE, 1),
        eps_r: 8.0,
    };
    let stack = Stack::new(
        &[one, one],
        NeighbourRule::Face,
        &[&law, &law],
        VOLTAGE,
        TEMPERATURE,
        f64::INFINITY,
    )
    .unwrap();
    let g = rate_of(stack.layer_fields()[0]);
    assert_eq!(g.to_bits(), rate_of(stack.layer_fields()[1]).to_bits());
    let eta_single = 1.0 / (f64::from(SIDE * SIDE) * g);
    let t: Vec<f64> = run(&stack, STACK_SEED, 0, SAMPLES)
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
    assert!(!f.eta_bounds.contains(eta_single));
}

#[test]
fn a_layer_that_does_not_break_down_censors_correctly() {
    // End the stress inside the distribution: some samples break down in
    // some layer, some in none.
    let law = power_law();
    let layers = bilayer();
    let end = 0.25;
    let stack = Stack::new(
        &layers,
        NeighbourRule::Face,
        &[&law, &law],
        VOLTAGE,
        TEMPERATURE,
        end,
    )
    .unwrap();
    let rs = run(&stack, STACK_SEED, 0, 500).unwrap();
    let (mut censored, mut broke) = (0, 0);
    for s in &rs {
        let times: Vec<f64> = s.layer_results.iter().filter_map(|r| r.t_bd).collect();
        assert!(times.iter().all(|&t| t <= end));
        match s.t_bd {
            None => {
                assert!(times.is_empty() && s.layer.is_none());
                censored += 1;
            }
            Some(t) => {
                assert_eq!(
                    t.to_bits(),
                    times
                        .iter()
                        .copied()
                        .fold(f64::INFINITY, f64::min)
                        .to_bits()
                );
                assert_eq!(s.layer_results[s.layer.unwrap()].t_bd, Some(t));
                broke += 1;
            }
        }
    }
    assert!(
        censored > 0 && broke > 0,
        "{censored} censored, {broke} broke"
    );
}

#[test]
fn a_one_layer_stack_is_the_plain_integrator_run() {
    let law = power_law();
    let layers = [StackLayer {
        lattice: lattice(SIDE, 4),
        eps_r: 4.0,
    }];
    let stack = Stack::new(
        &layers,
        NeighbourRule::Face,
        &[&law],
        VOLTAGE,
        TEMPERATURE,
        f64::INFINITY,
    )
    .unwrap();
    let a = run(&stack, STACK_SEED, 0, 200).unwrap();
    let problems = stack.problems().unwrap();
    let b = integrator::run(&problems[0], STACK_SEED, 0, 200).unwrap();
    for (x, y) in a.iter().zip(&b) {
        assert_eq!(x.t_bd.unwrap().to_bits(), y.t_bd.unwrap().to_bits());
        assert_eq!(x.layer_results[0], *y);
    }
}

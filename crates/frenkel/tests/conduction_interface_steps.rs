//! Potential steps at internal interfaces (#471; origin #460).
//!
//! All inputs are illustrative (`Source::Assumed`, `docs/data-provenance.md`),
//! not material data. The tests pin the convention of
//! `docs/design/m4-conduction.md` ("Interface steps"): bit-identity for no or
//! zero steps, the identity with offsets plus an electrode shift, the mirror,
//! and the refusals.

mod common;

use common::{lattice, p, rel};
use frenkel::conduction::stack::{Drive, SeriesCircuit, StackIv, StackState};
use frenkel::conduction::{
    Conduction, ConductionError, ConductionLayer, DirectTunnelling, ElectrodeOffsets,
    InterfaceSteps, PotentialProfile,
};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE};
use frenkel::fields::{solve_stack_uncharged, Layer};
use frenkel::parameter::{Parameter, Source};

const Q: f64 = ELEMENTARY_CHARGE.value();
const M0: f64 = ELECTRON_MASS.value();

fn layer(nm: f64, eps: f64, phi: f64, m: f64) -> ConductionLayer {
    ConductionLayer::from_ev(
        Layer::new(nm * 1e-9, eps),
        phi,
        Source::Assumed,
        m,
        Source::Assumed,
    )
    .unwrap()
}

fn steps(ev: &[f64]) -> InterfaceSteps {
    let v: Vec<(f64, Source)> = ev.iter().map(|&e| (e, Source::Assumed)).collect();
    InterfaceSteps::from_ev(&v).unwrap()
}

fn offs(o: f64, f: f64) -> ElectrodeOffsets {
    ElectrodeOffsets::from_ev(o, Source::Assumed, f, Source::Assumed).unwrap()
}

fn stack(layers: Vec<ConductionLayer>) -> StackIv {
    let nz = layers.iter().map(|l| l.layer().thickness).sum::<f64>() / 1e-9;
    let mechanisms: Vec<Box<dyn Conduction>> = vec![Box::new(
        DirectTunnelling::new(p(5.0 * Q, "J"), p(M0, "kg")).unwrap(),
    )];
    let circuit = SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).unwrap();
    StackIv::new(
        layers,
        lattice(2, nz.round() as u32),
        mechanisms,
        300.0,
        circuit,
    )
    .unwrap()
}

const FRESH: StackState<'static> = StackState {
    defects: &[],
    spot: None,
};

fn current(iv: &StackIv, v: f64) -> f64 {
    iv.solve(&FRESH, Drive::Voltage(v)).unwrap().i_total
}

fn three() -> Vec<ConductionLayer> {
    vec![
        layer(3.0, 7.0, 3.5, 0.5),
        layer(2.0, 20.0, 1.0, 0.3),
        layer(1.0, 3.9, 0.5, 0.3),
    ]
}

fn profile(
    layers: &[ConductionLayer],
    v: f64,
    e: Option<&ElectrodeOffsets>,
    s: Option<&InterfaceSteps>,
) -> PotentialProfile {
    if e.is_none() && s.is_none() {
        return common::profile(layers, v);
    }
    let geo: Vec<Layer> = layers.iter().map(ConductionLayer::layer).collect();
    let sol = solve_stack_uncharged(&geo, v).unwrap();
    match (e, s) {
        (_, Some(s)) => PotentialProfile::with_interface_steps(layers, &sol, e, s).unwrap(),
        (Some(e), None) => PotentialProfile::with_electrodes(layers, &sol, e).unwrap(),
        (None, None) => unreachable!("handled above"),
    }
}

#[test]
fn zero_steps_reproduce_the_present_profile_bit_for_bit() {
    let zero = steps(&[0.0, 0.0]);
    let e = offs(0.3, 0.9);
    for v in [-4.0, -0.5, 0.0, 0.5, 4.0] {
        let ls = three();
        assert_eq!(
            profile(&ls, v, None, Some(&zero)),
            profile(&ls, v, None, None)
        );
        assert_eq!(
            profile(&ls, v, Some(&e), Some(&zero)),
            profile(&ls, v, Some(&e), None)
        );
        let (a, b) = (
            stack(three()).with_interface_steps(zero.clone()).unwrap(),
            stack(three()),
        );
        assert_eq!(current(&a, v).to_bits(), current(&b, v).to_bits());
        assert_eq!(a.injection(&FRESH, v), b.injection(&FRESH, v));
    }
}

#[test]
fn an_empty_step_list_on_one_layer_is_the_electrode_description() {
    // A single layer has no internal interface; its electrode interfaces are
    // `ElectrodeOffsets`, and the step list is empty.
    let one = || vec![layer(4.0, 3.9, 3.0, 0.5)];
    let e = offs(0.2, 0.7);
    for v in [-3.0, 3.0] {
        let a = stack(one())
            .with_electrodes(e)
            .with_interface_steps(steps(&[]))
            .unwrap();
        let b = stack(one()).with_electrodes(e);
        assert_eq!(current(&a, v).to_bits(), current(&b, v).to_bits());
        assert_eq!(a.injection(&FRESH, v), b.injection(&FRESH, v));
    }
}

#[test]
fn a_step_is_an_offset_beyond_it_and_a_matching_far_electrode_shift() {
    // Steps [s] with electrodes (wo, wf) describe the same stack as no steps,
    // layer 1 offset raised by s and the far electrode shift lowered by s.
    let (s, wo, wf) = (0.6, 0.1, 0.4);
    let two = |d1: f64| vec![layer(3.0, 7.0, 3.0, 0.5), layer(2.0, 12.0, 2.0 + d1, 0.4)];
    for v in [-3.5, -1.0, 1.0, 3.5] {
        let with_step = stack(two(0.0))
            .with_electrodes(offs(wo, wf))
            .with_interface_steps(steps(&[s]))
            .unwrap();
        let folded = stack(two(s)).with_electrodes(offs(wo, wf - s));
        let (a, b) = (current(&with_step, v), current(&folded, v));
        assert!(rel(a, b) <= 1e-9, "V={v}: {a} vs {b}");
        let (ia, ib) = (
            with_step.injection(&FRESH, v).unwrap(),
            folded.injection(&FRESH, v).unwrap(),
        );
        for (x, y) in ia.layer_energy.iter().zip(&ib.layer_energy) {
            assert!((x - y).abs() <= 1e-9 * Q, "V={v}: {x} vs {y}");
        }
        assert!(rel(ia.flux, ib.flux) <= 1e-9);
    }
}

#[test]
fn the_electrode_barriers_do_not_depend_on_the_steps() {
    let e = offs(0.3, 0.9);
    let ls = three();
    let pr = profile(&ls, 2.0, Some(&e), Some(&steps(&[0.5, -0.7])));
    let seg = pr.segments();
    let d0 = ls[0].affinity_offset().value();
    let d2 = ls[2].affinity_offset().value();
    // Far end: U(L) = dE + w_far (Fermi level 0). Origin: U(0) + qV = dE + w_o.
    assert!(rel(seg[2].u_end, d2 + 0.9 * Q) <= 1e-12);
    assert!(rel(seg[0].u_start + 2.0 * Q, d0 + 0.3 * Q) <= 1e-12);
}

#[test]
fn a_step_moves_the_cathode_barrier_and_the_delivered_energy_by_its_sign() {
    let two = || vec![layer(3.0, 7.0, 3.0, 0.5), layer(3.0, 7.0, 3.0, 0.5)];
    let base = stack(two());
    // A positive step raises U beyond the interface, so a carrier entering
    // layer 1 from layer 0 (V < 0, cathode at z = 0) is delivered less energy
    // above the band edge it enters (`layer_energy[0]`, the anode-side
    // interface of layer 0).
    let up = stack(two()).with_interface_steps(steps(&[0.5])).unwrap();
    let dn = stack(two()).with_interface_steps(steps(&[-0.5])).unwrap();
    let e = |iv: &StackIv, v: f64| iv.injection(&FRESH, v).unwrap();
    assert!(e(&up, -6.0).layer_energy[0] < e(&base, -6.0).layer_energy[0]);
    assert!(e(&dn, -6.0).layer_energy[0] > e(&base, -6.0).layer_energy[0]);
    // Current changes with the step: the cathode barrier is not the same.
    assert!(current(&up, 6.0) != current(&base, 6.0));
    assert!(current(&up, -6.0) != current(&base, -6.0));
}

#[test]
fn mirror_reversed_stack_reversed_re_signed_steps_and_reversed_bias() {
    let (wo, wf) = (0.2, 0.7);
    let s = [0.45, -0.3];
    let fwd = stack(three())
        .with_electrodes(offs(wo, wf))
        .with_interface_steps(steps(&s))
        .unwrap();
    let mut rev_layers = three();
    rev_layers.reverse();
    let rs: Vec<f64> = s.iter().rev().map(|x| -x).collect();
    let rev = stack(rev_layers)
        .with_electrodes(offs(wf, wo))
        .with_interface_steps(steps(&rs))
        .unwrap();
    for v in [1.5, 3.0, 5.0] {
        let (a, b) = (current(&fwd, v), current(&rev, -v));
        assert!(rel(a, -b) <= 1e-6, "V={v}: {a} vs {b}");
        let (ia, ib) = (
            fwd.injection(&FRESH, v).unwrap(),
            rev.injection(&FRESH, -v).unwrap(),
        );
        assert!(rel(ia.flux, ib.flux) <= 1e-6);
        let n = ia.layer_energy.len();
        for k in 0..n {
            let (x, y) = (ia.layer_energy[k], ib.layer_energy[n - 1 - k]);
            assert!((x - y).abs() <= 1e-6 * Q, "V={v} k={k}: {x} vs {y}");
        }
        let (a, b) = (current(&fwd, -v), current(&rev, v));
        assert!(rel(a, -b) <= 1e-6, "V={}: {a} vs {b}", -v);
    }
}

#[test]
fn a_wrong_count_a_non_finite_step_and_a_wrong_unit_are_refused() {
    let ls = three();
    let geo: Vec<Layer> = ls.iter().map(ConductionLayer::layer).collect();
    let sol = solve_stack_uncharged(&geo, 1.0).unwrap();
    for bad in [steps(&[]), steps(&[0.1]), steps(&[0.1, 0.2, 0.3])] {
        assert!(matches!(
            PotentialProfile::with_interface_steps(&ls, &sol, None, &bad),
            Err(ConductionError::InterfaceStepCount { interfaces: 2, .. })
        ));
        assert!(stack(three()).with_interface_steps(bad).is_err());
    }
    // One layer takes none.
    assert!(stack(vec![layer(4.0, 3.9, 3.0, 0.5)])
        .with_interface_steps(steps(&[0.1]))
        .is_err());
    assert!(matches!(
        InterfaceSteps::from_ev(&[(f64::NAN, Source::Assumed)]),
        Err(ConductionError::InvalidAffinityOffset(_))
    ));
    let wrong: Parameter = p(1.0, "V");
    assert!(matches!(
        InterfaceSteps::new(vec![wrong]),
        Err(ConductionError::WrongUnit(_))
    ));
}

#[test]
fn zero_bias_has_no_current_with_steps() {
    let iv = stack(three())
        .with_interface_steps(steps(&[0.5, -0.8]))
        .unwrap();
    assert_eq!(current(&iv, 0.0), 0.0);
}

//! Polarity dependence against published stack data (#443; parent #439).
//!
//! **Not a reproduction of any published number.** The source texts
//! (J. D. Casperson, PhD thesis, Caltech 2004; S. Verma, PhD dissertation,
//! Stanford 2010) could not be read for this issue, so no quoted value is
//! used and nothing is calibrated to one. This file asserts only what does not
//! need the source: the direction and the unit-free structure of the model's
//! polarity dependence. `docs/validation/polarity-stack-data.md` records what
//! was and was not compared. Every stack, barrier, mass, permittivity and
//! voltage below is illustrative (`Source::Assumed`), not material data
//! (`docs/data-provenance.md`).

mod common;

use common::{lattice, p, rel};
use frenkel::conduction::stack::{Drive, SeriesCircuit, StackIv, StackState};
use frenkel::conduction::{Conduction, ConductionLayer, DirectTunnelling, ElectrodeOffsets};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE};
use frenkel::fields::Layer;
use frenkel::kinetics::injection_energy::InjectionEnergy;
use frenkel::kinetics::{Drive as KDrive, GenerationRate};
use frenkel::parameter::Source;

const Q: f64 = ELEMENTARY_CHARGE.value();
const M0: f64 = ELECTRON_MASS.value();
const T: f64 = 300.0;

/// A layer of `nm` nm with relative permittivity `eps`, barrier `phi` eV and
/// mass `m` m0.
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
        T,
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

/// Slope of `-ln(I / V^2)` against `1 / |V|` between two voltages of one sign
/// (the Fowler-Nordheim form with `V` for `E`, so the slope is in V and only
/// ratios of it are used). Positive in the field-emission regime.
fn fn_slope(iv: &StackIv, v1: f64, v2: f64) -> f64 {
    let y = |v: f64| (current(iv, v) / (v * v)).abs().ln();
    -(y(v2) - y(v1)) / (1.0 / v2.abs() - 1.0 / v1.abs())
}

/// Ratio of the slope at positive `V` to that at negative `V`, over the same
/// `|V|` range (6 to 9 V, above every barrier below, in the field-emission
/// regime).
fn polarity_ratio(iv: &StackIv) -> f64 {
    fn_slope(iv, 6.0, 9.0) / fn_slope(iv, -6.0, -9.0)
}

/// Three layers of different barrier, mass and permittivity.
fn three_layer() -> Vec<ConductionLayer> {
    vec![
        layer(3.0, 7.0, 3.5, 0.5),
        layer(2.0, 20.0, 1.0, 0.3),
        layer(1.0, 3.9, 0.5, 0.3),
    ]
}

#[test]
fn a_symmetric_stack_has_no_polarity_dependence() {
    let single = stack(vec![layer(4.0, 3.9, 3.0, 0.5)]);
    let r = polarity_ratio(&single);
    assert!(r.is_finite() && r > 0.0);
    assert!(rel(r, 1.0) <= 1e-9, "ratio {r}");
}

#[test]
fn an_asymmetric_stack_has_a_polarity_dependent_slope() {
    let r = polarity_ratio(&stack(three_layer()));
    assert!(r.is_finite() && r > 0.0, "ratio {r}");
    // The slopes differ between polarities by far more than rounding. No
    // magnitude is asserted: the published ratios are not available.
    assert!((r - 1.0).abs() > 1e-2, "ratio {r}");
}

#[test]
fn reversing_the_layer_order_inverts_the_slope_ratio() {
    // Mirror symmetry: the stack read from the other electrode, driven with
    // the other sign, is the same circuit. In the published stacks the
    // ordering of the two polarities flips between the Si3N4-based and the
    // HfO2-based three-layer stack; this is the structural part of that.
    let mut rev = three_layer();
    rev.reverse();
    let (a, b) = (
        polarity_ratio(&stack(three_layer())),
        polarity_ratio(&stack(rev)),
    );
    assert!(rel(a * b, 1.0) <= 1e-6, "{a} * {b}");
    assert!((a - 1.0) * (b - 1.0) < 0.0, "directions must be opposite");
}

#[test]
fn unequal_electrodes_break_the_symmetry_of_one_layer() {
    let offs =
        |o: f64, f: f64| ElectrodeOffsets::from_ev(o, Source::Assumed, f, Source::Assumed).unwrap();
    let one = || stack(vec![layer(4.0, 3.9, 3.0, 0.5)]);
    let a = polarity_ratio(&one().with_electrodes(offs(0.0, 0.8)));
    let b = polarity_ratio(&one().with_electrodes(offs(0.8, 0.0)));
    assert!((a - 1.0).abs() > 1e-2, "ratio {a}");
    assert!(rel(a * b, 1.0) <= 1e-6, "{a} * {b}");
}

/// Per-layer generation rates of the polarity-dependent law (#444) at `v`.
fn layer_rates(iv: &StackIv, v: f64) -> Vec<f64> {
    let inj = iv.injection(&FRESH, v).unwrap();
    let law = InjectionEnergy::new();
    inj.layer_energy
        .iter()
        .map(|&e| {
            law.rate(
                &KDrive::new(T)
                    .with_carrier_energy(e)
                    .with_injected_flux(inj.flux),
            )
        })
        .collect()
}

#[test]
fn bilayer_defect_growth_under_one_polarity_is_positive_and_polarity_dependent() {
    // Sign of the growth only. Whether it is the sign a measurement shows is
    // not checked: the dissertation was not read (see the validation note).
    let bilayer = stack(vec![layer(2.0, 3.9, 3.0, 0.5), layer(2.0, 20.0, 1.5, 0.3)]);
    let pos = layer_rates(&bilayer, 4.0);
    let neg = layer_rates(&bilayer, -4.0);
    for r in pos.iter().chain(neg.iter()) {
        assert!(r.is_finite() && *r >= 0.0, "rate {r}");
    }
    // Stress of either one polarity generates defects somewhere.
    assert!(pos.iter().any(|&r| r > 0.0), "{pos:?}");
    assert!(neg.iter().any(|&r| r > 0.0), "{neg:?}");
    // The two polarities do not generate alike.
    assert!(
        pos.iter().zip(&neg).any(|(a, b)| rel(*a, *b) > 1e-2),
        "{pos:?} vs {neg:?}"
    );
    // Growth rises with the stress magnitude, for each polarity.
    for sign in [1.0, -1.0] {
        let lo = layer_rates(&bilayer, sign * 3.0);
        let hi = layer_rates(&bilayer, sign * 5.0);
        assert!(
            lo.iter().sum::<f64>() < hi.iter().sum::<f64>(),
            "{lo:?} vs {hi:?}"
        );
    }
}

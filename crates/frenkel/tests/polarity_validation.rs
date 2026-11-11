//! Polarity dependence against published stack data (#443; parent #439).
//!
//! The first five tests assert the direction and the unit-free structure of
//! the model's polarity dependence on illustrative stacks (`Source::Assumed`,
//! `docs/data-provenance.md`); they need no source. The last compares the
//! model with the Fowler-Nordheim slopes of J. D. Casperson, PhD thesis,
//! Caltech 2004, Figs. 4.7 and 4.10, read from the thesis PDF, and pins a
//! **negative result**: the model does not reproduce the published direction.
//! S. Verma, PhD dissertation, Stanford 2010, was read too; its polarity
//! observation (Fig. 4.7) is a Si/SiO2 interface-state result under hole
//! injection that the model cannot express, so it has no test.
//! `docs/validation/polarity-stack-data.md` records both readings and what was
//! and was not compared. Nothing was calibrated to a published number.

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
    // Sign of the growth only, on an assumed bilayer. It is not the sign
    // Verma measured (interface states grew under erase and not under program
    // on a single SiO2 layer, by hole injection that the model does not
    // have): see the validation note.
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

// ---------------------------------------------------------------------------
// Comparison with Casperson (2004), Figs. 4.7 and 4.10 (#443, criterion 1).
//
// Source, read from the PDF at thesis.caltech.edu/2079 (printed pp. 87 and 92):
// the slope `E_o` of `log(J / E^2)` against `1 / E` (unit V/m, the axis of
// Fig. 4.6 being `1 / E` in m/V; the logarithm base is not stated, which a
// ratio does not need) for electrons injected from the Al gate and from the
// n+-Si substrate:
//
//   Si3N4 / Al2O3 / Si3N4:  Al injects 8.9e9, Si injects 1.7e9  (ratio 5.2)
//   HfO2 / Al2O3 / HfO2:    Al injects 8.1e9, Si injects 1.5e9  (ratio 5.4)
//
// The figures label the columns "-bias" and "+bias". The Je arrows of the
// schematics show the Al gate injecting under -bias in Fig. 4.7 and under
// +bias in Fig. 4.10 (the stacks are drawn mirror-wise), so the ratio is
// taken per injecting electrode, not per sign of the label. The pass rule of
// the issue: same direction and the same order of magnitude, with no tuning.
// Every model parameter below is fixed before the run; the offsets are a
// declared set, all of which are checked.
//
// Inputs from the thesis: dielectric constants and conduction-band offsets
// from Si, Table 2.1 (Si3N4 7.6 and 2.4 eV; Al2O3 9 and 2.8 eV; HfO2 40 and
// 1.5 eV); the Si3N4 stack's nominal 4 / 4 / 4 nm (Figs. 4.8-4.9); the HfO2
// stack's 6 / 6 / 6 nm (Table 3.2, sample 6, the thickness of the Agere
// three-layer HfO2 stack; the figure does not give it). Assumed: the
// effective mass 0.3 m0 in every layer, the bias range 5.5 to 8.8 V (the
// range marked on Fig. 4.6, used for both stacks) and the Al-side electrode
// offsets.
// ---------------------------------------------------------------------------

/// `E_o` ratio of the published stacks: slope for Al injection over slope for
/// Si injection (Figs. 4.7 and 4.10).
const SI3N4_STACK_RATIO: f64 = 8.9e9 / 1.7e9;
const HFO2_STACK_RATIO: f64 = 8.1e9 / 1.5e9;

/// Slope for injection from the electrode at `z = L` over the slope for
/// injection from the `z = 0` electrode. The `z = 0` electrode is the Al
/// gate; positive `V` puts it at the higher potential, so electrons come
/// from the far (Si) end.
fn si_over_al_slope(iv: &StackIv) -> f64 {
    fn_slope(iv, 5.5, 8.8) / fn_slope(iv, -5.5, -8.8)
}

fn casperson_stack(nm: f64, layers: [(f64, f64); 3]) -> Vec<ConductionLayer> {
    layers
        .iter()
        .map(|&(eps, phi)| layer(nm, eps, phi, 0.3))
        .collect()
}

/// **Negative result, pinned.** The pass rule of the issue is the same
/// direction and the same order of magnitude as the thesis, i.e. a model
/// `Al / Si` slope ratio above 1 and near 5. With the parameters above and the
/// declared Al-side offsets the model gives 0.77 to 0.97, the wrong direction,
/// for both stacks. Nothing was tuned to change that. This test records the
/// outcome so a change to the model or to the slope convention that alters it
/// is noticed; if it starts to fail, re-read the validation note and update it
/// rather than loosening the assertion.
#[test]
fn casperson_polarity_ratios_are_not_reproduced() {
    // Al-side offset relative to the Si side, eV (assumed, three values).
    let offsets = [0.4, 0.8, 1.6];
    let stacks = [
        (
            "Si3N4/Al2O3/Si3N4",
            casperson_stack(4.0, [(7.6, 2.4), (9.0, 2.8), (7.6, 2.4)]),
            SI3N4_STACK_RATIO,
        ),
        (
            "HfO2/Al2O3/HfO2",
            casperson_stack(6.0, [(40.0, 1.5), (9.0, 2.8), (40.0, 1.5)]),
            HFO2_STACK_RATIO,
        ),
    ];
    for (name, layers, published) in stacks {
        assert!(published > 1.0, "published Al/Si ratio of {name}");
        for off in offsets {
            let iv = stack(layers.clone()).with_electrodes(
                ElectrodeOffsets::from_ev(off, Source::Assumed, 0.0, Source::Assumed).unwrap(),
            );
            let al_over_si = 1.0 / si_over_al_slope(&iv);
            assert!(
                al_over_si.is_finite() && al_over_si > 0.0,
                "{name} {off} eV: {al_over_si}"
            );
            // Wrong direction: the thesis has the Al-injection slope above
            // the Si-injection slope.
            assert!(
                al_over_si < 1.0,
                "{name} {off} eV: model {al_over_si}, published {published}"
            );
        }
    }
}

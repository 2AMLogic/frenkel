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
//! injection. Since #470 the model has hole conduction, and the last test
//! repeats that comparison (a second negative result).
//! `docs/validation/polarity-stack-data.md` records both readings and what was
//! and was not compared. Nothing was calibrated to a published number.

mod common;

use common::{lattice, p, rel};
use frenkel::conduction::stack::{Drive, SeriesCircuit, StackIv, StackState};
use frenkel::conduction::{
    Conduction, ConductionLayer, DirectTunnelling, DtQuadrature, ElectrodeOffsets,
};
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

/// The stack of `layers` with one [`DirectTunnelling`] mechanism whose energy
/// window is `window_kt` (in units of `k_B T` above the cathode Fermi level).
///
/// The window is the quadrature cut-off of #521, not a physical parameter. It
/// is settable here because the Casperson comparison below fits slopes from
/// two branches driven at different acting bias, and the 40 kT truncation
/// error grows as the acting bias falls, so it does not cancel in the ratio:
/// #544 measured a 15 % effect on one column of one stack. Passing the window
/// explicitly also pins the recorded numbers against a future change of
/// `DirectTunnelling::new`'s default (#521, PR #522). See
/// `CASPERSON_WINDOW_KT` for which columns move and by how much.
fn stack_with_window(layers: Vec<ConductionLayer>, window_kt: f64) -> StackIv {
    let nz = layers.iter().map(|l| l.layer().thickness).sum::<f64>() / 1e-9;
    let mechanisms: Vec<Box<dyn Conduction>> = vec![Box::new(
        DirectTunnelling::new(p(5.0 * Q, "J"), p(M0, "kg"))
            .unwrap()
            .with_quadrature(DtQuadrature {
                window_kt,
                ..DtQuadrature::default()
            })
            .unwrap(),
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

/// The stack of `layers` at the default energy window of [`DtQuadrature`].
fn stack(layers: Vec<ConductionLayer>) -> StackIv {
    stack_with_window(layers, DtQuadrature::default().window_kt)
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

/// Energy window of both Casperson comparisons below, in `k_B T` (#544).
///
/// Measured, not assumed. The default 40 is *not* converged for the HfO2
/// stack: raising the window to 80 moves the applied-bias ratio at d = 1.6 eV
/// by 15 % (0.769 to 0.884), because that fit drives its two branches at
/// unequal acting bias and the low-`|V_eff|` branch reaches 3.9 V, where the
/// 40 kT cut-off (1.03 eV at 300 K) truncates the supply below the 1.5 eV
/// HfO2 face barrier. All 18 recorded values are identical to six significant
/// figures at 80, 120, 240 and 480 kT, so this is converged with margin; 120
/// is #521's converged value. The Si3N4 stack is already converged at 40.
///
/// `docs/validation/polarity-stack-data.md` records the comparison. Setting
/// it here through `with_quadrature` also pins these numbers against a change
/// to `DirectTunnelling::new`'s default window (#521, PR #522).
const CASPERSON_WINDOW_KT: f64 = 120.0;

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
/// declared Al-side offsets the model gives 0.78 to 0.97, the wrong direction,
/// for both stacks. Nothing was tuned to change that. This test records the
/// outcome so a change to the model or to the slope convention that alters it
/// is noticed; if it starts to fail, re-read the validation note and update it
/// rather than loosening the assertion.
///
/// The ratios are taken at `CASPERSON_WINDOW_KT`, not at the default window
/// (#546): the default 40 kT is not converged for the HfO2 stack, so this
/// test and the #460 repeat below now record the same quantity at the same
/// window and their applied-bias columns agree cell for cell. The binding
/// case for the `al_over_si < 1.0` assertion is Si3N4 at d = 0.4 eV, which
/// the window does not move: 0.971680, a margin of 2.83 %.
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
            let iv = stack_with_window(layers.clone(), CASPERSON_WINDOW_KT).with_electrodes(
                ElectrodeOffsets::from_ev(off, Source::Assumed, 0.0, Source::Assumed).unwrap(),
            );
            let al_over_si = 1.0 / si_over_al_slope(&iv);
            println!("{name} x={off}: electrode/applied {al_over_si:.6}");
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

// ---------------------------------------------------------------------------
// Repeat of the Casperson comparison under the two open explanations (#460).
//
// (a) Slope convention. `V_fb = (at_origin - at_far_end) / q` is the
//     flat-band shift of `ElectrodeOffsets`. `PotentialProfile::build` adds
//     the built-in part as a separate uncharged solve at `-V_fb`
//     (`rise_bi / q` with `rise_bi = at_far_end - at_origin` and no interface
//     steps), and the applied part is the uncharged solve at `V`; both are
//     linear in the voltage and add, so the bias that acts on the stack is
//     `V_eff = V - V_fb`. The "corrected" slope is fitted against `V_eff`
//     over the same 5.5 to 8.8 V window, i.e. each point is solved at
//     `V = V_eff + V_fb`; the "applied" slope is the one of the test above
//     (fitted against `V`). The sum is pinned by
//     `electrode_offsets_set_the_interface_barriers_and_keep_the_fermi_levels`
//     (`crates/frenkel/tests/conduction_stack.rs`), which has `V_fb = -0.5 V`
//     at `V = 1 V` and asserts a rise of `q(V - V_fb)` = 1.5 eV.
// (b) Where the asymmetry sits. Electrode offsets are zero and the Al2O3
//     layer is split into two halves of equal thickness whose barriers differ:
//     the half at the Al gate (`z = 0`) is `2.8 + d / 2` eV and the other
//     `2.8 - d / 2` eV, d in {0.4, 0.8, 1.6} eV, so the mean is the Table 2.1
//     value. The fitted 6.8 / 5.2 eV of Fig. 4.9 are not used (their
//     polarity difference is what is being explained). With `V_fb = 0` the
//     two conventions coincide, and only one slope is computed.
// Inputs, the bias window and the pass rule are those of the test above and
// were fixed before the run; nothing is tuned. The quadrature energy window
// is not the one above: it is `CASPERSON_WINDOW_KT`, set because the default
// is not converged for the HfO2 stack (#544).
// ---------------------------------------------------------------------------

/// Slope of `-ln(I / V_eff^2)` against `1 / |V_eff|` between `|V_eff|` of `v1`
/// and `v2`, the stack being driven at `V = V_eff + v_fb`, so that the bias
/// acting on the stack (`V - V_fb`, see above) is `V_eff`.
fn fn_slope_eff(iv: &StackIv, v_fb: f64, v1: f64, v2: f64) -> f64 {
    let y = |v_eff: f64| (current(iv, v_eff + v_fb) / (v_eff * v_eff)).abs().ln();
    -(y(v2) - y(v1)) / (1.0 / v2.abs() - 1.0 / v1.abs())
}

/// Al-injection slope over Si-injection slope, fitted against `V_eff`.
fn al_over_si_corrected(iv: &StackIv, v_fb: f64) -> f64 {
    fn_slope_eff(iv, v_fb, -5.5, -8.8) / fn_slope_eff(iv, v_fb, 5.5, 8.8)
}

/// The Casperson stacks with the Al2O3 layer split in two (see above).
fn split_al2o3(nm: f64, outer: (f64, f64), d: f64) -> Vec<ConductionLayer> {
    let (eps, phi) = outer;
    vec![
        layer(nm, eps, phi, 0.3),
        layer(nm / 2.0, 9.0, 2.8 + d / 2.0, 0.3),
        layer(nm / 2.0, 9.0, 2.8 - d / 2.0, 0.3),
        layer(nm, eps, phi, 0.3),
    ]
}

/// The 2x2 result, as measured (see the validation note), pinned: with the
/// electrode offsets the applied-bias convention gives a ratio below 1 (the
/// wrong direction) while the flat-band-corrected one gives 1.09 to 1.66, the
/// published direction; the in-layer asymmetry also gives the published
/// direction with a ratio of 1.08 to 1.25. Neither reaches the published 5.2
/// and 5.4, so both corrected ratios are bounded below half of it. If this
/// fails, update the note rather than loosening the bounds.
///
/// All numbers are taken at `CASPERSON_WINDOW_KT`, not at the default window.
///
/// **Measured 2026-11-14 (#544).** The corrected column was suspected of
/// carrying a 40 kT truncation artifact, because under this convention the
/// two branches are solved at *applied* biases that differ by `2 V_fb`. It
/// does not: against the converged window the six corrected ratios move by at
/// most 0.32 %, so the growth with d is a property of the comparison and not
/// of the quadrature. What distinguishes the two conventions is the acting
/// bias `V_eff` each holds its branches at: the corrected fit keeps both at
/// `|V_eff|` of 5.5 to 8.8 V by construction, and the measured window
/// sensitivity of the ratio over that range is at most 0.32 %. That is a
/// bound on the ratio, not a cancellation — in the one per-branch pair
/// measured (HfO2, d = 1.6 eV) the two branches sit in the same window and
/// still do not move together, the positive one (the ratio's denominator)
/// falling 0.321 % from `2.061552e2` to `2.054935e2` and the negative one
/// unmoved at `3.216257e2` to seven figures, so the whole of the ratio's
/// +0.322 % is that one branch's move. The applied-bias fit is the exposed
/// one — its branches sit at `|V_eff|` of `5.5 - d` to `8.8 - d` and
/// `5.5 + d` to `8.8 + d` — and its HfO2 column did move, by 0.95 %, 2.83 %
/// and 14.9 % (each referred to its 40 kT value, as in the note), all of it
/// in the low-`|V_eff|` branch. The previously recorded HfO2 applied values
/// 0.93 / 0.88 / 0.77 are therefore withdrawn in favour of
/// 0.94 / 0.90 / 0.88; the Si3N4 stack is unchanged to six figures at every
/// window tried. `casperson_polarity_ratios_are_not_reproduced` was
/// re-recorded at `CASPERSON_WINDOW_KT` under #546 and now reproduces this
/// applied-bias column exactly, so the withdrawn figures survive here as the
/// 40 kT measurement that motivated the pin, not as a live record.
#[test]
fn casperson_ratios_under_convention_and_asymmetry_placement() {
    let stacks = [
        ("Si3N4/Al2O3/Si3N4", 4.0, (7.6, 2.4), SI3N4_STACK_RATIO),
        ("HfO2/Al2O3/HfO2", 6.0, (40.0, 1.5), HFO2_STACK_RATIO),
    ];
    for (name, nm, outer, published) in stacks {
        for x in [0.4, 0.8, 1.6] {
            // Offsets at the electrode, both conventions.
            let layers = casperson_stack(nm, [(outer.0, outer.1), (9.0, 2.8), (outer.0, outer.1)]);
            let iv = stack_with_window(layers, CASPERSON_WINDOW_KT).with_electrodes(
                ElectrodeOffsets::from_ev(x, Source::Assumed, 0.0, Source::Assumed).unwrap(),
            );
            let applied = 1.0 / si_over_al_slope(&iv);
            let corrected = al_over_si_corrected(&iv, x);
            // Asymmetry inside the Al2O3 layer; no offsets, V_fb = 0.
            let inner = stack_with_window(split_al2o3(nm, outer, x), CASPERSON_WINDOW_KT);
            let in_layer = al_over_si_corrected(&inner, 0.0);
            println!(
                "{name} x={x}: electrode/applied {applied:.6}, electrode/corrected \
                 {corrected:.6}, in-layer {in_layer:.6} (published {published:.1})"
            );
            for r in [applied, corrected, in_layer] {
                assert!(r.is_finite() && r > 0.0, "{name} {x} eV: {r}");
            }
            assert!(
                applied < 1.0 && corrected > 1.0 && corrected < 0.5 * published,
                "{name} {x} eV: applied {applied}, corrected {corrected}, published {published}"
            );
            assert!(
                in_layer > 1.0 && in_layer < 0.5 * published,
                "{name} {x} eV: in-layer {in_layer}, published {published}"
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Verma (2010), Fig. 4.7, repeated with hole injection (#470).
//
// Source, as read for #443 (`docs/validation/polarity-stack-data.md`): on a
// single-SiO2 flash cell `D_it` grows under erase (negative gate, holes from
// the substrate) and not under program (positive gate, electrons from the
// substrate). The sign to compare is "growth under the hole-injecting polarity
// only".
//
// Model: one SiO2 layer (illustrative, assumed: 6 nm, relative permittivity
// 3.9, electron barrier 3.15 eV and mass 0.5 m0, hole barrier 4.5 eV and mass
// 0.4 m0; the electrode Fermi energy and transverse mass are assumed), the
// polarity-dependent law `InjectionEnergy` fed with the hole flux and hole
// energy of `Injection` for the hole channel and with the electron ones for
// the electron channel. No parameter is tuned.
// ---------------------------------------------------------------------------

/// Generation rate of the single layer, fed by electrons and by holes.
fn electron_and_hole_rates(iv: &StackIv, v: f64) -> (f64, f64) {
    let inj = iv.injection(&FRESH, v).unwrap();
    let law = InjectionEnergy::new();
    let rate = |flux: f64, energy: f64| {
        law.rate(
            &KDrive::new(T)
                .with_carrier_energy(energy)
                .with_injected_flux(flux),
        )
    };
    (
        rate(inj.flux, inj.layer_energy[0]),
        rate(inj.hole_flux, inj.hole_layer_energy[0]),
    )
}

/// **Negative result, pinned.** With hole conduction the model gives hole
/// injection under both polarities, and for one SiO2 layer between two
/// electrodes of the same metal the two are equal: the hole flux and the
/// hole-fed rate at `+V` and `-V` agree to rounding. So hole injection alone
/// does not reproduce growth under one polarity only. Verma's one-polarity
/// growth needs the two electrodes to differ for holes (a gate work function
/// against a semiconductor substrate), which the model does not have: the
/// electrode offsets shift conduction-band barriers only, and the hole supply
/// of a semiconductor electrode is the subject of #472 and #474. The hole
/// flux is also far below the electron flux at the same field, so the
/// hole-fed rate is the smaller of the two. If this fails, update
/// `docs/validation/polarity-stack-data.md` rather than loosening it.
#[test]
fn verma_one_polarity_growth_is_not_reproduced_by_hole_injection_alone() {
    let l = layer(6.0, 3.9, 3.15, 0.5)
        .with_valence_band_ev(4.5, Source::Assumed, 0.4, Source::Assumed)
        .unwrap();
    let iv =
        stack(vec![l]).with_holes(DirectTunnelling::new(p(5.0 * Q, "J"), p(M0, "kg")).unwrap());
    for v in [6.0, 7.5] {
        let inj_p = iv.injection(&FRESH, v).unwrap();
        let inj_n = iv.injection(&FRESH, -v).unwrap();
        assert!(inj_p.hole_flux > 0.0 && inj_n.hole_flux > 0.0);
        // Equal for the two signs: no polarity dependence of the hole flux.
        assert!(rel(inj_p.hole_flux, inj_n.hole_flux) <= 1e-9);
        let (e_pos, h_pos) = electron_and_hole_rates(&iv, v);
        let (e_neg, h_neg) = electron_and_hole_rates(&iv, -v);
        assert!(
            rel(h_pos, h_neg) <= 1e-9,
            "hole-fed rate {h_pos:e} vs {h_neg:e}"
        );
        assert!(
            rel(e_pos, e_neg) <= 1e-9,
            "electron-fed rate {e_pos:e} vs {e_neg:e}"
        );
        // Not "growth under one polarity only".
        assert!(h_pos > 0.0 && h_neg > 0.0);
        assert!(inj_p.hole_flux < inj_p.flux);
    }
}

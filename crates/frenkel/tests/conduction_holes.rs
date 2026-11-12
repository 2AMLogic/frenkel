//! Hole conduction in the stack solve (#470).
//!
//! The hole problem is the electron problem of the valence-band inputs under
//! the opposite bias (a hole's energy is minus an electron's), so the symmetry
//! test is a consequence of one code path, not a second implementation. All
//! stack numbers are illustrative: `Source::Assumed`, except where a test
//! says otherwise (`docs/data-provenance.md`).
mod common;

use common::{lattice, p, rel};
use frenkel::conduction::semiconductor::{Doping, SemiconductorElectrode, DENSITY_UNIT};
use frenkel::conduction::stack::{Drive, SeriesCircuit, StackIv, StackState};
use frenkel::conduction::stack::{SemiconductorSide, StackError};
use frenkel::conduction::{Conduction, ConductionLayer, DirectTunnelling, PotentialProfile};
use frenkel::conduction::{ConductionError, ElectrodeOffsets, InterfaceSteps};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE, HBAR};
use frenkel::fields::{solve_stack_uncharged, Layer};
use frenkel::parameter::Source;

const Q: f64 = ELEMENTARY_CHARGE.value();
const M0: f64 = ELECTRON_MASS.value();
const T: f64 = 300.0;

fn dt() -> DirectTunnelling {
    DirectTunnelling::new(p(5.0 * Q, "J"), p(M0, "kg")).unwrap()
}

fn layer(nm: f64, eps: f64, phi_e: f64, m_e: f64, phi_h: f64, m_h: f64) -> ConductionLayer {
    ConductionLayer::from_ev(
        Layer::new(nm * 1e-9, eps),
        phi_e,
        Source::Assumed,
        m_e,
        Source::Assumed,
    )
    .unwrap()
    .with_valence_band_ev(phi_h, Source::Assumed, m_h, Source::Assumed)
    .unwrap()
}

fn iv(layers: Vec<ConductionLayer>, holes: bool) -> StackIv {
    let nz = layers.iter().map(|l| l.layer().thickness).sum::<f64>() / 1e-9;
    let mech: Vec<Box<dyn Conduction>> = vec![Box::new(dt())];
    let c = SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).unwrap();
    let s = StackIv::new(layers, lattice(2, nz.round() as u32), mech, T, c).unwrap();
    if holes {
        s.with_holes(dt())
    } else {
        s
    }
}

/// Electron current density of the conduction-band problem at `v`.
fn electron_j(layers: &[ConductionLayer], v: f64) -> f64 {
    let geo: Vec<Layer> = layers.iter().map(ConductionLayer::layer).collect();
    let sol = solve_stack_uncharged(&geo, v).unwrap();
    let prof = PotentialProfile::new(layers, &sol).unwrap();
    dt().current_density(&prof, &[], T).unwrap()
}

const FRESH: StackState<'static> = StackState {
    defects: &[],
    spot: None,
};

/// Two layers, electron-like valence inputs equal to the conduction ones.
fn equal_inputs() -> Vec<ConductionLayer> {
    vec![
        layer(2.0, 3.9, 3.0, 0.5, 3.0, 0.5),
        layer(3.0, 12.0, 1.5, 0.3, 1.5, 0.3),
    ]
}

#[test]
fn hole_current_at_minus_v_equals_electron_current_at_plus_v() {
    // Valence inputs equal to the conduction ones. Both are injected from
    // the electrode at z = L (the cathode for V > 0, the anode for V < 0), so
    // the same stack is used, not a mirrored one. Same code path: exact to
    // rounding (tolerance 1e-12).
    let layers = equal_inputs();
    let s = iv(layers.clone(), true);
    for v in [1.5, 3.0, 4.5] {
        let jh = s.hole_current_density(-v).unwrap();
        let je = electron_j(&layers, v);
        assert!(jh < 0.0 && je > 0.0);
        assert!(rel(-jh, je) <= 1e-12, "V={v}: {jh:e} vs {je:e}");
    }
}

#[test]
fn mirrored_stack_swaps_the_polarity_of_the_hole_current() {
    // Hole current of the stack at +V equals that of the reversed stack at
    // -V (mirror symmetry, as for electrons: tolerance 1e-6), with valence
    // inputs different from the conduction ones.
    let a = vec![
        layer(2.0, 3.9, 3.0, 0.5, 4.5, 0.4),
        layer(3.0, 12.0, 1.5, 0.3, 2.0, 0.2),
    ];
    let mut b = a.clone();
    b.reverse();
    let (sa, sb) = (iv(a, true), iv(b, true));
    for v in [2.0, 4.0] {
        let (x, y) = (
            sa.hole_current_density(v).unwrap(),
            sb.hole_current_density(-v).unwrap(),
        );
        assert!(x > 0.0 && y < 0.0);
        assert!(rel(x, -y) <= 1e-6, "{x:e} vs {y:e}");
    }
}

/// WKB exponent `2 ∫ κ dz` at the cathode Fermi level of a single trapezoidal
/// (or triangular) barrier of height `phi` eV, mass `m` m0, thickness `t` and
/// field `f`: `S = 4 sqrt(2 m) / (3 q ħ F) [φ^{3/2} - max(φ - qFt, 0)^{3/2}]`
/// (textbook).
fn exponent(phi_ev: f64, m_ratio: f64, f: f64, t: f64) -> f64 {
    let phi = phi_ev * Q;
    let m = m_ratio * M0;
    4.0 * (2.0 * m).sqrt() / (3.0 * Q * HBAR.value() * f)
        * (phi.powf(1.5) - (phi - Q * f * t).max(0.0).powf(1.5))
}

#[test]
fn sio2_hole_current_is_below_the_electron_current_by_the_wkb_exponents() {
    // One SiO2 film, 5 nm, relative permittivity 3.9. Textbook band offsets
    // of Si/SiO2, quoted from memory of the usual tables and NOT checked
    // against a page in this work (so `assumed` in provenance): electron
    // barrier 3.15 eV, hole barrier 4.5 eV; tunnelling masses 0.5 m0 and
    // 0.4 m0, assumed.
    let (t, phi_e, m_e, phi_h, m_h) = (5e-9, 3.15, 0.5, 4.5, 0.4);
    let layers = vec![layer(5.0, 3.9, phi_e, m_e, phi_h, m_h)];
    let s = iv(layers.clone(), true);
    for v in [5.5, 7.0] {
        // The same field for both: the film has one layer, F = V / t. At
        // 5.5 V and above q F t exceeds both barriers (triangular regime).
        let f = v / t;
        let (se, sh) = (exponent(phi_e, m_e, f, t), exponent(phi_h, m_h, f, t));
        assert!(sh > se);
        // The code's own exponent at the Fermi level is the analytic one.
        let geo: Vec<Layer> = layers.iter().map(ConductionLayer::layer).collect();
        let sol = solve_stack_uncharged(&geo, v).unwrap();
        let prof = PotentialProfile::new(&layers, &sol).unwrap();
        assert!(rel(dt().wkb_exponent(&prof, 0.0), se) <= 1e-9);
        // Current ratio: ln(J_h / J_e) = -(S_h - S_e) to leading order; the
        // supply function and prefactor add an O(1) (here < 0.3) shift in ln.
        let jh = s.hole_current_density(v).unwrap();
        let je = electron_j(&layers, v);
        assert!(jh > 0.0 && jh < je);
        let dln = (jh / je).ln() + (sh - se);
        assert!(dln.abs() < 0.3, "V={v}: S_h-S_e={}, dln={dln}", sh - se);
    }
}

#[test]
fn electron_only_inputs_reproduce_present_results_bit_identically() {
    // Valence inputs set or not, and a hole channel attached or not, change
    // no electron quantity (IvPoint, injection) by a single bit.
    let plain: Vec<ConductionLayer> = (0..2)
        .map(|i| {
            ConductionLayer::from_ev(
                Layer::new(2.0e-9, 3.9 + i as f64),
                3.0 - i as f64,
                Source::Assumed,
                0.5,
                Source::Assumed,
            )
            .unwrap()
        })
        .collect();
    let with_bands: Vec<ConductionLayer> = plain
        .iter()
        .map(|l| {
            l.with_valence_band_ev(4.5, Source::Assumed, 0.4, Source::Assumed)
                .unwrap()
        })
        .collect();
    let (a, b) = (iv(plain, false), iv(with_bands, true));
    for v in [-3.0, -1.0, 2.0, 3.5] {
        let (pa, pb) = (
            a.solve(&FRESH, Drive::Voltage(v)).unwrap(),
            b.solve(&FRESH, Drive::Voltage(v)).unwrap(),
        );
        assert_eq!(pa.i_total.to_bits(), pb.i_total.to_bits());
        assert_eq!(pa.i_columns.to_bits(), pb.i_columns.to_bits());
        let (ia, ib) = (
            a.injection(&FRESH, v).unwrap(),
            b.injection(&FRESH, v).unwrap(),
        );
        assert_eq!(ia.flux.to_bits(), ib.flux.to_bits());
        assert_eq!(ia.layer_energy.len(), ib.layer_energy.len());
        for (x, y) in ia.layer_energy.iter().zip(&ib.layer_energy) {
            assert_eq!(x.to_bits(), y.to_bits());
        }
        // No hole channel: zero hole fields.
        assert_eq!(ia.hole_flux, 0.0);
        assert!(ia.hole_layer_energy.iter().all(|&e| e == 0.0));
        assert!(ib.hole_flux > 0.0);
    }
}

#[test]
fn zero_voltage_gives_zero_hole_flux_and_energy() {
    let s = iv(equal_inputs(), true);
    assert_eq!(s.hole_current_density(0.0).unwrap(), 0.0);
    let inj = s.injection(&FRESH, 0.0).unwrap();
    assert_eq!(inj.hole_flux, 0.0);
    assert!(inj.hole_layer_energy.iter().all(|&e| e == 0.0));
}

#[test]
fn injection_reports_holes_for_both_signs() {
    let s = iv(equal_inputs(), true);
    for v in [3.0, -3.0] {
        let inj = s.injection(&FRESH, v).unwrap();
        assert!(inj.hole_flux > 0.0 && inj.hole_flux.is_finite());
        assert_eq!(inj.hole_layer_energy.len(), 2);
        // The layer touching the hole sink gets q|V|.
        let sink = if v > 0.0 { 1 } else { 0 };
        assert!(rel(inj.hole_layer_energy[sink], 3.0 * Q) <= 1e-12);
        assert!(inj.hole_layer_energy.iter().all(|&e| e >= 0.0));
        // Equal inputs: hole flux at V is the electron flux at -V.
        let e = s.injection(&FRESH, -v).unwrap();
        assert!(rel(inj.hole_flux, e.flux) <= 1e-9);
    }
}

#[test]
fn a_layer_without_hole_inputs_and_electrode_offsets_are_refused() {
    let mut layers = equal_inputs();
    layers[1] = ConductionLayer::from_ev(
        Layer::new(3.0e-9, 12.0),
        1.5,
        Source::Assumed,
        0.3,
        Source::Assumed,
    )
    .unwrap();
    let s = iv(layers, true);
    let err = s.hole_current_density(2.0).unwrap_err();
    assert!(
        matches!(
            err,
            StackError::Conduction(ConductionError::MissingValenceBand { layer: 1 })
        ),
        "{err:?}"
    );
    let s = iv(equal_inputs(), true).with_electrodes(
        ElectrodeOffsets::from_ev(0.2, Source::Assumed, 0.0, Source::Assumed).unwrap(),
    );
    assert!(matches!(
        s.hole_current_density(2.0).unwrap_err(),
        StackError::Conduction(ConductionError::HolesWithElectrodeOffsets)
    ));
}

#[test]
fn interface_steps_are_refused_for_the_hole_solve() {
    // Steps shift conduction-band edges only; silently ignoring them would
    // give a hole current inconsistent with the electron one.
    let step = InterfaceSteps::from_ev(&[(0.3, Source::Assumed)]).unwrap();
    let s = iv(equal_inputs(), true).with_interface_steps(step).unwrap();
    assert!(matches!(
        s.hole_current_density(2.0).unwrap_err(),
        StackError::Conduction(ConductionError::HolesWithInterfaceSteps)
    ));
}

fn silicon_p() -> SemiconductorElectrode {
    SemiconductorElectrode::new(
        p(1.12 * Q, "J"),
        p(4.05 * Q, "J"),
        Doping::P,
        p(1e23, DENSITY_UNIT),
        p(11.7, "1"),
        p(1e16, DENSITY_UNIT),
    )
    .unwrap()
}

fn silicon_stack(holes: bool) -> StackIv {
    let gate = p(4.1 * Q, "J");
    iv(equal_inputs(), holes)
        .with_semiconductor(silicon_p(), SemiconductorSide::AtFarEnd, gate, gate)
        .unwrap()
}

#[test]
fn a_semiconductor_electrode_takes_the_valence_band_supply() {
    // #474: the refusal of #470 is lifted. Holes flow with the sign of V in
    // both accumulation and depletion/inversion bias.
    let s = silicon_stack(true);
    for v in [-3.0, -2.0, 2.0, 3.0] {
        let j = s.hole_current_density(v).unwrap();
        assert!(j.is_finite() && j != 0.0, "v={v} j={j}");
        assert_eq!(j.signum(), v.signum(), "v={v}");
    }
    assert_eq!(s.hole_current_density(0.0).unwrap(), 0.0);
    // The two polarities are different problems at a semiconductor electrode.
    let (jp, jn) = (
        s.hole_current_density(2.5).unwrap(),
        s.hole_current_density(-2.5).unwrap(),
    );
    assert!((jp + jn).abs() > 1e-3 * jp.abs(), "{jp} {jn}");
}

#[test]
fn a_flat_band_semiconductor_hole_problem_is_the_metal_hole_problem() {
    // With the gate at the semiconductor work function there is no built-in
    // field, so at high |V| (strong accumulation the other way) the hole
    // supply sees the dielectric field of the stack: the hole barrier shifts
    // are zero and the result equals the metal-electrode hole current at the
    // dielectric voltage.
    let phi_s = silicon_p().work_function(T);
    let gate = p(phi_s, "J");
    let flat = iv(equal_inputs(), true)
        .with_semiconductor(silicon_p(), SemiconductorSide::AtFarEnd, gate, gate)
        .unwrap();
    let v = 2.0;
    let st = flat.semiconductor_state(v).unwrap().unwrap();
    let metal = iv(equal_inputs(), true);
    let from_metal = metal.hole_current_density(st.dielectric_voltage).unwrap();
    let got = flat.hole_current_density(v).unwrap();
    // reference-metal shift is Phi_M - Phi_ref = 0 for the gate and
    // Phi_S - Phi_ref = 0 for the semiconductor, so only V_ox differs.
    assert!(rel(got, from_metal) < 1e-9, "got {got} metal {from_metal}");
}

#[test]
fn electron_results_are_bit_identical_with_and_without_the_hole_channel() {
    let with = silicon_stack(true);
    let without = silicon_stack(false);
    let st = StackState {
        defects: &[],
        spot: None,
    };
    for v in [-3.0, -1.0, 1.5, 3.0] {
        let a = with.solve(&st, Drive::Voltage(v)).unwrap().i_total;
        let b = without.solve(&st, Drive::Voltage(v)).unwrap().i_total;
        assert_eq!(a.to_bits(), b.to_bits(), "v={v}");
        let ia = with.injection(&st, v).unwrap();
        let ib = without.injection(&st, v).unwrap();
        assert_eq!(ia.flux.to_bits(), ib.flux.to_bits());
        for (x, y) in ia.layer_energy.iter().zip(&ib.layer_energy) {
            assert_eq!(x.to_bits(), y.to_bits());
        }
        assert_eq!(ib.hole_flux, 0.0);
        assert!(ia.hole_flux > 0.0, "v={v}");
    }
}

#[test]
fn the_hole_energy_is_referred_to_the_valence_edge_of_the_semiconductor() {
    // With the gate at the semiconductor work function the profile is the
    // metal one at the dielectric voltage, so the hole energies differ from
    // the metal stack's only by the valence-edge reference, and only in the
    // layer next to the semiconductor, when the semiconductor is where the
    // holes arrive.
    let si = silicon_p();
    let gate = p(si.work_function(T), "J");
    let flat = iv(equal_inputs(), true)
        .with_semiconductor(silicon_p(), SemiconductorSide::AtFarEnd, gate, gate)
        .unwrap();
    let metal = iv(equal_inputs(), true);
    let st = StackState {
        defects: &[],
        spot: None,
    };
    let edge = si.fermi_above_valence_band(T);
    assert!((edge - (1.12 * Q - si.conduction_band_above_fermi(T))).abs() < 1e-30);
    assert!(edge > 0.0 && edge < 1.12 * Q);
    let mut referred_signs = 0;
    for v in [-3.0, 3.0] {
        let vox = flat
            .semiconductor_state(v)
            .unwrap()
            .unwrap()
            .dielectric_voltage;
        let got = flat.injection(&st, v).unwrap().hole_layer_energy;
        let reference = metal.injection(&st, vox).unwrap().hole_layer_energy;
        assert_eq!(got.len(), reference.len());
        let diffs: Vec<usize> = (0..got.len())
            .filter(|&k| (got[k] - reference[k]).abs() > 1e-30)
            .collect();
        if diffs.is_empty() {
            continue;
        }
        // Only the layer at the semiconductor changes, by exactly E_F - E_v.
        referred_signs += 1;
        assert_eq!(diffs.len(), 1, "v={v} {diffs:?}");
        let k = diffs[0];
        assert!(k == 0 || k == got.len() - 1, "v={v} k={k}");
        assert!(
            ((reference[k] - got[k]) - edge).abs() < 1e-3 * edge,
            "v={v} metal {} sc {} edge {edge}",
            reference[k],
            got[k]
        );
    }
    // Exactly one polarity delivers the holes to the semiconductor.
    assert_eq!(referred_signs, 1);
}

#[test]
fn invalid_valence_inputs_are_rejected() {
    let base = ConductionLayer::from_ev(
        Layer::new(2e-9, 3.9),
        3.0,
        Source::Assumed,
        0.5,
        Source::Assumed,
    )
    .unwrap();
    assert!(base
        .with_valence_band_ev(4.5, Source::Assumed, 0.0, Source::Assumed)
        .is_err());
    assert!(base
        .with_valence_band(p(4.5 * Q, "kg"), p(M0, "kg"))
        .is_err());
    assert!(base.hole_offset().is_none() && base.hole_mass().is_none());
}

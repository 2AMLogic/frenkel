//! Hole conduction in the stack solve (#470).
//!
//! The hole problem is the electron problem of the valence-band inputs under
//! the opposite bias (a hole's energy is minus an electron's), so the symmetry
//! test is a consequence of one code path, not a second implementation. All
//! stack numbers are illustrative: `Source::Assumed`, except where a test
//! says otherwise (`docs/data-provenance.md`).
mod common;

use common::{lattice, p, profile, rel};
use frenkel::conduction::semiconductor::{Doping, SemiconductorElectrode, DENSITY_UNIT};
use frenkel::conduction::stack::{Drive, SeriesCircuit, StackIv, StackState};
use frenkel::conduction::stack::{SemiconductorSide, StackError};
use frenkel::conduction::{Conduction, ConductionLayer, DirectTunnelling};
use frenkel::conduction::{ConductionError, ElectrodeOffsets, InterfaceSteps};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE, HBAR};
use frenkel::fields::Layer;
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
    let prof = profile(layers, v);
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
        let prof = profile(&layers, v);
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
fn a_flat_band_semiconductor_hole_problem_is_the_metal_problem_less_the_gap() {
    // With the gate at the semiconductor work function there is no built-in
    // field, so at high |V| (strong accumulation the other way) the hole
    // supply sees the dielectric field of the stack: the hole barrier shifts
    // are zero and the barrier is the metal-electrode one at the dielectric
    // voltage. The silicon receives the holes (issue #513), so energies facing
    // its gap are removed: the current is positive and strictly below the
    // metal-electrode value. The equality with an independent band-limited
    // integral is asserted in
    // `a_semiconductor_hole_destination_is_limited_to_its_valence_edge`.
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
    assert!(
        got > 0.0 && got < from_metal,
        "got {got} metal {from_metal}"
    );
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
fn the_hole_energy_is_referred_to_the_valence_edge_where_the_holes_arrive() {
    // With the gate at the semiconductor work function the profile is the
    // metal one at the dielectric voltage. Silicon is at the far end, so at
    // V > 0 the holes leave the gate and ARRIVE at the silicon: the hole
    // energies then differ from the metal stack's only in the layer next to
    // the silicon, by exactly E_F - E_v. At V < 0 silicon is the source and
    // no energy is referred to its edge (that case is the supply limit, tested
    // below).
    let si = silicon_p();
    let gate = p(si.work_function(T), "J");
    let flat = iv(equal_inputs(), true)
        .with_semiconductor(silicon_p(), SemiconductorSide::AtFarEnd, gate, gate)
        .unwrap();
    let metal = iv(equal_inputs(), true);
    let edge = si.fermi_above_valence_band(T);
    assert!((edge - (1.12 * Q - si.conduction_band_above_fermi(T))).abs() < 1e-30);
    assert!(edge > 0.0 && edge < 1.12 * Q);
    let energies = |v: f64| {
        let vox = flat
            .semiconductor_state(v)
            .unwrap()
            .unwrap()
            .dielectric_voltage;
        (
            flat.injection(&FRESH, v).unwrap().hole_layer_energy,
            metal.injection(&FRESH, vox).unwrap().hole_layer_energy,
        )
    };
    // Destination: the layer at the silicon (the last one), shifted by `edge`.
    let (got, reference) = energies(3.0);
    assert_eq!(got.len(), 2);
    assert!(got[0].to_bits() == reference[0].to_bits(), "{got:?}");
    assert!(
        ((reference[1] - got[1]) - edge).abs() < 1e-3 * edge,
        "metal {} sc {} edge {edge}",
        reference[1],
        got[1]
    );
    // Source: no referral at all.
    let (got, reference) = energies(-3.0);
    for (x, y) in got.iter().zip(&reference) {
        assert_eq!(x.to_bits(), y.to_bits());
    }
}

/// The flat-band silicon fixture of issue #510: one 4 nm film, relative
/// permittivity 3.9, reference electron barrier 3.1 eV (0.5 m0), reference
/// hole barrier 4.5 eV (0.4 m0), gate and reference work function 4.1 eV,
/// p-type silicon at the far end. Every number is `assumed`.
fn flat_band_stack() -> StackIv {
    let gate = p(4.1 * Q, "J");
    iv(vec![layer(4.0, 3.9, 3.1, 0.5, 4.5, 0.4)], true)
        .with_semiconductor(silicon_p(), SemiconductorSide::AtFarEnd, gate, gate)
        .unwrap()
}

/// Independent hole supply integral over a single layer of 4 nm, hole mass
/// 0.4 m0: analytic WKB exponent `S(e) = 4 sqrt(2 m) / (3 q hbar F)
/// [(phi-e)^{3/2} - max(phi-e-qFt, 0)^{3/2}]` for a trapezoid (or
/// `2 d sqrt(2 m (phi-e))/hbar` when `F = 0`), `T = exp(-S)` (textbook),
/// the Tsu-Esaki supply `N(e) = kT ln[(1 + e^{-e/kT}) / (1 + e^{-(e+qV)/kT})]`
/// and a composite Simpson rule from `lo` to `40 kT`, with energies from the
/// source Fermi level. `phi` is the barrier above the source Fermi level at its
/// interface, `field` the field in V/m across the film.
fn hole_current(lo: f64, phi: f64, field: f64, qv: f64) -> f64 {
    let (d, m) = (4e-9, 0.4 * M0);
    let kt = frenkel::constants::BOLTZMANN.value() * T;
    let f = |e: f64| {
        let p = (phi - e).max(0.0);
        let s = if field == 0.0 {
            2.0 * d * (2.0 * m * p).sqrt() / HBAR.value()
        } else {
            4.0 * (2.0 * m).sqrt() / (3.0 * Q * HBAR.value() * field.abs())
                * (p.powf(1.5) - (p - Q * field.abs() * d).max(0.0).powf(1.5))
        };
        let n = kt * ((-e / kt).exp().ln_1p() - (-(e + qv) / kt).exp().ln_1p());
        (-s).exp() * n
    };
    let hi = 40.0 * kt;
    let panels = 20_000;
    let h = (hi - lo) / f64::from(panels);
    let mut sum = f(lo) + f(hi);
    for i in 1..panels {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        sum += w * f(lo + h * f64::from(i));
    }
    let pref = Q * M0 / (2.0 * std::f64::consts::PI.powi(2) * HBAR.value().powi(3));
    pref * sum * h / 3.0
}

#[test]
fn a_semiconductor_hole_source_is_limited_to_the_valence_band() {
    // Flat band, majority holes, V = V_fb (issue #510): psi_s = 0, V_ox = 0,
    // the hole barrier is 4.5 + V_fb eV above the silicon Fermi level and the
    // allowed hole energies start at E_F - E_v.
    let si = silicon_p();
    let s = flat_band_stack();
    let v_fb = si.flat_band_voltage(4.1 * Q, T);
    assert!(v_fb < 0.0);
    let st = s.semiconductor_state(v_fb).unwrap().unwrap();
    assert!(st.surface_potential.abs() < 1e-9 && st.dielectric_voltage.abs() < 1e-9);
    let phi = (4.5 + v_fb) * Q;
    let edge = si.fermi_above_valence_band(T);
    let qv = v_fb.abs() * Q;
    let want = hole_current(edge, phi, 0.0, qv);
    let got = -s.hole_current_density(v_fb).unwrap();
    assert!(got > 0.0);
    assert!(rel(got, want) < 1e-9, "got {got:e} want {want:e}");
    // The unrestricted metal Fermi sea (5 eV deep) counts the gap: orders of
    // magnitude more current, as in the issue.
    let metal_sea = hole_current(-5.0 * Q, phi, 0.0, qv);
    assert!(metal_sea > 1000.0 * got, "{metal_sea:e} vs {got:e}");
}

#[test]
fn a_semiconductor_hole_source_follows_the_contact_chemical_potential() {
    // Issue #516. Majority holes in modest accumulation, V_fb = 0: the gate
    // work function is the silicon bulk work function, the reference 4.1 eV,
    // so the hole barrier at the silicon is B = 4.5 eV minus the silicon's
    // offset from the reference (3.5733 eV). Gate at z = 0, silicon at
    // z = L, negative gate voltage. All inputs `assumed`, as in #510.
    //
    // The profile is built at `V_ox = V - psi_s`, the contacts are `q V`
    // apart, and the surface hole population responds to the band bending:
    // against the common reference the supply starts at `E_F - E_v + q psi_s`,
    // the barrier above the source chemical potential is `B + q psi_s`, and
    // the bias is `q|V|`. The independent Simpson integral takes exactly
    // those inputs. The second column is the common-reference result
    // tabulated in the issue, from a calculation in two energy gauges.
    let si = silicon_p();
    let gate = p(si.work_function(T), "J");
    let s = iv(vec![layer(4.0, 3.9, 3.1, 0.5, 4.5, 0.4)], true)
        .with_semiconductor(
            silicon_p(),
            SemiconductorSide::AtFarEnd,
            gate,
            p(4.1 * Q, "J"),
        )
        .unwrap();
    let b = 4.5 * Q - (si.work_function(T) - 4.1 * Q);
    let edge = si.fermi_above_valence_band(T);
    let rows = [
        (-0.01, 2.903_990_872_312_944e-13),
        (-0.05, 1.722_640_527_298_232_6e-12),
        (-0.1, 4.727_390_833_692_556e-12),
    ];
    for (v, table) in rows {
        let st = s.semiconductor_state(v).unwrap().unwrap();
        assert!(st.flat_band_voltage.abs() < 1e-9 && st.surface_potential < 0.0);
        let vox = st.dielectric_voltage;
        let want = hole_current(
            edge + Q * st.surface_potential,
            b + Q * st.surface_potential,
            vox / 4e-9,
            v.abs() * Q,
        );
        let got = -s.hole_current_density(v).unwrap();
        assert!(got > 0.0);
        assert!(rel(got, want) < 1e-6, "v={v}: got {got:e} want {want:e}");
        assert!(rel(got, table) < 1e-6, "v={v}: got {got:e} table {table:e}");
    }
}

/// The stack of issue #520: silicon at `z = L`, gate work function 0.1 eV
/// above the silicon's, so `V_fb = +0.1 V`. All inputs `assumed`.
fn offset_gate_stack() -> StackIv {
    let si = silicon_p();
    let gate = p(si.work_function(T) + 0.1 * Q, "J");
    iv(vec![layer(4.0, 3.9, 3.1, 0.5, 4.5, 0.4)], true)
        .with_semiconductor(
            silicon_p(),
            SemiconductorSide::AtFarEnd,
            gate,
            p(4.1 * Q, "J"),
        )
        .unwrap()
}

#[test]
fn hole_current_between_zero_and_flat_band_follows_the_contacts_not_the_profile_sign() {
    // Issue #520. For 0 < |V| < V_fb the profile's drive parameter V - psi_s
    // has the opposite sign to V, but the contacts are ordered by V: with
    // V < 0 the silicon (z = L) is the hole source. The reference values are
    // the common-reference integral tabulated in the issue (two gauges).
    let s = offset_gate_stack();
    let si = silicon_p();
    let b = 4.5 * Q - (si.work_function(T) - 4.1 * Q);
    let edge = si.fermi_above_valence_band(T);
    let v = -0.01;
    let st = s.semiconductor_state(v).unwrap().unwrap();
    assert!(v - st.surface_potential > 0.0, "drive parameter flips sign");
    let got = -s.hole_current_density(v).unwrap();
    assert!(got > 0.0, "silent zero: {got:e}");
    assert!(rel(got, 1.810_605_252_317_647_6e-12) < 1e-6, "got {got:e}");
    let want = hole_current(
        edge + Q * st.surface_potential,
        b + Q * st.surface_potential,
        st.dielectric_voltage / 4e-9,
        v.abs() * Q,
    );
    assert!(rel(got, want) < 1e-6, "got {got:e} want {want:e}");
    // Exact equilibrium stays exactly zero.
    assert_eq!(s.hole_current_density(0.0).unwrap(), 0.0);
}

#[test]
fn hole_current_is_continuous_through_the_zero_drive_parameter() {
    // Issue #520. At V* the profile's drive parameter V - psi_s is exactly
    // zero (no profile cathode); the current there is the reference value,
    // not a zero, and so are the points a microvolt either side.
    let s = offset_gate_stack();
    let v_star = -0.064_634_301_408_460_08;
    let rows = [
        (v_star - 1e-6, 1.152_006_037_727_115e-11),
        (v_star, 1.151_986_475_098_446_3e-11),
        (v_star + 1e-6, 1.151_966_912_591_731_2e-11),
    ];
    for (v, table) in rows {
        let got = -s.hole_current_density(v).unwrap();
        assert!(got > 0.0, "v={v}: silent zero");
        assert!(rel(got, table) < 1e-4, "v={v}: got {got:e} table {table:e}");
    }
}

#[test]
fn injection_reports_the_hole_flux_and_a_continuous_energy_through_the_zero_drive_parameter() {
    // Issue #520, review of PR #523. At V* the electron profile has no
    // cathode, but the contacts are out of equilibrium: `injection` takes the
    // hole flux of the standalone current there (not zero), and the hole
    // energy is measured to the same profile-reference separation on both
    // sides (the signed separation of the electrodes' Fermi levels on the
    // profile's own scale, clipped at zero; not the separation of the true
    // contact chemical potentials).
    let s = offset_gate_stack();
    let v_star: f64 = -0.064_634_301_408_460_08;
    let q = Q;
    let mut energies = Vec::new();
    for v in [
        v_star - 1e-6,
        v_star.next_down(),
        v_star,
        v_star.next_up(),
        v_star + 1e-6,
    ] {
        let inj = s.injection(&FRESH, v).unwrap();
        let want = -s.hole_current_density(v).unwrap() / q;
        assert!(inj.hole_flux > 0.0, "v={v}: silent zero hole flux");
        assert!(
            rel(inj.hole_flux, want) < 1e-12,
            "v={v}: {:e} vs {want:e}",
            inj.hole_flux
        );
        energies.push(inj.hole_layer_energy[0]);
    }
    for e in &energies {
        assert!(
            (e - energies[0]).abs() < 1e-5 * Q, // a jump would be ~0.065 eV
            "hole energy jumps: {energies:?}"
        );
    }
    // Exact terminal equilibrium stays exactly zero.
    assert_eq!(s.injection(&FRESH, 0.0).unwrap().hole_flux, 0.0);
}

#[test]
fn hole_current_has_no_zero_plateau_between_equilibrium_and_flat_band() {
    let s = offset_gate_stack();
    let mut prev = 0.0;
    for k in 1..=15 {
        let v = -0.01 * f64::from(k);
        let j = -s.hole_current_density(v).unwrap();
        assert!(j > prev, "v={v}: {j:e} not above {prev:e}");
        prev = j;
    }
}

#[test]
fn a_semiconductor_hole_destination_is_limited_to_its_valence_edge() {
    // Issue #513, flat band: the gate work function is the silicon's plus
    // 0.1 eV, so V_fb = +0.1 V, psi_s = 0 and V_ox = 0, and the holes go
    // from the gate to the silicon. Referred to the source chemical
    // potential the receiving valence edge is (E_F - E_v) - qV; the
    // rectangular barrier is 4.5 eV minus the gate offset from the 4.1 eV
    // reference, above the source hole Fermi level. Every input is `assumed`.
    let si = silicon_p();
    let gate_wf = si.work_function(T) + 0.1 * Q;
    let gate = p(gate_wf, "J");
    let s = iv(vec![layer(4.0, 3.9, 3.1, 0.5, 4.5, 0.4)], true)
        .with_semiconductor(
            silicon_p(),
            SemiconductorSide::AtFarEnd,
            gate,
            p(4.1 * Q, "J"),
        )
        .unwrap();
    let v_fb = si.flat_band_voltage(gate_wf, T);
    assert!((v_fb - 0.1).abs() < 1e-12);
    let st = s.semiconductor_state(v_fb).unwrap().unwrap();
    assert!(st.surface_potential.abs() < 1e-9 && st.dielectric_voltage.abs() < 1e-9);
    let qv = v_fb * Q;
    let phi = 4.5 * Q - (gate_wf - 4.1 * Q);
    let edge = si.fermi_above_valence_band(T) - qv;
    let want = hole_current(edge, phi, 0.0, qv);
    let got = s.hole_current_density(v_fb).unwrap();
    assert!(got > 0.0);
    assert!(rel(got, want) < 1e-6, "got {got:e} want {want:e}");
    assert!(rel(got, 3.2919540091714226e-11) < 1e-3, "got {got:e}");
    // The unrestricted metal window counts the gap: the issue's 57.7x.
    let metal_sea = hole_current(-5.0 * Q, phi, 0.0, qv);
    assert!(metal_sea > 50.0 * got, "{metal_sea:e} vs {got:e}");
}

#[test]
fn a_semiconductor_hole_destination_follows_the_contact_bias() {
    // Silicon at the far end, gate and reference work function equal to the
    // silicon's (no built-in field), V > 0: the holes leave the gate, a
    // metal, and the supply is limited below by the receiving valence edge
    // (issue #513), `(E_F - E_v) + q psi_s - q V`, which is `(E_F - E_v) -
    // q V_ox` here. The barrier is the one at the dielectric voltage, but the
    // two contacts are `q V` apart (issue #516), so the supply function takes
    // `q V`, not `q V_ox`. The number is the independent Simpson integral
    // with that floor and bias.
    let si = silicon_p();
    let gate = p(si.work_function(T), "J");
    let s = iv(vec![layer(4.0, 3.9, 3.1, 0.5, 4.5, 0.4)], true)
        .with_semiconductor(silicon_p(), SemiconductorSide::AtFarEnd, gate, gate)
        .unwrap();
    let edge = si.fermi_above_valence_band(T);
    for v in [1.5, 2.5] {
        let vox = s
            .semiconductor_state(v)
            .unwrap()
            .unwrap()
            .dielectric_voltage;
        assert!(vox > 0.5);
        let want = hole_current(edge - vox * Q, 4.5 * Q, vox / 4e-9, v * Q);
        let got = s.hole_current_density(v).unwrap();
        assert!(got > 0.0);
        assert!(rel(got, want) < 1e-6, "v={v}: got {got:e} want {want:e}");
    }
}

#[test]
fn the_supply_floor_is_inert_for_a_metal_and_converges_above_the_window() {
    let layers = equal_inputs();
    let prof = profile(&layers, 3.0);
    let d = dt();
    let base = d.current_density(&prof, &[], T).unwrap();
    // No floor: bit-for-bit the metal result.
    let none = d.current_density_with_floor(&prof, T, None).unwrap();
    assert_eq!(none.to_bits(), base.to_bits());
    // A floor at or below the bottom of the Fermi sea changes nothing.
    let deep = d
        .current_density_with_floor(&prof, T, Some(-6.0 * Q))
        .unwrap();
    assert_eq!(deep.to_bits(), base.to_bits());
    let at_bottom = d
        .current_density_with_floor(&prof, T, Some(-5.0 * Q))
        .unwrap();
    assert_eq!(at_bottom.to_bits(), base.to_bits());
    // A floor inside the window removes current; above the window top the
    // adaptive window re-anchors above the floor, so the supply above the
    // band edge remains: not a silent zero (review of #522), and never
    // more than the unfloored result.
    let mid = d.current_density_with_floor(&prof, T, Some(0.0)).unwrap();
    assert!(mid > 0.0 && mid < base);
    let above = d
        .current_density_with_floor(&prof, T, Some(2.0 * Q))
        .unwrap();
    assert!(above > 0.0 && above < mid, "{above}");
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

/// The wide-gap p-type contact of the review of #522: illustrative inputs
/// (`Source::Assumed`), not a material.
fn wide_gap_p() -> SemiconductorElectrode {
    SemiconductorElectrode::new(
        p(5.0 * Q, "J"),
        p(4.05 * Q, "J"),
        Doping::P,
        p(1e23, DENSITY_UNIT),
        p(11.7, "1"),
        p(1e16, DENSITY_UNIT),
    )
    .unwrap()
}

#[test]
fn semiconductor_source_above_the_window_top_converges_through_the_stack() {
    // Review of #522, stack-level criterion: a metal 0.1 eV below the
    // semiconductor work function gives the flat-band voltage −0.1 V; there
    // the surface potential and the layer voltage are zero and the hole
    // band edge (2.0833 eV, 80.6 kT at 300 K) sits above the initial
    // window top. The adaptive default through `StackIv` used to return a
    // silent 0 here; the re-anchored window converges to the current of the
    // review's independent WKB integral from the band edge (6.769e-57
    // A/m²), and the injected flux is abs(J)/q.
    let edge = wide_gap_p().fermi_above_valence_band(T);
    assert!(rel(edge, 2.0833 * Q) < 1e-4, "edge {} eV", edge / Q);
    let metal = p(wide_gap_p().work_function(T) - 0.1 * Q, "J");
    let hole_layer = ConductionLayer::from_ev(
        Layer::new(20e-9, 3.9),
        4.0,
        Source::Assumed,
        0.3,
        Source::Assumed,
    )
    .unwrap()
    // Quoted for the metal reference: after the work-function adjustment
    // the hole barrier is 4 eV.
    .with_valence_band_ev(4.1, Source::Assumed, 0.3, Source::Assumed)
    .unwrap();
    let circuit = SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).unwrap();
    let stack = |tunnel: DirectTunnelling| {
        StackIv::new(
            vec![hole_layer],
            lattice(2, 20),
            vec![Box::new(dt())],
            T,
            circuit,
        )
        .unwrap()
        .with_semiconductor(wide_gap_p(), SemiconductorSide::AtFarEnd, metal, metal)
        .unwrap()
        .with_holes(tunnel)
    };
    let s = stack(dt());
    let jh = s.hole_current_density(-0.1).unwrap();
    assert!(rel(jh.abs(), 6.769e-57) < 1e-2, "{jh:e}");
    // The reported current is the same value through `injection`, whose
    // hole flux is abs(J_h)/q.
    let state = StackState {
        defects: &[],
        spot: None,
    };
    let inj = s.injection(&state, -0.1).unwrap();
    assert!(
        rel(inj.hole_flux, jh.abs() / Q) < 1e-12,
        "{:e}",
        inj.hole_flux
    );
    // A fixed 160 kT window on the same construction reproduces the
    // review's library row (order 8, 20 meV panels).
    let fixed_160 = dt()
        .with_quadrature(frenkel::conduction::DtQuadrature {
            window_kt: 160.0,
            ..frenkel::conduction::DtQuadrature::default()
        })
        .unwrap();
    let j160 = stack(fixed_160).hole_current_density(-0.1).unwrap();
    assert!(
        rel(j160.abs(), 6.725_782_405_340_594e-57) < 1e-12,
        "{j160:e}"
    );
}

#[test]
fn energy_window_error_at_the_cap_is_visible_to_the_stack_caller() {
    // Issue #521, review of 2026-11-13, criterion 2: the same wide-gap
    // construction at 50 K puts the hole band edge (2.4306 eV, 564 kT)
    // beyond the adaptive window's 400 kT cap, so the hole current and the
    // injection both fail with the named energy-window error — an error the
    // stack caller sees, not a silent zero.
    let metal = p(wide_gap_p().work_function(T) - 0.1 * Q, "J");
    let hole_layer = ConductionLayer::from_ev(
        Layer::new(20e-9, 3.9),
        4.0,
        Source::Assumed,
        0.3,
        Source::Assumed,
    )
    .unwrap()
    .with_valence_band_ev(4.1, Source::Assumed, 0.3, Source::Assumed)
    .unwrap();
    let circuit = SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).unwrap();
    let stack = StackIv::new(
        vec![hole_layer],
        lattice(2, 20),
        vec![Box::new(dt())],
        50.0,
        circuit,
    )
    .unwrap()
    .with_semiconductor(wide_gap_p(), SemiconductorSide::AtFarEnd, metal, metal)
    .unwrap()
    .with_holes(dt());
    let err = stack.hole_current_density(-0.1).unwrap_err();
    assert!(
        matches!(
            &err,
            StackError::Conduction(ConductionError::EnergyWindow { window_kt })
                if (window_kt - 400.0).abs() < 1e-12
        ),
        "{err}"
    );
    let state = StackState {
        defects: &[],
        spot: None,
    };
    let err = stack.injection(&state, -0.1).unwrap_err();
    assert!(
        matches!(
            &err,
            StackError::Conduction(ConductionError::EnergyWindow { .. })
        ),
        "{err}"
    );
}

//! The semiconductor electrode (#472): charge-sheet electrostatics of a doped
//! silicon electrode behind a dielectric stack, and its use with the electron
//! conduction solve. All inputs are illustrative (`Source::Assumed`,
//! `docs/data-provenance.md`); the checks are limits, an analytic
//! depletion-approximation curve and identities, not comparisons with data.

mod common;

use common::{lattice, p, rel};
use frenkel::conduction::semiconductor::{Doping, SemiconductorElectrode, DENSITY_UNIT};
use frenkel::conduction::stack::{Drive, SemiconductorSide, SeriesCircuit, StackIv, StackState};
use frenkel::conduction::{
    Conduction, ConductionLayer, DirectTunnelling, ElectrodeOffsets, InterfaceSteps,
};
use frenkel::constants::{BOLTZMANN, ELECTRON_MASS, ELEMENTARY_CHARGE, VACUUM_PERMITTIVITY};
use frenkel::fields::Layer;
use frenkel::parameter::Source;

const Q: f64 = ELEMENTARY_CHARGE.value();
const M0: f64 = ELECTRON_MASS.value();
const T: f64 = 300.0;
const EPS_OX: f64 = 3.9;
const T_OX: f64 = 4e-9;
const GATE_EV: f64 = 4.1;

/// Silicon-like inputs; doping `n` in 1/m^3.
fn silicon(doping: Doping, n: f64) -> SemiconductorElectrode {
    SemiconductorElectrode::new(
        p(1.12 * Q, "J"),
        p(4.05 * Q, "J"),
        doping,
        p(n, DENSITY_UNIT),
        p(11.7, "1"),
        p(1.0e16, DENSITY_UNIT),
    )
    .unwrap()
}

fn c_ox() -> f64 {
    EPS_OX * VACUUM_PERMITTIVITY.value() / T_OX
}

/// A gate whose work function gives `V_fb = 0` against `s`.
fn flat_gate(s: &SemiconductorElectrode) -> f64 {
    s.work_function(T)
}

#[test]
fn zero_bias_from_flat_band_has_no_band_bending() {
    for d in [Doping::P, Doping::N] {
        let s = silicon(d, 1e23);
        let st = s.surface_state(0.0, c_ox(), flat_gate(&s), T).unwrap();
        assert_eq!(st.surface_potential, 0.0);
        assert_eq!(st.dielectric_voltage, 0.0);
        assert_eq!(st.flat_band_voltage, 0.0);
    }
}

#[test]
fn flat_band_voltage_is_the_work_function_difference() {
    let s = silicon(Doping::P, 1e23);
    let kt_q = BOLTZMANN.value() * T / Q;
    let phi_f = kt_q * (1e23f64 / 1e16).ln();
    let phi_s = 4.05 + 0.56 + phi_f;
    let st = s.surface_state(0.0, c_ox(), GATE_EV * Q, T).unwrap();
    assert!(rel(st.flat_band_voltage, GATE_EV - phi_s) <= 1e-12);
    // The identity V = V_fb + psi_s + V_ox holds at every bias.
    for v in [-2.0, -0.5, 0.3, 1.0, 3.0] {
        let st = s.surface_state(v, c_ox(), GATE_EV * Q, T).unwrap();
        let sum = st.flat_band_voltage + st.surface_potential + st.dielectric_voltage;
        assert!((sum - v).abs() <= 1e-12, "{v}: {sum}");
    }
}

#[test]
fn depletion_matches_the_analytic_depletion_approximation() {
    // p-type, N_A = 1e23 m^-3 (1e17 cm^-3), 4 nm of eps_r = 3.9, V_fb = 0.
    // Depletion approximation: V = psi + sqrt(2 eps_s q N psi) / C_ox. The
    // charge sheet differs from it by terms of order kT/q in psi, so the
    // agreement is 5 % in psi between 0.2 and 0.6 V (2 phi_F = 0.82 V).
    let n = 1e23;
    let s = silicon(Doping::P, n);
    let eps_s = 11.7 * VACUUM_PERMITTIVITY.value();
    let a = (2.0 * eps_s * Q * n).sqrt() / c_ox();
    for psi_target in [0.2, 0.3, 0.4, 0.5, 0.6] {
        let v = psi_target + a * f64::sqrt(psi_target);
        let st = s.surface_state(v, c_ox(), flat_gate(&s), T).unwrap();
        let err = (st.surface_potential - psi_target).abs() / psi_target;
        assert!(
            err <= 0.05,
            "psi {psi_target}: got {} ({err})",
            st.surface_potential
        );
    }
}

#[test]
fn strong_inversion_pins_the_surface_potential() {
    let s = silicon(Doping::P, 1e23);
    let phi_f = BOLTZMANN.value() * T / Q * (1e23f64 / 1e16).ln();
    let st = s.surface_state(5.0, c_ox(), flat_gate(&s), T).unwrap();
    assert!(st.surface_potential > 2.0 * phi_f);
    assert!(
        st.surface_potential < 2.0 * phi_f + 0.3,
        "{}",
        st.surface_potential
    );
    // Most of the voltage is across the dielectric.
    assert!(st.dielectric_voltage > 3.5);
}

#[test]
fn n_type_is_the_mirror_image_of_p_type() {
    let sp = silicon(Doping::P, 1e23);
    let sn = silicon(Doping::N, 1e23);
    for v in [0.4, 1.0, 2.5] {
        let a = sp.surface_state(v, c_ox(), flat_gate(&sp), T).unwrap();
        let b = sn.surface_state(-v, c_ox(), flat_gate(&sn), T).unwrap();
        assert!(rel(a.surface_potential, -b.surface_potential) <= 1e-9);
        assert!(rel(a.dielectric_voltage, -b.dielectric_voltage) <= 1e-9);
    }
}

#[test]
fn accumulation_field_exceeds_depletion_field_by_the_surface_potential() {
    let s = silicon(Doping::P, 1e23);
    let g = flat_gate(&s);
    let v = 1.0;
    let dep = s.surface_state(v, c_ox(), g, T).unwrap();
    let acc = s.surface_state(-v, c_ox(), g, T).unwrap();
    assert!(dep.surface_potential > 0.0 && acc.surface_potential < 0.0);
    let (f_dep, f_acc) = (
        dep.dielectric_voltage.abs() / T_OX,
        acc.dielectric_voltage.abs() / T_OX,
    );
    assert!(f_acc > f_dep);
    // |V_ox,acc| - |V_ox,dep| = psi_dep - |psi_acc| exactly.
    let predicted = (dep.surface_potential - acc.surface_potential.abs()) / T_OX;
    assert!(
        rel(f_acc - f_dep, predicted) <= 1e-9,
        "{} {predicted}",
        f_acc - f_dep
    );
}

#[test]
fn rejects_bad_inputs() {
    assert!(SemiconductorElectrode::new(
        p(1.12 * Q, "J"),
        p(4.05 * Q, "J"),
        Doping::P,
        p(1e15, DENSITY_UNIT), // below n_i
        p(11.7, "1"),
        p(1e16, DENSITY_UNIT),
    )
    .is_err());
    let s = silicon(Doping::P, 1e23);
    assert!(s.surface_state(f64::NAN, c_ox(), 4.1 * Q, T).is_err());
    assert!(s.surface_state(1.0, 0.0, 4.1 * Q, T).is_err());
    assert!(s.surface_state(1.0e3, c_ox(), 4.1 * Q, T).is_err());
}

#[test]
fn degenerate_doping_is_refused() {
    // phi_F = 0.775 V > E_g/2 = 0.56 V: the Fermi level is inside the band.
    for d in [Doping::P, Doping::N] {
        let s = silicon(d, 1e29);
        assert!(s.majority_band_margin(T) < 0.0);
        assert!(matches!(
            s.surface_state(1.0, c_ox(), 4.1 * Q, T),
            Err(frenkel::conduction::semiconductor::SemiconductorError::DegenerateDoping(_))
        ));
    }
    assert!(silicon(Doping::N, 1e23).majority_band_margin(T) > 3.0);
}

// ---- in the stack -------------------------------------------------------

fn layer() -> ConductionLayer {
    ConductionLayer::from_ev(
        Layer::new(T_OX, EPS_OX),
        3.0,
        Source::Assumed,
        0.5,
        Source::Assumed,
    )
    .unwrap()
}

fn base() -> StackIv {
    let mechanisms: Vec<Box<dyn Conduction>> = vec![Box::new(
        DirectTunnelling::new(p(5.0 * Q, "J"), p(M0, "kg")).unwrap(),
    )];
    StackIv::new(
        vec![layer()],
        lattice(2, 4),
        mechanisms,
        T,
        SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).unwrap(),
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

#[test]
fn high_doping_follows_the_metal_result_at_the_dielectric_voltage() {
    // Doping cannot grow until the band bending vanishes (a degenerate doping
    // is refused), so the surface potential stays finite. The semiconductor stack at
    // gate voltage V then matches the metal stack at V - psi_s when the gate
    // is the electron source (V < 0). With the p-type silicon as the electron
    // source (V > 0) the supply starts at the surface conduction edge, which
    // the band bending brings down to the inversion layer (#516); the exact
    // number is tested in
    // `a_semiconductor_electron_source_follows_the_contact_chemical_potential`.
    let s = silicon(Doping::P, 1e24);
    let gate = p(GATE_EV * Q, "J");
    let sem = base()
        .with_semiconductor(s, SemiconductorSide::AtFarEnd, gate, gate)
        .unwrap();
    let off = (s.work_function(T) / Q - GATE_EV, 0.0);
    let metal = base().with_electrodes(
        ElectrodeOffsets::from_ev(0.0, Source::Assumed, off.0, Source::Assumed).unwrap(),
    );
    for v in [-3.0, -1.5, 1.5, 3.0] {
        let st = sem.semiconductor_state(v).unwrap().unwrap();
        let (a, b) = (current(&sem, v), current(&metal, v - st.surface_potential));
        if v < 0.0 {
            assert!(rel(a, b) <= 5e-2, "{v}: {a} {b}");
        } else {
            assert!(a > 0.0 && a.is_finite(), "{v}: {a} {b}");
        }
    }
}

#[test]
fn no_semiconductor_means_no_state_and_zero_current_at_zero_bias() {
    let iv = base();
    assert!(iv.semiconductor_state(1.0).unwrap().is_none());
    let sem = base()
        .with_semiconductor(
            silicon(Doping::P, 1e23),
            SemiconductorSide::AtFarEnd,
            p(GATE_EV * Q, "J"),
            p(GATE_EV * Q, "J"),
        )
        .unwrap();
    assert_eq!(current(&sem, 0.0), 0.0);
}

#[test]
fn the_semiconductor_at_the_other_end_is_the_mirror_stack() {
    let s = silicon(Doping::P, 1e23);
    let gate = p(GATE_EV * Q, "J");
    let a = base()
        .with_semiconductor(s, SemiconductorSide::AtFarEnd, gate, gate)
        .unwrap();
    let b = base()
        .with_semiconductor(s, SemiconductorSide::AtOrigin, gate, gate)
        .unwrap();
    for v in [2.0, 4.0] {
        let (x, y) = (current(&a, v), current(&b, -v));
        assert!(rel(x, -y) <= 1e-6, "{x} {y}");
    }
}

/// Slope of `-ln(I / V^2)` against `1 / |V|`, as in `polarity_validation`.
fn fn_slope(iv: &StackIv, v1: f64, v2: f64) -> f64 {
    let y = |v: f64| (current(iv, v) / (v * v)).abs().ln();
    -(y(v2) - y(v1)) / (1.0 / v2.abs() - 1.0 / v1.abs())
}

fn polarity_ratio(iv: &StackIv) -> f64 {
    fn_slope(iv, 6.0, 9.0) / fn_slope(iv, -6.0, -9.0)
}

#[test]
fn polarity_comparison_with_a_silicon_electrode_is_recorded() {
    // The comparison of #443 / #460 on one 4 nm film, electrons only, with the
    // gate at z = 0 and doped silicon at z = L. Positive V injects from the
    // silicon, negative V from the gate. Printed for the validation note; the
    // assertions pin what was observed (`docs/validation/polarity-stack-data.md`).
    let gate = p(GATE_EV * Q, "J");
    let mut out = Vec::new();
    for (d, name) in [(Doping::P, "p"), (Doping::N, "n")] {
        let sem = base()
            .with_semiconductor(silicon(d, 1e23), SemiconductorSide::AtFarEnd, gate, gate)
            .unwrap();
        let r = polarity_ratio(&sem);
        println!("{name}-type Si: slope ratio (silicon injecting / gate injecting) = {r}");
        out.push(r);
        assert!(r.is_finite() && r > 0.0);
    }
    // The metal-metal film is symmetric (ratio 1); the silicon electrode is not.
    assert!(rel(polarity_ratio(&base()), 1.0) <= 1e-9);
    assert!(out.iter().any(|r| (r - 1.0).abs() > 1e-3), "{out:?}");
}

// ---- band-edge referral and interface steps ------------------------------

/// The metal stack that carries the semiconductor stack's electrode offsets,
/// for a gate at `z = 0` and the semiconductor at `z = L`.
fn metal_twin(s: &SemiconductorElectrode) -> StackIv {
    base().with_electrodes(
        ElectrodeOffsets::from_ev(
            0.0,
            Source::Assumed,
            s.work_function(T) / Q - GATE_EV,
            Source::Assumed,
        )
        .unwrap(),
    )
}

#[test]
fn the_anode_energy_is_referred_to_the_semiconductor_band_edge() {
    // At the same dielectric voltage the delivered energy of the semiconductor
    // stack is that of its metal twin less `E_c - E_F` when the semiconductor
    // is the anode, and equal to it when the semiconductor is the cathode.
    let s = silicon(Doping::P, 1e23);
    let gate = p(GATE_EV * Q, "J");
    let sem = base()
        .with_semiconductor(s, SemiconductorSide::AtFarEnd, gate, gate)
        .unwrap();
    let twin = metal_twin(&s);
    let edge = s.conduction_band_above_fermi(T);
    assert!(edge > 0.0);
    let mut referred = 0;
    for v in [-3.0, 3.0] {
        let psi = sem
            .semiconductor_state(v)
            .unwrap()
            .unwrap()
            .surface_potential;
        let e_sem = sem.injection(&FRESH, v).unwrap().ballistic_energy[0];
        let e_twin = twin.injection(&FRESH, v - psi).unwrap().ballistic_energy[0];
        let diff = e_twin - e_sem;
        if diff.abs() <= 1e-6 * Q {
            continue;
        }
        referred += 1;
        assert!(rel(diff, edge) <= 1e-9, "{v}: {diff} {edge}");
    }
    assert_eq!(
        referred, 1,
        "exactly one polarity has the semiconductor as anode"
    );
}

#[test]
fn a_semiconductor_composes_with_interface_steps() {
    // Two layers; the semiconductor stack with a step must equal the metal
    // twin (same offsets, same step) at the dielectric voltage, and a zero
    // step must change nothing.
    let s = silicon(Doping::P, 1e23);
    let gate = p(GATE_EV * Q, "J");
    let half = || {
        ConductionLayer::from_ev(
            Layer::new(T_OX / 2.0, EPS_OX),
            3.0,
            Source::Assumed,
            0.5,
            Source::Assumed,
        )
        .unwrap()
    };
    let build = || {
        let mechanisms: Vec<Box<dyn Conduction>> = vec![Box::new(
            DirectTunnelling::new(p(5.0 * Q, "J"), p(M0, "kg")).unwrap(),
        )];
        StackIv::new(
            vec![half(), half()],
            lattice(2, 4),
            mechanisms,
            T,
            SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).unwrap(),
        )
        .unwrap()
    };
    let step = |ev: f64| InterfaceSteps::from_ev(&[(ev, Source::Assumed)]).unwrap();
    let sem = |ev: f64| {
        build()
            .with_semiconductor(s, SemiconductorSide::AtFarEnd, gate, gate)
            .unwrap()
            .with_interface_steps(step(ev))
            .unwrap()
    };
    let plain = build()
        .with_semiconductor(s, SemiconductorSide::AtFarEnd, gate, gate)
        .unwrap();
    let twin = build()
        .with_electrodes(
            ElectrodeOffsets::from_ev(
                0.0,
                Source::Assumed,
                s.work_function(T) / Q - GATE_EV,
                Source::Assumed,
            )
            .unwrap(),
        )
        .with_interface_steps(step(0.4))
        .unwrap();
    for v in [-3.0, 3.0] {
        assert_eq!(
            current(&sem(0.0), v).to_bits(),
            current(&plain, v).to_bits()
        );
        let psi = plain
            .semiconductor_state(v)
            .unwrap()
            .unwrap()
            .surface_potential;
        let (a, b) = (current(&sem(0.4), v), current(&twin, v - psi));
        // Only the gate-as-source polarity matches the metal twin: a
        // semiconductor electron source has a floored supply (#512).
        if v < 0.0 {
            assert!(rel(a, b) <= 1e-6, "{v}: {a} {b}");
        }
        assert!(rel(a, current(&plain, v)) > 1e-3, "the step must matter");
    }
}

// ---- valence-band supply (#474) ------------------------------------------

/// The film of `base()` with valence-band inputs (hole barrier 4.5 eV, mass
/// 0.4 m0, assumed) and the hole channel on.
fn holes_stack(d: Doping) -> StackIv {
    let gate = p(GATE_EV * Q, "J");
    let l = layer()
        .with_valence_band_ev(4.5, Source::Assumed, 0.4, Source::Assumed)
        .unwrap();
    let mechanisms: Vec<Box<dyn Conduction>> = vec![Box::new(
        DirectTunnelling::new(p(5.0 * Q, "J"), p(M0, "kg")).unwrap(),
    )];
    StackIv::new(
        vec![l],
        lattice(2, 4),
        mechanisms,
        T,
        SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).unwrap(),
    )
    .unwrap()
    .with_holes(DirectTunnelling::new(p(5.0 * Q, "J"), p(M0, "kg")).unwrap())
    .with_semiconductor(silicon(d, 1e23), SemiconductorSide::AtFarEnd, gate, gate)
    .unwrap()
}

#[test]
fn the_valence_edge_reference_is_the_gap_minus_the_conduction_distance() {
    for d in [Doping::P, Doping::N] {
        let s = silicon(d, 1e23);
        let ev = s.fermi_above_valence_band(T);
        let ec = s.conduction_band_above_fermi(T);
        assert!(rel(ev + ec, 1.12 * Q) <= 1e-12);
    }
    // p-type: the Fermi level is near the valence edge.
    assert!(
        silicon(Doping::P, 1e23).fermi_above_valence_band(T)
            < silicon(Doping::N, 1e23).fermi_above_valence_band(T)
    );
}

#[test]
fn the_hole_supply_differs_between_the_two_electrodes_and_leaves_electrons_alone() {
    // Recorded in docs/validation/polarity-stack-data.md (#474): hole flux of
    // the polarity that injects holes from the silicon (V < 0 here: the hole
    // source is the anode, the silicon at z = L is the anode for V > 0) over
    // the other polarity.
    let st = StackState {
        defects: &[],
        spot: None,
    };
    for (d, name) in [(Doping::P, "p"), (Doping::N, "n")] {
        let s = holes_stack(d);
        let plain = base()
            .with_semiconductor(
                silicon(d, 1e23),
                SemiconductorSide::AtFarEnd,
                p(GATE_EV * Q, "J"),
                p(GATE_EV * Q, "J"),
            )
            .unwrap();
        for v in [6.0, -6.0] {
            let a = s.solve(&st, Drive::Voltage(v)).unwrap().i_total;
            let b = plain.solve(&st, Drive::Voltage(v)).unwrap().i_total;
            assert_eq!(a.to_bits(), b.to_bits());
        }
        let hp = s.injection(&st, 6.0).unwrap().hole_flux;
        let hn = s.injection(&st, -6.0).unwrap().hole_flux;
        println!(
            "{name}-type Si: hole flux +6 V = {hp:e}, -6 V = {hn:e}, ratio = {}",
            hp / hn
        );
        assert!(hp > 0.0 && hn > 0.0);
        assert!((hp / hn - 1.0).abs() > 1e-3, "{hp} {hn}");
    }
}

// ---- the electron supply of a semiconductor source (#512) ----------------

/// Independent electron supply integral over the single 4 nm film of
/// `layer()`: barrier `phi` J above the source Fermi level at its interface,
/// electron mass 0.5 m0, field `field` V/m across the film. The WKB exponent
/// is the analytic trapezoid (textbook) `S(e) = 4 sqrt(2 m) / (3 q hbar F)
/// [(phi-e)^{3/2} - max(phi-e-qFt, 0)^{3/2}]`, `T = exp(-S)`, the Tsu-Esaki
/// supply `N(e) = kT ln[(1 + e^{-e/kT}) / (1 + e^{-(e+qV)/kT})]` and a
/// composite Simpson rule from `lo` to `40 kT`, energies from the source
/// Fermi level.
fn electron_current(lo: f64, phi: f64, field: f64, qv: f64) -> f64 {
    let m = 0.5 * M0;
    let hbar = frenkel::constants::HBAR.value();
    let kt = BOLTZMANN.value() * T;
    let f = |e: f64| {
        let pe = (phi - e).max(0.0);
        let s = 4.0 * (2.0 * m).sqrt() / (3.0 * Q * hbar * field)
            * (pe.powf(1.5) - (pe - Q * field * T_OX).max(0.0).powf(1.5));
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
    let pref = Q * M0 / (2.0 * std::f64::consts::PI.powi(2) * hbar.powi(3));
    pref * sum * h / 3.0
}

#[test]
fn a_semiconductor_electron_source_follows_the_contact_chemical_potential() {
    // Silicon at the far end, gate and reference work function equal to the
    // silicon's (no built-in field, V_fb = 0), V > 0 so the silicon is the
    // cathode: n-type in accumulation, p-type in depletion/inversion. The
    // barrier is the 3.0 eV reference above the profile's silicon Fermi level
    // at the dielectric voltage `V_ox` (issue #512). The two contacts are `q V` apart and the surface band
    // edge sits `q psi_s` closer to the silicon Fermi level than in the bulk
    // (issue #516), so against the common reference the supply starts at
    // `E_c - E_F - q psi_s` with the bias `q V`. The number is the
    // independent Simpson integral with those two inputs.
    for (doping, vs) in [(Doping::N, [1.0, 2.0]), (Doping::P, [1.5, 2.5])] {
        let si = silicon(doping, 1e23);
        let wf = p(flat_gate(&si), "J");
        let sem = base()
            .with_semiconductor(si, SemiconductorSide::AtFarEnd, wf, wf)
            .unwrap();
        let edge = si.conduction_band_above_fermi(T);
        for v in vs {
            let st = sem.semiconductor_state(v).unwrap().unwrap();
            let vox = st.dielectric_voltage;
            assert!(vox > 0.5 && st.surface_potential.abs() > 0.01);
            let inj = sem.injection(&FRESH, v).unwrap();
            assert!(inj.cathode_at_far_end);
            let floor = edge - Q * st.surface_potential;
            // Energies are from the true source chemical potential, which is
            // `q psi_s` above the profile's: the barrier above it is smaller
            // by that much, the dielectric field is unchanged.
            let phi = 3.0 * Q - Q * st.surface_potential;
            let want = electron_current(floor, phi, vox / T_OX, v * Q);
            let got = inj.current_density;
            assert!(rel(got, want) < 1e-6, "v={v}: got {got:e} want {want:e}");
            // The metal Fermi sea (5 eV deep) counts the gap, so the floor binds.
            let metal_sea = electron_current(-5.0 * Q, phi, vox / T_OX, v * Q);
            assert!(metal_sea > 1.5 * got, "{metal_sea:e} vs {got:e}");
        }
    }
}

#[test]
fn the_electron_floor_is_inert_for_none_and_for_a_metal_source() {
    // `None` through the trait is bit-for-bit the unfloored result; a floor
    // at or below the bottom of the Fermi sea has no effect; one above the
    // window empties it, and the adaptive window re-bases above the floor
    // (issue #521 review). A non-supply mechanism ignores the floor.
    let d = DirectTunnelling::new(p(5.0 * Q, "J"), p(M0, "kg")).unwrap();
    let prof = common::profile(&[layer()], 2.0);
    let plain = d.current_density(&prof, &[], T).unwrap();
    assert!(plain > 0.0);
    let floored = |f: Option<f64>| d.current_density_floored(&prof, &[], T, f).unwrap();
    assert_eq!(floored(None).to_bits(), plain.to_bits());
    assert_eq!(floored(Some(-5.0 * Q)).to_bits(), plain.to_bits());
    assert_eq!(floored(Some(-6.0 * Q)).to_bits(), plain.to_bits());
    assert!(floored(Some(0.0)) < plain);
    let above = floored(Some(2.0 * Q));
    assert!(above > 0.0 && above < floored(Some(0.0)), "above {above:e}");
}

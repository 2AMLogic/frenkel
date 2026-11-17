//! Energy window of the direct-tunnelling integral (#521): the adaptive
//! window of `DirectTunnelling::new`, the exact window of `with_quadrature`,
//! and the truncation indicator.
//!
//! All geometry and electrode values are illustrative (`Source::Assumed`),
//! not material data (`docs/data-provenance.md`). Reference currents are the
//! converged 120 `k_B T` values of the same code, which the issue shows
//! agree with an independent continuous-profile WKB calculation to 0.068
//! decades (layering residual), not simulator output.
//!
//! The 1.0 eV-face film has the shape the issue asks for: its integrand at
//! the default cut is tiny (the 40 `k_B T` current is 1e9 below the converged
//! one) while the omitted part is not, so a test of the integrand at the cut
//! alone would call it converged. The rectangular second-maximum fixture
//! (review of #522, from #521 comment 6818430284) is constructed too: a flat
//! 4 eV barrier whose integrand falls below the cut and rises again towards
//! the barrier top, where `T` steps to 1. The tail bound (`T ≤ 1` above the
//! window top closes the supply-function estimate) is what clears the
//! adaptive window; the zero-face film at 4 V exercises a case where every
//! slab is negligible but the bound needs the larger windows to say so.

mod common;

use common::{profile, rel};
use frenkel::conduction::{
    ConductionLayer, DirectTunnelling, DtQuadrature, GradedLayer, Grading, SupplyContacts,
};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE};
use frenkel::parameter::{Parameter, Source};

const Q: f64 = ELEMENTARY_CHARGE.value();
const M0: f64 = ELECTRON_MASS.value();
const T: f64 = 300.0;

fn base() -> DirectTunnelling {
    DirectTunnelling::new(
        Parameter::assumed(5.0 * Q, "J"),
        Parameter::assumed(M0, "kg"),
    )
    .unwrap()
}

fn fixed(window_kt: f64) -> DirectTunnelling {
    base()
        .with_quadrature(DtQuadrature {
            window_kt,
            ..DtQuadrature::default()
        })
        .unwrap()
}

/// 20 nm film, mass 0.3, permittivity 10: barrier `face` at each electrode
/// rising to 2.5 eV at mid-thickness, 160 pieces.
fn symmetric(face: f64) -> Vec<ConductionLayer> {
    let half = |a: f64, b: f64| {
        GradedLayer::new(
            10e-9,
            Grading::linear(a, b),
            Grading::uniform(0.3),
            Grading::uniform(10.0),
            80,
            Source::Assumed,
        )
        .unwrap()
        .expand()
        .unwrap()
    };
    let mut l = half(face, 2.5);
    l.extend(half(2.5, face));
    l
}

/// One flat 20 nm layer of 4 eV barrier, mass 0.3, permittivity 10 (review
/// of #522): a rectangular barrier, so the integrand has a second maximum at
/// the barrier top that one small slab above the cut cannot see.
fn rectangular_4ev() -> Vec<ConductionLayer> {
    [ConductionLayer::from_ev(
        frenkel::fields::Layer::new(20e-9, 10.0),
        4.0,
        Source::Assumed,
        0.3,
        Source::Assumed,
    )
    .unwrap()]
    .to_vec()
}

fn run(
    dt: &DirectTunnelling,
    layers: &[ConductionLayer],
    v: f64,
) -> (f64, frenkel::conduction::DtWindow) {
    dt.current_density_with_window(&profile(layers, v), T, &SupplyContacts::default())
        .unwrap()
}

#[test]
fn fixed_windows_reproduce_the_table_and_flag_the_truncated_one() {
    let thick = symmetric(1.0);
    let (j40, w40) = run(&fixed(40.0), &thick, 1.0);
    let (j120, w120) = run(&fixed(120.0), &thick, 1.0);
    assert!(rel(j40, 2.998182106475436e-30) < 1e-9, "{j40}");
    assert!(rel(j120, 4.155_571_854_439_29e-21) < 1e-9, "{j120}");
    assert!(w40.truncated && w40.window_kt_used == 40.0);
    assert!(!w120.truncated);
    let zero = symmetric(0.0);
    let (j40, w40) = run(&fixed(40.0), &zero, 1.0);
    assert!(rel(j40, 2.652172008864516e-19) < 1e-9, "{j40}");
    assert!(w40.truncated);
    assert!(rel(run(&fixed(120.0), &zero, 1.0).0, 3.359315020151354e-18) < 1e-9);
}

#[test]
fn adaptive_window_recovers_the_converged_current() {
    let dt = base();
    for (face, expect) in [(1.0, 4.155572e-21), (0.0, 3.359315e-18)] {
        let (j, w) = run(&dt, &symmetric(face), 1.0);
        assert!(rel(j, expect) < 1e-2, "face {face}: {j}");
        assert!(w.window_kt_used > 40.0, "face {face}: {w:?}");
        assert!(!w.truncated, "face {face}: {w:?}");
    }
}

#[test]
fn converged_case_is_bit_for_bit_the_plain_value() {
    let zero = symmetric(0.0);
    let (j, w) = run(&base(), &zero, 4.0);
    let (jf, _) = run(&fixed(40.0), &zero, 4.0);
    assert_eq!(j.to_bits(), jf.to_bits());
    assert_eq!(w.window_kt_used, 40.0);
    assert!(!w.truncated);
    // The plain accessor agrees with the reporting one.
    let plain = base()
        .current_density_with_contacts(&profile(&zero, 4.0), T, &SupplyContacts::default())
        .unwrap();
    assert_eq!(plain.to_bits(), j.to_bits());
}

#[test]
fn fixed_window_value_does_not_depend_on_the_check() {
    let thick = symmetric(1.0);
    let p = profile(&thick, 1.0);
    let plain = fixed(40.0)
        .current_density_with_contacts(&p, T, &SupplyContacts::default())
        .unwrap();
    assert_eq!(plain.to_bits(), run(&fixed(40.0), &thick, 1.0).0.to_bits());
}

#[test]
fn ramp_with_falling_permittivity_is_converged_or_flagged() {
    // One-sided ramp 1.0 -> 2.5 eV, permittivity 16 -> 4, cathode at the low
    // end: V < 0 puts the cathode at z = 0 (see the module docs).
    let layers = GradedLayer::new(
        20e-9,
        Grading::linear(1.0, 2.5),
        Grading::uniform(0.3),
        Grading::linear(16.0, 4.0),
        160,
        Source::Assumed,
    )
    .unwrap()
    .expand()
    .unwrap();
    let (j, w) = run(&base(), &layers, -1.0);
    assert!(w.truncated || rel(j, 1.761736e-15) < 2e-2, "{j} {w:?}");
}

#[test]
fn underflowing_first_window_is_extended_and_a_fixed_zero_stays() {
    // Issue #521, review of 2026-11-13, criterion 2: a 200 nm / 3 eV barrier
    // underflows over the whole 40 kT window, and the window logic this
    // replaces kept that 0, flagged. The bound on the omitted tail is
    // strictly positive at a positive separation, so a zero integral can
    // never pass: the window extends over the underflowing slabs, adds the
    // over-barrier one and returns the converged current (the review's
    // 6.38913e-40 A/m², against 6.38911e-40 by its refined quadrature; the
    // window stops at the first doubling past the 3 eV barrier top,
    // 116 kT at 300 K). A fixed window keeps its exact 0, flagged.
    let layers = [ConductionLayer::from_ev(
        frenkel::fields::Layer::new(200e-9, 5.0),
        3.0,
        Source::Assumed,
        0.5,
        Source::Assumed,
    )
    .unwrap()];
    let (j, w) = run(&base(), &layers, 1.0);
    assert!(rel(j, 6.389131666580572e-40) < 1e-12, "{j:e} {w:?}");
    assert!(!w.truncated, "{w:?}");
    assert_eq!(w.window_kt_used, 160.0, "{w:?}");
    // The same value as the code's own fixed window past the bound's
    // clearing point: the extension past 160 kT contributes 7e-8 relative
    // here, nothing more.
    let (jw, ww) = run(&fixed(400.0), &layers, 1.0);
    assert!(rel(j, jw) < 1e-6, "{j:e} vs {jw:e}");
    assert!(!ww.truncated, "{ww:?}");
    // The fixed default window underflows: exactly 0, flagged.
    let (j40, w40) = run(&fixed(40.0), &layers, 1.0);
    assert_eq!(j40, 0.0);
    assert!(w40.truncated, "{w40:?}");
    assert_eq!(w40.window_kt_used, 40.0);
}

#[test]
fn adaptive_cap_exit_is_an_error_and_a_fixed_window_stays_a_value() {
    // Issue #521, review of 2026-11-13, criterion 2: an adaptive result that
    // reaches the cap without meeting the tail tolerance is an error the
    // caller sees, not a zero. At 50 K a supply floor 2 eV above the source
    // Fermi level lies beyond the cap (464 kT), so the adaptive window
    // cannot reach the carriers: both entry points fail with the named
    // error. The fixed 40 kT window keeps its exact 0 and is flagged.
    let layers = rectangular_4ev();
    let p = profile(&layers, -0.1);
    let contacts = SupplyContacts {
        floor: Some(2.0 * Q),
        ..SupplyContacts::default()
    };
    let dt = base();
    let plain = dt.current_density_with_contacts(&p, 50.0, &contacts);
    assert!(
        matches!(
            &plain,
            Err(frenkel::conduction::ConductionError::EnergyWindow { window_kt })
                if (window_kt - 400.0).abs() < 1e-12
        ),
        "{plain:?}"
    );
    let report = dt.current_density_with_window(&p, 50.0, &contacts);
    assert!(
        matches!(
            &report,
            Err(frenkel::conduction::ConductionError::EnergyWindow { window_kt })
                if (window_kt - 400.0).abs() < 1e-12
        ),
        "{report:?}"
    );
    let (j40, w40) = fixed(40.0)
        .current_density_with_window(&p, 50.0, &contacts)
        .unwrap();
    assert_eq!(j40, 0.0);
    assert!(w40.truncated, "{w40:?}");
    assert_eq!(w40.window_kt_used, 40.0);
}

#[test]
fn fixed_window_is_not_cleared_by_one_small_slab_above_the_cut() {
    // Review of #522, finding 1: on the rectangular fixture the 40 -> 80 kT
    // slab is 2.9e-4 of the sum, but the integrand rises again towards the
    // barrier top at 4 eV (155 kT), so the fixed 40 kT result is low by a
    // factor 1.36e29. One slab was compared before; the tail bound
    // (T <= 1 above the window top, issue #521) is what sets the flag now:
    // above 40 kT the supply-function bound is astronomically larger than
    // the integral, whatever each slab does.
    let layers = rectangular_4ev();
    let p = profile(&layers, -0.1);
    let contacts = SupplyContacts::default();
    let (j40, w40) = run(&fixed(40.0), &layers, -0.1);
    let plain = fixed(40.0)
        .current_density_with_contacts(&p, T, &contacts)
        .unwrap();
    // The reported value is the plain one, bit for bit (the check must not
    // extend a fixed window).
    assert_eq!(j40.to_bits(), plain.to_bits());
    assert!(rel(j40, 7.897_265_925_080_201e-86) < 1e-12, "{j40}");
    assert!(w40.truncated, "{w40:?}");
    assert_eq!(w40.window_kt_used, 40.0);
    // 160 kT still misses most of the barrier-top maximum: flagged.
    assert!(run(&fixed(160.0), &layers, -0.1).1.truncated);
    // 240 kT is past the barrier top and its tail bound is genuinely
    // negligible against the integral: not flagged, value unchanged.
    let (j240, w240) = run(&fixed(240.0), &layers, -0.1);
    assert!(rel(j240, 1.076_057_003_450_337_2e-56) < 1e-12, "{j240}");
    assert!(!w240.truncated, "{w240:?}");
}

#[test]
fn adaptive_window_recovers_the_rectangular_second_maximum() {
    // Review of #522: the adaptive default on the rectangular fixture
    // recovers the converged current (the fixed 240 kT value of the same
    // code, which agrees with the review's independent WKB integral) and is
    // not flagged, stopping at 320 kT: the 160 -> 320 slabs above the
    // barrier top are above the tolerance, so they are added before the
    // negligible 320 -> 400 one closes the loop.
    let layers = rectangular_4ev();
    let (j, w) = run(&base(), &layers, -0.1);
    assert!(rel(j, 1.076_057_003_450_334_4e-56) < 1e-12, "{j}");
    assert_eq!(w.window_kt_used, 320.0);
    assert!(!w.truncated, "{w:?}");
}

#[test]
fn supply_floor_above_the_window_top_is_never_a_silent_zero() {
    // Review of #522, finding 2: with the supply floor above the initial
    // window top (a semiconductor band edge 2 eV above the Fermi level,
    // 77 kT at 300 K) the old code returned exactly 0 with the flag clear:
    // an empty window is not a supply-free one. The adaptive window
    // re-anchors above the floor and converges; a fixed window keeps its
    // exact 0 but is flagged.
    let layers = rectangular_4ev();
    let p = profile(&layers, -0.1);
    let contacts = SupplyContacts {
        floor: Some(2.0 * Q),
        ..SupplyContacts::default()
    };
    let (j, w) = base()
        .current_density_with_window(&p, T, &contacts)
        .unwrap();
    assert!(rel(j, 1.076_054_944_109_292_4e-56) < 1e-2, "{j} {w:?}");
    assert!(w.window_kt_used > 40.0, "{w:?}");
    assert!(!(j == 0.0 && !w.truncated));
    // The plain adaptive accessor returns the same converged value.
    let plain = base()
        .current_density_with_contacts(&p, T, &contacts)
        .unwrap();
    assert_eq!(plain.to_bits(), j.to_bits());
    // Fixed 40 kT has no carriers in its window: exact 0, flagged.
    let (j40, w40) = fixed(40.0)
        .current_density_with_window(&p, T, &contacts)
        .unwrap();
    assert_eq!(j40, 0.0);
    assert!(w40.truncated, "{w40:?}");
    assert_eq!(w40.window_kt_used, 40.0);
}

#[test]
fn terminal_equilibrium_is_zero_with_a_clear_flag() {
    // Review of #522, criterion 3: at V = 0 (zero true contact separation)
    // the supply function vanishes identically; the result stays exactly 0.0
    // with the flag clear, adaptive and fixed.
    let layers = rectangular_4ev();
    let contacts = SupplyContacts::default();
    let p = profile(&layers, 0.0);
    let (j, w) = base()
        .current_density_with_window(&p, T, &contacts)
        .unwrap();
    assert_eq!(j, 0.0);
    assert!(!w.truncated, "{w:?}");
    let (jf, wf) = fixed(40.0)
        .current_density_with_window(&p, T, &contacts)
        .unwrap();
    assert_eq!(jf, 0.0);
    assert!(!wf.truncated, "{wf:?}");
}

#[test]
fn the_reporting_trait_method_matches_the_plain_one() {
    // The trait report the stack and the CLI read (issue #521): the same
    // current bit for bit, plus the window.
    use frenkel::conduction::{Conduction, Lowering, PooleFrenkel};
    let layers = rectangular_4ev();
    let p = profile(&layers, -0.1);
    let contacts = SupplyContacts::default();
    let dt = base();
    let (j, w) = dt
        .current_density_contacts_with_window(&p, &[], T, &contacts)
        .unwrap();
    let plain = dt.current_density_contacts(&p, &[], T, &contacts).unwrap();
    assert_eq!(j.to_bits(), plain.to_bits());
    let w = w.expect("direct tunnelling has a window");
    assert!(w.window_kt_used > 40.0 && !w.truncated, "{w:?}");
    // A mechanism without an energy window reports none.
    let pf = PooleFrenkel::new(
        Parameter::assumed(1.5 * Q, "J"),
        Parameter::assumed(4.0, "1"),
        Parameter::assumed(1e20, "1/(V m s)"),
        Lowering::CoulombCentre,
    )
    .unwrap();
    let (jp, wp) = pf
        .current_density_contacts_with_window(&p, &[], T, &contacts)
        .unwrap();
    assert_eq!(
        jp.to_bits(),
        pf.current_density_contacts(&p, &[], T, &contacts)
            .unwrap()
            .to_bits()
    );
    assert!(wp.is_none());
}

#[test]
fn the_stack_reports_the_windows_of_its_mechanisms() {
    // The CLI summary reads StackIv::mechanism_windows (issue #521); it must
    // see the windows of the mechanisms behind the reported current, on the
    // same profile the solve ran.
    use frenkel::conduction::stack::{SeriesCircuit, StackIv, StackState};
    use frenkel::conduction::Conduction;
    use frenkel::lattice::Lattice;
    let layers = rectangular_4ev();
    let p = Parameter::assumed;
    let lattice = Lattice::from_parameters(p(1e-9, "m"), p(4e-18, "m^2"), p(20e-9, "m")).unwrap();
    let mechanisms: Vec<Box<dyn Conduction>> = vec![Box::new(base())];
    let circuit = SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).unwrap();
    let stack = StackIv::new(layers.clone(), lattice, mechanisms, T, circuit).unwrap();
    let fresh = StackState {
        defects: &[],
        spot: None,
    };
    let solve = stack.injection_by_group(&fresh, -0.1, &[1]).unwrap();
    let w =
        &stack.mechanism_windows(-0.1, &[1]).unwrap()[0].expect("direct tunnelling has a window");
    // The adaptive window of the rectangular fixture (see the test above).
    assert_eq!(w.window_kt_used, 320.0);
    assert!(!w.truncated, "{w:?}");
    assert!(solve.current_density > 0.0);
    // At zero drive the solve is the zero operating point and the window is
    // the initial one, clear.
    let w0 = &stack.mechanism_windows(0.0, &[1]).unwrap()[0].unwrap();
    assert_eq!(w0.window_kt_used, 40.0);
    assert!(!w0.truncated);
    // A mirror-symmetric stack at -V reports the windows of the +V
    // evaluation injection_by_group actually runs, bit for bit.
    let sym = symmetric(1.0);
    let mechanisms: Vec<Box<dyn Conduction>> = vec![Box::new(base())];
    let lattice = Lattice::from_parameters(p(1e-9, "m"), p(4e-18, "m^2"), p(20e-9, "m")).unwrap();
    let stack = StackIv::new(sym, lattice, mechanisms, T, circuit).unwrap();
    let plus = stack.mechanism_windows(1.0, &[80, 80]).unwrap();
    let minus = stack.mechanism_windows(-1.0, &[80, 80]).unwrap();
    let (a, b) = (plus[0].unwrap(), minus[0].unwrap());
    assert_eq!(a.window_kt_used.to_bits(), b.window_kt_used.to_bits());
    assert_eq!(a.truncated, b.truncated);
}

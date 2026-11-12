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
//! alone would call it converged. A profile whose integrand falls and then
//! rises again is not constructed separately: the 1.0 eV-face film already
//! has its peak far above the cut, and the profile-maximum stop in the
//! adaptive rule is exercised by the zero-face film at 4 V (negligible slabs
//! all the way to the maximum).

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
        Parameter::new(5.0 * Q, "J", Source::Assumed, None),
        Parameter::new(M0, "kg", Source::Assumed, None),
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
fn underflowing_window_stays_zero_and_is_flagged() {
    // 200 nm of 3 eV barrier: T underflows over the whole 40 kT window.
    let layers = [ConductionLayer::from_ev(
        frenkel::fields::Layer::new(200e-9, 5.0),
        3.0,
        Source::Assumed,
        0.5,
        Source::Assumed,
    )
    .unwrap()];
    let (j, w) = run(&base(), &layers, 1.0);
    assert_eq!(j, 0.0);
    assert!(w.truncated);
}

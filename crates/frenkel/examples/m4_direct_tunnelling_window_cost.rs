//! M4 (issue #524): wall-time cost of the adaptive direct-tunnelling
//! window on converged cases.
//!
//! ```text
//! cargo run --release --example m4_direct_tunnelling_window_cost
//! ```
//!
//! Times one plain Tsu–Esaki evaluation — `Conduction::current_density_checked`,
//! the call the Monte Carlo / sweep callers make — of two mechanisms on the
//! same profile, at 300 K and 1 V:
//!
//! - the **adaptive** mechanism (`DirectTunnelling::new`), whose window
//!   extends slab by slab until convergence (issue #521), and
//! - the **fixed-window** mechanism (`with_quadrature` at the default
//!   40 `k_B T`, never extended), which is what the pre-#522 code paid.
//!
//! Cases (illustrative geometry, `Source::Assumed`,
//! `docs/data-provenance.md`; mass 0.3 `m_0`, permittivity 10):
//!
//! | case | film |
//! |---|---|
//! | `flat-3ev-5nm` | flat 5 nm film, 3 eV barrier |
//! | `graded-face-1ev` | 20 nm film, barrier 1.0 eV at each face rising to 2.5 eV at mid-thickness (the `#521` fixture) |
//!
//! Each mechanism gets one warm-up call, then `REPEATS` timed calls; the
//! table prints the median wall time and the adaptive/fixed ratio, plus the
//! window the adaptive call reached ([`DtWindow`]) and its extra-slab count.
//! The slab count is derived from the documented rule (module docs of
//! `conduction::direct_tunnelling`): the loop doubles the window from the
//! 40 `k_B T` base and stops at the first doubling-grid top where the bound
//! on the whole omitted tail — `θ²(1−r)e^{−w/θ}` with `r = e^{−q|V|/θ}` —
//! falls to `1e-3` of the integral, and every check before that stop
//! integrated one doubling slab. The count is those doublings, derived from
//! the final integral and the bias. Release build only: a debug
//! build is not reported as a cost.

use std::time::Instant;

use frenkel::conduction::{
    Conduction, ConductionLayer, DirectTunnelling, DtQuadrature, DtWindow, GradedLayer, Grading,
    PotentialProfile, SupplyContacts,
};
use frenkel::constants::{BOLTZMANN, ELECTRON_MASS, ELEMENTARY_CHARGE, HBAR};
use frenkel::fields::Layer;
use frenkel::parameter::{Parameter, Source};

const T: f64 = 300.0;
const V: f64 = 1.0;
const REPEATS: usize = 7;

/// Flat 5 nm film, 3 eV barrier (`Source::Assumed`), mass 0.3 `m_0`,
/// permittivity 10 — a new illustrative fixture of this example, not one
/// of `tests/conduction_dt_window.rs`'s flat cases (those are 20 nm /
/// 4.0 eV and 200 nm / 3 eV, different geometries).
fn flat_3ev_5nm() -> Vec<ConductionLayer> {
    [ConductionLayer::from_ev(
        Layer::new(5e-9, 10.0),
        3.0,
        Source::Assumed,
        0.3,
        Source::Assumed,
    )
    .unwrap()]
    .to_vec()
}

/// 20 nm film, barrier `face` at each electrode rising to 2.5 eV at
/// mid-thickness, 160 pieces — the `#521` fixture of
/// `tests/conduction_dt_window.rs`.
fn graded_face_1ev() -> Vec<ConductionLayer> {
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
    let mut l = half(1.0, 2.5);
    l.extend(half(2.5, 1.0));
    l
}

fn profile(layers: &[ConductionLayer], v: f64) -> PotentialProfile {
    let geo: Vec<Layer> = layers.iter().map(ConductionLayer::layer).collect();
    let sol = frenkel::fields::solve_stack_uncharged(&geo, v).unwrap();
    PotentialProfile::new(layers, &sol).unwrap()
}

fn median(secs: &mut [f64]) -> f64 {
    secs.sort_by(f64::total_cmp);
    secs[secs.len() / 2]
}

/// Extra slabs the adaptive loop integrated beyond the base window, derived
/// from the documented rule (module docs of `conduction::direct_tunnelling`)
/// and the reported result: the loop doubles the window from the base and
/// stops at the first doubling-grid top whose bound on the whole omitted
/// tail, `θ²(1−r)e^{−w/θ}` with `r = e^{−bias/θ}`, falls to `1e-3` of the
/// integral, and every check before that stop integrated one doubling slab —
/// so the count is the doublings from the base window to that stop. The
/// doubling grid starts at the base window, which holds for the default
/// contacts this example uses (no supply floor to re-anchor above). The
/// bound is evaluated against the final integral `sum`; the checks before
/// the last added slab ran against a smaller running sum, so a case that
/// discarded slabs along the way can pay one more than this count. The case
/// must be converged: an adaptive window is converged or the call fails, so
/// the `truncated` check is defensive.
fn extra_slabs(win: &DtWindow, base_kt: f64, sum: f64, bias: f64, kt: f64) -> usize {
    assert!(!win.truncated, "adaptive window truncated; count undefined");
    let coeff = kt * kt * (1.0 - (-bias / kt).exp());
    // `WINDOW_TOLERANCE` of the module docs.
    let tol = 1.0e-3;
    // First window top (in `k_B T`) whose tail bound meets the tolerance.
    #[allow(clippy::cast_precision_loss)]
    let w_stop = (coeff / (tol * sum)).ln();
    // Every doubling-grid check strictly below `w_stop` integrated a slab.
    #[allow(clippy::cast_precision_loss)]
    let slabs = ((w_stop / base_kt).log2().ceil()) as usize;
    slabs
}

fn main() {
    let q = ELEMENTARY_CHARGE.value();
    let m0 = ELECTRON_MASS.value();
    let contacts = SupplyContacts::default();
    let adaptive = DirectTunnelling::new(
        Parameter::assumed(5.0 * q, "J"),
        Parameter::assumed(m0, "kg"),
    )
    .unwrap();
    // One quadrature shared by the fixed mechanism, the table header and
    // `extra_slabs`, so all three name the same base window.
    let quadrature = DtQuadrature::default();
    let base_kt = quadrature.window_kt;
    let fixed = adaptive.clone().with_quadrature(quadrature).unwrap();
    println!(
        "| case | adaptive median (ms) | fixed {base_kt} k_B T median (ms) | ratio | window (k_B T) | extra slabs | J adaptive (A/m^2) | J fixed (A/m^2) |"
    );
    println!("|---|---|---|---|---|---|---|---|");
    for (name, layers) in [
        ("flat-3ev-5nm", flat_3ev_5nm()),
        ("graded-face-1ev", graded_face_1ev()),
    ] {
        let prof = profile(&layers, V);
        // The window the adaptive call reached (same loop the plain call
        // runs; the current is bit-for-bit the plain value) and the fixed
        // 40 k_B T current it is measured against.
        let (j_adaptive, win) = adaptive
            .current_density_with_window(&prof, T, &contacts)
            .unwrap();
        let (j_fixed, _) = fixed
            .current_density_with_window(&prof, T, &contacts)
            .unwrap();
        // Warm-up, then the timed plain evaluations, interleaved.
        for dt in [&adaptive, &fixed] {
            dt.current_density_checked(&prof, &[], T).unwrap();
        }
        let mut t_adaptive = Vec::with_capacity(REPEATS);
        let mut t_fixed = Vec::with_capacity(REPEATS);
        for _ in 0..REPEATS {
            let t = Instant::now();
            adaptive.current_density_checked(&prof, &[], T).unwrap();
            t_adaptive.push(t.elapsed().as_secs_f64());
            let t = Instant::now();
            fixed.current_density_checked(&prof, &[], T).unwrap();
            t_fixed.push(t.elapsed().as_secs_f64());
        }
        let (a, f) = (median(&mut t_adaptive), median(&mut t_fixed));
        // The tail bound the loop converges on is evaluated against the
        // final integral: the printed current is the prefactored Tsu–Esaki
        // integral (module docs of `conduction::direct_tunnelling`), so
        // `sum` is `j` over its prefactor `q·m_t/(2π²ℏ³)`, with the
        // transverse mass `m_t = m0` the mechanisms were built with. The
        // bias is `q|V|`: `SupplyContacts::default()` applies no shifts and
        // `Cathode::at_side` pins the cathode Fermi level to 0 at V > 0 —
        // the derivation assumes default contacts and V > 0.
        let kt = BOLTZMANN.value() * T;
        let hbar = HBAR.value();
        let pref =
            q * m0 / (2.0 * std::f64::consts::PI * std::f64::consts::PI * hbar * hbar * hbar);
        let sum = j_adaptive / pref;
        let slabs = extra_slabs(&win, base_kt, sum, q * V.abs(), kt);
        println!(
            "| {name} | {:.3} | {:.3} | {:.2} | {} | {slabs} | {j_adaptive:.3e} | {j_fixed:.3e} |",
            a * 1e3,
            f * 1e3,
            a / f,
            win.window_kt_used,
        );
    }
}

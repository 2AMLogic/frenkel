//! Image-force lowering, barrier height against bias, and the WKB accuracy
//! on a three-layer stack (#442; design note `docs/design/m4-conduction.md`
//! section 2.2).
//!
//! Every reference is computed here from its formula, never read from
//! another simulator: the exact image-charge series (method of images
//! \[re-derived\]) for the lowering, a dense scan for the barrier maximum, and
//! a transfer matrix with BenDaniel–Duke matching \[textbook\] for the
//! transmission. Inputs are illustrative (`assumed`) except where the
//! well survey (#936) reuses sourced fixtures (`docs/data-provenance.md`).
//!
//! The 15 nm SiO2 barrier height is compared with Brewer et al., Appl. Phys.
//! Lett. 85, 4133 (2004), Fig. 3, in `brewer_fig3_fall_with_bias_is_read_and_compared`
//! (`docs/literature/image-force-barrier.md`).

mod common;
#[path = "common/graded.rs"]
mod graded;
#[path = "common/polarity.rs"]
mod polarity;
#[path = "conduction_barrier/wells.rs"]
mod wells;

use common::{layer, profile};
use frenkel::conduction::{Conduction, DirectTunnelling, ImageForce, PotentialProfile};
use frenkel::constants::{BOLTZMANN, ELECTRON_MASS, ELEMENTARY_CHARGE, HBAR, VACUUM_PERMITTIVITY};
use frenkel::parameter::Parameter;
use frenkel::testing::rel_err_ref;

const Q: f64 = ELEMENTARY_CHARGE.value();
const M0: f64 = ELECTRON_MASS.value();
const HB: f64 = HBAR.value();
const PI: f64 = std::f64::consts::PI;

fn dt() -> DirectTunnelling {
    DirectTunnelling::new(
        Parameter::assumed(5.0 * Q, "J"),
        Parameter::assumed(M0, "kg"),
    )
    .unwrap()
}

/// Exact image energy of a charge between two grounded planes, in J.
fn exact_image(x: f64, s: f64, eps_r: f64) -> f64 {
    let eps = eps_r * VACUUM_PERMITTIVITY.value();
    let mut sum = 0.0;
    for n in 1..200_000 {
        let n = n as f64;
        sum += x * x / (n * s * (n * n * s * s - x * x));
    }
    -(Q * Q / (16.0 * PI * eps)) * (1.0 / x + 2.0 * sum)
}

#[test]
fn lowering_is_symmetric_and_negative() {
    let m = ImageForce::new(2.5).unwrap();
    let s = 5e-9;
    for f in [0.01, 0.1, 0.3, 0.49] {
        let (a, b) = (m.lowering(f * s, s), m.lowering((1.0 - f) * s, s));
        assert!(a < 0.0 && rel_err_ref(a, b) < 1e-12, "{a} {b}");
    }
    // Deepest at the electrodes, shallowest at the middle.
    assert!(m.lowering(0.5 * s, s) > m.lowering(0.2 * s, s));
    assert_eq!(m.lowering(0.0, s), f64::NEG_INFINITY);
    assert!(ImageForce::new(0.0).is_err() && ImageForce::new(f64::NAN).is_err());
}

#[test]
fn midpoint_lowering_vanishes_as_one_over_s() {
    // At the middle, V_i = -4.6 lambda, lambda ~ 1/s. (At a *fixed* x the
    // form tends to the single-plane value as s grows, not to zero.)
    let m = ImageForce::new(2.5).unwrap();
    let a = m.lowering(0.5e-9 * 10.0, 1e-8);
    let b = m.lowering(0.5e-8 * 10.0, 1e-7);
    assert!(rel_err_ref(a / b, 10.0) < 1e-12);
    assert!(m.lowering(0.5 * 1e-3, 1e-3).abs() < 1e-4 * Q);
    assert!(rel_err_ref(a, -4.6 * m.lambda(1e-8)) < 1e-12);
}

/// The 1.15 form against the exact image series. Its agreement with the
/// series (within 20 % for 0.1 s <= x <= 0.9 s) is what fixes the 16 pi in
/// lambda; the 8 pi of the issue text would be a factor 2.3 off.
#[test]
fn lowering_matches_the_exact_image_series_within_20_percent() {
    let (s, eps_r) = (5e-9, 2.5);
    let m = ImageForce::new(eps_r).unwrap();
    let mut worst: f64 = 0.0;
    for i in 1..=9 {
        let x = 0.1 * i as f64 * s;
        let r = m.lowering(x, s) / exact_image(x, s, eps_r);
        worst = worst.max((r - 1.0).abs());
    }
    eprintln!("lowering vs exact image series: worst relative deviation {worst:.3}");
    assert!(worst < 0.20, "{worst}");
    // The exact series itself at s/2: -e^2 ln2 / (4 pi eps s).
    let mid =
        -(Q * Q * std::f64::consts::LN_2) / (4.0 * PI * eps_r * VACUUM_PERMITTIVITY.value() * s);
    assert!(rel_err_ref(exact_image(0.5 * s, s, eps_r), mid) < 1e-5);
    // With the issue's 8 pi the midpoint would be 2.3 times the exact one.
    assert!(rel_err_ref(-4.6 * 2.0 * m.lambda(s), mid) > 1.0);
}

#[test]
fn zero_bias_barrier_maximum_is_analytic() {
    let (t, phi, eps) = (5e-9, 3.0, 2.5);
    let m = ImageForce::new(eps).unwrap();
    let p = profile(&[layer(t, phi, 0.5)], 0.0);
    let want = phi * Q - 4.6 * m.lambda(t);
    let h = m.barrier_heights(&p);
    assert!(rel_err_ref(h.from_zl, want) < 1e-9 && rel_err_ref(h.from_z0, want) < 1e-9);
    // Without lowering it is the offset.
    let h0 = p.barrier_heights();
    assert!(rel_err_ref(h0.from_zl, phi * Q) < 1e-12);
    // The refined profile's own maximum converges to it from below.
    let mut last = f64::INFINITY;
    // Odd counts, so the midpoint is not itself a node.
    for n in [51, 201, 801] {
        let lp = p.with_image_force(&m, n).unwrap();
        let top = lp
            .segments()
            .iter()
            .flat_map(|s| [s.u_start, s.u_end])
            .fold(f64::NEG_INFINITY, f64::max);
        let err = (want - top).abs() / Q;
        assert!(err <= last);
        last = err;
    }
    assert!(last < 2e-3, "{last} eV");
}

fn scan_max(p: &PotentialProfile, m: &ImageForce) -> f64 {
    // Dense scan of U + V_i on the open stack (truncation not reached for
    // these thick layers).
    let s = p.thickness();
    let mut best = f64::NEG_INFINITY;
    for i in 1..200_000 {
        let x = s * i as f64 / 200_000.0;
        best = best.max(p.value(x).unwrap() + m.lowering(x, s));
    }
    best
}

#[test]
fn barrier_height_against_bias_matches_a_scan_in_both_polarities() {
    let m = ImageForce::new(2.5).unwrap();
    println!("15 nm layer, phi 3.0 eV, eps_opt 2.5: bias (V), barrier from z=L (eV)");
    let mut prev = f64::INFINITY;
    for v in [0.0, 0.5, 1.0, 2.0, 3.0] {
        let p = profile(&[layer(15e-9, 3.0, 0.5)], v);
        let h = m.barrier_heights(&p);
        println!("{v:4.1}  {:.4}", h.from_zl / Q);
        assert!(rel_err_ref(h.from_zl, scan_max(&p, &m)) < 1e-6, "V = {v}");
        // The barrier seen from z = L falls as the bias rises.
        assert!(h.from_zl < prev);
        prev = h.from_zl;
        // The two electrodes' Fermi levels differ by qV.
        assert!((h.from_z0 - h.from_zl - v * Q).abs() < 1e-9 * Q);
        // Field reversal: the mirrored bias gives the same maximum of U and
        // a Fermi-level swap.
        let pn = profile(&[layer(15e-9, 3.0, 0.5)], -v);
        let hn = m.barrier_heights(&pn);
        assert!(
            rel_err_ref(hn.from_z0, h.from_zl) < 1e-6 || v == 0.0,
            "V = {v}"
        );
    }
}

#[test]
fn thin_layer_barrier_collapses_to_the_fermi_level_not_below() {
    // s = 0.4 nm: the lowering at the middle, 4.6 lambda, exceeds 1 eV.
    let m = ImageForce::new(2.5).unwrap();
    let p = profile(&[layer(0.4e-9, 1.0, 0.5)], 0.0);
    assert!(4.6 * m.lambda(0.4e-9) > Q);
    let h = m.barrier_heights(&p);
    assert!(h.from_zl >= 0.0 && h.from_zl < Q, "{}", h.from_zl / Q);
    let lp = p.with_image_force(&m, 100).unwrap();
    for g in lp.segments() {
        assert!(g.u_start >= 0.0 && g.u_end >= 0.0 && g.u_start.is_finite());
    }
}

#[test]
fn lowered_profile_keeps_voltage_layers_and_zero_bias() {
    let m = ImageForce::new(2.5).unwrap();
    let ls = [
        layer(1e-9, 3.0, 0.5),
        layer(1.5e-9, 1.5, 0.3),
        layer(1e-9, 3.0, 0.5),
    ];
    let p = profile(&ls, 1.0);
    let lp = p.with_image_force(&m, 120).unwrap();
    assert_eq!(lp.applied_voltage(), p.applied_voltage());
    assert_eq!(lp.thickness(), p.thickness());
    for z in [0.1e-9, 1.2e-9, 2.0e-9, 3.2e-9, 3.49e-9] {
        assert_eq!(lp.layer_index(z).unwrap(), p.layer_index(z).unwrap());
        assert_eq!(lp.effective_mass(z).unwrap(), p.effective_mass(z).unwrap());
    }
    // Lowering never raises U.
    for z in [0.5e-9, 1.7e-9, 3.0e-9] {
        assert!(lp.value(z).unwrap() <= p.value(z).unwrap());
    }
    // Zero bias still gives exactly zero current.
    let p0 = profile(&ls, 0.0).with_image_force(&m, 120).unwrap();
    assert_eq!(dt().current_density(&p0, &[], 300.0).unwrap(), 0.0);
    assert!(p.with_image_force(&m, 1).is_err());
}

#[test]
fn off_by_default_and_vanishing_lowering_changes_nothing() {
    let p = profile(&[layer(3e-9, 3.0, 0.5)], 1.0);
    let j0 = dt().current_density(&p, &[], 300.0).unwrap();
    // A huge optical permittivity makes the lowering negligible.
    let weak = ImageForce::new(1e9).unwrap();
    let j1 = dt()
        .current_density(&p.with_image_force(&weak, 100).unwrap(), &[], 300.0)
        .unwrap();
    assert!(rel_err_ref(j1, j0) < 1e-4, "{j0} {j1}");
    // A realistic one raises the current.
    let m = ImageForce::new(2.5).unwrap();
    let j2 = dt()
        .current_density(&p.with_image_force(&m, 200).unwrap(), &[], 300.0)
        .unwrap();
    assert!(j2 > 1.5 * j0, "{j0} {j2}");
}

#[test]
fn wkb_exponent_is_converged_in_pieces() {
    let m = ImageForce::new(2.5).unwrap();
    let p = profile(&[layer(4e-9, 3.0, 0.5)], 1.0);
    let e = -Q;
    let a = dt().wkb_exponent(&p.with_image_force(&m, 200).unwrap(), e);
    let b = dt().wkb_exponent(&p.with_image_force(&m, 800).unwrap(), e);
    assert!(rel_err_ref(a, b) < 5e-3, "{a} {b}");
}

// ---------------------------------------------------------------------------
// WKB against a transfer matrix on a three-layer stack.
// ---------------------------------------------------------------------------

/// Transmission through a piecewise-constant potential by transfer matrices
/// in `(psi, psi'/m)`, both continuous across a step (BenDaniel–Duke).
/// `slices` are `(thickness, U, mass)`; the leads have mass `m0` and the
/// potentials `u_left` and `u_right`. The slice potential is the profile at
/// the slice centre. Energies in J.
fn transfer_t(slices: &[(f64, f64, f64)], u_left: f64, u_right: f64, e: f64) -> f64 {
    let (mut a, mut b, mut c, mut d) = (1.0, 0.0, 0.0, 1.0);
    for &(len, u, m) in slices {
        let g = 2.0 * m * (e - u) / (HB * HB);
        let (cs, sn_k, k_sn) = if g > 0.0 {
            let k = g.sqrt();
            ((k * len).cos(), (k * len).sin() / k, k * (k * len).sin())
        } else if g == 0.0 {
            // At the threshold E = U, sin(k len) / k tends to len.
            (1.0, len, 0.0)
        } else {
            let kp = (-g).sqrt();
            (
                (kp * len).cosh(),
                (kp * len).sinh() / kp,
                -kp * (kp * len).sinh(),
            )
        };
        let (ma, mb, mc, md) = (cs, m * sn_k, -k_sn / m, cs);
        let (na, nb) = (ma * a + mb * c, ma * b + mb * d);
        let (nc, nd) = (mc * a + md * c, mc * b + md * d);
        (a, b, c, d) = (na, nb, nc, nd);
    }
    let kl = (2.0 * M0 * (e - u_left)).sqrt() / HB;
    let kr = (2.0 * M0 * (e - u_right)).sqrt() / HB;
    let (p, q) = (kl / M0, kr / M0);
    // r [(c - i d p) - i q (a - i b p)] = i q (a + i b p) - (c + i d p)
    // with (re, im) pairs.
    let den = (c - q * b * p, -d * p - q * a);
    let num = (-q * b * p - c, q * a - d * p);
    let dd = den.0 * den.0 + den.1 * den.1;
    let r = (
        (num.0 * den.0 + num.1 * den.1) / dd,
        (num.1 * den.0 - num.0 * den.1) / dd,
    );
    // t = a (1 + r) + i b p (1 - r); i (x, y) = (-y, x).
    let t = (a * (1.0 + r.0) + b * p * r.1, a * r.1 + b * p * (1.0 - r.0));
    (q / p) * (t.0 * t.0 + t.1 * t.1)
}

#[test]
fn transfer_matrix_matches_the_rectangular_barrier_formula() {
    let (m, u0, len, e) = (M0, 3.0 * Q, 1.0e-9, 1.0 * Q);
    let t = transfer_t(&[(len, u0, m)], 0.0, 0.0, e);
    let k = (2.0 * m * e).sqrt() / HB;
    let kp = (2.0 * m * (u0 - e)).sqrt() / HB;
    let want = 1.0
        / (1.0 + ((k * k + kp * kp).powi(2) / (4.0 * k * k * kp * kp)) * (kp * len).sinh().powi(2));
    assert!(rel_err_ref(t, want) < 1e-9, "{t} {want}");

    // Threshold limit of the same formula as kp tends to zero.
    let t = transfer_t(&[(len, e, m)], 0.0, 0.0, e);
    assert!(rel_err_ref(t, 1.0 / (1.0 + (k * len / 2.0).powi(2))) < 1e-9);
}

/// Exponent window of a deep-tunnelling scan, as used by the #442 cases.
const DEEP: (f64, f64) = (4.0, 14.0);

/// Exponent window that selects the above-barrier energies, and only those.
///
/// `wkb::sqrt_g_integral` returns `0.0` whenever `U - E <= 0` at both ends of
/// a segment, `U` is linear inside a segment, and `kappa_integral` sums the
/// segments, so `DirectTunnelling::wkb_exponent` is **exactly** `0.0` when
/// and only when `E >= max(U)`. The window is therefore an exact selector,
/// not a tolerance, and `T_wkb` is then exactly 1
/// (`src/conduction/direct_tunnelling.rs`, module docs).
const ABOVE_BARRIER: (f64, f64) = (0.0, 0.0);

/// Maximum of `U` over the profile, in eV. `U` is linear in each segment, so
/// the segment ends are the only candidates.
fn profile_max_ev(p: &PotentialProfile) -> f64 {
    p.segments()
        .iter()
        .map(|s| s.u_start.max(s.u_end))
        .fold(f64::NEG_INFINITY, f64::max)
        / Q
}

/// Max `|ln(T_wkb / T_exact)|` over the energies (J, `U` scale) whose WKB
/// exponent lies in the closed window `win`, and how many energies that was.
///
/// `win` is `(4.0, 14.0)` for a deep-tunnelling scan (below 4 WKB is not a
/// deep-tunnelling claim; above 14 the transfer matrix loses `e^{wkb} * 1e-16`
/// to cancellation) and `(0.0, 0.0)` for an above-barrier scan, where the
/// exponent is *exactly* zero (see [`ABOVE_BARRIER`]).
///
/// `lead_ev` is how far the lead band bottoms lie below their Fermi levels
/// (eV): the leads are free-electron bands of mass `m0`, and above the barrier
/// the exact transmission is dominated by reflection at the lead/stack
/// interface, so this convention is load-bearing there. `n_per` is the number
/// of constant slices per profile segment.
///
/// `p` is the profile itself, not the layers, so the same body measures a
/// lowered profile ([`PotentialProfile::with_image_force`], #565) as well as
/// an unlowered one. **Total spatial resolution is `segments * n_per`**, and
/// lowering multiplies the segment count by `pieces`: a one-layer stack at
/// `pieces = 100` is ~100 segments, so a lowered case wants a `n_per` in the
/// single digits to cost what the unlowered `n_per = 400` cases cost.
fn wkb_vs_transfer(
    p: &PotentialProfile,
    e_lo_ev: f64,
    e_hi_ev: f64,
    win: (f64, f64),
    lead_ev: f64,
    n_per: usize,
) -> (usize, f64) {
    let steps = 700;
    let grid = (0..=steps).map(|i| e_lo_ev + (e_hi_ev - e_lo_ev) * f64::from(i) / f64::from(steps));
    let samples = transmission_errors(p, grid, win, lead_ev, n_per);
    let worst = samples.iter().map(|&(_, err)| err).fold(0.0, f64::max);
    (samples.len(), worst)
}

/// (Energy in eV, absolute log transmission error) for each eligible state.
fn transmission_errors(
    p: &PotentialProfile,
    grid_ev: impl Iterator<Item = f64>,
    win: (f64, f64),
    lead_ev: f64,
    n_per: usize,
) -> Vec<(f64, f64)> {
    assert!(!p.is_coaxial(), "segment interpolation is planar");
    // `with_image_force` leaves the applied bias unchanged, so the lead
    // convention below is the same for a lowered profile as for its parent.
    let v = p.applied_voltage();
    let mech = dt();
    let mut slices = Vec::new();
    for s in p.segments() {
        let h = (s.z_end - s.z_start) / n_per as f64;
        for i in 0..n_per {
            let zc = s.z_start + (i as f64 + 0.5) * h;
            slices.push((h, s.value(zc), s.effective_mass));
        }
    }
    // Leads: free-electron bands whose bottoms lie `lead_ev` below the Fermi
    // levels (0 at z = L, -qV at z = 0).
    let (u_left, u_right) = (-(v + lead_ev) * Q, -lead_ev * Q);
    let mut samples = Vec::new();
    for ev in grid_ev {
        let e = ev * Q;
        // Both leads must propagate. In particular the cathode band
        // bottom itself is not a scattering state.
        if e <= u_left.max(u_right) {
            continue;
        }
        let wkb = mech.wkb_exponent(p, e);
        assert!(wkb.is_finite(), "WKB at {ev} eV");
        if !(win.0..=win.1).contains(&wkb) {
            continue;
        }
        let exact = transfer_t(&slices, u_left, u_right, e);
        assert!(exact.is_finite() && exact > 0.0, "T = {exact} at {ev} eV");
        samples.push((ev, (-wkb - exact.ln()).abs()));
    }
    samples
}

fn monotone([a, b, c]: [f64; 3]) -> PotentialProfile {
    profile(
        &[layer(a, 3.0, 0.5), layer(b, 2.0, 0.4), layer(c, 1.0, 0.3)],
        1.0,
    )
}

fn double_barrier() -> PotentialProfile {
    profile(
        &[
            layer(1.0e-9, 3.0, 0.5),
            layer(1.5e-9, 1.5, 0.3),
            layer(1.0e-9, 3.0, 0.5),
        ],
        1.0,
    )
}

/// WKB against the transfer matrix on a three-layer stack. The numbers are
/// written into `docs/design/m4-conduction.md` (open question 5).
///
/// - A **monotone** stack (barrier 3.0, 2.0, 1.0 eV; masses 0.5, 0.4, 0.3)
///   has no well, so no resonance.
/// - A **double barrier** (3.0, 1.5, 3.0 eV) has a quantum well between two
///   barriers. WKB without reflection cannot see the resonance.
#[test]
fn wkb_error_against_transfer_matrix_on_three_layers() {
    let (n, worst) = wkb_vs_transfer(&monotone([1e-9; 3]), -1.0, 3.0, DEEP, 5.0, 400);
    eprintln!(
        "WKB vs transfer matrix, monotone three layers: {n} energies, \
         max |ln(T_wkb/T_exact)| = {worst:.3} (factor {:.2})",
        worst.exp()
    );
    assert!(n > 20);
    assert!(worst < 3.0, "{worst}");

    let (n, worst) = wkb_vs_transfer(&double_barrier(), -1.0, 2.5, DEEP, 5.0, 400);
    eprintln!(
        "WKB vs transfer matrix, double barrier: {n} energies, \
         max |ln(T_wkb/T_exact)| = {worst:.3} (factor {:.2})",
        worst.exp()
    );
    assert!(n > 20);
    // Resonant tunnelling: the exact transmission exceeds WKB by orders of
    // magnitude at the well's level. A bound, not a claim of accuracy.
    assert!(worst > 3.0 && worst < 12.0, "{worst}");
}

/// WKB against the transfer matrix on stacks **thinner than 3 nm** in total
/// (#553). The numbers are written into `docs/design/m4-conduction.md`
/// (open question 5).
///
/// Both stacks are monotone, deliberately: a sub-3 nm double barrier would
/// re-measure the #442 resonance (which already has its decades-scale
/// number) instead of isolating what thinness alone does.
#[test]
fn wkb_error_against_transfer_matrix_under_three_nm() {
    // Single layer, 1.5 nm. The barrier maximum must sit where the
    // above-barrier case below assumes it does, so a profile-convention
    // change cannot quietly move the scan off the barrier top.
    let single = [layer(1.5e-9, 3.0, 0.5)];
    assert!(
        (profile_max_ev(&profile(&single, 1.0)) - 3.0).abs() < 1e-12,
        "{}",
        profile_max_ev(&profile(&single, 1.0))
    );
    let (n, worst) = wkb_vs_transfer(&profile(&single, 1.0), -1.0, 3.0, DEEP, 5.0, 400);
    eprintln!(
        "WKB vs transfer matrix, single 1.5 nm layer: {n} energies, \
         max |ln(T_wkb/T_exact)| = {worst:.3} (factor {:.2})",
        worst.exp()
    );
    assert!(n > 20, "{n}");
    assert!(worst < 2.0, "{worst}");

    // The bound is a physics bound, not a discretization artifact: doubling
    // the slices per segment must not break it.
    let (n2, worst2) = wkb_vs_transfer(&profile(&single, 1.0), -1.0, 3.0, DEEP, 5.0, 800);
    eprintln!("  at 800 slices per layer: {n2} energies, {worst2:.3}");
    assert_eq!(n, n2);
    assert!(worst2 < 2.0, "{worst2}");
    assert!((worst - worst2).abs() < 0.05, "{worst} {worst2}");

    // Monotone multilayer, 2.0 nm total.
    let multi = monotone([0.8e-9, 0.7e-9, 0.5e-9]);
    assert!(multi.thickness() < 3e-9);
    let (n, worst) = wkb_vs_transfer(&multi, -1.0, 3.0, DEEP, 5.0, 400);
    eprintln!(
        "WKB vs transfer matrix, monotone 0.8/0.7/0.5 nm stack: {n} energies, \
         max |ln(T_wkb/T_exact)| = {worst:.3} (factor {:.2})",
        worst.exp()
    );
    assert!(n > 20, "{n}");
    assert!(worst < 2.0, "{worst}");
}

/// WKB against the transfer matrix **above the barrier maximum** (#553),
/// where `T_wkb` is exactly 1 so the error is `|ln T_exact|`.
///
/// There the exact transmission is dominated by reflection at the lead/stack
/// interface — a potential step *and* a BenDaniel-Duke mass step (lead `m0`
/// against the layer's 0.5 m0) — which WKB omits entirely. The bound
/// therefore moves with the assumed lead band bottom, so it is measured at
/// two depths and both are recorded.
#[test]
fn wkb_error_against_transfer_matrix_above_the_barrier() {
    let single = [layer(1.5e-9, 3.0, 0.5)];
    let p = profile(&single, 1.0);
    let u_max = profile_max_ev(&p);
    assert!((u_max - 3.0).abs() < 1e-12, "{u_max}");

    // Just above the maximum, where the over-barrier reflection is largest,
    // up to 5 eV. `ABOVE_BARRIER` admits an energy only if the WKB exponent
    // is exactly 0, so an `n` in the hundreds is also the check that the
    // scan did not start below the barrier top.
    let mut bounds = Vec::new();
    for lead_ev in [5.0, 10.0] {
        let (n, worst) = wkb_vs_transfer(&p, u_max + 0.05, 5.0, ABOVE_BARRIER, lead_ev, 400);
        eprintln!(
            "WKB vs transfer matrix, single 1.5 nm layer above the barrier \
             ({lead_ev} eV lead depth): {n} energies, \
             max |ln(T_wkb/T_exact)| = {worst:.3} (factor {:.2})",
            worst.exp()
        );
        // Every energy in the scan is above the maximum, so all 701 are in
        // window; `> 20` would not catch a scan that slipped below the top.
        assert!(n > 500, "{n}");
        assert!(worst < 2.0, "{worst}");
        // Not a decades-scale failure like the #442 resonance.
        assert!(worst > 0.1, "{worst}");
        bounds.push(worst);
    }
    let (at_five, at_ten) = (bounds[0], bounds[1]);
    // The error is the lead/stack interface reflection, so a deeper lead —
    // a larger potential step at the same mass step — must make it worse.
    // This is why a single number would be partly an artifact of the lead.
    assert!(at_ten > at_five, "{at_five} {at_ten}");

    // The same discretization check as the sub-3 nm case: above the barrier
    // the transfer matrix is oscillatory rather than exponential, and
    // `k * h` is small, so doubling the slices must change nothing.
    let (n, worst) = wkb_vs_transfer(&p, u_max + 0.05, 5.0, ABOVE_BARRIER, 5.0, 800);
    eprintln!("  at 800 slices per layer: {n} energies, {worst:.3}");
    assert!((worst - at_five).abs() < 1e-3, "{worst} {at_five}");
}

/// WKB against the transfer matrix on the **image-force-lowered** profile
/// (#565) — the one range `docs/design/m4-conduction.md` question 5 still
/// recorded as unmeasured after #553.
///
/// The stack is chosen so the *lowered* maximum of `U` lands **inside** the
/// integrated direct-tunnelling energy window (`window_kt * k_B T` above the
/// cathode Fermi level, read from the mechanism here rather than assumed).
/// That is what distinguishes this case from the two unlowered ones: their
/// maxima sit 3.0 and 2.4 eV up, far outside the window, so their
/// above-barrier bounds are bounds on `T` that cannot reach `J`. Here the
/// maximum is inside it, so the same bound does reach the integrand.
///
/// `n_per` is 8, not the 400 of the unlowered cases: `pieces` multiplies the
/// segment count, so 100 pieces at `n_per = 8` is 800 slices in total —
/// twice the unlowered cases rather than 100 times them. The measured figures
/// are unchanged from `n_per = 4` to `n_per = 32` (flat to four decimals), so
/// nothing is bought by paying more.
#[test]
fn wkb_error_against_transfer_matrix_on_the_lowered_profile() {
    let m = ImageForce::new(2.5).unwrap();
    // 0.8 nm, 1.5 eV, 0.5 m0 at 0.5 V. Thin and low enough that the lowering
    // (4.6 lambda = 0.80 eV at this thickness) brings the maximum into the
    // window, while still leaving energies in the deep-tunnelling window.
    // The fully collapsed stack of
    // `thin_layer_barrier_collapses_to_the_fermi_level_not_below` (0.4 nm,
    // 1.0 eV, V = 0) would not: measured under #565, its lowered maximum of
    // `U` is 0.0 eV, so every energy is above the barrier and a `DEEP` scan
    // over `[-1, 0]` eV selects none of 701.
    let thin = [layer(0.8e-9, 1.5, 0.5)];
    let bare = profile(&thin, 0.5);
    let lowered = bare.with_image_force(&m, 100).unwrap();

    // The integrated window, from the mechanism's own quadrature rather than
    // a transcribed 40: ~1.034 eV at 300 K for the current default.
    let kt = BOLTZMANN.value() * 300.0;
    let window_ev = dt().quadrature().window_kt * kt / Q;
    let (bare_max, u_max) = (profile_max_ev(&bare), profile_max_ev(&lowered));
    eprintln!(
        "WKB vs transfer matrix, image-force-lowered 0.8 nm layer (1.5 eV, \
         0.5 m0, eps_opt 2.5, 100 pieces) at 0.5 V: max U {bare_max:.4} -> \
         {u_max:.4} eV (lowered by {:.4}), integrated DT window \
         {window_ev:.4} eV",
        bare_max - u_max
    );
    // The point of the case: the lowered maximum is *inside* the window the
    // DT energy integral actually covers, unlike either #553 stack.
    assert!(u_max < window_ev, "{u_max} {window_ev}");
    assert!(bare_max - u_max > 0.5, "{bare_max} {u_max}");

    // Deep tunnelling on the lowered profile. The `[4, 14]` window is
    // populated for this stack, so the range is measured rather than
    // recorded as empty.
    let (n_deep, worst_deep) = wkb_vs_transfer(&lowered, -1.0, u_max, DEEP, 5.0, 8);
    eprintln!(
        "  deep-tunnelling window on the lowered profile: {n_deep} energies, \
         max |ln(T_wkb/T_exact)| = {worst_deep:.3} (factor {:.2})",
        worst_deep.exp()
    );
    assert!(n_deep > 20, "{n_deep}");
    assert!(worst_deep < 2.0, "{worst_deep}");
    // Lowering does not degrade the channel here: the same stack unlowered is
    // no better (measured 1.380 against 1.197), so the prefactor-level
    // verdict of #442/#553 is not an artefact of leaving lowering off.
    let (n_bare, worst_bare) = wkb_vs_transfer(&bare, -1.0, bare_max, DEEP, 5.0, 400);
    eprintln!(
        "  the same stack unlowered, for contrast: {n_bare} energies, \
         max |ln(T_wkb/T_exact)| = {worst_bare:.3} (factor {:.2})",
        worst_bare.exp()
    );
    assert!(worst_deep < worst_bare, "{worst_deep} {worst_bare}");

    // Above the lowered maximum, at both lead depths of the #553 case.
    let mut bounds = Vec::new();
    for lead_ev in [5.0, 10.0] {
        let (n, worst) = wkb_vs_transfer(&lowered, u_max + 0.05, 5.0, ABOVE_BARRIER, lead_ev, 8);
        eprintln!(
            "  above the lowered maximum ({lead_ev} eV lead depth): {n} energies, \
             max |ln(T_wkb/T_exact)| = {worst:.3} (factor {:.2})",
            worst.exp()
        );
        // `ABOVE_BARRIER` admits an energy only at an exactly-zero exponent,
        // so a full scan is also the check that it started above the top.
        assert!(n > 500, "{n}");
        // Prefactor-level, not a decades-scale failure like the #442
        // resonance — the whole question this case was opened to settle.
        assert!(worst > 0.1 && worst < 3.0, "{worst}");
        bounds.push(worst);
    }
    // Same lead-depth dependence as the unlowered case: a deeper lead is a
    // larger step at the same mass step, so the bound must get worse.
    assert!(bounds[1] > bounds[0], "{bounds:?}");

    // Stable under refinement of the lowering itself: doubling `pieces`
    // re-discretises the smooth lowered form, so an agreement here is what
    // makes the figures above WKB-vs-exact statements rather than artefacts
    // of a 100-piece profile.
    let fine = bare.with_image_force(&m, 200).unwrap();
    let u_fine = profile_max_ev(&fine);
    let (n_deep2, worst_deep2) = wkb_vs_transfer(&fine, -1.0, u_fine, DEEP, 5.0, 8);
    let (n_above2, worst_above2) =
        wkb_vs_transfer(&fine, u_fine + 0.05, 5.0, ABOVE_BARRIER, 5.0, 8);
    eprintln!(
        "  at 200 pieces: max U {u_fine:.4} eV, deep {n_deep2} energies \
         {worst_deep2:.3}, above {n_above2} energies {worst_above2:.3}"
    );
    assert!((u_fine - u_max).abs() < 5e-3, "{u_fine} {u_max}");
    assert_eq!(n_deep, n_deep2);
    assert!(
        (worst_deep - worst_deep2).abs() < 0.05,
        "{worst_deep} {worst_deep2}"
    );
    assert!(
        (bounds[0] - worst_above2).abs() < 0.05,
        "{} {worst_above2}",
        bounds[0]
    );
}

/// Brewer et al., Appl. Phys. Lett. 85, 4133 (2004), Fig. 3 \[read\]: the
/// simulated silicon-side barrier of a 15 nm SiO2 film (`ε_opt` 2.5) falls
/// from about 4.12 eV at 0.8 V to 3.90 eV at 2 V and 3.81 eV at 3 V, read off
/// the plotted curve (about +-0.02 eV). Their flat-band voltage is 0.7 V, so
/// the oxide bias is `V - 0.7`. The paper's Eq. 3 prints `λ` with `8π`, which
/// this engine's `16π` form reproduces at `ε_opt / 2`. The offset (3.0 eV) is
/// illustrative, so only the fall from 0.8 V is compared.
#[test]
fn brewer_fig3_fall_with_bias_is_read_and_compared() {
    let fall = |eps: f64, v: f64| {
        let m = ImageForce::new(eps).unwrap();
        let at = |v: f64| {
            let p = profile(&[layer(15e-9, 3.0, 0.5)], v - 0.7);
            m.barrier_heights(&p).from_zl / Q
        };
        at(0.8) - at(v)
    };
    let paper = [(2.0, 4.12 - 3.90), (3.0, 4.12 - 3.81)];
    for (v, d) in paper {
        let (f16, f8) = (fall(2.5, v), fall(1.25, v));
        eprintln!("V {v}: paper {d:.3} eV, 16pi {f16:.3} eV, 8pi {f8:.3} eV");
        // The printed 8π form reproduces the figure to its reading error.
        assert!((f8 - d).abs() < 0.03, "8pi V = {v}: {f8} vs {d}");
        // The 16π form falls short of it by more than that error.
        assert!(d - f16 > 0.05, "16pi V = {v}: {f16} vs {d}");
    }
}

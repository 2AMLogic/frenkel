//! Trend-shape, regime, orientation and Airy-reference tests of the M4
//! pre-breakdown mechanisms (#14): Fowler–Nordheim, direct tunnelling (WKB
//! with the Tsu–Esaki supply) and Poole–Frenkel.
//!
//! Every reference is computed here from its formula (design note
//! `docs/design/m4-conduction.md` sections 2.1 to 2.3 and 6), never read from
//! another simulator's output. All barrier heights, masses, Fermi energies,
//! trap depths, permittivities, prefactors, thicknesses and biases below are
//! illustrative `assumed` numbers chosen to exercise the formulas; none is
//! material data and no test treats one as reference data
//! (`docs/data-provenance.md`).
//!
//! The exact transmission of a trapezoidal barrier uses Airy functions
//! written here, test-only, from NIST DLMF chapter 9 \[textbook\]: the
//! Maclaurin series (9.4) with `Ai(0)` and `Ai'(0)` from 9.2.3 and 9.2.4 and
//! `Γ(1/3)` computed by Gauss–Legendre quadrature; the large-argument
//! expansions (9.7) for `Bi`; and, for `Ai` away from the origin, the
//! modified-Bessel form (9.6.1, 9.6.2) with the integral representation of
//! `K_ν` (DLMF 10.32.9), also by Gauss–Legendre. They are checked against the
//! Wronskian `Ai Bi' − Ai' Bi = 1/π` (DLMF 9.2.7), which ties the two
//! independent routes together, and at the hand-over points.

use frenkel::conduction::direct_tunnelling::DtQuadrature;
use frenkel::conduction::fowler_nordheim::{prefactor_a, slope_b};
use frenkel::conduction::{
    Conduction, ConductionError, ConductionLayer, DirectTunnelling, FowlerNordheim, Lowering,
    PooleFrenkel, PotentialProfile,
};
use frenkel::constants::{BOLTZMANN, ELECTRON_MASS, ELEMENTARY_CHARGE, HBAR};
use frenkel::fields::{solve_stack_uncharged, Layer};
use frenkel::numerics::GaussLegendre;
use frenkel::parameter::{Parameter, Source, UnitMismatch};

const Q: f64 = ELEMENTARY_CHARGE.value();
const M0: f64 = ELECTRON_MASS.value();
const HB: f64 = HBAR.value();
const KB: f64 = BOLTZMANN.value();
const PI: f64 = std::f64::consts::PI;

// ---------------------------------------------------------------------------
// Illustrative (assumed) inputs. Not material data.
// ---------------------------------------------------------------------------

/// One conduction layer: thickness (m), barrier offset (eV), mass (m0).
fn layer(t: f64, phi_ev: f64, m: f64) -> ConductionLayer {
    ConductionLayer::from_ev(
        Layer::new(t, 3.9),
        phi_ev,
        Source::Assumed,
        m,
        Source::Assumed,
    )
    .unwrap()
}

fn profile(layers: &[ConductionLayer], v: f64) -> PotentialProfile {
    let geo: Vec<Layer> = layers.iter().map(ConductionLayer::layer).collect();
    let sol = solve_stack_uncharged(&geo, v).unwrap();
    PotentialProfile::new(layers, &sol).unwrap()
}

fn single(t: f64, phi_ev: f64, m: f64, v: f64) -> PotentialProfile {
    profile(&[layer(t, phi_ev, m)], v)
}

/// DT with an assumed electrode: `E_F` in eV, `m_t` in m0.
fn dt(ef_ev: f64, mt: f64) -> DirectTunnelling {
    DirectTunnelling::new(
        Parameter::new(ef_ev * Q, "J", Source::Assumed, None),
        Parameter::new(mt * M0, "kg", Source::Assumed, None),
    )
    .unwrap()
}

/// PF with an assumed trap depth (eV), optical permittivity and prefactor.
fn pf(phi_t_ev: f64, eps_opt: f64, mu_nc: f64, lowering: Lowering) -> PooleFrenkel {
    PooleFrenkel::new(
        Parameter::new(phi_t_ev * Q, "J", Source::Assumed, None),
        Parameter::new(eps_opt, "1", Source::Assumed, None),
        Parameter::new(mu_nc, "1/(V m s)", Source::Assumed, None),
        lowering,
    )
    .unwrap()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / a.abs().max(b.abs())
}

/// Least-squares line `y = slope x + intercept`.
fn fit(x: &[f64], y: &[f64]) -> (f64, f64) {
    let n = x.len() as f64;
    let mx = x.iter().sum::<f64>() / n;
    let my = y.iter().sum::<f64>() / n;
    let sxy: f64 = x.iter().zip(y).map(|(a, b)| (a - mx) * (b - my)).sum();
    let sxx: f64 = x.iter().map(|a| (a - mx) * (a - mx)).sum();
    let slope = sxy / sxx;
    (slope, my - slope * mx)
}

// ---------------------------------------------------------------------------
// Test-only Airy functions (DLMF chapter 9) and a minimal complex type.
// ---------------------------------------------------------------------------

/// `Γ(1/3) = 3 ∫_0^∞ exp(−u^3) du` (substituting `t = u^3` in Euler's
/// integral), by composite Gauss–Legendre on `[0, 6]` (`e^{−216}` is the
/// neglected tail).
fn gamma_one_third() -> f64 {
    let gl = GaussLegendre::new(20).unwrap();
    let n = 60;
    let h = 6.0 / n as f64;
    (0..n)
        .map(|i| gl.integrate(|u| (-u * u * u).exp(), i as f64 * h, (i + 1) as f64 * h))
        .sum::<f64>()
        * 3.0
}

/// Airy functions at `x >= 0`, scaled: `ai = Ai e^ξ`, `aip = Ai' e^ξ`,
/// `bi = Bi e^{−ξ}`, `bip = Bi' e^{−ξ}`, with `ξ = (2/3) x^{3/2}`.
#[derive(Debug, Clone, Copy)]
struct Airy {
    ai: f64,
    aip: f64,
    bi: f64,
    bip: f64,
    xi: f64,
}

/// Below this argument `Ai`, `Ai'` come from the series; above it from the
/// `K_ν` integrals (the series cancels for `Ai` at large `x`).
const AI_SWITCH: f64 = 1.0;
/// Below this argument `Bi`, `Bi'` come from the series (all terms positive,
/// no cancellation); above it from the asymptotic expansion.
const BI_SWITCH: f64 = 12.0;

fn airy(x: f64) -> Airy {
    assert!(x >= 0.0);
    let xi = 2.0 / 3.0 * x.powf(1.5);
    let b = if x < BI_SWITCH {
        airy_series(x, xi)
    } else {
        airy_asymptotic(x, xi)
    };
    let (ai, aip) = if x < AI_SWITCH {
        let s = airy_series(x, xi);
        (s.ai, s.aip)
    } else {
        airy_ai_from_k(x, xi)
    };
    Airy { ai, aip, ..b }
}

/// Scaled `e^ξ K_ν(ξ) = ∫_0^∞ exp(−ξ (cosh t − 1)) cosh(ν t) dt` (DLMF
/// 10.32.9), by composite Gauss–Legendre on `[0, t_max]` where the exponent
/// reaches 750. `cosh t − 1` is written `2 sinh²(t/2)` to keep precision.
fn scaled_k(nu: f64, xi: f64) -> f64 {
    let gl = GaussLegendre::new(20).unwrap();
    let t_max = (1.0 + 750.0 / xi).acosh();
    let n = 60;
    let h = t_max / n as f64;
    (0..n)
        .map(|i| {
            gl.integrate(
                |t| {
                    let s = (0.5 * t).sinh();
                    (-xi * 2.0 * s * s).exp() * (nu * t).cosh()
                },
                i as f64 * h,
                (i + 1) as f64 * h,
            )
        })
        .sum()
}

/// Scaled `Ai e^ξ`, `Ai' e^ξ` from `Ai = (1/π) sqrt(x/3) K_{1/3}(ξ)` and
/// `Ai' = −(x / (π √3)) K_{2/3}(ξ)` (DLMF 9.6.1, 9.6.2).
fn airy_ai_from_k(x: f64, xi: f64) -> (f64, f64) {
    let ai = (x / 3.0).sqrt() / PI * scaled_k(1.0 / 3.0, xi);
    let aip = -x / (PI * 3f64.sqrt()) * scaled_k(2.0 / 3.0, xi);
    (ai, aip)
}

/// Maclaurin series, DLMF 9.4.1 to 9.4.4:
/// `Ai = c1 f − c2 g`, `Bi = √3 (c1 f + c2 g)`, with `c1 = Ai(0)`,
/// `c2 = −Ai'(0)` (DLMF 9.2.3, 9.2.4) and `Γ(2/3) = 2π / (√3 Γ(1/3))`.
fn airy_series(x: f64, xi: f64) -> Airy {
    let g13 = gamma_one_third();
    let g23 = 2.0 * PI / (3f64.sqrt() * g13);
    let c1 = 1.0 / (3f64.powf(2.0 / 3.0) * g23);
    let c2 = 1.0 / (3f64.powf(1.0 / 3.0) * g13);
    let x3 = x * x * x;
    // f = sum t_k, t_k = t_{k-1} x^3 / ((3k-1) 3k); f' terms d_k.
    // g = sum s_k, s_k = s_{k-1} x^3 / (3k (3k+1)); g' terms e_k.
    let (mut f, mut fp, mut g, mut gp) = (1.0, 0.0, x, 1.0);
    let (mut t, mut d, mut s, mut e) = (1.0, x * x / 2.0, x, 1.0);
    fp += d;
    for k in 1..200 {
        let kf = k as f64;
        t *= x3 / ((3.0 * kf - 1.0) * 3.0 * kf);
        s *= x3 / (3.0 * kf * (3.0 * kf + 1.0));
        e *= x3 / (3.0 * kf * (3.0 * kf - 2.0));
        f += t;
        g += s;
        gp += e;
        if k >= 2 {
            d *= x3 / ((3.0 * kf - 1.0) * (3.0 * kf - 3.0));
            fp += d;
        }
        if t.abs() < 1e-18 * f.abs() && s.abs() < 1e-18 * g.abs() && e.abs() < 1e-18 * gp.abs() {
            break;
        }
    }
    let r3 = 3f64.sqrt();
    let (ai, aip) = (c1 * f - c2 * g, c1 * fp - c2 * gp);
    let (bi, bip) = (r3 * (c1 * f + c2 * g), r3 * (c1 * fp + c2 * gp));
    let (up, dn) = (xi.exp(), (-xi).exp());
    Airy {
        ai: ai * up,
        aip: aip * up,
        bi: bi * dn,
        bip: bip * dn,
        xi,
    }
}

/// Large-`x` expansions, DLMF 9.7.5 to 9.7.8, with `u_k`, `v_k` of DLMF
/// 9.7.2, summed up to the smallest term.
fn airy_asymptotic(x: f64, xi: f64) -> Airy {
    let (mut u, mut su_a, mut su_b, mut sv_a, mut sv_b) = (1.0, 1.0, 1.0, 1.0, 1.0);
    let mut last = f64::INFINITY;
    let mut xik = 1.0;
    for k in 1..60 {
        let kf = k as f64;
        u *= (6.0 * kf - 5.0) * (6.0 * kf - 3.0) * (6.0 * kf - 1.0)
            / ((2.0 * kf - 1.0) * 216.0 * kf);
        let v = -(6.0 * kf + 1.0) / (6.0 * kf - 1.0) * u;
        xik *= xi;
        let term = u / xik;
        if term.abs() >= last || term.abs() < 1e-18 {
            break;
        }
        last = term.abs();
        let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
        su_a += sign * term;
        su_b += term;
        sv_a += sign * v / xik;
        sv_b += v / xik;
    }
    let q = x.powf(0.25);
    let rp = PI.sqrt();
    Airy {
        ai: su_a / (2.0 * rp * q),
        aip: -q * sv_a / (2.0 * rp),
        bi: su_b / (rp * q),
        bip: q * sv_b / rp,
        xi,
    }
}

#[derive(Debug, Clone, Copy)]
struct C(f64, f64);

impl C {
    fn add(self, o: C) -> C {
        C(self.0 + o.0, self.1 + o.1)
    }
    fn mul(self, o: C) -> C {
        C(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
    fn scale(self, s: f64) -> C {
        C(self.0 * s, self.1 * s)
    }
    fn div(self, o: C) -> C {
        let d = o.0 * o.0 + o.1 * o.1;
        C(
            (self.0 * o.0 + self.1 * o.1) / d,
            (self.1 * o.0 - self.0 * o.1) / d,
        )
    }
    fn norm2(self) -> f64 {
        self.0 * self.0 + self.1 * self.1
    }
}

/// Exact (Airy-function) transmission of a one-mass trapezoidal barrier, and
/// the reflection probability, for an electron at energy `eps` above the
/// cathode Fermi level.
///
/// Cathode-origin coordinate `s`: the cathode (`s < 0`) has band bottom
/// `−ef`, the barrier (`0 < s < t`) is `U = phi − qv s / t`, the anode
/// (`s > t`) has band bottom `−ef − qv`. One mass `m` everywhere. Inside the
/// barrier `ψ = a Ai(ζ) + b Bi(ζ)` with `ζ = λ ((phi − eps)/(qF) − s)`,
/// `λ = (2 m q F / ħ²)^{1/3}`; `ψ` and `ψ'` are matched at both interfaces.
/// Valid for `ζ >= 0` across the barrier (no classical turning point
/// inside), which is the deep-tunnelling range compared here. Written in the
/// scaled Airy functions so that `Bi` never overflows.
fn exact_trapezoid(m: f64, phi: f64, qv: f64, t: f64, ef: f64, eps: f64) -> (f64, f64) {
    let qf = qv / t;
    let lam = (2.0 * m * qf / (HB * HB)).cbrt();
    let z0 = lam * (phi - eps) / qf;
    let zt = lam * (phi - qv - eps) / qf;
    assert!(zt >= 0.0, "turning point inside the barrier");
    let k1 = (2.0 * m * (eps + ef)).sqrt() / HB;
    let k3 = (2.0 * m * (eps + ef + qv)).sqrt() / HB;
    let a0 = airy(z0);
    let at = airy(zt);
    let d = a0.xi - at.xi;
    let e2 = (-2.0 * d).exp();
    let r = k3 / lam;
    let ah = C(at.bip, r * at.bi);
    let bh = C(-at.aip, -r * at.ai);
    let p = ah.scale(a0.ai * e2).add(bh.scale(a0.bi)).scale(PI);
    let qq = ah.scale(a0.aip * e2).add(bh.scale(a0.bip)).scale(-lam * PI);
    // denom = P' + Q' / (i k1)
    let denom = p.add(qq.div(C(0.0, k1)));
    let tau_scaled = C(2.0, 0.0).div(denom); // tau = tau_scaled e^{-D}
    let trans = k3 / k1 * tau_scaled.norm2() * e2;
    // r = P - 1 = tau P' e^{D} - 1 = tau_scaled P' - 1.
    let refl = tau_scaled.mul(p).add(C(-1.0, 0.0)).norm2();
    (trans, refl)
}

// ---------------------------------------------------------------------------
// Airy reference checks.
// ---------------------------------------------------------------------------

#[test]
fn airy_passes_the_wronskian() {
    let mut worst: f64 = 0.0;
    for i in 0..=400 {
        let x = i as f64 * 0.05;
        let a = airy(x);
        let w = a.ai * a.bip - a.aip * a.bi;
        worst = worst.max(rel(w, 1.0 / PI));
    }
    for x in [25.0, 50.0, 100.0, 400.0, 1000.0] {
        // Bi(1000) overflows f64 unscaled; the scaled form does not.
        let a = airy(x);
        assert!(a.bi.is_finite() && a.ai.is_finite());
        let w = a.ai * a.bip - a.aip * a.bi;
        worst = worst.max(rel(w, 1.0 / PI));
    }
    eprintln!("Airy Wronskian worst relative error: {worst:e}");
    assert!(worst < 1e-12, "{worst}");
}

#[test]
fn airy_routes_agree_at_the_hand_over_points() {
    // Ai: series against the K_nu integral at AI_SWITCH and a little above.
    let mut worst: f64 = 0.0;
    for x in [AI_SWITCH, 2.0, 3.0] {
        let xi = 2.0 / 3.0 * x.powf(1.5);
        let s = airy_series(x, xi);
        let (ai, aip) = airy_ai_from_k(x, xi);
        worst = worst.max(rel(s.ai, ai)).max(rel(s.aip, aip));
    }
    // Bi: series against the asymptotic expansion at BI_SWITCH; Ai: K_nu
    // integral against the asymptotic expansion there.
    let x = BI_SWITCH;
    let xi = 2.0 / 3.0 * x.powf(1.5);
    let s = airy_series(x, xi);
    let a = airy_asymptotic(x, xi);
    let (ai, aip) = airy_ai_from_k(x, xi);
    worst = worst
        .max(rel(s.bi, a.bi))
        .max(rel(s.bip, a.bip))
        .max(rel(ai, a.ai))
        .max(rel(aip, a.aip));
    eprintln!("Airy routes at the hand-over points: worst {worst:e}");
    assert!(worst < 1e-11, "{worst}");
    // Ai(0) and Bi(0) = √3 Ai(0) (DLMF 9.2.3, 9.2.5).
    let z = airy(0.0);
    assert!(rel(z.bi, 3f64.sqrt() * z.ai) < 1e-15);
}

#[test]
fn exact_trapezoid_conserves_flux() {
    // A thin, transparent barrier where T is not negligible against 1.
    let m = 0.5 * M0;
    let mut worst: f64 = 0.0;
    for eps_ev in [-2.0, -1.0, -0.5, 0.0, 0.2] {
        let (t, r) = exact_trapezoid(m, 3.0 * Q, 1.0 * Q, 0.4e-9, 5.0 * Q, eps_ev * Q);
        assert!(t > 1e-4 && t < 1.0);
        worst = worst.max((t + r - 1.0).abs());
    }
    eprintln!("Airy exact T + R - 1 worst: {worst:e}");
    assert!(worst < 1e-12, "{worst}");
}

/// DT acceptance (a): WKB `T(E)` against the exact Airy transmission of a
/// one-mass trapezoidal barrier (3 eV, 0.5 m0, 3 nm, 1 V; cathode band 5 eV
/// deep), in the deep-tunnelling range only: `ζ >= 2` at the anode side of
/// the barrier, i.e. at least 2 Airy lengths from a turning point, and
/// energies from 2 eV below to just under the barrier at the anode.
///
/// **Measured** (201 energies, all with `ζ >= 2`): the largest
/// `|ln(T_WKB / T_exact)|` is 1.37, i.e. WKB is within a factor 3.94 of the
/// exact transmission. The 2026-11-05 starting guess of "a factor of 2" was
/// not met. The error is the interface-matching prefactor that WKB without
/// reflection leaves out: for a one-mass barrier it is
/// `[4 k1 κ0 / (k1² + κ0²)] [4 k3 κt / (k3² + κt²)]`, each factor at most 2,
/// so the product is at most 4 (`ln 4 = 1.386`; the measured 1.37 sits at that
/// ceiling). It is a bounded factor that does not shrink
/// with barrier depth; it does not grow with the exponent either, which is
/// what the `ln J` trends below rely on. Tolerance: `|ln| < 1.5` (factor
/// 4.5). This answers design note open question 5 for this geometry: WKB
/// gives the exponent, not the prefactor, to better than a factor of 4.
#[test]
fn dt_wkb_against_exact_airy_in_deep_tunnelling() {
    let (m, phi, v, t, ef) = (0.5, 3.0, 1.0, 3e-9, 5.0);
    let mech = dt(ef, 1.0);
    let p = single(t, phi, m, v);
    let qf = v * Q / t;
    let lam = (2.0 * m * M0 * qf / (HB * HB)).cbrt();
    let mut worst: f64 = 0.0;
    let mut n = 0;
    for i in 0..=200 {
        let eps = (-2.0 + i as f64 * 0.01) * Q;
        let zt = lam * (phi * Q - v * Q - eps) / qf;
        if zt < 2.0 {
            continue;
        }
        n += 1;
        let (exact, _) = exact_trapezoid(m * M0, phi * Q, v * Q, t, ef * Q, eps);
        // V > 0: cathode at z = L, its Fermi level is 0 on the U scale.
        let wkb = mech.transmission(&p, eps);
        worst = worst.max((wkb / exact).ln().abs());
    }
    eprintln!(
        "WKB vs Airy: {n} energies, max |ln(T_wkb/T_exact)| = {worst} (factor {})",
        worst.exp()
    );
    assert!(n > 50);
    assert!(worst < 1.5, "{worst}");
}

// ---------------------------------------------------------------------------
// Fowler–Nordheim.
// ---------------------------------------------------------------------------

#[test]
fn fn_is_a_straight_line_with_slope_minus_b() {
    let (t, phi, m) = (5e-9, 3.0, 0.5);
    let mut x = Vec::new();
    let mut y = Vec::new();
    let mut last = 0.0;
    for i in 0..12 {
        let v = 4.0 + 0.5 * i as f64; // q V > phi throughout
        let p = single(t, phi, m, v);
        let j = FowlerNordheim.current_density(&p, &[], 300.0).unwrap();
        assert!(j > last, "J rises monotonically with F");
        last = j;
        let f = v / t;
        x.push(1.0 / f);
        y.push((j / (f * f)).ln());
    }
    // Reference from the formula of design note 2.1, written here.
    let b = 4.0 * (2.0 * m * M0).sqrt() * (phi * Q).powf(1.5) / (3.0 * HB * Q);
    let a = Q.powi(3) * M0 / (16.0 * PI * PI * HB * m * M0 * phi * Q);
    let (slope, intercept) = fit(&x, &y);
    eprintln!(
        "FN slope rel err {:e}, intercept abs err {:e}",
        rel(slope, -b),
        (intercept - a.ln()).abs()
    );
    assert!(rel(slope, -b) < 1e-9, "slope {slope} vs {}", -b);
    assert!((intercept - a.ln()).abs() < 1e-8);
}

#[test]
fn fn_b_scales_with_barrier_and_mass() {
    let (phi, m) = (3.0 * Q, 0.5 * M0);
    assert!(rel(slope_b(2.0 * phi, m) / slope_b(phi, m), 2f64.powf(1.5)) < 1e-14);
    assert!(rel(slope_b(phi, 4.0 * m) / slope_b(phi, m), 2.0) < 1e-14);
    // A is inversely proportional to both.
    assert!(rel(prefactor_a(2.0 * phi, m) / prefactor_a(phi, m), 0.5) < 1e-14);
    assert!(rel(prefactor_a(phi, 4.0 * m) / prefactor_a(phi, m), 0.25) < 1e-14);
    // The coefficients of a profile are these functions of the profile data.
    let c = FowlerNordheim
        .coefficients(&single(5e-9, 3.0, 0.5, 6.0))
        .unwrap();
    assert!(rel(c.b.value(), slope_b(phi, m)) < 1e-12);
}

#[test]
fn fn_regime_error_at_and_below_the_triangular_threshold() {
    // q V = phi exactly: barrier at the anode interface sits at E_F.
    for v in [3.0, -3.0, 2.0, -1.0, 2.999] {
        let p = single(5e-9, 3.0, 0.5, v);
        assert!(
            matches!(
                FowlerNordheim.current_density(&p, &[], 300.0),
                Err(ConductionError::OutsideRegime { .. })
            ),
            "V = {v}"
        );
    }
    let p = single(5e-9, 3.0, 0.5, 3.001);
    assert!(FowlerNordheim.current_density(&p, &[], 300.0).unwrap() > 0.0);
    // No barrier at all (negative offset): refused, not a number.
    let p = single(5e-9, -0.2, 0.5, 1.0);
    assert!(matches!(
        FowlerNordheim.current_density(&p, &[], 300.0),
        Err(ConductionError::OutsideRegime { .. })
    ));
}

// ---------------------------------------------------------------------------
// Poole–Frenkel.
// ---------------------------------------------------------------------------

#[test]
fn pf_is_straight_in_sqrt_field_and_schottky_halves_the_slope() {
    let (t, temp) = (20e-9, 400.0);
    let full = pf(1.0, 4.0, 1e20, Lowering::CoulombCentre);
    let half = pf(1.0, 4.0, 1e20, Lowering::Schottky);
    let mut x = Vec::new();
    let (mut yf, mut yh) = (Vec::new(), Vec::new());
    for i in 0..10 {
        let v = 1.0 + i as f64;
        let f = v / t;
        let p = single(t, 3.0, 0.5, v);
        x.push(f.sqrt());
        yf.push((full.current_density(&p, &[], temp).unwrap() / f).ln());
        yh.push((half.current_density(&p, &[], temp).unwrap() / f).ln());
    }
    let eps = 4.0 * frenkel::constants::VACUUM_PERMITTIVITY.value();
    let beta = (Q.powi(3) / (PI * eps)).sqrt();
    let want = beta / (KB * temp);
    let (sf, _) = fit(&x, &yf);
    let (sh, _) = fit(&x, &yh);
    eprintln!(
        "PF slope rel err {:e}, half {:e}",
        rel(sf, want),
        rel(sh, 0.5 * want)
    );
    assert!(rel(sf, want) < 1e-9);
    assert!(rel(sh, 0.5 * sf) < 1e-9);
}

#[test]
fn pf_arrhenius_slope() {
    let (t, v) = (20e-9, 5.0);
    let f = v / t;
    let m = pf(1.0, 4.0, 1e20, Lowering::CoulombCentre);
    let p = single(t, 3.0, 0.5, v);
    let (mut x, mut y) = (Vec::new(), Vec::new());
    for i in 0..9 {
        let temp = 250.0 + 25.0 * i as f64;
        x.push(1.0 / temp);
        y.push((m.current_density(&p, &[], temp).unwrap() / f).ln());
    }
    let (slope, _) = fit(&x, &y);
    let want = -(1.0 * Q - m.beta().value() * f.sqrt()) / KB;
    eprintln!("PF Arrhenius slope rel err {:e}", rel(slope, want));
    assert!(rel(slope, want) < 1e-9);
}

#[test]
fn pf_lowering_past_trap_depth_is_refused() {
    let m = pf(0.2, 4.0, 1e20, Lowering::CoulombCentre);
    // beta sqrt(F) = 0.2 eV at F ~ 1.1e8 V/m; 10 V over 20 nm is 5e8 V/m.
    let p = single(20e-9, 3.0, 0.5, 10.0);
    assert!(matches!(
        m.current_density(&p, &[], 300.0),
        Err(ConductionError::OutsideRegime { .. })
    ));
}

// ---------------------------------------------------------------------------
// Zero bias, polarity symmetry, orientation.
// ---------------------------------------------------------------------------

#[test]
fn every_mechanism_is_exactly_zero_at_zero_bias() {
    let p = single(3e-9, 3.0, 0.5, 0.0);
    assert_eq!(FowlerNordheim.current_density(&p, &[], 300.0), Ok(0.0));
    assert_eq!(dt(5.0, 1.0).current_density(&p, &[], 300.0), Ok(0.0));
    let m = pf(1.0, 4.0, 1e20, Lowering::CoulombCentre);
    assert_eq!(m.current_density(&p, &[], 300.0), Ok(0.0));
    let two = profile(&[layer(2e-9, 3.0, 0.5), layer(2e-9, 1.5, 0.2)], 0.0);
    assert_eq!(dt(5.0, 1.0).current_density(&two, &[], 300.0), Ok(0.0));
}

#[test]
fn single_layer_current_is_even_in_bias() {
    let d = dt(5.0, 1.0);
    // 2 eV trap depth keeps the lowering below phi_T up to 2.5 V over 3 nm.
    let m = pf(2.0, 4.0, 1e20, Lowering::CoulombCentre);
    for v in [0.3, 1.0, 2.5] {
        let (pp, pn) = (single(3e-9, 3.0, 0.5, v), single(3e-9, 3.0, 0.5, -v));
        let (a, b) = (
            d.current_density(&pp, &[], 300.0).unwrap(),
            d.current_density(&pn, &[], 300.0).unwrap(),
        );
        assert!(a > 0.0 && rel(a, b) < 1e-10, "DT {v}: {a} {b}");
        let (a, b) = (
            m.current_density(&pp, &[], 300.0).unwrap(),
            m.current_density(&pn, &[], 300.0).unwrap(),
        );
        assert!(a > 0.0 && rel(a, b) < 1e-12, "PF {v}");
    }
    for v in [4.0, 6.0] {
        let (pp, pn) = (single(3e-9, 3.0, 0.5, v), single(3e-9, 3.0, 0.5, -v));
        let a = FowlerNordheim.current_density(&pp, &[], 300.0).unwrap();
        let b = FowlerNordheim.current_density(&pn, &[], 300.0).unwrap();
        assert!(a > 0.0 && rel(a, b) < 1e-12, "FN {v}");
    }
}

/// Injection direction (design note section 1, "Two coordinates"): an asymmetric two-layer stack `[A, B]`
/// (A at `z = 0`) and its mirror `[B, A]`. Under `−V` the cathode of `[A, B]`
/// is at `z = 0` (layer A injects); under `+V` the cathode of `[B, A]` is at
/// `z = L`, again next to A. Physically the same, so the currents agree. The
/// unmirrored stack under the two polarities injects through different
/// barriers and must differ.
#[test]
fn dt_injection_direction_follows_the_cathode_under_both_polarities() {
    let a = layer(1.5e-9, 3.0, 0.5);
    let b = layer(1.5e-9, 1.2, 0.3);
    let d = dt(5.0, 1.0);
    for v in [0.5, 1.5] {
        let ab_pos = d.current_density(&profile(&[a, b], v), &[], 300.0).unwrap();
        let ab_neg = d
            .current_density(&profile(&[a, b], -v), &[], 300.0)
            .unwrap();
        let ba_pos = d.current_density(&profile(&[b, a], v), &[], 300.0).unwrap();
        let ba_neg = d
            .current_density(&profile(&[b, a], -v), &[], 300.0)
            .unwrap();
        eprintln!("V={v}: AB+ {ab_pos:e} AB- {ab_neg:e} BA+ {ba_pos:e} BA- {ba_neg:e}");
        assert!(rel(ab_neg, ba_pos) < 1e-10, "{ab_neg} vs {ba_pos}");
        assert!(rel(ab_pos, ba_neg) < 1e-10, "{ab_pos} vs {ba_neg}");
        assert!(rel(ab_pos, ab_neg) > 0.1, "asymmetric stack must rectify");
    }
}

// ---------------------------------------------------------------------------
// Direct tunnelling trends.
// ---------------------------------------------------------------------------

/// DT acceptance (b): at a fixed low bias (50 mV) through a nearly
/// rectangular barrier (3 eV, 0.5 m0), `ln J` against `t_ox` is a straight
/// line with slope close to `−2κ`, `κ = sqrt(2 m (φ_B − qV/2)) / ħ` (the
/// barrier height at mid-film, at the Fermi level). Measured at 300 K over
/// 2 to 4.5 nm: slope within 2.7 % of `−2κ`. The residual is not thermal. It
/// is the `1/t` prefactor from integrating the transmission over the Fermi
/// sea: `∫T dE_z = T(E_F) / (d(2κt)/dE)` and `d(2κt)/dE ∝ t`, so
/// `J ∝ T(E_F)/t` and the slope is `−2κ − 1/t` (`1/t̄` is about 2.6 % of `2κ`
/// over this range; an independent Tsu–Esaki integral gives the same at
/// 10 K). Largest deviation of `ln J` from the
/// fitted line 0.055. Tolerances: 4 % and 0.08.
#[test]
fn dt_ln_j_is_linear_in_thickness_with_slope_minus_two_kappa() {
    let (phi, m, v, temp) = (3.0, 0.5, 0.05, 300.0);
    let d = dt(5.0, 1.0);
    let (mut x, mut y) = (Vec::new(), Vec::new());
    for i in 0..6 {
        let t = 2e-9 + 0.5e-9 * i as f64;
        let j = d.current_density(&single(t, phi, m, v), &[], temp).unwrap();
        x.push(t);
        y.push(j.ln());
    }
    let (slope, icpt) = fit(&x, &y);
    let kappa = (2.0 * m * M0 * (phi - v / 2.0) * Q).sqrt() / HB;
    let resid = x
        .iter()
        .zip(&y)
        .map(|(a, b)| (b - (slope * a + icpt)).abs())
        .fold(0.0, f64::max);
    eprintln!(
        "DT thickness slope rel err {:e}, max residual {resid:e}",
        rel(slope, -2.0 * kappa)
    );
    assert!(rel(slope, -2.0 * kappa) < 0.04);
    assert!(resid < 0.08);
}

/// DT acceptance (c): `J` rises monotonically with `V`, through the direct
/// and into the Fowler–Nordheim regime.
#[test]
fn dt_rises_monotonically_with_bias() {
    let d = dt(5.0, 1.0);
    let mut last = 0.0;
    for i in 1..=30 {
        let v = 0.2 * i as f64;
        let j = d
            .current_density(&single(3e-9, 3.0, 0.5, v), &[], 300.0)
            .unwrap();
        assert!(j > last, "V = {v}: {j} <= {last}");
        last = j;
    }
}

/// DT acceptance (d): weak temperature dependence of deep tunnelling against
/// the Arrhenius dependence of Poole–Frenkel over the same range.
#[test]
fn dt_depends_weakly_on_temperature_against_pf() {
    let (t, v) = (3e-9, 1.0);
    let p = single(t, 3.0, 0.5, v);
    let d = dt(5.0, 1.0);
    let m = pf(1.0, 4.0, 1e20, Lowering::CoulombCentre);
    let r_dt =
        d.current_density(&p, &[], 400.0).unwrap() / d.current_density(&p, &[], 300.0).unwrap();
    let r_pf =
        m.current_density(&p, &[], 400.0).unwrap() / m.current_density(&p, &[], 300.0).unwrap();
    eprintln!("J(400 K)/J(300 K): DT {r_dt}, PF {r_pf:e}");
    // Measured: DT ratio 1.040, PF ratio 19.5 (activation about 0.31 eV after
    // lowering), so ln r_PF / ln r_DT is about 76. Bounds with margin:
    assert!(r_dt > 1.0 && r_dt < 1.1);
    assert!(r_pf.ln() > 30.0 * r_dt.ln());
}

/// Crossover (design note section 6): at low temperature, as `q V_ox` rises
/// past `φ_B`, the local slope of the DT `ln(J/F²)` against `1/F` approaches
/// the Fowler–Nordheim `−B`, and the discrepancy shrinks with field. Only
/// the slope is compared: the two prefactors come from different
/// approximations (FN linearises the exponent about `E_F` and takes an
/// infinitely deep Fermi sea), so their agreement is not required.
///
/// Measured (3 eV, 0.5 m0, 5 nm, 10 K, `E_F` = 10 eV; `qV` from 2.6 to
/// 5.0 eV): the relative slope discrepancy falls from 0.54 across the
/// crossover to 8.3e-4 at `qV ≈ 3.6 eV`, then rises slowly to 1.4e-3 at
/// 5 eV. The slow rise is the curvature of the exponent that FN linearises:
/// expanding `(φ + x)^{3/2}` to second order changes `ln J` by `−F/B`, so the
/// slope by `+F²/B`, a relative discrepancy `(F/B)²` = 1.6e-3 at the last
/// field. Tolerances: the last discrepancy is below a tenth of the first and
/// below 2e-3, and the smallest is below 1e-3.
#[test]
fn dt_tends_to_fowler_nordheim_above_the_crossover() {
    let (t, phi, m, temp) = (5e-9, 3.0, 0.5, 10.0);
    let d = dt(10.0, 1.0);
    let b = slope_b(phi * Q, m * M0);
    let vs: Vec<f64> = (0..=12).map(|i| 2.6 + 0.2 * i as f64).collect();
    let pts: Vec<(f64, f64)> = vs
        .iter()
        .map(|&v| {
            let f = v / t;
            let j = d.current_density(&single(t, phi, m, v), &[], temp).unwrap();
            (1.0 / f, (j / (f * f)).ln())
        })
        .collect();
    let disc: Vec<f64> = pts
        .windows(2)
        .map(|w| {
            let s = (w[1].1 - w[0].1) / (w[1].0 - w[0].0);
            rel(s, -b)
        })
        .collect();
    eprintln!("crossover discrepancies: {disc:?}");
    assert!(disc[disc.len() - 1] < 0.1 * disc[0]);
    assert!(disc[disc.len() - 1] < 2e-3);
    assert!(disc.iter().copied().fold(f64::INFINITY, f64::min) < 1e-3);
    // Below the crossover the discrepancy is large (direct regime).
    assert!(disc[0] > 0.1);
}

/// Multilayer: two layers with different barrier and mass. The WKB exponent
/// equals the sum of the closed-form per-segment exponents computed here from
/// the `Segment` data, and `T(E)` is continuous in `E`, including where a
/// turning point crosses the interface or a layer edge.
#[test]
fn dt_multilayer_exponent_is_the_sum_of_closed_forms() {
    let p = profile(&[layer(2e-9, 3.0, 0.5), layer(1.5e-9, 1.5, 0.25)], 1.2);
    let d = dt(5.0, 1.0);
    let closed = |e: f64| -> f64 {
        p.segments()
            .iter()
            .map(|s| {
                let c = (2.0 * s.effective_mass).sqrt() / HB;
                let (ga, gb) = ((s.u_start - e).max(0.0), (s.u_end - e).max(0.0));
                let len = s.z_end - s.z_start;
                if s.u_start == s.u_end {
                    c * ga.sqrt() * len
                } else {
                    // ∫ sqrt(g) dz with g linear, clipped at 0: (2/3)|Δg^{3/2}| / |slope|.
                    2.0 * c * (2.0 / 3.0) * (ga.powf(1.5) - gb.powf(1.5)).abs() / s.slope().abs()
                }
            })
            .sum()
    };
    let mut worst: f64 = 0.0;
    let ends: Vec<f64> = p
        .segments()
        .iter()
        .flat_map(|s| [s.u_start, s.u_end])
        .collect();
    for i in 0..=400 {
        let e = (-1.5 + 0.01 * i as f64) * Q;
        let want = closed(e);
        let got = d.wkb_exponent(&p, e);
        if want > 0.0 {
            worst = worst.max(rel(got, want));
        } else {
            assert_eq!(got, 0.0);
        }
    }
    eprintln!("multilayer exponent worst rel err {worst:e}");
    assert!(worst < 1e-12);
    // Continuity at every segment end value.
    for e in ends {
        let (lo, hi) = (
            d.transmission(&p, e - 1e-6 * Q),
            d.transmission(&p, e + 1e-6 * Q),
        );
        assert!(rel(lo, hi) < 1e-3, "jump at {}: {lo} {hi}", e / Q);
    }
}

/// DT quadrature convergence: the default settings (energy order 8 on panels
/// of at most 0.02 eV, space order 16) against doubled orders and halved
/// panels, over direct, FN, low-temperature and two-layer cases of both
/// polarities. Measured worst relative change: 1.1e-14 (the spatial rule is
/// exact after the turning-point substitution, and the energy panels resolve
/// the Fermi edges). Tolerance: 1e-10.
#[test]
fn dt_quadrature_is_converged() {
    let base = dt(5.0, 1.0);
    let q0 = base.quadrature();
    let fine = base
        .clone()
        .with_quadrature(DtQuadrature {
            energy_order: 2 * q0.energy_order,
            space_order: 2 * q0.space_order,
            panel_width: 0.5 * q0.panel_width,
            window_kt: q0.window_kt,
        })
        .unwrap();
    let mut worst: f64 = 0.0;
    for (layers, v, temp) in [
        (vec![layer(3e-9, 3.0, 0.5)], 1.0, 300.0),
        (vec![layer(3e-9, 3.0, 0.5)], 5.0, 300.0),
        (vec![layer(5e-9, 3.0, 0.5)], 4.0, 10.0),
        (
            vec![layer(2e-9, 3.0, 0.5), layer(1.5e-9, 1.5, 0.25)],
            1.2,
            300.0,
        ),
        (
            vec![layer(2e-9, 3.0, 0.5), layer(1.5e-9, 1.5, 0.25)],
            -1.2,
            77.0,
        ),
    ] {
        let p = profile(&layers, v);
        let a = base.current_density(&p, &[], temp).unwrap();
        let b = fine.current_density(&p, &[], temp).unwrap();
        worst = worst.max(rel(a, b));
    }
    eprintln!("DT quadrature doubling: worst rel change {worst:e}");
    assert!(worst < 1e-10);
}

#[test]
fn dt_edge_cases() {
    let d = dt(5.0, 1.0);
    // Very low temperature: no ln 0, no NaN.
    let p = single(3e-9, 3.0, 0.5, 1.0);
    let j_cold = d.current_density(&p, &[], 1e-3).unwrap();
    let j_warm = d.current_density(&p, &[], 300.0).unwrap();
    assert!(j_cold > 0.0 && j_cold.is_finite());
    assert!(rel(j_cold, j_warm) < 0.5);
    // A barrier far too thick: T underflows, J is exactly 0, not NaN.
    let thick = single(200e-9, 3.0, 0.5, 0.1);
    assert_eq!(d.current_density(&thick, &[], 300.0), Ok(0.0));
    // No barrier at the injecting interface (profile below the cathode Fermi
    // level): defined, finite, larger than with a barrier. Electrons deeper
    // in the Fermi sea still tunnel through the part of the layer above them.
    let none = single(3e-9, -0.5, 0.5, 1.0);
    let j_none = d.current_density(&none, &[], 300.0).unwrap();
    assert!(j_none.is_finite() && j_none > j_warm);
    // Profile below the cathode band bottom (-7 eV offset against E_F = 5
    // eV): T = 1 over the whole window, so J is the ballistic Tsu–Esaki
    // limit. At T -> 0 the integral of N over [-E_F, 0] is qV (E_F - qV/2).
    let open = single(3e-9, -7.0, 0.5, 1.0);
    let j0 = d.current_density(&open, &[], 1.0).unwrap();
    let want = Q * M0 / (2.0 * PI * PI * HB.powi(3)) * (1.0 * Q) * (5.0 * Q - 0.5 * Q);
    assert!(rel(j0, want) < 1e-9, "{j0} vs {want}");
}

#[test]
fn bad_parameters_are_refused() {
    let ok_m = Parameter::new(M0, "kg", Source::Assumed, None);
    assert!(matches!(
        DirectTunnelling::new(Parameter::new(5.0, "eV", Source::Assumed, None), ok_m),
        Err(ConductionError::WrongUnit(UnitMismatch { .. }))
    ));
    assert!(matches!(
        DirectTunnelling::new(Parameter::new(-1e-19, "J", Source::Assumed, None), ok_m),
        Err(ConductionError::InvalidParameter { .. })
    ));
    let q0 = dt(5.0, 1.0).quadrature();
    for bad in [
        DtQuadrature {
            space_order: 1,
            ..q0
        },
        DtQuadrature {
            energy_order: 0,
            ..q0
        },
        DtQuadrature {
            panel_width: 0.0,
            ..q0
        },
        DtQuadrature {
            window_kt: f64::NAN,
            ..q0
        },
    ] {
        assert!(matches!(
            dt(5.0, 1.0).with_quadrature(bad),
            Err(ConductionError::InvalidParameter { .. })
        ));
    }
}

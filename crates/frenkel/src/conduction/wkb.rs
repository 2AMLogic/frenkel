//! The WKB exponent `2 ∫ κ dz` over a stretch of a [`PotentialProfile`],
//! shared by every M4 tunnelling channel.
//!
//! Crate-private. Direct tunnelling ([`super::direct_tunnelling`], #14)
//! integrates the whole stack, and trap-assisted tunnelling ([`super::silc`],
//! #15) integrates from an electrode to a trap. Both take `κ` from this
//! module, so the block is designed once (`CLAUDE.md`; design note
//! `docs/design/m4-conduction.md` section 8).
//!
//! ```text
//! κ(z) = sqrt( 2 m(z) (U(z) − E) ) / ħ   where U(z) > E, else 0
//! ```
//!
//! The WKB exponent is the textbook one. \[textbook\]
//!
//! # Numerics
//!
//! In a [`Segment`] `U` is linear and the mass constant, so `g = U − E` is
//! linear and its zero (the turning point) is exact. A sub-interval `[a, b]`
//! of a segment is cut at that zero and only the piece with `g > 0` is kept.
//! On that piece the substitution `σ = sqrt(g)` gives
//!
//! ```text
//! ∫ sqrt(g) dz = (Δz / |Δg|) ∫_{σ_lo}^{σ_hi} 2 σ² dσ
//! ```
//!
//! with `σ_lo = sqrt(max(g_lo, 0))` and `σ_hi = sqrt(g_hi)` at the piece's
//! ends. The integrand is a polynomial of degree 2, so any
//! [`GaussLegendre`] rule of order at least 2 is exact up to rounding, and
//! the square-root endpoint singularity at a turning point is gone.
//!
//! **No near-flat switch.** Written as above, the `σ` form cancels when `g`
//! barely changes over the piece: `σ_hi − σ_lo` loses about
//! `2 ε g_lo / |Δg|` relative, and `Δz / |Δg|` diverges. The two channels
//! used to switch to a plain rule in `z` on such pieces, by two different
//! criteria (a turning point further away than the piece is long, and a
//! relative change of `g` below `1e-3`). Here the cancellation is removed
//! instead. When `g > 0` at both ends,
//!
//! ```text
//! σ_hi − σ_lo = |Δg| / (σ_hi + σ_lo)
//! ```
//!
//! exactly, so the half-width of the `σ` interval times `Δz / |Δg|` is
//! `Δz / (2 (σ_hi + σ_lo))`, a quotient of positive numbers with no
//! difference in it. The result has a relative error of a few `ε` for every
//! slope, a flat segment (`Δg = 0`, `σ_hi = σ_lo`, giving
//! `sqrt(g) Δz` up to the rule's weight sum) included. So one formula serves
//! every piece and no switching criterion or threshold constant is needed.
//! A plain rule in `z` near the switch would be exact only as the order
//! grows (its singularity lies about one piece length away), whereas the
//! polynomial form is exact at every order of at least 2.
//!
//! When one end is clipped (`g ≤ 0` there), `σ_lo = 0` and `|Δg| ≥ g_hi > 0`,
//! so `Δz / |Δg|` is well conditioned and is used as written.
//!
//! # Coaxial cylindrical shells (issue #753)
//!
//! On a coaxial profile `U` is affine in `t = ln(r / r_j)` inside a shell
//! ([`Segment::log_value`]), and the path element is the physical radial
//! distance, `dx = dr = r dt`. The same integral therefore reads
//!
//! ```text
//! ∫ sqrt(max(U − E, 0)) dx = ∫ sqrt(g) r_j e^t dt,   g linear in t
//! ```
//!
//! which is the planar integral with a smooth weight `r_j e^t`. So the
//! substitution `σ = sqrt(g)` is made in `t` exactly as in `z`: with `k` the
//! shell's `ln_1p(d / r_j)` and `ΔU = u_start − u_end` the fall of `U` over
//! `t ∈ [0, k]`,
//!
//! ```text
//! ∫ sqrt(g) dx = (r_hi k / |ΔU|) ∫ 2 σ² e^{t(σ) − t_hi} dσ,   t(σ) = t_hi + (hi − σ²) k / ΔU
//! ```
//!
//! where `hi` is the larger end value of `g`, `t_hi` and `r_hi` its
//! logarithmic coordinate and radius. Across the integrated stretch
//! `t(σ) − t_hi` spans at most the stretch's own length in `t`, so the
//! integrand is `σ²` times a slowly varying exponential (of order
//! `e^{len_t}`, `len_t ≤ k`), smooth at every order; it is the planar
//! polynomial as `r_j -> inf`. The turning point is exact, as it is a zero
//! of the linear `g(t)`; a material interface is a piece boundary, each
//! piece being integrated with its own mass and its own `k`. The result
//! converges to the planar action with `O(L / r_inner)` difference.
//!
//! # Determinism
//!
//! Pure functions; segments are summed in profile order.

use crate::conduction::{PotentialProfile, Segment};
use crate::constants;
use crate::numerics::GaussLegendre;

/// `U` at `z` on `seg`, taking the stored end values exactly at the segment
/// ends (so a whole segment uses `u_start` and `u_end` bit for bit).
fn u_at(seg: &Segment, z: f64) -> f64 {
    if z == seg.z_start {
        seg.u_start
    } else if z == seg.z_end {
        seg.u_end
    } else {
        seg.value(z)
    }
}

/// `∫_a^b sqrt(max(U − energy, 0)) dx` on one coaxial (logarithmic) piece,
/// in J^(1/2) m, for `a ≤ b` inside it. `r_start` is the inner radius of the
/// shell and `log_term` its `k = ln_1p(d / r_start)`. The rule must have
/// order at least 2. See the module docs, "Coaxial cylindrical shells".
pub(crate) fn sqrt_g_integral_radial(
    seg: &Segment,
    r_start: f64,
    log_term: f64,
    energy: f64,
    a: f64,
    b: f64,
    rule: &GaussLegendre,
) -> f64 {
    let len = b - a;
    if len <= 0.0 {
        return 0.0;
    }
    let u = |x: f64| seg.log_value(x, r_start, log_term);
    // The logarithmic radial coordinate, `t = ln(r / r_j)`.
    let t = |x: f64| ((x - seg.z_start) / r_start).ln_1p();
    let ga = u(a) - energy;
    let gb = u(b) - energy;
    let (lo, hi) = if ga <= gb { (ga, gb) } else { (gb, ga) };
    if hi <= 0.0 {
        return 0.0;
    }
    let s_hi = hi.sqrt();
    // A flat shell: `U` is constant and the integral is its length.
    if lo == hi {
        return s_hi * len;
    }
    // The end with the larger `g`: the weight `r_j e^t` there is `r_hi`.
    let r_hi = if ga <= gb {
        r_start + (b - seg.z_start)
    } else {
        r_start + (a - seg.z_start)
    };
    // `U` falls by `du` over `t` in `[0, log_term]`, so `g` is linear in `t`
    // and its zero (the turning point) is exact.
    let du = seg.u_start - seg.u_end;
    let sign = if du > 0.0 { 1.0 } else { -1.0 };
    let (mid, half, len_t, denom) = if lo > 0.0 {
        // Forbidden throughout: sigma from sqrt(lo) to sqrt(hi), the half
        // width and the scale written without cancellation. `len_t` is the
        // length of `[a, b]` in `t`.
        let s_lo = lo.sqrt();
        let sum = s_hi + s_lo;
        let half = 0.5 * (hi - lo) / sum;
        (0.5 * sum, half, (t(b) - t(a)).abs(), sum)
    } else {
        // Clipped at the exact turning point: sigma from 0. The turning
        // point is `hi * log_term / |du|` from the hi end in `t`, no more
        // than the piece itself.
        let half = 0.5 * s_hi;
        (half, half, (hi / du.abs()) * log_term, s_hi)
    };
    // `half * len_t / (hi - lo)` in the unclipped form and
    // `half * len_t / hi` in the clipped one; both are `len_t / (2 denom)`.
    r_hi * (len_t / (2.0 * denom))
        * rule.integrate(
            |x| {
                let sigma = mid + half * x;
                // t(sigma) - t_hi = (hi - sigma^2) * log_term / du, with
                // hi - sigma^2 = half (1 - x) (s_hi + sigma) and
                // half * log_term / du = sign * len_t / (2 denom).
                let dt = sign * (1.0 - x) * len_t * (s_hi + sigma) / (2.0 * denom);
                2.0 * sigma * sigma * dt.exp()
            },
            -1.0,
            1.0,
        )
}

/// `∫_a^b sqrt(max(U(z) − energy, 0)) dz` on one segment, in J^(1/2) m, for
/// `a ≤ b` inside it (a whole segment is `a = z_start`, `b = z_end`). The
/// rule must have order at least 2. See the module docs, "Numerics".
pub(crate) fn sqrt_g_integral(
    seg: &Segment,
    energy: f64,
    a: f64,
    b: f64,
    rule: &GaussLegendre,
) -> f64 {
    let len = b - a;
    if len <= 0.0 {
        return 0.0;
    }
    let ga = u_at(seg, a) - energy;
    let gb = u_at(seg, b) - energy;
    let (lo, hi) = if ga <= gb { (ga, gb) } else { (gb, ga) };
    if hi <= 0.0 {
        return 0.0;
    }
    let s_hi = hi.sqrt();
    // The sigma interval is [s_lo, s_hi] = [mid - half, mid + half], and
    // `scale` is half * len / |dg|, written without cancellation.
    let (mid, half, scale) = if lo > 0.0 {
        let s_lo = lo.sqrt();
        let sum = s_hi + s_lo;
        let half = 0.5 * (hi - lo) / sum;
        (0.5 * sum, half, 0.5 * len / sum)
    } else {
        // Clipped at the exact turning point: sigma from 0.
        let half = 0.5 * s_hi;
        (half, half, half * len / (hi - lo))
    };
    scale * rule.integrate(|x| 2.0 * (mid + half * x).powi(2), -1.0, 1.0)
}

/// `∫ κ dx` over `[lo, hi]` (profile coordinate, `lo ≤ hi`) at the energy
/// `energy` (J, profile `U` scale), summed over the segments, dimensionless.
/// `lo` and `hi` are not range-checked; only the part inside the stack
/// counts. In a coaxial profile `dx` is the radial distance `dr` and each
/// piece takes the logarithmic form of the module docs.
pub(crate) fn kappa_integral(
    profile: &PotentialProfile,
    energy: f64,
    lo: f64,
    hi: f64,
    rule: &GaussLegendre,
) -> f64 {
    let hbar = constants::HBAR.value();
    let radial = profile.radial.as_ref();
    profile
        .segments()
        .iter()
        .enumerate()
        .map(|(piece, s)| {
            let a = lo.max(s.z_start);
            let b = hi.min(s.z_end);
            if b > a {
                let integral = match radial {
                    None => sqrt_g_integral(s, energy, a, b, rule),
                    Some(radial) => sqrt_g_integral_radial(
                        s,
                        radial.r_inner() + s.z_start,
                        radial.log_term(piece),
                        energy,
                        a,
                        b,
                        rule,
                    ),
                };
                (2.0 * s.effective_mass).sqrt() / hbar * integral
            } else {
                0.0
            }
        })
        .sum()
}

/// The WKB exponent `2 ∫ κ dz` over `[lo, hi]`; see [`kappa_integral`].
pub(crate) fn wkb_exponent(
    profile: &PotentialProfile,
    energy: f64,
    lo: f64,
    hi: f64,
    rule: &GaussLegendre,
) -> f64 {
    2.0 * kappa_integral(profile, energy, lo, hi, rule)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::rel_err_ref as rel;

    fn seg(u_start: f64, u_end: f64) -> Segment {
        Segment {
            layer: 0,
            z_start: 0.0,
            z_end: 2.0,
            u_start,
            u_end,
            effective_mass: 1.0,
        }
    }

    /// Closed form of `∫_a^b sqrt(max(g, 0)) dz` for `g` linear from `ga` at
    /// `a` to `gb` at `b`, both positive and unequal.
    fn closed(ga: f64, gb: f64, len: f64) -> f64 {
        2.0 / 3.0 * (gb.powf(1.5) - ga.powf(1.5)) * len / (gb - ga)
    }

    #[test]
    fn segment_integral_closed_forms() {
        for order in [2, 4, 16] {
            let r = GaussLegendre::new(order).unwrap();
            // Sloped, ends at a turning point: integral of sqrt(2 - z) over [0, 2].
            let got = sqrt_g_integral(&seg(2.0, 0.0), 0.0, 0.0, 2.0, &r);
            let want = 2.0 / 3.0 * 2f64.powf(1.5);
            assert!(rel(got, want) <= 1e-14, "{got} vs {want}");
            // Sloped, crossing: positive part over [1, 2] of sqrt(z - 1) = 2/3.
            let got = sqrt_g_integral(&seg(-1.0, 1.0), 0.0, 0.0, 2.0, &r);
            assert!(rel(got, 2.0 / 3.0) <= 1e-14, "{got}");
            // Sloped, positive throughout, ratio below 2 (the old plain-z case).
            let got = sqrt_g_integral(&seg(9.0, 12.0), 0.0, 0.0, 2.0, &r);
            assert!(rel(got, closed(9.0, 12.0, 2.0)) <= 1e-14, "{got}");
            // Sub-interval straddling the turning point of g = 2 - z, [1, 3]
            // on a segment [0, 3]: integral of sqrt(2 - z) over [1, 2] = 2/3.
            let long = Segment {
                z_end: 3.0,
                u_end: -1.0,
                ..seg(2.0, 0.0)
            };
            let got = sqrt_g_integral(&long, 0.0, 1.0, 3.0, &r);
            assert!(rel(got, 2.0 / 3.0) <= 1e-14, "{got}");
            // Flat: sqrt(g) * length.
            let got = sqrt_g_integral(&seg(4.0, 4.0), 0.0, 0.0, 2.0, &r);
            assert!(rel(got, 4.0) <= 1e-14, "{got}");
            // Near flat: g = 4 (1 + d z / 2) on [0, 2], relative change d.
            // The unrationalised sigma form loses up to 2 eps / d here, and
            // so does the closed form, so the reference is its Taylor series
            // 4 ∫_0^1 sqrt(1 + d u) du = 4 (1 + d/4 - d²/24 + d³/64 - d⁴/128 + ...),
            // truncated below 1e-17 relative for d <= 1e-3.
            for d in [1e-12, 1e-9, 1e-6, 1e-3] {
                let got = sqrt_g_integral(&seg(4.0, 4.0 * (1.0 + d)), 0.0, 0.0, 2.0, &r);
                let want =
                    4.0 * (1.0 + d / 4.0 - d * d / 24.0 + d.powi(3) / 64.0 - d.powi(4) / 128.0);
                assert!(rel(got, want) <= 1e-14, "d = {d}: {got} vs {want}");
            }
            // Entirely at or below the energy, and an empty interval: zero.
            assert_eq!(sqrt_g_integral(&seg(1.0, 2.0), 5.0, 0.0, 2.0, &r), 0.0);
            assert_eq!(sqrt_g_integral(&seg(1.0, 0.0), 1.0, 0.0, 2.0, &r), 0.0);
            assert_eq!(sqrt_g_integral(&seg(4.0, 1.0), 0.0, 1.0, 1.0, &r), 0.0);
        }
    }

    /// One coaxial shell as a piece: thickness `d` in from radius `r0`, `U`
    /// from `u0` to `u1`, affine in `ln r`. The piece starts at `z = 0.3`,
    /// so the radius is not the profile coordinate.
    struct Shell {
        seg: Segment,
        r_start: f64,
        k: f64,
    }

    fn shell(r0: f64, d: f64, u0: f64, u1: f64) -> Shell {
        let r_start = r0 + 0.3;
        Shell {
            seg: Segment {
                layer: 0,
                z_start: 0.3,
                z_end: 0.3 + d,
                u_start: u0,
                u_end: u1,
                effective_mass: 1.0,
            },
            r_start,
            k: (d / r_start).ln_1p(),
        }
    }

    /// `∫_a^b sqrt(max(U − e, 0)) dx` of `sh`: composite Gauss–Legendre of
    /// order 12 on a mesh over the whole piece, bisected 60 times toward the
    /// turning point (uniform without one). A direct integration in `x` with
    /// [`Segment::log_value`], independent of the sigma rule.
    fn brute(sh: &Shell, e: f64, a: f64, b: f64) -> f64 {
        let rule = GaussLegendre::new(12).unwrap();
        let f = |x: f64| (sh.seg.log_value(x, sh.r_start, sh.k) - e).max(0.0).sqrt();
        let (z0, z1) = (sh.seg.z_start, sh.seg.z_end);
        // U(x_t) = e  <=>  t_t = k (u0 − e) / (u0 − u1),  x_t = z0 + r_start e^{t_t}.
        let turning = (sh.seg.u_start != sh.seg.u_end)
            .then(|| {
                let t_t = sh.k * (sh.seg.u_start - e) / (sh.seg.u_start - sh.seg.u_end);
                (0.0..=sh.k)
                    .contains(&t_t)
                    .then(|| z0 + sh.r_start * t_t.exp_m1())
            })
            .flatten();
        let mut nodes: Vec<f64> = Vec::new();
        match turning {
            Some(x_t) => {
                let far = if f(z0) > 0.0 { z0 } else { z1 };
                let step = (x_t - far).signum();
                let mut x = far;
                nodes.push(x);
                let mut width = (x_t - far).abs() / 2.0;
                for _ in 0..60 {
                    x += step * width;
                    nodes.push(x);
                    width /= 2.0;
                }
                let other = if far == z0 { z1 } else { z0 };
                for i in 1..=8 {
                    nodes.push(x_t + (other - x_t) * f64::from(i) / 8.0);
                }
            }
            None => {
                for i in 0..=16 {
                    nodes.push(z0 + (z1 - z0) * f64::from(i) / 16.0);
                }
            }
        }
        nodes.sort_by(f64::total_cmp);
        nodes
            .windows(2)
            .filter_map(|w| {
                let p = w[0].max(a);
                let q = w[1].min(b);
                (q > p).then(|| rule.integrate(f, p, q))
            })
            .sum()
    }

    fn radial(sh: &Shell, e: f64, a: f64, b: f64, order: usize) -> f64 {
        sqrt_g_integral_radial(
            &sh.seg,
            sh.r_start,
            sh.k,
            e,
            a,
            b,
            &GaussLegendre::new(order).unwrap(),
        )
    }

    #[test]
    fn radial_piece_integral_matches_a_direct_integration() {
        // A thin shell (piece [0.3, 1.3], r_outer / r_inner = 1.05) and a
        // thick one (piece [0.3, 9.3], ratio 10): forbidden throughout, with
        // a turning point inside, on sub-intervals, with U rising instead of
        // falling, clipped exactly at an end, and nearly flat. The last
        // number is the relative tolerance, looser where `U - e` itself is a
        // small difference of large numbers.
        let thin = [
            (2.0, 1.0, 0.5, 0.3, 1.3, 1e-12),       // entirely forbidden
            (2.0, 1.0, 1.5, 0.3, 1.3, 1e-12),       // turning point inside
            (2.0, 1.0, 1.5, 0.6, 1.0, 1e-12),       // sub-interval around it
            (2.0, 1.0, 0.5, 0.3, 0.6, 1e-12),       // forbidden sub-interval
            (2.0, 1.0, 1.5, 0.78, 1.2, 1e-12),      // turning point just inside
            (1.0, 2.0, 1.5, 0.3, 1.3, 1e-12),       // U rising
            (1.0, 2.0, 1.0, 0.3, 1.3, 1e-12),       // clipped at the start
            (2.0, 1.0, 1.0, 0.3, 1.3, 1e-12),       // clipped at the end
            (2.0, 1.9999, 0.5, 0.3, 1.3, 1e-12),    // nearly flat, forbidden
            (2.0, 1.9999, 1.99995, 0.3, 1.3, 1e-9), // nearly flat, turning point
            (2.0, 1.0, 0.5, 0.3, 0.3, 1e-12),       // empty
        ];
        let thick = [
            (2.0, 1.0, 0.5, 0.3, 9.3, 1e-12),
            (2.0, 1.0, 1.5, 0.3, 9.3, 1e-12),
            (1.0, 2.0, 1.5, 0.3, 9.3, 1e-12),
            (2.0, 1.0, 1.5, 2.0, 5.0, 1e-12),
        ];
        for ((r0, d), cases) in [(20.0, 1.0), (1.0, 9.0)]
            .iter()
            .zip([&thin as &[_], &thick as &[_]])
        {
            for &(u0, u1, e, a, b, tol) in cases.iter() {
                let sh = shell(*r0, *d, u0, u1);
                let want = brute(&sh, e, a, b);
                let got = radial(&sh, e, a, b, 16);
                if want == 0.0 {
                    assert_eq!(got, 0.0, "r0 = {r0}, d = {d}, e = {e}, [{a}, {b}]");
                    continue;
                }
                assert!(
                    rel(got, want) <= tol,
                    "r0 = {r0}, d = {d}, e = {e}, [{a}, {b}]: {got} vs {want}"
                );
                let high = radial(&sh, e, a, b, 64);
                assert!(rel(got, high) <= 1e-13, "order 16 vs 64: {got} vs {high}");
            }
        }
    }

    #[test]
    fn radial_piece_integral_is_the_planar_one_to_first_order() {
        // Far from the axis the logarithmic piece is the linear one up to
        // O(d / r), so the two integrals differ by that order and no more.
        let r = GaussLegendre::new(16).unwrap();
        for (e, name) in [(0.5, "forbidden"), (1.5, "turning point")] {
            let sh = shell(1e6, 1.0, 2.0, 1.0);
            let planar = sqrt_g_integral(&sh.seg, e, sh.seg.z_start, sh.seg.z_end, &r);
            let got = radial(&sh, e, sh.seg.z_start, sh.seg.z_end, 16);
            let d = (got - planar).abs() / planar.abs();
            assert!(d > 0.0 && d <= 2e-6, "{name}: relative difference {d}");
            let want = brute(&sh, e, sh.seg.z_start, sh.seg.z_end);
            assert!(rel(got, want) <= 1e-12, "{name}: {got} vs {want}");
        }
    }

    #[test]
    fn radial_flat_shell_and_allowed_region() {
        let sh = shell(20.0, 1.0, 3.0, 3.0);
        let r = GaussLegendre::new(16).unwrap();
        // Flat: sqrt(g) times the length, exactly.
        let got = sqrt_g_integral_radial(&sh.seg, sh.r_start, sh.k, 1.0, 0.5, 1.2, &r);
        assert_eq!(got, 2f64.sqrt() * 0.7);
        // Entirely allowed, and an empty interval: zero.
        let sh = shell(20.0, 1.0, 2.0, 1.0);
        assert_eq!(
            sqrt_g_integral_radial(&sh.seg, sh.r_start, sh.k, 2.5, 0.3, 1.3, &r),
            0.0
        );
        assert_eq!(
            sqrt_g_integral_radial(&sh.seg, sh.r_start, sh.k, 0.5, 1.0, 1.0, &r),
            0.0
        );
    }
}

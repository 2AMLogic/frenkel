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

/// `∫ κ dz` over `[lo, hi]` (profile coordinate, `lo ≤ hi`) at the energy
/// `energy` (J, profile `U` scale), summed over the segments, dimensionless.
/// `lo` and `hi` are not range-checked; only the part inside the stack
/// counts.
pub(crate) fn kappa_integral(
    profile: &PotentialProfile,
    energy: f64,
    lo: f64,
    hi: f64,
    rule: &GaussLegendre,
) -> f64 {
    let hbar = constants::HBAR.value();
    profile
        .segments()
        .iter()
        .map(|s| {
            let a = lo.max(s.z_start);
            let b = hi.min(s.z_end);
            if b > a {
                (2.0 * s.effective_mass).sqrt() / hbar * sqrt_g_integral(s, energy, a, b, rule)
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

    fn rel(a: f64, b: f64) -> f64 {
        (a - b).abs() / b.abs()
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
}

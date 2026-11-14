//! The cumulative-clock check: [`check_cumulative`] compares a closed-form
//! `Γ(t)` supplied with a problem against the quadrature of the shared clock
//! `g(t) = rate(clock(drive(t)))`, so a closed form that disagrees with the
//! integrator's own `Γ` is refused rather than silently used.
//!
//! It runs once per [`super::run`], before any sample: it reads only the
//! [`super::Problem`] — never a lattice, a variate or a stream — so it is
//! deterministic and leaves every result of a matching problem unchanged. It
//! costs one quadrature per stress breakpoint plus a few dozen one-segment
//! quadratures. [`ClockGamma`] is the quadrature side of the comparison: a
//! `Γ(t)` that is equal to [`super::integrate`] bit for bit, with the sums at
//! the breakpoints kept so each probe costs one segment.
//!
//! Split out of the module's own file in issue #568, the third slice of the
//! seam issue #333 opened and issue #543 continued. Nothing here is `pub`:
//! [`check_cumulative`] is `pub(super)` for its single call site in
//! [`super::run`], and the rest is private to this file.

use super::{
    IntegratorError, Path, Problem, CUMULATIVE_GAMMA_CAP, CUMULATIVE_REL_TOL, MAX_BISECTIONS,
    MAX_BRACKET_STEPS, QUADRATURE_PANELS,
};
use crate::numerics::quadrature::panel_edges;
use crate::numerics::GaussLegendre;

/// `Γ(t)` of a rate `g` by the integrator's quadrature: equal to
/// `integrate(gl, breakpoints, t, g)` bit for bit (the same segments,
/// panels and summation order), with the sums at the breakpoints kept, so
/// one `Γ(t)` costs the quadrature of one segment.
struct ClockGamma<'q, G> {
    gl: &'q GaussLegendre,
    /// The finite positive breakpoints before the end time, increasing.
    breaks: Vec<f64>,
    /// `prefix[i]` is `Γ(breaks[i − 1])`, `prefix[0] = 0`.
    prefix: Vec<f64>,
    g: G,
}

impl<'q, G: Fn(f64) -> f64> ClockGamma<'q, G> {
    fn new(gl: &'q GaussLegendre, breakpoints: &[f64], end: f64, g: G) -> Self {
        let breaks: Vec<f64> = breakpoints
            .iter()
            .copied()
            .filter(|&b| b.is_finite() && b > 0.0 && b < end)
            .collect();
        let mut prefix = Vec::with_capacity(breaks.len() + 1);
        prefix.push(0.0);
        let (mut a, mut sum) = (0.0, 0.0);
        for &b in &breaks {
            for (lo, hi) in panel_edges(a, b, QUADRATURE_PANELS) {
                sum += gl.integrate(&g, lo, hi);
            }
            prefix.push(sum);
            a = b;
        }
        Self {
            gl,
            breaks,
            prefix,
            g,
        }
    }

    fn at(&self, t: f64) -> f64 {
        if t <= 0.0 {
            return 0.0;
        }
        let k = self.breaks.partition_point(|&b| b < t);
        let a = if k == 0 { 0.0 } else { self.breaks[k - 1] };
        let mut sum = self.prefix[k];
        for (lo, hi) in panel_edges(a, t, QUADRATURE_PANELS) {
            sum += self.gl.integrate(&self.g, lo, hi);
        }
        sum
    }

    /// A time in `(lo, hi)` at which `Γ` is finite, for `Γ(lo)` finite and
    /// `Γ(hi)` not: by bisection, the first midpoint with `1 ≤ Γ < ∞` (the
    /// scale of the variates), else the latest finite one found, else `lo`.
    fn earlier_finite(&self, mut lo: f64, mut hi: f64) -> f64 {
        for _ in 0..MAX_BISECTIONS {
            let mid = lo + 0.5 * (hi - lo);
            if mid <= lo || mid >= hi {
                break;
            }
            let v = self.at(mid);
            if !v.is_finite() {
                hi = mid;
            } else if v < 1.0 {
                lo = mid;
            } else {
                return mid;
            }
        }
        lo
    }

    /// A time in `(lo, hi)` for `Γ(lo) < cap` (or `lo = 0`) and `Γ(hi)` above
    /// `cap` or not finite: by bisection, the first midpoint with
    /// `cap ≤ Γ ≤ 2 cap`, else the latest one found with `Γ < cap`.
    fn earlier_capped(&self, mut lo: f64, mut hi: f64, cap: f64) -> f64 {
        for _ in 0..MAX_BISECTIONS {
            let mid = lo + 0.5 * (hi - lo);
            if mid <= lo || mid >= hi {
                break;
            }
            let v = self.at(mid);
            if !v.is_finite() || v > 2.0 * cap {
                hi = mid;
            } else if v < cap {
                lo = mid;
            } else {
                return mid;
            }
        }
        lo
    }

    /// The time at which the expected hazard `Γ` of a cell reaches about
    /// `1`, the scale of the variates `E_i`: the first time with
    /// `1 ≤ Γ < ∞` on the grid of halvings or doublings of `start`, capped
    /// at `end` (then `end`). With a non-finite `Γ` past the crossing,
    /// [`ClockGamma::earlier_finite`]. If `Γ` stays below `1`, the furthest
    /// time reached. `None` if `Γ` is at least `1` or not finite down to the
    /// smallest positive time.
    fn unit_hazard_time(&self, start: f64, end: f64) -> Option<f64> {
        let mut t = start.min(end);
        let mut above = None;
        // Down, until Γ(t) is finite and below 1.
        let mut steps = 0;
        loop {
            let v = self.at(t);
            if v.is_finite() && v < 1.0 {
                break;
            }
            if v.is_finite() {
                above = Some(t);
            }
            t *= 0.5;
            steps += 1;
            if t == 0.0 || steps > MAX_BRACKET_STEPS {
                return above;
            }
        }
        if above.is_some() {
            return above;
        }
        // Up, from a finite Γ(t) < 1.
        for _ in 0..MAX_BRACKET_STEPS {
            if t >= end {
                return Some(end);
            }
            let next = (2.0 * t).min(end);
            if !next.is_finite() {
                return Some(t);
            }
            let v = self.at(next);
            if !v.is_finite() {
                return Some(self.earlier_finite(t, next));
            }
            if v >= 1.0 {
                return Some(next);
            }
            t = next;
        }
        Some(t)
    }
}

/// The probe times of [`check_cumulative`], increasing: every finite
/// positive breakpoint before the end time; the end time if finite, else
/// twice the last breakpoint (so the open last segment is crossed); and the
/// time at which the shared clock's `Γ` reaches about `1`
/// ([`ClockGamma::unit_hazard_time`], from `1 / g(0)`, or from `1 s` when
/// that is not finite and positive).
fn cumulative_probes<G: Fn(f64) -> f64>(clock: &ClockGamma<'_, G>, end: f64) -> Vec<f64> {
    let mut probes = clock.breaks.clone();
    if end.is_finite() && end > 0.0 {
        probes.push(end);
    } else if let Some(&last) = clock.breaks.last() {
        probes.push(2.0 * last);
    }
    let g0 = (clock.g)(0.0);
    let start = if g0 > 0.0 && (1.0 / g0).is_finite() {
        1.0 / g0
    } else {
        1.0
    };
    if let Some(t) = clock.unit_hazard_time(start, end) {
        probes.push(t);
    }
    probes.retain(|t| t.is_finite() && *t > 0.0);
    probes.sort_unstable_by(f64::total_cmp);
    probes.dedup();
    probes
}

/// The largest relative disagreement `|Γ_closed − Γ_quad| /
/// max(|Γ_closed|, |Γ_quad|)` between the closed form and the quadrature
/// of the shared clock over the probes of [`cumulative_probes`] (NaN if any
/// is NaN), with the probe time; `None` when no probe compared anything.
/// A probe is compared at `Γ ≤ 2` [`CUMULATIVE_GAMMA_CAP`] at most.
///
/// A probe where both are `0` compares nothing and is skipped (a hold at
/// `0 V`, a law with zero rate there): a later probe, where the clock's `Γ`
/// is non-zero, is the check. At a probe where the quadrature is not finite
/// the probe moves earlier ([`ClockGamma::earlier_finite`], between the
/// previous probe and this one) and the later probes are dropped, since
/// `Γ` is non-decreasing.
fn cumulative_agreement(problem: &Problem<'_>, gl: &GaussLegendre) -> Option<(f64, f64)> {
    let gamma = problem.cumulative?;
    let stress = problem.stress;
    let end = stress.end_time();
    let clock = ClockGamma::new(gl, stress.breakpoints(), end, |t: f64| {
        problem.law.rate(&problem.clock(stress.drive(t, 0)))
    });
    let mut worst: Option<(f64, f64)> = None;
    let mut previous = 0.0;
    for t in cumulative_probes(&clock, end) {
        let (t, quad, last) = match clock.at(t) {
            q if q.is_finite() && q <= CUMULATIVE_GAMMA_CAP => (t, q, false),
            _ => {
                let s = clock.earlier_capped(previous, t, CUMULATIVE_GAMMA_CAP);
                (s, clock.at(s), true)
            }
        };
        previous = t;
        let closed = gamma(t);
        if !(quad == 0.0 && closed == 0.0) {
            let relative_error = if closed == quad {
                0.0
            } else {
                (closed - quad).abs() / closed.abs().max(quad.abs())
            };
            if relative_error.is_nan() {
                return Some((f64::NAN, t));
            }
            if worst.is_none_or(|(w, _)| relative_error > w) {
                worst = Some((relative_error, t));
            }
        }
        if last {
            break;
        }
    }
    worst
}

/// Checks a closed-form `Γ` against the quadrature of the shared clock
/// `g(t) = rate(clock(drive(t)))` ([`Problem::clock`]: the temperature
/// `T_ref` with a temperature field, the field scaled by `E_u / E_ref`
/// under a uniform field map) at the probes of [`cumulative_probes`]
/// (every breakpoint, the end time or past the last breakpoint, and the
/// time where `Γ ≈ 1`; none past `Γ` = [`CUMULATIVE_GAMMA_CAP`]), before any
/// sample runs. It reads only the problem,
/// so it is deterministic and leaves every result of a matching problem
/// unchanged; it costs one quadrature per breakpoint plus a few dozen
/// one-segment quadratures per [`super::run`].
///
/// Only the [`Path::TimeChange`] path with a closed form, and a clock that
/// differs from the stress's own drive (a temperature field, or a field
/// map with a clock scale other than `1`), is checked: elsewhere the closed
/// form is unused or is the stress's own `Γ`, which the caller wrote. The
/// check passes with nothing compared when the clock's `Γ` and the closed
/// form are both `0` at every probe, or the clock's `Γ` is not finite at
/// any positive time.
pub(super) fn check_cumulative(
    problem: &Problem<'_>,
    gl: &GaussLegendre,
) -> Result<(), IntegratorError> {
    let (Some(_), Path::TimeChange) = (problem.cumulative, problem.path) else {
        return Ok(());
    };
    let field_scale = problem.fields.map_or(1.0, |f| f.clock_scale);
    let expected_k = problem.reference_temperature();
    if expected_k.is_none() && field_scale == 1.0 {
        return Ok(());
    }
    match cumulative_agreement(problem, gl) {
        // A NaN relative error (a NaN or infinite closed form) fails too.
        Some((relative_error, _))
            if relative_error.is_nan() || relative_error > CUMULATIVE_REL_TOL =>
        {
            Err(IntegratorError::CumulativeReference {
                expected_k,
                field_scale,
                relative_error,
            })
        }
        _ => Ok(()),
    }
}

#[cfg(test)]
mod tests {
    use super::super::{gauss_legendre, integrate};
    use super::ClockGamma;

    /// `ClockGamma::at` is `integrate` bit for bit, before, at and between
    /// the breakpoints and past the last one; breakpoints at or past the end
    /// time are dropped, as `integrate` never reaches them.
    #[test]
    fn clock_gamma_is_integrate_bit_for_bit() {
        let gl = gauss_legendre();
        let g = |t: f64| (1.0 + t).powf(1.7) * (0.3 * t).sin().abs();
        let breakpoints = [0.25, 1.0, 3.5, 7.0];
        let clock = ClockGamma::new(&gl, &breakpoints, 7.0, g);
        assert_eq!(clock.breaks, [0.25, 1.0, 3.5]);
        for t in [0.0, 0.1, 0.25, 0.6, 1.0, 2.0, 3.5, 5.0, 7.0] {
            let want = integrate(&gl, &breakpoints, t, g);
            assert_eq!(clock.at(t).to_bits(), want.to_bits(), "t {t}");
        }
    }
}

//! Bracketed root finding by bisection.
//!
//! Plain bisection (see any numerical-analysis text, e.g. Burden & Faires,
//! *Numerical Analysis*, chapter 2) is used: it needs only a sign change, is
//! unconditionally convergent on a continuous function, and is the smallest
//! design that meets the series-resistance, compliance and implicit-step
//! solves that consume it.

use core::fmt;

/// Error returned by [`bisect`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RootError {
    /// `f(a)` and `f(b)` have the same strict sign, so no root is bracketed.
    NotBracketed,
    /// The function returned NaN or an infinity, or a bound was non-finite.
    NonFinite,
    /// The tolerance was not a positive finite number.
    InvalidTolerance,
    /// The iteration cap was reached before the interval shrank to the
    /// tolerance.
    NoConvergence,
}

impl fmt::Display for RootError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotBracketed => f.write_str("f(a) and f(b) have the same sign"),
            Self::NonFinite => f.write_str("non-finite function value or bracket bound"),
            Self::InvalidTolerance => f.write_str("tolerance must be positive and finite"),
            Self::NoConvergence => f.write_str("iteration cap reached before convergence"),
        }
    }
}

impl std::error::Error for RootError {}

/// Finds a root of `f` in the bracket between `a` and `b` by bisection.
///
/// The bracket may be given in either order (`a > b` is accepted). Behaviour:
///
/// - If `f(a)` or `f(b)` is exactly zero, that endpoint is returned
///   immediately.
/// - If `f(a)` and `f(b)` have the same sign, returns
///   [`RootError::NotBracketed`].
/// - Otherwise the bracket is halved until its half-width is at most `tol`
///   (absolute), and the midpoint is returned. An exact zero at a midpoint
///   ends the search early.
/// - A NaN or infinite value of `f` (or a non-finite bound) gives
///   [`RootError::NonFinite`]; a `tol` that is not positive and finite gives
///   [`RootError::InvalidTolerance`]; exhausting `max_iter` halvings gives
///   [`RootError::NoConvergence`]. The function never hangs or panics.
///
/// `f` is evaluated at both endpoints first, then once per iteration.
///
/// # Errors
///
/// See the cases above.
pub fn bisect<F: FnMut(f64) -> f64>(
    f: F,
    a: f64,
    b: f64,
    tol: f64,
    max_iter: usize,
) -> Result<f64, RootError> {
    bisect_rel(f, a, b, tol, 0.0, max_iter)
}

/// Like [`bisect`], with a stopping rule that is also relative to the root.
///
/// The bracket is halved until its half-width is at most
/// `max(atol, rtol * |mid|)`, `mid` being the current midpoint. `atol` is an
/// absolute floor and must be positive and finite; `rtol` must be finite and
/// non-negative, else [`RootError::InvalidTolerance`]. With `rtol = 0` this
/// is exactly [`bisect`] with `tol = atol`, bit for bit ([`bisect`] delegates
/// here).
///
/// A relative rule keeps a root far below the bracket width (a bracket with
/// an endpoint at 0, say) accurate to `rtol` of its own size, where an
/// absolute `tol` sized to the bracket would leave it with a large relative
/// error. Each halving costs one evaluation of `f`, so reaching `rtol` from a
/// bracket of width `w` needs about `log2(w / atol)` halvings in the worst
/// case. All other behaviour and errors are those of [`bisect`].
///
/// # Errors
///
/// See [`bisect`].
pub fn bisect_rel<F: FnMut(f64) -> f64>(
    f: F,
    a: f64,
    b: f64,
    atol: f64,
    rtol: f64,
    max_iter: usize,
) -> Result<f64, RootError> {
    bisect_rel_with_residual(f, a, b, atol, rtol, max_iter, None)
}

/// With a residual tolerance, prefer the usual midpoint of the converged
/// bracket if it satisfies `|f(x)| <= residual_tol`, then either endpoint. If
/// none qualify, refine within the same iteration budget. At adjacent floats
/// or the iteration limit, return the width-converged estimate so the caller
/// can report its model-specific residual or overflow error.
pub(crate) fn bisect_rel_with_residual<F: FnMut(f64) -> f64>(
    mut f: F,
    a: f64,
    b: f64,
    atol: f64,
    rtol: f64,
    max_iter: usize,
    residual_tol: Option<f64>,
) -> Result<f64, RootError> {
    if !(atol.is_finite() && atol > 0.0 && rtol.is_finite() && rtol >= 0.0) {
        return Err(RootError::InvalidTolerance);
    }
    if !(a.is_finite() && b.is_finite()) {
        return Err(RootError::NonFinite);
    }
    let (mut lo, mut hi) = if a <= b { (a, b) } else { (b, a) };
    let mut f_lo = f(lo);
    if !f_lo.is_finite() {
        return Err(RootError::NonFinite);
    }
    if f_lo == 0.0 {
        return Ok(lo);
    }
    let mut f_hi = f(hi);
    if !f_hi.is_finite() {
        return Err(RootError::NonFinite);
    }
    if f_hi == 0.0 {
        return Ok(hi);
    }
    if (f_lo < 0.0) == (f_hi < 0.0) {
        return Err(RootError::NotBracketed);
    }
    for step in 0..=max_iter {
        let half_width = 0.5 * (hi - lo);
        let mid = lo + half_width;
        let narrow = half_width <= atol.max(rtol * mid.abs());
        if narrow && residual_tol.is_none() {
            return Ok(mid);
        }
        if !narrow && step == max_iter {
            break;
        }
        let f_mid = f(mid);
        if !f_mid.is_finite() {
            return Err(RootError::NonFinite);
        }
        if f_mid == 0.0 {
            return Ok(mid);
        }
        if let Some(tol) = residual_tol.filter(|_| narrow) {
            for (point, value) in [(mid, f_mid), (lo, f_lo), (hi, f_hi)] {
                if value.abs() <= tol {
                    return Ok(point);
                }
            }
            if mid == lo || mid == hi || step == max_iter {
                return Ok(mid);
            }
        }
        if (f_mid < 0.0) == (f_lo < 0.0) {
            lo = mid;
            f_lo = f_mid;
        } else {
            hi = mid;
            f_hi = f_mid;
        }
    }
    Err(RootError::NoConvergence)
}

/// Maps `±∞` to `±f64::MAX` so an overflowed but correctly signed value can
/// still steer a bisection. NaN is passed through (and rejected by
/// [`bisect`]).
#[must_use]
pub fn saturate_inf(v: f64) -> f64 {
    if v == f64::INFINITY {
        f64::MAX
    } else if v == f64::NEG_INFINITY {
        -f64::MAX
    } else {
        v
    }
}

/// Walks `t` away from `t0` in direction `dir` (`±1`), doubling the step from
/// `step0`, until `f` takes the sign opposite to `positive_at_t0` (or is
/// exactly zero). Returns the bracket `(previous, t)`, in walk order, ready for
/// [`bisect`]. The distance from `t0` is capped at `max_span`; `None` is
/// returned if no sign change is found within it, or if `f` returns NaN.
pub fn expand_bracket<F: FnMut(f64) -> f64>(
    f: &mut F,
    t0: f64,
    positive_at_t0: bool,
    dir: f64,
    step0: f64,
    max_span: f64,
) -> Option<(f64, f64)> {
    let mut prev = t0;
    let mut step = step0;
    loop {
        let span = step.min(max_span);
        let t = t0 + dir * span;
        let v = f(t);
        if v.is_nan() {
            return None;
        }
        if (v > 0.0) != positive_at_t0 || v == 0.0 {
            return Some((prev, t));
        }
        if span >= max_span {
            return None;
        }
        prev = t;
        step *= 2.0;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn expand_bracket_finds_sign_change_both_directions() {
        let mut f = |t: f64| 5.0 - t;
        let (a, b) = expand_bracket(&mut f, 0.0, true, 1.0, 1.0, 40.0).unwrap();
        assert!(f(a) > 0.0 && f(b) <= 0.0, "a={a} b={b}");
        let mut g = |t: f64| t + 5.0;
        let (a, b) = expand_bracket(&mut g, 0.0, true, -1.0, 1.0, 40.0).unwrap();
        assert!(g(a) > 0.0 && g(b) <= 0.0, "a={a} b={b}");
    }

    #[test]
    fn expand_bracket_respects_cap_and_nan() {
        let mut never = |_: f64| 1.0;
        assert!(expand_bracket(&mut never, 0.0, true, 1.0, 1.0, 40.0).is_none());
        let mut nan = |_: f64| f64::NAN;
        assert!(expand_bracket(&mut nan, 0.0, true, 1.0, 1.0, 40.0).is_none());
        // A root exactly at the cap is still found.
        let mut at_cap = |t: f64| 40.0 - t;
        assert!(expand_bracket(&mut at_cap, 0.0, true, 1.0, 1.0, 40.0).is_some());
    }

    #[test]
    fn saturate_inf_maps_infinities_only() {
        assert_eq!(saturate_inf(f64::INFINITY), f64::MAX);
        assert_eq!(saturate_inf(f64::NEG_INFINITY), -f64::MAX);
        assert_eq!(saturate_inf(1.5), 1.5);
        assert!(saturate_inf(f64::NAN).is_nan());
    }

    #[test]
    fn sqrt_two() {
        let r = bisect(|x| x * x - 2.0, 0.0, 2.0, 1e-14, 200).unwrap();
        assert!((r - core::f64::consts::SQRT_2).abs() <= 1e-13, "r={r}");
    }

    #[test]
    fn dottie_number() {
        let r = bisect(|x| x.cos() - x, 0.0, 1.0, 1e-14, 200).unwrap();
        assert!((r - 0.739_085_133_215_160_6).abs() <= 1e-13, "r={r}");
    }

    #[test]
    fn root_at_endpoint_returns_immediately() {
        let mut calls = 0;
        let r = bisect(
            |x| {
                calls += 1;
                x - 1.0
            },
            1.0,
            3.0,
            1e-12,
            100,
        );
        assert_eq!(r, Ok(1.0));
        assert_eq!(calls, 1);
        assert_eq!(bisect(|x| x - 3.0, 1.0, 3.0, 1e-12, 100), Ok(3.0));
    }

    #[test]
    fn same_sign_bracket_is_an_error() {
        assert_eq!(
            bisect(|x| x * x + 1.0, -1.0, 1.0, 1e-12, 100),
            Err(RootError::NotBracketed)
        );
    }

    #[test]
    fn reversed_bracket_is_accepted() {
        let r = bisect(|x| x * x - 2.0, 2.0, 0.0, 1e-14, 200).unwrap();
        assert!((r - core::f64::consts::SQRT_2).abs() <= 1e-13);
    }

    #[test]
    fn non_finite_value_is_an_error() {
        assert_eq!(
            bisect(|_| f64::NAN, 0.0, 1.0, 1e-12, 100),
            Err(RootError::NonFinite)
        );
        assert_eq!(
            bisect(
                |x| if x > 0.4 && x < 0.6 {
                    f64::INFINITY
                } else {
                    x - 0.5
                },
                0.0,
                1.0,
                1e-12,
                100
            ),
            Err(RootError::NonFinite)
        );
        assert_eq!(
            bisect(|x| x, f64::NAN, 1.0, 1e-12, 100),
            Err(RootError::NonFinite)
        );
    }

    #[test]
    fn iteration_cap_is_an_error_not_a_hang() {
        assert_eq!(
            bisect(|x| x - 0.3, 0.0, 1.0, 1e-15, 3),
            Err(RootError::NoConvergence)
        );
    }

    #[test]
    fn invalid_tolerance_is_an_error() {
        for tol in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert_eq!(
                bisect(|x| x - 0.5, 0.0, 1.0, tol, 100),
                Err(RootError::InvalidTolerance)
            );
        }
    }

    #[test]
    fn rel_with_zero_rtol_is_bisect_bit_for_bit() {
        for (a, b, tol) in [(0.0, 2.0, 1e-14), (2.0, 0.0, 1e-9), (0.0, 1.0, 1e-3)] {
            let x = bisect(|x| x * x - 2.0, a, b, tol, 200);
            let y = bisect_rel(|x| x * x - 2.0, a, b, tol, 0.0, 200);
            assert_eq!(x.map(f64::to_bits), y.map(f64::to_bits));
        }
        let cap = |f: fn(f64, f64, f64, usize) -> Result<f64, RootError>| f(0.0, 1.0, 1e-15, 3);
        assert_eq!(
            cap(|a, b, t, n| bisect(|x| x - 0.3, a, b, t, n)),
            cap(|a, b, t, n| bisect_rel(|x| x - 0.3, a, b, t, 0.0, n))
        );
    }

    #[test]
    fn rel_stop_resolves_a_tiny_root_that_an_absolute_stop_misses() {
        let root = 4.0e-11;
        // Absolute tolerance sized to the bracket (1e-15 of 3): ~1e-4 relative.
        let abs = bisect(|x| x - root, 0.0, 3.0, 3e-15, 200).unwrap();
        assert!(((abs - root) / root).abs() > 1e-6, "abs={abs:e}");
        let rel = bisect_rel(|x| x - root, 0.0, 3.0, 1e-30, 1e-15, 200).unwrap();
        assert!(((rel - root) / root).abs() <= 4e-15, "rel={rel:e}");
    }

    #[test]
    fn a_width_converged_bracket_can_need_further_residual_refinement() {
        // Neither endpoint nor the first midpoint meets the drive tolerance.
        // Beyond the root the model would overflow.
        let f = |x| if x > 0.3 { f64::MAX } else { x - 0.3 };
        let tol = 1e-8;
        let x = bisect_rel_with_residual(f, 0.0, 1.0, 0.5, 0.0, 60, Some(tol)).unwrap();
        assert!(x <= 0.3 && f(x).abs() <= tol);
    }

    #[test]
    fn rel_iteration_cap_is_an_error() {
        assert_eq!(
            bisect_rel(|x| x - 4.0e-11, 0.0, 3.0, 1e-30, 1e-15, 10),
            Err(RootError::NoConvergence)
        );
    }

    #[test]
    fn rel_invalid_tolerances_are_errors() {
        for (atol, rtol) in [
            (1e-9, -1.0),
            (1e-9, f64::NAN),
            (1e-9, f64::INFINITY),
            (0.0, 1e-9),
        ] {
            assert_eq!(
                bisect_rel(|x| x - 0.5, 0.0, 1.0, atol, rtol, 100),
                Err(RootError::InvalidTolerance)
            );
        }
    }

    #[test]
    fn is_deterministic() {
        let a = bisect(|x| x.cos() - x, 0.0, 1.0, 1e-12, 100).unwrap();
        let b = bisect(|x| x.cos() - x, 0.0, 1.0, 1e-12, 100).unwrap();
        assert_eq!(a.to_bits(), b.to_bits());
    }
}

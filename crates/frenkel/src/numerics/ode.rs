//! Fixed-step explicit Runge–Kutta time stepping for small ODE systems.
//!
//! The classical fourth-order Runge–Kutta method (see any numerical-analysis
//! text, e.g. Burden & Faires, *Numerical Analysis*, chapter 5) on a state of
//! fixed size `N`. It is the smallest stepper that serves the two-variable
//! growth state of M5 (`docs/design/m5-thermal.md` section 6) and is shared
//! with M2 and M4 rather than kept privately in any one of them.
//!
//! The step size is the caller's. The stepper does not adapt it, so the caller
//! must keep `h` small against the fastest rate in the system (for the growth
//! law, `h * alpha` well below 1). It does check that the step is positive and
//! finite and that every result is finite, so a blown-up step is an error and
//! not a silent NaN.
//!
//! Everything here is a pure function of its inputs: no random numbers,
//! threads or statics, and times are computed as `k * h` rather than by
//! accumulation, so equal inputs give bit-identical outputs.

use core::fmt;

/// Byte budget for the trajectory [`integrate_rk4`] stores: 256 MiB.
///
/// The trajectory is `steps + 1` states of `N` `f64`s, so a step size that is
/// too small for the span (`steps = t_end / h`) would otherwise allocate
/// without bound. A request whose trajectory exceeds this budget is refused
/// with [`OdeError::StepBudgetExceeded`] before anything is allocated. The
/// largest legitimate callers use about 1e5 steps of a six-variable state,
/// under 5 MB.
pub const MAX_STATE_BYTES: usize = 256 * 1024 * 1024;

/// Bytes needed to store `steps + 1` states of `N` `f64`s, or `None` on
/// overflow.
fn trajectory_bytes<const N: usize>(steps: usize) -> Option<usize> {
    steps
        .checked_add(1)?
        .checked_mul(N)?
        .checked_mul(core::mem::size_of::<f64>())
}

/// Error returned by the steppers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OdeError {
    /// The step size was not a positive finite number.
    InvalidStep,
    /// The start time or the initial state was not finite.
    NonFiniteInput,
    /// The right-hand side or the stepped state became NaN or infinite.
    NonFinite,
    /// The requested step count would need more than [`MAX_STATE_BYTES`] to
    /// hold the trajectory.
    StepBudgetExceeded,
}

impl fmt::Display for OdeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidStep => f.write_str("step size must be positive and finite"),
            Self::NonFiniteInput => f.write_str("start time or initial state is not finite"),
            Self::NonFinite => f.write_str("non-finite derivative or state during stepping"),
            Self::StepBudgetExceeded => write!(
                f,
                "step count needs more than {MAX_STATE_BYTES} bytes of trajectory storage; \
                 use a larger step or a shorter span"
            ),
        }
    }
}

impl std::error::Error for OdeError {}

fn all_finite<const N: usize>(y: &[f64; N]) -> bool {
    y.iter().all(|v| v.is_finite())
}

fn axpy<const N: usize>(y: &[f64; N], c: f64, k: &[f64; N]) -> [f64; N] {
    let mut out = *y;
    for i in 0..N {
        out[i] += c * k[i];
    }
    out
}

/// One classical RK4 step of `dy/dt = f(t, y)` from `(t, y)` over `h`.
///
/// # Errors
///
/// [`OdeError::InvalidStep`] if `h` is not positive and finite;
/// [`OdeError::NonFiniteInput`] if `t` or `y` is not finite;
/// [`OdeError::NonFinite`] if `f` or the result is not finite.
pub fn rk4_step<const N: usize, F>(
    f: &mut F,
    t: f64,
    y: &[f64; N],
    h: f64,
) -> Result<[f64; N], OdeError>
where
    F: FnMut(f64, &[f64; N]) -> [f64; N],
{
    if !(h.is_finite() && h > 0.0) {
        return Err(OdeError::InvalidStep);
    }
    if !(t.is_finite() && all_finite(y)) {
        return Err(OdeError::NonFiniteInput);
    }
    let k1 = f(t, y);
    let k2 = f(t + 0.5 * h, &axpy(y, 0.5 * h, &k1));
    let k3 = f(t + 0.5 * h, &axpy(y, 0.5 * h, &k2));
    let k4 = f(t + h, &axpy(y, h, &k3));
    if !(all_finite(&k1) && all_finite(&k2) && all_finite(&k3) && all_finite(&k4)) {
        return Err(OdeError::NonFinite);
    }
    let mut out = *y;
    for i in 0..N {
        out[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }
    if all_finite(&out) {
        Ok(out)
    } else {
        Err(OdeError::NonFinite)
    }
}

/// Integrates `dy/dt = f(t, y)` from `(t0, y0)` for `steps` steps of size `h`.
///
/// Returns the `steps + 1` states at `t0 + k h` (the first is `y0`). The
/// time at step `k` is computed as `t0 + k * h`, never accumulated.
///
/// # Errors
///
/// As [`rk4_step`], and [`OdeError::StepBudgetExceeded`] if the `steps + 1`
/// states would need more than [`MAX_STATE_BYTES`] (checked before any
/// allocation).
pub fn integrate_rk4<const N: usize, F>(
    f: F,
    t0: f64,
    y0: [f64; N],
    h: f64,
    steps: usize,
) -> Result<Vec<[f64; N]>, OdeError>
where
    F: FnMut(f64, &[f64; N]) -> [f64; N],
{
    integrate_rk4_with_step_integrals(f, t0, y0, h, steps, N)
}

/// As `integrate_rk4`, with trailing components that integrate observables over
/// one interval. Their derivatives must be independent of the integral values.
/// Clear them before each RK4 step so the returned states retain the weighted
/// increments even when they are much smaller than a running total.
pub(crate) fn integrate_rk4_with_step_integrals<const N: usize, F>(
    mut f: F,
    t0: f64,
    y0: [f64; N],
    h: f64,
    steps: usize,
    first_integral: usize,
) -> Result<Vec<[f64; N]>, OdeError>
where
    F: FnMut(f64, &[f64; N]) -> [f64; N],
{
    match trajectory_bytes::<N>(steps) {
        Some(b) if b <= MAX_STATE_BYTES => {}
        _ => return Err(OdeError::StepBudgetExceeded),
    }
    let mut out = Vec::with_capacity(steps + 1);
    out.push(y0);
    let mut y = y0;
    for k in 0..steps {
        let t = t0 + (k as f64) * h;
        y[first_integral..].fill(0.0);
        y = rk4_step(&mut f, t, &y, h)?;
        out.push(y);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exponential_decay_matches_closed_form() {
        // dy/dt = -2 y, y(0) = 1  =>  y(1) = e^-2.
        let ys = integrate_rk4(|_, y| [-2.0 * y[0]], 0.0, [1.0], 0.01, 100).unwrap();
        let exact = (-2.0f64).exp();
        assert!((ys[100][0] - exact).abs() < 1e-9, "{}", ys[100][0]);
    }

    #[test]
    fn harmonic_oscillator_two_variables() {
        // y'' = -y as (y, v): y(2 pi) = 1, v(2 pi) = 0.
        let n = 2000;
        let h = 2.0 * core::f64::consts::PI / n as f64;
        let ys = integrate_rk4(|_, s| [s[1], -s[0]], 0.0, [1.0, 0.0], h, n).unwrap();
        assert!((ys[n][0] - 1.0).abs() < 1e-9);
        assert!(ys[n][1].abs() < 1e-9);
    }

    #[test]
    fn time_dependent_rhs_uses_step_time() {
        // dy/dt = t  =>  y(2) = 2 exactly for RK4.
        let ys = integrate_rk4(|t, _| [t], 0.0, [0.0], 0.5, 4).unwrap();
        assert!((ys[4][0] - 2.0).abs() < 1e-14);
    }

    #[test]
    fn fourth_order_convergence() {
        let err = |n: usize| {
            let h = 1.0 / n as f64;
            let ys = integrate_rk4(|_, y| [-y[0]], 0.0, [1.0], h, n).unwrap();
            (ys[n][0] - (-1.0f64).exp()).abs()
        };
        let ratio = err(10) / err(20);
        assert!((ratio - 16.0).abs() < 1.5, "ratio={ratio}");
    }

    #[test]
    fn invalid_step_is_an_error() {
        for h in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert_eq!(
                integrate_rk4(|_, y: &[f64; 1]| *y, 0.0, [1.0], h, 3),
                Err(OdeError::InvalidStep)
            );
        }
    }

    #[test]
    fn non_finite_input_and_blow_up_are_errors() {
        assert_eq!(
            integrate_rk4(|_, y: &[f64; 1]| *y, f64::NAN, [1.0], 0.1, 1),
            Err(OdeError::NonFiniteInput)
        );
        assert_eq!(
            integrate_rk4(|_, y: &[f64; 1]| *y, 0.0, [f64::NAN], 0.1, 1),
            Err(OdeError::NonFiniteInput)
        );
        // dy/dt = y^2 from y = 1 blows up at t = 1; a huge step overflows.
        assert_eq!(
            integrate_rk4(|_, y| [1e300 * y[0] * y[0]], 0.0, [1.0], 1.0, 3),
            Err(OdeError::NonFinite)
        );
    }

    #[test]
    fn absurd_step_counts_are_refused_before_allocating() {
        for steps in [usize::MAX, usize::MAX - 1, usize::MAX / 8] {
            assert_eq!(
                integrate_rk4(|_, y: &[f64; 6]| *y, 0.0, [1.0; 6], 1e-9, steps),
                Err(OdeError::StepBudgetExceeded)
            );
        }
        // Exactly one state over the budget, and the largest that fits.
        let n = 6;
        let fit = MAX_STATE_BYTES / (n * 8) - 1;
        assert!(trajectory_bytes::<6>(fit).unwrap() <= MAX_STATE_BYTES);
        assert!(trajectory_bytes::<6>(fit + 1).unwrap() > MAX_STATE_BYTES);
        assert_eq!(
            integrate_rk4(|_, y: &[f64; 6]| *y, 0.0, [1.0; 6], 1e-9, fit + 1),
            Err(OdeError::StepBudgetExceeded)
        );
        // steps = 0 is fine.
        assert_eq!(
            integrate_rk4(|_, y: &[f64; 1]| *y, 0.0, [1.0], 0.1, 0).unwrap(),
            vec![[1.0]]
        );
    }

    #[test]
    fn is_deterministic() {
        let run = || integrate_rk4(|_, s| [s[1], -s[0]], 0.0, [1.0, 0.3], 0.013, 500).unwrap();
        let (a, b) = (run(), run());
        for (x, y) in a.iter().zip(&b) {
            assert_eq!(x[0].to_bits(), y[0].to_bits());
            assert_eq!(x[1].to_bits(), y[1].to_bits());
        }
    }
}

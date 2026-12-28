//! Shared numerics: the single owner of frenkel's fixed-order Gauss–Legendre
//! quadrature, bracketed root finder and fixed-step ODE stepper.
//!
//! These blocks are designed once, here. The WKB integrals (M4), the
//! fixed-order `Γ(t)` of the 1/E ramp (M2), the series-resistance and
//! compliance solves (M4) and the growth time stepping (M5) take them from this
//! module rather than keeping private copies (`CLAUDE.md`, "A block is
//! designed once"; `docs/design/m4-conduction.md` section 8).
//!
//! Everything here is a pure function of its inputs: no random numbers, no
//! threads, no statics and no interior mutability, so equal inputs give
//! bit-identical outputs on any thread count. No physics-bearing constant is
//! introduced.
//!
//! - [`quadrature`]: [`GaussLegendre`] rules of caller-chosen order.
//! - [`roots`]: [`bisect`] and [`bisect_rel`], a bracketed root finder
//!   with an absolute or a relative stop.
//! - [`ode`]: [`rk4_step`] and [`integrate_rk4`], a fixed-step Runge–Kutta
//!   stepper for small systems.
//! - [`linear`]: [`line_fit`], the unweighted least-squares line,
//!   [`solve_tridiagonal`], the Thomas solve, and [`cholesky`],
//!   [`forward_substitute`] and [`solve_spd`], the dense symmetric positive
//!   definite solve.
//! - [`stencil`]: the cell-lattice solver of `m u - div(c grad u) = s`, the
//!   single owner of that operator (`docs/design/m7-growth.md` section 2,
//!   "One owner"; `docs/design/m5-thermal.md` section 3).

pub mod linear;
pub mod ode;
pub mod quadrature;
pub mod roots;
pub mod stencil;

pub use linear::{cholesky, forward_substitute, line_fit, solve_spd, solve_tridiagonal, LineFit};
pub use ode::{integrate_rk4, rk4_step, OdeError, MAX_STATE_BYTES};
pub use quadrature::{GaussLegendre, QuadratureError};
pub use roots::{bisect, bisect_rel, expand_bracket, saturate_inf, RootError};

/// Neumaier's compensated sum.
#[derive(Debug, Default, Clone, Copy)]
pub(crate) struct CompensatedSum {
    sum: f64,
    compensation: f64,
}

impl CompensatedSum {
    pub(crate) fn add(&mut self, x: f64) {
        let t = self.sum + x;
        if self.sum.abs() >= x.abs() {
            self.compensation += (self.sum - t) + x;
        } else {
            self.compensation += (x - t) + self.sum;
        }
        self.sum = t;
    }

    pub(crate) fn value(self) -> f64 {
        self.sum + self.compensation
    }
}

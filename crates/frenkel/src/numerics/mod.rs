//! Shared numerics: the single owner of frenkel's fixed-order Gauss–Legendre
//! quadrature and bracketed root finder.
//!
//! These two blocks are designed once, here. The WKB integrals (M4), the
//! fixed-order `Γ(t)` of the 1/E ramp (M2), the series-resistance and
//! compliance solves (M4) and the implicit step (M5) take them from this
//! module rather than keeping private copies (`CLAUDE.md`, "A block is
//! designed once"; `docs/design/m4-conduction.md` section 8).
//!
//! Everything here is a pure function of its inputs: no random numbers, no
//! threads, no statics and no interior mutability, so equal inputs give
//! bit-identical outputs on any thread count. No physics-bearing constant is
//! introduced.
//!
//! - [`quadrature`]: [`GaussLegendre`] rules of caller-chosen order.
//! - [`roots`]: [`bisect`], a bracketed root finder.
//! - [`stencil`]: the cell-lattice solver of `m u - div(c grad u) = s`, the
//!   single owner of that operator (`docs/design/m7-growth.md` section 2,
//!   "One owner"; `docs/design/m5-thermal.md` section 3).

pub mod quadrature;
pub mod roots;
pub mod stencil;

pub use quadrature::{GaussLegendre, QuadratureError};
pub use roots::{bisect, RootError};

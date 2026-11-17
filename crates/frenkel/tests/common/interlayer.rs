//! The bilayer of the M8 interlayer sweep (`docs/design/m8-stacks.md`,
//! section 6), shared by `stack_interlayer.rs` and `stack_determinism.rs`
//! (`#[path]` modules, not part of `common/mod.rs`).
//!
//! Layer 0 is the **thin layer**: one cell thick, so it breaks down at its
//! first defect. It plays the interlayer's part, and the sweep varies its
//! relative permittivity `eps_0` through `Stack::new`. Layer 1 is the
//! **thick layer**: four cells (one cell in the exact one-cell/one-cell
//! case), relative permittivity `EPS_THICK` = 8. Both are `6 x 6` columns
//! and share one rate law, the test stub `rate = (E / 1 GV/m)^4` per second.
//!
//! The layers are named by thickness, not "interlayer" and "high-k": with
//! one law for both, the thin layer is the stronger one only while its field
//! share is the smaller, that is while `eps_0 > EPS_THICK`, so over part of
//! the sweep the "interlayer" would have the higher permittivity, the
//! reverse of a real interfacial layer. The stub is not a physics model and
//! every number is illustrative and `assumed` (`docs/data-provenance.md`,
//! "stack test inputs").
#![allow(dead_code)]

use crate::common::lattice;
use frenkel::integrator_validation::TestLaw;
use frenkel::lattice::NeighbourRule;
use frenkel::stack::{Stack, StackLayer};
pub use frenkel::stack_validation::{
    power_law, rate_of, EPS_THICK, SIDE, TEMPERATURE, THICK_CELLS, VOLTAGE,
};

/// The bilayer: a one-cell thin layer of permittivity `eps_0` on a thick
/// layer of `thick_cells` cells and permittivity `EPS_THICK`, stress ending
/// at `end` (`f64::INFINITY` for none).
pub fn stack(law: &TestLaw, eps_0: f64, thick_cells: u32, end: f64) -> Stack<'_> {
    let layers = [
        StackLayer {
            lattice: lattice(SIDE, 1),
            eps_r: eps_0,
        },
        StackLayer {
            lattice: lattice(SIDE, thick_cells),
            eps_r: EPS_THICK,
        },
    ];
    Stack::new(
        &layers,
        NeighbourRule::Face,
        &[law, law],
        VOLTAGE,
        TEMPERATURE,
        end,
    )
    .unwrap()
}

/// `N g` of the thin layer: its survival is exactly `exp(-lambda_0 t)`.
pub fn lambda_0(stack: &Stack<'_>) -> f64 {
    f64::from(SIDE * SIDE) * rate_of(stack.layer_fields()[0])
}

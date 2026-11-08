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

use crate::common::{lattice, p};
use frenkel::kinetics::{Drive, DriveKind, GenerationRate, NamedParameter, Validity};
use frenkel::lattice::NeighbourRule;
use frenkel::stack::{Stack, StackLayer};

pub const EXPONENT: f64 = 4.0;
pub const VOLTAGE: f64 = 5.0;
pub const TEMPERATURE: f64 = 300.0;
pub const SIDE: u32 = 6;
/// Relative permittivity of the thick layer.
pub const EPS_THICK: f64 = 8.0;
/// Cells across the thick layer in the main sweep.
pub const THICK_CELLS: u32 = 4;

/// `rate = (E / 1 GV/m)^4` per second.
pub struct PowerLaw {
    params: [NamedParameter; 1],
}

impl PowerLaw {
    pub fn new() -> Self {
        Self {
            params: [NamedParameter {
                name: "lambda_ref",
                parameter: p(1.0, "1/s"),
            }],
        }
    }
}

/// The per-cell rate (1/s) at `field` (V/m).
pub fn rate_of(field: f64) -> f64 {
    (field / 1.0e9).powf(EXPONENT)
}

impl GenerationRate for PowerLaw {
    fn name(&self) -> &'static str {
        "field power-law stub"
    }
    fn drive_kind(&self) -> DriveKind {
        DriveKind::Field
    }
    fn rate(&self, d: &Drive) -> f64 {
        rate_of(d.field.expect("checked"))
    }
    fn is_separable(&self) -> bool {
        true
    }
    fn parameters(&self) -> &[NamedParameter] {
        &self.params
    }
    fn validity(&self) -> Validity {
        Validity::UNBOUNDED
    }
}

/// The bilayer: a one-cell thin layer of permittivity `eps_0` on a thick
/// layer of `thick_cells` cells and permittivity `EPS_THICK`, stress ending
/// at `end` (`f64::INFINITY` for none).
pub fn stack(law: &PowerLaw, eps_0: f64, thick_cells: u32, end: f64) -> Stack<'_> {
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
    Stack::new(&layers, NeighbourRule::Face, law, VOLTAGE, TEMPERATURE, end).unwrap()
}

/// `N g` of the thin layer: its survival is exactly `exp(-lambda_0 t)`.
pub fn lambda_0(stack: &Stack<'_>) -> f64 {
    f64::from(SIDE * SIDE) * rate_of(stack.layer_fields()[0])
}

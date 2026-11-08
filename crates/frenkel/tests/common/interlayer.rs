//! The bilayer of the M8 interlayer sweep (`docs/design/m8-stacks.md`,
//! section 6), shared by `stack_interlayer.rs` and `stack_determinism.rs`
//! (`#[path]` modules, not part of `common/mod.rs`).
//!
//! Layer 0 is the interlayer: one cell thick (relative permittivity 8), so it
//! breaks down at its first defect. Layer 1 is the high-k layer: four cells
//! (permittivity 4). Both are `6 x 6` columns. The rate law is the test stub
//! `rate = c_i (E / 1 GV/m)^4` per second with one prefactor `c_i` per layer;
//! `c_1 = 1` and the sweep scales `c_0`. The stub is not a physics model and
//! every number is illustrative and `assumed` (`docs/data-provenance.md`,
//! "stack test inputs").
#![allow(dead_code)]

use crate::common::{lattice, p};
use frenkel::integrator::{Problem, Stress};
use frenkel::kinetics::{Drive, DriveKind, GenerationRate, NamedParameter, Validity};
use frenkel::lattice::NeighbourRule;
use frenkel::stack::{Stack, StackLayer};

pub const EXPONENT: f64 = 4.0;
pub const VOLTAGE: f64 = 5.0;
pub const TEMPERATURE: f64 = 300.0;
pub const SIDE: u32 = 6;

/// `rate = prefactor (E / 1 GV/m)^4` per second.
pub struct ScaledPowerLaw {
    prefactor: f64,
    params: [NamedParameter; 1],
}

impl ScaledPowerLaw {
    pub fn new(prefactor: f64) -> Self {
        Self {
            prefactor,
            params: [NamedParameter {
                name: "lambda_ref",
                parameter: p(prefactor, "1/s"),
            }],
        }
    }
}

/// The rate (1/s) of a cell at `field` (V/m) for `prefactor`.
pub fn rate_of(prefactor: f64, field: f64) -> f64 {
    prefactor * (field / 1.0e9).powf(EXPONENT)
}

impl GenerationRate for ScaledPowerLaw {
    fn name(&self) -> &'static str {
        "field power-law stub"
    }
    fn drive_kind(&self) -> DriveKind {
        DriveKind::Field
    }
    fn rate(&self, d: &Drive) -> f64 {
        rate_of(self.prefactor, d.field.expect("checked"))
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

struct ConstStress {
    drive: Drive,
    end: f64,
}

impl Stress for ConstStress {
    fn drive(&self, _t: f64, _defects: u32) -> Drive {
        self.drive
    }
    fn is_piecewise_constant(&self) -> bool {
        true
    }
    fn end_time(&self) -> f64 {
        self.end
    }
}

/// The bilayer with the interlayer's prefactor `c_0`.
pub struct Interlayer {
    layers: [StackLayer; 2],
    laws: [ScaledPowerLaw; 2],
    stresses: [ConstStress; 2],
    fields: [f64; 2],
}

impl Interlayer {
    /// The bilayer with interlayer prefactor `c0`, stress ending at `end`
    /// (`f64::INFINITY` for none). Fields are those of the uncharged stack,
    /// which do not depend on the rate law.
    pub fn new(c0: f64, end: f64) -> Self {
        let layers = [
            StackLayer {
                lattice: lattice(SIDE, 1),
                eps_r: 8.0,
            },
            StackLayer {
                lattice: lattice(SIDE, 4),
                eps_r: 4.0,
            },
        ];
        let unit = ScaledPowerLaw::new(1.0);
        let stack = Stack::new(
            &layers,
            NeighbourRule::Face,
            &unit,
            VOLTAGE,
            TEMPERATURE,
            end,
        )
        .unwrap();
        let fields = [stack.layer_fields()[0], stack.layer_fields()[1]];
        let stress = |i: usize| ConstStress {
            drive: Drive::new(TEMPERATURE)
                .with_field(fields[i])
                .with_voltage(fields[i] * layers[i].lattice.thickness().value()),
            end,
        };
        Self {
            layers,
            laws: [ScaledPowerLaw::new(c0), ScaledPowerLaw::new(1.0)],
            stresses: [stress(0), stress(1)],
            fields,
        }
    }

    /// The field (V/m) in layer `i`.
    pub fn field(&self, i: usize) -> f64 {
        self.fields[i]
    }

    /// `N g` of the interlayer: its survival is exactly `exp(-lambda_0 t)`.
    pub fn lambda_0(&self, c0: f64) -> f64 {
        f64::from(SIDE * SIDE) * rate_of(c0, self.fields[0])
    }

    /// One integrator problem per layer, each under its own rate law.
    pub fn problems(&self) -> Vec<Problem<'_>> {
        (0..2)
            .map(|i| {
                Problem::new(
                    self.layers[i].lattice,
                    NeighbourRule::Face,
                    &self.laws[i],
                    &self.stresses[i],
                )
                .unwrap()
            })
            .collect()
    }
}

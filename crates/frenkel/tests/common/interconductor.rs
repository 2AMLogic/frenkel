//! The inter-conductor presets of #374 (`docs/reports/m8-interconductor.md`),
//! shared by `stack_layer_laws.rs` and `m8_interconductor.rs` (`#[path]`
//! modules, not part of `common/mod.rs`).
//!
//! The law is the √E law of #372 (`frenkel::kinetics::sqrt_e`) with the
//! constants a read source gives for dense CVD SiCOH between Cu lines 0.1 µm
//! apart: F. Chen, O. Bravo, K. Chanda, P. McLaughlin, T. Sullivan, J. Gill,
//! J. Lloyd, R. Kontra and J. A. Aitken, "A comprehensive study of low-k SiCOH
//! TDDB phenomena and its reliability lifetime model development," IEEE Int.
//! Reliability Physics Symp. Proc. 2006, p. 46, doi:10.1109/RELPHY.2006.251190
//! (**[read]**, #372 and #374): `k = 3.0` (p. 46), the reference condition of
//! Table 2 (5.0 MV/cm, 150 °C, p. 50), the Fig. 3 fit (p. 47) and the stress
//! matrix of Table 1 as validity. The library constants `chen_2006::*` are
//! used where they exist; the rest are figure-read check values with a row in
//! `docs/data-provenance.md`. `lambda_ref` is `assumed`: the time scale until
//! M11. Row: "Inter-conductor preset inputs (#374)".
#![allow(dead_code)]

use frenkel::conduction::poole_frenkel::{Lowering, PooleFrenkel};
use frenkel::conduction::stack::GroupInjection;
use frenkel::constants::{BOLTZMANN, ELEMENTARY_CHARGE};
use frenkel::kinetics::sqrt_e::{self, chen_2006, IonFlux, SqrtE};
use frenkel::lattice::Lattice;
use frenkel::parameter::{Parameter, Source};
use frenkel::stack::{Stack, StackLayer};

/// Rate per vacant cell at the reference condition, 1/s. Assumed: the pure
/// time scale (`docs/design/m2-kinetics.md`, section 3), so `1` is as good
/// as any value until M11 calibrates it.
pub const LAMBDA_REF: f64 = 1.0;
/// Reference field, V/m: 50 V over the 0.1 µm spacing, the "5.0MV/cm" of
/// Chen et al. 2006, Table 2 (p. 50), [`chen_2006::SPACING`].
pub const E_REF: f64 = 5.0e8;
/// Reference temperature, K: 150 °C, the temperature of Fig. 1, of the
/// 150 °C point of Fig. 4 and of Table 2.
pub const T_REF: f64 = 423.15;
/// Use field of the low-field comparison, V/m: 0.5 MV/cm, the lowest field
/// of the extrapolation of Lloyd et al. 2006, Fig. 3. Assumed as the use
/// condition; it is outside the measured range of every law compared.
pub const E_USE: f64 = 5.0e7;
/// Unit label of `g` in [`SqrtE::new`].
pub const G_UNIT: &str = "J (m/V)^(1/2)";
/// Voltage acceleration factor of Chen et al. 2006, Fig. 4 (p. 48) at
/// 150 °C, in `V^(-0.5)`: 5.021, marker centre read from the page (row
/// "F. Chen et al. 2006 Fig. 4 voltage acceleration factor").
pub const FIG4_GAMMA_150C: f64 = 5.021;
/// `gamma` of the impact-damage curve of Lloyd et al. 2006, Fig. 3 (p. 1645),
/// in `(m/V)^(1/2)`: the least-squares fit to the square markers (row
/// "J. R. Lloyd et al. 2006 Fig. 3 impact-damage curve fit"). Constants of
/// the paper's illustration, not material data. Defined once, for the
/// inter-conductor comparison of #769; the same values as the #374 preset.
pub const LLOYD_FIG3_GAMMA: f64 = frenkel::comparison::LLOYD_FIG3_GAMMA.value();
/// `a` of the same curve, V/m.
pub const LLOYD_FIG3_A: f64 = frenkel::comparison::LLOYD_FIG3_A.value();
/// Cell edge of the test lattices, m. Assumed test geometry (the 1 nm cell
/// of every M8 test), not a sourced cell size of SiCOH.
pub const A0: f64 = 1.0e-9;
/// Columns along the lines of the cap-interface test layers (`6` as in the
/// other M8 stack tests).
pub const LINE_CELLS: u32 = 6;
/// Columns across the dielectric height of the bulk layer; the cap
/// interface is the one row above it.
pub const BULK_ROWS: u32 = 3;
/// Cells across the lateral gap in the cap-interface test. Assumed test
/// geometry.
pub const GAP_CELLS: u32 = 4;
/// Columns per side of the single-layer runs that give the Weibull slope
/// against the cells across the gap.
pub const SLOPE_SIDE: u32 = 12;
/// Index of the cap-interface layer in [`cap_interface_layers`].
pub const INTERFACE: usize = 1;
/// Rate of the cap interface at the reference condition, as a multiple of
/// the bulk's: strengthened, equal and weakened. Powers of two, so the
/// scaling of every cell's time is exact in floating point.
pub const WEAKENING: [f64; 5] = [0.25, 1.0, 2.0, 4.0, 16.0];
/// Samples per Monte Carlo run of the inter-conductor tests.
pub const PRESET_SAMPLES: u64 = 4000;
/// Seed of the inter-conductor runs (the seed series of the M8 tests).
pub const SEED: u64 = 374_001;
/// Largest accepted `|z|` of a fraction against its reference.
pub const Z_MAX: f64 = 4.0;

/// An `Assumed` parameter.
pub fn assumed(value: f64, unit: &'static str) -> Parameter {
    Parameter::assumed(value, unit)
}

/// The Poole–Frenkel coefficient `beta = sqrt(q^3 / (pi eps_r eps0))` of the
/// conduction module at relative permittivity `k`, in `J (m/V)^(1/2)`. This
/// is `g` of the √E law at that permittivity (Chen et al., Eq. (6c): `2 beta_S`
/// for a monovalent ion). The trap depth and the prefactor are dummies: only
/// `beta()` is read.
pub fn g_at(k: f64) -> Parameter {
    PooleFrenkel::new(
        assumed(ELEMENTARY_CHARGE.value(), "J"),
        assumed(k, "1"),
        assumed(1.0, "1/(V m s)"),
        Lowering::CoulombCentre,
    )
    .unwrap()
    .beta()
}

/// A √E law in the Schottky form with Chen's zero-field energy, the
/// reference condition of Table 2 and Table 1 as validity, for a `g` in
/// `J (m/V)^(1/2)` and a rate `lambda_ref` per vacant cell at the reference.
pub fn chen_sqrt_e(lambda_ref: f64, g: Parameter) -> SqrtE {
    SqrtE::new(
        assumed(lambda_ref, "1/s"),
        assumed(E_REF, "V/m"),
        assumed(T_REF, "K"),
        chen_2006::EA0,
        g,
    )
    .unwrap()
    .with_validity(chen_2006::VALIDITY)
}

/// The SiCOH preset law: Chen's Fig. 3 fit, `g` = [`chen_2006::g_fit`].
pub fn preset_law() -> SqrtE {
    chen_sqrt_e(LAMBDA_REF, chen_2006::g_fit())
}

/// The preset law with `r` times the rate at the reference condition: the
/// only parameter that changes is `lambda_ref`.
pub fn preset_law_scaled(r: f64) -> SqrtE {
    chen_sqrt_e(LAMBDA_REF * r, chen_2006::g_fit())
}

/// Chen's model coefficient instead of the fit: `2 beta_S` at `k = 3.0`.
pub fn chen_model_law() -> SqrtE {
    chen_sqrt_e(LAMBDA_REF, g_at(chen_2006::K_SICOH.value()))
}

/// Chen's measured voltage acceleration of Fig. 4 at 150 °C instead:
/// `g = gamma_V k_B T sqrt(d)`, since `ln AF = gamma_V sqrt(V)` and
/// `sqrt(V) = sqrt(d E)`.
pub fn chen_fig4_law() -> SqrtE {
    let g = FIG4_GAMMA_150C * BOLTZMANN.value() * T_REF * chen_2006::SPACING.value().sqrt();
    chen_sqrt_e(
        LAMBDA_REF,
        Parameter::new(g, G_UNIT, Source::Citation(sqrt_e::CHEN2006), None),
    )
}

/// The Poole–Frenkel form of the preset law (Suzumura et al. 2006, Eq. (6)):
/// the same `Ea0` and `g`, and a lifetime that carries one more power of
/// `E^(-1)`.
pub fn poole_frenkel_form() -> SqrtE {
    preset_law().with_ion_flux(IonFlux::PooleFrenkel)
}

/// The impact-damage law of Lloyd et al. 2006, Eq. (2), on the constants of
/// the paper's Fig. 3 illustration, anchored at the same reference condition.
pub fn lloyd_fig3_law() -> frenkel::kinetics::impact_damage::ImpactDamage {
    frenkel::kinetics::impact_damage::ImpactDamage::new(
        assumed(LAMBDA_REF, "1/s"),
        assumed(E_REF, "V/m"),
        assumed(LLOYD_FIG3_GAMMA, "(m/V)^(1/2)"),
        assumed(LLOYD_FIG3_A, "V/m"),
    )
    .unwrap()
    .with_validity(frenkel::kinetics::impact_damage::TDDB_FIELD_RANGE)
}

/// A lattice of `columns_x x columns_y` columns, `across` cells across,
/// 1 nm cells.
pub fn slab(columns_x: u32, columns_y: u32, across: u32) -> Lattice {
    Lattice::from_cells(columns_x, columns_y, across, assumed(A0, "m")).unwrap()
}

/// The lateral gap with its cap interface: layer 0 is the bulk of the
/// dielectric (`LINE_CELLS x BULK_ROWS` columns), layer 1 the cap interface
/// (`LINE_CELLS x 1` columns, the row along the cap), both `across` cells
/// across and of relative permittivity `eps_r`.
pub fn cap_interface_layers(eps_r: f64, across: u32) -> [StackLayer; 2] {
    [
        StackLayer {
            lattice: slab(LINE_CELLS, BULK_ROWS, across),
            eps_r,
        },
        StackLayer {
            lattice: slab(LINE_CELLS, 1, across),
            eps_r,
        },
    ]
}

/// The gap of [`cap_interface_layers`] at the lateral field `field` (V/m)
/// and `temperature`, one law per layer, without an end time. The bulk and
/// the cap interface are parallel slabs of one gap, so both see the gap
/// field `V / s`: [`Stack::new`] divides a voltage as a series stack, and
/// [`Stack::with_conduction`] is its way to set each layer's field instead.
/// The flux, current density and energy of that solve are zero: the √E law
/// reads the field and the temperature only. The weakest link `min_i t_BD,i`
/// is the race between the two paths.
pub fn cap_interface_stack<'a>(
    layers: &[StackLayer],
    laws: &[&'a dyn frenkel::kinetics::GenerationRate],
    field: f64,
    temperature: f64,
) -> Stack<'a> {
    let across = layers[0].lattice.thickness().value();
    let solve = GroupInjection {
        v_c: field * across,
        flux: 0.0,
        current_density: 0.0,
        field: vec![field; layers.len()],
        energy: vec![0.0; layers.len()],
        radial: None,
        radial_group_ends: Vec::new(),
    };
    Stack::new(
        layers,
        frenkel::lattice::NeighbourRule::Face,
        laws,
        solve.v_c,
        temperature,
        f64::INFINITY,
    )
    .unwrap()
    .with_conduction(&solve)
    .unwrap()
}

//! One-dimensional multilayer stack field solver.
//!
//! The field in each layer of a planar dielectric stack between two electrodes,
//! from continuity of the normal displacement field. The relation is exact, so
//! there is no mesh and no iteration. The specification is the section
//! "1-D multilayer stack solver" of `docs/design/m3-fields.md`.
//!
//! This module is the single owner of the layer geometry and dielectric data
//! ([`Layer`]) and of the per-layer field relation `eps_i E_i = const`
//! (`docs/design/m4-conduction.md`, section 11). Other modules reuse
//! [`Layer`] and [`StackSolution`] and do not repeat either.
//!
//! # Model
//!
//! Layer `i` has thickness `t_i` and relative permittivity `eps_i`. The
//! coordinate `x` runs normal to the layers, the electrode at `x = 0` is at
//! potential `V` and the electrode at `x = sum t_i` is at 0. `E_i` is the
//! field in layer `i`, positive when it points from the high-potential
//! electrode toward the low one, and `D_i = eps0 eps_i E_i`.
//!
//! - Gauss's law across the interface between layers `j` and `j + 1`, which
//!   carries a free sheet charge density `sigma_j`: `D_{j+1} - D_j = sigma_j`.
//! - Potential: `sum_i E_i t_i = V`.
//!
//! With `S = sum_j t_j / eps_j` and `Q_i = sum_{j<i} sigma_j` (so `Q_1 = 0`),
//!
//! ```text
//! D_1 = ( eps0 V - sum_i (t_i / eps_i) Q_i ) / S
//! E_i = ( D_1 + Q_i ) / ( eps0 eps_i )
//! V_i = E_i t_i
//! C/A = eps0 / S
//! ```
//!
//! With no interface charge this reduces to `E_i = V / (eps_i S)`.
//!
//! # Sources
//!
//! - L. D. Landau and E. M. Lifshitz, *Electrodynamics of Continuous Media*,
//!   2nd ed. (Pergamon, 1984), section 3, boundary conditions. \[unchecked\]
//! - J. D. Jackson, *Classical Electrodynamics*, 3rd ed. (Wiley, 1999),
//!   section 4.4, boundary conditions on `D` and `E` at a dielectric
//!   interface. \[unchecked\]
//! - The closed forms above are derived in the design note (and re-checked in
//!   the tests here by substitution into both laws), so the equations are
//!   sound as physics; the citations are as unchecked as the note marks them.
//!
//! Scope: a classical continuum model with a uniform field in each layer. It
//! has no quantum corrections near the electrodes, no field penetration into
//! the electrodes and no lateral variation.

use std::fmt;

/// Vacuum permittivity `eps0`, in F/m.
///
/// CODATA 2022 recommended value, 8.854 187 8188(14) x 10^-12 F/m (standard
/// uncertainty 1.4 x 10^-21 F/m): P. J. Mohr et al., Rev. Mod. Phys. 97,
/// 025002 (2025), doi:10.1103/RevModPhys.97.025002. See
/// `docs/data-provenance.md`. The value is
/// [`crate::constants::VACUUM_PERMITTIVITY`], the one constants block
/// (`docs/design/m0-constants.md`); this is a plain `f64` alias for it.
pub const EPS0: f64 = crate::constants::VACUUM_PERMITTIVITY.value();

/// One dielectric layer of a planar stack.
///
/// Fields are in SI: `thickness` in metres, `eps_r` dimensionless. Both must
/// be finite and strictly positive; [`solve_stack`] checks this.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Layer {
    /// Layer thickness `t`, in m.
    pub thickness: f64,
    /// Relative permittivity `eps_r` (dimensionless).
    pub eps_r: f64,
}

impl Layer {
    /// Creates a layer from a thickness in m and a relative permittivity.
    ///
    /// The values are not checked here; [`solve_stack`] validates them.
    #[must_use]
    pub const fn new(thickness: f64, eps_r: f64) -> Self {
        Self { thickness, eps_r }
    }
}

/// Why a stack could not be solved.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FieldError {
    /// The stack has no layers.
    EmptyStack,
    /// A layer thickness is not finite and strictly positive.
    InvalidThickness {
        /// Index of the offending layer.
        layer: usize,
        /// The rejected value.
        value: f64,
    },
    /// A relative permittivity is not finite and strictly positive.
    InvalidPermittivity {
        /// Index of the offending layer.
        layer: usize,
        /// The rejected value.
        value: f64,
    },
    /// The applied voltage is not finite.
    InvalidVoltage(f64),
    /// The number of sheet charges is neither zero nor one fewer than the
    /// number of layers.
    SheetChargeCount {
        /// Number of layers given.
        layers: usize,
        /// Number of sheet charges given.
        charges: usize,
    },
    /// A sheet charge density is not finite.
    InvalidSheetCharge {
        /// Index of the interface (between layer `interface` and the next).
        interface: usize,
        /// The rejected value.
        value: f64,
    },
    /// The inputs are valid but the result overflowed to a non-finite value.
    NonFiniteResult,
}

impl fmt::Display for FieldError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::EmptyStack => write!(f, "the stack has no layers"),
            Self::InvalidThickness { layer, value } => {
                write!(
                    f,
                    "layer {layer}: thickness {value} is not finite and positive"
                )
            }
            Self::InvalidPermittivity { layer, value } => {
                write!(f, "layer {layer}: eps_r {value} is not finite and positive")
            }
            Self::InvalidVoltage(v) => write!(f, "applied voltage {v} is not finite"),
            Self::SheetChargeCount { layers, charges } => write!(
                f,
                "{charges} sheet charges for {layers} layers (expected 0 or {})",
                layers.saturating_sub(1)
            ),
            Self::InvalidSheetCharge { interface, value } => {
                write!(
                    f,
                    "interface {interface}: sheet charge {value} is not finite"
                )
            }
            Self::NonFiniteResult => write!(f, "the result is not finite (overflow)"),
        }
    }
}

impl std::error::Error for FieldError {}

/// The field on each side of one interface, in V/m.
///
/// `below` is in the layer nearer the electrode at potential `V`
/// (`x = 0`), `above` in the next layer. The jump in `eps0 eps_r E` across
/// the interface equals the sheet charge density there; see the module docs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct InterfaceField {
    /// Field in the layer on the high-potential side, in V/m.
    pub below: f64,
    /// Field in the layer on the low-potential side, in V/m.
    pub above: f64,
}

/// The solution of a stack: per-layer field and potential drop, the field at
/// each interface, and the capacitance per area.
#[derive(Debug, Clone, PartialEq)]
pub struct StackSolution {
    /// Field `E_i` in each layer, in V/m, in layer order from the electrode at
    /// potential `V`.
    pub field: Vec<f64>,
    /// Potential drop `V_i = E_i t_i` across each layer, in V.
    pub voltage_drop: Vec<f64>,
    /// Field on both sides of each of the `N - 1` interfaces, in V/m.
    pub interface_field: Vec<InterfaceField>,
    /// Capacitance per unit area `eps0 / S`, in F/m^2. It does not depend on
    /// the applied voltage or on the sheet charges.
    pub capacitance_per_area: f64,
}

/// Solves a planar stack with no interface charge.
///
/// Equivalent to [`solve_stack`] with an empty sheet-charge slice.
///
/// # Errors
///
/// See [`FieldError`].
pub fn solve_stack_uncharged(layers: &[Layer], voltage: f64) -> Result<StackSolution, FieldError> {
    solve_stack(layers, voltage, &[])
}

/// Solves a planar stack under an applied voltage, with optional fixed sheet
/// charge at the interfaces.
///
/// `layers` runs from the electrode at potential `voltage` to the electrode
/// at 0. `sheet_charge` is either empty (no interface charge) or holds one
/// density `sigma_j` in C/m^2 per interface, `layers.len() - 1` in all, with
/// `sigma_j` the charge between layer `j` and layer `j + 1`.
///
/// # Errors
///
/// Returns [`FieldError`] for an empty stack, a thickness or relative
/// permittivity that is not finite and positive, a non-finite voltage or
/// sheet charge, a wrong number of sheet charges, or a result that overflows.
pub fn solve_stack(
    layers: &[Layer],
    voltage: f64,
    sheet_charge: &[f64],
) -> Result<StackSolution, FieldError> {
    if layers.is_empty() {
        return Err(FieldError::EmptyStack);
    }
    for (i, l) in layers.iter().enumerate() {
        if !(l.thickness.is_finite() && l.thickness > 0.0) {
            return Err(FieldError::InvalidThickness {
                layer: i,
                value: l.thickness,
            });
        }
        if !(l.eps_r.is_finite() && l.eps_r > 0.0) {
            return Err(FieldError::InvalidPermittivity {
                layer: i,
                value: l.eps_r,
            });
        }
    }
    if !voltage.is_finite() {
        return Err(FieldError::InvalidVoltage(voltage));
    }
    if !sheet_charge.is_empty() && sheet_charge.len() != layers.len() - 1 {
        return Err(FieldError::SheetChargeCount {
            layers: layers.len(),
            charges: sheet_charge.len(),
        });
    }
    for (j, &s) in sheet_charge.iter().enumerate() {
        if !s.is_finite() {
            return Err(FieldError::InvalidSheetCharge {
                interface: j,
                value: s,
            });
        }
    }

    // S = sum t_j / eps_j, in m.
    let s: f64 = layers.iter().map(|l| l.thickness / l.eps_r).sum();

    // Work with q_i = Q_i / eps0 (V/m) so that the uncharged case is exactly
    // E_i = V / (eps_i S) without a round trip through eps0.
    let mut q = Vec::with_capacity(layers.len());
    let mut running = 0.0;
    q.push(0.0);
    for &sigma in sheet_charge {
        running += sigma / EPS0;
        q.push(running);
    }
    if sheet_charge.is_empty() {
        q.resize(layers.len(), 0.0);
    }

    // D_1 / eps0 = ( V - sum_i (t_i / eps_i) q_i ) / S
    let correction: f64 = layers
        .iter()
        .zip(&q)
        .map(|(l, &qi)| l.thickness / l.eps_r * qi)
        .sum();
    let d1 = (voltage - correction) / s;

    let field: Vec<f64> = layers
        .iter()
        .zip(&q)
        .map(|(l, &qi)| (d1 + qi) / l.eps_r)
        .collect();
    let voltage_drop: Vec<f64> = layers
        .iter()
        .zip(&field)
        .map(|(l, &e)| e * l.thickness)
        .collect();
    let interface_field: Vec<InterfaceField> = field
        .windows(2)
        .map(|w| InterfaceField {
            below: w[0],
            above: w[1],
        })
        .collect();
    let capacitance_per_area = EPS0 / s;

    let finite = field.iter().chain(&voltage_drop).all(|x| x.is_finite())
        && capacitance_per_area.is_finite();
    if !finite {
        return Err(FieldError::NonFiniteResult);
    }
    Ok(StackSolution {
        field,
        voltage_drop,
        interface_field,
        capacitance_per_area,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    fn rel_close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol * a.abs().max(b.abs())
    }

    /// Closed form of the design note, no interface charge, written
    /// independently of the solver.
    fn closed_form(layers: &[Layer], v: f64) -> Vec<f64> {
        let s: f64 = layers.iter().map(|l| l.thickness / l.eps_r).sum();
        layers.iter().map(|l| v / (l.eps_r * s)).collect()
    }

    // Example values for a hand check only: the layer dimensions and
    // permittivities are illustrative (assumed), not material data.
    fn two_layer() -> Vec<Layer> {
        vec![Layer::new(5e-9, 3.9), Layer::new(3e-9, 20.0)]
    }

    fn five_layer() -> Vec<Layer> {
        vec![
            Layer::new(1.0e-9, 3.9),
            Layer::new(2.5e-9, 25.0),
            Layer::new(0.7e-9, 7.5),
            Layer::new(4.0e-9, 11.7),
            Layer::new(1.5e-9, 80.0),
        ]
    }

    #[test]
    fn design_note_two_layer_example() {
        // t = (1, 1), eps = (1, 4): E = (0.8, 0.2) V.
        let sol =
            solve_stack_uncharged(&[Layer::new(1.0, 1.0), Layer::new(1.0, 4.0)], 1.0).unwrap();
        assert!(rel_close(sol.field[0], 0.8, 1e-14));
        assert!(rel_close(sol.field[1], 0.2, 1e-14));
        // C/A = eps0 / (1/1 + 1/4)
        assert!(rel_close(sol.capacitance_per_area, EPS0 / 1.25, 1e-14));
    }

    #[test]
    fn two_layer_matches_closed_form_and_hand_value() {
        let layers = two_layer();
        let sol = solve_stack_uncharged(&layers, 1.0).unwrap();
        for (e, c) in sol.field.iter().zip(closed_form(&layers, 1.0)) {
            assert!(rel_close(*e, c, 1e-12));
        }
        // Hand value: S = 5e-9/3.9 + 3e-9/20 = 1.4326923...e-9 m.
        let s = 5e-9 / 3.9 + 3e-9 / 20.0;
        assert!(rel_close(sol.field[0], 1.0 / (3.9 * s), 1e-12));
        let total: f64 = sol.voltage_drop.iter().sum();
        assert!(rel_close(total, 1.0, 1e-12));
        // Series capacitors: 1/C = t1/(eps0 eps1) + t2/(eps0 eps2).
        let c1 = EPS0 * 3.9 / 5e-9;
        let c2 = EPS0 * 20.0 / 3e-9;
        assert!(rel_close(
            sol.capacitance_per_area,
            c1 * c2 / (c1 + c2),
            1e-12
        ));
    }

    #[test]
    fn five_layer_matches_closed_form() {
        let layers = five_layer();
        let v = 2.3;
        let sol = solve_stack_uncharged(&layers, v).unwrap();
        for (e, c) in sol.field.iter().zip(closed_form(&layers, v)) {
            assert!(rel_close(*e, c, 1e-12));
        }
        let total: f64 = sol.voltage_drop.iter().sum();
        assert!(rel_close(total, v, 1e-12));
        // D continuity: eps_i E_i is the same in every layer.
        for w in layers.iter().zip(&sol.field).collect::<Vec<_>>().windows(2) {
            assert!(rel_close(
                w[0].0.eps_r * w[0].1,
                w[1].0.eps_r * w[1].1,
                1e-12
            ));
        }
    }

    #[test]
    fn single_layer_is_v_over_t() {
        let sol = solve_stack_uncharged(&[Layer::new(4e-9, 9.0)], 2.0).unwrap();
        assert!(rel_close(sol.field[0], 2.0 / 4e-9, 1e-14));
        assert!(sol.interface_field.is_empty());
        assert!(rel_close(
            sol.capacitance_per_area,
            EPS0 * 9.0 / 4e-9,
            1e-14
        ));
    }

    #[test]
    fn thin_high_eps_layer_next_to_thick_low_eps_layer() {
        let layers = [Layer::new(1e-9, 1000.0), Layer::new(100e-9, 2.0)];
        let sol = solve_stack_uncharged(&layers, 1.0).unwrap();
        for (e, c) in sol.field.iter().zip(closed_form(&layers, 1.0)) {
            assert!(rel_close(*e, c, 1e-12));
        }
        // The low-eps layer carries almost all of the voltage.
        assert!(sol.voltage_drop[1] > 0.999);
    }

    #[test]
    fn zero_sheet_charge_equals_no_charge() {
        let layers = five_layer();
        let a = solve_stack(&layers, 1.7, &[]).unwrap();
        let b = solve_stack(&layers, 1.7, &[0.0; 4]).unwrap();
        assert_eq!(a, b);
    }

    #[test]
    fn sheet_charge_satisfies_gauss_and_potential_laws() {
        let layers = five_layer();
        let v = 1.3;
        let sigma = [2e-3, -5e-3, 1e-3, 3e-3]; // C/m^2
        let sol = solve_stack(&layers, v, &sigma).unwrap();
        let d: Vec<f64> = layers
            .iter()
            .zip(&sol.field)
            .map(|(l, e)| EPS0 * l.eps_r * e)
            .collect();
        for (j, s) in sigma.iter().enumerate() {
            assert!(
                (d[j + 1] - d[j] - s).abs() <= 1e-12 * s.abs().max(d[j].abs()),
                "interface {j}"
            );
        }
        let total: f64 = layers
            .iter()
            .zip(&sol.field)
            .map(|(l, e)| e * l.thickness)
            .sum();
        assert!(rel_close(total, v, 1e-12));
        let drop_total: f64 = sol.voltage_drop.iter().sum();
        assert!(rel_close(drop_total, v, 1e-12));
        // Capacitance does not depend on the charge.
        let plain = solve_stack_uncharged(&layers, v).unwrap();
        assert_eq!(plain.capacitance_per_area, sol.capacitance_per_area);
    }

    #[test]
    fn interface_fields_are_the_neighbouring_layer_fields() {
        let layers = two_layer();
        let sol = solve_stack_uncharged(&layers, 1.0).unwrap();
        assert_eq!(sol.interface_field.len(), 1);
        assert_eq!(sol.interface_field[0].below, sol.field[0]);
        assert_eq!(sol.interface_field[0].above, sol.field[1]);
    }

    #[test]
    fn invalid_input_is_an_error() {
        let ok = Layer::new(1e-9, 4.0);
        assert_eq!(solve_stack_uncharged(&[], 1.0), Err(FieldError::EmptyStack));
        for t in [0.0, -1e-9, f64::NAN, f64::INFINITY] {
            assert!(matches!(
                solve_stack_uncharged(&[ok, Layer::new(t, 4.0)], 1.0),
                Err(FieldError::InvalidThickness { layer: 1, .. })
            ));
        }
        for e in [0.0, -3.0, f64::NAN, f64::INFINITY] {
            assert!(matches!(
                solve_stack_uncharged(&[Layer::new(1e-9, e)], 1.0),
                Err(FieldError::InvalidPermittivity { layer: 0, .. })
            ));
        }
        assert!(matches!(
            solve_stack_uncharged(&[ok], f64::NAN),
            Err(FieldError::InvalidVoltage(_))
        ));
        assert!(matches!(
            solve_stack(&[ok, ok], 1.0, &[0.0, 0.0]),
            Err(FieldError::SheetChargeCount {
                layers: 2,
                charges: 2
            })
        ));
        assert!(matches!(
            solve_stack(&[ok, ok], 1.0, &[f64::NAN]),
            Err(FieldError::InvalidSheetCharge { interface: 0, .. })
        ));
    }

    fn stack_strategy() -> impl Strategy<Value = Vec<Layer>> {
        prop::collection::vec((0.1e-9..50e-9_f64, 1.0..100.0_f64), 1..8)
            .prop_map(|v| v.into_iter().map(|(t, e)| Layer::new(t, e)).collect())
    }

    proptest! {
        #[test]
        fn scaling_thickness_scales_field_inversely(
            layers in stack_strategy(),
            k in 1e-3..1e3_f64,
            v in 0.1..10.0_f64,
        ) {
            let base = solve_stack_uncharged(&layers, v).unwrap();
            let scaled: Vec<Layer> =
                layers.iter().map(|l| Layer::new(l.thickness * k, l.eps_r)).collect();
            let sol = solve_stack_uncharged(&scaled, v).unwrap();
            for (a, b) in base.field.iter().zip(&sol.field) {
                prop_assert!(rel_close(a / k, *b, 1e-12));
            }
        }

        #[test]
        fn reversing_layers_keeps_each_layers_field(
            layers in stack_strategy(),
            v in 0.1..10.0_f64,
        ) {
            let base = solve_stack_uncharged(&layers, v).unwrap();
            let rev: Vec<Layer> = layers.iter().rev().copied().collect();
            let sol = solve_stack_uncharged(&rev, v).unwrap();
            for (a, b) in base.field.iter().zip(sol.field.iter().rev()) {
                prop_assert!(rel_close(*a, *b, 1e-12));
            }
        }

        #[test]
        fn drops_sum_to_applied_voltage(layers in stack_strategy(), v in -10.0..10.0_f64) {
            let sol = solve_stack_uncharged(&layers, v).unwrap();
            let total: f64 = sol.voltage_drop.iter().sum();
            prop_assert!((total - v).abs() <= 1e-12 * v.abs().max(1e-3));
        }
    }
}

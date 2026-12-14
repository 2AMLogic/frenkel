//! One-dimensional multilayer stack field solver (planar and coaxial
//! cylindrical).
//!
//! Computes the exact 1-D electrostatic field in a multilayer dielectric stack
//! between two electrodes from Gauss's law and continuity of normal
//! displacement. Because both geometries have closed-form solutions, there is
//! no mesh and no iteration. The planar specification is the section "1-D
//! multilayer stack solver" of `docs/design/m3-fields.md`.
//!
//! This module is the single owner of the layer geometry and dielectric data
//! ([`Layer`]), the coordinate geometry selector ([`Geometry`]), and the 1-D
//! stack solutions ([`StackSolution`], [`CoaxialStackSolution`],
//! [`GeometrySolution`]) (`docs/design/m4-conduction.md`, section 11). Other
//! modules reuse these types and do not repeat the electrostatics.
//!
//! # Planar model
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
//! # Coaxial cylindrical model (charge-free)
//!
//! With [`Geometry::CoaxialCylindrical`], the layers are concentric cylindrical
//! shells ordered from inner to outer around an inner electrode of radius
//! `r_0 = r_inner` held at signed potential `V`, with the outer electrode at
//! `r_n = r_0 + sum_j d_j` grounded (`phi(r_n) = 0`). Shell `j` spans
//! `[r_j, r_{j+1}]` with thickness `d_j` (`r_{j+1} = r_j + d_j`) and relative
//! permittivity `eps_j`, with no free volume or interface charge.
//!
//! By cylindrical symmetry and Gauss's law (`div D = 0` in each shell and
//! continuity of radial displacement `D_r = eps0 eps_j E_r(r)` across each
//! interface), `r eps_j E_j(r)` is constant across the whole stack. Integrating
//! `E_r(r) = -d phi / dr` from `r_0` to `r_n` gives:
//!
//! ```text
//! S        = sum_j ln(1 + d_j / r_j) / eps_j
//! E_j(r)   = V / (eps_j * r * S)
//! dV_j     = V * (ln(1 + d_j / r_j) / eps_j) / S
//! C/L      = 2 * pi * eps0 / S
//! ```
//!
//! Each logarithm is evaluated with `f64::ln_1p(d_j / r_j)` so thin shells
//! remain numerically stable as `r_inner` grows toward the planar limit
//! (`E_j(r) -> E_{j,planar}` with `O((sum d_j) / r_inner)` difference and
//! `(C/L) / (2 pi r_inner) -> C/A`). Signed potential is continuous across
//! every interface (`phi(r_0) = V`, `phi(r_n) = 0`) and `r eps_j E_j(r) = V / S`
//! is conserved across shells and permittivity jumps.
//!
//! A slab between two radial depths is queried as a whole:
//! [`CoaxialStackSolution::voltage_drop_between`] sums
//! [`CoaxialStackSolution::sub_shell_voltage_drop`] over the shells the slab
//! spans, and [`CoaxialStackSolution::volume_ratio_between`] is the volume of
//! the cylindrical slab over that of a planar slab of the same reference face
//! area at the inner electrode, `(r_outer + r_inner) / (2 r_inner)`.
//!
//! # Sources
//!
//! - L. D. Landau and E. M. Lifshitz, *Electrodynamics of Continuous Media*,
//!   2nd ed. (Pergamon, 1984), section 3, boundary conditions. \[unchecked\]
//! - J. D. Jackson, *Classical Electrodynamics*, 3rd ed. (Wiley, 1999),
//!   sections 1.3 and 4.4, Gauss's law and boundary conditions on `D` and `E`
//!   at a dielectric interface. \[unchecked\]
//! - The closed forms above are derived from Gauss's law and interface
//!   continuity (and re-checked in the tests here by substitution into both
//!   laws), so the equations are sound as physics; the citations are as
//!   unchecked as the design note marks them.
//!
//! Scope: a classical continuum model with no quantum corrections near the
//! electrodes, no field penetration into the electrodes and no axial or
//! azimuthal variation. Nonzero interface sheet charge is supported for
//! [`Geometry::Planar`] only.

use std::f64::consts::TAU;
use std::fmt;

use crate::parameter::{unit, Parameter, UnitMismatch};

/// Vacuum permittivity `eps0`, in F/m.
///
/// CODATA 2022 recommended value, 8.854 187 8188(14) x 10^-12 F/m (standard
/// uncertainty 1.4 x 10^-21 F/m): P. J. Mohr et al., Rev. Mod. Phys. 97,
/// 025002 (2025), doi:10.1103/RevModPhys.97.025002. See
/// `docs/data-provenance.md`. The value is
/// [`crate::constants::VACUUM_PERMITTIVITY`], the one constants block
/// (`docs/design/m0-constants.md`); this is a plain `f64` alias for it.
pub const EPS0: f64 = crate::constants::VACUUM_PERMITTIVITY.value();

/// One dielectric layer (or concentric cylindrical shell) of a 1-D stack.
///
/// Fields are in SI: `thickness` in metres, `eps_r` dimensionless. Both must
/// be finite and strictly positive; [`solve_stack`] and
/// [`solve_coaxial_stack_uncharged`] check this.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Layer {
    /// Layer thickness `t` (or radial shell thickness `d`), in m.
    pub thickness: f64,
    /// Relative permittivity `eps_r` (dimensionless).
    pub eps_r: f64,
}

impl Layer {
    /// Creates a layer from a thickness in m and a relative permittivity.
    ///
    /// The values are not checked here; the solver validates them.
    #[must_use]
    pub const fn new(thickness: f64, eps_r: f64) -> Self {
        Self { thickness, eps_r }
    }
}

/// Coordinate geometry of a 1-D multilayer dielectric stack.
///
/// The default is [`Self::Planar`]. [`Self::CoaxialCylindrical`] places the
/// layers as concentric cylindrical shells ordered from inner to outer around
/// an inner electrode of radius `r_inner` (in metres).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Geometry {
    /// Parallel-plate planar stack with uniform field in each layer.
    #[default]
    Planar,
    /// Charge-free coaxial cylindrical shell stack around an inner electrode
    /// of radius `r_inner` (m, finite and strictly positive).
    CoaxialCylindrical {
        /// Inner electrode radius `r_0`, in metres (`unit == "m"`).
        r_inner: Parameter,
    },
}

impl Geometry {
    /// Constructs [`Self::CoaxialCylindrical`] with the given inner radius.
    ///
    /// The unit and positivity of `r_inner` are validated by the solver.
    #[must_use]
    pub const fn coaxial_cylindrical(r_inner: Parameter) -> Self {
        Self::CoaxialCylindrical { r_inner }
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
    /// A parameter carries a unit label other than the one required.
    WrongUnit(UnitMismatch),
    /// The inner radius of a coaxial cylindrical stack is not finite and
    /// strictly positive.
    InvalidInnerRadius(f64),
    /// Nonzero interface sheet charge was supplied for a geometry that
    /// supports charge-free shells only.
    UnsupportedSheetCharge,
    /// The inputs are valid but the result overflowed to a non-finite value.
    NonFiniteResult,
}

impl From<UnitMismatch> for FieldError {
    fn from(e: UnitMismatch) -> Self {
        Self::WrongUnit(e)
    }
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
            Self::WrongUnit(m) => write!(f, "{m}"),
            Self::InvalidInnerRadius(r) => {
                write!(f, "inner radius {r} is not finite and positive")
            }
            Self::UnsupportedSheetCharge => {
                write!(
                    f,
                    "nonzero interface sheet charge is not supported in coaxial cylindrical geometry"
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
/// (`x = 0` or the inner electrode), `above` in the next layer. In planar
/// geometry the jump in `eps0 eps_r E` across the interface equals the sheet
/// charge density there; in charge-free coaxial cylindrical geometry
/// `r eps_r E` is conserved across the interface (`eps_j E_below = eps_{j+1} E_above`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct InterfaceField {
    /// Field in the layer on the inner / `V`-electrode side, in V/m.
    pub below: f64,
    /// Field in the layer on the outer / grounded-electrode side, in V/m.
    pub above: f64,
}

/// One-sided radial electric field at the inner and outer boundaries of one
/// cylindrical shell, in V/m.
///
/// For shell `j` spanning `[r_j, r_{j+1}]`, `inner` is `E_j(r_j^+)` and
/// `outer` is `E_j(r_{j+1}^-)`. Both are signed with the same convention as
/// [`StackSolution::field`]: positive when pointing radially outward from the
/// inner electrode at `V` toward the grounded outer electrode.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ShellBoundaryField {
    /// Radial field on the inner face of the shell (`r_j^+`), in V/m.
    pub inner: f64,
    /// Radial field on the outer face of the shell (`r_{j+1}^-`), in V/m.
    pub outer: f64,
}

/// The solution of a planar stack: per-layer field and potential drop, the
/// field at each interface, and the capacitance per area.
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

/// The electrostatic solution of a charge-free coaxial cylindrical dielectric
/// shell stack, queryable at any shell offset, depth, or radius.
///
/// Shells are ordered from inner to outer: shell `j` spans `[r_j, r_{j+1}]`
/// with thickness `d_j` and relative permittivity `eps_j`. The inner electrode
/// at `r_0 = r_inner` is held at signed potential `voltage` and the outer
/// electrode at `r_n = r_outer` is grounded (`0 V`).
#[derive(Debug, Clone, PartialEq)]
pub struct CoaxialStackSolution {
    /// Applied signed voltage `V` on the inner electrode, in V.
    pub voltage: f64,
    /// Inner electrode radius `r_0`, in m.
    pub r_inner: f64,
    /// Outer electrode radius `r_n = r_0 + sum d_j`, in m.
    pub r_outer: f64,
    /// Shell boundary radii `[r_0, r_1, ..., r_n]`, in m (length `N + 1`).
    pub shell_radii: Vec<f64>,
    /// Signed electrostatic potential `[phi(r_0), ..., phi(r_n)]` at each
    /// shell boundary, in V (length `N + 1`), with `phi(r_0) = V` and
    /// `phi(r_n) = 0`.
    pub boundary_potential: Vec<f64>,
    /// Signed potential drop `dV_j = phi(r_j) - phi(r_{j+1})` across each
    /// shell, in V (length `N`).
    pub voltage_drop: Vec<f64>,
    /// One-sided radial boundary fields `{ inner: E_j(r_j^+), outer: E_j(r_{j+1}^-) }`
    /// of each shell, in V/m (length `N`).
    pub shell_boundary_field: Vec<ShellBoundaryField>,
    /// One-sided radial field on both sides of each of the `N - 1` internal
    /// interfaces (`below = E_j(r_{j+1}^-)`, `above = E_{j+1}(r_{j+1}^+)`),
    /// in V/m.
    pub interface_field: Vec<InterfaceField>,
    /// Capacitance per unit axial length `C/L = 2 pi eps0 / S`, in F/m.
    /// Independent of the applied voltage.
    pub capacitance_per_length: f64,
    r_inner_param: Parameter,
    layers: Vec<Layer>,
    depth_boundaries: Vec<f64>,
    tail_s: Vec<f64>,
    s: f64,
}

impl CoaxialStackSolution {
    /// The [`Geometry::CoaxialCylindrical`] value this solution was built from.
    #[must_use]
    pub const fn geometry(&self) -> Geometry {
        Geometry::CoaxialCylindrical {
            r_inner: self.r_inner_param,
        }
    }

    /// The inner electrode radius parameter with its provenance.
    #[must_use]
    pub const fn r_inner_parameter(&self) -> Parameter {
        self.r_inner_param
    }

    /// The dielectric shells, ordered from inner to outer.
    #[must_use]
    pub fn layers(&self) -> &[Layer] {
        &self.layers
    }

    /// Cumulative radial depth boundaries `[0, d_0, d_0 + d_1, ..., sum d_j]`
    /// measured outward from `r_inner`, in m (length `N + 1`).
    #[must_use]
    pub fn depth_boundaries(&self) -> &[f64] {
        &self.depth_boundaries
    }

    /// Total dielectric thickness `sum_j d_j`, in m.
    #[must_use]
    pub fn total_thickness(&self) -> f64 {
        *self
            .depth_boundaries
            .last()
            .expect("non-empty shell stack has at least two boundaries")
    }

    /// Dimensionless cylindrical geometric factor `S = sum_j ln(1 + d_j / r_j) / eps_j`.
    #[must_use]
    pub const fn geometric_factor(&self) -> f64 {
        self.s
    }

    /// Signed electrostatic potential `phi(r_j + offset)` inside shell `layer`,
    /// in V, for `0 <= offset <= d_layer`.
    ///
    /// Computed in local depth coordinates via `ln_1p`, so it retains full
    /// floating-point precision even when `r_inner >> total_thickness` (where
    /// `r_inner + offset` would round to `r_inner`). Returns `None` if `layer`
    /// is out of range or `offset` is not in `[0, d_layer]`.
    #[must_use]
    pub fn potential_in_shell(&self, layer: usize, offset: f64) -> Option<f64> {
        let l = self.layers.get(layer)?;
        if !(offset.is_finite() && offset >= 0.0 && offset <= l.thickness) {
            return None;
        }
        if offset == 0.0 {
            return Some(self.boundary_potential[layer]);
        }
        if offset == l.thickness {
            return Some(self.boundary_potential[layer + 1]);
        }
        let rem = l.thickness - offset;
        let r = self.shell_radii[layer] + offset;
        let w = self.tail_s[layer + 1] + (rem / r).ln_1p() / l.eps_r;
        Some(if w == 0.0 {
            0.0
        } else {
            self.voltage * (w / self.s)
        })
    }

    /// Signed electrostatic potential `phi(r_inner + depth)` at radial depth
    /// `depth` in `[0, total_thickness]`, in V.
    ///
    /// Continuous across every shell interface, with `phi(0) = voltage` and
    /// `phi(total_thickness) = 0`. Remains accurate in the thin-shell
    /// large-radius limit. Returns `None` if `depth` is outside
    /// `[0, total_thickness]` or non-finite.
    #[must_use]
    pub fn potential_at_depth(&self, depth: f64) -> Option<f64> {
        let (layer, offset) = self.locate_depth(depth)?;
        self.potential_in_shell(layer, offset)
    }

    /// Signed electrostatic potential `phi(radius)` at radius `radius` in
    /// `[r_inner, r_outer]`, in V.
    ///
    /// Returns stored values at exact boundaries and evaluates interior
    /// points in depth coordinates. When several boundaries round to the same
    /// radius, use [`Self::potential_at_depth`] or [`Self::potential_in_shell`]
    /// to distinguish them.
    /// Returns `None` if `radius` is outside `[r_inner, r_outer]` or
    /// non-finite.
    #[must_use]
    pub fn potential_at_radius(&self, radius: f64) -> Option<f64> {
        if !(radius.is_finite() && radius >= self.r_inner && radius <= self.r_outer) {
            return None;
        }
        if radius == self.r_inner {
            return Some(self.boundary_potential[0]);
        }
        if radius == self.r_outer {
            return Some(*self.boundary_potential.last().expect("non-empty"));
        }
        let n = self.layers.len();
        let idx = self.shell_radii.partition_point(|&b| b <= radius);
        let j = idx.saturating_sub(1).min(n - 1);
        if radius == self.shell_radii[j] {
            return Some(self.boundary_potential[j]);
        }
        self.potential_at_depth(radius - self.r_inner)
    }

    /// Signed radial electric field `E_j(r_j + offset)` inside shell `layer`,
    /// in V/m, for `0 <= offset <= d_layer`.
    ///
    /// Unambiguous at shell interfaces because `layer` selects the side:
    /// `offset == 0.0` gives `shell_boundary_field[layer].inner` and
    /// `offset == d_layer` gives `shell_boundary_field[layer].outer`.
    /// Returns `None` if `layer` is out of range or `offset` is not in
    /// `[0, d_layer]`.
    #[must_use]
    pub fn field_in_shell(&self, layer: usize, offset: f64) -> Option<f64> {
        let l = self.layers.get(layer)?;
        if !(offset.is_finite() && offset >= 0.0 && offset <= l.thickness) {
            return None;
        }
        let r = if offset == l.thickness {
            self.shell_radii[layer + 1]
        } else {
            self.shell_radii[layer] + offset
        };
        Some(self.eval_field(layer, r))
    }

    /// Signed radial electric field `E_layer(radius)` inside shell `layer`,
    /// in V/m, for `r_layer <= radius <= r_{layer + 1}`.
    ///
    /// Because `layer` selects the side of any shared interface radius, this
    /// evaluates either `E_j(r_{j+1}^-)` (with `layer = j`) or
    /// `E_{j+1}(r_{j+1}^+)` (with `layer = j + 1`) unambiguously. Returns
    /// `None` if `layer` is out of range or `radius` is outside
    /// `[r_layer, r_{layer + 1}]`.
    #[must_use]
    pub fn field_at_radius_in_shell(&self, layer: usize, radius: f64) -> Option<f64> {
        if layer >= self.layers.len() || !radius.is_finite() {
            return None;
        }
        if radius < self.shell_radii[layer] || radius > self.shell_radii[layer + 1] {
            return None;
        }
        Some(self.eval_field(layer, radius))
    }

    /// Signed radial electric field at radial depth `depth` in
    /// `[0, total_thickness]`, in V/m.
    ///
    /// Internal interfaces `depth == depth_boundaries[k]` (`0 < k < N`) belong
    /// to shell `k` (right-continuous, `r_k^+`); the outer electrode
    /// `depth == total_thickness` belongs to the outermost shell `N - 1`
    /// (`r_n^-`). To query both sides of an interface explicitly, use
    /// [`Self::field_in_shell`], [`Self::shell_boundary_field`], or
    /// [`Self::interface_field`].
    #[must_use]
    pub fn field_at_depth(&self, depth: f64) -> Option<f64> {
        let (layer, offset) = self.locate_depth(depth)?;
        self.field_in_shell(layer, offset)
    }

    /// Signed radial electric field at radius `radius` in
    /// `[r_inner, r_outer]`, in V/m.
    ///
    /// The inner electrode belongs to shell `0` (`r_0^+`), even when another
    /// boundary rounds to `r_inner`. Distinct internal interfaces
    /// `radius == shell_radii[k]` (`0 < k < N`) belong to shell `k` (`r_k^+`).
    /// The outer electrode belongs to shell `N - 1` (`r_n^-`) when
    /// `r_outer > r_inner`. Query both sides of an interface with
    /// [`Self::field_at_radius_in_shell`], [`Self::shell_boundary_field`], or
    /// [`Self::interface_field`].
    #[must_use]
    pub fn field_at_radius(&self, radius: f64) -> Option<f64> {
        if !(radius.is_finite() && radius >= self.r_inner && radius <= self.r_outer) {
            return None;
        }
        let n = self.layers.len();
        let layer = if radius == self.r_inner {
            0
        } else if radius == self.r_outer {
            n - 1
        } else {
            let idx = self.shell_radii.partition_point(|&b| b <= radius);
            idx.saturating_sub(1).min(n - 1)
        };
        Some(self.eval_field(layer, radius))
    }

    /// Signed potential drop `phi(r_j + offset_inner) - phi(r_j + offset_outer)`
    /// across a sub-shell `[offset_inner, offset_outer]` inside shell `layer`,
    /// in V.
    ///
    /// Evaluated directly as `V * (ln_1p((offset_outer - offset_inner) / (r_j + offset_inner)) / eps_j) / S`
    /// to avoid subtraction cancellation on thin sub-slabs and at large radius.
    /// Returns `None` if `layer` is out of range or the offsets do not satisfy
    /// `0 <= offset_inner <= offset_outer <= d_layer`.
    #[must_use]
    pub fn sub_shell_voltage_drop(
        &self,
        layer: usize,
        offset_inner: f64,
        offset_outer: f64,
    ) -> Option<f64> {
        let l = self.layers.get(layer)?;
        if !(offset_inner.is_finite()
            && offset_outer.is_finite()
            && offset_inner >= 0.0
            && offset_inner <= offset_outer
            && offset_outer <= l.thickness)
        {
            return None;
        }
        if offset_inner == offset_outer {
            return Some(0.0);
        }
        let r_a = self.shell_radii[layer] + offset_inner;
        let delta = offset_outer - offset_inner;
        let term = (delta / r_a).ln_1p() / l.eps_r;
        Some(self.voltage * (term / self.s))
    }

    /// Signed potential drop `phi(r_inner + depth_inner) - phi(r_inner + depth_outer)`
    /// between two radial depths, in V: the part of the stack voltage across
    /// the slab `[depth_inner, depth_outer]`, which may span several shells.
    ///
    /// Each shell's part is [`Self::sub_shell_voltage_drop`] of the slab, so a
    /// thin slab keeps full precision. The drops over the slabs that tile
    /// `[0, total_thickness]` sum to the applied voltage. Returns `None` if
    /// the depths do not satisfy `0 <= depth_inner <= depth_outer <=
    /// total_thickness`, or are not finite.
    #[must_use]
    pub fn voltage_drop_between(&self, depth_inner: f64, depth_outer: f64) -> Option<f64> {
        let total = self.total_thickness();
        if !(depth_inner.is_finite()
            && depth_outer.is_finite()
            && depth_inner >= 0.0
            && depth_inner <= depth_outer
            && depth_outer <= total)
        {
            return None;
        }
        let mut drop = 0.0;
        for (j, l) in self.layers.iter().enumerate() {
            let start = self.depth_boundaries[j];
            let end = self.depth_boundaries[j + 1];
            if end <= depth_inner {
                continue;
            }
            if start >= depth_outer {
                break;
            }
            // The shell's own thickness bounds the offsets: its running
            // boundaries differ from it by rounding.
            let a = (depth_inner - start).clamp(0.0, l.thickness);
            let b = (depth_outer - start).clamp(0.0, l.thickness);
            drop += self.sub_shell_voltage_drop(j, a, b)?;
        }
        Some(drop)
    }

    /// Ratio of the volume of the cylindrical slab between two radial depths
    /// to the volume of a planar slab of the same thickness and the same
    /// reference face area.
    ///
    /// The reference is a face area `A_ref` on the inner electrode: the slab
    /// is the sector of angular width `A_ref / (2 pi r_inner)` and axial
    /// length 1, so its volume is
    ///
    /// ```text
    /// V = pi (r_outer^2 - r_inner^2) A_ref / (2 pi r_inner)
    ///   = A_ref (r_outer - r_inner) (r_outer + r_inner) / (2 r_inner)
    /// ```
    ///
    /// and the ratio to `A_ref (r_outer - r_inner)` is
    /// `(r_outer + r_inner) / (2 r_inner)`, evaluated as
    /// `1 + (depth_inner + depth_outer) / (2 r_inner)` in depth coordinates so
    /// a thin stack far from the axis keeps full precision. It is 1 at the
    /// inner electrode and grows linearly with the depth. Returns `None` if
    /// the depths do not satisfy `0 <= depth_inner <= depth_outer <=
    /// total_thickness`, or are not finite.
    #[must_use]
    pub fn volume_ratio_between(&self, depth_inner: f64, depth_outer: f64) -> Option<f64> {
        let total = self.total_thickness();
        if !(depth_inner.is_finite()
            && depth_outer.is_finite()
            && depth_inner >= 0.0
            && depth_inner <= depth_outer
            && depth_outer <= total)
        {
            return None;
        }
        Some(1.0 + (depth_inner + depth_outer) / (2.0 * self.r_inner))
    }

    fn eval_field(&self, layer: usize, radius: f64) -> f64 {
        self.voltage / (self.layers[layer].eps_r * (radius * self.s))
    }

    fn locate_depth(&self, depth: f64) -> Option<(usize, f64)> {
        let total = self.total_thickness();
        if !(depth.is_finite() && depth >= 0.0 && depth <= total) {
            return None;
        }
        let n = self.layers.len();
        if depth == total {
            return Some((n - 1, self.layers[n - 1].thickness));
        }
        let idx = self.depth_boundaries.partition_point(|&b| b <= depth);
        let j = idx.saturating_sub(1).min(n - 1);
        let offset = (depth - self.depth_boundaries[j]).clamp(0.0, self.layers[j].thickness);
        Some((j, offset))
    }
}

/// The electrostatic solution of a 1-D dielectric stack for either
/// [`Geometry::Planar`] or [`Geometry::CoaxialCylindrical`].
#[derive(Debug, Clone, PartialEq)]
pub enum GeometrySolution {
    /// Planar stack solution (`capacitance_per_area` in F/m^2).
    Planar(StackSolution),
    /// Charge-free coaxial cylindrical shell solution (`capacitance_per_length`
    /// in F/m).
    CoaxialCylindrical(Box<CoaxialStackSolution>),
}

impl GeometrySolution {
    /// The [`Geometry`] this solution corresponds to.
    #[must_use]
    pub fn geometry(&self) -> Geometry {
        match self {
            Self::Planar(_) => Geometry::Planar,
            Self::CoaxialCylindrical(sol) => sol.geometry(),
        }
    }

    /// Potential drop across each layer or shell, in V.
    #[must_use]
    pub fn voltage_drop(&self) -> &[f64] {
        match self {
            Self::Planar(sol) => &sol.voltage_drop,
            Self::CoaxialCylindrical(sol) => &sol.voltage_drop,
        }
    }

    /// One-sided field on both sides of each internal interface, in V/m.
    #[must_use]
    pub fn interface_field(&self) -> &[InterfaceField] {
        match self {
            Self::Planar(sol) => &sol.interface_field,
            Self::CoaxialCylindrical(sol) => &sol.interface_field,
        }
    }

    /// Borrows the planar solution, if this is [`Self::Planar`].
    #[must_use]
    pub const fn as_planar(&self) -> Option<&StackSolution> {
        match self {
            Self::Planar(sol) => Some(sol),
            Self::CoaxialCylindrical(_) => None,
        }
    }

    /// Borrows the coaxial cylindrical solution, if this is
    /// [`Self::CoaxialCylindrical`].
    #[must_use]
    pub fn as_coaxial(&self) -> Option<&CoaxialStackSolution> {
        match self {
            Self::Planar(_) => None,
            Self::CoaxialCylindrical(sol) => Some(sol),
        }
    }
}

fn validate_layers_and_voltage(layers: &[Layer], voltage: f64) -> Result<(), FieldError> {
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
    Ok(())
}

fn validate_sheet_charge(layer_count: usize, sheet_charge: &[f64]) -> Result<(), FieldError> {
    if !sheet_charge.is_empty() && sheet_charge.len() != layer_count - 1 {
        return Err(FieldError::SheetChargeCount {
            layers: layer_count,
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
    Ok(())
}

pub(crate) fn validate_r_inner(r_inner: Parameter) -> Result<f64, FieldError> {
    let r0 = r_inner.expect_unit("r_inner", unit::LENGTH)?;
    if !(r0.is_finite() && r0 > 0.0) {
        return Err(FieldError::InvalidInnerRadius(r0));
    }
    Ok(r0)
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
    validate_layers_and_voltage(layers, voltage)?;
    validate_sheet_charge(layers.len(), sheet_charge)?;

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

/// Solves a charge-free coaxial cylindrical dielectric shell stack under a
/// signed applied voltage `voltage` on the inner electrode (with the outer
/// electrode grounded at 0 V).
///
/// `layers` are ordered from inner to outer around an inner electrode of
/// radius `r_inner` (in metres, `unit == "m"`). Uses
/// `S = sum_j ln_1p(d_j / r_j) / eps_j`, `E_j(r) = V / (eps_j r S)`, and
/// `C/L = 2 pi eps0 / S`.
///
/// # Errors
///
/// Returns [`FieldError`] for an empty stack, a thickness or relative
/// permittivity that is not finite and positive, a non-finite voltage, an
/// inner radius with wrong unit or non-positive value, or a result that
/// overflows or underflows to a non-finite quantity.
pub fn solve_coaxial_stack_uncharged(
    layers: &[Layer],
    r_inner: Parameter,
    voltage: f64,
) -> Result<CoaxialStackSolution, FieldError> {
    validate_layers_and_voltage(layers, voltage)?;
    let r0 = validate_r_inner(r_inner)?;

    let n = layers.len();
    let mut depth_boundaries = Vec::with_capacity(n + 1);
    let mut shell_radii = Vec::with_capacity(n + 1);
    depth_boundaries.push(0.0);
    shell_radii.push(r0);
    let mut depth = 0.0;
    for l in layers {
        depth += l.thickness;
        depth_boundaries.push(depth);
        shell_radii.push(r0 + depth);
    }
    let r_outer = shell_radii[n];

    let shell_s: Vec<f64> = layers
        .iter()
        .enumerate()
        .map(|(j, l)| (l.thickness / shell_radii[j]).ln_1p() / l.eps_r)
        .collect();

    let mut tail_s = vec![0.0; n + 1];
    for j in (0..n).rev() {
        tail_s[j] = tail_s[j + 1] + shell_s[j];
    }
    let s = tail_s[0];
    if !(s.is_finite() && s > 0.0) {
        return Err(FieldError::NonFiniteResult);
    }

    let mut boundary_potential = Vec::with_capacity(n + 1);
    boundary_potential.push(voltage);
    for &t in &tail_s[1..n] {
        boundary_potential.push(voltage * (t / s));
    }
    boundary_potential.push(0.0);

    let voltage_drop: Vec<f64> = shell_s.iter().map(|&sj| voltage * (sj / s)).collect();
    let shell_boundary_field: Vec<ShellBoundaryField> = layers
        .iter()
        .enumerate()
        .map(|(j, l)| ShellBoundaryField {
            inner: voltage / (l.eps_r * (shell_radii[j] * s)),
            outer: voltage / (l.eps_r * (shell_radii[j + 1] * s)),
        })
        .collect();
    let interface_field: Vec<InterfaceField> = shell_boundary_field
        .windows(2)
        .map(|w| InterfaceField {
            below: w[0].outer,
            above: w[1].inner,
        })
        .collect();
    let capacitance_per_length = TAU * EPS0 / s;

    let finite = depth_boundaries.iter().all(|x| x.is_finite())
        && shell_radii.iter().all(|x| x.is_finite())
        && boundary_potential.iter().all(|x| x.is_finite())
        && voltage_drop.iter().all(|x| x.is_finite())
        && shell_boundary_field
            .iter()
            .all(|f| f.inner.is_finite() && f.outer.is_finite())
        && capacitance_per_length.is_finite()
        && capacitance_per_length > 0.0;
    if !finite {
        return Err(FieldError::NonFiniteResult);
    }

    Ok(CoaxialStackSolution {
        voltage,
        r_inner: r0,
        r_outer,
        shell_radii,
        boundary_potential,
        voltage_drop,
        shell_boundary_field,
        interface_field,
        capacitance_per_length,
        r_inner_param: r_inner,
        layers: layers.to_vec(),
        depth_boundaries,
        tail_s,
        s,
    })
}

/// Solves an uncharged 1-D stack for the chosen [`Geometry`].
///
/// Equivalent to [`solve_stack_with_geometry`] with an empty sheet-charge slice.
///
/// # Errors
///
/// See [`FieldError`].
pub fn solve_stack_uncharged_with_geometry(
    layers: &[Layer],
    geometry: Geometry,
    voltage: f64,
) -> Result<GeometrySolution, FieldError> {
    solve_stack_with_geometry(layers, geometry, voltage, &[])
}

/// Solves a 1-D dielectric stack for the chosen [`Geometry`] under an applied
/// signed voltage `voltage` and optional interface `sheet_charge`.
///
/// For [`Geometry::Planar`], delegates to [`solve_stack`]. For
/// [`Geometry::CoaxialCylindrical`], solves charge-free concentric shells via
/// [`solve_coaxial_stack_uncharged`] and refuses any nonzero sheet charge with
/// [`FieldError::UnsupportedSheetCharge`].
///
/// # Errors
///
/// See [`FieldError`].
pub fn solve_stack_with_geometry(
    layers: &[Layer],
    geometry: Geometry,
    voltage: f64,
    sheet_charge: &[f64],
) -> Result<GeometrySolution, FieldError> {
    match geometry {
        Geometry::Planar => {
            solve_stack(layers, voltage, sheet_charge).map(GeometrySolution::Planar)
        }
        Geometry::CoaxialCylindrical { r_inner } => {
            validate_layers_and_voltage(layers, voltage)?;
            let _ = validate_r_inner(r_inner)?;
            validate_sheet_charge(layers.len(), sheet_charge)?;
            if sheet_charge.iter().any(|&q| q != 0.0) {
                return Err(FieldError::UnsupportedSheetCharge);
            }
            solve_coaxial_stack_uncharged(layers, r_inner, voltage)
                .map(|sol| GeometrySolution::CoaxialCylindrical(Box::new(sol)))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::{assert_f64_bits_identical_across_threads, rel_err};
    use proptest::prelude::*;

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
        assert!(rel_err(sol.field[0], 0.8) <= 1e-14);
        assert!(rel_err(sol.field[1], 0.2) <= 1e-14);
        // C/A = eps0 / (1/1 + 1/4)
        assert!(rel_err(sol.capacitance_per_area, EPS0 / 1.25) <= 1e-14);
    }

    #[test]
    fn two_layer_matches_closed_form_and_hand_value() {
        let layers = two_layer();
        let sol = solve_stack_uncharged(&layers, 1.0).unwrap();
        for (e, c) in sol.field.iter().zip(closed_form(&layers, 1.0)) {
            assert!(rel_err(*e, c) <= 1e-12);
        }
        // Hand value: S = 5e-9/3.9 + 3e-9/20 = 1.4326923...e-9 m.
        let s = 5e-9 / 3.9 + 3e-9 / 20.0;
        assert!(rel_err(sol.field[0], 1.0 / (3.9 * s)) <= 1e-12);
        let total: f64 = sol.voltage_drop.iter().sum();
        assert!(rel_err(total, 1.0) <= 1e-12);
        // Series capacitors: 1/C = t1/(eps0 eps1) + t2/(eps0 eps2).
        let c1 = EPS0 * 3.9 / 5e-9;
        let c2 = EPS0 * 20.0 / 3e-9;
        assert!(rel_err(sol.capacitance_per_area, c1 * c2 / (c1 + c2)) <= 1e-12);
    }

    #[test]
    fn five_layer_matches_closed_form() {
        let layers = five_layer();
        let v = 2.3;
        let sol = solve_stack_uncharged(&layers, v).unwrap();
        for (e, c) in sol.field.iter().zip(closed_form(&layers, v)) {
            assert!(rel_err(*e, c) <= 1e-12);
        }
        let total: f64 = sol.voltage_drop.iter().sum();
        assert!(rel_err(total, v) <= 1e-12);
        // D continuity: eps_i E_i is the same in every layer.
        for w in layers.iter().zip(&sol.field).collect::<Vec<_>>().windows(2) {
            assert!(rel_err(w[0].0.eps_r * w[0].1, w[1].0.eps_r * w[1].1) <= 1e-12);
        }
    }

    #[test]
    fn single_layer_is_v_over_t() {
        let sol = solve_stack_uncharged(&[Layer::new(4e-9, 9.0)], 2.0).unwrap();
        assert!(rel_err(sol.field[0], 2.0 / 4e-9) <= 1e-14);
        assert!(sol.interface_field.is_empty());
        assert!(rel_err(sol.capacitance_per_area, EPS0 * 9.0 / 4e-9) <= 1e-14);
    }

    #[test]
    fn thin_high_eps_layer_next_to_thick_low_eps_layer() {
        let layers = [Layer::new(1e-9, 1000.0), Layer::new(100e-9, 2.0)];
        let sol = solve_stack_uncharged(&layers, 1.0).unwrap();
        for (e, c) in sol.field.iter().zip(closed_form(&layers, 1.0)) {
            assert!(rel_err(*e, c) <= 1e-12);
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
        assert!(rel_err(total, v) <= 1e-12);
        let drop_total: f64 = sol.voltage_drop.iter().sum();
        assert!(rel_err(drop_total, v) <= 1e-12);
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
                prop_assert!(rel_err(a / k, *b) <= 1e-12);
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
                prop_assert!(rel_err(*a, *b) <= 1e-12);
            }
        }

        #[test]
        fn drops_sum_to_applied_voltage(layers in stack_strategy(), v in -10.0..10.0_f64) {
            let sol = solve_stack_uncharged(&layers, v).unwrap();
            let total: f64 = sol.voltage_drop.iter().sum();
            prop_assert!((total - v).abs() <= 1e-12 * v.abs().max(1e-3));
        }

        #[test]
        fn coaxial_uniform_scaling_preserves_capacitance_and_scales_field(
            layers in stack_strategy(),
            r0 in 1e-9..1e-6_f64,
            k in 1e-3..1e3_f64,
            v in -10.0..10.0_f64,
        ) {
            let base = solve_coaxial_stack_uncharged(
                &layers,
                Parameter::assumed(r0, unit::LENGTH),
                v,
            )
            .unwrap();
            let scaled_layers: Vec<Layer> =
                layers.iter().map(|l| Layer::new(l.thickness * k, l.eps_r)).collect();
            let scaled = solve_coaxial_stack_uncharged(
                &scaled_layers,
                Parameter::assumed(r0 * k, unit::LENGTH),
                v,
            )
            .unwrap();
            prop_assert!(rel_err(base.capacitance_per_length, scaled.capacitance_per_length) <= 1e-12);
            for (a, b) in base.shell_boundary_field.iter().zip(&scaled.shell_boundary_field) {
                prop_assert!(rel_err(a.inner / k, b.inner) <= 1e-12);
                prop_assert!(rel_err(a.outer / k, b.outer) <= 1e-12);
            }
            for (&a, &b) in base.voltage_drop.iter().zip(&scaled.voltage_drop) {
                prop_assert!((a - b).abs() <= 1e-12 * v.abs().max(1e-12));
            }
        }
    }

    fn r_param(r: f64) -> Parameter {
        Parameter::assumed(r, unit::LENGTH)
    }

    #[test]
    fn coaxial_single_shell_matches_textbook_cylinder() {
        let r_in = 5.0e-9;
        let d = 15.0e-9;
        let r_out = r_in + d;
        let eps_r = 3.9;
        let v = 2.0;

        let sol = solve_coaxial_stack_uncharged(&[Layer::new(d, eps_r)], r_param(r_in), v).unwrap();
        let ln_ratio = (r_out / r_in).ln();
        let c_ref = TAU * EPS0 * eps_r / ln_ratio;
        let e_in_ref = v / (r_in * ln_ratio);
        let e_out_ref = v / (r_out * ln_ratio);

        assert!(rel_err(sol.capacitance_per_length, c_ref) < 1e-14);
        assert!(rel_err(sol.shell_boundary_field[0].inner, e_in_ref) < 1e-14);
        assert!(rel_err(sol.shell_boundary_field[0].outer, e_out_ref) < 1e-14);
        assert!(sol.interface_field.is_empty());
        assert_eq!(sol.voltage_drop.len(), 1);
        assert!(rel_err(sol.voltage_drop[0], v) < 1e-14);
        assert_eq!(sol.boundary_potential[0], v);
        assert_eq!(sol.boundary_potential[1], 0.0);
        // Same permittivity: inner/outer field ratio equals r_outer / r_inner.
        assert!(
            rel_err(
                sol.shell_boundary_field[0].inner / sol.shell_boundary_field[0].outer,
                r_out / r_in
            ) < 1e-14
        );
    }

    #[test]
    fn coaxial_multilayer_matches_closed_form_and_conservation() {
        assert_eq!(Geometry::default(), Geometry::Planar);

        let layers = five_layer();
        let r0 = 10.0e-9;
        let v = 2.3;
        let geom = Geometry::coaxial_cylindrical(r_param(r0));
        let wrapped = solve_stack_uncharged_with_geometry(&layers, geom, v).unwrap();
        assert_eq!(wrapped.geometry(), geom);
        assert!(wrapped.as_planar().is_none());
        let sol = wrapped.as_coaxial().unwrap();

        // Independent closed-form reference from r_{j+1} / r_j ratios.
        let mut radii = vec![r0];
        for l in &layers {
            radii.push(radii.last().unwrap() + l.thickness);
        }
        let s_ref: f64 = layers
            .iter()
            .enumerate()
            .map(|(j, l)| (radii[j + 1] / radii[j]).ln() / l.eps_r)
            .sum();
        let c_ref = TAU * EPS0 / s_ref;
        let flux_const = v / s_ref;

        assert!(
            rel_err(sol.capacitance_per_length, c_ref) < 1e-13,
            "C/L rel_err = {}",
            rel_err(sol.capacitance_per_length, c_ref)
        );

        let mut expected_phi = v;
        for (j, l) in layers.iter().enumerate() {
            let e_in_ref = v / (l.eps_r * radii[j] * s_ref);
            let e_out_ref = v / (l.eps_r * radii[j + 1] * s_ref);
            let dv_ref = v * ((radii[j + 1] / radii[j]).ln() / l.eps_r) / s_ref;

            assert!(
                rel_err(sol.shell_boundary_field[j].inner, e_in_ref) < 1e-13,
                "shell {j} inner field"
            );
            assert!(
                rel_err(sol.shell_boundary_field[j].outer, e_out_ref) < 1e-13,
                "shell {j} outer field"
            );
            assert!(
                rel_err(sol.voltage_drop[j], dv_ref) < 1e-13,
                "shell {j} voltage_drop"
            );
            assert_eq!(
                sol.field_in_shell(j, 0.0).unwrap().to_bits(),
                sol.shell_boundary_field[j].inner.to_bits()
            );
            assert_eq!(
                sol.field_in_shell(j, l.thickness).unwrap().to_bits(),
                sol.shell_boundary_field[j].outer.to_bits()
            );
            assert_eq!(
                sol.field_at_radius_in_shell(j, sol.shell_radii[j])
                    .unwrap()
                    .to_bits(),
                sol.shell_boundary_field[j].inner.to_bits()
            );
            assert_eq!(
                sol.field_at_radius_in_shell(j, sol.shell_radii[j + 1])
                    .unwrap()
                    .to_bits(),
                sol.shell_boundary_field[j].outer.to_bits()
            );
            assert!(rel_err(sol.shell_radii[j], radii[j]) < 1e-15);
            assert!(rel_err(sol.shell_radii[j + 1], radii[j + 1]) < 1e-15);

            // Conservation of r * eps_j * E_j(r) at inner, midpoint, outer.
            for frac in [0.0, 0.25, 0.5, 0.75, 1.0] {
                let u = frac * l.thickness;
                let r = if frac == 1.0 {
                    sol.shell_radii[j + 1]
                } else {
                    sol.shell_radii[j] + u
                };
                let e = sol.field_in_shell(j, u).unwrap();
                assert!(
                    rel_err(r * l.eps_r * e, flux_const) < 1e-13,
                    "shell {j} frac {frac}: r*eps*E not conserved"
                );
                let phi_ref = expected_phi - v * ((r / radii[j]).ln() / l.eps_r) / s_ref;
                let phi_u = sol.potential_in_shell(j, u).unwrap();
                let phi_r = sol.potential_at_radius(r).unwrap();
                assert!(
                    (phi_u - phi_ref).abs() <= 1e-13 * v.abs(),
                    "shell {j} frac {frac}: potential_in_shell mismatch"
                );
                assert!(
                    (phi_r - phi_ref).abs() <= 1e-13 * v.abs(),
                    "shell {j} frac {frac}: potential_at_radius mismatch"
                );
            }

            // Sub-shell voltage drops telescope to the full shell drop.
            let mid = 0.4 * l.thickness;
            let dv_a = sol.sub_shell_voltage_drop(j, 0.0, mid).unwrap();
            let dv_b = sol.sub_shell_voltage_drop(j, mid, l.thickness).unwrap();
            assert!(rel_err(dv_a + dv_b, sol.voltage_drop[j]) < 1e-13);
            let phi_diff =
                sol.potential_in_shell(j, 0.0).unwrap() - sol.potential_in_shell(j, mid).unwrap();
            assert!(rel_err(dv_a, phi_diff) < 1e-13);

            expected_phi -= dv_ref;
        }

        // Across every internal interface: r * eps * E conservation and potential continuity.
        for k in 0..layers.len() - 1 {
            let r_if = sol.shell_radii[k + 1];
            let iface = sol.interface_field[k];
            assert_eq!(
                iface.below.to_bits(),
                sol.shell_boundary_field[k].outer.to_bits()
            );
            assert_eq!(
                iface.above.to_bits(),
                sol.shell_boundary_field[k + 1].inner.to_bits()
            );
            assert_eq!(
                sol.field_at_radius(r_if).unwrap().to_bits(),
                iface.above.to_bits()
            );
            assert!(rel_err(r_if * layers[k].eps_r * iface.below, flux_const) < 1e-13);
            assert!(rel_err(r_if * layers[k + 1].eps_r * iface.above, flux_const) < 1e-13);
            assert!(
                rel_err(
                    layers[k].eps_r * iface.below,
                    layers[k + 1].eps_r * iface.above
                ) < 1e-13
            );

            // Potential continuity across the interface from both shells and both limits.
            let phi_left = sol.potential_in_shell(k, layers[k].thickness).unwrap();
            let phi_right = sol.potential_in_shell(k + 1, 0.0).unwrap();
            assert_eq!(phi_left.to_bits(), phi_right.to_bits());
            assert_eq!(
                sol.potential_at_radius(r_if).unwrap().to_bits(),
                phi_left.to_bits()
            );
            let eps_r_step = 1e-15 * r_if;
            let phi_minus = sol.potential_at_radius(r_if - eps_r_step).unwrap();
            let phi_plus = sol.potential_at_radius(r_if + eps_r_step).unwrap();
            assert!((phi_minus - phi_left).abs() < 1e-12 * v.abs());
            assert!((phi_plus - phi_right).abs() < 1e-12 * v.abs());
        }

        assert_eq!(sol.potential_at_depth(0.0).unwrap(), v);
        assert_eq!(sol.potential_at_depth(sol.total_thickness()).unwrap(), 0.0);
        assert_eq!(sol.potential_at_radius(sol.r_inner).unwrap(), v);
        assert_eq!(sol.potential_at_radius(sol.r_outer).unwrap(), 0.0);
        assert!(rel_err(sol.voltage_drop.iter().sum::<f64>(), v) < 1e-13);
    }

    #[test]
    fn coaxial_signed_voltage_and_zero_bias() {
        let layers = five_layer();
        let r0 = r_param(8.0e-9);
        let v = 1.85;

        let pos = solve_coaxial_stack_uncharged(&layers, r0, v).unwrap();
        let neg = solve_coaxial_stack_uncharged(&layers, r0, -v).unwrap();
        let zero = solve_coaxial_stack_uncharged(&layers, r0, 0.0).unwrap();

        // Capacitance per unit length is strictly positive and bias-independent.
        assert!(pos.capacitance_per_length > 0.0);
        assert_eq!(
            pos.capacitance_per_length.to_bits(),
            neg.capacitance_per_length.to_bits()
        );
        assert_eq!(
            pos.capacitance_per_length.to_bits(),
            zero.capacitance_per_length.to_bits()
        );

        // Positive bias: strictly decreasing potential, positive drops and outward fields.
        assert_eq!(pos.boundary_potential[0], v);
        assert_eq!(*pos.boundary_potential.last().unwrap(), 0.0);
        for w in pos.boundary_potential.windows(2) {
            assert!(w[0] > w[1]);
        }
        for &dv in &pos.voltage_drop {
            assert!(dv > 0.0);
        }
        for f in &pos.shell_boundary_field {
            assert!(f.inner > 0.0 && f.outer > 0.0 && f.inner > f.outer);
        }

        // Negative bias: exact negation of all signed quantities; outer electrode stays at +0.0.
        assert_eq!(neg.boundary_potential[0], -v);
        assert_eq!(
            neg.boundary_potential.last().unwrap().to_bits(),
            0.0_f64.to_bits()
        );
        for (&p, &n) in pos.boundary_potential[..layers.len()]
            .iter()
            .zip(&neg.boundary_potential[..layers.len()])
        {
            assert_eq!(n.to_bits(), (-p).to_bits());
        }
        for (&p, &n) in pos.voltage_drop.iter().zip(&neg.voltage_drop) {
            assert_eq!(n.to_bits(), (-p).to_bits());
        }
        for (p, n) in pos
            .shell_boundary_field
            .iter()
            .zip(&neg.shell_boundary_field)
        {
            assert_eq!(n.inner.to_bits(), (-p.inner).to_bits());
            assert_eq!(n.outer.to_bits(), (-p.outer).to_bits());
        }
        for (j, l) in layers.iter().enumerate() {
            let u = 0.35 * l.thickness;
            assert_eq!(
                neg.field_in_shell(j, u).unwrap().to_bits(),
                (-pos.field_in_shell(j, u).unwrap()).to_bits()
            );
            assert_eq!(
                neg.potential_in_shell(j, u).unwrap().to_bits(),
                (-pos.potential_in_shell(j, u).unwrap()).to_bits()
            );
        }

        // Zero bias: zero potential, drops and fields everywhere.
        for &phi in &zero.boundary_potential {
            assert_eq!(phi, 0.0);
        }
        for &dv in &zero.voltage_drop {
            assert_eq!(dv, 0.0);
        }
        for f in &zero.shell_boundary_field {
            assert_eq!(f.inner, 0.0);
            assert_eq!(f.outer, 0.0);
        }
        for (j, l) in layers.iter().enumerate() {
            let u = 0.5 * l.thickness;
            assert_eq!(zero.field_in_shell(j, u).unwrap(), 0.0);
            assert_eq!(zero.potential_in_shell(j, u).unwrap(), 0.0);
            assert_eq!(zero.sub_shell_voltage_drop(j, 0.0, u).unwrap(), 0.0);
        }
    }

    #[test]
    fn coaxial_slab_drop_and_volume_ratio_between_two_depths() {
        let layers = five_layer();
        let r0 = 10.0e-9;
        let v = 2.3;
        let sol = solve_coaxial_stack_uncharged(&layers, r_param(r0), v).unwrap();
        let total = sol.total_thickness();
        // Independent closed form: `int E dr` over the shells the slab spans.
        let mut radii = vec![r0];
        for l in &layers {
            radii.push(radii.last().unwrap() + l.thickness);
        }
        let s: f64 = layers
            .iter()
            .enumerate()
            .map(|(j, l)| (radii[j + 1] / radii[j]).ln() / l.eps_r)
            .sum();
        let drop_ref = |a: f64, b: f64| {
            let mut d = 0.0;
            for (j, l) in layers.iter().enumerate() {
                let (lo, hi) = ((r0 + a).max(radii[j]), (r0 + b).min(radii[j + 1]));
                if hi > lo {
                    d += v * (hi / lo).ln() / l.eps_r / s;
                }
            }
            d
        };
        // Forty slabs that tile the stack, several across interfaces: each
        // is the closed form and together they carry the whole voltage.
        let n = 40;
        let mut sum = 0.0;
        for k in 0..n {
            let a = total * f64::from(k) / f64::from(n);
            let b = if k + 1 == n {
                total
            } else {
                total * f64::from(k + 1) / f64::from(n)
            };
            let d = sol.voltage_drop_between(a, b).unwrap();
            assert!(rel_err(d, drop_ref(a, b)) < 1e-12, "{k}: {d}");
            sum += d;
        }
        assert!(rel_err(sum, v) < 1e-12);
        for (a, b) in [(0.0, total), (1e-9, 3e-9), (0.0, 0.5e-9), (6.9e-9, 7.1e-9)] {
            let d = sol.voltage_drop_between(a, b).unwrap();
            assert!(rel_err(d, drop_ref(a, b)) < 1e-12, "({a}, {b}): {d}");
        }
        assert_eq!(sol.voltage_drop_between(2e-9, 2e-9), Some(0.0));
        for (a, b) in [
            (-1e-9, 1e-9),
            (0.0, total * 1.01),
            (3e-9, 2e-9),
            (total, 0.0),
        ] {
            assert_eq!(sol.voltage_drop_between(a, b), None, "({a}, {b})");
            assert_eq!(sol.volume_ratio_between(a, b), None, "({a}, {b})");
        }
        assert_eq!(sol.voltage_drop_between(f64::NAN, 1.0), None);
        assert_eq!(sol.volume_ratio_between(0.0, f64::INFINITY), None);
        // The volume ratio is `(r_a + r_b) / (2 r_inner)`: the cylindrical
        // volume `A (r_b^2 - r_a^2) / (2 r_inner)` of a slab of reference
        // face area `A` over the planar `A (r_b - r_a)`, and 1 at the inner
        // electrode.
        for (a, b) in [(0.0, 1e-9), (0.0, total), (2e-9, 5e-9), (total, total)] {
            let w = sol.volume_ratio_between(a, b).unwrap();
            let cylinder = ((r0 + b).powi(2) - (r0 + a).powi(2)) / (2.0 * r0);
            assert!(rel_err((b - a) * w, cylinder) < 1e-14, "({a}, {b})");
            assert!(rel_err(w, 1.0 + (a + b) / (2.0 * r0)) < 1e-15);
        }
        assert_eq!(sol.volume_ratio_between(0.0, 0.0), Some(1.0));
        // A thin stack far from the axis keeps the first-order term.
        let far =
            solve_coaxial_stack_uncharged(&[Layer::new(1.0e-9, 3.9)], r_param(1.0e3), v).unwrap();
        let w = far.volume_ratio_between(0.0, 1.0e-9).unwrap();
        assert!(
            (w - 1.0 - 5.0e-13).abs() <= f64::EPSILON,
            "{w:e}: {}",
            w - 1.0
        );
    }

    #[test]
    fn coaxial_large_radius_sweep_converges_to_planar_at_first_order() {
        let layers = five_layer();
        let v = 2.0;
        let planar = solve_stack_uncharged(&layers, v).unwrap();
        let total_d: f64 = layers.iter().map(|l| l.thickness).sum();

        let ratios = [10.0, 1e2, 1e3, 1e4, 1e5, 1e6];
        let mut prev_max_field_err = None;
        for ratio in ratios {
            let r_inner = ratio * total_d;
            let sol = solve_coaxial_stack_uncharged(&layers, r_param(r_inner), v).unwrap();
            let eps_geom = total_d / r_inner;

            let mut max_field_err = 0.0_f64;
            for (j, &e_planar) in planar.field.iter().enumerate() {
                let err_in = rel_err(sol.shell_boundary_field[j].inner, e_planar);
                let err_out = rel_err(sol.shell_boundary_field[j].outer, e_planar);
                max_field_err = max_field_err.max(err_in).max(err_out);
            }
            assert!(
                max_field_err <= 2.0 * eps_geom,
                "ratio {ratio}: max field rel_err {max_field_err} exceeded 2*(D/r_inner) = {}",
                2.0 * eps_geom
            );
            if let Some(prev) = prev_max_field_err {
                let shrink = prev / max_field_err;
                assert!(
                    (9.0..=11.0).contains(&shrink),
                    "ratio {ratio}: expected O(D/r_inner) 10x shrink per decade, got {shrink}"
                );
            }
            prev_max_field_err = Some(max_field_err);

            // (C/L) / (2 pi r_inner) -> C/A with O(D / r_inner) difference.
            let c_area_equiv = sol.capacitance_per_length / (TAU * r_inner);
            assert!(
                rel_err(c_area_equiv, planar.capacitance_per_area) <= 2.0 * eps_geom,
                "ratio {ratio}: capacitance convergence failed"
            );

            // Potential profile converges to planar piecewise-linear potential.
            let mut planar_phi = v;
            for (j, l) in layers.iter().enumerate() {
                let mid = 0.5 * l.thickness;
                let phi_p = planar_phi - 0.5 * planar.voltage_drop[j];
                let phi_c = sol.potential_in_shell(j, mid).unwrap();
                assert!(
                    (phi_c - phi_p).abs() <= 2.0 * eps_geom * v,
                    "ratio {ratio} shell {j}: potential convergence failed"
                );
                planar_phi -= planar.voltage_drop[j];
            }
        }
    }

    #[test]
    fn coaxial_thin_shell_logarithm_is_stable_at_extreme_radius() {
        let layers = five_layer();
        let v = 3.1;
        let planar = solve_stack_uncharged(&layers, v).unwrap();

        // At r_inner >= 1e9 m with nm shells, d_j / r_j <= 1e-18 so naive
        // ln((r_j + d_j) / r_j) evaluates to ln(1.0) == 0.0 and divides by zero.
        for r_inner in [1.0e6, 1.0e9, 1.0e12] {
            let sol = solve_coaxial_stack_uncharged(&layers, r_param(r_inner), v).unwrap();
            let c_area_equiv = sol.capacitance_per_length / (TAU * r_inner);
            assert!(
                rel_err(c_area_equiv, planar.capacitance_per_area) < 1e-13,
                "r_inner={r_inner}: C/L unstable"
            );
            let mut planar_phi = v;
            for (j, l) in layers.iter().enumerate() {
                assert!(rel_err(sol.shell_boundary_field[j].inner, planar.field[j]) < 1e-13);
                assert!(rel_err(sol.shell_boundary_field[j].outer, planar.field[j]) < 1e-13);
                assert!(rel_err(sol.voltage_drop[j], planar.voltage_drop[j]) < 1e-13);

                let u1 = 0.25 * l.thickness;
                let u2 = 0.75 * l.thickness;
                let phi_mid_p = planar_phi - 0.5 * planar.voltage_drop[j];
                let phi_mid_c = sol.potential_in_shell(j, 0.5 * l.thickness).unwrap();
                assert!((phi_mid_c - phi_mid_p).abs() <= 1e-13 * v);
                let sub_drop = sol.sub_shell_voltage_drop(j, u1, u2).unwrap();
                assert!(rel_err(sub_drop, 0.5 * planar.voltage_drop[j]) < 1e-13);
                planar_phi -= planar.voltage_drop[j];
            }
            let mid_depth = 0.5 * sol.total_thickness();
            assert!(sol.potential_at_depth(mid_depth).unwrap().is_finite());
        }
    }

    #[test]
    fn coaxial_radius_potential_matches_depth_in_a_thin_shell() {
        let r_inner = 1.0e6_f64;
        let thickness = 1.0e-9;
        let sol =
            solve_coaxial_stack_uncharged(&[Layer::new(thickness, 4.0)], r_param(r_inner), 1.0)
                .unwrap();
        let radius = f64::from_bits(r_inner.to_bits() + 4);
        assert!(sol.r_inner < radius && radius < sol.r_outer);
        let depth = radius - r_inner;

        let expected = ((thickness - depth) / radius).ln_1p() / (thickness / r_inner).ln_1p();
        let potential = sol.potential_at_radius(radius).unwrap();
        assert!(
            rel_err(potential, expected) < 1e-13,
            "{potential} vs {expected}"
        );
        assert_eq!(
            potential.to_bits(),
            sol.potential_at_depth(depth).unwrap().to_bits()
        );
    }

    #[test]
    fn coaxial_radius_field_uses_first_shell_at_a_coincident_inner_boundary() {
        let layers = [Layer::new(1.0e-9, 4.0), Layer::new(1.0e-6, 40.0)];
        let sol = solve_coaxial_stack_uncharged(&layers, r_param(1.0e9), 1.0).unwrap();
        assert_eq!(sol.shell_radii[1].to_bits(), sol.r_inner.to_bits());
        assert!(sol.r_outer > sol.r_inner);

        let field = sol.field_at_radius(sol.r_inner).unwrap();
        assert_eq!(field.to_bits(), sol.shell_boundary_field[0].inner.to_bits());
        assert_eq!(field.to_bits(), sol.field_at_depth(0.0).unwrap().to_bits());
    }

    #[test]
    fn coaxial_invalid_inputs_and_sheet_charge_rejected() {
        let ok = Layer::new(1.0e-9, 4.0);
        let r_ok = r_param(10.0e-9);

        assert_eq!(
            solve_coaxial_stack_uncharged(&[], r_ok, 1.0),
            Err(FieldError::EmptyStack)
        );
        assert!(matches!(
            solve_coaxial_stack_uncharged(&[Layer::new(0.0, 4.0)], r_ok, 1.0),
            Err(FieldError::InvalidThickness { layer: 0, .. })
        ));
        assert!(matches!(
            solve_coaxial_stack_uncharged(&[Layer::new(1.0e-9, -1.0)], r_ok, 1.0),
            Err(FieldError::InvalidPermittivity { layer: 0, .. })
        ));
        assert!(matches!(
            solve_coaxial_stack_uncharged(&[ok], r_ok, f64::INFINITY),
            Err(FieldError::InvalidVoltage(_))
        ));

        // Wrong unit on r_inner.
        assert_eq!(
            solve_coaxial_stack_uncharged(&[ok], Parameter::assumed(10.0, "nm"), 1.0),
            Err(FieldError::WrongUnit(UnitMismatch {
                name: "r_inner",
                expected: "m",
                found: "nm",
            }))
        );
        // Zero and negative r_inner.
        for bad_r in [0.0, -1.0e-9] {
            assert_eq!(
                solve_coaxial_stack_uncharged(&[ok], r_param(bad_r), 1.0),
                Err(FieldError::InvalidInnerRadius(bad_r))
            );
        }

        // Nonzero sheet charge is refused for coaxial cylindrical geometry,
        // while explicit zero sheet charge matches uncharged.
        let geom = Geometry::coaxial_cylindrical(r_ok);
        assert_eq!(
            solve_stack_with_geometry(&[ok, ok], geom, 1.0, &[1.0e-3]),
            Err(FieldError::UnsupportedSheetCharge)
        );
        assert_eq!(
            solve_stack_with_geometry(&[ok, ok], geom, 1.0, &[-1.0e-3]),
            Err(FieldError::UnsupportedSheetCharge)
        );
        assert_eq!(
            solve_stack_with_geometry(&[ok, ok], geom, 1.0, &[0.0]),
            solve_stack_with_geometry(&[ok, ok], geom, 1.0, &[])
        );
        assert!(matches!(
            solve_stack_with_geometry(&[ok, ok], geom, 1.0, &[0.0, 0.0]),
            Err(FieldError::SheetChargeCount {
                layers: 2,
                charges: 2
            })
        ));
        assert!(matches!(
            solve_stack_with_geometry(&[ok, ok], geom, 1.0, &[f64::NAN]),
            Err(FieldError::InvalidSheetCharge { interface: 0, .. })
        ));

        // Planar geometry through the unified dispatcher matches solve_stack.
        assert_eq!(
            solve_stack_with_geometry(&[ok, ok], Geometry::Planar, 1.0, &[1.0e-3]).unwrap(),
            GeometrySolution::Planar(solve_stack(&[ok, ok], 1.0, &[1.0e-3]).unwrap())
        );

        // Out-of-bounds queries return None.
        let sol = solve_coaxial_stack_uncharged(&two_layer(), r_ok, 1.0).unwrap();
        assert_eq!(sol.potential_at_radius(sol.r_inner * 0.99), None);
        assert_eq!(sol.potential_at_radius(sol.r_outer * 1.01), None);
        assert_eq!(sol.potential_at_radius(f64::NAN), None);
        assert_eq!(sol.field_at_radius(sol.r_inner * 0.99), None);
        assert_eq!(sol.field_at_radius(sol.r_outer * 1.01), None);
        assert_eq!(sol.field_at_radius_in_shell(0, sol.r_outer), None);
        assert_eq!(sol.field_at_radius_in_shell(2, sol.r_inner), None);
        assert_eq!(sol.potential_in_shell(0, -1.0e-12), None);
        assert_eq!(sol.potential_in_shell(0, 1.0), None);
        assert_eq!(sol.potential_in_shell(2, 0.0), None);
        assert_eq!(sol.field_in_shell(0, f64::NAN), None);
        assert_eq!(sol.potential_at_depth(-1.0e-12), None);
        assert_eq!(sol.potential_at_depth(sol.total_thickness() * 1.1), None);
        assert_eq!(sol.field_at_depth(-1.0e-12), None);
        assert_eq!(sol.sub_shell_voltage_drop(0, 2.0e-9, 1.0e-9), None);
        assert_eq!(sol.sub_shell_voltage_drop(0, 0.0, 0.0), Some(0.0));
    }

    #[test]
    fn coaxial_radial_outputs_are_bit_identical_across_threads() {
        let layers = five_layer();
        let cases: Vec<(f64, f64)> = [5.0e-9, 10.0e-9, 50.0e-9, 1.0e-6, 1.0e-3, 1.0]
            .into_iter()
            .flat_map(|r| [-2.5, 0.0, 1.7, 4.2].into_iter().map(move |v| (r, v)))
            .collect();
        let eval = |&(r_inner, v): &(f64, f64)| -> Vec<f64> {
            let sol = solve_coaxial_stack_uncharged(&layers, r_param(r_inner), v).unwrap();
            let mut out = Vec::new();
            out.push(sol.capacitance_per_length);
            out.extend_from_slice(&sol.voltage_drop);
            out.extend_from_slice(&sol.boundary_potential);
            for f in &sol.shell_boundary_field {
                out.push(f.inner);
                out.push(f.outer);
            }
            for f in &sol.interface_field {
                out.push(f.below);
                out.push(f.above);
            }
            for (j, l) in layers.iter().enumerate() {
                let mid = 0.5 * l.thickness;
                out.push(sol.field_in_shell(j, mid).unwrap());
                out.push(sol.potential_in_shell(j, mid).unwrap());
                out.push(sol.sub_shell_voltage_drop(j, 0.0, mid).unwrap());
            }
            out
        };
        let out = assert_f64_bits_identical_across_threads(|| {
            #[cfg(feature = "parallel")]
            let per_case: Vec<Vec<f64>> = {
                use rayon::prelude::*;
                cases.par_iter().map(eval).collect()
            };
            #[cfg(not(feature = "parallel"))]
            let per_case: Vec<Vec<f64>> = cases.iter().map(eval).collect();
            per_case.into_iter().flatten().collect()
        });
        assert!(!out.is_empty());
    }
}

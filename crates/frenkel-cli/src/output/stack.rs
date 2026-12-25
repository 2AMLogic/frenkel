//! Report types for the `[stack]` and `[stack_mc]` run sections.

use serde::Serialize;

/// Field on both sides of one interface (V/m).
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct InterfaceField {
    /// In the layer on the inner / `V`-electrode side.
    pub below: f64,
    /// In the layer on the outer / grounded-electrode side.
    pub above: f64,
}

/// One-sided radial field at the inner and outer faces of a cylindrical shell
/// (V/m).
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct ShellBoundaryField {
    /// Radial field on the inner face of the shell (`r_j^+`).
    pub inner: f64,
    /// Radial field on the outer face of the shell (`r_{j+1}^-`).
    pub outer: f64,
}

/// Summary of the 1-D stack solve (`frenkel::fields::StackSolution` or
/// `frenkel::fields::CoaxialStackSolution`).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct StackSummary {
    /// Coordinate geometry when non-planar (`"coaxial_cylindrical"`). Omitted
    /// for planar stacks so planar JSON output is unchanged.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub geometry: Option<String>,
    /// Inner electrode radius (m), present for coaxial cylindrical geometry.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub r_inner: Option<f64>,
    /// Applied signed voltage (V).
    pub voltage: f64,
    /// Shell boundary radii `[r_0, ..., r_n]` (m), present for coaxial
    /// cylindrical geometry.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub shell_radii: Option<Vec<f64>>,
    /// Signed potential `[phi(r_0), ..., phi(r_n)]` at each shell boundary
    /// (V), present for coaxial cylindrical geometry.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub boundary_potential: Option<Vec<f64>>,
    /// Uniform field in each layer (V/m), in layer order; planar geometry
    /// only.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub field: Vec<f64>,
    /// Potential drop across each layer or shell (V).
    pub voltage_drop: Vec<f64>,
    /// One-sided radial boundary fields `{ inner, outer }` of each shell
    /// (V/m), present for coaxial cylindrical geometry.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub shell_boundary_field: Option<Vec<ShellBoundaryField>>,
    /// Field on both sides of each internal interface (V/m).
    pub interface_field: Vec<InterfaceField>,
    /// Capacitance per unit area (F/m^2), present for planar geometry.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub capacitance_per_area: Option<f64>,
    /// Capacitance per unit axial length (F/m), present for coaxial
    /// cylindrical geometry.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub capacitance_per_length: Option<f64>,
}

/// Summary of the layered-stack Monte Carlo (`frenkel::stack`).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct StackMcSummary {
    /// The input name of the law (`rate_law.law`).
    pub law: String,
    /// Coordinate geometry when non-planar (`"coaxial_cylindrical"`).
    /// Omitted for planar runs so planar JSON output is unchanged.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub geometry: Option<String>,
    /// Inner electrode radius (m), present for coaxial cylindrical geometry.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub r_inner: Option<f64>,
    /// Applied voltage (V).
    pub voltage: f64,
    /// The field of each layer (V/m), in layer order
    /// (`Stack::layer_fields`): uniform in a planar stack, the signed mean
    /// over the radial path of a shell in a coaxial one, where the cells
    /// read their sub-slab's local field.
    pub layer_field: Vec<f64>,
    /// The integration path the library chose for each layer. Omitted
    /// for populations, which do not expose their per-sample paths.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub paths: Vec<String>,
    /// Seed.
    pub seed: u64,
    /// Index of the first sample.
    pub first_sample: u32,
    /// Number of samples.
    pub samples: u64,
    /// Neighbour rule (`face`, `face_edge`, `face_edge_corner`).
    pub neighbour_rule: String,
    /// Lattice cells `[nx, ny, nz]` of each layer.
    pub cells: Vec<[u32; 3]>,
    /// Samples in which some layer broke down before the end time.
    pub broken_down: u64,
    /// How many samples each layer broke down first in, in layer order.
    /// Sums to `broken_down`.
    pub failing_layer_counts: Vec<u64>,
    /// `failing_layer_counts[i] / samples`, in layer order. Censored
    /// samples are in the denominator, so it sums to `broken_down /
    /// samples`.
    pub failing_layer_fractions: Vec<f64>,
    /// `failing_layer_counts[i] / broken_down`, in layer order. Sums to 1,
    /// or is 0 for every layer when `broken_down` is 0.
    pub failing_layer_fractions_of_broken_down: Vec<f64>,
    /// The input name of the rate law each layer used: its own
    /// `rate_law.law`, else the top-level one.
    pub layer_laws: Vec<String>,
    /// False when the law's `lambda_ref` is `assumed` (see
    /// [`IntegratorSummary::time_calibrated`](super::IntegratorSummary::time_calibrated)).
    pub time_calibrated: bool,
    /// Every quantity found outside the law's validated range in any layer
    /// of any sample, once each, in the order found.
    pub out_of_range: Vec<String>,
    /// Present when `[stack_mc.conduction]` is given: what the one
    /// conduction solve delivered. Scalar leaves only, so a sweep's table
    /// has a column for each.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub conduction: Option<StackConductionSummary>,
}

/// Whether a mechanism's energy window was pinned by the input or found by
/// the adaptive integrator (issue #584): a pinned run and an adaptive run
/// can land on the same [`StackMechanismWindow::window_kt_used`], and the
/// report states which happened.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum WindowProvenance {
    /// A `window_kt` was given on the mechanism in the input; the window
    /// top is exactly that value.
    Given,
    /// No `window_kt` was given; the window extended until the part above
    /// it was shown negligible.
    Adaptive,
}

/// One `direct_tunnelling` mechanism's energy-window report (issue #521).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct StackMechanismWindow {
    /// Window top the mechanism integrated to, in `k_B T` above the cathode
    /// Fermi level.
    pub window_kt_used: f64,
    /// `true` when the part of the energy integral above the window was not
    /// shown negligible: the reported current is a lower bound, not a
    /// result.
    pub truncated: bool,
    /// Whether [`Self::window_kt_used`] was pinned by a `window_kt` in the
    /// input or found adaptively (issue #584).
    pub provenance: WindowProvenance,
}

/// What the conduction solve of `[stack_mc.conduction]` gave the laws, at
/// the signed `stack_mc.voltage`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct StackConductionSummary {
    /// Current density of the intact columns (A/m^2, non-negative).
    pub current_density: f64,
    /// Carrier flux injected at the cathode (1/(m^2 s)).
    pub injected_flux: f64,
    /// The layer fields are those of the conduction profile and include the
    /// built-in field of unequal electrodes (always true here; stated so a
    /// reader need not look it up).
    pub fields_include_builtin_field: bool,
    /// Median breakdown time (s) of the samples that broke down, the entry
    /// `n / 2` of the sorted times; absent when none did.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub median_t_bd: Option<f64>,
    /// The layer that failed first in most samples (the lowest index on a
    /// tie); absent when no sample broke down.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub failing_layer: Option<usize>,
    /// Per layer, as `layer_0`, `layer_1`, ... (a map, so each value is one
    /// column of a sweep's table).
    pub layers: std::collections::BTreeMap<String, StackLayerConduction>,
    /// Per `direct_tunnelling` mechanism, as `mechanism_0`, `mechanism_1`,
    /// ... in `[stack_mc.conduction].mechanisms` order (a map, so each value
    /// is one column of a sweep's table): the energy window the mechanism
    /// integrated over and whether the current it reported is a truncated
    /// lower bound (issue #521). Absent when no mechanism is
    /// `direct_tunnelling`.
    #[serde(skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub mechanism_windows: std::collections::BTreeMap<String, StackMechanismWindow>,
    /// Physics the run does not include, by name, derived from the models
    /// the run used. A model the run used is never listed; the yield above
    /// 3.5 eV is one of them, reported per layer in the yield branch fields.
    pub not_in_effect: Vec<String>,
}

/// One layer's share of the conduction solve.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct StackLayerConduction {
    /// Signed layer field (V/m), averaged over a graded or coaxial layer.
    pub field: f64,
    /// Energy the carriers deliver at the layer's anode-side interface (J).
    pub energy: f64,
    /// Rate per vacant cell (1/s), averaged over coaxial cells with the
    /// cylindrical hazard weight applied to each cell's rate.
    pub rate: f64,
    /// The single yield branch used in the layer, when the law reports one.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub yield_branch: Option<String>,
    /// The branches used when the layer spans multiple yield branches.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub yield_branches: Vec<String>,
    /// Number of drive quantities outside the law's validated range in at
    /// least one cell.
    pub out_of_range_count: usize,
    /// The first offending cell drive value for each quantity, as text.
    pub out_of_range: Vec<String>,
}

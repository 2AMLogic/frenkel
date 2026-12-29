//! The `recovery` block of `summary.json` (#887): `frenkel::recovery`, in SI
//! units.

use serde::Serialize;

/// What the `duty_identity` values are.
pub const DUTY_IDENTITY: &str =
    "duty identity: the same model with recovery ON, at the constant on field (duty 1), same \
     seed and samples, with each breakdown time divided by the duty. It is not a run with \
     recovery switched off.";

/// One quantile of the breakdown time. A key is absent when its quantile
/// falls among samples that never percolate.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct RecoveryQuantile {
    /// Probability level, in [0, 1].
    pub p: f64,
    /// Breakdown time under the input's wave (s).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub t_bd: Option<f64>,
    /// Duty-identity breakdown time (s), see [`DUTY_IDENTITY`].
    #[serde(skip_serializing_if = "Option::is_none")]
    pub duty_identity_t_bd: Option<f64>,
    /// `t_bd / duty_identity_t_bd`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ratio_to_duty_identity: Option<f64>,
}

/// Summary of a `[recovery]` run.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct RecoverySummary {
    /// Seed.
    pub seed: u64,
    /// Index of the first sample.
    pub first_sample: u32,
    /// Number of samples.
    pub samples: u64,
    /// Neighbour rule (`face`, `face_edge`, `face_edge_corner`).
    pub neighbour_rule: String,
    /// Lattice cells `[nx, ny, nz]`.
    pub cells: [u32; 3],
    /// Period of the wave (s).
    pub period: f64,
    /// Fraction of the period spent on.
    pub duty: f64,
    /// `literal` or `magnitude`: the reading of a reversed field.
    pub reversed_field: String,
    /// Always `assumed`: the source paper does not treat a reversed field.
    pub reversed_field_source: String,
    /// [`DUTY_IDENTITY`].
    pub reference: String,
    /// Samples that percolate under the input's wave.
    pub percolated: u64,
    /// Samples that never percolate under the input's wave (`t_BD = inf`,
    /// `censored = true` in `samples.csv`). They count in the quantiles as
    /// infinite times.
    pub never_percolated: u64,
    /// The same for the duty-identity reference.
    pub duty_identity_never_percolated: u64,
    /// One entry per level of
    /// [`T_BD_QUANTILE_LEVELS`](super::T_BD_QUANTILE_LEVELS), type 7.
    pub quantiles: Vec<RecoveryQuantile>,
}

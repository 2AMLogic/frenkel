//! The JSON summary and the CSV table written by `frenkel-cli run`.
//!
//! Floats are written shortest-round-trip (serde_json's `ryu` formatting in
//! the JSON, `{:e}` in the CSV), never with fixed precision, so reading a
//! value back gives the same bits.
//!
//! The CSV's one non-finite value is `t_BD = inf` on a `censored = true` row:
//! a sample that never breaks down under an open-ended stress. Every number
//! in the JSON is finite; it has no per-sample `t_BD`, and its only `null`s
//! are an absent `uncertainty` and an unbounded upper bound in `mixture`.

use std::borrow::Cow;
use std::collections::BTreeMap;
use std::fmt::Write as _;

use frenkel::parameter::{Parameter, Source};
use serde::Serialize;

use crate::input::CircuitSpotLaw;

mod capacitive;
pub mod mixture;
pub mod model_selection;
pub mod projection;
pub mod rating;
pub mod recovery;
mod stack;

pub use capacitive::{
    CapacitiveEnergy, CapacitiveLimit, CapacitiveSegment, CapacitiveState, CapacitiveSummary,
};
pub use stack::{
    InterfaceField, ShellBoundaryField, StackConductionSummary, StackLayerConduction,
    StackMcSummary, StackMechanismWindow, StackSummary, WindowProvenance,
};

/// Where a reported parameter came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Origin {
    /// The user's input file.
    User,
    /// A published source, named in `reference`.
    Citation,
    /// A published formula, named in `reference`.
    Formula,
    /// An unsourced library default or assumed model parameter.
    Assumed,
}

/// One parameter, with its unit, uncertainty and source.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ReportedParameter {
    /// Key in the input, e.g. `lattice.a0`.
    pub name: String,
    /// The value, in `unit`.
    pub value: f64,
    /// The SI unit.
    pub unit: String,
    /// The standard uncertainty, if known.
    pub uncertainty: Option<f64>,
    /// `user`, `citation`, `formula` or `assumed`.
    pub source: Origin,
    /// The citation key or formula pointer, for `citation` and `formula`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reference: Option<String>,
}

impl ReportedParameter {
    /// A value the user gave. The library `Parameter` carries `Assumed`
    /// internally (its source type has no user variant); the report says
    /// `user`.
    #[must_use]
    pub fn user(name: &str, p: &Parameter) -> Self {
        Self::from_parameter(name, p, Some(Origin::User))
    }

    /// A library default, keeping its own source.
    #[must_use]
    pub fn library(name: &str, p: &Parameter) -> Self {
        Self::from_parameter(name, p, None)
    }

    fn from_parameter(name: &str, p: &Parameter, user: Option<Origin>) -> Self {
        let (source, reference) = match (user, p.source()) {
            (Some(o), _) => (o, None),
            (None, Source::Citation(k)) => (Origin::Citation, Some(k.to_owned())),
            (None, Source::Formula(k)) => (Origin::Formula, Some(k.to_owned())),
            (None, Source::Assumed) => (Origin::Assumed, None),
        };
        Self {
            name: name.to_owned(),
            value: p.value(),
            unit: p.unit().to_owned(),
            uncertainty: p.uncertainty(),
            source,
            reference,
        }
    }
}

/// Summary of the percolation run.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct PercolationSummary {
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
    /// Mean defect count at breakdown.
    pub mean_defects: f64,
    /// Mean `N_BD` (m^-3).
    pub mean_n_bd: f64,
}

/// Summary of the `[circuit]` run: the spot at the stop of its growth.
///
/// `final_spot_resistance` is `V_spot / I_BD` at the stop
/// (`frenkel::compliance::final_spot`); the fields that describe the stop are
/// absent when growth has not stopped within the steps (the run is then
/// `stopped = false`, and no resistance is invented).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CircuitSummary {
    /// QPC contact law, when specified in `[circuit]`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub spot_law: Option<CircuitSpotLaw>,
    /// `voltage` (through `series_resistance`) or `compliance`.
    pub drive: String,
    /// Series resistance (ohm); 0 if none.
    pub series_resistance: f64,
    /// Compliance current (A), if the drive is a current limit.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub compliance_current: Option<f64>,
    /// `stable_soft`, `progressive` or `hard`.
    pub regime: String,
    /// Time for `I_BD` to reach `I_fail` inside `t_obs` (s), if it does.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub t_fail: Option<f64>,
    /// True if growth stopped within the steps.
    pub stopped: bool,
    /// Time of the stop (s).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub t_stop: Option<f64>,
    /// Spot conductance at the stop (S).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub final_spot_conductance: Option<f64>,
    /// Final spot resistance `V_spot / I_BD` (ohm).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub final_spot_resistance: Option<f64>,
    /// Spot current at the stop (A).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub final_spot_current: Option<f64>,
    /// Voltage across the spot at the stop (V).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub final_spot_voltage: Option<f64>,
    /// `qpc` or `ohmic`: the conduction branch at the stop.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub branch: Option<String>,
    /// Growth steps taken.
    pub steps: u64,
    /// True if a validity flag was set on any sample.
    pub out_of_range: bool,
    /// The ensemble statistics, present when `circuit.ensemble_samples` is
    /// given.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ensemble: Option<EnsembleSummary>,
}

/// Ensemble of seeded `[circuit]` spots (`frenkel::compliance::summarise`).
///
/// Member `i` grows its spot on the breakdown path of percolation sample `i`
/// of `seed`; that path is the only thing that differs between members, and
/// no measured spread is reproduced (`docs/literature/m5-compliance-trend.md`).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct EnsembleSummary {
    /// Seed of the percolation run that gives the paths.
    pub seed: u64,
    /// Members.
    pub runs: u64,
    /// Members whose growth stopped (they enter the quantiles).
    pub stopped: u64,
    /// Quantiles of the final spot resistance over the stopped members.
    pub quantiles: Vec<Quantile>,
    /// Fraction of members that are stable soft.
    pub fraction_stable_soft: f64,
    /// Fraction that are progressive.
    pub fraction_progressive: f64,
    /// Fraction that are hard.
    pub fraction_hard: f64,
    /// I-V read-out of the median member's final spot, if asked for.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub read_out: Option<ReadOut>,
}

/// One quantile of a resistance: the final spot's, or the closed loop's read.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Quantile {
    /// Probability level, in [0, 1].
    pub p: f64,
    /// Final spot resistance at that level (ohm).
    pub resistance: f64,
}

/// The probability levels `t_bd_quantiles` reports (#697): three decades
/// each side of the median, the range a Weibull plot of a breakdown sample
/// reads. A convention, not a parameter.
pub const T_BD_QUANTILE_LEVELS: [f64; 7] = [0.001, 0.01, 0.1, 0.5, 0.9, 0.99, 0.999];

/// One quantile of `t_BD` of the broken-down samples of an `[integrator]`
/// run with `table = "quantiles"` (#697).
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct TimeQuantile {
    /// Probability level, in [0, 1].
    pub p: f64,
    /// Time to breakdown at that level (s).
    pub t_bd: f64,
}

/// Streaming quantiles of `t_BD` (`integrator.t_bd_quantiles` in
/// `summary.json`, with `integrator.table = "quantiles"`), added to
/// `schema_version = 1` as an optional key (#697). The quantiles are of the
/// samples that broke down; a censored sample is not in them.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct TBdQuantilesSummary {
    /// The compactor capacity `k` of the sketch:
    /// `integrator.quantile_capacity`, or its default.
    pub capacity: usize,
    /// The realised bound `rank_error_bound` of the sketch
    /// (`frenkel::stats::streaming_quantile::StreamingQuantile`): its
    /// estimate of the rank of any value is within this many samples of
    /// the exact one.
    pub rank_error_bound: u64,
    /// The realised bound `quantile_rank_error_bound` of the sketch: the
    /// bound on the `quantiles` below, `rank_error_bound` plus the weight
    /// of the heaviest retained item less one, since turning a rank into a
    /// value costs that much more.
    pub quantile_rank_error_bound: u64,
    /// One entry per level of [`T_BD_QUANTILE_LEVELS`], ascending, each
    /// within `quantile_rank_error_bound` ranks of the exact quantile of
    /// the broken-down samples. Empty when no sample broke down.
    pub quantiles: Vec<TimeQuantile>,
}

/// Low-bias (read) and high-bias (re-stress) points of a final spot.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ReadOut {
    /// Index of the ensemble member the spot is taken from (the median).
    pub member: u64,
    /// The read bias.
    pub low: ReadOutPoint,
    /// The re-stress bias.
    pub high: ReadOutPoint,
}

/// M4's operating point of the final spot at one terminal voltage.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ReadOutPoint {
    /// Terminal voltage (V).
    pub voltage: f64,
    /// Terminal current (A).
    pub total_current: f64,
    /// Spot current (A).
    pub spot_current: f64,
    /// Voltage across the spot (V).
    pub spot_voltage: f64,
    /// `qpc` or `ohmic`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub branch: Option<String>,
}

/// A confidence interval.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Bounds {
    /// Lower bound.
    pub lower: f64,
    /// Upper bound.
    pub upper: f64,
}

/// Summary of a Weibull fit.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct WeibullSummary {
    /// `t_BD`, `Q_BD` or `N_BD`.
    pub quantity: String,
    /// Unit of `quantity` (and of `eta`).
    pub unit: String,
    /// `user` for the user's data, `percolation` for the run's `N_BD`,
    /// `gap` for the `t_BD` of a `[gap]` run.
    pub data_source: String,
    /// Samples, failures and censored included.
    pub n: usize,
    /// Uncensored samples.
    pub failures: usize,
    /// Shape (dimensionless).
    pub beta: f64,
    /// 95 % bounds on `beta`.
    pub beta_bounds_95: Bounds,
    /// Scale, in `unit`.
    pub eta: f64,
    /// 95 % bounds on `eta`.
    pub eta_bounds_95: Bounds,
    /// Log-likelihood at the maximum.
    pub log_likelihood: f64,
}

/// One regime warning of a [`LowTailSummary`].
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct WarningSummary {
    /// Stable code, e.g. `thin-oxide`.
    pub code: String,
    /// Human-readable message with its source.
    pub message: String,
}

/// Summary of the low-percentile failure probability of `[low_tail]`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct LowTailSummary {
    /// Time (s) the probability is at (`weibull-analytic` only).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub time: Option<f64>,
    /// `A2/A1` (`weibull-analytic` only).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub area_ratio: Option<f64>,
    /// `k`: the probability is of breakdown within this many defects
    /// (`multilevel-splitting` only).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub defects: Option<u32>,
    /// Independent replicates (`multilevel-splitting` only).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub roots: Option<u32>,
    /// Trajectories per level per replicate (`multilevel-splitting` only).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub particles: Option<u32>,
    /// Failure probability at `time` on that area, or within `defects`.
    pub probability: f64,
    /// 95 % interval on `probability`.
    pub interval_95: Bounds,
    /// Route: `weibull-analytic` or `multilevel-splitting`.
    pub method: String,
    /// Independent samples behind the estimate: the fit's `n`, or the size of
    /// the plain binomial sample with the same standard error.
    pub effective_samples: f64,
    /// `true` when `probability` is below `1/n` (`weibull-analytic`: it rests
    /// on the Weibull form alone) or when a splitting level kept too few
    /// survivors (the target lies beyond the support of the levels).
    pub extrapolated: bool,
    /// Warnings; empty when none apply.
    pub warnings: Vec<WarningSummary>,
    /// What is declared about the inputs and what was treated as exact
    /// (`weibull-analytic` only; additive under `schema_version = 1`, #406).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub uncertainty: Option<UncertaintySummary>,
}

/// One input of the extrapolation in an [`UncertaintySummary`].
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct UncertainInputSummary {
    /// `extension-slope`, `area-ratio` or `time`.
    pub name: String,
    /// `declared`, `exact` or `assumed-no-uncertainty`.
    pub status: String,
    /// `linear` or `log`: the scale of `sensitivity`.
    pub scale: String,
    /// `d ln F / d x` (linear) or `d ln F / d ln x` (log).
    pub sensitivity: f64,
    /// Contribution to `Var(ln F)`.
    pub variance: f64,
    /// Ratio that tests the first-order propagation (adequate when <= 0.2).
    pub curvature_ratio: f64,
}

/// The slope alternative that gives the smallest or largest `F`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct AlternativeBound {
    /// `F` with that slope.
    pub probability: f64,
    /// The slope.
    pub value: f64,
    /// Its citation key.
    pub source: String,
}

/// Range of `F` over the declared slope alternatives.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct AlternativesSummary {
    /// Smallest `F`.
    pub low: AlternativeBound,
    /// Largest `F`.
    pub high: AlternativeBound,
}

/// The uncertainty block of a [`LowTailSummary`] (#406). With nothing
/// declared it holds only `treated_exact` and `statement`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct UncertaintySummary {
    /// Inputs counted as exact: no uncertainty declared, or declared zero.
    pub treated_exact: Vec<String>,
    /// The same, as one sentence.
    pub statement: String,
    /// The inputs are taken as independent.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub independence: Option<String>,
    /// Anchor quantile of the extension.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub anchor_quantile: Option<f64>,
    /// 95 % interval from the sampling of the fit alone (equals
    /// `low_tail.interval_95`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sampling_interval_95: Option<Bounds>,
    /// 95 % interval from the declared parameter uncertainty alone.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub parameter_interval_95: Option<Bounds>,
    /// Sampling and parameter parts combined.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub combined_interval_95: Option<Bounds>,
    /// The input contributing most to the parameter interval.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dominant_input: Option<String>,
    /// Range of `F` over the declared slope alternatives.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub alternatives: Option<AlternativesSummary>,
    /// Sensitivity rows, one per input.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub inputs: Vec<UncertainInputSummary>,
    /// `false` when a curvature ratio exceeds 0.2: the first-order interval
    /// is then unreliable.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub first_order_adequate: Option<bool>,
}

/// Summary of the integrator run.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct IntegratorSummary {
    /// The input name of the law (`rate_law.law`).
    pub law: String,
    /// The stress mode (`stress.mode`).
    pub stress: String,
    /// Present for `stress.mode = "constant_current"` (#921): samples stopped
    /// because the stack had no operating point for their defects.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stress_failures: Option<u64>,
    /// Present for `constant_current` with a `direct_tunnelling` mechanism:
    /// its energy window at the defect-free operating point, as
    /// `stack_mc.conduction.mechanism_windows`.
    #[serde(skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub mechanism_windows: std::collections::BTreeMap<String, StackMechanismWindow>,
    /// Samples that used a truncated direct-tunnelling current at one or
    /// more operating points, including the defect-free point. Omitted at zero.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub truncated_samples: Option<u64>,
    /// The integration path. A population has a separate problem per
    /// sample and does not expose its paths.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub path: Option<String>,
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
    /// Samples that broke down before the stress ended.
    pub broken_down: u64,
    /// False when the law's `lambda_ref` is `assumed`: absolute `t_BD` and
    /// `Q_BD` are then uncalibrated and only ratios between conditions mean
    /// anything (`frenkel::integrator::SampleResult::time_calibrated`).
    pub time_calibrated: bool,
    /// Every quantity found outside the law's validated range in any
    /// sample, once each, in the order found (sample order).
    pub out_of_range: Vec<String>,
    /// Present for `stress.mode = "schedule"`: the failure fraction at each
    /// segment boundary (added to `schema_version = 1` as an optional key,
    /// #341).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub schedule: Option<ScheduleSummary>,
    /// Present for `integrator.table = "quantiles"` (#697): streaming
    /// quantiles of `t_BD`. Absent for the default table, so an input
    /// without the key reports what it did before.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub t_bd_quantiles: Option<TBdQuantilesSummary>,
}

/// Failure fractions at one report time. An empty group has no fraction.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct PopulationFraction {
    /// Report time in seconds.
    pub time: f64,
    /// Fraction of intrinsic samples that failed by this time.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub intrinsic: Option<f64>,
    /// Fraction of extrinsic samples that failed by this time.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub extrinsic: Option<f64>,
    /// Fraction of all samples that failed by this time.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub combined: Option<f64>,
}

/// Realised counts and failure fractions for a film or stack population.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct PopulationSummary {
    /// Number of intrinsic samples, including censored ones.
    pub intrinsic_count: usize,
    /// Number of extrinsic samples, including censored ones.
    pub extrinsic_count: usize,
    /// One row per requested time, in input order.
    pub failure_fractions: Vec<PopulationFraction>,
}

impl From<frenkel::population::FailureFractions> for PopulationSummary {
    fn from(f: frenkel::population::FailureFractions) -> Self {
        Self {
            intrinsic_count: f.intrinsic_count,
            extrinsic_count: f.extrinsic_count,
            failure_fractions: f
                .times
                .into_iter()
                .enumerate()
                .map(|(i, time)| PopulationFraction {
                    time,
                    intrinsic: f.intrinsic[i],
                    extrinsic: f.extrinsic[i],
                    combined: f.combined[i],
                })
                .collect(),
        }
    }
}

/// Summary of a `closed_loop` stress (`frenkel::stress::closed_loop`,
/// `docs/design/m9-closed-loop.md`), added to `schema_version = 1` as an
/// optional key (#414).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ClosedLoopSummary {
    /// The input name of the law (`rate_law.law`).
    pub law: String,
    /// QPC contact law used for the reads and energy, when specified in `[circuit]`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub spot_law: Option<CircuitSpotLaw>,
    /// Seed.
    pub seed: u64,
    /// Index of the first sample.
    pub first_sample: u32,
    /// Number of samples.
    pub samples: u64,
    /// Cap on the number of pulses (`stress.cap`).
    pub cap: u64,
    /// Read bias (V).
    pub read_voltage: f64,
    /// Detection threshold on the read current (A).
    pub threshold: f64,
    /// `end_of_pulse` or `after_crossing`.
    pub termination: String,
    /// Samples detected within the cap.
    pub detected: u64,
    /// Fraction of samples undetected at the cap.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub undetected_fraction: Option<f64>,
    /// The interval on the fraction: `wilson_95`.
    pub interval: String,
    /// Lower end of the interval.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub undetected_lower: Option<f64>,
    /// Upper end of the interval.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub undetected_upper: Option<f64>,
    /// Pulses to detection of every detected sample, ascending.
    pub pulses_to_detection: Vec<u64>,
    /// Type 7 quantiles of the read resistance (ohm) at the end of stress
    /// over the detected samples.
    pub resistance_quantiles: Vec<Quantile>,
    /// Stress time (s) of a sample that used the full cap (the first such
    /// sample's); absent if none did.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub full_cap_stress_time: Option<f64>,
    /// Mean over samples of the energy (J) delivered by the pulses through
    /// the `[circuit]` series resistance.
    pub mean_delivered_energy: f64,
}

/// The Weibull fit of the `t_BD` of a `[gap]` run (`gap.weibull`): the fit
/// when the sample supports one, else the reason it does not. The samples
/// and the censoring are in the parent block either way.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct GapWeibull {
    /// Whether the sample gave a fit.
    pub available: bool,
    /// Why not, when `available` is false (the library's reason).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reason: Option<String>,
    /// The maximum-likelihood fit of `t_BD` (s), right-censoring included:
    /// `eta` is the characteristic life `t_63` and `beta` the slope.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fit: Option<WeibullSummary>,
}

/// Summary of a `[gap]` run (`frenkel::gap`).
///
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct GapSummary {
    /// `lateral` or `vertical`.
    pub geometry: String,
    /// The input name of the law (`rate_law.law`).
    pub law: String,
    /// The ion-flux form (`schottky` or `poole_frenkel`); `sqrt_e` only.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ion_flux: Option<String>,
    /// Voltage across the gap (V).
    pub voltage: f64,
    /// Temperature (K).
    pub temperature: f64,
    /// End of the stress (s), at which a sample without breakdown is
    /// censored; absent for no end (`t_BD = inf` then).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub end_time: Option<f64>,
    /// Tiles `n` the facing area is cut into.
    pub tiles: u32,
    /// Tile side `T`, in cells (`gap.tile_cells`).
    pub tile_cells: u32,
    /// Mean spacing, in cells.
    pub mean_spacing_cells: u32,
    /// Largest spacing class a tile can draw, in cells (the mean when the
    /// spread is zero).
    pub max_spacing_cells: u32,
    /// Seed.
    pub seed: u64,
    /// Index of the first sample.
    pub first_sample: u32,
    /// Number of samples.
    pub samples: u64,
    /// Neighbour rule of every tile (`face`, `face_edge`, `face_edge_corner`).
    pub neighbour_rule: String,
    /// Samples that broke down before the end of the stress.
    pub broken_down: u64,
    /// Samples that did not: censored at `end_time`, or at `inf` without one.
    pub censored: u64,
    /// False when the law's `lambda_ref` is `assumed`: absolute `t_BD` is
    /// then uncalibrated and only ratios between conditions mean anything
    /// (`frenkel::integrator::SampleResult::time_calibrated`).
    pub time_calibrated: bool,
    /// The drives of the spacing classes the run drew that are outside the
    /// law's own `validity()` or, for `sqrt_e` and `impact_damage`, outside
    /// the range of the cited paper data. For each limit and side, the value
    /// furthest out. Empty when every drive is inside.
    pub out_of_range: Vec<String>,
    /// The Weibull fit of `t_BD`, or why there is none.
    pub weibull: GapWeibull,
}

/// Failure by segment for a `schedule` stress
/// (`frenkel::stress::schedule::failure_by_segment`).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ScheduleSummary {
    /// The interval on every fraction: `wilson_95`, the 95 % Wilson score
    /// interval.
    pub interval: String,
    /// The end of the schedule (s), at which a sample without breakdown is
    /// censored; absent for an open-ended last segment.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub censored_at: Option<f64>,
    /// One entry per segment, in order; the last is the end of the
    /// schedule.
    pub segments: Vec<SegmentFailureSummary>,
}

/// The samples failed by the end of one segment.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SegmentFailureSummary {
    /// The segment, 0-based, counted after repeats are expanded.
    pub segment: usize,
    /// The end of the segment (s); absent for an open-ended last segment.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub end: Option<f64>,
    /// Samples whose `t_BD` is in this segment or an earlier one.
    pub failed: u64,
    /// All samples.
    pub samples: u64,
    /// `failed / samples`.
    pub fraction: Option<f64>,
    /// Lower end of the interval.
    pub lower: Option<f64>,
    /// Upper end of the interval.
    pub upper: Option<f64>,
}

/// A DBM contact frequency and its Wilson score interval.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ContactEstimate {
    /// Runs with this outcome.
    pub count: u64,
    /// Fraction of the ensemble.
    pub probability: f64,
    /// Two-sided Wilson interval.
    pub interval_95: Bounds,
}

/// One observed set of contacted conductors.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct GrowthOutcome {
    /// In conductor index order. Empty for no contact.
    pub conductors: Vec<String>,
    /// Probability of exactly this set.
    #[serde(flatten)]
    pub estimate: ContactEstimate,
}

/// Summary of a breakdown-path ensemble.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct GrowthSummary {
    /// Random seed.
    pub seed: u64,
    /// First sample index.
    pub first_sample: u32,
    /// Number of paths.
    pub samples: u64,
    /// Grid dimensions.
    pub cells: [usize; 3],
    /// Starting conductor.
    pub origin: String,
    /// Observed contact sets, including simultaneous contacts.
    pub outcomes: Vec<GrowthOutcome>,
    /// Marginal probability for each non-origin conductor, including zeros.
    pub touched: BTreeMap<String, ContactEstimate>,
    /// Counts by reason for stopping.
    pub stop_reasons: BTreeMap<&'static str, u64>,
    /// Type-7 quantiles of the number of grown cells over all runs.
    pub step_quantiles: BTreeMap<&'static str, f64>,
}

/// The whole `summary.json`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Summary {
    /// frenkel version.
    pub frenkel_version: String,
    /// Input schema version.
    pub schema_version: u32,
    /// Every parameter read from the input or filled from a library default.
    pub parameters: Vec<ReportedParameter>,
    /// Present when `[percolation]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub percolation: Option<PercolationSummary>,
    /// Present when `[integrator]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub integrator: Option<IntegratorSummary>,
    /// Present when `[weibull]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub weibull: Option<WeibullSummary>,
    /// Present when `[mixture]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mixture: Option<mixture::MixtureSummary>,
    /// Present when `[projection]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub projection: Option<projection::ProjectionReport>,
    /// Present when `[model_selection]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub model_selection: Option<model_selection::ModelSelectionSummary>,
    /// Present when `[rating]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rating: Option<rating::RatingSummary>,
    /// Present when `[low_tail]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub low_tail: Option<LowTailSummary>,
    /// Present when `[stack]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stack: Option<StackSummary>,
    /// Present when `[stack_mc]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stack_mc: Option<StackMcSummary>,
    /// Present when `[gap]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gap: Option<GapSummary>,
    /// Present when `[growth]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub growth: Option<GrowthSummary>,
    /// Present for a film or stack run with `[population]`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub population: Option<PopulationSummary>,
    /// Present when `[capacitive]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub capacitive: Option<CapacitiveSummary>,
    /// Present when `[circuit]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub circuit: Option<CircuitSummary>,
    /// Present for `stress.mode = "closed_loop"` (#414).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub closed_loop: Option<ClosedLoopSummary>,
    /// Present for `[radiation]` with `damage_export`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub damage_export: Option<DamageExportSummary>,
    /// One entry per section that loaded its layers from a structure file.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub structure_files: Vec<StructureFileSummary>,
    /// Present when `[network]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub network: Option<NetworkSummary>,
    /// Present when `[recovery]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub recovery: Option<recovery::RecoverySummary>,
}

/// Summary of a `[network]` run (`frenkel::network`).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct NetworkSummary {
    /// `ladder` or `capacity`.
    pub mode: String,
    /// The capacity search, for `capacity`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub capacity: Option<NetworkCapacity>,
    /// The solved ladder: the input one, or that of `capacity.max_spots`.
    /// Its keys are in the block itself. Absent when the target is missed
    /// without spots.
    #[serde(flatten)]
    pub solve: Option<NetworkSolve>,
}

/// The outcome of `[network.capacity]`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct NetworkCapacity {
    /// `maximum` or `target_missed_without_spots`.
    pub outcome: String,
    /// The largest number of spots that meets the target (it may be 0).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub max_spots: Option<u64>,
    /// `near` or `far`.
    pub position: String,
    /// The delivered fraction asked for.
    pub target_fraction: f64,
    /// The bound of the search.
    pub n_limit: u64,
}

/// A solved ladder, fixed at the sample's pre-breakdown state.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct NetworkSolve {
    /// Zero-based node of the sample.
    pub sample: u64,
    /// Node voltages (V), node 0 first.
    pub node_voltages: Vec<f64>,
    /// Voltage at the sample (V), computed.
    pub delivered_voltage: f64,
    /// `delivered_voltage` over the source voltage.
    pub delivered_fraction: f64,
    /// Current into each node's shunt (A), node 0 first, without the
    /// parallel leakage.
    pub shunt_currents: Vec<f64>,
    /// Current of the sample's parallel leakage (A), counted once, here.
    pub parallel_current: f64,
}

/// The structure file a section took its layers from.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct StructureFileSummary {
    /// `stack` or `stack_mc`.
    pub section: &'static str,
    /// `structure` as written.
    pub path: String,
    /// SHA-256 (lower-case hex) of the file's bytes.
    pub sha256: String,
    /// The file's `entry_face` (recorded; no run reads it).
    pub entry_face: &'static str,
    /// The layers from the electrode at `voltage` to the grounded one, the
    /// order of `{section}.layers[i]` in `parameters`.
    pub layers: Vec<StructureLayerSummary>,
}

/// One layer of a structure file, as resolved.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct StructureLayerSummary {
    /// The layer's `name`.
    pub name: String,
    /// Thickness (m) used by the run.
    pub thickness: f64,
    /// Cells `[nx, ny, nz]`, when the file defines a lattice.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cells: Option<[u32; 3]>,
    /// Relative permittivity used by the run.
    pub eps_r: f64,
    /// Where `eps_r` came from.
    pub permittivity: PermittivityProvenance,
}

/// Where a structure layer's permittivity came from.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(tag = "source", rename_all = "snake_case")]
pub enum PermittivityProvenance {
    /// The layer's own `eps_r`.
    Inline,
    /// The one permittivity of a material set of `frenkel::materials`.
    Library {
        /// The set.
        set: &'static str,
        /// Citation key.
        reference: &'static str,
        /// How the source obtained the value.
        kind: String,
        /// Where it was read, with the stated conditions.
        conditions: &'static str,
    },
}

/// What the dose mapping of a damage export assumes, as written to
/// `summary.json`.
pub const DAMAGE_EXPORT_ASSUMPTIONS: &str =
    "lateral variation is averaged out; splitting a voxel between layers assumes uniform \
     density and energy deposition within the voxel";

/// The damage export a run took its doses from.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct DamageExportSummary {
    /// `radiation.damage_export` as written.
    pub path: String,
    /// SHA-256 (lower-case hex) of the file's bytes.
    pub sha256: String,
    /// The program that wrote the export.
    pub producer: String,
    /// The producer's engine.
    pub engine: String,
    /// The producer's version.
    pub lindhard_version: String,
    /// The producer's seed.
    pub seed: u64,
    /// The producer's input hash.
    pub input_sha256: String,
    /// `radiation.film_top_m`, m.
    pub film_top_m: f64,
    /// The mapped dose of each lattice layer, Gy, layer 0 first.
    pub dose_gy: Vec<f64>,
    /// [`DAMAGE_EXPORT_ASSUMPTIONS`].
    pub assumptions: String,
}

/// One column of `samples.csv` or `grown.csv`.
#[derive(Debug, Clone, PartialEq)]
pub enum Column {
    /// Sample index.
    Index(Vec<u32>),
    /// Integer count.
    Count(Vec<u32>),
    /// A layer index or contact step. The cell is empty when absent.
    OptionalIndex(Vec<Option<usize>>),
    /// Float, written shortest-round-trip (`{:e}`); positive infinity is
    /// written `inf`.
    Float(Vec<f64>),
    /// Float that a sample may not have; an empty cell when absent.
    OptionalFloat(Vec<Option<f64>>),
    /// Stop reason or conductor name, with an empty cell for no contact.
    Text(Vec<Option<String>>),
    /// Boolean flag, such as `censored` or `extrinsic`.
    Flag(Vec<bool>),
}

impl Column {
    fn len(&self) -> usize {
        match self {
            Self::Index(v) | Self::Count(v) => v.len(),
            Self::Float(v) => v.len(),
            Self::OptionalFloat(v) => v.len(),
            Self::OptionalIndex(v) => v.len(),
            Self::Text(v) => v.len(),
            Self::Flag(v) => v.len(),
        }
    }

    fn cell(&self, row: usize, out: &mut String) {
        // Writing to a String cannot fail.
        let _ = match self {
            Self::Index(v) | Self::Count(v) => write!(out, "{}", v[row]),
            Self::Float(v) => write!(out, "{:e}", v[row]),
            Self::OptionalFloat(v) => match v[row] {
                Some(x) => write!(out, "{x:e}"),
                None => Ok(()),
            },
            Self::OptionalIndex(v) => match v[row] {
                Some(x) => write!(out, "{x}"),
                None => Ok(()),
            },
            Self::Text(v) => out.write_str(&csv_text(v[row].as_deref().unwrap_or_default())),
            Self::Flag(v) => write!(out, "{}", v[row]),
        };
    }
}

/// Quote a CSV text cell only when required.
pub(crate) fn csv_text(s: &str) -> Cow<'_, str> {
    if s.contains([',', '"', '\n', '\r']) {
        format!("\"{}\"", s.replace('"', "\"\"")).into()
    } else {
        s.into()
    }
}

/// The per-sample table.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleTable {
    /// `(header, column)` pairs, all of the same length.
    pub columns: Vec<(Cow<'static, str>, Column)>,
}

impl SampleTable {
    /// Renders the header row and one row per sample.
    #[must_use]
    pub fn to_csv(&self) -> String {
        let mut out = String::new();
        if self.columns.is_empty() {
            return out;
        }
        let header: Vec<&str> = self.columns.iter().map(|(h, _)| h.as_ref()).collect();
        out.push_str(&header.join(","));
        out.push('\n');
        let rows = self.columns.first().map_or(0, |(_, c)| c.len());
        for row in 0..rows {
            for (i, (_, col)) in self.columns.iter().enumerate() {
                if i > 0 {
                    out.push(',');
                }
                col.cell(row, &mut out);
            }
            out.push('\n');
        }
        out
    }
}

/// The summary, samples and any saved growth paths from one run.
#[derive(Debug, Clone, PartialEq)]
pub struct Report {
    /// The summary.
    pub summary: Summary,
    /// The per-sample table.
    pub samples: SampleTable,
    /// Optional per-step table for the first `growth.save_paths` paths.
    pub grown: Option<SampleTable>,
    /// `model_selection.csv`: one row per law, present when
    /// `[model_selection]` ran.
    pub model_selection_table: Option<SampleTable>,
}

impl Report {
    /// `summary.json` text (pretty-printed, ends with a newline).
    ///
    /// # Panics
    ///
    /// Never: serialising these types to a `String` cannot fail. Every float
    /// in the summary is finite (inputs are checked finite on reading, and
    /// no per-sample `t_BD` is in it), so none is written as `null`.
    #[must_use]
    pub fn summary_json(&self) -> String {
        let mut s = serde_json::to_string_pretty(&self.summary).expect("summary serialises");
        s.push('\n');
        s
    }

    /// `samples.csv` text. Empty (no header) for a run with no per-sample
    /// rows, such as `[stack]` alone; [`crate::run::write_report`] then
    /// writes no `samples.csv`.
    #[must_use]
    pub fn samples_csv(&self) -> String {
        self.samples.to_csv()
    }
}

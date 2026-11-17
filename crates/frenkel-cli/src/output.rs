//! The JSON summary and the CSV table written by `frenkel-cli run`.
//!
//! Floats are written shortest-round-trip (serde_json's `ryu` formatting in
//! the JSON, `{:e}` in the CSV), never with fixed precision, so reading a
//! value back gives the same bits.
//!
//! The CSV's one non-finite value is `t_BD = inf` on a `censored = true` row:
//! a sample that never breaks down under an open-ended stress. Every number
//! in the JSON is finite; it has no per-sample `t_BD`, and its only `null`
//! is an absent `uncertainty`.

use std::borrow::Cow;
use std::fmt::Write as _;

use frenkel::parameter::{Parameter, Source};
use serde::Serialize;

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
    /// A library default that nobody has sourced.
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
    /// `user` for the user's data, `percolation` for the run's `N_BD`.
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
    /// The integration path the library chose: `time_change` or
    /// `next_reaction`.
    pub path: String,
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
}

/// Summary of a `closed_loop` stress (`frenkel::stress::closed_loop`,
/// `docs/design/m9-closed-loop.md`), added to `schema_version = 1` as an
/// optional key (#414).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct ClosedLoopSummary {
    /// The input name of the law (`rate_law.law`).
    pub law: String,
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

/// Field on both sides of one interface (V/m).
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct InterfaceField {
    /// In the layer on the high-potential side.
    pub below: f64,
    /// In the layer on the low-potential side.
    pub above: f64,
}

/// Summary of the 1-D stack solve (`frenkel::fields::StackSolution`).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct StackSummary {
    /// Applied voltage (V).
    pub voltage: f64,
    /// Field in each layer (V/m), in layer order.
    pub field: Vec<f64>,
    /// Potential drop across each layer (V).
    pub voltage_drop: Vec<f64>,
    /// Field on both sides of each interface.
    pub interface_field: Vec<InterfaceField>,
    /// Capacitance per unit area (F/m^2).
    pub capacitance_per_area: f64,
}

/// Summary of the layered-stack Monte Carlo (`frenkel::stack`).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct StackMcSummary {
    /// The input name of the law (`rate_law.law`).
    pub law: String,
    /// Applied voltage (V).
    pub voltage: f64,
    /// Uniform field in each layer (V/m), in layer order
    /// (`Stack::layer_fields`).
    pub layer_field: Vec<f64>,
    /// The integration path the library chose for each layer.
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
    /// [`IntegratorSummary::time_calibrated`]).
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
    /// 3.5 eV is one of them, reported per layer as `yield_branch`.
    pub not_in_effect: Vec<String>,
}

/// One layer's share of the conduction solve.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct StackLayerConduction {
    /// Field the law read (V/m, signed; the mean over a graded layer).
    pub field: f64,
    /// Energy the carriers deliver at the layer's anode-side interface (J).
    pub energy: f64,
    /// Rate per vacant cell (1/s).
    pub rate: f64,
    /// Branch of the law's yield used at this layer's drive: `power_law` or
    /// `tabulated_high_energy`. Absent for a law with one form and for a
    /// drive without a carrier energy.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub yield_branch: Option<String>,
    /// Number of drive quantities outside the law's validated range.
    pub out_of_range_count: usize,
    /// Each of them, as text.
    pub out_of_range: Vec<String>,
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
    /// Present when `[low_tail]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub low_tail: Option<LowTailSummary>,
    /// Present when `[stack]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stack: Option<StackSummary>,
    /// Present when `[stack_mc]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stack_mc: Option<StackMcSummary>,
    /// Present when `[circuit]` ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub circuit: Option<CircuitSummary>,
    /// Present for `stress.mode = "closed_loop"` (#414).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub closed_loop: Option<ClosedLoopSummary>,
}

/// One column of `samples.csv`.
#[derive(Debug, Clone, PartialEq)]
pub enum Column {
    /// Sample index.
    Index(Vec<u32>),
    /// Integer count.
    Count(Vec<u32>),
    /// A layer index that a sample may not have; an empty cell when absent.
    OptionalIndex(Vec<Option<usize>>),
    /// Float, written shortest-round-trip (`{:e}`); positive infinity is
    /// written `inf`.
    Float(Vec<f64>),
    /// Float that a sample may not have; an empty cell when absent.
    OptionalFloat(Vec<Option<f64>>),
    /// Censoring flag, `true` for a run stopped before breakdown.
    Flag(Vec<bool>),
}

impl Column {
    fn len(&self) -> usize {
        match self {
            Self::Index(v) | Self::Count(v) => v.len(),
            Self::Float(v) => v.len(),
            Self::OptionalFloat(v) => v.len(),
            Self::OptionalIndex(v) => v.len(),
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
            Self::Flag(v) => write!(out, "{}", v[row]),
        };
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

/// The result of a run: what `summary.json` and `samples.csv` hold.
#[derive(Debug, Clone, PartialEq)]
pub struct Report {
    /// The summary.
    pub summary: Summary,
    /// The per-sample table.
    pub samples: SampleTable,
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

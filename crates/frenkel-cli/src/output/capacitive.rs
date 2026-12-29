//! The `capacitive` block of `summary.json` (#898). Energies are in J, times
//! in s, currents in A, temperatures in K.

use serde::Serialize;

/// Summary of a `[capacitive]` run.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CapacitiveSummary {
    /// `CoupledReport::label`.
    pub label: String,
    /// `CoupledReport::validation`.
    pub validation: String,
    /// `capacitive.barrier.provenance`, when a barrier is given.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub barrier_provenance: Option<String>,
    /// One entry per segment, in order.
    pub segments: Vec<CapacitiveSegment>,
    /// The state at the end of the last segment.
    pub final_state: CapacitiveState,
    /// Largest `|i_loop|` over every segment.
    pub peak_current: f64,
    /// Largest `|i_path|` over every segment.
    pub peak_path_current: f64,
    /// Largest spot temperature over every segment.
    pub peak_temperature: f64,
    /// Largest relative current-continuity residual.
    pub continuity_residual: f64,
    /// Whether `alpha t_obs < stop_eps` at some sample of the joined history.
    pub stopped: bool,
    /// Time of the first such sample.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub t_stop: Option<f64>,
    /// `1 / G_BD` at that sample (ohm).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub final_spot_resistance: Option<f64>,
    /// `R C alpha` at the first sample; absent when `R` or `alpha` is zero.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub governing_limit: Option<CapacitiveLimit>,
    /// The cumulative energy account.
    pub energy: CapacitiveEnergy,
    /// A validity flag was set at some sample.
    pub out_of_range: bool,
}

/// One segment's account.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CapacitiveSegment {
    /// Time of the first sample.
    pub start_time: f64,
    /// Time of the last sample.
    pub end_time: f64,
    /// RK4 steps.
    pub steps: u64,
    /// Stored energy added by the voltage reset before this segment (signed).
    pub reset_work: f64,
    /// Stored energy at the start.
    pub initial_energy: f64,
    /// Drawn from the in-segment supply (signed).
    pub supplied: f64,
    /// Delivered to the spot node.
    pub delivered: f64,
    /// Dissipated in `R`.
    pub series_loss: f64,
    /// Dissipated in `R_charge`.
    pub charge_loss: f64,
    /// In the capacitor at the end.
    pub remaining: f64,
    /// In the inductor at the end.
    pub inductor: f64,
    /// `CoupledDischarge::energy_residual`.
    pub energy_residual: f64,
    /// Largest `|i_loop|`.
    pub peak_current: f64,
    /// Largest `|i_path|`.
    pub peak_path_current: f64,
    /// Largest spot temperature.
    pub peak_temperature: f64,
}

/// The state at the end of the run.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CapacitiveState {
    /// Time.
    pub time: f64,
    /// `G_BD` (S).
    pub conductance: f64,
    /// `1 / G_BD` (ohm).
    pub resistance: f64,
    /// Capacitor voltage (V).
    pub capacitor_voltage: f64,
    /// Inductor current (zero without inductance).
    pub inductor_current: f64,
}

/// `frenkel::compliance::LimitComparison`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CapacitiveLimit {
    /// `R C` (s).
    pub tau_c: f64,
    /// `1 / alpha` (s).
    pub tau_growth: f64,
    /// `R C alpha`.
    pub ratio: f64,
    /// `stored_energy` or `current_limit`.
    pub governing: String,
}

/// `initial + supplied + reset_work - (delivered + series_loss + charge_loss
/// + final_capacitor + final_inductor) = residual`.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct CapacitiveEnergy {
    /// Stored energy at the start of the first segment, counted once.
    pub initial: f64,
    /// Supply work (signed).
    pub supplied: f64,
    /// Voltage-reset work (signed).
    pub reset_work: f64,
    /// Delivered to the spot node.
    pub delivered: f64,
    /// Dissipated in `R`.
    pub series_loss: f64,
    /// Dissipated in `R_charge`.
    pub charge_loss: f64,
    /// Left in the capacitor.
    pub final_capacitor: f64,
    /// Left in the inductor.
    pub final_inductor: f64,
    /// Integration error.
    pub residual: f64,
}

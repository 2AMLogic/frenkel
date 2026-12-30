//! `[capacitive]` (M5/M6, #898): the coupled capacitive discharge through a
//! growing spot, `frenkel::compliance::discharge_with` and its variants.
//! Keys and units: `docs/design/m6-cli.md`.

use serde::Deserialize;

use super::validate::check_number;
use super::{Input, Number};
use crate::error::CliError;

/// `[capacitive]`: the source, the spot, and the first stress segment; later
/// segments are `[[capacitive.pulses]]`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CapacitiveSection {
    /// Capacitance `C` (F, > 0).
    pub c_f: Number,
    /// Initial capacitor voltage `V0` (V, > 0).
    pub v0_v: Number,
    /// Series resistance `R` (ohm, >= 0).
    pub r_series_ohm: Number,
    /// Series inductance `L` (H, >= 0). Default 0.
    pub l_series_h: Option<Number>,
    /// Initial spot conductance `G_BD0` (S, > 0).
    pub g_initial_s: Number,
    /// Linear leakage `G_P` across the spot (S, >= 0). Default 0.
    pub g_parallel_s: Option<Number>,
    /// Film thickness of the growth law (m, > 0).
    pub t_ox_m: Number,
    /// Growth law `D0` (m^2/s).
    pub d0_m2_s: Number,
    /// Growth law activation energy `E_a` (J).
    pub e_a_j: Number,
    /// Growth law factor `f1` (1).
    pub f1: Number,
    /// Ambient temperature `T0` (K).
    pub temperature_k: Number,
    /// Spot thermal resistance `R_th` (K/W).
    pub r_th_k_w: Number,
    /// Heat fraction `f2`, in (0, 1].
    pub f2: Number,
    /// Observation window of the stop criterion (s).
    pub t_obs_s: Number,
    /// Growth is stopped when `alpha t_obs` is below this (1).
    pub stop_eps: Number,
    /// Spot temperature that flags the model as out of range (K).
    pub t_warn_k: Number,
    /// Path current that flags the model as out of range (A).
    pub i_runaway_a: Number,
    /// Spot radius limit (m). The transient reports no radius, so it sets no
    /// flag; `ValidityLimits` requires it.
    pub max_radius_m: Number,
    /// RK4 time step (s, > 0), also the default of every pulse.
    pub dt_s: Number,
    /// Steps of the first segment, at least one.
    pub steps: u64,
    /// `[capacitive.recharge]`: a supply connected during the first segment.
    pub recharge: Option<RechargeSection>,
    /// `[capacitive.barrier]`: a surviving barrier in series with the path.
    pub barrier: Option<BarrierSection>,
    /// `[[capacitive.pulses]]`: the later segments, in order.
    #[serde(default)]
    pub pulses: Vec<PulseSection>,
}

/// An in-segment supply, `frenkel::stress::capacitive::Recharge`.
#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RechargeSection {
    /// Supply voltage `V_s` (V).
    pub v_supply_v: Number,
    /// Charging resistance `R_charge` (ohm, > 0).
    pub r_charge_ohm: Number,
}

/// A surviving barrier, `frenkel::conduction::post_breakdown::BarrierTable`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BarrierSection {
    /// `[voltage (V), current (A)]` pairs, strictly increasing, with `[0, 0]`.
    pub points: Vec<(f64, f64)>,
    /// Where the pairs come from, or `assumed: <reason>`.
    pub provenance: String,
    /// Relative standard uncertainty of the currents (1). Reported, not
    /// propagated.
    pub rel_uncertainty: f64,
}

/// One later segment: a boundary (pause, optional voltage reset), then
/// stress.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PulseSection {
    /// Time with the source disconnected before the segment (s, >= 0).
    /// Default 0.
    pub pause_s: Option<Number>,
    /// Capacitor voltage the source is recharged to (V). Absent: the voltage
    /// is carried over.
    pub v0_v: Option<Number>,
    /// Steps of the segment, at least one.
    pub steps: u64,
    /// Time step (s, > 0). Default `capacitive.dt_s`.
    pub dt_s: Option<Number>,
    /// A supply connected during this segment only.
    pub recharge: Option<RechargeSection>,
}

#[derive(Clone, Copy)]
enum Range {
    Any,
    NonNegative,
    Positive,
}

fn check(key: &str, n: Number, range: Range) -> Result<(), CliError> {
    check_number(key, n)?;
    let (ok, want) = match range {
        Range::Any => (true, ""),
        Range::NonNegative => (n.value >= 0.0, "not negative"),
        Range::Positive => (n.value > 0.0, "positive"),
    };
    if ok {
        Ok(())
    } else {
        Err(CliError::Invalid(format!(
            "{key} must be {want}, got {}",
            n.value
        )))
    }
}

fn check_recharge(key: &str, r: Option<RechargeSection>) -> Result<(), CliError> {
    if let Some(r) = r {
        check(&format!("{key}.v_supply_v"), r.v_supply_v, Range::Any)?;
        check(
            &format!("{key}.r_charge_ohm"),
            r.r_charge_ohm,
            Range::Positive,
        )?;
    }
    Ok(())
}

impl Input {
    /// `[capacitive]` runs alone (its `samples.csv` is a time series); its
    /// values are checked here so that the refusal names the key.
    pub(super) fn validate_capacitive(&self, c: &CapacitiveSection) -> Result<(), CliError> {
        // Every other section, so that a new one is refused until it is
        // listed here: the pattern is exhaustive.
        let Self {
            schema_version: _,
            base_dir: _,
            capacitive: _,
            lattice,
            percolation,
            weibull,
            mixture,
            projection,
            low_tail,
            uncertainty,
            rating,
            rate_law,
            stress,
            integrator,
            population,
            initial_defects,
            radiation,
            stack,
            stack_mc,
            gap,
            growth,
            circuit,
            network,
            recovery,
            model_selection,
        } = self;
        for (name, present) in [
            ("[lattice]", lattice.is_some()),
            ("[percolation]", percolation.is_some()),
            ("[weibull]", weibull.is_some()),
            ("[mixture]", mixture.is_some()),
            ("[projection]", projection.is_some()),
            ("[low_tail]", low_tail.is_some()),
            ("[uncertainty]", uncertainty.is_some()),
            ("[rating]", rating.is_some()),
            ("[rate_law]", rate_law.is_some()),
            ("[stress]", stress.is_some()),
            ("[integrator]", integrator.is_some()),
            ("[population]", population.is_some()),
            ("[initial_defects]", initial_defects.is_some()),
            ("[radiation]", radiation.is_some()),
            ("[stack]", stack.is_some()),
            ("[stack_mc]", stack_mc.is_some()),
            ("[gap]", gap.is_some()),
            ("[growth]", growth.is_some()),
            ("[circuit]", circuit.is_some()),
            ("[network]", network.is_some()),
            ("[recovery]", recovery.is_some()),
            ("[model_selection]", model_selection.is_some()),
        ] {
            if present {
                return Err(CliError::Invalid(format!(
                    "[capacitive] cannot be combined with {name}: it runs alone"
                )));
            }
        }

        for (key, n, range) in [
            ("c_f", Some(c.c_f), Range::Positive),
            ("v0_v", Some(c.v0_v), Range::Positive),
            ("r_series_ohm", Some(c.r_series_ohm), Range::NonNegative),
            ("l_series_h", c.l_series_h, Range::NonNegative),
            ("g_initial_s", Some(c.g_initial_s), Range::Positive),
            ("g_parallel_s", c.g_parallel_s, Range::NonNegative),
            ("t_ox_m", Some(c.t_ox_m), Range::Positive),
            ("d0_m2_s", Some(c.d0_m2_s), Range::Positive),
            ("e_a_j", Some(c.e_a_j), Range::Any),
            ("f1", Some(c.f1), Range::Positive),
            ("temperature_k", Some(c.temperature_k), Range::Positive),
            ("r_th_k_w", Some(c.r_th_k_w), Range::Positive),
            ("f2", Some(c.f2), Range::Positive),
            ("t_obs_s", Some(c.t_obs_s), Range::Positive),
            ("stop_eps", Some(c.stop_eps), Range::Positive),
            ("t_warn_k", Some(c.t_warn_k), Range::Positive),
            ("i_runaway_a", Some(c.i_runaway_a), Range::Positive),
            ("max_radius_m", Some(c.max_radius_m), Range::Positive),
            ("dt_s", Some(c.dt_s), Range::Positive),
        ] {
            if let Some(n) = n {
                check(&format!("capacitive.{key}"), n, range)?;
            }
        }
        if c.steps == 0 {
            return Err(CliError::Invalid(
                "capacitive.steps must be at least 1".into(),
            ));
        }
        check_recharge("capacitive.recharge", c.recharge)?;
        for (i, p) in c.pulses.iter().enumerate() {
            let key = format!("capacitive.pulses[{i}]");
            for (name, n, range) in [
                ("pause_s", p.pause_s, Range::NonNegative),
                ("v0_v", p.v0_v, Range::Any),
                ("dt_s", p.dt_s, Range::Positive),
            ] {
                if let Some(n) = n {
                    check(&format!("{key}.{name}"), n, range)?;
                }
            }
            if p.steps == 0 {
                return Err(CliError::Invalid(format!("{key}.steps must be at least 1")));
            }
            check_recharge(&format!("{key}.recharge"), p.recharge)?;
        }
        Ok(())
    }
}

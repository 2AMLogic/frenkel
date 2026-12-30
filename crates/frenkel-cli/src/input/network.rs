//! `[network]`: a sample on a shunt-loaded supply line (M4,
//! `frenkel::network`; `docs/design/m6-cli.md`, "`[network]`").

use serde::Deserialize;

use super::validate::check_number;
use super::{Input, Number, StressMode};
use crate::error::CliError;

/// The default of `network.capacity.n_limit`: a numerical bound on the
/// search, not a physical parameter.
pub const DEFAULT_N_LIMIT: u64 = 10_000;

/// The largest accepted `network.capacity.n_limit`. A solve holds one node
/// per spot, so this bounds the memory and time of the search.
pub const MAX_N_LIMIT: u64 = 100_000;

/// `[network]`: a driven ladder of shunts. Either an explicit ladder
/// (`sample` with `shunts`) or a `capacity` query.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NetworkSection {
    /// Source voltage (V, > 0).
    pub source_voltage: Number,
    /// Source resistance (ohm, >= 0).
    pub source_resistance: Number,
    /// Line resistance between adjacent nodes (ohm, >= 0); 0 is one node.
    pub segment_resistance: Number,
    /// Linear leakage across the sample (S, >= 0). Default 0.
    pub parallel_conductance: Option<Number>,
    /// Zero-based node of the sample, with `shunts`.
    pub sample: Option<u64>,
    /// One shunt per node, node 0 (the source end) first.
    pub shunts: Option<Vec<ShuntInput>>,
    /// Largest number of identical spots, instead of `sample` and `shunts`.
    pub capacity: Option<CapacityInput>,
}

/// One shunt element. `law` selects which of the other keys apply.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ShuntInput {
    /// `linear`, `ohmic` or `qpc`.
    pub law: Option<String>,
    /// `linear`: conductance (S, >= 0).
    pub conductance: Option<Number>,
    /// `ohmic`: spot resistance (ohm, > 0).
    pub resistance: Option<Number>,
    /// `qpc`: mode count (dimensionless, >= 0).
    pub qpc_modes: Option<Number>,
    /// `qpc`: barrier above the Fermi level (J).
    pub qpc_phi: Option<Number>,
    /// `qpc`: transmission curvature (1/J, > 0).
    pub qpc_alpha: Option<Number>,
}

/// The law of a [`ShuntInput`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShuntLaw {
    /// A linear conductance.
    Linear,
    /// The ohmic spot.
    Ohmic,
    /// The quantum point contact spot.
    Qpc,
}

impl ShuntLaw {
    /// The keys of the law, with their units.
    #[must_use]
    pub const fn keys(self) -> &'static [(&'static str, &'static str)] {
        match self {
            Self::Linear => &[("conductance", "S")],
            Self::Ohmic => &[("resistance", "ohm")],
            Self::Qpc => &[("qpc_modes", "1"), ("qpc_phi", "J"), ("qpc_alpha", "1/J")],
        }
    }
}

impl ShuntInput {
    fn entries(&self) -> [(&'static str, Option<Number>); 5] {
        [
            ("conductance", self.conductance),
            ("resistance", self.resistance),
            ("qpc_modes", self.qpc_modes),
            ("qpc_phi", self.qpc_phi),
            ("qpc_alpha", self.qpc_alpha),
        ]
    }

    /// The number given for `key`.
    #[must_use]
    pub fn get(&self, key: &str) -> Option<Number> {
        self.entries()
            .into_iter()
            .find(|e| e.0 == key)
            .and_then(|e| e.1)
    }

    /// Checks the table at `path` and returns its law.
    ///
    /// # Errors
    ///
    /// [`CliError::Invalid`] naming the key.
    pub fn law_at(&self, path: &str) -> Result<ShuntLaw, CliError> {
        let invalid = |m: String| Err(CliError::Invalid(m));
        let law = match self.law.as_deref() {
            Some("linear") => ShuntLaw::Linear,
            Some("ohmic") => ShuntLaw::Ohmic,
            Some("qpc") => ShuntLaw::Qpc,
            Some(other) => {
                return invalid(format!(
                "`{path}.law = \"{other}\"` is not supported; supported laws: linear, ohmic, qpc"
            ))
            }
            None => return invalid(format!("`{path}.law` is required: linear, ohmic or qpc")),
        };
        for (key, value) in self.entries() {
            let applies = law.keys().iter().any(|k| k.0 == key);
            match value {
                None if applies => return invalid(format!("`{path}.{key}` is required")),
                Some(_) if !applies => {
                    return invalid(format!(
                        "`{path}.{key}` does not apply to this `{path}.law`"
                    ))
                }
                None => {}
                Some(n) => {
                    check_number(&format!("{path}.{key}"), n)?;
                    let (ok, range) = match key {
                        "conductance" | "qpc_modes" => (n.value >= 0.0, "not negative"),
                        "resistance" | "qpc_alpha" => (n.value > 0.0, "positive"),
                        _ => (true, ""),
                    };
                    if !ok {
                        return invalid(format!("{path}.{key} must be {range}, got {}", n.value));
                    }
                }
            }
        }
        Ok(law)
    }
}

/// `[network.capacity]`: the largest number of identical spots on the line
/// for which the sample still gets `target_fraction` of the source voltage.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CapacityInput {
    /// `near` (node 0) or `far` (after all the spots).
    pub position: Option<String>,
    /// Delivered fraction to keep, in (0, 1).
    pub target_fraction: Number,
    /// Search bound, 1 to [`MAX_N_LIMIT`]. Default [`DEFAULT_N_LIMIT`].
    pub n_limit: Option<u64>,
    /// The sample's own shunt.
    pub sample: ShuntInput,
    /// Each of the identical spots.
    pub spot: ShuntInput,
}

impl CapacityInput {
    /// The sample's position.
    ///
    /// # Errors
    ///
    /// [`CliError::Invalid`] if the key is absent or not `near` or `far`.
    pub fn sample_position(&self) -> Result<frenkel::network::SamplePosition, CliError> {
        use frenkel::network::SamplePosition as P;
        match self.position.as_deref() {
            Some("near") => Ok(P::Near),
            Some("far") => Ok(P::Far),
            _ => Err(CliError::Invalid(
                "`network.capacity.position` must be \"near\" or \"far\"".into(),
            )),
        }
    }
}

impl Input {
    /// `[network]`: its values, its mode, and the sections it may share a
    /// run with.
    pub(super) fn validate_network(&self, n: &NetworkSection) -> Result<(), CliError> {
        let invalid = |m: String| Err(CliError::Invalid(m));
        for (key, number, positive) in [
            ("source_voltage", Some(n.source_voltage), true),
            ("source_resistance", Some(n.source_resistance), false),
            ("segment_resistance", Some(n.segment_resistance), false),
            ("parallel_conductance", n.parallel_conductance, false),
        ] {
            let Some(number) = number else { continue };
            check_number(&format!("network.{key}"), number)?;
            let v = number.value;
            if v < 0.0 || (positive && v == 0.0) {
                let range = if positive { "positive" } else { "not negative" };
                return invalid(format!("network.{key} must be {range}, got {v}"));
            }
        }
        for (name, present) in [
            ("[circuit]", self.circuit.is_some()),
            ("[percolation]", self.percolation.is_some()),
            ("[weibull]", self.weibull.is_some()),
            ("[projection]", self.projection.is_some()),
            ("[model_selection]", self.model_selection.is_some()),
            ("[low_tail]", self.low_tail.is_some()),
            ("[uncertainty]", self.uncertainty.is_some()),
            ("[rating]", self.rating.is_some()),
            ("[stack]", self.stack.is_some()),
            ("[stack_mc]", self.stack_mc.is_some()),
            ("[gap]", self.gap.is_some()),
            ("[growth]", self.growth.is_some()),
        ] {
            if present {
                return invalid(format!("[network] cannot be combined with {name}"));
            }
        }
        match (&n.capacity, &n.shunts, n.sample) {
            (Some(c), None, None) => self.validate_capacity(c),
            (Some(_), shunts, _) => {
                let key = if shunts.is_some() { "shunts" } else { "sample" };
                invalid(format!(
                    "`network.{key}` cannot be combined with [network.capacity]: \
                     give an explicit ladder or a capacity query"
                ))
            }
            (None, None, _) => invalid(
                "[network] needs `network.shunts` with `network.sample`, or [network.capacity]"
                    .into(),
            ),
            (None, Some(shunts), sample) => {
                if shunts.is_empty() {
                    return invalid("`network.shunts` must list at least one shunt".into());
                }
                let Some(sample) = sample else {
                    return invalid("`network.sample` is required with `network.shunts`".into());
                };
                if usize::try_from(sample).map_or(true, |s| s >= shunts.len()) {
                    return invalid(format!(
                        "`network.sample` = {sample} is out of range: `network.shunts` has {} \
                         nodes (zero-based)",
                        shunts.len()
                    ));
                }
                for (i, s) in shunts.iter().enumerate() {
                    s.law_at(&format!("network.shunts[{i}]"))?;
                }
                self.validate_ladder_sections()
            }
        }
    }

    /// The sections that drive, or are driven by, the integrator.
    fn integrator_sections(&self) -> [(&'static str, bool); 7] {
        [
            ("[lattice]", self.lattice.is_some()),
            ("[rate_law]", self.rate_law.is_some()),
            ("[stress]", self.stress.is_some()),
            ("[integrator]", self.integrator.is_some()),
            ("[population]", self.population.is_some()),
            ("[initial_defects]", self.initial_defects.is_some()),
            ("[radiation]", self.radiation.is_some()),
        ]
    }

    fn validate_capacity(&self, c: &CapacityInput) -> Result<(), CliError> {
        if let Some((name, _)) = self.integrator_sections().iter().find(|s| s.1) {
            return Err(CliError::Invalid(format!(
                "[network.capacity] is a standalone query and cannot be combined with {name}"
            )));
        }
        c.sample_position()?;
        check_number("network.capacity.target_fraction", c.target_fraction)?;
        let f = c.target_fraction.value;
        if !(f > 0.0 && f < 1.0) {
            return Err(CliError::Invalid(format!(
                "network.capacity.target_fraction must be in (0, 1), got {f}"
            )));
        }
        if c.n_limit.is_some_and(|n| n == 0 || n > MAX_N_LIMIT) {
            return Err(CliError::Invalid(format!(
                "network.capacity.n_limit must be from 1 to {MAX_N_LIMIT}"
            )));
        }
        c.sample.law_at("network.capacity.sample")?;
        c.spot.law_at("network.capacity.spot")?;
        Ok(())
    }

    /// An explicit ladder runs alone, or supplies the voltage of a
    /// constant-voltage `[integrator]` run.
    fn validate_ladder_sections(&self) -> Result<(), CliError> {
        let invalid = |m: String| Err(CliError::Invalid(m));
        let sections = self.integrator_sections();
        if self.integrator.is_none() {
            return match sections.iter().find(|s| s.1) {
                Some((name, _)) => invalid(format!(
                    "[network] with {name} needs [integrator]: without it the ladder runs alone"
                )),
                None => Ok(()),
            };
        }
        // `[lattice]`, `[rate_law]` and `[stress]`.
        if let Some((name, _)) = sections.iter().take(3).find(|s| !s.1) {
            return invalid(format!("[network] with [integrator] needs {name}"));
        }
        if let Some(s) = &self.stress {
            if super::validate::parse_mode(s.mode.as_deref())? != StressMode::ConstantVoltage {
                return invalid(
                    "[network] drives only `stress.mode = \"constant_voltage\"`".into(),
                );
            }
            if s.voltage.is_some() {
                return invalid(
                    "`stress.voltage` cannot be given with [network]: the integrator runs at \
                     the voltage the network delivers to the sample"
                        .into(),
                );
            }
        }
        Ok(())
    }
}

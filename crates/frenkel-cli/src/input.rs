//! The versioned TOML input of `frenkel-cli run` (schema version 1).
//!
//! Field meanings and units are frozen for `schema_version = 1`
//! (`docs/design/m6-cli.md`). Unknown keys are rejected, so a typo never
//! silently changes a run.

use std::fmt;

use serde::de::{self, MapAccess, Visitor};
use serde::Deserialize;

use crate::error::CliError;

/// The schema versions this build reads.
pub const SUPPORTED_VERSIONS: [u32; 1] = [1];

/// A number as the user writes it: a bare value, or a table with an
/// uncertainty, `{ value = 1.0e-9, uncertainty = 1.0e-10 }`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Number {
    /// The value, in the field's SI unit.
    pub value: f64,
    /// The standard uncertainty, if given.
    pub uncertainty: Option<f64>,
}

impl<'de> Deserialize<'de> for Number {
    fn deserialize<D: de::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        struct V;
        impl<'de> Visitor<'de> for V {
            type Value = Number;
            fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.write_str("a number or a table { value = ..., uncertainty = ... }")
            }
            fn visit_f64<E: de::Error>(self, v: f64) -> Result<Number, E> {
                Ok(Number {
                    value: v,
                    uncertainty: None,
                })
            }
            fn visit_i64<E: de::Error>(self, v: i64) -> Result<Number, E> {
                // Integers are accepted where a float is expected; values
                // beyond 2^53 are not a physical input.
                #[allow(clippy::cast_precision_loss)]
                self.visit_f64(v as f64)
            }
            fn visit_u64<E: de::Error>(self, v: u64) -> Result<Number, E> {
                #[allow(clippy::cast_precision_loss)]
                self.visit_f64(v as f64)
            }
            fn visit_map<A: MapAccess<'de>>(self, map: A) -> Result<Number, A::Error> {
                #[derive(Deserialize)]
                #[serde(deny_unknown_fields)]
                struct Table {
                    value: f64,
                    uncertainty: Option<f64>,
                }
                let t = Table::deserialize(de::value::MapAccessDeserializer::new(map))?;
                Ok(Number {
                    value: t.value,
                    uncertainty: t.uncertainty,
                })
            }
        }
        d.deserialize_any(V)
    }
}

/// Which cells touch (`frenkel::lattice::NeighbourRule`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NeighbourRule {
    /// 6 neighbours.
    Face,
    /// 18 neighbours.
    FaceEdge,
    /// 26 neighbours.
    FaceEdgeCorner,
}

impl NeighbourRule {
    /// The library rule.
    #[must_use]
    pub const fn to_library(self) -> frenkel::lattice::NeighbourRule {
        match self {
            Self::Face => frenkel::lattice::NeighbourRule::Face,
            Self::FaceEdge => frenkel::lattice::NeighbourRule::FaceEdge,
            Self::FaceEdgeCorner => frenkel::lattice::NeighbourRule::FaceEdgeCorner,
        }
    }

    /// The name used in the input and the summary.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Face => "face",
            Self::FaceEdge => "face_edge",
            Self::FaceEdgeCorner => "face_edge_corner",
        }
    }
}

/// `[lattice]`: the cell lattice (M1).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LatticeSection {
    /// Cell edge `a0` (m). Optional: the default is
    /// `frenkel::validation::SWEEP_A0`, which is `assumed`.
    pub a0: Option<Number>,
    /// Area `A` (m^2).
    pub area: Number,
    /// Oxide thickness `t_ox` (m).
    pub thickness: Number,
    /// Which cells touch. Default `face`.
    pub neighbour_rule: Option<NeighbourRule>,
}

/// `[percolation]`: the Monte Carlo run (M1).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PercolationSection {
    /// Random seed (a TOML integer, so at most `2^63 - 1`).
    pub seed: u64,
    /// Number of samples, at least one.
    pub samples: u64,
    /// Index of the first sample. Default 0.
    pub first_sample: Option<u32>,
}

/// The quantity a Weibull fit is of.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
pub enum Quantity {
    /// Time to breakdown (s).
    #[serde(rename = "t_BD")]
    TBd,
    /// Charge to breakdown (C/m^2).
    #[serde(rename = "Q_BD")]
    QBd,
    /// Critical defect density (m^-3).
    #[serde(rename = "N_BD")]
    NBd,
}

impl Quantity {
    /// The column name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::TBd => "t_BD",
            Self::QBd => "Q_BD",
            Self::NBd => "N_BD",
        }
    }

    /// The SI unit.
    #[must_use]
    pub const fn unit(self) -> &'static str {
        match self {
            Self::TBd => "s",
            Self::QBd => "C/m^2",
            Self::NBd => "m^-3",
        }
    }
}

/// `[weibull]`: a maximum-likelihood Weibull fit (M1).
///
/// With `samples` the fit is of the user's data; without it, of the `N_BD`
/// of `[percolation]`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct WeibullSection {
    /// Observed values, in the unit of `quantity`.
    pub samples: Option<Vec<f64>>,
    /// `true` for a sample stopped before breakdown. Default: none censored.
    pub censored: Option<Vec<bool>>,
    /// What `samples` are. Default `t_BD`.
    pub quantity: Option<Quantity>,
}

/// A whole input file.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Input {
    /// The schema version.
    pub schema_version: u32,
    /// `[lattice]`.
    pub lattice: Option<LatticeSection>,
    /// `[percolation]`.
    pub percolation: Option<PercolationSection>,
    /// `[weibull]`.
    pub weibull: Option<WeibullSection>,
}

#[derive(Deserialize)]
struct Header {
    schema_version: Option<toml::Value>,
}

fn supported() -> String {
    SUPPORTED_VERSIONS.map(|v| v.to_string()).join(", ")
}

impl Input {
    /// Parses and validates an input file's text.
    ///
    /// # Errors
    ///
    /// [`CliError::Parse`] for TOML or schema errors (with line and column),
    /// [`CliError::SchemaVersion`] for a missing or unsupported version, and
    /// [`CliError::Invalid`] for a value or section combination the schema
    /// refuses.
    pub fn parse(text: &str) -> Result<Self, CliError> {
        let header: Header = toml::from_str(text).map_err(|e| CliError::Parse(e.to_string()))?;
        match header.schema_version {
            None => {
                return Err(CliError::SchemaVersion(format!(
                    "`schema_version` is required; supported versions: {}",
                    supported()
                )))
            }
            Some(toml::Value::Integer(v))
                if u32::try_from(v).is_ok_and(|v| SUPPORTED_VERSIONS.contains(&v)) => {}
            Some(other) => {
                return Err(CliError::SchemaVersion(format!(
                    "unsupported `schema_version` {other}; supported versions: {}",
                    supported()
                )))
            }
        }
        let input: Self = toml::from_str(text).map_err(|e| CliError::Parse(e.to_string()))?;
        input.validate()?;
        Ok(input)
    }

    fn validate(&self) -> Result<(), CliError> {
        if self.percolation.is_none() && self.weibull.is_none() {
            return Err(CliError::Invalid(
                "nothing to run: give [percolation] and/or [weibull]".into(),
            ));
        }
        if self.percolation.is_some() != self.lattice.is_some() {
            return Err(CliError::Invalid(
                "[lattice] and [percolation] go together: give both or neither".into(),
            ));
        }
        if let Some(l) = &self.lattice {
            for (key, n) in [
                ("a0", l.a0),
                ("area", Some(l.area)),
                ("thickness", Some(l.thickness)),
            ] {
                if let Some(n) = n {
                    check_number(&format!("lattice.{key}"), n)?;
                }
            }
        }
        if let Some(p) = &self.percolation {
            if p.samples == 0 {
                return Err(CliError::Invalid(
                    "percolation.samples must be at least 1".into(),
                ));
            }
        }
        if let Some(w) = &self.weibull {
            match (&w.samples, self.percolation.is_some()) {
                (Some(_), true) => {
                    return Err(CliError::Invalid(
                        "weibull.samples cannot be combined with [percolation]: \
                         the fit is of either your data or the percolation N_BD"
                            .into(),
                    ))
                }
                (None, false) => {
                    return Err(CliError::Invalid(
                        "[weibull] without `samples` fits the percolation N_BD and needs \
                         [lattice] and [percolation]"
                            .into(),
                    ))
                }
                _ => {}
            }
            if w.samples.is_none() && (w.censored.is_some() || w.quantity.is_some()) {
                return Err(CliError::Invalid(
                    "weibull.censored and weibull.quantity apply to `samples` only".into(),
                ));
            }
            if let Some(s) = &w.samples {
                if let Some(c) = &w.censored {
                    if c.len() != s.len() {
                        return Err(CliError::Invalid(format!(
                            "weibull.censored has {} entries but weibull.samples has {}",
                            c.len(),
                            s.len()
                        )));
                    }
                }
                if let Some(i) = s.iter().position(|v| !v.is_finite() || *v <= 0.0) {
                    return Err(CliError::Invalid(format!(
                        "weibull.samples[{i}] must be positive and finite"
                    )));
                }
            }
        }
        Ok(())
    }
}

fn check_number(key: &str, n: Number) -> Result<(), CliError> {
    if !n.value.is_finite() {
        return Err(CliError::Invalid(format!("{key} must be finite")));
    }
    if let Some(u) = n.uncertainty {
        if !u.is_finite() || u < 0.0 {
            return Err(CliError::Invalid(format!(
                "{key} uncertainty must be finite and non-negative"
            )));
        }
    }
    Ok(())
}

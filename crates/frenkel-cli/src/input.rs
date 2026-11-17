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

/// The route of `[low_tail]`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
pub enum LowTailMethod {
    /// Weibull fit of the user's `t_BD` samples, extrapolated (#352).
    #[serde(rename = "weibull-analytic")]
    WeibullAnalytic,
    /// Multilevel splitting on the percolation lattice (#353).
    #[serde(rename = "multilevel-splitting")]
    MultilevelSplitting,
}

/// `[low_tail]`: failure probability of a small device. With the default
/// `method = "weibull-analytic"`, at a stated time and area from the
/// `[weibull]` fit of the user's `t_BD` samples (M1, M11). With
/// `method = "multilevel-splitting"`, the probability of breakdown within `k`
/// defects on the `[lattice]`, by `frenkel::percolation::splitting`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LowTailSection {
    /// Route. Default `weibull-analytic`.
    pub method: Option<LowTailMethod>,
    /// Time `t > 0` (s) at which the probability is wanted
    /// (`weibull-analytic`: required).
    pub time: Option<f64>,
    /// `A2/A1`: the device area over the area of the fitted samples.
    /// Default 1.
    pub area_ratio: Option<f64>,
    /// Oxide thickness (m); only selects the regime warnings.
    pub thickness: Option<f64>,
    /// Number of layers of the stack; only selects the regime warnings.
    pub layers: Option<u32>,
    /// `multilevel-splitting`: random seed (a TOML integer, so at most
    /// `2^63 - 1`). Required there.
    pub seed: Option<u64>,
    /// `multilevel-splitting`: `k`, the event is breakdown within the first
    /// `k` defects. Required there.
    pub defects: Option<u32>,
    /// `multilevel-splitting`: independent replicates, at least 2. Default 40.
    pub roots: Option<u32>,
    /// `multilevel-splitting`: trajectories per level per replicate.
    /// Default 1000.
    pub particles: Option<u32>,
    /// `multilevel-splitting`: extent thresholds of the intermediate levels,
    /// strictly increasing in `2 .. nz`. Default: every extent `2 .. nz`.
    pub levels: Option<Vec<u32>>,
}

impl LowTailSection {
    /// The route, defaulted.
    #[must_use]
    pub fn method(&self) -> LowTailMethod {
        self.method.unwrap_or(LowTailMethod::WeibullAnalytic)
    }
}

/// One sourced alternative value of `[uncertainty.extension-slope]`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AlternativeEntry {
    /// The value, in the unit of the input.
    pub value: Option<f64>,
    /// Citation key of where the value comes from (`CONTRIBUTING.md`,
    /// "Data"). Required and not empty.
    pub source: Option<String>,
}

/// `[uncertainty.extension-slope]`: the Weibull slope used to extend the fit
/// to the target area and time, stated as an absolute 1-sigma (same unit as
/// the slope, which is dimensionless) and/or sourced alternatives.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SlopeUncertainty {
    /// Absolute standard uncertainty, `>= 0`; `0` declares the input exact.
    pub sigma: Option<f64>,
    /// Alternative sourced slopes; at least one when the key is present.
    pub alternatives: Option<Vec<AlternativeEntry>>,
}

/// `[uncertainty.area-ratio]` and `[uncertainty.time]`: a relative 1-sigma
/// (a fraction of the stated value).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RelativeUncertainty {
    /// Relative standard uncertainty, `>= 0`; `0` declares the input exact.
    pub relative_sigma: Option<f64>,
}

/// `[uncertainty]` (#406): declared uncertainty of the inputs of
/// `[low_tail]` (`weibull-analytic`), propagated by
/// `frenkel::stats::low_tail_uncertainty`. Additive under
/// `schema_version = 1`. Every input not declared is reported as
/// assumed-without-uncertainty. The inputs are taken as independent.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct UncertaintySection {
    /// Anchor quantile in `(0, 1)` of the extension. Default 0.1.
    pub anchor_quantile: Option<f64>,
    /// The extension slope (absolute sigma, or alternatives).
    #[serde(rename = "extension-slope")]
    pub extension_slope: Option<SlopeUncertainty>,
    /// The area ratio (relative sigma).
    #[serde(rename = "area-ratio")]
    pub area_ratio: Option<RelativeUncertainty>,
    /// The time (relative sigma).
    pub time: Option<RelativeUncertainty>,
}

/// A rate law of `frenkel::kinetics` (M2), as named by `rate_law.law`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LawName {
    /// `frenkel::kinetics::power_law::PowerLaw` (Wu et al. 2002).
    PowerLaw,
    /// `frenkel::kinetics::thermochemical_e::ThermochemicalE` (McPherson
    /// and Mogul 1998).
    ThermochemicalE,
    /// `frenkel::kinetics::one_over_e::OneOverE` (Chen, Holland and Hu
    /// 1985).
    OneOverE,
    /// `frenkel::kinetics::hydrogen_release::HydrogenRelease` (Suñé and Wu
    /// 2004).
    HydrogenRelease,
    /// `frenkel::kinetics::injection_energy::InjectionEnergy` (Suñé and Wu
    /// 2004): the polarity-dependent law, fed by the conduction solve of
    /// `[stack_mc.conduction]`.
    InjectionEnergy,
}

impl LawName {
    /// Every law, in the order the error message lists them.
    pub const ALL: [Self; 5] = [
        Self::PowerLaw,
        Self::ThermochemicalE,
        Self::OneOverE,
        Self::HydrogenRelease,
        Self::InjectionEnergy,
    ];

    /// The name used in the input.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::PowerLaw => "power_law",
            Self::ThermochemicalE => "thermochemical_e",
            Self::OneOverE => "one_over_e",
            Self::HydrogenRelease => "hydrogen_release",
            Self::InjectionEnergy => "injection_energy",
        }
    }

    /// The `[rate_law]` keys this law takes, with `true` for a required one.
    /// Every key is the parameter's name in the library law
    /// (`GenerationRate::parameters`), so the input and the report agree.
    #[must_use]
    pub const fn keys(self) -> &'static [(&'static str, bool)] {
        match self {
            Self::PowerLaw => &[("E_a_ref", false)],
            Self::ThermochemicalE => &[
                ("lambda_ref", true),
                ("E_ref", true),
                ("T_ref", true),
                ("dH0", true),
                ("p0", true),
                ("L", true),
            ],
            Self::OneOverE => &[("lambda_ref", true), ("E_ref", true), ("G", true)],
            Self::HydrogenRelease | Self::InjectionEnergy => &[],
        }
    }
}

/// `[rate_law]`: the defect-generation law (M2). Which keys apply depends
/// on `law` ([`LawName::keys`]); a key that does not apply is refused.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RateLawSection {
    /// `power_law`, `thermochemical_e`, `one_over_e`, `hydrogen_release` or
    /// `injection_energy`.
    pub law: Option<String>,
    /// Rate per vacant cell at the reference condition (1/s).
    pub lambda_ref: Option<Number>,
    /// Reference oxide field (V/m).
    #[serde(rename = "E_ref")]
    pub e_ref: Option<Number>,
    /// Reference temperature (K).
    #[serde(rename = "T_ref")]
    pub t_ref: Option<Number>,
    /// Zero-field activation enthalpy (J).
    #[serde(rename = "dH0")]
    pub dh0: Option<Number>,
    /// Bond dipole moment (C m).
    pub p0: Option<Number>,
    /// Local-field factor (dimensionless).
    #[serde(rename = "L")]
    pub l: Option<Number>,
    /// Field constant of the 1/E law (V/m).
    #[serde(rename = "G")]
    pub g: Option<Number>,
    /// Activation energy of the power law at `t_ox,ref` (J).
    #[serde(rename = "E_a_ref")]
    pub e_a_ref: Option<Number>,
}

impl RateLawSection {
    /// Every numeric key with its unit and value, in a fixed order.
    #[must_use]
    pub const fn entries(&self) -> [(&'static str, &'static str, Option<Number>); 8] {
        [
            ("lambda_ref", "1/s", self.lambda_ref),
            ("E_ref", "V/m", self.e_ref),
            ("T_ref", "K", self.t_ref),
            ("dH0", "J", self.dh0),
            ("p0", "C m", self.p0),
            ("L", "1", self.l),
            ("G", "V/m", self.g),
            ("E_a_ref", "J", self.e_a_ref),
        ]
    }

    /// The value of `key`, if given.
    #[must_use]
    pub fn get(&self, key: &str) -> Option<(&'static str, Number)> {
        self.entries()
            .into_iter()
            .find(|(k, _, _)| *k == key)
            .and_then(|(_, unit, n)| n.map(|n| (unit, n)))
    }

    /// The law, once [`Input::parse`] has validated the section.
    ///
    /// # Panics
    ///
    /// If called on a section that did not pass validation.
    #[must_use]
    pub fn law_name(&self) -> LawName {
        parse_law(self.law.as_deref()).expect("validated by Input::parse")
    }
}

/// A stress mode of `frenkel::stress` (M2), as named by `stress.mode`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StressMode {
    /// `frenkel::stress::ConstantVoltage`.
    ConstantVoltage,
    /// `frenkel::stress::VoltageRamp`.
    VoltageRamp,
    /// `frenkel::stress::schedule::ScheduledStress`.
    Schedule,
    /// `frenkel::stress::PulsedStress`.
    Pulsed,
    /// `frenkel::stress::closed_loop`: pulse, read the low-bias current,
    /// then stop, repeat or step the voltage (#414).
    ClosedLoop,
}

impl StressMode {
    /// Every mode, in the order the error message lists them.
    pub const ALL: [Self; 5] = [
        Self::ConstantVoltage,
        Self::VoltageRamp,
        Self::Schedule,
        Self::Pulsed,
        Self::ClosedLoop,
    ];

    /// The name used in the input and the summary.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::ConstantVoltage => "constant_voltage",
            Self::VoltageRamp => "voltage_ramp",
            Self::Schedule => "schedule",
            Self::Pulsed => "pulsed",
            Self::ClosedLoop => "closed_loop",
        }
    }

    /// The `[stress]` keys this mode takes besides `temperature` and
    /// `current_density`, with `true` for a required one.
    #[must_use]
    pub const fn keys(self) -> &'static [(&'static str, bool)] {
        match self {
            Self::ConstantVoltage => &[("voltage", true)],
            Self::VoltageRamp => &[("v0", true), ("ramp_rate", true)],
            Self::Schedule => &[("segments", true)],
            Self::Pulsed => &[
                ("period", true),
                ("duty", true),
                ("v_on", true),
                ("v_off", true),
                ("horizon", true),
            ],
            Self::ClosedLoop => &[
                ("on", true),
                ("off", true),
                ("v_first", true),
                ("v_step", false),
                ("v_max", true),
                ("v_read", true),
                ("threshold", true),
                ("cap", true),
                ("termination", false),
                ("delay", false),
            ],
        }
    }
}

/// One entry of a `schedule` stress: either a segment (conductor 0 against
/// conductor 1 held at 0 V, the two-conductor stack M2 runs) or a group of
/// entries (`segments`) that is written `repeat` times. `repeat` also
/// applies to a single segment. The keys `temperature`, `repeat` and
/// `segments` were added to `schema_version = 1` as optional keys (#341): an
/// input without them reads as before.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SegmentInput {
    /// Duration (s). Required except on the last segment, which without it
    /// runs until breakdown.
    pub duration: Option<Number>,
    /// Bias at the start of the segment (V). Required for a segment, not
    /// allowed on a group.
    pub start: Option<Number>,
    /// Bias at the end of the segment (V): linear across the segment.
    pub end: Option<Number>,
    /// Rate of change of the bias (V/s), in place of `end`.
    pub rate: Option<Number>,
    /// Temperature of the segment (K), in place of `stress.temperature`.
    pub temperature: Option<Number>,
    /// How many times the segment, or the group, is written in a row: a
    /// positive integer, default 1.
    pub repeat: Option<Number>,
    /// A group: the entries that `repeat` writes, in order. Nests.
    pub segments: Option<Vec<SegmentInput>>,
}

/// `[stress]`: the stress profile (M2). Which keys apply depends on `mode`
/// ([`StressMode::keys`]); a key that does not apply is refused.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StressSection {
    /// `constant_voltage`, `voltage_ramp`, `schedule` or `pulsed`.
    pub mode: Option<String>,
    /// Temperature (K), every mode.
    pub temperature: Option<Number>,
    /// Static current density (A/m^2), every mode, optional.
    pub current_density: Option<Number>,
    /// Voltage (V), `constant_voltage`.
    pub voltage: Option<Number>,
    /// Start voltage (V), `voltage_ramp`.
    pub v0: Option<Number>,
    /// Ramp rate (V/s), `voltage_ramp`.
    pub ramp_rate: Option<Number>,
    /// Segments, `schedule`.
    pub segments: Option<Vec<SegmentInput>>,
    /// Pulse period (s), `pulsed`.
    pub period: Option<Number>,
    /// Fraction of the period spent on, in (0, 1], `pulsed`.
    pub duty: Option<Number>,
    /// Voltage while on (V), `pulsed`.
    pub v_on: Option<Number>,
    /// Voltage while off (V), `pulsed`.
    pub v_off: Option<Number>,
    /// End of the stress (s), `pulsed`: samples without breakdown by then
    /// are censored at it.
    pub horizon: Option<Number>,
    /// On-time of a pulse (s, > 0), `closed_loop`.
    pub on: Option<Number>,
    /// Rest at 0 V after each pulse (s, >= 0), `closed_loop`.
    pub off: Option<Number>,
    /// Voltage of the first pulse (V, > 0), `closed_loop`.
    pub v_first: Option<Number>,
    /// Additive step of the pulse voltage after a pulse that did not detect
    /// (V), `closed_loop`. Default 0: constant pulses.
    pub v_step: Option<Number>,
    /// Ceiling on a pulse voltage (V, > 0), `closed_loop`. A step past it is
    /// an error, not a clamp.
    pub v_max: Option<Number>,
    /// Read bias across the stack (V, > 0), `closed_loop`.
    pub v_read: Option<Number>,
    /// Detection threshold on the read current (A, > 0), `closed_loop`.
    pub threshold: Option<Number>,
    /// Cap on the number of pulses (a positive integer), `closed_loop`.
    pub cap: Option<u64>,
    /// In-pulse termination, `closed_loop`: `end_of_pulse` (default; the
    /// read after the pulse detects the crossing) or `after_crossing` (the
    /// pulse is cut `delay` after the current crosses the threshold).
    pub termination: Option<String>,
    /// Delay after the crossing (s, >= 0), `closed_loop` with
    /// `termination = "after_crossing"`.
    pub delay: Option<Number>,
}

impl StressSection {
    /// The mode, once [`Input::parse`] has validated the section.
    ///
    /// # Panics
    ///
    /// If called on a section that did not pass validation.
    #[must_use]
    pub fn mode_name(&self) -> StressMode {
        parse_mode(self.mode.as_deref()).expect("validated by Input::parse")
    }
}

/// `[integrator]`: the time-integrated Monte Carlo run (M2).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct IntegratorSection {
    /// Random seed (a TOML integer, so at most `2^63 - 1`).
    pub seed: u64,
    /// Number of samples, at least one.
    pub samples: u64,
    /// Index of the first sample. Default 0.
    pub first_sample: Option<u32>,
}

/// `[initial_defects]`: the starting defect population of `[integrator]`
/// (`frenkel::initial_defects`). Exactly one of `density`, `layer_density`
/// and `cells`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct InitialDefectsSection {
    /// `neutral_trap` (default) or `trapped_charge`.
    pub kind: Option<String>,
    /// A uniform density, m^-3.
    pub density: Option<Number>,
    /// One density per lattice layer, m^-3, layer 0 at the top electrode.
    pub layer_density: Option<Vec<f64>>,
    /// Defective cells, as lattice indices.
    pub cells: Option<Vec<u32>>,
}

impl InitialDefectsSection {
    /// The library input, or the reason the section is not one.
    ///
    /// # Errors
    ///
    /// [`CliError::Invalid`] for an unknown `kind` or not exactly one of
    /// `density`, `layer_density` and `cells`.
    pub fn to_library(&self) -> Result<frenkel::initial_defects::InitialDefects, CliError> {
        use frenkel::initial_defects::{DefectKind, InitialDefects};
        let kind = match self.kind.as_deref() {
            None | Some("neutral_trap") => DefectKind::NeutralTrap,
            Some("trapped_charge") => DefectKind::TrappedCharge,
            Some(other) => {
                return Err(CliError::Invalid(format!(
                    "initial_defects.kind `{other}` is not one of neutral_trap, trapped_charge"
                )))
            }
        };
        match (&self.density, &self.layer_density, &self.cells) {
            (Some(d), None, None) => {
                check_number("initial_defects.density", *d)?;
                Ok(InitialDefects::uniform(kind, d.value))
            }
            (None, Some(v), None) => {
                if let Some(x) = v.iter().find(|x| !x.is_finite()) {
                    return Err(CliError::Invalid(format!(
                        "initial_defects.layer_density has the non-finite value {x}"
                    )));
                }
                Ok(InitialDefects::by_layer(kind, v.clone()))
            }
            (None, None, Some(c)) => Ok(InitialDefects::cells(kind, c.clone())),
            _ => Err(CliError::Invalid(
                "[initial_defects] needs exactly one of `density`, `layer_density` and `cells`"
                    .into(),
            )),
        }
    }
}

/// `[radiation]`: an absorbed dose per layer turned into the starting defect
/// population of `[integrator]` (`frenkel::radiation`). There is no built-in
/// yield: `yield_per_gy` is required and is reported as a user value.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RadiationSection {
    /// `neutral_trap` (default) or `trapped_charge`.
    pub kind: Option<String>,
    /// Absorbed dose per lattice layer, Gy, layer 0 at the top electrode.
    pub dose_gy: Vec<f64>,
    /// Generated traps per cubic metre per gray, m^-3 Gy^-1.
    pub yield_per_gy: Number,
    /// Fraction of the generated population removed by an anneal, in [0, 1].
    /// Default 0.
    pub anneal_fraction: Option<f64>,
}

impl RadiationSection {
    /// The library input, or the reason the section is not one.
    ///
    /// # Errors
    ///
    /// [`CliError::Invalid`] for an unknown `kind` or a refused dose, yield or
    /// anneal fraction.
    pub fn to_library(&self) -> Result<frenkel::initial_defects::InitialDefects, CliError> {
        use frenkel::initial_defects::DefectKind;
        use frenkel::radiation::{initial_defects, LayerDose, Yield, YIELD_UNIT};
        let kind = match self.kind.as_deref() {
            None | Some("neutral_trap") => DefectKind::NeutralTrap,
            Some("trapped_charge") => DefectKind::TrappedCharge,
            Some(other) => {
                return Err(CliError::Invalid(format!(
                    "radiation.kind `{other}` is not one of neutral_trap, trapped_charge"
                )))
            }
        };
        check_number("radiation.yield_per_gy", self.yield_per_gy)?;
        let y = Yield::new(frenkel::parameter::Parameter::new(
            self.yield_per_gy.value,
            YIELD_UNIT,
            frenkel::parameter::Source::Assumed,
            self.yield_per_gy.uncertainty,
        ))
        .map_err(|e| CliError::Invalid(format!("radiation.yield_per_gy: {e}")))?;
        let layers: Vec<LayerDose> = self
            .dose_gy
            .iter()
            .map(|&dose_gy| LayerDose {
                dose_gy,
                field: 0.0,
                yield_: Some(y.clone()),
            })
            .collect();
        initial_defects(kind, &layers, self.anneal_fraction.unwrap_or(0.0))
            .map_err(|e| CliError::Invalid(format!("[radiation]: {e}")))
    }
}

/// One layer of `[stack]`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LayerInput {
    /// Thickness (m).
    pub thickness: Number,
    /// Relative permittivity (dimensionless).
    pub eps_r: Number,
}

/// `[stack]`: a planar dielectric stack solved in 1-D (M3).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StackSection {
    /// Applied voltage (V) on the electrode before the first layer.
    pub voltage: Number,
    /// Layers, from the electrode at `voltage` to the electrode at 0 V.
    pub layers: Vec<LayerInput>,
    /// Sheet charge density at each interface (C/m^2): none, or one fewer
    /// than the layers. Default none.
    pub sheet_charge: Option<Vec<Number>>,
}

/// One layer of `[stack_mc]`: its own lattice and permittivity.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StackMcLayerInput {
    /// Cell edge `a0` (m). Optional: the default is
    /// `frenkel::validation::SWEEP_A0`, which is `assumed`.
    pub a0: Option<Number>,
    /// Area `A` (m^2).
    pub area: Number,
    /// Thickness (m).
    pub thickness: Number,
    /// Relative permittivity (dimensionless).
    pub eps_r: Number,
    /// This layer's own rate law, with the keys and checks of the top-level
    /// `[rate_law]`. Absent: the layer uses `[rate_law]`.
    pub rate_law: Option<RateLawSection>,
    /// Barrier offset of the layer (eV): conduction input, needed with
    /// `[stack_mc.conduction]` unless `grading.barrier_offset` is given.
    pub barrier_offset: Option<Number>,
    /// Tunnelling mass (ratio to the free-electron mass): conduction input,
    /// needed with `[stack_mc.conduction]` unless `grading.mass_ratio` is
    /// given.
    pub mass_ratio: Option<Number>,
    /// Grading of the conduction quantities across the layer.
    pub grading: Option<GradingInput>,
}

/// A quantity varying across a layer as a quadratic in the fractional
/// position (`frenkel::conduction::Grading`): `start` at the face nearer the
/// electrode at `voltage`, `end` at the other, and `bow` the departure from
/// the straight line at the middle (default 0).
#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GradingKeys {
    /// Value at the first face of the layer.
    pub start: Number,
    /// Value at the last face of the layer.
    pub end: Number,
    /// Parabolic part. Default 0.
    pub bow: Option<Number>,
}

/// `[stack_mc].layers[i].grading`: the layer is expanded into `sub_pieces`
/// uniform sub-layers of the conduction stack (`frenkel::conduction::GradedLayer`).
/// A quantity not graded here is the layer's uniform one.
#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GradingInput {
    /// Number of uniform sub-layers, at least one.
    pub sub_pieces: u64,
    /// Grading of the barrier offset (eV).
    pub barrier_offset: Option<GradingKeys>,
    /// Grading of the tunnelling mass (ratio to the free-electron mass).
    pub mass_ratio: Option<GradingKeys>,
    /// Grading of the relative permittivity.
    pub eps_r: Option<GradingKeys>,
}

/// One conduction mechanism of `[stack_mc.conduction].mechanisms`.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct MechanismInput {
    /// `direct_tunnelling`, `poole_frenkel` or `trap_assisted_tunnelling`.
    pub kind: String,
    /// Direct tunnelling: Fermi energy of the electrodes (J).
    pub fermi_energy: Option<Number>,
    /// Direct tunnelling: transverse mass (kg).
    pub transverse_mass: Option<Number>,
    /// Direct tunnelling: energy-window cut-off, in `k_B T` above the
    /// cathode Fermi level. Given: the window is exact, the integral stops
    /// there and the summary reports whether the part above it was shown
    /// negligible. Absent: the window extends (adapts) until the omitted
    /// part is negligible. Finite and positive.
    pub window_kt: Option<Number>,
    /// Poole-Frenkel and trap-assisted: trap depth (J).
    pub trap_depth: Option<Number>,
    /// Poole-Frenkel: optical relative permittivity (dimensionless).
    pub optical_permittivity: Option<Number>,
    /// Poole-Frenkel: `mu N_c` (1/(V m s)).
    pub mobility_dos: Option<Number>,
    /// Poole-Frenkel: `coulomb_centre` (default) or `schottky`.
    pub lowering: Option<String>,
    /// Trap-assisted: attempt frequency (1/s).
    pub attempt_frequency: Option<Number>,
}

/// Image-force lowering of the barrier (`frenkel::conduction::ImageForce`).
#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ImageForceInput {
    /// Optical relative permittivity (dimensionless).
    pub optical_permittivity: Number,
    /// Number of piecewise-linear pieces of the lowered profile, at least
    /// 2. A numerical setting, not physics. Default
    /// [`DEFAULT_IMAGE_FORCE_PIECES`].
    pub pieces: Option<u64>,
}

/// Default pieces of the image-force profile: the order the library's own
/// convergence tests use (`tests/conduction_barrier.rs`). Not physics.
pub const DEFAULT_IMAGE_FORCE_PIECES: u64 = 120;

/// `[stack_mc.conduction]`: the conduction solve that feeds the laws. With
/// it the run solves the stack at the signed `stack_mc.voltage` once, and
/// every layer's field, the injected flux, the delivered energy and the
/// current density come from that solve (`frenkel::conduction::StackIv`).
/// Needs every layer's `barrier_offset` and `mass_ratio` (or their grading),
/// and one `a0` and `area` for the whole stack.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StackConductionInput {
    /// Pre-breakdown conduction mechanisms, at least one.
    pub mechanisms: Vec<MechanismInput>,
    /// Barrier shift (eV) of the electrode at the voltage and of the
    /// grounded one, in this order. Default `[0, 0]`.
    pub electrodes: Option<[Number; 2]>,
    /// Image force. Absent: off.
    pub image_force: Option<ImageForceInput>,
}

/// `[stack_mc]`: the layered-stack Monte Carlo (`frenkel::stack`, M8).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StackMcSection {
    /// Applied voltage (V) on the electrode before the first layer.
    pub voltage: Number,
    /// Temperature (K).
    pub temperature: Number,
    /// Censoring time (s). Absent: no end (`f64::INFINITY`).
    pub end_time: Option<Number>,
    /// Random seed (a TOML integer, so at most `2^63 - 1`).
    pub seed: u64,
    /// Number of samples, at least one.
    pub samples: u64,
    /// Index of the first sample. Default 0.
    pub first_sample: Option<u32>,
    /// Which cells touch, in every layer. Default `face`.
    pub neighbour_rule: Option<NeighbourRule>,
    /// Layers, from the electrode at `voltage` to the electrode at 0 V.
    pub layers: Vec<StackMcLayerInput>,
    /// The conduction solve. Absent: the fields are those of the uncharged
    /// stack and the laws get no flux or energy.
    pub conduction: Option<StackConductionInput>,
}

/// `[circuit]`: the stress delivered through a source resistance or a current
/// limit, and the spot that grows under it (M5, `frenkel::compliance`).
///
/// Every key is a number the caller states (a source or `assumed`); the
/// library has no default for any of them. With neither `series_resistance`
/// nor `compliance_current` the source is ideal and the section does
/// nothing. Needs `[lattice]` (the film's cells and thickness).
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CircuitSection {
    /// Series resistance `R_s` (ohm, > 0). Absent: none.
    pub series_resistance: Option<Number>,
    /// Compliance (current limit) `I_c` (A, > 0). Absent: a voltage drive.
    pub compliance_current: Option<Number>,
    /// Source voltage (V, > 0): the drive, or with a compliance the bound
    /// on the voltage across the film.
    pub voltage: Option<Number>,
    /// Temperature (K).
    pub temperature: Option<Number>,
    /// Relative permittivity of the film (dimensionless).
    pub eps_r: Option<Number>,
    /// Barrier offset of the film (eV).
    pub barrier_offset: Option<Number>,
    /// Effective mass of the film (ratio to the free-electron mass).
    pub mass_ratio: Option<Number>,
    /// Growth law `D0` (m^2/s).
    #[serde(rename = "D0")]
    pub d0: Option<Number>,
    /// Growth law activation energy `E_a` (J).
    #[serde(rename = "E_a")]
    pub e_a: Option<Number>,
    /// Growth law factor `f1` (dimensionless).
    pub f1: Option<Number>,
    /// Spot thermal resistance `R_th` (K/W).
    pub r_th: Option<Number>,
    /// Heat fraction `f2`, in (0, 1] (dimensionless).
    pub f2: Option<Number>,
    /// Contact mode count `N` (dimensionless).
    pub qpc_modes: Option<Number>,
    /// Contact barrier above the Fermi level (J).
    pub qpc_phi: Option<Number>,
    /// Contact transmission curvature (1/J).
    pub qpc_alpha: Option<Number>,
    /// Branch cut-off, in units of the conductance quantum.
    pub branch_cutoff: Option<Number>,
    /// Initial spot conductance (S).
    pub g_initial: Option<Number>,
    /// Growth time step (s).
    pub dt: Option<Number>,
    /// Number of growth steps, at least one.
    pub steps: Option<u64>,
    /// Ensemble: number of seeded spots (at least one). Absent: one spot.
    pub ensemble_samples: Option<u64>,
    /// Ensemble: seed of the percolation run whose breakdown paths the
    /// members grow on. Required with `ensemble_samples`.
    pub ensemble_seed: Option<u64>,
    /// Read bias (V, > 0) of the final spot's I-V; with `read_voltage_high`.
    pub read_voltage_low: Option<Number>,
    /// Re-stress bias (V, > 0) of the final spot's I-V.
    pub read_voltage_high: Option<Number>,
    /// Observation window `t_obs` (s), for the stop and the regime.
    pub t_obs: Option<Number>,
    /// Growth stops when `alpha t_obs` is below this (dimensionless).
    pub stop_eps: Option<Number>,
    /// Failure current `I_fail` (A).
    pub i_fail: Option<Number>,
    /// Failure before this fraction of `t_obs` is hard, in (0, 1).
    pub hard_fraction: Option<Number>,
    /// Spot temperature that flags the model as out of range (K).
    pub t_warn: Option<Number>,
    /// Spot current that flags the model as out of range (A).
    pub i_runaway: Option<Number>,
    /// Spot radius that flags the model as out of range (m).
    pub max_radius: Option<Number>,
}

impl CircuitSection {
    /// Every numeric key with its unit, in a fixed order. A key marked
    /// `true` is required once `series_resistance` or `compliance_current`
    /// is given.
    #[must_use]
    pub const fn entries(&self) -> [(&'static str, &'static str, bool, Option<Number>); 25] {
        [
            ("series_resistance", "ohm", false, self.series_resistance),
            ("compliance_current", "A", false, self.compliance_current),
            ("voltage", "V", true, self.voltage),
            ("temperature", "K", true, self.temperature),
            ("eps_r", "1", true, self.eps_r),
            ("barrier_offset", "eV", true, self.barrier_offset),
            ("mass_ratio", "1", true, self.mass_ratio),
            ("D0", "m^2/s", true, self.d0),
            ("E_a", "J", true, self.e_a),
            ("f1", "1", true, self.f1),
            ("r_th", "K/W", true, self.r_th),
            ("f2", "1", true, self.f2),
            ("qpc_modes", "1", true, self.qpc_modes),
            ("qpc_phi", "J", true, self.qpc_phi),
            ("qpc_alpha", "1/J", true, self.qpc_alpha),
            ("branch_cutoff", "1", true, self.branch_cutoff),
            ("g_initial", "S", true, self.g_initial),
            ("dt", "s", true, self.dt),
            ("t_obs", "s", true, self.t_obs),
            ("stop_eps", "1", true, self.stop_eps),
            ("i_fail", "A", true, self.i_fail),
            ("hard_fraction", "1", true, self.hard_fraction),
            ("t_warn", "K", true, self.t_warn),
            ("i_runaway", "A", true, self.i_runaway),
            ("max_radius", "m", true, self.max_radius),
        ]
    }

    /// True if the source is not ideal, so the spot is grown.
    #[must_use]
    pub const fn is_active(&self) -> bool {
        self.series_resistance.is_some() || self.compliance_current.is_some()
    }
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
    /// `[low_tail]`.
    pub low_tail: Option<LowTailSection>,
    /// `[uncertainty]`: declared uncertainty of the `[low_tail]` inputs.
    pub uncertainty: Option<UncertaintySection>,
    /// `[rate_law]`.
    pub rate_law: Option<RateLawSection>,
    /// `[stress]`.
    pub stress: Option<StressSection>,
    /// `[integrator]`.
    pub integrator: Option<IntegratorSection>,
    /// `[initial_defects]`, with `[integrator]`.
    pub initial_defects: Option<InitialDefectsSection>,
    /// `[radiation]`, with `[integrator]`; not together with `[initial_defects]`.
    pub radiation: Option<RadiationSection>,
    /// `[stack]`.
    pub stack: Option<StackSection>,
    /// `[stack_mc]`.
    pub stack_mc: Option<StackMcSection>,
    /// `[circuit]`.
    pub circuit: Option<CircuitSection>,
}

fn names<T: Copy>(all: &[T], name: fn(T) -> &'static str) -> String {
    all.iter().map(|&v| name(v)).collect::<Vec<_>>().join(", ")
}

fn parse_law(law: Option<&str>) -> Result<LawName, CliError> {
    parse_law_in("rate_law", law)
}

/// [`parse_law`] for the rate-law table at `section` (`rate_law` or a
/// layer's own).
fn parse_law_in(section: &str, law: Option<&str>) -> Result<LawName, CliError> {
    let law = law.ok_or_else(|| {
        CliError::Invalid(format!(
            "`{section}.law` is required; supported laws: {}",
            names(&LawName::ALL, LawName::name)
        ))
    })?;
    LawName::ALL
        .into_iter()
        .find(|l| l.name() == law)
        .ok_or_else(|| {
            CliError::Invalid(format!(
                "`{section}.law = \"{law}\"` is not supported; supported laws: {}",
                names(&LawName::ALL, LawName::name)
            ))
        })
}

/// The key and number checks of a rate-law table at `section`.
fn check_rate_law_section(section: &str, r: &RateLawSection, law: LawName) -> Result<(), CliError> {
    let present: Vec<(&str, bool)> = r.entries().iter().map(|e| (e.0, e.2.is_some())).collect();
    check_keys(section, "law", law.name(), &present, law.keys(), &[])?;
    for (key, _, n) in r.entries() {
        if let Some(n) = n {
            check_number(&format!("{section}.{key}"), n)?;
        }
    }
    Ok(())
}

fn parse_mode(mode: Option<&str>) -> Result<StressMode, CliError> {
    let mode = mode.ok_or_else(|| {
        CliError::Invalid(format!(
            "`stress.mode` is required; supported modes: {}",
            names(&StressMode::ALL, StressMode::name)
        ))
    })?;
    StressMode::ALL
        .into_iter()
        .find(|m| m.name() == mode)
        .ok_or_else(|| {
            CliError::Invalid(format!(
                "`stress.mode = \"{mode}\"` is not supported; supported modes: {}",
                names(&StressMode::ALL, StressMode::name)
            ))
        })
}

/// Checks the keys present in a section against the ones that apply.
/// `present` lists every optional key of the section with whether it is
/// given; `applies` the keys of the chosen variant, `true` if required;
/// `always` keys that apply to every variant.
fn check_keys(
    section: &str,
    selector: &str,
    choice: &str,
    present: &[(&str, bool)],
    applies: &[(&str, bool)],
    always: &[&str],
) -> Result<(), CliError> {
    for &(key, required) in applies {
        if required && !present.iter().any(|&(k, p)| k == key && p) {
            return Err(CliError::Invalid(format!(
                "`{section}.{key}` is required when `{section}.{selector} = \"{choice}\"`"
            )));
        }
    }
    for &(key, given) in present {
        if given && !always.contains(&key) && !applies.iter().any(|&(k, _)| k == key) {
            return Err(CliError::Invalid(format!(
                "`{section}.{key}` does not apply when `{section}.{selector} = \"{choice}\"`"
            )));
        }
    }
    Ok(())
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
        self.validate_integrator()?;
        if self.percolation.is_none()
            && self.weibull.is_none()
            && self.integrator.is_none()
            && self.stack.is_none()
            && self.stack_mc.is_none()
            && self.circuit.is_none()
            && self.low_tail.is_none()
        {
            return Err(CliError::Invalid(
                "nothing to run: give [percolation], [integrator], [stack_mc], [weibull], \
                 [circuit], [stack] and/or [low_tail]"
                    .into(),
            ));
        }
        if self.percolation.is_some() && self.integrator.is_some() {
            return Err(CliError::Invalid(
                "[percolation] and [integrator] cannot be combined: \
                 samples.csv holds one table, one row per sample"
                    .into(),
            ));
        }
        let uses_lattice = self.percolation.is_some()
            || self.integrator.is_some()
            || self.circuit.is_some()
            || self
                .low_tail
                .as_ref()
                .is_some_and(|l| l.method() == LowTailMethod::MultilevelSplitting);
        if uses_lattice != self.lattice.is_some() {
            return Err(CliError::Invalid(
                "[lattice] and [percolation] (or [integrator] or [circuit]) go together: \
                 give both or neither"
                    .into(),
            ));
        }
        if let Some(c) = &self.circuit {
            Self::validate_circuit(c)?;
        }
        if let Some(s) = &self.stack {
            check_number("stack.voltage", s.voltage)?;
            for (i, l) in s.layers.iter().enumerate() {
                check_number(&format!("stack.layers[{i}].thickness"), l.thickness)?;
                check_number(&format!("stack.layers[{i}].eps_r"), l.eps_r)?;
            }
            for (j, &q) in s.sheet_charge.iter().flatten().enumerate() {
                check_number(&format!("stack.sheet_charge[{j}]"), q)?;
            }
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
            if w.samples.is_some() && (self.integrator.is_some() || self.stack_mc.is_some()) {
                return Err(CliError::Invalid(
                    "weibull.samples cannot be combined with [integrator] or [stack_mc]: \
                     samples.csv holds one table, one row per sample"
                        .into(),
                ));
            }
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
        if let Some(l) = &self.low_tail {
            self.validate_low_tail(l)?;
        }
        if let Some(u) = &self.uncertainty {
            self.validate_uncertainty(u)?;
        }
        Ok(())
    }

    fn validate_uncertainty(&self, u: &UncertaintySection) -> Result<(), CliError> {
        if let Some(q) = u.anchor_quantile.filter(|q| !(*q > 0.0 && *q < 1.0)) {
            return Err(CliError::Invalid(format!(
                "uncertainty.anchor_quantile must be in (0, 1), got {q}"
            )));
        }
        for (key, r) in [("area-ratio", &u.area_ratio), ("time", &u.time)] {
            let Some(r) = r else { continue };
            let Some(v) = r.relative_sigma else {
                return Err(CliError::Invalid(format!(
                    "uncertainty.{key} needs relative_sigma"
                )));
            };
            if !v.is_finite() || v < 0.0 {
                return Err(CliError::Invalid(format!(
                    "uncertainty.{key}.relative_sigma must be finite and >= 0, got {v}"
                )));
            }
        }
        if let Some(s) = &u.extension_slope {
            if s.sigma.is_none() && s.alternatives.is_none() {
                return Err(CliError::Invalid(
                    "uncertainty.extension-slope needs sigma and/or alternatives".into(),
                ));
            }
            if let Some(v) = s.sigma.filter(|v| !v.is_finite() || *v < 0.0) {
                return Err(CliError::Invalid(format!(
                    "uncertainty.extension-slope.sigma must be finite and >= 0, got {v}"
                )));
            }
            if let Some(alts) = &s.alternatives {
                if alts.is_empty() {
                    return Err(CliError::Invalid(
                        "uncertainty.extension-slope.alternatives is empty: give at least one \
                         { value, source }"
                            .into(),
                    ));
                }
                for (i, a) in alts.iter().enumerate() {
                    match a.value {
                        Some(v) if v.is_finite() && v > 0.0 => {}
                        Some(v) => {
                            return Err(CliError::Invalid(format!(
                                "uncertainty.extension-slope.alternatives[{i}].value must be \
                                 positive and finite, got {v}"
                            )))
                        }
                        None => {
                            return Err(CliError::Invalid(format!(
                                "uncertainty.extension-slope.alternatives[{i}] needs value"
                            )))
                        }
                    }
                    if a.source.as_deref().is_none_or(|t| t.trim().is_empty()) {
                        return Err(CliError::Invalid(format!(
                            "uncertainty.extension-slope.alternatives[{i}] needs a non-empty source"
                        )));
                    }
                }
            }
        }
        Ok(())
    }

    fn validate_low_tail(&self, l: &LowTailSection) -> Result<(), CliError> {
        match l.method() {
            LowTailMethod::WeibullAnalytic => Self::validate_low_tail_analytic(self, l),
            LowTailMethod::MultilevelSplitting => Self::validate_low_tail_splitting(self, l),
        }
    }

    fn validate_low_tail_splitting(&self, l: &LowTailSection) -> Result<(), CliError> {
        for (key, present) in [
            ("time", l.time.is_some()),
            ("area_ratio", l.area_ratio.is_some()),
            ("thickness", l.thickness.is_some()),
            ("layers", l.layers.is_some()),
        ] {
            if present {
                return Err(CliError::Invalid(format!(
                    "low_tail.{key} applies to method = \"weibull-analytic\" only: \
                     multilevel-splitting works in defects on the [lattice]"
                )));
            }
        }
        if l.seed.is_none() || l.defects.is_none() {
            return Err(CliError::Invalid(
                "method = \"multilevel-splitting\" needs low_tail.seed and low_tail.defects".into(),
            ));
        }
        if self.lattice.is_none() {
            return Err(CliError::Invalid(
                "method = \"multilevel-splitting\" needs [lattice]".into(),
            ));
        }
        Ok(())
    }

    fn validate_low_tail_analytic(&self, l: &LowTailSection) -> Result<(), CliError> {
        for (key, present) in [
            ("seed", l.seed.is_some()),
            ("defects", l.defects.is_some()),
            ("roots", l.roots.is_some()),
            ("particles", l.particles.is_some()),
            ("levels", l.levels.is_some()),
        ] {
            if present {
                return Err(CliError::Invalid(format!(
                    "low_tail.{key} applies to method = \"multilevel-splitting\" only"
                )));
            }
        }
        let Some(time) = l.time else {
            return Err(CliError::Invalid(
                "method = \"weibull-analytic\" needs low_tail.time".into(),
            ));
        };
        let Some(w) = self.weibull.as_ref().filter(|w| w.samples.is_some()) else {
            return Err(CliError::Invalid(
                "[low_tail] needs [weibull] with `samples`: it extrapolates the fit of your data"
                    .into(),
            ));
        };
        if w.quantity.is_some_and(|q| q != Quantity::TBd) {
            return Err(CliError::Invalid(
                "[low_tail] needs weibull.quantity = \"t_BD\": `time` is a time".into(),
            ));
        }
        for (key, v) in [
            ("time", Some(time)),
            ("area_ratio", l.area_ratio),
            ("thickness", l.thickness),
        ] {
            if let Some(v) = v.filter(|v| !v.is_finite() || *v <= 0.0) {
                return Err(CliError::Invalid(format!(
                    "low_tail.{key} must be positive and finite, got {v}"
                )));
            }
        }
        if l.layers == Some(0) {
            return Err(CliError::Invalid(
                "low_tail.layers must be at least 1".into(),
            ));
        }
        Ok(())
    }
}

impl Input {
    /// `[integrator]`, `[rate_law]` and `[stress]`: all three or none, and
    /// the keys of the chosen law and mode.
    fn validate_integrator(&self) -> Result<(), CliError> {
        if let Some(m) = &self.stack_mc {
            self.validate_stack_mc(m)?;
        } else {
            let given = [
                ("[integrator]", self.integrator.is_some()),
                ("[rate_law]", self.rate_law.is_some()),
                ("[stress]", self.stress.is_some()),
            ];
            if given.iter().any(|g| g.1) {
                if let Some((name, _)) = given.iter().find(|g| !g.1) {
                    return Err(CliError::Invalid(format!(
                        "[integrator], [rate_law] and [stress] go together: {name} is missing"
                    )));
                }
            }
        }
        if let Some(d) = &self.initial_defects {
            if self.integrator.is_none() || self.stack_mc.is_some() {
                return Err(CliError::Invalid(
                    "[initial_defects] goes with [integrator] (not [stack_mc])".into(),
                ));
            }
            d.to_library()?;
        }
        if let Some(r) = &self.radiation {
            if self.integrator.is_none() || self.stack_mc.is_some() {
                return Err(CliError::Invalid(
                    "[radiation] goes with [integrator] (not [stack_mc])".into(),
                ));
            }
            if self.initial_defects.is_some() {
                return Err(CliError::Invalid(
                    "[radiation] and [initial_defects] are both starting populations; give one"
                        .into(),
                ));
            }
            r.to_library()?;
        }
        if let Some(i) = &self.integrator {
            if i.samples == 0 {
                return Err(CliError::Invalid(
                    "integrator.samples must be at least 1".into(),
                ));
            }
        }
        if let Some(r) = &self.rate_law {
            let law = parse_law(r.law.as_deref())?;
            check_rate_law_section("rate_law", r, law)?;
            if law == LawName::InjectionEnergy && self.stack_mc.is_none() {
                return Err(CliError::Invalid(
                    "`rate_law.law = \"injection_energy\"` runs in [stack_mc] only: it reads \
                     the flux and the energy of [stack_mc.conduction]"
                        .into(),
                ));
            }
        }
        if let Some(s) = &self.stress {
            let mode = parse_mode(s.mode.as_deref())?;
            let scalars = [
                ("temperature", s.temperature),
                ("current_density", s.current_density),
                ("voltage", s.voltage),
                ("v0", s.v0),
                ("ramp_rate", s.ramp_rate),
                ("period", s.period),
                ("duty", s.duty),
                ("v_on", s.v_on),
                ("v_off", s.v_off),
                ("horizon", s.horizon),
                ("on", s.on),
                ("off", s.off),
                ("v_first", s.v_first),
                ("v_step", s.v_step),
                ("v_max", s.v_max),
                ("v_read", s.v_read),
                ("threshold", s.threshold),
                ("delay", s.delay),
            ];
            let mut present: Vec<(&str, bool)> =
                scalars.iter().map(|(k, n)| (*k, n.is_some())).collect();
            present.push(("segments", s.segments.is_some()));
            present.push(("cap", s.cap.is_some()));
            present.push(("termination", s.termination.is_some()));
            if s.temperature.is_none() {
                return Err(CliError::Invalid("`stress.temperature` is required".into()));
            }
            check_keys(
                "stress",
                "mode",
                mode.name(),
                &present,
                mode.keys(),
                &["temperature", "current_density"],
            )?;
            // The loop emits its own segments, which set no current density.
            if mode == StressMode::ClosedLoop && s.current_density.is_some() {
                return Err(CliError::Invalid(
                    "`stress.current_density` does not apply when \
                     `stress.mode = \"closed_loop\"`"
                        .into(),
                ));
            }
            // `PulsedStress` sets no current density, so there is no `Q_BD`.
            if mode == StressMode::Pulsed && s.current_density.is_some() {
                return Err(CliError::Invalid(
                    "`stress.current_density` does not apply when `stress.mode = \"pulsed\"`"
                        .into(),
                ));
            }
            for (key, n) in scalars {
                if let Some(n) = n {
                    check_number(&format!("stress.{key}"), n)?;
                }
            }
            if let Some(segments) = &s.segments {
                validate_segments(segments)?;
            }
            if mode == StressMode::ClosedLoop {
                self.validate_closed_loop(s)?;
            }
        }
        Ok(())
    }
}

/// The values of `termination`.
const TERMINATIONS: [&str; 2] = ["end_of_pulse", "after_crossing"];

impl Input {
    /// `stress.mode = "closed_loop"`: the termination rule and its delay,
    /// the cap, and the sections the read current is built from.
    fn validate_closed_loop(&self, s: &StressSection) -> Result<(), CliError> {
        let termination = s.termination.as_deref().unwrap_or(TERMINATIONS[0]);
        if !TERMINATIONS.contains(&termination) {
            return Err(CliError::Invalid(format!(
                "unknown `stress.termination` \"{termination}\"; supported: {}",
                TERMINATIONS.join(", ")
            )));
        }
        match (termination == "after_crossing", s.delay.is_some()) {
            (true, false) => {
                return Err(CliError::Invalid(
                    "`stress.delay` is required when `stress.termination = \"after_crossing\"`"
                        .into(),
                ))
            }
            (false, true) => {
                return Err(CliError::Invalid(
                    "`stress.delay` does not apply when `stress.termination = \"end_of_pulse\"`"
                        .into(),
                ))
            }
            _ => {}
        }
        // The loop's pulse count: `cap` pulses are integrated one prefix at a
        // time (`docs/design/m9-closed-loop.md`, section 7), and the sample
        // table holds the pulse count as a `u32`.
        match s.cap {
            Some(0) => return Err(CliError::Invalid("`stress.cap` must be at least 1".into())),
            Some(c) if u32::try_from(c).is_err() => {
                return Err(CliError::Invalid(format!(
                    "`stress.cap` {c} is too large (at most {})",
                    u32::MAX
                )))
            }
            _ => {}
        }
        // The read current is that of the `[circuit]` stack and spot.
        if !self.circuit.as_ref().is_some_and(CircuitSection::is_active) {
            return Err(CliError::Invalid(
                "`stress.mode = \"closed_loop\"` reads the current of the [circuit] stack \
                 and spot: give [circuit] with `series_resistance` or `compliance_current`"
                    .into(),
            ));
        }
        Ok(())
    }

    /// `[circuit]`: the keys, and the signs and ranges the library would
    /// refuse with a less specific message.
    fn validate_circuit(c: &CircuitSection) -> Result<(), CliError> {
        for (key, _, required, n) in c.entries() {
            if let Some(n) = n {
                check_number(&format!("circuit.{key}"), n)?;
            } else if required && c.is_active() {
                return Err(CliError::Invalid(format!(
                    "`circuit.{key}` is required when `circuit.series_resistance` or \
                     `circuit.compliance_current` is given"
                )));
            }
        }
        if c.steps.is_none() && c.is_active() {
            return Err(CliError::Invalid(
                "`circuit.steps` is required when `circuit.series_resistance` or \
                 `circuit.compliance_current` is given"
                    .into(),
            ));
        }
        if c.steps == Some(0) {
            return Err(CliError::Invalid("circuit.steps must be at least 1".into()));
        }
        if c.ensemble_samples.is_some() != c.ensemble_seed.is_some() {
            return Err(CliError::Invalid(
                "`circuit.ensemble_samples` and `circuit.ensemble_seed` go together".into(),
            ));
        }
        if c.ensemble_samples == Some(0) {
            return Err(CliError::Invalid(
                "circuit.ensemble_samples must be at least 1".into(),
            ));
        }
        if c.read_voltage_low.is_some() != c.read_voltage_high.is_some() {
            return Err(CliError::Invalid(
                "`circuit.read_voltage_low` and `circuit.read_voltage_high` go together".into(),
            ));
        }
        if c.read_voltage_low.is_some() && c.ensemble_samples.is_none() {
            return Err(CliError::Invalid(
                "the read-out needs `circuit.ensemble_samples` (it is taken from the median member)"
                    .into(),
            ));
        }
        for (key, n) in [
            ("read_voltage_low", c.read_voltage_low),
            ("read_voltage_high", c.read_voltage_high),
        ] {
            if let Some(n) = n {
                check_number(&format!("circuit.{key}"), n)?;
            }
        }
        for (key, n) in [
            ("read_voltage_low", c.read_voltage_low),
            ("read_voltage_high", c.read_voltage_high),
            ("series_resistance", c.series_resistance),
            ("compliance_current", c.compliance_current),
        ] {
            if n.is_some_and(|n| n.value <= 0.0) {
                return Err(CliError::Invalid(format!(
                    "circuit.{key} must be positive (leave it out for none)"
                )));
            }
        }
        Ok(())
    }
}

impl Input {
    /// `[stack_mc]` has its own lattices and no stress, so it excludes the
    /// sections that would make a second per-sample table, and needs a law
    /// that does not depend on one thickness.
    fn validate_stack_mc(&self, m: &StackMcSection) -> Result<(), CliError> {
        for (name, present) in [
            ("[lattice]", self.lattice.is_some()),
            ("[percolation]", self.percolation.is_some()),
            ("[integrator]", self.integrator.is_some()),
            ("[stress]", self.stress.is_some()),
        ] {
            if present {
                return Err(CliError::Invalid(format!(
                    "[stack_mc] cannot be combined with {name}: it has its own layers and \
                     a constant voltage, and samples.csv holds one table, one row per sample"
                )));
            }
        }
        let Some(r) = &self.rate_law else {
            return Err(CliError::Invalid(
                "[stack_mc] needs [rate_law]: it is missing".into(),
            ));
        };
        if parse_law(r.law.as_deref())? == LawName::PowerLaw {
            return Err(CliError::Invalid(
                "`rate_law.law = \"power_law\"` does not apply to [stack_mc]: the power law \
                 is evaluated at one oxide thickness and a stack has several; use \
                 thermochemical_e or one_over_e"
                    .into(),
            ));
        }
        if m.samples == 0 {
            return Err(CliError::Invalid(
                "stack_mc.samples must be at least 1".into(),
            ));
        }
        if m.layers.is_empty() {
            return Err(CliError::Invalid(
                "`stack_mc.layers` needs at least one layer".into(),
            ));
        }
        check_number("stack_mc.voltage", m.voltage)?;
        // The layer fields are the signed solution of the stack, and the
        // field-driven laws read them as magnitudes. A stack with no electrode
        // work functions, charge or polarity-dependent law is symmetric in the
        // sign of the voltage, so the sign carries no physics: refuse it
        // instead of returning a different, wrong answer (#466). With
        // `[stack_mc.conduction]` the electrode offsets and the built-in field
        // come from the conduction solve and the sign is physical (#467).
        if m.conduction.is_none() && m.voltage.value < 0.0 {
            return Err(CliError::Invalid(
                "stack_mc.voltage must not be negative: the stack has no polarity-dependent \
                 input, so give the magnitude of the voltage"
                    .into(),
            ));
        }
        check_number("stack_mc.temperature", m.temperature)?;
        if let Some(t) = m.end_time {
            check_number("stack_mc.end_time", t)?;
            if t.value <= 0.0 {
                return Err(CliError::Invalid(
                    "stack_mc.end_time must be positive".into(),
                ));
            }
        }
        for (i, l) in m.layers.iter().enumerate() {
            if let Some(own) = &l.rate_law {
                let section = format!("stack_mc.layers[{i}].rate_law");
                let law = parse_law_in(&section, own.law.as_deref())?;
                if law == LawName::PowerLaw {
                    return Err(CliError::Invalid(format!(
                        "`{section}.law = \"power_law\"` does not apply to [stack_mc]: the \
                         power law is evaluated at one oxide thickness and a stack has \
                         several; use thermochemical_e or one_over_e"
                    )));
                }
                check_rate_law_section(&section, own, law)?;
            }
            for (key, n) in [
                ("a0", l.a0),
                ("area", Some(l.area)),
                ("thickness", Some(l.thickness)),
                ("eps_r", Some(l.eps_r)),
            ] {
                if let Some(n) = n {
                    check_number(&format!("stack_mc.layers[{i}].{key}"), n)?;
                }
            }
        }
        self.validate_stack_conduction(m)
    }

    /// The conduction keys of `[stack_mc]`, and the laws that need them.
    fn validate_stack_conduction(&self, m: &StackMcSection) -> Result<(), CliError> {
        let top = parse_law(self.rate_law.as_ref().and_then(|r| r.law.as_deref()))?;
        let law_of = |i: usize| -> Result<LawName, CliError> {
            match &m.layers[i].rate_law {
                Some(own) => parse_law_in(
                    &format!("stack_mc.layers[{i}].rate_law"),
                    own.law.as_deref(),
                ),
                None => Ok(top),
            }
        };
        let Some(c) = &m.conduction else {
            for (i, l) in m.layers.iter().enumerate() {
                for (key, given) in [
                    ("barrier_offset", l.barrier_offset.is_some()),
                    ("mass_ratio", l.mass_ratio.is_some()),
                    ("grading", l.grading.is_some()),
                ] {
                    if given {
                        return Err(CliError::Invalid(format!(
                            "stack_mc.layers[{i}].{key} is a conduction input: add \
                             [stack_mc.conduction] or remove it"
                        )));
                    }
                }
                if law_of(i)? == LawName::InjectionEnergy {
                    return Err(CliError::Invalid(format!(
                        "stack_mc.layers[{i}]: `injection_energy` reads the flux and the \
                         energy of the conduction solve: add [stack_mc.conduction]"
                    )));
                }
            }
            return Ok(());
        };
        if c.mechanisms.is_empty() {
            return Err(CliError::Invalid(
                "`stack_mc.conduction.mechanisms` needs at least one mechanism".into(),
            ));
        }
        for (j, mech) in c.mechanisms.iter().enumerate() {
            validate_mechanism(&format!("stack_mc.conduction.mechanisms[{j}]"), mech)?;
        }
        if let Some(e) = &c.electrodes {
            for (k, n) in e.iter().enumerate() {
                check_number(&format!("stack_mc.conduction.electrodes[{k}]"), *n)?;
            }
        }
        if let Some(f) = &c.image_force {
            check_number(
                "stack_mc.conduction.image_force.optical_permittivity",
                f.optical_permittivity,
            )?;
            if f.optical_permittivity.value <= 0.0 {
                return Err(CliError::Invalid(
                    "stack_mc.conduction.image_force.optical_permittivity must be positive".into(),
                ));
            }
            if f.pieces.is_some_and(|p| p < 2) {
                return Err(CliError::Invalid(
                    "stack_mc.conduction.image_force.pieces must be at least 2".into(),
                ));
            }
        }
        for (i, l) in m.layers.iter().enumerate() {
            let here = format!("stack_mc.layers[{i}]");
            for (key, n) in [
                ("barrier_offset", l.barrier_offset),
                ("mass_ratio", l.mass_ratio),
            ] {
                if let Some(n) = n {
                    check_number(&format!("{here}.{key}"), n)?;
                }
            }
            let graded = |f: fn(&GradingInput) -> Option<GradingKeys>| {
                l.grading.as_ref().and_then(f).is_some()
            };
            for (key, uniform, graded) in [
                (
                    "barrier_offset",
                    l.barrier_offset.is_some(),
                    graded(|g| g.barrier_offset),
                ),
                (
                    "mass_ratio",
                    l.mass_ratio.is_some(),
                    graded(|g| g.mass_ratio),
                ),
            ] {
                if uniform == graded {
                    return Err(CliError::Invalid(format!(
                        "{here}: give exactly one of `{key}` and `grading.{key}` with \
                         [stack_mc.conduction]"
                    )));
                }
            }
            if let Some(g) = &l.grading {
                if g.sub_pieces == 0 {
                    return Err(CliError::Invalid(format!(
                        "{here}.grading.sub_pieces must be at least 1"
                    )));
                }
                for (key, k) in [
                    ("barrier_offset", g.barrier_offset),
                    ("mass_ratio", g.mass_ratio),
                    ("eps_r", g.eps_r),
                ] {
                    if let Some(k) = k {
                        for (part, n) in [
                            ("start", Some(k.start)),
                            ("end", Some(k.end)),
                            ("bow", k.bow),
                        ] {
                            if let Some(n) = n {
                                check_number(&format!("{here}.grading.{key}.{part}"), n)?;
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

/// The keys of one `[stack_mc.conduction].mechanisms` entry at `path`.
fn validate_mechanism(path: &str, m: &MechanismInput) -> Result<(), CliError> {
    let (needed, allowed): (&[&str], &[&str]) = match m.kind.as_str() {
        "direct_tunnelling" => (
            &["fermi_energy", "transverse_mass"],
            &["fermi_energy", "transverse_mass", "window_kt"],
        ),
        "poole_frenkel" => (
            &["trap_depth", "optical_permittivity", "mobility_dos"],
            &[
                "trap_depth",
                "optical_permittivity",
                "mobility_dos",
                "lowering",
            ],
        ),
        "trap_assisted_tunnelling" => (
            &["trap_depth", "attempt_frequency"],
            &["trap_depth", "attempt_frequency"],
        ),
        other => {
            return Err(CliError::Invalid(format!(
                "`{path}.kind = \"{other}\"` is not supported; supported kinds: \
                 direct_tunnelling, poole_frenkel, trap_assisted_tunnelling"
            )))
        }
    };
    let given = [
        ("fermi_energy", m.fermi_energy),
        ("transverse_mass", m.transverse_mass),
        ("window_kt", m.window_kt),
        ("trap_depth", m.trap_depth),
        ("optical_permittivity", m.optical_permittivity),
        ("mobility_dos", m.mobility_dos),
        ("attempt_frequency", m.attempt_frequency),
    ];
    for (key, n) in given {
        match (n, allowed.contains(&key), needed.contains(&key)) {
            (Some(_), false, _) => {
                return Err(CliError::Invalid(format!(
                    "`{path}.{key}` does not apply to `{}`",
                    m.kind
                )))
            }
            (None, _, true) => {
                return Err(CliError::Invalid(format!(
                    "`{path}.{key}` is required by `{}`",
                    m.kind
                )))
            }
            (Some(n), _, _) => check_number(&format!("{path}.{key}"), n)?,
            (None, _, false) => {}
        }
    }
    // `check_number` already refused a non-finite value; only a
    // `direct_tunnelling` entry can still be here with `window_kt` given.
    if let Some(n) = m.window_kt {
        if n.value <= 0.0 {
            return Err(CliError::Invalid(format!(
                "`{path}.window_kt` must be finite and positive"
            )));
        }
        // A cut-off is a numerical choice, not a measured quantity, so it
        // has no meaningful uncertainty; refusing beats accepting and
        // dropping it (issue #584).
        if n.uncertainty.is_some() {
            return Err(CliError::Invalid(format!(
                "`{path}.window_kt` takes a bare number: a cut-off has no meaningful uncertainty"
            )));
        }
    }
    match (m.lowering.as_deref(), m.kind.as_str()) {
        (None, _) => Ok(()),
        (Some("coulomb_centre" | "schottky"), "poole_frenkel") => Ok(()),
        (Some(_), "poole_frenkel") => Err(CliError::Invalid(format!(
            "`{path}.lowering` is `coulomb_centre` or `schottky`"
        ))),
        (Some(_), _) => Err(CliError::Invalid(format!(
            "`{path}.lowering` does not apply to `{}`",
            m.kind
        ))),
    }
}

fn validate_segments(segments: &[SegmentInput]) -> Result<(), CliError> {
    if segments.is_empty() {
        return Err(CliError::Invalid(
            "`stress.segments` needs at least one segment".into(),
        ));
    }
    validate_entries("stress.segments", segments, true)
}

/// `last` is true when the final entry of `entries` is the last segment of
/// the whole schedule.
fn validate_entries(path: &str, entries: &[SegmentInput], last: bool) -> Result<(), CliError> {
    let final_index = entries.len() - 1;
    for (i, seg) in entries.iter().enumerate() {
        let here = format!("{path}[{i}]");
        let key = |k: &str| format!("{here}.{k}");
        let is_last = last && i == final_index;
        if let Some(r) = seg.repeat {
            check_number(&key("repeat"), r)?;
            if !(r.value >= 1.0 && r.value.fract() == 0.0 && r.value <= 9.0e15) {
                return Err(CliError::Invalid(format!(
                    "`{}` must be a positive integer",
                    key("repeat")
                )));
            }
        }
        if let Some(group) = &seg.segments {
            if let Some(k) = [
                ("duration", seg.duration),
                ("start", seg.start),
                ("end", seg.end),
                ("rate", seg.rate),
                ("temperature", seg.temperature),
            ]
            .iter()
            .find_map(|(k, n)| n.is_some().then_some(*k))
            {
                return Err(CliError::Invalid(format!(
                    "`{}` does not apply to a group (an entry with `segments`)",
                    key(k)
                )));
            }
            if group.is_empty() {
                return Err(CliError::Invalid(format!(
                    "`{}` needs at least one segment",
                    key("segments")
                )));
            }
            validate_entries(&key("segments"), group, is_last)?;
            continue;
        }
        if seg.start.is_none() {
            return Err(CliError::Invalid(format!(
                "`{}` is required for a segment",
                key("start")
            )));
        }
        if seg.duration.is_none() && !is_last {
            return Err(CliError::Invalid(format!(
                "`{}` is required: only the last segment may omit it and run until breakdown",
                key("duration")
            )));
        }
        if seg.end.is_some() && seg.rate.is_some() {
            return Err(CliError::Invalid(format!(
                "`{}` and `{}` cannot both be given",
                key("end"),
                key("rate")
            )));
        }
        for (k, n) in [
            ("duration", seg.duration),
            ("start", seg.start),
            ("end", seg.end),
            ("rate", seg.rate),
            ("temperature", seg.temperature),
        ] {
            if let Some(n) = n {
                check_number(&key(k), n)?;
            }
        }
    }
    Ok(())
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

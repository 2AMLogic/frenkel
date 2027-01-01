//! `Input::parse` and the validation of the `schema_version = 1` sections
//! of `frenkel-cli run`.
//!
//! [`Input::parse`] reads `schema_version` before the rest, so a file of an
//! unknown version reports that and not a key of another schema, then
//! deserialises the whole file and checks it: the keys that apply to the
//! chosen law, mode and method, the section combinations the schema refuses,
//! and that every number is finite and in range. The section types it reads
//! stay in [`super::Input`] and beside it; only `parse` is public, and
//! nothing else here is a path of the crate.

use frenkel::kinetics::sqrt_e::IonFlux;
use frenkel::stats::model_selection::FitError;
use frenkel::stats::projection_profile::FRACTION_SUM_TOL;
use serde::Deserialize;

use crate::error::CliError;

use super::{
    CircuitSection, CircuitSpotLaw, DoseSource, FrequencyTermSection, GapGeometryKind, GapSection,
    GradingInput, GradingKeys, Input, IntegratorSection, IntegratorTable, LawName, LowTailMethod,
    LowTailSection, MechanismInput, MixtureScalingSection, MixtureSection, Number,
    PopulationSection, ProfileLevel, ProjectionSection, Quantity, RateLawSection, RatingSection,
    SegmentInput, StackGeometry, StackMcLayerInput, StackMcSection, StackSection, StressMode,
    StressSection, UncertaintySection, ValueUncertainty, SUPPORTED_VERSIONS,
};

fn names<T: Copy>(all: &[T], name: fn(T) -> &'static str) -> String {
    all.iter().map(|&v| name(v)).collect::<Vec<_>>().join(", ")
}

pub(super) fn parse_law(law: Option<&str>) -> Result<LawName, CliError> {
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
    if r.ion_flux.is_some() && law != LawName::SqrtE {
        return Err(CliError::Invalid(format!(
            "`{section}.ion_flux` does not apply when `{section}.law = \"{}\"`",
            law.name()
        )));
    }
    parse_ion_flux(section, r.ion_flux.as_deref())?;
    for (key, _, n) in r.entries() {
        if let Some(n) = n {
            check_number(&format!("{section}.{key}"), n)?;
        }
    }
    Ok(())
}

/// The value of `{section}.ion_flux`, Schottky when the key is absent.
pub(crate) fn parse_ion_flux(section: &str, flux: Option<&str>) -> Result<IonFlux, CliError> {
    let flux = flux.unwrap_or("schottky");
    let all = [IonFlux::Schottky, IonFlux::PooleFrenkel];
    all.into_iter()
        .find(|&f| ion_flux_name(f) == flux)
        .ok_or_else(|| {
            CliError::Invalid(format!(
                "`{section}.ion_flux = \"{flux}\"` is not supported; supported forms: {}",
                names(&all, ion_flux_name)
            ))
        })
}

/// The name of an ion-flux form in the input and the summary.
pub(super) fn ion_flux_name(flux: IonFlux) -> &'static str {
    match flux {
        IonFlux::Schottky => "schottky",
        IonFlux::PooleFrenkel => "poole_frenkel",
    }
}

/// The law of the rate-law table at `section` must not be evaluated at one
/// oxide thickness: `[stack_mc]` has several.
fn check_stack_law(section: &str, law: LawName) -> Result<(), CliError> {
    match law {
        LawName::PowerLaw => Err(CliError::Invalid(format!(
            "`{section}.law = \"{}\"` does not apply to [stack_mc]: the power law is evaluated \
             at one oxide thickness and a stack has several; use thermochemical_e, one_over_e, \
             sqrt_e or impact_damage",
            law.name()
        ))),
        // The last two need [stack_mc.conduction], checked elsewhere (the
        // library refuses hydrogen release without a current density).
        LawName::ThermochemicalE
        | LawName::OneOverE
        | LawName::SqrtE
        | LawName::ImpactDamage
        | LawName::HydrogenRelease
        | LawName::InjectionEnergy => Ok(()),
    }
}

/// The law of the rate-law table at `section` must run on the drive of a
/// gap: a constant field and voltage, no current density and no injection.
fn check_gap_law(section: &str, law: LawName) -> Result<(), CliError> {
    let why = match law {
        LawName::PowerLaw => {
            "the power law is evaluated at one oxide thickness and a gap has one per \
             spacing class"
        }
        LawName::HydrogenRelease => {
            "it reads the current density, and a gap is driven by a constant voltage alone"
        }
        LawName::InjectionEnergy => {
            "it reads the flux and the energy of [stack_mc.conduction], which a gap has \
             none of"
        }
        LawName::ThermochemicalE | LawName::OneOverE | LawName::SqrtE | LawName::ImpactDamage => {
            return Ok(())
        }
    };
    Err(CliError::Invalid(format!(
        "`{section}.law = \"{}\"` does not apply to [gap]: {why}; use thermochemical_e, \
         one_over_e, sqrt_e or impact_damage",
        law.name()
    )))
}

/// The value of `gap.geometry`, which has no default.
pub(super) fn parse_gap_geometry(geometry: Option<&str>) -> Result<GapGeometryKind, CliError> {
    let geometry = geometry.ok_or_else(|| {
        CliError::Invalid(format!(
            "`gap.geometry` is required; supported geometries: {}",
            names(&GapGeometryKind::ALL, GapGeometryKind::name)
        ))
    })?;
    GapGeometryKind::ALL
        .into_iter()
        .find(|g| g.name() == geometry)
        .ok_or_else(|| {
            CliError::Invalid(format!(
                "`gap.geometry = \"{geometry}\"` is not supported; supported geometries: {}",
                names(&GapGeometryKind::ALL, GapGeometryKind::name)
            ))
        })
}

pub(super) fn parse_mode(mode: Option<&str>) -> Result<StressMode, CliError> {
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

/// The value of `integrator.table`, `samples` when the key is absent.
pub(super) fn parse_table(table: Option<&str>) -> Result<IntegratorTable, CliError> {
    let table = table.unwrap_or("samples");
    IntegratorTable::ALL
        .into_iter()
        .find(|t| t.name() == table)
        .ok_or_else(|| {
            CliError::Invalid(format!(
                "`integrator.table = \"{table}\"` is not supported; supported tables: {}",
                names(&IntegratorTable::ALL, IntegratorTable::name)
            ))
        })
}

/// The value of `section.geometry` (`stack` or `stack_mc`), `planar` when
/// the key is absent.
pub(super) fn parse_geometry(
    section: &str,
    geometry: Option<&str>,
) -> Result<StackGeometry, CliError> {
    let geometry = geometry.unwrap_or("planar");
    StackGeometry::ALL
        .into_iter()
        .find(|g| g.name() == geometry)
        .ok_or_else(|| {
            CliError::Invalid(format!(
                "`{section}.geometry = \"{geometry}\"` is not supported; supported geometries: {}",
                names(&StackGeometry::ALL, StackGeometry::name)
            ))
        })
}

/// Validate the two layer-source keys before resolving any files.
fn check_layer_source<T>(
    section: &str,
    has_structure: bool,
    layers: Option<&[T]>,
) -> Result<(), CliError> {
    match (has_structure, layers) {
        (true, Some(_)) => Err(CliError::Invalid(format!(
            "give `{section}.layers` or `{section}.structure`, not both"
        ))),
        (false, None) => Err(CliError::Invalid(format!(
            "give `{section}.layers` or `{section}.structure`"
        ))),
        (false, Some([])) => Err(CliError::Invalid(format!(
            "[{section}] requires a non-empty `{section}.layers` array"
        ))),
        _ => Ok(()),
    }
}

/// The inner radius `r_inner` of a section of geometry `geometry`: checked
/// to be finite, refused for a planar section and required for a coaxial
/// cylindrical one. The messages name `{section}.r_inner`.
fn check_r_inner(
    section: &str,
    r_inner: Option<Number>,
    geometry: StackGeometry,
) -> Result<(), CliError> {
    let key = format!("{section}.r_inner");
    let Some(r) = r_inner else {
        if geometry == StackGeometry::CoaxialCylindrical {
            return Err(CliError::Invalid(format!(
                "`{key}` is required when `{section}.geometry = \"coaxial_cylindrical\"`"
            )));
        }
        return Ok(());
    };
    check_number(&key, r)?;
    if geometry == StackGeometry::Planar {
        return Err(CliError::Invalid(format!(
            "`{key}` does not apply when `{section}.geometry = \"planar\"`"
        )));
    }
    if r.value <= 0.0 {
        return Err(CliError::Invalid(format!(
            "`{key}` must be positive and finite (in m), got {}",
            r.value
        )));
    }
    Ok(())
}

/// `integrator.quantile_capacity` (#697): a bare even integer of at least
/// 2, as the capacity the quantile sketch is built with.
pub(super) fn quantile_capacity(n: Number) -> Result<usize, CliError> {
    let key = "integrator.quantile_capacity";
    check_number(key, n)?;
    // The capacity is a numerical choice, not a measured quantity, so it
    // has no meaningful uncertainty; refusing beats accepting and dropping
    // it (as `window_kt`, #584).
    if n.uncertainty.is_some() {
        return Err(CliError::Invalid(format!(
            "`{key}` takes a bare number: a sketch capacity has no meaningful uncertainty"
        )));
    }
    let v = n.value;
    if v < 2.0 || v.fract() != 0.0 || (v / 2.0).fract() != 0.0 {
        return Err(CliError::Invalid(format!(
            "`{key}` must be an even integer of at least 2, got {v}"
        )));
    }
    if v > 9.0e15 {
        return Err(CliError::Invalid(format!(
            "`{key}` {v} is too large (at most 9.0e15)"
        )));
    }
    // An integer of at most 9.0e15 is exact in `f64` and fits a `u64`.
    #[allow(clippy::cast_possible_truncation)]
    let v = v as u64;
    usize::try_from(v).map_err(|_| {
        CliError::Invalid(format!("`{key}` {v} is too large (at most {})", usize::MAX))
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

    /// Checks the source choice on the input before loading any structure files.
    pub(crate) fn validate_layer_sources(&self) -> Result<(), CliError> {
        if let Some(s) = &self.stack {
            check_layer_source("stack", s.structure.is_some(), s.layers.as_deref())?;
        }
        if let Some(m) = &self.stack_mc {
            check_layer_source("stack_mc", m.structure.is_some(), m.layers.as_deref())?;
            if m.layer_settings.is_some() && m.structure.is_none() {
                return Err(CliError::Invalid(
                    "stack_mc.layer_settings goes with stack_mc.structure: give the keys in \
                     `stack_mc.layers`"
                        .into(),
                ));
            }
        }
        Ok(())
    }

    pub(crate) fn validate(&self) -> Result<(), CliError> {
        // `[capacitive]` takes no other section, and has no other rules to meet.
        if let Some(c) = &self.capacitive {
            return self.validate_capacitive(c);
        }
        // First: [recovery] takes no other section, and says so before any
        // other section's own rules.
        if let Some(r) = &self.recovery {
            self.validate_recovery(r)?;
        }
        // Report incompatible [network] combinations before validating the
        // individual sections.
        if let Some(n) = &self.network {
            self.validate_network(n)?;
        }
        self.validate_layer_sources()?;
        if let Some(g) = &self.gap {
            self.validate_gap(g)?;
        }
        if let Some(p) = &self.population {
            self.validate_population(p)?;
        }
        self.validate_integrator()?;
        if let Some(growth) = &self.growth {
            growth.validate()?;
            for (name, writes_samples) in [
                ("[percolation]", self.percolation.is_some()),
                (
                    "[integrator]",
                    self.integrator
                        .as_ref()
                        .is_some_and(|i| i.table_name() == IntegratorTable::Samples),
                ),
                ("[stack_mc]", self.stack_mc.is_some()),
                ("[gap]", self.gap.is_some()),
                (
                    "weibull.samples",
                    self.weibull.as_ref().is_some_and(|w| w.samples.is_some()),
                ),
            ] {
                if writes_samples {
                    return Err(CliError::Invalid(format!(
                        "[growth] cannot be combined with {name}: samples.csv holds one table, one row per sample"
                    )));
                }
            }
        }
        if self.percolation.is_none()
            && self.weibull.is_none()
            && self.mixture.is_none()
            && self.projection.is_none()
            && self.model_selection.is_none()
            && self.integrator.is_none()
            && self.stack.is_none()
            && self.stack_mc.is_none()
            && self.gap.is_none()
            && self.growth.is_none()
            && self.circuit.is_none()
            && self.low_tail.is_none()
            && self.rating.is_none()
            && self.network.is_none()
            && self.recovery.is_none()
        {
            return Err(CliError::Invalid(
                "nothing to run: give [percolation], [integrator], [stack_mc], [weibull], \
                 [circuit], [stack], [growth], [gap], [low_tail], [mixture], [projection], \
                 [model_selection], [rating], [network], [recovery] or [capacitive]"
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
            || self.recovery.is_some()
            || self
                .low_tail
                .as_ref()
                .is_some_and(|l| l.method() == LowTailMethod::MultilevelSplitting);
        if uses_lattice != self.lattice.is_some() {
            return Err(CliError::Invalid(
                "[lattice] and [percolation] (or [integrator], [circuit] or [recovery]) go \
                 together: give both or neither"
                    .into(),
            ));
        }
        if let Some(c) = &self.circuit {
            Self::validate_circuit(c)?;
        }
        if let Some(s) = &self.stack {
            Self::validate_stack(s)?;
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
        if let Some(m) = &self.mixture {
            self.validate_mixture(m)?;
        }
        if let Some(p) = &self.projection {
            if self.uncertainty.is_some() {
                return Err(CliError::Invalid(
                    "[uncertainty] cannot be combined with [projection]; declare the projection's \
                     inputs in [projection.uncertainty]"
                        .into(),
                ));
            }
            Self::validate_projection(p)?;
        }
        if let Some(m) = &self.model_selection {
            Self::validate_stress_observations(
                "model_selection",
                &m.times,
                &m.censored,
                &m.voltage,
            )?;
            m.selected_laws()?;
        }
        if let Some(r) = &self.rating {
            if self.uncertainty.is_some() {
                return Err(CliError::Invalid(
                    "[uncertainty] declares inputs of [low_tail] and cannot be combined with [rating]; use [rating.uncertainty]".into(),
                ));
            }
            Self::validate_rating(r)?;
        }
        if let Some(l) = &self.low_tail {
            self.validate_low_tail(l)?;
        }
        if let Some(u) = &self.uncertainty {
            self.validate_uncertainty(u)?;
        }
        Ok(())
    }

    /// `[mixture]`: where its data come from, the data, and the scaling.
    fn validate_mixture(&self, m: &MixtureSection) -> Result<(), CliError> {
        let invalid = |msg: String| Err(CliError::Invalid(msg));
        if let Some(samples) = &m.samples {
            for (name, writes_samples) in [
                ("[percolation]", self.percolation.is_some()),
                ("[integrator]", self.integrator.is_some()),
                ("[stack_mc]", self.stack_mc.is_some()),
                ("[gap]", self.gap.is_some()),
                ("[growth]", self.growth.is_some()),
                (
                    "weibull.samples",
                    self.weibull.as_ref().is_some_and(|w| w.samples.is_some()),
                ),
            ] {
                if writes_samples {
                    return invalid(format!(
                        "mixture.samples cannot be combined with {name}: \
                         samples.csv holds one table, one row per sample"
                    ));
                }
            }
            if let Some(c) = &m.censored {
                if c.len() != samples.len() {
                    return invalid(format!(
                        "mixture.censored has {} entries but mixture.samples has {}",
                        c.len(),
                        samples.len()
                    ));
                }
            }
            if let Some(i) = samples.iter().position(|v| !v.is_finite() || *v <= 0.0) {
                return invalid(format!("mixture.samples[{i}] must be positive and finite"));
            }
        } else {
            if m.censored.is_some() {
                return invalid("mixture.censored applies to `samples` only".into());
            }
            let Some(i) = &self.integrator else {
                return invalid(
                    "[mixture] without `samples` fits the t_BD of [integrator] and needs it".into(),
                );
            };
            if i.table_name() != IntegratorTable::Samples {
                return invalid(
                    "[mixture] without `samples` needs integrator.table = \"samples\": the \
                     quantile table keeps no t_BD per sample"
                        .into(),
                );
            }
            let closed_loop = self
                .stress
                .as_ref()
                .is_some_and(|s| s.mode_name() == StressMode::ClosedLoop);
            if closed_loop {
                return invalid(
                    "[mixture] without `samples` does not apply to stress.mode = \
                     \"closed_loop\": it has no t_BD column"
                        .into(),
                );
            }
            if m.quantity.is_some_and(|q| q != Quantity::TBd) {
                return invalid(
                    "[mixture] without `samples` fits t_BD: mixture.quantity must be \"t_BD\""
                        .into(),
                );
            }
        }
        m.area_scaling
            .as_ref()
            .map_or(Ok(()), Self::validate_mixture_scaling)
    }

    fn validate_mixture_scaling(s: &MixtureScalingSection) -> Result<(), CliError> {
        let invalid = |msg: String| Err(CliError::Invalid(msg));
        let positive = |v: f64| v.is_finite() && v > 0.0;
        match (s.area_ratio, s.source_area, s.target_area) {
            (Some(_), None, None) | (None, Some(_), Some(_)) => {}
            _ => {
                return invalid(
                    "[mixture.area_scaling] needs exactly one of `area_ratio` and the pair \
                     `source_area`, `target_area`"
                        .into(),
                )
            }
        }
        for (key, v) in [
            ("area_ratio", s.area_ratio),
            ("source_area", s.source_area),
            ("target_area", s.target_area),
        ] {
            if let Some(v) = v.filter(|v| !positive(*v)) {
                return invalid(format!(
                    "mixture.area_scaling.{key} must be positive and finite, got {v}"
                ));
            }
        }
        if !positive(s.ratio()) {
            return invalid(
                "mixture.area_scaling: target_area / source_area is not positive and finite".into(),
            );
        }
        if let Some(i) = s.values.iter().flatten().position(|v| !positive(*v)) {
            return invalid(format!(
                "mixture.area_scaling.values[{i}] must be positive and finite"
            ));
        }
        if let Some(i) = s
            .quantiles
            .iter()
            .flatten()
            .position(|q| !(*q > 0.0 && *q < 1.0))
        {
            return invalid(format!(
                "mixture.area_scaling.quantiles[{i}] must be in (0, 1)"
            ));
        }
        Ok(())
    }

    fn validate_stress_observations(
        section: &str,
        times: &[f64],
        censored: &[bool],
        voltage: &[f64],
    ) -> Result<(), CliError> {
        let n = times.len();
        if n == 0 || censored.len() != n || voltage.len() != n {
            return Err(CliError::Invalid(format!(
                "{section}.times ({n}), {section}.censored ({}) and {section}.voltage ({}) \
                 must be nonempty and have equal lengths",
                censored.len(),
                voltage.len()
            )));
        }
        for (key, values) in [("times", times), ("voltage", voltage)] {
            if let Some(i) = values.iter().position(|v| !v.is_finite() || *v <= 0.0) {
                return Err(CliError::Invalid(format!(
                    "{section}.{key}[{i}] must be positive and finite"
                )));
            }
        }
        // Positive finite voltages have unique bit patterns. Check for failures
        // at the original stress levels before any law transforms the voltage.
        let mut levels = std::collections::BTreeMap::new();
        for (&v, &is_censored) in voltage.iter().zip(censored) {
            *levels.entry(v.to_bits()).or_insert(false) |= !is_censored;
        }
        if levels.len() < 2 {
            return Err(CliError::Invalid(format!(
                "{section}.voltage needs at least two distinct stress voltages"
            )));
        }
        if let Some((v, _)) = levels.into_iter().find(|(_, failed)| !failed) {
            return Err(CliError::Invalid(format!(
                "{section}.censored: {} ({section}.voltage = {} V)",
                FitError::LevelAllCensored,
                f64::from_bits(v)
            )));
        }
        Ok(())
    }

    fn validate_projection(p: &ProjectionSection) -> Result<(), CliError> {
        Self::validate_stress_observations("projection", &p.times, &p.censored, &p.voltage)?;
        match (p.use_voltage, &p.levels) {
            (Some(_), None) => {
                if p.period.is_some() {
                    return Err(CliError::Invalid(
                        "projection.period needs projection.levels".into(),
                    ));
                }
                if p.target_life.is_none() {
                    return Err(CliError::Invalid(
                        "projection.target_life is required with projection.use_voltage".into(),
                    ));
                }
            }
            (None, Some(levels)) => {
                // The propagation takes one use voltage; a profile would
                // silently drop the declaration.
                if p.uncertainty.is_some() {
                    return Err(CliError::Invalid(
                        "projection.uncertainty needs projection.use_voltage: it is not \
                         supported with projection.levels"
                            .into(),
                    ));
                }
                Self::validate_levels(levels)?;
            }
            _ => {
                return Err(CliError::Invalid(
                    "[projection] needs exactly one of projection.use_voltage and \
                     projection.levels"
                        .into(),
                ));
            }
        }
        for (key, value) in [
            ("use_voltage", p.use_voltage),
            ("period", p.period),
            ("area_ratio", Some(p.area_ratio)),
            ("temperature_factor", Some(p.temperature_factor)),
            ("target_life", p.target_life),
        ] {
            if value.is_some_and(|v| !v.is_finite() || v <= 0.0) {
                return Err(CliError::Invalid(format!(
                    "projection.{key} must be positive and finite"
                )));
            }
        }
        if !(p.target_fraction > 0.0 && p.target_fraction < 1.0) {
            return Err(CliError::Invalid(
                "projection.target_fraction must be in (0, 1)".into(),
            ));
        }
        if let Some(u) = &p.uncertainty {
            if u.temperature_factor.is_none() && u.target_fraction.is_none() {
                return Err(CliError::Invalid(
                    "projection.uncertainty needs temperature_factor and/or target_fraction".into(),
                ));
            }
            if let Some(s) = &u.temperature_factor {
                validate_value_uncertainty(
                    "projection.uncertainty.temperature_factor",
                    s,
                    |v| v.is_finite() && v > 0.0,
                    "positive and finite",
                )?;
            }
            if let Some(s) = &u.target_fraction {
                validate_value_uncertainty(
                    "projection.uncertainty.target_fraction",
                    s,
                    |v| v > 0.0 && v < 1.0,
                    "in (0, 1)",
                )?;
            }
        }
        Ok(())
    }

    fn validate_levels(levels: &[ProfileLevel]) -> Result<(), CliError> {
        if levels.is_empty() {
            return Err(CliError::Invalid(
                "projection.levels must not be empty".into(),
            ));
        }
        for (i, l) in levels.iter().enumerate() {
            for (key, value) in [("voltage", l.voltage), ("fraction", l.fraction)] {
                if !value.is_finite() || value < 0.0 {
                    return Err(CliError::Invalid(format!(
                        "projection.levels[{i}].{key} must be non-negative and finite"
                    )));
                }
            }
        }
        let sum: f64 = levels.iter().map(|l| l.fraction).sum();
        if (sum - 1.0).abs() > FRACTION_SUM_TOL {
            return Err(CliError::Invalid(format!(
                "projection.levels fractions must sum to 1 within {FRACTION_SUM_TOL:e}, got {sum}"
            )));
        }
        if !levels.iter().any(|l| l.voltage > 0.0 && l.fraction > 0.0) {
            return Err(CliError::Invalid(
                "projection.levels needs a level with positive voltage and positive fraction"
                    .into(),
            ));
        }
        Ok(())
    }

    /// `[rating]`: domains, the budget form and the declarations.
    fn validate_rating(r: &RatingSection) -> Result<(), CliError> {
        let positive = |key: &str, v: f64| {
            if v.is_finite() && v > 0.0 {
                Ok(())
            } else {
                Err(CliError::Invalid(format!(
                    "{key} must be positive and finite, got {v}"
                )))
            }
        };
        let fraction = |key: &str, v: f64| {
            if v > 0.0 && v < 1.0 {
                Ok(())
            } else {
                Err(CliError::Invalid(format!(
                    "{key} must be in (0, 1), got {v}"
                )))
            }
        };
        let reference = &r.reference;
        positive("rating.beta", r.beta)?;
        positive("rating.area", r.area)?;
        fraction("rating.fraction", r.fraction)?;
        positive("rating.reference.voltage", reference.voltage)?;
        positive("rating.reference.time", reference.time)?;
        positive("rating.reference.area", reference.area)?;
        fraction("rating.reference.fraction", reference.fraction)?;
        // The anchored laws are built from the reference field; a voltage
        // whose field or dipole moment overflows or underflows would panic.
        let slope_field = frenkel::comparison::ANCHOR_SLOPE.value() * reference.voltage
            / frenkel::comparison::OXIDE_THICKNESS.value();
        let p_eff = frenkel::comparison::p_eff(reference.voltage);
        positive("rating.reference.voltage (its anchored field)", slope_field)?;
        positive(
            "rating.reference.voltage (its anchored dipole moment)",
            p_eff,
        )?;
        if reference
            .source
            .as_ref()
            .is_some_and(|s| s.trim().is_empty())
        {
            return Err(CliError::Invalid(
                "rating.reference.source must not be blank; omit it for an assumed reference"
                    .into(),
            ));
        }
        if r.segments.is_empty() {
            return Err(CliError::Invalid(
                "`rating.segments` needs at least one segment".into(),
            ));
        }
        check_rating_segments("rating.segments", &r.segments)?;
        validate_entries("rating.segments", &r.segments, true)?;
        if let Some(u) = &r.uncertainty {
            if let Some(d) = &u.reference_fraction {
                check_declaration("rating.uncertainty.reference_fraction", d, |v| {
                    (v > 0.0 && v < 1.0, "in (0, 1)")
                })?;
            }
            if let Some(d) = &u.exponent {
                check_declaration("rating.uncertainty.exponent", d, |v| {
                    (v.is_finite() && v > 0.0, "positive and finite")
                })?;
            }
        }
        Ok(())
    }

    // The population runners build their own sample problems. Reject anything
    // they cannot apply before loading initial defects or building a stack.
    fn validate_population(&self, p: &PopulationSection) -> Result<(), CliError> {
        let invalid = |reason: &str| CliError::Invalid(format!("[population] {reason}"));
        if self.integrator.is_none() && self.stack_mc.is_none() {
            return Err(invalid("requires [integrator] or [stack_mc]"));
        }
        if let Some(s) = &self.stress {
            if parse_mode(s.mode.as_deref())? != StressMode::ConstantVoltage {
                return Err(invalid("requires stress.mode = \"constant_voltage\""));
            }
        }
        if let Some(i) = &self.integrator {
            if parse_table(i.table.as_deref())? != IntegratorTable::Samples {
                return Err(invalid("requires integrator.table = \"samples\""));
            }
        }
        if self.initial_defects.is_some() {
            return Err(invalid("cannot be combined with [initial_defects]"));
        }
        if self.radiation.is_some() {
            return Err(invalid("cannot be combined with [radiation]"));
        }
        if let Some(m) = &self.stack_mc {
            if m.conduction.is_some() {
                return Err(invalid("cannot be combined with [stack_mc.conduction]"));
            }
            if parse_geometry("stack_mc", m.geometry.as_deref())? != StackGeometry::Planar {
                return Err(invalid("requires stack_mc.geometry = \"planar\""));
            }
        }
        for (key, number) in p.entries() {
            check_number(key, number)?;
        }
        p.spec().validate()?;
        for (i, t) in p.report_times.iter().enumerate() {
            if !t.is_finite() || *t < 0.0 {
                return Err(CliError::Invalid(format!(
                    "population.report_times[{i}] must be finite and non-negative"
                )));
            }
        }
        Ok(())
    }

    fn validate_stack(s: &StackSection) -> Result<(), CliError> {
        check_number("stack.voltage", s.voltage)?;
        let layers = s.layers.as_deref().unwrap_or_default();
        for (i, l) in layers.iter().enumerate() {
            check_number(&format!("stack.layers[{i}].thickness"), l.thickness)?;
            check_number(&format!("stack.layers[{i}].eps_r"), l.eps_r)?;
        }
        for (j, &q) in s.sheet_charge.iter().flatten().enumerate() {
            check_number(&format!("stack.sheet_charge[{j}]"), q)?;
        }
        let geometry = parse_geometry("stack", s.geometry.as_deref())?;
        check_r_inner("stack", s.r_inner, geometry)?;
        if geometry == StackGeometry::CoaxialCylindrical
            && s.sheet_charge.iter().flatten().any(|q| q.value != 0.0)
        {
            return Err(CliError::Invalid(
                "stack.sheet_charge: nonzero sheet charge is not supported when \
                 `stack.geometry = \"coaxial_cylindrical\"`"
                    .into(),
            ));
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
            validate_value_uncertainty(
                "uncertainty.extension-slope",
                s,
                |v| v.is_finite() && v > 0.0,
                "positive and finite",
            )?;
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
    /// the keys of the chosen law and mode. `[stack_mc]` and `[gap]` take
    /// `[rate_law]` alone and are validated in their own sections.
    fn validate_integrator(&self) -> Result<(), CliError> {
        if let Some(m) = &self.stack_mc {
            self.validate_stack_mc(m)?;
        } else if self.gap.is_none() {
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
            // The export is read at run time, where the lattice and the
            // input's directory are known; check the other keys here.
            match r.dose_source()? {
                DoseSource::List(dose_gy) => {
                    r.to_library(dose_gy)?;
                }
                DoseSource::Export { .. } => {
                    r.to_library(&[])?;
                    let mode = self.stress.as_ref().map(|s| parse_mode(s.mode.as_deref()));
                    if matches!(mode, Some(Ok(StressMode::ClosedLoop))) {
                        return Err(CliError::Invalid(
                            "[radiation] damage_export does not go with \
                             stress.mode = \"closed_loop\", which starts without defects"
                                .into(),
                        ));
                    }
                }
            }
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
                ("current", s.current),
            ];
            let mut present: Vec<(&str, bool)> =
                scalars.iter().map(|(k, n)| (*k, n.is_some())).collect();
            // With `[network]` the voltage is the delivered one.
            if self.network.is_some() {
                present.retain(|(k, _)| *k != "voltage");
                present.push(("voltage", true));
            }
            present.push(("segments", s.segments.is_some()));
            present.push(("cap", s.cap.is_some()));
            present.push(("termination", s.termination.is_some()));
            present.push(("frequency_term", s.frequency_term.is_some()));
            present.push(("conduction", s.conduction.is_some()));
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
            if mode == StressMode::ConstantCurrent {
                self.validate_constant_current(s)?;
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
            if let Some(term) = &s.frequency_term {
                self.validate_frequency_term(term)?;
            }
            if let Some(i) = &self.integrator {
                Self::validate_integrator_table(i, mode)?;
            }
        }
        Ok(())
    }
}

impl Input {
    /// `stress.mode = "constant_current"` (#921), once its keys are checked:
    /// the combinations the run cannot serve, and `[stress.conduction]`.
    fn validate_constant_current(&self, s: &StressSection) -> Result<(), CliError> {
        // The mode computes `J = I / A`.
        if s.current_density.is_some() {
            return Err(CliError::Invalid(
                "`stress.current_density` does not apply when `stress.mode = \
                 \"constant_current\"`: the mode computes `J` from `stress.current`"
                    .into(),
            ));
        }
        for (name, given) in [
            ("[initial_defects]", self.initial_defects.is_some()),
            ("[radiation]", self.radiation.is_some()),
        ] {
            if given {
                return Err(CliError::Invalid(format!(
                    "{name} cannot be combined with `stress.mode = \"constant_current\"`"
                )));
            }
        }
        let c = s.conduction.as_ref().expect("checked by check_keys");
        for (key, n) in [
            ("eps_r", c.eps_r),
            ("barrier_offset", c.barrier_offset),
            ("mass_ratio", c.mass_ratio),
        ] {
            check_number(&format!("stress.conduction.{key}"), n)?;
        }
        // At zero current the stack returns zero voltage without solving
        // the field, so the film still needs its permittivity checked here.
        if c.eps_r.value <= 0.0 {
            return Err(CliError::Invalid(
                "stress.conduction.eps_r must be positive".into(),
            ));
        }
        if c.mechanisms.is_empty() {
            return Err(CliError::Invalid(
                "`stress.conduction.mechanisms` needs at least one mechanism".into(),
            ));
        }
        for (j, mech) in c.mechanisms.iter().enumerate() {
            validate_mechanism(&format!("stress.conduction.mechanisms[{j}]"), mech)?;
        }
        Ok(())
    }

    /// `integrator.table` with `integrator.quantile_capacity` (#697), once
    /// `stress.mode` is validated: the table's value, the capacity, and the
    /// stress modes the quantile table cannot serve.
    fn validate_integrator_table(i: &IntegratorSection, mode: StressMode) -> Result<(), CliError> {
        let table = parse_table(i.table.as_deref())?;
        if let Some(n) = i.quantile_capacity {
            quantile_capacity(n)?;
            if table != IntegratorTable::Quantiles {
                return Err(CliError::Invalid(
                    "`integrator.quantile_capacity` does not apply when `integrator.table = \
                     \"samples\"`: it sizes the sketch of `integrator.table = \"quantiles\"`"
                        .into(),
                ));
            }
        }
        match (table, mode) {
            // A schedule reports the fraction failed by each segment
            // boundary, which needs the `t_BD` of every sample.
            (IntegratorTable::Quantiles, StressMode::Schedule) => Err(CliError::Invalid(
                "`integrator.table = \"quantiles\"` does not apply when `stress.mode = \
                 \"schedule\"`: the failure-by-segment summary (`integrator.schedule`) needs the \
                 `t_BD` of every sample, the censored ones included"
                    .into(),
            )),
            // The loop emits its own schedule and reports `closed_loop`.
            (IntegratorTable::Quantiles, StressMode::ClosedLoop) => Err(CliError::Invalid(
                "`integrator.table = \"quantiles\"` does not apply when `stress.mode = \
                 \"closed_loop\"`: the loop emits its own schedule and reports `closed_loop`, \
                 with every sample's pulses to detection"
                    .into(),
            )),
            // `QuantileRun` carries neither stress failures nor voltages.
            (IntegratorTable::Quantiles, StressMode::ConstantCurrent) => Err(CliError::Invalid(
                "`integrator.table = \"quantiles\"` does not apply when `stress.mode = \
                 \"constant_current\"`: the quantile run reports neither stress failures nor \
                 the voltage at breakdown"
                    .into(),
            )),
            _ => Ok(()),
        }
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

    /// `[stress.frequency_term]`: the term's parameters, and a rate law built
    /// with the matching local-field factor `L(f0)`. The frequency range of
    /// `stress.period` is the library's check, made when the stress is built.
    fn validate_frequency_term(&self, term: &FrequencyTermSection) -> Result<(), CliError> {
        let term = term.to_library()?;
        let Some(r) = &self.rate_law else {
            return Ok(());
        };
        let law = parse_law(r.law.as_deref())?;
        if law != LawName::ThermochemicalE {
            return Err(CliError::Invalid(format!(
                "`rate_law.law = \"{}\"` cannot apply `stress.frequency_term`: the term \
                 scales the field against the local-field factor `rate_law.L` of \
                 \"thermochemical_e\"",
                law.name()
            )));
        }
        let want = term.reference_local_field_factor().value();
        // `check_rate_law_section` requires `L` of this law.
        let got = r.l.expect("checked by check_rate_law_section").value;
        // Relative slack for a decimal writing of `(2 + eps_r) / 3`.
        let matches = (got - want).abs() <= 1.0e-9 * want;
        if !matches {
            return Err(CliError::Invalid(format!(
                "rate_law.L: {got} does not match the frequency term; it must be \
                 (2 + eps_r(f0)) / 3 = {want} for stress.frequency_term.eps_r = {}",
                term.eps_r_f0()
            )));
        }
        Ok(())
    }

    /// `[circuit]`: the keys, and the signs and ranges the library would
    /// refuse with a less specific message.
    fn validate_circuit(c: &CircuitSection) -> Result<(), CliError> {
        let spot_law = c.spot_law.unwrap_or_default();
        if c.is_active() || spot_law == CircuitSpotLaw::Coupled {
            spot_law.qpc_constructor_modes(c.qpc_modes.map(|n| n.value))?;
        }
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
        check_stack_law("rate_law", parse_law(r.law.as_deref())?)?;
        if m.samples == 0 {
            return Err(CliError::Invalid(
                "stack_mc.samples must be at least 1".into(),
            ));
        }
        let layers = m.layers.as_deref().unwrap_or_default();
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
        for (i, l) in layers.iter().enumerate() {
            if let Some(own) = &l.rate_law {
                let section = format!("stack_mc.layers[{i}].rate_law");
                let law = parse_law_in(&section, own.law.as_deref())?;
                check_stack_law(&section, law)?;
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
        // The same geometry keys as `[stack]`, with the same checks.
        let geometry = parse_geometry("stack_mc", m.geometry.as_deref())?;
        check_r_inner("stack_mc", m.r_inner, geometry)?;
        if geometry == StackGeometry::CoaxialCylindrical
            && m.conduction
                .as_ref()
                .is_some_and(|c| c.image_force.is_some())
        {
            return Err(CliError::Invalid(
                "stack_mc.conduction.image_force: image-force lowering is defined for planar \
                 stacks only, not when `stack_mc.geometry = \"coaxial_cylindrical\"`"
                    .into(),
            ));
        }
        self.validate_stack_conduction(m, layers)
    }

    /// The conduction keys of `[stack_mc]`, and the laws that need them.
    fn validate_stack_conduction(
        &self,
        m: &StackMcSection,
        layers: &[StackMcLayerInput],
    ) -> Result<(), CliError> {
        let top = parse_law(self.rate_law.as_ref().and_then(|r| r.law.as_deref()))?;
        let law_of = |i: usize| -> Result<LawName, CliError> {
            match &layers[i].rate_law {
                Some(own) => parse_law_in(
                    &format!("stack_mc.layers[{i}].rate_law"),
                    own.law.as_deref(),
                ),
                None => Ok(top),
            }
        };
        let Some(c) = &m.conduction else {
            for (i, l) in layers.iter().enumerate() {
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
        for (i, l) in layers.iter().enumerate() {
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

impl Input {
    /// `[gap]`: the sections it cannot share a run with, the keys of its
    /// geometry, its values, and a law the gap drive can run.
    fn validate_gap(&self, g: &GapSection) -> Result<(), CliError> {
        let one_table = "samples.csv holds one table, one row per sample";
        // The table writers first: with `[lattice]` + `[percolation]` beside
        // a gap, the refusal names the second table, not the lattice.
        for (name, present, why) in [
            ("[percolation]", self.percolation.is_some(), one_table),
            ("[integrator]", self.integrator.is_some(), one_table),
            ("[stack_mc]", self.stack_mc.is_some(), one_table),
            ("[growth]", self.growth.is_some(), one_table),
            (
                "weibull.samples",
                self.weibull.as_ref().is_some_and(|w| w.samples.is_some()),
                one_table,
            ),
            (
                "[lattice]",
                self.lattice.is_some(),
                "the gap has its own tiles",
            ),
            (
                "[stress]",
                self.stress.is_some(),
                "the gap has its own constant voltage and temperature (gap.voltage, \
                 gap.temperature)",
            ),
            (
                "[circuit]",
                self.circuit.is_some(),
                "the spot grows in the film of [lattice], which a gap has none of",
            ),
            (
                "[initial_defects]",
                self.initial_defects.is_some(),
                "every tile of a gap starts without defects",
            ),
            (
                "[radiation]",
                self.radiation.is_some(),
                "every tile of a gap starts without defects",
            ),
            (
                "[population]",
                self.population.is_some(),
                "the spacing spread (gap.spread) is the gap's own sample-to-sample variation",
            ),
        ] {
            if present {
                return Err(CliError::Invalid(format!(
                    "[gap] cannot be combined with {name}: {why}"
                )));
            }
        }
        let Some(r) = &self.rate_law else {
            return Err(CliError::Invalid(
                "[gap] needs [rate_law]: it is missing".into(),
            ));
        };
        let geometry = parse_gap_geometry(g.geometry.as_deref())?;
        let present = [
            ("a0", g.a0.is_some()),
            ("spacing", true),
            ("spread", g.spread.is_some()),
            ("length", g.length.is_some()),
            ("thickness", g.thickness.is_some()),
            ("area", g.area.is_some()),
            ("eps_r", g.eps_r.is_some()),
        ];
        check_keys(
            "gap",
            "geometry",
            geometry.name(),
            &present,
            geometry.keys(),
            &["a0", "spacing", "spread"],
        )?;
        for (key, n) in [
            ("a0", g.a0),
            ("spacing", Some(g.spacing)),
            ("spread", g.spread),
            ("length", g.length),
            ("thickness", g.thickness),
            ("area", g.area),
            ("eps_r", g.eps_r),
            ("voltage", Some(g.voltage)),
            ("temperature", Some(g.temperature)),
            ("end_time", g.end_time),
        ] {
            if let Some(n) = n {
                check_number(&format!("gap.{key}"), n)?;
            }
        }
        if g.tile_cells == 0 {
            return Err(CliError::Invalid(
                "gap.tile_cells must be at least 1".into(),
            ));
        }
        if g.samples == 0 {
            return Err(CliError::Invalid("gap.samples must be at least 1".into()));
        }
        // As `stack_mc.voltage` (#466): the gap has no polarity-dependent
        // input, so the sign carries no physics and the magnitude is asked
        // for.
        if g.voltage.value < 0.0 {
            return Err(CliError::Invalid(
                "gap.voltage must not be negative: the gap has no polarity-dependent input, \
                 so give the magnitude of the voltage"
                    .into(),
            ));
        }
        if let Some(t) = g.end_time.filter(|t| t.value <= 0.0) {
            return Err(CliError::Invalid(format!(
                "gap.end_time must be positive, got {}",
                t.value
            )));
        }
        check_gap_law("rate_law", parse_law(r.law.as_deref())?)
    }
}

/// A `{ sigma, alternatives }` table at `path`; `in_domain` is the domain of
/// an alternative value, described by `domain`.
fn validate_value_uncertainty(
    path: &str,
    s: &ValueUncertainty,
    in_domain: fn(f64) -> bool,
    domain: &str,
) -> Result<(), CliError> {
    let invalid = |m: String| Err(CliError::Invalid(format!("{path}{m}")));
    if s.sigma.is_none() && s.alternatives.is_none() {
        return invalid(" needs sigma and/or alternatives".into());
    }
    if let Some(v) = s.sigma.filter(|v| !v.is_finite() || *v < 0.0) {
        return invalid(format!(".sigma must be finite and >= 0, got {v}"));
    }
    let Some(alts) = &s.alternatives else {
        return Ok(());
    };
    if alts.is_empty() {
        return invalid(".alternatives is empty: give at least one { value, source }".into());
    }
    for (i, a) in alts.iter().enumerate() {
        match a.value {
            Some(v) if in_domain(v) => {}
            Some(v) => {
                return invalid(format!(
                    ".alternatives[{i}].value must be {domain}, got {v}"
                ))
            }
            None => return invalid(format!(".alternatives[{i}] needs value")),
        }
        if a.source.as_deref().is_none_or(|t| t.trim().is_empty()) {
            return invalid(format!(".alternatives[{i}] needs a non-empty source"));
        }
    }
    Ok(())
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

/// What a rating budget refuses of the `stress.segments` entry form: a
/// segment temperature (the anchor fixes it), an uncertainty on a number (the
/// rating propagates none) and an open-ended segment.
fn check_rating_segments(path: &str, entries: &[SegmentInput]) -> Result<(), CliError> {
    for (i, seg) in entries.iter().enumerate() {
        let here = format!("{path}[{i}]");
        if seg.temperature.is_some() {
            return Err(CliError::Invalid(format!(
                "`{here}.temperature` does not apply to a rating: it is fixed at the anchor temperature"
            )));
        }
        for (k, n) in [
            ("duration", seg.duration),
            ("start", seg.start),
            ("end", seg.end),
            ("rate", seg.rate),
            ("repeat", seg.repeat),
        ] {
            if n.is_some_and(|n| n.uncertainty.is_some()) {
                return Err(CliError::Invalid(format!(
                    "`{here}.{k}` takes a bare number: a rating propagates uncertainty from [rating.uncertainty] only"
                )));
            }
        }
        match &seg.segments {
            Some(group) => check_rating_segments(&format!("{here}.segments"), group)?,
            None if seg.duration.is_none() => {
                return Err(CliError::Invalid(format!(
                    "`{here}.duration` is required: a rating needs a finite budget"
                )))
            }
            None => {}
        }
    }
    Ok(())
}

/// A `sigma` and/or sourced alternatives of `[rating.uncertainty]`; `domain`
/// says whether an alternative value is allowed, and names the range.
fn check_declaration(
    path: &str,
    d: &ValueUncertainty,
    domain: fn(f64) -> (bool, &'static str),
) -> Result<(), CliError> {
    let invalid = |m: String| Err(CliError::Invalid(m));
    if d.sigma.is_none() && d.alternatives.is_none() {
        return invalid(format!("{path} needs sigma and/or alternatives"));
    }
    if let Some(s) = d.sigma {
        if !s.is_finite() || s < 0.0 {
            return invalid(format!("{path}.sigma must be finite and >= 0, got {s}"));
        }
    }
    if let Some(alternatives) = &d.alternatives {
        if alternatives.is_empty() {
            return invalid(format!(
                "{path}.alternatives is empty: give at least one {{ value, source }} or omit it"
            ));
        }
        for (i, a) in alternatives.iter().enumerate() {
            let here = format!("{path}.alternatives[{i}]");
            let Some(v) = a.value else {
                return invalid(format!("{here} needs value"));
            };
            let (ok, range) = domain(v);
            if !ok {
                return invalid(format!("{here}.value must be {range}, got {v}"));
            }
            if a.source.as_ref().is_none_or(|s| s.trim().is_empty()) {
                return invalid(format!("{here} needs a non-empty source"));
            }
        }
    }
    Ok(())
}

pub(super) fn check_number(key: &str, n: Number) -> Result<(), CliError> {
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

/// A section that refuses every other one: `[capacitive]`, whose
/// `samples.csv` is a time series, and `[recovery]`, which takes `[lattice]`.
#[derive(Clone, Copy)]
pub(super) enum Alone {
    Capacitive,
    Recovery,
}

fn first_given(mut sections: impl Iterator<Item = (&'static str, bool)>) -> Option<&'static str> {
    sections.find_map(|(name, given)| given.then_some(name))
}

impl Input {
    /// The first other section that is given, in the order `alone` reports
    /// it: `[lattice]` first and `[model_selection]` last for `[capacitive]`;
    /// in the order of the fields of [`Input`], from `[percolation]`, for
    /// `[recovery]`, which takes `[lattice]` and never sees `[capacitive]`
    /// because `validate` runs the capacitive checks first.
    ///
    /// Every field is named, so a new section is refused by neither
    /// validator until it is placed here.
    pub(super) fn first_conflict(&self, alone: Alone) -> Option<&'static str> {
        let Self {
            schema_version: _,
            base_dir: _,
            lattice,
            percolation,
            weibull,
            mixture,
            projection,
            model_selection,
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
            capacitive: _,
            network,
            recovery,
        } = self;
        let head = [
            ("[percolation]", percolation.is_some()),
            ("[weibull]", weibull.is_some()),
            ("[mixture]", mixture.is_some()),
            ("[projection]", projection.is_some()),
        ];
        let model_selection = [("[model_selection]", model_selection.is_some())];
        let tail = [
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
        ];
        match alone {
            Alone::Capacitive => first_given(
                [("[lattice]", lattice.is_some())]
                    .into_iter()
                    .chain(head)
                    .chain(tail)
                    .chain([("[recovery]", recovery.is_some())])
                    .chain(model_selection),
            ),
            Alone::Recovery => first_given(head.into_iter().chain(model_selection).chain(tail)),
        }
    }
}

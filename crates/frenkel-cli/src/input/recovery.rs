//! `[recovery]` (M9, #887): the input of the two-state recovery model of
//! `frenkel::recovery` (McPherson 2023, doi:10.1063/5.0150268), and the
//! checks that turn it into the library's cycles.

use serde::Deserialize;

use frenkel::recovery::{Cycle, CycleError, RecoveryModel, RecoveryStress, ReversedField};

use super::validate::check_number;
use super::{Input, Number};
use crate::error::CliError;

/// `[recovery]`: pulsed or bipolar stress with recovery of the metastable
/// state between pulses (`frenkel::recovery`, `docs/design/m9-recovery.md`).
/// The wave is given by `on_time` with `off_time`, or by `period` with
/// `duty`. It runs on `[lattice]` and takes no other section.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RecoverySection {
    /// Capture (stabilisation) rate `c` (1/s, > 0). No measured source.
    pub capture_rate: Number,
    /// Signed oxide field while on (V/m).
    pub on_field: Number,
    /// Signed oxide field while off (V/m).
    pub off_field: Number,
    /// On time of each period (s, > 0), with `off_time`.
    pub on_time: Option<Number>,
    /// Off time of each period (s, >= 0), with `on_time`.
    pub off_time: Option<Number>,
    /// Period (s, > 0), with `duty`.
    pub period: Option<Number>,
    /// Fraction of the period spent on, in (0, 1], with `period`.
    pub duty: Option<Number>,
    /// Temperature (K).
    pub temperature: Number,
    /// Reading of the rate equations at a reversed field: `literal`
    /// (default) or `magnitude`. Both are assumed.
    pub reversed_field: Option<String>,
    /// Random seed (a TOML integer, so at most `2^63 - 1`).
    pub seed: u64,
    /// Number of samples, at least one.
    pub samples: u64,
    /// Index of the first sample. Default 0.
    pub first_sample: Option<u32>,
}

/// The name of a reversed-field reading in the input and the summary.
pub(crate) const fn reversed_field_name(r: ReversedField) -> &'static str {
    match r {
        ReversedField::Literal => "literal",
        ReversedField::Magnitude => "magnitude",
    }
}

/// The library objects of a `[recovery]` section.
pub(crate) struct RecoveryRun {
    pub model: RecoveryModel,
    /// Period (s).
    pub period: f64,
    /// Duty, in (0, 1].
    pub duty: f64,
    /// The wave of the input.
    pub pulsed: Cycle,
    /// The reference of the duty identity: the same model, recovery on, at
    /// the on field with duty 1.
    pub constant_on: Cycle,
}

fn invalid<T>(message: String) -> Result<T, CliError> {
    Err(CliError::Invalid(message))
}

impl RecoverySection {
    /// `(period, duty)` of whichever of the two forms is given.
    fn wave(&self) -> Result<(f64, f64), CliError> {
        let positive = |key: &str, v: f64| {
            if v > 0.0 {
                Ok(())
            } else {
                invalid(format!("recovery.{key} must be positive, got {v}"))
            }
        };
        match (self.on_time, self.off_time, self.period, self.duty) {
            (Some(on), Some(off), None, None) => {
                positive("on_time", on.value)?;
                if off.value < 0.0 {
                    return invalid(format!(
                        "recovery.off_time must not be negative, got {}",
                        off.value
                    ));
                }
                let period = on.value + off.value;
                let duty = on.value / period;
                if !(period.is_finite() && duty > 0.0) {
                    return invalid(
                        "recovery.on_time and recovery.off_time give no finite period with a \
                         positive duty"
                            .into(),
                    );
                }
                Ok((period, duty))
            }
            (None, None, Some(period), Some(duty)) => {
                positive("period", period.value)?;
                if !(duty.value > 0.0 && duty.value <= 1.0) {
                    return invalid(format!(
                        "recovery.duty must be in (0, 1], got {}",
                        duty.value
                    ));
                }
                Ok((period.value, duty.value))
            }
            _ => invalid(
                "[recovery] needs exactly one of the pairs recovery.on_time with \
                 recovery.off_time, or recovery.period with recovery.duty"
                    .into(),
            ),
        }
    }

    /// Checks the values and builds the model and the two cycles.
    ///
    /// # Errors
    ///
    /// [`CliError::Invalid`], naming the key, for a value out of range or a
    /// stress the library model does not cover.
    pub(crate) fn build(&self) -> Result<RecoveryRun, CliError> {
        for (key, n) in [
            ("capture_rate", Some(self.capture_rate)),
            ("on_field", Some(self.on_field)),
            ("off_field", Some(self.off_field)),
            ("on_time", self.on_time),
            ("off_time", self.off_time),
            ("period", self.period),
            ("duty", self.duty),
            ("temperature", Some(self.temperature)),
        ] {
            if let Some(n) = n {
                check_number(&format!("recovery.{key}"), n)?;
            }
        }
        if self.samples == 0 {
            return invalid("recovery.samples must be at least 1".into());
        }
        let temperature = self.temperature.value;
        if temperature <= 0.0 {
            return invalid(format!(
                "recovery.temperature must be positive, got {temperature}"
            ));
        }
        let reversed = match self.reversed_field.as_deref() {
            None | Some("literal") => ReversedField::Literal,
            Some("magnitude") => ReversedField::Magnitude,
            Some(other) => {
                return invalid(format!(
                    "`recovery.reversed_field = \"{other}\"` is not supported; supported \
                     readings: literal, magnitude"
                ))
            }
        };
        let model = RecoveryModel::new(self.capture_rate.value)
            .map_err(|e| CliError::Invalid(format!("recovery.capture_rate: {}", e.reason)))?
            .with_reversed(reversed);
        let (period, duty) = self.wave()?;
        let (e_on, e_off) = (self.on_field.value, self.off_field.value);
        // An overflowing rate would turn the hazard into NaN inside the
        // library; refuse it here, naming the field.
        for (key, field) in [("on_field", e_on), ("off_field", e_off)] {
            let r = model.rates(field, temperature);
            if !(r.k_ab + r.k_ba + r.capture).is_finite() {
                return invalid(format!(
                    "recovery.{key} = {field:e} V/m at recovery.temperature = {temperature} K \
                     overflows a rate of the model"
                ));
            }
        }
        let cycle = |duty: f64| {
            let stress = RecoveryStress::new(period, duty, e_on, e_off, temperature)
                .map_err(|e| CliError::Invalid(format!("[recovery] {}: {}", e.name, e.reason)))?;
            let cycle = Cycle::new(&model, &stress).map_err(|e| match e {
                CycleError::NoSeparation { .. } => CliError::Invalid(format!(
                    "[recovery] {e}; raise recovery.capture_rate, or change \
                     recovery.on_field, recovery.off_field or recovery.temperature"
                )),
                CycleError::Parameter(p) => CliError::Invalid(format!("[recovery] {p}")),
            })?;
            if !cycle.cumulative_hazard(period).is_finite() {
                return invalid(
                    "recovery.period (or on_time and off_time) and recovery.capture_rate give a \
                     hazard per period that is not finite"
                        .into(),
                );
            }
            Ok(cycle)
        };
        Ok(RecoveryRun {
            model,
            period,
            duty,
            pulsed: cycle(duty)?,
            constant_on: cycle(1.0)?,
        })
    }
}

impl Input {
    /// `[recovery]` takes `[lattice]` and nothing else: any other section
    /// would be ignored.
    pub(super) fn validate_recovery(&self, r: &RecoverySection) -> Result<(), CliError> {
        if self
            .stress
            .as_ref()
            .is_some_and(|s| s.frequency_term.is_some())
        {
            return invalid(
                "`stress.frequency_term` cannot be combined with [recovery]: the frequency term \
                 is outside the recovery model"
                    .into(),
            );
        }
        // Every field is named, so a new section does not compile until it is
        // placed here.
        let Self {
            schema_version: _,
            base_dir: _,
            lattice,
            recovery: _,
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
            network,
            capacitive: _,
        } = self;
        for (name, present) in [
            ("[percolation]", percolation.is_some()),
            ("[weibull]", weibull.is_some()),
            ("[mixture]", mixture.is_some()),
            ("[projection]", projection.is_some()),
            ("[model_selection]", model_selection.is_some()),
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
        ] {
            if present {
                return invalid(format!("[recovery] cannot be combined with {name}"));
            }
        }
        if lattice.is_none() {
            return invalid("[recovery] needs [lattice]".into());
        }
        r.build().map(|_| ())
    }
}

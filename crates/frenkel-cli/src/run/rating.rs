//! `[rating]`: run `frenkel::rating` (and, when declared,
//! `frenkel::rating_uncertainty`) once and keep the library's law order.

use frenkel::comparison::{self, Law};
use frenkel::parameter::{Parameter, Source};
use frenkel::rating::{rate, Limit, NoLimit, Rating, RatingError, Reference, Request};
use frenkel::rating_uncertainty::{
    rate_with_uncertainty, Declared, LawBias, RatingUncertaintyError, INDEPENDENCE,
};
use frenkel::stats::uncertainty::{Alternative, Scale};
use frenkel::stress::schedule::{Schedule, ScheduledStress};

use super::{flatten_segments, reported_user};
use crate::input::{Number, RatingSection, ValueUncertainty};
use crate::output::rating as out;
use crate::output::{Bounds, Origin, ReportedParameter};
use crate::CliError;

/// Stands in for a caller's source in the library's `Alternative`, whose
/// citation is `&'static str`; the report takes the text from the input.
const CALLER_SOURCE: &str = "caller";

fn law_id(law: Law) -> &'static str {
    match law {
        Law::ThermochemicalE => "thermochemical_e",
        Law::OneOverE => "one_over_e",
        Law::PowerLaw => "power_law",
        Law::HydrogenRelease => "hydrogen_release",
    }
}

// A finite input can still overflow a derived value. Refuse it here, before
// serde_json can turn it into null.
fn finite(field: &str, value: f64) -> Result<f64, CliError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(CliError::Invalid(format!("[rating] non-finite {field}")))
    }
}

fn rating_error(e: RatingError) -> CliError {
    match e {
        RatingError::Schedule(_) | RatingError::OpenEnded { .. } => {
            CliError::Invalid(format!("rating.segments: {e}"))
        }
        RatingError::Parameter(what) if what.starts_with("schedule") => {
            CliError::Invalid(format!("rating.segments: {what}"))
        }
        RatingError::Parameter(_) | RatingError::Fraction => {
            CliError::Invalid(format!("[rating]: {e}"))
        }
        RatingError::Root(_) => CliError::Run(format!("[rating]: {e}")),
    }
}

fn uncertainty_error(e: RatingUncertaintyError) -> CliError {
    match e {
        RatingUncertaintyError::Rating(e) => rating_error(e),
        RatingUncertaintyError::ExponentNeedsHeldBudget => CliError::Invalid(format!(
            "rating.uncertainty.exponent: {e}; give rating.segments one held segment"
        )),
        RatingUncertaintyError::Uncertainty(_) => {
            CliError::Invalid(format!("[rating.uncertainty]: {e}"))
        }
    }
}

fn alternatives(d: Option<&ValueUncertainty>) -> Vec<Alternative<'static>> {
    d.and_then(|d| d.alternatives.as_deref())
        .unwrap_or_default()
        .iter()
        .map(|a| Alternative {
            value: a.value.expect("checked by Input::parse"),
            citation: CALLER_SOURCE,
        })
        .collect()
}

/// The caller's source of the alternative the library picked: the first with
/// its value, which is the one the library keeps on a tie.
fn source_of(d: Option<&ValueUncertainty>, value: f64) -> String {
    d.and_then(|d| d.alternatives.as_deref())
        .unwrap_or_default()
        .iter()
        .find(|a| a.value.map(f64::to_bits) == Some(value.to_bits()))
        .and_then(|a| a.source.clone())
        .expect("the library returns a declared alternative")
}

fn law_rating(
    r: &Rating,
    uncertainty: Option<out::LawUncertainty>,
) -> Result<out::LawRating, CliError> {
    let limit = match r.limit {
        Limit::Found {
            scale,
            peak_bias,
            field,
        } => out::Limit::Found {
            scale: finite("scale", scale)?,
            peak_bias: finite("peak_bias", peak_bias)?,
            field: finite("field", field)?,
        },
        Limit::NoLimit(reason) => out::Limit::NoLimit(match reason {
            NoLimit::BracketTop => "bracket_top",
            NoLimit::BracketBottom => "bracket_bottom",
            NoLimit::FieldLimit => "field_limit",
        }),
    };
    Ok(out::LawRating {
        law: law_id(r.law),
        limit,
        out_of_range: r.out_of_range.iter().map(ToString::to_string).collect(),
        bounds_read: r.bounds_read,
        uncertainty,
    })
}

fn law_uncertainty(l: &LawBias, section: &RatingSection) -> Result<out::LawUncertainty, CliError> {
    let declared = section.uncertainty.as_ref();
    let propagation = match &l.propagation {
        None => None,
        Some(p) => {
            let mut inputs = Vec::with_capacity(p.inputs.len());
            for i in &p.inputs {
                inputs.push(out::InputSummary {
                    name: i.name,
                    status: i.status.label(),
                    scale: match i.scale {
                        Scale::Linear => "linear",
                        Scale::Log => "log",
                    },
                    sensitivity: finite("sensitivity", i.sensitivity)?,
                    variance: finite("variance", i.variance)?,
                });
            }
            let mut spreads = Vec::with_capacity(p.spreads.len());
            for s in &p.spreads {
                let d = declared.and_then(|u| {
                    if s.input == frenkel::rating_uncertainty::EXPONENT {
                        u.exponent.as_ref()
                    } else {
                        u.reference_fraction.as_ref()
                    }
                });
                let end = |(y, a): (f64, Alternative)| -> Result<_, CliError> {
                    Ok(out::AlternativeRating {
                        rated_bias: finite("alternatives.rated_bias", y)?,
                        value: a.value,
                        source: source_of(d, a.value),
                    })
                };
                spreads.push(out::SpreadSummary {
                    input: s.input,
                    low: end(s.low)?,
                    high: end(s.high)?,
                });
            }
            Some(out::PropagationSummary {
                nominal: finite("propagation.nominal", p.nominal)?,
                inputs,
                parameter_variance: finite("parameter_variance", p.parameter_variance)?,
                dominant: p.dominant,
                treated_exact: p.treated_exact(),
                first_order_adequate: p.first_order_adequate(),
                alternatives: spreads,
            })
        }
    };
    let parameter_interval = l
        .parameter_interval
        .map(|i| -> Result<Bounds, CliError> {
            Ok(Bounds {
                lower: finite("parameter_interval.lower", i.lower)?,
                upper: finite("parameter_interval.upper", i.upper)?,
            })
        })
        .transpose()?;
    Ok(out::LawUncertainty {
        propagation,
        parameter_interval,
        unused: l.unused.clone(),
    })
}

pub(super) fn run(
    section: &RatingSection,
    parameters: &mut Vec<ReportedParameter>,
) -> Result<out::RatingSummary, CliError> {
    let r = &section.reference;
    let thickness = comparison::OXIDE_THICKNESS;
    let temperature = comparison::TEMPERATURE;
    parameters.push(ReportedParameter::library(
        "rating.oxide_thickness",
        &thickness,
    ));
    parameters.push(ReportedParameter::library(
        "rating.temperature",
        &temperature,
    ));
    let mut user = |key: &str, n: Number, unit: &'static str| -> Result<f64, CliError> {
        reported_user(parameters, key, n, unit).map(|p| p.value())
    };
    let bare = |value| Number {
        value,
        uncertainty: None,
    };
    for (key, value, unit) in [
        ("rating.beta", section.beta, "1"),
        ("rating.area", section.area, "m^2"),
        ("rating.fraction", section.fraction, "1"),
        ("rating.reference.voltage", r.voltage, "V"),
        ("rating.reference.time", r.time, "s"),
        ("rating.reference.area", r.area, "m^2"),
        ("rating.reference.fraction", r.fraction, "1"),
    ] {
        user(key, bare(value), unit)?;
    }
    let segments = flatten_segments(
        "rating.segments",
        "rating.segments",
        &section.segments,
        &mut user,
    )?;
    let schedule_error = |e| CliError::Invalid(format!("rating.segments: {e}"));
    let schedule = Schedule::new(segments).map_err(schedule_error)?;
    ScheduledStress::new(&schedule, thickness.value(), temperature.value())
        .map_err(schedule_error)?;
    let request = Request {
        oxide_thickness: thickness.value(),
        temperature: temperature.value(),
        area: section.area,
        fraction: section.fraction,
        beta: section.beta,
        schedule: &schedule,
        reference: Reference {
            voltage: r.voltage,
            time: r.time,
            area: r.area,
            fraction: r.fraction,
            // The source does not enter the calculation; the report carries
            // the caller's text.
            source: Source::Assumed,
        },
    };

    let laws = match &section.uncertainty {
        None => rate(&request)
            .map_err(rating_error)?
            .iter()
            .map(|r| law_rating(r, None))
            .collect::<Result<Vec<_>, _>>()?,
        Some(u) => {
            for (key, d) in [
                ("reference_fraction", &u.reference_fraction),
                ("exponent", &u.exponent),
            ] {
                if let Some(s) = d.as_ref().and_then(|d| d.sigma) {
                    let p = Parameter::try_new(s, "1", Source::Assumed, None).map_err(|e| {
                        CliError::Invalid(format!("rating.uncertainty.{key}.sigma: {e}"))
                    })?;
                    parameters.push(ReportedParameter::user(
                        &format!("rating.uncertainty.{key}.sigma"),
                        &p,
                    ));
                }
            }
            let fraction = alternatives(u.reference_fraction.as_ref());
            let exponent = alternatives(u.exponent.as_ref());
            let declared = Declared {
                reference_fraction_sigma: u.reference_fraction.as_ref().and_then(|d| d.sigma),
                reference_fraction_alternatives: &fraction,
                exponent_sigma: u.exponent.as_ref().and_then(|d| d.sigma),
                exponent_alternatives: &exponent,
            };
            rate_with_uncertainty(&request, &declared)
                .map_err(uncertainty_error)?
                .laws
                .iter()
                .map(|l| law_rating(&l.rating, Some(law_uncertainty(l, section)?)))
                .collect::<Result<Vec<_>, _>>()?
        }
    };

    Ok(out::RatingSummary {
        oxide_thickness: thickness.value(),
        temperature: temperature.value(),
        beta: section.beta,
        area: section.area,
        fraction: section.fraction,
        reference: out::ReferenceSummary {
            voltage: r.voltage,
            time: r.time,
            area: r.area,
            fraction: r.fraction,
            source: if r.source.is_some() {
                Origin::Citation
            } else {
                Origin::Assumed
            },
            reference: r.source.clone(),
        },
        laws,
        independence: section.uncertainty.as_ref().map(|_| INDEPENDENCE),
    })
}

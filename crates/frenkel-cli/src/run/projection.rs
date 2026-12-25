//! Run the library projection once and preserve both library orderings.

use frenkel::comparison::Law;
use frenkel::stats::projection::{
    self, LawProjection, MaxVoltage, NoLimit, Observations, Statement, Target, UseCondition,
};

use crate::input::{LawName, ProjectionSection};
use crate::output::{projection as out, Bounds, Origin};
use crate::CliError;

fn law_id(law: Law) -> &'static str {
    match law {
        Law::ThermochemicalE => LawName::ThermochemicalE,
        Law::OneOverE => LawName::OneOverE,
        Law::PowerLaw => LawName::PowerLaw,
        Law::HydrogenRelease => LawName::HydrogenRelease,
    }
    .name()
}

// A finite input can still overflow an extrapolation or interval. Check
// derived values here, before serde_json can turn any of them into null.
fn finite(field: &str, value: f64) -> Result<f64, CliError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(CliError::Run(format!("[projection] non-finite {field}")))
    }
}

fn law_summary(l: LawProjection) -> Result<out::LawSummary, CliError> {
    let fit = l.fit;
    Ok(out::LawSummary {
        law: law_id(l.law),
        fit: out::StressFit {
            beta: finite("fit.beta", fit.beta)?,
            intercept: finite("fit.intercept", fit.intercept)?,
            slope: finite("fit.slope", fit.slope)?,
            log_likelihood: finite("fit.log_likelihood", fit.log_likelihood)?,
            n: fit.n,
            failures: fit.failures,
            levels: fit.levels,
        },
        delta_aic: finite("delta_aic", l.delta_aic)?,
        candidate: l.candidate,
        life: finite("life", l.life)?,
        interval_95: Bounds {
            lower: finite("interval_95.lower", l.interval.lower)?,
            upper: finite("interval_95.upper", l.interval.upper)?,
        },
        life_over_longest: finite("life_over_longest", l.life_over_longest)?,
        max_voltage: match l.max_voltage {
            MaxVoltage::Limit(v) => out::MaxVoltage::Limit(finite("max_voltage.limit", v)?),
            MaxVoltage::NoLimit(reason) => out::MaxVoltage::NoLimit(match reason {
                NoLimit::BracketTop => "bracket_top",
                NoLimit::BracketBottom => "bracket_bottom",
                NoLimit::NotDecreasing => "not_decreasing",
            }),
        },
    })
}

pub(super) fn run(p: &ProjectionSection) -> Result<out::ProjectionSummary, CliError> {
    let result = projection::project(
        &Observations {
            times: &p.times,
            censored: &p.censored,
            voltage: &p.voltage,
        },
        &UseCondition {
            voltage: p.use_voltage,
            area_ratio: p.area_ratio,
            temperature_factor: p.temperature_factor,
        },
        &Target {
            fraction: p.target_fraction,
            life: p.target_life,
        },
    )
    .map_err(|e| CliError::Run(format!("[projection]: {e}")))?;
    let e = result.extrapolation;
    Ok(out::ProjectionSummary {
        use_voltage: p.use_voltage,
        area_ratio: p.area_ratio,
        temperature_factor: out::TemperatureFactor {
            value: p.temperature_factor,
            source: Origin::User,
            treated_exact: true,
        },
        target_fraction: p.target_fraction,
        target_life: p.target_life,
        laws: result
            .laws
            .into_iter()
            .map(law_summary)
            .collect::<Result<_, _>>()?,
        statement: match result.statement {
            Statement::Agree {
                law,
                life,
                low,
                high,
            } => out::Statement::Agree {
                law: law_id(law),
                life: finite("statement.life", life)?,
                low: finite("statement.low", low)?,
                high: finite("statement.high", high)?,
            },
            Statement::Disagree { lives, ratio } => out::Statement::Disagree {
                lives: lives
                    .into_iter()
                    .map(|(law, life)| {
                        Ok(out::CandidateLife {
                            law: law_id(law),
                            life: finite("statement.lives", life)?,
                        })
                    })
                    .collect::<Result<_, CliError>>()?,
                ratio: finite("statement.ratio", ratio)?,
            },
        },
        extrapolation: out::Extrapolation {
            voltage_over_highest: finite("voltage_over_highest", e.voltage_over_highest)?,
            voltage_over_lowest: finite("voltage_over_lowest", e.voltage_over_lowest)?,
            longest_observed: finite("longest_observed", e.longest_observed)?,
            fraction_at_test_area: finite("fraction_at_test_area", e.fraction_at_test_area)?,
            lowest_observed_fraction: finite(
                "lowest_observed_fraction",
                e.lowest_observed_fraction,
            )?,
            fraction_over_lowest: finite("fraction_over_lowest", e.fraction_over_lowest)?,
        },
    })
}

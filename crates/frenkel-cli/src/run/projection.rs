//! Run the library projection once and preserve both library orderings.

use frenkel::comparison::Law;
use frenkel::stats::projection::{
    self, LawProjection, MaxVoltage, NoLimit, Observations, Statement, Target, UseCondition,
};
use frenkel::stats::projection_uncertainty::{self as unc, Declared};
use frenkel::stats::uncertainty::{Alternative, InputStatus, INDEPENDENCE};
use frenkel::stats::weibull::Interval;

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

// An underflow to zero stands in for a result as much as an overflow does.
fn parameter_bounds(field: &str, i: Interval) -> Result<Bounds, CliError> {
    let end = |side: &str, v: f64| {
        let field = format!("{field}.{side}");
        if v > 0.0 {
            finite(&field, v)
        } else {
            Err(CliError::Run(format!("[projection] non-positive {field}")))
        }
    };
    Ok(Bounds {
        lower: end("lower", i.lower)?,
        upper: end("upper", i.upper)?,
    })
}

fn law_uncertainty(l: &unc::LawUncertainty<'_>) -> Result<out::LawUncertainty, CliError> {
    let p = &l.propagation;
    let parameter_interval = l
        .parameter_interval
        .map(|i| parameter_bounds("parameter_interval", i))
        .transpose()?;
    // Without a positive sigma this is the fit interval, checked as such.
    let combined_interval = match parameter_interval {
        Some(_) => parameter_bounds("combined_interval", l.combined_interval)?,
        None => Bounds {
            lower: l.combined_interval.lower,
            upper: l.combined_interval.upper,
        },
    };
    for r in &p.inputs {
        finite("inputs.sensitivity", r.sensitivity)?;
        finite("inputs.variance", r.variance)?;
        finite("inputs.curvature_ratio", r.curvature_ratio)?;
    }
    let end = |(life, a): (f64, Alternative<'_>)| {
        Ok::<_, CliError>(out::AlternativeLife {
            life: finite("alternatives.life", life)?,
            value: a.value,
            source: a.citation.to_owned(),
        })
    };
    Ok(out::LawUncertainty {
        parameter_interval,
        combined_interval,
        dominant_input: p.dominant,
        treated_exact: p.treated_exact(),
        inputs: p.inputs.iter().map(super::input_row).collect(),
        alternatives: p
            .spreads
            .iter()
            .map(|s| {
                Ok(out::AlternativeRange {
                    input: s.input,
                    low: end(s.low)?,
                    high: end(s.high)?,
                })
            })
            .collect::<Result<_, CliError>>()?,
        first_order_adequate: p.first_order_adequate(),
    })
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
        uncertainty: None,
    })
}

pub(super) fn run(p: &ProjectionSection) -> Result<out::ProjectionSummary, CliError> {
    let data = Observations {
        times: &p.times,
        censored: &p.censored,
        voltage: &p.voltage,
    };
    let use_condition = UseCondition {
        voltage: p.use_voltage,
        area_ratio: p.area_ratio,
        temperature_factor: p.temperature_factor,
    };
    let target = Target {
        fraction: p.target_fraction,
        life: p.target_life,
    };
    let (result, uncertain, tau_declared) = match &p.uncertainty {
        None => {
            let result = projection::project(&data, &use_condition, &target)
                .map_err(|e| CliError::Run(format!("[projection]: {e}")))?;
            (result, None, false)
        }
        Some(u) => {
            let tau = u.temperature_factor.as_ref();
            let fraction = u.target_fraction.as_ref();
            let tau_alternatives = super::alternatives(tau);
            let fraction_alternatives = super::alternatives(fraction);
            let declared = Declared {
                temperature_factor_sigma: tau.and_then(|t| t.sigma),
                temperature_factor_alternatives: &tau_alternatives,
                fraction_sigma: fraction.and_then(|t| t.sigma),
                fraction_alternatives: &fraction_alternatives,
            };
            let r = unc::project_with_uncertainty(&data, &use_condition, &target, &declared)
                .map_err(|e| match e {
                    unc::ProjectionUncertaintyError::Projection(e) => {
                        CliError::Run(format!("[projection]: {e}"))
                    }
                    unc::ProjectionUncertaintyError::Uncertainty(e) => {
                        CliError::Run(format!("[projection.uncertainty]: {e}"))
                    }
                })?;
            // τ is shared by every law. Copy the report's citations before the
            // borrowed alternatives go out of scope.
            let tau_declared = r
                .laws
                .first()
                .is_some_and(|l| unc::status_of(l, unc::TAU) == Some(InputStatus::Declared));
            let uncertainty = r
                .laws
                .iter()
                .map(law_uncertainty)
                .collect::<Result<Vec<_>, _>>()?;
            (r.projection, Some(uncertainty), tau_declared)
        }
    };
    let mut laws = result
        .laws
        .into_iter()
        .map(law_summary)
        .collect::<Result<Vec<_>, _>>()?;
    let independence = uncertain.as_ref().map(|_| INDEPENDENCE);
    if let Some(uncertain) = uncertain {
        for (row, u) in laws.iter_mut().zip(uncertain) {
            row.uncertainty = Some(u);
        }
    }
    let e = result.extrapolation;
    Ok(out::ProjectionSummary {
        use_voltage: p.use_voltage,
        area_ratio: p.area_ratio,
        temperature_factor: out::TemperatureFactor {
            value: p.temperature_factor,
            source: Origin::User,
            treated_exact: !tau_declared,
        },
        target_fraction: p.target_fraction,
        target_life: p.target_life,
        laws,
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
        independence,
    })
}

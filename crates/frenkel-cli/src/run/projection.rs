//! Run the library projection (scalar or profile) once and preserve both
//! library orderings.

use frenkel::comparison::Law;
use frenkel::stats::model_selection::StressFit;
use frenkel::stats::projection::{
    self, LawProjection, MaxVoltage, NoLimit, Observations, Statement, Target, UseCondition,
};
use frenkel::stats::projection_profile::{
    max_profile_voltage, project_profile, Level, ProfileLawProjection, UseProfile,
};
use frenkel::stats::projection_uncertainty::{self as unc, Declared};
use frenkel::stats::uncertainty::{Alternative, InputStatus, INDEPENDENCE};
use frenkel::stats::weibull::Interval;

use crate::input::{LawName, ProfileLevel, ProjectionSection};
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

fn no_limit_id(reason: NoLimit) -> &'static str {
    match reason {
        NoLimit::BracketTop => "bracket_top",
        NoLimit::BracketBottom => "bracket_bottom",
        NoLimit::NotDecreasing => "not_decreasing",
    }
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

fn fit_summary(fit: StressFit) -> Result<out::StressFit, CliError> {
    Ok(out::StressFit {
        beta: finite("fit.beta", fit.beta)?,
        intercept: finite("fit.intercept", fit.intercept)?,
        slope: finite("fit.slope", fit.slope)?,
        log_likelihood: finite("fit.log_likelihood", fit.log_likelihood)?,
        n: fit.n,
        failures: fit.failures,
        levels: fit.levels,
    })
}

fn interval_summary(interval: Interval) -> Result<Bounds, CliError> {
    Ok(Bounds {
        lower: finite("interval_95.lower", interval.lower)?,
        upper: finite("interval_95.upper", interval.upper)?,
    })
}

fn statement_summary(statement: Statement) -> Result<out::Statement, CliError> {
    Ok(match statement {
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
    })
}

fn temperature_factor(value: f64, treated_exact: bool) -> out::TemperatureFactor {
    out::TemperatureFactor {
        value,
        source: Origin::User,
        treated_exact,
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
    Ok(out::LawSummary {
        law: law_id(l.law),
        fit: fit_summary(l.fit)?,
        delta_aic: finite("delta_aic", l.delta_aic)?,
        candidate: l.candidate,
        life: finite("life", l.life)?,
        interval_95: interval_summary(l.interval)?,
        life_over_longest: finite("life_over_longest", l.life_over_longest)?,
        max_voltage: match l.max_voltage {
            MaxVoltage::Limit(v) => out::MaxVoltage::Limit(finite("max_voltage.limit", v)?),
            MaxVoltage::NoLimit(reason) => out::MaxVoltage::NoLimit(no_limit_id(reason)),
        },
        uncertainty: None,
    })
}

fn scalar(
    p: &ProjectionSection,
    data: &Observations<'_>,
    use_voltage: f64,
    target_life: f64,
) -> Result<out::ProjectionSummary, CliError> {
    let use_condition = UseCondition {
        voltage: use_voltage,
        area_ratio: p.area_ratio,
        temperature_factor: p.temperature_factor,
    };
    let target = Target {
        fraction: p.target_fraction,
        life: target_life,
    };
    let (result, uncertain, tau_declared) = match &p.uncertainty {
        None => {
            let result = projection::project(data, &use_condition, &target)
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
            let r = unc::project_with_uncertainty(data, &use_condition, &target, &declared)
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
        use_voltage,
        area_ratio: p.area_ratio,
        temperature_factor: temperature_factor(p.temperature_factor, !tau_declared),
        target_fraction: p.target_fraction,
        target_life,
        laws,
        statement: statement_summary(result.statement)?,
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

// `peak_active` is the highest supplied voltage that adds damage, in volts.
fn profile_max_voltage(
    max_voltage: MaxVoltage,
    peak_active: f64,
) -> Result<out::ProfileMaxVoltage, CliError> {
    Ok(match max_voltage {
        MaxVoltage::Limit(v) => {
            let limit = finite("max_voltage.limit", v)?;
            let scale = finite("max_voltage.scale", limit / peak_active)?;
            // A zero factor would turn every level off instead of giving `limit`.
            if scale <= 0.0 {
                return Err(CliError::Run(
                    "[projection] max_voltage.scale rounds to zero".into(),
                ));
            }
            // A subnormal factor can be positive yet overshoot the limit by a
            // large fraction. Allow ordinary relative roundoff at the solved peak.
            if scale.is_subnormal() && scale * peak_active - limit > f64::EPSILON * limit {
                return Err(CliError::Run(
                    "[projection] max_voltage.scale rounds the peak above the solved limit".into(),
                ));
            }
            out::ProfileMaxVoltage::Limit { limit, scale }
        }
        MaxVoltage::NoLimit(reason) => out::ProfileMaxVoltage::NoLimit {
            no_limit: no_limit_id(reason),
        },
    })
}

fn profile_law_summary(l: ProfileLawProjection) -> Result<out::ProfileLawSummary, CliError> {
    Ok(out::ProfileLawSummary {
        law: law_id(l.law),
        fit: fit_summary(l.fit)?,
        delta_aic: finite("delta_aic", l.delta_aic)?,
        candidate: l.candidate,
        life: finite("life", l.life)?,
        interval_95: interval_summary(l.interval)?,
        life_over_longest: finite("life_over_longest", l.life_over_longest)?,
        // After `life`: the scale can overflow while the life stays finite.
        effective_scale: finite("effective_scale", l.effective_scale)?,
        period_average_bound: l
            .period_average_bound
            .map(|b| finite("period_average_bound", b))
            .transpose()?,
        max_voltage: None,
    })
}

fn profile(
    p: &ProjectionSection,
    data: &Observations<'_>,
    levels: &[ProfileLevel],
) -> Result<out::ProfileSummary, CliError> {
    let library: Vec<Level> = levels
        .iter()
        .map(|l| Level {
            voltage: l.voltage,
            fraction: l.fraction,
        })
        .collect();
    let use_profile = UseProfile {
        levels: &library,
        period: p.period,
        temperature_factor: p.temperature_factor,
        area_ratio: p.area_ratio,
    };
    let refused = |e| CliError::Run(format!("[projection]: {e}"));
    let result = project_profile(data, &use_profile, p.target_fraction).map_err(refused)?;
    let mut laws = result
        .laws
        .into_iter()
        .map(profile_law_summary)
        .collect::<Result<Vec<_>, _>>()?;
    if let Some(life) = p.target_life {
        let target = Target {
            fraction: p.target_fraction,
            life,
        };
        let solved = max_profile_voltage(data, &use_profile, &target).map_err(refused)?;
        let peak_active = library
            .iter()
            .filter(|l| l.voltage > 0.0 && l.fraction > 0.0)
            .map(|l| l.voltage)
            .fold(0.0, f64::max);
        // Both library calls return the laws in `Law::ALL` order.
        for (row, s) in laws.iter_mut().zip(solved) {
            row.max_voltage = Some(profile_max_voltage(s.max_voltage, peak_active)?);
        }
    }
    let e = result.extrapolation;
    Ok(out::ProfileSummary {
        levels: levels
            .iter()
            .map(|l| out::ProfileLevel {
                voltage: l.voltage,
                fraction: l.fraction,
            })
            .collect(),
        period: p.period,
        area_ratio: p.area_ratio,
        // `[projection.uncertainty]` is refused with `levels`: τ is exact.
        temperature_factor: temperature_factor(p.temperature_factor, true),
        target_fraction: p.target_fraction,
        target_life: p.target_life,
        laws,
        statement: statement_summary(result.statement)?,
        extrapolation: out::ProfileExtrapolation {
            highest_over_highest: finite("highest_over_highest", e.highest_over_highest)?,
            lowest_over_lowest: finite("lowest_over_lowest", e.lowest_over_lowest)?,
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

pub(super) fn run(p: &ProjectionSection) -> Result<out::ProjectionReport, CliError> {
    let data = Observations {
        times: &p.times,
        censored: &p.censored,
        voltage: &p.voltage,
    };
    // Input validation refuses every other combination with a named message.
    match (p.use_voltage, &p.levels, p.target_life) {
        (Some(v), None, Some(life)) => scalar(p, &data, v, life).map(out::ProjectionReport::Scalar),
        (None, Some(levels), _) => profile(p, &data, levels).map(out::ProjectionReport::Profile),
        _ => Err(CliError::Invalid(
            "[projection] needs exactly one of projection.use_voltage and projection.levels".into(),
        )),
    }
}

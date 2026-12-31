//! `[mixture]` (#882) on `frenkel::stats::mixture`.

use std::borrow::Cow;

use frenkel::stats::mixture::{
    fit_bimodal, scale_modes_to_area, BimodalFit, MixtureError, NotBimodalReason,
};
use frenkel::stats::weibull::{Interval, Weibull};

use crate::error::CliError;
use crate::input::{MixtureScalingSection, MixtureSection, Quantity};
use crate::output::mixture::{
    MixtureAtQuantile, MixtureAtValue, MixtureMode, MixtureScaling, MixtureSingle, MixtureSummary,
    ScaledMixture, ScaledMode, WEIGHT_RULE, WEIGHT_RULE_SOURCE,
};
use crate::output::Column;

type Columns = Vec<(Cow<'static, str>, Column)>;

fn refused(e: &dyn std::fmt::Display) -> CliError {
    CliError::Run(format!("[mixture]: {e}"))
}

/// The `t_BD` and `censored` columns the integrator wrote.
///
/// A sample that never breaks down under a stress with no end has
/// `t_BD = inf`, which is not a censoring time: the run is refused, not
/// fitted without it.
fn integrator_data(columns: &Columns) -> Result<(Cow<'_, [f64]>, &[bool]), CliError> {
    let find = |name: &str| columns.iter().find(|(h, _)| h == name).map(|(_, c)| c);
    let missing = || refused(&"the run wrote no t_BD and censored columns");
    let t_bd: Cow<'_, [f64]> = match find("t_BD") {
        Some(Column::Float(t)) => Cow::Borrowed(t),
        // A constant current: a stress failure leaves the cell empty.
        Some(Column::OptionalFloat(t)) => {
            let failed = t.iter().filter(|t| t.is_none()).count();
            if failed > 0 {
                return Err(refused(&format!(
                    "{failed} sample(s) stopped with a stress_failure, so they have no t_BD \
                     and no censoring time"
                )));
            }
            Cow::Owned(t.iter().copied().flatten().collect())
        }
        _ => return Err(missing()),
    };
    let Some(Column::Flag(censored)) = find("censored") else {
        return Err(missing());
    };
    let unbounded = t_bd.iter().filter(|t| t.is_infinite()).count();
    if unbounded > 0 {
        return Err(refused(&format!(
            "{unbounded} sample(s) never broke down and the stress has no end, so they have no \
             finite censoring time; end the stress at a finite time to censor them there"
        )));
    }
    Ok((t_bd, censored))
}

/// Runs `[mixture]`, returning its summary and, for user `samples`, the
/// per-sample table.
pub(super) fn run(
    m: &MixtureSection,
    columns: &Columns,
) -> Result<(MixtureSummary, Columns), CliError> {
    let quantity = m.quantity.unwrap_or(Quantity::TBd);
    let mut table = Columns::new();
    let (fit, data_source) = match &m.samples {
        Some(samples) => {
            let censored = m
                .censored
                .clone()
                .unwrap_or_else(|| vec![false; samples.len()]);
            let fit = fit_bimodal(samples, &censored);
            #[allow(clippy::cast_possible_truncation)]
            let index = (0..samples.len() as u32).collect();
            table.push(("sample".into(), Column::Index(index)));
            table.push((quantity.name().into(), Column::Float(samples.clone())));
            table.push(("censored".into(), Column::Flag(censored)));
            (fit, "user")
        }
        None => {
            let (t_bd, censored) = integrator_data(columns)?;
            (fit_bimodal(&t_bd, censored), "integrator")
        }
    };
    let summary = match fit {
        Ok(fit) if fit.bounds_out_of_range => return Err(out_of_range()),
        Ok(fit) => bimodal(&fit, m.area_scaling.as_ref())?,
        Err(MixtureError::NotBimodal(n)) if n.single.eta_bounds_out_of_range => {
            return Err(out_of_range())
        }
        Err(MixtureError::NotBimodal(n)) => MixtureSummary {
            n: n.single.n,
            failures: n.single.failures,
            verdict: "not_bimodal".to_owned(),
            reason: Some(
                match n.reason {
                    NotBimodalReason::NoAdmissibleFit => "no_admissible_fit",
                    NotBimodalReason::SelectionPrefersSingle => "selection_prefers_single",
                }
                .to_owned(),
            ),
            mixture_aic: n.mixture_aic,
            single_aic: n.single_aic,
            single: Some(MixtureSingle {
                beta: n.single.beta,
                beta_bounds_95: n.single.beta_bounds.into(),
                eta: n.single.eta,
                eta_bounds_95: n.single.eta_bounds.into(),
                log_likelihood: n.single.log_likelihood,
            }),
            area_scaling: m.area_scaling.as_ref().map(|s| MixtureScaling {
                area_ratio: s.ratio(),
                available: false,
                reason: Some(
                    "the verdict is not_bimodal: there are no modes to scale, and the \
                     one-Weibull fit is not scaled in their place"
                        .to_owned(),
                ),
                scaled: None,
            }),
            ..empty()
        },
        Err(e) => return Err(refused(&e)),
    };
    check_representable(&summary)?;
    let summary = MixtureSummary {
        quantity: quantity.name().to_owned(),
        unit: quantity.unit().to_owned(),
        data_source: data_source.to_owned(),
        ..summary
    };
    Ok((summary, table))
}

/// Refuses a fit with a number outside the floating-point range: JSON would
/// write it as `null`, which in a fit means an unbounded upper side only.
fn check_representable(s: &MixtureSummary) -> Result<(), CliError> {
    let single = s
        .single
        .as_ref()
        .map(|m| (&m.beta_bounds_95, m.beta, &m.eta_bounds_95, m.eta));
    let modes = [&s.intrinsic, &s.extrinsic]
        .into_iter()
        .flatten()
        .map(|m| (&m.beta_bounds_95, m.beta, &m.eta_bounds_95, m.eta));
    let parameters = single.into_iter().chain(modes).all(|(bb, beta, eb, eta)| {
        [beta, eta].iter().all(|x| x.is_finite() && *x > 0.0)
            && [bb.lower, eb.lower].iter().all(|x| x.is_finite())
    });
    let likelihoods = [
        s.log_likelihood,
        s.single.as_ref().map(|m| m.log_likelihood),
        s.mixture_aic,
        Some(s.single_aic),
    ];
    if parameters && likelihoods.iter().flatten().all(|x| x.is_finite()) {
        Ok(())
    } else {
        Err(out_of_range())
    }
}

fn out_of_range() -> CliError {
    refused(
        &"a fitted value or bound is outside the floating-point range; give the samples in a \
          unit that brings them closer to one",
    )
}

/// A summary with every optional key absent.
fn empty() -> MixtureSummary {
    MixtureSummary {
        quantity: String::new(),
        unit: String::new(),
        data_source: String::new(),
        n: 0,
        failures: 0,
        verdict: String::new(),
        reason: None,
        p: None,
        p_bounds_95: None,
        intrinsic: None,
        extrinsic: None,
        bounds_regular: None,
        log_likelihood: None,
        mixture_aic: None,
        single_aic: 0.0,
        single: None,
        area_scaling: None,
    }
}

fn mode(w: Weibull, beta: Interval, eta: Interval) -> MixtureMode {
    MixtureMode {
        beta: w.beta,
        beta_bounds_95: beta.into(),
        eta: w.eta,
        eta_bounds_95: eta.into(),
    }
}

fn bimodal(
    fit: &BimodalFit,
    scaling: Option<&MixtureScalingSection>,
) -> Result<MixtureSummary, CliError> {
    Ok(MixtureSummary {
        n: fit.n,
        failures: fit.failures,
        verdict: "bimodal".to_owned(),
        p: Some(fit.p),
        p_bounds_95: Some(fit.p_bounds.into()),
        intrinsic: Some(mode(fit.intrinsic, fit.beta_i_bounds, fit.eta_i_bounds)),
        extrinsic: Some(mode(fit.extrinsic, fit.beta_e_bounds, fit.eta_e_bounds)),
        bounds_regular: Some(fit.bounds_regular),
        log_likelihood: Some(fit.log_likelihood),
        mixture_aic: Some(fit.aic),
        single_aic: fit.single_aic,
        area_scaling: scaling.map(|s| scale(fit, s)).transpose()?,
        ..empty()
    })
}

fn scale(fit: &BimodalFit, s: &MixtureScalingSection) -> Result<MixtureScaling, CliError> {
    let area_ratio = s.ratio();
    let scaled = scale_modes_to_area(fit, area_ratio).map_err(|e| refused(&e))?;
    // An extreme ratio on a small slope overflows `eta`; JSON would write
    // that as `null`.
    let finite = |x: f64| {
        if x.is_finite() && x > 0.0 {
            Ok(x)
        } else {
            Err(refused(&format!(
                "area ratio {area_ratio:e} takes a scaled value out of the floating-point range"
            )))
        }
    };
    let scaled_mode = |w: Weibull| {
        Ok::<_, CliError>(ScaledMode {
            beta: w.beta,
            eta: finite(w.eta)?,
        })
    };
    let at_values = s
        .values
        .iter()
        .flatten()
        .map(|&value| MixtureAtValue {
            value,
            probability: scaled.cdf(value),
        })
        .collect();
    let at_quantiles = s
        .quantiles
        .iter()
        .flatten()
        .map(|&p| {
            let value = finite(scaled.quantile(p).map_err(|e| refused(&e))?)?;
            Ok(MixtureAtQuantile { p, value })
        })
        .collect::<Result<_, CliError>>()?;
    Ok(MixtureScaling {
        area_ratio,
        available: true,
        reason: None,
        scaled: Some(ScaledMixture {
            p: scaled.p,
            weight_rule: WEIGHT_RULE.to_owned(),
            weight_rule_source: WEIGHT_RULE_SOURCE.to_owned(),
            intrinsic: scaled_mode(scaled.intrinsic)?,
            extrinsic: scaled_mode(scaled.extrinsic)?,
            at_values,
            at_quantiles,
        }),
    })
}

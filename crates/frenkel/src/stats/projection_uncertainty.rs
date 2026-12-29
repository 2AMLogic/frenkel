//! Declared parameter uncertainty in a lifetime projection (M11, issue #405,
//! part of #402).
//!
//! [`super::projection`] gives a delta-method interval of the **fit** (sampling
//! uncertainty) and treats the temperature factor `τ` and the target fraction
//! `F` as exact. This module leaves that output untouched and adds, beside it,
//! the effect of a declared uncertainty on `τ` and on `F` (through
//! `c = -ln(1 - F) / ρ`), using the propagation primitive of [`super::uncertainty`]
//! (one row type, designed once: `docs/design/m11-parameter-uncertainty.md`).
//!
//! # The function propagated
//!
//! For one fitted law, with `a_u = a + b x_u` and `β` held at the fit,
//!
//! ```text
//! t_F = τ · exp(a_u) · c^(1/β),      c = -ln(1 - F) / ρ
//! ```
//!
//! (the module documentation of [`super::projection`] derives it). `ln t_F` is
//! linear in `ln τ` (sensitivity exactly 1), so a standard uncertainty `σ_τ`
//! on `τ` gives a standard deviation `σ_τ / τ` of `ln t_F`. The sensitivity to
//! `F` is `∂ln t_F/∂F = 1 / (β (1 - F) L)` with `L = ln(1/(1 - F))`
//! (**derived**), and the second derivative is that times
//! `(L - 1) / ((1 - F) L)`. Both are used in closed form: a finite difference
//! loses accuracy as `F` approaches 1.
//!
//! # Three intervals, and what is not merged
//!
//! The sampling variance is that of the fit's `ln t_F`, the one behind the fit
//! interval ([`super::projection`]), with `z` = [`super::projection::Z_95`].
//! Lives are carried as `ln t_F` up to the interval bounds, so that only a
//! bound itself can overflow or underflow. The parameter
//! interval uses the parameter variance alone, and the combined interval
//! their sum (independent: [`INDEPENDENCE`]). Each is `t_F exp(±z sd)` with
//! the same `z`. The spread across rate laws (the statement of
//! [`super::projection::Statement`]) is **not** parameter uncertainty: it is carried
//! through unchanged and rendered as its own line.
//!
//! When nothing is declared the parameter interval is `None`, the combined
//! interval is the fit interval bit for bit, and the inputs are listed as
//! treated exact.

use std::fmt::Write as _;

use crate::comparison::Law;
use crate::parameter::Parameter;
use crate::stats::model_selection;
use crate::stats::projection::{
    ln_c, ln_life_at_scale, project, Observations, Projection, ProjectionError, Statement, Target,
    UseCondition, Z_95,
};
use crate::stats::projection_profile::life_under_levels;
use crate::stats::uncertainty::{
    propagate_ln, Alternative, Input, InputStatus, Propagation, Scale, UncertaintyError,
};
use crate::stats::weibull::Interval;

pub use crate::stats::uncertainty::INDEPENDENCE;

/// Name of the temperature-factor input in reports.
pub const TAU: &str = "temperature factor";
/// Name of the target-fraction input in reports.
pub const FRACTION: &str = "fraction";

/// What is declared about the two inputs the projection treats as exact.
///
/// `sigma` is the absolute standard uncertainty in the unit of the value
/// (`None`: nothing stated). Alternatives are evaluated one at a time and
/// reported as a range, apart from the variance.
#[derive(Debug, Clone, Copy, Default)]
pub struct Declared<'a> {
    /// Standard uncertainty of the temperature factor `τ`.
    pub temperature_factor_sigma: Option<f64>,
    /// Alternative sourced values of `τ`.
    pub temperature_factor_alternatives: &'a [Alternative<'a>],
    /// Standard uncertainty of the target fraction `F`.
    pub fraction_sigma: Option<f64>,
    /// Alternative sourced values of `F`.
    pub fraction_alternatives: &'a [Alternative<'a>],
}

/// Why an uncertain projection failed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ProjectionUncertaintyError {
    /// The projection itself failed.
    Projection(ProjectionError),
    /// The propagation refused a declaration or the function left its domain.
    Uncertainty(UncertaintyError),
}

impl std::fmt::Display for ProjectionUncertaintyError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Projection(e) => write!(f, "{e}"),
            Self::Uncertainty(e) => write!(f, "parameter uncertainty: {e}"),
        }
    }
}

impl std::error::Error for ProjectionUncertaintyError {}

impl From<ProjectionError> for ProjectionUncertaintyError {
    fn from(e: ProjectionError) -> Self {
        Self::Projection(e)
    }
}

impl From<UncertaintyError> for ProjectionUncertaintyError {
    fn from(e: UncertaintyError) -> Self {
        Self::Uncertainty(e)
    }
}

/// One law's projected life with the three intervals.
#[derive(Debug, Clone, PartialEq)]
pub struct LawUncertainty<'a> {
    /// The law.
    pub law: Law,
    /// The projected life (the fit's own value).
    pub life: f64,
    /// The 95 % interval of the fit (sampling), as in [`super::projection`].
    pub fit_interval: Interval,
    /// The 95 % interval from the declared parameters alone; `None` when no
    /// input has a positive uncertainty.
    pub parameter_interval: Option<Interval>,
    /// The 95 % interval from sampling and parameters; the fit interval
    /// itself when no input has a positive uncertainty.
    pub combined_interval: Interval,
    /// The propagation: sensitivity rows, dominant input, exact list,
    /// alternative ranges.
    pub propagation: Propagation<'a>,
}

/// A projection with parameter uncertainty beside it.
#[derive(Debug, Clone, PartialEq)]
pub struct UncertainProjection<'a> {
    /// The unchanged projection, including the spread across rate laws.
    pub projection: Projection,
    /// One entry per law, in the order of `projection.laws`.
    pub laws: Vec<LawUncertainty<'a>>,
}

fn interval(ln_life: f64, sd_ln: f64) -> Interval {
    Interval {
        lower: (ln_life - Z_95 * sd_ln).exp(),
        upper: (ln_life + Z_95 * sd_ln).exp(),
    }
}

/// [`project`], and for each law the effect of the declared uncertainty of
/// `τ` and `F`.
///
/// # Errors
///
/// [`ProjectionUncertaintyError::Projection`] as [`project`];
/// [`ProjectionUncertaintyError::Uncertainty`] for an invalid declaration
/// (negative or non-finite `σ`, empty citation, …) or a `τ`/`F` (nominal, at a
/// finite-difference point or at an alternative) outside the function's
/// domain.
pub fn project_with_uncertainty<'a>(
    data: &Observations<'_>,
    use_cond: &UseCondition,
    target: &Target,
    declared: &Declared<'a>,
) -> Result<UncertainProjection<'a>, ProjectionUncertaintyError> {
    let projection = project(data, use_cond, target)?;
    // `ln t_F` is linear in `ln τ` with slope exactly 1.
    let mut tau =
        Input::new(TAU, Parameter::assumed(use_cond.temperature_factor, "1")).power_law(1.0);
    if let Some(s) = declared.temperature_factor_sigma {
        tau = tau.with_standard_uncertainty(s);
    }
    tau = tau.with_alternatives(declared.temperature_factor_alternatives);
    // `L = -ln(1 - F)` and `1 - F`, for the derivatives of `ln t_F` in `F`.
    let (hazard, survival) = (-(-target.fraction).ln_1p(), 1.0 - target.fraction);
    let mut fraction = Input::new(FRACTION, Parameter::assumed(target.fraction, "1"));
    if let Some(s) = declared.fraction_sigma {
        fraction = fraction.with_standard_uncertainty(s);
    }
    fraction = fraction.with_alternatives(declared.fraction_alternatives);

    let mut laws = Vec::with_capacity(projection.laws.len());
    for lp in &projection.laws {
        let x_u = model_selection::covariate(lp.law, use_cond.voltage);
        let a_u = lp.fit.intercept + lp.fit.slope * x_u;
        let (beta, rho) = (lp.fit.beta, use_cond.area_ratio);
        let slope = 1.0 / (beta * survival * hazard);
        let relative_curvature = (hazard - 1.0) / (survival * hazard);
        let inputs = [
            tau.clone(),
            fraction.clone().derivatives(slope, relative_curvature),
        ];
        // `ln c` is taken as `ln(-ln(1 - F)) - ln ρ`, so `c` itself may
        // underflow. NaN outside the domain is refused by the propagation.
        let ln_life = |x: &[f64]| -> f64 {
            ln_c(x[1], rho).map_or(f64::NAN, |l| ln_life_at_scale(&lp.fit, a_u, x[0].ln(), l))
        };
        // The fit's own `ln t_F` and its standard error.
        let estimate = life_under_levels(
            lp.law,
            &lp.fit,
            data,
            &[(x_u, 1.0)],
            use_cond.temperature_factor.ln(),
            ln_c(target.fraction, rho)?,
        )?;
        let (fit_life, fit_interval) = (lp.life, lp.interval);
        let propagation = propagate_ln(&inputs, ln_life, Some(estimate.sd_ln * estimate.sd_ln))?;
        let declared_any = propagation.parameter_variance > 0.0;
        let parameter_interval =
            declared_any.then(|| interval(estimate.ln_life, propagation.parameter_sd()));
        let combined_interval = if declared_any {
            interval(estimate.ln_life, propagation.combined_sd())
        } else {
            fit_interval
        };
        laws.push(LawUncertainty {
            law: lp.law,
            life: fit_life,
            fit_interval,
            parameter_interval,
            combined_interval,
            propagation,
        });
    }
    Ok(UncertainProjection { projection, laws })
}

fn scale_symbol(s: Scale) -> &'static str {
    match s {
        Scale::Linear => "dln y/dx",
        Scale::Log => "dln y/dln x",
    }
}

fn pair(i: &Interval) -> String {
    format!("[{:.4e}, {:.4e}]", i.lower, i.upper)
}

/// The plain-text report: per law the three intervals, the dominant input,
/// the inputs treated as exact and the sensitivity table, then the spread
/// across rate laws on its own line.
#[must_use]
pub fn render_uncertainty(u: &UncertainProjection<'_>) -> String {
    let mut s = String::new();
    let _ = writeln!(s, "Parameter uncertainty ({INDEPENDENCE}).");
    for l in &u.laws {
        let _ = writeln!(s, "{}: life {:.4e}", l.law.heading(), l.life);
        let _ = writeln!(s, "  fit interval (sampling): {}", pair(&l.fit_interval));
        match &l.parameter_interval {
            Some(p) => {
                let _ = writeln!(s, "  parameter interval:      {}", pair(p));
            }
            None => {
                let _ = writeln!(s, "  parameter interval:      none declared");
            }
        }
        let _ = writeln!(
            s,
            "  combined interval:       {}",
            pair(&l.combined_interval)
        );
        let p = &l.propagation;
        let _ = writeln!(
            s,
            "  dominant input: {}; treated exact: {}; first order adequate: {}",
            p.dominant.unwrap_or("none"),
            if p.treated_exact().is_empty() {
                "none".to_string()
            } else {
                p.treated_exact().join(", ")
            },
            if p.first_order_adequate() {
                "yes"
            } else {
                "NO"
            },
        );
        let _ = writeln!(
            s,
            "  | input | status | scale | sensitivity | variance of ln y |"
        );
        for r in &p.inputs {
            let _ = writeln!(
                s,
                "  | {} | {} | {} | {:.6e} | {:.6e} |",
                r.name,
                r.status.label(),
                scale_symbol(r.scale),
                r.sensitivity,
                r.variance
            );
        }
        for sp in &p.spreads {
            let _ = writeln!(
                s,
                "  alternatives of {}: {:.4e} ({}) to {:.4e} ({}) (a range, not in the intervals)",
                sp.input, sp.low.0, sp.low.1.citation, sp.high.0, sp.high.1.citation
            );
        }
    }
    let _ = match &u.projection.statement {
        Statement::Agree { low, high, .. } => writeln!(
            s,
            "Spread across rate laws (not parameter uncertainty): {low:.4e} to {high:.4e}."
        ),
        Statement::Disagree { ratio, .. } => writeln!(
            s,
            "Spread across rate laws (not parameter uncertainty): ratio {ratio:.2}, no single number."
        ),
    };
    s
}

/// The status of an input by name in a law's propagation, for callers.
#[must_use]
pub fn status_of(l: &LawUncertainty<'_>, name: &str) -> Option<InputStatus> {
    l.propagation
        .inputs
        .iter()
        .find(|r| r.name == name)
        .map(|r| r.status)
}

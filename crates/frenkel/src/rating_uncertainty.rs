//! Declared parameter uncertainty in a voltage rating (M11, issue #405, part
//! of #402).
//!
//! [`crate::rating::rate`] finds the largest bias for a budget given a [`Reference`]
//! whose fraction is an input without stated uncertainty. This module leaves
//! that output untouched and adds, beside each found rating, the effect of a
//! declared uncertainty on the reference fraction `F_ref` and, for the power
//! law, on its exponent `n`, using the propagation primitive of
//! [`crate::stats::uncertainty`] (one row type, designed once:
//! `docs/design/m11-parameter-uncertainty.md`). The output is the rated peak
//! bias `V`.
//!
//! # The functions propagated
//!
//! - **`F_ref`, every law**: `V(F_ref)` is the peak bias [`crate::rating::rate`]
//!   returns with the reference fraction replaced. It is differentiated by
//!   the primitive's central difference, so it needs no per-law derivation;
//!   the bisection tolerance ([`crate::rating::LN_SCALE_TOL`]) bounds the noise.
//! - **`n`, power law, constant held budget**: the law is `λ = λ_ref (V/V_ref)^n`
//!   and damage adds linearly, so a held bias `V` for `t` reaches the failure
//!   damage when `(V/V_ref)^n λ(V_ref) t = λ(V_ref) t_ref Q`, with
//!   `Q = ` [`crate::rating::failure_damage_ratio`] (**derived**):
//!
//!   ```text
//!   ln V = ln V_ref + (ln t_ref + ln Q - ln t) / n
//!   ```
//!
//!   so `∂ln V/∂n = -ln(V/V_ref) / n`, and the parameter standard deviation of
//!   `ln V` from `σ_n` alone is `σ_n |ln(V/V_ref)| / n`. For this law the
//!   function above, with both `F_ref` and `n`, is evaluated in closed form
//!   (its nominal value is checked against [`crate::rating::rate`]).
//!
//! The other laws' acceleration parameters are fixed inside the anchored laws
//! ([`crate::comparison::AnchoredLaws`]) and are not inputs here. A declared
//! exponent is therefore listed as **unused** for them, never silently
//! dropped, and those parameters are not counted among the inputs treated as
//! exact (they are not inputs at all).
//!
//! The interval is `V exp(±z sd)` with `z = ` [`Z_95`] on `ln V`.
//! There is no sampling term (the rating is a function of declared inputs
//! only). A `NoLimit` rating has nothing to propagate and carries none.

use crate::comparison::Law;
use crate::parameter::{Parameter, Source};
use crate::rating::{failure_damage_ratio, rate, Limit, Rating, RatingError, Reference, Request};
use crate::stats::projection::Z_95;
use crate::stats::uncertainty::{
    propagate, Alternative, Input, Propagation, Scale, UncertaintyError,
};
use crate::stats::weibull::Interval;
use crate::stress::schedule::Terminal;
use std::fmt::Write as _;

pub use crate::stats::uncertainty::INDEPENDENCE;

/// Name of the reference-fraction input in reports.
pub const REFERENCE_FRACTION: &str = "reference fraction";
/// Name of the power-law exponent input in reports.
pub const EXPONENT: &str = "exponent n";

/// What is declared. `sigma` is the absolute standard uncertainty in the unit
/// of the value; `None` states nothing.
#[derive(Debug, Clone, Copy, Default)]
pub struct Declared<'a> {
    /// Standard uncertainty of the reference fraction `F_ref`.
    pub reference_fraction_sigma: Option<f64>,
    /// Alternative sourced values of `F_ref`.
    pub reference_fraction_alternatives: &'a [Alternative],
    /// Standard uncertainty of the power-law exponent `n`.
    pub exponent_sigma: Option<f64>,
    /// Alternative sourced values of `n`.
    pub exponent_alternatives: &'a [Alternative],
}

impl Declared<'_> {
    fn exponent_declared(&self) -> bool {
        self.exponent_sigma.is_some() || !self.exponent_alternatives.is_empty()
    }
}

/// Why an uncertain rating failed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RatingUncertaintyError {
    /// The rating itself failed.
    Rating(RatingError),
    /// The propagation refused a declaration or the function left its domain.
    Uncertainty(UncertaintyError),
    /// An exponent was declared but the budget is not one held bias, for
    /// which the power-law closed form is derived.
    ExponentNeedsHeldBudget,
}

impl std::fmt::Display for RatingUncertaintyError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Rating(e) => write!(f, "{e}"),
            Self::Uncertainty(e) => write!(f, "parameter uncertainty: {e}"),
            Self::ExponentNeedsHeldBudget => f.write_str(
                "an exponent uncertainty needs a budget of one held bias (the closed form is derived for it)",
            ),
        }
    }
}

impl std::error::Error for RatingUncertaintyError {}

impl From<RatingError> for RatingUncertaintyError {
    fn from(e: RatingError) -> Self {
        Self::Rating(e)
    }
}

impl From<UncertaintyError> for RatingUncertaintyError {
    fn from(e: UncertaintyError) -> Self {
        Self::Uncertainty(e)
    }
}

/// One law's rating with the parameter interval of the rated bias.
#[derive(Debug, Clone, PartialEq)]
pub struct LawBias {
    /// The unchanged rating.
    pub rating: Rating,
    /// The propagation, `None` when the rating is a `NoLimit`.
    pub propagation: Option<Propagation>,
    /// The 95 % interval of the rated peak bias from the declared parameters;
    /// `None` when no input has a positive uncertainty or there is no limit.
    pub parameter_interval: Option<Interval>,
    /// Declared inputs this law does not use (reported, not dropped).
    pub unused: Vec<&'static str>,
}

/// The four ratings with parameter uncertainty beside them.
#[derive(Debug, Clone, PartialEq)]
pub struct UncertainRating {
    /// One entry per law, in [`Law::ALL`] order.
    pub laws: [LawBias; 4],
}

fn peak(ratings: &[Rating; 4], law: Law) -> f64 {
    ratings
        .iter()
        .find(|r| r.law == law)
        .and_then(|r| r.limit.peak_bias())
        .unwrap_or(f64::NAN)
}

/// The held bias and duration of a one-segment constant budget, if it is one.
fn held_budget(request: &Request<'_>) -> Option<f64> {
    let segs = request.schedule.segments();
    let [seg] = segs else { return None };
    match seg.terminals().first() {
        Some(Terminal::Driven { start, end }) if start == end => Some(request.schedule.end_time()),
        _ => None,
    }
}

/// [`rate`], and for each found rating the effect of the declared
/// uncertainty on the rated peak bias.
///
/// # Errors
///
/// [`RatingUncertaintyError::Rating`] as [`rate`];
/// [`RatingUncertaintyError::Uncertainty`] for an invalid declaration or a
/// value outside the function's domain (for example a fraction pushed outside
/// `(0, 1)` by a finite-difference step);
/// [`RatingUncertaintyError::ExponentNeedsHeldBudget`] for a declared exponent
/// with any other budget.
pub fn rate_with_uncertainty(
    request: &Request<'_>,
    declared: &Declared<'_>,
) -> Result<UncertainRating, RatingUncertaintyError> {
    let nominal = rate(request)?;
    let held = held_budget(request);
    if declared.exponent_declared() && held.is_none() {
        return Err(RatingUncertaintyError::ExponentNeedsHeldBudget);
    }
    let mut fraction = Input::new(
        REFERENCE_FRACTION,
        Parameter::new(request.reference.fraction, "1", Source::Assumed, None),
    );
    if let Some(s) = declared.reference_fraction_sigma {
        fraction = fraction.with_standard_uncertainty(s);
    }
    fraction = fraction.with_alternatives(declared.reference_fraction_alternatives);

    let mut out = Vec::with_capacity(4);
    for r in &nominal {
        let law = r.law;
        let Limit::Found { .. } = r.limit else {
            out.push(LawBias {
                rating: r.clone(),
                propagation: None,
                parameter_interval: None,
                unused: unused(law, declared),
            });
            continue;
        };
        let with_fraction = |f: f64| -> Request<'_> {
            Request {
                reference: Reference {
                    fraction: f,
                    ..request.reference
                },
                ..*request
            }
        };
        let propagation = match (law, held) {
            (Law::PowerLaw, Some(t)) => {
                let n0 = crate::comparison::AnchoredLaws::new(request.reference.voltage)
                    .power_law()
                    .exponent();
                let mut n = Input::new(EXPONENT, Parameter::new(n0, "1", Source::Assumed, None));
                if let Some(s) = declared.exponent_sigma {
                    n = n.with_standard_uncertainty(s);
                }
                n = n.with_alternatives(declared.exponent_alternatives);
                let rf = request.reference;
                let f = |x: &[f64]| -> f64 {
                    match failure_damage_ratio(
                        request.beta,
                        rf.area,
                        x[0],
                        request.area,
                        request.fraction,
                    ) {
                        Ok(q) => rf.voltage * ((rf.time.ln() + q.ln() - t.ln()) / x[1]).exp(),
                        Err(_) => f64::NAN,
                    }
                };
                propagate(&[fraction.clone(), n], f, None)?
            }
            _ => {
                let f = |x: &[f64]| -> f64 {
                    rate(&with_fraction(x[0])).map_or(f64::NAN, |rs| peak(&rs, law))
                };
                propagate(std::slice::from_ref(&fraction), f, None)?
            }
        };
        debug_assert!(propagation.nominal.is_finite());
        let parameter_interval = (propagation.parameter_variance > 0.0).then(|| {
            let sd = propagation.parameter_sd();
            Interval {
                lower: propagation.nominal * (-Z_95 * sd).exp(),
                upper: propagation.nominal * (Z_95 * sd).exp(),
            }
        });
        out.push(LawBias {
            rating: r.clone(),
            propagation: Some(propagation),
            parameter_interval,
            unused: unused(law, declared),
        });
    }
    let laws: [LawBias; 4] = out
        .try_into()
        .unwrap_or_else(|_| unreachable!("rate returns four laws"));
    Ok(UncertainRating { laws })
}

fn unused(law: Law, declared: &Declared<'_>) -> Vec<&'static str> {
    if law != Law::PowerLaw && declared.exponent_declared() {
        vec![EXPONENT]
    } else {
        Vec::new()
    }
}

fn law_name(law: Law) -> &'static str {
    match law {
        Law::ThermochemicalE => "E model",
        Law::OneOverE => "1/E",
        Law::PowerLaw => "power law",
        Law::HydrogenRelease => "hydrogen release",
    }
}

/// The plain-text report: per law the rated bias, its parameter interval, the
/// dominant input, the inputs treated as exact and the sensitivity rows.
#[must_use]
pub fn render_uncertainty(u: &UncertainRating) -> String {
    let mut s = String::new();
    let _ = writeln!(
        s,
        "Parameter uncertainty of the rated bias ({INDEPENDENCE})."
    );
    for l in &u.laws {
        let name = law_name(l.rating.law);
        let Some(p) = &l.propagation else {
            let _ = writeln!(s, "{name}: no limit, nothing to propagate");
            continue;
        };
        let _ = writeln!(s, "{name}: rated bias {:.6} V", p.nominal);
        match &l.parameter_interval {
            Some(i) => {
                let _ = writeln!(
                    s,
                    "  parameter interval: [{:.6}, {:.6}] V",
                    i.lower, i.upper
                );
            }
            None => {
                let _ = writeln!(s, "  parameter interval: none declared");
            }
        }
        let exact = p.treated_exact();
        let _ = writeln!(
            s,
            "  dominant input: {}; treated exact: {}; unused declarations: {}; first order adequate: {}",
            p.dominant.unwrap_or("none"),
            if exact.is_empty() { "none".to_string() } else { exact.join(", ") },
            if l.unused.is_empty() { "none".to_string() } else { l.unused.join(", ") },
            if p.first_order_adequate() { "yes" } else { "NO" },
        );
        for r in &p.inputs {
            let _ = writeln!(
                s,
                "  | {} | {} | {} | {:.6e} | {:.6e} |",
                r.name,
                r.status.label(),
                match r.scale {
                    Scale::Linear => "dln y/dx",
                    Scale::Log => "dln y/dln x",
                },
                r.sensitivity,
                r.variance
            );
        }
        for sp in &p.spreads {
            let _ = writeln!(
                s,
                "  alternatives of {}: {:.6} V ({}) to {:.6} V ({}) (a range, not in the interval)",
                sp.input, sp.low.0, sp.low.1.citation, sp.high.0, sp.high.1.citation
            );
        }
    }
    s
}

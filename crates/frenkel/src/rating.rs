//! Voltage rating (M2, #71): the largest bias a stress budget may carry on a
//! given area at a given failure fraction, per rate law.
//!
//! Design: `docs/design/m2-kinetics.md`, section 7. Report:
//! `docs/reports/m2-rating.md`, whose table is [`render_markdown`] of
//! [`table`] byte for byte (`crates/frenkel/tests/rating.rs`).
//!
//! # A relative rating
//!
//! The comparison of #31 ([`crate::comparison`]) runs the four laws forward
//! as a ratio `t_use / t_stress`. A rating runs them backward: given a stress
//! budget (a [`Schedule`] or one duration), an area `A` and an allowed
//! failure fraction `F`, it finds the largest bias that keeps
//! `F(t_budget; A) ≤ F`.
//!
//! Every law's rate is `λ = λ_ref · AF` (note, section 3) and `λ_ref` is
//! `assumed`, so an absolute time is not meaningful and none is computed.
//! The caller instead supplies a [`Reference`]: "a constant `voltage` held
//! for `time` on `area` fails a fraction `fraction`". That fixes, for every
//! law, the damage at which a given fraction fails, and `λ_ref` cancels. The
//! rated bias therefore says how far the bias can move from the reference
//! and still give `F` at the budget. It is absolute in effect only when the
//! reference is a measurement; its [`Reference::source`] says which.
//!
//! # The failure damage `Γ_F`
//!
//! For a separable law the shape of the `t_BD` distribution does not depend
//! on the stress; only its scale moves (note, section 7). Written in the
//! cumulative damage `Γ = ∫ λ(drive(t)) dt`, failure is Weibull in `Γ` with
//! slope `β`, and the weakest-link area rule scales its scale parameter
//! (`docs/weibull-statistics.md`, section 5, \[textbook\]). The damage at
//! which a fraction `F` of area `A` has failed is then
//!
//! ```text
//! Γ_F(A, F) = λ(V_ref) t_ref (A_ref / A)^(1/β) (ln(1/(1−F)) / ln(1/(1−F_ref)))^(1/β)
//! ```
//!
//! [`failure_damage_ratio`] computes `Γ_F / (λ(V_ref) t_ref)` with
//! [`Weibull::scaled_to_area`] and [`Weibull::quantile`], not a second
//! implementation of the area rule. `β` comes from the caller (a #6 fit or
//! an M1 value) and is the same for the reference and the target.
//!
//! # The search
//!
//! The caller's schedule is a shape: all its biases are scaled together by
//! `s > 0` and the durations are fixed. `Γ(s)` increases with `s` for every
//! M2 law, so `ln Γ(s) − ln Γ_F = 0` has one root. It is found with
//! [`bisect`] on `x = ln s` over `[ln S_MIN, ln S_MAX]` ([`S_MIN`],
//! [`S_MAX`]) to [`LN_SCALE_TOL`], so the tolerance on `x` is a relative
//! tolerance on the bias. A damage that underflows to zero is read as below
//! any positive target, and one that overflows as above it, so the sign
//! that drives the bisection stays correct.
//!
//! When the bracket holds no root the result is a typed [`NoLimit`], never a
//! clamped number: [`NoLimit::BracketTop`] when the damage at the top of the
//! bracket is still below `Γ_F` (a budget so short that no bias in the
//! bracket fails `F`), [`NoLimit::BracketBottom`] when the damage at the
//! bottom already exceeds it (the target cannot be met). For the E model
//! [`rate`] caps the top of the bracket at the model's own field limit
//! `ΔH₀ / p_eff` ([`ThermochemicalE::model_validity`]), above which its
//! barrier would be negative. Hydrogen release has no zero-yield threshold
//! (note, section 2.4): its yield is a power of `V`, zero only at `V = 0`.
//!
//! # Where `Γ` comes from ([`Damage`])
//!
//! - Power law and E model: the closed forms of #61,
//!   [`ScheduledStress::power_law_cumulative`] and
//!   [`ScheduledStress::thermochemical_e_cumulative`], so there is one set
//!   of closed forms.
//! - 1/E and hydrogen release: [`GenerationRate::rate`] integrated along
//!   each segment with the shared [`GaussLegendre`] rule of order
//!   [`QUADRATURE_ORDER`] on [`SUBDIVISIONS`] equal sub-intervals, summed in
//!   segment order. Hydrogen release reads a current density; it gets the
//!   #31 anchor [`comparison::current_density`], which is `assumed` and not
//!   a conduction model (M4).
//!
//! # Accumulation assumption
//!
//! Linear damage summation, `Γ = Σᵢ ∫ λ dt` over the segments. For a
//! separable law this is the integrator's own exact time change (note,
//! section 5.2), so it adds no approximation inside the model. What is
//! assumed is that the Weibull slope `β` does not depend on the schedule
//! (note, section 7; it comes from the lattice, M1), and that every segment
//! sees the same oxide at the same temperature (held at the setpoint, #61).
//! Hydrogen release is not separable in the trait (it reads `J`); it is
//! summed the same way only because the assumed `J(V)` is a function of `V`
//! alone. That is `assumed`.
//!
//! # Validity is reported, not enforced
//!
//! Each found rating carries every entry of the drive at its peak bias, and
//! the oxide thickness, that lies outside the law's
//! [`Validity`](crate::kinetics::Validity), and it still carries the value.
//! [`Law::bounds_read`] records whether the law is checked against bounds
//! read from its paper: for the E model and 1/E it is not, so "no flag"
//! there means "no bound applied", as in #31. (The E model's paper is
//! \[read\] and its compared range is read, but the anchored law keeps the
//! form's own limit; see [`Law::bounds_read`].)
//!
//! # The laws
//!
//! [`rate`] uses the #31 anchored laws, [`AnchoredLaws::new`] at the
//! reference voltage: every law's `d ln λ / d ln V` is the sourced `n = 44`
//! there (Wu et al. 2002, 2.67 nm, 140 °C). Only `n = 44` is sourced; the
//! E-model and 1/E constants and `J ∝ V^6` are the anchor's assumptions, so
//! the spread between the laws away from the reference is the functional
//! form alone, not a prediction.
//!
//! # References
//!
//! - E. Y. Wu and R.-P. Vollertsen, "On the Weibull shape factor of
//!   intrinsic breakdown of dielectric films and its accurate experimental
//!   determination", IEEE Trans. Electron Devices 49(12), 2131 (2002):
//!   Weibull slope and area scaling. \[unchecked\]; the area rule used here
//!   is the \[textbook\] derivation of `docs/weibull-statistics.md`.
//! - J. W. McPherson, *Reliability Physics and Engineering: Time-to-Failure
//!   Modeling*, Springer (2010): field-acceleration models and their
//!   extrapolation. \[unchecked\]; nothing is taken from it.
//! - E. Y. Wu et al., IBM J. Res. Dev. 46, 287 (2002),
//!   doi:10.1147/rd.462.0287: `n = 44`, through [`crate::comparison`].
//!
//! Every table input is a [`Parameter`] or a named constant with a row in
//! `docs/data-provenance.md`.

use std::cell::Cell;
use std::fmt;
use std::fmt::Write as _;

use crate::comparison::{self, AnchoredLaws, Law};
use crate::kinetics::power_law::PowerLaw;
use crate::kinetics::thermochemical_e::ThermochemicalE;
use crate::kinetics::{Drive, GenerationRate, OutOfRange};
use crate::numerics::quadrature::panel_edges;
use crate::numerics::{bisect, GaussLegendre, RootError};
use crate::parameter::{Parameter, Source};
use crate::stats::weibull::Weibull;
use crate::stress::schedule::{Schedule, ScheduleError, ScheduledStress, Segment, Terminal};

/// Absolute tolerance on `x = ln s` of the bisection, so a relative
/// tolerance on the rated bias. Numerical parameter, assumed: about 500 ulp
/// of an `x` of order 1, far below any printed digit.
pub const LN_SCALE_TOL: f64 = 1.0e-13;

/// Iteration cap of the bisection. Numerical parameter, assumed: the
/// bracket `[ln S_MIN, ln S_MAX]` is about 13.8 wide, and halving it to
/// [`LN_SCALE_TOL`] takes 47 steps.
pub const MAX_ITER: usize = 100;

/// Lowest scale `s` of the bracket. Assumed: a bias a thousand times below
/// the schedule shape, far below any rating the M2 laws are used for.
pub const S_MIN: f64 = 1.0e-3;

/// Highest scale `s` of the bracket. Assumed: a bias a thousand times above
/// the schedule shape.
pub const S_MAX: f64 = 1.0e3;

/// Order of the Gauss–Legendre rule of the quadrature path. Numerical
/// parameter, assumed; it integrates a polynomial of degree 31 exactly per
/// sub-interval.
pub const QUADRATURE_ORDER: usize = 16;

/// Equal sub-intervals per segment of the quadrature path. Numerical
/// parameter, assumed; fixed, so the sum is deterministic.
pub const SUBDIVISIONS: usize = 16;

/// The caller's anchor: a constant `voltage` (V) held for `time` (s) on
/// `area` (m²) fails a fraction `fraction` of parts. Its `source` is passed
/// into the output; [`Source::Assumed`] makes the rating relative to an
/// uncalibrated reference.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Reference {
    /// Constant bias of the reference stress, V.
    pub voltage: f64,
    /// Duration of the reference stress, s.
    pub time: f64,
    /// Area of the reference parts, m².
    pub area: f64,
    /// Fraction of the reference parts failed by `time`, in `(0, 1)`.
    pub fraction: f64,
    /// Where the reference comes from.
    pub source: Source,
}

/// What to rate: a dielectric (thickness, temperature, area), a stress
/// budget as a schedule shape, a target failure fraction, the Weibull slope
/// and the reference.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Request<'a> {
    /// Oxide thickness `t_ox`, m. Uniform field `E = V / t_ox` (M2).
    pub oxide_thickness: f64,
    /// Temperature, K, held for the whole budget and the reference.
    pub temperature: f64,
    /// Area of the rated parts, m².
    pub area: f64,
    /// Allowed failure fraction at the end of the budget, in `(0, 1)`.
    pub fraction: f64,
    /// Weibull slope `β`, the same for reference and target.
    pub beta: f64,
    /// The budget as a shape: its biases are scaled together by `s`, its
    /// durations are kept. A single duration is a one-segment constant
    /// schedule ([`Schedule::constant_voltage`]).
    pub schedule: &'a Schedule,
    /// The anchor.
    pub reference: Reference,
}

/// Why a bracket holds no rating.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoLimit {
    /// The damage at the top of the bracket is still below `Γ_F`: no bias
    /// in the bracket fails `F` within the budget.
    BracketTop,
    /// [`rate`] capped the top of the E model's bracket at the model's own
    /// field limit, and either the damage there is still below `Γ_F` or the
    /// cap lies at or below the bottom of the bracket. The model cannot be
    /// used to a rating within its stated validity.
    FieldLimit,
    /// The damage at the bottom of the bracket already exceeds `Γ_F`: the
    /// target cannot be met.
    BracketBottom,
}

/// The rating of one law.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Limit {
    /// A root was found.
    Found {
        /// The scale `s` applied to the schedule shape.
        scale: f64,
        /// `s · max |V|` over the shape, V.
        peak_bias: f64,
        /// `peak_bias / t_ox`, V/m (uniform field, M2).
        field: f64,
    },
    /// No root in the bracket; nothing is clamped.
    NoLimit(NoLimit),
}

impl Limit {
    /// The peak bias, if found.
    #[must_use]
    pub const fn peak_bias(&self) -> Option<f64> {
        match *self {
            Self::Found { peak_bias, .. } => Some(peak_bias),
            Self::NoLimit(_) => None,
        }
    }
}

/// [`rate_law`]'s result: the limit and the validity flags at its peak
/// bias.
#[derive(Debug, Clone, PartialEq)]
pub struct Outcome {
    /// The limit.
    pub limit: Limit,
    /// Entries of the drive at the peak bias, and the oxide thickness,
    /// outside the law's validity. Empty for [`Limit::NoLimit`].
    pub out_of_range: Vec<OutOfRange>,
}

/// One law's rating from [`rate`].
#[derive(Debug, Clone, PartialEq)]
pub struct Rating {
    /// The law.
    pub law: Law,
    /// The limit.
    pub limit: Limit,
    /// As [`Outcome::out_of_range`].
    pub out_of_range: Vec<OutOfRange>,
    /// [`Law::bounds_read`]: whether "no flag" means "inside the paper's
    /// range" (true) or "no bound applied" (false).
    pub bounds_read: bool,
}

/// Why a rating could not be computed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RatingError {
    /// A parameter is not finite and positive, or is otherwise unusable;
    /// the text names it.
    Parameter(&'static str),
    /// A failure fraction (target or reference) is outside `(0, 1)`.
    Fraction,
    /// The schedule cannot be set on the M2 stack.
    Schedule(ScheduleError),
    /// Segment `segment` is open-ended (infinite duration). A rating needs a
    /// bounded time budget, so the schedule is refused.
    OpenEnded {
        /// Index of the open-ended segment.
        segment: usize,
    },
    /// The bisection failed.
    Root(RootError),
}

impl fmt::Display for RatingError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Parameter(what) => write!(f, "rating parameter: {what}"),
            Self::Fraction => f.write_str("failure fraction must lie in (0, 1)"),
            Self::Schedule(e) => write!(f, "rating schedule: {e}"),
            Self::OpenEnded { segment } => write!(
                f,
                "segment {segment} is open-ended; a rating needs a bounded time budget"
            ),
            Self::Root(e) => write!(f, "rating root find: {e}"),
        }
    }
}

impl std::error::Error for RatingError {}

impl From<ScheduleError> for RatingError {
    fn from(e: ScheduleError) -> Self {
        Self::Schedule(e)
    }
}

impl From<RootError> for RatingError {
    fn from(e: RootError) -> Self {
        Self::Root(e)
    }
}

/// How `Γ` is computed for a law.
#[derive(Clone, Copy)]
pub enum Damage<'a> {
    /// The power-law closed form of #61.
    PowerLaw(&'a PowerLaw),
    /// The E-model closed form of #61.
    ThermochemicalE(&'a ThermochemicalE),
    /// Fixed-order Gauss–Legendre on [`GenerationRate::rate`] along each
    /// segment, at [`drive`].
    Quadrature(&'a dyn GenerationRate),
}

impl fmt::Debug for Damage<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let name = self.law().name();
        match self {
            Self::PowerLaw(_) => write!(f, "Damage::PowerLaw({name})"),
            Self::ThermochemicalE(_) => write!(f, "Damage::ThermochemicalE({name})"),
            Self::Quadrature(_) => write!(f, "Damage::Quadrature({name})"),
        }
    }
}

impl<'a> Damage<'a> {
    /// The law as the trait object.
    #[must_use]
    pub fn law(&self) -> &'a dyn GenerationRate {
        match *self {
            Self::PowerLaw(l) => l,
            Self::ThermochemicalE(l) => l,
            Self::Quadrature(l) => l,
        }
    }
}

/// The scale bracket `[min_scale, max_scale]` of the search.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bracket {
    /// Lowest scale `s`.
    pub min_scale: f64,
    /// Highest scale `s`.
    pub max_scale: f64,
}

impl Bracket {
    /// `[S_MIN, S_MAX]`.
    pub const DEFAULT: Self = Self {
        min_scale: S_MIN,
        max_scale: S_MAX,
    };
}

/// The rating drive at bias magnitude `voltage` (V): the voltage, the
/// uniform field `V / t_ox`, the #31 anchored current density
/// [`comparison::current_density`] (`assumed`; not a conduction model) and
/// `temperature`. Every law reads its own entries from it.
#[must_use]
pub fn drive(voltage: f64, oxide_thickness: f64, temperature: f64) -> Drive {
    Drive::new(temperature)
        .with_voltage(voltage)
        .with_field(voltage / oxide_thickness)
        .with_current_density(comparison::current_density(voltage))
}

/// `Γ_F / (λ(V_ref) t_ref)`: the damage at which a fraction `fraction` of
/// `area` has failed, over the reference damage (module documentation).
/// Weibull in `Γ` with slope `beta`, scale fixed so that `F(Γ_ref) =
/// F_ref` on `reference_area`, moved to `area` by [`Weibull::scaled_to_area`].
///
/// # Errors
///
/// [`RatingError::Fraction`] unless both fractions lie in `(0, 1)`;
/// [`RatingError::Parameter`] unless `beta` and both areas are finite and
/// positive, or if the ratio is not finite and positive.
pub fn failure_damage_ratio(
    beta: f64,
    reference_area: f64,
    reference_fraction: f64,
    area: f64,
    fraction: f64,
) -> Result<f64, RatingError> {
    positive(beta, "beta must be finite and positive")?;
    positive(reference_area, "reference area must be finite and positive")?;
    positive(area, "area must be finite and positive")?;
    fraction_ok(reference_fraction)?;
    fraction_ok(fraction)?;
    // -ln(1 - F_ref), so that cdf(1) = F_ref.
    let h_ref = -(-reference_fraction).ln_1p();
    let eta = h_ref.powf(-1.0 / beta);
    let at_area = Weibull::new(beta, eta)
        .and_then(|w| w.scaled_to_area(area / reference_area))
        .map_err(|_| RatingError::Parameter("Weibull scale is not finite and positive"))?;
    let q = at_area.quantile(fraction);
    positive(q, "failure damage ratio is not finite and positive")?;
    Ok(q)
}

fn positive(value: f64, what: &'static str) -> Result<f64, RatingError> {
    if value.is_finite() && value > 0.0 {
        Ok(value)
    } else {
        Err(RatingError::Parameter(what))
    }
}

fn fraction_ok(f: f64) -> Result<(), RatingError> {
    if f > 0.0 && f < 1.0 {
        Ok(())
    } else {
        Err(RatingError::Fraction)
    }
}

/// A validated schedule shape.
struct Shape<'a> {
    schedule: &'a Schedule,
    peak: f64,
}

fn shape<'a>(
    schedule: &'a Schedule,
    oxide_thickness: f64,
    temperature: f64,
) -> Result<Shape<'a>, RatingError> {
    // Refuses floating entries, a conductor count other than two and a
    // sign change inside a segment.
    let stress = ScheduledStress::new(schedule, oxide_thickness, temperature)?;
    let ends = schedule.segment_ends();
    let mut peak = 0.0_f64;
    let mut start = 0.0_f64;
    for (segment, &end) in ends.iter().enumerate() {
        if !end.is_finite() {
            return Err(RatingError::OpenEnded { segment });
        }
        // The bias is monotone inside a segment, so the larger magnitude is
        // at one of its two ends. A boundary time belongs to the segment
        // that starts there, so the end is read just inside.
        let last = if segment + 1 == ends.len() {
            end
        } else {
            end.next_down()
        };
        peak = peak
            .max(stress.bias(start).abs())
            .max(stress.bias(last).abs());
        start = end;
    }
    positive(peak, "schedule has no non-zero bias")?;
    Ok(Shape { schedule, peak })
}

/// `schedule` with every driven potential multiplied by `scale`.
fn scaled(schedule: &Schedule, scale: f64) -> Result<Schedule, ScheduleError> {
    let segments = schedule
        .segments()
        .iter()
        .map(|seg| {
            let terminals: Vec<Terminal> = seg
                .terminals()
                .iter()
                .map(|t| match *t {
                    Terminal::Driven { start, end } => Terminal::Driven {
                        start: scale * start,
                        end: scale * end,
                    },
                    Terminal::Ramping { start, rate } => Terminal::Ramping {
                        start: scale * start,
                        rate: scale * rate,
                    },
                    Terminal::Floating => Terminal::Floating,
                })
                .collect();
            let out = Segment::new(seg.duration(), terminals);
            match seg.compliance() {
                Some(c) => out.with_compliance(c),
                None => out,
            }
        })
        .collect();
    Schedule::new(segments)
}

/// `Σ ∫ λ dt` over the segments of `stress`, in segment order: the rate at
/// the bias [`ScheduledStress::bias`] gives, on [`SUBDIVISIONS`] equal
/// sub-intervals per segment.
fn quadrature_damage(
    stress: &ScheduledStress,
    segment_ends: &[f64],
    law: &dyn GenerationRate,
    rule: &GaussLegendre,
    oxide_thickness: f64,
    temperature: f64,
) -> f64 {
    let mut total = 0.0_f64;
    let mut start = 0.0_f64;
    for &end in segment_ends {
        for (a, b) in panel_edges(start, end, SUBDIVISIONS) {
            total += rule.integrate(
                |t| law.rate(&drive(stress.bias(t).abs(), oxide_thickness, temperature)),
                a,
                b,
            );
        }
        start = end;
    }
    total
}

fn gauss_legendre() -> Result<GaussLegendre, RatingError> {
    GaussLegendre::new(QUADRATURE_ORDER)
        .map_err(|_| RatingError::Parameter("Gauss-Legendre rule could not be built"))
}

/// The cumulative damage `Γ = ∫ λ dt` (dimensionless, in the law's `λ_ref`
/// units times seconds) over the whole of `schedule` on an oxide of
/// `oxide_thickness` (m) at `temperature` (K), by the path `damage`
/// selects.
///
/// # Errors
///
/// [`RatingError::Schedule`] where [`ScheduledStress::new`] refuses the
/// schedule; [`RatingError::Parameter`] for a schedule with no non-zero bias.
pub fn accumulated_damage(
    schedule: &Schedule,
    oxide_thickness: f64,
    temperature: f64,
    damage: Damage<'_>,
) -> Result<f64, RatingError> {
    let shape = shape(schedule, oxide_thickness, temperature)?;
    let rule = gauss_legendre()?;
    damage_at(&shape, 1.0, damage, &rule, oxide_thickness, temperature)
}

fn damage_at(
    shape: &Shape<'_>,
    scale: f64,
    damage: Damage<'_>,
    rule: &GaussLegendre,
    oxide_thickness: f64,
    temperature: f64,
) -> Result<f64, RatingError> {
    let closed = |schedule: &Schedule| -> Result<ScheduledStress, RatingError> {
        Ok(ScheduledStress::new(
            schedule,
            oxide_thickness,
            temperature,
        )?)
    };
    match damage {
        Damage::PowerLaw(law) => {
            let s = scaled(shape.schedule, scale)?;
            Ok(closed(&s)?.power_law_cumulative(law)(s.end_time()))
        }
        Damage::ThermochemicalE(law) => {
            let s = scaled(shape.schedule, scale)?;
            Ok(closed(&s)?.thermochemical_e_cumulative(law)(s.end_time()))
        }
        Damage::Quadrature(law) => {
            let s = scaled(shape.schedule, scale)?;
            Ok(quadrature_damage(
                &closed(&s)?,
                s.segment_ends(),
                law,
                rule,
                oxide_thickness,
                temperature,
            ))
        }
    }
}

/// `ln Γ`, with a damage that underflowed to zero read as below any
/// positive target and one that overflowed as above it. NaN stays NaN.
fn ln_damage(gamma: f64) -> f64 {
    if gamma == 0.0 {
        -f64::MAX
    } else if gamma == f64::INFINITY {
        f64::MAX
    } else {
        gamma.ln()
    }
}

fn validate(request: &Request<'_>) -> Result<(), RatingError> {
    positive(
        request.oxide_thickness,
        "oxide thickness must be finite and positive",
    )?;
    positive(
        request.temperature,
        "temperature must be finite and positive",
    )?;
    let r = &request.reference;
    positive(r.voltage, "reference voltage must be finite and positive")?;
    positive(r.time, "reference time must be finite and positive")?;
    // Area, beta and both fractions.
    failure_damage_ratio(
        request.beta,
        r.area,
        r.fraction,
        request.area,
        request.fraction,
    )?;
    Ok(())
}

/// Rates one law: the largest scale `s` in `bracket` with
/// `Γ(s) ≤ Γ_F`, by [`bisect`] on `ln s` (module documentation).
///
/// # Errors
///
/// [`RatingError`] for a bad input (non-finite or non-positive `t_ox`, `T`,
/// area, `β`, reference voltage, time or area; a fraction outside `(0, 1)`;
/// a schedule [`ScheduledStress::new`] refuses or with no non-zero bias; a
/// bracket that is not `0 < min < max < ∞`), a reference damage
/// `λ(V_ref) t_ref` that is not finite and positive, or a [`RootError`].
pub fn rate_law(
    request: &Request<'_>,
    damage: Damage<'_>,
    bracket: Bracket,
) -> Result<Outcome, RatingError> {
    validate(request)?;
    let (t_ox, temp) = (request.oxide_thickness, request.temperature);
    let shape = shape(request.schedule, t_ox, temp)?;
    if !(bracket.min_scale.is_finite()
        && bracket.min_scale > 0.0
        && bracket.max_scale.is_finite()
        && bracket.max_scale > bracket.min_scale)
    {
        return Err(RatingError::Parameter(
            "bracket must satisfy 0 < min_scale < max_scale < infinity",
        ));
    }
    let law = damage.law();
    let r = &request.reference;
    let reference_damage = law.rate(&drive(r.voltage, t_ox, temp)) * r.time;
    positive(
        reference_damage,
        "reference damage lambda(V_ref) t_ref is not finite and positive",
    )?;
    let ratio = failure_damage_ratio(
        request.beta,
        r.area,
        r.fraction,
        request.area,
        request.fraction,
    )?;
    let ln_target = reference_damage.ln() + ratio.ln();

    let rule = gauss_legendre()?;
    let failed: Cell<Option<RatingError>> = Cell::new(None);
    let f = |x: f64| -> f64 {
        match damage_at(&shape, x.exp(), damage, &rule, t_ox, temp) {
            Ok(g) => ln_damage(g) - ln_target,
            Err(e) => {
                if failed.get().is_none() {
                    failed.set(Some(e));
                }
                f64::NAN
            }
        }
    };
    let (lo, hi) = (bracket.min_scale.ln(), bracket.max_scale.ln());
    let no_limit = |n| Outcome {
        limit: Limit::NoLimit(n),
        out_of_range: Vec::new(),
    };
    let f_lo = f(lo);
    if let Some(e) = failed.get() {
        return Err(e);
    }
    if f_lo.is_nan() {
        return Err(RootError::NonFinite.into());
    }
    if f_lo > 0.0 {
        return Ok(no_limit(NoLimit::BracketBottom));
    }
    let f_hi = f(hi);
    if let Some(e) = failed.get() {
        return Err(e);
    }
    if f_hi.is_nan() {
        return Err(RootError::NonFinite.into());
    }
    if f_hi < 0.0 {
        return Ok(no_limit(NoLimit::BracketTop));
    }
    let root = bisect(f, lo, hi, LN_SCALE_TOL, MAX_ITER);
    if let Some(e) = failed.get() {
        return Err(e);
    }
    let scale = root?.exp();
    let peak_bias = scale * shape.peak;
    let validity = law.validity();
    let mut out_of_range = validity.check(&drive(peak_bias, t_ox, temp));
    out_of_range.extend(validity.check_thickness(t_ox));
    Ok(Outcome {
        limit: Limit::Found {
            scale,
            peak_bias,
            field: peak_bias / t_ox,
        },
        out_of_range,
    })
}

/// Rates the four #31 anchored laws ([`AnchoredLaws::new`] at the reference
/// voltage), in [`Law::ALL`] order: the power law and E model by their
/// closed forms, 1/E and hydrogen release by quadrature. The bracket is
/// [`Bracket::DEFAULT`], with its top capped for the E model at the field
/// limit `ΔH₀ / p_eff` of [`ThermochemicalE::model_validity`].
///
/// The anchored laws are fixed at `comparison::OXIDE_THICKNESS` and
/// `comparison::TEMPERATURE`, which is what makes every law's
/// `d ln λ / d ln V` the sourced `n = 44` at the reference. A request at any
/// other oxide thickness or temperature is refused; use [`rate_law`] with
/// laws built for that oxide and temperature.
///
/// # Errors
///
/// [`RatingError::Parameter`] when the request's thickness or temperature
/// differs from the anchored values; otherwise as [`rate_law`].
pub fn rate(request: &Request<'_>) -> Result<[Rating; 4], RatingError> {
    validate(request)?;
    if request.oxide_thickness != comparison::OXIDE_THICKNESS.value()
        || request.temperature != comparison::TEMPERATURE.value()
    {
        return Err(RatingError::Parameter(
            "rate() uses the #31 anchored laws, fixed at comparison::OXIDE_THICKNESS and TEMPERATURE; use rate_law with laws built for this oxide and temperature",
        ));
    }
    let laws = AnchoredLaws::new(request.reference.voltage);
    let peak = shape(
        request.schedule,
        request.oxide_thickness,
        request.temperature,
    )?
    .peak;
    let one = |law: Law| -> Result<Rating, RatingError> {
        let mut capped = false;
        let (damage, bracket) = match law {
            Law::ThermochemicalE => {
                let e = laws.e_model();
                let cap = e
                    .model_validity()
                    .field
                    .max
                    .map_or(S_MAX, |e_max| e_max * request.oxide_thickness / peak);
                if cap <= S_MIN {
                    return Ok(Rating {
                        law,
                        limit: Limit::NoLimit(NoLimit::FieldLimit),
                        out_of_range: Vec::new(),
                        bounds_read: law.bounds_read(),
                    });
                }
                capped = cap < S_MAX;
                (
                    Damage::ThermochemicalE(e),
                    Bracket {
                        min_scale: S_MIN,
                        max_scale: S_MAX.min(cap),
                    },
                )
            }
            Law::PowerLaw => (Damage::PowerLaw(laws.power_law()), Bracket::DEFAULT),
            Law::OneOverE | Law::HydrogenRelease => {
                (Damage::Quadrature(laws.get(law)), Bracket::DEFAULT)
            }
        };
        let outcome = rate_law(request, damage, bracket)?;
        let limit = match outcome.limit {
            Limit::NoLimit(NoLimit::BracketTop) if capped => Limit::NoLimit(NoLimit::FieldLimit),
            other => other,
        };
        Ok(Rating {
            law,
            limit,
            out_of_range: outcome.out_of_range,
            bounds_read: law.bounds_read(),
        })
    };
    let [a, b, c, d] = Law::ALL.map(one);
    Ok([a?, b?, c?, d?])
}

/// Ten years in seconds, `10 × 365.25 × 86 400`.
pub const TEN_YEARS: f64 = 315_576_000.0;

/// Budget times of the table, s: 1 s to ten years. Assumed grid.
pub const TABLE_TIMES: [f64; 9] = [
    1.0, 1.0e1, 1.0e2, 1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7, TEN_YEARS,
];

/// Reference of the table. Assumed: 3.0 V (inside the power-law and
/// hydrogen-release ranges) held for 1e4 s fails half of 1e-12 m² parts.
/// Not a measurement, so the table is relative to an uncalibrated
/// reference.
pub const TABLE_REFERENCE: Reference = Reference {
    voltage: 3.0,
    time: 1.0e4,
    area: 1.0e-12,
    fraction: 0.5,
    source: Source::Assumed,
};

/// Area of the rated parts in the table, m². Assumed: 1e4 times the
/// reference area.
pub const TABLE_AREA: Parameter = Parameter::new(1.0e-8, "m^2", Source::Assumed, None);

/// Allowed failure fraction of the table. Assumed.
pub const TABLE_FRACTION: Parameter = Parameter::new(1.0e-6, "1", Source::Assumed, None);

/// Weibull slope `β` of the table. Assumed: close to the `β` that Wu et al.
/// (2002) report near 2.6 nm (1.70 at 2.59 nm, 1.72 at 2.63 nm; rows in
/// `docs/data-provenance.md`), not an interpolation of them.
pub const TABLE_BETA: Parameter = Parameter::new(1.7, "1", Source::Assumed, None);

/// Reference of the rating tests and of the validation report. Assumed:
/// illustrative 3.0 V held for 1e3 s fails half of 1e-12 m² parts (issue #71;
/// row "`rating` test inputs" in `docs/data-provenance.md`).
pub const TEST_REFERENCE: Reference = Reference {
    voltage: 3.0,
    time: 1.0e3,
    area: 1.0e-12,
    fraction: 0.5,
    source: Source::Assumed,
};

/// Relative tolerance of the closed-form rating checks. Assumed (issue #71;
/// row "`rating` test inputs" in `docs/data-provenance.md`).
pub const TEST_REL_TOL: f64 = 1.0e-10;

/// Relative tolerance of the hydrogen-release check against the power-law
/// closed form. Assumed (issue #71; row "`rating` test inputs" in
/// `docs/data-provenance.md`).
pub const TEST_HYDROGEN_REL_TOL: f64 = 1.0e-9;

/// One budget time, with a [`Rating`] per law in [`Law::ALL`] order.
#[derive(Debug, Clone, PartialEq)]
pub struct Row {
    /// Budget time, s.
    pub time: f64,
    /// One rating per law, in [`Law::ALL`] order.
    pub ratings: [Rating; 4],
}

impl Row {
    /// The rating of `law`.
    #[must_use]
    pub fn rating(&self, law: Law) -> &Rating {
        &self.ratings[Law::ALL.iter().position(|&l| l == law).expect("in ALL")]
    }

    /// Largest minus smallest found peak bias across the laws, V; `None`
    /// unless at least two laws found a limit.
    #[must_use]
    pub fn spread(&self) -> Option<f64> {
        let found: Vec<f64> = self
            .ratings
            .iter()
            .filter_map(|r| r.limit.peak_bias())
            .collect();
        if found.len() < 2 {
            return None;
        }
        let max = found.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let min = found.iter().copied().fold(f64::INFINITY, f64::min);
        Some(max - min)
    }
}

/// The table: a one-segment constant budget of each [`TABLE_TIMES`] entry,
/// rated on [`TABLE_AREA`] at [`TABLE_FRACTION`] with [`TABLE_BETA`],
/// against [`TABLE_REFERENCE`], at the #31 grid thickness and temperature
/// ([`comparison::OXIDE_THICKNESS`], [`comparison::TEMPERATURE`]). Serial
/// and a fixed function of the constants.
///
/// # Panics
///
/// Never for the shipped constants; a rating error would be a bug.
#[must_use]
pub fn table() -> Vec<Row> {
    TABLE_TIMES
        .iter()
        .map(|&time| {
            let schedule = Schedule::constant_voltage(TABLE_REFERENCE.voltage, time)
                .expect("table budget is a valid schedule");
            let request = Request {
                oxide_thickness: comparison::OXIDE_THICKNESS.value(),
                temperature: comparison::TEMPERATURE.value(),
                area: TABLE_AREA.value(),
                fraction: TABLE_FRACTION.value(),
                beta: TABLE_BETA.value(),
                schedule: &schedule,
                reference: TABLE_REFERENCE,
            };
            Row {
                time,
                ratings: rate(&request).expect("table inputs are valid"),
            }
        })
        .collect()
}

/// Decimal places of every printed bias.
pub const BIAS_DECIMALS: usize = 4;

fn cell(rating: &Rating) -> String {
    let mut s = match rating.limit {
        Limit::Found { peak_bias, .. } => format!("{peak_bias:.BIAS_DECIMALS$}"),
        Limit::NoLimit(NoLimit::BracketTop) => "no limit (bracket top)".to_string(),
        Limit::NoLimit(NoLimit::FieldLimit) => "no limit (E-model field limit)".to_string(),
        Limit::NoLimit(NoLimit::BracketBottom) => "unreachable (bracket bottom)".to_string(),
    };
    if !rating.out_of_range.is_empty() {
        let q: Vec<&str> = rating
            .out_of_range
            .iter()
            .map(|o| o.quantity.symbol())
            .collect();
        let _ = write!(s, " **OUT: {}**", q.join(", "));
    }
    s
}

fn source_text(source: Source) -> String {
    match source {
        Source::Citation(c) => format!("measured, {c}"),
        Source::Formula(f) => format!("formula, {f}"),
        Source::Assumed => "assumed".to_string(),
    }
}

/// The Markdown the report embeds between its marker comments: the inputs,
/// the scope and assumption statements, and the table of rated peak bias
/// per law against budget time, with flags and the spread across laws.
#[must_use]
pub fn render_markdown(rows: &[Row]) -> String {
    let r = TABLE_REFERENCE;
    let mut s = String::new();
    let _ = writeln!(
        s,
        "Reference: {} V held {:e} s on {:e} m^2 fails a fraction {} (source: {}). \
         Rated parts: {:e} m^2 at `F` = {:e}, `beta` = {}; `t_ox` = {:e} m, `T` = {} K; \
         constant bias for the whole budget.\n",
        r.voltage,
        r.time,
        r.area,
        r.fraction,
        source_text(r.source),
        TABLE_AREA.value(),
        TABLE_FRACTION.value(),
        TABLE_BETA.value(),
        comparison::OXIDE_THICKNESS.value(),
        comparison::TEMPERATURE.value(),
    );
    let scope = if matches!(r.source, Source::Assumed) {
        "**Relative to an uncalibrated reference.** "
    } else {
        ""
    };
    let _ = writeln!(
        s,
        "{scope}Rated bias is relative to the stated reference; it is absolute only if the \
         reference is measured. Accumulation: linear damage summation over the budget, \
         with `beta` independent of the schedule and the same oxide and temperature \
         throughout; for hydrogen release the current is the assumed `J(V)` of the \
         comparison anchor. Only `n = 44` is sourced: the E-model and 1/E constants and \
         `J ~ V^6` are the anchor's assumptions. No paper validity bounds are applied to \
         the E model (its compared range is read but not applied to the anchored law) or \
         to 1/E (its bounds are unread), so a cell without **OUT** in those columns means \
         \"no bound applied\".\n"
    );
    s.push_str(
        "Rated peak bias (V) per law; **OUT** marks a value outside the law's `Validity` \
         at that bias (`V`, `J`, `E`, `T`, `t_ox`), and the value is still the computed one.\n\n",
    );
    s.push_str("| budget `t` (s) |");
    for law in Law::ALL {
        let _ = write!(s, " {} |", law.heading());
    }
    s.push_str(" spread (V) |\n|---|---|---|---|---|---|\n");
    for row in rows {
        let _ = write!(s, "| {:.4e} |", row.time);
        for rating in &row.ratings {
            let _ = write!(s, " {} |", cell(rating));
        }
        match row.spread() {
            Some(d) => {
                let _ = writeln!(s, " {d:.BIAS_DECIMALS$} |");
            }
            None => s.push_str(" n/a |\n"),
        }
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn failure_damage_ratio_is_one_at_the_reference() {
        let q = failure_damage_ratio(1.7, 1e-12, 0.5, 1e-12, 0.5).unwrap();
        assert!((q - 1.0).abs() < 1e-15, "{q}");
    }

    #[test]
    fn failure_damage_ratio_follows_the_closed_form() {
        let (beta, a_ref, f_ref, a, f) = (1.5_f64, 2e-12_f64, 0.3_f64, 7e-9_f64, 1e-4_f64);
        let want =
            (a_ref / a).powf(1.0 / beta) * ((-(-f).ln_1p()) / (-(-f_ref).ln_1p())).powf(1.0 / beta);
        let got = failure_damage_ratio(beta, a_ref, f_ref, a, f).unwrap();
        assert!((got / want - 1.0).abs() < 1e-13, "{got} vs {want}");
    }

    #[test]
    fn failure_damage_ratio_refuses_bad_inputs() {
        assert_eq!(
            failure_damage_ratio(1.5, 1.0, 0.5, 1.0, 0.0),
            Err(RatingError::Fraction)
        );
        assert_eq!(
            failure_damage_ratio(1.5, 1.0, 1.0, 1.0, 0.5),
            Err(RatingError::Fraction)
        );
        assert!(matches!(
            failure_damage_ratio(f64::NAN, 1.0, 0.5, 1.0, 0.5),
            Err(RatingError::Parameter(_))
        ));
        assert!(matches!(
            failure_damage_ratio(1.5, 1.0, 0.5, -1.0, 0.5),
            Err(RatingError::Parameter(_))
        ));
    }

    #[test]
    fn ln_damage_maps_underflow_and_overflow() {
        assert_eq!(ln_damage(0.0), -f64::MAX);
        assert_eq!(ln_damage(f64::INFINITY), f64::MAX);
        assert!(ln_damage(f64::NAN).is_nan());
        assert_eq!(ln_damage(1.0), 0.0);
    }
}

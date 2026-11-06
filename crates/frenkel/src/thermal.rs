//! Spot thermal model: a lumped thermal resistance with a first-order
//! transient (milestone M5).
//!
//! This is option A of `docs/design/m5-thermal.md`, section 3. Heat `P`
//! produced in a conducting filament of radius `a` through a film of thickness
//! `t_ox` leaves the spot by parallel paths to a sink at the ambient
//! temperature `T0`:
//!
//! - the **film path**, steady radial conduction through the film,
//!   [`film_resistance`] (cylindrical shell) or, for comparison with the
//!   published fit, [`spherical_resistance`];
//! - one or two **electrode paths**, a contact disc on a half-space,
//!   [`disc_resistance`].
//!
//! The paths share the source and the sink, so their conductances add
//! ([`parallel_resistance`]). The steady spot temperature is
//! `T_spot = T0 + P R_th` ([`steady_temperature`]), and the first-order
//! transient `C_th dT/dt = P - (T - T0) / R_th` has the exact solution
//! [`transient_temperature`] with time constant `tau = R_th C_th`
//! ([`time_constant`]). No solver, mesh or ODE stepper is involved.
//!
//! The spatially resolved temperature field (option C, revisited in the
//! design note) is the submodule [`field`].
//!
//! `P` is the **heat** power: the caller applies the heat fraction `f2`
//! (design note section 3, validity limits). The growth law, `f2` and the
//! coupling to M4 are not in this module.
//!
//! # Sources
//!
//! - H. S. Carslaw and J. C. Jaeger, *Conduction of Heat in Solids*, 2nd ed.
//!   (Oxford, 1959) **\[textbook\]**: the cylindrical shell and the disc on a
//!   half-space. Each is re-derived in its function's documentation.
//! - F. Palumbo, S. Lombardo and M. Eizenberg, "Physical mechanism of
//!   progressive breakdown in gate oxides," J. Appl. Phys. 115, 224101
//!   (2014), doi:10.1063/1.4882116 **\[read\]**: Eq. (6), the spherical form,
//!   and Table I, the thermal conductivities used in the tests and examples.
//!
//! The parallel combination and the equal temperature of the two contact discs
//! are design choices of `docs/design/m5-thermal.md`, section 3, not
//! statements of a paper.
//!
//! # Parameters and inputs
//!
//! The model constants enter as [`Parameter`]s, so each carries its unit and
//! source: film conductivity `kappa` and electrode conductivity `kappa_el` in
//! `W/(m K)`, the outer radius `b` in `m` and the heat capacity `C_th` in
//! `J/K`. None has a default. [`LumpedSpot::new`] checks their units. The
//! operating point (`a`, `t_ox`, `P`, `T0`, the initial temperature, the time)
//! is plain SI `f64`. The free functions take plain `f64` throughout, for
//! callers that have already read the values.
//!
//! # Validity
//!
//! The model assumes a thin filament, `a << t_ox`. [`thin_filament`] reports
//! when `a / t_ox` reaches a ratio the caller chooses; there is no hidden
//! threshold. [`LumpedSpot`] attaches that report to every result rather than
//! computing silently. The second limit of the note, a transient slow against
//! the radial diffusion time `t_ox^2 / alpha_th`, is reported by
//! [`slow_transient`] from the caller's `tau`, `t_ox`, thermal diffusivity
//! `alpha_th` and minimum ratio; it is not wired into [`LumpedSpot`], whose
//! results already expose `time_constant`. Invalid input (non-finite or non-positive geometry,
//! conductivity or heat capacity, `a >= b`, negative power or time) is a
//! [`ThermalError`], never a panic or a NaN.
//!
//! ```
//! use frenkel::parameter::{Parameter, Source};
//! use frenkel::thermal::{ElectrodeCount, Electrodes, FilmPath, LumpedSpot, Validity};
//!
//! // HfO2, Palumbo et al. 2014, Table I. Not known to be a thin-film value.
//! let kappa = Parameter::new(1.1, "W/(m K)", Source::Citation("doi:10.1063/1.4882116"), None);
//! // Illustrative, unsourced values.
//! let b = Parameter::new(5.0e-9, "m", Source::Assumed, None);
//! let kappa_el = Parameter::new(100.0, "W/(m K)", Source::Assumed, None);
//! let c_th = Parameter::new(1.0e-18, "J/K", Source::Assumed, None);
//!
//! let spot = LumpedSpot::new(
//!     kappa,
//!     FilmPath::Cylindrical { outer_radius: b },
//!     Some(Electrodes { kappa_el, count: ElectrodeCount::Two }),
//!     c_th,
//!     0.5, // flag a / t_ox >= 0.5
//! )
//! .unwrap();
//!
//! // A 0.5 nm filament through 5 nm of film, 10 uW of heat, 300 K ambient.
//! let s = spot.steady(0.5e-9, 5.0e-9, 1.0e-5, 300.0).unwrap();
//! assert_eq!(s.validity, Validity::ThinFilament);
//! assert!(s.temperature > 300.0);
//! assert!((s.temperature - 300.0 - 1.0e-5 * s.resistance).abs() < 1e-9);
//! ```

pub mod field;

use crate::parameter::{Parameter, Source};
use std::f64::consts::PI;
use std::fmt;

/// Unit label required of a thermal conductivity [`Parameter`].
pub const CONDUCTIVITY_UNIT: &str = "W/(m K)";
/// Unit label required of the outer-radius [`Parameter`].
pub const LENGTH_UNIT: &str = "m";
/// Unit label required of the heat-capacity [`Parameter`].
pub const HEAT_CAPACITY_UNIT: &str = "J/K";

/// Why a thermal quantity could not be computed.
///
/// The `&'static str` names the offending input, as in the function
/// signatures (`"kappa"`, `"a"`, ...).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ThermalError {
    /// The input is NaN or infinite.
    NotFinite(&'static str),
    /// The input must be strictly positive and is not.
    NotPositive(&'static str),
    /// The input must not be negative and is.
    Negative(&'static str),
    /// The filament radius `a` is not below the outer radius `b`, so
    /// `ln(b / a)` is not positive.
    RadiusNotBelowOuter,
    /// A [`Parameter`] carries a different unit label from the one required.
    WrongUnit {
        /// Which parameter.
        name: &'static str,
        /// The unit required.
        expected: &'static str,
        /// The unit the parameter carries.
        found: &'static str,
    },
    /// The inputs are valid but the result overflows `f64`.
    Overflow(&'static str),
}

impl fmt::Display for ThermalError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite(n) => write!(f, "{n} must be finite"),
            Self::NotPositive(n) => write!(f, "{n} must be positive"),
            Self::Negative(n) => write!(f, "{n} must not be negative"),
            Self::RadiusNotBelowOuter => {
                f.write_str("filament radius a must be below the outer radius b")
            }
            Self::WrongUnit {
                name,
                expected,
                found,
            } => write!(f, "{name} must be in {expected}, found {found}"),
            Self::Overflow(n) => write!(f, "{n} overflows"),
        }
    }
}

impl std::error::Error for ThermalError {}

fn finite(name: &'static str, x: f64) -> Result<f64, ThermalError> {
    if x.is_finite() {
        Ok(x)
    } else {
        Err(ThermalError::NotFinite(name))
    }
}

fn positive(name: &'static str, x: f64) -> Result<f64, ThermalError> {
    finite(name, x)?;
    if x > 0.0 {
        Ok(x)
    } else {
        Err(ThermalError::NotPositive(name))
    }
}

fn non_negative(name: &'static str, x: f64) -> Result<f64, ThermalError> {
    finite(name, x)?;
    if x >= 0.0 {
        Ok(x)
    } else {
        Err(ThermalError::Negative(name))
    }
}

/// A computed result must be finite; inputs that are each valid can still
/// overflow (for example a conductivity near the smallest `f64`).
fn result(name: &'static str, x: f64) -> Result<f64, ThermalError> {
    if x.is_finite() {
        Ok(x)
    } else {
        Err(ThermalError::Overflow(name))
    }
}

/// Thermal resistance of the film path, K/W:
/// `R_film = ln(b / a) / (2 pi kappa t_ox)`.
///
/// Steady radial conduction through a cylindrical shell of conductivity
/// `kappa` (W/(m K)) and height `t_ox` (m), from the filament surface at
/// radius `a` (m) to an outer radius `b` (m) held at the ambient temperature
/// (Carslaw and Jaeger 1959 **\[textbook\]**; `docs/design/m5-thermal.md`
/// section 3). Derivation: the heat `P` crosses every cylinder of radius `r`,
/// so `P = -kappa 2 pi r t_ox dT/dr`; integrating from `a` to `b` gives
/// `T(a) - T(b) = P ln(b / a) / (2 pi kappa t_ox)`.
///
/// `b` is not measured: it stands for where the electrodes and the lateral
/// extent bring the film to `T0`, and is an assumed parameter.
///
/// # Errors
///
/// [`ThermalError::NotFinite`] or [`ThermalError::NotPositive`] for any
/// input that is not a positive finite number, [`ThermalError::RadiusNotBelowOuter`]
/// if `a >= b`, and [`ThermalError::Overflow`] if the result overflows.
pub fn film_resistance(kappa: f64, t_ox: f64, a: f64, b: f64) -> Result<f64, ThermalError> {
    positive("kappa", kappa)?;
    positive("t_ox", t_ox)?;
    positive("a", a)?;
    positive("b", b)?;
    if a >= b {
        return Err(ThermalError::RadiusNotBelowOuter);
    }
    result("R_film", (b / a).ln() / (2.0 * PI * kappa * t_ox))
}

/// Thermal resistance of the published spherical form, K/W:
/// `R_sph = 1 / (2 pi kappa t_ox)`.
///
/// Palumbo, Lombardo and Eizenberg, J. Appl. Phys. 115, 224101 (2014),
/// doi:10.1063/1.4882116, Eq. (6) **\[read\]**: a steady spherical shell from
/// `r1 = t_ox / 2` to `r2 >> r1`, giving `T = f2 V I_BD / (2 pi t_ox kappa) +
/// T_amb`, that is a heat power `f2 V I_BD` through this resistance. Their
/// Eq. (5) is `T(r) = (q1 r1^2 / kappa)(1/r - 1/r2) + T2`; at `r = r1`, with
/// `r2 -> infinity` and `4 pi r1^2 q1 = P`, it gives `T - T2 = P / (4 pi kappa
/// r1)`, and `r1 = t_ox / 2` gives this form.
///
/// It does not depend on the filament radius, and equals [`film_resistance`]
/// when `ln(b / a) = 1`. Provided so the model can be compared with that
/// paper's trends (`docs/design/m5-thermal.md` section 3).
///
/// # Errors
///
/// [`ThermalError::NotFinite`] or [`ThermalError::NotPositive`] for an input
/// that is not a positive finite number; [`ThermalError::Overflow`] if the
/// result overflows.
pub fn spherical_resistance(kappa: f64, t_ox: f64) -> Result<f64, ThermalError> {
    positive("kappa", kappa)?;
    positive("t_ox", t_ox)?;
    result("R_sph", 1.0 / (2.0 * PI * kappa * t_ox))
}

/// Thermal resistance of one electrode path, K/W: `R_disc = 1 / (4 kappa_el a)`.
///
/// An isothermal disc of radius `a` (m) on the surface of a half-space of
/// conductivity `kappa_el` (W/(m K)) held at the ambient temperature far away
/// (Carslaw and Jaeger 1959 **\[textbook\]**; `docs/design/m5-thermal.md`
/// section 3). The disc is the end of the filament on one electrode. The
/// steady potential of an isothermal disc in an infinite medium gives a
/// conductance `8 kappa a`; the half-space carries half of that flux, `4 kappa
/// a`, whose inverse is this resistance.
///
/// # Errors
///
/// [`ThermalError::NotFinite`] or [`ThermalError::NotPositive`] for an input
/// that is not a positive finite number; [`ThermalError::Overflow`] if the
/// result overflows.
pub fn disc_resistance(kappa_el: f64, a: f64) -> Result<f64, ThermalError> {
    positive("kappa_el", kappa_el)?;
    positive("a", a)?;
    result("R_disc", 1.0 / (4.0 * kappa_el * a))
}

/// Number of electrode contacts that carry heat from the spot.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ElectrodeCount {
    /// One contact (a deployment with a single electrode contact).
    One,
    /// A contact at each end of the filament, both at the same temperature.
    Two,
}

impl ElectrodeCount {
    /// The count as a number, `n_el`.
    #[must_use]
    pub const fn get(self) -> u32 {
        match self {
            Self::One => 1,
            Self::Two => 2,
        }
    }
}

/// Lumped resistance of the film path in parallel with `n_el` electrode
/// paths, K/W: `1 / R_th = 1 / R_film + n_el / R_disc`.
///
/// Every path carries heat from the same source (the spot) to the same sink
/// temperature `T0`, so the paths are in parallel and their conductances add
/// (`docs/design/m5-thermal.md` section 3; a design choice of that note, not a
/// statement of a paper). `r_film` may come from [`film_resistance`] or
/// [`spherical_resistance`]. The result is below either path alone, and tends
/// to `r_film` as `r_disc` grows and to `r_disc / n_el` as `r_film` grows.
///
/// # Errors
///
/// [`ThermalError::NotFinite`] or [`ThermalError::NotPositive`] for a
/// resistance that is not a positive finite number.
pub fn parallel_resistance(
    r_film: f64,
    r_disc: f64,
    electrodes: ElectrodeCount,
) -> Result<f64, ThermalError> {
    positive("r_film", r_film)?;
    positive("r_disc", r_disc)?;
    let g = 1.0 / r_film + f64::from(electrodes.get()) / r_disc;
    // Both terms are positive and finite or +inf; g == inf would need a
    // subnormal resistance, which gives R_th = 0, not a NaN.
    positive("R_th", 1.0 / g)
}

/// Steady spot temperature, K: `T_spot = T0 + P R_th`.
///
/// The lumped model (`docs/design/m5-thermal.md` section 3): the temperature
/// rise is the heat power `power` (W, after the heat fraction) times the
/// thermal resistance `r_th` (K/W), above the ambient `t0` (K). Zero power
/// gives `T0`, the low-power limit of the design note.
///
/// # Errors
///
/// [`ThermalError::NotPositive`] or [`ThermalError::NotFinite`] for a `t0` or
/// `r_th` that is not positive and finite, [`ThermalError::Negative`] for a
/// negative `power`, and [`ThermalError::Overflow`] if the result overflows.
pub fn steady_temperature(t0: f64, power: f64, r_th: f64) -> Result<f64, ThermalError> {
    positive("t0", t0)?;
    non_negative("power", power)?;
    positive("r_th", r_th)?;
    result("T_spot", t0 + power * r_th)
}

/// Thermal time constant, s: `tau = R_th C_th`.
///
/// The time constant of `C_th dT/dt = P - (T - T0) / R_th`
/// (`docs/design/m5-thermal.md` section 3), with `r_th` in K/W and the heat
/// capacity `c_th` of the heated volume in J/K.
///
/// # Errors
///
/// [`ThermalError::NotFinite`] or [`ThermalError::NotPositive`] for an input
/// that is not a positive finite number; [`ThermalError::Overflow`] if the
/// result overflows.
pub fn time_constant(r_th: f64, c_th: f64) -> Result<f64, ThermalError> {
    positive("r_th", r_th)?;
    positive("c_th", c_th)?;
    result("tau", r_th * c_th)
}

/// Spot temperature at time `t`, K:
/// `T(t) = T_inf + (T_i - T_inf) exp(-t / tau)`.
///
/// The exact solution of the linear first-order equation
/// `C_th dT/dt = P - (T - T0) / R_th` (`docs/design/m5-thermal.md` section
/// 3), with `T_inf = T0 + P R_th` from [`steady_temperature`] as
/// `t_steady`, `tau = R_th C_th` from [`time_constant`], the temperature
/// `t_initial` at `t = 0`, and `t` in s. Substituting `T(t)` gives
/// `C_th dT/dt = -(C_th / tau)(T - T_inf) = (T_inf - T) / R_th = P - (T - T0) / R_th`.
/// Constant `P` over the interval is assumed; a caller with varying power
/// steps it piecewise.
///
/// # Errors
///
/// [`ThermalError::NotFinite`] or [`ThermalError::NotPositive`] for a
/// temperature or `tau` that is not positive and finite, and
/// [`ThermalError::Negative`] (or `NotFinite`) for a negative (or non-finite)
/// `t`.
pub fn transient_temperature(
    t_initial: f64,
    t_steady: f64,
    tau: f64,
    t: f64,
) -> Result<f64, ThermalError> {
    positive("t_initial", t_initial)?;
    positive("t_steady", t_steady)?;
    positive("tau", tau)?;
    non_negative("t", t)?;
    // A convex combination of two finite temperatures: always finite.
    let w = (-t / tau).exp();
    Ok(t_steady + (t_initial - t_steady) * w)
}

/// Whether the validity limits of option A hold.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Validity {
    /// `a / t_ox` is below the caller's ratio.
    ThinFilament,
    /// `tau / (t_ox^2 / alpha_th)` is at or above the caller's minimum: the
    /// transient is slow against radial diffusion (see [`slow_transient`]).
    SlowTransient,
    /// `tau / (t_ox^2 / alpha_th)` is below the caller's minimum: the
    /// transient is not slow against radial diffusion, so the lumped
    /// first-order model is outside its stated validity
    /// (`docs/design/m5-thermal.md` section 3, "Validity limits").
    TransientTooFast {
        /// The ratio `tau / (t_ox^2 / alpha_th)`.
        ratio: f64,
    },
    /// `a / t_ox` has reached the caller's ratio: the spot is no longer a thin
    /// filament and the lumped resistance is outside its stated validity
    /// (`docs/design/m5-thermal.md` section 3, "Validity limits").
    FilamentTooWide {
        /// The ratio `a / t_ox`.
        ratio: f64,
    },
}

impl Validity {
    /// True for [`Validity::ThinFilament`] and [`Validity::SlowTransient`].
    #[must_use]
    pub const fn is_valid(&self) -> bool {
        matches!(self, Self::ThinFilament | Self::SlowTransient)
    }
}

/// Checks the thin-filament assumption: reports
/// [`Validity::FilamentTooWide`] when `a / t_ox >= max_ratio`.
///
/// Option A of `docs/design/m5-thermal.md` (section 3, "Validity limits")
/// holds while `a << t_ox`, and must flag the state as `a` approaches `t_ox`.
/// The threshold `max_ratio` is the caller's choice; no default is set here.
///
/// # Errors
///
/// [`ThermalError::NotFinite`] or [`ThermalError::NotPositive`] for an input
/// that is not a positive finite number.
pub fn thin_filament(a: f64, t_ox: f64, max_ratio: f64) -> Result<Validity, ThermalError> {
    positive("a", a)?;
    positive("t_ox", t_ox)?;
    positive("max_ratio", max_ratio)?;
    let ratio = a / t_ox;
    if ratio < max_ratio {
        Ok(Validity::ThinFilament)
    } else {
        Ok(Validity::FilamentTooWide { ratio })
    }
}

/// Checks that the transient is slow against radial heat diffusion: reports
/// [`Validity::TransientTooFast`] when `tau / (t_ox^2 / alpha_th) < min_ratio`.
///
/// The radial diffusion time across the film is `t_diff = t_ox^2 / alpha_th`,
/// with `alpha_th = kappa / (rho c)` the film's *thermal* diffusivity in m^2/s
/// (not the atomic diffusivity of the growth law). `tau = R_th C_th` is the
/// thermal time constant of [`time_constant`]. Option A of
/// `docs/design/m5-thermal.md` (section 3, "Validity limits") needs `tau` large
/// against `t_diff`; the threshold is a design choice of that note, not a
/// paper claim. `alpha_th` and `min_ratio` are the caller's; no default is set
/// here. A ratio exactly at `min_ratio` is valid, so the flag fires only below
/// it.
///
/// # Errors
///
/// [`ThermalError::NotFinite`] or [`ThermalError::NotPositive`] for an input
/// that is not a positive finite number; [`ThermalError::Overflow`] if the
/// diffusion time or the ratio overflows.
pub fn slow_transient(
    tau: f64,
    t_ox: f64,
    alpha_th: f64,
    min_ratio: f64,
) -> Result<Validity, ThermalError> {
    positive("tau", tau)?;
    positive("t_ox", t_ox)?;
    positive("alpha_th", alpha_th)?;
    positive("min_ratio", min_ratio)?;
    let t_diff = result("t_diff", t_ox * t_ox / alpha_th)?;
    let ratio = result("ratio", tau / t_diff)?;
    if ratio < min_ratio {
        Ok(Validity::TransientTooFast { ratio })
    } else {
        Ok(Validity::SlowTransient)
    }
}

/// The film path of a [`LumpedSpot`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FilmPath {
    /// The cylindrical shell [`film_resistance`], out to `outer_radius` (`b`,
    /// in m, an assumed parameter).
    Cylindrical {
        /// The outer radius `b`, unit `"m"`.
        outer_radius: Parameter,
    },
    /// The published spherical form [`spherical_resistance`] (Palumbo et al.
    /// 2014, Eq. (6)).
    Spherical,
}

/// The electrode paths of a [`LumpedSpot`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Electrodes {
    /// Electrode thermal conductivity `kappa_el`, unit `"W/(m K)"`.
    pub kappa_el: Parameter,
    /// How many contacts carry heat.
    pub count: ElectrodeCount,
}

/// The steady state of a [`LumpedSpot`] at one operating point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Steady {
    /// Lumped thermal resistance `R_th`, K/W.
    pub resistance: f64,
    /// Time constant `tau = R_th C_th`, s.
    pub time_constant: f64,
    /// Steady spot temperature `T0 + P R_th`, K.
    pub temperature: f64,
    /// The thin-filament check at this operating point.
    pub validity: Validity,
}

/// The lumped spot thermal model, with its constants as [`Parameter`]s.
///
/// Holds the film conductivity, the film path, the electrode paths (or none,
/// to reproduce a film-only form such as Palumbo et al. 2014, Eq. (6)), the
/// heat capacity of the heated volume and the caller's thin-filament ratio.
/// Every result carries the [`Validity`] of its operating point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LumpedSpot {
    kappa: Parameter,
    film: FilmPath,
    electrodes: Option<Electrodes>,
    heat_capacity: Parameter,
    max_ratio: f64,
}

fn check_parameter(
    name: &'static str,
    p: &Parameter,
    unit: &'static str,
) -> Result<f64, ThermalError> {
    if p.unit() != unit {
        return Err(ThermalError::WrongUnit {
            name,
            expected: unit,
            found: p.unit(),
        });
    }
    positive(name, p.value())
}

impl LumpedSpot {
    /// Builds the model.
    ///
    /// `kappa` and `electrodes.kappa_el` must be in `"W/(m K)"`, the outer
    /// radius of a [`FilmPath::Cylindrical`] in `"m"`, and `heat_capacity`
    /// (`C_th`) in `"J/K"`; all must be positive. `max_ratio` is the
    /// [`thin_filament`] threshold for `a / t_ox`.
    ///
    /// # Errors
    ///
    /// [`ThermalError::WrongUnit`] for a parameter with another unit label,
    /// and [`ThermalError::NotPositive`] or [`ThermalError::NotFinite`] for a
    /// non-positive parameter value or `max_ratio`.
    pub fn new(
        kappa: Parameter,
        film: FilmPath,
        electrodes: Option<Electrodes>,
        heat_capacity: Parameter,
        max_ratio: f64,
    ) -> Result<Self, ThermalError> {
        check_parameter("kappa", &kappa, CONDUCTIVITY_UNIT)?;
        if let FilmPath::Cylindrical { outer_radius } = &film {
            check_parameter("b", outer_radius, LENGTH_UNIT)?;
        }
        if let Some(e) = &electrodes {
            check_parameter("kappa_el", &e.kappa_el, CONDUCTIVITY_UNIT)?;
        }
        check_parameter("c_th", &heat_capacity, HEAT_CAPACITY_UNIT)?;
        positive("max_ratio", max_ratio)?;
        Ok(Self {
            kappa,
            film,
            electrodes,
            heat_capacity,
            max_ratio,
        })
    }

    /// The film thermal conductivity.
    #[must_use]
    pub const fn kappa(&self) -> Parameter {
        self.kappa
    }

    /// The film path.
    #[must_use]
    pub const fn film(&self) -> FilmPath {
        self.film
    }

    /// The electrode paths, if any.
    #[must_use]
    pub const fn electrodes(&self) -> Option<Electrodes> {
        self.electrodes
    }

    /// The heat capacity `C_th` of the heated volume.
    #[must_use]
    pub const fn heat_capacity(&self) -> Parameter {
        self.heat_capacity
    }

    /// The thin-filament threshold for `a / t_ox`.
    #[must_use]
    pub const fn max_ratio(&self) -> f64 {
        self.max_ratio
    }

    /// The source of every parameter the model holds, film conductivity
    /// first. For provenance reports.
    #[must_use]
    pub fn sources(&self) -> Vec<Source> {
        let mut v = vec![self.kappa.source()];
        if let FilmPath::Cylindrical { outer_radius } = &self.film {
            v.push(outer_radius.source());
        }
        if let Some(e) = &self.electrodes {
            v.push(e.kappa_el.source());
        }
        v.push(self.heat_capacity.source());
        v
    }

    /// Lumped thermal resistance `R_th` (K/W) for a filament of radius `a`
    /// through a film of thickness `t_ox` (both m), with the thin-filament
    /// check at that point.
    ///
    /// # Errors
    ///
    /// As [`film_resistance`], [`spherical_resistance`], [`disc_resistance`]
    /// and [`parallel_resistance`].
    pub fn resistance(&self, a: f64, t_ox: f64) -> Result<(f64, Validity), ThermalError> {
        let validity = thin_filament(a, t_ox, self.max_ratio)?;
        let kappa = self.kappa.value();
        let r_film = match &self.film {
            FilmPath::Cylindrical { outer_radius } => {
                film_resistance(kappa, t_ox, a, outer_radius.value())?
            }
            FilmPath::Spherical => spherical_resistance(kappa, t_ox)?,
        };
        let r_th = match &self.electrodes {
            Some(e) => {
                let r_disc = disc_resistance(e.kappa_el.value(), a)?;
                parallel_resistance(r_film, r_disc, e.count)?
            }
            None => r_film,
        };
        Ok((r_th, validity))
    }

    /// Steady state at heat power `power` (W) and ambient `t0` (K).
    ///
    /// # Errors
    ///
    /// As [`LumpedSpot::resistance`], [`steady_temperature`] and
    /// [`time_constant`].
    pub fn steady(&self, a: f64, t_ox: f64, power: f64, t0: f64) -> Result<Steady, ThermalError> {
        let (resistance, validity) = self.resistance(a, t_ox)?;
        let temperature = steady_temperature(t0, power, resistance)?;
        let time_constant = time_constant(resistance, self.heat_capacity.value())?;
        Ok(Steady {
            resistance,
            time_constant,
            temperature,
            validity,
        })
    }

    /// Spot temperature (K) a time `t` (s) after the power steps to `power`
    /// (W), starting from `t_initial` (K), with the steady state it tends to.
    ///
    /// # Errors
    ///
    /// As [`LumpedSpot::steady`] and [`transient_temperature`].
    pub fn transient(
        &self,
        a: f64,
        t_ox: f64,
        power: f64,
        t0: f64,
        t_initial: f64,
        t: f64,
    ) -> Result<(f64, Steady), ThermalError> {
        let s = self.steady(a, t_ox, power, t0)?;
        let temperature = transient_temperature(t_initial, s.temperature, s.time_constant, t)?;
        Ok((temperature, s))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::E;

    /// Citation key of Palumbo, Lombardo and Eizenberg 2014, as in
    /// `docs/data-provenance.md`.
    const PALUMBO_2014: &str = "doi:10.1063/1.4882116";

    // Palumbo et al. 2014, Table I, "Thermal conductivity [W/m K]", checked
    // against the paper. Not known to be thin-film values; test inputs only.
    const KAPPA_AL2O3: Parameter = Parameter::new(
        30.0,
        CONDUCTIVITY_UNIT,
        Source::Citation(PALUMBO_2014),
        None,
    );
    const KAPPA_SI3N4: Parameter = Parameter::new(
        30.0,
        CONDUCTIVITY_UNIT,
        Source::Citation(PALUMBO_2014),
        None,
    );
    const KAPPA_HFO2: Parameter =
        Parameter::new(1.1, CONDUCTIVITY_UNIT, Source::Citation(PALUMBO_2014), None);
    const KAPPA_SIO2: Parameter =
        Parameter::new(1.4, CONDUCTIVITY_UNIT, Source::Citation(PALUMBO_2014), None);

    // Illustrative values, not material data.
    const KAPPA_EL_ASSUMED: Parameter =
        Parameter::new(100.0, CONDUCTIVITY_UNIT, Source::Assumed, None);
    const OUTER_RADIUS_ASSUMED: Parameter =
        Parameter::new(5.0e-9, LENGTH_UNIT, Source::Assumed, None);
    const HEAT_CAPACITY_ASSUMED: Parameter =
        Parameter::new(1.0e-18, HEAT_CAPACITY_UNIT, Source::Assumed, None);

    /// Every test parameter with the name of its row in
    /// `docs/data-provenance.md`.
    const ALL: [(&str, Parameter); 7] = [
        ("`KAPPA_AL2O3`", KAPPA_AL2O3),
        ("`KAPPA_SI3N4`", KAPPA_SI3N4),
        ("`KAPPA_HFO2`", KAPPA_HFO2),
        ("`KAPPA_SIO2`", KAPPA_SIO2),
        ("`KAPPA_EL_ASSUMED`", KAPPA_EL_ASSUMED),
        ("`OUTER_RADIUS_ASSUMED`", OUTER_RADIUS_ASSUMED),
        ("`HEAT_CAPACITY_ASSUMED`", HEAT_CAPACITY_ASSUMED),
    ];

    const T_OX: f64 = 5.0e-9;
    const A: f64 = 0.5e-9;

    fn close(x: f64, y: f64, rel: f64) -> bool {
        (x - y).abs() <= rel * y.abs().max(x.abs())
    }

    fn model(electrodes: Option<ElectrodeCount>) -> LumpedSpot {
        LumpedSpot::new(
            KAPPA_HFO2,
            FilmPath::Cylindrical {
                outer_radius: OUTER_RADIUS_ASSUMED,
            },
            electrodes.map(|count| Electrodes {
                kappa_el: KAPPA_EL_ASSUMED,
                count,
            }),
            HEAT_CAPACITY_ASSUMED,
            0.5,
        )
        .unwrap()
    }

    /// Test plan item 1: hand-computed closed forms, relative 1e-12.
    #[test]
    fn film_and_disc_match_closed_form() {
        // ln(10) / (2 pi 1.1 5e-9) and 1 / (4 100 0.5e-9).
        let r_film = film_resistance(1.1, T_OX, A, 10.0 * A).unwrap();
        let expected_film = std::f64::consts::LN_10 / (2.0 * PI * 1.1 * 5.0e-9);
        assert!(close(r_film, expected_film, 1e-12), "{r_film}");
        assert!(close(r_film, 6.662_8e7, 1e-4), "{r_film}");

        let r_disc = disc_resistance(100.0, A).unwrap();
        assert!(close(r_disc, 5.0e6, 1e-12), "{r_disc}");
    }

    /// Test plan item 2: the parallel combination and its two limits.
    #[test]
    fn parallel_combination_and_limits() {
        let r_film = film_resistance(1.1, T_OX, A, 10.0 * A).unwrap();
        let r_disc = disc_resistance(100.0, A).unwrap();
        for (n, count) in [(1.0, ElectrodeCount::One), (2.0, ElectrodeCount::Two)] {
            let r = parallel_resistance(r_film, r_disc, count).unwrap();
            assert!(close(r, 1.0 / (1.0 / r_film + n / r_disc), 1e-12));
            assert!(r < r_film && r < r_disc / n);
        }

        // Electrode path negligible: kappa_el -> 0, R_disc -> inf, R_th -> R_film.
        let r_disc_tiny = disc_resistance(1e-12, A).unwrap();
        let r = parallel_resistance(r_film, r_disc_tiny, ElectrodeCount::Two).unwrap();
        assert!(close(r, r_film, 1e-9), "{r} vs {r_film}");

        // Film path negligible: kappa -> 0, R_th -> R_disc / n_el.
        let r_film_tiny = film_resistance(1e-12, T_OX, A, 10.0 * A).unwrap();
        let r = parallel_resistance(r_film_tiny, r_disc, ElectrodeCount::Two).unwrap();
        assert!(close(r, r_disc / 2.0, 1e-9), "{r}");
    }

    /// Test plan item 3: the spherical form is R_film at b = a e, and does
    /// not depend on a.
    #[test]
    fn spherical_is_film_at_ln_ratio_one() {
        for kappa in [KAPPA_AL2O3, KAPPA_HFO2, KAPPA_SIO2] {
            let k = kappa.value();
            let r_sph = spherical_resistance(k, T_OX).unwrap();
            for a in [0.1e-9, A, 1.0e-9] {
                let r_film = film_resistance(k, T_OX, a, a * E).unwrap();
                assert!(close(r_sph, r_film, 1e-12), "{r_sph} vs {r_film}");
            }
            assert!(close(r_sph, 1.0 / (2.0 * PI * k * T_OX), 1e-15));
        }
        // Independent of the filament radius in the model too.
        let spot = LumpedSpot::new(
            KAPPA_SIO2,
            FilmPath::Spherical,
            None,
            HEAT_CAPACITY_ASSUMED,
            0.5,
        )
        .unwrap();
        let r1 = spot.resistance(0.1e-9, T_OX).unwrap().0;
        let r2 = spot.resistance(1.0e-9, T_OX).unwrap().0;
        assert_eq!(r1.to_bits(), r2.to_bits());
    }

    /// Spherical film-only model against Palumbo et al. 2014, Eq. (6):
    /// T = f2 V I / (2 pi t_ox kappa) + T_amb.
    #[test]
    fn spherical_model_reproduces_palumbo_eq6() {
        let spot = LumpedSpot::new(
            KAPPA_SIO2,
            FilmPath::Spherical,
            None,
            HEAT_CAPACITY_ASSUMED,
            0.5,
        )
        .unwrap();
        let (f2, v, i, t_amb, t_ox) = (0.25, 4.0, 1.0e-6, 300.0, 2.0e-9);
        let s = spot.steady(0.1e-9, t_ox, f2 * v * i, t_amb).unwrap();
        let eq6 = f2 * v * i / (2.0 * PI * t_ox * 1.4) + t_amb;
        assert!(close(s.temperature, eq6, 1e-12), "{}", s.temperature);
    }

    /// Thermal-conductivity trend (design note section 8): at matched
    /// geometry and power the low-kappa film runs hotter; Al2O3 and Si3N4
    /// (equal kappa in Table I) give the same temperature.
    #[test]
    fn lower_kappa_runs_hotter() {
        let t = |kappa: Parameter| {
            LumpedSpot::new(kappa, FilmPath::Spherical, None, HEAT_CAPACITY_ASSUMED, 0.5)
                .unwrap()
                .steady(A, 9.0e-9, 1.0e-6, 300.0)
                .unwrap()
                .temperature
        };
        assert!(t(KAPPA_HFO2) > t(KAPPA_AL2O3));
        assert_eq!(t(KAPPA_AL2O3).to_bits(), t(KAPPA_SI3N4).to_bits());
    }

    /// Test plan item 4: monotonicity of R_film.
    #[test]
    fn film_resistance_is_monotone() {
        let base = film_resistance(1.1, T_OX, A, 5.0 * A).unwrap();
        assert!(film_resistance(1.1, T_OX, A, 6.0 * A).unwrap() > base);
        assert!(film_resistance(1.1, T_OX, 0.9 * A, 5.0 * A).unwrap() > base);
        assert!(film_resistance(2.2, T_OX, A, 5.0 * A).unwrap() < base);
        assert!(film_resistance(1.1, 2.0 * T_OX, A, 5.0 * A).unwrap() < base);
    }

    /// Test plan item 5: T_spot - T0 = P R_th, linear in P, T0 at zero power.
    #[test]
    fn steady_temperature_rise() {
        let spot = model(Some(ElectrodeCount::Two));
        let (r_th, _) = spot.resistance(A, T_OX).unwrap();
        let s = spot.steady(A, T_OX, 2.0e-6, 300.0).unwrap();
        assert!(close(s.temperature - 300.0, 2.0e-6 * r_th, 1e-12));
        let s2 = spot.steady(A, T_OX, 4.0e-6, 300.0).unwrap();
        assert!(close(
            s2.temperature - 300.0,
            2.0 * (s.temperature - 300.0),
            1e-12
        ));
        assert_eq!(spot.steady(A, T_OX, 0.0, 300.0).unwrap().temperature, 300.0);
        assert!(close(s.time_constant, r_th * 1.0e-18, 1e-15));
    }

    /// The model's R_th is the hand-built parallel combination.
    #[test]
    fn model_resistance_matches_free_functions() {
        let r_film = film_resistance(1.1, T_OX, A, 5.0e-9).unwrap();
        let r_disc = disc_resistance(100.0, A).unwrap();
        assert!(close(
            model(None).resistance(A, T_OX).unwrap().0,
            r_film,
            1e-15
        ));
        for (n, count) in [(1.0, ElectrodeCount::One), (2.0, ElectrodeCount::Two)] {
            let r = model(Some(count)).resistance(A, T_OX).unwrap().0;
            assert!(close(r, 1.0 / (1.0 / r_film + n / r_disc), 1e-12));
        }
    }

    /// Test plan item 6: the transient's start, end, one time constant, and
    /// the ODE by central difference.
    #[test]
    fn transient_is_the_exact_exponential() {
        let spot = model(Some(ElectrodeCount::Two));
        let (p, t0, ti) = (2.0e-6, 300.0, 350.0);
        let (at0, s) = spot.transient(A, T_OX, p, t0, ti, 0.0).unwrap();
        let tau = s.time_constant;
        assert_eq!(at0, ti);

        let (late, _) = spot.transient(A, T_OX, p, t0, ti, 1.0e3 * tau).unwrap();
        assert!(close(late, s.temperature, 1e-14), "{late}");

        let (one, _) = spot.transient(A, T_OX, p, t0, ti, tau).unwrap();
        assert!(close(one - s.temperature, (ti - s.temperature) / E, 1e-12));

        // C_th dT/dt = P - (T - T0) / R_th by central difference at t = tau/2.
        let c_th = HEAT_CAPACITY_ASSUMED.value();
        let h = 1e-4 * tau;
        let at = |t| transient_temperature(ti, s.temperature, tau, t).unwrap();
        let t_mid = 0.5 * tau;
        let lhs = c_th * (at(t_mid + h) - at(t_mid - h)) / (2.0 * h);
        let rhs = p - (at(t_mid) - t0) / s.resistance;
        assert!(close(lhs, rhs, 1e-6), "{lhs} vs {rhs}");

        // From ambient with zero power nothing changes.
        let (flat, _) = spot.transient(A, T_OX, 0.0, t0, t0, tau).unwrap();
        assert_eq!(flat, t0);
    }

    /// Very small tau: the transient is already at steady state, no NaN.
    #[test]
    fn tiny_time_constant() {
        let t = transient_temperature(300.0, 400.0, 1e-300, 1e-9).unwrap();
        assert_eq!(t, 400.0);
    }

    #[test]
    fn thin_filament_flag() {
        assert_eq!(thin_filament(A, T_OX, 0.5).unwrap(), Validity::ThinFilament);
        assert_eq!(
            thin_filament(2.5e-9, T_OX, 0.5).unwrap(),
            Validity::FilamentTooWide { ratio: 0.5 }
        );
        let spot = model(Some(ElectrodeCount::Two));
        let s = spot.steady(3.0e-9, T_OX, 1e-6, 300.0).unwrap();
        assert!(!s.validity.is_valid());
        assert!(spot
            .steady(A, T_OX, 1e-6, 300.0)
            .unwrap()
            .validity
            .is_valid());
    }

    #[test]
    fn slow_transient_flag() {
        // t_diff = (10e-9)^2 / 1e-6 = 1e-10 s.
        let t_diff = T_OX * T_OX / 1.0e-6;
        assert_eq!(
            slow_transient(100.0 * t_diff, T_OX, 1.0e-6, 10.0).unwrap(),
            Validity::SlowTransient
        );
        let v = slow_transient(0.5 * t_diff, T_OX, 1.0e-6, 10.0).unwrap();
        assert!(matches!(v, Validity::TransientTooFast { ratio } if close(ratio, 0.5, 1e-12)));
        assert!(!v.is_valid());
        // Exactly at the threshold is valid.
        assert_eq!(
            slow_transient(4.0, 1.0, 1.0, 4.0).unwrap(),
            Validity::SlowTransient
        );
        assert!(Validity::SlowTransient.is_valid());
        assert_eq!(
            slow_transient(3.0, 1.0, 1.0, 4.0).unwrap(),
            Validity::TransientTooFast { ratio: 3.0 }
        );
    }

    #[test]
    fn slow_transient_invalid_inputs() {
        use ThermalError::*;
        assert_eq!(slow_transient(0.0, 1.0, 1.0, 1.0), Err(NotPositive("tau")));
        assert_eq!(slow_transient(-1.0, 1.0, 1.0, 1.0), Err(NotPositive("tau")));
        assert_eq!(
            slow_transient(f64::NAN, 1.0, 1.0, 1.0),
            Err(NotFinite("tau"))
        );
        assert_eq!(
            slow_transient(1.0, f64::INFINITY, 1.0, 1.0),
            Err(NotFinite("t_ox"))
        );
        assert_eq!(slow_transient(1.0, 0.0, 1.0, 1.0), Err(NotPositive("t_ox")));
        assert_eq!(
            slow_transient(1.0, 1.0, -1.0, 1.0),
            Err(NotPositive("alpha_th"))
        );
        assert_eq!(
            slow_transient(1.0, 1.0, f64::NAN, 1.0),
            Err(NotFinite("alpha_th"))
        );
        assert_eq!(
            slow_transient(1.0, 1.0, 1.0, 0.0),
            Err(NotPositive("min_ratio"))
        );
        assert_eq!(
            slow_transient(1.0, 1.0, 1.0, f64::INFINITY),
            Err(NotFinite("min_ratio"))
        );
        // Valid inputs whose result overflows are an error, not inf or NaN.
        assert_eq!(
            slow_transient(1.0, 1e200, 1e-200, 1.0),
            Err(Overflow("t_diff"))
        );
        assert_eq!(
            slow_transient(1e300, 1e-200, 1.0, 1.0),
            Err(Overflow("ratio"))
        );
    }

    /// Test plan item 7: each invalid-input class has its error.
    #[test]
    fn invalid_inputs_are_errors() {
        use ThermalError::*;
        assert_eq!(
            film_resistance(0.0, T_OX, A, 1e-8),
            Err(NotPositive("kappa"))
        );
        assert_eq!(
            film_resistance(-1.0, T_OX, A, 1e-8),
            Err(NotPositive("kappa"))
        );
        assert_eq!(
            film_resistance(f64::NAN, T_OX, A, 1e-8),
            Err(NotFinite("kappa"))
        );
        assert_eq!(film_resistance(1.0, 0.0, A, 1e-8), Err(NotPositive("t_ox")));
        assert_eq!(film_resistance(1.0, T_OX, 0.0, 1e-8), Err(NotPositive("a")));
        assert_eq!(
            film_resistance(1.0, T_OX, A, f64::INFINITY),
            Err(NotFinite("b"))
        );
        assert_eq!(film_resistance(1.0, T_OX, A, A), Err(RadiusNotBelowOuter));
        assert_eq!(
            film_resistance(1.0, T_OX, 2.0 * A, A),
            Err(RadiusNotBelowOuter)
        );
        assert_eq!(spherical_resistance(1.0, -1.0), Err(NotPositive("t_ox")));
        assert_eq!(disc_resistance(0.0, A), Err(NotPositive("kappa_el")));
        assert_eq!(disc_resistance(1.0, -A), Err(NotPositive("a")));
        assert_eq!(
            parallel_resistance(f64::INFINITY, 1.0, ElectrodeCount::One),
            Err(NotFinite("r_film"))
        );
        assert_eq!(
            parallel_resistance(1.0, 0.0, ElectrodeCount::One),
            Err(NotPositive("r_disc"))
        );
        assert_eq!(
            steady_temperature(300.0, -1e-9, 1.0),
            Err(Negative("power"))
        );
        assert_eq!(steady_temperature(0.0, 1.0, 1.0), Err(NotPositive("t0")));
        assert_eq!(time_constant(1.0, 0.0), Err(NotPositive("c_th")));
        assert_eq!(
            transient_temperature(300.0, 400.0, 1.0, -1.0),
            Err(Negative("t"))
        );
        assert_eq!(
            transient_temperature(300.0, 400.0, 1.0, f64::NAN),
            Err(NotFinite("t"))
        );
        assert_eq!(thin_filament(A, T_OX, 0.0), Err(NotPositive("max_ratio")));

        // Valid inputs whose result overflows are an error, not inf or NaN.
        assert_eq!(spherical_resistance(1e-300, 1e-300), Err(Overflow("R_sph")));

        let spot = model(Some(ElectrodeCount::Two));
        assert_eq!(spot.steady(A, T_OX, -1.0, 300.0), Err(Negative("power")));
        assert_eq!(
            spot.steady(1e-8, T_OX, 1.0, 300.0),
            Err(RadiusNotBelowOuter)
        );
    }

    #[test]
    fn parameters_are_checked() {
        let wrong = Parameter::new(1.1, "W/mK", Source::Assumed, None);
        assert_eq!(
            LumpedSpot::new(wrong, FilmPath::Spherical, None, HEAT_CAPACITY_ASSUMED, 0.5),
            Err(ThermalError::WrongUnit {
                name: "kappa",
                expected: CONDUCTIVITY_UNIT,
                found: "W/mK"
            })
        );
        let b_wrong = Parameter::new(5.0, "nm", Source::Assumed, None);
        assert!(matches!(
            LumpedSpot::new(
                KAPPA_HFO2,
                FilmPath::Cylindrical {
                    outer_radius: b_wrong
                },
                None,
                HEAT_CAPACITY_ASSUMED,
                0.5
            ),
            Err(ThermalError::WrongUnit { name: "b", .. })
        ));
        let neg_c = Parameter::new(-1.0, HEAT_CAPACITY_UNIT, Source::Assumed, None);
        assert_eq!(
            LumpedSpot::new(KAPPA_HFO2, FilmPath::Spherical, None, neg_c, 0.5),
            Err(ThermalError::NotPositive("c_th"))
        );
        let el_wrong = Electrodes {
            kappa_el: Parameter::new(0.0, CONDUCTIVITY_UNIT, Source::Assumed, None),
            count: ElectrodeCount::One,
        };
        assert_eq!(
            LumpedSpot::new(
                KAPPA_HFO2,
                FilmPath::Spherical,
                Some(el_wrong),
                HEAT_CAPACITY_ASSUMED,
                0.5
            ),
            Err(ThermalError::NotPositive("kappa_el"))
        );

        let spot = model(Some(ElectrodeCount::Two));
        assert_eq!(
            spot.sources(),
            vec![
                Source::Citation(PALUMBO_2014),
                Source::Assumed,
                Source::Assumed,
                Source::Assumed
            ]
        );
    }

    #[test]
    fn error_messages() {
        assert_eq!(
            ThermalError::NotPositive("kappa").to_string(),
            "kappa must be positive"
        );
        assert_eq!(
            ThermalError::WrongUnit {
                name: "b",
                expected: "m",
                found: "nm"
            }
            .to_string(),
            "b must be in m, found nm"
        );
    }

    /// Test plan item 8: each test parameter has a row in
    /// `docs/data-provenance.md`; a cited row holds the key, an assumed row
    /// says `assumed`.
    #[test]
    fn every_test_parameter_has_a_provenance_row() {
        let doc = include_str!("../../../docs/data-provenance.md");
        for (name, p) in ALL {
            let row = doc
                .lines()
                .find(|l| l.starts_with(&format!("| {name}")))
                .unwrap_or_else(|| panic!("no provenance row for {name}"));
            assert!(row.contains("thermal.rs"), "row for {name}: {row}");
            match p.source() {
                Source::Citation(key) => {
                    assert!(row.contains(key), "row for {name} lacks {key}");
                }
                Source::Assumed => assert!(row.contains("assumed:"), "row for {name}: {row}"),
                Source::Formula(_) => panic!("{name}: unexpected formula source"),
            }
        }
    }
}

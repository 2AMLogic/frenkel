//! Spot thermal model: a lumped thermal resistance (milestone M5).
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
//! `T_spot = T0 + P R_th` ([`steady_temperature`]). No solver, mesh or ODE
//! stepper is involved. The lump has no transient: the time-dependent heat
//! problem is the spatially resolved field of the submodule [`field`].
//!
//! `P` is the **heat** power: the caller applies the heat fraction `f2`
//! (design note section 3). The growth law, `f2` and the coupling to M4 are
//! not in this module.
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
//! `W/(m K)` and the outer radius `b` in `m`. None has a default.
//! [`LumpedSpot::new`] checks their units. The operating point (`a`, `t_ox`,
//! `P`, `T0`) is plain SI `f64`. The free functions take plain `f64`
//! throughout, for callers that have already read the values.
//!
//! # Validity
//!
//! The model assumes a thin filament, `a << t_ox`; the growth path reports
//! when that fails (`growth::Flags::radius_near_t_ox`). Invalid input
//! (non-finite or non-positive geometry or conductivity, `a >= b`, negative
//! power) is a [`ThermalError`], never a panic or a NaN.
//!
//! ```
//! use frenkel::parameter::{Parameter, Source};
//! use frenkel::thermal::{
//!     steady_temperature, ElectrodeCount, Electrodes, FilmPath, LumpedSpot,
//! };
//!
//! // HfO2, Palumbo et al. 2014, Table I. Not known to be a thin-film value.
//! let kappa = Parameter::new(1.1, "W/(m K)", Source::Citation("doi:10.1063/1.4882116"), None);
//! // Illustrative, unsourced values.
//! let b = Parameter::assumed(5.0e-9, "m");
//! let kappa_el = Parameter::assumed(100.0, "W/(m K)");
//!
//! let spot = LumpedSpot::new(
//!     kappa,
//!     FilmPath::Cylindrical { outer_radius: b },
//!     Some(Electrodes { kappa_el, count: ElectrodeCount::Two }),
//! )
//! .unwrap();
//!
//! // A 0.5 nm filament through 5 nm of film, 10 uW of heat, 300 K ambient.
//! let r_th = spot.resistance(0.5e-9, 5.0e-9).unwrap();
//! let t = steady_temperature(300.0, 1.0e-5, r_th).unwrap();
//! assert!(t > 300.0);
//! assert!((t - 300.0 - 1.0e-5 * r_th).abs() < 1e-9);
//! ```

pub mod coupling;
pub mod damage;
pub mod field;

use crate::parameter::{unit, Parameter, Source, UnitMismatch};
use std::f64::consts::PI;
use std::fmt;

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
    WrongUnit(UnitMismatch),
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
            Self::WrongUnit(e) => fmt::Display::fmt(&e, f),
            Self::Overflow(n) => write!(f, "{n} overflows"),
        }
    }
}

impl std::error::Error for ThermalError {}

impl From<UnitMismatch> for ThermalError {
    fn from(e: UnitMismatch) -> Self {
        Self::WrongUnit(e)
    }
}

pub(crate) fn finite(name: &'static str, x: f64) -> Result<f64, ThermalError> {
    if x.is_finite() {
        Ok(x)
    } else {
        Err(ThermalError::NotFinite(name))
    }
}

pub(crate) fn positive(name: &'static str, x: f64) -> Result<f64, ThermalError> {
    finite(name, x)?;
    if x > 0.0 {
        Ok(x)
    } else {
        Err(ThermalError::NotPositive(name))
    }
}

pub(crate) fn non_negative(name: &'static str, x: f64) -> Result<f64, ThermalError> {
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

/// The lumped spot thermal model, with its constants as [`Parameter`]s.
///
/// Holds the film conductivity, the film path and the electrode paths (or none,
/// to reproduce a film-only form such as Palumbo et al. 2014, Eq. (6)).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LumpedSpot {
    kappa: Parameter,
    film: FilmPath,
    electrodes: Option<Electrodes>,
}

impl LumpedSpot {
    /// Builds the model.
    ///
    /// `kappa` and `electrodes.kappa_el` must be in `"W/(m K)"`, the outer
    /// radius of a [`FilmPath::Cylindrical`] in `"m"`; all must be positive.
    ///
    /// # Errors
    ///
    /// [`ThermalError::WrongUnit`] for a parameter with another unit label,
    /// and [`ThermalError::NotPositive`] or [`ThermalError::NotFinite`] for a
    /// non-positive parameter value.
    pub fn new(
        kappa: Parameter,
        film: FilmPath,
        electrodes: Option<Electrodes>,
    ) -> Result<Self, ThermalError> {
        positive(
            "kappa",
            kappa.expect_unit("kappa", unit::THERMAL_CONDUCTIVITY)?,
        )?;
        if let FilmPath::Cylindrical { outer_radius } = &film {
            positive("b", outer_radius.expect_unit("b", unit::LENGTH)?)?;
        }
        if let Some(e) = &electrodes {
            positive(
                "kappa_el",
                e.kappa_el
                    .expect_unit("kappa_el", unit::THERMAL_CONDUCTIVITY)?,
            )?;
        }
        Ok(Self {
            kappa,
            film,
            electrodes,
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
        v
    }

    /// Lumped thermal resistance `R_th` (K/W) for a filament of radius `a`
    /// through a film of thickness `t_ox` (both m).
    ///
    /// # Errors
    ///
    /// As [`film_resistance`], [`spherical_resistance`], [`disc_resistance`]
    /// and [`parallel_resistance`].
    pub fn resistance(&self, a: f64, t_ox: f64) -> Result<f64, ThermalError> {
        positive("a", a)?;
        let kappa = self.kappa.value();
        let r_film = match &self.film {
            FilmPath::Cylindrical { outer_radius } => {
                film_resistance(kappa, t_ox, a, outer_radius.value())?
            }
            FilmPath::Spherical => spherical_resistance(kappa, t_ox)?,
        };
        match &self.electrodes {
            Some(e) => {
                let r_disc = disc_resistance(e.kappa_el.value(), a)?;
                parallel_resistance(r_film, r_disc, e.count)
            }
            None => Ok(r_film),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testing::rel_err;
    use std::f64::consts::E;

    /// Citation key of Palumbo, Lombardo and Eizenberg 2014, as in
    /// `docs/data-provenance.md`.
    const PALUMBO_2014: &str = "doi:10.1063/1.4882116";

    // Palumbo et al. 2014, Table I, "Thermal conductivity [W/m K]", checked
    // against the paper. Not known to be thin-film values; test inputs only.
    const KAPPA_AL2O3: Parameter = Parameter::new(
        30.0,
        unit::THERMAL_CONDUCTIVITY,
        Source::Citation(PALUMBO_2014),
        None,
    );
    const KAPPA_SI3N4: Parameter = Parameter::new(
        30.0,
        unit::THERMAL_CONDUCTIVITY,
        Source::Citation(PALUMBO_2014),
        None,
    );
    const KAPPA_HFO2: Parameter = Parameter::new(
        1.1,
        unit::THERMAL_CONDUCTIVITY,
        Source::Citation(PALUMBO_2014),
        None,
    );
    const KAPPA_SIO2: Parameter = Parameter::new(
        1.4,
        unit::THERMAL_CONDUCTIVITY,
        Source::Citation(PALUMBO_2014),
        None,
    );

    // Illustrative values, not material data.
    const KAPPA_EL_ASSUMED: Parameter = Parameter::assumed(100.0, unit::THERMAL_CONDUCTIVITY);
    const OUTER_RADIUS_ASSUMED: Parameter = Parameter::assumed(5.0e-9, unit::LENGTH);

    /// Every test parameter with the name of its row in
    /// `docs/data-provenance.md`.
    const ALL: [(&str, Parameter); 6] = [
        ("`KAPPA_AL2O3`", KAPPA_AL2O3),
        ("`KAPPA_SI3N4`", KAPPA_SI3N4),
        ("`KAPPA_HFO2`", KAPPA_HFO2),
        ("`KAPPA_SIO2`", KAPPA_SIO2),
        ("`KAPPA_EL_ASSUMED`", KAPPA_EL_ASSUMED),
        ("`OUTER_RADIUS_ASSUMED`", OUTER_RADIUS_ASSUMED),
    ];

    const T_OX: f64 = 5.0e-9;
    const A: f64 = 0.5e-9;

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
        )
        .unwrap()
    }

    /// Test plan item 1: hand-computed closed forms, relative 1e-12.
    #[test]
    fn film_and_disc_match_closed_form() {
        // ln(10) / (2 pi 1.1 5e-9) and 1 / (4 100 0.5e-9).
        let r_film = film_resistance(1.1, T_OX, A, 10.0 * A).unwrap();
        let expected_film = std::f64::consts::LN_10 / (2.0 * PI * 1.1 * 5.0e-9);
        assert!(rel_err(r_film, expected_film) <= 1e-12, "{r_film}");
        assert!(rel_err(r_film, 6.662_8e7) <= 1e-4, "{r_film}");

        let r_disc = disc_resistance(100.0, A).unwrap();
        assert!(rel_err(r_disc, 5.0e6) <= 1e-12, "{r_disc}");
    }

    /// Test plan item 2: the parallel combination and its two limits.
    #[test]
    fn parallel_combination_and_limits() {
        let r_film = film_resistance(1.1, T_OX, A, 10.0 * A).unwrap();
        let r_disc = disc_resistance(100.0, A).unwrap();
        for (n, count) in [(1.0, ElectrodeCount::One), (2.0, ElectrodeCount::Two)] {
            let r = parallel_resistance(r_film, r_disc, count).unwrap();
            assert!(rel_err(r, 1.0 / (1.0 / r_film + n / r_disc)) <= 1e-12);
            assert!(r < r_film && r < r_disc / n);
        }

        // Electrode path negligible: kappa_el -> 0, R_disc -> inf, R_th -> R_film.
        let r_disc_tiny = disc_resistance(1e-12, A).unwrap();
        let r = parallel_resistance(r_film, r_disc_tiny, ElectrodeCount::Two).unwrap();
        assert!(rel_err(r, r_film) <= 1e-9, "{r} vs {r_film}");

        // Film path negligible: kappa -> 0, R_th -> R_disc / n_el.
        let r_film_tiny = film_resistance(1e-12, T_OX, A, 10.0 * A).unwrap();
        let r = parallel_resistance(r_film_tiny, r_disc, ElectrodeCount::Two).unwrap();
        assert!(rel_err(r, r_disc / 2.0) <= 1e-9, "{r}");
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
                assert!(rel_err(r_sph, r_film) <= 1e-12, "{r_sph} vs {r_film}");
            }
            assert!(rel_err(r_sph, 1.0 / (2.0 * PI * k * T_OX)) <= 1e-15);
        }
        // Independent of the filament radius in the model too.
        let spot = LumpedSpot::new(KAPPA_SIO2, FilmPath::Spherical, None).unwrap();
        let r1 = spot.resistance(0.1e-9, T_OX).unwrap();
        let r2 = spot.resistance(1.0e-9, T_OX).unwrap();
        assert_eq!(r1.to_bits(), r2.to_bits());
    }

    /// Spherical film-only model against Palumbo et al. 2014, Eq. (6):
    /// T = f2 V I / (2 pi t_ox kappa) + T_amb.
    #[test]
    fn spherical_model_reproduces_palumbo_eq6() {
        let spot = LumpedSpot::new(KAPPA_SIO2, FilmPath::Spherical, None).unwrap();
        let (f2, v, i, t_amb, t_ox) = (0.25, 4.0, 1.0e-6, 300.0, 2.0e-9);
        let r_th = spot.resistance(0.1e-9, t_ox).unwrap();
        let temperature = steady_temperature(t_amb, f2 * v * i, r_th).unwrap();
        let eq6 = f2 * v * i / (2.0 * PI * t_ox * 1.4) + t_amb;
        assert!(rel_err(temperature, eq6) <= 1e-12, "{temperature}");
    }

    /// Thermal-conductivity trend (design note section 8): at matched
    /// geometry and power the low-kappa film runs hotter; Al2O3 and Si3N4
    /// (equal kappa in Table I) give the same temperature.
    #[test]
    fn lower_kappa_runs_hotter() {
        let t = |kappa: Parameter| {
            let r_th = LumpedSpot::new(kappa, FilmPath::Spherical, None)
                .unwrap()
                .resistance(A, 9.0e-9)
                .unwrap();
            steady_temperature(300.0, 1.0e-6, r_th).unwrap()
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
        let r_th = spot.resistance(A, T_OX).unwrap();
        let t1 = steady_temperature(300.0, 2.0e-6, r_th).unwrap();
        assert!(rel_err(t1 - 300.0, 2.0e-6 * r_th) <= 1e-12);
        let t2 = steady_temperature(300.0, 4.0e-6, r_th).unwrap();
        assert!(rel_err(t2 - 300.0, 2.0 * (t1 - 300.0)) <= 1e-12);
        assert_eq!(steady_temperature(300.0, 0.0, r_th).unwrap(), 300.0);
    }

    /// The model's R_th is the hand-built parallel combination.
    #[test]
    fn model_resistance_matches_free_functions() {
        let r_film = film_resistance(1.1, T_OX, A, 5.0e-9).unwrap();
        let r_disc = disc_resistance(100.0, A).unwrap();
        assert!(rel_err(model(None).resistance(A, T_OX).unwrap(), r_film) <= 1e-15);
        for (n, count) in [(1.0, ElectrodeCount::One), (2.0, ElectrodeCount::Two)] {
            let r = model(Some(count)).resistance(A, T_OX).unwrap();
            assert!(rel_err(r, 1.0 / (1.0 / r_film + n / r_disc)) <= 1e-12);
        }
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

        // Valid inputs whose result overflows are an error, not inf or NaN.
        assert_eq!(spherical_resistance(1e-300, 1e-300), Err(Overflow("R_sph")));

        let spot = model(Some(ElectrodeCount::Two));
        assert_eq!(spot.resistance(1e-8, T_OX), Err(RadiusNotBelowOuter));
        assert_eq!(spot.resistance(0.0, T_OX), Err(NotPositive("a")));

        // The radius is checked on every film/electrode configuration, also
        // the spherical electrode-free one that does not otherwise use it.
        let sph = LumpedSpot::new(KAPPA_SIO2, FilmPath::Spherical, None).unwrap();
        assert_eq!(sph.resistance(0.0, T_OX), Err(NotPositive("a")));
        assert_eq!(sph.resistance(-1.0, T_OX), Err(NotPositive("a")));
        assert_eq!(sph.resistance(f64::NAN, T_OX), Err(NotFinite("a")));
        assert_eq!(sph.resistance(f64::INFINITY, T_OX), Err(NotFinite("a")));
    }

    #[test]
    fn parameters_are_checked() {
        let wrong = Parameter::assumed(1.1, "W/mK");
        assert_eq!(
            LumpedSpot::new(wrong, FilmPath::Spherical, None),
            Err(ThermalError::WrongUnit(UnitMismatch {
                name: "kappa",
                expected: unit::THERMAL_CONDUCTIVITY,
                found: "W/mK"
            }))
        );
        let b_wrong = Parameter::assumed(5.0, "nm");
        assert!(matches!(
            LumpedSpot::new(
                KAPPA_HFO2,
                FilmPath::Cylindrical {
                    outer_radius: b_wrong
                },
                None
            ),
            Err(ThermalError::WrongUnit(UnitMismatch { name: "b", .. }))
        ));
        let el_wrong = Electrodes {
            kappa_el: Parameter::assumed(0.0, unit::THERMAL_CONDUCTIVITY),
            count: ElectrodeCount::One,
        };
        assert_eq!(
            LumpedSpot::new(KAPPA_HFO2, FilmPath::Spherical, Some(el_wrong)),
            Err(ThermalError::NotPositive("kappa_el"))
        );

        let spot = model(Some(ElectrodeCount::Two));
        assert_eq!(
            spot.sources(),
            vec![
                Source::Citation(PALUMBO_2014),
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
            ThermalError::WrongUnit(UnitMismatch {
                name: "b",
                expected: "m",
                found: "nm"
            })
            .to_string(),
            "b: unit is \"nm\", expected \"m\""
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

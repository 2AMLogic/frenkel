//! The M5 published-trend cases: the growth law, the spot heating and the
//! grids shared by `crates/frenkel/tests/m5_published_trends.rs` and the
//! validation report ([`crate::validation_report`]).
//!
//! **Direction and equality only.** The sources (Palumbo, Lombardo and
//! Eizenberg 2014, doi:10.1063/1.4882116, Fig. 4, Eqs. (3) to (6) and text)
//! give the direction of each trend, and that two films of the same
//! conductivity grow equally, but no number. No digitised curve and no
//! simulator output is used. Every input is illustrative (`Source::Assumed`)
//! except the film conductivities, which are the paper's Table I; rows:
//! `docs/data-provenance.md`, "M5 published-trend test inputs" and the rows
//! named "M5 trend: ...".

use crate::constants::ELEMENTARY_CHARGE;
use crate::growth::{GrowthError, GrowthLaw, SpotHeating};
use crate::parameter::{Parameter, Source};
use crate::thermal::{FilmPath, LumpedSpot, ThermalError};

const Q: f64 = ELEMENTARY_CHARGE.value();
const KB: f64 = 1.380_649e-23;

/// Oxide thickness of the trend cases, in m.
pub const T_OX: f64 = 2e-9;

/// Palumbo, Lombardo and Eizenberg 2014, as keyed in
/// `docs/data-provenance.md`.
pub const PALUMBO_2014: &str = "doi:10.1063/1.4882116";

/// Film thermal conductivities, in W/(m K): Palumbo et al. 2014, Table I.
pub const KAPPA_AL2O3: f64 = 30.0;
/// See [`KAPPA_AL2O3`].
pub const KAPPA_SI3N4: f64 = 30.0;
/// See [`KAPPA_AL2O3`].
pub const KAPPA_HFO2: f64 = 1.1;
/// See [`KAPPA_AL2O3`].
pub const KAPPA_SIO2: f64 = 1.4;

/// Spot radius of the conductivity trend, in m. Illustrative, `assumed`.
pub const SPOT_RADIUS: f64 = 0.2e-9;

/// Spot voltages of the conductivity trend, in V.
pub const CONDUCTIVITY_V: [f64; 3] = [1.0, 2.0, 3.0];
/// Spot currents of the conductivity trend, in A.
pub const CONDUCTIVITY_I: [f64; 3] = [1e-7, 1e-6, 5e-6];
/// The conductivity trend is read below this spot temperature, in K.
pub const CONDUCTIVITY_T_MAX: f64 = 1500.0;

/// Activation energies of the growth-law grid, in eV.
pub const E_A_EV: [f64; 3] = [0.3, 0.5, 0.7];
/// Spot temperatures of the growth-law grid, in K.
pub const T_GRID: [f64; 5] = [300.0, 500.0, 750.0, 1000.0, 1500.0];
/// Spot voltages of the growth-law grid, in V.
pub const V_GRID: [f64; 4] = [0.5, 1.0, 2.0, 4.0];

fn assumed(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

/// A film conductivity as a cited parameter.
#[must_use]
pub fn kappa(v: f64) -> Parameter {
    Parameter::new(v, "W/(m K)", Source::Citation(PALUMBO_2014), None)
}

/// Growth law with `E_a` in eV and `D(1000 K)` = 1e-17 m^2/s, `f1` = 1, the
/// round numbers of the growth and compliance tests (inside the ranges of
/// Palumbo et al. 2014; test inputs only).
///
/// # Panics
///
/// Never for a finite positive `e_a_ev`.
#[must_use]
pub fn law(e_a_ev: f64) -> GrowthLaw {
    let e_a = e_a_ev * Q;
    let d0 = 1e-17 * (e_a / (KB * 1000.0)).exp();
    GrowthLaw::new(
        assumed(d0, "m^2/s"),
        assumed(e_a, "J"),
        assumed(1.0, "1"),
        T_OX,
    )
    .expect("valid growth law")
}

/// Spot heating from 300 K with `f2` = 0.5 and thermal resistance `r_th`.
///
/// # Panics
///
/// Never for a finite positive `r_th`.
#[must_use]
pub fn heating(r_th: f64) -> SpotHeating {
    SpotHeating::new(300.0, r_th, assumed(0.5, "1")).expect("valid spot heating")
}

/// Why a trend could not be evaluated (a library call failed).
#[derive(Debug, Clone, PartialEq)]
pub enum TrendError {
    /// The thermal model failed.
    Thermal(ThermalError),
    /// The growth model failed.
    Growth(GrowthError),
}

impl From<ThermalError> for TrendError {
    fn from(e: ThermalError) -> Self {
        Self::Thermal(e)
    }
}

impl From<GrowthError> for TrendError {
    fn from(e: GrowthError) -> Self {
        Self::Growth(e)
    }
}

/// Growth rate against film conductivity, through the whole chain:
/// `LumpedSpot` (Palumbo et al. 2014, Eq. (6), the spherical film path) ->
/// `SpotHeating` (`T_spot = T0 + f2 V I R_th`) -> `GrowthLaw::alpha`.
///
/// Returns `None` if the spot temperature reaches [`CONDUCTIVITY_T_MAX`].
///
/// # Errors
///
/// [`TrendError`] if a library call fails.
pub fn conductivity_rate(k: f64, v: f64, i: f64) -> Result<Option<f64>, TrendError> {
    let spot = LumpedSpot::new(
        kappa(k),
        FilmPath::Spherical,
        None,
        assumed(1e-18, "J/K"),
        0.5,
    )?;
    let (r_th, _) = spot.resistance(SPOT_RADIUS, T_OX)?;
    let t = heating(r_th).t_spot(v, i)?;
    if t >= CONDUCTIVITY_T_MAX {
        return Ok(None);
    }
    Ok(Some(law(0.5).alpha(t, v)?))
}

/// Number of `(V, I)` points of the conductivity trend where the published
/// direction or equality fails: Al2O3 and Si3N4 grow equally (bit for bit),
/// and HfO2 grows faster than SiO2, which grows faster than Al2O3. A point
/// that leaves the temperature range counts as a failure.
///
/// # Errors
///
/// [`TrendError`] if a library call fails.
pub fn conductivity_violations() -> Result<usize, TrendError> {
    let mut bad = 0;
    for v in CONDUCTIVITY_V {
        for i in CONDUCTIVITY_I {
            let rate = |k: f64| conductivity_rate(k, v, i);
            let (al, si3, hf, sio2) = (
                rate(KAPPA_AL2O3)?,
                rate(KAPPA_SI3N4)?,
                rate(KAPPA_HFO2)?,
                rate(KAPPA_SIO2)?,
            );
            let (Some(al), Some(si3), Some(hf), Some(sio2)) = (al, si3, hf, sio2) else {
                bad += 1;
                continue;
            };
            if al.to_bits() != si3.to_bits() || !(hf > sio2 && sio2 > al) {
                bad += 1;
            }
        }
    }
    Ok(bad)
}

/// Number of `(E_a, V)` grid lines on which the growth rate does not rise
/// with the spot temperature over [`T_GRID`].
///
/// # Errors
///
/// [`TrendError`] if a library call fails.
pub fn temperature_violations() -> Result<usize, TrendError> {
    let mut bad = 0;
    for e in E_A_EV {
        let l = law(e);
        for v in V_GRID {
            let a: Result<Vec<f64>, _> = T_GRID.iter().map(|&t| l.alpha(t, v)).collect();
            bad += usize::from(!a?.windows(2).all(|w| w[1] > w[0]));
        }
    }
    Ok(bad)
}

/// Number of `(E_a, T)` grid lines on which the growth rate does not rise
/// with the spot voltage over [`V_GRID`].
///
/// # Errors
///
/// [`TrendError`] if a library call fails.
pub fn voltage_violations() -> Result<usize, TrendError> {
    let mut bad = 0;
    for e in E_A_EV {
        let l = law(e);
        for t in T_GRID {
            let a: Result<Vec<f64>, _> = V_GRID.iter().map(|&v| l.alpha(t, v)).collect();
            bad += usize::from(!a?.windows(2).all(|w| w[1] > w[0]));
        }
    }
    Ok(bad)
}

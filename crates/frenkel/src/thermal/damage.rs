//! The damage radius of a heat pulse: how far a stated threshold temperature
//! is exceeded around a heat source (milestone M5, on the spatial heat field
//! of [`super::field`]).
//!
//! This module adds no solver. A temperature field comes from
//! [`HeatField::steady`] or [`HeatField::step`]; here it is only thresholded,
//! and the transient step is repeated for a rectangular pulse.
//!
//! # What is measured
//!
//! [`isotherm`] collects the cells connected to the source cell through
//! medium cells (not sinks) whose temperature is above the threshold. The
//! region is reported as its cell count, its volume, its **reach** (the
//! largest distance from the centre of the source cell to the centre of a
//! cell in the region) and its **equivalent radius** `(3 V / 4 pi)^(1/3)` of
//! the sphere with the same volume. Both radii are resolved to about one cell
//! edge: they change in steps as cells cross the threshold.
//!
//! - A threshold at or above the temperature of the source cell gives an
//!   empty region (zero cells, zero radius).
//! - A threshold below every medium temperature gives every medium cell
//!   connected to the source, i.e. the whole medium.
//! - Sink cells are never part of the region, whatever their temperature:
//!   an electrode is held, not heated.
//!
//! The threshold is a caller input (a temperature at which a given material
//! is damaged). There is no default, and no value is claimed here for any
//! material.
//!
//! # Pulses
//!
//! A rectangular pulse of power `P` (W) and width `w` (s) delivers the energy
//! `E = P w`. [`PulseProbe`] applies the power to one cell for `w` in a given
//! number of equal backward-Euler steps of [`HeatField::step`] (first order
//! in the step, S. V. Patankar, *Numerical Heat Transfer and Fluid Flow*
//! (Hemisphere, 1980), chapter 4 **\[textbook\]**). From a field that starts
//! in equilibrium, a source that is held and not negative raises the
//! temperature of every cell at every time (a maximum-principle property of
//! the heat equation, H. S. Carslaw and J. C. Jaeger, *Conduction of Heat in
//! Solids*, 2nd ed. (Oxford, 1959) **\[textbook\]**), so the region at the
//! end of the pulse is the largest during the pulse. The region after the
//! pulse, while the heat spreads on, is not reported.
//!
//! The radius at the end of a pulse does not decrease when the width grows
//! at a fixed power, so [`PulseProbe::max_energy_within`] finds the largest
//! energy that keeps the radius within a limit by bisection on the width.
//! The reported energy is the largest one *known* to be within the limit, so
//! it is a lower bound of the exact boundary, accurate to the stated relative
//! tolerance in the width (and, because the radius moves in steps, to those
//! steps).
//!
//! # Closed forms used to check it
//!
//! `crates/frenkel/tests/thermal_damage_radius.rs` compares the radii with
//! the point source in an infinite medium, steady
//! (`T - T0 = P / (4 pi kappa r)`, [`super::field::point_source_rise`]) and
//! switched on at `t = 0` (`T - T0 = P erfc(r / (2 sqrt(D t))) / (4 pi kappa
//! r)`), with the point source on the surface of a half-space (twice the
//! steady rise) and with the conductance `4 kappa a` of an isothermal disc on
//! a half-space ([`super::disc_resistance`]), all from Carslaw and Jaeger
//! 1959 **\[textbook\]**.
//!
//! ```
//! use frenkel::numerics::stencil::Grid;
//! use frenkel::parameter::{Parameter, Source};
//! use frenkel::thermal::damage::{isotherm, Radius};
//! use frenkel::thermal::field::{Cell, HeatField, Material};
//!
//! // SiO2 conductivity, Palumbo et al. 2014, Table I (not known to be a
//! // thin-film value); an assumed, illustrative heat capacity.
//! let kappa = Parameter::new(1.4, "W/(m K)", Source::Citation("doi:10.1063/1.4882116"), None);
//! let rho_c = Parameter::new(2.0e6, "J/(m^3 K)", Source::Assumed, None);
//! let film = Material::new(kappa, rho_c).unwrap();
//!
//! // 9 x 9 x 9 cells of 0.5 nm, the outer layer a 300 K sink.
//! let n = 9;
//! let grid = Grid::new(n, n, n, 0.5e-9).unwrap();
//! let cells = (0..grid.cell_count())
//!     .map(|i| {
//!         let (x, y, z) = grid.coords(i);
//!         if [x, y, z].iter().any(|&v| v == 0 || v == n - 1) {
//!             Cell::Sink(300.0)
//!         } else {
//!             Cell::Medium(0)
//!         }
//!     })
//!     .collect();
//! let field = HeatField::new(grid, vec![film], cells).unwrap();
//!
//! let centre = grid.index(4, 4, 4).unwrap();
//! let t = field.steady(&field.point_source(centre, 1.0e-6).unwrap()).unwrap();
//! // The region above 310 K around 1 uW; a hotter threshold gives a smaller one.
//! let warm = isotherm(&field, &t, centre, 310.0).unwrap();
//! let hot = isotherm(&field, &t, centre, 320.0).unwrap();
//! assert!(hot.radius(Radius::Reach) < warm.radius(Radius::Reach));
//! ```

use super::field::{Cell, HeatField, HeatFieldError};
use super::{positive, ThermalError};
use crate::numerics::{bisect_rel, RootError};
use std::f64::consts::PI;
use std::fmt;

/// Iteration cap of the width bisection in [`PulseProbe::max_energy_within`]:
/// far above the `log2` of any representable width ratio over `rel_tol`.
const BISECTION_MAX_ITER: usize = 200;

/// Why a damage radius could not be computed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DamageError {
    /// The heat field refused an input or its solve failed.
    Field(HeatFieldError),
    /// A scalar input is not a positive finite number.
    Thermal(ThermalError),
    /// The step count is zero.
    NoSteps,
    /// The radius is not within the limit at the short end of the width
    /// bracket, or already within it at the long end, so the boundary is not
    /// between them.
    NotBracketed,
    /// The width bisection failed for a reason other than the bracket (a
    /// `rel_tol` too small to reach, say).
    Root(RootError),
}

impl fmt::Display for DamageError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Field(e) => write!(f, "{e}"),
            Self::Thermal(e) => write!(f, "{e}"),
            Self::NoSteps => write!(f, "a pulse needs at least one step"),
            Self::NotBracketed => write!(
                f,
                "the radius limit is not between the radii at the two ends of the width bracket"
            ),
            Self::Root(e) => write!(f, "width bisection: {e}"),
        }
    }
}

impl std::error::Error for DamageError {}

impl From<HeatFieldError> for DamageError {
    fn from(e: HeatFieldError) -> Self {
        Self::Field(e)
    }
}

impl From<ThermalError> for DamageError {
    fn from(e: ThermalError) -> Self {
        Self::Thermal(e)
    }
}

/// Which radius of an [`Isotherm`] to use.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Radius {
    /// The largest distance from the source cell centre to a region cell centre.
    Reach,
    /// The radius of the sphere with the volume of the region.
    Equivalent,
}

/// The cells around a source that are above a threshold temperature.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Isotherm {
    cells: usize,
    volume: f64,
    reach: f64,
}

impl Isotherm {
    /// The number of cells in the region.
    #[must_use]
    pub const fn cells(&self) -> usize {
        self.cells
    }

    /// The volume (m^3) of the region: its cell count times the cell volume.
    #[must_use]
    pub const fn volume(&self) -> f64 {
        self.volume
    }

    /// The largest distance (m) from the source cell centre to the centre of
    /// a cell of the region; `0` for an empty region or the source cell alone.
    #[must_use]
    pub const fn reach(&self) -> f64 {
        self.reach
    }

    /// The radius (m) as chosen.
    #[must_use]
    pub fn radius(&self, which: Radius) -> f64 {
        match which {
            Radius::Reach => self.reach,
            Radius::Equivalent => (3.0 * self.volume / (4.0 * PI)).cbrt(),
        }
    }
}

/// The region above `threshold` (K) around `source_cell` in a temperature
/// field (K per cell), as described in the module documentation.
///
/// # Errors
///
/// [`DamageError::Thermal`] if `threshold` is not positive and finite;
/// [`DamageError::Field`] with [`HeatFieldError::LengthMismatch`] if
/// `temperature` does not cover the grid or `source_cell` is outside it, and
/// with [`HeatFieldError::SourceOnSink`] if `source_cell` is a sink.
pub fn isotherm(
    field: &HeatField,
    temperature: &[f64],
    source_cell: usize,
    threshold: f64,
) -> Result<Isotherm, DamageError> {
    positive("threshold", threshold)?;
    let grid = field.grid();
    let n = grid.cell_count();
    if temperature.len() != n {
        return Err(HeatFieldError::LengthMismatch {
            name: "temperature",
            expected: n,
            found: temperature.len(),
        }
        .into());
    }
    if source_cell >= n {
        return Err(HeatFieldError::LengthMismatch {
            name: "cell",
            expected: n,
            found: source_cell,
        }
        .into());
    }
    if matches!(field.cells()[source_cell], Cell::Sink(_)) {
        return Err(HeatFieldError::SourceOnSink { cell: source_cell }.into());
    }
    let h = grid.spacing();
    let hot = |i: usize| temperature[i] > threshold && matches!(field.cells()[i], Cell::Medium(_));
    if !hot(source_cell) {
        return Ok(Isotherm {
            cells: 0,
            volume: 0.0,
            reach: 0.0,
        });
    }
    let (sx, sy, sz) = grid.coords(source_cell);
    let mut seen = vec![false; n];
    seen[source_cell] = true;
    let mut stack = vec![source_cell];
    let mut cells = 0_usize;
    let mut farthest_sq = 0_usize;
    while let Some(i) = stack.pop() {
        cells += 1;
        let (x, y, z) = grid.coords(i);
        let d = |a: usize, b: usize| a.abs_diff(b);
        farthest_sq = farthest_sq.max(d(x, sx).pow(2) + d(y, sy).pow(2) + d(z, sz).pow(2));
        for j in grid.neighbours(i) {
            if !seen[j] && hot(j) {
                seen[j] = true;
                stack.push(j);
            }
        }
    }
    // Cell counts stay far below 2^53, so the conversions are exact.
    #[allow(clippy::cast_precision_loss)]
    let (volume, reach) = (cells as f64 * h * h * h, (farthest_sq as f64).sqrt() * h);
    Ok(Isotherm {
        cells,
        volume,
        reach,
    })
}

/// One point of an energy sweep.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SweepPoint {
    /// The pulse width (s).
    pub width: f64,
    /// The delivered energy `P w` (J).
    pub energy: f64,
    /// The region above the threshold at the end of the pulse.
    pub isotherm: Isotherm,
}

/// A rectangular heat pulse of fixed power into one cell of a field that
/// starts in a given temperature state, and the threshold radius it reaches.
#[derive(Debug, Clone, Copy)]
pub struct PulseProbe<'a> {
    field: &'a HeatField,
    initial: &'a [f64],
    source_cell: usize,
    power: f64,
    steps: usize,
    threshold: f64,
}

impl<'a> PulseProbe<'a> {
    /// A probe: `power` (W) goes into `source_cell` for a pulse that
    /// [`PulseProbe::isotherm`] divides into `steps` equal backward-Euler
    /// steps, from the temperature field `initial` (K per cell; the ambient
    /// equilibrium, for the monotonicity argument of the module
    /// documentation), and the region above `threshold` (K) is reported.
    ///
    /// # Errors
    ///
    /// [`DamageError::Thermal`] if `power` or `threshold` is not positive and
    /// finite, [`DamageError::NoSteps`] if `steps` is zero, and
    /// [`DamageError::Field`] for a bad `source_cell` or `initial` (as
    /// [`HeatField::point_source`] and [`isotherm`]).
    pub fn new(
        field: &'a HeatField,
        initial: &'a [f64],
        source_cell: usize,
        power: f64,
        steps: usize,
        threshold: f64,
    ) -> Result<Self, DamageError> {
        positive("power", power)?;
        positive("threshold", threshold)?;
        if steps == 0 {
            return Err(DamageError::NoSteps);
        }
        // Validates the source cell and the initial field once, here.
        field.point_source(source_cell, power)?;
        isotherm(field, initial, source_cell, threshold)?;
        Ok(Self {
            field,
            initial,
            source_cell,
            power,
            steps,
            threshold,
        })
    }

    /// The region above the threshold at the end of a pulse of `width` (s).
    ///
    /// # Errors
    ///
    /// [`DamageError::Thermal`] if `width` is not positive and finite, and
    /// [`DamageError::Field`] if a step fails.
    pub fn isotherm(&self, width: f64) -> Result<Isotherm, DamageError> {
        positive("width", width)?;
        let q = self.field.point_source(self.source_cell, self.power)?;
        #[allow(clippy::cast_precision_loss)]
        let dt = width / self.steps as f64;
        let mut t = self.initial.to_vec();
        for _ in 0..self.steps {
            t = self.field.step(&t, &q, dt)?;
        }
        isotherm(self.field, &t, self.source_cell, self.threshold)
    }

    /// The region at the end of each pulse of the given widths, with the
    /// delivered energy `P w`.
    ///
    /// # Errors
    ///
    /// As [`PulseProbe::isotherm`], for the first width that fails.
    pub fn sweep(&self, widths: &[f64]) -> Result<Vec<SweepPoint>, DamageError> {
        widths
            .iter()
            .map(|&width| {
                Ok(SweepPoint {
                    width,
                    energy: self.power * width,
                    isotherm: self.isotherm(width)?,
                })
            })
            .collect()
    }

    /// The largest energy (J) whose radius `which` stays within `limit` (m),
    /// by bisection on the pulse width between `widths.0` and `widths.1`
    /// ([`bisect_rel`]) until the half-bracket is within `rel_tol` of the
    /// midpoint. The
    /// radius must be within the limit at `widths.0` and above it at
    /// `widths.1`. Returns `P` times the longest width known to be within
    /// the limit.
    ///
    /// # Errors
    ///
    /// [`DamageError::Thermal`] if a width, `limit` or `rel_tol` is not
    /// positive and finite, or the widths are not increasing;
    /// [`DamageError::NotBracketed`] if the limit is not between the radii at
    /// the two widths; [`DamageError::Root`] if the bisection does not reach
    /// `rel_tol`; otherwise as [`PulseProbe::isotherm`].
    pub fn max_energy_within(
        &self,
        which: Radius,
        limit: f64,
        widths: (f64, f64),
        rel_tol: f64,
    ) -> Result<f64, DamageError> {
        let (lo, hi) = widths;
        positive("limit", limit)?;
        positive("rel_tol", rel_tol)?;
        positive("width_lo", lo)?;
        positive("width_hi", hi)?;
        if lo >= hi {
            return Err(ThermalError::NotPositive("width_hi - width_lo").into());
        }
        // Bisection on `radius(w) - limit` by the shared root finder. The
        // first model error is kept and `NaN` handed over, and the longest
        // width seen within the limit is tracked so the result is never a
        // width past it.
        let mut stored: Option<DamageError> = None;
        let mut longest_within = f64::NEG_INFINITY;
        let root = bisect_rel(
            |w| match self.isotherm(w) {
                Ok(iso) => {
                    let excess = iso.radius(which) - limit;
                    if excess <= 0.0 && w > longest_within {
                        longest_within = w;
                    }
                    excess
                }
                Err(e) => {
                    stored.get_or_insert(e);
                    f64::NAN
                }
            },
            lo,
            hi,
            f64::MIN_POSITIVE,
            rel_tol,
            BISECTION_MAX_ITER,
        );
        if let Some(e) = stored {
            return Err(e);
        }
        match root {
            Ok(_) => Ok(self.power * longest_within),
            Err(RootError::NotBracketed) => Err(DamageError::NotBracketed),
            Err(e) => Err(DamageError::Root(e)),
        }
    }
}

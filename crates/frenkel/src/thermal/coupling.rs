//! Coupling of the spatial temperature field to the generation-rate laws
//! (issue #66; `docs/design/m5-thermal.md`, "Coupling to the rate laws", and
//! `docs/design/m2-kinetics.md`, section 4).
//!
//! [`super::field::HeatField`] gives the temperature of every cell of a heat
//! grid. The dielectric [`Lattice`] that the rate laws and the integrator use
//! may be a part of that grid: the heat grid can carry electrode layers above
//! and below the film, so the two indexings differ by an offset in `z`. A
//! [`LatticeOnGrid`] records that offset, checks that the cell edges agree,
//! and turns a temperature array on the grid into what the rate laws read:
//!
//! - the temperature of each lattice cell ([`LatticeOnGrid::temperatures`],
//!   `None` on a [`Cell::Sink`] cell, which is not dielectric);
//! - the rate of each lattice cell, with that cell's temperature in its
//!   [`Drive`] ([`LatticeOnGrid::rates`], through [`cell_rates`]);
//! - for a law that declares [`TemperatureScaling::Arrhenius`], the static
//!   weight `h_i = exp[(E_a/k_B)(1/T_ref − 1/T_i)]` of each cell
//!   ([`LatticeOnGrid::weights`]), the factor the integrator applies to its
//!   shared clock.
//!
//! The temperature is not recomputed here: the Joule loop (defects,
//! conduction, power, temperature, rates) is driven by the integrator's
//! `JouleFeedback` hook (issue #172), whose implementation calls
//! [`LatticeOnGrid::lattice_temperatures`] after each heat solve.
//!
//! # Sources
//!
//! The Arrhenius factor is the thermal-activation form of
//! `docs/design/m2-kinetics.md` section 2.3 **\[textbook\]**; the heat field is
//! H. S. Carslaw and J. C. Jaeger, *Conduction of Heat in Solids*, 2nd ed.
//! (Oxford, 1959) **\[textbook\]**, as used by [`super::field`]. No number is
//! taken from a paper.
//!
//! ```
//! use frenkel::kinetics::{Drive, GenerationRate};
//! use frenkel::kinetics::power_law::PowerLaw;
//! use frenkel::lattice::Lattice;
//! use frenkel::numerics::stencil::Grid;
//! use frenkel::parameter::{Parameter, Source};
//! use frenkel::thermal::coupling::LatticeOnGrid;
//! use frenkel::thermal::field::{Cell, HeatField, Material};
//!
//! let p = |v, u| Parameter::new(v, u, Source::Assumed, None);
//! // A 3 x 3 x 4 film of 0.5 nm cells between two electrode layers at 300 K.
//! let lattice = Lattice::from_parameters(p(0.5e-9, "m"), p(2.25e-18, "m^2"), p(2.0e-9, "m"))
//!     .unwrap();
//! let grid = Grid::new(3, 3, 6, 0.5e-9).unwrap();
//! let mut cells = vec![Cell::Medium(0); 54];
//! for i in (0..9).chain(45..54) {
//!     cells[i] = Cell::Sink(300.0);
//! }
//! let film = Material::new(p(1.4, "W/(m K)"), p(2.0e6, "J/(m^3 K)")).unwrap();
//! let heat = HeatField::new(grid, vec![film], cells).unwrap();
//! let map = LatticeOnGrid::new(lattice, &heat, 1).unwrap();
//!
//! // 1 uW in the middle of the film.
//! let centre = map.grid_index(lattice.index(1, 1, 1).unwrap());
//! let t = heat.steady(&heat.point_source(centre, 1.0e-6).unwrap()).unwrap();
//! let law = PowerLaw::new(2.0e-9).unwrap();
//! let rates = map.rates(&t, &law, &Drive::new(300.0).with_voltage(2.0)).unwrap();
//! // The heated cell generates defects faster than a corner cell.
//! let hot = rates[lattice.index(1, 1, 1).unwrap() as usize].unwrap();
//! let cold = rates[lattice.index(0, 0, 3).unwrap() as usize].unwrap();
//! assert!(hot > cold);
//! ```

use std::fmt;

use super::field::{Cell, HeatField};
use crate::kinetics::{cell_rates, Drive, GenerationRate, MissingDrive, TemperatureScaling};
use crate::lattice::Lattice;
use crate::numerics::stencil::Grid;

/// Relative tolerance on the agreement of the lattice cell edge with the
/// heat-grid spacing: four machine epsilons, enough for the rounding of a
/// value written two ways (`0.5e-9` and `1e-9 / 2`) and far below any
/// physical difference. Numerical parameter, `assumed`
/// (`docs/data-provenance.md`).
pub const SPACING_REL_TOL: f64 = 4.0 * f64::EPSILON;

/// Why a lattice could not be placed on a heat grid, or a temperature array
/// not turned into rates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CouplingError {
    /// The lattice cell edge and the heat-grid spacing differ.
    SpacingMismatch {
        /// `a0` of the lattice, m.
        lattice: f64,
        /// `h` of the grid, m.
        grid: f64,
    },
    /// The lattice does not fit the grid at the offset: its lateral size
    /// differs, or its layers run past the last grid plane.
    ExtentMismatch {
        /// `(nx, ny, nz)` of the lattice.
        lattice: (u32, u32, u32),
        /// `(nx, ny, nz)` of the grid.
        grid: (usize, usize, usize),
        /// The `z` offset asked for.
        z_offset: usize,
    },
    /// A temperature array does not have one entry per grid cell.
    TemperatureCount {
        /// Grid cells.
        expected: usize,
        /// Entries given.
        found: usize,
    },
    /// The temperature of a lattice cell (K) is not finite and positive.
    BadTemperature {
        /// The lattice cell.
        cell: u32,
        /// The value.
        value: f64,
    },
    /// A lattice cell lies on a sink of the heat grid, so it has no
    /// dielectric temperature ([`LatticeOnGrid::lattice_temperatures`]).
    SinkInLattice {
        /// The lattice cell.
        cell: u32,
    },
    /// The drive lacks an entry the law reads.
    MissingDrive(MissingDrive),
    /// Weights were asked of a law that declares no temperature scaling.
    NoTemperatureScaling,
    /// An Arrhenius weight overflows to infinity or underflows to zero.
    WeightOutOfRange {
        /// The lattice cell.
        cell: u32,
        /// Its temperature, K.
        temperature: f64,
    },
}

impl fmt::Display for CouplingError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::SpacingMismatch { lattice, grid } => write!(
                f,
                "lattice cell edge {lattice:e} m differs from the heat-grid spacing {grid:e} m"
            ),
            Self::ExtentMismatch {
                lattice,
                grid,
                z_offset,
            } => write!(
                f,
                "a {lattice:?} lattice does not fit a {grid:?} heat grid at z offset {z_offset}"
            ),
            Self::TemperatureCount { expected, found } => {
                write!(f, "{found} temperatures for {expected} grid cells")
            }
            Self::BadTemperature { cell, value } => write!(
                f,
                "temperature {value} K of lattice cell {cell} is not finite and positive"
            ),
            Self::SinkInLattice { cell } => {
                write!(f, "lattice cell {cell} lies on a heat sink")
            }
            Self::MissingDrive(m) => write!(f, "{m}"),
            Self::NoTemperatureScaling => {
                f.write_str("the law declares no temperature scaling, so it has no weights")
            }
            Self::WeightOutOfRange { cell, temperature } => write!(
                f,
                "Arrhenius weight of lattice cell {cell} at {temperature} K is outside the range of f64"
            ),
        }
    }
}

impl std::error::Error for CouplingError {}

impl From<MissingDrive> for CouplingError {
    fn from(m: MissingDrive) -> Self {
        Self::MissingDrive(m)
    }
}

/// A dielectric [`Lattice`] placed on the grid of a [`HeatField`]: lattice
/// cell `(x, y, z)` is grid cell `(x, y, z + z_offset)`.
#[derive(Debug, Clone, PartialEq)]
pub struct LatticeOnGrid {
    lattice: Lattice,
    grid: Grid,
    z_offset: usize,
    /// Per lattice cell: true where the grid cell is a [`Cell::Sink`].
    sink: Vec<bool>,
}

impl LatticeOnGrid {
    /// Places `lattice` on the grid of `heat`, layer 0 at grid plane
    /// `z_offset` (the number of electrode layers above the film).
    ///
    /// # Errors
    ///
    /// [`CouplingError::SpacingMismatch`] if `a0` and the grid spacing differ
    /// by more than [`SPACING_REL_TOL`]; [`CouplingError::ExtentMismatch`] if
    /// the lateral sizes differ or the layers do not fit below the offset.
    pub fn new(lattice: Lattice, heat: &HeatField, z_offset: usize) -> Result<Self, CouplingError> {
        let grid = *heat.grid();
        let (a0, h) = (lattice.a0().value(), grid.spacing());
        if (a0 - h).abs() > SPACING_REL_TOL * a0.abs().max(h.abs()) {
            return Err(CouplingError::SpacingMismatch {
                lattice: a0,
                grid: h,
            });
        }
        let (lx, ly, lz) = lattice.dims();
        let (gx, gy, gz) = grid.dims();
        let fits = lx as usize == gx
            && ly as usize == gy
            && z_offset
                .checked_add(lz as usize)
                .is_some_and(|top| top <= gz);
        if !fits {
            return Err(CouplingError::ExtentMismatch {
                lattice: lattice.dims(),
                grid: grid.dims(),
                z_offset,
            });
        }
        let mut map = Self {
            lattice,
            grid,
            z_offset,
            sink: Vec::new(),
        };
        map.sink = (0..lattice.cell_count())
            .map(|c| matches!(heat.cells()[map.grid_index(c)], Cell::Sink(_)))
            .collect();
        Ok(map)
    }

    /// The lattice.
    #[must_use]
    pub const fn lattice(&self) -> &Lattice {
        &self.lattice
    }

    /// The `z` offset of layer 0 on the grid.
    #[must_use]
    pub const fn z_offset(&self) -> usize {
        self.z_offset
    }

    /// The grid index of lattice cell `cell`.
    ///
    /// # Panics
    ///
    /// Panics if `cell` is not a cell of the lattice.
    #[must_use]
    pub fn grid_index(&self, cell: u32) -> usize {
        let (x, y, z) = self.lattice.coords(cell);
        self.grid
            .index(x as usize, y as usize, z as usize + self.z_offset)
            .expect("the lattice fits the grid (checked in new)")
    }

    /// The temperature (K) of each lattice cell, in lattice order, read from
    /// `temperature` (one entry per grid cell, as
    /// [`HeatField::steady`] returns). `None` on a sink cell.
    ///
    /// # Errors
    ///
    /// [`CouplingError::TemperatureCount`] for the wrong length;
    /// [`CouplingError::BadTemperature`] for a dielectric cell whose value is
    /// not finite and positive.
    pub fn temperatures(&self, temperature: &[f64]) -> Result<Vec<Option<f64>>, CouplingError> {
        let n = self.grid.cell_count();
        if temperature.len() != n {
            return Err(CouplingError::TemperatureCount {
                expected: n,
                found: temperature.len(),
            });
        }
        (0..self.lattice.cell_count())
            .map(|c| {
                if self.sink[c as usize] {
                    return Ok(None);
                }
                let value = temperature[self.grid_index(c)];
                if value.is_finite() && value > 0.0 {
                    Ok(Some(value))
                } else {
                    Err(CouplingError::BadTemperature { cell: c, value })
                }
            })
            .collect()
    }

    /// As [`LatticeOnGrid::temperatures`] for a lattice that holds only
    /// dielectric cells: the array that
    /// [`crate::integrator::Problem::with_temperatures`] takes.
    ///
    /// # Errors
    ///
    /// As [`LatticeOnGrid::temperatures`], and
    /// [`CouplingError::SinkInLattice`] for the first lattice cell on a sink.
    pub fn lattice_temperatures(&self, temperature: &[f64]) -> Result<Vec<f64>, CouplingError> {
        self.temperatures(temperature)?
            .into_iter()
            .enumerate()
            .map(|(c, t)| {
                t.ok_or(CouplingError::SinkInLattice {
                    cell: u32::try_from(c).expect("lattice cells fit u32"),
                })
            })
            .collect()
    }

    /// The generation rate (1/s) of each lattice cell: `law` read at `drive`
    /// with the cell's own temperature. `None` on a sink cell.
    ///
    /// # Errors
    ///
    /// As [`LatticeOnGrid::temperatures`], and
    /// [`CouplingError::MissingDrive`] if `drive` lacks an entry the law
    /// reads.
    pub fn rates(
        &self,
        temperature: &[f64],
        law: &dyn GenerationRate,
        drive: &Drive,
    ) -> Result<Vec<Option<f64>>, CouplingError> {
        Ok(cell_rates(law, drive, &self.temperatures(temperature)?)?)
    }

    /// The Arrhenius weight `h_i = exp[(E_a/k_B)(1/T_ref − 1/T_i)]` of each
    /// lattice cell against `reference` (K), from the law's declared
    /// [`TemperatureScaling::Arrhenius`]. `None` on a sink cell. A cell at
    /// exactly `reference` has the weight `1.0`.
    ///
    /// # Errors
    ///
    /// As [`LatticeOnGrid::temperatures`];
    /// [`CouplingError::NoTemperatureScaling`] for a
    /// [`TemperatureScaling::General`] law; and
    /// [`CouplingError::WeightOutOfRange`] for a weight that is not a
    /// positive finite `f64`.
    pub fn weights(
        &self,
        temperature: &[f64],
        law: &dyn GenerationRate,
        reference: f64,
    ) -> Result<Vec<Option<f64>>, CouplingError> {
        let scaling = law.temperature_scaling();
        if scaling == TemperatureScaling::General {
            return Err(CouplingError::NoTemperatureScaling);
        }
        self.temperatures(temperature)?
            .into_iter()
            .enumerate()
            .map(|(c, t)| {
                let Some(t) = t else { return Ok(None) };
                let h = scaling.weight(reference, t).expect("Arrhenius");
                if h.is_finite() && h > 0.0 {
                    Ok(Some(h))
                } else {
                    Err(CouplingError::WeightOutOfRange {
                        cell: u32::try_from(c).expect("lattice cells fit u32"),
                        temperature: t,
                    })
                }
            })
            .collect()
    }
}

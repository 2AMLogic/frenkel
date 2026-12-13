//! Spatially resolved temperature on the cell lattice: steady and transient
//! heat conduction with a Joule source and electrode heat sinks (milestone
//! M5, option C of `docs/design/m5-thermal.md` section 3, revisited there in
//! "Option C revisited: the spatial heat field").
//!
//! The lumped model of the parent module gives one spot temperature. This
//! module gives the temperature of every cell, so a consumer can see how far
//! the heating of a conducting path reaches into the surrounding dielectric.
//!
//! # Model
//!
//! Heat conduction with a volumetric source `q` (W/m^3) in a medium of
//! thermal conductivity `kappa` (W/(m K)) and volumetric heat capacity
//! `rho c` (J/(m^3 K)) (H. S. Carslaw and J. C. Jaeger, *Conduction of Heat
//! in Solids*, 2nd ed. (Oxford, 1959) **\[textbook\]**):
//!
//! `rho c dT/dt = div(kappa grad T) + q`.
//!
//! - **Steady** ([`HeatField::steady`]): `-div(kappa grad T) = q`.
//! - **Transient** ([`HeatField::step`]): one fully implicit (backward
//!   Euler) step of length `dt` (S. V. Patankar, *Numerical Heat Transfer
//!   and Fluid Flow* (Hemisphere, 1980), chapter 4 **\[textbook\]**),
//!   `(rho c / dt)(T_new - T_old) - div(kappa grad T_new) = q`. It is
//!   unconditionally stable, so `dt` may span nanoseconds to the steady
//!   limit. It is first order in `dt`.
//! - **Electrodes** are [`Cell::Sink`] cells held at a fixed temperature
//!   (a Dirichlet value), so they take up whatever heat reaches them.
//! - **Outer faces** of the grid are adiabatic. A fixed outer temperature is
//!   a layer of sink cells.
//!
//! Both solves are one call to the shared stencil solver
//! [`crate::numerics::stencil`] with `kappa` as its coefficient; the time
//! step solves the algebraically equivalent incremental system for
//! `delta = T_new - T_ref` (`delta = 0` on sinks) with diagonal `rho c / dt`
//! and source `q + div(kappa grad T_ref)`, keeping the solver tolerance scaled
//! to the step's heat balance rather than the absolute temperature baseline.
//! No second solver and no separate time stepper is involved. Material
//! interfaces use the harmonic-mean face conductivity of that solver, which
//! keeps the heat flux continuous across them.
//!
//! [`ThermalTransient`] builds multi-channel volume-weighted sources, steps
//! [`HeatField::step`] over arbitrary intervals, tracks per-region peak
//! temperatures, and closes the discrete backward-Euler energy balance
//! ([`ThermalBalance`]).
//!
//! The Joule power density is an input per cell. Where it comes from (the
//! conducting-path solve, the heat fraction `f2` of the design note) is the
//! caller's business. Temperature-dependent `kappa`, melting and feedback
//! into conduction are out of scope.
//!
//! # Closed forms used to check it
//!
//! [`point_source_rise`] (steady point source in an infinite medium),
//! [`diffusivity`] and [`diffusion_time`] (the characteristic time `L^2 / D`)
//! are the analytic references of the tests. The steady line source is the
//! film path of the lumped model, [`super::film_resistance`], with the film
//! thickness as the line length.
//!
//! ```
//! use frenkel::numerics::stencil::Grid;
//! use frenkel::parameter::{Parameter, Source};
//! use frenkel::thermal::field::{Cell, HeatField, Material};
//!
//! // SiO2 conductivity, Palumbo et al. 2014, Table I (not known to be a
//! // thin-film value); an assumed, illustrative heat capacity.
//! let kappa = Parameter::new(1.4, "W/(m K)", Source::Citation("doi:10.1063/1.4882116"), None);
//! let rho_c = Parameter::assumed(2.0e6, "J/(m^3 K)");
//! let film = Material::new(kappa, rho_c).unwrap();
//!
//! // A column of 9 cells of 0.5 nm: an electrode at each end, 7 film cells.
//! let grid = Grid::new(1, 1, 9, 0.5e-9).unwrap();
//! let mut cells = vec![Cell::Medium(0); 9];
//! cells[0] = Cell::Sink(300.0);
//! cells[8] = Cell::Sink(300.0);
//! let field = HeatField::new(grid, vec![film], cells).unwrap();
//!
//! // 1 uW of heat in the middle cell.
//! let q = field.point_source(4, 1.0e-6).unwrap();
//! let t = field.steady(&q).unwrap();
//! assert!(t[4] > t[3] && t[3] > 300.0);
//! // All of the heat leaves through the electrodes.
//! let out = field.sink_heat_flow(&t).unwrap();
//! assert!((out - 1.0e-6).abs() < 1e-15);
//! ```

use super::{positive, ThermalError};
use crate::numerics::stencil::{self, Grid, Problem, Settings, StencilError};
use crate::parameter::{unit, Parameter, Source};
use std::f64::consts::PI;
use std::fmt;

/// Why a heat-field quantity could not be computed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum HeatFieldError {
    /// A material parameter or scalar input is invalid.
    Thermal(ThermalError),
    /// The stencil solve refused its input or did not converge.
    Stencil(StencilError),
    /// A [`Cell::Medium`] names a material that does not exist.
    UnknownMaterial {
        /// The cell.
        cell: usize,
        /// The material index it names.
        material: usize,
    },
    /// A sink temperature is not a positive finite number.
    InvalidSinkTemperature {
        /// The cell.
        cell: usize,
    },
    /// A per-cell input does not have one entry per cell.
    LengthMismatch {
        /// Which input.
        name: &'static str,
        /// The number of cells.
        expected: usize,
        /// The slice length.
        found: usize,
    },
    /// A heat source was placed on a sink cell, where it would be lost.
    SourceOnSink {
        /// The cell.
        cell: usize,
    },
    /// A cell set (source channel or monitored region) is empty where at least
    /// one cell is required.
    EmptyCellSet {
        /// Which input.
        name: &'static str,
    },
    /// A cell index in a cell set is outside the grid.
    CellOutOfRange {
        /// Which input.
        name: &'static str,
        /// The offending cell index.
        cell: usize,
        /// The number of cells in the grid.
        cell_count: usize,
    },
    /// A cell index appears more than once in the same source cell set.
    DuplicateCell {
        /// Which input.
        name: &'static str,
        /// The repeated cell index.
        cell: usize,
    },
}

impl fmt::Display for HeatFieldError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Thermal(e) => write!(f, "{e}"),
            Self::Stencil(e) => write!(f, "{e}"),
            Self::UnknownMaterial { cell, material } => {
                write!(
                    f,
                    "cell {cell} names material {material}, which does not exist"
                )
            }
            Self::InvalidSinkTemperature { cell } => {
                write!(
                    f,
                    "sink temperature at cell {cell} must be positive and finite"
                )
            }
            Self::LengthMismatch {
                name,
                expected,
                found,
            } => write!(
                f,
                "{name} has {found} entries, the grid has {expected} cells"
            ),
            Self::SourceOnSink { cell } => write!(f, "heat source on sink cell {cell}"),
            Self::EmptyCellSet { name } => write!(f, "{name} must not be empty"),
            Self::CellOutOfRange {
                name,
                cell,
                cell_count,
            } => write!(
                f,
                "{name} names cell {cell}, outside the grid of {cell_count} cells"
            ),
            Self::DuplicateCell { name, cell } => {
                write!(f, "{name} lists cell {cell} more than once")
            }
        }
    }
}

impl std::error::Error for HeatFieldError {}

impl From<ThermalError> for HeatFieldError {
    fn from(e: ThermalError) -> Self {
        Self::Thermal(e)
    }
}

impl From<StencilError> for HeatFieldError {
    fn from(e: StencilError) -> Self {
        Self::Stencil(e)
    }
}

/// The thermal properties of one material, as [`Parameter`]s.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Material {
    kappa: Parameter,
    heat_capacity: Parameter,
}

impl Material {
    /// A material of conductivity `kappa` (`"W/(m K)"`) and volumetric heat
    /// capacity `rho c` (`"J/(m^3 K)"`). Thin-film values are `assumed`
    /// unless sourced (`docs/design/m5-thermal.md` section 7).
    ///
    /// # Errors
    ///
    /// [`HeatFieldError::Thermal`] with [`ThermalError::WrongUnit`] for
    /// another unit label, or [`ThermalError::NotPositive`] /
    /// [`ThermalError::NotFinite`] for a value that is not positive.
    pub fn new(kappa: Parameter, heat_capacity: Parameter) -> Result<Self, HeatFieldError> {
        positive(
            "kappa",
            kappa
                .expect_unit("kappa", unit::THERMAL_CONDUCTIVITY)
                .map_err(ThermalError::from)?,
        )?;
        positive(
            "rho_c",
            heat_capacity
                .expect_unit("rho_c", unit::VOLUMETRIC_HEAT_CAPACITY)
                .map_err(ThermalError::from)?,
        )?;
        Ok(Self {
            kappa,
            heat_capacity,
        })
    }

    /// The thermal conductivity.
    #[must_use]
    pub const fn kappa(&self) -> Parameter {
        self.kappa
    }

    /// The volumetric heat capacity `rho c`.
    #[must_use]
    pub const fn heat_capacity(&self) -> Parameter {
        self.heat_capacity
    }
}

/// What a cell of the grid is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Cell {
    /// A conducting medium: the index of its [`Material`].
    Medium(usize),
    /// A heat sink held at this temperature (K): an electrode, or a fixed
    /// outer boundary.
    Sink(f64),
}

/// The heat-conduction problem on a grid: materials, sinks and solver
/// settings. Sources and temperatures are passed per call.
#[derive(Debug, Clone, PartialEq)]
pub struct HeatField {
    grid: Grid,
    materials: Vec<Material>,
    cells: Vec<Cell>,
    kappa: Vec<f64>,
    rho_c: Vec<f64>,
    pinned: Vec<Option<f64>>,
    settings: Settings,
}

fn check_len(name: &'static str, expected: usize, found: usize) -> Result<(), HeatFieldError> {
    if expected == found {
        Ok(())
    } else {
        Err(HeatFieldError::LengthMismatch {
            name,
            expected,
            found,
        })
    }
}

impl HeatField {
    /// Builds the problem: one [`Cell`] per grid cell, in the grid's index
    /// order. The steady solve uses [`Settings::default`]. Transient steps
    /// use a relative residual tolerance of `1e-14`.
    ///
    /// # Errors
    ///
    /// [`HeatFieldError::LengthMismatch`] if `cells` does not cover the grid,
    /// [`HeatFieldError::UnknownMaterial`] for a material index out of range,
    /// and [`HeatFieldError::InvalidSinkTemperature`] for a sink temperature
    /// that is not positive and finite.
    pub fn new(
        grid: Grid,
        materials: Vec<Material>,
        cells: Vec<Cell>,
    ) -> Result<Self, HeatFieldError> {
        let n = grid.cell_count();
        check_len("cells", n, cells.len())?;
        let mut kappa = vec![0.0; n];
        let mut rho_c = vec![0.0; n];
        let mut pinned = vec![None; n];
        for (i, cell) in cells.iter().enumerate() {
            match *cell {
                Cell::Medium(m) => {
                    let mat = materials.get(m).ok_or(HeatFieldError::UnknownMaterial {
                        cell: i,
                        material: m,
                    })?;
                    kappa[i] = mat.kappa.value();
                    rho_c[i] = mat.heat_capacity.value();
                }
                Cell::Sink(t) => {
                    if !(t.is_finite() && t > 0.0) {
                        return Err(HeatFieldError::InvalidSinkTemperature { cell: i });
                    }
                    pinned[i] = Some(t);
                }
            }
        }
        Ok(Self {
            grid,
            materials,
            cells,
            kappa,
            rho_c,
            pinned,
            settings: Settings::default(),
        })
    }

    /// The grid.
    #[must_use]
    pub const fn grid(&self) -> &Grid {
        &self.grid
    }

    /// The cells, in grid index order.
    #[must_use]
    pub fn cells(&self) -> &[Cell] {
        &self.cells
    }

    /// The materials.
    #[must_use]
    pub fn materials(&self) -> &[Material] {
        &self.materials
    }

    /// The source of every material parameter, conductivity then heat
    /// capacity for each material in order. For provenance reports.
    #[must_use]
    pub fn sources(&self) -> Vec<Source> {
        self.materials
            .iter()
            .flat_map(|m| [m.kappa.source(), m.heat_capacity.source()])
            .collect()
    }

    /// A power density (W/m^3) with `power` (W) in cell `cell` and zero
    /// elsewhere: `power / h^3` in that cell.
    ///
    /// # Errors
    ///
    /// [`HeatFieldError::Thermal`] if `power` is negative or not finite,
    /// [`HeatFieldError::LengthMismatch`] if `cell` is outside the grid, and
    /// [`HeatFieldError::SourceOnSink`] if it is a sink.
    pub fn point_source(&self, cell: usize, power: f64) -> Result<Vec<f64>, HeatFieldError> {
        super::non_negative("power", power)?;
        let n = self.grid.cell_count();
        if cell >= n {
            return Err(HeatFieldError::LengthMismatch {
                name: "cell",
                expected: n,
                found: cell,
            });
        }
        if self.pinned[cell].is_some() {
            return Err(HeatFieldError::SourceOnSink { cell });
        }
        let h = self.grid.spacing();
        let mut q = vec![0.0; n];
        q[cell] = power / (h * h * h);
        Ok(q)
    }

    fn check_source(&self, power_density: &[f64]) -> Result<(), HeatFieldError> {
        check_len("power_density", self.grid.cell_count(), power_density.len())?;
        for (i, &q) in power_density.iter().enumerate() {
            if !q.is_finite() {
                return Err(StencilError::NotFinite {
                    name: "power_density",
                    cell: i,
                }
                .into());
            }
            if q != 0.0 && self.pinned[i].is_some() {
                return Err(HeatFieldError::SourceOnSink { cell: i });
            }
        }
        Ok(())
    }

    /// The steady temperature (K) of every cell for a power density `q`
    /// (W/m^3) per cell: `-div(kappa grad T) = q` with the sinks held.
    ///
    /// # Errors
    ///
    /// [`HeatFieldError::LengthMismatch`] or [`HeatFieldError::SourceOnSink`]
    /// for a bad `q`; [`HeatFieldError::Stencil`] if the grid has no sink
    /// ([`StencilError::Singular`]: the steady problem has no unique
    /// solution) or the solve does not converge.
    pub fn steady(&self, power_density: &[f64]) -> Result<Vec<f64>, HeatFieldError> {
        self.check_source(power_density)?;
        let problem = Problem {
            coefficient: &self.kappa,
            shift: None,
            source: power_density,
            pinned: &self.pinned,
        };
        Ok(stencil::solve(&self.grid, &problem, None, self.settings)?.values)
    }

    /// One backward-Euler step of length `dt` (s) from `temperature` (K per
    /// cell) under the power density `q` (W/m^3), held over the step.
    ///
    /// Solved in incremental form for `delta = T_new - T_ref` (`T_ref` equals
    /// `temperature` on medium cells and the sink temperature on sink cells,
    /// with `delta = 0` pinned on sinks), which is algebraically identical to
    /// the direct backward-Euler equation while keeping the conjugate-gradient
    /// stopping norm proportional to the step's heat balance rather than the
    /// absolute temperature baseline. Sink cells keep their temperature
    /// whatever `temperature` holds there.
    ///
    /// # Errors
    ///
    /// [`HeatFieldError::Thermal`] if `dt` is not positive and finite or a
    /// term overflows; [`HeatFieldError::LengthMismatch`] or
    /// [`HeatFieldError::SourceOnSink`] for a bad input;
    /// [`HeatFieldError::Stencil`] if a temperature is not finite or the solve
    /// does not converge.
    pub fn step(
        &self,
        temperature: &[f64],
        power_density: &[f64],
        dt: f64,
    ) -> Result<Vec<f64>, HeatFieldError> {
        positive("dt", dt)?;
        self.check_source(power_density)?;
        let mut temperature = self.normalized_temperature(temperature)?;
        let delta =
            self.step_increment(power_density, dt, |i, j| temperature[i] - temperature[j])?;
        for (t, change) in temperature.iter_mut().zip(delta) {
            *t = super::result("temperature", *t + change)?;
        }
        Ok(temperature)
    }

    fn normalized_temperature(&self, temperature: &[f64]) -> Result<Vec<f64>, HeatFieldError> {
        let n = self.grid.cell_count();
        check_len("temperature", n, temperature.len())?;
        let mut normalized = temperature.to_vec();
        for (i, t) in normalized.iter_mut().enumerate() {
            if let Some(t_sink) = self.pinned[i] {
                *t = t_sink;
            } else if !t.is_finite() {
                return Err(StencilError::NotFinite {
                    name: "temperature",
                    cell: i,
                }
                .into());
            }
        }
        Ok(normalized)
    }

    // Backward Euler needs only face temperature differences to find the
    // increment. The caller supplies those differences in its working precision.
    fn step_increment(
        &self,
        power_density: &[f64],
        dt: f64,
        difference: impl Fn(usize, usize) -> f64,
    ) -> Result<Vec<f64>, HeatFieldError> {
        let n = self.grid.cell_count();
        let mut pinned_zero = vec![None; n];
        let mut shift = vec![0.0; n];
        let h = self.grid.spacing();
        let inv_h2 = 1.0 / (h * h);
        let mut source = vec![0.0; n];
        for i in 0..n {
            if self.pinned[i].is_some() {
                pinned_zero[i] = Some(0.0);
                continue;
            }
            let m = self.rho_c[i] / dt;
            if !m.is_finite() {
                return Err(ThermalError::Overflow("rho_c / dt").into());
            }
            shift[i] = m;
            let ci = self.kappa[i];
            let mut div_flux = 0.0;
            for j in self.grid.neighbours(i) {
                let cij = if self.pinned[j].is_some() {
                    ci
                } else {
                    let cj = self.kappa[j];
                    2.0 * ci * cj / (ci + cj)
                };
                div_flux += (cij * inv_h2) * difference(i, j);
            }
            source[i] = power_density[i] - div_flux;
        }

        let problem = Problem {
            coefficient: &self.kappa,
            shift: Some(&shift),
            source: &source,
            pinned: &pinned_zero,
        };
        // With a warm initial field, the diffusion term can dominate the
        // Joule source. Resolve the increment tightly enough to measure the
        // smaller deposited energy against the storage and sink terms.
        let settings = Settings {
            tolerance: 1e-14,
            ..self.settings
        };
        Ok(stencil::solve(&self.grid, &problem, None, settings)?.values)
    }

    /// The heat flow (W) from the medium into all sink cells for a
    /// temperature field, summed over every medium-to-sink face in cell
    /// order. Each face conducts `kappa h (T_medium - T_sink)`, the same
    /// face conductance the solve uses. In a steady state it equals the
    /// total power of the source.
    ///
    /// # Errors
    ///
    /// [`HeatFieldError::LengthMismatch`] if `temperature` does not cover
    /// the grid.
    pub fn sink_heat_flow(&self, temperature: &[f64]) -> Result<f64, HeatFieldError> {
        check_len("temperature", self.grid.cell_count(), temperature.len())?;
        Ok(self.sink_flow_from(|i, sink| temperature[i] - sink))
    }

    fn sink_flow_from(&self, difference: impl Fn(usize, f64) -> f64) -> f64 {
        let h = self.grid.spacing();
        let mut total = 0.0;
        for i in 0..self.grid.cell_count() {
            if self.pinned[i].is_some() {
                continue;
            }
            for j in self.grid.neighbours(i) {
                if let Some(t_sink) = self.pinned[j] {
                    total += self.kappa[i] * h * difference(i, t_sink);
                }
            }
        }
        total
    }

    /// Change in thermal energy stored in the medium (J) between `initial` and
    /// `final_temperature`: `sum_{i in medium} rho_i c_i h^3 (T_final[i] -
    /// T_initial[i])`, summed in cell-index order.
    ///
    /// Sink cells are held at fixed temperature and contribute zero to the
    /// medium's stored energy regardless of what the slices hold there.
    ///
    /// # Errors
    ///
    /// [`HeatFieldError::LengthMismatch`] if either slice does not cover the
    /// grid; [`HeatFieldError::Stencil`] with [`StencilError::NotFinite`] if a
    /// medium cell carries a non-finite temperature; [`HeatFieldError::Thermal`]
    /// with [`ThermalError::Overflow`] if the sum overflows.
    pub fn stored_energy_change(
        &self,
        initial: &[f64],
        final_temperature: &[f64],
    ) -> Result<f64, HeatFieldError> {
        let n = self.grid.cell_count();
        check_len("initial", n, initial.len())?;
        check_len("final_temperature", n, final_temperature.len())?;
        let h = self.grid.spacing();
        let vol = h * h * h;
        let mut total = EnergySum::default();
        for i in 0..n {
            if self.pinned[i].is_some() {
                continue;
            }
            let t0 = initial[i];
            if !t0.is_finite() {
                return Err(StencilError::NotFinite {
                    name: "initial",
                    cell: i,
                }
                .into());
            }
            let t1 = final_temperature[i];
            if !t1.is_finite() {
                return Err(StencilError::NotFinite {
                    name: "final_temperature",
                    cell: i,
                }
                .into());
            }
            total.add(self.rho_c[i] * vol * (t1 - t0));
        }
        Ok(super::result("stored_energy_change", total.value())?)
    }
}

/// Neumaier's compensated running sum (Neumaier 1974 **\[paper\]**, "Rundungsfehleranalyse
/// einiger Verfahren zur Summation endlicher Summen", ZAMM 54). Stored and
/// conducted energy nearly cancel as a film cools, so a plain sum would leave
/// a relative balance error well above the rounding of each term.
#[derive(Debug, Clone, Copy, Default)]
struct EnergySum {
    sum: f64,
    comp: f64,
}

impl EnergySum {
    fn add(&mut self, x: f64) {
        let t = self.sum + x;
        self.comp += if self.sum.abs() >= x.abs() {
            (self.sum - t) + x
        } else {
            (x - t) + self.sum
        };
        self.sum = t;
    }

    fn value(self) -> f64 {
        self.sum + self.comp
    }
}

/// Closed thermal energy balance of a transient [`HeatField`] run, in joules.
///
/// One backward-Euler finite-volume step satisfies the discrete conservation
/// law `sum_i q_i h^3 dt = sum_i rho_i c_i h^3 (T_i^{k+1} - T_i^k) + dt *
/// Phi_sink(T^{k+1})` (S. V. Patankar, *Numerical Heat Transfer and Fluid
/// Flow* (Hemisphere, 1980), chapter 4 **\[textbook\]**), because interior
/// face fluxes cancel identically across every medium-medium face. Summing
/// over all accepted steps telescopes the storage term to
/// `stored_energy_change` and yields `deposited = stored_energy_change +
/// sink_energy` up to the linear solver tolerance.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThermalBalance {
    /// Total energy deposited into the medium across all accepted steps, J.
    pub deposited: f64,
    /// Net change in thermal energy stored in the medium,
    /// `sum_{i in medium} rho_i c_i h^3 (T_i(end) - T_i(0))`, J.
    pub stored_energy_change: f64,
    /// Cumulative heat conducted into all fixed-temperature sink cells,
    /// `sum_k dt_k * HeatField::sink_heat_flow(&T_{k+1})`, J.
    pub sink_energy: f64,
}

impl ThermalBalance {
    /// `deposited - (stored_energy_change + sink_energy)`, J: zero in exact
    /// arithmetic.
    #[must_use]
    pub fn residual(&self) -> f64 {
        self.deposited - (self.stored_energy_change + self.sink_energy)
    }
}

fn fill_power_density(
    field: &HeatField,
    channels: &[Vec<usize>],
    channel_powers: &[f64],
    out: &mut [f64],
) -> Result<(), HeatFieldError> {
    check_len("channel_powers", channels.len(), channel_powers.len())?;
    for &p in channel_powers {
        super::non_negative("power", p)?;
    }
    for cells in channels {
        for &c in cells {
            out[c] = 0.0;
        }
    }
    let h = field.grid.spacing();
    let vol = h * h * h;
    for (cells, &p) in channels.iter().zip(channel_powers) {
        if p == 0.0 {
            continue;
        }
        if cells.is_empty() {
            return Err(HeatFieldError::EmptyCellSet {
                name: "source_cells",
            });
        }
        #[allow(clippy::cast_precision_loss)]
        let density = super::result("power_density", p / (cells.len() as f64 * vol))?;
        for &c in cells {
            out[c] = super::result("power_density", out[c] + density)?;
        }
    }
    Ok(())
}

/// Multi-channel transient thermal stepper on a [`HeatField`] with per-region
/// peak tracking and closed thermal energy accounting.
///
/// Each source channel maps a scalar power `P` (W) (or energy increment `dE`
/// (J) over `dt`, power `dE / dt`) uniformly over its `K` validated medium
/// cells by adding `P / (K h^3)` (W/m^3) to each cell's volumetric source
/// density, so summing `q_i h^3 dt` over those cells recovers `dE`. Distinct
/// channels may overlap (their densities sum); a single channel may not list
/// the same cell twice, name a cell outside the grid, or target a
/// [`Cell::Sink`].
///
/// Uses the backward-Euler update of [`HeatField::step`], retaining the rounding
/// remainder of each cell temperature across steps. Both the stored energy and
/// the end-of-step sink flux include this remainder. Region peaks include the
/// initial field and every accepted step. On error, the transient state is
/// left unchanged.
#[derive(Debug, Clone)]
pub struct ThermalTransient<'a> {
    field: &'a HeatField,
    initial: Vec<f64>,
    initial_remainder: Option<&'a [f64]>,
    temperature: Vec<f64>,
    // Low part of the temperature in kelvin. It is zero on fixed sinks.
    remainder: Vec<f64>,
    channels: Vec<Vec<usize>>,
    regions: Vec<Vec<usize>>,
    region_peaks: Vec<f64>,
    channel_energies: Vec<f64>,
    sink_energy: EnergySum,
    power_density_buf: Vec<f64>,
    powers_buf: Vec<f64>,
    energies_buf: Vec<f64>,
}

impl<'a> ThermalTransient<'a> {
    /// Creates a transient stepper on `field` from `initial` (K per cell),
    /// with validated source `channels` and monitored `regions`.
    ///
    /// Sink cells in `initial` are normalized to their [`Cell::Sink`]
    /// temperatures before recording initial region peaks. An empty channel is
    /// allowed at construction and refused if nonzero power or energy is later
    /// applied to it; every monitored region must be non-empty.
    ///
    /// # Errors
    ///
    /// [`HeatFieldError::LengthMismatch`] if `initial` does not cover the
    /// grid; [`HeatFieldError::Stencil`] with [`StencilError::NotFinite`] if a
    /// medium cell in `initial` is not finite; [`HeatFieldError::EmptyCellSet`]
    /// if a monitored region is empty; [`HeatFieldError::CellOutOfRange`] if
    /// any channel or region names a cell outside the grid;
    /// [`HeatFieldError::SourceOnSink`] if a source channel targets a sink
    /// cell; [`HeatFieldError::DuplicateCell`] if a cell repeats within one
    /// source channel.
    pub fn new(
        field: &'a HeatField,
        initial: &[f64],
        channels: &[&[usize]],
        regions: &[&[usize]],
    ) -> Result<Self, HeatFieldError> {
        Self::with_initial_remainder(field, initial, None, channels, regions)
    }

    pub(crate) fn with_initial_remainder(
        field: &'a HeatField,
        initial: &[f64],
        initial_remainder: Option<&'a [f64]>,
        channels: &[&[usize]],
        regions: &[&[usize]],
    ) -> Result<Self, HeatFieldError> {
        let n = field.grid.cell_count();
        let t0 = field.normalized_temperature(initial)?;
        let mut remainder = vec![0.0; n];
        if let Some(low) = initial_remainder {
            check_len("temperature_remainder", n, low.len())?;
            for (i, value) in remainder.iter_mut().enumerate() {
                if field.pinned[i].is_none() {
                    *value = low[i];
                }
            }
        }

        let mut seen = vec![false; n];
        let mut validated_channels = Vec::with_capacity(channels.len());
        for &ch in channels {
            for &cell in ch {
                if cell >= n {
                    return Err(HeatFieldError::CellOutOfRange {
                        name: "source_cells",
                        cell,
                        cell_count: n,
                    });
                }
                if field.pinned[cell].is_some() {
                    return Err(HeatFieldError::SourceOnSink { cell });
                }
                if seen[cell] {
                    return Err(HeatFieldError::DuplicateCell {
                        name: "source_cells",
                        cell,
                    });
                }
                seen[cell] = true;
            }
            for &cell in ch {
                seen[cell] = false;
            }
            validated_channels.push(ch.to_vec());
        }

        let mut validated_regions = Vec::with_capacity(regions.len());
        let mut region_peaks = Vec::with_capacity(regions.len());
        for &reg in regions {
            if reg.is_empty() {
                return Err(HeatFieldError::EmptyCellSet { name: "region" });
            }
            let mut peak = f64::NEG_INFINITY;
            for &cell in reg {
                if cell >= n {
                    return Err(HeatFieldError::CellOutOfRange {
                        name: "region",
                        cell,
                        cell_count: n,
                    });
                }
                peak = peak.max(t0[cell]);
            }
            validated_regions.push(reg.to_vec());
            region_peaks.push(peak);
        }

        let n_ch = validated_channels.len();
        Ok(Self {
            field,
            temperature: t0.clone(),
            initial: t0,
            initial_remainder,
            remainder,
            channels: validated_channels,
            regions: validated_regions,
            region_peaks,
            channel_energies: vec![0.0; n_ch],
            sink_energy: EnergySum::default(),
            power_density_buf: vec![0.0; n],
            powers_buf: vec![0.0; n_ch],
            energies_buf: vec![0.0; n_ch],
        })
    }

    /// Volumetric power density (W/m^3) obtained by mapping `channel_powers`
    /// (W) uniformly over each channel's cells using the same mapping as
    /// [`Self::step_powers`] and [`Self::step_energies`].
    ///
    /// Pass the returned slice to [`HeatField::steady`] to evaluate the
    /// sustained constant-power steady limit of the same source geometry.
    ///
    /// # Errors
    ///
    /// [`HeatFieldError::LengthMismatch`] if `channel_powers` does not match
    /// the channel count; [`HeatFieldError::Thermal`] if a power is negative,
    /// not finite, or the density overflows; [`HeatFieldError::EmptyCellSet`]
    /// if a positive power is applied to an empty channel.
    pub fn power_density(&self, channel_powers: &[f64]) -> Result<Vec<f64>, HeatFieldError> {
        let mut q = vec![0.0; self.field.grid.cell_count()];
        fill_power_density(self.field, &self.channels, channel_powers, &mut q)?;
        Ok(q)
    }

    fn advance_buffered(&mut self, dt: f64) -> Result<(), HeatFieldError> {
        fill_power_density(
            self.field,
            &self.channels,
            &self.powers_buf,
            &mut self.power_density_buf,
        )?;
        let mut next = self
            .field
            .step_increment(&self.power_density_buf, dt, |i, j| {
                (self.temperature[i] - self.temperature[j])
                    + (self.remainder[i] - self.remainder[j])
            })?;
        let mut remainder = Vec::with_capacity(next.len());
        for (i, value) in next.iter_mut().enumerate() {
            let t = self.temperature[i];
            let change = *value + self.remainder[i];
            *value = super::result("temperature", t + change)?;
            // Recover the rounding error of t + change by subtracting the
            // larger addend first (FastTwoSum).
            remainder.push(if t.abs() >= change.abs() {
                (t - *value) + change
            } else {
                (change - *value) + t
            });
        }
        let phi_sink = self
            .field
            .sink_flow_from(|i, sink| (next[i] - sink) + remainder[i]);
        let mut next_sink_energy = self.sink_energy;
        next_sink_energy.add(phi_sink * dt);
        super::result("sink_energy", next_sink_energy.value())?;
        for (acc, &de) in self.channel_energies.iter().zip(&self.energies_buf) {
            super::result("energy", *acc + de)?;
        }
        self.temperature = next;
        self.remainder = remainder;
        self.sink_energy = next_sink_energy;
        for (acc, &de) in self.channel_energies.iter_mut().zip(&self.energies_buf) {
            *acc += de;
        }
        for (peak, region) in self.region_peaks.iter_mut().zip(&self.regions) {
            for &cell in region {
                *peak = peak.max(self.temperature[cell]);
            }
        }
        Ok(())
    }

    /// Advances by one backward-Euler step of length `dt` (s) under per-channel
    /// powers `channel_powers` (W), held constant over the interval.
    ///
    /// On error, the transient state is left unchanged.
    ///
    /// # Errors
    ///
    /// [`HeatFieldError::Thermal`] if `dt` is not positive and finite, any
    /// power is negative or not finite, or an energy/density overflows;
    /// [`HeatFieldError::LengthMismatch`] if `channel_powers` does not match
    /// the channel count; [`HeatFieldError::EmptyCellSet`] if a positive power
    /// is applied to an empty channel; [`HeatFieldError::Stencil`] if the
    /// linear solve fails.
    pub fn step_powers(&mut self, dt: f64, channel_powers: &[f64]) -> Result<(), HeatFieldError> {
        positive("dt", dt)?;
        check_len("channel_powers", self.channels.len(), channel_powers.len())?;
        for (i, &p) in channel_powers.iter().enumerate() {
            super::non_negative("power", p)?;
            self.powers_buf[i] = p;
            self.energies_buf[i] = super::result("energy", p * dt)?;
        }
        self.advance_buffered(dt)
    }

    /// Advances by one backward-Euler step of length `dt` (s) depositing
    /// `channel_energies` (J) over the interval (average power `dE / dt` per
    /// channel).
    ///
    /// On error, the transient state is left unchanged.
    ///
    /// # Errors
    ///
    /// [`HeatFieldError::Thermal`] if `dt` is not positive and finite, any
    /// energy increment is negative or not finite, or `dE / dt` / density
    /// overflows; [`HeatFieldError::LengthMismatch`] if `channel_energies`
    /// does not match the channel count; [`HeatFieldError::EmptyCellSet`] if a
    /// positive energy is applied to an empty channel;
    /// [`HeatFieldError::Stencil`] if the linear solve fails.
    pub fn step_energies(
        &mut self,
        dt: f64,
        channel_energies: &[f64],
    ) -> Result<(), HeatFieldError> {
        positive("dt", dt)?;
        check_len(
            "channel_energies",
            self.channels.len(),
            channel_energies.len(),
        )?;
        for (i, &de) in channel_energies.iter().enumerate() {
            super::non_negative("energy", de)?;
            self.powers_buf[i] = super::result("power", de / dt)?;
            self.energies_buf[i] = de;
        }
        self.advance_buffered(dt)
    }

    /// Current temperature field, K per cell.
    #[must_use]
    pub fn temperature(&self) -> &[f64] {
        &self.temperature
    }

    pub(crate) fn into_temperature_parts(self) -> (Vec<f64>, Vec<f64>) {
        (self.temperature, self.remainder)
    }

    /// Maximum cell temperature reached in each monitored region across the
    /// initial field and every accepted step, K.
    #[must_use]
    pub fn region_peaks(&self) -> &[f64] {
        &self.region_peaks
    }

    /// Cumulative deposited energy per source channel, J.
    #[must_use]
    pub fn channel_energies(&self) -> &[f64] {
        &self.channel_energies
    }

    /// Closed thermal energy balance across all accepted steps. Stored energy
    /// includes temperature changes below the precision of the kelvin output.
    #[must_use]
    pub fn balance(&self) -> ThermalBalance {
        let h = self.field.grid.spacing();
        let vol = h * h * h;
        let mut stored = EnergySum::default();
        for i in 0..self.field.grid.cell_count() {
            if self.field.pinned[i].is_none() {
                let low_change = self.remainder[i] - self.initial_remainder.map_or(0.0, |r| r[i]);
                let change = (self.temperature[i] - self.initial[i]) + low_change;
                stored.add(self.field.rho_c[i] * vol * change);
            }
        }
        let deposited = self.channel_energies.iter().copied().sum();
        ThermalBalance {
            deposited,
            stored_energy_change: stored.value(),
            sink_energy: self.sink_energy.value(),
        }
    }
}

/// Thermal diffusivity `D = kappa / (rho c)`, m^2/s (Carslaw and Jaeger
/// 1959 **\[textbook\]**): dividing the heat equation by `rho c` leaves
/// `dT/dt = D laplacian(T)` in a uniform medium.
///
/// # Errors
///
/// [`ThermalError::NotPositive`] or [`ThermalError::NotFinite`] for an input
/// that is not a positive finite number; [`ThermalError::Overflow`] if the
/// result overflows.
pub fn diffusivity(kappa: f64, rho_c: f64) -> Result<f64, ThermalError> {
    positive("kappa", kappa)?;
    positive("rho_c", rho_c)?;
    super::result("D", kappa / rho_c)
}

/// The characteristic thermal time `L^2 / D` (s) of a length `L` (m)
/// (Carslaw and Jaeger 1959 **\[textbook\]**). For a slab of thickness `L`
/// between two faces held at a fixed temperature, the slowest Fourier mode
/// `sin(pi z / L)` decays as `exp(-pi^2 D t / L^2)` (Carslaw and Jaeger 1959;
/// substituting `T - T0 = A(t) sin(pi z / L)` into `dT/dt = D d^2T/dz^2` gives
/// `dA/dt = -(pi^2 D / L^2) A`), so its time constant is this time divided by
/// `pi^2`.
///
/// # Errors
///
/// As [`diffusivity`], and for a length that is not positive and finite.
pub fn diffusion_time(length: f64, kappa: f64, rho_c: f64) -> Result<f64, ThermalError> {
    positive("L", length)?;
    let d = diffusivity(kappa, rho_c)?;
    super::result("L^2 / D", length * length / d)
}

/// Steady temperature rise (K) at distance `r` (m) from a point source of
/// power `power` (W) in an infinite medium of conductivity `kappa`:
/// `T - T0 = P / (4 pi kappa r)` (Carslaw and Jaeger 1959 **\[textbook\]**). Derivation: the heat `P` crosses every sphere of
/// radius `r`, so `P = -4 pi r^2 kappa dT/dr`; integrating from `r` to
/// infinity, where `T = T0`, gives the result.
///
/// # Errors
///
/// [`ThermalError::NotPositive`] / [`ThermalError::NotFinite`] for `kappa`
/// or `r`, [`ThermalError::Negative`] for a negative power, and
/// [`ThermalError::Overflow`] if the result overflows.
pub fn point_source_rise(power: f64, kappa: f64, r: f64) -> Result<f64, ThermalError> {
    super::non_negative("power", power)?;
    positive("kappa", kappa)?;
    positive("r", r)?;
    super::result("T - T0", power / (4.0 * PI * kappa * r))
}

#[cfg(test)]
mod tests {
    use super::super::film_resistance;
    use super::*;
    use crate::parameter::UnitMismatch;
    use crate::testing::{assert_f64_bits_identical_across_threads, rel_err_ref as rel};

    /// Citation key of Palumbo, Lombardo and Eizenberg 2014, as in
    /// `docs/data-provenance.md`.
    const PALUMBO_2014: &str = "doi:10.1063/1.4882116";

    // Palumbo et al. 2014, Table I. Not known to be thin-film values; test
    // inputs only (the same rows as the parent module's tests).
    const KAPPA_AL2O3: Parameter = Parameter::new(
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

    // Illustrative, unsourced.
    const VOLUMETRIC_HEAT_CAPACITY_ASSUMED: Parameter =
        Parameter::assumed(2.0e6, unit::VOLUMETRIC_HEAT_CAPACITY);

    /// Every test parameter with the name of its row in
    /// `docs/data-provenance.md`.
    const ALL: [(&str, Parameter); 4] = [
        ("`KAPPA_AL2O3`", KAPPA_AL2O3),
        ("`KAPPA_HFO2`", KAPPA_HFO2),
        ("`KAPPA_SIO2`", KAPPA_SIO2),
        (
            "`VOLUMETRIC_HEAT_CAPACITY_ASSUMED`",
            VOLUMETRIC_HEAT_CAPACITY_ASSUMED,
        ),
    ];

    /// Illustrative geometry and source (provenance row "Example grids and
    /// heat sources of the heat-field tests").
    const H: f64 = 0.5e-9;
    const T0: f64 = 300.0;

    fn material(kappa: Parameter) -> Material {
        Material::new(kappa, VOLUMETRIC_HEAT_CAPACITY_ASSUMED).unwrap()
    }

    /// A column of `n` cells with a sink at each end.
    fn column(n: usize, cells_of: impl Fn(usize) -> Cell, materials: Vec<Material>) -> HeatField {
        let grid = Grid::new(1, 1, n, H).unwrap();
        HeatField::new(grid, materials, (0..n).map(cells_of).collect()).unwrap()
    }

    fn slab(n: usize) -> HeatField {
        column(
            n,
            |k| {
                if k == 0 || k == n - 1 {
                    Cell::Sink(T0)
                } else {
                    Cell::Medium(0)
                }
            },
            vec![material(KAPPA_SIO2)],
        )
    }

    /// A cube of `n^3` cells (n odd) whose outer layer is pinned to
    /// `boundary(r)` with `r` the distance from the centre cell.
    fn cube(n: usize, kappa: Parameter, boundary: impl Fn(f64) -> f64) -> HeatField {
        let grid = Grid::new(n, n, n, H).unwrap();
        let c = n / 2;
        let cells = (0..grid.cell_count())
            .map(|i| {
                let (x, y, z) = grid.coords(i);
                if [x, y, z].iter().any(|&v| v == 0 || v == n - 1) {
                    let d = |v: usize| (v as f64 - c as f64) * H;
                    Cell::Sink(boundary(d(x).hypot(d(y)).hypot(d(z))))
                } else {
                    Cell::Medium(0)
                }
            })
            .collect();
        HeatField::new(grid, vec![material(kappa)], cells).unwrap()
    }

    /// Point source of `P` in the centre of an `n^3` cube whose outer layer
    /// holds the infinite-medium solution; the relative error of the rise at
    /// `k` cells from the source along `x`.
    fn point_source_error(n: usize, k: usize) -> f64 {
        let p = 1.0e-6;
        let kappa = KAPPA_SIO2.value();
        let field = cube(n, KAPPA_SIO2, |r| {
            T0 + point_source_rise(p, kappa, r).unwrap()
        });
        let c = n / 2;
        let g = field.grid();
        let q = field.point_source(g.index(c, c, c).unwrap(), p).unwrap();
        let t = field.steady(&q).unwrap();
        let want = point_source_rise(p, kappa, k as f64 * H).unwrap();
        rel(t[g.index(c + k, c, c).unwrap()] - T0, want)
    }

    /// Steady point source: matches `P / (4 pi kappa r)` away from the
    /// source cell, and the error falls under refinement at a fixed physical
    /// distance (k = n / 4 cells).
    #[test]
    fn point_source_matches_the_analytic_profile_and_converges() {
        let coarse = point_source_error(17, 4);
        let fine = point_source_error(33, 8);
        assert!(fine < 5e-3, "relative error {fine}");
        assert!(fine < coarse / 3.0, "coarse {coarse}, fine {fine}");
    }

    /// Steady line source (a filament through a film of thickness `h`, with
    /// adiabatic top and bottom): the rise at radius `r` is
    /// `P R_film(kappa, h, r, b)` of the lumped model, with the outer layer
    /// held at the analytic value for an outer radius `b`.
    fn line_source_error(n: usize, k: usize) -> f64 {
        let p = 1.0e-6;
        let kappa = KAPPA_HFO2.value();
        let b = n as f64 * H;
        let rise = |r: f64| p * film_resistance(kappa, H, r, b).unwrap();
        let grid = Grid::new(n, n, 1, H).unwrap();
        let c = n / 2;
        let cells = (0..grid.cell_count())
            .map(|i| {
                let (x, y, _) = grid.coords(i);
                if [x, y].iter().any(|&v| v == 0 || v == n - 1) {
                    let d = |v: usize| (v as f64 - c as f64) * H;
                    Cell::Sink(T0 + rise(d(x).hypot(d(y))))
                } else {
                    Cell::Medium(0)
                }
            })
            .collect();
        let field = HeatField::new(grid, vec![material(KAPPA_HFO2)], cells).unwrap();
        let q = field.point_source(grid.index(c, c, 0).unwrap(), p).unwrap();
        let t = field.steady(&q).unwrap();
        let on_axis = rel(t[grid.index(c + k, c, 0).unwrap()] - T0, rise(k as f64 * H));
        let diag = rel(
            t[grid.index(c + k, c + k, 0).unwrap()] - T0,
            rise(k as f64 * H * 2f64.sqrt()),
        );
        on_axis.max(diag)
    }

    #[test]
    fn line_source_matches_the_film_path_and_converges() {
        let coarse = line_source_error(33, 4);
        let fine = line_source_error(65, 8);
        assert!(fine < 5e-3, "relative error {fine}");
        assert!(fine < coarse / 2.0, "coarse {coarse}, fine {fine}");
    }

    /// Uniform source between two sinks: `T = T0 + q z (L - z) / (2 kappa)`,
    /// with `z` from the first sink centre and `L` the sink-centre distance.
    /// The three-point stencil is exact for a parabola.
    #[test]
    fn slab_between_two_sinks_is_parabolic() {
        let n = 21;
        let field = slab(n);
        let q_value = 1.0e18;
        let q: Vec<f64> = (0..n)
            .map(|k| if k == 0 || k == n - 1 { 0.0 } else { q_value })
            .collect();
        let t = field.steady(&q).unwrap();
        let l = (n - 1) as f64 * H;
        let kappa = KAPPA_SIO2.value();
        for (k, tk) in t.iter().enumerate() {
            let z = k as f64 * H;
            let want = T0 + q_value * z * (l - z) / (2.0 * kappa);
            assert!((tk - want).abs() <= 1e-9 * (want - T0).max(1.0), "{k}");
        }
        let total = q_value * (n - 2) as f64 * H * H * H;
        assert!(rel(field.sink_heat_flow(&t).unwrap(), total) < 1e-9);
    }

    /// Two layers with a 27:1 conductivity ratio between sinks at different
    /// temperatures: the profile is the exact series-resistance one and the
    /// flux is the same through every face, including the interface.
    #[test]
    fn interface_keeps_the_heat_flux_continuous() {
        let (n1, n2) = (6, 9);
        let n = n1 + n2 + 2;
        let (t1, t2) = (400.0, 300.0);
        let field = column(
            n,
            |k| match k {
                0 => Cell::Sink(t1),
                k if k == n - 1 => Cell::Sink(t2),
                k if k <= n1 => Cell::Medium(0),
                _ => Cell::Medium(1),
            },
            vec![material(KAPPA_HFO2), material(KAPPA_AL2O3)],
        );
        let t = field.steady(&vec![0.0; n]).unwrap();
        let (k1, k2) = (KAPPA_HFO2.value(), KAPPA_AL2O3.value());
        // Material 1 runs from the first sink centre to the interface face.
        let l1 = (n1 as f64 + 0.5) * H;
        let l2 = (n2 as f64 + 0.5) * H;
        let flux = (t1 - t2) / (l1 / k1 + l2 / k2);
        for (k, tk) in t.iter().enumerate() {
            let z = k as f64 * H;
            let want = if z < l1 {
                t1 - flux * z / k1
            } else {
                t1 - flux * l1 / k1 - flux * (z - l1) / k2
            };
            assert!((tk - want).abs() < 1e-9, "cell {k}: {tk} vs {want}");
        }
        let kappa_face = |k: usize| {
            let (a, b) = (field.kappa[k], field.kappa[k + 1]);
            match (k, k + 1) {
                (0, _) => b,
                (_, j) if j == n - 1 => a,
                _ => 2.0 * a * b / (a + b),
            }
        };
        for k in 0..n - 1 {
            let f = -kappa_face(k) * (t[k + 1] - t[k]) / H;
            assert!(rel(f, flux) < 1e-9, "face {k}: {f} vs {flux}");
        }
    }

    /// A source in a cell next to an electrode: all of the heat reaches the
    /// sinks, nothing is below the sink temperature, and the source cell is
    /// the hottest.
    #[test]
    fn source_next_to_a_sink_conserves_heat() {
        let (nx, nz) = (7, 6);
        let grid = Grid::new(nx, nx, nz, H).unwrap();
        let cells = (0..grid.cell_count())
            .map(|i| {
                let (_, _, z) = grid.coords(i);
                if z == 0 || z == nz - 1 {
                    Cell::Sink(T0)
                } else {
                    Cell::Medium(0)
                }
            })
            .collect();
        let field = HeatField::new(grid, vec![material(KAPPA_SIO2)], cells).unwrap();
        let src = grid.index(3, 3, nz - 2).unwrap();
        let p = 1.0e-6;
        let t = field.steady(&field.point_source(src, p).unwrap()).unwrap();
        assert!(rel(field.sink_heat_flow(&t).unwrap(), p) < 1e-9);
        assert!(t.iter().all(|&x| x >= T0 - 1e-9));
        let hottest = (0..t.len()).max_by(|&a, &b| t[a].total_cmp(&t[b])).unwrap();
        assert_eq!(hottest, src);
    }

    #[test]
    fn zero_source_leaves_the_ambient_temperature() {
        let field = cube(7, KAPPA_SIO2, |_| T0);
        let t = field.steady(&vec![0.0; 343]).unwrap();
        assert!(t.iter().all(|&x| (x - T0).abs() < 1e-9));
        let t = field.step(&vec![T0; 343], &vec![0.0; 343], 1e-12).unwrap();
        assert!(t.iter().all(|&x| (x - T0).abs() < 1e-9));
    }

    /// Transient: the slowest mode `sin(pi z / L)` of a slab between two
    /// sinks decays as `exp(-pi^2 D t / L^2)` (see [`diffusion_time`]), so the measured decay time times `pi^2` is `L^2 / D`.
    #[test]
    fn slab_mode_decays_on_the_diffusion_time() {
        let n = 65;
        let field = slab(n);
        let l = (n - 1) as f64 * H;
        let (kappa, rho_c) = (KAPPA_SIO2.value(), VOLUMETRIC_HEAT_CAPACITY_ASSUMED.value());
        let t_diff = diffusion_time(l, kappa, rho_c).unwrap();
        let tau = t_diff / (PI * PI);
        let amplitude = 10.0;
        let mut t: Vec<f64> = (0..n)
            .map(|k| T0 + amplitude * (PI * k as f64 * H / l).sin())
            .collect();
        let steps = 2000;
        let dt = tau / steps as f64;
        let q = vec![0.0; n];
        for _ in 0..steps {
            t = field.step(&t, &q, dt).unwrap();
        }
        let ratio = (t[n / 2] - T0) / amplitude;
        let measured = -tau / ratio.ln() * PI * PI;
        assert!(rel(measured, t_diff) < 1e-3, "{measured} vs {t_diff}");
    }

    /// Transient: a heat pulse switched on at `t = 0` approaches the steady
    /// solution, and after many diffusion times equals it.
    #[test]
    fn long_time_limit_is_the_steady_solution() {
        let n = 21;
        let field = slab(n);
        let q: Vec<f64> = (0..n)
            .map(|k| if k == 0 || k == n - 1 { 0.0 } else { 1.0e18 })
            .collect();
        let steady = field.steady(&q).unwrap();
        let l = (n - 1) as f64 * H;
        let t_diff = diffusion_time(
            l,
            KAPPA_SIO2.value(),
            VOLUMETRIC_HEAT_CAPACITY_ASSUMED.value(),
        )
        .unwrap();
        let mut t = vec![T0; n];
        let mut previous = 0.0;
        for _ in 0..40 {
            t = field.step(&t, &q, t_diff).unwrap();
            let centre = t[n / 2];
            assert!(centre >= previous, "heating must be monotone");
            previous = centre;
        }
        for (a, b) in t.iter().zip(&steady) {
            assert!((a - b).abs() <= 1e-9 * (b - T0), "{a} vs {b}");
        }
    }

    /// Thread-count invariant: the solve is sequential, so its bits do not
    /// depend on the rayon pool it runs in.
    #[test]
    fn steady_and_step_are_identical_on_1_2_and_8_threads() {
        let p = 1.0e-6;
        let field = cube(9, KAPPA_SIO2, |_| T0);
        let g = *field.grid();
        let q = field.point_source(g.index(4, 4, 4).unwrap(), p).unwrap();
        assert_f64_bits_identical_across_threads(|| {
            let t = field.steady(&q).unwrap();
            let mut out = field.step(&t, &q, 1e-12).unwrap();
            out.extend(t);
            out
        });
    }

    #[test]
    fn invalid_inputs_are_refused() {
        let wrong = Parameter::assumed(2.0e6, "J/K");
        assert!(matches!(
            Material::new(KAPPA_SIO2, wrong),
            Err(HeatFieldError::Thermal(ThermalError::WrongUnit(
                UnitMismatch { .. }
            )))
        ));
        let grid = Grid::new(1, 1, 3, H).unwrap();
        let m = vec![material(KAPPA_SIO2)];
        assert_eq!(
            HeatField::new(grid, m.clone(), vec![Cell::Medium(1); 3]),
            Err(HeatFieldError::UnknownMaterial {
                cell: 0,
                material: 1
            })
        );
        assert_eq!(
            HeatField::new(grid, m.clone(), vec![Cell::Sink(-1.0); 3]),
            Err(HeatFieldError::InvalidSinkTemperature { cell: 0 })
        );
        assert!(matches!(
            HeatField::new(grid, m.clone(), vec![Cell::Medium(0); 2]),
            Err(HeatFieldError::LengthMismatch { .. })
        ));
        let insulated = HeatField::new(grid, m.clone(), vec![Cell::Medium(0); 3]).unwrap();
        assert_eq!(
            insulated.steady(&[0.0, 1.0, 0.0]),
            Err(HeatFieldError::Stencil(StencilError::Singular))
        );
        // Without a sink, a time step is still well posed.
        assert!(insulated.step(&[T0; 3], &[0.0; 3], 1e-12).is_ok());
        let field = slab(3);
        assert_eq!(
            field.steady(&[1.0, 0.0, 0.0]),
            Err(HeatFieldError::SourceOnSink { cell: 0 })
        );
        assert_eq!(
            field.point_source(0, 1.0),
            Err(HeatFieldError::SourceOnSink { cell: 0 })
        );
        assert!(matches!(
            field.step(&[T0; 3], &[0.0; 3], 0.0),
            Err(HeatFieldError::Thermal(ThermalError::NotPositive("dt")))
        ));
        assert!(point_source_rise(-1.0, 1.0, 1.0).is_err());
        assert!(diffusion_time(0.0, 1.0, 1.0).is_err());
    }

    #[test]
    fn closed_forms() {
        let d = diffusivity(1.4, 2.0e6).unwrap();
        assert!(rel(d, 7.0e-7) < 1e-15);
        assert!(rel(diffusion_time(1.0e-8, 1.4, 2.0e6).unwrap(), 1.0e-16 / d) < 1e-15);
        assert!(rel(point_source_rise(4.0 * PI, 1.0, 2.0).unwrap(), 0.5) < 1e-15);
        let field = slab(3);
        assert_eq!(field.sources().len(), 2);
        assert_eq!(field.sources()[1], Source::Assumed);
    }

    /// Tiny sub-picosecond deposition whose single-step temperature rise is
    /// smaller than `tolerance * T0` (`~3e-10 K`): incremental stepping must
    /// still resolve `Delta T = Delta E / (rho c V)` instead of exiting CG at
    /// iteration 0 against the 300 K baseline.
    #[test]
    fn sub_picosecond_tiny_rise_resolves_calorimetry() {
        let grid = Grid::new(1, 1, 3, 10.0e-9).unwrap();
        let field = HeatField::new(
            grid,
            vec![material(KAPPA_SIO2)],
            vec![Cell::Sink(T0), Cell::Medium(0), Cell::Sink(T0)],
        )
        .unwrap();
        let dt = 1.0e-15;
        let vol = 10.0e-9_f64.powi(3);
        let rho_c = VOLUMETRIC_HEAT_CAPACITY_ASSUMED.value();
        let target_dt = 1.0e-10;
        let power = target_dt * rho_c * vol / dt;
        let q = field.point_source(1, power).unwrap();
        let next = field.step(&[T0; 3], &q, dt).unwrap();
        let got_dt = next[1] - T0;
        assert!(
            rel(got_dt, target_dt) < 1e-3,
            "tiny sub-ps rise {got_dt:e} vs adiabatic {target_dt:e}"
        );
    }

    #[test]
    fn stored_energy_change_and_transient_edge_cases() {
        let field = slab(4);
        let init = [999.0, T0, T0, -50.0];
        let fin = [123.0, T0 + 10.0, T0 + 20.0, 456.0];
        let vol = H * H * H;
        let want = VOLUMETRIC_HEAT_CAPACITY_ASSUMED.value() * vol * 30.0;
        let got = field.stored_energy_change(&init, &fin).unwrap();
        assert!(rel(got, want) < 1e-14, "{got} vs {want}");
        assert!(matches!(
            field.stored_energy_change(&[T0; 2], &fin),
            Err(HeatFieldError::LengthMismatch {
                name: "initial",
                ..
            })
        ));
        assert!(matches!(
            field.stored_energy_change(&init, &[T0; 2]),
            Err(HeatFieldError::LengthMismatch {
                name: "final_temperature",
                ..
            })
        ));
        assert_eq!(
            field.stored_energy_change(&[T0, f64::NAN, T0, T0], &fin),
            Err(HeatFieldError::Stencil(StencilError::NotFinite {
                name: "initial",
                cell: 1,
            }))
        );
        assert_eq!(
            field.stored_energy_change(&init, &[T0, T0, f64::INFINITY, T0]),
            Err(HeatFieldError::Stencil(StencilError::NotFinite {
                name: "final_temperature",
                cell: 2,
            }))
        );

        let mut tr = ThermalTransient::new(&field, &[T0; 4], &[&[1], &[]], &[]).unwrap();
        assert!(tr.region_peaks().is_empty());
        assert_eq!(tr.power_density(&[0.0, 0.0]).unwrap(), vec![0.0; 4]);
        assert_eq!(
            tr.power_density(&[0.0, 1.0]),
            Err(HeatFieldError::EmptyCellSet {
                name: "source_cells",
            })
        );
        tr.step_powers(1.0e-12, &[1.0e-6, 0.0]).unwrap();
        assert_eq!(
            tr.step_energies(1.0e-12, &[0.0, 1.0e-18]),
            Err(HeatFieldError::EmptyCellSet {
                name: "source_cells",
            })
        );
    }

    /// Each test parameter has a row in `docs/data-provenance.md` naming this
    /// file; a cited row holds the key, an assumed row says `assumed`.
    #[test]
    fn every_test_parameter_has_a_provenance_row() {
        let doc = include_str!("../../../../docs/data-provenance.md");
        for (name, p) in ALL {
            let row = doc
                .lines()
                .find(|l| l.starts_with(&format!("| {name}")))
                .unwrap_or_else(|| panic!("no provenance row for {name}"));
            assert!(row.contains("thermal/field.rs"), "row for {name}: {row}");
            match p.source() {
                Source::Citation(key) => assert!(row.contains(key), "{name} lacks {key}"),
                Source::Assumed => assert!(row.contains("assumed:"), "row for {name}: {row}"),
                Source::Formula(_) => panic!("{name}: unexpected formula source"),
            }
        }
        assert!(doc.contains("| Example grids and heat sources of the heat-field tests"));
    }
}

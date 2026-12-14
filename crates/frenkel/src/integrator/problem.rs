//! The problem and its builders: [`Problem`] is a law under a stress on a
//! lattice with the per-cell maps it was built with. [`Problem::new`] picks
//! the [`super::Path`], and every later builder validates its input once and
//! moves the path when a map needs another one (the parent module's
//! documentation, "Per-cell temperature", "Per-cell field" and "Binned
//! selection"). The sample paths in [`super`] read a finished problem and
//! never change it.
//!
//! This is the fifth slice of the module-directory split that issue #333
//! opened and issues #543, #568 and #615 continued: the two per-cell paths
//! are in `per_cell.rs`, [`super::Path::BinnedHazards`] in `binned.rs`, the
//! error enums in `error.rs` and the cumulative-clock check in
//! `cumulative.rs`. [`Problem`] is re-exported from [`super`], so it is still
//! `frenkel::integrator::Problem` with the same public builders. Its fields
//! and the three helpers the sample paths call (`is_weighted`, `weight`,
//! `clock`) are `pub(super)`, which scopes them to `integrator` exactly as
//! the private fields of the parent module were; the five other helpers are
//! private to this file.

use std::fmt;

use super::per_cell::envelope_holds;
use super::{
    overlay, BinnedRefusal, CellDrives, CellWeights, Cumulative, Feedback, Fields, IntegratorError,
    JouleFeedback, Path, Stress, Thermal, BOUND_BINS,
};
use crate::initial_defects::InitialDefects;
use crate::kinetics::{Drive, FieldScaling, GenerationRate, TemperatureScaling};
use crate::lattice::{Lattice, NeighbourRule};

/// A law under a stress on a lattice: everything a sample needs except the
/// seed and sample index. A per-cell temperature field
/// ([`Problem::with_temperatures`]) is borrowed, not copied.
#[derive(Clone, Copy)]
pub struct Problem<'a> {
    pub(super) lattice: Lattice,
    pub(super) rule: NeighbourRule,
    pub(super) law: &'a dyn GenerationRate,
    pub(super) stress: &'a dyn Stress,
    pub(super) cumulative: Option<Cumulative<'a>>,
    pub(super) path: Path,
    pub(super) thermal: Option<Thermal<'a>>,
    pub(super) fields: Option<Fields<'a>>,
    pub(super) refresh_tolerance: f64,
    pub(super) feedback: Option<Feedback<'a>>,
    /// The opt-in of [`Problem::with_binned_selection`]; checked again by
    /// every later builder call.
    pub(super) binned: bool,
    /// The starting defect population of
    /// [`Problem::with_initial_defects`], validated against the lattice.
    pub(super) initial: Option<&'a InitialDefects>,
    /// The per-cell drive map of [`Problem::with_cell_drives`].
    pub(super) cell_drives: Option<CellDrives<'a>>,
    /// The per-cell hazard weights of [`Problem::with_cell_weights`].
    pub(super) cell_weights: Option<CellWeights<'a>>,
}

impl fmt::Debug for Problem<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Problem")
            .field("lattice", &self.lattice)
            .field("rule", &self.rule)
            .field("law", &self.law.name())
            .field("closed_form_cumulative", &self.cumulative.is_some())
            .field("path", &self.path)
            .field("thermal", &self.thermal)
            .field("fields", &self.fields)
            .field("refresh_tolerance", &self.refresh_tolerance)
            .field("power_threshold", &self.feedback.map(|f| f.epsilon))
            .field("binned", &self.binned)
            .field("initial_defects", &self.initial)
            .field("cell_drives", &self.cell_drives)
            .field("cell_weights", &self.cell_weights)
            .finish()
    }
}

impl<'a> Problem<'a> {
    /// Sets up `law` under `stress` on `lattice` with neighbour rule `rule`,
    /// and picks the [`Path`]: [`Path::TimeChange`] for a separable law under
    /// a stress that is not state-dependent, [`Path::NextReaction`]
    /// otherwise.
    ///
    /// # Errors
    ///
    /// [`IntegratorError::MissingDrive`] if the drive at `t = 0` lacks an
    /// entry the law reads (checked once, here);
    /// [`IntegratorError::NotPiecewiseConstant`] if the next-reaction path
    /// is needed and the stress is not piecewise constant.
    pub fn new(
        lattice: Lattice,
        rule: NeighbourRule,
        law: &'a dyn GenerationRate,
        stress: &'a dyn Stress,
    ) -> Result<Self, IntegratorError> {
        law.drive_kind().check(&stress.drive_at(0.0, &[]))?;
        let path = Self::base_path(law, stress);
        if path == Path::NextReaction && !stress.is_piecewise_constant() {
            return Err(IntegratorError::NotPiecewiseConstant);
        }
        Ok(Self {
            lattice,
            rule,
            law,
            stress,
            cumulative: None,
            path,
            thermal: None,
            fields: None,
            refresh_tolerance: 0.0,
            feedback: None,
            binned: false,
            initial: None,
            cell_drives: None,
            cell_weights: None,
        })
    }

    /// The path before any cell maps or feedback are applied.
    fn base_path(law: &dyn GenerationRate, stress: &dyn Stress) -> Path {
        if law.is_separable() && !stress.is_state_dependent() {
            Path::TimeChange
        } else {
            Path::NextReaction
        }
    }

    /// Starts every sample from the defect population `initial`
    /// ([`crate::initial_defects`]): the resolved cells are added to the
    /// detector before the first event, count toward the connected-path
    /// test, and never generate again. A sample whose seeded cells already
    /// connect the electrodes breaks down at `t = 0`. The `defects` of a
    /// [`SampleResult`](super::SampleResult) then counts seeded plus generated
    /// cells; the events of [`run_sample_with_events`](super::run_sample_with_events)
    /// are the generated ones only. An empty
    /// input (zero density, empty map) changes nothing, bit for bit.
    ///
    /// # Errors
    ///
    /// [`IntegratorError::InitialDefects`] if the input is not valid for the
    /// lattice, [`IntegratorError::InitialDefectsPath`] if the problem runs
    /// on a path other than [`Path::TimeChange`] or [`Path::NextReaction`]
    /// (a later builder call that moves it there is refused the same way).
    pub fn with_initial_defects(
        mut self,
        initial: &'a InitialDefects,
    ) -> Result<Self, IntegratorError> {
        initial
            .validate(&self.lattice)
            .map_err(IntegratorError::InitialDefects)?;
        self.initial = Some(initial);
        self.check_initial_path()
    }

    /// Gives every cell its own static drive, one entry per lattice cell in
    /// lattice order: the field, voltage, current density, injected flux and
    /// carrier energy of a cell that sits at its own depth in a graded film
    /// or in a stack of layers on **one** lattice (design note
    /// `docs/design/m8-stacks.md`, section 10). It generalises
    /// [`Problem::with_fields`], which scales only the field, to the
    /// polarity-dependent law of [`crate::kinetics::injection_energy`],
    /// which reads a flux and an energy. A drive's temperature is not read:
    /// a per-cell temperature is [`Problem::with_temperatures`]'s.
    ///
    /// The drive of cell `i` is the stress's drive at `t = 0` with every
    /// entry the cell sets replaced by the cell's. Every cell must set the
    /// same entries, and the stress must be constant in time (the map
    /// replaces the stress's value, so a time-varying stress would be
    /// dropped).
    ///
    /// - If every cell has the same drive, the path is unchanged and the
    ///   run is the uniform one with that drive. A map equal to the stress's
    ///   own drive is bit-identical to no map.
    /// - Otherwise the path is [`Path::PerCellHazards`]: the cells are
    ///   independent, each with its own rate, and a defect cluster must
    ///   cross the whole lattice. The order of the builders does not matter.
    ///
    /// # Errors
    ///
    /// [`IntegratorError::CellDriveCount`], [`IntegratorError::BadCellDrive`],
    /// [`IntegratorError::CellDriveEntries`],
    /// [`IntegratorError::MissingDrive`] (a cell's drive lacks an entry the
    /// law reads), [`IntegratorError::CellDrivesWithFields`],
    /// [`IntegratorError::CellDrivesStress`] and
    /// [`IntegratorError::CellDrivesPath`].
    pub fn with_cell_drives(mut self, drives: &'a [Drive]) -> Result<Self, IntegratorError> {
        let cells = self.lattice.cell_count() as usize;
        if drives.len() != cells {
            return Err(IntegratorError::CellDriveCount {
                expected: cells,
                found: drives.len(),
            });
        }
        if self.fields.is_some() {
            return Err(IntegratorError::CellDrivesWithFields);
        }
        if self.stress.is_state_dependent()
            || !self.stress.is_piecewise_constant()
            || self.stress.breakpoints().iter().any(|&b| b > 0.0)
        {
            return Err(IntegratorError::CellDrivesStress);
        }
        let cell_id = |i: usize| u32::try_from(i).expect("lattice cells fit u32");
        let first = drives.first().copied().unwrap_or_else(|| Drive::new(0.0));
        let presence = |d: &Drive| {
            [
                d.field.is_some(),
                d.voltage.is_some(),
                d.current_density.is_some(),
                d.injected_flux.is_some(),
                d.carrier_energy.is_some(),
            ]
        };
        let mut lo = first;
        let mut hi = first;
        let mut uniform = true;
        let base = self.stress.drive_at(0.0, &[]);
        for (i, d) in drives.iter().enumerate() {
            let finite = |x: Option<f64>| x.is_none_or(f64::is_finite);
            let non_negative = |x: Option<f64>| x.is_none_or(|v| v >= 0.0);
            if !(finite(d.field)
                && finite(d.voltage)
                && finite(d.current_density)
                && finite(d.injected_flux)
                && finite(d.carrier_energy)
                && non_negative(d.field)
                && non_negative(d.injected_flux)
                && non_negative(d.carrier_energy))
            {
                return Err(IntegratorError::BadCellDrive { cell: cell_id(i) });
            }
            if presence(d) != presence(&first) {
                return Err(IntegratorError::CellDriveEntries { cell: cell_id(i) });
            }
            let lower = |a: Option<f64>, b: Option<f64>| a.zip(b).map(|(a, b)| a.min(b));
            let upper = |a: Option<f64>, b: Option<f64>| a.zip(b).map(|(a, b)| a.max(b));
            lo = Drive {
                field: lower(lo.field, d.field),
                voltage: lower(lo.voltage, d.voltage),
                current_density: lower(lo.current_density, d.current_density),
                injected_flux: lower(lo.injected_flux, d.injected_flux),
                carrier_energy: lower(lo.carrier_energy, d.carrier_energy),
                ..lo
            };
            hi = Drive {
                field: upper(hi.field, d.field),
                voltage: upper(hi.voltage, d.voltage),
                current_density: upper(hi.current_density, d.current_density),
                injected_flux: upper(hi.injected_flux, d.injected_flux),
                carrier_energy: upper(hi.carrier_energy, d.carrier_energy),
                ..hi
            };
            uniform &= overlay(base, d) == overlay(base, &first);
            self.law.drive_kind().check(&overlay(base, d))?;
        }
        self.cell_drives = Some(CellDrives {
            drives,
            lo,
            hi,
            uniform,
        });
        self.recheck_binned()
    }

    /// Run by every builder that ends in [`Problem::recheck_binned`]: with a
    /// non-uniform per-cell drive map, puts the problem on
    /// [`Path::PerCellHazards`] (the only path that reads a drive per cell)
    /// or refuses a path that cannot take it. A no-op without a map or with
    /// a uniform one.
    fn check_cell_drives(&mut self) -> Result<(), IntegratorError> {
        let Some(map) = self.cell_drives else {
            return Ok(());
        };
        if map.uniform {
            return Ok(());
        }
        if self.fields.is_some() {
            return Err(IntegratorError::CellDrivesWithFields);
        }
        if self.binned {
            return Err(IntegratorError::CellDrivesPath(Path::BinnedHazards));
        }
        match self.path {
            Path::PerCellTimeChange | Path::BinnedHazards => {
                Err(IntegratorError::CellDrivesPath(self.path))
            }
            _ => {
                self.path = Path::PerCellHazards;
                Ok(())
            }
        }
    }

    /// Gives every cell its own static hazard weight `w_i`, one entry per
    /// lattice cell in lattice order (module documentation, "Per-cell hazard
    /// weight"): the rate of cell `i` is `w_i` times the rate at its drive,
    /// the stress's own or the cell's ([`Problem::with_cell_drives`]). For a
    /// geometry whose cells stand for different volumes: in a coaxial stack
    /// a column of the lattice covers more area the farther it lies from
    /// the axis.
    ///
    /// - A map that is all exactly `1` changes nothing, bit for bit: the
    ///   path is the one without a map.
    /// - Any other map, uniform or not, puts the problem on
    ///   [`Path::PerCellHazards`], where each vacant cell's rate is
    ///   `w_i · rate(drive_i)` at every segment and refresh. The stress must
    ///   then be piecewise constant; it may be state-dependent. The order of
    ///   the builders does not matter: a later call that moves the problem
    ///   to a path that cannot take the map is refused.
    ///
    /// # Errors
    ///
    /// [`IntegratorError::CellWeightCount`] for the wrong length,
    /// [`IntegratorError::BadCellWeight`] for a weight that is not a
    /// positive finite `f64`, [`IntegratorError::CellWeightsStress`] under a
    /// stress that is not piecewise constant, and
    /// [`IntegratorError::CellWeightsPath`] on [`Path::PerCellTimeChange`]
    /// or [`Path::BinnedHazards`].
    pub fn with_cell_weights(mut self, weights: &'a [f64]) -> Result<Self, IntegratorError> {
        let cells = self.lattice.cell_count() as usize;
        if weights.len() != cells {
            return Err(IntegratorError::CellWeightCount {
                expected: cells,
                found: weights.len(),
            });
        }
        if let Some(i) = weights.iter().position(|&w| !(w.is_finite() && w > 0.0)) {
            return Err(IntegratorError::BadCellWeight {
                cell: u32::try_from(i).expect("lattice cells fit u32"),
                value: weights[i],
            });
        }
        let weights = weights
            .iter()
            .any(|&w| w != 1.0)
            .then_some(CellWeights { weights });
        if self.cell_weights.is_some() && weights.is_none() {
            // The remaining options may still need a per-cell path. Active
            // weights require a piecewise-constant stress, so a thermal map
            // that needs its own clocks can use PerCellHazards.
            let thermal_hazards = self.thermal.is_some_and(|t| t.min != t.max)
                && self.law.temperature_scaling() == TemperatureScaling::General;
            let field_hazards = self.fields.is_some_and(|f| {
                let mut dielectric = f.fields.iter().flatten();
                f.exponent.is_none()
                    && dielectric
                        .next()
                        .is_some_and(|first| dielectric.any(|field| field != first))
            });
            self.path = if self.feedback.is_some() || thermal_hazards || field_hazards {
                Path::PerCellHazards
            } else {
                Self::base_path(self.law, self.stress)
            };
            self.check_field_weights()?;
        }
        self.cell_weights = weights;
        self.recheck_binned()
    }

    /// Run by every builder that ends in [`Problem::recheck_binned`]: with a
    /// per-cell hazard weight map ([`Problem::with_cell_weights`]) that is
    /// not all `1`, puts the problem on [`Path::PerCellHazards`] (the only
    /// path that reads a weight per cell) or refuses what cannot take it. A
    /// no-op without a map.
    fn check_cell_weights(&mut self) -> Result<(), IntegratorError> {
        if self.cell_weights.is_none() {
            return Ok(());
        }
        if !self.stress.is_piecewise_constant() {
            return Err(IntegratorError::CellWeightsStress);
        }
        if self.binned {
            return Err(IntegratorError::CellWeightsPath(Path::BinnedHazards));
        }
        match self.path {
            Path::PerCellTimeChange | Path::BinnedHazards => {
                Err(IntegratorError::CellWeightsPath(self.path))
            }
            _ => {
                self.path = Path::PerCellHazards;
                Ok(())
            }
        }
    }

    /// Refuses a non-empty initial population on a path that cannot start
    /// from seeded cells.
    fn check_initial_path(self) -> Result<Self, IntegratorError> {
        match self.initial {
            Some(i)
                if !i.is_empty() && !matches!(self.path, Path::TimeChange | Path::NextReaction) =>
            {
                Err(IntegratorError::InitialDefectsPath(self.path))
            }
            _ => Ok(self),
        }
    }

    /// Gives every cell its own static temperature, K, one entry per lattice
    /// cell in lattice order, and picks the case of the module documentation
    /// ("Per-cell temperature"): uniform, weighted shared clock,
    /// [`Path::PerCellHazards`] (piecewise-constant stress) or
    /// [`Path::PerCellTimeChange`] (a ramp). For the last it also checks the
    /// declaration ([`GenerationRate::monotone_in_temperature`]) and the
    /// assumption of the early-exit bound ([`Problem::early_exit`]); the
    /// bound is used only if the law declares it and the check passes. The
    /// check costs one rate evaluation per cell per checked drive, once,
    /// and none for a law that does not declare.
    ///
    /// The reference `T_ref` of the weighted clock is the stress's
    /// temperature at `t = 0`; for a uniform field it is the field's value.
    /// A closed form set with [`Problem::with_cumulative`] must be `Γ` at
    /// [`Problem::reference_temperature`].
    ///
    /// # Errors
    ///
    /// [`IntegratorError::TemperatureCount`] for the wrong length,
    /// [`IntegratorError::BadTemperature`] for a value (or a stress
    /// temperature, when it is used as the reference) that is not finite
    /// and positive, [`IntegratorError::WeightOutOfRange`] for a weight
    /// that is not a positive finite `f64`,
    /// [`IntegratorError::NonUniformTemperature`] for a state-dependent
    /// stress that is not piecewise constant (a guard; [`Problem::new`]
    /// refuses it first), and
    /// [`IntegratorError::FieldOnPerCellTimeChange`] if this picks
    /// [`Path::PerCellTimeChange`] under a field map of
    /// [`Problem::with_fields`] that is not a no-op.
    pub fn with_temperatures(mut self, temperatures: &'a [f64]) -> Result<Self, IntegratorError> {
        let cells = self.lattice.cell_count() as usize;
        if temperatures.len() != cells {
            return Err(IntegratorError::TemperatureCount {
                expected: cells,
                found: temperatures.len(),
            });
        }
        let cell_id = |i: usize| u32::try_from(i).expect("lattice cells fit u32");
        let positive = |t: f64| t.is_finite() && t > 0.0;
        if let Some(i) = temperatures.iter().position(|&t| !positive(t)) {
            return Err(IntegratorError::BadTemperature {
                cell: Some(cell_id(i)),
                value: temperatures[i],
            });
        }
        let min = temperatures.iter().copied().fold(f64::INFINITY, f64::min);
        let max = temperatures.iter().copied().fold(0.0, f64::max);
        let mut thermal = Thermal {
            temperatures,
            reference: min,
            min,
            max,
            weighted: None,
            early_exit: false,
        };
        if min != max {
            let reference = self.stress.drive_at(0.0, &[]).temperature;
            if !positive(reference) {
                return Err(IntegratorError::BadTemperature {
                    cell: None,
                    value: reference,
                });
            }
            thermal.reference = reference;
            let scaling = self.law.temperature_scaling();
            if scaling == TemperatureScaling::General {
                if self.stress.is_piecewise_constant() {
                    self.path = Path::PerCellHazards;
                } else if self.stress.is_state_dependent() {
                    // A state-dependent stress that is not piecewise
                    // constant is not accepted by `Problem::new` either;
                    // refuse it here rather than rely on that.
                    return Err(IntegratorError::NonUniformTemperature);
                } else {
                    self.path = Path::PerCellTimeChange;
                    // The law's declaration carries the soundness argument;
                    // the spot check guards against a false declaration.
                    thermal.early_exit = self.law.monotone_in_temperature()
                        && envelope_holds(
                            self.law,
                            self.stress,
                            temperatures,
                            min,
                            max,
                            BOUND_BINS,
                        );
                }
            } else {
                let mut all_one = true;
                for (i, &t) in temperatures.iter().enumerate() {
                    let h = scaling.weight(reference, t).expect("Arrhenius");
                    if !(h.is_finite() && h > 0.0) {
                        return Err(IntegratorError::WeightOutOfRange {
                            cell: cell_id(i),
                            temperature: t,
                        });
                    }
                    all_one &= h == 1.0;
                }
                if !all_one {
                    thermal.weighted = Some(scaling);
                }
            }
        }
        self.thermal = Some(thermal);
        self.check_time_change_fields()?;
        self.check_field_weights()?;
        self.recheck_binned()
    }

    /// Gives every cell its own static field, V/m, one entry per lattice
    /// cell in lattice order, `None` for a conductor cell: the
    /// `crate::fieldmap::CellFields::as_slice` (or
    /// `crate::fieldmap::multi_electrode::MultiElectrodeMap::as_slice`) of
    /// a map solved at the stress's field at `t = 0`, `E_ref`. Cell `i`
    /// reads the stress's drive with its field `E(t)` replaced by
    /// `E(t) · E_i / E_ref`, and a conductor cell never fires. Picks the case of the module
    /// documentation ("Per-cell field"): uniform dielectric field, weighted
    /// shared clock with `h_i = h_E,i · h_T,i`, or [`Path::PerCellHazards`].
    /// May be called before or after [`Problem::with_temperatures`]. On
    /// [`Path::PerCellTimeChange`] only a map with no conductor cell and
    /// every cell at exactly `E_ref` is accepted (it changes nothing).
    ///
    /// **The map must scale with the one applied voltage.** The rescaling
    /// is exact only if every driven potential of the map's problem is
    /// proportional to the stress's voltage and every floating conductor is
    /// uncharged. For a `crate::fieldmap::multi_electrode::MultiElectrodeMap`
    /// with a charged floating conductor (field `a_i V + b_i Q_F`) or with
    /// several driven electrodes whose potentials do not all follow the
    /// stress, the map is valid only while the stress stays at `E_ref`, and
    /// every cell field is silently wrong otherwise: this function sees only
    /// the slice and cannot refuse it. Check
    /// `crate::fieldmap::multi_electrode::MultiElectrodeMap::scales_linearly`
    /// before passing such a map. Re-solving the map per time step is M4's.
    /// Under a voltage-driven law every dielectric cell sees the same
    /// voltage, so the map only removes the conductor cells.
    ///
    /// # Errors
    ///
    /// [`IntegratorError::FieldCount`] for the wrong length,
    /// [`IntegratorError::BadField`] for a cell field, or a stress field at
    /// `t = 0`, that is not finite and positive (or a stress that sets no
    /// field), [`IntegratorError::FieldWeightOutOfRange`] for a weight that
    /// is not a positive finite `f64`,
    /// [`IntegratorError::NonUniformField`] for the refused case, and
    /// [`IntegratorError::FieldOnPerCellTimeChange`] for a map that is not
    /// a no-op on [`Path::PerCellTimeChange`].
    pub fn with_fields(mut self, fields: &'a [Option<f64>]) -> Result<Self, IntegratorError> {
        if self.cell_drives.is_some() {
            return Err(IntegratorError::CellDrivesWithFields);
        }
        let cells = self.lattice.cell_count() as usize;
        if fields.len() != cells {
            return Err(IntegratorError::FieldCount {
                expected: cells,
                found: fields.len(),
            });
        }
        let positive = |e: f64| e.is_finite() && e > 0.0;
        if let Some(i) = fields.iter().position(|f| f.is_some_and(|e| !positive(e))) {
            return Err(IntegratorError::BadField {
                cell: Some(u32::try_from(i).expect("lattice cells fit u32")),
                value: fields[i].expect("a set field"),
            });
        }
        let reference = self.stress.drive_at(0.0, &[]).field.unwrap_or(f64::NAN);
        if !positive(reference) {
            return Err(IntegratorError::BadField {
                cell: None,
                value: reference,
            });
        }
        let dielectric = || fields.iter().flatten().copied();
        let min = dielectric().fold(f64::INFINITY, f64::min);
        let max = dielectric().fold(0.0, f64::max);
        let any = dielectric().next().is_some();
        let mut map = Fields {
            fields,
            reference,
            clock_scale: 1.0,
            exponent: None,
            conductors: fields.iter().any(Option::is_none),
            ratios: any.then(|| (min / reference, max / reference)),
        };
        if min == max {
            map.clock_scale = min / reference;
        } else if any {
            match self.law.field_scaling() {
                FieldScaling::PowerLaw { exponent } if self.law.is_separable() => {
                    map.exponent = Some(exponent);
                }
                _ => {
                    if self.stress.is_state_dependent() || !self.stress.is_piecewise_constant() {
                        return Err(IntegratorError::NonUniformField);
                    }
                    self.path = Path::PerCellHazards;
                }
            }
        }
        self.fields = Some(map);
        self.check_time_change_fields()?;
        self.check_field_weights()?;
        self.recheck_binned()
    }

    /// [`Path::PerCellTimeChange`] reads only the temperatures, so it takes
    /// a field map only when the map changes nothing: no conductor cell and
    /// every cell at exactly `E_ref` (clock scale `1`). Anything else is
    /// refused rather than silently dropped; run by
    /// [`Problem::with_fields`] and [`Problem::with_temperatures`],
    /// whichever is called last.
    fn check_time_change_fields(&self) -> Result<(), IntegratorError> {
        if self.path != Path::PerCellTimeChange {
            return Ok(());
        }
        let Some(map) = self.fields else {
            return Ok(());
        };
        let no_op = !map.conductors
            && map.exponent.is_none()
            && map.ratios == Some((1.0, 1.0))
            && map.clock_scale == 1.0;
        if no_op {
            Ok(())
        } else {
            Err(IntegratorError::FieldOnPerCellTimeChange)
        }
    }

    /// True if the shared clock has keys `E_i / h_i` rather than `E_i`.
    /// Never on the per-cell paths, which read each cell's drive (or, on
    /// [`Path::PerCellTimeChange`], refuse any field that is not a no-op).
    pub(super) fn is_weighted(&self) -> bool {
        !matches!(
            self.path,
            Path::PerCellHazards | Path::PerCellTimeChange | Path::BinnedHazards
        ) && (self.thermal.is_some_and(|t| t.weighted.is_some())
            || self
                .fields
                .is_some_and(|f| f.exponent.is_some() || f.conductors))
    }

    /// The weight `h_i = h_E,i · h_T,i` of cell `cell` on the shared clock,
    /// each factor `1` where it is not set. The one function that computes
    /// a weight: the integrator calls it inside each key, once per cell and
    /// sample, with no `K`-long array, so it has the same bits in every
    /// sample and on every thread. With no field it is `1 · h_T,i`, the
    /// bits of `h_T,i`.
    pub(super) fn weight(&self, cell: u32) -> f64 {
        let field = self.fields.and_then(|f| f.weight(cell)).unwrap_or(1.0);
        let thermal = self.thermal.and_then(|t| t.weight(cell)).unwrap_or(1.0);
        field * thermal
    }

    /// Every dielectric cell's weight is a positive finite `f64` (run when
    /// a field is set, by [`Problem::with_fields`] and
    /// [`Problem::with_temperatures`], whichever is called last).
    fn check_field_weights(&self) -> Result<(), IntegratorError> {
        let Some(map) = self.fields else {
            return Ok(());
        };
        if !self.is_weighted() {
            return Ok(());
        }
        for (i, f) in map.fields.iter().enumerate() {
            let Some(field) = *f else {
                continue;
            };
            let cell = u32::try_from(i).expect("lattice cells fit u32");
            let h = self.weight(cell);
            if !(h.is_finite() && h > 0.0) {
                return Err(IntegratorError::FieldWeightOutOfRange { cell, field });
            }
        }
        Ok(())
    }

    /// The drive of the shared clock `g(t)` from the stress's drive `d`:
    /// the temperature `T_ref` with a temperature field, the field scaled by
    /// `E_u / E_ref` under a uniform dielectric field. Without either, `d`
    /// itself (so a run without them is bit-identical to before #66).
    pub(super) fn clock(&self, d: Drive) -> Drive {
        // A uniform per-cell drive map is the one drive of every cell.
        let d = match self.cell_drives {
            Some(m) if m.uniform => overlay(d, &m.lo),
            _ => d,
        };
        let d = match self.fields {
            Some(f) => Drive {
                field: d.field.map(|e| e * f.clock_scale),
                ..d
            },
            None => d,
        };
        match self.thermal {
            Some(th) => Drive {
                temperature: th.reference,
                ..d
            },
            None => d,
        }
    }

    /// Sets the relative tolerance `δ` of the lagged rate refresh of
    /// [`Path::PerCellHazards`] under a state-dependent stress (module
    /// documentation, "Per-cell temperature"; default `0`). At `δ = 0`
    /// every vacant cell's rate is refreshed at every event that changes
    /// the drive, which is exact. At `δ > 0` the rates are refreshed only
    /// when some entry of the drive has moved by more than `δ` times its
    /// value at the last refresh, so between refreshes the cells use
    /// slightly stale rates: an approximation, with the error measured in
    /// design note section 5.4. It has no effect on any other path.
    ///
    /// # Errors
    ///
    /// [`IntegratorError::BadRefreshTolerance`] unless `δ` is finite and
    /// not negative.
    pub fn with_refresh_tolerance(mut self, delta: f64) -> Result<Self, IntegratorError> {
        if !(delta.is_finite() && delta >= 0.0) {
            return Err(IntegratorError::BadRefreshTolerance(delta));
        }
        self.refresh_tolerance = delta;
        self.recheck_binned()
    }

    /// Closes the electro-thermal loop (issue #172; module documentation,
    /// "Joule-power feedback"): `model` gives the injected power and the
    /// temperature field for a defect set, and the field is recomputed when
    /// `P` has moved by more than the relative threshold `epsilon_p` since
    /// the last refresh. Call after [`Problem::with_temperatures`]: that
    /// array is the field at zero defects, where every sample starts.
    ///
    /// The path becomes [`Path::PerCellHazards`] (an `Arrhenius` law too:
    /// the weights are no longer static, so the shared clock does not
    /// apply). `epsilon_p = 0` refreshes whenever `P` changes, the fully
    /// coupled reference; a larger value freezes the rates in between, an
    /// approximation whose error is measured in design note section 3.
    ///
    /// # Errors
    ///
    /// [`IntegratorError::FeedbackNeedsTemperatures`] without a field,
    /// [`IntegratorError::BadPowerThreshold`] unless `epsilon_p` is finite
    /// and not negative, [`IntegratorError::NotPiecewiseConstant`] for a
    /// stress that is not piecewise constant.
    pub fn with_joule_feedback(
        mut self,
        model: &'a dyn JouleFeedback,
        epsilon_p: f64,
    ) -> Result<Self, IntegratorError> {
        if self.thermal.is_none() {
            return Err(IntegratorError::FeedbackNeedsTemperatures);
        }
        if !(epsilon_p.is_finite() && epsilon_p >= 0.0) {
            return Err(IntegratorError::BadPowerThreshold(epsilon_p));
        }
        if !self.stress.is_piecewise_constant() {
            return Err(IntegratorError::NotPiecewiseConstant);
        }
        self.path = Path::PerCellHazards;
        self.feedback = Some(Feedback {
            model,
            epsilon: epsilon_p,
        });
        self.recheck_binned()
    }

    /// Opts in to [`Path::BinnedHazards`]: composition-rejection over static
    /// temperature bins (module documentation, "Binned selection"; design
    /// `docs/design/m10-events.md`, sections 5 and 7). Exact in distribution,
    /// not bit-identical to [`Path::PerCellHazards`], which stays the default.
    ///
    /// Accepted only for case (b) of the design note: a non-uniform
    /// temperature field ([`Problem::with_temperatures`]), a
    /// [`TemperatureScaling::General`] law that declares
    /// [`GenerationRate::monotone_in_temperature`], a stress that is
    /// piecewise constant and state-dependent, a refresh tolerance of `0`,
    /// no Joule feedback, and no field map or a uniform one (conductor cells
    /// allowed; they never fire). The builders may be called in any order:
    /// this call checks the problem as it stands, and every later call of
    /// [`Problem::with_temperatures`], [`Problem::with_fields`],
    /// [`Problem::with_refresh_tolerance`] or [`Problem::with_joule_feedback`]
    /// checks it again and fails if the case no longer holds. The opt-in
    /// cannot be cleared by a later call.
    ///
    /// # Limits (not checked)
    ///
    /// - The acceptance of a proposal is at least `min_b r(T_lo,b)/r(T_hi,b)`.
    ///   Over a wide temperature range this is small: `ΔH/k` = 2e4 K over
    ///   300 to 1500 K at 16 bins gives `e^-13.3`, about 6e5 proposals per
    ///   event. The method stays exact but is far slower than the default.
    /// - If a monotone law returns rate 0 for every vacant cell while a bin
    ///   bound is positive, under an infinite stress with no breakpoint left,
    ///   the sample does not terminate (the default path reports no
    ///   breakdown). No in-tree law does this.
    ///
    /// The decision to document and not guard is in the module
    /// documentation, "Binned selection", and in note section 5.3.
    ///
    /// # Errors
    ///
    /// [`IntegratorError::BinnedSelection`] with the first
    /// [`BinnedRefusal`] that applies.
    pub fn with_binned_selection(mut self) -> Result<Self, IntegratorError> {
        self.binned = true;
        self.recheck_binned()
    }

    /// With the binned opt-in set, checks that the problem is still the case
    /// it covers and sets [`Path::BinnedHazards`]; a no-op otherwise.
    fn recheck_binned(mut self) -> Result<Self, IntegratorError> {
        self.check_cell_drives()?;
        self.check_cell_weights()?;
        if !self.binned {
            return self.check_initial_path();
        }
        let refuse = |r| Err(IntegratorError::BinnedSelection(r));
        if !self.thermal.is_some_and(|t| t.min != t.max) {
            return refuse(BinnedRefusal::UniformTemperature);
        }
        match self.law.temperature_scaling() {
            TemperatureScaling::General => {}
            TemperatureScaling::Arrhenius { .. } => return refuse(BinnedRefusal::ArrheniusLaw),
        }
        if !self.law.monotone_in_temperature() {
            return refuse(BinnedRefusal::NotMonotone);
        }
        if !self.stress.is_piecewise_constant() {
            return refuse(BinnedRefusal::NotPiecewiseConstant);
        }
        if !self.stress.is_state_dependent() {
            return refuse(BinnedRefusal::NotStateDependent);
        }
        if self.feedback.is_some() {
            return refuse(BinnedRefusal::JouleFeedback);
        }
        if self.refresh_tolerance > 0.0 {
            return refuse(BinnedRefusal::RefreshTolerance);
        }
        if let Some(f) = self.fields {
            let uniform = f.exponent.is_none() && f.ratios.is_none_or(|(lo, hi)| lo == hi);
            if !uniform {
                return refuse(BinnedRefusal::NonUniformField);
            }
        }
        self.path = Path::BinnedHazards;
        self.check_initial_path()
    }

    /// The temperature (K) at which the shared clock `g(t)` is evaluated:
    /// `None` without a temperature field (the stress's own temperature is
    /// used), otherwise `T_ref` of [`Problem::with_temperatures`].
    #[must_use]
    pub fn reference_temperature(&self) -> Option<f64> {
        self.thermal.map(|t| t.reference)
    }

    /// The field `E_ref` (V/m) at which a field map of
    /// [`Problem::with_fields`] holds, the stress's field at `t = 0`; `None`
    /// without a field map.
    #[must_use]
    pub fn reference_field(&self) -> Option<f64> {
        self.fields.map(|f| f.reference)
    }

    /// The weights `h_i = h_E,i · h_T,i` of the weighted shared clock, in
    /// cell order, or `None` when there are none (no field, uniform fields,
    /// every weight `1`, [`Path::PerCellHazards`] or
    /// [`Path::PerCellTimeChange`]). A diagnostic: it allocates on each
    /// call, while the integrator computes the same values by the same
    /// function inside each key.
    #[must_use]
    pub fn weights(&self) -> Option<Vec<f64>> {
        self.is_weighted().then(|| {
            (0..self.lattice.cell_count())
                .map(|c| self.weight(c))
                .collect()
        })
    }

    /// True if [`Path::PerCellTimeChange`] solves the cells lazily behind the
    /// early-exit bound (module documentation, "Per-cell temperature"): the
    /// law declares [`GenerationRate::monotone_in_temperature`] and, on every
    /// drive checked, every cell's rate was found between the rates at the
    /// lowest and the highest temperature of its own bound bin.
    /// `false` on every other path, for a law that makes no declaration, and
    /// when the check failed (a false declaration), in which cases every
    /// cell's root is solved.
    ///
    /// The results equal those of solving every cell, bit for bit, when the
    /// envelope holds at **every** drive of the stress. The declaration
    /// carries that argument: the shipped
    /// [`crate::kinetics::thermochemical_e::ThermochemicalE`] argues it
    /// (module documentation). The check at `t = 0`, the breakpoints and a
    /// finite end time is only a guard against a false declaration, a
    /// necessary condition and not a proof; a third-party law that declares
    /// the property wrongly and passes the guard gets a wrong result.
    #[must_use]
    pub fn early_exit(&self) -> bool {
        self.thermal.is_some_and(|t| t.early_exit)
    }

    /// Uses the closed form `gamma(t) = ∫₀ᵗ rate(drive(t')) dt'` instead of
    /// quadrature on the [`Path::TimeChange`] path. `gamma` must be
    /// non-decreasing with `gamma(0) = 0`. Ignored on the next-reaction path.
    /// With a temperature or field map, `drive` is the shared clock's: at
    /// [`Problem::reference_temperature`], and with the field scaled by
    /// `E_u / E_ref` under a uniform dielectric field `E_u`.
    /// [`run`](super::run) checks that ([`IntegratorError::CumulativeReference`]) at
    /// every finite positive breakpoint, at the finite end time (else at
    /// twice the last breakpoint, so the open last segment is crossed), and
    /// where the clock's `Γ` first reaches about `1` (doubling or halving
    /// from `1 / g(0)`, or from `1 s` when `g(0) = 0`; capped at the end
    /// time). A probe where both are `0` (a hold at `0 V`) is skipped, and a
    /// probe where the quadrature is not finite moves earlier. Not checked:
    /// a clock whose `Γ` and closed form are `0` at every probe, or whose
    /// `Γ` is not finite at any positive time
    /// ([`CUMULATIVE_REL_TOL`](super::CUMULATIVE_REL_TOL)).
    #[must_use]
    pub fn with_cumulative(mut self, gamma: Cumulative<'a>) -> Self {
        self.cumulative = Some(gamma);
        self
    }

    /// The path [`run`](super::run) takes.
    #[must_use]
    pub const fn path(&self) -> Path {
        self.path
    }

    /// The lattice.
    #[must_use]
    pub const fn lattice(&self) -> &Lattice {
        &self.lattice
    }
}

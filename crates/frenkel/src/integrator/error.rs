//! The integrator's three refusals, with their `Display` and `Error` impls:
//! [`StressFailure`] (a sample stopped before breakdown and before the end
//! of the stress), [`BinnedRefusal`] (why
//! [`Problem::with_binned_selection`](super::Problem::with_binned_selection)
//! refused a problem) and [`IntegratorError`] (why a
//! [`Problem`](super::Problem), a [`run`](super::run) or a
//! [`run_quantiles`](super::run_quantiles) was refused).
//!
//! Data and messages only: nothing here reads a lattice, draws a variate or
//! calls into an integration path, and no path calls into it except to
//! construct a variant. Split out of the module's own file in issue #543,
//! the follow-up issue #333 named. Every type is re-exported from
//! [`super`], so each is still named `frenkel::integrator::StressFailure`,
//! `…::BinnedRefusal` and `…::IntegratorError`.

use std::fmt;

use super::Path;
use crate::initial_defects::InitialDefectsError;
use crate::kinetics::MissingDrive;
use crate::rng::TooManySamples;
use crate::stats::streaming_quantile::StreamingQuantileError;

/// Why a sample stopped before breakdown and before the end of the stress: a
/// state-dependent stress could not supply a drive
/// ([`Stress::try_drive_at`](super::Stress::try_drive_at)), or, on
/// [`Path::BinnedHazards`] only, one of that method's own stops (module
/// documentation, "Binned selection"). A sample that meets one stops there
/// and reports it in
/// [`SampleResult::stress_failure`](super::SampleResult::stress_failure); it
/// is never a panic, never a clamped drive and never a clamped acceptance.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StressFailure {
    /// The stress has no operating point with this many defects (constant
    /// current: the target current is not reached within the voltage bound,
    /// or the solve ends on a jump of the stack current). Any refusal of the
    /// stack is mapped to this variant, whichever `StackError` it was.
    NoOperatingPoint {
        /// Defective cells when the failure occurred.
        defects: u32,
    },
    /// [`Path::BinnedHazards`]: a proposed cell's rate is above its bin's
    /// bound (or is NaN), so the law's
    /// [`GenerationRate::monotone_in_temperature`](crate::kinetics::GenerationRate::monotone_in_temperature)
    /// declaration is false.
    FalseMonotonicity {
        /// Defective cells when the failure occurred.
        defects: u32,
        /// The proposed cell.
        cell: u32,
    },
    /// [`Path::BinnedHazards`]: an accepted event tied with the previous one
    /// in time, and the next `f64` above it is not before the end of the
    /// stress segment, so it cannot be moved inside the segment.
    TieAtBreakpoint {
        /// Defective cells when the failure occurred.
        defects: u32,
    },
    /// [`Path::BinnedHazards`]: a bin's rate bound, or their sum, is not a
    /// finite non-negative number.
    BoundNotFinite {
        /// Defective cells when the failure occurred.
        defects: u32,
    },
}

impl fmt::Display for StressFailure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoOperatingPoint { defects } => {
                write!(
                    f,
                    "the stress has no operating point with {defects} defects"
                )
            }
            Self::FalseMonotonicity { defects, cell } => write!(
                f,
                "the rate of cell {cell} is above its temperature bin's bound with {defects} \
                 defects: the law's monotonicity declaration is false"
            ),
            Self::TieAtBreakpoint { defects } => write!(
                f,
                "an event tied with the previous one at {defects} defects and cannot be moved \
                 inside the stress segment"
            ),
            Self::BoundNotFinite { defects } => write!(
                f,
                "a temperature bin's rate bound is not finite with {defects} defects"
            ),
        }
    }
}

impl std::error::Error for StressFailure {}

/// Why
/// [`Problem::with_binned_selection`](super::Problem::with_binned_selection)
/// refused a problem: the binned selection runs only on case (b) of
/// `docs/design/m10-events.md` (section 5.6), and every other problem keeps
/// its own path.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BinnedRefusal {
    /// No per-cell temperature field, or a uniform one: nothing to bin.
    UniformTemperature,
    /// The law declares
    /// [`TemperatureScaling::Arrhenius`](crate::kinetics::TemperatureScaling::Arrhenius):
    /// it is on the shared clock already and is not run as a `General` law.
    ArrheniusLaw,
    /// The law does not declare
    /// [`GenerationRate::monotone_in_temperature`](crate::kinetics::GenerationRate::monotone_in_temperature),
    /// so no bin bound holds.
    NotMonotone,
    /// The stress is not piecewise constant (a ramp).
    NotPiecewiseConstant,
    /// The stress is not state-dependent: its path refreshes per segment,
    /// not per event, already.
    NotStateDependent,
    /// Joule feedback is set
    /// ([`Problem::with_joule_feedback`](super::Problem::with_joule_feedback)):
    /// a heat solve moves `T_i`, so the bins are not static.
    JouleFeedback,
    /// A refresh tolerance `δ > 0` is set
    /// ([`Problem::with_refresh_tolerance`](super::Problem::with_refresh_tolerance)),
    /// an approximation of the per-cell path that the exact method does not
    /// reproduce.
    RefreshTolerance,
    /// A non-uniform dielectric field map
    /// ([`Problem::with_fields`](super::Problem::with_fields)). A uniform
    /// map, with or without conductor cells, is accepted.
    NonUniformField,
}

impl fmt::Display for BinnedRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::UniformTemperature => "no non-uniform temperature field to bin",
            Self::ArrheniusLaw => "the law has an Arrhenius temperature scaling",
            Self::NotMonotone => "the law does not declare a rate monotone in temperature",
            Self::NotPiecewiseConstant => "the stress is not piecewise constant",
            Self::NotStateDependent => "the stress is not state-dependent",
            Self::JouleFeedback => "Joule feedback is set",
            Self::RefreshTolerance => "a refresh tolerance above zero is set",
            Self::NonUniformField => "the field map is not uniform",
        })
    }
}

/// Why a [`Problem`](super::Problem), a [`run`](super::run) or a
/// [`run_quantiles`](super::run_quantiles) was refused.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum IntegratorError {
    /// The stress's drive lacks an entry the law reads
    /// ([`crate::kinetics::DriveKind::check`], run once up front).
    MissingDrive(MissingDrive),
    /// The next-reaction path needs a piecewise-constant drive, and the
    /// stress is not.
    NotPiecewiseConstant,
    /// The sample indices `first .. first + count` go past `u32::MAX`.
    TooManySamples {
        /// First sample index.
        first: u32,
        /// Number of samples asked for.
        count: u64,
    },
    /// The temperature field does not have one entry per lattice cell.
    TemperatureCount {
        /// Cells in the lattice.
        expected: usize,
        /// Entries given.
        found: usize,
    },
    /// A temperature (K) is not finite and positive. `cell` is `None` for
    /// the stress's own temperature, the reference of the shared clock.
    BadTemperature {
        /// The cell, or `None` for the reference.
        cell: Option<u32>,
        /// The value.
        value: f64,
    },
    /// The Arrhenius weight of a cell overflows to infinity or underflows
    /// to zero: its temperature is too far from the reference for `f64`.
    WeightOutOfRange {
        /// The cell.
        cell: u32,
        /// Its temperature, K.
        temperature: f64,
    },
    /// The law declares no temperature scaling, the temperature is not
    /// uniform, and the stress is state-dependent but not piecewise constant.
    /// [`Problem::new`](super::Problem::new) already refuses such a stress
    /// with [`IntegratorError::NotPiecewiseConstant`], so this is a guard
    /// that [`Problem::with_temperatures`](super::Problem::with_temperatures)
    /// does not reach today. A ramp ([`Path::PerCellTimeChange`], issue #173)
    /// and a state-dependent stress ([`Path::PerCellHazards`], issue #180)
    /// are both accepted.
    NonUniformTemperature,
    /// The field map does not have one entry per lattice cell.
    FieldCount {
        /// Cells in the lattice.
        expected: usize,
        /// Entries given.
        found: usize,
    },
    /// A cell field (V/m) is not finite and positive, or `cell` is `None`
    /// and the stress's own field at `t = 0`, the reference `E_ref`, is not
    /// set (`value` is NaN then) or not finite and positive.
    BadField {
        /// The cell, or `None` for the reference.
        cell: Option<u32>,
        /// The value.
        value: f64,
    },
    /// The weight `h_E,i · h_T,i` of a dielectric cell overflows to
    /// infinity or underflows to zero: its field is too far from `E_ref`
    /// for `f64` (with its temperature weight, if any).
    FieldWeightOutOfRange {
        /// The cell.
        cell: u32,
        /// Its field, V/m.
        field: f64,
    },
    /// The law declares no power-law field scaling (or is not separable),
    /// the dielectric field is not uniform, and the stress is
    /// state-dependent or not piecewise constant. The field sibling of
    /// [`IntegratorError::NonUniformTemperature`]; not approximated.
    NonUniformField,
    /// A field map that is not a no-op (a conductor cell, a non-uniform
    /// dielectric field, or a uniform one off `E_ref`) on
    /// [`Path::PerCellTimeChange`], which reads only the temperatures and
    /// would drop it. Refused whichever of
    /// [`Problem::with_fields`](super::Problem::with_fields) and
    /// [`Problem::with_temperatures`](super::Problem::with_temperatures) is
    /// called last (module documentation, "Per-cell field").
    FieldOnPerCellTimeChange,
    /// The refresh tolerance of
    /// [`Problem::with_refresh_tolerance`](super::Problem::with_refresh_tolerance)
    /// is not finite and non-negative.
    BadRefreshTolerance(f64),
    /// [`Problem::with_joule_feedback`](super::Problem::with_joule_feedback)
    /// was called without a temperature field
    /// ([`Problem::with_temperatures`](super::Problem::with_temperatures)) to
    /// start from.
    FeedbackNeedsTemperatures,
    /// The power threshold `epsilon_P` of
    /// [`Problem::with_joule_feedback`](super::Problem::with_joule_feedback)
    /// is not finite and non-negative.
    BadPowerThreshold(f64),
    /// The closed form of
    /// [`Problem::with_cumulative`](super::Problem::with_cumulative)
    /// disagrees with the quadrature of the shared clock (the stress's drive
    /// at
    /// [`Problem::reference_temperature`](super::Problem::reference_temperature),
    /// with the field scaled by `E_u / E_ref` under a uniform field map) by
    /// more than [`CUMULATIVE_REL_TOL`](super::CUMULATIVE_REL_TOL) at a probe
    /// time of [`run`](super::run): it was most likely written for another
    /// temperature or field.
    CumulativeReference {
        /// The temperature, K, at which the closed form must be `Γ`;
        /// `None` without a temperature field (the stress's own).
        expected_k: Option<f64>,
        /// The factor on the stress's field at which the closed form must
        /// be `Γ`: `E_u / E_ref` under a uniform field map, else `1`.
        field_scale: f64,
        /// The largest `|Γ_closed − Γ_quad| / max(|Γ_closed|, |Γ_quad|)`
        /// over the probes (NaN if the closed form is NaN or infinite where
        /// the quadrature is finite).
        relative_error: f64,
    },
    /// [`Problem::with_binned_selection`](super::Problem::with_binned_selection)
    /// refused the problem, or a later builder call made it a case the binned
    /// selection does not cover.
    BinnedSelection(BinnedRefusal),
    /// The initial-defect input of
    /// [`Problem::with_initial_defects`](super::Problem::with_initial_defects)
    /// was refused
    /// ([`InitialDefects::validate`](crate::initial_defects::InitialDefects::validate)).
    InitialDefects(InitialDefectsError),
    /// A non-empty initial-defect input on a path that does not start from
    /// seeded cells: only [`Path::TimeChange`] and [`Path::NextReaction`] do.
    /// Refused whichever of the builder calls that picks the path comes last.
    InitialDefectsPath(Path),
    /// [`Problem::with_cell_drives`](super::Problem::with_cell_drives) was
    /// given the wrong number of drives.
    CellDriveCount {
        /// Cells in the lattice.
        expected: usize,
        /// Drives given.
        found: usize,
    },
    /// An entry of a cell drive is not finite, or a field, flux or energy is
    /// negative.
    BadCellDrive {
        /// The cell.
        cell: u32,
    },
    /// A cell drive sets an entry (field, voltage, current density, flux or
    /// energy) that the first cell does not, or the reverse.
    CellDriveEntries {
        /// The cell.
        cell: u32,
    },
    /// A per-cell drive map and a per-cell field map
    /// ([`Problem::with_fields`](super::Problem::with_fields)) on one
    /// problem: both set the field.
    CellDrivesWithFields,
    /// A per-cell drive map under a stress that is not constant in time (it
    /// has a breakpoint or depends on the defects): the map holds the drive
    /// of a static stress.
    CellDrivesStress,
    /// A non-uniform per-cell drive map on a path that cannot take it
    /// ([`Path::PerCellTimeChange`], [`Path::BinnedHazards`]).
    CellDrivesPath(Path),
    /// [`Problem::with_cell_weights`](super::Problem::with_cell_weights)
    /// was given the wrong number of weights.
    CellWeightCount {
        /// Cells in the lattice.
        expected: usize,
        /// Weights given.
        found: usize,
    },
    /// A per-cell hazard weight is not finite and positive.
    BadCellWeight {
        /// The cell.
        cell: u32,
        /// The value.
        value: f64,
    },
    /// A per-cell hazard weight map that is not all `1` under a stress that
    /// is not piecewise constant (a ramp): [`Path::PerCellHazards`], the only
    /// path that reads a weight per cell, needs a drive that is constant
    /// between breakpoints.
    CellWeightsStress,
    /// A per-cell hazard weight map that is not all `1` on a path that cannot
    /// take it ([`Path::PerCellTimeChange`], [`Path::BinnedHazards`]).
    CellWeightsPath(Path),
    /// The quantile sketch of
    /// [`run_quantiles`](super::run_quantiles) refused its input: a capacity
    /// that is odd or below 2, or a `t_BD` that is not finite, which no
    /// integration path produces.
    Quantile(StreamingQuantileError),
}

impl fmt::Display for IntegratorError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingDrive(m) => write!(f, "{m}"),
            Self::NotPiecewiseConstant => f.write_str(
                "the next-reaction path needs a stress that is constant between breakpoints",
            ),
            Self::TooManySamples { first, count } => TooManySamples {
                first: *first,
                count: *count,
            }
            .fmt(f),
            Self::TemperatureCount { expected, found } => {
                write!(f, "{found} temperatures for {expected} cells")
            }
            Self::BadTemperature {
                cell: Some(c),
                value,
            } => {
                write!(
                    f,
                    "temperature {value} K of cell {c} is not finite and positive"
                )
            }
            Self::BadTemperature { cell: None, value } => write!(
                f,
                "reference temperature {value} K of the stress is not finite and positive"
            ),
            Self::WeightOutOfRange { cell, temperature } => write!(
                f,
                "Arrhenius weight of cell {cell} at {temperature} K is outside the range of f64"
            ),
            Self::NonUniformTemperature => f.write_str(
                "a law without a temperature scaling under a non-uniform temperature needs a \
                 stress that is not state-dependent unless it is piecewise constant",
            ),
            Self::FieldCount { expected, found } => {
                write!(f, "{found} fields for {expected} cells")
            }
            Self::BadField {
                cell: Some(c),
                value,
            } => write!(
                f,
                "field {value} V/m of cell {c} is not finite and positive"
            ),
            Self::BadField { cell: None, value } => write!(
                f,
                "reference field {value} V/m of the stress is not set or not finite and positive"
            ),
            Self::FieldWeightOutOfRange { cell, field } => write!(
                f,
                "field weight of cell {cell} at {field} V/m is outside the range of f64"
            ),
            Self::NonUniformField => f.write_str(
                "a law without a power-law field scaling under a non-uniform field needs a \
                 piecewise-constant stress that is not state-dependent",
            ),
            Self::FieldOnPerCellTimeChange => f.write_str(
                "the per-cell time change (a law without a temperature scaling under a \
                 non-uniform temperature and a ramp) takes no conductor cells and no field \
                 other than a uniform one at the stress's field at t = 0",
            ),
            Self::BadRefreshTolerance(d) => {
                write!(f, "refresh tolerance {d} is not finite and non-negative")
            }
            Self::FeedbackNeedsTemperatures => f.write_str(
                "Joule feedback starts from a temperature field: call with_temperatures first",
            ),
            Self::BadPowerThreshold(e) => {
                write!(f, "power threshold {e} is not finite and non-negative")
            }
            Self::CumulativeReference {
                expected_k,
                field_scale,
                relative_error,
            } => {
                f.write_str("the closed-form cumulative rate is not the shared clock's (")?;
                match expected_k {
                    Some(t) => write!(f, "reference temperature {t} K")?,
                    None => f.write_str("the stress's temperature")?,
                }
                write!(
                    f,
                    ", field scaled by {field_scale}; relative error {relative_error:e} \
                     against quadrature)"
                )
            }
            Self::BinnedSelection(r) => write!(f, "binned selection refused: {r}"),
            Self::InitialDefects(e) => write!(f, "initial defects refused: {e}"),
            Self::InitialDefectsPath(p) => write!(
                f,
                "initial defects are not supported on the {p:?} path (only TimeChange and \
                 NextReaction start from seeded cells)"
            ),
            Self::CellDriveCount { expected, found } => {
                write!(f, "{found} cell drives for {expected} cells")
            }
            Self::BadCellDrive { cell } => write!(
                f,
                "the drive of cell {cell} has an entry that is not finite, or a negative \
                 field, flux or energy"
            ),
            Self::CellDriveEntries { cell } => write!(
                f,
                "cell {cell} sets a different set of drive entries than cell 0"
            ),
            Self::CellDrivesWithFields => f.write_str(
                "a per-cell drive map and a per-cell field map both set the field: use one",
            ),
            Self::CellDrivesStress => f.write_str(
                "a per-cell drive map needs a stress that is constant in time and does not \
                 depend on the defects",
            ),
            Self::CellDrivesPath(p) => write!(
                f,
                "a non-uniform per-cell drive map is not supported on the {p:?} path"
            ),
            Self::CellWeightCount { expected, found } => {
                write!(f, "{found} cell weights for {expected} cells")
            }
            Self::BadCellWeight { cell, value } => write!(
                f,
                "hazard weight {value} of cell {cell} is not finite and positive"
            ),
            Self::CellWeightsStress => f.write_str(
                "a per-cell hazard weight map that is not all 1 needs a stress that is \
                 constant between breakpoints",
            ),
            Self::CellWeightsPath(p) => write!(
                f,
                "a per-cell hazard weight map that is not all 1 is not supported on the {p:?} path"
            ),
            Self::Quantile(e) => write!(f, "streaming quantile sketch refused: {e}"),
        }
    }
}

impl std::error::Error for IntegratorError {}

impl From<MissingDrive> for IntegratorError {
    fn from(m: MissingDrive) -> Self {
        Self::MissingDrive(m)
    }
}

//! Absorbed dose to a starting defect population (M2 generation, M4 leakage).
//!
//! Ionizing radiation leaves traps in an oxide. This module turns an absorbed
//! dose per layer (gray) into a trap density (m^-3) and hands it to the
//! initial-defect input of [`crate::initial_defects`], so the percolation and
//! integrator runs start from it. The dose is a plain input: nothing here
//! couples to a transport run. A dose per voxel can be read from a `lindhard`
//! damage export (last section).
//!
//! # Model
//!
//! For a layer with absorbed dose `D` (Gy), oxide field `E` (V/m) during the
//! irradiation and a yield `y` (m^-3 Gy^-1), the generated density is
//!
//! ```text
//! n = D * y * f(E) * (1 - a)
//! ```
//!
//! where `f(E)` is a relative field dependence of the yield
//! ([`FieldYield`], 1 when none is given) and `a` in `[0, 1]` is the anneal
//! fraction that removes part of the generated population. The density is
//! linear in the dose, which is the form the radiation-induced leakage
//! literature reports for the trap density (see
//! `docs/literature/radiation-sio2.md`; Eq. 12 of Zebrev et al. 2017 is linear in dose before its dose-rate tunnel-anneal term).
//!
//! # SiO2 preset and what is still the caller's
//!
//! [`Yield::sio2`] is a preset built from two read sources
//! (`docs/literature/radiation-sio2.md`):
//!
//! * the pair generation density per unit dose, 8.1e12 pairs cm^-3 rad(SiO2)^-1
//!   (Oldham and McLean 2003, from a pair creation energy of 17 +- 1 eV),
//!   converted to SI as [`SIO2_PAIRS_PER_GY`];
//! * the field dependence of the surviving hole fraction, the saturating form
//!   `eta(E) = eta0 + (E/E0)/(1 + E/E0) (1 - eta0)` of Zebrev et al. 2017
//!   (their Eq. 13), which rises with the field. Its constants (`eta0` = 0.05,
//!   `E0` = 0.15 MV/cm) are that paper's **fit** to 400 to 500 nm isolation
//!   oxides and are carried as such ([`sio2_eta0`], [`sio2_e0`]).
//!
//! The hole-trapping efficiency `F_ot` (the fraction of surviving holes that
//! end up in deep traps) is a fit to each device in the same paper (0.02 to
//! 0.09), so it has no preset: the caller passes it as a [`Parameter`] and
//! its source says whether it is cited or `assumed`.
//!
//! **Thickness.** The trapped sheet density of the same paper (its Eq. 12) is
//! proportional to the oxide thickness, which is the volume density used here
//! times the thickness. The density is therefore thickness independent, and no
//! thickness factor is applied.
//!
//! **Anneal.** The anneal fraction stays a caller input in `[0, 1]`. Oldham
//! and McLean describe trapped-hole annealing as linear in log time with a
//! complex dependence on time, temperature and field, and as partly
//! compensation rather than removal, so they give no single fraction; none is
//! built in.
//!
//! A material without a read yield has no preset. A layer with a non-zero
//! dose and no yield is refused with [`RadiationError::NoYield`] instead of
//! being defaulted.
//!
//! # Zero dose
//!
//! A dose of exactly zero gives a density of exactly `0.0` (not a small
//! number), whatever the yield, field and anneal, so the resulting
//! [`InitialDefects`] seeds nothing and the run is bit-identical to one with
//! no radiation input (the property of [`InitialDefects`] tested in #398).
//!
//! # Leakage and breakdown
//!
//! The generated cells enter the trap-assisted tunnelling and the
//! percolation path through [`InitialDefects`]; no new conduction mechanism
//! and no new random-number stream is added.
//!
//! # Dose from a `lindhard` damage export
//!
//! [`damage_export_dose`] turns a `lindhard::tally::VoxelReport` that carries
//! a target mass per voxel (`# damage export v2`; the decision is
//! `docs/design/shared-blocks.md`, section 12.2) into an absorbed dose per
//! listed voxel, on the report's own grid. The file is read by the reference
//! reader, `VoxelReport::read_export_csv`, which [`read_damage_export`]
//! wraps: no second CSV parser is written here. For a voxel with deposited
//! energy `E` (eV, the sum of the `electronic_ev`, `lattice_ev` and `rest_ev`
//! channels) and target mass `m` (kg),
//!
//! ```text
//! D = (E * J_PER_EV) / m
//! ```
//!
//! in that order: multiply, then divide. `J_PER_EV` is the exact
//! [`crate::constants::ELEMENTARY_CHARGE`]. [`read_damage_export`] returns
//! one provenance record for the whole export, including the seed and input
//! hash. Keep that record with any [`VoxelDose`] rows you pass downstream
//! so they can be traced to the source file.
//!
//! Every channel and their sum must be finite and non-negative on every
//! listed row, zero-mass rows included, and in the out-of-grid `outside`
//! channels. A row without a mass is refused: the mass is the producer's to
//! give, being geometry this module lacks, and nothing is assumed in its
//! place. A row with mass `0` lies inside the grid and wholly outside the
//! target: it gets no dose and no division, and its energy is counted once
//! in the total, with the three `outside` channels.
//!
//! The result is a dose per voxel of the **export's** grid.
//!
//! # Dose per lattice layer
//!
//! [`film_layer_doses`] maps those voxels onto the layers of a [`Lattice`].
//! The caller gives the film top as an absolute `x` coordinate (m) in the
//! export's frame. The export's `x` increases with frenkel's `z`, so the film
//! is `[top, top + thickness]` and layer 0, at the top electrode, starts at
//! `top`. The thickness is divided into the lattice's layer count.
//!
//! Each positive-mass voxel gives each layer the fraction of its **depth**
//! that overlaps the layer, of both its energy and its mass. A layer's dose
//! is its summed joules over its summed kilograms, taken over every lateral
//! cell of the export: lateral variation is averaged out, and the split
//! assumes that density and energy deposition are uniform within a voxel.
//! The grid's `y` and `z` extents are not compared with the lattice's area.
//!
//! A film or layer edge within [`EDGE_TOLERANCE`] voxel spacings of a voxel
//! edge is taken to be on it, so that rounding of the coordinates neither
//! refuses an exactly aligned film nor gives a layer a sliver of its
//! neighbour voxel. The layer energies and masses add up to the in-film
//! fractions of the positive-mass rows to within a relative `1e-12` plus the
//! effect of that snapping.
//!
//! Resampling to a laterally resolved lattice is not done here.

use std::fmt;

use lindhard::tally::{ExportProvenance, VoxelCell, VoxelReport, VoxelTallyError, VoxelTallyGrid};

use crate::initial_defects::{DefectKind, InitialDefects};
use crate::lattice::Lattice;
use crate::numerics::CompensatedSum;
use crate::parameter::{Parameter, Source};

/// The unit of a yield: generated traps per cubic metre per gray.
pub const YIELD_UNIT: &str = "m^-3 Gy^-1";

/// Electron-hole pairs generated per cubic metre per gray in SiO2:
/// 8.1e12 pairs cm^-3 rad(SiO2)^-1 (Oldham and McLean, IEEE Trans. Nucl. Sci.
/// 50(3), 483, 2003, from a pair creation energy of 17 +- 1 eV), with
/// 1 Gy = 100 rad and 1 cm^-3 = 1e6 m^-3.
pub const SIO2_PAIRS_PER_GY: f64 = 8.1e12 * 100.0 * 1.0e6;

/// `eta0` of the SiO2 hole-survival fit, 0.05 (Zebrev et al., 2017, Eq. 13; a
/// fit to 400 to 500 nm isolation oxides, not a measured constant).
#[must_use]
pub const fn sio2_eta0() -> f64 {
    0.05
}

/// `E0` of the SiO2 hole-survival fit, 0.15 MV/cm = 1.5e7 V/m (same source and
/// caveat as [`sio2_eta0`]).
#[must_use]
pub const fn sio2_e0() -> f64 {
    1.5e7
}

/// A relative field dependence of the yield: a table of
/// `(field in V/m, relative yield)` points, linearly interpolated.
///
/// The table is the caller's data (cite it in the provenance table). A field
/// outside the table is refused, not extrapolated.
#[derive(Debug, Clone, PartialEq)]
pub struct FieldYield {
    shape: FieldShape,
}

#[derive(Debug, Clone, PartialEq)]
enum FieldShape {
    Table(Vec<(f64, f64)>),
    /// `eta0 + (E/E0)/(1 + E/E0) (1 - eta0)`.
    Saturating {
        eta0: f64,
        e0: f64,
    },
}

impl FieldYield {
    /// Builds the table.
    ///
    /// # Errors
    ///
    /// [`RadiationError::BadFieldTable`] unless there are at least two points,
    /// every value is finite, the fields strictly increase and every relative
    /// yield is non-negative.
    pub fn new(points: Vec<(f64, f64)>) -> Result<Self, RadiationError> {
        let ok = points.len() >= 2
            && points
                .iter()
                .all(|&(e, f)| e.is_finite() && f.is_finite() && f >= 0.0)
            && points.windows(2).all(|w| w[0].0 < w[1].0);
        if ok {
            Ok(Self {
                shape: FieldShape::Table(points),
            })
        } else {
            Err(RadiationError::BadFieldTable)
        }
    }

    /// The saturating hole-survival form of Zebrev et al. 2017, Eq. 13:
    /// `eta0 + (E/E0)/(1 + E/E0) (1 - eta0)` (V/m).
    ///
    /// # Errors
    ///
    /// [`RadiationError::BadFieldTable`] unless `eta0` is in `[0, 1]` and
    /// `e0` is finite and positive.
    pub fn saturating(eta0: f64, e0: f64) -> Result<Self, RadiationError> {
        if (0.0..=1.0).contains(&eta0) && e0.is_finite() && e0 > 0.0 {
            Ok(Self {
                shape: FieldShape::Saturating { eta0, e0 },
            })
        } else {
            Err(RadiationError::BadFieldTable)
        }
    }

    /// The relative yield at `field` (V/m).
    ///
    /// # Errors
    ///
    /// [`RadiationError::FieldOutsideTable`] if `field` is not finite or lies
    /// outside the table (a table only; the saturating form accepts any finite
    /// non-negative field).
    pub fn at(&self, field: f64) -> Result<f64, RadiationError> {
        let points = match &self.shape {
            FieldShape::Table(p) => p,
            FieldShape::Saturating { eta0, e0 } => {
                if !(field.is_finite() && field >= 0.0) {
                    return Err(RadiationError::FieldOutsideTable {
                        field,
                        lo: 0.0,
                        hi: f64::INFINITY,
                    });
                }
                let x = field / e0;
                return Ok(eta0 + x / (1.0 + x) * (1.0 - eta0));
            }
        };
        let (lo, hi) = (points[0].0, points[points.len() - 1].0);
        if !(field.is_finite() && field >= lo && field <= hi) {
            return Err(RadiationError::FieldOutsideTable { field, lo, hi });
        }
        let i = points
            .partition_point(|p| p.0 <= field)
            .clamp(1, points.len() - 1);
        let ((e0, f0), (e1, f1)) = (points[i - 1], points[i]);
        Ok(f0 + (f1 - f0) * (field - e0) / (e1 - e0))
    }
}

/// The yield of one material: generated traps per gray and an optional field
/// dependence.
#[derive(Debug, Clone, PartialEq)]
pub struct Yield {
    per_gy: Parameter,
    field: Option<FieldYield>,
}

impl Yield {
    /// A yield `per_gy` in [`YIELD_UNIT`], with no field dependence.
    ///
    /// # Errors
    ///
    /// [`RadiationError::BadYield`] if the unit is not [`YIELD_UNIT`] or the
    /// value is negative.
    pub fn new(per_gy: Parameter) -> Result<Self, RadiationError> {
        if per_gy.unit() != YIELD_UNIT || per_gy.value() < 0.0 {
            return Err(RadiationError::BadYield);
        }
        Ok(Self {
            per_gy,
            field: None,
        })
    }

    /// The SiO2 preset: the read pair generation density
    /// ([`SIO2_PAIRS_PER_GY`]) times the caller's hole-trapping efficiency
    /// `trapping` (a dimensionless [`Parameter`] in `[0, 1]`, unit `"1"`), with
    /// the hole-survival field dependence of Zebrev et al. 2017 (Eq. 13). The
    /// yield is `assumed` when `trapping` is, and formula-derived otherwise.
    ///
    /// # Errors
    ///
    /// [`RadiationError::BadYield`] if `trapping` is not in `[0, 1]` or its
    /// unit is not `"1"`.
    pub fn sio2(trapping: &Parameter) -> Result<Self, RadiationError> {
        let f = trapping.value();
        if trapping.unit() != "1" || !(0.0..=1.0).contains(&f) {
            return Err(RadiationError::BadYield);
        }
        let field = FieldYield::saturating(sio2_eta0(), sio2_e0())?;
        // A cited trapping efficiency gives a formula-derived yield; an
        // assumed one keeps the yield assumed.
        let source = match trapping.source() {
            Source::Assumed => Source::Assumed,
            _ => Source::Formula(
                "docs/literature/radiation-sio2.md: pair generation density times trapping \
                 efficiency (Zebrev et al. 2017, Eq. 12)",
            ),
        };
        let per_gy = Parameter::new(SIO2_PAIRS_PER_GY * f, YIELD_UNIT, source, None);
        Ok(Self::new(per_gy)?.with_field(field))
    }

    /// Adds a field dependence.
    #[must_use]
    pub fn with_field(mut self, field: FieldYield) -> Self {
        self.field = Some(field);
        self
    }

    /// The yield parameter, with its source.
    #[must_use]
    pub const fn per_gy(&self) -> &Parameter {
        &self.per_gy
    }
}

/// One layer's radiation input.
#[derive(Debug, Clone, PartialEq)]
pub struct LayerDose {
    /// Absorbed dose, Gy (finite, non-negative).
    pub dose_gy: f64,
    /// Oxide field during the irradiation, V/m. Used only when the yield has
    /// a field dependence.
    pub field: f64,
    /// The yield of the layer's material; `None` where none is known.
    pub yield_: Option<Yield>,
}

/// Why a radiation input was refused.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RadiationError {
    /// A dose is not finite and non-negative.
    BadDose {
        /// The layer.
        layer: usize,
        /// The value, Gy.
        value: f64,
    },
    /// A layer has a non-zero dose and no yield. There is no default.
    NoYield {
        /// The layer.
        layer: usize,
    },
    /// A yield has the wrong unit or a negative value.
    BadYield,
    /// The anneal fraction is not in `[0, 1]`.
    BadAnneal(f64),
    /// A field table is too short, not increasing, or has a bad value.
    BadFieldTable,
    /// The field lies outside the table of the field dependence.
    FieldOutsideTable {
        /// The field, V/m.
        field: f64,
        /// Lowest tabulated field.
        lo: f64,
        /// Highest tabulated field.
        hi: f64,
    },
}

impl fmt::Display for RadiationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::BadDose { layer, value } => write!(
                f,
                "dose {value} Gy in layer {layer} is not finite and non-negative"
            ),
            Self::NoYield { layer } => write!(
                f,
                "layer {layer} has a non-zero dose and no yield; there is no default"
            ),
            Self::BadYield => write!(f, "a yield must be non-negative and in {YIELD_UNIT}"),
            Self::BadAnneal(a) => write!(f, "anneal fraction {a} is not in [0, 1]"),
            Self::BadFieldTable => write!(
                f,
                "a field table needs two or more finite points with increasing fields \
                 and non-negative yields"
            ),
            Self::FieldOutsideTable { field, lo, hi } => write!(
                f,
                "field {field} V/m is outside the tabulated range {lo} to {hi} V/m"
            ),
        }
    }
}

impl std::error::Error for RadiationError {}

/// The generated trap density (m^-3) of one layer.
///
/// `anneal` is the fraction removed, in `[0, 1]`. A dose of exactly zero
/// gives exactly `0.0`.
///
/// # Errors
///
/// [`RadiationError::BadDose`] (reported for layer 0), [`RadiationError::BadAnneal`]
/// or [`RadiationError::FieldOutsideTable`].
pub fn density(dose_gy: f64, field: f64, y: &Yield, anneal: f64) -> Result<f64, RadiationError> {
    if !(dose_gy.is_finite() && dose_gy >= 0.0) {
        return Err(RadiationError::BadDose {
            layer: 0,
            value: dose_gy,
        });
    }
    if !(0.0..=1.0).contains(&anneal) {
        return Err(RadiationError::BadAnneal(anneal));
    }
    if dose_gy == 0.0 {
        return Ok(0.0);
    }
    let rel = match &y.field {
        Some(t) => t.at(field)?,
        None => 1.0,
    };
    Ok(dose_gy * y.per_gy.value() * rel * (1.0 - anneal))
}

/// The per-layer initial-defect input of a stack of irradiated layers, layer 0
/// at the top electrode (as [`InitialDefects::by_layer`]).
///
/// # Errors
///
/// [`RadiationError`] for a bad dose, a non-zero dose with no yield, a field
/// outside a table, or an anneal outside `[0, 1]`.
pub fn initial_defects(
    kind: DefectKind,
    layers: &[LayerDose],
    anneal: f64,
) -> Result<InitialDefects, RadiationError> {
    if !(0.0..=1.0).contains(&anneal) {
        return Err(RadiationError::BadAnneal(anneal));
    }
    let mut densities = Vec::with_capacity(layers.len());
    for (layer, l) in layers.iter().enumerate() {
        if !(l.dose_gy.is_finite() && l.dose_gy >= 0.0) {
            return Err(RadiationError::BadDose {
                layer,
                value: l.dose_gy,
            });
        }
        let n = match &l.yield_ {
            Some(y) => density(l.dose_gy, l.field, y, anneal)?,
            None if l.dose_gy == 0.0 => 0.0,
            None => return Err(RadiationError::NoYield { layer }),
        };
        densities.push(n);
    }
    Ok(InitialDefects::by_layer(kind, densities))
}

/// Joules per electronvolt: the exact [`crate::constants::ELEMENTARY_CHARGE`]
/// (`lindhard::units::J_PER_EV`).
const J_PER_EV: f64 = crate::constants::ELEMENTARY_CHARGE.value();

/// Absorbed dose of one listed voxel of a damage export.
#[derive(Debug, Clone, PartialEq)]
pub struct VoxelDose {
    /// The voxel's indices `[i, j, k]` on the grid of [`DamageExportDose::grid`].
    pub index: [usize; 3],
    /// Energy deposited in the voxel, eV: the sum of the three channels.
    pub deposited_ev: f64,
    /// Target mass inside the voxel, kg (positive).
    pub mass_kg: f64,
    /// Absorbed dose, Gy: `(deposited_ev * J_PER_EV) / mass_kg`, in that order.
    pub dose_gy: f64,
}

/// The per-voxel absorbed dose of a `# damage export v2` report, on its own
/// grid. See the [module docs](self#dose-from-a-lindhard-damage-export).
#[derive(Debug, Clone, PartialEq)]
pub struct DamageExportDose {
    /// The grid of the report, which [`Self::doses`] refer to.
    pub grid: VoxelTallyGrid,
    /// One entry per listed voxel with positive mass, in the report's order.
    /// A listed voxel with zero mass has none.
    pub doses: Vec<VoxelDose>,
    /// Energy deposited in the listed rows (zero-mass rows included) and in
    /// the three out-of-grid `outside` channels, eV, each counted once: the
    /// rows in report order, then `outside`.
    pub total_ev: f64,
}

/// An energy channel of a damage-export row.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EnergyChannel {
    /// `electronic_ev`.
    Electronic,
    /// `lattice_ev`.
    Lattice,
    /// `rest_ev`.
    Rest,
    /// `deposited_ev`, the sum of the three.
    Deposited,
}

impl fmt::Display for EnergyChannel {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Electronic => "electronic_ev",
            Self::Lattice => "lattice_ev",
            Self::Rest => "rest_ev",
            Self::Deposited => "deposited_ev",
        })
    }
}

/// Why a damage export could not be turned into doses.
#[derive(Debug, Clone, PartialEq)]
pub enum DoseConversionError {
    /// An energy channel, or the row's `deposited_ev` sum, is negative or not
    /// finite. `index` is `None` for the out-of-grid `outside` channels.
    BadEnergy {
        /// The voxel.
        index: Option<[usize; 3]>,
        /// The channel.
        channel: EnergyChannel,
        /// The value, eV.
        value: f64,
    },
    /// A listed row has no `mass_kg`. Nothing is assumed in its place.
    MissingMass {
        /// The voxel.
        index: [usize; 3],
    },
    /// A listed row's `mass_kg` is negative or not finite.
    BadMass {
        /// The voxel.
        index: [usize; 3],
        /// The value, kg.
        mass_kg: f64,
    },
    /// `(deposited_ev * J_PER_EV) / mass_kg` is not finite and non-negative:
    /// the quotient overflows binary64.
    DoseOverflow {
        /// The voxel.
        index: [usize; 3],
        /// The quotient, Gy.
        dose_gy: f64,
    },
    /// The energy total of the listed rows and the `outside` channels is not
    /// finite.
    TotalOverflow {
        /// The total, eV.
        total_ev: f64,
    },
    /// The reader refused the file: not a `# damage export v2` file, another
    /// version, or a malformed one.
    Read(VoxelTallyError),
}

impl fmt::Display for DoseConversionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::BadEnergy {
                index,
                channel,
                value,
            } => match index {
                Some([i, j, k]) => write!(
                    f,
                    "{channel} energy {value} eV in voxel [{i}, {j}, {k}] is not finite and \
                     non-negative"
                ),
                None => write!(
                    f,
                    "{channel} energy {value} eV outside the grid is not finite and non-negative"
                ),
            },
            Self::MissingMass { index: [i, j, k] } => {
                write!(f, "voxel [{i}, {j}, {k}] has no mass; none is assumed")
            }
            Self::BadMass {
                index: [i, j, k],
                mass_kg,
            } => write!(
                f,
                "mass {mass_kg} kg in voxel [{i}, {j}, {k}] is not finite and non-negative"
            ),
            Self::DoseOverflow {
                index: [i, j, k],
                dose_gy,
            } => write!(
                f,
                "dose {dose_gy} Gy in voxel [{i}, {j}, {k}] is not finite and non-negative"
            ),
            Self::TotalOverflow { total_ev } => {
                write!(f, "energy total {total_ev} eV is not finite")
            }
            Self::Read(e) => write!(f, "cannot read the damage export: {e}"),
        }
    }
}

impl std::error::Error for DoseConversionError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Read(e) => Some(e),
            _ => None,
        }
    }
}

/// The three channels and their sum, checked finite and non-negative.
/// Returns the sum, eV.
fn checked_energy(index: Option<[usize; 3]>, cell: &VoxelCell) -> Result<f64, DoseConversionError> {
    let bad = |channel, value| DoseConversionError::BadEnergy {
        index,
        channel,
        value,
    };
    for (channel, value) in [
        (EnergyChannel::Electronic, cell.electronic_ev),
        (EnergyChannel::Lattice, cell.lattice_ev),
        (EnergyChannel::Rest, cell.rest_ev),
    ] {
        if !(value.is_finite() && value >= 0.0) {
            return Err(bad(channel, value));
        }
    }
    let sum = cell.deposited_ev();
    if !(sum.is_finite() && sum >= 0.0) {
        return Err(bad(EnergyChannel::Deposited, sum));
    }
    Ok(sum)
}

/// The per-voxel absorbed dose of a damage-export report, on its own grid.
///
/// Every listed row is validated before any dose is returned, the
/// out-of-grid `outside` channels first: see the
/// [module docs](self#dose-from-a-lindhard-damage-export).
///
/// # Errors
///
/// [`DoseConversionError`]: for the `outside` channels, or the first row
/// that fails.
pub fn damage_export_dose(report: &VoxelReport) -> Result<DamageExportDose, DoseConversionError> {
    let outside_ev = checked_energy(None, &report.outside)?;
    let mut doses = Vec::with_capacity(report.voxels.len());
    let mut in_grid_ev = 0.0;
    for v in &report.voxels {
        let deposited_ev = checked_energy(Some(v.index), &v.cell)?;
        in_grid_ev += deposited_ev;
        let mass_kg = match v.mass_kg {
            None => return Err(DoseConversionError::MissingMass { index: v.index }),
            Some(m) if !(m.is_finite() && m >= 0.0) => {
                return Err(DoseConversionError::BadMass {
                    index: v.index,
                    mass_kg: m,
                });
            }
            Some(m) => m,
        };
        if mass_kg == 0.0 {
            // Inside the grid and wholly outside the target: no dose, no
            // division. The energy is already counted above.
            continue;
        }
        let dose_gy = (deposited_ev * J_PER_EV) / mass_kg;
        if !(dose_gy.is_finite() && dose_gy >= 0.0) {
            return Err(DoseConversionError::DoseOverflow {
                index: v.index,
                dose_gy,
            });
        }
        doses.push(VoxelDose {
            index: v.index,
            deposited_ev,
            mass_kg,
            dose_gy,
        });
    }
    let total_ev = in_grid_ev + outside_ev;
    if !total_ev.is_finite() {
        return Err(DoseConversionError::TotalOverflow { total_ev });
    }
    Ok(DamageExportDose {
        grid: report.grid,
        doses,
        total_ev,
    })
}

/// Reads a `# damage export v2` file with the reference reader
/// `VoxelReport::read_export_csv` and converts it with [`damage_export_dose`].
///
/// The provenance of the file (producer, engine, seed, input hash) is
/// returned with the doses, so the caller can cite the file.
///
/// # Errors
///
/// [`DoseConversionError::Read`] if the reader refuses the file; otherwise
/// as [`damage_export_dose`].
pub fn read_damage_export(
    text: &str,
) -> Result<(DamageExportDose, ExportProvenance), DoseConversionError> {
    let (report, provenance) =
        VoxelReport::read_export_csv(text).map_err(DoseConversionError::Read)?;
    let dose = damage_export_dose(&report)?;
    Ok((dose, provenance))
}

/// Distance, in voxel spacings, within which a film or layer edge is taken to
/// lie on a voxel edge. It absorbs the rounding of coordinates such as
/// `10 nm + 2 * 2 nm` and is a numerical choice, not a physical constant.
pub const EDGE_TOLERANCE: f64 = 1.0e-9;

/// The energy, mass and absorbed dose of one lattice layer, summed over the
/// lateral extent of a damage export. See
/// [Dose per lattice layer](self#dose-per-lattice-layer).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DepthLayerDose {
    /// Deposited energy in the layer, J.
    pub energy_j: f64,
    /// Target mass in the layer, kg (positive).
    pub mass_kg: f64,
    /// Absorbed dose, Gy: `energy_j / mass_kg`.
    pub dose_gy: f64,
}

/// An edge of the film along the depth axis.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FilmEdge {
    /// The top, at the smaller `x`.
    Top,
    /// The bottom, at the larger `x`.
    Bottom,
}

/// Why the doses of an export could not be mapped onto lattice layers.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum LayerDoseError {
    /// The film top or bottom coordinate is not finite.
    NonFiniteDepth {
        /// The value, m.
        depth_m: f64,
    },
    /// The export's grid does not reach a film edge.
    Uncovered {
        /// The edge.
        edge: FilmEdge,
        /// The film edge, m.
        film_m: f64,
        /// The grid edge on that side, m.
        grid_m: f64,
    },
    /// No positive-mass voxel overlaps the layer.
    EmptyLayer {
        /// The layer, 0 at the top electrode.
        layer: usize,
    },
    /// A layer's energy, mass or dose overflows binary64.
    NotFinite {
        /// The layer.
        layer: usize,
    },
}

impl fmt::Display for LayerDoseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonFiniteDepth { depth_m } => {
                write!(f, "film depth {depth_m} m is not finite")
            }
            Self::Uncovered {
                edge,
                film_m,
                grid_m,
            } => {
                let (edge, verb) = match edge {
                    FilmEdge::Top => ("top", "starts"),
                    FilmEdge::Bottom => ("bottom", "ends"),
                };
                write!(
                    f,
                    "the export grid does not cover the film {edge}: the film {edge} is at \
                     x = {film_m:e} m and the grid {verb} at x = {grid_m:e} m"
                )
            }
            Self::EmptyLayer { layer } => write!(
                f,
                "layer {layer} has zero mass: no positive-mass voxel of the export overlaps it"
            ),
            Self::NotFinite { layer } => {
                write!(f, "the energy, mass or dose of layer {layer} is not finite")
            }
        }
    }
}

impl std::error::Error for LayerDoseError {}

/// One absorbed dose per layer of `lattice`, layer 0 first, from the voxel
/// doses of a damage export. `film_top_m` is the absolute `x` coordinate (m)
/// of the film top in the export's frame. See
/// [Dose per lattice layer](self#dose-per-lattice-layer).
///
/// # Errors
///
/// [`LayerDoseError`] for a non-finite depth, a grid that does not reach both
/// film edges, a layer with zero mass or a sum that overflows.
pub fn film_layer_doses(
    dose: &DamageExportDose,
    film_top_m: f64,
    lattice: &Lattice,
) -> Result<Vec<DepthLayerDose>, LayerDoseError> {
    let thickness = lattice.thickness().value();
    let film_bottom_m = film_top_m + thickness;
    for depth_m in [film_top_m, film_bottom_m] {
        if !depth_m.is_finite() {
            return Err(LayerDoseError::NonFiniteDepth { depth_m });
        }
    }
    let (origin, spacing) = (dose.grid.origin_m()[0], dose.grid.spacing_m()[0]);
    let voxels = dose.grid.dims()[0] as f64;
    // Subtract the common origin before adding nanometre-scale layer offsets.
    // In these coordinates voxel `i` spans [i, i + 1].
    let top_from_origin = film_top_m - origin;
    let edge_in_voxels = |depth_from_top: f64| {
        let u = (top_from_origin + depth_from_top) / spacing;
        if (u - u.round()).abs() <= EDGE_TOLERANCE {
            u.round()
        } else {
            u
        }
    };
    if edge_in_voxels(0.0) < 0.0 {
        return Err(LayerDoseError::Uncovered {
            edge: FilmEdge::Top,
            film_m: film_top_m,
            grid_m: origin,
        });
    }
    if edge_in_voxels(thickness) > voxels {
        return Err(LayerDoseError::Uncovered {
            edge: FilmEdge::Bottom,
            film_m: film_bottom_m,
            grid_m: origin + voxels * spacing,
        });
    }
    let layers = lattice.layers();
    // Shared edges, so the overlaps of adjacent layers add up to the film's.
    let edges: Vec<f64> = (0..=layers)
        .map(|k| edge_in_voxels(thickness * (f64::from(k) / f64::from(layers))))
        .collect();
    let mut sums = vec![(CompensatedSum::default(), CompensatedSum::default()); edges.len() - 1];
    for v in &dose.doses {
        let lo = v.index[0] as f64;
        let hi = lo + 1.0;
        // The first layer that ends below the voxel's upper face.
        let first = edges[1..].partition_point(|&end| end <= lo);
        for (k, (energy, mass)) in sums.iter_mut().enumerate().skip(first) {
            if edges[k] >= hi {
                break;
            }
            let fraction = hi.min(edges[k + 1]) - lo.max(edges[k]);
            if fraction > 0.0 {
                energy.add(fraction * (v.deposited_ev * J_PER_EV));
                mass.add(fraction * v.mass_kg);
            }
        }
    }
    sums.into_iter()
        .enumerate()
        .map(|(layer, (energy, mass))| {
            let (energy_j, mass_kg) = (energy.value(), mass.value());
            if mass_kg == 0.0 {
                return Err(LayerDoseError::EmptyLayer { layer });
            }
            let dose_gy = energy_j / mass_kg;
            if !(energy_j.is_finite() && mass_kg.is_finite() && dose_gy.is_finite()) {
                return Err(LayerDoseError::NotFinite { layer });
            }
            Ok(DepthLayerDose {
                energy_j,
                mass_kg,
                dose_gy,
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use lindhard::tally::{SpeciesDefects, VoxelRecord, VoxelTallyError, EXPORT_FORMAT_VERSION};

    fn y(v: f64) -> Yield {
        Yield::new(Parameter::assumed(v, YIELD_UNIT)).unwrap()
    }

    #[test]
    fn linear_in_dose_and_anneal_removes_the_fraction() {
        let y = y(2.0e20);
        assert_eq!(density(10.0, 0.0, &y, 0.0).unwrap(), 2.0e21);
        assert_eq!(density(10.0, 0.0, &y, 0.25).unwrap(), 1.5e21);
        assert_eq!(density(10.0, 0.0, &y, 1.0).unwrap(), 0.0);
    }

    #[test]
    fn sio2_preset_follows_the_read_pair_density_and_rises_with_field() {
        let f_ot = Parameter::assumed(0.04, "1");
        let y = Yield::sio2(&f_ot).unwrap();
        // 8.1e12 cm^-3 rad^-1 = 8.1e20 m^-3 Gy^-1 pairs.
        assert!((SIO2_PAIRS_PER_GY / 8.1e20 - 1.0).abs() < 1e-12);
        assert_eq!(y.per_gy().source(), Source::Assumed);
        let lo = density(1.0, 1.0e6, &y, 0.0).unwrap();
        let hi = density(1.0, 1.0e8, &y, 0.0).unwrap();
        assert!(hi > lo);
        // At E = E0 the hole fraction is eta0 + (1 - eta0) / 2.
        let at_e0 = density(1.0, sio2_e0(), &y, 0.0).unwrap();
        let want = SIO2_PAIRS_PER_GY * 0.04 * (0.05 + 0.95 / 2.0);
        assert!((at_e0 / want - 1.0).abs() < 1e-12);
        // Zero field leaves eta0; a negative field is refused.
        let zero = density(1.0, 0.0, &y, 0.0).unwrap();
        assert!((zero / (SIO2_PAIRS_PER_GY * 0.04 * 0.05) - 1.0).abs() < 1e-12);
        assert!(density(1.0, -1.0, &y, 0.0).is_err());
        assert_eq!(
            Yield::sio2(&Parameter::assumed(1.5, "1")),
            Err(RadiationError::BadYield)
        );
    }

    #[test]
    fn zero_dose_is_exactly_zero() {
        let y = y(2.0e20);
        assert_eq!(
            density(0.0, 0.0, &y, 0.3).unwrap().to_bits(),
            0.0f64.to_bits()
        );
    }

    #[test]
    fn field_table_interpolates_and_refuses_outside() {
        let t = FieldYield::new(vec![(0.0, 0.0), (1.0e8, 1.0)]).unwrap();
        assert_eq!(t.at(5.0e7).unwrap(), 0.5);
        assert!(t.at(2.0e8).is_err());
        assert!(FieldYield::new(vec![(1.0, 1.0)]).is_err());
        assert!(FieldYield::new(vec![(1.0, 1.0), (1.0, 2.0)]).is_err());
    }

    // Damage export v2: the grid is the one of `lindhard`'s format document.

    fn export_grid() -> VoxelTallyGrid {
        VoxelTallyGrid::new(
            [0.0, -1.0e-8, -1.0e-8],
            [4.0e-9, 1.0e-8, 1.0e-8],
            [10, 2, 2],
        )
        .unwrap()
    }

    fn energies(e: f64, l: f64, r: f64) -> VoxelCell {
        VoxelCell {
            implanted: 0,
            displacements: 0,
            electronic_ev: e,
            lattice_ev: l,
            rest_ev: r,
        }
    }

    fn row(index: [usize; 3], cell: VoxelCell, mass_kg: Option<f64>) -> VoxelRecord {
        VoxelRecord {
            index,
            cell,
            defects: Vec::new(),
            mass_kg,
        }
    }

    fn export(voxels: Vec<VoxelRecord>, outside: VoxelCell) -> VoxelReport {
        VoxelReport {
            grid: export_grid(),
            histories: 100,
            voxels,
            outside,
            species_z: Vec::new(),
            outside_defects: Vec::new(),
        }
    }

    /// A positive-mass voxel (7 eV), a zero-mass voxel (56 eV) and 448 eV
    /// outside the grid: powers of two, so every sum below is exact.
    fn mixed() -> VoxelReport {
        export(
            vec![
                row([0, 0, 0], energies(1.0, 2.0, 4.0), Some(1.0e-21)),
                row([1, 0, 0], energies(8.0, 16.0, 32.0), Some(0.0)),
            ],
            energies(64.0, 128.0, 256.0),
        )
    }

    fn provenance(engine: &str) -> ExportProvenance {
        ExportProvenance::new(engine, 9, &"a".repeat(64))
    }

    /// The layout of `lindhard`'s `docs/damage-export-format.md`, two rows.
    const ION_FILE: &str = "# damage export v2
# format_version = 2
# producer = lindhard
# engine = ion
# lindhard_version = 0.0.1
# seed = 9
# input_sha256 = 0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef
# origin_m = 0e0,-1e-8,-1e-8
# spacing_m = 4e-9,1e-8,1e-8
# dims = 10,2,2
# histories = 100
# outside = 1,2,3e1,0e0,0e0
# species = 0:B,1:Si,2:O
# outside_defects = 1,2,3,4,5,6,7,8,9
i,j,k,x_m,y_m,z_m,implanted,displacements,electronic_ev,lattice_ev,rest_ev,deposited_ev,mass_kg,vacancies_0_B,interstitials_0_B,replacements_0_B,vacancies_1_Si,interstitials_1_Si,replacements_1_Si,vacancies_2_O,interstitials_2_O,replacements_2_O
0,0,0,2e-9,-5e-9,-5e-9,1,2,1e0,2e0,4e0,7e0,1e-21,1,2,3,4,5,6,7,8,9
1,0,0,6e-9,-5e-9,-5e-9,0,0,8e0,16e0,32e0,56e0,0,0,0,0,0,0,0,0,0,0
";

    /// The reader's error for `text`, which must be refused before any
    /// conversion; checks that it is a parse error naming `part`.
    fn assert_parse_error(text: &str, part: &str) {
        match read_damage_export(text) {
            Err(DoseConversionError::Read(VoxelTallyError::Parse { line, message })) => {
                assert!(line >= 1, "{message}");
                assert!(message.contains(part), "{message}");
            }
            other => panic!("expected a read error naming {part:?}, got {other:?}"),
        }
    }

    #[test]
    fn damage_export_dose_multiplies_then_divides() {
        let r = export(
            vec![row([0, 0, 0], energies(1.0, 0.0, 0.0), Some(1.0e-21))],
            energies(0.0, 0.0, 0.0),
        );
        let d = damage_export_dose(&r).unwrap();
        assert_eq!(d.doses.len(), 1);
        // Multiply, then divide. The other order differs in the last bit.
        assert_eq!(d.doses[0].dose_gy.to_bits(), 160.2176634_f64.to_bits());
        assert_eq!(d.doses[0].dose_gy, (1.0 * J_PER_EV) / 1.0e-21);
        assert_eq!(1.0 / 1.0e-21 * J_PER_EV, 160.21766340000002_f64);
        assert_ne!(1.0 / 1.0e-21 * J_PER_EV, d.doses[0].dose_gy);
        // J_PER_EV is lindhard's, the exact elementary charge.
        assert_eq!(J_PER_EV.to_bits(), lindhard::units::J_PER_EV.to_bits());
        assert_eq!(J_PER_EV, 1.602_176_634e-19);
    }

    #[test]
    fn damage_export_dose_keeps_the_voxel_and_grid_and_counts_energy_once() {
        let d = damage_export_dose(&mixed()).unwrap();
        assert_eq!(d.grid, export_grid());
        // Only the positive-mass voxel gets a dose.
        assert_eq!(d.doses.len(), 1);
        assert_eq!(d.doses[0].index, [0, 0, 0]);
        assert_eq!(d.doses[0].deposited_ev, 7.0);
        assert_eq!(d.doses[0].mass_kg, 1.0e-21);
        assert_eq!(d.doses[0].dose_gy, (7.0 * J_PER_EV) / 1.0e-21);
        // 7 eV and 56 eV in the grid, 448 eV outside: each channel once.
        assert_eq!(d.total_ev, 511.0);
    }

    #[test]
    fn damage_export_dose_of_an_empty_tally_is_empty() {
        // A header and a column row only.
        let d = damage_export_dose(&export(Vec::new(), energies(1.0, 2.0, 3.0))).unwrap();
        assert!(d.doses.is_empty());
        assert_eq!(d.total_ev, 6.0);
    }

    #[test]
    fn damage_export_dose_refuses_a_missing_mass() {
        // Some masses present and others missing is refused like all missing.
        let partial = export(
            vec![
                row([0, 0, 0], energies(1.0, 0.0, 0.0), Some(1.0e-21)),
                row([1, 0, 0], energies(0.0, 1.0, 0.0), None),
            ],
            energies(0.0, 0.0, 0.0),
        );
        assert_eq!(
            damage_export_dose(&partial),
            Err(DoseConversionError::MissingMass { index: [1, 0, 0] })
        );
        let all = export(
            vec![row([0, 0, 0], energies(1.0, 0.0, 0.0), None)],
            energies(0.0, 0.0, 0.0),
        );
        assert_eq!(
            damage_export_dose(&all),
            Err(DoseConversionError::MissingMass { index: [0, 0, 0] })
        );
    }

    #[test]
    fn damage_export_dose_refuses_a_negative_or_non_finite_mass() {
        for m in [-1.0e-21, f64::NAN, f64::INFINITY] {
            let r = export(
                vec![row([0, 0, 0], energies(1.0, 0.0, 0.0), Some(m))],
                energies(0.0, 0.0, 0.0),
            );
            // By bits: a NaN does not equal itself.
            match damage_export_dose(&r) {
                Err(DoseConversionError::BadMass {
                    index: [0, 0, 0],
                    mass_kg,
                }) => assert_eq!(mass_kg.to_bits(), m.to_bits()),
                other => panic!("expected BadMass for {m}, got {other:?}"),
            }
        }
    }

    #[test]
    fn damage_export_dose_refuses_a_negative_or_non_finite_channel() {
        for (cell, channel, value) in [
            (energies(-1.0, 0.0, 0.0), EnergyChannel::Electronic, -1.0),
            (
                energies(0.0, f64::NAN, 0.0),
                EnergyChannel::Lattice,
                f64::NAN,
            ),
            (
                energies(0.0, 0.0, f64::INFINITY),
                EnergyChannel::Rest,
                f64::INFINITY,
            ),
        ] {
            let r = export(
                vec![row([0, 0, 0], cell, Some(1.0e-21))],
                energies(0.0, 0.0, 0.0),
            );
            match damage_export_dose(&r) {
                Err(DoseConversionError::BadEnergy {
                    index: Some([0, 0, 0]),
                    channel: c,
                    value: v,
                }) => {
                    assert_eq!(c, channel);
                    assert_eq!(v.to_bits(), value.to_bits());
                }
                other => panic!("expected BadEnergy for {channel}, got {other:?}"),
            }
        }
        // On a zero-mass row too, where no dose would be computed.
        let r = export(
            vec![row([0, 0, 0], energies(0.0, 0.0, -1.0), Some(0.0))],
            energies(0.0, 0.0, 0.0),
        );
        assert_eq!(
            damage_export_dose(&r),
            Err(DoseConversionError::BadEnergy {
                index: Some([0, 0, 0]),
                channel: EnergyChannel::Rest,
                value: -1.0,
            })
        );
        // And in the out-of-grid channels, which enter the total.
        let r = export(Vec::new(), energies(0.0, -1.0, 0.0));
        assert_eq!(
            damage_export_dose(&r),
            Err(DoseConversionError::BadEnergy {
                index: None,
                channel: EnergyChannel::Lattice,
                value: -1.0,
            })
        );
    }

    #[test]
    fn damage_export_dose_refuses_a_channel_sum_that_overflows() {
        // Each channel is finite and non-negative; their sum is not.
        let r = export(
            vec![row(
                [0, 0, 0],
                energies(1.0e308, 1.0e308, 0.0),
                Some(1.0e-21),
            )],
            energies(0.0, 0.0, 0.0),
        );
        assert_eq!(
            damage_export_dose(&r),
            Err(DoseConversionError::BadEnergy {
                index: Some([0, 0, 0]),
                channel: EnergyChannel::Deposited,
                value: f64::INFINITY,
            })
        );
    }

    #[test]
    fn damage_export_dose_refuses_a_quotient_that_overflows() {
        // 1e8 eV and 1e-323 kg are both finite and positive; their quotient
        // is not.
        let (ev, kg) = (1.0e8_f64, 1.0e-323_f64);
        assert!(ev.is_finite() && ev > 0.0);
        assert!(kg.is_finite() && kg > 0.0);
        assert_eq!((ev * J_PER_EV) / kg, f64::INFINITY);
        let r = export(
            vec![row([0, 0, 0], energies(ev, 0.0, 0.0), Some(kg))],
            energies(0.0, 0.0, 0.0),
        );
        assert_eq!(
            damage_export_dose(&r),
            Err(DoseConversionError::DoseOverflow {
                index: [0, 0, 0],
                dose_gy: f64::INFINITY,
            })
        );
    }

    #[test]
    fn damage_export_dose_refuses_an_energy_total_that_overflows() {
        // Each row's dose stays finite; the running total does not.
        let r = export(
            vec![
                row([0, 0, 0], energies(1.0e308, 0.0, 0.0), Some(1.0)),
                row([1, 0, 0], energies(1.0e308, 0.0, 0.0), Some(0.0)),
            ],
            energies(0.0, 0.0, 0.0),
        );
        assert_eq!(
            damage_export_dose(&r),
            Err(DoseConversionError::TotalOverflow {
                total_ev: f64::INFINITY,
            })
        );
    }

    #[test]
    fn read_damage_export_reads_an_electron_file_and_its_provenance() {
        let r = mixed();
        let text = r.to_export_csv(&provenance("electron"));
        let (d, p) = read_damage_export(&text).unwrap();
        assert_eq!(d, damage_export_dose(&r).unwrap());
        assert_eq!(d.doses[0].dose_gy, (7.0 * J_PER_EV) / 1.0e-21);
        assert_eq!(d.total_ev, 511.0);
        assert_eq!(p, provenance("electron"));
        assert_eq!(p.producer, "lindhard");
        assert_eq!(p.seed, 9);
    }

    #[test]
    fn read_damage_export_reads_an_ion_file_with_defect_columns() {
        let mut r = mixed();
        r.species_z = vec![5, 14, 8];
        r.outside_defects = vec![SpeciesDefects::default(); 3];
        for v in &mut r.voxels {
            v.defects = vec![SpeciesDefects::default(); 3];
        }
        let text = r.to_export_csv(&provenance("ion"));
        assert!(text.contains("vacancies_0_B,interstitials_0_B,replacements_0_B"));
        let (d, p) = read_damage_export(&text).unwrap();
        assert_eq!(d, damage_export_dose(&mixed()).unwrap());
        assert_eq!(p, provenance("ion"));
    }

    #[test]
    fn read_damage_export_reads_the_documented_layout() {
        assert_eq!(EXPORT_FORMAT_VERSION, 2);
        let (d, p) = read_damage_export(ION_FILE).unwrap();
        assert_eq!(p.producer, "lindhard");
        assert_eq!(p.engine, "ion");
        assert_eq!(p.input_sha256, "0123456789abcdef".repeat(4));
        assert_eq!(d.grid.origin_m(), [0.0, -1.0e-8, -1.0e-8]);
        assert_eq!(d.grid.spacing_m(), [4.0e-9, 1.0e-8, 1.0e-8]);
        assert_eq!(d.grid.dims(), [10, 2, 2]);
        assert_eq!(d.doses.len(), 1);
        assert_eq!(d.doses[0].index, [0, 0, 0]);
        assert_eq!(d.doses[0].dose_gy, (7.0 * J_PER_EV) / 1.0e-21);
        // 7 eV and 56 eV in the grid, 30 eV outside.
        assert_eq!(d.total_ev, 93.0);
    }

    #[test]
    fn read_damage_export_refuses_what_the_reader_refuses() {
        let good = mixed().to_export_csv(&provenance("ion"));
        // The retired version 1, and a version this reader does not know.
        assert_parse_error(
            &good.replacen("# damage export v2", "# lindhard damage export v1", 1),
            "unsupported",
        );
        assert_parse_error(
            &good.replacen("# damage export v2", "# damage export v3", 1),
            "unsupported",
        );
        // Not a damage export at all.
        assert_parse_error(
            &good.replacen("# damage export v2\n", "", 1),
            "banner missing",
        );
        // A declared version that differs from the banner.
        assert_parse_error(
            &good.replacen("# format_version = 2", "# format_version = 1", 1),
            "unsupported",
        );
        // An unknown header key, another column row, and a mass that is not
        // a number.
        assert_parse_error(
            &good.replacen("# histories", "# note = 1\n# histories", 1),
            "unknown header key",
        );
        assert_parse_error(
            &good.replacen(",mass_kg\n", ",density\n", 1),
            "unexpected column row",
        );
        assert_parse_error(
            &good.replacen(",1e-21\n", ",abc\n", 1),
            "cannot parse the number",
        );
        assert_parse_error("i,j,k\n", "banner missing");
    }

    #[test]
    fn read_damage_export_refuses_a_mass_the_reader_accepts() {
        // The reader parses any f64 in the mass column; a NaN, an infinite
        // or a negative mass is refused at the dose boundary, not filled in.
        let good = mixed().to_export_csv(&provenance("ion"));
        for (text, m) in [
            (",nan\n", f64::NAN),
            (",inf\n", f64::INFINITY),
            (",-1e-21\n", -1.0e-21),
        ] {
            let text = good.replacen(",1e-21\n", text, 1);
            match read_damage_export(&text) {
                Err(DoseConversionError::BadMass {
                    index: [0, 0, 0],
                    mass_kg,
                }) => assert_eq!(mass_kg.to_bits(), m.to_bits()),
                other => panic!("expected BadMass for {m}, got {other:?}"),
            }
        }
    }

    #[test]
    fn dose_conversion_error_displays_and_chains_the_reader_error() {
        use std::error::Error;
        let e = read_damage_export("not a file").unwrap_err();
        assert_eq!(
            e.to_string(),
            "cannot read the damage export: voxel tally parse error (line 1): not a \
             damage-export file (banner missing)"
        );
        assert!(e.source().is_some());
        let e = damage_export_dose(&export(Vec::new(), energies(-1.0, 0.0, 0.0))).unwrap_err();
        assert_eq!(
            e.to_string(),
            "electronic_ev energy -1 eV outside the grid is not finite and non-negative"
        );
        assert!(e.source().is_none());
        let e = DoseConversionError::DoseOverflow {
            index: [1, 2, 3],
            dose_gy: f64::INFINITY,
        };
        assert_eq!(
            e.to_string(),
            "dose inf Gy in voxel [1, 2, 3] is not finite and non-negative"
        );
        assert_eq!(
            DoseConversionError::MissingMass { index: [0, 0, 0] }.to_string(),
            "voxel [0, 0, 0] has no mass; none is assumed"
        );
        assert_eq!(
            DoseConversionError::BadMass {
                index: [0, 0, 0],
                mass_kg: f64::NAN,
            }
            .to_string(),
            "mass NaN kg in voxel [0, 0, 0] is not finite and non-negative"
        );
        assert_eq!(
            DoseConversionError::TotalOverflow {
                total_ev: f64::INFINITY
            }
            .to_string(),
            "energy total inf eV is not finite"
        );
        assert_eq!(EnergyChannel::Deposited.to_string(), "deposited_ev");
    }

    fn mapped(dims: [usize; 3], rows: &[([usize; 3], f64, f64)]) -> DamageExportDose {
        let grid = VoxelTallyGrid::new([1.0e-8, 0.0, 0.0], [2.0e-9, 1.0e-8, 1.0e-8], dims).unwrap();
        let doses = rows
            .iter()
            .map(|&(index, joules, mass_kg)| VoxelDose {
                index,
                deposited_ev: joules / J_PER_EV,
                mass_kg,
                dose_gy: joules / mass_kg,
            })
            .collect();
        DamageExportDose {
            grid,
            doses,
            total_ev: 0.0,
        }
    }

    fn film(layers: u32) -> Lattice {
        Lattice::from_cells(2, 2, layers, Parameter::assumed(1.0e-9, "m")).unwrap()
    }

    fn close(a: f64, b: f64) {
        assert!((a / b - 1.0).abs() < 1e-12, "{a} != {b}");
    }

    fn hand() -> DamageExportDose {
        mapped(
            [2, 2, 1],
            &[
                ([0, 0, 0], 2.0, 1.0),
                ([0, 1, 0], 12.0, 3.0),
                ([1, 0, 0], 10.0, 2.0),
            ],
        )
    }

    #[test]
    fn film_layer_doses_match_the_hand_calculation() {
        let d = film_layer_doses(&hand(), 1.1e-8, &film(2)).unwrap();
        assert_eq!(d.len(), 2);
        for (got, (m, e, gy)) in d.iter().zip([(2.0, 7.0, 3.5), (1.0, 5.0, 5.0)]) {
            close(got.mass_kg, m);
            close(got.energy_j, e);
            close(got.dose_gy, gy);
        }
        close(d.iter().map(|l| l.mass_kg).sum(), 3.0);
        close(d.iter().map(|l| l.energy_j).sum(), 12.0);
    }

    #[test]
    fn film_layer_doses_conserve_the_in_film_energy_and_mass() {
        // Uneven rows, and layer edges that fall inside voxels.
        let rows: Vec<_> = (0..20)
            .map(|n| {
                let x = f64::from(n);
                (
                    [n as usize % 5, n as usize / 5, 0],
                    1.0 + 0.37 * x,
                    2.0 + 0.11 * x * x,
                )
            })
            .collect();
        let (top, lattice) = (1.07e-8, film(7));
        let layers = film_layer_doses(&mapped([5, 4, 1], &rows), top, &lattice).unwrap();
        let (mut energy, mut mass) = (0.0, 0.0);
        for &(index, e, m) in &rows {
            let lo = 1.0e-8 + index[0] as f64 * 2.0e-9;
            let inside = ((lo + 2.0e-9).min(top + 7.0e-9) - lo.max(top)).max(0.0) / 2.0e-9;
            energy += inside * e;
            mass += inside * m;
        }
        let got_e: f64 = layers.iter().map(|l| l.energy_j).sum();
        let got_m: f64 = layers.iter().map(|l| l.mass_kg).sum();
        assert!((got_e / energy - 1.0).abs() < 1e-12);
        assert!((got_m / mass - 1.0).abs() < 1e-12);
    }

    #[test]
    fn film_layer_doses_accept_exact_alignment_and_refuse_uncovered_edges() {
        // The grid is [10, 14] nm. `1.2e-8 + 2e-9` rounds above `1.4e-8`.
        for (top, layers) in [(1.0e-8, 4), (1.2e-8, 2), (1.0e-8, 2)] {
            film_layer_doses(&hand(), top, &film(layers)).unwrap();
        }
        let aligned = film_layer_doses(&hand(), 1.2e-8, &film(2)).unwrap();
        close(aligned[0].mass_kg, 1.0);
        close(aligned[1].dose_gy, 5.0);
        for (top, edge) in [(9.9e-9, FilmEdge::Top), (1.21e-8, FilmEdge::Bottom)] {
            match film_layer_doses(&hand(), top, &film(2)) {
                Err(LayerDoseError::Uncovered { edge: got, .. }) => assert_eq!(got, edge),
                other => panic!("{top}: {other:?}"),
            }
        }
    }

    #[test]
    fn film_layer_doses_at_a_translated_origin_match_every_aligned_layer() {
        let mut dose = hand();
        let reference = film_layer_doses(&dose, dose.grid.origin_m()[0], &film(4)).unwrap();
        dose.grid =
            VoxelTallyGrid::new([1.0, 0.0, 0.0], dose.grid.spacing_m(), dose.grid.dims()).unwrap();
        assert_eq!(film_layer_doses(&dose, 1.0, &film(4)).unwrap(), reference);
    }

    #[test]
    fn film_layer_doses_conserve_large_lateral_totals() {
        let mass = 1.408_000_000_000_000_3e-22;
        let energy = 10.0 * mass;
        let rows: Vec<_> = (0..512)
            .flat_map(|y| (0..512).map(move |z| ([0, y, z], energy, mass)))
            .collect();
        let dose = mapped([1, 512, 512], &rows);
        let lattice = Lattice::from_cells(1, 1, 1, Parameter::assumed(2.0e-9, "m")).unwrap();
        let layer = film_layer_doses(&dose, 1.0e-8, &lattice).unwrap()[0];
        close(layer.mass_kg, 262_144.0 * mass);
        close(layer.energy_j, 262_144.0 * energy);
    }

    #[test]
    fn film_layer_doses_refuse_a_non_finite_depth_and_an_empty_layer() {
        for top in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(matches!(
                film_layer_doses(&hand(), top, &film(2)),
                Err(LayerDoseError::NonFiniteDepth { .. })
            ));
        }
        // Only the second depth has mass: the layer above it is empty, also
        // when an edge misses the voxel face by rounding.
        let d = mapped([2, 1, 1], &[([1, 0, 0], 1.0, 1.0)]);
        for top in [1.0e-8, 1.1e-8] {
            assert_eq!(
                film_layer_doses(&d, top, &film(2)),
                Err(LayerDoseError::EmptyLayer { layer: 0 })
            );
        }
    }
}

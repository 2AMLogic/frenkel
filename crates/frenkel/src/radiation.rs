//! Absorbed dose to a starting defect population (M2 generation, M4 leakage).
//!
//! Ionizing radiation leaves traps in an oxide. This module turns an absorbed
//! dose per layer (gray) into a trap density (m^-3) and hands it to the
//! initial-defect input of [`crate::initial_defects`], so the percolation and
//! integrator runs start from it. The dose is a plain input: nothing here
//! couples to a transport code.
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

use std::fmt;

use crate::initial_defects::{DefectKind, InitialDefects};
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

#[cfg(test)]
mod tests {
    use super::*;

    fn y(v: f64) -> Yield {
        Yield::new(Parameter::new(v, YIELD_UNIT, Source::Assumed, None)).unwrap()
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
        let f_ot = Parameter::new(0.04, "1", Source::Assumed, None);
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
            Yield::sio2(&Parameter::new(1.5, "1", Source::Assumed, None)),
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
}

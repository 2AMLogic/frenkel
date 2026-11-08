//! Physical parameters that carry their provenance.
//!
//! Every physical number in frenkel must say where it came from
//! (`CONTRIBUTING.md`, section "Data"). [`Parameter`] makes that structural: a
//! value cannot be built without a unit and a [`Source`], and the only way to
//! have no citation is to say so with [`Source::Assumed`].
//!
//! Each parameter that enters the tree as data also has a row in
//! `docs/data-provenance.md`. A [`Source::Citation`] key must appear verbatim
//! in the Source cell of that row (a DOI is the preferred key), so the type
//! and the table can be checked against each other.
//!
//! # Units
//!
//! Values are SI `f64`. The unit is a label (for display, provenance checks
//! and documentation), not enforced dimensional analysis. The reasons, and
//! the rejected typed-units alternative, are in `docs/architecture.md`,
//! section "Parameters: SI `f64` with provenance".
//!
//! # Uncertainty
//!
//! The uncertainty is the **absolute** standard uncertainty (one standard
//! deviation), in the same unit as the value. `Some(0.0)` means exact (for
//! example a constant fixed by the 2019 SI redefinition). `None` means no
//! uncertainty is stated, which is the usual case for an assumed parameter.
//! [`Parameter::relative_uncertainty`] gives the relative form.
//!
//! # Validation
//!
//! The value and the uncertainty must be finite, and the uncertainty must not
//! be negative. A negative value is allowed, since a sign can be physical (a
//! charge, a barrier offset). The unit must not be empty: a dimensionless
//! quantity uses the unit `"1"`. A citation key or formula reference must not
//! be empty or whitespace only.
//!
//! [`Parameter::new`] is a `const fn` that panics on invalid input, so an
//! invalid `const` parameter is a compile error. [`Parameter::try_new`]
//! returns the error instead.
//!
//! ```
//! use frenkel::parameter::{Parameter, Source};
//!
//! // A cited value with its standard uncertainty.
//! const ME: Parameter = Parameter::new(
//!     9.109_383_713_9e-31,
//!     "kg",
//!     Source::Citation("doi:10.1103/RevModPhys.97.025002"),
//!     Some(2.8e-40),
//! );
//! assert!(!ME.is_assumed());
//! assert_eq!(ME.unit(), "kg");
//!
//! // A value nobody has sourced yet says so.
//! let a0 = Parameter::new(1.0e-9, "m", Source::Assumed, None);
//! assert!(a0.is_assumed());
//! assert_eq!(a0.uncertainty(), None);
//!
//! // Invalid input is refused.
//! assert!(Parameter::try_new(f64::NAN, "m", Source::Assumed, None).is_err());
//! ```

use std::fmt;

/// Where a parameter's value comes from.
///
/// The variants mirror the rule in `CONTRIBUTING.md`, section "Data": a value
/// is either measured or published and cited, computed from a published
/// formula, or labelled assumed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Source {
    /// A published source. The key appears verbatim in the Source cell of
    /// the parameter's row in `docs/data-provenance.md`; a DOI is preferred.
    Citation(&'static str),
    /// Computed from a formula. The string points at the formula: a design
    /// note section or an equation in a cited paper.
    Formula(&'static str),
    /// Not sourced. An assumed parameter is never described as "literature".
    Assumed,
}

/// Why a [`Parameter`] was refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ParameterError {
    /// The value is NaN or infinite.
    NonFiniteValue,
    /// The unit string is empty. Dimensionless quantities use `"1"`.
    EmptyUnit,
    /// A citation key or formula reference is empty or whitespace only.
    EmptySource,
    /// The uncertainty is NaN, infinite or negative.
    InvalidUncertainty,
}

impl ParameterError {
    const fn message(self) -> &'static str {
        match self {
            Self::NonFiniteValue => "parameter value must be finite",
            Self::EmptyUnit => "parameter unit must not be empty (use \"1\" if dimensionless)",
            Self::EmptySource => "citation key or formula reference must not be empty",
            Self::InvalidUncertainty => "uncertainty must be finite and non-negative",
        }
    }
}

impl fmt::Display for ParameterError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.message())
    }
}

impl std::error::Error for ParameterError {}

/// The unit labels a [`Parameter`] is checked against, defined once.
///
/// Every label is an SI unit written as a plain string (see the module
/// documentation, section "Units"). Models pass these to
/// [`Parameter::expect_unit`] and to [`Parameter::new`]. The two conductivities
/// are named apart on purpose: they are different quantities with different
/// labels.
pub mod unit {
    /// Electrical potential, volt.
    pub const VOLTAGE: &str = "V";
    /// Electric field, volt per metre.
    pub const FIELD: &str = "V/m";
    /// A dimensionless number (exponents, factors).
    pub const DIMENSIONLESS: &str = "1";
    /// Electrical conductivity, siemens per metre.
    pub const ELECTRICAL_CONDUCTIVITY: &str = "S/m";
    /// Thermal conductivity, watt per metre kelvin.
    pub const THERMAL_CONDUCTIVITY: &str = "W/(m K)";
    /// Electric charge, coulomb.
    pub const CHARGE: &str = "C";
    /// Energy, joule (not eV).
    pub const ENERGY: &str = "J";
    /// Permittivity, farad per metre.
    pub const PERMITTIVITY: &str = "F/m";
    /// Diffusivity, square metre per second.
    pub const DIFFUSIVITY: &str = "m^2/s";
    /// Length, metre.
    pub const LENGTH: &str = "m";
    /// Heat capacity, joule per kelvin.
    pub const HEAT_CAPACITY: &str = "J/K";
    /// Volumetric heat capacity, joule per cubic metre kelvin.
    pub const VOLUMETRIC_HEAT_CAPACITY: &str = "J/(m^3 K)";
    /// Mass, kilogram.
    pub const MASS: &str = "kg";
    /// Frequency, per second.
    pub const FREQUENCY: &str = "1/s";
    /// Resistance, ohm.
    pub const RESISTANCE: &str = "ohm";
    /// Conductance, siemens.
    pub const CONDUCTANCE: &str = "S";
}

/// A [`Parameter`] carries a unit label other than the one a model requires.
///
/// The one shared shape of the unit check; each domain error wraps it in its
/// `WrongUnit` variant. Returned by [`Parameter::expect_unit`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct UnitMismatch {
    /// Which parameter.
    pub name: &'static str,
    /// The unit the model requires.
    pub expected: &'static str,
    /// The unit the parameter carries.
    pub found: &'static str,
}

impl fmt::Display for UnitMismatch {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{}: unit is {:?}, expected {:?}",
            self.name, self.found, self.expected
        )
    }
}

impl std::error::Error for UnitMismatch {}

/// A physical value in SI units with its unit, source and uncertainty.
///
/// The fields are private so every `Parameter` has passed validation; see the
/// module documentation for the rules and for what `uncertainty` means.
/// Provenance rows: `docs/data-provenance.md`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Parameter {
    value: f64,
    unit: &'static str,
    source: Source,
    uncertainty: Option<f64>,
}

/// True when `s` is empty or only ASCII whitespace. `const` so that
/// [`Parameter::new`] can check source keys at compile time.
const fn is_blank(s: &str) -> bool {
    let bytes = s.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        if !bytes[i].is_ascii_whitespace() {
            return false;
        }
        i += 1;
    }
    true
}

impl Parameter {
    /// Builds a parameter, or returns why it is invalid.
    ///
    /// # Errors
    ///
    /// Returns a [`ParameterError`] if the value is not finite, the unit is
    /// empty, a citation key or formula reference is blank, or the
    /// uncertainty is not finite or is negative.
    pub const fn try_new(
        value: f64,
        unit: &'static str,
        source: Source,
        uncertainty: Option<f64>,
    ) -> Result<Self, ParameterError> {
        if !value.is_finite() {
            return Err(ParameterError::NonFiniteValue);
        }
        if unit.is_empty() {
            return Err(ParameterError::EmptyUnit);
        }
        match source {
            Source::Citation(key) | Source::Formula(key) => {
                if is_blank(key) {
                    return Err(ParameterError::EmptySource);
                }
            }
            Source::Assumed => {}
        }
        if let Some(u) = uncertainty {
            if !u.is_finite() || u < 0.0 {
                return Err(ParameterError::InvalidUncertainty);
            }
        }
        Ok(Self {
            value,
            unit,
            source,
            uncertainty,
        })
    }

    /// Builds a parameter.
    ///
    /// # Panics
    ///
    /// Panics on the inputs [`Parameter::try_new`] refuses. In a `const`
    /// item the panic is a compile error.
    #[must_use]
    pub const fn new(
        value: f64,
        unit: &'static str,
        source: Source,
        uncertainty: Option<f64>,
    ) -> Self {
        match Self::try_new(value, unit, source, uncertainty) {
            Ok(p) => p,
            Err(e) => panic!("{}", e.message()),
        }
    }

    /// Builds an assumed parameter: a value with no cited source and no
    /// uncertainty, carrying the `assumed` flag ([`Source::Assumed`]).
    ///
    /// # Panics
    ///
    /// Panics on the inputs [`Parameter::try_new`] refuses.
    #[must_use]
    pub const fn assumed(value: f64, unit: &'static str) -> Self {
        Self::new(value, unit, Source::Assumed, None)
    }

    /// The value, in SI units.
    #[must_use]
    pub const fn value(&self) -> f64 {
        self.value
    }

    /// The unit label of [`Parameter::value`] and of the uncertainty.
    #[must_use]
    pub const fn unit(&self) -> &'static str {
        self.unit
    }

    /// Checks the unit label and returns the value.
    ///
    /// Positivity and other range rules differ per quantity and stay with the
    /// caller.
    ///
    /// # Errors
    ///
    /// [`UnitMismatch`] (carrying `name`) if the unit is not `expected`.
    pub fn expect_unit(
        &self,
        name: &'static str,
        expected: &'static str,
    ) -> Result<f64, UnitMismatch> {
        if self.unit == expected {
            Ok(self.value)
        } else {
            Err(UnitMismatch {
                name,
                expected,
                found: self.unit,
            })
        }
    }

    /// Where the value comes from.
    #[must_use]
    pub const fn source(&self) -> Source {
        self.source
    }

    /// The absolute standard uncertainty, in [`Parameter::unit`].
    /// `Some(0.0)` is exact and `None` is not stated.
    #[must_use]
    pub const fn uncertainty(&self) -> Option<f64> {
        self.uncertainty
    }

    /// True when the source is [`Source::Assumed`].
    #[must_use]
    pub const fn is_assumed(&self) -> bool {
        matches!(self.source, Source::Assumed)
    }

    /// True when the uncertainty is stated as zero.
    #[must_use]
    pub fn is_exact(&self) -> bool {
        self.uncertainty == Some(0.0)
    }

    /// The uncertainty divided by `|value|`. `None` when no uncertainty is
    /// stated, or when the value is zero and the uncertainty is not.
    #[must_use]
    pub fn relative_uncertainty(&self) -> Option<f64> {
        let u = self.uncertainty?;
        if u == 0.0 {
            Some(0.0)
        } else if self.value == 0.0 {
            None
        } else {
            Some(u / self.value.abs())
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const DOI: &str = "doi:10.1103/RevModPhys.97.025002";

    #[test]
    fn expect_unit_returns_the_value_or_names_the_mismatch() {
        let p = Parameter::new(2.0, "m", Source::Assumed, None);
        assert_eq!(p.expect_unit("x", "m"), Ok(2.0));
        let e = p.expect_unit("x", "kg").unwrap_err();
        assert_eq!(
            e,
            UnitMismatch {
                name: "x",
                expected: "kg",
                found: "m"
            }
        );
        assert_eq!(e.to_string(), "x: unit is \"m\", expected \"kg\"");
    }

    #[test]
    fn cited_parameter_keeps_its_fields() {
        let p = Parameter::new(2.0, "m", Source::Citation(DOI), Some(0.1));
        assert_eq!(p.value(), 2.0);
        assert_eq!(p.unit(), "m");
        assert_eq!(p.source(), Source::Citation(DOI));
        assert_eq!(p.uncertainty(), Some(0.1));
        assert!(!p.is_assumed());
        assert!(!p.is_exact());
    }

    #[test]
    fn only_assumed_source_is_assumed() {
        let cited = Parameter::new(1.0, "1", Source::Citation(DOI), None);
        let formula = Parameter::new(1.0, "1", Source::Formula("m2-kinetics.md s2"), None);
        let assumed = Parameter::new(1.0, "1", Source::Assumed, None);
        assert!(!cited.is_assumed());
        assert!(!formula.is_assumed());
        assert!(assumed.is_assumed());
    }

    #[test]
    fn uncertainty_none_and_some_are_kept() {
        assert_eq!(
            Parameter::new(1.0, "m", Source::Assumed, None).uncertainty(),
            None
        );
        let exact = Parameter::new(1.0, "m", Source::Citation(DOI), Some(0.0));
        assert_eq!(exact.uncertainty(), Some(0.0));
        assert!(exact.is_exact());
    }

    #[test]
    fn relative_uncertainty() {
        let p = Parameter::new(-4.0, "J", Source::Assumed, Some(1.0));
        assert_eq!(p.relative_uncertainty(), Some(0.25));
        let zero_value = Parameter::new(0.0, "J", Source::Assumed, Some(1.0));
        assert_eq!(zero_value.relative_uncertainty(), None);
        let exact_zero = Parameter::new(0.0, "J", Source::Assumed, Some(0.0));
        assert_eq!(exact_zero.relative_uncertainty(), Some(0.0));
        let unstated = Parameter::new(1.0, "J", Source::Assumed, None);
        assert_eq!(unstated.relative_uncertainty(), None);
    }

    #[test]
    fn negative_value_is_allowed() {
        assert!(Parameter::try_new(-1.0, "eV", Source::Assumed, None).is_ok());
    }

    #[test]
    fn non_finite_value_is_refused() {
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(
                Parameter::try_new(v, "m", Source::Assumed, None),
                Err(ParameterError::NonFiniteValue)
            );
        }
    }

    #[test]
    fn bad_uncertainty_is_refused() {
        for u in [-1e-30, f64::NAN, f64::INFINITY] {
            assert_eq!(
                Parameter::try_new(1.0, "m", Source::Assumed, Some(u)),
                Err(ParameterError::InvalidUncertainty)
            );
        }
    }

    #[test]
    fn empty_unit_is_refused() {
        assert_eq!(
            Parameter::try_new(1.0, "", Source::Assumed, None),
            Err(ParameterError::EmptyUnit)
        );
    }

    #[test]
    fn blank_citation_or_formula_is_refused() {
        for s in [
            Source::Citation(""),
            Source::Citation("  \t"),
            Source::Formula(""),
            Source::Formula(" "),
        ] {
            assert_eq!(
                Parameter::try_new(1.0, "m", s, None),
                Err(ParameterError::EmptySource)
            );
        }
    }

    #[test]
    #[should_panic(expected = "citation key or formula reference must not be empty")]
    fn new_panics_on_invalid_input() {
        let _ = Parameter::new(1.0, "m", Source::Citation(""), None);
    }

    #[test]
    fn error_display_is_the_message() {
        assert_eq!(
            ParameterError::EmptyUnit.to_string(),
            "parameter unit must not be empty (use \"1\" if dimensionless)"
        );
    }
}

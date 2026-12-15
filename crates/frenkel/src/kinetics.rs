//! Defect-generation kinetics: the one rate-law interface of milestone M2.
//!
//! Every M2 rate law implements [`GenerationRate`]: the thermochemical E
//! model, the 1/E (anode hole injection) model, the power-law voltage
//! acceleration, hydrogen release, and the √E and impact-damage laws of
//! the dielectric between neighbouring conductors. The time integrator and
//! the stress modes consume it. Design: `docs/design/m2-kinetics.md`,
//! section 4; the laws are surveyed in section 2 of that note.
//!
//! # What a law reads
//!
//! A law reads a [`Drive`]: a local field, a voltage across the stack, a
//! current density through it, and a temperature. The laws need different
//! entries (note, section 2):
//!
//! | Law | Drive it reads | [`DriveKind`] | Source |
//! |---|---|---|---|
//! | Thermochemical E | oxide field `E_ox`, `T` | [`DriveKind::Field`] | McPherson and Mogul (1998) |
//! | 1/E | oxide field `E_ox` (optionally `J`) | [`DriveKind::Field`] or [`DriveKind::FieldAndCurrent`] | Chen, Holland and Hu (1985) |
//! | √E (Cu-ion drift) | field magnitude `E`, `T` | [`DriveKind::Field`] | Chen et al. (2006), Suzumura et al. (2006), [`sqrt_e`] |
//! | Impact damage | field magnitude `E` | [`DriveKind::Field`] | Lloyd et al. (2006), [`impact_damage`] |
//! | Power law | gate voltage `V`, `T` | [`DriveKind::Voltage`] | Wu et al. (2002), [`power_law`] |
//! | Hydrogen release | injected current density `J`, yield set by `V` | [`DriveKind::VoltageAndCurrent`] | Suñé and Wu (2004), [`hydrogen_release`] |
//!
//! A field-only interface would fail the last two; a closure-based rate would
//! lose [`GenerationRate::parameters`] and [`GenerationRate::validity`], which
//! provenance and extrapolation reports need (note, section 4).
//!
//! # Units
//!
//! All quantities are SI `f64`, as decided for `frenkel::parameter` in
//! `docs/architecture.md` ("Parameters: SI `f64` with provenance"): field in
//! V/m, voltage in V, current density in A/m², temperature in K, rate in
//! 1/s, oxide thickness in m.
//!
//! # The rate is a per-cell rate
//!
//! The papers give how a population's time to failure accelerates. The rate
//! a law returns is the rate at which **one vacant cell** becomes a defect,
//! `λ = λ_ref · AF(drive, T)`, with the absolute scale `λ_ref` a calibration
//! parameter marked `assumed` until fitted (note, section 3).
//!
//! # Per-cell temperature
//!
//! A temperature per cell (the M5 heat field) enters through the same call:
//! one [`Drive`] per cell with that cell's [`Drive::temperature`]
//! ([`cell_rates`]). Whether the integrator may still share one clock across
//! cells is the law's [`GenerationRate::temperature_scaling`]
//! ([`TemperatureScaling`], issue #66; note, section 4).
//!
//! # Example
//!
//! ```
//! use frenkel::kinetics::{Drive, DriveKind, Quantity};
//!
//! // A uniform field of 10 MV/cm at 300 K; no voltage or current is set.
//! let drive = Drive::new(300.0).with_field(1.0e9);
//! assert!(DriveKind::Field.check(&drive).is_ok());
//!
//! // A law that also reads the current density refuses this drive.
//! let err = DriveKind::FieldAndCurrent.check(&drive).unwrap_err();
//! assert_eq!(err.quantity, Quantity::CurrentDensity);
//! ```
//!
//! # References
//!
//! Bibliographic details as in `docs/design/m2-kinetics.md`, section 9. The
//! citation marks of each law are kept in that note; this module takes no
//! equation and no number from any of them.
//!
//! - J. W. McPherson and H. C. Mogul, J. Appl. Phys. 84, 1513 (1998).
//! - I. C. Chen, S. Holland and C. Hu, IEEE Trans. Electron Devices 32, 413
//!   (1985).
//! - E. Y. Wu and J. Suñé, Microelectron. Reliab. 45, 1809 (2005).
//! - D. J. DiMaria and J. H. Stathis, J. Appl. Phys. 89, 5015 (2001).
//! - F. Chen et al., IEEE Int. Reliability Physics Symp. Proc. 2006, p. 46;
//!   N. Suzumura et al., ibid. p. 484; J. R. Lloyd et al., Microelectron.
//!   Reliab. 46, 1643 (2006).
//! - D. T. Gillespie, J. Comput. Phys. 22, 403 (1976), and M. A. Gibson and
//!   J. Bruck, J. Phys. Chem. A 104, 1876 (2000), for the time integration
//!   that [`GenerationRate::is_separable`] serves.

use std::fmt;

use crate::constants::BOLTZMANN;
use crate::parameter::Parameter;

pub mod hydrogen_release;
pub mod impact_damage;
pub mod injection_energy;
pub mod one_over_e;
pub mod power_law;
pub mod sqrt_e;
pub mod thermochemical_e;

/// How a law's rate responds when every cell's field is multiplied by one
/// common factor (M3, `docs/design/m3-fields.md`, "Decision").
///
/// This is the per-cell statement that [`GenerationRate::is_separable`]
/// leaves to M3. Only a law that is [`separable`](GenerationRate::is_separable)
/// *and* declares [`FieldScaling::PowerLaw`] has the per-cell rate
/// `h(c(t))·rate(E_i)` under a common time-dependent scale `c(t)`, so its
/// exact time change and per-cell constant weights survive a non-uniform
/// field.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FieldScaling {
    /// No claim. The default; always safe.
    General,
    /// `rate(c·E) = c^exponent · rate(E)` for all `c > 0` within the law's
    /// validity range, with every other drive entry fixed.
    PowerLaw {
        /// The exponent `n` of the scaling.
        exponent: f64,
    },
}

/// How a law's rate responds when the temperature of one cell changes, with
/// every other drive entry fixed (issue #66, `docs/design/m2-kinetics.md`,
/// section 4, "Per-cell temperature").
///
/// The sibling of [`FieldScaling`]: a static per-cell temperature `T_i`
/// enters the rate as a constant weight `h_i` only if the law declares
/// [`TemperatureScaling::Arrhenius`]. Then
/// `rate(d at T_i) = h_i · rate(d at T_ref)` for every drive `d`, with
/// `h_i = exp[(E_a / k_B)(1/T_ref − 1/T_i)]` ([`TemperatureScaling::weight`]),
/// and the shared clock of the time integrator survives a non-uniform
/// temperature with keys `E_i / h_i`. The factor is the thermal-activation
/// form of the design note, section 2.3 \[textbook\].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum TemperatureScaling {
    /// No claim. The default; always safe. The integrator keeps one hazard
    /// per cell, or refuses, when the temperature is not uniform.
    General,
    /// `rate(d, T) / rate(d, T') = exp[(E_a / k_B)(1/T' − 1/T)]` for every
    /// drive `d` in the validity range and every `T, T' > 0`.
    Arrhenius {
        /// `E_a`, J. A constant of the law: it may not depend on the drive.
        /// `0.0` means the law reads no temperature.
        activation_energy: f64,
    },
}

impl TemperatureScaling {
    /// The weight `h = exp[(E_a / k_B)(1/T_ref − 1/T)]` of a cell at
    /// `temperature` (K) against the clock at `reference` (K), computed from
    /// the declared `E_a`, never from a rate ratio (which can be `0/0`, for
    /// example hydrogen release at zero current). `None` for
    /// [`TemperatureScaling::General`].
    ///
    /// A cell at `temperature == reference` gets exactly `1.0` (the
    /// exponent is `0.0`), and so does every cell when `E_a = 0`. The result
    /// may overflow to infinity or underflow to zero at extreme
    /// temperatures; the caller checks it.
    ///
    /// ```
    /// use frenkel::kinetics::TemperatureScaling;
    ///
    /// let s = TemperatureScaling::Arrhenius { activation_energy: 0.0 };
    /// assert_eq!(s.weight(300.0, 450.0), Some(1.0));
    /// assert_eq!(TemperatureScaling::General.weight(300.0, 450.0), None);
    /// ```
    #[must_use]
    pub fn weight(self, reference: f64, temperature: f64) -> Option<f64> {
        match self {
            Self::General => None,
            Self::Arrhenius { activation_energy } => {
                if activation_energy == 0.0 {
                    return Some(1.0);
                }
                let x =
                    activation_energy / BOLTZMANN.value() * (1.0 / reference - 1.0 / temperature);
                Some(x.exp())
            }
        }
    }
}

/// The rate of every cell under one drive, with each cell's own temperature:
/// cell `i` reads `drive` with [`Drive::temperature`] replaced by
/// `temperatures[i]`. `None` where the temperature is `None` (a cell that is
/// not dielectric, for example a heat sink).
///
/// This is how a per-cell temperature enters a rate law (issue #66): no new
/// input, one [`Drive`] per cell, and the law's own temperature dependence.
///
/// # Errors
///
/// [`MissingDrive`] if `drive` lacks an entry the law reads (checked once,
/// even when no cell has a temperature).
pub fn cell_rates(
    law: &dyn GenerationRate,
    drive: &Drive,
    temperatures: &[Option<f64>],
) -> Result<Vec<Option<f64>>, MissingDrive> {
    law.drive_kind().check(drive)?;
    let drives: Vec<Option<Drive>> = temperatures
        .iter()
        .map(|t| {
            t.map(|temperature| Drive {
                temperature,
                ..*drive
            })
        })
        .collect();
    rates_from_drives(law, &drives)
}

/// The rate of every cell from its own [`Drive`], `None` where the drive is
/// `None` (a cell that is not dielectric: a conductor of a field map, or a
/// heat sink).
///
/// The one place where a per-cell drive array becomes per-cell rates (issue
/// #174): [`cell_rates`] (per-cell temperature),
/// `crate::fieldmap::CellFields::rates` and
/// `crate::fieldmap::multi_electrode::MultiElectrodeMap::rates` (per-cell
/// field) build their drives and call this. Each rate is
/// [`GenerationRate::rate`] of its drive, nothing else, so the outputs are
/// those of a loop over the cells.
///
/// # Errors
///
/// [`MissingDrive`] for the first drive, in cell order, that lacks an entry
/// the law reads ([`DriveKind::check`]; the kind is read once). No rate is
/// evaluated then.
pub fn rates_from_drives(
    law: &dyn GenerationRate,
    drives: &[Option<Drive>],
) -> Result<Vec<Option<f64>>, MissingDrive> {
    let kind = law.drive_kind();
    for d in drives.iter().flatten() {
        kind.check(d)?;
    }
    Ok(drives
        .iter()
        .map(|d| d.as_ref().map(|d| law.rate(d)))
        .collect())
}

/// A drive or device quantity a rate law reads or is limited in.
///
/// Used to name a missing [`Drive`] entry ([`MissingDrive`]) and a quantity
/// outside a law's [`Validity`] ([`OutOfRange`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Quantity {
    /// Local field of the cell, V/m ([`Drive::field`]).
    Field,
    /// Voltage across the stack, V ([`Drive::voltage`]).
    Voltage,
    /// Current density through the stack, A/m² ([`Drive::current_density`]).
    CurrentDensity,
    /// Temperature, K ([`Drive::temperature`]).
    Temperature,
    /// Carrier flux injected at the cathode, 1/(m² s) ([`Drive::injected_flux`]).
    InjectedFlux,
    /// Energy the injected carriers deliver at the layer's anode-side
    /// interface, J ([`Drive::carrier_energy`]).
    CarrierEnergy,
    /// Oxide thickness, m. Not a drive entry: a device property the papers
    /// state their validity in (note, section 2).
    OxideThickness,
}

impl Quantity {
    /// The SI unit label of the quantity.
    #[must_use]
    pub const fn unit(self) -> &'static str {
        match self {
            Self::Field => "V/m",
            Self::Voltage => "V",
            Self::CurrentDensity => "A/m^2",
            Self::Temperature => "K",
            Self::InjectedFlux => "1/(m^2 s)",
            Self::CarrierEnergy => "J",
            Self::OxideThickness => "m",
        }
    }

    /// The short symbol of the quantity, as printed in tables.
    #[must_use]
    pub const fn symbol(self) -> &'static str {
        match self {
            Self::Field => "E",
            Self::Voltage => "V",
            Self::CurrentDensity => "J",
            Self::Temperature => "T",
            Self::InjectedFlux => "Phi",
            Self::CarrierEnergy => "E_c",
            Self::OxideThickness => "t_ox",
        }
    }

    const fn label(self) -> &'static str {
        match self {
            Self::Field => "field",
            Self::Voltage => "voltage",
            Self::CurrentDensity => "current density",
            Self::Temperature => "temperature",
            Self::InjectedFlux => "injected flux",
            Self::CarrierEnergy => "carrier energy",
            Self::OxideThickness => "oxide thickness",
        }
    }
}

impl fmt::Display for Quantity {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.label())
    }
}

/// What a rate law is allowed to read, filled per cell by the caller.
///
/// Note, section 4. Entries a law does not read stay `None`; the caller
/// checks once per law, with [`DriveKind::check`], that the entries the law
/// needs are present. Stress history is not part of the drive: the integrator
/// hands the law the drive at time `t`, and a law that depends on injected
/// charge reads it through `current_density`, which the integrator
/// accumulates (note, section 5.3).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Drive {
    /// Local field of the cell, V/m. The oxide field `E_ox` of the
    /// thermochemical E model (McPherson and Mogul 1998) and of the 1/E
    /// model (Chen, Holland and Hu 1985). Uniform `V/t_ox` in M2; per cell
    /// from the field map once M3 lands, with no change to the call.
    pub field: Option<f64>,
    /// Voltage across the stack, V. The drive of the power-law voltage
    /// acceleration (Wu et al. 2002), and what sets the energy of the
    /// injected carriers in hydrogen release (DiMaria and Stathis 2001).
    pub voltage: Option<f64>,
    /// Current density through the stack, A/m². The injected-carrier flux of
    /// hydrogen release (DiMaria and Stathis 2001) and the Fowler–Nordheim
    /// current behind the 1/E model (Chen, Holland and Hu 1985). Supplied by
    /// conduction (M4); unused in M2 outside tests.
    pub current_density: Option<f64>,
    /// Temperature, K. Every law reads it (the Arrhenius and `1/kT` factors
    /// of section 2), so it is not optional.
    pub temperature: f64,
    /// Carriers injected at the cathode per unit area and time, 1/(m² s),
    /// from the conduction solve (the polarity-dependent drive of
    /// [`injection_energy`]; see `docs/design/m2-kinetics.md`, section 6).
    /// `None` for every law that reads `|V|` and `|E|` only.
    pub injected_flux: Option<f64>,
    /// Energy the injected carriers deliver at the anode-side interface of
    /// the cell's layer, J, from the conduction solve. `None` as above.
    pub carrier_energy: Option<f64>,
}

impl Drive {
    /// A drive at `temperature` (K) with no field, voltage or current set.
    #[must_use]
    pub const fn new(temperature: f64) -> Self {
        Self {
            field: None,
            voltage: None,
            current_density: None,
            temperature,
            injected_flux: None,
            carrier_energy: None,
        }
    }

    /// Sets the carrier flux injected at the cathode, 1/(m² s).
    #[must_use]
    pub const fn with_injected_flux(mut self, injected_flux: f64) -> Self {
        self.injected_flux = Some(injected_flux);
        self
    }

    /// Sets the energy delivered at the anode-side interface, J.
    #[must_use]
    pub const fn with_carrier_energy(mut self, carrier_energy: f64) -> Self {
        self.carrier_energy = Some(carrier_energy);
        self
    }

    /// Sets the local field, V/m.
    #[must_use]
    pub const fn with_field(mut self, field: f64) -> Self {
        self.field = Some(field);
        self
    }

    /// Sets the voltage across the stack, V.
    #[must_use]
    pub const fn with_voltage(mut self, voltage: f64) -> Self {
        self.voltage = Some(voltage);
        self
    }

    /// Sets the current density through the stack, A/m².
    #[must_use]
    pub const fn with_current_density(mut self, current_density: f64) -> Self {
        self.current_density = Some(current_density);
        self
    }

    /// The value of a drive quantity, or `None` if it is not set.
    /// [`Quantity::OxideThickness`] is not a drive entry and is always `None`.
    #[must_use]
    pub const fn get(&self, quantity: Quantity) -> Option<f64> {
        match quantity {
            Quantity::Field => self.field,
            Quantity::Voltage => self.voltage,
            Quantity::CurrentDensity => self.current_density,
            Quantity::Temperature => Some(self.temperature),
            Quantity::InjectedFlux => self.injected_flux,
            Quantity::CarrierEnergy => self.carrier_energy,
            Quantity::OxideThickness => None,
        }
    }
}

/// Which entries of [`Drive`] a law needs (note, section 4).
///
/// Temperature is always present in a [`Drive`], so it is not named here.
/// Which law uses which kind is in the module documentation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum DriveKind {
    /// The local field (thermochemical E, 1/E).
    Field,
    /// The voltage across the stack (power law).
    Voltage,
    /// The local field and the current density (1/E with `J`).
    FieldAndCurrent,
    /// The voltage and the current density (hydrogen release).
    VoltageAndCurrent,
    /// The injected flux and the delivered carrier energy, both from the
    /// conduction solve ([`injection_energy`]).
    FluxAndEnergy,
}

impl DriveKind {
    /// The [`Drive`] entries this kind requires, in a fixed order.
    #[must_use]
    pub const fn required(self) -> &'static [Quantity] {
        match self {
            Self::Field => &[Quantity::Field],
            Self::Voltage => &[Quantity::Voltage],
            Self::FieldAndCurrent => &[Quantity::Field, Quantity::CurrentDensity],
            Self::VoltageAndCurrent => &[Quantity::Voltage, Quantity::CurrentDensity],
            Self::FluxAndEnergy => &[Quantity::InjectedFlux, Quantity::CarrierEnergy],
        }
    }

    /// Checks that `drive` carries every entry this kind requires.
    ///
    /// The caller runs this once per law and drive layout, before the
    /// integration loop, so [`GenerationRate::rate`] need not check.
    /// Entries the kind does not name may be set or not; they are ignored.
    ///
    /// # Errors
    ///
    /// Returns the first missing entry, in the order of
    /// [`DriveKind::required`].
    pub fn check(self, drive: &Drive) -> Result<(), MissingDrive> {
        match self.required().iter().find(|q| drive.get(**q).is_none()) {
            Some(&quantity) => Err(MissingDrive {
                kind: self,
                quantity,
            }),
            None => Ok(()),
        }
    }
}

/// A [`Drive`] lacks an entry its law's [`DriveKind`] requires.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MissingDrive {
    /// The kind that was checked.
    pub kind: DriveKind,
    /// The entry that is `None`.
    pub quantity: Quantity,
}

impl fmt::Display for MissingDrive {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "drive kind {:?} requires the {}, which is not set",
            self.kind, self.quantity
        )
    }
}

impl std::error::Error for MissingDrive {}

/// One parameter of a rate law, with the name it has in the law's paper.
///
/// [`Parameter`] carries value, unit, source and uncertainty but no name; a
/// report and a `docs/data-provenance.md` row need one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NamedParameter {
    /// The symbol or short name, as in the source (for example `"dH0"`).
    pub name: &'static str,
    /// The value with its unit, source and uncertainty.
    pub parameter: Parameter,
}

/// Inclusive limits on one quantity. A side that is `None` is unbounded.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Bounds {
    /// Lowest value in range, inclusive.
    pub min: Option<f64>,
    /// Highest value in range, inclusive.
    pub max: Option<f64>,
}

impl Bounds {
    /// No limit on either side.
    pub const UNBOUNDED: Self = Self {
        min: None,
        max: None,
    };

    /// Limits `[min, max]`.
    #[must_use]
    pub const fn new(min: Option<f64>, max: Option<f64>) -> Self {
        Self { min, max }
    }

    /// True when `value` is within the limits. A NaN is never in range.
    #[must_use]
    pub fn contains(&self, value: f64) -> bool {
        if value.is_nan() {
            return false;
        }
        self.min.is_none_or(|lo| value >= lo) && self.max.is_none_or(|hi| value <= hi)
    }
}

/// Relative slack applied to the oxide-thickness limits in
/// [`Validity::check_thickness`].
///
/// A thickness is built as an integer number of layers times a lattice
/// constant, and that product rounds: `3.0 * 1e-9` is `3.0000000000000004e-9`,
/// one ulp above `3e-9`. Without slack a stack that sits exactly on an
/// inclusive limit would be reported as extrapolating. Four machine epsilons
/// cover the rounding of a short product and are far below any physical
/// difference in thickness.
pub const THICKNESS_REL_TOL: f64 = 4.0 * f64::EPSILON;

/// The range in which a law was validated by its source paper.
///
/// Note, sections 4 and 7: the integrator reports any step outside these
/// limits, so an extrapolation beyond a law's published range is reported,
/// not silently computed. The limits are copied from the paper by the law's
/// own implementation; this type holds none. Default: unbounded everywhere.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Validity {
    /// Local field, V/m.
    pub field: Bounds,
    /// Voltage across the stack, V.
    pub voltage: Bounds,
    /// Current density, A/m².
    pub current_density: Bounds,
    /// Temperature, K.
    pub temperature: Bounds,
    /// Injected carrier flux, 1/(m² s).
    pub injected_flux: Bounds,
    /// Delivered carrier energy, J.
    pub carrier_energy: Bounds,
    /// Oxide thickness, m. Most of the M2 papers state a thickness range
    /// (note, section 2; McPherson and Mogul 1998 do not); it is checked
    /// with [`Validity::check_thickness`].
    pub oxide_thickness: Bounds,
}

impl Validity {
    /// No limits on any quantity.
    pub const UNBOUNDED: Self = Self {
        field: Bounds::UNBOUNDED,
        voltage: Bounds::UNBOUNDED,
        current_density: Bounds::UNBOUNDED,
        temperature: Bounds::UNBOUNDED,
        injected_flux: Bounds::UNBOUNDED,
        carrier_energy: Bounds::UNBOUNDED,
        oxide_thickness: Bounds::UNBOUNDED,
    };

    /// The limits on `quantity`.
    #[must_use]
    pub const fn bounds(&self, quantity: Quantity) -> Bounds {
        match quantity {
            Quantity::Field => self.field,
            Quantity::Voltage => self.voltage,
            Quantity::CurrentDensity => self.current_density,
            Quantity::Temperature => self.temperature,
            Quantity::InjectedFlux => self.injected_flux,
            Quantity::CarrierEnergy => self.carrier_energy,
            Quantity::OxideThickness => self.oxide_thickness,
        }
    }

    /// Every entry of `drive` that is set and outside its limits, in the
    /// order field, voltage, current density, temperature. Empty when the
    /// drive is in range. Entries that are `None` are not checked.
    ///
    /// This allocates a `Vec` on every call. It is meant for set-up and
    /// diagnostics, not for per-step use. For an allocation-free check use
    /// [`Validity::check_thickness`] or [`Bounds::contains`].
    #[must_use]
    pub fn check(&self, drive: &Drive) -> Vec<OutOfRange> {
        [
            Quantity::Field,
            Quantity::Voltage,
            Quantity::CurrentDensity,
            Quantity::Temperature,
            Quantity::InjectedFlux,
            Quantity::CarrierEnergy,
        ]
        .into_iter()
        .filter_map(|quantity| {
            let value = drive.get(quantity)?;
            self.out_of_range(quantity, value)
        })
        .collect()
    }

    /// `Some` when the oxide thickness `t_ox` (m) is outside the limits.
    #[must_use]
    ///
    /// The limits are widened by [`THICKNESS_REL_TOL`] so that a thickness
    /// built as `n * a0` and equal to a limit in exact arithmetic is not
    /// reported because of rounding. The returned [`OutOfRange::bounds`] are
    /// the published, unwidened limits.
    pub fn check_thickness(&self, t_ox: f64) -> Option<OutOfRange> {
        let bounds = self.bounds(Quantity::OxideThickness);
        let widened = Bounds {
            min: bounds.min.map(|lo| lo - lo.abs() * THICKNESS_REL_TOL),
            max: bounds.max.map(|hi| hi + hi.abs() * THICKNESS_REL_TOL),
        };
        (!widened.contains(t_ox)).then_some(OutOfRange {
            quantity: Quantity::OxideThickness,
            value: t_ox,
            bounds,
        })
    }

    fn out_of_range(&self, quantity: Quantity, value: f64) -> Option<OutOfRange> {
        let bounds = self.bounds(quantity);
        (!bounds.contains(value)).then_some(OutOfRange {
            quantity,
            value,
            bounds,
        })
    }
}

/// A quantity outside a law's [`Validity`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OutOfRange {
    /// The quantity out of range.
    pub quantity: Quantity,
    /// Its value, in [`Quantity::unit`].
    pub value: f64,
    /// The limits it violates.
    pub bounds: Bounds,
}

impl fmt::Display for OutOfRange {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let side = |b: Option<f64>| b.map_or_else(|| "unbounded".to_owned(), |v| format!("{v:e}"));
        write!(
            f,
            "{} {:e} {} is outside the validated range [{}, {}]",
            self.quantity,
            self.value,
            self.quantity.unit(),
            side(self.bounds.min),
            side(self.bounds.max)
        )
    }
}

impl OutOfRange {
    /// Appends to `kept` every warning of `found` whose
    /// [`quantity`](Self::quantity) is not recorded yet, in the order found.
    ///
    /// The first warning of a quantity is the one kept, with its value and
    /// bounds; a later warning of the same quantity is dropped, and a new
    /// quantity appends after those already there. The order of `found` is
    /// the caller's traversal, so the warning kept is the first one that
    /// traversal meets.
    pub fn keep_first<'a>(kept: &mut Vec<Self>, found: impl IntoIterator<Item = &'a Self>) {
        for o in found {
            if !kept.iter().any(|f| f.quantity == o.quantity) {
                kept.push(*o);
            }
        }
    }
}

/// A defect-generation rate law (note, section 4).
///
/// Object-safe and `Send + Sync`, so the integrator can hold a
/// `Box<dyn GenerationRate>` and share it across sample threads.
///
/// Contract:
///
/// - **Input.** A [`Drive`] that has passed [`DriveKind::check`] for
///   [`GenerationRate::drive_kind`]. A law may panic on a drive that has not.
/// - **Output.** The rate at which one vacant cell becomes a defect, in 1/s,
///   finite and non-negative. A law that gives no generation in some regime
///   (hydrogen release below its injection threshold, note section 7)
///   returns `0.0` there.
/// - **Physics.** Each implementation cites its paper and copies its
///   equation, parameters and validity range from it (`CONTRIBUTING.md`,
///   "Citation marks"). A law whose rate depends on which neighbours are
///   defective cannot be written against this trait (note, section 4).
pub trait GenerationRate: Send + Sync {
    /// Short name, used in reports and provenance rows.
    fn name(&self) -> &'static str;

    /// Which [`Drive`] entries [`GenerationRate::rate`] reads.
    fn drive_kind(&self) -> DriveKind;

    /// Rate at which one vacant cell becomes a defect, 1/s
    /// (`λ = λ_ref · AF(drive, T)`, note section 3).
    fn rate(&self, drive: &Drive) -> f64;

    /// True if the rate depends on time only through drive entries that a
    /// stress profile fixes in advance (field, voltage, temperature). In
    /// other words, the law does not read [`Drive::current_density`], which
    /// defects change once conduction feedback exists (M4, note section 6).
    ///
    /// For a drive that is uniform over the cells (M2), such a law's rate is
    /// `g(t)` with `shape ≡ 1`, so the integrator may use the exact time
    /// change `Γ(t) = ∫₀ᵗ g` of the next-reaction integrator (note, section
    /// 5.2; Gibson and Bruck 2000).
    ///
    /// The flag claims nothing about per-cell fields (M3). Separability there
    /// also needs `rate(c·E) = h(c)·rate(E)`. M3 adds that to the trait as
    /// its own statement and does not reinterpret this flag.
    fn is_separable(&self) -> bool;

    /// How the rate responds when every cell's field is multiplied by a
    /// common factor `c > 0` (see [`FieldScaling`]).
    ///
    /// Provided, so a law that makes no claim keeps the default
    /// [`FieldScaling::General`]. It is a separate statement from
    /// [`GenerationRate::is_separable`], which is not changed: the 1/E law is
    /// separable in the M2 sense (it reads no current density) and is not
    /// scale-separable, because `rate(c·E) / rate(E)` depends on `E`. A law
    /// that does not read the field (a voltage-driven law) also keeps the
    /// default.
    fn field_scaling(&self) -> FieldScaling {
        FieldScaling::General
    }

    /// How the rate responds when a cell's temperature changes, other drive
    /// entries fixed (see [`TemperatureScaling`]).
    ///
    /// Provided, so a law that makes no claim keeps the default
    /// [`TemperatureScaling::General`]. A separate statement from
    /// [`GenerationRate::is_separable`], which is not changed. A law whose
    /// activation energy depends on the field or the current (the
    /// thermochemical E model, `ΔH(E) = ΔH₀ − p_eff E`) keeps the default:
    /// its ratio between two temperatures changes with the drive.
    fn temperature_scaling(&self) -> TemperatureScaling {
        TemperatureScaling::General
    }

    /// Whether the law declares its rate monotone in the temperature `T`
    /// (rising or falling) at **every** drive, other drive entries fixed.
    ///
    /// Provided, with the default `false`: no claim. The per-cell
    /// early-exit bound of [`crate::integrator::Path::PerCellTimeChange`]
    /// needs every cell's rate to lie between the rates at its bin's lowest
    /// and highest temperature at every drive of the stress; monotonicity in
    /// `T` gives that. [`crate::integrator::Problem::with_temperatures`]
    /// uses the bound only when this returns `true` **and** its spot check
    /// (the envelope at `t = 0`, the breakpoints and a finite end time)
    /// passes; the spot check stays as a guard against a false declaration.
    /// A law that cannot argue the property for all drives keeps the
    /// default and every cell is solved. See design note section 5.4.
    fn monotone_in_temperature(&self) -> bool {
        false
    }

    /// The law's parameters, each with value, unit, source and uncertainty.
    /// The absolute scale `λ_ref` is among them, `assumed` until calibrated
    /// (note, section 3).
    fn parameters(&self) -> &[NamedParameter];

    /// The range in which the source paper validated the law (note,
    /// sections 4 and 7).
    fn validity(&self) -> Validity;

    /// Which branch of its yield the law uses at `drive`, for a law whose
    /// yield has more than one (hydrogen release: power law below 3.5 eV,
    /// table above). Reported next to [`GenerationRate::validity`] so a
    /// caller that checks the range also sees the branch; evaluate it per
    /// layer in a stack, with that layer's drive. `None` (the default) for a
    /// law with one form, and for a drive that lacks the quantity the yield
    /// reads.
    fn yield_branch(&self, _drive: &Drive) -> Option<YieldBranch> {
        None
    }
}

/// The branch of a piecewise yield used at one drive; see
/// [`GenerationRate::yield_branch`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum YieldBranch {
    /// The fitted power law of the low-energy region.
    PowerLaw,
    /// The tabulated high-energy yield, read from the source figure.
    TabulatedHighEnergy,
}

impl fmt::Display for YieldBranch {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::PowerLaw => "power law",
            Self::TabulatedHighEnergy => "tabulated high-energy yield",
        })
    }
}

/// A rate-law parameter that the law cannot use, as reported by the
/// fallible `try_new` constructors.
///
/// Convention: `new` stays where it is infallible or takes trusted literals.
/// A law whose inputs are validated provides `try_new`, which returns
/// `Result<Self, InvalidParameter>`; where a panicking `new` also exists it
/// delegates to `try_new`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct InvalidParameter {
    /// The parameter's symbol, as in [`GenerationRate::parameters`].
    pub name: &'static str,
    /// What is wrong with it.
    pub reason: &'static str,
}

impl fmt::Display for InvalidParameter {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "rate-law parameter {}: {}", self.name, self.reason)
    }
}

impl std::error::Error for InvalidParameter {}

/// Checks a law's parameters in the order its constructor takes them and
/// pairs each with its name.
///
/// `names` holds the symbol and the SI unit label of each parameter,
/// `values` the caller's parameters and `sign_ok` whether each value has the
/// sign its law requires. A parameter is refused if its unit label differs
/// from the one in `names`, else if its entry in `sign_ok` is `false`, so a
/// value wrong in both is refused for its unit label; of several parameters
/// at fault, only the first is named. The sign message is "must not be
/// negative" for `lambda_ref`, which may be zero, and "must be positive" for
/// any other parameter.
///
/// On success each parameter is returned as it was given, with its source
/// and its uncertainty.
///
/// # Errors
///
/// [`InvalidParameter`] naming the first parameter refused.
fn checked_parameters<const N: usize>(
    names: &[(&'static str, &'static str); N],
    values: [Parameter; N],
    sign_ok: [bool; N],
) -> Result<[NamedParameter; N], InvalidParameter> {
    for (i, &(name, unit)) in names.iter().enumerate() {
        if values[i].unit() != unit {
            return Err(InvalidParameter {
                name,
                reason: "unit label differs from the SI unit the law expects",
            });
        }
        if !sign_ok[i] {
            return Err(InvalidParameter {
                name,
                reason: if name == "lambda_ref" {
                    "must not be negative"
                } else {
                    "must be positive"
                },
            });
        }
    }
    Ok(std::array::from_fn(|i| NamedParameter {
        name: names[i].0,
        parameter: values[i],
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parameter::Source;

    // A stub power law in the local field: rate = λ_ref (E / E_ref)^n. Not a
    // physics model; every constant is assumed. It reads no current density,
    // so the M2 flag is true. It also has the per-cell scaling property
    // rate(c·E) = c^n·rate(E), which is beyond the M2 flag and is declared
    // through `field_scaling`.
    struct FieldStub {
        params: [NamedParameter; 3],
    }

    impl FieldStub {
        fn new() -> Self {
            Self {
                params: [
                    NamedParameter {
                        name: "lambda_ref",
                        parameter: Parameter::assumed(2.0, "1/s"),
                    },
                    NamedParameter {
                        name: "E_ref",
                        parameter: Parameter::assumed(1.0e9, "V/m"),
                    },
                    NamedParameter {
                        name: "n",
                        parameter: Parameter::assumed(3.0, "1"),
                    },
                ],
            }
        }
    }

    impl GenerationRate for FieldStub {
        fn name(&self) -> &'static str {
            "field-stub"
        }
        fn drive_kind(&self) -> DriveKind {
            DriveKind::Field
        }
        fn rate(&self, drive: &Drive) -> f64 {
            let [lambda, e_ref, n] = self.params.map(|p| p.parameter.value());
            let e = drive.field.expect("checked by DriveKind::check");
            lambda * (e / e_ref).powf(n)
        }
        fn is_separable(&self) -> bool {
            true
        }
        fn field_scaling(&self) -> FieldScaling {
            FieldScaling::PowerLaw { exponent: 3.0 }
        }
        fn parameters(&self) -> &[NamedParameter] {
            &self.params
        }
        fn validity(&self) -> Validity {
            Validity {
                field: Bounds::new(Some(0.0), Some(2.0e9)),
                temperature: Bounds::new(Some(250.0), Some(450.0)),
                oxide_thickness: Bounds::new(Some(2.0e-9), Some(1.0e-8)),
                ..Validity::UNBOUNDED
            }
        }
    }

    // A stub current-driven law: rate = k J (1 + V / V_ref). Not separable.
    struct CurrentStub;

    impl GenerationRate for CurrentStub {
        fn name(&self) -> &'static str {
            "current-stub"
        }
        fn drive_kind(&self) -> DriveKind {
            DriveKind::VoltageAndCurrent
        }
        fn rate(&self, drive: &Drive) -> f64 {
            let j = drive.current_density.expect("checked");
            let v = drive.voltage.expect("checked");
            1.0e-3 * j * (1.0 + v / 4.0)
        }
        fn is_separable(&self) -> bool {
            false
        }
        fn parameters(&self) -> &[NamedParameter] {
            &[]
        }
        fn validity(&self) -> Validity {
            Validity::default()
        }
    }

    /// Checks a declared [`FieldScaling::PowerLaw`] against the law itself:
    /// `rate(c·E) = c^n·rate(E)` to 1e-12 relative, over a grid of `c`.
    /// Fails for a law that declares [`FieldScaling::General`], since it
    /// makes no claim to check.
    pub(crate) fn assert_declared_field_scaling(law: &dyn GenerationRate, field: f64) {
        let FieldScaling::PowerLaw { exponent } = law.field_scaling() else {
            panic!("{} declares no power-law field scaling", law.name());
        };
        let base = law.rate(&Drive::new(300.0).with_field(field));
        for c in [0.25, 0.5, 1.0, 2.0, 3.5] {
            let got = law.rate(&Drive::new(300.0).with_field(c * field));
            let want = c.powf(exponent) * base;
            assert!(
                (got - want).abs() <= 1e-12 * want.abs(),
                "{}: rate({c}·E) = {got}, want {want}",
                law.name()
            );
        }
    }

    /// Temperatures of the grid on which [`assert_declared_temperature_scaling`]
    /// checks a declaration, K. Illustrative, `assumed`.
    pub(crate) const TEMPERATURE_GRID: [f64; 6] = [250.0, 300.0, 350.0, 413.15, 500.0, 700.0];

    /// Checks a declared [`TemperatureScaling::Arrhenius`] against the law
    /// itself: for every drive in `drives` and every pair `T, T'` of
    /// [`TEMPERATURE_GRID`], `rate(d, T) / rate(d, T') = exp[(E_a/k)(1/T' −
    /// 1/T)]` to 1e-12 relative, wherever `rate(d, T')` is non-zero, and the
    /// rate is zero at `T` wherever it is zero at `T'`. The temperature of
    /// each drive is ignored. Panics for a law that declares
    /// [`TemperatureScaling::General`], and for a false declaration.
    pub(crate) fn assert_declared_temperature_scaling(law: &dyn GenerationRate, drives: &[Drive]) {
        let scaling = law.temperature_scaling();
        let TemperatureScaling::Arrhenius { activation_energy } = scaling else {
            panic!("{} declares no Arrhenius temperature scaling", law.name());
        };
        assert!(
            activation_energy.is_finite(),
            "{}: E_a not finite",
            law.name()
        );
        let mut checked = 0;
        for d in drives {
            law.drive_kind()
                .check(d)
                .expect("drive carries the law's entries");
            let at = |t: f64| {
                law.rate(&Drive {
                    temperature: t,
                    ..*d
                })
            };
            for &t in &TEMPERATURE_GRID {
                for &t_prime in &TEMPERATURE_GRID {
                    let (r, r_prime) = (at(t), at(t_prime));
                    if r_prime == 0.0 {
                        assert_eq!(
                            r,
                            0.0,
                            "{}: zero at {t_prime} K but not at {t} K",
                            law.name()
                        );
                        continue;
                    }
                    // The weight of a cell at T against a clock at T'.
                    let want = scaling.weight(t_prime, t).expect("Arrhenius");
                    let got = r / r_prime;
                    assert!(
                        (got - want).abs() <= 1e-12 * want,
                        "{}: rate({t} K) / rate({t_prime} K) = {got}, declared {want}",
                        law.name()
                    );
                    checked += 1;
                }
            }
        }
        assert!(
            checked > 0,
            "{}: every rate on the grid is zero",
            law.name()
        );
    }

    /// What a built law reports, the parameters it was given, or its
    /// refusal of them.
    type Reported = Result<Vec<NamedParameter>, InvalidParameter>;

    /// Checks the first-error contract of a fallible law constructor for the
    /// law whose valid parameters are `good`, named `names` in the same
    /// order. `build` calls the constructor with one parameter per entry of
    /// `good` and returns the parameters the built law reports.
    ///
    /// - The law reports the parameters it was given, in that order, each
    ///   under its name and with the source and uncertainty it carried.
    /// - With two parameters at fault, the error names the first, whichever
    ///   fault each has.
    /// - A parameter with a wrong unit label and a wrong sign is refused for
    ///   its unit label.
    ///
    /// The faults are a wrong unit label, and a wrong sign: a negative
    /// `lambda_ref` and zero for any other parameter. A parameter the law
    /// accepts at that value has no sign fault to pair.
    pub(crate) fn assert_first_error_wins(
        names: &[&'static str],
        good: &[Parameter],
        build: &dyn Fn(&[Parameter]) -> Reported,
    ) {
        assert_eq!(names.len(), good.len(), "one name per parameter");
        let with = |faults: &[(usize, Parameter)]| {
            let mut p = good.to_vec();
            for &(i, fault) in faults {
                p[i] = fault;
            }
            p
        };
        let wrong_label = |i: usize| {
            if good[i].unit() == "eV" {
                "J"
            } else {
                "eV"
            }
        };
        let fault_value = |i: usize| {
            if names[i] == "lambda_ref" {
                -1.0
            } else {
                0.0
            }
        };
        let wrong_unit = |i: usize| Parameter::assumed(good[i].value(), wrong_label(i));
        let wrong_sign = |i: usize| Parameter::assumed(fault_value(i), good[i].unit());
        let both = |i: usize| Parameter::assumed(fault_value(i), wrong_label(i));
        let unit_error = |i: usize| InvalidParameter {
            name: names[i],
            reason: "unit label differs from the SI unit the law expects",
        };
        let refused = |faults: &[(usize, Parameter)]| {
            build(&with(faults)).expect_err("a parameter is at fault")
        };

        let cited: Vec<Parameter> = good
            .iter()
            .map(|&p| {
                Parameter::new(
                    p.value(),
                    p.unit(),
                    Source::Citation("doi:test"),
                    Some(0.05),
                )
            })
            .collect();
        for given in [good, cited.as_slice()] {
            let want: Vec<_> = names
                .iter()
                .zip(given)
                .map(|(&name, &parameter)| NamedParameter { name, parameter })
                .collect();
            assert_eq!(build(given).expect("valid parameters"), want);
        }

        let sign_fault: Vec<Option<Parameter>> = (0..good.len())
            .map(|i| {
                let fault = wrong_sign(i);
                build(&with(&[(i, fault)])).is_err().then_some(fault)
            })
            .collect();
        let faults = |i: usize| [Some(wrong_unit(i)), sign_fault[i]].into_iter().flatten();
        for i in 0..good.len() {
            let alone = |fault: Parameter| refused(&[(i, fault)]);
            assert_eq!(alone(wrong_unit(i)), unit_error(i));
            assert_eq!(alone(both(i)), unit_error(i));
            if let Some(fault) = sign_fault[i] {
                assert_eq!(alone(fault).name, names[i]);
            }
            for j in i + 1..good.len() {
                for f_i in faults(i) {
                    for f_j in faults(j) {
                        let err = refused(&[(i, f_i), (j, f_j)]);
                        assert_eq!(
                            err.name, names[i],
                            "{} and {} both at fault",
                            names[i], names[j]
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn arrhenius_weight_is_the_formula_and_exactly_one_at_the_reference() {
        let e_a = 1.0e-19; // J, assumed
        let s = TemperatureScaling::Arrhenius {
            activation_energy: e_a,
        };
        for t in TEMPERATURE_GRID {
            assert_eq!(s.weight(t, t), Some(1.0));
        }
        let k = BOLTZMANN.value();
        let want = (e_a / k * (1.0 / 300.0 - 1.0 / 400.0)).exp();
        let got = s.weight(300.0, 400.0).unwrap();
        assert!((got - want).abs() <= 1e-15 * want);
        assert!(got > 1.0, "a hotter cell is faster for E_a > 0");
        assert_eq!(TemperatureScaling::General.weight(300.0, 400.0), None);
        assert_eq!(
            CurrentStub.temperature_scaling(),
            TemperatureScaling::General
        );
    }

    /// The field stub with a false temperature declaration: its rate reads
    /// no temperature, so any `E_a > 0` is wrong.
    struct FalselyArrhenius(FieldStub);

    impl GenerationRate for FalselyArrhenius {
        fn name(&self) -> &'static str {
            "falsely-arrhenius"
        }
        fn drive_kind(&self) -> DriveKind {
            self.0.drive_kind()
        }
        fn rate(&self, drive: &Drive) -> f64 {
            self.0.rate(drive)
        }
        fn is_separable(&self) -> bool {
            true
        }
        fn temperature_scaling(&self) -> TemperatureScaling {
            TemperatureScaling::Arrhenius {
                activation_energy: 1.0e-19,
            }
        }
        fn parameters(&self) -> &[NamedParameter] {
            self.0.parameters()
        }
        fn validity(&self) -> Validity {
            self.0.validity()
        }
    }

    #[test]
    #[should_panic(expected = "declared")]
    fn a_false_temperature_declaration_fails_the_helper() {
        let law = FalselyArrhenius(FieldStub::new());
        assert_declared_temperature_scaling(&law, &[Drive::new(300.0).with_field(1.0e9)]);
    }

    #[test]
    fn cell_rates_reads_each_cells_temperature() {
        let law = FieldStub::new();
        let drive = Drive::new(300.0).with_field(2.0e9);
        let rates = cell_rates(&law, &drive, &[Some(300.0), None, Some(400.0)]).unwrap();
        assert_eq!(rates, [Some(16.0), None, Some(16.0)]);
        let err = cell_rates(&CurrentStub, &drive, &[Some(300.0)]).unwrap_err();
        assert_eq!(err.quantity, Quantity::Voltage);
    }

    #[test]
    fn rates_from_drives_maps_each_drive_and_refuses_a_missing_entry() {
        let law = FieldStub::new();
        let d = |e: f64| Some(Drive::new(300.0).with_field(e));
        let rates = rates_from_drives(&law, &[d(1.0e9), None, d(2.0e9)]).unwrap();
        assert_eq!(rates, [Some(2.0), None, Some(16.0)]);
        assert_eq!(
            rates_from_drives(&law, &[None, None]).unwrap(),
            [None, None]
        );
        let err = rates_from_drives(&law, &[d(1.0e9), Some(Drive::new(300.0))]).unwrap_err();
        assert_eq!(err.quantity, Quantity::Field);
    }

    #[test]
    fn declared_power_law_scaling_holds_for_the_stub() {
        assert_eq!(
            FieldStub::new().field_scaling(),
            FieldScaling::PowerLaw { exponent: 3.0 }
        );
        assert_declared_field_scaling(&FieldStub::new(), 6.0e8);
    }

    #[test]
    fn laws_default_to_no_scaling_claim() {
        assert_eq!(CurrentStub.field_scaling(), FieldScaling::General);
    }

    const KINDS: [DriveKind; 4] = [
        DriveKind::Field,
        DriveKind::Voltage,
        DriveKind::FieldAndCurrent,
        DriveKind::VoltageAndCurrent,
    ];

    #[test]
    fn each_kind_accepts_exactly_the_drives_with_its_entries() {
        let t = 300.0;
        let drives = [
            (Drive::new(t), [false, false, false, false]),
            (Drive::new(t).with_field(1e9), [true, false, false, false]),
            (Drive::new(t).with_voltage(3.0), [false, true, false, false]),
            (
                Drive::new(t).with_current_density(1.0),
                [false, false, false, false],
            ),
            (
                Drive::new(t).with_field(1e9).with_current_density(1.0),
                [true, false, true, false],
            ),
            (
                Drive::new(t).with_voltage(3.0).with_current_density(1.0),
                [false, true, false, true],
            ),
            (
                Drive::new(t)
                    .with_field(1e9)
                    .with_voltage(3.0)
                    .with_current_density(1.0),
                [true, true, true, true],
            ),
        ];
        for (drive, expected) in drives {
            for (kind, ok) in KINDS.into_iter().zip(expected) {
                assert_eq!(kind.check(&drive).is_ok(), ok, "{kind:?} on {drive:?}");
            }
        }
    }

    #[test]
    fn field_and_current_with_only_a_field_names_the_current() {
        let drive = Drive::new(300.0).with_field(1e9);
        let err = DriveKind::FieldAndCurrent.check(&drive).unwrap_err();
        assert_eq!(
            err,
            MissingDrive {
                kind: DriveKind::FieldAndCurrent,
                quantity: Quantity::CurrentDensity,
            }
        );
        assert_eq!(
            err.to_string(),
            "drive kind FieldAndCurrent requires the current density, which is not set"
        );
    }

    #[test]
    fn empty_drive_reports_the_first_required_entry() {
        let drive = Drive::new(300.0);
        assert_eq!(
            DriveKind::VoltageAndCurrent
                .check(&drive)
                .unwrap_err()
                .quantity,
            Quantity::Voltage
        );
    }

    #[test]
    fn rate_on_a_known_drive() {
        let law = FieldStub::new();
        let drive = Drive::new(300.0).with_field(2.0e9);
        law.drive_kind().check(&drive).unwrap();
        // 2 * (2e9 / 1e9)^3 = 16.
        assert_eq!(law.rate(&drive), 16.0);
        let drive = Drive::new(300.0)
            .with_voltage(4.0)
            .with_current_density(10.0);
        // 1e-3 * 10 * (1 + 1) = 0.02.
        assert!((CurrentStub.rate(&drive) - 0.02).abs() < 1e-15);
    }

    #[test]
    fn separable_law_factorises_into_cell_and_time() {
        let law = FieldStub::new();
        assert!(law.is_separable());
        // Beyond the M2 flag: per-cell scaling. Two cells with field factors c, under a ramped uniform field E(t).
        let cells = [0.7, 1.3];
        let ratio_at = |e: f64| {
            let r = cells.map(|c| law.rate(&Drive::new(300.0).with_field(c * e)));
            r[0] / r[1]
        };
        let r0 = ratio_at(0.5e9);
        for e in [0.8e9, 1.1e9, 1.7e9] {
            assert!((ratio_at(e) / r0 - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn current_driven_law_is_not_separable() {
        let law = CurrentStub;
        assert!(law
            .drive_kind()
            .required()
            .contains(&Quantity::CurrentDensity));
        assert!(!law.is_separable());
    }

    #[test]
    fn laws_are_usable_as_trait_objects() {
        let laws: Vec<Box<dyn GenerationRate>> =
            vec![Box::new(FieldStub::new()), Box::new(CurrentStub)];
        let drive = Drive::new(300.0)
            .with_field(1.0e9)
            .with_voltage(4.0)
            .with_current_density(10.0);
        let names: Vec<_> = laws.iter().map(|l| l.name()).collect();
        assert_eq!(names, ["field-stub", "current-stub"]);
        for law in &laws {
            law.drive_kind().check(&drive).unwrap();
            assert!(law.rate(&drive).is_finite());
        }
        fn assert_send_sync<T: Send + Sync + ?Sized>() {}
        assert_send_sync::<dyn GenerationRate>();
    }

    #[test]
    fn stub_parameters_are_assumed() {
        let law = FieldStub::new();
        let names: Vec<_> = law.parameters().iter().map(|p| p.name).collect();
        assert_eq!(names, ["lambda_ref", "E_ref", "n"]);
        assert!(law.parameters().iter().all(|p| p.parameter.is_assumed()));
    }

    #[test]
    fn validity_reports_out_of_range_entries() {
        let v = FieldStub::new().validity();
        assert!(v.check(&Drive::new(300.0).with_field(1.0e9)).is_empty());
        let out = v.check(&Drive::new(500.0).with_field(3.0e9).with_voltage(1e6));
        let q: Vec<_> = out.iter().map(|o| o.quantity).collect();
        // Voltage is unbounded for this law, so only field and temperature.
        assert_eq!(q, [Quantity::Field, Quantity::Temperature]);
        assert_eq!(out[0].value, 3.0e9);
        assert_eq!(
            out[0].to_string(),
            "field 3e9 V/m is outside the validated range [0e0, 2e9]"
        );
        assert!(v.check_thickness(5.0e-9).is_none());
        assert_eq!(
            v.check_thickness(1.0e-9).map(|o| o.quantity),
            Some(Quantity::OxideThickness)
        );
    }

    #[test]
    fn keep_first_keeps_the_first_warning_of_each_quantity() {
        /// A warning of `quantity` at `value`, outside `[min, max]`.
        fn warning(
            quantity: Quantity,
            value: f64,
            min: Option<f64>,
            max: Option<f64>,
        ) -> OutOfRange {
            OutOfRange {
                quantity,
                value,
                bounds: Bounds::new(min, max),
            }
        }
        let first = vec![
            warning(Quantity::Voltage, 6.5, Some(1.0), Some(6.0)),
            warning(Quantity::Field, 3.0e9, Some(0.0), Some(2.0e9)),
        ];
        let mut kept: Vec<OutOfRange> = Vec::new();
        OutOfRange::keep_first(&mut kept, &first);
        assert_eq!(
            kept,
            [
                warning(Quantity::Voltage, 6.5, Some(1.0), Some(6.0)),
                warning(Quantity::Field, 3.0e9, Some(0.0), Some(2.0e9)),
            ]
        );

        // Later findings, as an iterator over the samples of a run yields
        // them: a quantity not recorded yet, between recorded quantities at
        // other values and with other bounds.
        let later = [
            warning(Quantity::Field, 4.0e9, Some(0.0), Some(1.0e9)),
            warning(Quantity::Temperature, 500.0, None, Some(450.0)),
            warning(Quantity::Voltage, 7.0, Some(1.0), Some(6.0)),
        ];
        OutOfRange::keep_first(&mut kept, later.iter());
        assert_eq!(
            kept,
            [
                warning(Quantity::Voltage, 6.5, Some(1.0), Some(6.0)),
                warning(Quantity::Field, 3.0e9, Some(0.0), Some(2.0e9)),
                warning(Quantity::Temperature, 500.0, None, Some(450.0)),
            ]
        );

        // Findings of recorded quantities only leave `kept` as it was.
        let before = kept.clone();
        OutOfRange::keep_first(&mut kept, &later);
        assert_eq!(kept, before);
    }

    #[test]
    fn thickness_limits_tolerate_product_rounding() {
        let limits = Bounds::new(Some(1.4e-9), Some(3.0e-9));
        let v = Validity {
            oxide_thickness: limits,
            ..Validity::UNBOUNDED
        };
        // 3 * 1e-9 is one ulp above 3e-9 in binary floating point.
        assert_ne!(3.0 * 1e-9, 3.0e-9);
        assert!(v.check_thickness(3.0 * 1e-9).is_none());
        assert!(v.check_thickness(14.0 * 1e-10).is_none());
        assert!(v.check_thickness(3.0e-9 * (1.0 + f64::EPSILON)).is_none());
        assert!(v.check_thickness(1.4e-9 * (1.0 - f64::EPSILON)).is_none());
        for bad in [4.2e-9, 1.0e-9, 3.0e-9 * 1.001, 1.4e-9 * 0.999, f64::NAN] {
            let out = v.check_thickness(bad).expect("outside the limits");
            assert_eq!(out.bounds, limits);
        }
        // Bounds::contains itself stays exact.
        assert!(!limits.contains(3.0 * 1e-9));
    }

    #[test]
    fn bounds_are_inclusive_and_refuse_nan() {
        let b = Bounds::new(Some(1.0), Some(2.0));
        assert!(b.contains(1.0) && b.contains(2.0));
        assert!(!b.contains(0.999) && !b.contains(2.001) && !b.contains(f64::NAN));
        assert!(Bounds::UNBOUNDED.contains(f64::INFINITY));
        assert!(!Bounds::UNBOUNDED.contains(f64::NAN));
        let upper_only = Bounds::new(None, Some(0.0));
        assert!(upper_only.contains(-1.0e30) && !upper_only.contains(1.0e-30));
        assert_eq!(Bounds::default(), Bounds::UNBOUNDED);
    }

    #[test]
    fn unset_entries_are_not_range_checked() {
        let v = Validity {
            voltage: Bounds::new(Some(10.0), None),
            ..Validity::UNBOUNDED
        };
        assert!(v.check(&Drive::new(300.0)).is_empty());
        assert_eq!(Drive::new(300.0).get(Quantity::OxideThickness), None);
    }
}

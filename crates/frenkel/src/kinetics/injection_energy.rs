//! A polarity-dependent generation law: yield set by the energy the injected
//! carriers deliver, flux set by the cathode.
//!
//! This is the hydrogen-release law of Suñé and Wu (2004)
//! ([`super::hydrogen_release`], **\[read\]**, doi:10.1103/PhysRevLett.92.087601)
//! with its two drives taken from the conduction solve instead of from `|V|`:
//!
//! ```text
//! λ = λ_ref · (Φ / Φ_ref) · (E_c / E_ref)^m
//! ```
//!
//! - `Φ` is the carrier flux injected at the cathode (the paper's "injected
//!   electron flux `J/q`"), so the cathode and its barrier set the rate.
//! - `E_c` is the energy the carriers deliver at the layer's anode-side
//!   interface. The paper makes the yield `ζ` a function of the maximum
//!   electron energy at the anode, `E_max`, and states `E_max = qV` only for
//!   ballistic transport with the FET in accumulation (p. 087601-2). This law
//!   does not assume that: the conduction solve supplies the energy for the
//!   stack at hand ([`crate::conduction::stack::Injection`]).
//!
//! The form, the exponent `m = 38` and every reference value are those of
//! [`super::hydrogen_release::HydrogenRelease`], and the rate is **computed
//! by that law** (`E_c / q` as its voltage, `q Φ` as its current density), so
//! there is one implementation of `ζ(E_max)`. What this law adds is the
//! source of its drives, and with it the dependence on polarity.
//!
//! # Sources and what is unverified
//!
//! The functional form is read from Suñé and Wu (2004). The use of the
//! delivered energy at an internal interface, as the energy that drives
//! generation in the layer behind it, is **this note's extension, `unverified`**:
//! the paper treats a single oxide with one anode. Vogel et al., IEEE Trans.
//! Electron Devices 47, 1183 (2000), DiMaria, J. Appl. Phys. 86, 2100 (1999)
//! and Brewer et al., Appl. Phys. Lett. 85, 4133 (2004) were supplied with the
//! issue and **not read**; nothing here is taken from them.
//!
//! # Validity
//!
//! The paper's limits carry over: energies of 1.9 to 3.5 eV, the ballistic
//! flux range, 140 °C only. Outside them [`crate::kinetics::Validity::check`]
//! reports the drive.

use crate::constants::ELEMENTARY_CHARGE;
use crate::kinetics::hydrogen_release::HydrogenRelease;
use crate::kinetics::{
    Bounds, Drive, DriveKind, GenerationRate, NamedParameter, TemperatureScaling, Validity,
};

/// The polarity-dependent law; see the module documentation.
#[derive(Debug, Clone, PartialEq)]
pub struct InjectionEnergy {
    base: HydrogenRelease,
}

impl InjectionEnergy {
    /// The law with the parameters of [`HydrogenRelease::new`].
    #[must_use]
    pub const fn new() -> Self {
        Self {
            base: HydrogenRelease::new(),
        }
    }
}

impl Default for InjectionEnergy {
    fn default() -> Self {
        Self::new()
    }
}

impl GenerationRate for InjectionEnergy {
    fn name(&self) -> &'static str {
        "injection-energy"
    }

    fn drive_kind(&self) -> DriveKind {
        DriveKind::FluxAndEnergy
    }

    /// `λ_ref · (Φ / Φ_ref) · (E_c / E_ref)^m`, 1/s. Panics if either drive
    /// is unset (the caller runs [`DriveKind::check`] first).
    fn rate(&self, drive: &Drive) -> f64 {
        let flux = drive
            .injected_flux
            .expect("injection energy reads the injected flux; run DriveKind::check first");
        let energy = drive
            .carrier_energy
            .expect("injection energy reads the carrier energy; run DriveKind::check first");
        let q = ELEMENTARY_CHARGE.value();
        self.base.rate(
            &Drive::new(drive.temperature)
                .with_voltage(energy / q)
                .with_current_density(flux * q),
        )
    }

    /// `false`: the flux comes from the conduction solve and changes with the
    /// defect set, as the current density does for hydrogen release.
    fn is_separable(&self) -> bool {
        false
    }

    fn temperature_scaling(&self) -> TemperatureScaling {
        self.base.temperature_scaling()
    }

    fn parameters(&self) -> &[NamedParameter] {
        self.base.parameters()
    }

    /// The limits of [`HydrogenRelease`] restated in this law's drives
    /// (`E_c = q V`, `Φ = J / q`).
    fn validity(&self) -> Validity {
        let q = ELEMENTARY_CHARGE.value();
        let v = self.base.validity();
        let scale = |b: Bounds, k: f64| Bounds::new(b.min.map(|x| x * k), b.max.map(|x| x * k));
        Validity {
            carrier_energy: scale(v.voltage, q),
            injected_flux: scale(v.current_density, 1.0 / q),
            temperature: v.temperature,
            oxide_thickness: v.oxide_thickness,
            ..Validity::UNBOUNDED
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kinetics::Quantity;

    const T: f64 = 413.15;

    #[test]
    fn equals_hydrogen_release_at_the_same_energy_and_flux() {
        let q = ELEMENTARY_CHARGE.value();
        let law = InjectionEnergy::new();
        let hr = HydrogenRelease::new();
        for (v, j) in [(2.0, 1.0e3), (3.0, 5.0e4)] {
            let a = law.rate(
                &Drive::new(T)
                    .with_carrier_energy(v * q)
                    .with_injected_flux(j / q),
            );
            let b = hr.rate(&Drive::new(T).with_voltage(v).with_current_density(j));
            assert!((a - b).abs() <= 1e-12 * b.abs(), "{a:e} vs {b:e}");
        }
    }

    #[test]
    fn missing_drive_is_named() {
        let err = InjectionEnergy::new()
            .drive_kind()
            .check(&Drive::new(T).with_injected_flux(1.0))
            .unwrap_err();
        assert_eq!(err.quantity, Quantity::CarrierEnergy);
    }

    #[test]
    fn validity_flags_energy_outside_the_paper_range() {
        let q = ELEMENTARY_CHARGE.value();
        let law = InjectionEnergy::new();
        let d = Drive::new(T)
            .with_carrier_energy(1.0 * q)
            .with_injected_flux(1.0e19);
        let out = law.validity().check(&d);
        assert!(out.iter().any(|o| o.quantity == Quantity::CarrierEnergy));
    }

    #[test]
    fn zero_energy_gives_zero_rate() {
        let law = InjectionEnergy::new();
        assert_eq!(
            law.rate(
                &Drive::new(T)
                    .with_carrier_energy(0.0)
                    .with_injected_flux(1.0e19)
            ),
            0.0
        );
    }
}

//! A semiconductor electrode: the electrostatics of a doped electrode behind
//! the dielectric stack (issue #472; design note `docs/design/m4-conduction.md`
//! section 15).
//!
//! The electrode is a doped semiconductor (band gap, electron affinity, doping
//! type and density, permittivity, intrinsic carrier density). Part of the
//! voltage applied to the gate falls in the semiconductor, by an amount that
//! depends on the sign of the bias; only the rest, `V_ox`, drives the
//! dielectric stack.
//!
//! # Model
//!
//! One-dimensional Poisson equation in the semiconductor with Boltzmann
//! statistics and complete ionisation: the **charge-sheet** (Brews) closed
//! form of the surface field, covering accumulation, depletion and inversion
//! (equilibrium, quasi-static, no quantum confinement, no poly-gate
//! depletion). \[textbook\]: S. M. Sze and K. K. Ng, *Physics of Semiconductor
//! Devices*, 3rd ed. (Wiley, 2007), chapter 4, Eqs. 4.1 to 4.19 (surface
//! field and charge) and the flat-band voltage `V_fb = Φ_M − Φ_S`.
//!
//! For a p-type substrate with `β = q / kT`, `p0 = N_A`, `n0 = n_i² / N_A`,
//! the surface potential `ψ_s` (positive towards depletion and inversion)
//! gives the surface field
//!
//! ```text
//! E_s = sgn(ψ_s) (√2 kT / (q L_D)) F,     L_D = √(ε_s kT / (q² p0)),
//! F² = (e^{−βψ} + βψ − 1) + (n0 / p0) (e^{βψ} − βψ − 1),
//! ```
//!
//! and the gate equation, with `C_ox` the series capacitance per area of the
//! (uncharged) dielectric stack,
//!
//! ```text
//! V − V_fb = ψ_s + ε_s E_s / C_ox,     V_ox = ε_s E_s / C_ox.
//! ```
//!
//! The right side is strictly increasing in `ψ_s`, and `ψ_s` lies between 0
//! and `V − V_fb`, so the root is bracketed and found with
//! [`crate::numerics::bisect_rel`]. An n-type substrate is the mirror image
//! (`ψ → −ψ`, `V − V_fb → −(V − V_fb)`, `p0 → N_D`).
//!
//! The flat-band voltage uses a mid-gap intrinsic level, `Φ_S = χ + E_g/2 ±
//! qφ_F` (plus for p-type), `φ_F = (kT/q) ln(N / n_i)`. This ignores the
//! difference of the electron and hole effective masses in the intrinsic
//! level (a shift of order `kT ln(m_p/m_n)/2`, about 0.01 eV in silicon), and
//! interface and oxide charge. Both are stated limits.
//!
//! Boltzmann statistics require non-degenerate material. The bulk Fermi level
//! must lie at least [`BOLTZMANN_MARGIN_KT`] `kT` inside the gap from the
//! majority band edge; [`SemiconductorElectrode::surface_state`] returns
//! [`SemiconductorError::DegenerateDoping`] otherwise, because this check
//! needs the temperature, which the constructor does not take.
//! [`SemiconductorElectrode::majority_band_margin`] gives the margin.
//!
//! # What this does not do
//!
//! Carrier transport in the semiconductor, minority-carrier transport limits
//! in inversion, and quantum corrections (surface quantisation) are out of
//! scope.
//!
//! # Contact chemical potentials and band bending (#516)
//!
//! The profile of a stack with a semiconductor electrode is built at the
//! profile drive parameter `V − ψ_s` (for a gate at the origin; with a non-zero
//! flat-band voltage the dielectric drop is `V − V_fb − ψ_s`, the electrode
//! offsets carrying the built-in part), which is the right bias for the
//! barrier shape. The two contacts are still `q V` apart, and the surface
//! band edges sit `q ψ_s` from their bulk position against the bulk chemical
//! potential. The supply therefore takes the applied `q V` as the separation
//! of the two chemical potentials, and the semiconductor's chemical
//! potential, with the floor of its source band edge, is shifted by the band
//! bending on the one energy reference of the profile
//! ([`SupplyContacts`](super::SupplyContacts), built in
//! `StackIv::supply_contacts`). Sources: Gehring, TU Wien dissertation
//! (2003), section 3.3.1 (Eq. 3.19, both electrode Fermi energies on one
//! energy axis) and section 3.4.1 (Eq. 3.47, Fig. 3.7, band edges shifted
//! with the local potential), both \[abstract\] here (HTML read by a
//! reviewer, not by the author of this code); the application to the supply
//! is a derivation, not a transcription.
//!
//! Checked against an independent Simpson integral on the common reference
//! (`tests/conduction_holes.rs`, `tests/semiconductor_electrode.rs`): the hole
//! source in modest accumulation (three gate voltages), the electron source
//! for n-type accumulation and p-type depletion, and a metal source into a
//! semiconductor hole destination with band bending (the reservoir supply and
//! the receiving valence-edge floor together). **Not covered:** an electron
//! destination's own limit on the receiving band, the energy delivered to a
//! semiconductor anode, which is still referred to its bulk-reference edge and
//! the profile bias, a gate whose work function differs from the
//! semiconductor's at small reverse bias (the cathode is chosen from the sign
//! of the profile parameter and the current is zero there, #520), and the
//! Poisson solve itself. The ±6 V rows of
//! `docs/validation/polarity-stack-data.md` have no independent check.
//!
//! # Hole and electron supply
//!
//! With a hole channel ([`StackIv::with_holes`](super::stack::StackIv::with_holes),
//! #474) a semiconductor that is the **hole source** limits the supply
//! integral to energies at or beyond its valence edge, `E_F − E_v` above its
//! Fermi level on the hole-view energy scale (#510). A semiconductor that is
//! the **hole destination** receives the floor `E_F − E_v + q(ψ_s − V_gate)`
//! from `SupplyContacts` (#513, #516). A metal source keeps the metal Fermi
//! sea. The source floor is shifted by the band bending on the common
//! reference (#516). The mass
//! in the supply prefactor is the `transverse_mass` of the hole
//! [`DirectTunnelling`](super::DirectTunnelling) the caller gives, not the
//! dielectric tunnelling mass (which enters only the WKB exponent).
//!
//! By the same rule a semiconductor that is the **electron source** limits the
//! electron supply to energies at or above its conduction edge, `E_c − E_F`
//! above its Fermi level (#512), through
//! [`DirectTunnelling::current_density_with_floor`](super::DirectTunnelling::current_density_with_floor).
//! A metal source, and the semiconductor as the electron destination, keep
//! the metal Fermi sea bit for bit. The prefactor mass is the electron
//! [`DirectTunnelling`](super::DirectTunnelling)'s `transverse_mass`. Only
//! `DirectTunnelling` has a supply integral that takes a floor: the
//! Fowler–Nordheim, Poole–Frenkel, trap-assisted and point-contact channels
//! keep their present behaviour. Sources: Gehring (2003) section 3.2 and
//! Schleich (2022) section 4.5.1, as cited in `docs/data-provenance.md`
//! (both \[abstract\]).

use crate::constants::{BOLTZMANN, ELEMENTARY_CHARGE, VACUUM_PERMITTIVITY};
use crate::numerics::{bisect_rel, RootError};
use crate::parameter::{unit, Parameter, UnitMismatch};
use std::fmt;

/// Unit label of a number density, 1/m^3.
pub const DENSITY_UNIT: &str = "1/m^3";

/// Largest `|β ψ|` accepted: beyond it `exp` overflows.
const MAX_BETA_PSI: f64 = 600.0;

/// Smallest distance, in `kT`, between the bulk Fermi level and the majority
/// band edge for which Boltzmann statistics are accepted. The usual criterion
/// for non-degenerate material is `E_c − E_F ≳ 3 kT` (n-type) or
/// `E_F − E_v ≳ 3 kT` (p-type). \[textbook\]: Sze and Ng, *Physics of
/// Semiconductor Devices*, 3rd ed., chapter 1 (Fermi-Dirac versus Boltzmann
/// statistics).
pub const BOLTZMANN_MARGIN_KT: f64 = 3.0;

/// Doping type of the semiconductor electrode.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Doping {
    /// Acceptors: majority carriers are holes.
    P,
    /// Donors: majority carriers are electrons.
    N,
}

/// Why a semiconductor electrode could not be built or solved.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SemiconductorError {
    /// A [`Parameter`] carries a unit label other than the one expected.
    WrongUnit(UnitMismatch),
    /// A parameter is not finite and strictly positive (name, value).
    InvalidParameter(&'static str, f64),
    /// The doping is not above the intrinsic density (non-degenerate
    /// extrinsic material is required), `N <= n_i`.
    NotExtrinsic,
    /// The doping is degenerate at this temperature: the Fermi level lies
    /// within [`BOLTZMANN_MARGIN_KT`] `kT` of (or beyond) the majority band
    /// edge, where Boltzmann statistics do not hold. Carries the distance of
    /// the Fermi level from that band edge, in units of `kT` (negative when
    /// it lies inside the band).
    DegenerateDoping(f64),
    /// The temperature is not finite and positive, in K.
    InvalidTemperature(f64),
    /// The oxide capacitance is not finite and positive, in F/m^2.
    InvalidOxideCapacitance(f64),
    /// The gate voltage is not finite, in V.
    InvalidVoltage(f64),
    /// `|β (V − V_fb)|` exceeds the range of the exponential.
    VoltageOutOfRange(f64),
    /// The root finder failed.
    Root(RootError),
}

impl fmt::Display for SemiconductorError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::WrongUnit(e) => write!(f, "wrong unit: {e:?}"),
            Self::InvalidParameter(n, v) => write!(f, "{n} must be finite and positive, got {v}"),
            Self::NotExtrinsic => write!(f, "doping density must exceed the intrinsic density"),
            Self::DegenerateDoping(m) => write!(
                f,
                "degenerate doping: Fermi level is {m:.2} kT from the majority band edge \
                 (Boltzmann statistics need at least {BOLTZMANN_MARGIN_KT} kT)"
            ),
            Self::InvalidTemperature(t) => write!(f, "invalid temperature {t} K"),
            Self::InvalidOxideCapacitance(c) => write!(f, "invalid oxide capacitance {c} F/m^2"),
            Self::InvalidVoltage(v) => write!(f, "gate voltage {v} V is not finite"),
            Self::VoltageOutOfRange(v) => write!(f, "|q (V - V_fb) / kT| too large at {v} V"),
            Self::Root(e) => write!(f, "root finder: {e}"),
        }
    }
}

impl std::error::Error for SemiconductorError {}

impl From<UnitMismatch> for SemiconductorError {
    fn from(e: UnitMismatch) -> Self {
        Self::WrongUnit(e)
    }
}

/// The electrostatic state of the semiconductor electrode at one gate bias.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceState {
    /// Surface potential `ψ_s`, in V (positive for depletion and inversion of
    /// p-type, negative for those of n-type).
    pub surface_potential: f64,
    /// Voltage across the dielectric stack, `V_ox = V − V_fb − ψ_s`, in V.
    pub dielectric_voltage: f64,
    /// Flat-band voltage `V_fb`, in V.
    pub flat_band_voltage: f64,
}

/// A doped semiconductor electrode. All inputs are [`Parameter`]s with a
/// source; a value nobody has sourced is `Source::Assumed`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SemiconductorElectrode {
    band_gap: Parameter,
    affinity: Parameter,
    doping: Doping,
    density: Parameter,
    permittivity: Parameter,
    intrinsic_density: Parameter,
}

fn positive(name: &'static str, p: Parameter) -> Result<(), SemiconductorError> {
    let v = p.value();
    if v.is_finite() && v > 0.0 {
        Ok(())
    } else {
        Err(SemiconductorError::InvalidParameter(name, v))
    }
}

impl SemiconductorElectrode {
    /// Builds the electrode.
    ///
    /// - `band_gap`, `affinity`: unit `"J"` (electron affinity `χ`, vacuum
    ///   level to conduction band).
    /// - `density`, `intrinsic_density`: unit [`DENSITY_UNIT`], doping `N` and
    ///   `n_i` at the temperature the electrode is used at.
    /// - `permittivity`: relative, unit `"1"`.
    ///
    /// # Errors
    ///
    /// [`SemiconductorError::WrongUnit`], [`SemiconductorError::InvalidParameter`]
    /// for a non-positive value, [`SemiconductorError::NotExtrinsic`] for
    /// `N <= n_i`. Degenerate doping is checked at use, in
    /// [`Self::surface_state`], since it depends on the temperature.
    pub fn new(
        band_gap: Parameter,
        affinity: Parameter,
        doping: Doping,
        density: Parameter,
        permittivity: Parameter,
        intrinsic_density: Parameter,
    ) -> Result<Self, SemiconductorError> {
        band_gap.expect_unit("band_gap", unit::ENERGY)?;
        affinity.expect_unit("electron_affinity", unit::ENERGY)?;
        density.expect_unit("doping_density", DENSITY_UNIT)?;
        intrinsic_density.expect_unit("intrinsic_density", DENSITY_UNIT)?;
        permittivity.expect_unit("semiconductor_permittivity", unit::DIMENSIONLESS)?;
        positive("band_gap", band_gap)?;
        positive("electron_affinity", affinity)?;
        positive("doping_density", density)?;
        positive("intrinsic_density", intrinsic_density)?;
        positive("semiconductor_permittivity", permittivity)?;
        if density.value() <= intrinsic_density.value() {
            return Err(SemiconductorError::NotExtrinsic);
        }
        Ok(Self {
            band_gap,
            affinity,
            doping,
            density,
            permittivity,
            intrinsic_density,
        })
    }

    /// The doping type.
    #[must_use]
    pub const fn doping(&self) -> Doping {
        self.doping
    }

    /// Fermi potential `φ_F = (kT/q) ln(N / n_i)`, in V (positive).
    #[must_use]
    pub fn fermi_potential(&self, temperature: f64) -> f64 {
        let kt_q = BOLTZMANN.value() * temperature / ELEMENTARY_CHARGE.value();
        kt_q * (self.density.value() / self.intrinsic_density.value()).ln()
    }

    /// Work function of the bulk, `Φ_S = χ + E_g/2 ± qφ_F` (plus for p-type),
    /// in J.
    #[must_use]
    pub fn work_function(&self, temperature: f64) -> f64 {
        let qphi = ELEMENTARY_CHARGE.value() * self.fermi_potential(temperature);
        let mid = self.affinity.value() + 0.5 * self.band_gap.value();
        match self.doping {
            Doping::P => mid + qphi,
            Doping::N => mid - qphi,
        }
    }

    /// Conduction band edge minus the Fermi level in the bulk, `E_c − E_F`,
    /// in J: the band-edge reference of the energy delivered at this
    /// electrode.
    #[must_use]
    pub fn conduction_band_above_fermi(&self, temperature: f64) -> f64 {
        let qphi = ELEMENTARY_CHARGE.value() * self.fermi_potential(temperature);
        match self.doping {
            Doping::P => 0.5 * self.band_gap.value() + qphi,
            Doping::N => 0.5 * self.band_gap.value() - qphi,
        }
    }

    /// Fermi level minus the valence band edge in the bulk,
    /// `E_F − E_v = E_g − (E_c − E_F)`, in J: the band-edge reference of the
    /// energy a hole delivers at this electrode (issue #474).
    #[must_use]
    pub fn fermi_above_valence_band(&self, temperature: f64) -> f64 {
        self.band_gap.value() - self.conduction_band_above_fermi(temperature)
    }

    /// Distance of the bulk Fermi level from the majority band edge
    /// (`E_c − E_F` for n-type, `E_F − E_v` for p-type), in units of `kT`.
    /// Negative when the Fermi level is inside the band. Boltzmann statistics
    /// need at least [`BOLTZMANN_MARGIN_KT`].
    #[must_use]
    pub fn majority_band_margin(&self, temperature: f64) -> f64 {
        let kt = BOLTZMANN.value() * temperature;
        let qphi = ELEMENTARY_CHARGE.value() * self.fermi_potential(temperature);
        (0.5 * self.band_gap.value() - qphi) / kt
    }

    /// Flat-band voltage `V_fb = (Φ_M − Φ_S) / q`, in V, for a gate of work
    /// function `gate_work_function` (J).
    #[must_use]
    pub fn flat_band_voltage(&self, gate_work_function: f64, temperature: f64) -> f64 {
        (gate_work_function - self.work_function(temperature)) / ELEMENTARY_CHARGE.value()
    }

    /// Surface potential, dielectric voltage and flat-band voltage at gate
    /// voltage `v` (gate minus semiconductor bulk, V), for a dielectric of
    /// series capacitance `c_ox` (F/m^2) and a gate of work function
    /// `gate_work_function` (J).
    ///
    /// # Errors
    ///
    /// See [`SemiconductorError`]; in particular
    /// [`SemiconductorError::DegenerateDoping`] when Boltzmann statistics do
    /// not hold at `temperature`.
    pub fn surface_state(
        &self,
        v: f64,
        c_ox: f64,
        gate_work_function: f64,
        temperature: f64,
    ) -> Result<SurfaceState, SemiconductorError> {
        if !(temperature.is_finite() && temperature > 0.0) {
            return Err(SemiconductorError::InvalidTemperature(temperature));
        }
        if !(c_ox.is_finite() && c_ox > 0.0) {
            return Err(SemiconductorError::InvalidOxideCapacitance(c_ox));
        }
        if !v.is_finite() {
            return Err(SemiconductorError::InvalidVoltage(v));
        }
        let margin = self.majority_band_margin(temperature);
        if margin < BOLTZMANN_MARGIN_KT {
            return Err(SemiconductorError::DegenerateDoping(margin));
        }
        let v_fb = self.flat_band_voltage(gate_work_function, temperature);
        let q = ELEMENTARY_CHARGE.value();
        let kt = BOLTZMANN.value() * temperature;
        let beta = q / kt;
        let u = v - v_fb;
        // The n-type problem is the p-type one with the sign of everything
        // electrical reversed.
        let sign = match self.doping {
            Doping::P => 1.0,
            Doping::N => -1.0,
        };
        let up = sign * u;
        if beta * up.abs() > MAX_BETA_PSI {
            return Err(SemiconductorError::VoltageOutOfRange(v));
        }
        let eps = self.permittivity.value() * VACUUM_PERMITTIVITY.value();
        let n = self.density.value();
        let ni = self.intrinsic_density.value();
        let ratio = (ni / n) * (ni / n);
        let l_d = (eps * kt / (q * q * n)).sqrt();
        let field_scale = std::f64::consts::SQRT_2 / (beta * l_d);
        // eps_s E_s / C_ox, p-type convention, as a function of psi.
        let drop = |psi: f64| {
            let b = beta * psi;
            let f2 = ((-b).exp_m1() + b) + ratio * (b.exp_m1() - b);
            let e = psi.signum() * field_scale * f2.max(0.0).sqrt();
            eps * e / c_ox
        };
        let psi_p = if up == 0.0 {
            0.0
        } else {
            let (lo, hi) = if up > 0.0 { (0.0, up) } else { (up, 0.0) };
            bisect_rel(|psi| psi + drop(psi) - up, lo, hi, 1e-18, 1e-14, 400)
                .map_err(SemiconductorError::Root)?
        };
        let psi = sign * psi_p;
        Ok(SurfaceState {
            surface_potential: psi,
            dielectric_voltage: v - v_fb - psi,
            flat_band_voltage: v_fb,
        })
    }
}

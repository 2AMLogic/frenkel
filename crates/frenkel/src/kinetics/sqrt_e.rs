//! The √E model of breakdown between neighbouring conductors: Cu-ion drift
//! under the field, as a field-driven [`GenerationRate`].
//!
//! Design: `docs/design/m2-kinetics.md`, sections 2.5 and 3.
//!
//! # Sources and what was read
//!
//! - F. Chen, O. Bravo, K. Chanda, P. McLaughlin, T. Sullivan, J. Gill,
//!   J. Lloyd, R. Kontra and J. A. Aitken, "A comprehensive study of low-k
//!   SiCOH TDDB phenomena and its reliability lifetime model development,"
//!   IEEE Int. Reliability Physics Symp. Proc. 2006, p. 46,
//!   doi:10.1109/RELPHY.2006.251190 (key [`CHEN2006`]). **\[read\]** for
//!   #372: all eight pages (pp. 46–53). Eq. (2), Eqs. (6a)–(6c), Table 1
//!   and Table 2 were checked on the page images, where the text layer
//!   loses the radicals; Figs. 3 and 4 were read from the page.
//! - N. Suzumura, S. Yamamoto, D. Kodama, K. Makabe, J. Komori, E. Murakami,
//!   S. Maegawa and K. Kubota, "A new TDDB degradation model based on Cu ion
//!   drift in Cu interconnect dielectrics," IEEE Int. Reliability Physics
//!   Symp. Proc. 2006, p. 484, doi:10.1109/RELPHY.2006.251266 (key
//!   [`SUZUMURA2006`]). **\[read\]** for #372: all six pages (pp. 484–489),
//!   Eqs. (1)–(6) on the page images; Figs. 7, 10, 11 and 12 from the page.
//!
//! # Equations, as the papers print them
//!
//! Chen et al. (2006), p. 51, for a dielectric of permittivity `ε` between
//! Cu lines:
//!
//! ```text
//! I_SE  = A* T² exp[(β_S √E − φ_S) / (k_B T)],   β_S = (q³ / 4π ε₀ ε)^(1/2)   Eq. (2)
//! t_BD ∝ (C / T⁴) exp[(E_D + 2φ_S − 2β_S √E) / (k_B T)]                    Eq. (6c)
//! ```
//!
//! and, in the text under it: "the thermal activation `Ea = E_D + 2φ_S −
//! 2β_S √E` is clearly field dependent and the voltage acceleration `γ` is
//! proportional to `2β_S / k_B T`". Suzumura et al. (2006), p. 487, give
//! the same exponential with the prefactor each conduction law implies:
//!
//! ```text
//! τ_Sch ∝ exp[−(q / k_B T) (q / 4π ε₀ k)^(1/2) √E]                          Eq. (3)
//! τ_PF  ∝ E^(−1) exp[−(q / k_B T) (q / π ε₀ k)^(1/2) √E]                   Eq. (6)
//! ```
//!
//! For a monovalent ion the two coefficients coincide: `2 β_S` is
//! `q (q / π ε₀ ε)^(1/2)`, the Poole–Frenkel coefficient.
//!
//! # The law in this crate's notation
//!
//! ```text
//! Ea(E)     = Ea0 − g √E
//! TF(E, T)  = A · (E / E_ref)^(−p) · exp[Ea(E) / (k_B T)]
//! ln AF     = p · ln(E / E_ref) + Ea(E_ref) / (k_B T_ref) − Ea(E) / (k_B T)
//! γ(T)      = g / (k_B T)            (slope of ln TF against √E, p = 0)
//! ```
//!
//! - `Ea0` is Chen's `E_D + 2φ_S`, the activation energy at zero field.
//! - `g` is the coefficient of `√E` in that energy: Chen's `2β_S`, which
//!   equals Suzumura's Poole–Frenkel coefficient. It is the Poole–Frenkel
//!   `β` the tree already has as
//!   [`PooleFrenkel::beta`](crate::conduction::poole_frenkel::PooleFrenkel::beta)
//!   at `ε_r,opt = ε`; this module does not define it a second time.
//! - `p` is set by [`IonFlux`]: `0` for [`IonFlux::Schottky`] (Chen's
//!   Schottky emission, no field prefactor once the `T⁻⁴` is dropped) and
//!   `1` for [`IonFlux::PooleFrenkel`] (Suzumura's Eq. (6)).
//!
//! The per-cell rate is `λ = λ_ref · AF` (note, section 3). The prefactor
//! `A` cancels, and so does the `C / T⁴` of Eq. (6c), which the paper
//! itself neglects ("neglecting the `1/T⁴` pre-exponential factor over the
//! exponential `1/T` dependence", p. 51).
//!
//! # What the papers state for the field dependence, and what was checked
//!
//! - Chen et al., Fig. 3 (p. 47): the Arrhenius energy against `√V` is a
//!   straight line, printed on the figure as `Ea = 2.38 − 0.26 V^0.5` (eV,
//!   V in volts), at the paper's 0.1 µm line-to-line spacing.
//! - Chen et al., Fig. 4 (p. 48): the voltage acceleration factor `γ`
//!   (V^-0.5) falls as `1/T`: 3.81 at 295 °C to 5.02 at 150 °C.
//! - Suzumura et al., Fig. 7(b) (p. 486) and Fig. 11 (p. 488): the 63.2 %
//!   time to failure follows Eq. (6) with the fitted `k`.
//!
//! The tests reproduce each of these within a stated tolerance. The
//! absolute acceleration is not pinned: Chen's theoretical `β_S`, the
//! Fig. 3 fit and the Fig. 4 data give three values of `g` that disagree by
//! up to a factor 1.9 (module [`chen_2006`] and the design note).
//!
//! # Drive
//!
//! [`DriveKind::Field`]: the law reads [`Drive::field`] as the field
//! magnitude and [`Drive::temperature`]. For `E < 0` (or NaN) the rate is
//! `0.0` and [`Validity::check`] flags the drive.
//!
//! # Example
//!
//! ```
//! use frenkel::constants::ELEMENTARY_CHARGE;
//! use frenkel::kinetics::sqrt_e::{chen_2006, SqrtE};
//! use frenkel::kinetics::{Drive, GenerationRate};
//! use frenkel::parameter::Parameter;
//!
//! // Chen et al. (2006): Ea = 2.38 eV − (0.26 eV/V^(1/2)) √V at 0.1 µm spacing.
//! let law = SqrtE::new(
//!     Parameter::assumed(1.0e-6, "1/s"), // lambda_ref, assumed until calibrated
//!     Parameter::assumed(5.0e8, "V/m"),  // E_ref: 5 MV/cm
//!     Parameter::assumed(423.15, "K"),   // T_ref: 150 °C
//!     chen_2006::EA0,
//!     chen_2006::g_fit(),
//! )
//! .unwrap();
//!
//! // At 50 V across 0.1 µm the fitted energy is 2.38 − 0.26 √50 eV.
//! let ea_ev = law.activation_energy(5.0e8) / ELEMENTARY_CHARGE.value();
//! assert!((ea_ev - 0.5415).abs() < 1e-3);
//!
//! // A lower field means a longer lifetime, so a lower rate.
//! let at = |e| law.rate(&Drive::new(423.15).with_field(e));
//! assert!(at(4.0e8) < at(5.0e8));
//! ```
//!
//! # References
//!
//! - Chen et al., IEEE Int. Reliability Physics Symp. Proc. 2006, p. 46,
//!   doi:10.1109/RELPHY.2006.251190. Citation mark \[read\].
//! - Suzumura et al., IEEE Int. Reliability Physics Symp. Proc. 2006,
//!   p. 484, doi:10.1109/RELPHY.2006.251266. Citation mark \[read\].

use super::{
    checked_parameters, Bounds, Drive, DriveKind, GenerationRate, InvalidParameter, NamedParameter,
    Validity,
};
use crate::constants::BOLTZMANN;
use crate::parameter::Parameter;

/// Citation key of Chen et al., IEEE Int. Reliability Physics Symp. Proc.
/// 2006, p. 46. It appears verbatim in the Source cell of each cited row in
/// `docs/data-provenance.md`.
pub const CHEN2006: &str = "doi:10.1109/RELPHY.2006.251190";

/// Citation key of Suzumura et al., IEEE Int. Reliability Physics Symp.
/// Proc. 2006, p. 484, as it appears in `docs/data-provenance.md`.
pub const SUZUMURA2006: &str = "doi:10.1109/RELPHY.2006.251266";

/// Sourced values of the √E law from Chen et al. (2006) (\[read\]).
///
/// Dense CVD SiCOH between Cu lines of a 65 nm process, stressed under
/// constant voltage at the fields and temperatures of the paper's Table 1
/// (p. 47).
pub mod chen_2006 {
    use super::{Bounds, Validity, CHEN2006};
    use crate::constants::ELEMENTARY_CHARGE;
    use crate::parameter::{Parameter, Source};

    /// Line-to-line spacing of the test structures, m: "The typical
    /// line-to-line spacing at the wire level studied was 0.1µm" (p. 46).
    /// The paper's field axis is the stress voltage over this spacing: its
    /// Fig. 5 ("Electric Field = 5.0 MV/cm") and Table 2 ("At 5.0MV/cm")
    /// are the 50 V stress of Table 1 over this spacing.
    pub const SPACING: Parameter = Parameter::new(1.0e-7, "m", Source::Citation(CHEN2006), None);

    /// Effective dielectric constant `k` of the SiCOH, "k=3.0" (p. 46).
    pub const K_SICOH: Parameter = Parameter::new(3.0, "1", Source::Citation(CHEN2006), None);

    /// Activation energy at zero field `Ea0 = E_D + 2φ_S`, J: "the thermal
    /// activation energy at zero field is about 2.38 eV" (p. 51), the
    /// intercept of the fit printed on Fig. 3.
    pub const EA0: Parameter = Parameter::new(
        2.38 * ELEMENTARY_CHARGE.value(),
        "J",
        Source::Citation(CHEN2006),
        None,
    );

    /// Slope of the fitted activation energy against the square root of the
    /// stress voltage, J/V^(1/2): `Ea = 2.38 − 0.26·V^0.5` eV, printed on
    /// Fig. 3 (p. 47) and confirmed by the fitted line.
    pub const EA_SLOPE: Parameter = Parameter::new(
        0.26 * ELEMENTARY_CHARGE.value(),
        "J/V^(1/2)",
        Source::Citation(CHEN2006),
        None,
    );

    /// Theoretical Schottky coefficient `β_S` as the paper prints it, in
    /// `J (m/V)^(1/2)`: "theoretical Schottky βS = 1.85×10-4
    /// eV(cm/V)1/2 with SiCOH dielectric constant k = 3.0" (p. 48). The
    /// formula of Eq. (6c) with `k = 3.0` gives 2.19e-4 eV(cm/V)^1/2; the
    /// printed value corresponds to `k ≈ 4.2`.
    pub const BETA_S: Parameter = Parameter::new(
        1.85e-5 * ELEMENTARY_CHARGE.value(),
        "J (m/V)^(1/2)",
        Source::Citation(CHEN2006),
        None,
    );

    /// The stress matrix of Table 1 (p. 47): 22.5 V to 55 V over the
    /// [`SPACING`], 2.25 to 5.5 MV/cm, at 75 °C to 295 °C. The range of the
    /// data the paper fits the √E model to, not a proven limit of the law.
    pub const VALIDITY: Validity = Validity {
        field: Bounds::new(Some(2.25e8), Some(5.5e8)),
        temperature: Bounds::new(Some(348.15), Some(568.15)),
        ..Validity::UNBOUNDED
    };

    /// `g` as the fit printed on Fig. 3 gives it, in `J (m/V)^(1/2)`:
    /// [`EA_SLOPE`] carried from `√V` to `√E` at the paper's [`SPACING`]
    /// (`E = V / d`, so `√V = √(d E)` and `g = slope · √d`).
    #[must_use]
    pub fn g_fit() -> Parameter {
        Parameter::new(
            EA_SLOPE.value() * SPACING.value().sqrt(),
            "J (m/V)^(1/2)",
            Source::Citation(CHEN2006),
            None,
        )
    }
}

/// Sourced values of the √E law from Suzumura et al. (2006) (\[read\]).
///
/// Comb-serpentine Cu capacitors of two structures: A, 130 nm node, FSG
/// (k ~ 3.7) with a SiN cap (k ~ 7.0), 0.20 µm space; B, 90 nm node, SiOC
/// (k ~ 3.0) with a SiC(N,O) cap, 0.14 µm space (p. 484, Fig. 1).
pub mod suzumura_2006 {
    use super::{Bounds, Validity, SUZUMURA2006};
    use crate::parameter::{Parameter, Source};

    /// Relative permittivity `k` fitted for Structure A with the
    /// Poole–Frenkel form, Eq. (6): "kPF=4.9 for PF-type" (p. 487).
    pub const K_PF_STRUCTURE_A: Parameter =
        Parameter::new(4.9, "1", Source::Citation(SUZUMURA2006), None);

    /// Relative permittivity `k` fitted for Structure B with the
    /// Poole–Frenkel form: "The k value obtained by fitting is k=3.0"
    /// (p. 488).
    pub const K_PF_STRUCTURE_B: Parameter =
        Parameter::new(3.0, "1", Source::Citation(SUZUMURA2006), None);

    /// Fields of Fig. 7(b) for Structure A at 250 °C (p. 486): 0.63 to
    /// 3.13 MV/cm. The lifetime axes are in arbitrary units.
    pub const STRUCTURE_A_VALIDITY: Validity = Validity {
        field: Bounds::new(Some(0.63e8), Some(3.13e8)),
        temperature: Bounds::new(Some(523.15), Some(523.15)),
        ..Validity::UNBOUNDED
    };

    /// Fields of Fig. 11 for Structure B at 125 °C (p. 488): 2.9 to
    /// 5.05 MV/cm, read from the figure (±0.1 MV/cm); the text does not
    /// list them.
    pub const STRUCTURE_B_VALIDITY: Validity = Validity {
        field: Bounds::new(Some(2.9e8), Some(5.05e8)),
        temperature: Bounds::new(Some(398.15), Some(398.15)),
        ..Validity::UNBOUNDED
    };
}

/// Which conduction law limits the Cu-ion flux, and so the field prefactor
/// of the √E law (Suzumura et al. 2006, Fig. 9 and Eqs. (3)–(6)).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IonFlux {
    /// Schottky emission of the ions from the anode: no field prefactor
    /// (Chen et al. 2006, Eqs. (2) and (6c); Suzumura et al. 2006, Eq. (3)).
    Schottky,
    /// Poole–Frenkel release of the ions from traps, with the drift
    /// velocity `µ E`: `TF ∝ E^(−1)` (Suzumura et al. 2006, Eqs. (4)–(6)).
    PooleFrenkel,
}

impl IonFlux {
    /// The exponent `p` of the field prefactor, `TF ∝ E^(−p)`: `0` for
    /// [`IonFlux::Schottky`], `1` for [`IonFlux::PooleFrenkel`]. The
    /// lifetime carries `E^(−p)`, the rate `E^p`.
    #[must_use]
    pub const fn field_exponent(self) -> f64 {
        match self {
            Self::Schottky => 0.0,
            Self::PooleFrenkel => 1.0,
        }
    }
}

/// Index, symbol and unit of each parameter, in the order of
/// [`SqrtE::new`] and [`GenerationRate::parameters`].
const NAMES: [(&str, &str); 5] = [
    ("lambda_ref", "1/s"),
    ("E_ref", "V/m"),
    ("T_ref", "K"),
    ("Ea0", "J"),
    ("g", "J (m/V)^(1/2)"),
];

/// The √E law (Chen et al. 2006; Suzumura et al. 2006) as a
/// [`GenerationRate`] driven by the field magnitude and temperature.
///
/// See the module documentation for the equations, their verification
/// status and where the parameters come from.
#[derive(Debug, Clone, PartialEq)]
pub struct SqrtE {
    params: [NamedParameter; 5],
    flux: IonFlux,
    validity: Validity,
}

impl SqrtE {
    /// Builds the law from its parameters, in the Schottky form.
    ///
    /// - `lambda_ref`: rate per vacant cell at the reference condition,
    ///   1/s, non-negative. Calibration constant, `Assumed` until M11
    ///   (note, section 3).
    /// - `field_ref` (`E_ref`): reference field, V/m, positive.
    /// - `temperature_ref` (`T_ref`): reference temperature, K, positive.
    /// - `ea0` (`Ea0`): activation energy at zero field, J, positive.
    /// - `g`: coefficient of `√E` in the activation energy, in
    ///   `J (m/V)^(1/2)`, positive. Chen's `2β_S`, the Poole–Frenkel
    ///   coefficient at the dielectric constant.
    ///
    /// The unit label of each parameter must be the one given, so a value
    /// in eV is refused rather than silently misread. The Poole–Frenkel
    /// form of Suzumura et al. (2006), Eq. (6), is
    /// `SqrtE::new(..)?.with_ion_flux(IonFlux::PooleFrenkel)`.
    ///
    /// The validity starts as [`SqrtE::model_validity`]; replace it with
    /// [`SqrtE::with_validity`], for example with [`chen_2006::VALIDITY`].
    ///
    /// # Errors
    ///
    /// [`InvalidParameter`] names the first parameter, in the order above,
    /// whose unit label is wrong or whose sign is not as stated.
    pub fn new(
        lambda_ref: Parameter,
        field_ref: Parameter,
        temperature_ref: Parameter,
        ea0: Parameter,
        g: Parameter,
    ) -> Result<Self, InvalidParameter> {
        // Sign each value must have: lambda_ref >= 0, the rest > 0.
        let sign_ok = [
            lambda_ref.value() >= 0.0,
            field_ref.value() > 0.0,
            temperature_ref.value() > 0.0,
            ea0.value() > 0.0,
            g.value() > 0.0,
        ];
        let params = checked_parameters(
            &NAMES,
            [lambda_ref, field_ref, temperature_ref, ea0, g],
            sign_ok,
        )?;
        let mut law = Self {
            params,
            flux: IonFlux::Schottky,
            validity: Validity::UNBOUNDED,
        };
        law.validity = law.model_validity();
        Ok(law)
    }

    /// Selects the conduction law that limits the Cu-ion flux, and so the
    /// field prefactor of the lifetime (see [`IonFlux`]). The default is
    /// [`IonFlux::Schottky`].
    #[must_use]
    pub const fn with_ion_flux(mut self, flux: IonFlux) -> Self {
        self.flux = flux;
        self
    }

    /// Replaces the validity limits, for example with
    /// [`chen_2006::VALIDITY`] (the stress matrix of Chen et al. 2006) or a
    /// caller's own cited range. The new limits replace the form's own
    /// limits of [`SqrtE::model_validity`] rather than narrow them.
    #[must_use]
    pub const fn with_validity(mut self, validity: Validity) -> Self {
        self.validity = validity;
        self
    }

    /// The conduction law the law was built with.
    #[must_use]
    pub const fn ion_flux(&self) -> IonFlux {
        self.flux
    }

    /// The limits the model's own form imposes, with no tested range taken
    /// from the papers:
    ///
    /// - field `0 ≤ E ≤ (Ea0 / g)²`: the law is written for the field
    ///   magnitude, and above the upper limit the field-lowered activation
    ///   energy `Ea0 − g √E` would be negative, which a thermally activated
    ///   picture cannot describe;
    /// - temperature `T > 0` (the smallest positive `f64` stands for the
    ///   exclusive limit, since [`Bounds`] are inclusive);
    /// - voltage, current density and oxide thickness unbounded, since the
    ///   law does not read them.
    #[must_use]
    pub fn model_validity(&self) -> Validity {
        Validity {
            field: Bounds::new(Some(0.0), Some((self.value(3) / self.value(4)).powi(2))),
            temperature: Bounds::new(Some(f64::MIN_POSITIVE), None),
            ..Validity::UNBOUNDED
        }
    }

    fn value(&self, i: usize) -> f64 {
        self.params[i].parameter.value()
    }

    /// Effective activation energy `Ea(E) = Ea0 − g √E`, J: the Arrhenius
    /// slope `−k_B d(ln AF)/d(1/T)` at fixed field (Chen et al. 2006,
    /// Eq. (6c) and Fig. 3). Defined for `E ≥ 0`; NaN below.
    #[must_use]
    pub fn activation_energy(&self, field: f64) -> f64 {
        self.value(3) - self.value(4) * field.sqrt()
    }

    /// Field acceleration parameter `γ(T) = g / (k_B T)`, per `(V/m)^(1/2)`:
    /// the slope of `ln AF` against `√E` at fixed `T` (Chen et al. 2006,
    /// p. 51 and Fig. 4).
    #[must_use]
    pub fn gamma(&self, temperature: f64) -> f64 {
        self.value(4) / (BOLTZMANN.value() * temperature)
    }

    /// `ln AF` for field magnitude `field` (V/m) and temperature
    /// `temperature` (K), relative to the reference condition. See the
    /// module documentation for the equation.
    #[must_use]
    pub fn ln_acceleration(&self, field: f64, temperature: f64) -> f64 {
        let k = BOLTZMANN.value();
        let prefactor = match self.flux {
            IonFlux::Schottky => 0.0,
            IonFlux::PooleFrenkel => (field / self.value(1)).ln(),
        };
        prefactor + self.activation_energy(self.value(1)) / (k * self.value(2))
            - self.activation_energy(field) / (k * temperature)
    }

    /// The acceleration factor `AF = TF(ref) / TF(E, T)` (note, section 3),
    /// dimensionless. `0.0` for a negative or NaN field.
    ///
    /// The result is finite while `ln AF < ln f64::MAX ≈ 709`; a drive far
    /// outside [`GenerationRate::validity`] can exceed it.
    #[must_use]
    pub fn acceleration_factor(&self, field: f64, temperature: f64) -> f64 {
        if field.is_nan() || field < 0.0 {
            return 0.0;
        }
        self.ln_acceleration(field, temperature).exp()
    }
}

impl GenerationRate for SqrtE {
    fn name(&self) -> &'static str {
        "sqrt-e"
    }

    fn drive_kind(&self) -> DriveKind {
        DriveKind::Field
    }

    /// `λ_ref · AF(E, T)`, 1/s. Reads [`Drive::field`] as the field
    /// magnitude and [`Drive::temperature`].
    ///
    /// # Panics
    ///
    /// If [`Drive::field`] is `None`, which [`DriveKind::check`] rules out.
    fn rate(&self, drive: &Drive) -> f64 {
        let field = drive.field.expect("checked by DriveKind::check");
        self.value(0) * self.acceleration_factor(field, drive.temperature)
    }

    /// True under the M2 contract: the law does not read
    /// [`Drive::current_density`], so for a field uniform over the cells its
    /// rate is `g(t)` with `shape ≡ 1`. It makes no per-cell claim:
    /// `exp(γ (√(c E) − √E))` is not `h(c) · g(t)` for differing cell
    /// factors `c`.
    fn is_separable(&self) -> bool {
        true
    }

    fn parameters(&self) -> &[NamedParameter] {
        &self.params
    }

    fn validity(&self) -> Validity {
        self.validity
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conduction::poole_frenkel::{Lowering, PooleFrenkel};
    use crate::constants::ELEMENTARY_CHARGE;
    use crate::kinetics::Quantity;
    use crate::parameter::Source;
    use crate::testing::within_ref as close;

    // Illustrative numbers, not material data (all `Assumed`), chosen as
    // multiples of k_B so the expected values work out by hand:
    // Ea0 / k = 2.0e4 K, g / k = 1.0e-4 K (m/V)^(1/2), E_ref = 1e8 V/m
    // (1 MV/cm, so sqrt(E_ref) = 1e4 and Ea(E_ref) / k = 19999), T_ref = 200 K.
    const LAMBDA_REF: f64 = 1.0e-6;
    const E_REF: f64 = 1.0e8;
    const T_REF: f64 = 200.0;
    const EA0_OVER_K: f64 = 2.0e4;
    const G_OVER_K: f64 = 1.0e-4;
    const G_UNIT: &str = "J (m/V)^(1/2)";

    fn law() -> SqrtE {
        let k = BOLTZMANN.value();
        SqrtE::new(
            Parameter::assumed(LAMBDA_REF, "1/s"),
            Parameter::assumed(E_REF, "V/m"),
            Parameter::assumed(T_REF, "K"),
            Parameter::assumed(k * EA0_OVER_K, "J"),
            Parameter::assumed(k * G_OVER_K, G_UNIT),
        )
        .unwrap()
    }

    fn ln_af(law: &SqrtE, e: f64, t: f64) -> f64 {
        let drive = Drive::new(t).with_field(e);
        law.drive_kind().check(&drive).unwrap();
        (law.rate(&drive) / LAMBDA_REF).ln()
    }

    /// Suzumura et al. (2006), Eq. (5): the coefficient of `√E` in the
    /// exponent is the Poole–Frenkel `β` of the conduction module at the
    /// fitted `k`. The trap depth and the prefactor are dummies: only
    /// `beta()` is read.
    fn beta_pf(k: f64) -> Parameter {
        let assumed = Parameter::assumed;
        PooleFrenkel::new(
            assumed(ELEMENTARY_CHARGE.value(), "J"),
            assumed(k, "1"),
            assumed(1.0, "1/(V m s)"),
            Lowering::CoulombCentre,
        )
        .unwrap()
        .beta()
    }

    /// A law with a paper's `Ea0` and `g`; `lambda_ref` and the reference
    /// condition are assumed.
    fn paper_law(ea0: Parameter, g: Parameter, flux: IonFlux) -> SqrtE {
        SqrtE::new(
            Parameter::assumed(LAMBDA_REF, "1/s"),
            Parameter::assumed(E_REF, "V/m"),
            Parameter::assumed(T_REF, "K"),
            ea0,
            g,
        )
        .unwrap()
        .with_ion_flux(flux)
    }

    /// `log10` of the lifetime of `law` at `field` and `temperature`,
    /// relative to its value at `reference` (the same temperature).
    fn log_lifetime_ratio(law: &SqrtE, field: f64, reference: f64, temperature: f64) -> f64 {
        -(law.ln_acceleration(field, temperature) - law.ln_acceleration(reference, temperature))
            / std::f64::consts::LN_10
    }

    #[test]
    fn identity_drive_and_separability() {
        let law = law();
        assert_eq!(law.name(), "sqrt-e");
        assert_eq!(law.drive_kind(), DriveKind::Field);
        assert!(law.is_separable());
        assert_eq!(law.ion_flux(), IonFlux::Schottky);
        // The field and the temperature do not separate (checked below),
        // so no Arrhenius weight is declared.
        assert_eq!(
            law.temperature_scaling(),
            crate::kinetics::TemperatureScaling::General
        );
        assert_eq!(law.field_scaling(), crate::kinetics::FieldScaling::General);
        assert!(!law.monotone_in_temperature());
        let bare = Drive::new(300.0).with_field(4.0e8);
        let full = bare.with_voltage(40.0).with_current_density(1.0e4);
        law.drive_kind().check(&bare).unwrap();
        assert_eq!(law.rate(&bare), law.rate(&full));
        let boxed: Box<dyn GenerationRate> = Box::new(law);
        assert!(boxed.rate(&bare).is_finite());
    }

    #[test]
    fn parameters_are_named_and_assumed() {
        let law = law();
        let names: Vec<_> = law.parameters().iter().map(|p| p.name).collect();
        assert_eq!(names, ["lambda_ref", "E_ref", "T_ref", "Ea0", "g"]);
        let units: Vec<_> = law
            .parameters()
            .iter()
            .map(|p| p.parameter.unit())
            .collect();
        assert_eq!(units, ["1/s", "V/m", "K", "J", G_UNIT]);
        let values: Vec<_> = law
            .parameters()
            .iter()
            .map(|p| p.parameter.value())
            .collect();
        let k = BOLTZMANN.value();
        assert_eq!(
            values,
            [LAMBDA_REF, E_REF, T_REF, k * EA0_OVER_K, k * G_OVER_K]
        );
        assert!(law.parameters().iter().all(|p| p.parameter.is_assumed()));
    }

    #[test]
    fn af_is_one_at_the_reference_condition() {
        let law = law();
        assert!(close(
            law.rate(&Drive::new(T_REF).with_field(E_REF)),
            LAMBDA_REF,
            1e-12
        ));
        assert!(law.ln_acceleration(E_REF, T_REF).abs() < 1e-12);
        let pf = law.with_ion_flux(IonFlux::PooleFrenkel);
        assert!(close(
            pf.rate(&Drive::new(T_REF).with_field(E_REF)),
            LAMBDA_REF,
            1e-12
        ));
    }

    // Eq. (6c) with note section 3: ln AF = Ea(E_ref) / (k T_ref) − Ea(E) / (k T),
    // here 99.995 − (2e4 − 1e-4 √E) / T. The tolerance is 1e-9 because the
    // first value is the difference of two numbers near 100.
    #[test]
    fn hand_worked_acceleration_factors() {
        let law = law();
        let cases = [
            (4.0e8, 200.0, 99.995 - 19_998.0 / 200.0), // 0.005
            (4.0e8, 400.0, 99.995 - 19_998.0 / 400.0), // 50.0
            (1.0e8, 400.0, 99.995 - 19_999.0 / 400.0), // 49.9975
            (9.0e8, 250.0, 99.995 - 19_997.0 / 250.0), // 19.007
        ];
        for (e, t, expected) in cases {
            let got = ln_af(&law, e, t);
            assert!(
                close(got, expected, 1e-9),
                "E = {e}, T = {t}: {got} vs {expected}"
            );
        }
    }

    // Chen et al. 2006, Eq. (6c): Ea = Ea0 − 2β_S √E, so at fixed T the
    // slope of ln AF against √E is γ(T) = g / (k_B T), exactly.
    #[test]
    fn ln_af_is_linear_in_sqrt_field_with_slope_gamma() {
        let law = law();
        for t in [250.0, 300.0, 400.0] {
            let gamma = G_OVER_K / t;
            assert!(close(law.gamma(t), gamma, 1e-12));
            let fields = [0.0, 1.0e8, 2.5e8, 6.4e8, 1.0e9];
            for w in fields.windows(2) {
                let slope =
                    (ln_af(&law, w[1], t) - ln_af(&law, w[0], t)) / (w[1].sqrt() - w[0].sqrt());
                assert!(close(slope, gamma, 1e-9), "T = {t}: {slope} vs {gamma}");
            }
            // Linear in √E means equal steps in √E give equal increments.
            let inc = |e: f64| ln_af(&law, e, t);
            let step = (1.0e8f64).sqrt();
            assert!(close(
                inc(4.0 * step * step) - inc(step * step),
                inc(9.0 * step * step) - inc(4.0 * step * step),
                1e-9
            ));
        }
    }

    // The abstract: "the field acceleration parameter for the √E model
    // decreases with increasing temperature", as γ ∝ 1/T (p. 51).
    #[test]
    fn gamma_falls_as_one_over_t() {
        let law = law();
        let temps = [250.0, 300.0, 400.0, 500.0];
        for w in temps.windows(2) {
            assert!(law.gamma(w[1]) < law.gamma(w[0]));
            assert!(close(law.gamma(w[0]) / law.gamma(w[1]), w[1] / w[0], 1e-12));
        }
    }

    // Fig. 3: at fixed E, ln AF is linear in 1/T with slope −Ea(E) / k_B,
    // and Ea(E) = Ea0 − g √E falls linearly with the square root of the
    // field.
    #[test]
    fn activation_energy_falls_linearly_with_sqrt_field() {
        let law = law();
        let (t1, t2) = (350.0, 450.0);
        let arrhenius = |e: f64| (ln_af(&law, e, t2) - ln_af(&law, e, t1)) / (1.0 / t1 - 1.0 / t2);
        // √E = 1e4, 2e4, 3e4: Ea / k = 2e4 − 1e-4 √E = 19999, 19998, 19997.
        for (root, expected) in [(1.0e4, 19_999.0), (2.0e4, 19_998.0), (3.0e4, 19_997.0)] {
            let e = root * root;
            assert!(close(arrhenius(e), expected, 1e-9), "E = {e}");
            assert!(close(
                law.activation_energy(e) / BOLTZMANN.value(),
                expected,
                1e-12
            ));
        }
        assert_eq!(law.activation_energy(0.0), BOLTZMANN.value() * EA0_OVER_K);
    }

    // The activation energy depends on the field, so the ratio between two
    // temperatures changes with the drive: ln AF(E, T) is not f(E) + h(T),
    // and no Arrhenius weight may be declared.
    #[test]
    fn field_and_temperature_do_not_separate() {
        let law = law();
        let (e1, e2, t1, t2) = (1.0e8, 9.0e8, 300.0, 500.0);
        let mixed =
            ln_af(&law, e2, t2) - ln_af(&law, e1, t2) - ln_af(&law, e2, t1) + ln_af(&law, e1, t1);
        let expected = G_OVER_K * (e2.sqrt() - e1.sqrt()) * (1.0 / t2 - 1.0 / t1);
        assert!(close(mixed, expected, 1e-9), "{mixed} vs {expected}");
        assert!(expected.abs() > 2.0e-3);
    }

    // Suzumura et al. 2006, Eq. (6) against Eq. (3): the Poole–Frenkel form
    // is the Schottky form times E^(−1), so AF gains the factor E / E_ref.
    #[test]
    fn poole_frenkel_form_adds_the_inverse_field_prefactor() {
        let schottky = law();
        let pf = law().with_ion_flux(IonFlux::PooleFrenkel);
        assert_eq!(pf.ion_flux(), IonFlux::PooleFrenkel);
        assert_eq!(IonFlux::PooleFrenkel.field_exponent(), 1.0);
        assert_eq!(IonFlux::Schottky.field_exponent(), 0.0);
        assert_ne!(pf, schottky);
        assert_eq!(pf.parameters(), schottky.parameters());
        assert_eq!(pf.validity(), schottky.validity());
        for t in [250.0, 423.15] {
            for e in [0.63e8, 1.25e8, 2.0e8, 5.0e8] {
                let ratio = pf.acceleration_factor(e, t) / schottky.acceleration_factor(e, t);
                assert!(close(ratio, e / E_REF, 1e-12), "E = {e}: {ratio}");
            }
        }
        // The field prefactor does not touch the activation energy.
        assert_eq!(
            pf.activation_energy(E_REF),
            schottky.activation_energy(E_REF)
        );
        assert_eq!(pf.gamma(T_REF), schottky.gamma(T_REF));
    }

    #[test]
    fn negative_field_gives_no_rate_and_is_flagged() {
        for law in [law(), law().with_ion_flux(IonFlux::PooleFrenkel)] {
            for e in [-1.0e8, f64::NAN] {
                assert_eq!(law.rate(&Drive::new(300.0).with_field(e)), 0.0);
            }
            let flagged = |d: Drive| {
                let e = d.field.unwrap();
                law.validity()
                    .check(&d)
                    .iter()
                    .any(|o| o.quantity == Quantity::Field && o.value == e)
            };
            assert!(flagged(Drive::new(300.0).with_field(-1.0)));
            assert!(!flagged(Drive::new(300.0).with_field(1.0e8)));
        }
    }

    #[test]
    fn zero_field_is_the_limit_of_each_form() {
        // Schottky: Ea(0) = Ea0, a finite rate: ln AF = 99.995 − 2e4 / 250.
        let law = law();
        assert!(close(ln_af(&law, 0.0, 250.0), 99.995 - 80.0, 1e-12));
        let schottky = law.rate(&Drive::new(250.0).with_field(1.0e-3));
        // Poole–Frenkel: the E^(−1) prefactor of the lifetime makes the
        // rate vanish as E → 0.
        let pf = law.with_ion_flux(IonFlux::PooleFrenkel);
        assert_eq!(pf.rate(&Drive::new(250.0).with_field(0.0)), 0.0);
        let tiny = pf.rate(&Drive::new(250.0).with_field(1.0e-3));
        assert!(tiny > 0.0 && tiny.is_finite());
        assert!(close(tiny, 1.0e-3 / E_REF * schottky, 1e-12));
    }

    #[test]
    fn rate_is_finite_and_non_negative_in_range() {
        for law in [law(), law().with_ion_flux(IonFlux::PooleFrenkel)] {
            let v = law.validity();
            for e in [0.0, 1.0e7, 1.0e8, 5.0e8, 1.0e9, 1.5e10] {
                for t in [200.0, 300.0, 400.0, 500.0] {
                    let drive = Drive::new(t).with_field(e);
                    assert!(v.check(&drive).is_empty(), "{e}, {t}");
                    let r = law.rate(&drive);
                    assert!(r.is_finite() && r >= 0.0, "E = {e}, T = {t}: {r}");
                }
            }
        }
    }

    #[test]
    fn model_validity_flags_drives_outside_the_form() {
        let law = law();
        let v = law.validity();
        // Upper field limit (Ea0 / g)² = (2e4 / 1e-4)² = 4e16 V/m.
        assert!(close(v.field.max.unwrap(), 4.0e16, 1e-12));
        assert!(v.check(&Drive::new(300.0).with_field(4.0e16)).is_empty());
        let flagged = |d: Drive| v.check(&d).iter().map(|o| o.quantity).collect::<Vec<_>>();
        assert_eq!(
            flagged(Drive::new(300.0).with_field(4.0e16 * (1.0 + 1e-12))),
            [Quantity::Field]
        );
        assert_eq!(
            flagged(Drive::new(0.0).with_field(1.0e8)),
            [Quantity::Temperature]
        );
        // Thickness is unbounded: the law reads no thickness.
        assert!(v.check_thickness(1.0e-6).is_none());
        // Above the limit the activation energy would be negative.
        assert!(law.activation_energy(1.0e17) < 0.0);
    }

    #[test]
    fn caller_supplied_validity_is_reported() {
        let law = law().with_validity(chen_2006::VALIDITY);
        assert_eq!(law.validity(), chen_2006::VALIDITY);
        assert!(law
            .validity()
            .check(&Drive::new(423.15).with_field(5.0e8))
            .is_empty());
        let out: Vec<_> = law
            .validity()
            .check(&Drive::new(300.0).with_field(1.0e8))
            .iter()
            .map(|o| o.quantity)
            .collect();
        assert_eq!(out, [Quantity::Field, Quantity::Temperature]);
    }

    #[test]
    fn invalid_parameters_are_rejected() {
        let assumed = Parameter::assumed;
        let k = BOLTZMANN.value();
        let build = |lambda: f64, e_ref: f64, t_ref: f64, ea0: Parameter, g: Parameter| {
            SqrtE::new(
                assumed(lambda, "1/s"),
                assumed(e_ref, "V/m"),
                assumed(t_ref, "K"),
                ea0,
                g,
            )
        };
        let ea0 = assumed(k * EA0_OVER_K, "J");
        let g = assumed(k * G_OVER_K, G_UNIT);
        assert!(build(LAMBDA_REF, E_REF, T_REF, ea0, g).is_ok());
        // An eV value is refused, not misread.
        let ev = assumed(2.38 * ELEMENTARY_CHARGE.value(), "eV");
        assert!(matches!(
            build(LAMBDA_REF, E_REF, T_REF, ev, g),
            Err(InvalidParameter { name: "Ea0", .. })
        ));
        let wrong_unit = assumed(k * G_OVER_K, "(m/V)^(1/2)");
        assert!(matches!(
            build(LAMBDA_REF, E_REF, T_REF, ea0, wrong_unit),
            Err(InvalidParameter { name: "g", .. })
        ));
        // Signs: lambda_ref >= 0, the rest > 0. `Parameter` itself refuses
        // NaN and infinities.
        for (lambda, e_ref, t_ref, zero) in [
            (-1.0, E_REF, T_REF, false),
            (LAMBDA_REF, 0.0, T_REF, false),
            (LAMBDA_REF, -E_REF, T_REF, false),
            (LAMBDA_REF, E_REF, 0.0, false),
            (LAMBDA_REF, E_REF, T_REF, true),
        ] {
            let (ea, gg) = if zero {
                (assumed(0.0, "J"), g)
            } else {
                (ea0, g)
            };
            assert!(build(lambda, e_ref, t_ref, ea, gg).is_err());
        }
        assert!(build(LAMBDA_REF, E_REF, T_REF, ea0, assumed(0.0, G_UNIT)).is_err());
        assert!(build(LAMBDA_REF, E_REF, T_REF, ea0, assumed(-k, G_UNIT)).is_err());
        // lambda_ref = 0 is allowed and gives no generation.
        let off = build(0.0, E_REF, T_REF, ea0, g).unwrap();
        assert_eq!(off.rate(&Drive::new(300.0).with_field(1.0e8)), 0.0);
    }

    #[test]
    fn first_bad_parameter_is_named_and_its_unit_fault_before_its_sign() {
        let k = BOLTZMANN.value();
        let valid = [
            Parameter::assumed(LAMBDA_REF, "1/s"),
            Parameter::assumed(E_REF, "V/m"),
            Parameter::assumed(T_REF, "K"),
            Parameter::assumed(k * EA0_OVER_K, "J"),
            Parameter::assumed(k * G_OVER_K, G_UNIT),
        ];
        let build = |p: &[Parameter]| {
            SqrtE::new(p[0], p[1], p[2], p[3], p[4]).map(|law| law.parameters().to_vec())
        };
        crate::kinetics::tests::assert_first_error_wins(
            &NAMES.map(|(name, _)| name),
            &valid,
            &build,
        );
    }

    // Chen et al. 2006, Fig. 3 (p. 47): Ea against √V is the printed line
    // `2.38 − 0.26·V^0.5` (eV), and the measured activation energies at
    // 27.5, 32.5, 37.5 and 50 V lie on it. Marker centres read from the
    // page by two readers who agree within 0.005 eV: 1.013, 0.923, 0.772 and
    // 0.552 eV. Tolerance 0.03 eV: the largest residual of the printed fit.
    #[test]
    fn chen_2006_fig_3_activation_energy() {
        let law = paper_law(chen_2006::EA0, chen_2006::g_fit(), IonFlux::Schottky);
        let e = ELEMENTARY_CHARGE.value();
        assert!(close(chen_2006::EA0.value() / e, 2.38, 1e-12));
        assert!(close(
            chen_2006::g_fit().value() / e,
            0.26 * chen_2006::SPACING.value().sqrt(),
            1e-12
        ));
        let measured = [(27.5, 1.013), (32.5, 0.923), (37.5, 0.772), (50.0, 0.552)];
        for (volts, ea_measured) in measured {
            let field = volts / chen_2006::SPACING.value();
            let ea = law.activation_energy(field) / e;
            let printed = 2.38 - 0.26 * volts.sqrt();
            assert!(close(ea, printed, 1e-3), "{volts} V: {ea} vs {printed}");
            assert!(
                (ea - ea_measured).abs() <= 0.03,
                "{volts} V: {ea} vs {ea_measured}"
            );
        }
    }

    // Chen et al. 2006, Fig. 4 (p. 48): γ in V^-0.5 against 1000/T. Marker
    // centres read from the page by two readers who agree within 0.005:
    // 3.806 at 295 °C, 3.975 at 250 °C, 4.149 at 200 °C and 5.021 at
    // 150 °C. Their γ·T is constant to within 7 %, which is the tolerance.
    #[test]
    fn chen_2006_fig_4_gamma_falls_as_one_over_t() {
        let measured = [
            (568.15, 3.806),
            (523.15, 3.975),
            (473.15, 4.149),
            (423.15, 5.021),
        ];
        let mean_gamma_t: f64 = measured.iter().map(|&(t, g)| g * t).sum::<f64>() / 4.0;
        for &(t, gamma_v) in &measured {
            assert!((gamma_v * t / mean_gamma_t - 1.0).abs() <= 0.07, "{t} K");
        }
        // The law fitted to the mean of Fig. 4: g / (k_B T) is the slope per
        // √(V/m), and g / (k_B T √d) the slope per √V at the paper's spacing.
        let g = Parameter::new(
            mean_gamma_t * BOLTZMANN.value() * chen_2006::SPACING.value().sqrt(),
            G_UNIT,
            Source::Citation(CHEN2006),
            None,
        );
        let law = paper_law(chen_2006::EA0, g, IonFlux::Schottky);
        for &(t, gamma_v) in &measured {
            let got = law.gamma(t) / chen_2006::SPACING.value().sqrt();
            assert!(
                (got / gamma_v - 1.0).abs() <= 0.07,
                "{t} K: {got} vs {gamma_v}"
            );
        }
        // The paper's other two routes to g bracket Fig. 4 at 150 °C
        // (k_B T = 0.03646 eV): 2β_S with k = 3.0 gives 3.79 V^-0.5, the
        // Fig. 3 fit 7.13, against 5.02 measured. The absolute acceleration
        // is therefore not pinned by the paper.
        let gamma_150 = |law: &SqrtE| law.gamma(423.15) / chen_2006::SPACING.value().sqrt();
        let theory = paper_law(chen_2006::EA0, beta_pf(3.0), IonFlux::Schottky);
        let fit = paper_law(chen_2006::EA0, chen_2006::g_fit(), IonFlux::Schottky);
        assert!(close(gamma_150(&theory), 3.79, 5e-3));
        assert!(close(gamma_150(&fit), 7.13, 5e-3));
        assert!(gamma_150(&theory) < 5.021 && 5.021 < gamma_150(&fit));
    }

    // Chen et al. 2006, Table 2 (p. 50): the only absolute lifetimes of the
    // paper, 6.08e5, 2.49e5 and 1.25e5 s at 5.0 MV/cm and 125, 150 and
    // 175 °C. Their two-point Arrhenius energy over 125 to 175 °C is
    // 0.486 eV; the Fig. 3 fit gives 0.5415 eV at 50 V. Tolerance 0.06 eV.
    #[test]
    fn chen_2006_table_2_arrhenius_energy_agrees_with_fig_3() {
        let (t1, t3) = (398.15, 448.15);
        let table_ea = (6.08e5_f64 / 1.25e5).ln() / (1.0 / t1 - 1.0 / t3) * BOLTZMANN.value();
        assert!(close(table_ea / ELEMENTARY_CHARGE.value(), 0.486, 2e-3));
        let law = paper_law(chen_2006::EA0, chen_2006::g_fit(), IonFlux::Schottky);
        let at_5_mv_cm = law.activation_energy(5.0e8);
        assert!((at_5_mv_cm - table_ea).abs() <= 0.06 * ELEMENTARY_CHARGE.value());
    }

    // Suzumura et al. 2006, Fig. 7(b) (p. 486), Structure A at 250 °C:
    // log10 of the 63.2 % time to failure (arbitrary units) at 0.63, 1.25,
    // 1.88, 2.5 and 3.13 MV/cm, read from the page by two readers who agree
    // within 0.01: 3.66, 2.08, 1.10, 0.30 and −0.30. Eq. (6) with k = 4.9
    // follows the end-to-end ratio within 20 % and every point within
    // 0.2 decade; its largest deviation is 0.17 decade at 1.25 MV/cm.
    #[test]
    fn suzumura_2006_eq_6_reproduces_fig_7b() {
        let measured = [
            (0.63, 3.66),
            (1.25, 2.08),
            (1.88, 1.10),
            (2.5, 0.30),
            (3.13, -0.30),
        ];
        let law = paper_law(chen_2006::EA0, beta_pf(4.9), IonFlux::PooleFrenkel);
        let (t, last) = (523.15, measured[4].0 * 1.0e8);
        for &(e_mv_cm, log_ttf) in &measured {
            let got = log_lifetime_ratio(&law, e_mv_cm * 1.0e8, last, t);
            let expected = log_ttf - measured[4].1;
            assert!(
                (got - expected).abs() <= 0.2,
                "{e_mv_cm} MV/cm: {got} vs {expected}"
            );
        }
        let ratio = 10.0f64.powf(log_lifetime_ratio(&law, measured[0].0 * 1.0e8, last, t));
        let measured_ratio = 10.0f64.powf(measured[0].1 - measured[4].1);
        assert!(
            (ratio / measured_ratio - 1.0).abs() <= 0.2,
            "{ratio} vs {measured_ratio}"
        );
        // Without the E^(-1) prefactor the form is not Eq. (6): the
        // end-to-end ratio loses the factor 3.13 / 0.63.
        let schottky = paper_law(chen_2006::EA0, beta_pf(4.9), IonFlux::Schottky);
        let plain = 10.0f64.powf(log_lifetime_ratio(
            &schottky,
            measured[0].0 * 1.0e8,
            last,
            t,
        ));
        assert!(close(ratio / plain, 3.13 / 0.63, 1e-9));
    }

    // Suzumura et al. 2006, Fig. 11 (p. 488), Structure B at 125 °C: log10
    // of the 63.2 % time to failure (arbitrary units) at about 2.9, 3.6, 4.3
    // and 5.0 MV/cm, read from the page (±0.15 decade, ±0.1 MV/cm): 3.26,
    // 1.91, 1.03 and 0.10. Eq. (6) with k = 3.0 follows every point within
    // 0.3 decade and the end-to-end ratio within 50 %; the reading error of
    // one end alone moves that ratio by about 40 %.
    #[test]
    fn suzumura_2006_eq_6_reproduces_fig_11() {
        let measured = [(2.9, 3.26), (3.6, 1.91), (4.3, 1.03), (5.0, 0.10)];
        let law = paper_law(chen_2006::EA0, beta_pf(3.0), IonFlux::PooleFrenkel);
        let (t, last) = (398.15, 5.0e8);
        for &(e_mv_cm, log_ttf) in &measured {
            let got = log_lifetime_ratio(&law, e_mv_cm * 1.0e8, last, t);
            assert!(
                (got - (log_ttf - 0.10)).abs() <= 0.3,
                "{e_mv_cm} MV/cm: {got}"
            );
        }
        let ratio = 10.0f64.powf(log_lifetime_ratio(&law, 2.9e8, last, t));
        assert!((ratio / 10.0f64.powf(3.16) - 1.0).abs() <= 0.5, "{ratio}");
    }

    // Suzumura et al. 2006, Figs. 10 and 12 (p. 488): the activation energy
    // of the lifetime against √E is a straight line of slope β(k) whose
    // zero-field intercept, read from the plotted theoretical lines, is
    // 1.60 eV for Structure A (k = 4.9) and 1.59 eV for B (k = 3.0). The
    // text states no intercept. Tolerance 0.02 eV on the line readings.
    #[test]
    fn suzumura_2006_figs_10_and_12_activation_energy_lines() {
        let e = ELEMENTARY_CHARGE.value();
        for (k, ea0_ev, line) in [
            (
                4.9,
                1.600,
                [(1000.0, 1.257), (1500.0, 1.086), (2500.0, 0.743)],
            ),
            (
                3.0,
                1.590,
                [(1000.0, 1.152), (2000.0, 0.713), (2500.0, 0.494)],
            ),
        ] {
            let ea0 = Parameter::new(ea0_ev * e, "J", Source::Citation(SUZUMURA2006), None);
            let law = paper_law(ea0, beta_pf(k), IonFlux::PooleFrenkel);
            for (root_v_cm, ea_line) in line {
                let field = root_v_cm * root_v_cm * 1.0e2;
                let got = law.activation_energy(field) / e;
                assert!(
                    (got - ea_line).abs() <= 0.02,
                    "k = {k}, √E = {root_v_cm}: {got} vs {ea_line}"
                );
            }
        }
    }

    #[test]
    fn cited_constants_match_the_papers() {
        let e = ELEMENTARY_CHARGE.value();
        assert_eq!(
            chen_2006::VALIDITY.field.min,
            Some(22.5 / chen_2006::SPACING.value())
        );
        assert_eq!(
            chen_2006::VALIDITY.field.max,
            Some(55.0 / chen_2006::SPACING.value())
        );
        // Chen et al., Eq. (6c): 2β_S is the Poole–Frenkel coefficient at
        // the same permittivity, here 4.38e-5 eV (m/V)^1/2 for k = 3.
        assert!(close(beta_pf(3.0).value() / e, 4.38e-5, 2e-3));
        assert!(close(chen_2006::BETA_S.value() / e, 1.85e-5, 1e-3));
        // The printed fit is 1.9 times the model coefficient.
        assert!(close(
            chen_2006::g_fit().value() / beta_pf(3.0).value(),
            1.876,
            2e-3
        ));
        assert_eq!(suzumura_2006::K_PF_STRUCTURE_A.value(), 4.9);
        assert_eq!(suzumura_2006::K_PF_STRUCTURE_B.value(), 3.0);
    }

    #[test]
    fn every_parameter_is_cited_formula_or_assumed_with_a_row() {
        let doc = include_str!("../../../../docs/data-provenance.md");
        let law = paper_law(chen_2006::EA0, chen_2006::g_fit(), IonFlux::PooleFrenkel);
        for p in law.parameters() {
            let row = doc
                .lines()
                .find(|l| l.starts_with(&format!("| `SqrtE` `{}`", p.name)))
                .unwrap_or_else(|| panic!("no provenance row for {}", p.name));
            assert!(row.contains("sqrt_e.rs"), "{row}");
            match p.parameter.source() {
                Source::Citation(key) => assert!(row.contains(key), "{row}"),
                Source::Formula(_) => assert!(row.contains("formula"), "{row}"),
                Source::Assumed => assert!(row.contains("assumed"), "{row}"),
            }
        }
        for (prefix, key) in [
            ("| `sqrt_e::chen_2006::SPACING`", CHEN2006),
            ("| `sqrt_e::chen_2006::K_SICOH`", CHEN2006),
            ("| `sqrt_e::chen_2006::EA0`", CHEN2006),
            ("| `sqrt_e::chen_2006::EA_SLOPE`", CHEN2006),
            ("| `sqrt_e::chen_2006::BETA_S`", CHEN2006),
            ("| `sqrt_e::chen_2006::VALIDITY`", CHEN2006),
            ("| `sqrt_e::suzumura_2006::K_PF_STRUCTURE_A`", SUZUMURA2006),
            ("| `sqrt_e::suzumura_2006::K_PF_STRUCTURE_B`", SUZUMURA2006),
            (
                "| `sqrt_e::suzumura_2006::STRUCTURE_A_VALIDITY`",
                SUZUMURA2006,
            ),
            (
                "| `sqrt_e::suzumura_2006::STRUCTURE_B_VALIDITY`",
                SUZUMURA2006,
            ),
            ("| `sqrt_e::IonFlux`", "sqrt_e.rs"),
        ] {
            let row = doc
                .lines()
                .find(|l| l.starts_with(prefix))
                .unwrap_or_else(|| panic!("no provenance row for {prefix}"));
            assert!(row.contains(key) && row.contains("sqrt_e.rs"), "{row}");
        }
    }
}

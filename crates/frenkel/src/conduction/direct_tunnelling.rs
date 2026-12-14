//! Direct tunnelling: WKB transmission with the Tsu–Esaki supply function
//! (design note `docs/design/m4-conduction.md` section 2.2).
//!
//! ```text
//! J = (q m_t / (2 π^2 ħ^3)) ∫ T(ε) N(ε) dε
//! N(ε) = k_B T ln[ (1 + exp(−ε / k_B T)) / (1 + exp(−(ε + q|V|) / k_B T)) ]
//! T(ε) = exp( −2 Σ_layers ∫ κ dz ),   κ = sqrt(2 m(z) (U(z) − E)) / ħ  where U > E, else 0
//! ```
//!
//! `ε = E − E_F,cathode` is the longitudinal energy measured from the cathode
//! Fermi level, `m_t` the transverse effective mass of the electrodes (both
//! electrodes are the same metal), `m(z)` the tunnelling mass of each layer
//! and `U(z)` the [`PotentialProfile`]. This is the design note's
//! `(q m_t k_B T / 2π²ħ³) ∫ T ln[(1+e^{(E_F−E_z)/kT}) / (1+e^{(E_F−E_z−qV)/kT})] dE_z`
//! with `ε = E_z − E_F`.
//!
//! # Sources
//!
//! - R. Tsu and L. Esaki, Appl. Phys. Lett. 22, 562 (1973). \[unchecked\]: not
//!   read for this implementation, so no equation number is quoted.
//! - The supply function and its prefactor `q m_t / (2π²ħ³)` (spin factor 2
//!   included) are \[re-derived\] in the design note, section 2.2, whose
//!   zero-temperature limit reproduces the Fowler–Nordheim `A` of section
//!   2.1. The WKB exponent is the textbook one. \[textbook\]
//!
//! # Model and regime
//!
//! - **WKB, no reflection, no above-barrier term.** `κ = 0` where `E >= U`,
//!   so a classically allowed stretch contributes nothing and an energy above
//!   the whole profile has `T = 1`. Interface reflection, the WKB prefactor
//!   and above-barrier oscillations are left out. The error against the exact
//!   Airy-function transmission of a trapezoidal barrier is measured in
//!   `tests/conduction_pre_breakdown.rs` (design note open question 5).
//! - **Any field and any number of layers.** The exponent is a sum over the
//!   profile's [`Segment`](super::Segment)s, since `U` is exactly linear
//!   in each layer. At high field it tends to Fowler–Nordheim (design note
//!   section 6, tested).
//! - **No barrier.** A profile entirely at or below the cathode Fermi level
//!   has `T = 1` over the window, and the result is the full supply-limited
//!   (ballistic) Tsu–Esaki current of the window. It is finite and defined,
//!   but it is outside the tunnelling regime and is not a physical
//!   prediction.
//! - **Energy window and cut-offs.** The integral runs over the cathode Fermi
//!   sea from its band bottom, `ε = −E_F`, up to a window top
//!   `window_kt · k_B T` above its Fermi level ([`DtQuadrature`], default
//!   `window_kt = 40`, where the occupancy is `e^{-40} ≈ 4e-18`). Energies
//!   above the top are omitted. That is valid only while
//!   `T(ε) e^{−ε/k_B T}` decays above `E_F`; for a barrier that is thick at
//!   the Fermi level and thinner higher up, thermally assisted tunnelling
//!   puts the integrand's peak well above `E_F`, and a 40 `k_B T` window
//!   cuts it off. Example (issue #521, 300 K, `E_F` = 5 eV): a 20 nm film,
//!   tunnelling mass 0.3 `m_0`, relative permittivity 10, barrier rising
//!   linearly from 1.0 eV at each electrode to 2.5 eV at mid-thickness, at
//!   1 V: the 40 `k_B T` current is 3.0e-30 A/m², the converged one
//!   4.2e-21 A/m², 9 decades higher. Two modes:
//!   - [`DirectTunnelling::new`] is **adaptive**. The window doubles from
//!     the default while the whole omitted tail fails a bound, and stops
//!     when the bound passes. The bound is the model's own: with
//!     `θ = k_B T` and `r = e^{−q|V|/θ}` the supply function is
//!     `N(ε) = θ ∫_{r e^{−ε/θ}}^{e^{−ε/θ}} du/(1 + u) ≤ θ (1 − r) e^{−ε/θ}`,
//!     and above a window top `h` the transmission is at most 1, so
//!     `∫_h^∞ T N dε ≤ θ² e^{−h/θ} (1 − r)`. The bound holds whatever the
//!     barrier does above the window — a second transmission maximum there
//!     cannot be missed — and is strictly positive at a positive
//!     separation, so an empty or underflowed first window is extended, not
//!     returned as a zero. A slab of the doubling above `1e-3` of the total
//!     is added to the integral; a negligible slab is discarded, so a case
//!     already converged keeps the plain value bit for bit. If the cap of
//!     400 `k_B T` is reached with the bound still above the tolerance, the
//!     call fails with [`ConductionError::EnergyWindow`]: a value there
//!     would be a lower bound of unknown depth, not a result.
//!   - [`DirectTunnelling::with_quadrature`] is **exact**: `window_kt` is
//!     used as given and never extended, and never an error: results with
//!     an explicit window do not change, and the same bound, evaluated by
//!     the reporting entry points without touching the integral, sets the
//!     truncation flag when the part above the window was not shown
//!     negligible.
//!
//!   [`DirectTunnelling::current_density_with_window`] returns a
//!   [`DtWindow`] with the window reached and a `truncated` flag: set for an
//!   exact window whose omitted part was not shown negligible (an adaptive
//!   window is converged or fails, so its flag is always clear). A
//!   truncated current is a lower bound, not a result: the flag bounds
//!   the omitted tail of the energy integral only, not the quadrature
//!   inside the window. Through
//!   [`Conduction::current_density_contacts_with_window`] the same report
//!   reaches a caller that sums mechanisms, and so the `[stack_mc]`
//!   summary of the CLI (`crates/frenkel-cli`). The anode band
//!   bottom lies `q|V|` below the cathode's, so every window energy
//!   propagates in the anode.
//! - **Semiconductor cathode.** [`DirectTunnelling::current_density_with_floor`]
//!   starts the window at a band edge instead of `−E_F` (issue #510), so a
//!   semiconductor source has no carriers in its gap. Without a floor the
//!   window is a metal Fermi sea. A band edge above the initial window top
//!   leaves that window empty, not supply-free: an adaptive window
//!   re-anchors on the first doubling step above the edge and integrates the
//!   supply above it (review of #522); a fixed window is exactly `0.0` and
//!   flagged. The floor reference and the mass in the
//!   prefactor are described there.
//! - `V = 0` returns exactly `0.0` (the supply function vanishes
//!   identically), and so does any true contact separation at or below zero,
//!   with a clear flag (terminal equilibrium, review of #522). Defects are
//!   ignored (defect-free background).
//!
//! # Quadrature
//!
//! [`crate::numerics::GaussLegendre`] only (design note section 8).
//!
//! - **Space.** The per-segment WKB integral is the one shared with the
//!   trap-assisted channel (crate-private `conduction::wkb`, #122): each
//!   segment is cut at its exact turning point and integrated in
//!   `σ = sqrt(U − E)`. For planar segments the transformed integrand is
//!   polynomial, so `space_order >= 2` is exact up to rounding. In coaxial
//!   shells the transformed integrand includes a radial exponential weight.
//!   Check convergence by increasing `space_order`, especially for large
//!   ratios of shell thickness to inner radius.
//! - **Energy.** Composite Gauss–Legendre of order `energy_order` (default 8)
//!   on panels no wider than `panel_width` (default 0.02 eV). Panel edges are
//!   placed at the window ends, at both Fermi levels (`ε = 0`, `ε = −q|V|`)
//!   and at `±k k_B T` from each for `k = 1, 2, 4, …, 32` (so the Fermi edges
//!   are resolved at any temperature), and at every segment end value of
//!   `U − E_F,cathode`, where `T(ε)` has a kink as a turning point crosses an
//!   interface. Convergence under doubling of both orders and halving of the
//!   panel width is tested in `tests/conduction_pre_breakdown.rs`.
//! - The log of the supply function is evaluated as a difference of
//!   `ln(1 + e^x)` written with `ln_1p` and `exp` of a non-positive argument,
//!   so a very small `T` (large `|ε| / k_B T`) neither overflows nor takes
//!   `ln 0`, and `T(ε) → 0` underflows to `0.0` harmlessly.
//!
//! # Electrode orientation
//!
//! The design note writes its integrals from the cathode. On a
//! [`PotentialProfile`] (`z = 0` at the electrode at `V`, `U = 0` at the
//! Fermi level of the electrode at `z = L`):
//!
//! - `V > 0`: the cathode is the electrode at `z = L`, `E_F,cathode = 0` on
//!   the `U` scale, and electrons move towards decreasing `z`
//!   (cathode-origin distance `L − z`).
//! - `V < 0`: the cathode is the electrode at `z = 0`,
//!   `E_F,cathode = −qV = q|V|`, and electrons move towards increasing `z`
//!   (cathode-origin distance `z`).
//!
//! The WKB exponent `Σ ∫ κ dz` over the whole stack does not depend on the
//! direction of travel, so it is evaluated on the profile's own `z` and
//! segment order. What depends on the orientation is the energy reference:
//! `ε` is measured from the cathode Fermi level, so the profile energy at
//! which `T` is evaluated is `E = ε + E_F,cathode`, and the window starts at
//! the cathode band bottom. The injection direction is tested with an
//! asymmetric stack and its mirror under both polarities. The orientation
//! helper is private to the M4 mechanisms; the map is stated in the design
//! note `docs/design/m4-conduction.md` section 1 ("Two coordinates").

use crate::conduction::injection::Cathode;
use crate::conduction::wkb;
use crate::conduction::{
    check_defects, check_temperature, positive_parameter, softplus, ColumnDefect, Conduction,
    ConductionError, PotentialProfile,
};
use crate::constants;
use crate::numerics::GaussLegendre;
use crate::parameter::Parameter;

/// Multiples of `k_B T` at which extra panel edges sit around each Fermi
/// level. Numerical, not physical.
const EDGE_MULTIPLES: [f64; 6] = [1.0, 2.0, 4.0, 8.0, 16.0, 32.0];

/// Relative size below which a window extension slab is negligible and
/// below which the bound on the whole omitted tail must fall (issue #521).
/// Numerical, not physical.
const WINDOW_TOLERANCE: f64 = 1.0e-3;

/// Largest window an adaptive call extends to, in `k_B T` above the cathode
/// Fermi level (about 10 eV at 300 K). Reaching it without the tail bound
/// closing the integral is [`ConductionError::EnergyWindow`] for an adaptive
/// call; an exact window is never extended and never fails on it.
const WINDOW_CAP_KT: f64 = 400.0;

/// What the energy window of one [`DirectTunnelling`] integral did (issue
/// #521). See the module docs, "Energy window and cut-offs".
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DtWindow {
    /// The window top actually integrated to, in units of `k_B T` above the
    /// cathode Fermi level.
    pub window_kt_used: f64,
    /// `true` when the omitted part of the energy integral was not shown to
    /// be negligible. Only an **exact** window
    /// ([`DirectTunnelling::with_quadrature`]) can set it: its integral is
    /// used as given, and the flag says the part above it was not shown
    /// below the tolerance — every discarded check-slab below the tolerance
    /// and, above the window the bound is taken at,
    /// `∫ T N dε ≤ k_B²T² e^{−h/k_B T} (1 − e^{−q|V|/k_B T})` (`T ≤ 1`
    /// closes the estimate; issue #521). An adaptive window either returns a
    /// window whose omitted tail is bounded below the tolerance, with the
    /// flag clear, or fails with [`ConductionError::EnergyWindow`]. A
    /// truncated current is a lower bound, not a result. The flag bounds
    /// the omitted tail of the energy integral only: a clear flag says the
    /// tail above the window is negligible, not that the quadrature inside
    /// the window has converged (that is [`DtQuadrature`]'s business, tested
    /// in `tests/conduction_pre_breakdown.rs`).
    pub truncated: bool,
}

/// The contact side of the supply function when a contact's chemical
/// potential is not the one the profile was built with (issue #516), and the
/// band-edge floor of a semiconductor source (issue #510).
///
/// All energies are in J on the profile's `U` scale. A semiconductor
/// electrode's profile is built at the dielectric voltage, with the surface
/// band edges at their bulk distance from the profile's Fermi level of that
/// electrode, so that the profile Fermi levels differ by `q V_ox`. The two
/// contact chemical potentials differ by the applied `q V`. The difference is
/// carried here as a shift of the semiconductor's chemical potential, on the
/// same reference as the profile and the band edges. Source: A. Gehring,
/// *Simulation of Tunneling in Semiconductor Devices*, TU Wien dissertation
/// (2003), section 3.3.1 (supply with both Fermi energies on one axis) and
/// section 3.4.1, Eq. 3.47 (band edges shifted with the local potential);
/// both \[abstract\] here (HTML read by a reviewer, not by the author of this
/// code). `Default` (no floor, no shifts) is the metal-metal supply.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct SupplyContacts {
    /// The supply's lower limit, measured from the source Fermi level of the
    /// profile (the bulk distance of the carrier band edge), or `None` for a
    /// metal Fermi sea. As the `supply_floor` of
    /// [`DirectTunnelling::current_density_with_floor`].
    pub floor: Option<f64>,
    /// The true chemical potential of the source minus the one the profile
    /// was built with. Zero for a metal source.
    pub source_shift: f64,
    /// The same for the destination. Zero for a metal destination.
    pub destination_shift: f64,
}

/// Quadrature settings of [`DirectTunnelling`]. Numerical choices, not
/// physical parameters; see the module docs, "Quadrature".
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DtQuadrature {
    /// Gauss–Legendre order of each energy panel (at least 1).
    pub energy_order: usize,
    /// Gauss–Legendre order of each spatial piece (at least 2).
    pub space_order: usize,
    /// Largest energy panel width, in J (finite, positive).
    pub panel_width: f64,
    /// Upper energy cut-off above the cathode Fermi level, in units of
    /// `k_B T` (finite, positive).
    pub window_kt: f64,
}

impl Default for DtQuadrature {
    /// `energy_order = 8`, `space_order = 16`, `panel_width = 0.02 eV`,
    /// `window_kt = 40`.
    fn default() -> Self {
        Self {
            energy_order: 8,
            space_order: 16,
            panel_width: 0.02 * constants::ELEMENTARY_CHARGE.value(),
            window_kt: 40.0,
        }
    }
}

/// Direct tunnelling by WKB with the Tsu–Esaki supply (design note section
/// 2.2).
///
/// Holds the two electrode parameters, which the caller supplies as
/// [`Parameter`]s (frenkel has no default values for them; design note
/// section 2.2: both `assumed`), and the quadrature rules. The barrier and
/// the mass of every layer are read from the [`PotentialProfile`], not
/// stored here. See the module docs for the model, the regime, the
/// quadrature and the electrode orientation.
#[derive(Debug, Clone, PartialEq)]
pub struct DirectTunnelling {
    fermi_energy: Parameter,
    transverse_mass: Parameter,
    quadrature: DtQuadrature,
    /// `true` for [`Self::new`]: the window is extended as needed. `false`
    /// after [`Self::with_quadrature`]: `quadrature.window_kt` is exact.
    adaptive: bool,
    energy_rule: GaussLegendre,
    space_rule: GaussLegendre,
}

fn rule(order: usize, min: usize, name: &'static str) -> Result<GaussLegendre, ConductionError> {
    let bad = ConductionError::InvalidParameter {
        name,
        value: order as f64,
    };
    if order < min {
        return Err(bad);
    }
    GaussLegendre::new(order).map_err(|_| bad)
}

impl DirectTunnelling {
    /// Builds the mechanism with the default [`DtQuadrature`].
    ///
    /// - `fermi_energy`: `E_F`, the Fermi energy of the electrodes above
    ///   their conduction-band bottom, unit `"J"`, strictly positive.
    /// - `transverse_mass`: `m_t`, the transverse effective mass of the
    ///   electrodes, unit `"kg"`, strictly positive.
    ///
    /// # Errors
    ///
    /// [`ConductionError::WrongUnit`] or [`ConductionError::InvalidParameter`].
    pub fn new(
        fermi_energy: Parameter,
        transverse_mass: Parameter,
    ) -> Result<Self, ConductionError> {
        let q = DtQuadrature::default();
        Ok(Self {
            fermi_energy: positive_parameter(fermi_energy, "J", "fermi_energy")?,
            transverse_mass: positive_parameter(transverse_mass, "kg", "transverse_mass")?,
            quadrature: q,
            adaptive: true,
            energy_rule: rule(q.energy_order, 1, "energy_order")?,
            space_rule: rule(q.space_order, 2, "space_order")?,
        })
    }

    /// The same mechanism with other quadrature settings. The window is then
    /// **exact**: `quadrature.window_kt` is used as given and never extended
    /// (a mechanism from [`Self::new`] extends its window, see the module
    /// docs). Existing results with an explicit window are unchanged.
    ///
    /// # Errors
    ///
    /// [`ConductionError::InvalidParameter`] for an order below its minimum
    /// or a width or window that is not finite and positive.
    pub fn with_quadrature(self, quadrature: DtQuadrature) -> Result<Self, ConductionError> {
        for (name, v) in [
            ("panel_width", quadrature.panel_width),
            ("window_kt", quadrature.window_kt),
        ] {
            if !(v.is_finite() && v > 0.0) {
                return Err(ConductionError::InvalidParameter { name, value: v });
            }
        }
        Ok(Self {
            energy_rule: rule(quadrature.energy_order, 1, "energy_order")?,
            space_rule: rule(quadrature.space_order, 2, "space_order")?,
            quadrature,
            adaptive: false,
            ..self
        })
    }

    /// The electrode Fermi energy `E_F`, in J.
    #[must_use]
    pub const fn fermi_energy(&self) -> Parameter {
        self.fermi_energy
    }

    /// The electrode transverse mass `m_t`, in kg.
    #[must_use]
    pub const fn transverse_mass(&self) -> Parameter {
        self.transverse_mass
    }

    /// The quadrature settings.
    #[must_use]
    pub const fn quadrature(&self) -> DtQuadrature {
        self.quadrature
    }

    /// The WKB exponent `2 Σ ∫ κ dz` at the energy `energy`, in J **on the
    /// profile's `U` scale** (so `0` is the Fermi level of the electrode at
    /// `z = L`, the cathode for `V > 0`). Dimensionless, non-negative.
    #[must_use]
    pub fn wkb_exponent(&self, profile: &PotentialProfile, energy: f64) -> f64 {
        wkb::wkb_exponent(profile, energy, 0.0, profile.thickness(), &self.space_rule)
    }

    /// The WKB transmission `exp(−wkb_exponent)` at `energy` on the
    /// profile's `U` scale (see [`Self::wkb_exponent`]), in `[0, 1]`.
    #[must_use]
    pub fn transmission(&self, profile: &PotentialProfile, energy: f64) -> f64 {
        (-self.wkb_exponent(profile, energy)).exp()
    }

    /// The panel edges of the energy integral, in J relative to the cathode
    /// Fermi level, sorted and without duplicates.
    fn breakpoints(
        &self,
        profile: &PotentialProfile,
        kt: f64,
        lo: f64,
        hi: f64,
        source_fermi: f64,
        bias: f64,
    ) -> Vec<f64> {
        let mut pts = vec![lo, hi, 0.0, -bias];
        for k in EDGE_MULTIPLES {
            for centre in [0.0, -bias] {
                pts.push(centre - k * kt);
                pts.push(centre + k * kt);
            }
        }
        for s in profile.segments() {
            pts.push(s.u_start - source_fermi);
            pts.push(s.u_end - source_fermi);
        }
        let mut pts: Vec<f64> = pts.into_iter().filter(|e| (lo..=hi).contains(e)).collect();
        pts.sort_by(f64::total_cmp);
        pts.dedup();
        pts
    }

    /// The current density of [`Conduction::current_density_checked`] with the
    /// supply limited to energies at or above `supply_floor`, in J, measured
    /// from the cathode Fermi level on the profile's carrier-energy scale
    /// (the `ε` of the module docs). `None` is the metal Fermi sea,
    /// bit-for-bit the unrestricted result. A floor at or below the Fermi-sea
    /// bottom `−E_F` has no effect. A floor at or above the window top
    /// `window_kt · k_B T` leaves that window empty: for an adaptive
    /// mechanism (a floor below the band edge does not remove the carriers
    /// above it) the window extends above the floor and the result is the
    /// supply above the edge; for a fixed window it is exactly `0.0`.
    ///
    /// For a semiconductor cathode the caller passes the distance of the
    /// carrier band edge from the Fermi level (for holes, `E_F − E_v` at the
    /// surface), on the same energy reference as the profile and the
    /// chemical potentials. The prefactor still uses this mechanism's
    /// transverse mass `m_t`; it is the caller's to choose.
    ///
    /// # Errors
    ///
    /// As [`Conduction::current_density_checked`].
    pub fn current_density_with_floor(
        &self,
        profile: &PotentialProfile,
        temperature: f64,
        supply_floor: Option<f64>,
    ) -> Result<f64, ConductionError> {
        let contacts = SupplyContacts {
            floor: supply_floor,
            ..SupplyContacts::default()
        };
        self.current_density_with_contacts(profile, temperature, &contacts)
    }

    /// [`Self::current_density_with_floor`] with the contact chemical
    /// potentials of [`SupplyContacts`] (issue #516). The energy `ε` of the
    /// supply is measured from the **true** source chemical potential,
    /// `U_F + source_shift` on the profile's scale; the supply function takes
    /// the true contact separation `bias_energy + source_shift −
    /// destination_shift`; the floor, given from the profile's source Fermi
    /// level, is re-referenced to the true one. Zero shifts are bit-for-bit
    /// [`Self::current_density_with_floor`]. A true separation at or below
    /// zero (a stack voltage whose sign differs from the dielectric
    /// voltage's, see the stack docs) gives exactly `0.0`.
    ///
    /// # Errors
    ///
    /// As [`Conduction::current_density_checked`].
    pub fn current_density_with_contacts(
        &self,
        profile: &PotentialProfile,
        temperature: f64,
        contacts: &SupplyContacts,
    ) -> Result<f64, ConductionError> {
        let Some(c) = Cathode::of(profile) else {
            return Ok(0.0);
        };
        self.current_density_from_side(profile, temperature, c.at_far_end, contacts)
    }

    /// [`Self::current_density_with_contacts`] with the source of the carriers
    /// given by the caller, `source_at_far_end` for the electrode at `z = L`
    /// (issue #520), instead of by the sign of the profile's applied voltage.
    ///
    /// The profile of a semiconductor electrode is built at a drive parameter
    /// whose sign need not be the terminal voltage's, while the carriers go
    /// from the contact of higher chemical potential to the one of lower. A
    /// caller that knows the contact ordering names the source here and puts
    /// the difference between the contacts and the profile's Fermi levels in
    /// `contacts`; the supply takes the true separation `F_source +
    /// source_shift − F_destination − destination_shift` on the profile's
    /// scale, and the transmission is that of the profile as built. The
    /// profile may have zero applied voltage. A true separation at or below
    /// zero gives exactly `0.0`. With the side `Cathode::of` picks, this is
    /// [`Self::current_density_with_contacts`] bit for bit.
    ///
    /// # Errors
    ///
    /// As [`Conduction::current_density_checked`], and
    /// [`ConductionError::EnergyWindow`] when an adaptive window reaches its
    /// cap without the omitted tail being shown negligible.
    pub fn current_density_from_side(
        &self,
        profile: &PotentialProfile,
        temperature: f64,
        source_at_far_end: bool,
        contacts: &SupplyContacts,
    ) -> Result<f64, ConductionError> {
        let c = Cathode::at_side(profile, source_at_far_end);
        let kt = constants::BOLTZMANN.value() * temperature;
        let bias = c.bias_energy + contacts.source_shift - contacts.destination_shift;
        if bias <= 0.0 {
            return Ok(0.0);
        }
        let source_fermi = c.fermi_level + contacts.source_shift;
        self.window_integral(profile, kt, bias, source_fermi, contacts, false)
            .map(|(j, _)| j)
    }

    /// [`Self::current_density_with_contacts`] together with the energy
    /// window it used (issue #521). The current is the same value; the
    /// [`DtWindow`] says how far the window went and whether the omitted
    /// part of the integral could not be shown negligible. A fixed window
    /// (after [`Self::with_quadrature`]) is checked here, not extended.
    ///
    /// # Errors
    ///
    /// As [`Conduction::current_density_checked`], and
    /// [`ConductionError::EnergyWindow`] when an adaptive window reaches its
    /// cap without the omitted tail being shown negligible (a fixed window
    /// reports the truncation through the flag instead).
    pub fn current_density_with_window(
        &self,
        profile: &PotentialProfile,
        temperature: f64,
        contacts: &SupplyContacts,
    ) -> Result<(f64, DtWindow), ConductionError> {
        let w0 = self.quadrature.window_kt;
        let Some(c) = Cathode::of(profile) else {
            return Ok((
                0.0,
                DtWindow {
                    window_kt_used: w0,
                    truncated: false,
                },
            ));
        };
        let kt = constants::BOLTZMANN.value() * temperature;
        let bias = c.bias_energy + contacts.source_shift - contacts.destination_shift;
        let source_fermi = c.fermi_level + contacts.source_shift;
        self.window_integral(profile, kt, bias, source_fermi, contacts, true)
    }

    /// The Tsu–Esaki integral over `[lo, hi]` (J above the cathode Fermi
    /// level), summed panel by panel, without the prefactor.
    fn energy_sum(
        &self,
        profile: &PotentialProfile,
        kt: f64,
        lo: f64,
        hi: f64,
        source_fermi: f64,
        bias: f64,
    ) -> f64 {
        let pts = self.breakpoints(profile, kt, lo, hi, source_fermi, bias);
        let width = self.quadrature.panel_width;
        let integrand = |eps: f64| {
            let t = self.transmission(profile, eps + source_fermi);
            if t == 0.0 {
                0.0
            } else {
                t * supply(eps, bias, kt)
            }
        };
        let mut sum = 0.0;
        for w in pts.windows(2) {
            let (a, b) = (w[0], w[1]);
            let n = ((b - a) / width).ceil().max(1.0) as usize;
            let h = (b - a) / n as f64;
            for i in 0..n {
                let pa = a + h * i as f64;
                let pb = if i + 1 == n { b } else { pa + h };
                sum += self.energy_rule.integrate(integrand, pa, pb);
            }
        }
        sum
    }

    /// The integral, the window rule of the module docs, and the prefactor.
    /// `report` runs the convergence check of a fixed window, which flags
    /// instead of extending or failing. `bias` and `source_fermi` come from
    /// the caller's cathode side (issue #520); a true contact separation at
    /// or below zero gives exactly `0.0` with a clear flag (terminal
    /// equilibrium).
    ///
    /// # Errors
    ///
    /// [`ConductionError::EnergyWindow`] when an adaptive window reaches the
    /// cap without the omitted tail being shown negligible. A fixed window
    /// never fails here: it reports the truncation through the flag.
    fn window_integral(
        &self,
        profile: &PotentialProfile,
        kt: f64,
        bias: f64,
        source_fermi: f64,
        contacts: &SupplyContacts,
        report: bool,
    ) -> Result<(f64, DtWindow), ConductionError> {
        let w0 = self.quadrature.window_kt;
        let unchanged = DtWindow {
            window_kt_used: w0,
            truncated: false,
        };
        if bias <= 0.0 {
            // Zero true contact separation (terminal equilibrium): the
            // supply function vanishes identically.
            return Ok((0.0, unchanged));
        }
        let supply_floor = contacts.floor.map(|f| f - contacts.source_shift);
        let lo = supply_floor.map_or(-self.fermi_energy.value(), |floor| {
            floor.max(-self.fermi_energy.value())
        });
        let cap_kt = WINDOW_CAP_KT.max(w0);
        // A floor at or above the initial window top leaves that window
        // empty, not supply-free: the carriers live above the band edge. An
        // adaptive window re-anchors on the first doubling step above the
        // floor and integrates from there (review of #522); a fixed window
        // keeps its exact empty result and is flagged below.
        let mut w_base = w0;
        while supply_floor.is_some_and(|f| w_base <= f / kt) && w_base < cap_kt {
            w_base *= 2.0;
        }
        let w_base = w_base.min(cap_kt);
        let start_kt = if self.adaptive { w_base } else { w0 };
        let mut sum = self.energy_sum(profile, kt, lo, start_kt * kt, source_fermi, bias);
        let mut window = DtWindow {
            window_kt_used: start_kt,
            truncated: false,
        };
        if self.adaptive || report {
            // The whole omitted tail is bounded, not guessed (issue #521,
            // review of 2026-11-13): with r = exp(−bias/θ) the supply
            // function is N(ε) = θ ∫ from r·e^{−ε/θ} to e^{−ε/θ} of
            // du/(1 + u) ≤ θ (1 − r) e^{−ε/θ}, and the transmission is at
            // most 1, so above a window top h the tail obeys
            // ∫_h^∞ T N dε ≤ θ² e^{−h/θ} (1 − r). The bound holds whatever
            // the barrier does above the window, so a second transmission
            // maximum there cannot be missed, and it is strictly positive
            // at a positive separation, so a zero integral can never pass.
            let coeff = kt * kt * (1.0 - (-bias / kt).exp());
            let mut w = start_kt;
            let mut converged = false;
            while w <= cap_kt {
                // Converged when the bound on everything above the window
                // is below the tolerance of the integral so far. Each slab
                // between the integrated top and the window the bound is
                // taken at was discarded only for being below the same
                // tolerance, so a clear result bounds the whole omitted
                // part. A zero integral never passes (see above).
                if sum > 0.0 && coeff * (-w).exp() <= WINDOW_TOLERANCE * sum {
                    converged = true;
                    break;
                }
                if w == cap_kt {
                    break;
                }
                let next = (2.0 * w).min(cap_kt);
                let slab =
                    self.energy_sum(profile, kt, (w * kt).max(lo), next * kt, source_fermi, bias);
                if slab > WINDOW_TOLERANCE * sum {
                    if self.adaptive {
                        // A slab above the tolerance is part of the
                        // answer — also over an empty or underflowed
                        // first window, where the sum is still zero.
                        sum += slab;
                        window.window_kt_used = next;
                    } else {
                        // A fixed window keeps its own integral: the
                        // part above it was not shown negligible.
                        break;
                    }
                }
                w = next;
            }
            if self.adaptive && !converged {
                // The cap was reached with the tail not shown negligible:
                // a value here would be a lower bound of unknown depth.
                return Err(ConductionError::EnergyWindow { window_kt: cap_kt });
            }
            // A fixed window's flag reports whether the part above its
            // exact integral was shown negligible; an adaptive one only
            // returns converged windows.
            window.truncated = !converged;
        }
        let q = constants::ELEMENTARY_CHARGE.value();
        let hbar = constants::HBAR.value();
        let pi = std::f64::consts::PI;
        let pref = q * self.transverse_mass.value() / (2.0 * pi * pi * hbar * hbar * hbar);
        Ok((pref * sum, window))
    }
}

/// The supply function `N(ε) = k_B T ln[(1 + e^{−ε/kT}) / (1 + e^{−(ε+qV)/kT})]`,
/// in J, for `ε` relative to the cathode Fermi level and `qv = q|V| >= 0`.
fn supply(eps: f64, qv: f64, kt: f64) -> f64 {
    let a = -eps / kt;
    let b = -(eps + qv) / kt;
    let d = if a > 0.0 && b > 0.0 {
        // Both large-ish: the leading terms differ by exactly qv / kt.
        qv / kt + (-a).exp().ln_1p() - (-b).exp().ln_1p()
    } else {
        softplus(a) - softplus(b)
    };
    (kt * d).max(0.0)
}

impl Conduction for DirectTunnelling {
    /// The Tsu–Esaki current density in A/m^2, non-negative; exactly `0.0`
    /// at `V = 0`.
    fn current_density_checked(
        &self,
        profile: &PotentialProfile,
        _defects: &[ColumnDefect],
        temperature: f64,
    ) -> Result<f64, ConductionError> {
        self.current_density_with_floor(profile, temperature, None)
    }

    /// The floored supply of [`DirectTunnelling::current_density_with_floor`]
    /// (issue #512).
    fn current_density_checked_floored(
        &self,
        profile: &PotentialProfile,
        _defects: &[ColumnDefect],
        temperature: f64,
        supply_floor: Option<f64>,
    ) -> Result<f64, ConductionError> {
        self.current_density_with_floor(profile, temperature, supply_floor)
    }

    /// The contact-referenced supply of
    /// [`DirectTunnelling::current_density_with_contacts`] (issue #516).
    fn current_density_checked_contacts(
        &self,
        profile: &PotentialProfile,
        _defects: &[ColumnDefect],
        temperature: f64,
        contacts: &SupplyContacts,
    ) -> Result<f64, ConductionError> {
        self.current_density_with_contacts(profile, temperature, contacts)
    }

    /// The Tsu–Esaki current density with its energy-window report (issue
    /// #521): the current is the value
    /// [`Conduction::current_density_contacts`] returns, the window the one
    /// [`DirectTunnelling::current_density_with_window`] reports (a fixed
    /// window is checked here, not extended). Defects are ignored, as
    /// everywhere in this mechanism.
    fn current_density_contacts_with_window(
        &self,
        profile: &PotentialProfile,
        defects: &[ColumnDefect],
        temperature: f64,
        contacts: &SupplyContacts,
    ) -> Result<(f64, Option<DtWindow>), ConductionError> {
        check_temperature(temperature)?;
        check_defects(profile, defects)?;
        self.check_geometry(profile.geometry())?;
        let (j, w) = self.current_density_with_window(profile, temperature, contacts)?;
        if j.is_finite() {
            Ok((j, Some(w)))
        } else {
            Err(ConductionError::NonFiniteResult)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn supply_function_limits() {
        let kt = 0.025;
        // Deep below both Fermi levels: N -> qV.
        assert!((supply(-10.0, 1.0, kt) - 1.0).abs() < 1e-12);
        // Far above: N -> 0, no NaN.
        let n = supply(50.0, 1.0, kt);
        assert!((0.0..1e-300).contains(&n));
        // Zero temperature limit between the Fermi levels: N -> -eps.
        assert!((supply(-0.3, 1.0, 1e-6) - 0.3).abs() < 1e-9);
        // Tiny kT does not produce NaN or ln 0.
        assert!(supply(-0.3, 1.0, 1e-300).is_finite());
        assert_eq!(supply(-0.3, 0.0, kt), 0.0);
    }
}

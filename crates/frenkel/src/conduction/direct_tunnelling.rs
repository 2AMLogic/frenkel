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
//!   profile's [`Segment`]s, since `U` is exactly linear in each layer. At
//!   high field it tends to Fowler–Nordheim (design note section 6, tested).
//! - **No barrier.** A profile entirely at or below the cathode Fermi level
//!   has `T = 1` over the window, and the result is the full supply-limited
//!   (ballistic) Tsu–Esaki current of the window. It is finite and defined,
//!   but it is outside the tunnelling regime and is not a physical
//!   prediction.
//! - **Energy window and cut-offs.** The integral runs over the cathode Fermi
//!   sea from its band bottom, `ε = −E_F`, up to
//!   `ε = window_kt · k_B T` above its Fermi level ([`DtQuadrature`],
//!   default `window_kt = 40`, where the occupancy is `e^{-40} ≈ 4e-18`).
//!   Energies above the cut-off are omitted, which is valid while
//!   `T(ε) e^{−ε/k_B T}` decays above `E_F`, i.e. tunnelling rather than
//!   thermionic emission over the barrier dominates. The anode band bottom
//!   lies `q|V|` below the cathode's, so every window energy propagates in
//!   the anode.
//! - `V = 0` returns exactly `0.0` (the supply function vanishes
//!   identically). Defects are ignored (defect-free background).
//!
//! # Quadrature
//!
//! [`crate::numerics::GaussLegendre`] only (design note section 8).
//!
//! - **Space.** In a segment `κ²` is linear in `z`, so the turning point is
//!   known exactly. The segment is cut there, and on the classically
//!   forbidden piece the substitution `z = z_t ∓ σ²` (with `z_t` the zero of
//!   the linear `U − E`) turns `sqrt(U − E) dz` into `2 sqrt|dU/dz| σ² dσ`,
//!   which removes the square-root endpoint singularity; the rule of order
//!   `space_order >= 2` is then exact up to rounding. When `z_t` lies further
//!   from the piece than the piece's length (or the segment is flat) the
//!   integrand is analytic on a neighbourhood of the piece and the plain rule
//!   in `z` is used, which avoids cancellation in `σ`.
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
use crate::conduction::{ColumnDefect, Conduction, ConductionError, PotentialProfile, Segment};
use crate::constants;
use crate::numerics::GaussLegendre;
use crate::parameter::Parameter;

/// Multiples of `k_B T` at which extra panel edges sit around each Fermi
/// level. Numerical, not physical.
const EDGE_MULTIPLES: [f64; 6] = [1.0, 2.0, 4.0, 8.0, 16.0, 32.0];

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
    energy_rule: GaussLegendre,
    space_rule: GaussLegendre,
}

fn checked(
    p: Parameter,
    unit: &'static str,
    name: &'static str,
) -> Result<Parameter, ConductionError> {
    if p.unit() != unit {
        return Err(ConductionError::WrongUnit {
            expected: unit,
            found: p.unit(),
        });
    }
    if p.value() <= 0.0 {
        return Err(ConductionError::InvalidParameter {
            name,
            value: p.value(),
        });
    }
    Ok(p)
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
            fermi_energy: checked(fermi_energy, "J", "fermi_energy")?,
            transverse_mass: checked(transverse_mass, "kg", "transverse_mass")?,
            quadrature: q,
            energy_rule: rule(q.energy_order, 1, "energy_order")?,
            space_rule: rule(q.space_order, 2, "space_order")?,
        })
    }

    /// The same mechanism with other quadrature settings.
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
        2.0 * profile
            .segments()
            .iter()
            .map(|s| segment_kappa_integral(s, energy, &self.space_rule))
            .sum::<f64>()
    }

    /// The WKB transmission `exp(−wkb_exponent)` at `energy` on the
    /// profile's `U` scale (see [`Self::wkb_exponent`]), in `[0, 1]`.
    #[must_use]
    pub fn transmission(&self, profile: &PotentialProfile, energy: f64) -> f64 {
        (-self.wkb_exponent(profile, energy)).exp()
    }

    /// The panel edges of the energy integral, in J relative to the cathode
    /// Fermi level, sorted and without duplicates.
    fn breakpoints(&self, profile: &PotentialProfile, c: &Cathode, kt: f64) -> Vec<f64> {
        let lo = -self.fermi_energy.value();
        let hi = self.quadrature.window_kt * kt;
        let mut pts = vec![lo, hi, 0.0, -c.bias_energy];
        for k in EDGE_MULTIPLES {
            for centre in [0.0, -c.bias_energy] {
                pts.push(centre - k * kt);
                pts.push(centre + k * kt);
            }
        }
        for s in profile.segments() {
            pts.push(s.u_start - c.fermi_level);
            pts.push(s.u_end - c.fermi_level);
        }
        let mut pts: Vec<f64> = pts.into_iter().filter(|e| (lo..=hi).contains(e)).collect();
        pts.sort_by(f64::total_cmp);
        pts.dedup();
        pts
    }
}

/// `∫ κ dz` over one segment at the energy `e` (profile scale), with the
/// turning-point substitution of the module docs.
fn segment_kappa_integral(seg: &Segment, e: f64, rule: &GaussLegendre) -> f64 {
    let len = seg.z_end - seg.z_start;
    let ga = seg.u_start - e;
    let gb = seg.u_end - e;
    if ga <= 0.0 && gb <= 0.0 {
        return 0.0;
    }
    let c = (2.0 * seg.effective_mass).sqrt() / constants::HBAR.value();
    if ga == gb {
        return rule.integrate(|_| c * ga.sqrt(), 0.0, len);
    }
    // g(x) = U - e on local x in [0, len], linear with slope k and zero x0.
    let k = (gb - ga) / len;
    let x0 = -ga / k;
    let (p0, p1) = if ga > 0.0 && gb > 0.0 {
        (0.0, len)
    } else if ga > 0.0 {
        (0.0, x0.clamp(0.0, len))
    } else {
        (x0.clamp(0.0, len), len)
    };
    let piece = p1 - p0;
    if piece <= 0.0 {
        return 0.0;
    }
    // Distance from the zero of g to the near end of the forbidden piece.
    let dist = if k < 0.0 { x0 - p1 } else { p0 - x0 }.max(0.0);
    if dist <= piece {
        // x = x0 -+ sigma^2, g = |k| sigma^2, dx = 2 sigma d sigma.
        let ck = c * k.abs().sqrt();
        rule.integrate(
            |s| ck * s.abs() * 2.0 * s,
            dist.sqrt(),
            (dist + piece).sqrt(),
        )
    } else {
        rule.integrate(|x| c * (ga + k * x).max(0.0).sqrt(), p0, p1)
    }
}

/// `ln(1 + e^x)` without overflow.
fn softplus(x: f64) -> f64 {
    if x > 0.0 {
        x + (-x).exp().ln_1p()
    } else {
        x.exp().ln_1p()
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
        let Some(c) = Cathode::of(profile) else {
            return Ok(0.0);
        };
        let kt = constants::BOLTZMANN.value() * temperature;
        let pts = self.breakpoints(profile, &c, kt);
        let width = self.quadrature.panel_width;
        let integrand = |eps: f64| {
            let t = self.transmission(profile, eps + c.fermi_level);
            if t == 0.0 {
                0.0
            } else {
                t * supply(eps, c.bias_energy, kt)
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
        let q = constants::ELEMENTARY_CHARGE.value();
        let hbar = constants::HBAR.value();
        let pi = std::f64::consts::PI;
        let pref = q * self.transverse_mass.value() / (2.0 * pi * pi * hbar * hbar * hbar);
        Ok(pref * sum)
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

    #[test]
    fn softplus_is_stable() {
        assert_eq!(softplus(1000.0), 1000.0);
        assert_eq!(softplus(-1000.0), 0.0);
        assert!((softplus(0.0) - 2f64.ln()).abs() < 1e-15);
    }

    #[test]
    fn segment_integral_closed_form() {
        // Linear g from 2 to -1 over 3 units with mass such that c = 1:
        // integral of sqrt(2 - x) from 0 to 2 = (2/3) 2^{3/2}.
        let hbar = constants::HBAR.value();
        let m = hbar * hbar / 2.0;
        let seg = Segment {
            layer: 0,
            z_start: 0.0,
            z_end: 3.0,
            u_start: 2.0,
            u_end: -1.0,
            effective_mass: m,
        };
        let r = GaussLegendre::new(4).unwrap();
        let got = segment_kappa_integral(&seg, 0.0, &r);
        let want = 2.0 / 3.0 * 2f64.powf(1.5);
        assert!((got - want).abs() < 1e-14 * want, "{got} vs {want}");
        // Below the whole segment: plain rule on a smooth integrand.
        let got = segment_kappa_integral(&seg, -10.0, &GaussLegendre::new(16).unwrap());
        let want = 2.0 / 3.0 * (12f64.powf(1.5) - 9f64.powf(1.5)) / 1.0;
        assert!((got - want).abs() < 1e-13 * want, "{got} vs {want}");
        // Above the whole segment: zero.
        assert_eq!(segment_kappa_integral(&seg, 5.0, &r), 0.0);
    }
}

//! Elastic two-step trap-assisted tunnelling through generated defects: the
//! stress-induced leakage current (SILC) channel of M4.
//!
//! The specification is `docs/design/m4-conduction.md` section 2.4. Each
//! defect in a column is a trap. An electron tunnels from the cathode into the
//! trap and then from the trap to the anode, both steps elastic (no energy
//! change). Traps are independent channels, so the column current is the sum
//! over its defects.
//!
//! # Equation
//!
//! For one trap, with `s` the cathode-origin coordinate of design note
//! section 1 ("Two coordinates") and `s_t` the trap position in it:
//!
//! ```text
//! ν_in   = ν0 · exp( −2 ∫_0^{s_t} κ ds )         cathode → trap
//! ν_out  = ν0 · exp( −2 ∫_{s_t}^{L} κ ds )       trap → anode
//! i_trap = q · ν_in · ν_out / (ν_in + ν_out)       A
//! J_col  = Σ_defects i_trap / a0²                  A/m^2
//! κ(z)   = sqrt( 2 m(z) (U(z) − E_abs) ) / ħ   where U(z) > E_abs, else 0
//! ```
//!
//! `ν0` is an attempt frequency (1/s), `m(z)` the layer's tunnelling
//! effective mass, `U(z)` the [`PotentialProfile`], `a0` the M1 cell size and
//! `q` the elementary charge. Where `E_abs ≥ U(z)` the electron is above the
//! barrier and that stretch carries no tunnelling penalty (`κ = 0`).
//!
//! The `i_trap` form is the steady state of a single-level trap fed by one
//! rate and emptied by the other: with occupation `f`,
//! `df/dt = ν_in (1 − f) − ν_out f = 0` gives `f = ν_in / (ν_in + ν_out)`, and
//! the current through the trap is `q ν_out f`. It is limited by the slower
//! step and never exceeds `q · min(ν_in, ν_out)`. The `κ` integral is the WKB
//! exponent of design note section 2.2. **\[re-derived\]**: the equation is
//! the design note's form, derived again here from its stated assumptions; no
//! paper was read for it (see "Source").
//!
//! # Coordinates: which integral starts where
//!
//! The code works in the profile coordinate `z` ([`crate::conduction`] module
//! docs, "Coordinate and sign convention"; design note section 1, "Two
//! coordinates"): `z = 0` is the electrode at the applied potential `V`,
//! `z = L` the grounded one. The cathode is at `z = L` for `V > 0` and at
//! `z = 0` for `V < 0`, so `s = L − z` or `s = z`. A defect at
//! [`ColumnDefect::z`] therefore uses:
//!
//! | bias | `ν_in` (cathode → trap) | `ν_out` (trap → anode) |
//! |---|---|---|
//! | `V > 0` | `∫` over `[z, L]` | `∫` over `[0, z]` |
//! | `V < 0` | `∫` over `[0, z]` | `∫` over `[z, L]` |
//! | `V = 0` | no cathode; the channel returns exactly `0.0` | |
//!
//! The sign of `V` is that of the potential-energy rise `Σ (u_end − u_start)`
//! across the profile, the quantity [`PotentialProfile::applied_voltage`]
//! divides by `q`.
//!
//! Because `i_trap` is symmetric in `ν_in` and `ν_out`, the orientation
//! decides which rate is reported as `ν_in` ([`TrapRates`]), not the current
//! itself. The current changes with the polarity only through the profile.
//!
//! For the M1 bridge the provisional convention of design note section 5
//! applies: lattice layer `k = 0` is the cell at the profile's `z = 0`
//! electrode and its trap sits at `z = (k + 1/2) · a0`. That bridge is not
//! built here; callers pass [`ColumnDefect`]s. A defect exactly on a layer
//! interface belongs to the layer above it ([`PotentialProfile::layer_index`]),
//! which fixes its energy (below).
//!
//! # Trap energy convention
//!
//! The design note leaves `E_t` undefined. Here the trap is given by its
//! **depth** `φ_t > 0` below the local conduction-band edge at the trap, and
//! the trap rides the band with the field:
//!
//! ```text
//! E_abs = U(z_t) − φ_t        (J, on the profile's U scale)
//! ```
//!
//! `U(z_t)` uses the interface rule of [`PotentialProfile::value`]. So
//! `U(z) − E_abs` equals `φ_t` at the trap itself, on the trap's side.
//!
//! # Limitations (from the model, not measured)
//!
//! - **No cathode supply or occupation factor.** An electron at `E_abs`
//!   exists in the cathode only when `E_abs` lies below the cathode Fermi
//!   level, and the anode must have empty states at `E_abs`; the design note
//!   form, implemented here, has neither factor. The current is therefore not
//!   zero when `E_abs` is above the cathode Fermi level, and its polarity
//!   dependence comes from the profile alone.
//! - **Elastic steps only.** No phonon-assisted (inelastic) tunnelling, and no
//!   energy relaxation in the trap (design note section 9, open question 1,
//!   answered "elastic only" in #15).
//! - Low-field channel: it saturates at the slower step and is not a
//!   high-field model. Trap charge does not feed back into the field, and the
//!   double counting with Poole–Frenkel through the same traps is the
//!   accepted error of design note section 4.
//! - The sign of the terminal current is the stack-I–V's (#18); this channel
//!   returns a non-negative magnitude.
//!
//! # Source
//!
//! The design note names none. The candidates were checked in #15 and none
//! could be read:
//!
//! - K. Takagi, N. Yasuda and A. Toriumi, "Experimental evidence of inelastic
//!   tunneling in stress-induced leakage current", IEEE Trans. Electron
//!   Devices 46, 335 (1999), doi:10.1109/16.740899; and the companion "A new
//!   I-V model for stress-induced leakage current including inelastic
//!   tunneling", IEEE Trans. Electron Devices 46, 348 (1999),
//!   doi:10.1109/16.740901. **\[unchecked\]**: bibliographic records only,
//!   no open copy.
//! - L. Larcher, "Statistical simulation of leakage currents in MOS and flash
//!   memory devices with a new multiphonon trap-assisted tunneling model",
//!   IEEE Trans. Electron Devices 50, 1246 (2003),
//!   doi:10.1109/TED.2003.813236. **\[abstract\]**: the institutional
//!   repository record carries the abstract but no file. It treats
//!   multiphonon (inelastic) TAT, which is out of scope here.
//!
//! No equation, number or table is taken from any of them. The marks are
//! those of `CONTRIBUTING.md`, "Citation marks".
//!
//! # Parameters
//!
//! `φ_t` (J), `ν0` (1/s) and `a0` (m) are caller-supplied [`Parameter`]s; no
//! value is shipped. Each has a row in `docs/data-provenance.md`; `φ_t` and
//! `ν0` are `assumed` (illustrative, not material data).
//!
//! # Numerics
//!
//! Each exponent is a sum over the profile's [`Segment`]s, each clipped to the
//! side of the trap being integrated. In a segment `U` is linear and the mass
//! constant, so `g = U − E_abs` is linear and the turning point (`g = 0`) is
//! exact. On a piece whose `g` changes by more than `1e-3` of its smaller end
//! value, or that ends at the turning point, the substitution `σ = sqrt(g)`
//! (equivalently `z = z_turn ∓ σ² / |dU/dz|`) turns `∫ sqrt(g) dz` into
//! `(Δz / |Δg|) ∫ 2σ² dσ`, which removes the square-root endpoint singularity.
//! On a nearly flat piece `sqrt(g)` is smooth and is integrated in `z`
//! directly. Both use [`GaussLegendre`] only (design note section 8), of
//! order [`DEFAULT_QUADRATURE_ORDER`] unless set; the tests show the result
//! converged against order 64.
//!
//! Rates are combined in logarithms,
//! `ln i = ln(q ν0) − max(e_in, e_out) − ln(1 + exp(−|e_in − e_out|))` with
//! `e = 2 ∫ κ dz`, so a thick oxide gives `ln i` exactly and `i` underflows to
//! `0.0`, never to `0/0` or NaN.
//!
//! No per-column cache of `∫ κ dz` is kept: with the trap riding the band,
//! `E_abs` and hence `κ` differ from trap to trap, so no integral is shared.
//!
//! The WKB integral over a linear segment is also written, privately, by the
//! direct-tunnelling channel of #14; the two are to be consolidated into one
//! helper once both are on `main`.
//!
//! # Determinism
//!
//! Pure: `&self`, no statics, no interior mutability, and the defects are
//! summed in slice order. Equal inputs give equal bits on any thread count.

use crate::conduction::{ColumnDefect, Conduction, ConductionError, PotentialProfile, Segment};
use crate::constants;
use crate::numerics::GaussLegendre;
use crate::parameter::Parameter;

/// Gauss–Legendre order used unless [`TrapAssistedTunnelling::with_quadrature_order`]
/// sets another. The `σ`-substituted integrand is a polynomial of degree 2,
/// integrated exactly by any order of at least 2; the order matters only on
/// nearly flat pieces.
pub const DEFAULT_QUADRATURE_ORDER: usize = 16;

/// Relative change of `g = U − E_abs` over a piece below which the piece is
/// integrated directly in `z` rather than in `σ = sqrt(g)`. Above it the `σ`
/// form loses at most about `2 ε / 1e-3 ≈ 4e-13` relative to cancellation;
/// below it `sqrt(g)` is analytic far beyond the piece and converges fast.
const FLAT_PIECE: f64 = 1e-3;

const ENERGY_UNIT: &str = "J";
const FREQUENCY_UNIT: &str = "1/s";
const LENGTH_UNIT: &str = "m";

/// The two tunnelling exponents of one trap and the attempt frequency.
///
/// `exponent_in` and `exponent_out` are `2 ∫ κ dz` over the cathode → trap
/// and trap → anode paths (module docs, "Coordinates"), dimensionless and
/// non-negative.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TrapRates {
    /// `2 ∫ κ dz` from the cathode to the trap.
    pub exponent_in: f64,
    /// `2 ∫ κ dz` from the trap to the anode.
    pub exponent_out: f64,
    /// `ν0`, in 1/s.
    pub attempt_frequency: f64,
}

impl TrapRates {
    /// `ν_in = ν0 exp(−exponent_in)`, in 1/s (may underflow to `0.0`).
    #[must_use]
    pub fn nu_in(&self) -> f64 {
        self.attempt_frequency * (-self.exponent_in).exp()
    }

    /// `ν_out = ν0 exp(−exponent_out)`, in 1/s (may underflow to `0.0`).
    #[must_use]
    pub fn nu_out(&self) -> f64 {
        self.attempt_frequency * (-self.exponent_out).exp()
    }

    /// `ln i_trap`, with `i_trap` in A, computed without forming either rate.
    #[must_use]
    pub fn ln_current(&self) -> f64 {
        let q = constants::ELEMENTARY_CHARGE.value();
        let hi = self.exponent_in.max(self.exponent_out);
        let gap = (self.exponent_in - self.exponent_out).abs();
        (q * self.attempt_frequency).ln() - hi - (-gap).exp().ln_1p()
    }

    /// `i_trap = q ν_in ν_out / (ν_in + ν_out)`, in A. Finite and
    /// non-negative; `0.0` when it underflows.
    #[must_use]
    pub fn current(&self) -> f64 {
        self.ln_current().exp()
    }
}

/// The elastic two-step trap-assisted tunnelling channel (module docs).
///
/// ```
/// use frenkel::conduction::silc::TrapAssistedTunnelling;
/// use frenkel::conduction::{ColumnDefect, Conduction, ConductionLayer, PotentialProfile};
/// use frenkel::constants::ELEMENTARY_CHARGE;
/// use frenkel::fields::{solve_stack_uncharged, Layer};
/// use frenkel::parameter::{Parameter, Source};
///
/// // Illustrative (assumed) values, not material data.
/// let q = ELEMENTARY_CHARGE.value();
/// let tat = TrapAssistedTunnelling::new(
///     Parameter::new(1.0 * q, "J", Source::Assumed, None),
///     Parameter::new(1e13, "1/s", Source::Assumed, None),
///     Parameter::new(1e-9, "m", Source::Assumed, None),
/// )
/// .unwrap();
/// let layer = Layer::new(4e-9, 3.9);
/// let cl = ConductionLayer::from_ev(layer, 3.0, Source::Assumed, 0.5, Source::Assumed).unwrap();
/// let sol = solve_stack_uncharged(&[layer], 1.0).unwrap();
/// let profile = PotentialProfile::new(&[cl], &sol).unwrap();
///
/// assert_eq!(tat.current_density(&profile, &[], 300.0), Ok(0.0));
/// let j = tat.current_density(&profile, &[ColumnDefect::new(2e-9)], 300.0).unwrap();
/// assert!(j > 0.0);
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct TrapAssistedTunnelling {
    trap_depth: Parameter,
    attempt_frequency: Parameter,
    cell_size: Parameter,
    rule: GaussLegendre,
}

fn check(p: Parameter, unit: &'static str, name: &'static str) -> Result<f64, ConductionError> {
    if p.unit() != unit {
        return Err(ConductionError::WrongUnit {
            expected: unit,
            found: p.unit(),
        });
    }
    let v = p.value();
    if v > 0.0 {
        Ok(v)
    } else {
        Err(ConductionError::InvalidParameter { name, value: v })
    }
}

impl TrapAssistedTunnelling {
    /// The channel for traps of depth `trap_depth` (`φ_t`, unit `"J"`) below
    /// the local band edge, attempt frequency `attempt_frequency` (`ν0`, unit
    /// `"1/s"`) and M1 cell size `cell_size` (`a0`, unit `"m"`), with
    /// quadrature order [`DEFAULT_QUADRATURE_ORDER`].
    ///
    /// # Errors
    ///
    /// [`ConductionError::WrongUnit`] for a wrong unit label and
    /// [`ConductionError::InvalidParameter`] for a value that is not strictly
    /// positive.
    pub fn new(
        trap_depth: Parameter,
        attempt_frequency: Parameter,
        cell_size: Parameter,
    ) -> Result<Self, ConductionError> {
        check(trap_depth, ENERGY_UNIT, "trap_depth")?;
        check(attempt_frequency, FREQUENCY_UNIT, "attempt_frequency")?;
        check(cell_size, LENGTH_UNIT, "cell_size")?;
        let rule = GaussLegendre::new(DEFAULT_QUADRATURE_ORDER)
            .expect("the default Gauss-Legendre order builds");
        Ok(Self {
            trap_depth,
            attempt_frequency,
            cell_size,
            rule,
        })
    }

    /// The same channel with a Gauss–Legendre rule of order `order`.
    ///
    /// # Errors
    ///
    /// [`ConductionError::InvalidParameter`] (name `"quadrature_order"`) for
    /// an order below 2 or one the rule cannot build.
    pub fn with_quadrature_order(self, order: usize) -> Result<Self, ConductionError> {
        #[allow(clippy::cast_precision_loss)]
        let bad = ConductionError::InvalidParameter {
            name: "quadrature_order",
            value: order as f64,
        };
        if order < 2 {
            return Err(bad);
        }
        let rule = GaussLegendre::new(order).map_err(|_| bad)?;
        Ok(Self { rule, ..self })
    }

    /// The trap depth `φ_t` below the local band edge, in J.
    #[must_use]
    pub const fn trap_depth(&self) -> Parameter {
        self.trap_depth
    }

    /// The attempt frequency `ν0`, in 1/s.
    #[must_use]
    pub const fn attempt_frequency(&self) -> Parameter {
        self.attempt_frequency
    }

    /// The cell size `a0`, in m.
    #[must_use]
    pub const fn cell_size(&self) -> Parameter {
        self.cell_size
    }

    /// The Gauss–Legendre order in use.
    #[must_use]
    pub fn quadrature_order(&self) -> usize {
        self.rule.order()
    }

    /// The trap energy `E_abs = U(z) − φ_t` on the profile's `U` scale, in J,
    /// for a trap at profile position `z`.
    ///
    /// # Errors
    ///
    /// [`ConductionError::OutsideStack`] when `z` is outside `[0, L]`.
    pub fn trap_energy(&self, profile: &PotentialProfile, z: f64) -> Result<f64, ConductionError> {
        Ok(profile.value(z)? - self.trap_depth.value())
    }

    /// `2 ∫ κ dz` over `[lo, hi]` (profile coordinate, `lo ≤ hi`) at energy
    /// `energy` (J), summed over the segments.
    ///
    /// `lo` and `hi` are not range-checked; the integral covers only the part
    /// inside the stack.
    #[must_use]
    pub fn wkb_exponent(&self, profile: &PotentialProfile, energy: f64, lo: f64, hi: f64) -> f64 {
        let hbar = constants::HBAR.value();
        let sum: f64 = profile
            .segments()
            .iter()
            .map(|s| {
                let a = lo.max(s.z_start);
                let b = hi.min(s.z_end);
                if b > a {
                    (2.0 * s.effective_mass).sqrt() / hbar
                        * sqrt_g_integral(s, energy, a, b, &self.rule)
                } else {
                    0.0
                }
            })
            .sum();
        2.0 * sum
    }

    /// The exponents of a trap at profile position `z`, oriented from the
    /// cathode (module docs, "Coordinates"), or `None` when `V = 0` and no
    /// electrode injects.
    ///
    /// # Errors
    ///
    /// [`ConductionError::OutsideStack`] when `z` is outside `[0, L]`.
    pub fn trap_rates(
        &self,
        profile: &PotentialProfile,
        z: f64,
    ) -> Result<Option<TrapRates>, ConductionError> {
        let e = self.trap_energy(profile, z)?;
        let Some(cathode_at_far_end) = cathode_at_far_end(profile) else {
            return Ok(None);
        };
        let low_side = self.wkb_exponent(profile, e, 0.0, z);
        let high_side = self.wkb_exponent(profile, e, z, profile.thickness());
        let (exponent_in, exponent_out) = if cathode_at_far_end {
            (high_side, low_side)
        } else {
            (low_side, high_side)
        };
        Ok(Some(TrapRates {
            exponent_in,
            exponent_out,
            attempt_frequency: self.attempt_frequency.value(),
        }))
    }

    /// `i_trap` of one trap at profile position `z`, in A; `0.0` for `V = 0`.
    ///
    /// # Errors
    ///
    /// [`ConductionError::OutsideStack`] when `z` is outside `[0, L]`.
    pub fn trap_current(&self, profile: &PotentialProfile, z: f64) -> Result<f64, ConductionError> {
        Ok(self.trap_rates(profile, z)?.map_or(0.0, |r| r.current()))
    }
}

impl Conduction for TrapAssistedTunnelling {
    /// `J_col = Σ i_trap / a0²` over `defects`, in slice order. Exactly `0.0`
    /// for no defects or `V = 0`. The temperature is not used (elastic
    /// tunnelling, no supply factor).
    fn current_density_checked(
        &self,
        profile: &PotentialProfile,
        defects: &[ColumnDefect],
        _temperature: f64,
    ) -> Result<f64, ConductionError> {
        if defects.is_empty() || cathode_at_far_end(profile).is_none() {
            return Ok(0.0);
        }
        let mut sum = 0.0;
        for d in defects {
            sum += self.trap_current(profile, d.z)?;
        }
        let a0 = self.cell_size.value();
        Ok(sum / (a0 * a0))
    }
}

/// `Some(true)` when the cathode is the electrode at `z = L` (`V > 0`),
/// `Some(false)` when it is at `z = 0` (`V < 0`), `None` for `V = 0`.
///
/// A minimal private equivalent of the injection helper of #14 (same rule:
/// the sign of the potential-energy rise across the profile); to be merged
/// with it once both are on `main`.
fn cathode_at_far_end(profile: &PotentialProfile) -> Option<bool> {
    let rise: f64 = profile.segments().iter().map(|s| s.u_end - s.u_start).sum();
    if rise > 0.0 {
        Some(true)
    } else if rise < 0.0 {
        Some(false)
    } else {
        None
    }
}

/// `∫_a^b sqrt(max(U(z) − energy, 0)) dz` on one segment, `a < b` inside it,
/// in J^(1/2) m. See the module docs, "Numerics".
fn sqrt_g_integral(seg: &Segment, energy: f64, a: f64, b: f64, rule: &GaussLegendre) -> f64 {
    let ga = seg.value(a) - energy;
    let gb = seg.value(b) - energy;
    if ga <= 0.0 && gb <= 0.0 {
        return 0.0;
    }
    let len = b - a;
    let dg = gb - ga;
    let lo = ga.min(gb);
    if lo > 0.0 && dg.abs() <= FLAT_PIECE * lo {
        // Nearly flat and positive: smooth, integrate in z.
        return rule.integrate(|t| (ga + dg * t).max(0.0).sqrt(), 0.0, 1.0) * len;
    }
    // sigma = sqrt(g): dz = (len / dg) 2 sigma dsigma, and sqrt(g) dz =
    // (len / |dg|) 2 sigma^2 dsigma over [sqrt(max(lo, 0)), sqrt(hi)]. A
    // clipped end (g < 0) starts at the exact turning point, sigma = 0.
    let s_lo = lo.max(0.0).sqrt();
    let s_hi = ga.max(gb).sqrt();
    rule.integrate(|s| 2.0 * s * s, s_lo, s_hi) * (len / dg.abs())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::conduction::ConductionLayer;
    use crate::fields::{solve_stack_uncharged, Layer};
    use crate::parameter::Source;

    const Q: f64 = constants::ELEMENTARY_CHARGE.value();

    fn profile(v: f64) -> PotentialProfile {
        // Illustrative (assumed) values, not material data.
        let layer = Layer::new(4e-9, 3.9);
        let cl =
            ConductionLayer::from_ev(layer, 3.0, Source::Assumed, 0.5, Source::Assumed).unwrap();
        let sol = solve_stack_uncharged(&[layer], v).unwrap();
        PotentialProfile::new(&[cl], &sol).unwrap()
    }

    fn seg(u_start: f64, u_end: f64) -> Segment {
        Segment {
            layer: 0,
            z_start: 0.0,
            z_end: 2.0,
            u_start,
            u_end,
            effective_mass: 1.0,
        }
    }

    #[test]
    fn piece_integral_closed_forms() {
        let r = GaussLegendre::new(4).unwrap();
        // integral of sqrt(2 - z) over [0, 2] = (2/3) 2^{3/2}: ends at a turning point.
        let got = sqrt_g_integral(&seg(2.0, 0.0), 0.0, 0.0, 2.0, &r);
        let want = 2.0 / 3.0 * 2f64.powf(1.5);
        assert!((got - want).abs() <= 1e-14 * want, "{got} vs {want}");
        // Crossing: g from -1 to 1, positive part over [1, 2]: integral of sqrt(z - 1) = 2/3.
        let got = sqrt_g_integral(&seg(-1.0, 1.0), 0.0, 0.0, 2.0, &r);
        assert!((got - 2.0 / 3.0).abs() <= 1e-14, "{got}");
        // Entirely below the energy: zero.
        assert_eq!(sqrt_g_integral(&seg(1.0, 2.0), 5.0, 0.0, 2.0, &r), 0.0);
        // Flat: sqrt(g) * length (the rule's weights sum to 2 to rounding).
        let flat = sqrt_g_integral(&seg(4.0, 4.0), 0.0, 0.0, 2.0, &r);
        assert!((flat - 4.0).abs() <= 1e-14, "{flat}");
    }

    #[test]
    fn orientation_follows_the_sign_of_v() {
        assert_eq!(cathode_at_far_end(&profile(1.0)), Some(true));
        assert_eq!(cathode_at_far_end(&profile(-1.0)), Some(false));
        assert_eq!(cathode_at_far_end(&profile(0.0)), None);
    }

    #[test]
    fn current_never_exceeds_the_slower_step() {
        for (a, b) in [(0.0, 0.0), (1.0, 50.0), (700.0, 2.0), (300.0, 300.0 + 1e-9)] {
            let r = TrapRates {
                exponent_in: a,
                exponent_out: b,
                attempt_frequency: 1e13,
            };
            let ratio = r.current() / (Q * r.nu_in().min(r.nu_out()));
            assert!((0.5 - 1e-12..=1.0 + 1e-12).contains(&ratio), "{ratio}");
        }
    }
}

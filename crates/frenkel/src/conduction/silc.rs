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
//! i_trap = q · ν_in · ν_out / (ν_in + ν_out) · (f_c − f_a)    A
//! f_c    = f(E_abs − E_F,c),   f_a = f(E_abs − E_F,a),   E_F,a = E_F,c − q|V|
//! f(x)   = 1 / (1 + exp(x / k_B T))
//! J_col  = Σ_defects i_trap / a0²                  A/m^2
//! κ(z)   = sqrt( 2 m(z) (U(z) − E_abs) ) / ħ   where U(z) > E_abs, else 0
//! ```
//!
//! `ν0` is an attempt frequency (1/s), `m(z)` the layer's tunnelling
//! effective mass, `U(z)` the [`PotentialProfile`], `a0` the M1 cell size,
//! `q` the elementary charge, `k_B` Boltzmann's constant and `T` the
//! temperature passed to [`Conduction::current_density`]. Where
//! `E_abs ≥ U(z)` the electron is above the barrier and that stretch carries
//! no tunnelling penalty (`κ = 0`).
//!
//! The `i_trap` form is the steady state of a single-level, single-occupancy
//! trap at `E_abs` exchanging electrons with both electrodes (design note
//! section 2.4, "Net current", #131). With trap occupation `f_t`,
//!
//! ```text
//! df_t/dt = ν_in [f_c (1 − f_t) − (1 − f_c) f_t] − ν_out [f_t (1 − f_a) − f_a (1 − f_t)]
//!         = ν_in (f_c − f_t) − ν_out (f_t − f_a)
//! steady:   f_t = (ν_in f_c + ν_out f_a) / (ν_in + ν_out)
//! i_trap  = q ν_out (f_t − f_a) = q ν_in ν_out (f_c − f_a) / (ν_in + ν_out)
//! ```
//!
//! Each bracket is the in-flow minus the out-flow of one electrode: an
//! electrode fills the trap from its occupied states (`f`) and empties it
//! into its empty ones (`1 − f`), at the same tunnelling rate both ways
//! (elastic steps, so detailed balance needs no extra factor). The current is
//! the supply-limited factor `q ν_in ν_out / (ν_in + ν_out)` ([`TrapRates`])
//! times the occupation difference `f_c − f_a` ([`occupation_difference`]),
//! so it is limited by the slower step and never exceeds
//! `q · min(ν_in, ν_out)`. The `κ` integral is the WKB exponent of design
//! note section 2.2. **\[re-derived\]**: the two-rate form had no readable
//! source in #15 and is the design note's form, derived again here from its
//! stated assumptions. The net form with the occupation factor was checked
//! against Campera et al.'s Eq. 8 **\[read\]** (see "Source").
//!
//! Consequences of the occupation factor:
//!
//! - **`i_trap = 0` at `V = 0` and is continuous there.** `f_c = f_a` at zero
//!   bias, and `f_c − f_a ≈ (q|V| / k_B T) f (1 − f)` for small `|V|`, so the
//!   current is linear in `V` through the origin.
//! - **Only traps near the bias window conduct.** At `k_B T → 0` the factor
//!   is 1 for `E_F,c − q|V| < E_abs < E_F,c` and 0 outside. A trap with
//!   `E_abs` above `E_F,c` carries a current smaller by about
//!   `exp(−(E_abs − E_F,c) / k_B T)` (the cathode has almost no electrons
//!   there); a trap below `E_F,a` finds the anode full.
//! - **The old form is a limit.** For a full cathode and an empty anode at
//!   `E_abs` (`f_c → 1`, `f_a → 0`) the current is
//!   [`TrapRates::current`], the supply-limited form of #15.
//!
//! # Electrode Fermi levels
//!
//! No new parameter is needed for `E_F,c` and `E_F,a`: the profile's `U`
//! scale is already referenced to them ([`crate::conduction`] module docs,
//! "Coordinate and sign convention"). `U = 0` is the Fermi level of the
//! electrode at `z = L`, and the electrode at `z = 0` sits at `−qV`. So
//! `E_F,c = 0` and `E_F,a = −qV` for `V > 0`, and `E_F,c = q|V|`,
//! `E_F,a = 0` for `V < 0`; in both cases `E_F,a = E_F,c − q|V|`. These come
//! from the shared `Cathode` helper, the same one direct tunnelling uses for
//! its supply function. The layer offsets that place `U` relative to the
//! Fermi level are the [`super::ConductionLayer`] barriers, which already
//! carry their own provenance rows.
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
//! | `V = 0` | no cathode; the channel returns exactly `0.0` (`f_c = f_a`) | |
//!
//! The sign of `V` is that of the potential-energy rise `Σ (u_end − u_start)`
//! across the profile, the quantity [`PotentialProfile::applied_voltage`]
//! divides by `q`.
//!
//! Because the supply-limited factor is symmetric in `ν_in` and `ν_out`, the
//! orientation decides which rate is reported as `ν_in` ([`TrapRates`]), not
//! that factor. The orientation does set the occupation factor, through which
//! electrode is the cathode (`E_F,c`); on a mirrored stack at `−V` it is the
//! same factor.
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
//! - **Occupation factor, not a full supply integral.** The electrodes enter
//!   only through their Fermi functions at the single energy `E_abs`
//!   (#131). Their density of states and any band-bottom cut-off are folded
//!   into `ν0`, which is a constant, so a trap below the cathode's band
//!   bottom is not excluded. The factor makes the current zero at `V = 0`,
//!   continuous through it, and exponentially small for traps above the
//!   cathode Fermi level.
//! - **Not monotone in `|V|`; the dip moves, it does not vanish.** With the
//!   trap riding the band, `E_abs − E_F,c` falls as `|V|` rises, so while a
//!   trap is above `E_F,c` its `f_c` grows roughly as
//!   `exp(q |V| (L − s_t) / (L k_B T))` on a single layer. That growth
//!   outruns the fall of `ν_in` as the cathode-to-trap barrier grows, so the
//!   low-bias fall of the #15 form is gone and the current rises from zero.
//!   Once `E_abs` drops below `E_F,c` the factor saturates at 1 and the #15
//!   fall with `|V|` returns for that trap. Measured on the example of #131
//!   (3 nm, 3 eV, 0.5 m0, 1 eV traps in the three 1 nm layers, 300 K) in
//!   `tests/conduction_silc.rs`: the summed current rises from 0 to
//!   1.2e-17 A at 2.5 V, falls to 2.5e-18 A at 3.2 V, then rises. The fall
//!   is the cathode step, not the occupation factor. Measured for a trap
//!   1 eV deep at mid-thickness of a uniform 8 nm, 2.5 eV, 0.3 m0 stack
//!   (300 K, test `silc_fall_from_3_v_to_4_v_is_the_cathode_step_not_the_occupation_factor`):
//!   from 3 V (`E_abs = E_F,c`) to 4 V the current falls from 1.29e-19 A to
//!   3.70e-20 A while `f_c − f_a` rises from 0.50 to 1.00, because
//!   `exponent_in` rises from 29.46 to 31.40 and `ν_in` falls from 1.6 to
//!   0.23 /s (`ν_out` is 4.6e8 to 5.6e9 /s, so `ν_in` limits at both). With
//!   2.5 eV traps, which conduct, the dip shows in the stack current too
//!   ([`super::stack`], "Continuity and monotonicity of the channels"). The
//!   dip is a property of the model and is documented, not removed.
//! - **Traps far above `E_F,c` contribute almost nothing.** On that example
//!   the channel (15 pre-breakdown defects, seed 9) is at least three orders
//!   of magnitude below the direct-tunnelling and Poole–Frenkel background
//!   of `tests/conduction_stack.rs` at every bias up to 4 V, where the #15
//!   form exceeded that background over the same range. Whether a
//!   stack shows SILC now depends on where its traps sit relative to the
//!   electrode Fermi levels (`φ_t` against the barrier height).
//! - **Elastic steps only.** No phonon-assisted (inelastic) tunnelling, and no
//!   energy relaxation in the trap (design note section 9, open question 1,
//!   answered "elastic only" in #15). An inelastic step would let a trap
//!   above `E_F,c` be fed from lower energies; that is out of scope.
//! - **Single spinless level, no Coulomb blockade.** The trap holds zero or
//!   one electron and has no spin degeneracy. A spin-degenerate level changes
//!   the magnitude by a factor between 1 and 2 ("Source"); that is not
//!   absorbed into `ν0` exactly.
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
//! The net-current form with the occupation factor (#131) was checked
//! against:
//!
//! - A. Campera, G. Iannaccone and F. Crupi, "Modelling of tunnelling
//!   currents in Hf-based gate stacks as a function of temperature and
//!   extraction of material parameters", arXiv:cond-mat/0609403 (2006),
//!   doi:10.1109/TED.2006.887202. **\[read\]** (the arXiv preprint, section
//!   on the TAT model, Eqs. 6–8). Per electrode `i` the trap has a
//!   generation rate `g_i = 2 ∫ ν ρ f dβ` and a recombination rate
//!   `r_i = ∫ ν ρ (1 − f) dβ`, and the current is
//!   `J = q (g_1 r_2 − g_2 r_1) / (g_1 + g_2 + r_1 + r_2)` (their Eq. 8,
//!   which they attribute to Iannaccone, Crupi, Neri and Lombardo, IEEE
//!   Trans. Electron Devices 50, 1363 (2003); that paper **\[unchecked\]**).
//!
//! For one elastic energy (a simplification: their model is inelastic, a
//! Lorentzian of width Γ integrated over electrode states, Eqs. 2–5, and
//! the single-energy form is its Γ → 0 specialisation of Eqs. 6–8) and
//! **without** their spin factor 2 in `g`
//! (`g_i = ν_i f_i`, `r_i = ν_i (1 − f_i)`), their Eq. 8 is exactly the
//! `i_trap` above: the denominator is `ν_in + ν_out` and the numerator
//! `ν_in ν_out (f_c − f_a)`. That is the form re-derived here **\[re-derived\]**,
//! for a single spinless level. **With** the factor 2 (a spin-degenerate
//! level that holds one electron) it becomes
//! `2 q ν_in ν_out (f_c − f_a) / (ν_in (1 + f_c) + ν_out (1 + f_a))`. The two
//! agree on everything #131 needs (zero at `V = 0`, continuity, the bias
//! window) but differ by a factor between 1 and 2 in magnitude; the full
//! cathode / empty anode limit is `2 ν_in ν_out / (2 ν_in + ν_out)` against
//! `ν_in ν_out / (ν_in + ν_out)`. The spin factor is not folded into `ν0`
//! exactly, because it makes the denominator depend on the occupations.
//! This module keeps the spinless form of the design note; `ν0` is an
//! `assumed` parameter, so the difference is inside its uncertainty. No
//! number is taken from the paper. The Fermi–Dirac function is
//! **\[textbook\]**.
//!
//! # Parameters
//!
//! `φ_t` (J), `ν0` (1/s) and `a0` (m) are caller-supplied [`Parameter`]s; no
//! value is shipped. Each has a row in `docs/data-provenance.md`; `φ_t` and
//! `ν0` are `assumed` (illustrative, not material data). The occupation
//! factor adds no parameter: the electrode Fermi levels come from the profile
//! ("Electrode Fermi levels") and `T` from the [`Conduction`] call; `k_B` is
//! the CODATA constant of [`crate::constants`].
//!
//! # Numerics
//!
//! Each exponent is a sum over the profile's [`Segment`](super::Segment)s,
//! each clipped to the side of the trap being integrated. The per-segment integral is the one
//! shared with the direct-tunnelling channel (crate-private
//! `conduction::wkb`, #122): `g = U − E_abs` is linear in a segment, the
//! piece is cut at its exact turning point, and the substitution
//! `σ = sqrt(g)` turns `∫ sqrt(g) dz` into a polynomial in `σ`, written so
//! that it does not cancel on a nearly flat piece. It uses [`GaussLegendre`]
//! only (design note section 8), of order [`DEFAULT_QUADRATURE_ORDER`] unless
//! set, and is exact up to rounding for any order of at least 2; the tests
//! show the result converged against order 64.
//!
//! Rates are combined in logarithms,
//! `ln i = ln(q ν0) − max(e_in, e_out) − ln(1 + exp(−|e_in − e_out|))` with
//! `e = 2 ∫ κ dz`, so a thick oxide gives `ln i` exactly and `i` underflows to
//! `0.0`, never to `0/0` or NaN.
//!
//! The occupation factor is also taken in logarithms, without subtracting two
//! nearly equal Fermi functions. With `x_c = (E_abs − E_F,c) / k_B T`,
//! `Δ = q|V| / k_B T` and `x_a = x_c + Δ`,
//!
//! ```text
//! f_c − f_a     = expm1(Δ) · e^{x_c} / ((1 + e^{x_c}) (1 + e^{x_a}))
//! ln(f_c − f_a) = ln expm1(Δ) − sp(−x_c) − sp(x_a),   sp(y) = ln(1 + e^y)
//! ```
//!
//! with `sp(y) = max(y, 0) + ln_1p(e^{−|y|})` and
//! `ln expm1(Δ) = Δ + ln_1p(−e^{−Δ})` for `Δ > ln 2`. So the factor keeps its
//! relative precision at `|V| = 1e-9 V` (`Δ ≈ 4e-8` at 300 K), and a trap far
//! above the cathode Fermi level gives a finite `ln i` and a current that
//! underflows to `0.0`.
//!
//! No per-column cache of `∫ κ dz` is kept: with the trap riding the band,
//! `E_abs` and hence `κ` differ from trap to trap, so no integral is shared.
//!
//! The injecting electrode is found by the shared `Cathode` helper of the
//! direct-tunnelling channel (#14).
//!
//! # Determinism
//!
//! Pure: `&self`, no statics, no interior mutability, and the defects are
//! summed in slice order. Equal inputs give equal bits on any thread count.

use crate::conduction::injection::Cathode;
use crate::conduction::wkb;
use crate::conduction::{
    check_temperature, positive_parameter, softplus, ColumnDefect, Conduction, ConductionError,
    PotentialProfile,
};
use crate::constants;
use crate::numerics::GaussLegendre;
use crate::parameter::{unit, Parameter};

/// Gauss–Legendre order used unless [`TrapAssistedTunnelling::with_quadrature_order`]
/// sets another. The `σ`-substituted integrand is a polynomial of degree 2,
/// integrated exactly by any order of at least 2.
pub const DEFAULT_QUADRATURE_ORDER: usize = 16;

/// The two tunnelling exponents of one trap and the attempt frequency.
///
/// `exponent_in` and `exponent_out` are `2 ∫ κ dz` over the cathode → trap
/// and trap → anode paths (module docs, "Coordinates"), dimensionless and
/// non-negative.
///
/// [`TrapRates::current`] is the **supply-limited** factor
/// `q ν_in ν_out / (ν_in + ν_out)`: the net trap current for a full cathode
/// and an empty anode at the trap energy. The net current at a temperature
/// multiplies it by [`occupation_difference`]
/// ([`TrapAssistedTunnelling::trap_current`]).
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

    /// `ln` of the supply-limited current [`TrapRates::current`], in ln(A),
    /// computed without forming either rate.
    #[must_use]
    pub fn ln_current(&self) -> f64 {
        let q = constants::ELEMENTARY_CHARGE.value();
        let hi = self.exponent_in.max(self.exponent_out);
        let gap = (self.exponent_in - self.exponent_out).abs();
        (q * self.attempt_frequency).ln() - hi - (-gap).exp().ln_1p()
    }

    /// The supply-limited current `q ν_in ν_out / (ν_in + ν_out)`, in A: the
    /// net current for `f_c = 1`, `f_a = 0` (module docs, "Equation"). Finite
    /// and non-negative; `0.0` when it underflows.
    #[must_use]
    pub fn current(&self) -> f64 {
        self.ln_current().exp()
    }
}

/// `ln(e^d − 1)` for `d > 0`.
fn ln_expm1(d: f64) -> f64 {
    if d > std::f64::consts::LN_2 {
        d + (-(-d).exp()).ln_1p()
    } else {
        d.exp_m1().ln()
    }
}

/// `ln(f_c − f_a)`, the log of the electrode occupation difference at the
/// trap energy (module docs, "Equation" and "Numerics").
///
/// `x_c = (E_abs − E_F,c) / k_B T` is the trap energy above the cathode Fermi
/// level and `delta = q|V| / k_B T > 0` the drop of the anode level below it,
/// both in units of `k_B T`. Finite for finite `x_c` and `delta > 0`; `−∞`
/// for `delta = 0` (no bias, no net current), and NaN for a negative or NaN
/// `delta`.
#[must_use]
pub fn ln_occupation_difference(x_c: f64, delta: f64) -> f64 {
    if delta == 0.0 {
        return f64::NEG_INFINITY;
    }
    if delta.is_nan() || delta < 0.0 {
        return f64::NAN;
    }
    ln_expm1(delta) - softplus(-x_c) - softplus(x_c + delta)
}

/// `f_c − f_a = f(x_c) − f(x_c + delta)`, `f(x) = 1 / (1 + e^x)`, in `[0, 1)`
/// ([`ln_occupation_difference`]). `0.0` where it underflows.
#[must_use]
pub fn occupation_difference(x_c: f64, delta: f64) -> f64 {
    ln_occupation_difference(x_c, delta).exp()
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
        positive_parameter(trap_depth, unit::ENERGY, "trap_depth")?;
        positive_parameter(attempt_frequency, unit::FREQUENCY, "attempt_frequency")?;
        positive_parameter(cell_size, unit::LENGTH, "cell_size")?;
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
        wkb::wkb_exponent(profile, energy, lo, hi, &self.rule)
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
        let Some(cathode) = Cathode::of(profile) else {
            return Ok(None);
        };
        let low_side = self.wkb_exponent(profile, e, 0.0, z);
        let high_side = self.wkb_exponent(profile, e, z, profile.thickness());
        let (exponent_in, exponent_out) = if cathode.at_far_end {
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

    /// `ln(f_c − f_a)` of a trap at profile position `z` at `temperature`
    /// (K), or `None` when `V = 0` (module docs, "Electrode Fermi levels").
    ///
    /// # Errors
    ///
    /// [`ConductionError::OutsideStack`] when `z` is outside `[0, L]` and
    /// [`ConductionError::InvalidTemperature`] for a temperature that is not
    /// finite and positive.
    pub fn ln_occupation(
        &self,
        profile: &PotentialProfile,
        z: f64,
        temperature: f64,
    ) -> Result<Option<f64>, ConductionError> {
        let t = check_temperature(temperature)?;
        let e = self.trap_energy(profile, z)?;
        let Some(cathode) = Cathode::of(profile) else {
            return Ok(None);
        };
        let kt = constants::BOLTZMANN.value() * t;
        Ok(Some(ln_occupation_difference(
            (e - cathode.fermi_level) / kt,
            cathode.bias_energy / kt,
        )))
    }

    /// The net current `i_trap` of one trap at profile position `z` and
    /// `temperature` (K), in A: the supply-limited [`TrapRates::current`]
    /// times `f_c − f_a`. Exactly `0.0` for `V = 0`; `0.0` where it
    /// underflows, never NaN.
    ///
    /// # Errors
    ///
    /// [`ConductionError::OutsideStack`] when `z` is outside `[0, L]` and
    /// [`ConductionError::InvalidTemperature`] for a temperature that is not
    /// finite and positive.
    pub fn trap_current(
        &self,
        profile: &PotentialProfile,
        z: f64,
        temperature: f64,
    ) -> Result<f64, ConductionError> {
        let Some(ln_occ) = self.ln_occupation(profile, z, temperature)? else {
            return Ok(0.0);
        };
        let Some(rates) = self.trap_rates(profile, z)? else {
            return Ok(0.0);
        };
        Ok((rates.ln_current() + ln_occ).exp())
    }
}

impl Conduction for TrapAssistedTunnelling {
    /// `J_col = Σ i_trap / a0²` over `defects`, in slice order, with the net
    /// `i_trap` of [`TrapAssistedTunnelling::trap_current`] at `temperature`.
    /// Exactly `0.0` for no defects or `V = 0`.
    fn current_density_checked(
        &self,
        profile: &PotentialProfile,
        defects: &[ColumnDefect],
        temperature: f64,
    ) -> Result<f64, ConductionError> {
        if defects.is_empty() || Cathode::of(profile).is_none() {
            return Ok(0.0);
        }
        let mut sum = 0.0;
        for d in defects {
            sum += self.trap_current(profile, d.z, temperature)?;
        }
        let a0 = self.cell_size.value();
        Ok(sum / (a0 * a0))
    }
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

    #[test]
    fn orientation_follows_the_sign_of_v() {
        assert_eq!(Cathode::of(&profile(1.0)).map(|c| c.at_far_end), Some(true));
        assert_eq!(
            Cathode::of(&profile(-1.0)).map(|c| c.at_far_end),
            Some(false)
        );
        assert!(Cathode::of(&profile(0.0)).is_none());
    }

    #[test]
    fn occupation_difference_matches_the_fermi_functions() {
        let f = |x: f64| 1.0 / (1.0 + x.exp());
        // Moderate arguments, where the direct difference is accurate.
        for x_c in [-5.0, -1.0, 0.0, 0.7, 3.0, 20.0] {
            for delta in [0.5, 1.0, 4.0, 30.0] {
                let direct = f(x_c) - f(x_c + delta);
                let got = occupation_difference(x_c, delta);
                // The direct difference itself cancels to ~1e-13 at x_c = -5.
                assert!((got - direct).abs() <= 1e-12 * direct, "{x_c}, {delta}");
            }
        }
        // Small bias: f_c - f_a -> delta f (1 - f).
        for x_c in [-3.0, 0.0, 2.0] {
            let delta = 1e-9;
            let want = delta * f(x_c) * (1.0 - f(x_c));
            let got = occupation_difference(x_c, delta);
            assert!((got - want).abs() <= 1e-8 * want, "{x_c}");
        }
        // Limits: full cathode and empty anode; trap far above both levels.
        assert_eq!(occupation_difference(-800.0, 1600.0), 1.0);
        let far = ln_occupation_difference(2000.0, 40.0);
        assert!(far.is_finite() && (far + 2000.0).abs() < 1e-9, "{far}");
        assert_eq!(occupation_difference(2000.0, 40.0), 0.0);
        assert_eq!(ln_occupation_difference(1.0, 0.0), f64::NEG_INFINITY);
        assert_eq!(occupation_difference(1.0, 0.0), 0.0);
        assert!(ln_occupation_difference(1.0, -1.0).is_nan());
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

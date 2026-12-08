//! Real-time 60 fps "Pinch the Gate" oxide survival game (`MODE 01 // OXIDE HERO`).
//!
//! An approaching seeded voltage waveform `V(t)` drives a planar or bilayer MOS
//! gate dielectric whose physical thickness `t_ox` (`1.0 ..= 8.0 nm`) the player
//! pinches and spreads in real time. Each physics substep calls:
//!
//! - [`frenkel::fields::solve_stack_uncharged`] for layer fields `E_i` and `C_ox`,
//! - [`frenkel::kinetics::thermochemical_e::ThermochemicalE`] for field-accelerated
//!   trap nucleation rates,
//! - [`frenkel::conduction::direct_tunnelling::DirectTunnelling`] for WKB leakage,
//! - [`frenkel::percolation::Detector`] on the active `10 x 6 x k_z(t_ox)` 3-D
//!   voxel lattice (`a0 = 0.5 nm`) for spanning cluster detection and exact BFS
//!   [`Detector::breakdown_path`],
//! - [`frenkel::conduction::qpc::QuantumPointContact`] and
//!   [`frenkel::thermal::LumpedSpot`] for the post-breakdown filament current and
//!   peak Joule spot temperature `T_spot` when the oxide zaps.

use std::f64::consts::PI;

use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::Parameter;
use frenkel::percolation::Detector;
use frenkel::rng::{open_unit_uniform, stream, uniform};
use serde::Serialize;
use wasm_bindgen::prelude::*;

use crate::dielectrics::{evaluate_filament_zap, evaluate_stack, DielectricId, FilamentZapSummary};

/// Lateral X cells of the 3-D oxide slab (`8 x 8 = 64` columns).
pub const GRID_NX: u32 = 8;
/// Lateral Y cells of the 3-D oxide slab (`8 x 8 = 64` columns).
pub const GRID_NY: u32 = 8;
/// Maximum vertical Z cells (`8.0 nm` at `a0 = 0.5 nm`).
pub const MAX_NZ: u32 = 16;
/// Minimum vertical Z cells (`1.0 nm` at `a0 = 0.5 nm`).
pub const MIN_NZ: u32 = 2;
/// Voxel cell edge `a0` in nm (`0.5 nm` defect tunneling hop radius).
pub const CELL_A0_NM: f64 = 0.5;
/// Minimum controllable physical oxide thickness (nm).
pub const MIN_T_OX_NM: f64 = 1.0;
/// Maximum controllable physical oxide thickness (nm).
pub const MAX_T_OX_NM: f64 = 8.0;
/// Duration (s) of each dielectric stage before advancing to the next material.
pub const STAGE_DURATION_S: f64 = 18.0;
/// Operating substrate temperature (K) during the game.
const GAME_TEMPERATURE_K: f64 = 330.0;
/// Per-cell trap nucleation rate (`1/s`) at `E = E_crit` on the interactive timescale.
const GAME_LAMBDA_REF_PER_S: f64 = 0.24;
/// Parasitic gate/bitline capacitance (`25 fF`) discharged through the filament on zap.
const GAME_C_PAR_F: f64 = 25.0e-15;
/// Maximum physics substep duration (s) so rapid spikes are resolved cleanly.
const MAX_SUBSTEP_S: f64 = 1.0 / 120.0;

/// Domain-separated RNG salt for the approaching voltage waveform.
const WAVEFORM_SEED_SALT: u64 = 0x5741_5645_3241_4D01;
/// Domain-separated RNG salt for stochastic 3-D trap nucleation.
const TRAP_SEED_SALT: u64 = 0x5452_4150_3241_4D02;

/// One nucleated oxide defect stored in fractional vertical coordinates `zeta in [0, 1)`
/// so traps ride physically between the top gate (`zeta = 0`) and bottom Si channel (`zeta = 1`)
/// as `t_ox` is pinched and spread.
#[derive(Debug, Clone, Copy)]
struct StoredDefect {
    x: u8,
    y: u8,
    /// Normalized depth across the dielectric `[0.0, 1.0)`: `0` = top gate, `1` = bottom Si.
    zeta: f64,
    /// Elapsed game time (s) when this trap nucleated.
    born_s: f64,
    /// Layer index (`0` = top/bulk, `1` = interfacial layer in bilayer mode).
    layer: u8,
}

/// Serializable defect voxel sent to the canvas renderer.
#[derive(Debug, Clone, Copy, Serialize)]
pub struct DefectView {
    /// Lateral X coordinate (`0..GRID_NX`).
    pub x: u8,
    /// Lateral Y coordinate (`0..GRID_NY`).
    pub y: u8,
    /// Active quantized Z cell (`0..active_nz`).
    pub z: u8,
    /// Continuous fractional depth `[0, 1)` across the gap.
    pub zeta: f64,
    /// Age since nucleation (s), used for crisp neon ignition flash.
    pub age_s: f64,
    /// Layer tag (`0` = primary/high-k, `1` = interfacial SiO2).
    pub layer: u8,
}

/// Serializable frame state returned by [`OxideGameSession::step`] and [`OxideGameSession::snapshot_json`].
#[derive(Debug, Clone, Serialize)]
pub struct GameSnapshot {
    /// Deterministic 32-bit/64-bit seed formatted as uppercase hex (`0x...`).
    pub seed_hex: String,
    /// Elapsed survival time (s).
    pub elapsed_s: f64,
    /// Current dielectric stage index (`0..=3`).
    pub level_index: usize,
    /// Current dielectric stage ID (`sio2`, `sion`, `al2o3`, `hfo2_sio2`).
    pub level_id: &'static str,
    /// Current dielectric display label.
    pub level_label: &'static str,
    /// Current dielectric chemical formula.
    pub formula: &'static str,
    /// Relative permittivity display string.
    pub kappa_display: &'static str,
    /// Stage subtitle.
    pub subtitle: &'static str,
    /// Seconds remaining until the next dielectric stage (`0.0` in Stage 4 Overdrive or locked mode).
    pub next_stage_in_s: f64,
    /// Current physical oxide thickness `t_ox` (nm).
    pub t_ox_nm: f64,
    /// Equivalent SiO2 oxide thickness `EOT` (nm).
    pub eot_nm: f64,
    /// Active vertical percolation cell count `k_z` (`2..=16`).
    pub active_nz: u32,
    /// Grid lateral dimensions `[GRID_NX, GRID_NY]`.
    pub grid_xy: [u32; 2],
    /// Instantaneous gate voltage `V(t)` (V) at the capacitor plates.
    pub voltage_v: f64,
    /// Average electric field `|V| / t_ox` (MV/cm).
    pub avg_field_mv_cm: f64,
    /// Peak layer electric field across the stack (MV/cm).
    pub peak_layer_field_mv_cm: f64,
    /// Interfacial layer thickness (nm), `> 0` only on `HfO2 / SiO2`.
    pub interfacial_t_nm: f64,
    /// Normalized breakdown danger `[0.0, 1.5+]` combining field ratio and cluster bridge proximity.
    pub danger_ratio: f64,
    /// Normalized electric-field stress ratio `max_i (E_i / E_crit,i)`.
    pub field_ratio: f64,
    /// Largest vertical fraction `[0.0, 1.0]` of `active_nz` bridged by any connected trap cluster.
    pub cluster_bridge_ratio: f64,
    /// Gate capacitance density `C_ox` (`uF/cm^2`).
    pub cap_density_uf_cm2: f64,
    /// Real WKB Tsu-Esaki pre-breakdown tunneling leakage (`A/cm^2`).
    pub leakage_a_cm2: f64,
    /// Total expected trap nucleation rate across the slab (`traps/s`).
    pub slab_trap_rate_per_s: f64,
    /// Active Close-Cut Multiplier (`1.0 ..= 12.0`).
    pub close_cut_multiplier: f64,
    /// Zone callout (`SAFE`, `WARM`, `CLOSE CUT`, `CRITICAL`, `RAZOR EDGE`, or `FILAMENT ZAP`).
    pub zone_label: &'static str,
    /// Stage dielectric bonus (`1.0 ..= 2.5`).
    pub stage_bonus: f64,
    /// Continuous close-cut streak duration (s).
    pub streak_s: f64,
    /// Accumulated player score.
    pub score: f64,
    /// Points per second earned at the current instant.
    pub points_per_s: f64,
    /// Total nucleated traps currently in the oxide slab.
    pub defect_count: usize,
    /// Active defect voxels for 3-D rendering.
    pub defects: Vec<DefectView>,
    /// Highest survived electric field (`MV/cm`) held while cutting close.
    pub closest_cut_mv_cm: f64,
    /// Minimum survived physical oxide thickness (`nm`) held under bias.
    pub closest_cut_t_ox_nm: f64,
    /// Peak danger ratio survived prior to breakdown.
    pub peak_survived_danger: f64,
    /// Counter incremented whenever a stage transition occurs (triggers neon stage banner + partial anneal).
    pub stage_transitions: u32,
    /// `true` once a spanning percolation cluster has zapped the oxide.
    pub broken_down: bool,
    /// Ordered `[x, y, z]` voxel coordinates of the shortest spanning BFS percolation filament (top to bottom).
    pub breakdown_path: Vec<[u8; 3]>,
    /// Post-breakdown electro-thermal summary (`Some` when `broken_down` is `true`).
    pub zap: Option<FilamentZapSummary>,
    /// Honest kinetics provenance flag (`false`: `lambda_ref` is `Source::Assumed`).
    pub time_calibrated: bool,
}

/// Maps `(elapsed_s, start_level, lock_level)` to `(DielectricId, stage_elapsed_s, overdrive_s)`.
#[must_use]
pub fn stage_at_time(
    elapsed_s: f64,
    start_level: usize,
    lock_level: bool,
) -> (DielectricId, f64, f64) {
    let t = elapsed_s.max(0.0);
    let base = start_level.min(3);
    if lock_level {
        let over = (t - STAGE_DURATION_S).max(0.0);
        return (DielectricId::from_index(base), t, over);
    }
    let stage_offset = (t / STAGE_DURATION_S).floor() as usize;
    let idx = (base + stage_offset).min(3);
    let time_to_idx = (idx.saturating_sub(base)) as f64 * STAGE_DURATION_S;
    let stage_elapsed = (t - time_to_idx).max(0.0);
    let overdrive = if idx == 3 {
        (stage_elapsed - 6.0).max(0.0)
    } else {
        0.0
    };
    (DielectricId::from_index(idx), stage_elapsed, overdrive)
}

/// Deterministic seeded "Guitar Hero" voltage waveform `V(t)` (in volts) for any `t >= 0`.
///
/// Uses counter-based ChaCha streams keyed on `(seed, phrase_idx, slot)` so the
/// 3.5 s scrolling lookahead highway and the live capacitor plate bias agree
/// bit-for-bit at every timestamp and across every platform.
#[must_use]
pub fn waveform_voltage(seed: u64, start_level: usize, lock_level: bool, t_s: f64) -> f64 {
    let t = t_s.max(0.0);
    let (dielectric, _stage_t, overdrive_s) = stage_at_time(t, start_level, lock_level);

    // Smooth 1.3 s intro ramp at t = 0 so the player sees the first wave approaching
    // from the right before any lethal spike arrives at the plates.
    let intro_env = (t / 1.3).clamp(0.25, 1.0);
    let overdrive_gain = 1.0 + (0.014 * overdrive_s).min(0.65);

    // Tempo gently accelerates in overdrive by compressing phrase length smoothly?
    // Even better: keep phrase grid fixed in time (zero phase jump!) and add higher-frequency
    // harmonics + amplitude in overdrive so lookahead previews never warp!
    let phrase_len = 2.4_f64;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let phrase_idx = (t / phrase_len).floor() as u32;
    let u = (t - f64::from(phrase_idx) * phrase_len) / phrase_len; // [0, 1)

    let wseed = seed ^ WAVEFORM_SEED_SALT;
    let r0 = uniform(&mut stream(wseed, phrase_idx, 0));
    let r1 = uniform(&mut stream(wseed, phrase_idx, 1));
    let r2 = uniform(&mut stream(wseed, phrase_idx, 2));
    let pattern = ((r0 * 4.0).floor() as u32).min(3);

    let raw_v = match dielectric {
        DielectricId::Sio2 => {
            // Level 1 (SiO2): Smooth clock waves & Gaussian swells (1.55 V troughs, 4.1 - 5.7 V crests).
            let trough = 1.55 + 0.30 * r1;
            let peak_amp = (2.45 + 1.45 * r2) * intro_env;
            match pattern {
                0 => {
                    // Gaussian single swell centered at u = 0.52
                    let g = (-((u - 0.52) / 0.16).powi(2)).exp();
                    trough + peak_amp * g + 0.18 * (2.0 * PI * u).sin()
                }
                1 => {
                    // Smooth raised-cosine clock plateau
                    let gate = smooth_pulse(u, 0.24, 0.68, 0.10);
                    trough + 0.85 * peak_amp * gate
                }
                2 => {
                    // Staircase swell -> deep pinch valley -> crest
                    let s1 = smooth_pulse(u, 0.12, 0.36, 0.07);
                    let s2 = (-((u - 0.74) / 0.13).powi(2)).exp();
                    trough + 0.50 * peak_amp * s1 + 1.05 * peak_amp * s2
                }
                _ => {
                    // Sinusoidal double wave
                    let wave = 0.5 * (1.0 - (4.0 * PI * u).cos());
                    trough + 0.82 * peak_amp * wave.powf(1.6)
                }
            }
        }
        DielectricId::Sion => {
            // Level 2 (SiON): Fast CMOS digital edges with underdamped RLC overshoot ringing.
            let trough = 1.30 + 0.25 * r1;
            let step_amp = (2.05 + 1.15 * r2) * intro_env;
            match pattern {
                0 | 2 => {
                    let edge = smooth_pulse(u, 0.20, 0.72, 0.045);
                    let ring = if u > 0.20 {
                        let du = u - 0.20;
                        0.58 * step_amp * (-9.5 * du).exp() * (26.0 * PI * du).sin().max(0.0)
                    } else {
                        0.0
                    };
                    trough + step_amp * edge + ring
                }
                1 => {
                    // Dual digital clock pulses with ringing tips
                    let p1 = smooth_pulse(u, 0.12, 0.38, 0.04);
                    let p2 = smooth_pulse(u, 0.58, 0.86, 0.04);
                    let ring1 = if u > 0.12 {
                        0.45 * step_amp
                            * (-12.0 * (u - 0.12)).exp()
                            * (28.0 * PI * (u - 0.12)).sin().max(0.0)
                    } else {
                        0.0
                    };
                    let ring2 = if u > 0.58 {
                        0.55 * step_amp
                            * (-12.0 * (u - 0.58)).exp()
                            * (28.0 * PI * (u - 0.58)).sin().max(0.0)
                    } else {
                        0.0
                    };
                    trough + 0.88 * step_amp * (p1 + p2).min(1.0) + ring1 + ring2
                }
                _ => {
                    // Deep trough -> sharp inductive flyback spike
                    let flyback = (-((u - 0.62) / 0.085).powi(2)).exp();
                    let pre = smooth_pulse(u, 0.18, 0.45, 0.05);
                    trough + 0.55 * step_amp * pre + 1.32 * step_amp * flyback
                }
            }
        }
        DielectricId::Al2o3 => {
            // Level 3 (Al2O3): Charge-pump doublets & rapid valley-to-peak swings.
            let trough = 1.08 + 0.24 * r1;
            let pump_amp = (2.15 + 1.25 * r2) * intro_env;
            match pattern {
                0 => {
                    // Twin charge-pump doublet with narrow pinchable valley at u = 0.50
                    let d1 = (-((u - 0.33) / 0.09).powi(2)).exp();
                    let d2 = (-((u - 0.68) / 0.09).powi(2)).exp();
                    trough + pump_amp * (d1 + 1.12 * d2)
                }
                1 => {
                    // 3-step Dickson charge-pump staircase
                    let s1 = smooth_pulse(u, 0.14, 0.84, 0.04);
                    let s2 = smooth_pulse(u, 0.36, 0.84, 0.04);
                    let s3 = smooth_pulse(u, 0.58, 0.82, 0.04);
                    trough + pump_amp * (0.34 * s1 + 0.34 * s2 + 0.44 * s3)
                }
                2 => {
                    // Rapid triplet ripple + lull
                    let env = smooth_pulse(u, 0.15, 0.78, 0.06);
                    let rip = 0.5 * (1.0 - (6.0 * PI * (u - 0.15)).cos());
                    trough + pump_amp * env * (0.45 + 0.68 * rip)
                }
                _ => {
                    // Sharp pre-pulse + main surge
                    let pre = (-((u - 0.24) / 0.07).powi(2)).exp();
                    let main = (-((u - 0.66) / 0.12).powi(2)).exp();
                    trough + 0.75 * pump_amp * pre + 1.18 * pump_amp * main
                }
            }
        }
        DielectricId::Hfo2Sio2 => {
            // Level 4 (HfO2 / SiO2 High-k Stack): Core/IO overdrive + ESD spikes (0.85 V - 3.6+ V),
            // escalating with `overdrive_gain` until breakdown!
            let trough = 0.82 + 0.20 * r1;
            let hi_amp = (1.55 + 0.90 * r2) * intro_env * overdrive_gain;
            let harmonic = 0.16 * overdrive_gain * (6.0 * PI * u + 2.0 * PI * r1).sin().abs();
            match pattern {
                0 => {
                    let s1 = (-((u - 0.28) / 0.08).powi(2)).exp();
                    let s2 = (-((u - 0.68) / 0.10).powi(2)).exp();
                    trough + hi_amp * (0.85 * s1 + 1.12 * s2) + harmonic
                }
                1 => {
                    let gate = smooth_pulse(u, 0.16, 0.52, 0.04);
                    let esd = (-((u - 0.80) / 0.065).powi(2)).exp();
                    trough + 0.78 * hi_amp * gate + 1.22 * hi_amp * esd + harmonic
                }
                2 => {
                    let triplet = (-((u - 0.22) / 0.065).powi(2)).exp()
                        + 0.92 * (-((u - 0.48) / 0.065).powi(2)).exp()
                        + 1.18 * (-((u - 0.74) / 0.075).powi(2)).exp();
                    trough + hi_amp * triplet + harmonic
                }
                _ => {
                    let wave = 0.5 * (1.0 - (4.0 * PI * u).cos());
                    let spike = (-((u - 0.55) / 0.07).powi(2)).exp();
                    trough + hi_amp * (0.62 * wave + 0.72 * spike) + harmonic
                }
            }
        }
    };

    raw_v.max(0.35)
}

/// Smooth raised-cosine pulse between `u_on` and `u_off` with transition width `edge`.
fn smooth_pulse(u: f64, u_on: f64, u_off: f64, edge: f64) -> f64 {
    let rise = smoothstep(u_on - 0.5 * edge, u_on + 0.5 * edge, u);
    let fall = 1.0 - smoothstep(u_off - 0.5 * edge, u_off + 0.5 * edge, u);
    (rise * fall).clamp(0.0, 1.0)
}

fn smoothstep(e0: f64, e1: f64, x: f64) -> f64 {
    if e1 <= e0 {
        return if x >= e0 { 1.0 } else { 0.0 };
    }
    let t = ((x - e0) / (e1 - e0)).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// Nonlinear Close-Cut Multiplier (`1.0x ..= 12.0x`) and zone callout from `danger_ratio`.
#[must_use]
pub fn close_cut_band(danger: f64) -> (f64, &'static str) {
    if danger < 0.52 {
        (1.0, "SAFE")
    } else if danger < 0.70 {
        let f = (danger - 0.52) / 0.18;
        (1.0 + 2.0 * f, "WARM")
    } else if danger < 0.84 {
        let f = (danger - 0.70) / 0.14;
        (3.0 + 3.0 * f, "CLOSE CUT")
    } else if danger < 0.92 {
        let f = (danger - 0.84) / 0.08;
        (6.0 + 4.0 * f, "CRITICAL")
    } else {
        (12.0, "RAZOR EDGE")
    }
}

/// Quantizes physical thickness `t_ox_nm` (`1.0..=8.0`) to active vertical cell layers `k_z` (`2..=16`).
#[must_use]
pub fn active_layers_for_thickness(t_ox_nm: f64) -> u32 {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let kz = (t_ox_nm.clamp(MIN_T_OX_NM, MAX_T_OX_NM) / CELL_A0_NM).round() as u32;
    kz.clamp(MIN_NZ, MAX_NZ)
}

fn build_active_lattice(kz: u32) -> Lattice {
    let a0 = CELL_A0_NM * 1.0e-9;
    let area = f64::from(GRID_NX * GRID_NY) * a0 * a0;
    let thickness = f64::from(kz) * a0;
    Lattice::from_parameters(
        Parameter::assumed(a0, "m"),
        Parameter::assumed(area, "m^2"),
        Parameter::assumed(thickness, "m"),
    )
    .expect("valid active game lattice")
}

/// Stateful WebAssembly session for `MODE 01 // OXIDE HERO`.
#[wasm_bindgen]
pub struct OxideGameSession {
    seed: u64,
    start_level: usize,
    lock_level: bool,
    current_level: DielectricId,
    elapsed_s: f64,
    substep_counter: u32,
    t_ox_nm: f64,
    defects: Vec<StoredDefect>,
    score: f64,
    streak_s: f64,
    close_dwell_s: f64,
    closest_cut_mv_cm: f64,
    closest_cut_t_ox_nm: f64,
    peak_survived_danger: f64,
    stage_transitions: u32,
    broken_down: bool,
    breakdown_path: Vec<[u8; 3]>,
    zap: Option<FilamentZapSummary>,
}

#[wasm_bindgen]
impl OxideGameSession {
    /// Creates a new game session from a 32-bit deterministic seed, starting dielectric stage (`0..=3`),
    /// and `lock_level` (`false` = auto-advance through dielectrics like Guitar Hero; `true` = stay on chosen dielectric).
    #[wasm_bindgen(constructor)]
    #[must_use]
    pub fn new(seed: u32, start_level: usize, lock_level: bool) -> Self {
        Self::with_seed64(u64::from(seed), start_level, lock_level)
    }

    /// Creates a new game session parsing a hex (`"0x2A07"` / `"2a07"`) or decimal seed string.
    #[wasm_bindgen]
    #[must_use]
    pub fn from_seed_hex(seed_str: &str, start_level: usize, lock_level: bool) -> Self {
        let trimmed = seed_str.trim();
        let clean = trimmed
            .strip_prefix("0x")
            .or_else(|| trimmed.strip_prefix("0X"))
            .unwrap_or(trimmed);
        let parsed = u64::from_str_radix(clean, 16)
            .or_else(|_| trimmed.parse::<u64>())
            .unwrap_or(0x2A07);
        Self::with_seed64(parsed, start_level, lock_level)
    }

    /// Immediately sets `t_ox_nm` (`1.0 ..= 8.0`) without slew lag and checks whether
    /// pinching compressed existing defects into a spanning percolation cluster.
    #[wasm_bindgen]
    pub fn set_thickness_immediate(&mut self, t_ox_nm: f64) {
        if self.broken_down {
            return;
        }
        self.t_ox_nm = t_ox_nm.clamp(MIN_T_OX_NM, MAX_T_OX_NM);
        let v = waveform_voltage(self.seed, self.start_level, self.lock_level, self.elapsed_s);
        self.check_percolation_and_zap(v);
    }

    /// Samples `count` approaching voltage points (`Float64Array` in JS) across `[elapsed_s, elapsed_s + horizon_s]`.
    #[wasm_bindgen]
    #[must_use]
    pub fn lookahead_voltages(&self, horizon_s: f64, count: usize) -> Vec<f64> {
        let n = count.max(2);
        let h = horizon_s.max(0.1);
        (0..n)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let dt = h * (i as f64) / ((n - 1) as f64);
                waveform_voltage(
                    self.seed,
                    self.start_level,
                    self.lock_level,
                    self.elapsed_s + dt,
                )
            })
            .collect()
    }

    /// Samples the dielectric stage index (`0..=3`, `Uint8Array` in JS) across `[elapsed_s, elapsed_s + horizon_s]`
    /// so stage-transition gates appear on the scrolling oscilloscope highway.
    #[wasm_bindgen]
    #[must_use]
    pub fn lookahead_levels(&self, horizon_s: f64, count: usize) -> Vec<u8> {
        let n = count.max(2);
        let h = horizon_s.max(0.1);
        (0..n)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let dt = h * (i as f64) / ((n - 1) as f64);
                let (d, _, _) =
                    stage_at_time(self.elapsed_s + dt, self.start_level, self.lock_level);
                u8::try_from(d.index()).unwrap_or(0)
            })
            .collect()
    }

    /// Serializes the current session state as JSON without advancing time.
    #[wasm_bindgen]
    #[must_use]
    pub fn snapshot_json(&self) -> String {
        serde_json::to_string(&self.build_snapshot()).expect("serialize GameSnapshot")
    }

    /// Advances the real-time physics by `dt_s` toward `target_t_ox_nm` (`1.0 ..= 8.0 nm`)
    /// and returns the updated [`GameSnapshot`] JSON.
    #[wasm_bindgen]
    pub fn step(&mut self, dt_s: f64, target_t_ox_nm: f64) -> String {
        if self.broken_down || !(dt_s.is_finite() && dt_s > 0.0) {
            return self.snapshot_json();
        }
        let clamped_dt = dt_s.min(0.12);
        let target = target_t_ox_nm.clamp(MIN_T_OX_NM, MAX_T_OX_NM);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let steps = ((clamped_dt / MAX_SUBSTEP_S).ceil() as usize).max(1);
        #[allow(clippy::cast_precision_loss)]
        let h = clamped_dt / (steps as f64);

        for _ in 0..steps {
            if self.broken_down {
                break;
            }
            self.advance_substep(h, target);
        }

        self.snapshot_json()
    }
}

impl OxideGameSession {
    #[must_use]
    pub fn with_seed64(seed: u64, start_level: usize, lock_level: bool) -> Self {
        let lvl = DielectricId::from_index(start_level.min(3));
        Self {
            seed,
            start_level: lvl.index(),
            lock_level,
            current_level: lvl,
            elapsed_s: 0.0,
            substep_counter: 0,
            t_ox_nm: 3.4,
            defects: Vec::new(),
            score: 0.0,
            streak_s: 0.0,
            close_dwell_s: 0.0,
            closest_cut_mv_cm: 0.0,
            closest_cut_t_ox_nm: MAX_T_OX_NM,
            peak_survived_danger: 0.0,
            stage_transitions: 0,
            broken_down: false,
            breakdown_path: Vec::new(),
            zap: None,
        }
    }

    fn advance_substep(&mut self, h: f64, target_t_ox_nm: f64) {
        // Fast tactile first-order servo (~22 ms time constant) so touch/trackpad pinch feels instant.
        let alpha = 1.0 - (-h / 0.022).exp();
        self.t_ox_nm = (self.t_ox_nm + alpha * (target_t_ox_nm - self.t_ox_nm))
            .clamp(MIN_T_OX_NM, MAX_T_OX_NM);
        self.elapsed_s += h;
        self.substep_counter = self.substep_counter.wrapping_add(1);

        let (stage_id, _, _) = stage_at_time(self.elapsed_s, self.start_level, self.lock_level);
        if stage_id != self.current_level {
            self.current_level = stage_id;
            self.stage_transitions += 1;
            // Stage-transition thermal anneal clears ~45% of accumulated isolated traps
            // deterministically so the player enters the next dielectric fresh enough to fight.
            let anneal_seed = self.seed ^ 0x414E_4E45_414C_u64;
            let trans = self.stage_transitions;
            let mut idx = 0_u32;
            self.defects.retain(|_| {
                let keep = uniform(&mut stream(anneal_seed, trans, idx)) >= 0.45;
                idx += 1;
                keep
            });
        }

        let v = waveform_voltage(self.seed, self.start_level, self.lock_level, self.elapsed_s);
        let t_ox_m = self.t_ox_nm * 1.0e-9;
        let eval = evaluate_stack(
            self.current_level,
            t_ox_m,
            v,
            GAME_TEMPERATURE_K,
            GAME_LAMBDA_REF_PER_S,
            false,
        );

        let kz = active_layers_for_thickness(self.t_ox_nm);
        let total_t = eval.specs.iter().map(|s| s.layer.thickness).sum::<f64>();
        let first_layer_frac = eval
            .specs
            .first()
            .map_or(1.0, |s| (s.layer.thickness / total_t).clamp(0.0, 1.0));

        // Check occupied active cells so we only nucleate into vacant active cells.
        let lat = build_active_lattice(kz);
        let mut occupied = vec![false; lat.cell_count() as usize];
        for d in &self.defects {
            let z = quantize_zeta(d.zeta, kz);
            if let Some(c) = lat.index(u32::from(d.x), u32::from(d.y), z) {
                occupied[c as usize] = true;
            }
        }

        // Stochastic 3-D trap nucleation via exact geometric jump across each layer's cells:
        // jumping by `floor(ln(U) / ln(1 - p))` where `ln(1 - p) = -rate * h` tests each cell
        // independently with probability `1 - exp(-rate * h)` using O(1 + nucleated) RNG draws!
        let trap_seed = self.seed ^ TRAP_SEED_SALT;
        let step_id = self.substep_counter;
        let plane_cells = GRID_NX * GRID_NY;
        for z in 0..kz {
            #[allow(clippy::cast_precision_loss)]
            let z_center_frac = (f64::from(z) + 0.5) / f64::from(kz);
            let layer_idx = if eval.layer_rates_per_s.len() > 1 && z_center_frac >= first_layer_frac
            {
                1
            } else {
                0
            };
            let rate = eval.layer_rates_per_s[layer_idx];
            let neg_ln_survive = rate * h;
            if neg_ln_survive <= 1.0e-11 {
                continue;
            }
            let mut rng = stream(trap_seed, step_id, z);
            let mut idx_in_plane: u32 = 0;
            loop {
                let u = open_unit_uniform(&mut rng);
                let jump_f = (-u.ln() / neg_ln_survive).floor();
                if !(jump_f.is_finite() && jump_f < f64::from(plane_cells)) {
                    break;
                }
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let jump = jump_f as u32;
                let Some(hit) = idx_in_plane.checked_add(jump) else {
                    break;
                };
                if hit >= plane_cells {
                    break;
                }
                let x = hit % GRID_NX;
                let y = hit / GRID_NX;
                let cell = lat.index(x, y, z).expect("in-bounds cell");
                if !occupied[cell as usize] {
                    let jitter = uniform(&mut rng);
                    #[allow(clippy::cast_precision_loss)]
                    let zeta =
                        ((f64::from(z) + 0.1 + 0.8 * jitter) / f64::from(kz)).clamp(0.001, 0.999);
                    #[allow(clippy::cast_possible_truncation)]
                    self.defects.push(StoredDefect {
                        x: x as u8,
                        y: y as u8,
                        zeta,
                        born_s: self.elapsed_s,
                        layer: layer_idx as u8,
                    });
                    occupied[cell as usize] = true;
                }
                idx_in_plane = hit + 1;
                if idx_in_plane >= plane_cells {
                    break;
                }
            }
        }

        // Run real 3-D percolation check on the active lattice.
        if self.check_percolation_and_zap(v) {
            return;
        }

        // Survived this substep! Compute cluster bridge proximity & accumulate score.
        let bridge_ratio = self.cluster_bridge_ratio(kz);
        let danger = eval.max_field_ratio.max(0.84 * bridge_ratio);
        let (mult, _) = close_cut_band(danger);
        if danger >= 0.70 {
            self.streak_s += h;
            self.close_dwell_s += h;
        } else {
            self.streak_s = (self.streak_s - 2.0 * h).max(0.0);
            self.close_dwell_s = 0.0;
        }

        // Record "Closest Cut" once survived for at least 60 ms so transient zap frames don't inflate it.
        if self.close_dwell_s >= 0.06 {
            self.closest_cut_mv_cm = self.closest_cut_mv_cm.max(eval.peak_layer_field_mv_cm);
            self.peak_survived_danger = self.peak_survived_danger.max(danger);
        }
        self.closest_cut_t_ox_nm = self.closest_cut_t_ox_nm.min(self.t_ox_nm);

        let stage_bonus = self.current_level.descriptor().score_bonus;
        let streak_bonus = 1.0 + 0.5 * (self.streak_s.min(6.0) / 6.0);
        let pts_per_s = 45.0 * eval.cap_density_uf_cm2 * mult * stage_bonus * streak_bonus;
        self.score += pts_per_s * h;
    }

    /// Runs [`frenkel::percolation::Detector`] on the current active `10 x 6 x k_z` lattice.
    /// If a spanning path bridges top to bottom, freezes the game in `broken_down = true`
    /// and computes [`Detector::breakdown_path`] + [`evaluate_filament_zap`].
    fn check_percolation_and_zap(&mut self, voltage_v: f64) -> bool {
        let kz = active_layers_for_thickness(self.t_ox_nm);
        let lat = build_active_lattice(kz);
        let mut detector = Detector::new(lat, NeighbourRule::FaceEdge);
        for d in &self.defects {
            let z = quantize_zeta(d.zeta, kz);
            if let Some(cell) = lat.index(u32::from(d.x), u32::from(d.y), z) {
                detector.add(cell);
            }
        }
        if !detector.is_broken_down() {
            return false;
        }
        self.broken_down = true;
        if let Some(path_cells) = detector.breakdown_path() {
            self.breakdown_path = path_cells
                .into_iter()
                .map(|c| {
                    let (x, y, z) = lat.coords(c);
                    #[allow(clippy::cast_possible_truncation)]
                    [x as u8, y as u8, z as u8]
                })
                .collect();
        }
        self.zap = Some(evaluate_filament_zap(
            self.current_level,
            self.t_ox_nm * 1.0e-9,
            voltage_v,
            GAME_TEMPERATURE_K,
            GAME_C_PAR_F,
            None,
        ));
        true
    }

    /// Measures the maximum vertical span `(z_max - z_min + 1) / k_z` of any FaceEdge-connected
    /// defect cluster before breakdown, giving an exact physical percolation proximity gauge.
    fn cluster_bridge_ratio(&self, kz: u32) -> f64 {
        if self.defects.is_empty() || kz == 0 {
            return 0.0;
        }
        let lat = build_active_lattice(kz);
        let mut active_cells: Vec<u32> = self
            .defects
            .iter()
            .filter_map(|d| lat.index(u32::from(d.x), u32::from(d.y), quantize_zeta(d.zeta, kz)))
            .collect();
        active_cells.sort_unstable();
        active_cells.dedup();
        if active_cells.is_empty() {
            return 0.0;
        }

        // Flat O(1) union-find across active defect cells (cell_count <= 1024).
        let n_cells = lat.cell_count() as usize;
        let mut index_of = vec![usize::MAX; n_cells];
        for (i, &c) in active_cells.iter().enumerate() {
            index_of[c as usize] = i;
        }
        let mut parent: Vec<usize> = (0..active_cells.len()).collect();

        fn find(p: &mut [usize], mut i: usize) -> usize {
            while p[i] != i {
                p[i] = p[p[i]];
                i = p[i];
            }
            i
        }

        for (i, &cell) in active_cells.iter().enumerate() {
            for nb in lat.neighbours(cell, NeighbourRule::FaceEdge) {
                let j = index_of[nb as usize];
                if j != usize::MAX {
                    let ri = find(&mut parent, i);
                    let rj = find(&mut parent, j);
                    if ri != rj {
                        parent[rj] = ri;
                    }
                }
            }
        }

        let mut min_z = vec![u32::MAX; active_cells.len()];
        let mut max_z = vec![0_u32; active_cells.len()];
        for (i, &cell) in active_cells.iter().enumerate() {
            let root = find(&mut parent, i);
            let (_, _, z) = lat.coords(cell);
            min_z[root] = min_z[root].min(z);
            max_z[root] = max_z[root].max(z);
        }

        let max_layers = min_z
            .iter()
            .zip(&max_z)
            .filter(|(&lo, _)| lo != u32::MAX)
            .map(|(&lo, &hi)| hi - lo + 1)
            .max()
            .unwrap_or(0);
        (f64::from(max_layers) / f64::from(kz)).clamp(0.0, 1.0)
    }

    #[must_use]
    pub fn build_snapshot(&self) -> GameSnapshot {
        let desc = self.current_level.descriptor();
        let v = waveform_voltage(self.seed, self.start_level, self.lock_level, self.elapsed_s);
        let t_ox_m = self.t_ox_nm * 1.0e-9;
        let eval = evaluate_stack(
            self.current_level,
            t_ox_m,
            v,
            GAME_TEMPERATURE_K,
            GAME_LAMBDA_REF_PER_S,
            true,
        );
        let kz = active_layers_for_thickness(self.t_ox_nm);
        let bridge_ratio = if self.broken_down {
            1.0
        } else {
            self.cluster_bridge_ratio(kz)
        };
        let danger = if self.broken_down {
            eval.max_field_ratio.max(1.0)
        } else {
            eval.max_field_ratio.max(0.84 * bridge_ratio)
        };
        let (mult, band) = if self.broken_down {
            (0.0, "FILAMENT ZAP")
        } else {
            close_cut_band(danger)
        };
        let streak_bonus = 1.0 + 0.5 * (self.streak_s.min(6.0) / 6.0);
        let points_per_s = if self.broken_down {
            0.0
        } else {
            45.0 * eval.cap_density_uf_cm2 * mult * desc.score_bonus * streak_bonus
        };

        let (_, stage_elapsed, _) =
            stage_at_time(self.elapsed_s, self.start_level, self.lock_level);
        let next_stage_in_s = if self.lock_level || self.current_level == DielectricId::Hfo2Sio2 {
            0.0
        } else {
            (STAGE_DURATION_S - stage_elapsed).max(0.0)
        };

        let interfacial_t_nm = if eval.specs.len() > 1 {
            eval.specs[1].layer.thickness * 1.0e9
        } else {
            0.0
        };

        // Expected slab-wide trap rate across the active cells.
        let total_t = eval.specs.iter().map(|s| s.layer.thickness).sum::<f64>();
        let first_frac = eval
            .specs
            .first()
            .map_or(1.0, |s| (s.layer.thickness / total_t).clamp(0.0, 1.0));
        let cols = f64::from(GRID_NX * GRID_NY);
        let mut slab_trap_rate_per_s = 0.0;
        for z in 0..kz {
            let zf = (f64::from(z) + 0.5) / f64::from(kz);
            let li = if eval.layer_rates_per_s.len() > 1 && zf >= first_frac {
                1
            } else {
                0
            };
            slab_trap_rate_per_s += cols * eval.layer_rates_per_s[li];
        }

        let defects: Vec<DefectView> = self
            .defects
            .iter()
            .map(|d| {
                #[allow(clippy::cast_possible_truncation)]
                let z = quantize_zeta(d.zeta, kz) as u8;
                DefectView {
                    x: d.x,
                    y: d.y,
                    z,
                    zeta: d.zeta,
                    age_s: (self.elapsed_s - d.born_s).max(0.0),
                    layer: d.layer,
                }
            })
            .collect();

        GameSnapshot {
            seed_hex: format!("0x{:04X}", self.seed & 0xFFFF_FFFF),
            elapsed_s: self.elapsed_s,
            level_index: desc.index,
            level_id: desc.id,
            level_label: desc.label,
            formula: desc.formula,
            kappa_display: desc.kappa_display,
            subtitle: desc.subtitle,
            next_stage_in_s,
            t_ox_nm: self.t_ox_nm,
            eot_nm: eval.eot_nm,
            active_nz: kz,
            grid_xy: [GRID_NX, GRID_NY],
            voltage_v: v,
            avg_field_mv_cm: eval.avg_field_mv_cm,
            peak_layer_field_mv_cm: eval.peak_layer_field_mv_cm,
            interfacial_t_nm,
            danger_ratio: danger,
            field_ratio: eval.max_field_ratio,
            cluster_bridge_ratio: bridge_ratio,
            cap_density_uf_cm2: eval.cap_density_uf_cm2,
            leakage_a_cm2: eval.leakage_a_cm2,
            slab_trap_rate_per_s,
            close_cut_multiplier: mult,
            zone_label: band,
            stage_bonus: desc.score_bonus,
            streak_s: self.streak_s,
            score: self.score,
            points_per_s,
            defect_count: defects.len(),
            defects,
            closest_cut_mv_cm: if self.closest_cut_mv_cm > 0.0 {
                self.closest_cut_mv_cm
            } else {
                eval.peak_layer_field_mv_cm
            },
            closest_cut_t_ox_nm: self.closest_cut_t_ox_nm.min(self.t_ox_nm),
            peak_survived_danger: self.peak_survived_danger,
            stage_transitions: self.stage_transitions,
            broken_down: self.broken_down,
            breakdown_path: self.breakdown_path.clone(),
            zap: self.zap,
            time_calibrated: false,
        }
    }
}

fn quantize_zeta(zeta: f64, kz: u32) -> u32 {
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let z = (zeta.clamp(0.0, 0.999_999) * f64::from(kz)).floor() as u32;
    z.min(kz.saturating_sub(1))
}

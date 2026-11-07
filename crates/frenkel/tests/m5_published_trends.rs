//! M5 verification against published trends, and the M5 provenance audit
//! (#33; `docs/design/m5-thermal.md` section 8).
//!
//! Only what no module test owns is here (the coverage map is the note's
//! section 8):
//!
//! - the film-conductivity trend through the whole chain, `LumpedSpot` ->
//!   `SpotHeating` -> `GrowthLaw::alpha` (Palumbo et al. 2014, Fig. 4);
//! - the direction of the growth rate against `T_spot` and `V_spot`;
//! - the residual-time sweep run through M4's circuit (`StackIv`, #18) with
//!   the compliance adapter (`StackCircuit`, #24), and its determinism on 1,
//!   2 and 8 threads;
//! - two checks the #24 review asked for: along a series-resistor trajectory
//!   the spot power peaks at the matched load `V^2 / (4 R_s)`, and under a
//!   clamp the terminal current is `I_c` at every sample;
//! - the compliance trend against `docs/literature/m5-compliance-trend.md`;
//! - one audit of `docs/data-provenance.md` for the M5 parameters of note
//!   section 7 and for the reference trends used here.
//!
//! Every assertion is a direction, an equality, or a closed form computed in
//! the test. No digitised curve and no simulator output is used. All inputs
//! are illustrative (`Source::Assumed`) except the film conductivities, which
//! are Palumbo et al. 2014, Table I, as in `crate::thermal`'s tests. Rows:
//! `docs/data-provenance.md`, "M5 published-trend test inputs" and the rows
//! named "M5 trend: ...".

use frenkel::compliance::{final_spot, FinalSpot, StackCircuit, StopCriterion};
use frenkel::conduction::qpc::{BranchThreshold, QuantumPointContact, SpotBranch};
use frenkel::conduction::stack::{Drive, SeriesCircuit, SpotModel, StackIv};
use frenkel::conduction::{Conduction, ConductionLayer, DirectTunnelling, DtQuadrature};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE};
use frenkel::fields::Layer;
use frenkel::growth::{
    classify, GrowthLaw, OhmicDivider, RegimeCriteria, SpotHeating, Trajectory, ValidityLimits,
};
use frenkel::lattice::Lattice;
use frenkel::parameter::{Parameter, Source};
use frenkel::testing::assert_f64_bits_identical_across_threads;
use frenkel::thermal::{FilmPath, LumpedSpot};

const Q: f64 = ELEMENTARY_CHARGE.value();
const KB: f64 = 1.380_649e-23;
const A0: f64 = 1e-9;
const T_OX: f64 = 2e-9;

/// Palumbo, Lombardo and Eizenberg 2014, as keyed in
/// `docs/data-provenance.md`.
const PALUMBO_2014: &str = "doi:10.1063/1.4882116";

fn p(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

fn kappa(v: f64) -> Parameter {
    Parameter::new(v, "W/(m K)", Source::Citation(PALUMBO_2014), None)
}

fn rel(a: f64, b: f64) -> f64 {
    if a == b {
        0.0
    } else {
        (a - b).abs() / a.abs().max(b.abs())
    }
}

/// 2 x 2 columns of two 1 nm cells: `t_ox` = 2 nm (as `tests/compliance.rs`).
fn lattice() -> Lattice {
    Lattice::from_parameters(p(A0, "m"), p(4.0 * A0 * A0, "m^2"), p(T_OX, "m")).unwrap()
}

fn layers() -> Vec<ConductionLayer> {
    vec![ConductionLayer::from_ev(
        Layer::new(T_OX, 3.9),
        3.0,
        Source::Assumed,
        0.5,
        Source::Assumed,
    )
    .unwrap()]
}

/// QPC with one mode, 0.1 eV barrier, 20 per eV; branch cut-off 1e-4 G0
/// (about 7.7e-9 S), so every spot conductance used here is ohmic.
fn spot_model() -> SpotModel {
    let qpc = QuantumPointContact::new(p(1.0, "1"), p(0.1 * Q, "J"), p(20.0 / Q, "1/J")).unwrap();
    SpotModel::new(qpc, BranchThreshold::new(p(1e-4, "1")).unwrap())
}

/// M4's stack with no pre-breakdown channel, series `r_s` and leakage `g_p`.
fn bare_stack(r_s: f64, g_p: f64) -> StackIv {
    StackIv::new(
        layers(),
        lattice(),
        Vec::new(),
        300.0,
        SeriesCircuit::new(p(r_s, "ohm"), p(g_p, "S")).unwrap(),
    )
    .unwrap()
    .with_spot_model(spot_model())
}

/// The breakdown path: both cells of column (0, 0).
fn path(l: &Lattice) -> Vec<u32> {
    vec![l.index(0, 0, 0).unwrap(), l.index(0, 0, 1).unwrap()]
}

/// Growth law with `E_a` in eV and `D(1000 K)` = 1e-17 m^2/s, `f1` = 1, the
/// round numbers of the growth and compliance tests (inside the ranges of
/// Palumbo et al. 2014; test inputs only).
fn law(e_a_ev: f64) -> GrowthLaw {
    let e_a = e_a_ev * Q;
    let d0 = 1e-17 * (e_a / (KB * 1000.0)).exp();
    GrowthLaw::new(p(d0, "m^2/s"), p(e_a, "J"), p(1.0, "1"), T_OX).unwrap()
}

fn heating(r_th: f64) -> SpotHeating {
    SpotHeating::new(300.0, r_th, p(0.5, "1")).unwrap()
}

fn limits() -> ValidityLimits {
    ValidityLimits::new(1500.0, 1e-3, 1e-9).unwrap()
}

/// `t_obs` = 1 s, `eps` = 5e-2, as `tests/compliance.rs`.
fn stop() -> StopCriterion {
    StopCriterion::new(1.0, 5e-2).unwrap()
}

/// The steps of the #24 compliance runs.
const G0: f64 = 1e-6;
const DT: f64 = 5e-4;
const STEPS: usize = 20_000;

fn grow(circuit: &StackCircuit<'_, '_>, r_th: f64) -> Trajectory {
    law(0.5)
        .simulate(
            &heating(r_th),
            |g| circuit.state(g),
            G0,
            DT,
            STEPS,
            &limits(),
        )
        .unwrap()
}

/// Series-resistor run of #24: 2 V through `r_s`, `G_P` = 0, `R_th` = 2e8 K/W.
fn series_run(v: f64, r_s: f64) -> (Trajectory, FinalSpot) {
    let stack = bare_stack(r_s, 0.0);
    let pth = path(&lattice());
    let c = StackCircuit::new(&stack, &[], &pth, Drive::Voltage(v));
    let tr = grow(&c, 2e8);
    let f = final_spot(&tr, &stop(), &c).unwrap().expect("growth stops");
    (tr, f)
}

/// Current-clamp run of #24: `I_c`, `R_s` = 0, `G_P` = 0, `R_th` = 2e7 K/W.
/// Returns the trajectory, the final spot and the terminal current M4's
/// solve gives at every sample.
fn clamp_run(i_c: f64) -> (Trajectory, FinalSpot, Vec<f64>) {
    let stack = bare_stack(0.0, 0.0);
    let pth = path(&lattice());
    let drive = Drive::Current {
        i_target: i_c,
        v_max: 100.0,
    };
    let c = StackCircuit::new(&stack, &[], &pth, drive);
    let tr = grow(&c, 2e7);
    let f = final_spot(&tr, &stop(), &c).unwrap().expect("growth stops");
    let i_total = tr
        .samples
        .iter()
        .map(|s| {
            let pt = c.point(s.g_bd).unwrap();
            assert_eq!(pt.i_spot.to_bits(), s.i_bd.to_bits());
            pt.i_total
        })
        .collect();
    (tr, f, i_total)
}

/// Growth rate against film thermal conductivity, through the whole chain:
/// `LumpedSpot` (Palumbo et al. 2014, Eq. (6), the spherical film path) ->
/// `SpotHeating` (`T_spot = T0 + f2 V I R_th`) -> `GrowthLaw::alpha`.
///
/// Published trend: Palumbo et al. 2014, Fig. 4 and its text. Al2O3 and
/// Si3N4 (`kappa` about 30 W/m K) give the same growth rate, and HfO2
/// (`kappa` 1.1 W/m K) grows 4 orders of magnitude faster at essentially the
/// same thickness, gate and substrate, which the authors attribute to `kappa`
/// alone. Direction and equality only, at matched thickness, voltage and
/// spot current; no number is read from the figure. The `kappa` values are
/// the paper's Table I.
#[test]
fn lower_film_conductivity_grows_faster_and_equal_conductivity_grows_equally() {
    let spot = |k: f64| {
        LumpedSpot::new(
            kappa(k),
            FilmPath::Spherical,
            None,
            Parameter::new(1e-18, "J/K", Source::Assumed, None),
            0.5,
        )
        .unwrap()
    };
    let rate = |k: f64, v: f64, i: f64| {
        let (r_th, _) = spot(k).resistance(0.2e-9, T_OX).unwrap();
        let t = heating(r_th).t_spot(v, i).unwrap();
        assert!(t < 1500.0, "kappa {k}, V {v}, I {i}: T {t}");
        law(0.5).alpha(t, v).unwrap()
    };
    let (al2o3, si3n4, hfo2, sio2) = (30.0, 30.0, 1.1, 1.4);
    for v in [1.0, 2.0, 3.0] {
        for i in [1e-7, 1e-6, 5e-6] {
            let a_al = rate(al2o3, v, i);
            assert_eq!(a_al.to_bits(), rate(si3n4, v, i).to_bits(), "V {v}, I {i}");
            let (a_hf, a_si) = (rate(hfo2, v, i), rate(sio2, v, i));
            assert!(
                a_hf > a_si && a_si > a_al,
                "V {v}, I {i}: {a_hf} {a_si} {a_al}"
            );
        }
    }
}

/// The `(E_a, T, V_spot)` grid of the growth-law tests (#27).
const E_A_EV: [f64; 3] = [0.3, 0.5, 0.7];
const T_GRID: [f64; 5] = [300.0, 500.0, 750.0, 1000.0, 1500.0];
const V_GRID: [f64; 4] = [0.5, 1.0, 2.0, 4.0];

/// The growth rate rises with spot temperature at fixed `V_spot`.
///
/// **Form assumed, direction published.** The form of `alpha` is the design
/// note's reconstruction of Palumbo et al. 2014, Eq. (3) (typeset check
/// outstanding, `docs/data-provenance.md`). The direction is the paper's:
/// Arrhenius diffusion, `D = D0 exp(-E_a / (k_B T))` with `E_a` of 0.3 to 0.7
/// eV, and a growth rate that rises with temperature. This is not a
/// reproduction of a curve.
#[test]
fn growth_rate_rises_with_spot_temperature() {
    for e in E_A_EV {
        let l = law(e);
        for v in V_GRID {
            let a: Vec<f64> = T_GRID.iter().map(|&t| l.alpha(t, v).unwrap()).collect();
            assert!(a.windows(2).all(|w| w[1] > w[0]), "E_a {e}, V {v}: {a:?}");
        }
    }
}

/// The growth rate rises with the voltage across the spot at fixed `T_spot`.
///
/// **Form assumed, direction published.** As above, the form is the note's
/// reconstruction of Palumbo et al. 2014, Eq. (3); the direction (growth rises
/// steeply with voltage in every system) is the paper's, and the residual
/// time falling as the stress voltage rises is Suñé and Wu 2005. The rise
/// here is at fixed temperature only; the heating feedback is in the sweep
/// test below.
#[test]
fn growth_rate_rises_with_spot_voltage() {
    for e in E_A_EV {
        let l = law(e);
        for t in T_GRID {
            let a: Vec<f64> = V_GRID.iter().map(|&v| l.alpha(t, v).unwrap()).collect();
            assert!(a.windows(2).all(|w| w[1] > w[0]), "E_a {e}, T {t}: {a:?}");
        }
    }
}

/// Stress voltages of the sweep, falling, through `R_s` = 1e5 ohm; the
/// settings of the #27 residual-time test.
const SWEEP_V: [f64; 4] = [4.0, 3.5, 3.0, 2.5];
const SWEEP_R_S: f64 = 1e5;

fn sweep_criteria() -> RegimeCriteria {
    RegimeCriteria {
        i_fail: 1e-5,
        t_obs: 100.0,
        hard_fraction: 0.1,
        stall_eps: 0.01,
    }
}

fn sweep_limits() -> ValidityLimits {
    ValidityLimits::new(1500.0, 1e-5, 1e-9).unwrap()
}

/// Residual time to `I_fail` against stress voltage, through M4's circuit.
///
/// Published trend: Suñé and Wu 2005 (residual time grows as the stress
/// voltage falls; one rule across regimes). The growth law and its
/// parameters are those of the #27 unit test, which runs the note's Eq. M
/// (`OhmicDivider`); here the circuit is #18's `StackIv` through #24's
/// `StackCircuit`. Every voltage reaches `I_fail` (below every ceiling
/// `V / R_s`); the test says so for each. The `OhmicDivider` run is repeated
/// as a cross-check, so a disagreement between M4's circuit and Eq. M shows
/// here first.
///
/// Along each trajectory the spot power `P_BD = V_spot I_BD` rises, peaks
/// and falls (Miranda et al. 2011's circuit, design note section 2.1), and
/// never exceeds the matched-load maximum `V^2 / (4 R_s)`.
#[test]
fn residual_time_rises_as_voltage_falls_through_the_m4_circuit() {
    let stack = bare_stack(SWEEP_R_S, 0.0);
    let pth = path(&lattice());
    let mut prev = 0.0;
    let mut regimes = Vec::new();
    for v in SWEEP_V {
        let c = StackCircuit::new(&stack, &[], &pth, Drive::Voltage(v));
        let tr = law(0.5)
            .simulate(
                &heating(2e8),
                |g| c.state(g),
                1e-7,
                1e-2,
                10_000,
                &sweep_limits(),
            )
            .unwrap();
        assert!(c.point(1e-7).unwrap().branch == Some(SpotBranch::Ohmic));
        let cls = classify(&tr, &sweep_criteria()).unwrap();
        let t_fail = cls
            .t_fail
            .unwrap_or_else(|| panic!("V {v}: does not reach I_fail inside the window"));
        assert!(
            t_fail > prev,
            "V {v}: residual time {t_fail} not above {prev}"
        );
        prev = t_fail;
        regimes.push(cls.regime);

        // Cross-check against Eq. M with the same law.
        let div = OhmicDivider::new(v, 1.0 / SWEEP_R_S, 0.0).unwrap();
        let tr_m = law(0.5)
            .simulate(
                &heating(2e8),
                |g| div.state(g),
                1e-7,
                1e-2,
                10_000,
                &sweep_limits(),
            )
            .unwrap();
        let t_m = classify(&tr_m, &sweep_criteria()).unwrap().t_fail.unwrap();
        assert!(rel(t_fail, t_m) < 1e-6, "V {v}: {t_fail} vs Eq. M {t_m}");

        // P_BD rises, peaks inside the run and falls, below V^2 / (4 R_s).
        let pw: Vec<f64> = tr.samples.iter().map(|s| s.v_spot * s.i_bd).collect();
        let k = argmax(&pw);
        assert!(k > 0 && k < pw.len() - 1, "V {v}: peak at {k}");
        assert!(
            pw[..=k].windows(2).all(|w| w[1] > w[0]),
            "V {v}: not rising"
        );
        assert!(
            pw[k..].windows(2).all(|w| w[1] <= w[0]),
            "V {v}: not falling"
        );
        assert!(pw[k] <= v * v / (4.0 * SWEEP_R_S) * (1.0 + 1e-9));
    }
    // Model classification, not a numeric trend. The direction (hard at the
    // highest stress voltage, progressive at the lowest) is the published
    // one: Suñé and Wu, Appl. Phys. Lett. 86, 193502 (2005) [read].
    assert_eq!(regimes[0], frenkel::growth::Regime::Hard);
    assert_eq!(regimes[3], frenkel::growth::Regime::Progressive);
}

fn argmax(x: &[f64]) -> usize {
    x.iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))
        .map(|(k, _)| k)
        .unwrap()
}

/// The sweep, bit for bit on 1, 2 and 8 threads.
///
/// With a direct-tunnelling channel and defects in the intact columns the
/// stack's column sum runs on rayon (as the #24 determinism test), so this
/// is a real check. A short run per voltage keeps the cost down.
#[test]
fn sweep_is_bit_identical_on_1_2_and_8_threads() {
    let out = assert_f64_bits_identical_across_threads(|| {
        let l = lattice();
        let mechanisms: Vec<Box<dyn Conduction>> = vec![Box::new(
            DirectTunnelling::new(p(5.0 * Q, "J"), p(ELECTRON_MASS.value(), "kg"))
                .unwrap()
                .with_quadrature(DtQuadrature {
                    energy_order: 4,
                    space_order: 8,
                    panel_width: 0.2 * Q,
                    window_kt: 40.0,
                })
                .unwrap(),
        )];
        let stack = StackIv::new(
            layers(),
            l,
            mechanisms,
            300.0,
            SeriesCircuit::new(p(SWEEP_R_S, "ohm"), p(1e-9, "S")).unwrap(),
        )
        .unwrap()
        .with_spot_model(spot_model());
        let defects = [l.index(1, 0, 0).unwrap(), l.index(1, 1, 1).unwrap()];
        let pth = path(&l);
        let mut v_out = Vec::new();
        for v in [3.0, 2.5, 2.0] {
            let c = StackCircuit::new(&stack, &defects, &pth, Drive::Voltage(v));
            let tr = law(0.5)
                .simulate(
                    &heating(2e8),
                    |g| c.state(g),
                    1e-7,
                    1e-2,
                    3,
                    &sweep_limits(),
                )
                .unwrap();
            v_out.extend(
                tr.samples
                    .iter()
                    .flat_map(|s| [s.g_bd, s.i_bd, s.v_spot, s.t_spot, s.alpha]),
            );
        }
        v_out
    });
    assert_eq!(out.len(), 3 * 4 * 5);
}

/// Along a series-resistor trajectory `P_BD` rises, peaks at the matched
/// load and falls (#24 review, item 1).
///
/// For an ohmic spot with `G_P` = 0 and no column current,
/// `P_BD(G) = V^2 G / (1 + G R_s)^2`, which is largest at `G = 1 / R_s` with
/// value
/// `V^2 / (4 R_s)` (Ohm's law, [textbook]). `G_BD` grows monotonically, so
/// the sampled power rises strictly up to its peak and falls after it. The
/// analytic peak lies between the samples either side of the sampled one.
///
/// Two closed-form checks, with no fitted tolerance. (a) The sampled power
/// equals `V^2 G_k / (1 + G_k R_s)^2` at the sampled `G_k`. (b) Since
/// `P(x) = P(1/x)` with `x = G R_s`, the gap to the true peak satisfies
/// `1 - P_k / P_max <= ((s - 1) / (s + 1))^2`, `s = sqrt(G_{k+1} / G_{k-1})`,
/// because the peak is bracketed by the neighbours of the sampled maximum.
/// The `G` step near the peak is about 18 % for `R_s` = 5e4, so the gap is
/// set by where the samples fall, not by the circuit.
#[test]
fn series_resistor_spot_power_peaks_at_the_matched_load() {
    let v = 2.0;
    for r_s in [5e4, 1e5, 2e5] {
        let (tr, f) = series_run(v, r_s);
        let pw: Vec<f64> = tr.samples.iter().map(|s| s.v_spot * s.i_bd).collect();
        let k = argmax(&pw);
        assert!(k > 0 && k < pw.len() - 1, "R_s {r_s}: peak at {k}");
        assert!(pw[..=k].windows(2).all(|w| w[1] > w[0]), "R_s {r_s}");
        assert!(pw[k..].windows(2).all(|w| w[1] < w[0]), "R_s {r_s}");
        let p_max = v * v / (4.0 * r_s);
        assert!(pw[k] <= p_max * (1.0 + 1e-9), "R_s {r_s}");
        let g_peak = 1.0 / r_s;
        let (g_lo, g_k, g_hi) = (
            tr.samples[k - 1].g_bd,
            tr.samples[k].g_bd,
            tr.samples[k + 1].g_bd,
        );
        assert!(
            g_lo < g_peak && g_peak < g_hi,
            "R_s {r_s}: G = 1 / R_s not bracketed by the samples around the peak"
        );
        // (a) the matched-load formula at the sampled G.
        let p_k = v * v * g_k / (1.0 + g_k * r_s).powi(2);
        assert!(rel(pw[k], p_k) < 1e-6, "R_s {r_s}: {} vs {p_k}", pw[k]);
        // (b) the gap to the true peak is bounded by the bracket.
        let s = (g_hi / g_lo).sqrt();
        let bound = ((s - 1.0) / (s + 1.0)).powi(2);
        let gap = 1.0 - pw[k] / p_max;
        assert!(gap <= bound, "R_s {r_s}: gap {gap} > bound {bound}");
        // The stop is after the peak: growth stops on the falling side.
        assert!(f.index > k, "R_s {r_s}: stop {} before peak {k}", f.index);
    }
}

/// Under a current clamp, M4's terminal current is `I_c` at every sample of
/// the trajectory, not only at the stop (#24 review, item 2). The tolerance
/// is the solver's: `StackIv`'s current drive is solved to a relative
/// residual of about 1e-6, so the 1e-9 first asked for is not reachable.
#[test]
fn clamped_trajectory_carries_the_clamp_current_at_every_sample() {
    for i_c in [8e-6, 6e-6, 4e-6] {
        let (tr, f, i_total) = clamp_run(i_c);
        assert!(f.index > 0, "I_c {i_c}: grows before stopping");
        assert_eq!(i_total.len(), tr.samples.len());
        for (k, &i) in i_total.iter().enumerate() {
            assert!(rel(i, i_c) < 1e-6, "I_c {i_c}, sample {k}: {i}");
        }
    }
}

/// Final resistance against compliance, compared with the literature note.
///
/// `docs/literature/m5-compliance-trend.md` records the published direction:
/// a lower current limit leaves a less conductive breakdown spot (Stathis
/// 2002, gate oxides, qualitative) and, for the controlled breakdown of a
/// resistive-switching cell, `R = V_C / I_C` with `V_C` roughly constant
/// (Ielmini 2016). Only the direction is asserted, under both a clamp
/// (`I_c` 8, 6, 4 uA) and a series resistor (`I_inf = V / R_s` 40, 20,
/// 10 uA). The functional form is not: the gate-oxide source gives none, and
/// the resistive-switching form is for a different device. This re-runs the
/// #24 sweeps; a disagreement would be reported on #24, not patched here.
#[test]
fn lower_compliance_gives_higher_final_resistance_as_published() {
    let clamp: Vec<f64> = [8e-6, 6e-6, 4e-6]
        .iter()
        .map(|&i_c| {
            let (_, f, _) = clamp_run(i_c);
            assert!(f.index > 0 && f.is_ohmic(), "I_c {i_c}");
            f.r_spot
        })
        .collect();
    assert!(clamp.windows(2).all(|w| w[1] > w[0]), "{clamp:?}");
    let series: Vec<f64> = [5e4, 1e5, 2e5]
        .iter()
        .map(|&r_s| {
            let (_, f) = series_run(2.0, r_s);
            assert!(f.index > 0 && f.is_ohmic(), "R_s {r_s}");
            f.r_spot
        })
        .collect();
    assert!(series.windows(2).all(|w| w[1] > w[0]), "{series:?}");
}

// ---------------------------------------------------------------------------
// Provenance audit
// ---------------------------------------------------------------------------

const PROVENANCE: &str = include_str!("../../../docs/data-provenance.md");

/// Split a table line into trimmed cells; pipes inside backticks or escaped
/// as `\|` do not split (as `tests/provenance_table.rs`).
fn cells(line: &str) -> Vec<String> {
    let line = line.trim();
    let inner = line.strip_prefix('|').unwrap_or(line);
    let inner = inner.strip_suffix('|').unwrap_or(inner);
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut in_code = false;
    let mut chars = inner.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '\\' if chars.peek() == Some(&'|') => {
                cur.push('|');
                chars.next();
            }
            '`' => {
                in_code = !in_code;
                cur.push(c);
            }
            '|' if !in_code => out.push(std::mem::take(&mut cur).trim().to_string()),
            _ => cur.push(c),
        }
    }
    out.push(cur.trim().to_string());
    out
}

/// One row of the main table.
struct Row {
    name: String,
    where_used: String,
    source: String,
}

/// The rows of the table headed `| Name | Value | Unit | Where used | Source
/// | Uncertainty | Notes |`.
fn rows(doc: &str) -> Vec<Row> {
    const HEADER: &str = "| Name | Value | Unit | Where used | Source | Uncertainty | Notes |";
    doc.lines()
        .skip_while(|l| l.trim() != HEADER)
        .skip(2)
        .take_while(|l| l.trim_start().starts_with('|'))
        .map(|l| {
            let c = cells(l);
            Row {
                name: c[0].clone(),
                where_used: c.get(3).cloned().unwrap_or_default(),
                source: c.get(4).cloned().unwrap_or_default(),
            }
        })
        .collect()
}

/// How the Source cell of an M5 row must read.
#[derive(Clone, Copy)]
enum Kind {
    /// `assumed: <reason>`.
    Assumed,
    /// A citation that contains this key.
    Cited(&'static str),
}

/// Each M5 symbol of `docs/design/m5-thermal.md` section 7 that needs a row:
/// the symbol, a text its row's Name cell contains, and how its Source reads.
/// `G_S`, `G_P`, `I_fail`, `eps` and `t_obs` are inputs and need none (note
/// section 7). The four film conductivities are Palumbo et al. 2014, Table I.
const M5_SYMBOLS: [(&str, &str, Kind); 13] = [
    ("kappa (Al2O3)", "`KAPPA_AL2O3`", Kind::Cited(PALUMBO_2014)),
    ("kappa (Si3N4)", "`KAPPA_SI3N4`", Kind::Cited(PALUMBO_2014)),
    ("kappa (HfO2)", "`KAPPA_HFO2`", Kind::Cited(PALUMBO_2014)),
    ("kappa (SiO2)", "`KAPPA_SIO2`", Kind::Cited(PALUMBO_2014)),
    ("kappa_el", "`kappa_el`", Kind::Assumed),
    ("b", "outer radius `b`", Kind::Assumed),
    ("C_th", "`C_th`", Kind::Assumed),
    ("f1", "`f1`", Kind::Assumed),
    ("f2", "`f2`", Kind::Assumed),
    ("D0", "`D0`", Kind::Assumed),
    ("E_a", "`E_a`", Kind::Assumed),
    ("T_melt", "`T_melt`", Kind::Assumed),
    ("I_run", "`I_run`", Kind::Assumed),
];

/// Files whose use makes a row an M5 row.
const M5_FILES: [&str; 5] = [
    "thermal.rs",
    "growth.rs",
    "compliance.rs",
    "growth_determinism.rs",
    "m5_published_trends.rs",
];

/// Each reference trend or closed form this file asserts, by the Name of its
/// row.
const M5_TRENDS: [&str; 5] = [
    "M5 trend: growth rate against film thermal conductivity",
    "M5 trend: growth rate against spot temperature and spot voltage",
    "M5 trend: residual time against stress voltage",
    "M5 trend: final spot resistance against compliance current",
    "M5 trend: matched-load maximum of the spot power",
];

/// Closed and commercial simulators (`CONTRIBUTING.md`, Tier C), by name.
/// No Source cell may name one: their output is never a source.
const SIMULATOR_DENYLIST: [&str; 6] = [
    "sentaurus",
    "silvaco",
    "ginestra",
    "comsol",
    "synopsys",
    "applied materials",
];

/// Every problem the audit finds, each naming its symbol, trend or row.
fn audit(doc: &str) -> Vec<String> {
    let rows = rows(doc);
    let mut errs = Vec::new();
    if rows.is_empty() {
        errs.push("no rows under the main table header".to_string());
    }
    for (symbol, needle, kind) in M5_SYMBOLS {
        let found: Vec<&Row> = rows
            .iter()
            .filter(|r| {
                r.name.contains(needle) && M5_FILES.iter().any(|f| r.where_used.contains(f))
            })
            .collect();
        if found.is_empty() {
            errs.push(format!("{symbol}: no M5 row whose Name contains {needle}"));
        }
        for r in found {
            match kind {
                Kind::Assumed if !r.source.starts_with("assumed:") => errs.push(format!(
                    "{symbol}: row {:?} is assumed but its Source does not start with `assumed:`",
                    r.name
                )),
                Kind::Cited(key) if !r.source.contains(key) => {
                    errs.push(format!("{symbol}: row {:?} does not cite {key}", r.name))
                }
                _ => {}
            }
        }
    }
    for trend in M5_TRENDS {
        if !rows.iter().any(|r| r.name.starts_with(trend)) {
            errs.push(format!("{trend}: no row"));
        }
    }
    for r in &rows {
        let s = r.source.to_lowercase();
        if s.starts_with("assumed") && !s.starts_with("assumed:") {
            errs.push(format!("row {:?}: write `assumed: <reason>`", r.name));
        }
        for sim in SIMULATOR_DENYLIST {
            if s.contains(sim) {
                errs.push(format!(
                    "row {:?}: Source names the simulator {sim:?}",
                    r.name
                ));
            }
        }
    }
    errs
}

/// The M5 provenance audit: every section-7 symbol and every reference trend
/// of this file has a row, assumed rows say `assumed:`, and no Source cell
/// names a simulator.
#[test]
fn m5_parameters_and_reference_trends_have_provenance_rows() {
    let errs = audit(PROVENANCE);
    assert!(
        errs.is_empty(),
        "docs/data-provenance.md M5 audit:\n{}",
        errs.join("\n")
    );
}

/// The audit is not vacuous: removing a row, mis-marking an assumed row or
/// naming a simulator each fails it, with the symbol or row named.
#[test]
fn audit_detects_a_missing_row_an_unmarked_assumption_and_a_simulator() {
    let row = |prefix: &str| {
        PROVENANCE
            .lines()
            .find(|l| l.starts_with(prefix))
            .unwrap_or_else(|| panic!("no row starting {prefix:?}"))
    };
    let flags = row("| `ValidityLimits` test values");
    let errs = audit(&PROVENANCE.replacen(&format!("{flags}\n"), "", 1));
    assert!(errs.iter().any(|e| e.starts_with("T_melt:")), "{errs:?}");
    assert!(errs.iter().any(|e| e.starts_with("I_run:")), "{errs:?}");

    let trend = row("| M5 trend: residual time against stress voltage");
    let errs = audit(&PROVENANCE.replacen(&format!("{trend}\n"), "", 1));
    assert!(
        errs.iter()
            .any(|e| e.starts_with("M5 trend: residual time against stress voltage")),
        "{errs:?}"
    );

    let heat = row("| `HEAT_CAPACITY_ASSUMED`");
    let unmarked = heat.replacen("| assumed:", "| assumed", 1);
    assert_ne!(unmarked, heat);
    let errs = audit(&PROVENANCE.replacen(heat, &unmarked, 1));
    assert!(errs.iter().any(|e| e.starts_with("C_th:")), "{errs:?}");

    let kappa = row("| `KAPPA_HFO2`");
    let sim = kappa.replacen("| F. Palumbo", "| Ginestra run, F. Palumbo", 1);
    assert_ne!(sim, kappa);
    let errs = audit(&PROVENANCE.replacen(kappa, &sim, 1));
    assert!(errs.iter().any(|e| e.contains("ginestra")), "{errs:?}");
}

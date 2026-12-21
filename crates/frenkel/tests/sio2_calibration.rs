//! M11 clause (c), restricted calibration study on measured data (#343):
//! the 2.67 nm SiO2 `T_63(V_G)` of Wu et al. 2002, digitized from Fig. 4 of
//! doi:10.1109/TED.2002.805606 (`docs/validation/sio2-calibration.md`).
//!
//! What is and is not done here:
//!
//! - **Digitized data.** [`TABLE`] holds the 17 plotted `T_63` symbols of Fig. 4
//!   (four capacitor areas, 140 °C, constant-voltage stress, first breakdown
//!   soft or hard), read from the embedded 1-bit figure by
//!   `scripts/sio2-wu2002-fig4-extract.py` in both panels; the two panels are
//!   independent readings of the same symbols. They are *digitized values*,
//!   not numbers printed by the paper. Sample counts per `T_63` are "at least
//!   40" (section II); no per-device times and no censoring are available.
//! - **Baseline.** One run of the existing [`PowerLaw`] at `lambda_ref = 1`
//!   (`LAMBDA_REF`, still `assumed` in production) on a fixed lattice under
//!   constant voltage gives the law of `S`, the time at unit rate, as a
//!   Weibull `(beta_sim, eta_sim)`. Under constant stress `t_BD = S / lambda_ref`
//!   (`docs/design/m11-calibration.md` section 2), checked here per sample for
//!   this law.
//! - **Fit.** Only the time scale: `lambda_hat` is the geometric mean of
//!   `S_63(V) / T_63,meas(V)` over a declared calibration subset of one series;
//!   distinct voltage points of the same series are held out.
//! - **Not done.** No production constant changes, `time_calibrated` stays
//!   false, no preset, no claim of independent replication (one database, one
//!   figure), no sub-millisecond or hard-breakdown validity.
//!
//! Geometry is `assumed`: a percolation cell size is not adopted by M1
//! (`docs/validation/percolation.md`, Summary). `A0` is chosen so that two
//! layers are exactly the 2.67 nm oxide; the lateral size is a runtime choice,
//! and the patch is scaled to the device area by Poisson weakest-link scaling
//!   `eta(A2) = eta(A1) (A1/A2)^(1/beta)` (Wu et al. 2002, Eq. (1)), which the
//! area scaling of the same paper supports. The held-out residuals do not
//! depend on the area step.

mod common;

use common::lattice_with;
use frenkel::integrator::{run, Problem, SampleResult};
use frenkel::kinetics::power_law::{PowerLaw, N_REF, V_REF};
use frenkel::kinetics::{Drive, GenerationRate};
use frenkel::lattice::NeighbourRule;
use frenkel::stats::weibull;
use frenkel::stress::ConstantVoltage;

/// Oxide thickness of the Fig. 4 capacitors, m (Wu et al. 2002, Fig. 4 caption).
const T_OX: f64 = 2.67e-9;
/// Stress temperature, K (140 °C, section II).
const T_STRESS: f64 = 413.15;
/// Percolation cell edge, m. Assumed: two layers span `T_OX`.
const A0: f64 = T_OX / 2.0;
const LAYERS: u32 = 2;
/// Columns per side of the simulated patch. Assumed: a runtime choice.
const SIDE: u32 = 749;
/// Samples of the reference run (the law of `S`) and its seed.
const REF_SAMPLES: u64 = 2000;
const REF_SEED: u64 = 2026_1203;
/// Samples of the per-voltage time-change check.
const CHECK_SAMPLES: u64 = 32;

/// Capacitor areas of Fig. 4, cm^2 (legend; Fig. 5 caption).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Area {
    /// Filled circle.
    FilledCircle,
    /// Open circle.
    OpenCircle,
    /// Filled square.
    FilledSquare,
    /// Open square.
    OpenSquare,
}

impl Area {
    const ALL: [Self; 4] = [
        Self::FilledCircle,
        Self::OpenCircle,
        Self::FilledSquare,
        Self::OpenSquare,
    ];

    fn cm2(self) -> f64 {
        match self {
            Self::FilledCircle => 1.0e-2,
            Self::OpenCircle => 1.0e-4,
            Self::FilledSquare => 2.5e-7,
            Self::OpenSquare => 1.0e-8,
        }
    }

    fn name(self) -> &'static str {
        match self {
            Self::FilledCircle => "filled circle",
            Self::OpenCircle => "open circle",
            Self::FilledSquare => "filled square",
            Self::OpenSquare => "open square",
        }
    }
}

/// The 17 digitized symbols: area, `V_G` (V), `log10 T_63 / s` read in panel (a)
/// (semi-log) and in panel (b) (log-log). Digitized (±0.04 decades between the
/// two panels); see `docs/validation/sio2-calibration.md` section 2.
const TABLE: [(Area, f64, f64, f64); 17] = [
    (Area::FilledCircle, 3.45, 4.278, 4.295),
    (Area::FilledCircle, 3.60, 3.310, 3.312),
    (Area::FilledCircle, 3.80, 2.418, 2.411),
    (Area::FilledCircle, 4.00, 1.488, 1.483),
    (Area::OpenCircle, 3.60, 4.661, 4.650),
    (Area::OpenCircle, 3.80, 3.545, 3.553),
    (Area::OpenCircle, 4.00, 2.462, 2.428),
    (Area::OpenCircle, 4.20, 1.609, 1.608),
    (Area::FilledSquare, 4.00, 4.076, 4.066),
    (Area::FilledSquare, 4.20, 3.119, 3.110),
    (Area::FilledSquare, 4.40, 2.276, 2.258),
    (Area::FilledSquare, 4.60, 1.428, 1.433),
    (Area::OpenSquare, 4.20, 4.071, 4.066),
    (Area::OpenSquare, 4.40, 3.124, 3.116),
    (Area::OpenSquare, 4.60, 2.254, 2.253),
    (Area::OpenSquare, 4.80, 1.521, 1.532),
    (Area::OpenSquare, 5.00, 0.843, 0.844),
];

/// The series calibrated: the smallest area, five points over 3.2 decades.
const FIT_SERIES: Area = Area::OpenSquare;
/// Calibration subset, V. Declared before the held-out result is judged.
const CALIBRATION_V: [f64; 2] = [4.20, 4.40];
/// Held-out subset, V.
const HELD_OUT_V: [f64; 3] = [4.60, 4.80, 5.00];
/// Predeclared acceptance criterion for a held-out time: 0.30 decades (about
/// a factor of two), allowing for measurement, digitization and a fixed exponent.
/// The sensitivity estimate in section 5 of the validation note is 0.36 decades.
const HELD_OUT_TOL: f64 = 0.30;

/// `t_BD` of `count` samples of the production law at `lambda_ref = 1`, constant
/// voltage `v` across the 2.67 nm oxide at 140 °C.
fn times(side: u32, v: f64, seed: u64, count: u64) -> Vec<f64> {
    let law = PowerLaw::new(T_OX).unwrap();
    let stress = ConstantVoltage::new(v, T_OX, T_STRESS);
    let lattice = lattice_with(A0, side, LAYERS);
    let p = Problem::new(lattice, NeighbourRule::Face, &law, &stress).unwrap();
    run(&p, seed, 0, count)
        .unwrap()
        .iter()
        .map(|r: &SampleResult| r.t_bd.expect("constant stress always breaks down"))
        .collect()
}

/// Mean `log10 T_63` of the two panels for `(area, v)`.
fn measured(area: Area, v: f64) -> f64 {
    let row = TABLE
        .iter()
        .find(|r| r.0 == area && (r.1 - v).abs() < 0.05)
        .unwrap_or_else(|| panic!("no digitized point at {area:?} {v} V"));
    (row.2 + row.3) / 2.0
}

#[test]
fn lambda_ref_is_a_pure_time_scale_for_the_power_law_under_constant_voltage() {
    let base = times(SIDE, V_REF.value(), 7, CHECK_SAMPLES);
    for v in [4.2, 5.0] {
        let scaled = times(SIDE, v, 7, CHECK_SAMPLES);
        let factor = (v / V_REF.value()).powf(N_REF.value());
        for (a, b) in base.iter().zip(&scaled) {
            assert!(
                common::rel(factor * b, *a) < 1e-9,
                "V = {v}: AF(V)*t(V) = {} vs t(V_ref) = {a}",
                factor * b
            );
        }
    }
}

#[test]
fn every_digitized_point_lies_in_the_laws_validity_range() {
    let law = PowerLaw::new(T_OX).unwrap();
    for (area, v, _, _) in TABLE {
        let drive = Drive::new(T_STRESS).with_voltage(v);
        assert!(law.validity().check(&drive).is_empty(), "{area:?} at {v} V");
    }
}

/// The study: the reference fit, the fitted time scale of the 1e-8 cm^2 device
/// (scaled from the patch by the weakest-link law), the held-out
/// `log10(T_63,meas / T_63,pred)` of the fitted series, and the same residual
/// for every other digitized point (not part of the fit; the area step from the
/// device to the other capacitors is the model's weakest-link law with
/// `beta_sim`).
struct Study {
    fit: weibull::WeibullFit,
    lambda_patch: f64,
    lambda_device: f64,
    area_step: f64,
    held_out: Vec<f64>,
    cross: Vec<(Area, f64, f64)>,
}

fn study(side: u32) -> Study {
    let law = PowerLaw::new(T_OX).unwrap();
    let samples = times(side, V_REF.value(), REF_SEED, REF_SAMPLES);
    let fit = weibull::fit(&samples, &[]).unwrap();
    let patch_area = (f64::from(side) * A0).powi(2);
    let device_area = FIT_SERIES.cm2() * 1.0e-4;
    // Every unit-rate time starts from the Weibull fit on the simulated patch.
    let s63 = |area: Area, v: f64| {
        let area_ratio = area.cm2() * 1.0e-4 / patch_area;
        let eta = fit.distribution().scaled_to_area(area_ratio).unwrap().eta;
        eta / law.acceleration_factor(v, T_STRESS)
    };
    let ln_lambda: Vec<f64> = CALIBRATION_V
        .iter()
        .map(|&v| (s63(FIT_SERIES, v) / 10f64.powf(measured(FIT_SERIES, v))).ln())
        .collect();
    let lambda_hat = (ln_lambda.iter().sum::<f64>() / ln_lambda.len() as f64).exp();
    let area_step = (device_area / patch_area).powf(1.0 / fit.beta);
    let predict = |area, v| (s63(area, v) / lambda_hat).log10();
    let held_out = HELD_OUT_V
        .iter()
        .map(|&v| measured(FIT_SERIES, v) - predict(FIT_SERIES, v))
        .collect();
    let cross = TABLE
        .iter()
        .filter(|r| r.0 != FIT_SERIES)
        .map(|&(area, v, _, _)| (area, v, measured(area, v) - predict(area, v)))
        .collect();
    Study {
        fit,
        lambda_patch: lambda_hat * area_step,
        lambda_device: lambda_hat,
        area_step,
        held_out,
        cross,
    }
}

#[test]
fn held_out_device_residuals_match_on_a_32_column_patch() {
    let small_patch = study(32);
    // Section 4 reports 1.47e-8 on this patch after scaling to the device area.
    assert!((small_patch.lambda_device / 1.47e-8 - 1.0).abs() < 0.01);
    for (residual, expected) in small_patch.held_out.iter().zip([-0.047, 0.039, 0.136]) {
        assert!(
            (residual - expected).abs() < 0.001,
            "{residual} vs {expected}"
        );
    }
}

#[test]
fn held_out_points_are_reported_against_the_declared_tolerance() {
    let s = study(SIDE);
    let fit = &s.fit;
    println!();
    println!("reference run: side {SIDE} x {LAYERS} layers, a0 = {:.3} nm, area {:.3e} m^2, {REF_SAMPLES} samples, seed {REF_SEED}", A0 * 1.0e9, (f64::from(SIDE) * A0).powi(2));
    println!(
        "beta_sim = {:.3} [{:.3}, {:.3}], eta_sim = {:.4e} s [{:.4e}, {:.4e}] (lambda_ref = 1, V_ref = {} V, {} K)",
        fit.beta, fit.beta_bounds.lower, fit.beta_bounds.upper, fit.eta, fit.eta_bounds.lower, fit.eta_bounds.upper, V_REF.value(), T_STRESS
    );
    println!("lambda_hat (patch) = {:.4e} 1/s; area step (A_dev/A_patch)^(1/beta_sim) = {:.3}; lambda_hat (device, {:.0e} cm^2) = {:.4e} 1/s", s.lambda_patch, s.area_step, FIT_SERIES.cm2(), s.lambda_device);
    println!("calibration subset (fit): {CALIBRATION_V:?} V");
    println!("held-out subset: {HELD_OUT_V:?} V, tolerance +/-{HELD_OUT_TOL:.2} decades");
    let mut worst = 0.0_f64;
    for (&v, r) in HELD_OUT_V.iter().zip(&s.held_out) {
        worst = worst.max(r.abs());
        println!(
            "  V = {v:.2} V: log10 T63 meas = {:.3}, pred = {:.3}, residual = {r:+.3} decades (factor {:.2})",
            measured(FIT_SERIES, v),
            measured(FIT_SERIES, v) - r,
            10f64.powf(*r)
        );
    }
    let verdict = worst <= HELD_OUT_TOL;
    println!(
        "held-out verdict: {} (|residual| max {worst:.3} decades)",
        if verdict {
            "within tolerance"
        } else {
            "OUTSIDE tolerance"
        }
    );
    println!("other series with the same lambda_hat and the model's area law (not fitted):");
    let mut worst_cross = 0.0_f64;
    for (area, v, r) in &s.cross {
        worst_cross = worst_cross.max(r.abs());
        println!(
            "  {:<13} {v:.2} V: log10 T63 meas = {:.3}, pred = {:.3}, residual = {r:+.3} decades",
            area.name(),
            measured(*area, *v),
            measured(*area, *v) - r
        );
    }
    println!("cross-series |residual| max {worst_cross:.3} decades");
    // Pinned outcome of the study, so a change of geometry, seed or table is seen.
    assert_eq!(verdict, HELD_OUT_VERDICT, "held-out verdict changed");
    assert!(
        (s.lambda_device.ln() - LAMBDA_DEVICE_LN).abs() < 0.02,
        "lambda_hat(device) = {:.4e}",
        s.lambda_device
    );
    assert!(
        (fit.beta - BETA_SIM).abs() < 0.02,
        "beta_sim = {}",
        fit.beta
    );
    assert!(
        (worst_cross - CROSS_WORST).abs() < 0.03,
        "cross-series worst residual {worst_cross:.3}"
    );
}

/// Outcome pinned on 2026-12-21 at the constants above (see the validation note):
/// the held-out points meet the tolerance, `beta_sim` is about 2, the fitted time
/// scale of the 1e-8 cm^2 device is `exp(-18.067)` 1/s, and the other three areas
/// are over-predicted by 0.17 to `CROSS_WORST` decades (the model's area law is
/// shallower than the measured slope of 1.64).
const HELD_OUT_VERDICT: bool = true;
const BETA_SIM: f64 = 1.985;
const LAMBDA_DEVICE_LN: f64 = -18.0668;
const CROSS_WORST: f64 = 0.650;

#[test]
fn the_table_is_the_full_figure() {
    assert_eq!(TABLE.len(), 17);
    for area in Area::ALL {
        assert!(
            TABLE.iter().filter(|r| r.0 == area).count() >= 4,
            "{area:?}"
        );
    }
    // The two panels agree to within 0.04 decades (the extraction uncertainty).
    for (_, _, a, b) in TABLE {
        assert!((a - b).abs() < 0.04, "{a} vs {b}");
    }
}

//! The inter-conductor dielectric presets (#374): the numbers of
//! `docs/reports/m8-interconductor.md`.
//!
//! The dielectric is dense CVD SiCOH between Cu lines 0.1 µm apart, the law
//! is the √E law of #372 on the constants of F. Chen et al., IEEE Int.
//! Reliability Physics Symp. Proc. 2006, p. 46, doi:10.1109/RELPHY.2006.251190
//! (**[read]**), and the test geometry is in `common/interconductor.rs`. The
//! measured values are figure-read check values of the two inter-conductor
//! papers of #372, with rows in `docs/data-provenance.md`:
//!
//! - Chen et al., Fig. 1 (p. 47): the Weibull plots of the comb-comb
//!   structure at 150 °C at 4.0 to 5.5 MV/cm. The time axis carries no tick
//!   label (arbitrary units), so the figure gives slopes and the positions of
//!   the 63.2 % times relative to one another, not an absolute time.
//! - Chen et al., Table 2 (p. 50): average failure times at 5.0 MV/cm, the
//!   paper's only absolute lifetimes; no slope.
//! - N. Suzumura et al., IEEE Int. Reliability Physics Symp. Proc. 2006,
//!   p. 484, doi:10.1109/RELPHY.2006.251266 (**[read]**), Fig. 7(a) (p. 486):
//!   the Weibull plots of their Structure A (FSG with a SiN cap) at 250 °C,
//!   in arbitrary units.
//!
//! No read source gives the absolute 63.2 % time and the slope of one
//! distribution, so the criterion "reproduced in `t_63` and Weibull slope"
//! is reported as not met and the three partial comparisons are reported
//! apart (the report, section 4). `lambda_ref` is a pure time scale and is
//! normalised to the dataset in each comparison that needs an absolute time.

mod common;
#[path = "common/interconductor.rs"]
mod interconductor;

use frenkel::integrator::{self, ConstantStress, Problem};
use frenkel::kinetics::{Drive, GenerationRate};
use frenkel::lattice::NeighbourRule;
use frenkel::stats::weibull::fit;
use interconductor::*;

/// Chen et al. 2006, Fig. 1 (p. 47): the Weibull slope of each field, the
/// least-squares slope of the plotted markers (test check values).
const CHEN_FIG1_SLOPES: [f64; 5] = [1.48, 1.16, 1.43, 1.74, 1.08];
/// The fields of Fig. 1, in MV/cm: 40 to 55 V over the 0.1 µm spacing.
const CHEN_FIG1_FIELDS_MV_CM: [f64; 5] = [4.0, 4.5, 5.0, 5.25, 5.5];
/// Chen et al. 2006, Fig. 1: log10 of the 63.2 % time of each Weibull line
/// in the figure's arbitrary time unit, where the line crosses the 63.2 %
/// level (test check values). Only differences are meaningful.
const CHEN_FIG1_T63: [f64; 5] = [8.98, 7.46, 6.46, 5.83, 5.34];
/// Suzumura et al. 2006, Fig. 7(a) (p. 486): the Weibull slope at each
/// field, 0.63 to 3.13 MV/cm (test check values), and the `m = 1.51` the
/// figure prints.
const SUZUMURA_FIG7A_SLOPES: [f64; 5] = [1.16, 1.28, 1.58, 1.91, 1.88];
const SUZUMURA_FIG7A_M: f64 = 1.51;
/// Chen et al. 2006, Table 2 (p. 50): the average failure time at 5.0 MV/cm
/// at 125, 150 and 175 °C, with the temperature in K.
const CHEN_TABLE_2: [(f64, f64); 3] = [(398.15, 6.08e5), (423.15, 2.49e5), (448.15, 1.25e5)];
/// The stated factor of the Table 2 comparison: an average failure time is
/// reproduced when simulated and observed agree within it.
const TABLE_2_FACTOR: f64 = 1.25;
/// The stated factor of the Fig. 1 field-dependence comparison.
const FIG_1_FACTOR: f64 = 2.0;

/// The times to breakdown of `SAMPLES` samples of a gap `across` cells
/// across and `SLOPE_SIDE x SLOPE_SIDE` columns, under constant `field` and
/// `temperature`.
fn times(across: u32, law: &dyn GenerationRate, field: f64, temperature: f64) -> Vec<f64> {
    let stress = ConstantStress(Drive::new(temperature).with_field(field)).until(f64::INFINITY);
    let problem = Problem::new(
        slab(SLOPE_SIDE, SLOPE_SIDE, across),
        NeighbourRule::Face,
        law,
        &stress,
    )
    .unwrap();
    integrator::run(&problem, SEED, 0, PRESET_SAMPLES)
        .unwrap()
        .into_iter()
        .map(|r| r.t_bd.expect("no end time: every sample breaks down"))
        .collect()
}

fn mean(t: &[f64]) -> f64 {
    t.iter().sum::<f64>() / t.len() as f64
}

fn drive(field: f64, temperature: f64) -> Drive {
    Drive::new(temperature).with_field(field)
}

/// `AF(from -> to)`: the rate at `from` over the rate at `to`, both at
/// `temperature`. For a separable law under constant stress the times to
/// breakdown scale by exactly this.
fn af(law: &dyn GenerationRate, from: f64, to: f64, temperature: f64) -> f64 {
    law.rate(&drive(from, temperature)) / law.rate(&drive(to, temperature))
}

fn mv_cm(v: f64) -> f64 {
    v * 1.0e8
}

#[test]
fn the_slope_of_the_uniform_gap_increases_with_the_cells_across() {
    let law = preset_law();
    // (Cells across the uniform gap, fitted slope in report section 4.1).
    let report = [
        (1, 1.004),
        (2, 1.949),
        (3, 2.930),
        (4, 3.848),
        (100, 17.413),
    ];
    let beta = report.map(|(across, expected)| {
        let f = fit(&times(across, &law, E_REF, T_REF), &[]).unwrap();
        println!(
            "across {across}: beta {:.3} [{:.3}, {:.3}], eta {:.4} s",
            f.beta, f.beta_bounds.lower, f.beta_bounds.upper, f.eta
        );
        assert!(
            (f.beta - expected).abs() < 0.01,
            "{across} cells: report says {expected}, got {}",
            f.beta
        );
        f.beta
    });
    // The measured slopes lie between the fits for one and two cells
    // across in this uniform 12 x 12 geometry.
    let measured: Vec<f64> = CHEN_FIG1_SLOPES
        .iter()
        .chain(&SUZUMURA_FIG7A_SLOPES)
        .copied()
        .chain([SUZUMURA_FIG7A_M])
        .collect();
    assert!(
        measured.iter().all(|&m| beta[0] < m && m < beta[1]),
        "{measured:?}"
    );
    // At the reference condition every candidate law has the same rate, so
    // the same seed gives the same sample bit for bit: the slope and the
    // 63.2 % time there are the lattice's, and the laws differ only in how
    // they leave the reference condition.
    let reference = times(4, &law, E_REF, T_REF);
    assert_eq!(reference, times(4, &chen_model_law(), E_REF, T_REF));
    assert_eq!(reference, times(4, &chen_fig4_law(), E_REF, T_REF));
    assert_eq!(reference, times(4, &poole_frenkel_form(), E_REF, T_REF));
    assert_eq!(reference, times(4, &lloyd_fig3_law(), E_REF, T_REF));
}

#[test]
fn chen_2006_table_2_average_failure_times_select_the_fig_3_fit() {
    // Normalisation fitted to the dataset: `lambda_ref` is chosen so that
    // the mean of the simulated times at 150 °C is Table 2's average failure
    // time there. The same `lambda_ref` then gives the other temperatures.
    let means_of = |law: &dyn GenerationRate| -> [f64; 3] {
        let m: Vec<f64> = CHEN_TABLE_2
            .iter()
            .map(|&(t, _)| mean(&times(4, law, E_REF, t)))
            .collect();
        [m[0], m[1], m[2]]
    };
    let fit_means = means_of(&preset_law());
    let normalised = |sim: [f64; 3]| -> [f64; 2] {
        let lambda_ref = sim[1] / CHEN_TABLE_2[1].1;
        [
            sim[0] / lambda_ref / CHEN_TABLE_2[0].1,
            sim[2] / lambda_ref / CHEN_TABLE_2[2].1,
        ]
    };
    let ratios = normalised(fit_means);
    println!("Table 2 ratios, Fig. 3 fit: {ratios:?}");
    for r in ratios {
        assert!(
            r < TABLE_2_FACTOR && 1.0 / r < TABLE_2_FACTOR,
            "ratio {r} lies outside a factor of {TABLE_2_FACTOR}"
        );
    }
    assert!((ratios[0] - 1.04).abs() < 0.01 && (ratios[1] - 0.87).abs() < 0.01);
    // The other two coefficients of Chen et al. give a steeper temperature
    // dependence than Table 2 shows: the 175 °C average failure time is
    // reproduced no better than a factor of 2.6 (Fig. 4) and of 4.3 (the
    // model coefficient).
    let fig4 = normalised(means_of(&chen_fig4_law()));
    let model = normalised(means_of(&chen_model_law()));
    println!("Table 2 ratios, Fig. 4 gamma: {fig4:?}; model coefficient: {model:?}");
    // `off` is the larger of the two ratios' distances from 1, as a factor.
    let off = |r: [f64; 2]| r.iter().map(|&x| x.max(1.0 / x)).fold(0.0_f64, f64::max);
    assert!(off(fig4) > 2.0 && (fig4[0] - 2.65).abs() < 0.05, "{fig4:?}");
    assert!(
        off(model) > 4.0 && (model[0] - 4.56).abs() < 0.05,
        "{model:?}"
    );
}

#[test]
fn chen_2006_fig_1_field_dependence_selects_the_fig_3_fit() {
    // Measured: the 63.2 % time moves by this many decades from 4.0 to
    // 5.5 MV/cm at 150 °C (Fig. 1, arbitrary time unit).
    let measured_decades = CHEN_FIG1_T63[0] - CHEN_FIG1_T63[4];
    assert!((measured_decades - 3.64).abs() < 0.01);
    let measured = 10.0f64.powf(measured_decades);
    let [low, high] = [
        mv_cm(CHEN_FIG1_FIELDS_MV_CM[0]),
        mv_cm(CHEN_FIG1_FIELDS_MV_CM[4]),
    ];
    let laws: [(&str, Box<dyn GenerationRate>); 4] = [
        ("Fig. 3 fit", Box::new(preset_law())),
        ("Fig. 4 gamma", Box::new(chen_fig4_law())),
        ("model coefficient", Box::new(chen_model_law())),
        ("Poole-Frenkel form", Box::new(poole_frenkel_form())),
    ];
    const EXPECTED: [f64; 4] = [2.40e3, 2.40e2, 63.1, 3.29e3];
    for ((name, law), expected) in laws.iter().zip(EXPECTED) {
        let a = af(law.as_ref(), high, low, T_REF);
        println!(
            "{name}: {a:.3} = {:.2} decades, measured / law = {:.2}",
            a.log10(),
            measured / a
        );
        assert!(
            (a / expected - 1.0).abs() < 0.02,
            "{name}: {a} against {expected}"
        );
    }
    let fit = af(&preset_law(), high, low, T_REF);
    assert!(
        measured / fit < FIG_1_FACTOR,
        "measured / law = {}",
        measured / fit
    );
    // The other routes to the coefficient are off by an order of magnitude
    // or more.
    assert!(measured / af(&chen_fig4_law(), high, low, T_REF) > 15.0);
    assert!(measured / af(&chen_model_law(), high, low, T_REF) > 60.0);
}

#[test]
fn the_candidate_laws_diverge_at_the_low_field() {
    let laws: [(&str, Box<dyn GenerationRate>); 5] = [
        ("sqrt-E, model coefficient", Box::new(chen_model_law())),
        ("sqrt-E, Fig. 4 gamma", Box::new(chen_fig4_law())),
        ("sqrt-E, Fig. 3 fit", Box::new(preset_law())),
        ("sqrt-E, Poole-Frenkel form", Box::new(poole_frenkel_form())),
        (
            "impact damage, Fig. 3 constants",
            Box::new(lloyd_fig3_law()),
        ),
    ];
    // The scale at the reference condition: the 63.2 % time of the preset
    // with its 95 % profile-likelihood bounds, for `lambda_ref` = 1 /s.
    let reference = fit(&times(4, &preset_law(), E_REF, T_REF), &[]).unwrap();
    let (eta, lo, hi) = (
        reference.eta,
        reference.eta_bounds.lower,
        reference.eta_bounds.upper,
    );
    println!(
        "reference: eta {eta:.4} [{lo:.4}, {hi:.4}] s, beta {:.3}",
        reference.beta
    );
    const EXPECTED: [f64; 5] = [9.532e7, 3.493e10, 9.381e14, 9.381e15, 1.754e33];
    let mut spread = (f64::INFINITY, 0.0f64);
    for ((name, law), &expected) in laws.iter().zip(&EXPECTED) {
        let a = af(law.as_ref(), E_REF, E_USE, T_REF);
        println!(
            "{name}: AF {a:.4e} ({:.2} decades); t63 at 0.5 MV/cm {:.3e} [{:.3e}, {:.3e}] s",
            a.log10(),
            eta * a,
            lo * a,
            hi * a
        );
        assert!(
            (a / expected - 1.0).abs() < 0.01,
            "{name}: {a} against {expected}"
        );
        spread = (spread.0.min(a), spread.1.max(a));
    }
    // One more power of E^(-1) in the lifetime is one factor E_ref / E_use.
    let ratio =
        af(&poole_frenkel_form(), E_REF, E_USE, T_REF) / af(&preset_law(), E_REF, E_USE, T_REF);
    assert!((ratio / (E_REF / E_USE) - 1.0).abs() < 1e-9);
    // The envelope: eight decades over the sqrt-E candidates with material
    // constants, twenty-five with the impact-damage illustration.
    assert!((spread.1 / spread.0).log10() > 25.0);
    // A run at the use field is the reference sample scaled by the
    // acceleration factor, and says that it is outside the paper's range.
    let law = preset_law();
    let stress = ConstantStress(drive(E_USE, T_REF)).until(f64::INFINITY);
    let problem = Problem::new(
        slab(SLOPE_SIDE, SLOPE_SIDE, 4),
        NeighbourRule::Face,
        &law,
        &stress,
    )
    .unwrap();
    let use_run = integrator::run(&problem, SEED, 0, PRESET_SAMPLES).unwrap();
    assert!(use_run.iter().all(|r| !r.out_of_range.is_empty()));
    let t: Vec<f64> = use_run.iter().map(|r| r.t_bd.unwrap()).collect();
    let use_fit = fit(&t, &[]).unwrap();
    let a = af(&law, E_REF, E_USE, T_REF);
    println!(
        "use field: eta {:.4e} s = eta_ref x {:.4e}; beta {:.3}; flagged {}",
        use_fit.eta,
        use_fit.eta / eta,
        use_fit.beta,
        use_run[0].out_of_range.len()
    );
    assert!((use_fit.eta / eta / a - 1.0).abs() < 1e-6);
    assert!((use_fit.beta / reference.beta - 1.0).abs() < 1e-6);
}

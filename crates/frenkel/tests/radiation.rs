//! Absorbed dose to a starting defect population (`frenkel::radiation`,
//! issue #399).
//!
//! The yields here are illustrative and `assumed` (`docs/data-provenance.md`).
//! No read, published data set of leakage or breakdown against dose was
//! available (`docs/literature/radiation-sio2.md`), so nothing below is a
//! comparison with measurement: the tests check the bookkeeping (zero-dose
//! identity, anneal bounds, typed refusals) and the direction that follows
//! from seeding cells (more dose, earlier breakdown).

mod common;

use frenkel::initial_defects::DefectKind;
use frenkel::integrator::{run, ConstantStress, Problem, SampleResult};
use frenkel::kinetics::one_over_e::OneOverE;
use frenkel::kinetics::{Drive, GenerationRate};
use frenkel::lattice::NeighbourRule;
use frenkel::parameter::{Parameter, Source};
use frenkel::radiation::{
    initial_defects, sio2_e0, FieldYield, LayerDose, RadiationError, Yield, YIELD_UNIT,
};
use frenkel::stats::weibull::fit;
use frenkel::testing::assert_f64_bits_identical_across_threads;

const A3: f64 = common::A0 * common::A0 * common::A0;
const KIND: DefectKind = DefectKind::NeutralTrap;

fn yield_per_gy(p_per_gy: f64) -> Yield {
    Yield::new(Parameter::new(
        p_per_gy / A3,
        YIELD_UNIT,
        Source::Assumed,
        None,
    ))
    .unwrap()
}

fn layers(n: usize, dose: f64, y: Option<&Yield>) -> Vec<LayerDose> {
    (0..n)
        .map(|_| LayerDose {
            dose_gy: dose,
            field: 0.0,
            yield_: y.cloned(),
        })
        .collect()
}

fn flatten(results: &[SampleResult]) -> Vec<f64> {
    results
        .iter()
        .flat_map(|r| {
            [
                f64::from(r.sample),
                f64::from(r.defects),
                r.last_defect.map_or(-1.0, f64::from),
                r.t_bd.unwrap_or(-1.0),
            ]
        })
        .collect()
}

#[test]
fn zero_dose_is_bit_identical_to_no_radiation_input_on_1_2_and_8_threads() {
    let lattice = common::lattice(6, 6);
    let law = OneOverE::new(1.0, 1.0e9, 5.0e9);
    let stress = ConstantStress(
        Drive::new(300.0)
            .with_field(1.0e9)
            .with_current_density(1.0),
    );
    let lambda = law.rate(&stress.0);
    let gamma = move |t: f64| lambda * t;
    let base = Problem::new(lattice, NeighbourRule::Face, &law, &stress)
        .unwrap()
        .with_cumulative(&gamma);
    let y = yield_per_gy(1.0e-3);
    // A yield, a field table, an anneal: none changes a zero dose.
    let table = FieldYield::new(vec![(0.0, 0.5), (1.0e9, 2.0)]).unwrap();
    let inputs = [
        initial_defects(KIND, &layers(6, 0.0, Some(&y)), 0.0).unwrap(),
        initial_defects(
            KIND,
            &layers(6, 0.0, Some(&y.clone().with_field(table))),
            0.4,
        )
        .unwrap(),
        initial_defects(KIND, &layers(6, 0.0, None), 0.0).unwrap(),
    ];
    for seed in [0, 1, u64::MAX] {
        let want = flatten(&run(&base, seed, 0, 64).unwrap());
        for input in &inputs {
            assert!(input.is_empty());
            let p = base.with_initial_defects(input).unwrap();
            let got = assert_f64_bits_identical_across_threads(|| {
                flatten(&run(&p, seed, 0, 64).unwrap())
            });
            assert!(
                want.len() == got.len()
                    && want
                        .iter()
                        .zip(&got)
                        .all(|(a, b)| a.to_bits() == b.to_bits())
            );
        }
    }
}

#[test]
fn more_dose_seeds_more_and_breaks_down_earlier_on_average() {
    let lattice = common::lattice(8, 6);
    let law = OneOverE::new(1.0, 1.0e9, 5.0e9);
    let stress = ConstantStress(
        Drive::new(300.0)
            .with_field(1.0e9)
            .with_current_density(1.0),
    );
    let lambda = law.rate(&stress.0);
    let gamma = move |t: f64| lambda * t;
    let base = Problem::new(lattice, NeighbourRule::Face, &law, &stress)
        .unwrap()
        .with_cumulative(&gamma);
    let y = yield_per_gy(1.0e-3);
    let mean_t_bd = |dose: f64| {
        let input = initial_defects(KIND, &layers(6, dose, Some(&y)), 0.0).unwrap();
        let p = base.with_initial_defects(&input).unwrap();
        let r = run(&p, 3, 0, 400).unwrap();
        let t: Vec<f64> = r.iter().filter_map(|s| s.t_bd).collect();
        assert_eq!(t.len(), r.len());
        t.iter().sum::<f64>() / t.len() as f64
    };
    let (t0, t1, t2) = (mean_t_bd(0.0), mean_t_bd(20.0), mean_t_bd(60.0));
    println!("mean t_bd at 0, 20, 60 Gy: {t0:.4e} {t1:.4e} {t2:.4e}");
    assert!(t0 > t1 && t1 > t2);
}

#[test]
fn anneal_is_a_fraction_in_zero_one_and_full_anneal_restores_the_pre_dose_state() {
    let y = yield_per_gy(1.0e-3);
    let l = layers(3, 10.0, Some(&y));
    for bad in [-0.1, 1.1, f64::NAN] {
        assert!(matches!(
            initial_defects(KIND, &l, bad),
            Err(RadiationError::BadAnneal(_))
        ));
    }
    let full = initial_defects(KIND, &l, 1.0).unwrap();
    assert!(full.is_empty());
    let half = initial_defects(KIND, &l, 0.5).unwrap();
    let none = initial_defects(KIND, &l, 0.0).unwrap();
    assert_ne!(half, none);
    assert_eq!(
        half,
        initial_defects(KIND, &layers(3, 5.0, Some(&y)), 0.0).unwrap()
    );
}

#[test]
fn bad_input_is_refused_with_a_typed_error_not_defaulted() {
    let y = yield_per_gy(1.0e-3);
    assert_eq!(
        initial_defects(KIND, &layers(2, 1.0, None), 0.0),
        Err(RadiationError::NoYield { layer: 0 })
    );
    let mut l = layers(2, 1.0, Some(&y));
    l[1].dose_gy = -1.0;
    assert!(matches!(
        initial_defects(KIND, &l, 0.0),
        Err(RadiationError::BadDose { layer: 1, .. })
    ));
    l[1].dose_gy = f64::INFINITY;
    assert!(initial_defects(KIND, &l, 0.0).is_err());
    let wrong_unit = Parameter::new(1.0, "m^-3", Source::Assumed, None);
    assert_eq!(Yield::new(wrong_unit), Err(RadiationError::BadYield));
    let table = FieldYield::new(vec![(0.0, 0.0), (1.0e8, 1.0)]).unwrap();
    let mut l = layers(1, 1.0, Some(&y.with_field(table)));
    l[0].field = 5.0e8;
    assert!(matches!(
        initial_defects(KIND, &l, 0.0),
        Err(RadiationError::FieldOutsideTable { .. })
    ));
}

/// Outputs against dose with the SiO2 preset (read pair density, Zebrev et
/// al. 2017 hole-survival form; trapping efficiency `assumed`): the Weibull
/// slope and the low-percentile time to breakdown of the run's time-to-
/// breakdown sample, at zero and at two doses.
#[test]
fn sio2_preset_dose_sweep_shifts_time_to_breakdown_and_reports_slope_and_low_percentile() {
    let lattice = common::lattice(8, 6);
    let law = OneOverE::new(1.0, 1.0e9, 5.0e9);
    let stress = ConstantStress(
        Drive::new(300.0)
            .with_field(1.0e9)
            .with_current_density(1.0),
    );
    let lambda = law.rate(&stress.0);
    let gamma = move |t: f64| lambda * t;
    let base = Problem::new(lattice, NeighbourRule::Face, &law, &stress)
        .unwrap()
        .with_cumulative(&gamma);
    let f_ot = Parameter::new(0.04, "1", Source::Assumed, None);
    let y = Yield::sio2(&f_ot).unwrap();
    let study = |dose: f64| {
        let l: Vec<LayerDose> = (0..6)
            .map(|_| LayerDose {
                dose_gy: dose,
                field: sio2_e0(),
                yield_: Some(y.clone()),
            })
            .collect();
        let input = initial_defects(KIND, &l, 0.0).unwrap();
        let p = base.with_initial_defects(&input).unwrap();
        let r = run(&p, 5, 0, 600).unwrap();
        let t: Vec<f64> = r.iter().filter_map(|s| s.t_bd).collect();
        assert_eq!(t.len(), r.len());
        let f = fit(&t, &vec![false; t.len()]).unwrap();
        (f.beta, f.distribution().quantile(0.01))
    };
    let (b0, q0) = study(0.0);
    let (b1, q1) = study(1.0e6);
    let (b2, q2) = study(4.0e6);
    println!("dose 0, 1e6, 4e6 Gy: beta {b0:.3} {b1:.3} {b2:.3}; t(1%) {q0:.4e} {q1:.4e} {q2:.4e}");
    assert!(q0 > q1 && q1 > q2, "the low percentile falls with dose");
    assert!([b0, b1, b2].iter().all(|b| b.is_finite() && *b > 0.0));
}

#[test]
fn sio2_preset_zero_dose_is_bit_identical_to_no_input() {
    let f_ot = Parameter::new(0.04, "1", Source::Assumed, None);
    let y = Yield::sio2(&f_ot).unwrap();
    let l = layers(6, 0.0, Some(&y));
    assert!(initial_defects(KIND, &l, 0.3).unwrap().is_empty());
}

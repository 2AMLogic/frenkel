//! Pre-breakdown leakage in absolute magnitude (#360;
//! `docs/validation/conduction-leakage.md`).
//!
//! Three parts.
//!
//! **Measured curves.** The direct-tunnelling channel against digitized
//! measurements: SiO2 (Lo et al. 1997, Fig. 2 and Schuegraf and Hu 1994,
//! Fig. 11) and a deposited HfO2 film on SiO2 (Xu et al. 2002, Fig. 1).
//! The points are in `docs/validation/conduction-leakage-*.csv`. Only rows
//! flagged `ok` are compared. The tests check the residual extrema to the
//! precision of the report, including the misses on SiO2 and the HfO2 stack.
//!
//! **Stress-induced leakage** against Takagi et al. 1999, Fig. 4. The
//! elastic trap-assisted channel on pre-breakdown M1 defect populations of a
//! 5.8 nm film and a control with uniformly spaced traps. Neither density
//! nor attempt frequency is calibrated to the experimental stress.
//!
//! **Read-bias resistance** of the M4 stack for intact, stressed and
//! broken-down films. Every barrier, mass, trap depth and spot parameter
//! there is illustrative (`Source::Assumed`), so those numbers are model
//! output, not a calibration. The tests check what holds regardless of those
//! values: the resistance is finite for an intact film, falls with the defect
//! count, and the broken-down film sits below the stressed one; and the
//! ensemble is bit-identical across thread counts.

mod common;

use common::{lattice, lattice_with, p};
use frenkel::conduction::qpc::{BranchThreshold, QuantumPointContact};
use frenkel::conduction::semiconductor::{Doping, SemiconductorElectrode, DENSITY_UNIT};
use frenkel::conduction::stack::{
    SemiconductorSide, SeriesCircuit, Spot, SpotModel, StackIv, StackState,
};
use frenkel::conduction::{
    ColumnDefect, Conduction, ConductionLayer, DirectTunnelling, DtQuadrature, ElectrodeOffsets,
    Lowering, PooleFrenkel, PotentialProfile, TrapAssistedTunnelling,
};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE, HBAR};
use frenkel::fields::{solve_stack_uncharged, Layer};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::Source;
use frenkel::percolation::{run_sample, DefectOrder, Detector};
use frenkel::rng::run_samples;
use frenkel::testing::assert_f64_bits_identical_across_threads;

const Q: f64 = ELEMENTARY_CHARGE.value();
const M0: f64 = ELECTRON_MASS.value();
const A0: f64 = 1e-9;
const SAMPLES: u32 = 32;
/// Read bias, V: well below the barrier, in the direct-tunnelling range.
const V_READ: f64 = 0.5;

fn layers() -> Vec<ConductionLayer> {
    vec![ConductionLayer::from_ev(
        Layer::new(3.0 * A0, 3.9),
        3.0,
        Source::Assumed,
        0.5,
        Source::Assumed,
    )
    .unwrap()]
}

fn mechanisms() -> Vec<Box<dyn Conduction>> {
    let dt = DirectTunnelling::new(p(5.0 * Q, "J"), p(M0, "kg"))
        .unwrap()
        .with_quadrature(DtQuadrature {
            energy_order: 4,
            space_order: 8,
            panel_width: 0.2 * Q,
            window_kt: 40.0,
        })
        .unwrap();
    let pf = PooleFrenkel::new(
        p(1.5 * Q, "J"),
        p(4.0, "1"),
        p(1e20, "1/(V m s)"),
        Lowering::CoulombCentre,
    )
    .unwrap();
    // Traps 2.5 eV deep: inside the bias window, so a defect conducts.
    let tat = TrapAssistedTunnelling::new(p(2.5 * Q, "J"), p(1e13, "1/s"), p(A0, "m")).unwrap();
    vec![Box::new(dt), Box::new(pf), Box::new(tat)]
}

fn stack(lateral: u32) -> StackIv {
    let qpc = QuantumPointContact::new(p(1.0, "1"), p(0.1 * Q, "J"), p(20.0 / Q, "1/J")).unwrap();
    StackIv::new(
        layers(),
        lattice(lateral, 3),
        mechanisms(),
        300.0,
        SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).unwrap(),
    )
    .unwrap()
    .with_spot_model(SpotModel::new(
        qpc,
        BranchThreshold::new(p(1.0, "1")).unwrap(),
    ))
}

/// Per sample: `[R_stressed, R_broken]` at `V_READ`. Stressed is the film
/// with `k_b / 2` defects of the draw (no spot); broken is the film at its
/// first spanning path, with the spot at the QPC zero-bias conductance.
fn ensemble(s: &StackIv) -> Vec<f64> {
    let lat = *s.lattice();
    let g_spot = QuantumPointContact::new(p(1.0, "1"), p(0.1 * Q, "J"), p(20.0 / Q, "1/J"))
        .unwrap()
        .zero_bias_conductance();
    run_samples(0, u64::from(SAMPLES), |sample| {
        let bd = run_sample(&lat, NeighbourRule::Face, 360, sample);
        let order: Vec<u32> = DefectOrder::new(360, sample, lat.cell_count())
            .take(bd.defects as usize)
            .collect();
        let half = &order[..order.len() / 2];
        let stressed = s
            .read_resistance(
                &StackState {
                    defects: half,
                    spot: None,
                },
                V_READ,
            )
            .unwrap();
        let broken = s
            .read_resistance(
                &StackState {
                    defects: &order,
                    spot: Some(Spot {
                        path: &bd.path,
                        g_spot,
                    }),
                },
                V_READ,
            )
            .unwrap();
        [stressed, broken]
    })
    .unwrap()
    .into_iter()
    .flatten()
    .collect()
}

fn quantile(sorted: &[f64], q: f64) -> f64 {
    sorted[((sorted.len() - 1) as f64 * q).round() as usize]
}

#[test]
fn intact_is_finite_and_stressed_and_broken_fall_in_order() {
    let s = stack(4);
    let intact = s
        .read_resistance(
            &StackState {
                defects: &[],
                spot: None,
            },
            V_READ,
        )
        .unwrap();
    assert!(intact.is_finite() && intact > 0.0, "{intact}");
    // Both bias signs are finite (edge case of the issue).
    let neg = s
        .read_resistance(
            &StackState {
                defects: &[],
                spot: None,
            },
            -V_READ,
        )
        .unwrap();
    assert!(neg.is_finite() && neg > 0.0);

    let flat = assert_f64_bits_identical_across_threads(|| ensemble(&s));
    let mut st: Vec<f64> = flat.iter().step_by(2).copied().collect();
    let mut br: Vec<f64> = flat.iter().skip(1).step_by(2).copied().collect();
    st.sort_by(f64::total_cmp);
    br.sort_by(f64::total_cmp);
    let row = |name: &str, v: &[f64]| {
        eprintln!(
            "| {name} | {:.3e} | {:.3e} | {:.3e} |",
            quantile(v, 0.1),
            quantile(v, 0.5),
            quantile(v, 0.9)
        );
    };
    eprintln!("intact R_read = {intact:.3e} ohm at {V_READ} V");
    row("stressed", &st);
    row("broken-down", &br);
    assert!(quantile(&st, 0.9) < intact, "stress must lower R_read");
    assert!(
        quantile(&br, 0.9) < quantile(&st, 0.1),
        "a broken-down film sits below a stressed one"
    );
}

#[test]
fn read_resistance_rejects_a_zero_or_nonfinite_bias() {
    let s = stack(4);
    let st = StackState {
        defects: &[],
        spot: None,
    };
    assert!(s.read_resistance(&st, 0.0).is_err());
    assert!(s.read_resistance(&st, f64::NAN).is_err());
}

// ---------------------------------------------------------------------------
// Measured curves (#360)
// ---------------------------------------------------------------------------

/// S.-H. Lo et al., IEEE Electron Device Lett. 18, 209 (1997),
/// doi:10.1109/55.568766, Fig. 2, measured points
/// (`scripts/conduction-lo1997-fig2-extract.py`).
const LO_1997: &str = include_str!("../../../docs/validation/conduction-leakage-lo1997.csv");
/// Z. Xu et al., Appl. Phys. Lett. 80, 1975 (2002), doi:10.1063/1.1435411,
/// Fig. 1, measured points (`scripts/conduction-xu2002-fig1-extract.py`).
const XU_2002: &str = include_str!("../../../docs/validation/conduction-leakage-xu2002.csv");

/// S.-H. Lo et al., IEEE Electron Device Lett. 18, 209 (1997).
const LO: Source = Source::Citation("doi:10.1109/55.568766");
/// W. J. Zhu et al., IEEE Electron Device Lett. 23, 97 (2002).
const ZHU: Source = Source::Citation("doi:10.1109/55.981318");
/// Fitted in this file to the 29.1 angstrom curve of Lo et al. 1997.
const FIT_LO: Source = Source::Formula("docs/validation/conduction-leakage.md, SiO2 fit");
/// Fitted in this file to Fig. 1(b) of Xu et al. 2002 at 25 C.
const FIT_XU: Source = Source::Formula("docs/validation/conduction-leakage.md, HfO2 fit");

/// Si/SiO2 conduction-band offset, eV (Lo et al. 1997, p. 210).
const PHI_SIO2_EV: f64 = 3.15;
/// SiO2 tunnelling mass of the single-band WKB channel, in m0: the minimum
/// of the rms log residual on the 29.1 angstrom curve, on a 0.005 m0 grid.
/// A parameter of this reduced model, not a material constant: Lo et al.
/// use 0.55 m0 with a Franz-type dispersion, which this channel does not have.
const M_SIO2: f64 = 0.460;
/// The four devices of Fig. 2: curve label and oxide thickness in m. 29.1
/// and 36.1 angstrom are printed in the text; 32 and 35 are the labels on
/// the curves, so they carry half a unit of the last digit.
const LO_DEVICES: [(&str, f64); 4] = [
    ("29", 2.91e-9),
    ("32", 3.2e-9),
    ("35", 3.5e-9),
    ("36", 3.61e-9),
];
/// Measurement temperature of Lo et al. 1997: not stated; room temperature
/// is assumed.
const T_LO: f64 = 300.0;

/// HfO2/Si conduction-band offset, eV, and HfO2 tunnelling mass, m0 (Zhu et
/// al. 2002, abstract and p. 98; jet-vapor-deposited HfO2).
const PHI_HFO2_EV: f64 = 1.13;
const M_HFO2_ZHU: f64 = 0.1;
/// HfO2 relative permittivity (Zhu et al. 2002, p. 97, "~25"). With the
/// 4 nm / 1 nm stack of Xu et al. it gives an equivalent oxide thickness of
/// 1.62 nm; Xu et al. measure "around 1.61 nm".
const EPS_HFO2: f64 = 25.0;
/// TiN work function minus the silicon electron affinity, eV. Assumed
/// (4.70 eV against the 4.05 eV Zhu et al. quote for silicon); neither paper
/// measures it.
const TIN_SHIFT_EV: f64 = 0.65;
/// Fermi level of accumulated p-type silicon below its conduction band, eV:
/// the silicon band gap, assumed (Fermi level at the valence-band edge).
const P_SI_SHIFT_EV: f64 = 1.12;
/// Comparison range of the HfO2 stack, V: half the breakdown voltage Xu et
/// al. report at 125 C (about 4.1 V).
const XU_LOW_BIAS: f64 = 2.0;

/// A digitized number. `NaN` and infinities parse as `f64` and `f64::min` and
/// `f64::max` skip a `NaN`, so a bad point would otherwise pass every bound.
fn finite(text: &str) -> f64 {
    let x: f64 = text.parse().unwrap();
    assert!(x.is_finite(), "not a finite number: {text}");
    x
}

/// The `ok` rows of a digitized file as `(V_G, J in A/cm^2)`, selected by
/// `keep` on the leading columns. Panics on a voltage that is not finite and
/// on a current density that is not finite and positive.
fn measured(csv: &str, lead: usize, keep: impl Fn(&[&str]) -> bool) -> Vec<(f64, f64)> {
    csv.lines()
        .skip(1)
        .filter_map(|line| {
            let c: Vec<&str> = line.split(',').collect();
            (c[c.len() - 1] == "ok" && keep(&c)).then(|| {
                let (v, j) = (finite(c[lead]), finite(c[lead + 1]));
                assert!(j > 0.0, "measured current density {j} in: {line}");
                (v, j)
            })
        })
        .collect()
}

fn lo_points(label: &str) -> Vec<(f64, f64)> {
    measured(LO_1997, 1, |c| c[0] == label)
}

fn xu_points(panel: &str, celsius: &str) -> Vec<(f64, f64)> {
    measured(XU_2002, 2, |c| {
        c[0] == panel && c[1] == celsius && finite(c[2]).abs() <= XU_LOW_BIAS
    })
}

/// Fermi energy (eV) and transverse mass (m0) of the reference metal the
/// direct-tunnelling channel injects from. Both assumed: the values of the
/// other M4 tests, not those of an inversion or accumulation layer.
const METAL: (f64, f64) = (5.0, 1.0);

fn tunnelling((fermi_ev, m_t): (f64, f64)) -> Vec<Box<dyn Conduction>> {
    vec![Box::new(
        DirectTunnelling::new(p(fermi_ev * Q, "J"), p(m_t * M0, "kg")).unwrap(),
    )]
}

fn no_circuit() -> SeriesCircuit {
    SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).unwrap()
}

/// One SiO2 film of thickness `t` (m) between two electrodes whose Fermi
/// level is at the silicon conduction-band edge, so the stack voltage is the
/// oxide voltage. One column of three cells.
fn sio2_film_on(electrode: (f64, f64), t: f64, mass: f64) -> StackIv {
    let layer =
        ConductionLayer::from_ev(Layer::new(t, 3.9), PHI_SIO2_EV, LO, mass, FIT_LO).unwrap();
    StackIv::new(
        vec![layer],
        lattice_with(t / 3.0, 1, 3),
        tunnelling(electrode),
        T_LO,
        no_circuit(),
    )
    .unwrap()
}

fn sio2_film(t: f64, mass: f64) -> StackIv {
    sio2_film_on(METAL, t, mass)
}

/// The stack of Xu et al. 2002 with the gate at `z = 0`: 4 nm HfO2 on 1 nm
/// SiO2 on silicon, barriers referred to the silicon conduction band.
/// `si_shift_ev` is 0 for accumulated n-type silicon and [`P_SI_SHIFT_EV`]
/// for accumulated p-type silicon. One column of five 1 nm cells.
fn hfo2_stack(m_hfo2: f64, si_shift_ev: f64, kelvin: f64) -> StackIv {
    // The mass is the read value of Zhu et al. or the value fitted here.
    let mass_source = if m_hfo2 == M_HFO2_ZHU { ZHU } else { FIT_XU };
    let hfo2 = Layer::new(4.0e-9, EPS_HFO2);
    let layers = vec![
        ConductionLayer::from_ev(hfo2, PHI_HFO2_EV, ZHU, m_hfo2, mass_source).unwrap(),
        ConductionLayer::from_ev(Layer::new(1.0e-9, 3.9), PHI_SIO2_EV, LO, M_SIO2, FIT_LO).unwrap(),
    ];
    StackIv::new(
        layers,
        lattice_with(1.0e-9, 1, 5),
        tunnelling(METAL),
        kelvin,
        no_circuit(),
    )
    .unwrap()
    .with_electrodes(
        ElectrodeOffsets::from_ev(TIN_SHIFT_EV, Source::Assumed, si_shift_ev, Source::Assumed)
            .unwrap(),
    )
}

/// Current density of an intact stack of one column of side `a0` (m), in
/// A/cm^2.
fn j_a_per_cm2(s: &StackIv, a0: f64, v: f64) -> f64 {
    let i = s
        .at_stack_voltage(
            &StackState {
                defects: &[],
                spot: None,
            },
            v,
        )
        .unwrap()
        .i_total;
    i.abs() / (a0 * a0) * 1.0e-4
}

/// `log10(J_model / J_measured)` at every measured point. Panics on one that
/// is not finite.
fn residuals(s: &StackIv, a0: f64, points: &[(f64, f64)]) -> Vec<f64> {
    points
        .iter()
        .map(|&(v, j)| {
            let r = (j_a_per_cm2(s, a0, v) / j).log10();
            assert!(r.is_finite(), "residual {r} at {v} V, {j} A/cm^2");
            r
        })
        .collect()
}

/// Lowest and highest value; panics on an empty slice and on a `NaN` or an
/// infinity, which `f64::min` and `f64::max` would hide.
fn min_max(r: &[f64]) -> (f64, f64) {
    assert!(!r.is_empty() && r.iter().all(|x| x.is_finite()), "{r:?}");
    r.iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &x| {
            (lo.min(x), hi.max(x))
        })
}

fn rms(r: &[f64]) -> f64 {
    (r.iter().map(|x| x * x).sum::<f64>() / r.len() as f64).sqrt()
}

/// Compare against a table rounded to hundredths of a decade.
fn assert_extrema((lo, hi): (f64, f64), low: f64, high: f64) {
    assert!(
        (lo - low).abs() < 0.005 && (hi - high).abs() < 0.005,
        "residuals {lo} to {hi}, reported {low} to {high}"
    );
}

/// One row of a residual table of `docs/validation/conduction-leakage.md`:
/// number of points, voltage range, decades of measured current, then the
/// mean, lowest and highest `log10(J_model / J_measured)` with the voltages
/// of the two extremes, and the factor the whole series is within (sections
/// 3 and 4 leave that last column to the summary in section 9).
fn table_row(name: &str, points: &[(f64, f64)], r: &[f64]) -> String {
    let at = |target: f64| points[r.iter().position(|&x| x == target).unwrap()].0;
    let (lo, hi) = min_max(r);
    format!(
        "| {name} | {} | {:.2} to {:.2} | {:.2} | {:+.2} | {lo:+.2} ({:.2} V) | {hi:+.2} ({:.2} V) | {:.2e} |",
        points.len(),
        points[0].0,
        points[points.len() - 1].0,
        decades(points),
        r.iter().sum::<f64>() / r.len() as f64,
        at(lo),
        at(hi),
        10.0_f64.powf(hi.max(-lo)),
    )
}

/// Decades of current spanned by the measured points.
fn decades(points: &[(f64, f64)]) -> f64 {
    let (lo, hi) = min_max(&points.iter().map(|x| x.1.log10()).collect::<Vec<_>>());
    hi - lo
}

fn sio2_residuals(label: &str, t: f64, mass: f64) -> Vec<f64> {
    residuals(&sio2_film(t, mass), t / 3.0, &lo_points(label))
}

fn hfo2_residuals(panel: &str, celsius: &str, m_hfo2: f64) -> Vec<f64> {
    let si = if panel == "a" { 0.0 } else { P_SI_SHIFT_EV };
    let kelvin = celsius.parse::<f64>().unwrap() + 273.15;
    residuals(
        &hfo2_stack(m_hfo2, si, kelvin),
        1.0e-9,
        &xu_points(panel, celsius),
    )
}

#[test]
fn invalid_measured_points_are_rejected() {
    let read = |v: &str, j: &str| {
        let csv = format!("curve,v,j,flag\n36,1.70,3.0e-8,ok\n36,{v},{j},ok\n");
        std::panic::catch_unwind(move || measured(&csv, 1, |c| c[0] == "36"))
    };
    assert_eq!(
        read("1.75", "5.0e-8").unwrap(),
        [(1.70, 3.0e-8), (1.75, 5.0e-8)]
    );
    for j in ["NaN", "inf", "-inf", "0.0", "-5.0e-8"] {
        assert!(read("1.75", j).is_err(), "current density {j} accepted");
    }
    assert!(read("NaN", "5.0e-8").is_err(), "voltage NaN accepted");
    // The extrema do not skip an invalid residual either.
    for bad in [f64::NAN, f64::INFINITY] {
        assert!(std::panic::catch_unwind(|| min_max(&[0.1, bad, 0.2])).is_err());
    }
    assert!(std::panic::catch_unwind(|| min_max(&[])).is_err());
}

#[test]
fn sio2_mass_is_the_least_squares_value_on_the_fit_curve() {
    let (label, t) = LO_DEVICES[0];
    let at = |m: f64| rms(&sio2_residuals(label, t, m));
    let best = at(M_SIO2);
    eprintln!("SiO2 fit: rms log10 residual {best:.3} at {M_SIO2} m0");
    assert!((best - 0.256).abs() < 0.0005, "rms log residual: {best}");
    for step in [-3, -2, -1, 1, 2, 3] {
        let m = M_SIO2 + 0.005 * f64::from(step);
        assert!(at(m) > best, "m = {m} fits better than {M_SIO2}");
    }
}

#[test]
fn lo_direct_tunnelling_misses_the_factor_of_four_only_at_055_v() {
    let stated = [
        (47, -0.26, 0.95),
        (43, -0.18, 0.48),
        (31, -0.46, 0.25),
        (26, -0.49, 0.22),
    ];
    let mut all = Vec::new();
    for ((label, t), (count, low, high)) in LO_DEVICES.into_iter().zip(stated) {
        let points = lo_points(label);
        let r = sio2_residuals(label, t, M_SIO2);
        eprintln!("{}", table_row(label, &points, &r));
        assert_eq!(points.len(), count, "{label}");
        assert_extrema(min_max(&r), low, high);
        if label == "29" {
            // The second dot at 0.55 V is below the floor. Only the pairs at
            // 0.60 and 0.65 V are ambiguous. Include 0.55 V in the fit and span.
            assert_eq!(points[0], (0.55, 7.074e-8));
            assert_eq!(points[1].0, 0.70);
            assert!((decades(&points) - 4.24).abs() < 0.005);
            assert!((decades(&points[1..]) - 3.59).abs() < 0.005);
            let factor = 10.0_f64.powf(r[0]);
            eprintln!("29 angstrom at 0.55 V: {factor:.2} times the measurement");
            assert!((factor - 8.95).abs() < 0.005, "{factor}");
            let (lo, hi) = min_max(&r[1..]);
            assert!(lo > -0.27 && hi < 0.51, "{label}: {lo} to {hi}");
        } else {
            // Each held-out curve stays within 0.49 decade but spans less than four.
            assert!(decades(&points) < 4.0);
            let (lo, hi) = min_max(&r);
            assert!(lo > -0.49 && hi < 0.49, "{label}: {lo} to {hi}");
        }
        all.extend(points);
    }
    assert!(decades(&all) > 4.5);
}

/// Largest ratio in either direction, reported to three significant digits.
fn check_magnitude(r: &[f64], low: f64, high: f64, factor: f64) {
    let (lo, hi) = min_max(r);
    assert_extrema((lo, hi), low, high);
    let actual = 10.0_f64.powf(hi.max(-lo));
    assert!(
        (actual / factor - 1.0).abs() < 0.005,
        "{actual} vs {factor}"
    );
}

/// Schuegraf and Hu, IEEE Trans. Electron Devices 41, 764 (1994),
/// doi:10.1109/16.285029, Fig. 11. Positive gate bias, ignoring the
/// polysilicon drop, as in the Lo fit. No refit on any of these devices.
#[test]
fn schuegraf_held_out_sio2_with_lo_mass() {
    let csv = include_str!("../../../docs/validation/conduction-leakage-schuegraf1994.csv");
    // Label (nm), count, measured span, residual bounds, factor,
    // then count, span and upper residual through 2 V where available.
    let stated = [
        (
            "2.5",
            44,
            6.90,
            -2.49,
            -0.02,
            309.0,
            Some((20, 4.83, -0.24)),
        ),
        ("3.0", 43, 6.63, -1.90, 0.28, 79.8, Some((15, 2.59, -1.23))),
        ("3.5", 37, 6.21, -2.61, 0.10, 407.0, Some((7, 0.81, -2.35))),
        ("5.1", 34, 6.23, -1.28, -0.61, 19.0, None),
        ("7.6", 44, 5.98, -0.85, -0.36, 7.08, None),
    ];
    eprintln!("figure,nm,Vg,measured_A_cm2,model_A_cm2,log10_ratio");
    for (label, count, span, low, high, factor, low_bias) in stated {
        let points = measured(csv, 1, |c| c[0] == label);
        let t = finite(label) * 1e-9;
        let film = sio2_film(t, M_SIO2);
        let r = residuals(&film, t / 3.0, &points);
        for (&(v, j), &log) in points.iter().zip(&r) {
            assert!(
                !film.mechanism_windows(v, &[1]).unwrap()[0]
                    .unwrap()
                    .truncated
            );
            eprintln!(
                "schuegraf,{label},{v:.1},{j:.3e},{:.3e},{log:+.4}",
                j * 10f64.powf(log)
            );
        }
        eprintln!("{}", table_row(label, &points, &r));
        assert_eq!(points.len(), count);
        assert!((decades(&points) - span).abs() < 0.005);
        check_magnitude(&r, low, high, factor);

        // A second thickness spanning four decades without counting
        // high-field points beyond the direct-tunnelling regime.
        let n = points.partition_point(|&(v, _)| v <= 2.0);
        if let Some((expected, decades_low, upper)) = low_bias {
            eprintln!("{}", table_row(label, &points[..n], &r[..n]));
            assert_eq!(n, expected);
            assert!((decades(&points[..n]) - decades_low).abs() < 0.005);
            check_magnitude(&r[..n], low, upper, factor);
            if label == "2.5" {
                assert_eq!(points[18], (1.9, 1.287));
                assert!((r[18] + 2.49).abs() < 0.005);
            }
        } else {
            assert_eq!(n, 0);
        }
    }
}

#[test]
fn sio2_fitted_mass_moves_with_the_assumed_electrode_and_the_thickness() {
    // The fitted mass absorbs the assumed electrode. A shallow Fermi sea of
    // 0.2 eV moves the best value from 0.460 to 0.430 m0. With 0.1 eV and
    // the 0.19 m0 transverse mass of silicon it moves to 0.365 m0.
    let (label, t) = LO_DEVICES[0];
    let points = lo_points(label);
    for (electrode, best) in [((0.2, 1.0), 0.430), ((0.1, 0.19), 0.365)] {
        let at = |m: f64| rms(&residuals(&sio2_film_on(electrode, t, m), t / 3.0, &points));
        eprintln!("electrode {electrode:?}: rms {:.3} at {best} m0", at(best));
        assert!(at(best) < at(best - 0.005) && at(best) < at(best + 0.005));
    }
    // Half a unit of the last digit of a curve label (0.5 angstrom) moves
    // the current of the 32 angstrom device by about 0.2 decade.
    let (label, t) = LO_DEVICES[1];
    let mean = |t: f64| {
        let r = sio2_residuals(label, t, M_SIO2);
        r.iter().sum::<f64>() / r.len() as f64
    };
    let thinner = mean(t - 0.5e-10) - mean(t);
    let thicker = mean(t + 0.5e-10) - mean(t);
    eprintln!("0.5 angstrom: {thinner:+.3} and {thicker:+.3} decade");
    assert!(thinner > 0.18 && thinner < 0.26, "{thinner}");
    assert!(thicker < -0.18 && thicker > -0.26, "{thicker}");
}

#[test]
fn semiconductor_electrode_path_is_zero_below_the_surface_potential() {
    // The same 29.1 angstrom film as an n+ gate on p-type silicon in
    // inversion (doping and gate work function assumed). The profile is
    // driven by V - psi_s, which is negative below about 1.1 V here, and the
    // electron current is then exactly zero (the stated limit of #520), so
    // this path cannot be compared with the curve below 1.1 V, where the
    // measurement reads 3e-7 A/cm^2 at 0.7 V.
    let t = LO_DEVICES[0].1;
    let silicon = SemiconductorElectrode::new(
        p(1.12 * Q, "J"),
        p(4.05 * Q, "J"),
        Doping::P,
        p(5.0e23, DENSITY_UNIT),
        p(11.7, "1"),
        p(1.0e16, DENSITY_UNIT),
    )
    .unwrap();
    let s = sio2_film(t, M_SIO2)
        .with_semiconductor(
            silicon,
            SemiconductorSide::AtFarEnd,
            p(4.05 * Q, "J"),
            p(4.05 * Q, "J"),
        )
        .unwrap();
    assert_eq!(j_a_per_cm2(&s, t / 3.0, 0.7), 0.0);
    assert_eq!(j_a_per_cm2(&s, t / 3.0, 1.0), 0.0);
    let above: Vec<(f64, f64)> = lo_points("29").into_iter().filter(|x| x.0 >= 1.2).collect();
    let r = residuals(&s, t / 3.0, &above);
    eprintln!("{}", table_row("29, silicon electrode", &above, &r));
    assert_extrema(min_max(&r), -1.20, -0.03);
}

#[test]
fn hfo2_stack_with_read_parameters_overestimates_xu_2002() {
    // No parameter is fitted to these curves.
    // (panel, temperature, points, decades measured, residual range). Dropping
    // points would change the means without moving the extrema.
    let stated = [
        ("a", "25", 23, 4.60, 4.52, 5.36),
        ("a", "125", 27, 5.85, 3.46, 5.21),
        ("b", "25", 24, 2.17, 2.50, 3.54),
        ("b", "125", 26, 2.29, 2.36, 3.44),
    ];
    for (panel, celsius, count, span, low, high) in stated {
        let points = xu_points(panel, celsius);
        assert_eq!(points.len(), count, "({panel}) {celsius} C");
        assert!((decades(&points) - span).abs() < 0.005);
        let r = hfo2_residuals(panel, celsius, M_HFO2_ZHU);
        eprintln!(
            "{}",
            table_row(&format!("({panel}) {celsius} C, 0.100 m0"), &points, &r)
        );
        assert_extrema(min_max(&r), low, high);
    }
}

#[test]
fn hfo2_mass_fitted_under_gate_injection_does_not_transfer_to_substrate_injection() {
    // One parameter, the HfO2 tunnelling mass, fitted to panel (b) at 25 C.
    const M_FIT: f64 = 0.19;
    let at = |m: f64| rms(&hfo2_residuals("b", "25", m));
    let best = at(M_FIT);
    eprintln!("HfO2 fit: rms log10 residual {best:.3} at {M_FIT} m0");
    assert!((best - 0.257).abs() < 0.0005, "{best}");
    for m in [0.18, 0.185, 0.195, 0.20] {
        assert!(at(m) > best, "m = {m} fits better than {M_FIT}");
    }
    let row = |panel: &str, celsius: &str| {
        let r = hfo2_residuals(panel, celsius, M_FIT);
        eprintln!(
            "{}",
            table_row(
                &format!("({panel}) {celsius} C, 0.190 m0"),
                &xu_points(panel, celsius),
                &r
            )
        );
        min_max(&r)
    };
    // Gate injection: within a factor 4 at both temperatures, and no lower
    // than 0.45 decade below the measurement.
    for (celsius, low, high) in [("25", -0.30, 0.55), ("125", -0.42, 0.45)] {
        let (lo, hi) = row("b", celsius);
        assert_extrema((lo, hi), low, high);
        assert!(
            lo > -0.45 && hi < 4.0_f64.log10(),
            "(b) {celsius} C: {lo} to {hi}"
        );
    }
    // Held out: the other polarity stays two to four decades too high.
    assert_extrema(row("a", "25"), 2.94, 4.13);
    assert_extrema(row("a", "125"), 2.11, 3.44);
}

#[test]
fn tunnelling_alone_misses_the_measured_temperature_dependence() {
    // Current at 125 C over current at 25 C, at +1.5 V and at -1.5 V.
    for (panel, v, measured_low, measured_high) in [("a", 1.5, 13.0, 15.0), ("b", -1.5, 1.4, 1.8)] {
        let at = |celsius: &str| {
            xu_points(panel, celsius)
                .into_iter()
                .find(|x| (x.0 - v).abs() < 1.0e-9)
                .unwrap()
                .1
        };
        let data = at("125") / at("25");
        assert!(data > measured_low && data < measured_high, "{data}");
        let si = if panel == "a" { 0.0 } else { P_SI_SHIFT_EV };
        let model = j_a_per_cm2(&hfo2_stack(M_HFO2_ZHU, si, 398.15), 1.0e-9, v)
            / j_a_per_cm2(&hfo2_stack(M_HFO2_ZHU, si, 298.15), 1.0e-9, v);
        eprintln!("| {v:+.1} V | {data:.1} | {model:.2} |");
        assert!(model > 1.0 && model < 1.2, "{model}");
    }
}

// ---------------------------------------------------------------------------
// Voltage dependence of the stress-induced leakage (#360)
// ---------------------------------------------------------------------------

/// Oxide thickness of the stressed devices of Takagi et al. 1999
/// (doi:10.1109/16.740901), m.
const T_SILC: f64 = 5.8e-9;
/// Lateral side of the film of the SILC scenario, cells.
const SILC_SIDE: u32 = 20;
/// Assumed depths below the local conduction-band edge, eV, one per curve.
const SILC_DEPTHS: [f64; 5] = [1.0, 1.5, 2.0, 2.5, 3.0];

fn silc_layer() -> ConductionLayer {
    ConductionLayer::from_ev(Layer::new(T_SILC, 3.9), PHI_SIO2_EV, LO, M_SIO2, FIT_LO).unwrap()
}

/// Pre-breakdown M1 populations of a 5.8 nm film of `layers` cells: per
/// sample, the first half of the defects of the draw that first percolates.
/// This is the "stressed" convention of [`ensemble`] and carries no fluence.
fn silc_populations(layers: u32) -> (Lattice, Vec<Vec<u32>>) {
    let lat = lattice_with(T_SILC / f64::from(layers), SILC_SIDE, layers);
    let populations = (0..SAMPLES)
        .map(|sample| {
            let k = run_sample(&lat, NeighbourRule::Face, 360, sample).defects as usize;
            let mut film = Detector::new(lat, NeighbourRule::Face);
            for cell in DefectOrder::new(360, sample, lat.cell_count()).take(k / 2) {
                film.add(cell);
            }
            assert!(!film.is_broken_down(), "sample {sample}");
            film.defects().to_vec()
        })
        .collect();
    (lat, populations)
}

/// Mean trap-assisted current density (A/cm^2) of the populations at the
/// signed oxide field `f` (V/m), for traps `depth_ev` below the band edge and the
/// attempt frequency `nu0` (1/s). The stress-induced excess alone: no
/// direct-tunnelling channel.
fn silc_density(lat: Lattice, pops: &[Vec<u32>], depth_ev: f64, nu0: f64, f: f64) -> f64 {
    let a0 = lat.a0().value();
    let tat = TrapAssistedTunnelling::new(p(depth_ev * Q, "J"), p(nu0, "1/s"), p(a0, "m")).unwrap();
    let film = StackIv::new(
        vec![silc_layer()],
        lat,
        vec![Box::new(tat)],
        300.0,
        no_circuit(),
    )
    .unwrap();
    let total: f64 = pops
        .iter()
        .map(|defects| {
            let state = StackState {
                defects,
                spot: None,
            };
            let current = film.at_stack_voltage(&state, f * T_SILC).unwrap().i_total;
            assert!(current * f >= 0.0);
            current.abs()
        })
        .sum();
    let side = a0 * f64::from(SILC_SIDE);
    total / (pops.len() as f64 * side * side) * 1.0e-4
}

/// Apparent Fowler-Nordheim barrier (eV) for a window of `(F in V/m, J)`
/// in increasing field order. Use the chord slope `-B` of `ln(J / F^2)`
/// against `1 / F` only if every sampled interval has negative slope.
/// `B = 4 sqrt(2 m) phi^(3/2) / (3 hbar q)` with `m` = [`M_SIO2`]
/// (`docs/design/m4-conduction.md` section 2.1). Any overall scale of `J`
/// cancels.
fn apparent_barrier_ev(points: &[(f64, f64)]) -> Option<f64> {
    assert!(points.len() >= 3, "need at least one interior point");
    let y = |(f, j): (f64, f64)| j.ln() - 2.0 * f.ln();
    for &(f, j) in points {
        assert!(f > 0.0 && f.is_finite() && j > 0.0 && j.is_finite());
    }
    for pair in points.windows(2) {
        assert!(pair[0].0 < pair[1].0);
        if y(pair[1]) <= y(pair[0]) {
            return None;
        }
    }
    let first = points[0];
    let last = points[points.len() - 1];
    let b = (y(last) - y(first)) / (1.0 / first.0 - 1.0 / last.0);
    Some((3.0 * HBAR.value() * Q * b / (4.0 * (2.0 * M_SIO2 * M0).sqrt())).powf(2.0 / 3.0) / Q)
}

/// Reject a reversal even between the measurement voltages. Require
/// the same decision on the grid with twice the step.
fn checked_barrier(window: &[(f64, f64)]) -> Option<f64> {
    assert_eq!(window.len() % 2, 1);
    let every_other: Vec<_> = window.iter().copied().step_by(2).collect();
    let barrier = apparent_barrier_ev(window);
    assert_eq!(barrier, apparent_barrier_ev(&every_other), "field step");
    barrier
}

/// Sample 4 to 8 MV/cm once in steps of 0.03125 MV/cm. Return J at 6 MV/cm
/// and the barriers for 4–6, 5–7 and 6–8 MV/cm (report section 5). Every
/// other point must give the same result: a wider step can miss a slope
/// reversal and accept its window.
fn silc_windows(j: impl Fn(f64) -> f64) -> (f64, [Option<f64>; 3]) {
    const PER_MV: usize = 32;
    let points: Vec<_> = (0..=4 * PER_MV)
        .map(|i| {
            let f = 4.0e8 + i as f64 * 1.0e8 / PER_MV as f64;
            (f, j(f))
        })
        .collect();
    let barriers = [0, 1, 2].map(|start| {
        let window = &points[start * PER_MV..=(start + 2) * PER_MV];
        checked_barrier(window)
    });
    (points[2 * PER_MV].1, barriers)
}

#[test]
fn apparent_barrier_recovers_a_fowler_nordheim_barrier() {
    let b = 4.0 * (2.0 * M_SIO2 * M0).sqrt() * (2.2 * Q).powf(1.5) / (3.0 * HBAR.value() * Q);
    let point = |f: f64| (f, 7.0e-9 * f * f * (-b / f).exp());
    let phi = apparent_barrier_ev(&[5.0e8, 6.0e8, 7.0e8].map(point)).unwrap();
    assert!((phi - 2.2).abs() < 1.0e-9, "{phi}");
}

#[test]
fn apparent_barrier_requires_a_negative_slope_throughout() {
    // J rises throughout and J/F² ends higher, but it dips at the midpoint.
    let dip = [(1.0, 1.0), (2.0, 2.0), (3.0, 18.0)];
    let flat = [(1.0, 1.0), (2.0, 4.0), (3.0, 18.0)];
    let wrong_sign = [(1.0, 1.0), (2.0, 2.0), (3.0, 3.0)];
    for window in [dip, flat, wrong_sign] {
        assert_eq!(apparent_barrier_ev(&window), None);
    }
}

/// Midpoint average over trap position at one fixed depth. Current
/// density in A/cm² for one trap per column of area A0².
fn uniform_silc_density(depth_ev: f64, n: u32) -> impl Fn(f64) -> f64 {
    let layer = silc_layer();
    let tat =
        TrapAssistedTunnelling::new(p(depth_ev * Q, "J"), p(1.0e13, "1/s"), p(A0, "m")).unwrap();
    let traps: Vec<_> = (0..n)
        .map(|k| ColumnDefect::new((f64::from(k) + 0.5) * T_SILC / f64::from(n)))
        .collect();
    move |f| {
        let solution = solve_stack_uncharged(&[layer.layer()], f * T_SILC).unwrap();
        let profile = PotentialProfile::new(&[layer], &solution).unwrap();
        tat.current_density(&profile, &traps, 300.0).unwrap() / f64::from(n) * 1.0e-4
    }
}

fn uniform_silc_barriers(depth_ev: f64, n: u32) -> [f64; 3] {
    let (_, barriers) = silc_windows(uniform_silc_density(depth_ev, n));
    barriers.map(|b| b.expect("the resolved Fowler-Nordheim plot must fall with 1/F"))
}

#[test]
fn elastic_silc_barriers_converge_with_uniform_trap_positions() {
    let stated = [
        [2.59, 2.59, 2.59],
        [2.23, 2.24, 2.23],
        [1.66, 1.77, 1.83],
        [0.64, 1.47, 2.17],
        [0.34, 0.79, 1.72],
    ];
    for (depth, row) in SILC_DEPTHS.into_iter().zip(stated) {
        let coarse = uniform_silc_barriers(depth, 200);
        let fine = uniform_silc_barriers(depth, 400);
        eprintln!(
            "| {depth:.1} | {:.2} | {:.2} | {:.2} |",
            fine[0], fine[1], fine[2]
        );
        for ((a, b), reported) in coarse.into_iter().zip(fine).zip(row) {
            assert!((a - b).abs() < 1.0e-5, "{depth} eV: {a} vs {b}");
            assert!((b - reported).abs() < 0.005, "{b} at {depth} eV");
        }
    }
}

#[test]
fn elastic_silc_on_coarse_m1_lattices_has_slope_reversals() {
    // Pin the current at 6 MV/cm even for rows where every window reverses.
    // Each row gives J to two significant digits and three barriers in eV.
    let stated = [
        (
            6,
            [
                ("7.9e-10", [None; 3]),
                ("1.2e-7", [None; 3]),
                ("1.8e-5", [None; 3]),
                ("2.5e-6", [Some(0.45), Some(1.24), Some(2.18)]),
                ("6.7e-8", [Some(0.57), Some(0.56), Some(1.44)]),
            ],
        ),
        (
            12,
            [
                ("1.8e-8", [Some(2.66), None, None]),
                ("8.7e-6", [Some(2.23), None, None]),
                ("2.3e-3", [None; 3]),
                ("3.4e-5", [None, Some(1.54), Some(2.12)]),
                ("1.6e-7", [None, None, Some(1.87)]),
            ],
        ),
    ];
    for (layers, table) in stated {
        let (lat, pops) = silc_populations(layers);
        let counts: Vec<f64> = pops.iter().map(|d| d.len() as f64).collect();
        let mean = counts.iter().sum::<f64>() / counts.len() as f64;
        let (fewest, most) = min_max(&counts);
        let side = lat.a0().value() * f64::from(SILC_SIDE);
        eprintln!(
            "{layers} layers: {mean:.1} defects ({fewest} to {most}), {:.2e} per cm^3",
            mean / (side * side * T_SILC) * 1.0e-6
        );
        for (depth, (current, row)) in SILC_DEPTHS.into_iter().zip(table) {
            let (j6, phi) = silc_windows(|f| silc_density(lat, &pops, depth, 1.0e13, f));
            let [a, b, c] = phi.map(|v| v.map_or_else(|| "—".to_owned(), |x| format!("{x:.2}")));
            eprintln!("| {layers} | {depth:.1} | {j6:.1e} | {a} | {b} | {c} |");
            assert_eq!(format!("{j6:.1e}"), current, "{layers} layers, {depth} eV");
            let rounded = phi.map(|v| v.map(|x| (100.0 * x).round() / 100.0));
            assert_eq!(rounded, row, "{layers} layers, {depth} eV");
        }
    }
    // The assumed attempt frequency scales the magnitude and not the shape.
    let (lat, pops) = silc_populations(6);
    for f in [4.0e8, 8.0e8] {
        let ratio =
            silc_density(lat, &pops, 2.5, 1.0e14, f) / silc_density(lat, &pops, 2.5, 1.0e13, f);
        assert!((ratio - 10.0).abs() < 1.0e-9, "{ratio}");
    }
}

/// Takagi et al., doi:10.1109/16.740899, Eq. (1), in magnitudes.
/// Use the 1.12 eV Si gap of doi:10.1109/16.740901, p. 352. F is a
/// magnitude for the FN plot. The stack sees a negative gate voltage.
fn takagi_field(v_gate: f64) -> f64 {
    const DROP_V: f64 = 1.12;
    assert!(v_gate < -DROP_V);
    (-v_gate - DROP_V) / T_SILC
}

/// Raw and normalized residuals use the measured grid. Only the slope
/// sign check samples more finely, at 1/8 and 1/4 of each voltage step.
fn compare_takagi(
    name: &str,
    depth: f64,
    data: &[(f64, f64)],
    density: impl Fn(f64) -> f64,
    expected: (f64, f64, f64, f64, f64, Option<f64>),
) {
    let mut r = Vec::new();
    let mut fine: Vec<(f64, f64)> = Vec::new();
    for &(v, observed) in data {
        let f = takagi_field(v);
        if let Some(&(prev, _)) = fine.last() {
            for i in 1..8 {
                let mid = prev + (f - prev) * f64::from(i) / 8.0;
                fine.push((mid, density(-mid)));
            }
        }
        let model = density(-f);
        fine.push((f, model));
        let log = (model / observed).log10();
        r.push(log);
        eprintln!(
            "takagi,{name},{depth:.1},{v:.1},{observed:.3e},{model:.3e},{log:+.4},{:+.4}",
            log - r[0]
        );
    }
    let phi = checked_barrier(&fine);
    let shape = r.last().unwrap() - r[0];
    let worst = r.iter().map(|x| (x - r[0]).abs()).fold(0.0, f64::max);
    eprintln!(
        "{} {shape:+.2} | {worst:.2} | {phi:.3?} |",
        table_row(&format!("{name} {depth:.1}"), data, &r)
    );
    let (low, high, factor, rise, deviation, barrier) = expected;
    check_magnitude(&r, low, high, factor);
    assert!((shape - rise).abs() < 0.005);
    assert!((worst - deviation).abs() < 0.005);
    assert_eq!(phi.map(|x| (1000.0 * x).round() / 1000.0), barrier);
}

#[test]
fn takagi_stressed_oxide_against_elastic_silc() {
    let csv = include_str!("../../../docs/validation/conduction-leakage-takagi1999.csv");
    let data = measured(csv, 1, |c| c[0] == "5.8");
    let fields: Vec<_> = data.iter().map(|&(v, j)| (takagi_field(v), j)).collect();
    assert_eq!(data.len(), 15);
    assert_eq!(data[0], (-3.8, 1.093e-9));
    assert_eq!(data[14], (-5.2, 5.029e-8));
    assert!(data
        .windows(2)
        .all(|w| (w[0].0 - w[1].0 - 0.1).abs() < 1e-12));
    assert!((decades(&data) - 1.66).abs() < 0.005);
    let phi = apparent_barrier_ev(&fields).unwrap();
    assert!((phi - 0.910).abs() < 0.0005);

    // Fig. 4 has no paired initial series. Compare directly to the
    // SILC-dominated symbols. The intact Lo channel is a sensitivity
    // check only, never subtracted as if it were a measurement.
    let intact = sio2_film(T_SILC, M_SIO2);
    let mut max_fraction: f64 = 0.0;
    for &(f, j) in &fields {
        assert!(1e9 / f > 1.4); // Fig. 5, inverse field in nm/V
        let base = j_a_per_cm2(&intact, T_SILC / 3.0, -f * T_SILC);
        assert!(base.is_finite() && base > 0.0);
        max_fraction = max_fraction.max(base / j);
        eprintln!("intact at {:.2} MV/cm {base:.2e} vs {j:.2e}", f * 1e-8);
    }
    assert!((max_fraction - 0.151).abs() < 0.0005);

    // Section 5, in SILC_DEPTHS order: min and max log residual,
    // factor, normalized end and worst deviation, FN barrier or reversal.
    let control = [
        (-4.42, 0.52, 2.64e4, 4.94, 4.94, Some(2.594)),
        (-0.78, 2.92, 825.0, 3.69, 3.69, Some(2.234)),
        (3.33, 5.41, 2.56e5, 2.07, 2.07, Some(1.721)),
        (2.27, 3.35, 2.23e3, 0.92, 0.92, Some(1.301)),
        (0.30, 0.82, 6.63, -0.40, 0.52, Some(0.713)),
    ];
    let six = [
        (-4.49, 0.22, 3.07e4, 4.14, 4.71, None),
        (-0.59, 3.37, 2.36e3, 3.96, 3.96, None),
        (2.98, 4.27, 1.86e4, 0.46, 0.83, None),
        (2.35, 3.27, 1.85e3, 0.43, 0.49, Some(1.102)),
        (0.42, 1.07, 11.7, -0.64, 0.64, Some(0.576)),
    ];
    let twelve = [
        (-3.25, 1.67, 1.80e3, 4.92, 4.92, None),
        (0.29, 3.55, 3.54e3, 3.25, 3.25, None),
        (4.03, 6.77, 5.92e6, 2.74, 2.74, None),
        (3.19, 4.35, 2.22e4, 1.11, 1.11, Some(1.373)),
        (1.17, 1.76, 57.6, -0.28, 0.59, None),
    ];
    eprintln!("figure,population,depth_eV,Vg,measured_A_cm2,model_A_cm2,log10_ratio,normalized");
    for (layers, total, table) in [(6, 8462, six), (12, 22744, twelve)] {
        let (lat, pops) = silc_populations(layers);
        let count = pops.iter().map(Vec::len).sum::<usize>();
        assert_eq!(count, total);
        let side = lat.a0().value() * f64::from(SILC_SIDE);
        let sheet = count as f64 / (pops.len() as f64 * side * side);
        eprintln!(
            "{layers} layers, {count} defects, {:.4e} cm^-3",
            sheet / T_SILC * 1e-6
        );
        for (i, depth) in SILC_DEPTHS.into_iter().enumerate() {
            if layers == 6 {
                // Keep the six-layer mean trap count per area, varying
                // only the distribution across the oxide.
                let uniform = uniform_silc_density(depth, 400);
                compare_takagi(
                    "uniform",
                    depth,
                    &data,
                    |f| uniform(f) * sheet * A0 * A0,
                    control[i],
                );
            }
            compare_takagi(
                &format!("M1-{layers}"),
                depth,
                &data,
                |f| silc_density(lat, &pops, depth, 1e13, f),
                table[i],
            );
        }
    }
}

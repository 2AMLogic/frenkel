//! A rate law per layer (M8, #438; `docs/design/m8-stacks.md`, section 10).
//!
//! References are exact where a one-cell layer allows it: a layer one cell
//! thick breaks down at its first defect, so it is exponential with rate
//! `N g(E)` for `N` columns and a constant per-cell rate `g`; two such layers
//! under independent streams give `P(layer 0 first) = N g_0 / (N g_0 + N g_1)`
//! (textbook, competing exponentials). The laws are test stubs,
//! `rate = prefactor (E / 1 GV/m)^4` per second, not physics models; every
//! number is illustrative and `assumed` (`docs/data-provenance.md`, "stack
//! test inputs" and "per-layer law test inputs").
//!
//! The last three tests are the cap interface of the inter-conductor
//! dielectric (#374, `docs/reports/m8-interconductor.md`,
//! `docs/design/m8-stacks.md` section 13): a lateral gap cut into the bulk of
//! the dielectric and the one row along the cap, each with the √E law of #372
//! on a read paper's constants (`common/interconductor.rs`).

mod common;
#[path = "common/interconductor.rs"]
mod interconductor;

use common::lattice;
use frenkel::integrator_validation::TestLaw;
use frenkel::kinetics::GenerationRate;
use frenkel::lattice::NeighbourRule;
use frenkel::stack::{run, Stack, StackError, StackLayer};
use frenkel::stack_validation::{
    power_law, rate_of, EXPONENT, RISE_Z_MIN, SAMPLES, SIDE, STACK_SEED, TEMPERATURE, VOLTAGE,
};
use frenkel::stats::weibull::fit;
use interconductor::{
    cap_interface_layers, cap_interface_stack, preset_law_scaled, BULK_ROWS, E_REF, GAP_CELLS,
    INTERFACE, LINE_CELLS, PRESET_SAMPLES, SEED, T_REF, WEAKENING, Z_MAX,
};

fn law(prefactor: f64) -> TestLaw {
    TestLaw::power_law(EXPONENT, 1.0e9, prefactor).undeclared_scaling()
}

fn one_cell(eps_r: f64) -> StackLayer {
    StackLayer {
        lattice: lattice(SIDE, 1),
        eps_r,
    }
}

fn stack<'a>(layers: &[StackLayer], laws: &[&'a dyn GenerationRate]) -> Stack<'a> {
    Stack::new(
        layers,
        NeighbourRule::Face,
        laws,
        VOLTAGE,
        TEMPERATURE,
        f64::INFINITY,
    )
    .unwrap()
}

#[test]
fn separate_identical_laws_reproduce_the_shared_law_bit_for_bit() {
    let layers = [
        one_cell(8.0),
        StackLayer {
            lattice: lattice(SIDE, 4),
            eps_r: 4.0,
        },
    ];
    let shared = power_law();
    let (a, b) = (power_law(), power_law());
    let s1 = stack(&layers, &[&shared, &shared]);
    let s2 = stack(&layers, &[&a, &b]);
    let r1 = run(&s1, 7, 0, 64).unwrap();
    let r2 = run(&s2, 7, 0, 64).unwrap();
    assert_eq!(r1, r2);
}

#[test]
fn two_identical_layers_with_their_own_laws_follow_the_product_rule() {
    // Same field in both layers, rate 2 N g: exponential, eta = 1 / (2 N g).
    let (a, b) = (power_law(), power_law());
    let st = stack(&[one_cell(8.0), one_cell(8.0)], &[&a, &b]);
    let g = rate_of(st.layer_fields()[0]);
    let eta_single = 1.0 / (f64::from(SIDE * SIDE) * g);
    let t: Vec<f64> = run(&st, STACK_SEED, 0, SAMPLES)
        .unwrap()
        .into_iter()
        .map(|s| s.t_bd.unwrap())
        .collect();
    let f = fit(&t, &[]).unwrap();
    assert!(f.beta_bounds.contains(1.0), "beta {:?}", f.beta_bounds);
    assert!(
        f.eta_bounds.contains(eta_single / 2.0),
        "eta {:?} vs {}",
        f.eta_bounds,
        eta_single / 2.0
    );
}

#[test]
fn a_layer_with_rate_zero_leaves_the_other_layer_alone() {
    let (live, dead) = (law(1.0), law(0.0));
    let st = stack(&[one_cell(8.0), one_cell(4.0)], &[&live, &dead]);
    let g0 = rate_of(st.layer_fields()[0]);
    let eta0 = 1.0 / (f64::from(SIDE * SIDE) * g0);
    let samples = run(&st, STACK_SEED, 0, SAMPLES).unwrap();
    assert!(samples.iter().all(|s| s.layer == Some(0)));
    let t: Vec<f64> = samples.iter().map(|s| s.t_bd.unwrap()).collect();
    let f = fit(&t, &[]).unwrap();
    assert!(f.beta_bounds.contains(1.0), "beta {:?}", f.beta_bounds);
    assert!(
        f.eta_bounds.contains(eta0),
        "eta {:?} vs {eta0}",
        f.eta_bounds
    );
}

#[test]
fn the_first_layer_to_fail_follows_the_competing_exponentials() {
    // Layer 0 is `ratio` times as ready to generate defects as layer 1.
    let mut previous = 0.0;
    for ratio in [0.1, 1.0, 10.0] {
        let (l0, l1) = (law(ratio), law(1.0));
        let st = stack(&[one_cell(8.0), one_cell(4.0)], &[&l0, &l1]);
        let f = st.layer_fields();
        let (r0, r1) = (ratio * rate_of(f[0]), rate_of(f[1]));
        let want = r0 / (r0 + r1);
        let n = SAMPLES as f64;
        let first = run(&st, STACK_SEED, 0, SAMPLES)
            .unwrap()
            .iter()
            .filter(|s| s.layer == Some(0))
            .count() as f64
            / n;
        let se = (want * (1.0 - want) / n).sqrt();
        assert!(
            (first - want).abs() < 4.0 * se,
            "ratio {ratio}: {first} vs {want}"
        );
        assert!(first > previous, "fraction must rise with the layer's rate");
        previous = first;
    }
}

#[test]
fn a_law_count_other_than_the_layer_count_is_refused() {
    let l = power_law();
    let layers = [one_cell(8.0), one_cell(4.0)];
    let d: &dyn GenerationRate = &l;
    for laws in [&[d][..], &[d, d, d][..]] {
        let r = Stack::new(
            &layers,
            NeighbourRule::Face,
            laws,
            VOLTAGE,
            TEMPERATURE,
            f64::INFINITY,
        );
        assert!(matches!(
            r,
            Err(StackError::LawCount { layers: 2, laws: n }) if n == laws.len()
        ));
    }
}

/// Relative permittivities of the interfacial SiO2 layer (stoichiometric) and
/// of the high-k layer, as in stack #1 of Padovani and La Torraca 2023
/// (doi:10.1016/j.mee.2023.112080, Table 4) [read]. Only these two numbers
/// and the field division come from the paper; the rate laws are stubs.
const EPS_SIO2: f64 = 3.9;
const EPS_HIGH_K: f64 = 21.0;
/// Rate prefactor of the high-k stub law, 1/s at 1 GV/m, chosen so that the
/// first layer to fail changes along the sweep (assumed, not a measurement).
const HIGH_K_PREFACTOR: f64 = 200.0;

#[test]
fn bilayer_interlayer_sweep_matches_the_analytic_field_division() {
    // Consistency check, not a published reproduction: the paper's own
    // simulations come from a closed simulator and are not reference data
    // here (`docs/literature/sio2-high-k-bilayer.md`).
    // E_1 = V / [d1 + d2 eps1/eps2] for the SiO2 layer; E_2 = E_1 eps1/eps2.
    let d = common::A0;
    let (sio2, hk) = (law(1.0), law(HIGH_K_PREFACTOR));
    let mut previous = 2.0;
    let mut first = Vec::new();
    for n_sio2 in 1..=4_u32 {
        let layers = [
            StackLayer {
                lattice: lattice(SIDE, n_sio2),
                eps_r: EPS_SIO2,
            },
            one_cell(EPS_HIGH_K),
        ];
        let st = stack(&layers, &[&sio2, &hk]);
        let e0 = VOLTAGE / (f64::from(n_sio2) * d + d * EPS_SIO2 / EPS_HIGH_K);
        let e1 = e0 * EPS_SIO2 / EPS_HIGH_K;
        let f = st.layer_fields();
        assert!((f[0] - e0).abs() < 1e-6 * e0, "{n_sio2}: {} vs {e0}", f[0]);
        assert!((f[1] - e1).abs() < 1e-6 * e1, "{n_sio2}: {} vs {e1}", f[1]);
        let samples = run(&st, STACK_SEED, 0, SAMPLES).unwrap();
        let n = SAMPLES as f64;
        let frac = samples.iter().filter(|s| s.layer == Some(0)).count() as f64 / n;
        if n_sio2 == 1 {
            // Both layers one cell thick: competing exponentials, exact.
            let (r0, r1) = (rate_of(e0), HIGH_K_PREFACTOR * rate_of(e1));
            let want = r0 / (r0 + r1);
            let se = (want * (1.0 - want) / n).sqrt();
            assert!((frac - want).abs() < 4.0 * se, "{frac} vs {want}");
        }
        // A thicker SiO2 layer lowers both fields and needs more defects in
        // a column, so it fails first no more often.
        assert!(frac <= previous, "n_sio2 {n_sio2}: {frac} > {previous}");
        previous = frac;
        first.push(frac);
    }
    // The first layer to fail changes along the sweep.
    assert!(first[0] > 0.5, "{first:?}");
    assert!(first[3] < 0.5, "{first:?}");
}

#[test]
fn the_published_degradation_index_arithmetic_is_reproduced() {
    // DI = (F_BD,IL / F_BD,HK) (kappa_IL / kappa_HK), Padovani and La Torraca
    // 2023, eq. (6), Table 4 [read]: 0.7 for stack #1, 1.07 for stack #2.
    let di = |kappa_il: f64| (15.0 / 4.0) * kappa_il / 21.0;
    assert!((di(3.9) - 0.7).abs() < 0.01);
    assert!((di(6.0) - 1.07).abs() < 0.01);
    assert!(di(3.9) < 1.0 && di(6.0) > 1.0);
}

/// The first layer to break down in each sample of the cap-interface sweep:
/// the interface's rate at the reference condition is `r` times the bulk's,
/// for each `r` of [`WEAKENING`], under the same seed. Both layers carry the
/// permittivity of the SiCOH preset (`materials::SICOH`, 3.0), the paper's
/// material, and both take the gap field.
fn cap_interface_first(across: u32) -> Vec<Vec<Option<usize>>> {
    let eps = frenkel::materials::sicoh()
        .spread(frenkel::materials::Quantity::Permittivity)
        .expect("a read source gives the permittivity of SiCOH")
        .1;
    WEAKENING
        .iter()
        .map(|&r| {
            let layers = cap_interface_layers(eps, across);
            let (bulk, interface) = (preset_law_scaled(1.0), preset_law_scaled(r));
            let st = cap_interface_stack(&layers, &[&bulk, &interface], E_REF, T_REF);
            // Parallel slabs: the same lateral field in both, `V / s`.
            let f = st.layer_fields();
            assert!(
                (f[0] - E_REF).abs() < 1e-9 * E_REF && (f[0] - f[1]).abs() < 1e-9 * E_REF,
                "{f:?}"
            );
            let first: Vec<Option<usize>> = run(&st, SEED, 0, PRESET_SAMPLES)
                .unwrap()
                .into_iter()
                .map(|s| s.layer)
                .collect();
            assert!(
                first.iter().all(Option::is_some),
                "no end time: nothing is censored"
            );
            first
        })
        .collect()
}

/// Fraction of the samples that broke down in the cap interface, and its
/// binomial standard error.
fn interface_share(first: &[Option<usize>]) -> (f64, f64) {
    let n = first.len() as f64;
    let f = first.iter().filter(|&&l| l == Some(INTERFACE)).count() as f64 / n;
    (f, (f * (1.0 - f) / n).sqrt())
}

/// Every sample that breaks down in the cap interface at one rate ratio does
/// so at every larger one, so the count never falls: `r` is a power of two,
/// so each interface cell's time scales by exactly `1 / r` and nothing else
/// changes.
fn assert_interface_monotone_per_sample(sweep: &[Vec<Option<usize>>]) {
    for (i, a) in sweep.iter().enumerate() {
        for (j, b) in sweep.iter().enumerate().skip(i + 1) {
            let left = a
                .iter()
                .zip(b)
                .filter(|&(&x, &y)| x == Some(INTERFACE) && y != Some(INTERFACE))
                .count();
            assert_eq!(
                left, 0,
                "r {} -> {}: {left} samples left the interface",
                WEAKENING[i], WEAKENING[j]
            );
        }
    }
    let counts: Vec<usize> = sweep
        .iter()
        .map(|l| l.iter().filter(|&&x| x == Some(INTERFACE)).count())
        .collect();
    println!("cap-interface counts along the sweep: {counts:?}");
    assert!(counts.windows(2).all(|w| w[0] <= w[1]), "{counts:?}");
}

#[test]
fn weakening_the_cap_interface_moves_the_breakdown_into_it() {
    // The cap interface is its own layer with its own law. Weakening it
    // (a higher rate at the reference condition) moves the first breakdown
    // into it; strengthening it moves the breakdown out.
    let sweep = cap_interface_first(GAP_CELLS);
    assert_interface_monotone_per_sample(&sweep);
    let shares: Vec<(f64, f64)> = sweep.iter().map(|l| interface_share(l)).collect();
    println!("cap-interface shares along the sweep: {shares:?}");
    for w in shares.windows(2) {
        assert!(w[1].0 > w[0].0, "{shares:?}");
    }
    // Equal laws: the interface is one of the four rows of the gap, and
    // joining columns into the larger bulk lattice can only shorten the
    // bulk's time, so its share is at most its column share, exactly.
    let (equal, se_equal) = shares[1];
    let column_share = 1.0 / f64::from(BULK_ROWS + 1);
    assert!(
        equal <= column_share + Z_MAX * se_equal,
        "equal laws: {equal} against the column share {column_share}"
    );
    // Four times weaker: the interface takes more than half of the
    // breakdowns; four times stronger: almost none.
    let (weak, se_weak) = shares[3];
    let (strong, se_strong) = shares[0];
    assert!(
        weak > 0.5 && weak - Z_MAX * se_weak > column_share,
        "{weak}"
    );
    assert!(strong < 0.05, "{strong}");
    let rise = |a: f64, b: f64, sea: f64, seb: f64| (b - a) / (sea.powi(2) + seb.powi(2)).sqrt();
    assert!(rise(equal, weak, se_equal, se_weak) > RISE_Z_MIN);
    assert!(rise(strong, equal, se_strong, se_equal) > RISE_Z_MIN);
}

#[test]
fn in_a_one_cell_gap_the_cap_interface_share_is_the_competing_exponentials() {
    // Both layers one cell across: every cell spans the gap, so each layer
    // is exponential with rate (its cells) x (its rate). The interface has
    // `LINE_CELLS` cells and the bulk `LINE_CELLS x BULK_ROWS`.
    let sweep = cap_interface_first(1);
    assert_interface_monotone_per_sample(&sweep);
    for (first, &r) in sweep.iter().zip(&WEAKENING) {
        let cells = f64::from(LINE_CELLS);
        let exact = (cells * r) / (cells * r + cells * f64::from(BULK_ROWS));
        let (f, _) = interface_share(first);
        // The reference is exact: the binomial error of the exact p alone.
        let se = (exact * (1.0 - exact) / PRESET_SAMPLES as f64).sqrt();
        let z = (f - exact) / se;
        println!("one-cell gap r = {r}: interface share {f:.4}, exact {exact:.4}, z = {z:.2}");
        assert!(z.abs() < Z_MAX, "r {r}: {f} vs exact {exact}, z = {z}");
    }
}

/// Suzumura et al. 2006, Structure A at 250 °C: FSG (k about 3.7) with a SiN
/// cap. Their Poole–Frenkel fit of Fig. 7(b) gives the interface k = 4.9,
/// which they read as the path the Cu ions drift along.
#[test]
fn the_fitted_interface_permittivity_makes_the_interface_the_weak_path_at_low_field() {
    use frenkel::kinetics::sqrt_e::{suzumura_2006, IonFlux, SqrtE, SUZUMURA2006};
    use frenkel::materials::{cap_interface, sio2, MaterialSet, Quantity};
    use interconductor::{assumed, g_at};

    let lowest = |set: &MaterialSet| set.spread(Quantity::Permittivity).unwrap().0;
    let (bulk_k, interface_k) = (lowest(&sio2()), lowest(&cap_interface()));
    assert_eq!((bulk_k, interface_k), (3.7, 4.9));
    // The zero-field energy of the same structure: the intercept of the
    // plotted line of Fig. 10. It cancels at the reference temperature.
    let ea0_ev = sio2()
        .values(Quantity::LifetimeActivationEnergy)
        .find(|e| e.parameter.source() == frenkel::parameter::Source::Citation(SUZUMURA2006))
        .expect("Structure A lifetime activation energy from Suzumura et al.")
        .parameter;
    assert_eq!(ea0_ev.unit(), "eV");
    let ea0 = frenkel::parameter::Parameter::new(
        ea0_ev.value() * frenkel::constants::ELEMENTARY_CHARGE.value(),
        "J",
        ea0_ev.source(),
        None,
    );
    let (e_ref, t_ref) = (3.13e8, 523.15);
    let law = |k: f64| {
        SqrtE::new(
            assumed(1.0, "1/s"),
            assumed(e_ref, "V/m"),
            assumed(t_ref, "K"),
            ea0,
            g_at(k),
        )
        .unwrap()
        .with_ion_flux(IonFlux::PooleFrenkel)
        .with_validity(suzumura_2006::STRUCTURE_A_VALIDITY)
    };
    let (bulk, interface) = (law(bulk_k), law(interface_k));
    let layers = cap_interface_layers(bulk_k, GAP_CELLS);
    // The five fields of Fig. 7, from the reference field down.
    let fields_mv_cm = [3.13, 2.5, 1.88, 1.25, 0.63];
    let column_share = 1.0 / f64::from(BULK_ROWS + 1);
    let mut shares = Vec::new();
    for field in fields_mv_cm {
        let st = cap_interface_stack(&layers, &[&bulk, &interface], field * 1.0e8, t_ref);
        let first: Vec<Option<usize>> = run(&st, SEED, 0, PRESET_SAMPLES)
            .unwrap()
            .into_iter()
            .map(|s| s.layer)
            .collect();
        let (f, se) = interface_share(&first);
        println!("Suzumura Structure A at {field} MV/cm: interface share {f:.4} +- {se:.4}");
        shares.push((f, se));
    }
    // Equal at the reference field (at most the column share), and a larger
    // share the lower the field.
    assert!(
        shares[0].0 <= column_share + Z_MAX * shares[0].1,
        "{:?}",
        shares[0]
    );
    assert!(shares.windows(2).all(|w| w[1].0 >= w[0].0), "{shares:?}");
    let rise = (shares[4].0 - column_share) / shares[4].1;
    assert!(rise > Z_MAX, "{shares:?}");
}

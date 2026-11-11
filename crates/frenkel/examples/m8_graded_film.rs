//! Breakdown of a graded film and of two-layer stacks on **one** lattice,
//! against the independent-layers weakest-link model.
//!
//! ```text
//! cargo run --release --example m8_graded_film
//! ```
//!
//! Three studies (`docs/design/m8-stacks.md`, section 11):
//!
//! 1. A 6 nm film graded linearly in barrier, mass and permittivity under the
//!    injection-energy law at +2 V, cut into `N` depth steps. The lattice is
//!    the same for every `N` (24 cell layers of 0.25 nm) and so are the random
//!    variates; only the drive of each cell layer changes. Printed: the median
//!    time of the one-lattice run and of the independent-layers run (one
//!    lattice per step, minimum over steps), and the convergence order of the
//!    one-lattice run. Section 1c repeats the film against voltage (up to the
//!    law's 6.5 V limit) to show that a cathode-side step keeps zero delivered
//!    energy, so the film stays censored (design note, section 12).
//! 2. Two uniform layers of equal thickness whose rates differ by a ratio `r`,
//!    on one lattice and as independent layers.
//! 3. The limit of a film in which every layer but one has rate `eps` times
//!    that layer's: `eps = 0` never breaks down; `eps > 0` approaches the
//!    single layer's time only as `eps -> 1`.
//!
//! Every input is illustrative (`Source::Assumed`), not material data; the
//! law's constants are `HydrogenRelease`'s (`docs/data-provenance.md`) and
//! its use for an interface energy is `unverified`
//! (`docs/design/m2-kinetics.md`, section 6). Absolute times are
//! uncalibrated: only ratios between the rows are meaningful.

use frenkel::conduction::stack::{SeriesCircuit, StackIv, StackState};
use frenkel::conduction::{Conduction, ConductionLayer, DirectTunnelling, GradedLayer, Grading};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE};
use frenkel::fields::{solve_stack_uncharged, Layer};
use frenkel::kinetics::injection_energy::InjectionEnergy;
use frenkel::kinetics::{Drive, GenerationRate};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::parameter::{Parameter, Source};
use frenkel::stack::{self, OneLattice, Stack, StackLayer};

const T_K: f64 = 413.15;
const A0: f64 = 0.25e-9;
const FILM: f64 = 6.0e-9;
const CELL_LAYERS: u32 = 24;
const SIDE: u32 = 6;
const SAMPLES: u64 = 192;
const SEED: u64 = 468_001;
const VOLTAGE: f64 = 2.0;
const FLUX: f64 = 1.0e19;

fn assumed(v: f64, unit: &'static str) -> Parameter {
    Parameter::new(v, unit, Source::Assumed, None)
}

fn lattice(layers: u32) -> Lattice {
    Lattice::from_cells(SIDE, SIDE, layers, assumed(A0, "m")).unwrap()
}

/// The median of `times` over all samples, a censored sample counting as
/// infinite; `None` if the median is censored.
fn median(times: impl IntoIterator<Item = Option<f64>>) -> Option<f64> {
    let mut t: Vec<f64> = times
        .into_iter()
        .map(|t| t.unwrap_or(f64::INFINITY))
        .collect();
    t.sort_by(f64::total_cmp);
    t.get(t.len() / 2).copied().filter(|x| x.is_finite())
}

fn log10(t: Option<f64>) -> String {
    t.map_or_else(|| "censored".to_owned(), |t| format!("{:.3}", t.log10()))
}

fn one_lattice_median(one: &OneLattice<'_>) -> (Option<f64>, Vec<f64>) {
    let runs = stack::run_one_lattice(one, SEED, 0, SAMPLES).unwrap();
    let nz = one.lattice().dims().2 as usize;
    let mut share = vec![0.0; nz];
    let mut n = 0.0_f64;
    for r in &runs {
        if let Some(d) = &r.path_depths {
            let total: u32 = d.iter().sum();
            for (s, &c) in share.iter_mut().zip(d) {
                *s += f64::from(c) / f64::from(total);
            }
            n += 1.0;
        }
    }
    for s in &mut share {
        *s /= n.max(1.0);
    }
    (median(runs.iter().map(|r| r.result.t_bd)), share)
}

fn independent_median(st: &Stack<'_>) -> Option<f64> {
    let runs = stack::run(st, SEED, 0, SAMPLES).unwrap();
    median(runs.iter().map(|r| r.t_bd))
}

/// The drives of a graded film cut into `n` depth steps: the field of the
/// uncharged stack, and the flux and delivered energy of the conduction solve.
fn graded_drives(n: usize) -> (Vec<Drive>, Vec<f64>) {
    graded_drives_at(n, VOLTAGE)
}

/// [`graded_drives`] at stack voltage `v`.
fn graded_drives_at(n: usize, v: f64) -> (Vec<Drive>, Vec<f64>) {
    let phi = Grading::linear(3.0, 1.5);
    let mass = Grading::linear(0.5, 0.3);
    let eps = Grading::linear(3.9, 20.0);
    let film = GradedLayer::new(FILM, phi, mass, eps, n, Source::Assumed).unwrap();
    let layers: Vec<ConductionLayer> = film.expand().unwrap();
    let t = FILM / n as f64;
    let fields_in: Vec<Layer> = (0..n)
        .map(|k| Layer::new(t, eps.at((k as f64 + 0.5) / n as f64)))
        .collect();
    let field = solve_stack_uncharged(&fields_in, v).unwrap().field;

    let q = ELEMENTARY_CHARGE.value();
    let dt =
        DirectTunnelling::new(assumed(5.0 * q, "J"), assumed(ELECTRON_MASS.value(), "kg")).unwrap();
    let mechanisms: Vec<Box<dyn Conduction>> = vec![Box::new(dt)];
    let circuit = SeriesCircuit::new(assumed(0.0, "ohm"), assumed(0.0, "S")).unwrap();
    let iv = StackIv::new(layers, lattice(CELL_LAYERS), mechanisms, T_K, circuit).unwrap();
    let inj = iv
        .injection(
            &StackState {
                defects: &[],
                spot: None,
            },
            v,
        )
        .unwrap();
    let drives = (0..n)
        .map(|k| {
            Drive::new(T_K)
                .with_field(field[k])
                .with_voltage(field[k] * t)
                .with_injected_flux(inj.flux)
                .with_carrier_energy(inj.layer_energy[k])
        })
        .collect();
    let specs = (0..n)
        .map(|k| eps.at((k as f64 + 0.5) / n as f64))
        .collect();
    (drives, specs)
}

/// Delivered energy linear in depth from 2.2 eV to 2.8 eV at the constant
/// flux [`FLUX`], with the permittivity grading of the film.
fn smooth_drives(n: usize) -> (Vec<Drive>, Vec<f64>) {
    let q = ELEMENTARY_CHARGE.value();
    let eps = Grading::linear(3.9, 20.0);
    let t = FILM / n as f64;
    let energy = Grading::linear(2.2, 2.8);
    let eps_k: Vec<f64> = (0..n)
        .map(|k| eps.at((k as f64 + 0.5) / n as f64))
        .collect();
    let drives = (0..n)
        .map(|k| {
            Drive::new(T_K)
                .with_field(VOLTAGE / FILM)
                .with_voltage(VOLTAGE / FILM * t)
                .with_injected_flux(FLUX)
                .with_carrier_energy(energy.at((k as f64 + 0.5) / n as f64) * q)
        })
        .collect();
    (drives, eps_k)
}

/// One film given as `n` depth steps of equal thickness: the median time of
/// the one-lattice run and of the independent-layers run, and the mean share
/// of the spanning cluster per cell layer of the one-lattice run.
fn film(
    law: &InjectionEnergy,
    rule: NeighbourRule,
    drives: &[Drive],
    eps: &[f64],
) -> (Option<f64>, Option<f64>, Vec<f64>) {
    let n = drives.len();
    let per = CELL_LAYERS / u32::try_from(n).unwrap();
    let depth: Vec<Drive> = drives
        .iter()
        .flat_map(|d| std::iter::repeat_n(*d, per as usize))
        .collect();
    let one = OneLattice::new(lattice(CELL_LAYERS), rule, law, &depth, f64::INFINITY).unwrap();
    let (m_one, share) = one_lattice_median(&one);
    let layers: Vec<StackLayer> = eps
        .iter()
        .map(|&eps_r| StackLayer {
            lattice: lattice(per),
            eps_r,
        })
        .collect();
    let laws: Vec<&dyn GenerationRate> = vec![law; n];
    let energies: Vec<f64> = drives.iter().map(|d| d.carrier_energy.unwrap()).collect();
    let st = Stack::new(&layers, rule, &laws, VOLTAGE, T_K, f64::INFINITY)
        .unwrap()
        .with_injection(drives[0].injected_flux.unwrap(), &energies)
        .unwrap();
    (m_one, independent_median(&st), share)
}

fn main() {
    let law = InjectionEnergy::new();
    let law_dyn: &dyn GenerationRate = &law;
    let rule = NeighbourRule::default();

    // 1a. The graded film with the drives of the conduction solve.
    println!("# 1a. linearly graded 6 nm film, +2 V, drives from the conduction solve");
    println!("# one lattice of {SIDE}x{SIDE}x{CELL_LAYERS} cells of 0.25 nm, {SAMPLES} samples, one seed");
    println!("steps, log10 median one-lattice [s], log10 median independent layers [s]");
    for n in [2_usize, 3, 4, 6, 8, 12, 24] {
        let (drives, eps) = graded_drives(n);
        let (m_one, m_ind, _) = film(&law, rule, &drives, &eps);
        println!("{n}, {}, {}", log10(m_one), log10(m_ind));
    }
    let (drives, _) = graded_drives(6);
    println!(
        "# N=6 delivered energy [eV] and rate [1/s] per step: {}",
        drives
            .iter()
            .map(|d| format!(
                "{:.3} {:.2e}",
                d.carrier_energy.unwrap() / ELEMENTARY_CHARGE.value(),
                law.rate(d)
            ))
            .collect::<Vec<_>>()
            .join("; ")
    );

    // 1b. The same film with a smooth, strictly positive energy profile.
    println!("\n# 1b. the same film with the delivered energy linear in depth, 2.2 eV to 2.8 eV");
    println!("# (illustrative; the flux is the constant {FLUX:e} 1/(m^2 s))");
    println!("steps, log10 median one-lattice [s], log10 median independent layers [s]");
    let mut one_medians = Vec::new();
    let mut last_share = Vec::new();
    for n in [2_usize, 3, 4, 6, 8, 12, 24] {
        let (drives, eps) = smooth_drives(n);
        let (m_one, m_ind, share) = film(&law, rule, &drives, &eps);
        println!("{n}, {}, {}", log10(m_one), log10(m_ind));
        one_medians.push((n, m_one));
        if n == 6 {
            last_share = share;
        }
    }
    // Observed order from successive halvings of the step.
    let get = |n: usize| {
        one_medians
            .iter()
            .find(|(k, _)| *k == n)
            .and_then(|(_, m)| m.map(f64::log10))
    };
    for (a, b, c) in [(3, 6, 12), (6, 12, 24), (2, 4, 8)] {
        if let (Some(x), Some(y), Some(z)) = (get(a), get(b), get(c)) {
            let p = ((x - y) / (y - z)).abs().log2();
            println!(
                "# order from N={a},{b},{c}: |d1|={:.4} |d2|={:.4} decades, p = {p:.2}",
                (x - y).abs(),
                (y - z).abs()
            );
        }
    }
    println!("# mean share of the spanning cluster per cell layer (N=6), electrode at +2 V first:");
    println!(
        "# {}",
        last_share
            .iter()
            .map(|s| format!("{s:.3}"))
            .collect::<Vec<_>>()
            .join(" ")
    );

    // 1c. Where the graded film can break down at all: the lowest voltage at
    // which every step receives a non-zero delivered energy.
    println!(
        "\n# 1c. the same film (N=6) against voltage: smallest delivered energy over the steps"
    );
    println!("V [V], min delivered energy [eV], log10 median one-lattice [s]");
    for v in [2.0_f64, 3.0, 4.0, 5.0, 6.0, 6.5] {
        let (drives, _) = graded_drives_at(6, v);
        let emin = drives
            .iter()
            .map(|d| d.carrier_energy.unwrap() / ELEMENTARY_CHARGE.value())
            .fold(f64::INFINITY, f64::min);
        let depth: Vec<Drive> = drives
            .iter()
            .flat_map(|d| std::iter::repeat_n(*d, 4))
            .collect();
        let one = OneLattice::new(lattice(CELL_LAYERS), rule, &law, &depth, f64::INFINITY).unwrap();
        let (m, _) = one_lattice_median(&one);
        println!("{v}, {emin:.3}, {}", log10(m));
    }

    // 2. Two layers, a range of rate ratios.
    println!("\n# 2. two layers of 12 cells, rate ratio r = rate(layer 1) / rate(layer 0)");
    println!(
        "r, log10 median one-lattice, log10 median independent, one-lattice path share in layer 1"
    );
    let q = ELEMENTARY_CHARGE.value();
    let e0 = 2.4 * q;
    let flux = FLUX;
    for exp in [-4_i32, -3, -2, -1, 0, 1, 2, 3, 4] {
        let r = 10_f64.powi(exp);
        // The law's rate goes as E_c^38 at fixed flux.
        let e1 = e0 * r.powf(1.0 / 38.0);
        let layers = [
            StackLayer {
                lattice: lattice(12),
                eps_r: 3.9,
            },
            StackLayer {
                lattice: lattice(12),
                eps_r: 3.9,
            },
        ];
        let st = Stack::new(
            &layers,
            rule,
            &[law_dyn, law_dyn],
            VOLTAGE,
            T_K,
            f64::INFINITY,
        )
        .unwrap()
        .with_injection(flux, &[e0, e1])
        .unwrap();
        let one = st.one_lattice(&law).unwrap();
        let (m_one, share) = one_lattice_median(&one);
        let m_ind = independent_median(&st);
        let in_layer_1: f64 = share[12..].iter().sum();
        println!(
            "1e{exp}, {}, {}, {in_layer_1:.3}",
            log10(m_one),
            log10(m_ind)
        );
    }

    // 3. Limit: all layers but the first at `eps` times its rate.
    println!("\n# 3. film of 4 layers of 6 cells; layer 0 at rate 1, the others at eps");
    let single = {
        let st = Stack::new(
            &[StackLayer {
                lattice: lattice(6),
                eps_r: 3.9,
            }],
            rule,
            &[law_dyn],
            VOLTAGE,
            T_K,
            f64::INFINITY,
        )
        .unwrap()
        .with_injection(flux, &[e0])
        .unwrap();
        independent_median(&st)
    };
    println!(
        "# single film of layer 0 (6 cells): log10 median {}",
        log10(single)
    );
    println!("eps, log10 median one-lattice (24 cells), ratio to single layer [decades]");
    for eps in [0.0_f64, 1e-6, 1e-4, 1e-2, 1.0] {
        let en = if eps == 0.0 {
            0.0
        } else {
            e0 * eps.powf(1.0 / 38.0)
        };
        let layers: Vec<StackLayer> = (0..4)
            .map(|_| StackLayer {
                lattice: lattice(6),
                eps_r: 3.9,
            })
            .collect();
        let st = Stack::new(&layers, rule, &[law_dyn; 4], VOLTAGE, T_K, f64::INFINITY)
            .unwrap()
            .with_injection(flux, &[e0, en, en, en])
            .unwrap();
        let one = st.one_lattice(&law).unwrap();
        let (m, _) = one_lattice_median(&one);
        let gap = m.zip(single).map_or_else(
            || "n/a".to_owned(),
            |(a, b)| format!("{:.3}", (a / b).log10()),
        );
        println!("{eps:e}, {}, {gap}", log10(m));
    }
}

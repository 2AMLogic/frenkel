//! Step B of issue #192: a small-cluster screen of a bond-counting growth
//! weight against the library's rule.
//!
//! ```text
//! cargo run --release --example m7_dbm_screen
//! RAYON_NUM_THREADS=2 cargo run --release --example m7_dbm_screen
//! ```
//!
//! The library rule (`frenkel::dbm::run`) weighs a candidate cell by
//! `(E / E_max)^eta`, with `E` its largest field to the grown set. On the
//! ideal-conductor path every grown cell sits at the origin's voltage, so
//! the field on each grown-free face of a candidate is the same,
//! `|u - V_origin| / h`, and the largest-face rule is the site-potential
//! rule (`docs/reports/m7-dbm-statistics.md`, section 3.1).
//!
//! The candidate rule screened here is the bond-counting one: the weight of
//! a cell is `(n_f E / max over cells of n_f E)^eta`, with `n_f` the number
//! of its faces that touch the grown set or the origin. Whether a read
//! source supports this form is **not established**
//! (`docs/design/m7-growth.md`, section 4: **[unchecked]**). It is a
//! screening candidate, and it is confined to this example: the library
//! growth rule, `DbmRecord` and the determinism tests are untouched.
//!
//! The example replays the growth loop of `dbm::run` (same draw
//! `rng::stream(seed, sample, k)`, same cumulative-sum selection, candidate
//! fields from `dbm::candidate_fields`) with a switchable weight. Its
//! largest-face arm is compared with the library's own ensemble; the report
//! states the comparison. Every input is `assumed`
//! (`docs/data-provenance.md`, row "`m7_dbm_screen` inputs").
//! Output is bit-identical on any thread count.

use frenkel::dbm::{self, DbmOptions, DbmRecord, DbmSpec, StopReason};
use frenkel::dbm_stats::{rms_gyration_dimension, run_ensemble, GyrationCentre, GyrationWindow};
use frenkel::dbm_validation::{
    dla_effective_dimension, dla_effective_dimension_range, radial_spec, RadialCase,
    DLA_CORRECTIONS as C,
};
use frenkel::rng;

/// The screen: a rim of radius 30, masses 20 to 100, 32 runs.
const SCREEN: RadialCase = RadialCase {
    outer_radius: 30,
    window: GyrationWindow {
        n_min: 20,
        n_max: 100,
        points: 8,
    },
    seed: 192_001,
    runs: 32,
};

/// The masses at which `R_M / R_gyr` is reported.
const OFFSET_MASSES: [u32; 3] = [25, 50, 100];

#[derive(Clone, Copy, PartialEq, Eq)]
enum Rule {
    /// The library's rule: the candidate's largest face field.
    Largest,
    /// The candidate: the sum of the field over the grown faces.
    Bonds,
}

/// One run with the chosen weight, as `dbm::run` otherwise.
fn grow(spec: &DbmSpec, rule: Rule, seed: u64, sample: u32) -> DbmRecord {
    let grid = &spec.grid;
    let origin = &spec.conductors[spec.origin].cells;
    let mut in_cluster = vec![false; grid.cell_count()];
    for &c in origin {
        in_cluster[c as usize] = true;
    }
    let eta = spec.eta.value();
    let mut grown: Vec<u32> = Vec::new();
    let mut chosen_field = Vec::new();
    let mut stop = StopReason::StepLimit;
    for k in 0..spec.max_steps {
        let fields =
            dbm::candidate_fields(spec, &DbmOptions::default(), &grown).expect("candidate fields");
        if fields.is_empty() {
            stop = StopReason::NoCandidate;
            break;
        }
        let scored: Vec<(u32, f64, f64)> = fields
            .iter()
            .map(|&(cell, e)| {
                let faces = grid
                    .neighbours(cell as usize)
                    .filter(|&j| in_cluster[j])
                    .count() as f64;
                let w = match rule {
                    Rule::Largest => e,
                    Rule::Bonds => faces * e,
                };
                (cell, e, w)
            })
            .collect();
        let w_max = scored.iter().map(|s| s.2).fold(0.0_f64, f64::max);
        let weight = |w: f64| (w / w_max).powf(eta);
        let total: f64 = scored.iter().map(|s| weight(s.2)).sum();
        let target = rng::uniform(&mut rng::stream(seed, sample, k)) * total;
        let mut chosen = None;
        let mut cumulative = 0.0;
        for s in &scored {
            let w = weight(s.2);
            cumulative += w;
            if cumulative > target {
                chosen = Some(*s);
                break;
            }
            if w > 0.0 {
                chosen = Some(*s);
            }
        }
        let (cell, e, _) = chosen.expect("the strongest candidate has weight 1");
        in_cluster[cell as usize] = true;
        grown.push(cell);
        chosen_field.push(e);
    }
    let steps = grown.len() as u32;
    DbmRecord {
        stop,
        steps,
        grown,
        chosen_field,
        contacts: Vec::new(),
        path_resistance: Vec::new(),
        terminal_charge: Vec::new(),
        energy: None,
    }
}

fn ensemble(spec: &DbmSpec, rule: Rule) -> Vec<DbmRecord> {
    rng::run_samples(0, SCREEN.runs, |s| grow(spec, rule, SCREEN.seed, s)).expect("sample count")
}

/// `R_M / R_gyr` of the ensemble at mass `m`, as in the report.
fn offset(spec: &DbmSpec, records: &[DbmRecord], m: u32) -> f64 {
    let origin = &spec.conductors[spec.origin].cells;
    let at = |c| {
        rms_gyration_dimension(&spec.grid, origin, records, &[m - 1, m], c)
            .expect("rms")
            .rms_radius[1]
    };
    let (g, c) = (at(GyrationCentre::Seed), at(GyrationCentre::CentreOfMass));
    (g * g - c * c).max(0.0).sqrt() / g
}

/// The off-lattice DLA `R_M / R_gyr` at mass `m` from the published fits
/// (`DLA_CORRECTIONS`).
fn dla_offset(m: u32) -> f64 {
    let n = f64::from(m);
    let (s, c) = (n.powf(1.0 / C.dimension), n.powf(-C.exponent));
    let g = C.gyration_amplitude * s * (1.0 + C.gyration_correction * c);
    let o = C.offset_amplitude * s * (1.0 + C.offset_correction * c);
    o / g
}

fn report(name: &str, spec: &DbmSpec, records: &[DbmRecord]) {
    let origin = &spec.conductors[spec.origin].cells;
    let masses = SCREEN.window.masses().expect("window");
    let est = rms_gyration_dimension(
        &spec.grid,
        origin,
        records,
        &masses,
        GyrationCentre::CentreOfMass,
    )
    .expect("dimension");
    let ratios: Vec<String> = OFFSET_MASSES
        .iter()
        .map(|&m| format!("{:.3}", offset(spec, records, m)))
        .collect();
    println!(
        "| {name} | {:.3} | {:.3} | {} |",
        est.dimension,
        est.dimension_standard_error,
        ratios.join(" | ")
    );
}

fn main() {
    let spec = radial_spec(&SCREEN);
    let masses = SCREEN.window.masses().expect("window");
    let library = run_ensemble(&spec, SCREEN.seed, 0, SCREEN.runs).expect("library ensemble");
    let largest = ensemble(&spec, Rule::Largest);
    let bonds = ensemble(&spec, Rule::Bonds);

    let same = library
        .iter()
        .zip(&largest)
        .filter(|(a, b)| a.grown == b.grown)
        .count();
    println!(
        "Screen (seed {}, {} runs, rim radius {} cells, masses {} to {}, {} masses).\n",
        SCREEN.seed,
        SCREEN.runs,
        SCREEN.outer_radius,
        SCREEN.window.n_min,
        SCREEN.window.n_max,
        masses.len()
    );
    println!(
        "Replay check: the largest-face arm reproduces the library's grown cells in {same} of {} runs.\n",
        SCREEN.runs
    );
    let header: Vec<String> = OFFSET_MASSES
        .iter()
        .map(|m| format!("`R_M / R_gyr` (N = {m})"))
        .collect();
    println!(
        "| rule | `D` (ensemble rms, centre of mass) | SE_D | {} |",
        header.join(" | ")
    );
    println!("|---|---|---|{}", "---|".repeat(OFFSET_MASSES.len()));
    report("library (`dbm::run`)", &spec, &library);
    report("largest face (replay)", &spec, &largest);
    report("bond counting", &spec, &bonds);
    let dla: Vec<String> = OFFSET_MASSES
        .iter()
        .map(|&m| format!("{:.3}", dla_offset(m)))
        .collect();
    let (lo, hi) = dla_effective_dimension_range(&masses, GyrationCentre::CentreOfMass);
    println!(
        "| off-lattice DLA (published fits) | {:.3} | range {:.3} to {:.3} | {} |",
        dla_effective_dimension(&C, &masses, GyrationCentre::CentreOfMass),
        lo,
        hi,
        dla.join(" | ")
    );
}

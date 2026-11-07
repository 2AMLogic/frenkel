//! DBM growth (issue #63): the growth law at its limits, the stopping rules,
//! the contact record and the refused specs.
//!
//! Every `eta`, threshold, voltage, cell size and seed here is a test input
//! (`Source::Assumed`; `docs/data-provenance.md`, row "`dbm` test inputs").

use frenkel::dbm::{
    run, Conductor, Contact, DbmError, DbmSpec, StopReason, StopSet, EXPONENT_UNIT, FIELD_UNIT,
    VOLTAGE_UNIT,
};
use frenkel::numerics::stencil::{self, Grid, Problem, Settings};
use frenkel::parameter::{Parameter, ParameterError, Source};
use frenkel::rng;

const H: f64 = 1e-9;
const SEED: u64 = 63_001;

fn volts(v: f64) -> Parameter {
    Parameter::new(v, VOLTAGE_UNIT, Source::Assumed, None)
}

fn eta(x: f64) -> Parameter {
    Parameter::new(x, EXPONENT_UNIT, Source::Assumed, None)
}

fn field(e: f64) -> Parameter {
    Parameter::new(e, FIELD_UNIT, Source::Assumed, None)
}

fn conductor(cells: Vec<u32>, v: f64) -> Conductor {
    Conductor {
        cells,
        voltage: volts(v),
    }
}

fn idx(grid: &Grid, x: usize, y: usize) -> u32 {
    grid.index(x, y, 0).unwrap() as u32
}

fn spec(grid: Grid, conductors: Vec<Conductor>, eta_value: f64, max_steps: u32) -> DbmSpec {
    DbmSpec {
        grid,
        conductors,
        origin: 0,
        eta: eta(eta_value),
        threshold: None,
        max_steps,
        stop_on: StopSet::AllButOrigin,
        solver: Settings::default(),
    }
}

/// A point electrode at `(3, 5)`, 1 V, over a grounded row `y = 0` on a
/// 9 x 9 grid. Its four face neighbours have four different fields.
fn point_over_plane(eta_value: f64) -> DbmSpec {
    let grid = Grid::new(9, 9, 1, H).unwrap();
    let plane = (0..9).map(|x| idx(&grid, x, 0)).collect();
    let tip = idx(&grid, 3, 5);
    spec(
        grid,
        vec![conductor(vec![tip], 1.0), conductor(plane, 0.0)],
        eta_value,
        1,
    )
}

/// The first-step candidates of [`point_over_plane`] in ascending cell index
/// with their fields `|u_i - 1 V| / h`, from an independent stencil solve.
fn hand_candidates(spec: &DbmSpec) -> Vec<(u32, f64)> {
    let grid = spec.grid;
    let n = grid.cell_count();
    let mut pinned = vec![None; n];
    for c in &spec.conductors {
        for &i in &c.cells {
            pinned[i as usize] = Some(c.voltage.value());
        }
    }
    let coefficient = vec![1.0; n];
    let source = vec![0.0; n];
    let u = stencil::solve(
        &grid,
        &Problem {
            coefficient: &coefficient,
            shift: None,
            source: &source,
            pinned: &pinned,
        },
        None,
        Settings::default(),
    )
    .unwrap()
    .values;
    let tip = spec.conductors[0].cells[0] as usize;
    let mut out: Vec<(u32, f64)> = grid
        .neighbours(tip)
        .map(|i| (i as u32, (u[i] - 1.0).abs() / H))
        .collect();
    out.sort_by_key(|&(i, _)| i);
    out
}

fn first_choices(spec: &DbmSpec, samples: u32) -> Vec<(u32, f64)> {
    (0..samples)
        .map(|s| {
            let rec = run(spec, SEED, s).unwrap();
            assert_eq!(rec.steps, 1);
            (rec.grown[0], rec.chosen_field[0])
        })
        .collect()
}

/// Pearson's chi-square of `counts` against `probabilities`.
fn chi_square(counts: &[u64], probabilities: &[f64]) -> f64 {
    let total: u64 = counts.iter().sum();
    counts
        .iter()
        .zip(probabilities)
        .map(|(&o, &p)| {
            let e = p * total as f64;
            (o as f64 - e).powi(2) / e
        })
        .sum()
}

/// Upper 0.1 % point of chi-square with 3 degrees of freedom (standard
/// tables; e.g. M. Abramowitz and I. A. Stegun, Handbook of Mathematical
/// Functions (1964), Table 26.8 **\[textbook\]**).
const CHI2_3DOF_P001: f64 = 16.266;

fn counts(choices: &[(u32, f64)], cands: &[(u32, f64)]) -> Vec<u64> {
    cands
        .iter()
        .map(|&(c, _)| choices.iter().filter(|&&(g, _)| g == c).count() as u64)
        .collect()
}

#[test]
fn eta_zero_first_step_is_uniform_over_candidates() {
    let spec = point_over_plane(0.0);
    let cands = hand_candidates(&spec);
    assert_eq!(cands.len(), 4);
    // The fields differ, so uniformity shows eta = 0 ignores them.
    let mut fields: Vec<u64> = cands.iter().map(|c| c.1.to_bits()).collect();
    fields.dedup();
    assert_eq!(fields.len(), 4);

    let choices = first_choices(&spec, 4000);
    let observed = counts(&choices, &cands);
    assert_eq!(observed.iter().sum::<u64>(), 4000, "chose a non-candidate");
    // Seeds are fixed, so this is a deterministic check at significance
    // 0.001, 3 degrees of freedom.
    let chi2 = chi_square(&observed, &[0.25; 4]);
    assert!(chi2 < CHI2_3DOF_P001, "chi2 = {chi2}, counts {observed:?}");
}

#[test]
fn eta_one_first_step_matches_hand_probabilities() {
    let spec = point_over_plane(1.0);
    let cands = hand_candidates(&spec);
    let total: f64 = cands.iter().map(|c| c.1).sum();
    let probabilities: Vec<f64> = cands.iter().map(|c| c.1 / total).collect();

    let choices = first_choices(&spec, 4000);
    let observed = counts(&choices, &cands);
    let chi2 = chi_square(&observed, &probabilities);
    assert!(
        chi2 < CHI2_3DOF_P001,
        "chi2 = {chi2}, counts {observed:?}, p {probabilities:?}"
    );

    // Exact check of the selection rule: invert the cumulative weights
    // E_i / E_max in ascending cell index with the step-0 uniform.
    let e_max = cands.iter().map(|c| c.1).fold(0.0, f64::max);
    let weights: Vec<f64> = cands.iter().map(|c| c.1 / e_max).collect();
    let sum: f64 = weights.iter().sum();
    for (s, &(grown, chosen_field)) in choices.iter().enumerate().take(500) {
        let target = rng::uniform(&mut rng::stream(SEED, s as u32, 0)) * sum;
        let mut cumulative = 0.0;
        let k = weights
            .iter()
            .position(|w| {
                cumulative += w;
                cumulative > target
            })
            .unwrap();
        assert_eq!(grown, cands[k].0, "sample {s}");
        let rel = (chosen_field - cands[k].1).abs() / cands[k].1;
        assert!(
            rel < 1e-9,
            "sample {s}: field {chosen_field} vs {}",
            cands[k].1
        );
    }
}

#[test]
fn large_eta_always_picks_the_strongest_candidate_without_overflow() {
    let cands = hand_candidates(&point_over_plane(64.0));
    let (best, e_best) = cands
        .iter()
        .copied()
        .fold((0, 0.0), |a, c| if c.1 > a.1 { c } else { a });
    assert_eq!(best, 3 + 9 * 4, "the cell towards the plane");
    for eta_value in [64.0, 1.0e4] {
        let spec = point_over_plane(eta_value);
        for (g, e) in first_choices(&spec, 300) {
            assert_eq!(g, best, "eta = {eta_value}");
            assert!(e.is_finite() && (e - e_best).abs() < 1e-9 * e_best);
        }
    }
}

/// `len` cells in a row: origin cell 0 at 1 V, counter-electrode at the end.
fn line(len: usize, max_steps: u32) -> DbmSpec {
    let grid = Grid::new(len, 1, 1, H).unwrap();
    spec(
        grid,
        vec![
            conductor(vec![0], 1.0),
            conductor(vec![(len - 1) as u32], 0.0),
        ],
        1.0,
        max_steps,
    )
}

#[test]
fn each_stop_reason_ends_a_run() {
    let contact = run(&line(6, 50), SEED, 0).unwrap();
    assert_eq!(contact.stop, StopReason::Contact);
    assert_eq!(contact.steps, 4);
    assert_eq!(contact.grown, [1, 2, 3, 4]);

    let limit = run(&line(6, 2), SEED, 0).unwrap();
    assert_eq!(limit.stop, StopReason::StepLimit);
    assert_eq!(limit.steps, 2);
    assert_eq!(limit.grown, [1, 2]);
    assert!(limit.contacts.is_empty());

    // Contact on the step that also reaches max_steps: contact wins.
    let both = run(&line(6, 4), SEED, 0).unwrap();
    assert_eq!(both.stop, StopReason::Contact);
    assert_eq!(both.steps, 4);

    // A threshold above every candidate field: nothing grows.
    let mut high = line(6, 50);
    high.threshold = Some(field(1e30));
    let none = run(&high, SEED, 0).unwrap();
    assert_eq!(none.stop, StopReason::NoCandidate);
    assert_eq!(none.steps, 0);
    assert!(none.grown.is_empty() && none.chosen_field.is_empty());

    // Every candidate at the origin potential: no field, no growth.
    let mut flat = line(6, 50);
    flat.conductors[1].voltage = volts(1.0);
    let zero = run(&flat, SEED, 0).unwrap();
    assert_eq!(zero.stop, StopReason::NoCandidate);
    assert_eq!(zero.steps, 0);
}

#[test]
fn threshold_is_a_floor_on_the_candidate_field() {
    // On an 8-cell line the tip field after k grown cells is
    // 1 V / ((7 - k) h): it rises as the path advances.
    let mut s = line(8, 50);
    let e1 = 1.0 / (7.0 * H);
    let e2 = 1.0 / (6.0 * H);
    // e1 < threshold < e2: the first field is already too weak.
    s.threshold = Some(field(0.5 * (e1 + e2)));
    let rec = run(&s, SEED, 0).unwrap();
    assert_eq!(rec.stop, StopReason::NoCandidate);
    assert_eq!(rec.steps, 0);
    // Just below e1: every step qualifies and the path reaches the end.
    s.threshold = Some(field(0.99 * e1));
    let rec = run(&s, SEED, 0).unwrap();
    assert_eq!(rec.stop, StopReason::Contact);
    assert_eq!(rec.steps, 6);
    assert!(rec.chosen_field.iter().all(|&e| e >= 0.99 * e1));
}

/// The ring of 8 cells around `(cx, cy)`.
fn ring(grid: &Grid, cx: usize, cy: usize) -> Vec<u32> {
    let mut cells = Vec::new();
    for y in cy - 1..=cy + 1 {
        for x in cx - 1..=cx + 1 {
            if (x, y) != (cx, cy) {
                cells.push(idx(grid, x, y));
            }
        }
    }
    cells
}

/// 7 x 7 grid: the origin is a 1 V ring of 8 cells around a free pocket at
/// (2, 2); a 0 V conductor sits at (6, 6). In exact arithmetic the pocket is
/// at the origin potential; the solver leaves it about one ulp off (judge's
/// reproducer on PR #179).
fn screened_pocket(eta_value: f64) -> DbmSpec {
    let grid = Grid::new(7, 7, 1, H).unwrap();
    let origin = ring(&grid, 2, 2);
    let far = idx(&grid, 6, 6);
    spec(
        grid,
        vec![conductor(origin, 1.0), conductor(vec![far], 0.0)],
        eta_value,
        1,
    )
}

#[test]
fn a_screened_pocket_never_grows_at_eta_zero() {
    let spec = screened_pocket(0.0);
    let pocket = idx(&spec.grid, 2, 2);
    let choices = first_choices(&spec, 4000);
    assert!(
        choices.iter().all(|&(c, _)| c != pocket),
        "the pocket at the origin potential was chosen"
    );
    // The 12 outer neighbours of the ring are all still chosen.
    let mut seen: Vec<u32> = choices.iter().map(|&(c, _)| c).collect();
    seen.sort_unstable();
    seen.dedup();
    assert_eq!(seen.len(), 12);
}

/// 9 x 9 grid: the origin is a 1 V ring around a pocket at (2, 2), wrapped
/// by a -0.37 V conductor on every cell with `x < 5` and `y < 5` outside the
/// ring, and on the corner (8, 8). The other free cells touch only that
/// conductor, so the pocket is the only free cell next to the grown set.
/// Before the cutoff the solve left the pocket 28 ulps off 1 V and it grew;
/// now the run must report `NoCandidate`. Nothing stops on contact.
fn pocket_only() -> DbmSpec {
    let grid = Grid::new(9, 9, 1, H).unwrap();
    let origin = ring(&grid, 2, 2);
    let mut outer = Vec::new();
    for y in 0..9 {
        for x in 0..9 {
            let inside = (1..=3).contains(&x) && (1..=3).contains(&y);
            let wrap = x < 5 && y < 5;
            if (!inside && wrap) || (x, y) == (8, 8) {
                outer.push(idx(&grid, x, y));
            }
        }
    }
    let mut s = spec(
        grid,
        vec![conductor(origin, 1.0), conductor(outer, -0.37)],
        0.0,
        5,
    );
    s.stop_on = StopSet::Only(vec![]);
    s
}

#[test]
fn a_screened_pocket_alone_gives_no_candidate() {
    let spec = pocket_only();
    for sample in 0..50 {
        let rec = run(&spec, SEED, sample).unwrap();
        assert_eq!(rec.stop, StopReason::NoCandidate, "sample {sample}");
        assert_eq!(rec.steps, 0);
    }
}

/// 3 x 2 grid: origin at (1, 0); conductors A at (0, 1) and B at (2, 1).
/// The free cell (1, 1) touches both; a threshold leaves it the only
/// candidate (field 2/3 V / h against 1/2 V / h for (0, 0) and (2, 0)).
fn two_on_one_step() -> DbmSpec {
    let grid = Grid::new(3, 2, 1, H).unwrap();
    let mut s = spec(
        grid,
        vec![
            conductor(vec![idx(&grid, 1, 0)], 1.0),
            conductor(vec![idx(&grid, 0, 1)], 0.0),
            conductor(vec![idx(&grid, 2, 1)], 0.0),
        ],
        1.0,
        10,
    );
    s.threshold = Some(field(0.6 / H));
    s
}

#[test]
fn two_conductors_touched_on_one_step_are_both_recorded() {
    let mut s = two_on_one_step();
    let rec = run(&s, SEED, 0).unwrap();
    assert_eq!(rec.stop, StopReason::Contact);
    assert_eq!(rec.grown, [4]);
    let both = [
        Contact {
            conductor: 1,
            step: 1,
        },
        Contact {
            conductor: 2,
            step: 1,
        },
    ];
    assert_eq!(rec.contacts, both);
    // Only B stops the run; A is recorded all the same.
    s.stop_on = StopSet::Only(vec![2]);
    assert_eq!(run(&s, SEED, 0).unwrap().contacts, both);
}

/// 5 x 2 grid: origin (0, 0) at 1 V, row y = 1 is conductor A at 0.5 V,
/// B at (4, 0) at 0 V. The origin already touches A.
fn along_a_rail() -> DbmSpec {
    let grid = Grid::new(5, 2, 1, H).unwrap();
    spec(
        grid,
        vec![
            conductor(vec![idx(&grid, 0, 0)], 1.0),
            conductor((0..5).map(|x| idx(&grid, x, 1)).collect(), 0.5),
            conductor(vec![idx(&grid, 4, 0)], 0.0),
        ],
        1.0,
        50,
    )
}

#[test]
fn conductors_outside_the_stop_set_are_recorded_and_do_not_stop() {
    let mut s = along_a_rail();
    s.stop_on = StopSet::Only(vec![2]);
    let rec = run(&s, SEED, 0).unwrap();
    assert_eq!(rec.stop, StopReason::Contact);
    assert_eq!(rec.grown, [1, 2, 3]);
    assert_eq!(
        rec.contacts,
        [
            Contact {
                conductor: 1,
                step: 0
            },
            Contact {
                conductor: 2,
                step: 3
            }
        ]
    );
    // With every conductor in the stop set the origin's own contact ends
    // the run before any step.
    s.stop_on = StopSet::AllButOrigin;
    let rec = run(&s, SEED, 0).unwrap();
    assert_eq!(rec.stop, StopReason::Contact);
    assert_eq!(rec.steps, 0);
    assert_eq!(
        rec.contacts,
        [Contact {
            conductor: 1,
            step: 0
        }]
    );
}

#[test]
fn invalid_specs_are_refused_with_typed_errors() {
    let base = line(6, 10);

    let mut s = base.clone();
    s.conductors[1].cells.push(0);
    assert_eq!(
        run(&s, 0, 0),
        Err(DbmError::OverlappingConductors {
            cell: 0,
            first: 0,
            second: 1
        })
    );

    let mut s = base.clone();
    s.origin = 2;
    assert_eq!(
        run(&s, 0, 0),
        Err(DbmError::OriginNotConductor {
            origin: 2,
            conductors: 2
        })
    );

    let mut s = base.clone();
    s.eta = eta(-0.5);
    assert_eq!(run(&s, 0, 0), Err(DbmError::InvalidEta(-0.5)));
    // A non-finite eta cannot be built as a Parameter in the first place.
    assert_eq!(
        Parameter::try_new(f64::NAN, EXPONENT_UNIT, Source::Assumed, None),
        Err(ParameterError::NonFiniteValue)
    );
    assert_eq!(
        Parameter::try_new(f64::INFINITY, EXPONENT_UNIT, Source::Assumed, None),
        Err(ParameterError::NonFiniteValue)
    );

    let mut s = base.clone();
    s.max_steps = 0;
    assert_eq!(run(&s, 0, 0), Err(DbmError::ZeroMaxSteps));

    let mut s = base.clone();
    s.stop_on = StopSet::Only(vec![0]);
    assert_eq!(
        run(&s, 0, 0),
        Err(DbmError::InvalidStopConductor { conductor: 0 })
    );
    s.stop_on = StopSet::Only(vec![7]);
    assert_eq!(
        run(&s, 0, 0),
        Err(DbmError::InvalidStopConductor { conductor: 7 })
    );

    let mut s = base.clone();
    s.conductors[1].cells = vec![6];
    assert_eq!(
        run(&s, 0, 0),
        Err(DbmError::CellOutsideGrid {
            conductor: 1,
            cell: 6
        })
    );
    s.conductors[1].cells.clear();
    assert_eq!(
        run(&s, 0, 0),
        Err(DbmError::EmptyConductor { conductor: 1 })
    );

    let mut s = base.clone();
    s.threshold = Some(field(-1.0));
    assert_eq!(run(&s, 0, 0), Err(DbmError::NegativeThreshold(-1.0)));

    let mut s = base;
    s.conductors[0].voltage = Parameter::new(1.0, "mV", Source::Assumed, None);
    assert!(matches!(run(&s, 0, 0), Err(DbmError::WrongUnit(_))));
}

/// FNV-1a (64-bit) over the slice-1 part of a record: stop reason, steps,
/// grown cells, contacts and the chosen fields by bit pattern. A fixed
/// fingerprint, not a cryptographic hash.
fn fingerprint(hash: &mut u64, rec: &frenkel::dbm::DbmRecord) {
    let mut eat = |x: u64| {
        for b in x.to_le_bytes() {
            *hash ^= u64::from(b);
            *hash = hash.wrapping_mul(0x0100_0000_01b3);
        }
    };
    for b in format!("{:?}", rec.stop).bytes() {
        eat(u64::from(b));
    }
    eat(u64::from(rec.steps));
    for &g in &rec.grown {
        eat(u64::from(g));
    }
    for e in &rec.chosen_field {
        eat(e.to_bits());
    }
    for c in &rec.contacts {
        eat(u64::from(c.conductor));
        eat(u64::from(c.step));
    }
}

/// The slice-1 fingerprint of every spec and seed above, recorded on `main`
/// at `ea34bd7` (before issue #178). `Channel::Ideal` with no budget must
/// reproduce it bit for bit.
const SLICE_1_FINGERPRINT: u64 = 0xc06d_9592_fb51_30f8;

#[test]
fn ideal_mode_records_are_bit_identical_to_slice_1() {
    let mut hash = 0xcbf2_9ce4_8422_2325_u64;
    let mut eat = |spec: &DbmSpec, samples: u32| {
        for s in 0..samples {
            fingerprint(&mut hash, &run(spec, SEED, s).unwrap());
        }
    };
    for e in [0.0, 1.0, 64.0, 1.0e4] {
        eat(&point_over_plane(e), 300);
    }
    for (len, steps) in [(6, 50), (6, 2), (6, 4), (8, 50)] {
        eat(&line(len, steps), 1);
    }
    let mut s = line(8, 50);
    s.threshold = Some(field(0.99 / (7.0 * H)));
    eat(&s, 1);
    eat(&screened_pocket(0.0), 300);
    eat(&pocket_only(), 50);
    let mut s = two_on_one_step();
    eat(&s, 1);
    s.stop_on = StopSet::Only(vec![2]);
    eat(&s, 1);
    let mut s = along_a_rail();
    eat(&s, 1);
    s.stop_on = StopSet::Only(vec![2]);
    eat(&s, 1);
    assert_eq!(hash, SLICE_1_FINGERPRINT, "{hash:#018x}");
}

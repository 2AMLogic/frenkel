//! M1 validation (issue #7): the committed sweep is reproducible, byte for
//! byte, on 1 and 8 threads, and the exact identities hold.
//!
//! The fast tests regenerate the side-4 rows with `n ≤ 4` of
//! `docs/validation/percolation_sweep.csv` and compare them with the
//! committed file. The full regeneration of both CSVs is `#[ignore]`d; run it
//! with
//!
//! ```text
//! cargo test --release -p frenkel --test percolation_validation -- --ignored
//! ```
//!
//! Geometry is illustrative (`a0` = 1 nm, `Source::Assumed`;
//! `docs/data-provenance.md`).

use std::path::PathBuf;

use frenkel::lattice::NeighbourRule;
use frenkel::percolation::run;
use frenkel::testing::assert_identical_across_threads;
use frenkel::validation::{
    a0_table, column_breakdown, grid, line_fit, model_lines, parse_measured, sweep, sweep_csv_row,
    write_a0_csv, write_sweep_csv, SweepPoint, SWEEP_LAYERS, SWEEP_SAMPLES, SWEEP_SEED,
    SWEEP_SIDES,
};

fn repo_file(rel: &str) -> String {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(rel);
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

#[test]
fn one_layer_breaks_down_at_exactly_the_first_defect() {
    for rule in NeighbourRule::ALL {
        for side in [1, 4, 16] {
            let p = SweepPoint {
                side,
                layers: 1,
                rule,
            };
            let l = p.lattice().unwrap();
            for r in run(&l, rule, 3, 0, 200).unwrap() {
                assert_eq!(r.defects, 1, "{rule:?} side {side}");
                assert_eq!(column_breakdown(&l, 3, r.sample), 1);
            }
        }
    }
}

#[test]
fn small_rows_match_the_committed_csv_on_1_and_8_threads() {
    // Side 4, n <= 4: CI-sized in a debug build on one thread.
    let points = grid(&[4], &[1, 2, 3, 4]);
    let rows = assert_identical_across_threads(&[1, 8], || {
        sweep(&points, SWEEP_SEED, SWEEP_SAMPLES)
            .unwrap()
            .iter()
            .map(|r| sweep_csv_row(r).unwrap())
            .collect::<Vec<String>>()
    });
    let committed = repo_file("docs/validation/percolation_sweep.csv");
    for (p, row) in points.iter().zip(&rows) {
        // The area-scaled column refers to the largest side, so compare the
        // row with that field blanked out on both sides.
        let key = format!("{:?},{},", p.rule, p.side);
        let key_n = format!("{key}{},{},", p.side * p.side, p.layers);
        let line = committed
            .lines()
            .find(|l| l.starts_with(&key_n))
            .unwrap_or_else(|| panic!("no committed row for {key_n}"));
        let strip = |s: &str| {
            let mut f: Vec<&str> = s.split(',').collect();
            f[15] = "";
            f.join(",")
        };
        assert_eq!(strip(row), strip(line), "{key_n}");
    }
}

#[test]
fn every_bound_check_holds_on_the_side_4_points() {
    let points = grid(&[4], &[1, 2, 5, 10]);
    for r in sweep(&points, SWEEP_SEED, SWEEP_SAMPLES).unwrap() {
        assert!(r.pathwise_bound, "{:?}", r.point);
        assert!(r.dominance_holds(), "{:?}", r.point);
        assert_ne!(r.eta_bound_holds(), Some(false), "{:?}", r.point);
        if r.point.layers == 1 {
            assert!(r.fit.is_none());
            assert_eq!((r.k_min, r.k_max), (1, 1));
        }
    }
}

#[test]
fn measured_rows_are_read_from_the_provenance_table() {
    let measured = parse_measured(&repo_file("docs/data-provenance.md"));
    let series = |s: &str| -> (Vec<f64>, Vec<f64>) {
        measured
            .iter()
            .filter(|m| m.series == s)
            .map(|m| (m.thickness_nm, m.beta))
            .unzip()
    };
    let (wx, wy) = series("Wu2002");
    let (dx, dy) = series("Degraeve1995");
    let (nx, _) = series("Nicollian2007");
    assert_eq!((wx.len(), dx.len(), nx.len()), (15, 8, 19));
    // The literature note's derived fits: about 0.47 /nm and intercept 0.39
    // (Wu2002); about 1.05 /nm and -1.6 (Degraeve1995).
    let w = line_fit(&wx, &wy).unwrap();
    assert!((w.slope - 0.47).abs() < 0.01 && (w.intercept - 0.39).abs() < 0.01);
    let d = line_fit(&dx, &dy).unwrap();
    assert!((d.slope - 1.05).abs() < 0.01 && (d.intercept + 1.6).abs() < 0.01);
}

#[test]
#[ignore = "full sweep on 1 and 8 threads, about 3 minutes in release"]
fn full_sweep_reproduces_both_committed_csvs_on_1_and_8_threads() {
    let points = grid(&SWEEP_SIDES, &SWEEP_LAYERS);
    let (sweep_csv, a0_csv) = assert_identical_across_threads(&[1, 8], || {
        let results = sweep(&points, SWEEP_SEED, SWEEP_SAMPLES).unwrap();
        let mut s = Vec::new();
        write_sweep_csv(&results, &mut s).unwrap();
        let measured = parse_measured(&repo_file("docs/data-provenance.md"));
        let mut a = Vec::new();
        write_a0_csv(&a0_table(&measured, &model_lines(&results)), &mut a).unwrap();
        (String::from_utf8(s).unwrap(), String::from_utf8(a).unwrap())
    });
    assert_eq!(
        sweep_csv,
        repo_file("docs/validation/percolation_sweep.csv")
    );
    assert_eq!(a0_csv, repo_file("docs/validation/percolation_a0.csv"));
}

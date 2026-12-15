//! M1 validation (issues #7 and #768): the committed sweep is reproducible,
//! byte for byte, on 1, 2 and 8 threads, and the exact identities hold.
//!
//! The fast tests regenerate the side-4 rows with `n ≤ 4` of
//! `docs/validation/percolation_sweep.csv` and of the Suñé 2001 comparison
//! files, and compare them with the committed files. The full regeneration of
//! every CSV is `#[ignore]`d; run it with
//!
//! ```text
//! cargo test --release -p frenkel --test percolation_validation -- --ignored
//! ```
//!
//! Geometry is illustrative (`a0` = 1 nm, `Source::Assumed`;
//! `docs/data-provenance.md`). The Suñé 2001 comparison reads the same
//! samples as the sweep, so its files are thread-independent for the same
//! reason: every per-sample computation is a parallel map collected in
//! sample order, and the comparison is sequential.

use std::path::PathBuf;

use frenkel::lattice::NeighbourRule;
use frenkel::percolation::run;
use frenkel::testing::assert_identical_across_threads;
use frenkel::validation::{
    a0_table, column_breakdown, grid, line_fit, model_lines, parse_measured, slope_rows, sweep,
    sweep_csv_row, weibit_rows, write_a0_csv, write_sune_slope_csv, write_sune_weibit_csv,
    write_sweep_csv, ColumnReference, SweepPoint, SWEEP_LAYERS, SWEEP_SAMPLES, SWEEP_SEED,
    SWEEP_SIDES,
};

fn repo_file(rel: &str) -> String {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../..")
        .join(rel);
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// The Suñé 2001 comparison of `results` as the two committed CSVs.
fn sune_csvs(results: &[frenkel::validation::PointResult]) -> (String, String) {
    let slope: Vec<_> = results.iter().flat_map(slope_rows).collect();
    let mut s = Vec::new();
    write_sune_slope_csv(&slope, &mut s).unwrap();
    let mut weibit = Vec::new();
    for r in results {
        weibit.extend(weibit_rows(r).unwrap());
    }
    let mut w = Vec::new();
    write_sune_weibit_csv(&weibit, &mut w).unwrap();
    (String::from_utf8(s).unwrap(), String::from_utf8(w).unwrap())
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
fn small_rows_match_the_committed_csvs_on_1_2_and_8_threads() {
    // Side 4, n <= 4: CI-sized in a debug build on one thread.
    let points = grid(&[4], &[1, 2, 3, 4]);
    let (rows, slope_csv, weibit_csv) = assert_identical_across_threads(&[1, 2, 8], || {
        let results = sweep(&points, SWEEP_SEED, SWEEP_SAMPLES).unwrap();
        let rows = results
            .iter()
            .map(|r| sweep_csv_row(r).unwrap())
            .collect::<Vec<String>>();
        let (slope_csv, weibit_csv) = sune_csvs(&results);
        (rows, slope_csv, weibit_csv)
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
    // The Suñé comparison has no cross-point column, so its rows for these
    // points are the committed rows.
    let committed_slope = repo_file("docs/validation/percolation_sune_slope.csv");
    let committed_weibit = repo_file("docs/validation/percolation_sune_weibit.csv");
    let is_side4 = |l: &str, side: usize, layers: usize| {
        let f: Vec<&str> = l.split(',').collect();
        f.len() > layers && f[side] == "4" && f[layers].parse::<u32>().is_ok_and(|n| n <= 4)
    };
    let keep_slope = |l: &str| l.starts_with("a0_") && is_side4(l, 2, 4);
    assert_eq!(
        slope_csv
            .lines()
            .filter(|l| keep_slope(l))
            .collect::<Vec<_>>(),
        committed_slope
            .lines()
            .filter(|l| keep_slope(l))
            .collect::<Vec<_>>(),
        "Suñé slope rows at side 4"
    );
    let keep_weibit = |l: &str| is_side4(l, 1, 3);
    assert_eq!(
        weibit_csv
            .lines()
            .filter(|l| keep_weibit(l))
            .collect::<Vec<_>>(),
        committed_weibit
            .lines()
            .filter(|l| keep_weibit(l))
            .collect::<Vec<_>>(),
        "Suñé Weibit rows at side 4"
    );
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
fn eq9_holds_at_two_layers_under_every_rule_at_the_largest_side() {
    // The committed comparison (docs/validation/percolation.md, section 11):
    // at side 64 the simulated slope contains Eq. (9) at n = 2 under every
    // rule, at n = 3 under FaceEdge and FaceEdgeCorner, at n = 4 under
    // FaceEdge only.
    let points = grid(&[64], &[2, 3, 4]);
    for r in sweep(&points, SWEEP_SEED, SWEEP_SAMPLES).unwrap() {
        let expected = match (r.point.rule, r.point.layers) {
            (_, 2)
            | (NeighbourRule::FaceEdge, 3)
            | (NeighbourRule::FaceEdge, 4)
            | (NeighbourRule::FaceEdgeCorner, 3) => Some(true),
            _ => Some(false),
        };
        for row in slope_rows(&r) {
            assert_eq!(row.agrees_eq9(), expected, "{:?}", r.point);
            // Fig. 2 lies above Eq. (9) by t_int/a0; only a slope that is
            // high for its own reasons can reach it.
            assert!((row.beta_fig2 - row.beta_eq9 - 1.23 / 2.34).abs() < 1e-12);
        }
        // The Eq. (5) Weibit (its 10 %, 63.2 % and 90 % points) describes the
        // simulated location only under Face: every percentile at n = 2, the
        // 10 % point at n = 3. The diagonal rules break down far earlier.
        for row in weibit_rows(&r).unwrap() {
            let face = r.point.rule == NeighbourRule::Face;
            let expected = Some(
                face && (r.point.layers == 2 || (r.point.layers == 3 && row.percentile < 0.5)),
            );
            for reference in ColumnReference::ALL {
                assert_eq!(
                    row.agrees(reference),
                    expected,
                    "{:?} {reference:?}",
                    r.point
                );
            }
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
#[ignore = "full sweep on 1, 2 and 8 threads, about 4 minutes in release"]
fn full_sweep_reproduces_every_committed_csv_on_1_2_and_8_threads() {
    let points = grid(&SWEEP_SIDES, &SWEEP_LAYERS);
    let (sweep_csv, a0_csv, slope_csv, weibit_csv) =
        assert_identical_across_threads(&[1, 2, 8], || {
            let results = sweep(&points, SWEEP_SEED, SWEEP_SAMPLES).unwrap();
            let mut s = Vec::new();
            write_sweep_csv(&results, &mut s).unwrap();
            let measured = parse_measured(&repo_file("docs/data-provenance.md"));
            let mut a = Vec::new();
            write_a0_csv(&a0_table(&measured, &model_lines(&results)), &mut a).unwrap();
            let (slope_csv, weibit_csv) = sune_csvs(&results);
            (
                String::from_utf8(s).unwrap(),
                String::from_utf8(a).unwrap(),
                slope_csv,
                weibit_csv,
            )
        });
    assert_eq!(
        sweep_csv,
        repo_file("docs/validation/percolation_sweep.csv")
    );
    assert_eq!(a0_csv, repo_file("docs/validation/percolation_a0.csv"));
    assert_eq!(
        slope_csv,
        repo_file("docs/validation/percolation_sune_slope.csv")
    );
    assert_eq!(
        weibit_csv,
        repo_file("docs/validation/percolation_sune_weibit.csv")
    );
}

//! The sweep driver: expansion, bit-identity with `run`, the manifest,
//! resume, replay and the collected table.

use std::fs;
use std::path::{Path, PathBuf};

use frenkel_cli::run::{run_text_threads, write_report};
use frenkel_cli::sweep::{self, Manifest};

const BASE: &str = "schema_version = 1\n\
[lattice]\narea = 6.4e-17\nthickness = 4.0e-9\nneighbour_rule = \"face\"\n\
[percolation]\nseed = 1\nsamples = 8\n\
[weibull]\n";

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("frenkel-sweep-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

/// Writes `base.toml` and `sweep.toml` (with `axes` appended) into a fresh
/// directory; returns it.
fn setup(name: &str, base: &str, axes: &str) -> PathBuf {
    let d = tmp(name);
    fs::write(d.join("base.toml"), base).unwrap();
    fs::write(
        d.join("sweep.toml"),
        format!("schema_version = 1\nbase = \"base.toml\"\n{axes}"),
    )
    .unwrap();
    d
}

const GRID: &str = "[[axis]]\nkey = \"percolation.seed\"\nvalues = [1, 2]\n\
[[axis]]\nkey = \"lattice.thickness\"\nvalues = [4.0e-9, 5.0e-9]\n";

fn go(plan: &sweep::Plan, out: &Path, threads: Option<usize>) -> sweep::SweepOutcome {
    sweep::execute(plan, out, threads, &mut |_| {}).unwrap().1
}

fn manifest(out: &Path) -> Manifest {
    sweep::read_manifest(&out.join("manifest.json")).unwrap()
}

#[test]
fn grid_is_cartesian_last_axis_fastest_with_content_ids() {
    let d = setup("grid", BASE, GRID);
    let plan = sweep::plan_from_file(&d.join("sweep.toml")).unwrap();
    assert_eq!(plan.runs.len(), 4);
    let pairs: Vec<(i64, f64)> = plan
        .runs
        .iter()
        .map(|r| {
            (
                r.axes["percolation.seed"].as_i64().unwrap(),
                r.axes["lattice.thickness"].as_f64().unwrap(),
            )
        })
        .collect();
    assert_eq!(pairs, [(1, 4e-9), (1, 5e-9), (2, 4e-9), (2, 5e-9)]);
    assert!(plan.runs.iter().all(|r| r.id.len() == 12));
    // Reordering the axes keeps each point's id.
    let swapped = "[[axis]]\nkey = \"lattice.thickness\"\nvalues = [4.0e-9, 5.0e-9]\n\
[[axis]]\nkey = \"percolation.seed\"\nvalues = [1, 2]\n";
    let d2 = setup("grid2", BASE, swapped);
    let plan2 = sweep::plan_from_file(&d2.join("sweep.toml")).unwrap();
    let mut a: Vec<_> = plan.runs.iter().map(|r| r.id.clone()).collect();
    let mut b: Vec<_> = plan2.runs.iter().map(|r| r.id.clone()).collect();
    a.sort();
    b.sort();
    assert_eq!(a, b);
}

#[test]
fn bad_axes_are_refused_naming_the_key() {
    // Path through a scalar.
    let d = setup(
        "scalar",
        BASE,
        "[[axis]]\nkey = \"percolation.seed.x\"\nvalues = [1]\n",
    );
    let e = sweep::plan_from_file(&d.join("sweep.toml")).unwrap_err();
    assert!(e.to_string().contains("percolation.seed.x"), "{e}");
    // Duplicate grid points.
    let d = setup(
        "dup",
        BASE,
        "[[axis]]\nkey = \"percolation.seed\"\nvalues = [3, 3]\n",
    );
    let e = sweep::plan_from_file(&d.join("sweep.toml")).unwrap_err();
    assert!(e.to_string().contains("percolation.seed"), "{e}");
    // Same key twice, and an empty axis.
    let d = setup(
        "twice",
        BASE,
        "[[axis]]\nkey = \"percolation.seed\"\nvalues = [1]\n[[axis]]\nkey = \"percolation.seed\"\nvalues = [2]\n",
    );
    assert!(sweep::plan_from_file(&d.join("sweep.toml")).is_err());
    let d = setup(
        "empty",
        BASE,
        "[[axis]]\nkey = \"percolation.seed\"\nvalues = []\n",
    );
    assert!(sweep::plan_from_file(&d.join("sweep.toml")).is_err());
}

#[test]
fn axis_paths_reject_malformed_and_duplicate_quoted_components() {
    let d = tmp("quoted-axis");
    fs::write(d.join("base.toml"), BASE).unwrap();
    for key in [
        "percolation..seed",
        "percolation.\"\"",
        "percolation.\"seed",
    ] {
        let spec = format!(
            "schema_version = 1\nbase = 'base.toml'\n[[axis]]\nkey = '{key}'\nvalues = [1]"
        );
        let error = sweep::plan_from_text(&spec, &d).unwrap_err().to_string();
        assert!(error.contains(key), "{error}");
    }
    let spec = r#"
        schema_version = 1
        base = "base.toml"
        [[axis]]
        key = "percolation.seed"
        values = [1, 2]
        [[axis]]
        key = 'percolation."seed"'
        values = [3, 4]
    "#;
    let error = sweep::plan_from_text(spec, &d).unwrap_err().to_string();
    assert!(error.contains("declared twice"), "{error}");
}

#[test]
fn axis_on_an_absent_key_creates_it() {
    let d = setup(
        "absent",
        BASE,
        "[[axis]]\nkey = \"percolation.first_sample\"\nvalues = [0, 8]\n",
    );
    let plan = sweep::plan_from_file(&d.join("sweep.toml")).unwrap();
    assert!(plan.runs[1].input.contains("first_sample = 8"));
}

#[test]
fn population_spread_gives_one_row_per_run() {
    let d = setup(
        "population",
        include_str!("../../../examples/integrator.toml"),
        "[[axis]]\nkey = \"population.thickness_spread\"\nvalues = [0.0, 0.02, 0.04]\n",
    );
    let plan = sweep::plan_from_file(&d.join("sweep.toml")).unwrap();
    let out = d.join("out");
    assert!(go(&plan, &out, Some(2)).failed.is_empty());
    let csv = fs::read_to_string(out.join("results.csv")).unwrap();
    let mut rows = csv.lines();
    let header = rows.next().unwrap();
    assert!(header.starts_with("id,index,population.thickness_spread,"));
    assert!(header.contains("population.intrinsic_count"));
    let spreads: Vec<f64> = rows
        .map(|row| row.split(',').nth(2).unwrap().parse().unwrap())
        .collect();
    assert_eq!(spreads, [0.0, 0.02, 0.04]);
}

#[test]
fn single_point_grid_runs() {
    let d = setup("single", BASE, "");
    let plan = sweep::plan_from_file(&d.join("sweep.toml")).unwrap();
    assert_eq!(plan.runs.len(), 1);
    let out = d.join("out");
    assert!(go(&plan, &out, None).failed.is_empty());
    assert_eq!(manifest(&out).runs.len(), 1);
}

#[test]
fn sweep_outputs_equal_run_and_do_not_depend_on_threads() {
    let d = setup("alone", BASE, GRID);
    let plan = sweep::plan_from_file(&d.join("sweep.toml")).unwrap();
    let (o1, o4) = (d.join("t1"), d.join("t4"));
    go(&plan, &o1, Some(1));
    go(&plan, &o4, Some(4));
    for r in &plan.runs {
        let alone = d.join(format!("alone-{}", r.id));
        write_report(&run_text_threads(&r.input, None).unwrap(), &alone).unwrap();
        for f in ["summary.json", "samples.csv"] {
            let want = fs::read(alone.join(f)).unwrap();
            for o in [&o1, &o4] {
                let got = fs::read(o.join("runs").join(&r.id).join(f)).unwrap();
                assert_eq!(got, want, "{} {f}", r.id);
            }
        }
    }
    let (m1, m4) = (manifest(&o1), manifest(&o4));
    for (a, b) in m1.runs.iter().zip(&m4.runs) {
        assert_eq!(a.output_hashes, b.output_hashes);
    }
}

#[test]
fn manifest_carries_the_listed_fields_and_timings_stay_out_of_outputs() {
    let d = setup("fields", BASE, GRID);
    let plan = sweep::plan_from_file(&d.join("sweep.toml")).unwrap();
    let out = d.join("out");
    go(&plan, &out, Some(2));
    let raw: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("manifest.json")).unwrap()).unwrap();
    assert_eq!(raw["manifest_version"], 1);
    assert_eq!(raw["engine"]["version"], frenkel::version());
    assert!(raw["engine"]["commit"]
        .as_str()
        .is_some_and(|c| !c.is_empty()));
    assert_eq!(raw["threads"], 2);
    assert_eq!(raw["sweep_hash"].as_str().unwrap().len(), 64);
    let run = &raw["runs"][0];
    for k in [
        "id",
        "index",
        "axes",
        "input_hash",
        "input",
        "seeds",
        "output_hashes",
        "wall_s",
        "cpu_s",
    ] {
        assert!(run.get(k).is_some(), "missing {k}");
    }
    assert_eq!(run["seeds"]["percolation"]["samples"], 8);
    assert!(run["output_hashes"]["summary.json"].is_string());
    assert!(run["output_hashes"]["samples.csv"].is_string());
    for r in &plan.runs {
        for f in ["summary.json", "samples.csv"] {
            let t = fs::read_to_string(out.join("runs").join(&r.id).join(f)).unwrap();
            assert!(!t.contains("wall_s") && !t.contains("cpu_s") && !t.contains("threads"));
        }
    }
    // Without --threads the manifest says null.
    let out2 = d.join("out2");
    go(&plan, &out2, None);
    assert!(manifest(&out2).threads.is_none());
}

/// Simulates a kill after `k` runs: the manifest is written after every run,
/// so that state is the manifest of the first `k` runs and their directories.
fn kill_after(out: &Path, k: usize) -> Vec<String> {
    let mut m = manifest(out);
    let dropped: Vec<String> = m.runs.drain(k..).map(|e| e.id).collect();
    fs::write(
        out.join("manifest.json"),
        serde_json::to_string_pretty(&m).unwrap(),
    )
    .unwrap();
    for id in &dropped {
        fs::remove_dir_all(out.join("runs").join(id)).unwrap();
    }
    dropped
}

#[test]
fn interrupted_sweep_resumes_without_recomputing() {
    let d = setup("resume", BASE, GRID);
    let plan = sweep::plan_from_file(&d.join("sweep.toml")).unwrap();
    let whole = d.join("whole");
    go(&plan, &whole, None);
    let part = d.join("part");
    go(&plan, &part, None);
    let dropped = kill_after(&part, 2);
    let kept_walls: Vec<f64> = manifest(&part).runs.iter().map(|e| e.wall_s).collect();
    let out = go(&plan, &part, None);
    assert_eq!(out.skipped.len(), 2);
    assert_eq!(out.computed, dropped);
    let (a, b) = (manifest(&part), manifest(&whole));
    assert_eq!(
        a.runs.iter().map(|e| e.wall_s).take(2).collect::<Vec<_>>(),
        kept_walls
    );
    for (x, y) in a.runs.iter().zip(&b.runs) {
        assert_eq!(x.id, y.id);
        assert_eq!(x.output_hashes, y.output_hashes);
    }
    for f in ["results.csv", "results.json"] {
        assert_eq!(
            fs::read(part.join(f)).unwrap(),
            fs::read(whole.join(f)).unwrap()
        );
    }
    // A second invocation computes nothing.
    assert!(go(&plan, &part, None).computed.is_empty());
}

#[test]
fn corrupted_output_is_recomputed_and_other_sweep_is_refused() {
    let d = setup("corrupt", BASE, GRID);
    let plan = sweep::plan_from_file(&d.join("sweep.toml")).unwrap();
    let out = d.join("out");
    go(&plan, &out, None);
    let before = manifest(&out);
    let victim = &plan.runs[1].id;
    fs::write(out.join("runs").join(victim).join("samples.csv"), "torn").unwrap();
    let o = go(&plan, &out, None);
    assert_eq!(o.computed, std::slice::from_ref(victim));
    assert_eq!(
        manifest(&out).runs[1].output_hashes,
        before.runs[1].output_hashes
    );

    let d2 = setup(
        "other",
        BASE,
        "[[axis]]\nkey = \"percolation.seed\"\nvalues = [7]\n",
    );
    let other = sweep::plan_from_file(&d2.join("sweep.toml")).unwrap();
    let e = sweep::execute(&other, &out, None, &mut |_| {}).unwrap_err();
    let msg = e.to_string();
    assert!(
        msg.contains(&plan.sweep_hash) && msg.contains(&other.sweep_hash),
        "{msg}"
    );
}

#[test]
fn replay_reproduces_hashes_and_reports_a_mismatch() {
    let d = setup("replay", BASE, GRID);
    let plan = sweep::plan_from_file(&d.join("sweep.toml")).unwrap();
    let out = d.join("out");
    go(&plan, &out, Some(2));
    let r = sweep::replay(
        &out.join("manifest.json"),
        &d.join("re"),
        Some(1),
        &mut |_| {},
    )
    .unwrap();
    assert!(r.mismatches.is_empty(), "{:?}", r.mismatches);
    assert_eq!(r.sweep.computed.len(), 4);
    // An existing manifest is not replayed over.
    assert!(sweep::replay(&out.join("manifest.json"), &d.join("re"), None, &mut |_| {}).is_err());

    // Corrupt one recorded hash.
    let mut m = manifest(&out);
    let id = m.runs[2].id.clone();
    m.runs[2]
        .output_hashes
        .insert("summary.json".to_owned(), "0".repeat(64));
    let bad = d.join("bad.json");
    fs::write(&bad, serde_json::to_string(&m).unwrap()).unwrap();
    let r = sweep::replay(&bad, &d.join("re2"), None, &mut |_| {}).unwrap();
    assert_eq!(r.mismatches.len(), 1);
    assert!(r.mismatches[0].contains(&id));
}

#[test]
fn results_table_round_trips() {
    let d = setup("table", BASE, GRID);
    let plan = sweep::plan_from_file(&d.join("sweep.toml")).unwrap();
    let out = d.join("out");
    go(&plan, &out, None);
    let csv = fs::read_to_string(out.join("results.csv")).unwrap();
    let json: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(out.join("results.json")).unwrap()).unwrap();
    let mut lines = csv.lines();
    let header: Vec<&str> = lines.next().unwrap().split(',').collect();
    assert_eq!(
        &header[..4],
        ["id", "index", "percolation.seed", "lattice.thickness"]
    );
    let cols: Vec<&str> = json["columns"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| c.as_str().unwrap())
        .collect();
    assert_eq!(cols, header);
    let col = |n: &str| header.iter().position(|h| *h == n).unwrap();
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split(',').collect()).collect();
    assert_eq!(rows.len(), 4);
    for (i, row) in rows.iter().enumerate() {
        let id = &plan.runs[i].id;
        assert_eq!(row[col("id")], id);
        let summary: serde_json::Value = serde_json::from_str(
            &fs::read_to_string(out.join("runs").join(id).join("summary.json")).unwrap(),
        )
        .unwrap();
        for (name, v) in [
            (
                "percolation.mean_n_bd",
                &summary["percolation"]["mean_n_bd"],
            ),
            (
                "percolation.mean_defects",
                &summary["percolation"]["mean_defects"],
            ),
            ("weibull.beta", &summary["weibull"]["beta"]),
            ("weibull.eta", &summary["weibull"]["eta"]),
        ] {
            let from_csv: f64 = row[col(name)].parse().unwrap();
            assert_eq!(from_csv.to_bits(), v.as_f64().unwrap().to_bits(), "{name}");
            let from_json = json["rows"][i][name].as_f64().unwrap();
            assert_eq!(from_json.to_bits(), v.as_f64().unwrap().to_bits(), "{name}");
        }
        let t: f64 = row[col("lattice.thickness")].parse().unwrap();
        assert_eq!(
            t.to_bits(),
            plan.runs[i].axes["lattice.thickness"]
                .as_f64()
                .unwrap()
                .to_bits()
        );
    }
}

#[test]
fn stack_only_input_has_no_samples_file_and_failed_runs_are_recorded() {
    let stack = "schema_version = 1\n[stack]\nvoltage = 1.5\n\
layers = [{ thickness = 1.0e-9, eps_r = 3.9 }, { thickness = 2.0e-9, eps_r = 22.0 }]\n";
    let d = setup(
        "stack",
        stack,
        "[[axis]]\nkey = \"stack.voltage\"\nvalues = [1.0, 2.0]\n",
    );
    let plan = sweep::plan_from_file(&d.join("sweep.toml")).unwrap();
    let out = d.join("out");
    assert!(go(&plan, &out, None).failed.is_empty());
    let m = manifest(&out);
    assert!(m
        .runs
        .iter()
        .all(|e| !e.output_hashes.contains_key("samples.csv")));
    assert!(!out
        .join("runs")
        .join(&m.runs[0].id)
        .join("samples.csv")
        .exists());

    // A zero sample count is refused by the run; the sweep continues.
    let d = setup(
        "fail",
        BASE,
        "[[axis]]\nkey = \"percolation.samples\"\nvalues = [0, 4]\n",
    );
    let plan = sweep::plan_from_file(&d.join("sweep.toml")).unwrap();
    let out = d.join("out");
    let o = go(&plan, &out, None);
    assert_eq!(o.failed.len(), 1);
    assert_eq!(o.failed[0].0, plan.runs[0].id);
    let m = manifest(&out);
    assert_eq!(m.runs.len(), 2);
    assert_eq!(m.runs[0].status, "failed");
    assert!(m.runs[0].error.as_deref().is_some_and(|e| !e.is_empty()));
    assert_eq!(m.runs[1].status, "ok");
    // The failed run is retried on the next invocation and fails again.
    let o = go(&plan, &out, None);
    assert_eq!(o.skipped, std::slice::from_ref(&plan.runs[1].id));
    assert_eq!(o.failed.len(), 1);
}

#[test]
fn growth_voltage_axis_includes_zero_probabilities_and_hashes_paths() {
    let base =
        include_str!("../../../examples/growth.toml").replace("voltage = 1.0", "voltage = 0.0");
    let d = setup(
        "growth",
        &base,
        "[[axis]]\nkey = 'growth.conductors.right.voltage'\nvalues = [0.0, -1.0]\n",
    );
    let plan = sweep::plan_from_file(&d.join("sweep.toml")).unwrap();
    let out = d.join("out");
    let result = go(&plan, &out, Some(1));
    assert!(result.failed.is_empty(), "{:?}", result.failed);
    let m = manifest(&out);
    let csv = fs::read_to_string(out.join("results.csv")).unwrap();
    let mut lines = csv.lines();
    let header: Vec<_> = lines.next().unwrap().split(',').collect();
    let rows: Vec<_> = lines.map(|r| r.split(',').collect::<Vec<_>>()).collect();
    assert_eq!(rows.len(), 2);
    for (i, e) in m.runs.iter().enumerate() {
        assert_eq!(e.seeds["growth"]["seed"], 42);
        assert_eq!(e.seeds["growth"]["samples"], 32);
        assert!(e.output_hashes.contains_key("grown.csv"));
        let summary = run_text_threads(&e.input, Some(2)).unwrap().summary_json();
        let s: serde_json::Value = serde_json::from_str(&summary).unwrap();
        for name in ["left", "right"] {
            let key = format!("growth.touched.{name}.probability");
            let col = header.iter().position(|&h| h == key).unwrap();
            let p = rows[i][col].parse::<f64>().unwrap();
            assert_eq!(
                p.to_bits(),
                s["growth"]["touched"][name]["probability"]
                    .as_f64()
                    .unwrap()
                    .to_bits()
            );
            if i == 0 {
                assert_eq!(p, 0.0);
            }
        }
    }
    let path = out.join("runs").join(&m.runs[1].id).join("grown.csv");
    let expected = fs::read(&path).unwrap();
    fs::write(&path, "torn").unwrap();
    go(&plan, &out, Some(8));
    assert_eq!(fs::read(path).unwrap(), expected);
    fs::remove_dir_all(d).unwrap();
}

/// A `[gap]` sweep (#859): the manifest records the resolved input, the
/// seed controls of the gap and the report hashes, the table collects the
/// fitted `eta` and `beta` of each run, and a replay at another thread
/// count reproduces every recorded hash.
#[test]
fn gap_sweep_records_its_seeds_and_replays_on_another_thread_count() {
    let base = include_str!("../../../examples/gap.toml")
        .replace("samples = 64", "first_sample = 4\nsamples = 64");
    let d = setup(
        "gap",
        &base,
        "[[axis]]\nkey = \"gap.voltage\"\nvalues = [4.0, 5.0]\n\
         [[axis]]\nkey = \"gap.spread\"\nvalues = [0.0, 5.0e-10]\n",
    );
    let plan = sweep::plan_from_file(&d.join("sweep.toml")).unwrap();
    let out = d.join("out");
    let result = go(&plan, &out, Some(2));
    assert!(result.failed.is_empty(), "{:?}", result.failed);
    let m = manifest(&out);
    assert_eq!(m.runs.len(), 4);
    for (i, e) in m.runs.iter().enumerate() {
        let run = &plan.runs[i];
        assert_eq!(e.input, run.input);
        assert_eq!(e.input_hash.len(), 64);
        assert_eq!(e.seeds["gap"]["seed"], 1);
        assert_eq!(e.seeds["gap"]["samples"], 64);
        assert_eq!(e.seeds["gap"]["first_sample"], 4);
        assert!(!e.seeds.contains_key("integrator"));
        assert!(e.output_hashes.contains_key("summary.json"));
        assert!(e.output_hashes.contains_key("samples.csv"));
        // The spread axis reached the input: the run reports the axis value.
        let spread = run.axes["gap.spread"].as_f64().unwrap();
        let s: serde_json::Value = serde_json::from_str(
            &fs::read_to_string(out.join("runs").join(&e.id).join("summary.json")).unwrap(),
        )
        .unwrap();
        let reported = s["parameters"]
            .as_array()
            .unwrap()
            .iter()
            .find(|p| p["name"] == "gap.spread")
            .unwrap()["value"]
            .as_f64()
            .unwrap();
        assert_eq!(reported.to_bits(), spread.to_bits());
        // The resolved input runs alone to the same bytes.
        let alone = d.join(format!("alone-{}", e.id));
        write_report(&run_text_threads(&e.input, None).unwrap(), &alone).unwrap();
        for f in ["summary.json", "samples.csv"] {
            let want = fs::read(alone.join(f)).unwrap();
            let got = fs::read(out.join("runs").join(&e.id).join(f)).unwrap();
            assert_eq!(got, want, "{} {f}", e.id);
        }
    }
    let csv = fs::read_to_string(out.join("results.csv")).unwrap();
    let header = csv.lines().next().unwrap();
    assert!(
        header.starts_with("id,index,gap.voltage,gap.spread,"),
        "{header}"
    );
    for leaf in [
        "gap.weibull.fit.eta",
        "gap.weibull.fit.beta",
        "gap.censored",
    ] {
        assert!(header.contains(leaf), "{leaf} missing from {header}");
    }
    // Each row's `eta` is the run's own summary leaf.
    let col = |name: &str| {
        header
            .split(',')
            .position(|h| h == name)
            .unwrap_or_else(|| panic!("no column {name}"))
    };
    for (row, e) in csv.lines().skip(1).zip(&m.runs) {
        let cells: Vec<&str> = row.split(',').collect();
        let s: serde_json::Value = serde_json::from_str(
            &fs::read_to_string(out.join("runs").join(&e.id).join("summary.json")).unwrap(),
        )
        .unwrap();
        let eta = cells[col("gap.weibull.fit.eta")].parse::<f64>().unwrap();
        assert_eq!(
            eta.to_bits(),
            s["gap"]["weibull"]["fit"]["eta"]
                .as_f64()
                .unwrap()
                .to_bits()
        );
        assert_eq!(cells[col("gap.censored")], "0");
    }

    // A replay at another thread count reproduces every recorded hash.
    let r = sweep::replay(
        &out.join("manifest.json"),
        &d.join("replay"),
        Some(1),
        &mut |_| {},
    )
    .unwrap();
    assert!(r.mismatches.is_empty(), "{:?}", r.mismatches);
    assert_eq!(r.sweep.computed.len(), 4);
    let (a, b) = (manifest(&out), manifest(&d.join("replay")));
    assert_eq!(a.threads, Some(2));
    assert_eq!(b.threads, Some(1));
    for (x, y) in a.runs.iter().zip(&b.runs) {
        assert_eq!(x.id, y.id);
        assert_eq!(x.output_hashes, y.output_hashes);
        assert_eq!(x.seeds, y.seeds);
    }
    fs::remove_dir_all(d).unwrap();
}

/// A `[gap]` sweep over `gap.voltage` with the square-root-E law (#863).
#[test]
fn gap_voltage_sweeps_with_the_square_root_law() {
    let d = setup(
        "gap_sqrt_e",
        include_str!("../../../examples/gap_sqrt_e.toml"),
        "[[axis]]\nkey = \"gap.voltage\"\nvalues = [3.5, 4.5]\n",
    );
    let plan = sweep::plan_from_file(&d.join("sweep.toml")).unwrap();
    let out = d.join("out");
    let result = go(&plan, &out, Some(2));
    assert!(result.failed.is_empty(), "{:?}", result.failed);
    assert_eq!(manifest(&out).runs.len(), 2);
    fs::remove_dir_all(d).unwrap();
}

#[test]
fn a_sweep_captures_the_export_for_resume_and_standalone_replay() {
    let d = tmp("damage-export");
    let base_dir = d.join("inputs");
    fs::create_dir(&base_dir).unwrap();
    let base = include_str!("../../../examples/radiation_export.toml");
    let csv = include_str!("../../../examples/radiation_export.csv");
    fs::write(base_dir.join("base.toml"), base).unwrap();
    let path = base_dir.join("radiation_export.csv");
    fs::write(&path, csv).unwrap();
    let spec = "schema_version = 1\nbase = \"inputs/base.toml\"\n";
    let original = sweep::plan_from_text(spec, &d).unwrap();
    let out = d.join("original");

    // Mutate the file between planning and execution. The plan still uses its own bytes.
    let doubled = csv.replace("8.78804477684075672e-03", "1.75760895536815134e-02");
    assert_ne!(csv, doubled);
    fs::write(&path, doubled).unwrap();
    assert!(go(&original, &out, Some(1)).failed.is_empty());
    let summary = |out: &Path, id: &str| -> serde_json::Value {
        let bytes = fs::read(out.join("runs").join(id).join("summary.json")).unwrap();
        serde_json::from_slice(&bytes).unwrap()
    };
    let first = summary(&out, &original.runs[0].id);
    let first_export = &first["damage_export"];
    for dose in first_export["dose_gy"].as_array().unwrap() {
        assert!((dose.as_f64().unwrap() / 10.0 - 1.0).abs() < 1e-12);
    }

    let changed = sweep::plan_from_text(spec, &d).unwrap();
    assert_ne!(original.runs[0].id, changed.runs[0].id);
    assert_ne!(original.sweep_hash, changed.sweep_hash);
    let error = sweep::execute(&changed, &out, None, &mut |_| {}).unwrap_err();
    assert!(
        error.to_string().contains("belongs to a different sweep"),
        "{error}"
    );
    let fresh = d.join("changed");
    assert!(go(&changed, &fresh, Some(1)).failed.is_empty());
    let second = summary(&fresh, &changed.runs[0].id);
    assert_ne!(second["damage_export"]["sha256"], first_export["sha256"]);
    for dose in second["damage_export"]["dose_gy"].as_array().unwrap() {
        assert!((dose.as_f64().unwrap() / 20.0 - 1.0).abs() < 1e-12);
    }

    // Copy only the manifest, then move the whole base input directory away.
    let detached = d.join("detached.json");
    fs::copy(out.join("manifest.json"), &detached).unwrap();
    fs::rename(base_dir, d.join("moved")).unwrap();
    let replayed = sweep::replay(&detached, &d.join("replayed"), Some(2), &mut |_| {}).unwrap();
    assert!(replayed.sweep.failed.is_empty());
    assert!(replayed.mismatches.is_empty(), "{:?}", replayed.mismatches);
    assert_eq!(summary(&d.join("replayed"), &original.runs[0].id), first);

    let mut corrupted: serde_json::Value =
        serde_json::from_slice(&fs::read(&detached).unwrap()).unwrap();
    corrupted["damage_exports"]["radiation_export.csv"]["csv"] =
        csv.replace("# seed = 1", "# seed = 2").into();
    fs::write(&detached, serde_json::to_vec(&corrupted).unwrap()).unwrap();
    let error = sweep::replay(&detached, &d.join("corrupt"), None, &mut |_| {}).unwrap_err();
    assert!(error.to_string().contains("input_hash"), "{error}");
    fs::remove_dir_all(d).unwrap();
}

#[test]
fn an_export_axis_captures_absolute_paths_and_replays_file_errors_per_run() {
    let d = tmp("export-axis");
    let source = d.join("original.csv");
    let csv = include_str!("../../../examples/radiation_export.csv");
    fs::write(&source, csv).unwrap();
    fs::write(
        d.join("base.toml"),
        include_str!("../../../examples/radiation_export.toml"),
    )
    .unwrap();
    let spec = format!(
        "schema_version = 1\nbase = \"base.toml\"\n[[axis]]\nkey = \"radiation.damage_export\"\nvalues = [{:?}, \"missing.csv\"]",
        source.to_str().unwrap()
    );
    let plan = sweep::plan_from_text(&spec, &d).unwrap();
    let out = d.join("out");
    let original = go(&plan, &out, Some(1));
    assert_eq!(original.computed.len(), 2);
    assert_eq!(original.failed.len(), 1);
    assert_eq!(original.failed[0].0, plan.runs[1].id);
    assert!(original.failed[0].1.contains("missing.csv"));

    // Reverse which file exists. Replay must use both captured outcomes.
    fs::rename(source, d.join("missing.csv")).unwrap();
    let replay = sweep::replay(
        &out.join("manifest.json"),
        &d.join("replay"),
        None,
        &mut |_| {},
    )
    .unwrap();
    assert!(replay.mismatches.is_empty(), "{:?}", replay.mismatches);
    assert_eq!(replay.sweep.failed, original.failed);
    fs::remove_dir_all(d).unwrap();
}

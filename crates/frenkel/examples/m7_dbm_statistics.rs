//! Prints the generated blocks of `docs/reports/m7-dbm-statistics.md`, and
//! runs the sharded ensemble of issue #196.
//!
//! ```text
//! cargo run --release --example m7_dbm_statistics            # every block
//! cargo run --release --example m7_dbm_statistics -- sweep   # one block
//! cargo run --release --example m7_dbm_statistics -- shard <case> <first> <count> <file>
//! cargo run --release --example m7_dbm_statistics -- merge <dir-or-file>...
//! ```
//!
//! Blocks: `sweep` (the three-conductor sweep), `radial-ci` (the reduced
//! radial case of the CI test), `rim-check` (the same window with two rim
//! radii, about 2 minutes), `radial-full` (the full radial case, about
//! 13 minutes on 16 threads in a release build) and `radial-size` (the
//! size, anisotropy and matched-DLA analysis of the same records, issue
//! #188). `radial-full` and `radial-size` share one ensemble. Each is printed
//! between the marker comments the report embeds it in, and
//! `crates/frenkel/tests/dbm_stats.rs` fails if an embedded block differs
//! from the library's output by one byte (the `rim-check`, `radial-full`,
//! `radial-size` and `radial-resolve` checks are `#[ignore]`d for their
//! cost). The output is the same on any thread count.
//! Every input is a constant of `frenkel::dbm_validation`, `assumed`
//! (`docs/data-provenance.md`, row "`dbm_validation` inputs").
//!
//! **Shard and merge (issue #196).** The `radial-resolve` block's ensemble is
//! 1300 runs, about 4.5 hours on 16 threads, which outlives a single batch
//! job. `shard` runs one sample sub-range and writes its growth records;
//! `merge` reads a set of those files, concatenates them in sample order and
//! prints the block. The split is exact — sample `s` is a pure function of
//! `(seed, s)` — so a merged set of shards reduces bit-identically to one
//! contiguous ensemble, which `crates/frenkel/tests/dbm_stats.rs` checks.
//! `<case>` is `resolve` (the 1300-run case) or `ci` (the reduced case, for a
//! seconds-long end-to-end check of the shard path). Only `resolve` shards can
//! be merged — `merge` asserts the case, so `ci` shards exist to prove the
//! grow-and-write path and are grown but never merged. A shard computes no
//! statistic: it only grows clusters.

use std::path::{Path, PathBuf};

use frenkel::dbm_validation::{
    merge_shards, parse_shard, reduce_radial_with_size, render_radial, render_resolve,
    render_rim_check, render_size, render_sweep, run_radial, run_radial_with_size, run_shard,
    run_sweep, sweep_case, RadialCase, RADIAL_CI, RADIAL_FULL, RADIAL_RESOLVE, RIM_CHECK,
    SIZE_FULL,
};
use frenkel::testing::render_block;

fn block(name: &str, body: &str) {
    print!("{}", render_block("m7-", "m7_dbm_statistics", name, body));
}

/// The radial case a shard or merge names on the command line.
fn case_by_name(name: &str) -> &'static RadialCase {
    match name {
        "resolve" => &RADIAL_RESOLVE,
        "ci" => &RADIAL_CI,
        other => panic!("unknown case {other:?}: expected `resolve` or `ci`"),
    }
}

/// `shard <case> <first> <count> <file>`: grow samples `first .. first +
/// count` and write their records. Nothing is reduced here.
fn shard(args: &[String]) {
    let [name, first, count, out] = args else {
        panic!("usage: shard <case> <first> <count> <file>");
    };
    let case = case_by_name(name);
    let first: u32 = first.parse().expect("<first> must be a sample index");
    let count: u64 = count.parse().expect("<count> must be a sample count");
    let t = std::time::Instant::now();
    let text = run_shard(case, first, count).expect("shard");
    let wall = t.elapsed().as_secs_f64();
    std::fs::write(out, text).expect("write the shard records");
    eprintln!(
        "shard {name} {first}..{}: {count} runs in {wall:.0} s ({:.2} s/run on {} rayon threads)",
        u64::from(first) + count,
        wall / count as f64,
        rayon::current_num_threads()
    );
}

/// Every `*.records` file under `path`, or `path` itself if it is a file.
fn record_files(path: &Path) -> Vec<PathBuf> {
    if path.is_file() {
        return vec![path.to_path_buf()];
    }
    let mut found: Vec<PathBuf> = std::fs::read_dir(path)
        .unwrap_or_else(|e| panic!("cannot read {}: {e}", path.display()))
        .map(|e| e.expect("directory entry").path())
        .filter(|p| p.extension().is_some_and(|x| x == "records"))
        .collect();
    found.sort();
    found
}

/// `merge <dir-or-file>...`: read the shards, concatenate them in sample
/// order and print the `radial-resolve` block.
fn merge(args: &[String]) {
    assert!(!args.is_empty(), "usage: merge <dir-or-file>...");
    let files: Vec<PathBuf> = args
        .iter()
        .flat_map(|a| record_files(Path::new(a)))
        .collect();
    assert!(!files.is_empty(), "no *.records files in {args:?}");
    let shards = files
        .iter()
        .map(|f| {
            let text = std::fs::read_to_string(f)
                .unwrap_or_else(|e| panic!("cannot read {}: {e}", f.display()));
            parse_shard(&text).unwrap_or_else(|e| panic!("{}: {e}", f.display()))
        })
        .collect();
    let (case, records) = merge_shards(shards).expect("merge the shards");
    assert_eq!(
        case, RADIAL_RESOLVE,
        "merge reduces the discriminating case through SIZE_FULL's windows; \
         these shards are of another case"
    );
    eprintln!(
        "merged {} shard(s) into {} runs of seed {}",
        files.len(),
        records.len(),
        case.seed
    );
    let (result, size) =
        reduce_radial_with_size(&case, &SIZE_FULL, &records).expect("reduce the merged ensemble");
    block("radial-resolve", &render_resolve(&result, &size));
}

fn blocks(only: Option<&str>) {
    let want = |name: &str| only.is_none_or(|o| o == name);
    if want("sweep") {
        block(
            "sweep",
            &render_sweep(&run_sweep(&sweep_case()).expect("sweep")),
        );
    }
    if want("radial-ci") {
        block(
            "radial-ci",
            &render_radial(&run_radial(&RADIAL_CI).expect("radial CI case")),
        );
    }
    if want("rim-check") {
        let results: Vec<_> = RIM_CHECK
            .iter()
            .map(|c| run_radial(c).expect("rim check"))
            .collect();
        block("rim-check", &render_rim_check(&results));
    }
    if want("radial-full") || want("radial-size") {
        let t = std::time::Instant::now();
        let (full, size) =
            run_radial_with_size(&RADIAL_FULL, &SIZE_FULL).expect("radial full case");
        eprintln!("full radial ensemble: {:.0} s", t.elapsed().as_secs_f64());
        if want("radial-full") {
            block("radial-full", &render_radial(&full));
        }
        if want("radial-size") {
            block("radial-size", &render_size(&size));
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.first().map(String::as_str) {
        // `radial-resolve` is not run by the no-argument path: its ensemble is
        // 1300 runs, which is a sharded campaign, not a block to regenerate.
        Some("shard") => shard(&args[1..]),
        Some("merge") => merge(&args[1..]),
        other => blocks(other),
    }
}

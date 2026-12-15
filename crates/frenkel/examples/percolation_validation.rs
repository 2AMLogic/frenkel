//! Generator of the M1 validation tables (`docs/validation/percolation.md`).
//!
//! ```text
//! cargo run --release --example percolation_validation -- [options]
//!   --threads T      rayon threads (default: rayon's default)
//!   --samples N      samples per point (default 2000, the committed value)
//!   --sides a,b,...  lateral sides in cells (default 4,8,16,32,64)
//!   --out DIR        output directory (default docs/validation)
//! ```
//!
//! Writes `percolation_sweep.csv` (the sweep against the column model),
//! `percolation_a0.csv` (the measured comparison), `percolation_sune_slope.csv`
//! and `percolation_sune_weibit.csv` (the comparison with Suñé 2001, issue
//! #768) into the output directory. The measured slopes are read from the
//! `β(t_ox)` rows of `docs/data-provenance.md`. With the defaults the output
//! reproduces the committed files byte for byte on any thread count. A thin
//! driver: all computation is in `frenkel::validation`.

use std::fs::{self, File};
use std::io::BufWriter;
use std::path::PathBuf;
use std::time::Instant;

use frenkel::testing::on_threads;
use frenkel::validation::{
    a0_table, grid, model_lines, parse_measured, slope_rows, sweep, weibit_rows, write_a0_csv,
    write_sune_slope_csv, write_sune_weibit_csv, write_sweep_csv, SWEEP_LAYERS, SWEEP_SAMPLES,
    SWEEP_SEED, SWEEP_SIDES,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let mut threads = None;
    let mut samples = SWEEP_SAMPLES;
    let mut sides = SWEEP_SIDES.to_vec();
    let mut out = root.join("docs/validation");
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        let mut value = || args.next().ok_or(format!("{a} needs a value"));
        match a.as_str() {
            "--threads" => threads = Some(value()?.parse::<usize>()?),
            "--samples" => samples = value()?.parse()?,
            "--sides" => {
                sides = value()?
                    .split(',')
                    .map(str::parse)
                    .collect::<Result<_, _>>()?;
            }
            "--out" => out = PathBuf::from(value()?),
            other => return Err(format!("unknown argument {other}").into()),
        }
    }

    let points = grid(&sides, &SWEEP_LAYERS);
    let start = Instant::now();
    let work = || sweep(&points, SWEEP_SEED, samples);
    let results = match threads {
        Some(t) => on_threads(t, work)?,
        None => work()?,
    };
    eprintln!(
        "{} points x {samples} samples in {:.1} s",
        points.len(),
        start.elapsed().as_secs_f64()
    );

    fs::create_dir_all(&out)?;
    write_sweep_csv(
        &results,
        BufWriter::new(File::create(out.join("percolation_sweep.csv"))?),
    )?;

    let provenance = fs::read_to_string(root.join("docs/data-provenance.md"))?;
    let measured = parse_measured(&provenance);
    let rows = a0_table(&measured, &model_lines(&results));
    write_a0_csv(
        &rows,
        BufWriter::new(File::create(out.join("percolation_a0.csv"))?),
    )?;

    let slope: Vec<_> = results.iter().flat_map(slope_rows).collect();
    write_sune_slope_csv(
        &slope,
        BufWriter::new(File::create(out.join("percolation_sune_slope.csv"))?),
    )?;
    let mut weibit = Vec::new();
    for r in &results {
        weibit.extend(weibit_rows(r)?);
    }
    write_sune_weibit_csv(
        &weibit,
        BufWriter::new(File::create(out.join("percolation_sune_weibit.csv"))?),
    )?;
    eprintln!("wrote {}", out.display());
    Ok(())
}

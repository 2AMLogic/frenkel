//! Runs the sections of a parsed [`Input`] on the library.

use std::path::Path;

use frenkel::lattice::Lattice;
use frenkel::parameter::{Parameter, Source};
use frenkel::percolation;
use frenkel::stats::weibull::{self, WeibullFit};
use frenkel::validation::SWEEP_A0;

use crate::error::CliError;
use crate::input::{Input, LatticeSection, Number, Quantity};
use crate::output::{
    Bounds, Column, PercolationSummary, Report, ReportedParameter, SampleTable, Summary,
    WeibullSummary,
};

/// A user number as a library parameter. The library `Source` has no user
/// variant, so the parameter says `Assumed` and the report layer says `user`.
fn user_parameter(key: &str, n: Number, unit: &'static str) -> Result<Parameter, CliError> {
    Parameter::try_new(n.value, unit, Source::Assumed, n.uncertainty)
        .map_err(|e| CliError::Invalid(format!("{key}: {e}")))
}

/// The lattice and the parameters reported for it.
fn build_lattice(l: &LatticeSection) -> Result<(Lattice, Vec<ReportedParameter>), CliError> {
    let mut reported = Vec::new();
    let a0 = match l.a0 {
        Some(n) => {
            let p = user_parameter("lattice.a0", n, "m")?;
            reported.push(ReportedParameter::user("lattice.a0", &p));
            p
        }
        None => {
            reported.push(ReportedParameter::library("lattice.a0", &SWEEP_A0));
            SWEEP_A0
        }
    };
    let area = user_parameter("lattice.area", l.area, "m^2")?;
    reported.push(ReportedParameter::user("lattice.area", &area));
    let thickness = user_parameter("lattice.thickness", l.thickness, "m")?;
    reported.push(ReportedParameter::user("lattice.thickness", &thickness));
    let lattice = Lattice::from_parameters(a0, area, thickness)
        .map_err(|e| CliError::Run(format!("[lattice]: {e}")))?;
    Ok((lattice, reported))
}

fn weibull_summary(fit: &WeibullFit, quantity: Quantity, data_source: &str) -> WeibullSummary {
    WeibullSummary {
        quantity: quantity.name().to_owned(),
        unit: quantity.unit().to_owned(),
        data_source: data_source.to_owned(),
        n: fit.n,
        failures: fit.failures,
        beta: fit.beta,
        beta_bounds_95: Bounds {
            lower: fit.beta_bounds.lower,
            upper: fit.beta_bounds.upper,
        },
        eta: fit.eta,
        eta_bounds_95: Bounds {
            lower: fit.eta_bounds.lower,
            upper: fit.eta_bounds.upper,
        },
        log_likelihood: fit.log_likelihood,
    }
}

/// Runs the sections present in `input` on the current rayon pool.
///
/// # Errors
///
/// [`CliError::Run`] if the library refuses the lattice, the run or the fit;
/// [`CliError::Invalid`] if a user value is not a valid parameter.
pub fn execute(input: &Input) -> Result<Report, CliError> {
    let mut parameters = Vec::new();
    let mut percolation_summary = None;
    let mut weibull_summary_out = None;
    let mut columns: Vec<(&'static str, Column)> = Vec::new();
    let mut n_bd: Vec<f64> = Vec::new();

    if let (Some(l), Some(p)) = (&input.lattice, &input.percolation) {
        let (lattice, reported) = build_lattice(l)?;
        parameters = reported;
        let rule = l
            .neighbour_rule
            .unwrap_or(crate::input::NeighbourRule::Face);
        let first = p.first_sample.unwrap_or(0);
        let results = percolation::run(&lattice, rule.to_library(), p.seed, first, p.samples)
            .map_err(|e| CliError::Run(format!("[percolation]: {e}")))?;
        let count = results.len();
        let defects: Vec<u32> = results.iter().map(|r| r.defects).collect();
        n_bd = results.iter().map(|r| r.n_bd).collect();
        // Sequential sums in sample order: independent of the thread count.
        let denom = count as f64;
        let mean_defects = defects.iter().map(|&d| f64::from(d)).sum::<f64>() / denom;
        let mean_n_bd = n_bd.iter().sum::<f64>() / denom;
        let (nx, ny, nz) = lattice.dims();
        percolation_summary = Some(PercolationSummary {
            seed: p.seed,
            first_sample: first,
            samples: p.samples,
            neighbour_rule: rule.name().to_owned(),
            cells: [nx, ny, nz],
            mean_defects,
            mean_n_bd,
        });
        columns.push((
            "sample",
            Column::Index(results.iter().map(|r| r.sample).collect()),
        ));
        columns.push(("defects", Column::Count(defects)));
        columns.push(("N_BD", Column::Float(n_bd.clone())));
    }

    if let Some(w) = &input.weibull {
        match &w.samples {
            None => {
                let fit = weibull::fit(&n_bd, &[])
                    .map_err(|e| CliError::Run(format!("[weibull]: {e}")))?;
                weibull_summary_out = Some(weibull_summary(&fit, Quantity::NBd, "percolation"));
            }
            Some(samples) => {
                let quantity = w.quantity.unwrap_or(Quantity::TBd);
                let censored = w
                    .censored
                    .clone()
                    .unwrap_or_else(|| vec![false; samples.len()]);
                let fit = weibull::fit(samples, &censored)
                    .map_err(|e| CliError::Run(format!("[weibull]: {e}")))?;
                weibull_summary_out = Some(weibull_summary(&fit, quantity, "user"));
                #[allow(clippy::cast_possible_truncation)]
                let index = (0..samples.len() as u32).collect();
                columns.push(("sample", Column::Index(index)));
                columns.push((quantity.name(), Column::Float(samples.clone())));
                columns.push(("censored", Column::Flag(censored)));
            }
        }
    }

    Ok(Report {
        summary: Summary {
            frenkel_version: frenkel::version().to_owned(),
            schema_version: input.schema_version,
            parameters,
            percolation: percolation_summary,
            weibull: weibull_summary_out,
        },
        samples: SampleTable { columns },
    })
}

/// Parses `text`, runs it and returns the report.
///
/// # Errors
///
/// Any [`CliError`] from parsing or running.
pub fn run_text(text: &str) -> Result<Report, CliError> {
    execute(&Input::parse(text)?)
}

/// Writes `summary.json` and `samples.csv` into `dir`, creating it.
///
/// # Errors
///
/// [`CliError::Io`] if a file or directory cannot be written.
pub fn write_report(report: &Report, dir: &Path) -> Result<(), CliError> {
    let io = |what: &Path, e: std::io::Error| CliError::Io(format!("{}: {e}", what.display()));
    std::fs::create_dir_all(dir).map_err(|e| io(dir, e))?;
    let summary = dir.join("summary.json");
    std::fs::write(&summary, report.summary_json()).map_err(|e| io(&summary, e))?;
    let samples = dir.join("samples.csv");
    std::fs::write(&samples, report.samples_csv()).map_err(|e| io(&samples, e))?;
    Ok(())
}

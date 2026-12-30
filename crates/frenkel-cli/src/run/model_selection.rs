//! Fit each requested rate law with `frenkel::stats::model_selection` and
//! compare them by AIC and BIC.

use frenkel::comparison::Law;
use frenkel::stats::model_selection::{covariate, fit, StressFit, TIE_TOL};

use crate::input::{comparison_law_name, ModelSelectionSection};
use crate::output::model_selection::{ModelSelectionRow, ModelSelectionSummary};
use crate::output::{Column, SampleTable};
use crate::CliError;

pub(super) fn run(
    m: &ModelSelectionSection,
) -> Result<(ModelSelectionSummary, SampleTable), CliError> {
    let mut rows = Vec::new();
    // Power law and hydrogen release have the same covariate, so one fit.
    let mut shared: Option<StressFit> = None;
    for law in m.selected_laws()? {
        let name = comparison_law_name(law);
        let is_shared = matches!(law, Law::PowerLaw | Law::HydrogenRelease);
        let f = if let Some(f) = shared.filter(|_| is_shared) {
            f
        } else {
            let x: Vec<f64> = m.voltage.iter().map(|&v| covariate(law, v)).collect();
            // A failed fit fails the run: no requested law is dropped.
            fit(&m.times, &m.censored, &x)
                .map_err(|e| CliError::Run(format!("[model_selection] {name}: {e}")))?
        };
        if is_shared {
            shared = Some(f);
        }
        let row = ModelSelectionRow {
            law: name,
            beta: f.beta,
            intercept: f.intercept,
            slope: f.slope,
            k: f.parameters(),
            n: f.n,
            failures: f.failures,
            log_likelihood: f.log_likelihood,
            aic: f.aic(),
            delta_aic: 0.0,
            bic: f.bic(),
            delta_bic: 0.0,
        };
        // JSON would write a non-finite value as `null`.
        for (field, value) in [
            ("beta", row.beta),
            ("intercept", row.intercept),
            ("slope", row.slope),
            ("log_likelihood", row.log_likelihood),
            ("aic", row.aic),
            ("bic", row.bic),
        ] {
            if !value.is_finite() {
                return Err(CliError::Run(format!(
                    "[model_selection] {name}: non-finite {field}"
                )));
            }
        }
        rows.push(row);
    }
    let min_aic = rows.iter().map(|r| r.aic).fold(f64::INFINITY, f64::min);
    let min_bic = rows.iter().map(|r| r.bic).fold(f64::INFINITY, f64::min);
    for row in &mut rows {
        row.delta_aic = row.aic - min_aic;
        row.delta_bic = row.bic - min_bic;
    }
    let is_best = |r: &ModelSelectionRow| r.delta_aic <= TIE_TOL;
    let table = table(&rows, rows.iter().map(is_best).collect());
    let summary = ModelSelectionSummary {
        best: rows.iter().filter(|r| is_best(r)).map(|r| r.law).collect(),
        tie_tolerance: TIE_TOL,
        laws: rows,
    };
    Ok((summary, table))
}

/// `model_selection.csv`: the rows of the summary and a `best` flag.
fn table(rows: &[ModelSelectionRow], best: Vec<bool>) -> SampleTable {
    let float = |f: fn(&ModelSelectionRow) -> f64| Column::Float(rows.iter().map(f).collect());
    // Each count is at most the length of the input arrays.
    #[allow(clippy::cast_possible_truncation)]
    let count = |f: fn(&ModelSelectionRow) -> usize| {
        Column::Count(rows.iter().map(|r| f(r) as u32).collect())
    };
    let law = Column::Text(rows.iter().map(|r| Some(r.law.to_owned())).collect());
    SampleTable {
        columns: [
            ("law", law),
            ("beta", float(|r| r.beta)),
            ("intercept", float(|r| r.intercept)),
            ("slope", float(|r| r.slope)),
            ("k", count(|r| r.k)),
            ("n", count(|r| r.n)),
            ("failures", count(|r| r.failures)),
            ("log_likelihood", float(|r| r.log_likelihood)),
            ("aic", float(|r| r.aic)),
            ("delta_aic", float(|r| r.delta_aic)),
            ("bic", float(|r| r.bic)),
            ("delta_bic", float(|r| r.delta_bic)),
            ("best", Column::Flag(best)),
        ]
        .into_iter()
        .map(|(h, c)| (h.into(), c))
        .collect(),
    }
}

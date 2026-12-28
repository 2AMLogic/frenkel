//! The `[gap]` section of `frenkel-cli run`: the gap Monte Carlo of
//! `frenkel::gap` (`docs/design/m8-gaps.md`) on the rate law of
//! `[rate_law]`, at one constant voltage and one temperature, with an
//! optional end time. The runner returns what the section adds to the
//! report: its summary, the parameters it reports and its CSV columns.
//! [`super::execute`] collects them. Nothing here is a public path of the
//! crate.
//!
//! The samples are `frenkel::gap::run`, nothing else, so the CSV is the
//! library's bit for bit. On top of the samples the CLI fits a Weibull law
//! to the `t_BD` it has (`frenkel::stats::weibull::fit`, right-censoring
//! included) and reports the fit, or why the sample has none.
//!
//! `frenkel::gap` carries no validity flags, so the CLI checks the drive of
//! every spacing class a tile drew (`Gap::field_of`, `gap.temperature`)
//! against the law's `validity()` and, where the issue of the law's data is
//! known, against the range of the paper's data.

use std::borrow::Cow;
use std::collections::BTreeSet;

use frenkel::gap::{self, Gap, GapError, GapGeometry, GapSample};
use frenkel::kinetics::impact_damage::{LLOYD2006, TDDB_FIELD_RANGE};
use frenkel::kinetics::sqrt_e::{chen_2006, CHEN2006};
use frenkel::kinetics::{Drive, GenerationRate, OutOfRange, Validity};
use frenkel::stats::weibull;
use frenkel::validation::SWEEP_A0;

use super::{build_law, reported_user, user_parameter, weibull_summary, SampleOutput};
use crate::error::CliError;
use crate::input::{GapGeometryKind, GapSection, LawName, Quantity, RateLawSection};
use crate::output::{Column, GapSummary, GapWeibull, ReportedParameter};

/// Why a gap could not be set up or run, as the CLI reports it: the
/// library's reason against the keys it concerns.
fn gap_error(e: GapError, g: &GapSection) -> CliError {
    let invalid = |what: String| CliError::Invalid(what);
    match e {
        GapError::Invalid(what) => match what {
            "spread must be finite and not negative" => {
                invalid("`gap.spread` must not be negative (0 is a uniform spacing)".to_owned())
            }
            "cell size" => invalid("`gap.a0` must be positive and finite".to_owned()),
            "spacing" => invalid("`gap.spacing` must be positive and finite".to_owned()),
            "length" => invalid("`gap.length` must be positive and finite".to_owned()),
            "thickness" => invalid("`gap.thickness` must be positive and finite".to_owned()),
            "overlap area" => invalid("`gap.area` must be positive and finite".to_owned()),
            "relative permittivity" => {
                invalid("`gap.eps_r` must be positive and finite".to_owned())
            }
            other => CliError::Run(format!("[gap]: {other}")),
        },
        GapError::Lattice(e) => invalid(format!(
            "`gap.spacing` must be a whole number of `gap.a0` cells, at least one: {e}"
        )),
        GapError::BelowOneTile(r) | GapError::NotWholeTiles(r) => {
            let (keys, noun) = match g.geometry_name() {
                GapGeometryKind::Lateral => {
                    ("`gap.length` and `gap.thickness`", "length x thickness")
                }
                GapGeometryKind::Vertical => ("`gap.area`", "overlap area"),
            };
            invalid(format!(
                "{keys}: the {noun} is {r} tiles of side `gap.tile_cells` x `gap.a0`; it \
                 must be a whole number of tiles, at least one"
            ))
        }
        GapError::SpreadAboveMean { spacing, spread } => invalid(format!(
            "`gap.spread` must not exceed `gap.spacing`: {spread:e} m is above {spacing:e} m"
        )),
        GapError::Field(e) => CliError::Run(format!(
            "[gap]: the field solve refused the gap (gap.spacing, gap.eps_r, gap.voltage): {e:?}"
        )),
        GapError::Integrator { cells, error } => CliError::Run(format!(
            "[gap]: a tile of {cells} cells of spacing: {error}"
        )),
        GapError::TooManySamples(e) => invalid(format!("gap.first_sample and gap.samples: {e}")),
    }
}

/// The fit of the `t_BD` of a gap run, or why there is none. A sample that
/// never broke down under a stress with no end has no finite censoring time
/// and cannot enter a fit; with an end time it is censored there, as in
/// the CSV.
fn gap_weibull(results: &[GapSample], end_time: f64) -> GapWeibull {
    let unavailable = |reason: String| GapWeibull {
        available: false,
        reason: Some(reason),
        fit: None,
    };
    if !end_time.is_finite() && results.iter().any(|s| s.t_bd.is_none()) {
        return unavailable(
            "a sample never broke down and the stress has no end time, so it has no finite \
             censoring time; give gap.end_time to censor it there"
                .into(),
        );
    }
    let times: Vec<f64> = results.iter().map(|s| s.t_bd.unwrap_or(end_time)).collect();
    let censored: Vec<bool> = results.iter().map(|s| s.t_bd.is_none()).collect();
    match weibull::fit(&times, &censored) {
        Ok(fit) => GapWeibull {
            available: true,
            reason: None,
            fit: Some(weibull_summary(&fit, Quantity::TBd, "gap")),
        },
        Err(e) => unavailable(e.to_string()),
    }
}

/// Whether the law's `lambda_ref` is a calibrated one: the rule of
/// `frenkel::integrator::SampleResult::time_calibrated`, which the gap
/// sample does not carry.
fn time_calibrated(law: &dyn GenerationRate) -> bool {
    law.parameters()
        .iter()
        .find(|p| p.name == "lambda_ref")
        .is_some_and(|p| !p.parameter.is_assumed())
}

/// The range of the paper data behind a law, and how to name it. The limits
/// are the library's opt-in ones; they are not set on the law, since
/// `with_validity` would replace the law's own limits.
fn data_range(law: LawName) -> Option<(Validity, String)> {
    match law {
        LawName::SqrtE => Some((
            chen_2006::VALIDITY,
            format!("{CHEN2006} (Chen et al. 2006, Table 1)"),
        )),
        LawName::ImpactDamage => Some((
            TDDB_FIELD_RANGE,
            format!("{LLOYD2006} (Lloyd et al. 2006, Fig. 3)"),
        )),
        _ => None,
    }
}

/// Relative slack on the paper's limits, so that a field `V / (n a0)` equal
/// to a limit in exact arithmetic is not reported because of rounding.
const RANGE_REL_TOL: f64 = 1.0e-12;

/// `validity` with its field and temperature limits widened by
/// [`RANGE_REL_TOL`].
fn widened(mut validity: Validity) -> Validity {
    for b in [&mut validity.field, &mut validity.temperature] {
        b.min = b.min.map(|v| v - v.abs() * RANGE_REL_TOL);
        b.max = b.max.map(|v| v + v.abs() * RANGE_REL_TOL);
    }
    validity
}

/// The warnings of a gap run (`gap.out_of_range`): every drawn spacing class
/// against the law's own limits and the paper's. One entry per range,
/// quantity and side, at the value furthest out.
fn gap_out_of_range(
    gap: &Gap<'_>,
    results: &[GapSample],
    law: &dyn GenerationRate,
    name: LawName,
    temperature: f64,
) -> Vec<String> {
    let drawn: BTreeSet<u32> = results
        .iter()
        .flat_map(|s| s.spacing_cells.iter().copied())
        .collect();
    let data = data_range(name);
    let mut ranges = vec![(law.validity(), law.validity(), None)];
    if let Some((range, source)) = &data {
        ranges.push((widened(*range), *range, Some(source)));
    }
    let mut out = Vec::new();
    for (check, stated, source) in ranges {
        // The furthest value per quantity and side (`true`: above).
        let mut worst: Vec<(OutOfRange, bool, u32)> = Vec::new();
        for &cells in &drawn {
            let field = gap.field_of(cells).expect("a drawn class has a field");
            for o in check.check(&Drive::new(temperature).with_field(field)) {
                let above = o.bounds.max.is_some_and(|max| o.value > max);
                match worst
                    .iter_mut()
                    .find(|(w, a, _)| w.quantity == o.quantity && *a == above)
                {
                    Some(w)
                        if (above && o.value > w.0.value) || (!above && o.value < w.0.value) =>
                    {
                        *w = (o, above, cells);
                    }
                    Some(_) => {}
                    None => worst.push((o, above, cells)),
                }
            }
        }
        for (o, _, cells) in worst {
            let o = OutOfRange {
                bounds: stated.bounds(o.quantity),
                ..o
            };
            let at = match o.quantity {
                frenkel::kinetics::Quantity::Field => format!("spacing of {cells} cells: "),
                _ => String::new(),
            };
            let of = source.map_or_else(
                || "the law's own validity".to_owned(),
                |s| format!("the data of {s}"),
            );
            out.push(format!("{at}{o} of {of}"));
        }
    }
    out
}

/// Runs `[gap]`.
pub(super) fn run_gap(
    r: &RateLawSection,
    g: &GapSection,
) -> Result<SampleOutput<GapSummary>, CliError> {
    let mut reported = Vec::new();
    // No law that runs here reads `t_ox` (`Input::parse` refused the
    // others), so the law is built at NaN: a slip fails loudly.
    let (law, law_reported) = build_law(r, f64::NAN)?;
    reported.extend(law_reported);
    let a0 = match g.a0 {
        Some(n) => reported_user(&mut reported, "gap.a0", n, "m")?,
        None => {
            reported.push(ReportedParameter::library("gap.a0", &SWEEP_A0));
            SWEEP_A0
        }
    };
    let spacing = reported_user(&mut reported, "gap.spacing", g.spacing, "m")?;
    // The Gaussian spacing distribution is an assumption of the model
    // (`docs/design/m8-gaps.md`, section 3), so its spread is reported
    // `assumed` even when the user states it, as the parameters of
    // `[population]` are.
    let spread = user_parameter("gap.spread", g.spread.unwrap_or_default(), "m")?;
    reported.push(ReportedParameter::library("gap.spread", &spread));
    let kind = g.geometry_name();
    let geometry = match kind {
        GapGeometryKind::Lateral => {
            let length = reported_user(
                &mut reported,
                "gap.length",
                g.length.expect("validated by Input::parse"),
                "m",
            )?;
            let thickness = reported_user(
                &mut reported,
                "gap.thickness",
                g.thickness.expect("validated by Input::parse"),
                "m",
            )?;
            GapGeometry::lateral(
                a0.value(),
                spacing.value(),
                length.value(),
                thickness.value(),
                g.tile_cells,
                spread.value(),
            )
        }
        GapGeometryKind::Vertical => {
            let area = reported_user(
                &mut reported,
                "gap.area",
                g.area.expect("validated by Input::parse"),
                "m^2",
            )?;
            let eps_r = reported_user(
                &mut reported,
                "gap.eps_r",
                g.eps_r.expect("validated by Input::parse"),
                "1",
            )?;
            GapGeometry::vertical(
                a0.value(),
                spacing.value(),
                area.value(),
                eps_r.value(),
                g.tile_cells,
                spread.value(),
            )
        }
    }
    .map_err(|e| gap_error(e, g))?;
    let voltage = reported_user(&mut reported, "gap.voltage", g.voltage, "V")?.value();
    let temperature = reported_user(&mut reported, "gap.temperature", g.temperature, "K")?.value();
    let end_time = match g.end_time {
        Some(n) => reported_user(&mut reported, "gap.end_time", n, "s")?.value(),
        None => f64::INFINITY,
    };
    let rule = g
        .neighbour_rule
        .unwrap_or(crate::input::NeighbourRule::Face);
    let gap = Gap::new(
        geometry,
        rule.to_library(),
        law.as_ref(),
        voltage,
        temperature,
        end_time,
    )
    .map_err(|e| gap_error(e, g))?;
    let first = g.first_sample.unwrap_or(0);
    let results = gap::run(&gap, g.seed, first, g.samples).map_err(|e| gap_error(e, g))?;
    let broken_down = results.iter().filter(|s| s.t_bd.is_some()).count() as u64;
    // As for the integrator: a sample with no breakdown is `censored` at
    // the end time, `inf` when there is none.
    let columns: Vec<(Cow<'static, str>, Column)> = vec![
        (
            "sample".into(),
            Column::Index(results.iter().map(|s| s.sample).collect()),
        ),
        (
            "tile".into(),
            Column::OptionalIndex(results.iter().map(|s| s.tile).collect()),
        ),
        (
            "t_BD".into(),
            Column::Float(results.iter().map(|s| s.t_bd.unwrap_or(end_time)).collect()),
        ),
        (
            "censored".into(),
            Column::Flag(results.iter().map(|s| s.t_bd.is_none()).collect()),
        ),
    ];
    let samples = results.len() as u64;
    let summary = GapSummary {
        geometry: kind.name().to_owned(),
        law: r.law_name().name().to_owned(),
        ion_flux: (r.law_name() == LawName::SqrtE).then(|| r.ion_flux_name().to_owned()),
        voltage,
        temperature,
        end_time: end_time.is_finite().then_some(end_time),
        tiles: geometry.tiles(),
        tile_cells: g.tile_cells,
        mean_spacing_cells: geometry.mean_cells(),
        max_spacing_cells: geometry.max_cells(),
        seed: g.seed,
        first_sample: first,
        samples,
        neighbour_rule: rule.name().to_owned(),
        broken_down,
        censored: samples - broken_down,
        time_calibrated: time_calibrated(law.as_ref()),
        out_of_range: gap_out_of_range(&gap, &results, law.as_ref(), r.law_name(), temperature),
        weibull: gap_weibull(&results, end_time),
    };
    Ok((summary, reported, columns, None))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::input::Number;

    fn number(value: f64) -> Number {
        Number {
            value,
            uncertainty: None,
        }
    }

    fn section(geometry: &str) -> GapSection {
        GapSection {
            geometry: Some(geometry.into()),
            a0: None,
            spacing: number(4.0e-9),
            spread: Some(number(5.0e-10)),
            tile_cells: 4,
            length: None,
            thickness: None,
            area: None,
            eps_r: None,
            voltage: number(5.0),
            temperature: number(300.0),
            end_time: None,
            seed: 1,
            samples: 64,
            first_sample: None,
            neighbour_rule: None,
        }
    }

    fn message(e: GapError, geometry: &str) -> String {
        gap_error(e, &section(geometry)).to_string()
    }

    /// Every `GapError` variant names the keys it concerns, also the two
    /// the validated input cannot reach (`Field`, `Integrator`).
    #[test]
    fn every_gap_error_names_its_keys() {
        for (e, key) in [
            (GapError::Invalid("cell size"), "gap.a0"),
            (GapError::Invalid("spacing"), "gap.spacing"),
            (GapError::Invalid("length"), "gap.length"),
            (GapError::Invalid("thickness"), "gap.thickness"),
            (GapError::Invalid("overlap area"), "gap.area"),
            (GapError::Invalid("relative permittivity"), "gap.eps_r"),
            (
                GapError::Invalid("spread must be finite and not negative"),
                "gap.spread",
            ),
        ] {
            let m = message(e, "lateral");
            assert!(m.contains(key), "{m}");
        }
        let m = message(
            GapError::Lattice(frenkel::lattice::LatticeError::NotInteger {
                quantity: frenkel::lattice::Quantity::Thickness,
                ratio: 2.5,
            }),
            "lateral",
        );
        assert!(m.contains("gap.spacing") && m.contains("gap.a0"), "{m}");
        for e in [GapError::BelowOneTile(0.5), GapError::NotWholeTiles(1.5)] {
            let m = message(e, "lateral");
            assert!(
                m.contains("gap.length")
                    && m.contains("gap.thickness")
                    && m.contains("gap.tile_cells"),
                "{m}"
            );
        }
        let m = message(
            GapError::SpreadAboveMean {
                spacing: 4.0e-9,
                spread: 5.0e-9,
            },
            "lateral",
        );
        assert!(m.contains("gap.spread") && m.contains("gap.spacing"), "{m}");
        let m = message(
            GapError::TooManySamples(frenkel::rng::TooManySamples {
                first: u32::MAX,
                count: 2,
            }),
            "lateral",
        );
        assert!(
            m.contains("gap.first_sample") && m.contains("gap.samples"),
            "{m}"
        );
        let m = message(
            GapError::Field(frenkel::fields::FieldError::EmptyStack),
            "lateral",
        );
        assert!(m.contains("[gap]") && m.contains("gap.voltage"), "{m}");
        let m = message(
            GapError::Integrator {
                cells: 4,
                error: frenkel::integrator::IntegratorError::NotPiecewiseConstant,
            },
            "lateral",
        );
        assert!(m.contains("[gap]") && m.contains("4 cells"), "{m}");
    }

    /// The facing-area refusal names the vertical keys for a vertical gap.
    #[test]
    fn a_vertical_facing_area_refusal_names_area_only() {
        let m = message(GapError::NotWholeTiles(1.5), "vertical");
        assert!(
            m.contains("gap.area") && m.contains("gap.tile_cells"),
            "{m}"
        );
        assert!(
            !m.contains("gap.length") && !m.contains("gap.thickness"),
            "{m}"
        );
    }
}

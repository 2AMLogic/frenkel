//! The validation report: one registry of the published-physics checks of the
//! milestones, run at a CI-sized budget and rendered as Markdown or JSON.
//!
//! The roadmap's M6 done-when ends "and get the validation report". Each
//! milestone's check lives in a library function (`validation::sweep`,
//! `comparison::table`, `dbm_validation::run_radial`) and is asserted by a
//! test. This module calls those functions and compares what they return
//! against the tolerance constants the tests assert against
//! ([`crate::comparison::SLOPE_TOL`], [`crate::comparison::ORDER_TOL`],
//! [`dbm_validation::RADIAL_CI_MAX_SE`], the Dvoretzky-Kiefer-Wolfowitz
//! thresholds of [`validation::PointResult`] and the radial criterion of
//! [`dbm_validation::RadialResult::criterion`]), so a report row and a test
//! can not disagree about a tolerance. A check is one [`Check`] record: its
//! clause, observed value, reference, tolerance, verdict and the
//! `docs/data-provenance.md` row it rests on.
//!
//! The report does not turn an open clause into a green line. The status of a
//! row's provenance (`cited`, `assumed` or `unchecked`) is printed next to the
//! verdict, and the report lists the milestones it does not cover.
//!
//! Adding a check is one entry in the milestone's function below (or a new
//! function called from [`checks`]). Every number in a [`Check`] comes from a
//! deterministic library call, so the rendered bytes do not depend on the
//! thread count.

use std::f64::consts::PI;
use std::fmt::{self, Write as _};

use crate::comparison::{
    self, compare, local_log_slope, table, AnchoredLaws, Law, ANCHOR_SLOPE, ORDER_TOL, SLOPE_TOL,
    STRESS_VOLTAGES,
};
use crate::conduction::qpc::{
    QuantumPointContact, CONDUCTANCE_QUANTUM, CONDUCTANCE_QUANTUM_REL_TOL, ZERO_BIAS_ALPHA_PER_EV,
    ZERO_BIAS_MODES, ZERO_BIAS_REL_TOL, ZERO_BIAS_U, ZERO_BIAS_X,
};
use crate::constants::{ELEMENTARY_CHARGE, HBAR};
#[cfg(feature = "fieldmap")]
use crate::dbm_stats::Z_95;
use crate::dbm_validation::{self, D_DLA, RADIAL_CI, RADIAL_CI_MAX_SE};
#[cfg(feature = "fieldmap")]
use crate::edge_validation as edge;
use crate::integrator_validation as integ;
use crate::markdown_table::table_cells;
use crate::parameter::Parameter;
use crate::pulsed_validation as pulsed;
use crate::rating::{rate, Rating, Request, TEST_HYDROGEN_REL_TOL, TEST_REFERENCE, TEST_REL_TOL};
use crate::stack_validation as stack;
use crate::stats::weibull_coverage::{cells, nominal_standard_error, run_cell, Scheme, PASS_HIGH};
use crate::stress::schedule::Schedule;
use crate::trend_validation as trend;
use crate::validation::{self, grid, sweep, SWEEP_SAMPLES, SWEEP_SEED};

/// The text of `docs/data-provenance.md`, the table every [`Check`] names a
/// row of.
pub const PROVENANCE: &str = include_str!("../../../docs/data-provenance.md");

/// How much work [`checks`] does.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Budget {
    /// What `cargo test --workspace` can afford. The same cases as the
    /// milestones' own CI tests.
    Ci,
}

impl Budget {
    /// The name printed in the report.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Ci => "ci",
        }
    }
}

/// How a [`Check`] compares its observed value with its reference.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Rule {
    /// `|observed - reference| <= tolerance`.
    Within,
    /// `observed - reference <= tolerance`: a one-sided bound.
    AtMost,
}

impl Rule {
    /// The rule as printed in the report.
    #[must_use]
    pub const fn text(self) -> &'static str {
        match self {
            Self::Within => "|observed - reference| <= tolerance",
            Self::AtMost => "observed - reference <= tolerance",
        }
    }
}

/// The outcome of a [`Check`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Verdict {
    /// The rule holds.
    Pass,
    /// The rule does not hold, or a number is not finite.
    Fail,
}

impl Verdict {
    /// `PASS` or `FAIL`.
    #[must_use]
    pub const fn text(self) -> &'static str {
        match self {
            Self::Pass => "PASS",
            Self::Fail => "FAIL",
        }
    }
}

/// One published-physics check.
#[derive(Debug, Clone, PartialEq)]
pub struct Check {
    /// Unique identifier, `m<milestone>.<name>`.
    pub id: &'static str,
    /// The milestone it belongs to, as `M1`, `M2`, `M7`.
    pub milestone: &'static str,
    /// What is checked, and against what.
    pub clause: &'static str,
    /// What the library returned.
    pub observed: f64,
    /// The value `observed` is compared with.
    pub reference: f64,
    /// The allowed difference, in the unit of `observed`.
    pub tolerance: f64,
    /// How the three are compared.
    pub rule: Rule,
    /// The start of the `Name` cell of the `docs/data-provenance.md` row the
    /// check rests on. It must select exactly one row (a test checks this).
    pub provenance: &'static str,
}

impl Check {
    /// The verdict: [`Verdict::Fail`] if any of the three numbers is not
    /// finite, else the [`Rule`] decides.
    #[must_use]
    pub fn verdict(&self) -> Verdict {
        let (o, r, t) = (self.observed, self.reference, self.tolerance);
        if !(o.is_finite() && r.is_finite() && t.is_finite()) {
            return Verdict::Fail;
        }
        let holds = match self.rule {
            Rule::Within => (o - r).abs() <= t,
            Rule::AtMost => o - r <= t,
        };
        if holds {
            Verdict::Pass
        } else {
            Verdict::Fail
        }
    }
}

/// Why the report could not be produced (a library call failed, not a check).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReportError(pub String);

impl fmt::Display for ReportError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "validation report: {}", self.0)
    }
}

impl std::error::Error for ReportError {}

fn lib_err(what: &str, e: impl fmt::Display) -> ReportError {
    ReportError(format!("{what}: {e}"))
}

/// Lateral sides of the M1 sweep points of the [`Budget::Ci`] budget.
pub const M1_CI_SIDES: [u32; 1] = [4];

/// Layer counts of the M1 sweep points of the [`Budget::Ci`] budget (the
/// points of `every_bound_check_holds_on_the_side_4_points` in
/// `crates/frenkel/tests/percolation_validation.rs`).
pub const M1_CI_LAYERS: [u32; 4] = [1, 2, 5, 10];

const M1_KEY: &str = "Validation sweep geometry and seed";
const M2_ANCHOR_KEY: &str = "`comparison::ANCHOR_SLOPE`";
const M2_TIE_KEY: &str = "`comparison::SLOPE_STEP` and `TIE_REL_TOL`";
const M2_RATING_KEY: &str = "`rating` test inputs";
const M11_KEY: &str = "`weibull_coverage` inputs (#215)";
const M7_DLA_KEY: &str = "`dbm_validation::D_DLA` and `D_DLA_UNCERTAINTY`";
const M7_INPUTS_KEY: &str = "`dbm_validation` inputs (#64)";
#[cfg(feature = "fieldmap")]
const M3_KEY: &str = "M3 edge localisation inputs";
const M4_G0_KEY: &str = "`conduction::qpc::CONDUCTANCE_QUANTUM`";
const M4_MODES_KEY: &str = "QPC mode count `N`";
const M5_KAPPA_KEY: &str = "M5 trend: growth rate against film thermal conductivity";
const M9_DUTY_KEY: &str = "`PulsedStress` duty-cycle test inputs (#213)";
const M9_FREQ_KEY: &str = "Frequency-term test inputs (#235)";
const M10_BINNED_KEY: &str = "M10 integrator validation inputs";
const M10_ONE_LAYER_KEY: &str = "M10 one-layer exponential inputs";
const M5_RISE_KEY: &str = "M5 trend: growth rate against spot temperature and spot voltage";
const M8_STACK_KEY: &str = "`stack` test inputs (#212)";
#[cfg(feature = "fieldmap")]
const M8_DIVIDER_KEY: &str = "M3 multi-electrode stack test inputs";
const COAXIAL_KEY: &str = "Coaxial cylindrical validation inputs (#774)";

#[allow(clippy::cast_precision_loss)]
fn count(n: usize) -> f64 {
    n as f64
}

/// M1: the column model bounds the simulated breakdown count
/// (`docs/validation/percolation.md`). Calls [`validation::sweep`].
fn m1(out: &mut Vec<Check>) -> Result<(), ReportError> {
    let points = grid(&M1_CI_SIDES, &M1_CI_LAYERS);
    let results = sweep(&points, SWEEP_SEED, SWEEP_SAMPLES).map_err(|e| lib_err("M1 sweep", e))?;
    let first = results
        .first()
        .ok_or_else(|| ReportError("M1 sweep returned no points".to_owned()))?;
    let fold = |f: fn(&validation::PointResult) -> f64, g: fn(f64, f64) -> f64, init: f64| {
        results.iter().map(f).fold(init, g)
    };
    out.push(Check {
        id: "m1.pathwise_bound",
        milestone: "M1",
        clause:
            "k_sim <= k_col for every sample of every sweep point (sweep points that violate it)",
        observed: count(results.iter().filter(|r| !r.pathwise_bound).count()),
        reference: 0.0,
        tolerance: 0.0,
        rule: Rule::AtMost,
        provenance: M1_KEY,
    });
    out.push(Check {
        id: "m1.dominance",
        milestone: "M1",
        clause: "S_sim(k) <= S(k) within the one-sided DKW threshold at CHECK_ALPHA (largest excess over the points)",
        observed: fold(|r| r.dominance_excess, f64::max, f64::NEG_INFINITY),
        reference: 0.0,
        tolerance: fold(validation::PointResult::dkw_one_sided, f64::min, f64::INFINITY),
        rule: Rule::AtMost,
        provenance: M1_KEY,
    });
    out.push(Check {
        id: "m1.eta_bound",
        milestone: "M1",
        clause: "the lower 95 % bound of the fitted eta is at most the column 1 - 1/e quantile (sweep points that violate it)",
        observed: count(
            results
                .iter()
                .filter(|r| r.eta_bound_holds() == Some(false))
                .count(),
        ),
        reference: 0.0,
        tolerance: 0.0,
        rule: Rule::AtMost,
        provenance: M1_KEY,
    });
    debug_assert!(first.samples == SWEEP_SAMPLES);
    Ok(())
}

/// M2: the four rate laws, anchored to the same local slope, extrapolate in
/// the order the hypotheses predict (`docs/reports/m2-model-comparison.md`).
/// Calls [`comparison::table`] and [`comparison::compare`].
fn m2(out: &mut Vec<Check>) {
    let rows = table();
    let mut slope_dev: f64 = 0.0;
    for vs in STRESS_VOLTAGES {
        let laws = AnchoredLaws::new(vs);
        for law in Law::ALL {
            let slope = local_log_slope(laws.get(law), vs);
            slope_dev = slope_dev.max((slope - ANCHOR_SLOPE.value()).abs());
        }
    }
    out.push(Check {
        id: "m2.anchor_slope",
        milestone: "M2",
        clause: "every law has d ln(lambda) / d ln(V) = 44 at each stress voltage (largest deviation from ANCHOR_SLOPE)",
        observed: slope_dev,
        reference: 0.0,
        tolerance: SLOPE_TOL,
        rule: Rule::AtMost,
        provenance: M2_ANCHOR_KEY,
    });
    out.push(Check {
        id: "m2.ordering",
        milestone: "M2",
        clause:
            "the extrapolated ratios order as E < P = H < 1/E on every grid row (rows that do not)",
        observed: count(
            rows.iter()
                .filter(|r| {
                    let (e, p, inv) = (
                        r.point(Law::ThermochemicalE).ratio,
                        r.point(Law::PowerLaw).ratio,
                        r.point(Law::OneOverE).ratio,
                    );
                    !(e < p && p < inv && r.ordering() == "E < P = H < 1/E")
                })
                .count(),
        ),
        reference: 0.0,
        tolerance: 0.0,
        rule: Rule::AtMost,
        provenance: M2_TIE_KEY,
    });
    out.push(Check {
        id: "m2.hydrogen_release_equals_power_law",
        milestone: "M2",
        clause: "hydrogen release and the power law share their voltage exponent, so their ratios agree (largest relative difference over the grid)",
        observed: rows
            .iter()
            .map(|r| {
                (r.point(Law::HydrogenRelease).ratio / r.point(Law::PowerLaw).ratio - 1.0).abs()
            })
            .fold(0.0, f64::max),
        reference: 0.0,
        tolerance: ORDER_TOL,
        rule: Rule::AtMost,
        provenance: M2_ANCHOR_KEY,
    });
    out.push(Check {
        id: "m2.equal_voltages",
        milestone: "M2",
        clause: "a use voltage equal to the stress voltage gives a ratio of exactly 1 (largest deviation over the laws and stress voltages)",
        observed: STRESS_VOLTAGES
            .iter()
            .flat_map(|&vs| compare(vs, vs).points)
            .map(|p| (p.ratio - 1.0).abs())
            .fold(0.0, f64::max),
        reference: 0.0,
        tolerance: 0.0,
        rule: Rule::AtMost,
        provenance: M2_TIE_KEY,
    });
}

/// Replicates per cell of the reduced M11 coverage run.
pub const M11_CI_REPLICATES: u32 = 300;

/// Multiple of [`nominal_standard_error`] added to the pass band by the
/// reduced M11 run (the `2 sigma` convention of the M7 row).
pub const M11_CI_SIGMAS: f64 = 2.0;

fn rating_bias(r: &[Rating; 4], law: Law) -> f64 {
    r.iter()
        .find(|x| x.law == law)
        .and_then(|x| x.limit.peak_bias())
        .unwrap_or(f64::NAN)
}

/// M2 rating: the voltage rating inverts `t_BD(V)` in closed form
/// (`docs/reports/m2-rating.md`). Calls [`rate`].
fn m2_rating(out: &mut Vec<Check>) -> Result<(), ReportError> {
    let reference = TEST_REFERENCE;
    let request = |schedule: &Schedule, area: f64, fraction: f64, beta: f64| {
        rate(&Request {
            oxide_thickness: comparison::OXIDE_THICKNESS.value(),
            temperature: comparison::TEMPERATURE.value(),
            area,
            fraction,
            beta,
            schedule,
            reference,
        })
        .map_err(|e| lib_err("M2 rating", e))
    };
    // The reference reproduces itself.
    let hold = Schedule::constant_voltage(reference.voltage, reference.time)
        .map_err(|e| lib_err("M2 rating schedule", e))?;
    let own = request(&hold, reference.area, reference.fraction, 1.7)?;
    out.push(Check {
        id: "m2.rating_reference_reproduces",
        milestone: "M2",
        clause: "rating the reference stress at the reference area and failure fraction returns the reference voltage for every law (largest relative deviation)",
        observed: Law::ALL
            .iter()
            .map(|&l| (rating_bias(&own, l) / reference.voltage - 1.0).abs())
            .fold(0.0, f64::max),
        reference: 0.0,
        tolerance: TEST_REL_TOL,
        rule: Rule::AtMost,
        provenance: M2_RATING_KEY,
    });
    // Power-law closed form: V = V_ref (Gamma_F / (lambda_ref t))^(1/n).
    let (area, fraction, beta, t) = (1.0e-8, 1.0e-6, 1.7, 1.0e5);
    let s = Schedule::constant_voltage(1.0, t).map_err(|e| lib_err("M2 rating schedule", e))?;
    let r = request(&s, area, fraction, beta)?;
    let q = (reference.area / area).powf(1.0 / beta)
        * ((-(-fraction).ln_1p()) / (-(-reference.fraction).ln_1p())).powf(1.0 / beta);
    let closed = reference.voltage * (q * reference.time / t).powf(1.0 / ANCHOR_SLOPE.value());
    out.push(Check {
        id: "m2.rating_power_law_closed_form",
        milestone: "M2",
        clause: "the power-law rating equals the closed-form inversion with Weibull area and failure-fraction scaling (relative deviation, 1e-8 m^2, F = 1e-6, beta = 1.7, 1e5 s)",
        observed: (rating_bias(&r, Law::PowerLaw) / closed - 1.0).abs(),
        reference: 0.0,
        tolerance: TEST_REL_TOL,
        rule: Rule::AtMost,
        provenance: M2_RATING_KEY,
    });
    out.push(Check {
        id: "m2.rating_hydrogen_closed_form",
        milestone: "M2",
        clause: "the hydrogen-release rating equals the power-law closed form at the same case (relative deviation)",
        observed: (rating_bias(&r, Law::HydrogenRelease) / closed - 1.0).abs(),
        reference: 0.0,
        tolerance: TEST_HYDROGEN_REL_TOL,
        rule: Rule::AtMost,
        provenance: M2_RATING_KEY,
    });
    Ok(())
}

/// M3: on a geometry with an edge, the first defects shift toward the
/// enhanced-field region by the amount the field ratio and the rate law
/// predict (`docs/reports/m3-edge-localisation.md`). Calls
/// [`edge::first_defects`] and [`edge::predicted`].
#[cfg(feature = "fieldmap")]
fn m3(out: &mut Vec<Check>) -> Result<(), ReportError> {
    let e = |what: &'static str| move |err: crate::fieldmap::FieldMapError| lib_err(what, err);
    let spec = edge::spec(true);
    let cells = edge::first_defects(&spec).map_err(e("M3 first defects"))?;
    let obs = edge::observed(&cells);
    let iv = obs
        .wilson(Z_95)
        .ok_or_else(|| ReportError("M3 run has no trials".to_owned()))?;
    let est = obs
        .estimate()
        .ok_or_else(|| ReportError("M3 run has no trials".to_owned()))?;
    let want = edge::predicted(&spec, edge::EXPONENT).map_err(e("M3 prediction"))?;
    // The 95 % interval holds `want` exactly when `|est - want|` is at most
    // the distance from the estimate to the interval end on `want`'s side.
    let reach = if want >= est {
        iv.upper - est
    } else {
        est - iv.lower
    };
    out.push(Check {
        id: "m3.edge_fraction",
        milestone: "M3",
        clause: "the share of first defects in the recessed (enhanced-field) region equals sum w_i over the region / sum w_i, w_i = (E_i / E_ref)^n from the map's own cell fields, inside the 95 % Wilson interval of the share (tolerance: estimate to the interval end on the prediction's side). The rate law is an assumed power-law stub, so this tests the map-to-integrator chain, not a physics model",
        observed: est,
        reference: want,
        tolerance: reach,
        rule: Rule::Within,
        provenance: M3_KEY,
    });
    let mut accepted = 0_usize;
    for off in edge::WRONG_EXPONENT_OFFSETS {
        let w = edge::predicted(&spec, edge::EXPONENT + off).map_err(e("M3 wrong exponent"))?;
        accepted += usize::from(iv.lower <= w && w <= iv.upper);
    }
    out.push(Check {
        id: "m3.wrong_exponents_rejected",
        milestone: "M3",
        clause: "the same interval rejects the predictions of exponents n - 3 and n + 3 (exponents whose prediction it accepts)",
        observed: count(accepted),
        reference: 0.0,
        tolerance: 0.0,
        rule: Rule::AtMost,
        provenance: M3_KEY,
    });
    let flat = edge::predicted(&edge::spec(false), edge::EXPONENT).map_err(e("M3 flat map"))?;
    out.push(Check {
        id: "m3.flat_map_half",
        milestone: "M3",
        clause: "without the recess the predicted share of the half-lattice region is exactly 1/2",
        observed: flat,
        reference: 0.5,
        tolerance: edge::FLAT_TOL,
        rule: Rule::Within,
        provenance: M3_KEY,
    });
    Ok(())
}

/// M3: the coaxial cylindrical shell stack against Gauss's law and the
/// closed form (`fields` module documentation, "Coaxial cylindrical model";
/// `docs/design/m8-stacks.md`, section 14). Calls
/// [`stack::coaxial_electrostatics_result`]. Not behind `fieldmap`: the
/// solve is closed-form and needs no field map. Every input is `assumed` and
/// each reference is computed in the check.
fn m3_coaxial(out: &mut Vec<Check>) -> Result<(), ReportError> {
    let e = stack::coaxial_electrostatics_result()
        .map_err(|e| lib_err("M3 coaxial electrostatics", e.0))?;
    out.push(Check {
        id: "m3.coaxial_displacement_continuous",
        milestone: "M3",
        clause: "in a charge-free coaxial stack r eps_j E_j(r) is the same on both sides of every shell boundary (Gauss's law, a textbook result; five shells of four permittivity jumps around 10 nm at 2.3 V, assumed inputs): largest relative jump over the four boundaries",
        observed: e.displacement_jump,
        reference: 0.0,
        tolerance: stack::COAXIAL_REL_TOL,
        rule: Rule::AtMost,
        provenance: COAXIAL_KEY,
    });
    out.push(Check {
        id: "m3.coaxial_voltage_conserved",
        milestone: "M3",
        clause: "the shell drops of the coaxial solve sum to the applied voltage (assumed inputs; tolerance: floating-point rounding)",
        observed: e.voltage_sum,
        reference: stack::COAXIAL_VOLTAGE,
        tolerance: stack::COAXIAL_VOLTAGE_TOL,
        rule: Rule::Within,
        provenance: COAXIAL_KEY,
    });
    out.push(Check {
        id: "m3.coaxial_capacitance_closed_form",
        milestone: "M3",
        clause: "C/L equals 2 pi eps0 / sum_i ln(r_{i+1} / r_i) / eps_i with the logarithms taken of the radii (cylindrical capacitors in series, derived in the fields module; assumed inputs): relative error",
        observed: e.capacitance_error,
        reference: 0.0,
        tolerance: stack::COAXIAL_REL_TOL,
        rule: Rule::AtMost,
        provenance: COAXIAL_KEY,
    });
    out.push(Check {
        id: "m3.coaxial_planar_limit",
        milestone: "M3",
        clause: "the capacitance per area (C/L) / (2 pi r_inner) approaches the planar C/A in proportion to d / r_inner, d the total thickness (the planar limit of the coaxial stack; assumed inputs): largest relative error per unit d / r_inner over r_inner / d = 10, 1e2, 1e3, 1e4 and 1e5",
        observed: e.planar_error_per_order,
        reference: 0.0,
        tolerance: stack::COAXIAL_FIRST_ORDER_FACTOR,
        rule: Rule::AtMost,
        provenance: COAXIAL_KEY,
    });
    Ok(())
}

fn sigma(x: f64) -> f64 {
    1.0 / (1.0 + (-x).exp())
}

/// M4: the quantum point contact of the post-breakdown spot
/// (`docs/design/m4-conduction.md` section 3.1). Calls
/// [`QuantumPointContact::current`]. The rest of M4 (the pre-breakdown
/// mechanisms, the stack I-V) is asserted by its tests only.
fn m4(out: &mut Vec<Check>) -> Result<(), ReportError> {
    let q = ELEMENTARY_CHARGE.value();
    let g0 = 2.0 * q * q / (2.0 * PI * HBAR.value());
    out.push(Check {
        id: "m4.conductance_quantum",
        milestone: "M4",
        clause: "CONDUCTANCE_QUANTUM equals 2 q^2 / h computed independently (ratio)",
        observed: CONDUCTANCE_QUANTUM.value() / g0,
        reference: 1.0,
        tolerance: CONDUCTANCE_QUANTUM_REL_TOL,
        rule: Rule::Within,
        provenance: M4_G0_KEY,
    });
    let alpha = ZERO_BIAS_ALPHA_PER_EV / q;
    let v = 2.0 * ZERO_BIAS_U / ZERO_BIAS_ALPHA_PER_EV;
    let mut dev: f64 = 0.0;
    for n in ZERO_BIAS_MODES {
        for x in ZERO_BIAS_X {
            let a = |val: f64, unit: &'static str| Parameter::assumed(val, unit);
            let c = QuantumPointContact::new(a(n, "1"), a(-x / alpha, "J"), a(alpha, "1/J"))
                .map_err(|e| lib_err("M4 contact", format!("{e:?}")))?;
            let i = c
                .current(v)
                .map_err(|e| lib_err("M4 contact current", format!("{e:?}")))?;
            dev = dev.max((i / v / (n * g0 * sigma(x)) - 1.0).abs());
        }
    }
    out.push(Check {
        id: "m4.qpc_zero_bias_conductance",
        milestone: "M4",
        clause: "I(V) / V of the Landauer contact at a window u = 1e-6 equals N G0 sigma(x) (largest relative deviation over the mode counts and barrier arguments). Mode count, barrier and curvature are assumed test inputs, and the model's published source is unchecked",
        observed: dev,
        reference: 0.0,
        tolerance: ZERO_BIAS_REL_TOL,
        rule: Rule::AtMost,
        provenance: M4_MODES_KEY,
    });
    Ok(())
}

/// M5: the published trends of the spot growth. Calls
/// [`trend::conductivity_violations`], [`trend::temperature_violations`] and
/// [`trend::voltage_violations`]. Every row is direction (or equality) only:
/// the sources give no number.
fn m5(out: &mut Vec<Check>) -> Result<(), ReportError> {
    let te = |what: &'static str| move |err: trend::TrendError| lib_err(what, format!("{err:?}"));
    out.push(Check {
        id: "m5.film_conductivity_trend",
        milestone: "M5",
        clause: "direction and equality only (Palumbo et al. 2014, Fig. 4): films of equal conductivity (Al2O3, Si3N4) grow equally bit for bit, and growth is faster the lower the conductivity (HfO2 > SiO2 > Al2O3) (voltage and current points that violate it)",
        observed: count(trend::conductivity_violations().map_err(te("M5 conductivity trend"))?),
        reference: 0.0,
        tolerance: 0.0,
        rule: Rule::AtMost,
        provenance: M5_KAPPA_KEY,
    });
    out.push(Check {
        id: "m5.growth_rises_with_temperature",
        milestone: "M5",
        clause: "direction only (Palumbo et al. 2014, Eqs. (3) to (6)): the growth rate rises with the spot temperature on every activation-energy and voltage line (lines that do not)",
        observed: count(trend::temperature_violations().map_err(te("M5 temperature trend"))?),
        reference: 0.0,
        tolerance: 0.0,
        rule: Rule::AtMost,
        provenance: M5_RISE_KEY,
    });
    out.push(Check {
        id: "m5.growth_rises_with_voltage",
        milestone: "M5",
        clause: "direction only (Palumbo et al. 2014, Eqs. (3) to (6)): the growth rate rises with the spot voltage on every activation-energy and temperature line (lines that do not)",
        observed: count(trend::voltage_violations().map_err(te("M5 voltage trend"))?),
        reference: 0.0,
        tolerance: 0.0,
        rule: Rule::AtMost,
        provenance: M5_RISE_KEY,
    });
    Ok(())
}

/// M8: the gate stacks. Calls [`stack::bilayer_result`],
/// [`stack::interlayer_result`], `stack::floating_plate_divider_error` and,
/// on coaxial cylindrical shells, [`stack::coaxial_median_result`] and
/// [`stack::coaxial_current_result`]. With `parallel` enabled it also calls
/// [`stack::determinism_differences`] and [`stack::coaxial_determinism_differences`].
/// Every input and reference is `assumed` (illustrative test inputs; the
/// references are computed from derivations, not from data), and the
/// clause (c) rows and the small-radius coaxial rows are direction only.
fn m8(out: &mut Vec<Check>) -> Result<(), ReportError> {
    let se = |what: &'static str| move |e: stack::StackCheckError| lib_err(what, e.0);
    let b = stack::bilayer_result().map_err(se("M8 bilayer"))?;
    out.push(Check {
        id: "m8.stack_survival_product_rule",
        milestone: "M8",
        clause: "the survival of a two-layer stack is the product of the layer survivals (weakest link, docs/design/m8-stacks.md section 3; a textbook result, inputs and the stub rate law assumed): largest |z| over seven quantiles, in standard errors",
        observed: b.max_z,
        reference: 0.0,
        tolerance: stack::Z_MAX,
        rule: Rule::AtMost,
        provenance: M8_STACK_KEY,
    });
    out.push(Check {
        id: "m8.stack_weibull_curvature",
        milestone: "M8",
        clause: "the Weibull plot of the two-layer stack is curved as the product rule says (assumed inputs): the slope rise from the 2-20 % to the 80-98 % failures, measured and predicted, exceeds its floor (floor minus the smaller rise)",
        observed: stack::CURVATURE_MIN - b.slope_rise.min(b.predicted_slope_rise),
        reference: 0.0,
        tolerance: 0.0,
        rule: Rule::AtMost,
        provenance: M8_STACK_KEY,
    });
    out.push(Check {
        id: "m8.stack_weibull_slope",
        milestone: "M8",
        clause: "the measured Weibull plot slopes of the two-layer stack agree with the product-rule prediction (assumed inputs): larger of the low-range and high-range differences",
        observed: b.slope_gap,
        reference: 0.0,
        tolerance: stack::SLOPE_TOL,
        rule: Rule::AtMost,
        provenance: M8_STACK_KEY,
    });
    let i = stack::interlayer_result().map_err(se("M8 interlayer"))?;
    out.push(Check {
        id: "m8.interlayer_monotone",
        milestone: "M8",
        clause: "direction only (clause (c), docs/design/m8-stacks.md section 6; assumed inputs, no published number): a sample that breaks down in the thin layer stays there as its permittivity falls (samples that leave it, exact)",
        observed: count(i.monotone_violations),
        reference: 0.0,
        tolerance: 0.0,
        rule: Rule::AtMost,
        provenance: M8_STACK_KEY,
    });
    out.push(Check {
        id: "m8.interlayer_fraction_rises",
        milestone: "M8",
        clause: "direction only (clause (c), docs/design/m8-stacks.md section 6; assumed inputs, no published number): the thin-layer share of breakdowns rises as its permittivity falls, the ends of the sweep differing by more than a floor in standard errors (floor minus the rise)",
        observed: stack::RISE_Z_MIN - i.rise_z,
        reference: 0.0,
        tolerance: 0.0,
        rule: Rule::AtMost,
        provenance: M8_STACK_KEY,
    });
    #[cfg(feature = "fieldmap")]
    out.push(Check {
        id: "m8.floating_plate_divider",
        milestone: "M8",
        clause: "a neutral floating plate in a four-layer stack sits at the series capacitor divider V c_top / (c_top + c_bot) (docs/design/m3-fields.md; assumed inputs, the reference is computed in the check): relative difference",
        observed: stack::floating_plate_divider_error().map_err(se("M8 floating plate"))?,
        reference: 0.0,
        tolerance: stack::DIVIDER_TOL,
        rule: Rule::AtMost,
        provenance: M8_DIVIDER_KEY,
    });
    #[cfg(feature = "parallel")]
    out.push(Check {
        id: "m8.stack_thread_determinism",
        milestone: "M8",
        clause: "the stack samples (sample index, t_BD, first failing layer, and each layer's t_BD and defect count) have the same bits on 1, 2 and 8 threads (assumed inputs; samples that differ, exact)",
        observed: count(stack::determinism_differences().map_err(se("M8 determinism"))?),
        reference: 0.0,
        tolerance: 0.0,
        rule: Rule::Within,
        provenance: M8_STACK_KEY,
    });
    // Coaxial cylindrical shells: the radial per-layer Monte Carlo path
    // (docs/design/m8-stacks.md, section 14) against the planar stack.
    let m = stack::coaxial_median_result().map_err(se("M8 coaxial median"))?;
    out.push(Check {
        id: "m8.coaxial_median_shorter_near",
        milestone: "M8",
        clause: "direction only (docs/design/m8-stacks.md section 14; assumed inputs, the stub law (E / 1 GV/m)^4): a 4 nm shell around an inner electrode of its own thickness breaks down sooner than the planar one, with the thickness, material, stress, reference area, seed and sample indices matched, since the field at the inner electrode is the higher (floor minus the relative drop of the median at r_inner = d)",
        observed: stack::COAXIAL_MEDIAN_DROP_MIN + m.near,
        reference: 0.0,
        tolerance: 0.0,
        rule: Rule::AtMost,
        provenance: COAXIAL_KEY,
    });
    out.push(Check {
        id: "m8.coaxial_median_planar_far",
        milestone: "M8",
        clause: "the coaxial median approaches the planar one as O(d / r_inner) (assumed inputs): relative difference of the medians at r_inner = 100 d",
        observed: m.far.abs(),
        reference: 0.0,
        tolerance: stack::COAXIAL_MEDIAN_REL_TOL,
        rule: Rule::AtMost,
        provenance: COAXIAL_KEY,
    });
    let c = stack::coaxial_current_result().map_err(se("M8 coaxial current"))?;
    out.push(Check {
        id: "m8.coaxial_current_rises_near",
        milestone: "M8",
        clause: "direction only (docs/design/m4-conduction.md section 18; assumed inputs): the direct-tunnelling current density at the injecting inner surface of a 4 nm shell at -1 V rises as the radius falls, since the inner boundary has the higher field and the thinner barrier (floor minus the relative rise at r_inner = L)",
        observed: stack::COAXIAL_CURRENT_RISE_MIN - c.near,
        reference: 0.0,
        tolerance: 0.0,
        rule: Rule::AtMost,
        provenance: COAXIAL_KEY,
    });
    out.push(Check {
        id: "m8.coaxial_current_planar_far",
        milestone: "M8",
        clause: "the radial current density at the injecting inner surface approaches the planar one as O(L / r_inner) (assumed inputs): relative difference at r_inner = 320 L",
        observed: c.far.abs(),
        reference: 0.0,
        tolerance: stack::COAXIAL_CURRENT_REL_TOL,
        rule: Rule::AtMost,
        provenance: COAXIAL_KEY,
    });
    #[cfg(feature = "parallel")]
    out.push(Check {
        id: "m8.coaxial_thread_determinism",
        milestone: "M8",
        clause: "the radial samples (sample index, t_BD, first failing layer, and each layer's t_BD and defect count) of the coaxial per-layer path around r_inner = d have the same bits on 1, 2 and 8 threads (assumed inputs; samples that differ, exact)",
        observed: count(
            stack::coaxial_determinism_differences().map_err(se("M8 coaxial determinism"))?,
        ),
        reference: 0.0,
        tolerance: 0.0,
        rule: Rule::Within,
        provenance: COAXIAL_KEY,
    });
    Ok(())
}

/// M9: the unipolar pulsed stress. Calls [`pulsed::duty_factor_worst`],
/// [`pulsed::code_ratio_error`], [`pulsed::eq20_slope_vs_fig19`] and
/// [`pulsed::eq20_slope_vs_stated`]. The Monte Carlo slope test of the
/// frequency term (8 runs of 400 samples) is not part of the CI report.
fn m9(out: &mut Vec<Check>) -> Result<(), ReportError> {
    let pe = |what: &'static str| move |err: pulsed::PulsedError| lib_err(what, err);
    out.push(Check {
        id: "m9.duty_cycle_factor",
        milestone: "M9",
        clause: "the duty-cycle factor t_BD = t_DC / D, the first factor of McPherson 2023, Eq. (20): the worst over duties 0.1 to 0.9 of (|D mean(t_pulsed) - mean(t_DC)| - D (1 - D) P) / SE, in standard errors of the difference; stress values and sample count assumed",
        observed: pulsed::duty_factor_worst().map_err(pe("M9 duty-cycle factor"))?,
        reference: 0.0,
        tolerance: pulsed::Z,
        rule: Rule::AtMost,
        provenance: M9_DUTY_KEY,
    });
    out.push(Check {
        id: "m9.frequency_code_ratio",
        milestone: "M9",
        clause: "the lifetime ratio t(f) / t(f0) the code gives for the frequency term equals McPherson 2023, Eq. (20)'s exponential, coded independently (worst relative difference over 6 to 12 MV/cm and 1 kHz to 1 GHz); an implementation check, the exponent n = 0.01 is chosen in McPherson 2023 to match Arabi et al. 2022 [read] (28 nm FDSOI NMOS f^0.3)",
        observed: pulsed::code_ratio_error().map_err(pe("M9 code ratio"))?,
        reference: 0.0,
        tolerance: pulsed::CODE_RATIO_TOL,
        rule: Rule::AtMost,
        provenance: M9_FREQ_KEY,
    });
    out.push(Check {
        id: "m9.eq20_slope_vs_fig19",
        milestone: "M9",
        clause: "Eq. (20)'s log-log slope from 1 kHz to 1 GHz is within 0.01 of McPherson 2023, Fig. 19's m = 0.14, 0.19, 0.24, 0.29 at 6, 8, 10, 12 MV/cm (worst difference); the Fig. 19 values are read from a figure [read]",
        observed: pulsed::eq20_slope_vs_fig19(),
        reference: 0.0,
        tolerance: pulsed::FIG19_TOL,
        rule: Rule::AtMost,
        provenance: M9_FREQ_KEY,
    });
    out.push(Check {
        id: "m9.eq20_slope_vs_stated",
        milestone: "M9",
        clause: "Eq. (20)'s slopes computed from the formula agree with the hand-computed values 0.148, 0.197, 0.247, 0.296 (worst difference); the stated values are derived, not read from the paper",
        observed: pulsed::eq20_slope_vs_stated(),
        reference: 0.0,
        tolerance: pulsed::EQ20_TOL,
        rule: Rule::AtMost,
        provenance: M9_FREQ_KEY,
    });
    Ok(())
}

/// M11: coverage of the Weibull confidence bounds
/// (`docs/reports/m11-coverage.md`). Calls [`run_cell`] on the complete-sample
/// cells at the largest sample size with [`M11_CI_REPLICATES`] replicates; the
/// full study (42 cells x 1000 replicates, about 45 s of CPU) is not run.
fn m11(out: &mut Vec<Check>) {
    let results: Vec<_> = cells()
        .iter()
        .filter(|c| matches!(c.scheme, Scheme::Complete) && c.n == 100)
        .map(|c| run_cell(c, M11_CI_REPLICATES))
        .collect();
    let nominal = crate::stats::weibull::CONFIDENCE_LEVEL;
    out.push(Check {
        id: "m11.complete_sample_coverage",
        milestone: "M11",
        clause: "the 95 % bounds of complete samples at n = 100 cover the true beta and eta within the pass band plus 2 Monte Carlo standard errors of the reduced run (largest coverage deviation); the reduced run is a regression check on the pipeline, and the 8 failing cells of the full study stay in docs/reports/m11-coverage.md",
        observed: results
            .iter()
            .flat_map(|r| [r.coverage_beta(), r.coverage_eta()])
            .map(|c| (c - nominal).abs())
            .fold(0.0, f64::max),
        reference: 0.0,
        tolerance: (PASS_HIGH - nominal)
            + M11_CI_SIGMAS * nominal_standard_error(M11_CI_REPLICATES),
        rule: Rule::AtMost,
        provenance: M11_KEY,
    });
    out.push(Check {
        id: "m11.no_fit_errors",
        milestone: "M11",
        clause: "no replicate of the reduced complete-sample run fails to fit, so no replicate is counted as not covering (fit errors)",
        observed: count(results.iter().map(|r| r.fit_errors() as usize).sum()),
        reference: 0.0,
        tolerance: 0.0,
        rule: Rule::AtMost,
        provenance: M11_KEY,
    });
}

/// M7: the radial DBM at `eta = 1` against the fractal dimension of 2-D DLA.
/// Calls [`dbm_validation::run_radial`] on [`RADIAL_CI`].
fn m7(out: &mut Vec<Check>) -> Result<(), ReportError> {
    let r = dbm_validation::run_radial(&RADIAL_CI).map_err(|e| lib_err("M7 radial case", e))?;
    let e = &r.estimate;
    let (_, bound) = r.criterion();
    out.push(Check {
        id: "m7.radial_dimension",
        milestone: "M7",
        clause: "the radial DBM at eta = 1 gives the fractal dimension of 2-D DLA (Somfai et al. 2003) within 2 sqrt(SE^2 + sigma^2); the reduced case is a regression check on the pipeline, not evidence of agreement (the full case in docs/reports/m7-dbm-statistics.md does not meet this criterion)",
        observed: e.dimension,
        reference: D_DLA,
        tolerance: bound,
        rule: Rule::Within,
        provenance: M7_DLA_KEY,
    });
    out.push(Check {
        id: "m7.radial_standard_error",
        milestone: "M7",
        clause: "the standard error of D of the reduced radial case stays below its ceiling, so the criterion above cannot pass vacuously",
        observed: e.dimension_standard_error,
        reference: 0.0,
        tolerance: RADIAL_CI_MAX_SE,
        rule: Rule::AtMost,
        provenance: M7_INPUTS_KEY,
    });
    out.push(Check {
        id: "m7.rim_not_touched",
        milestone: "M7",
        clause: "every run of the reduced radial case reaches its largest mass without touching the grounded rim (runs reduced, against runs started)",
        observed: count(e.runs()),
        #[allow(clippy::cast_precision_loss)]
        reference: RADIAL_CI.runs as f64,
        tolerance: 0.0,
        rule: Rule::Within,
        provenance: M7_INPUTS_KEY,
    });
    Ok(())
}

/// M10: the binned event selection and the exponential first-passage
/// statistics of the time integrator. Calls
/// [`integ::FirstEvents::run`], [`integ::binned_vs_per_cell_ks`] and
/// [`integ::one_layer_exponential_z`]. Each observed value is the test
/// statistic the milestone's tests assert, the reference is 0 and the
/// tolerance is the critical value the tests use at `alpha` = 0.001. The
/// inputs are assumed round numbers; the references are textbook
/// distributions, not data.
fn m10(out: &mut Vec<Check>) -> Result<(), ReportError> {
    let first = integ::FirstEvents::run().map_err(|e| lib_err("M10 first events", e))?;
    out.push(Check {
        id: "m10.binned_first_event_mean_time",
        milestone: "M10",
        clause: "the mean first-event time of the binned selection equals 1 / sum r (|z| of the sample mean, 20000 samples; Exp(sum r) has a standard deviation equal to its mean), two-sided at alpha = 0.001",
        observed: first.mean_time_z().abs(),
        reference: 0.0,
        tolerance: integ::Z_CRITICAL,
        rule: Rule::AtMost,
        provenance: M10_BINNED_KEY,
    });
    out.push(Check {
        id: "m10.binned_first_event_cells",
        milestone: "M10",
        clause: "the cell that fires first under the binned selection has probability r_i / sum r (chi-square of the cell counts, 7 degrees of freedom, 20000 samples), alpha = 0.001",
        observed: first.chi_square(),
        reference: 0.0,
        tolerance: integ::CHI_SQUARE_7_CRITICAL,
        rule: Rule::AtMost,
        provenance: M10_BINNED_KEY,
    });
    out.push(Check {
        id: "m10.binned_vs_per_cell_ks",
        milestone: "M10",
        clause: "t_BD and Q_BD of the binned selection follow the per-cell-hazard distribution (larger of the two two-sample Kolmogorov-Smirnov statistics, 6 x 6 x 4 cells, 3000 samples on each path, disjoint seeds), alpha = 0.001",
        observed: integ::binned_vs_per_cell_ks().map_err(|e| lib_err("M10 KS case", e))?,
        reference: 0.0,
        tolerance: integ::ks_critical(integ::KS_SAMPLES),
        rule: Rule::AtMost,
        provenance: M10_BINNED_KEY,
    });
    out.push(Check {
        id: "m10.one_layer_exponential",
        milestone: "M10",
        clause: "with one layer of constant-rate cells the first defect breaks down, so t_BD is exponential with mean 1 / (K lambda) (|z| of the sample mean, 8 x 8 x 1 cells, 4000 samples)",
        observed: integ::one_layer_exponential_z()
            .map_err(|e| lib_err("M10 one-layer case", e))?
            .abs(),
        reference: 0.0,
        tolerance: integ::ONE_LAYER_Z_CRITICAL,
        rule: Rule::AtMost,
        provenance: M10_ONE_LAYER_KEY,
    });
    Ok(())
}

/// Runs every check of the registry at `budget`, in milestone order.
///
/// # Errors
///
/// [`ReportError`] if a library call fails. A check that does not hold is a
/// [`Verdict::Fail`], not an error.
pub fn checks(budget: Budget) -> Result<Vec<Check>, ReportError> {
    let Budget::Ci = budget;
    let mut out = Vec::new();
    m1(&mut out)?;
    m2(&mut out);
    m2_rating(&mut out)?;
    #[cfg(feature = "fieldmap")]
    m3(&mut out)?;
    m3_coaxial(&mut out)?;
    m4(&mut out)?;
    m5(&mut out)?;
    m7(&mut out)?;
    m8(&mut out)?;
    m9(&mut out)?;
    m10(&mut out)?;
    m11(&mut out);
    Ok(out)
}

/// The milestones with no row in the report yet. Each adds its rows when it
/// next changes.
pub const NOT_COVERED: [&str; 0] = [];

/// What a provenance row says about its own standing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Standing {
    /// The row cites a source and carries no `[unchecked]` mark.
    Cited,
    /// The row's source is `assumed: ...`.
    Assumed,
    /// The row carries the `[unchecked]` citation mark.
    Unchecked,
    /// No row, or more than one row, starts with the key.
    Unresolved,
}

impl Standing {
    /// The word printed in the report.
    #[must_use]
    pub const fn text(self) -> &'static str {
        match self {
            Self::Cited => "cited",
            Self::Assumed => "assumed",
            Self::Unchecked => "unchecked",
            Self::Unresolved => "unresolved",
        }
    }
}

/// Looks `key` up in the provenance table `md`: the one row whose `Name` cell
/// starts with `key`. [`Standing::Unresolved`] if none or several do. The row
/// is split by [`table_cells`], so a pipe inside the `Name` cell does not move
/// the `Source` cell.
#[must_use]
pub fn standing(md: &str, key: &str) -> Standing {
    let mut found = None;
    for line in md.lines() {
        let cells = table_cells(line);
        if cells.len() < 5 || !cells[0].starts_with(key) {
            continue;
        }
        if found.replace((cells[4].clone(), line)).is_some() {
            return Standing::Unresolved;
        }
    }
    match found {
        None => Standing::Unresolved,
        Some((source, _)) if source.starts_with("assumed") => Standing::Assumed,
        Some((_, line)) if line.contains("[unchecked]") => Standing::Unchecked,
        Some(_) => Standing::Cited,
    }
}

/// Text for one Markdown table cell: a literal `|` is written `\|`, so it
/// does not open a new cell (GFM table cells, escaped pipe).
fn md_cell(text: &str) -> String {
    text.replace('|', "\\|")
}

fn num(x: f64) -> String {
    format!("{x:.6e}")
}

/// The report as Markdown: a summary line, one table row per check, and the
/// list of milestones not covered. `provenance_md` is the text of
/// `docs/data-provenance.md` ([`PROVENANCE`]).
#[must_use]
pub fn render_markdown(checks: &[Check], budget: Budget, provenance_md: &str) -> String {
    let failed = checks
        .iter()
        .filter(|c| c.verdict() == Verdict::Fail)
        .count();
    let mut s = String::from("# frenkel validation report\n\n");
    writeln!(
        s,
        "Budget `{}`. {} checks, {} failed. Every tolerance is the constant the \
         corresponding test asserts against.\n",
        budget.name(),
        checks.len(),
        failed
    )
    .unwrap();
    s.push_str(
        "| id | milestone | clause | observed | reference | tolerance | rule | verdict | provenance (standing) |\n\
         |---|---|---|---|---|---|---|---|---|\n",
    );
    for c in checks {
        writeln!(
            s,
            "| `{}` | {} | {} | {} | {} | {} | {} | {} | {} ({}) |",
            md_cell(c.id),
            c.milestone,
            md_cell(c.clause),
            num(c.observed),
            num(c.reference),
            num(c.tolerance),
            md_cell(c.rule.text()),
            c.verdict().text(),
            md_cell(c.provenance),
            standing(provenance_md, c.provenance).text()
        )
        .unwrap();
    }
    writeln!(
        s,
        "\nA PASS on a row whose standing is `assumed` or `unchecked` is a pass of the \
         check, not of its reference. Not covered yet: {}.",
        if NOT_COVERED.is_empty() {
            "none".to_owned()
        } else {
            NOT_COVERED.join(", ")
        }
    )
    .unwrap();
    s
}

fn json_str(s: &str) -> String {
    let mut out = String::from("\"");
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            c if (c as u32) < 0x20 => write!(out, "\\u{:04x}", c as u32).unwrap(),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn json_num(x: f64) -> String {
    if x.is_finite() {
        format!("{x:?}")
    } else {
        "null".to_owned()
    }
}

/// The report as JSON: `{"budget", "passed", "failed", "not_covered",
/// "checks": [...]}` with the fields of [`Check`], the verdict and the
/// provenance standing per check. Numbers use the shortest text that reads
/// back to the same `f64`.
#[must_use]
pub fn render_json(checks: &[Check], budget: Budget, provenance_md: &str) -> String {
    let failed = checks
        .iter()
        .filter(|c| c.verdict() == Verdict::Fail)
        .count();
    let mut s = String::new();
    writeln!(s, "{{").unwrap();
    writeln!(s, "  \"budget\": {},", json_str(budget.name())).unwrap();
    writeln!(s, "  \"passed\": {},", checks.len() - failed).unwrap();
    writeln!(s, "  \"failed\": {failed},").unwrap();
    let nc: Vec<String> = NOT_COVERED.iter().map(|m| json_str(m)).collect();
    writeln!(s, "  \"not_covered\": [{}],", nc.join(", ")).unwrap();
    writeln!(s, "  \"checks\": [").unwrap();
    for (i, c) in checks.iter().enumerate() {
        let sep = if i + 1 == checks.len() { "" } else { "," };
        writeln!(
            s,
            "    {{\"id\": {}, \"milestone\": {}, \"clause\": {}, \"observed\": {}, \
             \"reference\": {}, \"tolerance\": {}, \"rule\": {}, \"verdict\": {}, \
             \"provenance\": {}, \"standing\": {}}}{sep}",
            json_str(c.id),
            json_str(c.milestone),
            json_str(c.clause),
            json_num(c.observed),
            json_num(c.reference),
            json_num(c.tolerance),
            json_str(c.rule.text()),
            json_str(c.verdict().text()),
            json_str(c.provenance),
            json_str(standing(provenance_md, c.provenance).text())
        )
        .unwrap();
    }
    writeln!(s, "  ]\n}}").unwrap();
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check(rule: Rule, observed: f64, reference: f64, tolerance: f64) -> Check {
        Check {
            id: "t",
            milestone: "M0",
            clause: "c",
            observed,
            reference,
            tolerance,
            rule,
            provenance: "k",
        }
    }

    #[test]
    fn rules_decide_the_verdict() {
        assert_eq!(check(Rule::Within, 1.5, 1.0, 0.5).verdict(), Verdict::Pass);
        assert_eq!(check(Rule::Within, 0.4, 1.0, 0.5).verdict(), Verdict::Fail);
        assert_eq!(check(Rule::AtMost, -9.0, 0.0, 0.0).verdict(), Verdict::Pass);
        assert_eq!(check(Rule::AtMost, 0.1, 0.0, 0.0).verdict(), Verdict::Fail);
    }

    #[test]
    fn a_non_finite_number_fails() {
        for bad in [f64::NAN, f64::INFINITY] {
            assert_eq!(check(Rule::AtMost, bad, 0.0, 1.0).verdict(), Verdict::Fail);
            assert_eq!(check(Rule::AtMost, 0.0, 0.0, bad).verdict(), Verdict::Fail);
        }
    }

    #[test]
    fn stack_thread_determinism_rows_require_parallel_execution() {
        let mut checks = Vec::new();
        m8(&mut checks).unwrap();
        let expected = cfg!(feature = "parallel").then_some(Verdict::Pass);
        for id in [
            "m8.stack_thread_determinism",
            "m8.coaxial_thread_determinism",
        ] {
            let verdict = checks
                .iter()
                .find(|check| check.id == id)
                .map(Check::verdict);
            assert_eq!(verdict, expected, "{id}");
        }
    }

    const MD: &str = "| Name | V | U | W | Source | Unc | Notes |\n\
        |---|---|---|---|---|---|---|\n\
        | `a` one | 1 | 1 | f | doi:1 | 0 | [read] |\n\
        | `b` two | 1 | 1 | f | assumed: x | 0 | |\n\
        | `c` three | 1 | 1 | f | doi:2 | 0 | [unchecked] |\n\
        | `d` four | 1 | 1 | f | doi:3 | 0 | |\n\
        | `d` five | 1 | 1 | f | doi:3 | 0 | |\n\
        | `e` \\|z\\| < 4 | 1 | 1 | f | assumed: x | 0 | |\n\
        | `f` `a|b` | 1 | 1 | f | doi:4 | 0 | [unchecked] |\n";

    #[test]
    fn standing_reads_the_row() {
        assert_eq!(standing(MD, "`a`"), Standing::Cited);
        assert_eq!(standing(MD, "`b`"), Standing::Assumed);
        assert_eq!(standing(MD, "`c`"), Standing::Unchecked);
        assert_eq!(standing(MD, "`d`"), Standing::Unresolved);
        assert_eq!(standing(MD, "`zz`"), Standing::Unresolved);
        assert_eq!(standing(MD, "`e`"), Standing::Assumed);
        assert_eq!(standing(MD, "`f`"), Standing::Unchecked);
    }

    #[test]
    fn standing_reads_rows_whose_name_holds_a_pipe() {
        for key in [M10_BINNED_KEY, M10_ONE_LAYER_KEY, M8_STACK_KEY] {
            assert_eq!(standing(PROVENANCE, key), Standing::Assumed, "{key}");
        }
    }

    #[test]
    fn json_text_is_escaped_and_non_finite_is_null() {
        assert_eq!(json_str("a\"b\\c\n"), "\"a\\\"b\\\\c\\n\"");
        assert_eq!(json_num(f64::NAN), "null");
        assert_eq!(json_num(1e-5), "1e-5");
    }

    #[test]
    fn renderers_name_standing_and_gaps() {
        let c = [Check {
            provenance: "`b`",
            ..check(Rule::AtMost, 0.0, 0.0, 0.0)
        }];
        let md = render_markdown(&c, Budget::Ci, MD);
        assert!(md.contains("| PASS | `b` (assumed) |"), "{md}");
        assert!(md.contains("Not covered yet: none."));
        assert!(!md.contains("M11,") && !md.contains("M11\n"));
        let js = render_json(&c, Budget::Ci, MD);
        assert!(js.contains("\"standing\": \"assumed\""), "{js}");
    }
}

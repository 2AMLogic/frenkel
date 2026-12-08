//! Batch Monte Carlo 3-D percolation, 3-D Laplace DBM, and Weibull MLE lab
//! (`MODE 02 // WEIBULL & TDDB LAB`).
//!
//! Calls [`frenkel::fields`], [`frenkel::kinetics::thermochemical_e`],
//! [`frenkel::percolation`] (`DefectOrder`, `WeightedOrder`, `Detector`),
//! [`frenkel::dbm`], [`frenkel::stats::weibull`], and the post-breakdown
//! electro-thermal model in [`crate::dielectrics`].

use frenkel::dbm::{self, Conductor as DbmConductor, DbmSpec, StopReason, StopSet};
use frenkel::kinetics::{Drive, GenerationRate};
use frenkel::lattice::{Lattice, NeighbourRule};
use frenkel::numerics::stencil::{Grid, Settings};
use frenkel::parameter::Parameter;
use frenkel::percolation::{DefectOrder, Detector, WeightedOrder};
use frenkel::rng::{open_unit_uniform, stream};
use frenkel::stats::weibull::{fit, weibull_plot};
use serde::{Deserialize, Serialize};

use crate::dielectrics::{
    build_thermochemical_law, evaluate_filament_zap, evaluate_stack, stack_layers, DielectricId,
    FilamentZapSummary,
};

/// Input parameters for [`run_weibull_lab`].
#[derive(Debug, Clone, Deserialize)]
pub struct WeibullLabRequest {
    /// Deterministic seed (32-bit or 64-bit integer; optional hex string via `seed_hex`).
    #[serde(default = "default_seed")]
    pub seed: u64,
    /// Optional hex seed string (`"0x2A07"`), overriding `seed` when non-empty.
    #[serde(default)]
    pub seed_hex: Option<String>,
    /// Dielectric material (`"sio2"`, `"sion"`, `"al2o3"`, `"hfo2_sio2"`).
    #[serde(default = "default_dielectric")]
    pub dielectric: String,
    /// Physical oxide thickness `t_ox` in nm (`1.0 ..= 6.5`, quantized to `0.5 nm` cells).
    #[serde(default = "default_t_ox_nm")]
    pub t_ox_nm: f64,
    /// Lateral grid side `N_x = N_y` (`4 ..= 16`).
    #[serde(default = "default_lateral")]
    pub lateral_cells: u32,
    /// Constant stress gate voltage `V_stress` in V (`0.5 ..= 8.0`).
    #[serde(default = "default_voltage")]
    pub voltage_v: f64,
    /// Stress temperature `T` in K (`240.0 ..= 550.0`).
    #[serde(default = "default_temperature")]
    pub temperature_k: f64,
    /// Monte Carlo sample count `N` (`8 ..= 128`).
    #[serde(default = "default_samples")]
    pub samples: u32,
    /// Breakdown growth mode: `"percolation"` (uniform/layered 3-D percolation)
    /// or `"dbm"` (3-D Laplace field-enhanced dielectric breakdown model).
    #[serde(default = "default_mode")]
    pub mode: String,
    /// DBM Laplace field exponent `eta` (`0.0 ..= 4.0`, default `1.5`) when `mode == "dbm"`.
    #[serde(default = "default_dbm_eta")]
    pub dbm_eta: f64,
    /// Parasitic bitline/pad capacitance `C_par` in fF (`0.0 ..= 500.0`).
    #[serde(default = "default_c_par_ff")]
    pub c_par_ff: f64,
    /// Optional current compliance `I_c` in uA (`> 0` clamps steady post-BD current).
    #[serde(default = "default_i_comp_ua")]
    pub i_compliance_ua: f64,
}

const fn default_seed() -> u64 {
    0x2A07
}
fn default_dielectric() -> String {
    "sio2".to_owned()
}
const fn default_t_ox_nm() -> f64 {
    3.0
}
const fn default_lateral() -> u32 {
    8
}
const fn default_voltage() -> f64 {
    3.8
}
const fn default_temperature() -> f64 {
    375.0
}
const fn default_samples() -> u32 {
    48
}
fn default_mode() -> String {
    "percolation".to_owned()
}
const fn default_dbm_eta() -> f64 {
    1.5
}
const fn default_c_par_ff() -> f64 {
    30.0
}
const fn default_i_comp_ua() -> f64 {
    120.0
}

/// One Benard median-rank point on the Weibull plot `ln(-ln(1 - F))` vs `ln(t_BD)`.
#[derive(Debug, Clone, Copy, Serialize)]
pub struct WeibullPointView {
    /// Breakdown time `t_BD` (s, uncalibrated scale).
    pub t_bd_s: f64,
    /// Natural log `ln(t_BD)`.
    pub ln_t: f64,
    /// Empirical CDF `F = (i - 0.3) / (n + 0.4)`.
    pub f: f64,
    /// Weibull ordinate `ln(-ln(1 - F))`.
    pub weibit: f64,
    /// Defect count at breakdown for this sorted sample.
    pub defects: u32,
}

/// Result returned by [`run_weibull_lab`].
#[derive(Debug, Clone, Serialize)]
pub struct WeibullLabResponse {
    /// Hex seed used for the Monte Carlo batch.
    pub seed_hex: String,
    /// Dielectric ID (`sio2`, `sion`, `al2o3`, `hfo2_sio2`).
    pub dielectric_id: &'static str,
    /// Dielectric formula.
    pub formula: &'static str,
    /// Mode executed (`"percolation"` or `"dbm"`).
    pub mode: String,
    /// Quantized physical oxide thickness `t_ox` (nm).
    pub t_ox_nm: f64,
    /// Equivalent SiO2 oxide thickness `EOT` (nm).
    pub eot_nm: f64,
    /// Lattice dimensions `[nx, ny, nz]`.
    pub dims: [u32; 3],
    /// Applied stress voltage (V).
    pub voltage_v: f64,
    /// Applied temperature (K).
    pub temperature_k: f64,
    /// Average electric field (MV/cm).
    pub avg_field_mv_cm: f64,
    /// Peak layer electric field (MV/cm).
    pub peak_layer_field_mv_cm: f64,
    /// Pre-breakdown WKB tunneling leakage (`A/cm^2`).
    pub leakage_a_cm2: f64,
    /// Number of Monte Carlo samples simulated.
    pub samples: usize,
    /// Maximum-likelihood Weibull shape slope `beta_hat`.
    pub beta: f64,
    /// 95 % Wilks profile-likelihood bounds `[lower, upper]` on `beta`.
    pub beta_bounds: [f64; 2],
    /// Maximum-likelihood Weibull 63.2 % scale `eta_hat` (s).
    pub eta_s: f64,
    /// 95 % Wilks profile-likelihood bounds `[lower, upper]` on `eta` (s).
    pub eta_bounds_s: [f64; 2],
    /// Mean defects to breakdown across the ensemble.
    pub mean_defects: f64,
    /// Benard median-rank Weibull plot points in ascending `t_BD` order.
    pub points: Vec<WeibullPointView>,
    /// Post-breakdown filament spot outcome at `(V_stress, C_par, I_compliance)`.
    pub zap: FilamentZapSummary,
    /// Specimen 0 ordered 3-D defect coordinates `[x, y, z, order_frac]` up to breakdown.
    pub specimen_defects: Vec<[f64; 4]>,
    /// Specimen 0 shortest spanning BFS `breakdown_path` coordinates `[x, y, z]`.
    pub specimen_path: Vec<[u8; 3]>,
    /// Honest kinetics provenance flag (`false`: `lambda_ref` is `Source::Assumed`).
    pub time_calibrated: bool,
    /// Provenance explanation displayed in the lab UI.
    pub provenance_note: &'static str,
}

const PROVENANCE_NOTE: &str =
    "time_calibrated: false — rate prefactor lambda_ref carries Source::Assumed where published \
     TDDB papers omit uncalibrated raw t_BD tables; Weibull slope beta, thickness scaling, and \
     relative field/temperature acceleration are prefactor-invariant.";

const CELL_A0_M: f64 = 0.5e-9;
const LAB_LAMBDA_REF: f64 = 1.0;

/// Runs the Monte Carlo Weibull & 3-D Percolation/DBM lab and returns JSON.
pub fn run_weibull_lab_json(request_json: &str) -> Result<String, &'static str> {
    let req: WeibullLabRequest =
        serde_json::from_str(request_json).map_err(|_| "invalid lab request JSON")?;
    let resp = run_weibull_lab(&req)?;
    serde_json::to_string(&resp).map_err(|_| "failed to serialize lab response")
}

/// Typed Rust entry point for the Weibull & TDDB lab (used by WASM and unit tests).
pub fn run_weibull_lab(req: &WeibullLabRequest) -> Result<WeibullLabResponse, &'static str> {
    let seed = parse_seed(req.seed, req.seed_hex.as_deref());
    let dielectric = DielectricId::parse(&req.dielectric);
    let desc = dielectric.descriptor();

    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let nz = (req.t_ox_nm.clamp(1.0, 6.5) / 0.5).round() as u32;
    let nz = nz.clamp(2, 13);
    let t_ox_m = f64::from(nz) * CELL_A0_M;
    let t_ox_nm = t_ox_m * 1.0e9;

    let is_dbm = req.mode.trim().eq_ignore_ascii_case("dbm");
    let lateral = if is_dbm {
        req.lateral_cells.clamp(4, 10)
    } else {
        req.lateral_cells.clamp(4, 16)
    };
    let n_samples = if is_dbm {
        req.samples.clamp(8, 48)
    } else {
        req.samples.clamp(8, 128)
    };
    let voltage_v = req.voltage_v.clamp(0.4, 9.0);
    let temperature_k = req.temperature_k.clamp(240.0, 550.0);

    let eval = evaluate_stack(
        dielectric,
        t_ox_m,
        voltage_v,
        temperature_k,
        LAB_LAMBDA_REF,
        true,
    );

    let (sample_pairs, specimen_defects, specimen_path) = if is_dbm {
        run_dbm_ensemble(
            seed,
            dielectric,
            lateral,
            nz,
            voltage_v,
            temperature_k,
            req.dbm_eta.clamp(0.0, 4.0),
            n_samples,
        )?
    } else if eval.layer_rates_per_s.len() > 1 && nz >= 3 {
        run_weighted_bilayer_ensemble(seed, lateral, nz, &eval.layer_rates_per_s, n_samples)?
    } else {
        run_uniform_percolation_ensemble(
            seed,
            lateral,
            nz,
            eval.layer_rates_per_s[0].max(1.0e-30),
            n_samples,
        )?
    };

    let times: Vec<f64> = sample_pairs.iter().map(|&(t, _)| t).collect();
    #[allow(clippy::cast_precision_loss)]
    let mean_defects =
        sample_pairs.iter().map(|&(_, k)| f64::from(k)).sum::<f64>() / (sample_pairs.len() as f64);

    let wf = fit(&times, &[]).map_err(|_| "Weibull MLE fit failed")?;
    let plot = weibull_plot(&times, &[]).map_err(|_| "Weibull plot failed")?;

    let mut sorted_pairs = sample_pairs;
    sorted_pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let points: Vec<WeibullPointView> = plot
        .iter()
        .zip(&sorted_pairs)
        .filter_map(|(pt, &(_, defects))| {
            Some(WeibullPointView {
                t_bd_s: pt.x,
                ln_t: pt.ln_x,
                f: pt.f?,
                weibit: pt.ln_neg_ln_1mf?,
                defects,
            })
        })
        .collect();

    let ic_opt = (req.i_compliance_ua > 0.0).then_some(req.i_compliance_ua * 1.0e-6);
    let zap = evaluate_filament_zap(
        dielectric,
        t_ox_m,
        voltage_v,
        temperature_k,
        req.c_par_ff.max(0.0) * 1.0e-15,
        ic_opt,
    );

    Ok(WeibullLabResponse {
        seed_hex: format!("0x{:04X}", seed & 0xFFFF_FFFF),
        dielectric_id: desc.id,
        formula: desc.formula,
        mode: if is_dbm {
            "dbm".to_owned()
        } else {
            "percolation".to_owned()
        },
        t_ox_nm,
        eot_nm: eval.eot_nm,
        dims: [lateral, lateral, nz],
        voltage_v,
        temperature_k,
        avg_field_mv_cm: eval.avg_field_mv_cm,
        peak_layer_field_mv_cm: eval.peak_layer_field_mv_cm,
        leakage_a_cm2: eval.leakage_a_cm2,
        samples: wf.n,
        beta: wf.beta,
        beta_bounds: [
            sanitize_bound(wf.beta_bounds.lower),
            sanitize_bound(wf.beta_bounds.upper),
        ],
        eta_s: wf.eta,
        eta_bounds_s: [
            sanitize_bound(wf.eta_bounds.lower),
            sanitize_bound(wf.eta_bounds.upper),
        ],
        mean_defects,
        points,
        zap,
        specimen_defects,
        specimen_path,
        time_calibrated: false,
        provenance_note: PROVENANCE_NOTE,
    })
}

fn sanitize_bound(v: f64) -> f64 {
    if v.is_finite() {
        v
    } else {
        0.0
    }
}

fn parse_seed(seed: u64, seed_hex: Option<&str>) -> u64 {
    if let Some(s) = seed_hex {
        let t = s.trim();
        if !t.is_empty() {
            let clean = t
                .strip_prefix("0x")
                .or_else(|| t.strip_prefix("0X"))
                .unwrap_or(t);
            if let Ok(v) = u64::from_str_radix(clean, 16).or_else(|_| t.parse::<u64>()) {
                return v;
            }
        }
    }
    seed
}

fn build_lattice(lateral: u32, nz: u32) -> Result<Lattice, &'static str> {
    let area = f64::from(lateral * lateral) * CELL_A0_M * CELL_A0_M;
    let thickness = f64::from(nz) * CELL_A0_M;
    Lattice::from_parameters(
        Parameter::assumed(CELL_A0_M, "m"),
        Parameter::assumed(area, "m^2"),
        Parameter::assumed(thickness, "m"),
    )
    .map_err(|_| "invalid lattice dimensions")
}

type EnsembleOut = (Vec<(f64, u32)>, Vec<[f64; 4]>, Vec<[u8; 3]>);

/// Exact continuous-time Gillespie kinetic Monte Carlo on a uniform-rate 3-D [`Lattice`]:
/// draws defects in uniform without-replacement order ([`DefectOrder`]) until [`Detector`]
/// bridges top-to-bottom, summing exponential order-statistic waiting times
/// `-ln(U_j) / ((N - j) * rate)` from a domain-separated stream.
fn run_uniform_percolation_ensemble(
    seed: u64,
    lateral: u32,
    nz: u32,
    cell_rate: f64,
    samples: u32,
) -> Result<EnsembleOut, &'static str> {
    let lat = build_lattice(lateral, nz)?;
    let n_total = lat.cell_count();
    let time_seed = seed ^ 0x5449_4D45_7711_u64;

    let mut pairs = Vec::with_capacity(samples as usize);
    let mut specimen_cells = Vec::new();

    for s in 0..samples {
        let mut det = Detector::new(lat, NeighbourRule::FaceEdge);
        let order = DefectOrder::new(seed, s, n_total);
        let mut time_rng = stream(time_seed, s, 0);
        let mut t_bd = 0.0_f64;
        let mut k = 0_u32;

        for c in order {
            let remaining = f64::from(n_total - k) * cell_rate;
            let u = open_unit_uniform(&mut time_rng);
            t_bd += -u.ln() / remaining.max(1.0e-30);
            k += 1;
            if s == 0 {
                specimen_cells.push(c);
            }
            if det.add(c) {
                break;
            }
        }
        pairs.push((t_bd.max(1.0e-30), k));
    }

    let (specimen_defects, specimen_path) = extract_specimen_from_cells(&lat, specimen_cells);
    Ok((pairs, specimen_defects, specimen_path))
}

/// Exact continuous-time Gillespie kinetic Monte Carlo on a 3-D bilayer stack (`HfO2 / SiO2`):
/// assigns each cell its layer's [`ThermochemicalE`] rate, draws defects via [`WeightedOrder`],
/// accumulates `-ln(U_j) / total_remaining_rate`, and tests 3-D spanning percolation via [`Detector`].
fn run_weighted_bilayer_ensemble(
    seed: u64,
    lateral: u32,
    nz: u32,
    layer_rates: &[f64],
    samples: u32,
) -> Result<EnsembleOut, &'static str> {
    let lat = build_lattice(lateral, nz)?;
    let n_total = lat.cell_count();
    let nz_il = if nz >= 9 { 2 } else { 1 };
    let nz_hk = nz - nz_il;

    let r_hk = layer_rates[0].max(1.0e-30);
    let r_il = layer_rates[1].max(1.0e-30);
    let mut weights = Vec::with_capacity(n_total as usize);
    for c in 0..n_total {
        let (_, _, z) = lat.coords(c);
        weights.push(if z < nz_hk { r_hk } else { r_il });
    }
    let total_weight_init: f64 = weights.iter().sum();
    let time_seed = seed ^ 0xB11A_5449_4D45_u64;

    let mut pairs = Vec::with_capacity(samples as usize);
    let mut specimen_cells = Vec::new();

    for s in 0..samples {
        let mut det = Detector::new(lat, NeighbourRule::FaceEdge);
        let order = WeightedOrder::new(seed, s, &weights);
        let mut time_rng = stream(time_seed, s, 0);
        let mut remaining_rate = total_weight_init;
        let mut t_bd = 0.0_f64;
        let mut k = 0_u32;

        for c in order {
            let u = open_unit_uniform(&mut time_rng);
            t_bd += -u.ln() / remaining_rate.max(1.0e-30);
            remaining_rate = (remaining_rate - weights[c as usize]).max(1.0e-30);
            k += 1;
            if s == 0 {
                specimen_cells.push(c);
            }
            if det.add(c) {
                break;
            }
        }
        pairs.push((t_bd.max(1.0e-30), k));
    }

    let (specimen_defects, specimen_path) = extract_specimen_from_cells(&lat, specimen_cells);
    Ok((pairs, specimen_defects, specimen_path))
}

#[allow(clippy::too_many_arguments)]
fn run_dbm_ensemble(
    seed: u64,
    dielectric: DielectricId,
    lateral: u32,
    nz: u32,
    voltage_v: f64,
    temperature_k: f64,
    eta: f64,
    samples: u32,
) -> Result<EnsembleOut, &'static str> {
    let total_nz = (nz + 2) as usize;
    let nx = lateral as usize;
    let grid = Grid::new(nx, nx, total_nz, CELL_A0_M).map_err(|_| "invalid DBM grid")?;

    let plane = nx * nx;
    #[allow(clippy::cast_possible_truncation)]
    let top_cells: Vec<u32> = (0..plane).map(|i| i as u32).collect();
    let bot_offset = (total_nz - 1) * plane;
    #[allow(clippy::cast_possible_truncation)]
    let bot_cells: Vec<u32> = (0..plane).map(|i| (bot_offset + i) as u32).collect();

    let spec = DbmSpec {
        grid,
        conductors: vec![
            DbmConductor {
                cells: top_cells,
                voltage: Parameter::assumed(voltage_v, "V"),
            },
            DbmConductor {
                cells: bot_cells,
                voltage: Parameter::assumed(0.0, "V"),
            },
        ],
        origin: 0,
        eta: Parameter::assumed(eta, "1"),
        threshold: None,
        max_steps: lateral * lateral * nz,
        stop_on: StopSet::AllButOrigin,
        solver: Settings {
            tolerance: 1.0e-7,
            max_iterations: 4_000,
        },
    };

    let t_ox_m = f64::from(nz) * CELL_A0_M;
    let lp = stack_layers(dielectric, t_ox_m)[0];
    let law = build_thermochemical_law(&lp, LAB_LAMBDA_REF);
    let oxide_lat = build_lattice(lateral, nz)?;

    let mut pairs = Vec::with_capacity(samples as usize);
    let mut specimen_defects = Vec::new();
    let mut specimen_path = Vec::new();

    for s in 0..samples {
        let rec = dbm::run(&spec, seed, s).map_err(|_| "DBM Laplace solve failed")?;
        if rec.stop != StopReason::Contact && rec.grown.is_empty() {
            return Err("DBM stopped with zero grown cells");
        }
        let mut t_sum = 0.0_f64;
        let mut time_rng = stream(seed ^ 0xDB40_714E, s, 0);
        for &e_tip in &rec.chosen_field {
            let rate = law
                .rate(&Drive::new(temperature_k).with_field(e_tip.abs()))
                .max(1.0e-30);
            let u = open_unit_uniform(&mut time_rng);
            t_sum += -u.ln() / (f64::from(lateral * lateral) * rate);
        }
        pairs.push((t_sum.max(1.0e-30), rec.steps));

        if s == 0 {
            let mapped_cells: Vec<u32> = rec
                .grown
                .iter()
                .filter_map(|&c| {
                    let idx = c as usize;
                    let z_full = idx / plane;
                    if z_full == 0 || z_full >= total_nz - 1 {
                        return None;
                    }
                    let rem = idx % plane;
                    let y = rem / nx;
                    let x = rem % nx;
                    #[allow(clippy::cast_possible_truncation)]
                    oxide_lat.index(x as u32, y as u32, (z_full - 1) as u32)
                })
                .collect();
            let (defs, path) = extract_specimen_from_cells(&oxide_lat, mapped_cells);
            specimen_defects = defs;
            specimen_path = path;
        }
    }

    Ok((pairs, specimen_defects, specimen_path))
}

fn extract_specimen_from_cells(
    lat: &Lattice,
    cells: impl IntoIterator<Item = u32>,
) -> (Vec<[f64; 4]>, Vec<[u8; 3]>) {
    let list: Vec<u32> = cells.into_iter().collect();
    let total = list.len().max(1);
    let mut det = Detector::new(*lat, NeighbourRule::FaceEdge);
    let mut defects = Vec::with_capacity(list.len());

    for (i, &c) in list.iter().enumerate() {
        det.add(c);
        let (x, y, z) = lat.coords(c);
        #[allow(clippy::cast_precision_loss)]
        let frac = ((i + 1) as f64) / (total as f64);
        defects.push([f64::from(x), f64::from(y), f64::from(z), frac]);
    }

    let path = det
        .breakdown_path()
        .unwrap_or_default()
        .into_iter()
        .map(|c| {
            let (x, y, z) = lat.coords(c);
            #[allow(clippy::cast_possible_truncation)]
            [x as u8, y as u8, z as u8]
        })
        .collect();

    (defects, path)
}

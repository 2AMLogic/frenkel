//! Dielectric stacks, field solving, trap kinetics, WKB leakage, and post-breakdown
//! thermal spot calculations shared by the pinch survival game and the Weibull lab.
//!
//! Permittivities, band gaps, and conduction offsets align with [`frenkel::materials`]
//! (RW15: J. Robertson and R. M. Wallace, Mater. Sci. Eng. R 88, 1 (2015),
//! `doi:10.1016/j.mser.2014.11.001`), and thermal conductivities / melting points
//! align with F. Palumbo, S. Lombardo and M. Eizenberg, J. Appl. Phys. 115, 224101
//! (2014), Table I (`doi:10.1063/1.4882116`). Rate prefactors (`lambda_ref`) and
//! interactive game parameters carry [`Source::Assumed`] (`docs/data-provenance.md`).

use frenkel::conduction::direct_tunnelling::{DirectTunnelling, DtQuadrature};
use frenkel::conduction::qpc::QuantumPointContact;
use frenkel::conduction::{Conduction, ConductionLayer, PotentialProfile};
use frenkel::constants::{BOLTZMANN, ELECTRON_MASS, ELEMENTARY_CHARGE};
use frenkel::fields::{solve_stack_uncharged, Layer, StackSolution};
use frenkel::kinetics::thermochemical_e::ThermochemicalE;
use frenkel::kinetics::{Drive, GenerationRate};
use frenkel::numerics::{bisect, saturate_inf};
use frenkel::parameter::{Parameter, Source};
use frenkel::thermal::{steady_temperature, ElectrodeCount, Electrodes, FilmPath, LumpedSpot};
use serde::Serialize;

/// DOI of Palumbo, Lombardo and Eizenberg, J. Appl. Phys. 115, 224101 (2014).
const PALUMBO2014: &str = "doi:10.1063/1.4882116";

/// Supported dielectric levels in progression order ("Guitar Hero" stages 1..=4).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DielectricId {
    /// Level 1: Thermal SiO2 (k = 3.9, E_g = 9.0 eV).
    Sio2 = 0,
    /// Level 2: Plasma-nitrided oxynitride SiON (k = 5.2, E_g = 7.8 eV).
    Sion = 1,
    /// Level 3: ALD Al2O3 (k = 9.0, E_g = 6.5 eV).
    Al2o3 = 2,
    /// Level 4: High-k HfO2 / interfacial SiO2 bilayer stack (k = 22.0 / 3.9, E_g = 5.7 eV).
    Hfo2Sio2 = 3,
}

/// Static descriptor of one dielectric level for UI and scorecard rendering.
#[derive(Debug, Clone, Serialize)]
pub struct DielectricDescriptor {
    /// Stable URL/API identifier (`sio2`, `sion`, `al2o3`, `hfo2_sio2`).
    pub id: &'static str,
    /// Zero-based stage index (`0..=3`).
    pub index: usize,
    /// Short display label.
    pub label: &'static str,
    /// Chemical formula label.
    pub formula: &'static str,
    /// Relative permittivity display string.
    pub kappa_display: &'static str,
    /// Effective bulk relative permittivity (for single layers; high-k bulk for bilayer).
    pub kappa_bulk: f64,
    /// Experimental band gap (eV).
    pub band_gap_ev: f64,
    /// Nominal critical breakdown field (MV/cm) at 1 s interactive stress scale.
    pub critical_field_mv_cm: f64,
    /// Arcade score multiplier bonus for this stage.
    pub score_bonus: f64,
    /// Local melting reference temperature (K) from Palumbo et al. 2014 Table I (or assumed for SiON).
    pub t_melt_k: f64,
    /// Waveform stage subtitle.
    pub subtitle: &'static str,
}

impl DielectricId {
    /// All four levels in stage order.
    pub const ALL: [Self; 4] = [Self::Sio2, Self::Sion, Self::Al2o3, Self::Hfo2Sio2];

    /// Clamps a stage index `0..` into `0..=3`.
    #[must_use]
    pub const fn from_index(idx: usize) -> Self {
        match idx {
            0 => Self::Sio2,
            1 => Self::Sion,
            2 => Self::Al2o3,
            _ => Self::Hfo2Sio2,
        }
    }

    /// Parses a string identifier or stage index; defaults to `Sio2`.
    #[must_use]
    pub fn parse(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "1" | "sion" => Self::Sion,
            "2" | "al2o3" => Self::Al2o3,
            "3" | "hfo2_sio2" | "hfo2" | "bilayer" => Self::Hfo2Sio2,
            _ => Self::Sio2,
        }
    }

    /// Zero-based stage index.
    #[must_use]
    pub const fn index(self) -> usize {
        self as usize
    }

    /// Stable identifier string.
    #[must_use]
    pub const fn id(self) -> &'static str {
        match self {
            Self::Sio2 => "sio2",
            Self::Sion => "sion",
            Self::Al2o3 => "al2o3",
            Self::Hfo2Sio2 => "hfo2_sio2",
        }
    }

    /// Metadata descriptor for UI and scorecard export.
    #[must_use]
    pub const fn descriptor(self) -> DielectricDescriptor {
        match self {
            Self::Sio2 => DielectricDescriptor {
                id: "sio2",
                index: 0,
                label: "LVL 01 // SiO2",
                formula: "SiO₂",
                kappa_display: "3.9",
                kappa_bulk: 3.9,
                band_gap_ev: 9.0,
                critical_field_mv_cm: 14.5,
                score_bonus: 1.0,
                t_melt_k: 1900.0,
                subtitle: "Thermal Oxide · Smooth Clock & Swells",
            },
            Self::Sion => DielectricDescriptor {
                id: "sion",
                index: 1,
                label: "LVL 02 // SiON",
                formula: "SiON",
                kappa_display: "5.2",
                kappa_bulk: 5.2,
                band_gap_ev: 7.8,
                critical_field_mv_cm: 12.6,
                score_bonus: 1.35,
                t_melt_k: 2000.0,
                subtitle: "Oxynitride · Digital Edges & RLC Ringing",
            },
            Self::Al2o3 => DielectricDescriptor {
                id: "al2o3",
                index: 2,
                label: "LVL 03 // Al2O3",
                formula: "Al₂O₃",
                kappa_display: "9.0",
                kappa_bulk: 9.0,
                band_gap_ev: 6.5,
                critical_field_mv_cm: 10.4,
                score_bonus: 1.8,
                t_melt_k: 2300.0,
                subtitle: "ALD Alumina · Charge-Pump Doublets",
            },
            Self::Hfo2Sio2 => DielectricDescriptor {
                id: "hfo2_sio2",
                index: 3,
                label: "LVL 04 // HfO2/SiO2",
                formula: "HfO₂ / SiO₂",
                kappa_display: "22.0 / 3.9",
                kappa_bulk: 22.0,
                band_gap_ev: 5.7,
                critical_field_mv_cm: 5.4,
                score_bonus: 2.5,
                t_melt_k: 3000.0,
                subtitle: "High-κ Bilayer · Interfacial Field Overdrive",
            },
        }
    }
}

/// Per-layer physical specification for field, conduction, and trap generation solves.
#[derive(Debug, Clone, Copy)]
pub struct LayerPhysics {
    /// Planar electrostatic layer (`thickness` in m, `eps_r` dimensionless).
    pub layer: Layer,
    /// Conduction-band offset to Si (eV).
    pub barrier_ev: f64,
    /// Effective electron tunneling mass (`m_ox / m_0`).
    pub effective_mass_ratio: f64,
    /// Critical breakdown field of this layer (V/m) on the 1 s interactive stress scale.
    pub critical_field_v_m: f64,
    /// Dimensionless slope `p_eff E_crit / (k_B T_ref)` of the thermochemical E model.
    pub field_accel_slope: f64,
}

/// Builds the 1-layer or 2-layer stack for `dielectric` at total physical thickness `t_ox_m` (m).
///
/// Layer 0 sits next to the top gate electrode (`z = 0`); the last layer sits next
/// to the bottom silicon channel (`z = t_ox`). For `HfO2 / SiO2`, the high-k bulk
/// HfO2 sits under the gate (layer 0) and the interfacial SiO2 (`0.7 nm`, capped at
/// `35 %` of `t_ox` when pinched below `2.0 nm`) sits against the Si channel (layer 1).
#[must_use]
pub fn stack_layers(dielectric: DielectricId, t_ox_m: f64) -> Vec<LayerPhysics> {
    let t = t_ox_m.max(1.0e-9);
    match dielectric {
        DielectricId::Sio2 => vec![LayerPhysics {
            layer: Layer::new(t, 3.9),
            barrier_ev: 3.2,
            effective_mass_ratio: 0.50,
            critical_field_v_m: 1.45e9,
            field_accel_slope: 15.0,
        }],
        DielectricId::Sion => vec![LayerPhysics {
            layer: Layer::new(t, 5.2),
            barrier_ev: 2.6,
            effective_mass_ratio: 0.42,
            critical_field_v_m: 1.26e9,
            field_accel_slope: 16.0,
        }],
        DielectricId::Al2o3 => vec![LayerPhysics {
            layer: Layer::new(t, 9.0),
            barrier_ev: 2.8,
            effective_mass_ratio: 0.35,
            critical_field_v_m: 1.04e9,
            field_accel_slope: 17.5,
        }],
        DielectricId::Hfo2Sio2 => {
            let t_il = 0.55e-9_f64.min(0.30 * t);
            let t_hk = (t - t_il).max(0.5e-9);
            vec![
                LayerPhysics {
                    layer: Layer::new(t_hk, 22.0),
                    barrier_ev: 1.5,
                    effective_mass_ratio: 0.22,
                    critical_field_v_m: 0.54e9,
                    field_accel_slope: 16.5,
                },
                LayerPhysics {
                    layer: Layer::new(t_il, 3.9),
                    barrier_ev: 3.2,
                    effective_mass_ratio: 0.50,
                    critical_field_v_m: 2.15e9,
                    field_accel_slope: 15.5,
                },
            ]
        }
    }
}

/// Builds a [`ThermochemicalE`] rate law for one layer, using McPherson & Mogul's
/// Lorentz local-field factor `L = (2 + eps_r) / 3` (`doi:10.1063/1.368217`) and
/// `Parameter::assumed` calibration prefactors.
#[must_use]
pub fn build_thermochemical_law(lp: &LayerPhysics, lambda_ref_per_s: f64) -> ThermochemicalE {
    let kb = BOLTZMANN.value();
    let q = ELEMENTARY_CHARGE.value();
    let t_ref = 330.0;
    let lorentz = (2.0 + lp.layer.eps_r) / 3.0;
    // At T = T_ref, ln(lambda / lambda_ref) = (L * p0 / (k_B T_ref)) * (E - E_ref).
    // Setting L * p0 * E_crit / (k_B T_ref) = field_accel_slope gives p0:
    let p_eff = lp.field_accel_slope * kb * t_ref / lp.critical_field_v_m;
    let p0 = (p_eff / lorentz).max(1.0e-32);
    // Activation enthalpy dH0 > p_eff * E_crit (~2.0 eV scale).
    let dh0 = (2.05 * q).max(1.35 * p_eff * lp.critical_field_v_m);
    ThermochemicalE::new(
        Parameter::assumed(lambda_ref_per_s, "1/s"),
        Parameter::assumed(lp.critical_field_v_m, "V/m"),
        Parameter::assumed(t_ref, "K"),
        Parameter::assumed(dh0, "J"),
        Parameter::assumed(p0, "C m"),
        Parameter::assumed(lorentz, "1"),
    )
    .expect("validated positive thermochemical parameters")
}

/// Electro-kinetic evaluation of a dielectric stack at `(t_ox_m, voltage_v, temperature_k)`.
#[derive(Debug, Clone)]
pub struct StackEval {
    /// Per-layer specifications.
    pub specs: Vec<LayerPhysics>,
    /// Solved 1-D electrostatic fields and capacitances from [`frenkel::fields`].
    pub solution: StackSolution,
    /// Equivalent SiO2 oxide thickness `EOT = 3.9 * eps0 / C_ox` (nm).
    pub eot_nm: f64,
    /// Capacitance density (`uF/cm^2`).
    pub cap_density_uf_cm2: f64,
    /// Average field `|V| / t_ox` (`MV/cm`).
    pub avg_field_mv_cm: f64,
    /// Peak electric field across any layer in the stack (`MV/cm`).
    pub peak_layer_field_mv_cm: f64,
    /// Maximum normalized field ratio `max_i (|E_i| / E_crit,i)`.
    pub max_field_ratio: f64,
    /// Per-layer trap nucleation hazard rates (`1/s` per cell).
    pub layer_rates_per_s: Vec<f64>,
    /// Pre-breakdown WKB Tsu-Esaki tunneling current density (`A/cm^2`).
    pub leakage_a_cm2: f64,
}

/// Solves fields, trap generation rates, and (when `include_leakage` is true) WKB direct/FN tunneling leakage.
#[must_use]
pub fn evaluate_stack(
    dielectric: DielectricId,
    t_ox_m: f64,
    voltage_v: f64,
    temperature_k: f64,
    lambda_ref_per_s: f64,
    include_leakage: bool,
) -> StackEval {
    let specs = stack_layers(dielectric, t_ox_m);
    let layers: Vec<Layer> = specs.iter().map(|s| s.layer).collect();
    let v_abs = voltage_v.abs();
    let solution = solve_stack_uncharged(&layers, v_abs).expect("valid positive stack layers");
    let c_ox_f_m2 = solution.capacitance_per_area;
    // 1 F/m^2 = 1e6 uF / 1e4 cm^2 = 100 uF/cm^2.
    let cap_density_uf_cm2 = c_ox_f_m2 * 100.0;
    let eot_m = 3.9 * frenkel::fields::EPS0 / c_ox_f_m2;
    let eot_nm = eot_m * 1.0e9;

    let total_t = specs.iter().map(|s| s.layer.thickness).sum::<f64>();
    let avg_field_mv_cm = (v_abs / total_t) * 1.0e-8;

    let mut peak_layer_field_mv_cm = 0.0_f64;
    let mut max_field_ratio = 0.0_f64;
    let mut layer_rates_per_s = Vec::with_capacity(specs.len());

    for (idx, lp) in specs.iter().enumerate() {
        let e_v_m = solution.field.get(idx).copied().unwrap_or(0.0).abs();
        peak_layer_field_mv_cm = peak_layer_field_mv_cm.max(e_v_m * 1.0e-8);
        max_field_ratio = max_field_ratio.max(e_v_m / lp.critical_field_v_m);
        let rate = if e_v_m <= 1.0e5 {
            0.0
        } else {
            let law = build_thermochemical_law(lp, lambda_ref_per_s);
            law.rate(&Drive::new(temperature_k).with_field(e_v_m))
        };
        layer_rates_per_s.push(rate);
    }

    // Real WKB Tsu-Esaki tunneling current across the solved 1-D potential profile.
    let leakage_a_cm2 = if include_leakage {
        compute_wkb_leakage_a_cm2(&specs, &solution, v_abs, temperature_k)
    } else {
        0.0
    };

    StackEval {
        specs,
        solution,
        eot_nm,
        cap_density_uf_cm2,
        avg_field_mv_cm,
        peak_layer_field_mv_cm,
        max_field_ratio,
        layer_rates_per_s,
        leakage_a_cm2,
    }
}

fn compute_wkb_leakage_a_cm2(
    specs: &[LayerPhysics],
    solution: &StackSolution,
    v_abs: f64,
    temperature_k: f64,
) -> f64 {
    if v_abs < 1.0e-6 {
        return 0.0;
    }
    let q = ELEMENTARY_CHARGE.value();
    let m0 = ELECTRON_MASS.value();
    let cl: Result<Vec<ConductionLayer>, _> = specs
        .iter()
        .map(|s| {
            ConductionLayer::from_ev(
                s.layer,
                s.barrier_ev,
                Source::Assumed,
                s.effective_mass_ratio,
                Source::Assumed,
            )
        })
        .collect();
    let Ok(cl) = cl else {
        return 0.0;
    };
    let Ok(profile) = PotentialProfile::new(&cl, solution) else {
        return 0.0;
    };
    let Ok(dt) = DirectTunnelling::new(
        Parameter::assumed(4.5 * q, "J"),
        Parameter::assumed(m0, "kg"),
    )
    .and_then(|d| {
        d.with_quadrature(DtQuadrature {
            energy_order: 4,
            space_order: 6,
            panel_width: 0.25 * q,
            window_kt: 45.0,
        })
    }) else {
        return 0.0;
    };
    // 1 A/m^2 = 1e-4 A/cm^2.
    dt.current_density(&profile, &[], temperature_k)
        .map(|j| (j.abs() * 1.0e-4).max(0.0))
        .unwrap_or(0.0)
}

/// Post-breakdown filament spot summary at breakdown voltage `v_bd`.
#[derive(Debug, Clone, Copy, Serialize)]
pub struct FilamentZapSummary {
    /// Post-breakdown spot current (uA).
    pub i_bd_ua: f64,
    /// Post-breakdown effective spot resistance (ohm).
    pub r_bd_ohm: f64,
    /// Capacitive discharge spike energy `1/2 C_par V_BD^2` (fJ).
    pub discharge_energy_fj: f64,
    /// Peak steady-state Joule filament spot temperature (K) from [`LumpedSpot`].
    pub t_spot_k: f64,
    /// Whether `T_spot` exceeded the dielectric's melting reference temperature.
    pub melted: bool,
}

/// Series access resistance of the post-breakdown filament path, in ohm.
/// Illustrative coupling (`Source::Assumed`, `docs/data-provenance.md`).
const SERIES_RESISTANCE_OHM: f64 = 650.0;

/// Halvings of the series-resistance solve on `V_c` over `[0, V_abs]`: the
/// depth of the private loop that [`bisect`] replaced, so the returned
/// midpoint lies within `V_abs * 2^-29` of the root. Numerical, not physical.
const SERIES_SOLVE_HALVINGS: u32 = 28;

/// Iteration cap handed to [`bisect`] by the series-resistance solve; far
/// above the halvings its tolerance needs. Numerical, not physical.
const SERIES_SOLVE_MAX_ITER: usize = 64;

/// Evaluates post-breakdown QPC filament current and [`LumpedSpot`] Joule heating.
#[must_use]
pub fn evaluate_filament_zap(
    dielectric: DielectricId,
    t_ox_m: f64,
    v_bd: f64,
    temperature_k: f64,
    c_par_f: f64,
    i_compliance_a: Option<f64>,
) -> FilamentZapSummary {
    let q = ELEMENTARY_CHARGE.value();
    let v_abs = v_bd.abs().max(0.1);
    let discharge_energy_j = 0.5 * c_par_f.max(0.0) * v_abs * v_abs;

    // Capacitive energy dump widens the initial QPC constriction mode count N.
    // Illustrative coupling (`Source::Assumed`, docs/data-provenance.md).
    let base_modes = 1.6 + (discharge_energy_j / 2.5e-14).sqrt().min(14.0);
    let qpc = QuantumPointContact::new(
        Parameter::assumed(base_modes, "1"),
        Parameter::assumed(0.08 * q, "J"),
        Parameter::assumed(18.0 / q, "1/J"),
    )
    .expect("valid QPC parameters");

    let v_spot_unclamped = series_spot_voltage(&qpc, SERIES_RESISTANCE_OHM, v_abs);
    let i_unclamped = qpc.current(v_spot_unclamped).unwrap_or(1.0e-6).max(1.0e-9);

    let (i_bd_a, v_spot) = match i_compliance_a {
        Some(ic) if ic > 0.0 && i_unclamped > ic => {
            // Capacitive overshoot delivers peak transient power before compliance clamps steady current;
            // effective peak thermal current blends steady clamp with transient capacitive surge.
            let c_surge_a = (discharge_energy_j / (1.5e-9 * v_abs)).min(i_unclamped);
            let i_eff = ic.max(0.65 * ic + 0.35 * c_surge_a).min(i_unclamped);
            let ratio = (i_eff / i_unclamped).clamp(0.05, 1.0);
            (i_eff, v_spot_unclamped * ratio.sqrt())
        }
        _ => (i_unclamped, v_spot_unclamped),
    };

    // Real thermal conductivity from Palumbo et al. 2014 Table I (assumed for SiON).
    let kappa = match dielectric {
        DielectricId::Sio2 => Parameter::new(1.4, "W/(m K)", Source::Citation(PALUMBO2014), None),
        DielectricId::Sion => Parameter::assumed(3.2, "W/(m K)"),
        DielectricId::Al2o3 => Parameter::new(30.0, "W/(m K)", Source::Citation(PALUMBO2014), None),
        DielectricId::Hfo2Sio2 => {
            Parameter::new(1.1, "W/(m K)", Source::Citation(PALUMBO2014), None)
        }
    };
    let a_filament = 0.5e-9;
    let b_outer = (6.0e-9_f64).max(2.5 * t_ox_m);
    let spot = LumpedSpot::new(
        kappa,
        FilmPath::Cylindrical {
            outer_radius: Parameter::assumed(b_outer, "m"),
        },
        Some(Electrodes {
            kappa_el: Parameter::assumed(65.0, "W/(m K)"),
            count: ElectrodeCount::Two,
        }),
    )
    .expect("valid LumpedSpot");

    let r_th = spot
        .resistance(a_filament, t_ox_m.max(1.0e-9))
        .unwrap_or(1.5e7);
    // Palumbo et al. 2014 heat fraction f2 = 0.5 (assumed in code per growth.rs note).
    let heat_power_w = 0.5 * v_spot * i_bd_a;
    let t_spot_k = steady_temperature(temperature_k, heat_power_w, r_th).unwrap_or(temperature_k);
    let r_bd_ohm = (v_spot / i_bd_a).max(50.0);
    let t_melt = dielectric.descriptor().t_melt_k;

    FilamentZapSummary {
        i_bd_ua: i_bd_a * 1.0e6,
        r_bd_ohm,
        discharge_energy_fj: discharge_energy_j * 1.0e15,
        t_spot_k,
        melted: t_spot_k >= t_melt,
    }
}

/// Absolute tolerance for [`SERIES_SOLVE_HALVINGS`] halvings on `[0, V_abs]`
/// when the tolerance determines the stopping point.
///
/// After `n` halvings the half-width of the bracket is `V_abs * 2^-(n+1)`, up
/// to the rounding of the midpoints (a few `ulp` of `V_abs`). The tolerance
/// `1.5 * V_abs * 2^-(n+1)` lies well inside the gap between the half-widths
/// after `n - 1` and after `n` halvings, so rounding cannot move the stop by
/// a halving either way. Scale the factor before multiplying by the voltage
/// to keep the tolerance finite for large finite inputs.
fn series_solve_tolerance(v_abs: f64) -> f64 {
    let half_width = f64::from(1u32 << (SERIES_SOLVE_HALVINGS + 1)).recip();
    v_abs * (1.5 * half_width)
}

/// Solves `V_c + R_s I_QPC(V_c) = V_abs` for the spot voltage `V_c` over
/// `[0, V_abs]` with [`bisect`], the shared root finder that M4's design
/// assigns the series-resistance solve (`docs/design/m4-conduction.md`
/// section 8).
///
/// The residual starts at `-V_abs`. The previous loop used the applied voltage
/// as an upper bound without evaluating its current and treated an interior
/// current error as zero current. Preserve those choices if the model fails.
/// An exact root returns early, within the previous half-width plus roundoff
/// of a finite midpoint from the old loop. On a solver error, use the full
/// voltage to keep the caller's non-panicking fallback.
fn series_spot_voltage(qpc: &QuantumPointContact, r_series: f64, v_abs: f64) -> f64 {
    let v_spot = bisect(
        |v_c| match qpc.current(v_c) {
            Ok(current) => saturate_inf(v_c + current * r_series - v_abs),
            // Supply the upper bracket sign since this endpoint was never sampled.
            Err(_) if v_c == v_abs => 1.0,
            Err(_) => v_c - v_abs,
        },
        0.0,
        v_abs,
        series_solve_tolerance(v_abs),
        SERIES_SOLVE_MAX_ITER,
    )
    .unwrap_or(v_abs);

    // At voltages this large every attempted interior filament current already
    // overflows. The old midpoint's sum overflowed as the bracket moved up,
    // giving an infinite spot voltage and triggering the caller's fallback.
    if v_spot > f64::MAX / 2.0 {
        f64::INFINITY
    } else {
        v_spot
    }
}

/// JSON array of all four dielectric stage descriptors.
#[must_use]
pub fn catalog_json() -> String {
    let list: Vec<DielectricDescriptor> = DielectricId::ALL
        .into_iter()
        .map(DielectricId::descriptor)
        .collect();
    serde_json::to_string(&list).expect("serialize dielectric catalog")
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Half-width of `[0, V_abs]` after [`SERIES_SOLVE_HALVINGS`] halvings:
    /// the accuracy of the loop that [`series_spot_voltage`] replaced.
    fn half_width(v_abs: f64) -> f64 {
        v_abs * f64::from(1u32 << (SERIES_SOLVE_HALVINGS + 1)).recip()
    }

    /// A post-breakdown contact with the barrier and curvature of
    /// [`evaluate_filament_zap`] at `modes` conducting modes.
    fn contact(modes: f64) -> QuantumPointContact {
        let q = ELEMENTARY_CHARGE.value();
        QuantumPointContact::new(
            Parameter::assumed(modes, "1"),
            Parameter::assumed(0.08 * q, "J"),
            Parameter::assumed(18.0 / q, "1/J"),
        )
        .expect("valid QPC parameters")
    }

    /// The series residual `V_c + R_s I_QPC(V_c) - V_abs` on the finite test grid.
    fn residual(qpc: &QuantumPointContact, v_abs: f64, v_c: f64) -> f64 {
        v_c + qpc.current(v_c).expect("finite grid current") * SERIES_RESISTANCE_OHM - v_abs
    }

    /// The loop that [`series_spot_voltage`] replaced: [`SERIES_SOLVE_HALVINGS`]
    /// halvings of `[0, V_abs]`, kept as the oracle of that replacement.
    fn replaced_halvings(qpc: &QuantumPointContact, v_abs: f64) -> f64 {
        let (mut lo, mut hi) = (0.0, v_abs);
        for _ in 0..SERIES_SOLVE_HALVINGS {
            let mid = 0.5 * (lo + hi);
            if mid + qpc.current(mid).unwrap_or(0.0) * SERIES_RESISTANCE_OHM < v_abs {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    fn bits(s: &FilamentZapSummary) -> [u64; 5] {
        [
            s.i_bd_ua.to_bits(),
            s.r_bd_ohm.to_bits(),
            s.discharge_energy_fj.to_bits(),
            s.t_spot_k.to_bits(),
            u64::from(s.melted),
        ]
    }

    #[test]
    fn series_solve_reproduces_the_replaced_loop_bit_for_bit() {
        // The voltage floor, the lab's endpoints, and 0.01 V steps between.
        let mut volts: Vec<f64> = (0..=890).map(|k| 0.1 + 0.01 * f64::from(k)).collect();
        volts.extend([0.4, 9.0]);
        // Mode counts from the smallest (no discharge) to the clipped largest.
        let modes: Vec<f64> = (0..=14).map(|k| 1.6 + f64::from(k)).collect();
        for &v_abs in &volts {
            let slack = half_width(v_abs) * (1.0 + 1.0e-6);
            for &n in &modes {
                let qpc = contact(n);
                let v_c = series_spot_voltage(&qpc, SERIES_RESISTANCE_OHM, v_abs);
                let reference = replaced_halvings(&qpc, v_abs);
                if v_c.to_bits() != reference.to_bits() {
                    // Only an exactly vanishing residual at a midpoint may differ:
                    // `bisect` returns it at once, the replaced loop stepped past.
                    assert_eq!(
                        residual(&qpc, v_abs, v_c),
                        0.0,
                        "V_abs={v_abs} N={n}: v_c={v_c:e} reference={reference:e}"
                    );
                    assert!((v_c - reference).abs() <= slack);
                }
                // The root lies within the half-width of the returned point.
                assert!(
                    residual(&qpc, v_abs, v_c - slack) <= 0.0
                        && residual(&qpc, v_abs, v_c + slack) >= 0.0,
                    "V_abs={v_abs} N={n}: v_c={v_c:e} is not within {slack:e} of the root"
                );
            }
        }
    }

    #[test]
    fn series_solve_returns_the_full_voltage_to_a_contact_without_modes() {
        // `I_QPC = 0` puts the root at `V_abs` itself, which `bisect` returns
        // at once; the replaced loop converged onto it from below.
        let qpc = contact(0.0);
        for v_abs in [0.1, 0.4, 2.5, 9.0] {
            assert_eq!(
                series_spot_voltage(&qpc, SERIES_RESISTANCE_OHM, v_abs),
                v_abs
            );
        }
    }

    #[test]
    fn series_solve_keeps_the_full_voltage_when_the_solver_fails() {
        let qpc = contact(3.0);
        assert!(series_spot_voltage(&qpc, SERIES_RESISTANCE_OHM, f64::INFINITY).is_infinite());
    }

    #[test]
    fn series_solve_keeps_the_legacy_fallbacks_at_large_finite_voltages() {
        let qpc = contact(1.6);
        assert!(series_solve_tolerance(f64::MAX).is_finite());
        for v_abs in [1.0e307, f64::MAX / 2.0, f64::MAX] {
            assert!(qpc.current(v_abs).is_err());
            assert_eq!(
                series_spot_voltage(&qpc, SERIES_RESISTANCE_OHM, v_abs),
                replaced_halvings(&qpc, v_abs),
                "V_abs={v_abs:e}"
            );
        }
    }

    #[test]
    fn filament_zap_preserves_the_summary_when_only_the_bracket_endpoint_overflows() {
        let zap = evaluate_filament_zap(DielectricId::Sio2, 3.0e-9, 1.0e307, 330.0, 0.0, None);
        assert!((zap.r_bd_ohm - 16_133.004_662_065_314).abs() < 1.0e-8);
        assert_eq!(zap.t_spot_k, 330.0);
        assert!(!zap.melted);
    }

    #[test]
    fn filament_zap_uses_the_exact_root_at_the_melting_threshold() {
        let v_bias = 2.125;
        let capacitance = 2.350_401_547_066_841_5e-13;
        let ambient = 491.556_215_4;
        let dielectric = DielectricId::Sio2;
        let zap = evaluate_filament_zap(dielectric, 3.0e-9, v_bias, ambient, capacitance, None);
        let t_melt = dielectric.descriptor().t_melt_k;
        assert!(zap.t_spot_k >= t_melt && zap.t_spot_k < t_melt + 1.0e-5);
        assert!(zap.melted);

        let cooler = evaluate_filament_zap(
            dielectric,
            3.0e-9,
            v_bias,
            ambient - 1.0e-5,
            capacitance,
            None,
        );
        assert!(cooler.t_spot_k < t_melt);
        assert!(!cooler.melted);
    }

    #[test]
    fn filament_zap_is_odd_in_bias_and_keeps_its_fallbacks_on_extreme_inputs() {
        for dielectric in DielectricId::ALL {
            for v in [0.1, 0.4, std::f64::consts::TAU, 9.0] {
                for (c_par, compliance) in [
                    (25.0e-15, None),
                    (0.0, Some(1.0e-6)),
                    (240.0e-15, Some(450.0e-6)),
                ] {
                    let plus =
                        evaluate_filament_zap(dielectric, 3.0e-9, v, 330.0, c_par, compliance);
                    let minus =
                        evaluate_filament_zap(dielectric, 3.0e-9, -v, 330.0, c_par, compliance);
                    assert_eq!(bits(&plus), bits(&minus), "{dielectric:?} V={v} C={c_par}");
                }
            }
            // An infinite breakdown voltage fails the solve and comes back as the
            // full voltage: the fallback current, unbounded resistance and energy,
            // and the ambient spot temperature, as before the replacement.
            let infinite =
                evaluate_filament_zap(dielectric, 3.0e-9, f64::INFINITY, 330.0, 25.0e-15, None);
            assert_eq!(infinite.i_bd_ua, 1.0);
            assert!(infinite.r_bd_ohm.is_infinite());
            assert!(infinite.discharge_energy_fj.is_infinite());
            assert_eq!(infinite.t_spot_k, 330.0);
            assert!(!infinite.melted);
            // A NaN one collapses to the voltage floor.
            let nan = evaluate_filament_zap(dielectric, 3.0e-9, f64::NAN, 330.0, 25.0e-15, None);
            let floor = evaluate_filament_zap(dielectric, 3.0e-9, 0.1, 330.0, 25.0e-15, None);
            assert_eq!(bits(&nan), bits(&floor), "{dielectric:?}");
        }
    }

    #[test]
    fn filament_zap_compliance_leaves_the_unclamped_result_or_holds_the_limit() {
        let dielectric = DielectricId::Sio2;
        let unclamped = evaluate_filament_zap(dielectric, 3.0e-9, 4.0, 330.0, 0.0, None);

        // A compliance above the unclamped current never engages.
        let idle = evaluate_filament_zap(dielectric, 3.0e-9, 4.0, 330.0, 0.0, Some(1.0));
        assert_eq!(bits(&idle), bits(&unclamped));

        // One below it holds the steady current at the limit, with no
        // capacitive surge at `C_par = 0`.
        let limit = 0.2 * unclamped.i_bd_ua * 1.0e-6;
        let clamped = evaluate_filament_zap(dielectric, 3.0e-9, 4.0, 330.0, 0.0, Some(limit));
        assert_eq!(clamped.i_bd_ua, limit * 1.0e6);
        assert!(
            clamped.r_bd_ohm > unclamped.r_bd_ohm,
            "{} vs {}",
            clamped.r_bd_ohm,
            unclamped.r_bd_ohm
        );
    }
}

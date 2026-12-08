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

    // Solve series access resistance R_s = 650 ohm by 24-step bisection on V_c in [0, V_BD].
    let r_series = 650.0;
    let mut lo = 0.0_f64;
    let mut hi = v_abs;
    for _ in 0..28 {
        let mid = 0.5 * (lo + hi);
        let i_mid = qpc.current(mid).unwrap_or(0.0);
        if mid + i_mid * r_series < v_abs {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let v_spot_unclamped = 0.5 * (lo + hi);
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

/// JSON array of all four dielectric stage descriptors.
#[must_use]
pub fn catalog_json() -> String {
    let list: Vec<DielectricDescriptor> = DielectricId::ALL
        .into_iter()
        .map(DielectricId::descriptor)
        .collect();
    serde_json::to_string(&list).expect("serialize dielectric catalog")
}

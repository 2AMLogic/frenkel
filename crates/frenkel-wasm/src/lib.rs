//! WebAssembly front end for `frenkel`: powers the in-browser
//! **Pinch-the-Gate Oxide Percolation Survival Game** (`OxideGameSession`) and
//! the **Monte Carlo Weibull & TDDB Lab** (`run_weibull_lab`).

#![forbid(unsafe_code)]

pub mod dielectrics;
pub mod game;
pub mod lab;

use wasm_bindgen::prelude::*;

pub use game::OxideGameSession;

/// Returns the `frenkel` engine version string.
#[wasm_bindgen]
#[must_use]
pub fn engine_version() -> String {
    frenkel::version().to_owned()
}

/// Returns the JSON array of all four dielectric stages (`SiO2`, `SiON`, `Al2O3`, `HfO2 / SiO2`).
#[wasm_bindgen]
#[must_use]
pub fn dielectric_catalog() -> String {
    dielectrics::catalog_json()
}

/// Samples a deterministic voltage waveform array (`Float64Array` in JS) without allocating a session.
#[wasm_bindgen]
#[must_use]
pub fn preview_waveform(
    seed: u32,
    start_level: usize,
    lock_level: bool,
    t_start_s: f64,
    horizon_s: f64,
    count: usize,
) -> Vec<f64> {
    let n = count.max(2);
    let h = horizon_s.max(0.1);
    (0..n)
        .map(|i| {
            #[allow(clippy::cast_precision_loss)]
            let dt = h * (i as f64) / ((n - 1) as f64);
            game::waveform_voltage(u64::from(seed), start_level, lock_level, t_start_s + dt)
        })
        .collect()
}

/// Runs a batch Monte Carlo 3-D Percolation or 3-D Laplace DBM + Weibull MLE simulation (`MODE 02`).
///
/// # Errors
///
/// Returns a `JsError` message if the JSON request is malformed or a physics solve fails.
#[wasm_bindgen]
pub fn run_weibull_lab(request_json: &str) -> Result<String, JsError> {
    lab::run_weibull_lab_json(request_json).map_err(JsError::new)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pinch_thinner_accelerates_trap_nucleation_and_triggers_zap() {
        let mut wide = OxideGameSession::new(0x2A07, 0, true);
        wide.set_thickness_immediate(7.5);
        let mut thin = OxideGameSession::new(0x2A07, 0, true);
        thin.set_thickness_immediate(1.1);

        for _ in 0..180 {
            wide.step(1.0 / 60.0, 7.5);
            thin.step(1.0 / 60.0, 1.1);
        }
        let s_wide = wide.build_snapshot();
        let s_thin = thin.build_snapshot();
        assert!(
            s_thin.broken_down,
            "1.1 nm oxide under stress waveform must zap, got {:?}",
            s_thin.defect_count
        );
        assert!(
            !s_wide.broken_down,
            "7.5 nm oxide must survive initial 3 s comfortably"
        );
        assert!(s_thin.defect_count > s_wide.defect_count);
        assert!(!s_thin.breakdown_path.is_empty());
        assert!(s_thin.zap.unwrap().t_spot_k > 330.0);
    }

    #[test]
    fn cutting_closer_earns_higher_score_than_camping_wide() {
        let mut safe = OxideGameSession::new(0x1337, 0, true);
        safe.set_thickness_immediate(7.8);
        let mut close = OxideGameSession::new(0x1337, 0, true);
        close.set_thickness_immediate(2.0);

        // Step 0.5 s during the low-voltage intro where 2.0 nm cuts close without zapping.
        for _ in 0..30 {
            safe.step(1.0 / 60.0, 7.8);
            close.step(1.0 / 60.0, 2.0);
        }
        let sc_safe = safe.build_snapshot().score;
        let sc_close = close.build_snapshot().score;
        assert!(
            sc_close > 8.0 * sc_safe,
            "cutting close ({sc_close}) should vastly outscore camping wide ({sc_safe})"
        );
    }

    #[test]
    fn weibull_lab_slope_rises_with_thickness_and_t_bd_falls_with_voltage() {
        let thin = lab::run_weibull_lab(&lab::WeibullLabRequest {
            seed: 42,
            seed_hex: None,
            dielectric: "sio2".to_owned(),
            t_ox_nm: 1.5,
            lateral_cells: 6,
            voltage_v: 2.2,
            temperature_k: 350.0,
            samples: 48,
            mode: "percolation".to_owned(),
            dbm_eta: 1.5,
            c_par_ff: 25.0,
            i_compliance_ua: 100.0,
        })
        .unwrap();

        let thick = lab::run_weibull_lab(&lab::WeibullLabRequest {
            seed: 42,
            seed_hex: None,
            dielectric: "sio2".to_owned(),
            t_ox_nm: 4.5,
            lateral_cells: 6,
            voltage_v: 6.6,
            temperature_k: 350.0,
            samples: 48,
            mode: "percolation".to_owned(),
            dbm_eta: 1.5,
            c_par_ff: 25.0,
            i_compliance_ua: 100.0,
        })
        .unwrap();

        assert!(
            thick.beta > thin.beta,
            "thicker oxide must yield steeper Weibull slope beta: {} vs {}",
            thick.beta,
            thin.beta
        );

        let higher_v = lab::run_weibull_lab(&lab::WeibullLabRequest {
            seed: 42,
            seed_hex: None,
            dielectric: "sio2".to_owned(),
            t_ox_nm: 3.0,
            lateral_cells: 6,
            voltage_v: 4.6,
            temperature_k: 350.0,
            samples: 32,
            mode: "percolation".to_owned(),
            dbm_eta: 1.5,
            c_par_ff: 25.0,
            i_compliance_ua: 100.0,
        })
        .unwrap();

        let lower_v = lab::run_weibull_lab(&lab::WeibullLabRequest {
            seed: 42,
            seed_hex: None,
            dielectric: "sio2".to_owned(),
            t_ox_nm: 3.0,
            lateral_cells: 6,
            voltage_v: 3.8,
            temperature_k: 350.0,
            samples: 32,
            mode: "percolation".to_owned(),
            dbm_eta: 1.5,
            c_par_ff: 25.0,
            i_compliance_ua: 100.0,
        })
        .unwrap();

        assert!(
            higher_v.eta_s < lower_v.eta_s,
            "higher stress voltage must shorten Weibull scale eta: {} vs {}",
            higher_v.eta_s,
            lower_v.eta_s
        );
    }
}

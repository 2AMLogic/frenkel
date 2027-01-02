//! Polarity comparison fixtures shared with the well survey (#936).
//! Sources and assumptions in `docs/validation/polarity-stack-data.md`.

use frenkel::conduction::ConductionLayer;
use frenkel::fields::Layer;
use frenkel::parameter::Source;

/// A layer of `nm` nm with relative permittivity `eps`, barrier `phi` eV and
/// mass `m` m0.
pub fn layer(nm: f64, eps: f64, phi: f64, m: f64) -> ConductionLayer {
    ConductionLayer::from_ev(
        Layer::new(nm * 1e-9, eps),
        phi,
        Source::Assumed,
        m,
        Source::Assumed,
    )
    .unwrap()
}

/// Three layers of different barrier, mass and permittivity.
pub fn three_layer() -> Vec<ConductionLayer> {
    vec![
        layer(3.0, 7.0, 3.5, 0.5),
        layer(2.0, 20.0, 1.0, 0.3),
        layer(1.0, 3.9, 0.5, 0.3),
    ]
}

/// Energy window of both Casperson comparisons, in `k_B T` (#544).
///
/// Measured, not assumed. The default 40 is *not* converged for the HfO2
/// stack: raising the window to 80 moves the applied-bias ratio at d = 1.6 eV
/// by 15 % (0.769 to 0.884), because that fit drives its two branches at
/// unequal acting bias and the low-`|V_eff|` branch reaches 3.9 V, where the
/// 40 kT cut-off (1.03 eV at 300 K) truncates the supply below the 1.5 eV
/// HfO2 face barrier. All 18 recorded values are identical to six significant
/// figures at 80, 120, 240 and 480 kT, so this is converged with margin; 120
/// is #521's converged value. The Si3N4 stack is already converged at 40.
///
/// `docs/validation/polarity-stack-data.md` records the comparison. Setting
/// it through `with_quadrature` also pins these numbers against a change
/// to `DirectTunnelling::new`'s default window (#521, PR #522).
pub const CASPERSON_WINDOW_KT: f64 = 120.0;

pub fn casperson_stack(nm: f64, layers: [(f64, f64); 3]) -> Vec<ConductionLayer> {
    layers
        .iter()
        .map(|&(eps, phi)| layer(nm, eps, phi, 0.3))
        .collect()
}

/// The Casperson stacks with the Al2O3 layer split in two (#460).
pub fn split_al2o3(nm: f64, outer: (f64, f64), d: f64) -> Vec<ConductionLayer> {
    let (eps, phi) = outer;
    vec![
        layer(nm, eps, phi, 0.3),
        layer(nm / 2.0, 9.0, 2.8 + d / 2.0, 0.3),
        layer(nm / 2.0, 9.0, 2.8 - d / 2.0, 0.3),
        layer(nm, eps, phi, 0.3),
    ]
}

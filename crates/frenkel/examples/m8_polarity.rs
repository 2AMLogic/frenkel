//! Breakdown of an asymmetric two-layer stack for both signs of the voltage.
//!
//! ```text
//! cargo run --example m8_polarity
//! ```
//!
//! The conduction solve (`StackIv::injection`) gives the cathode flux and the
//! energy delivered at each layer's anode-side interface; the
//! polarity-dependent law `InjectionEnergy` turns them into a per-cell rate,
//! and `frenkel::stack` runs the weakest-link Monte Carlo. Prints, per sign,
//! the flux, the energies, the rates and the median breakdown time and the
//! failing layer. The geometry, barriers and masses are illustrative
//! (`Source::Assumed`), not material data; the law's constants are
//! `HydrogenRelease`'s (`docs/data-provenance.md`) and the use of an interface
//! energy for the layer behind it is `unverified`
//! (`docs/design/m2-kinetics.md`, section 6).

use frenkel::conduction::stack::{SeriesCircuit, StackIv, StackState};
use frenkel::conduction::{Conduction, ConductionLayer, DirectTunnelling};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE};
use frenkel::fields::Layer;
use frenkel::kinetics::injection_energy::InjectionEnergy;
use frenkel::kinetics::{Drive, GenerationRate};
use frenkel::lattice::NeighbourRule;
use frenkel::parameter::{Parameter, Source};
use frenkel::stack::{self, Stack, StackLayer};
use frenkel::testing::lattice_with;

fn main() {
    let q = ELEMENTARY_CHARGE.value();
    let p = |v, u| Parameter::new(v, u, Source::Assumed, None);
    let layer = |eps, phi_ev, m| {
        ConductionLayer::from_ev(
            Layer::new(2e-9, eps),
            phi_ev,
            Source::Assumed,
            m,
            Source::Assumed,
        )
        .unwrap()
    };
    let layers = vec![layer(3.9, 3.0, 0.5), layer(20.0, 1.5, 0.3)];
    let whole = lattice_with(1e-9, 4, 4).unwrap();
    let dt = DirectTunnelling::new(p(5.0 * q, "J"), p(ELECTRON_MASS.value(), "kg")).unwrap();
    let mechanisms: Vec<Box<dyn Conduction>> = vec![Box::new(dt)];
    let circuit = SeriesCircuit::new(p(0.0, "ohm"), p(0.0, "S")).unwrap();
    let iv = StackIv::new(layers, whole, mechanisms, 413.15, circuit).unwrap();

    let sl = |eps_r| StackLayer {
        lattice: lattice_with(1e-9, 4, 2).unwrap(),
        eps_r,
    };
    let stack_layers = [sl(3.9), sl(20.0)];
    let law = InjectionEnergy::new();
    let laws: [&dyn GenerationRate; 2] = [&law, &law];
    let fresh = StackState {
        defects: &[],
        spot: None,
    };

    println!("V [V], flux [1/(m^2 s)], energy L0/L1 [eV], rate L0/L1 [1/s], median t_BD [s], failing layer counts L0/L1");
    for v in [2.0, -2.0] {
        let inj = iv.injection(&fresh, v).unwrap();
        let rates: Vec<f64> = inj
            .layer_energy
            .iter()
            .map(|&e| {
                law.rate(
                    &Drive::new(413.15)
                        .with_carrier_energy(e)
                        .with_injected_flux(inj.flux),
                )
            })
            .collect();
        let st = Stack::new(
            &stack_layers,
            NeighbourRule::Face,
            &laws,
            v,
            413.15,
            f64::INFINITY,
        )
        .unwrap()
        .with_injection(inj.flux, &inj.layer_energy)
        .unwrap();
        let samples = stack::run(&st, 1, 0, 64).unwrap();
        let mut t: Vec<f64> = samples.iter().filter_map(|s| s.t_bd).collect();
        t.sort_by(f64::total_cmp);
        let median = t.get(t.len() / 2).copied();
        let mut counts = [0_u32; 2];
        for s in &samples {
            if let Some(l) = s.layer {
                counts[l] += 1;
            }
        }
        println!(
            "{v:+.1}, {:.3e}, {:.3}/{:.3}, {:.3e}/{:.3e}, {median:?}, {}/{}",
            inj.flux,
            inj.layer_energy[0] / q,
            inj.layer_energy[1] / q,
            rates[0],
            rates[1],
            counts[0],
            counts[1]
        );
    }
}

# frenkel-wasm

WebAssembly front end for `frenkel`, linking `crates/frenkel` with `default-features = false` (`#![forbid(unsafe_code)]`, `< 250 KB` raw `.wasm`) to drive:

1. **`OxideGameSession` (`MODE 01 // OXIDE HERO`):** Real-time 60 fps MOS gate-oxide pinch survival game across `SiO2`, `SiON`, `Al2O3`, and `HfO2 / SiO2` high-$\kappa$ stacks, powered by `frenkel::fields`, `frenkel::kinetics::thermochemical_e`, `frenkel::conduction::direct_tunnelling`, `frenkel::percolation::Detector`, `frenkel::conduction::qpc`, and `frenkel::thermal::LumpedSpot`.
2. **`run_weibull_lab` (`MODE 02 // WEIBULL & TDDB LAB`):** Seeded Monte Carlo 3-D percolation and 3-D Laplace field-enhanced DBM ensemble runner with right-censored / complete Weibull MLE + Wilks 95 % profile-likelihood confidence bounds (`frenkel::stats::weibull`).

## Building & Testing

Requires `rustup target add wasm32-unknown-unknown` and `wasm-bindgen = 0.2.130`:

```bash
crates/frenkel-wasm/build.sh nodejs /tmp/frenkel-wasm-node
FRENKEL_WASM_PKG=/tmp/frenkel-wasm-node node --test crates/frenkel-wasm/tests/node/*.test.mjs
```

# Changelog

All notable changes to this project are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/).

## [Unreleased]

### Added

- `frenkel::fields`: the 1-D multilayer stack solver (per-layer field and
  voltage drop, interface fields, capacitance per area, optional interface
  sheet charge), with the shared `Layer` type.
- Cargo workspace with the `frenkel` library (`#![forbid(unsafe_code)]`) and
  the `frenkel-cli` binary, a pinned toolchain and an MSRV.
- CI: fmt, clippy, test, doc, MSRV, `cargo deny` (licenses and sources) and a
  clean-room job that fails on copyleft license notices.
- `frenkel::rng`: reproducible streams keyed on `(seed, sample, cell)`, taken
  from `lindhard::rng` by a pinned commit (`docs/architecture.md`), and
  `frenkel::testing`, a helper asserting bit-identical output on 1, 2 and 8
  threads.
- CI: the clean-room job also fails on committed COMSOL text-export headers
  (third-party simulator output).
- `frenkel::stats::weibull`: maximum-likelihood Weibull fit with right
  censoring and 95 % profile-likelihood bounds on `β` and `η`, Weibull-plot
  positions (Benard, Johnson) written as CSV, and weakest-link area scaling;
  method and sample-size note in `docs/weibull-statistics.md`.
- `frenkel::parameter`: `Parameter`, a value carrying its unit, source
  (citation, formula or `Assumed`) and standard uncertainty, and
  `frenkel::constants` (`k_B`, `q`, `ħ`, `m0`, `ε0` from CODATA 2022, values
  via `lindhard::constants`). `docs/architecture.md` gains the crate layout,
  the M1 to M5 module plan and the parallelism model; `docs/data-provenance.md`
  gains its rules, a Notes column and one row per constant.
- `frenkel::conduction`: the M4 conduction interface. `ConductionLayer` (a
  `fields::Layer` plus barrier offset and effective mass as `Parameter`s), the
  exactly piecewise-linear electron potential profile `PotentialProfile` built
  from a `fields::StackSolution`, `ColumnDefect`, and the `Conduction` trait
  (current density of one column from profile, defects and temperature).
- M4 pre-breakdown mechanisms implementing `Conduction`:
  `conduction::FowlerNordheim` (closed form, triangular-barrier regime
  check), `conduction::DirectTunnelling` (WKB transmission summed over the
  profile's layers with the Tsu–Esaki supply function) and
  `conduction::PooleFrenkel` (with an explicit Coulomb-centre or Schottky
  lowering switch). `ConductionError` gains `OutsideRegime` and
  `InvalidParameter`. Tests cover the published trend shapes, the direct to
  Fowler–Nordheim crossover, both bias polarities, and WKB against an exact
  Airy-function transmission (within a factor of 4 in deep tunnelling).

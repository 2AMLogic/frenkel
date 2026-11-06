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

# Changelog

All notable changes to this project are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/).

## [Unreleased]

### Added

- Cargo workspace with the `frenkel` library (`#![forbid(unsafe_code)]`) and
  the `frenkel-cli` binary, a pinned toolchain and an MSRV.
- CI: fmt, clippy, test, doc, MSRV, `cargo deny` (licenses and sources) and a
  clean-room job that fails on copyleft license notices.
- `frenkel::rng`: reproducible streams keyed on `(seed, sample, cell)`, taken
  from `lindhard::rng` by a pinned commit (`docs/architecture.md`), and
  `frenkel::testing`, a helper asserting bit-identical output on 1, 2 and 8
  threads.

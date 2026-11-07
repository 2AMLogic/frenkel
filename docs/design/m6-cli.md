# M6 design note: the command-line front end

Status: written for issue #211 (first M6 slice). Roadmap: `docs/roadmap.md`,
milestone M6. Python bindings, the release workflow, the validation suite and
the `[rate_law]`, `[stress]`, `[integrator]` and `[stack]` sections (#216) are
later slices.

`frenkel-cli run input.toml` reads a versioned TOML file, runs the sections
present on the library, and writes `summary.json` and `samples.csv`. This
slice runs the M1 sections: `[lattice]` + `[percolation]` and `[weibull]`.
Each decision below has one choice and a `Rejected:` line.

## Input contract (`schema_version = 1`)

The meanings and units below are frozen for version 1. Every number is SI.
A number is a bare value or `{ value = ..., uncertainty = ... }`.

| Key | Type / unit | Meaning |
|---|---|---|
| `schema_version` | integer, required | Must be `1`. |
| `[lattice].a0` | number, m, optional | Cell edge. Default: `frenkel::validation::SWEEP_A0`, 1 nm, `assumed`. |
| `[lattice].area` | number, m^2 | Area `A`; `sqrt(A)/a0` must be an integer. |
| `[lattice].thickness` | number, m | Thickness `t_ox`; `t_ox/a0` must be an integer. |
| `[lattice].neighbour_rule` | `face` (default), `face_edge`, `face_edge_corner` | `frenkel::lattice::NeighbourRule`. |
| `[percolation].seed` | integer, 0 to 2^63-1 | Random seed (a TOML integer is an `i64`). |
| `[percolation].samples` | integer, at least 1 | Number of samples. |
| `[percolation].first_sample` | integer, default 0 | Index of the first sample. |
| `[weibull].samples` | array of positive numbers | Your data, in the unit of `quantity`. |
| `[weibull].censored` | array of booleans, same length | `true`: stopped before breakdown. Default none. |
| `[weibull].quantity` | `t_BD` (s, default), `Q_BD` (C/m^2), `N_BD` (m^-3) | What `samples` are. |

`[lattice]` and `[percolation]` go together. A `[weibull]` without `samples`
fits the `N_BD` of the percolation run; with `samples` it fits your data and
cannot be combined with `[percolation]` (the CSV has one table, one row per
sample, so it cannot hold both). A run needs at least one of `[percolation]`
and `[weibull]`. A thread count is not an input key: `--threads N` sets only
the rayon pool size and cannot change results.

### Versioning policy

New optional keys and sections may be added without a bump. A key whose
meaning, unit or default changes needs a new `schema_version`, and a build
supports every version it lists. A missing or unsupported version is an
error that names the supported versions. Unknown keys are rejected
(`deny_unknown_fields`), so a typo never silently changes a run, and a
section from a later slice is an error until its slice lands. Rejected:
accepting and ignoring unknown keys (a typo would run a different model).

## Output

`summary.json` has the frenkel version, the schema version, `parameters`, and
a block per section run. `samples.csv` has a header and one row per sample.
Columns a section does not produce are absent, not blank.

- Percolation: `sample,defects,N_BD`. `defects` is `k`; every percolation
  sample breaks down, so none is censored. `t_BD` and `Q_BD` need the M2
  sections (#216) and appear when those land.
- Weibull of your data: `sample,<quantity>,censored`. A sample stopped before
  breakdown is a row with `censored` = `true`, never dropped or blanked.

Floats are written shortest-round-trip (serde_json in the JSON, `{:e}` in the
CSV), never fixed-precision, so a reader gets the same bits back. The tests
compare the CSV values with the library's `N_BD` by `f64::to_bits`.

## Provenance of input values

Every parameter read from the input, or filled from a library default, is in
`parameters` with `name`, `value`, `unit`, `uncertainty` (or `null`) and
`source`: `user`, `citation`, `formula` or `assumed`. A citation or formula
also has `reference`. A default keeps the source the library gave it (today
`a0` is `assumed`).

Decision: `frenkel::parameter::Source` is left unchanged, and the CLI report
layer carries its own `Origin` enum with the extra `user` value. A
`Source::Citation(&'static str)` shape is a library-wide invariant, and a
runtime string cannot be a `&'static str` without leaking. Inside the library
a user number is a `Parameter` marked `Assumed`; the report says `user`.
Rejected: a `Source::User` variant now (it changes a type used by every model
and by the provenance-table test). File it separately if wanted.

## Crates

`serde` (derive), `serde_json` and `toml` 1.2, as direct dependencies of
`frenkel-cli`. They are already in `Cargo.lock` through the pinned geode-fem
at the same versions, so the lock gains no new package. Their licences are
`MIT OR Apache-2.0` (`winnow`, `zmij`: MIT; `ryu`: `Apache-2.0 OR BSL-1.0`),
all on the `deny.toml` list, and the highest `rust-version` among them, 1.85,
is below the workspace MSRV of 1.96. CI's `deny` job runs
`cargo deny check licenses sources`. Rejected: `clap` (one subcommand is
parsed by hand; revisit when more land) and `csv` (the writer is 30 lines and
the format is fixed).

## Error reporting

One `CliError` enum with a `Display` message per variant. `main` prints
`error: <message>` to stderr and exits 1; a usage error also prints the usage
line. The TOML parser's message carries the line, column, key and the
offending source line, which is the key path a user needs. Messages are
asserted in tests. Rejected: `anyhow` everywhere (error text would not be
stable enough to test).

## Determinism

`percolation::run` returns results in sample order and nothing is reduced in
parallel (`docs/architecture.md`, "Parallelism model"). The CLI's means are
sequential sums in that order. The tests check that the CLI output text is
identical on 1, 2 and 8 threads (`frenkel::testing::on_threads`) and equal to
the library's `N_BD` bit for bit. The Weibull fit draws no random numbers; its
`beta` and `eta` are checked equal to `stats::weibull::fit` by `f64::to_bits`.

# Using frenkel

How to build frenkel from source, run each of the committed examples, and get
the validation report. This is the user-facing counterpart of
[`design/m6-cli.md`](design/m6-cli.md), which is the schema and behaviour
contract: when the two disagree, the design note is right and this page is a
bug.

**What the numbers here mean.** frenkel implements published physics, and the
committed examples are *illustrative inputs*, not measurements. Every example's
leading comment says so, and several of the library's defaults are marked
`assumed` (they appear in each run's `summary.json` under `parameters`, each
with its `source`). In particular, every example that *computes* a time to
breakdown reports `time_calibrated = false`: the rate law's `lambda_ref` is an
`assumed` default, so **absolute `t_BD` and `Q_BD` carry no calibration and
only ratios between conditions mean anything**. (The examples that instead
*fit* breakdown data you supply carry no such flag — the calibration of that
data is yours.) Read an example's output as a demonstration that the pipeline
runs, not as a prediction about a device.

**Status.** Pre-alpha; no interface is stable. There is no release artifact and
no package on any registry yet, so building from source is the only way to
install (the release workflow is tracked separately). The roadmap and the open
clause of each milestone are in [`roadmap.md`](roadmap.md).

## Contents

- [Build from source](#build-from-source)
- [`run`: one input, one report](#run-one-input-one-report)
- [`sweep`: a grid of runs](#sweep-a-grid-of-runs)
- [`validate`: the validation report](#validate-the-validation-report)
- [The examples](#the-examples)
- [Python](#python)
- [Large lattices: huge pages](#large-lattices-huge-pages)

## Build from source

You need a Rust toolchain and network access to two git dependencies.

- **Toolchain.** `rust-toolchain.toml` pins channel **1.99.0** (with `rustfmt`
  and `clippy`). If you use `rustup`, it installs that channel on the first
  cargo command in the repository, so you do not have to select it yourself.
  This is a different number from the workspace's **MSRV of 1.96**
  (`rust-version` in the root `Cargo.toml`), which is the oldest compiler the
  workspace is built against in CI. Build with the pin unless you are
  deliberately testing the MSRV.
- **Network.** Two dependencies are pinned by git revision rather than taken
  from a registry: `lindhard` (<https://github.com/2AMLogic/lindhard>, the
  random-number streams and physical constants) and `geode-core`
  (<https://github.com/rjwalters/geode-fem>, the electrostatic solve). Cargo
  clones both on the first build, so that build needs to reach GitHub. Both are
  public.

```sh
git clone https://github.com/2AMLogic/frenkel
cd frenkel
cargo build --release --locked -p frenkel-cli
```

`--locked` builds the exact dependency graph in `Cargo.lock`, which is what CI
builds; drop it only if you mean to update dependencies. The binary lands at
`target/release/frenkel-cli`.

The commands below are written as `cargo run`, so they work from a checkout
with no further setup:

```sh
cargo run --release -p frenkel-cli -- --version
```

Everything after `--` is passed to the binary. To use the built binary
directly, replace `cargo run --release -p frenkel-cli --` with
`target/release/frenkel-cli` and the commands are otherwise identical. Paths
such as `examples/percolation.toml` are relative to the repository root, so run
these from there.

The subcommands, verbatim from the binary's own usage string:

```
frenkel-cli run <input.toml> [-o DIR] [--threads N]
frenkel-cli sweep <sweep.toml> -o DIR [--threads N]
frenkel-cli sweep --from-manifest DIR/manifest.json -o NEW_DIR [--threads N]
frenkel-cli validate [-o DIR] [--threads N] [--format md|json]
frenkel-cli --version
```

`--threads N` sets the worker count. It never changes a result: every random
draw comes from a counter-based stream keyed on `(seed, index)`, so a run is
bit-identical on 1 thread or 64. Use it to trade cores for wall time, not to
change an answer.

## `run`: one input, one report

`run` takes one TOML input file, runs whichever sections it contains, and
writes a report into `-o DIR` (default: the current directory).

```sh
cargo run --release -p frenkel-cli -- run examples/percolation.toml -o /tmp/percolation
```

It writes:

- **`summary.json`** — the frenkel version, the input's `schema_version`, a
  `parameters` list (every value the run used, with its unit and its `source`:
  `user` for a value you supplied, `assumed` for an unsourced default or
  population parameter, or for the spacing spread of a gap), and one
  block per section that ran. For `examples/percolation.toml` those blocks are
  `percolation` (cell counts, mean defects at breakdown, mean `N_BD`) and
  `weibull` (the fit of `N_BD`: `beta`, `eta`, their 95 % bounds, and the log
  likelihood).
- **`samples.csv`** — a header and one row per sample. For this input the
  columns are `sample,defects,N_BD`. An input whose sections produce no
  per-sample rows writes no `samples.csv` at all; of the examples below,
  `circuit.toml`, `circuit_coupled.toml`, `low_tail_splitting.toml`,
  `projection.toml`, `projection_profile.toml`, `rating.toml`,
  `stack.toml` and `stack_coaxial.toml` write only `summary.json`.
- **`grown.csv`** is optional. In `examples/growth.toml`, `save_paths = 3`
  records each cell added to the first three paths in growth order.

Columns a section does not produce are absent rather than blank, and a sample
stopped before breakdown is a row with `censored = true` rather than a dropped
row. The full output contract, column by column, is
[`design/m6-cli.md`](design/m6-cli.md), "Output"; the input contract — every
key, its unit and its meaning — is the table in the same file under "Input
contract".

### Layers from a structure file

`[stack]` and `[stack_mc]` can read their layers from a JSON structure file in
place of `layers`:

```json
{
  "format_version": 1, "length_unit_m": 1e-9, "entry_face": "top",
  "lattice_constant": 0.5, "lateral_extent": 4,
  "layers": [
    {"name": "il", "thickness": 1, "eps_r": [3.9, 0]},
    {"name": "hk", "thickness": 2, "material": {"key": "HfO2", "phase": "unspecified"}}
  ]
}
```

```toml
schema_version = 1

[stack]
voltage = 1.0             # V, on the electrode at the file's top layer
structure = "stack.json"  # relative to this input file
```

The file lists layers bottom to top; the run orders them from the `voltage`
electrode, which is the **top** of the file. `[stack_mc]` also needs
`lattice_constant` and `lateral_extent`, and takes per-layer settings by name
in `[stack_mc.layer_settings.<name>]`. Quote a name containing a period in
both the table header (e.g. `[stack_mc.layer_settings."high.k".rate_law]`)
and a sweep axis, for example
`key = 'stack_mc.layer_settings."high.k".rate_law.lambda_ref'`.
The full rules, including when a layer needs an inline `eps_r`, are in
[`design/m6-cli.md`](design/m6-cli.md),
"Structure files".

### Voltage rating

A `[rating]` section answers: what is the largest bias this budget may carry
on this area at this failure fraction, under each of four rate laws? It takes
a reference failure point and a budget, and optionally the uncertainty of the
reference fraction and of the power-law exponent:

```sh
cargo run --release -p frenkel-cli -- run examples/rating.toml -o /tmp/rating
```

The oxide is fixed at 2.67 nm and 413.15 K. The keys, the budget form, the
held-segment restriction on an exponent uncertainty, and the difference
between the parameter interval and the sourced alternatives are in
[`design/m6-cli.md`](design/m6-cli.md), "`[rating]`".

### Constant current

`stress.mode = "constant_current"` holds `stress.current` (A) fixed and solves
for the voltage, up to `stress.v_max`, through the film and mechanisms of
`[stress.conduction]`
([`examples/constant_current.toml`](../examples/constant_current.toml)).
This is the usual way `Q_BD` is measured, and it is a different experiment
from constant voltage. The contract is in
[`design/m6-cli.md`](design/m6-cli.md), "`constant_current` (#921)".

### Pulse frequency

A pulsed stress has no frequency dependence unless you ask for it. To turn on
the term of McPherson, *AIP Advances* 13, 055217 (2023), add a table to the
input; in [`examples/pulsed.toml`](../examples/pulsed.toml) that also means
changing the law, since only `thermochemical_e` can apply it:

```toml
[rate_law]
law = "thermochemical_e"
lambda_ref = 1.0          # 1/s, illustrative: absolute times are uncalibrated
E_ref = 1.5e9             # V/m
T_ref = 398.15            # K
dH0 = 3.845e-19           # J
p0 = 1.089e-28            # C m
L = 2.0                   # must be (2 + eps_r) / 3

[stress.frequency_term]   # empty: eps_r = 4, f0 = 1e3 Hz, n = 0.01
# eps_r = 4.0
# f0 = 1.0e3
# n = 0.01
```

`1 / stress.period` must lie between `f0` and 1 GHz. The exponent `n` was
calibrated to the data the paper compares with, so agreement with its
frequency figure is not independent evidence for the model. The full contract
is in [`design/m6-cli.md`](design/m6-cli.md), "`[rate_law]`, `[stress]` and
`[integrator]`".

Any other example runs the same way; substitute its file name. All of them
finish in seconds: the slowest, [`examples/pulsed.toml`](../examples/pulsed.toml),
took about 2 s on eight cores and about 6 s on one when this page was written.

## `sweep`: a grid of runs

`sweep` takes a *sweep file* — a base input plus named axes — expands it to a
grid, runs every point through the same code path as `run`, and collects the
results into one table.

```sh
cargo run --release -p frenkel-cli -- sweep examples/sweep.toml -o /tmp/sweep
```

[`examples/sweep.toml`](../examples/sweep.toml) is the whole schema:
`schema_version`, `base` (the input every run starts from, resolved **relative
to the sweep file's own directory**), and one `[[axis]]` table per axis, each
with a dotted `key` into the base input and the `values` to put there. The
committed file sweeps `stress.voltage` over three values of
`examples/integrator.toml`, so it is three runs and takes well under a second.

It writes into `-o DIR`:

- **`runs/<id>/`** — one directory per grid point, holding exactly the
  files that `run` would have written, including any saved paths. `<id>` is the
  first 12 hex digits of the SHA-256 of that run's resolved input, so it is
  content-addressed: the same input always has the same id.
- **`results.csv`** and **`results.json`** — one row per run: `id`, `index`,
  one column per axis key, and every scalar leaf of that run's `summary.json`.
  This is the table to plot. Note that it collects *summary* leaves, so
  per-sample quantities such as `t_BD` stay in `runs/<id>/samples.csv`; for the
  committed sweep, the medians of those columns are what show the voltage
  acceleration of the rate law (and, per the caveat at the top, their ratios
  are the only part that means anything).
- **`manifest.json`** — the engine version and commit, each run's resolved
  input text and seeds, SHA-256 hashes of its outputs, and wall and CPU times.

Two things follow from the manifest. Re-running the same sweep into the same
`-o DIR` **resumes**: a run whose recorded output hashes still verify is
skipped, so a killed sweep picks up where it stopped.

```sh
cargo run --release -p frenkel-cli -- sweep examples/sweep.toml -o /tmp/sweep
# [1/3] 6f2cd316e5f1 skipped (outputs verified)
```

For a radiation sweep, export paths are relative to the base input file.
The manifest captures each export once. Changing the CSV at the same path
starts a different sweep and requires a new output directory.

And `--from-manifest` **replays** a sweep from the manifest alone — it needs no
sweep file, because the manifest carries each resolved input — and fails if any
output hash differs:

```sh
cargo run --release -p frenkel-cli -- sweep --from-manifest /tmp/sweep/manifest.json -o /tmp/replay
# replay reproduces every recorded output hash
```

## `validate`: the validation report

`validate` takes **no input file**. It runs the library's validation registry
at a CI-sized budget and writes one report:

```sh
cargo run --release -p frenkel-cli -- validate -o /tmp/validation --format md
```

That writes `/tmp/validation/validation-report.md`; `--format json` writes
`validation-report.json` instead, with the same content as data. The command
exits non-zero if any check failed, after writing the report, so you always
have the report to read.

Each row of the report is one check: its `id`, the milestone it belongs to, the
clause being checked, the observed and reference values, the tolerance, the
rule being applied, the verdict, and the `docs/data-provenance.md` row the
reference comes from together with that row's standing. The standing is the
part to read carefully: **a `PASS` on a row whose standing is `assumed` or
`unchecked` is a pass of the check, not of its reference.** Only a `cited` row
is backed by published measured data. The report ends by naming any milestone
with no row yet.

Every tolerance in the report is the same constant the corresponding test
asserts against, so a test and a report row cannot disagree, and the thread
count changes no byte of the report. The design of the registry is
[`design/m6-cli.md`](design/m6-cli.md), "`validate`"; the data provenance rows
are [`data-provenance.md`](data-provenance.md).

### Recovery between pulses

`[recovery]` runs the two-state recovery model of McPherson, *AIP Advances*
13, 055217 (2023), on `[lattice]`, under a pulsed or bipolar oxide field
([`examples/recovery.toml`](../examples/recovery.toml)). Read two things
before using its numbers:

- **The capture rate (`recovery.capture_rate`) has no measured source.** You
  must supply it, and it is reported as `assumed`.
- **The comparison is with the duty identity**, the same model with recovery
  *on* at the constant on field, divided by the duty. It is not a run with
  recovery switched off. In this model recovery shortens life **relative to
  the duty identity** (ratio 0.8114 in the example).

The keys, outputs and refusals are in
[`design/m6-cli.md`](design/m6-cli.md), "`[recovery]`".

## The examples

The inputs under [`examples/`](../examples) use `run` except for the
`sweep` file above. Each file's leading comment names the milestone it
demonstrates and explains its numbers. The table summarizes those comments.

The examples cover milestones M1, M2, M3, M5, M6, M7, M8, M9 and M11.
The `summary.json` sections column names the top-level blocks in each report.

| example | milestone | what the output shows | `summary.json` sections |
|---|---|---|---|
| [`examples/percolation.toml`](../examples/percolation.toml) | M1 | Cell percolation on an 8×8×4 lattice, then a Weibull fit of the critical defect density `N_BD` of those samples. | `percolation`, `weibull` |
| [`examples/weibull.toml`](../examples/weibull.toml) | M1 | A maximum-likelihood Weibull fit of breakdown data you supply, with censored values marked. No simulation: the fit alone. | `weibull` |
| [`examples/mixture.toml`](../examples/mixture.toml) | M11 | A two-mode (intrinsic plus extrinsic) Weibull mixture fit of censored breakdown data you supply, with 95 % bounds and the modes scaled to a ten times larger area (the extrinsic-weight rule is `assumed`). A sample that does not support two modes reports `not_bimodal` and the one-Weibull fit. | `mixture` |
| [`examples/integrator.toml`](../examples/integrator.toml) | M2 | Time to breakdown under constant-voltage stress, by the power-law voltage acceleration of Wu et al. (2002). `time_calibrated = false`. | `integrator` |
| [`examples/radiation_export.toml`](../examples/radiation_export.toml) | M2/M4 | The run of `integrator.toml` started from the radiation-generated defects of a damage export (`[radiation] damage_export` and `film_top_m`). `damage_export` in `summary.json` records the file's SHA-256, its producer and the dose of each layer. | `integrator`, `damage_export` |
| [`examples/radiation_export.csv`](../examples/radiation_export.csv) | M4 | Not a `run` input: the hand-written `# damage export v2` file that `radiation_export.toml` reads, a uniform 10 Gy. | — |
| [`examples/stack.toml`](../examples/stack.toml) | M3 | The field in each layer of a planar two-layer stack, solved in 1-D from continuity of the normal displacement field. One solve, no samples. | `stack` |
| [`examples/stack_coaxial.toml`](../examples/stack_coaxial.toml) | M3 | The same two layers as concentric shells around an inner electrode (`geometry = "coaxial_cylindrical"`, `r_inner` in metres): the field falls as `1 / r` through each shell and the capacitance is per unit axial length. One solve, no samples. | `stack` |
| [`examples/circuit.toml`](../examples/circuit.toml) | M5/M6 | A breakdown spot grown through a current limit (compliance), reported at the stop of its growth. The lower the limit, the higher the final spot resistance. | `circuit` |
| [`examples/circuit_coupled.toml`](../examples/circuit_coupled.toml) | M5/M6 | A current-limited spot on the QPC branch with `spot_law = "coupled"`. Reports its final conductance and the median ensemble member's current at two read voltages. | `circuit` |
| [`examples/network.toml`](../examples/network.toml) | M4/M6 | Time to breakdown of a sample on a supply line shared with other conducting elements: the integrator runs at the voltage the line delivers. `network` gives the node voltages and currents. | `network`, `integrator` |
| [`examples/growth.toml`](../examples/growth.toml) | M7 | Paths grow from a needle towards two electrodes. Compare `growth.touched.left.probability` and `growth.touched.right.probability` and trace the first three paths in `grown.csv`. | `growth` |
| [`examples/rating.toml`](../examples/rating.toml) | M2/M11 | The maximum held bias for a ten-year budget under each of four laws, with the interval from a declared reference-fraction and exponent uncertainty. A synthetic reference, reported as `assumed`. | `rating` |
| [`examples/constant_current.toml`](../examples/constant_current.toml) | M2 | Time and charge to breakdown under constant-current stress: the current is held fixed and the voltage solved for at every defect event. `samples.csv` gives the voltage at breakdown, `V_BD`. `time_calibrated = false`. | `integrator` |
| [`examples/pulsed.toml`](../examples/pulsed.toml) | M8 | Time to breakdown under a unipolar pulsed stress: `v_on` for `duty × period` of each period, `v_off` for the rest, until `horizon`. `time_calibrated = false`. | `integrator` |
| [`examples/population.toml`](../examples/population.toml) | M6/M8 | Failure fractions at four times for intrinsic and extrinsic samples under constant voltage. The CSV gives each sample's thickness ratio, realised area ratio, edge field factor and extrinsic flag. | `integrator`, `population` |
| [`examples/stack_mc.toml`](../examples/stack_mc.toml) | M8 | Breakdown of a two-layer stack at constant voltage: each layer runs its own Monte Carlo under its own field, and the stack breaks down when its first layer does. `samples.csv` says which layer that was. | `stack_mc` |
| [`examples/gap.toml`](../examples/gap.toml) | M8 | Breakdown across a lateral gap between neighbouring lines at constant voltage, with the spacing of each tile drawn from an `assumed` Gaussian. `samples.csv` says which tile broke down first, and `gap.weibull` fits the characteristic life `t_63` (`eta`) and slope (`beta`) of the `t_BD`, or says why the sample has no fit. `gap.time_calibrated = false`. | `gap` |
| [`examples/gap_sqrt_e.toml`](../examples/gap_sqrt_e.toml) | M8 | The same lateral gap under the square-root-E law (`rate_law.law = "sqrt_e"`; `impact_damage` is the other field-driven choice). `gap.out_of_range` lists drives outside the range of the cited paper data. `gap.time_calibrated = false`. | `gap` |
| [`examples/stack_mc_polarity.toml`](../examples/stack_mc_polarity.toml) | M8 + M6 | The polarity-dependent breakdown of an asymmetric stack, through the conduction solve: one call gives the current density, each layer's field and the carrier energy, and the injection-energy law turns them into a rate. Flip the sign of `voltage` to swap cathode and anode. | `stack_mc` |
| [`examples/recovery.toml`](../examples/recovery.toml) | M9 | Lifetime under a pulsed field with recovery between pulses, and its ratio to the duty identity (the same model, recovery on, at the constant on field, divided by the duty): 0.8114. The capture rate is `assumed`. | `recovery` |
| [`examples/schedule.toml`](../examples/schedule.toml) | M9 | A piecewise-constant stress schedule — a train of high-voltage pulses, then a long dwell at a lower voltage — with the failure fraction reported at the end of every segment. | `integrator` |
| [`examples/schedule_reversed.toml`](../examples/schedule_reversed.toml) | M9 | The same two stresses as `schedule.toml` in the other order, so the two together show whether the order matters for the law in use. | `integrator` |
| [`examples/closed_loop.toml`](../examples/closed_loop.toml) | M9 | Closed-loop pulsed stress: pulse, read the current at a low bias, stop or step the voltage, repeat. Reports pulses to detection, the undetected fraction with its 95 % Wilson interval, and the energy delivered. | `circuit`, `closed_loop` |
| [`examples/low_tail.toml`](../examples/low_tail.toml) | M1/M11 | The failure probability of a small device at a stated time and area, extrapolated from the Weibull fit of your own data by weakest-link area scaling. | `weibull`, `low_tail` |
| [`examples/low_tail_splitting.toml`](../examples/low_tail_splitting.toml) | M11 | The same low-tail probability by multilevel splitting instead of the analytic route, on a case whose exact value is known: 64 / C(256, 4) = 3.66e-7. | `low_tail` |
| [`examples/low_tail_uncertainty.toml`](../examples/low_tail_uncertainty.toml) | M11 | The low-tail probability of `low_tail.toml` with the uncertainty of the extension slope stated: sampling, parameter and combined intervals, the dominant input, and the sensitivity rows. | `weibull`, `low_tail` |
| [`examples/model_selection.toml`](../examples/model_selection.toml) | M11 | Compares four rate laws by AIC and BIC using censored lifetimes at three stress voltages. `model_selection.csv` gives one row per law and flags every law tied for the lowest AIC. | `model_selection` |
| [`examples/projection.toml`](../examples/projection.toml) | M11 | Projected life at a use voltage from right-censored data at three stress voltages, with four fits, their spread and maximum use voltages. | `projection` |
| [`examples/projection_profile.toml`](../examples/projection_profile.toml) | M11 | The same data under a duty-cycled voltage profile: projected life and how far the profile's voltages can be scaled together to meet a target life. | `projection` |
| [`examples/sweep.toml`](../examples/sweep.toml) | M6 | Not a `run` input: the `sweep` file used above, sweeping `stress.voltage` over three values of `examples/integrator.toml`. | — (writes `results.csv`) |

To compare projected lives at 10% cumulative failure, run

```sh
cargo run --release -p frenkel-cli -- run examples/projection.toml -o /tmp/projection
```

Read `projection.statement` in `/tmp/projection/summary.json`. At 3.0 V it
gives the best fit's life in hours and the range across candidate laws.
Change `use_voltage` to 1.0 V and rerun to see how far the candidates
diverge outside the tested range. The CLI prints a warning and reports
each candidate's life and the ratio of the longest to the shortest.
`frenkel.run` in Python prints no such warning; check whether
`statement.kind` is `disagree`.
These synthetic times illustrate extrapolation and carry no calibration.

For a duty-cycled use, replace the `use_voltage` line with a profile:

```toml
levels = [{ voltage = 3.0, fraction = 0.25 }, { voltage = 0.0, fraction = 0.75 }]
period = 0.01   # optional, in the unit of `times` (hours here)
```

Voltages are in V, fractions sum to 1, and 0 V is an off state.
`target_life` is optional. In Python the same keys go in the dictionary
given to `frenkel.run`. `projection.laws[*].life` is then the life under the
profile, assuming additive damage with no recovery. With a `period`,
`period_average_bound` is the most that the position within a partial cycle
can move that life, as a fraction of it. For the keys, output fields and
refusals (including non-finite results) see the
[projection section of the M6 note](design/m6-cli.md#projection-m11-830).

To ask how far a profile's voltages can be scaled together to meet a target
life, give `target_life` with `levels`, as
[`examples/projection_profile.toml`](../examples/projection_profile.toml) does:

```sh
cargo run --release -p frenkel-cli -- run examples/projection_profile.toml -o /tmp/profile
```

Each entry of `projection.laws` then has `max_voltage`: `limit` is the peak
active voltage in volts and `scale` the dimensionless factor on every
supplied voltage, at unchanged duty fractions. Where there is no limit it has
`no_limit` instead (`bracket_top`, `bracket_bottom` or `not_decreasing`).
Every law is reported; `candidate` marks those the data do not reject. The
solve uses the period-average point estimate under additive damage with no
recovery. It applies neither the fit interval nor the period bound:
`period_average_bound` still belongs to the forward `life` at the supplied
levels.

Every `run` input in this table is also exercised by the test suite
(including `crates/frenkel-cli/tests/examples.rs`, `growth.rs`,
`population.rs`, `projection.rs` and `radiation_export.rs`), and
`crates/frenkel-cli/tests/usage_guide.rs` fails if a file is added to
`examples/` without a row here, or if a row here names a file that does not
exist.

## Python

The Python bindings expose the same three entry points over the same input
format. They are built from source with
[maturin](https://www.maturin.rs/); there is no wheel on PyPI yet.

```sh
python3 -m venv .venv && . .venv/bin/activate
pip install 'maturin>=1.7,<2'
cd crates/frenkel-py && maturin develop
```

That builds the extension module and installs it into the active virtual
environment as `frenkel` (`requires-python = ">=3.9"`). Details are in
[`../crates/frenkel-py/README.md`](../crates/frenkel-py/README.md).

Three functions are registered:

```python
frenkel.run(input, threads=None)
# -> {"summary": {...}, "samples": {...}}

frenkel.sweep(spec=None, out_dir=None, threads=None, from_manifest=None)
# -> (table, manifest)

frenkel.validate(format="markdown", threads=None)
# -> {"text": str, "failed": int}
```

`run` takes either a TOML string or a dict in the same shape, and returns a
dict with `summary` (what `summary.json` holds) and `samples` (the columns of
`samples.csv`, as lists). When you request growth paths, `grown` contains
the columns of `grown.csv` in the same format. All results stay in memory.

```python
import frenkel

out = frenkel.run(open("examples/percolation.toml").read())
print(out["summary"]["weibull"]["beta"], out["summary"]["weibull"]["eta"])
print(len(out["samples"]["N_BD"]))
```

`sweep` writes the same directory `frenkel-cli sweep` does and returns
`(table, manifest)` read back from it, so `out_dir` is required in practice —
omitting it raises `sweep needs out_dir`. Pass `spec` for a new sweep or
`from_manifest` for a replay, never both.

**One difference from the CLI:** in `frenkel.sweep`, `base` is resolved
relative to the **process's current directory**, not relative to a sweep file,
because `spec` is passed as text and has no directory of its own. So give
`base` as a path from wherever Python is running — from the repository root,
that is `examples/integrator.toml`:

```python
import frenkel

spec = """
schema_version = 1
base = "examples/integrator.toml"

[[axis]]
key = "stress.voltage"
values = [4.0, 4.5, 5.0]
"""
table, manifest = frenkel.sweep(spec=spec, out_dir="/tmp/sweep-py")
print(table["stress.voltage"], manifest["engine"]["version"])
```

`threads` behaves as `--threads` does, and changes no result. The binding's
contract is [`design/m6-cli.md`](design/m6-cli.md), "Python bindings".
`frenkel.validate` runs the validation registry at the same CI-sized budget as
`frenkel-cli validate` and returns `{"text": str, "failed": int}`. `format` is
`"markdown"` or `"json"`, and `text` is byte-identical to the report the command
line writes for the same build. **A failing check is not an exception**: the
command line writes the report to disk before it exits non-zero, and this
function has nowhere to write it, so the verdict comes back in the report
instead. Treat `failed > 0` as a failing run:

```python
import frenkel

r = frenkel.validate(format="json")
if r["failed"]:
    raise SystemExit(r["text"])
```

## Large lattices: huge pages

On a lattice of tens of millions of cells the percolation detector spends most
of its time waiting for memory, and a good part of that wait is the processor
walking page tables. On Linux, **transparent huge pages set to `always` is the
recommended configuration for large lattices**:

```sh
# as root; a host setting, not a frenkel setting
echo always > /sys/kernel/mm/transparent_hugepage/enabled
```

Measured on a quiet 16-vCPU Sapphire Rapids instance, one thread, `Face` rule
(`reports/m10-baseline.md`, "per-part counters and the union-find chain"):

| cells | `never` | `always` | faster by |
|---|---|---|---|
| 4.7e7 | 7.71 s per sample | 6.72 s per sample | 12.9 % |
| 1e8 | 21.20 s per sample | 17.84 s per sample | 15.9 % |

It removes about 83 % of the page walks the detector takes per defect. Two
things to know:

- **It changes no result.** Huge pages are a property of the address space, not
  of the computation: the defect fraction at breakdown is identical to five
  decimal places with the setting on and off, over three passes each. It is
  safe for any run whose output you intend to compare or reproduce.
- **The first run after switching it on is the slowest**, while the kernel's
  huge-page pool fills; a run measured for timing should discard it.

The default on most distributions is `madvise`, which frenkel does not opt into,
so the default behaves as `never` here. Peak resident set is unchanged (1 257
against 1 260 MiB at 1e8 cells).

## If something goes wrong

- **A TOML key is rejected.** Unknown keys are refused rather than ignored, so
  a typo is an error naming the key. Check it against the input contract table
  in [`design/m6-cli.md`](design/m6-cli.md).
- **`schema_version` is not supported.** Inputs are versioned; a milestone may
  add optional sections to version 1 but not change what an existing key means.
  The examples in this repository always match the code in the same commit.
- **A sweep says a base input cannot be read.** `base` is relative to the sweep
  file for `frenkel-cli sweep`, and relative to the process's directory for
  `frenkel.sweep`. See the note in [Python](#python) above.
- **`validate` exits non-zero.** A check failed; the report was written first,
  so read it and find the row whose verdict is not `PASS`.
- **A result differs between two thread counts.** That is a bug, not a
  tolerance: determinism across thread counts is a tested invariant. Please
  file an issue.

Contributing — above all the clean-room license tiers, which govern what may
enter this repository at all — is [`../CONTRIBUTING.md`](../CONTRIBUTING.md).

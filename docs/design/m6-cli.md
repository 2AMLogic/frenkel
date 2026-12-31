# M6 design note: the command-line front end

Status: written for issue #211 (first M6 slice) and extended by #216
(second slice) and #241 (third slice: pulsed stress and `[stack_mc]`). Roadmap: `docs/roadmap.md`, milestone M6. Python bindings
(#281, below), the release workflow and the validation suite are later slices.

`frenkel-cli run input.toml` reads a versioned TOML file, runs the sections
present on the library, and writes `summary.json` and `samples.csv`. The M1
sections are `[lattice]` + `[percolation]` and `[weibull]` (#211); the M2
sections `[rate_law]` + `[stress]` + `[integrator]` and the M3 section
`[stack]` were added by #216 as new optional sections of
`schema_version = 1`; #241 adds `stress.mode = "pulsed"` and the section
`[stack_mc]` the same way, and #859 the section `[gap]` (M8 gap
geometries). Each decision below has one choice and a `Rejected:`
line.

## Input contract (`schema_version = 1`)

The meanings and units below are frozen for version 1. Units are SI except
for the common time unit chosen for `[projection]`. A number is a bare value
or `{ value = ..., uncertainty = ... }` where the key supports uncertainty.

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
| `[mixture]` | table, optional | Two-mode Weibull mixture fit (#882); keys below. |
| `[low_tail].method` | `weibull-analytic` (default), `multilevel-splitting` | The route (#352, #353). |
| `[low_tail].time` | number, s, > 0 | `weibull-analytic`, required: time at which the failure probability is wanted. |
| `[low_tail].area_ratio` | number, > 0, default 1 | `A2/A1`, the device area over the area of the fitted samples (weakest-link scaling). |
| `[low_tail].thickness` | number, m, > 0, optional | Oxide thickness; only selects the regime warnings. |
| `[low_tail].layers` | integer, >= 1, optional | Stack layer count; only selects the regime warnings. |
| `[low_tail].seed` | integer, 0 to 2^63-1 | `multilevel-splitting`, required: random seed. |
| `[low_tail].defects` | integer, 1 to the cell count | `multilevel-splitting`, required: `k`; the probability is of breakdown within the first `k` defects. |
| `[low_tail].roots` | integer, >= 2, default 40 | `multilevel-splitting`: independent replicates; the interval comes from their spread. |
| `[low_tail].particles` | integer, >= 1, default 1000 | `multilevel-splitting`: trajectories per level per replicate. |
| `[low_tail].levels` | array of integers, optional | `multilevel-splitting`: extent thresholds of the intermediate levels, strictly increasing in `2 .. nz`. Default every extent `2 .. nz`. Empty: one level, which is brute force. |

`[low_tail]` (#352) extrapolates the fit of your own data, so it needs
`[weibull]` with `samples` and `quantity = "t_BD"` (the default); anything else
is refused. Method: `docs/weibull-statistics.md`, section 7.

### `[uncertainty]` (#406)

Optional, and only for `[low_tail]` with `method = "weibull-analytic"`. It
declares the uncertainty of the inputs of the extrapolation, which
`frenkel::stats::low_tail_uncertainty` propagates. It is additive under
`schema_version = 1`: no meaning, unit or default of an existing key changes,
so no version bump. **One table, one subtable per named input** was chosen
over per-parameter keys in `[low_tail]` to keep the declarations separate
from the question asked. `projection_uncertainty` has its own table,
[`[projection.uncertainty]`](#projectionuncertainty-871), and rating has
`[rating.uncertainty]` (below). A run containing both `[uncertainty]` and
`[projection]` fails even if it also requests an analytic low tail.

The refusal is deliberate (#830). `[uncertainty]` is a run-wide table and
does not say which result it describes. Its `area-ratio` subtable names a
quantity that `[projection]` also has (`area_ratio`), and the projection's
`interval_95` would ignore that declaration. A warning on stderr does not
travel with `summary.json`, so a saved report could be read as if the
declared uncertainty were included in the projected life (the projection's own
inputs are declared in `[projection.uncertainty]`). The cost is that a
meaningful low-tail declaration cannot share a run with `[projection]`: put
the two questions in separate input files. Allowing the combination later
is additive.

| Key | Type / unit | Meaning |
|---|---|---|
| `[uncertainty].anchor_quantile` | number in (0, 1), default 0.1 | Anchor quantile of the extension (assumed convention). |
| `[uncertainty.extension-slope].sigma` | number >= 0, absolute, dimensionless | 1-sigma of the Weibull slope used to extend to the target area and time. `0` declares it exact. |
| `[uncertainty.extension-slope].alternatives` | array of `{ value, source }`, not empty | Alternative sourced slopes. `value` > 0 and finite; `source` is a citation key, required and not empty (`CONTRIBUTING.md`, "Data"). |
| `[uncertainty.area-ratio].relative_sigma` | number >= 0, **relative** (a fraction of `low_tail.area_ratio`) | 1-sigma of the area ratio. |
| `[uncertainty.time].relative_sigma` | number >= 0, **relative** (a fraction of `low_tail.time`) | 1-sigma of the time. |

A subtable needs at least one of its keys. A refusal names the key, for
example `uncertainty.extension-slope.sigma`. The inputs are taken as
independent. In the absence of both an analytic `[low_tail]` and
`[projection]`, the CLI ignores `[uncertainty]` with a warning on stderr.
See `examples/low_tail_uncertainty.toml`.

`[low_tail]` with `method = "multilevel-splitting"` (#353) estimates, by
`frenkel::percolation::splitting`, the probability that the `[lattice]` has
broken down within its first `defects` defects, at probabilities far below what
`[percolation]` can sample (validated to 1e-7, `docs/validation/splitting.md`).
It needs `[lattice]` and takes no `[weibull]`; `time`, `area_ratio`,
`thickness` and `layers` do not apply to it, and the splitting keys do not
apply to `weibull-analytic`. It works in defects, not time: the mapping from
time or stress to `k` is the caller's (through the rate law). It can be
combined with `[percolation]` (one `[lattice]` serves both). Example:
`examples/low_tail_splitting.toml`.

`[lattice]` goes together with `[percolation]` or `[integrator]`. A
`[weibull]` without `samples` fits the `N_BD` of the percolation run; with
`samples` it fits your data and cannot be combined with `[percolation]` or
`[integrator]` (the CSV has one table, one row per sample, so it cannot hold
both). For the same reason `[percolation]` and `[integrator]` cannot be
combined. `[lattice]` also goes with `[circuit]`. A run needs at least one of
`[percolation]`, `[integrator]`, `[weibull]`, `[mixture]`, `[circuit]`, `[stack]`, `[stack_mc]`,
`[gap]`, `[low_tail]`, `[projection]`, `[model_selection]`, `[rating]`,
`[growth]`, `[network]` and `[recovery]`. The command-line option `--threads N`
sets only the rayon pool size and cannot change results.

### `[mixture]` (M11, #882)

The two-mode (intrinsic plus extrinsic) censored Weibull mixture of
`frenkel::stats::mixture`; method in `docs/weibull-statistics.md`, section 8.

| Key | Type / unit | Meaning |
|---|---|---|
| `[mixture].samples` | array of positive numbers, optional | Your data, in the unit of `quantity`. Without it the run's `[integrator]` `t_BD` is fitted. |
| `[mixture].censored` | array of booleans, same length | As `[weibull].censored`; with `samples` only. |
| `[mixture].quantity` | `t_BD` (s, default), `Q_BD` (C/m^2), `N_BD` (m^-3) | What `samples` are. Without `samples`: `t_BD` only. |
| `[mixture.area_scaling].area_ratio` | number > 0 | `A2/A1`. Give this, or the next two. |
| `[mixture.area_scaling].source_area` | number, m^2, > 0 | Area `A1` of the parts the data are from. |
| `[mixture.area_scaling].target_area` | number, m^2, > 0 | Area `A2` to scale to. |
| `[mixture.area_scaling].values` | array of positive numbers, optional | In the unit of `quantity`: report the failure fraction at `A2`. |
| `[mixture.area_scaling].quantiles` | array of numbers in (0, 1), optional | Failure fractions: report the value at `A2`. |

No area is defaulted, from `[lattice].area` or otherwise.

- **With `samples`**, `samples.csv` is `sample,<quantity>,censored`. It is
  refused beside anything else that writes that file: `[percolation]`,
  `[integrator]`, `[stack_mc]`, `[gap]`, `[growth]` and `[weibull].samples`.
  To fit the same data both ways, run it twice.
- **Without `samples`**, `[integrator]` is needed (with or without
  `[population]`), with `table = "samples"` and a stress other than
  `closed_loop`. The fit is of the `t_BD` and `censored` columns written. A
  sample that never breaks down under a stress with no end has `t_BD = inf`,
  which is not a censoring time: the run fails and says so. `[percolation]`,
  `[stack_mc]` and `[gap]` output is not fitted by `[mixture]`.
- Fewer than 8 failures (`mixture::MIN_FAILURES`) fails the run.

`summary.mixture`, absent without `[mixture]`:

| Key | Meaning |
|---|---|
| `quantity`, `unit` | What was fitted; `unit` is that of every `eta` and value. |
| `data_source` | `user` or `integrator`. |
| `n`, `failures` | Observations (censored included) and failures. |
| `verdict` | `bimodal` or `not_bimodal`. Both are successful runs. |
| `single_aic`, `mixture_aic` | AIC of one Weibull and of the mixture. `mixture_aic` is absent when no admissible mixture exists. |
| `reason` | `not_bimodal` only: `no_admissible_fit` or `selection_prefers_single`. |
| `single` | `not_bimodal` only: the one-Weibull fit, `beta`, `beta_bounds_95`, `eta`, `eta_bounds_95`, `log_likelihood`. |
| `p`, `p_bounds_95` | `bimodal` only: the extrinsic fraction. |
| `intrinsic`, `extrinsic` | `bimodal` only: `beta`, `beta_bounds_95`, `eta`, `eta_bounds_95`. The extrinsic mode has the smaller `eta`. |
| `log_likelihood` | `bimodal` only: of the mixture. |
| `bounds_regular` | `bimodal` only. `false` when any bound is unbounded (`p` at 0 or 1, `beta` or `eta` at 0 or `+inf`): the intervals must then not be read as 95 % intervals. |
| `area_scaling` | When requested: `area_ratio`, `available`, and `scaled` or `reason`. |

Every bounds object is `{lower, upper}`. **`upper` is `null` when that side
is unbounded (`+inf`)**; it is never omitted, and in Python it is `None`. An
unbounded lower side is `0`. A fitted value, or a bound the data do set, that
is outside the floating-point range fails the run instead.

`area_scaling.scaled` has `p`, `weight_rule`, `weight_rule_source`,
`intrinsic` and `extrinsic` (`beta`, `eta`), and, when asked for, `at_values`
(`value`, `probability`) and `at_quantiles` (`p`, `value`). They are point
values; no interval is propagated. Each mode follows the weakest-link rule.
The extrinsic weight follows `p_scaled = 1 - (1 - p)^area_ratio`, which is
**`assumed`** and not traced to a paper (`weight_rule_source`). A quantile is
the inversion of the rebuilt mixture CDF (`ScaledModes::quantile`).

With a `not_bimodal` verdict a requested scaling reports `area_ratio`,
`available = false` and a `reason`. The one-Weibull fit is not scaled in its
place.

Rejected: a `[weibull]` key that switches to the mixture (it would change the
meaning of the `weibull` block), and the string `"inf"` for an unbounded side
(a key that is sometimes a string).

### `[projection]` (M11, #830)

This section can run alone with `schema_version = 1`. The use condition is
exactly one of `use_voltage` (one constant voltage) and `levels` (a
duty-cycled profile, #870). The keys of the table
below are required, except that `target_life` is optional with `levels`,
where it asks for the maximum voltage scale of the profile.
`period` is optional with `levels`, and
[`[projection.uncertainty]`](#projectionuncertainty-871) is optional with
`use_voltage`.
Use bare finite numbers and a single time unit throughout. The three
nonempty arrays must have equal length. Entry `i` in each describes the same
device. Supply at least two distinct stress voltages and at least one failure
at each voltage. The fit uses these rows independently of any `[weibull]`
section. See [the synthetic example](../../examples/projection.toml).

| Key in `[projection]` | Type / unit | Meaning |
|---|---|---|
| `times` | array of positive numbers | Time of failure or end of observation. |
| `censored` | array of booleans | `true` for right censoring, `false` for an observed failure. |
| `voltage` | array of positive numbers, V | Stress voltage for each observation. |
| `use_voltage` | positive number, V | Constant voltage at which to project life. |
| `levels` | array of `{ voltage, fraction }` | Periodic use profile. `voltage` is a non-negative number in V (0 is an off state with no damage); `fraction` is the non-negative share of the period at it. Fractions sum to 1 within 1e-9, and at least one level has positive voltage and positive fraction. |
| `period` | positive number, same unit as `times`, optional | Only with `levels`. Adds the period-average bound. |
| `area_ratio` | positive number | Use area divided by test area. |
| `temperature_factor` | positive number | Caller-supplied Weibull scale ratio η(use temperature) / η(stress temperature), shared by all four laws. |
| `target_fraction` | number in (0, 1) | Cumulative failure fraction at the use area. |
| `target_life` | positive number, same unit as `times` | Life to meet when finding the maximum use voltage (`use_voltage`) or the maximum voltage scale of the profile (`levels`, optional there; #890). |

A profile replaces `use_voltage = 3.0` with, for example,

```toml
levels = [{ voltage = 3.0, fraction = 0.25 }, { voltage = 0.0, fraction = 0.75 }]
period = 0.01
```

Giving both selectors, neither, `period` with `use_voltage`, or `use_voltage`
without `target_life` is an invalid-input error.

#### `[projection.uncertainty]` (#871)

Optional, with `use_voltage` only: together with `levels` it is an
invalid-input error, because the propagation takes one use voltage and a
profile would otherwise ignore the declaration. So a profile's
`temperature_factor` is always treated as exact.

It declares the uncertainty of the two inputs the fit interval holds
exact, which `frenkel::stats::projection_uncertainty` propagates. It is
additive under `schema_version = 1`. Give `temperature_factor` and/or
`target_fraction`, each a table with `sigma` and/or `alternatives`:

| Key | Type / unit | Meaning |
|---|---|---|
| `sigma` | number >= 0, **absolute**, in the unit of the value (both are dimensionless) | Standard uncertainty. `0` declares the input exact. |
| `alternatives` | array of `{ value, source }`, not empty | Alternative sourced values, evaluated one at a time. `value` is > 0 and finite for `temperature_factor`, in (0, 1) for `target_fraction`; `source` is a citation key, required and not empty (`CONTRIBUTING.md`, "Data"). |

```toml
[projection.uncertainty.temperature_factor]
sigma = 0.05

[projection.uncertainty.target_fraction]
alternatives = [{ value = 0.01, source = "example-key" }]
```

A refusal names the key, for example
`projection.uncertainty.temperature_factor.sigma`. The two inputs are taken as
independent of each other and of the sampling of the fit. A declaration whose
interval or alternative result is not a finite positive number, or whose
finite-difference points leave the domain (a `sigma` of `target_fraction` far
above the fraction itself), fails the run and writes no report.

### `[model_selection]` (M11 clause (b), #899)

Compares the rate laws on a right-censored multi-voltage lifetime dataset by
AIC and BIC (`frenkel::stats::model_selection`), with no use condition. It can
run alone with `schema_version = 1`. It cannot be combined with `[network]` or
`[recovery]`.

| Key in `[model_selection]` | Type / unit | Meaning |
|---|---|---|
| `times` | array of positive numbers, one common unit | Time of failure or end of observation. |
| `censored` | array of booleans | `true` for right censoring, `false` for an observed failure. |
| `voltage` | array of positive numbers, V | Stress voltage for each observation. |
| `laws` | array of names, optional | A nonempty subset, without repeats, of `thermochemical_e`, `one_over_e`, `power_law` and `hydrogen_release`. Default: all four, in this order. |

The three arrays are required, nonempty and of equal length, and entry `i` in
each describes the same device. At least two distinct voltages are needed:
with one, every law has the same likelihood. A voltage level with no failure,
or data whose likelihood has no finite maximum, fails the run with the
library's `FitError` message; no requested law is dropped. Each law fits a
Weibull with a shared shape `beta` and `ln eta = a + b x`, where `x` is the
field `V / t_ox` (`thermochemical_e`), `t_ox / V` (`one_over_e`) or `ln V`
(the other two), with `t_ox = comparison::OXIDE_THICKNESS` (2.67 nm).
The [runnable example](../../examples/model_selection.toml) compares all four
laws at three voltages. See the [model-selection report](#model-selection-report)
for the output fields.

### `[rating]` and `[rating.uncertainty]` (M2/M11, #877)

The voltage rating of `frenkel::rating::rate`: the maximum peak bias at which
a budget fails at most `fraction` of parts of `area`, for each of the four
anchored laws. It can run alone with `schema_version = 1`. See
[`m2-kinetics.md`](m2-kinetics.md), section 7, for the method and
[the synthetic example](../../examples/rating.toml).

The oxide is fixed at the anchor the laws are built at, `t_ox` = 2.67 nm and
`T` = 413.15 K (`frenkel::comparison::OXIDE_THICKNESS` and `TEMPERATURE`).
They are not keys, so they cannot be set off the anchor; the summary reports
them.

| Key | Type / unit | Meaning |
|---|---|---|
| `rating.beta` | positive number | Weibull slope, the same for reference and target. |
| `rating.area` | positive number, m^2 | Area of the rated parts. |
| `rating.fraction` | number in (0, 1) | Allowed failure fraction at the end of the budget. |
| `rating.segments` | array | The budget, below. |
| `rating.reference.voltage` | positive number, V | Constant bias of the reference point. |
| `rating.reference.time` | positive number, s | Its duration. |
| `rating.reference.area` | positive number, m^2 | Area of the reference parts. |
| `rating.reference.fraction` | number in (0, 1) | Fraction of them failed by `time`. |
| `rating.reference.source` | string, optional | Where the point comes from. Without it the reference is reported as `assumed`. |

The reference is one statement: a constant `voltage` held for `time` on
`area` fails a fraction `fraction`. It fixes, for every law, the damage at
which a given fraction fails (the laws' own `lambda_ref` cancels), and the
laws are anchored at its voltage, where `d ln lambda / d ln V` = 44. The
rating is absolute only as far as that point is a measurement. A `source` is
copied into the report and does not change any number.

**Budget form.** `segments` takes the entries of `stress.segments` (`start`,
`end` or `rate`, `duration`, and `repeat` on a segment or a group). It is a
bias *shape*: the rating scales every voltage by one factor and keeps the
durations. One held segment, several segments and a linear ramp are all
allowed. Every segment needs a finite `duration`, the peak bias must not be
zero, and `temperature` and uncertainties on the numbers are refused. There is
no pulsed or frequency-term form.

`[rating.uncertainty]` has two optional keys, `reference_fraction` and
`exponent` (the power-law `n`), each `{ sigma, alternatives = [{ value,
source }] }` with at least one of the two. `sigma` is an absolute standard
uncertainty, `>= 0`. An `exponent` declaration of any form needs a budget of
**one held segment** (`frenkel::rating_uncertainty` derives the closed form
for that case only); the other three laws list `exponent n` as `unused`.

The output's `parameter_interval` is the 95 % interval of the rated bias from
the sigmas, first order in `ln V`. The `alternatives` are something else: the
rated bias recomputed with each sourced value, reported as the lowest and
highest with their values and sources. They are a range, carry no probability
and are not part of the interval. A zero or absent sigma gives no interval.

`[uncertainty]` (which belongs to `[low_tail]`) is refused with `[rating]`.

**Output.** `summary.json` gains a `rating` block: the anchor values, the
request, the `reference` with its `source` (`assumed` or `citation`), and
`laws` in `Law::ALL` order. Each has `law`, `limit` (`{"found": {scale,
peak_bias, field}}`, or `{"no_limit": "bracket_top" | "bracket_bottom" |
"field_limit"}`), `out_of_range` and `bounds_read`. With
`[rating.uncertainty]` each law also has `propagation` and
`parameter_interval` (both `null` for no limit) and `unused`. A failed or
non-finite calculation is an error and writes no `summary.json`.

### `[rate_law]`, `[stress]` and `[integrator]` (M2, #216)

The three go together, with `[lattice]`. They build a
`frenkel::integrator::Problem` from a `frenkel::kinetics` law and a
`frenkel::stress` mode on the lattice and run `integrator::run`. The oxide
thickness `t_ox` of the law (power law) and of the stress (`E = V / t_ox`)
is `[lattice].thickness`: there is one oxide, so it is given once.

| Key | Type / unit | Meaning |
|---|---|---|
| `[rate_law].law` | `power_law`, `thermochemical_e`, `one_over_e`, `hydrogen_release`, `injection_energy` (`[stack_mc]` with `[stack_mc.conduction]` only), `sqrt_e`, `impact_damage`; required | The law. |
| `[integrator].seed` | integer, 0 to 2^63-1 | Random seed. |
| `[integrator].samples` | integer, at least 1 | Number of samples. |
| `[integrator].first_sample` | integer, default 0 | Index of the first sample. |
| `[integrator].table` | `samples` (default), `quantiles` | What the run keeps per sample (#697). |
| `[integrator].quantile_capacity` | even integer, at least 2, default 1024; `quantiles` only | Compactor capacity `k` of the quantile sketch (#697). |
| `[stress].mode` | `constant_voltage`, `voltage_ramp`, `schedule`, `pulsed`, `closed_loop`, `constant_current`; required | The stress. |
| `[stress].temperature` | number, K, required | Stress temperature. |
| `[stress].current_density` | number, A/m^2, optional | Static current density at every `t`. Needed by `hydrogen_release`; gives the `Q_BD` column. Refused with `closed_loop`, `pulsed` and `constant_current`. |

`[integrator].table` (#697) is an **optional addition to
`schema_version = 1`**: an input without it reads, runs and reports exactly
as before. `samples`, the default, keeps every
`frenkel::integrator::SampleResult`, so the memory of a run grows with
`samples`. `quantiles` keeps no per-sample result: the run is
`frenkel::integrator::run_quantiles`, which integrates each sample exactly
as `integrator::run` does (the same variates, path and `t_BD` bits) and
folds its `t_BD` into the `frenkel::stats::streaming_quantile` sketch
(#551) as it comes out, then drops it. What the run keeps is the sketch,
`O(k log₂(n / k))` values for `n` broken-down samples, whatever
`samples` is. The run is cut into a fixed number of shards, never the
thread count, so the result is bit-identical on 1, 2 and 8 threads.
`quantile_capacity` is the sketch's compactor capacity `k`: an even
integer of at least 2, default 1024, given as a bare number (a capacity is
a numerical choice and has no uncertainty). It is refused without
`table = "quantiles"`, and `table = "quantiles"` itself is refused with
`stress.mode = "schedule"` (its failure-by-segment summary needs the
`t_BD` of every sample, the censored ones included) and with `"closed_loop"`
(the loop emits its own schedule and its own report); each refusal names
both keys.
A `quantiles` run writes no `samples.csv` (it has no per-sample rows, like
`[stack]` alone) and adds `t_bd_quantiles` to the `integrator` block of
`summary.json` (Output, below). **The quantiles are of the samples that
broke down**: a censored sample is counted in `samples` (not in
`broken_down`) and not pushed, since the sketch orders finite breakdown times
and the end of a stress is not one. Tests: `crates/frenkel-cli/tests/quantile_table.rs`,
`crates/frenkel/tests/streaming_integrator.rs`.

Decision: a `table` key on `[integrator]`, not a second section. The two
tables are the same run of the same `[rate_law]`, `[stress]` and
`[integrator]` inputs and differ only in what is kept, so a section would
repeat every key and invite two runs that disagree. Rejected: writing a
`samples.csv` that holds only its header (a reader would take it for a run
of no samples); pushing the stress end time for a censored sample (it
would put every survivor at one value and bias every quantile above it).

`[initial_defects]` (#398) is optional and goes with `[integrator]` (not
`[stack_mc]`). It starts every sample from a defect population
(`frenkel::initial_defects`). Give exactly one of:

| Key | Type / unit | Meaning |
|---|---|---|
| `[initial_defects].density` | number, m^-3 | The same density in every cell; each cell is defective with probability `density a0^3`, at most 1. |
| `[initial_defects].layer_density` | array of numbers, m^-3, one per layer | A depth profile, layer 0 at the top electrode. |
| `[initial_defects].cells` | array of integers | Defective cells, as lattice indices (no repeats). |
| `[initial_defects].kind` | `neutral_trap` (default), `trapped_charge` | The defect kind; carried, with no effect on the run in this version. |

Seeded cells count toward the connected-path test and never generate again,
so the `defects` column is seeded plus generated cells. A sample whose seeded
cells already connect the electrodes has `t_BD = 0`. A zero density, an
all-zero profile or an empty `cells` array gives the same CSV as no section.
Only the time-change and next-reaction integration paths start from seeded
cells; a per-cell temperature or field map is refused with this section.
The density is reported in `summary.json` as `initial_defects.density`, source
`user`.

`[radiation]` is optional, goes with `[integrator]` (not `[stack_mc]`) and not
with `[initial_defects]` or `[population]`. It turns an absorbed dose per
layer into the starting defect population (`frenkel::radiation`):

| Key | Type / unit | Meaning |
|---|---|---|
| `[radiation].yield_per_gy` | number, m^-3 Gy^-1 | Required; there is no built-in yield. |
| `[radiation].anneal_fraction` | number in [0, 1] | Fraction removed; default 0. |
| `[radiation].kind` | `neutral_trap` (default), `trapped_charge` | As for `[initial_defects]`. |
| `[radiation].dose_gy` | array of numbers, Gy, one per layer | Layer 0 at the top electrode. |
| `[radiation].damage_export` | path | A `# damage export v2` file, in place of `dose_gy`. |
| `[radiation].film_top_m` | number, m | With `damage_export`: absolute `x` of the film top in the export's frame. |

Give exactly one of `dose_gy` and the pair `damage_export`, `film_top_m`. The
export's increasing `x` is increasing `z` from layer 0; the mapping is
`frenkel::radiation::film_layer_doses`. Lateral variation is averaged out, and
splitting a voxel between layers assumes uniform density and energy deposition
within it. A relative path is resolved against the directory of the input
file, including the base input of a sweep. Standalone input given as text
(the Python binding) needs an absolute path. The sweep manifest stores the
export, including its producer header, so replay needs only the manifest.
`damage_export` is refused with `stress.mode = "closed_loop"`. `summary.json` records the path, the file's
SHA-256, its producer, engine, version, seed and input hash, the film top and
the layer doses in a `damage_export` block.

The keys of each law are the parameter names the library law reports
(`GenerationRate::parameters`), so a key in the input and a name in
`parameters` agree:

| `law` | Keys | Library |
|---|---|---|
| `power_law` | `E_a_ref` (J), optional | `PowerLaw::new(t_ox)`, or `PowerLaw::with_activation_energy` with `E_a_ref`. Every other parameter is the library's. |
| `thermochemical_e` | `lambda_ref` (1/s), `E_ref` (V/m), `T_ref` (K), `dH0` (J), `p0` (C m), `L` (1), all required | `ThermochemicalE::new`, with its model validity. |
| `one_over_e` | `lambda_ref` (1/s), `E_ref` (V/m), `G` (V/m), all required | `OneOverE::try_new`. |
| `hydrogen_release` | none | `HydrogenRelease::new()`. |
| `injection_energy` | none | `InjectionEnergy::new()`; runs in `[stack_mc]` with `[stack_mc.conduction]` only, which supplies its flux and energy. |
| `sqrt_e` | `lambda_ref` (1/s), `E_ref` (V/m), `T_ref` (K), `Ea0` (J), `g` (J (m/V)^(1/2)), all required; `ion_flux` (`schottky`, the default, or `poole_frenkel`), optional (#863) | `SqrtE::new`, `with_ion_flux`, with its model validity. |
| `impact_damage` | `lambda_ref` (1/s), `E_ref` (V/m), `gamma` ((m/V)^(1/2)), `a` (V/m), all required (#863) | `ImpactDamage::new`, with its model validity. |

`sqrt_e` and `impact_damage` read the field (and, for `sqrt_e`, the
temperature) and no thickness, so they run in `[integrator]`, `[stack_mc]`
(top level and per layer) and `[gap]`. `g` of `sqrt_e` is not the `G` of
`one_over_e`. `ion_flux` is refused with any other law.

The keys of each stress mode, besides `temperature` and `current_density`:

| `mode` | Keys | Library |
|---|---|---|
| `constant_voltage` | `voltage` (V) | `stress::ConstantVoltage` |
| `voltage_ramp` | `v0` (V), `ramp_rate` (V/s) | `stress::VoltageRamp` |
| `schedule` | `segments`, an array of `{ duration, start, end }` or `{ duration, start, rate }`, each with optional `temperature` (K) and `repeat` (positive integer), or a group `{ repeat, segments = [...] }` (#341, additive under `schema_version = 1`) | `stress::schedule::ScheduledStress` |
| `pulsed` | `period` (s), `duty` (1, in (0, 1]), `v_on` (V), `v_off` (V), `horizon` (s), all required; `frequency_term`, an optional table (#864, additive under `schema_version = 1`) | `stress::PulsedStress::new` (#213), `with_frequency_term` (#235) |
| `closed_loop` | `on` (s, > 0), `off` (s, >= 0), `v_first` (V, > 0), `v_max` (V, > 0), `v_read` (V, > 0), `threshold` (A, > 0), `cap` (integer, 1 to 2^32-1), all required; `v_step` (V, default 0); `termination` (`end_of_pulse`, the default, or `after_crossing`) with `delay` (s, >= 0), required with `after_crossing` and refused otherwise (#414, additive under `schema_version = 1`) | `stress::closed_loop::run_closed_loop` (#361) |
| `constant_current` | `current` (A, >= 0), `v_max` (V, > 0), `conduction` (a table), all required (#921, additive under `schema_version = 1`) | `stress::ConstantCurrent` (#45) |

#### `constant_current` (#921)

The terminal current `I = stress.current` is held fixed and the stack voltage
is the unknown, solved again at every defect event with `V_c` in
`[0, v_max]` (`docs/design/m2-kinetics.md` section 6). The law sees
`voltage = V_c`, `field = V_c / t_ox` and `J = I / A`, with `A` the area of
the lattice (whole cells), so `Q_BD = J t_BD`.

The stack is one uniform film, `[stress.conduction]`, whose thickness, `a0`
and area are those of `[lattice]`, with no series resistance, shunt,
electrode shift or image force:

| Key | Type / unit | Meaning |
|---|---|---|
| `[stress.conduction].eps_r` | number, positive, required | Relative permittivity of the film. |
| `[stress.conduction].barrier_offset` | number, eV, required | Barrier offset. |
| `[stress.conduction].mass_ratio` | number, positive, required | Tunnelling mass over the free-electron mass. |
| `[stress.conduction].mechanisms` | array of tables, at least one | Conduction mechanisms, with the entries, keys and checks of `[stack_mc.conduction].mechanisms`. |

Refusals, each a `CliError::Invalid`:

- `current_density`: the mode computes `J`.
- `[initial_defects]` and `[radiation]`: the run starts without defects. A
  seeded population would need the operating point of an arbitrary defect set
  before any event, and a voltage for a sample already broken down at
  `t = 0`.
- `integrator.table = "quantiles"`: the quantile run reports neither stress
  failures nor voltages.
- `[population]` and `[network]`: both require `constant_voltage`.
- `conduction`, `current` with any other mode.
- A `current` the defect-free film does not reach within `v_max`. This is
  found when the run solves the stack, before any sample, and the message
  names `stress.current` and `stress.v_max`. If a fixed tunnelling window
  truncates the current at `v_max`, the refusal names the `window_kt` key
  and explains that the current at the bound is only a lower bound.

A later defect set for which there is no operating point stops the sample:
`stress_failure` in its row, counted in
`integrator.stress_failures` of `summary.json`. Nothing is clamped to `v_max`.

With a `direct_tunnelling` mechanism, `integrator.mechanism_windows` reports
its energy window, in the form of `stack_mc.conduction.mechanism_windows`,
**at the defect-free operating point only**.
The run keeps each explicit `window_kt` and checks for truncation at the
operating voltages used by the samples. If any current is truncated, the CLI
warns on stderr and `integrator.truncated_samples` counts the affected samples
once each, including those that used a truncated defect-free current. The
count is absent at zero. A clear defect-free flag can precede truncation
after a defect changes the voltage.

The output columns are in Output, below. `[mixture]` without `samples` fits
the `t_BD` of the run and refuses it if any sample has a `stress_failure`.
`examples/constant_current.toml` is an example with illustrative inputs.

A `closed_loop` stress maps its keys one for one onto `LoopConfig`
(`docs/design/m9-closed-loop.md`) and emits its own schedule, so it takes no
`segments` and no `current_density`. It needs `[integrator]`, `[rate_law]`,
`[lattice]` and an active `[circuit]` (with `series_resistance` or
`compliance_current`). The read current is that of the `[circuit]` stack
(`StackIv::at_stack_voltage` at `v_read`) for the defects present, and once
they percolate, with the breakdown spot on `Detector::breakdown_path` at
conductance `circuit.g_initial`; the delivered energy is the stack's terminal
current at each pulse voltage through `circuit.series_resistance`
(`StackIv::solve`). The stack and its contact are built by one function for
`[circuit]` and the loop, so they cannot differ. As `[circuit]` sets no
conduction mechanism for the film, the read current is zero until the spot
forms: the threshold detects the breakdown, and `ThresholdBelowBackground`
cannot occur from an input. The report adds `closed_loop` to `summary.json`
(pulses to detection of every detected sample, the fraction undetected at the
cap with its 95 % Wilson interval, read-resistance quantiles over the detected
samples, the stress time of a full-cap sample, the mean delivered energy) and
`samples.csv` holds `sample, defects, N_BD, t_BD, censored` as for an
integrator run, then `pulses, stress_time, read_resistance,
delivered_energy`. A `threshold` above any reachable current detects nothing,
and the first five columns are then those of the open-loop schedule
`repeat([on, off], cap)` (tested). Each `LoopError` is a `CliError::Invalid`
naming `stress.<key>`, except a failed read (`CliError::Run`). The growth keys
of `[circuit]` are required by its own validation and the spot growth is run
and reported beside the loop. Output is the same on any thread count.

A schedule segment drives conductor 0 against conductor 1 held at 0 V, the
two-conductor stack M2 runs. `start` is the bias (V) at the segment start;
`end` (V) makes it linear across the segment, `rate` (V/s) ramps it at a
rate, and with neither it is held at `start`. `duration` (s) is required on
every segment but the last, which without it runs until breakdown (the
library's open-ended segment). Writing "open-ended" as an absent key, not
`inf`, keeps every input value finite; the one non-finite output is the
`t_BD = inf` of a sample that never breaks down (Output, below). Current compliance is not an input
key: the library carries it inert in M2. A segment's `temperature` replaces `stress.temperature` for that segment; `repeat` writes a segment, or a group of segments, several times in a row. A schedule reports the failure fraction at each segment boundary and the failing segment of each sample (`docs/design/m9-schedule.md`); the frequency term and recovery do not apply to a schedule.

A key that belongs to another law or mode is refused, and so is a missing
one, with the key path in the message (`` `stress.ramp_rate` is required when
`stress.mode = "voltage_ramp"` ``). An unsupported `law` or `mode` names the
supported values. A value the library refuses is reported against the input
key it came from (`stress.voltage: must be finite and non-negative`). The
library's own errors from `Problem::new` and `integrator::run` (a law under a
stress it cannot run on, such as hydrogen release without a current density
or under a ramp) are printed after `[integrator]:`.

Sign of a voltage (#466, with `stack_mc.voltage` below). No input has an
electrode work function, charge or polarity-dependent law, so the sign carries
no physics, and a value either gives the same result at both signs or is
refused naming its key; nothing returns a different number with exit 0. A
negative `stress.voltage`, `stress.v0`, `stress.v_on`, `stress.v_off`,
`stress.v_first`, `stress.v_max` or `stress.v_read` is refused. A closed-loop
`v_step` that takes a pulse outside (0, `v_max`] is refused. A `schedule`
segment folds its sign to a magnitude (`docs/design/m9-schedule.md`, polarity
convention), so `-V` is bit-identical to `+V`, and a segment that crosses 0 V
is refused. Per-cell field maps have no input key; in the library,
`CellFields::drives_with_voltage` carries `|V|`, as the map carries `|E|`.
Tests: `crates/frenkel-cli/tests/sign.rs`, `crates/frenkel/tests/fieldmap.rs`.

Decision: the CLI does not set a closed-form `Γ`
(`Problem::with_cumulative`); every separable run uses the integrator's
fixed-order quadrature. The CLI has no temperature or field maps, so the
`IntegratorError::CumulativeReference` check of #206 could not fire, and
quadrature works for every law and stress. Rejected: a `closed_form` key now
(more input to validate for a speed-up the example sizes do not need). It
can be added later as a new optional key; if it is, a
`CumulativeReference` error is printed like any other `[integrator]` error.

A `pulsed` stress is the unipolar wave of `PulsedStress`: `v_on` for the
first `duty * period` of each period and `v_off` for the rest, ending at
`horizon`. `t_ox` is `[lattice].thickness` and the temperature is
`stress.temperature`, as for the other modes. `horizon` is the stress end
time: a sample that has not broken down by then is censored at it, as under
a schedule with a finite last segment. The library refuses `duty` outside
(0, 1], a negative voltage and a `horizon` that gives more than
`MAX_PULSE_EDGES` (100 000) edges, and each refusal is reported against its
key (`stress.duty: must be in (0, 1]`, `stress.horizon: gives more than
MAX_PULSE_EDGES edges`). `duty = 1` has no edges and is the constant voltage
`v_on`.

`[stress.frequency_term]` (#864) turns on the frequency term of McPherson,
*AIP Advances* 13, 055217 (2023), doi:10.1063/5.0150268, Eqs. (16) and
(18)–(19) (`stress::FrequencyTerm`): at `f = 1 / period` the on-state field is
scaled by `L(f) / L(f0)`, with `L(f) = (2 + eps_r(f0) (f0/f)^n) / 3`. The
voltage and the off state are unchanged. The table's presence enables the
term, so an empty table takes all three published values:

| Key | Type / unit | Default |
|---|---|---|
| `eps_r` | number, 1, > 0 | 4 (Table I) |
| `f0` | number, Hz, 0 < `f0` ≤ 1e9 | 1e3 (read from Fig. 19) |
| `n` | number, 1, >= 0 | 0.01 (calibrated to the data of Arabi et al. 2022) |

```toml
[rate_law]
law = "thermochemical_e"
# lambda_ref, E_ref, T_ref, dH0, p0 as usual
L = 2.0                 # (2 + eps_r) / 3

[stress.frequency_term] # beside the keys of mode = "pulsed"
```

Only `thermochemical_e` can apply the term, because it alone has the
local-field factor the term is defined against: `rate_law.L` must equal
`(2 + eps_r) / 3` (to a relative 1e-9), and is refused otherwise. Every other
law is refused naming `rate_law.law`; `power_law` reads the voltage, which the
term does not change, and `one_over_e` has no `L`. `1 / period` must lie in
`[f0, 1 GHz]` (to a relative 1e-9), the fitted range, or `stress.period` is
refused. `summary.json` lists `stress.frequency_term.eps_r`, `.f0` and `.n`
(source `user`, or `citation` for a default) and `.field_scale`, the factor
applied (source `formula`). The CLI materialises the pulse edges, so
`horizon / period` stays within `MAX_PULSE_EDGES / 2`.

Because `n` was chosen to match the only data the paper compares with,
agreement with its Fig. 19 checks the implementation, not the physics.

Decision: `stress.current_density` is refused with `pulsed`. `PulsedStress`
has no current-density setter, so there is no `Q_BD` column for it, and a
quietly ignored key would run a different model than the file says.
Rejected: accepting the key and dropping it.

### `[stack_mc]` (M8 library, #241)

The layered-stack Monte Carlo of `frenkel::stack` (#212): the field of each
layer is solved in 1-D (`Stack::new`), each layer runs its own integrator
under that constant field, and a sample's `t_BD` is the earliest layer's.

| Key | Type / unit | Meaning |
|---|---|---|
| `[stack_mc].voltage` | number, V, required, not negative | Applied on the electrode before the first layer; the last electrode is at 0 V. A negative value is refused with an error naming the key (see below). |
| `[stack_mc].temperature` | number, K, required | Temperature of every layer. |
| `[stack_mc].end_time` | number, s, positive, optional | Censoring time. Absent: no end (`f64::INFINITY`, as `Stack::new`). |
| `[stack_mc].seed`, `samples`, `first_sample` | as `[integrator]` | |
| `[stack_mc].neighbour_rule` | as `[lattice]`, default `face` | One rule for every layer. |
| `[stack_mc].layers` | array of `{ a0, area, thickness, eps_r, rate_law }` | Each builds one `StackLayer` with its own `Lattice`. `a0` is optional (default `SWEEP_A0`, `assumed`); `area` m^2, `thickness` m, `eps_r` dimensionless. `rate_law` is optional: a table with the keys of `[rate_law]` (not `power_law`) for this layer's own law; without it the layer uses `[rate_law]` (#438). |
| `[stack_mc].geometry` | `"planar"` (default) or `"coaxial_cylindrical"`, optional | The coordinate geometry of `[stack]` (#752), through `Stack::with_geometry` (#754). Coaxial, the layers are concentric shells and every cell layer of a layer is a sub-slab of its shell under its local radial field, potential drop and volume (`docs/design/m8-stacks.md`, section 14); `[stack_mc.conduction]` runs in the same geometry. |
| `[stack_mc].r_inner` | number, m, finite and positive | Required for `geometry = "coaxial_cylindrical"`, refused for planar, checked as `[stack].r_inner`. Reported as `stack_mc.r_inner`. |
| `[stack_mc].structure` | path, in place of `layers` | A structure file (#878; "Structure files" below). |
| `[stack_mc.layer_settings.<name>]` | `{ rate_law, barrier_offset, mass_ratio, grading }`, with `structure` only | The keys of a layer that the file does not carry, by the layer's `name`. |

`[stack_mc]` needs `[rate_law]` and takes its lattices from its own
`layers`, so it has no `[lattice]` and no `[stress]`. With `geometry =
"coaxial_cylindrical"` the summary carries `geometry` and `r_inner` (both
omitted for planar runs) and every layer runs on `per_cell_hazards`;
`stack_mc.conduction.image_force`, planar only, is refused with that
geometry by its key path. It cannot be combined
with `[lattice]`, `[percolation]`, `[integrator]` or `[stress]`, nor with
`[weibull].samples`: `samples.csv` holds one table, one row per sample.
`[weibull]` without `samples` needs `[percolation]` and so is refused too.
It may run beside `[stack]`, which writes no per-sample table. Library
refusals are printed after `[stack_mc]:` (a layer whose `sqrt(area)/a0` is
not an integer names `[stack_mc].layers[i]`).

Decision: the section is `[stack_mc]`. `[stack]` is the 1-D electrostatic
solve (`fields::solve_stack`) and keeps its meaning. Rejected: `[layers]`
(it collides with `[stack].layers`), and extending `[stack]` with sampling
keys (one section would mean two things, and `[stack]` takes sheet charge,
which `Stack` does not).

Decision: one rate law for the whole stack. `Stack::new` takes a single
`&dyn GenerationRate` and a single `NeighbourRule`, so every layer uses the
file's `[rate_law]` and `neighbour_rule`. Rejected: a rate law per layer (a
library change, out of scope here).

Decision: a negative `stack_mc.voltage` is refused. `Stack::new` puts the
signed layer field into each layer's drive and the field-driven laws read it
as a magnitude, so the two signs of the same symmetric stack gave different
results with exit 0. The stack has no electrodes, charge or polarity-dependent
law in this path, so the sign carries no physics; the message asks for the
magnitude. Rejected: taking `abs` silently (hides a sign the user typed).
Signed-voltage stack runs are #467.

Decision: `law = "power_law"` is refused with `[stack_mc]`, with a message
naming `rate_law.law`. `PowerLaw::new(t_ox)` evaluates its thickness-dependent
parameters and checks its validated range at one oxide thickness, and a
stack has several. `thermochemical_e`, `one_over_e`, `hydrogen_release`,
`sqrt_e` and `impact_damage` do not take a thickness. Rejected: building the power law at the first
layer's thickness, or at the total thickness (the CLI would invent a
thickness for the law that no layer has). `hydrogen_release` needs a current
density, which `Stack` does not set, so the library refuses it and the error
is printed after `[stack_mc]:`.

#### `[stack_mc.conduction]`: the signed-voltage run (#467)

Without it the section is as above and its output is unchanged (a test pins
it). With it the run solves the conduction stack of `frenkel::conduction` at
the signed `stack_mc.voltage` **once** (`StackIv::injection_by_group`) and
hands the result to the laws and the Monte Carlo (`Stack::with_conduction`):
the injected flux, the energy delivered at each layer's anode-side interface,
each layer's field and the current density all come from that one solve, so
a sweep over voltage and sign is an ordinary sweep.

| Key | Type / unit | Meaning |
|---|---|---|
| `[stack_mc.conduction].mechanisms` | array of tables, at least one | `kind = "direct_tunnelling"` (`fermi_energy` J, `transverse_mass` kg, optional `window_kt` in `k_B T`, a bare number — an uncertainty on it is refused, a cut-off has none to propagate: given, the energy window is exact and the summary reports whether the part above it was shown negligible; absent, the window extends while the bound on the omitted tail is above tolerance, and a run whose window reaches its cap without that is refused with an explicit energy-window error instead of reporting a value — issue #521), `"poole_frenkel"` (`trap_depth` J, `optical_permittivity` 1, `mobility_dos` 1/(V m s), `lowering` = `coulomb_centre` (default) or `schottky`) or `"trap_assisted_tunnelling"` (`trap_depth` J, `attempt_frequency` 1/s; its cell size is the stack's `a0`). Not Fowler-Nordheim (`conduction/stack.rs`, "Which mechanisms"). |
| `[stack_mc.conduction].electrodes` | `[origin, far]`, eV, default `[0, 0]` | Barrier shift of the electrode at `voltage` and of the grounded one (`ElectrodeOffsets`). |
| `[stack_mc.conduction].image_force` | `{ optical_permittivity, pieces }` | Image-force lowering of the barrier the mechanisms see (`ImageForce`); `pieces` (default 120, the order of the library's convergence tests, a numerical setting) is the piecewise-linear resolution. Absent: off. |
| `layers[i].barrier_offset` (eV), `.mass_ratio` (of `m0`) | numbers | The layer's conduction input; each is needed, uniform here or graded below. |
| `layers[i].grading` | `{ sub_pieces, barrier_offset, mass_ratio, eps_r }`, each of the three `{ start, end, bow }` | `GradedLayer`: `sub_pieces` uniform sub-layers; a quantity not graded is the layer's uniform one. `eps_r` defaults to the layer's `eps_r`. |

Every layer needs the same `a0` and `area` (one column lattice), the flux
is `|I| / (q A)` over that area, and there is no series resistance or shunt:
`voltage` is the voltage across the stack.

Decision: the fields the Monte Carlo reads are those of the conduction
profile, which include the built-in field of unequal electrodes (#441), not
those of the uncharged stack of `Stack::new`. One field solve serves both
halves. A graded layer's field is the mean over its sub-layers (the drop over
the thickness) and its delivered energy is that of its sub-layer at the
anode side. Image-force lowering does not enter the field.

Decision: the laws get magnitudes. `Stack::with_conduction` puts `|E_i|` and
`|E_i| t_i` in each `Drive`; the sign of the voltage enters only through the
flux and the energies, so a magnitude law cannot see it (the defect of #466
is not reintroduced on this path). `summary.json` keeps the signed field.

Decision: a stack that is its own mirror image (equal layers read from either
end, equal electrodes, a palindromic grouping) is evaluated at `-V` as its
mirror at `+V`, so the two signs are bit-identical rather than equal to the
rounding of the profile arithmetic.

`summary.json` gains `stack_mc.conduction`: `current_density`, `injected_flux`,
`median_t_bd` and `failing_layer` (the entry `n/2` of the sorted times and the
modal first-failing layer), `layers.layer_<i>.{field, energy, rate,
yield_branch, out_of_range_count, out_of_range}`. The yield branch is
`power_law` or `tabulated_high_energy` when the law distinguishes branches.
For coaxial geometry, `rate` is the mean of the cell rates with their
cylindrical hazard weights. The layer reports `yield_branch` when the cells
share a branch, and `yield_branches` when the cells span both branches.
The out-of-range entries give one offending drive value per quantity across
the cells. The report also contains
`mechanism_windows.mechanism_<j>.{window_kt_used, truncated, provenance}`
for each `direct_tunnelling` mechanism (the energy window it integrated to,
in `k_B T` above the cathode Fermi level, and whether the part above it was
not shown negligible — only an explicit window can set the flag: a set flag
makes that mechanism's share of the current a lower bound, not a result, and
prints a warning line, while the default adaptive window either converges or
refuses the run with an explicit energy-window error — and `provenance`,
`given` when a `window_kt` on the mechanism pinned the window or `adaptive`
when the window extended until it converged, which tells a pinned run from
an adaptive one that stopped at the same value; issues #521 and #584) and `not_in_effect`, the physics the run does not include,
derived from the models the run used (so a model that reaches `[stack_mc]`
leaves the list without an edit to it). Today it holds
`graded_film_as_one_percolating_film`, `non_ballistic_delivery`,
`hole_conduction`, `interface_step` and `semiconductor_electrode`. The yield
above 3.5 eV is in use and is not listed. Four of them are library-only, by
these calls: `frenkel::stack::OneLattice` (graded film as one percolating
film), and, on `frenkel::conduction::stack::StackIv`,
`with_holes` (hole conduction), `with_interface_steps` (interface step) and
`with_semiconductor` (semiconductor electrode, tracked in #474). No library call delivers
non-ballistic carriers, so that entry has no command-line or library route
yet. Every leaf is a scalar, so a sweep's `results.csv` has a column for each; `samples.csv` keeps `sample, layer, t_BD, censored`
and `defects_<i>`. `hydrogen_release` in a stack takes its current density
from the same solve. Example: `examples/stack_mc_polarity.toml`, which
reproduces the two rows of `crates/frenkel/examples/m8_polarity.rs`.

Decision: no pulsed stress inside `[stack_mc]`. `Stack` builds a constant
drive per layer and takes no `PulsedStress`; `stress.mode = "pulsed"` works
with `[integrator]` only. Rejected: a `[stack_mc]` pulse key (it needs a
scheduled drive in the library `Stack`).

### `[population]` (M6/M8, #829)

Use this optional section to vary the film from sample to sample and
compare early failures with the rest of the population. It takes the seed,
first sample and sample count of the run. There are two supported cases.

- `[integrator]` uses `frenkel::population::Population` with
  `stress.mode = "constant_voltage"` and `integrator.table = "samples"`
  (the default). The nominal field must be positive and finite if any of the
  six parameters is nonzero. The runner builds each sample's problem
  from scratch, so the CLI refuses `[initial_defects]` and `[radiation]`.
- `[stack_mc]` uses `frenkel::stack::StackPopulation` with planar geometry
  and no `[stack_mc.conduction]`. The layers share a sample draw and keep
  their own rate laws.

The six dimensionless parameters default to zero. With all spreads and
`extrinsic_fraction` zero the same samples have the same breakdown times
and defect counts as a run without the section. The distributions are
assumptions, described in [the population model](m1-m8-population.md).

| Key in `[population]` | Range | Meaning |
|---|---|---|
| `thickness_spread` | ≥ 0 | Relative standard deviation of thickness. The field changes while the layer count stays fixed. |
| `area_spread` | ≥ 0 | Relative standard deviation of area before rounding to whole cells. |
| `edge_spread` | ≥ 0 | Half-normal scale of the increase in the edge field factor above one. |
| `roughness` | ≥ 0 | Half-normal scale of fractional thinning, drawn independently per column. |
| `extrinsic_fraction` | [0, 1] | Probability of drawing an extrinsic sample. |
| `extrinsic_thinning` | [0, 1) | Fractional thinning applied to the extrinsic samples. |
| `report_times` | Optional array of finite, non-negative times in seconds | Times at which to count failures. Omit for counts alone. |

The library requires `spread × 8.6 < 1` for `thickness_spread`,
`area_spread` and `roughness` so a draw cannot give zero or negative
thickness or area. An area that rounds below one lateral cell also fails
the run. See [the runnable example](../../examples/population.toml).
To vary the spread itself across runs, use the sweep axis
`population.thickness_spread`.

### `[gap]` (M8, #859)

The optional `[gap]` section runs the gap Monte Carlo of `frenkel::gap`
(#373, `docs/design/m8-gaps.md`): breakdown across a **lateral gap** between
neighbouring lines or a **vertical gap** between levels. The facing area is
cut into `n` identical square tiles of `tile_cells x tile_cells` columns,
each a lattice whose thickness is the local spacing; every tile runs the
integrator under its own field at one constant voltage and temperature, and
the gap breaks down when its first tile does. It adds no physics: the
field, the rate law, the integrator and the random streams are the
library's, and the samples are `frenkel::gap::run` bit for bit.

| Key in `[gap]` | Type / unit | Meaning |
|---|---|---|
| `geometry` | `lateral` or `vertical`; required, no default | Which gap. Selects the two keys that give the facing area (below). |
| `a0` | number, m, optional | Cell edge. Default `frenkel::validation::SWEEP_A0`, 1 nm, `assumed`; reported as `gap.a0`. |
| `spacing` | number, m, required | Mean spacing `s` of the gap: `s / a0` must be a whole number of cells, at least one. |
| `spread` | number, m, >= 0, default 0 | Standard deviation `sigma` of the spacing (the roughness amplitude). Each tile draws its spacing from a Gaussian of mean `spacing`, rounded to whole cells and clamped to `1 ..= (spacing + 6 sigma) / a0` cells. `0` (or absent) is the uniform gap. Must not exceed `spacing`. |
| `tile_cells` | integer, >= 1, required | Tile side `T` in cells: each tile is a `T x T` lattice of columns. |
| `length`, `thickness` | numbers, m; `lateral`, both required | Length `L` along the lines and line thickness `h`; the facing area is `L h`. |
| `area`, `eps_r` | number m^2 and dimensionless; `vertical`, both required | Overlap area `A` (the facing area) and the relative permittivity of the dielectric. |
| `voltage` | number, V, required, not negative | Constant voltage across the gap. |
| `temperature` | number, K, required | Temperature of every tile. |
| `end_time` | number, s, positive, optional | Censoring time, as `[stack_mc].end_time`. Absent: no end. |
| `seed`, `samples`, `first_sample` | as `[integrator]` | Seeded sample controls. |
| `neighbour_rule` | as `[lattice]`, default `face` | One rule for every tile. |

A key of the other geometry is refused, and so is a missing one, naming the
key and the geometry (`` `gap.area` does not apply when `gap.geometry =
"lateral"` ``). The facing area must be a whole number of tiles of side
`tile_cells * a0`, at least one; a refusal names the keys that give the area
and the tile size together (`` `gap.length` and `gap.thickness`: ... tiles of
side `gap.tile_cells` x `gap.a0` ``; `` `gap.area` `` for a vertical gap), and
a spacing that is not a whole number of cells names `gap.spacing` and
`gap.a0`. A spread above the mean names `gap.spread` and `gap.spacing`. The
lateral field is the uniform `V / s`; the vertical field is the 1-D solution
of one layer of `eps_r` through `fields::solve_stack_uncharged`, which is
`V / s` up to a rounding.

**Supported rate laws.** `[gap]` needs `[rate_law]`, and the gap drive sets
a constant field and voltage and nothing else, so `thermochemical_e`,
`one_over_e`, `sqrt_e` and `impact_damage` run. `power_law` is refused as with `[stack_mc]` (it is
evaluated at one oxide thickness and a gap has one per spacing class),
`hydrogen_release` (it reads a current density) and `injection_energy` (it
reads the flux and energy of `[stack_mc.conduction]`) are refused too; each
refusal names `rate_law.law` and the four laws that run.

**Combinations.** The gap has its own tiles and its own stress, so it takes
no `[lattice]` and no `[stress]`. It cannot be combined with `[percolation]`,
`[integrator]`, `[stack_mc]`, `[growth]` or `weibull.samples` (`samples.csv`
holds one table, one row per sample), nor with `[circuit]`, `[initial_defects]`,
`[radiation]` or `[population]`, which the gap model cannot apply (every
tile starts without defects, and the spacing spread is the gap's own
sample-to-sample variation). Each refusal names `[gap]` and the section.
It may run beside `[stack]` and `[projection]`, which write no per-sample
table. Where several conflicting sections are given, the one that would
write a second table is named first.

Decision: `gap.spread` is reported with `source = "assumed"` even when the
user states it, like the six parameters of `[population]`. The Gaussian
spacing distribution is an assumption of the model (`docs/design/m8-gaps.md`,
section 3: no read paper fixes the form or the amplitude), so the report
must not present the user's number as a measurement. Rejected: reporting it
`user` (the report would then carry no mark that the distribution is
assumed). The other geometry keys are `user`.

Decision: a `[gap]` block with its own `weibull` sub-block, not the
top-level `weibull` block, which means "the `[weibull]` section ran". The
fit is of the `t_BD` the run produced (`data_source = "gap"`) and is always
attempted, so a sweep over `gap.spacing` or `gap.voltage` gets
`gap.weibull.fit.eta` and `gap.weibull.fit.beta` as columns. Rejected: a
`[weibull]` section beside `[gap]` to get the fit (it would be a second
sample table).

**Sweep and replay.** Every key of `[gap]` is a sweep axis (`gap.voltage`,
`gap.spacing`, `gap.spread`, `gap.seed`, ...), the run goes through the
same `run_text_threads` path as every other section, and the manifest
records the resolved input, `seeds.gap` (`seed`, `first_sample`,
`samples`) and the report hashes like any other run. `sweep
--from-manifest` replays it and reproduces every recorded hash at another
thread count (`crates/frenkel-cli/tests/sweep.rs`). Example:
[`examples/gap.toml`](../../examples/gap.toml), a lateral gap of three
tiles with a spread; `tests/gap.rs` also runs the vertical geometry of the
same facing area.

### `[stack]` (M3, #216)

| Key | Type / unit | Meaning |
|---|---|---|
| `[stack].voltage` | number, V | Applied on the electrode before the first layer; the last electrode is at 0 V. |
| `[stack].layers` | array of `{ thickness, eps_r }`, m and dimensionless | Layers in order from the electrode at `voltage`. |
| `[stack].sheet_charge` | array of numbers, C/m^2, optional | One per interface (one fewer than the layers), or absent for none. |
| `[stack].structure` | path, in place of `layers` | A structure file (#878; "Structure files" below). |

The stack is solved by `frenkel::fields::solve_stack`. It is independent of
the other sections and may run alone or beside them. It is not yet the field
of `[integrator]`: the integrator's uniform field is `V / t_ox` of
`[stress]`. Joining the two is a later schema addition.

### Structure files (#878)

`[stack]` and `[stack_mc]` take their layers from a structure file, the JSON
layer stack of `frenkel::structure` (`format_version` 1;
`docs/design/shared-blocks.md`, section 13), with `structure = "path"` in
place of a non-empty `layers` array. Each section requires exactly one of
these keys. A relative path resolves against the input file's directory, so
input given as text needs an absolute path. The `structure` key is additive
under `schema_version = 1`. Rust callers can enable the `structure` Cargo
feature to use the reader directly.

| File field | Rule |
|---|---|
| `format_version` | the integer 1. An unknown version is refused first, then any unknown field |
| `length_unit_m` | finite, above 0: metres per coordinate unit, for every length |
| `entry_face` | `top` or `bottom`, required; recorded in `summary.json` and read by no run |
| `lateral_extent`, `lattice_constant` | finite, above 0, optional: the side of a square cross-section and the cubic cell edge |
| `layers` | at least one, listed bottom to top |
| `doping` | optional array, not read |
| `layers[].name` | `[A-Za-z0-9_.-]+`, unique, not `outer_boundary` |
| `layers[].material` | `{ "key", "phase" }`; a layer has `material`, `eps_r` or both |
| `layers[].thickness` | finite, above 0; the format lets the bottom layer omit it |
| `layers[].eps_r` | `[re, im]`; `re > 0` and `im = 0`; wins over `material` |

A repeated key and a `null` value are refused. With `lattice_constant`, every
thickness (and `lateral_extent`, if given) is a whole number of cells: the
ratio is taken in coordinate units and accepted when `n >= 1` and
`abs(r - n) <= 1e-6 n` (section 13.1). With both keys each layer's lattice is
built from the integer counts, so the run's thickness is `nz a0` and its area
`nx ny a0^2`, with `a0 = lattice_constant * length_unit_m`. A file run is bit
for bit the inline run with exactly those binary64 values.

The five choices the format leaves to this reader
(`docs/design/shared-blocks.md`, section 13.5):

1. **No `lattice_constant` or `lateral_extent`.** `[stack]` runs, with each
   thickness `thickness * length_unit_m`; `[stack_mc]` is refused. No cell
   size or area is taken from the run.
2. **An open bottom layer** is refused, naming the layer.
3. **Electrodes.** The file's **top** layer is at the electrode at `voltage`
   and its bottom layer at the grounded one, so `layers[0]` of the run is the
   file's last layer. `entry_face` does not change this. `sheet_charge` and
   the indices `{section}.layers[i]` count from the `voltage` electrode; with
   `geometry = "coaxial_cylindrical"` the top layer is the inner shell. To
   put the bias on the bottom electrode, use a negative `voltage` where the
   section accepts one.
4. **Materials.** `frenkel::materials` records no phase, so only the phase
   `unspecified` is mapped, for the keys `HfO2`, `Al2O3`, `SiN`, `SiO2` and
   `SiCOH`. The set must hold exactly one permittivity, which today only
   `HfO2` does; the others, and every other `(key, phase)`, need an inline
   `eps_r`.
5. **Run settings.** `[rate_law]` is the law of every layer, and
   `[stack_mc.layer_settings.<name>]` gives one layer its own `rate_law`,
   `barrier_offset`, `mass_ratio` and `grading`, checked as the same keys of
   an inline layer. A name the file does not have is refused.
   `grading.eps_r`, as for an inline layer, replaces the layer's permittivity
   in the conduction solve.

A run reads each structure path once, matching paths as written in the input.
When both sections give the same path, they use the same file contents.

`summary.json` gains `structure_files`, one entry per loading section:
`section`, `path`, `sha256`, `entry_face` and `layers` (`name`, `thickness`,
`cells`, `eps_r`, `permittivity`). `permittivity.source` is `inline` or
`library`, the latter with `set`, `reference`, `kind` and `conditions`; the
parameter `{section}.layers[i].eps_r` then has `source = "citation"`. A sweep
captures the file in its manifest and hashes it into the run id, as for
`radiation.damage_export`.

Rejected: taking a missing cell size from the run (two sources for one
lattice); a key choosing the electrode end (no input needs it beside the sign
of `voltage`); mapping a phase onto a set that records none.

### `[circuit]` (M5, #350)

The stress delivered through a source resistance or a current limit
(compliance). The section grows one spot in the `[lattice]` film, in column
(0, 0), with `frenkel::growth::GrowthLaw::simulate` through M4's circuit
(`compliance::StackCircuit`), stops it at `alpha t_obs < stop_eps`, and
reports `compliance::final_spot` and `growth::classify`. The film has no
pre-breakdown channel and no other defect, so the resistance is the spot's
alone. It needs `[lattice]` and cannot be combined with `[stack_mc]`. It adds
a section and no `schema_version` meaning change.

State the numeric parameters for the selected law. Each supplied physical
parameter is reported as `user` in `parameters`.

| Key | Unit | Meaning |
|---|---|---|
| `series_resistance` | ohm, > 0, optional | `R_s` of `SeriesCircuit`. Absent: none. |
| `compliance_current` | A, > 0, optional | Drive is `Drive::Current` at this value, with `voltage` as the bound on `V_c`. Absent: `Drive::Voltage(voltage)`. |
| `voltage` | V | The drive, or the bound with a compliance. |
| `temperature`, `eps_r`, `barrier_offset` (eV), `mass_ratio` | K, 1, eV, 1 | The film (`ConductionLayer::from_ev`; the thickness is `[lattice].thickness`). |
| `D0`, `E_a`, `f1` | m^2/s, J, 1 | `GrowthLaw`. |
| `r_th`, `f2` | K/W, 1 | `SpotHeating` (ambient is `temperature`). |
| `spot_law` | optional string | `"fixed"` (default) or `"coupled"`. Below the cut-off, the coupled contact's zero-bias conductance equals the spot conductance. At and above the cut-off both laws are ohmic. |
| `qpc_modes` | 1 | Mode count, required for `fixed`. Omit for `coupled`, which derives it from the spot conductance. |
| `qpc_phi`, `qpc_alpha`, `branch_cutoff` | J, 1/J, 1 | Contact barrier, curvature and cut-off in units of the conductance quantum. Required for both laws. |
| `g_initial`, `dt`, `steps` | S, s, integer | Growth stepping, `steps` at least 1. |
| `t_obs`, `stop_eps` | s, 1 | `StopCriterion` and the regime window. |
| `i_fail`, `hard_fraction` | A, (0, 1) | `RegimeCriteria`. |
| `t_warn`, `i_runaway`, `max_radius` | K, A, m | `ValidityLimits`; a set flag shows as `out_of_range`. |

With neither `series_resistance` nor `compliance_current` the source is ideal:
the section does nothing and the output is unchanged. For an active circuit,
supply the growth and contact parameters for the selected law. A zero or
negative `series_resistance` or `compliance_current` is refused. The run
must last at least `t_obs` (`steps * dt`).

The law applies during growth, during read-out of the median ensemble member,
and to read currents and delivered energy under `stress.mode = "closed_loop"`.
When supplied, `spot_law` appears in the `circuit` and `closed_loop` summary
blocks for those runs. Omission selects the fixed law and omits the field.
The [coupled example](../../examples/circuit_coupled.toml) keeps the spot
below the cut-off during growth and read-out.

`summary.json` has a `circuit` block: `drive` (`voltage` or `compliance`),
`series_resistance`, `compliance_current`, `regime` (`stable_soft`,
`progressive`, `hard`), `t_fail` (when `I_BD` reaches `I_fail` inside
`t_obs`), `stopped`, and, if growth stopped within the steps,
`t_stop`, `final_spot_conductance`, `final_spot_resistance`
(`V_spot / I_BD`), `final_spot_current`, `final_spot_voltage`, `branch`
(`qpc` or `ohmic`), plus `steps` and `out_of_range`. A field that does not
apply is absent, not `null`. If growth has not stopped, `stopped` is
`false` and no resistance is reported. No magnitude is claimed: the
direction (a lower compliance gives a higher final resistance) is the
model's own and is tested; the magnitude waits on a read source
(`docs/literature/m5-compliance-trend.md`). `examples/circuit.toml` runs it.
With `ensemble_samples` and `ensemble_seed`, the `ensemble` block includes
resistance quantiles. Supply `read_voltage_low` and `read_voltage_high` to
read the median member at those terminal voltages.

### `[capacitive]` (M5/M6, #898)

A charged capacitance `C`, with series `R` and `L`, discharging through a
spot that grows while it is the loop's load. The CLI computes no physics of
its own: each segment is one call of `frenkel::compliance::discharge_with`
(`discharge_spot_with` when `g_parallel_s` or a barrier is given) or of the
`continue_*` form. Model, assumptions and sources:
[`m5-thermal.md`](m5-thermal.md) section 4,
[`m4-post-breakdown-barrier.md`](m4-post-breakdown-barrier.md) section 8 and
[`m7-continued-stress.md`](m7-continued-stress.md). The section runs alone
(it cannot be combined with any other, `[lattice]` included: the film
thickness is `t_ox_m`). It adds a section and no `schema_version` meaning
change.

Keys without "default" or "optional" are required. A number may carry an
`uncertainty`, which is reported and not propagated.

| Key of `[capacitive]` | Unit | Meaning |
|---|---|---|
| `c_f` | F, > 0 | Capacitance `C`. |
| `v0_v` | V, > 0 | Initial capacitor voltage `V0`. |
| `r_series_ohm` | ohm, >= 0 | Series resistance `R`. |
| `l_series_h` | H, >= 0, default 0 | Series inductance `L`. |
| `g_initial_s` | S, > 0 | Initial spot conductance. |
| `g_parallel_s` | S, >= 0, default 0 | Linear leakage `G_P` across the spot. |
| `t_ox_m`, `d0_m2_s`, `e_a_j`, `f1` | m, m^2/s, J, 1 | `GrowthLaw`. |
| `temperature_k`, `r_th_k_w`, `f2` | K, K/W, 1 in (0, 1] | `SpotHeating`; `temperature_k` is the ambient `T0`. |
| `t_obs_s`, `stop_eps` | s, 1, > 0 | `StopCriterion`: stopped when `alpha t_obs < stop_eps`. |
| `t_warn_k`, `i_runaway_a`, `max_radius_m` | K, A, m, > 0 | `ValidityLimits`. The transient reports no spot radius, so `max_radius_m` sets no flag. |
| `dt_s` | s, > 0 | RK4 time step. It must resolve the loop's fastest time scale (`discharge_with` docs); a large `energy_residual` shows that it does not. |
| `steps` | integer, >= 1 | Steps of the first segment. |
| `recharge` | table, optional | Supply during the first segment: `v_supply_v` (V), `r_charge_ohm` (ohm, > 0). |
| `barrier` | table, optional | Surviving barrier: `points` (`[V, A]` pairs, strictly increasing, with `[0, 0]`), `provenance` (a source, or `assumed: <reason>`), `rel_uncertainty` (1). A voltage outside the table is an error, never extrapolated. |
| `pulses` | array of tables, optional | The later segments, in order. |

| Key of `[[capacitive.pulses]]` | Unit | Meaning |
|---|---|---|
| `pause_s` | s, >= 0, default 0 | Time with the source disconnected before the segment. |
| `v0_v` | V, optional | Voltage the source is recharged to at the boundary. Absent: carried over. |
| `steps` | integer, >= 1 | Steps of the segment. |
| `dt_s` | s, > 0, default `capacitive.dt_s` | Time step of the segment. |
| `recharge` | table, optional | Supply during this segment only. |

#### Segments

There are two different ways to recharge. `recharge` is a **supply in the
circuit while a segment is being stressed** (`Recharge`); it is not inherited
by later segments. `pulses[i].v0_v` is an **instantaneous reset between
segments** (`CoupledState::recharged`), and `pause_s` alone is
`CoupledState::after_pause`. Across either, the spot conductance and the
inductor current are kept; `C`, `R`, `L`, the barrier and `G_P` are the same
in every segment. Time is absolute from the start of the first segment.

#### `summary.json`, block `capacitive`

Energies in J, times in s, currents in A, temperatures in K.

- `label` (`model prediction`) and `validation` (`analytic regression only`),
  the two fields of `CoupledReport`; `barrier_provenance` with a barrier. No
  magnitude is calibrated to data.
- `segments[]`: `start_time`, `end_time`, `steps`, `reset_work`,
  `initial_energy`, `supplied`, `delivered`, `series_loss`, `charge_loss`,
  `remaining`, `inductor`, `energy_residual`, `peak_current`,
  `peak_path_current`, `peak_temperature`.
- `final_state`: `time`, `conductance` (S), `resistance` (ohm),
  `capacitor_voltage` (V), `inductor_current`.
- `peak_current` (`|i_loop|`), `peak_path_current`, `peak_temperature`,
  `continuity_residual` (relative): maxima over every segment.
- `stopped`, and when true `t_stop` and `final_spot_resistance` (`1 / G_BD`,
  ohm): `compliance::stop_index` on the joined history, the first sample with
  `alpha t_obs < stop_eps`. `alpha` is zero when the spot voltage is zero, so
  **with `l_series_h > 0` the current, and `alpha`, are zero at the first
  sample and the criterion holds at `t = 0`**. This is the library's
  criterion, unchanged; read the trajectory for such a run.
- `governing_limit`: `tau_c`, `tau_growth`, `ratio`, `governing`
  (`stored_energy` or `current_limit`), from `R`, `C` and `alpha` at the first
  sample. Absent when `R` or that `alpha` is zero (so always with
  `l_series_h > 0`).
- `energy`: `initial` (stored energy at the start, counted once), `supplied`
  (in-segment supplies, signed), `reset_work` (stored energy added by the
  voltage resets, signed: `C (V_after^2 - V_before^2) / 2` of the capacitor
  voltages, zero without a reset), `delivered` (to the spot node, `G_P` included),
  `series_loss`, `charge_loss`, `final_capacitor`, `final_inductor`, and
  `residual = initial + supplied + reset_work - delivered - series_loss -
  charge_loss - final_capacitor - final_inductor`. It equals the sum of the
  segments' `energy_residual` to rounding. Each cumulative total, and
  `residual`, is summed exactly (to within an ulp) from the per-segment terms;
  `reset_work` and `residual` take each reset from the two storage energies
  with their rounding errors kept. So large terms that cancel do not round
  away a small one, and the cumulative `reset_work` can differ from a sum of
  the rounded per-segment values.
- `out_of_range`: a validity flag was set at some sample.

Every number in the block and in `samples.csv` is finite. If a derived one is
not representable (for example `tau_growth = 1 / alpha` for a subnormal
`alpha`, or a stored energy that overflows), the run fails with an error naming
the field, and no report is written.

#### `samples.csv`

One row per time sample (not per Monte Carlo sample):
`segment,t,v_cap,i_loop,i_path,g_bd,v_spot,t_spot,alpha,out_of_range`, in
index, s, V, A, A, S, V, K, 1/s, boolean. `segment` is 0-based. `i_loop` and
`i_path` are signed and differ only by the leakage `G_P v_spot`. A boundary
appears twice: the last sample of one segment and the first of the next
(at `pause_s` later).

`t` is the library's absolute `f64` clock. A step smaller than the spacing of
representable times there (after a long pause, say) leaves `t` unchanged: the
rows, and the segment's `end_time - start_time`, then show zero duration while
the circuit state still changes.

#### Provenance

Every input number but the step counts, barrier points included, is in
`parameters` under its key path with `source = "user"`. The step counts are in
`capacitive.segments[].steps`. A defaulted `l_series_h` or `g_parallel_s` is
zero and not listed. Example:

```toml
schema_version = 1

[capacitive]
c_f = 1.0e-5
v0_v = 2.0
r_series_ohm = 1.0e5
g_initial_s = 1.0e-6
t_ox_m = 2.0e-9
d0_m2_s = 1.1e-15
e_a_j = 8.01088317e-20
f1 = 1.0
temperature_k = 300.0
r_th_k_w = 2.0e8
f2 = 0.5
t_obs_s = 1.0
stop_eps = 5.0e-2
t_warn_k = 1500.0
i_runaway_a = 1.0e-3
max_radius_m = 1.0e-9
dt_s = 1.0e-2
steps = 3000

[[capacitive.pulses]]
pause_s = 1.0
v0_v = 2.0
steps = 3000
```

### `[network]` (M4/M6, #883)

`frenkel::network`: a sample on a supply line that also carries other
conducting elements. A source feeds node 0 through `source_resistance`,
adjacent nodes are joined by `segment_resistance`, and each node has one
shunt. The CLI computes no circuit of its own. There are two modes, chosen
by the keys given: an explicit ladder (`sample` and `shunts`) or a capacity
query (`[network.capacity]`).

| Key | Type / unit | Meaning |
|---|---|---|
| `[network].source_voltage` | number, V, > 0 | Source voltage. |
| `[network].source_resistance` | number, ohm, >= 0 | Resistance between the source and node 0. |
| `[network].segment_resistance` | number, ohm, >= 0 | Line resistance between adjacent nodes. `0`: every node is one node. |
| `[network].parallel_conductance` | number, S, >= 0, default 0 | Linear leakage across the sample, in addition to the sample's shunt. |
| `[network].sample` | integer | Zero-based node of the sample. |
| `[[network.shunts]]` | one table per node, at least one | Node 0, the source end, first. |
| `[network.capacity].position` | `near` or `far`, required | The sample at node 0, or after all the spots. |
| `[network.capacity].target_fraction` | number in (0, 1) | Delivered fraction the sample must still get. |
| `[network.capacity].n_limit` | integer, 1 to 100 000, default 10 000 | Bound of the search. |
| `[network.capacity].sample`, `.spot` | shunt tables | The sample's own shunt, and each of the identical spots. |

A shunt table has `law` and that law's keys, and no other:

| `law` | Keys | Current |
|---|---|---|
| `linear` | `conductance` (S, >= 0) | `g v`. `0` is an unloaded node. |
| `ohmic` | `resistance` (ohm, > 0) | The ohmic spot, `frenkel::conduction::qpc::ohmic_current`. |
| `qpc` | `qpc_modes` (1, >= 0), `qpc_phi` (J), `qpc_alpha` (1/J, > 0) | `frenkel::conduction::qpc::QuantumPointContact`, as in `[circuit]`. |

**Voltage ownership.** An explicit ladder runs alone, or drives
`[integrator]`. A coupled input gives `[lattice]`, `[rate_law]`,
`[stress]` with `mode = "constant_voltage"` and `temperature`, and
`[integrator]` (with its optional `[population]`, `[initial_defects]` or
`[radiation]`). The network owns the voltage: `stress.voltage` is refused,
and the delivered voltage sets the drive and the field across the lattice.
The ladder is solved once, with the sample at its **pre-breakdown** shunt,
and stays fixed for the whole stress: the growing leakage of the sample
during stress is not fed back. No other section may be combined with
`[network]`, `[circuit]` included, and a capacity query is standalone.
See `examples/network.toml`.

**Capacity** is `UniformLine::largest_n`: the largest number of identical
spots for which the delivered fraction is at least the target, found by
doubling then bisection up to `n_limit`. The line has one node per spot plus
the sample, so the bound also bounds the memory and time of a run. The
default 10 000 and the maximum 100 000 are numerical choices, not physics.
`summary.network.capacity.outcome` is `maximum`, with `max_spots` (which
may be 0: the sample alone meets the target and one spot does not), or
`target_missed_without_spots`, with no `max_spots` and no solve. A target
still met at `n_limit` is an error, not a capped answer, and no report is
written. This happens for any bound with a `near` sample on a resistive line
whose fraction levels off above the target.

**Output.** `summary.network` has `mode` (`ladder` or `capacity`), for
capacity the `capacity` block (`outcome`, `max_spots`, `position`,
`target_fraction`, `n_limit`), and the solved ladder (for capacity, the one
with `max_spots` spots): `sample`, `node_voltages` (V), `delivered_voltage`
(V), `delivered_fraction` (`delivered_voltage / source_voltage`),
`shunt_currents` (A, node order) and `parallel_current` (A). The parallel
leakage is counted once, in `parallel_current`; it is **not** part of the
sample's entry in `shunt_currents`. A network-only run writes `summary.json`
and no `samples.csv`.

`summary.parameters` lists the numeric inputs under their key paths
(`network.source_voltage`, `network.shunts[1].qpc_phi`,
`network.capacity.spot.conductance`, ...) with units and source `assumed`,
and keeps a stated `uncertainty`. The uncertainty is recorded only, not
propagated. A solved ladder adds `network.delivered_voltage` with source
`formula` and a `reference` that says it is computed.

### `[recovery]` (M9, #887)

`frenkel::recovery` ([design](m9-recovery.md)): the two-state defect model of
McPherson 2023 (doi:10.1063/5.0150268) on `[lattice]`, under a square-wave
oxide **field**. The CLI computes nothing of the model.

| Key | Type / unit | Meaning |
|---|---|---|
| `[recovery].capture_rate` | number, 1/s, > 0, required | Capture rate `c` of the metastable state. **It has no measured source**: the paper gives none. There is no default, and it is reported as `assumed`. |
| `[recovery].on_field`, `.off_field` | number, V/m, signed, required | Oxide field while on and while off. A negative value is a reversed field. |
| `[recovery].on_time`, `.off_time` | number, s, > 0 and >= 0 | The wave, as times. |
| `[recovery].period`, `.duty` | number, s, > 0; in (0, 1] | The wave, as period and duty. Give one pair, not both. |
| `[recovery].temperature` | number, K, > 0, required | Temperature. |
| `[recovery].reversed_field` | `literal` (default) or `magnitude` | How the rate equations are read at `E < 0`. Both are assumed (design note, section 5). |
| `[recovery].seed`, `.samples` | integers, required | As `[percolation]`. |
| `[recovery].first_sample` | integer, default 0 | Index of the first sample. |

**The reference is the duty identity, not "recovery off".** Each sample is
run twice with the same seed: under the wave, and under the **same model with
recovery on** at the constant on field (duty 1, same period). The second time
divided by the duty `D` is the duty-identity lifetime. In this model recovery
**shortens life relative to the duty identity**: the metastable state built
up in the on time is still captured while it decays in the off time
(design note, sections 4 and 5). This says nothing about a run with recovery
switched off (`k_BA = 0`), which is a different model that the CLI does not
offer.

**Output.** `summary.recovery` has `seed`, `first_sample`, `samples`,
`neighbour_rule`, `cells`, `period`, `duty`, `reversed_field` with
`reversed_field_source` (`assumed`), `reference` (the definition above, as
text), `percolated`, `never_percolated`, `duty_identity_never_percolated`
and `quantiles`: for each level `p` of the `t_bd_quantiles` levels, `t_bd`,
`duty_identity_t_bd` and `ratio_to_duty_identity` (type 7). A sample that
never percolates counts as an infinite time, and a key whose quantile falls
on one is absent. `samples.csv` has `sample`, `defects`, `t_BD` (`inf` for a
sample that never percolates), `duty_identity_t_BD` (divided by `D`; empty if
it never percolates) and `censored`. `summary.parameters` lists the numeric
inputs, the capture rate as `assumed` and the others as `user`, and the
paper's constants `recovery.nu0`, `dH0_1`, `p0_1`, `dH0_2`, `p0_2` and
`eps_r` with their citation. A stated `uncertainty` is recorded, not
propagated.

**Refusals.** `[lattice]` is required and no other section may be given,
`[stress]` (with `stress.frequency_term`), `[circuit]` and `[network]`
included. Unknown keys, out-of-range values, a rate that overflows and a
stress without time-scale separation (`CycleError::NoSeparation`) are errors
that name the key. Recovery of trapped charge or of a permanent site and the
frequency term are outside the model. See `examples/recovery.toml`.

### `[growth]` (M7, #828)

The optional `[growth]` section runs a dielectric breakdown model (DBM)
ensemble on its own grid. See [the growth design](m7-growth.md) and the
[three-conductor example](../../examples/growth.toml). The numbers in the
example are illustrative. The CLI passes the specification and options to
`dbm_stats::run_ensemble_with` and reports `contact_statistics` and `touched`.

| Key under `[growth]` | Type / unit | Meaning |
|---|---|---|
| `nx`, `ny`, `nz` | positive integers | Cell counts. Use `nz = 1` for 2-D. The grid can have at most 262,144 cells. |
| `h` | positive number, m | Cubic cell edge. |
| `conductors.<name>.min`, `max` | triples of integers | Lower and upper corners in zero-based cell coordinates `[x,y,z]`. Include `min` and exclude `max` on each axis. Boxes must be nonempty, inside the grid and pairwise disjoint. |
| `conductors.<name>.voltage` or `charge` | number, V or C | Give exactly one. A charge makes this conductor float. Give zero explicitly for an isolated conductor. At most one may float, only in ideal mode, and a nonzero charge needs `permittivity`. |
| `origin` | name | Fixed-voltage conductor where growth starts. |
| `stop_on` | optional array of names | Stop at the first contact with any listed conductor. Defaults to all except the origin. `[]` lets growth continue after any contact. Listing the origin is an error. |
| `eta` | nonnegative number | Growth exponent. |
| `max_steps` | positive integer | Limit on the number of grown cells, at most 2^32 − 1. |
| `threshold` | optional nonnegative number, V/m | Minimum candidate field, in addition to the model's field cutoff. |
| `channel` | optional table | Omit for ideal mode. A finite channel requires both `conductivity` and `dielectric_conductivity`, positive numbers in S/m. |
| `tolerance` | optional positive number | Relative tolerance of the stencil solve. The library default is 1e-12. The ratio of channel to dielectric conductivity must be at most 1e6 and its product with the tolerance at most 1e-6. |
| `permittivity` | optional positive number, F/m | Ideal mode only. |
| `charge_budget`, `energy_budget` | optional positive numbers, C and J | Stop on reaching the limit on absolute origin charge or energy. Either needs ideal mode and `permittivity`. |
| `seed`, `samples`, `first_sample` | as for `[percolation]` | Give the seed and a positive sample count. The first index defaults to 0 and the last must fit in a `u32`. Use a distinct seed for growth when combining runs. |
| `save_paths` | optional integer, default 0 | Save this many paths starting at `first_sample`, up to 16 or `samples`, whichever is smaller. |

The CLI checks the cell product for overflow and applies the limit before
expanding any box. Each worker needs field arrays the size of the grid. The
limit bounds those arrays per worker, while the ensemble retains records for
all samples regardless of `save_paths`.

Use a named table such as `[growth.conductors.right]` so that
`growth.conductors.right.voltage` works as a sweep axis. A name is a nonempty
sequence of ASCII letters, digits, underscores and hyphens. Library indices
start at zero in case-sensitive lexicographic order of the names, independent
of table order. Within each box, cells are in increasing grid index
`x + nx * (y + ny * z)`.

Only one section can write `samples.csv`. Growth excludes `[percolation]`,
`[stack_mc]`, `weibull.samples` and an `[integrator]` that writes samples.
An integrator with `table = "quantiles"` can accompany growth.

#### Growth output

`summary.json` has a `growth` block with the seed, first sample, sample count,
grid dimensions (`cells`), origin and the following statistics.

- `outcomes` lists each observed exact contact set. Its `conductors` array
  holds names in index order, e.g. `["left","right"]` for both electrodes or
  `[]` for no contact. Each entry reports `count`, `probability` and a Wilson
  `interval_95` with `lower` and `upper`. Unobserved sets are omitted.
- `touched.<name>` reports the same quantities for contact with that conductor
  alone or in combination. Every non-origin conductor appears, even with
  zero contacts. These scalar leaves give the sweep its probability columns,
  e.g. `growth.touched.right.probability`. A run may touch several conductors,
  so these probabilities need not sum to one. The exact sets stay in JSON.
- `stop_reasons` counts all five reasons, including zeros, under `contact`,
  `step_limit`, `no_candidate`, `charge_budget` and `energy_budget`.
- `step_quantiles` gives `p05`, `p50` and `p95` over all samples including
  zero-step runs. At probability `p` (0.05, 0.50 or 0.95),
  `frenkel::compliance::quantile` linearly interpolates the sorted step
  counts at zero-based position `(samples − 1) p` (Hyndman–Fan type 7).

`samples.csv` has columns
`sample,stop_reason,steps,first_contact,first_contact_step,path_resistance`.
First contact includes contacts outside `stop_on` and contacts already present
at step zero. The earliest step wins, then the lowest conductor index. With
no contact the last three cells are empty. A finite channel reports the
first contact's path resistance in ohms, the library's upper bound on network
resistance. In ideal mode this cell is empty.

Positive `save_paths` adds `grown.csv` with columns `sample,step,cell`. Each
row is a cell in `DbmRecord::grown`, in sample then growth order. Steps
start at one. A sample that grows no cells contributes no rows.

### Versioning policy

New optional keys and sections may be added without a bump (#241 adds
`stress.mode = "pulsed"` and `[stack_mc]` this way; the inputs and examples
of #211 and #216 parse and run unchanged). A key whose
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
- Integrator: `sample,defects,N_BD,t_BD,Q_BD,censored`, with `Q_BD` present
  only when the stress sets a current density. `N_BD` is `defects` over the
  lattice volume, as for percolation. A sample with no breakdown has
  `censored` = `true`, `defects` at the end of observation and an empty
  `Q_BD` cell, since the library reports no charge without breakdown. Its
  `t_BD` is the stress end time, where observation stopped (the Weibull
  convention above). Under a stress with a finite end (a schedule whose last
  segment has a `duration`) that is a finite time. Under an open-ended
  stress (`constant_voltage`, `voltage_ramp`, a schedule whose last segment
  has no `duration`) the end time is infinite, and a sample can still fail
  to break down: the rate can stay zero for good, as in a schedule that
  ends resting at 0 V, or a constant 0 V. Such a sample never breaks down,
  and the row says so: `censored` = `true`, `t_BD` = `inf`. `inf` is the
  only non-finite value the CSV can hold; Rust's `str::parse`, Python's
  `float` and numpy all read it as positive infinity. Such a row cannot go
  into a Weibull fit: no Weibull law survives to infinite time with nonzero
  probability, and `[weibull].samples` refuses a non-finite value. To fit,
  end the stress at a finite time, so the sample is censored there. With
  `integrator.table = "quantiles"` (#697) there is no `samples.csv`: the run
  keeps no per-sample row, and its quantiles of `t_BD` are in
  `summary.json` (`t_bd_quantiles`, below).
  With `stress.mode = "constant_current"` (#921) the columns are
  `sample,defects,N_BD,t_BD,Q_BD,V_BD,censored,stress_failure`. `V_BD` is the
  stack voltage `V_c` in effect at breakdown, the operating point of the
  defects before the last one; it is empty without breakdown.
  `stress_failure` is empty, or `no_operating_point`. A sample with a
  failure stopped before the end of the stress and did not break down:
  `censored` = `true`, with `t_BD`, `Q_BD` and `V_BD` empty. It has no
  censoring time, since its stop depends on its own defects.
- `[stack_mc]`: `sample,layer,t_BD,censored,defects_0,...,defects_<n-1>`,
  one `defects_<i>` per layer (`SampleResult::defects` of that layer).
  `layer` is the 0-based index of the layer that broke down first
  (`StackSample::layer`, the lowest index on a tie) and is empty for a
  censored sample, the way `Q_BD` is empty without breakdown. `t_BD` and
  `censored` follow the integrator encoding above: a sample with no
  breakdown is censored at `end_time`, or at `inf` when there is none. There
  is no `Q_BD`: the stack sets no current density. A pulsed integrator run
  has the integrator columns, without `Q_BD`.
- `[population]` appends `thickness_ratio,area_ratio,edge_enhancement,extrinsic`
  to either sample table. The first three are the thickness draw relative
  to nominal, the realised area relative to nominal after rounding, and
  the edge field multiplier. In a stack, each layer rounds separately and
  the CSV gives layer 0's area ratio. For the integrator, `N_BD` uses the
  realised lattice volume. The last column is a boolean.
- `[gap]`: `sample,tile,t_BD,censored`. `tile` is the 0-based index of the
  tile that broke down first (`GapSample::tile`, the lowest index on a
  tie) and is empty for a censored sample, the way `layer` is for
  `[stack_mc]`. `t_BD` and `censored` follow the integrator encoding: a
  sample with no breakdown is censored at `end_time`, or at `inf` when
  there is none. There is no `Q_BD` and no defect count: the gap drive
  sets no current density, and `frenkel::gap::GapSample` carries neither.
- `[stack]` has no per-sample rows. A run with no per-sample rows writes no
  `samples.csv`.

`summary.json` has a `stack_mc` block when `[stack_mc]` ran: `law`,
`voltage`, `layer_field` (V/m, from `Stack::layer_fields`), `paths` (the
integration path of each layer), seed, `first_sample`, `samples`,
`neighbour_rule`, `cells` per layer, `broken_down`, `failing_layer_counts`
(per layer, summing to `broken_down`), `failing_layer_fractions` (over
`samples`), `failing_layer_fractions_of_broken_down` and `layer_laws`, `time_calibrated` and
`out_of_range`. Every number in it is finite. `summary.json` has an
`integrator` block (law, stress mode, the path the
library chose, seed, samples, cells, how many samples broke down,
`time_calibrated` and `out_of_range`) and a `stack` block (`field`,
`voltage_drop` and `interface_field` per layer and interface,
`capacitance_per_area`), the fields of `fields::StackSolution`.
`time_calibrated` is `SampleResult::time_calibrated`: false when the law's
`lambda_ref` is `assumed`. A user `lambda_ref` is `assumed` inside the
library (next section), so it is reported `false` too: a value the user
typed is not a calibration the library can vouch for. `out_of_range` lists
each quantity the library found outside the law's validated range in any
sample, once, as the library's message.

`summary.json` has a `gap` block when `[gap]` ran: `geometry` (`lateral` or
`vertical`), `law`, `voltage`, `temperature`, `end_time` (absent for no
end), `tiles` (`n`), `tile_cells` (`T`), `mean_spacing_cells`,
`max_spacing_cells` (the largest spacing class a tile can draw: the mean
when the spread is zero), `seed`, `first_sample`, `samples`,
`neighbour_rule`, `broken_down`, `censored` (the samples that did not break
down), `time_calibrated` (as the `integrator` block), `ion_flux` (`sqrt_e`
only), `out_of_range` and `weibull`. Every number in it is finite.

`gap.out_of_range` (#863) is a list of messages, empty when every drive is
inside. `GapSample` carries no validity flags, so the CLI checks the drive
(`Gap::field_of` and `gap.temperature`) of each spacing class that a tile
drew in the run. It checks two ranges, for each quantity and side at the
value furthest out:

- the law's own `validity()`, for every law (`... of the law's own
  validity`);
- the range of the cited paper data, for `sqrt_e`
  (`sqrt_e::chen_2006::VALIDITY`, 2.25e8 to 5.5e8 V/m and 348.15 to
  568.15 K) and `impact_damage` (`impact_damage::TDDB_FIELD_RANGE`, 2e8 to
  5e8 V/m), naming the source. A relative slack of 1e-12 absorbs the
  rounding of `V / (n a0)`.

Decision: the paper ranges are checked beside the law, not set on it with
`with_validity`, which would replace the law's own limits. Rejected:
checking every class up to `max_spacing_cells` (the six-sigma classes are
almost never drawn, so nearly every run with a spread would warn). The other
two gap laws get no paper-data range: the user's constants have no source
whose range the CLI could name.

`gap.weibull` is the maximum-likelihood Weibull fit of the run's `t_BD`
(`frenkel::stats::weibull::fit`, right-censoring included, so a sample
censored at `end_time` enters as a censored observation). When the sample
supports a fit it is `{ "available": true, "fit": { ... } }`, where `fit`
has the keys of the top-level `weibull` block with `data_source = "gap"`:
`eta` is the characteristic life `t_63` (the 63.2 % point) and `beta` the
slope, in seconds and dimensionless. When it does not, it is
`{ "available": false, "reason": "..." }` and the samples and the censoring
stay in the parent block. A fit is unavailable when every sample is
censored, fewer than two samples were run, the likelihood has no finite
maximum, or a sample never broke down under a stress with no `end_time`:
such a row has `t_BD = inf` and no finite censoring time, so the reason
names `gap.end_time` as the key that gives it one. The fit is the same
`fit` the `[weibull]` section computes, bit for bit, on the observations
in `samples.csv`.

With `[population]`, the six `population.*` entries in `parameters` have
`source = "assumed"` even when supplied explicitly. The `population` block
gives `intrinsic_count`, `extrinsic_count` and a `failure_fractions` array
with one row per report time in input order. For each `time`, `intrinsic`,
`extrinsic` and `combined` give the fractions for the two groups and all
samples. To reproduce a fraction, select the group by the CSV's `extrinsic`
flag, count rows with `censored = false` and `t_BD <= time`, and divide
by the entire group size. The fraction key is absent for an empty group. With no
report times the array is empty. The reported `cells` and `layer_field` are
nominal. The CLI omits `integrator.path` or `stack_mc.paths` because the
library chooses paths per sample and does not expose them.

With `integrator.table = "quantiles"` (#697, additive under
`schema_version = 1`) the `integrator` block carries `t_bd_quantiles`; with
the default table the key is absent. Its numbers are of the samples that
broke down (`broken_down`), and every number in it is finite:

| Key | Meaning |
|---|---|
| `capacity` | The compactor capacity `k` of the sketch: `integrator.quantile_capacity`, or 1024. |
| `rank_error_bound` | The realised `StreamingQuantile::rank_error_bound` of the sketch: its estimate of the rank of any value is within this many samples of the exact one. |
| `quantile_rank_error_bound` | The realised `StreamingQuantile::quantile_rank_error_bound`: the bound on the listed `quantiles`, in ranks (samples). It is `rank_error_bound` plus the weight of the heaviest retained item less one, because turning a rank into a value costs that much more. |
| `quantiles` | `{ p, t_bd }` at 0.001, 0.01, 0.1, 0.5, 0.9, 0.99 and 0.999 (s), by the same type-7 convention as `compliance::quantile`; empty when no sample broke down. |

The guarantee is on **rank**, not on value: in the low tail of a breakdown
distribution one rank is many values, so `t_bd` at 0.001 can be off by far
more, relatively, than at 0.5. The bound holds for every stream and every
thread count (the deterministic scheme of #551).

`summary.json` has a `low_tail` block when `[low_tail]` ran (#352, #353), the
one shape every low-percentile route reports:

| Key | Meaning |
|---|---|
| `time`, `area_ratio` | `weibull-analytic` only: the question, as run (`area_ratio` 1 when omitted). Absent for splitting. |
| `defects`, `roots`, `particles` | `multilevel-splitting` only: `k` and the effort, as run. Absent for the analytic route. |
| `probability` | Failure probability, in `[0, 1]`: `F(time, A2)`, or `P(N_BD <= defects)`. |
| `interval_95` | `{lower, upper}`: the 95 % profile-likelihood interval (analytic), or the normal interval of the mean of the replicates (splitting). When no replicate reaches breakdown it is `[0, 1]`: no information. |
| `method` | `weibull-analytic` or `multilevel-splitting`. |
| `effective_samples` | Analytic: the fit's `n` (censored included). Splitting: `p (1 - p) / se^2`, the size of the plain binomial sample with the same standard error. |
| `extrapolated` | Analytic: `true` when `probability < 1/n`, the value rests on the Weibull form alone. Splitting: `true` when some level of some replicate kept fewer than 5 survivors, the target lies beyond the support of the levels. |
| `warnings` | Array of `{code, message}`; empty when none apply. Codes: `thin-oxide`, `thick-oxide`, `multilayer-stack`, `beta-below-measured`, `beta-above-measured`, `sparse-levels` (splitting). |
| `uncertainty` | `weibull-analytic` only (#406, additive). Always present with `treated_exact` (the inputs counted as exact: none declared, or declared zero) and `statement` (the same as a sentence). With `[uncertainty]` declared it adds `independence`, `anchor_quantile`, `sampling_interval_95` (equal to `interval_95`), `parameter_interval_95` (the declared parameter uncertainty alone), `combined_interval_95`, `dominant_input`, `alternatives` (`low` and `high`, each `{probability, value, source}`, when slope alternatives are declared), `inputs` (one row per input: `name`, `status` of `declared`, `exact` or `assumed-no-uncertainty`, `scale`, `sensitivity`, `variance`, `curvature_ratio`) and `first_order_adequate`. Without `[uncertainty]` every other field of `low_tail` is as before. |

### Projection report

When `[projection]` runs, `summary.json` includes `projection`. This section
contributes no `samples.csv` rows. As for the analytic low tail, the query
inputs appear directly in this block. It echoes `use_voltage`, `area_ratio`,
`target_fraction` and `target_life`. The `temperature_factor` object gives
the caller's `value`, `source = "user"` and `treated_exact`, which is `false`
only when `[projection.uncertainty]` gives the factor a positive `sigma` or at
least one alternative. `interval_95` covers fit uncertainty with the factor
held fixed, declared or not. All lives,
including interval bounds, use the unit of `times`. All voltages are in V.

- `laws` preserves the order of `stats::projection::project`. The `law` IDs
  are `thermochemical_e`, `one_over_e`, `power_law` and `hydrogen_release`.
  The last two share a fit. Each `fit` gives `beta`, `intercept`, `slope`,
  `log_likelihood`, observation count `n` (including censored rows),
  `failures` and `levels`. The slope is the change in ln η per unit of the
  law's covariate. The first law uses field E (V/m), the second uses 1/E
  (m/V) and the last two use ln(V). The library uses its reference thickness
  `comparison::OXIDE_THICKNESS` (2.67 nm) to convert voltage to field.
- Each row also gives `delta_aic` relative to the best fit, `candidate`
  (ΔAIC ≤ 2), projected `life`, delta-method `interval_95` with `lower` and
  `upper`, and `life_over_longest`. The `max_voltage` object has either a
  numeric `limit` meeting the target life or a `no_limit` reason. The search
  runs from one quarter of the lowest stress voltage to four times the
  highest. `bracket_top` means life still meets the target at the top,
  `bracket_bottom` means it falls short even at the bottom, and
  `not_decreasing` means fitted life does not decrease with voltage.
- `statement.kind` is `agree` when the candidate lives are within a factor
  of two. It gives the best-AIC `law`, its `life`, and the candidate range
  `low` to `high`. For `disagree`, `statement` has only `kind`, `lives`
  (candidate `{law, life}` pairs in library order, best first) and `ratio`
  (largest life divided by smallest). `run` prints a one-line notice on
  stderr and gives no aggregate life.
- `extrapolation` reports `voltage_over_highest` and `voltage_over_lowest`
  relative to the stress voltages, `longest_observed` including censoring,
  the area-scaled `fraction_at_test_area`, `lowest_observed_fraction`
  (the smallest failure plotting position across levels) and their ratio
  `fraction_over_lowest`.

With `[projection.uncertainty]` the block gains `independence`, and each row
of `laws` gains the following, equal to `project_with_uncertainty`. Without it
none of these fields is present.

- `parameter_interval`: 95 % interval from the declared `sigma`s alone.
  Omitted when no `sigma` is positive.
- `combined_interval`: sampling and parameters. It is `interval_95` when no
  `sigma` is positive.
- `inputs`: one sensitivity row of `ln life` per input, with the fields of
  `low_tail.uncertainty.inputs`. `dominant_input` names the input with the
  largest parameter variance (omitted when there is none), `treated_exact`
  lists the inputs with no positive `sigma` and no alternative, and
  `first_order_adequate` is `false` when a curvature ratio exceeds 0.2.
- `alternatives`: for each input with alternatives, `{input, low, high}`, the
  ends being `{life, value, source}`. A range is not in the intervals. The
  list is empty when none are declared.

The report uses the library's input names, `temperature factor` and
`fraction`, not the TOML keys `temperature_factor` and `target_fraction`.
`life`, `max_voltage` and `statement` (the spread across rate laws, which is
not parameter uncertainty) do not change with a declaration.

#### Duty-cycled profile

With `levels` the block comes from
`stats::projection_profile::project_profile`: additive damage with **no
recovery**, so the life is Weibull with the fitted shape and the effective
scale `1 / η_eff = Σ f_i / η(V_i)`. The fits, factors, interval method and
statement are those above. The block differs from the scalar one as follows.

- `levels` echoes the supplied `{voltage, fraction}` pairs (V, dimensionless)
  in input order, including inactive ones. `period` echoes the supplied
  period in the unit of `times` and is absent if none was given. There is no
  `use_voltage`. Without `target_life` there is also no `target_life` or
  `max_voltage`.
- With `target_life` (#890) the block echoes it, in the unit of `times`, and
  every law, candidate or not, adds `max_voltage` from
  `stats::projection_profile::max_profile_voltage`. All level voltages are
  multiplied by one factor at fixed duty fractions. A solved law gives
  `limit`, the peak active voltage in V of the largest scaled profile whose
  life meets the target at `target_fraction`, `area_ratio` and
  `temperature_factor`, and `scale`, that voltage over the highest supplied
  **active** voltage (dimensionless, positive). A factor that overflows or
  rounds to zero raises a `max_voltage.scale` error. A subnormal factor
  raises this error if multiplying it by the supplied peak exceeds `limit`
  by more than `f64::EPSILON * limit`. An unsolved law gives
  `no_limit`: `bracket_top`, `bracket_bottom` or `not_decreasing`, as for the
  scalar solve, with the bracket in peak volts. The solve uses the
  period-average point estimate under additive damage with no recovery. It
  uses neither the fit interval nor `period`: `period_average_bound` still
  applies to the forward `life` at the supplied levels, not at the limit.
  The forward results do not change with a target.
- Each law adds `effective_scale`, η_eff in the unit of `times`, before the
  temperature, area and fraction factors.
- With a `period`, each law also has `period_average_bound`: a bound on the
  difference between the exact and period-average quantiles, **as a fraction
  of that law's `life`** (dimensionless). The difference comes from where
  breakdown falls within a partial cycle. The bound holds under additive
  damage without recovery only; it says nothing about the error of that
  assumption or of the fit. A computed zero (a single active level filling
  the period) is reported as `0.0`. For an on/off wave of duty D it is
  (1 − D) × `period` / `life`. A value that is not small means the period is
  not short against the life.
- `extrapolation` has `highest_over_highest` and `lowest_over_lowest`, the
  highest and lowest **active** level voltages (positive voltage and
  fraction) over the highest and lowest tested voltages, in place of
  `voltage_over_highest` and `voltage_over_lowest`.

If any projected number is non-finite, including an interval bound, the
run fails before writing the report, with an error naming the field. This
includes `effective_scale`: it can overflow while `life` and the bound are
finite, and the run is then refused too (there is no overflow
representation).

### Model-selection report

When `[model_selection]` runs, `summary.json` includes `model_selection` and the
run writes `model_selection.csv`, one row per law in the order requested. It
adds nothing to `samples.csv`.

| Field of a `model_selection.laws` entry (and CSV column) | Meaning |
|---|---|
| `law` | The law's name. |
| `beta` | Fitted Weibull shape. |
| `intercept`, `slope` | `a` and `b` of `ln eta = a + b x`, with `x` as above. |
| `k` | Number of fitted parameters. With multiple distinct covariate values, the fit estimates `beta`, `intercept` and `slope` (3). If all values round to one level, the fit fixes `slope` at zero (2). |
| `n` | Number of observations, censored included. |
| `failures` | Number of failures. |
| `log_likelihood` | Maximised log-likelihood (density form, in the unit of `times`). |
| `aic`, `bic` | `2k - 2 ln L` and `k ln n - 2 ln L`. |
| `delta_aic`, `delta_bic` | The value minus the smallest among the requested laws. |

`model_selection.best` names every law whose `delta_aic` is at most
`model_selection.tie_tolerance` (`TIE_TOL`, 1e-9); the CSV marks the same rows
in its `best` column. `power_law` and `hydrogen_release` use the same
covariate here, so they always tie, and a win of that form is reported as both.

All candidates use the same `n`, which counts **all observations, censored
included**. When the candidates also have the same `k`, **AIC and BIC rank
them identically** and `delta_bic` equals `delta_aic` up to rounding. The
library uses all observations for BIC by convention. Schwarz's result does
not cover censored data (see the `model_selection` module documentation).

### Numeric representation

`summary.json` carries no per-sample values, so no `t_BD`: a sample that
never breaks down shows there only as the gap between `broken_down` and
`samples`. Every number in `summary.json` is finite. Input values are
checked finite on reading, and the stack solution of finite, valid layers is
finite. JSON has no infinity (serde_json would write a non-finite `f64` as
`null`), so this is part of the contract: a `null` in `summary.json` is only
ever an absent `uncertainty`, or the `upper` of an unbounded interval in
`mixture` (`+inf`, see `[mixture]`), never any other non-finite number. A
test pins it on the never-breaks-down runs above.

Floats are written shortest-round-trip (serde_json in the JSON, `{:e}` in the
CSV), never fixed-precision, so a correctly rounding reader gets the same
bits back. The tests compare the CSV values with the library's `N_BD`,
`t_BD` and `Q_BD` by `f64::to_bits`, read with Rust's `str::parse`, and the
JSON stack fields with `solve_stack`, read through `serde_json::Value` with
serde_json's `float_roundtrip` feature (a correctly rounding parser).

## Provenance of input values

Every parameter read from the input, or filled from a library default, is in
`parameters` with `name`, `value`, `unit`, `uncertainty` (or `null`) and
`source`: `user`, `citation`, `formula` or `assumed`. A citation or formula
also has `reference`. A default keeps the source the library gave it (today
`a0` is `assumed`). For `[rate_law]`, every parameter the library law holds
is reported as `rate_law.<name>`: the ones the input gave as `user`, the
rest with the law's own source (for the power law, `n_ref` is a `citation`
of Wu et al. 2002, `lambda_ref` is `assumed`, and the thickness-evaluated
`n` and `E_a` are `formula`). Every number of `[stress]` and `[stack]` is
`user`, under its key path (`stress.segments[1].rate`,
`stack.layers[0].eps_r`). The CLI cites nothing of its own: every
reference in the report comes from a library law.

Decision: `frenkel::parameter::Source` is left unchanged, and the CLI report
layer carries its own `Origin` enum with the extra `user` value. A
`Source::Citation(&'static str)` shape is a library-wide invariant, and a
runtime string cannot be a `&'static str` without leaking. Inside the library
a user number is a `Parameter` marked `Assumed`. The report says `user`
except for the six distribution parameters of `[population]` and the spacing
spread `gap.spread`, which keep their `assumed` source.
Rejected: a `Source::User` variant now (it changes a type used by every model
and by the provenance-table test). File it separately if wanted.

## `validate`

`frenkel-cli validate [-o DIR] [--threads N] [--format md|json]` runs
`frenkel::validation_report::checks(Budget::Ci)` and writes
`validation-report.md` or `validation-report.json` to `DIR`. It exits non-zero
if any check fails (the report is written first). The registry lives in the
library, not the CLI: a check is a `Check` record (`id`, `milestone`, `clause`,
`observed`, `reference`, `tolerance`, a `Rule`, and `provenance`, the start of
the `Name` cell of one `docs/data-provenance.md` row). Each entry calls an
existing library function (`validation::sweep`, `comparison::table`,
`dbm_validation::run_radial`) and compares it against a tolerance constant that
the corresponding test also asserts against, so a test and a report row cannot
disagree. Adding a check is one entry.

The standing of the provenance row (`cited`, `assumed`, `unchecked`) is read
from the row and printed next to the verdict; a PASS on an `assumed` row is a
pass of the check, not of its reference. The M7 row is the reduced radial case,
a regression check on the pipeline: the full case in
`docs/reports/m7-dbm-statistics.md` does not meet the same criterion, and the
row's clause says so. The M1 Monte Carlo column agreement is not a row: it is
a per-point 5 % test and no test asserts it across the grid. Milestones with no
row yet are listed in the report. The thread count changes no byte of the
report; `crates/frenkel-cli/tests/validate.rs` checks it on 1, 2 and 8. The
pool install is `validate::validate_threads`, shared with the Python binding
("`frenkel.validate`" below) so `main.rs` only parses arguments.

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

`percolation::run` and `integrator::run` return results in sample order and
nothing is reduced in parallel (`docs/architecture.md`, "Parallelism model"). The CLI's means are
sequential sums in that order. The tests check that the CLI output text is
identical on 1, 2 and 8 threads (`frenkel::testing::on_threads`, and
`assert_identical_across_threads` for the integrator) and equal to the
library's `N_BD`, `t_BD` and `Q_BD` bit for bit. The Weibull fit draws no random numbers; its
`beta` and `eta` are checked equal to `stats::weibull::fit` by `f64::to_bits`.
A `[gap]` run is checked the same way against `frenkel::gap::run`, for both
geometries with and without a spread and with a finite end time
(`crates/frenkel-cli/tests/gap.rs`), and `gap.weibull` against
`stats::weibull::fit` of the same observations.

## Sweep (#364)

`frenkel-cli sweep <sweep.toml> -o DIR [--threads N]` runs a grid of inputs and
records what produced each result. `frenkel-cli sweep --from-manifest
DIR/manifest.json -o NEW_DIR [--threads N]` replays a finished sweep.

- **Sweep file.** `schema_version = 1`, `base = "input.toml"` (relative to the
  sweep file) and axes as `[[axis]] key = "stress.voltage"; values = [...]`.
  `key` is a TOML dotted path into the base input, including quoted components
  such as `key = 'stack_mc.layer_settings."high.k".rate_law.lambda_ref'`.
  The value replaces the one there, or creates it if absent. A path that
  crosses a non-table is refused, naming the key. The grid is the Cartesian
  product in declared axis order, last axis fastest; a seed is just an axis
  (`percolation.seed`). With no axis the grid is the base alone. Rejected:
  zip or derived axes and a second
  input format (new optional keys can add them later).
- **Run id.** The first 12 hex digits of the SHA-256 of the resolved input
  text (the base with the axis values applied, written by `toml`, whose key
  order is deterministic here). For a run using a damage export, append a NUL
  and the lowercase hex SHA-256 of the exact export bytes before hashing the
  text. An unreadable export uses `error-` and the hash of its recorded read
  error. The id is stable when axes are reordered or values added. The manifest
  also records the grid `index`.
  Two grid points with the same input are refused. Rejected: the grid index
  as the id (it changes when the grid does).
- **Execution.** Runs go one after another through the same parser and execution
  path as `run`, using the export captured at planning time, so a run is
  bit-identical alone or in a sweep and on any thread count. Rejected:
  running grid points concurrently (a second level of parallelism; the
  per-run result does not depend on it).
- **Outputs.** `DIR/runs/<id>/summary.json` and `samples.csv` (absent for a
  run with no per-sample rows), plus `grown.csv` for saved growth paths and
  `model_selection.csv` for `[model_selection]`,
  written by `write_report`.
- **Manifest.** `DIR/manifest.json`, `manifest_version = 1`: `engine`
  (`version`, and `commit` embedded by `build.rs` from `git rev-parse HEAD`,
  else `FRENKEL_COMMIT`, else `unknown`), `sweep_hash` (SHA-256 of the base and
  the axes, plus each referenced export path and fingerprint), `threads` (as
  passed, else `null`), `axis_keys`, and per run `id`,
  `index`, `axes`, `input_hash`, the resolved `input` inline, `seeds` (`seed`,
  `first_sample`, `samples` of `percolation`, `integrator`, `stack_mc`, `growth`
  and `gap`),
  `status` (`ok` or `failed`, with `error`), `output_hashes` (SHA-256 of each
  output file), `wall_s` and `cpu_s`. When a run references an export, the
  top-level `damage_exports` object records its CSV text or read error once
  per path. Changing its contents gives a different sweep hash and run id.
  Timings and `threads` appear only here,
  never in a run's outputs, so the output hashes do not depend on the thread
  count or the machine. `cpu_s` is the process CPU time (user plus system,
  all threads) around the run, read from `/proc/self/stat`: the crate forbids
  `unsafe`, so there is no syscall wrapper, and off Linux it is `null`.
  Rejected: a CPU-time crate (one more dependency for a diagnostic number).
- **Resume.** The manifest is written atomically (temporary file and rename)
  after every run. Rerunning into an existing `DIR` with a different
  `sweep_hash` is refused, naming both hashes. Otherwise a run is skipped only
  when its entry is `ok`, its `input_hash` matches and the files on disk hash
  to the recorded `output_hashes`; anything else, a failed run included, is
  recomputed. Rejected: trusting that the files exist (a torn write passes).
- **Failures.** A run the CLI refuses or that errors is recorded as `failed`
  with the message, the sweep goes on, and the command exits non-zero at the
  end.
- **Replay.** `--from-manifest` runs every recorded `input` into a new
  directory (one that already holds a manifest is refused, since a resume
  would skip the very runs being checked), compares each output hash and
  status with the manifest, prints each difference and exits non-zero if any.
  A replay at a different engine commit is allowed: a difference is then the
  finding.
- **Collected table.** `DIR/results.csv` and `results.json`: columns `id`,
  `index`, the axis keys, then every scalar leaf (number, bool, string) of
  each run's `summary.json` under its dotted path, keys sorted within a
  summary; arrays are not flattened. Columns are the union over runs in
  first-seen order. An absent cell is empty in CSV and `null` in JSON, and a
  failed run has only its id, index and axes. A summary leaf with the name of
  an axis column is skipped (the axis column wins). Floats are
  shortest-round-trip, as in "Output" above (`{:e}` in the CSV). The files
  are rewritten after every run from the run directories, so a resumed sweep
  gives the same table as an uninterrupted one. Rejected: appending rows (a
  resume would duplicate or reorder them).

## Python bindings (#281)

`crates/frenkel-py` (pyo3, packaged by maturin) exposes
`frenkel.run(input, threads=None)`, and the `frenkel.sweep` and
`frenkel.validate` subsections below. `input` is the schema above as a `dict`
or a TOML `str`; the result is `{"summary": dict, "samples": {column: list}}`
with the content of `summary.json` and `samples.csv` (absent optional cells
are `None`, `inf` stays `float('inf')`, TOML integers and floats stay
distinct). With positive `growth.save_paths`, the result also has `grown`,
the columns of `grown.csv` as lists. Dict input goes through the same TOML
parser. Both Python and `main.rs` use `frenkel_cli::run::run_text_threads`.
`threads=0` is refused as on the command line.

Decision: conversion lives in a pyo3-free module (`core.rs`) tested natively,
including bit-identity with the CLI at 1, 2 and 8 threads. Rejected:
re-implementing parsing in the binding; `pythonize` and numpy (new
dependencies; numpy is a separate decision).

### `frenkel.sweep` (#370)

`frenkel.sweep(spec=None, out_dir=..., threads=None, from_manifest=None)`
exposes the sweep driver (#364) and returns `(table, manifest)`: the table
as `{column: list}` (the content of `results.json`, column-major) and the
manifest as a `dict`. Give exactly one of `spec` (the sweep file as a `dict`
or TOML `str`; its `base` is read relative to the current directory) and
`from_manifest` (a path, replayed into `out_dir`). Resume is the driver's:
runs whose outputs verify are skipped. Anything the CLI exits non-zero on
(usage errors, an invalid spec, an `out_dir` holding a different sweep,
failed runs, a replay that differs) is a `RuntimeError` with the CLI's
message; after failed runs the table and manifest are still in `out_dir`.
Progress lines are not streamed.

Decision: the binding calls `sweep::plan_from_text` (the body of
`plan_from_file`, which now delegates to it) and the shared
`sweep::failure_message` / `sweep::mismatch_message`, so the planner and the
error texts exist once. Rejected: parsing the sweep file again in
`frenkel-py`; a temporary sweep file for the `str` form (it would make the
`base` path depend on a temp directory). Floats round-trip bit for bit
through `serde_json`'s default parser for the grids tested natively
(`tests/binding.rs` compares against the CLI's `results.json` and the
in-memory summaries); the `float_roundtrip` feature was not needed.

### `frenkel.validate` (#552)

`frenkel.validate(format="markdown", threads=None)` exposes the validation
report (`validate` above) and returns `{"text": str, "failed": int}`: the
rendered report and how many checks failed. `format` is `"markdown"` (the
default, matching the command line's) or `"json"`. The budget stays
`Budget::Ci`, so the text is byte-identical to the report `frenkel-cli
validate` writes for the same build, and the thread count changes no byte of
it. `threads=0` is refused as on the command line.

Decision: **a failing check is not a `RuntimeError`.** The third criterion of
#552 asks for two things at once — the verdict is in the returned report, and
the function does not silently succeed — and returning the report while
raising on `failed > 0` cannot give both. The command line can afford to exit
non-zero because `write_validation` has already put the report on disk
(`main.rs`); this function takes no `out_dir`, so raising would discard the
one artefact the caller asked for. The `failed` count makes a failing run
explicit and machine-checkable without parsing the report. Rejected: a bare
`str` return (the verdict is then only in the prose); raising like
`frenkel.sweep` does (`sweep`'s artefacts survive in `out_dir`, this one's
would not).

Decision: the thread-pool install moved out of `main.rs` into
`frenkel_cli::validate::validate_threads`, shared by the command line and the
binding, exactly as `run_text_threads` was moved for #281. Rejected:
rebuilding the pool in `frenkel-py` (it would make `rayon` a direct
dependency of the binding crate and write the same block twice, which
`CLAUDE.md`'s "a block is designed once" forbids without a written decision).
The `format` string mapping lives in the pyo3-free `core` module
(`format_from_str`), so it is tested natively; it names `"markdown"` and
`"json"` in its own error rather than echoing the CLI's `--format must be md
or json`, which would suggest a spelling the binding refuses.

Decision (#724): the three thread branches are written once, in the
crate-private `frenkel_cli::threads::run_on`: `None` runs the operation on
the global pool, `Some(0)` is refused before it runs, and a positive count
gets one dedicated pool. `run_text_threads` and `validate_threads` keep
their signatures and each pass their own operation to it, so the
zero-thread message and the pool install cannot drift apart between `run`
and `validate`. Rejected: a public generic wrapper (no caller outside the
crate needs one; `main.rs` and the binding keep the two named entry points).

Manual check (`maturin` is not provisioned in CI here): in `crates/frenkel-py`,
`maturin develop`, then
`python -c "import frenkel; print(frenkel.run(open('../../examples/weibull.toml').read())['summary'])"`
and compare with `frenkel-cli run ../../examples/weibull.toml`.
For `sweep`: `maturin develop`, call `frenkel.sweep` on a 2x2 spec and
compare the table with `results.json` from `frenkel-cli sweep`.
For `validate`: `maturin develop`, then
`python -c "import frenkel; print(frenkel.validate(format='json')['text'])" > a.json`,
`frenkel-cli validate --format json -o .` and `diff a.json validation-report.json`.

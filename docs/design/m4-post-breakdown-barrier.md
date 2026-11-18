# M4/M5: post-breakdown conduction with a surviving asymmetric barrier

Status: model note for #590 (Stages 1-2) and #596 (Stages 3-4, section 8). Code: `crates/frenkel/src/conduction/post_breakdown.rs`.
Tests: `crates/frenkel/tests/conduction_post_breakdown_barrier.rs`,
`crates/frenkel/tests/compliance_post_breakdown.rs`.

## 1. The phenomenon

The spot laws of `conduction/qpc.rs` (the quantum point contact and the ohmic
spot) are both exactly odd in the contact voltage. The intact columns
(`conduction/stack.rs`) already give a signed, asymmetric I-V for dissimilar
electrodes, but a broken spot loses that. Kuo et al., IEEE Trans. Electron
Devices 66, 1729-1733 (2019), DOI 10.1109/TED.2019.2900282 **[abstract]** (the
requester of #590 read it in full; this note was not written from the full text, so the mark stays
**[abstract]** until the paper is read in this repository's workflow), is
reported to show a strongly polarity-dependent I-V after a soft,
current-limited breakdown between dissimilar electrodes, with the
forward/reverse ratio falling as the current limit during breakdown rises
(Fig. 2b, as reported in the issue). It supports the phenomenon and a
regression target. It gives bias conditions, not dielectric thicknesses or a
calibrated limiting current, so no material parameter comes from it.

## 2. What is measured, fitted, assumed

| Item | Status |
|---|---|
| Polarity dependence after soft breakdown; ratio falling with current limit | measured, as reported in the source above **[abstract]** |
| Barrier I-V table `(V_b, I_b)` | **caller-supplied** measurement or `assumed`; never inferred from a material's name or from another process's bias |
| Path resistance `R_path` | caller-supplied input; `assumed` unless measured |
| Relative uncertainty of the table currents | caller-supplied, retained and reported, not propagated |
| How the barrier evolves with stress | **not modelled** (section 3) |

## 3. Decision: a caller-supplied table, not a predictive barrier law

No source read in this repository justifies an equation for how the residual
barrier forms or evolves with the current limit. Inventing one would put an
unsourced law in the tree. The issue's own fallback applies: accept a
caller-supplied measured I-V table with explicit validity bounds, and say so in
the output. The report carries the table's provenance string and uncertainty;
`PolarityReport::provenance` is `None` only when no barrier is present.

A later issue may add an evolution law once a source is read (sources not yet
read belong on #289); it would replace the table's role, not the series solve.

## 4. The law

An ohmic path `R_path` in series with a barrier element `I_b(V_b)`:

```text
V = V_b + R_path I_b(V_b),     I = I_b(V_b) = V_path / R_path
```

- The table is piecewise linear, with `I_b` strictly increasing and a point at
  `(0, 0)`: the barrier is passive and equilibrium carries no current.
- `V(V_b)` is strictly increasing, so the root is unique; being piecewise
  linear it is solved in closed form on one segment. There is no iteration, so
  no step size and no convergence tolerance.
- The first and last table voltages are the validity bounds. A terminal
  voltage that needs a barrier voltage outside them is
  `PostBreakdownError::OutOfDomain`, never an extrapolation.
- With no barrier the law is `ohmic_current(R_path, V)` exactly. This is one
  composition of the existing ohmic branch, not a second ohmic law.
- Electrode swap and bias reversal: `I'(V) = -I(-V)`, implemented by
  `BarrierTable::mirrored`.

Interpolation between table points is linear in `I_b(V_b)`: a numerical
choice, not physics. The caller controls its error through the table spacing.

## 5. Report

Per voltage magnitude `V`: `I(+V)`, `I(-V)`, the forward/reverse ratio, the
division `V_path`/`V_b`, the power in each element (`I V_path`, `I V_b`, sum
equal to `I V` to rounding), a validity flag per transport law (the barrier's
is its table range; the ohmic path declares no bound), and the provenance and
uncertainty of the table.

## 6. Reuse (A block is designed once)

The series element of the stack (`conduction/stack.rs`, `SeriesCircuit`)
solves `V = V_c + I R_s` for an odd spot law by a bracketed root find. This
module solves a different problem (a table-defined element and a path, with a
closed-form root) and does not duplicate that solver's drive modes or `G_P`
handling. Stage 3 (the transient in `compliance.rs`, which keeps the spot on
its ohmic branch) will have to route this law through the existing
`SpotModel` rather than add a second continuation mechanism (#345).

## 7. Out of scope

- Any predictive barrier-evolution law (section 3).
- A geometry, process window or low-percentile statistic: nothing here
  supports such a claim.

## 8. The transient (Stage 3, #596)

`compliance::discharge_spot_with` extends the one existing coupled transient
(`discharge_with`, #371; the continuation path of #345): the same RK4 step
advances `ln G_BD`, the capacitor voltage, the loop current and the energy
accumulators. There is no second integrator.

**What the spot is.** The path is what grows: `R_path = 1 / G_BD` follows the
growth law, and the table of the `PathBarrierSpot` stays fixed. The run starts
from `spot.r_path()`. Stress (every sample), relaxation (a run with a zero
rate) and a later low-bias read (`PathBarrierSpot::new(1 / G_BD, table).at(v)`)
all go through `BarrierTable`'s one series solve (`series_at`), so they read
the same `(R_path, table, G_BD)`.

**Where `G_P` sits.** Across the spot (path plus barrier), as in
`conduction/stack.rs`. The source current splits as `i_s = i_path + G_P V_spot`;
`R` and `L` carry `i_s`, while the growth law and the Joule heating see
`i_path` at `V_spot`. `CoupledDischarge` reports `source_current` and
`path_current` per sample and `continuity_residual`, the largest
`|i_s - i_path - G_P V_spot|` relative to the peak source current. In both
branches this is an algebraic identity that holds to floating-point roundoff
(the test bound is 1e-9): with a barrier the source current is built from the
path and leakage currents at the returned `V_spot`, so the split holds however
accurately the voltage was solved. It is not a check on the bisection
tolerance, which governs the loop equation instead.

**Secant, not differential.** With a barrier the loop is nonlinear in `i_s`.
It is advanced through the chord resistance `V_spot / i_s`, so that
`R_t i_s = R i_s + V_spot` holds exactly and the energy account closes
(`energy_residual`). `V_spot` is the root of the strictly increasing,
piecewise-linear `a F(V) + b V = target` with `F = i_path + G_P V`,
bracketed by the table bounds and found with `numerics::bisect_rel` at the
tolerances of `conduction::stack`. With `L = 0` the equation is `v = R F + V`;
with `L > 0`, `F = i_s`.

**Domain.** A spot voltage outside the table is `CoupledError::Barrier(
OutOfDomain)`, never an extrapolation. The reported `v` is the table bound the
solve ran into.

**Limits that are tested.** No barrier and `G_P = 0` reproduces
`discharge_with` bit for bit. A linear barrier is an extra series resistance in
the RC closed form. With `G_P = 0` the source current equals the path current.

**Step-size convergence (Stage 3b).** `cargo test -p frenkel --test
compliance_post_breakdown -- --nocapture` prints, for the storage-capacitance
discharge (C = 10 uF behind 100 ohm) and the current-limit response (C = 0.1 F
behind 10 kohm), the values at `dt`, `dt/2`, `dt/4`. With the synthetic sinh
table and the growth inputs of `tests/compliance_capacitive.rs`
(`Source::Assumed`): the differences of `ln G_BD` fall from 1.6e-6 to 8.1e-8
(storage) and from 1.6e-3 to 3.1e-6 (current limit); the differences of the
delivered fraction fall from 3.6e-8 to 6.2e-9 and from 5.4e-10 to 2.5e-11.
`|energy_residual| / E0` is 1.1e-9, 6.5e-11, 4.0e-12 (storage) and below 3e-15
(current limit). The runs grow the path by many e-folds (the series resistance,
not the path, ends up limiting), so these are checks of the numerics, not
predictions.

## 9. Validation status (Stage 4, #596)

No measured I-V set with its breakdown conditions is in this repository (the
source values are on #289), so no dataset is reproduced and no error against
data is stated. Every barrier result is labelled `"analytic regression only"`
(`compliance::ANALYTIC_REGRESSION_ONLY`, carried in `CoupledReport::validation`).
It is checked against the ohmic limit, the series RC closed form, current
continuity and step-size convergence. A later issue may replace the label once
a source is read and its values get a `docs/data-provenance.md` row.

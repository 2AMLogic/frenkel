# M4/M5: post-breakdown conduction with a surviving asymmetric barrier

Status: model note for #590 (Stages 1-2). Code: `crates/frenkel/src/conduction/post_breakdown.rs`.
Tests: `crates/frenkel/tests/conduction_post_breakdown_barrier.rs`.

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

## 7. Out of scope here, filed as follow-ups

- Stage 3: carry the spot state through stress, relaxation and a later
  low-bias read in `compliance.rs`; source current versus path current when
  `G_P > 0`; step-size convergence for the storage-capacitance discharge and
  the current-limit response.
- Stage 4: reproduce one measured I-V set with its breakdown conditions with a
  stated error, or label the result an analytic regression only. The source's
  I-V values are not in the tree; any dataset needs a row in
  `docs/data-provenance.md`.
- No claim about geometry, process window or low-percentile statistics follows
  from these numerical controls.

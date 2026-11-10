# M9 closed-loop pulsed stress: pulse, read, decide (#361)

Code: `crates/frenkel/src/stress/closed_loop.rs`.
Tests: `crates/frenkel/tests/stress_closed_loop.rs`.

Builds on the schedule of `docs/design/m9-schedule.md` (#341) and the stack
circuit of `docs/design/m4-conduction.md` (`StackIv`, `SeriesCircuit`). No rate
law, no recovery and no frequency term is added (all refused under a schedule,
see `m9-schedule.md`, section 6).

## 1. Decision: a controller, not a second integrator

The loop (pulse, read the low-bias current, stop, repeat or step the voltage)
runs *outside* the integrator. For each sample it emits ordinary
`schedule::Segment`s one pulse at a time, gives the prefix schedule to the
integrator (through a closure, so the module does not own a `Problem`), and
reads back the defect events. `Γ` is accumulated by the integrator across
segments as for any schedule (`m9-schedule.md`, section 3), so the loop owns no
damage state and no rate. This keeps CLAUDE.md's "a block is designed once":
the damage integrator is `integrator`, the segments are `schedule`.

The issue's filer suggested the loop might live in a circuit simulator with a
compact element model exported (the note on #346). That is a later option; this
module is the in-engine version and its outputs (pulses to detection, damage
after the path forms) are the ones the engine uniquely supplies.

## 2. Where the measured current comes from

The question the issue left open. The damage state of a sample at time `t` is
the set of defect events with `time ≤ t`, in order (`integrator::Event`). The
stack of M4 gives the current of any such set: `StackIv::at_stack_voltage` on a
`StackState { defects, spot }`, with the spot on
`percolation::Detector::breakdown_path` once the set percolates. So the read
current is *the stack current of the defect events present*, not a proxy: no
percolation-cluster stand-in is introduced and `docs/data-provenance.md` gets
no row. The mechanisms and their parameters are the caller's (`assumed` in the
tests, as in `tests/conduction_stack.rs`). The module takes the current as a
closure (`ReadCurrent`) so it depends on no particular stack.

## 3. Rules

After pulse `k` at voltage `V_k = V_1 + (k − 1) ΔV` (additive step, the only
rule; any other needs a cited reason) the current at the read bias is compared
with a threshold `I_th`. At or above: detected, stop. Below: next pulse, up to
the cap `N`. `N = 0` is `LoopError::CapZero`; a pulse voltage outside `(0, V_max]`
is `LoopError::VoltageCeiling` (an error, not a clamp); a threshold at or below
the undamaged read current is `LoopError::ThresholdBelowBackground` (it would
detect every sample at once).

In-pulse termination (`Termination::AfterCrossing { delay }`): the pulse ends
`delay` after the current crosses `I_th`; `delay = 0` is "stop at the crossing".
The current changes only at a defect event, so it is a step function of time and
the crossing is the time of an event. The crossing event is the smallest prefix
of the event list whose current meets `I_th`, found by bisection on the prefix
length. This assumes the read current does not decrease as defects are added
(M4: more defects open more conduction, and the spot adds a path); the test
checks that bisection and a linear scan agree for the stack used. It replaces
the issue's suggestion of `numerics::roots`: there is no continuous function to
find a root of. A delay larger than the remaining pulse leaves the pulse whole.

## 4. Identities (Done-when 1 and 2)

**Threshold never met.** The controller emits `repeat`-style segments only, and
the final `SampleResult` is the integrator's result for exactly the emitted
schedule, so a threshold that is never met returns the open-loop result bit for
bit (with `ΔV = 0` the schedule is `repeat([on, off], N)`; with `ΔV ≠ 0`, the
staircase written out by hand). Tested on bits.

**Pulses to detection from the open-loop `t_BD`.** Let the pulse be constant,
period `P = t_on + t_off`, with the rate zero at 0 V (the power law has
`g(0) = 0`, **[textbook]**: `(0/V_ref)^n = 0`). The open-loop schedule
`repeat([on, off], N)` has `Γ` constant during each off interval, so a sample
with open-loop breakdown time `t_BD` (schedule time) breaks down in the on part
of pulse `k = ⌊t_BD / P⌋ + 1`. The threshold lies between the undamaged
current and the post-breakdown spot current, and the read follows the pulse,
so the sample is detected after pulse `k` if and only if it has broken down in
it, i.e. the number of pulses to detection is `k`, a deterministic function of
the open-loop `t_BD`; `k > N` is undetected. A prefix schedule has the same
variates as the full one, so this holds sample by sample. With a step the
function is no longer a function of `t_BD` alone, since `Γ` per pulse depends
on `V_k`; it is still given by the event times of the staircase schedule.
Measured in `pulses_to_detection_follows_the_open_loop_t_bd`.

## 5. Delivered energy (Done-when 3)

`delivered_energy` sums `V_k ∫ I dt` over the on-times of the emitted pulses,
with `I` the stack terminal current at the pulse voltage through the series
resistor (`StackIv::solve` with `Drive::Voltage`, **[textbook]** Ohm's law in
`SeriesCircuit`), constant between defect events. The rest at 0 V delivers
nothing. Stopping at the crossing (`delay = 0`) when the crossing is the
breakdown spares the rest of the pulse, at the constant post-breakdown current:

`E_open − E_cut = V_k I_post (start_k + t_on − t_BD)`

with `I_post` the stack current with the spot present. Tested against that
expression, computed in the test from `StackIv::solve` on the final state.
The expression is exact for the model; whether real post-breakdown current is
constant is outside it (spot growth is M5, not run here).

## 6. Outputs

`LoopSummary`: pulses to detection of every detected sample; the fraction
undetected at the cap with its 95 % Wilson interval (`dbm_stats::Proportion`,
not re-derived); quantiles of the read resistance at the end of stress over the
detected samples (`compliance::quantile`, type 7), one summary per termination
rule when the rules are run as separate ensembles; and the stress time of a
sample that used the full cap.

## 7. What is not here

- **The CLI.** The issue asks for additive optional keys under
  `schema_version = 1`. The engine side is complete and the keys map onto
  `LoopConfig` one for one, but the CLI needs the stack, circuit and spot model
  sections of `frenkel-cli` wired to `ReadCurrent`, which is a separate change
  to `input.rs`, `run.rs` and `output.rs`. It is filed as #414 and not
  folded into this change.
- Cost: each pulse re-runs the integrator on the prefix, so a sample costs
  `O(N²)` pulse-segments. Fine for the caps of interest (tens); a controller
  that resumes the integrator would remove it and would need integrator state
  to be exposed, which is out of scope.
- A spot with its own growth after the path forms (M5): the post-breakdown
  current uses the caller's `ReadCurrent`, which sets the spot conductance.

# M7: continued stress of a broken spot across stress segments (#345)

Status: design note (slice 1) and the bounded continuation it fixes (slice
2). Code: `crates/frenkel/src/compliance.rs` (`CoupledState`,
`continue_discharge_with`, `continue_discharge_spot_with`,
`ContinuationError`). Tests: `crates/frenkel/tests/compliance_continuation.rs`.

Builds on the one coupled transient of
`docs/design/m4-post-breakdown-barrier.md` section 8 (#371, #596), the
schedules of `docs/design/m9-schedule.md` (#341), the series element of
`docs/design/m4-conduction.md` (#344) and the spatial heat field of
`docs/design/m5-thermal.md` (#349). It adds no growth law, no integrator, no
circuit and no thermal solver.

## 1. The question

A run ends with a conducting path. What happens to that spot under the
*next* stress, through the boundary between two stress segments or across a
pause, was not modelled as one history: the pieces that each describe part of
it keep different states. This note writes down one consistent state and
handoff for one already-conducting sample under a finite source, names the
owner of every circuit, growth and thermal calculation, and says which joins
the existing code cannot make. The interface choice among the options of #534
stays with its owner; only the physical requirement is stated here.

## 2. Three state descriptions, not one trajectory

| Module | Its state | What it cannot carry across a join |
|---|---|---|
| `dbm_second_path` | an ideal first path (its cells at the origin's potential `V_O`); the conductor it landed on keeps its own potential | a finite path conductance (`dbm::run_with` has no input for a pre-grown set); time: a DBM step has no duration |
| `compliance::discharge_with` | `ln G_BD`, the capacitor voltage, the loop current and four energy accumulators, one RK4 state | defects (there are none in the model); the M4 columns and the QPC branch (the spot is an ohmic path, or a path and a fixed barrier table); retained heat (its spot temperature is quasi-steady) |
| `stress::closed_loop` | the defect events with `time <= t` of a sample, re-integrated from the start at every pulse | a spot that grows (its `ReadCurrent` sets the spot conductance); a resumable integrator (`m9-closed-loop.md` section 7) |

Each is right for its own question. Read as one history they would reset
something at every join without saying so: the conductance (an ideal path),
the stored charge (a fixed electrode potential), the defects (a lumped path),
the time (a step count). Section 3 is the one join the existing code makes
with no such reset; section 6 names the rest as unsupported.

## 3. Decision: one continuation state

`CoupledState` is the RK4 state of `discharge_with` with the time added.

| Field | Meaning | Owner of its equation |
|---|---|---|
| `t` | time since the first segment began, s | none (the clock) |
| `g_bd` | path conductance `G_BD`, S | `growth::GrowthLaw::alpha`: Palumbo, Lombardo and Eizenberg 2014, Eqs. (3) and (6), [read] in `growth.rs` |
| `cap_voltage` | the potential difference the source holds, V | `CapacitiveSource::state_derivative` |
| `inductor_current` | A; a state only when the source has `L > 0`, zero otherwise | `CapacitiveSource::state_derivative` |
| `delivered`, `series`, `supplied`, `charge` | the energy account, cumulative over every segment, J | `CapacitiveSource::state_derivative` |

A **stress segment** is one `discharge_core` run from a `CoupledState` on a
`CapacitiveSource`: `continue_discharge_with` (ohmic path) or
`continue_discharge_spot_with` (path plus a surviving barrier and `G_P`). The
state a segment ends in is `CoupledDischarge::end`, the one it starts from
`CoupledDischarge::start`. Nothing else passes between segments.

**A boundary may change** the source (`C`, `R`, `L` and the recharge branch
are the new segment's), the step, and the state itself through named
operations: `CoupledState::after_pause` (the clock; with the source
disconnected nothing else moves), `CoupledState::recharged` (the source's
voltage, for a later pulse) and `CoupledState::charged` (a fresh source behind
a spot that formed elsewhere; a stated resistance `R` is `g_bd = 1 / R`). Every
field is public, so a caller may write any other boundary; these three are the
ones the tests use.

**A boundary does not change** `g_bd`, `cap_voltage`, `inductor_current` or
the account. The state stores `G_BD` and the integrator advances `ln G_BD`, so
only that component makes a round trip through `exp` and `ln`; an unchanged
continuation therefore agrees with the uninterrupted run to rounding on every
sample, and the other components are carried bit for bit. Measured
(`an_unchanged_state_continued_reproduces_the_uninterrupted_trajectory`): the
generic example of section 9, split at any sample into two or three segments,
agrees to `1e-12` relative on `G_BD`, `I_BD`, `V_spot`, `T_spot`, `alpha`, the
energies and the flags, with and without inductance; the inductor carries its
current across the boundary. A fresh state through the continuation is the
fresh `discharge_with` / `discharge_spot_with` bit for bit (ohmic, barrier and
inductive cases; `CoupledDischarge` compares whole).

**Time.** Samples are at `start.t + k dt`, so the trajectories of the
segments concatenate into one whose time runs from zero.
`growth::classify` and `compliance::stop_index` read absolute time: apply them
to the joined trajectory, never to a later segment alone.

**A fresh discharge still refuses `V0 <= 0`.** A continued segment starts from
the state's voltage, which may be zero: that is the zero-drive state of
section 8, with no stored energy (`delivered_fraction` is zero there rather
than `0 / 0`).

## 4. Owners (a block is designed once)

| Calculation | Owner | How it is reused |
|---|---|---|
| Loop: `C dv/dt = -i + (V_s - v)/R_charge`, `L di/dt = v - R_t i`, and the four energy rates | `stress::capacitive::CapacitiveSource::state_derivative` | called at every RK4 stage, as in `discharge_with` |
| The spot voltage and the path / leakage split; `V_spot` through `BarrierTable::series_at` | `compliance::discharge_core`, `conduction::post_breakdown` | unchanged |
| Growth rate | `growth::GrowthLaw::alpha` | the caller's `rate` closure, unchanged |
| The stepper | `numerics::ode::integrate_rk4` | one call per segment; no second integrator |
| The lumped spot temperature | `growth::SpotHeating::t_spot` into `thermal::steady_temperature` | unchanged (the approximation of section 8) |
| Spatial heat, the temperature exposure | `thermal::field::HeatField`: `point_source`, `steady`, `step`, `sink_heat_flow`; the region above a threshold is `thermal::damage::isotherm` | a consumer of the Joule power; never an input to the transient |
| Defects and the M4 columns | `conduction::stack::StackIv` through `compliance::StackCircuit` | not in the transient (section 6) |

## 5. The energy account across a boundary

With the stored energy `E_stored = C v^2 / 2 + L i^2 / 2` at the segment's own
`C` and `L` [textbook], each segment satisfies

`E_stored(start) + supplied = delivered + series + charge + E_stored(end)`.

`CoupledDischarge::energy_residual` is its left side minus its right;
`CoupledDischarge::initial_energy` is `E_stored(start)`; the reported energies
are the segment's (the cumulative account at `end` minus the one at `start`).
For a fresh run they are the former `C V0^2 / 2` and the former totals, bit
for bit. Over a history of segments `k = 1..n` the sum of the identities is

`E_stored(start_1) + Σ_k supplied_k + Σ_{k >= 2} [E_stored(start_k) − E_stored(end_{k-1})] = Σ_k (delivered_k + series_k + charge_k) + E_stored(end_n)`.

The bracket is the energy the caller put in or took out at a boundary: zero
for an unchanged continuation (bit for bit, since the same `v` and `i` are
read with the same `C` and `L`); the recharge work `C (v0^2 - v^2) / 2` for
`recharged`; whatever a change of `C` or `L` implies. It is never implicit: a
boundary is a named operation or a written field, and the report's `start`
shows what was written.

Measured (`source_work_reconciles_with_stored_energy_and_dissipation_across_segments`;
three segments on the generic example, the second with the recharge branch on
and the third a later pulse after a 1 s pause and a recharge, at a step that
resolves `R C` a hundred times over): `|energy_residual| / (stored + supplied)`
is 1.8e-14, 1.9e-14 and 1.3e-10; the account telescopes to `1e-12`; the
unchanged boundary carries the stored energy exactly; the recharge equals
`C (V0^2 - v^2) / 2` to `1e-12`; the whole history balances to `1e-6`.

## 6. Supported, approximations, unsupported

**Supported**, through the one transient: an ohmic path, or a path with a
fixed barrier table and a parallel leakage, under any sequence of finite
sources (`C`, `R`, `L`, optional recharge) with pauses and recharges between
them, started from the end of an earlier segment or from a stated conductance
behind a fresh source.

**Named approximations**, each stated where it is made in the code:

- *Quasi-steady spot temperature.* `T_spot = T0 + f2 |V_spot i_path| R_th`
  with no heat capacity. After a pause the growth law reads `T0` at once.
  The retained heat lives in the spatial field, which is a separate
  observable and does not feed back (section 8).
- *Ohmic path, or path plus a fixed table.* The barrier does not evolve
  (`m4-post-breakdown-barrier.md` section 3); the QPC branch of M4 is not
  consulted.
- *Growth at `|V_spot|`.* A ringing loop grows the spot in both polarities
  (the model's choice, not a sourced result).
- *An inductance added at a boundary* starts from the state's
  `inductor_current`: zero unless the earlier segment was inductive. Removing
  one that carries a current is refused (below), since its `L i^2 / 2` could
  not be carried anywhere.

**Unsupported, and refused** (an error names it):

| Request | Error |
|---|---|
| An ideal path: `g_bd` infinite or NaN, or not positive | `CoupledError::Growth(GrowthError::NotFinite("G_BD"))`, `NotPositive("G_BD")` |
| An almost ideal path shorting an ideal source (`R = 0`, `L = 0`) | the loop current overflows and the Joule power is refused: `GrowthError::Thermal(NotFinite("power"))`. Behind a series resistance the same path is the finite current `V0 / R` with `V_spot` at zero: a limit, not an error |
| An inductor current into a source with `L = 0` | `CoupledError::Continuation(ContinuationError::CurrentWithoutInductance)`; set `inductor_current` to zero explicitly when `L i^2 / 2` is negligible |
| A spot voltage outside the barrier table | `CoupledError::Barrier(OutOfDomain)`, as before |
| Any other field out of range (negative time, a negative dissipated energy (`delivered`, `series`, `charge`), a non-finite field) | `CoupledError::Growth` naming the field |

The supplied energy is deliberately not range-checked beyond being finite. The
other three accumulators are time integrals of a square (`i^2 R`), so they
cannot decrease; the supplied energy integrates `V_s i_s`, which is negative
whenever the capacitor voltage sits above the supply `V_s` and the capacitor
pushes charge back into it. A segment that ends in that state is physically
consistent (its energy balance closes), and the next segment must be able to
start from it.

**Unsupported, and not expressible.** No code path joins these; they are
listed so that no one joins them by hand.

- *DBM and the transient.* A DBM step has no duration and a DBM path has no
  conductance; `G_BD` has no geometry (no length, no area). There is no
  conversion between them, and none is invented. No time is put on a DBM
  growth step.
- *The transient and the M4 stack.* The columns' current and the QPC branch
  are not in the transient's state. A spot that stopped on the QPC branch
  (`FinalSpot::is_ohmic` false) continues as an ohmic path of the same
  `G_BD` or not at all; that is the caller's approximation to declare.
- *The transient and the closed loop.* `closed_loop` re-integrates from the
  event list and holds no resumable state (`m9-closed-loop.md` section 7);
  resuming it is out of scope.
- *Retained heat in the growth law.* No measured conductivity-versus-temperature
  law of a broken path is read here, so the field never feeds back.

## 7. Electrode potentials and the path after contact

The loop of `stress::capacitive` [textbook]. After contact the path is the
finite conductance `G_BD`. The spot voltage is `i_path / G_BD`, or the root
of the barrier's series equation; the loop is `v = R i + V_spot` when
`L = 0` and `L di/dt = v - R i - V_spot` otherwise; the capacitor obeys
`C dv/dt = -i + i_s`. The electrode potentials are whatever holds the
capacitor: `v` is a state, carried across the boundary, never pinned to a
value the source does not have.

Checked on the reported samples of every segment
(`the_loop_equations_hold_after_contact_in_every_segment`): KVL and the
algebraic loop of `L = 0` to `1e-9 V0`; `V_spot G_BD = i_path` to `1e-9` of
the peak current; the capacitor and the inductor equations by the trapezoid
rule between samples, whose error is `(rate dt)^2 / 12` of `rate dt` for a
current moving like `exp(+-rate t)`, with the two rates of the problem, the
growth `alpha` and `1 / (R_t C)`. The bound is six times that estimate (the
heating feedback makes the growth faster than exponential); the measured
maximum is 0.68 of it.

**The rule of `dbm_second_path` is not adopted.** There the first path is
ideal and the conductor it landed on keeps its own potential, and the field
solve reconciles two fixed potentials in contact by dropping the whole bias
across the gap (`dbm_second_path.rs`: a modelling choice, not a sourced
law). In a circuit two fixed potentials joined by an ideal path is a
contradiction, and the continuation has no ideal path to hide it behind:
section 6 refuses one. The two modules answer different questions and are
not composed.

## 8. Heat: a quasi-steady spot and a separate field

Two temperatures are in play and are kept apart.

- **The growth law's input** is the lumped `T_spot` of `SpotHeating`, with no
  transient. It is a named approximation (section 6) and carries no energy
  across a boundary.
- **The temperature exposure of the film** is the spatial field of
  `thermal::field`, driven by the Joule power `f2 |V_spot i_path|` of a
  sample and solved by its owner (`steady`, or `step` under a held power;
  the sinks are the declared thermal boundaries, `sink_heat_flow` the heat
  that leaves through them).

Nothing converts one into the other and nothing feeds the field back into
the transient: with the same electrical state the continued segment is the
same bits whether a field was heated or not (tested). The conducting region
is the spot's own `1 / G_BD`; the exposed region is `isotherm`'s cell count
and reach above a caller's threshold. They are reported apart, and no law
connects them.

Checked (`retained_heat_cools_through_the_sinks_and_a_held_power_is_the_spatial_reference`,
on the 9 x 9 x 9 cell cube of the `thermal::field` module example):

- *Zero drive.* With `v = 0` and `i = 0` every electrical energy is exactly
  zero and the Joule power is zero; the spot does not move
  (`zero_drive_gives_zero_input_energy_and_the_spot_does_not_change`).
- *A held power* (the Joule heat of the first sample of the generic example,
  2.0 uW): the stepped field reaches `steady` to `1e-9`, and in `steady`
  the sink flow equals the power to `1e-9`.
- *Cooling.* From the steady field, with the power off, backward Euler gives
  the exact discrete balance `E_old - E_new = dt * sink_flow(T_new)`, where
  `E` is the heat retained in the medium above the sinks. Measured: it holds
  to 6.8e-14 of `dt * sink_flow` on the first step, and the error stays
  below 1.6e-29 J, an absolute floor set by the stencil solver's tolerance,
  `1e-12` by `Settings::default`, which is measured against the whole
  temperature (a 300 K baseline) and not against the change: by
  `tolerance * rho c h^3 * (medium cells) * 300 K` that is 2.6e-29 J here,
  while the heat that leaves falls six decades. The medium cools
  monotonically to the sink temperature; everything that left went through
  the sinks.

- *Below a stated threshold.* The spot is declared unchanged over a window
  when `alpha(T0, V_th) t_obs < eps`, the stop criterion. With `V_th = 1e-6 V`
  (`alpha(T0, V_th) t_obs = 1.3e-10` against `eps = 1e-9`) the spot is
  stopped at its first sample and grows by `ln(G_end / G_start) <= 1.01
  alpha(T0, V_th) t_obs`: `V_spot <= V_th` because the capacitor only
  discharges, and `T_spot - T0` is `1e-10 K`.

## 9. The generic example and what is checked

One already-conducting spot, `G_BD = 1e-6 S`, under `C = 10 uF` behind
`R = 100 ohm` at `2 V`, growth law and heating as in `m4-post-breakdown-barrier.md`
section 8, steps of `3e-4 s` for `0.45 s` (the storage-capacitance case of
`tests/compliance_capacitive.rs`). Every input is `assumed`
(`docs/data-provenance.md`, row "Continued-stress test inputs"). On it:

| Done when | Test |
|---|---|
| A continued unchanged state is the uninterrupted trajectory; nothing resets | `an_unchanged_state_continued_reproduces_the_uninterrupted_trajectory`, `a_fresh_state_through_the_continuation_is_the_fresh_discharge_bit_for_bit` |
| A fixed path reproduces the RC / RLC limits; source work reconciles | `a_fixed_spot_continued_reproduces_the_rc_closed_form`, `a_fixed_spot_continued_reproduces_the_underdamped_rlc_closed_form`, `source_work_reconciles_with_stored_energy_and_dissipation_across_segments` |
| Zero drive, retained heat, a held power | `zero_drive_gives_zero_input_energy_and_the_spot_does_not_change`, `retained_heat_cools_through_the_sinks_and_a_held_power_is_the_spatial_reference` |
| Circuit equations after contact; an ideal path refused | `the_loop_equations_hold_after_contact_in_every_segment`, `an_ideal_path_and_a_dropped_inductor_current_are_refused_not_shorted` |
| Step refinement and deterministic replay | `the_continued_trajectory_converges_with_the_step`, `a_continued_sweep_is_bit_identical_on_1_2_and_8_threads` |
| Restart in the soft and in the hard regime | `a_restart_from_a_soft_and_from_a_hard_spot_keeps_its_regime` |

**Step refinement** (`cargo test -p frenkel --test compliance_continuation --
-- --nocapture` prints it). The example run as two segments with the boundary
at three tenths, at `dt`, `dt/2`, `dt/4`: the differences of `ln G_BD` at
`0.45 s` fall from 2.0e-8 to 1.3e-9 and those of the delivered energy from
9.5e-13 J to 5.7e-14 J, by 15.6 and 16.6 per halving: fourth order, as the
stepper. A coarse first segment followed by a fine second agrees with the
uniform fine run to within the coarse error. Replay: eight continued runs
over a capacitance sweep are bit-identical on 1, 2 and 8 threads.

## 10. What is not here

- A magnitude for the growth rate against a read progressive-breakdown
  source: the original request's out-of-band item. If no source can be
  fetched it is recorded on #289 and the direction only is reported, per
  `docs/literature/m5-compliance-trend.md`.
- Lateral heating reach (#349, closed); the external shunt network (#346,
  closed); CLI sections; calibrated material rates; the #534 interface
  choice.
- A defect state in the transient, a QPC branch in it, or a resumable
  `closed_loop` (section 6).
- A measured conductivity-versus-temperature law of a broken path, or a
  material-specific yield without matched data.

## 11. Validation status

No measured continued-stress set is in the tree, so no dataset is reproduced
and no error against data is stated. The continuation is checked against the
RC / RLC closed forms, the energy balance, the loop equations, step-size
convergence and replay only: every result is a `MODEL_PREDICTION` with
`ANALYTIC_REGRESSION_ONLY` as its validation label (`compliance.rs`).

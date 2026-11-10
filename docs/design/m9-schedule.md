# M9 stress schedules: repeats, temperature per segment, failure by segment (#341)

Code: `crates/frenkel/src/stress/schedule.rs` (`repeat`, `Segment::with_temperature`,
`failure_by_segment`), `crates/frenkel-cli/src/{input,run,output}.rs`.
Tests: `crates/frenkel/tests/stress_schedule.rs`, `crates/frenkel-cli/tests/examples.rs`.
Examples: `examples/schedule.toml`, `examples/schedule_reversed.toml`.

This builds on the schedule of #61 and #145 (`docs/design/m2-kinetics.md`,
section 6) and on `stress::PulsedStress` (#213). It adds no second stress
type: a repeat is expanded into ordinary segments before `Schedule::new`
checks them, so every existing check applies to every copy.

## 1. What was added

- `schedule::repeat(body, count)`: `body` written `count` times. `count = 0`
  and an expansion past `MAX_SEGMENTS` (100 000, as `MAX_PULSE_EDGES` is for
  pulses) are typed `ScheduleError`s. `Schedule::new` applies the same cap.
- `Segment::with_temperature(T)`: the segment's drive and closed-form `Γ` use
  `T`; without it the setpoint of `ScheduledStress::new`.
- `failure_by_segment(schedule, t_BD)`: the fraction failed by the end of every
  segment, with its 95 % Wilson interval (`dbm_stats::Proportion::wilson`, not
  re-derived), and the segment of every sample's `t_BD` (`Schedule::segment_at`).
  A boundary time belongs to the segment that starts there, so a sample counts
  as failed by the end `t_k` of segment `k` if `t_BD < t_k`: the count and the
  reported segment agree. The last entry is the end of the schedule; a sample
  without breakdown is censored there (an empty `segment` cell), and an
  open-ended last segment has no censoring.
- CLI, as optional keys under `schema_version = 1` (additive: an input without
  them reads as before): `temperature` and `repeat` on a segment, and a group
  `{ repeat = N, segments = [...] }`, which nests. Output: `integrator.schedule`
  in `summary.json` and a `segment` column in `samples.csv`.

## 2. Order independence and when it fails

For a separable law the hazard of a cell is `λ(t) = g(drive(t))`, and a cell
with variate `E_i ~ Exp(1)` is defective at `t` if `Γ(t) = ∫₀ᵗ g ≥ E_i`
(**[textbook]**: the time change of an inhomogeneous Poisson process). The
defect set at the end of a schedule is therefore `{ i : E_i ≤ Γ_end }` and
depends on the history only through `Γ_end = Σ_k γ_k(d_k)`, a sum over
segments. Swapping two segments changes `Γ(t)` at intermediate times and not
`Γ_end`, so:

- the failure fraction at the end of two segments does not depend on their
  order. With the same random numbers the same samples have failed
  (`failure_fraction_after_two_segments_does_not_depend_on_their_order`, one
  sample of slack for rounding at the end); with independent seeds the
  fractions agree within four standard errors of a difference;
- the fraction at the boundary between them, and the time and segment of each
  failure, do depend on order (`examples/schedule.toml` against
  `schedule_reversed.toml`: the same 186 of 256 samples have failed at the end,
  while the fractions at the first boundaries differ).

It fails when the hazard is not a function of `Γ` alone: a hazard that depends
on the defect state (a drive that reads the defect count, as constant-current
stress does), and **recovery**, where a defect can heal while the stress is
off, so that what an off interval does depends on how many metastable defects
are present when it comes. Both make the process depend on the order and are
outside this note. `ScheduledStress` has no state-dependent drive.

## 3. Why `Γ`, not time, is carried across a temperature step

A temperature step changes `g`, not the variates. What a cell has consumed of
its variate is `Γ`, which is additive over segments whatever `g` is in each, so
the carried quantity is `Γ` (`Γ_{k+1} = Γ_k + γ_k(d_k)`, with `γ_k` evaluated
at the segment's own temperature). Carrying elapsed time instead would assume
one `g` throughout. Under each M2 law the temperature enters `g` and nothing
else:

- power law: the Arrhenius factor `exp[(E_a/k_B)(1/T_ref − 1/T)]` multiplies
  `(V/V_ref)^n`. The voltage law is Wu et al. 2002, Eq. (4) (**[read]**); the
  Arrhenius form with one constant `E_a` is the crate's simplification of the
  paper's non-Arrhenius Eq. (6) (`power_law.rs`, "Simplifications against the
  paper");
- thermochemical E: `AF = TF(E_ref, T_ref) / TF(E, T)` with
  `TF = A exp[(ΔH₀ − a E)/kT]` (McPherson and Mogul 1998, Eqs. (24), (25) and
  (27), **[read]**);
- 1/E: no temperature dependence in the form used (`one_over_e.rs`), so a
  step changes nothing;
- hydrogen release: separable in the M2 sense (`is_separable`), reading the
  temperature and the current density through the drive, so the same additivity
  holds.

A temperature step is assumed instantaneous and the temperature uniform; heating
that follows the power is M5.

## 4. Equivalent time between two voltages

In a constant segment `γ = g d`, so a dwell `d_b` at `V_b` does the damage of
`d_a = d_b g(V_b)/g(V_a)` at `V_a`, at one temperature:

- power law (Wu et al. 2002, Eq. (4), **[read]**, `n = 44`): `g ∝ V^n`, so
  `d_a = d_b (V_b/V_a)^n`;
- E model (McPherson and Mogul 1998, Eqs. (25), (27), **[read]**): `g ∝ exp(γ E)`
  with `γ = p_eff / kT` and `E = V/t_ox`, so `d_a = d_b exp[γ (E_b − E_a)]`.

`equivalent_time_conversions_match_the_closed_form_gamma` checks both against
the closed-form `Γ` to 1e-12. They are conversions of the *model*, not
measurements; the values in the examples are illustrative.

## 5. Restating a `PulsedStress`

A schedule that writes out a `PulsedStress` (`repeat` of an on and an off
segment) reproduces it **bit for bit on the integrator's quadrature path** when
the period and duty are dyadic, so that the pulse's edges `k P + D P` and
`(k + 1) P` and the running sum of the schedule's durations are the same
doubles (`a_schedule_restating_a_pulsed_stress_reproduces_it_bit_for_bit`,
three seeds). For other periods the edges differ in the last bits (a product
against a running sum), and with the closed forms the two sum `Γ` in a
different order (`PulsedStress::cumulative` forms `g_on(n D P + …) + g_off(…)`,
the schedule adds segment by segment). The difference is bounded, not zero: `t_BD` agrees to a relative
1e-15 (`closed_form_schedule_matches_the_pulsed_closed_form_to_rounding`).
Measured, as #341 asked: the test was temporarily changed to print the relative
difference of every sample that broke down in both runs and run once (fixed
seed, `L = 6`, period `0.1234567 b`, 40 periods, duty 0.3, 64 samples); the edit
was reverted. Of the 43 samples compared, 41 agree exactly and the largest
relative difference is 3.6089e-16, about 1.6 `f64::EPSILON`, i.e. the rounding
of the two summation orders. Other seeds and periods were not measured, so the
asserted 1e-15 is the measured maximum with a margin of about 2.8, not a proven
worst case; it replaces an earlier assumed 1e-11, which would have admitted a
summation-order regression five orders of magnitude larger than the rounding.

## 6. Refusals

- **Frequency term and recovery are not composed with a schedule.** The
  frequency term (#235) is defined on the periodic wave of `PulsedStress` (its
  scale is set by `1/period`), and a schedule has no period. Recovery (#259)
  makes the hazard state-dependent, so `Γ` is not separable (section 2).
  `ScheduledStress` has neither, and the CLI refuses the keys: `frequency`,
  `recovery` and `period` under `mode = "schedule"` are rejected as unknown
  keys naming the key. Composing them is separate work.
- A repeat of an open-ended segment is refused (`Duration`: only the last
  segment may be infinite); a repeat count that is not a positive integer is
  refused with its key.

## 7. Output fields

`integrator.schedule`: `interval` (`wilson_95`), `censored_at` (s; absent for an
open-ended schedule) and `segments`, one entry per expanded segment with
`segment`, `end` (s; absent for an open-ended last segment), `failed`,
`samples`, `fraction`, `lower`, `upper`. `samples.csv` gains `segment`, the
0-based expanded index of the segment in which the sample failed, empty for a
censored sample. A repeated group is reported once in `parameters` (under its
source key, e.g. `stress.segments[0].repeat`) and expanded in `segments`.

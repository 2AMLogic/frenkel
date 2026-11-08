# M10 design note: event selection under a state-dependent stress

Status: design note for issue #238, written to its rescope. It makes the
written decision that the `## M10` section of `docs/roadmap.md` asks for,
traces which cases factorise, evaluates per-temperature-bin
composition-rejection for the measured case, and sizes the prototype. It
builds nothing and changes no code. The prototype, its tests and the new
measurements are issue #243 (section 7).

Every claim below is labelled **derived** (argued in this note from the code
and the law's formula), **computed** (arithmetic from a formula, with the
command named), **measured** (a timing from `docs/reports/m10-baseline.md`),
or **not traced**.

## 0. Verification status of citations

Marks are those of `CONTRIBUTING.md` ("Citation marks"). Nothing is ported
from any of these papers, and no equation is taken from them. Where the note
reasons about a method, the reasoning is its own (section 2 says which).

| Source | Mark |
|---|---|
| D. F. Anderson, "A modified next reaction method for simulating chemical systems with time dependent propensities and delays," *J. Chem. Phys.* 127, 214107 (2007), doi 10.1063/1.2799998 | [unchecked]. The roadmap lists it as open access; it was not read for this note. Used only for the name of the method. Nothing about its content is attributed to it. |
| A. Slepoy, A. P. Thompson and S. J. Plimpton, "A constant-time kinetic Monte Carlo algorithm for simulation of large biochemical reaction networks," *J. Chem. Phys.* 128, 205101 (2008), doi 10.1063/1.2919546 | [abstract]. Used only for its title's claim of constant time per event and for the name "composition-rejection". How the paper groups channels is not known to this note. The binned method of section 5 is this note's own construction, of the same family by name only. |
| M. A. Gibson and J. Bruck, "Efficient exact stochastic simulation of chemical systems with many species and many channels," *J. Phys. Chem. A* 104, 1876 (2000) | [unchecked]. Named in `m2-kinetics.md` §5.1. The code uses the rescaling of unconsumed hazards named after it. |
| P. A. W. Lewis and G. S. Shedler, "Simulation of nonhomogeneous Poisson processes by thinning," *Naval Res. Logist. Quart.* 26, 403 (1979) | [unchecked]. Named as the usual reference for thinning. The thinning property section 5.2 uses is derived there as a [textbook] result, not taken from the paper. |
| J. J. McPherson and H. C. Mogul (1998), the thermochemical E law, as used in `kinetics::thermochemical_e` | [secondhand], as recorded in `m2-kinetics.md` §2.1. This note uses only the form of the law in the code. |

## 1. The problem

`docs/reports/m10-baseline.md`, bottleneck 1 (**measured**): the
`hazards-fb` case costs 1.81e-5, 1.81e-4 and 1.97e-3 s per event at 1e3,
1e4 and 1e5 cells, about 20 ns per vacant cell per event; 1e6 and 1e7 cells
exceeded 90 s. That case is **not Joule feedback** (#238, "Verified
corrections"). `crates/frenkel/examples/m10_integrator_cost.rs` builds it
from the thermochemical E law (`ThermochemicalE`), the stress `Rising`
(field `E = 6.0e8 + 0.8e8 n/K` V/m, state-dependent and piecewise constant)
and the **static** `hot_spot` temperature field. `Problem::with_temperatures`
sends a `TemperatureScaling::General` law with non-uniform `T_i` under a
piecewise-constant stress to `Path::PerCellHazards`.

The cause (**derived**, from `per_cell_hazards` in
`crates/frenkel/src/integrator.rs`): at every event the drive moves, so
the refresh advances every vacant cell's unconsumed hazard at its old rate,
calls `law.rate` for every vacant cell, and rebuilds the firing heap. That
is `O(K)` per event. Roadmap M10 "Done when" (c) asks for no faster growth
than `log K`.

## 2. What the two methods need

This section is the note's own **derived** ([textbook]) reasoning about
the two families. It is not a statement about either paper (section 0).

Write the rate of cell `i` as `r_i(s)`, a function of the state `s` (the
drive, and under Joule feedback the temperature field).

- **Next-reaction with a shared clock.** If `r_i(s) = w_i g(s)` with a
  static weight `w_i`, one global integral `Γ = ∫ g` serves every cell. A
  cell fires when `w_i Γ = E_i` (its unit-exponential variate), so the heap
  key `E_i / w_i` is fixed and a change of `g` touches one scalar. The cost
  per event is the heap operation, `O(log K)`. This is the
  `Path::NextReaction` loop the code already has.
- **Next-reaction with per-cell internal clocks** (the form named after
  Anderson, [unchecked]). When the rates do not factorise, each cell keeps
  its own internal time, advanced at its own rate. An event that moves `s`
  moves every rate, so every clock is advanced and every putative time is
  recomputed: `O(K)` per event. `per_cell_hazards` does exactly this.
- **Composition-rejection.** Channels are put in groups, a group is chosen
  with probability proportional to its bound on the total rate
  (composition), and a member is accepted with probability rate / bound
  (rejection). The cost per event is the cost of keeping the group bounds
  and memberships current. If groups are keyed on the current rate, a
  state change that moves every rate may move every channel to another
  group: `O(K)` per event. If groups are keyed on something **static**
  that bounds the rate, only the group bounds move (section 5).

The earlier draft of this note rejected composition-rejection because
"every group membership may change". That holds only for groups keyed on
the current rate. It does not hold for groups keyed on a static `T_i`, and
section 5 builds the method on that.

## 3. Cases

`Problem::new` picks the path: `TimeChange` for a separable law under a
stress that is not state-dependent, `NextReaction` otherwise.
`with_temperatures` and `with_fields` then either add weights to that path
(a static `w_i`, no path change) or switch to `PerCellHazards` or
`PerCellTimeChange`. `with_joule_feedback` always switches to
`PerCellHazards`. Shipped laws: `PowerLaw` (`Arrhenius`, separable),
`OneOverE` and `HydrogenRelease` (`Arrhenius` with `E_a = 0`),
`ThermochemicalE` (`General`, `monotone_in_temperature` = `true`).

| Case | Factorises as `w_i g(s)`? | Path and cost per event | Basis |
|---|---|---|---|
| (a) `Arrhenius` law, static `T_i` | **Yes**: `r_i = exp((E_a/k)(1/T_ref − 1/T_i)) · g(s)` | The path `Problem::new` chose, with weights: `TimeChange` (separable, stress not state-dependent) or `NextReaction` (otherwise). `with_temperatures` does not change the path (`Arrhenius` branch, sets `thermal.weighted`). Measured on `NextReaction` without weights: 0.72 to 1.64 us per event, 1e3 to 1e7 cells (`nrm`). Already within `log K`. | Derived from `with_temperatures`; measured `nrm` row. The weighted variant is not measured separately. |
| (a′) separable law with `FieldScaling::PowerLaw`, static non-uniform `E_i` | **Yes**: `r_i = (E_i/E_ref)^n · g(s)` | As (a): `with_fields` sets the exponent and keeps the path. **Empty in practice today**: no shipped law declares `FieldScaling::PowerLaw`; only test laws do (the `kinetics.rs` test module and integration tests such as `tests/integrator_fields.rs`). | Derived from `with_fields`. |
| (a″) `Arrhenius` law with `E_a = 0` (`HydrogenRelease`, also `OneOverE`) | **Yes**, trivially: every weight is `1` | `with_temperatures` finds every weight `1.0`, leaves `weighted = None` and keeps the path. `HydrogenRelease` is not separable (it reads the current density), so it stays on `NextReaction`; `OneOverE` stays on `TimeChange` or `NextReaction` by the stress. Never `PerCellHazards` through the temperature. | Derived from `with_temperatures` (`all_one`) and the laws' `is_separable`. |
| (b) `General` law (`ThermochemicalE`), static non-uniform `T_i`, state-dependent piecewise-constant stress: the measured `hazards-fb` | **No** (section 4) | `PerCellHazards`, refresh at every event that moves the drive (`δ = 0`): **O(K) per event**, measured 18 to 20 ns per vacant cell per event. Section 5 gives an `O(B)` method for it. | Derived (section 4); measured `hazards-fb`. |
| (b′) as (b), stress **not** state-dependent | No | `PerCellHazards`, refresh only at stress breakpoints: `O(K)` per **segment**, a heap pop per event. Measured (`hazards`): 0.77 to 2.93 us per event, 1e3 to 1e7 cells. Not a bottleneck; unchanged. | Derived from `per_cell_hazards`; measured `hazards` row. |
| (c) a law with `FieldScaling::General` (every shipped field law: `ThermochemicalE`, `OneOverE`), non-uniform field map (`with_fields`) | No | Under a stress that is **not** state-dependent and is piecewise constant: `PerCellHazards`, refresh only at breakpoints, so **not** `O(K)` per event. It runs the same loop as (b′). Under a state-dependent stress (or a ramp) `with_fields` refuses it (`IntegratorError::NonUniformField`), so (c) never reaches the per-event refresh. Unchanged. | Derived from `with_fields`; not measured separately (same loop as the `hazards` row). |
| (d) Joule feedback (`with_joule_feedback`), any law | No: a heat solve moves `T_i` non-uniformly, so even an `Arrhenius` weight `w_i` changes, and bin membership on `T_i` changes too | `PerCellHazards`. Each refresh (every event that moves `P` by more than `ε_P`; every event that changes `P` at `ε_P = 0`) costs one heat solve plus the `O(K)` rate refresh. The heat solve alone is at least `O(K)`: its contract writes all `K` temperatures, and the solver behind `HeatField` (`numerics::stencil`) is Jacobi-preconditioned conjugate gradients on the heat grid (at least `K` cells), `O(N_grid)` per iteration, with an iteration count that is **not traced** here. frenkel ships no `JouleFeedback` implementor; the test ones call `HeatField::steady` per refresh. **No method in this note avoids `O(K)` per refresh for (d)**: the heat solve sets the floor, whatever the event selection. Unchanged, and outside this note (#238 rescope, "Out of Scope"). | Derived from `JouleFeedback::temperatures`, `numerics::stencil` docs and `tests/integrator_thermal_feedback.rs`. Not measured. |
| (e) a `General` law that does **not** declare `monotone_in_temperature`, as (b) | No | `PerCellHazards`, `O(K)` per event. **No method in this note avoids it**: without a declared relation between `r(T_i)` and `r(T_j)` at a new drive, any bound on a group needs every member's rate at that drive, and per-cell clocks need every clock advanced. No shipped law is in this case (`ThermochemicalE` declares). Unchanged. | Derived. |
| (f) uniform temperature, uniform field | Yes, trivially | No per-cell path (`min == max`). | Derived. |

So every problem that pays `O(K)` per **event** today is (b), (d) or (e),
and only (b) has a shipped law and a measurement.

## 4. Why case (b) does not factorise, and the spread of one step

`ThermochemicalE` gives `ln r_i = C − ΔH(E)/(k T_i)` with
`ΔH(E) = ΔH₀ − p E` (`ln_acceleration`,
`crates/frenkel/src/kinetics/thermochemical_e.rs`). For two cells,
`ln(r_i / r_ref) = −(ΔH(E)/k)(1/T_i − 1/T_ref)`, which depends on `E`. With
the parameters of `m10_integrator_cost` (`ΔH₀/k` = 2e4 K, `p/k` = 1e-6 K m/V,
`T_ref` = 400 K) a field step `ΔE` changes `r_i / r_ref` by the factor
`exp((p/k) ΔE (1/T_i − 1/T_ref))` (**computed** from this formula by the
script of appendix A, not from the library). From the first event (6.0e8 V/m) to the
last (6.23e8 V/m at the breakdown fraction 0.29):

| `T_i` (K) | change of `r_i / r_ref`, 6.0e8 to 6.23e8 V/m |
|---|---|
| 380 | 1.003 |
| 420 | 0.997 |
| 470 | 0.991 |

One event's step is `0.8e8/K` V/m, so its factor is `1 ± O(1/K)`; the
spread is small but not zero, and a factorised path would sample a
different distribution. Case (b) needs a method that is exact without the
factorisation.

**Range of the field.** `hot_spot` is `T = 380 + 90/(1 + r²)` K, with `r`
measured from the lattice centre. The formula's range is 380 to 470 K, but
470 K is reached only on a lattice whose three sides are all odd. On the
baseline lattices (`L × L × 10`, all even) the centre falls between cells,
`r² ≥ 0.75`, and the field tops out at 431.4 K: 380.0 to 431.4 K from
100 × 100 × 10 up, 381.5 to 431.4 K at 10 × 10 × 10 (**computed**,
appendix A).

## 5. Composition-rejection over static temperature bins, for case (b)

### 5.1 Method (derived)

Between two events of case (b) the drive is constant (the stress is
piecewise constant, and the drive moves only at an event or a breakpoint),
so every vacant cell is a Poisson clock with a constant rate
`r_i = r(E, T_i)`, and `T_i` never changes.

- **Bins.** Put the cells into `B` = `BOUND_BINS` = 16 bins of equal width
  in `T` with the existing `bound_bin` function, the bins of
  `PerCellTimeChange`'s early-exit bound. Each bin keeps its lowest and
  highest cell temperature `T_lo,b`, `T_hi,b` and an unordered list of its
  vacant cells. Conductor cells (a uniform field map with `None` entries)
  go in no bin. The membership is **static**: it is built once per sample
  and only shrinks.
- **Bound.** The law must declare `GenerationRate::monotone_in_temperature`
  (`ThermochemicalE` does, `thermochemical_e.rs`). Then at the current drive
  every rate in bin `b` is at most
  `r̄_b = max(r(E, T_lo,b), r(E, T_hi,b)) · (1 + BOUND_RATE_SLACK)`. The
  `max` covers both signs of `ΔH(E)`, as in `PerCellTimeChange`. Unlike that
  path, this bound is evaluated **at the drive it is used at**, not at
  quadrature nodes between spot checks, so the declaration alone carries it.
- **Step.** With `R̄ = Σ_b n_b r̄_b` (`n_b` vacant cells in bin `b`):
  1. draw `Δt ~ Exp(R̄)`; if `t + Δt` passes the next stress breakpoint, move
     `t` to the breakpoint, take its drive, recompute every `r̄_b` and draw
     again (the exponential is memoryless, so this is exact);
  2. otherwise `t += Δt`, choose bin `b` with probability `n_b r̄_b / R̄`
     (a scan of `B` partial sums), choose a vacant cell `i` of `b`
     uniformly, and accept with probability `r_i / r̄_b`;
  3. on a reject, go back to 1 at the new `t` with the same rates (a reject
     changes no state); on an accept, `i` is the event: swap-remove it from
     its bin list, feed it to the detector, add `j (t − t_q)` to `Q`
     (`t_q` the time `Q` was last accumulated to, so the intervals of
     rejected proposals count), ask the stress for the new drive, and
     recompute the `B` bounds.
  4. If a proposal ever has `r_i > r̄_b`, the declaration is false.
     The sample must stop with an error, never clamp the probability
     (clamping biases the distribution).

### 5.2 Exactness (derived, [textbook])

Between events the vacant cells are independent Poisson clocks of constant
rates `r_i`. The steps above generate a Poisson stream of proposals of rate
`R̄`, mark each proposal as cell `i` with probability
`(n_b r̄_b / R̄)(1/n_b) = r̄_b / R̄`, and keep it with probability
`r_i / r̄_b`. A kept proposal for cell `i` is therefore a thinned Poisson
stream of rate `R̄ · (r̄_b / R̄) · (r_i / r̄_b) = r_i`, and the streams of
different cells are independent (marking a Poisson stream splits it into
independent Poisson streams). The first kept proposal is thus the first
firing of a superposition of independent clocks of rates `r_i`: the same
law as the current path's next event, with the same time distribution
`Exp(Σ r_i)` and cell probability `r_i / Σ r_i`. By the Markov property the
whole event sequence, `t_BD`, `Q_BD` and the event list have the law of the
current path. This is the thinning property usually credited to Lewis and
Shedler ([unchecked]); here it is only for constant rates, so no bound on a
time-varying rate is needed.

It is **exact in distribution, not bit-identical** to the current path.
The draws differ (section 5.5), so the event order differs sample by sample.

**One stated error.** Floating point can give an accepted event the same
time as the previous event (every `Δt` since then below half an ulp of
`t`). The prototype then moves the new event to the next representable
`f64` above the previous event's time, so event times are strictly
increasing and the `(time, cell)` order holds trivially. That shifts an
event by at most one ulp of `t`, only when this happens. Apart from the
rounding of `t + Δt` that every path has, it is the only departure from
exactness, and the code must state it.

### 5.3 Acceptance (derived bound, computed values)

For `ΔH(E) > 0` the rate rises with `T`, and inside bin `b` the worst
acceptance is the ratio between its coldest and hottest cell:

`a_min,b = exp(−(ΔH(E)/k)(1/T_lo,b − 1/T_hi,b))`.

The acceptance of any single proposal is at least `min_b a_min,b`,
whatever the occupancy, so the number of proposals per event is geometric
with mean at most `1 / min_b a_min,b`. With `ΔH(E)/k` = 2e4 − 1e-6 E K
(19 400 K at 6.0e8 V/m, 19 377 K at 6.23e8 V/m):

| Field and lattice | `min_b a_min,b` | Acceptance of a proposal, all cells vacant | Proposals per event (mean, at most) |
|---|---|---|---|
| Formula range 380 to 470 K, 16 equal bins (coldest bin) | 0.475 | not computed | 2.1 |
| Same, hottest bin | 0.607 | | |
| `hot_spot` on 10 × 10 × 10 (381.5 to 431.4 K) | 0.664 | 0.951 | 1.5 |
| `hot_spot` on 100 × 100 × 10 (380.0 to 431.4 K) | 0.670 | 0.691 | 1.5 |
| `hot_spot` on 316 × 316 × 10 | 0.668 | 0.671 | 1.5 |
| `hot_spot` on 1000 × 1000 × 10 | 0.668 | 0.669 | 1.5 |

(**Computed** by the script of appendix A: the `hot_spot` formula of
`m10_integrator_cost.rs`, the `bound_bin` binning and
`r ∝ exp(−ΔH(E)/(k T))`, at both fields; the two fields agree to three
places. Not run through the library. The 316 × 316 × 10 row is the
1e6-cell lattice.) On the baseline lattices only 7 of
the 16 bins are occupied, and from 1e5 cells upward more than 99 % of the
cells are in the coldest bin, which draws more than 96 % of the
proposals. The acceptance of the whole run is not traced, but it cannot
fall below the `min_b a_min,b` column. The bound for 380 to 470 K agrees
with the estimate in the review of PR #244 (about 0.48 at 16 bins).

#### Limits and the decision (#257)

Two limits of the opt-in are **documented, not guarded**.

1. **Acceptance floor.** The floor `min_b a_min,b` above is not bounded
   below by the method. Outside the 380 to 470 K range of the table it can
   be small: with `ΔH/k` = 2e4 K, 300 to 1500 K and 16 bins, bin 0 is 300 to
   375 K and `a_min,0 = exp(−2e4 (1/300 − 1/375))` = `e^−13.3`, so up to
   about 6e5 proposals per event (arithmetic only, not run through the
   library). The result stays exact; only the speed is lost.
2. **Termination.** The bounds use the static `T_lo,b` and `T_hi,b`, which
   include cells that already fired. If a monotone law returns rate 0 for
   every vacant cell while a bound is positive, under a stress with an
   infinite end and no breakpoint left, every proposal is rejected, each
   advances `t` by a finite `Δt`, and the loop never ends. `per_cell_hazards`
   returns "no breakdown" in that case. No in-tree law reaches it
   (`ThermochemicalE` is the only monotone law and its rate is strictly
   positive).

**Decision.** Document both limits (module documentation and the
`with_binned_selection` doc comment) and leave the behaviour unchanged. The
acceptance cost is a speed matter, not a correctness one, and a build-time
refusal would need a stated floor constant with no measurement behind it. The
hang needs a law nobody has written. A runtime proposal cap per event is
rejected: it is a new mechanism and would change results for slow but valid
runs. The "make it the default" decision (section 7) must cite this and
weigh both limits.

### 5.4 Cost per event (derived; to be measured in #243)

Per **accepted** event:

- `B` rate calls to recompute the bounds after the drive moves (at most 16;
  7 on the baseline lattices if empty bins are skipped);
- an `O(B)` scan of the bin partial sums per proposal;
- per proposal: one rate call, one random cell read of `T_i`, and four
  uniforms (time, bin, cell, accept), at most 2.1 proposals on average
  (section 5.3);
- the swap-remove, the detector update and the stress's own drive call,
  which every path pays.

That is `O(B + 1/a)` per event, independent of `K`. Per **sample**, the
bin lists are built once in `O(K)` (one `bound_bin` per cell, 4 bytes per
cell); a sample has 0.13 to 0.29 `K` events (the `hazards` rows of the
baseline report), so this is
`O(1)` per event amortised. It needs no per-cell variate array, no
per-cell rate array and no heap: one `u32` per cell, against today's
`left` and `rates` (8 bytes per cell each) and firing queue (16 bytes per
element), as accounted in the baseline report's memory section (#239).

Not traced: the constant. Two terms may still grow with `K` through memory
latency, not through the operation count: the random read of the bin
list and of `T_i` at large `K`, and the detector (bottleneck 4 of the
baseline report already shows its per-defect cost rising from 0.29 to
1.06 us between 1e5 and 4.7e7 cells). An estimate from the measured
20 ns per rate-and-heap step is about 0.5 to 2 us per event, close to the
shared clock's 0.7 to 1.6 us, but it is an estimate, not a measurement.
Whether it is cheaper than today's path already at 1e3 cells (18 us per
event measured) follows from the operation count but is not measured.

### 5.5 Random numbers and determinism (derived)

The method has no per-cell variate, so it cannot key on
`(seed, sample, cell)`. It keys on `(seed, sample, draw index)` with the
draw index the **accepted-event index** `n`:
`rng::stream(seed, sample, n)` supplies, sequentially, every uniform of
event `n` (its proposals, its rejections, its redraws at a breakpoint).
So a run of rejections at event `n` cannot shift the draws of event
`n + 1`. `n < K ≤ 2^32` fits the existing `stream_index` packing; `rng`
stays the only stream and gains no API ("a block is designed once").

Two consequences:

- The triple `(seed, sample, n)` is the one today's paths use for cell
  `n`'s variate. One sample runs one path, so `rng`'s rule "at most one
  consumer per `(seed, sample)`" holds. But a test that compares the two
  paths on the **same** seeds compares correlated samples. The
  distribution test must use **disjoint seeds** for the two paths.
- Each sample is a pure function of `(seed, sample, problem)`, and
  `rng::run_samples` returns samples in index order, so the result is
  bit-identical on any thread count by construction. #243 still has to
  test it (section 7).

### 5.6 What the method does not cover

- (d) Joule feedback: a heat solve moves `T_i`, so bin membership changes
  and the solve is `O(K)` anyway (section 3).
- (e) a `General` law without the monotonicity declaration.
- A refresh tolerance `δ > 0`: an approximation of today's path whose
  results are defined by its lag. The method is exact, so it gains nothing
  from a lag. `δ > 0` keeps today's path.
- A non-uniform field map: `with_fields` refuses it under a
  state-dependent stress, so it cannot occur in (b). A uniform map (with
  or without conductors) is covered.
- (b′) and (c): their refresh is per segment, not per event, and they stay
  as they are.

## 6. Decision

1. **Case (b): composition-rejection over static temperature bins**
   (section 5), the family named by Slepoy, Thompson and Plimpton
   ([abstract]; the binned form is this note's own). It avoids `O(K)` per
   event: `O(B + 1/a)` with a derived acceptance of at least 0.475 at
   16 bins over 380 to 470 K, and about 0.67 on the baseline lattices. #243
   prototypes it.
2. **Rejected for (b): the next-reaction method with per-cell internal
   clocks** (the form named after Anderson 2007, [unchecked]). Every clock
   must be advanced when the drive moves, which is `O(K)` per event:
   today's `per_cell_hazards`. Its shared-clock form stays on (a), (a′),
   (a″), where it is already built and measured within `log K`.
3. **Kept unchanged**, by default: (a), (a′), (a″), (b′), (c), (d), (e),
   and (b) itself unless the caller opts in (section 7). For (d) and (e)
   no method in this note avoids `O(K)` (section 3 gives the reason for
   each).
4. **Rejected alternative: a new trait method declaring
   `r_i(s) = w_i g(s)`** (the earlier draft's option A). It reaches no
   case that pays `O(K)` per event: `ThermochemicalE` cannot make that
   declaration (section 4), and the laws that can are already on the
   shared clock.

## 7. Plan for #243 (sized)

**Scope.** One function in `crates/frenkel/src/integrator.rs` beside
`per_cell_hazards` (about 200 lines), reached only by an **opt-in**
builder on `Problem` (for example `with_binned_selection`). Opt-in because
the existing tests (`per_cell_hazards_under_a_state_dependent_stress_match_brute_force`
in `tests/integrator_thermal.rs`,
`state_dependent_refresh_with_a_field_map_matches_brute_force` in
`tests/integrator_fields.rs` (a uniform map with conductors), the `PerCellHazards` rows of
`tests/integrator_thermal_determinism.rs`) pin today's bits for case (b),
and making it the default changes every existing result on that path:
that takes its own written decision after the measurement, which must
cite the two unguarded limits of section 5.3 (acceptance floor over a wide
range, and non-termination for a law whose vacant-cell rate is 0). The builder
returns an error unless the problem is case (b) in the sense of section
5.6: `General` law declaring `monotone_in_temperature`, non-uniform static
`T_i`, state-dependent piecewise-constant stress, `δ = 0`, no Joule
feedback. The result path is reported either as a new `Path` variant or
as `PerCellHazards` with a flag; a new variant also needs one line in
`frenkel-cli`'s `IntegrationPath` mapping and a `CHANGELOG.md` entry.
Reuse `bound_bin`, `BOUND_BINS`, `BOUND_RATE_SLACK`, `Detector`, `rng`.
No change to any law or to `rng`. Land #239 first if it touches
`per_cell_hazards` (#243, "Overlap").

**Tests** (about 300 lines):

- **Distribution.** Prototype against today's path on case (b) at a small
  lattice: a two-sample Kolmogorov–Smirnov test ([textbook]) on `t_BD`
  and on `Q_BD`, at a significance level stated in the test (for example
  α = 0.001 with a fixed number of samples), with **disjoint seeds** for
  the two paths (section 5.5). Bit identity against today's path is not
  available and is not asserted.
- **First event, exact.** On a few-cell lattice with known `T_i`, the
  frequency with which each cell fires first against `r_i / Σ r`, and the
  mean first-event time against `1 / Σ r`, by a chi-square and a mean test
  at a stated level. This checks the thinning without reference to today's
  path.
- **Threads.** Bit-identical `t_BD`, `Q_BD` and event list on 1, 2 and 8
  threads for seeds 0, 1 and `u64::MAX`, in the style of
  `tests/integrator_thermal_determinism.rs` (`frenkel::testing::assert_f64_bits_identical_across_threads`).
- **Order.** The event list is strictly increasing in time, so it is in
  `(time, cell)` order (section 5.2).
- **Guard.** A test law that declares monotonicity falsely makes the sample
  stop with an error (section 5.1, step 4).
- **Refusal.** The builder refuses each case of section 5.6.
- Existing tests unchanged and green.

**Measurement.** Add the opt-in to `m10_integrator_cost` as a new `PATH`
(for example `hazards-fb-binned`), run it beside `hazards-fb` from 1e3 to
1e6 cells (`L × L × 10`, one lattice size per process, one thread, load
averages stated as in the baseline report), and report seconds per event,
proposals per event (counted by the prototype) and peak memory. Compare
with `log K` and with the roadmap's constant-cost clause (within 20 % of
its cost at 1e3 channels), M10 "Done when" (c). If the detector's memory
latency (section 5.4) breaks the 20 % clause while the operation count is
flat, say which term grows. Update `docs/reports/m10-baseline.md`
(bottleneck 1 and the per-event table) and the roadmap M10 row.

**Size.** One PR of about 500 to 700 lines, most of them tests, plus a
measurement run of under an hour. If the acceptance or the cost per event
turns out far from section 5 (more than about 3 proposals per event, or
growth like `K`), #243 reports that and stops before the default
question.

## Appendix A. Acceptance arithmetic

Reproduces the tables of sections 4 and 5.3 and the range in section 4:
`python3 -I acceptance.py` with the script below saved as `acceptance.py`
(standard library only; it reads nothing from the repository).

```python
import math
from collections import Counter
B = 16  # BOUND_BINS
def hot_counts(L, Z):  # hot_spot of m10_integrator_cost.rs, cells counted per r^2
    c, cz = (L - 1) / 2, (Z - 1) / 2
    dx = Counter((x - c) ** 2 for x in range(L)); dz = Counter((z - cz) ** 2 for z in range(Z))
    out = Counter()
    for a, na in dx.items():
        for b, nb in dx.items():
            for z, nz in dz.items():
                out[380.0 + 90.0 / (1.0 + a + b + z)] += na * nb * nz
    return out
for L in (10, 100, 316, 1000):
    T = hot_counts(L, 10); lo, hi = min(T), max(T)
    for E in (6.0e8, 6.23e8):
        h = 2.0e4 - 1.0e-6 * E  # ΔH(E)/k, K
        n, tl, th = [0] * B, [math.inf] * B, [0.0] * B
        for t, m in T.items():
            i = min(int((t - lo) / (hi - lo) * B), B - 1)  # bound_bin
            n[i] += m; tl[i] = min(tl[i], t); th[i] = max(th[i], t)
        occ = [i for i in range(B) if n[i]]
        bound = sum(n[i] * math.exp(-h / th[i]) for i in occ)
        accept = sum(m * math.exp(-h / t) for t, m in T.items()) / bound
        worst = min(math.exp(-h * (1 / tl[i] - 1 / th[i])) for i in occ)
        print(f"{L}x{L}x10 E={E:.3g} T=[{lo:.1f},{hi:.1f}] worst={worst:.3f} accept={accept:.3f}")
for E in (6.0e8, 6.23e8):  # 16 equal bins over the formula's 380-470 K
    h, w = 2.0e4 - 1.0e-6 * E, 90.0 / B
    print(f"380-470 K E={E:.3g} coldest={math.exp(-h*(1/380-1/(380+w))):.3f} hottest={math.exp(-h*(1/(470-w)-1/470)):.3f}")
for T in (380.0, 420.0, 470.0):  # section 4: change of r_i/r_ref, 6.0e8 to 6.23e8 V/m
    print(f"T={T:.0f} K factor={math.exp(1.0e-6 * 0.23e8 * (1 / T - 1 / 400.0)):.4f}")
```

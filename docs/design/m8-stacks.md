# M8 design note: multilayer stacks, first slice

Status: written for issue #212; section 6 added for issue #240; section 10 for issue #438; section 13 for issue #374; section 14 for issue #754. Roadmap: `docs/roadmap.md`, milestone M8.

M3 solves the field in each layer of a 1-D stack (`fields::solve_stack`).
M1 and M2 simulate one lattice with one cell size and one rate law. This
slice composes them: each layer of a stack fails on its own lattice, under
its own field, and the stack fails when its first layer does. It adds the
composition only; the field, the integrator and the random streams are used
unchanged ("a block is designed once").

Source marks follow `CONTRIBUTING.md`, "Citation marks".

## 1. Per-layer lattice

Layer `i` has its own `Lattice` (cell size `a0_i`, lateral size, thickness)
and a relative permittivity `eps_i`. `fields::solve_stack_uncharged` gives
the uniform field `E_i` of each layer for the applied voltage. Layer `i` is
then an `integrator::Problem` whose stress is constant: field `E_i`, voltage
`E_i t_i` across the layer, the stack temperature. Nothing in the integrator
changes.

**Rejected:** one combined lattice with a layer-dependent rate. The layers
have different cell sizes and the integrator takes a single `Lattice`.

## 2. Weakest link

A stack sample is

```text
t_BD = min_i t_BD,i
```

over the layers (the lowest index on a tie; a layer that does not break down
before the end of the stress contributes no time, and a sample in which none
does is right-censored).

## 3. The product survival

Let `T_i` be the time to breakdown of layer `i` alone and `S_i(t) = P(T_i > t)`.
The stack breaks down at `T = min_i T_i`. If the `T_i` are independent,

```text
S(t) = P(all T_i > t) = prod_i P(T_i > t) = prod_i S_i(t)     [textbook]
```

so `-ln S = sum_i Lambda_i` with `Lambda_i = -ln S_i`. For layers that are
Weibull, `Lambda_i = (t/eta_i)^beta_i`, and the Weibull plot
`y = ln(-ln S) = ln sum_i (t/eta_i)^beta_i` is **not** a straight line when
the slopes differ: its local slope `d y / d ln t = sum beta_i Lambda_i / sum
Lambda_i` is a `Lambda`-weighted mean of the `beta_i`. It starts at the
smallest `beta_i` where the layer with that slope dominates, and moves
towards the largest as the steeper layer takes over. For equal layers
(`beta` and `eta` the same) the sum is `n (t/eta)^beta`: the slope is
unchanged and `eta_stack = eta n^(-1/beta)`.

This rests on three assumptions, all of which the model makes and none of
which this slice tests against experiment:

1. **No cross-interface clusters.** A defect cluster never spans an
   interface; each layer's percolation path runs between its own two faces.
2. **Independent cells and layers.** Every cell has its own random variate
   and every layer its own streams (section 5).
3. **No field feedback.** Defects do not change the field, in a layer or in
   the stack.

**One-cell layer, exact.** A layer one cell thick has `N` columns of one
cell each, and each cell touches both faces, so the layer breaks down at its
first defect. Cell `j` becomes a defect at an exponential time with the
rate `g` (constant stress), so `S(t) = (1 - p)^N = exp(-N g t)` with
`p = 1 - exp(-g t)`: Weibull with `beta = 1` and `eta = 1/(N g)`. For a
thicker layer the column-spanning model of `docs/validation/percolation.md`
is a bound only, so the test takes that layer's survival from a second,
independent single-layer Monte Carlo under a different seed and says so.

## 4. What is checked

`crates/frenkel/tests/stack_weibull.rs`, bilayer of a 1-cell layer
(`eps = 8`) on a 4-cell layer (`eps = 4`), `6 x 6` columns, 4000 samples:

- survival of the stack at seven quantiles equals `S_1 S_2` with the exact
  `S_1` and the independent `S_2`, within `|z| < 4` standard errors;
- the plot is curved: the slope over 2 to 20 % of the failures and over 80 to
  98 % differ by more than 1.0 (measured 0.96 and 2.34), and each equals the
  slope predicted by the product rule at the same times within 0.15;
- two equal one-cell layers: the maximum-likelihood `beta` interval contains 1
  and the `eta` interval contains `eta_single / 2` but not `eta_single`;
- a one-layer stack equals the plain integrator run bit for bit;
- an end time inside the distribution censors the samples where no layer
  breaks down, and `t_BD` is the minimum of the layer times otherwise;
- `stack_determinism.rs`: bit-identical on 1, 2 and 8 threads.

## 5. Independent streams (decision)

`rng::stream(seed, sample, cell)` has no layer argument, and the integrator
warns that two consumers on the same `(seed, sample)` get identical draws.
Layer `i` therefore runs under the derived seed

```text
layer_seed(seed, i) = seed XOR mix64(i)
```

with `mix64` a bijection of `u64` and `mix64(0) = 0` (the SplitMix64
finalizer, **[unchecked]**; only bijectivity is used, and each step is
invertible). Then for a fixed `seed` distinct layers get distinct seeds (the
xor of `seed` with distinct values), layer 0 keeps `seed` so a one-layer
stack is the plain run, and `rng.rs` is untouched. Different run seeds can
alias a layer of one run with another layer of another; the layers of one
run cannot.

**Rejected:** adding a layer argument to `rng::stream`. It changes the
keying every consumer relies on.

## 6. Weakening the interlayer (clause c)

**Knob.** In #240 `Stack::new` took one rate law for all layers, so the knob
it had was the field share (since #438 each layer has its own law, section
10; this section still uses one law for both). Layer 0 is a one-cell **thin layer** in the interlayer's
place, layer 1 a four-cell **thick layer** with `eps_r` 8, both `6 x 6`
columns under the stub `(E / 1 GV/m)^4`. The sweep lowers the thin layer's
relative permittivity `eps_0` through `Stack::new`. For the uncharged stack

```text
E_0 = V eps_1 / (eps_1 t_0 + eps_0 t_1),   E_1 = V eps_0 / (eps_1 t_0 + eps_0 t_1)
```

so `E_0 / E_1 = eps_1 / eps_0`: a lower interlayer `eps_r` raises its field
share (and lowers the other layer's), so it is weaker.

**Labels.** The layers are named by thickness, not "interlayer" and
"high-k". With one law for both layers, the thin layer is the stronger one
only while its field is the lower, that is while `eps_0 > eps_1`. Over that
part of the sweep the "interlayer" would have the higher permittivity, the
reverse of an SiO2 interlayer under a high-k film. The geometry of sections
3 and 4 (#212) is a separate test and keeps its permittivities.

**Closed forms.** For independent layers with times to breakdown `T_i`,
densities `f_i` and survivals `S_i`,

```text
P(layer i breaks first) = int_0^inf f_i(t) S_j(t) dt           [textbook]
```

- Thin layer on a **one-cell** thick layer: both are exponential with rates
  `N g(E_0)` and `N g(E_1)` (section 3), so the fraction is exactly
  `g(E_0) / (g(E_0) + g(E_1))`, with no Monte Carlo error on the reference
  side. The test compares with it using the binomial standard error of the
  exact value alone.
- Thin layer on the **four-cell** thick layer: `f_0 = lambda_0 exp(-lambda_0
  t)` with `lambda_0 = N g(E_0)`, so the integral is `E[1 - exp(-lambda_0
  T_1)]` over the thick layer's time to breakdown. The test estimates it from
  a single-layer Monte Carlo of the thick layer at its field in the same
  stack, under a different seed, with the standard error of that mean. The
  stack run and that run are independent, so their variances add.

**Exact per-sample monotonicity.** Every sweep point runs under the same seed
and sample indices, so each cell has the same variate at every point; only
the rates change. With one separable law under constant stress, a layer's
time to breakdown scales as `1 / g` in every sample. Lowering `eps_0` raises
`g(E_0)` and lowers `g(E_1)`, so `t_0` moves earlier and `t_1` later sample by
sample, and "thin layer first" can only switch from false to true. The test
asserts this exactly: every sample that breaks down in the thin layer at one
`eps_0` also does so at every lower `eps_0`, so the count never falls. The fractions at different
points share variates and are positively correlated, not independent.

**What is checked** (`crates/frenkel/tests/stack_interlayer.rs`, 4000 samples,
`eps_0` = 32, 24, 16, 12 and 9, so the per-cell rate ratio `(eps_1 /
eps_0)^4` spans a factor of 160; no end time, so no sample is censored. A
censored sample has `layer == None` and would be excluded from the
denominator):

- the fields move as above, and `E_0 / E_1 = eps_1 / eps_0`;
- per-sample monotonicity holds exactly along the sweep, for the four-cell
  and the one-cell thick layer (0 violations). The thin-layer counts are 191,
  543, 2104, 3550 and 3977 of 4000 (four-cell) and 17, 51, 212, 641 and 1574
  (one-cell);
- for the four-cell thick layer the fraction rises from 0.05 to 0.99; the ends
  differ by more than 4 standard errors (the sum of the two variances, which
  overstates the variance of the difference since the fractions are
  positively correlated), and they lie on either side of 0.5;
- one-cell thick layer: each fraction equals `g(E_0) / (g(E_0) + g(E_1))`
  within `|z| < 4` (largest `|z|` seen 1.6);
- four-cell thick layer: each fraction equals the closed form within
  `|z| < 4` (largest `|z|` seen 0.9);
- `stack_determinism.rs`: the sweep's bilayer at `eps_0` = 32, 16 and 9 is
  bit-identical on 1, 2 and 8 threads, with and without an end time.

A per-layer rate prefactor was not a knob of `Stack` here (it needed a
per-layer law, which section 10 adds) and is not used by this sweep.

**Source: Bersuker et al. (2008), [abstract].** Only the abstract was seen:
the SiO2 interfacial layer controls the overall degradation and breakdown of
the high-k gate stack stressed in inversion. The open copy named in the
roadmap (hdl:11380/634607) was tried: the repository record
(`iris.unimore.it/handle/11380/634607`) lists no file, so the paper is **not
read**. The direction (breakdown moves into the weakened interlayer) agrees in
kind with that abstract; the clause stays qualitative, and no number is
compared with the paper.

## 7. Citations

- Suñé, Tous and Wu (2009), on breakdown statistics of a stack of layers:
  **[abstract]**. Only the bibliographic record and abstract were seen, and
  the DOI has not been resolved by this note's author. No equation or number
  is taken from it, and this note does not claim agreement with it. The
  product rule above is derived in section 3 from its stated assumptions
  and is a **[textbook]** result.
- Bersuker et al. (IEDM 2008, doi:10.1109/IEDM.2008.4796816): **[abstract]**,
  not read (section 6). Direction only, no equation or number.
- SplitMix64 finalizer (section 5): **[unchecked]**.

## 9. Populations of stacks (#390)

`stack::StackPopulation` runs the per-sample draws of
`population::PopulationSpec::draw` (the one draw; see
`docs/design/m1-m8-population.md`) through the layered weakest link. It adds
no physics and no constant.

- **Thickness.** The draw scales every layer by `s = r (1 - tau)` (`tau`
  only for an extrinsic sample) at the constant stack voltage. Because the
  scale is common to all layers the divider `t_i/eps_i : t_j/eps_j` does not
  change, and `fields::solve_stack_uncharged` on the scaled thicknesses gives
  `E_i / s` with `E_i` the nominal layer fields. The runner computes `E_i / s`
  rather than a second solve: a one-layer population is then bit-identical to
  `Population::run` (which divides the nominal field by `s`), and a solve's
  different rounding would break that. A test checks the two agree to `1e-12`.
  Each layer keeps its nominal voltage drop.
- **Area, edge, roughness.** The same `sample_lattice` and `cell_fields`
  code as the one-layer runner; the one drawn area ratio applies to every
  layer. A layer rounds to its own whole number of lateral cells
  (`n = round(n_0 sqrt(a))`), so the realised area ratios differ between
  layers. They are reported per layer (`StackPopulationSample::realised`), not
  traced. `StackPopulationSample::draw` carries layer 0's realisation. A layer
  of one lateral cell stays one cell for any admissible spread; a drawn area
  that rounds to no cell is `BelowOneCell`.
- **Roughness stream.** Layer `i` uses the roughness domain of
  `layer_seed(seed, i)`; layer 0 has the one-layer stream.
- **Checked.** One layer equals `Population::run` bit for bit with every
  spread and `f_ext` non-zero; zero variation equals `stack::run`; 1, 2 and 8
  threads agree bit for bit. `failure_fractions` takes the same statistics
  over the stack `t_BD` through `population::failure_fractions_by`.

## 10. A rate law per layer (#438)

`Stack::new` and `StackPopulation::new` take `laws: &[&dyn GenerationRate]`,
one per layer in layer order; a count other than the layer count is
`StackError::LawCount`. Nothing else changes: `Problem::new` already takes a
law, the seed scheme is the same, and a slice of one law repeated is
bit-identical to the former single law (the existing tests pass with only
the constructor call changed).

In `[stack_mc]` a layer may carry a `rate_law` table with the keys and checks
of the top-level `[rate_law]` (`power_law` is refused there for the reason
it is refused at the top level). A layer without one inherits the top-level
`[rate_law]`. Parameters of a layer's own law are reported as
`stack_mc.layers[i].rate_law.<key>`, with the source of the top-level ones.
`summary.json` gains `failing_layer_fractions` (`count / samples`),
`failing_layer_fractions_of_broken_down` (`count / broken_down`, 0 for every
layer when nothing broke down) and `layer_laws`.
`stack::layer_fractions` gives the same for library results of `run` and
`StackPopulation::run`.

**Checked** (`crates/frenkel/tests/stack_layer_laws.rs`):

- Separate law objects with equal parameters equal the shared law bit for
  bit; two identical one-cell layers with their own laws are exponential with
  `eta = 1 / (2 N g)` (the product rule of section 3).
- A layer whose rate prefactor is 0 never fails: every sample fails in the
  other layer, exponential with that layer's `1 / (N g)`.
- Two one-cell layers with prefactors `p_0`, `p_1`: the fraction failing
  first in layer 0 is `p_0 g(E_0) / (p_0 g(E_0) + p_1 g(E_1))` (competing
  exponentials, [textbook]), within 4 standard errors, and rises with `p_0`.

**What is not a published reproduction.** The bilayer sweep
(`bilayer_interlayer_sweep_matches_the_analytic_field_division`) is a
**consistency check** with explicit per-layer laws: SiO2 (permittivity 3.9)
of 1 to 4 cells under one high-k cell (21), the layer fields against the
analytic division `E_1 = V / [d1 + d2 (eps1/eps2)]`, the one-cell case
against competing exponentials, and the fraction failing first in the SiO2
layer falling with its thickness and crossing 1/2 (0.81, 0.32, 0.14, 0.08 measured). The high-k prefactor is
`assumed`. A bounded search for a published result is recorded in
`docs/literature/sio2-high-k-bilayer.md`: Padovani and La Torraca 2023 is
[read] for the Gauss-law division and the degradation index (arithmetic
checked in a test); its simulated first-failing layers come from a closed
simulator and are not reference data, and no published sweep against
interlayer thickness was found. The Casperson thesis
(doi:10.7907/D90P-6821) text stays unavailable (#289). The published
comparison stays open under the record of section 6.

## 11. One lattice for the whole film (#468)

**Problem.** A graded film cut into `N` thin layers is `N` independent films
under section 2: each breaks when a path crosses only its own thickness and
the stack takes the minimum. The answer depends on `N`. Measured here with
`examples/m8_graded_film.rs` (6 nm, barrier, mass and permittivity graded
linearly, injection-energy law, +2 V, drives from the conduction solve), the
independent-layers median moves with the slicing: log10 t = 15.16, 15.50,
15.61, 15.65, 15.57, 15.38, 14.54 for 2, 3, 4, 6, 8, 12, 24 steps. Times are
uncalibrated (the law's `lambda_ref` is `assumed`): only differences count.

**Method.** `Problem::with_cell_drives` gives every cell of one lattice its
own static drive (field, voltage, current density, injected flux, carrier
energy), generalising `with_fields` (which scales the field only) to the
polarity-dependent law. A non-uniform map selects `Path::PerCellHazards`
(cells independent, each with its own rate); a uniform map changes nothing, so
a film whose grading has start equal to end is the uniform layer bit for bit
(test `graded_start_equal_to_end_is_the_uniform_film`). `OneLattice` builds
the film from per-depth drives; `Stack::one_lattice` builds the same from a
stack of uniform layers of a common cell size and lateral size, so both models
run from the same inputs. `run_one_lattice` also returns the depth histogram
of the spanning cluster: the connected defects touching both electrodes at
`t_BD`, which holds the completed path and any dead-end branches on it.
Determinism across thread counts is tested (1 and 2 threads here, as for the
other stack runs: each sample is one task). The per-depth *law* (different law
parameters per depth) is out of scope: one law, depth-varying drives.

**Result 1: with the conduction solve's drives the graded film never breaks
down on one lattice.** At +2 V the solve delivers 2.0 eV to the layer next to
the anode and 0 eV to every other step (the energy above the band edge is
floored at 0, `Injection`), for every grading tried (barrier rising or falling,
offsets 1.5 to 6 eV). A cell with rate 0 never fires, so no path can cross the
film: every sample is censored at every `N`. The independent-layers number is
finite only because it is the minimum over layers and one layer, the thin one
at the anode, is active; its drift with `N` above is consistent with that layer's
thickness `6 nm / N` shrinking (not separately tested). This is a property of the ballistic energy picture, not
of the integrator. Whether a zero-energy cathode-side region should block the
path or be bridged is decided in section 12 (#490): it blocks.

**Result 2: convergence with depth steps, for a strictly positive profile.**
With the delivered energy set linear in depth from 2.2 to 2.8 eV at a constant
flux (illustrative, not from the conduction solve; the `N = 24` lattice and the
variates are shared by every `N`), 192 samples, one seed:

| steps `N` | one lattice, log10 median t | independent layers |
|---|---|---|
| 2 | 4.536 | 2.561 |
| 3 | 4.843 | 2.177 |
| 4 | 4.970 | 2.013 |
| 6 | 5.078 | 1.752 |
| 8 | 5.067 | 1.556 |
| 12 | 5.093 | 1.147 |
| 24 | 5.106 | -0.356 |

The one-lattice median converges: it moves 0.235 decades from 3 to 6 steps,
then 0.015 and 0.013 decades for 6 to 12 and 12 to 24 (the independent-layers
median keeps falling, by 1.5 decades from 12 to 24). Successive halvings give
an observed order `p = log2(|d1| / |d2|)` of 4.0 (3, 6, 12) and 2.2 (2, 4, 8):
second order or better, as expected of a midpoint sampling of a smooth drive.
Beyond about 6 steps the differences (0.01 to 0.015 decades) are at the scale
of the sampling noise of 192 samples, so no order is claimed from the last
pair (0.24). The mean spanning-cluster share per cell layer rises with depth
from the electrode at the applied voltage, where the rate is lowest.

**Result 3: two layers, a range of rate ratios** (two layers of 12 cells,
`r = rate(layer 1) / rate(layer 0)`, equal permittivity; log10 median t):

| `r` | one lattice | independent | path share in layer 1 |
|---|---|---|---|
| 1e-4 | 8.187 | 4.189 | 0.239 |
| 1e-2 | 6.187 | 4.189 | 0.239 |
| 1 | 4.238 | 4.145 | 0.498 |
| 1e2 | 4.189 | 2.196 | 0.758 |
| 1e4 | 4.189 | 0.196 | 0.758 |

The one-lattice time follows the **slower** layer (it moves one decade per
decade of `r` below 1 and is flat above), because a path has to cross both
layers; the independent-layers time follows the **faster** one. They agree
only near `r = 1`, to about 0.1 decade (4.238 against 4.145). So the
independent-layers model is not a good approximation for a *series* stack
where one layer's rate dominates, which is the opposite of the expectation
stated when the issue was filed: the minimum over layers describes a stack in
which the breakdown of any one layer ends the device's life, and a stack in
which the path must cross every layer is described by the one-lattice run. The
test `one_lattice_time_follows_the_slower_layer_independent_layers_the_faster`
checks it for `r = 100`.

**Result 4: the limit** of four layers of 6 cells, rate 1 in layer 0 and `eps`
in the others (single film of layer 0 alone: 4.087):

| `eps` | one lattice | difference from the single layer, decades |
|---|---|---|
| 0 | censored | n/a |
| 1e-6 | 10.217 | 6.130 |
| 1e-4 | 8.217 | 4.130 |
| 1e-2 | 6.217 | 2.130 |
| 1 | 4.238 | 0.150 |

With rate zero in all but one layer no path crosses the film: the run never
breaks down, where the single film of thickness `t` does (test
`a_layer_with_zero_rate_blocks_the_one_lattice`). For `eps > 0` the time is
the time of the slow layers, `-log10 eps` decades above the single layer's
(one decade per decade of `eps` in the rows 1e-6 to 1e-2). At `eps = 1` the difference of
0.15 decades is the cost of crossing `T = 4t` instead of `t` at equal rates.

**Reference.** Percolation across layers with different defect-generation
rates is the standard picture for two-layer gate stacks; Nigam, Kerber and
Peumans, IRPS 2009, "Accurate model for time-dependent dielectric breakdown of
high-k metal gate stacks", was named in the issue and is cited from memory:
**unverified, not read**. Nothing here is taken from it.

## 12. A cathode-side step with no kinetic energy blocks the path (#490)

**Question.** On one lattice (section 11) a step that is delivered 0 eV has
rate 0 and never fires, so no path crosses the film. Should that region block
the path, or be bridged (a rate floor, tunnelling through it, a different
treatment of the layer next to the cathode)?

**Decision: it blocks. `StackIv::injection` and the law are unchanged.** The
graded film at +2 V does not break down on one lattice under the
injection-energy law, and the note below says why it must not.

**Why.** The delivered energy of a step is `E_F,c - U` at its anode-side
interface (floored at 0), `E_F,c` the cathode Fermi level and `U` the band edge
there ([textbook]: the kinetic energy of a ballistic carrier is its energy
above the local band edge). With a graded barrier of 1.5 to 3 eV and 2 V over
6 nm the carrier crosses the film under the barrier (direct tunnelling) and
has kinetic energy only where it emerges at the anode, where it has `q|V|`
(the `E_max = qV` regime of Suñé and Wu 2004, [read], already used by
`HydrogenRelease`; the paper guarantees it only for oxides below about 3 nm, so
for a 6 nm film it is the model's assumption, not a measured fact). So the zero is the law's input, not an artefact: the
energy-driven mechanism it describes acts at the anode side. The path-crossing
requirement of one lattice then asks that same mechanism to degrade a region
in which it does not act. Any bridge would add a *second* mechanism for the
cathode side (a rate floor, a thermochemical or field term, tunnelling-assisted
generation): a new model with its own parameters, not a treatment of the same
one. No source for the size of such a floor was read, and an unsourced floor
would be `assumed` and would set the breakdown time by itself, because the
slowest step of a series path sets it (section 11, results 3 and 4). That is
the reverse of a conservative choice, so none is adopted.

**Measured** (`examples/m8_graded_film.rs`, section 1c: the film of section 1a
with six steps against voltage, same lattice and variates; the run takes about
30 s):

| V [V] | smallest delivered energy over the steps [eV] | one-lattice median |
|---|---|---|
| 2.0, 3.0, 4.0, 5.0, 6.0, 6.5 | 0.000 at each | censored at each |

6.5 V is the upper limit of the law (`docs/data-provenance.md`). The step next
to the cathode has its anode-side interface `d/N` from the cathode, where the
band edge is still about the barrier height above `E_F,c` unless `qV` exceeds
about `N` times the barrier, so the zero persists over the whole range of the
law. Section 1a (the convergence with depth steps, +2 V) is re-run and is
unchanged: every one-lattice sample censored at `N` = 2 to 24, the
independent-layers median at 15.16, 15.50, 15.61, 15.65, 15.57, 15.38, 14.54.
There is no convergence order to state for the graded film: a quantity that is
censored at every `N` has none. The order measured for a strictly positive
profile stays that of section 11, result 2.

**Consequence for use.** The one-lattice run needs a drive that is positive in
every step. Under this law that holds only when the stack voltage is high
against the barriers, or when the grading leaves no step above the cathode
Fermi level. For a film that must break down below that, the injection-energy
law is not the model and another one has to be chosen and sourced; the
independent-layers minimum hides the problem by reading only the active step.

**Sources.** Suñé and Wu 2004 as in `docs/data-provenance.md` (HydrogenRelease
rows), [read]. Padovani et al. 2023 (full text of the 5-page manuscript, [read];
`docs/literature/m8-cathode-side-treatment.md`) writes the generation rate as a
single field- and temperature-dependent form (thermochemical) whose prefactor,
in the carrier-injection reading, holds the probability that a precursor holds
two electrons. It is nonzero at every position and has no kinetic-energy gate,
and the paper states no rate floor and no tunnelling bridge for a
kinetic-energy law. So the published treatment of the cathode side is a
different law, not a bridge for this one: this confirms that any bridge is a
second mechanism, and the decision (**blocks**) stands. No number is taken from
the paper, so `docs/data-provenance.md` has no new row, and any floor stays
`assumed`. No other full text on the cathode side was found (search terms and
the sources only seen as abstracts are in the note); the tunnelling-assisted
route of `docs/design/m4-conduction.md` remains the in-tree candidate if a
bridge is wanted. A film that must break down below the voltage where every
step gets energy needs the effective-energy law instead, with parameters
sourced from read papers (a separate issue).

**Test.** `a_step_behind_a_band_edge_above_the_cathode_fermi_level_gets_zero_energy`
(`tests/conduction_stack.rs`): two 3 eV layers at +2 V and -2 V, with energy
loss on and off, give the anode step `q|V|` and the other step exactly 0, the
law's rate is exactly 0 there, and `V = 0` gives zero everywhere.

## 13. One solve for the fields and the injection (#467)

`Stack::new` solves the uncharged stack: it sees thickness and permittivity
only, so electrode offsets and the built-in field (#441) never reach the
Monte Carlo's drive, and `with_injection` only adds flux and energy. The
polarity-dependent run needs both halves from one solve, so:

- `StackIv::injection` also returns each layer's signed field (the slope of
  the potential-energy profile over `q`: the built-in field is in it), the
  current density and the cathode side.
- `StackIv::injection_by_group(state, v_c, groups)` aggregates them over user
  layers (a `GradedLayer` expands to sub-layers): the mean field over the
  group, and the energy at the group's anode-side interface.
- `Stack::with_conduction(&GroupInjection)` replaces the layers' fields and
  drives with those of the solve, as magnitudes for the laws (`layer_fields`
  stays signed).

Decided, not a second field solver: the conduction profile is the field
solve; `Stack::new` stays for runs without conduction. The fallback of
stating that the fields exclude the built-in field is not needed. Rejected:
`Stack::new` taking a `StackIv` (it would couple the Monte Carlo module to
the conduction module for every caller). The image-force lowering is applied
to the profile the mechanisms integrate over only (`StackIv::with_image_force`);
fields and energies come from the profile without it.

**Checked** (`crates/frenkel/tests/stack_conduction.rs`,
`crates/frenkel-cli/tests/stack_polarity.rs`): the built-in field of a 0.6 V
electrode difference over a layer appears in its field at both signs; a
mirror-symmetric stack is bit-identical at both signs; reversing the layer
order and the sign reproduces the currents, energies and rates (and the
medians within sampling); a graded layer with equal ends reproduces the
uniform layer (rates to 1e-4, the quadrature panels differ); the CLI run
reproduces the rows of `examples/m8_polarity.rs`. The stack, geometry,
barriers, masses and Fermi energy of the example are `assumed`; no dataset is
added (`docs/data-provenance.md` unchanged).

**Not modelled** (reported in the output as `not_in_effect`): graded film as
one percolating film, non-ballistic delivery, hole conduction, an interface
step, a semiconductor electrode. The list is derived from the models the run
used; the yield above 3.5 eV is in use and is reported per layer as
`yield_branch`.

## 8. Out of scope

Rate-law parameters taken from `materials.rs` (it holds no reference rate,
acceleration or activation energy; deriving them from `TrapDepth` is a
modelling claim needing its own paper), interface-trap physics and
cross-interface clustering, trapped-charge feedback on the stack field,
and conduction and I-V of the stack (M4). Per-layer laws are in scope since
#438; CLI exposure is `[stack_mc]` (#211).

## 13. The cap interface (#374)

**Problem.** In the dielectric between conductors the breakdown path is
reported along the interface with the cap: Chen et al. (2006) find Cu
accumulated only there after stress (Figs. 8 and 9) and build their lifetime
on diffusion along it (Eqs. (4) to (6c)); Suzumura et al. (2006) show the
failure at the interface between the inter-level dielectric and the Cu
barrier dielectric (Fig. 8). A layer of [`Stack`] is a film in series between
two electrodes, and `Stack::new` divides the voltage as a series stack. The
interface is not that: it is a slab that lies beside the bulk of the gap and
spans it like the bulk, under the same lateral field.

**Representation (decision).** The lateral gap is cut into two layers of the
weakest link of section 2: the bulk of the dielectric and the one row of cells
along the cap. Both span the gap, so both take the gap field `V / s`. That
field is set per layer through `Stack::with_conduction`, which is how a
caller gives each layer its own field, and not by the series division of
`Stack::new`. Each layer carries its own law (section 10), and `min_i t_BD,i`
is the race between the two paths. The assumptions are those of section 3
(independent layers, no cross-interface cluster, no field feedback); nothing
in `stack` changes.

**What weakening is.** The interface's own rate parameter is its rate at the
reference condition, a multiple `r` of the bulk's. The alternative of giving
the interface its own `g`, the coefficient of `√E` at its own permittivity
(Suzumura et al. read their fitted `kPF = 4.9` as the interface between FSG
at 3.7 and SiN at 7.0), changes nothing at the reference condition, where
every law has the rate `lambda_ref`: it acts away from it, and makes the
interface the weaker path below the reference field.

**Checked** (`crates/frenkel/tests/stack_layer_laws.rs`; both laws the √E law
of #372; 1 nm cells, 6 columns, a gap of 4 cells, the bulk 3 rows and the
interface 1; 4000 samples; every number of the geometry is `assumed`):

- four-cell gap, `r` = 0.25, 1, 2, 4 and 16: the interface's share of the
  first breakdowns is 0.0008, 0.183, 0.634, 0.940 and 1.000, and exact per
  sample a sample that fails in the interface at one `r` does so at every
  larger `r` (`r` a power of two scales every cell's time exactly);
- equal laws: the share is at most the column share `1 / 4`, since joining
  columns into the larger lattice can only shorten the bulk's time (measured
  0.183, 11 standard errors below);
- one-cell gap, exact: every cell spans the gap, the layers are exponential
  clocks, and the share is `6 r / (6 r + 18)`: 0.0769, 0.250, 0.400, 0.571
  and 0.842 against 0.0712, 0.2440, 0.3937, 0.5643 and 0.8423 measured
  (largest `|z|` 1.35);
- Suzumura et al.'s Structure A from the preset values only (FSG `k` 3.7,
  interface `kPF` 4.9, Poole–Frenkel form, equal rates at 3.13 MV/cm and
  250 °C): the share rises as the field falls through the five fields of
  their Fig. 7, 0.183, 0.304, 0.461, 0.670 and 0.863.

**Not a published reproduction.** The papers give no share to compare: they
show where the failure is and which path the ions take, not how often a
weakened interface fails first. The check is a direction, as clause (c) is.
Report and the measured comparison: `docs/reports/m8-interconductor.md`.

**Sources.** Chen et al., IEEE Int. Reliability Physics Symp. Proc. 2006,
p. 46, doi:10.1109/RELPHY.2006.251190, and Suzumura et al., ibid. p. 484,
doi:10.1109/RELPHY.2006.251266: both **[read]** (#372, #374).

## 14. Coaxial cylindrical shells: radial sub-slab hazards (#754)

**What it adds.** `Stack::with_geometry` puts a stack on the shared radial
solve of M3 (#752, `fields::solve_coaxial_stack_uncharged`) instead of the
planar one; `[stack_mc]` selects it with the keys of `[stack]`
(`geometry = "coaxial_cylindrical"`, `r_inner`). Planar stacks, inputs and
results are unchanged bit for bit: `Stack::new` stays planar and
`with_geometry(Geometry::Planar)` on a fresh stack is the stack `new` gives.

**Sub-slabs.** The field of a shell is not uniform: `E_r(r) = V / (eps_j r S)`
falls as `1 / r`. The lattice of a layer keeps its `nx x ny` columns and its
`nz = t_j / a0` cell layers, and cell layer `k` is the **sub-slab** of its
shell from radial depth `k a0` to `(k + 1) a0` (the last ends at the shell's
outer face). `Stack::problems` gives every cell its own drive through
`Problem::with_cell_drives` (section 11): the field at the sub-slab's
mid-depth (`field_at_depth`), the potential drop across it
(`voltage_drop_between`, which sums `sub_shell_voltage_drop` over the shells
the slab spans), both as magnitudes as after `with_conduction` (note,
section 4), and the layer's other entries (flux, energy, current density).
The nominal drive of a layer (`Stack::drives`) is its shell's, the drop over
the shell and its mean field; `Stack::layer_fields` stays signed. A
non-uniform map runs on `Path::PerCellHazards`. Mid-depth sampling of a
smooth `1 / r` field is second order in the cell thickness, as the depth
steps of section 11 were.

**The cylindrical volume measure (decision).** A law's rate is per cell, and
a cell stands for a volume of dielectric. The lattice's `nx x ny` columns
are the columns of a patch of **reference face area `A_ref` on the inner
electrode**, the layer's `Lattice::area`: the lateral cell count is kept at
every radius, so the farther a column lies from the axis the more dielectric
it stands for. For axial length `L`, the sub-slab from `r_lo` to `r_hi`
has angle `A_ref / (r_inner L)` and occupies a fraction
`A_ref / (2 pi r_inner L)` of the annulus.

```text
V = pi (r_hi^2 - r_lo^2) L A_ref / (2 pi r_inner L)
  = A_ref (r_hi - r_lo) (r_hi + r_lo) / (2 r_inner)
```

against `A_ref (r_hi - r_lo)` for a planar slab: a ratio
`(r_hi + r_lo) / (2 r_inner)` (`volume_ratio_between`, evaluated as
`1 + (z_lo + z_hi) / (2 r_inner)` in depth coordinates, 1 at the inner
electrode). That ratio is the **hazard weight** of the sub-slab's cells
(`Problem::with_cell_weights`, new: the rate of a cell is `w_i` times the
rate at its drive, on `Path::PerCellHazards`; a map that is all `1` is no
map). The reference is the same in the planar comparison below, where the
weight is 1 everywhere. **Rejected:** rescaling the flux or the current
density per cell; those are per unit area of the cathode and are the
conduction solve's (M4, section 18), and a field-driven law reads neither.

**Conduction in the same geometry.** `StackIv::with_geometry` (#753) and
`Stack::with_geometry` take the same `Geometry`, and `GroupInjection` gains
`radial`: the conduction stack's radial solution at the solve's effective
bias (`PotentialProfile::effective_bias`: the applied voltage plus the
built-in rise of unequal electrodes and interface steps), the one solve that
holds the applied and the built-in field together. `Stack::with_conduction`
reads the sub-slab drives from it, so the built-in field is in the local
fields as it is in the layer fields (section 13), at equilibrium too, and a
graded layer's sub-slabs span its conduction shells. The solve must match
the stack geometry, inner radius and outer depth of each layer group.
The depth comparison allows for rounding when summing graded subdivisions.
In the CLI, image-force lowering is available only for planar geometry
(#753).

**The cell maps are built on first use (decision, operator ruling of
2026-12-16 on #779; it reverses the eager build of #754).** The per-cell
maps (`Stack::cell_drives`, `Stack::cell_weights`) are one private,
thread-safe cache. A builder that changes the geometry or the nominal
drives (`Stack::with_geometry`, `Stack::with_injection`,
`Stack::with_conduction`) drops it and builds nothing; the first reader
fills it from the radial solution and the nominal drives of the moment,
through the same sub-slab calculation as before, and later readers share
that build. A `[stack_mc.conduction]` run therefore no longer fills a set
of maps at the applied bias only to discard it unread when the conduction
solution replaces the radial solution: the chain from `with_geometry` to
`with_conduction` builds its maps once, at the first read, from the
conduction solve. `Stack::one_lattice` reads the sub-slabs themselves, one
drive and weight per cell layer, and leaves the cache empty. The geometry
and conduction checks stay in the builders, the public borrowed slices and
their cell order are unchanged, and a planar stack's maps stay empty. The
sub-slab depths are evaluated in the same order as before, so every drive
and weight keeps its bits.

**Convergence to planar.** The hazard weights approach 1 with a correction
of `O(d / r_inner)`, where `d` is the total thickness. The convergence test
uses a single uniform layer at positive bias without conduction, with
matched thickness, material, stress and reference area. In that comparison,
the coaxial fields differ from their planar counterparts by a relative
`O(d / r_inner)`, and the test's smooth field-only law with positive rates
gives a relative median breakdown-time error of the same order.

Field-driven convergence requires matching limiting fields at each cell in
the law's sign convention. At negative bias without conduction, the planar
drive supplies a signed field and the coaxial drive supplies its magnitude,
so a sign-sensitive law can give different medians. Both conduction-coupled
drives use magnitudes. In a graded group, coaxial cells read their local
fields and planar cells all read the group's mean field. At zero applied
bias, coaxial cells retain any built-in field and planar conduction reports
zero field. These differences can persist as curvature vanishes. Laws
that read other drive entries also require those entries to approach their
planar values.

In a uniform layer, the sub-slab drop tends to the limiting local field
magnitude times the sub-slab thickness. The regular planar `Stack` gives every
cell the full layer drop. With matching limiting fields and voltage signs,
the voltage drives agree in the limit for one cell through the layer
thickness or in a comparison that uses the same sub-slab drop on the planar side.
A voltage-sensitive law in a multi-cell layer generally approaches a
different median under the usual planar convention. For example, with 5 V
across four equal cells of one layer, the radial drive approaches 1.25 V per
cell while the regular planar drive is 5 V.

**Checked** (`crates/frenkel/tests/stack_radial.rs`,
`crates/frenkel/tests/integrator_weights.rs`,
`crates/frenkel-cli/tests/examples.rs`; every number illustrative,
`assumed`; no dataset is added):

- two shells of 4 and 2 cells around 10 nm: every cell's drive is the
  closed-form field at its mid-radius and the closed-form drop across its
  sub-slab, its weight `(r_lo + r_hi) / (2 r_inner)`, to `1e-12`; a deeper
  cell layer has the lower field and the larger weight; the nominal drives
  are the shells';
- a one-column lattice, with the field law `(E / 1 GV/m)^4` and with the
  voltage law: every cell fires at `E_i / (w_i rate_i)`, its variate over its
  weighted rate, on the event list, to `1e-12`;
- field-driven convergence: one 4 nm shell of four 1 nm cell layers, `6 x 6` columns,
  4000 samples, seed and sample indices matched, at `d / r_inner` = 1/2 to
  1/16: the relative error of the median against the planar run is 0.132,
  0.088, 0.052, 0.029, 0.016, that is 0.26 to 0.50 times `d / r_inner`:
  bounded by `1.0 d / r_inner`, above `0.1 d / r_inner`, and falling by a
  factor below 0.8 per doubling of the radius;
- voltage-driven convergence: the one-column, four-cell power-law fixture
  approaches the median predicted from a 1.25 V cell drive at 1 mm and
  1 m inner radius, using the same seeds and samples as the 5 V planar run;
- the weights: a map of `1` is no map bit for bit; a uniform weight `w`
  divides every time by `w` under a constant stress and scales the
  cumulative hazard by `w` across a breakpoint; the count, value, ramp and
  binned refusals are typed errors;
- the conduction solve: `GroupInjection::radial` is the solve at
  `V - V_fb`, the cells read it with unequal electrodes at bias and at
  equilibrium (the built-in field alone), and a graded layer's four sub-slabs
  sum to its drop across ten shells. Tests cover geometry, radius and
  depth mismatches and planar coupling;
- Fowler–Nordheim as the mechanism (one 5 nm shell around 20 nm at -6 V, the
  inner electrode injecting): the flux is the mechanism's radial current
  density over `q`, and the cells read the same radial solution;
- `t_BD`, the failing layer and each layer's `t_BD` are bit-identical on 1,
  2 and 8 threads, with and without an end time and with the conduction
  solve (`assert_f64_bits_identical_across_threads`);
- the CLI: `[stack_mc]` with the radial geometry is the library run bit for
  bit, with and without `[stack_mc.conduction]`; geometry omitted equals
  `geometry = "planar"` and the summary carries neither key; `stack_mc.r_inner`
  is reported with its source, unit and uncertainty. Coaxial conduction
  reports the mean weighted cell rate and the branches and drive validity
  flags observed across the sub-slabs. The validation names
  `stack_mc.geometry`, `stack_mc.r_inner` and
  `stack_mc.conduction.image_force`;
- one lattice across the shells (#775, `crates/frenkel/src/stack.rs`): two
  shells of 3 and 2 cells on a `3 x 3` plane carry their sub-slab drives
  (the closed forms to `1e-12`, the layers' flux and energy included) and
  their weights into five cell layers of the shared lattice in layer order,
  each over its whole plane, and the sum over one representative cell per
  depth plane is the sum of the sub-slab weights; a single 4 nm shell around
  2 nm is the independent single-layer run bit for bit (same seed, samples
  and stress duration, 96 of 256 samples failing before the end time), and
  without an end time its shared-lattice median is 0.844 of the equal-thickness
  planar film's (mean 0.864; 512 samples, one seed): close curvature lowers
  the failure time; at `r_inner = 1 m` (`d / r_inner = 4e-9`) the curved and
  planar shared-lattice medians agree to `3.5e-9` and the means to `2.0e-9`,
  against an explicit tolerance of `1e-7`; both the planar and the curved
  one-lattice runs are bit-identical on 1, 2 and 8 threads;
- the cell maps on first use (#779, `crates/frenkel/src/stack.rs`): the
  chain from `with_geometry` to `with_conduction` has no maps until the
  first read, which builds them once from the conduction solve's radial
  solution (the closed forms at the effective bias), and a later read,
  through the accessor or through `problems`, is the same build; a map that
  was read is dropped by `with_injection`, `with_conduction` and
  `with_geometry`, in both directions between planar and coaxial, and the
  next read carries the new flux, energy, current density and fields, or is
  empty for a planar stack; a shared-lattice run reads the same sub-slabs
  and leaves the maps unbuilt. Measured once against the eager build at
  `108346c`, the same seeded fixtures before and after: the map contents,
  the seeded per-layer and shared-lattice samples and the CLI
  `[stack_mc.conduction]` reports (planar and coaxial, at both polarities)
  are identical bit for bit.

**One lattice across the shells (#775).** A percolation path that crosses
the shell interfaces on one lattice (section 11) reads the same sub-slabs as
the independent layers: `Stack::one_lattice` takes the sub-slab drives and
hazard weights in layer order, one per cell layer, which is the
shared lattice's own cell order (`Lattice::index` is depth-major, and the
layers share the cell size and the lateral dimensions); since #779 it reads
them from the sub-slab calculation itself and does not build the per-cell
maps. Each cell layer keeps its sub-slab's complete drive, the local field,
the drop across the sub-slab and the layer's flux, energy and current density
entries, and the weight of its sub-slab on every cell of the plane.
`OneLattice::with_depth_weights`
takes one weight per cell layer and expands it over the lateral plane once;
`OneLattice::problem` hands the map to `Problem::with_cell_weights`.
`OneLattice::new`, the planar run (the layers' nominal drives, no map) and
the incompatible-layer refusal are unchanged. A single shell is the same
problem on either model: layer 0 runs under the run seed itself and the
shared lattice is the layer's own, so the two runs agree bit for bit. The
run is on `Path::PerCellHazards`. The sub-slab drop is the local field over
one cell, so a voltage-sensitive law reads a different entry than on the
planar shared lattice, as above.

**Not modelled.** A cell of the lateral grid is a sector of growing width, so
the lateral neighbour relation is that of the reference patch at every
radius; no curvature of the path is added. `StackPopulation` (section 9) is
planar.

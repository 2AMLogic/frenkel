# M8 design note: multilayer stacks, first slice

Status: written for issue #212. Roadmap: `docs/roadmap.md`, milestone M8.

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

## 6. Citations

- Suñé, Tous and Wu (2009), on breakdown statistics of a stack of layers:
  **[abstract]**. Only the bibliographic record and abstract were seen, and
  the DOI has not been resolved by this note's author. No equation or number
  is taken from it, and this note does not claim agreement with it. The
  product rule above is derived in section 3 from its stated assumptions
  and is a **[textbook]** result.
- SplitMix64 finalizer (section 5): **[unchecked]**.

## 7. Out of scope

Material parameter sets (HfO2, Al2O3, SiN), interface-trap physics and
cross-interface clustering, trapped-charge feedback on the stack field,
conduction and I-V of the stack (M4), and CLI exposure (#211).

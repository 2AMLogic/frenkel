# M8 design note: lateral and vertical gaps

Status: written for issue #373 (part of #359). Roadmap: `docs/roadmap.md`, milestone M8.

Every earlier geometry is a film between two plates. This slice adds breakdown
across a **lateral gap** between neighbouring lines (spacing `s`, length `L`,
line thickness `h`) and across a **vertical gap** between levels (spacing `s`,
overlap area `A`), with the spacing varying along the line. It composes the
existing lattice, integrator, field solver and random streams
(`crates/frenkel/src/gap.rs`); it adds no rate law and no field solve.

Source marks follow `CONTRIBUTING.md`, "Citation marks". No paper is cited for a
number: the weakest-link algebra is **[textbook]** and the spacing distribution
is `assumed` (section 3).

## 1. Geometry

The facing area (`L h` for the lateral gap, `A` for the vertical one) is cut
into `n` identical square **tiles** of `T x T` columns of cells, each a
`Lattice` whose thickness is the local spacing. `n = L h / (T a0)^2` must be a
whole number (within `lattice::INTEGER_TOLERANCE`) of at least one; the mean
spacing must be a whole number of cells of at least one. Anything else is
refused with `GapError` (`BelowOneTile`, `NotWholeTiles`, `Lattice(..)`), in the
style of `LatticeError`. A spread above the mean spacing is refused
(`SpreadAboveMean`).

**Field.** Lateral: uniform between the parallel edges, `E = V / s` (the first
model; the 3-D map, #347, is separate work). Vertical: the 1-D solution
`fields::solve_stack_uncharged` of one layer of the stated permittivity, which
equals `V / s`; going through the solver keeps the door open to a multi-layer
vertical gap.

**Rejected:** a non-square `L x h` lattice. `Lattice` is square in plan, and
tiling reuses it unchanged; length then enters through the tile count.

## 2. Length scaling (closed form)

Tiles are independent (independent cells, no cluster crosses a tile edge, no
field feedback), so with `T_k` the time to breakdown of tile `k` and `S_1` the
survival of one tile

```text
S_gap(t) = P(min_k T_k > t) = S_1(t)^n                         [textbook]
```

At fixed spacing and thickness `n` is proportional to `L`: area scaling becomes
length scaling. If one tile is Weibull, `S_1 = exp(-(t/eta_1)^beta)`, then
`S_gap = exp(-n (t/eta_1)^beta)`, so `beta` is unchanged and

```text
eta(L2) = eta(L1) (L2 / L1)^(-1/beta)       (doubling L: eta x 2^(-1/beta))
```

the factor of `stats::weibull::Weibull::scaled_to_area`
(`docs/weibull-statistics.md`, section 5). A tile is not exactly Weibull for
spacing above one cell, so for those the test checks `S_n = S_1^n` directly.
For a one-cell spacing the tile is exponential, `S_1 = exp(-N g t)` with `N`
columns and the per-cell rate `g(E)`, `beta = 1` and `eta = 1 / (n N g)`: exact.

## 3. Spacing distribution

Sample `j`, tile `k` draws its spacing from a Gaussian of mean `s` and standard
deviation `sigma`, rounded to whole cells, clamped to `1 ..= (s + 6 sigma)/a0`.
The normal variate is Box-Muller **[textbook]** from two uniforms of the stream
`stream(seed ^ mix64(u64::MAX), j, k)`; the integrator of tile `k` runs under
`stack::layer_seed(seed, k)`. The two key spaces cannot coincide (`mix64` is a
bijection and `k < 2^32`).

The Gaussian form is **`assumed`**: the issue asks for a stated form, and no
read paper fixes the roughness amplitude or its distribution. Assumptions that
come with it, all listed here and not tested against measurement:

1. Tiles draw independently: the roughness correlation length is one tile.
2. Clamping at one cell puts the tail mass below one cell on one cell; with
   `sigma <= s` it is at most 16 % at `sigma = s` and is negligible for the
   cases below.
3. Rounding to cells makes the spacing discrete, which at a cell of 1 nm is a
   coarse grid, so small spreads move probability between whole-cell classes
   rather than shifting a continuous spacing.

Given independent tiles with independent spacings, the tiles are iid and

```text
S_gap(t) = ( sum_m p_m S_m(t) )^n         [textbook]
```

with `p_m` the probability of the class `m` and `S_m` the survival of a tile of
`m` cells. The mixture of different slopes has a lower Weibull slope than any
class and a shorter characteristic life than the uniform gap, because the
rate `(E/E_ref)^4` is convex in `1/s`.

**Effect on `t_63` and slope**, 4 tiles of `4 x 4` columns, mean spacing 4 cells
(4 nm), 5 V, test law `(E / 1 GV/m)^4`, 4000 samples, maximum-likelihood fit
(`stats::weibull::fit`; `eta` is `t_63`):

| spread `sigma` (cells) | `t_63` (s) | `beta` (95 % bounds) |
|---|---|---|
| 0 (uniform) | 0.137 | 3.53 (3.45, 3.61) |
| 0.5 | 0.101 | 1.67 (1.63, 1.71) |
| 1.0 | 0.057 | 0.86 (0.84, 0.88) |

These are properties of the stub law and the assumed distribution, not of any
material; they show the direction and a size, no more.

## 4. What is checked

`crates/frenkel/tests/gap_scaling.rs`, `gap_determinism.rs`, unit tests in
`gap.rs`:

- one-cell gap, 1, 2 and 4 tiles: the fitted `eta` interval contains the exact
  `1 / (n N g)` and the `beta` interval contains 1;
- 3-cell gap, 2 and 4 tiles: `S_n` equals `S_1^n` at seven quantiles within
  `|z| < 4` standard errors, against an independent single-tile run;
- spread gap: one tile's survival equals the class mixture at seven
  quantiles within `|z| < 4`. The class weights are the run's own draw
  frequencies (a mild circularity: it tests the per-class integration and the
  field per class, not the Gaussian itself, which the unit tests check through
  the Box-Muller moments and the class map);
- `t_63` and `beta` fall with the spread (table above);
- zero spread on one tile is bit-identical to the plain integrator run;
  a vertical gap of equal facing area gives the same samples as the lateral;
- refusals: spacing below one cell or not whole, facing area below or not a
  whole number of tiles, spread above the mean, non-positive inputs;
- determinism: bit-identical on 1, 2 and 8 threads, with and without spread,
  with and without an end time, at three seeds and at the top of the sample
  index range.

## 5. Out of scope

New rate laws, a field solve of the roughness (the spacing distribution is the
model), third-conductor path growth (#355), and a correlation length longer
than a tile.

# Validation: multilevel splitting of the breakdown probability

Status: written for issue #353 (parent #342). Code:
`frenkel::percolation::splitting` (`crates/frenkel/src/percolation/splitting.rs`).
Tests: `crates/frenkel/tests/splitting.rs`, `crates/frenkel-cli/tests/examples.rs`.
Citation marks follow `CONTRIBUTING.md`. Geometry is illustrative (`a0` = 1 nm,
`Source::Assumed`); no dataset is added (`docs/data-provenance.md` unchanged).

## What is estimated

`P(N_BD <= k)`: the probability that the lattice has broken down within its
first `k` defects. The method is fixed-effort multilevel splitting (Glasserman
et al. 1999; Cérou and Guyader 2007; both **[unchecked]**, taken from their
abstracts, no code ported). Progress is the layer extent of a cluster; levels
are extent thresholds `2 .. nz`, the last level is breakdown. Details in the
module documentation.

## Agreement with brute force (8 x 8 x 4, face rule)

Brute force is `percolation::run`, 1e5 samples, seed 1000. Splitting uses 40
replicates of 400 particles per level. `k` is the brute-force 1 % and 0.1 %
quantile of the defect count. "Within" means the difference is at most 1.96
times the two standard errors combined (the test asserts it).

| target | `k` | assertion |
|---|---|---|
| 1e-2 | brute-force 1 % quantile | splitting agrees with brute force |
| 1e-3 | brute-force 0.1 % quantile | splitting agrees with brute force |
| one level (`levels = []`) | 1 % quantile | reduces to brute force and agrees |

## Reaching 1e-7: an exact reference

With the face rule the only breakdown path of `nz` cells is a straight column,
so `P(N_BD <= nz) = nx ny / C(N, nz)` exactly. For 8 x 8 x 4 this is
`64 / C(256, 4)` = 3.66e-7. Brute force would need about 1e8 samples to see
tens of events; splitting is run at `k = 4`:

| replicates x particles | estimate | 95 % interval | wall (1 thread, release) |
|---|---|---|---|
| 40 x 5 000 | 7.0e-7 | [9.3e-8, 1.3e-6] | 0.07 s |
| 40 x 20 000 | 3.2e-7 | [1.1e-7, 5.3e-7] | 0.36 s |
| 100 x 20 000 | 3.9e-7 | [2.4e-7, 5.4e-7] | 0.70 s |

The exact value lies in each interval. The test asserts it for 40 x 20 000.
The levels here are only `nz - 2 = 2` intermediate extents, and the last
conditional probability is one cell in 253, so the interval is wide: the
reachable rarity is set by the per-level conditional probabilities, not by the
number of levels (module documentation). More layers give more levels.

## CPU budget (acceptance criterion: 1e-6 under a documented budget)

Command (release build, Intel Xeon Platinum 8488C, x86_64, shared host):

```text
frenkel-cli run examples/low_tail_splitting.toml -o OUT --threads 2
```

Result: `probability` 3.2e-7, `interval_95` [1.1e-7, 5.3e-7], 40 x 20 000,
`extrapolated` false, **0.75 s wall, 1.51 s CPU, 6.5 MB** at `--threads 2`.
This is below 1e-6; the budget stated is 2 CPU seconds. The `effective_samples`
of 2.9e7 is the plain binomial sample with the same standard error, which is
what brute force would need.

## Area scaling: a fixed defect count is the wrong comparison

The criterion is that the estimate on 4x the area be consistent with
`scale_cdf_to_area` applied to the small-lattice estimate. Measured, at a fixed
density (`k` = 17 on 8 x 8 x 4, `k` = 68 on 16 x 16 x 4):

| | value |
|---|---|
| small lattice, `P(N_BD <= 17)`, brute force | 1.06e-3 |
| large lattice, `P(N_BD <= 68)`, brute force | 7.29e-3 |
| large lattice, `P(N_BD <= 68)`, splitting | 6.9e-3 [5.8e-3, 7.9e-3] |
| `scale_cdf_to_area(1.06e-3, 4)` | 4.23e-3 |

Splitting agrees with brute force on the large lattice, so the difference is
not the estimator. A fixed count is not the weakest-link ensemble: with 4x the
cells at 4x the count, the count per sub-area fluctuates, and the tail is steep
in the count. The weakest-link law holds for independent cells, i.e. at a
stated defect probability `q` (each cell defective independently, the time
domain). At the same `q`, with `P(q) = sum_k Bin(k; N, q) P_k` (brute force,
2e5 samples per lattice, 8 x 8 x 4 against 16 x 16 x 4):

| `q` | small | large | scaled small |
|---|---|---|---|
| 0.05 | 5.39e-4 | 2.38e-3 | 2.16e-3 |
| 0.06 | 1.18e-3 | 5.08e-3 | 4.70e-3 |
| 0.07 | 2.31e-3 | 9.75e-3 | 9.21e-3 |
| 0.08 | 4.18e-3 | 1.75e-2 | 1.66e-2 |

The large lattice is 6 to 9 % above the scaled value: paths that cross the
borders between the four sub-areas, which the weakest-link law does not have.
The test (`area_scaling_is_consistent_with_weakest_link`) takes `P_k` from
splitting on a grid of `k`, forms the same mixture at `q` = 0.06 on both
lattices, and asserts agreement within the combined 95 % interval plus a 25 %
relative allowance for that border effect.

## Determinism and keying

Bit-identical `probability`, interval and `effective_samples` on 1, 2 and 8
rayon threads (`bit_identical_on_1_2_and_8_threads`, and through the CLI in
`low_tail_splitting_example_matches_the_library`). Every particle is keyed on
`particle_seed(seed, root, level, child)`, never on the run seed, so no
splitting stream equals a `DefectOrder` or integrator stream of the same
seed; `no_two_particles_share_a_stream_key` checks distinctness on a grid.

## Not validated

- 1e-9 by simulation: out of scope (the analytic route covers it).
- Lattices of more than 4 layers, other neighbour rules: the estimator is
  exercised on 8 x 8 x 4 face only, and 2 x 2 x 2 and 4 x 4 x 1 for edge cases.
- The time or stress to `k` mapping: the caller's.

# M10 baseline: measured cost at the design lattice size (issue #214)

First slice of M10 (issue #214; see the `## M10` section of
`docs/roadmap.md`). Nothing in `src/` changed and nothing was optimised.
Issue #206 was merged after commit 96dd7b0 (the measured commit), and the
per-cell rows (`PerCellHazards`, `PerCellTimeChange`) were not re-taken; they
may differ. Re-measure them only if that is judged worth about 1 min per row
at 4.7e7 cells. No memory guard flag (`--threads`, `--mem-gb`) is added: runs
are single-thread with one lattice size per process, so peak memory is
measured (`VmHWM`), not projected.
All inputs are illustrative and `assumed` (`docs/data-provenance.md`, the two
`m10_*` rows). The programs are
`crates/frenkel/examples/m10_percolation_sweep.rs` and
`crates/frenkel/examples/m10_integrator_cost.rs`; neither runs under
`cargo test`.

## Machine and conditions

| | |
|---|---|
| CPU | Intel Xeon Platinum 8488C, `nproc` = 16 |
| RAM | 61 GiB |
| OS | Linux 7.0.0-1014-aws |
| `rustc` | 1.99.0 (b940084d7 2026-09-28), `--release` |
| Commit | 96dd7b0 (`main`) plus the files of this change |
| Threads | 1 per measurement (one process per lattice size) |
| Peak memory | `VmHWM` of `/proc/self/status`, in MiB (2^20 bytes) |

The host is a shared worker running other jobs, so wall clocks carry
contention noise. `uptime` load averages (1, 5, 15 min):

| Run | Before | After |
|---|---|---|
| percolation sweep | 7.88, 7.69, 5.84 | 6.48, 7.34, 5.84 |
| 2-D threshold | 8.57, 7.96, 6.17 | not taken |
| integrator, per path | 13.38, 9.24, 6.80 | 5.60, 9.58, 8.26 |
| cost against `K` | 5.44, 9.41, 8.22 | 9.53, 9.00, 8.24 |

Sample counts are small (1 to 20 per row) because one sample at 4.7e7 cells
takes 14 to 50 s. Treat each figure as an order-of-magnitude baseline with
roughly 10 to 20 % scatter, not as a precise value. Lattices are 3-D with
electrodes on the z faces, as the library builds them.

**Design lattice.** The design note's `K = (A/a0^2)(t_ox/a0)` with 1 um^2,
0.4 nm and 3 nm is 2500 x 2500 x 7.5 cells; the layer count is not an
integer, so it cannot be built. The measurements use **1000 x 1000 x 47 =
4.7e7 cells** (and 1000 x 1000 x 50 = 5e7). That is a thicker, narrower
slab than the design shape, and the shape changes the number of events to
breakdown (below). For the integrator `a0` = 0.5 nm; for the percolation
sweep `a0` = 1 nm. Neither enters the cost.

## Percolation occupation sweep

`cargo run --release --example m10_percolation_sweep -- sweep LATERAL LAYERS SAMPLES [rule]`,
`percolation::run_sample`, seed 1, one thread.

| Lattice | Cells | Rule | Samples | Mean s/sample | Min | Max | Defects at breakdown / cells | Peak MiB |
|---|---|---|---|---|---|---|---|---|
| 100 x 100 x 10 | 1.0e5 | Face | 20 | 0.0064 | 0.0054 | 0.0072 | 0.2188 | 4 |
| 316 x 316 x 10 | 9.99e5 | Face | 10 | 0.0663 | 0.0547 | 0.0780 | 0.1882 | 12 |
| 1000 x 1000 x 10 | 1.0e7 | Face | 5 | 0.9355 | 0.8229 | 1.0132 | 0.1586 | 81 |
| 1000 x 1000 x 20 | 2.0e7 | Face | 3 | 4.2136 | 3.9963 | 4.4463 | 0.2421 | 253 |
| 1000 x 1000 x 47 | 4.7e7 | Face | 3 | 13.9389 | 13.4239 | 14.8667 | 0.2786 | 483 |
| 1000 x 1000 x 50 | 5.0e7 | Face | 2 | 16.9222 | 16.2315 | 17.6128 | 0.2825 | 481 |
| 1000 x 1000 x 47 | 4.7e7 | FaceEdge | 2 | 7.5066 | 7.3482 | 7.6649 | 0.1232 | 245 |
| 1000 x 1000 x 47 | 4.7e7 | FaceEdgeCorner | 2 | 4.9895 | 4.7498 | 5.2292 | 0.0818 | 207 |

Sizes up to 5e7 were all accepted (`LatticeError::TooManyCells` starts above
`u32::MAX - 1` cells and was not reached).

## Integrator cost per sample and per event

`cargo run --release --example m10_integrator_cost -- PATH LATERAL LAYERS SAMPLES`.
Thermochemical E law, `Face` rule, seed 31, one thread. "Events" is the
defect count at breakdown (one event per defect). The integrator has no
root-solve counter, so root solves are **not reported**. The temperature
field (8 bytes per cell, 359 MiB at 4.7e7) is built by the caller and is in
the peak memory of the per-cell rows.

| PATH | Resulting `Path` | Cells | Samples | s/sample | Events/sample | s/event | Peak MiB |
|---|---|---|---|---|---|---|---|
| timechange | TimeChange | 1.0e5 | 3 | 0.0246 | 22 835 | 1.08e-6 | 5 |
| timechange | TimeChange | 9.99e5 | 3 | 0.2594 | 192 979 | 1.34e-6 | 24 |
| timechange | TimeChange | 1.0e7 | 2 | 2.934 | 1 549 889 | 1.89e-6 | 206 |
| timechange | TimeChange | 4.7e7 | 1 | 22.95 | 13 659 062 | 1.68e-6 | 1055 |
| nrm (rising field) | NextReaction | 1.0e5 | 3 | 0.0257 | 22 835 | 1.13e-6 | 5 |
| nrm | NextReaction | 9.99e5 | 3 | 0.2708 | 192 979 | 1.40e-6 | 25 |
| nrm | NextReaction | 1.0e7 | 2 | 2.998 | 1 549 889 | 1.93e-6 | 212 |
| nrm | NextReaction | 4.7e7 | 1 | 25.83 | 13 659 062 | 1.89e-6 | 1108 |
| hazards (constant field, T field) | PerCellHazards | 1.0e5 | 3 | 0.0386 | 13 606 | 2.84e-6 | 8 |
| hazards | PerCellHazards | 9.99e5 | 3 | 0.4063 | 171 266 | 2.37e-6 | 55 |
| hazards | PerCellHazards | 1.0e7 | 2 | 5.250 | 1 437 516 | 3.65e-6 | 510 |
| hazards | PerCellHazards | 4.7e7 | 1 | 49.30 | 13 653 210 | 3.61e-6 | 2489 |
| percell-tc (ramp, T field) | PerCellTimeChange | 1.0e5 | 3 | 1.302 | 13 640 | 9.55e-5 | 6 |
| percell-tc | PerCellTimeChange | 9.99e5 | 3 | 17.20 | 171 418 | 1.00e-4 | 34 |
| percell-tc | PerCellTimeChange | 1.0e7 | 2 | **not measured** | | | |
| percell-tc | PerCellTimeChange | 4.7e7 | 1 | **not measured** | | | |

"Not measured": exceeded the 100 s limit I set for the run. No value is
extrapolated into the comparison below.

### Next-reaction cost per event against `K` (vacant cells)

Same programs, one lattice size per process, 1000 x 10 layers upward in
`K`; 1e3 to 1e7 cells is four decades. `nrm` and `hazards` (constant field)
are the shared-clock and independent-hazard controls; `hazards-fb` has the
field rising with the defect count, so every event rescales every vacant
cell.

| `K` (cells) | nrm s/event | hazards s/event | hazards-fb s/event | percell-tc s/event |
|---|---|---|---|---|
| 1.0e3 | 7.18e-7 | 7.69e-7 | 1.81e-5 | 8.92e-5 |
| 1.0e4 | 7.86e-7 | 1.16e-6 | 1.81e-4 | 9.51e-5 |
| 1.0e5 | 9.21e-7 | 1.50e-6 | 1.97e-3 | 1.02e-4 |
| 1.0e6 | 1.12e-6 | 1.67e-6 | not measured (> 90 s) | 1.04e-4 |
| 1.0e7 | 1.64e-6 | 2.93e-6 | not measured (> 90 s) | not measured (> 90 s) |

Over four decades of `K`: `nrm` grows 2.3x, `hazards` 3.8x,
`percell-tc` is flat (about 90 to 104 us), and `hazards-fb` grows in
proportion to `K` (1.8e-5 to 1.97e-3 s between 1e3 and 1e5 cells, about
18 to 20 ns per vacant cell per event).

## 2-D site-percolation threshold

`cargo run --release --example m10_percolation_sweep -- threshold 2000 32 64 128 256 512 1024`.
A bench-local Newman and Ziff algorithm on the square lattice, independent of
the library (`Lattice` has no 2-D spanning case). Newman and Ziff, Phys. Rev.
Lett. 85, 4104 (2000), arXiv:cond-mat/0005264, read: the paper reports
`p_c` = 0.59274621(13). Estimator: the mean occupation fraction at which the
top and bottom first connect (open boundaries), 2000 runs per `L`. Fit:
`p(L) = p_inf + a L^(-1/nu)` with `nu` = 4/3, weighted least squares on
the per-`L` standard errors.

| L | Runs | Mean spanning fraction | Standard error |
|---|---|---|---|
| 32 | 2000 | 0.591968 | 0.000781 |
| 64 | 2000 | 0.592413 | 0.000485 |
| 128 | 2000 | 0.592998 | 0.000298 |
| 256 | 2000 | 0.592725 | 0.000182 |
| 512 | 2000 | 0.592668 | 0.000109 |
| 1024 | 2000 | 0.592760 | 0.000067 |

`p_inf` = 0.592780 +/- 0.000082 (`a` = -0.0052, chi^2 = 2.17 for 4 degrees
of freedom). Difference from 0.592746: +0.000034 = 0.42 standard errors.
**Pass** (limit 3 standard errors). Caveat: the paper says open-system
estimates typically converge faster than `L^(-1/nu)`, as `L^(-1-1/nu)`; the
fit used the exponent the issue named, and the fit quality is acceptable.

## Comparison with the design-note estimates

Design note `docs/design/m2-kinetics.md` sections 5.2 and 5.4. Measured at
4.7e7 cells, one thread, one sample.

| Estimate | Measured | Verdict |
|---|---|---|
| Per-cell hazards, about 1.1 GB (5.4) | 2489 MiB = 2.61 GB; 2130 MiB (2.23 GB) without the caller's temperature field | **differs: 2.4x higher** (2.0x without the field) |
| Per-cell time change, about 0.75 GB (5.4) | not measured at 4.7e7; 34 MiB at 1e6 cells | **not measured** |
| Storing `K` variates, about 0.4 GB (5.2) | the uniform time-change path peaks at 1055 MiB = 1.11 GB | **differs: 2.8x higher**; this is the whole process, not the variates alone |
| About 60 s per sample (5.2, 5.4) | 23.0 s (time change), 25.8 s (next reaction), 49.3 s (per-cell hazards); per-cell time change not measured | **agrees within a factor of 2.6**: 1.2x to 2.6x faster than 60 s, but see events |
| 80 to 130 us per root solve (5.4) | 95 to 104 us per event on `PerCellTimeChange` | **cannot be compared**: root solves were not counted. Per event it is in the range, which fits only if there is about one solve per event |
| About 5e5 events before breakdown, from a critical fraction of 1e-2 (5.2) | 1.37e7 events at 4.7e7 cells (fraction 0.29); 0.08 to 0.28 across the sweeps | **differs: 27x more events**, 8 to 28x across rules and shapes |
| About 1e7 operations per sample (5.2) | 1.37e7 events at 1.7 us each | per-event cost agrees in magnitude only because the event count is 27x higher; the 1e7 total is **not** the measured work |

The critical fraction of 1e-2 was an explicit assumption in the note ("M1
supplies the real N_BD/K"). M1 on this lattice shape gives 0.16 to 0.28 for
the `Face` rule, so the 60 s figure was met by a per-event cost lower than
the note assumed, not by the event count it assumed.

## Bottlenecks, with evidence

No profiler was used. Each item names the measurement behind it.

1. **Per-cell hazards under a state-dependent stress is O(K) per event.**
   `hazards-fb`: 1.8e-5, 1.8e-4, 2.0e-3 s/event at 1e3, 1e4, 1e5 cells,
   proportional to `K`; the 1e6 and 1e7 cells runs exceed 90 s. At 20 ns per
   cell per event, 4.7e7 cells and 1.4e7 events would be about 1e7 s; that is
   arithmetic from the scaling, not a measurement. This path cannot run the
   design size. The event-selection decision and the factorisation trace are
   in `docs/design/m10-events.md` (#238): the case measured here does not
   factorise, so nothing was changed and nothing was re-measured.
2. **The per-cell time change costs about 100 us per event and does not
   scale with lattice size per event.** `percell-tc`: 9.5e-5 s/event at 1e5
   cells against 1.1e-6 for the shared clock (about 60x to 90x). 17 s per
   sample at 1e6 cells; 1e7 cells exceeds 100 s. Root-solve counts are not
   exposed, so the share of time in solves is inferred, not measured.
3. **Memory is 2 to 3x the note's estimates** (2489 MiB per-cell hazards,
   1055 MiB time change at 4.7e7 cells). Which arrays dominate was not
   measured; the 1e7 to 4.7e7 ratio (206 to 1055 MiB, 5.1x for 4.7x the
   cells) is linear in `K`.
4. **Percolation per-defect cost grows with size**: 0.29 us per defect at
   1e5 cells, 0.59 us at 1e7, 1.06 us at 4.7e7 (from the sweep table). The
   steps are consistent with cache misses in random access over a few
   hundred MiB, but the split between the defect order, union-find and the
   rest was not separated; that is a hypothesis.
5. **Next-reaction on the shared clock is not a bottleneck**: 0.7 to 1.9 us
   per event over four decades of `K`.

## Reproducing

```text
cargo build --release --examples -j2
for s in "100 10 20" "316 10 10" "1000 10 5" "1000 20 3" "1000 47 3"; do
  target/release/examples/m10_percolation_sweep sweep $s; done
target/release/examples/m10_percolation_sweep threshold 2000 32 64 128 256 512 1024
target/release/examples/m10_integrator_cost timechange 1000 47 1   # likewise nrm, hazards
```

`timeout 100` was used on the per-cell runs; a run that hit it is marked not
measured above.

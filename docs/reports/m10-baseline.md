# M10 baseline: measured cost at the design lattice size (issue #214)

First slice of M10 (issue #214; see the `## M10` section of
`docs/roadmap.md`). Nothing in `src/` changed and nothing was optimised
there. Issue #239 added the memory accounting below and one bit-identical
memory reduction in `per_cell_hazards`; the peak-memory columns of the
integrator table are the figures from #214 (commit 96dd7b0), before that
reduction.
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

## Percolation cost per defect, by part (issue #260)

Clause (a) of M10 wants a log-log slope of 1.00 +/- 0.05 from 1e5 to 5e7
cells. Against defects the sweep above has slope 1.22. This section splits
that growth. Nothing in `src/` changed.

`cargo run --release --example m10_percolation_sweep -- breakdown LATERAL LAYERS SAMPLES`
(one process per size, `RAYON_NUM_THREADS=1`, `Face` rule, seed 1). For each
sample it takes the defect count `k` of `run_sample`, draws the first `k`
cells of `DefectOrder` alone (stored in a `Vec`), then replays that same
order through the library `Detector::add` and through bench-local copies of
the detector in four forms. Every column is microseconds per defect, summed
over the samples. The parts are separated by subtraction, so each has the
noise of two timings.

| Column | What is timed |
|---|---|
| total | `run_sample` (order, detector, breakdown path) |
| order | `DefectOrder::next`, `k` draws |
| add | the library's `Detector::add`, `k` calls |
| nbrs | neighbour enumeration and electrode tests only, nothing stored |
| hash look | hash node map (the library's `CellMap`): insert and neighbour lookups, no union-find |
| hash full | the same with union-find and the spanning test |
| dense look | node map as a `Vec<u32>` of one entry per cell: insert and lookups, no union-find |
| dense full | the same with union-find and the spanning test |

Host: the machine above (Xeon Platinum 8488C), commit 89d778b, `rustc`
1.99.0 `--release`, load average 6 to 7 (1 min) during the runs, a shared
worker. Samples: 10, 5, 3, 2; at 4.7e7 cells two samples is 53 M defects,
but whole-run scatter is of order 10 to 20 %, as in the sweep table.

| Cells | Samples | Defects (total) | total | order | add | nbrs | hash look | hash full | dense look | dense full | Peak MiB |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.0e5 | 10 | 215 573 | 0.2624 | 0.1406 | 0.1033 | 0.0366 | 0.0884 | 0.1032 | 0.0435 | 0.0546 | 4 |
| 9.99e5 | 5 | 902 592 | 0.3001 | 0.1470 | 0.1183 | 0.0346 | 0.1007 | 0.1139 | 0.0722 | 0.0903 | 15 |
| 1.0e7 | 3 | 4 731 980 | 0.4385 | 0.1800 | 0.2004 | 0.0350 | 0.1400 | 0.1771 | 0.1266 | 0.1750 | 130 |
| 4.7e7 | 2 | 26 603 933 | 0.8541 | 0.2672 | 0.5138 | 0.0338 | 0.2727 | 0.5869 | 0.3360 | 0.4659 | 689 |

The peak is that of the process, which holds the order and the replay
detectors; it is not the memory of `run_sample` alone (481 MiB at 4.7e7
cells, above).

Slope against defects, 1e5 to 4.7e7 cells (`1 + ln(cost ratio) / ln(defect
ratio)`. The defect ratio is the defects per sample at each end: 215 573 / 10
= 21 557 at 1e5 cells and 26 603 933 / 2 = 13.30 M at 4.7e7 cells, so the
defect count rises 617x (ln 617 = 6.425). The cost per defect rises by the
ratio in the second column):

| Part | Cost ratio | Slope against defects |
|---|---|---|
| total (`run_sample`) | 3.25 | **1.184** |
| defect order | 1.90 | 1.10 |
| library `add` | 4.97 | 1.25 |
| neighbour enumeration | 0.92 | 0.99 |
| hash node map, lookups (`hash look`) | 3.08 | 1.175 |
| union-find, hash form (`hash full - hash look`) | 21 | 1.47 |
| dense node map, lookups (`dense look`) | 7.72 | 1.32 |
| union-find, dense form (`dense full - dense look`) | 11.7 | 1.38 |

The slope of 1.184 here, against 1.22 in the sweep table, is from the
1e5 and 4.7e7 rows (the sweep's 1.22 uses its 5e7 row and its own defect
counts, 0.2188 x 1e5 and 0.2825 x 5e7 cells, a ratio of 646) with other
samples. The totals of this run are lower than the sweep's: 0.262 us per
defect at 1e5 against 0.29, and 0.854 us at 4.7e7 against 1.065 us for the
sweep's 4.7e7 row (13.9389 s / 13.09 M defects) and 1.20 us for its 5e7 row,
29 % below. Both runs are on a shared worker at load 6 to 7 with 2 to 3
samples at the large sizes and whole-run scatter of 10 to 20 %, so a 20 to
30 % difference at one end is larger than the scatter alone makes likely and
is **not explained here**; it moves the slope by 0.04. The slope against
defects is therefore 1.18 to 1.22 by these two measurements, and every
conclusion below holds across that range.

Share of `total` at 4.7e7 cells: the defect order 31 %, `add` 60 %, the rest
(breakdown path, loop) 9 %. Within `add` at 4.7e7: neighbour enumeration
0.034 us, node-map lookups 0.24 us (hash look minus nbrs), union-find 0.31 us.
At 1e5 cells the same parts are 0.037, 0.052 and 0.015 us. So the growth of
0.59 us per defect between 1e5 and 4.7e7 cells is about 0.13 us in the order, 0.19
us in the node map and 0.30 us in the union-find; the arithmetic that is
not enumeration does not change with size.

### The cache-miss hypothesis

Counters: **not available**. `perf stat` is refused on this host
(`perf_event_paranoid` = 4, no `CAP_PERFMON`), and the host settings are not
to be changed from a sweep. The evidence below is timing only.

Experiment: replace the node map by a dense array of `u32`, one per cell
(188 MiB at 4.7e7 cells), with no hashing and no probing.

| Cells | hash look | dense look | hash full | dense full | Dense saves (full) |
|---|---|---|---|---|---|
| 1.0e5 | 0.0884 | 0.0435 | 0.1032 | 0.0546 | 0.049 us (47 %) |
| 1.0e7 | 0.1400 | 0.1266 | 0.1771 | 0.1750 | 0.002 us (1 %) |
| 4.7e7 | 0.2727 | 0.3360 | 0.5869 | 0.4659 | 0.121 us (21 %) |

Result: **the hypothesis is supported, and the dense array is not the
remedy.** The dense lookup does no hashing and its cost still rises 7.7x
(0.0435 to 0.336 us) while the operation count does not change, so random
access over a few hundred MiB is what grows, not hashing. At 4.7e7 cells the
dense form is no faster than the hash map for lookups alone (0.336 against
0.273 us; not explained here) and saves 21 % overall only because it makes the union-find
`find`s cheaper, whose arrays are the same `Vec`s. It saves most where it
matters least: replacing the node map by a dense array and keeping everything
else the same projects a total of 0.214 us at 1e5 and 0.733 us at 4.7e7
cells, slope **1.192**, which is no better than the current 1.184. It also
costs 188 MiB at 4.7e7 cells where the map costs 144 MiB, and 4 B per cell
at every size where the map costs 0 B per cell at small ones.
**Not kept; no change to `src/`.**

A locality-preserving internal order (Morton or blocked) was **not tried**.
The defects arrive in a uniformly random order by construction, so the cell
a defect touches is random whatever the numbering; a relabelling can only
help the neighbour lookups after the first, not the first touch of each
defect, and the dense run above already shows that touch is the cost. A
relabelling would also have to be applied to `DefectOrder` and to the maps
of `run_sample` while keeping the results bit-identical. This is a reasoned
exclusion, not a measurement.

### Conclusion on clause (a)

Near-linear scaling is **not reachable by a bit-identical change to the
detector**. Every part that touches a random cell (the defect order, the
node lookups, the `parent` and `size` arrays of the union-find) grows with
the working set, and together they are 0.6 us per defect between 1e5 and
4.7e7 cells while the operation count is flat. The working set at 4.7e7
cells (481 MiB) is 4.6 times the 105 MiB L3 of this host (shared with other jobs), and each defect makes
about seven random touches (one order draw, one node insert, six neighbour
lookups, and the `find`s). That is the memory hierarchy, a structural cost
of random-order percolation on a lattice that does not fit in cache. The
inverse-Ackermann factor of the union-find is not separated by these
timings; its operation count was not measured.

Proposed restatement of clause (a): *a full occupation sweep costs no more
than 1.3 us per defect from 1e5 to 5e7 cells on the stated host (log-log
slope against defects at most 1.25, measured 1.18 to 1.22), and its peak
memory stays within the budget the design note states.* The text of the
clause in `docs/roadmap.md` is **not** changed here; the number of the
restatement is for a person to accept.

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

| `K` (cells) | nrm s/event | hazards s/event | hazards-fb s/event | percell-tc s/event | hazards-fb-binned s/event (#243, other host) |
|---|---|---|---|---|---|
| 1.0e3 | 7.18e-7 | 7.69e-7 | 1.81e-5 | 8.92e-5 | 3.61e-7 to 4.05e-7 |
| 1.0e4 | 7.86e-7 | 1.16e-6 | 1.81e-4 | 9.51e-5 | 3.69e-7 to 4.04e-7 |
| 1.0e5 | 9.21e-7 | 1.50e-6 | 1.97e-3 | 1.02e-4 | 3.77e-7 to 4.17e-7 |
| 1.0e6 | 1.12e-6 | 1.67e-6 | not measured (> 90 s) | 1.04e-4 | 4.18e-7 to 4.52e-7 |
| 1.0e7 | 1.64e-6 | 2.93e-6 | not measured (> 90 s) | not measured (> 90 s) | 7.24e-7 to 7.39e-7 |

The last column was measured on another host (section "Binned selection
(issue #243)" below, with a same-host `hazards-fb` and `nrm` for
comparison), so compare it across rows, not with the other columns.

Over four decades of `K`: `nrm` grows 2.3x, `hazards` 3.8x,
`percell-tc` is flat (about 90 to 104 us), and `hazards-fb` grows in
proportion to `K` (1.8e-5 to 1.97e-3 s between 1e3 and 1e5 cells, about
18 to 20 ns per vacant cell per event).

## Binned selection (issue #243)

`Problem::with_binned_selection` opts case (b) of
`docs/design/m10-events.md` (the `hazards-fb` problem) in to
`Path::BinnedHazards`, composition-rejection over the 16 static
temperature bins of the note's section 5. The `hazards-fb-binned` `PATH`
of `m10_integrator_cost` is `hazards-fb` with that opt-in; the example now
also prints proposals per event (`run_sample_with_proposals`, accepted and
rejected, `BinnedHazards` only).

### Machine and conditions

| | |
|---|---|
| CPU | Apple M3 Ultra, `hw.ncpu` = 28 |
| RAM | 96 GiB |
| OS | macOS 27.0.1 |
| `rustc` | 1.99.0 (b940084d7 2026-09-28), `--release` |
| Commit | df3987f (`main`) plus the files of #243 |
| Threads | 1 (`RAYON_NUM_THREADS=1`; `run_sample` is sequential), one process per lattice size |
| Peak memory | `maximum resident set size` of `/usr/bin/time -l`, in MiB (2^20 bytes); the example's `VmHWM` column is Linux only and printed `n/a` |

Shared workstation; `uptime` load averages (1, 5, 15 min) were 12.21,
11.91, 11.91 before the first pass and 9.62, 10.81, 11.44 after the last.
The binned rows were taken three times (the first pass with the memory
column, then two repeats); the range of the three is given. `hazards-fb`
rows are one pass; `timeout 90` on `hazards-fb`.

### Cost per event, `L x L x 10` cells

Thermochemical E law, `Face` rule, seed 31, the rising field and the
hot-spot temperature field of `hazards-fb`.

| Cells | Path | Samples | Events/sample | s/event | Proposals/event | Peak MiB |
|---|---|---|---|---|---|---|
| 1.0e3 | `hazards-fb` | 50 | 283.1 | 1.155e-5 | | 3 |
| 1.0e4 | `hazards-fb` | 10 | 1 826.4 | 1.129e-4 | | 4 |
| 1.0e5 | `hazards-fb` | 1 | 11 934 | 1.21e-3 to 1.23e-3 (two runs) | | 14 |
| 9.99e5 | `hazards-fb` | 1 | **timeout** (> 90 s) | | | |
| 1.0e3 | `hazards-fb-binned` | 200 | 286.9 | 3.61e-7 to 4.05e-7 | 1.151 | 3 |
| 1.0e4 | `hazards-fb-binned` | 50 | 1 745.1 | 3.69e-7 to 4.04e-7 | 1.365 | 3 |
| 1.0e5 | `hazards-fb-binned` | 10 | 17 700.3 | 3.77e-7 to 4.17e-7 | 1.466 | 5 |
| 9.99e5 | `hazards-fb-binned` | 3 | 143 916.7 | 4.18e-7 to 4.52e-7 | 1.492 | 24 |
| 1.0e7 | `hazards-fb-binned` | 2 | 1 424 186.5 | 7.24e-7 to 7.39e-7 (two runs) | 1.496 | 233 to 244 |
| 1.0e3 | `nrm` (control) | 200 | 333.2 | 5.61e-7 | | |
| 1.0e4 | `nrm` | 50 | 2 686.5 | 7.25e-7 | | |
| 1.0e5 | `nrm` | 10 | 20 998.0 | 9.20e-7 | | |
| 9.99e5 | `nrm` | 3 | 192 978.7 | 9.83e-7 | | |
| 1.0e7 | `nrm` | 2 | 1 549 888.5 | 1.22e-6 | | |

The two paths sample the same distribution with different draws, so the
event counts of a few samples differ (exactness is tested, not measured
here: `crates/frenkel/tests/integrator_binned.rs`). 1e7 cells is outside
the range #243 asked for (1e3 to 1e6) and is given for the trend.

### Comparison

- **Against `hazards-fb`:** 29x to 32x cheaper per event at 1e3 cells,
  about 300x at 1e4 and about 3 000x at 1e5; at 1e6 cells `hazards-fb` did
  not finish one sample in 90 s, and the binned path takes 0.06 s per
  sample.
- **Proposals per event:** 1.15 to 1.50, rising with `K` towards the
  derived bound of about 1.5 (`1 / min_b a_min,b`, note section 5.3: 0.664
  to 0.670 on these lattices), flat at 1.49 to 1.50 from 1e6 cells. Far
  below the stop criterion of about 3.
- **Against `log K` (M10 "Done when" (c)):** from 1e3 to 1e6 cells `ln K`
  doubles and the cost per event grows 1.12x to 1.18x (pass by pass); to
  1e7 cells `ln K` grows 2.33x and the cost 1.8x to 2.0x. Within `log K` over the
  measured range.
- **Against the 20 % clause** (a constant-cost method within 20 % of its
  cost at 1e3 channels): **holds to 1e6 cells** (1.12x to 1.18x, a thin
  margin) and **fails at 1e7** (1.8x to 2.0x).
- **Which term grows.** The operation count is flat: proposals per event
  are 1.49 at 1e6 and 1.50 at 1e7, the bound evaluations are at most 2 per
  occupied bin per event (7 of 16 bins occupied, note section 5.3), and
  nothing else in the loop depends on `K`. Up to 1e6 cells part of the
  12 % to 18 % is the proposal count itself (1.15 to 1.49 proposals, +30 %),
  so the cost per proposal falls slightly. From 1e6 to 1e7 cells the
  proposal count does not move and the cost rises by about 0.3 us per event,
  so that growth is memory latency, not operations. The same-host `nrm`
  control, which shares the detector but reads no `T_i` and no bin list,
  rises by 0.24 us per event over the same step (9.8e-7 to 1.22e-6 s).
  That points to the detector (bottleneck 4 below) for most of the step
  and the random reads of `T_i` (8 B/cell) and of the bin lists
  (4 B/cell) for the rest, under 0.1 us. This split is an inference from
  the control, not a profile.
- **Memory:** 24 MiB at 1e6 cells and 233 to 244 MiB at 1e7, against 429
  MiB for `PerCellHazards` at 1e7 after #239 (other host). The binned path
  holds one `u32` per dielectric cell in the bins plus the caller's
  temperature field and the detector, and no per-cell variate, rate or
  heap (note section 5.4).
- **Against the shared clock:** on this host the binned path is cheaper
  per event than `nrm` at every size (3.6e-7 against 5.6e-7 at 1e3; 7.3e-7
  against 1.22e-6 at 1e7). `nrm` sorts all `K` variates per sample; the
  binned path does no sort.

The method stays opt-in. Making it the default for case (b) changes the
bits of every existing result on that path and needs its own written
decision (note section 7).

### Percolation slope: the sparse prefetch landed in the library (issue #334)

Issue #334 ports the #317 `sparse low pfn4` variant into `src/`
(`frenkel::percolation`, "Detector paths") through the pinned `branches`
dependency (safe prefetch, `#![forbid(unsafe_code)]` kept), selected by cell
count. Only the detector half is landed: the swap-table defect order of the
second pass is **not** (see the question at the end). `m10_percolation_sweep
-- landed LATERAL LAYERS SAMPLES` times the two paths that `run_sample`
chooses between, each as a whole sample (order, detector, breakdown path),
alternating which runs first, and asserts that their results are identical.

**Host.** Intel Xeon (x86_64, 16 vCPUs), Linux, a shared worker: the 1, 5 and
15 min load averages were 7.0 / 6.7 / 7.2 at the start of pass 1 and 6.7 /
6.9 / 7.2 at the start of pass 2 for the first batch, and 11.0 / 8.5 / 7.8
and 12.1 / 8.9 / 7.9 for the second. Not the M3 Ultra of the second pass
above, so absolute times and the crossover are for this host. `rustc 1.99.0`,
release build, `RAYON_NUM_THREADS=1`, `nice`, `Face` rule, seed 1, one
process per size, two passes back to back. Wall clock, no hardware counters.
Frenkel base `735c852` plus this change. Cells are `pass 1 / pass 2`, whole
samples, in microseconds per defect.

| Lattice | Cells | Samples | Defects | Library | Prefetch | Prefetch / Library |
|---|---|---|---|---|---|---|
| 100 x 100 x 10 | 1.00e5 | 10 | 215 573 | 0.3465 / 0.2988 | 0.4395 / 0.3546 | 1.268 / 1.187 |
| 316 x 316 x 10 | 9.99e5 | 5 | 902 592 | 0.4102 / 0.3501 | 0.4493 / 0.3835 | 1.095 / 1.095 |
| 400 x 400 x 10 | 1.60e6 | 8 | 2 204 930 | 0.3711 / 0.4085 | 0.4123 / 0.4451 | 1.111 / 1.090 |
| 560 x 560 x 10 | 3.14e6 | 6 | 3 089 434 | 0.5375 / 0.4639 | 0.4496 / 0.4498 | 0.837 / 0.970 |
| 750 x 750 x 10 | 5.63e6 | 4 | 3 793 057 | 0.5315 / 0.5837 | 0.4815 / 0.5580 | 0.906 / 0.956 |
| 866 x 866 x 10 | 7.50e6 | 4 | 4 857 168 | 0.5655 / 0.5986 | 0.5158 / 0.5419 | 0.912 / 0.905 |
| 1000 x 1000 x 10 | 1.00e7 | 3 | 4 731 980 | 0.6073 / 0.5901 | 0.5483 / 0.5066 | 0.903 / 0.859 |
| 1000 x 1000 x 20 | 2.00e7 | 3 | 14 528 026 | 1.0179 / 0.8946 | 0.7591 / 0.6993 | 0.746 / 0.782 |
| 1000 x 1000 x 30 | 3.00e7 | 2 | 16 001 001 | 1.0279 / 1.0333 | 0.7391 / 0.6966 | 0.719 / 0.674 |
| 1000 x 1000 x 47 | 4.70e7 | 2 | 26 603 933 | 1.0997 / 1.0494 | 0.7658 / 0.7574 | 0.696 / 0.722 |

(The defect totals at 1e5, 1e6, 1e7 and 4.7e7 cells equal those of the
sections above.)

**Crossover.** The prefetch path is 9 to 27 % slower up to 1.6e6 cells, ahead
at 3.1e6 cells in both passes (0.837 and 0.970, the second inside the noise),
and 4 to 16 % faster from 5.6e6 cells up. `PREFETCH_MIN_CELLS` is
**4 000 000**: above the last size where it lost, inside the range where the
first pass already won. Below it `run_sample` runs exactly the code it ran
before, so no size is slower than the current library. This is one
loaded host with two passes (pass-to-pass scatter at 1e5 cells is 16 %); the
constant is a measured default, deterministic in the lattice, and a different
cache hierarchy (the M3 Ultra measured a crossover between 1e7 and 4.7e7
cells for the bench variant, without the order and path in the sum) may want
another value. It is not a tested threshold.

**Slope, 1e5 to 4.7e7 cells** (`1 + ln(cost ratio) / ln 617.05`, whole
samples):

| Quantity | Pass 1 | Pass 2 |
|---|---|---|
| library path at every size | 1.180 | 1.196 |
| landed (library below 4e6 cells, prefetch above) | **1.123** | **1.145** |
| prefetch path at every size (not landed) | 1.086 | 1.118 |

The landed slope is outside 1.00 +/- 0.05, **so roadmap clause (a) stays
open**, and its text is not edited. It is not comparable with the 1.08 of the
second pass above: that figure was the cheapest pair on a different host, a
replay without the breakdown path, and it needed the prefetched swap-table
order, which is not landed.

**Codegen.** `objdump -d` of the release example on x86_64 shows `prefetcht0`
(16 in the binary; three inside `run_sample_on`, the defect's bucket and its
neighbours' buckets in the look-ahead). No aarch64 host was available in this
session, so `prfm pldl1keep` is **not** verified here: on aarch64 the
expected instruction is that of `branches` 0.5.1's `asm!` path (read in the
dependency review in `CONTRIBUTING.md`), but a no-op fallback would silently
remove the speedup, so check it on an aarch64 host:
`objdump -d target/release/examples/m10_percolation_sweep | grep -c prfm`.

**Question for the operator.** The 1.08 of the second pass also needed the
open-addressing swap-table defect order (`2k` slots up front, 256 MiB at 4.7e7
cells; a growable table was not measured). It is not landed. Land it as well
(the memory trade), or stop at the detector slope above?

## Reproducing (#243)

```text
CARGO_TARGET_DIR=... cargo build --release -p frenkel --example m10_integrator_cost
B=$CARGO_TARGET_DIR/release/examples/m10_integrator_cost
export RAYON_NUM_THREADS=1
for spec in "10 200" "32 50" "100 10" "316 3" "1000 2"; do set -- $spec
  /usr/bin/time -l $B hazards-fb-binned $1 10 $2; done
for spec in "10 50" "32 10" "100 1" "316 1"; do set -- $spec
  /usr/bin/time -l timeout 90 $B hazards-fb $1 10 $2; done
for spec in "10 200" "32 50" "100 10" "316 3" "1000 2"; do set -- $spec
  $B nrm $1 10 $2; done
```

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
| 32 | 2000 | 0.592332 | 0.000810 |
| 64 | 2000 | 0.591974 | 0.000499 |
| 128 | 2000 | 0.592612 | 0.000303 |
| 256 | 2000 | 0.592830 | 0.000177 |
| 512 | 2000 | 0.592736 | 0.000109 |
| 1024 | 2000 | 0.592735 | 0.000065 |

`p_inf` = 0.592798 +/- 0.000081 (`a` = -0.0080, chi^2 = 1.80 for 4 degrees
of freedom). Difference from 0.592746: +0.000052 = 0.64 standard errors.
**Pass** (limit 3 standard errors). The random numbers are `frenkel::rng`
streams, one per run. Caveat: the paper says open-system
estimates typically converge faster than `L^(-1/nu)`, as `L^(-1-1/nu)`; the
fit used the exponent the issue named, and the fit quality is acceptable.

## Memory accounting (issue #239)

`cargo run --release --example m10_memory_accounting -- PATH LATERAL LAYERS`,
one sample, seed 31, one thread, one process per size, on commit 859392a
(`main`; the library is unchanged by it) on the same host as above. A
counting global allocator (bench-local, in the example; the library's public
API is untouched) keeps the live bytes *requested* and a table of the live
blocks of 1 MiB or more, copied at the highest total reached. The blocks
below are those large blocks, live together at the peak. They are capacity
(what the allocator was asked for), not the pages touched, so they are
compared with `VmHWM` rather than equated to it. Names are matched from
the source by size and count; the line numbers are at 859392a.

### Bytes per cell by array, 4.7e7 cells (1000 x 1000 x 47)

Size is `capacity * size_of::<T>()`. A `Vec` grown by pushes has power-of-two
capacity (the 2^24-element `Vec<u32>` below holds 13.7e6 defects); a
`HashMap<u32, u32>` (hashbrown) costs 9 bytes per bucket (8 payload plus one
control byte), power-of-two buckets, 7/8 maximum load.

| Array (source) | Type, count | MiB | B/cell | In |
|---|---|---|---|---|
| sorted variates `order` (`integrator.rs:1618`, `sorted_variates`) | `Vec<(f64, u32)>`, K (16 bytes: 12 plus 4 padding) | 717.2 | 16.000 | `TimeChange`, `NextReaction` |
| detector node map `node` (`percolation.rs:220`) | `HashMap<u32, u32>`, 2^24 buckets | 144.0 | 3.213 | all four |
| detector `parent`, `size`, `cells` (`percolation.rs:221-224`) | 3 x `Vec<u32>`, 2^24 elements | 3 x 64.0 | 3 x 1.428 | all four |
| next-reaction defect list `cells` (`integrator.rs:1824`) | `Vec<u32>`, 2^24 elements | 64.0 | 1.428 | `NextReaction` |
| caller's temperature field | `Vec<f64>`, K | 358.6 | 8.000 | `PerCellHazards`, caller-owned |
| copy of the field `temps` (`integrator.rs:2025`) | `Vec<f64>`, K | 358.6 | 8.000 | `PerCellHazards`, before #239 |
| unconsumed hazards `left` (`integrator.rs:2031`) | `Vec<f64>`, K | 358.6 | 8.000 | `PerCellHazards` |
| rates `rates` (`integrator.rs:2032`) | `Vec<f64>`, K | 358.6 | 8.000 | `PerCellHazards` |
| firing queue `firing`, then the heap built from it (`integrator.rs:2059`, `2076`) | `Vec<Reverse<Firing>>`, 2^26 elements of 16 bytes | 1024.0 | 22.846 | `PerCellHazards` |
| defect list `defects` (`integrator.rs:2034`) | `Vec<u32>`; pushed only if `tracked` | not live here | | `PerCellHazards` with a state-dependent stress or feedback |
| defect order swaps `swaps` (`percolation.rs:139`) | `HashMap<u32, u32>`, 2^24 buckets | 144.0 | 3.213 | `percolation::run_sample` only |

Sums at the peak, in MiB (4.7e7 cells, one sample):

| Case | Large blocks live (capacity) | `VmHWM` | Capacity minus `VmHWM` | Explanation of the difference |
|---|---|---|---|---|
| `TimeChange` | 1053.2 (717.2 + 144.0 + 3 x 64.0) | 1056 | -3 | 3 MiB: executable, stacks, small blocks. None unexplained beyond that |
| `NextReaction` | 1117.2 (the same plus one 64.0) | 1107 | +10 | the last 2^24-element `Vec<u32>`s are 13.7e6 / 16.8e6 full: 12 MiB of untouched tail each is not resident |
| `PerCellHazards` (as measured at #214) | 2794.3, of which 358.6 the caller's | 2490 | +304 | the firing queue holds 4.7e7 x 16 = 717 MiB of 1024 MiB capacity; 307 MiB untouched |
| `PerCellHazards` after #239 | 2435.7, of which 358.6 the caller's | 2132 | +304 | same |
| `percolation::run_sample` alone | 552.0 (144.0 + 144.0 + 72.0 + 3 x 64.0) | 481 | +71 | the 72.0 is the previous table of a map being rehashed; tails of the `Vec`s |

The 4.7e7 `percolation::run_sample` figure of 481 MiB agrees with the
sweep table (483 MiB). The two 144 MiB maps are the detector's `node` and
`DefectOrder::swaps`; they have the same size, so the split is read from the
source, not measured. `PerCellHazards` with a state-dependent stress
(`hazards-fb`) adds the 2^24-element `defects` list (64 MiB, estimate); it
could not be run (over 90 s at 3e6 cells, as in the table above).
`PerCellTimeChange` was measured at 1e6 cells only (30.9 MiB of large
blocks, 32 MiB `VmHWM`): the per-bin `Vec<(f64, u32)>` of `Bin::cells`
(`integrator.rs:2367-2379`) has 16.8 B/cell of capacity at 2^20 elements,
the caller's field 8 B/cell, the detector as above; 4.7e7 cells exceed the
100 s limit, so no value is given.

At 1e7 cells (1000 x 1000 x 10) the same arrays scale linearly (capacity in
MiB): `TimeChange` 194.6 (`VmHWM` 200), `NextReaction` 202.6 (208),
`PerCellHazards` 603.2 (505; before #239; 429 after), `percolation` 60.0 (67).
The per-cell parts are the same bytes per cell; the detector's maps and
`Vec`s step by powers of two, so they are 1.89 and 0.84 B/cell at that
size against 3.21 and 1.43 at 4.7e7.

### Proposed reductions (estimates, not implemented)

Savings are at 4.7e7 cells. "Resident" is what `VmHWM` would fall by;
"capacity" is what the allocator is asked for.

| Proposal | Estimated saving | Why it is not done here |
|---|---|---|
| Store the sorted variates as two arrays (`f64`, `u32`): 12 instead of 16 B/cell | 4 B/cell = 179 MiB resident, `TimeChange`, `NextReaction` | changes the data structure of the order |
| Next-reaction path reads the detector's defect list (`Detector::defects`) instead of keeping its own `cells` | 1.4 B/cell = 64 MiB capacity, about 52 MiB resident | the two lists are equal by construction, but the change touches the stress interface |
| Reserve the firing queue to the vacant-cell count instead of growing by doubling | 322 MiB capacity (1024 to 717), about 0 resident | untouched capacity is not resident; of no use for `VmHWM` |
| Union-find `size` as a narrower type | at most 3 B/cell of the 4: 3 x 13.7e6 = about 39 MiB resident | a component can reach K cells, so a narrower type needs a bound or a wider fallback |
| Drop `left`/`rates` for cells that never fire (conductors) | depends on the field map | not a property of this lattice |

The largest items are the sorted variates (`order`, 717 MiB) and, on
`PerCellHazards`, the four K-long `f64` arrays (4 x 359 MiB) plus the
firing queue. The design note's 0.4 GB in section 5.2 (K variates of 8 bytes
= 359 MiB) therefore left out the cell index (a factor 2 with padding) and
the detector (336 MiB).

### Reduction implemented: borrow the temperature field (`integrator.rs:2025`)

`per_cell_hazards` copied the caller's temperature field up front
(`temperatures.map(<[f64]>::to_vec)`) because a Joule heat solve writes it.
It now holds a `Cow`: borrowed, and copied (`to_mut`) at the first heat
solve. Without feedback no copy is made. Nothing is computed differently.

| | Before | After | Change |
|---|---|---|---|
| `PerCellHazards`, 4.7e7 cells, large blocks | 2794.3 MiB | 2435.7 MiB | -358.6 MiB (8 B/cell) |
| `PerCellHazards`, 4.7e7 cells, `VmHWM` | 2490 MiB | 2132 MiB | -358 MiB |
| `PerCellHazards`, 1e7 cells, `VmHWM` | 505 MiB | 429 MiB | -76 MiB |

Bit-identical, shown by comparing the bit patterns of `t_BD` and `Q_BD` of
sample 0, seed 31, before and after (the example prints them):

| Cells | Before `t_BD`, `Q_BD` | After | Equal |
|---|---|---|---|
| 1.0e7 | `0x3ff921a8b1a022d0`, `0x3ff921a8b1a022d0` | the same | yes |
| 4.7e7 | `0x400b718e17a26767`, `0x400b718e17a26767` | the same | yes |

(`Q_BD` equals `t_BD` because the constant current density is 1 A/m^2.)
The existing tests pass unchanged: `integrator` (lib, 13), `integrator_determinism`,
`integrator_thermal`, `integrator_thermal_determinism` and
`integrator_thermal_feedback` (the last exercises the copy-on-write path). The
temperature-field row in the peak-memory column of the integrator table
above was taken before this change.

## Comparison with the design-note estimates

Design note `docs/design/m2-kinetics.md` sections 5.2 and 5.4. Measured at
4.7e7 cells, one thread, one sample.

| Estimate | Measured | Verdict |
|---|---|---|
| Per-cell hazards, about 1.1 GB (5.4) | 2489 MiB = 2.61 GB; 2130 MiB (2.23 GB) without the caller's temperature field. After #239: 2132 MiB = 2.24 GB with the field, 1773 MiB (1.86 GB) without it | **differs: 2.4x higher at #214; 2.0x after #239** (1.7x without the field). Accounted for: four K-long `f64` arrays (1.5 GB, one of them the caller's), the firing queue (717 MiB used of 1024 MiB), the detector (336 MiB) |
| Per-cell time change, about 0.75 GB (5.4) | not measured at 4.7e7; 34 MiB at 1e6 cells (30.9 MiB of large blocks: 16.8 B per cell in the bins, 8 for the caller's field, the detector) | **not measured** |
| Storing `K` variates, about 0.4 GB (5.2) | the uniform time-change path peaks at 1055 MiB = 1.11 GB; the sorted variates alone are 717 MiB = 0.75 GB (16 B per cell) | **differs: 1.9x higher for the variates alone** (0.75 against 0.4 GB), 2.8x for the process; the rest is the detector (336 MiB) |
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
   factorise, and the note picks composition-rejection over static
   temperature bins. **#243 built it as an opt-in
   (`Problem::with_binned_selection`, `Path::BinnedHazards`) and measured
   it** (section "Binned selection (issue #243)", another host): 3.6e-7 to
   4.5e-7 s/event from 1e3 to 1e6 cells (within 20 % of the 1e3 cost),
   7.3e-7 at 1e7 (1.8x to 2.0x, outside it; the operation count is flat at 1.5
   proposals per event, so the growth is memory latency, most of it the
   detector's by the `nrm` control), against 1.2e-5 to 1.2e-3 s/event for
   `hazards-fb` on the same host. The default path is unchanged.
2. **The per-cell time change costs about 100 us per event and does not
   scale with lattice size per event.** `percell-tc`: 9.5e-5 s/event at 1e5
   cells against 1.1e-6 for the shared clock (about 60x to 90x). 17 s per
   sample at 1e6 cells; 1e7 cells exceeds 100 s. Root-solve counts are not
   exposed, so the share of time in solves is inferred, not measured.
3. **Memory is 2 to 3x the note's estimates** (2489 MiB per-cell hazards,
   1055 MiB time change at 4.7e7 cells; issue #214), and the arrays are now
   accounted for (issue #239, "Memory accounting" above, to within 3 MiB of
   `VmHWM` once untouched capacity is separated). Time change is the sorted
   variates (717 MiB, 16 B per cell with padding) plus the detector
   (336 MiB). Per-cell hazards is four K-long `f64` arrays, the firing
   queue (1024 MiB of capacity, 717 MiB used) and the detector. After #239 the
   per-cell hazards peak is 2132 MiB (a copy of the temperature field is no
   longer made). The remaining reductions are proposals.
4. **Percolation per-defect cost grows with size**: 0.29 us per defect at
   1e5 cells, 0.59 us at 1e7, 1.06 us at 4.7e7 (from the sweep table). The
   steps are consistent with cache misses in random access over a few
   hundred MiB. Issue #260 separated them ("Percolation cost per defect, by
   part"): of the 0.59 us growth, about 0.13 us is the defect order, 0.19
   us the node map and 0.30 us the union-find; a dense node array does not
   improve the slope (1.192 projected against 1.184).
5. **Next-reaction on the shared clock is not a bottleneck**: 0.7 to 1.9 us
   per event over four decades of `K`.

## Percolation slope: layout, union-find and order variants (issue #317)

Clause (a) still wants a log-log slope of 1.00 +/- 0.05 against defects from
1e5 to 5e7 cells. #260 left three approaches open. This section tries each.
Nothing in `src/` changed; the variants were bench-local in
`m10_percolation_sweep -- variants LATERAL LAYERS SAMPLES [D1,D2,D3]`, a
subcommand that no longer exists at `HEAD`: issue #334 ported the `pfn4`
experiment into the library as `DetectorPath::Prefetch`, and issue #834 then
removed the concluded alternatives (the cell-indexed union-find in four
layouts and the open-addressing order table), as #493 did for `sparse`.
**This section reproduces from the pinned commit `4b6e909`**, which still
carries the subcommand (`git checkout 4b6e909`); see "Reproducing" below.
The variants replay the library's own `DefectOrder` and assert that every
variant breaks down at the same defect as `Detector` (and that each order
variant equals `DefectOrder` element for element). Everything below was
measured at frenkel commit `4b6e909` (the example; the report commit only
adds this text), `rustc 1.99.0 (b940084d7 2026-09-28)`. An earlier draft of
this section, measured with demand-load look-ahead and without Morton, was
replaced by these runs; its absolute times (up to 40 % higher for `lib add`)
are not comparable, so compare columns only within a pass.

Protocol as in #260: release build, `RAYON_NUM_THREADS=1`, `Face` rule, seed
1, one process per size, samples 10, 5, 3, 2 at 1e5, 1e6, 1e7, 4.7e7 cells
(same defect totals as #260), `nice`. Host: Xeon Platinum 8488C, shared
worker. Two full passes were run back to back. The 1 min load average
(including the run itself) was 1.3 to 1.9 at the start of each run of pass 1
and 3.5 to 3.8 for pass 2. `perf stat` is still unavailable, so timing only,
and no claim below about *why* a variant is faster rests on a counter.
Cost is microseconds per defect, summed over samples; each cell below is
`pass 1 / pass 2`.

| Column | What is timed |
|---|---|
| order | the library `DefectOrder`, `k` draws |
| order table | the same sequence on a bench-local open-addressing swap table (Fibonacci hash, linear probing, load factor at most 1/2, allocated before the timer starts), no prefetch |
| order table pfD | the same, with the buckets of `j` and of `i + D` (the key read, then removed, at that draw) software-prefetched (`_mm_prefetch`, `T0`) when the position `j` of draw `i + D` is computed `D` draws early (`j` depends only on the draw's own stream) |
| lib add | the library `Detector::add` |
| hash AoS | the library's design with `parent` and `size` interleaved in one array |
| cell rm | no node map: union-find indexed by cell, `(parent, size)` interleaved, row-major slot, path halving |
| cell rm full | the same with full path compression |
| cell tile4, tile8 | the same on 4 x 4 x 4 (64 slots, 512 B) and 8 x 8 x 8 (512 slots, 4 KiB, one page) blocks |
| cell morton | the same on a Morton (bit-interleaved) slot, each axis contributing only its own bits |
| cell ... demand16 | `cell rm`, with a demand load of the slot of the defect 16 places later |
| cell ... pfD | `cell` with a software prefetch of that defect's own slot, `D` places ahead |
| cell ... pfnD | the same, also prefetching its six face neighbours (the other slots the update reads) |

All cell layouts index as `tx[x] + ty[y] + tz[z]` through three small tables,
so the index cost is the same for every layout and only the placement
differs. The prefetch is a hint: it holds no load-buffer or reorder-buffer
entry once issued, unlike the demand load used in the first draft.

Order:

| Cells | Defects | order (library) | order table | order table pf4 | order table pf16 | order table pf64 |
|---|---|---|---|---|---|---|
| 1.00e5 | 215 573 | 0.1353 / 0.1360 | 0.1196 / 0.1193 | 0.1145 / 0.1156 | 0.1156 / 0.1147 | 0.1146 / 0.1140 |
| 9.99e5 | 902 592 | 0.1432 / 0.1412 | 0.1412 / 0.1398 | 0.1172 / 0.1173 | 0.1173 / 0.1172 | 0.1165 / 0.1167 |
| 1.00e7 | 4 731 980 | 0.1816 / 0.1800 | 0.2410 / 0.2284 | 0.1253 / 0.1222 | 0.1250 / 0.1214 | 0.1250 / 0.1222 |
| 4.70e7 | 26 603 933 | 0.2524 / 0.2576 | 0.2749 / 0.2816 | 0.1316 / 0.1354 | 0.1316 / 0.1350 | 0.1322 / 0.1350 |

Detector, no look-ahead:

| Cells | Defects | lib add | hash AoS | cell rm | cell rm full | cell tile4 | cell tile8 | cell morton |
|---|---|---|---|---|---|---|---|---|
| 1.00e5 | 215 573 | 0.1037 / 0.0991 | 0.1041 / 0.0971 | 0.0381 / 0.0350 | 0.0384 / 0.0361 | 0.0378 / 0.0339 | 0.0397 / 0.0367 | 0.0385 / 0.0357 |
| 9.99e5 | 902 592 | 0.1184 / 0.1158 | 0.1201 / 0.1165 | 0.0566 / 0.0541 | 0.0482 / 0.0478 | 0.0531 / 0.0520 | 0.0583 / 0.0550 | 0.0834 / 0.0774 |
| 1.00e7 | 4 731 980 | 0.1960 / 0.1935 | 0.2104 / 0.1887 | 0.1254 / 0.1211 | 0.1256 / 0.1283 | 0.1184 / 0.1295 | 0.1303 / 0.1324 | 0.1353 / 0.1329 |
| 4.70e7 | 26 603 933 | 0.4738 / 0.4745 | 0.4399 / 0.4245 | 0.1639 / 0.1622 | 0.1640 / 0.1633 | 0.1534 / 0.1499 | 0.1551 / 0.1535 | 0.1558 / 0.1516 |

Detector, row-major, with look-ahead:

| Cells | Defects | cell rm demand16 | cell rm pf4 | cell rm pf16 | cell rm pf64 | cell rm pfn4 | cell rm pfn16 | cell rm pfn64 |
|---|---|---|---|---|---|---|---|---|
| 1.00e5 | 215 573 | 0.0407 / 0.0378 | 0.0391 / 0.0381 | 0.0388 / 0.0365 | 0.0384 / 0.0374 | 0.0486 / 0.0457 | 0.0495 / 0.0461 | 0.0504 / 0.0467 |
| 9.99e5 | 902 592 | 0.0555 / 0.0521 | 0.0523 / 0.0483 | 0.0523 / 0.0482 | 0.0496 / 0.0481 | 0.0468 / 0.0447 | 0.0508 / 0.0454 | 0.0470 / 0.0468 |
| 1.00e7 | 4 731 980 | 0.1487 / 0.1452 | 0.1376 / 0.1219 | 0.1427 / 0.1227 | 0.1417 / 0.1264 | 0.0787 / 0.0752 | 0.0760 / 0.0725 | 0.0812 / 0.0754 |
| 4.70e7 | 26 603 933 | 0.1795 / 0.1898 | 0.1672 / 0.1685 | 0.1678 / 0.1695 | 0.1699 / 0.1804 | 0.1003 / 0.1067 | 0.1010 / 0.1099 | 0.1117 / 0.1147 |

Detector, Morton, with look-ahead:

| Cells | Defects | cell morton pf4 | cell morton pf16 | cell morton pf64 | cell morton pfn4 | cell morton pfn16 | cell morton pfn64 |
|---|---|---|---|---|---|---|---|
| 1.00e5 | 215 573 | 0.0413 / 0.0377 | 0.0415 / 0.0377 | 0.0399 / 0.0371 | 0.0501 / 0.0459 | 0.0497 / 0.0461 | 0.0497 / 0.0465 |
| 9.99e5 | 902 592 | 0.0772 / 0.0692 | 0.0712 / 0.0683 | 0.0721 / 0.0685 | 0.0702 / 0.0666 | 0.0722 / 0.0669 | 0.0693 / 0.0677 |
| 1.00e7 | 4 731 980 | 0.1511 / 0.1312 | 0.1518 / 0.1296 | 0.1439 / 0.1351 | 0.0959 / 0.0861 | 0.0898 / 0.0851 | 0.0959 / 0.0889 |
| 4.70e7 | 26 603 933 | 0.1462 / 0.1606 | 0.1441 / 0.1533 | 0.1438 / 0.1582 | 0.1012 / 0.1060 | 0.1059 / 0.1071 | 0.1051 / 0.1252 |

Slope against defects, 1e5 to 4.7e7 cells, with the defect ratio 617 used in
#260 (`1 + ln(cost ratio) / ln 617`, per-sample defect ratio
26 603 933 / 2 over 215 573 / 10); the two values are pass 1 and pass 2. A
sum of two columns is a replay without the breakdown path (about 9 % of
`total` at 4.7e7 cells in #260).

| Quantity | Slope |
|---|---|
| order (library) | 1.097, 1.099 |
| order table (no prefetch) | 1.130, 1.134 |
| order table pf4 | 1.022, 1.025 |
| order table pf16 | 1.020, 1.025 |
| order table pf64 | 1.022, 1.026 |
| lib add | 1.236, 1.244 |
| hash AoS | 1.224, 1.230 |
| cell rm | 1.227, 1.239 |
| cell tile8 | 1.212, 1.223 |
| cell morton | 1.218, 1.225 |
| cell rm pf16 (slot only) | 1.228, 1.239 |
| cell rm pfn4 (slot and neighbours) | 1.113, 1.132 |
| cell rm pfn16 | 1.111, 1.135 |
| cell rm pfn64 | 1.124, 1.140 |
| cell morton pfn4 | 1.109, 1.130 |
| cell morton pfn16 | 1.118, 1.131 |

| Quantity (sum of the two columns) | Slope |
|---|---|
| order + lib add | 1.173, 1.177 |
| order + hash AoS | 1.165, 1.167 |
| order + cell rm | 1.136, 1.140 |
| order + cell tile8 | 1.132, 1.135 |
| order + cell morton | 1.133, 1.135 |
| order + cell rm pfn16 | 1.101, 1.109 |
| order table pf16 + lib add | 1.158, 1.163 |
| order table pf16 + cell rm | 1.102, 1.107 |
| order table pf16 + cell tile8 | 1.095, 1.100 |
| order table pf16 + cell morton | 1.097, 1.100 |
| order table pf16 + cell rm pf16 | 1.103, 1.109 |
| order table pf16 + cell rm pfn4 | 1.054, 1.064 |
| order table pf16 + cell rm pfn16 | 1.053, 1.065 |
| order table pf16 + cell rm pfn64 | 1.060, 1.068 |
| order table pf16 + cell morton pfn4 | 1.053, 1.063 |
| order table pf16 + cell morton pfn16 | 1.056, 1.064 |

The "order + lib add" slope (1.17 to 1.18) is the #260 figure (1.184 for
`total`) reproduced, within its stated scatter.

### Approach 2: defect order

`DefectOrder` is a lazy Fisher-Yates shuffle (see the module documentation),
not a global sort, so bucketing by quantile does not apply: output `i`
depends on every earlier swap. What can be done without changing the sequence
is to compute the position `j` of draw `i + D` early (it depends only on its
own stream) and prefetch the two swap-map buckets that draw will use. That
needs the bucket address, which `hashbrown` does not give, hence the
bench-local table.

- **The table alone does not help**: slope 1.13 against 1.10 for the library
  order, and slower at 1e7 and 4.7e7 cells (0.2749 and 0.2816 against 0.2524
  and 0.2576 us at 4.7e7).
- **The prefetch does**: at 4.7e7 cells the order falls from 0.2524 / 0.2576
  to 0.1316 / 0.1350 us (D = 16), and its slope from 1.10 to **1.02**. D = 4,
  16 and 64 give the same (1.020 to 1.026), so the lead is not critical.
- The first draft's claim that the order sets a floor above 1.05 is
  therefore **withdrawn**: it rested on a demand load, which is not a
  prefetch. Whether the demand load's cost came from holding a load-buffer
  entry is a reading, not something measured here.

A different order (sorted, parallel) is out of scope: it changes the
sequence. The prefetched order is element for element the library's.

### Approach 3: union-find variants

- **Interleaving `parent` and `size`** (hash AoS): saves 7.2 % and 10.5 % of
  `add` at 4.7e7 cells (0.4738 to 0.4399 and 0.4745 to 0.4245 us), slope 1.17
  for order + add. A small gain, not a change in kind.
- **Full path compression** against halving: no difference (order + cell: 1.136 / 1.139
  against 1.136 / 1.140; within scatter).
- **Look-ahead along the known order.** A demand load of the next-but-16
  slot is **slower** (0.1795 / 0.1898 against 0.1639 / 0.1622 us at 4.7e7). A
  prefetch of that slot alone is no faster than none (0.1678 / 0.1695, at D
  = 4, 16 and 64 alike). A prefetch of the slot **and its six face
  neighbours** is: at 4.7e7 cells `cell rm` falls from 0.1639 / 0.1622 to
  0.1010 / 0.1099 us (D = 16) and the detector slope from 1.23 / 1.24 to
  1.11 / 1.14. The misses are in the neighbours, not in the defect's own slot,
  which also explains why prefetching only the slot did nothing. Part of
  that slope drop is the extra work at the small size: `cell rm pfn16` costs
  0.0495 / 0.0461 us at 1e5 cells against 0.0381 / 0.0350.

### Approach 1: cell-keyed and tiled layout

- **Dropping the node map** (union-find indexed directly by cell) moves the
  slope: `add` falls from 0.47 to 0.16 us at 4.7e7 cells and order + add
  from slope 1.17 to 1.14. It removes the hash probe and the id indirection,
  so each neighbour is one load instead of a probe plus a `find` on a random
  id.
- **Layouts.** At 4.7e7 cells 4 x 4 x 4 tiles, 8 x 8 x 8 tiles and Morton
  are each about 5 to 8 % cheaper than row-major (0.1534, 0.1551, 0.1558
  against 0.1639 us in pass 1); the detector slope moves from 1.23 / 1.24 to
  1.21 to 1.23, and order + cell from 1.136 / 1.140 to 1.132 to 1.136. The
  locality hypothesis is therefore **supported but small**: the first draft's
  "no better than row-major", from a 4 x 4 x 4 tile that loses page locality
  in `y`, is withdrawn. The 8 x 8 x 8 tile (one page) is not better than the
  4 x 4 x 4 one. Morton is **worse** at 1e6 cells (0.0834 / 0.0774 against
  0.0566 / 0.0541 us): its slot space is padded to powers of two per axis
  (2^26 slots for 1000 x 1000 x 47, 512 MiB against 359 MiB; 2^22 for
  316 x 316 x 10, four times the cells), which costs cache and TLB at
  mid sizes. With the neighbour prefetch, row-major and Morton are within
  scatter of each other (order table pf16 + cell: 1.053 to 1.065 and 1.053 to
  1.064); the tiles were not run with it.
- **Not tried: transparent huge pages** (`madvise(MADV_HUGEPAGE)`, needs
  `unsafe` and a libc binding), nor separating first-touch page faults of the
  cell arrays (zero-filled lazily, so they fall inside the timer; at 4.7e7
  cells about 92 000 pages, an estimated 1 to 4 % of the run, not measured).

### Result and decision

**Order + detector now reaches 1.05 to 1.07 by bit-identical variants, at the
edge of the clause's band and not demonstrably inside it.** The best are the
prefetched order (D = 16) with a cell-indexed union-find that prefetches
its neighbours: 1.053 / 1.065 (row-major, D = 16), 1.054 / 1.064 (D = 4),
1.053 / 1.063 (Morton, D = 4), against 1.17 to 1.18 for the library's order
and `add` and 1.14 for the library's order with the unprefetched cell array.
The scatter between the two passes (0.01) is of the order of the distance to
the 1.05 limit, and the figure excludes the breakdown path, so the clause is
not shown to be met. At 4.7e7 cells the cost of order + detector falls from
0.726 / 0.732 us to 0.233 / 0.245 us per defect. The other halves of the
slope are separate: with the prefetched order the order contributes 1.02, so
what is left is the detector, 1.11 to 1.14.

Neither variant is landed in `src/`, for a reason apart from the slope:

- The cell-indexed array costs 8 B per cell whatever the defect count: 376 MB
  (359 MiB) at 4.7e7 cells, against 336 MiB for the library's node map,
  `parent` and `size` at the breakdown point (#260; `cells` stays), and
  32 GiB of address space at the `u32::MAX - 1` cell cap, where the sparse
  map needs only the defects. `Detector` is documented as sparse: its maps
  grow with the defects drawn, not with the lattice (module documentation,
  "Detection"). Changing that is a change to the memory contract in
  `docs/design/m10-events.md`, not a layout detail.
- The open-addressing swap table is sized for the draws up front: the next
  power of two above `2k` slots of 8 B (2^25 slots, 256 MiB, at 4.7e7 cells,
  `k` about 1.3e7). The library's map grows with the draws. That is a second
  memory trade, smaller than the first.

Both are recorded as measured options for a person to accept. The order
prefetch alone takes order + `add` only from 1.17 / 1.18 to 1.16 (`order
table pf16 + lib add`); the detector's neighbour prefetch carries most of the
gain. A neighbour prefetch on the library's own sparse node map would keep
the memory contract, but needs a bucket address that `hashbrown` does not
give and is not measured.

**The roadmap clause stays open.** Its text is not edited here; the operator
is asked again, with these measurements.

## Percolation slope: neighbour prefetch on the sparse node map (issue #317, second pass)

The operator's ruling of 2026-11-08 asked for one more bounded experiment:
prefetch the neighbours' node-map entries along the known defect order, on the
**sparse** map, so that the memory contract of `Detector` holds (its maps grow
with the defects drawn, not with the lattice). The section above left this
unmeasured because `hashbrown` gives no bucket address. Nothing in `src/`
changed. The variants were bench-local in
`m10_percolation_sweep -- sparse LATERAL LAYERS SAMPLES [D1,D2,D3]`, a
subcommand that no longer exists at `HEAD`: issue #334 ported the winning
variant into the library and issue #493 then removed the bench-local copy, so
that the node map is designed once. **This pass reproduces from the pinned
commit `6219682`**, which still carries the subcommand (`git checkout
6219682`); see "Reproducing" below. The variants replay the library's own
`DefectOrder`, assert that every detector variant breaks down at the same
defect as `Detector`, and assert that every order variant equals `DefectOrder`
element for element. The assertions held on every run below and on debug runs
at 30 x 30 x 10, at 31 x 31 x 7 with D = 1, 5, 33, and at 1 x 1 x 1.

**Different host.** This pass ran on an Apple M3 Ultra (28 cores, 96 GiB,
macOS 27), not the Xeon Platinum 8488C used above, so absolute times and
slopes are not comparable with the section above. The library pair is
re-measured here as the baseline. Frenkel commit `553df96` (the example),
`rustc 1.99.0 (b940084d7 2026-09-28)`. The protocol is otherwise as in #260
and the section above: release build, `RAYON_NUM_THREADS=1`, `Face` rule,
seed 1, one process per size, samples 10, 5, 3 and 2 at 1e5, 1e6, 1e7 and
4.7e7 cells (the same defect totals), `nice`, two passes back to back. The
host was shared with other work: the 1, 5 and 15 min load averages at the
start of each run were 13.7 to 14.1, 11.5 to 11.6 and 10.4 to 10.5 in pass
1, and 11.1 to 12.0, 11.7 to 11.9 and 10.7 to 10.8 in pass 2, on 28 cores.
Timing only, with no hardware counters. Each cell is `pass 1 / pass 2`, in
microseconds per defect.

| Column | What is timed |
|---|---|
| order, order table pfD, lib add | as in the section above (library order; the open-addressing swap table with its buckets prefetched `D` draws early; library `Detector::add`) |
| sparse fib | the library's sparse detector (cell -> node map, node ids in insertion order, union by size, path halving), with `parent` and `size` interleaved and the map on a bench-local open-addressing table: linear probing, the library's Fibonacci hash, 16 buckets at the start, doubled and rehashed inside the timer whenever an insert would take the load factor above 1/2. Like the library's map, it grows with the defects |
| sparse low | the same, with bucket = low bits of the cell index (`cell mod capacity`). Defects are a uniformly random subset of the cells, so the buckets stay evenly loaded, and the `x` neighbours of a cell share a cache line |
| ... pfnD | at defect `i`, prefetch the home buckets of defect `i + D` and of its face neighbours |
| ... pfnuD | `pfnD`, and also, at defect `i`, look up the neighbours of defect `i + D/2` in the map (their buckets were prefetched `D/2` defects earlier) and prefetch the union-find entries of those that are already defective |

The prefetch is `_mm_prefetch` (`T0`) on x86_64 and `PRFM PLDL1KEEP` (inline
assembly, since the stable `core::arch::aarch64` has no prefetch intrinsic)
on aarch64, so it is a real non-binding prefetch on this host too.

Order and library detector:

| Cells | Defects | order | order table pf4 | order table pf16 | order table pf64 | lib add |
|---|---|---|---|---|---|---|
| 1.00e5 | 215 573 | 0.1690 / 0.1614 | 0.1451 / 0.1444 | 0.1450 / 0.1447 | 0.1467 / 0.1450 | 0.0817 / 0.0760 |
| 9.99e5 | 902 592 | 0.1730 / 0.1686 | 0.1498 / 0.1447 | 0.1484 / 0.1443 | 0.1497 / 0.1434 | 0.0850 / 0.0787 |
| 1.00e7 | 4 731 980 | 0.1862 / 0.1768 | 0.1498 / 0.1486 | 0.1500 / 0.1485 | 0.1497 / 0.1482 | 0.1125 / 0.1110 |
| 4.70e7 | 26 603 933 | 0.2440 / 0.2446 | 0.1558 / 0.1560 | 0.1554 / 0.1552 | 0.1547 / 0.1551 | 0.3307 / 0.3410 |

Sparse detector, Fibonacci buckets:

| Cells | Defects | sparse fib | pfn4 | pfn16 | pfn64 | pfnu4 | pfnu16 | pfnu64 |
|---|---|---|---|---|---|---|---|---|
| 1.00e5 | 215 573 | 0.1020 / 0.0939 | 0.1194 / 0.1116 | 0.1167 / 0.1076 | 0.1174 / 0.1094 | 0.1793 / 0.1696 | 0.1770 / 0.1679 | 0.1760 / 0.1648 |
| 9.99e5 | 902 592 | 0.1047 / 0.0969 | 0.1187 / 0.1097 | 0.1181 / 0.1101 | 0.1225 / 0.1120 | 0.1814 / 0.1647 | 0.1804 / 0.1648 | 0.1842 / 0.1685 |
| 1.00e7 | 4 731 980 | 0.1725 / 0.1550 | 0.1300 / 0.1291 | 0.1355 / 0.1321 | 0.1357 / 0.1342 | 0.1835 / 0.1755 | 0.1867 / 0.1818 | 0.1891 / 0.1831 |
| 4.70e7 | 26 603 933 | 0.3493 / 0.3530 | 0.2250 / 0.2339 | 0.2331 / 0.2338 | 0.2366 / 0.2407 | 0.2327 / 0.2296 | 0.2352 / 0.2341 | 0.2375 / 0.2342 |

Sparse detector, low-bits buckets:

| Cells | Defects | sparse low | pfn4 | pfn16 | pfn64 | pfnu4 | pfnu16 | pfnu64 |
|---|---|---|---|---|---|---|---|---|
| 1.00e5 | 215 573 | 0.0965 / 0.0898 | 0.1146 / 0.1121 | 0.1132 / 0.1084 | 0.1141 / 0.1111 | 0.1752 / 0.1655 | 0.1738 / 0.1642 | 0.1725 / 0.1649 |
| 9.99e5 | 902 592 | 0.1028 / 0.0931 | 0.1172 / 0.1092 | 0.1174 / 0.1093 | 0.1171 / 0.1105 | 0.1755 / 0.1661 | 0.1737 / 0.1684 | 0.1738 / 0.1678 |
| 1.00e7 | 4 731 980 | 0.1536 / 0.1427 | 0.1313 / 0.1237 | 0.1344 / 0.1266 | 0.1400 / 0.1292 | 0.1823 / 0.1720 | 0.1806 / 0.1765 | 0.1846 / 0.1819 |
| 4.70e7 | 26 603 933 | 0.3358 / 0.3356 | 0.2235 / 0.2289 | 0.2263 / 0.2296 | 0.2324 / 0.2376 | 0.2271 / 0.2285 | 0.2241 / 0.2356 | 0.2263 / 0.2407 |

Slopes, 1e5 to 4.7e7 cells, computed as `1 + ln(cost ratio) / ln 617.05`
(the per-sample defect ratio, as above). The two values are pass 1 and pass
2. A sum of two columns is a replay without the breakdown path.

| Quantity | Slope |
|---|---|
| order (library) | 1.057, 1.065 |
| order table pf4 / pf16 / pf64 | 1.011 / 1.011 / 1.008, 1.012 / 1.011 / 1.010 |
| lib add | 1.218, 1.234 |
| sparse fib / sparse low (no prefetch) | 1.192 / 1.194, 1.206 / 1.205 |
| sparse fib pfn4 / pfn16 / pfn64 | 1.099 / 1.108 / 1.109, 1.115 / 1.121 / 1.123 |
| sparse low pfn4 / pfn16 / pfn64 | 1.104 / 1.108 / 1.111, 1.111 / 1.117 / 1.118 |
| sparse fib pfnu4 / pfnu16 / pfnu64 | 1.041 / 1.044 / 1.047, 1.047 / 1.052 / 1.055 |
| sparse low pfnu4 / pfnu16 / pfnu64 | 1.040 / 1.040 / 1.042, 1.050 / 1.056 / 1.059 |

| Quantity (sum of the two columns) | Slope | Cost at 1e5 cells | Cost at 4.7e7 cells |
|---|---|---|---|
| order + lib add (the library) | 1.129, 1.141 | 0.2507 / 0.2374 | 0.5747 / 0.5856 |
| order table pf16 + lib add | 1.119, 1.126 | 0.2267 / 0.2207 | 0.4861 / 0.4962 |
| order table pf16 + sparse low | 1.111, 1.115 | 0.2415 / 0.2345 | 0.4912 / 0.4908 |
| order table pf16 + sparse low pfn4 | 1.059, 1.063 | 0.2596 / 0.2568 | 0.3789 / 0.3841 |
| order table pf16 + sparse fib pfn4 | 1.057, 1.065 | 0.2644 / 0.2563 | 0.3804 / 0.3891 |
| order table pf16 + sparse low pfnu4 | 1.028, 1.033 | 0.3202 / 0.3102 | 0.3825 / 0.3837 |
| order table pf16 + sparse low pfnu16 | 1.027, 1.037 | 0.3188 / 0.3089 | 0.3795 / 0.3908 |
| order table pf16 + sparse fib pfnu4 | 1.028, 1.031 | 0.3243 / 0.3143 | 0.3881 / 0.3848 |
| order + sparse low pfnu16 (library order) | 1.048, 1.060 | 0.3428 / 0.3256 | 0.4681 / 0.4802 |
| cheapest measured pair at each size | 1.080, 1.086 | 0.2267 / 0.2207 | 0.3789 / 0.3837 |

The last row takes, at each size, the cheapest of all the measured
order + detector pairs: `order table pf16 + lib add` up to 1e7 cells, and
`order table pf16 + sparse low pfn4` (pass 1) or `pfnu4` (pass 2) at 4.7e7
cells.

### What the prefetch does

- **The bucket prefetch works on the sparse map.** At 4.7e7 cells it takes
  the sparse detector from 0.3493 / 0.3530 us (Fibonacci) and 0.3358 /
  0.3356 us (low bits) to 0.2235 to 0.2407 us per defect, roughly a third
  cheaper. The detector slope falls from 1.19 to 1.21 to 1.10 to 1.12.
  D = 4, 16 and 64 differ by about one pass-to-pass scatter, with D = 4
  slightly the best, so the lead is not critical. The map lookup, not only
  the dense array of the section above, carries the neighbour misses.
- **The second stage (`pfnu`) adds no speed where it matters.** At 4.7e7
  cells `pfnu` costs the same as `pfn` (0.2241 to 0.2407 us against 0.2235
  to 0.2407 us). Up to 1e7 cells its extra map lookup of six neighbours
  costs about 0.045 to 0.065 us per defect over `pfn`, so it is 73 to 83 %
  dearer than `sparse` at 1e5 cells (0.1738 / 0.1642 against 0.0965 /
  0.0898 us, low bits). At 4.7e7 cells the union-find misses it removes pay
  for that lookup, and it is no dearer than `pfn`, but no cheaper either.
- **Low bits against Fibonacci.** The low-bits buckets are 2 to 11 %
  cheaper with no prefetch (the most at 1e7 cells), and within about 5 % of
  Fibonacci with it. Their
  effect is small.
- **The open-addressing map alone** is no gain over the library's
  `hashbrown` map (sparse fib 0.3493 / 0.3530 against lib add 0.3307 /
  0.3410 us at 4.7e7 cells, and dearer at every size). Only the prefetch it
  makes possible helps.

### Result

**The best bit-identical sparse pairs have slopes of 1.027 to 1.037, which is
inside 1.00 +/- 0.05. But this is not a scaling improvement, and it is not
landed.** Three reasons:

1. **The low slope comes from slowing the small end.** `order table pf16 +
   sparse low pfnu16` costs 0.3188 / 0.3089 us per defect at 1e5 cells
   against 0.2507 / 0.2374 us for the library, 27 to 30 % more. It is dearer
   than the library at 1e6 and 1e7 cells too (0.3221 / 0.3127 and 0.3306 /
   0.3250 against 0.2580 / 0.2473 and 0.2987 / 0.2878 us). It is cheaper only
   at 4.7e7 cells (0.3795 / 0.3908 against 0.5747 / 0.5856 us). A fixed cost
   added at every size lowers `1 + ln(cost ratio) / ln 617` without making
   the large size any cheaper: `pfnu` and `pfn` cost the same at 4.7e7
   cells, yet their slopes differ by 0.03. With the cheapest measured pair at
   each size, which is what a size-gated prefetch could achieve at best, the
   slope is **1.080 / 1.086**, outside the band. The bucket prefetch alone
   (`pfn4`), with no overhead from the second stage, gives 1.057 to 1.065.
2. **The prefetch needs `unsafe`.** Both instructions are reached only through
   `core::arch` intrinsics or inline assembly, and `src/` is
   `#![forbid(unsafe_code)]` (`crates/frenkel/src/lib.rs`). Stable Rust has
   no safe prefetch. A demand load is not a substitute: the section above
   measured it as slower than nothing. Landing it would need a decision to
   lift `forbid(unsafe_code)` for one module, or a dependency that wraps the
   instruction. Neither was taken here. Without the prefetch, the
   open-addressing map and the low-bits buckets (slope 1.111 / 1.115 with
   the prefetched order) are no better than the library.
3. **The order half still needs its own table.** In the best pairs the
   prefetched order is the open-addressing swap table of the section above,
   sized for the draws up front (`2k` slots, rounded up to a power of two).
   That size grows with the defects, not the cells, so it is sparse, but it
   needs `k` in advance or a growable table, which was not measured. With the
   library's order, the best sparse pairs are 1.048 to 1.060.

The library's own slope on this host is 1.129 / 1.141 (`order + lib add`,
replay without the breakdown path), against 1.17 to 1.18 on the Xeon above.
The memory contract and the clause text are unchanged. **The clause stays
open, and it goes back to the operator** with these results. Under the slope
metric, a bit-identical sparse variant can get inside the band, but only by
paying a fixed cost at the small sizes. A variant that is no dearer than the
library anywhere reaches 1.08 at best, and either way the prefetch needs
`unsafe` code.

Not tried within this pass's two-hour bound: a growable swap table with the
order prefetch; prefetching the union-find entries of the neighbours'
*roots*, which would need a third stage; and transparent or explicit huge
pages for the sparse tables.

## Reproducing

```text
cargo build --release --examples -j2
for s in "100 10 20" "316 10 10" "1000 10 5" "1000 20 3" "1000 47 3"; do
  target/release/examples/m10_percolation_sweep sweep $s; done
# `variants` (issue #317) was removed from the example in issue #834, after
# #334 landed the prefetch variant in the library. Reproduce that section from
# the pinned commit that still contains the subcommand:
#   git checkout 4b6e909 && cargo build --release --examples -j2
#   target/release/examples/m10_percolation_sweep variants 1000 47 2   # column names on stderr; likewise 100 10 10, 316 10 5, 1000 10 3
# `sparse` (issue #317 second pass) was removed from the example in issue #493,
# after #334 landed the winning variant in the library. Reproduce that section
# from the pinned commit that still contains the subcommand:
#   git checkout 6219682 && cargo build --release --examples -j2
#   target/release/examples/m10_percolation_sweep sparse 1000 47 2   # likewise 100 10 10, 316 10 5, 1000 10 3
target/release/examples/m10_percolation_sweep landed 1000 47 2     # issue #334; likewise 100 10 10, 316 10 5, 1000 10 3, 1000 20 3, 560 10 6, 750 10 4
target/release/examples/m10_percolation_sweep breakdown 1000 47 2   # issue #260; likewise 100 10 10, 316 10 5, 1000 10 3
target/release/examples/m10_percolation_sweep threshold 2000 32 64 128 256 512 1024
target/release/examples/m10_integrator_cost timechange 1000 47 1   # likewise nrm, hazards
target/release/examples/m10_memory_accounting hazards 1000 47      # likewise timechange, nrm, percolation
```

`timeout 100` was used on the per-cell runs; a run that hit it is marked not
measured above.

## Percolation slope: measurement on a dedicated instance (issue #317)

Operator ruling of 2026-11-09: measure the clause (a) slope on a quiet host
with hardware counters before any more tuning. This section is that study.
**No file under `crates/*/src` changed.** The raw outputs and the analysis
scripts are in `docs/reports/data/m10-slope-study/`; the driver that produced
them is `scripts/m10-study/run.sh` (`timing`, `perf`, `big`, `arch` stages),
since removed from `main`; it is available at commit `dd50fbc`.

### Host and settings

The study ran on dedicated Spot instances, one instance per stage, each stage
alone on its instance and run as root. The instance image has `perf` but no C
compiler or Rust, so the driver installs `gcc`, `binutils` and the pinned Rust
through apt and rustup.

| | |
|---|---|
| Instance type | `m7i.4xlarge` (the `timing`, `perf` and `big` stages; `arch` landed on a `c7i.8xlarge`, which does not matter for a disassembly count) |
| CPU | Intel Xeon Platinum 8488C (Sapphire Rapids), 16 vCPUs = 8 cores x 2 threads, KVM guest |
| Caches | L1d 384 KiB and L2 16 MiB (both totals over 8 cores), **L3 105 MiB** (one instance) |
| DRAM | 61.8 GiB (`MemTotal` 64 771 520 kB) |
| Kernel | Linux 7.0.0-1014-aws |
| THP, as found | `madvise` (defrag `madvise`); set to `never` or `always` by the driver as root |
| `perf_event_paranoid` | 4 as found; set to 0 by the driver as root (writable) |
| Toolchain | `rustc 1.99.0 (b940084d7 2026-09-28)`, release build, `-j8` |
| Code | `main` at `5738f8c` (the landed sparse prefetch of #335), plus only the study scripts |
| Load | 1 / 5 / 15 min load averages 0.1 / 0.0 / 0.0 at the start, 1.7 to 2.4 at the end of a pass (the one process, plus `perf` and the build) |

Protocol as in the sections above: `RAYON_NUM_THREADS=1`, `Face` rule, seed 1,
one process per lattice size, `percolation::run_sample` through
`m10_percolation_sweep sweep`. Sample counts are larger than the baseline's:
20, 10, 8, 4 and 6 for 1e5, 1e6, 1e7, 2e7 and 4.7e7 cells. Three passes per
THP setting, the two settings interleaved within each pass; one further pass
with the as-found `madvise`.

### Slope with an error bar

Slope of the wall clock per sample against the defects at breakdown
(`ln(t_4.7e7 / t_1e5) / ln(defects_4.7e7 / defects_1e5)`, which is the
`1 + ln(cost ratio) / ln 617` of the #334 section, since 617 is the ratio of
the defect counts), and, as a second measure, `1 + ln(cost per defect ratio) /
ln(cells ratio)` against cells, ratio 470. A five-point least-squares fit of
`ln t` on `ln defects` is the third column.

| THP | Pass | Endpoints, against defects | Endpoints, against cells | Fit, 5 sizes |
|---|---|---|---|---|
| never | 1 / 2 / 3 | 1.123 / 1.121 / 1.121 | 1.128 / 1.126 / 1.126 | 1.123 / 1.122 / 1.121 |
| **never, mean** | | **1.122 +/- 0.001** (sd, n = 3) | 1.127 +/- 0.001 | 1.122 +/- 0.001 |
| always | 1 / 2 / 3 | 1.098 / 1.098 / 1.099 | 1.102 / 1.102 / 1.103 | 1.096 / 1.096 / 1.096 |
| **always, mean** | | **1.098 +/- 0.000** | 1.102 +/- 0.000 | 1.096 +/- 0.000 |
| madvise (as found) | 1 | 1.121 | 1.126 | 1.121 |

The pass-to-pass scatter is 0.001 to 0.002, against the 0.07 gap between the
slope and the edge of the band (1.05): the earlier 0.02 scatter and the
unexplained 0.04 difference between two baselines were host contention, not
the code. The slope on a quiet host (1.122) is the same as on the loaded
worker (1.123 / 1.145 in the #334 section), so contention did not inflate
the figure. The as-found `madvise` setting gives the same slope as `never`
because the program does not call `madvise`: `thp_fault_alloc` stayed at its
earlier count over that pass. The absolute cost is lower than on the worker,
0.25 us per defect at 1e5 cells and 0.55 us at 4.7e7 (the worker: 0.30 to 0.35
and 1.0 to 1.1).

Microseconds per defect, mean of three passes:

| Cells | Defects per sample | THP never | THP always | Peak MiB (never / always) |
|---|---|---|---|---|
| 1.0e5 | 2.19e4 | 0.2514 | 0.2514 | 4 / 4 |
| 1.0e6 | 1.88e5 | 0.2876 | 0.2877 | 12 / 12 |
| 1.0e7 | 1.54e6 | 0.3681 | 0.3355 | 103 / 103 |
| 2.0e7 | 4.85e6 | 0.4584 | 0.4029 | 325 / 329 |
| 4.7e7 | 1.32e7 | 0.5485 | 0.4718 | 624 / 625 |

### Huge pages

THP `always` against `never`, same code, same sweep: **the slope falls from
1.122 to 1.098** (0.024), and the cost per defect at 4.7e7 cells by 14 %.
Below 1e6 cells there is no difference (the arrays are too small to get a
huge page). Peak memory is unchanged (4.7e7 cells: 624 against 625 MiB).
`thp_fault_alloc` rose by 3 893 in the first `always` pass and not at all
under `never` or `madvise`, so the setting did take effect.

**Bit-identical.** The defect fractions at breakdown (the 5-digit column of
the sweep row) are equal between `never`, `always` and `madvise` in every
pass and across all 7 passes, for all 5 sizes. That column is a mean over
samples at five digits, not a per-event comparison; the setting changes
only page sizes and the code path is the same, so equal results are expected,
and the determinism tests are not touched because no code changed.

The effect is an operating-system setting. It cannot be selected from the
library (`madvise` would need `unsafe` or a dependency, as the prefetch did),
and the consumer's host sets it. THP `always` alone does not bring the
slope inside 1.00 +/- 0.05: 1.098 is 0.048 above the upper edge of 1.05.

### Attribution, from `perf stat`

Counters are per defect, summed over the samples of one size (defects =
`cells x fraction x samples`), one `perf stat` run per event set so nothing
is multiplexed. The lattice build is inside the counts. `perf` could count
cycles, instructions and the events below on this KVM guest; the generic
`cache-references` / `cache-misses`, `LLC-*`, `longest_lat_cache.*`,
`mem_load_retired.l3_miss` and `cycle_activity.stalls_l3_miss` returned 0 or
were refused, so **L3 misses were not measured**, and the DRAM-bound share is
inferred (below). `cycle_activity.stalls_mem_any` is not defined on this
PMU.

THP `never`, counts per defect:

| Event | 1e5 | 1e6 | 1e7 | 2e7 | 4.7e7 |
|---|---|---|---|---|---|
| cycles | 957 | 1085 | 1385 | 1727 | 2058 |
| instructions | 2246 | 2213 | 2723 | 2781 | 2683 |
| `dTLB-load-misses` (walks completed) | 0.008 | 0.024 | 4.12 | 6.67 | 8.02 |
| `dtlb_load_misses.walk_active` (cycles) | 0.46 | 1.68 | 145 | 274 | 433 |
| `cycle_activity.stalls_l2_miss` (cycles) | 1.3 | 67 | 147 | 396 | 738 |
| `mem_load_retired.l1_miss` | 5.55 | 9.55 | 3.59 | 4.17 | 4.19 |
| `mem_load_retired.l2_miss` | 0.016 | 1.23 | 2.22 | 3.11 | 3.48 |

THP `always`:

| Event | 1e5 | 1e6 | 1e7 | 2e7 | 4.7e7 |
|---|---|---|---|---|---|
| cycles | 958 | 1079 | 1277 | 1529 | 1783 |
| `dTLB-load-misses` | 0.007 | 0.018 | 0.068 | 0.373 | 0.706 |
| `dtlb_load_misses.walk_active` (cycles) | 0.44 | 1.20 | 4.9 | 18 | 45 |
| `cycle_activity.stalls_l2_miss` (cycles) | 1.2 | 64 | 121 | 296 | 571 |

(The `mem_load_retired.l1_miss` counts fall from 1e6 to 1e7 cells because the
cell arrays leave L1/L2 and the work moves to the prefetcher, whose loads are
not retired loads; read them as a shape, not as a miss rate.)

Of the 1 101 cycles per defect added between 1e5 and 4.7e7 cells (THP
`never`):

- **TLB walks: 433 cycles (39 %)** of page-walk activity at 4.7e7 cells, from
  0.46 at 1e5 cells; 8 walks per defect against 0.008. THP `always` removes
  almost all of it (45 cycles left), and total cycles fall by 275, less than
  the 388 walk cycles removed because a walk overlaps a data-cache stall.
- **Cycles stalled with an L2 miss outstanding: 737 cycles (67 %)**, from
  1.3. This overlaps the TLB share (a walk's own loads miss L2). After THP
  `always` it is 570, and that is the part which stays: **about 570 of the
  825 cycles that remain** (69 %) are cycles stalled on L2 misses, i.e. on L3
  or DRAM. Whether those are L3 hits or DRAM was not resolved, because the L3
  counters are not exposed on this guest. The working set (624 MiB peak) is
  6 times the 105 MiB L3, so most are DRAM, but that is an inference.
- **Union-find `find` chains and other work: the instruction count rises only
  from 2246 to 2683 per defect (+20 %).** At the 1e5 cell rate (2.3
  instructions per cycle) the extra 437 instructions are at most about 190
  cycles, i.e. under a fifth of the growth. The rest of the growth is
  waiting, not computing: instructions per cycle fall from 2.35 to 1.30 (THP
  `never`), 1.45 with `always`. The counters cannot separate a `find` that
  walks a longer chain from a first touch of the same size, because both end
  in a load that misses; the 21x rise of the `find` cost between 1e5 and 4.7e7
  cells seen with timing in the #260 section is therefore most likely a rise in
  the miss latency paid on each chain step rather than in the number of steps
  (an inference from the instruction count; chain length was not measured).

What the study could not resolve: the L3-versus-DRAM split of the L2-stall
share; the share of it that belongs to the union-find chain rather than the
node map or the defect order (that needs a per-part `perf` on the #260
`breakdown` replay, which was not run); and whether the prefetch distance,
tuned on other hosts, is right for a Sapphire Rapids guest.

### One size above 4.7e7 cells

`1000 x 1000 x 100` = 1e8 cells (under the `u32::MAX - 1` cap), 2 samples
each, 3.05e7 defects per sample: 21.87 s per sample under `never` (0.718 us
per defect), 18.61 s under `always` (0.611 us per defect); peak 1 257 / 1 261
MiB; same defect fraction (0.30452) in both. The local slope between 4.7e7 and
1e8 cells is **1.32 (`never`) and 1.31 (`always`)**, not lower than the
1.12 over the whole range. **The inference that the cost per defect flattens
once the run is DRAM-bound is not supported**: it keeps rising, and faster. Two
samples, one pass, so this is an indication, not a slope with an error bar.

### aarch64

`prfm` is emitted. The `arch` stage cross-compiled the library
(`cargo build --release -p frenkel --lib --target aarch64-unknown-linux-gnu`)
and disassembled it with `llvm-objdump`: **2 `prfm`** instructions in
`libfrenkel`, against **2 `prefetcht0`** in the same library on x86_64. The
x86_64 binary of the example has 16 `prefetcht0` (the figure of the #334
section); the library is where `run_sample_on` lives, so the like-for-like
count is 2 and 2. The `branches` `asm!` path is therefore not a no-op fallback
on aarch64.

**Not measured: the aarch64 slope.** No arm64 instance was available to the
study, which ran on x86_64 instance types only.

### Cost

Five Spot runs (the capability probe, the three-shard group, the `arch` run) on
`m7i.4xlarge` or `c7i.8xlarge`, 4 s + 600 s + 612 s + 212 s + 192 s of wall
clock: about 0.5 instance-hours, far under the 24-hour bound. All instances
were terminated at the end of each run.

### Conclusion on clause (a)

On a quiet dedicated host the slope is **1.122 +/- 0.001**, outside
1.00 +/- 0.05 by 0.072, and **THP `always` lowers it to 1.098**, still 0.048
outside. The growth in cost per defect is waiting on memory: about 39 % of it
is page walks (removable by huge pages, an OS setting) and most of the rest is
L2-miss stalls on L3 or DRAM; extra instructions explain under a fifth. The
cost per defect does not flatten at 1e8 cells. **The clause stays open and its
text is not edited**; it goes back to the operator with these numbers. No
detector change is proposed on this evidence. The open choices are the
operator's: keep the band and treat the remaining 0.048 as a memory-latency
floor of this algorithm on this hardware, restate the clause (the operator has
declined that twice), or fund the swap-table order, whose expected gain (about
0.03) is smaller than what remains.

### Reproducing this section

```text
# on a dedicated instance, one stage at a time, from a checkout of dd50fbc
# (the driver has since been removed from main)
sudo scripts/m10-study/run.sh timing
sudo scripts/m10-study/run.sh perf
sudo scripts/m10-study/run.sh big
sudo scripts/m10-study/run.sh arch
python3 -I docs/reports/data/m10-slope-study/slope.py     # slopes, per-defect cost, bit-identity
python3 -I docs/reports/data/m10-slope-study/perf.py      # counts per defect
```

## Percolation slope: per-part counters and the union-find chain (issue #317)

Operator ruling of 2026-11-10, on the preceding section's study: one targeted
follow-up measurement, on the same terms — a dedicated instance through
`repo-script`, **no change under `crates/*/src`**, the result returned to the
operator. The four items were per-part `perf stat` attribution, the union-find
`find` steps per defect, the 1e8-cell point with an error bar, and a
recommendation on huge pages. This section is that measurement. The raw outputs
and the three analysis scripts are in `docs/reports/data/m10-chain-study/`; the
driver is `scripts/m10-study/run.sh` (`perfparts`, `chain` and `bigrep` stages).
The driver and the `defects`, `part` and `chain` subcommands have since been
removed from `main`; they are available at commit `dd50fbc`.

### Why the parts needed a new subcommand

`perf stat` counts a whole process, and `breakdown` does its setup and then all
seven parts in one process, so no counter it could report is attributable to a
part. The example therefore gained `part`, which runs **one** part alone in its
process and gates the counters to the measured region: `perf stat --delay=-1`
starts them disabled and the program enables and disables them over a FIFO pair
(`--control`), so the defect order and the `run_sample` that precedes the
measured region are not counted.

Two checks say the gate did what it claims, rather than silently counting
nothing:

- The extra **`none`** part runs the same setup with an empty gated region. It
  reports **0.0000 to 0.08 cycles per defect** at every size and setting, against
  600 to 2100 for the real parts. A gate that never armed would have put every
  part at that floor.
- `perf`'s own counter-enabled time matches the program's measured seconds: 17.36
  and 17.63 s for the two event sets of `add` at 1e8 cells, against the program's
  own 0.5785 us x 3.0415e7 defects = 17.60 s.

Each run also prints `gated=yes|no`, and all 96 runs reported `yes`.

### Host and settings

| | |
|---|---|
| Instance type | `m7i.4xlarge` for all three stages, one stage per instance, each alone on its instance and run as root |
| CPU | Intel Xeon Platinum 8488C (Sapphire Rapids), 16 vCPUs = 8 cores x 2 threads, KVM guest |
| Caches | L1d 384 KiB, L2 16 MiB (both totals over 8 cores), **L3 105 MiB** (one instance) |
| DRAM | 61.8 GiB (`MemTotal` 64 771 520 kB) |
| Kernel | Linux 7.0.0-1014-aws |
| THP / `perf_event_paranoid` | `madvise` / 4 as found; set by the driver as root (both writable) |
| Toolchain | `rustc 1.99.0 (b940084d7 2026-09-28)`, release build, `-j8` |
| Code | `main` at `d075aa9` plus this section's example subcommands and driver stages; nothing under `crates/*/src` |
| Load | 1-min load average 0.7 to 2.5 at instance start (the build), 1.0 to 2.0 during the runs |

This is the same instance type, CPU and cache geometry as the preceding
section's study, so the two sets of numbers are directly comparable. Protocol
as throughout: `RAYON_NUM_THREADS=1`, `Face` rule, seed 1, one process per
lattice size. The per-part and chain stages use one sample per size (1.44e6,
1.30e7 and 3.04e7 defects, which is ample for a per-defect ratio); the 1e8 stage
uses three passes of several samples, below.

Sizes are 1e7 (`1000 x 1000 x 10`), 4.7e7 (`1000 x 1000 x 47`) and 1e8
(`1000 x 1000 x 100`) cells, as the ruling names.

### What the counters cannot resolve, again

`cache-references` and `cache-misses` were accepted by `perf` and then counted a
hard **0** with 100 % of the interval enabled, exactly as the L3 counters did in
the preceding section: they are not wired on this KVM guest. `LLC-load-misses`
is reported `<not supported>`. So **the split of a memory stall between L3 and
DRAM is still inferred and not measured.** The memory-stall figures below are
`cycle_activity.stalls_l2_miss` (cycles with no execution while an L2 miss is
outstanding) and the page-walk figures are
`dtlb_load_misses.walk_completed`; both counted cleanly.

### Item 1: the cost per defect, by part, with counters

Per defect, THP `never`, one sample per size. "union-find" is `hash-full` minus
`hash-lookup`: the same node map and the same inserts, with the unions and the
spanning test switched on — the split the #260 section already uses.

| part | cycles 1e7 | 4.7e7 | 1e8 | instructions 1e7 | 4.7e7 | 1e8 | L2-miss stalls 1e7 | 4.7e7 | 1e8 | page walks 1e7 | 4.7e7 | 1e8 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `order` | 695.9 | 848.5 | 945.6 | 895.6 | 887.2 | 877.0 | 49.3 | 180.8 | 273.4 | 0.134 | 1.294 | 1.804 |
| `add` (the library detector) | 623.6 | 1482.5 | 2096.5 | 1177.5 | 1203.0 | 1261.8 | 143.0 | 832.3 | 1353.0 | 1.185 | 6.717 | 8.541 |
| `nb` (neighbours only) | 127.1 | 120.2 | 119.2 | 725.3 | 726.8 | 726.9 | 0.0 | 0.1 | 0.0 | 0.000 | 0.000 | 0.000 |
| `hash-lookup` (node map) | 491.8 | 821.9 | 1089.8 | 1039.2 | 1049.0 | 1104.1 | 94.2 | 347.7 | 549.8 | 0.395 | 4.144 | 5.929 |
| `hash-full` | 617.4 | 1424.2 | 2003.6 | 1168.5 | 1190.9 | 1250.1 | 153.1 | 807.4 | 1288.5 | 1.141 | 6.629 | 8.602 |
| union-find (full - lookup) | 125.6 | 602.3 | 913.9 | 129.3 | 141.9 | 146.0 | 58.9 | 459.7 | 738.6 | 0.747 | 2.485 | 2.673 |

Four things follow, and the first is the answer the ruling asked for.

**The growth is stalls, not work.** `add` grows by **1 473 cycles per defect**
between 1e7 and 1e8 cells. Of that, **1 210 (82 %) is the growth in L2-miss
stall cycles** and **84 (6 %) is extra instructions**. Instructions per defect
move by 7 % across a tenfold lattice (1 177 to 1 262) while cycles rise by
3.4x. The algorithm does the same work per defect at every size; it waits
longer for memory. The same split holds under THP `always` (82 % stalls, 4 %
instructions).

**The stall share belongs mostly to the node map, the page-walk share entirely
to it and the union-find.** At 1e8 cells, of `add`'s 1 353 stall cycles, the node
map accounts for 550 and the union-find for 739. Of its 8.54 page walks per
defect, the node map takes 5.93 and the union-find 2.67; `order` adds a further
1.80, so one defect costs about **10.3 page walks** end to end.

**Neighbour enumeration is free.** `nb` is flat at 119 to 127 cycles per defect
with **zero** page walks and zero stalls, on 727 instructions — it is index
arithmetic on three small tables, and it does not grow. No locality work on the
lattice indexing can pay, because there is nothing there to pay for. This
retires, with a measurement, the remaining hope in approach 1 of the original
issue.

**The bench replica is a faithful stand-in for the library.** `hash-full` sits
within **1.0 to 4.4 %** of `add` under `never` (within 6.8 % under `always`), so
attributing `add`'s cost through the replica's parts is sound rather than
convenient.

### Item 2: the union-find chain does not lengthen

`chain` replays the same defect order through the bench-local detector and counts
the parent hops each `find` walks. The hops, the path-halving writes and the
union order are the replay's own, so counting changes nothing. Because a chain
length follows from the union order — which the defect order and the lattice
fix — and not from the node map, the counts must be identical on both node maps;
they are, to the last hop, at all three sizes, so this is measured rather than
argued.

| cells | defects | `find` calls per defect | hops per defect, mean | p99 | max | hops per `find`, mean | p99 | max |
|---|---|---|---|---|---|---|---|---|
| 1e7 | 1 440 267 | 3.2339 | **2.4671** | 6 | 13 | 0.7629 | 1 | 2 |
| 4.7e7 | 13 026 261 | 3.7347 | **2.6923** | 7 | 17 | 0.7209 | 1 | 3 |
| 1e8 | 30 415 158 | 3.8576 | **2.7904** | 8 | 20 | 0.7234 | 1 | 4 |

The chains are short and they stay short. Over a tenfold lattice the mean hops
per defect rise by **13 %** (2.47 to 2.79) and the p99 by two hops (6 to 8);
hops per `find` call are flat at about 0.72, and the median `find` walks either
zero or one hop. What little growth there is comes from more `find` calls per
defect (3.23 to 3.86), which is the rising defect fraction (0.144, 0.277, 0.304)
putting more already-defective neighbours around each new defect — more unions,
not deeper trees. Path halving is doing its job.

Set beside item 1, this is decisive:

| | 1e7 | 4.7e7 | 1e8 | growth |
|---|---|---|---|---|
| union-find cycles per defect | 125.6 | 602.3 | 913.9 | **7.3x** |
| hops per defect (measured) | 2.4671 | 2.6923 | 2.7904 | 1.13x |
| **cycles per hop** | **50.9** | **223.7** | **327.5** | **6.4x** |

The union-find's cost grows 7.3x while the pointer chasing it does grows 13 %.
**Essentially all of it is the latency of one hop**, which rises 6.4x as the
`parent` array outgrows the caches. Under THP `always` the same figures are 48.2,
181.3 and 262.0 cycles per hop — lower, and still a 5.4x rise. Shortening the
chains cannot help: at 0.72 hops per `find` there is almost nothing left to
shorten. Only moving the hops to nearer memory, or making fewer of them, could.

### Item 3: the 1e8 point with an error bar

Three passes under each THP setting, with 4.7e7 cells measured **inside the same
pass** as 1e8, so the local slope between them never spans two passes. 3 samples
at 4.7e7 and 2 at 1e8 per pass. Both slope measures of the preceding sections are
reported: against defects at breakdown, and `1 + ln(cost-per-defect ratio) /
ln(cells ratio)`.

| THP | pass | s per sample, 4.7e7 | s per sample, 1e8 | us/defect, 4.7e7 | us/defect, 1e8 | slope (defects) | slope (cells) |
|---|---|---|---|---|---|---|---|
| `never` | 1 | 7.5215 | 20.8987 | 0.5744 | 0.6863 | 1.2108 | 1.2356 |
| `never` | 2 | 7.9554 | 22.0571 | 0.6076 | 0.7243 | 1.2082 | 1.2328 |
| `never` | 3 | 7.6675 | 20.6480 | 0.5856 | 0.6781 | 1.1737 | 1.1942 |
| `always` | 1 | 6.5596 | 18.4151 | 0.5010 | 0.6047 | 1.2230 | 1.2493 |
| `always` | 2 | 6.9694 | 17.8928 | 0.5323 | 0.5876 | 1.1171 | 1.1309 |
| `always` | 3 | 6.6329 | 17.2094 | 0.5066 | 0.5651 | 1.1296 | 1.1449 |

Local slope, 4.7e7 to 1e8 cells, mean over the three passes:

| THP | against defects | against cells |
|---|---|---|
| `never` | **1.198 +/- 0.021** | 1.221 +/- 0.023 |
| `always` | **1.157 +/- 0.058** | 1.175 +/- 0.065 |

**This corrects the preceding section.** That study put the local slope at 1.32
(`never`) and 1.31 (`always`) from two samples in a single pass, and read it as
the cost per defect rising *faster* at the top end. With three passes the figure
is **1.198 +/- 0.021**, about 0.12 lower, and the earlier number lies outside
the spread of these six passes. The conclusion survives in weakened form: the
local slope is still above the whole-range 1.122, so the cost per defect does
keep rising and does not flatten once the run is DRAM-bound — but by
appreciably less than 1.32 implied. A single-pass two-sample point was not a
sound basis for the comparison, which is why the ruling asked for this one.

`always` is the noisier of the two (+/- 0.058) because its first pass is also
its coldest: `thp_fault_alloc` in `/proc/vmstat` goes from 0 to 3 608 during
pass 1 and the 1e8 time falls from 18.42 s to 17.89 and 17.21 s over the three
passes, as the huge-page pool warms. The `never` passes show no such trend.

Results are unchanged by any of it: the defect fraction is **0.27859 at 4.7e7
and 0.30452 at 1e8 in all six runs**, identical to five decimal places across
both THP settings and all three passes. Peak resident set is 624 to 625 MiB at
4.7e7 and 1 257 MiB (`never`) / 1 260 MiB (`always`) at 1e8, well inside the
memory budget of `docs/design/m10-events.md`.

### Item 4: huge pages are the recommended configuration

THP `always` is worth having, it costs nothing, and it changes no result.

| | 4.7e7 cells | 1e8 cells |
|---|---|---|
| `never`, s per sample | 7.7148 +/- 0.2208 | 21.2013 +/- 0.7517 |
| `always`, s per sample | 6.7206 +/- 0.2185 | 17.8391 +/- 0.6046 |
| `always` is faster by | **12.9 %** | **15.9 %** |

The counters say why. At 1e8 cells `always` removes **7.05 of `add`'s 8.54 page
walks per defect** (83 %) and saves 353 cycles per defect, about 50 cycles per
walk removed — and 16.9 % of the part's cycles. The effect is concentrated
exactly where item 1 found the walks: the node map's walks fall from 5.93 to
0.001 per defect and the union-find's from 2.67 to 1.36.

It is an operating-system setting, applied to whole-process address space; the
defect fractions above are identical with it on and off, so **results are
bit-identical by construction**. The recommendation is recorded for users in
[`../usage.md`](../usage.md), "Large lattices: huge pages".

### Cost

Four Spot runs on `m7i.4xlarge`: the capability probe (17 s), `perfparts`
(870 s), `chain` (233 s) and `bigrep` (499 s) — about **0.45 instance-hours**,
inside the ruling's expectation of about one and far under its stop-at-six
bound. A fifth shard was refused at launch (the heavy slice's 64-vCPU budget was
full) and was resubmitted as its own group rather than run locally. Every
instance was terminated at the end of its job.

### Conclusion on clause (a)

The four items are measured. Nothing under `crates/*/src` changed and no
detector change is proposed on this evidence.

What the follow-up establishes:

- **The remaining gap is memory latency, and it is not an algorithmic
  inefficiency anyone has yet found a handle on.** Per defect the detector
  executes a near-constant number of instructions (+7 % over a tenfold lattice)
  and walks a near-constant number of union-find hops (+13 %). Its cycles rise
  3.4x, and 82 % of that rise is stall cycles on L2 misses.
- **Two of the three original approaches are now closed by measurement rather
  than by argument.** Neighbour enumeration and lattice indexing (approach 1)
  cost 119 cycles per defect, flat, with zero page walks — there is nothing
  there to win. Union-find chain shortening (approach 3) cannot pay either, at
  0.72 hops per `find` call.
- **The 1.32 local slope of the preceding section was an artefact of two samples
  in one pass**; the measured figure is 1.198 +/- 0.021. The cost per defect
  still does not flatten at 1e8 cells.
- **Huge pages are worth 12.9 to 15.9 % of wall clock** at these sizes, free and
  result-preserving, and the preceding section's quiet-host slope of 1.098 under
  `always` against 1.122 under `never` is consistent with that.

Clause (a) asks for 1.00 +/- 0.05. The best measured whole-range figure remains
the preceding section's **1.098** (THP `always`), 0.048 outside the band, and
this study found no part of the cost that a layout or chain-length change could
take out: what is left is the per-hop latency of a working set several times the
L3, on hardware. **The clause stays open, its text is not edited, and it returns
to the operator with these numbers.** The choices remain the operator's — keep
the band and treat the residue as this algorithm's memory-latency floor on this
hardware, restate the clause (declined twice), or fund a change that reduces the
*number* of far accesses per defect rather than their cost, which is the only
lever these counters leave.

### Reproducing this section

```text
# on a dedicated instance, one stage at a time, from a checkout of dd50fbc
# (the driver and subcommands have since been removed from main)
sudo scripts/m10-study/probe.sh                # includes the --control gate check
sudo scripts/m10-study/run.sh perfparts
sudo scripts/m10-study/run.sh chain
sudo scripts/m10-study/run.sh bigrep
python3 -I docs/reports/data/m10-chain-study/perfparts.py    # raw per-part counter tables
python3 -I docs/reports/data/m10-chain-study/attribution.py  # every derived number above
python3 -I docs/reports/data/m10-chain-study/bigslope.py     # the 1e8 slopes and the THP A/B
```

The subcommands the stages drive are `m10_percolation_sweep defects`, `part` and
`chain`; `part` and `chain` take the per-sample defect counts so they need not
run a full sample first, and the parts that reach breakdown assert the count
they are handed, so a stale number fails the run rather than quietly shortening
the order.

# Roadmap

frenkel is built **physics-first**. The stochastic percolation core comes
first, because every later model either feeds it (defect-generation kinetics,
local fields) or reads its result (conduction and damage at the breakdown
spot). Analytic models enter as reduced-order checks on the core, not as the
core itself.

Each milestone ends in something testable against published physics. Work is
filed as issues titled with the milestone tag (`M1: …`). This page is the
tracker: when a milestone's done-when holds, mark it done here in the PR
that completes it.

## M0 — Foundations

The tree every later milestone builds on.

- Cargo workspace: a `frenkel` library crate and a `frenkel-cli` binary.
  `#![forbid(unsafe_code)]`, a pinned MSRV, and a CHANGELOG.
- CI: fmt, pinned clippy, test, doc, `cargo deny` (licenses and sources), and
  a clean-room job that fails on copyleft notices or third-party simulator
  output headers. Vendored tool trees (`.loom`, `.claude`, `.codex`,
  `.agents`) are excluded from lint.
- Counter-based random streams keyed on (seed, index), taken from the sibling
  engine `lindhard` by a pinned reference rather than written again.
- A parameter type that carries value, unit, source and uncertainty, with an
  `assumed` flag, plus `docs/data-provenance.md` and `docs/architecture.md`.
- The physical-constants module (`k_B`, `q`, `ħ`, `m0`, `ε0`), wrapping
  `lindhard::constants` as parameters with source and uncertainty, built once
  here (`docs/design/m0-constants.md`).

**Done when:** CI is green on an empty-but-real library, the determinism
helper is wired in, and the provenance and architecture docs exist.

## M1 — Percolation core

The cell-based percolation model of oxide breakdown.

- An oxide as a lattice of cells of size `a0` over area `A` and thickness
  `t_ox`. Defects are generated at random, and a breakdown is the first
  defect cluster that connects the two electrodes (union-find over neighbour
  cells).
- Per-sample critical defect density `N_BD`, and from many samples its
  distribution.
- Weibull statistics: maximum-likelihood fit of the slope β and scale, with
  confidence bounds, Weibull-plot output, and area scaling under the Poisson
  (weakest-link) assumption.
- Determinism: bit-identical results on 1, 2 and 8 threads.

**Done when:** the simulated β against `t_ox/a0` reproduces the published
analytic cell-based model (Suñé 2001) within statistical error, and agrees
with the measured trend cited in `docs/data-provenance.md`.

**Status (issue #7):** validated against the column-spanning model derived in
`docs/validation/percolation.md` (bounds and identities hold at every sweep
point; slope departures explained or listed as open) and against the measured
β(t_ox) trend (implied `a0` 0.20–4.4 nm with sourced `m`). Not marked done:
Suñé 2001 is still [unchecked], so agreement with it cannot be claimed.

## M2 — Defect-generation kinetics and TDDB

From a defect density to a time.

- One interface for generation-rate laws, with implementations of the
  published models: the thermochemical E model, the 1/E (anode hole
  injection) model, and power-law voltage acceleration, each with its
  temperature dependence.
- Time integration of generation under constant-voltage and ramped stress
  (kinetic Monte Carlo or Poisson time-stepping, chosen in a design note).
  Constant-current stress is added in M4, which owns the current-to-voltage
  solve.
- Outputs: `t_BD` and `Q_BD` distributions, and extrapolation from stress to
  use conditions, with each model's assumptions stated.

**Done when:** each rate law reproduces its paper's published acceleration
behaviour, and a model comparison shows where the laws diverge on
extrapolation.

## M3 — Field maps

Local field drives local generation.

- 1-D multilayer stacks (for example an interlayer plus a high-k film)
  solved analytically, giving the field in each layer.
- 2-D/3-D electrostatics for device geometries, taken from the sibling engine
  `geode-fem` by a pinned reference. The first step is a fitness check of
  geode-fem for electrostatics, written up with a gap list. Building a
  second field solver is a written decision, never a default. The fitness
  check is written up in [`docs/design/m3-fields.md`](design/m3-fields.md).
- Coupling: each cell's generation rate reads its local field, so field
  enhancement at edges and corners localises breakdown. Trapped-charge
  feedback on the field is an optional self-consistent loop.

**Done when:** a stack solution matches the analytic result, and a geometry
with an edge shows breakdown statistics shifted toward the enhanced-field
region by the amount the field ratio and the rate law predict.

## M4 — Conduction

Current before and after breakdown.

- Pre-breakdown leakage: Fowler–Nordheim and direct tunnelling, Poole–Frenkel
  emission, and trap-assisted tunnelling through generated defects
  (stress-induced leakage current).
- Post-breakdown conduction of the broken spot: the quantum point contact
  model, and the soft and hard breakdown regimes.
- I–V output for a stack before, during and after breakdown.

**Done when:** each mechanism reproduces its published characteristic, and a
stressed sample shows leakage rising with defect density and a step at
breakdown.

## M5 — Electro-thermal damage

What the breakdown spot does next.

- Joule heating of the conducting path, with heat flow into the surrounding
  film and electrodes.
- Progressive breakdown: growth of the spot with time, temperature and
  current, and the transition from soft to hard breakdown.
- Compliance dependence: how the limiting current during breakdown sets the
  final spot resistance.

**Done when:** the growth rate and final resistance against compliance
current follow the published trends, with every parameter's source stated.

## M6 — Interfaces, validation and release

frenkel as a tool others can run.

- A CLI driven by a TOML input file, with JSON/CSV output.
- Python bindings.
- A validation suite against published measured data, each dataset with a
  provenance row, plus oracle comparisons that commit summary metrics only.
- User documentation and a release workflow (releases are cut by the
  operator).

**Done when:** a user can install frenkel, run each milestone's example from
the docs, and get the validation report.

## M7 — Field-driven growth of the breakdown path

Where the damage goes after the first connection. M6's release does not wait
on this milestone; it builds on M0, M1, M3 and the conducting-path solve, and
reaches the CLI through an input-schema addition once it lands. Decisions are
in [`docs/design/m7-growth.md`](design/m7-growth.md).

- Step-by-step growth of the broken region on the cell lattice, with growth
  probability proportional to `E^η` at the boundary cells (dielectric
  breakdown model, Niemeyer, Pietronero and Wiesmann 1984).
- An optional threshold field and finite channel conductivity (Wiesmann and
  Zeller 1986), as a per-cell coefficient on the same lattice stencil solver.
- The field is re-solved after every growth step, by a lattice stencil solver
  in frenkel scoped to this loop (a written decision in the design note).
- Stopping on contact with any conductor, or on a set energy, charge or step
  count. Records per run: which conductors the path connects, its resistance,
  and the step at which each contact formed.
- Monte Carlo over seeds gives the probability of each contact outcome for a
  geometry and bias schedule, bit-identical across thread counts.

**Done when:** the growth reproduces the published fractal dimension of the
η = 1 model in 2-D (about 1.7; to be re-checked against the primary paper)
within statistical error, and a three-conductor case shows contact
probabilities shifting with the bias of the third conductor.

**Status (issue #64):** the statistics layer (`dbm_stats`, bit-identical on
1, 2 and 8 threads) and both checks are in place, with numbers in
[`reports/m7-dbm-statistics.md`](reports/m7-dbm-statistics.md). The
three-conductor sweep meets its monotone criterion; the floating third
conductor is unavailable, because the lattice stencil has no floating
constraint. The fractal dimension does **not** yet agree. Against the 2-D
DLA value 1.712 ± 0.002 (Somfai, Ball, DeVita and Sander 2003, [read]; the
Niemeyer, Pietronero and Wiesmann value stays [abstract]), clusters of up to
1000 cells give `D = 1.752 ± 0.010`, about 4 standard errors high. Not
marked done until that is resolved (#188).

**Decision (issue #188): the dimension criterion, restated.** The
reference 1.712 is an asymptotic value. A cluster of at most 1000 cells
has an effective dimension that drifts with size, so the full-window value
is not compared with it directly. Instead:

- **Criterion.** Extrapolate the local dimensions of the full case with
  `D(N) = D_inf + a N^-x` at the published exponent `x = 0.33` (Ball,
  Bowler, Sander and Somfai 2002, [read]). `D_inf` must meet #64's rule
  `|D_inf - D_DLA| <= 2 sqrt(SE^2 + sigma^2)`.
- **Also reported, not a pass condition.** The full-window value is
  reported as an effective dimension. Next to it the report gives the
  value that off-lattice DLA gives for the same estimator and masses, from
  the published correction-to-scaling fits (Somfai, Ball, Bowler and
  Sander 2003, [read]).
- **Why.** No read source gives a lattice value at these sizes (report
  section 3.1). The asymptotic dimension is the quantity "the published
  fractal dimension" names.

**Result.** `D_inf = 1.723 ± 0.046` is consistent with 1.712 within its
uncertainty. That uncertainty is too large to tell 1.712 from 1.752, so
**agreement is not demonstrated**. The value also depends on fixing `x` at
DLA's 0.33; with `x` free it is undetermined. The effective dimension 1.752
stands 0.04 above the matched off-lattice expectation 1.713, a 4-standard-error
excess at equal size. It is real and specific to the lattice model at these
sizes; the fit window, the rim and the lattice anisotropy are not its cause,
and the gap itself is unexplained. **M7 stays open pending #192.**

**Limit of the check.** At 64 runs the extrapolation cannot tell 1.712
from 1.752, so it shows consistency, not agreement to the reference's
precision. A test that could tell them apart needs about 20 times the
runs. #192 did the cheap steps: no read square-lattice source gives `D` at
these sizes, and a bond-counting growth weight screened on 32 runs of 100
cells does not move the model towards DLA (report section 3.2). The 20-fold
run needs an operator-approved compute budget and is a separate issue; M7
waits on it.

**Status (issue #188): open.** The three-conductor sweep meets its
criterion. The dimension criterion is restated but not shown to hold, so M7
stays open until #192 resolves it. The floating third conductor stays
unavailable, as recorded above.

## M8 — Multilayer stacks

Breakdown statistics of a stack whose layers fail on their own lattices.
Decisions are in [`docs/design/m8-stacks.md`](design/m8-stacks.md).

- Each layer has its own lattice, cell size and field (from M3); a stack
  sample is the earliest breakdown over the layers, each layer drawing from
  its own random streams.
- The stack survival is the product of the layer survivals, checked against
  a closed form where one exists and against independent single-layer runs
  elsewhere.
- Later slices (open): material parameter sets for the layers, interface
  effects, and CLI exposure.

**Done when:** a two-layer stack Monte Carlo matches the product of the layer
survivals within statistical error, including the curvature of the Weibull
plot for unequal layer slopes, bit-identical across thread counts.

**Status (issue #212): first slice done.** `stack` composes `fields`,
`integrator` and `rng`; the checks above pass. Material parameter sets,
interface effects and the CLI remain open.

## Starting reading list

Verify each citation against the paper before citing it in code.

- R. Degraeve et al., "New insights in the relation between electron trap
  generation and the statistical properties of oxide breakdown," *IEEE Trans.
  Electron Devices* 45(4), 904 (1998).
- J. H. Stathis, "Percolation models for gate oxide breakdown," *J. Appl.
  Phys.* 86, 5757 (1999).
- J. Suñé, "New physics-based analytic approach to the thin-oxide breakdown
  statistics," *IEEE Electron Device Lett.* 22(6), 296 (2001).
- J. W. McPherson and H. C. Mogul, "Underlying physics of the thermochemical
  E model in describing low-field time-dependent dielectric breakdown in SiO2
  thin films," *J. Appl. Phys.* 84, 1513 (1998).
- I. C. Chen, S. Holland and C. Hu, "Electrical breakdown in thin gate and
  tunneling oxides," *IEEE Trans. Electron Devices* 32(2), 413 (1985).
- E. Y. Wu and J. Suñé, "Power-law voltage acceleration: a key element for
  ultra-thin gate oxide reliability," *Microelectron. Reliab.* 45, 1809
  (2005).
- E. Miranda and J. Suñé, "Electron transport through broken down ultra-thin
  SiO2 layers in MOS devices," *Microelectron. Reliab.* 44, 1 (2004).
- S. Lombardo et al., "Dielectric breakdown mechanisms in gate oxides,"
  *J. Appl. Phys.* 98, 121301 (2005).
- J. Frenkel, "On pre-breakdown phenomena in insulators and electronic
  semi-conductors," *Phys. Rev.* 54, 647 (1938).
- D. T. Gillespie, "A general method for numerically simulating the
  stochastic time evolution of coupled chemical reactions," *J. Comput.
  Phys.* 22, 403 (1976).

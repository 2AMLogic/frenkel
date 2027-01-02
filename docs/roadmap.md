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

## Status as of 2026-12-30

frenkel is a clean-room Rust engine for simulating dielectric breakdown.
Status as of 2026-12-30, at [`ac65e9c2` on main](https://github.com/2AMLogic/frenkel/commit/ac65e9c26add3c8def4dd4b7e215f926a616f953).

### Where it stands

- **M0 and M8 are done.** The table below names the open clauses for M1–M7
  and M9–M11. The CLI and Python bindings both expose `run`, `sweep` and
  `validate` (#281, #370, #552). A fourth workspace crate, `frenkel-wasm`,
  runs the Rust library in the browser (PR #736).
- **Breakdown paths and populations.** Runs can follow field-driven growth
  to a conductor (#828), sample intrinsic and extrinsic failures in a film
  or planar stack (#829), and simulate lateral or vertical gaps (#859),
  including the √E and impact-damage laws (#863). Stacks can read a v1
  structure file (#878). A damage export can supply absorbed dose by layer
  (#865). For large integrator runs, `integrator.table = "quantiles"`
  writes breakdown-time quantiles and their rank error bound to
  `summary.json` without retaining the per-sample table (#697).
- **Stress and readout.** The pulsed integrator exposes the frequency term
  (#864). The separate recovery run reports lifetime relative to the duty
  identity (#887). A shunt-loaded supply line can drive the integrator
  (#883), the circuit can use the grown spot conductance to set the contact
  mode count (#857, #889), and a capacitor can discharge through a growing
  spot across pulses (#898).
- **Lifetime inference.** Runs compare rate laws by AIC and BIC (#899), fit
  two-mode Weibull mixtures (#882), and report voltage ratings (#877).
  Lifetime projection accepts censored data at several stress voltages
  (#830). It supports declared uncertainty at a single use voltage (#871)
  and duty-cycled use profiles under additive damage (#858, #870), including
  voltage limits for a target life (#872, #890). In the synthetic profile
  study, 35 of 36 cells with at least 30 mean failures met the 95 ± 2 %
  coverage criterion (#888). [Projection report](reports/m11-projection.md)

### Now

No milestone implementation issue is ready to build. The calibration
comparison (#343) awaits measured data tracked in #289. The leakage
comparison (#360) now has measured SiO2 and HfO2 curves; its
stress-induced-leakage part has the model side only. Takagi et al. 1999 plot measured
curves at stated fluences (1.15, 2 and 2.2 C/cm²), still to be digitized;
no read source gives an independent defect density, so that comparison can
test the voltage dependence but not the absolute magnitude.
The issue tracker governs this list. Remove completed entries when their
PR merges or at the next roadmap edit.

### Next

- Decide whether to investigate the unexplained equal-size excess in the
  M7 growth ensemble (#196).
- The operator decides when to cut the first `v*` tag and publish the
  resulting draft release. The workflow landed in PR #326 (#318).
  [Release procedure](release.md)

### Later

- **Calibrated `λ_ref` on measured data (M11 clause c, #343).** First: which
  read dataset lists per-device breakdown times? None in
  `docs/data-provenance.md` does. The 17 plotted `T_63` of Wu et al. 2002
  Fig. 4 are digitized and a restricted fit of the time scale reproduces the
  held-out points of one series within 0.14 decades
  ([`validation/sio2-calibration.md`](validation/sio2-calibration.md),
  2026-12-21); a per-device table, a second database and a lattice slope that
  meets a measured slope are still needed before any preset claims
  `time_calibrated`.
- **Leakage and trends in magnitude (M4 #360, M5).** Read measured I–V
  curves for SiO2 (Lo et al. 1997) and one HfO2 stack (Xu et al. 2002) are
  compared (#360). The SiO2 fit is 8.95 times the measurement at 0.55 V
  and within a factor of four elsewhere. Only one thickness spans four
  decades. The HfO2 stack is about 2 to 5 decades high. The next step is
  to digitize the stress-induced-leakage curve of Takagi et al. 1999
  (5.8 nm, 1.15 C/cm²) and compare its voltage dependence; the elastic
  channel's own slope depends on the assumed trap depth. Further work
  needs an independent defect density, a barrier and mass measured on
  the same high-k film as the curve, and a gate-oxide measurement at
  several compliance currents.
- **Trapped-charge feedback on the field (M3, M9).** The solver side is in
  place: the `geode-fem` pin of #816 reuses a factorization across solves
  (`ElectrostaticFactor`; upstream gap 3 of
  [`design/m3-fields.md`](design/m3-fields.md) is resolved). First now: the
  cost of the loop, the M10 case (b)/(c) cost with no cheap path
  ([`design/m9-trapped-charge.md`](design/m9-trapped-charge.md), section 3),
  and a source for the trapped sheet density. Out of scope under #285 until
  then.
- **A transfer-matrix direct-tunnelling channel (#936).** Warn about WKB
  transmission for the 1/2/1 nm mirror stack at ±2 V and prioritise it for
  this channel. The largest sampled absolute log transmission errors in
  its well occur inside the DT window, reaching 9.243 bare and 10.273
  with assumed image-force lowering. The 2/2/2 nm mirror at ±2 V, the SILC
  geometry at ±1 V and the split Al2O3 in Si3N4 at ±5.5 and ±8.8 V
  (1.6 eV split) also have wells. For those,
  no well energy in the DT window meets the tested exponent range [4, 14].
  The surveyed gate bilayers and graded films have no such interior well.
  [M4 §19](design/m4-conduction.md#19-well-intervals-and-transmission)
  gives the inputs and sampling limits. The error in integrated current
  remains open.
- **Dielectric between neighbouring conductors (#359, #374).** The presets,
  the cap-interface check and the low-field spread are in (#374,
  [`reports/m8-interconductor.md`](reports/m8-interconductor.md)), and so
  are its two rate laws (#372): the √E law from Chen et al. 2006 and
  Suzumura et al. 2006, the impact-damage law from Lloyd et al. 2006, all
  three read. First: a read dataset with the absolute `t_63` and the Weibull
  slope of one distribution, which the three papers do not give; the
  candidates are listed on #289.
- **Going public under MIT, and registry publishing.** First: an operator
  decision; #318 keeps a release to a tagged GitHub release until then.

### Blocked and waiting

- **Papers (#289).** The seventeen papers that the library held unread were
  read on 2026-12-06 (#702), with the notes on the issues that cite them:
  Suñé 2001, Stathis 1999 and Degraeve 1995 (M1), Chen, Holland and Hu 1985
  (M2's 1/E `t_BD` constant), Schuegraf and Hu 1994 (M2, M4), Linder 2000
  and Lombardo 2005 (M5), Niemeyer, Pietronero and Wiesmann 1984 and
  Vicente et al. 1998 (M7), Nasyrov and Gritsenko 2011 (M8), Rosenbaum 1993
  and Nafría et al. 1996 (M9 clause (c)), Nelson 1972 (M11), Wu et al. 2002
  (*IEEE Trans. Electron Devices* 49, 2244; #343), and the three low-k
  papers of #372. What the readings leave open: no read paper gives a
  thin-film table of breakdown times (#343, M11), a defect density measured
  independently of a stress-induced-leakage curve (#360; Lo et al. 1997, Zhu
  et al. 2002 and Xu et al. 2002 were read on 2027-01-02 and give the intact
  low-bias I–V, and the two papers of Takagi et al. 1999 give
  stress-induced curves at stated fluences but only a fitted density) or
  a measured `R(I_C)` (M5); clause (c) of M9 now waits on an operator
  decision and on Hwang and Lee 1992 (*IEEE Electron Device Lett.* 13, 485),
  the thin-oxide bipolar direction that Nafría et al. cite; and the Nelson
  table is read but is not transcribed until its reuse terms are settled.
  #372 was read on 2026-12-06 and recorded on #372. #683 (PR #684) read
  eleven papers on 2026-12-03, among them Linder 2001, Wu and Suñé 2005 and
  Wiesmann and Zeller 1986, and recorded on #289, #343 and #360 what is
  still missing. #289 (2026-11-29) lists the papers named here as already
  in the operator's library, to be read in rather than ordered. On
  2026-12-06, #374 added the low-k interconnect papers that could give one
  breakdown distribution with both its absolute 63.2 % time and its slope;
  the three that were read give one or the other.
  A person supplies the PDF;
  PDFs never enter the repo.
- **Operator decisions.** In addition to the release tag, the operator
  decides whether to reword M9 clause (c) for thin oxides (#259). Earlier
  decisions on #342, #344 and #534 are recorded on the closed issues.
- **Compute larger than a shared worker:** nothing waiting. #317 is closed
  as not planned under the operator's ruling of 2026-11-29 (see the M10 row
  below).

### Not planned

- Restating M10 clause (a) as a per-defect time: not accepted (2026-11-08).
  The swap-table defect order: declined (#317).
- crates.io or PyPI publishing before the repository is public (#318).
- Reference data computed by a closed or copyleft simulator, ever
  (`CONTRIBUTING.md`).
- Trapped-charge feedback is out of scope for now (#285).

## Status at a glance

"Partly" means at least one of the milestone's completion criteria is open.

| Milestone | Status | What is open |
|-----------|--------|--------------|
| M0 Foundations | **done** | — |
| M1 Percolation core | partly | At the largest sweep area, the two-layer slope intervals contain Suñé 2001 Eq. (9) under every rule, and Face passes all three Eq. (5) Weibit checks (#768, [`validation/percolation.md`](validation/percolation.md) § 11). Thicker lattices show Weibit departures. The magnitude at device area is open. A starting defect population is supported by the time-change and next-reaction paths (#398). |
| M2 Kinetics and TDDB | partly | 1/E law has a sourced field coefficient for `Q_BD` only (Chen 1986, [read]) and no `t_BD` `G`: Chen, Holland and Hu 1985 ([read], #702) gives one slope, for a 7.9 nm oxide, with no prefactor, Fowler–Nordheim `B` or temperature term; `λ_ref` is assumed for every law (calibration is M11); the √E and impact-damage laws are in, reproduce their papers (#372, [read]) and are in the [comparison report](reports/m2-model-comparison.md#4-inter-conductor-comparison-laws-sources-and-anchor) (#769), where the impact-damage row rests on the figure-fit constants of a simulation illustration and the 0.5 MV/cm use point is an extrapolation for both |
| M3 Field maps | partly | Edge clause holds (#210); trapped-charge feedback not built (out of scope, #285; its solver side, factorization reuse, is in the `geode-fem` pin since #816) |
| M4 Conduction | partly | Read data confirm the high-field Fowler–Nordheim form (#683). At low bias (#360), direct tunnelling predicts 8.95 times the measured current for 2.91 nm SiO₂ at 0.55 V. The other 146 SiO₂ points are within a factor of four with one fitted mass. The 4 nm HfO₂ / 1 nm SiO₂ stack is about 2 to 5 decades high with read HfO₂ parameters. Stress-induced leakage is not yet compared. The flat-band correction reproduces the direction of the stack polarity effect and underestimates its magnitude (#539). |
| M5 Electro-thermal damage | partly | Trends hold in direction; the magnitude is compared for one device and one stress condition (Linder 2001, `1.7 nm` NFET at `3.4 V`, readout `1.2 V`) and misses at four limits. The ohmic median exceeds P90 by `26x` to `408x` with no spread; the opt-in coupled spot law (#857) raises it further. At `30 mA` the median satisfies the sole constraint, `> 1 mA` ([`validation/m5-linder2001.md`](validation/m5-linder2001.md), #851, #857); Linder 2000 and Lombardo 2005 ([read], #702) give no resistance against the current limit; no source for other thicknesses, polarities or pulse widths |
| M6 Interfaces and release | partly | The versioned CLI, sweep manifests with resume and replay, Python bindings and validation report are available (#211, #364, #281, #370, #552). The operator's first release tag will build CLI binaries and wheels (#318). [User guide](usage.md) |
| M7 DBM growth | partly | Fractal dimension **discriminated and the criterion fails**: `D_inf = 1.740 ± 0.008` at 1300 runs excludes 1.712 and supports 1.752 (#196, report section 3.3); both lie within the `1.75 ± 0.02` that Niemeyer, Pietronero and Wiesmann 1984 simulate at `η = 1` ([read], #702); the equal-size excess is unexplained; continued stress of a broken spot across stress segments is one state with no reset at the boundary ([`design/m7-continued-stress.md`](design/m7-continued-stress.md), #345) |
| M8 Stacks and materials | **done** | Clauses (a) (#212), (b) (#283) and (c) (#240, qualitative) hold. The CLI exposes the field solve in `[stack]` (#216) and weakest-link simulation in `[stack_mc]` (#241). Both accept a v1 structure file (#878). |
| M9 Stress realism | partly | Clauses (a) and (b) hold (#213, #235); clause (c) open: Rosenbaum 1993 and Nafría 1996 are [read] (#702), and their direction belongs to oxides of 8.5 nm and thicker above a knee frequency, while for oxides below 6 nm they cite the opposite (Hwang and Lee 1992, unread), so rewording clause (c) for thin oxides is an operator decision (#259); recovery alone shortens lifetime and bipolar is shorter under McPherson 2023 Eq. (11) as printed (#259); stress schedules gain repeats, per-segment temperature and failure by segment (#341, `docs/design/m9-schedule.md`) |
| M10 Scale and performance | partly | Baseline measured (#214); operator ruling 2026-11-08 keeps clause (a) at 1.00 ± 0.05 and the proposed restatement is not accepted; sparse neighbour prefetch landed in the library for lattices of 4e6 cells or more (#334, `branches` dependency): whole-sample slope 1e5 to 4.7e7 cells 1.123 and 1.145 against 1.180 and 1.196 before, no size slower, clause (a) still open; state-dependent per-cell hazards O(K) per event by default; composition–rejection over static temperature bins decided (`docs/design/m10-events.md`, #238) and built as an opt-in (#243): within 20 % of its 1e3 cost to 1e6 cells, 1.8–2.0× at 1e7; memory 2–3× estimate (#239); clause (d) holds (#551): `stats::streaming_quantile` is built and checked against an exact sort; clause (a) has no tuning step left: after the measurement studies of #317 (PR #340, PR #573; [`reports/m10-baseline.md`](reports/m10-baseline.md)) the operator ruled on 2026-11-29 that the 1.00 ± 0.05 band stays and the remaining 0.048 is accepted as this algorithm's memory-latency floor on this hardware, and #317 is closed as not planned |
| M11 Calibration and inference | partly | Clause (a) holds on cells with ≥ 30 failures (#215); small-sample shortfall (#237); clause (b) met on synthetic data (#236); calibration (c) open, first slice on synthetic data (#261) and a restricted fit on the digitized Fig. 4 of Wu et al. 2002, held-out within 0.14 decades ([`validation/sio2-calibration.md`](validation/sio2-calibration.md), #343); parameter uncertainty of the low-tail result in, reported apart from the sampling interval (#404, [`reports/m11-parameter-uncertainty.md`](reports/m11-parameter-uncertainty.md)) |

**Order.** M6 starts now on the modules that are stable (M1, M2, M4) and
grows with each milestone. M8, M9 and M10 can proceed in any order. M11
can start at once, except for its Bayesian clause (c), which needs M10.
Each arrow below reads "builds on":

```
M8  ──▶ M1, M2, M3   (per-layer percolation, rate laws, stack fields)
M9  ──▶ M2           (stress schedules, recovery)
M10 ──▶ M1, M2       (percolation and integrator at design size)
M11 ──▶ M1, M2       (Weibull fits, rate laws to select between)
M11(c) ──▶ M10       (a sampler needs fast Monte Carlo samples)
```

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

**Status: done.** CI runs fmt, clippy, test, doc, msrv, deny and
clean-room (`.github/workflows/ci.yml`); the determinism helper is
`crates/frenkel/src/testing.rs`; `docs/data-provenance.md` (guarded by
`crates/frenkel/tests/provenance_table.rs`) and `docs/architecture.md` exist.
CI enforces the `Parameter::assumed` constructor (#536, #541). Decisions
on blocks shared with sibling engines are recorded in the
[shared-block design](design/shared-blocks.md) (#532).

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
β(t_ox) trend (implied `a0` 0.20–4.4 nm with sourced `m`). Not marked done.
Suñé 2001 is [read] since #702 (2026-12-06). It builds the column model
(Sec. II, pp. 296–297: cubic cells of edge `a0`, and "breakdown takes place
when all the cells in one column are defective"), with Eqs. (3)–(5) for the
device distribution and its Weibit and Eq. (9), `β = α t_ox/a0`. It fits
that model to the measured Weibull slopes of Wu, Stathis and Han 2000 with
`a0 = 2.34 nm` at `α = 1` (`1.17 nm` at `α = 0.5`) and an interfacial
thickness `t_int = 1.23 nm` (Fig. 2, p. 297), and states that oxides of about
one defect in thickness "remain an open problem" (p. 298). The comparison
the done-when names, simulated β against `t_ox/a0` and against Suñé's
Eqs. (3)–(5) and Eq. (9) at those two parameter sets, is run (#768,
`docs/validation/percolation.md`, section 11), with the sweep lattice as the
paper's lattice (`t_ox = n a0`, `A = M a0²`) and the slope on its charge
axis (`α β_N` against `α n`). At the largest sweep area (`M` = 4096), the
95 % intervals contain Eq. (9) at `n` = 2 under every rule, at `n` = 3, 4
and 6–9 under FaceEdge, and at `n` = 3 under FaceEdgeCorner. The Eq. (5)
Weibit is compatible at all three inspected counts under Face at `n` = 2
and at the 10 % count under Face at `n` = 3. Lateral paths affect slopes
and scale. The exact fixed-count reference changes some decisions at
sides 4 and 8. From side 16 on, all three references give the same
decision at every inspected count. M1 remains partly done while the
magnitude at device area remains open.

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

**Status: partly.** The thermochemical E, power-law and hydrogen-release
laws reproduce their papers' behaviour, and the comparison is in
[`reports/m2-model-comparison.md`](reports/m2-model-comparison.md) with
use-condition ratios in [`reports/m2-rating.md`](reports/m2-rating.md).
The hydrogen-release law reports which yield branch each layer uses. Its
3.5–6.5 eV branch comes from one figure in Suñé and Wu 2004 (#473, #475).
The stack can also model carrier energy loss using an assumed length per
layer (#476). [High-energy yield report](reports/m2-hydrogen-release-high-energy.md)

The voltage rating and its declared parameter uncertainty run from
`frenkel-cli` and the Python bindings as `[rating]` (#877), at the anchor's
2.67 nm and 413.15 K only.
Open: the 1/E law has a sourced field coefficient for hole generation
and `Q_BD` (H = 78 MV/cm over 7.4 to 14.2 MV/cm, Chen, Holland and Hu 1986,
[read]), but no `t_BD` constant `G`: the 1985 paper is [read] (#702) and
gives the 1/E slope for one oxide only, "approximately 140 decades per
centimeter per megavolt for the 7.9 nm oxide" (abstract, p. 413), with no
prefactor, Fowler–Nordheim `B` or temperature term, and `G` also needs the
Fowler–Nordheim current; Wu and Suñé 2005 is [read] (#683), `λ_ref` is `assumed`
for every law, so absolute `t_BD` is uncalibrated (M11).
The √E and impact-damage laws for the dielectric between neighbouring
conductors (#372) reproduce their papers' field dependence: Chen et al.
2006 Figs. 3 and 4, Suzumura et al. 2006 Figs. 7 and 11, and the Impact
Model curve of Lloyd et al. 2006 Fig. 3, all [read]. They are in the
comparison report since #769
([`reports/m2-model-comparison.md`](reports/m2-model-comparison.md),
section 4): at 5.0 to 0.5 MV/cm and 150 °C, the point of the low-field
comparison of #374, with the E model and 1/E anchored to the √E law's slope
at the stress field, the order is E < √E < impact damage < 1/E (9.9, 15.0,
33.2 and 98.5 decades). The √E row is Chen's Fig. 3 fit inside its measured
range at the stress field; the impact-damage row rests on the figure-fit
constants of Lloyd et al.'s simulation illustration, which the paper does
not state; the use field is below both source ranges and is flagged as an
extrapolation, and neither comparator has low-k empirical bounds. Their
constants for dense SiCOH between Cu lines are assembled in #374
([`reports/m8-interconductor.md`](reports/m8-interconductor.md)), which
compares them with what the read papers give and reports their low-field
spread.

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
region by the amount the field ratio and the rate law predict. The second
clause is met for a power-law stub on a stepped geometry
([`reports/m3-edge-localisation.md`](reports/m3-edge-localisation.md)).

**Status: partly.** The stack clause holds (`crates/frenkel/src/fields.rs`
closed-form tests,
`crates/frenkel/tests/fieldmap.rs::two_layers_agree_with_the_1d_stack`), and
per-cell field weights drive generation
(`crates/frenkel/tests/integrator_fields.rs`). The edge clause holds
(#210, [`reports/m3-edge-localisation.md`](reports/m3-edge-localisation.md)):
on a stepped map the fraction of first defects in the enhanced region,
0.8093 with 95 % interval [0.7968, 0.8211], contains the predicted 0.8190
for `n` = 6 and rejects `n` = 3 and 9, bit-identical on 1, 2 and 8
threads. A 3-D crossed-strip geometry (two strips over a thin film, sharp to
rounded edges, fully and partly stressed) is mapped through
`fieldmap::crossed_strips` on the same `multi_electrode_map`
(#347, [`reports/m3-crossed-strips.md`](reports/m3-crossed-strips.md)).
Open: trapped-charge feedback is not built. It no longer waits on geode-fem:
the pin of #816 reuses a factorization across solves (upstream gap #3 in
[`design/m3-fields.md`](design/m3-fields.md), resolved). What keeps it out is
scope (#285) and the cost of the loop. The design question, scaling and cost
are in [`design/m9-trapped-charge.md`](design/m9-trapped-charge.md).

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

**Status: partly.** The stressed-sample clause holds
(`crates/frenkel/tests/conduction_stack.rs`,
`crates/frenkel/tests/conduction_silc.rs`), and soft, progressive and hard
regimes are classified (`crates/frenkel/src/growth.rs`). Lenzlinger and Snow
1969 confirm the high-field Fowler–Nordheim form in thick SiO₂ (#683).
For low-bias leakage (#360), only the 2.91 nm SiO₂ curve of Lo et al. 1997
spans four decades (4.24). Direct tunnelling with one fitted mass predicts
8.95 times the measured current at 0.55 V and stays within a factor of four
at the other 146 points across four thicknesses. It is about 2 to 5 decades
above Xu et al. 2002 for a 4 nm HfO₂ / 1 nm SiO₂ stack, whose polarity and
temperature dependence it does not reproduce.
Stress-induced leakage at a stated stress is not yet compared (#360).
Distinguishing Poole–Frenkel from trap-assisted current and choosing the
contact-to-ohmic cut-off also need evidence (#360).
[Leakage validation](validation/conduction-leakage.md)

Stack I–V includes holes, signed potential steps at interfaces and a
semiconductor electrode with electron and hole supply (#470–#472, #474,
#510–#520). The built-in field is the uncharged solve at −V_fb (#538).
In the repeat of the Casperson comparison, correcting the flat-band shift
restores the observed direction of the slope ratio. The calculated ratios
are 1.09–1.66 against measured values of 5.2 and 5.4 (#539, #544).
[Polarity comparison](validation/polarity-stack-data.md#repeat-under-the-two-open-explanations-460)

The adaptive direct-tunnelling window cost about 1.4 times the single-window
integral on both converged fixtures (#524, PR #581). The timing example was
retired after the measurement (#853).

External network of the stress (#346): `frenkel::network` solves a driven
line with leaking and broken-down shunts and returns the voltage delivered to
the sample, and the largest number of shunts for a target delivered fraction
(`crates/frenkel/tests/network_closed_form.rs`,
`crates/frenkel/examples/m4_network_breakdown_time.rs`). The CLI and Python
entry points expose it as `[network]` (#883,
[`design/m6-cli.md`](design/m6-cli.md)); it is separate from the `[circuit]`
section.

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

**Status: partly.** `crates/frenkel/tests/m5_published_trends.rs` holds the direction of
each trend (Palumbo 2014, [read]). The magnitude is compared for the one
measured case ([`validation/m5-linder2001.md`](validation/m5-linder2001.md),
#851), with the model unchanged: an ohmic spot under the growth law and stop
of every M5 test, driven by an ideal clamp at the PFET's effective limit.
For the `1.7 nm` NFET in Linder 2001 Fig. 6, the simulated median leakage
at `1.2 V` exceeds P90 by `26x` to `408x` at the four two-sided limits.
At `30 mA` the median of `45.00 A` satisfies the strict lower bound of
`1 mA`. The table gives no upper endpoint there. Over the four ranges the
simulated slope is `1.81` decades per decade against `1.52` for the
measured midpoints. The offset is `2.3` to `3.0` decades and the ensemble
has no spread (`P10 = P90`). The assumed ohmic engagement conductance gives a
zero-growth read current of `0.48` of the limit, above all four P90
values. No single sensitivity variant brings a median into a measured range.
Scope: one device, one stress voltage, one read bias; other thicknesses, polarities and pulse widths
have no source. The spot law that couples a non-linear contact to the grown
conductance is an opt-in since #857 ([`design/m5-coupled-spot.md`](design/m5-coupled-spot.md):
below the cut-off the contact's mode count follows the grown conductance, so
its zero-bias conductance is `G_BD`); rerun with it, with the example's
`0.1 eV` barrier, the median is `1.4x` to `3.5x` higher, because an ideal
clamp leaves the spot nearly ohmic where it stops and the contact is
supra-ohmic at the read (section 6b of the same report). Still open: a
sourced barrier for the spot, a source of spread,
growth rate against compliance current (no test), and most inputs are
`assumed`. Linder 2000
([read], #702) adds only a leakage-against-limit trend for one `17 Å` oxide
at a `1.5 V` read, "nearly linearly related to the current limit", with no
resistance in ohms and no stress voltage, area or temperature, and the
Lombardo 2005 review ([read], #702) gives no `R(I_C)` either. Ensemble quantiles, regime
fractions and the broken-spot I–V read-out are in (#351); the example's spread
is zero and the done-when check is written up in the same note. The lattice
heat solve of #60 was re-argued at the `geode-fem` pin bump (#816): the pin
exports a steady heat-conduction solve on a tetrahedral mesh, and the
per-cell lattice solve stays (`design/m5-thermal.md`, section 3).

## M6 — Interfaces, validation and release

frenkel as a tool others can run.

- A CLI driven by a TOML input file, with JSON/CSV output.
  First slice (#211): `frenkel-cli run` with the versioned input schema,
  the JSON/CSV writers and the M1 sections (`docs/design/m6-cli.md`). The
  M2 and M3 sections landed in #216.
- A sweep driver in the CLI (#364: `frenkel-cli sweep`): a grid of runs with
  a manifest of inputs, seeds, hashes and timings, resume, replay and a
  collected table; the Python half is #370.
- Python bindings (#281: `crates/frenkel-py`, `frenkel.run`; `frenkel.sweep`
  is #370 and `frenkel.validate` #552). Wheels are built by the release
  workflow (#318); registry publishing is not planned before the repository
  goes public.
- A validation suite against published measured data, each dataset with a
  provenance row, plus oracle comparisons that commit summary metrics only.
- User documentation. The release workflow is in (#318, `docs/release.md`):
  a `v*` tag builds binaries and wheels into a draft GitHub Release that the
  operator publishes.

**Done when:** a user can install frenkel, run each milestone's example from
the docs, and get the validation report.

**Order: in parallel.** M6 does not wait for M8–M11. It starts on the
stable modules (percolation and Weibull, the kinetic integrator, the 1-D
stack and conduction) and each later milestone adds its section to the
input schema. The schema carries a version number from its first release,
and a milestone may add fields but not change the meaning of an existing
one without bumping it.

**Status: partly.** `frenkel-cli run input.toml` writes JSON and CSV.
The top-level TOML sections in `schema_version = 1` are grouped below by
what they control. [CLI schema and supported combinations](design/m6-cli.md)

- **Breakdown simulation.** `[lattice]`, `[percolation]` (#211),
  `[rate_law]`, `[stress]` and `[integrator]` (#216, #241) define the film
  and stress. `[initial_defects]` seeds defects (#398), `[radiation]`
  converts dose to defects (#399, #865), and `[population]` samples device
  variation (#829).
- **Geometry.** `[stack]` solves the layer fields (#216), `[stack_mc]` runs
  layered breakdown (#241), `[gap]` models lateral or vertical spacing
  (#859, #863), and `[growth]` follows field-driven paths (#828).
- **Electrical stress.** `[network]` solves the shunt-loaded supply line
  (#883), `[circuit]` drives a breakdown spot (#889), `[capacitive]`
  discharges a capacitor through a growing spot (#898), and `[recovery]`
  runs the two-state model under pulsed or bipolar stress (#887).
- **Lifetime statistics.** `[weibull]` fits a distribution (#211) and
  `[mixture]` fits two modes (#882). `[low_tail]` estimates rare failure
  probabilities (#352, #353), with `[uncertainty]` for the analytic method
  (#406). `[projection]` estimates use-condition life (#830),
  `[model_selection]` compares acceleration laws (#899), and `[rating]`
  finds the maximum peak bias for a target failure fraction over a given
  stress schedule (#877).

The Python bindings expose `frenkel.run` (#281), `frenkel.sweep` (#370)
and `frenkel.validate` (#552), which returns the report below as
`{"text", "failed"}` byte-identical to the command line's for the same build,
so the milestone's report is reachable without the binary. The user
documentation is in ([`usage.md`](usage.md), #554): building from source
with the pinned toolchain, `run`, `sweep` and `validate` with a runnable
command each, a table of every input under `examples/` with the milestone
it demonstrates and the Python bindings, kept in step with that directory
by `crates/frenkel-cli/tests/usage_guide.rs`. The release workflow is in
(#318).
`frenkel-cli validate` writes one Markdown or JSON validation report at a
CI-sized budget (`frenkel::validation_report`): the M1 column-model bounds,
the M2 rate-law comparison, the M3 edge localisation, the M4 quantum point
contact, the M5 published trends (direction only, so each row says so) and the
M7 radial check, each row with its clause, observed value, reference,
tolerance, verdict and provenance row, bit-identical on 1, 2 and 8 threads.
The report also carries the M8, M9, M10 and M11 rows (#294, #295, #299, #301, #302).

## M7 — Field-driven growth of the breakdown path

Where the damage goes after the first connection. M6's release does not wait
on this milestone. It builds on M0, M1, M3 and the conducting-path solve.
The CLI runs it through [`[growth]`](design/m6-cli.md) (#828). Decisions are
in [`docs/design/m7-growth.md`](design/m7-growth.md).

- Step-by-step growth of the broken region on the cell lattice, with growth
  probability proportional to `E^η` at the boundary cells (dielectric
  breakdown model, Niemeyer, Pietronero and Wiesmann 1984).
- An optional threshold field (Wiesmann and Zeller 1986, [read] in #683) and
  finite channel conductivity (frenkel's ohmic stencil form; Wiesmann and
  Zeller 1986 prescribe a Dirichlet path-length hold field `V_0 + F_s s`
  instead), as a per-cell coefficient on the same lattice stencil solver.
- The field is re-solved after every growth step, by a lattice stencil solver
  in frenkel scoped to this loop (a written decision in the design note).
- Stopping on contact with any conductor, or on a set energy, charge or step
  count. Records per run: which conductors the path connects, its resistance,
  and the step at which each contact formed.
- Monte Carlo over seeds gives the probability of each contact outcome for a
  geometry and bias schedule, bit-identical across thread counts.

**Done when:** the growth reproduces the published fractal dimension of the
η = 1 model in 2-D (about 1.7; re-checked against the primary paper in #702:
the simulated value is `1.75 ± 0.02` for samples of about 5000 points, and
about 1.7 is the paper's Lichtenberg-figure experiment)
within statistical error, and a three-conductor case shows contact
probabilities shifting with the bias of the third conductor.

**Status (issue #64): closed against the negative result below.** The
statistics layer (`dbm_stats`, bit-identical on 1, 2 and 8 threads) and both
checks are in place, with numbers in
[`reports/m7-dbm-statistics.md`](reports/m7-dbm-statistics.md). The
three-conductor sweep meets its monotone criterion; the floating third
conductor, unavailable at that point because the lattice stencil had no
floating constraint, now runs (issue #365, below). The fractal dimension
does **not** agree. Against the 2-D DLA value 1.712 ± 0.002 (Somfai, Ball,
DeVita and Sander 2003, [read]), clusters of up to 1000 cells give
`D = 1.752 ± 0.010`,
about 4 standard errors high, and the 1300-run extrapolation of #196,
`D_inf = 1.740 ± 0.008`, excludes 1.712. Both lie within the `1.75 ± 0.02`
that the primary paper simulates at η = 1 (Niemeyer, Pietronero and
Wiesmann 1984, [read] in #702; p. 1034, about 5000 points, so it prints
nothing at these cluster sizes and no error split), and the tension is with
the off-lattice DLA asymptote. The issue is closed on that
measured result, not left waiting on a run; the milestone is **not** marked
done.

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

**Result.** At 64 runs `D_inf = 1.723 ± 0.046` was consistent with 1.712, but
too imprecise to tell 1.712 from 1.752, so agreement was not demonstrated.
The 1300-run ensemble of #196 settles it: `D_inf = 1.740 ± 0.008`
(report section 3.3). That is 0.028 from 1.712 against a bound of 0.017, so
**1.712 is excluded**, and 0.012 from the full-window effective 1.752 ± 0.010
against a bound of 0.026, so **1.752 is supported**. The **dimension criterion
fails, at a resolved error** — a result, not a missing measurement. The value
still depends on fixing `x` at DLA's 0.33; with `x` free it stays undetermined
even at 1300 runs. The effective dimension at equal size stands about 0.04
above the matched off-lattice expectation 1.713, and that excess survives the
twentyfold ensemble: the fit window, the rim and the lattice anisotropy are not
its cause, and the gap itself is still unexplained. **M7 stays open on that
negative result, not on a missing run.**

**Limit of the check.** The 20-fold run has been made (#196, 2026-11-14), so
the limit is no longer the error. What the check shows is an **effective**
`D_inf` of this lattice model, extrapolated from 25-to-1000-cell sub-windows at
a correction exponent fixed to DLA's 0.33; it is not a measurement of the
asymptotic dimension of lattice DBM, and it does not contradict the
reference's own off-lattice measurement. #192 had already closed the cheap
alternatives: no read square-lattice source gives `D` at these sizes, and a
bond-counting growth weight screened on 32 runs of 100 cells does not move the
model towards DLA (report section 3.2). What remains open is **why** the
lattice model sits above DLA at these sizes, which this run measures and does
not explain. Two distinct excesses are quoted above, both real: the
extrapolated `D_inf` − `D_DLA` = 1.740 − 1.712 = 0.028, and the equal-size
**effective** dimension's excess of about 0.04 over the matched off-lattice
expectation 1.713.

**Status (issue #188): closed, with the dimension clause resolved against the
criterion.** The three-conductor sweep meets its criterion. The dimension
criterion is restated, measured at a resolved error by #196, and **does not
hold** (`D_inf = 1.740 ± 0.008` excludes 1.712), so M7 stays open on that
result. The floating third conductor runs since #365 (below).

**Status (issue #355): three-conductor landing.** The three-conductor clause
now has landing statistics on the DBM model with a third conductor at a fixed
potential: first contact, landing columns, steps and terminal charge, swept
over `dx`, `dy`, `V3` and `eta` ([`reports/m7-three-conductor-landing.md`](reports/m7-three-conductor-landing.md)).
A distant third conductor recovers the two-electrode outcome, a nearer one
wins more than half the runs, and the mirrored case splits evenly. The
dependence on `eta` is clear in the cost and not in the landing probability at
the geometries swept, and the leading-order estimate of the design note
(section 6) does not agree with the observed probabilities (right direction,
too flat). A film/surrounding permittivity contrast is not expressible (one
stencil). The floating third conductor (issue #365) runs
through the same sweep, with the zero-net-charge constraint added to
`numerics::stencil` (`solve_floating`); the percolation model is #368. M7 itself stays open on the dimension result of #196 (report section 3.3).

**Status (issue #345): continued stress of a broken spot.** One consistent
state carries an already-conducting spot across a stress-segment boundary
(`compliance::CoupledState`, `continue_discharge_with`): the path
conductance, the capacitor voltage and the inductor current, and the
cumulative energy account, through the one coupled transient of #371/#596
and no second integrator. An unchanged continuation is the uninterrupted run
to rounding; the energy account balances per segment and over a history; a
fixed path reproduces the RC/RLC closed forms across the boundary; an ideal
path and a dropped inductor current are refused. The joins the code cannot
make (DBM steps and time, the M4 columns and QPC branch, the closed loop,
retained heat in the growth law) are listed as unsupported in
[`docs/design/m7-continued-stress.md`](design/m7-continued-stress.md).

## M8 — Gate stacks and materials

Breakdown of a stack, not a single film.

- Per-layer percolation: each layer has its own cell size, thickness and
  generation law, and the stack breaks when any layer's cluster spans it
  (weakest link through the layers, independent cells as the first model).
- Bilayer statistics: the stack's Weibull plot is the product of the
  layers' survival functions, and its curvature tells the layers apart
  (Suñé, Tous and Wu 2009, [abstract]; Suñé, Wu and Tous 2010, [abstract]).
- Stack fields from M3's 1-D solution feed each layer's rate law.
- Material parameter sets for HfO2, Al2O3 and SiN (permittivity, band gap,
  band offsets, trap energies) as `Parameter`s with sources: Robertson and
  Wallace 2015 (read), Strand et al. 2026 (read), Gritsenko 2012 (read).
  Reported values differ between papers (the size of the spread is to be
  measured from the read sources, not assumed); the sets record the
  spread, not a single pick.

**Done when:** (a) a Monte Carlo of an interlayer-plus-high-k stack with
independent cells matches the closed-form product of the two layers'
cell-based distributions, including the curvature of the Weibull plot,
within statistical error (the closed form derived in a design note, with
Suñé 2009 as the pointer); (b) the HfO2, Al2O3 and SiN sets cite a table or
equation in a read source for every value; and (c) weakening the
interlayer moves the breakdown spot into it, the direction Bersuker et al.
2008 report ([abstract]; the open copy was tried and has no file, see the
status line for issue #240).

**Risk.** Measured bilayer Weibull data are almost all in closed papers,
so the measured check may stay qualitative. Charge trapping couples the
layers, which the independent-cell model leaves out; it is listed, not
silently assumed away.

**Status (issue #212): first slice done.** The weakest-link Monte Carlo for
layered stacks (`stack`, composing `fields`, `integrator` and `rng`) is in, and
the product-of-survivals check of clause (a) passes for independent cells.
The CLI accepts inline layers or a shared `format_version = 1` structure
file for both the 1-D field solve (`[stack]`, #216) and the Monte Carlo
(`[stack_mc]`, #241, #878). A graded film or compatible stack can also use
one lattice, so a breakdown path must span the whole film (#468, PR #489).
[Stack design](design/m8-stacks.md#11-one-lattice-for-the-whole-film-468)

**Status (issue #363): population variation built.** `population` draws per-sample thickness, area, edge enhancement and roughness and an extrinsic sub-population, and reports failure fraction against time by mode (`docs/design/m1-m8-population.md`); stacks are #390 (below), mixture fits and per-mode area scaling (#367).

**Status (issue #390): stack populations built.** `stack::StackPopulation` runs the `population` draws through the layered weakest link, with per-layer area rounding and failure fractions by mode (`docs/design/m8-stacks.md` section 9).

**Status (issue #283): clause (b) built.** `materials` holds the HfO2, Al2O3 and
SiN sets as every reported value with its table, figure or page, from Robertson
and Wallace 2015, Gritsenko 2012, Strand et al. 2026 (the 2018 paper named
above was not the one read) and Gismatulin et al. 2021. Measured spread across
the entries: conduction-band offset to Si 1.3 to 2.0 eV (HfO2) and 1.6 to
2.8 eV (Al2O3); Al2O3 gap 5.6 to 8.8 eV (phase and method); SiN gap 4.5 to
5.3 eV; trap depth 0.8 to 3.5 eV (HfO2). No source read gives an electron mass
for HfO2 or Al2O3, so none is stored. McPherson et al. 2003 (`doi:10.1063/1.1565180`,
[read] in #683) gives only thermochemical model predictions in its Table II
(`HfO2`: `6.7` and `3.9 MV/cm`; `Al2O3`: `13.8` and `11.2 MV/cm`; `Si3N4`:
`10.2 MV/cm`) and measures only `SiO2`, `HfSiON`, `Ta2O5` and `PZT` in Figs.
2–3, so no measured breakdown field is stored either. Nasyrov and Gritsenko
2011 (doi:10.1063/1.3587452, [read] in #702) fits tunnelling between
phonon-coupled traps to currents of about 100 nm CVD SiN_x films with a
thermal ionisation energy `W_T` of 1.5 to 1.7 eV and an optical one, `W_opt`,
of 3 to 3.5 eV at `m* = 0.5 m0` (Fig. 4 caption, p. 093705-5); it prints no
phonon energy, so nothing is added to the SiN set. The structure reader can
resolve a layer's permittivity from a material and phase and records its
source (#878).

**Status (issue #373): gap geometries built.** `gap` adds lateral and vertical
gaps (spacing, length or overlap area) as `n` independent tiles of the existing
lattice, with the weakest-link length scaling `eta ∝ L^(-1/β)` and a Gaussian
spacing distribution (`assumed`; no read paper fixes it). Doubling the length of
a one-cell gap halves `eta` exactly; for thicker gaps `S_n = S_1^n` holds within
statistical error. A spacing spread of 1 cell on a 4-cell mean cuts `t_63` to
0.42 of the uniform value and the slope from 3.5 to 0.9 under the test law.
Design and derivation: [`docs/design/m8-gaps.md`](design/m8-gaps.md). The
CLI runs it as the optional `[gap]` section of `schema_version = 1`, with a
Weibull fit of the run's `t_BD` in the report (#859,
[`docs/design/m6-cli.md`](design/m6-cli.md)).

**Status (issue #240): clause (c) shown, qualitatively.** Lowering the
relative permittivity of a one-cell layer in the interlayer's place, through
`Stack::new`, raises its field share, so it is weaker: over a factor of 160 in
the per-cell rate ratio the fraction of breakdowns in that layer rises from
0.05 to 0.99. Every sample that breaks down in it at one permittivity also
does so at every lower one (exact, per sample). The fractions match the exact
`g(E_0) / (g(E_0) + g(E_1))` of a one-cell/one-cell stack and the closed form
`P(i first) = int f_i S_j dt` within `|z| < 4`; the sweep is bit-identical on
1, 2 and 8 threads (design note, section 6). Bersuker et al. 2008 stays
[abstract]: the open copy (hdl:11380/634607) lists no file and was not read,
so the direction is cited from the abstract only and no number is
compared.

**Status (issue #374): inter-conductor presets built, the measured comparison
not met.** `materials` adds the sets of the dielectric between conductors and
its cap, every value from a read source with the spread between papers kept:
dense SiO2-like (SiO2 and FSG: permittivity 3.7 to 3.9, gap 9 eV), carbon-doped
(SiCOH and SiOC: k 3.0; zero-field lifetime activation energy 1.59 eV from Suzumura
et al. 2006 against 2.38 eV from Chen et al. 2006), the SiC(N,O) cap (k 4.4 to 4.8), the
SiN cap (k 7.0 to 7.1) and the dielectric/cap interface (k 4.9, the
Poole–Frenkel fit Suzumura et al. read as the interface). No read source gives
a band gap or trap depth for these films. The cap interface is a layer with
its own law: weakening it moves the breakdown into it, and with its fitted
permittivity it is the weaker path below the reference field. For dense SiCOH
0.1 µm between Cu lines, the √E law on Chen's Fig. 3 fit reproduces the
paper's only absolute lifetimes (Table 2) within a factor 1.15, where the
paper's other two coefficients are 2.7 and 4.6 off, and its field dependence
within 1.8. Not met: no read source gives the absolute `t_63` and the slope of
one distribution, so the criterion is reported as not met and the sources
tried are on #289. In the uniform `12 x 12` geometry, the one- and two-cell
fits bracket the measured slopes of 1.08 to 1.91. For Chen's 0.1 µm spacing
this would correspond to 50 to 100 nm per cell. A four-cell gap with spacing
variation also gives a slope in that range. From 5.0 to 0.5 MV/cm at 150 °C
the candidate laws span 8.0 decades (25.3 with the impact-damage form on
illustration constants):
[`reports/m8-interconductor.md`](reports/m8-interconductor.md).

## M9 — Stress realism

From DC stress to the waveforms a dielectric actually sees.

- Unipolar pulsed and AC stress as integrator schedules, with on/off edges
  handled exactly by the event clock (no time-step error at an edge).
- Bipolar stress: a polarity-dependent rate law per M2 law, where the paper
  gives one.
- Recovery: an optional relaxation rate for generated defects, kept apart
  from trapped-charge relaxation, with its source stated.
- The frequency dependence of McPherson 2023 (AIP Advances 13, 055217,
  [read]). Its Eq. (20) gives the pulsed-to-DC lifetime ratio as the
  inverse duty cycle times an exponential frequency term, built on a
  fractional power law for the permittivity, Eq. (16).

**Done when:** (a) unipolar pulsed stress with no recovery and no off-state
generation gives a mean time to failure equal to the DC value times the
inverse duty cycle, within statistical error, over duty cycles 0.1–0.9
(an identity of the event clock, derived in a design note; it is the
first factor of McPherson 2023 Eq. (20)); (b) with the frequency term on,
the log–log slope of lifetime against frequency from 1 kHz to 1 GHz at
125 °C and 50 % duty reproduces McPherson 2023 Fig. 19 (m = 0.14, 0.19,
0.24, 0.29 at 6, 8, 10, 12 MV/cm) within 0.01; (c) with recovery on,
bipolar stress and longer off-times lengthen the lifetime, the direction
Rosenbaum, Liu and Hu 1993 and Nafría et al. 1996 report ([read], #702; for
oxides below 6 nm the literature they cite reports the opposite);
all bit-identical on 1, 2 and 8 threads.

**Status (issue #213): partly built.** `stress::PulsedStress` (period,
duty cycle, on and off voltages, exact edges) and the duty-cycle clause (a)
are in place, bit-identical on 1, 2 and 8 threads. The `1 / duty` factor is
derived and agrees with McPherson 2023 Eq. 20 ([read]). Pulsed stress can
enable the frequency term through `[stress.frequency_term]` (#864). The
separate `[recovery]` run reports lifetime quantiles and their ratio to the
duty identity (#887).

**Status, clause (b) (issue #235): built.** `stress::FrequencyTerm` scales
the on-state field of `PulsedStress` by `L(f)/L(f0)` (Eqs. (16), (18)–(19)),
and Eq. (20)'s exponential emerges from the thermochemical-E rate. At 125 °C
and 50 % duty the Monte Carlo log–log slope from 1 kHz to 1 GHz is
0.148, 0.197, 0.247, 0.296 (±0.003) at 6, 8, 10, 12 MV/cm; Eq. (20) gives 0.148, 0.197, 0.247, 0.296 and Fig. 19 reads 0.14,
0.19, 0.24, 0.29 (within 0.01). Implementation check only: `n` is
calibrated to the data compared with.

**Status (issue #259): clause (c) partly shown.** `recovery` builds the
McPherson 2023 Eqs. (10)–(11) two-state model with an assumed capture rate
([`design/m9-recovery.md`](design/m9-recovery.md)). A longer off time
lengthens the lifetime across a capture-rate sweep, but only through the
duty factor: recovery itself shortens the lifetime relative to the duty
identity (ratio 0.81 at t_off = 5 ps, 10 MV/cm, c = 1e8 /s; design note
section 5, with the mechanism in section 4), so the recovery-specific
effect is negative. Bipolar stress does
**not** lengthen it under Eq. (11) as printed (it is shorter, because a
reversed field raises the recovery barrier), so that half of the clause is
reported as a negative result, not met. Bit-identical on 1, 2 and 8 threads.

**Status, clause (c) (operator ruling 2026-11-08): open.** Clauses (a) and
(b) hold. Rosenbaum 1993 and Nafría 1996 were read on 2026-12-06 (#702;
notes on #259). Their direction belongs to oxides of 8.5 nm and thicker
under Fowler–Nordheim stress, and only above a knee frequency that rises
with the stress field: bipolar `t_BD` goes from 2–3 times its unipolar value
to 20–50 times (Rosenbaum, 8.5 and 11 nm, p. 2293), and a 13.5 nm oxide gains
about 10 times at 18 V above about 1 kHz (Nafría, pp. 2221–2223), while
unipolar stress alone gives about 2. For oxides below 6 nm they cite Hwang
and Lee 1992 for the opposite direction (Nafría, p. 2224), which is the sign
the recovery model shows ([`design/m9-recovery.md`](design/m9-recovery.md)
section 5). That paper is itself unread and is requested on #289. Whether
clause (c) is reworded for thin oxides, or stays as ruled, is the
operator's decision (#259). Until then: recovery alone shortens the
lifetime, and bipolar stress is
shorter under McPherson 2023 Eq. (11) as printed. Trapped-charge feedback is
out of scope for now (#285, below).

**Status (issue #285): trapped-charge feedback, out of scope for now.**
[`design/m9-trapped-charge.md`](design/m9-trapped-charge.md) derives that a
trapped charge shifts the local field by an amount independent of the applied
field (relative size `1/E0`), leaves the thermochemical E acceleration
unchanged when the charge per defect is fixed, and bends the power-law and 1/E
exponents at low field by an amount set by the assumed trapped sheet density.
The opt-in binned selection (#243) does not carry over. No clause is adopted:
the candidate measured dataset (Wu and Suñé 2005 Fig. 10, ref. [39] of Vecchi
et al. 2024, [read] in #683) prints plots only and follows `V_G^(−n)` (`n ≈
44`) with no low-voltage bend across its `3.2` to `5.4 V` window, and the loop's
cost is the M10 case (b)/(c) cost (the reusable factorization it needed, M3
gap 3, is in the `geode-fem` pin since #816). A clause (d) is drafted in the
note, not adopted.

**Risk.** Published recovery kinetics for generated defects (not trapped
charge) are thin and mostly closed, and the two are hard to tell apart in
measurements. McPherson's frequency term has one calibrated parameter,
the exponent n = 0.01, "chosen to be consistent with" Arabi et al. 2022
(IRPS, `doi:10.1109/IRPS48227.2022.9764503`, [read] in #683: 28 nm FDSOI NMOS
`T_BD ∝ f^0.3` from 1 kHz to 1 GHz at 125 °C; Arabi et al. do not state
`n = 0.01` themselves),
which is also the only measured data the paper compares with; clause (b)
therefore checks the implementation, not the physics. The reference
frequency f0 is not stated; Fig. 19's baseline puts it at 1 kHz. The
paper's own recovery rate, Eqs. (11) and (21), puts recovery near 30 GHz
at 125 °C, so it matters only far above the frequencies checked.

## M10 — Scale and performance

Running at the design size, with determinism kept.

- A benchmark suite at the design lattice size (about 4.7e7 cells, from
  [`design/m2-kinetics.md`](design/m2-kinetics.md) §5.2), with a measured
  baseline on CI hardware. Today the largest measured run is 1e5 cells.
- Percolation detection by union-find over an occupation sweep (Newman and
  Ziff 2001, open), checked against the published 2-D site threshold.
- Constant-cost event selection at large channel counts: the next-reaction
  method in Anderson's form, which handles time-dependent propensities
  (Anderson 2007, open), or composition–rejection (Slepoy, Thompson and
  Plimpton 2008, [abstract]). A written decision in a design note picks one.
- The faster per-sample solve deferred in `m2-kinetics.md` §5.4
  (incremental Γ or a Newton step).
- Streaming Weibull quantiles for runs too large to keep every sample
  (Karnin, Lang and Liberty 2016, [read], open; Dunning 2021, open).

**Done when:** (a) a full occupation sweep scales near-linearly from 1e5
to 5e7 cells (log–log slope 1.00 ± 0.05) and its peak memory stays within
the budget the design note states; (b) the 2-D site threshold comes out at
0.592746 within error (Newman and Ziff 2000, open); (c) cost per event
grows no faster than `log K` from 1e3 to 4.7e7 channels, the bound of the
next-reaction method's indexed priority queue (`m2-kinetics.md` §5.2
models it as `log₂ K`); a constant-cost method, if the design note picks
one, must stay within 20 % of its cost at 1e3 channels; (d) streaming quantiles
agree with an exact sort within the sketch's stated bound; all
bit-identical on 1, 2 and 8 threads. Wall-clock targets are set from the
measured baseline, not chosen in advance.

**Status (issue #214): partly.** The baseline is measured
([`reports/m10-baseline.md`](reports/m10-baseline.md)). Clause (b) holds:
`p_inf` = 0.592780 ± 0.000082 against 0.592746, 0.42 standard errors.
Clause (a) does not: from 1e5 to 5e7 cells (1 × 10 to 1000 × 50
layers) the sweep's time per sample grows with log–log slope 1.27,
computed from the report's table. Part of that is more defects, since
the defects-per-cell fraction at breakdown varies with the shape (0.2188
at 1e5, 0.2825 at 5e7). Against the number of defects the slope is
1.22, still outside 1.00 ± 0.05: the time per defect rises from 0.29 to
1.20 us between the same two rows. The growth
per defect was separated in #260 ([report](reports/m10-baseline.md),
"Percolation cost per defect, by part"): about 0.13 us of the 0.59 us rise is the
defect order, 0.19 us the node map and 0.30 us the union-find, all random
access over a working set 4.6 times the L3; a dense node array does not
improve the slope (1.192 projected, 1.184 measured), so no code changed.
Near-linear scaling is not reachable bit-identically; the report proposes
restating clause (a) as at most 1.3 us per defect (slope at most 1.25).
Operator ruling 2026-11-08: that restatement is not accepted, clause (a) stays
at 1.00 ± 0.05, and the follow-up is #317; the proposal above is kept as
history. Clause (c) holds on the shared clock (0.7 to
1.9 us per event over four decades of `K`) but not on the default
state-dependent per-cell path, which is O(K) per event (#238). The
opt-in binned selection for that case (#243,
`Problem::with_binned_selection`) costs 3.6e-7 to 4.5e-7 s per event
from 1e3 to 1e6 cells, within `log K` and within 20 % of its cost at
1e3, at 1.15 to 1.50 proposals per event; at 1e7 cells it is 1.8 to 2.0
times the 1e3 cost with the operation count flat, so the 20 % clause
fails there on memory latency, most of it the detector's
([`reports/m10-baseline.md`](reports/m10-baseline.md), "Binned
selection"; another host). It is not the default. Clause (d) holds
(#551): `stats::streaming_quantile` is the deterministic compactor hierarchy
of Karnin, Lang and Liberty 2016 ([read]; the scheme of its section 1.2,
which it attributes to Manku, Rajagopalan and Lindsay), whose worst-case
rank error `n (⌊log₂(n/k)⌋ + 1) / k` holds for every stream rather than with
probability 1 − δ, which is why the paper's own randomized hierarchy
(Theorem 1) was not built — clause (d) asserts a bound, and a probabilistic
one cannot be asserted. At capacity `k` = 1024 on 1e6 Weibull draws the
sketch retains 3136 `f64`s in 11 levels, its realised bound is 8976 ranks
(0.90 % of `n`, against the 9766 the closed form allows), and the largest
rank error measured against an exact sort through `compliance::quantile` at
eleven probability levels is 953 ranks for a rank query and 1014 for a
quantile query. Answers are bit-identical on 1, 2 and 8 threads when the
shard count is a caller constant; the guarantee is on rank, not value, so
the value difference is reported and not asserted (0.2 % at the median,
44 % at `p` = 1, where the sample maximum is not retained). Peak memory
is 2 to 3 times the design note's estimate (#239). Nothing is optimised
yet.

**Risk.** Parallel cluster merging is order-dependent, so determinism
needs a fixed merge order. Memory at the design size is about 0.75–1.1 GB
per sample by the design note's estimate, and has not been measured.

## M11 — Calibration and inference

From a model with assumed constants to one fitted to data, with
uncertainty.

- Censored maximum-likelihood fits of Weibull and acceleration parameters
  with confidence bounds, extending `stats::weibull` from a single
  distribution to a stress-dependent family (Lawless 2002, [unchecked];
  Meeker and Escobar 1998, [unchecked]).
  A first slice, the coverage of the single-distribution bounds on
  censored samples (issue #215), is reported in
  [`reports/m11-coverage.md`](reports/m11-coverage.md); it feeds "Done when"
  (a) and is not a replacement for it.
- Model selection among the M2 laws by AIC and BIC (Akaike 1974,
  [abstract]; Schwarz 1978, [read]), reporting where the data cannot tell
  the laws apart, which Wu and Suñé's comparisons warn of (2009,
  [unchecked]).
- Bayesian calibration of a kinetic parameter, starting with `λ_ref`, with
  a surrogate for the Monte Carlo inside the sampler (Kennedy and O'Hagan
  2001, [abstract]).
- A reference dataset with measured times in tables: the digitized data
  already in `docs/data-provenance.md` first, and Nelson 1972's
  insulating-fluid table as a statistics-only check. That table is now
  [read] (#702); its 76 times are not transcribed until the reuse terms are
  settled. No open thin-film table with raw times has been found yet;
  finding one is part of the milestone. The search of 2026-11-08 (issue
  #264) found none; the record and the fallback are in
  [`literature/tddb-time-datasets.md`](literature/tddb-time-datasets.md).

**Done when:** (a) on synthetic data with known parameters and type I and
type II censoring, the 95 % bounds cover the true values in 95 ± 2 % of
1000 replicates for samples of at least 30 failures, and the coverage at
smaller samples is reported per regime rather than required; (b) on
synthetic data from each M2 law, AIC and BIC pick the generating law at a
reported rate across the stress range; (c) a Bayesian fit of `λ_ref` to a
provenance-listed dataset gives a 95 % credible interval that contains
the maximum-likelihood value, and M2's `λ_ref` gains a calibrated, sourced
value for that dataset.

**Status (issue #215): partly.** The coverage study is in
([`reports/m11-coverage.md`](reports/m11-coverage.md)): 34 of 42 cells
pass the 95 ± 2 % band, and every cell with at least 30 failures passes,
so clause (a) holds on the cells it covers. The eight failures are all
below the band and all at small samples or heavy censoring, which (a)
reports rather than requires: seven at `n` = 10, and one at `n` = 30 under
Type II censoring with `q` = 0.5 (15 failures; η coverage 0.917, about 4.8
standard errors low). Its β = 2 counterpart passes at 0.951, although
Type II coverage should not depend on β; #237 investigates both. Clause (b) is met on synthetic data, with its limits
stated: [`reports/m11-model-selection.md`](reports/m11-model-selection.md)
(issue #236, `stats::model_selection`). Across a stress range of 1.5 (highest
over lowest voltage) AIC and BIC pick the right class of law in at least 0.92
of replicates at every sample size tried; at 1.2 E and 1/E are at about the
0.9 threshold, and only at 100 observations per level; at 1.05 the laws cannot
be told apart, apart from a weak E against 1/E signal at 100 per level (0.56
against 0.38). AIC and BIC give the same picks, because every candidate has
three parameters. Hydrogen release and the power law have one `η(V)` curve
with the constant current exponent of `comparison.rs`, so they are one class
and are tied by construction. Schwarz 1978 is [read]; it does not cover censored data, so
the study's `n` (all observations) is an assumption beyond it.

**Status (issue #362): lifetime projection in.** `stats::projection` projects a
fitted law to a use voltage with a 95 % interval, the maximum use voltage for a
target life, and the same under each law the data cannot reject, refusing a
single number when the candidates differ by more than a factor of 2
([`reports/m11-projection.md`](reports/m11-projection.md)). On synthetic data
the interval covers the true life in 95 ± 2 % of 1000 replicates on every cell
with at least 30 failures.

**Status (issue #858): duty-cycled use profile in.** `stats::projection_profile`
projects the same fits to a periodic profile of voltage levels under additive
damage with no recovery, with the period-average approximation: the life is
Weibull with the fitted shape and the effective scale
`1 / η_eff = Σ_i f_i / η(V_i)`, the same fraction, area and temperature
factors, the delta-method interval through the joint fit uncertainty of the
combined rate, and the same candidate and spread rules. One level is the
one-voltage projection bit for bit; an on level at duty `D` with an off state
at 0 V gives `t_F(on) / D`. Against `PulsedStress` Monte Carlo of the power
law on the test lattice (stress data simulated at three voltages, four cases
of duty 0.2, 0.5 and 0.8 and one with both levels active, period 1 ms,
`F` = 0.1, 20 000 samples per case), the empirical life agrees with the
projected one at every case within 3.5 standard deviations of sampling and
fitting plus the period-average bound (deviations 0.04 to 0.09 in `ln` life
against 0.14; [`reports/m11-projection.md`](reports/m11-projection.md),
section 5). The limits are stated there (section 6): the absolute time error
from a partial cycle is at most `P Σ_i f_i (η_eff / η(V_i) − 1)₊`,
reported per law when the profile carries its period; recovery between pulses
makes the damage history-dependent and is neither modelled nor detected.
The profile projection also omits the pulsed integrator's frequency term
(#235, #864). The coverage of the interval under a
profile was measured on synthetic data (#888, section 8 of the report): 35 of
36 cells with at least 30 mean failures lie in 95 ± 2 %; one, under the E model at
stress range 1.2 with 30 observations per level, covers 0.929 and fails.

**Status (issue #872): maximum voltage scale of a profile in.**
`stats::projection_profile::max_profile_voltage` scales every level voltage by
one factor at fixed duty fractions and returns, for each of the four laws, the
highest peak voltage (V) whose period-average life at `F` meets a target, or a
typed reason why there is none, over the bracket of the one-voltage solve. It
agrees with that solve within `2e-12 V` for one level and for an on/off wave
([`reports/m11-projection.md`](reports/m11-projection.md), section 7). The CLI
and Python report it when `[projection]` has both `levels` and `target_life`
(issue #890).

**Status (issue #403): parameter-uncertainty primitive in.** `stats::uncertainty` propagates
declared input uncertainties to a derived output (first order, log space, independent inputs) and
reports parameter apart from sampling variance ([`design/m11-parameter-uncertainty.md`](design/m11-parameter-uncertainty.md)).
Low-tail (#406), projection (#871, `[projection.uncertainty]`) and rating (#877,
`[rating.uncertainty]`) are wired into the command line.

A two-mode (intrinsic plus extrinsic) Weibull mixture fit with profile bounds and
per-mode area scaling is in (#367, `stats::mixture`, `docs/weibull-statistics.md`
section 8); its coverage is measured and poor for weakly separated modes at
`n` = 100. Fitting measured data is not done.

Calibration (c) is **open**; its first
slice (#261, [`design/m11-calibration.md`](design/m11-calibration.md)) shows the method on synthetic
data: under a time-constant stress `λ_ref` is a pure time scale, so the
posterior needs the law of `S = t_BD(λ_ref = 1)` once and no Monte Carlo in
the sampler, and a grid in `ln λ_ref` gives a 95 % credible interval that
contains the maximum-likelihood value, bit-identical on 1, 2 and 8 threads.
The restricted fit to Wu et al. 2002 reproduces the measured `T_63` within
0.14 decades at three held-out voltages for one area. A calibrated preset
still needs an independent thin-film dataset and a supported area dependence
(#343).
[SiO₂ calibration](validation/sio2-calibration.md)

The statistics-only check on Nelson's
insulating-fluid table (#265) stopped unbuilt on 2026-11-08 and is still
unbuilt. Nelson 1972 was read on 2026-12-06 (#702): the table is Table I,
p. 3, 76 times to breakdown in minutes at 26 to 38 kV, all complete, so the
1982 book is not needed; the fluid, electrode area, gap and temperature are
not stated, the data are General Electric's and the paper states no licence
for them. The O Driscoll thesis (HTTP 403) could not be read.
The Nicollian 2007 thesis has no per-device times. The attempt is recorded in
[`literature/tddb-time-datasets.md`](literature/tddb-time-datasets.md), and
the sources are listed on #289. Even with the table read, a Nelson fit would
be statistics-only. The clause's "calibrated, sourced value for that
dataset" stays open for a thin-film set.

**Risk.** The laws are hard to tell apart inside the stress range of real
data, so (b) may report "indistinguishable" honestly. A Monte Carlo inside
a sampler is expensive, which is why M10 comes first.

## Starting reading list

Verify each citation against the paper before citing it in code.

- R. Degraeve et al., "New insights in the relation between electron trap
  generation and the statistical properties of oxide breakdown," *IEEE Trans.
  Electron Devices* 45(4), 904 (1998).
- J. H. Stathis, "Percolation models for gate oxide breakdown," *J. Appl.
  Phys.* 86, 5757 (1999). [read] (issue #702): random occupation of a cubic
  lattice, Hoshen–Kopelman labelling and breakdown by a cluster joining both
  faces (Sec. IV); `a0 = 2.7 ± 0.3 nm` fitted to measured Weibull slopes
  (p. 5762) and `3.5 nm` from the critical defect density with `1/2000`
  effective paths (p. 5763).
- J. Suñé, "New physics-based analytic approach to the thin-oxide breakdown
  statistics," *IEEE Electron Device Lett.* 22(6), 296 (2001).
  [read] (issue #702): the column model, Eqs. (5) and (9), fitted with
  `a0 = 2.34 nm` and `t_int = 1.23 nm` (Fig. 2).
- J. W. McPherson and H. C. Mogul, "Underlying physics of the thermochemical
  E model in describing low-field time-dependent dielectric breakdown in SiO2
  thin films," *J. Appl. Phys.* 84, 1513 (1998).
- I. C. Chen, S. Holland and C. Hu, "Electrical breakdown in thin gate and
  tunneling oxides," *IEEE Trans. Electron Devices* 32(2), 413 (1985).
  [read] (issue #702): the 1/E slope of `t_BD` for a 7.9 nm oxide (Fig. 9,
  Eq. (15)); no prefactor, Fowler–Nordheim `B` or temperature term.
- E. Y. Wu and J. Suñé, "Power-law voltage acceleration: a key element for
  ultra-thin gate oxide reliability," *Microelectron. Reliab.* 45, 1809–1834
  (2005), doi:10.1016/j.microrel.2005.04.004. [read] (issue #683).
- E. Miranda and J. Suñé, "Electron transport through broken down ultra-thin
  SiO2 layers in MOS devices," *Microelectron. Reliab.* 44, 1 (2004).
- S. Lombardo et al., "Dielectric breakdown mechanisms in gate oxides,"
  *J. Appl. Phys.* 98, 121301 (2005). [read] (issue #702): text in full; no
  resistance against the current limit and no criterion for choosing
  between its post-breakdown spot models.
- J. Frenkel, "On pre-breakdown phenomena in insulators and electronic
  semi-conductors," *Phys. Rev.* 54, 647 (1938).
- D. T. Gillespie, "A general method for numerically simulating the
  stochastic time evolution of coupled chemical reactions," *J. Comput.
  Phys.* 22(4), 403–434 (1976), doi:10.1016/0021-9991(76)90041-3. [read]
  (issue #683).

### For M8–M11

DOIs checked on Crossref on 2026-11-07. An entry carries the mark the
milestone text gives it, [unchecked] when it gives none; "Open" is not a
citation mark, it only says the full text is openly available, so the
entry can become [read].

- J. Suñé, S. Tous and E. Y. Wu, "Analytical cell-based model for the
  breakdown statistics of multilayer insulator stacks," *IEEE Electron
  Device Lett.* 30, 1359 (2009). doi:10.1109/LED.2009.2033617.
- J. Suñé, E. Y. Wu and S. Tous, "Modeling the breakdown statistics of gate
  dielectric stacks including percolation and progressive breakdown,"
  IEDM 2010, 4.5.1. doi:10.1109/IEDM.2010.5703296.
- G. Bersuker et al., "Breakdown in the metal/high-k gate stack:
  identifying the 'weak link' in the multilayer dielectric," IEDM 2008.
  doi:10.1109/IEDM.2008.4796816. Open.
- J. Robertson and R. M. Wallace, "High-K materials and metal gates for
  CMOS applications," *Mater. Sci. Eng. R* 88, 1 (2015).
  doi:10.1016/j.mser.2014.11.001. Read (issue #283).
- J. Strand et al., *Adv. Funct. Mater.* 36 (2026).
  doi:10.1002/adfm.202526647. Read (issue #283). The 2018 *J. Phys.:
  Condens. Matter* 30, 233001 paper once named here was not the one read.
- V. A. Gritsenko, "Electronic structure of silicon nitride,"
  *Phys.-Usp.* 55, 498 (2012). doi:10.3367/UFNe.0182.201205d.0531. Read
  (issue #283).
- J. W. McPherson, "Physical model for the frequency dependence of
  time-dependent dielectric breakdown (TDDB)," *AIP Advances* 13, 055217
  (2023). doi:10.1063/5.0150268. Open, CC BY. [read]: all 11 pages, for
  Eqs. (16)–(21) and Fig. 19; the PDF is not in the tree.
- E. Rosenbaum, Z. Liu and C. Hu, "Silicon dioxide breakdown lifetime
  enhancement under bipolar bias conditions," *IEEE Trans. Electron
  Devices* 40, 2287 (1993). doi:10.1109/16.249477. [read] (issue #702):
  8.5 and 11 nm oxides; bipolar `t_BD` rises from 2–3 to 20–50 times the
  unipolar value above a field-dependent knee frequency.
- M. Nafría, J. Suñé, D. Yélamos and X. Aymerich, "Degradation and
  breakdown of thin silicon dioxide films under dynamic electrical
  stress," *IEEE Trans. Electron Devices* 43, 2215 (1996).
  doi:10.1109/16.544394. [read] (issue #702): one 13.5 nm oxide, about 10
  times at 18 V above about 1 kHz; p. 2224 cites Hwang and Lee 1992 for the
  opposite direction below 6 nm.
- M. E. J. Newman and R. M. Ziff, "Fast Monte Carlo algorithm for site or
  bond percolation," *Phys. Rev. E* 64, 016706 (2001).
  doi:10.1103/PhysRevE.64.016706. Open (arXiv cond-mat/0101295). The
  threshold value is in *Phys. Rev. Lett.* 85, 4104 (2000),
  doi:10.1103/PhysRevLett.85.4104, open (arXiv cond-mat/0005264).
- D. F. Anderson, "A modified next reaction method for simulating chemical
  systems with time dependent propensities and delays," *J. Chem. Phys.*
  127, 214107 (2007). doi:10.1063/1.2799998. Open (arXiv 0708.0370).
- A. Slepoy, A. P. Thompson and S. J. Plimpton, "A constant-time kinetic
  Monte Carlo algorithm for simulation of large biochemical reaction
  networks," *J. Chem. Phys.* 128, 205101 (2008). doi:10.1063/1.2919546.
- Z. Karnin, K. Lang and E. Liberty, "Optimal quantile approximation in
  streams," FOCS 2016, 71. doi:10.1109/FOCS.2016.17. Open
  (arXiv 1603.05346). [read] (issue #551), arXiv v2 of 5 Apr 2016: section
  1.2 (the deterministic compactor scheme it attributes to Manku,
  Rajagopalan and Lindsay, and its `n log(n/k)/k` rank error), section 2
  (the compactor, and the claim that one compaction of a weight-`w`
  compactor moves any rank by at most `w`), and Theorems 1 to 6 with
  Eqs. (3) and (4). The PDF is not in the tree. The implementation takes the
  deterministic scheme and its bound, not the randomized hierarchy of
  Theorem 1, whose `εn` holds only with probability 1 − δ.
- T. Dunning, "The t-digest: efficient estimates of distributions,"
  *Software Impacts* 7, 100049 (2021). doi:10.1016/j.simpa.2020.100049.
  Open. Not read. Issue #551 read Karnin, Lang and Liberty first, found the
  stated bound M10 clause (d) needs, and stopped there, so nothing here is
  a claim about t-digest's accuracy guarantee either way.
- J. F. Lawless, *Statistical Models and Methods for Lifetime Data*, 2nd
  ed., Wiley (2002). doi:10.1002/9781118033005.
- M. C. Kennedy and A. O'Hagan, "Bayesian calibration of computer models,"
  *J. R. Stat. Soc. B* 63, 425 (2001). doi:10.1111/1467-9868.00294.
- H. Akaike, "A new look at the statistical model identification,"
  *IEEE Trans. Autom. Control* 19, 716 (1974).
  doi:10.1109/TAC.1974.1100705.
- G. Schwarz, "Estimating the dimension of a model," *Ann. Stat.* 6, 461
  (1978). doi:10.1214/aos/1176344136. [read] (pp. 461-464). It treats i.i.d.
  observations only; the censored-data convention for `n` is an assumption
  beyond the paper.
- E. Y. Wu and J. Suñé, "On voltage acceleration models of time to
  breakdown — Part I and Part II," *IEEE Trans. Electron Devices* (2009).
  doi:10.1109/TED.2009.2021721, doi:10.1109/TED.2009.2021725.
- W. Nelson, "Graphical analysis of accelerated life test data with the
  inverse power law model," *IEEE Trans. Reliab.* R-21(1), 2 (1972).
  doi:10.1109/TR.1972.5216164. [read] (issue #702): the insulating-fluid
  breakdown table is Table I, p. 3 (76 times in minutes at 26 to 38 kV,
  complete); reuse terms not stated, so the times are not transcribed.

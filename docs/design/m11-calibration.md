# M11 design note: Bayesian calibration of `λ_ref`

Status: design note for issue #261, the first slice of clause (c) of `## M11`
in `docs/roadmap.md`. It settles whether a sampler for `λ_ref` needs the
Monte Carlo inside its loop, chooses the sampler, and shows the method on
**synthetic** data. Clause (c) stays **open**: no provenance-listed dataset
holds measured breakdown times (section 7).

Every claim is labelled **derived** (argued here from the code and the
law), **tested** (a test in `crates/frenkel/tests/m11_calibration.rs`), or
**not traced**.

## 0. Verification status of citations

Marks are those of `CONTRIBUTING.md` ("Citation marks").

| Source | Mark |
|---|---|
| M. C. Kennedy and A. O'Hagan, "Bayesian calibration of computer models," *J. R. Stat. Soc. B* 63, 425 (2001), doi 10.1111/1467-9868.00294 | [abstract]. Used only as the name of the surrogate-based approach. Nothing in this note depends on its content. |
| J. F. Lawless, *Statistical Models and Methods for Lifetime Data*, 2nd ed. (Wiley, 2002), doi 10.1002/9781118033005 | [abstract]. Not relied on: the likelihood below is the textbook censored-Weibull likelihood, written out in section 1. |
| The M2 time-change construction (`docs/design/m2-kinetics.md` section 3, mean-field `t_BD ≈ N_BD / (K λ)`) | As marked in that note. This note re-derives the one fact it needs, in section 2. |
| The scale-invariant prior `p(λ) ∝ 1/λ` | [textbook]: derived in section 5, not taken from a paper. |

## 1. The likelihood of `λ_ref`

Take the M2 law with a per-cell rate `λ = λ_ref · AF(drive, T)`. Run one
sample at `λ_ref = 1` with the same random numbers (`integrator::variate`
is keyed on seed, sample and cell, not on the law); its breakdown time is
`S`. Section 2 shows that under the stress it covers, the sample at any
`λ_ref` has `t_BD = S / λ_ref`.

If `S` has density `f_S` and survival function `R_S`, then for one failure
at `t` and one run censored at `t_c` (Type I, stopped intact)

```text
f_T(t | λ)   = λ f_S(λ t),         R_T(t_c | λ) = R_S(λ t_c),
ln L(λ)      = Σ_fail [ln λ + ln f_S(λ t_i)] + Σ_cens ln R_S(λ t_j).
```

The likelihood needs only the law of `S`, which does not depend on the
data. Per-run Monte Carlo inside the sampler is not needed.

In the prototype, `S` is taken as Weibull with `(β_S, η_S)` fitted by
`stats::weibull::fit` to one reference run. A Weibull is not exact for a
percolation `S` (the weakest-link and lattice effects give a Weibull only
approximately); it is the form the repository already fits and reports.
If the form is wrong the posterior is conditional on it, and the note's
statement of error (section 3) covers only the sampling error of
`(β_S, η_S)`, not this model error. A non-parametric `f_S` (a kernel
density of the reference times) removes the model error at the cost of a
bandwidth; it is not built here.

## 2. Is `λ_ref` a pure time scale?

**Derived.** Let every rate be `λ_ref · g` with `g` a function of the drive,
the temperature field, the per-cell field weights and the *state* (which
cells are defective), and **not** of `t` itself. Substitute `τ = λ_ref t`:
the generation process in `τ` is the process at `λ_ref = 1`, so with the
same random numbers every event time is `τ_k / λ_ref`, and `t_BD = S /
λ_ref`. This holds for

- constant stress, any law with a rate of the form above (the 1/E law, the
  thermochemical E law, the power-law stub);
- non-uniform static fields and temperature fields (`g` varies by cell but
  not by time);
- state-dependent stresses and hazards, where the drive or the rates read
  the defect set (for example `Rising`): the state evolves with `τ` only.
  This **corrects** the issue text, which lists state-dependent hazards
  among the failures. The failure is explicit time dependence, not state
  dependence.

It **fails**, by the same substitution, when the drive or the law has its
own clock that `λ_ref` does not scale:

- a drive that varies in time (a ramp, `stress::PulsedStress` with a fixed
  period, a schedule with breakpoints at fixed times): in `τ` the clock
  becomes `τ / λ_ref`;
- Joule feedback, where the temperature obeys a heat equation with its own
  time constant (`docs/design/m5-thermal.md`). **Not traced** through the
  integrator; argued from the form of the coupling.

For such stresses `λ_ref` is not a scale and the likelihood needs the law
of `t_BD` at each `λ_ref`. Then the Monte Carlo is back inside the sampler
and the surrogate question (section 4) is live.

**Tested.** `lambda_ref_is_a_pure_time_scale_under_constant_stress`: the
1/E law, constant field, 32 samples, `c · t_BD(c λ_0) = t_BD(λ_0)` to
relative 1e-9 for `c` = 0.25, 3 and 40, through `integrator::run` on the same
seed. `a_time_varying_stress_is_not_a_pure_scale`: with the field ramped as
`E_ref (1 + t / τ)`, `τ = 1/λ_0`, the same check fails by more than 5 %.

## 3. The law of `S`: one run, and its error

`S` is estimated once, at `λ_ref = 1`, by one Monte Carlo run (1000 samples
in the prototype, the time-change path). The data are never re-simulated.
The binned path of #243 can serve this run when the case is one it accepts.

**Derived and tested.** `S` enters the likelihood only through `λ / η_S`
for a Weibull. An error in `η_S` of relative size `δ` therefore moves the
whole posterior by exactly the factor `1 + δ` and changes nothing else
(`an_error_in_the_law_of_s_is_a_pure_scale_on_the_posterior`, relative
1e-9). The reference run's `η_S` bounds (`WeibullFit::eta_bounds`) give the
size of that shift. An error in `β_S` changes the width, not just the
location, and is not a pure scale; it is propagated by repeating the
posterior at the bounds of `β_S`, or by widening in quadrature when
`n_ref` is large against the data size. The reference run should be
several times larger than the data (here 1000 against 120).

## 4. Is a surrogate needed?

For `λ_ref` under the stresses of section 2's first list: **no.** There is
no Monte Carlo in the sampler, so there is nothing to replace.
A surrogate (Kennedy and O'Hagan 2001, [abstract]) is for a parameter that
is not a pure scale: the barrier energy, the exponent `n`, a field
acceleration `G`. For those, `t_BD` at the parameter must be simulated, and
the Monte Carlo cost per sampler step is the reason for M10. The question
reopens when the first such parameter is calibrated, with the failures of
section 2's second list as the other trigger.

## 5. Sampler and prior

**Sampler.** One parameter, so a deterministic **grid in `u = ln λ_ref`**
(4001 points over ±1.5 around the fit-based value). The grid is summed in
a fixed order, so the posterior is bit-identical across thread counts by
construction; the only parallel work is the two Monte Carlo runs, which are
bit-identical on their own (`tests/integrator_determinism.rs`). The mode must
fall inside the grid; the prototype asserts it.

For a second parameter: adaptive random-walk Metropolis with a per-chain
counter-based seed, with chains run in a fixed order, or a surrogate-driven
sampler if the cost needs one. It was not chosen now because no second
parameter exists to need it.

**Prior.** `p(λ) ∝ 1/λ`, flat in `ln λ`. [textbook]: a scale parameter
should have a prior unchanged by `λ → cλ`, so `p(cλ) · c = p(λ)`, which
forces `p ∝ 1/λ`. It is improper; the posterior is proper when at least one
failure is observed. It is `assumed: scale invariance`, a convention rather
than a measurement (`docs/data-provenance.md`). A prior with a measured
width would come from a dataset, which does not exist yet.

## 6. Result on synthetic data

One replicate (illustrative, `assumed` inputs): 120 times drawn at
`λ_true = 3.7e-3` from an independent seed, Type I censored at the 0.85
quantile of the true law (`failures ≥ 30`), against a 1000-sample reference.

| Quantity | Value |
|---|---|
| Maximum likelihood on the grid | 3.858e-3 |
| `weibull::fit` of the data (β free), `η_S / η̂` | 3.852e-3 |
| 95 % credible interval | [3.688e-3, 4.016e-3] |
| True value | 3.7e-3 |

The interval contains the maximum-likelihood value, the `weibull::fit`
value and the truth, which is the form of clause (c). The truth is near the
lower end because the data's own sampling fluctuation is a single draw; this
is not a coverage study (`docs/reports/m11-coverage.md` is the coverage
study of the Weibull bounds). The figures are the test's output at its
fixed seeds (`cargo test -p frenkel --test m11_calibration -- --nocapture`).

## 7. The dataset gap

As of `origin/main` @ `89d778b`, no row of `docs/data-provenance.md` lists
measured breakdown **times**. The digitized rows are Weibull slopes
`β(t_ox)` (Wu 2002, Nicollian 2007) and exponents. Times must not be
fabricated from slopes. Clause (c) therefore needs a table of raw or
censored times with their stress conditions: either found and entered with
a provenance row, or a statistics-only dataset such as Nelson 1972, read on
2026-12-06 (#702). That search, the real-data fit and the calibrated sourced
`Parameter` for that dataset are a follow-up. This slice leaves clause (c)
open.

The search (#264) found no open thin-film table. The Nelson check (#265)
stopped on 2026-11-08 because neither Nelson source could be read. Nelson
1972 was read on 2026-12-06 (#702): its Table I, p. 3, holds 76 complete
times in minutes at 26 to 38 kV, the 1982 book is not needed, and the paper
states no licence for the data, so the times are not transcribed until the
reuse terms are settled.
Both are recorded in `docs/literature/tddb-time-datasets.md`, which also notes
what a fluid fit would need: a stand-in law for `S` whose `β_S` has its
own source, since no simulated reference run exists for a fluid. A Nelson
fit would be statistics-only, so clause (c) stays open for a thin-film set
in any case.

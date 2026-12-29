# Weibull statistics

Method statement for `frenkel::stats::weibull` (issue #6, roadmap M1) and the
sample-size note. Citation marks follow `CONTRIBUTING.md` ("Citation marks").
Every input in this note and its tests is synthetic and generated in the test
from the seeded streams of `frenkel::rng`, so there is no dataset and no
`docs/data-provenance.md` row.

## 1. Distribution

```text
F(x) = 1 - exp(-(x/η)^β),   x > 0,   β > 0 (slope),   η > 0 (scale)
```

`η` is the 63.2 % point (`F(η) = 1 - 1/e`). Taking `ln(-ln(1-F))` gives the
straight line `β ln x - β ln η`, the Weibull plot. Source of the form:
W. Weibull, *J. Appl. Mech.* 18, 293 (1951) [unchecked]. The roadmap reading
list (Degraeve 1998, Stathis 1999) uses the same form for breakdown data; not
re-checked here.

## 2. Maximum-likelihood fit with right censoring

Data: `n` values `x_i`; `δ_i = 1` for a failure (observed breakdown),
`δ_i = 0` for a run stopped at `x_i` before breakdown (right-censored).
`r = Σ δ_i` failures. Failures contribute the density
`f = (β/η)(x/η)^(β-1) exp(-(x/η)^β)`, censored values the survival
`exp(-(x/η)^β)`, so [textbook]

```text
ℓ(β, η) = r ln β - rβ ln η + (β - 1) Σ_fail ln x_i - Σ_all (x_i/η)^β.
```

`∂ℓ/∂η = 0` gives the closed form

```text
η̂(β)^β = (1/r) Σ_all x_i^β,
```

and substituting it into `∂ℓ/∂β = 0` gives the profile score

```text
g(β) = Σ x_i^β ln x_i / Σ x_i^β - 1/β - (1/r) Σ_fail ln x_i = 0.
```

The first term is a weighted mean of `ln x` with weights `x^β`; its
derivative in `β` is the weighted variance (≥ 0), and `1/β` is strictly
decreasing, so `g` is strictly increasing and has at most one root. As
`β → 0`, `g → -∞`; as `β → ∞`, `g → ln x_max - mean_fail(ln x)`. So a finite
MLE exists **iff** `D = ln x_max - (1/r) Σ_fail ln x_i > 0`, i.e. unless every
failure sits at the largest value (for example all values equal). That case is
`WeibullError::Degenerate`. With `r = 0` the likelihood has no maximum
(`AllCensored`). The usual reference for these equations is A. C. Cohen,
*Technometrics* 7, 579 (1965) [unchecked]; they are derived here, not taken
from it.

Numerics: values are held as `y_i = ln x_i - ln x_max ≤ 0`, so every
`exp(β y_i) ≤ 1` and nothing overflows. The root of `g` is found in `ln β`
with the shared bisection `frenkel::numerics::bisect` (no second root finder;
`CLAUDE.md`, "a block is designed once"), after a doubling bracket search from
the moment estimate `β₀ = π/(√6 · sd(ln x))` of the failures (for a Weibull,
`ln x` has standard deviation `π/(β√6)` [textbook]).

Left- and interval-censoring are out of scope: nothing in M1 or M2 produces
them.

## 3. Confidence bounds: profile likelihood ratio

Two-sided 95 % bounds on each parameter are the set where its profile
log-likelihood is within `χ²₁(0.95)/2 = 1.9207…` of the maximum (Wilks'
theorem [textbook]; for lifetime data see J. F. Lawless, *Statistical Models
and Methods for Lifetime Data*, Wiley, and W. Q. Meeker and L. A. Escobar,
*Statistical Methods for Reliability Data*, Wiley 1998 [both unchecked]).

- `β`: the profile is `ℓ_p(β) = ℓ(β, η̂(β))` in closed form; each bound is a
  bisection in `ln β`.
- `η`: the profile `ℓ_p(η) = max_β ℓ(β, η)` needs an inner maximisation.
  `∂ℓ/∂β` at fixed `η` is `r/β + Σ_fail z_i - Σ z_i exp(β z_i)` with
  `z_i = ln(x_i/η)`; its derivative `-r/β² - Σ z_i² exp(β z_i)` is negative,
  so the inner maximiser is the unique root, found by bisection. Each bound is
  then an outer bisection in `ln η`.

If the profile does not fall below the threshold within a factor `e^40` of the
estimate (possible with very few failures), that side is reported as `0` or
`+∞`: the data do not bound the parameter there.

Rejected: Fisher-matrix (Wald) bounds, for their poor coverage at the
`n ≈ 10–30` that expensive runs give and because they are not invariant to
reparameterisation; bootstrap bounds, because they cost resamples and would
drag the RNG into the estimator. The level is fixed at 95 %.

## 4. Weibull plot

Rows are sorted by `x` (a failure precedes a censored value it ties with). For
the `j`-th failure the rank is Johnson's adjusted rank

```text
rank_j = rank_{j-1} + (n + 1 - rank_{j-1}) / (1 + k),   rank_0 = 0,
```

with `k` the reverse rank of that row among all `n` (`n` for the smallest,
`1` for the largest): L. G. Johnson, *The Statistical Treatment of Fatigue
Experiments*, Elsevier 1964 [unchecked]. With no censoring every increment is
`1` and `rank = i`. The plotting position is Benard's median-rank
approximation `F = (rank - 0.3)/(n + 0.4)`: A. Benard and E. C.
Bos-Levenbach, *Statistica Neerlandica* 7, 163 (1953) [unchecked].

CSV columns: `x, rank, F, ln_x, ln_neg_ln_1mF, censored`. `rank`, `F` and
`ln_neg_ln_1mF` are empty on censored rows; `censored` is `0` or `1`.

## 5. Area scaling (weakest link)

Split an area `A2 = m A1` into `m` disjoint copies of `A1`. Under the Poisson
(weakest-link) assumption the copies fail independently and the whole fails
when any copy does, so `1 - F_A2 = (1 - F_A1)^m` [textbook]. For non-integer
`m` the same follows from a Poisson defect count whose mean is proportional to
area. For a Weibull,
`(1 - F_A1)^m = exp(-m (x/η1)^β) = exp(-(x/η2)^β)` with

```text
η2 = η1 (A1/A2)^(1/β),   β unchanged.
```

`scale_cdf_to_area` computes `-expm1(m · ln1p(-F))` so small fractions keep
their precision; `Weibull::scaled_to_area` gives the `η2` form. The tests check
both against the closed form to `1e-12` and against each other.

## 6. Sample size

**Measured** by the seeded sweep in `crates/frenkel/tests/weibull.rs`
(`η = 2`, 500 replicates per cell; print with
`cargo test -p frenkel --test weibull -- --nocapture`). The table is the
RMS relative error of `β̂`, `sqrt(mean((β̂/β - 1)²))`, which includes the
small-sample bias of the MLE:

| n | complete, β = 1 | β = 2 | β = 5 | 30 % censored, β = 1 | β = 2 | β = 5 | `0.78/√n` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 0.364 | 0.397 | 0.403 | 0.494 | 0.438 | 0.519 | 0.247 |
| 30 | 0.161 | 0.158 | 0.168 | 0.213 | 0.217 | 0.192 | 0.142 |
| 100 | 0.079 | 0.081 | 0.078 | 0.112 | 0.108 | 0.104 | 0.078 |
| 1000 | 0.025 | 0.025 | 0.025 | 0.034 | 0.034 | 0.035 | 0.025 |

Mean relative bias of `β̂` (complete samples): about `+16 %` at `n = 10`,
`+5 %` at `n = 30`, `+1 %` at `n = 100`, and `≤ 0.2 %` at `n = 1000`.

**Hypothesis checked.** The asymptotic complete-sample variance
`Var(β̂) ≈ 6β²/(π² n)`, i.e. relative error `≈ 0.78/√n` independent of `β`
[textbook, from the Fisher information; not derived here], matches the sweep
to within a few percent at `n = 100` and `n = 1000`. At `n = 10` the measured
error is about 1.5 times larger and at `n = 30` about 1.1 times, mostly from
the upward bias. With 30 % Type I censoring the error is about 1.4 times the
complete-sample error at `n ≥ 100`.

Rule of thumb from these numbers: β to ±25 % (one standard deviation) needs
`n ≈ 10–15` complete samples; ±10 % needs `n ≈ 60–70`; ±5 % needs
`n ≈ 250`; ±2.5 % needs `n ≈ 1000`. With 30 % censoring multiply `n` by about
2.

**Coverage.** Over the 24 sweep cells, coverage of the nominal 95 % bounds
ranges from 0.914 to 0.962 (`β`) and 0.924 to 0.974 (`η`); the test accepts
`0.95 ± 4σ` with `σ = sqrt(0.95 · 0.05/500)`, i.e. `[0.911, 0.989]`. The
lowest values are at `n = 10` (0.914 for `β = 2` and `β = 5`): profile
likelihood bounds are slightly anti-conservative at the smallest samples.
The 1000-replicate study over Type I and Type II censoring, several censored
fractions and `n = 10, 30, 100`, with the 95 ± 2 % verdict per cell, is in
[`reports/m11-coverage.md`](reports/m11-coverage.md); it finds the bounds
anti-conservative at `n = 10` and under heavy Type II censoring.

## 7. Low-percentile failure probability (`stats::low_tail`, #352)

A fitted `(β, η)` on area `A1` and the weakest-link law of section 5 give the
failure probability at time `t` of a device of area `A2 = ρ A1`:

```text
F(t, A2) = 1 - exp(-ρ (t/η)^β)     computed as  -expm1(-exp(ln ρ + β (ln t - ln η)))
```

so `F ~ 1e-9` keeps full precision. The test checks it against the series of
`-expm1(-h)` for `h = 1e-9` to `1e-12` relative, and against
`scale_cdf_to_area` of the `ρ = 1` value to the same tolerance.

**Interval.** The 95 % interval is the profile-likelihood interval of `F`:
the range of `F` over the likelihood region
`{(β, η): 2(ℓ̂ - ℓ(β, η)) <= χ²₁(0.95)}` [unchecked, Wilks' theorem as in
section 3\]. Since `F` is one scalar, the one-degree-of-freedom threshold is
the right one, and the extremes of `F` over the region are exactly the ends of
that profile interval. The extremes lie on the boundary: at each `β` the `η`
range of the region is found by bracketing and bisection (`ℓ` is concave in
`ln η`), `F` is monotone decreasing in `η`, and the one-variable extremum
over `β` is scanned on a grid over the `β` range of the region and refined by
golden section. The curated issue proposed the two-degree-of-freedom region
`χ²₂(0.95)` for the `(β, η)` pair; projected onto `F` it is the simultaneous
region and over-covers, so it is kept only as `IntervalBasis::JointRegion`
(a conservative alternative, tested to contain the profile interval). The
rectangle `beta_bounds × eta_bounds` was rejected (it ignores the `β`-`η`
correlation) and so was a delta method on `ln F` (poor at `1e-9` with the plot
correlation). Where the region is unbounded in `β` the scan extends out to
`|ln β - ln β̂| = 20`, beyond which `F` is `0` or `1` to machine precision.

**Coverage.** `crates/frenkel/tests/low_tail.rs` draws the complete-sample
cells of the coverage study (`weibull_coverage::cells` and `draw`, 1000
replicates, no second harness) and counts how often the interval contains the
true `F = 0.01`. Measured at the commit of #352: `n = 10, 30, 100` give
0.937, 0.942, 0.945 for `β = 2` and 0.939, 0.949, 0.943 for `β = 5`, against a
nominal standard error of 0.0069. All lie in the study's `[0.93, 0.97]` band
(about two nominal standard errors from 0.95); the slight under-coverage at
small `n` matches section 6. Censored cells were not run for `F`.

**Support flag.** `extrapolated` is `true` when the point estimate is below
`1/n`, `n` being the number of samples of the fit (censored included): no
sample is expected to have failed that low, so the value rests on the Weibull
form alone. `1/n` is at least the smallest Benard position `0.7/(n + 0.4)`,
so the flag is the more cautious of the two rules.

**Regime warnings.** `regime_warnings(t_ox, layers, β)` flags inputs in the
regimes of `docs/literature/weibull-thickness.md`, section "Regimes that bend
the low-tail extrapolation": `t_ox < 2 nm`, `t_ox > 10.8 nm`, two or more
layers, `β̂ < 1`, `β̂ > 10`. It uses only that note's sources (Wu2002,
Degraeve1995 as replotted, Nicollian2007, plus the note's other `[read]`
sources). Wu, Stathis and Han 2000 and Wu and Suñé 2005 were read in #683
and supplied no threshold, so none of these regimes is taken from them. A warning is a flag only: it
does not change the probability or the interval, and the model of the regime
is out of scope.

## 8. Two-mode mixture (intrinsic plus extrinsic)

Code: `stats::mixture` (`fit_bimodal`, `scale_modes_to_area`). Tests and the
coverage sweep: `crates/frenkel/tests/mixture.rs`.

**Model.** The sample mixture `F(t) = (1-p) F_i(t) + p F_e(t)`: a fraction `p`
of the samples carries the extrinsic mechanism. The extrinsic mode is the one
with the smaller scale `η`, which fixes the label switching of the likelihood.
This is a modelling choice made here; competing risks
`1-F = (1-F_i)(1-F_e)` is a different model and is not fitted.

**Likelihood and optimiser.** Censored log-likelihood
`Σ_fail ln f(x) + Σ_cens ln S(x)` with the mixture density and survival,
maximised by EM [textbook; Dempster, Laird and Rubin, *J. R. Stat. Soc. B* 39,
1 (1977) and McLachlan and Peel, *Finite Mixture Models*, Wiley 2000, both
unchecked]. The M-step is a weighted censored Weibull fit per mode: the
weighted profile score for `β` has the form of section 2 and is strictly
increasing, so it is bisected on `ln β`. Starts are a fixed grid of splits of
the sorted sample (quantiles 0.1, 0.2, 0.35, 0.5); the admissible fit of
highest likelihood wins. No random number is used, so results are identical on
any thread count (tested bit for bit on 1, 2 and 8). The likelihood is
unbounded (a mode collapsing on one point), so a fit needs at least two
failures' weight in each mode and `β ∈ [0.05, 100]`.

**Bounds.** 95 % profile-likelihood bounds on `p` (logit scale), `β` and `η`
(log scale) of each mode, the profile maximised by EM with the parameter held
fixed. Wilks' theorem does not hold on the boundary of the parameter space
(`p → 0` or `1`; Self and Liang, *J. Am. Stat. Assoc.* 82, 605 (1987),
unchecked). `BimodalFit::bounds_regular` is `false` when any bound is
unbounded; read it before trusting the intervals.

**Single mode.** `fit_bimodal` returns `MixtureError::NotBimodal`, carrying
the one-Weibull fit, when no admissible two-mode fit exists or when AIC
(`2k - 2 ln L`, `k = 5` against `2`, as in `stats::model_selection`) does not
prefer the mixture.

**Area scaling.** For `r = A2/A1`: each mode by section 5 (same `β`,
`η r^(-1/β)`) [textbook]; the weight by `p' = 1 - (1-p)^r`; the curve rebuilt
as `(1-p') F_i' + p' F_e'`. The weight rule is **assumed**: under the
sample-mixture reading the extrinsic defects are Poisson in area, so the
chance that a sample of `r` times the area carries at least one is `1-(1-p)^r`
(the argument of section 5 applied to the defect count). It is not traced to a
paper. Tests: identity at `r = 1`; each mode equals `scaled_to_area`; the
curve equals the rebuilt mixture to `1e-12`; `r1` then `r2` equals `r1 r2`.
`ScaledModes::quantile` inverts the rebuilt curve by bisection on `ln x`
between the two scaled modes' quantiles, which bracket it. The CLI surface is
the `[mixture]` section (`docs/design/m6-cli.md`).

**Coverage (measured).** True `β_i = 4`, `β_e = 1.5`, `η_e = 1`; 200 replicates
per cell from keyed streams; Type I censoring where marked. Coverage counts a
refused fit ("not bimodal") as not covering. Standard error of a coverage at
95 % is about 1.5 % here. Reproduce with
`cargo test -p frenkel --test mixture coverage_sweep_full -- --ignored --nocapture`
(about four minutes on two cores).

| n | p | η_i/η_e | censored | fitted | not bimodal | irregular | cover p | β_i | η_i | β_e | η_e |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 0.1 | 10 | 0 | 200 | 0 | 0 | 0.945 | 0.915 | 0.950 | 0.930 | 0.895 |
| 100 | 0.1 | 3 | 0 | 177 | 23 | 4 | 0.800 | 0.815 | 0.840 | 0.735 | 0.755 |
| 100 | 0.3 | 10 | 0 | 200 | 0 | 0 | 0.940 | 0.925 | 0.970 | 0.945 | 0.920 |
| 100 | 0.3 | 3 | 0 | 199 | 1 | 4 | 0.920 | 0.920 | 0.950 | 0.915 | 0.935 |
| 300 | 0.1 | 10 | 0 | 200 | 0 | 0 | 0.970 | 0.925 | 0.945 | 0.920 | 0.935 |
| 300 | 0.1 | 3 | 0 | 200 | 0 | 0 | 0.965 | 0.950 | 0.950 | 0.935 | 0.970 |
| 300 | 0.3 | 10 | 0 | 200 | 0 | 0 | 0.950 | 0.950 | 0.960 | 0.965 | 0.935 |
| 300 | 0.3 | 3 | 0 | 200 | 0 | 0 | 0.955 | 0.950 | 0.955 | 0.915 | 0.905 |
| 300 | 0.1 | 10 | 0.3 | 200 | 0 | 0 | 0.955 | 0.945 | 0.960 | 0.930 | 0.955 |
| 300 | 0.3 | 10 | 0.3 | 200 | 0 | 0 | 0.930 | 0.950 | 0.950 | 0.945 | 0.935 |

Reading: at `n = 300`, and at `n = 100` with well separated modes, coverage is
near nominal, mildly low (0.90 to 0.93) for some `β_e` and `η_e` cells. At
`n = 100` with modes only a factor 3 apart and `p = 0.1` coverage is poor
(0.74 to 0.84), because 11 % of the replicates are refused as not bimodal and
the fit is weakly identified; that regime should not be trusted. The sweep
does not include a draw from #363's generator (to be added once #363 lands).

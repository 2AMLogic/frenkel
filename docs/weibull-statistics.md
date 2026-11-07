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

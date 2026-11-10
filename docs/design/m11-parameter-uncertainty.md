# M11 design note: propagating parameter uncertainty

Status: design note for issue #403, the shared primitive of the M11 parameter
uncertainty work (`crates/frenkel/src/stats/uncertainty.rs`). It settles how a
declared input uncertainty is propagated into a derived output and reported
apart from sampling uncertainty. Wiring into `stats::low_tail`,
`stats::projection`, rating and the CLI is separate work and is not done here.

Every claim is labelled **derived** (argued here), **tested** (a test in the
module) or **not traced**.

## 0. Verification status of citations

Marks are those of `CONTRIBUTING.md` ("Citation marks").

| Source | Mark |
|---|---|
| Joint Committee for Guides in Metrology, JCGM 100:2008, *Evaluation of measurement data: Guide to the expression of uncertainty in measurement* (first-order propagation law, independent inputs) | [unchecked]. The law is derived in section 2, not taken from the guide. |
| JCGM 101:2008, Supplement 1, propagation of distributions by Monte Carlo | [unchecked]. Named only as the fallback for a case first order cannot cover; out of scope here. |
| The delta method and the second-order variance term for a Gaussian input | [textbook]: derived in sections 2 and 3. |
| Wu et al., IBM J. Res. Dev. 46(2/3), 287 (2002), doi:10.1147/rd.462.0287 | [read], by `kinetics/power_law.rs`. Used only for the form `T_BD ∝ V^(−n)` of the check in section 5. |

## 1. What is propagated

A declared input is a `Parameter` plus either an absolute standard
uncertainty (its own, or an override) or a finite set of alternative sourced
values, each with a citation key. The output is a positive scalar `y = f(x)`.
Three variances of `ln y` are reported: **sampling** (supplied by the caller,
as reported today), **parameter** (new) and **combined**. The sampling and
parameter parts come from different sources of randomness (the data, and the
inputs the model was given), so the combined variance is their sum
(**derived**).

Each input has a status, and the output lists it: `declared`, `exact`
(`Some(0.0)`) or `assumed-no-uncertainty` (`None`). The last is never turned
into an interval. It is counted as exact, and the output names it, so a
reader sees which inputs contribute nothing because nothing is known, not
because nothing varies (**tested**).

## 2. The baseline: first order in log space

Write `g(x) = ln f(x)` and let the inputs be independent with means `x_i` and
standard deviations `σ_i`. Expanding to first order about the means,

```text
g(x + δ) ≈ g(x) + Σ_i (∂g/∂x_i) δ_i,    Var(g) ≈ Σ_i (∂g/∂x_i)² σ_i²
```

since the cross terms vanish when the `δ_i` are independent (**derived**).
Log space is chosen because the outputs here are lifetimes and rates that
span decades, and a relative error is the natural size of an error in such a
quantity. The interval on `y` is `y·exp(∓k·sd)`, positive by construction.
When `ln y` is linear in a Gaussian input the result is exact, not an
approximation (section 5).

The derivative is a four-point central difference, deterministic, with a step
of 1e-3 of the input scale (`x` for a linear input, `ln x` for a log input).
It needs `f` finite and positive a few thousandths away from the nominal
point. No random numbers and no parallelism are used, so the result does not
depend on the thread count (**tested**: the same bits from several threads).

The reported sensitivity is `∂ln y/∂x` for a linear input and `∂ln y/∂ln x`
for a strictly positive input on the log scale. The variance is the same
either way, because `∂ln y/∂ln x = x ∂ln y/∂x` and the log-scale uncertainty
is `σ/x` (**derived**). A zero or negative value on the log scale is refused
with a typed error, since `ln x` is undefined (**tested**).

### Alternatives

An alternative sourced value is not a standard deviation, and assigning it
one (for example a uniform distribution over the range) would be a choice the
sources do not make. Alternatives are therefore propagated by evaluating `f`
at each alternative with the other inputs at their nominal values. The output
is the minimum and the maximum, each with the alternative responsible (its
citation key), and it is reported apart from the variance split
(**tested**).

## 3. Where first order is adequate and where it is not

`stats::low_tail` rejected a delta interval on `ln F` for the fit's own
`(β, η)`. That objection is about estimates from one fit, which are strongly
correlated and whose tails are heavy. It does not apply to separately
declared, independent inputs, and the two cases are kept apart (section 4).

For one input `x ~ N(μ, σ²)` and a smooth `g`, keeping the second-order term
of the Taylor expansion adds `½ g''² σ⁴` to the variance, whose leading term
is `g'² σ²` (**derived**: the variance of `g'δ + ½g''δ²` for Gaussian `δ`,
using `Var(δ²) = 2σ⁴` and `Cov(δ, δ²) = 0`). The relative correction is

```text
r²/2,    r = |g''| σ / |g'|
```

The module reports `r` for each declared input and calls first order
adequate when `r ≤ 0.2`, a correction of 2 % of the variance
(`LINEARITY_LIMIT`; **tested**: `ln y = 2 ln x` with `σ = 0.5` at `x = 1`
gives `r = 0.5` and is flagged). The rule says first order is adequate when
the uncertainty is small against the scale on which `g` bends. It is not
adequate when:

- `σ` is large relative to the value, so `r` approaches 1 (a relative
  uncertainty of tens of percent on an input the output depends on as a high
  power);
- the alternatives span orders of magnitude, which is why alternatives are
  evaluated, not differentiated;
- `f` is not smooth over the interval, for example near a limit or a
  validity boundary.

The reported `r` is a local check at the nominal point. It does not prove
adequacy over the whole interval. **Not traced:** a coverage study of the
interval against a Monte Carlo propagation; a case that needs one is the
trigger to build it. The fallback if a case fails the check is a
deterministic grid or Gauss quadrature over the input, which is thread-count
independent. It is not built here.

## 4. Independence

Question 2: is independence acceptable, or is a correlation field needed?
For independent declared inputs the cross terms are zero (section 2). With a
correlation `ρ_ij` they add `2 Σ_{i<j} (∂g/∂x_i)(∂g/∂x_j) ρ_ij σ_i σ_j`.
The decision is **independent, stated in every result**
(`INDEPENDENCE`), and **no correlation field**. Reasons:

1. The inputs declared by hand are separately sourced constants and exponents.
   Nothing in the tree gives a correlation between two such sources.
2. The case that does need one, parameters estimated together from one data
   set, already has its own treatment: the joint region of the fit (see
   `stats::low_tail`, `IntervalBasis::JointRegion`). Declaring those as
   independent inputs would repeat the error `low_tail` rejected, so they
   must go through the fit's own interval.
3. A correlation with no source is an assumed number. Adding the field would
   invite one.

If an input pair from a single source appears that the fit's region does not
cover, the field is added with that case as its test. This note does not
show one.

## 5. First application: the power-law time-scale ratio

For two stresses `V1`, `V2` the power law `T_BD ∝ V^(−n)`
(`kinetics/power_law.rs`) gives `t2/t1 = (V1/V2)^n`, so

```text
ln(t2/t1) = n (ln V1 − ln V2)
```

is linear in `n`, `ln V1` and `ln V2`. The sensitivities are `ln(V1/V2)` for
`n`, `n` for `ln V1` and `−n` for `ln V2`, and every second derivative is
zero, so first order is exact for Gaussian `n` and the parameter standard
deviation of `ln(t2/t1)` is `|ln(V1/V2)| σ_n` (**derived**). The tests check
the sensitivity row and the standard deviation against these closed forms at
a relative tolerance of 1e-12, with `V1` and `V2` as log-scale inputs and
`σ_n` declared. The ratio is a function the test supplies, since the exponent
is a `Parameter` in `power_law.rs` already (`N_REF`); no change to that file
was needed. `N_REF` states no uncertainty, so it is reported as
`assumed-no-uncertainty` until a sourced value gives one.

## 6. Application to the low-tail result: what the uncertain input is

Issue #404. `stats::low_tail` reports `F(t, ρ)` with a profile-likelihood
interval, the sampling uncertainty of the fit. The question: what is the
uncertain input for a *fitted* sample? A published `β(t_ox)` line is not an
independent measurement of the fit's `β`, since the fit has its own slope, so
declaring the fit's `β` as an input with a literature `σ` would count the same
slope twice.

Two readings were weighed.

1. **Thickness scaling.** Take `β` at another thickness through a `β(t_ox)`
   relation. It needs a model that does not exist in the tree (`Query.t_ox`
   only selects warnings), and the literature note shows the sources disagree
   on it by up to about 0.5 in `β`. Building it would be a modelling project of
   its own and is out of scope.
2. **Anchor and extension slope.** The data fix the scale where they are dense,
   at the fitted `p_a` quantile `(t_a, H_a = −ln(1−p_a))`. The cumulative
   hazard is then carried to the query by a slope `b`:

   ```text
   H(t, ρ) = ρ H_a (t/t_a)^b
   ```

   At `b = β̂` this is the fitted Weibull exactly (**derived**: `ln H_a −
   β̂ ln t_a = −β̂ ln η̂`), so the point estimate is unchanged. The declared
   input is `b`: a `σ_b` for the departure of the tail slope from the fitted
   one, or alternative sourced slopes (the published lines at a stated
   thickness).

**Decision: reading 2.** Reasons: it needs no new model; the fit's sampling
error in `β̂` stays in the profile interval while the declared part covers only
what the data cannot, the slope below the anchor, so the two are independent
and add (section 1); and a published line enters as an alternative value, which
section 2 already propagates without assigning it a distribution.

`ln F` is not linear in `b` (`F = 1 − e^{−H}`), but for `F ≪ 1` it is, with
sensitivity `ln(t/t_a)`, and the curvature check of section 3 reports where
that fails. The sensitivity is zero at `t = t_a`: the anchor is exactly known,
so the parameter part vanishes there (**tested**: an alternative equal to the
fit adds nothing).

**Combination** (**derived**, the asymmetric sampling interval `[L, U]` kept):
with `dl = ln(F/L)`, `du = ln(U/F)` and `dp = 1.96 sd_par`, the combined
interval is `[F exp(−√(dl²+dp²)), F exp(√(du²+dp²))]`. For Gaussian parts this
is the 95 % interval of the sum. A range of alternatives widens each side by the
extra log distance to the smallest and largest `F` over them, linearly, since a
range has no weights.

**Not claimed.** The anchor quantile (0.1, assumed) changes the meaning of
`σ_b`, which is the slope uncertainty between anchor and query; a declaration
is only as good as its source. Coverage is measured in
`docs/reports/m11-parameter-uncertainty.md` against a known declared
distribution, not against nature.

# M5 design note: coupling the non-linear contact to the grown spot conductance

Status: design note for #857, written with the code it describes. Code:
`crates/frenkel/src/conduction/qpc.rs` (the coupled contact),
`crates/frenkel/src/conduction/stack.rs` (`SpotLaw`,
`SpotModel::coupled`). Tests: `crates/frenkel/tests/conduction_qpc.rs`,
`crates/frenkel/tests/conduction_stack.rs`,
`crates/frenkel/tests/m5_linder2001.rs`. Comparison:
`docs/validation/m5-linder2001.md`, section 6b.

It settles the item the M5 roadmap row lists as open after #851: "a spot
law that couples a non-linear contact to the grown conductance (a design
decision, not a fit)". It adds one opt-in law and no parameter.

## 0. Verification status of citations

Citation marks as in `CONTRIBUTING.md`. Every source used here is already
marked **[read]** in the tree, and this note takes from each only what the
tree records; no paper was re-read for it.

| Source | Status | Used for |
|---|---|---|
| E. Miranda, D. Jiménez and J. Suñé, *Appl. Phys. Lett.* 98, 253504 (2011) | [read] in `docs/design/m5-thermal.md` section 0 | Eq. 1, `G_BD(t) = G_BD0 exp(alpha t)`: the spot conductance is what grows (section 3) |
| F. Palumbo, S. Lombardo and M. Eizenberg, *J. Appl. Phys.* 115, 224101 (2014), doi:10.1063/1.4882116 | [read] in `docs/design/m5-thermal.md` section 0 (Eqs. (3), (5), (6) checked against the typeset copy in #119 and #683) | Eq. (3), `d ln I_BD / dt = alpha`, as recorded in the M5 note section 4; Eq. (2), as recorded in its section 2.1 (section 3) |
| S. Lombardo et al., *J. Appl. Phys.* 98, 121301 (2005), doi:10.1063/1.2147714 | [read] (#702) | The QPC as a candidate post-breakdown spot, with no criterion for choosing between the candidates (p. 121301-30); two branches, and no more |
| J. H. Stathis, *IBM J. Res. Dev.* 46(2/3), 265 (2002), doi:10.1147/rd.462.0265 | [read] (`docs/literature/m5-compliance-trend.md`) | A hard breakdown "shows a roughly ohmic I–V of about 10 kΩ when the damage stays local" (pp. 278–279): the ohmic branch at large conductance |
| B. P. Linder et al., Symp. VLSI Technology 2001, 93–94, doi:10.1109/VLSIT.2001.934965 | [read] (#683) | The measured leakage the law is compared with (`docs/validation/m5-linder2001.md`) |
| Landauer two-terminal formula | [textbook], derived in `docs/design/m4-conduction.md` section 3.1; the closed form with a logistic transmission [re-derived] there (#37) | The fixed contact (section 2) |

## 1. The problem

M5 grows a post-breakdown spot conductance `G_BD` (Miranda et al. 2011,
Eq. 1 [read]; Palumbo et al. 2014, Eq. (3) [read]) and hands it to M4's
circuit as `Spot::g_spot`. M4 selects the spot's conduction branch from it:
`Qpc` below the cut-off `g_c G0`, `Ohmic` at and above it
(`docs/design/m4-conduction.md` section 3.2). On the ohmic branch the spot
is `I = G_BD V_c`, so the grown conductance is the current. On the QPC
branch it is not: the current is the fixed contact's,
`I_QPC(V_c)` of `QuantumPointContact::current`, and `G_BD` only selects the
branch. The stack module says so ("it is **not** forced equal to the
contact's own zero-bias conductance; keeping them consistent is the
caller's"), and no caller could keep it consistent, because nothing set the
contact's mode count from `G_BD`.

Three consequences:

- Within the QPC branch the growth law has no lever on the current, which
  contradicts the picture the law was read from: the current rises after
  breakdown because the spot, and so its conductance, grows (Miranda et al.
  2011 [read]; Palumbo et al. 2014 grow `I_BD` itself).
- A fixed contact runs out of modes. In the Linder 2001 comparison at
  `g_c = 1 G0` the example's contact cannot carry `130 µA` within `3.4 V`
  and the run fails (`TargetUnreachable`,
  `docs/validation/m5-linder2001.md` section 6).
- The comparison names the spot law as one of two possible contributors to
  its discrepancy (its section 7): the ohmic spot initialized at the clamp
  leaks `0.48 I_lim` at `1.2 V` before it grows at all, above every measured
  P90. A spot whose conductance rises with bias could carry the limit at the
  stress voltage and far less at the read.

## 2. Derivation of the coupling

The fixed contact (`docs/design/m4-conduction.md` section 3.1, [re-derived]
in #37; zero temperature, symmetric split of the bias, `N` modes through a
logistic transmission `T(E) = 1 / (1 + e^{-alpha (E − Phi)})`):

```text
I_QPC(V) = (2 q N / (h alpha)) L(x, u)
L(x, u) = ln[ (1 + e^{x+u}) / (1 + e^{x-u}) ]
x = alpha (E_F − Phi) = −alpha phi_rel,   u = alpha q V / 2,   G0 = 2 q^2 / h
G_QPC = dI_QPC / dV |V=0 = N G0 sigma(x),   sigma(x) = 1 / (1 + e^{−x})
```

The coupling asks for one thing: the contact's zero-bias conductance is the
grown conductance,

```text
G_QPC = G_BD,   that is   N(G_BD) = G_BD / (G0 sigma(x)),
```

with `phi_rel` and `alpha` kept. Substituting `N` and using `2 q N / (h alpha)
= G_BD / (alpha q sigma(x))` and `V = 2 u / (alpha q)`:

```text
I(V; G_BD) = G_BD V · F(x, u),    F(x, u) = L(x, u) / (2 u sigma(x))
```

The current is the ohmic `G_BD V` times a shape factor `F` that depends on
the barrier (`x`) and the bias (`u`) and not on `G_BD`. Properties, derived
here from the closed form:

- **Slope.** `dI/dV = G_BD [sigma(x+u) + sigma(x−u)] / (2 sigma(x))`
  (the derivative of `L` in `u` is `sigma(x+u) + sigma(x−u)`), which at
  `u = 0` is exactly `G_BD`. So on both branches, coupled and ohmic,
  `Spot::g_spot` is now the small-signal conductance at zero bias, as its
  documentation always said.
- **Monotone.** `sigma(x−u) / sigma(x) = e^{−u} (1 + e^x) / (1 + e^{x−u}) >= e^{−u}`,
  so `dI/dV >= G_BD e^{−u} > 0`: strictly increasing for `G_BD > 0`, and
  the series solve of `conduction::stack` keeps its unique root.
- **Odd, zero at zero.** By construction (the sign is applied last, as in
  the fixed contact).
- **Limits of the shape.** `F -> 1` as `u -> 0`. Closed barrier
  (`x -> −inf`): `L / sigma(x) -> e^u (1 − e^{−2u})`, so
  `I = G_BD V sinh(u) / u`, the `sinh` form of the M4 note with
  `I0 = G_BD / alpha_V`. Open barrier (`x -> +inf`): `L -> 2u`, `F = 1`,
  ohmic. A barrier top at `E_F` (`x = 0`): `L = u` exactly, `F = 1`, ohmic
  with `N = 2 G_BD / G0`.
- **Sign of the nonlinearity.** `d²L/du² = sigma'(x+u) − sigma'(x−u)` with
  `sigma'` even and largest at zero, so `L` is convex in `u` for `x < 0` and
  concave for `x > 0`: a barrier above `E_F` carries more than the ohmic
  `G_BD V` at finite bias (`F > 1`, supra-ohmic), a barrier below it less
  (`F < 1`), for the same zero-bias conductance.

For the `[circuit]` example's contact (`phi_rel` `0.1 eV`, `alpha` `20` per
eV, so `x = −2` and `u = 10 V`): `F = 3.50` at `1.2 V`, `3.86` at `2.5 V`,
`3.95` at `3.4 V`. The barrier is not deep enough for the `sinh` regime
(`e^{x+u} << 1` fails at these biases), so the nonlinearity is mild: the
ratio `I(2.5 V) / I(1.2 V)` is `2.3`, against `2.08` for an ohmic spot.

## 3. Which contact parameter follows the grown conductance, and why

**Decision: the mode count `N`.** `phi_rel` and `alpha` stay the contact's.

- `N` is the geometric parameter. In the Landauer picture a constriction
  carries one mode per transverse state below `E_F` ([textbook]; for a hard
  wall of width `w`, `E_n = h² n² / (8 m w²)` and `N ≈ k_F w / pi` per
  spin), so the count is the constriction's width. That is the "size"
  Lombardo et al. (2005, p. 121301-30, [read]) name as the QPC's defining
  property ("a quantum point contact whose size is smaller than the Fermi
  wavelength of the cathode electrons").
- Growth is geometric. Miranda et al. (2011, [read]) attribute the current
  rise after breakdown to the growth of the spot and hence of its
  conductance; Palumbo et al. (2014, Eq. (2), as recorded in the M5 note
  section 2.1) grow the current through the cross-section `A` of the path,
  `dI_BD/dt = a I_BD (1/A) dA/dt`. A wider path is more modes.
- `phi_rel` and `alpha` are the barrier's electronic structure: the height
  of its top above `E_F` and its curvature. No source read says that a
  widening constriction lowers or sharpens its barrier, and assuming that
  it does would be a second, unsourced law (section 4, alternative B).
- The zero-bias conductance is linear in `N`, so the map is one-to-one,
  closed form and unbounded: `N = G_BD / (G0 sigma(x))` is defined for
  every finite `G_BD >= 0`. The API already takes `N` as a real "effective
  mode count", so nothing new is needed to express a fractional one.
- One lever, not two. With `N` fixed by `G_BD` the contact has two free
  parameters (`phi_rel`, `alpha`) instead of three, and neither is fitted
  here.

`QuantumPointContact::coupled_modes` returns `N(G_BD)`. For the example's
contact it is `G_BD / (0.119 G0)`: at the Linder `10 µA` limit the coupled
spot stops at `0.105 G0`, under one mode, a QPC in the sense of Lombardo et
al.; at `30 mA` it stops at `4.8e5 G0`, `4.1e6` modes, where the law is a
nonlinear spot with the logistic-transmission shape and nothing quantum.

## 4. Alternatives considered

| | What follows `G_BD` | Supported range | Trade-offs |
|---|---|---|---|
| **A. Mode count `N` (chosen)** | `N = G_BD / (G0 sigma(x))` | every finite `G_BD >= 0` | The shape `F` does not change as the spot grows: a spot of `1e6` modes is as supra-ohmic as one of a fraction of a mode. Physically crude at large `G_BD`, where the ohmic branch (Stathis 2002 [read]) is the better description; the cut-off `g_c` decides between them, as before |
| B. Barrier height `phi_rel` | `sigma(x) = G_BD / (N G0)`, `x = ln(G_BD / (N G0 − G_BD))` | `0 <= G_BD < N G0` | A ceiling. The growth law can cross `N G0` (the Linder `30 mA` run reaches `4.8e5 G0`), and the law would have to stop there with a new error. Appealing in that the shape becomes ohmic as `G_BD -> N G0`, but no source read ties the barrier height to growth, and `N` would be a third input sized to avoid the ceiling |
| C. Curvature `alpha` | `F(x, u)` through `u` | any | No physical reading: the curvature is not a size, and the sign of the change is not motivated |
| D. The fixed contact (legacy) | nothing; `G_BD` selects the branch only | any | The default before #857. Within the branch the growth law has no lever on the current, and a contact of few modes cannot carry a large limit (section 1) |
| E. The ohmic spot | `I = G_BD V`, linear | any | The baseline of every M5 test and of the Linder comparison; no nonlinearity; misses the measured leakage by `26x` to `408x` (#851) |
| F. A new empirical law (a power of `V`, a `sinh` with free `I0` and `alpha_V`) | — | — | No source read gives one for a gate oxide; it would be an invented law, which `CONTRIBUTING.md` reserves to the operator |

A and B could be combined (both `N` and `phi_rel` follow), but two
parameters cannot be fixed by one conductance without a second relation,
and no source read gives it.

## 5. Supported range and its boundaries

| Case | Behaviour | Where checked |
|---|---|---|
| `G_BD = 0` | `N = 0`, `I = 0` and `dI/dV = 0` at every finite bias, whatever the barrier; the spot carries no current, and a current-driven solve returns `TargetUnreachable` | `conduction_qpc.rs` `coupled_contact_at_the_boundaries_of_the_design`, `coupled_contact_beyond_the_overflow_of_the_exponential`; `conduction_stack.rs` `the_coupled_spot_at_its_boundaries_and_the_cut_off` |
| `0 < G_BD < inf` | Supported without ceiling; `I` is exactly proportional to `G_BD` (doubling it doubles the current) | same |
| Barrier above `E_F` (`x < 0`) | Supra-ohmic, `F > 1`. While the bias window stays well below the barrier (`u << −x`), `F` grows like `sinh(u) / u`; far above it (`u >> −x`), `F` tends to the constant `1 / (2 sigma(x))`. The current, the differential conductance and `coupled_modes` are formed with the binary exponents apart from the mantissas (`scaled_product`), so they leave the range of `f64` only where their own value does: then the current and the differential conductance return `QpcError::NonFiniteResult` and `coupled_modes` returns `+inf` | `conduction_qpc.rs` `coupled_contact_at_the_boundaries_of_the_design`, `coupled_contact_beyond_the_overflow_of_the_exponential`, `coupled_contact_overflows_only_where_the_result_does`, `coupled_contact_keeps_the_scale_of_the_whole_product`; `conduction_stack.rs` `a_reachable_clamp_is_not_lost_to_underflow` |
| Closed barrier (`x <= −745`, `sigma(x)` underflows; `x = −inf`) | For `u << −x`, the `sinh` law `I = G_BD V sinh(u) / u`. `coupled_modes` is `0` at `G_BD = 0`; otherwise it is `G_BD e^{−x} / G0` where that fits in `f64` (a small `G_BD`) and `+inf` where it does not (always at `x = −inf`) | same |
| Barrier top at `E_F` (`x = 0`) | Exactly ohmic, `N = 2 G_BD / G0` | same |
| Open barrier (`x → +inf` at fixed `u`) | Ohmic at `G_BD`. When both `x` and `u` overflow for finite inputs, the fraction of the bias window above the barrier still determines the current | same |
| `G_BD` negative or not finite | `QpcError::InvalidSpotConductance` from the current, the differential conductance, `coupled_modes` and the branch selection; never a value or a branch | same |
| Numerical tolerance of the slope | Exactly `G_BD` from the differential conductance at `V = 0`; `I / V` at `u = 1e-6` ([`ZERO_BIAS_U`]) within `1e-9` ([`ZERO_BIAS_REL_TOL`]), the fixed contact's tolerance, over `x` from `−12` to `9` and `G_BD` from `1e-6 G0` to `1e6 G0` | `conduction_qpc.rs` `coupled_slope_at_zero_bias_is_the_grown_conductance` |

The ratio `L / sigma(x)` is computed as `(1 + e^{−x}) L` in an arrangement
that keeps the closed-barrier limit (`window_over_sigma`, module docs of
`conduction::qpc`), and agrees with the plain ratio to `1e-13` wherever
both are finite. The two ratios `sigma(x ± u) / sigma(x)` of the
differential conductance (`sigma_ratio`) lie, apart from one exponential, in
`[1/2, 2]`. Both helpers return that exponent separately, and it is combined
with every other factor at once, so no intermediate product overflows or
underflows. Below `u = 1e-9` the shape is `1` to double precision and the
contact is evaluated as ohmic. In a narrow window straddling the barrier top
(`u <= 1`) `L` is formed as `ln_1p(sigma(x − u) (e^{2u} − 1))`, without the
cancellation of two softplus terms.

The current and its slope have separate overflow limits. At `x = -740`,
`alpha = 1480/eV` and `V = 1 V`, the upper edge of the window meets the
barrier. For `G_BD = 1e-12 S`, the current is approximately
`G_BD exp(740) ln(2) / 1480` in amperes, about `1.118e306 A`. The slope
is approximately `G_BD exp(740) / 4`, about `5.97e308 S`, so only the
derivative returns `QpcError::NonFiniteResult`.

If the full dimensionless width `2u` exceeds the range of `f64`, the current
uses the fraction of the energy window `[−q|V|/2, q|V|/2]` above the
barrier. The correction from the logistic transmission is at most
`ln(2)/(2u)` in this fraction. For a barrier at or above the upper edge,
the current itself overflows for every positive representable `G_BD` at
these widths. The regression `coupled_contact_keeps_a_finite_current_across_extreme_bias_windows`
checks the large-bias limit for both signs of `x`, and
`an_extreme_window_retains_the_fraction_above_the_barrier` checks barriers
at the edges and inside the window.

## 6. The branch transition

The selector is unchanged: `Qpc` if `G_BD < g_c G0`, `Ohmic` at and above
it, and a spot exactly at the cut-off is ohmic
(`BranchThreshold::select`). With the coupled law the QPC branch is the
coupled contact. So:

- **Zero bias is continuous at the cut-off.** Both branches have the slope
  `G_BD` there.
- **Finite bias is not, except at `x = 0`.** At a fixed `V_c` the current
  goes from `G_BD V_c F(x, u)` just below the cut-off to `G_BD V_c` at it,
  and the direction of the step depends on the barrier:

  | Barrier | `F` | Current at a fixed `V_c` | Spot voltage at a fixed current |
  |---|---|---|---|
  | Top above `E_F` (`x < 0`) | `> 1` | steps down | steps up |
  | Top at `E_F` (`x = 0`) | `= 1` | continuous | continuous |
  | Top below `E_F` (`x > 0`) | `< 1` | steps up | steps down |

  At a subnormal cut-off the resistance `1 / G_BD` can overflow. The
  stack then evaluates the ohmic current directly as `G_BD V_c`. With
  `g_c = 1e-305 G0` the example contact carries about `2.60e-309 A` at
  `1 V` one representable conductance below the cut-off and `7.75e-310 A`
  at the cut-off.

  For the example's contact (`x < 0`, as in the Linder comparison) `F` is
  `3.5` at `1.2 V` and `3.9` at `2.5 V`, so at the clamp of a growth run the
  spot voltage steps up, and with it the spot temperature and the rate, at
  the sample that crosses. This is a property of M4's two formulas
  (`docs/design/m4-conduction.md` section 3.2: a choice between two
  formulas with an `assumed` cut-off), not of the coupling; the fixed
  contact steps at the cut-off too. The `x < 0` case is tested at one ulp
  either side of the cut-off on both drive modes
  (`the_coupled_spot_at_its_boundaries_and_the_cut_off`) and shown in the
  Linder case at `g_c = 1 G0`, where the `65 µA` and `130 µA` spots cross to
  ohmic as they grow and stop where the ohmic spots stop
  (`docs/validation/m5-linder2001.md`, section 6b).
- **A crossing needs voltage headroom.** Growth raises `G_BD`, so a spot
  leaves the coupled branch at most once. A current drive is solved only up
  to its ceiling `v_max`: for an isolated spot the target `I` is reachable
  on the coupled branch if `I <= G_BD v_max F(x, u(v_max))`, and on the
  ohmic branch if `I <= G_BD v_max`. With `F > 1` a target between the two
  at the cut-off is met just below it and is `TargetUnreachable` at it: with
  the example's barrier, `g_c = 1 G0`, `v_max = 1 V` and `I = 2 G0 x 1 V`,
  the solve gives `0.675974 V` one representable conductance below the
  cut-off and fails at it, where the most the spot carries is `77.481 uA`
  against `154.962 uA` (`crossing_the_cut_off_needs_voltage_headroom`).
  The coupled contact does not run out of modes, as the fixed contact does,
  but it too can miss a target at a small `G_BD`. The Linder runs have the
  headroom for their crossings.
- **Where the cut-off sits** is still `assumed`. Near `1 G0` lies the
  conductance of Stathis 2002's roughly ohmic hard spot (`10 kΩ`, `1.3 G0`),
  which makes `1 G0` a natural place to look for the transition; the Linder
  comparison runs the coupled law there and above every conductance the
  case reaches.

## 7. What is measured, fitted, assumed

| Item | Status |
|---|---|
| `N(G_BD) = G_BD / (G0 sigma(x))` | Formula, this repository's decision (this note, section 2); not a quoted equation |
| `G0` | Computed from CODATA constants (`CONDUCTANCE_QUANTUM`) |
| `phi_rel`, `alpha` | Caller inputs, `assumed`; the comparison uses the `[circuit]` example's (`0.1 eV`, `20` per eV), unchanged |
| `g_c` | `assumed`, as before (`docs/design/m4-conduction.md` section 3.2) |
| Cut-offs of the Linder comparison | `assumed`: `1e10 G0`, above every conductance the case reaches, and the sweep's `1 G0` |
| Anything fitted to the Linder leakage | Nothing. The comparison is run with the example's contact and reported whatever it shows |

Rows: `docs/data-provenance.md`, "M5 Linder 2001 coupled-spot inputs (#857)"
and the QPC rows above it.

## 8. Reuse (a block is designed once)

No new solver, quadrature or constant. The coupled current is the fixed
contact's closed form with its mode count substituted; it reuses `window`,
`window_below` and `softplus` of `conduction::qpc` and adds two private
ratios. The series solve, `compliance::StackCircuit` and
`compliance::read_out` exercise the law through the same `SpotModel`.
An overflowing trial current or terminal voltage can still bracket a
finite root. When the midpoint of a narrow bracket misses the drive's
residual tolerance, the solver checks the endpoints and refines within
that bracket if needed. For a current drive, the usable voltage range
ends where `V_c + R_s I_target` would overflow. If the residual in
`I_tot` would overflow the series drop at a reachable root, the stack
uses the imposed current for the terminal voltage.
Neither sibling engine exports a Landauer integrator or a
scalar root finder (`CONTRIBUTING.md`, Tier A table), so there was nothing
to take.

## 9. Verification plan

Reference values are computed in the tests from the closed form, never
from simulator output.

| Property | Covered by |
|---|---|
| Slope at zero bias is `G_BD`, over barriers and conductances | `conduction_qpc.rs` `coupled_slope_at_zero_bias_is_the_grown_conductance` |
| Zero at zero, odd, strictly increasing, even differential conductance | `conduction_qpc.rs` `coupled_iv_is_zero_at_zero_odd_and_monotone` |
| Equals the fixed contact at `N(G_BD)` | `conduction_qpc.rs` `coupled_current_is_the_fixed_contact_at_the_derived_mode_count` |
| Boundaries: zero, proportionality, closed, open, `x = 0`, errors | `conduction_qpc.rs` `coupled_contact_at_the_boundaries_of_the_design`; unit tests of `window_over_sigma` and `sigma_ratio` |
| Above the overflow of `e^u` (`u > 709`): the differential conductance is the slope of the current where that is finite, an error where the result overflows; `G_BD = 0` gives `0` everywhere | `conduction_qpc.rs` `coupled_contact_beyond_the_overflow_of_the_exponential`; unit test `sigma_ratio_stays_finite_beyond_the_overflow_of_the_exponential` |
| The opt-in changes only the QPC branch; fixed and ohmic paths give their former bits | `conduction_stack.rs` `the_coupled_law_changes_only_the_qpc_branch`; `m5_linder2001.rs` `the_coupled_law_is_bit_identical_to_the_baseline_below_its_cut_off` |
| Through the stack solve on both drive modes, with a series element and background columns | `conduction_stack.rs` `the_coupled_spot_has_its_grown_conductance_through_the_stack_solve` |
| The voltage headroom a crossing needs | `conduction_stack.rs` `crossing_the_cut_off_needs_voltage_headroom` |
| The starting branch is the first sample's; an invalid limit is a growth error | `m5_linder2001.rs` `the_starting_branch_is_that_of_the_first_sample`, `an_invalid_limit_is_a_growth_error` |
| The step at the cut-off on both drive modes and at a subnormal cut-off | `conduction_stack.rs` `the_coupled_spot_at_its_boundaries_and_the_cut_off`, `a_subnormal_cut_off_still_carries_ohmic_current` |
| A finite current with an overflowing slope | `conduction_qpc.rs` `coupled_contact_keeps_the_scale_of_the_whole_product` |
| Overflow at the ceiling and the limit of the terminal voltage | `conduction_stack.rs` `an_overflowing_ceiling_does_not_lose_a_reachable_clamp`, `clamp_voltage_uses_the_imposed_current_at_the_limit_of_f64` |
| Bit-identical on 1, 2 and 8 threads | `conduction_stack.rs` `coupled_outputs_are_bit_identical_across_threads`; `m5_linder2001.rs` `the_coupled_runs_are_the_same_on_every_thread_count` |
| Through the growth solve and the read-out, with the crossings at `1 G0` | `m5_linder2001.rs` `the_coupled_runs_carry_every_limit_and_cross_at_the_sweeps_cut_off`, `the_coupled_spot_carries_the_clamp_at_the_stop_and_the_grown_conductance_at_the_read` |

## 10. What this settles, and what it does not

- **Settled.** The QPC branch no longer ignores the grown conductance. The
  spot's zero-bias conductance is `g_spot` on both branches, the current is
  continuous in `G_BD` within a branch, and a spot on the QPC branch cannot
  run out of modes. The option is explicit and the legacy paths are
  bit-identical.
- **Not settled by the comparison.** With the example's contact the coupled
  law makes the Linder discrepancy larger, not smaller
  (`docs/validation/m5-linder2001.md`, section 6b): at the stop under an
  ideal clamp the spot voltage is small and the coupled spot is nearly
  ohmic, while at the `1.2 V` read it carries `3.5x` its zero-bias
  current. The measured rows need a spot far less conductive at `1.2 V`
  than at its stress voltage. A deeper barrier than the example's `0.1 eV`
  cannot supply that under this initialization: growth leaves the zero-bias
  conductance at `G_BD >= I_lim / 2.5 V`, and for any barrier top at or
  above `E_F` (`x <= 0`) `F >= 1`, so the read is at least `0.48 I_lim`,
  above all four two-sided measured P90 values
  (`docs/validation/m5-linder2001.md`, section 6b).
- **Not established by any source read.** The barrier of a gate-oxide
  breakdown spot (`phi_rel`, `alpha`), a criterion for the cut-off, and
  whether a wide spot keeps the logistic shape. Lombardo et al. (2005)
  list the QPC among candidates without choosing.

## 11. Open questions

1. A [read] source for the spot's barrier parameters, or for any nonlinear
   gate-oxide spot law with its constants. Belongs on #289 with the other
   requests of `docs/literature/m5-compliance-trend.md`.
2. Whether the transition at the cut-off should be smooth. No source
   motivates a blend, so the step stays and is reported.
3. The CLI and Python expose `SpotModel::coupled` through
   `spot_law = "coupled"` in `[circuit]`. See the
   [CLI design](m6-cli.md#circuit-m5-350) and
   [example input](../../examples/circuit_coupled.toml).

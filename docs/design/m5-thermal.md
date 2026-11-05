# M5 design note: electro-thermal damage and progressive breakdown

Status: design note (issue #12). No code. Written against the scope of the M4
conduction note (#11), whose types are not yet fixed. M4 owns the conduction
models; this note only states what M5 needs from them.

## 0. Verification status of citations

`docs/roadmap.md` requires every citation to be checked against the paper
before it is relied on. This note marks each source:

- **[read]**: the full text was read while writing this note, and the claim
  attributed to it was checked.
- **[secondhand]**: a result is taken as reported in a **[read]** paper and is
  attributed as "as reported by". The original was not read. No equation is
  taken from it, only the statement the reading paper makes about it.
- **[abstract]**: only the bibliographic record and abstract were seen. The
  paper is named as a pointer for the implementer, and no equation or number is
  taken from it.
- **[textbook]**: a standard heat-conduction result, derived in section 3.

An implementation issue must upgrade any **[abstract]** or **[secondhand]**
source to **[read]** before using a number from it.

| Source | Status |
|---|---|
| J. Suñé and E. Y. Wu, "Temperature-dependent transition to progressive breakdown in thin silicon dioxide based gate dielectrics," *Appl. Phys. Lett.* 86, 193502 (2005) | [read] |
| E. Miranda, D. Jiménez and J. Suñé, "Progressive breakdown dynamics and entropy production in ultrathin SiO2 gate oxides," *Appl. Phys. Lett.* 98, 253504 (2011) | [read] |
| F. Palumbo, S. Lombardo and M. Eizenberg, "Physical mechanism of progressive breakdown in gate oxides," *J. Appl. Phys.* 115, 224101 (2014), doi 10.1063/1.4882116 | [read]. Open-access full text, all 8 pages. Text was machine-extracted from the PDF. Several glyphs of Eq. (3) came out garbled, so the form used in section 4 was reconstructed from the printed derivation (Eqs. (1) and (2) and the mass-conservation step) and checked for dimensional consistency (`q V / (k_B T)` is dimensionless, `D / t_ox^2` is a rate). The implementer must compare it with the typeset equation in #27. |
| B. Linder, S. Lombardo, J. H. Stathis, A. Vayshenker and D. J. Frank, IRPS 2003 (growth and scaling of oxide conduction after breakdown) | [secondhand], as reported by Palumbo et al. 2014: `dI_BD/dt = I_BD / tau`, a strong voltage dependence at low voltage, and a thickness dependence of one decade per 0.3 nm. The title and venue were seen in a bibliographic record only. |
| S. Lombardo, J. H. Stathis, B. P. Linder, K. L. Pey, F. Palumbo and G. Tung, "Dielectric breakdown mechanisms in gate oxides," *J. Appl. Phys.* 98, 121301 (2005), doi 10.1063/1.2147714 | [abstract]. It describes progressive breakdown as gradual growth of the spot and of the gate leakage below a threshold stress voltage. **Full text was not reachable.** Attempts that failed: the publisher page (HTTP 403 for the DOI redirect and for the PDF URL), ResearchGate (403), academia.edu (403), and the CNR-IMM institutional record (no file attached). Nothing is taken from this review beyond its abstract. |
| H. S. Carslaw and J. C. Jaeger, *Conduction of Heat in Solids*, 2nd ed. (Oxford, 1959) | [textbook] |

## 1. Scope and conventions

- SI units internally. Lengths in m, power in W, temperature in K.
- The spot is a conducting filament of radius `a(t)` through a film of
  thickness `t_ox`, between two electrodes held at the ambient temperature `T0`.
- M5 starts when M1 reports a percolation path and the spot is handed over
  (spot size and conductance; M4 labels no regime, see section 4). Before that M5 does nothing.
- Out of scope: generation kinetics (M2), field solving (M3), the conduction
  models themselves (M4).

## 2. Survey of published behaviour

What each readable source says. The "does not say" column is as important as
the first one, because it is what the model must still assume.

### 2.1 Findings

1. **Regime depends on stress voltage and temperature** (Suñé and Wu 2005
   [read], 2.2 nm SiO2). Low voltage and low temperature favour stable soft and
   hard modes. Higher temperature and voltage lead to a progressive-breakdown
   regime. The authors argue the physics does not change across the transition.
   Hard breakdown is also progressive, in the sense that a nonzero residual time
   (first breakdown to failure) is always needed, and that time grows as the
   stress voltage falls. They define device failure as the gate leakage
   reaching a threshold, so the failure time depends on a criterion that the
   application sets.
2. **Current growth saturates at a value set by the circuit** (Miranda et al.
   2011 [read]). After breakdown onset the current rises and saturates at a
   level set by the final resistance of the breakdown-path circuit. The rise is
   attributed to growth of the spot and hence of its conductance. The functional
   form of the growth is called controversial in that paper, with a power law
   and an exponential law the most supported. Their model takes the spot
   conductance as `G_BD(t) = G_BD0 exp(alpha t)` (their Eq. 1) in a circuit with
   a series conductance `G_S` and a parallel tunnelling conductance `G_P`
   (their Fig. 1). Derived here from that circuit, with the spot and parallel
   conductances in parallel and that pair in series with `G_S`:

   `I(t) = I_inf / (1 + G_S / (G_BD(t) + G_P))`, with `I_inf = G_S V`  (called
   Eq. M below)

   Eq. M is **this note's derivation** from their Eq. 1 and circuit, not a
   quotation of a numbered equation of the paper. It is a saturating,
   logistic-type rise in the spot conductance. The voltage across the spot is
   `V_spot = V - I / G_S`, so the power in the spot is
   `P_BD = V_spot I_BD`. It passes through a maximum and then falls to zero as
   the series element takes the whole drop (`G_BD -> infinity`, `I -> G_S V`,
   `V_spot -> 0`), at which point growth stops. The paper does not give `alpha`
   as a function of anything.
3. **The growth rate is a heating-driven, electro-migration rate** (Palumbo,
   Lombardo and Eizenberg 2014 [read]). This is the one source read here that
   gives a quantitative dependence on voltage, current, temperature and
   thickness.
   - *Observable.* The progressive growth is quantified by `dI_BD/dt`
     (Linder et al., as reported there [secondhand]: `dI_BD/dt = I_BD / tau`).
     The gate area does not matter because the effect is local to the spot.
   - *Model.* Spot growth is atomic transport by electro-migration of the
     fastest diffuser, driven by the electron flux. The paper's chain is its
     Eq. (1) (the electro-migration atomic flux), Eq. (2)
     (`dI_BD/dt = a I_BD (1/A) dA/dt`, with `a` taken as 1, since
     co-tunnelling gives `a = 4` and the Ohmic filament gives `a = 1`) and mass
     conservation, giving its Eq. (3), which in the extraction reads as
     `dI_BD/dt = (q V / (k_B T)) (f1 / t_ox^2) D I_BD`, where `f1 = n_e lambda_e
     sigma_e` is of order 1 (fixed at 1 in the fits) and `D` is the diffusivity
     of the dominant diffuser.
   - *Temperature of the spot.* Its Eq. (5) is a steady spherical shell,
     `T(r) = (q1 r1^2 / kappa)(1/r - 1/r2) + T2`, with source power density
     `q1 = f2 V I_BD / (4 pi r1^2)`, and with `r1 = t_ox/2` and `r1 << r2` its
     Eq. (6) is `T = f2 V I_BD / (2 pi t_ox kappa) + T_amb`. `f2` is the fraction
     of the energy `q V` per electron that is lost as heat at the spot. Then
     `D = D0 exp(-E_act / (k_B T))`.
   - *Fits.* Free parameters `E_act`, `D0`, with `f1 = 1`; `f2 = 0.5` for
     Al2O3, Si3N4 and HfO2 and `0.25` for SiOxNy (chosen by the authors, not
     fitted); the spot I-V is the interpolation of their Eq. (4) with `a` about
     0.5. The authors report best-fit diffusivities of the order of
     `1e-13 cm^2/s` at 1000 K with `E_act` between 0.3 and 0.7 eV, and say the
     fit "cannot accurately establish the parameter values, but rather it
     allows to find the order of magnitude".
   - *Trends reported.* `dI_BD/dt` rises steeply with voltage in every system.
     Al2O3 and Si3N4 (9 nm, `kappa` about 30 W/m K) overlap, HfO2 (10 nm,
     `kappa` 1.1 W/m K) is 4 orders of magnitude faster, and SiOxNy (2 nm,
     `kappa` 1.4 W/m K) 12 orders faster. The authors attribute the HfO2 versus
     Al2O3 difference to `kappa` alone, since gate, substrate and thickness are
     essentially the same.
   - *Regime facts.* Poly-Si/SiOxNy: above about 4.5 V the growth jumps to rates
     above `1e6 A/s`; below it the dissipated power is about 1 mW or less and
     3-D heat-flow simulation (cited there) shows no complete melting in the
     spot. Metal-gate stacks: progressive growth is seen only while the spot
     current is below 1 to 10 uA, after which the current jumps to the mA level
     in microseconds (a fast runaway the model does not describe). The model's
     spot temperature exceeds 1000 to 2000 K at large voltage and current,
     which they call beyond its validity (melting).
   - *Polarity and area.* Neither changes the duration of the progressive phase.

### 2.2 What each source says about each dependence

| Dependence asked for | Suñé and Wu 2005 [read] | Miranda et al. 2011 [read] | Palumbo et al. 2014 [read] | Lombardo review 2005 |
|---|---|---|---|---|
| Growth rate against voltage | Residual time grows as voltage falls (qualitative) | Not given. `alpha` is a free constant | Strong, super-linear; through `V` in the prefactor, through `T(V I_BD)` and through the spot I-V (Eqs. (3), (4), (6)) | not read |
| Against current | Failure is defined at a current threshold | Current rises with `G_BD`; the series element limits it | `dI_BD/dt` is proportional to `I_BD` and `T` rises with `I_BD` (positive feedback) | not read |
| Against temperature | Higher temperature favours the progressive regime (qualitative) | Not given | Arrhenius through `D = D0 exp(-E_act / k_B T)`, `E_act` about 0.3 to 0.7 eV, order of magnitude only | not read |
| Against thickness and conductivity | Not given | Not given | `1/t_ox^2` in Eq. (3), `1/(t_ox kappa)` in Eq. (6) | not read |
| Role of the compliance current in the final spot resistance | Not given | Saturation current set by the circuit's final resistance (`I_inf = G_S V`) | Not studied. All stresses were without compliance. Reports a runaway above 1 to 10 uA | not read |
| Heating role | Not quantified | `P_BD` is computed; its effect on growth is not modelled | Central. Lumped spherical conduction to a fixed-temperature far field | not read |

Honest summary of what is established and what is not:

- **Established by a read source:** the form of the growth law and its
  dependence on voltage, spot current, temperature, thickness and film
  conductivity (Palumbo et al. 2014), the circuit in which growth saturates
  (Miranda et al. 2011), and a single rule across soft, progressive and hard
  regimes (Suñé and Wu 2005).
- **Not established by any source read:** a quantitative law for the final
  spot resistance against compliance current. The mechanism in sections 3 and 4
  predicts the trend (lower compliance gives a higher final resistance), and
  that prediction is a model output, to be checked against a published trend
  in #33. No source read here states the trend with numbers. #33 must find and
  read one, or record that none exists.
- **Not established:** the reliability of the fitted `E_act`, `D0` and `f2`
  (the authors say they are order of magnitude), and the `a` exponent that
  links `dI/dt` to `dA/dt`.
- The Lombardo 2005 review could not be read, so nothing in this note rests on
  it. Where it is the only candidate source for an item, the item is listed as
  open in section 10.

## 3. Thermal model decision

Heat is produced in the spot, with power `P = f2 V_spot I_BD` (`f2` is the heat
fraction, see the validity limits) and conducted into the surrounding dielectric
and the two electrodes.

### Options

| Option | Cost | What it can resolve | Verdict |
|---|---|---|---|
| A. Lumped thermal resistance, `dT = P R_th` | One multiply per step | Mean spot temperature and a first-order time constant | **Chosen** |
| B. 1-D cylindrical heat equation around the spot | A radial grid and an implicit solve per step | Radial profile and transients faster than the lump | Rejected for the first version. Kept as a validity check for A. |
| C. Field solve shared with M3 (`geode-fem`) | A mesh and a solve per step | Real geometry and electrode spreading | Rejected. It needs a coupled electro-thermal solver on a changing geometry, and no cited data constrain a 2-D result better than A. Revisit with a written decision if A fails its checks. |

The "block designed once" rule applies to C: M3 takes `geode-fem` by pinned
reference (#10). M5 does not build a second field solver, and does not use
`geode-fem` for heat in this version.

### Closed form for the lumped resistance

For steady radial conduction in a film of conductivity `kappa` and thickness
`t_ox`, from the filament surface `a` to an outer radius `b` held at `T0`
(**[textbook]**, Carslaw and Jaeger):

`R_film = ln(b / a) / (2 pi kappa t_ox)`

so a film-only spot has `T_spot = T0 + P R_film`. The outer radius `b` stands
for where the electrodes and the lateral extent make the temperature `T0`. It
is not measured. It is `assumed`, with `b` of the order of `t_ox` as the first
choice, and the implementation reports sensitivity to it.

A second path takes heat from the ends of the filament into each electrode. For
a small isothermal contact disc of radius `a` on a half-space of conductivity
`kappa_el` (**[textbook]**) the resistance of one electrode path is
`R_disc = 1 / (4 kappa_el a)`.

**How the paths combine.** All of these paths carry heat from the same source
(the spot) to the same sink temperature `T0`, so they are in *parallel* and
their thermal conductances add. Resistances add only for elements the same heat
flow passes through one after another, and nothing here is in that situation.
With one film path and two electrodes (one contact disc at each end of the
filament):

`1 / R_th = 1 / R_film + 2 / R_disc`,  `T_spot = T0 + P R_th`

The smaller resistance therefore dominates, which is the physically expected
result (the easier escape route sets the temperature). If a deployment has a
single electrode contact, the factor 2 becomes 1. Use of the parallel
combination, and the equal temperature of the two contact discs, are design
choices of this note, not statements of a paper, and are tested in #21 against
the two limits (each path alone).

**Cross-check against the published form.** The one thermal model used in a
published fit that was read (Palumbo et al. 2014 [read], Eq. (6)) is a steady
spherical shell with `r1 = t_ox/2` and `r2 >> r1`, which is a lumped resistance
`R_sph = 1 / (2 pi kappa t_ox)` with a heat fraction `f2`. It is independent of
the spot size, and equals `R_film` when `ln(b/a) = 1`. So the chosen form
contains the published one as a special case, and the implementation must be
able to select it for comparison with that paper's trends.

First-order transient: `C_th dT/dt = P - (T - T0) / R_th`. `C_th` is the heat
capacity of the heated volume, `assumed` from bulk volumetric heat capacity.

### Validity limits (checked in the verification plan)

- Option A is valid when `a << t_ox` and the transient is slow against the
  radial diffusion time `t_ox^2 / D`. Once `a` approaches `t_ox` the geometry is
  no longer a thin filament, and the model must refuse or flag the state.
- Thin-film `kappa` is lower than bulk. It is a parameter, `assumed` until
  sourced, never a default silently taken from a bulk table.
- Electron transport in a few-nm spot is not diffusive heating, and where the
  energy is deposited is uncertain. Option A treats a fraction `f2` of the
  power `V I_BD` as heat in the film. Palumbo et al. 2014 [read] do the same,
  take `f2` as 0.5 or 0.25 by assumption, and argue from inelastic-tunnelling
  loss that a large fraction is lost in the oxide. Miranda et al. 2011 [read]
  do not model where the heat goes. They note, citing a mesoscopic view, that
  for a ballistic conductor the dissipation happens at the electron reservoirs.
  The model therefore carries `f2` as a parameter and allows the heat source to
  sit at the spot ends, which changes only where `P` enters, not the form of A.

## 4. Growth law, regime and compliance

### State

State variables: spot conductance `G_BD` (or radius `a`) and temperature
`T_spot`. Inputs per step: the applied voltage, the circuit's series
conductance `G_S` (access or compliance resistance, `R_S = 1 / G_S`), and `G_P`
for the leakage in parallel. The voltage in the growth law is the voltage
across the spot, `V_spot = V - I / G_S`.

**Ownership (decision #41).** The circuit that yields `I_BD` and `V_spot`
from the applied voltage, `G_S`, `G_P` and the spot conductance is **M4's**
(`docs/design/m4-conduction.md`, section 4, "Series element and drive modes";
issue #18). M5 does not build a second divider or clamp solve. It calls that
circuit and adds only what is M5's: the growth state, the stop criterion, the
final spot resistance and the regime classification. Eq. M (section 2.1) and
the `R_spot,final` expressions below are this note's derivations for an ohmic
spot. They serve as independent checks on M4's solve, not as a parallel
implementation.

### Growth law (sourced form, adapted)

Write the growth as `d ln G_BD / dt = alpha`, the Miranda et al. 2011 [read]
exponential form. Palumbo et al. 2014 [read], Eq. (3), is the same statement
for the current: `d ln I_BD / dt = alpha`, and the two agree when the spot
conductance and current are proportional at fixed `V_spot`. From their Eqs.
(3) and (6), `alpha` is

`alpha(T, V_spot) = (q V_spot / (k_B T)) f1 D(T) / t_ox^2`,  `D(T) = D0 exp(-E_a / (k_B T))`

with `T = T_spot` from section 3. Their Eq. (6) uses the heat power
`f2 V I_BD`, which here is `P = f2 V_spot I_BD` (section 3). Two adaptations are this note's
and are not in the paper: the use of `V_spot` (their stresses had no explicit
series element), and the substitution of the section 3 `R_th` for their
spherical form (which is selectable). Their fitted ranges (`E_a` 0.3 to 0.7 eV,
`D0` giving about `1e-13 cm^2/s` at 1000 K, `f1 = 1`, `f2` 0.25 to 0.5) are
order-of-magnitude values, so these stay parameters marked as such in section
7, and are never defaults.

A power-law growth alternative (also named in Miranda et al. 2011) is kept as
a comparison, not a default.

The form is only valid while `T_spot` is below melting (the paper's own
limit, 1000 to 2000 K at the upper end of its fits), and for a spot whose
current is below the runaway level it observed (1 to 10 uA in metal-gate
stacks). The implementation flags the state when either is left.

### Heating feedback and self-limiting growth

`P = V_spot I_BD` (Miranda et al. 2011 [read]) feeds `T_spot`, which feeds
`alpha`. Two opposing effects follow from the sourced law.

- **Positive feedback in `T`.** At fixed `V_spot`, `alpha` rises with `I_BD`
  through `T = T0 + R_th f2 V_spot I_BD`. Derived here from the law above:
  `d ln alpha / d ln I_BD = (T - T0)(E_a / (k_B T^2) - 1 / T)`, which is
  positive whenever `E_a > k_B T` (true for 0.3 to 0.7 eV at any `T` below
  melting). Since `d ln I_BD / dt = alpha`, this gives `d alpha / dt = g alpha^2`, which
  blows up in finite time while `g` stays positive. That is the runaway the published data show in the absence of a
  limit (`g` is not constant, so this is a statement about the sign and the
  scale, not a closed-form time). Its time scale is about `1 / (g alpha)`, so a small `alpha` or
  `T - T0` gives a slow (progressive) rise.
- **Negative feedback through the circuit.** As `G_BD` rises, the series
  element takes more of the drop, `V_spot` falls, `P` falls to zero and growth
  stops (Miranda et al. 2011 [read]). That is the limit that turns the
  runaway into saturation.

The regime is decided by which wins inside the observation window. The
implementation reproduces both by construction, and the derivation of `g`
is checked in #27.

### Soft, hard and progressive regimes

Selection is not a separate switch in the published picture (Suñé and Wu 2005
[read] argue the same physics covers all of them). The model therefore uses
one rule with outcomes:

**Ownership (decision #41).** This rule is the **only** definition of soft,
progressive and hard in the project. M4 keeps a conduction-law *branch*
(QPC or ohmic, by spot conductance, `docs/design/m4-conduction.md`
section 3.2) that is not a regime label; nothing here reads it and it reads
nothing from here.

- **Stable soft**: growth stalls at a low `G_BD`, because the series limit is
  reached or `alpha` is negligible at that `T_spot` (the low-power limit: no
  growth).
- **Progressive**: `alpha` stays appreciable and the current climbs over time
  towards `I_inf`.
- **Hard**: the climb is fast against the observation window.

The criterion is computed from the integrated growth, not set by a threshold
voltage and not by a conductance threshold. Failure is defined by a configurable current threshold, as in Suñé and
Wu 2005 [read], since failure is application dependent.

### Compliance

What the sources give: the saturation current is set by the final resistance
of the path circuit (Miranda et al. 2011 [read]). Palumbo et al. 2014 [read]
used no compliance limit, and did not study it. Section 2.2 records that no
source read gives numbers for final resistance against compliance, so what
follows is the model's own consequence, to be checked in #33.

Two ways the limiting current enters, which must not be confused:

1. **Series resistance** `R_S = 1 / G_S` (an access or compliance resistor).
   The ceiling is `I_inf = G_S V`, reached only as `G_BD -> infinity`. Growth
   normally stops earlier, at a finite current `I_final < I_inf`, where
   `alpha(T, V_spot) t_obs` falls below a stated small number (the stop
   criterion, `t_obs` being the observation window). Then the final
   *spot* resistance is

   `R_spot,final = V / I_final - R_S`  (equivalently `V_spot / I_BD` at the stop).

   There is no separate `R_S_eff`: the series element is `R_S`, and
   `V / I_final` is the total circuit resistance. In the limit `I_final ->
   I_inf` this gives `R_spot,final -> 0`, which is the correct limit of a
   spot that took the whole drop.
2. **Current clamp** `I_c` in the driver (total current held at `I_c`). With
   `G_P` small, `V_spot = I_c / (G_BD + G_P)` falls as `G_BD` grows, so `P`,
   `T_spot` and `alpha` fall and the growth stops at a conductance set by the
   same stop criterion. The final spot resistance is `R_spot,final = V_spot /
   I_c` at the stop, in terms of the clamp current, as the roadmap's
   done-when asks. A lower `I_c` means a lower `V_spot` and `T_spot` at the same
   `G_BD`, so the stop is reached earlier, at a smaller `G_BD`: a higher final
   resistance and a slower, smaller growth. This is the trend the model
   predicts; verifying it against a published trend is #33.

## 5. Coupling to M4 and M3

Written as required inputs and outputs. M4's types (#11, #13) are not fixed, so
no type is invented here.

| Direction | Quantity | Note |
|---|---|---|
| M4 to M5 | Spot current `I_BD` and the voltage across the spot `V_spot` | Gives `P` and the `V_spot` in the growth law. How M4 separates spot from series drop is M4's decision. |
| M5 to M4 | Applied voltage, series and parallel conductance | Inputs to M4's circuit (section 4, ownership note). M5 holds `G_S` and `G_P` as inputs and passes them through. |
| M5 to M4 | Spot conductance or effective radius | Changes M4's spot conduction. M4's quantum-point-contact model (#16) decides which parameter it takes. |
| M3 to M5 | Nothing in this version | Option C was rejected. Field enhancement is seen only through the voltage M4 reports. |

Time stepping is a deterministic ODE in `(a, T_spot)`, stepped by the driver
that also steps M4's conduction. Where the M4 current depends on `a` and `a`
on the current, the driver iterates each step to a fixed point or uses an
implicit step. That choice is made in #32.

## 6. Reuse decision for sub-blocks

The two sibling engines were inspected by reading their license files and
searching their source for the three blocks M5 needs. The search was for
function names and module contents, so it shows what is named and exposed, not
a proof of absence in every file. A first pass of this search missed a time
stepper in `geode-fem` and was corrected by a second search; both engines'
contents are described as read.

| Sibling | Pinned commit | License (read at that commit) | Contents relevant here |
|---|---|---|---|
| `lindhard` | `c0eb1da7d6a1f3dfb376c8f761cddd2c91b5ae05` | MIT (`LICENSE`, "Copyright (c) 2026 Two AM Logic, Inc") | Modules `constants`, `electron`, `elements`, `geometry`, `input`, `ion`, `material`, `rng`, `tally`, `units`. Counter-based per-particle random streams and tallies (the M2 reuse, #29). A Gauss-Legendre quadrature and panel integrator exists, but only as `pub(crate)` inside its inelastic-scattering code. No ODE stepper, no scalar root finder, no heat or radial solver found. |
| `geode-fem` | `48fc4fea06ea057a86a3ed1601b0e5bca4f1fa14` (tag `v0.9.0`, the pin chosen for M3 in `docs/design/m3-fields.md`) | MIT (`LICENSE`, "Copyright (c) 2026 Robb Walters") | Electromagnetic finite elements: Nédélec and de Rham elements, eigen and driven solves, an electrostatic assembly, iterative and direct linear solvers, mesh refinement (its "bisect" is tetrahedron edge bisection), and shape and L-BFGS-B / MMA optimisation. One time integrator: `driven/transient.rs`, a generalized-alpha / Newmark-beta stepper for the linear second-order system `M x'' + C x' + K x = f(t)` built from its finite-element matrices (`DrivenOperator`), with the effective matrix factored once. No heat equation, no root finder and no 1-D radial solver found. |

`geode-fem` is taken from `rjwalters/geode-fem`, the repository M3's note names.
The pin above is the same one, so M3 and M5 do not disagree about it.

Decisions:

- **Physical constants (`k_B`, `q`)**: taken from `lindhard::constants`
  through the one M0 constants module, not defined here. The decision and
  its reasons are in `docs/design/m0-constants.md`.
- **Time stepping / ODE**: nothing to take. `lindhard` has none. The one in
  `geode-fem` (`driven/transient.rs`) is built on a linear, constant-coefficient
  second-order system from finite-element matrices and a factor-once back-solve,
  while M5's system is two nonlinear first-order variables (`G_BD`, `T_spot`)
  with state-dependent rates, so it does not fit and would drag in the mesh
  stack. M2's stochastic next-reaction integrator (#29) is a different problem
  again. The stepper (a bounded implicit or
  adaptive explicit step) is small and is written once, in the shared numerics
  (#49), which also serves M2 and M4. Check #49 first; if it does not cover a
  stepper, add it there, not privately in M5. This is not a second design of an
  existing block, because no sibling has this block.
- **Root finding**: nothing to take, for the same reason. Use the bracketed
  root finder of the shared numerics (#49), the one M2 and M4 also use. M5 does
  not write its own.
- **1-D radial solver**: not needed in this version (option B rejected). If B
  is built later, `geode-fem` is the place to look first and does not contain
  one at the pinned commit, so it would be a new block and would take a written
  decision then.
- **Field solve for heat (option C)**: `geode-fem` has electrostatic and
  electromagnetic assembly and a transient EM integrator, but no heat equation,
  so option C would need a new physics module there as well. That reinforces
  its rejection.
- **Random streams**: none needed. M5 is deterministic once the spot is formed.
- **Tier A table** in `CONTRIBUTING.md`: the `geode-fem` license is confirmed
  as MIT at the pinned commit and recorded there by this change. M3's note
  (`docs/design/m3-fields.md`) lists the same housekeeping, so whichever lands
  second only needs to confirm the row.

## 7. Parameters

| Parameter | Symbol | Source | Provenance row needed |
|---|---|---|---|
| Film thermal conductivity | `kappa` | Palumbo et al. 2014 Table I (cites its own references) gives values for Al2O3 (30), Si3N4 (about 30), HfO2 (1.1) and SiO2 (1.4) W/m K. The paper says only that they are taken from the literature, not whether they are thin-film values, so a thin-film value is `assumed` until sourced | yes |
| Electrode thermal conductivity | `kappa_el` | `assumed` | yes |
| Outer radius of the thermal lump | `b` | `assumed` | yes |
| Heat capacity of heated volume | `C_th` | `assumed` | yes |
| Heat fraction at the spot | `f2` | Palumbo et al. 2014: 0.5 and 0.25, by the authors' assumption, not fitted | yes |
| Collision factor | `f1` | Palumbo et al. 2014: set to 1, argued to be of order 1 | yes |
| Diffusivity prefactor | `D0` | Palumbo et al. 2014: fitted, order of magnitude only (`D` about `1e-13 cm^2/s` at 1000 K) | yes |
| Diffusion activation energy | `E_a` | Palumbo et al. 2014: fitted, 0.3 to 0.7 eV, order of magnitude only | yes |
| Spot I-V interpolation parameters | `I1, V1, I2, V2, a` | Palumbo et al. 2014, Eq. (4); `a` about 0.5. Pairs read from measured curves, so these belong to M4's conduction model, not M5 | yes |
| Melting temperature, runaway current | `T_melt`, `I_run` | Palumbo et al. 2014 Table I (melting) and text (1 to 10 uA); validity flags only | yes |
| Series conductance | `G_S` | input (compliance or access resistance) | no |
| Parallel tunnelling conductance | `G_P` | from M4 | no |
| Failure current threshold | `I_fail` | input, application dependent | no |
| Stop criterion for growth | `eps`, `t_obs` | input | no |

Values in this table that come from Palumbo et al. 2014 were fitted by the
authors to their own data and are quoted as ranges. Each is a parameter an
implementation issue must read from the published table or figure, not a
default of this note. The rows marked `assumed` are labelled so in the data
file, never "literature".

No parameter is sourced to a closed or copyleft simulator.

## 8. Verification plan

Reference curves are computed from the published formulas or cited
measurements, never from simulator output.

| Mechanism | Published trend or exact result to reproduce |
|---|---|
| Lumped thermal resistance | Exact textbook values of `R_film = ln(b/a)/(2 pi kappa t_ox)` and `R_disc = 1/(4 kappa_el a)`, and of their parallel combination in section 3, including each limit (one path alone). The spherical form `1/(2 pi kappa t_ox)` equals `R_film` at `ln(b/a) = 1` |
| Transient | Exponential approach to `T0 + P R_th` with time constant `R_th C_th` |
| Circuit and current | With constant `alpha`, `I(t)` equals Eq. M of section 2 (this note's derivation from Miranda et al. 2011 Eq. 1 and its circuit) to tolerance, and `P_BD` rises to a maximum and falls to zero as `G_BD` grows |
| Growth law | `d ln I_BD / dt = alpha` with `alpha` as in section 4; the sign of `g` for `E_a > k_B T`; order of `dI_BD/dt` in the ranges Palumbo et al. 2014 report |
| Thermal conductivity effect | At matched thickness and voltage, the film with `kappa` about 1 W/m K grows faster than the one with about 30 W/m K, and two films of similar `kappa` and thickness give nearly the same rate (Palumbo et al. 2014, Fig. 4 trend; no digitised numbers from the figure) |
| Compliance | Saturation current equals `G_S V` as `G_BD` grows without limit; with the stop criterion, a lower compliance current gives a higher `R_spot,final`. This second trend is the model's own, and #33 must cite a published source for it or record that none was found (section 2.2) |
| Regime | Residual time grows as stress voltage falls, and a single rule covers all regimes (Suñé and Wu 2005). Progressive growth only below the runaway current and melting temperature, flagged otherwise (Palumbo et al. 2014) |
| Low-power limit | No growth when `P` is zero |
| Validity | The model flags `a` approaching `t_ox`, `T_spot` approaching melting, and `I_BD` above the runaway level |

## 9. Implementation issues

| Issue | Title | Depends on |
|---|---|---|
| #21 | M5: Spot thermal model: lumped thermal resistance with radial steady-state closed form | #2, #4 |
| #27 | M5: Progressive growth law and regime criterion | #21 |
| #24 | M5: Compliance circuit and final spot resistance (scope: stop criterion and `R_spot,final` on top of M4's circuit; no divider or clamp solve of its own) | #27, #18 |
| #32 | M5: Coupling to M4 conduction: spot power in, spot size out | #13, #27, #49 |
| #33 | M5: Verification against published trends and provenance rows | #21, #24, #27, #32 |

## 10. Open questions

1. A published, numeric trend for final spot resistance against compliance
   current. None of the three papers read states one (section 2.2). The
   Lombardo 2005 review (not reachable here) and its references are the first
   place to look. If access is the obstacle, an operator can supply the paper.
2. Typeset check of Palumbo et al. 2014, Eq. (3) (section 0), and the reading of
   its fit parameters against the paper's own figure and table, in #27.
3. Thin-film thermal conductivity and the effective outer radius `b`.
4. Whether the heat source sits in the film or at the spot ends, and the value
   of `f2` (section 3).
5. Whether option A is accurate enough once `a` approaches `t_ox`.

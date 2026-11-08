# M10 design note: event selection under a state-dependent stress

Status: design note (issue #238, first slice of its scope). It settles the
written decision that the `## M10` section of `docs/roadmap.md` asks for, and
it traces which rate laws factorise. It builds nothing. The prototype, its
tests and the new measurement are not in this slice (section 6).

## 0. Verification status of citations

Marks are those of `CONTRIBUTING.md` ("Citation marks"). Nothing is ported
from either paper, and no equation is taken from them.

| Source | Mark |
|---|---|
| D. F. Anderson, "A modified next reaction method for simulating chemical systems with time dependent propensities and delays," *J. Chem. Phys.* 127, 214107 (2007), doi 10.1063/1.2799998 | [unchecked]. The roadmap lists it as open access; it was not read for this note. Used only for the name of the method (a next-reaction method whose per-channel clocks are internal times). |
| A. Slepoy, A. P. Thompson and S. J. Plimpton, "A constant-time kinetic Monte Carlo algorithm for simulation of large biochemical reaction networks," *J. Chem. Phys.* 128, 205101 (2008), doi 10.1063/1.2919546 | [abstract]. Used only for its title's claim of constant time per event. |
| M. A. Gibson and J. Bruck, "Efficient exact stochastic simulation of chemical systems with many species and many channels," *J. Phys. Chem. A* 104, 1876 (2000) | [unchecked]. Named in `m2-kinetics.md` §5.1; the rescaling of unconsumed hazards used by the code. |
| P. A. W. Lewis and G. S. Shedler, "Simulation of nonhomogeneous Poisson processes by thinning," *Naval Res. Logist. Quart.* 26, 403 (1979) | [unchecked]. Named in section 5 as the candidate for the non-factorisable case. |
| J. J. McPherson and H. C. Mogul (1998), the thermochemical E law, as used in `kinetics::thermochemical_e` | [secondhand], as recorded in `m2-kinetics.md` §2.1. Section 3 uses only the form of the law in the code, which this note re-derives from its stated assumptions. |

## 1. The problem

`docs/reports/m10-baseline.md`, bottleneck 1: `PerCellHazards` under a
state-dependent stress costs 1.8e-5, 1.8e-4 and 2.0e-3 s per event at 1e3,
1e4 and 1e5 cells (about 20 ns per vacant cell per event). The cause is in
`per_cell_hazards` (`crates/frenkel/src/integrator.rs`): at each event that
moves the drive, every vacant cell's unconsumed hazard is advanced and every
rate is rebuilt with `law.rate`, then the firing heap is rebuilt. That is
`O(K)` per event, and the roadmap's "Done when" (c) needs no more than `log K`.

## 2. What the two methods need

Write the rate of cell `i` as `r_i(s)`, a function of the state `s` (the drive,
and under Joule feedback the temperature field).

- **Next-reaction, shared clock.** If `r_i(s) = w_i g(s)` with a static weight
  `w_i`, one global integral `Γ = ∫ g` serves every cell. A cell fires when
  `w_i Γ = E_i` (its unit-exponential variate), so the heap key `E_i / w_i` is
  fixed and a change of `g` touches one scalar. Cost per event is the heap
  operation, `O(log K)`. This is the structure Anderson's method gives when
  all channels share one internal clock.
- **Composition-rejection.** Its constant cost per event depends on few
  propensities changing at each event. When every propensity changes at every
  event, each event must update all `K` of them, which is `O(K)`.
- **When the rates do not factorise**, the next-reaction method needs a
  per-cell internal clock advanced at that cell's own rate. At an event that
  moves `s`, every cell's rate moves, so every clock must be advanced: also
  `O(K)`. This is what the current code does.

So neither published method gives `O(log K)` for a state change that moves
every rate by a different factor. They differ only where the factorisation
holds, and there the next-reaction form needs nothing new.

## 3. Which cases factorise

`Problem` routes by what the law declares. Cell `i` reads `T_i` (static, or
replaced by a Joule heat solve) and `E_i / E_ref` times the stress's field.

| Case | Factorises as `w_i g(s)`? | Basis |
|---|---|---|
| (a1) scalar drive, static `T_i`, law declares `TemperatureScaling::Arrhenius` (activation energy independent of the drive) | **Yes** | `r_i = exp(-Ea/k T_i) · g(s)`. Routed to `Path::NextReaction` by `Problem::with_temperatures`, never to `PerCellHazards`. Derivation. |
| (a2) scalar drive, static `E_i`, law declares `FieldScaling::PowerLaw` and is separable | **Yes** | `r_i = (E_i/E_ref)^n g(s)`. Routed to `Path::NextReaction` by `Problem::with_fields`. Derivation. |
| (a3) scalar drive, static `E_i`, other field law, state-dependent stress | Not exact | `with_fields` refuses it (`NonUniformField`); no path. |
| (a4) scalar drive, static `T_i`, `ThermochemicalE` (the law of the benchmark) | **No** | Section 4. Not routed as factorisable (scaling is `General`). |
| (b) uniform temperature, uniform field | **Yes**, trivially | One factor for all cells; `min == max`, no per-cell path. |
| (c) Joule-feedback `T_i` (`JouleFeedback::temperatures`) | **No** | A heat solve changes `T_i - T_j` by an amount that depends on the defect set. Even for an Arrhenius law the ratio `r_i / r_j = exp(-(Ea/k)(1/T_i - 1/T_j))` then depends on the state. Derivation only; no measurement. |
| (d) a `General` law | **No** (not declared) | Nothing is known about `r_i(s)`. |

Consequence, from the routing in `Problem::new`, `with_temperatures` and
`with_fields`: **every problem that reaches `Path::PerCellHazards` under a
state-dependent stress or Joule feedback is one of (a4), (c) or (d).** The
factorisable cases (a1), (a2), (b) are already on the shared-clock path, and
the baseline measures that path (`nrm`) at 0.7 to 1.6 us per event from 1e3 to
1e7 cells. The set of problems on `PerCellHazards` that factorise is empty
today. The issue's premise, a prototype of the chosen method on the
factorisable subset of that path, therefore has no subject without a new
declaration by the law.

## 4. The benchmark law does not factorise

`ThermochemicalE` gives `ln r_i = C - ΔH(E)/(k T_i)` with `ΔH(E) = ΔH₀ - p E`
(`ln_acceleration`, `crates/frenkel/src/kinetics/thermochemical_e.rs`). For two
cells, `ln(r_i / r_ref) = -ΔH(E)(1/k)(1/T_i - 1/T_ref)`, which depends on `E`
through `ΔH(E)`. With the parameters of `m10_integrator_cost` (`ΔH₀/k` =
2e4 K, `p/k` = 1e-6 K m/V, `T_ref` = 400 K) and the field of `Rising`
(`E = 6.0e8 + 0.8e8 n/K` V/m, so up to 6.23e8 V/m at the breakdown fraction
0.29 of the baseline), the relative rate `r_i / r_ref` changes between the
first event and the last by a factor:

| `T_i` (K) | change of `r_i / r_ref`, 6.0e8 to 6.23e8 V/m |
|---|---|
| 380 | 1.003 |
| 420 | 0.997 |
| 470 | 0.991 |

(Computed from the formula above with `python3`, not from the library.) The
error is under 1 % in the rate ratio but not zero, and a factorised path would sample from a
different distribution than the current one. The issue requires the same
distribution, so (a4) keeps the current exact path.

## 5. Decision

1. **Choose the next-reaction form (Anderson-type shared clock)** for every
   case that factorises. It is already built (`Path::NextReaction`, weighted
   shared clock). Its measured cost is within `log K` over four decades
   (baseline report), so "Done when" (c) holds for those cases with no
   change to the code.
2. **Reject composition-rejection** for this engine: it saves nothing where the
   shared clock already gives `O(log K)`, and where it does not factorise it
   is `O(K)` per event too (section 2).
3. **The non-factorisable cases (a4), (c), (d) keep the current path
   unchanged.** No exact `O(log K)` or `O(1)` method is known to this note for
   them. The candidate to research is exact thinning (Lewis and Shedler 1979,
   [unchecked]): propose each cell's event at an upper-bound rate valid until
   a bound refresh, accept with probability `r_i / r̄_i`. It keeps the
   distribution exact, but it does not keep the event order or the bits, and
   its efficiency depends on how tight the bound is (for (a4) the table in
   section 4 gives the width of the bound). Whether its acceptance rate is high
   enough at the benchmark's field range is **not traced**.
4. **A law may declare a factorisation.** The one way to put a case on the fast
   path is a declaration by the law, like `temperature_scaling` and
   `field_scaling`. This adds a method to the public `GenerationRate` trait;
   the issue lists new public law types as out of scope, so that is for the
   operator to approve (section 6).

## 6. What is left of issue #238, and why it is not built here

The acceptance criteria for the prototype, its distribution and thread-count
tests, and the 1e3 to 1e6 measurement assume a factorisable subset of
`PerCellHazards` that does not exist (section 3). Building a prototype needs
one of two decisions that change scope:

- **A.** Add a law declaration of `r_i(s) = w_i g(s)` for laws the type system
  cannot express today (public API addition), then route those problems to the
  shared clock. Gain: bit-identical order, `O(log K)`. Reach: only laws that
  declare it; `ThermochemicalE` with per-cell `T_i` cannot (section 4).
- **B.** Research exact thinning for (a4) and (c), accepting that event order
  and bits differ from the current path, so only a two-sample test is
  available. No new public API; efficiency unknown.

Neither was chosen in this slice. The baseline report is unchanged, because
nothing was measured.

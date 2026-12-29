# M9 recovery of metastable defects (clause c)

Code: `crates/frenkel/src/recovery.rs`. Tests: `crates/frenkel/tests/recovery.rs`.
Source: J. W. McPherson, AIP Advances 13, 055217 (2023),
doi:10.1063/5.0150268, Eqs. (10), (11), (21) (**[read]**, open access).

## 1. The equations as printed

The page text extraction drops the fraction layout, so the grouping below is
the reading used, not a transcription:

```text
k_AB = ν0 exp[ −(ΔH0(1) − p0(1) (2 + ε_r)/3 · E_ox) / (k_B T) ]    Eq. (10)
k_BA = ν0 exp[ −(ΔH0(2) − p0(2) (2 + ε_r)/3 · E_ox) / (k_B T) ]    Eq. (11)
k_BA = 1e13/s exp(−0.2 eV / k_B T) = 30 GHz                         Eq. (21)
```

`ν0` = 1e13/s, `ΔH0(1)` = 2.4 eV, `p0(1)` = 6.8 e·Å, `ΔH0(2)` = 0.2 eV,
`p0(2)` = 3.0 e·Å, `ε_r` = 3.9. **The field term has a minus sign in both
equations: the field lowers the barrier of A to B and of B to A alike.** The
paper says the metastable state B has a dangling bond that "becomes
stable/permanent with the trapping of an electron", with no rate.
Check: at 398.15 K, `ν0 exp(−0.2/0.03431)` = 2.9e10/s (tested).

## 2. Model

Per cell, three states: A, B, permanent P. A to B at `k_AB`, B to A at
`k_BA`, B to P at `c`. **`c` is assumed** (no rate in the paper) and swept
over eight decades in the tests. Only P cells enter the
`percolation::Detector`.

**Not this model:** recovery of trapped charge; recovery of a permanent
site; the frequency term of Eq. (20) (#235); cell-cell interaction.

## 3. Closed form (no walk over periods)

With `Λ = k_AB + k_BA + c` and `π = k_AB / Λ`, the B occupancy on a constant
phase of length `s` is `p(s) = π + (p0 − π) e^{−Λ s}`, and a cell becomes
permanent at the hazard `h = c p_B`. Over the on phase and then the off phase
the periodic fixed point is

```text
p_start = [π_off (1 − a_off) + a_off π_on (1 − a_on)] / (1 − a_on a_off),   a = e^{−Λ s}
```

and the integral of `p` over a phase is `p0 (1 − a)/Λ + π s (1 − (1 − a)/(Λ s))`.
The cumulative hazard is `H(t) = n H_P + H(r)`; a cell's failure time is
`H⁻¹(E)`, `E ~ Exp(1)`. A run of 1e14 periods costs one bisection, so
`MAX_PULSE_EDGES` is not involved and not raised.

**Validity** (checked, `SEPARATION = 1e-3`): `k_AB ≤ 1e-3 (k_BA + c)` in each
phase. Then A and B relax in about `1/Λ`, far inside a cell's life, and the
neglected start-up transient and depletion of A are of relative size
`k_AB / (k_BA + c)`. Outside it the cycle is refused. I did not use an exact
Floquet product of matrices: the absorption per period (1e-14 to 1e-20 here)
is below `f64` resolution of a 2x2 propagator.

RNG: draws use `derived_seed(seed)` (a mix of the seed and a domain tag), so
they never share a `(seed, sample, cell)` key with `DefectOrder` or the
integrator.

## 4. Slow-frequency limit

For a period far above `1/Λ`, every off time ends in equilibrium,
`p_start = π_off`, and the on phase contributes `c π_on t_on` per period, so
`H_P = c π_on D P` and the cell mean is `1/(c π_on D)`: the duty identity
`t_DC / D`. Tested at P = 1 us (`p_start/π_off − 1 < 1e-9`, paired lifetime
ratio 2 within 1e-4). The deviation (3e-5) is real: B built in the on phase
is still captured at rate `c` while it decays in the off phase, an extra
`c p_on / k_BA(0)` of exposure per period.

## 5. Results (with the paper's constants, 125 °C, t_on = 20 ps)

- **Off time (direction holds).** Lifetime rises with off time for 3 and
  10 MV/cm and `c` = 1e5, 1e8, 1e11, 1e13 /s, in every paired sample. Most of
  that is the duty factor; the recovery-specific part is negative (section 4):
  relative to `P/t_on` times the DC value the ratio is 0.81 at t_off = 5 ps
  (10 MV/cm, c = 1e8) and flat past t_off ~ 1/k_BA(0).
- **Bipolar (direction does NOT hold).** With an off field of −E against 0,
  at the same t_on and t_off, the lifetime is **shorter** for `c` ≤ 1e11 under
  both readings of a reversed field, up to 17 times shorter at 3 MV/cm,
  t_off = 1 ns. Eq. (11) as printed *lowers* `k_BA` in a reversed field
  (the barrier rises from 0.2 eV by `p0(2) (2+ε_r)/3 E`), so B persists into the
  next on phase. Reading with |E| makes the off field equivalent to the on
  field: no recovery in the off time. For `c` = 1e13 /s the two agree to 1e-4.
  The direction of Rosenbaum, Liu and Hu 1993 and Nafría et al. 1996
  ([read], #702; notes on #259) is therefore not reproduced by this model;
  no parameter was tuned. As read, that direction belongs to oxides of
  8.5 nm and thicker under Fowler–Nordheim stress, above a field-dependent
  knee frequency: Rosenbaum et al. (8.5 and 11 nm) report bipolar `t_BD`
  rising from 2–3 to 20–50 times its unipolar value (p. 2293), and Nafría
  et al. one 13.5 nm oxide gaining about 10 times at 18 V above about 1 kHz
  (pp. 2221–2223). For oxides below 6 nm, Nafría et al. cite Hwang and Lee
  1992 for the opposite direction, bipolar stress being worse than positive
  dc or unipolar stress (p. 2224). That is the sign this model shows, for
  the oxides frenkel models; the cited paper is itself unread, and whether
  the roadmap's clause (c) is reworded for thin oxides is an operator
  decision.
  The paper does not discuss a reversed field, so both readings are
  `assumed`; the likely missing physics is a field-direction-dependent
  dipole, not in Eq. (11).
- At 10 MV/cm Eq. (11) gives `k_BA` ~ 9e17/s, above `ν0`: the printed form is
  used far outside the field of Eq. (21) (E = 0). Not clipped.

The command line runs this model through `[recovery]` (#887;
[`m6-cli.md`](m6-cli.md), "`[recovery]`").

## 6. Interface choice

`PulsedStress` refuses a negative off voltage and #235 edits it. Bipolar is a
separate type, `RecoveryStress`, holding signed fields; `PulsedStress` and the
integrator are untouched, so recovery off is today's behaviour bit for bit.

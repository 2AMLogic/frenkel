# M0 design note: the physical-constants block

Status: design note (issue #44). No code. It settles, once, where the physical
constants used by M2, M3, M4 and M5 live, so that no milestone defines its own
("a block is designed once", `CLAUDE.md`).

## 1. Who needs what

| Constant | Used by | Where |
|---|---|---|
| `k_B` (Boltzmann) | M2, M5 | Arrhenius laws (`k` in `m2-kinetics.md` section 2), `q V / (k_B T)` and `D(T)` (`m5-thermal.md` section 4) |
| `q` (elementary charge) | M4, M5 | barrier and field relations (`m4-conduction.md` section 2), `q V_spot / (k_B T)` |
| `ħ` | M4 | tunnelling exponent (`m4-conduction.md` section 2) |
| `m0` (free-electron mass) | M4 | tunnelling effective mass `m_ox / m0` |
| `ε0` (vacuum permittivity) | M3, M4 | only if a field or capacitance is stated in absolute rather than relative permittivity; `geode-fem` takes a relative `eps_r` per tetrahedron, so M3 may not need it |

## 2. Assessment of the sibling engine's constants module

`lindhard` (MIT, Tier A in `CONTRIBUTING.md`) has a public `constants` module.
Read at commit `c0eb1da7d6a1f3dfb376c8f761cddd2c91b5ae05`, the pin that
`m5-thermal.md` section 6 uses. `lindhard/src/constants.rs` and
`lindhard/src/units.rs` are identical at `c7ece93f`, the commit `m4-conduction.md`
section 8 names, so the two pins give the same constants.

| Question | Finding |
|---|---|
| Public? | Yes. `pub mod constants;` in `lindhard/src/lib.rs`; every item is a `pub const f64`, SI. |
| Which edition? | CODATA 2022 (Mohr et al., Rev. Mod. Phys. 97, 025002 (2025), doi:10.1103/RevModPhys.97.025002). Its header records a digit-by-digit check against the NIST 2022 listing. |
| Has what we need? | `BOLTZMANN`, `ELEMENTARY_CHARGE`, `PLANCK`, `HBAR` (as `PLANCK / TAU`, so exact), `ELECTRON_MASS` (this is `m0`), `VACUUM_PERMITTIVITY`. Also `J_PER_EV` in `units.rs`. |
| Carries a source? | In the doc comment of each constant and in the module header, as prose. Not as a value a program can read. |
| Carries an uncertainty? | In the doc comment only (for example `8.854 187 8188(14)e-12`). The exact constants (`q`, `h`, `k_B`) have none, which is correct. |
| Cost to depend on it | None extra. M0 already takes `lindhard` for the random streams (roadmap M0, #3), so the crate is in the tree either way. |

Result: the **values** are a fit; the **source and uncertainty** are not in a
form frenkel's parameter type (#4) can use directly. That gap is small and
frenkel's, and it is closed in section 3.

## 3. Decision

**Take the values from `lindhard::constants` by the same pinned reference as
the random streams. Do not write a second table of constants in frenkel.**

1. One pin. M0 pins `lindhard` once (#3) and every milestone uses that pin.
   `c0eb1da7d6a1f3dfb376c8f761cddd2c91b5ae05` is the one `m5-thermal.md` uses;
   the constants are identical at the commit `m4-conduction.md` names, so the
   choice does not change any value. Moving the pin is a decision for the M0
   issue, not for a milestone.
2. #4 owns the **wrapping**, once. The M0 parameter type gets one module (for
   example `frenkel::constants`) that exposes each constant as a parameter
   carrying value (from `lindhard::constants`), unit, source
   ("CODATA 2022, doi:10.1103/RevModPhys.97.025002") and uncertainty (zero for
   the exact constants; the standard uncertainty from the CODATA listing for
   `ε0` and `m0`, written once there). M2, M3, M4 and M5 import from that
   module. None of them defines or re-cites a constant.
3. `docs/data-provenance.md` gets one row per constant, written once by #4,
   with source and uncertainty. The tests of that module check the stored
   values against the same NIST listing, as `lindhard` does, so a change of
   pin that changed a value would fail.
4. `m0` is `lindhard::constants::ELECTRON_MASS`. It is a constant. The
   tunnelling effective mass `m_ox` is a fitted, `assumed` parameter and is not
   part of this block (`m4-conduction.md` section 2).
5. Units are SI inside frenkel, as in `lindhard`. The electronvolt conversion
   is `lindhard::units::J_PER_EV`, which is `ELEMENTARY_CHARGE` and so exact.

### Why not build it in M0

The values would be the same digits, and each would need its own CODATA
provenance row and its own check against the NIST listing, which `lindhard`
has already done and recorded. Building it again is the duplicate this note
exists to prevent. The reason to build it would be that `lindhard` stopped
being a fit, for example if its `constants` module dropped CODATA 2022 or
became non-public. That would be a new written decision, not a quiet fork.

### Consequence for the other notes

`m2-kinetics.md`, `m4-conduction.md` and `m5-thermal.md` point here for their
constants. No change to their physics.

## 4. Open points for #4

- Whether the parameter type holds an uncertainty as an absolute or a relative
  number. The constants module follows whatever #4 chooses.
- The exact module name. This note fixes that there is one, not what it is
  called.

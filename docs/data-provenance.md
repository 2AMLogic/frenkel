# Data provenance

Every dataset, constant and example parameter in the tree has a row here. See
`CONTRIBUTING.md` for what counts as a source. A parameter that cannot be
sourced is labelled `assumed`.

## Rules

From `CONTRIBUTING.md`, section "Data":

> Every number that enters the tree as data needs a provenance entry in
> `docs/data-provenance.md`. It must be either computed from a published
> formula, or an experimental measurement cited to its paper, with its
> uncertainty. A parameter that cannot be sourced is labelled `assumed`, never
> "literature". "It came from a well-known table" is not provenance.

- **Output from a closed or copyleft simulator is never a source**, not even
  after interpolation or fitting (`CONTRIBUTING.md`, Tiers B and C). Oracle
  comparisons commit summary metrics only, and those are not data rows.
- In code, a value is a `frenkel::parameter::Parameter`. Its `Source` is a
  citation, a formula, or `Assumed`, matching the Source cell here. A
  citation key in code (a DOI is preferred) appears verbatim in the Source
  cell of the row.

## Columns

| Column | Content |
|---|---|
| Name | The item: a code symbol in backticks, or a short description of a dataset |
| Value | The value, or "as in" a file for a dataset |
| Unit | SI unit; `1` for dimensionless |
| Where used | The files that use it |
| Source | Full citation with DOI, a formula reference, or `assumed: <reason>` |
| Uncertainty | Absolute standard uncertainty in the same unit, `exact`, or `none` with the reason |
| Notes | Anything a reader needs to judge the row: `digitized from Fig. N`, the citation mark (`CONTRIBUTING.md`, "Citation marks"), a derived-value note |

## Table

| Name | Value | Unit | Where used | Source | Uncertainty | Notes |
|---|---|---|---|---|---|---|
| `BOLTZMANN` (`k_B`) | 1.380 649e-23 | J/K | `crates/frenkel/src/constants.rs` | CODATA 2022, P. J. Mohr et al., Rev. Mod. Phys. 97, 025002 (2025), doi:10.1103/RevModPhys.97.025002 | exact | Value from `lindhard::constants` at the pin; test checks it against the NIST listing |
| `ELEMENTARY_CHARGE` (`q`) | 1.602 176 634e-19 | C | `crates/frenkel/src/constants.rs` | CODATA 2022, P. J. Mohr et al., Rev. Mod. Phys. 97, 025002 (2025), doi:10.1103/RevModPhys.97.025002 | exact | Also the joules per electronvolt (`lindhard::units::J_PER_EV`) |
| `HBAR` (`ħ`) | 1.054 571 817...e-34 | J s | `crates/frenkel/src/constants.rs` | CODATA 2022, P. J. Mohr et al., Rev. Mod. Phys. 97, 025002 (2025), doi:10.1103/RevModPhys.97.025002 | exact | Computed as `h / 2π` from the exact `h` |
| `ELECTRON_MASS` (`m0`) | 9.109 383 7139e-31 | kg | `crates/frenkel/src/constants.rs` | CODATA 2022, P. J. Mohr et al., Rev. Mod. Phys. 97, 025002 (2025), doi:10.1103/RevModPhys.97.025002 | 2.8e-40 kg (standard) | Free-electron mass; a tunnelling effective mass is a separate `assumed` parameter |
| `VACUUM_PERMITTIVITY` (`ε0`, also `fields::EPS0`) | 8.854 187 8188e-12 | F/m | `crates/frenkel/src/constants.rs`, `crates/frenkel/src/fields.rs` | CODATA 2022, P. J. Mohr et al., Rev. Mod. Phys. 97, 025002 (2025), doi:10.1103/RevModPhys.97.025002 | 1.4e-21 F/m (standard) | `fields::EPS0` is an `f64` alias of this constant |
| Example layer thicknesses and relative permittivities (5 nm / 3.9, 3 nm / 20, and the five-layer test stack) | as in the tests | m, 1 | unit tests in `crates/frenkel/src/fields.rs` | assumed: illustrative numbers for checking the closed form, not material data | none; not used as reference data | |
| `DirectTunnelling` electrode Fermi energy `E_F` | supplied by the caller; tests use 5 eV and 10 eV | J | `crates/frenkel/src/conduction/direct_tunnelling.rs`, `crates/frenkel/tests/conduction_pre_breakdown.rs` | assumed: illustrative, not material data (design note `docs/design/m4-conduction.md` s2.2) | none; not used as reference data | No library default exists; the caller passes a `Parameter` |
| `DirectTunnelling` electrode transverse mass `m_t` | supplied by the caller; tests use 1.0 m0 | kg | `crates/frenkel/src/conduction/direct_tunnelling.rs`, `crates/frenkel/tests/conduction_pre_breakdown.rs` | assumed: illustrative, not material data (design note s2.2) | none; not used as reference data | `m_t = m0` is the case in which the zero-temperature DT limit reproduces the FN `A` (design note s2.1) |
| `PooleFrenkel` trap depth `φ_T` | supplied by the caller; tests use 0.2, 1 and 2 eV | J | `crates/frenkel/src/conduction/poole_frenkel.rs`, `crates/frenkel/tests/conduction_pre_breakdown.rs` | assumed: illustrative, not material data (design note s2.3) | none; not used as reference data | |
| `PooleFrenkel` optical relative permittivity `ε_r,opt` | supplied by the caller; tests use 4 | 1 | `crates/frenkel/src/conduction/poole_frenkel.rs`, `crates/frenkel/tests/conduction_pre_breakdown.rs` | assumed: illustrative, not material data (design note s2.3) | none; not used as reference data | |
| `PooleFrenkel` prefactor `μ N_c` | supplied by the caller; tests use 1e20 | 1/(V m s) | `crates/frenkel/src/conduction/poole_frenkel.rs`, `crates/frenkel/tests/conduction_pre_breakdown.rs` | assumed: illustrative, not material data (design note s2.3) | none; not used as reference data | One fit parameter, not two. The design note s2.3 table also lists a "native trap density"; the s2.3 equation has no slot for it (`μ N_c` absorbs it), so none is added |
| `PooleFrenkel` lowering factor `s` (`Lowering`) | 1 (`CoulombCentre`, default) or 1/2 (`Schottky`) | 1 | `crates/frenkel/src/conduction/poole_frenkel.rs` | Formula: `docs/design/m4-conduction.md s2.3` | exact | Model switch, [re-derived] in the design note: full lowering for an isolated Coulomb centre, half for an image-charge barrier |
| FN prefactor `A = q^3 m0 / (16 π^2 ħ m_ox φ_B)` | derived per profile | A/V^2 | `crates/frenkel/src/conduction/fowler_nordheim.rs` | Formula: `docs/design/m4-conduction.md s2.1` | none stated; follows from the constants and the layer's assumed `φ_B`, `m_ox` | [re-derived] in the design note; Fowler and Nordheim (1928) and Lenzlinger and Snow (1969) [unchecked], not read in #14. No image-force lowering, no temperature factor |
| FN slope `B = 4 sqrt(2 m_ox) φ_B^(3/2) / (3 ħ q)` | derived per profile | V/m | `crates/frenkel/src/conduction/fowler_nordheim.rs` | Formula: `docs/design/m4-conduction.md s2.1` | none stated; as for `A` | [re-derived] in the design note |
| PF coefficient `β = sqrt(q^3 / (π ε_r,opt ε0))` | derived from `ε_r,opt` | J (m/V)^(1/2) | `crates/frenkel/src/conduction/poole_frenkel.rs` | Formula: `docs/design/m4-conduction.md s2.3` | none stated; follows from the constants and the assumed `ε_r,opt` | [re-derived] in the design note; Frenkel (1938) [unchecked], not read in #14 |
| DT supply prefactor `q m_t / (2 π^2 ħ^3)` | derived from `m_t` | A/(m^2 J^2) | `crates/frenkel/src/conduction/direct_tunnelling.rs` | Formula: `docs/design/m4-conduction.md s2.2` | none stated; follows from the constants and the assumed `m_t` | [re-derived] in the design note (spin factor 2 included); Tsu and Esaki (1973) [unchecked], not read in #14 |
| Example barrier offsets, masses, thicknesses and biases of the M4 pre-breakdown tests (for example 3 eV / 0.5 m0 / 3 nm; 1.2 eV / 0.3 m0; -0.5 and -7 eV offsets for the no-barrier cases) | as in the tests | J, kg, m, V | `crates/frenkel/tests/conduction_pre_breakdown.rs`, unit tests in `crates/frenkel/src/conduction/` | assumed: illustrative numbers for checking the formulas, not material data | none; not used as reference data | |

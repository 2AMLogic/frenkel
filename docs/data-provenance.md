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
| Example percolation geometry: cell size `a0` = 1 nm, lateral sides of 1 to 100 cells (area `A` = side^2), thicknesses `t_ox` of 1 to 10 cells, plus the oversized and invalid geometries of the lattice refusal tests | 1e-9 (`a0`); as in the files for `A` and `t_ox` | m, m^2, m | `crates/frenkel/src/lattice.rs`, `crates/frenkel/src/percolation.rs` (unit tests and doc examples), `crates/frenkel/tests/percolation.rs`, `crates/frenkel/tests/percolation_determinism.rs`, `crates/frenkel/examples/percolation_bench.rs` | assumed: illustrative cell size and geometry, not material data | none; not used as reference data | `Source::Assumed` in code. A sourced `a0` is a separate datum |

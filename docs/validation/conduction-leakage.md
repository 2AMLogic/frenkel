# Validation: pre-breakdown leakage magnitude and read-bias resistance (M4)

Status: issue #360, **partly met**. Code: `StackIv::read_resistance`
(`crates/frenkel/src/conduction/stack.rs`). Test:
`crates/frenkel/tests/conduction_leakage_magnitude.rs`.

## What is not done, and why

The acceptance lines that compare simulated `J(V, T)` with a **read measured
curve** (SiO2 at two thicknesses, one deposited high-k film, four decades of
current; SILC against a stated stress; area and perimeter terms) are **not
met**. No source with a measured thin-film I–V curve could be fetched in this
session: Schuegraf and Hu 1994 and Lenzlinger and Snow 1969 are on the
paywalled list of #289, and an open-access search returned abstracts, not
curves. Per the issue's own fallback, nothing is substituted with synthetic
data or simulator output. The lines stay open and the sources stay on #289.
The residual table that would go here is therefore empty by design.

## What was built: `R_read` for intact, stressed and broken-down films

`R_read = V_read / |I_tot(V_read)|` from `StackIv`, with no series resistance.
Setup (all `Source::Assumed`, illustrative, **not material data**): one 3 nm
layer of 3 eV barrier and 0.5 m0, direct tunnelling + Poole–Frenkel + TAT
(2.5 eV traps), 4 x 4 x 3 lattice of 1 nm cells, 300 K, `V_read` = 0.5 V.
Stressed: half the defects of the draw that first percolates, no spot. Broken:
all defects plus the spot on the first spanning path (QPC branch). 32 samples,
face neighbours, seed 360.

| State | 10 % | median | 90 % |
|---|---|---|---|
| intact (`N_t = 0`) | 3.434e19 ohm | | |
| stressed | 7.758e16 ohm | 1.538e17 ohm | 3.062e17 ohm |
| broken-down | 4.235e4 ohm | 4.235e4 ohm | 4.235e4 ohm |

Reading: the ordering and the span (about 2 decades from stress, about 13 more
from the spot) are model behaviour under assumed parameters. The broken-down
quantiles coincide because the spot's QPC conductance is fixed by the model
and dominates the sum; its spread against compliance is #344. Neither the
span nor the absolute values may be quoted as a prediction.

## Design note §9

- **Q5 (WKB accuracy): closed for the measured geometry.** The existing test
  `dt_wkb_against_exact_airy_in_deep_tunnelling` compares WKB with the exact
  Airy transmission: WKB is within a factor 3.94 (ceiling `ln 4`), a prefactor
  error that does not grow with the exponent. Not measured: stacks thinner
  than 3 nm or multilayer; restated.
- **Q2 (PF/TAT double counting): restated.** Not measured. It needs a read
  source that separates the two channels in one film.
- **Q3 (QPC/ohmic cut-off): restated.** No paper with a better criterion than
  the conductance threshold was read.

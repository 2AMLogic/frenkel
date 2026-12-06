# Validation: pre-breakdown leakage magnitude and read-bias resistance (M4)

Status: issue #360, **partly met**. Code: `StackIv::read_resistance`
(`crates/frenkel/src/conduction/stack.rs`). Test:
`crates/frenkel/tests/conduction_leakage_magnitude.rs`.

## What is not done, and why

The acceptance lines that compare simulated `J(V, T)` with a **read measured
curve** (SiO2 at two thicknesses, one deposited high-k film, four decades of
current; SILC against a stated stress; area and perimeter terms) are **not
met**. M. Lenzlinger and E. H. Snow, *J. Appl. Phys.* 40, 278–283 (1969),
doi:10.1063/1.1657043, has now been **[read]** (#683): it confirms the
solid-state FN prefactor and exponent (`docs/design/m4-conduction.md` §2.1) and
finds pure area proportionality over a `10:1` `A/P` span at `E = 7.4 MV/cm`
(Fig. 3, p. 280), with slope-fitted `m*/m = 0.42` (Si, `Φ = 3.25 eV`), `0.39`
(Al, `3.2 eV`) and `0.48` (Mg, `2.4 eV`) over `E ≈ 4.5` to `10 MV/cm` and
`J = 10⁻¹⁰` to `10⁻⁵ A/cm²` (Figs. 5–6, p. 281, absolute `J` `5` to `10×` low
after a ~`10×` initial trapping drift; `80` to `420 K` temperature fits require
`m*/m = 0.96` and `0.94`, Figs. 7–8). However, its oxides are `64` to `500 nm`
thick (`45` to `100 V` at `100 nm`, pure high-field FN, no direct tunnelling),
so it does not supply the low-bias thin-film SiO2 curves, the deposited high-k
curve, or the SILC curve that #360 requires. Per the issue's fallback, nothing
is substituted with synthetic data or simulator output; the thin-film SiO2 and
high-k I–V requests stay on #289, and the residual table here stays empty by
design.

A second read source of measured low-bias SiO2 I–V is K. F. Schuegraf and
C. Hu, "Hole injection SiO2 breakdown model for very low voltage lifetime
extrapolation," *IEEE Trans. Electron Devices* 41(5), 761–767 (1994),
doi:10.1109/16.285029, **[read]** (#702). Its Fig. 11 (p. 764) plots gate
current density against gate voltage for 2.5, 3.0, 3.5, 5.1 and 7.6 nm oxides
with a direct-tunnelling model (its Eqs. (6)–(8)), and its Fig. 8 (p. 763)
the gate-emission and substrate-emission `J–V` of one 5.1 nm capacitor, which
fall on one curve against `V_ox` after the corrections of its Table I. It
prints no numerical barrier height, prefactor `A` or exponent `B`, and no
temperature or capacitor area for these plots, and it has nothing below
2.5 nm and no high-k film. A curve read from it could not be checked in
absolute terms, so none is digitized or entered: after Lenzlinger and Snow
it is a second read source of the curves' shape, and #360's thin-film SiO2
and high-k requests stay open for Lo et al. 1997 and Zhu et al. 2002.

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
  the conductance threshold was found: Lombardo et al. 2005, read in #702,
  lists its post-breakdown spot models without a criterion for choosing
  between them.

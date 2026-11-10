# Literature note: image-force lowering of the tunnelling barrier

Status: written for issue #442 (M4 conduction). Citation marks follow
`CONTRIBUTING.md`. Searched 2026-11-10; the search was bounded (one web
search plus fetching the candidate record), not exhaustive.

| Source | Mark | What it offers | Verdict |
|---|---|---|---|
| J. G. Simmons, J. Appl. Phys. 34, 1793 (1963) | [unchecked] | The form `V_i = −1.15 λ s² / (x (s − x))` for an insulator between two electrodes, quoted by issue #442 | Not found or opened. The prefactor of `λ` in the issue (`8π`) disagrees with the exact image series by a factor 2.3; `16π` is used (`docs/design/m4-conduction.md` section 2.2a) |
| J. C. Brewer et al., "Determination of energy barrier profiles for high-k dielectric materials utilizing bias-dependent internal photoemission", Appl. Phys. Lett. 85, 4133 (2004), doi:10.1063/1.1812831 | [abstract] | Record page at authors.library.caltech.edu/1680: abstract and bibliographic data. Effective barrier height depends strongly on bias, attributed mainly to image-potential lowering. SiO2 calibration offset 3.03 +- 0.1 eV | The attached PDF returned 404; the page states no barrier-versus-bias table for SiO2 and no optical permittivity. The abstract concerns Au/HfO2/Si and Au/Al2O3/Si, so the "15 nm SiO2, Fig. 3" description in the issue could not be matched to it |

**Result: not met.** No figure value was read, so the barrier height against
bias is checked against the closed forms only (the exact image series, the
analytic zero-bias maximum and a dense scan), as the issue allows. To meet it:
obtain the paper's full text and read Fig. 3, its optical permittivity, and
whether it uses the 1.15 form with `8π` or `16π`.

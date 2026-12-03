# Cathode-side treatment of a step with no kinetic energy: published models

Searched 2026-11-11 (issue #501). Question: does a published breakdown model
treat the region next to the cathode, where a tunnelling carrier has no
kinetic energy, by a rate floor, by tunnelling through it, or otherwise? This
revisits the Sources paragraph of `docs/design/m8-stacks.md` section 12.

## Sources read

| Key | Reference | Tier (CONTRIBUTING.md) | Mark |
|---|---|---|---|
| Padovani2023 | A. Padovani, J. Strand, P. La Torraca, A. Shluger, L. Larcher, "Modeling Degradation and Breakdown in SiO2 and High-k Gate Dielectrics", 5-page conference manuscript (accepted version obtained from the UCL repository, `discovery.ucl.ac.uk/10188802`; the venue line of the manuscript is an unfilled IEEE template, so the venue is not stated here) | Paper only. The framework it describes is the closed simulator Ginestra (Tier C); only the paper is used. | [read] |

A second copy of the same paper (4 pages, `in4.iue.tuwien.ac.at/pdfs/sispad2023/SISPAD2023_5-1.pdf`)
was also read; it has the same content.

## What the paper says that bears on the question

1. The rate of generating a defect is written as one effective-energy form
   (its Eq. 1), `G = R exp(-(E_A - p0 * (k+2)/3 * F) / (k_B T))`, with `R` a
   specific frequency, `E_A` the zero-field activation energy, `p0` an
   effective dipole moment, `k` the relative permittivity and `F` the local
   field. In the thermochemical reading this rate acts at every position of the
   film, with the local field and temperature; it has no condition on a
   carrier's kinetic energy.
2. In the carrier-injection (CI) reading the same form is kept and `R`
   contains the probability that a precursor site holds two electrons,
   computed by multiphonon trapping and detrapping (trap-trap, trap-band,
   trap-electrode). Position enters through the field and through the trap
   occupation, not through a kinetic energy.
3. Both readings give a nonzero generation rate at the cathode side. The paper
   treats stacks (SiOx/HfO2, layer by layer) by placing precursors with
   position and energy; it states no rate floor and no kinetic-energy gate.
4. The paper gives parameters for specific cases (activation energies,
   trap energies) by reference only. **No number is taken from it.**

## Reading against section 12

- The published models do not bridge a zero-energy region with a floor or with
  tunnelling through it. They use a different law that is nonzero everywhere.
  That is what section 12 argued: a cathode-side bridge is a second
  mechanism with its own parameters, not a treatment of the injection-energy
  law.
- The paper does not size a floor for the injection-energy law, so a floor
  added to `StackIv::injection` would still be `assumed`.
- Candidate for a film that must break down below the voltage at which every
  step gets energy: the effective-energy form above (thermochemical or CI).
  Adopting it needs its parameters sourced from papers whose full text is read;
  that is a separate issue, not this one.

## Queries and attempts

1. Web search: dielectric breakdown, bond breaking rate, tunnelling carrier
   energy, anode versus cathode, graded high-k. Found the Padovani manuscript,
   a Vienna thesis page (hole-catalysed bond breaking, anode hole injection),
   and the UCL IIRW and Al2O3 carrier-injection manuscripts (bulk trap
   generation by hot electrons from the cathode or hot holes from the anode).
2. Web search: Degraeve, Kaczer, Groeseneken 2000 review. Reached the record
   and abstract only: [abstract].
3. Fetch of the two Padovani PDFs: returned as binary; text extracted locally
   (throwaway `uvx --from pypdf` environment). Read.
4. Not read as full text in #501 (so not cited there as a treatment): the
   Vienna thesis page, the UCL IIRW and Al2O3 manuscripts, Bersuker 2001,
   Degraeve 2000 and Ghetti 2004 (cited inside Padovani2023) stay [abstract] or
   [unchecked]. McPherson et al. 2003 (`doi:10.1063/1.1565180`) was later
   **[read]** in #683: its Eq. (1) (`ΔH = ΔH_0* − p_0 [(2 + k)/3] E`, p. 2121)
   is the same local-field thermochemical enthalpy with no carrier-energy gate.

Search terms: "bond breaking rate tunnelling electron energy anode cathode
defect generation graded high-k stack"; "Degraeve Kaczer Groeseneken reliability
oxide thickness defect generation electron energy cathode".

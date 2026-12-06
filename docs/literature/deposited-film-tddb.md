# Literature note: breakdown time of thin deposited HfO2, Al2O3 and SiN (2 to 10 nm)

Status: written for issue #358 (M8 materials, M11 clause (c), `docs/roadmap.md`).
Sibling: `docs/literature/tddb-time-datasets.md` (#264, thermal SiO2 and general
search) and issue #343 (thermal SiO2 calibration). Citation marks follow
`CONTRIBUTING.md`.

**Result: path B for all three materials. No open source with per-device
times, or with `t63` and β against voltage/field/temperature as numbers, was
read.** No preset is added, `time_calibrated` stays `false`, no row is added to
`docs/data-provenance.md`, and no time is reconstructed from a β value. The
search was bounded (web search plus the fetches below, 2026-11-10), not
exhaustive. The issue accepts this outcome: "where no read dataset exists, the
preset stays `assumed` and the gap is listed on #289".

## Sources checked

| Source | Mark | What it offers | Reuse terms | Verdict |
|---|---|---|---|---|
| J. McPherson, J.-Y. Kim, A. Shanware, H. Mogul, *Appl. Phys. Lett.* 82(13), 2121–2123 (2003), doi:10.1063/1.1565180 | [read] (#683) | Eqs. (1)–(3) (pp. 2121–2122) scale theoretical `E_bd` to SiO2 (`15.0 MV/cm`) via `ΔH_0* ∝ N_bb T_melt`; Table II (p. 2122) predicts `HfO2` (`k = 25`): `6.7` (CN = 8) and `3.9 MV/cm` (CN = 4), `Al2O3` (`k = 9`): `13.8` (CN = 6) and `11.2 MV/cm` (CN = 4), `Si3N4` (`k = 7.5`): `10.2 MV/cm` (CN = 4, `M–O` formula). Measured TDDB in Figs. 2–3 (p. 2123; `5 × 10⁻⁵ cm²`, `140 °C`, `≥ 20` capacitors per `t_63` in **arbitrary time units**, `E_bd = 29.9 k^(−0.65) MV/cm`) covers only `SiO2 (k = 3.9)`, `HfSiON (k = 7)`, `Ta2O5 (k = 26)` and `PZT (k = 250)` | All rights reserved (AIP) | Not usable for #358: no measured `HfO2`, `Al2O3` or `Si3N4` film, and Fig. 2's time axis is in arbitrary units with no `β` reported |
| J. Strand, P. La Torraca, A. Padovani, L. Larcher, A. L. Shluger, *J. Appl. Phys.* 131, 234501 (2022), doi:10.1063/5.0083189 (a-HfO2 MIM, multiscale model) | [read] for the parts cited here (full PDF text extracted; equations not taken) | A simulation, not a measurement. Its Fig. 5 compares 30 simulated devices at 3.1 V and 3.4 V constant-voltage stress with experimental Weibull plots of **5 nm** a-HfO2 MIMs, area-normalised to 1 µm², with a β = 0.8 guide line. The experimental points come from Padovani et al., *IEEE Electron Device Lett.* 34, 680 (2013) (its Ref. 65), not from this paper. No table of times, `t63` or β | CC BY 4.0 (stated in the PDF) | Not taken. Figure only, two voltages, and the experimental points belong to Ref. 65, a closed-journal paper. Digitizing the figure would be the point-by-point reuse `tddb-time-datasets.md` rejects. Also a model output: not reference data for a model of a different kind |
| Padovani, Larcher, Bersuker, Pavan, *IEEE Electron Device Lett.* 34, 680 (2013), doi:10.1109/LED.2013.2251602, "Charge transport and degradation in HfO2 and HfOx dielectrics" | [unchecked] (named in the Strand reference list only) | The source of the 5 nm HfO2 experimental Weibull plots above | Closed journal | Not read. Listed on #289 |
| Search hit: Microelectron. Reliab. (2003), hard breakdown β ≈ 2 and soft breakdown β ≈ 1.4 for EOT 14 Å HfO2 | [abstract] (search snippet only) | Slopes by breakdown type | Paywalled | Not taken. No number used |
| Search hit: O'Connor, Hughes, Kauerauf, 0.7 nm EOT HfO2 pFET TDDB and SILC (cited by Strand 2022 as its Ref. 67; also the source of "β about 1.2" in a search snippet) | [abstract] | β about 1.2 at 0.7 nm EOT, ten-year operating voltage above 1 V | Paywalled | Not taken. No number used |
| Search hit: Ng, Akbar, Lee, "Thickness dependence of Weibull slopes of HfO2 gate dielectrics", *IEEE Electron Device Lett.* 24, 40 (2003) (title as it appears in the Strand reference list; author order not checked) | [abstract] (reference list only) | The β-against-thickness result the issue asks for | Paywalled | Not read. Listed on #289 |
| Search hit: J. Appl. Phys. (2018), TDDB of ALD Al2O3 on GaN, Weibull β of 8 or more | [abstract] | Thickness and acceleration law not in the snippet. GaN substrate, outside the 2 to 10 nm Si-stack framing unless the film is in range | Paywalled | Not taken |
| Search hit: PEALD Al2O3 in GaN MISHEMTs (1/E model, 1.25 eV activation) | [abstract] | Constant-voltage TDDB; thickness not seen | Not stated | Not taken |
| Search hit: plasma ALD TiN/Al2O3 MOS capacitors, J. Appl. Phys. (2009), Weibull breakdown field about 7.5 MV/cm | [abstract] | Breakdown field only; thickness not seen | Paywalled | Not taken |
| Search hit: PECVD SiNx MIM capacitors, *Microelectron. Eng.* (2008), Weibull E0 at 63.2 % and slope m, TDDB and area effects (NYCU repository) | [abstract] | The repository PDF returned only the text "DSpace" to the fetch tool; no body was read | Not stated | Unresolved. A person could open it; if it tabulates `t63` and β with thickness and stress, it may qualify. Listed on #289 |
| Search hit: SiN MIM TDDB models (constant ΔE; I-model for PEN), Raymond et al. 2004 (plasma SiN MIM, very large β) | [abstract] | Model comparisons, not data | Paywalled | Not taken. Mostly tens of nm, above the 2 to 10 nm range |
| Two Nature Scientific Reports pages (`s41598-022-09054-7`, PDF and landing page) | not read | Returned a redirect to an identity-provider cookie gate; not followed | Not stated | Unresolved. Not identified; topic unknown |

## Answers to the acceptance criteria that can be answered

- **Breakdown field and thickness dependence, TDDB against field/voltage/temperature, β against thickness (per material):** no read source gives them as numbers. Strand 2022 [read] gives only the statement that its model reproduces 5 nm HfO2 at two voltages with β of order 0.8 in Fig. 5, which is a model-versus-figure comparison and not a dataset.
- **Named preset reporting `time_calibrated = true`, validity range, extrapolation warning:** not built. There is no dataset to bound a range with. The mechanism is #343's; see below.
- **Reproduce one read dataset in `t63` and β over two decades:** not met for any of the three materials (0 of 3).
- **Polarity and electrode stack:** not answerable. The Strand 2022 experimental stack is "a-HfO2 MIM" as the text states; the electrodes are named in Ref. 65, unread.
- **Sub-millisecond regime:** no read source reaches it. Not stated as failing or holding anywhere read.
- **Provenance rows:** none added, since no number enters the tree.
- **Gaps for #289:** see the list below.

## SiN trap parameters (M8 clause (b)): Nasyrov and Gritsenko 2011, read in #702

K. A. Nasyrov and V. A. Gritsenko, "Charge transport in dielectrics via
tunneling between traps," *J. Appl. Phys.* 109, 093705 (2011),
doi:10.1063/1.3587452, **[read]** (#702, text in full). It is a conduction
model, tunnelling between phonon-coupled neutral traps, not a breakdown
dataset:

- A trap is a single-mode oscillator with a thermal ionisation energy `W_T`
  and an optical one, `W_opt`; its Eq. (1) has `Q₀²/2 = W_opt − W_T`. Its
  Eq. (10) carries `exp[−(W_opt − W_T)/(2kT)]`, so "a certain activation
  energy, `(W_opt − W_T)/2`, has to be overcome in the tunneling process".
- **SiN_x values, Fig. 4 caption (p. 093705-5), the inputs of fits to
  measured currents at room temperature on about 100 nm CVD SiN_x films:**
  `W_T` of 1.7, 1.5, 1.55 and 1.7 eV and `W_opt` of 3.5, 3, 3 and 3 eV for
  SiH₄/NH₃ ratios 0.02, 0.1, 0.2 and 0.5 (trap densities `10¹⁹` to
  `3 × 10²² cm⁻³`), with `m* = 0.5 m0` throughout and an injection barrier
  `U` of 2.1 to 2.3 eV.
- **Not given:** a phonon energy. The model uses a classical oscillator
  coordinate and prints no `ħω`.

Against the stored SiN set (`crates/frenkel/src/materials.rs`: trap depth
1.5 to 1.6 eV, electron mass 0.4 to 0.5): the thermal energies and the mass
agree, the optical energies are new, and nothing is added, because clause (b)
asks for a phonon energy and the paper has none. The values have a context
row in `docs/data-provenance.md`.

## Papers to collect (for #289)

1. Padovani et al., *IEEE Electron Device Lett.* 34, 680 (2013): the 5 nm a-HfO2 MIM data behind Strand 2022 Fig. 5. Check whether it tabulates times.
2. Thickness dependence of Weibull slopes of HfO2 gate dielectrics, *IEEE Electron Device Lett.* 24, 40 (2003).
3. PECVD SiNx MIM capacitor TDDB paper, *Microelectron. Eng.* (2008), the NYCU repository copy (the fetch returned no text; a browser may succeed).
4. The Nature Scientific Reports article `s41598-022-09054-7`, to identify it.
5. Any ALD Al2O3 TDDB paper on Si at 2 to 10 nm with times against voltage. None was identified in the search.

Not traced: whether #289 already lists any of these (the issue says only that
McPherson 2003 and Nasyrov and Gritsenko 2011 are listed; both are now read,
in #683 and #702).

## Reuse of #343 and #360

- A preset for these films reuses the preset and extrapolation-warning
  mechanism of #343 ("a block is designed once"). #343 has not merged (its PR
  #375 is a docs-only record of the same outcome), so none exists to reuse.
- #360 (leakage magnitude, M4) may reuse the same sources. Strand 2022 also
  carries material for it; not taken here.

## Next steps

1. A person collects items 1 to 3 above and adds them to #289.
2. If any tabulates times with `n` and censoring and its terms allow reuse,
   add a `docs/data-provenance.md` row, a validity range and
   `docs/validation/deposited-film-tddb.md`, and reopen the fit.
3. Until then `time_calibrated` stays `false` for HfO2, Al2O3 and SiN.

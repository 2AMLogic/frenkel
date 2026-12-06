# M2 design note: defect-generation kinetics and time integration

Status: draft for review. Milestone: M2 in [`roadmap.md`](../roadmap.md).
Scope: documentation only. No Rust code exists yet; `lindhard`'s stream (#3),
the parameter type (#4) and the lattice (#5) are referred to as planned
interfaces.

## 0. Verification status of this note (read first)

The M2 issue requires every citation and equation to be checked against the
paper itself. Marks are the shared citation marks of `CONTRIBUTING.md`
("Citation marks"). This is what has and has not been done:

| Item | Status |
|---|---|
| Bibliographic details (authors, journal, volume, pages, year) of all references in section 9 | Checked against Crossref records on 2026-11-05. They match. |
| Equations and regimes in section 2 | Written from the standard form of each law. **Not yet compared with the paper text**, which the author of this draft could not open. Each is marked [unchecked], except where a law's issue has since read its source: section 2.1 [read] against McPherson and Mogul (1998), whose full text confirmed the form #23 had re-derived (#96), section 2.2 [read] for the 1985 paper (#702) and the 1986 letter (#284), section 2.3 [read] against Wu et al. (2002), corrected where they differ (#26), section 2.4 [read] against Suñé and Wu (2004) (#28), and sections 2.5 and 2.6 [read] against Chen et al. (2006), Suzumura et al. (2006) and Lloyd et al. (2006) (#372). Items still marked [unchecked] inside those sections stay so. |
| Section 4 trait sketch | Checked against sections 2, 5 and 6 by #22 and implemented as `frenkel::kinetics`; the as-built differences are listed at the end of section 4. Section 4 quotes no paper equation, so no citation mark changes. The marks of section 2 stay [unchecked] until each law's own issue reads its paper. |
| Numerical parameter values | **Two are quoted,** each from a [read] paper: `n = 44` (Wu et al. 2002, Fig. 7 caption; section 2.3) and the exponent 38 of `ζ ∝ E_max^38` (Suñé and Wu 2004, Fig. 2 caption; section 2.4), with the validity limits of those two sections read or digitized from the same papers. Section 2.1 records McPherson and Mogul's (1998) `ΔH₀ = 1.15 eV` and `a = 7.2 e·Å` and the field and temperature range of the data they compare against (read from Figs. 9 and 10); the law stores none of these, and the range ships as an opt-in `Validity`. Sections 2.5 and 2.6 record what Chen et al. (2006), Suzumura et al. (2006) and Lloyd et al. (2006) state (zero-field energy, slopes, fitted permittivities and the curves of Lloyd's Fig. 3), each read from the paper and entered with a row. Every other value is `assumed`. A value is entered only when someone has read it in the paper, with a `docs/data-provenance.md` row. |

Before any M2 implementation issue (section 8) starts, the reviewer or the
implementer opens the cited paper and upgrades the [unchecked] marks for that law.

## 1. Prior art and what is taken from it

- **Random streams (lindhard, MIT, Tier A).** `lindhard::rng::stream(seed,
  index)` returns a ChaCha8 stream keyed on `(seed, index)`.
  `lindhard::rng::run_particles` gives each history its own stream, splits
  histories into chunks whose size does not depend on the thread count, gives
  each chunk its own tally and merges the tallies in chunk order. Its
  determinism test is `lindhard/tests/determinism.rs`. frenkel takes this by the
  pinned reference in the Tier A table of `CONTRIBUTING.md` (M0) and does **not** design another stream or driver. A
  frenkel "history" is one oxide sample.
- **Tally layout.** Integer counts merge exactly; floating-point accumulators
  merge in chunk order. The M2 outputs (`t_BD`, `Q_BD` per sample) are plain
  per-sample records, so they merge by concatenation in sample order.
- **One open interface need.** lindhard keys a stream on one `u64`. Section 5
  needs a second address inside a sample (the cell). ChaCha allows this by
  seeking within a stream (word position). #3 must expose it, or state why
  it cannot. This note does not invent a second key scheme.
- **Fields (geode-fem).** Which per-cell field a rate law receives from a 2-D/3-D
  solve, and whether geode-fem can supply it, is the M3 fitness check (#10).
  This note only fixes what the rate law needs: a scalar local field per cell.

## 2. Model survey

Notation: `E_ox` oxide field, `V` gate voltage, `T` temperature, `k` Boltzmann
constant (from the M0 constants module, `m0-constants.md`), `TF` time to failure (a characteristic time of a population, not the
rate of one cell). Every law below is a statement about how `TF` (and so the
generation rate) **accelerates**, which matters in section 3.

### 2.1 Thermochemical E model

Source: J. W. McPherson and H. C. Mogul, J. Appl. Phys. 84, 1513 (1998),
doi:10.1063/1.368217. [read] The full text (pp. 1513–1523, with the appendix
and references) was read for #96 from a licensed copy supplied by the
operator. Earlier attempts to obtain it (#23, #96 first and second passes,
2026-11-06) found it closed access: the publisher page offers the abstract
only, and Unpaywall lists no open copy. Implementation:
`frenkel::kinetics::thermochemical_e`.

- Equation, as the paper writes it. The local field is
  `E_loc = E_ox + L(P/ε₀) = (1 + Lχ) E_ox` (Eq. (7)), with `L` the Lorentz
  factor, 1/3 for cubic symmetry and "generally assumed for SiO₂", and `χ`
  the electric susceptibility, 2.9 (p. 1515); hence
  `E_loc = ((3 + χ)/3) E_ox` (Eq. (18)). The activation enthalpy of Si–Si
  bond breakage at an oxygen vacancy is lowered by the permanent-dipole
  energy, `ΔH = ΔH₀ − p E_loc` with `p = 3(z*e)(1.2 Å)` (Eqs. (20), (21)).
  The induced-dipole term `½αE_loc²` of Eqs. (19)–(20) is dropped, shown to
  be below 1 % of `p E_loc` at 10 MV/cm (Eq. (22)). First-order breakage
  `dN/dt = −kN` (Eq. (23)) with `k = ν₀ exp(−(ΔH₀ − a E_ox)/kT)` and
  effective dipole moment `a = (1 + Lχ) p` (Eq. (24)) gives
  `TF = ln(1/f_c)/k` (Eq. (25)), and so
  `TF = A₀ exp[(ΔH₀ − a E_ox)/kT]` (Eq. (27)). The field acceleration
  parameter is `γ = a/kT` (Fig. 10; Eq. (38) for one defect type). [read]
- **Agreement with the implementation.** The #23 law, [re-derived] from the
  abstract as `ΔH(E_ox) = ΔH₀ − p₀ L E_ox`, `p_eff = p₀ L`,
  `E_loc = L E_ox`, is the paper's law: `p₀` is the paper's `p`, `p_eff` its
  `a`, and `A` its `A₀ = ln(1/f_c)/ν₀`. Neither the code nor the tests had
  to change. One naming difference is documented, not changed: the code's
  `L` is the paper's whole factor `1 + Lχ`, not its Lorentz factor `L`. With
  `χ = κ − 1` (the paper uses `ε_r = 3.9`, Eq. (8), and `χ = 2.9`) the
  paper's relation is `1 + χ/3 = (2 + κ)/3`, the [textbook] Lorentz
  relation; 1.967 for SiO₂.
- Values in the paper, for the Si–Si bond of an oxygen vacancy (Eq. (27)
  and p. 1518). `z* ≈ 1`, justified as Si–O being very polar; note that the
  paper's own estimate from Eq. (5) is `Z* = 0.7` (p. 1515), and Eq. (27)
  does not use it. `ΔH₀ = 1.15 eV` per bond, "estimated from the average
  Si–Si binding energy from bulk samples" and given as 450 kJ/mole (its
  Ref. 25, K. Ralls, T. Courtney and J. Wulff, *Introduction to Materials
  Science and Engineering*, Wiley 1976, p. 38 [unchecked]). The two figures
  do not convert into each other directly: 450 kJ/mol is 4.66 eV, about four
  times 1.15 eV; the paper does not show the step. `a = 7.2 e·Å`, from
  `3 × 1.2 e·Å × 2` (Fig. 10), that is with `(3 + χ)/3` rounded to 2; the
  unrounded factor gives 7.08 e·Å. The paper stresses that no parameter was
  optimized against the data. [read] Provenance rows record these; the law
  still stores none of them.
- Temperature dependence: Arrhenius in `ΔH₀`, plus `γ ∝ 1/T`; the field and
  temperature terms do not separate. For one defect type, `ΔH` falls
  linearly with `E_ox` (Eq. (21), Fig. 9) and `γ` goes as `1/T` (Fig. 10).
  [read]
- Defect mixing, not implemented: with several disturbed-bond types `j`,
  each with its own `(ΔH₀)_j` and `a_j = p_j(1 + L_j χ)` (Eqs. (28), (29)),
  the effective `γ_eff` and `(ΔH)_eff` are rate-weighted averages
  (Eqs. (30)–(40)), with populations quenched in at the growth temperature
  (Eq. (41)). Two-state mixing gives a nearly temperature-independent `γ`
  and a field-independent `ΔH` over part of the range (Figs. 12–15;
  mixing parameter `η`, Eqs. (43), (44)). The paper's two-state examples are
  `a₂ = 3.0 e·Å`, `(ΔH₀)₂ = 1.25 eV`, `a₁ = 6.8 e·Å`, `(ΔH₀)₁ = 1.7 eV`
  (Figs. 12, 13), and a fit to Suehle and Chaparala's data (its Ref. 27;
  the Fig. 14 legend says "Ref. 25", which looks like a misprint) with
  `a₂ = 7.4 e·Å`, `(ΔH₀)₂ = 1.3 eV`, `a₁ = 13.0 e·Å`, `(ΔH₀)₁ = 1.95 eV`,
  `T_growth = 850 °C`. The implementation is one defect type; these values
  are not entered. [read]
- Regime and validity. The paper ran no experiment of its own. It compares
  Eq. (27) with M. Kimura's TDDB data (IRPS 1997, p. 190, its Ref. 15)
  [secondhand] in Figs. 9 and 10. As reported there, those data span about
  9 to 11 MV/cm (three points, read from Fig. 9, ±0.2 MV/cm) and 298 to
  398 K (three points at `1000/T` ≈ 3.37, 2.88, 2.51, read from Fig. 10,
  ±0.03, about ±3 K). The model points beside them reproduce
  `1.15 eV − 7.2 e·Å·E` at 9, 10 and 11 MV/cm and `7.2 e·Å/kT` at 298, 348
  and 398 K, which confirms both readings. The paper states **no oxide
  thickness** for these data, so none is entered. Its introduction calls
  `≤ 10 MV/cm` "low field" for the E model in general; that is a regime
  label, not a tested range. The cited range ships as
  `thermochemical_e::FIGS_9_10_VALIDITY`, applied through
  `ThermochemicalE::with_validity`; the default validity remains the form's
  own (`0 ≤ E_ox ≤ ΔH₀ / p_eff`, `T > 0`). One provenance row per bound.
- Parameters: `A` (prefactor, calibrated, `assumed` until fitted), `ΔH₀`,
  `p₀` and `L`. The implementation takes `λ_ref`, `E_ref`, `T_ref`, `ΔH₀`,
  `p₀` and `L` from the caller, so the law holds no numbers; a caller using
  the paper's values cites them under the key `doi:10.1063/1.368217`.
- Polarity: the paper treats the field magnitude and makes no statement that
  the rate depends on its sign (section 6).
- Does not fit: not a current-driven law. It has no oxide-current input. The
  paper argues that field, not current, drives low-field TDDB (Summary).

### 2.2 1/E (hole generation) model

Sources: I. C. Chen, S. Holland and C. Hu, IEEE Trans. Electron Devices 32, 413
(1985), doi:10.1109/T-ED.1985.21957. [read] (#702; below). I. C. Chen, S. Holland and
C. Hu, "Hole trapping and breakdown in thin SiO2," IEEE Electron Device Lett.
7(3), 164 (1986), doi:10.1109/EDL.1986.26332. [read] (#284; below).

Checked for #25 on 2026-11-06. At that date the full text was closed access
and was not read; only the bibliographic record and the abstract were seen.
The abstract says, in words, that `log t_BD` varies linearly with `1/E`
rather than with `E`, which agrees with the equation below. It attributes
breakdown to hole trapping at the cathode interface, with the holes generated
by impact ionization in the SiO₂, and the field acceleration to the field
dependence of the impact-ionization coefficient and of the Fowler–Nordheim
current. The name "anode hole injection" is the one the model is usually
given; it is not the abstract's wording, and the 1986 letter below does not
support it. Under the [abstract] mark no number was taken from it. The paper
was read for #702 on 2026-12-06 (fleet paper library, through its OCR text
layer, with the quoted lines checked on the page). As read, still no number
is entered, so `frenkel::kinetics::one_over_e` ships no value of `G` and
enters no thickness range or field limit (all `assumed`, supplied by the
caller). Content, with the places it was read:

- **Samples, pp. 413–414.** Polysilicon-gate capacitors on 10–20 Ω·cm
  (100) p-type silicon; oxides of 7.9 to 32 nm; constant-current and
  constant-voltage stress.
- **The 1/E slope of `t_BD`.** "approximately 140 decades per centimeter per
  megavolt for the 7.9 nm oxide, with approximately 25 percent of this coming
  from the field dependence of the impact ionization coefficient" (abstract,
  p. 413; repeated pp. 419–420). Fig. 9(a) plots `t_BD` against `1/E_ox` with
  `E_ox = V_ox/T_ox`; Fig. 9(b) and (c) resolve it into 40 decades per cm/MV
  (impact ionisation) and 110 (Fowler–Nordheim current), "as predicted by
  (15)". For this one oxide `G ≈ 140 ln(10) ≈ 322 MV/cm` (arithmetic on the
  paper's value, not a printed number).
- **Eq. (15) and Eq. (12).** `t_BD ≈ c/[J_w (M_w − 1)] ≈ c* exp((B + H)/E)`,
  and `α = α₀ exp(−H/E)` with "H = 78 MV/cm and α₀ = 3.3 × 10⁶ at room
  temperature" (p. 418). The 78 MV/cm is the 1986 letter's slope below.
- **Not printed:** the prefactor `c*`, the Fowler–Nordheim `B`, the barrier
  height and any temperature dependence. The 13 nm oxide is plotted against
  `E_ox` only (Fig. 8); the 17 and 32 nm oxides have no 1/E plot. The paper's
  field acceleration is therefore one value for one oxide, and #95's field
  limit, thickness range and temperature term cannot be filled from it.

The 1986 letter, read for #284 (the operator supplied the PDF; it is not in
the repository). Content, with the places it was read:

- **Eq. (1), p. 164.** `ΔV_FB = −(x̄/ε_ox) Q⁺ = −(x̄/ε_ox) γ α(E_ox)
  (T_ox − T_t) F`, with `T_t = φ_B/(qE_ox)`, `φ_B = 3.2 eV` and fluence
  `F = J t`. Valid only for small `ΔV_FB`, before recombination saturates it.
- **Fig. 2(a), p. 165.** `log(γα)` against `1/E` is a straight line of slope
  **78 MV/cm** for the 13 and 20 nm oxides, "at least for the field range
  between 7.4 and 14.2 MV/cm" (the abstract: "7 to 14 MV/cm"). The 7.9 nm
  oxide falls below the line at low field, attributed to a low oxide voltage
  of 7 to 10 V. No `ΔV_FB` was detectable in the 3.5 and 4.5 nm oxides.
- **p. 166.** "For γ ≈ 0.08, α in cm⁻¹ can be expressed as
  α = 3.2×10⁶ e^(−78 MV/cm/E)." γ = 0.08 is an "arbitrary but reasonable
  choice"; only `γα` is measured, so the 78 MV/cm slope is independent of γ
  and the 3.2×10⁶ prefactor is not. The prefactor is not entered.
- **Eqs. (3) and (4), p. 166.** Breakdown at a critical trapped-hole density,
  `Q⁺ ≈ η α(E_ox) Q_BD = const`, so `Q_BD(E_ox) ∝ 1/(η α(E_ox))`, with `η` a
  "weakness factor". Fig. 3 shows `log Q_BD` and `log(1/γα)` against `1/E`
  with similar slopes; this is qualitative, and no separate `Q_BD` slope is
  fitted.
- **Thickness.** `η` is larger in very thin oxides: the 7.9 nm oxide has a
  lower `Q_BD` than the 13 nm one despite a larger `1/γα`. `η` is "expected
  to be process dependent". Fig. 4 (3.5 to 7.9 nm): `Q_BD` rises steeply at
  low voltage, to 8000 C/cm² for 3.5 nm at the edge of direct tunnelling.
- **Samples.** n⁺ poly-gate MOS capacitors on p-type Si, oxides 3.5 to 20 nm,
  dry O₂ at 900 °C.

What this gives M2: a [read] coefficient `H = 78 MV/cm` for the 1/E form of
the **hole generation**, and through Eq. (4) of **`Q_BD`**, valid over
7.4 to 14.2 MV/cm for 13 to 20 nm oxides with an oxide voltage above about
9 V. It is shipped as `kinetics::one_over_e::chen_1986::H` with that range as
metadata, not enforced by `validity()`. What it does not give: a `t_BD`
constant `G`. `t_BD = Q_BD / J`, so `G` also contains the field dependence of
the Fowler–Nordheim current, which the letter does not state. No `G` is taken
from it; any `G` built from `H` and a Fowler–Nordheim coefficient is derived,
labelled so, and cites that coefficient's source (M4). `λ_ref` and `E_ref`
stay assumed (M11).

**Naming.** The letter says the holes come from impact ionisation and
band-tail transitions *within the oxide*, and rules out hot-hole injection
from the anode as unlikely (p. 166, citing Nissan-Cohen). "Anode hole
injection" is therefore not this paper's mechanism; the heading now says
"hole generation". The roadmap's M2 wording is kept as the model's common
name.

The 1985 paper is [read] (#702, 2026-12-06).

Full-text attempt for #95, 2026-11-06: not obtained. The DOI resolves to the
publisher's page (IEEE Xplore, document 1484704), which is subscription
access, and the Unpaywall record for the DOI lists the article as closed
(`oa_status: closed`, no open-access or repository copy). No unauthorised
copy was sought and no number was taken from a secondary source; the paper
was read from the licensed copy in the fleet paper library. The reading
changed the mark only. The heading, the field limit, the thickness range and
the temperature dependence are unchanged, because the paper gives none of
them for `t_BD`; `validity()` stays domain-only with an unbounded
temperature, and `G` stays `assumed`. The steps of #95 stand as its
acceptance criteria.

**Schuegraf and Hu 1994** ([read], #702), IEEE Trans. Electron Devices 41(5),
761–767, doi:10.1109/16.285029, treats oxides of 25 to 130 Å (abstract). Its
Eq. (9), p. 764, gives the lifetime extrapolation slope against thickness,
`G = 400 + 190 exp(−(X_ox − 39)/X)` MV/cm, "for oxides thickness greater
than 39 Å, with X = 15 Å. For thinner oxides, the extrapolation slope is
about 650 MV/cm", where the earlier hole-induced 1/E model "predicts a
constant extrapolation slope of 350 MV/cm"; even so, "the maximum acceptable
oxide field for 10 year lifetime varies by only about 10%". Its Eq. (1) uses
a hole-generation efficiency `α_p Θ_p` with `α_p ≅ 0.08`, a scattering length
of 15 Å and `m_ox = 0.5 m₀` (p. 764). The thickness-dependent `G` is not
entered: it is the extrapolation slope of a lifetime model with its own
hole-fluence criterion, not a `G` for the form above. The same paper's
measured I–V is recorded in `docs/validation/conduction-leakage.md`.

- Equation: `TF = τ₀ · exp(G / E_ox)`, with `G` a field constant. The
  derivation in the paper ties it to the field dependence of the Fowler–Nordheim
  electron current through the oxide, so the law is a statement about the charge
  that must flow.
- Temperature dependence: weak in the paper's description. Its form and size
  are to be copied from the paper. [unchecked] The abstract gives none, so the
  implementation (#25) has no temperature term and an unbounded temperature
  validity until the full text is read.
- Regime: **high-field**, Fowler–Nordheim conduction. Stated limit and thickness
  range: to be copied from the paper. [unchecked] Outside it the law must not be
  silently applied (section 7).
- Parameters: `τ₀`, `G`. Not quoted here. As built (#25), `τ₀` cancels in
  `AF` (section 3); the law takes `λ_ref`, a reference field `E_ref` and `G`,
  all `assumed`.
- Fit with the trait: it is expressible as an acceleration in `E_ox`, so it fits
  the field-driven interface. Its physics is current-driven, so an
  implementation that also takes `J` (section 4) can express it more faithfully
  once M4 supplies a conduction model.

### 2.3 Power-law voltage acceleration

Sources:

- E. Y. Wu and J. Suñé, Microelectron. Reliab. 45, 1809–1834 (2005),
  doi:10.1016/j.microrel.2005.04.004. **[read]** (#683): all 26 pages, Eqs.
  (1) to (15), Figs. 1 to 29. Confirms `T_BD ∝ V_G^(−n)` with `γ(V) = n / V`
  and `n = 44` across `1.2` to `5.0 nm` NFET and `1.6` to `5.0 nm` PFET at
  `140 °C` (Fig. 13, p. 1818; `43.4, 44.0, 42.9, 41.6 ± 3` for `1.67` and
  `2.45 nm` in Fig. 12), `n` constant within ~10 % across `T_OX` to first order
  (Fig. 11, p. 1817), voltage- and temperature-independent Weibull slopes up to
  `200 °C` (`β = (T_INT + T_OX) / a_0` with `a_0 = 1.83 nm, T_INT = 0.37 nm`,
  Eq. (4), Figs. 3–4, p. 1813), non-Arrhenius `T` activation over `30` to
  `200 °C` with no single `E_a` value (Figs. 14–17, pp. 1819–1821), and
  defect-generation efficiency `f(E_MAX) ∝ E_MAX^38` below an `E_MAX ≈ 5–6 eV`
  direct-excitation plateau (Eqs. (14)–(15), Fig. 25, pp. 1826–1828).
- E. Y. Wu, E. J. Nowak, A. Vayshenker, W. L. Lai and D. L. Harmon, IBM J.
  Res. Dev. 46(2/3), 287 (2002), doi:10.1147/rd.462.0287 (Wu2002 in
  `docs/literature/weibull-thickness.md`, archived publisher copy). [read],
  sections 4, 6 and 8, Eqs. (4) to (6), Figs. 6 to 8. Its figures are
  reprinted from Wu et al., IEDM 2000 and IEEE Trans. Device Mater. Reliab.
  1, 69 (2001) [unchecked].

What Wu et al. (2002) say, and what #26 implements
(`crates/frenkel/src/kinetics/power_law.rs`):

- Equation: Eq. (4), `(V / T_BD) ∂T_BD/∂V = const = n(T)`, the power law
  `T_BD ∝ V^(−n)` at fixed temperature. The local exponential slope
  `γ = −∂ ln T_BD/∂V = n/V` is linear in `1/V` (Fig. 6). `n = 44` for
  2.67-nm SiO2 at 140 °C (Fig. 7 caption). [read]
- `n` is constant in `V` over the data (Fig. 6, "without qualification",
  p. 294); the apparent rise of an exponential-law acceleration at low voltage
  is the power law (section 4). [read]
- Thickness: **corrected.** This note said `n` and `E_a` depend on oxide
  thickness. Wu et al. (2002) say the opposite for 1.2 nm to 5.0 nm: the
  acceleration at fixed `T_BD` is the same "irrespective of temperature or
  `T_OX`" (Eq. (5), p. 294), all thicknesses lie on one power law (Fig. 6),
  the apparent thickness dependence is "an artifact" of stressing thinner
  oxides at lower voltage (p. 291), and the strong temperature dependence of
  thin oxides is due to the low stress voltage, not to `T_OX` (p. 293). The
  law keeps `t_ox` as a constructor input with `dn/dt_ox = dE_a/dt_ox = 0`
  from these statements. Wu and Suñé (2005) was read in full (#683) and
  does not say otherwise: its statements on `t_ox` are the ones above. [read]
- Temperature: `n` depends on `T` (Eq. (4); larger at lower `T` about a fixed
  voltage, section 6), and `T_BD = T_BD0(V) exp(a(V)/T + b(V)/T²)` is
  non-Arrhenius with voltage-dependent coefficients (Eq. (6)), for which no
  values are given. [read] The implementation simplifies this to a constant
  `n` (the 140 °C value) and an Arrhenius factor `exp(E_a/kT)` with an
  `assumed` default `E_a` that the caller can override
  (`PowerLaw::with_activation_energy`), taking only the sign from Fig. 8
  (`T_BD` shorter at higher `T`).
- Regime (the law's `validity()`): `t_ox` 1.2 nm to 5.0 nm (Fig. 6 caption),
  `V` 1.9 V to 6.0 V (span of the Fig. 6 data, digitized), `T` 30 °C to 200 °C
  (Fig. 8). [read]
- Parameters: `n_ref`, `t_ox_ref` and the two thickness slopes cited; `λ_ref`,
  `V_ref`, `T_ref` and `E_a` `assumed`. One row each in
  `docs/data-provenance.md`.
- Fit with the trait: the drive is a **voltage**, not a local field
  (`DriveKind::Voltage`, section 4).

### 2.4 Hydrogen-release model

Source chosen (#28): J. Suñé and E. Y. Wu, "Hydrogen-release mechanisms in the
breakdown of thin SiO₂ films", Phys. Rev. Lett. 92, 087601 (2004),
doi:10.1103/PhysRevLett.92.087601. [read] (open copy, UAB repository record
114408). Implemented as `frenkel::kinetics::hydrogen_release`.

The first choice, D. J. DiMaria and J. H. Stathis, J. Appl. Phys. 89, 5015
(2001), doi:10.1063/1.1363680, could not be opened (publisher paywall, no open
copy found). It stays [unchecked], and nothing is taken from it. Suñé and Wu
was chosen instead because it states a usable law for the release of hydrogen
specifically, and it is open.

- Law (from the paper): the defect generation efficiency `ζ`, "the number of
  generated defects per injected carrier" (p. 087601-1, extracted from `Q_BD`
  through the percolation model, Eq. (1)), depends on the maximum electron
  energy at the anode `E_max` and **not on the current** (Fig. 2; Fig. 3 shows
  it almost independent of `T_ox` at fixed voltage). In the ballistic regime
  (`T_ox` < 3 nm, FET in accumulation) `E_max = qV_G`; `|V|` equals the electron energy only for that accumulation
  polarity, and the law reads `|V|` without checking the polarity. In the low-energy
  region `ζ ∝ E_max^38` (Fig. 2 caption, power-law fit). The per-cell rate is
  therefore `λ = λ_ref · (|J|/J_ref) · (|V|/V_ref)^38`, with the flux per cell
  absorbed in `λ_ref`. [read]
- Threshold, correcting this note's draft: the paper's "energy threshold of
  about 5–6 eV" (Fig. 2 inset, linear scale) is where `ζ` becomes large, the
  onset of direct electronic excitation of Si–H. Below it `ζ` is the steep
  power law, not zero. The law has **no zero-yield cut-off**. It is zero only
  at `J = 0` or `V = 0`. [read]
- Temperature dependence: none given. All data are at 140 °C. The paper says
  release and bulk reaction both depend on temperature, but it gives no form.
  The law has no `T` term, and its validity in temperature is the point
  413.15 K. [read]
- Regime (validity): `V` from 1.9 V (the lowest stressed voltage, p. 087601-3)
  to about 6.5 V (the last symbols of Fig. 2, read by eye). Up to 3.5 V (where
  the data leave the power-law line, read by eye) the yield is the power law;
  above it a short table read from Fig. 2 (log-linear, joined continuously;
  reading error ±0.1 eV and ±0.5 decade, `docs/data-provenance.md`). The
  law reports the branch used (`GenerationRate::yield_branch`). `J` from about 6·10¹ to 3·10⁶ A/m² (ballistic data of Fig. 1(a), read by
  eye). `T_ox` from 1.4 nm (Figs. 1(a), 2) to 3 nm (ballistic regime). [read]
- Fit with the trait: `DriveKind::VoltageAndCurrent`, not separable (it reads
  `J`).
- Distinct from 2.2 (Hermit question on #28): 2.2 is anode *hole* injection
  with a `exp(−G/E)` yield. Suñé and Wu attribute the release to hydrogen
  ("recent results raise serious doubts about the role of holes") with a
  power-law yield in energy. The law closest to it is 2.3: the same physical
  picture stated per unit time. The paper notes `T_BD ∼ V_G^−44` against
  `ζ ∼ E_max^38`; the difference is the voltage dependence of `J`, which this
  law takes as a drive rather than folding into the exponent. Under
  constant-voltage stress without conduction feedback the two laws give
  related accelerations; under constant current (M4) they differ. (This last
  sentence is this note's own reasoning, not the paper's.)

### 2.5 √E model (Cu-ion drift between conductors)

Sources:

- F. Chen, O. Bravo, K. Chanda, P. McLaughlin, T. Sullivan, J. Gill,
  J. Lloyd, R. Kontra and J. A. Aitken, "A comprehensive study of low-k
  SiCOH TDDB phenomena and its reliability lifetime model development,"
  IEEE Int. Reliability Physics Symp. Proc. 2006, p. 46,
  doi:10.1109/RELPHY.2006.251190. [read] (#372): all eight pages, from the
  fleet paper library. Equations were checked on page images, where the
  text layer loses the radicals.
- N. Suzumura, S. Yamamoto, D. Kodama, K. Makabe, J. Komori, E. Murakami,
  S. Maegawa and K. Kubota, "A new TDDB degradation model based on Cu ion
  drift in Cu interconnect dielectrics," IEEE Int. Reliability Physics
  Symp. Proc. 2006, p. 484, doi:10.1109/RELPHY.2006.251266. [read] (#372):
  all six pages.

Implemented as `frenkel::kinetics::sqrt_e`.

- Equation, as the papers write it. Chen et al. derive the lifetime from
  Schottky emission at the anode, `I_SE = A* T² exp[(β_S √E − φ_S)/(k_B T)]`
  with `β_S = (q³/4π ε₀ ε)^(1/2)` (Eq. (2)), a Cu-ion concentration
  proportional to the current (Eq. (3)), Fick's law (Eq. (4)) and a
  critical concentration reached by diffusion (Eq. (5)), to give
  `t_BD ∝ C_crit² l₀² / (I² D₀) · exp(E_D/k_B T)` (Eq. (6b)) and
  `t_BD ∝ (C/T⁴) exp[(E_D + 2φ_S − 2β_S √E)/(k_B T)]` (Eq. (6c)), p. 51.
  Suzumura et al. take the same field lowering with the prefactor of the
  ion flux: `τ_Sch ∝ exp[−(q/k_B T)(q/4π ε₀ k)^(1/2) √E]` (Eq. (3)) and
  `τ_PF ∝ E^(−1) exp[−(q/k_B T)(q/π ε₀ k)^(1/2) √E]` (Eq. (6)), p. 487.
  For a monovalent ion `2 β_S` is `(q/π ε₀ k)^(1/2) q`, so both papers
  state one exponential. [read]
- **Agreement with the implementation.** The law is
  `Ea(E) = Ea0 − g √E` and `TF = A (E/E_ref)^(−p) exp[Ea(E)/k_B T]`.
  `Ea0` is Chen's `E_D + 2φ_S`, `g` is Chen's `2β_S`, which the tree
  already has as the Poole–Frenkel coefficient of M4 at the dielectric
  constant, and `p` is `0` for the Schottky form or `1` for the
  Poole–Frenkel form (Suzumura et al., Fig. 9 and Eqs. (3)–(6)). The
  `C/T⁴` prefactor of Eq. (6c) is not modelled: the paper itself
  "neglect[s] the `1/T⁴` pre-exponential factor" (p. 51). [read]
- Values in Chen et al., for dense CVD SiCOH (k = 3.0) between Cu lines
  0.1 µm apart. The activation energy at zero field is "about 2.38 eV",
  a Cu diffusion energy of about 1.58 eV plus twice a Schottky barrier of
  about 0.8 eV (p. 51). Fig. 3 prints the fit `Ea = 2.38 − 0.26·V^0.5`
  eV against the square root of the stress voltage, so `g` is
  0.26 eV V^(−1/2) × √d = 8.22e-4 eV (cm/V)^(1/2) at d = 0.1 µm. The
  theoretical `β_S` is printed as 1.85e-4 eV (cm/V)^(1/2) (p. 48); the
  paper's own formula with k = 3.0 gives 2.19e-4. Fig. 4 gives the
  voltage acceleration factor, 3.81 V^(−0.5) at 295 °C falling to
  5.02 V^(−0.5) at 150 °C. [read]
- **The paper does not pin the absolute acceleration.** Its three routes
  to `g` disagree. The model coefficient at k = 3.0 gives
  `γ = 3.79 V^(−0.5)` at 150 °C; the Fig. 4 data have `γ·T` constant to
  within 7 % at 2082 K, that is 5.02 V^(−0.5); the Fig. 3 fit gives
  7.13 V^(−0.5). The paper does not reconcile them. The law takes `g`
  from the caller, and a calibration (M11) must choose. [read]
- Values in Suzumura et al. The Poole–Frenkel fit gives k = 4.9 for
  Structure A (FSG with a SiN cap, 0.20 µm space) and k = 3.0 for
  Structure B (SiOC with a SiC(N,O) cap, 0.14 µm space); a Schottky-type
  fit gives k = 1.48, which the paper finds too low for any material
  present. No zero-field energy is stated: the theoretical lines of
  Figs. 10 and 12 correspond to 1.60 eV (A) and 1.59 eV (B), read from
  the figure. With the fitted `k`, Eq. (6) follows the measured 63.2 %
  time to failure within 0.2 decade at 250 °C (Fig. 7(b), 0.63 to
  3.13 MV/cm) and within 0.3 decade at 125 °C (Fig. 11, 2.9 to
  5.05 MV/cm); the largest gap is at the second-lowest field of each
  figure. [read]
- Temperature dependence: Arrhenius in a field-dependent `Ea(E)`, with
  `γ ∝ 1/T` (p. 51). Field and temperature do not separate, so the law
  declares `TemperatureScaling::General`, like the E model. The paper's
  only absolute lifetimes (Table 2, 5.0 MV/cm) give 0.486 eV over 125 to
  175 °C against 0.5415 eV from the Fig. 3 fit. [read]
- Regime and validity. Chen et al.: Table 1, 2.25 to 5.5 MV/cm at 75 to
  295 °C, with a directly measured 150 °C range of 3.75 to 5.5 MV/cm; the
  lower fields were measured at 200 to 295 °C and moved to 150 °C with the
  field dependence of `Ea` (p. 47), which is itself the √E relation
  (this note's observation, not the paper's). The matrix ships as
  `sqrt_e::chen_2006::VALIDITY`. Suzumura
  et al.: 0.63 to 3.13 MV/cm at 250 °C (A) and 2.9 to 5.05 MV/cm at
  125 °C (B), as `suzumura_2006::STRUCTURE_A_VALIDITY` and
  `STRUCTURE_B_VALIDITY`; above about 5.6 MV/cm the activation energy
  leaves the line, which the paper attributes to a mechanism other than
  Cu-ion drift. The default validity is the form's own,
  `0 ≤ E ≤ (Ea0/g)²`. One provenance row per bound.
- Parameters: `λ_ref`, `E_ref`, `T_ref`, `Ea0` and `g`, all from the
  caller; the cited values ship in `sqrt_e::chen_2006` and
  `sqrt_e::suzumura_2006`. `λ_ref` is `assumed` until M11.
- Polarity: Cu ions drift from the positively biased line (Chen et al.,
  p. 49; Suzumura et al., p. 484). Neither paper reports a lifetime
  difference between bias signs, and the law reads the field magnitude.
- Not modelled: the leakage transients (Chen et al., Eq. (1), Figs. 11
  and 13) and the diffusion length they imply, the bipolar lifetime gain
  (Fig. 10), and the stage model of the leakage current (Suzumura et al.,
  Fig. 6).

### 2.6 Impact-damage model

Source: J. R. Lloyd, C. E. Murray, S. Ponoth, S. Cohen and E. Liniger,
"The effect of Cu diffusion on the TDDB behavior in a low-k interlevel
dielectrics," Microelectron. Reliab. 46, 1643 (2006),
doi:10.1016/j.microrel.2006.08.003. [read] (#372): all five pages, from
the fleet paper library; Eq. (2) on a page image, Fig. 3 from the
figure's vector data. Implemented as `frenkel::kinetics::impact_damage`.

- Equation, as the paper writes it. Defects accumulate at a rate `R`
  until they reach a critical number (p. 1645):
  `N_f − N_0 = ∫₀^{t_f} R dt` (Eq. (1)) with
  `R = A Φ exp(γ √Φ − a/Φ)` (Eq. (2)), where `Φ` is the field and `A`,
  `γ` and `a` ("the damage induced by the colliding electrons") are
  constants. At a constant field `t_f = (N_f − N_0)/R`. The paper states
  the field dependence in words: "the failure time depends on `e^−√E`,
  at higher voltages" (p. 1644) and "the second term in the equation
  dominates at low voltages" (p. 1645). [read]
- **Agreement with the implementation.** The law is the rate of Eq. (2)
  itself, `λ = λ_ref · R(E)/R(E_ref)`; `A` and `N_f − N₀` cancel. The
  lifetime follows as `E^(−1) exp(−γ √E + a/E)`. The two terms of the
  exponent are equal at `(a/γ)^(2/3)`, above which the `√E` term
  dominates and below which the `1/E` term does. [read]
- Values. The paper states none for `A`, `γ` or `a`. Its Fig. 3 is a
  simulation: the impact-damage, √E and E models fitted to "simulated
  data taken between 2 and 5 MV/cm" and extrapolated to lower fields,
  in arbitrary units of median time to failure. The nine markers of its
  impact-damage curve follow Eq. (1) with Eq. (2) within 0.04 decade
  over 31 decades, with `γ = 1.3865e-3 (m/V)^(1/2)` and
  `a = 2.947e9 V/m`; for those constants the crossover is 1.65 MV/cm.
  These figure-read constants are test check values, not library
  constants: they belong to an illustration. [read]
- **The low-field divergence.** In Fig. 3 the impact-damage and √E curves
  lie within 0.7 decade of each other from 2 to 5 MV/cm and 16 decades
  apart at 0.5 MV/cm; the paper: the models "differ by orders of
  magnitude at use conditions below 1 MV/cm" (p. 1645). A test runs the
  two laws of this note on those constants and checks both statements.
  This is a comparison of forms on the paper's illustration, not against
  data. [read]
- Temperature dependence: none. Eq. (2) reads no temperature, so the law
  declares `Arrhenius { 0 }`.
- **Not modelled: the Cu-diffusion extension.** The paper's own result is
  that Cu matters: with Cu the median time to failure at 36 V is 47 min
  at 105 nm spacing and 299 h at 122 nm, against no failure in 1850 h
  without Cu; without Cu, 1.8 h at 60 V. It then lets Cu drift reduce an
  effective spacing, which raises the field in the undrifted part
  (Eqs. (3)–(8b), Figs. 4–6): the `√E` behaviour at high field turns into
  a flatter lifetime at low field, and the paper calls the location of
  the break "challenging" to obtain. That extension reads the stress
  history, which
  is not part of a `Drive` (section 4), and the paper gives no constants
  for it. [read]
- Experiment: comb structures in SiCOH with and without Cu, at 150 °C
  and 4.0 to 6.6 MV/cm. Failures were seen at one stress per sample type,
  so the paper reports no field-acceleration slope. [read]
- Regime (the law's `TDDB_FIELD_RANGE`): 2 to 5 MV/cm, the range of the
  Fig. 3 data. The default validity is the form's own, `E > 0`.
- Parameters: `λ_ref`, `E_ref`, `γ` and `a`, all `assumed` until a
  dataset fixes them (M11).

## 3. From an acceleration law to a per-cell rate

The acceleration papers give how a population's characteristic time scales
with `E_ox`, `V`, `T`. The percolation model needs the rate at which **one vacant
cell** becomes a defect. The link, used by every law:

```text
λ(drive, T) = λ_ref · AF(drive, T),   AF = TF(ref) / TF(drive, T)
```

- `AF`, the acceleration factor, is what each paper supplies, and is what the
  M2 done-when ("reproduces its paper's published acceleration behaviour")
  tests.
- `λ_ref`, the absolute scale at a reference condition, is **not** supplied by
  the acceleration papers. It is a calibration constant, marked `assumed` until
  M6 fits it to a measured, cited dataset. Results of M2 are therefore
  correct in their *ratios* between conditions, and uncalibrated in absolute
  time. Outputs must say so.
- Mean-field link to the percolation core: if breakdown needs a critical number
  `N_BD` of defects among `K` cells, `t_BD ≈ N_BD / (K λ)`, so `t_BD` scales as
  `1/λ`, and `AF` carries over to `t_BD` unchanged. The distribution of `t_BD`
  around that scaling comes from the lattice (M1), not from the rate law.

## 4. Trait proposal (signature sketch, not code)

```rust
/// What a rate law is allowed to read. Filled per cell by the caller.
pub struct Drive {
    pub field: Option<FieldPerCell>,     // V/m, local field of the cell (M3; uniform in M2)
    pub voltage: Option<Volt>,           // across the stack
    pub current_density: Option<AmpPerM2>, // through the stack (M4; static J(V) before)
    pub temperature: Kelvin,
}

/// Which entries of `Drive` a law needs; the caller checks this once.
pub enum DriveKind { Field, Voltage, FieldAndCurrent, VoltageAndCurrent }

pub trait GenerationRate: Send + Sync {
    /// Short name, used in reports and provenance rows.
    fn name(&self) -> &'static str;
    fn drive_kind(&self) -> DriveKind;
    /// Rate at which one vacant cell becomes a defect, in 1/s.
    fn rate(&self, drive: &Drive) -> PerSecond;
    /// True if `rate(drive(t)) = shape(cell) · g(t)`: one factor depends on
    /// the cell, the other on time only. Enables the exact time change in 5.2.
    fn is_separable(&self) -> bool;
    /// Parameters with value, unit, source, uncertainty and `assumed` flag (#4).
    fn parameters(&self) -> &[ParameterRef];
    /// Validity limits copied from the source paper; the integrator reports
    /// any step outside them (section 7).
    fn validity(&self) -> Validity;
}
```

Contract:

- **Input:** a `Drive` (local field, voltage, current density, temperature).
  Stress history is not an argument: the integrator hands the law the drive at
  time `t`. Laws that depend on history through injected charge get it as
  `current_density` and the integrator accumulates it (section 5.3).
- **Output:** a rate per vacant cell in s⁻¹. Absolute scale `λ_ref` is a
  parameter with `assumed = true` until calibrated (section 3).
- **How M3's per-cell field arrives:** the caller fills `Drive.field` for each
  cell from the field map. In M2 the field is uniform (`V/t_ox`, no
  correction), so the call is the same and nothing changes when M3 lands.
- **Why each model fits:** E model (field, with `T` in both terms; yes),
  1/E (field; yes, and `current_density` optional), power law (needs
  `voltage` rather than `field`; yes through `DriveKind`), hydrogen release
  (needs `current_density`; yes through `DriveKind`, which is the one place the
  field-only interface would have failed).
- **Where it does not fit:** a law whose rate depends on *which* neighbours are
  already defective (clustering) cannot be written as a function of `Drive`.
  None of the four is like this. If M3's trapped-charge loop is added, the
  coupling goes through the field, not through the trait.

As built (#22, `crates/frenkel/src/kinetics.rs`). Checked against sections
2, 5 and 6: the four laws map onto `DriveKind` as E model → `Field`, 1/E →
`Field` or `FieldAndCurrent`, power law → `Voltage`, hydrogen release →
`VoltageAndCurrent` (current-driven, yield set by the voltage, section 2.4).
Differences from the sketch:

- **Units.** `FieldPerCell`, `Volt`, `AmpPerM2`, `Kelvin` and `PerSecond` are
  SI `f64` with the unit in the doc comment, as #4 decided for `Parameter`
  (`docs/architecture.md`, "Parameters: SI `f64` with provenance"). No unit
  types are defined.
- **`parameters`** returns `&[NamedParameter]`, a `Parameter` paired with the
  symbol it has in the paper, since `Parameter` carries no name and a report or
  provenance row needs one.
- **`Validity`** holds inclusive `Bounds` on field, voltage, current density,
  temperature and oxide thickness. Thickness is not a drive entry, but every
  law in section 2 has a thickness range, so it is checked separately
  (`Validity::check_thickness`). `Validity::check(&Drive)` lists every set
  entry outside its bounds; unset entries are not checked.
- **The caller's check** is `DriveKind::check(&Drive)`, which names the first
  missing entry. `rate` may assume it passed.
- **`is_separable`** is true if the rate depends on time only through drive
  entries that a stress profile fixes in advance (field, voltage,
  temperature). In other words, the law does not read `current_density`,
  which defects change once conduction feedback exists (M4, section 6). For a
  drive that is uniform over the cells (M2), such a law's rate is `g(t)` with
  `shape = 1`, so the integrator may use the exact time change `Γ(t)`
  (section 5.2). The flag claims nothing about per-cell fields (M3).
  Separability there also needs `rate(c·E) = h(c)·rate(E)`; M3 extends the
  trait with that as its own statement and does not reinterpret this flag.

**Per-cell temperature (#66).** A static temperature per cell (from the M5
heat field, `thermal::field`) needs no new input: `Drive::temperature` is
already the cell's temperature. The caller builds one `Drive` per cell
(`kinetics::cell_rates`, `thermal::coupling::LatticeOnGrid::rates`) and the
law's own temperature dependence gives the activation. Whether the shared
clock of section 5.2 survives is a separate statement, the sibling of M3's
`FieldScaling`: the provided method `temperature_scaling()` returns
`TemperatureScaling::General` (no claim, the default) or
`TemperatureScaling::Arrhenius { activation_energy }`, meaning
`rate(d, T) / rate(d, T') = exp[(E_a/k_B)(1/T' − 1/T)]` for every drive `d`.
The weight of cell `i` against the clock at `T_ref` is then
`h_i = exp[(E_a/k_B)(1/T_ref − 1/T_i)]`, computed from the declared `E_a`
(never from a rate ratio, which is `0/0` for hydrogen release at `J = 0`),
and exactly `1` for `T_i = T_ref` or `E_a = 0`. A test helper checks every
declaration against the law over a grid of drives and temperatures to 1e-12
and fails for a false one. `is_separable` is unchanged.

| Law | Uniform `T` (M2) | Non-uniform static `T` | Declared |
|---|---|---|---|
| 1/E | separable | shared clock, `h_i = 1` (no `T` term) | `Arrhenius { 0 }` |
| Hydrogen release | not separable (reads `J`) | shared clock on the next-reaction path, `h_i = 1`; every cell away from 413.15 K is reported out of range | `Arrhenius { 0 }` |
| Power law | separable | shared clock, `h_i = exp[(E_a/k_B)(1/T_ref − 1/T_i)]` (constant `n`, one `E_a`) | `Arrhenius { E_a }` |
| Thermochemical E | separable | **no** shared clock: `ΔH(E) = ΔH₀ − p_eff E`, so `rate_i/rate_j` changes with `E(t)` | `General` |

A law whose `E_a` depends on the field or the current keeps `General`, the
safe side. How the integrator uses the declaration is section 5.4.

## 5. Time integration

### 5.1 Decision

**Kinetic Monte Carlo of the Gillespie family (Gillespie 1976), in the
next-reaction form (Gibson and Bruck 2000) with one counter-addressed
unit-exponential variate per cell.** Poisson time-stepping is rejected.

### 5.2 Comparison

Sizing, an **estimate**, with assumed round numbers: `A = 1 µm²`,
`a₀ = 0.4 nm`, `t_ox = 3 nm` gives `K = (A/a₀²)(t_ox/a₀) ≈ 6.3·10⁶ × 7.5 ≈
4.7·10⁷` cells. Take a critical occupied fraction of `10⁻²` (assumed; M1
supplies the real `N_BD/K`): about `5·10⁵` events before breakdown.

| | KMC / next-reaction | Poisson time-stepping |
|---|---|---|
| Cost per sample | one event per defect: `~5·10⁵ · log₂K (≈26) ≈ 10⁷` operations | each step touches all vacant cells: `~S · 4.7·10⁷`; `S = 100` steps already gives `~5·10⁹` |
| Time-varying rate (ramp, constant current) | exact when rates are separable (below); otherwise exact with rate updates for the affected cells | error from holding rates fixed over a step, and several events per cell per step possible; needs small steps where the rate rises fastest, which is exactly near breakdown |
| Determinism at 1, 2, 8 threads | each cell's variate is recomputable from `(seed, sample, cell)`; ordering by `(time, cell index)` is total | needs a draw per cell per step, so the stream position depends on the step count; fixable, but adds a rule to be kept |
| Fit to the percolation core | events arrive in time order, so union-find (M1) is updated incrementally and `t_BD` is the time of the event that first connects the electrodes | needs a within-step ordering rule to say which event connected the electrodes |

**Separable rates give an exact time change.** If `rate = shape(cell) · g(t)`,
with `g` from the stress profile, define `Γ(t) = ∫₀ᵗ g(t′) dt′`. Cell `i`
becomes a defect at the time `τ_i` solving `shape_i · Γ(τ_i) = E_i`, with
`E_i` a unit-exponential variate. Sorting by `τ_i` gives the whole event
sequence with no stepping and no approximation, for any stress profile.
Where rates are not separable (defects change the current, or trapped charge
changes the field, M3/M4), the same variates drive a next-reaction loop that
recomputes only the cells whose drive changed.

Memory: storing `K` variates is `~0.4 GB` at the size above (estimate). Because
the variates are recomputable from `(seed, sample, cell)`, an implementation
may keep only cells below a cut-off in `E_i` and extend the cut-off if the
sample has not broken down. This does not change results. It is a detail of the
integration issue.

### 5.3 Determinism

- Parallelism is across **samples**, exactly as `run_particles` does across
  particles: chunk size independent of thread count, merge in chunk order.
- Inside a sample, variates are addressed by `(seed, sample, cell)` and the
  sample is processed in one thread (or in parts whose result is reassembled in
  cell order). Ties break by cell index.
- Accumulated quantities that depend on order (injected charge `Q`) are
  integrated in event order inside one sample, which is fixed.
- The test: the same seed gives bit-identical `t_BD`/`Q_BD` on 1, 2 and 8
  threads, as lindhard's determinism test does.

### 5.4 Per-cell temperature (#66)

`Problem::with_temperatures(&[T_i])` gives each lattice cell a static
temperature. Cell `i` reads the stress's drive with its temperature replaced
by `T_i`. Four cases, chosen once per problem and never silently:

1. **Uniform `T`, or an `Arrhenius` law.** The rate of cell `i` is
   `h_i g(t)`, with `g` the rate at `T_ref` (the field's value if uniform,
   else the stress's temperature at `t = 0`) and the static weight `h_i` of
   section 4. Cell `i` fires when the shared hazard reaches the key
   `κ_i = E_i / h_i`; events are ordered by `(κ_i, i)` and
   `t_BD = Γ⁻¹(κ_(k))`, still one root solve per sample. The next-reaction
   path keeps one clock `H` and O(1) rescaling, because the weights do not
   change at events, so a state-dependent stress is allowed. With `h ≡ 1`
   the code path is that of section 5.2 and the results are bit-identical
   (tested, including a field at the stress temperature).
2. **`General` law, non-uniform `T`, piecewise-constant stress that is not
   state-dependent.** The cells are independent, so each keeps its own
   unconsumed hazard `E_i − H_i`. On each segment every vacant cell's rate
   `r_i` is evaluated once, its firing time `t + (E_i − H_i)/r_i` is ordered
   by `(time, cell)`, and at the breakpoint `H_i += r_i Δt` for every
   vacant cell (Gibson and Bruck's rescaling applied to all cells). Cost:
   `K` rate evaluations per segment and three `K`-long arrays per sample,
   about 1.1 GB at the `K ≈ 4.7·10⁷` of section 5.2 (estimate); segments are
   few.
3. **`General` law, non-uniform `T`, and a ramp (a stress that is not
   piecewise constant and not state-dependent): per-cell time change
   (#173, `Path::PerCellTimeChange`).** The cells are independent, so cell
   `i` is an inhomogeneous Poisson process with rate
   `r_i(t) = rate(drive(t) at T_i)` and fires at `τ_i = Γ_i⁻¹(E_i)`,
   `Γ_i(t) = ∫₀ᵗ r_i`: the random time change of section 5.2, one cell at a
   time (Gibson and Bruck 2000, as stated in 5.1 and 5.2; the paper itself
   is still **[unchecked]**, and nothing is taken from it beyond that
   construction). `Γ_i` is the separable path's composite Gauss–Legendre
   integral and the root is found by its bracket search and bisection.
   Events are the order of `(τ_i, i)`. Tested against a closed-form
   per-cell reference (the E model's `rate ∝ exp(β E)` with `β = p_eff/k_B T`
   integrates in closed form on a linear field ramp) to 1e-12 relative on
   event times, `t_BD` and `Q_BD` (measured: 1e-13), including a kinked
   ramp, a falling field after the kink and censoring at an end time.

   **The early-exit bound (the sizing question).** `K` root solves per
   sample is too much at `K ≈ 4.7·10⁷`, so the cells are solved lazily in
   increasing `E_i`, and the earliest solved time is accepted once no
   unsolved cell can fire before it. That needs a bound
   `Γ_i(t) ≤ Γ̂(t)` for the unsolved cells, and a `General` law declares
   nothing that gives one by default. The law therefore declares the
   assumption itself: the provided `GenerationRate::monotone_in_temperature`
   (default `false`, no claim; #183), which only the thermochemical E model
   overrides, and the bound is used only for a law that declares it. The
   assumption declared: **at every drive of the
   stress, the rate is monotone in `T` between the lowest and the highest
   cell temperature** (with bins, below, what is needed is that every
   cell's rate lies between the rates at its own bin's endpoints, which
   monotonicity gives). For the thermochemical E model it holds at every
   drive, not only at sampled ones: for a fixed field,
   `rate = λ_ref exp(C − ΔH(E)/(k_B T))` with `C` independent of `T`
   (section 2.1), which is monotone in `T` for every `T > 0`, rising for
   `ΔH(E) > 0` and falling for `ΔH(E) < 0`. A sign flip of `ΔH(E)` part-way
   through a ramp is harmless, because the envelope is taken separately at
   each quadrature node. Then
   `ĝ(t) = max(rate at T_min, rate at T_max)` bounds every `r_i(t)`, and
   because the Gauss–Legendre weights are positive, `Γ̂` on the same nodes
   bounds every `Γ_i`. A cell with `E_i > Γ̂(τ)` cannot fire by `τ`.
   With one bound for the whole lattice the result is exact but the
   saving is small for a hot spot: `Γ̂` follows the hottest cell, so
   every cell whose variate lies below the hottest cell's hazard is
   solved. The cells are therefore split into `BOUND_BINS = 16` bins of
   equal width in `T`, each with its own envelope; a candidate time is
   final when every bin's next unsolved cell is above its bin's bound.
   Two numerical margins (envelope rate `× (1 + 10⁻¹²)`, candidate time
   `× (1 + 4·TIME_REL_TOL)`) cover rounding and the root-solve tolerance,
   so when the assumption holds the bound changes the cost and never the
   result: the events, `t_BD` and `Q_BD` are bit-identical to a sweep of
   every cell, for 1, 4 and 16 bins (tested). A NaN envelope never closes a
   bin. At `Problem` setup the assumption is checked in the form the 16
   bins use: on the drives at `t = 0`, at each breakpoint (both limits)
   and at a finite end time, every cell's rate must lie between the rates
   at its own bin's lowest and highest temperature. A check against only
   the global `T_min` and `T_max` is not enough with more than one bin: a
   law whose rate stays between those two but peaks at a temperature
   inside a bin passes it, and the bin's envelope then misses that cell
   (found in review of #181; tested with such a law on an 8 × 8 × 4
   lattice). If the check fails the bound is not used and every cell is
   solved (`Problem::early_exit` is `false`). This is tested with that law
   and with a smooth law peaked on a cell temperature inside a bin. The
   same smooth law peaked at 420 K keeps the bound, because no cell lies
   above both of its bin's endpoints. All three match the closed form.

   **The declaration carries the argument; the setup check is a guard.**
   The setup check is a necessary condition at the sampled drives and says
   nothing about the drives in between. It is therefore not what makes the
   bound sound. For the E model the argument above covers every drive, and
   the model declares it. A `General` law that makes no declaration (the
   trait default) never uses the bound, so a third-party law cannot get a
   silently wrong `t_BD` by passing the spot check by accident. A law that
   declares the property falsely is caught by the spot check where the
   envelope fails at a sampled drive (the same role the check plays for a
   false `Arrhenius` claim); a false declaration that also passes it is the
   declaring author's error. Tested: an undeclared law, and laws that
   declare falsely and fail the check, do not use the bound (#183).

   Measured cost (release build, one thread, the thermochemical test law
   of `tests/integrator_thermal.rs` under a field ramp
   `E = 6·10⁸ V/m (1 + t / 10 ms)`, hot spot `T = 380 K + s/(1 + r²)` with
   `s` = 10, 30 and 90 K, 8 samples each; the ignored test
   `integrator::tests::per_cell_time_change_cost`):

   | `K` | spread | fired / `K` | solved / `K`, 1 bin | solved / `K`, 16 bins |
   |---|---|---|---|---|
   | 256 | 10 K | 0.210 | 0.338 | 0.220 |
   | 256 | 90 K | 0.099 | 0.948 | 0.103 |
   | 1 536 | 30 K | 0.217 | 0.764 | 0.230 |
   | 1 536 | 90 K | 0.117 | 1.000 | 0.139 |
   | 8 192 | 10 K | 0.236 | 0.406 | 0.242 |
   | 8 192 | 30 K | 0.215 | 0.806 | 0.233 |
   | 8 192 | 90 K | 0.122 | 1.000 | 0.159 |

   With 16 bins the cells solved are 1.03 to 1.3 times the cells that
   fire; with one bin a 90 K hot spot solves every cell. One root solve
   measured 80 to 130 µs (each evaluation of `Γ_i` integrates from `0`,
   about 60 evaluations per solve). **Estimate** at the size of section
   5.2 (`K ≈ 4.7·10⁷`, critical fraction `10⁻²` assumed, so about
   `4.7·10⁵` events): about `6·10⁵` root solves, roughly 60 s per sample on
   one thread, against about `4.7·10⁷ × 10⁻⁴ s ≈ 1.3 h` for every cell.
   Memory is one `(E_i, i)` pair per cell, 16 bytes, about 0.75 GB at that
   `K` (estimate), plus the solved cells. The cost per solve, not the
   number of solves, is now the lever (an incremental `Γ_i` or a Newton
   step with `Γ_i′ = r_i`); neither is done here.
4. **`General` law, non-uniform `T`, and a state-dependent stress
   (piecewise constant): per-cell hazards with a refresh at events (#180,
   `Path::PerCellHazards`).** Every event changes the drive and so every
   vacant cell's rate: the cells are independent, so cell `i` keeps its
   own unconsumed hazard `E_i − H_i`, and at an event that moves the drive
   every vacant cell is advanced to the event at its own current rate
   (`H_i += r_i Δt`) and then takes the new drive's rate `r_i` (Gibson and
   Bruck 2000, the rescaling of 5.2 applied to each cell; the paper is
   still **[unchecked]**, nothing is taken beyond that rescaling). The
   firing times `t + (E_i − H_i)/r_i` are then re-ordered by
   `(time, cell)`. It shares the loop of case 2: a segment now ends at a
   breakpoint or at such a refresh, not only at a breakpoint.

   *Exact by default.* `Problem::with_refresh_tolerance(δ)`, `δ = 0`: refresh
   at every event whose drive differs from the last refresh's. Tested
   against the per-event brute force of `tests/integrator_thermal.rs`
   (the `FieldFeedback` stress, field `6·10⁸ (1 + 0.133 n/K)` V/m on the
   thermochemical test law, 4 × 4 × 3 lattice, hot spot) to 1e-12 relative
   on the event list, `t_BD` and `Q_BD`, 25 samples.

   *Lagged, an approximation.* With `δ > 0` the refresh waits until some
   drive entry (field, voltage, current density, temperature) has moved by
   more than `δ` times its value at the last refresh. Between refreshes the
   cells keep the last refresh's rates, so the firing times in that stretch
   are those of a stress frozen at the last refresh: the approximation is
   a lag of the drive seen by the rate law, and nothing is proved about its
   size beyond "zero at `δ = 0`". `Q_BD` still integrates the true current,
   read at every event. Measured (release build, the same test law and
   stress, hot spot `380 K + 90/(1 + r²)` K, mean relative `t_BD` error
   against `δ = 0` over 8 samples, ignored test
   `lagged_refresh_cost_and_error`):

   | `K` | events / sample | `δ = 0` | `δ = 0.01` | `δ = 0.02` | `δ = 0.04` | `δ = 0.08` |
   |---|---|---|---|---|---|---|
   | 48 | 8 | 0 | 5.5·10⁻³ | 1.3·10⁻² | 2.1·10⁻² | 2.1·10⁻² |
   | 256 | 19 | 0 | 7.8·10⁻³ | 8.9·10⁻³ | 8.9·10⁻³ | 8.9·10⁻³ |
   | 864 | 110 | 0 | 6.9·10⁻³ | 1.2·10⁻² | 1.4·10⁻² | 1.4·10⁻² |

   The error shrinks as `δ → 0` (tested for `δ = 0.08, 0.04, 0.02` on the
   4 × 4 × 3 lattice), but it is not smooth: it levels off once `δ`
   exceeds the whole range the drive travels before breakdown, because
   then no refresh is made after the start. The tolerance suits a drive
   that moves slowly per event.

   *Cost.* **Measured:** one refresh evaluates the rate of every vacant
   cell and builds a heap of the cells that fire before the next
   breakpoint, `O(K)`. At `δ = 0` that is once per event: 1.8 ms per
   sample at `K = 864` and 110 events, about 16 µs per event, 19 ns per
   cell per event (a rate evaluation is the E model's one `exp`). With
   `δ = 0.01` the same sample takes 0.20 ms, 9 times less, because
   most events do not refresh; at `K = 256` the saving is 2.8 times. The
   **estimate** at the size of 5.2 (`K ≈ 4.7·10⁷`, about `4.7·10⁵` events,
   assumed critical fraction `10⁻²`): `δ = 0` costs `K` rate evaluations per
   event, about `2·10¹³` in all, which is not a run; this case is meant for
   moderate `K` or a `δ` that cuts the refreshes to a few hundred.
   Memory is the `E_i − H_i` and rate arrays and a heap of `(time, cell)`
   pairs, three `K`-long arrays at most, as in case 2.

Validity is checked with the lowest and the highest `T_i` in place of the
drive's temperature, at the same points as before, and each quantity is
reported once per sample. A weight that overflows or underflows `f64` is
the typed error `WeightOutOfRange`, never `inf` or `0`. Determinism: the
heat solve is sequential, the field is validated once per problem and the
weights are recomputed per sample by the same formula (so `Problem` stays a
`Copy` type that borrows the array; one `exp` per cell costs less than the
sort of the keys), and ties break by `(key, cell)`; the chain is bit-identical on 1, 2 and 8
threads (`tests/integrator_thermal_determinism.rs`).

Per-cell fields enter the same weight slot (section 5.5). Joule-power
feedback, which makes `T_i` depend on the defects and so changes every
weight at every event, is out of scope here (`docs/design/m5-thermal.md`,
"Coupling to the rate laws").

### 5.5 Per-cell field (#174)

`Problem::with_fields(&[Option<E_i>])` takes the `as_slice()` of a field map
(`fieldmap::CellFields` or `MultiElectrodeMap`), `None` for a conductor
cell. A map of a linear electrostatic problem scales with the applied
voltage, so it is read as the field at the stress's field at `t = 0`,
`E_ref`, and cell `i` reads the stress's drive with its field `E(t)`
replaced by `E(t) · E_i / E_ref`: only the voltage scale varies in time, not
the shape (M3, `docs/design/m3-fields.md`, "Decision").

**Limit.** The rescaling is exact only when every cell field is
proportional to the stress's one applied voltage: every driven potential of
the map's problem follows the stress and every floating conductor is
uncharged. The two-electrode `CellFields` always satisfies this. A
`MultiElectrodeMap` (#57) does not in two cases:

- a floating conductor with net charge `Q_F != 0`: by superposition the
  field is affine in `V`, `E_i = a_i V + b_i Q_F`, not linear;
- several driven electrodes whose potentials do not all follow the stress,
  for example a fixed gate bias beside a ramped drain.

Such a map is valid only while the stress stays at `E_ref`. For any other
`E(t)` (a step, a ramp, a state-dependent stress) every cell field is wrong,
and `with_fields`, which receives only the slice, cannot refuse it. The
written caveat is the guard, with one cheap check:
`MultiElectrodeMap::scales_linearly()` reports `true` when no floating
conductor is charged and at most one driven conductor is at a non-zero
potential, and callers check it before passing the map. It is conservative:
several driven potentials that are all meant to follow the stress are
reported `false`. Re-solving the map at each time step is M4's.

The cases follow section 5.4:

1. **Uniform dielectric field `E_u`.** Every dielectric cell shares the
   clock, which reads the field `E(t) · E_u / E_ref`. For `E_u = E_ref` the
   factor is exactly `1` and, without conductors, the result is
   bit-identical to the run without a map (tested). Any law.
2. **Non-uniform field, a separable law declaring
   `FieldScaling::PowerLaw { n }`.** `rate(c·E) = c^n rate(E)`, so cell `i`
   has rate `h_E,i g(t)` with `h_E,i = (E_i / E_ref)^n`. With a temperature
   field the weight is `h_i = h_E,i · h_T,i`, both factors computed by one
   function inside each key (no stored array; issue #177's pattern), and
   the key is `E_i / h_i` as in 5.4. Every dielectric weight must be a
   positive finite `f64` (`FieldWeightOutOfRange` otherwise), checked
   whichever of the two maps is set last.
3. **Conductor cells** have `h_E,i = 0`: key `+∞`, never fire, never
   counted as defects. A detector path through a conductor is therefore
   never a breakdown at finite time; joining floating conductors to the
   percolation is M4's.
4. **Non-uniform field, a `General` law** (the thermochemical E and 1/E
   models, whose ratio `rate(cE)/rate(E)` depends on `E`, and every
   voltage-driven law). `Path::PerCellHazards` of 5.4 case 2, with each
   cell reading its own field and temperature, under a piecewise-constant
   stress that is not state-dependent; refused with
   `IntegratorError::NonUniformField` otherwise (5.4 case 3). Only the field
   is scaled per cell, so under a voltage-driven law every dielectric cell
   sees the same voltage, and the map only removes the conductor cells.
5. **`Path::PerCellTimeChange`** (#173: a `General` temperature law under a
   non-uniform temperature and a ramp). That path reads only `T_i`; its
   exactness and its early-exit bound (5.4) are argued and spot-checked for
   the stress's own field. Rather than carry per-cell fields and conductors
   through the bound's bins and envelope, a map is accepted there only when
   it changes nothing: no conductor cell and every cell at exactly `E_ref`
   (then the run is bit-identical to the run without a map, tested). Any
   other map (a conductor cell, a non-uniform field, a uniform field off
   `E_ref`) is refused with `IntegratorError::FieldOnPerCellTimeChange`,
   whichever of `with_fields` and `with_temperatures` is called last, so it
   is never silently dropped. Reading `cell_drive` on that path, with
   conductors at weight 0 and the bins keyed on the field as well as `T`, is
   a possible follow-up.

Validity is checked with the drive's field scaled by the lowest and highest
`E_i / E_ref`, at the same points as before. One helper,
`kinetics::rates_from_drives`, turns per-cell drives into per-cell rates
for `kinetics::cell_rates` and both field maps' `rates`.

## 6. Stress modes

Constant voltage and ramp (M2) and constant current (M4) enter as a stress
profile that provides `Drive` at time `t` and, for separable laws, `Γ(t)`.

- **Constant voltage (CV).** `V` held fixed; `T` fixed. Without conduction
  feedback (M2) the field is `V/t_ox`, constant, `Γ(t) = g·t`. With M4, defects
  raise the current at fixed `V`; the field is unchanged, `J` rises, so
  current-driven laws (2.2 with `J`, 2.4) become non-separable and use the
  next-reaction loop. `Q_BD = ∫ J dt` is accumulated in event order.
- **Constant current (CC): deferred to M4, not built in M2.** `J` held fixed;
  `T` fixed. The voltage is the unknown: it follows from the stack's `J(V)`
  relation, and when defects change the conduction the voltage must fall to
  hold `J` fixed, so field-driven rates fall during the test. This is why the
  loop must update rates, and the reason CC is not the same experiment as CV.
  For current-driven laws the rate is constant and `Q_BD = J · t_BD` exactly.

  *Decision (#39).* M2 does not build a static Fowler–Nordheim inversion as a
  stopgap. M4 already designs both halves: the FN closed form (M4 note section
  2.1, issue #14) and the current-driven solve, "find `V` with `I(V) =
  I_target` by bracketed root finding on a monotone `I(V)`" (M4 note section 4,
  issue #18). A second `J(V)` inversion in M2 would be deleted when M4 lands,
  so CC is added once, on top of those, in a follow-on issue (M4 milestone).
  M2 ships CV and ramp. Neither needs `J(V)`, and the M2 done-when (each rate
  law's published acceleration behaviour) is covered by them. Current-driven
  laws (2.2 with `J`, 2.4) are first exercised under CC in M4.
- **Ramp.** `V(t) = V₀ + R t` (voltage ramp; a current ramp is the same with
  `J`). `Γ(t)` is closed-form for the power law and the E model and numerical
  (fixed quadrature order, so deterministic) for 1/E. The result is the
  breakdown voltage distribution (`V_BD = V(t_BD)`) alongside `t_BD`. The
  quadrature is the fixed-order Gauss–Legendre rule of the shared numerics
  (#49); #30 does not write its own. This is the one rule M4 uses for its WKB
  integrals (`m4-conduction.md` section 8).

Held fixed throughout: temperature, ramp rate or current/voltage setpoint. The
quantity allowed to move when defects change conduction is stated per mode
above. Compliance current (the limit that matters after breakdown) belongs to
M4's circuit (the clamp solve) and M5 (its effect on the final spot
resistance); see `docs/design/m4-conduction.md` section 4.

As built (#30, `crates/frenkel/src/stress.rs`). `ConstantVoltage` and
`VoltageRamp` implement the integrator's `Stress` with a uniform field
`V/t_ox` and an optional static current density, set at every `t` or at
none. The ramp `Γ(t)` closed forms are [textbook] integrals of each law's
own rate along `V(t)`: power law `[V g(V) − V₀ g(V₀)] / (R (n + 1))`, E model
`g(0) expm1(c t) / c` with `c = γ(T) R / t_ox`; each is evaluated in its
expm1 form while the exponent is at most 1. The 1/E ramp uses the
integrator's quadrature. `R = 0` gives the constant-voltage `Γ` bit for bit.
This section quotes no paper equation, so no citation mark changes. A
current-driven law under a rising ramp is refused (the next-reaction path
needs a piecewise-constant drive); it is first exercised under constant
current in M4.

**Bias schedules (#61, `crates/frenkel/src/stress/schedule.rs`).** A
`Schedule` is an ordered, non-empty list of segments. Each segment has a
duration (positive; finite, except that the last may be `+∞`), one entry per
conductor, `Driven { start, end }`, `Ramping { start, rate }` or `Floating`,
and an optional current compliance. Decisions:

- *Segments are linear in time, not constant.* A ramp is then one segment,
  and CV and ramp are one-segment schedules. A `ScheduledStress` evaluates
  each segment with the #30 `VoltageRamp` in the segment's own time, so there
  is one drive code path and one set of closed forms. `Γ` accumulates across
  boundaries, `Γ(t) = Γ_k + γ_k(t − t_k)` [textbook], with the offsets summed
  once at construction. A one-segment schedule reproduces #30's `t_BD` bit
  for bit. When the segment is open-ended this holds unconditionally (next
  item). The finite-segment proviso applies only to a finite end: the
  segment must end after `2 t_BD` and after `37 / g(0)` (the root solve's
  first bracket, which a finite end clamps), and a `Driven` ramp's rate must
  round-trip exactly.
- *The last segment may be open-ended (#145).* Duration `+∞` on the last
  segment only makes `end_time()` `+∞`, as for #30's `ConstantVoltage` and
  `VoltageRamp`, so the integrator's root solve brackets the same problem
  with no integrator change. An open-ended segment has no end potential: a
  conductor in it is held, `Ramping { start, rate }` or floating, and
  `Driven { start, end }` with `start != end` is refused. M2 refuses an
  open-ended segment whose bias falls towards `0 V`, since it would cross
  zero. Rejected: a separate `until_breakdown` constructor (a second way to
  write the same segment), and changing the root solve to ignore a finite
  end (it would change #30's results).
- *Compliance is carried, not enforced.* It is validated and stored; it is
  read only once M4's stack current and M5's compliance circuit exist.
- *M2 runs the two-conductor uniform-field stack only.* `V = φ₀ − φ₁` and
  `E = V / t_ox`. A floating entry, a conductor count other than two, or a
  segment whose bias changes sign inside it is refused with a typed
  `ScheduleError`. The floating and N-conductor field solve is #57.
- *State across a boundary.* Variates and the consumed hazard run on, so
  the defect set and the order of defects are unchanged at a boundary.
  Temperature is held at its setpoint (M5 evolves it: #21, #60).
- *Polarity is `assumed` symmetric.* The drive carries `|V|` and `|E|`, so
  a bipolar train ages the oxide as the unipolar train of the same
  magnitude. Hydrogen release reads `|V|` from its source (section 2.4). The
  sources of the power law and the E model were checked for polarity in
  #140; the outcome is the polarity paragraph below.

As built (#45, `crates/frenkel/src/stress.rs`). Constant current is
`ConstantCurrent`, beside `ConstantVoltage` and `VoltageRamp`; the "deferred
to M4" text above is the decision that led here, and CC now exists. It holds
the terminal current `I` and `T` fixed and calls the stack's current-driven
solve (`StackIv::solve` with `Drive::Current`, M4 note section 4) on the
present defect set after every defect event; it builds no `J(V)` of its own
and no inversion. The drive is `J = I / A` (bit-for-bit the same at every
event), `V = V_c` (the voltage across the stack; the `R_s` drop is not seen
by the oxide), `E = V_c / t_ox` and `T`. The integrator's `Stress` trait
gained `drive_at(t, cells)` and a fallible `try_drive_at`, both defaulting to
the old `drive(t, n)`, so CV and ramp are unchanged; the next-reaction loop
keeps the defect cells in event order. CC is state-dependent, so every law,
separable or not, runs on the next-reaction path. On the "`Q_BD = J · t_BD`"
line above: the identity holds because `J` is constant, for every law. The
rate of a current-driven law is *not* constant: hydrogen release reads
`|V|^38`, and `V_c` falls as defects raise conduction, so its rate falls with
it. A target the stack cannot meet is refused at construction without
defects, and stops the sample later (`SampleResult::stress_failure`, `t_BD`
`None`), never clamped. Since #131 the trap-assisted tunnelling channel is
zero and continuous at `V_c = 0` (no plateau, no jump). With deep conducting
traps `I_tot` can still fall over a bias range (M4 note, section 2.4), so a target
there has several roots and the solve returns one of them; `NoRoot` stays as
the guard, and #148 (tiny roots misreported as `NoRoot`) can affect very small
targets. The measured 1 nA example moves `V_c` from 3.799779 V to 3.799766 V
over 15 defects; the stack module docs ("Continuity and monotonicity of the
channels") carry the detail. This paragraph quotes no paper equation, so no citation mark
changes.

**Polarity under bipolar stress (#140).** The bias schedules (#61) hand `|V|`
and `|E|` to every rate law, so a negative bias ages the oxide exactly as a
positive one of the same size. That is a convention, and this paragraph records
what each source says about it, checked 2026-11-06.

- *Power law (2.3).* Wu et al. (2002) [read], full text searched for gate versus
  substrate injection and inversion versus accumulation. The paper makes **no
  statement that `n` or the voltage acceleration depends on polarity, and none
  that it does not**. What it does say: (a) Weibull slopes are "independent of
  stress voltage, temperature, and polarity over a wide range" (section 3, citing
  its refs. 19 and 20, which were not read); this is a statement about the shape
  parameter, not about the rate. (b) Fig. 6 pools n-FETs in inversion (1.2 nm to
  5.0 nm) with p+poly/SiO2/Si(n) capacitors (1.6 nm to 5.0 nm) and compares both
  with one power law; Fig. 2 labels the same two device types as inversion and
  substrate injection. The figure is a comparison, and the caption does not
  separate the two sets, so it does not show equal `n` for each. (c) The
  `n = 44` of the Fig. 7 caption (2.67 nm, 140 °C) does not name a device type.
  Fig. 5(a) shows 2.67-nm oxide in p+poly/Si(n) structures, which suggests
  substrate injection, but that is this note's inference from the thickness, not
  the paper's statement. Outcome: nothing in the source makes the law
  polarity-dependent; the `|V|` convention is **consistent with, not confirmed by**
  the source, and stays `assumed` for any polarity other than the one `n = 44`
  was read for.
- *Thermochemical E model (2.1).* McPherson and Mogul (1998) is [read] (#96).
  The paper works with the field magnitude `E_ox = V_ox / t_ox` (Fig. 4) and
  makes no statement that the rate depends on the field's sign or on which
  electrode injects. In its mechanism one half of the O₃≡Si–Si≡O₃ pair is
  antiparallel to the local field (Fig. 7(a), Eqs. (19), (20)); that this
  holds for either sign is this note's reading, not the paper's statement.
  Outcome: the `|V|` convention is **consistent with, not confirmed by** the
  source, and stays `assumed`.
- *Hydrogen release (2.4).* See section 2.4: `|V|` equals the electron energy
  only for the accumulation polarity. Not re-derived here.

**One polarity-dependent law (#444).** The paragraph above is about the laws
that read `|V|` and `|E|`. None of their sources makes the rate depend on the
sign, so they stay `|V|`-only and `assumed` symmetric; carrying the sign
through `Drive` into them was rejected (no source to cite). The one law that is
polarity-dependent is `frenkel::kinetics::injection_energy::InjectionEnergy`.
It is the hydrogen-release law of 2.4 (Suñé and Wu 2004, [read]) with its two
drives taken from the conduction solve instead of from `|V|`: the carrier flux
`Φ` injected at the cathode and the energy `E_c` delivered at the anode-side
interface of the layer. The rate is computed by `HydrogenRelease` itself
(`E_c / q` as its voltage, `q Φ` as its current density), so `ζ(E_max)` has one
implementation, and every constant is that law's (no new row of numbers).

- *Where the quantities come from.* `StackIv::injection`
  (`conduction/stack.rs`) returns `Injection { flux, layer_energy }` at a stack
  voltage. `flux = |I_columns| / (q A)` is the intact-column current of the
  solve, so the cathode and its barrier (and `ElectrodeOffsets`, #441) set it
  and it differs between the signs for an asymmetric stack. Transport is
  ballistic, as in the source: a carrier injected at the cathode Fermi level
  `E_F,c` has kinetic energy `E_F,c − U(z)` above the band edge. The layer
  touching the anode gets `q|V_c|` (the paper's `E_max`); an internal interface
  gives the energy above the band edge of the layer the carriers enter,
  floored at 0. For `V > 0` the cathode is the `z = L` electrode and layer 0
  touches the anode; for `V < 0` the roles swap (`conduction` module docs).
- *Route.* `Drive` gained `injected_flux` and `carrier_energy`,
  `DriveKind::FluxAndEnergy` names them, and `Stack::with_injection(flux,
  energies)` sets them per layer. The law is one more `GenerationRate`
  implementor passed in `Stack::new`'s per-layer `laws` (#438). Choice: the
  drive carries the values; the law does not read the solve result itself,
  so the integrator and `DriveKind::check` are unchanged.
- *Symmetry.* One layer with equal electrodes gives the same flux and energy
  for `+V` and `−V` (tested). Every other law is untouched: the new `Drive`
  entries are `None` unless `with_injection` is called.
- *Unverified.* Using the delivered energy at an **internal** interface as the
  drive of the layer behind it, and ballistic transport through a multilayer
  stack, are this note's extensions of a single-oxide paper. Vogel et al.
  (2000), DiMaria (1999) and Brewer et al. (2004) were supplied with the issue
  and not read; nothing is taken from them. Their use is marked `unverified`
  in the law's doc comment. Magnitudes use the assumed reference values of 2.4.

No number was taken for this law, so `docs/data-provenance.md` gains a row
that says the parameters are `HydrogenRelease`'s and the law is polarity-
dependent; the other laws remain `|V|`-only (`assumed`). The `assumed` note in
`crates/frenkel/src/stress/schedule.rs` (#61) says that the check was made on
2026-11-06, found no polarity statement for the power law, and (after #96 read
the full text) none for the E model either.

## 7. Extrapolation to use conditions

For a separable law, the shape of the `t_BD` distribution is unchanged by the
stress condition and only the scale moves: `t_BD(use) = t_BD(stress) ·
AF(stress → use)`. So, with `F` the failure fraction,

- the Weibull slope `β` is preserved (it comes from the lattice, M1);
- the scale at use conditions is `t₆₃(use) = t₆₃(stress) · AF`;
- the time to a low failure fraction follows from `ln(−ln(1−F))` against
  `ln t` at slope `β`;
- area scales by the weakest-link rule, `t₆₃(A) = t₆₃(A₀)(A₀/A)^(1/β)`.

Assumptions each law adds, to be stated in outputs:

| Law | Assumption that extrapolation relies on |
|---|---|
| E | `ln TF` is linear in `E_ox` down to the use field; the paper's validated field range bounds this. [unchecked] |
| 1/E | `ln TF` is linear in `1/E_ox`, which the paper bases on Fowler–Nordheim conduction, so it needs that mechanism at the use field. The 1986 letter finds the hole-generation form linear in `1/E` over 7.4 to 14.2 MV/cm for 13 to 20 nm oxides and not below about 8 nm [read]; the `t_BD` form itself stays [abstract]. |
| Power law | The exponent `n` at use voltage equals `n` at stress voltage. Wu et al. (2002) find `n` independent of `V` and `t_ox` (1.2–5.0 nm) but dependent on `T`; the implementation holds the 140 °C value. [read] |
| √E | `ln TF` is linear in `√E` at fixed `T` down to the use field, with `Ea = Ea0 − g √E` the Arrhenius energy at each field, and the conduction law at use field is the one at stress (Chen et al. 2006, p. 52). Chen et al. give three values of `g` that differ by up to a factor 1.9, so the absolute acceleration is not pinned. [read] |
| Impact damage | The two terms of the exponent, `√E` and `1/E`, keep their stress-fitted constants down to the use field, and no Cu-diffusion narrowing of the spacing intervenes (Lloyd et al. 2006, Eqs. (3)–(8b), not modelled). [read] |
| Hydrogen release | `ζ ∝ E_max^38` (Suñé and Wu 2004, Fig. 2) holds down to the use voltage. The paper's data stop at 1.9 V, and the law has no zero-yield threshold, so below 1.9 V it is an extrapolation that `Validity` reports. It also needs `E_max = qV` (ballistic, `T_ox` < 3 nm). [read] |

The laws are commonly reported to diverge at low field (the E model predicting
shorter lifetime than 1/E), which is why the M2 done-when asks for a
comparison. That is a hypothesis to be tested against the papers, not a result.
`Validity` (section 4) is how an extrapolation outside a law's published range
is reported, not silently computed.

Outcome (#31, [`docs/reports/m2-model-comparison.md`](../reports/m2-model-comparison.md),
`frenkel::comparison`). With every law anchored to the one sourced slope,
`d ln λ / d ln V = 44` at the stress voltage (Wu et al. 2002), the
hypothesis held on the whole grid (2.67 nm, 140 °C, stress 3.0 to 4.5 V,
use 1.0 to 2.5 V): the E model gives the shortest `t_use / t_stress`, 1/E
the longest and the power law between, from 0.6 decades apart near the
stress voltage to 52 decades at 4.5 V to 1.0 V. Hydrogen release with an
assumed `J ∝ V^6` coincides with the power law. Because the slopes are
matched, the spread is the functional form alone. This compares forms under
one anchor; it is not a test against data, and the E-model and 1/E bounds
are unread, so their lack of flags means no bound is known.

Outcome (rating, #71, [`docs/reports/m2-rating.md`](../reports/m2-rating.md),
`frenkel::rating`). The same laws run backward: the largest bias a stress
budget (a #61 schedule shape, its biases scaled together) may carry on area
`A` at failure fraction `F`. The rating is **relative** to a caller-supplied
reference (`V_ref` held `t_ref` on `A_ref` fails `F_ref`), so `λ_ref` cancels;
it is absolute only if the reference is measured. The failure damage is
`Γ_F = λ(V_ref) t_ref (A_ref/A)^(1/β) (ln(1−F)/ln(1−F_ref))^(1/β)` through
`stats::weibull` (weakest link, [textbook]); the root of `ln Γ(s) = ln Γ_F`
is bisected on `ln s`. Accumulation is linear damage summation, exact for a
separable law; `β` independent of the schedule and one oxide and temperature
for all segments are assumed. A bracket with no root is a typed "no limit",
never a clamp, and validity is flagged at the rated peak bias. As built
(2.67 nm, 140 °C, assumed reference 3.0 V / 1e4 s / 1e-12 m² / 0.5, rated
1e-8 m² at `F` = 1e-6, `β` = 1.7, 1 s to ten years), the #31 ordering
carries over (the shortest-lifetime law, E, rates lowest; 1/E highest; the
power law between), with
a spread from 0.02 V at 1 s to 0.57 V at ten years.

## 8. Implementation issues

Implementation work is filed on the issue tracker with titles beginning `M2: `
(see `docs/roadmap.md`). The tracker, not this note, lists them and their
dependencies. The decisions that shape them are in sections 4 to 7: the trait
and drive type, one model per rate law, time integration, stress modes (CC is
deferred to M4, #39; the 1/E ramp uses the shared Gauss–Legendre numerics,
#49) and the model comparison.

Constructor convention: `new` stays where it is infallible or takes trusted
literals; a law with validated inputs provides `try_new`, returning
`Result<Self, InvalidParameter>` (one shared error type in `kinetics`), and any
panicking `new` delegates to it.

## 9. References

Bibliographic details checked against Crossref on 2026-11-05, and for the
three papers read for #372 against the papers themselves; content checked
only where section 0 says so.

- J. W. McPherson and H. C. Mogul, "Underlying physics of the thermochemical E
  model in describing low-field time-dependent dielectric breakdown in SiO₂
  thin films," J. Appl. Phys. 84, 1513 (1998). Full text read for #96
  (section 2.1).
- I. C. Chen, S. Holland and C. Hu, "Electrical breakdown in thin gate and
  tunneling oxides," IEEE Trans. Electron Devices 32, 413 (1985),
  doi:10.1109/T-ED.1985.21957. Citation mark [read] (read for #702; section
  2.2).
- K. F. Schuegraf and C. Hu, "Hole injection SiO2 breakdown model for very
  low voltage lifetime extrapolation," IEEE Trans. Electron Devices 41(5),
  761–767 (1994), doi:10.1109/16.285029. Citation mark [read] (read for
  #702; section 2.2).
- I. C. Chen, S. Holland and C. Hu, "Hole trapping and breakdown in thin
  SiO2," IEEE Electron Device Lett. 7(3), 164 (1986),
  doi:10.1109/EDL.1986.26332. Full text read for #284 (section 2.2).
- E. Y. Wu and J. Suñé, "Power-law voltage acceleration: a key element for
  ultra-thin gate oxide reliability," Microelectron. Reliab. 45, 1809–1834
  (2005), doi:10.1016/j.microrel.2005.04.004 (read in full for #683; section
  2.3).
- E. Y. Wu, E. J. Nowak, A. Vayshenker, W. L. Lai and D. L. Harmon, "CMOS
  scaling beyond the 100-nm node with silicon-dioxide-based gate
  dielectrics," IBM J. Res. Dev. 46(2/3), 287 (2002) (power law, section
  2.3; added by #26).
- D. J. DiMaria and J. H. Stathis, "Anode hole injection, defect generation,
  and breakdown in ultrathin silicon dioxide films," J. Appl. Phys. 89, 5015
  (2001).
- J. Suñé and E. Y. Wu, "Hydrogen-release mechanisms in the breakdown of thin
  SiO₂ films," Phys. Rev. Lett. 92, 087601 (2004),
  doi:10.1103/PhysRevLett.92.087601 (read in full for #28; section 2.4).
- F. Chen, O. Bravo, K. Chanda, P. McLaughlin, T. Sullivan, J. Gill,
  J. Lloyd, R. Kontra and J. A. Aitken, "A comprehensive study of low-k
  SiCOH TDDB phenomena and its reliability lifetime model development,"
  IEEE Int. Reliability Physics Symp. Proc. 2006, p. 46,
  doi:10.1109/RELPHY.2006.251190 (read in full for #372; section 2.5).
- N. Suzumura, S. Yamamoto, D. Kodama, K. Makabe, J. Komori, E. Murakami,
  S. Maegawa and K. Kubota, "A new TDDB degradation model based on Cu ion
  drift in Cu interconnect dielectrics," IEEE Int. Reliability Physics
  Symp. Proc. 2006, p. 484, doi:10.1109/RELPHY.2006.251266 (read in full
  for #372; section 2.5).
- J. R. Lloyd, C. E. Murray, S. Ponoth, S. Cohen and E. Liniger, "The
  effect of Cu diffusion on the TDDB behavior in a low-k interlevel
  dielectrics," Microelectron. Reliab. 46, 1643 (2006),
  doi:10.1016/j.microrel.2006.08.003 (read in full for #372; section 2.6).
- D. T. Gillespie, "A general method for numerically simulating the stochastic
  time evolution of coupled chemical reactions," J. Comput. Phys. 22(4),
  403–434 (1976), doi:10.1016/0021-9991(76)90041-3 (read in full for #683:
  section 3 Eq. (17) reaction probability density `P(τ, μ) = a_μ exp(−a τ)`,
  section 5A Eqs. (27a)–(27b) direct method, section 5B Eqs. (29a)–(29b)
  first-reaction method; section 5).
- M. A. Gibson and J. Bruck, "Efficient exact stochastic simulation of chemical
  systems with many species and many channels," J. Phys. Chem. A 104, 1876
  (2000), doi:10.1021/jp993732q. Citation mark [unchecked].
- J. K. Salmon, M. A. Moraes, R. O. Dror and D. E. Shaw, "Parallel random
  numbers: as easy as 1, 2, 3," Proc. SC'11 (2011), as cited in lindhard.
- J. Suñé, "New physics-based analytic approach to the thin-oxide breakdown
  statistics," IEEE Electron Device Lett. 22, 296 (2001),
  doi:10.1109/55.924847 (percolation core, M1; read for #702, recorded in
  `docs/validation/percolation.md`).

Data provenance: this note quotes no data. When #4 lands, any value added to
it gets a row in `docs/data-provenance.md`.

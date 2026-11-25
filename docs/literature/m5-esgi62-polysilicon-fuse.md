# Literature note: a study-group report on blowing polysilicon fuses (M5 analogue)

Status: written for issue #612. Roadmap: `docs/roadmap.md`, milestone M5
(electro-thermal damage). Citation marks follow `CONTRIBUTING.md`.

This note records one source, what it contains, and what it cannot be used
for. It is a pointer for a later M5 implementer. No value here enters code or
a data file, so `docs/data-provenance.md` gets no row (see "Provenance").

## Clean-room statement

The source is published literature: an open-access report. This note
contains no code and no simulator output, and no curve is digitized. It
describes no application, chip or product of any consumer of frenkel.

## Source

| Key | Source | Mark | Access |
|---|---|---|---|
| ESGI62 | M. J. Cooker, P. Dellar, W. Lee, C. deFalco, D. Barton, C. Farmer, A. Fowler, J. King and G. I. Shishkin, *An Investigation into the Physics of Blowing Polysilicon Fuses*, report for the 62nd European Study Group with Industry, Limerick, January 2008 | **[read]**, full text (text, references and Figures 1 to 3). Not peer reviewed: a workshop report | Open access: <https://miis.maths.ox.ac.uk/201/> (PDF: <https://miis.maths.ox.ac.uk/201/1/analog-1.pdf>) |

Equation numbers, section numbers and the quotation below were checked
against the PDF text at write time (2026-11-25). The report's own
acknowledgement credits the fuse problem to an industrial participant; that
is all the origin this note records.

## What the report is

A mathematical sketch of how a poly-silicon / tungsten-silicide fuse in
silicon dioxide blows under a roughly 6 V pulse. The fuse is a 1.5 µm by
0.35 µm conductor (§2). The report argues in order: Joule heating melts the
conductor in nanoseconds; the molten core melts a thin layer of the
surrounding oxide; the viscous oxide is drawn in and pinches off the
conductor (§2, §3a); and in small fuses a cavity forms (§2.6 to §2.8).

## What is usable, and the limit of each item

All values below are the report's, from its own text. None is checked against
another source.

1. **Joule heating with temperature feedback (§2, eq. 1).** `Q = σE²` with
   `σ = σ₀ + σ₁T` (`T` measured above room temperature, `σ₀`, `σ₁` positive)
   as the source in `∂T/∂t = D∇²T + (ρc_v)⁻¹Q(T)`. If the diffusion terms
   vanish together, `T(t)` runs away to melting. This is the same positive
   feedback that M5 relies on for soft to hard breakdown.
   *Limit:* the report states the argument and gives no `σ₀` or `σ₁`. It
   is a runaway argument, not a fitted model.
2. **Scalings (§2).** `I = 90 mA`, `A ≈ 10⁻¹³ m²`, so `J ≈ 10¹² A/m²`;
   `E = V/L = 6 V / 1.5 µm ≈ 4×10⁶ V/m`; Stefan number `St = c_pT_d/L_a ≈ 0.1`,
   from which the report concludes the conductor melts directly, with no
   mushy layer; melt depth of the oxide `d = (Dt)^{1/2}` with
   `D = 10⁻⁷ m²/s`, giving about 0.06 µm over 40 ns.
   *Limit:* these are order-of-magnitude estimates. The report states that
   the conductor melts "within nanoseconds" and calls 40 ns "the time to melt
   the fuse" (§2.2), but derives neither the 40 ns nor `St`; it gives no heat
   capacity, latent heat or `T_d`. The 40 ns also appears in §3 as a
   *measured* quantity (next item), so do not treat the two as independent.
3. **Pinch-off model (§3a, eqs. 2 to 17).** A thin-layer Stokes flow
   (eqs. 2, 3) with a high-viscosity oxide `µ₁` advancing on a low-viscosity
   molten core `µ₂` over the half width `w`. With quadratic pressures
   (eqs. 4, 5), the interface position `s(t)` obeys
   `ds/dt · (sµ₁ + (w−s)µ₂) = p₀d²` (eq. 10). It integrates in closed form
   (eqs. 11, 14), with pinch-off time
   `t_p = (w/d)² · µ₁/(2p₀) · (1+α)` (eq. 13), `α = µ₂/µ₁`. The neck
   resistance follows `R/R₀ = w²/(w−s)²` (eq. 16), and the current ratio
   `I/I₀ = (w−s)²/w²` (eq. 17, which the report calls "naive").
   *Limit:* a candidate sub-model for the closing of a hard-breakdown spot,
   **deferred**. The report calls `d` "in debate" and `t_p` "most sensitive"
   to it, and treats `p₀ = 10⁹ N/m²` with a question mark (it is `EΔρ/ρ`, a
   guess at the shrinkage stress, §2.6, §3a). It also uses `p_w = 0` at
   the core and 1-D geometry; (M1) to (M6) in §3b list what a fuller model
   would need.
4. **Cavity and bubble estimates (§2.5 to §2.8).** An electron-drift body
   force and a bubble drift speed. *Limit:* order-of-magnitude, with no model
   or check, and tied to a molten metal-silicide core. Not recorded for use.

### Internal inconsistencies to know about

- The viscosity ratio is `α = 5×10⁻⁵` in §3a (eq. 11) but `5×10⁻⁴` in the
  sketch after eq. 17 ("Preliminary sketches ...").
- With `w/d = 3`, `µ₁ = 10 Pa·s`, `p₀ = 10⁹ Pa` eq. 13 gives about 45 ns by
  this note's arithmetic (about 43 ns with `w/d = 0.175/0.06`), which the report
  rounds to 40 ns and compares with the measured 40 ns of Figure 1. Its
  agreement rests on an uncertain `d` and `p₀`.
- Figure 1's peak (about 40 ns wide at half maximum) is a measurement; the
  melt time and `t_p` of §2 and §3 are the report's estimates. Keep them
  apart when citing.

## Limits: say these wherever it is cited

- **The wrong structure.** A silicide/polysilicon fuse in oxide, not a
  percolation filament in a thin gate oxide. It is an analogue, not a
  calibration source.
- **No reference data.** The only measurement is one current trace with a peak
  of about 90 mA and a total blow time of about 500 ns (Figure 1). That
  trace is a picture; no data table is given, and its numbers are
  order-of-magnitude. It is not reference data for frenkel.
- **It argues against itself for fuses.** §4.1: "A detailed model of the Joule
  heating process is probably not needed as there is a plentiful supply of
  energy to melt the electrically conducting core." M5's growth and
  compliance trends need exactly that detail, so the report does not supply
  it.
- **Handbook values are the report's, unsourced beyond it.** Melting points
  (polysilicon 1127 °C, tungsten silicide 2041 °C, SiO₂ 1427 °C), Si density
  on melting (2329 to 2570 kg/m³, a ~10 % shrink), and viscosities (molten
  conductor 5×10⁻⁴ Pa·s, molten oxide 10 Pa·s). The report does not cite
  them. They are not checked here and must not be used without a source of
  their own.
- **Not peer reviewed.**

## What this note does not do

It does **not** unblock M5's open item: a gate-oxide source for the
*magnitude* of growth rate against compliance current. That item stays open
in `docs/literature/m5-compliance-trend.md`, #289 and #348. The report bears
on no percolation, Weibull, TDDB or M4 topic.

## Decisions recorded on #612

- A thermal-runaway sanity check in M5 (suggested-scope item 2 of the filing)
  is **dropped**: the report's own §4.1 says the detail is not needed, its
  structure is not a gate oxide, and its only data is one order-of-magnitude
  trace, so a check against it would calibrate nothing. Reconsider only if a
  later issue shows an M5 heating-path defect that this analogue would expose.
- The pinch-off model is a candidate sub-model for hard-breakdown spot
  closure, deferred. No code.

## Provenance

No dataset is added and no value enters code, tests or a data file, so
`docs/data-provenance.md` gets no row. If a later issue reuses a handbook
value above, it adds the row then, with a source of its own.

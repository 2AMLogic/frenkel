# Graded and crested tunnel barriers, and the trap-assisted path (#445)

Part B of #440. The code is `conduction::graded` (`GradedLayer`, `Grading`) and
`crates/frenkel/tests/conduction_graded.rs`; the numbers below come from
`cargo test -p frenkel --test conduction_graded -- --ignored --nocapture`.

## Setup

All values are `assumed` (`docs/data-provenance.md`). Four 8 nm stacks, relative
permittivity 10, tunnelling mass 0.3 m0, electrode Fermi energy 5 eV, 300 K,
all with a 2.5 eV peak barrier: square (2.5 eV); three-layer (0.5, 2.5, 0.5 eV);
five-layer (0.3, 1.4, 2.5, 1.4, 0.3 eV); graded crest (parabolic, 0.3 eV at the
faces and 2.5 eV in the middle, 60 sub-layers). The trap-assisted path is one
trap of depth 1 eV at mid-thickness, attempt frequency 1e13 1/s, cell 1 nm.

## Ideal profile

| Stack | J(2 V) A/m^2 | J(4 V) A/m^2 | J(4 V)/J(2 V) |
|---|---|---|---|
| square | 2.9e-12 | 1.0e-1 | 1e10.6 |
| three-layer | 3.4e1 | 3.5e6 | 1e5.0 |
| five-layer | 6.8e1 | 1.1e7 | 1e5.2 |
| graded crest | 2.9e-5 | 2.5e2 | 1e6.9 |

## Comparison with Casperson's Fig. 2.4

The thesis text was read for #450 (source in
`docs/literature/m4-graded-barriers.md`). Fig. 2.4 and its caption (thesis
p. 32) give the stacks: a continuously graded triangular barrier (2.5 eV
band offset, 20 nm); five layers of 1.0 / 1.6 / 2.5 / 1.6 / 1.0 eV, 4 nm each;
three layers of 1.4 / 2.5 / 1.4 eV, 7 / 5 / 7 nm; and a square 2.5 eV, 8 nm
barrier. The text (p. 31-32) says the three- and five-layer curves approximate
the graded one, the five-layer one more closely, and that at 4 V the square
barrier carries a current density "approximately 10^11 times lower". It gives
no tunnelling mass, permittivity, electrode model or face offset of the
triangle. The assumptions in `casperson_stacks` in
`crates/frenkel/tests/common/graded.rs` are a mass of
0.3 m0, `eps_r` 10, graded faces at 0 eV and at 1 eV (the outer value of the
five-layer stack). The stacks above (Setup) are the earlier assumed ones and
are not these.

Rebuild with the existing `conduction::graded` code, `J(4 V)` in A/m^2
(`cargo test -p frenkel --test conduction_graded -- --ignored --nocapture
print_casperson`):

| Stack | mass 0.3, faces 0 eV | mass 0.3, faces 1 eV | mass 0.5, faces 0 eV |
|---|---|---|---|
| square | 1.0e-1 | 1.0e-1 | 1.5e-5 |
| three-layer | 3.3e-6 | 3.3e-6 | 1.0e-7 |
| five-layer | 9.0e-3 | 9.0e-3 | 1.9e-3 |
| graded triangle | 9.9e3 | 5.8e-5 | 4.7e3 |

Result: negative. The figure's ordering is not reproduced.

- Graded above the others holds only when the triangle starts at 0 eV; with
  1 eV faces it falls below square and five-layer, so the ordering depends on a
  parameter the text does not give.
- Square against graded: about 5 decades here (0 eV faces), not the text's 11.
  In the 1 eV read the square barrier is 3 decades above the graded one,
  the opposite sign.
- The three-layer stack is the lowest of the four at 4 V in every read; with 0
  eV faces it is 9.5 decades below the graded triangle, so it does not
  approximate it. The five-layer stack is 6 decades below. The figure shows
  both close to it.
- The explanation that the thesis's electrode and transport model differs
  from `DirectTunnelling` was tested in #458; see the next section.

## Transport-model sweep (#458)

`cargo test -p frenkel --test conduction_graded -- --ignored --nocapture
print_casperson_transport_sweep`. Same four Fig. 2.4 stacks, `eps_r` 10, 4 V,
300 K. Varied: electrode Fermi energy (0.5, 5, 10 eV; 1 and 2.5 eV were also
run and are identical), tunnelling mass (0.2 to 1.0 m0) and the graded face
offset (0 or 1 eV). Every combination run is listed; none was chosen to hit a
value. All of them are `assumed`: the thesis text (p. 31-32) gives none.
Targets from the text: square about 1e11 below graded at 4 V, three- and
five-layer close to graded.

| Mass (m0) | Faces (eV) | square | three-layer | five-layer | graded | graded - square (decades) |
|---|---|---|---|---|---|---|
| 0.2 | 0 | 1.49 | -3.83 | -1.31 | 4.36 | 2.9 |
| 0.3 | 0 | -0.98 | -5.49 | -2.05 | 4.00 | 5.0 |
| 0.5 | 0 | -4.82 | -7.00 | -2.73 | 3.67 | 8.5 |
| 0.7 | 0 | -7.86 | -7.82 | -3.08 | 3.51 | 11.4 |
| 1.0 | 0 | -11.58 | -8.66 | -3.41 | 3.37 | 15.0 |
| 0.3 | 1 | -0.98 | -5.49 | -2.05 | -4.24 | -3.3 |
| 0.5 | 1 | -4.82 | -7.00 | -2.73 | -4.63 | 0.2 |
| 0.7 | 1 | -7.86 | -7.82 | -3.08 | -4.82 | 3.0 |
| 1.0 | 1 | -11.58 | -8.66 | -3.41 | -4.98 | 6.6 |

(log10 J(4 V) in A/m^2 in the stack columns.)

Findings:

- **The electrode Fermi energy has no effect** (0.5, 1, 2.5, 5 and 10 eV give
  the same numbers to the printed precision). Barrier heights are measured from
  the Fermi level and the supply is dominated by electrons near it, so this
  knob does not move the result. The electrode-Fermi-energy part of the stated
  explanation is therefore ruled out within this model.
- **The square-to-graded gap is set by the mass and face offset.** A gap of
  about 1e11 appears only for 0 eV faces and a mass near 0.7 m0 (11.4
  decades); a heavier mass overshoots (15 decades at 1.0). This is a
  coincidence of one assumed parameter and is not adopted: the thesis gives no
  mass, and the other sourced claim fails at the same point.
- **The three-layer stack never approximates the graded one.** At the mass that
  gives the 1e11 gap it is 11.3 decades below the graded triangle (-7.82 against
  3.51), and the five-layer stack is 6.6 decades below. The text says both
  approximate it. With 1 eV faces the graded triangle drops below the five-layer
  stack at every mass tried.
- A different transport model (silicon electrode band structure, the thesis's
  own effective-mass integral) was not implemented and is not covered by
  this sweep; the sweep covers only the parameters of the present model.

Result: still negative. No parameter set within the model reproduces the
sourced gap together with the stated approximation of the graded curve by the
stepped ones. The pinned test is unchanged, because its parameters (0.3 m0,
0 eV faces) and result are unchanged.

Regression pin: `casperson_rebuild_pins_the_negative_result`. The earlier
stack results (Ideal profile above) stand as a shape comparison only.

## Comparison with the digitised figure (#477)

The figure itself (Casperson 2004, Fig. 2.4, thesis p. 32) was digitised at
twelve voltages for all four stacks (readings in the test constant `FIG_2_4`
and in `docs/data-provenance.md`; about 0.4 decade on a value, 0.6 on a ratio
of two values on one curve). All numbers below are log10 J in A/cm^2 (the
thesis's unit; the model returns A/m^2, 4 decades higher, subtracted once in
`log_j_cm2`; check at 4 V, square: 1e-1 A/m^2 would be -5.0 here). The figure
is a comparison target only; nothing is calibrated to it.

Rebuild at 0.3 m0, `eps_r` 10, 0 eV faces (the parameters of the pinned test),
`cargo test -p frenkel --test conduction_graded -- --ignored --nocapture
print_casperson_figure_comparison`. Each cell: model / figure / model minus
figure.

| V | square | three-layer | five-layer | graded |
|---|---|---|---|---|
| 0.5 | -21.2 / -29.8 / +8.6 | -33.6 / -26.2 / -7.4 | -31.6 / -25.3 / -6.3 | -27.5 / -27.1 / -0.4 |
| 1.0 | -19.6 / -23.1 / +3.5 | -28.9 / -19.7 / -9.2 | -24.4 / -18.7 / -5.7 | -22.6 / -20.5 / -2.1 |
| 1.5 | -17.7 / -20.7 / +3.0 | -24.9 / -15.1 / -9.8 | -21.2 / -13.8 / -7.4 | -18.2 / -14.5 / -3.7 |
| 2.0 | -15.5 / -17.5 / +2.0 | -21.6 / -11.7 / -9.9 | -17.5 / -10.5 / -7.0 | -14.2 / about -10.5 (*) / -3.7 |
| 2.5 | -12.7 / -13.3 / +0.6 | -17.8 / -8.3 / -9.5 | -14.1 / -6.8 / -7.3 | -10.5 / -6.3 / -4.2 |
| 3.0 | -9.4 / -9.4 / 0.0 | -14.2 / -4.5 / -9.7 | -10.6 / -3.4 / -7.2 | -7.0 / -2.6 / -4.4 |
| 3.5 | -6.9 / -6.6 / -0.3 | -11.7 / -1.0 / -10.7 | -8.1 / +0.5 / -8.6 | -3.5 / +1.1 / -4.6 |
| 4.0 | -5.0 / -4.6 / -0.4 | -9.5 / +1.8 / -11.3 | -6.0 / +2.4 / -8.4 | 0.0 / +4.8 / -4.8 |
| 4.5 | -3.5 / -3.3 / -0.2 | -7.3 / +2.3 (**) / -9.6 | -4.2 / +5.4 / -9.6 | +3.5 / +6.1 (saturated) / -2.6 |
| 5.0 | -2.3 / -2.3 / 0.0 | -5.2 / +2.9 / -8.1 | -2.4 / +5.4 / -7.8 | +6.7 / +6.1 (saturated) / +0.6 |
| 6.0 | -0.4 / -0.6 / +0.2 | -1.6 / +3.6 / -5.2 | +0.9 / +5.4 / -4.5 | +7.6 / +6.1 (saturated) / +1.5 |
| 8.0 | +1.9 / +1.1 / +0.8 | +1.5 / +4.4 / -2.9 | +3.8 / +5.7 / -1.9 | +8.2 / +6.1 (saturated) / +2.1 |

(*) hidden under the five-layer stroke, 0.5 either way. (**) on a vertical
drop, 1.5 to 3.5. The saturated graded readings are a ceiling in the figure,
not a point on a curve.

Measured at 4 V: graded minus square is 9.4 decades in the figure and 5.0 in
the rebuild; graded minus three-layer 3.0 in the figure and 9.5 in the
rebuild; graded minus five-layer 2.4 in the figure and 6.0 in the rebuild.
J(4 V)/J(2 V) in decades: figure 15.3 (graded), 12.8, 13.5, 12.9
(five-layer, three-layer, square); rebuild 14.2 (graded), 11.5, 12.1, 10.5
(same order).

### Sweep scored against the figure

`print_casperson_figure_sweep`: the grid of #458 (Fermi energy 0.5, 5, 10 eV;
mass 0.2 to 1.0 m0; face offset 0 or 1 eV, `eps_r` 10), all 30 combinations,
scored as the root-mean-square difference in decades over the points from 1 to
4 V per stack and over all 48 points in total. The Fermi energy again changes
nothing at the printed precision, so each line stands for three combinations.
The reading error (0.4 decade) is the bar for "within the figure".

| Mass (m0) | Faces (eV) | rms 1-4 V square | three-layer | five-layer | graded | rms, all 48 points |
|---|---|---|---|---|---|---|
| 0.2 | 0 | 5.6 | 7.8 | 6.2 | 3.0 | 5.5 |
| 0.2 | 1 | 5.6 | 7.8 | 6.2 | 9.9 | 7.2 |
| 0.3 | 0 | 1.9 | 10.0 | 7.4 | 4.0 | 6.1 |
| 0.3 | 1 | 1.9 | 10.0 | 7.4 | 11.7 | 8.2 |
| 0.5 | 0 | 4.7 | 13.1 | 9.4 | 5.7 | 8.2 |
| 0.5 | 1 | 4.7 | 13.1 | 9.4 | 14.8 | 10.7 |
| 0.7 | 0 | 9.3 | 15.5 | 11.1 | 7.0 | 10.4 |
| 0.7 | 1 | 9.3 | 15.5 | 11.1 | 17.5 | 13.2 |
| 1.0 | 0 | 14.4 | 18.6 | 13.2 | 8.7 | 13.4 |
| 1.0 | 1 | 14.4 | 18.6 | 13.2 | 20.9 | 16.5 |

No combination is within the reading error for any stack over 1 to 4 V: the
lowest total is 5.5 decades (0.2 m0, 0 eV faces), more than ten times the
reading error, and none is adopted as a calibration. The only line near the
figure is the square barrier at 0.3 m0, 1.9 decades over 1 to 4 V, and
that comes from the points at 1 to 2 V (below). The mass that gave the 1e11 gap at 4 V in
#458 (0.7) is not the mass that fits any single stack.

### What the present model can and cannot produce

- **Square barrier above 2.5 V.** At 0.3 m0 the rebuild lies within 0.4 decade
  of the figure from 3 V to 6 V (differences 0.0, -0.3, -0.4, -0.2, 0.0,
  +0.2). That matches one stack over one range with one assumed mass; it is
  not evidence for that mass, because the other three stacks do not follow.
- **Steep region below 1 V and the kink at 1 V: not produced.** The figure
  falls about 13 decades per volt between 0.5 and 1 V for all four stacks,
  with a kink in the square curve at 1.0 V. The rebuild falls 3.2 decades per
  volt for the square barrier and 9 to 14 for the other three over the same
  range, so it is steep only for the layered and graded stacks, and has no
  kink; the square barrier is 8.6 decades above the figure
  at 0.5 V. That the region is common to all four barriers is consistent with
  an electrode-supply effect, which `DirectTunnelling` does not contain
  (#472); this is a reading of the figure, not a result of this model.
- **Saturation of the graded curve: not produced.** The figure flattens at
  about +6.1 above 4.2 V. The rebuild keeps rising (+3.5 at 4.5 V, +8.2 at
  8 V), so the difference changes sign near 5 V.
- **The 9.4 decade gap at 4 V: not produced together with the rest.** The
  rebuild has 5.0 at 0.3 m0. A mass near 0.7 m0 reaches about 11 decades
  (#458) but raises the total rms to 10.4 decades and puts the three-layer
  stack 15.5 decades off.
- **Layered curves close to the graded one: not produced.** The figure has
  three-layer 3.0 and five-layer 2.4 decades below graded at 4 V, and the five-
  layer stack within 0.8 decade of it from 2 V to 3 V. In the rebuild they are
  9.5 and 6.0 decades below, and the three-layer curve is the lowest of the
  four at every voltage.

Result: still negative, now stated against the whole figure. No combination of
the swept parameters is within the reading error for the graded or the layered
stacks. The pin `casperson_rebuild_pins_the_negative_result` is unchanged and
its comment points here.

## Trap-assisted path

| Stack | ratio, ideal | ratio, with one trap |
|---|---|---|
| square | 1e10.6 | 1e6.7 |
| three-layer | 1e5.0 | 1e5.0 |
| five-layer | 1e5.2 | 1e4.9 |
| graded crest | 1e6.9 | 1e5.5 |

In this model the trap path lowers the J(4 V)/J(2 V) steepening in three of
four stacks and leaves the three-layer one unchanged. At 2 V the trap current
exceeds the ideal one in the square and graded stacks (8e-9 against 3e-12 A/m^2,
6e-5 against 3e-5), which flattens J(V). That is qualitatively the loss of
steepening that Casperson 2004 (p. 89) and Verma 2010 (pp. 56-57) report; those
pages are not what the thesis text holds: Casperson's trap discussion is in
Ch. 3 (pp. 56-58, trap-assisted transport in HfO2, Frenkel-Poole in Si3N4,
Eqs. 3.1-3.2) and says nothing about graded stacks losing steepening. The
claim is therefore not supported by the sources read; Verma 2010 pp. 56-57 is
still unread. Direction of effect only, from this model.

Caveat: the trap current falls between 3 V and 4 V for every stack (for example
square, 1.3e-1 to 3.7e-2 A/m^2). That is the net-current occupation factor of
`silc.rs` at fixed trap depth and is not a feature of the graded layer. It
affects the trap ratios above and should be looked at in its own issue before
the trap numbers are used quantitatively.

## Convergence

`sub_piece_count_converges` shows ln J at 3 V changing by under 0.05 between 64
and 128 sub-layers for a parabolic crest. The staircase converges at first
order near turning points (module docs of `conduction::graded`).

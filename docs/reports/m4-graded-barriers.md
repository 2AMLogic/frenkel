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
triangle, so those are assumed here (`casperson_stacks` in the test file): mass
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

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

The thesis was not read: a bounded search found the Caltech record but its
full text was unreachable (see `docs/literature/m4-graded-barriers.md` for the
sources tried and the outcome). No value from the figure entered the tree. The check is therefore limited to
ordering, as the acceptance criterion allows. The figure's ratios (about 1e12,
1e15, 1e16, 1e17) are not reproduced and cannot be tested here, since the stack
parameters of the figure are unknown.

- Holds: among the crested stacks the steepening grows with the number of
  steps and is largest for the graded crest (1e5.0 < 1e5.2 < 1e6.9).
- Does not hold: the square barrier is the steepest of the four, not the
  shallowest. With a common peak height the square barrier has by far the
  smallest J at 2 V, so its ratio is large. The figure's ordering needs the
  figure's stacks (and a comparison basis) to test; this run does not confirm
  it. An earlier equal-mean-barrier choice of stacks (6 nm, square 1.5 eV)
  gave square > three-layer > five-layer, also not the figure's order.

The stack choice was not tuned to match the figure.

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
pages were not read (same recorded search, `docs/literature/m4-graded-barriers.md`),
so the agreement is of direction only.

Caveat: the trap current falls between 3 V and 4 V for every stack (for example
square, 1.3e-1 to 3.7e-2 A/m^2). That is the net-current occupation factor of
`silc.rs` at fixed trap depth and is not a feature of the graded layer. It
affects the trap ratios above and should be looked at in its own issue before
the trap numbers are used quantitatively.

## Convergence

`sub_piece_count_converges` shows ln J at 3 V changing by under 0.05 between 64
and 128 sub-layers for a parabolic crest. The staircase converges at first
order near turning points (module docs of `conduction::graded`).

//! Dielectric-breakdown-model (DBM) growth on the cell grid: one run with an
//! ideal-conductor or a finite-conductivity path (M7, slices 1 and 2; issues
//! #63 and #178).
//!
//! The breakdown path grows one cell per step from an origin conductor. Each
//! step re-solves the potential, weights every boundary cell by its field,
//! and adds one of them, drawn at random with probability proportional to
//! the weight. The design decisions are in `docs/design/m7-growth.md`; this
//! module applies them.
//!
//! # Model
//!
//! - **Growth probability.** Boundary cell `i` is added with probability
//!   `p_i = E_i^eta / sum_j E_j^eta`, `eta >= 0`. This is the usual statement
//!   of the dielectric breakdown model of L. Niemeyer, L. Pietronero and
//!   H. J. Wiesmann, "Fractal dimension of dielectric breakdown", Phys. Rev.
//!   Lett. 52, 1033 (1984), doi:10.1103/PhysRevLett.52.1033. Citation mark
//!   **\[read\]** (#702, 2026-12-06): its Eq. (3), p. 1034, weights each
//!   bond from the grown pattern to an empty neighbour by the potential
//!   difference to the power `eta`, normalised over all such bonds, and adds
//!   one bond per step, with the potential from the discrete Laplace
//!   equation of its Eqs. (4)–(5). The form above is the cell-centred
//!   reading of that rule; the paper's simulated dimension (`1.75 ± 0.02` at
//!   `eta = 1`) is not used here, and `dbm_validation` keeps its reference.
//!   `eta = 0`
//!   weights every candidate equally; a large `eta` concentrates the growth
//!   on the highest-field candidate.
//! - **Optional threshold.** With a threshold `E_c` set, a cell is a
//!   candidate only if `E_i >= E_c`. H. J. Wiesmann and H. R. Zeller, "A
//!   fractal model of dielectric breakdown and prebreakdown in solid
//!   dielectrics", J. Appl. Phys. 60, 1770 (1986), doi:10.1063/1.337219.
//!   Citation mark **\[read\]** (section II, p. 1771, and Figs. 1 to 5,
//!   pp. 1771–1773): on a square bond lattice with diagonal bonds allowed and
//!   `eta = 1`, growth probability is proportional to local field `F_loc` if
//!   `F_loc >= F_c` and zero if `F_loc < F_c` (`F_c` dimensionless in units
//!   of the initial tip field, e.g. `0.5` in Fig. 5; no SI material constant
//!   is given). `E_c` has no default.
//! - **Channel conductivity** ([`Channel`]). In the ideal limit the grown
//!   path is an equipotential at the origin's voltage. With a finite channel
//!   conductivity `sigma_ch` against a dielectric conductivity `sigma_d` the
//!   path is a resistive conductor and the potential falls along it. Wiesmann
//!   and Zeller (1986) (**\[read\]**, section II, p. 1771, and section III,
//!   p. 1773) do **not** solve an ohmic finite-conductivity channel: instead
//!   they prescribe a Dirichlet potential `V_0 + F_s s` along the tree (`s`
//!   the path length to the electrode, `F_s` a constant internal "hold field"
//!   interpreted via an S-shaped negative differential resistance above a
//!   critical current density `j_c`, e.g. `F_s = (5/6) F_c` in Fig. 3 and
//!   `F_s = F_c` in Fig. 4). Whether L. Pietronero and H. J. Wiesmann,
//!   J. Stat. Phys. 36, 909 (1984), or the stochastic streamer-growth models
//!   of A. L. Kupershtokh and co-workers use an ohmic channel conductivity
//!   stays **\[unchecked\]** (neither was read). The lattice form below is
//!   frenkel's.
//!
//! # Floating conductor (issue #365)
//!
//! [`DbmOptions::floating`] leaves one non-origin conductor unpinned: at
//! every step its cells share the potential `V_F` for which the face flux
//! out of the conductor equals its net charge `Q_F` (zero for an isolated
//! conductor), found by [`crate::numerics::stencil::solve_floating`]. The
//! grown path is pinned at the origin voltage as before, so `V_F` moves as
//! the path grows. It needs [`Channel::Ideal`]; the record's terminal charge
//! of that conductor equals `Q_F`. No growth or random-number code changes.
//!
//! # Lattice form (frenkel's model choices, not the papers')
//!
//! - The **grown set** is the origin conductor's cells plus every grown cell.
//!   Every conductor is pinned at its own voltage. The outer faces of the
//!   grid carry no flux, as in [`crate::numerics::stencil`].
//! - **[`Channel::Ideal`].** Grown cells are pinned at the origin's voltage.
//!   The dielectric is uniform: coefficient 1 on every free cell.
//! - **[`Channel::Finite`].** Grown cells are *free* cells with coefficient
//!   `ratio = sigma_ch / sigma_d`; dielectric cells keep coefficient 1. The
//!   solve is the steady conduction problem `div(sigma grad u) = 0`
//!   divided by `sigma_d`, so only the ratio enters the potential: it is
//!   scale invariant, and `E` scales with the bias alone. The absolute
//!   `sigma_ch` enters only the path resistance. The stencil's harmonic-mean
//!   face rule makes the face between a grown and a dielectric cell
//!   `2 ratio / (1 + ratio)`. At `ratio = 1` grown cells are electrically
//!   indistinguishable from the dielectric.
//! - A **candidate** is a free cell outside the grown set that shares a face
//!   with the grown set. Its field is the field in its own dielectric at
//!   that face, the stencil's face flux over the candidate's coefficient:
//!   `E_i = max_j w_ij |u_i - u_j| / h` over its face neighbours `j` in the
//!   grown set, with `w_ij = c_ij / c_i` the stencil's face coefficient over
//!   the candidate's (`c_i = 1`). To a pinned `j` (ideal mode, and the
//!   origin conductor in either mode) `w_ij = 1`, so `E_i = |u_i - v| / h`,
//!   slice 1's field; to a grown free `j` (finite mode)
//!   `w_ij = 2 ratio / (1 + ratio)`, which is 1 at `ratio = 1`. A candidate
//!   needs `E_i > E_cut`, the field cutoff below, so a cell whose field the
//!   solver cannot resolve never grows, whatever `eta`.
//!
//!   *Departure from the issue text.* Issue #178 wrote
//!   `E_i = max_j |u_i - u_j| / h` for both modes. With the stencil's
//!   harmonic-mean face, a high-ratio grown cell is equipotential up to its
//!   face, half a cell from the candidate, so `|u_i - u_j| / h` would report
//!   half the field at that face (on a line, as `ratio` grows,
//!   `1 / (2 (g - 1/2) h)` per volt against the face field
//!   `1 / ((g - 1/2) h)`, with `g` the centre distance in cells from the
//!   last grown cell to the counter-electrode). The face-flux form is the
//!   same definition as the ideal mode's, read through the same face rule.
//! - The weights are computed as `(E_i / E_max)^eta`, with `E_max` the largest
//!   candidate field, so a large `eta` cannot overflow. The weight of the
//!   strongest candidate is exactly 1, so the sum is at least 1.
//! - **Selection.** One uniform `u` on `[0, 1)` per step; the chosen cell is
//!   the first candidate, in ascending cell index, whose cumulative weight
//!   exceeds `u * sum`.
//! - **Parent.** A grown cell records as its parent the grown-set neighbour
//!   `j` whose `w_ij |u_i - u_j|` set its field, ties to the lowest cell
//!   index. The parents form a tree rooted on the origin conductor. Only the
//!   path resistance reads it.
//!
//! # Large-ratio limit (measured; not the ideal path)
//!
//! As `ratio` grows the finite-mode fields converge, about as `1 / ratio`,
//! but **not** to the ideal mode's. The ideal mode (slice 1, kept bit for
//! bit) holds the path's potential at the grown cells' *centres*, a full
//! cell from a candidate. The finite limit makes each grown cell
//! equipotential up to its *faces*, half a cell from a candidate: a channel
//! half a cell fatter and longer on every side. On a line of `len` cells
//! with `k` grown, the finite tip field per volt is exactly
//! `1 / (h ((len - 2 - k) + (1 + r) / (2 r) + k / r))` (series faces), whose
//! limit `1 / ((len - 1.5 - k) h)` differs from the ideal
//! `1 / ((len - 1 - k) h)` by the half cell. On the 15 x 15 test with a
//! 3-cell forced path the largest relative difference to the ideal fields
//! is 0.28 at `ratio` 1e4 and 1e6 (tip field higher, the cells beside the
//! origin lower), and it does not shrink with `ratio`. The issue expected
//! agreement; this is the measured result, with the unchanged stencil.
//!
//! **Conventions: what to compare with what.**
//!
//! - [`Channel::Ideal`] is the **reference convention**: slice 1, kept bit
//!   for bit, and the mode the fractal-dimension validation runs on.
//! - [`Channel::Finite`] at large ratio is **not** a refinement of ideal
//!   mode and must not be compared with it. Compare finite runs only with
//!   other finite runs. Expect the half-cell offset above: about 28% at the
//!   tip on the 15 x 15 test, smaller as `h / gap` shrinks.
//! - Finite mode itself **mixes the two conventions**. Conductors, the
//!   origin included, stay pinned at their cell centres, while high-ratio
//!   grown cells fill to their faces. The path resistance's `n_path + 1`
//!   count ("Path resistance") has the same root.
//! - **No paper read so far settles which convention is right.** Wiesmann
//!   and Zeller (1986) is **\[read\]** (in full for #683, 2026-12-03) and
//!   leaves the choice open: the paper works on lattice points and bonds
//!   rather than cell-centred volumes, and prescribes the potential
//!   `V_0 + F_s s` at every point of the grown structure (section II,
//!   pp. 1770–1771) instead of solving a finite-conductivity channel, so
//!   it does not say where a channel's equipotential sits relative to a
//!   lattice cell. Niemeyer, Pietronero and Wiesmann (1984) is now
//!   **\[read\]** (#702) and does not settle it either: its Eq. (3) is a
//!   bond weight between a lattice site of the pattern and an empty
//!   neighbour, and its Eqs. (4)–(5) solve for the site potentials, so it
//!   too works on lattice points and bonds, not on cell-centred volumes.
//!   Pietronero and Wiesmann (1984) and the Kupershtokh streamer-growth
//!   models stay **\[unchecked\]**.
//! - **Decision of 2026-11-07 (issue #187): keep the conventions as they
//!   are.** On the evidence available on that date no full text of a
//!   candidate source could be read. Revisited 2026-12-03 after the
//!   reading above: that source is silent on the convention, so the
//!   decision stands. Changing the conventions needs a stencil change or a
//!   break in slice 1's bit identity, and would move the `n_path + 1`
//!   count with it. See `docs/design/m7-growth.md` §4.
//!
//! # Field cutoff (a numerical choice, not physics)
//!
//! `E_i` is computed from the solver's potential, not the exact one, so a
//! raw `E_i > 0` lets rounding decide whether a cell at the origin's
//! potential grows. The case that matters is a screened pocket: a free cell
//! whose face neighbours are all in the grown set (a hole in a compact
//! cluster). In ideal mode its exact potential is `v_origin`, but the solve
//! leaves it a few ulps off (on a 7 x 7 grid, `E = 2.2e-7 V/m` at
//! `h = 1 nm`), and at `eta = 0` it would weigh as much as any other
//! candidate. A step therefore treats every field `E_i <= E_cut` as zero,
//! with
//!
//! `E_cut = c (tol beta + (k + 1) eps V_max) / (f h)`,
//!
//! where `tol` is [`Settings::tolerance`], `k` the iterations of this step's
//! solve, `eps` = [`f64::EPSILON`], `V_max = max |V|` over the conductors,
//! `beta = sqrt(sum_j (c_j s_j)^2)` with `s_j` the sum of the pinned voltages
//! on the faces of free cell `j` and `c_j` its coefficient, `f` the face
//! floor below, and `c` = [`CUTOFF_FACTOR`] = 16. In ideal mode every
//! `c_j = 1` and `f = 1`, which is slice 1's cutoff, bit for bit.
//!
//! **Derivation, ideal mode.** With coefficient 1 and no source the stencil
//! row of a free cell is `d_i u_i - sum_{free j} u_j / h^2 = b_i`, with
//! `d_i = m_i / h^2` (`m_i` in-grid faces) and `b_i = s_i / h^2`, so
//! `|b| = beta / h^2`. The solver stops when `|r| <= tol |b|`. For a
//! screened pocket every face is pinned at `v_origin`, so its row reads
//! `d_i (u_i - v_origin) = -r_i` and
//! `|u_i - v_origin| <= |r| / d_i <= tol beta`, independent of the grid and
//! of `h`. The second term bounds the rounding in forming `u_i`: each of the
//! `k` conjugate-gradient updates (and the final one) rounds once, by at most
//! `eps |u_i| <= eps V_max` in the standard model of floating-point
//! arithmetic (N. J. Higham, *Accuracy and Stability of Numerical
//! Algorithms*, 2nd ed. (SIAM, 2002), section 2.2 **\[textbook\]**; `|u_i|`
//! stays within the conductor voltages by the discrete maximum principle).
//! The factor `c = 16` covers what the two terms leave out: the gap between
//! the solver's recursively updated residual and the true `b - A u`, and
//! the constants of the rounding model. It lifts the cutoff about one decade
//! above the bound.
//!
//! **Re-derivation, finite mode (#178, option (a) of the issue).** Two
//! things change. First, a free cell's right-hand side is
//! `b_j = c_j s_j / h^2`, since the face to a pinned neighbour carries the
//! free cell's own coefficient; a grown cell next to a conductor carries
//! `c_j = ratio`, hence the weighted `beta`. Second, a pocket's faces to
//! grown cells are free-free faces with coefficient `2 ratio / (1 + ratio)`,
//! so the pocket's diagonal is only bounded below,
//! `d_i >= m_i f / h^2` with `f = min(1, 2 ratio / (1 + ratio))` (`f = 1`
//! for `ratio >= 1`). The pocket's row reads
//! `sum_j g_ij (u_i - u_j) = -r_i` (`g_ij` the face coefficients over
//! `h^2`, pinned `u_j` at their voltages), so the pocket's offset from the
//! `g`-weighted mean of its neighbours obeys
//! `|u_i - sum_j g_ij u_j / d_i| <= |r| / d_i <= tol beta / f`. When every
//! neighbour sits at one potential (a pocket in the origin conductor, or in
//! the ideal limit) that offset is the field times `h / w`, `w` the face
//! weight of the field in "Lattice form" (1 to a pinned neighbour, at most 2
//! to a grown one, which the factor `c` covers), and the cutoff is the bound
//! times `c`, plus the same rounding term. When the neighbours are
//! grown free cells at different potentials the pocket's field is small but
//! real, and the cutoff decides it the same stated way. The unit tests check
//! the bound on single-cell pockets at `ratio` 1, 10, 1e3 and 1e6.
//!
//! **What it costs.** A cell whose true potential differs from its
//! neighbours by no more than `c (tol beta + (k + 1) eps V_max) / f` is
//! dropped too. At the default `tol = 1e-12` that is about `1.6e-11 beta`.
//! For a general free cell the residual bounds the error only up to the
//! condition number of the operator, which is larger than 1, so the solver
//! does not resolve the sign of such a difference either. Decide it by the
//! cutoff, which is stated and deterministic, not by rounding. A coarser
//! `tol` raises the cutoff in proportion. A multi-cell enclosed pocket has
//! the same exact potential in ideal mode, but its error bound carries the
//! inverse of the pocket's own operator, so the guarantee above is stated
//! for single-cell pockets. Larger ones are covered only as far as the
//! factor `c` reaches. In finite mode the weighted `beta` is larger than the
//! ideal one by up to the factor `ratio` (the grown cells next to the origin
//! carry `ratio v_origin` in `b`): at `ratio = 1e6` the cutoff is about
//! `1e6` times the ideal one, a few `1e-5 V / h` per volt of bias on the
//! test grids. That is real loss of resolution, not caution: the solver's
//! stop is relative to that `|b|`, so dielectric potentials are resolved
//! only to `tol beta` as well. Candidate fields far above it are unaffected;
//! a pocket inside a high-ratio channel, whose true field falls as
//! `1 / ratio`, drops below it, which is the ideal limit's behaviour.
//!
//! # Conductivity-ratio ceiling (a numerical choice, not physics)
//!
//! Because the cutoff grows about linearly with `ratio`, a large enough
//! ratio drops real candidates, not only unresolved ones, and a run then
//! ends with an ordinary-looking [`StopReason::NoCandidate`]. Measured at
//! the default `tol = 1e-12` (Judge review of PR #186, `candidate_fields`
//! on forced paths and `run_with` on a radial grid):
//!
//! - up to `1e7` every candidate is kept on every test geometry;
//! - at `1e8` a plate origin on 61 x 61 loses 6 of 79 candidates (1.4% of
//!   the `eta = 1` weight);
//! - at `1e9` it loses 76 of 79 (83% of the weight);
//! - from `1e10` no candidate survives a forced path, and at `1e12` a radial
//!   run stops as `NoCandidate` after one cell, on every sample.
//!
//! The solver is not at fault: its stop is relative to a `|b|` about
//! `ratio` times the ideal one, so above about `1e-4 / tol` the dielectric
//! potentials really are unresolved. A breakdown channel against an
//! insulator has a physical ratio of `1e15` or more, so the failure would
//! be silent on physical input. [`Channel::Finite`] therefore refuses any
//! ratio above [`MAX_CONDUCTIVITY_RATIO`] = `1e6` with
//! [`DbmError::ConductivityRatioAboveCeiling`].
//!
//! - **Why `1e6`.** It is two decades below the first measured loss
//!   (`1e8`) and one below the last clean measurement (`1e7`).
//! - **Why nothing is lost.** The finite-mode fields have converged by
//!   then. On the 15 x 15 test with a 3-cell path, the largest relative
//!   difference between the fields at `1e4` and `1e6` is `1.18e-3`, about
//!   `1 / ratio` (test `large_ratio_fields_converge_and_their_offset_to_ideal_is_stated`).
//!   Above `1e6` the fields would move by about `1e-6` relative.
//! - **Use the ceiling for any larger physical ratio.** Pass
//!   `MAX_CONDUCTIVITY_RATIO` times `sigma_d` as the channel conductivity.
//!   The potentials and fields are those of the physical ratio to about
//!   `1e-6`. The path resistance is computed from the `sigma_ch` passed, so
//!   compute it from the physical `sigma_ch` yourself:
//!   `R_physical = R sigma_ch,passed / sigma_ch,physical`.
//! - **The bound is on `ratio tol`, not on `ratio` alone.** The cutoff is
//!   `tol` times a `|b|` that grows with `ratio`, so the onset is set by
//!   the product, and [`DbmSpec::solver`] is a public input. Measured at
//!   `ratio = 1e6` (Judge review of PR #186, 10-cell forced path from a
//!   plate origin on 61 x 61, 79 candidates at `tol = 1e-12`): `tol = 1e-10`
//!   (`ratio tol = 1e-4`) keeps 77, `1e-9` keeps 7, `1e-8` keeps none and a
//!   radial run still ends in `Contact` but along a different growth, and
//!   `1e-6` stops as `NoCandidate` after one cell. `ratio = 1e3` at
//!   `tol = 1e-6` (`ratio tol = 1e-3`) also keeps only 7. The onset is at
//!   `ratio tol` of about `1e-4` whatever the split. Finite mode therefore
//!   also refuses `ratio tol` above [`MAX_RATIO_TOLERANCE_PRODUCT`] = `1e-6`
//!   with [`DbmError::RatioToleranceProductAboveCeiling`], which carries the
//!   ratio and the tolerance. At the default `tol = 1e-12` that bound is the
//!   ratio ceiling `1e6` itself; at any tolerance it keeps the same two
//!   decades below the measured onset. The effective ratio ceiling is
//!   `min(1e6, 1e-6 / tol)`: lower the ratio (the fields at `1e4` differ
//!   from those at `1e6` by about `1e-3`) or tighten the tolerance.
//!   Ideal mode has no such check: at ratio 1 the cutoff stayed clean down
//!   to `tol = 1e-6`, and its `|b|` does not grow with any ratio.
//!
//! # Path resistance (a curator's definition, not from a paper)
//!
//! In finite mode a contact formed by grown cell `c` records the resistance
//!
//! `R = (n_path + 1) h / (sigma_ch h^2)`,
//!
//! with `n_path` the number of grown cells on the parent chain from `c` back
//! to the origin conductor, `c` included, and cross-section `h^2` also in
//! 2-D (`nz = 1`, a slab one cell thick). The `n_path + 1` faces are the
//! series faces of that chain in the stencil's own network: the face from
//! the origin conductor to the first grown cell, the `n_path - 1` faces
//! between grown cells, and the face from `c` to the conductor it touches.
//! The stencil gives a face between a free cell and a pinned conductor the
//! free cell's coefficient over the full centre distance `h`
//! ([`crate::numerics::stencil`]), and conductors are pinned at their cell
//! *centres*, so each of the two conductor faces is a full resistor
//! `h / (sigma_ch h^2)`, like a face between two grown cells (series
//! resistance, **\[textbook\]**). On a line there is no parallel path and
//! `R` is exactly the network resistance the engine solves; the test
//! `path_resistance_counts_the_faces_of_a_straight_path` checks it against an
//! independent stencil solve.
//!
//! *Departure from the issue text.* Issue #178 wrote
//! `R = n_path h / (sigma h^2)` and also required `R` to be an upper bound
//! on the network resistance. With conductors pinned at cell centres the
//! two contradict each other: `n_path` units omit the two conductor faces
//! and fall below the network's own series value (by half at
//! `n_path = 1`). The upper-bound requirement is kept and the count is
//! `n_path + 1`; this overrides the issue's literal formula (Judge review
//! of PR #186). `n_path` units would be the bound only for conductor
//! surfaces at cell faces, the other convention of "Large-ratio limit".
//!
//! `R` is the resistance of one tree path, **not** the network resistance
//! between the two conductors: by Rayleigh's monotonicity law (P. G. Doyle
//! and J. L. Snell, *Random Walks and Electric Networks* (Math. Assoc.
//! America, 1984), **\[textbook\]**, not re-read for this module) adding
//! the rest of the grown cluster and the dielectric in parallel to the
//! path's own faces can only lower the resistance, so `R` is an **upper
//! bound** on the resistance of the stencil's network (conductor surfaces
//! at cell centres). It is not a bound for a continuum geometry with
//! conductor surfaces at the cell faces. The definition is the issue
//! curator's (#178), with the count above. No published formula for this
//! quantity was found, so it is **\[unchecked\]** as to any paper. A
//! contact the origin conductor already has at step 0 has `n_path = 0` and
//! `R = 0`: a face between two pinned cells carries no stencil resistance.
//!
//! # Terminal charge and energy (ideal mode, definitions)
//!
//! With a permittivity `eps` set ([`DbmOptions::permittivity`]), each solve
//! of an ideal-mode run yields the terminal charge of conductor `k`,
//!
//! `Q_k = eps sum over faces (cell i in k, free neighbour j) of (u_i - u_j) h`,
//!
//! the flux of `eps grad u` through each face of area `h^2` at centre
//! distance `h`, with the stencil's face rule (coefficient 1, the free
//! cell's). The grown cells count as part of the origin conductor. A face
//! between two pinned cells is not in the solve and carries nothing. This
//! is Gauss's law on the lattice, **\[textbook\]** (J. D. Jackson,
//! *Classical Electrodynamics*, 3rd ed. (Wiley, 1999), section 1.11, not
//! re-read for this module). With no source and no-flux outer faces,
//! `sum_k Q_k = 0` up to the solver's residual. The energy is
//! `W = 1/2 sum_k V_k Q_k` (Jackson, section 1.11, **\[textbook\]**;
//! independent of the potential reference because `sum_k Q_k = 0`).
//!
//! In finite mode `Q_k` would be a steady terminal current, not a charge, so
//! charges, energy and their budgets are refused there with a typed error.
//!
//! # Blocks reused (`CLAUDE.md`, "a block is designed once")
//!
//! - The per-step solve is [`crate::numerics::stencil::solve`], warm-started
//!   from the previous step's potential (`docs/design/m7-growth.md`
//!   section 2). The finite channel is a coefficient vector on that same
//!   solver ("One owner", item 1). No growth-local solver exists, and
//!   [`crate::fieldmap`]'s conducting solve is not used.
//! - The draw of step `k` (counted from 0) is the first
//!   [`crate::rng::uniform`] of [`crate::rng::stream`]`(seed, sample, k)`
//!   (note section 3: address `(seed, sample, step)`, no generator state
//!   carried between steps). See [`run`] for the rule on sharing a
//!   `(seed, sample)` with another consumer.
//!
//! # Stopping
//!
//! At the start of each step, after that step's solve:
//! [`StopReason::ChargeBudget`] when `|Q_origin|` reaches the charge budget,
//! then [`StopReason::EnergyBudget`] when `W` reaches the energy budget,
//! then [`StopReason::NoCandidate`] when no candidate qualifies. After each
//! step, in this order: [`StopReason::Contact`] when the new cell shares a
//! face with a conductor of the stop set, [`StopReason::StepLimit`] when
//! `max_steps` cells have grown. A contact on the step that also reaches
//! `max_steps` reports `Contact`. The state after the last permitted cell
//! is not solved, so a budget crossed only by that cell reports
//! `StepLimit`. The budget rule (when it is evaluated, `|Q_origin|` and `W`
//! as the measures) is the issue curator's choice (#178); the "stop at a set
//! charge or energy" criterion comes from the M7 tracker (#59), not from a
//! paper.
//!
//! # Determinism
//!
//! A run is single-threaded and a pure function of
//! `(seed, sample, spec, options)`: the stencil solver runs sequentially in
//! a fixed order, every post-processing sum runs in cell-index order, and
//! every draw is addressed by its step. Parallelism across samples (through
//! [`crate::rng::run_samples`]) therefore gives bit-identical records on any
//! thread count.

use std::fmt;

use crate::numerics::stencil::{self, Grid, Problem, Settings, StencilError};
use crate::parameter::{unit, Parameter, UnitMismatch};
use crate::rng;

/// The largest conductivity ratio `sigma_ch / sigma_d` that
/// [`Channel::Finite`] accepts: `1e6`. A numerical ceiling, not physics
/// (module documentation, "Conductivity-ratio ceiling"). Above it a run is
/// refused with [`DbmError::ConductivityRatioAboveCeiling`]. For any larger
/// physical ratio (a breakdown channel against an insulator is `1e15` or
/// more) pass this ceiling: the finite-mode fields differ by `1.18e-3`
/// between ratios `1e4` and `1e6` on the convergence test and change about
/// as `1 / ratio` beyond. The check allows `4 eps` relative slack, so a
/// channel conductivity of `MAX_CONDUCTIVITY_RATIO * sigma_d` always passes
/// whatever the rounding of `sigma_ch / sigma_d`.
pub const MAX_CONDUCTIVITY_RATIO: f64 = 1e6;

/// The largest product `ratio * tol` of the conductivity ratio
/// `sigma_ch / sigma_d` and [`Settings::tolerance`] that
/// [`Channel::Finite`] accepts: `1e-6`. A numerical bound, not physics
/// (module documentation, "Conductivity-ratio ceiling"): the field cutoff
/// scales with the product, and real candidates are first lost at about
/// `1e-4`. Above it a run is refused with
/// [`DbmError::RatioToleranceProductAboveCeiling`]. At the default
/// `tol = 1e-12` it equals [`MAX_CONDUCTIVITY_RATIO`]. The check allows
/// `8 eps` relative slack for the rounding of the ratio and of the product.
pub const MAX_RATIO_TOLERANCE_PRODUCT: f64 = 1e-6;

/// Why a growth run was refused or failed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DbmError {
    /// The grid has more cells than a `u32` cell index holds.
    GridTooLarge {
        /// The number of cells.
        cells: usize,
    },
    /// A conductor has no cell.
    EmptyConductor {
        /// The conductor.
        conductor: usize,
    },
    /// A conductor names a cell outside the grid.
    CellOutsideGrid {
        /// The conductor.
        conductor: usize,
        /// The cell index.
        cell: u32,
    },
    /// Two conductors claim the same cell.
    OverlappingConductors {
        /// The shared cell.
        cell: u32,
        /// The first conductor that names it.
        first: usize,
        /// The second conductor that names it.
        second: usize,
    },
    /// The origin index names no conductor.
    OriginNotConductor {
        /// The origin index given.
        origin: usize,
        /// The number of conductors.
        conductors: usize,
    },
    /// A stop-set entry names no conductor, or names the origin (whose
    /// neighbours every step touches).
    InvalidStopConductor {
        /// The entry.
        conductor: usize,
    },
    /// `eta` is negative (or not a number).
    InvalidEta(f64),
    /// The threshold field is negative.
    NegativeThreshold(f64),
    /// `max_steps` is zero.
    ZeroMaxSteps,
    /// A [`Parameter`] carries the wrong unit label.
    WrongUnit(UnitMismatch),
    /// The per-step stencil solve failed.
    Stencil(StencilError),
    /// A channel or dielectric conductivity is not positive and finite.
    InvalidConductivity(f64),
    /// The ratio `sigma_ch / sigma_d` overflows or underflows (it must be
    /// positive and finite).
    ConductivityRatioOutOfRange(f64),
    /// The ratio `sigma_ch / sigma_d` is above [`MAX_CONDUCTIVITY_RATIO`],
    /// where the field cutoff would silently drop real candidates (module
    /// documentation, "Conductivity-ratio ceiling"). Pass the ceiling for
    /// any larger physical ratio.
    ConductivityRatioAboveCeiling(f64),
    /// The product of the ratio `sigma_ch / sigma_d` and the solver's
    /// [`Settings::tolerance`] is above [`MAX_RATIO_TOLERANCE_PRODUCT`],
    /// where the field cutoff would silently drop real candidates (module
    /// documentation, "Conductivity-ratio ceiling"). Lower the ratio to at
    /// most `MAX_RATIO_TOLERANCE_PRODUCT / tolerance` or tighten the
    /// tolerance.
    RatioToleranceProductAboveCeiling {
        /// The conductivity ratio.
        ratio: f64,
        /// The solver tolerance.
        tolerance: f64,
    },
    /// The permittivity is not positive and finite.
    NonPositivePermittivity(f64),
    /// A charge or energy budget is not positive and finite.
    NonPositiveBudget(f64),
    /// A charge or energy budget was set with [`Channel::Finite`], where the
    /// terminal flux is a current, not a charge.
    BudgetNeedsIdealPath,
    /// A charge or energy budget was set without a permittivity.
    BudgetNeedsPermittivity,
    /// A permittivity was set with [`Channel::Finite`] (terminal charge is
    /// defined in ideal mode only).
    PermittivityNeedsIdealPath,
    /// A grown set given to [`candidate_fields`] names a cell outside the
    /// grid, in a conductor or twice, or a cell not face-connected to the
    /// origin through the set.
    InvalidGrownSet {
        /// The first offending cell, in the order given.
        cell: u32,
    },
    /// [`DbmOptions::floating`] names the origin or no conductor.
    InvalidFloatingConductor {
        /// The conductor named.
        conductor: usize,
    },
    /// [`DbmOptions::floating`] needs [`Channel::Ideal`].
    FloatingNeedsIdealPath,
    /// A floating conductor with a non-zero net charge needs a permittivity
    /// (the charge is in coulombs).
    FloatingChargeNeedsPermittivity,
    /// The net charge of the floating conductor is not finite.
    NonFiniteFloatingCharge(f64),
}

impl fmt::Display for DbmError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::GridTooLarge { cells } => {
                write!(f, "grid has {cells} cells, more than a u32 index holds")
            }
            Self::EmptyConductor { conductor } => write!(f, "conductor {conductor} has no cell"),
            Self::CellOutsideGrid { conductor, cell } => {
                write!(
                    f,
                    "conductor {conductor} names cell {cell} outside the grid"
                )
            }
            Self::OverlappingConductors {
                cell,
                first,
                second,
            } => write!(f, "conductors {first} and {second} both claim cell {cell}"),
            Self::OriginNotConductor { origin, conductors } => write!(
                f,
                "origin {origin} names no conductor (there are {conductors})"
            ),
            Self::InvalidStopConductor { conductor } => write!(
                f,
                "stop-set entry {conductor} is not a conductor other than the origin"
            ),
            Self::InvalidEta(eta) => write!(f, "eta = {eta} must be finite and non-negative"),
            Self::NegativeThreshold(e) => write!(f, "threshold field {e} V/m is negative"),
            Self::ZeroMaxSteps => f.write_str("max_steps must be at least 1"),
            Self::WrongUnit(m) => write!(
                f,
                "{}: unit is \"{}\", expected \"{}\"",
                m.name, m.found, m.expected
            ),
            Self::Stencil(e) => write!(f, "field solve: {e}"),
            Self::InvalidConductivity(s) => {
                write!(f, "conductivity {s} S/m must be positive and finite")
            }
            Self::ConductivityRatioOutOfRange(r) => write!(
                f,
                "conductivity ratio {r} must be positive and finite"
            ),
            Self::ConductivityRatioAboveCeiling(r) => write!(
                f,
                "conductivity ratio {r} is above the ceiling {MAX_CONDUCTIVITY_RATIO}; \
                 pass the ceiling for any larger physical ratio"
            ),
            Self::RatioToleranceProductAboveCeiling { ratio, tolerance } => write!(
                f,
                "conductivity ratio {ratio} times solver tolerance {tolerance} is above \
                 {MAX_RATIO_TOLERANCE_PRODUCT}: at this tolerance the ratio may be at most \
                 {}; lower the ratio or tighten the tolerance",
                MAX_RATIO_TOLERANCE_PRODUCT / tolerance
            ),
            Self::NonPositivePermittivity(e) => {
                write!(f, "permittivity {e} F/m must be positive and finite")
            }
            Self::NonPositiveBudget(b) => write!(f, "budget {b} must be positive and finite"),
            Self::BudgetNeedsIdealPath => {
                f.write_str("a charge or energy budget needs Channel::Ideal")
            }
            Self::BudgetNeedsPermittivity => {
                f.write_str("a charge or energy budget needs a permittivity")
            }
            Self::PermittivityNeedsIdealPath => {
                f.write_str("terminal charge (permittivity) needs Channel::Ideal")
            }
            Self::InvalidFloatingConductor { conductor } => write!(
                f,
                "floating conductor {conductor} is not a conductor other than the origin"
            ),
            Self::FloatingNeedsIdealPath => {
                f.write_str("a floating conductor needs Channel::Ideal")
            }
            Self::FloatingChargeNeedsPermittivity => {
                f.write_str("a non-zero floating charge needs a permittivity")
            }
            Self::NonFiniteFloatingCharge(q) => {
                write!(f, "floating charge {q} C is not finite")
            }
            Self::InvalidGrownSet { cell } => write!(
                f,
                "grown cell {cell} is outside the grid, in a conductor, repeated or not connected to the origin"
            ),
        }
    }
}

impl std::error::Error for DbmError {}

impl From<UnitMismatch> for DbmError {
    fn from(m: UnitMismatch) -> Self {
        Self::WrongUnit(m)
    }
}

impl From<StencilError> for DbmError {
    fn from(e: StencilError) -> Self {
        Self::Stencil(e)
    }
}

/// A set of cells held at one voltage (an electrode).
#[derive(Debug, Clone, PartialEq)]
pub struct Conductor {
    /// Cell indices `x + nx (y + ny z)` of the grid. Repeats are allowed.
    pub cells: Vec<u32>,
    /// The voltage, unit [`unit::VOLTAGE`].
    pub voltage: Parameter,
}

/// Which conductors end the run when the path touches them.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum StopSet {
    /// Every conductor except the origin.
    #[default]
    AllButOrigin,
    /// Only these conductors (indices into [`DbmSpec::conductors`]); the
    /// origin must not be among them. An empty list never stops on contact.
    Only(Vec<usize>),
}

/// The inputs of one growth run, apart from `(seed, sample)` and the
/// slice-2 [`DbmOptions`].
#[derive(Debug, Clone, PartialEq)]
pub struct DbmSpec {
    /// The cell grid; its spacing `h` (m) turns potential differences into
    /// fields. A 2-D run uses `nz = 1`.
    pub grid: Grid,
    /// The conductors, pairwise disjoint.
    pub conductors: Vec<Conductor>,
    /// The conductor the path grows from (index into `conductors`).
    pub origin: usize,
    /// The growth exponent `eta >= 0`, unit [`unit::DIMENSIONLESS`]. No default.
    pub eta: Parameter,
    /// The threshold field `E_c >= 0`, unit [`unit::FIELD`], or `None` for no
    /// threshold. No default.
    pub threshold: Option<Parameter>,
    /// The step limit, at least 1. No default.
    pub max_steps: u32,
    /// The conductors whose contact ends the run.
    pub stop_on: StopSet,
    /// The stencil solver's stopping rule for each per-step solve.
    pub solver: Settings,
}

/// How the grown path conducts (module documentation, "Lattice form").
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Channel {
    /// Grown cells are pinned at the origin's voltage (slice 1).
    #[default]
    Ideal,
    /// Grown cells are free cells of conductivity `channel` in a dielectric
    /// of conductivity `dielectric`, both unit [`unit::ELECTRICAL_CONDUCTIVITY`],
    /// positive and finite, with ratio at most [`MAX_CONDUCTIVITY_RATIO`]
    /// and ratio times [`Settings::tolerance`] at most
    /// [`MAX_RATIO_TOLERANCE_PRODUCT`].
    /// No default for either.
    ///
    /// Not a refinement of [`Channel::Ideal`]: at large ratio it converges
    /// to a different convention, a half cell away (module documentation,
    /// "Large-ratio limit"). Compare finite runs only with finite runs.
    Finite {
        /// The channel conductivity `sigma_ch`.
        channel: Parameter,
        /// The dielectric conductivity `sigma_d`.
        dielectric: Parameter,
    },
}

/// Charge and energy limits of an ideal-mode run (module documentation,
/// "Stopping"). Each is positive and finite when set; `None` is no limit.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Budget {
    /// The limit on `|Q_origin|`, unit [`unit::CHARGE`].
    pub charge: Option<Parameter>,
    /// The limit on `W`, unit [`unit::ENERGY`].
    pub energy: Option<Parameter>,
}

/// The slice-2 inputs of a run. The default (an ideal path, no budget, no
/// permittivity) is slice 1, and [`run`] uses it.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct DbmOptions {
    /// How the grown path conducts.
    pub channel: Channel,
    /// Charge and energy limits; they need [`Channel::Ideal`] and a
    /// permittivity.
    pub budget: Budget,
    /// The permittivity `eps`, unit [`unit::PERMITTIVITY`], positive and
    /// finite, or `None`. When set (ideal mode only) the record carries the
    /// terminal charges and the energy.
    pub permittivity: Option<Parameter>,
    /// A conductor left floating, or `None` (module documentation, "Floating
    /// conductor"). Needs [`Channel::Ideal`].
    pub floating: Option<Floating>,
}

/// A floating conductor (issue #365): held at the common potential that
/// gives it a net charge, instead of a fixed voltage.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Floating {
    /// Index into [`DbmSpec::conductors`]; not the origin. The `voltage` of
    /// that conductor is not read.
    pub conductor: usize,
    /// The net charge `Q_F` (C), unit [`unit::CHARGE`]; zero for an isolated
    /// conductor. A non-zero value needs a permittivity in the options.
    pub charge: Parameter,
}

/// Why a run ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StopReason {
    /// The path touched a conductor of the stop set.
    Contact,
    /// `max_steps` cells grew without a contact in the stop set.
    StepLimit,
    /// No candidate cell had a field above the cutoff `E_cut` (module
    /// documentation, "Field cutoff") and at or above the threshold.
    NoCandidate,
    /// `|Q_origin|` reached the charge budget.
    ChargeBudget,
    /// The energy `W` reached the energy budget.
    EnergyBudget,
}

/// A conductor the path touched, and the step it was first touched.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Contact {
    /// Index into [`DbmSpec::conductors`].
    pub conductor: u32,
    /// The number of grown cells when the contact formed: 1 for the first
    /// grown cell, 0 if the origin conductor already touches it.
    pub step: u32,
}

/// The record of one run.
#[derive(Debug, Clone, PartialEq)]
pub struct DbmRecord {
    /// Why the run ended.
    pub stop: StopReason,
    /// The number of cells grown.
    pub steps: u32,
    /// The grown cells, in the order added.
    pub grown: Vec<u32>,
    /// The field `E` (V/m) of the chosen cell at each step, aligned with
    /// `grown`.
    pub chosen_field: Vec<f64>,
    /// Every conductor touched, with the step it was first touched, ordered
    /// by `(step, conductor)`. Conductors outside the stop set appear too.
    pub contacts: Vec<Contact>,
    /// `(conductor, R in ohm)` for every contact, aligned with `contacts`,
    /// in finite mode: `(n_path + 1) h / (sigma_ch h^2)` (module
    /// documentation, "Path resistance": an upper bound on the stencil
    /// network's resistance, not that resistance). Empty in ideal mode.
    pub path_resistance: Vec<(u32, f64)>,
    /// The terminal charge `Q_k` (C) of every conductor, indexed like
    /// [`DbmSpec::conductors`], from the run's last solve. Empty unless the
    /// run is in ideal mode with a permittivity and at least one solve ran.
    pub terminal_charge: Vec<f64>,
    /// The energy `W` (J) from the run's last solve; `None` exactly when
    /// `terminal_charge` is empty.
    pub energy: Option<f64>,
}

/// The channel mode, checked.
#[derive(Clone, Copy)]
enum Mode {
    Ideal,
    Finite { ratio: f64, sigma: f64 },
}

/// The checked spec and options, as the loop uses them.
struct Checked {
    owner: Vec<Option<usize>>,
    voltages: Vec<f64>,
    stops: Vec<bool>,
    eta: f64,
    threshold: Option<f64>,
    mode: Mode,
    permittivity: Option<f64>,
    charge_budget: Option<f64>,
    energy_budget: Option<f64>,
    floating: Option<FloatingChecked>,
}

/// The floating conductor, checked.
struct FloatingChecked {
    conductor: usize,
    cells: Vec<usize>,
    /// The net charge in the stencil's unit (`h` times volts; coulombs over
    /// the permittivity).
    charge: f64,
}

fn check(spec: &DbmSpec, options: &DbmOptions) -> Result<Checked, DbmError> {
    let n = spec.grid.cell_count();
    if u32::try_from(n).is_err() {
        return Err(DbmError::GridTooLarge { cells: n });
    }
    let count = spec.conductors.len();
    if spec.origin >= count {
        return Err(DbmError::OriginNotConductor {
            origin: spec.origin,
            conductors: count,
        });
    }
    let mut owner: Vec<Option<usize>> = vec![None; n];
    let mut voltages = Vec::with_capacity(count);
    for (k, c) in spec.conductors.iter().enumerate() {
        if c.cells.is_empty() {
            return Err(DbmError::EmptyConductor { conductor: k });
        }
        for &cell in &c.cells {
            let i = cell as usize;
            if i >= n {
                return Err(DbmError::CellOutsideGrid { conductor: k, cell });
            }
            match owner[i] {
                Some(first) if first != k => {
                    return Err(DbmError::OverlappingConductors {
                        cell,
                        first,
                        second: k,
                    })
                }
                _ => owner[i] = Some(k),
            }
        }
        voltages.push(c.voltage.expect_unit("conductor voltage", unit::VOLTAGE)?);
    }
    let stops = match &spec.stop_on {
        StopSet::AllButOrigin => (0..count).map(|k| k != spec.origin).collect(),
        StopSet::Only(list) => {
            let mut stops = vec![false; count];
            for &k in list {
                if k >= count || k == spec.origin {
                    return Err(DbmError::InvalidStopConductor { conductor: k });
                }
                stops[k] = true;
            }
            stops
        }
    };
    let eta = spec.eta.expect_unit("eta", unit::DIMENSIONLESS)?;
    if !(eta.is_finite() && eta >= 0.0) {
        return Err(DbmError::InvalidEta(eta));
    }
    let threshold = match spec.threshold {
        None => None,
        Some(p) => {
            let e = p.expect_unit("threshold field", unit::FIELD)?;
            if e < 0.0 {
                return Err(DbmError::NegativeThreshold(e));
            }
            Some(e)
        }
    };
    if spec.max_steps == 0 {
        return Err(DbmError::ZeroMaxSteps);
    }

    let mode = match options.channel {
        Channel::Ideal => Mode::Ideal,
        Channel::Finite {
            channel,
            dielectric,
        } => {
            let sigma =
                channel.expect_unit("channel conductivity", unit::ELECTRICAL_CONDUCTIVITY)?;
            let sigma_d =
                dielectric.expect_unit("dielectric conductivity", unit::ELECTRICAL_CONDUCTIVITY)?;
            for s in [sigma, sigma_d] {
                if !(s.is_finite() && s > 0.0) {
                    return Err(DbmError::InvalidConductivity(s));
                }
            }
            let ratio = sigma / sigma_d;
            if !(ratio.is_finite() && ratio > 0.0) {
                return Err(DbmError::ConductivityRatioOutOfRange(ratio));
            }
            // 4 eps: the rounding of (ceiling * sigma_d) / sigma_d.
            if ratio > MAX_CONDUCTIVITY_RATIO * (1.0 + 4.0 * f64::EPSILON) {
                return Err(DbmError::ConductivityRatioAboveCeiling(ratio));
            }
            // 8 eps: the rounding of the ratio and of the product.
            let tolerance = spec.solver.tolerance;
            if ratio * tolerance > MAX_RATIO_TOLERANCE_PRODUCT * (1.0 + 8.0 * f64::EPSILON) {
                return Err(DbmError::RatioToleranceProductAboveCeiling { ratio, tolerance });
            }
            Mode::Finite { ratio, sigma }
        }
    };
    let permittivity = match options.permittivity {
        None => None,
        Some(p) => {
            let e = p.expect_unit("permittivity", unit::PERMITTIVITY)?;
            if !(e.is_finite() && e > 0.0) {
                return Err(DbmError::NonPositivePermittivity(e));
            }
            Some(e)
        }
    };
    let budget = |p: Option<Parameter>, name, unit| -> Result<Option<f64>, DbmError> {
        match p {
            None => Ok(None),
            Some(p) => {
                let b = p.expect_unit(name, unit)?;
                if b.is_finite() && b > 0.0 {
                    Ok(Some(b))
                } else {
                    Err(DbmError::NonPositiveBudget(b))
                }
            }
        }
    };
    let charge_budget = budget(options.budget.charge, "charge budget", unit::CHARGE)?;
    let energy_budget = budget(options.budget.energy, "energy budget", unit::ENERGY)?;
    let any_budget = charge_budget.is_some() || energy_budget.is_some();
    if let Mode::Finite { .. } = mode {
        if any_budget {
            return Err(DbmError::BudgetNeedsIdealPath);
        }
        if permittivity.is_some() {
            return Err(DbmError::PermittivityNeedsIdealPath);
        }
    }
    if any_budget && permittivity.is_none() {
        return Err(DbmError::BudgetNeedsPermittivity);
    }
    let floating = match options.floating {
        None => None,
        Some(f) => {
            if f.conductor >= count || f.conductor == spec.origin {
                return Err(DbmError::InvalidFloatingConductor {
                    conductor: f.conductor,
                });
            }
            if let Mode::Finite { .. } = mode {
                return Err(DbmError::FloatingNeedsIdealPath);
            }
            let q = f.charge.expect_unit("floating charge", unit::CHARGE)?;
            if !q.is_finite() {
                return Err(DbmError::NonFiniteFloatingCharge(q));
            }
            let charge = match permittivity {
                Some(eps) => q / eps,
                None if q == 0.0 => 0.0,
                None => return Err(DbmError::FloatingChargeNeedsPermittivity),
            };
            let cells: Vec<usize> = (0..n).filter(|&i| owner[i] == Some(f.conductor)).collect();
            Some(FloatingChecked {
                conductor: f.conductor,
                cells,
                charge,
            })
        }
    };
    Ok(Checked {
        floating,
        owner,
        voltages,
        stops,
        eta,
        threshold,
        mode,
        permittivity,
        charge_budget,
        energy_budget,
    })
}

/// Records first contacts of `cell`'s face neighbours with conductors other
/// than the origin; returns whether one of them is in the stop set.
fn touch(
    grid: &Grid,
    checked: &Checked,
    origin: usize,
    cell: usize,
    step: u32,
    first_touch: &mut [bool],
    contacts: &mut Vec<Contact>,
) -> bool {
    let start = contacts.len();
    let mut stop = false;
    for j in grid.neighbours(cell) {
        if let Some(k) = checked.owner[j] {
            if k != origin && !first_touch[k] {
                first_touch[k] = true;
                stop |= checked.stops[k];
                contacts.push(Contact {
                    // k < conductor count <= cell count <= u32::MAX (checked).
                    conductor: k as u32,
                    step,
                });
            }
        }
    }
    contacts[start..].sort_by_key(|c| c.conductor);
    stop
}

/// The safety factor `c` of the field cutoff (module documentation, "Field
/// cutoff"). A numerical choice, not physics.
pub const CUTOFF_FACTOR: f64 = 16.0;

/// The field cutoff `E_cut = c (tol beta + (k + 1) eps V_max) / (f h)` of
/// one step (module documentation, "Field cutoff"), with
/// `beta = sqrt(sum_j (c_j sum_{pinned faces of j} V)^2)` over the free
/// cells `j`, summed sequentially in cell-index order, and `f` the face
/// floor. With every `c_j = 1` and `f = 1` each operation is exact in the
/// extra factors, so the result is slice 1's bit for bit.
fn field_cutoff(
    grid: &Grid,
    pinned: &[Option<f64>],
    coefficient: &[f64],
    face_floor: f64,
    v_max: f64,
    tolerance: f64,
    iterations: usize,
) -> f64 {
    let mut beta2 = 0.0_f64;
    for (j, p) in pinned.iter().enumerate() {
        if p.is_some() {
            continue;
        }
        let mut s = 0.0_f64;
        for k in grid.neighbours(j) {
            if let Some(v) = pinned[k] {
                s += v;
            }
        }
        let s = coefficient[j] * s;
        beta2 += s * s;
    }
    let rounding = (iterations as f64 + 1.0) * f64::EPSILON * v_max;
    CUTOFF_FACTOR * (tolerance * beta2.sqrt() + rounding) / (face_floor * grid.spacing())
}

/// `min(1, 2 ratio / (1 + ratio))`: the smallest face coefficient a pocket
/// can have to a grown or pinned neighbour (1 in ideal mode).
fn face_floor(mode: Mode) -> f64 {
    match mode {
        Mode::Ideal => 1.0,
        Mode::Finite { ratio, .. } => (2.0 * ratio / (1.0 + ratio)).min(1.0),
    }
}

/// No parent recorded.
const NO_PARENT: usize = usize::MAX;

/// The growing state: pinned set, grown set, coefficients and parents.
struct Lattice {
    pinned: Vec<Option<f64>>,
    in_path: Vec<bool>,
    coefficient: Vec<f64>,
    source: Vec<f64>,
    parent: Vec<usize>,
}

impl Lattice {
    fn new(checked: &Checked, origin: usize) -> Self {
        let n = checked.owner.len();
        Self {
            pinned: checked
                .owner
                .iter()
                .map(|o| o.map(|k| checked.voltages[k]))
                .collect(),
            // In the grown set: the origin's cells and every grown cell.
            in_path: checked.owner.iter().map(|&o| o == Some(origin)).collect(),
            coefficient: vec![1.0; n],
            source: vec![0.0; n],
            parent: vec![NO_PARENT; n],
        }
    }

    /// Adds `cell` to the grown set.
    fn grow(&mut self, cell: usize, parent: usize, mode: Mode, v_origin: f64) {
        match mode {
            Mode::Ideal => self.pinned[cell] = Some(v_origin),
            Mode::Finite { ratio, .. } => self.coefficient[cell] = ratio,
        }
        self.in_path[cell] = true;
        self.parent[cell] = parent;
    }

    /// The number of grown cells on the parent chain from grown cell `cell`
    /// back to the origin conductor, `cell` included.
    fn n_path(&self, owner: &[Option<usize>], cell: usize) -> u32 {
        let mut count = 0_u32;
        let mut c = cell;
        // Each parent was in the grown set before its child, so the chain
        // ends on an origin-conductor cell.
        while owner[c].is_none() {
            count += 1;
            c = self.parent[c];
        }
        count
    }
}

/// One candidate: its cell, field and parent.
#[derive(Clone, Copy)]
struct Candidate {
    cell: usize,
    field: f64,
    parent: usize,
}

/// The solved potential of one step and its largest candidate field.
struct Scored {
    potential: Vec<f64>,
    e_max: f64,
    /// The solved potential of the floating conductor, if any.
    floating_potential: Option<f64>,
}

/// Solves the potential of the current state and fills `candidates` with
/// the cells above the cutoff and the threshold, in ascending cell index.
fn score(
    grid: &Grid,
    checked: &Checked,
    lattice: &Lattice,
    initial: Option<&[f64]>,
    settings: Settings,
    candidates: &mut Vec<Candidate>,
) -> Result<Scored, DbmError> {
    let n = grid.cell_count();
    let h = grid.spacing();
    let v_max = checked.voltages.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let problem = Problem {
        coefficient: &lattice.coefficient,
        shift: None,
        source: &lattice.source,
        pinned: &lattice.pinned,
    };
    let mut v_max = v_max;
    let mut cutoff_pinned: Option<Vec<Option<f64>>> = None;
    let (solution, floating_potential) = match &checked.floating {
        None => (stencil::solve(grid, &problem, initial, settings)?, None),
        Some(f) => {
            let sol =
                stencil::solve_floating(grid, &problem, &f.cells, f.charge, initial, settings)?;
            // The cutoff reads the pinned values: the floating cells hold
            // the solved potential, not the placeholder.
            let mut pinned = lattice.pinned.clone();
            for &c in &f.cells {
                pinned[c] = Some(sol.potential);
            }
            cutoff_pinned = Some(pinned);
            v_max = v_max.max(sol.potential.abs());
            (sol.solution, Some(sol.potential))
        }
    };
    let e_cut = field_cutoff(
        grid,
        cutoff_pinned.as_deref().unwrap_or(&lattice.pinned),
        &lattice.coefficient,
        face_floor(checked.mode),
        v_max,
        settings.tolerance,
        solution.iterations,
    );
    let u = solution.values;

    candidates.clear();
    let mut e_max = 0.0_f64;
    for i in 0..n {
        if lattice.pinned[i].is_some() || lattice.in_path[i] {
            continue;
        }
        let mut e = None::<f64>;
        let mut parent = NO_PARENT;
        for j in grid.neighbours(i) {
            if lattice.in_path[j] {
                let ej = match checked.mode {
                    Mode::Ideal => (u[i] - u[j]).abs() / h,
                    // The stencil's face coefficient over the candidate's
                    // own (1): 2 c_j / (1 + c_j) to a grown free cell, 1 to
                    // a pinned one.
                    Mode::Finite { .. } => {
                        let w = if lattice.pinned[j].is_some() {
                            1.0
                        } else {
                            let cj = lattice.coefficient[j];
                            2.0 * cj / (1.0 + cj)
                        };
                        w * (u[i] - u[j]).abs() / h
                    }
                };
                match e {
                    None => {
                        e = Some(ej);
                        parent = j;
                    }
                    Some(m) => {
                        if ej > m || (ej == m && j < parent) {
                            parent = j;
                        }
                        e = Some(m.max(ej));
                    }
                }
            }
        }
        let Some(e) = e else { continue };
        if e > e_cut && checked.threshold.is_none_or(|ec| e >= ec) {
            e_max = e_max.max(e);
            candidates.push(Candidate {
                cell: i,
                field: e,
                parent,
            });
        }
    }
    Ok(Scored {
        potential: u,
        e_max,
        floating_potential,
    })
}

/// The terminal charges `Q_k` (module documentation, "Terminal charge and
/// energy") of an ideal-mode state, summed in cell-index order, and the
/// energy `W = 1/2 sum_k V_k Q_k`.
fn terminal_charges(
    grid: &Grid,
    checked: &Checked,
    lattice: &Lattice,
    origin: usize,
    u: &[f64],
    voltages: &[f64],
    eps: f64,
) -> (Vec<f64>, f64) {
    let mut q = vec![0.0_f64; checked.voltages.len()];
    for i in 0..grid.cell_count() {
        if lattice.pinned[i].is_none() {
            continue;
        }
        let k = if lattice.in_path[i] {
            origin
        } else {
            checked.owner[i].expect("an ideal-mode pinned cell is grown or in a conductor")
        };
        for j in grid.neighbours(i) {
            if lattice.pinned[j].is_none() {
                q[k] += u[i] - u[j];
            }
        }
    }
    let scale = eps * grid.spacing();
    for qk in &mut q {
        *qk *= scale;
    }
    let w = 0.5 * voltages.iter().zip(&q).map(|(v, qk)| v * qk).sum::<f64>();
    (q, w)
}

/// The path resistance `(n_path + 1) h / (sigma_ch h^2)` of a contact
/// formed through `n_path >= 1` grown cells, and 0 for a contact the origin
/// has at step 0 (`n_path = 0`; module documentation, "Path resistance").
fn path_resistance(n_path: u32, h: f64, sigma: f64) -> f64 {
    if n_path == 0 {
        return 0.0;
    }
    (f64::from(n_path) + 1.0) * h / (sigma * h * h)
}

/// One DBM growth run with the slice-1 defaults: an ideal path, no budget,
/// no permittivity. Equal to [`run_with`] with [`DbmOptions::default`].
///
/// See the module documentation for the model, the stopping rules and the
/// record. Step `k` (counted from 0) draws the first uniform of
/// `rng::stream(seed, sample, k)`.
///
/// **Sharing a `(seed, sample)`.** Streams carry no purpose field
/// (`crate::rng`), so a run draws the same numbers as any other consumer of
/// `(seed, sample, k)`. In particular [`crate::percolation::DefectOrder`]
/// draws `(seed, sample, i)`, and [`crate::integrator::variate`] draws
/// `(seed, sample, cell)`: a caller that also generates defects or
/// per-cell variates for the same sample must pass a distinct growth seed.
///
/// # Errors
///
/// A [`DbmError`] for an invalid spec (overlapping conductors, an origin or
/// stop entry that names no conductor, an empty conductor, a cell outside
/// the grid, a negative `eta` or threshold, a wrong unit, `max_steps = 0`),
/// and [`DbmError::Stencil`] if a per-step solve fails.
pub fn run(spec: &DbmSpec, seed: u64, sample: u32) -> Result<DbmRecord, DbmError> {
    run_with(spec, &DbmOptions::default(), seed, sample)
}

/// One DBM growth run: a pure function of `(seed, sample, spec, options)`.
///
/// As [`run`], with the channel mode, budgets and permittivity of
/// `options` (module documentation, "Lattice form", "Path resistance",
/// "Terminal charge and energy" and "Stopping").
///
/// # Errors
///
/// Those of [`run`], and for `options`: a wrong unit label,
/// [`DbmError::InvalidConductivity`],
/// [`DbmError::ConductivityRatioOutOfRange`],
/// [`DbmError::ConductivityRatioAboveCeiling`],
/// [`DbmError::RatioToleranceProductAboveCeiling`],
/// [`DbmError::NonPositivePermittivity`], [`DbmError::NonPositiveBudget`],
/// [`DbmError::BudgetNeedsIdealPath`], [`DbmError::BudgetNeedsPermittivity`]
/// and [`DbmError::PermittivityNeedsIdealPath`].
pub fn run_with(
    spec: &DbmSpec,
    options: &DbmOptions,
    seed: u64,
    sample: u32,
) -> Result<DbmRecord, DbmError> {
    let checked = check(spec, options)?;
    let grid = &spec.grid;
    let n = grid.cell_count();
    let h = grid.spacing();
    let origin = spec.origin;
    let v_origin = checked.voltages[origin];
    let finite_sigma = match checked.mode {
        Mode::Ideal => None,
        Mode::Finite { sigma, .. } => Some(sigma),
    };

    let mut lattice = Lattice::new(&checked, origin);
    let mut record = DbmRecord {
        stop: StopReason::StepLimit,
        steps: 0,
        grown: Vec::new(),
        chosen_field: Vec::new(),
        contacts: Vec::new(),
        path_resistance: Vec::new(),
        terminal_charge: Vec::new(),
        energy: None,
    };
    let mut first_touch = vec![false; spec.conductors.len()];

    // Contacts the origin already has, at step 0.
    let mut stop = false;
    for i in 0..n {
        if checked.owner[i] == Some(origin) {
            stop |= touch(
                grid,
                &checked,
                origin,
                i,
                0,
                &mut first_touch,
                &mut record.contacts,
            );
        }
    }
    record.contacts.sort_by_key(|c| c.conductor);
    if let Some(sigma) = finite_sigma {
        for c in &record.contacts {
            record
                .path_resistance
                .push((c.conductor, path_resistance(0, h, sigma)));
        }
    }
    if stop {
        record.stop = StopReason::Contact;
        return Ok(record);
    }

    let mut potential: Option<Vec<f64>> = None;
    let mut candidates: Vec<Candidate> = Vec::new();
    for k in 0..spec.max_steps {
        let Scored {
            potential: u,
            e_max,
            floating_potential,
        } = score(
            grid,
            &checked,
            &lattice,
            potential.as_deref(),
            spec.solver,
            &mut candidates,
        )?;

        if let Some(eps) = checked.permittivity {
            let mut voltages = checked.voltages.clone();
            if let (Some(f), Some(v)) = (&checked.floating, floating_potential) {
                voltages[f.conductor] = v;
            }
            let (q, w) = terminal_charges(grid, &checked, &lattice, origin, &u, &voltages, eps);
            let q_origin = q[origin].abs();
            record.terminal_charge = q;
            record.energy = Some(w);
            if checked.charge_budget.is_some_and(|b| q_origin >= b) {
                record.stop = StopReason::ChargeBudget;
                return Ok(record);
            }
            if checked.energy_budget.is_some_and(|b| w >= b) {
                record.stop = StopReason::EnergyBudget;
                return Ok(record);
            }
        }
        if candidates.is_empty() {
            record.stop = StopReason::NoCandidate;
            return Ok(record);
        }

        // (E / E_max)^eta: the strongest candidate weighs exactly 1.
        let weight = |e: f64| (e / e_max).powf(checked.eta);
        let total: f64 = candidates.iter().map(|c| weight(c.field)).sum();
        let target = rng::uniform(&mut rng::stream(seed, sample, k)) * total;
        let mut chosen = None;
        let mut cumulative = 0.0;
        for c in &candidates {
            let w = weight(c.field);
            cumulative += w;
            if cumulative > target {
                chosen = Some(*c);
                break;
            }
            if w > 0.0 {
                // Fallback if rounding leaves the target at the very top.
                chosen = Some(*c);
            }
        }
        let chosen = chosen.expect("the strongest candidate has weight 1");
        let cell = chosen.cell;

        lattice.grow(cell, chosen.parent, checked.mode, v_origin);
        // cell < n <= u32::MAX (checked).
        record.grown.push(cell as u32);
        record.chosen_field.push(chosen.field);
        record.steps = k + 1;
        potential = Some(u);

        let start = record.contacts.len();
        let stop = touch(
            grid,
            &checked,
            origin,
            cell,
            record.steps,
            &mut first_touch,
            &mut record.contacts,
        );
        if let Some(sigma) = finite_sigma {
            let r = path_resistance(lattice.n_path(&checked.owner, cell), h, sigma);
            for c in &record.contacts[start..] {
                record.path_resistance.push((c.conductor, r));
            }
        }
        if stop {
            record.stop = StopReason::Contact;
            return Ok(record);
        }
    }
    record.stop = StopReason::StepLimit;
    Ok(record)
}

/// The candidates and their fields `(cell, E in V/m)`, in ascending cell
/// index, for a given grown set: the code [`run_with`] runs at the start of
/// a step, on a cold-started solve. Lets tests compare the two channel modes
/// on identical, forced paths.
///
/// `grown` lists cells outside every conductor, each once, whose union with
/// the origin conductor is face-connected. Its order does not matter.
///
/// # Errors
///
/// Those of [`run_with`] for `spec` and `options`, and
/// [`DbmError::InvalidGrownSet`] for an invalid `grown`.
pub fn candidate_fields(
    spec: &DbmSpec,
    options: &DbmOptions,
    grown: &[u32],
) -> Result<Vec<(u32, f64)>, DbmError> {
    let checked = check(spec, options)?;
    let grid = &spec.grid;
    let n = grid.cell_count();
    let origin = spec.origin;
    let v_origin = checked.voltages[origin];
    let mut lattice = Lattice::new(&checked, origin);

    let mut listed = vec![false; n];
    for &cell in grown {
        let i = cell as usize;
        if i >= n || checked.owner[i].is_some() || listed[i] {
            return Err(DbmError::InvalidGrownSet { cell });
        }
        listed[i] = true;
    }
    // Face-connectivity to the origin, by a breadth-first search over the
    // origin's cells and the listed cells.
    let mut reached: Vec<bool> = lattice.in_path.clone();
    let mut queue: Vec<usize> = (0..n).filter(|&i| reached[i]).collect();
    while let Some(i) = queue.pop() {
        for j in grid.neighbours(i) {
            if listed[j] && !reached[j] {
                reached[j] = true;
                queue.push(j);
            }
        }
    }
    if let Some(&cell) = grown.iter().find(|&&c| !reached[c as usize]) {
        return Err(DbmError::InvalidGrownSet { cell });
    }
    for &cell in grown {
        lattice.grow(cell as usize, NO_PARENT, checked.mode, v_origin);
    }

    let mut candidates = Vec::new();
    score(grid, &checked, &lattice, None, spec.solver, &mut candidates)?;
    // cell < n <= u32::MAX (checked).
    Ok(candidates
        .into_iter()
        .map(|c| (c.cell as u32, c.field))
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    // Test inputs only, all assumed (`docs/data-provenance.md`, "dbm test
    // inputs" and "dbm slice-2 test inputs").
    fn volts(v: f64) -> Parameter {
        Parameter::assumed(v, unit::VOLTAGE)
    }

    fn line_spec(len: usize) -> DbmSpec {
        let grid = Grid::new(len, 1, 1, 1e-9).unwrap();
        DbmSpec {
            grid,
            conductors: vec![
                Conductor {
                    cells: vec![0],
                    voltage: volts(1.0),
                },
                Conductor {
                    cells: vec![(len - 1) as u32],
                    voltage: volts(0.0),
                },
            ],
            origin: 0,
            eta: Parameter::assumed(1.0, unit::DIMENSIONLESS),
            threshold: None,
            max_steps: 100,
            stop_on: StopSet::AllButOrigin,
            solver: Settings::default(),
        }
    }

    #[test]
    fn a_line_grows_straight_to_the_counter_electrode() {
        let rec = run(&line_spec(6), 1, 0).unwrap();
        assert_eq!(rec.stop, StopReason::Contact);
        assert_eq!(rec.grown, [1, 2, 3, 4]);
        assert_eq!(rec.steps, 4);
        assert_eq!(
            rec.contacts,
            [Contact {
                conductor: 1,
                step: 4
            }]
        );
        // On a line the field at the tip is (1 V) / (remaining gap).
        let h = 1e-9;
        for (k, e) in rec.chosen_field.iter().enumerate() {
            let want = 1.0 / (5 - k) as f64 / h;
            assert!((e - want).abs() < 1e-9 * want, "step {k}: {e} vs {want}");
        }
        assert!(rec.path_resistance.is_empty());
        assert!(rec.terminal_charge.is_empty() && rec.energy.is_none());
    }

    #[test]
    fn units_are_checked() {
        let mut spec = line_spec(4);
        spec.eta = Parameter::assumed(1.0, "V");
        assert!(matches!(run(&spec, 0, 0), Err(DbmError::WrongUnit(_))));
    }

    fn finite(ratio: f64) -> DbmOptions {
        DbmOptions {
            channel: Channel::Finite {
                channel: Parameter::assumed(ratio * 1e-6, unit::ELECTRICAL_CONDUCTIVITY),
                dielectric: Parameter::assumed(1e-6, unit::ELECTRICAL_CONDUCTIVITY),
            },
            ..DbmOptions::default()
        }
    }

    /// 9 x 9 grid, `h` = 1 nm. Origin (1 V): the 8-cell ring around (2, 2)
    /// with a pocket at (2, 2), and a grown path (4..=6, 2) leaving it;
    /// counter-electrode (0 V): the row `y = 8`.
    fn pocket_in_origin() -> (DbmSpec, Vec<u32>, usize) {
        let grid = Grid::new(9, 9, 1, 1e-9).unwrap();
        let at = |x, y| grid.index(x, y, 0).unwrap();
        let mut ring = Vec::new();
        for y in 1..=3 {
            for x in 1..=3 {
                if (x, y) != (2, 2) {
                    ring.push(at(x, y) as u32);
                }
            }
        }
        let plate = (0..9).map(|x| at(x, 8) as u32).collect();
        let mut spec = line_spec(4);
        spec.grid = grid;
        spec.conductors = vec![
            Conductor {
                cells: ring,
                voltage: volts(1.0),
            },
            Conductor {
                cells: plate,
                voltage: volts(0.0),
            },
        ];
        let grown = (4..=6).map(|x| at(x, 2) as u32).collect();
        (spec, grown, at(2, 2))
    }

    /// 9 x 9 grid: origin (1 V) at (1, 4); grown (2, 4) and the 8-cell ring
    /// around (4, 4), so the pocket (4, 4) has four grown free neighbours;
    /// counter-electrode (0 V): the row `y = 8`.
    fn pocket_in_channel() -> (DbmSpec, Vec<u32>, usize) {
        let grid = Grid::new(9, 9, 1, 1e-9).unwrap();
        let at = |x, y| grid.index(x, y, 0).unwrap();
        let mut grown = vec![at(2, 4) as u32];
        for y in 3..=5 {
            for x in 3..=5 {
                if (x, y) != (4, 4) {
                    grown.push(at(x, y) as u32);
                }
            }
        }
        let plate = (0..9).map(|x| at(x, 8) as u32).collect();
        let mut spec = line_spec(4);
        spec.grid = grid;
        spec.conductors = vec![
            Conductor {
                cells: vec![at(1, 4) as u32],
                voltage: volts(1.0),
            },
            Conductor {
                cells: plate,
                voltage: volts(0.0),
            },
        ];
        (spec, grown, at(4, 4))
    }

    /// Solves `grown` in `options`' mode and returns the lattice, the
    /// solution and the cutoff (with and without the factor `c`).
    fn solve_state(
        spec: &DbmSpec,
        options: &DbmOptions,
        grown: &[u32],
    ) -> (Lattice, stencil::Solution, f64, f64) {
        let checked = check(spec, options).unwrap();
        let mut lattice = Lattice::new(&checked, spec.origin);
        for &c in grown {
            lattice.grow(c as usize, NO_PARENT, checked.mode, 1.0);
        }
        let sol = stencil::solve(
            &spec.grid,
            &Problem {
                coefficient: &lattice.coefficient,
                shift: None,
                source: &lattice.source,
                pinned: &lattice.pinned,
            },
            None,
            spec.solver,
        )
        .unwrap();
        let e_cut = field_cutoff(
            &spec.grid,
            &lattice.pinned,
            &lattice.coefficient,
            face_floor(checked.mode),
            1.0,
            spec.solver.tolerance,
            sol.iterations,
        );
        (lattice, sol, e_cut, e_cut / CUTOFF_FACTOR)
    }

    const RATIOS: [f64; 4] = [1.0, 10.0, 1e3, 1e6];

    #[test]
    fn a_pocket_in_the_origin_stays_below_the_finite_cutoff() {
        // Every face of the pocket is pinned at 1 V: its exact field is
        // zero at every ratio, and the derived bound (without c) holds.
        let (spec, grown, pocket) = pocket_in_origin();
        let h = spec.grid.spacing();
        let ideal = solve_state(&spec, &DbmOptions::default(), &grown).2;
        for ratio in RATIOS {
            let options = finite(ratio);
            let (_, sol, e_cut, bound) = solve_state(&spec, &options, &grown);
            assert!(sol.iterations < spec.solver.max_iterations);
            let e = (sol.values[pocket] - 1.0).abs() / h;
            assert!(e <= bound, "ratio {ratio}: E = {e}, bound {bound}");
            let cands = candidate_fields(&spec, &options, &grown).unwrap();
            assert!(
                cands.iter().all(|&(c, _)| c as usize != pocket),
                "ratio {ratio}: the pocket is a candidate"
            );
            // The cost: the cutoff grows with the ratio (weighted beta).
            if ratio > 1.0 {
                assert!(e_cut > ideal, "ratio {ratio}: {e_cut} vs ideal {ideal}");
            }
        }
    }

    #[test]
    fn a_pocket_in_the_channel_obeys_the_residual_bound() {
        // Four grown free neighbours: the pocket's offset from their
        // face-weighted mean is bounded by tol beta / f (+ rounding).
        let (spec, grown, pocket) = pocket_in_channel();
        let h = spec.grid.spacing();
        for ratio in RATIOS {
            let options = finite(ratio);
            let (lattice, sol, _, bound) = solve_state(&spec, &options, &grown);
            assert!(sol.iterations < spec.solver.max_iterations);
            let u = &sol.values;
            let (mut d, mut mean) = (0.0, 0.0);
            for j in spec.grid.neighbours(pocket) {
                let cj = lattice.coefficient[j];
                let g = 2.0 * cj / (1.0 + cj);
                d += g;
                mean += g * u[j];
            }
            let offset = (u[pocket] - mean / d).abs() / h;
            assert!(offset <= bound, "ratio {ratio}: {offset} vs {bound}");
        }
    }

    #[test]
    fn ideal_cutoff_is_slice_1_bit_for_bit() {
        // With unit coefficients and f = 1 the generalised cutoff equals
        // slice 1's formula.
        let (spec, grown, _) = pocket_in_origin();
        let (lattice, sol, e_cut, _) = solve_state(&spec, &DbmOptions::default(), &grown);
        let mut beta2 = 0.0_f64;
        for (j, p) in lattice.pinned.iter().enumerate() {
            if p.is_some() {
                continue;
            }
            let mut s = 0.0_f64;
            for k in spec.grid.neighbours(j) {
                if let Some(v) = lattice.pinned[k] {
                    s += v;
                }
            }
            beta2 += s * s;
        }
        let rounding = (sol.iterations as f64 + 1.0) * f64::EPSILON * 1.0;
        let slice1 =
            CUTOFF_FACTOR * (spec.solver.tolerance * beta2.sqrt() + rounding) / spec.grid.spacing();
        assert_eq!(e_cut.to_bits(), slice1.to_bits());
    }

    #[test]
    fn grown_sets_are_validated() {
        let (spec, grown, pocket) = pocket_in_origin();
        let o = DbmOptions::default();
        assert!(candidate_fields(&spec, &o, &grown).is_ok());
        // Not connected: (6, 2) without (4, 2) and (5, 2).
        let lone = grown[2];
        assert_eq!(
            candidate_fields(&spec, &o, &[lone]),
            Err(DbmError::InvalidGrownSet { cell: lone })
        );
        // In a conductor, repeated, outside the grid.
        assert_eq!(
            candidate_fields(&spec, &o, &[1 + 9]),
            Err(DbmError::InvalidGrownSet { cell: 10 })
        );
        let twice = [grown[0], grown[0]];
        assert_eq!(
            candidate_fields(&spec, &o, &twice),
            Err(DbmError::InvalidGrownSet { cell: grown[0] })
        );
        assert_eq!(
            candidate_fields(&spec, &o, &[81]),
            Err(DbmError::InvalidGrownSet { cell: 81 })
        );
        // The pocket itself is a free cell touching the origin: valid.
        assert!(candidate_fields(&spec, &o, &[pocket as u32]).is_ok());
    }
}

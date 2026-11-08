//! Time integration of defect generation (M2): from a per-cell rate to the
//! time to breakdown `t_BD` and the charge to breakdown `Q_BD` of each Monte
//! Carlo sample.
//!
//! Design: `docs/design/m2-kinetics.md`, section 5. Kinetic Monte Carlo of
//! the Gillespie family (D. T. Gillespie, J. Comput. Phys. 22, 403 (1976),
//! doi:10.1016/0021-9991(76)90041-3) in the next-reaction form (M. A. Gibson
//! and J. Bruck, J. Phys. Chem. A 104, 1876 (2000), doi:10.1021/jp993732q),
//! with one counter-addressed unit-exponential variate per cell. Both papers
//! are **\[unchecked\]**: neither could be opened when this module was
//! written; the algorithm below is the one stated in the design note, and
//! the tests check it against textbook order statistics of exponentials
//! instead of against a number from either paper.
//!
//! # Variates
//!
//! Cell `i` of sample `s` gets one unit-exponential variate
//!
//! ```text
//! E_i = -ln(1 - u),   u = rng::uniform(&mut rng::stream(seed, s, i))  (first draw)
//! ```
//!
//! ([`variate`]), a pure function of `(seed, s, i)`. `u` has 53 random bits,
//! so `1 - u >= 2^-53` and `E_i <= 53 ln 2 ≈ 36.7`, always finite. No cut-off
//! in `E_i` is applied: all `K` variates are held (design note 5.2 allows a
//! cut-off only if holding them is infeasible).
//!
//! **This module never calls [`crate::percolation::DefectOrder`].** That
//! shuffle keys draw `i` on the same `(seed, sample, i)`, so mixing the two in
//! one sample would make cell `i`'s variate equal to draw `i` of the shuffle.
//! In M2 the defect order is the sort of the `E_i`.
//!
//! # Separable path (exact time change)
//!
//! When the law is separable ([`GenerationRate::is_separable`]) and the
//! stress does not depend on the defect state, the rate of every vacant cell
//! is `g(t) = rate(drive(t))` (M2: `shape ≡ 1`). With `Γ(t) = ∫₀ᵗ g`, cell `i`
//! becomes a defect at the `τ_i` solving `Γ(τ_i) = E_i` (design note 5.2).
//! `Γ` is increasing, so the event order is the order of `(E_i, i)`: the
//! variates are sorted, fed to the [`Detector`] in that order, and
//! `t_BD = Γ⁻¹(E_(k))` for the event `k` that first connects the electrodes.
//! That is one root solve per sample, not one per cell.
//!
//! `Γ` is either a caller-supplied closed form ([`Problem::with_cumulative`])
//! or a fixed-order composite Gauss–Legendre integral of `g`
//! ([`QUADRATURE_ORDER`] nodes on each of [`QUADRATURE_PANELS`] panels per
//! stress segment). The inverse is a bracket search (halving or doubling
//! from `E/g(0)`) followed by [`bisect`] to the relative tolerance
//! [`TIME_REL_TOL`].
//!
//! # Next-reaction path
//!
//! Otherwise (a non-separable law such as hydrogen release, or a stress whose
//! drive depends on the defect state), the drive must be constant between
//! stress breakpoints and events ([`Stress::is_piecewise_constant`]), and a
//! next-reaction loop runs. In Gibson and Bruck's form each vacant cell has a
//! putative time `τ_i`; when its rate changes from `r_old` to `r_new` at
//! time `t`, it is rescaled to `t + (r_old/r_new)(τ_i - t)`, which keeps the
//! unconsumed hazard `r (τ_i - t) = E_i - H_i(t)` invariant. Under the
//! uniform M2 drive every vacant cell has the same rate, so every vacant cell
//! is affected by every drive change and all share one consumed hazard
//! `H(t) = ∫₀ᵗ r`. The loop therefore stores `H` once and rescales all cells
//! in O(1) by changing `r`: cell `i` fires when `H` reaches `E_i`, the order
//! is again the order of `(E_i, i)`, and the time between events is
//! `ΔH / r`. The same variates and the same `(time, cell)` tie-break are used
//! as on the separable path. `crates/frenkel/tests/integrator_analytic.rs`
//! checks this against a brute-force reference that keeps every cell's
//! putative time and rescales all of them at every event.
//!
//! The loop keeps the defect cells in event order and asks the stress for
//! the drive through [`Stress::try_drive_at`] at `t = 0`, at each breakpoint
//! and, for a state-dependent stress, after each event. A stress that cannot
//! supply a drive for the present defect set (constant current with no
//! operating point) stops the sample there: it is reported in
//! [`SampleResult::stress_failure`] with `t_bd = None`, never clamped and
//! never a panic.
//!
//! # Charge, validity and calibration
//!
//! `Q_BD = ∫₀^{t_BD} J dt` with `J` the stress's current density. It is
//! accumulated in one thread, in event order (next-reaction path) or by the
//! same fixed quadrature over the stress segments (separable path), so it is
//! a fixed function of the sample. A stress that sets no current density
//! gives no `Q_BD`.
//!
//! [`Validity::check`] allocates, so it is called once per drive change: on
//! the separable path at `t = 0`, at each stress
//! breakpoint before `t_BD` and at `t_BD` (the drive is monotone between
//! breakpoints, [`Stress::breakpoints`], so the ends of a segment bound it).
//! A breakpoint is checked at both limits: [`Stress::drive`] gives the right
//! limit, the start of the next segment, and [`Stress::drive_before`] the
//! left limit, the end of the segment that finishes there, which a segment
//! ending in a jump reaches only as `t → b⁻` (#141). The left limit is
//! checked only when it differs from the right one, so a stress without
//! jumps is checked as often as before. On the next-reaction path the check
//! runs whenever the drive differs from the last one checked (the drive is
//! constant between breakpoints there, so each left limit was already
//! checked as the start of its segment). Only a state-dependent stress can change the drive at an event,
//! and then the check costs far less than the stress's own update (a stack
//! solve, for constant current). Each quantity found out of range is reported once per sample in
//! [`SampleResult::out_of_range`], together with the oxide thickness if it
//! is outside [`Validity::oxide_thickness`] (design note sections 4 and 7:
//! extrapolation is reported, not silent).
//!
//! Absolute times are only as good as the law's `λ_ref`, which is `assumed`
//! until calibration (M6; design note section 3).
//! [`SampleResult::time_calibrated`] records this per result.
//!
//! # Per-cell temperature (issue #66)
//!
//! [`Problem::with_temperatures`] gives every cell its own static
//! temperature `T_i` (for example a steady field from
//! [`crate::thermal::field::HeatField::steady`], mapped onto the lattice by
//! [`crate::thermal::coupling`]). Cell `i` then reads the stress's drive with
//! [`Drive::temperature`] replaced by `T_i`; the stress's own temperature is
//! not read except as the reference `T_ref` below. Design:
//! `docs/design/m2-kinetics.md`, section 5.4. The cases are chosen once, in
//! [`Problem::with_temperatures`], never silently:
//!
//! - **Uniform** (every `T_i` equal): the clock is the uniform rate at that
//!   temperature, `T_ref = T_i`, and nothing else changes. At the stress's own
//!   temperature the result is bit-identical to the run without a field.
//! - **Weighted shared clock**, a law that declares
//!   [`TemperatureScaling::Arrhenius`]: the rate of cell `i` is `h_i g(t)`
//!   with `g` the rate at `T_ref` (the stress's temperature at `t = 0`) and
//!   the static weight `h_i = exp[(E_a/k_B)(1/T_ref − 1/T_i)]`
//!   ([`TemperatureScaling::weight`]). Cell `i` fires when the shared
//!   hazard reaches the key `κ_i = E_i / h_i`; events are the order of
//!   `(κ_i, i)` and `t_BD = Γ⁻¹(κ_(k))`, still one root solve per sample on
//!   the time-change path, and the next-reaction path still rescales every
//!   cell in O(1) by changing `g`. This holds for a state-dependent stress
//!   too, because the weights do not depend on the defects. The field is
//!   validated (and every weight checked to be a positive finite `f64`)
//!   once per [`Problem`], which borrows the array and stays `Copy`; each
//!   weight is then recomputed inside its key, once per cell and sample, by
//!   the same formula (one `exp` per cell, cheaper than the sort of the
//!   keys, and no `K`-long array per sample), so it has the same bits in
//!   every sample and on every thread. A weight of `1` everywhere
//!   (`E_a = 0`, a law that reads no temperature) gives `κ_i = E_i` exactly.
//! - **Per-cell hazards**, a [`TemperatureScaling::General`] law (the
//!   thermochemical E model, whose activation energy depends on the field)
//!   under a stress that is piecewise constant and not state-dependent
//!   ([`Path::PerCellHazards`]): the cells are independent, so each vacant
//!   cell keeps its own unconsumed hazard `E_i − H_i`. On each stress segment
//!   every vacant cell gets its rate `r_i`, its firing time
//!   `t + (E_i − H_i)/r_i` is ordered by `(time, cell)`, and at the
//!   breakpoint `H_i += r_i Δt` (Gibson and Bruck's rescaling applied to
//!   every cell). This costs `K` rate evaluations and a sort of the cells
//!   that fire per segment, and three `K`-long arrays per sample.
//! - **Per-cell time change** (issue #173), a `General` law under a stress
//!   that is not piecewise constant (a ramp) and not state-dependent
//!   ([`Path::PerCellTimeChange`]): cell `i` is an inhomogeneous Poisson
//!   process with rate `r_i(t) = rate(drive(t) at T_i)` and fires at the
//!   `τ_i` solving `Γ_i(τ_i) = E_i`, `Γ_i(t) = ∫₀ᵗ r_i` (the random time
//!   change of the separable path, one cell at a time). Each `Γ_i` is the
//!   same composite Gauss–Legendre integral as the separable path's, and
//!   each root is found by the same bracket search and bisection. Events
//!   are the order of `(τ_i, i)`.
//!
//!   Solving every cell costs `K` root solves per sample, so the cells are
//!   solved lazily, in increasing `E_i`, behind a bound: the cells are put
//!   into [`BOUND_BINS`] bins of equal width in `T`, and the envelope rate
//!   of bin `b` is `ĝ_b(t) = max(rate at the bin's lowest T, rate at its
//!   highest T) · (1 + BOUND_RATE_SLACK)`. **Assumption:** at every drive
//!   of the stress, every cell's rate lies between the rates at its bin's
//!   lowest and highest temperature; a rate monotone in `T` (either way)
//!   at each drive is enough. Then `r_i ≤ ĝ_b` at every quadrature node,
//!   so `Γ_i(t) ≤ Γ̂_b(t)` on the same nodes for every cell of the bin.
//!   The earliest solved firing time `τ` is final once every bin's next
//!   unsolved cell has `E > Γ̂_b(τ (1 + BOUND_TIME_SLACK))`: no unsolved
//!   cell can fire before it. Under the assumption the result is the one a
//!   sweep of all `K` cells gives, bit for bit (tested), and the cells
//!   solved are about those with `E_i ≤ Γ̂_b(t_BD)` in their bin. A NaN
//!   envelope never closes a bin.
//!
//!   **Why it holds for the thermochemical E model**, the only shipped
//!   `General` law: for a fixed field, `rate = λ_ref exp(C − ΔH(E)/(k_B T))`
//!   with `C` independent of `T`, which is monotone in `T` for every
//!   `T > 0` (rising for `ΔH(E) > 0`, falling for `ΔH(E) < 0`). The
//!   envelope is taken separately at each quadrature node, so a sign flip
//!   of `ΔH(E)` part-way through a ramp is harmless: at each node the rate
//!   is monotone, only the direction changes.
//!
//!   **What is declared and what is checked:** the bound is used only for a
//!   law that declares the property,
//!   [`GenerationRate::monotone_in_temperature`] (default `false`, no
//!   claim; only the thermochemical E model opts in, with the argument
//!   above), so the sound case does not rest on sampling. A law without the
//!   declaration has every cell solved ([`Problem::early_exit`] is
//!   `false`). For a law that declares it,
//!   [`Problem::with_temperatures`] also checks the assumption once, at the
//!   drives at `t = 0`, at every breakpoint (both limits) and at a finite
//!   end time, for every cell against its own bin's endpoint rates; if it
//!   fails there the declaration is taken to be false, the bound is not
//!   used and every cell is solved. That check is a necessary condition and
//!   not a proof: it is a guard, not the justification. Design note
//!   section 5.4 gives the measured cost.
//! - **Per-cell hazards under a state-dependent stress** (issue #180), a
//!   `General` law and a stress that is both piecewise constant and
//!   state-dependent ([`Path::PerCellHazards`] again): every event changes
//!   the drive and so every vacant cell's rate. The same loop runs, with
//!   a *refresh* at each event that moves the drive: each vacant cell's
//!   unconsumed hazard is advanced to the event at its own rate and
//!   rescaled to the new rate (Gibson and Bruck 2000, as in design section
//!   5.2), then the firing times are re-ordered. With the default `δ = 0`
//!   ([`Problem::with_refresh_tolerance`]) the refresh is at every event
//!   whose drive differs, which is exact (tested against a per-event brute
//!   force to 1e-12). With `δ > 0` the refresh waits until some entry of
//!   the drive has moved by more than `δ` times its value at the last
//!   refresh; between refreshes every cell keeps the rate of the last
//!   refresh. **That is an approximation**: its error is measured in design
//!   note section 5.4 and shrinks with `δ`, but no bound is proved. `Q_BD`
//!   always integrates the true current at every event. A stress that is
//!   state-dependent and not piecewise constant is not accepted by
//!   [`Problem::new`].
//!
//! Validity is checked with the lowest and the highest `T_i` in place of the
//! drive's temperature (the laws are monotone in `T` between them), at the
//! same points as without a field, and each quantity is still reported once
//! per sample.
//!
//! # Binned selection (issue #243, opt-in)
//!
//! [`Problem::with_binned_selection`] runs the last case above (a `General`
//! law that declares [`GenerationRate::monotone_in_temperature`], a static
//! non-uniform `T_i`, a stress that is state-dependent and piecewise
//! constant, `δ = 0`, no Joule feedback) on [`Path::BinnedHazards`] instead
//! of refreshing every vacant cell at every event. Design:
//! `docs/design/m10-events.md`, sections 5 and 7: composition-rejection over
//! static temperature bins. The family and its name are those of A. Slepoy,
//! A. P. Thompson and S. J. Plimpton, J. Chem. Phys. 128, 205101 (2008),
//! doi:10.1063/1.2919546 **\[abstract\]**; the binned form below is the
//! note's own construction, and no equation is taken from the paper.
//!
//! - **Bins.** The dielectric cells go into [`BOUND_BINS`] bins of equal
//!   width in `T` by `bound_bin`, the binning of the early-exit bound above.
//!   Each bin keeps its lowest and highest cell temperature and an unordered
//!   list of its vacant cells, built once per sample (one `u32` per cell) and
//!   only shrinking. A conductor cell goes in no bin.
//! - **Bound.** At the current drive every rate in bin `b` is at most
//!   `r̄_b = max(r(T_lo,b), r(T_hi,b)) · (1 + BOUND_RATE_SLACK)`, by the law's
//!   declaration. The bounds are recomputed whenever the drive changes, at
//!   the drive they are used at.
//! - **Step.** With `R̄ = Σ_b n_b r̄_b`: draw `Δt ~ Exp(R̄)`; if `t + Δt`
//!   passes the next breakpoint, move to it, take its drive and draw again
//!   (memoryless). Else `t += Δt`, pick bin `b` with probability
//!   `n_b r̄_b / R̄`, a vacant cell of it uniformly, and accept with
//!   probability `r_i / r̄_b`. A reject changes no state.
//! - **Exactness.** Between events every rate is constant, the proposals are
//!   a Poisson stream of rate `R̄`, and thinning it by `r_i / r̄_b` leaves
//!   independent Poisson streams of rates `r_i` (note section 5.2,
//!   \[textbook\]). The results therefore have the law of
//!   [`Path::PerCellHazards`] at `δ = 0`: **exact in distribution, not
//!   bit-identical** to it (the draws differ).
//! - **Random numbers.** Every uniform of accepted event `n` (its proposals,
//!   rejections and breakpoint redraws) comes, in order, from
//!   `rng::stream(seed, sample, n)`, so rejections at event `n` never shift
//!   the draws of event `n + 1`, and a sample is a pure function of
//!   `(seed, sample, problem)`: bit-identical on any thread count. That
//!   triple is the one the other paths use for cell `n`'s variate; one sample
//!   runs one path, so a comparison of the two paths must use disjoint seeds.
//! - **Cell choice.** The cell within a bin is a uniform integer in `0..n_b`
//!   drawn without bias: the 53-bit integer behind one uniform, rejected in
//!   the top `2^53 mod n_b` values (`n_b ≤ 2^32`, so one draw holds enough
//!   bits). A rejected integer draw is not a proposal. The choice of bin
//!   compares one uniform against floating-point partial sums, with the
//!   rounding every floating-point rate carries.
//! - **One stated error: ties.** An accepted event may round to the time of
//!   the previous one (every `Δt` since then below half an ulp of `t`). It is
//!   then moved to the next `f64` above the previous event's time, so event
//!   times strictly increase. The move is allowed only if that time is
//!   strictly before the end of the current stress segment; otherwise no
//!   representable time in the segment is later than the previous event, and
//!   the sample stops with [`StressFailure::TieAtBreakpoint`] rather than
//!   stamp the event after a drive change it was not drawn under. Apart from
//!   the rounding of `t + Δt` that every path has, the one-ulp move is the
//!   only departure from exactness.
//! - **Guard.** A proposal with `r_i > r̄_b` means the monotonicity
//!   declaration is false: the sample stops with
//!   [`StressFailure::FalseMonotonicity`], and the acceptance is never
//!   clamped (that would bias the result). A bound that is not finite stops
//!   it with [`StressFailure::BoundNotFinite`].
//!
//! Two limits are documented and not guarded (issue #257; decision in note
//! section 5.3 and section 7):
//!
//! - **Acceptance floor.** The acceptance of a proposal in bin `b` is at
//!   least `a_min,b = r(T_lo,b) / r(T_hi,b)`, and the proposals per event
//!   average at most `1 / min_b a_min,b`. For an Arrhenius-type rate this is
//!   `exp(-(ΔH/k)(1/T_lo,b - 1/T_hi,b))`. A wide temperature range makes the
//!   coldest bin's floor small: `ΔH/k` = 2e4 K over 300 to 1500 K at 16 bins
//!   (bin 0 is 300 to 375 K) gives `e^-13.3`, about 6e5 proposals per event
//!   in the worst case. The method stays exact, only slower than
//!   [`Path::PerCellHazards`]; no check refuses such a problem.
//! - **No termination.** The bin bounds use the static `T_lo,b` and
//!   `T_hi,b`, which include cells that have already fired. If a monotone
//!   law returns rate 0 for every vacant cell while a bound is still
//!   positive, under a stress with an infinite end and no breakpoint left,
//!   every proposal is rejected and advances `t` by a finite `Δt`, so the
//!   loop never ends; [`Path::PerCellHazards`] returns "no breakdown" there.
//!   No in-tree law reaches this (`ThermochemicalE` is the only law that
//!   declares monotonicity, and its rate is strictly positive); a law added
//!   later must not return 0 for a vacant cell under the stress it is
//!   declared monotone for.
//!
//! The cost per event is `O(B + 1/a)` rate calls and draws (`B` bins,
//! acceptance `a`), independent of `K`; measured in
//! `docs/reports/m10-baseline.md`. [`run_sample_with_proposals`] reports the
//! proposals of a sample.
//!
//! # Joule-power feedback (issue #172)
//!
//! [`Problem::with_joule_feedback`] lets the temperature depend on the
//! defects: a [`JouleFeedback`] model gives the injected power `P` and the
//! field for a defect set. [`Path::PerCellHazards`] runs the loop above and,
//! after each event, refreshes every vacant cell's rate (the same
//! rescaling of the unconsumed hazards) when `P` has moved by more than the
//! relative threshold `epsilon_P` since the last refresh; between refreshes
//! the rates are frozen. `epsilon_P = 0` is exact (one heat solve per event
//! that changes `P`); a larger value is a first-order approximation measured
//! in `docs/design/m5-thermal.md`, section 3, with no proved bound. The
//! trigger sees the total power only.
//!
//! # Per-cell field (issue #174)
//!
//! [`Problem::with_fields`] gives every cell its own static field `E_i`
//! (V/m), `None` for a conductor cell: the `as_slice()` of a
//! [`crate::fieldmap::CellFields`] or a
//! [`crate::fieldmap::multi_electrode::MultiElectrodeMap`]. The map is
//! read as the field at the stress's field at `t = 0`, `E_ref`, and cell `i`
//! reads the stress's drive with its field `E(t)` replaced by
//! `E(t) · E_i / E_ref` (only the voltage scale varies in time; the shape of
//! the field does not). Design: `docs/design/m2-kinetics.md`, section 5.5.
//!
//! **Limit: the map must scale with the one applied voltage.** That
//! rescaling is exact only if every cell field is proportional to the
//! stress's voltage: every driven potential follows the stress and every
//! floating conductor is uncharged. A two-electrode
//! [`crate::fieldmap::CellFields`] always is. A
//! [`crate::fieldmap::multi_electrode::MultiElectrodeMap`] is not when a
//! floating conductor carries a net charge `Q_F != 0` (the field is then
//! affine, `a_i V + b_i Q_F`) or when several driven electrodes have
//! potentials that do not all follow the stress (a fixed gate bias beside a
//! ramped drain). Such a map is valid only while the stress stays at
//! `E_ref`; for any other `E(t)` every cell field is wrong, and nothing
//! here can tell, since only the slice is passed. Check
//! [`crate::fieldmap::multi_electrode::MultiElectrodeMap::scales_linearly`]
//! first. Re-solving the map per time step is M4's.
//!
//! The cases mirror those of the temperature, chosen once, never silently:
//!
//! - **Uniform dielectric field** (every `E_i` equal to `E_u`): the clock
//!   reads the field `E(t) · E_u / E_ref`. At `E_u = E_ref` that factor is
//!   exactly `1` and, with no conductor cell, the result is bit-identical to
//!   the run without a field. Any law.
//! - **Weighted shared clock**, a law that is
//!   [separable](GenerationRate::is_separable) and declares
//!   [`FieldScaling::PowerLaw`] with exponent `n`, so
//!   `rate(c·E) = c^n rate(E)`: the rate of cell `i` is `h_i g(t)` with
//!   `h_i = h_E,i · h_T,i`, `h_E,i = (E_i / E_ref)^n` and `h_T,i` the
//!   temperature weight above (`1` without a temperature field). Both are
//!   computed by one function, inside each key, so they compose with no
//!   second code path.
//! - **Conductor cells** have `h_E,i = 0` under either clock: key `+∞`, so
//!   they never fire and are never counted as defects. A path of the
//!   detector through a conductor is therefore never a breakdown at a finite
//!   time (the conductors are not joined to the electrodes; M4).
//! - A law with [`FieldScaling::General`] under a non-uniform dielectric
//!   field follows the temperature's cases: [`Path::PerCellHazards`] under a
//!   piecewise-constant stress that is not state-dependent (each cell reads
//!   its own temperature and field), else refused with
//!   [`IntegratorError::NonUniformField`]. A voltage-driven law reads no
//!   field, and only the field is scaled per cell, so every dielectric cell
//!   sees the same voltage: under such a law the map only removes the
//!   conductor cells.
//!   Whichever call picks [`Path::PerCellHazards`] (the field map, the
//!   temperature, or [`Problem::with_joule_feedback`]), each cell there
//!   reads its own temperature (the refreshed one under Joule feedback) and
//!   its own field, and a conductor never fires.
//! - [`Path::PerCellTimeChange`] (a `General` temperature law under a
//!   non-uniform temperature and a ramp) reads only `T_i`: its exactness
//!   and its early-exit bound are argued and checked for the stress's own
//!   field. A map is therefore accepted there only when it changes nothing,
//!   no conductor cell and every cell at exactly `E_ref`; any other map
//!   (a conductor, a non-uniform field, a uniform field off `E_ref`) is
//!   refused with [`IntegratorError::FieldOnPerCellTimeChange`], whichever
//!   of [`Problem::with_fields`] and [`Problem::with_temperatures`] is
//!   called last, rather than silently dropped.
//!
//! Every dielectric weight is checked to be a positive finite `f64` once per
//! problem ([`IntegratorError::FieldWeightOutOfRange`]), whichever of
//! [`Problem::with_fields`] and [`Problem::with_temperatures`] is called
//! last. Validity is checked with the field scaled by the lowest and the
//! highest `E_i / E_ref`, as for the temperature.
//!
//! # Parallelism and determinism
//!
//! [`run`] maps samples in parallel, exactly as [`crate::percolation::run`]
//! does: sample `s` reads only the streams `(seed, s, cell)` and is processed
//! in one thread, results are collected in sample order and nothing is
//! reduced in parallel. `t_BD` and `Q_BD` are bit-identical on any thread
//! count (`crates/frenkel/tests/integrator_determinism.rs`).

use std::fmt;

use crate::kinetics::{
    Drive, FieldScaling, GenerationRate, MissingDrive, OutOfRange, TemperatureScaling, Validity,
};
use crate::lattice::{Lattice, NeighbourRule};
use crate::numerics::quadrature::panel_edges;
use crate::numerics::{bisect, GaussLegendre};
use crate::percolation::Detector;
use crate::rng::{run_samples, stream, uniform, TooManySamples};

/// Gauss–Legendre order of each quadrature panel for `Γ(t)` and `Q_BD`.
/// Numerical parameter, `assumed` (`docs/data-provenance.md`): exact for
/// polynomial integrands up to degree 31 on each panel.
pub const QUADRATURE_ORDER: usize = 16;

/// Equal-width panels per stress segment for `Γ(t)` and `Q_BD`. Numerical
/// parameter, `assumed` (`docs/data-provenance.md`).
pub const QUADRATURE_PANELS: usize = 8;

/// Relative tolerance of the root solve `Γ(t_BD) = E_(k)`, as a fraction of
/// the bracket's upper end. Numerical parameter, `assumed`
/// (`docs/data-provenance.md`).
pub const TIME_REL_TOL: f64 = 1.0e-13;

/// Relative tolerance of the check in [`run`] that a closed-form `Γ`
/// ([`Problem::with_cumulative`]) under a temperature field or a uniform
/// field map off `E_ref` is the `Γ` of the shared clock (at
/// [`Problem::reference_temperature`], with the field scaled by
/// `E_u / E_ref`), at every probe time of [`run`]. Numerical parameter,
/// `assumed` (`docs/data-provenance.md`). Measured (#177): the shipped ramp
/// closed forms ([`crate::stress::VoltageRamp::power_law_cumulative`],
/// [`crate::stress::VoltageRamp::thermochemical_e_cumulative`]) agree with
/// the quadrature to 8.4e-15 or better at the probes (starts 0 to 3 V,
/// rates 1e-3 to 1e3 V/s, 300 to 450 K, and a four-segment schedule of
/// them), and to 9.2e-15 or better wherever `1e-6 < Γ < 1e6`; the worst
/// agreement recorded for any rate in the tree is 1e-9 (a `t^1.5` rate,
/// [`QUADRATURE_ORDER`]). The tolerance is a hundred times that, about
/// 1e7 times the shipped closed forms, and 400 times below what a
/// temperature error gives (a 1 mK error moves an Arrhenius `Γ` with
/// `E_a = 0.5 eV` at 400 K by about 4e-5).
///
/// The probes are capped at [`CUMULATIVE_GAMMA_CAP`]: a probe where the
/// quadrature `Γ` is above it moves earlier, to where `Γ` first reaches it,
/// and the later probes are dropped.
///
/// Not checked (the check passes with nothing compared): a clock whose `Γ`
/// and closed form are both `0` at every probe (a rate that is zero up to
/// the end time), or whose `Γ` is not finite at any positive time; and any
/// time past the cap, where `Γ` exceeds [`CUMULATIVE_GAMMA_CAP`] and no cell
/// can fire (#217).
pub const CUMULATIVE_REL_TOL: f64 = 1.0e-7;

/// The largest `Γ` at which the closed form is compared with the quadrature
/// ([`CUMULATIVE_REL_TOL`]). Numerical parameter, `assumed`
/// (`docs/data-provenance.md`). A cell fires where `Γ` reaches its
/// `E_i / h_i`, and `E_i <= 53 ln 2 ≈ 36.7`, so the cap is far above the
/// variate scale for any weight `h_i` above about `0.04`; beyond it the fixed
/// quadrature of a steep exponential rate loses the accuracy the check
/// needs, where no result can change (#217).
pub const CUMULATIVE_GAMMA_CAP: f64 = 1.0e3;

/// Iteration cap of the bisection (far above the ~45 halvings that
/// [`TIME_REL_TOL`] needs).
const MAX_BISECTIONS: usize = 200;

/// Cap on the halving or doubling steps of the bracket search; `2^±2100`
/// spans every positive finite `f64`.
const MAX_BRACKET_STEPS: usize = 2100;

/// Temperature bins of the early-exit bound on [`Path::PerCellTimeChange`]
/// (module documentation, "Per-cell temperature") and of the binned
/// selection on [`Path::BinnedHazards`] ("Binned selection"). More bins give a
/// tighter bound for a wide temperature range at the cost of one envelope
/// integral per bin per final event. Numerical parameter, `assumed`
/// (`docs/data-provenance.md`); it changes the cost, never the result.
pub const BOUND_BINS: usize = 16;

/// Relative inflation of the envelope rate of a bound bin, so that a rate
/// at an inner temperature that rounds a few ulp above the envelope is
/// still bounded. Numerical parameter, `assumed`
/// (`docs/data-provenance.md`); a larger value only costs root solves.
pub const BOUND_RATE_SLACK: f64 = 1.0e-12;

/// Relative margin on the candidate time when testing the bound: a root is
/// found to within `2 · TIME_REL_TOL` of itself (the bracket's upper end is
/// at most twice the root), so an unsolved cell that cannot fire before
/// `τ (1 + 4 · TIME_REL_TOL)` has a solved time above `τ`. Numerical
/// parameter, `assumed` (`docs/data-provenance.md`).
pub const BOUND_TIME_SLACK: f64 = 4.0 * TIME_REL_TOL;

/// The unit-exponential variate `E = -ln(1 - u)` of `cell` in `sample` of the
/// run `seed`, from the first uniform draw of `rng::stream(seed, sample,
/// cell)`. Finite and at most `53 ln 2 ≈ 36.74`.
///
/// ```
/// let e = frenkel::integrator::variate(7, 0, 3);
/// assert!(e >= 0.0 && e < 36.8);
/// assert_eq!(e.to_bits(), frenkel::integrator::variate(7, 0, 3).to_bits());
/// ```
#[must_use]
pub fn variate(seed: u64, sample: u32, cell: u32) -> f64 {
    let u = uniform(&mut stream(seed, sample, cell));
    // ln(1 - u) via ln_1p for accuracy at small u.
    -(-u).ln_1p()
}

/// A stress profile: the drive applied to every cell (uniform in M2) as a
/// function of time and, for state-dependent stresses, of the defect set
/// ([`Stress::drive_at`]). The stress modes of design note section 6,
/// constant voltage, voltage ramp and constant current, are in
/// [`crate::stress`]; [`ConstantStress`] is the minimal one.
pub trait Stress: Send + Sync {
    /// The drive at time `t` (s) with `defects` defective cells. A stress
    /// that is not state-dependent ignores `defects`. A state-dependent stress
    /// may need the cells, not a bare count, and may refuse (panic on) a
    /// positive `defects`; call [`Stress::drive_at`] for it.
    ///
    /// Whether [`Drive::current_density`] is set should not change with `t`
    /// or `defects`. The integrator reads it once, from `drive_at(0.0, &[])`, to
    /// decide whether a sample reports `Q_BD`. A drive that leaves it unset at
    /// a later time contributes `J = 0` to `Q_BD` there; one that sets it only
    /// after `t = 0` gives no `Q_BD`. Neither panics.
    fn drive(&self, t: f64, defects: u32) -> Drive;

    /// The left limit of the drive at `t` (s), `lim_{s→t⁻} drive(s)`, with
    /// `defects` defective cells. [`Stress::drive`] is right-continuous at a
    /// breakpoint: `drive(b)` is the value after a jump at `b`. A segment
    /// that ends in a jump reaches its end value only in the limit `b⁻`, so
    /// the separable path checks validity at `drive_before(b)` as well as
    /// `drive(b)` (#141). A stress whose drive can jump at a breakpoint
    /// while it varies across the segment before it overrides this to return
    /// that segment's end value. Default: `self.drive(t, defects)`, exact
    /// for a stress that is continuous or constant between breakpoints
    /// (the start value of a constant segment is already checked).
    ///
    /// Away from the breakpoints the drive is continuous, so an override
    /// should return `drive(t, defects)` there.
    fn drive_before(&self, t: f64, defects: u32) -> Drive {
        self.drive(t, defects)
    }

    /// The drive at time `t` (s) with the defective cells `defects` (M1
    /// cell indices, in the order they became defects). The next-reaction
    /// path calls this (through [`Stress::try_drive_at`]) rather than
    /// [`Stress::drive`], so a stress that needs the defect *set*, not only
    /// its size, can read it. Default: `self.drive(t, defects.len())`, so a
    /// stress that does not override it behaves exactly as before.
    ///
    /// # Panics
    ///
    /// The default panics if `defects.len()` exceeds `u32::MAX`, which no
    /// lattice reaches.
    fn drive_at(&self, t: f64, defects: &[u32]) -> Drive {
        self.drive(
            t,
            u32::try_from(defects.len()).expect("defect count fits u32"),
        )
    }

    /// The fallible form of [`Stress::drive_at`], for a state-dependent
    /// stress whose drive may not exist for some defect set (constant
    /// current with no operating point, [`crate::stress::ConstantCurrent`]).
    /// Default: `Ok(self.drive_at(t, defects))`.
    ///
    /// # Errors
    ///
    /// [`StressFailure`] when the stress cannot be applied to this defect
    /// set. The integrator then stops the sample at this point:
    /// [`SampleResult::t_bd`] is `None` and [`SampleResult::stress_failure`]
    /// records the failure.
    fn try_drive_at(&self, t: f64, defects: &[u32]) -> Result<Drive, StressFailure> {
        Ok(self.drive_at(t, defects))
    }

    /// True if [`Stress::drive`] (or [`Stress::drive_at`]) reads `defects`.
    /// Such a stress always runs on the next-reaction path.
    fn is_state_dependent(&self) -> bool {
        false
    }

    /// True if the drive is constant in `t` between consecutive
    /// [`Stress::breakpoints`]. Required by the next-reaction path.
    fn is_piecewise_constant(&self) -> bool;

    /// Times (s), strictly increasing and positive, at which the drive may
    /// jump or change direction. Between breakpoints every drive entry must
    /// be monotone in `t`, so that checking validity at the segment ends
    /// covers the segment. Default: none.
    fn breakpoints(&self) -> &[f64] {
        &[]
    }

    /// The time (s) at which the stress stops. A sample that has not broken
    /// down by then is reported as not broken down. Default: never.
    fn end_time(&self) -> f64 {
        f64::INFINITY
    }
}

/// A drive held constant for all time.
///
/// ```
/// use frenkel::integrator::{ConstantStress, Stress};
/// use frenkel::kinetics::Drive;
///
/// let s = ConstantStress(Drive::new(300.0).with_field(1.0e9));
/// assert_eq!(s.drive(5.0, 3).field, Some(1.0e9));
/// assert!(s.is_piecewise_constant());
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConstantStress(pub Drive);

impl Stress for ConstantStress {
    fn drive(&self, _t: f64, _defects: u32) -> Drive {
        self.0
    }

    fn is_piecewise_constant(&self) -> bool {
        true
    }
}

/// Why a sample stopped before breakdown and before the end of the stress:
/// a state-dependent stress could not supply a drive
/// ([`Stress::try_drive_at`]), or, on [`Path::BinnedHazards`] only, one of
/// that method's own stops (module documentation, "Binned selection"). A
/// sample that meets one stops there and reports it in
/// [`SampleResult::stress_failure`]; it is never a panic, never a clamped
/// drive and never a clamped acceptance.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StressFailure {
    /// The stress has no operating point with this many defects (constant
    /// current: the target current is not reached within the voltage bound,
    /// or the solve ends on a jump of the stack current). Any refusal of the
    /// stack is mapped to this variant, whichever `StackError` it was.
    NoOperatingPoint {
        /// Defective cells when the failure occurred.
        defects: u32,
    },
    /// [`Path::BinnedHazards`]: a proposed cell's rate is above its bin's
    /// bound (or is NaN), so the law's
    /// [`GenerationRate::monotone_in_temperature`] declaration is false.
    FalseMonotonicity {
        /// Defective cells when the failure occurred.
        defects: u32,
        /// The proposed cell.
        cell: u32,
    },
    /// [`Path::BinnedHazards`]: an accepted event tied with the previous one
    /// in time, and the next `f64` above it is not before the end of the
    /// stress segment, so it cannot be moved inside the segment.
    TieAtBreakpoint {
        /// Defective cells when the failure occurred.
        defects: u32,
    },
    /// [`Path::BinnedHazards`]: a bin's rate bound, or their sum, is not a
    /// finite non-negative number.
    BoundNotFinite {
        /// Defective cells when the failure occurred.
        defects: u32,
    },
}

impl fmt::Display for StressFailure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoOperatingPoint { defects } => {
                write!(
                    f,
                    "the stress has no operating point with {defects} defects"
                )
            }
            Self::FalseMonotonicity { defects, cell } => write!(
                f,
                "the rate of cell {cell} is above its temperature bin's bound with {defects} \
                 defects: the law's monotonicity declaration is false"
            ),
            Self::TieAtBreakpoint { defects } => write!(
                f,
                "an event tied with the previous one at {defects} defects and cannot be moved \
                 inside the stress segment"
            ),
            Self::BoundNotFinite { defects } => write!(
                f,
                "a temperature bin's rate bound is not finite with {defects} defects"
            ),
        }
    }
}

impl std::error::Error for StressFailure {}

/// A closed-form `Γ(t) = ∫₀ᵗ g` for the separable path.
pub type Cumulative<'a> = &'a (dyn Fn(f64) -> f64 + Sync);

/// Which integration path a [`Problem`] runs.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Path {
    /// Exact time change with one `Γ⁻¹` solve per sample.
    TimeChange,
    /// Next-reaction loop with rate updates at each drive change.
    NextReaction,
    /// One unconsumed hazard per cell, for a law without a temperature
    /// scaling under a non-uniform temperature (module documentation,
    /// "Per-cell temperature").
    PerCellHazards,
    /// One random time change `Γ_i(τ_i) = E_i` per cell, for a law without
    /// a temperature scaling under a non-uniform temperature and a stress
    /// that is not piecewise constant (a ramp); module documentation,
    /// "Per-cell temperature" (issue #173).
    PerCellTimeChange,
    /// Composition-rejection over static temperature bins, the opt-in of
    /// [`Problem::with_binned_selection`] for a `General` law under a
    /// non-uniform temperature and a state-dependent piecewise-constant
    /// stress; module documentation, "Binned selection" (issue #243).
    BinnedHazards,
}

/// Why [`Problem::with_binned_selection`] refused a problem: the binned
/// selection runs only on case (b) of `docs/design/m10-events.md` (section
/// 5.6), and every other problem keeps its own path.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BinnedRefusal {
    /// No per-cell temperature field, or a uniform one: nothing to bin.
    UniformTemperature,
    /// The law declares [`TemperatureScaling::Arrhenius`]: it is on the
    /// shared clock already and is not run as a `General` law.
    ArrheniusLaw,
    /// The law does not declare
    /// [`GenerationRate::monotone_in_temperature`], so no bin bound holds.
    NotMonotone,
    /// The stress is not piecewise constant (a ramp).
    NotPiecewiseConstant,
    /// The stress is not state-dependent: its path refreshes per segment,
    /// not per event, already.
    NotStateDependent,
    /// Joule feedback is set ([`Problem::with_joule_feedback`]): a heat
    /// solve moves `T_i`, so the bins are not static.
    JouleFeedback,
    /// A refresh tolerance `δ > 0` is set
    /// ([`Problem::with_refresh_tolerance`]), an approximation of the
    /// per-cell path that the exact method does not reproduce.
    RefreshTolerance,
    /// A non-uniform dielectric field map ([`Problem::with_fields`]). A
    /// uniform map, with or without conductor cells, is accepted.
    NonUniformField,
}

impl fmt::Display for BinnedRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::UniformTemperature => "no non-uniform temperature field to bin",
            Self::ArrheniusLaw => "the law has an Arrhenius temperature scaling",
            Self::NotMonotone => "the law does not declare a rate monotone in temperature",
            Self::NotPiecewiseConstant => "the stress is not piecewise constant",
            Self::NotStateDependent => "the stress is not state-dependent",
            Self::JouleFeedback => "Joule feedback is set",
            Self::RefreshTolerance => "a refresh tolerance above zero is set",
            Self::NonUniformField => "the field map is not uniform",
        })
    }
}

/// Why a [`Problem`] or a [`run`] was refused.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum IntegratorError {
    /// The stress's drive lacks an entry the law reads
    /// ([`crate::kinetics::DriveKind::check`], run once up front).
    MissingDrive(MissingDrive),
    /// The next-reaction path needs a piecewise-constant drive, and the
    /// stress is not.
    NotPiecewiseConstant,
    /// The sample indices `first .. first + count` go past `u32::MAX`.
    TooManySamples {
        /// First sample index.
        first: u32,
        /// Number of samples asked for.
        count: u64,
    },
    /// The temperature field does not have one entry per lattice cell.
    TemperatureCount {
        /// Cells in the lattice.
        expected: usize,
        /// Entries given.
        found: usize,
    },
    /// A temperature (K) is not finite and positive. `cell` is `None` for
    /// the stress's own temperature, the reference of the shared clock.
    BadTemperature {
        /// The cell, or `None` for the reference.
        cell: Option<u32>,
        /// The value.
        value: f64,
    },
    /// The Arrhenius weight of a cell overflows to infinity or underflows
    /// to zero: its temperature is too far from the reference for `f64`.
    WeightOutOfRange {
        /// The cell.
        cell: u32,
        /// Its temperature, K.
        temperature: f64,
    },
    /// The law declares no temperature scaling, the temperature is not
    /// uniform, and the stress is state-dependent but not piecewise
    /// constant. [`Problem::new`] already refuses such a stress with
    /// [`IntegratorError::NotPiecewiseConstant`], so this is a guard that
    /// [`Problem::with_temperatures`] does not reach today. A ramp
    /// ([`Path::PerCellTimeChange`], issue #173) and a state-dependent
    /// stress ([`Path::PerCellHazards`], issue #180) are both accepted.
    NonUniformTemperature,
    /// The field map does not have one entry per lattice cell.
    FieldCount {
        /// Cells in the lattice.
        expected: usize,
        /// Entries given.
        found: usize,
    },
    /// A cell field (V/m) is not finite and positive, or `cell` is `None`
    /// and the stress's own field at `t = 0`, the reference `E_ref`, is not
    /// set (`value` is NaN then) or not finite and positive.
    BadField {
        /// The cell, or `None` for the reference.
        cell: Option<u32>,
        /// The value.
        value: f64,
    },
    /// The weight `h_E,i · h_T,i` of a dielectric cell overflows to
    /// infinity or underflows to zero: its field is too far from `E_ref`
    /// for `f64` (with its temperature weight, if any).
    FieldWeightOutOfRange {
        /// The cell.
        cell: u32,
        /// Its field, V/m.
        field: f64,
    },
    /// The law declares no power-law field scaling (or is not separable),
    /// the dielectric field is not uniform, and the stress is
    /// state-dependent or not piecewise constant. The field sibling of
    /// [`IntegratorError::NonUniformTemperature`]; not approximated.
    NonUniformField,
    /// A field map that is not a no-op (a conductor cell, a non-uniform
    /// dielectric field, or a uniform one off `E_ref`) on
    /// [`Path::PerCellTimeChange`], which reads only the temperatures and
    /// would drop it. Refused whichever of [`Problem::with_fields`] and
    /// [`Problem::with_temperatures`] is called last (module documentation,
    /// "Per-cell field").
    FieldOnPerCellTimeChange,
    /// The refresh tolerance of [`Problem::with_refresh_tolerance`] is not
    /// finite and non-negative.
    BadRefreshTolerance(f64),
    /// [`Problem::with_joule_feedback`] was called without a temperature
    /// field ([`Problem::with_temperatures`]) to start from.
    FeedbackNeedsTemperatures,
    /// The power threshold `epsilon_P` of [`Problem::with_joule_feedback`]
    /// is not finite and non-negative.
    BadPowerThreshold(f64),
    /// The closed form of [`Problem::with_cumulative`] disagrees with the
    /// quadrature of the shared clock (the stress's drive at
    /// [`Problem::reference_temperature`], with the field scaled by
    /// `E_u / E_ref` under a uniform field map) by more than
    /// [`CUMULATIVE_REL_TOL`] at a probe time of [`run`]: it was most
    /// likely written for another temperature or field.
    CumulativeReference {
        /// The temperature, K, at which the closed form must be `Γ`;
        /// `None` without a temperature field (the stress's own).
        expected_k: Option<f64>,
        /// The factor on the stress's field at which the closed form must
        /// be `Γ`: `E_u / E_ref` under a uniform field map, else `1`.
        field_scale: f64,
        /// The largest `|Γ_closed − Γ_quad| / max(|Γ_closed|, |Γ_quad|)`
        /// over the probes (NaN if the closed form is NaN or infinite where
        /// the quadrature is finite).
        relative_error: f64,
    },
    /// [`Problem::with_binned_selection`] refused the problem, or a later
    /// builder call made it a case the binned selection does not cover.
    BinnedSelection(BinnedRefusal),
}

impl fmt::Display for IntegratorError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingDrive(m) => write!(f, "{m}"),
            Self::NotPiecewiseConstant => f.write_str(
                "the next-reaction path needs a stress that is constant between breakpoints",
            ),
            Self::TooManySamples { first, count } => TooManySamples {
                first: *first,
                count: *count,
            }
            .fmt(f),
            Self::TemperatureCount { expected, found } => {
                write!(f, "{found} temperatures for {expected} cells")
            }
            Self::BadTemperature {
                cell: Some(c),
                value,
            } => {
                write!(
                    f,
                    "temperature {value} K of cell {c} is not finite and positive"
                )
            }
            Self::BadTemperature { cell: None, value } => write!(
                f,
                "reference temperature {value} K of the stress is not finite and positive"
            ),
            Self::WeightOutOfRange { cell, temperature } => write!(
                f,
                "Arrhenius weight of cell {cell} at {temperature} K is outside the range of f64"
            ),
            Self::NonUniformTemperature => f.write_str(
                "a law without a temperature scaling under a non-uniform temperature needs a \
                 stress that is not state-dependent unless it is piecewise constant",
            ),
            Self::FieldCount { expected, found } => {
                write!(f, "{found} fields for {expected} cells")
            }
            Self::BadField {
                cell: Some(c),
                value,
            } => write!(
                f,
                "field {value} V/m of cell {c} is not finite and positive"
            ),
            Self::BadField { cell: None, value } => write!(
                f,
                "reference field {value} V/m of the stress is not set or not finite and positive"
            ),
            Self::FieldWeightOutOfRange { cell, field } => write!(
                f,
                "field weight of cell {cell} at {field} V/m is outside the range of f64"
            ),
            Self::NonUniformField => f.write_str(
                "a law without a power-law field scaling under a non-uniform field needs a \
                 piecewise-constant stress that is not state-dependent",
            ),
            Self::FieldOnPerCellTimeChange => f.write_str(
                "the per-cell time change (a law without a temperature scaling under a \
                 non-uniform temperature and a ramp) takes no conductor cells and no field \
                 other than a uniform one at the stress's field at t = 0",
            ),
            Self::BadRefreshTolerance(d) => {
                write!(f, "refresh tolerance {d} is not finite and non-negative")
            }
            Self::FeedbackNeedsTemperatures => f.write_str(
                "Joule feedback starts from a temperature field: call with_temperatures first",
            ),
            Self::BadPowerThreshold(e) => {
                write!(f, "power threshold {e} is not finite and non-negative")
            }
            Self::CumulativeReference {
                expected_k,
                field_scale,
                relative_error,
            } => {
                f.write_str("the closed-form cumulative rate is not the shared clock's (")?;
                match expected_k {
                    Some(t) => write!(f, "reference temperature {t} K")?,
                    None => f.write_str("the stress's temperature")?,
                }
                write!(
                    f,
                    ", field scaled by {field_scale}; relative error {relative_error:e} \
                     against quadrature)"
                )
            }
            Self::BinnedSelection(r) => write!(f, "binned selection refused: {r}"),
        }
    }
}

impl std::error::Error for IntegratorError {}

impl From<MissingDrive> for IntegratorError {
    fn from(m: MissingDrive) -> Self {
        Self::MissingDrive(m)
    }
}

/// The electro-thermal loop of a sample (issue #172; module documentation,
/// "Joule-power feedback"): the power the defect set injects, and the
/// temperature field that power makes. Implemented by the caller from M4's
/// operating point (`conduction::stack::StackIv`) and
/// [`crate::thermal::field::HeatField`] mapped by
/// [`crate::thermal::coupling::LatticeOnGrid`]; the integrator owns only the
/// decision of when to ask for a new field.
///
/// Both methods must be pure functions of their arguments (the same bits for
/// the same input, on every thread), because samples run in parallel and
/// each calls them.
pub trait JouleFeedback: Sync {
    /// The total injected power `P = v_c * i_total`, W, at `drive` with the
    /// cells in `defects` (event order) defective. The refresh rule reads
    /// only this number.
    ///
    /// # Errors
    ///
    /// A [`StressFailure`] when there is no operating point; the sample
    /// stops there (reported, never clamped).
    fn power(&self, drive: &Drive, defects: &[u32]) -> Result<f64, StressFailure>;

    /// Writes `T_i`, K, of every lattice cell (lattice order, finite and
    /// positive) into `out`, for the same inputs as [`JouleFeedback::power`].
    /// One heat solve.
    ///
    /// # Errors
    ///
    /// As [`JouleFeedback::power`].
    fn temperatures(
        &self,
        drive: &Drive,
        defects: &[u32],
        out: &mut [f64],
    ) -> Result<(), StressFailure>;
}

/// A feedback model and its refresh threshold `epsilon_P`.
#[derive(Clone, Copy)]
struct Feedback<'a> {
    model: &'a dyn JouleFeedback,
    epsilon: f64,
}

/// True if `now` differs from `last` by more than `epsilon` times `|last|`.
/// At `last = 0` any change counts and no division is made; `0 -> 0` is not
/// a change.
fn power_moved(last: f64, now: f64, epsilon: f64) -> bool {
    (now - last).abs() > epsilon * last.abs()
}

/// The per-cell temperature of a [`Problem`] (module documentation,
/// "Per-cell temperature"), validated once per problem. It borrows the
/// caller's array so that [`Problem`] stays `Copy`.
#[derive(Clone, Copy)]
struct Thermal<'a> {
    /// `T_i`, K, one per lattice cell.
    temperatures: &'a [f64],
    /// `T_ref`, K: the temperature at which the shared clock `g` is
    /// evaluated.
    reference: f64,
    /// The lowest and highest `T_i`, K, for the validity checks.
    min: f64,
    max: f64,
    /// The declared scaling when the weights `h_i` are not all exactly `1`;
    /// `None` otherwise. Every weight was checked to be a positive finite
    /// `f64` in [`Problem::with_temperatures`].
    weighted: Option<TemperatureScaling>,
    /// [`Path::PerCellTimeChange`] only: the law passed the monotonicity
    /// check of [`Problem::with_temperatures`], so the early-exit bound is
    /// used. `false` on every other path.
    early_exit: bool,
}

impl fmt::Debug for Thermal<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Thermal")
            .field("cells", &self.temperatures.len())
            .field("reference", &self.reference)
            .field("min", &self.min)
            .field("max", &self.max)
            .field("weighted", &self.weighted)
            .field("early_exit", &self.early_exit)
            .finish()
    }
}

impl Thermal<'_> {
    /// `h_T,i` of cell `cell`, or `None` when every weight is `1`. The same
    /// formula and inputs every call, so the same bits.
    fn weight(&self, cell: u32) -> Option<f64> {
        let scaling = self.weighted?;
        let t = self.temperatures[cell as usize];
        Some(scaling.weight(self.reference, t).expect("Arrhenius"))
    }
}

/// The per-cell field of a [`Problem`] (module documentation, "Per-cell
/// field"), validated once per problem in [`Problem::with_fields`]. Borrowed,
/// like [`Thermal`], so that [`Problem`] stays `Copy`.
#[derive(Clone, Copy)]
struct Fields<'a> {
    /// `E_i`, V/m, one per lattice cell; `None` for a conductor cell.
    fields: &'a [Option<f64>],
    /// `E_ref`, V/m: the stress's field at `t = 0`, at which the map holds.
    reference: f64,
    /// The factor on the stress's field that gives the clock's field:
    /// `E_u / E_ref` when every dielectric cell has the same field `E_u`,
    /// else `1`.
    clock_scale: f64,
    /// The declared exponent `n` when the dielectric field is not uniform
    /// and the weights are `(E_i / E_ref)^n`; `None` otherwise.
    exponent: Option<f64>,
    /// True if some cell is a conductor (weight `0`).
    conductors: bool,
    /// The lowest and highest `E_i / E_ref` over the dielectric cells, for
    /// the validity checks; `None` without a dielectric cell.
    ratios: Option<(f64, f64)>,
}

impl fmt::Debug for Fields<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Fields")
            .field("cells", &self.fields.len())
            .field("reference", &self.reference)
            .field("clock_scale", &self.clock_scale)
            .field("exponent", &self.exponent)
            .field("conductors", &self.conductors)
            .field("ratios", &self.ratios)
            .finish()
    }
}

impl Fields<'_> {
    /// `h_E,i` of cell `cell`, or `None` when every weight is `1`: `0` for
    /// a conductor, `(E_i / E_ref)^n` under a non-uniform field, `1`
    /// otherwise.
    fn weight(&self, cell: u32) -> Option<f64> {
        if self.exponent.is_none() && !self.conductors {
            return None;
        }
        Some(match self.fields[cell as usize] {
            None => 0.0,
            Some(e) => self.exponent.map_or(1.0, |n| (e / self.reference).powf(n)),
        })
    }
}

/// The key of a cell with variate `e` and weight `h` on the shared clock:
/// `e / h`, and `+∞` (never fires) for `h = 0`, so that a conductor with a
/// zero variate gets no `0 / 0`.
fn key(e: f64, h: f64) -> f64 {
    if h == 0.0 {
        f64::INFINITY
    } else {
        e / h
    }
}

/// A law under a stress on a lattice: everything a sample needs except the
/// seed and sample index. A per-cell temperature field
/// ([`Problem::with_temperatures`]) is borrowed, not copied.
#[derive(Clone, Copy)]
pub struct Problem<'a> {
    lattice: Lattice,
    rule: NeighbourRule,
    law: &'a dyn GenerationRate,
    stress: &'a dyn Stress,
    cumulative: Option<Cumulative<'a>>,
    path: Path,
    thermal: Option<Thermal<'a>>,
    fields: Option<Fields<'a>>,
    refresh_tolerance: f64,
    feedback: Option<Feedback<'a>>,
    /// The opt-in of [`Problem::with_binned_selection`]; checked again by
    /// every later builder call.
    binned: bool,
}

impl fmt::Debug for Problem<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Problem")
            .field("lattice", &self.lattice)
            .field("rule", &self.rule)
            .field("law", &self.law.name())
            .field("closed_form_cumulative", &self.cumulative.is_some())
            .field("path", &self.path)
            .field("thermal", &self.thermal)
            .field("fields", &self.fields)
            .field("refresh_tolerance", &self.refresh_tolerance)
            .field("power_threshold", &self.feedback.map(|f| f.epsilon))
            .field("binned", &self.binned)
            .finish()
    }
}

impl<'a> Problem<'a> {
    /// Sets up `law` under `stress` on `lattice` with neighbour rule `rule`,
    /// and picks the [`Path`]: [`Path::TimeChange`] for a separable law under
    /// a stress that is not state-dependent, [`Path::NextReaction`]
    /// otherwise.
    ///
    /// # Errors
    ///
    /// [`IntegratorError::MissingDrive`] if the drive at `t = 0` lacks an
    /// entry the law reads (checked once, here);
    /// [`IntegratorError::NotPiecewiseConstant`] if the next-reaction path
    /// is needed and the stress is not piecewise constant.
    pub fn new(
        lattice: Lattice,
        rule: NeighbourRule,
        law: &'a dyn GenerationRate,
        stress: &'a dyn Stress,
    ) -> Result<Self, IntegratorError> {
        law.drive_kind().check(&stress.drive_at(0.0, &[]))?;
        let path = if law.is_separable() && !stress.is_state_dependent() {
            Path::TimeChange
        } else {
            Path::NextReaction
        };
        if path == Path::NextReaction && !stress.is_piecewise_constant() {
            return Err(IntegratorError::NotPiecewiseConstant);
        }
        Ok(Self {
            lattice,
            rule,
            law,
            stress,
            cumulative: None,
            path,
            thermal: None,
            fields: None,
            refresh_tolerance: 0.0,
            feedback: None,
            binned: false,
        })
    }

    /// Gives every cell its own static temperature, K, one entry per lattice
    /// cell in lattice order, and picks the case of the module documentation
    /// ("Per-cell temperature"): uniform, weighted shared clock,
    /// [`Path::PerCellHazards`] (piecewise-constant stress) or
    /// [`Path::PerCellTimeChange`] (a ramp). For the last it also checks the
    /// declaration ([`GenerationRate::monotone_in_temperature`]) and the
    /// assumption of the early-exit bound ([`Problem::early_exit`]); the
    /// bound is used only if the law declares it and the check passes. The
    /// check costs one rate evaluation per cell per checked drive, once,
    /// and none for a law that does not declare.
    ///
    /// The reference `T_ref` of the weighted clock is the stress's
    /// temperature at `t = 0`; for a uniform field it is the field's value.
    /// A closed form set with [`Problem::with_cumulative`] must be `Γ` at
    /// [`Problem::reference_temperature`].
    ///
    /// # Errors
    ///
    /// [`IntegratorError::TemperatureCount`] for the wrong length,
    /// [`IntegratorError::BadTemperature`] for a value (or a stress
    /// temperature, when it is used as the reference) that is not finite
    /// and positive, [`IntegratorError::WeightOutOfRange`] for a weight
    /// that is not a positive finite `f64`,
    /// [`IntegratorError::NonUniformTemperature`] for a state-dependent
    /// stress that is not piecewise constant (a guard; [`Problem::new`]
    /// refuses it first), and
    /// [`IntegratorError::FieldOnPerCellTimeChange`] if this picks
    /// [`Path::PerCellTimeChange`] under a field map of
    /// [`Problem::with_fields`] that is not a no-op.
    pub fn with_temperatures(mut self, temperatures: &'a [f64]) -> Result<Self, IntegratorError> {
        let cells = self.lattice.cell_count() as usize;
        if temperatures.len() != cells {
            return Err(IntegratorError::TemperatureCount {
                expected: cells,
                found: temperatures.len(),
            });
        }
        let cell_id = |i: usize| u32::try_from(i).expect("lattice cells fit u32");
        let positive = |t: f64| t.is_finite() && t > 0.0;
        if let Some(i) = temperatures.iter().position(|&t| !positive(t)) {
            return Err(IntegratorError::BadTemperature {
                cell: Some(cell_id(i)),
                value: temperatures[i],
            });
        }
        let min = temperatures.iter().copied().fold(f64::INFINITY, f64::min);
        let max = temperatures.iter().copied().fold(0.0, f64::max);
        let mut thermal = Thermal {
            temperatures,
            reference: min,
            min,
            max,
            weighted: None,
            early_exit: false,
        };
        if min != max {
            let reference = self.stress.drive_at(0.0, &[]).temperature;
            if !positive(reference) {
                return Err(IntegratorError::BadTemperature {
                    cell: None,
                    value: reference,
                });
            }
            thermal.reference = reference;
            let scaling = self.law.temperature_scaling();
            if scaling == TemperatureScaling::General {
                if self.stress.is_piecewise_constant() {
                    self.path = Path::PerCellHazards;
                } else if self.stress.is_state_dependent() {
                    // A state-dependent stress that is not piecewise
                    // constant is not accepted by `Problem::new` either;
                    // refuse it here rather than rely on that.
                    return Err(IntegratorError::NonUniformTemperature);
                } else {
                    self.path = Path::PerCellTimeChange;
                    // The law's declaration carries the soundness argument;
                    // the spot check guards against a false declaration.
                    thermal.early_exit = self.law.monotone_in_temperature()
                        && envelope_holds(
                            self.law,
                            self.stress,
                            temperatures,
                            min,
                            max,
                            BOUND_BINS,
                        );
                }
            } else {
                let mut all_one = true;
                for (i, &t) in temperatures.iter().enumerate() {
                    let h = scaling.weight(reference, t).expect("Arrhenius");
                    if !(h.is_finite() && h > 0.0) {
                        return Err(IntegratorError::WeightOutOfRange {
                            cell: cell_id(i),
                            temperature: t,
                        });
                    }
                    all_one &= h == 1.0;
                }
                if !all_one {
                    thermal.weighted = Some(scaling);
                }
            }
        }
        self.thermal = Some(thermal);
        self.check_time_change_fields()?;
        self.check_field_weights()?;
        self.recheck_binned()
    }

    /// Gives every cell its own static field, V/m, one entry per lattice
    /// cell in lattice order, `None` for a conductor cell: the
    /// [`crate::fieldmap::CellFields::as_slice`] (or
    /// [`crate::fieldmap::multi_electrode::MultiElectrodeMap::as_slice`]) of
    /// a map solved at the stress's field at `t = 0`, `E_ref`. Cell `i`
    /// reads the stress's drive with its field `E(t)` replaced by
    /// `E(t) · E_i / E_ref`, and a conductor cell never fires. Picks the case of the module
    /// documentation ("Per-cell field"): uniform dielectric field, weighted
    /// shared clock with `h_i = h_E,i · h_T,i`, or [`Path::PerCellHazards`].
    /// May be called before or after [`Problem::with_temperatures`]. On
    /// [`Path::PerCellTimeChange`] only a map with no conductor cell and
    /// every cell at exactly `E_ref` is accepted (it changes nothing).
    ///
    /// **The map must scale with the one applied voltage.** The rescaling
    /// is exact only if every driven potential of the map's problem is
    /// proportional to the stress's voltage and every floating conductor is
    /// uncharged. For a [`crate::fieldmap::multi_electrode::MultiElectrodeMap`]
    /// with a charged floating conductor (field `a_i V + b_i Q_F`) or with
    /// several driven electrodes whose potentials do not all follow the
    /// stress, the map is valid only while the stress stays at `E_ref`, and
    /// every cell field is silently wrong otherwise: this function sees only
    /// the slice and cannot refuse it. Check
    /// [`crate::fieldmap::multi_electrode::MultiElectrodeMap::scales_linearly`]
    /// before passing such a map. Re-solving the map per time step is M4's.
    /// Under a voltage-driven law every dielectric cell sees the same
    /// voltage, so the map only removes the conductor cells.
    ///
    /// # Errors
    ///
    /// [`IntegratorError::FieldCount`] for the wrong length,
    /// [`IntegratorError::BadField`] for a cell field, or a stress field at
    /// `t = 0`, that is not finite and positive (or a stress that sets no
    /// field), [`IntegratorError::FieldWeightOutOfRange`] for a weight that
    /// is not a positive finite `f64`,
    /// [`IntegratorError::NonUniformField`] for the refused case, and
    /// [`IntegratorError::FieldOnPerCellTimeChange`] for a map that is not
    /// a no-op on [`Path::PerCellTimeChange`].
    pub fn with_fields(mut self, fields: &'a [Option<f64>]) -> Result<Self, IntegratorError> {
        let cells = self.lattice.cell_count() as usize;
        if fields.len() != cells {
            return Err(IntegratorError::FieldCount {
                expected: cells,
                found: fields.len(),
            });
        }
        let positive = |e: f64| e.is_finite() && e > 0.0;
        if let Some(i) = fields.iter().position(|f| f.is_some_and(|e| !positive(e))) {
            return Err(IntegratorError::BadField {
                cell: Some(u32::try_from(i).expect("lattice cells fit u32")),
                value: fields[i].expect("a set field"),
            });
        }
        let reference = self.stress.drive_at(0.0, &[]).field.unwrap_or(f64::NAN);
        if !positive(reference) {
            return Err(IntegratorError::BadField {
                cell: None,
                value: reference,
            });
        }
        let dielectric = || fields.iter().flatten().copied();
        let min = dielectric().fold(f64::INFINITY, f64::min);
        let max = dielectric().fold(0.0, f64::max);
        let any = dielectric().next().is_some();
        let mut map = Fields {
            fields,
            reference,
            clock_scale: 1.0,
            exponent: None,
            conductors: fields.iter().any(Option::is_none),
            ratios: any.then(|| (min / reference, max / reference)),
        };
        if min == max {
            map.clock_scale = min / reference;
        } else if any {
            match self.law.field_scaling() {
                FieldScaling::PowerLaw { exponent } if self.law.is_separable() => {
                    map.exponent = Some(exponent);
                }
                _ => {
                    if self.stress.is_state_dependent() || !self.stress.is_piecewise_constant() {
                        return Err(IntegratorError::NonUniformField);
                    }
                    self.path = Path::PerCellHazards;
                }
            }
        }
        self.fields = Some(map);
        self.check_time_change_fields()?;
        self.check_field_weights()?;
        self.recheck_binned()
    }

    /// [`Path::PerCellTimeChange`] reads only the temperatures, so it takes
    /// a field map only when the map changes nothing: no conductor cell and
    /// every cell at exactly `E_ref` (clock scale `1`). Anything else is
    /// refused rather than silently dropped; run by
    /// [`Problem::with_fields`] and [`Problem::with_temperatures`],
    /// whichever is called last.
    fn check_time_change_fields(&self) -> Result<(), IntegratorError> {
        if self.path != Path::PerCellTimeChange {
            return Ok(());
        }
        let Some(map) = self.fields else {
            return Ok(());
        };
        let no_op = !map.conductors
            && map.exponent.is_none()
            && map.ratios == Some((1.0, 1.0))
            && map.clock_scale == 1.0;
        if no_op {
            Ok(())
        } else {
            Err(IntegratorError::FieldOnPerCellTimeChange)
        }
    }

    /// True if the shared clock has keys `E_i / h_i` rather than `E_i`.
    /// Never on the per-cell paths, which read each cell's drive (or, on
    /// [`Path::PerCellTimeChange`], refuse any field that is not a no-op).
    fn is_weighted(&self) -> bool {
        !matches!(
            self.path,
            Path::PerCellHazards | Path::PerCellTimeChange | Path::BinnedHazards
        ) && (self.thermal.is_some_and(|t| t.weighted.is_some())
            || self
                .fields
                .is_some_and(|f| f.exponent.is_some() || f.conductors))
    }

    /// The weight `h_i = h_E,i · h_T,i` of cell `cell` on the shared clock,
    /// each factor `1` where it is not set. The one function that computes
    /// a weight: the integrator calls it inside each key, once per cell and
    /// sample, with no `K`-long array, so it has the same bits in every
    /// sample and on every thread. With no field it is `1 · h_T,i`, the
    /// bits of `h_T,i`.
    fn weight(&self, cell: u32) -> f64 {
        let field = self.fields.and_then(|f| f.weight(cell)).unwrap_or(1.0);
        let thermal = self.thermal.and_then(|t| t.weight(cell)).unwrap_or(1.0);
        field * thermal
    }

    /// Every dielectric cell's weight is a positive finite `f64` (run when
    /// a field is set, by [`Problem::with_fields`] and
    /// [`Problem::with_temperatures`], whichever is called last).
    fn check_field_weights(&self) -> Result<(), IntegratorError> {
        let Some(map) = self.fields else {
            return Ok(());
        };
        if !self.is_weighted() {
            return Ok(());
        }
        for (i, f) in map.fields.iter().enumerate() {
            let Some(field) = *f else {
                continue;
            };
            let cell = u32::try_from(i).expect("lattice cells fit u32");
            let h = self.weight(cell);
            if !(h.is_finite() && h > 0.0) {
                return Err(IntegratorError::FieldWeightOutOfRange { cell, field });
            }
        }
        Ok(())
    }

    /// The drive of the shared clock `g(t)` from the stress's drive `d`:
    /// the temperature `T_ref` with a temperature field, the field scaled by
    /// `E_u / E_ref` under a uniform dielectric field. Without either, `d`
    /// itself (so a run without them is bit-identical to before #66).
    fn clock(&self, d: Drive) -> Drive {
        let d = match self.fields {
            Some(f) => Drive {
                field: d.field.map(|e| e * f.clock_scale),
                ..d
            },
            None => d,
        };
        match self.thermal {
            Some(th) => Drive {
                temperature: th.reference,
                ..d
            },
            None => d,
        }
    }

    /// Sets the relative tolerance `δ` of the lagged rate refresh of
    /// [`Path::PerCellHazards`] under a state-dependent stress (module
    /// documentation, "Per-cell temperature"; default `0`). At `δ = 0`
    /// every vacant cell's rate is refreshed at every event that changes
    /// the drive, which is exact. At `δ > 0` the rates are refreshed only
    /// when some entry of the drive has moved by more than `δ` times its
    /// value at the last refresh, so between refreshes the cells use
    /// slightly stale rates: an approximation, with the error measured in
    /// design note section 5.4. It has no effect on any other path.
    ///
    /// # Errors
    ///
    /// [`IntegratorError::BadRefreshTolerance`] unless `δ` is finite and
    /// not negative.
    pub fn with_refresh_tolerance(mut self, delta: f64) -> Result<Self, IntegratorError> {
        if !(delta.is_finite() && delta >= 0.0) {
            return Err(IntegratorError::BadRefreshTolerance(delta));
        }
        self.refresh_tolerance = delta;
        self.recheck_binned()
    }

    /// Closes the electro-thermal loop (issue #172; module documentation,
    /// "Joule-power feedback"): `model` gives the injected power and the
    /// temperature field for a defect set, and the field is recomputed when
    /// `P` has moved by more than the relative threshold `epsilon_p` since
    /// the last refresh. Call after [`Problem::with_temperatures`]: that
    /// array is the field at zero defects, where every sample starts.
    ///
    /// The path becomes [`Path::PerCellHazards`] (an `Arrhenius` law too:
    /// the weights are no longer static, so the shared clock does not
    /// apply). `epsilon_p = 0` refreshes whenever `P` changes, the fully
    /// coupled reference; a larger value freezes the rates in between, an
    /// approximation whose error is measured in design note section 3.
    ///
    /// # Errors
    ///
    /// [`IntegratorError::FeedbackNeedsTemperatures`] without a field,
    /// [`IntegratorError::BadPowerThreshold`] unless `epsilon_p` is finite
    /// and not negative, [`IntegratorError::NotPiecewiseConstant`] for a
    /// stress that is not piecewise constant.
    pub fn with_joule_feedback(
        mut self,
        model: &'a dyn JouleFeedback,
        epsilon_p: f64,
    ) -> Result<Self, IntegratorError> {
        if self.thermal.is_none() {
            return Err(IntegratorError::FeedbackNeedsTemperatures);
        }
        if !(epsilon_p.is_finite() && epsilon_p >= 0.0) {
            return Err(IntegratorError::BadPowerThreshold(epsilon_p));
        }
        if !self.stress.is_piecewise_constant() {
            return Err(IntegratorError::NotPiecewiseConstant);
        }
        self.path = Path::PerCellHazards;
        self.feedback = Some(Feedback {
            model,
            epsilon: epsilon_p,
        });
        self.recheck_binned()
    }

    /// Opts in to [`Path::BinnedHazards`]: composition-rejection over static
    /// temperature bins (module documentation, "Binned selection"; design
    /// `docs/design/m10-events.md`, sections 5 and 7). Exact in distribution,
    /// not bit-identical to [`Path::PerCellHazards`], which stays the default.
    ///
    /// Accepted only for case (b) of the design note: a non-uniform
    /// temperature field ([`Problem::with_temperatures`]), a
    /// [`TemperatureScaling::General`] law that declares
    /// [`GenerationRate::monotone_in_temperature`], a stress that is
    /// piecewise constant and state-dependent, a refresh tolerance of `0`,
    /// no Joule feedback, and no field map or a uniform one (conductor cells
    /// allowed; they never fire). The builders may be called in any order:
    /// this call checks the problem as it stands, and every later call of
    /// [`Problem::with_temperatures`], [`Problem::with_fields`],
    /// [`Problem::with_refresh_tolerance`] or [`Problem::with_joule_feedback`]
    /// checks it again and fails if the case no longer holds. The opt-in
    /// cannot be cleared by a later call.
    ///
    /// # Limits (not checked)
    ///
    /// - The acceptance of a proposal is at least `min_b r(T_lo,b)/r(T_hi,b)`.
    ///   Over a wide temperature range this is small: `ΔH/k` = 2e4 K over
    ///   300 to 1500 K at 16 bins gives `e^-13.3`, about 6e5 proposals per
    ///   event. The method stays exact but is far slower than the default.
    /// - If a monotone law returns rate 0 for every vacant cell while a bin
    ///   bound is positive, under an infinite stress with no breakpoint left,
    ///   the sample does not terminate (the default path reports no
    ///   breakdown). No in-tree law does this.
    ///
    /// The decision to document and not guard is in the module
    /// documentation, "Binned selection", and in note section 5.3.
    ///
    /// # Errors
    ///
    /// [`IntegratorError::BinnedSelection`] with the first
    /// [`BinnedRefusal`] that applies.
    pub fn with_binned_selection(mut self) -> Result<Self, IntegratorError> {
        self.binned = true;
        self.recheck_binned()
    }

    /// With the binned opt-in set, checks that the problem is still the case
    /// it covers and sets [`Path::BinnedHazards`]; a no-op otherwise.
    fn recheck_binned(mut self) -> Result<Self, IntegratorError> {
        if !self.binned {
            return Ok(self);
        }
        let refuse = |r| Err(IntegratorError::BinnedSelection(r));
        if !self.thermal.is_some_and(|t| t.min != t.max) {
            return refuse(BinnedRefusal::UniformTemperature);
        }
        match self.law.temperature_scaling() {
            TemperatureScaling::General => {}
            TemperatureScaling::Arrhenius { .. } => return refuse(BinnedRefusal::ArrheniusLaw),
        }
        if !self.law.monotone_in_temperature() {
            return refuse(BinnedRefusal::NotMonotone);
        }
        if !self.stress.is_piecewise_constant() {
            return refuse(BinnedRefusal::NotPiecewiseConstant);
        }
        if !self.stress.is_state_dependent() {
            return refuse(BinnedRefusal::NotStateDependent);
        }
        if self.feedback.is_some() {
            return refuse(BinnedRefusal::JouleFeedback);
        }
        if self.refresh_tolerance > 0.0 {
            return refuse(BinnedRefusal::RefreshTolerance);
        }
        if let Some(f) = self.fields {
            let uniform = f.exponent.is_none() && f.ratios.is_none_or(|(lo, hi)| lo == hi);
            if !uniform {
                return refuse(BinnedRefusal::NonUniformField);
            }
        }
        self.path = Path::BinnedHazards;
        Ok(self)
    }

    /// The temperature (K) at which the shared clock `g(t)` is evaluated:
    /// `None` without a temperature field (the stress's own temperature is
    /// used), otherwise `T_ref` of [`Problem::with_temperatures`].
    #[must_use]
    pub fn reference_temperature(&self) -> Option<f64> {
        self.thermal.map(|t| t.reference)
    }

    /// The field `E_ref` (V/m) at which a field map of
    /// [`Problem::with_fields`] holds, the stress's field at `t = 0`; `None`
    /// without a field map.
    #[must_use]
    pub fn reference_field(&self) -> Option<f64> {
        self.fields.map(|f| f.reference)
    }

    /// The weights `h_i = h_E,i · h_T,i` of the weighted shared clock, in
    /// cell order, or `None` when there are none (no field, uniform fields,
    /// every weight `1`, [`Path::PerCellHazards`] or
    /// [`Path::PerCellTimeChange`]). A diagnostic: it allocates on each
    /// call, while the integrator computes the same values by the same
    /// function inside each key.
    #[must_use]
    pub fn weights(&self) -> Option<Vec<f64>> {
        self.is_weighted().then(|| {
            (0..self.lattice.cell_count())
                .map(|c| self.weight(c))
                .collect()
        })
    }

    /// True if [`Path::PerCellTimeChange`] solves the cells lazily behind the
    /// early-exit bound (module documentation, "Per-cell temperature"): the
    /// law declares [`GenerationRate::monotone_in_temperature`] and, on every
    /// drive checked, every cell's rate was found between the rates at the
    /// lowest and the highest temperature of its own bound bin.
    /// `false` on every other path, for a law that makes no declaration, and
    /// when the check failed (a false declaration), in which cases every
    /// cell's root is solved.
    ///
    /// The results equal those of solving every cell, bit for bit, when the
    /// envelope holds at **every** drive of the stress. The declaration
    /// carries that argument: the shipped
    /// [`crate::kinetics::thermochemical_e::ThermochemicalE`] argues it
    /// (module documentation). The check at `t = 0`, the breakpoints and a
    /// finite end time is only a guard against a false declaration, a
    /// necessary condition and not a proof; a third-party law that declares
    /// the property wrongly and passes the guard gets a wrong result.
    #[must_use]
    pub fn early_exit(&self) -> bool {
        self.thermal.is_some_and(|t| t.early_exit)
    }

    /// Uses the closed form `gamma(t) = ∫₀ᵗ rate(drive(t')) dt'` instead of
    /// quadrature on the [`Path::TimeChange`] path. `gamma` must be
    /// non-decreasing with `gamma(0) = 0`. Ignored on the next-reaction path.
    /// With a temperature or field map, `drive` is the shared clock's: at
    /// [`Problem::reference_temperature`], and with the field scaled by
    /// `E_u / E_ref` under a uniform dielectric field `E_u`.
    /// [`run`] checks that ([`IntegratorError::CumulativeReference`]) at
    /// every finite positive breakpoint, at the finite end time (else at
    /// twice the last breakpoint, so the open last segment is crossed), and
    /// where the clock's `Γ` first reaches about `1` (doubling or halving
    /// from `1 / g(0)`, or from `1 s` when `g(0) = 0`; capped at the end
    /// time). A probe where both are `0` (a hold at `0 V`) is skipped, and a
    /// probe where the quadrature is not finite moves earlier. Not checked:
    /// a clock whose `Γ` and closed form are `0` at every probe, or whose
    /// `Γ` is not finite at any positive time ([`CUMULATIVE_REL_TOL`]).
    #[must_use]
    pub fn with_cumulative(mut self, gamma: Cumulative<'a>) -> Self {
        self.cumulative = Some(gamma);
        self
    }

    /// The path [`run`] takes.
    #[must_use]
    pub const fn path(&self) -> Path {
        self.path
    }

    /// The lattice.
    #[must_use]
    pub const fn lattice(&self) -> &Lattice {
        &self.lattice
    }
}

/// One defect event of a sample.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Event {
    /// Time (s) at which the cell became a defect.
    pub time: f64,
    /// The cell.
    pub cell: u32,
}

/// The outcome of one Monte Carlo sample.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleResult {
    /// The sample index.
    pub sample: u32,
    /// Time to breakdown (s), or `None` if the sample did not break down
    /// before [`Stress::end_time`] or the rate stayed zero.
    pub t_bd: Option<f64>,
    /// Charge to breakdown `∫₀^{t_BD} J dt` (C/m²), or `None` without
    /// breakdown or when the stress sets no current density.
    pub q_bd: Option<f64>,
    /// Defective cells at breakdown (`k`), or at the end of the stress.
    pub defects: u32,
    /// The cell whose defect caused breakdown.
    pub last_defect: Option<u32>,
    /// Every quantity found outside the law's [`Validity`] in this sample
    /// (the first violation of each quantity, in the order found).
    pub out_of_range: Vec<OutOfRange>,
    /// False when the law's `lambda_ref` is `assumed` (or absent), so the
    /// absolute times and charges are uncalibrated and only ratios between
    /// conditions are meaningful (design note section 3; M6 calibrates).
    pub time_calibrated: bool,
    /// Set when the stress could not supply a drive
    /// ([`Stress::try_drive_at`]), or on [`Path::BinnedHazards`] when one of
    /// that method's stops was met ([`StressFailure`]); the sample stopped
    /// there, with
    /// [`SampleResult::t_bd`] `None` and [`SampleResult::defects`] the
    /// defects present at that point. `None` otherwise.
    pub stress_failure: Option<StressFailure>,
}

/// Collects out-of-range reports, one per quantity.
struct Report {
    validity: Validity,
    found: Vec<OutOfRange>,
    /// The lowest and highest cell temperature, checked in place of the
    /// drive's own when a temperature field is set.
    temperatures: Option<(f64, f64)>,
    /// The lowest and highest `E_i / E_ref` of the dielectric cells, by
    /// which the drive's field is scaled when a field map is set.
    fields: Option<(f64, f64)>,
}

impl Report {
    fn new(
        validity: Validity,
        lattice: &Lattice,
        temperatures: Option<(f64, f64)>,
        fields: Option<(f64, f64)>,
    ) -> Self {
        let found = validity
            .check_thickness(lattice.thickness().value())
            .into_iter()
            .collect();
        Self {
            validity,
            found,
            temperatures,
            fields,
        }
    }

    /// Runs [`Validity::check`], which allocates. Called once per drive
    /// change (see the module documentation); with a temperature or field
    /// map, once at the lowest and, if different, once at the highest cell
    /// temperature and field (each quantity has its own bounds, so the two
    /// corners cover every cell).
    fn check(&mut self, drive: &Drive) {
        let at = |t: Option<f64>, s: Option<f64>| Drive {
            temperature: t.unwrap_or(drive.temperature),
            field: match s {
                Some(s) => drive.field.map(|e| e * s),
                None => drive.field,
            },
            ..*drive
        };
        let lo = at(self.temperatures.map(|t| t.0), self.fields.map(|f| f.0));
        let hi = at(self.temperatures.map(|t| t.1), self.fields.map(|f| f.1));
        self.record(&lo);
        if hi != lo {
            self.record(&hi);
        }
    }

    fn record(&mut self, drive: &Drive) {
        for o in self.validity.check(drive) {
            if !self.found.iter().any(|f| f.quantity == o.quantity) {
                self.found.push(o);
            }
        }
    }
}

/// The segments `[a, b]` of `[0, t]` cut at the stress breakpoints.
fn segments(breakpoints: &[f64], t: f64) -> impl Iterator<Item = (f64, f64)> + '_ {
    let inner = breakpoints
        .iter()
        .copied()
        .filter(move |&b| b > 0.0 && b < t);
    std::iter::once(0.0)
        .chain(inner.clone())
        .zip(inner.chain(std::iter::once(t)))
}

/// Composite fixed-order Gauss–Legendre integral of `f` over `[0, t]`,
/// summed in a fixed order.
fn integrate<F: FnMut(f64) -> f64>(
    gl: &GaussLegendre,
    breakpoints: &[f64],
    t: f64,
    mut f: F,
) -> f64 {
    if t <= 0.0 {
        return 0.0;
    }
    let mut sum = 0.0;
    for (a, b) in segments(breakpoints, t) {
        for (lo, hi) in panel_edges(a, b, QUADRATURE_PANELS) {
            sum += gl.integrate(&mut f, lo, hi);
        }
    }
    sum
}

fn time_calibrated(law: &dyn GenerationRate) -> bool {
    law.parameters()
        .iter()
        .find(|p| p.name == "lambda_ref")
        .is_some_and(|p| !p.parameter.is_assumed())
}

/// The variates of every cell, sorted by `(E, cell)`.
fn sorted_variates<V: Fn(u32) -> f64>(cells: u32, variates: V) -> Vec<(f64, u32)> {
    let mut order: Vec<(f64, u32)> = (0..cells).map(|c| (variates(c), c)).collect();
    order.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    order
}

/// Solves `Γ(t) = e` for `t` on `[0, end]`; `None` if `Γ(end) < e` or `Γ`
/// never reaches `e`.
fn invert<G: Fn(f64) -> f64>(gamma: G, g0: f64, e: f64, end: f64) -> Option<f64> {
    if e <= 0.0 {
        return Some(0.0);
    }
    if e == f64::INFINITY {
        // The key of a cell that never fires (a conductor, weight 0).
        return None;
    }
    // Γ may overflow far past the root; clamp so the bracket stays finite.
    let f = |t: f64| {
        let v = gamma(t);
        assert!(!v.is_nan(), "cumulative rate is NaN at t = {t}");
        v.min(f64::MAX) - e
    };
    if end.is_finite() && f(end) < 0.0 {
        return None;
    }
    let mut h = if g0 > 0.0 && (e / g0).is_finite() {
        e / g0
    } else {
        1.0
    };
    if end.is_finite() {
        h = h.min(end);
    }
    let (lo, hi) = if f(h) >= 0.0 {
        let mut hi = h;
        let mut lo = 0.5 * h;
        let mut steps = 0;
        while lo > 0.0 && f(lo) >= 0.0 && steps < MAX_BRACKET_STEPS {
            hi = lo;
            lo *= 0.5;
            steps += 1;
        }
        (lo, hi)
    } else {
        let mut lo = h;
        let mut hi = 2.0 * h;
        let mut steps = 0;
        loop {
            if end.is_finite() && hi >= end {
                hi = end;
                break;
            }
            if !hi.is_finite() || steps >= MAX_BRACKET_STEPS {
                return None;
            }
            if f(hi) >= 0.0 {
                break;
            }
            lo = hi;
            hi *= 2.0;
            steps += 1;
        }
        (lo, hi)
    };
    let tol = (hi * TIME_REL_TOL).max(f64::MIN_POSITIVE);
    Some(bisect(f, lo, hi, tol, MAX_BISECTIONS).expect("Γ is continuous and bracketed"))
}

/// The integration of one sample with the variates supplied by `variates`
/// (the seam the tie-break test uses). Records the events if `events` is
/// `Some`. [`Path::BinnedHazards`] reads no per-cell variate: it draws from
/// the streams of `seed` and adds its proposals to `proposals` if `Some`.
#[allow(clippy::too_many_lines)]
fn integrate_sample<V: Fn(u32) -> f64>(
    problem: &Problem<'_>,
    gl: &GaussLegendre,
    seed: u64,
    sample: u32,
    variates: V,
    mut events: Option<&mut Vec<Event>>,
    proposals: Option<&mut u64>,
) -> SampleResult {
    let Problem {
        lattice,
        rule,
        law,
        stress,
        cumulative,
        path,
        thermal,
        fields,
        refresh_tolerance,
        feedback,
        binned: _,
    } = *problem;
    let clock = |d: Drive| problem.clock(d);
    // Keys of the shared clock: `E_i`, or `E_i / h_i` with weights, each
    // `h_i` computed inside its key by [`Problem::weight`].
    let order = || {
        if problem.is_weighted() {
            sorted_variates(lattice.cell_count(), |c| {
                key(variates(c), problem.weight(c))
            })
        } else {
            sorted_variates(lattice.cell_count(), &variates)
        }
    };
    let mut report = Report::new(
        law.validity(),
        &lattice,
        thermal.map(|th| (th.min, th.max)),
        fields.and_then(|f| f.ratios),
    );
    let mut detector = Detector::new(lattice, rule);
    let breakpoints = stress.breakpoints();
    let end = stress.end_time();
    let has_current = stress.drive_at(0.0, &[]).current_density.is_some();

    let mut result = SampleResult {
        sample,
        t_bd: None,
        q_bd: None,
        defects: 0,
        last_defect: None,
        out_of_range: Vec::new(),
        time_calibrated: time_calibrated(law),
        stress_failure: None,
    };

    match path {
        Path::TimeChange => {
            let order = order();
            let g = |t: f64| law.rate(&clock(stress.drive(t, 0)));
            let gamma = |t: f64| match cumulative {
                Some(c) => c(t),
                None => integrate(gl, breakpoints, t, g),
            };
            // Drive at t = 0: one validity check.
            report.check(&stress.drive(0.0, 0));
            let mut k = None;
            for (i, &(_, cell)) in order.iter().enumerate() {
                if detector.add(cell) {
                    k = Some(i);
                    break;
                }
            }
            let k = k.expect("a fully defective lattice is broken down");
            let e_k = order[k].0;
            let t_bd = invert(gamma, g(0.0), e_k, end);
            // Defects that occur by the time the sample stops.
            let stop = t_bd.unwrap_or(end);
            let defects = match t_bd {
                Some(_) => k + 1,
                None if stop.is_finite() => {
                    let gamma_end = gamma(stop);
                    order.partition_point(|&(e, _)| e <= gamma_end).min(k)
                }
                None => 0,
            };
            result.defects = u32::try_from(defects).expect("defect count fits u32");
            // Validity at each breakpoint passed, at both limits, and at
            // the stop time. The left limit is the end of the segment that
            // finishes at `b` (#141); it is checked only when it differs
            // from `drive(b)`, so a stress without jumps calls
            // `Validity::check` exactly as often as before.
            let mut check_both = |t: f64| {
                let right = stress.drive(t, 0);
                let left = stress.drive_before(t, 0);
                if left != right {
                    report.check(&left);
                }
                report.check(&right);
            };
            for &b in breakpoints.iter().filter(|&&b| b > 0.0 && b < stop) {
                check_both(b);
            }
            if stop.is_finite() {
                check_both(stop);
            }
            if let Some(ev) = events.as_deref_mut() {
                for &(e, cell) in &order[..defects] {
                    let time = if e == e_k {
                        t_bd.expect("recorded events precede breakdown")
                    } else {
                        invert(gamma, g(0.0), e, end).expect("an earlier event precedes stop")
                    };
                    ev.push(Event { time, cell });
                }
            }
            if let Some(t) = t_bd {
                result.t_bd = Some(t);
                result.last_defect = Some(order[k].1);
                if has_current {
                    // J unset at a later time counts as zero, as on the
                    // next-reaction path ([`Stress::drive`]).
                    result.q_bd = Some(integrate(gl, breakpoints, t, |s| {
                        stress.drive(s, 0).current_density.unwrap_or(0.0)
                    }));
                }
            }
        }
        Path::NextReaction => {
            let order = order();
            let mut t = 0.0_f64;
            let mut h = 0.0_f64; // consumed hazard, shared by every vacant cell
            let mut q = 0.0_f64;
            let mut n = 0_u32;
            // The defect cells in event order, the defect set that
            // [`Stress::drive_at`] reads. Event order is the `(E_i, i)`
            // order, so it does not depend on the thread count.
            let state_dependent = stress.is_state_dependent();
            let mut cells: Vec<u32> = Vec::new();
            let mut next_bp = breakpoints.iter().copied().filter(|&b| b > 0.0).peekable();
            let mut drive = match stress.try_drive_at(t, &cells) {
                Ok(d) => d,
                Err(f) => {
                    result.stress_failure = Some(f);
                    result.out_of_range = report.found;
                    return result;
                }
            };
            // Drive change: one validity check and one rate evaluation.
            report.check(&drive);
            let mut r = law.rate(&clock(drive));
            let mut j = drive.current_density.unwrap_or(0.0);
            'events: for &(e, cell) in &order {
                // Advance H to E_i, crossing breakpoints as needed.
                loop {
                    let barrier = next_bp.peek().copied().unwrap_or(f64::INFINITY).min(end);
                    let need = (e - h).max(0.0);
                    if r > 0.0 {
                        let dt = need / r;
                        // An infinite key (weight underflow is refused, but
                        // `E_i / h_i` may still overflow) never fires.
                        if dt.is_finite() && t + dt <= barrier {
                            t += dt;
                            q += j * dt;
                            h = e;
                            break;
                        }
                    } else if need == 0.0 {
                        break;
                    }
                    if barrier >= end {
                        // The stress stops (or the rate is zero forever)
                        // before this event.
                        if barrier.is_finite() {
                            match stress.try_drive_at(barrier, &cells) {
                                Ok(d) => report.check(&d),
                                Err(f) => result.stress_failure = Some(f),
                            }
                        }
                        break 'events;
                    }
                    h += r * (barrier - t);
                    q += j * (barrier - t);
                    t = barrier;
                    next_bp.next();
                    let d = match stress.try_drive_at(t, &cells) {
                        Ok(d) => d,
                        Err(f) => {
                            result.stress_failure = Some(f);
                            break 'events;
                        }
                    };
                    if d != drive {
                        drive = d;
                        report.check(&drive);
                        r = law.rate(&clock(drive));
                        j = drive.current_density.unwrap_or(0.0);
                    }
                }
                n += 1;
                cells.push(cell);
                if let Some(ev) = events.as_deref_mut() {
                    ev.push(Event { time: t, cell });
                }
                if detector.add(cell) {
                    result.t_bd = Some(t);
                    result.last_defect = Some(cell);
                    if has_current {
                        result.q_bd = Some(q);
                    }
                    break;
                }
                if state_dependent {
                    let d = match stress.try_drive_at(t, &cells) {
                        Ok(d) => d,
                        Err(f) => {
                            // No drive for this defect set: the sample stops
                            // here, not broken down.
                            result.stress_failure = Some(f);
                            break;
                        }
                    };
                    if d != drive {
                        // Gibson–Bruck rescaling of every vacant cell, done
                        // lazily: the unconsumed hazard E_i - H is kept and
                        // only the common rate changes.
                        drive = d;
                        report.check(&drive);
                        r = law.rate(&clock(drive));
                        j = drive.current_density.unwrap_or(0.0);
                    }
                }
            }
            result.defects = n;
        }
        Path::PerCellHazards => {
            per_cell_hazards(
                stress,
                law,
                lattice.cell_count() as usize,
                thermal.map(|th| th.temperatures),
                fields,
                refresh_tolerance,
                feedback,
                &variates,
                &mut detector,
                &mut report,
                &mut result,
                events,
            );
        }
        Path::PerCellTimeChange => {
            let th = thermal.expect("the per-cell path is set with a temperature field");
            per_cell_time_change(
                stress,
                law,
                th.temperatures,
                th.early_exit.then_some(BOUND_BINS),
                gl,
                &variates,
                &mut detector,
                &mut report,
                &mut result,
                events,
            );
        }
        Path::BinnedHazards => {
            let th = thermal.expect("the binned path is set with a temperature field");
            let n = binned_hazards(
                stress,
                law,
                th,
                fields,
                (seed, sample),
                &mut detector,
                &mut report,
                &mut result,
                events,
            );
            if let Some(p) = proposals {
                *p += n;
            }
        }
    }
    result.out_of_range = report.found;
    result
}

/// The drive of cell `cell` (a lattice index) on [`Path::PerCellHazards`]
/// from the stress's drive `d`: its own temperature `T_i` (from
/// `temperatures`, the segment's field) and field `E(t) · E_i / E_ref`;
/// `None` for a conductor, which never fires.
fn cell_drive(
    d: &Drive,
    cell: usize,
    temperatures: Option<&[f64]>,
    fields: Option<Fields<'_>>,
) -> Option<Drive> {
    let mut d = *d;
    if let Some(t) = temperatures {
        d.temperature = t[cell];
    }
    if let Some(f) = fields {
        let e = f.fields[cell]?;
        d.field = d.field.map(|x| x * (e / f.reference));
    }
    Some(d)
}

/// True if some entry of `new` differs from `old` by more than `delta` times
/// the old value (an entry that is set in one and not the other counts as
/// moved). At `delta = 0` this is `old != new`.
fn drive_moved(old: &Drive, new: &Drive, delta: f64) -> bool {
    let entry = |a: f64, b: f64| (a - b).abs() > delta * a.abs();
    let opt = |a: Option<f64>, b: Option<f64>| match (a, b) {
        (Some(a), Some(b)) => entry(a, b),
        (None, None) => false,
        _ => true,
    };
    entry(old.temperature, new.temperature)
        || opt(old.field, new.field)
        || opt(old.voltage, new.voltage)
        || opt(old.current_density, new.current_density)
}

/// [`Path::PerCellHazards`]: one unconsumed hazard `E_i − H_i` per vacant
/// cell, advanced segment by segment (module documentation, "Per-cell
/// temperature"). A segment runs from a *refresh* (the start, a breakpoint,
/// or, under a state-dependent stress, an event that moved the drive by more
/// than `delta`) to the next one. Within it every cell's rate is fixed and
/// the cells that fire there are taken in `(time, cell)` order. Without a
/// state-dependent stress the refreshes are the breakpoints only. With one,
/// `delta = 0` refreshes at every event that changes the drive, which is
/// exact; `delta > 0` keeps the rates of the last refresh until the drive has
/// moved by more than `delta` (relative), an approximation.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn per_cell_hazards<V: Fn(u32) -> f64>(
    stress: &dyn Stress,
    law: &dyn GenerationRate,
    cells: usize,
    temperatures: Option<&[f64]>,
    fields: Option<Fields<'_>>,
    delta: f64,
    feedback: Option<Feedback<'_>>,
    variates: &V,
    detector: &mut Detector,
    report: &mut Report,
    result: &mut SampleResult,
    mut events: Option<&mut Vec<Event>>,
) {
    use std::cmp::Reverse;
    let end = stress.end_time();
    let has_current = stress.drive_at(0.0, &[]).current_density.is_some();
    let state_dependent = stress.is_state_dependent();
    // The temperature field of the segment: the caller's, until a Joule
    // refresh replaces it (issue #172). `None` without a temperature field.
    // Borrowed until a Joule heat solve writes it, so a run without feedback
    // holds no second K-long copy (issue #239).
    let mut temps: Option<std::borrow::Cow<'_, [f64]>> =
        temperatures.map(std::borrow::Cow::Borrowed);
    // The heat solves a refresh needs and the power they were made at.
    let tracked = state_dependent || feedback.is_some();
    let mut p_last = 0.0_f64;
    let cell_id = |i: usize| u32::try_from(i).expect("lattice cells fit u32");
    // Unconsumed hazard of each cell; NaN once the cell is a defect.
    let mut left: Vec<f64> = (0..cells).map(|c| variates(cell_id(c))).collect();
    let mut rates = vec![0.0_f64; cells];
    // The defect cells in event order, read by a state-dependent stress.
    let mut defects: Vec<u32> = Vec::new();
    let mut next_bp = stress.breakpoints().iter().copied().filter(|&b| b > 0.0);
    let mut barrier = next_bp.next().unwrap_or(f64::INFINITY).min(end);
    let (mut t, mut q, mut n) = (0.0_f64, 0.0_f64, 0_u32);
    // The drive at `t`, on which the rates of the segment are evaluated, and
    // the last drive validity was checked at.
    let mut drive = stress.drive(t, 0);
    report.check(&drive);
    let mut checked = drive;
    if let Some(fb) = feedback {
        match fb.model.power(&drive, &[]) {
            Ok(p) => p_last = p,
            Err(failure) => {
                result.stress_failure = Some(failure);
                return;
            }
        }
    }
    'segments: loop {
        let j = drive.current_density.unwrap_or(0.0);
        // State-dependent only: the current of the latest drive, and the
        // time `q` is accumulated to. The other stresses accumulate per
        // segment, as before #180.
        let mut j_now = j;
        let mut t_q = t;
        let mut firing: Vec<Reverse<Firing>> = Vec::new();
        for (c, rate) in rates.iter_mut().enumerate() {
            if left[c].is_nan() {
                continue;
            }
            // A conductor keeps rate 0 and never fires.
            let Some(d) = cell_drive(&drive, c, temps.as_deref(), fields) else {
                continue;
            };
            *rate = law.rate(&d);
            if *rate > 0.0 {
                let tau = t + left[c] / *rate;
                if tau.is_finite() && tau <= barrier {
                    firing.push(Reverse(Firing(tau, cell_id(c))));
                }
            }
        }
        let mut firing = std::collections::BinaryHeap::from(firing);
        while let Some(Reverse(Firing(tau, cell))) = firing.pop() {
            left[cell as usize] = f64::NAN;
            n += 1;
            if let Some(ev) = events.as_deref_mut() {
                ev.push(Event { time: tau, cell });
            }
            if state_dependent {
                q += j_now * (tau - t_q);
                t_q = tau;
            }
            if tracked {
                defects.push(cell);
            }
            if detector.add(cell) {
                result.t_bd = Some(tau);
                result.last_defect = Some(cell);
                if has_current {
                    result.q_bd = Some(if state_dependent {
                        q
                    } else {
                        q + j * (tau - t)
                    });
                }
                result.defects = n;
                return;
            }
            if tracked {
                let mut d = drive;
                if state_dependent {
                    d = match stress.try_drive_at(tau, &defects) {
                        Ok(d) => d,
                        Err(f) => {
                            // No drive for this defect set: the sample stops
                            // here, not broken down.
                            result.stress_failure = Some(f);
                            result.defects = n;
                            return;
                        }
                    };
                    if d != checked {
                        report.check(&d);
                        checked = d;
                    }
                    j_now = d.current_density.unwrap_or(0.0);
                }
                let mut refresh = state_dependent && drive_moved(&drive, &d, delta);
                if let Some(fb) = feedback {
                    let moved = match fb.model.power(&d, &defects) {
                        Ok(p) if power_moved(p_last, p, fb.epsilon) => {
                            p_last = p;
                            true
                        }
                        Ok(_) => false,
                        Err(f) => {
                            result.stress_failure = Some(f);
                            result.defects = n;
                            return;
                        }
                    };
                    if moved {
                        // One heat solve at the defect set so far.
                        let temps = temps
                            .as_mut()
                            .expect("Joule feedback is set with a temperature field");
                        if let Err(f) = fb.model.temperatures(&d, &defects, temps.to_mut()) {
                            result.stress_failure = Some(f);
                            result.defects = n;
                            return;
                        }
                        let lo = temps.iter().copied().fold(f64::INFINITY, f64::min);
                        let hi = temps.iter().copied().fold(0.0, f64::max);
                        if let Some((rlo, rhi)) = report.temperatures {
                            if lo < rlo || hi > rhi {
                                report.temperatures = Some((rlo.min(lo), rhi.max(hi)));
                                report.check(&d);
                            }
                        }
                        refresh = true;
                    }
                }
                if refresh {
                    // Refresh: every vacant cell is advanced to the event
                    // at its own rate (Gibson and Bruck's rescaling), and
                    // the next segment takes the new drive's and field's
                    // rates.
                    let dt = tau - t;
                    for (l, &r) in left.iter_mut().zip(&rates) {
                        if !l.is_nan() {
                            *l = (*l - r * dt).max(0.0);
                        }
                    }
                    if !state_dependent {
                        q += j * dt;
                    }
                    t = tau;
                    drive = d;
                    continue 'segments;
                }
            }
        }
        if barrier >= end {
            if barrier.is_finite() {
                if state_dependent {
                    match stress.try_drive_at(barrier, &defects) {
                        Ok(d) => report.check(&d),
                        Err(f) => result.stress_failure = Some(f),
                    }
                } else {
                    report.check(&stress.drive(barrier, 0));
                }
            }
            result.defects = n;
            return;
        }
        let dt = barrier - t;
        for (l, &r) in left.iter_mut().zip(&rates) {
            if !l.is_nan() {
                *l = (*l - r * dt).max(0.0);
            }
        }
        q += if state_dependent {
            j_now * (barrier - t_q)
        } else {
            j * dt
        };
        t = barrier;
        barrier = next_bp.next().unwrap_or(f64::INFINITY).min(end);
        drive = if state_dependent {
            match stress.try_drive_at(t, &defects) {
                Ok(d) => d,
                Err(f) => {
                    result.stress_failure = Some(f);
                    result.defects = n;
                    return;
                }
            }
        } else {
            stress.drive(t, 0)
        };
        report.check(&drive);
        checked = drive;
    }
}

/// One temperature bin of [`Path::BinnedHazards`]: its vacant dielectric
/// cells (unordered; swap-removed as they fire), its lowest and highest cell
/// temperature (static, from every cell put in it), and its rate bound `r̄_b`
/// at the current drive.
struct RateBin {
    cells: Vec<u32>,
    t_lo: f64,
    t_hi: f64,
    bound: f64,
}

impl RateBin {
    /// `n_b r̄_b`, the bin's share of the proposal rate.
    #[allow(clippy::cast_precision_loss)]
    fn weight(&self) -> f64 {
        self.cells.len() as f64 * self.bound
    }
}

/// Sets every occupied bin's bound `r̄_b = max(r(T_lo), r(T_hi)) · (1 +
/// BOUND_RATE_SLACK)` at the drive `d` (field already scaled to the cells)
/// and returns `R̄ = Σ_b n_b r̄_b`, summed in bin order; `None` if a bound or
/// the sum is not a finite non-negative number (a NaN rate is not hidden by
/// `max`).
fn set_bounds(bins: &mut [RateBin], law: &dyn GenerationRate, d: &Drive) -> Option<f64> {
    for b in bins.iter_mut().filter(|b| !b.cells.is_empty()) {
        let at = |temperature: f64| law.rate(&Drive { temperature, ..*d });
        let (lo, hi) = (at(b.t_lo), at(b.t_hi));
        b.bound = if lo.is_nan() || hi.is_nan() {
            f64::NAN
        } else {
            lo.max(hi) * (1.0 + BOUND_RATE_SLACK)
        };
        if !(b.bound.is_finite() && b.bound >= 0.0) {
            return None;
        }
    }
    let total = proposal_rate(bins);
    total.is_finite().then_some(total)
}

/// `R̄ = Σ_b n_b r̄_b`, summed in bin order (the order [`choose_bin`] scans).
fn proposal_rate(bins: &[RateBin]) -> f64 {
    bins.iter().map(RateBin::weight).sum()
}

/// The bin whose partial sum of `n_b r̄_b`, in bin order, first exceeds `v`
/// (`v = u R̄`, `u` uniform on `[0, 1)`), so bin `b` is chosen with
/// probability `n_b r̄_b / R̄`. If rounding leaves `v` at or above the last
/// partial sum, the last bin of positive weight.
fn choose_bin(bins: &[RateBin], v: f64) -> usize {
    let (mut acc, mut last) = (0.0, 0);
    for (b, bin) in bins.iter().enumerate() {
        let w = bin.weight();
        if w > 0.0 {
            acc += w;
            last = b;
            if v < acc {
                return b;
            }
        }
    }
    last
}

/// A uniform integer in `0..n` (`1 ≤ n ≤ 2^32`) without bias, from the
/// uniforms `draw` returns ([`uniform`]: `m · 2^-53` with `m` a uniform
/// 53-bit integer). `frenkel::rng` exposes only that uniform, so the integer
/// is `m` itself: one draw holds 53 bits, more than `n` needs. Draws with `m`
/// in the top `2^53 mod n` values are rejected and redrawn, so every residue
/// `m mod n` has the same `⌊2^53 / n⌋` preimages; `floor(u n)` instead would
/// carry a relative bias of up to `n / 2^53`. The rejection probability is
/// below `n / 2^53`.
fn uniform_index(n: usize, mut draw: impl FnMut() -> f64) -> usize {
    const SPAN: u64 = 1 << 53;
    let n = n as u64;
    debug_assert!(n > 0 && n <= 1 << 32);
    let zone = SPAN - SPAN % n;
    loop {
        // Exact: the uniform is an integer below 2^53 times 2^-53.
        #[allow(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            clippy::cast_precision_loss
        )]
        let m = (draw() * SPAN as f64) as u64;
        if m < zone {
            #[allow(clippy::cast_possible_truncation)]
            return (m % n) as usize;
        }
    }
}

/// The time to stamp on an accepted event drawn at `t`, after a previous
/// event at `previous` (`-∞` before the first), in a stress segment that ends
/// at `segment_end` (module documentation, "Binned selection", ties): `t` if
/// it is later than `previous`, else the next `f64` above `previous` if that
/// is strictly before `segment_end`, else `None` (no representable time in
/// the segment is later than the previous event).
fn bump_tied_time(previous: f64, t: f64, segment_end: f64) -> Option<f64> {
    if t > previous {
        return Some(t);
    }
    let bumped = previous.next_up();
    (bumped < segment_end).then_some(bumped)
}

/// [`Path::BinnedHazards`]: composition-rejection over static temperature
/// bins (module documentation, "Binned selection"; design
/// `docs/design/m10-events.md`, section 5.1). Every uniform of accepted
/// event `n` comes from `rng::stream(seed, sample, n)`. Returns the number of
/// proposals made.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn binned_hazards(
    stress: &dyn Stress,
    law: &dyn GenerationRate,
    thermal: Thermal<'_>,
    fields: Option<Fields<'_>>,
    (seed, sample): (u64, u32),
    detector: &mut Detector,
    report: &mut Report,
    result: &mut SampleResult,
    mut events: Option<&mut Vec<Event>>,
) -> u64 {
    let temps = thermal.temperatures;
    let end = stress.end_time();
    let has_current = stress.drive_at(0.0, &[]).current_density.is_some();
    // A uniform field map scales every dielectric cell's field by the same
    // `E_u / E_ref` (the bits `cell_drive` gives, since `E_i = E_u`).
    let scale = |d: Drive| match fields {
        Some(f) => Drive {
            field: d.field.map(|x| x * f.clock_scale),
            ..d
        },
        None => d,
    };
    let mut bins: Vec<RateBin> = (0..BOUND_BINS)
        .map(|_| RateBin {
            cells: Vec::new(),
            t_lo: f64::INFINITY,
            t_hi: 0.0,
            bound: 0.0,
        })
        .collect();
    for (c, &t) in temps.iter().enumerate() {
        if fields.is_some_and(|f| f.fields[c].is_none()) {
            continue; // a conductor never fires
        }
        let b = &mut bins[bound_bin(t, thermal.min, thermal.max, BOUND_BINS)];
        b.cells
            .push(u32::try_from(c).expect("lattice cells fit u32"));
        b.t_lo = b.t_lo.min(t);
        b.t_hi = b.t_hi.max(t);
    }
    let mut proposals = 0_u64;
    let mut defects: Vec<u32> = Vec::new();
    let mut next_bp = stress.breakpoints().iter().copied().filter(|&b| b > 0.0);
    let mut barrier = next_bp.next().unwrap_or(f64::INFINITY).min(end);
    // `t` the time reached, `t_q` the time `q` is accumulated to, `previous`
    // the last event's time.
    let (mut t, mut t_q, mut q, mut n) = (0.0_f64, 0.0_f64, 0.0_f64, 0_u32);
    let mut previous = f64::NEG_INFINITY;
    let stop = |result: &mut SampleResult, failure: StressFailure, n: u32| {
        result.stress_failure = Some(failure);
        result.defects = n;
    };
    let mut drive = match stress.try_drive_at(0.0, &defects) {
        Ok(d) => d,
        Err(f) => {
            stop(result, f, 0);
            return 0;
        }
    };
    report.check(&drive);
    let mut checked = drive;
    let mut base = scale(drive);
    let Some(mut total) = set_bounds(&mut bins, law, &base) else {
        stop(result, StressFailure::BoundNotFinite { defects: 0 }, 0);
        return 0;
    };
    loop {
        let mut rng = stream(seed, sample, n);
        // Propose until one is accepted, crossing breakpoints as needed.
        let (bin, slot, cell) = loop {
            let dt = if total > 0.0 {
                -(-uniform(&mut rng)).ln_1p() / total
            } else {
                f64::INFINITY
            };
            // False for an infinite or NaN `t + dt` as well.
            let before_barrier = t + dt <= barrier;
            if !before_barrier {
                if barrier >= end {
                    // The stress stops (or every rate is zero for good)
                    // before another event.
                    if barrier.is_finite() {
                        match stress.try_drive_at(barrier, &defects) {
                            Ok(d) => report.check(&d),
                            Err(f) => result.stress_failure = Some(f),
                        }
                    }
                    result.defects = n;
                    return proposals;
                }
                // Memoryless: move to the breakpoint, take its drive and
                // draw again from the same stream.
                q += drive.current_density.unwrap_or(0.0) * (barrier - t_q);
                t = barrier;
                t_q = barrier;
                barrier = next_bp.next().unwrap_or(f64::INFINITY).min(end);
                drive = match stress.try_drive_at(t, &defects) {
                    Ok(d) => d,
                    Err(f) => {
                        stop(result, f, n);
                        return proposals;
                    }
                };
                report.check(&drive);
                checked = drive;
                base = scale(drive);
                let Some(r) = set_bounds(&mut bins, law, &base) else {
                    stop(result, StressFailure::BoundNotFinite { defects: n }, n);
                    return proposals;
                };
                total = r;
                continue;
            }
            t += dt;
            proposals += 1;
            let b = choose_bin(&bins, uniform(&mut rng) * total);
            let slot = uniform_index(bins[b].cells.len(), || uniform(&mut rng));
            let cell = bins[b].cells[slot];
            let rate = law.rate(&Drive {
                temperature: temps[cell as usize],
                ..base
            });
            let bound = bins[b].bound;
            // False for a NaN rate as well.
            let bounded = rate <= bound;
            if !bounded {
                // Never clamped: the declaration is false.
                stop(
                    result,
                    StressFailure::FalseMonotonicity { defects: n, cell },
                    n,
                );
                return proposals;
            }
            if uniform(&mut rng) * bound < rate {
                break (b, slot, cell);
            }
        };
        let Some(time) = bump_tied_time(previous, t, barrier) else {
            stop(result, StressFailure::TieAtBreakpoint { defects: n }, n);
            return proposals;
        };
        t = time;
        previous = time;
        q += drive.current_density.unwrap_or(0.0) * (time - t_q);
        t_q = time;
        bins[bin].cells.swap_remove(slot);
        total = proposal_rate(&bins);
        n += 1;
        defects.push(cell);
        if let Some(ev) = events.as_deref_mut() {
            ev.push(Event { time, cell });
        }
        if detector.add(cell) {
            result.t_bd = Some(time);
            result.last_defect = Some(cell);
            if has_current {
                result.q_bd = Some(q);
            }
            result.defects = n;
            return proposals;
        }
        let d = match stress.try_drive_at(time, &defects) {
            Ok(d) => d,
            Err(f) => {
                // No drive for this defect set: the sample stops here, not
                // broken down.
                stop(result, f, n);
                return proposals;
            }
        };
        if d != checked {
            report.check(&d);
            checked = d;
        }
        if d != drive {
            drive = d;
            base = scale(drive);
            let Some(r) = set_bounds(&mut bins, law, &base) else {
                stop(result, StressFailure::BoundNotFinite { defects: n }, n);
                return proposals;
            };
            total = r;
        }
    }
}

/// The bin of the early-exit bound that holds a cell at temperature `t`:
/// `bins` bins of equal width in `T` from `min` to `max`. The setup check
/// ([`envelope_holds`]), the integrator ([`per_cell_time_change`]) and the
/// binned selection ([`binned_hazards`]) all use this one function, so they
/// see the same bins.
fn bound_bin(t: f64, min: f64, max: f64, bins: usize) -> usize {
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss
    )]
    let b = ((t - min) / (max - min) * bins as f64) as usize;
    b.min(bins - 1)
}

/// The setup check of the early-exit bound of [`Path::PerCellTimeChange`]
/// with `bins` bins: for every drive checked, every cell's rate lies between
/// the rates at the lowest and the highest temperature of **its own bin**
/// (the property the bin's envelope `ĝ_b` relies on; a rate that only lies
/// between the rates at the global extremes is not enough once there is
/// more than one bin). The drives checked are those at `t = 0`, at every
/// positive breakpoint (both limits) and at a finite end time. A rate that
/// is not finite, or a comparison with NaN, fails the check.
///
/// This is a **spot check** at those drives, a necessary condition and not
/// a proof: the bound also needs the envelope to hold at every quadrature
/// node in between, which a law has to deliver itself (module
/// documentation, "Per-cell temperature").
fn envelope_holds(
    law: &dyn GenerationRate,
    stress: &dyn Stress,
    temperatures: &[f64],
    min: f64,
    max: f64,
    bins: usize,
) -> bool {
    let end = stress.end_time();
    let mut drives = vec![stress.drive(0.0, 0)];
    for &b in stress.breakpoints().iter().filter(|&&b| b > 0.0 && b < end) {
        drives.extend([stress.drive_before(b, 0), stress.drive(b, 0)]);
    }
    if end.is_finite() {
        drives.extend([stress.drive_before(end, 0), stress.drive(end, 0)]);
    }
    // Each bin's lowest and highest cell temperature, as the integrator
    // builds them.
    let bins = bins.max(1);
    let mut edges = vec![(f64::INFINITY, 0.0_f64); bins];
    for &t in temperatures {
        let e = &mut edges[bound_bin(t, min, max, bins)];
        *e = (e.0.min(t), e.1.max(t));
    }
    drives.iter().all(|d| {
        let at = |temperature: f64| law.rate(&Drive { temperature, ..*d });
        let limits: Vec<Option<(f64, f64)>> = edges
            .iter()
            .map(|&(t_lo, t_hi)| {
                if t_lo > t_hi {
                    return Some((0.0, 0.0)); // an empty bin holds no cell
                }
                let (a, b) = (at(t_lo), at(t_hi));
                (a.is_finite() && b.is_finite()).then(|| (a.min(b), a.max(b)))
            })
            .collect();
        temperatures.iter().all(|&t| {
            let Some((lo, hi)) = limits[bound_bin(t, min, max, bins)] else {
                return false;
            };
            let r = at(t);
            r >= lo && r <= hi
        })
    })
}

/// A solved firing time on [`Path::PerCellTimeChange`], ordered by
/// `(time, cell)` with [`f64::total_cmp`].
#[derive(Clone, Copy, PartialEq)]
struct Firing(f64, u32);

impl Eq for Firing {}

impl PartialOrd for Firing {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Firing {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.0.total_cmp(&other.0).then(self.1.cmp(&other.1))
    }
}

/// One temperature bin of the early-exit bound: its cells in `(E, cell)`
/// order, the next unsolved one, its lowest and highest temperature, and
/// the last `Γ̂_b` evaluated (time, value).
struct Bin {
    cells: Vec<(f64, u32)>,
    next: usize,
    t_lo: f64,
    t_hi: f64,
    cached: Option<(f64, f64)>,
}

/// [`Path::PerCellTimeChange`]: the random time change `Γ_i(τ_i) = E_i`
/// of every cell, solved lazily behind the early-exit bound with `bins`
/// temperature bins when `bins` is `Some` (at least 1), and for every cell
/// when it is `None` (module documentation, "Per-cell temperature"). The
/// result does not depend on `bins` as long as the envelope assumption holds
/// for that bin count at every drive (the public path checks it, by spot
/// check, for [`BOUND_BINS`] only). Returns the number of root solves, the
/// cost the bound saves (design note section 5.4).
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn per_cell_time_change<V: Fn(u32) -> f64>(
    stress: &dyn Stress,
    law: &dyn GenerationRate,
    temperatures: &[f64],
    bins: Option<usize>,
    gl: &GaussLegendre,
    variates: &V,
    detector: &mut Detector,
    report: &mut Report,
    result: &mut SampleResult,
    mut events: Option<&mut Vec<Event>>,
) -> usize {
    let breakpoints = stress.breakpoints();
    let end = stress.end_time();
    let has_current = stress.drive_at(0.0, &[]).current_density.is_some();
    let cell_count = u32::try_from(temperatures.len()).expect("lattice cells fit u32");
    let rate_at = |t: f64, temperature: f64| {
        law.rate(&Drive {
            temperature,
            ..stress.drive(t, 0)
        })
    };
    report.check(&stress.drive(0.0, 0));

    // Bins of equal width in T, from the coldest to the hottest; each keeps
    // its cells in (E, cell) order. Without the bound one bin holds all.
    let (min, max) = temperatures
        .iter()
        .fold((f64::INFINITY, 0.0_f64), |(lo, hi), &t| {
            (lo.min(t), hi.max(t))
        });
    let early_exit = bins.is_some();
    let bins_wanted = bins.unwrap_or(1).max(1);
    let bin_of = |t: f64| bound_bin(t, min, max, bins_wanted);
    let mut bins: Vec<Bin> = (0..bins_wanted)
        .map(|_| Bin {
            cells: Vec::new(),
            next: 0,
            t_lo: f64::INFINITY,
            t_hi: 0.0,
            cached: None,
        })
        .collect();
    // Filled straight from the variates and sorted per bin, so no second
    // K-long copy is held.
    for (cell, &t) in (0..cell_count).zip(temperatures) {
        let bin = &mut bins[bin_of(t)];
        bin.cells.push((variates(cell), cell));
        bin.t_lo = bin.t_lo.min(t);
        bin.t_hi = bin.t_hi.max(t);
    }
    bins.retain(|b| !b.cells.is_empty());
    for bin in &mut bins {
        bin.cells
            .sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    }

    let mut heap: std::collections::BinaryHeap<std::cmp::Reverse<Firing>> =
        std::collections::BinaryHeap::new();
    let mut solves = 0_usize;
    let mut n = 0_u32;
    let mut t_bd = None;
    loop {
        // Solve cells until the earliest solved time is final: no unsolved
        // cell of any bin can fire before it (or, with none solved, before
        // the end of the stress). Bins are tried from the hottest down.
        loop {
            let horizon = heap
                .peek()
                .map_or(end, |f| f.0 .0 * (1.0 + BOUND_TIME_SLACK));
            let pending = bins.iter_mut().rev().find_map(|bin| {
                let &(e, cell) = bin.cells.get(bin.next)?;
                let open = !early_exit || !horizon.is_finite() || {
                    let bound = match bin.cached {
                        Some((at, v)) if at.to_bits() == horizon.to_bits() => v,
                        _ => {
                            let (lo, hi) = (bin.t_lo, bin.t_hi);
                            let v = integrate(gl, breakpoints, horizon, |s| {
                                rate_at(s, lo).max(rate_at(s, hi)) * (1.0 + BOUND_RATE_SLACK)
                            });
                            bin.cached = Some((horizon, v));
                            v
                        }
                    };
                    // Fail safe: only a definite `E > Γ̂_b` closes the
                    // bin, so a NaN bound leaves the cell open (solved).
                    e.partial_cmp(&bound) != Some(std::cmp::Ordering::Greater)
                };
                open.then(|| {
                    bin.next += 1;
                    (e, cell)
                })
            });
            let Some((e, cell)) = pending else { break };
            solves += 1;
            let temperature = temperatures[cell as usize];
            let gamma = |t: f64| integrate(gl, breakpoints, t, |s| rate_at(s, temperature));
            if let Some(tau) = invert(gamma, rate_at(0.0, temperature), e, end) {
                heap.push(std::cmp::Reverse(Firing(tau, cell)));
            }
        }
        let Some(std::cmp::Reverse(Firing(tau, cell))) = heap.pop() else {
            break;
        };
        n += 1;
        if let Some(ev) = events.as_deref_mut() {
            ev.push(Event { time: tau, cell });
        }
        if detector.add(cell) {
            t_bd = Some(tau);
            result.last_defect = Some(cell);
            break;
        }
    }
    result.defects = n;
    // Validity at each breakpoint passed, at both limits, and at the stop
    // time, as on the separable path.
    let stop = t_bd.unwrap_or(end);
    let mut check_both = |t: f64| {
        let right = stress.drive(t, 0);
        let left = stress.drive_before(t, 0);
        if left != right {
            report.check(&left);
        }
        report.check(&right);
    };
    for &b in breakpoints.iter().filter(|&&b| b > 0.0 && b < stop) {
        check_both(b);
    }
    if stop.is_finite() {
        check_both(stop);
    }
    if let Some(t) = t_bd {
        result.t_bd = Some(t);
        if has_current {
            result.q_bd = Some(integrate(gl, breakpoints, t, |s| {
                stress.drive(s, 0).current_density.unwrap_or(0.0)
            }));
        }
    }
    solves
}

/// `Γ(t)` of a rate `g` by the integrator's quadrature: equal to
/// `integrate(gl, breakpoints, t, g)` bit for bit (the same segments,
/// panels and summation order), with the sums at the breakpoints kept, so
/// one `Γ(t)` costs the quadrature of one segment.
struct ClockGamma<'q, G> {
    gl: &'q GaussLegendre,
    /// The finite positive breakpoints before the end time, increasing.
    breaks: Vec<f64>,
    /// `prefix[i]` is `Γ(breaks[i − 1])`, `prefix[0] = 0`.
    prefix: Vec<f64>,
    g: G,
}

impl<'q, G: Fn(f64) -> f64> ClockGamma<'q, G> {
    fn new(gl: &'q GaussLegendre, breakpoints: &[f64], end: f64, g: G) -> Self {
        let breaks: Vec<f64> = breakpoints
            .iter()
            .copied()
            .filter(|&b| b.is_finite() && b > 0.0 && b < end)
            .collect();
        let mut prefix = Vec::with_capacity(breaks.len() + 1);
        prefix.push(0.0);
        let (mut a, mut sum) = (0.0, 0.0);
        for &b in &breaks {
            for (lo, hi) in panel_edges(a, b, QUADRATURE_PANELS) {
                sum += gl.integrate(&g, lo, hi);
            }
            prefix.push(sum);
            a = b;
        }
        Self {
            gl,
            breaks,
            prefix,
            g,
        }
    }

    fn at(&self, t: f64) -> f64 {
        if t <= 0.0 {
            return 0.0;
        }
        let k = self.breaks.partition_point(|&b| b < t);
        let a = if k == 0 { 0.0 } else { self.breaks[k - 1] };
        let mut sum = self.prefix[k];
        for (lo, hi) in panel_edges(a, t, QUADRATURE_PANELS) {
            sum += self.gl.integrate(&self.g, lo, hi);
        }
        sum
    }

    /// A time in `(lo, hi)` at which `Γ` is finite, for `Γ(lo)` finite and
    /// `Γ(hi)` not: by bisection, the first midpoint with `1 ≤ Γ < ∞` (the
    /// scale of the variates), else the latest finite one found, else `lo`.
    fn earlier_finite(&self, mut lo: f64, mut hi: f64) -> f64 {
        for _ in 0..MAX_BISECTIONS {
            let mid = lo + 0.5 * (hi - lo);
            if mid <= lo || mid >= hi {
                break;
            }
            let v = self.at(mid);
            if !v.is_finite() {
                hi = mid;
            } else if v < 1.0 {
                lo = mid;
            } else {
                return mid;
            }
        }
        lo
    }

    /// A time in `(lo, hi)` for `Γ(lo) < cap` (or `lo = 0`) and `Γ(hi)` above
    /// `cap` or not finite: by bisection, the first midpoint with
    /// `cap ≤ Γ ≤ 2 cap`, else the latest one found with `Γ < cap`.
    fn earlier_capped(&self, mut lo: f64, mut hi: f64, cap: f64) -> f64 {
        for _ in 0..MAX_BISECTIONS {
            let mid = lo + 0.5 * (hi - lo);
            if mid <= lo || mid >= hi {
                break;
            }
            let v = self.at(mid);
            if !v.is_finite() || v > 2.0 * cap {
                hi = mid;
            } else if v < cap {
                lo = mid;
            } else {
                return mid;
            }
        }
        lo
    }

    /// The time at which the expected hazard `Γ` of a cell reaches about
    /// `1`, the scale of the variates `E_i`: the first time with
    /// `1 ≤ Γ < ∞` on the grid of halvings or doublings of `start`, capped
    /// at `end` (then `end`). With a non-finite `Γ` past the crossing,
    /// [`ClockGamma::earlier_finite`]. If `Γ` stays below `1`, the furthest
    /// time reached. `None` if `Γ` is at least `1` or not finite down to the
    /// smallest positive time.
    fn unit_hazard_time(&self, start: f64, end: f64) -> Option<f64> {
        let mut t = start.min(end);
        let mut above = None;
        // Down, until Γ(t) is finite and below 1.
        let mut steps = 0;
        loop {
            let v = self.at(t);
            if v.is_finite() && v < 1.0 {
                break;
            }
            if v.is_finite() {
                above = Some(t);
            }
            t *= 0.5;
            steps += 1;
            if t == 0.0 || steps > MAX_BRACKET_STEPS {
                return above;
            }
        }
        if above.is_some() {
            return above;
        }
        // Up, from a finite Γ(t) < 1.
        for _ in 0..MAX_BRACKET_STEPS {
            if t >= end {
                return Some(end);
            }
            let next = (2.0 * t).min(end);
            if !next.is_finite() {
                return Some(t);
            }
            let v = self.at(next);
            if !v.is_finite() {
                return Some(self.earlier_finite(t, next));
            }
            if v >= 1.0 {
                return Some(next);
            }
            t = next;
        }
        Some(t)
    }
}

/// The probe times of [`check_cumulative`], increasing: every finite
/// positive breakpoint before the end time; the end time if finite, else
/// twice the last breakpoint (so the open last segment is crossed); and the
/// time at which the shared clock's `Γ` reaches about `1`
/// ([`ClockGamma::unit_hazard_time`], from `1 / g(0)`, or from `1 s` when
/// that is not finite and positive).
fn cumulative_probes<G: Fn(f64) -> f64>(clock: &ClockGamma<'_, G>, end: f64) -> Vec<f64> {
    let mut probes = clock.breaks.clone();
    if end.is_finite() && end > 0.0 {
        probes.push(end);
    } else if let Some(&last) = clock.breaks.last() {
        probes.push(2.0 * last);
    }
    let g0 = (clock.g)(0.0);
    let start = if g0 > 0.0 && (1.0 / g0).is_finite() {
        1.0 / g0
    } else {
        1.0
    };
    if let Some(t) = clock.unit_hazard_time(start, end) {
        probes.push(t);
    }
    probes.retain(|t| t.is_finite() && *t > 0.0);
    probes.sort_unstable_by(f64::total_cmp);
    probes.dedup();
    probes
}

/// The largest relative disagreement `|Γ_closed − Γ_quad| /
/// max(|Γ_closed|, |Γ_quad|)` between the closed form and the quadrature
/// of the shared clock over the probes of [`cumulative_probes`] (NaN if any
/// is NaN), with the probe time; `None` when no probe compared anything.
/// A probe is compared at `Γ ≤ 2` [`CUMULATIVE_GAMMA_CAP`] at most.
///
/// A probe where both are `0` compares nothing and is skipped (a hold at
/// `0 V`, a law with zero rate there): a later probe, where the clock's `Γ`
/// is non-zero, is the check. At a probe where the quadrature is not finite
/// the probe moves earlier ([`ClockGamma::earlier_finite`], between the
/// previous probe and this one) and the later probes are dropped, since
/// `Γ` is non-decreasing.
fn cumulative_agreement(problem: &Problem<'_>, gl: &GaussLegendre) -> Option<(f64, f64)> {
    let gamma = problem.cumulative?;
    let stress = problem.stress;
    let end = stress.end_time();
    let clock = ClockGamma::new(gl, stress.breakpoints(), end, |t: f64| {
        problem.law.rate(&problem.clock(stress.drive(t, 0)))
    });
    let mut worst: Option<(f64, f64)> = None;
    let mut previous = 0.0;
    for t in cumulative_probes(&clock, end) {
        let (t, quad, last) = match clock.at(t) {
            q if q.is_finite() && q <= CUMULATIVE_GAMMA_CAP => (t, q, false),
            _ => {
                let s = clock.earlier_capped(previous, t, CUMULATIVE_GAMMA_CAP);
                (s, clock.at(s), true)
            }
        };
        previous = t;
        let closed = gamma(t);
        if !(quad == 0.0 && closed == 0.0) {
            let relative_error = if closed == quad {
                0.0
            } else {
                (closed - quad).abs() / closed.abs().max(quad.abs())
            };
            if relative_error.is_nan() {
                return Some((f64::NAN, t));
            }
            if worst.is_none_or(|(w, _)| relative_error > w) {
                worst = Some((relative_error, t));
            }
        }
        if last {
            break;
        }
    }
    worst
}

/// Checks a closed-form `Γ` against the quadrature of the shared clock
/// `g(t) = rate(clock(drive(t)))` ([`Problem::clock`]: the temperature
/// `T_ref` with a temperature field, the field scaled by `E_u / E_ref`
/// under a uniform field map) at the probes of [`cumulative_probes`]
/// (every breakpoint, the end time or past the last breakpoint, and the
/// time where `Γ ≈ 1`; none past `Γ` = [`CUMULATIVE_GAMMA_CAP`]), before any
/// sample runs. It reads only the problem,
/// so it is deterministic and leaves every result of a matching problem
/// unchanged; it costs one quadrature per breakpoint plus a few dozen
/// one-segment quadratures per [`run`].
///
/// Only the [`Path::TimeChange`] path with a closed form, and a clock that
/// differs from the stress's own drive (a temperature field, or a field
/// map with a clock scale other than `1`), is checked: elsewhere the closed
/// form is unused or is the stress's own `Γ`, which the caller wrote. The
/// check passes with nothing compared when the clock's `Γ` and the closed
/// form are both `0` at every probe, or the clock's `Γ` is not finite at
/// any positive time.
fn check_cumulative(problem: &Problem<'_>, gl: &GaussLegendre) -> Result<(), IntegratorError> {
    let (Some(_), Path::TimeChange) = (problem.cumulative, problem.path) else {
        return Ok(());
    };
    let field_scale = problem.fields.map_or(1.0, |f| f.clock_scale);
    let expected_k = problem.reference_temperature();
    if expected_k.is_none() && field_scale == 1.0 {
        return Ok(());
    }
    match cumulative_agreement(problem, gl) {
        // A NaN relative error (a NaN or infinite closed form) fails too.
        Some((relative_error, _))
            if relative_error.is_nan() || relative_error > CUMULATIVE_REL_TOL =>
        {
            Err(IntegratorError::CumulativeReference {
                expected_k,
                field_scale,
                relative_error,
            })
        }
        _ => Ok(()),
    }
}

/// The shared rule of order [`QUADRATURE_ORDER`], for `rating`'s quadrature path.
pub(crate) fn gauss_legendre() -> GaussLegendre {
    GaussLegendre::new(QUADRATURE_ORDER).expect("fixed order is valid")
}

/// Runs sample `sample` of the run `seed`.
#[must_use]
pub fn run_sample(problem: &Problem<'_>, seed: u64, sample: u32) -> SampleResult {
    integrate_sample(
        problem,
        &gauss_legendre(),
        seed,
        sample,
        |c| variate(seed, sample, c),
        None,
        None,
    )
}

/// Runs sample `sample` of the run `seed`, as [`run_sample`], and also
/// returns the proposals the binned selection made (accepted and rejected,
/// not counting rejected integer draws of the cell choice): `Some` on
/// [`Path::BinnedHazards`], `None` on every other path. A diagnostic for the
/// cost measurement (`examples/m10_integrator_cost.rs`).
#[must_use]
pub fn run_sample_with_proposals(
    problem: &Problem<'_>,
    seed: u64,
    sample: u32,
) -> (SampleResult, Option<u64>) {
    let mut n = 0;
    let r = integrate_sample(
        problem,
        &gauss_legendre(),
        seed,
        sample,
        |c| variate(seed, sample, c),
        None,
        Some(&mut n),
    );
    (r, (problem.path == Path::BinnedHazards).then_some(n))
}

/// Runs sample `sample` of the run `seed` and also returns its defect
/// events in order, up to and including the one that broke down.
#[must_use]
pub fn run_sample_with_events(
    problem: &Problem<'_>,
    seed: u64,
    sample: u32,
) -> (SampleResult, Vec<Event>) {
    let mut events = Vec::new();
    let r = integrate_sample(
        problem,
        &gauss_legendre(),
        seed,
        sample,
        |c| variate(seed, sample, c),
        Some(&mut events),
        None,
    );
    (r, events)
}

/// Runs samples `first .. first + count` in parallel on the current rayon
/// pool and returns their results in sample order. Bit-identical on any
/// thread count.
///
/// # Errors
///
/// [`IntegratorError::TooManySamples`] if a sample index would exceed
/// `u32::MAX`; [`IntegratorError::CumulativeReference`] if a closed-form
/// `Γ` under a temperature field or a uniform field map off `E_ref` is not
/// the `Γ` of the shared clock (at the probe times of
/// [`Problem::with_cumulative`], before any sample runs; the unchecked
/// cases are listed on [`CUMULATIVE_REL_TOL`]).
/// [`run_sample`] and [`run_sample_with_events`] do not check.
pub fn run(
    problem: &Problem<'_>,
    seed: u64,
    first: u32,
    count: u64,
) -> Result<Vec<SampleResult>, IntegratorError> {
    let gl = gauss_legendre();
    check_cumulative(problem, &gl)?;
    run_samples(first, count, |s| {
        integrate_sample(problem, &gl, seed, s, |c| variate(seed, s, c), None, None)
    })
    .map_err(|TooManySamples { first, count }| IntegratorError::TooManySamples { first, count })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kinetics::{Bounds, DriveKind, NamedParameter, Quantity};
    use crate::parameter::{Parameter, Source};

    fn reported_quantities(result: &SampleResult) -> Vec<Quantity> {
        result.out_of_range.iter().map(|o| o.quantity).collect()
    }

    fn lattice(lateral: u32, layers: u32) -> Lattice {
        let a0 = 1.0e-9;
        let side = f64::from(lateral) * a0;
        Lattice::from_parameters(
            Parameter::new(a0, "m", Source::Assumed, None),
            Parameter::new(side * side, "m^2", Source::Assumed, None),
            Parameter::new(f64::from(layers) * a0, "m", Source::Assumed, None),
        )
        .unwrap()
    }

    /// rate = λ, read from the field (separable or not, as flagged).
    struct Flat {
        lambda: f64,
        separable: bool,
        params: [NamedParameter; 1],
    }

    impl Flat {
        fn new(lambda: f64, separable: bool) -> Self {
            Self {
                lambda,
                separable,
                params: [NamedParameter {
                    name: "lambda_ref",
                    parameter: Parameter::new(lambda, "1/s", Source::Assumed, None),
                }],
            }
        }
    }

    impl GenerationRate for Flat {
        fn name(&self) -> &'static str {
            "flat"
        }
        fn drive_kind(&self) -> DriveKind {
            DriveKind::Field
        }
        fn rate(&self, drive: &Drive) -> f64 {
            self.lambda * drive.field.expect("checked") / 1.0e9
        }
        fn is_separable(&self) -> bool {
            self.separable
        }
        fn parameters(&self) -> &[NamedParameter] {
            &self.params
        }
        fn validity(&self) -> Validity {
            Validity {
                field: Bounds::new(None, Some(1.5e9)),
                ..Validity::UNBOUNDED
            }
        }
    }

    fn stress() -> ConstantStress {
        ConstantStress(
            Drive::new(300.0)
                .with_field(1.0e9)
                .with_current_density(2.0),
        )
    }

    #[test]
    fn variates_are_finite_and_keyed() {
        for c in 0..1000 {
            let e = variate(3, 4, c);
            assert!(e.is_finite() && (0.0..36.8).contains(&e));
        }
        assert_ne!(variate(3, 4, 5).to_bits(), variate(3, 5, 4).to_bits());
    }

    #[test]
    fn ties_break_by_cell_index_on_both_paths() {
        let l = lattice(3, 2);
        let gl = gauss_legendre();
        for separable in [true, false] {
            let law = Flat::new(2.0, separable);
            let s = stress();
            let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
            let mut ev = Vec::new();
            let r = integrate_sample(&p, &gl, 0, 0, |_| 0.5, Some(&mut ev), None);
            let cells: Vec<u32> = ev.iter().map(|e| e.cell).collect();
            // Cells 0..9 in index order: layer 0 is cells 0..9, so cell 9
            // (layer 1, x = 0, y = 0) completes the first column.
            assert_eq!(cells, (0..10).collect::<Vec<_>>());
            assert_eq!(r.last_defect, Some(9));
            let t = r.t_bd.unwrap();
            assert!((t - 0.25).abs() < 1e-12, "{t}");
        }
    }

    #[test]
    fn zero_rate_reports_no_breakdown() {
        let l = lattice(2, 2);
        let s = ConstantStress(Drive::new(300.0).with_field(0.0));
        for separable in [true, false] {
            let law = Flat::new(1.0, separable);
            let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
            let r = run_sample(&p, 1, 0);
            assert_eq!(r.t_bd, None);
            assert_eq!(r.q_bd, None);
            assert_eq!(r.defects, 0);
        }
    }

    #[test]
    fn end_time_censors() {
        struct Short(ConstantStress);
        impl Stress for Short {
            fn drive(&self, t: f64, n: u32) -> Drive {
                self.0.drive(t, n)
            }
            fn is_piecewise_constant(&self) -> bool {
                true
            }
            fn end_time(&self) -> f64 {
                1.0e-6
            }
        }
        let l = lattice(4, 4);
        let s = Short(stress());
        for separable in [true, false] {
            let law = Flat::new(1.0, separable);
            let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
            let r = run_sample(&p, 2, 0);
            assert_eq!(r.t_bd, None);
            assert!(r.defects < 4);
        }
    }

    #[test]
    fn out_of_range_drive_is_reported() {
        let l = lattice(2, 2);
        let s = ConstantStress(Drive::new(300.0).with_field(2.0e9));
        for separable in [true, false] {
            let law = Flat::new(1.0, separable);
            let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
            let r = run_sample(&p, 0, 0);
            assert!(r.t_bd.is_some());
            assert_eq!(reported_quantities(&r), [Quantity::Field]);
            assert!(!r.time_calibrated);
        }
        let s = stress();
        let law = Flat::new(1.0, true);
        let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
        assert!(run_sample(&p, 0, 0).out_of_range.is_empty());
    }

    #[test]
    fn problem_checks_drive_and_path() {
        let l = lattice(2, 2);
        let law = Flat::new(1.0, true);
        let empty = ConstantStress(Drive::new(300.0));
        assert!(matches!(
            Problem::new(l, NeighbourRule::Face, &law, &empty),
            Err(IntegratorError::MissingDrive(_))
        ));
        struct Ramp;
        impl Stress for Ramp {
            fn drive(&self, t: f64, _: u32) -> Drive {
                Drive::new(300.0).with_field(1.0e9 * t)
            }
            fn is_piecewise_constant(&self) -> bool {
                false
            }
        }
        let p = Problem::new(l, NeighbourRule::Face, &law, &Ramp).unwrap();
        assert_eq!(p.path(), Path::TimeChange);
        let nonsep = Flat::new(1.0, false);
        assert_eq!(
            Problem::new(l, NeighbourRule::Face, &nonsep, &Ramp).unwrap_err(),
            IntegratorError::NotPiecewiseConstant
        );
        let s = stress();
        assert_eq!(
            Problem::new(l, NeighbourRule::Face, &nonsep, &s)
                .unwrap()
                .path(),
            Path::NextReaction
        );
    }

    #[test]
    fn breakpoints_switch_the_rate() {
        // Field 1e9 until t = 0.1, then 2e9 (out of range): rate 1 then 2.
        struct Step;
        impl Stress for Step {
            fn drive(&self, t: f64, _: u32) -> Drive {
                let f = if t < 0.1 { 1.0e9 } else { 2.0e9 };
                Drive::new(300.0).with_field(f).with_current_density(1.0)
            }
            fn is_piecewise_constant(&self) -> bool {
                true
            }
            fn breakpoints(&self) -> &[f64] {
                &[0.1]
            }
        }
        let l = lattice(1, 1);
        let gl = gauss_legendre();
        for separable in [true, false] {
            let law = Flat::new(1.0, separable);
            let p = Problem::new(l, NeighbourRule::Face, &law, &Step).unwrap();
            // E = 0.3: H(0.1) = 0.1, then 0.2 more at rate 2 -> t = 0.2.
            let r = integrate_sample(&p, &gl, 0, 0, |_| 0.3, None, None);
            let t = r.t_bd.unwrap();
            assert!((t - 0.2).abs() < 1e-12, "separable {separable}: {t}");
            assert!((r.q_bd.unwrap() - 0.2).abs() < 1e-12);
            assert_eq!(reported_quantities(&r), [Quantity::Field]);
            // E = 0.05: before the breakpoint, nothing out of range.
            let r = integrate_sample(&p, &gl, 0, 0, |_| 0.05, None, None);
            assert!((r.t_bd.unwrap() - 0.05).abs() < 1e-12);
            assert!(r.out_of_range.is_empty());
        }
    }

    #[test]
    fn current_density_that_comes_or_goes_after_t0_does_not_panic() {
        // Field 1e9 throughout; J set only on one side of t = 0.1.
        struct Switch {
            j_first: bool,
        }
        impl Stress for Switch {
            fn drive(&self, t: f64, _: u32) -> Drive {
                let d = Drive::new(300.0).with_field(1.0e9);
                if (t < 0.1) == self.j_first {
                    d.with_current_density(2.0)
                } else {
                    d
                }
            }
            fn is_piecewise_constant(&self) -> bool {
                true
            }
            fn breakpoints(&self) -> &[f64] {
                &[0.1]
            }
        }
        let l = lattice(1, 1);
        let gl = gauss_legendre();
        for separable in [true, false] {
            let law = Flat::new(1.0, separable);
            // J only before 0.1: Q_BD = 2 * 0.1, the unset part counts as 0.
            let s = Switch { j_first: true };
            let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
            let r = integrate_sample(&p, &gl, 0, 0, |_| 0.3, None, None);
            assert!((r.t_bd.unwrap() - 0.3).abs() < 1e-12);
            let q = r.q_bd.unwrap();
            assert!((q - 0.2).abs() < 1e-12, "separable {separable}: {q}");
            // J only after 0.1: unset at t = 0, so no Q_BD is reported.
            let s = Switch { j_first: false };
            let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
            let r = integrate_sample(&p, &gl, 0, 0, |_| 0.3, None, None);
            assert!((r.t_bd.unwrap() - 0.3).abs() < 1e-12);
            assert_eq!(r.q_bd, None);
        }
    }

    #[test]
    fn default_drive_at_reads_the_count() {
        struct Count;
        impl Stress for Count {
            fn drive(&self, _t: f64, n: u32) -> Drive {
                Drive::new(300.0).with_field(f64::from(n))
            }
            fn is_piecewise_constant(&self) -> bool {
                true
            }
        }
        assert_eq!(Count.drive_at(1.0, &[4, 9, 2]), Count.drive(1.0, 3));
        assert_eq!(Count.try_drive_at(1.0, &[]), Ok(Count.drive(1.0, 0)));
        // The left limit defaults to the drive itself.
        for t in [0.0, 1.0, 2.5] {
            assert_eq!(Count.drive_before(t, 3), Count.drive(t, 3));
        }
    }

    #[test]
    fn left_limit_peak_at_a_breakpoint_is_reported() {
        // Field 1e9 + 1e10 t on [0, 0.1), rising to 2e9 (out of range) as
        // t -> 0.1⁻, then 1e9 (in range) from 0.1 on (#141).
        struct Sawtooth {
            left_limit: bool,
        }
        impl Stress for Sawtooth {
            fn drive(&self, t: f64, _: u32) -> Drive {
                let f = if t < 0.1 { 1.0e9 + 1.0e10 * t } else { 1.0e9 };
                Drive::new(300.0).with_field(f)
            }
            fn drive_before(&self, t: f64, n: u32) -> Drive {
                if self.left_limit && t == 0.1 {
                    Drive::new(300.0).with_field(2.0e9)
                } else {
                    self.drive(t, n)
                }
            }
            fn is_piecewise_constant(&self) -> bool {
                false
            }
            fn breakpoints(&self) -> &[f64] {
                &[0.1]
            }
        }
        let l = lattice(1, 1);
        let gl = gauss_legendre();
        let law = Flat::new(1.0, true);
        let with = Sawtooth { left_limit: true };
        let p = Problem::new(l, NeighbourRule::Face, &law, &with).unwrap();
        // E = 0.3: Γ(0.1) = 0.15, then rate 1 -> t_BD = 0.25, past the jump.
        let r = integrate_sample(&p, &gl, 0, 0, |_| 0.3, None, None);
        assert!((r.t_bd.unwrap() - 0.25).abs() < 1e-12);
        assert_eq!(reported_quantities(&r), [Quantity::Field]);
        assert_eq!(r.out_of_range[0].value, 2.0e9);
        // E = 0.05: breakdown before the breakpoint, peak never reached.
        let r = integrate_sample(&p, &gl, 0, 0, |_| 0.05, None, None);
        assert!(r.t_bd.unwrap() < 0.1);
        assert!(r.out_of_range.is_empty());
        // The default (right limit only) misses it, which is why a stress
        // with such a jump overrides `drive_before`.
        let without = Sawtooth { left_limit: false };
        let p = Problem::new(l, NeighbourRule::Face, &law, &without).unwrap();
        let r = integrate_sample(&p, &gl, 0, 0, |_| 0.3, None, None);
        assert!(r.out_of_range.is_empty());
    }

    #[test]
    fn stress_failure_stops_the_sample() {
        // Rate 1 per cell; the stress has no drive once two cells are
        // defects. A 2 x 2 x 2 lattice needs at least 2 defects to break
        // down along a column, so with cells 0 and 1 first (distinct columns)
        // the sample stops at the second event.
        struct Fails;
        impl Stress for Fails {
            fn drive(&self, _t: f64, _n: u32) -> Drive {
                Drive::new(300.0)
                    .with_field(1.0e9)
                    .with_current_density(1.0)
            }
            fn try_drive_at(&self, t: f64, cells: &[u32]) -> Result<Drive, StressFailure> {
                if cells.len() >= 2 {
                    Err(StressFailure::NoOperatingPoint {
                        defects: u32::try_from(cells.len()).unwrap(),
                    })
                } else {
                    Ok(self.drive_at(t, cells))
                }
            }
            fn is_state_dependent(&self) -> bool {
                true
            }
            fn is_piecewise_constant(&self) -> bool {
                true
            }
        }
        let l = lattice(2, 2);
        let law = Flat::new(1.0, true);
        let p = Problem::new(l, NeighbourRule::Face, &law, &Fails).unwrap();
        assert_eq!(p.path(), Path::NextReaction);
        let gl = gauss_legendre();
        let mut ev = Vec::new();
        let r = integrate_sample(
            &p,
            &gl,
            0,
            0,
            |c| 0.1 * f64::from(c + 1),
            Some(&mut ev),
            None,
        );
        assert_eq!(r.t_bd, None);
        assert_eq!(r.q_bd, None);
        assert_eq!(r.last_defect, None);
        assert_eq!(r.defects, 2);
        assert_eq!(
            r.stress_failure,
            Some(StressFailure::NoOperatingPoint { defects: 2 })
        );
        assert_eq!(ev.iter().map(|e| e.cell).collect::<Vec<_>>(), [0, 1]);
        assert!(r.stress_failure.unwrap().to_string().contains("2 defects"));
        // The default path never fails.
        let s = stress();
        let p = Problem::new(l, NeighbourRule::Face, &law, &s).unwrap();
        assert_eq!(run_sample(&p, 0, 0).stress_failure, None);
    }

    /// The thermochemical E test law of `tests/integrator_thermal.rs`
    /// (`assumed`, `docs/data-provenance.md`).
    fn thermochemical() -> crate::kinetics::thermochemical_e::ThermochemicalE {
        let k = crate::constants::BOLTZMANN.value();
        let a = |v: f64, u: &'static str| Parameter::new(v, u, Source::Assumed, None);
        crate::kinetics::thermochemical_e::ThermochemicalE::new(
            a(1.0, "1/s"),
            a(5.0e8, "V/m"),
            a(400.0, "K"),
            a(k * 2.0e4, "J"),
            a(k * 1.0e-6, "C m"),
            a(1.0, "1"),
        )
        .unwrap()
    }

    /// A hot spot `T = 400 − 20 + spread / (1 + r²)` K around the lattice
    /// centre, `r` in cells.
    fn hot_spot(l: &Lattice, spread: f64) -> Vec<f64> {
        let (nx, ny, nz) = l.dims();
        let c = |n: u32| f64::from(n - 1) / 2.0;
        (0..l.cell_count())
            .map(|i| {
                let (x, y, z) = l.coords(i);
                let r2 = (f64::from(x) - c(nx)).powi(2)
                    + (f64::from(y) - c(ny)).powi(2)
                    + (f64::from(z) - c(nz)).powi(2);
                380.0 + spread / (1.0 + r2)
            })
            .collect()
    }

    /// `E = e0 (1 + t / t0)`, `J = 1`: a ramp, not piecewise constant.
    struct FieldRamp {
        t0: f64,
        end: f64,
    }

    impl Stress for FieldRamp {
        fn drive(&self, t: f64, _: u32) -> Drive {
            Drive::new(400.0)
                .with_field(6.0e8 * (1.0 + t / self.t0))
                .with_current_density(1.0)
        }
        fn is_piecewise_constant(&self) -> bool {
            false
        }
        fn end_time(&self) -> f64 {
            self.end
        }
    }

    /// Runs one sample of the per-cell time change with `bins` (or a full
    /// sweep) and returns the result, the events and the root solves.
    fn per_cell_sample(
        p: &Problem<'_>,
        bins: Option<usize>,
        sample: u32,
    ) -> (SampleResult, Vec<Event>, usize) {
        let th = p.thermal.unwrap();
        let mut detector = Detector::new(p.lattice, p.rule);
        let mut report = Report::new(p.law.validity(), &p.lattice, Some((th.min, th.max)), None);
        let mut result = SampleResult {
            sample,
            t_bd: None,
            q_bd: None,
            defects: 0,
            last_defect: None,
            out_of_range: Vec::new(),
            time_calibrated: false,
            stress_failure: None,
        };
        let mut events = Vec::new();
        let solves = per_cell_time_change(
            p.stress,
            p.law,
            th.temperatures,
            bins,
            &gauss_legendre(),
            &|c| variate(5, sample, c),
            &mut detector,
            &mut report,
            &mut result,
            Some(&mut events),
        );
        result.out_of_range = report.found;
        (result, events, solves)
    }

    fn bits(r: &SampleResult, events: &[Event]) -> Vec<u64> {
        let mut v = vec![
            r.t_bd.map_or(u64::MAX, f64::to_bits),
            r.q_bd.map_or(u64::MAX, f64::to_bits),
            u64::from(r.defects),
            r.last_defect.map_or(u64::MAX, u64::from),
        ];
        v.extend(
            events
                .iter()
                .flat_map(|e| [e.time.to_bits(), u64::from(e.cell)]),
        );
        v
    }

    #[test]
    fn per_cell_time_change_bound_is_bit_identical_to_the_full_sweep() {
        let law = thermochemical();
        for (l, spread, end) in [
            (lattice(4, 3), 90.0, f64::INFINITY),
            (lattice(6, 4), 90.0, f64::INFINITY),
            (lattice(6, 4), 10.0, f64::INFINITY),
            (lattice(6, 4), 90.0, 2.0e-3),
        ] {
            let temps = hot_spot(&l, spread);
            let ramp = FieldRamp { t0: 1.0e-2, end };
            let p = Problem::new(l, NeighbourRule::Face, &law, &ramp)
                .unwrap()
                .with_temperatures(&temps)
                .unwrap();
            assert_eq!(p.path(), Path::PerCellTimeChange);
            assert!(p.early_exit());
            for sample in 0..12 {
                let (full, ef, n_full) = per_cell_sample(&p, None, sample);
                assert_eq!(n_full, l.cell_count() as usize);
                for bins in [1, 4, BOUND_BINS] {
                    let (r, e, n) = per_cell_sample(&p, Some(bins), sample);
                    assert_eq!(
                        bits(&r, &e),
                        bits(&full, &ef),
                        "bins {bins}, sample {sample}"
                    );
                    assert_eq!(r.out_of_range, full.out_of_range);
                    assert!(n <= n_full && n >= e.len());
                }
                // The public entry point takes the bound with BOUND_BINS.
                let (r, e) = run_sample_with_events(&p, 5, sample);
                assert_eq!(bits(&r, &e), bits(&full, &ef));
            }
        }
    }

    /// The cost measurement quoted in `docs/design/m2-kinetics.md` section
    /// 5.4: root solves per sample with the bound (1 and `BOUND_BINS` bins)
    /// against `K`, and the cells that fire. Run with
    /// `cargo test --release -p frenkel --lib per_cell_time_change_cost -- --ignored --nocapture`.
    #[test]
    #[ignore = "measurement, prints a table"]
    #[allow(clippy::cast_precision_loss)]
    fn per_cell_time_change_cost() {
        let law = thermochemical();
        for (side, layers) in [(8, 4), (16, 6), (32, 8)] {
            let l = lattice(side, layers);
            for spread in [10.0, 30.0, 90.0] {
                let temps = hot_spot(&l, spread);
                let ramp = FieldRamp {
                    t0: 1.0e-2,
                    end: f64::INFINITY,
                };
                let p = Problem::new(l, NeighbourRule::Face, &law, &ramp)
                    .unwrap()
                    .with_temperatures(&temps)
                    .unwrap();
                let samples = 8_u32;
                let (mut fired, mut one, mut many) = (0, 0, 0);
                let start = std::time::Instant::now();
                for s in 0..samples {
                    let (_, e, n) = per_cell_sample(&p, Some(BOUND_BINS), s);
                    fired += e.len();
                    many += n;
                }
                let per_solve = start.elapsed().as_secs_f64() / many as f64;
                for s in 0..samples {
                    one += per_cell_sample(&p, Some(1), s).2;
                }
                let k = f64::from(l.cell_count()) * f64::from(samples);
                println!(
                    "K {} spread {spread} K: fired/K {:.4}, solves/K 1 bin {:.4}, {} bins {:.4}, {:.1} us per solve",
                    l.cell_count(),
                    fired as f64 / k,
                    one as f64 / k,
                    BOUND_BINS,
                    many as f64 / k,
                    per_solve * 1e6,
                );
            }
        }
    }

    /// `ClockGamma::at` is `integrate` bit for bit, before, at and between
    /// the breakpoints and past the last one; breakpoints at or past the end
    /// time are dropped, as `integrate` never reaches them.
    #[test]
    fn clock_gamma_is_integrate_bit_for_bit() {
        let gl = gauss_legendre();
        let g = |t: f64| (1.0 + t).powf(1.7) * (0.3 * t).sin().abs();
        let breakpoints = [0.25, 1.0, 3.5, 7.0];
        let clock = ClockGamma::new(&gl, &breakpoints, 7.0, g);
        assert_eq!(clock.breaks, [0.25, 1.0, 3.5]);
        for t in [0.0, 0.1, 0.25, 0.6, 1.0, 2.0, 3.5, 5.0, 7.0] {
            let want = integrate(&gl, &breakpoints, t, g);
            assert_eq!(clock.at(t).to_bits(), want.to_bits(), "t {t}");
        }
    }

    /// Edge case 1 of #243: a tied event moves to the next `f64` above the
    /// previous one when that stays inside the segment.
    #[test]
    fn bump_moves_a_tied_event_to_the_next_float() {
        // A later time is kept as is.
        assert_eq!(bump_tied_time(1.0, 1.5, 2.0), Some(1.5));
        assert_eq!(bump_tied_time(f64::NEG_INFINITY, 0.0, 2.0), Some(0.0));
        // A tie moves one ulp up, open-ended or not.
        for prev in [0.0_f64, 1.0e-300, 1.0, 3.7e5] {
            let up = f64::from_bits(prev.to_bits() + 1);
            assert_eq!(bump_tied_time(prev, prev, 2.0 * prev + 1.0), Some(up));
            assert_eq!(bump_tied_time(prev, prev, f64::INFINITY), Some(up));
        }
        // The next float is still allowed when it is just below the end.
        let prev = 1.0_f64;
        let end = f64::from_bits(prev.to_bits() + 2);
        assert_eq!(bump_tied_time(prev, prev, end), Some(prev.next_up()));
    }

    /// Edge case 1 of #243: when the next `f64` reaches the segment end, no
    /// time inside the segment is later than the previous event.
    #[test]
    fn bump_refuses_when_it_reaches_the_breakpoint() {
        let prev = 1.0_f64;
        assert_eq!(bump_tied_time(prev, prev, prev.next_up()), None);
        // An event stamped at the breakpoint itself cannot be followed by a
        // tie in the same segment.
        assert_eq!(bump_tied_time(prev, prev, prev), None);
        // The next float above `f64::MAX` is infinite, which no open-ended
        // segment holds strictly inside it.
        assert_eq!(bump_tied_time(f64::MAX, f64::MAX, f64::INFINITY), None);
    }

    /// Edge case 2 of #243: the cell choice rejects the top `2^53 mod n`
    /// integers and is uniform. Frequency part: 70 000 draws over `n = 7`
    /// from one fixed stream, chi-square with 6 degrees of freedom against
    /// equal frequencies at alpha = 0.001 (critical value 22.458).
    #[test]
    fn cell_choice_is_unbiased_for_non_power_of_two_n() {
        const SPAN: u64 = 1 << 53;
        #[allow(clippy::cast_precision_loss)]
        let as_uniform = |m: u64| m as f64 / SPAN as f64;
        for n in [3_u64, 7] {
            let zone = SPAN - SPAN % n;
            // Every value of the rejected zone is rejected; the source then
            // gives an accepted value, which is the one returned.
            let mut crafted = (zone..SPAN).chain([zone - 1]).map(as_uniform);
            let mut calls = 0;
            let i = uniform_index(usize::try_from(n).unwrap(), || {
                calls += 1;
                crafted.next().expect("an accepted draw comes last")
            });
            assert_eq!(calls, SPAN - zone + 1, "n = {n}");
            assert_eq!(i as u64, (zone - 1) % n);
            // The last accepted residue cycle is complete: `zone` is a
            // multiple of `n`.
            assert_eq!(zone % n, 0);
            // Low values map to their residue.
            for m in 0..2 * n {
                assert_eq!(uniform_index(n as usize, || as_uniform(m)) as u64, m % n);
            }
        }
        let mut rng = stream(243, 0, 0);
        let mut counts = [0_u32; 7];
        let draws = 70_000;
        for _ in 0..draws {
            counts[uniform_index(7, || uniform(&mut rng))] += 1;
        }
        let expected = f64::from(draws) / 7.0;
        let chi2: f64 = counts
            .iter()
            .map(|&c| (f64::from(c) - expected).powi(2) / expected)
            .sum();
        assert!(chi2 < 22.458, "chi-square {chi2}, counts {counts:?}");
    }
}

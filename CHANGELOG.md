# Changelog

All notable changes to this project are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/).

## [Unreleased]

### Fixed

- Constant-current stress (#921) preserves the current of identical columns
  at the voltage ceiling. The CLI names rejected input keys, qualifies a
  truncated ceiling current and warns when samples use a truncated
  direct-tunnelling current. `IntegratorSummary` gains `truncated_samples`.

- The period-average bound of a duty-cycled projection (#870, M11) no longer
  cancels to zero when one level holds nearly the whole period.

### Added

- The [M4 well survey](docs/design/m4-conduction.md#19-well-intervals-and-transmission)
  (#936) measures WKB transmission errors and flags the 1/2/1 nm mirror
  stack at ±2 V for direct-tunnelling users.
- The direct-tunnelling channel is compared with measured low-bias leakage
  (#360, M4; [`docs/validation/conduction-leakage.md`](docs/validation/conduction-leakage.md)).
  For Lo et al. 1997, the 2.91 nm SiO2 curve spans 4.24 decades. With one
  fitted mass the model predicts 8.95 times the measured current at 0.55 V
  and stays within a factor of four at the other 146 points across four
  thicknesses. Against Xu et al. 2002, a 4 nm HfO2 / 1 nm SiO2 stack, it
  is 2.36 to 5.36 decades high with read HfO2 parameters and misses the
  polarity and temperature dependence. The digitized points are in
  `docs/validation/conduction-leakage-*.csv`. No library code changes.

- The leakage report compares elastic stress-induced leakage on M1 defects
  in a 5.8 nm film with a control using evenly spaced traps (#360). The
  control gives apparent Fowler–Nordheim barriers of 0.34 to 2.59 eV across
  trap depths and field windows. The report flags slope reversals on coarse
  M1 lattices. Against Takagi et al. at 1.15 C/cm², the control rises too
  steeply at four of five assumed depths. On intact 2.5 nm SiO2 from
  Schuegraf and Hu, the unchanged Lo fit underpredicts by up to 309× over
  4.83 decades through 2 V.

- A `[capacitive]` section of `frenkel-cli run` and `frenkel.run` (#898,
  M5/M6, [`docs/design/m6-cli.md`](docs/design/m6-cli.md)): the coupled
  capacitive discharge through a growing spot, with series inductance, an
  in-segment supply, a surviving barrier, and later pulses after pauses and
  voltage resets. `Input` and `Summary` gain the public field `capacitive`.

- `[model_selection]` in `frenkel-cli run` and `frenkel.run` compares rate
  laws by AIC and BIC on right-censored lifetime data from multiple voltages
  (#899, M11). The new `model_selection` summary block lists each fit and
  every law tied for the lowest AIC. The CLI writes it to `summary.json`
  and writes one row per law to `model_selection.csv`. Rust struct literals
  for `Input` and `Summary` gain a `model_selection` field, and `Report`
  gains `model_selection_table`.
- With `levels` and `target_life`, the `[projection]` section of
  `frenkel-cli run` and `frenkel.run` reports for each law the largest common
  scale of the profile's voltages meeting the target (#890, M11): the peak
  active voltage and the multiplier, or a typed no-limit reason. A profile's
  `target_life` was previously accepted and ignored. `ProfileSummary` gains
  the public field `target_life` and `ProfileLawSummary` the field
  `max_voltage`.
- `[circuit]` accepts `spot_law = "coupled"` in `frenkel-cli run` and
  `frenkel.run` (#889). The spot conductance sets the contact mode count
  for growth, ensemble read-out and closed-loop stress. The default is `"fixed"`.

- A `[recovery]` section of `frenkel-cli run` and `frenkel.run` (#887, M9,
  [`docs/design/m6-cli.md`](docs/design/m6-cli.md)): the two-state recovery
  model of `frenkel::recovery` under a pulsed or bipolar field, with lifetime
  quantiles and their ratio to the duty identity (the same model, recovery
  on, at the constant on field, divided by the duty). `Input` and `Summary`
  gain the public field `recovery`. Outputs of inputs without the section
  are unchanged.
- A coverage study of the projection interval under a duty-cycled use profile
  (#888, M11; `docs/reports/m11-projection.md`, section 8). 35 of 36 cells with
  at least 30 mean failures lie in 95 ± 2 %; one covers 0.929 and fails.
  `frenkel::stats::projection_profile` gains `run_profile_study`,
  `run_profile_cell`, `true_profile_life`, `STUDY_PROFILES` and the two table
  renderers.

- A `[network]` section of `frenkel-cli run` and `frenkel.run` (#883, M4/M6,
  [`docs/design/m6-cli.md`](docs/design/m6-cli.md)): the shunt-loaded supply
  line of `frenkel::network`, solved alone or driving a constant-voltage
  `[integrator]` at the delivered voltage, and the bounded search for the
  largest number of identical spots. `frenkel::network` gains
  `Ladder::shunt_currents`, and `UniformLine::ladder` is now public.
  Outputs of inputs without the section are unchanged.
- A reader of the shared dielectric structure file, `format_version` 1 (#878,
  M8, M6). With the `structure` Cargo feature, `frenkel::structure::read` returns
  the layers from the applied-voltage electrode (the file's top) to ground,
  with their lattices and permittivity provenance. On the command line `[stack]` and
  `[stack_mc]` take `structure = "file.json"` in place of `layers`, with
  `[stack_mc.layer_settings.<name>]` for the run settings; `summary.json`
  gains `structure_files`, and sweeps hash and capture the file and support
  quoted axis paths for layer names containing periods.
  `StackSection` and `StackMcSection` gain the public field `structure`
  (the latter also `layer_settings`). Their `layers` fields
  are now optional to distinguish an omitted key from an empty array.
  `Summary` and the sweep `Manifest` gain `structure_files`.
  `LatticeError::Unrepresentable` reports a derived area or thickness
  outside the finite positive range.
- An opt-in coupled spot law for the stack I–V (#857,
  [`docs/design/m5-coupled-spot.md`](docs/design/m5-coupled-spot.md)).
  `SpotModel::coupled` keeps the contact's barrier and sets its mode count
  from the spot's grown conductance, so that below the branch cut-off the
  spot's zero-bias conductance is `g_spot` and its current is
  `QuantumPointContact::coupled_current`, `G_BD V` times a shape factor of
  the barrier and the bias. The fixed contact, the ohmic branch, the
  selection and every result without the option are bit-identical; the law
  is exactly odd, strictly increasing and without a ceiling on the
  conductance. The Linder 2001 comparison is rerun with it
  ([`docs/validation/m5-linder2001.md`](docs/validation/m5-linder2001.md),
  section 6b): with the example's contact the median leakage is `1.4x` to
  `3.5x` higher than the ohmic median at every limit, and no run fails at
  the sweep's cut-off. `frenkel::compliance_validation` gains `coupled_runs`
  and `render_coupled`, `Branches` on `LimitResult` (the median member's
  spot branch at the first stress sample, at the stop and at the read) and
  `branch_start` on `Member`.
- `[projection]` takes a duty-cycled use profile (#870, M11): `levels` in
  place of `use_voltage`, with an optional `period`, for `frenkel-cli run` and
  `frenkel.run`. The summary reports each law's life, interval, effective
  scale and, with a period, the relative period-average bound. Scalar inputs
  and their summaries are unchanged. For Rust users of `frenkel-cli`,
  `Summary::projection` is now a `ProjectionReport` enum, and
  `ProjectionSection::use_voltage` and `target_life` are `Option`s.
- The voltage rating on the command line and in Python (#877, M11): a
  `[rating]` section (`schema_version = 1`) with a reference failure point, a
  target area and fraction and a finite budget, and `[rating.uncertainty]` for
  the reference fraction and the power-law exponent. `summary.json` gains a
  `rating` block with each anchored law's maximum peak bias, or why there is
  none. `frenkel_cli::input::Input` and `frenkel_cli::output::Summary` gain a
  `rating` field.

- The maximum voltage scale of a use profile for a target life (#872, M11).
  `frenkel::stats::projection_profile::max_profile_voltage` scales every level
  voltage by one factor at fixed duty fractions and returns, for each of the
  four laws, the highest peak voltage (V) as a `MaxVoltage`
  (`ProfileLawMaxVoltage`), over the bracket of the one-voltage solve. Library
  only.
- A damage export as the dose input of a breakdown run (#865, M4).
  `frenkel::radiation::film_layer_doses` maps a `# damage export v2` map onto
  the layers of a lattice, given the `x` of the film top: energy and mass are
  split by depth overlap and summed over all lateral cells. On the command
  line, `[radiation]` takes `damage_export` with `film_top_m` in place of
  `dose_gy`, and `summary.json` gains a `damage_export` block with the file's
  SHA-256, producer metadata and the layer doses. A relative path is resolved
  against the base input file's directory in both standalone runs and sweeps.
  Sweeps capture the export in the manifest for resume and replay. Standalone
  input given as text needs an absolute path. `RadiationSection::dose_gy` is now an
  `Option`, and `RadiationSection::to_library` takes the doses.

- `rate_law.law` accepts `sqrt_e` (keys `lambda_ref`, `E_ref`, `T_ref`,
  `Ea0`, `g`, optional `ion_flux`) and `impact_damage` (`lambda_ref`,
  `E_ref`, `gamma`, `a`) in `[integrator]`, `[stack_mc]` and `[gap]` (#863).
  The `gap` block of `summary.json` gains `out_of_range`, and `ion_flux` for
  `sqrt_e`. See [the example](examples/gap_sqrt_e.toml).
- Lifetime projection under a duty-cycled use voltage (#858, M11).
  `frenkel::stats::projection_profile` projects the four fitted laws to a
  periodic profile of voltage levels (`Level`, `UseProfile`) under additive
  damage with no recovery: the life is Weibull with the fitted shape and the
  effective scale `1 / η_eff = Σ_i f_i / η(V_i)`, the same fraction, area and
  temperature factors as `stats::projection`, a delta-method interval through
  the joint fit uncertainty of the combined rate, the same ΔAIC candidate and
  factor-2 spread rules, and per law the bound on its period-average error
  when the profile carries its period. A level at 0 V adds no damage. One
  level is `stats::projection::project` at that voltage bit for bit; an on
  level at duty `D` with an off state at 0 V gives `t_F(on) / D`. Empty
  profiles, negative or non-finite voltages and fractions, fractions not
  summing to 1 within `FRACTION_SUM_TOL` (1e-9) and profiles with no level
  adding damage are refused. `frenkel::projection_pulsed_validation` checks it
  against `PulsedStress` Monte Carlo of the power law on the M9 test lattice
  (three duties and one two-active-level wave, period 1 ms, `F` = 0.1):
  every case agrees within 3.5 standard deviations of sampling and fitting
  plus the period-average bound; the block is in
  `docs/reports/m11-projection.md`, section 5, with the limits of period
  averaging and the assumption of no recovery in section 6.
- `frenkel-cli run` and `frenkel.run` accept an optional `[gap]` section
  (#859) for breakdown across a lateral or vertical gap at constant voltage
  (`frenkel::gap`, M8), with either geometry, an optional spacing spread, an
  optional end time and seeded sample controls. `samples.csv` holds
  `sample,tile,t_BD,censored`, bit for bit with `frenkel::gap::run` on any
  thread count. `summary.json` gains a `gap` block whose `weibull` sub-block
  reports the characteristic life `t_63` (`eta`) and slope (`beta`) of the
  `t_BD`, or says why the sample has no fit. The spacing spread is reported
  `assumed`. Sweeps record the gap's seed controls and replay from the
  manifest. See [the example](examples/gap.toml).
- `frenkel-cli run` and `frenkel.run` accept a standalone `[projection]`
  table of right-censored observations at several stress voltages (#830).
  The summary compares four fits and their 95% life intervals. When the
  candidate laws disagree it reports their individual lives and spread.
- `[growth]` runs field-driven breakdown paths from TOML in the CLI and
  Python (#828). Reports include contact probabilities, stopping reasons,
  step quantiles and optional paths. Sweeps can vary a named conductor's
  voltage and plot its contact probability.
- `frenkel-cli` accepts an optional `[population]` section for constant-voltage
  films and planar stacks without conduction (#829). It records each sample's
  draws and reports intrinsic, extrinsic and combined failure fractions at
  requested times. See [the example](examples/population.toml).
- Per-voxel absorbed dose from a `lindhard` damage export v2 (#794). The
  Tier A pin of `lindhard` moves from `c0eb1da7` to `99484438` (the merge
  of its PR 909, which ships `# damage export v2`); the crate's
  dependencies are unchanged, so `Cargo.lock` moves one line.
  `frenkel::radiation` gains `damage_export_dose(&VoxelReport)`, the
  validated dose boundary of `docs/design/shared-blocks.md` 12.2, and
  `read_damage_export(&str)`, which calls the reference reader
  `lindhard::tally::VoxelReport::read_export_csv` and returns the file's
  provenance; no second CSV parser is written. Each row's `electronic_ev`,
  `lattice_ev`, `rest_ev` and their sum `deposited_ev` must be finite and
  non-negative (zero-mass rows and the out-of-grid `outside` channels
  included); a missing, negative or non-finite `mass_kg` is refused with
  `DoseConversionError` and nothing is assumed in its place; a zero-mass
  voxel gets no dose and no division, and its energy is counted once in
  `DamageExportDose::total_ev` with the three `outside` channels. The dose
  is `(deposited_ev * J_PER_EV) / mass_kg`, multiply then divide (`1.0 *
  J_PER_EV / 1e-21` is `160.2176634` Gy; the other order differs in the
  last bit), and a quotient that overflows binary64 (`1e8` eV over
  `1e-323` kg) is a typed error. Doses stay on the export's grid: layer
  assignment, depth-axis mapping and resampling are not done.
- Restricted calibration of the power-law time scale on measured SiO2 data
  (#343, M11). The 17 `T_63(V_G)` symbols of Wu et al. 2002 Fig. 4 (2.67 nm,
  140 °C, four areas) are digitized from the embedded figure
  (`scripts/sio2-wu2002-fig4-extract.py`), recorded in
  `docs/validation/sio2-calibration.md` and
  `docs/literature/sio2-breakdown-time.md`, and `tests/sio2_calibration.rs`
  fits `lambda_ref` on two points of the 10⁻⁸ cm² series and reproduces the
  three held-out points within 0.14 decades. No production constant changes:
  `LAMBDA_REF` stays `assumed` and `time_calibrated` stays false.
- Suñé 2001 comparison for the M1 validation (#768, M1). `validation::SUNE_2001_SETS`
  and `validation::SUNE_2001_T_INT` carry the paper's fitted cell sizes
  (`a0` = 2.34 nm at `α` = 1, 1.17 nm at `α` = 0.5) and interfacial thickness
  (`t_int` = 1.23 nm) as cited parameters. `validation::slope_rows` and
  `validation::weibit_rows` compare each sweep point with the paper's Eq. (9)
  slope and Eq. (5) Weibit, with Eqs. (3)–(4) and the exact fixed-count column
  model as references; `validation::weibit`, `validation::weibit_survival`,
  `validation::weibit_secant_slope`, `ColumnModel::weibit_poisson`,
  `ColumnModel::weibit_independent`, `ColumnModel::quantile_fraction_poisson`
  and `ColumnModel::quantile_fraction_independent` support them, and
  `validation::PointResult` gains `k_sorted`. The
  `percolation_validation` example writes
  `docs/validation/percolation_sune_slope.csv` and
  `docs/validation/percolation_sune_weibit.csv`, byte-identical on 1, 2 and 8
  threads; the results are in `docs/validation/percolation.md`, section 11.
- Coaxial cylindrical 1-D dielectric stack solver (#752, M3). `fields::Geometry`
  adds `Geometry::CoaxialCylindrical { r_inner: Parameter }` alongside the
  `Geometry::Planar` default, with `fields::solve_coaxial_stack_uncharged`,
  `fields::solve_stack_with_geometry`, `fields::solve_stack_uncharged_with_geometry`,
  `fields::CoaxialStackSolution`, `fields::ShellBoundaryField` and
  `fields::GeometrySolution`. For charge-free concentric shells ordered from
  inner to outer, computes `S = sum_j ln_1p(d_j / r_j) / eps_j`,
  `E_j(r) = V / (eps_j r S)` and `C/L = 2 pi eps0 / S` (F/m), exposing signed
  potential, shell voltage drops, one-sided radial boundary fields and
  radius/depth/shell query accessors while preserving planar `C/A` (F/m^2).
  `frenkel-cli`'s `[stack]` section adds optional `geometry` (`"planar"` or
  `"coaxial_cylindrical"`) and `r_inner` (m, finite and positive), rejects
  nonzero `sheet_charge` in cylindrical geometry and leaves planar inputs and
  JSON output unchanged when `geometry` is omitted.
- Radial direct and Fowler–Nordheim tunnelling through coaxial dielectric
  shells (#753, M4). `PotentialProfile::coaxial` and
  `PotentialProfile::with_geometry` build the conduction profile from the
  shared charge-free radial solve (#752), with `U` affine in `ln r` inside each
  shell, and `StackIv::with_geometry` selects the geometry of the stack I–V
  under a signed voltage. The shared WKB integral evaluates the action `2 ∫ κ dr`
  along the radial distance with exact turning points and per-shell masses,
  and converges to the planar action at `O(L / r_inner)`. Fowler–Nordheim
  gains a radial path, `A F_inj^2 exp(-S)` with the local field at the
  injecting shell boundary (`FnRadialCoefficients`) and the action through
  all shells. `ImageForce::try_barrier_heights` checks the geometry while
  `barrier_heights` keeps its planar signature. The current density is
  referred to the injecting shell boundary (`2 π r J = I/L`;
  `PotentialProfile::cathode_radius`). Image-force lowering, a semiconductor
  electrode, Poole–Frenkel and the closed-form Fowler–Nordheim coefficients
  are planar only and refuse a coaxial stack with an explicit
  `PlanarOnlyOption` error. Planar inputs and results are unchanged bit for
  bit; radial outputs are bit-identical across 1, 2 and 8 threads.
- Radial sub-slab hazards in the coaxial stack Monte Carlo (#754, M8).
  `Stack::with_geometry` puts the layered breakdown run on the shared radial
  solve (#752): each cell layer of a shell is a sub-slab whose cells read the
  local field at their mid-depth and the potential drop across the sub-slab
  (`Problem::with_cell_drives`), and the cylindrical volume measure relative
  to a reference face area at the inner electrode,
  `(r_lo + r_hi) / (2 r_inner)` (`CoaxialStackSolution::volume_ratio_between`),
  is their hazard weight through the new `Problem::with_cell_weights`
  (a per-cell factor on the rate; a map of ones changes nothing).
  `CoaxialStackSolution::voltage_drop_between` sums a drop over the shells a
  slab spans. `GroupInjection::radial` carries the conduction solve's radial
  solution at its effective bias (`PotentialProfile::effective_bias`, the
  applied voltage plus the built-in rise), so `Stack::with_conduction` keeps
  the built-in field in the depth drives and checks matching geometry,
  radius and layer depths. The matched uniform-layer test at positive bias
  without conduction gives relative median breakdown-time error
  `O(total thickness / r_inner)` for its smooth field-only law. Field-driven
  convergence requires matching limiting fields at each cell in the law's
  sign convention. Coaxial conduction retains local fields in graded groups
  and any built-in field at equilibrium. Planar conduction uses group-mean
  fields and reports zero field at equilibrium. At negative bias the
  uncoupled planar drive keeps the field sign and the coaxial cells use its
  magnitude. Voltage-dependent laws keep the local sub-slab drop, which
  differs from the full planar layer drop in multi-cell layers.
  `frenkel-cli`'s `[stack_mc]` adds the `geometry` and `r_inner` keys of
  `[stack]` (image force refused with the coaxial geometry by key path)
  and reports `geometry` and `r_inner` in its summary. Planar inputs and
  results are unchanged bit for bit; radial samples are bit-identical
  across 1, 2 and 8 threads.
- Coaxial cylindrical stack checks in the validation report and a runnable
  example (#774, M3/M8). `stack_validation::coaxial_electrostatics_result`,
  `coaxial_median_result`, `coaxial_current_result` and
  `coaxial_determinism_differences` feed nine new report rows on the radial
  solve (#752) and the radial per-layer Monte Carlo path (#754). M3:
  `r eps E` is continuous across every shell boundary, the shell drops sum
  to the applied voltage, `C/L` equals `2 pi eps0 / sum_i ln(r_{i+1} / r_i) / eps_i`
  within 1e-12, and the capacitance per area `(C/L) / (2 pi r_inner)`
  approaches the planar `C/A` within `2 d / r_inner` over `r_inner / d` from
  10 to 1e5 (`m3.coaxial_displacement_continuous`,
  `m3.coaxial_voltage_conserved`, `m3.coaxial_capacitance_closed_form`,
  `m3.coaxial_planar_limit`). M8, on a matched field-sensitive fixture: the
  median time to breakdown at `r_inner = d` is at least 10 % below the planar
  one and within 1 % of it at `r_inner = 100 d`; the direct-tunnelling
  current density at the injecting inner surface at `r_inner = L` is at least
  25 % above the planar one and within 1 % of it at `r_inner = 320 L`; the
  radial samples are bit-identical on 1, 2 and 8 threads
  (`m8.coaxial_median_shorter_near`, `m8.coaxial_median_planar_far`,
  `m8.coaxial_current_rises_near`, `m8.coaxial_current_planar_far`,
  `m8.coaxial_thread_determinism`). The planar and coaxial thread-determinism
  rows require the `parallel` feature. The coaxial checks share one `assumed` provenance
  row. `examples/stack_coaxial.toml` runs the two-shell `examples/stack.toml`
  stack around a 10 nm inner electrode through `[stack]`, is listed in
  `docs/usage.md`, and is checked against the library solve and across
  thread counts by `crates/frenkel-cli/tests/examples.rs`.
- Radial sub-slab drives and shell-volume weights on the shared lattice
  (#775, M8). `Stack::one_lattice` forwards the coaxial sub-slab drives and
  hazard weights of #754 to `OneLattice` in layer order, so a percolation
  path that crosses the shell interfaces reads the local field, the
  sub-slab drop and the layer's other entries at every cell layer, with the
  sub-slab's weight on every cell of the plane. `OneLattice::with_depth_weights`
  sets one weight per cell layer (expanded over the lateral plane once;
  `depth_weights` and `cell_weights` read them back) and
  `OneLattice::problem` hands the map to `Problem::with_cell_weights`.
  `OneLattice::new`, the planar one-lattice run and the incompatible-layer
  refusal are unchanged. A single curved shell is the independent
  single-layer run bit for bit; at `r_inner = 1 m` the curved and planar
  shared-lattice failure statistics agree to `4e-9`, and both runs are
  bit-identical across 1, 2 and 8 threads.
- One-way coupling of capacitive-discharge transient Joule power into the
  spatially resolved multi-material heat solver (#751, M5/M7):
  `thermal::field::ThermalTransient` maps channel powers or RK4 interval
  energies uniformly by volume onto validated medium cells. It retains sub-step
  temperature changes when computing heat storage and sink flow, and tracks
  peak temperature by region. `ThermalBalance` reports the backward-Euler
  energy balance, and `HeatField::stored_energy_change` computes storage from
  two temperature fields. `compliance::{ThermalCoupling,
  CoupledThermalDischarge, discharge_thermal, discharge_thermal_with,
  discharge_spot_thermal_with, continue_discharge_thermal_with,
  continue_discharge_spot_thermal_with}` drive the heat field alongside the
  capacitive RK4 trajectory while preserving bit-identical electrical
  trajectories and determinism across 1, 2, and 8 threads.
  Both continuation functions accept `coupling.resume_from(&previous)` to
  carry sub-step heat into the next segment.
- Published manual at <https://frenkel.2amlogic.com/manual/> (`book/`): an
  mdBook whose chapters `{{#include}}` the documents under `docs/` (user
  guide, architecture, every design note, Weibull statistics, validation and
  data provenance) instead of copying them, with the rustdoc pages of the
  workspace under `manual/api/`; a `MANUAL` link in the header, the About
  panel and the footer of the browser game; and an internal-link check of the
  built site in CI (`scripts/check-site-links.py`).
- WebAssembly front end (`crates/frenkel-wasm`, `#![forbid(unsafe_code)]`,
  `< 250 KB` `.wasm`), optional `fieldmap` and `parallel` Cargo features on
  `crates/frenkel` (both enabled by default for full backwards compatibility),
  pinned `wasm-bindgen` CI workflow (`.github/workflows/wasm.yml`), and the
  static browser physics instrument and pinch-the-gate oxide percolation game
  (`site/` + `scripts/deploy-site.sh`).
- Material parameter sets for the dielectric between conductors and its
  cap (#374, M8). `materials::{SIO2, SICOH, SICNO, CAP_INTERFACE}` hold the
  dense SiO2-like dielectric (SiO2 and FSG), the carbon-doped SiCOH and
  SiOC, the SiC(N,O) cap and the dielectric/cap interface, with every value
  from a read source (Robertson and Wallace 2015; Suzumura et al., IRPS
  2006, p. 484; Chen et al., IRPS 2006, p. 46) and the spread between
  papers kept; `materials::SIN` gains the SiN cap of Suzumura et al.
  `Quantity` gains `LifetimeActivationEnergy`, `CuDiffusionActivationEnergy`
  and `BarrierHeight`. `Kind` gains `Stated` and `Fitted`. The cap interface
  is a layer with its own √E law:
  weakening it moves the breakdown into it (share 0.0008 at a quarter of
  the bulk's rate to 0.940 at four times, exact per sample; in a one-cell
  gap the share is the competing exponentials), and with its fitted
  permittivity of 4.9 against 3.7 for FSG it is the weaker path below the
  reference field. For dense SiCOH between lines 0.1 µm apart the √E law on
  Chen's Fig. 3 fit reproduces Table 2's average failure times at 5 MV/cm
  within a factor 1.15 (the paper's other two coefficients are 2.7 and 4.6
  off) and the field dependence of Fig. 1 within 1.8; from 5.0 to 0.5 MV/cm
  at 150 °C the candidate laws span 8.0 decades of lifetime over the √E
  forms and 25.3 with the impact-damage form. Not met: no read source gives
  the absolute `t_63` and the Weibull slope of one distribution (the
  measured slopes, 1.08 to 1.91, lie between the one- and two-cell fits
  for a uniform gap with a 12 × 12 cross-section). The sources tried are
  recorded in `docs/reports/m8-interconductor.md` and on #289.
- Rate laws for the dielectric between neighbouring conductors (#372,
  M2). `kinetics::sqrt_e::SqrtE` is the √E law of Cu-ion drift,
  `TF = A (E/E_ref)^(-p) exp[(Ea0 − g √E)/(k_B T)]`, from Chen et al.
  (IRPS 2006, p. 46, Eq. (6c)) and Suzumura et al. (IRPS 2006, p. 484,
  Eqs. (3) and (6)), both read: the Schottky form (`IonFlux::Schottky`,
  `p = 0`) and the Poole–Frenkel form (`IonFlux::PooleFrenkel`, `p = 1`),
  with Chen's zero-field energy and Fig. 3 slope and Suzumura's fitted
  permittivities as cited constants. `kinetics::impact_damage::ImpactDamage`
  is the impact-damage law of Lloyd et al. (Microelectron. Reliab. 46,
  1643 (2006), Eqs. (1) and (2)), read: `R = A E exp(γ √E − a/E)`, with
  no temperature dependence. Both are `DriveKind::Field`, take `λ_ref`
  and their constants from the caller (`assumed` until M11), and ship the
  papers' field ranges as opt-in validity. Tests reproduce the papers'
  field dependence: Chen's Fig. 3 activation energies within 0.03 eV and
  the `1/T` voltage acceleration of Fig. 4 within 7 %, Suzumura's Fig. 7(b)
  and Fig. 11 lifetimes within 0.2 and 0.3 decade, and the Impact Model
  curve of Lloyd's Fig. 3 within 0.05 decade, where it and the √E law lie
  within 0.7 decade of each other from 2 to 5 MV/cm and 16 decades apart
  at 0.5 MV/cm. Chen et al. give three values of `g` that differ by up to
  a factor 1.9, so the absolute acceleration is left to a calibration.
  Neither law is in the comparison report yet. `docs/design/m2-kinetics.md`
  sections 2.5 and 2.6.
- Streaming quantiles of `t_BD` for a run too large to keep every sample
  (#697, M10). `integrator::run_quantiles` (new submodule
  `integrator/streaming.rs`) integrates the samples of a `Problem` exactly
  as `integrator::run` does (same variates, same path, same `t_BD` bits) and
  folds each `t_BD` into the `stats::streaming_quantile` sketch of #551 as
  it comes out of the integrator, so the run keeps `O(k log₂(n / k))`
  values instead of a `SampleResult` per sample. `QuantileRun` returns the
  sketch with the sample count, the broken-down count, `time_calibrated`
  and the first out-of-range report of each quantity in sample order. The
  quantiles are of the broken-down samples: a censored sample is counted
  and not pushed. The run is cut into a fixed 64 contiguous shards, never
  the thread count, and is bit-identical on 1, 2 and 8 threads; a sketch
  refusal is the new `IntegratorError::Quantile`. In the CLI, `[integrator]`
  gains two optional keys, additive under `schema_version = 1`:
  `table = "quantiles"` writes no `samples.csv` and adds `t_bd_quantiles`
  to the `integrator` block of `summary.json` (`capacity`, the realised
  `rank_error_bound` and `quantile_rank_error_bound`, and `{ p, t_bd }` at
  0.001, 0.01, 0.1, 0.5, 0.9, 0.99 and 0.999), and `quantile_capacity`
  (an even integer of at least 2, default 1024) sizes the sketch. Refused,
  each naming both keys: `table = "quantiles"` with `stress.mode =
  "schedule"` or `"closed_loop"`, and `quantile_capacity` without
  `table = "quantiles"`. An input without the keys reports what it did.
  `docs/design/m6-cli.md`; tests `crates/frenkel/tests/streaming_integrator.rs`
  and `crates/frenkel-cli/tests/quantile_table.rs`.
- Continued stress of a broken spot across stress segments (#345, M5/M7):
  `compliance::CoupledState` is the state of the one coupled transient of
  #371/#596 at one sample (path conductance `G_BD`, capacitor voltage,
  inductor current, and the energy account cumulative over every segment),
  and `continue_discharge_with` / `continue_discharge_spot_with` start a
  later stress segment from it through the same RK4 step: no second
  integrator, growth law or circuit. `CoupledDischarge` gains `start` and
  `end` states, its energies are the segment's, and `initial_energy` is the
  stored energy at the start (`C v^2 / 2 + L i^2 / 2`); for a fresh run all
  of this is the former output bit for bit. An unchanged state continued
  across a boundary is the uninterrupted trajectory to rounding (only
  `ln G_BD` makes the `exp`/`ln` round trip); a fixed path reproduces the
  series RC/RLC closed forms across the boundary; the energy account
  balances per segment (`|residual| / (stored + supplied)` 1.8e-14, 1.9e-14
  and 1.3e-10 over three segments with a recharge and a later pulse) and
  over the whole history; zero drive gives exactly zero electrical energy
  and no growth; a continued trajectory converges at fourth order and
  replays bit-identically on 1, 2 and 8 threads. Refused as errors, never
  silent: an ideal path (`G_BD` not finite or positive; an almost ideal path
  shorting an ideal source overflows the loop current and the Joule power
  is refused), and an inductor current carried into a source with `L = 0`
  (new `CoupledError::Continuation(ContinuationError::CurrentWithoutInductance)`),
  whose `L i^2 / 2` would have been dropped. `delivered_fraction` is zero
  instead of `0 / 0` when there is no stored energy. The spatial heat field
  stays a separate observable: a held power reduces to `HeatField::steady`
  and the retained heat leaves through the sinks to the discrete
  backward-Euler balance. `docs/design/m7-continued-stress.md` (new) states
  the supported coupling, the owner of each calculation, the named
  approximations and the unsupported joins (DBM steps have no time, the M4
  columns and QPC branch are not in the transient, `closed_loop` does not
  resume, no heat feeds back into growth). Tests
  `crates/frenkel/tests/compliance_continuation.rs`.
- Post-breakdown spot with a surviving barrier (#590, M4; Stages 1-2 of 4): `conduction::post_breakdown` adds an ohmic path in series with a caller-supplied measured barrier I-V table (`PathBarrierSpot`, `BarrierTable`), giving `I(+V) != I(-V)`. The series solve is closed form on the bracketing table segment; a voltage that needs a barrier voltage outside the table bounds is an error, not an extrapolation. The report gives both polarity currents, the path/barrier division, the power in each element, a validity flag per law, and the table's provenance and uncertainty. No predictive barrier-evolution law is implemented, because none is justified by a source read here. `docs/design/m4-post-breakdown-barrier.md`; tests `crates/frenkel/tests/conduction_post_breakdown_barrier.rs`. The `compliance.rs` transient and the measured-data reproduction are Stages 3-4.
- Window provenance in the stack report (#584, M6): `summary.json`'s
  `stack_mc.conduction.mechanism_windows.mechanism_<j>` now carries
  `provenance`, `given` when a `window_kt` on the mechanism pinned the
  energy window and `adaptive` when the window extended until it converged,
  so a pinned run and an adaptive one that stop at the same `window_kt_used`
  are distinguishable from the summary alone. An inline `uncertainty` on
  `window_kt` is refused at validation naming the key (a cut-off is a
  numerical choice with no uncertainty to propagate; before, it was accepted
  and silently dropped). `docs/design/m6-cli.md`; tests
  `crates/frenkel-cli/tests/conduction_window.rs`.

### Changed

- `frenkel-wasm`: the public Rust struct `DielectricDescriptor` no longer has
  `id` and `index` (use `DielectricId::id()` and `DielectricId::index()`), and
  `StackEval` no longer has `solution` (#855). The browser JSON is unchanged.

- `docs/design/shared-blocks.md` gains section 13, frenkel's answer to four
  questions on the proposed structure file (#817), completing section 8.
  One stack-level `lattice_constant` and one `lateral_extent`, with every
  finite thickness and the extent a whole number of cells under the binary64
  nearest-integer check at relative tolerance 1e-6, is agreed without the
  per-layer override; frenkel's reader takes the cell counts the rule yields
  and builds from them, so its coordinate-unit and SI arithmetics never
  meet. A square cross-section is agreed: one number is enough. An open
  bottom layer is agreed as proposed, with no depth in the file; frenkel
  does not truncate, and every layer it reads as a dielectric carries a
  finite thickness. The permittivity pick rule is the reader's to state:
  frenkel takes the record's one `relative_permittivity_static`, refuses a
  record with none or several until the file gives an inline `eps_r`, takes
  the real part with zero loss and refuses a nonzero imaginary part.
  Documentation only.
- The Tier A pin of `geode-fem` (`geode-core`) moves from tag `v0.9.0`
  (`48fc4fea`) to `edfc87d9`, a commit of upstream `main` that carries the
  reusable electrostatic factorization (geode-fem#1364) and the Burn-free
  build (geode-fem#1365), and the crate is taken with
  `default-features = false` (#816). `Cargo.lock` goes from 823 to 204
  packages: the Burn and Bunsen stack, `colored` (the one MPL-2.0 crate)
  and `bincode` leave the graph. `deny.toml` drops the `colored`, `foldhash`
  and `tiny-keccak` licence exceptions and the `bincode` and `paste`
  advisory ignores, and states `unmaintained = "workspace"` (cargo-deny
  0.22's default): the one unmaintained advisory left, for `paste` through
  `faier`, would fail only if a workspace member depended on
  it directly. No result changes: the field maps are bit-identical to the old pin's, and no reference number,
  tolerance or source changes. `geode-core`'s steady heat solve
  (`assembly::thermal::solve_thermal`) is now compiled but not used; the
  lattice heat solve stays (`docs/design/m5-thermal.md`, section 3).
- The WASM filament series solve takes the shared root finder (#810). The
  post-breakdown spot voltage of the game and the Weibull lab, the `V_c` of
  `V_c + 650 ohm I_QPC(V_c) = V_abs`, was found by a private loop of 28
  halvings on `[0, V_abs]` in `crates/frenkel-wasm/src/dielectrics.rs`; it is
  now `frenkel::numerics::bisect` on the same residual and bracket, the one
  root finder M4's design assigns the series-resistance solve, as #463 did
  for the thermal and recovery modules. The absolute tolerance is
  `1.5 V_abs 2^-29`, between the half-widths after 27 and 28 halvings, so
  the solver stops after the same 28 halvings unless it finds an exact root
  sooner. The 13,395-point voltage and mode-count grid matches the previous
  loop bit for bit. An exact root can shift the returned voltage by up to the
  old half-width `V_abs 2^-29` plus floating-point roundoff. Near a melting
  threshold, this can change the reported temperature and melting flag. For
  example, the SiO2 case at 2.125 V documented in #812 moves from
  1899.9999968788647 K to 1900.0000031575655 K and reports melting.
  The solve preserves the previous fallbacks for current-evaluation errors
  and extreme voltages.
- `docs/design/shared-blocks.md` gains section 12, frenkel's disposition on
  two interchange follow-ups (#787). An SI value with a normative string
  quotation of the printed form is agreed with condition and replaces
  section 7's answer on units. Printed values require a literal quotation.
  Unlabelled figure readings retain their location and reading uncertainty.
  Derived offsets cite their inputs and carry no quotation. The validator
  parses the decimal and its unit factor to binary64 before multiplication.
  For damage export v2, `lindhard`'s per-voxel `mass_kg` meets
  section 10 for the dose conversion. The note specifies the checks on mass,
  energy and dose, and distinguishes empty, zero and unlisted masses. The
  unknown-columns condition stays open because v2 versions every column
  change. Documentation only.
- The coaxial per-cell maps are built on first use (#779, M8). `Stack` keeps
  `cell_drives` and `cell_weights` in one private, thread-safe cache that the
  first reader fills from the radial solution and the nominal drives of the
  moment, and that `Stack::with_geometry`, `Stack::with_injection` and
  `Stack::with_conduction` drop without rebuilding. A `[stack_mc.conduction]`
  run in the coaxial geometry no longer fills a set of maps at the applied
  bias only to discard them unread when the conduction solution replaces the
  radial solution: the maps are built once, at the first read, from the
  conduction solve. `Stack::one_lattice` reads the sub-slab drives and
  weights from the same sub-slab calculation directly and builds no maps.
  The geometry and conduction checks stay in the builders, the public
  borrowed slices and their cell order are unchanged, and a planar stack's
  maps stay empty. The sub-slab arithmetic is unchanged, so every drive,
  weight, seeded sample and CLI report is identical bit for bit; operator
  ruling of 2026-12-16 on #779 (option `defer-maps`).
- `docs/design/shared-blocks.md` gains section 11, frenkel's answer to three
  revised interchange proposals, on model and pair records, on the effective
  mass and on signed band offsets (#781). Each proposal gets a disposition and
  its reason. The three SiN electron-mass entries are classified from the
  source: the two amorphous endpoints are a tunnelling mass and the calculated
  light-electron value is a band-curvature tensor component, so neither the
  density-of-states nor the conductivity quantity is assigned. The signed
  offset mapping is confirmed for (sapphire, Si), (+2.8, −4.9) eV, with
  frenkel's `ValenceOffset` changing sign at the conversion, and all
  seventeen offset entries are checked against their cited tables and figures.
  Documentation only.
- Rate-law validity warnings (#767): one shared `OutOfRange::keep_first`
  replaces the compare-and-push loop that five collectors repeated: the
  per-sample integrator report, the streaming quantile run, the CLI sample
  table, the stack Monte Carlo summary and the stack conduction summary.
  Each still keeps the first warning of every quantity, with its value and
  bounds, and appends a new quantity in the order found; every report
  field, its order and its formatting are unchanged, and no numeric result
  can change.
- Public release under MIT: `LICENSE`, the workspace `license` field in
  `Cargo.toml` (inherited by all three crates), and
  `crates/frenkel-py/pyproject.toml` are now `MIT`. `README.md`, `CLAUDE.md`
  and `CONTRIBUTING.md` record that the repository is public under MIT with
  the clean-room rules unchanged; and `deny.toml` drops `[licenses.private]`.
  No code or numeric result changed.
- Licence (#611): `LICENSE` is now the canonical Two AM Logic proprietary text,
  and the `license` fields of the workspace (`Cargo.toml`, inherited
  by all three crates) and of `crates/frenkel-py/pyproject.toml` say
  `LicenseRef-Proprietary`. The README, `CLAUDE.md` and `CONTRIBUTING.md` say
  the repository is proprietary today and intended to be relicensed under MIT
  at public release; the clean-room tiers are unchanged, because the code must
  stay relicensable. `deny.toml` gains `[licenses.private] ignore = true` so
  `cargo deny check licenses` skips the workspace crates, which the allow list
  (meant for third-party code) would otherwise reject. Operator ruling of
  2026-11-29 on #611 (option a). No code or result changed.

### Removed

- The `seed_hex` input of the WASM Weibull lab request (#866), which carried
  the same seed as `seed` and overrode it. A caller that sends only `seed_hex`
  now gets the default seed, not an error; send the numeric `seed` instead.
  The `seed_hex` response field is unchanged.
- Four uncalled `pub` accessors (#566): `percolation::WeightedOrder::remaining_weight`, `RecoveryStress::with_off_field`, `Cycle::hazard_per_period` and `HeatField::with_settings`, each with no caller, test or doc reference anywhere in the tree (operator ruling 2026-11-23). `with_off_field` re-assigned `e_off` without the finiteness check `RecoveryStress::new` enforces, so removing it closes a path to a non-finite off-field in an otherwise validated value; `HeatField` solver settings stay write-once at `Settings::default()` (the field and its reads are unchanged). `Propagation::sampling_sd` and `FrequencyTerm::eps_r_f0` stay, completing symmetric accessor sets whose siblings are in use; the wider class of uncalled accessors is explicitly deferred. No numeric result can change: nothing called the removed functions.
- The `OxideGameSession.from_seed_hex` export of the WASM front end (#839), a
  second seed parser that the site never called; its one caller, a Node parity
  test, now uses the constructor as the site does.
- The uncalled `preview_waveform` export of the WASM front end (#820). It
  sampled `game::waveform_voltage` into a `Float64Array` without allocating a
  session, and nothing called it: its definition in
  `crates/frenkel-wasm/src/lib.rs` was the only occurrence of the name in the
  tree (the site JavaScript, the Node parity tests, `scripts/`, `docs/` and
  `book/` included), and the one commit that touches it, `c1d108c`, added it
  with the crate. `game::waveform_voltage` stays (`game.rs` calls it
  directly). The generated bindings lose this one function and nothing else;
  the `wasm-opt -Oz` binary shrinks from 241,622 to 240,620 bytes. It is not
  one of the deferred accessors of #566. No numeric result can change.
- The write-only dielectric catalog of the WASM front end (#832).
  `dielectric_catalog()` returned a JSON array of the four
  `DielectricDescriptor`s, and `site/web/app.js` parsed it at startup into a
  `state.catalog` field that nothing read: the page takes its stage text from
  the game snapshot (`formula`, `kappa_display`) and from strings
  written into `index.html` and `app.js`, and the only other consumer was the
  Node parity test asserting properties of the catalog itself. The export,
  `dielectrics::catalog_json`, the import and the state field, the three
  descriptor fields that only the catalog serialized (`kappa_bulk`,
  `band_gap_ev`, `critical_field_mv_cm`) and the `Serialize` derive on
  `DielectricDescriptor` are removed with it. The other descriptor fields
  are left alone (`game.rs`, `lab.rs` and `dielectrics.rs` read them), and
  `stack_layers` still carries the permittivities and critical fields the
  solvers use. The parity test keeps its `engine_version` assertion. The
  generated bindings lose this one function and nothing else (the before and
  after `wasm-bindgen` output differ by the `dielectric_catalog` block
  alone); the `wasm-opt -Oz` binary shrinks from 240,620 to 239,038 bytes
  (binaryen `version_123`, the version CI installs; measured against
  `2577e29`, before #833 below). No numeric result can
  change: nothing read the removed values.
- Six fields of the WASM game snapshot, one of its Weibull lab points and two
  of its dielectric descriptors (#833), none of them read by the site or by
  the Node tests: `GameSnapshot::{level_label, subtitle,
  slab_trap_rate_per_s, stage_bonus, streak_s, points_per_s}`,
  `WeibullPointView::ln_t` and `DielectricDescriptor::{label, subtitle}`
  with their four strings each. The site builds its stage text from
  `level_index` and `formula` and plots the lab points from `t_bd_s` and
  `weibit`. `build_snapshot` loses its slab trap-rate loop and its second
  copy of the scoring formula (`points_per_s`), which could drift from the
  `pts_per_s` of the scoring step; that step with its `stage_bonus` and
  `streak_bonus`, the session's internal `streak_s`, the descriptor's
  `score_bonus` and `WeibullLabResponse::provenance_note` (a disclosure
  statement) stay. Every retained key is unchanged: 681 snapshots and 10
  lab runs on fixed seeds, taken from `2577e29` and from this change, are
  byte-identical once the removed key-value pairs are cut from the former.
  The `wasm-opt -Oz` binary shrinks from 239,835 to 238,805 bytes (binaryen
  133).

### Fixed

- The Wu et al. 2002 Fig. 4 extractor (`scripts/sio2-wu2002-fig4-extract.py`)
  no longer lets its calibration JSON overwrite the measured CSV (#807). The
  JSON path came from `out_csv.replace(".csv", ".calib.json")`, which is the
  CSV path itself for `fig4.CSV` or for a name without a `.csv` suffix. The
  path derivation and both writers now live in
  `scripts/sio2_wu2002_fig4_outputs.py`: a `.csv` suffix of the file name, in
  any letter case, is replaced by `.calib.json`, any other name keeps it
  whole (`fig4` → `fig4.calib.json`, `fig4.dat` → `fig4.dat.calib.json`), and
  `fig4.csv` still gives `fig4.calib.json`. A regression
  (`scripts/tests/test_sio2_wu2002_fig4_outputs.py`, standard library only,
  run by the new `python-scripts` CI job) writes a synthetic row and
  calibration under each of these names and reads both files back.
- Browser game start-screen input and Pages bundle guardrails (`site/`,
  `scripts/check-site-links.py`, `scripts/deploy-site.sh`): `#start-overlay`
  now passes pointer and wheel gestures through to `#game-canvas` (while
  keeping `#btn-start-game` clickable and focusable), queues an early click
  made while `.wasm` is still fetching so the run starts on initialization,
  and allows clicking the armed `READY // PINCH` status lamp to start.
  `scripts/check-site-links.py` (now also run by `scripts/deploy-site.sh`
  `publish()` before `wrangler pages deploy`) verifies that `pkg/frenkel_wasm.js`
  and a valid `< 250 KB` `\0asm` binary at `pkg/frenkel_wasm_bg.wasm` are
  present with no leftover `pkg/.gitignore`.
- The validation report gave ten checks the standing `cited` where their
  `docs/data-provenance.md` row says `assumed:` (#715): the six M8 checks on
  the `stack` test inputs row (`m8.stack_survival_product_rule`,
  `m8.stack_weibull_curvature`, `m8.stack_weibull_slope`,
  `m8.interlayer_monotone`, `m8.interlayer_fraction_rises`,
  `m8.stack_thread_determinism`) and the four M10 checks on the integrator
  validation and one-layer exponential rows (`m10.binned_first_event_mean_time`,
  `m10.binned_first_event_cells`, `m10.binned_vs_per_cell_ks`,
  `m10.one_layer_exponential`), in the Markdown and the JSON report alike.
  Each of the three rows holds escaped pipes in its `Name` cell (`\|z\|`),
  and the report split a row at every `|`, so every column after the first
  moved: it took the `Unit` cell (the two M10 rows) or a tail of the `Name`
  cell (the `stack` row) as the source. The splitter the provenance tests
  already shared (a pipe inside backticks or escaped as `\|` does not split)
  is now the library function `markdown_table::table_cells`, the one
  definition the report and both tests use. No observed value, verdict or
  provenance row changed: 38 checks, all PASS, now 28 `assumed` and 10
  `cited` (before 18 and 20).
- The sample table now returns `TooManySamples` when the last sample index
  overflows `u64`, matching the quantile table in debug and release builds
  (#704).
- Hole source near zero bias (#520, M4): with a semiconductor electrode and a non-zero flat-band voltage, `StackIv::hole_current_density` and `Injection::hole_flux` now take the source of the holes from the sign of `V`, and the supply separation from the contacts, instead of from the sign of the profile's drive parameter `V - psi_s` (new `DirectTunnelling::current_density_from_side`). The two signs differ for `0 < |V| < |V_fb|`, where the hole current was a silent `0.0`: for a 4 nm film with a gate 0.1 eV above the silicon's work function (`V_fb = +0.1 V`, silicon at `z = L`) it is 1.8106052523176476e-12 A/m^2 at `V = -0.01 V`, and 1.1519864750984463e-11 A/m^2 at the voltage where the drive parameter is exactly zero (`V = -0.06463430140846008 V`), checked to 1e-6 and 1e-4 relative against the library's own common-reference ideal-reservoir construction (after Gehring 2003 sections 3.3.1 and 3.4.1 [abstract]). `Injection::hole_layer_energy` now measures the hole energy on the profile's own scale as the signed separation of the electrodes' Fermi levels clipped at zero (`max(q(psi_s - V), 0)` for a metal receiver at the origin), so it is continuous through that voltage, where the previous head applied the contact shifts on one side of it only and jumped the reference by `q psi_s`. It is a profile-reference proxy, not a validated mean arrival energy. `docs/design/m4-conduction.md` sections 15 and 16; `docs/validation/polarity-stack-data.md`.
- Semiconductor hole-supply documentation (#517, M4): the `conduction::semiconductor` module documentation said a semiconductor that is the **hole destination** keeps the metal Fermi sea; since #513 it receives the floor `E_F - E_v + q(psi_s - V_gate)`, and the paragraph was corrected to say so and to record that the source floor is the bulk `E_F - E_v`, which is not the right energy reference away from flat band (that reference is what #516 then fixed, reworking this paragraph again). The +6 V row of the #474 table in `docs/validation/polarity-stack-data.md` said the receiving valence edge lies below the 5 eV supply window; it lies inside it (-4.757287898228399 eV p-type and -4.757241978474709 eV n-type, against a window bottom of -5 eV), and the row now gives that as the reason its values are unchanged at displayed precision. Documentation only; no result changed.
- Semiconductor electrode (#516, M4): the supply function now takes the applied `q V` as the separation of the two contact chemical potentials and moves the semiconductor's chemical potential, with its surface band edge, by the band bending `q psi_s`, on one energy reference with the profile (new `conduction::SupplyContacts`, `DirectTunnelling::current_density_with_contacts`). Before, both were taken from the profile's dielectric voltage `V - psi_s`, so the surface carrier population did not respond to the band bending (hole source in modest accumulation: 2.3 to 6.0 times too small). Metal-metal results, and a metal source with no semiconductor, are bit-identical; the two flat-band hole fixtures of #510 and #513 are unchanged. The ±6 V rows of `docs/validation/polarity-stack-data.md` are recomputed and still unvalidated away from flat band.

### Added

- `.github/workflows/release.yml` and `docs/release.md` (#318, M6): a `v*` tag runs
  CI, builds `frenkel-cli` binaries and abi3 `frenkel-py` wheels for macOS
  arm64 and Linux x86_64, and creates a draft GitHub Release with checksums.
  A manual run builds the artifacts without a release. `ci.yml` gains
  `workflow_call`. No registry publishing.
- `frenkel.validate(format="markdown", threads=None)` (#552, M6): the validation report in the Python binding, at the same `Budget::Ci` as `frenkel-cli validate`, returning `{"text": str, "failed": int}`. The report text is byte-identical to the command line's for the same build, on 1, 2 and 8 threads (`crates/frenkel-py/tests/binding.rs`), so M6's "get the validation report" no longer needs the binary. **A failing check is not a `RuntimeError`**: the command line can exit non-zero because `write_validation` has already put the report on disk, while this function takes no `out_dir`, so the verdict is carried back in `failed` rather than raised — `failed > 0` is a failing run. `format` is spelled in full (`"markdown"`, `"json"`) where the command line takes `md`, and the error names the binding's own values. New `frenkel_cli::validate::validate_threads`, the pool logic formerly in `main.rs`, as `run_text_threads` was for #281; new `frenkel_py::core::validate` and `format_from_str`.
- Sharded radial ensembles and the M7 dimension verdict (#196, M7): `dbm_validation::RADIAL_RESOLVE` (`RADIAL_FULL`'s grid, rim radius 100 and 50–1000-cell window taken from that constant, seed 196001, 1300 runs), `run_shard` / `render_shard` / `parse_shard` / `ShardRecords` / `merge_shards` / `reduce_radial_with_size`, `discriminate` / `DiscriminationTest` / `Discrimination` / `SizeAnalysis::discrimination`, `D_EFFECTIVE_LATTICE`, `render_resolve`, and `shard` / `merge` modes on `examples/m7_dbm_statistics.rs` plus `scripts/m7-dimension-shard.sh`. An ensemble too long for one machine is split by **sample range** rather than approximated: sample `s` is a pure function of `(seed, s)`, so shards concatenated in sample order reduce bit-identically to one contiguous run — checked by comparing a contiguous CI-sized ensemble with three **unequal** shards, both in the grown cells and in the rendered block, and checked bit-identical on 1, 2 and 8 threads. Only `u32` cell indices cross a shard boundary, so no float makes a round trip. A shard set that is not an exact cover of `0 .. runs` is refused naming the first uncovered or doubly-covered sample, an empty or out-of-range range is refused before any growth runs, and a run whose path reached the rim is refused naming its sample instead of being dropped. **Result**: the 1300-run ensemble, run as eight shards on a Spot batch fleet, gives `D_inf = 1.740 ± 0.008`, which is 0.028 from the 2-D DLA value 1.712 ± 0.002 against a criterion bound of 0.017 — so **1.712 is excluded** — and 0.012 from the lattice model's 64-run full-window effective 1.752 ± 0.010 against a bound of 0.026, so 1.752 is supported. The dimension criterion of #188 **fails at a resolved error**, which is a result and not a missing measurement; M7 stays open on it rather than on a missing run. The `x`-free fit is still degenerate at 1300 runs and the equal-size excess over off-lattice DLA survives the twentyfold ensemble, unexplained. `docs/reports/m7-dbm-statistics.md` section 3.3 carries the generated block, the per-shard instance type, wall time and runs, and the campaign's estimated Spot cost (about $4.80 of a $10 budget; $10.72 at on-demand list prices, which is why it was Spot). The 1300 runs' raw records are not committed: the block's check is an `#[ignore]`d test, as `radial-full`'s is. `D_EFFECTIVE_LATTICE` is frenkel's own measurement and is **not** reference data; it is deliberately not re-fitted from the ensemble it is tested against.
- `frenkel::stats::streaming_quantile` (#551, M10 clause (d)): quantiles of a run too large to keep every sample, in bounded memory. `StreamingQuantile` is the deterministic compactor hierarchy of Karnin, Lang and Liberty 2016 (**[read]**, section 1.2; the scheme it attributes to Manku, Rajagopalan and Lindsay), with `push`/`extend`, `merge`, `rank_estimate`, and `quantile(p)` on the **same** Hyndman and Fan type-7 convention as `compliance::quantile`, so the sketch and an exact sort are the same functional of two multisets of the same total weight. `from_shards` streams a caller-fixed number of sub-streams in parallel and merges them in shard index order; the shard count must not move with the thread count. The paper's own randomized hierarchy (Theorem 1) is better in space but its `εn` holds only with probability 1 − δ, which clause (d) cannot assert, so the deterministic `n (⌊log₂(n/k)⌋ + 1) / k` is what is built, re-derived in the module documentation and returned by `stated_rank_error_bound` (`capacity_for` inverts it). **The guarantee is on rank, not value**: at `k` = 1024 on 1e6 Weibull draws the sketch retains 3136 `f64`s in 11 levels, its realised bound is 8976 ranks (0.90 % of `n`) and the largest rank error against an exact sort at eleven probability levels is 953 (rank query) and 1014 (quantile query), while the value difference runs from 0.2 % at the median to 44 % at `p` = 1, so the tests assert the rank and only report the value. Bit-identical on 1, 2 and 8 threads. A sketch cannot feed `weibull::fit`, `stats::mixture` or `stats::model_selection`, which need every sample with its censoring flag.
- `docs/usage.md` (#554, M6): the user guide — building from source with the pinned toolchain (1.99.0) against the MSRV (1.96) and the two git-pinned dependencies, `frenkel-cli run`, `sweep` and `validate` with one runnable command each and the files each writes, a table of every input under `examples/` with the milestone it demonstrates and the `summary.json` sections it produces, the `frenkel.run` / `frenkel.sweep` Python bindings (including that `frenkel.sweep` resolves `base` against the process directory where `frenkel-cli sweep` resolves it against the sweep file), and a troubleshooting section. Linked from `README.md`. Every command in it was run at the PR's head. New `examples/sweep.toml`, the guide's `sweep` input (an axis over `stress.voltage` of `integrator.toml`), and `crates/frenkel-cli/tests/usage_guide.rs`, which fails when a file in `examples/` has no row in the guide's table and when the guide names an example that does not exist.

- CI: an `assumed-one-spelling` job (#541) that fails when a tracked `crates/**/*.rs` file outside `crates/frenkel/src/parameter.rs` builds an assumed parameter the long way — `Parameter::new(_, _, Source::Assumed, None)`, or an unwrapped `Parameter::try_new` of the same shape — instead of calling `Parameter::assumed`. A balanced-paren parse, so the multi-line, trailing-comma and path-qualified forms a regex misses are caught, and rustdoc examples are scanned too. `Parameter::try_new(.., Source::Assumed, None)` propagated with `?` or asserted on stays allowed: `Parameter::assumed` panics and there is no `try_assumed`. The long form regrew from 168 to 222 sites between `582cf2c` and `84bce8f` while the short constructor already existed, which is what the check exists to stop.
- CI: a `data-provenance-paths` job (#643) that fails when a repository-relative `crates/...` path cited in `docs/data-provenance.md` is not in the tree, so a module-directory split that moves a file has to repoint the rows that cite it. The nine citations of `crates/frenkel/src/integrator.rs` left behind by the #568 split are repointed (`integrator/mod.rs` for the constants, `integrator/per_cell.rs` for the per-cell tests, `integrator/` for the unit tests and doc examples), and the `EnergyLoss` row cites `conduction/stack/injection.rs`, where #636 moved the definition, with the public path `frenkel::conduction::stack::EnergyLoss` unchanged. The check tests existence only: a citation of a file that still exists but no longer holds the item passes, and paths not under `crates/` are not checked.

- `Conduction::current_density_checked_floored` and `Conduction::current_density_floored` (#512, M4): a semiconductor electrode that is the **electron source** now limits its supply integral to energies at or above its conduction edge, `E_c - E_F` from `SemiconductorElectrode::conduction_band_above_fermi` (about 0.14 eV for the 1e23 1/m^3 n-type test silicon), which `StackIv` passes down — the mirror of the hole floor of #510. The trait methods default to ignoring the floor, so only `DirectTunnelling` takes it and the Fowler-Nordheim, Poole-Frenkel, trap-assisted and QPC channels are unchanged; a metal source, and a semiconductor that is the electron destination, keep the unrestricted Fermi sea. Checked against an analytic-WKB plus Simpson integral computed in the test, not the output of another code. The convention follows Gehring (2003) section 3.2 and Schleich (2022) section 4.5.1, both [abstract]; the integration limit is also [re-derived] from the electrode's band structure. Not modelled: the minority-carrier transport limit in inversion, surface quantisation.
- `conduction::EnergyLoss` and `StackIv::with_energy_loss` (#476, M4): optional energy loss of the injected carriers in the conduction band — one loss length `ℓ` per layer and a relaxed energy `E_∞`, giving `E = E_∞' + (E_b − E_∞') exp(−Σ d/ℓ)` with `E_∞' = min(E_∞, E_b)`, so loss never raises the energy. That is `dE/ds = −(E − E_∞)/ℓ` integrated from the cathode to the far-side interface of the layer in question, derived in the doc comment and `assumed`: no source gives a form for it, and the loss length awaits calibration (the tests exercise the thin and thick limits only). `Injection` now reports `ballistic_energy` beside `layer_energy`, and with no `EnergyLoss` set the two are bit-identical, so the default result is unchanged. The motivation is Suñé and Wu (2004) p. 087601-2, where `E_max = qV_G` holds only for `T_ox` below about 3 nm.
- `docs/reports/m2-hydrogen-release-high-energy.md` and `crates/frenkel/examples/m2_hydrogen_release_tbd.rs` (#475, M2): the second-source search for the high-energy hydrogen-release yield, recorded as a negative result. D. J. DiMaria and J. H. Stathis, J. Appl. Phys. 89, 5015 (2001) is paywalled and its abstract states no defect yield against electron energy, so it stays [abstract], no provenance row is added for it, and `HIGH_ENERGY_TABLE` stays single-sourced on Suñé and Wu (2004) Fig. 2 with its ±0.1 eV and ±0.5 decade reading error as the only uncertainty. The report tabulates the extended law's local breakdown-time exponent `n = d ln λ / d ln V` from 2 to 7 V at the anchored `J ∝ V^6` of `frenkel::comparison`: 44.0 up to 3.0 V — equal to Wu et al. (2002) by construction, so a check of the bookkeeping and not an independent agreement — then falling through 22.1 at 5.0 V to 8.8 at 6.0 V, against the `n` constant in `V` that Wu et al. (2002) Fig. 6 [read] report over 1.9 to 6.0 V. The disagreement is a factor of about 2 at 5 V and 5 at 6 V, and the report cannot separate it from the energy–voltage identification, the assumed current exponent, or the by-eye table. No read source gives a temperature form for ζ, so the single-temperature limit (413.15 K) is kept and `hydrogen_release.rs` is unchanged.
- Valence-band carrier supply at a semiconductor electrode (#474, M4): `StackIv::with_holes` and `StackIv::with_semiconductor` now compose, and the `ConductionError::HolesWithSemiconductor` refusal is no longer returned. The hole view takes the semiconductor stack's electrode offsets with the sign reversed, because a work-function shift raises the electron barrier and lowers the hole barrier by the same amount (Sze and Ng, 3rd ed., ch. 4 [textbook]), and the hole energy delivered when the semiconductor receives the holes is referred to `E_F − E_v = E_g − (E_c − E_F)`, from the new `SemiconductorElectrode::fermi_above_valence_band`, as `E_c − E_F` is for electrons. Electron results are bit-identical with the hole channel on, so the Casperson slope comparison is unchanged and stays negative. Measured in `docs/validation/polarity-stack-data.md`: for a 4 nm film between a 4.1 eV gate and doped silicon the hole flux is strongly polarity selective, a factor of about 270 between +6 V and −6 V, where the same-metal stack of #470 gave equal fluxes — positive in kind for Verma's one-polarity growth, never compared in size, on assumed inputs with nothing tuned. The first reading of that test, a factor of 50 to 180 in a direction set by the doping type, did not survive the energy-reference correction of #516: p-type and n-type silicon now agree to better than 1 % and share one direction. The sign convention of the hole-side shift is `unverified` against a published hole-barrier table for a metal-oxide-silicon stack. Design note: `docs/design/m4-conduction.md` section 17.
- `kinetics::hydrogen_release` extended to 6.5 eV (#473, M2): above the join `V_JOIN` = 3.5 eV the yield follows `HIGH_ENERGY_TABLE`, seven points of `log10 ζ` relative to the join (0, 1.3, 2.6, 3.3, 4.0, 4.1, 4.2 decades at 3.5 to 6.5 eV in 0.5 eV steps) read by eye from a 400 dpi render of Suñé and Wu (2004) Fig. 2 [read] to about ±0.1 eV and ±0.5 decade, linear in `log ζ` between points and joined to the exponent-38 branch continuously in the yield, though not in its slope. The validity range of `HydrogenRelease` and `InjectionEnergy` widens from 1.9–3.5 V to 1.9–6.5 V; the new `GenerationRate::yield_branch` reports which branch a drive used (per layer for `InjectionEnergy`); the last table segment is continued above 6.5 eV and flagged; and `HydrogenRelease::low_energy_only` keeps the pure power law over the old range, which is the form the model comparison of `comparison.rs` uses. Points above about 5 eV come from the figure's 4.2 to 6.8 nm oxides, where `E_max = qV` is not guaranteed. `docs/design/m2-kinetics.md` section 2.4.
- `frenkel::conduction::semiconductor` (#472, M4): a doped semiconductor electrode — `SemiconductorElectrode`, `Doping`, `SurfaceState`, `SemiconductorError`, `flat_band_voltage` and `surface_state`, with `StackIv::with_semiconductor` / `stack::SemiconductorSide` and `StackIv::semiconductor_state` on the stack solve. The electrostatics are the charge-sheet (Brews) surface field with Boltzmann statistics and complete ionisation, from a 1-D Poisson solution (Sze and Ng, 3rd ed., ch. 4 [textbook]): the gate equation `V − V_fb = psi_s + eps_s E_s / C_ox` is solved for `psi_s` by `numerics::bisect_rel` bracketed by `[0, V − V_fb]`, with `V_fb = (Phi_M − Phi_S) / q` at a mid-gap intrinsic level. The profile is then built at the dielectric voltage `V_ox = V − V_fb − psi_s` with the electrode offsets set from the two work functions, so the stack solve itself is unchanged and a stack without the call is bit-identical. The semiconductor's Fermi level is the one that keeps the surface conduction-band edge at its flat-band distance from it, which is the electron supply from the conduction band, and the energy delivered when the semiconductor is the anode is referred to that edge (`q|V_ox|` less `E_c − E_F`, floored at 0). Checked against the depletion approximation computed in the test; the test's silicon values are round textbook-scale numbers, `assumed`, and a read source for silicon is needed before any comparison with data. Not modelled: carrier transport in the semiconductor, poly-gate depletion, quantum confinement, interface charge; the valence-band (hole) supply was left out here and added by #474. Design note: `docs/design/m4-conduction.md` section 15.
- `conduction::InterfaceSteps`, `PotentialProfile::with_interface_steps` and `StackIv::with_interface_steps` (#471, M4): a signed potential step `s_j` at each internal interface (eV in the constructor, J inside), one `Parameter` per interface with its own source, no default and no fit, for a band-lineup deviation — an interface dipole — that the bulk offsets do not describe. A positive step raises the barrier an electron meets going towards increasing `z`. The sum of the steps cannot be absorbed into the layer edges while the electrode barriers and the Fermi levels stay fixed, so it enters the built-in potential and shifts the built-in field in every layer; the derivation is in `docs/design/m4-conduction.md` section 14. Tested: steps `[s]` with shifts `(w_0, w_L)` are the same stack as no steps with layer 1 raised by `s` and the far shift lowered to `w_L − s`; reversing the layers, the step order, the step signs, the electrode shifts and `V` reproduces the run; absent or all-zero steps take the existing path bit for bit; and the cathode barrier and delivered energy of `injection.rs` see the step. The type exists for the provenance of the number, not for new physics, and no sourced value exists yet: no read measurement of a direction-dependent barrier in a layered dielectric was found (`docs/literature/interface-step-sourcing.md`). The band picture is [textbook] (Sze and Ng, 3rd ed., ch. 4).
- `StackIv::with_holes`, `StackIv::hole_current_density`, `ConductionLayer::with_valence_band` / `with_valence_band_ev` / `hole_offset` / `hole_mass`, and `Injection::hole_flux` / `hole_layer_energy` (#470, M4): hole tunnelling through the valence band, reported beside the electron current. A hole's energy is minus an electron's, so the hole problem under bias `V` is the electron problem of the layers' *hole view* (the hole barrier `φ_h` as the offset, the hole mass as the mass) under `−V`: the profile, the Tsu-Esaki supply function and the WKB quadrature are reused unchanged, not a second implementation of the integral. Direct tunnelling only; the hole channel is not added to `IvPoint::i_total`, and electron results are bit-identical with or without valence inputs. Tested: with valence inputs equal to the conduction ones the hole current at `−V` equals the electron current at `+V` to rounding; a stack's hole current at `+V` equals the reversed stack's at `−V`; and for one SiO2 film in the triangular regime `ln(J_h / J_e) = −(S_h − S_e)` to within 0.3, with `S` the WKB exponent at the Fermi level. `φ_h = E_g − ΔE` for electrodes of one metal, and the WKB exponent, are [textbook] (Sze and Ng, 3rd ed., ch. 4). Refused, as new `ConductionError` variants: a layer without valence inputs (`MissingValenceBand`), electrode offsets (`HolesWithElectrodeOffsets`) and interface steps (`HolesWithInterfaceSteps`), which shift conduction-band edges only, and — until #474 — a semiconductor electrode (`HolesWithSemiconductor`). Repeating the Verma comparison with it is negative: the same-metal stack injects holes equally under both polarities (8.0e12 /(m^2 s) at ±6 V, against an electron flux of 1.3e19 /(m^2 s)), so there is no one-polarity growth, and the earlier "not applicable (hole injection not modelled)" verdict in `docs/validation/polarity-stack-data.md` is superseded. Design note: `docs/design/m4-conduction.md` section 16.
- `Problem::with_cell_drives`, `stack::OneLattice`, `Stack::one_lattice` and `run_one_lattice` (#468, M8): a film or stack on **one** lattice, every cell driven by its own depth's field, flux and carrier energy, so a defect cluster must cross the whole film where `stack::run` takes the minimum over independent layers; the depth histogram of the spanning cluster is returned. A uniform drive map is bit-identical to no map. Measured in `examples/m8_graded_film.rs` and `docs/design/m8-stacks.md` section 11: the one-lattice median converges with the number of depth steps (0.015 decades from 6 to 12 steps; independent layers drift by 1.5 decades), follows the slower layer of a two-layer stack, and never breaks down when a layer has rate zero, which is what the conduction solve's floored carrier energy gives for a graded film at +2 V. The Nigam, Kerber and Peumans (IRPS 2009) reference is unverified.
- `frenkel::conduction::ImageForce` and `PotentialProfile::with_image_force` (#442, M4): optional image-force lowering of the tunnelling barrier (Simmons' two-electrode form, off by default, so existing results are unchanged), shared by direct and trap-assisted tunnelling, plus `barrier_heights` (barrier maximum seen from each electrode, with or without lowering). **`λ` carries `16π` (the exact image series); Simmons 1963 and Brewer et al. 2004 print `8π` (read), whose single-plane limit is twice the classical one.** Against Brewer's Fig. 3 (15 nm SiO2, read off the plot) the `8π` form reproduces the fall of the barrier with bias to 0.03 eV and `16π` falls short by about a third; the default is unchanged. WKB against a transfer matrix on three layers is measured: a factor 5.2 on a monotone stack and 3.4e3 at a double-barrier resonance (`docs/design/m4-conduction.md`). Note: `docs/literature/image-force-barrier.md`.
- `frenkel::radiation` (#399, M2/M4/M8): absorbed dose per layer (Gy) to a generated trap density, linear in dose, with an optional caller-supplied field table and an anneal fraction in [0, 1], feeding `initial_defects` (zero dose gives density exactly 0, bit-identical to no input on 1, 2 and 8 threads); `[radiation]` in the CLI input. **No SiO2 yield is built in**: no source could be read, so every yield is a caller input (`assumed`), a dose with no yield is a typed error, and there is no validation against a measured dose data set yet. Note: `docs/literature/radiation-sio2.md`.
- `frenkel::initial_defects` (#398, M1): a starting defect population (uniform density, per-layer depth profile or per-cell map, with a defect kind) for the integrator through `Problem::with_initial_defects`, and `[initial_defects]` in the CLI input. Seeded cells count toward the percolation path and never generate again; zero or empty input is bit-identical to today. New `percolation::Detector::seeded`. The analytic shift is in the module documentation and tested. Radiation dose is #399.
- `frenkel::stats::uncertainty` (#403, M11): first-order propagation of declared parameter uncertainty (and alternative sourced values) into a derived output, with a sampling / parameter / combined variance split, an input-status list (declared, exact, assumed-no-uncertainty) and a curvature check. Checked on the power-law time-scale ratio. Design: `docs/design/m11-parameter-uncertainty.md`.
- `stack::StackPopulation` (#390, M1/M8): the per-sample draws of `population` run through the layered weakest link (thickness scaling of every layer at constant voltage, per-layer area rounding, edge enhancement and roughness), with `failure_fractions` by mode over the stack. A one-layer population equals `Population::run` and zero variation equals `stack::run`, bit for bit. `population::failure_fractions_by` generalises `failure_fractions` to any sample type. Design: `docs/design/m8-stacks.md` section 9.
- `frenkel-cli sweep` (#364, M6): a base input plus named axes expanded to a grid of runs with content-addressed ids; `manifest.json` (engine version and commit, resolved inputs, seeds, output hashes, wall and CPU time), resume that skips only runs whose outputs verify, `--from-manifest` replay, and `results.csv`/`results.json`. Runs go through the same path as `run`, so their outputs are bit-identical alone or in a sweep. New `frenkel_cli::sweep`, `build.rs` and the `sha2` dependency.
- `stress::schedule` (#341, M9): `repeat` and `MAX_SEGMENTS`, a per-segment temperature (`Segment::with_temperature`), and `failure_by_segment` (failure fraction with a 95 % Wilson interval at the end of every segment, and the failing segment of each sample). CLI: optional `temperature`, `repeat` and group keys on `stress.segments` and `integrator.schedule` / a `segment` column in the output, additive under `schema_version = 1`. New `examples/schedule.toml` and `examples/schedule_reversed.toml`; design note `docs/design/m9-schedule.md`.
- `frenkel::population` (#363, M1/M8): per-sample variation of thickness, area, edge enhancement and within-sample roughness, and an extrinsic sub-population (effective thinning), drawn from streams keyed on derived seeds so the defect sequence is untouched; `Population::run` and `failure_fractions` (intrinsic, extrinsic, combined). Zero variation is `integrator::run` bit for bit. Mixture fits and per-mode area scaling are #367.
- `frenkel::dbm_landing` (#355, M7): three-conductor landing statistics for DBM growth (first contact on the third conductor, the counter electrode or both, landing columns, steps and terminal charge), sweeps over the offsets, `V3` and `eta`, the leading-order estimate of `docs/design/m7-growth.md` section 6, and `docs/reports/m7-three-conductor-landing.md`. New `dbm_stats::run_ensemble_with`. The floating case stays with #354.
- `frenkel::gap` (#373, M8): lateral-gap and vertical-gap geometries (spacing, length or overlap area) as independent tiles of the existing lattice, weakest-link length scaling, and a Gaussian spacing distribution for line-edge roughness (`assumed`); invalid geometry is refused with `GapError`. Bit-identical on any thread count. Design: `docs/design/m8-gaps.md`.
- `fieldmap::multi_electrode` (#354, M3): `MultiElectrodeMap::floating_reports` (per floating conductor: potential, capacitance-matrix row, peak field in each surrounding gap) and `ResistiveTie` with `tie_response` (a floating conductor tied to a fixed potential through `R`, with a capacitance to ground: potential against time for a piecewise-linear drive). Closed-form checks of `C` for parallel plates and coaxial cylinders; the staircase-cylinder limit (about 5% at inner radius 12 cells, first order) is in `docs/design/m3-fields.md`.
- `frenkel::percolation` (#334, M10): on lattices of `PREFETCH_MIN_CELLS` (4e6) cells or more, `run_sample` uses a sparse open-addressing node map with a 4-defect look-ahead prefetch (`DetectorPath::Prefetch`, through the new pinned `branches` dependency and `frenkel::mem`); results are bit-identical to `DetectorPath::Library`, which smaller lattices keep. New `detector_path`, `run_sample_on`.
- `crates/frenkel-py` (#281, M6): Python bindings, `frenkel.run(input,
  threads=None)`, over `frenkel-cli`'s input and run modules (pyo3, maturin).
  New `frenkel_cli::run::run_text_threads`, the pool logic formerly in `main.rs`.
- `frenkel::materials` (#283, M8 clause b): HfO2, Al2O3 and SiN sets that keep
  every value the read sources report (permittivity, band gap, band offsets to
  Si, electron mass, trap depth) with its table or page, so the spread between
  sources is data. Provenance rows in `docs/data-provenance.md`.
- `frenkel-cli validate` rows for M3 (edge localisation), M4 (quantum point
  contact conductance quantum and zero-bias conductance) and M5 (published
  trends, direction only and marked so in the row). The M3 case moved to
  `frenkel::edge_validation`, the M5 cases to `frenkel::trend_validation`
  and the M4 tolerances to `conduction::qpc` (`CONDUCTANCE_QUANTUM_REL_TOL`,
  `ZERO_BIAS_*`), each shared by its test and the report with no value
  changed.
- `kinetics::one_over_e::chen_1986` (M2): the sourced field coefficient `H` = 78 MV/cm of the 1/E hole-generation (`Q_BD`) law with its validity range, from Chen, Holland and Hu 1986 [read]. It is not a `t_BD` `G`; no constructor uses it, and the 1985 paper stays [abstract].
- `frenkel-cli validate [-o DIR] [--threads N] [--format md|json]` and
  `frenkel::validation_report` (M6): one registry of published-physics
  checks run at a CI-sized budget and written as one report. Each row names
  its clause, observed value, reference, tolerance, PASS/FAIL and the
  `docs/data-provenance.md` row it rests on, with that row's standing
  (`cited`, `assumed`, `unchecked`) printed next to the verdict. It covers M1
  (column-model bounds), M2 (rate-law comparison) and M7 (radial check);
  M8, M9, M10 and M11 are listed as not covered. The exit code is
  non-zero if any check fails. The report is byte-identical on 1, 2 and 8
  threads. The M2 and M7 tolerances the tests used as literals are now
  `comparison::SLOPE_TOL`, `comparison::ORDER_TOL` and
  `dbm_validation::RADIAL_CI_MAX_SE`, shared by the tests and the report.
- `stats::model_selection` (#236, M11 clause b): a censored Weibull fit with a
  stress-dependent scale `ln η = a + b x`, AIC and BIC, and a study of how often
  they pick the generating M2 law on synthetic data across stress range and
  sample size. Report `docs/reports/m11-model-selection.md`.
- `docs/design/m11-calibration.md` and `tests/m11_calibration.rs` (#261, M11
  clause (c), first slice): `λ_ref` is a pure time scale under a
  time-constant stress (tested; a ramped field is not), so a grid posterior
  in `ln λ_ref` from synthetic censored times needs one reference run and no
  Monte Carlo in the sampler. Its 95 % credible interval contains the
  maximum-likelihood value, the `stats::weibull::fit` value and the true
  value, bit-identical on 1, 2 and 8 threads. Clause (c) stays open: no
  provenance-listed dataset has measured times.

- `Problem::with_binned_selection` and `Path::BinnedHazards` (#243, M10):
  an opt-in composition-rejection over the 16 static temperature bins for
  a `General` law that declares `monotone_in_temperature` under a
  non-uniform temperature and a state-dependent piecewise-constant stress
  (design `docs/design/m10-events.md`). Exact in distribution, not
  bit-identical to `PerCellHazards`, which stays the default with its bits
  unchanged. The builder refuses every other case
  (`IntegratorError::BinnedSelection` with a `BinnedRefusal`). A false
  monotonicity declaration, a tie that cannot be moved inside its stress
  segment, and a non-finite bin bound stop the sample with the new
  `StressFailure` variants `FalseMonotonicity`, `TieAtBreakpoint` and
  `BoundNotFinite`. `run_sample_with_proposals` reports the proposals of a
  sample; the CLI names the path `binned_hazards`. Measured in
  `docs/reports/m10-baseline.md`: 3.6e-7 to 4.5e-7 s per event from 1e3 to
  1e6 cells, against 1.2e-5 to 1.2e-3 for `PerCellHazards`.

- `stack` (#212, M8 first slice): a weakest-link Monte Carlo of a layered
  stack. Each layer is its own lattice under its field from
  `fields::solve_stack_uncharged`, integrated by `integrator`; `t_BD` is the
  minimum over layers, each layer under `stack::layer_seed(seed, layer)`.
  Design note `docs/design/m8-stacks.md`; roadmap M8 gains a status line.
- `stats::weibull_coverage` and the `m11_weibull_coverage` example (#215): a
  1000-replicate coverage study of the Weibull 95 % bounds under Type I and
  Type II censoring, with the report `docs/reports/m11-coverage.md`. Bounds
  fall below 95 ± 2 % at `n = 10` and under heavy Type II censoring.
- `stress::PulsedStress` (#213, M9): a unipolar square-wave stress with
  period, duty cycle, on and off voltages, and a finite horizon. Every edge
  is an exact breakpoint (`k P`, `k P + D P`, no accumulated error); a
  closed-form `Γ` is provided for separable laws. With a zero off rate the
  time to failure is the constant-voltage value times `1 / D`
  (McPherson 2023, Eq. 20 first factor, citation `[read]`). The
  frequency term and recovery kinetics are not built.
- `frenkel-cli run input.toml` (#211): a versioned (`schema_version = 1`) TOML
  input for the M1 sections (`[lattice]` + `[percolation]`, `[weibull]`),
  `summary.json` with per-parameter provenance (`user`, `citation`,
  `formula`, `assumed`) and `samples.csv`. Output is bit-identical to the
  library API on 1, 2 and 8 threads. Examples in `examples/`; design in
  `docs/design/m6-cli.md`.
- `GenerationRate::monotone_in_temperature` (#183), a provided method
  (default `false`, no claim). The per-cell early-exit bound on the ramp
  path is used only for a law that declares its rate monotone in `T` at
  every drive, and the sampled check stays as a guard against a false
  declaration. Only `ThermochemicalE` declares it (McPherson and Mogul 1998);
  a `General` law without the declaration now solves every cell.
- `m7_dbm_screen` example (#192): a 32-run, 100-cell screen of a
  bond-counting growth weight against the library rule, with the reference
  search recorded in the M7 report (section 3.2). The library growth rule is
  unchanged.
- Finite-size and matched-reference analysis of the M7 fractal dimension
  (#188). `dbm_stats::local_dimensions` and `LocalDimensions::extrapolate`
  fit `D(N) = D_inf + a N^-x` (fixed or least-squares `x`, jackknife errors);
  `rms_gyration_dimension` (seed or centre of mass), `fourfold_harmonic`,
  `cos_4theta` and `largest_extent` are new. `dbm_validation` adds the
  published off-lattice DLA correction-to-scaling coefficients
  (`DLA_CORRECTIONS`, `dla_effective_dimension`), `analyse_size`,
  `run_radial_with_size` and the report block `radial-size`. Growth records
  are unchanged (bit-identical).
- A `General` law (the thermochemical E model) under a non-uniform temperature
  and a state-dependent stress runs on `Path::PerCellHazards` instead of
  returning `IntegratorError::NonUniformTemperature` (#180). Every event
  refreshes every vacant cell's rate, exactly by default;
  `Problem::with_refresh_tolerance(δ)` lags the refresh until the drive has
  moved by a relative `δ` (an approximation, error measured in
  `docs/design/m2-kinetics.md` section 5.4). New
  `IntegratorError::BadRefreshTolerance`.

### Changed

- `README.md` no longer says "pre-alpha, no code yet" (#532): the status line now states what the tree holds and which milestones of `docs/roadmap.md` are complete. New `docs/design/shared-blocks.md`: frenkel's answer to each of the ten shared-block, material-schema, structure-file and interchange-format proposals a cross-engine survey made about frenkel, with the frenkel `file:line` evidence each rests on, and the re-read of `docs/design/m5-thermal.md` section 3 owed at the next `geode-fem` pin bump. Linked from `docs/architecture.md`. Documentation only.
- The per-module unit-label constants (`dbm::VOLTAGE_UNIT`, `dbm::ENERGY_UNIT`, `growth::ENERGY_UNIT`, `thermal::LENGTH_UNIT` and the rest) are removed (#324). The labels live once in `frenkel::parameter::unit` (`unit::ENERGY`, `unit::LENGTH`, ...). The two conductivities are now distinct: `unit::ELECTRICAL_CONDUCTIVITY` (`S/m`, formerly `dbm::CONDUCTIVITY_UNIT`) and `unit::THERMAL_CONDUCTIVITY` (`W/(m K)`, formerly `thermal::CONDUCTIVITY_UNIT`). Label values are unchanged.
- `rating` takes the integrator's `QUADRATURE_ORDER` and `QUADRATURE_PANELS` (#280) instead of its own `rating::QUADRATURE_ORDER` and `rating::SUBDIVISIONS`, which are removed. The quadrature-path `Γ` uses 8 panels per segment, not 16, so it changes in the last digits; agreement with the power-law closed form stays within 1e-9.
- The typeset check of Palumbo et al. 2014, Eq. (3), is done (#119): it agrees
  with `GrowthLaw::alpha` term by term, so the code is unchanged. The
  provenance rows, the `growth.rs` module doc and the design note record the
  copy used.
- Parameter unit checks (#146): one shared `Parameter::expect_unit` and
  `parameter::UnitMismatch { name, expected, found }` replace eight private
  helpers. The `WrongUnit` variants of `ConductionError`, `QpcError`,
  `StackError`, `GrowthError` and `ThermalError` are now `WrongUnit(UnitMismatch)`
  (each error implements `From<UnitMismatch>`); `ConductionError::WrongUnit`
  now also names the parameter. The `Display` text of the growth and thermal
  variants changed to the common `name: unit is "x", expected "y"` form.

### Fixed

- `[stack_mc]` (#466, M6/M8): a negative `voltage` is refused with an error naming `stack_mc.voltage`; it used to run with the signed layer field read as a magnitude and gave a different, wrong result with exit 0. The `power_law` refusal no longer recommends `hydrogen_release`, which cannot run in `[stack_mc]`.
- `field_map` (#167): assembly, solve and field recovery now run through
  `fieldmap::deterministic` (the one-thread pool helper shared with
  `multi_electrode_map`), so the map is bit-identical across caller thread counts. On a
  12 x 12 x 4, `refine = 2` mesh faer's parallel sparse LU gave last-bit
  differences between 1 and 2 threads. New `FieldMapError::ThreadPool(String)`
  for a pool that cannot be built. Decision (b) of `docs/design/m3-fields.md`
  is revised.
- `StackIv::solve` (#148): the bracketed solves on `V_c` now stop on a
  tolerance relative to the root (`numerics::bisect_rel`, new; `bisect`
  delegates to it with `rtol = 0` and is unchanged), with an absolute floor
  `SOLVE_ABSOLUTE_FLOOR`. A current-driven root far below `v_max` (about
  1e-10 of it or less) is no longer misreported as `StackError::NoRoot`.
- Validity at a stress breakpoint (#141): the separable path now also checks
  the left limit of each breakpoint, through the new `Stress::drive_before`
  (default: `drive`), and of the stop time. `ScheduledStress` overrides it
  to return the end value of the segment that finishes at the boundary, so
  the peak of a ramp that ends in a jump (0 to 6 V, then 0 V) is reported in
  `SampleResult::out_of_range`. The left limit is checked only when it
  differs from `drive(b)`; `t_BD`, `Q_BD` and the reports of existing
  stresses are unchanged.
- Closed-form `Γ` checked against the shared clock (#177): `integrator::run`
  now compares a `Problem::with_cumulative` closed form with the quadrature
  of the shared clock (`Problem::clock`: the reference temperature, and the
  field scaled by `E_u / E_ref` under a uniform field map) whenever a
  temperature field or a clock scale other than 1 is set, and returns the
  new `IntegratorError::CumulativeReference` if they differ by more than
  the new `integrator::CUMULATIVE_REL_TOL` (1e-7 relative) at any probe.
  The probes are every breakpoint, the finite end time (else twice the last
  breakpoint), and the time where the clock's `Γ` first reaches about 1
  (doubling or halving from `1 / g(0)`, or from 1 s when `g(0) = 0`;
  capped at the end time), so a ramp from a low or zero voltage and the
  last segment of a step or schedule are covered. A probe where both are 0
  is skipped; one where the quadrature is not finite moves earlier. The
  shipped ramp closed forms agree with the quadrature to 8.4e-15 or better
  at the probes. A `Γ` written for another temperature or field was
  previously used silently. Results of a matching closed form are
  unchanged. The weighted next-reaction path
  has a new 1/2/8-thread determinism test.

### Added

- Per-cell field in the M2 integrator (#174): `integrator::Problem::with_fields`
  takes a field map's `as_slice()` (`None` for a conductor cell), read as the
  field at the stress's field at `t = 0` (`Problem::reference_field`). A
  uniform dielectric field scales the clock's field (at the reference,
  bit-identical to no map); a separable law declaring
  `FieldScaling::PowerLaw { n }` gets the weight `h_i = (E_i/E_ref)^n · h_T,i`,
  computed by one function inside each key; conductor cells have weight 0 and
  never fire. A `General` field law under a non-uniform field takes
  `Path::PerCellHazards` (each cell reads its own field and temperature) or is
  refused. On `Path::PerCellTimeChange` (#173), which reads only the
  temperatures, a map is accepted only when it changes nothing (no conductor,
  every cell at `E_ref`) and is otherwise refused, in either call order. New
  `IntegratorError` variants `FieldCount`, `BadField`,
  `FieldWeightOutOfRange`, `NonUniformField` and `FieldOnPerCellTimeChange`. New
  `kinetics::rates_from_drives`, the one per-cell-drive-to-rate helper, now
  used by `kinetics::cell_rates`, `fieldmap::CellFields::rates` and
  `MultiElectrodeMap::rates` (outputs unchanged).
- DBM Monte Carlo statistics and validation (#64, M7):
  `dbm_stats::run_ensemble` runs samples in parallel through
  `rng::run_samples` and returns records in sample order;
  `contact_statistics` gives each contact outcome's `k`, `n` and 95 % Wilson
  interval (`Proportion::wilson`, exact at `k = 0` and `k = n`);
  `Proportion::precision` and `runs_for_half_width` report a run count too
  low for a requested half-width; `monotone_increase` applies the issue's
  2- and 3-standard-error criterion; `gyration_dimension` estimates the
  fractal dimension from the radius of gyration (per-run slope of
  `ln R_g` on `ln N`, error from the spread across seeds). Reductions run
  in sample order, so all of it is bit-identical on 1, 2 and 8 threads.
  `dbm_validation` holds the radial and three-conductor cases and renders
  `docs/reports/m7-dbm-statistics.md` (example `m7_dbm_statistics`); the
  reference is the 2-D DLA dimension 1.712 ± 0.002 (Somfai, Ball, DeVita
  and Sander 2003, [read]). The floating third conductor is reported
  unavailable: the lattice stencil has no floating constraint.
- DBM growth run (#63, M7 slice 1): `dbm::run(spec, seed, sample)` grows an
  ideal-conductor path cell by cell from an origin conductor on a
  `numerics::stencil::Grid`, with growth probability `E^eta / sum E^eta`
  (Niemeyer, Pietronero and Wiesmann 1984, [abstract]) and an optional
  threshold field (Wiesmann and Zeller 1986, [abstract]). Each step is one
  warm-started `stencil::solve` and one uniform of
  `rng::stream(seed, sample, step)`. Stops on contact with a stop-set
  conductor, on `max_steps`, or when no candidate qualifies. A field at or
  below a stated cutoff tied to the solver tolerance
  (`dbm::CUTOFF_FACTOR`) counts as zero, so a screened pocket at the
  origin's potential never grows, even at `eta = 0`. `DbmRecord`
  lists the grown cells, the chosen fields and every contact with its step.
  Records are bit-identical on 1, 2 and 8 threads.
- DBM growth slice 2 (#178, M7): `dbm::run_with(spec, options, seed, sample)`
  with `dbm::DbmOptions { channel, budget, permittivity }` (all `Default`;
  `dbm::run` is `run_with` with the defaults, and slice-1 records are
  unchanged bit for bit). `Channel::Finite { channel, dielectric }` (S/m)
  makes grown cells free stencil cells with coefficient
  `sigma_ch / sigma_d` on the same `numerics::stencil` solver; a candidate's
  field is then the stencil face flux over its own coefficient. The record
  gains `path_resistance` (finite mode: `(n_path + 1) h / (sigma_ch h^2)`
  along the parent chain, counting both conductor faces, an upper bound on
  the stencil network's resistance),
  `terminal_charge` and `energy` (ideal mode with a permittivity, F/m), and
  `StopReason::ChargeBudget` / `EnergyBudget` stop on a `Budget` in C or J.
  The field cutoff is re-derived for finite mode (coefficient-weighted
  `beta`, diagonal floor). `dbm::candidate_fields` returns the candidates
  of a forced grown set. New `DbmError` variants for the new inputs.
  Finite mode refuses a ratio above `dbm::MAX_CONDUCTIVITY_RATIO = 1e6`
  (`DbmError::ConductivityRatioAboveCeiling`), where the cutoff would
  otherwise drop real candidates silently; use the ceiling for any larger
  physical ratio. Because the cutoff scales with `ratio` times the solver
  tolerance, finite mode also refuses `ratio * tol` above
  `dbm::MAX_RATIO_TOLERANCE_PRODUCT = 1e-6`
  (`DbmError::RatioToleranceProductAboveCeiling`, carrying both), which is
  the `1e6` ceiling at the default `tol = 1e-12`. The finite large-ratio limit converges but differs from
  the ideal path by a half-cell offset. Ideal mode is the reference
  convention; finite runs are not compared with it (module documentation,
  "Large-ratio limit"; #187).
- Per-cell temperature in the generation-rate laws (#66):
  `kinetics::TemperatureScaling` (`General` or `Arrhenius { activation_energy }`)
  with the provided `GenerationRate::temperature_scaling` (default `General`;
  `is_separable` unchanged), `TemperatureScaling::weight` and
  `kinetics::cell_rates`. The 1/E law and hydrogen release declare
  `Arrhenius { 0 }`, the power law `Arrhenius { E_a }`; the thermochemical E
  model stays `General`. New `thermal::coupling::LatticeOnGrid` maps the
  lattice onto a heat grid and gives per-cell temperatures, rates and
  weights. `integrator::Problem::with_temperatures` runs a static
  temperature field: weighted shared-clock keys `E_i / h_i` for an
  `Arrhenius` law, the new `Path::PerCellHazards` for a `General` law under
  a piecewise-constant stress, and `IntegratorError::NonUniformTemperature`
  otherwise; validity is checked at the lowest and highest cell temperature.
- Per-cell time change for a ramp under a non-uniform temperature (#173):
  a `General` law (the thermochemical E model) under a stress that is not
  piecewise constant and not state-dependent now runs on the new
  `integrator::Path::PerCellTimeChange` (`Γ_i(τ_i) = E_i` per cell) instead
  of returning `IntegratorError::NonUniformTemperature`, which remains only
  for a state-dependent stress (#180). Cells are solved lazily behind an
  early-exit bound in `BOUND_BINS` temperature bins, under the assumption
  that the rate is monotone in `T` over the field at every drive. Setup
  spot-checks it, per bin, at `t = 0`, the breakpoints and a finite end time
  (`Problem::early_exit`). When the assumption holds (it does for the E
  model) the result is bit-identical to solving every cell. A third-party
  `General` law relies on the spot check (opt-in declaration: #183). New constants `BOUND_BINS`, `BOUND_RATE_SLACK`, `BOUND_TIME_SLACK`.
- Thermochemical E model (#96): McPherson and Mogul (1998) read in full; the
  law's form is the paper's (Eqs. (21), (24), (27)), so rates are unchanged.
  New `thermochemical_e::FIGS_9_10_VALIDITY` (9 to 11 MV/cm, 298 to 398 K,
  no thickness bound; Kimura's data as reported in the paper's Figs. 9 and
  10, read from the figures), opt-in through `ThermochemicalE::with_validity`,
  and the citation key `thermochemical_e::MCPHERSON_MOGUL1998`. The docs now
  state that the law's `L` is the paper's whole factor `1 + Lχ = (3 + χ)/3`.
  `comparison::Law::bounds_read` is unchanged (false for the E model) but now
  means "checked against read bounds"; the M2 rating report's generated note
  was reworded accordingly, with no rated value changed.

- `frenkel::fieldmap`: the two-electrode field map on the cell lattice
  (`geode-fem` electrostatics by pinned reference, lattice-aligned mesh,
  cell-averaged `|E|`) and its coupling to `GenerationRate`
  (`CellFields::rates`). Raises the workspace MSRV to 1.96 and adds a scoped
  `cargo deny` exception for `colored` (MPL-2.0).
- `frenkel::fieldmap::multi_electrode` and `fieldmap::conductors` (M3, #57):
  the field map with N conductors, each driven at its own potential or
  floating with a fixed net charge. Floating potentials come from the
  Maxwell capacitance matrix (`geode-fem` `extract_capacitance`) as
  `V_F = C_FF^-1 (Q_F - C_FD V_D)`, followed by one forward solve and a
  read-back check of each floating charge. `MultiElectrodeMap::rates` feeds
  the cell fields to a field-driven `GenerationRate` and refuses a
  voltage-driven law.
- `frenkel::fieldmap::conducting` (M3, #58): a broken path of finite
  conductivity. `conducting_map` solves `div(sigma grad phi) = 0` with a
  per-cell conductivity (channel and dielectric leak are both inputs) through
  the same `geode-fem` assembly and lattice-aligned mesh as `field_map`, and
  returns the potential along a path, the cell fields, the current into each
  electrode, and a `CellFields` for `GenerationRate`. Design note:
  `docs/design/m3-conducting-path.md`.
- `kinetics::FieldScaling` and the provided `GenerationRate::field_scaling`:
  the per-cell scaling statement, default `General`.
- `frenkel::rating` (M2, #71): voltage rating for a bounded stress budget.
  Given a schedule shape (or one duration), an area, a failure fraction, a
  Weibull slope and a caller-supplied `Reference`, `rate` returns the largest
  peak bias per #31 anchored law, relative to the reference (`λ_ref`
  cancels). Root find by `numerics::bisect` on the log of the bias scale;
  `Γ` from the #61 closed forms (power law, E model) or fixed-order
  Gauss–Legendre (1/E, hydrogen release); linear damage summation, stated.
  A bracket with no root is `NoLimit::{BracketTop, FieldLimit, BracketBottom}`; validity
  is flagged, never clamped; bad input is a typed `RatingError`. Report
  `docs/reports/m2-rating.md` and `examples/m2_rating.rs`.
- M5 verification (#33): `tests/m5_published_trends.rs` checks the
  published trends no module test owned (growth rate against film thermal
  conductivity through `LumpedSpot`, `SpotHeating` and `GrowthLaw`; its
  direction against `T_spot` and `V_spot`; residual time against stress
  voltage through M4's `StackIv` and `compliance::StackCircuit`, bit-identical
  on 1, 2 and 8 threads; the matched-load peak `V^2 / (4 R_s)` of the spot
  power and the clamp current at every sample; the compliance trend), and
  audits `docs/data-provenance.md` for the M5 parameters and reference
  trends. Literature note `docs/literature/m5-compliance-trend.md`: a
  published direction for final resistance against compliance (gate oxides,
  qualitative), no gate-oxide magnitude.
- `frenkel::stress::schedule` (M2, #61): bias schedules. A `Schedule` is an
  ordered list of segments, each with a duration, a `Driven { start, end }`
  (linear) or `Floating` entry per conductor, and an optional compliance
  that is carried but inert. `ScheduledStress` runs a two-conductor schedule
  through the integrator, using #30's ramp per segment, so CV and ramp are
  one-segment schedules that reproduce #30 bit for bit. `Γ` accumulates
  across boundaries, with closed forms for the power law and the E model.
  Floating entries, a conductor count other than two, and a sign change
  inside a segment are refused with a typed `ScheduleError`. The drive
  carries `|V|`; the polarity convention is `assumed`.
- Open-ended last segment for bias schedules (#145): the last `Segment` of a
  `Schedule` may have duration `f64::INFINITY`, so `ScheduledStress::end_time`
  is `+∞` and a one-segment schedule reproduces #30's `ConstantVoltage` or
  `VoltageRamp` bit for bit unconditionally (the `2 t_BD` / `37 / g(0)`
  proviso now applies only to a finite end). New `Terminal::Ramping
  { start, rate }` writes a ramp by its rate (needed for an open-ended ramp,
  valid in any segment). New errors: `ScheduleError::OpenEndedRamp` (a
  `Driven` ramp in an open-ended segment) and `ScheduleError::OpenEndedFall`
  (an open-ended bias falling towards 0 V); an infinite duration on any
  other segment is still `ScheduleError::Duration`.
- `frenkel::validation` and `examples/percolation_validation.rs`: the M1
  validation of the percolation core against an exact column-spanning model
  and measured β(t_ox), written up in `docs/validation/percolation.md`.
- `frenkel::stress::ConstantCurrent` (M4, #45): the constant-current stress
  mode. `I` and `T` are held fixed (`J = I / A` at every event); the oxide
  voltage is `V_c` from the stack's current-driven solve (`StackIv::solve`)
  on the present defect set, re-solved after every defect event, so `V_c`
  and field- or voltage-driven rates fall as defects raise conduction. An
  unreachable target is refused at construction; one that becomes
  unreachable mid-run stops the sample. `integrator::Stress` gains
  `drive_at` and `try_drive_at` (defaults preserve every existing stress),
  `integrator::StressFailure` and `SampleResult::stress_failure`.
- `frenkel::compliance` (M5): the stop criterion of spot growth
  (`alpha t_obs < eps`) and the final spot resistance
  `R_spot,final = V_spot / I_BD` on top of M4's `StackIv` (decision #41: no
  divider or clamp solve of its own). `StackCircuit` adapts
  `StackIv::solve` to the growth law's `CircuitState` closure and documents
  the name map between the two modules (`g_bd`/`g_spot`, `i_bd`/`i_spot`,
  `v_spot`/`v_c`). `FinalSpot` carries M4's conduction branch, and the
  note's ohmic closed forms are checked only on the ohmic branch.
  `GrowthError::Circuit` wraps a `StackError` (`From<StackError>`). Tests
  check the trend "lower compliance current gives higher final spot
  resistance" under a series resistor and under a current clamp.
- `frenkel::comparison` (M2): the four rate laws extrapolated from stress to
  use conditions on one isothermal grid, anchored by matching each law's
  local slope `d ln λ / d ln V` to the sourced `n = 44` at the stress
  voltage. Ratios `t_use / t_stress` only, with out-of-range points flagged
  and not clamped. Report: `docs/reports/m2-model-comparison.md`, generated
  by `cargo run --example m2_model_comparison`.

- `frenkel::growth` and `frenkel::numerics::ode`: the progressive-growth law
  `d ln G_BD / dt = alpha(T, V_spot)` (Palumbo et al. 2014, adapted per the
  M5 design note), the single soft/progressive/hard regime rule, validity
  flags, and a shared fixed-step RK4 stepper. The typeset check of the paper's
  Eq. (3) is outstanding (recorded in `docs/data-provenance.md`).
- `frenkel::stress` (M2): the constant-voltage and voltage-ramp stress
  modes of design note section 6, as `integrator::Stress` impls with a
  uniform field `V/t_ox` and an optional static current density. Closed-form
  ramp `Γ(t)` for the power law and the thermochemical E model; 1/E uses the
  integrator's fixed-order Gauss–Legendre quadrature. `V_BD = V(t_BD)` per
  sample. The integrator no longer panics when a stress's current density is
  unset after `t = 0`; it counts as `J = 0`.
- `frenkel::conduction::stack`: the stack I–V (`StackIv`). It sums the
  pre-breakdown channels per column over the M1 defect set (the cell-to-column
  bridge `cell_column_defect`, `z = (k + 1/2) a0`). After breakdown the spot
  replaces the columns its path crosses, and its QPC or ohmic branch comes
  from #16's selector. The spot sits in parallel with `G_P` and in series
  with `R_s`. Voltage- and current-driven solves use `numerics::bisect`. The
  terminal current is positive for `V > 0` and negative for `V < 0`. A
  current target that bisection can only reach at a jump of `I_tot` (the TAT
  channel at `V -> 0`) is reported as `StackError::NoRoot`, never as a wrong
  point.
- `frenkel::integrator` (M2): the time integrator from a per-cell
  `GenerationRate` under a `Stress` to `t_BD` and `Q_BD` per sample. One
  unit-exponential variate per cell from `rng::stream(seed, sample, cell)`;
  exact time change with one `Γ⁻¹` solve per sample for separable laws
  (closed-form or fixed-order Gauss–Legendre `Γ`), a next-reaction loop
  (Gibson and Bruck 2000) for non-separable laws and state-dependent drives,
  validity reports per sample, and a parallel sample driver that is
  bit-identical on 1, 2 and 8 threads.
- `frenkel::conduction::silc::TrapAssistedTunnelling`: elastic two-step
  trap-assisted tunnelling (SILC) through generated defects, implementing
  `Conduction` (design note section 2.4). Cathode-to-trap and trap-to-anode
  WKB exponents follow the sign of the bias; the trap is a depth below the
  local band edge; no supply factor. No TAT paper could be read, so the
  parameters are caller-supplied and assumed.
- `PowerLaw::with_activation_energy`: the caller supplies `E_a` (with its
  own source) in place of the `Assumed` 1.0 eV default; `PowerLawError`.
- `frenkel::conduction::qpc`: the post-breakdown spot, a quantum point
  contact (Landauer, logistic transmission, zero temperature, symmetric
  split; closed form with no quadrature), the ohmic spot current, and the
  `Qpc`/`Ohmic` branch choice from `G_spot < g_c G0`, all with caller-supplied,
  assumed parameters. The series-resistance solve is left to #18.
- `frenkel::thermal::field`: spatially resolved temperature on the cell
  lattice (steady and backward-Euler transient heat conduction, per-material
  `kappa` and volumetric heat capacity, electrode heat sinks, Joule power
  density as input), checked against the textbook point, line, slab and
  diffusion-time results. `frenkel::numerics::stencil`: the single
  cell-lattice solver of `m u - div(c grad u) = s` that the heat field and the
  M7 growth loop share.
- `frenkel::kinetics::hydrogen_release`: the current-driven hydrogen-release
  law of Suñé and Wu (Phys. Rev. Lett. 92, 087601, 2004), with the rate
  `λ_ref (J/J_ref)(V/V_ref)^38` and its published validity range
  (`DriveKind::VoltageAndCurrent`, not separable).
- `frenkel::kinetics::one_over_e`: the 1/E law (Chen, Holland and Hu 1985)
  as a field-driven `GenerationRate`, with caller-supplied, assumed
  parameters (the paper was seen in abstract only).
- `frenkel::fields`: the 1-D multilayer stack solver (per-layer field and
  voltage drop, interface fields, capacitance per area, optional interface
  sheet charge), with the shared `Layer` type.
- Cargo workspace with the `frenkel` library (`#![forbid(unsafe_code)]`) and
  the `frenkel-cli` binary, a pinned toolchain and an MSRV.
- CI: fmt, clippy, test, doc, MSRV, `cargo deny` (licenses and sources) and a
  clean-room job that fails on copyleft license notices.
- `frenkel::rng`: reproducible streams keyed on `(seed, sample, cell)`, taken
  from `lindhard::rng` by a pinned commit (`docs/architecture.md`), and
  `frenkel::testing`, a helper asserting bit-identical output on 1, 2 and 8
  threads.
- CI: the clean-room job also fails on committed COMSOL text-export headers
  (third-party simulator output).
- `frenkel::stats::weibull`: maximum-likelihood Weibull fit with right
  censoring and 95 % profile-likelihood bounds on `β` and `η`, Weibull-plot
  positions (Benard, Johnson) written as CSV, and weakest-link area scaling;
  method and sample-size note in `docs/weibull-statistics.md`.
- `frenkel::parameter`: `Parameter`, a value carrying its unit, source
  (citation, formula or `Assumed`) and standard uncertainty, and
  `frenkel::constants` (`k_B`, `q`, `ħ`, `m0`, `ε0` from CODATA 2022, values
  via `lindhard::constants`). `docs/architecture.md` gains the crate layout,
  the M1 to M5 module plan and the parallelism model; `docs/data-provenance.md`
  gains its rules, a Notes column and one row per constant.
- `frenkel::lattice` and `frenkel::percolation` (M1): the oxide as a lattice
  of cubic cells built from `a0`, `A` and `t_ox` parameters, a selectable
  neighbour rule (6, 18 or 26), random defect order from the keyed streams,
  incremental union-find breakdown detection, the per-sample defect count,
  `N_BD` and a shortest breakdown path, and a parallel sample driver that is
  bit-identical on any thread count.
- `frenkel::conduction`: the M4 conduction interface. `ConductionLayer` (a
  `fields::Layer` plus barrier offset and effective mass as `Parameter`s), the
  exactly piecewise-linear electron potential profile `PotentialProfile` built
  from a `fields::StackSolution`, `ColumnDefect`, and the `Conduction` trait
  (current density of one column from profile, defects and temperature).
- `frenkel::thermal`: the M5 spot thermal model. Lumped resistance from the
  film path `ln(b/a)/(2 pi kappa t_ox)` (or the Palumbo et al. 2014 Eq. (6)
  spherical form) in parallel with one or two electrode discs
  `1/(4 kappa_el a)`, the steady spot temperature, the exact first-order
  transient, and a thin-filament validity flag. Constants enter as
  `Parameter`s, with provenance rows.
- `frenkel::kinetics`: the M2 rate-law interface `GenerationRate`, with
  `Drive`, `DriveKind` (and its per-law presence check) and `Validity`
  (`docs/design/m2-kinetics.md`, section 4).
- `frenkel::kinetics::power_law`: power-law voltage acceleration
  (`DriveKind::Voltage`) after Wu et al., IBM J. Res. Dev. 46, 287 (2002),
  Eq. (4), with an Arrhenius temperature factor and the oxide thickness as a
  constructor input checked against the paper's 1.2–5.0 nm range.
- M4 pre-breakdown mechanisms implementing `Conduction`:
  `conduction::FowlerNordheim` (closed form, triangular-barrier regime
  check), `conduction::DirectTunnelling` (WKB transmission summed over the
  profile's layers with the Tsu–Esaki supply function) and
  `conduction::PooleFrenkel` (with an explicit Coulomb-centre or Schottky
  lowering switch). `ConductionError` gains `OutsideRegime` and
  `InvalidParameter`. Tests cover the published trend shapes, the direct to
  Fowler–Nordheim crossover, both bias polarities, and WKB against an exact
  Airy-function transmission (within a factor of 4 in deep tunnelling).
- `frenkel::kinetics::thermochemical_e`: the thermochemical E model
  (McPherson and Mogul 1998) as a field-driven `GenerationRate`, with
  caller-supplied parameters and the validity limits its form imposes.

### Changed

- `conduction::silc::TrapAssistedTunnelling` (#131): the trap current is now
  the net current `q ν_in ν_out (f_c − f_a) / (ν_in + ν_out)`, with the
  electrode Fermi functions at the trap energy taken from the profile and
  the `temperature` argument (previously ignored). It is zero at `V = 0`
  and continuous there, and the old form is its full-cathode / empty-anode
  limit (`TrapRates::current`). Checked against Campera, Iannaccone and
  Crupi, arXiv:cond-mat/0609403, Eq. 8 (equal for a spinless level).
  **Breaking:** `trap_current` takes a temperature; new
  `ln_occupation`, `occupation_difference` and `ln_occupation_difference`.
  Traps far above the cathode Fermi level now carry almost no current, so
  the 1 eV example traps no longer show SILC. The stack I–V no longer jumps
  at `V = 0`, but a dip at higher bias survives where conducting traps
  dominate; it is documented and tested, and `StackError::NoRoot` stays as
  a guard. Stack tests updated (`tat_jump_at_zero_bias_is_reported_not_solved`
  replaced by `tat_channel_is_continuous_at_zero_bias_and_low_targets_solve`).

- Direct tunnelling and trap-assisted tunnelling now share one per-segment
  WKB integral (crate-private `conduction::wkb`, #122). It uses the
  `σ = sqrt(U − E)` substitution on every piece, written without
  cancellation, so no near-flat switch is needed. The public API is
  unchanged. DT results move by at most 5e-15 relative. TAT exponents move
  by up to 1.2e-13 relative, which removes the cancellation of the old `σ`
  form (now within 4e-16 of a 50-digit reference).

# Work Log

Chronological record of merged pull requests and closed issues, maintained by the Guide role. Entries are grouped by date, newest first.

Direction lives in [`docs/roadmap.md`](docs/roadmap.md); this file is history, not plan.

<!-- Maintained automatically by the Guide triage agent. Manual edits are fine but may be overwritten. -->

## Entries

### 2026-12-31

- **PR #922**: feat(cli): constant-current stress (stress.mode = "constant_current")
- **PR #919**: docs: refresh the roadmap and milestone status
- **Issue #921** (closed): Expose constant-current stress in the command-line input ([stress].mode = "constant_current")
- **Issue #918** (closed): Bring docs/roadmap.md status, Next list and M6/M8 rows up to main

### 2026-12-30

- **PR #916**: chore: retire the M4 tunnelling window timing example
- **PR #915**: Simplify WASM dielectric helper return values (#855)
- **PR #914**: refactor(cli): remove the uncalled GapGeometryKind::area_keys
- **PR #913**: Share five duplicated frenkel test helpers under tests/common
- **PR #912**: test(cli): share integration test helpers through tests/common
- **PR #909**: Remove the per-quantile array copy from CLI recovery reports
- **PR #907**: perf(cli): reuse the shared power-law fit in model selection
- **PR #905**: refactor: share the breakdown time calibration rule
- **PR #906**: refactor: use shared law names in the rating report
- **PR #904**: refactor(wasm): remove the redundant seed_hex input from the Weibull lab request
- **PR #900**: feat(cli): [capacitive] coupled discharge through a growing spot
- **PR #901**: feat(cli): [model_selection] AIC/BIC multi-voltage rate-law comparison
- **Issue #853** (closed): Remove the concluded M4 direct-tunnelling window-cost example (#524)
- **Issue #855** (closed): Simplify WASM dielectric helper return values
- **Issue #876** (closed): Remove the uncalled GapGeometryKind::area_keys method from the CLI input
- **Issue #897** (closed): Move five duplicated frenkel library test helpers into shared test modules
- **Issue #894** (closed): Share the duplicated frenkel-cli integration test helpers through tests/common
- **Issue #902** (closed): Remove the per-quantile array copy from CLI recovery reports
- **Issue #903** (closed): Reuse the shared power-law fit in CLI model selection
- **Issue #881** (closed): Reuse the library's time_calibrated rule in the CLI gap runner instead of a hand copy
- **Issue #885** (closed): Share one Law-to-name helper between the CLI rating and projection runners
- **Issue #866** (closed): Remove the redundant seed_hex input from the WASM Weibull lab request
- **Issue #898** (closed): M5/M6: expose coupled capacitive discharge through a growing spot ([capacitive]) in frenkel-cli
- **Issue #899** (closed): M11/M6: expose AIC and BIC multi-voltage rate-law model selection ([model_selection]) in frenkel-cli

### 2026-12-29

- **PR #892**: M11: expose the maximum voltage scale of a use profile in [projection]
- **PR #895**: Expose the coupled spot law in circuit inputs
- **PR #893**: M9: expose the two-state recovery model in the command-line input
- **Issue #890** (closed): M11: expose the maximum voltage scale of a use profile in [projection]
- **Issue #889** (closed): M5: let the [circuit] section select the coupled spot law
- **Issue #887** (closed): M9: expose the two-state recovery model in the command-line input
- **PR #886**: M11/M6: expose two-mode Weibull mixture fitting and area scaling ([mixture])
- **PR #891**: M11: coverage of the projection interval under a duty-cycled profile
- **PR #884**: feat(cli): expose the shunt-loaded supply line and spot capacity as [network] (#883)
- **PR #879**: M8/M6: read the shared dielectric structure file v1
- **PR #861**: M5: couple the non-linear contact to the grown spot conductance (#857)
- **PR #875**: Expose duty-cycled voltage profiles and period-average bounds in [projection]
- **PR #873**: Declared parameter uncertainty in [projection] (temperature_factor, target_fraction)
- **PR #880**: feat(cli): expose voltage rating and its declared parameter uncertainty ([rating], [rating.uncertainty])
- **PR #874**: M11: solve the maximum voltage scale of a use profile for a target life
- **PR #868**: Add the frequency term to pulsed stress in the command-line input
- **Issue #882** (closed): M11/M6: expose two-mode censored Weibull mixture fitting and per-mode area scaling ([mixture]) in frenkel-cli and frenkel-py
- **Issue #888** (closed): M11: measure the coverage of the projection interval under a duty-cycled profile
- **Issue #883** (closed): M4/M6: expose shunt-loaded stress ladder network solve and maximum shunt capacity ([network]) in frenkel-cli
- **Issue #878** (closed): M8/M6: implement the shared dielectric structure file v1 reader per docs/design/shared-blocks.md §13
- **Issue #857** (closed): Couple the non-linear contact to the grown spot conductance and rerun the Linder comparison
- **Issue #870** (closed): M11/M6: expose duty-cycled voltage profile projection and period-average bounds in [projection]
- **Issue #871** (closed): M11/M6: wire declared parameter uncertainty of temperature_factor and target_fraction into [projection]
- **Issue #877** (closed): M11/M6: expose voltage rating and its declared parameter uncertainty ([rating], [rating.uncertainty]) in frenkel-cli and frenkel-py
- **Issue #872** (closed): M11: solve maximum use-profile voltage scale for a target lifetime in stats::projection_profile
- **Issue #864** (closed): Add the frequency term to pulsed stress in the command-line input

### 2026-12-28

- **PR #869**: Use a damage-export file as the dose input of a breakdown run
- **PR #867**: Let [gap] run the square-root-E and impact-damage laws
- **PR #862**: Project lifetime under a duty-cycled use voltage (#858)
- **PR #852**: Bump Repo Skills 0.29.29 -> 0.31.11
- **PR #860**: Add a gap section to the command-line input
- **Issue #865** (closed): Use a damage-export file as the dose input of a breakdown run
- **Issue #863** (closed): Let the gap section run the square-root-E and impact-damage laws
- **Issue #858** (closed): Project lifetime under a duty-cycled use voltage
- **Issue #859** (closed): Add a gap section to the command-line input
- **PR #854**: M5: compare the compliance model with the measured leakage of Linder et al. 2001
- **Issue #851** (closed): Compare the current-limited breakdown model with the measured leakage of Linder et al. 2001

### 2026-12-26

- **PR #848**: refactor: drop the concluded variants study subcommand from m10_percolation_sweep
- **Issue #834** (closed): Remove the concluded variants study subcommand from m10_percolation_sweep

### 2026-12-25

- **PR #846**: refactor: remove the finished #317 counter-study tooling
- **PR #841**: feat: project lifetime from censored stress data in frenkel-cli
- **PR #844**: chore: remove the single-campaign scripts/m7-dimension-shard.sh
- **PR #843**: feat(cli): run breakdown-path growth from TOML
- **PR #842**: Remove the unused from_seed_hex seed parser from the WASM front end
- **PR #840**: feat(cli): model sample variation and extrinsic failures
- **PR #838**: Remove the write-only dielectric catalog from the WASM front end (#832)
- **PR #837**: refactor(site): remove the uncalled speech-synthesis announcer path
- **PR #836**: refactor: remove the unread snapshot fields of the WASM front end (#833)
- **Issue #845** (closed): Remove the finished #317 counter-study tooling: scripts/m10-study and the defects, part and chain subcommands
- **Issue #830** (closed): M6/M11: lifetime projection to a use voltage from a [projection] section of the CLI input
- **Issue #835** (closed): Remove the single-campaign scripts/m7-dimension-shard.sh now that #196 is closed
- **Issue #828** (closed): M6/M7: run breakdown-path growth from a [growth] section of the CLI input
- **Issue #839** (closed): Remove the unused from_seed_hex seed parser from the WASM front end
- **Issue #829** (closed): M6/M8: sample-to-sample variation and early failures from a [population] section of the CLI input
- **Issue #832** (closed): Remove the write-only dielectric catalog from the WASM front end
- **Issue #831** (closed): Remove the uncalled speech-synthesis announcer path from site/web/audio.js
- **Issue #833** (closed): Remove snapshot fields the WASM front end serializes but nothing reads
- **PR #821**: build: move the geode-core pin past v0.9.0 and drop the Burn dependency stack
- **Issue #816** (closed): Move the geode-core pin past v0.9.0 and drop the Burn dependency stack

### 2026-12-24

- **PR #826**: chore: remove the single-shot scripts/dbm-report-check.sh
- **PR #825**: test: share the circuit and growth fixtures of the compliance tests (#818)
- **PR #823**: Remove the uncalled preview_waveform export from frenkel-wasm (#820)
- **Issue #824** (closed): Remove the single-shot scripts/dbm-report-check.sh now that #190 is closed
- **Issue #818** (closed): Share the duplicated circuit and growth fixtures of the compliance tests
- **Issue #820** (closed): Remove the uncalled preview_waveform export from frenkel-wasm
- **PR #819**: Answer four questions on the proposed structure file (#817)
- **PR #795**: feat: add per-voxel dose from lindhard's damage export v2
- **Issue #817** (closed): Structure file v1: review the shared lattice, lateral extent, open layer and permittivity pick rule
- **Issue #794** (closed): Bump lindhard pin to 99484438 and add damage-export v2 per-voxel dose conversion in frenkel::radiation

### 2026-12-22

- **PR #804**: Bump Repo Skills 0.29.20 -> 0.29.29

### 2026-12-21

- **PR #812**: refactor: use the shared bisection in the WASM filament series solve
- **Issue #810** (closed): Reuse shared bisection in WASM filament series solve
- **PR #809**: fix: stop the Fig. 4 extractor calibration JSON overwriting its CSV
- **PR #806**: test: add restricted SiO2 time-scale calibration on Wu 2002 Fig. 4
- **Issue #807** (closed): fix: preserve Figure 4 extractor CSV for uppercase and nonstandard output suffixes

### 2026-12-20

- **PR #803**: perf: center Weibull logs in place, dropping the second vector
- **Issue #802** (closed): Reuse the Weibull log buffer during likelihood preparation
- **PR #801**: refactor: derive stack MC breakdown total from failing-layer counts
- **Issue #799** (closed): Derive stack Monte Carlo breakdown total from failing-layer counts
- **PR #800**: refactor: drop the redundant final failure scan from sweep execute
- **Issue #798** (closed): Remove the redundant sweep failure scan
- **PR #797**: refactor: reuse the reported fit in the CLI analytic low-tail route
- **Issue #796** (closed): Reuse the reported Weibull fit for CLI analytic low-tail calculations

### 2026-12-19

- **PR #793**: refactor: count streaming breakdowns from the quantile sketch
- **Issue #788** (closed): Derive the streaming integrator breakdown count from the quantile sketch
- **PR #792**: refactor: reuse the stored fit interval in uncertainty projections
- **Issue #790** (closed): Reuse the calculated fit interval in lifetime uncertainty projections
- **PR #789**: docs: record value-quotation and damage-export v2 dispositions
- **Issue #787** (closed): Record shared material-record value-quotation and damage-export v2 mass_kg dispositions in docs/design/shared-blocks.md

### 2026-12-16

- **PR #785**: Bump Repo Skills 0.27.8 -> 0.29.20
- **PR #784**: perf: build the coaxial stack cell maps on first use
- **Issue #779** (closed): Build coaxial cell maps only when first used
- **PR #782**: docs: answer revised material, mass and signed offset proposals
- **Issue #781** (closed): Review revised material records, effective masses and signed band offsets
- **PR #778**: feat: add coaxial stack checks to the validation report and example
- **Issue #774** (closed): M3/M8: Add coaxial cylindrical stack checks to the validation report and a runnable CLI example

### 2026-12-15

- **PR #777**: feat: drive the one-lattice coaxial stack from sub-slab hazards
- **Issue #775** (closed): M8: Propagate radial sub-slab drives and shell volume weights through Stack::one_lattice
- **PR #770**: feat: add the inter-conductor laws to the M2 model comparison
- **PR #771**: refactor: share one first-occurrence append for validity warnings
- **PR #772**: feat: compare the M1 percolation sweep with Suñé 2001
- **Issue #768** (closed): M1: Run the Suñé 2001 Eq. (5) percolation slope and Weibit comparison at a0 = 2.34 nm, t_int = 1.23 nm
- **Issue #769** (closed): M2: Add the √E and impact-damage rate laws to the M2 extrapolation comparison report
- **Issue #767** (closed): Share the first-occurrence rule for rate-law validity warnings
- **Issue #750** (closed): M3/M8: 1-D coaxial cylindrical multilayer dielectric stack solver and radial field/tunnelling support

### 2026-12-14

- **PR #764**: feat: drive coaxial stack breakdown from radial sub-slab hazards
- **Issue #754** (closed): M8: Use radial sub-slab hazards in coaxial stack breakdown Monte Carlo
- **PR #762**: feat: add radial WKB tunnelling through coaxial dielectric shells
- **Issue #753** (closed): M4: Integrate direct and Fowler–Nordheim WKB through coaxial shells

### 2026-12-13

- **PR #760**: feat: couple capacitive-discharge Joule power into HeatField::step
- **PR #755**: feat: add 1-D coaxial cylindrical multilayer stack field solver
- **Issue #751** (closed): M5/M7: Couple capacitive-discharge transient Joule power into spatially resolved HeatField::step
- **Issue #752** (closed): M3: Solve charge-free coaxial dielectric shells in 1-D

### 2026-12-12

- **PR #757**: refactor(stack): reuse prepared layer problems in stack_mc CLI
- **Issue #756** (closed): Reuse prepared layer problems in the stack Monte Carlo CLI

### 2026-12-11

- **PR #748**: refactor: report browser WASM size once after site validation
- **PR #746**: fix(site): allow starting from anywhere on the scope overlay and guard WASM deploys
- **PR #745**: chore: remove the duplicate Node WASM build and parity test CI steps
- **Issue #747** (closed): Use one size gate for the browser WASM bundle
- **Issue #744** (closed): Run the WASM Node parity suite once per CI job

### 2026-12-10

- **PR #742**: chore: record release check of dbm_stats report blocks (#190 item 4)
- **Issue #190** (closed): M7 statistics: CI runtime of dbm_stats tests, tighter vacuity guard, RunTooShort field

### 2026-12-08

- **PR #740**: feat: add mdBook manual at /manual/ and check site links in CI
- **PR #738**: fix(site): instant post-breakdown replay and minimalist instrument copy
- **PR #737**: feat(site): integrate canonical 2AM neon-tube owl, og.png, and post-zap brand bridge
- **PR #736**: feat: add frenkel-wasm, Pinch-the-Gate oxide percolation web toy, and ubuntu-latest CI
- **PR #735**: chore: relicense under MIT for public release
- **Issue #739** (closed): Add published mdBook user & physics manual (modeled on lindhard)

### 2026-12-07

- **PR #733**: ci: fold lint jobs, cache msrv, and coalesce queued main runs
- **PR #732**: fix(rng): keep open_unit_uniform strictly below one
- **PR #730**: fix(deps): bump serde_json to 1.0.157 for RUSTSEC-2026-0649/0650
- **PR #727**: refactor(rng): use open_unit_uniform in the weibull test and Type II example
- **PR #726**: refactor(cli): share the thread-pool setup between run and validate
- **PR #721**: chore: take sha2 at 0.11, lindhard's line, for one RustCrypto stack
- **Issue #731** (closed): Keep the maximum open_unit_uniform draw below one
- **Issue #728** (closed): deny: serde_json 1.0.154 hits RUSTSEC-2026-0649/0650 — the advisories gate is red on main and every PR
- **Issue #725** (closed): Use open_unit_uniform in the two remaining inline copies
- **Issue #724** (closed): Share Rayon pool setup between CLI run and validate
- **Issue #719** (closed): Take sha2 at 0.11 (lindhard's line): the 0.10.9 pin alone puts six crates in the Linux build, and its Cargo.toml rationale does not hold there
- **Issue #720** (closed): Share the seeded integrator call across sample and quantile runners
- **Issue #715** (closed): Reuse the provenance row splitter to correct ten validation report entries
- **Issue #706** (closed): Correct the charge exponent in the SqrtE coefficient provenance row
- **Issue #702** (closed): Read in the held-but-unread papers from #289 and tick them
- **Issue #374** (closed): M8: inter-conductor dielectric presets, cap interface and one low-permittivity dataset

- **PR #722**: refactor(integrator): share the seeded integrate_sample call across runners
- **PR #716**: fix: read the provenance standing through the shared row splitter

### 2026-12-06

- **PR #714**: docs: record the readings of the seventeen held papers
- **Issue #707** (closed): Share parameter validation across three M2 rate-law constructors
- **Issue #704** (closed): Share the checked sample-index limit between the table and quantile runners
- **PR #712**: docs: fix the charge exponent in the SqrtE g provenance identity
- **PR #711**: feat: add inter-conductor dielectric presets, cap-interface check and low-field spread
- **Issue #359** (closed): M2/M8: breakdown of the dielectric between neighbouring conductors — sqrt-E and impact-damage laws, low-permittivity presets, lateral gaps
- **PR #710**: fix: reject overflowing sample ranges in both table runners
- **PR #709**: refactor: share one parameter check between three M2 rate laws
- **PR #705**: feat: add √E and impact-damage rate laws for inter-conductor dielectrics
- **Issue #372** (closed): M2: square-root-of-E and impact-damage rate laws for inter-conductor dielectric breakdown
- **PR #700**: feat: add streaming t_BD quantiles to the CLI integrator run
- **Issue #697** (closed): M10: stream [integrator] t_BD into the quantile sketch so a large run needs no per-sample table

### 2026-12-05

- **PR #699**: docs: re-date the roadmap status and record what has since closed
- **PR #695**: Bump Repo Skills 0.27.4 -> 0.27.8
- **Issue #698** (closed): Bring docs/roadmap.md's status section up to date: #318, #317, #342, #344, #534 and #561 have since closed

### 2026-12-04

- **PR #692**: refactor: dedupe the stack_mc power_law refusal onto one helper
- **PR #689**: Bump Repo Skills 0.27.3 -> 0.27.4
- **Issue #690** (closed): Share the stack_mc power_law diagnostic between default and per-layer validation

### 2026-12-03

- **PR #687**: docs: record Wiesmann-Zeller as read in the M7 convention summaries
- **PR #684**: docs: record full-text readings and provenance for eleven papers
- **Issue #686** (closed): Correct the Wiesmann–Zeller reading status in both M7 convention summaries
- **Issue #683** (closed): Read the eleven purchased papers into the work that asked for them; list what is still missing
- **PR #680**: refactor: share one radial size reduction between contiguous and sharded ensembles
- **PR #678**: refactor: share the Markdown row splitter across provenance tests
- **PR #676**: refactor: split dbm_stats cluster-geometry and dimension estimators into dimension.rs
- **PR #674**: test: dedupe the CLI examples on-disk report checks onto one helper
- **PR #671**: refactor: move pulsed stress and the frequency term into stress/pulsed.rs
- **PR #670**: refactor: move CLI stack report types into an output submodule
- **PR #667**: test: dedupe the CLI examples thread-count output checks onto one helper
- **PR #666**: refactor: move sharded ensemble and discrimination test into dbm_validation/resolve.rs
- **Issue #679** (closed): Share the M7 radial size reduction between contiguous and sharded ensembles
- **Issue #677** (closed): Dedupe the Markdown table-row splitter copied between provenance_table and m5_published_trends tests
- **Issue #673** (closed): Split dbm_stats.rs: move fractal-dimension and cluster-geometry estimators into dbm_stats/dimension.rs
- **Issue #672** (closed): Share the on-disk report checks across CLI example tests
- **Issue #668** (closed): Split stress.rs: move FrequencyTerm and PulsedStress into stress/pulsed.rs
- **Issue #669** (closed): Group the CLI stack report types alongside their stack runner
- **Issue #664** (closed): Deduplicate the CLI examples’ thread-count output comparisons
- **Issue #665** (closed): Split dbm_validation.rs: move sharded ensemble and discrimination test into dbm_validation/resolve.rs

### 2026-12-02

- **PR #660**: Bump Repo Skills 0.26.1 -> 0.27.3
- **Issue #659** (closed): Guide docs-maintenance tick never runs update_work_plan(); PR #658 hand-assembled the plan-body region with a fabricated receipt

### 2026-11-30

- **PR #656**: refactor: move layer and potential-profile types into conduction/profile.rs
- **PR #654**: refactor: move capacitive discharge into compliance/capacitive.rs
- **PR #651**: docs: add a redacted WORK_LOG row for the licence-replacement issue
- **PR #648**: refactor: dedupe breakpoint sweep and Q_BD code in time-change paths
- **PR #646**: refactor: move Input::parse and validation into input/validate.rs
- **PR #645**: docs: repoint stale data-provenance source paths and guard them in CI
- **PR #642**: refactor: move injection, energy loss and hole-channel methods into stack/injection.rs
- **PR #641**: docs: drop stale roadmap holds on merged PRs #465 and #522
- **PR #639**: docs: make the ci.yml runner-placement comment self-contained
- **PR #638**: feat: continue the coupled discharge across stress segments
- **PR #635**: chore: relicense frenkel as proprietary (LicenseRef-Proprietary)
- **PR #465**: ci: run the long jobs on ci-spot, cancel superseded PR runs, cache builds

- **Issue #650** (closed): Guide: WORK_LOG drops the whole row when a closed issue's title cites a private tracker
- **Issue #655** (closed): Split conduction.rs: move layer and potential-profile types into conduction/profile.rs
- **Issue #652** (closed): Split compliance.rs: move coupled capacitive discharge into compliance/capacitive.rs
- **Issue #649** (closed): CI: test job repeatedly killed by runner shutdown signal on ci-spot (3 consecutive attempts, 0 test failures)
- **Issue #644** (closed): Share the breakpoint validity sweep and Q_BD quadrature between TimeChange and PerCellTimeChange
- **Issue #643** (closed): data-provenance.md source-path citations go stale as the module-directory splits land
- **Issue #640** (closed): docs/roadmap.md still lists merged PR #465 as held
- **Issue #637** (closed): Go-public pass: revisit ci.yml self-hosted placement and its header comment
- **Issue #636** (closed): Split conduction/stack.rs: move injection, energy loss, and hole-channel methods into stack/injection.rs
- **Issue #634** (closed): Split frenkel-cli/src/input.rs: move Input::parse and schema validation into input/validate.rs
- **Issue #611** (closed): licence replacement — title redacted (cites a private tracker)
- **Issue #345** (closed): M5/M7: continued stress of an already-broken spot — resistance against later pulses, and reach of heating into the intact film

### 2026-11-29

- **PR #633**: refactor: move [circuit] and closed_loop runners into run/circuit.rs
- **PR #632**: docs: record the M7 dimension-clause issue as closed on the roadmap
- **PR #629**: docs: record the M7 validation as closed against its negative dimension result
- **PR #628**: refactor: route StackIv hole current and injection through one hole_solution
- **PR #627**: docs: resolve run_sample_with_proposals link in integrator::binned
- **PR #622**: refactor: move [stack] and [stack_mc] runners into run/stack.rs

- **Issue #631** (closed): docs/roadmap.md: the M7 "Status (issue #188)" paragraph still says "open" (#188 is closed)
- **Issue #630** (closed): Split frenkel-cli/src/run.rs further: move [circuit] and closed_loop runners into run/circuit.rs (#621 follow-up)
- **Issue #626** (closed): Share the hole-current calculation between StackIv current and injection
- **Issue #625** (closed): Fix the run_sample_with_proposals rustdoc link in integrator::binned
- **Issue #621** (closed): Split frenkel-cli/src/run.rs: move [stack] and [stack_mc] runners into run/stack.rs
- **Issue #344** (closed): M5: stress through a series resistance or current limit, and the post-breakdown resistance distribution in magnitude
- **Issue #342** (closed): M1/M10: low-percentile failure probabilities (to 1e-9) with a rare-event estimator and stated uncertainty
- **Issue #317** (closed): M10 clause (a): cache-aware cell ordering to reach slope 1.00 ± 0.05, bit-identically
- **Issue #196** (closed): M7: 1000-cell DBM run to discriminate D_inf 1.712 from 1.752 (follow-on from PR #195)
- **Issue #64** (closed): M7: Monte Carlo statistics, determinism and validation of DBM growth

### 2026-11-28

- **PR #624**: refactor: move Problem and its builders into integrator/problem.rs
- **PR #619**: chore: resync installed Loom surfaces

- **Issue #623** (closed): Split integrator/mod.rs further: move Problem and its builder into problem.rs (#615 follow-up)

### 2026-11-25

- **PR #617**: refactor: move per-cell integration paths into integrator/per_cell.rs
- **Issue #615** (closed): Split integrator/mod.rs further: move the two per-cell paths into per_cell.rs (#568 follow-up)

- **PR #614**: docs: add M5 literature note on a polysilicon-fuse study-group report
- **Issue #612** (closed): M5 literature lead: ESGI 62 polysilicon-fuse report (Joule runaway, oxide melt, pinch-off)

### 2026-11-23

- **PR #608**: refactor: remove four uncalled pub accessors from the library API
- **Issue #566** (closed): Remove six uncalled, untested pub accessors from the frenkel library API

### 2026-11-19

- **PR #606**: test: dedupe eight local rel/close helpers onto frenkel::testing
- **Issue #604** (closed): Dedupe eight test-local rel/close helpers onto frenkel::testing
- **PR #603**: fix: refuse negative G_P with the Negative error and correct continuity-residual docs
- **Issue #601** (closed): compliance: continuity_residual is an identity by construction, and G_P's rejection message says "must be positive"

### 2026-11-18

- **PR #600**: feat: carry a surviving barrier and parallel leakage through the coupled capacitive transient
- **PR #599**: fix: validate filament radius in LumpedSpot::resistance and drop unused HEAT_CAPACITY
- **PR #595**: feat: add series path-plus-barrier spot law with a caller-supplied barrier table
- **PR #593**: refactor: remove unused stress::MCPHERSON2023 citation key
- **Issue #597** (closed): thermal.rs: two leftovers from the lumped-transient removal (#534 / PR #594)
- **Issue #596** (closed): M4/M5: carry the surviving-barrier spot through the compliance transient; reproduce one measured I-V (#590 Stages 3-4)
- **Issue #590** (closed): M4/M5: post-breakdown conduction with a surviving asymmetric barrier (polarity-dependent spot I–V)
- **Issue #555** (closed): Remove stress::MCPHERSON2023: a dead duplicate of the live citation key recovery::MCPHERSON_2023
- **PR #594**: refactor: remove unused lumped-spot transient and validity report
- **Issue #569** (closed): PR #558 merged on main but its GitHub record still reads open (HTTP 502 during merge)
- **Issue #534** (closed): Lumped spot transient in thermal.rs has no caller: wire it into the growth path or remove it
- **PR #326**: ci: tag-driven release workflow with draft GitHub Release
- **Issue #318** (closed): M6: release workflow — tagged GitHub release with CLI binaries and Python wheels (no registry publishing)

### 2026-11-17

- **PR #587**: fix: bound the whole omitted energy-window tail; an adaptive cap exit is an error
- **PR #586**: feat: window provenance in the stack conduction summary, uncertainty refused on window_kt
- **PR #585**: refactor: share one profile/contacts and mirror derivation in StackIv
- **PR #582**: feat: window_kt input key and a per-mechanism window report in the stack conduction summary
- **PR #581**: example: time the adaptive direct-tunnelling window on converged barriers
- **PR #522**: feat: adaptive energy window and truncation flag for direct tunnelling
- **Issue #584** (closed): summary.json cannot tell a pinned window_kt from an adaptive window that stopped at the same value
- **Issue #583** (closed): StackIv::mechanism_windows duplicates point()'s profile/contacts derivation and the mirror rule
- **Issue #524** (closed): Measure wall-time cost of the adaptive direct-tunnelling window on converged cases
- **Issue #521** (closed): Direct tunnelling: default 40 kT energy window silently truncates thick-barrier low-bias current (up to 18 decades); detect, report, make settable

### 2026-11-14

- **PR #580**: docs: record the two-tree growth of the M7 radial-resolve ensemble
- **PR #579**: docs: replace the faer justification for the element-order terminal current
- **PR #576**: refactor: move the cumulative-clock check into integrator/cumulative.rs
- **PR #575**: test: pin Casperson applied-bias ratios at the converged 120 kT window
- **PR #574**: feat: shard the M7 radial ensemble by sample range and resolve D_inf against 1.712
- **PR #573**: docs: attribute the M10 percolation slope to a part, and measure the union-find chain
- **PR #572**: test: measure WKB against the transfer matrix on the lowered profile
- **PR #571**: test: read ../examples/ link targets and require a flat examples/ tree
- **PR #570**: docs: drop closed-issue rows from the roadmap Now table and give it a row-removal rule
- **PR #564**: fix: build the lattice once in run::execute so an inert [circuit] keeps its provenance
- **PR #562**: docs: record ten landed M2/M4 changes in CHANGELOG Unreleased
- **PR #561**: feat: expose the validation report as frenkel.validate in the Python binding
- **PR #560**: feat: streaming quantile sketch with a deterministic rank bound
- **PR #559**: test: measure WKB against the transfer matrix under 3 nm and above the barrier
- **PR #558**: docs: add the user guide, a sweep example and a guide/examples consistency test
- **PR #556**: refactor: move the integrator's three error enums into integrator/error.rs
- **PR #550**: docs: roadmap as of 2026-11-14
- **PR #547**: test: pin the Casperson polarity repeat at a converged energy window
- **PR #545**: feat: refuse long-form assumed Parameter construction in CI
- **PR #542**: fix: drive the Casperson corrected-bias fit at V_eff + V_fb
- **PR #540**: docs: state the built-in field as the uncharged solve at -V_fb
- **PR #537**: refactor: migrate every inline Source::Assumed site to Parameter::assumed
- **Issue #578** (closed): Record in docs which commits grew the #196 1300-run ensemble (one is unreachable)
- **Issue #577** (closed): Correct the faer claim in m3-conducting-path.md: the hand-rolled terminal-current sum is justified by cancellation, measured
- **Issue #568** (closed): Split integrator/mod.rs further: move the cumulative-clock check into its own file (#543 follow-up)
- **Issue #567** (closed): docs/roadmap.md: the 2026-11-14 Now table names two closed issues
- **Issue #565** (closed): M4: measure WKB against the exact transfer matrix on the image-force-lowered profile
- **Issue #563** (closed): usage-guide consistency scan misses `../examples/` link targets and any examples/ subdirectory
- **Issue #557** (closed): CHANGELOG: Unreleased has no entry for seven landed M2/M4 changes (#470-#476, #520)
- **Issue #554** (closed): M6: user guide with one runnable command per milestone example and the validation report
- **Issue #553** (closed): M4: measure WKB against the exact transfer matrix for stacks under 3 nm and at above-barrier energies
- **Issue #552** (closed): M6: expose the validation report in the Python binding (frenkel.validate)
- **Issue #551** (closed): M10 clause (d): streaming Weibull quantiles checked against an exact sort
- **Issue #549** (closed): Build the lattice once in run::execute: four copies of the same build-and-guard block silently drop the lattice parameters
- **Issue #548** (closed): docs: polarity-stack-data says the applied-bias column has V_fb = 0; it has V_fb = x volts, left uncorrected
- **Issue #546** (closed): Validation: re-record the #443 Casperson applied-bias ratios at the converged energy window
- **Issue #544** (closed): Validation: the corrected-bias Casperson ratios may be a #521 window-truncation artifact (negative branch driven to low |V|)
- **Issue #543** (closed): Split integrator/mod.rs further: move the three error enums into their own file (#333 follow-up)
- **Issue #541** (closed): Keep Parameter::assumed the only spelling: a CI check that refuses new inline Source::Assumed constructor calls
- **Issue #539** (closed): Validation: the Casperson flat-band correction is applied with the wrong sign (V_eff = V + V_fb, should be V - V_fb), so the corrected-bias ratios and finding 1 may be wrong
- **Issue #538** (closed): Docs: the built-in field is the uncharged solve at −V_fb, not at V_fb (code is right, text has the sign reversed)
- **Issue #536** (closed): Finish #325: remove seven regrown assumed-Parameter wrappers and migrate the 216 inline Source::Assumed sites to Parameter::assumed

### 2026-11-13

- **PR #535**: test: read the M5 conductivity trend from trend_validation's shared case
- **PR #533**: docs: answer the ten cross-engine shared-block proposals, fix the README status
- **PR #530**: refactor: drop the bench-local sparse node map from m10_percolation_sweep
- **Issue #532** (closed): Shared blocks, material schema, structure file and two interchange formats: proposals touching frenkel
- **Issue #531** (closed): Remove the test's second copy of the M5 conductivity-trend case: use trend_validation's shared one
- **Issue #493** (closed): Remove m10_percolation_sweep sparse variants: bench copy of the node map that landed in the library (#334)

### 2026-11-12

- **PR #528**: Bump Repo Skills 0.25.10 -> 0.26.1
- **PR #527**: refactor: share one coverage band and one open-interval uniform draw across stats studies
- **PR #523**: fix: take the hole source from the terminal voltage near zero bias
- **PR #519**: fix: separate contact chemical potentials from the profile bias with a semiconductor electrode
- **PR #518**: docs: correct hole-destination floor and +6 V wording left by #515
- **PR #515**: fix: limit a semiconductor hole destination to its receiving valence edge
- **PR #514**: feat: limit a semiconductor electron source to its conduction band
- **PR #511**: fix: limit a semiconductor hole source to its valence band
- **PR #508**: test: share the conduction layer and profile helpers through tests/common
- **PR #507**: refactor: share one Cholesky solve between projection and conductors
- **PR #506**: feat: take the hole supply from the valence band of a semiconductor electrode
- **PR #505**: fix: derive stack_mc not_in_effect from the run and report the yield branch per layer
- **Issue #526** (closed): Share one coverage-band definition and one open-interval uniform draw across the stats studies
- **Issue #525** (closed): Measure wall-time cost of the adaptive direct-tunnelling window on converged cases
- **Issue #520** (closed): Semiconductor electrode near V = 0 with a non-zero flat-band voltage: hole current is exactly zero where the common-reference value is not
- **Issue #517** (closed): Two inaccurate sentences left by #515: destination role in the semiconductor module docs, and the +6 V explanation in the validation table
- **Issue #516** (closed): Semiconductor electrode with band bending: the dielectric voltage is used as the Fermi-level difference between the contacts
- **Issue #513** (closed): Holes arriving at a semiconductor electrode are still integrated over the full metal window (receiving valence edge not applied)
- **Issue #512** (closed): Limit a semiconductor electron source to its conduction band
- **Issue #510** (closed): Hole current from a semiconductor electrode is integrated over a metal Fermi sea, not the valence band
- **Issue #504** (closed): stack_mc summary: not_in_effect lists the yield above 3.5 eV as absent while the run uses it
- **Issue #502** (closed): Consolidate the conduction profile/layer recipe duplicated across eight M4 test files into tests/common
- **Issue #500** (closed): Dedupe Cholesky: projection.rs and conductors.rs each hand-roll one
- **Issue #474** (closed): M4: semiconductor electrode — carrier supply from the correct band for each sign, and the polarity comparison repeated

### 2026-11-11

- **PR #503**: docs: source the cathode-side decision of the stack note from a read paper
- **PR #499**: test: share the bilayer product-rule check with the validation report
- **PR #498**: docs: decide that a zero-energy cathode-side step blocks the one-lattice path
- **PR #497**: test: use the shared flatten helper in three integration tests
- **PR #496**: feat: refuse degenerate doping in the semiconductor electrode
- **PR #495**: docs: report on second source and breakdown-time exponent of the extended hydrogen-release law
- **PR #491**: fix: carry |V| in field-map drives and pin the sign of every stress voltage
- **PR #489**: feat: run a graded film or stack on one lattice with per-depth drives
- **PR #487**: docs: correct first-interval slope drop in hydrogen-release docs to about 22
- **PR #485**: feat: add signed potential steps at internal stack interfaces
- **PR #484**: fix: refuse a negative stack_mc.voltage
- **PR #483**: feat: add semiconductor electrode with charge-sheet surface potential
- **PR #482**: feat: run the polarity-dependent stack breakdown from [stack_mc.conduction]
- **PR #481**: feat: extend hydrogen-release yield to 6.5 eV with a table read from Fig. 2
- **PR #480**: test: score the Fig. 2.4 rebuild against twelve digitised voltages
- **PR #479**: feat: hole tunnelling through the valence band in the stack solve
- **PR #478**: feat: optional conduction-band energy loss for the delivered injection energy
- **PR #464**: refactor: bisect damage width with numerics::bisect_rel
- **PR #462**: refactor: use Law::heading() instead of four private law_name copies
- **PR #461**: test: repeat Casperson polarity comparison with corrected-bias slope and in-layer asymmetry
- **PR #459**: docs: keep 16 pi image-force default; report Casperson transport-model sweep
- **PR #456**: test: add model-only polarity checks and validation note for unread Casperson and Verma sources
- **PR #455**: docs: settle the image-force prefactor and compare Brewer Fig. 3
- **PR #454**: feat: polarity-dependent injection law driven by cathode flux and delivered carrier energy
- **PR #453**: docs: rebuild Casperson Fig. 2.4 stacks; ordering not reproduced
- **PR #452**: test: pin 3 V to 4 V trap-current fall to the cathode step
- **PR #449**: feat: graded conduction layers via sub-layer expansion, with barrier and trap-path report
- **PR #447**: feat: optional image-force lowering of the tunnelling barrier, barrier heights, WKB multilayer error
- **Issue #501** (closed): Read published treatments of a zero-energy cathode-side region and revisit the section 12 decision
- **Issue #494** (closed): Semiconductor electrode: enforce or flag the non-degenerate (Boltzmann) doping limit
- **Issue #492** (closed): Consolidate three duplicated flatten test helpers into tests/common
- **Issue #490** (closed): Zero-energy cathode side blocks the one-lattice graded film
- **Issue #488** (closed): Consolidate the bilayer product-rule check duplicated between stack_validation and the stack_weibull test
- **Issue #486** (closed): Correct the log-log slope figure in the hydrogen-release high-energy docs
- **Issue #477** (closed): M4: compare the rebuilt four-barrier stacks with the digitised curves of Casperson Fig. 2.4 over 0.5 to 8 V, not with the sentence about 4 V
- **Issue #476** (closed): M2: non-ballistic energy delivered at the anode (energy-loss length), defaulting to ballistic
- **Issue #475** (closed): M2: second read source for the high-energy yield, t_BD(V) comparison and temperature dependence where sourced
- **Issue #473** (closed): M2: hydrogen-release yield over the full energy range of Suñé and Wu Fig. 2, with per-layer branch report
- **Issue #472** (closed): M4: semiconductor electrode — surface potential, accumulation and depletion, and the voltage dropped in the electrode
- **Issue #471** (closed): M4: a band-offset step at an internal interface (interface dipole) as a stack input
- **Issue #470** (closed): M4: hole conduction in the stack conduction solve — valence-band tunnelling and holes injected from the anode
- **Issue #469** (closed): M2: defect-generation yield above 3.5 eV delivered energy, and carrier energy loss in films thicker than the ballistic limit
- **Issue #468** (closed): M8: breakdown of a graded film as one percolating film, with a generation rate that varies with depth
- **Issue #467** (closed): M6/M8: stack breakdown at a signed voltage from the command line — conduction solve feeding the injection-energy law, with electrode offsets, image force and graded layers
- **Issue #466** (closed): [stack_mc]: a negative voltage passes a signed field to laws written for |E| and returns a wrong result with exit 0
- **Issue #463** (closed): Remove private bisections in thermal/damage.rs and recovery.rs: use numerics::roots
- **Issue #460** (closed): M4/M8: repeat the Casperson polarity-slope comparison with the slope convention and Al2O3 barrier asymmetry settled
- **Issue #458** (closed): M4: settle the image-force prefactor default and test the Casperson transport-model explanation (#440 remainder)
- **Issue #457** (closed): Remove four duplicated law_name helpers: Law::heading() already exists
- **Issue #451** (closed): silc.rs: trap-assisted current falls between 3 V and 4 V at fixed trap depth
- **Issue #450** (closed): M4: read Casperson Fig. 2.4 and the trap-path pages, then compare the four-stack ordering
- **Issue #445** (closed): M4: graded layers in the tunnelling barrier profile (#440 part B)
- **Issue #444** (closed): M8: polarity-dependent defect generation driven by the conduction solve (cathode flux, anode energy)
- **Issue #442** (closed): M4: image-force lowering and effective barrier height in the tunnelling profile (#440 part A)
- **Issue #443** (closed): M4/M8: validate polarity dependence against published stack data (Casperson, Verma)
- **Issue #440** (closed): M4: image-force barrier lowering and graded layers in the tunnelling barrier profile
- **Issue #439** (closed): M4/M8: electrode work functions and polarity-dependent defect generation in asymmetric stacks

### 2026-11-10

- **PR #448**: feat: add electrode barrier shifts and built-in field to the conduction profile
- **PR #446**: feat: one rate law per stack layer, with per-layer failing fractions
- **PR #437**: docs: record third bounded data-set search for SiO2 dose model
- **PR #436**: docs: record the bounded data-set search for the SiO2 dose model
- **PR #435**: feat: SiO2 pair-density and hole-survival preset for the dose model
- **PR #434**: feat: dose-to-trap-density model feeding the initial-defect input
- **PR #433**: refactor: single owner for Z_95 and one Wilson cell formatter
- **PR #432**: feat: declared parameter uncertainty for low_tail in the CLI input and summary.json
- **PR #431**: test: use shared ConstantStress::until and FieldRamp fixtures
- **PR #430**: feat: report parameter uncertainty of the low-tail result apart from sampling
- **PR #429**: feat: propagate declared tau and fraction uncertainty into projections and ratings
- **PR #428**: docs: restore run_circuit's doc comment displaced by ReadStack
- **PR #425**: feat: add stress.mode = closed_loop to the CLI
- **PR #423**: fix: truncate closed-loop events at the cut
- **PR #422**: feat: add frenkel.sweep to the Python bindings
- **PR #421**: feat: percolation landing on N conductors and a second DBM path from a first
- **PR #420**: fix: cap RK4 trajectory storage and refuse oversized step counts
- **PR #419**: feat: floating conductor in the lattice stencil and the landing sweep
- **PR #418**: refactor: replace private constant-drive Stress copies with ConstantStress::until
- **PR #417**: refactor: share one Box-Muller standard_normal in rng.rs
- **PR #415**: feat: closed-loop pulsed-stress controller over schedules
- **PR #412**: feat: multilevel-splitting estimate of breakdown within k defects
- **PR #411**: feat: couple the capacitive source to the spot growth law
- **PR #409**: feat: add first-order parameter-uncertainty propagation with sampling/parameter split
- **PR #408**: feat: run population draws through a layered stack
- **PR #401**: docs: re-point crossed-strips Jackson citation to fieldmap.rs
- **PR #400**: feat: start integrator samples from a seeded defect population
- **PR #397**: feat(compliance): ensemble resistance quantiles, regime fractions and spot I-V read-out
- **PR #395**: feat: add two-mode Weibull mixture fit with per-mode area scaling
- **PR #394**: feat: schedule repeats, per-segment temperature and failure by segment
- **PR #393**: feat: three-conductor landing statistics for DBM growth
- **PR #392**: feat: add 3-D crossed-strip field map with edge and corner regions
- **PR #391**: feat: per-sample population variation and extrinsic sub-population
- **PR #389**: feat: add driven-line network model with shunts and largest-N search
- **PR #388**: feat: analytic low-percentile failure probability with profile interval and regime warnings
- **PR #387**: thermal: add threshold radius of a heat pulse on the spatial heat field
- **PR #386**: docs: record that no gate-oxide post-breakdown resistance magnitude or spread could be read
- **PR #385**: feat: add lateral and vertical gap geometries with length scaling and spacing roughness
- **PR #384**: feat: add capacitive energy-limited stress source with RC/RLC discharge
- **PR #383**: feat: add frenkel-cli sweep driver with manifests, resume and replay
- **PR #382**: feat: floating-conductor report, resistive-tie transient and closed-form capacitance checks
- **PR #381**: feat: lifetime projection to use conditions with spread across candidate rate laws
- **PR #380**: feat: add [circuit] CLI section reporting final spot resistance and regime
- **PR #379**: docs: stored-energy dependence of breakdown hardness has direction but no open magnitude
- **PR #378**: feat: add read-bias resistance helper and R_read table for leakage states
- **PR #377**: test: lateral reach of the heating of one conducting spot (M5)
- **PR #376**: docs: record deposited-film breakdown-time source search and stop-rule outcome
- **PR #375**: docs: record SiO2 breakdown-time source search and stop-rule outcome
- **PR #340**: docs: measure the M10 percolation slope on a dedicated instance
- **PR #335**: perf: prefetch sparse node-map buckets in the percolation detector on large lattices
- **Issue #441** (closed): M4: per-electrode work function and built-in field in the conduction profile
- **Issue #438** (closed): M8: per-layer defect-generation law and parameters in a layered stack; wire materials.rs into the stack models
- **Issue #427** (closed): Consolidate duplicated Z_95 constant and Wilson cell formatters
- **Issue #426** (closed): Restore run_circuit's doc comment displaced by ReadStack (cli)
- **Issue #424** (closed): Replace test-local Until and FieldRamp Stress copies with shared fixtures
- **Issue #416** (closed): closed_loop: LoopOutcome::events keeps events after an in-pulse cut
- **Issue #414** (closed): CLI keys for the closed-loop pulsed stress
- **Issue #413** (closed): stress_capaciti* test reached 56 GB resident and triggered a host-wide OOM kill on a fleet worker
- **Issue #410** (closed): Dedupe the Box-Muller normal draw: one standard_normal in rng.rs
- **Issue #407** (closed): Consolidate constant-drive Stress copies (LayerStress, Constant, Short) onto ConstantStress
- **Issue #406** (closed): feat: CLI input and summary.json fields for declared parameter uncertainty and alternatives
- **Issue #405** (closed): feat: parameter-uncertainty contribution to lifetime projection and voltage rating, with sensitivity table
- **Issue #404** (closed): feat: parameter-uncertainty contribution to the low-tail failure probability, with coverage on synthetic data
- **Issue #403** (closed): feat: parameter-uncertainty propagation primitive (sampling vs parameter split) with power-law ratio check
- **Issue #402** (closed): Propagate parameter uncertainty into ratios, low-tail probabilities and projections, separately from sampling uncertainty
- **Issue #399** (closed): Radiation dose to trap density, leakage and breakdown shift (SiO2 first)
- **Issue #398** (closed): Pre-existing and radiation-induced defects as a starting condition: dose to trap density, leakage and breakdown shift
- **Issue #396** (closed): Provenance row for crossed strips cites a Jackson exponent the module does not quote
- **Issue #390** (closed): M8: run a sample population through a layered stack
- **Issue #373** (closed): M3/M8: lateral and vertical gap geometry — length scaling and spacing variation
- **Issue #371** (closed): M5: coupled discharge through the evolving spot, delivered energy, and composition with the current limit
- **Issue #370** (closed): M6: Python binding for the sweep driver (frenkel.sweep)
- **Issue #369** (closed): M5: capacitive stress source (C, series R and L, optional recharge) with RC/RLC discharge and energy balance
- **Issue #368** (closed): M7: landing statistics for the percolation model, and a second path after a first
- **Issue #367** (closed): M11: separate intrinsic and extrinsic Weibull modes in a bimodal population, with per-mode area scaling
- **Issue #366** (closed): M5 research: stored-energy dependence of post-breakdown resistance (read sources)
- **Issue #365** (closed): M7: floating third conductor in the path-landing statistics (after #354)
- **Issue #364** (closed): M6: sweep driver with per-run manifests, resume and a collected results table
- **Issue #363** (closed): M1/M8: sample-to-sample variation and an extrinsic early-failure population
- **Issue #362** (closed): M11: lifetime projection at use conditions, with the spread across rate laws the data cannot reject
- **Issue #361** (closed): M9: closed-loop stress — pulse, measure, stop or step, with optional in-pulse termination
- **Issue #358** (closed): M8/M11: calibrated time to breakdown and breakdown field for thin deposited HfO2, Al2O3 and SiN (2–10 nm)
- **Issue #357** (closed): M5: energy-limited stress source — a charged capacitance discharging through the new path
- **Issue #356** (closed): M5: lateral extent of breakdown damage against delivered energy — temperature field, conducting core and altered region
- **Issue #355** (closed): M7: path growth with a third conductor — probability the completed path lands on it, against geometry and potential
- **Issue #354** (closed): M3/M7: floating conductors in field maps — potential from charge neutrality, and a conductor tied through a finite resistance
- **Issue #353** (closed): M1/M10: multilevel-splitting estimator for low-percentile percolation failure, deterministic across threads
- **Issue #352** (closed): M1/M11: analytic low-percentile failure probability from a Weibull fit with area scaling, interval and regime warnings
- **Issue #351** (closed): M5: resistance quantiles and soft/hard probability over an ensemble, plus broken-spot I-V read-out
- **Issue #350** (closed): M5/M6: [circuit] CLI section (series resistance / compliance) reporting final spot resistance and regime
- **Issue #349** (closed): M5: lateral reach of heating around a conducting breakdown spot (split from #345)
- **Issue #348** (closed): M5 research: gate-oxide post-breakdown resistance against limiting current, magnitude and spread
- **Issue #347** (closed): M3: 3-D field map for two crossed strip conductors over a thin film — edge and corner enhancement, fully and partly stressed
- **Issue #346** (closed): M4: external network for the stress — shared driven line with leaking and broken-down shunt elements
- **Issue #341** (closed): M9: piecewise-constant stress schedules with damage carried across segments
- **Issue #334** (closed): M10: safe prefetch via the branches crate, landing the #332 sparse-map prefetch in the library detector

### 2026-11-09

- **PR #339**: refactor: share Step, FieldFeedback and FieldRamp stress fixtures
- **Issue #338** (closed): Consolidate duplicated Stress test fixtures (FieldFeedback/Rising, Ramp, Step) onto integrator_validation

### 2026-11-08

- **PR #337**: refactor: move binned selection into integrator/binned.rs
- **PR #336**: test: replace eleven local tolerance helpers with testing::within_ref and rel_err
- **PR #332**: m10: neighbour prefetch on the sparse node map, measured (#317)
- **PR #330**: refactor: build the field power-law test stubs from TestLaw
- **PR #329**: refactor: define unit labels once in parameter::unit
- **PR #328**: refactor: add Parameter::assumed, drop six duplicated helpers
- **PR #327**: refactor: build every cubic test lattice through testing::lattice_with
- **PR #323**: docs: measure detector layout and order variants for the percolation slope
- **PR #322**: docs: update roadmap status table and M6/M9/M10 status text
- **PR #321**: docs: record the #265 stop on the Nelson statistics-only check (M11 clause c)
- **PR #315**: refactor: reuse TestLaw for thermal test rate-law stubs
- **PR #313**: refactor: reuse integrator_validation fixtures in m10 examples and thermal tests
- **PR #312**: refactor: share one embedded report block writer and reader in frenkel::testing
- **PR #309**: refactor: share bracket expansion and inf saturation in numerics::roots
- **PR #308**: test: share one thermochemical() fixture across integrator tests
- **PR #307**: refactor: rating reuses the integrator's quadrature order and panel count
- **PR #306**: test: share one field power-law stub across stack and fieldmap tests
- **PR #305**: refactor: consolidate SplitMix64 finalizer into rng::mix64
- **PR #304**: docs: say Wang 2022 Al2O3 permittivity range overlaps the stored range
- **PR #302**: feat: add M8 stack rows to the validation report
- **PR #301**: feat: add M9 pulsed-stress rows to the validation report
- **PR #299**: feat: add M10 integrator rows to the validation report
- **PR #297**: docs: mark Schwarz 1978 read and note censored-data n is an assumption
- **PR #295**: feat: add M2 rating and M11 coverage rows to the validation report
- **PR #294**: feat: add M3, M4 and M5 rows to the validation report
- **PR #290**: feat: add HfO2, Al2O3 and SiN material sets with per-value citations
- **PR #288**: docs: add M9 design note on trapped-charge feedback on the local field
- **PR #287**: feat: ship Chen 1986 hole-generation field coefficient H with validity range
- **PR #282**: feat: add frenkel-py pyo3 bindings and run_text_threads
- **PR #278**: docs: state that the M9(c) off-time effect is the duty factor, recovery itself is negative
- **PR #277**: refactor: share one sample mean and standard error helper in stats::summary
- **PR #275**: Draw percolation threshold example from frenkel::rng
- **PR #274**: Use numerics::line_fit in the conduction and stack-Weibull tests
- **PR #273**: refactor: share one softplus and one Quantity::symbol
- **PR #272**: Share the M10 example inputs and helpers in one module
- **PR #271**: Add frenkel-cli validate and a validation report registry
- **PR #270**: docs: state binned-selection acceptance floor and termination limits
- **PR #269**: Record TDDB failure-time dataset search; none found, name Nelson fallback
- **PR #268**: Add metastable-defect recovery model for pulsed and bipolar stress
- **PR #267**: Measure percolation cost per defect by part; dense node array does not fix slope
- **PR #266**: Add M11 λ_ref calibration design note and synthetic-data prototype
- **PR #256**: M10: opt-in binned selection for state-dependent per-cell hazards, measured (#243)
- **PR #251**: feat: run pulsed stress and the layered-stack Monte Carlo from TOML
- **PR #250**: feat: stress-dependent censored Weibull fit and AIC/BIC selection among the M2 laws
- **PR #249**: perf: account for per-array peak memory; borrow the temperature field in per-cell hazards
- **PR #248**: feat: add McPherson 2023 frequency term to pulsed stress
- **PR #247**: test: interlayer weakening moves stack breakdown into the interlayer
- **PR #245**: docs: show Type II n=30 coverage shortfall is sampling noise
- **PR #244**: docs: decide M10 event selection and trace which rate laws factorise
- **PR #242**: roadmap: refresh status after the first M6–M11 slices
- **Issue #333** (closed): Split integrator.rs: move binned selection into its own submodule
- **Issue #331** (closed): Consolidate 11 local test 'close' helpers into testing::within_ref
- **Issue #325** (closed): Consolidate six duplicated assumed() Parameter helpers into Parameter::assumed
- **Issue #324** (closed): Consolidate duplicated unit-label constants (ENERGY_UNIT x4, two different CONDUCTIVITY_UNITs)
- **Issue #320** (closed): Consolidate seven duplicated Lattice cube builders in src and examples onto one lattice_with
- **Issue #319** (closed): Roadmap: refresh the status table and record the 2026-11-08 operator rulings (M6, M9, M10)
- **Issue #316** (closed): Consolidate three duplicate field power-law GenerationRate stubs onto TestLaw
- **Issue #314** (closed): Remove duplicated thermal test rate-law stubs: Peaked, Sandwiched, Undeclared reimplement TestLaw
- **Issue #311** (closed): Consolidate duplicated embedded-report-block helpers (3 tests, 3 examples) into frenkel::testing
- **Issue #310** (closed): Remove duplicated M10 fixtures (hot_spot, thermochemical law, constants) from m10_common and integrator_thermal test
- **Issue #303** (closed): docs: Al2O3 provenance row says Wang 2022 permittivity is inside the stored range, but 7.9 is below 8
- **Issue #300** (closed): Remove duplicated test rate-law stubs: three copies of the field power-law stub, two of the 2(E/1e9)^n stub
- **Issue #298** (closed): M6: validation report rows for M8 (stack)
- **Issue #296** (closed): Consolidate four identical thermochemical() test fixtures into the shared common module
- **Issue #293** (closed): M6: validation report rows for M11 (rating and coverage)
- **Issue #292** (closed): M6: validation report rows for M10 (integrator)
- **Issue #291** (closed): M6: validation report rows for M9 (pulsed stress)
- **Issue #286** (closed): Consolidate duplicate bracket-expansion loops into numerics::roots
- **Issue #285** (closed): M9: design note on trapped-charge feedback on the local field, and whether it bends low-voltage field acceleration
- **Issue #284** (closed): M2: anchor the 1/E law to Chen, Holland & Hu 1986 (EDL-7, 164), a read source for the 1/E field coefficient
- **Issue #283** (closed): M8: material parameter sets for HfO2, Al2O3 and SiN from read sources (clause b)
- **Issue #281** (closed): M6: Python bindings (frenkel-py crate via pyo3 + maturin)
- **Issue #280** (closed): Dedupe composite Gauss-Legendre configuration: rating.rs repeats integrator.rs
- **Issue #279** (closed): Consolidate duplicate SplitMix64 finalizer (stack::mix64, recovery::mix) into rng.rs
- **Issue #276** (closed): Roadmap M9(c) status line: say the off-time lengthening is the duty factor, not recovery
- **Issue #265** (closed): M11: calibrated λ_ref as a sourced Parameter for the #264 dataset (clause c)
- **Issue #264** (closed): M11: provenance-listed TDDB dataset with times, and a calibrated λ_ref for it (clause c)
- **Issue #263** (closed): M6: extend the validation report to M3, M4, M5, M8, M9, M10, M11 checks
- **Issue #262** (closed): M6: validation report generator (frenkel-cli validate)
- **Issue #261** (closed): M11: design note for Bayesian calibration of λ_ref with a surrogate (clause c)
- **Issue #260** (closed): M10: separate the percolation sweep's per-defect cost growth (clause a: slope 1.22 against defects)
- **Issue #259** (closed): M9: recovery of metastable defects from McPherson 2023 Eqs. (10)–(11), with off-time and bipolar direction check (clause c)
- **Issue #258** (closed): Read Schwarz 1978 and mark it [read] in data-provenance and model_selection docs
- **Issue #257** (closed): M10 binned selection: no guard for a zero-rate or vanishing-acceptance bin
- **Issue #255** (closed): Use numerics::line_fit in the two tests that keep private least-squares copies
- **Issue #254** (closed): Remove local SplitMix generator in m10_percolation_sweep: use frenkel::rng
- **Issue #253** (closed): Dedupe the shared helpers across the three M10 examples
- **Issue #252** (closed): Consolidate duplicated softplus and Quantity symbol helpers
- **Issue #246** (closed): Consolidate seven copies of sample mean and standard error into one stats helper
- **Issue #243** (closed): M10: prototype and measure the event-selection method chosen in docs/design/m10-events.md (follows #238)
- **Issue #241** (closed): M6: CLI sections for pulsed stress (M9) and the layered-stack Monte Carlo (M8)
- **Issue #240** (closed): M8: interlayer-weakening check (clause c): a weaker interlayer moves the breakdown spot into it
- **Issue #239** (closed): M10: measure which arrays dominate memory at the design size
- **Issue #238** (closed): M10: design note for the state-dependent per-cell hazards path (factorisation table and method decision)
- **Issue #237** (closed): M11: Type II small-sample coverage failure at n = 30 (η bound 0.917)
- **Issue #236** (closed): M11: model selection between the M2 rate laws by AIC/BIC on synthetic data (clause b)
- **Issue #235** (closed): M9: McPherson 2023 frequency term, reproducing Fig. 19 slopes (clause b)

### 2026-11-07

- **PR #234**: docs: update M10 baseline report and roadmap status after #225
- **PR #232**: test: share lattice, p and result_bits fixtures across integration tests
- **PR #231**: refactor: drop gyration_radii in favour of squared_radii
- **PR #230**: ci: check advisories in deny job with two dated ignores
- **PR #226**: M6: CLI v1 slice 2, integrator and 1-D stack sections
- **PR #225**: bench: M10 cost examples and measured baseline at 4.7e7 cells
- **PR #224**: feat: add unipolar pulsed stress with exact edges and duty-cycle check
- **PR #223**: feat: add Weibull bound coverage study for censored samples
- **PR #222**: integrator: cap cumulative probes at Γ = 1e3 so steep ramps are not refused
- **PR #221**: roadmap: M9 cites McPherson 2023 as [read]; #209 review nits
- **PR #220**: cli: add frenkel-cli run with versioned TOML input and JSON/CSV output
- **PR #219**: feat: add weakest-link Monte Carlo for layered stacks
- **PR #218**: test: check breakdown localises at the enhanced-field edge by the predicted share
- **PR #209**: roadmap: status audit, M6 in parallel, new milestones M8–M11
- **PR #208**: test: cover field maps with Joule feedback and the state-dependent refresh
- **PR #206**: integrator: closed-form Γ checked against the shared clock, weighted next-reaction determinism test (#177)
- **PR #205**: test: share relative-tolerance helpers through frenkel::testing
- **PR #204**: thermal: refresh temperatures and rates on a Joule power-change threshold
- **PR #203**: docs: keep centre/face conventions in finite channel mode, record decision
- **PR #202**: kinetics: gate the early-exit bound on a law's temperature-monotonicity declaration
- **PR #201**: docs: record typeset Eq. (3) check of the growth law as done, no difference
- **PR #199**: rating: reuse ScheduledStress::bias for quadrature damage, drop private Piece reduction
- **PR #198**: test: share rel, p, lattice and flatten fixtures through tests/common
- **PR #197**: refactor: move the least-squares line fit into numerics and drop two private copies
- **PR #195**: docs: screen a bond-counting growth weight and record the lattice-reference search for M7
- **PR #193**: M7: explain the DBM fractal-dimension excess; restate the dimension criterion (#188)
- **PR #191**: test: optimise test profile, tighten SE guard, report grown length in RunTooShort
- **PR #189**: M7: Monte Carlo statistics, determinism and validation of DBM growth
- **PR #186**: DBM growth slice 2: finite channel conductivity, path resistance, charge and energy stops (#178)
- **PR #185**: integrator: lagged-refresh per-cell hazards for a state-dependent stress
- **PR #182**: integrator: per-cell field weights and one rates-from-drives helper (#174)
- **PR #181**: M2: per-cell time change for a ramp under a non-uniform temperature (#173)
- **PR #179**: feat(dbm): DBM growth run with an ideal-conductor path (M7 slice 1)
- **PR #176**: docs: say no computed number in the M2 report comes from either paper
- **PR #175**: fieldmap: run the solve on a one-thread pool so field_map is bit-identical across threads
- **PR #171**: Per-cell temperature in the rate laws and the integrator (#66)
- **PR #170**: fieldmap: N driven or floating conductors (#57)
- **PR #169**: fieldmap::conducting: a broken path of finite conductivity (#58)
- **PR #165**: kinetics: read McPherson and Mogul 1998 in full, cite E-model validity (#96)
- **PR #163**: refactor(growth): reuse thermal finite/positive/non-negative checks
- **PR #161**: refactor(numerics): share composite-quadrature panel edges
- **PR #159**: Bump Repo Skills 0.25.8 -> 0.25.10
- **PR #158**: fix: let a NaN time propagate through Piece::local
- **PR #156**: M2: voltage rating for a bounded stress budget (#71)
- **PR #155**: feat(schedule): open-ended last segment for bias schedules (#145)
- **PR #154**: fix: check validity at the left limit of each breakpoint (#141)
- **PR #153**: refactor: share one parallel sample runner and limit error in rng
- **PR #151**: refactor: share one Parameter unit check and UnitMismatch error
- **PR #150**: fix: stop the stack bisection on a tolerance relative to the root
- **PR #149**: feat(conduction): net TAT current with the electrode occupation factor (#131)
- **PR #147**: M5: verification against published trends and provenance audit (#33)
- **PR #144**: M5: compliance stop criterion and final spot resistance on M4's circuit
- **PR #143**: docs: record polarity checks for the power-law and E-model rate laws
- **PR #142**: M2: per-conductor bias schedules (piecewise pulse trains)
- **PR #138**: feat(stress): constant-current stress mode via the stack solve (#45)
- **PR #137**: Share one per-segment WKB integral between DT and TAT (#122)
- **PR #125**: M1: validate the percolation core against the column model and measured β
- **PR #110**: M3: two-electrode field map on the lattice, coupled to GenerationRate
- **Issue #233** (closed): M10 baseline report: stale roadmap line, #206 provenance, optional memory guard
- **Issue #229** (closed): Finish moving duplicated test fixtures (lattice, assumed, bits) into tests/common
- **Issue #228** (closed): deny: unmaintained bincode and paste reach the tree through the geode-core/burn pin
- **Issue #227** (closed): Remove gyration_radii: duplicate of squared_radii in dbm_stats
- **Issue #217** (closed): integrator: cumulative probe past the variate scale can refuse a correct closed form at extreme fields
- **Issue #216** (closed): M6: CLI v1 slice 2, integrator and 1-D stack sections of the TOML input
- **Issue #215** (closed): M11: coverage study for censored Weibull MLE confidence bounds on synthetic data
- **Issue #214** (closed): M10: benchmark suite and measured baseline at the design lattice size (~4.7e7 cells)
- **Issue #213** (closed): M9: unipolar pulsed stress, duty-cycle check against McPherson 2023 Eq. 20
- **Issue #212** (closed): M8: design note and bilayer (interlayer + high-k) percolation with the closed-form Weibull check
- **Issue #211** (closed): M6: CLI v1, versioned TOML input and JSON/CSV output for percolation, Weibull and the kinetic integrator
- **Issue #210** (closed): M3: Monte Carlo shows breakdown shifting toward an enhanced-field edge
- **Issue #207** (closed): integrator tests: Joule feedback and lagged refresh combined with a per-cell field map
- **Issue #200** (closed): Consolidate ~21 duplicated relative-tolerance test helpers into frenkel::testing
- **Issue #194** (closed): Consolidate three private least-squares slope copies into numerics
- **Issue #192** (closed): M7: discriminating finite-size test of the DBM fractal dimension (follow-up to #188)
- **Issue #188** (closed): M7: resolve the DBM fractal-dimension excess (D = 1.752 ± 0.010 vs 2-D DLA 1.712)
- **Issue #187** (closed): M7: reconcile the finite-channel large-ratio limit with the ideal-path convention in dbm
- **Issue #184** (closed): Remove rating.rs private Piece/Shape bias reduction: reuse ScheduledStress
- **Issue #183** (closed): M2: make the per-cell early-exit bound opt-in through a GenerationRate declaration
- **Issue #180** (closed): M2: lagged per-cell rate refresh for a state-dependent stress under a non-uniform temperature (General laws)
- **Issue #178** (closed): M7: DBM growth slice 2: finite channel conductivity, path resistance, energy and charge stops
- **Issue #177** (closed): Integrator per-cell temperature: allocation-free weights, closed-form Γ reference check, next-reaction determinism test
- **Issue #174** (closed): M3/M2: per-cell field weights in the integrator, combined with the temperature weight
- **Issue #173** (closed): M2: per-cell time change for ramps and lagged update for state-dependent stress under a non-uniform temperature (General laws)
- **Issue #172** (closed): M5: Joule-power feedback from defects into the temperature field and the rate weights
- **Issue #168** (closed): M2 comparison report: 'no number comes from either paper' contradicts the quoted 7.2 e·Å
- **Issue #167** (closed): field_map is not bit-identical across thread counts on larger meshes
- **Issue #166** (closed): fieldmap: build field_map's mesh with fieldmap::mesh::LatticeMesh
- **Issue #164** (closed): Consolidate duplicated test fixtures (rel, p, lattice, flatten) into a shared tests/common module
- **Issue #162** (closed): Consolidate duplicated finite/positive/non_negative input checks and error variants (thermal, growth)
- **Issue #160** (closed): Consolidate four copies of the composite Gauss–Legendre panel loop into numerics
- **Issue #157** (closed): M2: Piece::local maps a NaN time to f64::MAX instead of propagating NaN
- **Issue #152** (closed): Consolidate duplicated parallel sample runner and TooManySamples error (percolation, integrator)
- **Issue #148** (closed): M4: stack current-driven solve reports NoRoot for very small roots (absolute V_c tolerance)
- **Issue #146** (closed): Consolidate duplicated Parameter unit-check helpers and WrongUnit error variants
- **Issue #145** (closed): M2: allow an open-ended last segment in bias schedules
- **Issue #141** (closed): Integrator: check validity at the left limit of a stress breakpoint
- **Issue #140** (closed): M2: settle the polarity convention of the rate laws under bipolar stress
- **Issue #131** (closed): M4: TAT channel is non-zero as V -> 0 and not monotone at low bias (no supply factor)
- **Issue #122** (closed): M4: one shared per-segment WKB integral for the DT and TAT channels
- **Issue #119** (closed): M5: typeset check of Palumbo et al. 2014 Eq. (3), fit parameters and Table I
- **Issue #96** (closed): M2: read McPherson & Mogul 1998 full text; copy E-model validity ranges and equation numbers
- **Issue #71** (closed): M2: Voltage rating for a short or scheduled stress budget at a given area and failure fraction
- **Issue #66** (closed): M5/M2: Cell-by-cell temperature from the heat field in the generation-rate laws
- **Issue #65** (closed): M3: Take geode-fem by pinned reference; two-electrode field map and cell-averaged generation coupling
- **Issue #63** (closed): M7: DBM growth engine with stopping criteria and run records
- **Issue #61** (closed): M2: Per-conductor bias schedules (piecewise pulse trains)
- **Issue #59** (closed): New milestone proposal: field-driven spatial growth of the breakdown path
- **Issue #58** (closed): M3/M4: Partly broken region as a finite-conductivity conductor in the field solve
- **Issue #57** (closed): M3: Multi-electrode bias and floating conductors in the field map
- **Issue #45** (closed): M4: constant-current stress mode on the stack I–V solve
- **Issue #33** (closed): M5: Verification against published trends and provenance rows
- **Issue #32** (closed): M5: Coupling to M4 conduction: spot power in, spot size out
- **Issue #24** (closed): M5: Compliance circuit and final spot resistance
- **Issue #7** (closed): M1: Validate the percolation core against the analytic cell-based model

### 2026-11-06

- **PR #139**: M2: model comparison and extrapolation report
- **PR #136**: test: key provenance-table guard on Name alone
- **PR #135**: docs: record closed-access outcome for McPherson and Mogul (1998)
- **PR #134**: docs: derive TAT net current with an electrode occupation factor
- **PR #133**: M2: constant-voltage and voltage-ramp stress modes
- **PR #132**: M4: stack I-V before, during and after breakdown
- **PR #130**: fix: tolerate rounding of n*a0 at the oxide-thickness limits
- **PR #129**: docs: state that the rng stream key has no purpose field
- **PR #124**: feat(thermal): add slow_transient validity check and correct design note
- **PR #123**: fix: validate stack solution and thickness in PotentialProfile::new
- **PR #121**: Power law: caller-supplied activation energy
- **PR #120**: chore: union-merge CHANGELOG and provenance table to ease append-only conflicts
- **PR #118**: M2: time integrator for t_BD and Q_BD
- **PR #117**: docs: state polarity condition for |V| and mark author reasoning in hydrogen-release note
- **PR #116**: fix: cap lattice at u32::MAX - 1 cells so detector node ids fit u32
- **PR #115**: feat: add OneOverE::try_new and share one InvalidParameter across rate laws
- **PR #113**: docs: correct a0 citation marks and soften Wu 2002 T_int claim
- **PR #112**: docs: record closed-access outcome for the 1/E paper in note section 2.2
- **PR #111**: M4: trap-assisted tunnelling (SILC) through generated defects
- **PR #109**: M4: quantum point contact and Qpc/Ohmic branch for the broken spot
- **PR #108**: M5: progressive growth law, regime rule and shared RK4 stepper
- **PR #100**: M5: spatially resolved temperature on the cell lattice
- **PR #99**: docs: add provenance row for conduction.rs example barriers and masses
- **PR #97**: M4: Fowler-Nordheim, direct tunnelling and Poole-Frenkel mechanisms
- **PR #94**: M2: power-law voltage acceleration
- **PR #93**: docs(m4): state cathode-origin coordinate against PotentialProfile z
- **PR #92**: M2: hydrogen-release law (Suñé and Wu 2004)
- **PR #91**: M2: thermochemical E model as a GenerationRate
- **PR #90**: M2: 1/E (anode hole injection) model as a GenerationRate
- **PR #89**: M1: cell lattice, defect generation and percolation detection
- **PR #87**: M5: spot thermal model, lumped resistance with exact transient
- **PR #86**: M4: conduction interface (layer data, potential profile, ColumnDefect, trait)
- **PR #85**: M1: Literature note: measured Weibull slope against oxide thickness
- **PR #84**: M2: generation-rate trait, Drive, DriveKind and Validity
- **PR #83**: M1: Weibull statistics: MLE fit, profile-likelihood bounds, plot CSV, area scaling
- **PR #82**: M0: parameter type with provenance, constants block, architecture and provenance docs
- **PR #81**: ci: fail clean-room job on committed COMSOL export headers
- **PR #79**: feat: add 1-D multilayer stack field solver with interface sheet charge
- **PR #78**: feat: add keyed random streams over pinned lindhard rng and a thread-count determinism helper
- **PR #77**: docs: replace design-note issue tables with tracker pointers
- **PR #76**: build: replace placeholder package.json with a cargo build gate
- **PR #75**: feat: add shared Gauss-Legendre quadrature and bisection root finder
- **PR #17**: feat: add Cargo workspace, CI gates and clean-room notice check
- **Issue #128** (closed): kinetics: Validity thickness check rejects t_ox = 3 * 1e-9 (3.0000000000000004e-9) against an inclusive 3 nm bound
- **Issue #127** (closed): rng: document (or domain-separate) the shared (seed, sample, cell) stream key used by DefectOrder and integrator::variate
- **Issue #126** (closed): Provenance table guard misses a union of two Value edits to the same row
- **Issue #114** (closed): Reduce append-only merge conflicts in CHANGELOG.md and docs/data-provenance.md
- **Issue #107** (closed): M2: power-law acceleration: E_a = 1.0 eV is a built-in assumed placeholder
- **Issue #106** (closed): M1: percolation detector node ids overflow u32 for a lattice of u32::MAX cells
- **Issue #105** (closed): M4: PotentialProfile::new: check per-layer drops and report bad thickness distinctly
- **Issue #104** (closed): M2: hydrogen-release law docs: state the polarity condition and mark the author's own reasoning
- **Issue #103** (closed): Kinetics: settle one constructor convention for rate laws; avoid per-call allocation in Validity::check
- **Issue #102** (closed): M5: spot thermal model: report bath-radius sensitivity and flag the slow-transient validity limit
- **Issue #101** (closed): Docs: correct two statements in the Weibull-thickness literature note
- **Issue #98** (closed): M4: provenance row for the illustrative values in the conduction.rs unit tests
- **Issue #95** (closed): M2: 1/E law: enter Chen, Holland and Hu (1985) field limit, thickness range and temperature term from the full text
- **Issue #88** (closed): M4: state the cathode-origin coordinate of the mechanism formulas against PotentialProfile's z (z = 0 at the biased electrode)
- **Issue #80** (closed): Clean-room CI: also fail on committed third-party simulator output
- **Issue #60** (closed): M5: Spatially resolved temperature around a heated path, feeding local generation
- **Issue #53** (closed): Remove hand-copied issue tables from M2/M4/M5 design notes: they duplicate the tracker and have drifted
- **Issue #49** (closed): Shared numerics: fixed-order Gauss–Legendre rule and bracketed root finder
- **Issue #38** (closed): Replace placeholder package.json check scripts with a cargo build gate
- **Issue #34** (closed): M3: 1-D multilayer stack field solver (analytic)
- **Issue #31** (closed): M2: model comparison and extrapolation report
- **Issue #30** (closed): M2: stress modes (constant voltage, ramp)
- **Issue #29** (closed): M2: time integration (next-reaction KMC with time change)
- **Issue #28** (closed): M2: hydrogen-release model
- **Issue #27** (closed): M5: Progressive growth law and regime criterion
- **Issue #26** (closed): M2: power-law voltage acceleration
- **Issue #25** (closed): M2: 1/E (anode hole injection) model
- **Issue #23** (closed): M2: thermochemical E model
- **Issue #22** (closed): M2: generation-rate trait and drive type
- **Issue #21** (closed): M5: Spot thermal model: lumped thermal resistance with radial steady-state closed form
- **Issue #18** (closed): M4: Stack I–V before, during and after breakdown
- **Issue #16** (closed): M4: Post-breakdown conduction: quantum point contact model and regime selector
- **Issue #15** (closed): M4: Trap-assisted tunnelling through generated defects (SILC)
- **Issue #14** (closed): M4: Pre-breakdown mechanisms: Fowler–Nordheim, direct tunnelling, Poole–Frenkel
- **Issue #13** (closed): M4: Conduction interface, stack description and numerical helpers
- **Issue #8** (closed): M1: Literature note: measured Weibull slope against oxide thickness
- **Issue #6** (closed): M1: Weibull statistics: MLE fit, confidence bounds and area scaling
- **Issue #5** (closed): M1: Cell lattice, defect generation and percolation detection
- **Issue #4** (closed): M0: Parameter type with provenance, and the provenance and architecture docs
- **Issue #3** (closed): M0: Counter-based random streams from lindhard by pinned reference
- **Issue #2** (closed): M0: Cargo workspace, CI and clean-room gate

### 2026-11-05

- **PR #74**: docs: assign ∇·(c∇u) solves to one owner in the M7 growth note
- **PR #73**: docs: point M7 randomness at the single M0 keying wrapper
- **PR #70**: docs: mark DBM formula unchecked, name lindhard uniform, reword refold note
- **PR #67**: docs: add M7 field-driven growth design note and roadmap milestone
- **PR #56**: docs: single-source sibling-engine pins in the Tier A table
- **PR #55**: docs: unify citation marks into one legend in CONTRIBUTING
- **PR #51**: docs: decide constants come from lindhard via one M0 module
- **PR #50**: docs: name one owner (#49) for the shared quadrature and root finder across M2, M4, M5
- **PR #48**: docs: assign soft/hard regime to M5 and the series circuit to M4
- **PR #47**: docs: defer M2 constant-current stress to M4 to avoid a second FN inversion
- **PR #46**: docs: make M3 own the stack layer type and field solve, M4 reuse them
- **PR #43**: docs: re-derive M4 conduction equations, correct PF halving, settle QPC sinh question
- **PR #36**: docs: M3 field-solver fitness note with gap list and 1-D stack spec
- **PR #35**: docs: add M5 electro-thermal damage design note
- **PR #20**: docs: add M2 design note for defect-generation kinetics
- **PR #19**: docs: add M4 conduction design note
- **PR #1**: chore(loom): Install Loom 0.19.1265
- **Issue #72** (closed): Reconcile M7's stream-index packing with the single M0 keying wrapper (#3)
- **Issue #69** (closed): Resolve duplicate design: ∇·(c∇u) solves in M7 stencil solver vs #58 conducting-path solve vs #60 heat solve
- **Issue #68** (closed): docs: mark the DBM probability form and confirm lindhard::rng::uniform in the M7 note
- **Issue #62** (closed): M7: Design note and roadmap entry: field-driven growth of the breakdown path
- **Issue #54** (closed): Consolidate citation-verification marks: three design notes use three vocabularies
- **Issue #52** (closed): Consolidate sibling-engine pins and surveys: M4 and M5 pin different commits of the same engines
- **Issue #44** (closed): Resolve duplicate design: physical constants (k_B, q, ħ) across M2, M4 and M5
- **Issue #42** (closed): Resolve duplicate design: fixed-order quadrature in M2 #30 vs the M4 #13 numerics
- **Issue #41** (closed): Resolve duplicate design: soft/hard regime rule and series-resistance circuit in M4 #16/#18 vs M5 #24/#27
- **Issue #40** (closed): Resolve duplicate design: layer type and per-layer field in M4 #13 vs M3 #34
- **Issue #39** (closed): Resolve duplicate design: M2 CC stress mode's static Fowler–Nordheim inversion vs M4 #14/#18
- **Issue #37** (closed): M4: verify the citations in docs/design/m4-conduction.md against the papers
- **Issue #12** (closed): M5: Design note: electro-thermal damage and progressive breakdown
- **Issue #11** (closed): M4: Design note: pre- and post-breakdown conduction models
- **Issue #10** (closed): M3: Fitness check of geode-fem for electrostatic field maps
- **Issue #9** (closed): M2: Design note: defect-generation rate laws and time integration

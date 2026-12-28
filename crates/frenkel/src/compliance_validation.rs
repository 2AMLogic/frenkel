//! The M5 compliance magnitude case: the Fig. 6 table of Linder et al. 2001
//! (issue #851; report `docs/validation/m5-linder2001.md`).
//!
//! What is compared: the post-breakdown gate leakage of a `1.7 nm` NFET read
//! at `1.2 V`, for spots grown under transistor-limited stress at `3.4 V`
//! through a series PFET, at the five effective limits of the table (the
//! PFET drive current at `V_D = 2.5 V`): `10 µA`, `65 µA`, `130 µA`,
//! `0.95 mA` and `30 mA`. The measured `10 %–90 %` ranges are [`LIMITS`]
//! (B. P. Linder, D. J. Frank, J. H. Stathis and S. A. Cohen, "Transistor-
//! limited constant voltage stress of gate dielectrics", Symp. VLSI Technology,
//! Dig. Tech. Papers 2001, 93–94, doi:10.1109/VLSIT.2001.934965, Fig. 6 table,
//! p. 94, **\[read\]** in #683; transcribed in
//! `docs/literature/m5-compliance-trend.md`).
//!
//! # How the model represents the limiter and the read-out
//!
//! Nothing in the model changes: this module composes [`crate::growth`],
//! [`crate::compliance`] and [`crate::conduction::stack`] as the `[circuit]`
//! example does (`examples/circuit.toml`), with the note's device in place of
//! the example's.
//!
//! - **Limiter.** The table gives PFET drive current at a drain potential of
//!   `2.5 V` (a `0.9 V` source-to-drain drop). That operating point alone
//!   does not establish saturation throughout growth at either gate bias.
//!   We assume an ideal current clamp at the tabulated `I_lim`, using
//!   [`StackCircuit`] with [`Drive::Current`] bounded by [`V_STRESS`].
//!   When the target is reachable the spot carries `I_lim` and an ohmic
//!   spot has voltage `I_lim / G_BD`.
//! - **Start of the run: ohmic engagement.** The baseline starts at the
//!   spot conductance that just passes the limit at the engagement voltage
//!   ([`Inputs::v_engage`], the note's `2.5 V`), `G_BD0 = I_lim / V_engage`.
//!   The cut-off variant holds this initial conductance fixed. On the QPC
//!   branch the contact sets the starting voltage instead, or the target
//!   current is unreachable within the stress voltage.
//!   The run omits the transient before engagement. The assumed starting
//!   conductance sets the model’s ohmic read-current [`floor`], reached if
//!   growth stops at the first sample.
//! - **Growth and stop** as in every M5 test: the law of Palumbo, Lombardo
//!   and Eizenberg 2014 (`d ln G_BD / dt = alpha(T_spot, V_spot)`, Eq. (3)),
//!   the spherical film path of its Eq. (6) for `R_th`
//!   ([`crate::thermal::spherical_resistance`]) with the SiO2 conductivity of
//!   its Table I, and the stop at the first sample with `alpha t_obs < eps`
//!   ([`crate::compliance::final_spot`]).
//! - **Read-out at the bias of the table.** Each final spot is re-solved by
//!   M4's circuit at `1.2 V` ([`crate::compliance::read_out`], a terminal
//!   voltage with no series element), and the leakage is the spot current of
//!   that point, on whichever branch M4 selects for the final conductance.
//!   With the baseline cut-off every spot is ohmic, so the leakage equals
//!   `1.2 V / R_spot,final`; on the QPC branch it would not.
//!
//! # What is from the note and what is assumed
//!
//! From the note: the oxide thickness, the stress voltage, the engagement
//! voltage, the read bias and the five limits with their measured ranges
//! ([`LIMITS`]). Everything else is [`Inputs`], `assumed`, with the baseline
//! of the `[circuit]` example and Palumbo et al. 2014: ambient temperature
//! `300 K`, `E_a` `0.5 eV`, `D(1000 K)` `1e-17 m^2/s`, `f1` `1`, `f2` `0.5`,
//! `t_obs` `1 s`, `eps` `5e-2`. The note does not state the channel length,
//! the temperature, the stress duration or the node capacitance; how the
//! setup handles each is written in the report. Rows:
//! `docs/data-provenance.md`, "Linder et al. 2001" and "M5
//! Linder 2001 comparison inputs (#851)".
//!
//! # The ensemble and its spread
//!
//! As in the CLI, member `i` grows its spot on the breakdown path of
//! percolation sample `i` of a fixed seed ([`crate::percolation::run_sample`]),
//! and only that path differs between members. The intact film carries no
//! current here (no conduction mechanism, `G_P = 0`), and the spot's current
//! does not depend on the path, so every member of a limit is the same
//! trajectory: the simulated P10 and P90 are equal, and the measured spread
//! (`0.4` to `1.8` decades) is not reproduced. The ensemble is run, not
//! assumed, so the counts of stopped, unfinished and failed runs are real.
//!
//! # Determinism
//!
//! No random numbers are drawn here. The percolation samples come from
//! [`crate::rng::run_samples`] (a seed per run index, results in index
//! order) and the reduction is sequential, so a [`LimitResult`] is
//! bit-identical on any thread count.
//!
//! # The coupled spot law (#857)
//!
//! [`coupled_runs`] reruns the baseline with the opt-in coupled contact
//! ([`crate::conduction::stack::SpotLaw::Coupled`],
//! `docs/design/m5-coupled-spot.md`): below the cut-off the spot's zero-bias
//! conductance is its grown conductance, with the example's barrier. Each
//! run changes two inputs of [`Inputs::BASELINE`] and nothing else: `law`
//! and the cut-off `g_c`, which the baseline sets so low (`1e-4 G0`) that
//! every spot of this case is ohmic from its first sample. One run raises it
//! to [`COUPLED_G_C`], above every conductance the case reaches, so that the
//! coupled branch carries every limit; the other takes the sweep's cut-off
//! ([`Inputs::COUPLED_1_G0`]), where the lowest limits start on the coupled
//! branch and cross to ohmic as they grow. The contact, the engagement
//! conductance, the growth law, the stop, the device, the limits, the read
//! bias, the seed and the ensemble are the baseline's: no parameter is
//! fitted to the measured leakage. [`Branches`] records which branch the
//! median member is on at the first stress sample, at the stop and at the
//! read, and [`render_coupled`] lays the two laws side by side.

use core::fmt;
use std::fmt::Write as _;

use crate::compliance::{
    final_spot, quantile, read_out, summarise_outcomes, EnsembleSummary, FinalSpot, StackCircuit,
    StopCriterion, DEFAULT_QUANTILES,
};
use crate::conduction::qpc::{BranchThreshold, QuantumPointContact, SpotBranch};
use crate::conduction::stack::{
    Drive, IvPoint, SeriesCircuit, SpotLaw, SpotModel, StackError, StackIv,
};
use crate::conduction::ConductionLayer;
use crate::constants::{BOLTZMANN, ELEMENTARY_CHARGE};
use crate::fields::Layer;
use crate::growth::{
    classify, GrowthError, GrowthLaw, Regime, RegimeCriteria, Sample, SpotHeating, Trajectory,
    ValidityLimits,
};
use crate::lattice::{Lattice, NeighbourRule};
use crate::numerics::linear::{line_fit, LineFit};
use crate::parameter::{unit, Parameter, Source};
use crate::percolation;
use crate::rng::run_samples;
use crate::thermal::spherical_resistance;
use crate::trend_validation::KAPPA_SIO2;

/// Linder et al. 2001, as keyed in `docs/data-provenance.md`.
pub const LINDER_2001: &str = "doi:10.1109/VLSIT.2001.934965";

/// Oxide thickness of the NFET, m (the note: `17 Å`).
pub const T_OX: f64 = 1.7e-9;
/// PFET source during stress, V (the note's `V_stress`).
pub const V_STRESS: f64 = 3.4;
/// NFET gate after breakdown, V (the note: the PFET drain is near `2.5 V`),
/// the drain bias at which the effective limit is defined.
pub const V_ENGAGE: f64 = 2.5;
/// Read bias of the table, V.
pub const V_READ: f64 = 1.2;
/// The note's remark on the large PFET: its plotted drive is near `3–5 mA`
/// at `2.5 V` against the tabulated `30 mA` limit, A.
pub const LARGE_PFET_PLOTTED: [f64; 2] = [3e-3, 5e-3];

/// Baseline stress exposure, s. Assumed: the note gives no duration; the run
/// must outlast the stop at every limit, and the longest baseline stop is at
/// a few seconds.
pub const T_STRESS: f64 = 100.0;
/// The stages of one run: `(step multiplier, duration)`, the durations in
/// seconds and summing to [`T_STRESS`]. At the engagement point the spot is
/// hot and the rate is large (up to about `2e4 1/s` over the sensitivity
/// variants), so the run steps at `dt / 25` for the first `20 ms`, then at
/// `dt / 5`, `dt`, `10 dt` and `50 dt` as the rate falls. The law's state is
/// `ln G_BD` alone and the heating is quasi-steady, so a restart from the
/// last conductance is the same trajectory;
/// `crates/frenkel/tests/m5_linder2001.rs` checks the staged run against a
/// uniform one.
pub const STAGES: [(f64, f64); 5] = [
    (0.04, 0.02),
    (0.2, 0.18),
    (1.0, 1.8),
    (10.0, 18.0),
    (50.0, 80.0),
];
/// Members per limit. Assumed, as `ensemble_samples` of `examples/circuit.toml`.
pub const SAMPLES: u64 = 8;
/// Seed of the percolation samples. Assumed.
pub const SEED: u64 = 851;
/// Cell edge of the lattice, m: two cells are the oxide.
pub const A0: f64 = T_OX / 2.0;
/// Columns per side of the lattice patch. Assumed: with no current in the
/// intact film the patch size does not enter the result.
pub const SIDE: u32 = 16;
/// Failure current of the regime rule, A. Assumed: the table's own boundary
/// for a hard spot, `> 1 mA`.
pub const I_FAIL: f64 = 1e-3;
/// Failure before this fraction of `t_obs` is hard. As the `[circuit]` example.
pub const HARD_FRACTION: f64 = 0.1;
/// The spot temperature at and above which the law is flagged, K. As the
/// `[circuit]` example.
pub const T_WARN: f64 = 1500.0;
/// The spot current at and above which the law is flagged, A. As the
/// `[circuit]` example.
pub const I_RUNAWAY: f64 = 1e-3;
/// The radius flag's input, m (unused: the circuit reports no radius).
pub const MAX_RADIUS: f64 = 1e-9;
/// The high cut-off of the coupled runs of #857, in units of `G0`
/// ([`Inputs::COUPLED`]). Assumed: the cut-off has no sourced value
/// (`docs/design/m4-conduction.md` section 3.2), and this one is set above
/// every conductance the case reaches, so that the coupled branch carries
/// every limit from the first sample to the read. The ohmic baseline stops at
/// `37.5 S` at `30 mA`, `4.8e5 G0`.
pub const COUPLED_G_C: f64 = 1e10;
/// The cut-off of the coupled runs of #857 that matches the sensitivity
/// sweep's `g_c = 1 G0` ([`Inputs::COUPLED_1_G0`]), in units of `G0`. The
/// baseline's lowest limits start below it (the `10 µA` engagement
/// conductance is `0.05 G0`), so some of them cross it as they grow. Assumed,
/// as every cut-off is; near the `1.3 G0` of the "roughly ohmic" spot of
/// about `10 kΩ` that Stathis 2002 (p. 278, \[read\]) describes for hard
/// breakdown, which makes it a natural place to look for the transition.
pub const SWEEP_G_C: f64 = 1.0;

/// The lattice of the case: `SIDE x SIDE` columns of two cells of [`A0`].
///
/// # Panics
///
/// Never for these constants.
#[must_use]
pub fn lattice() -> Lattice {
    crate::testing::lattice_with(A0, SIDE, 2).expect("the case lattice is valid")
}

/// One row of the Fig. 6 table: an effective limit and its measured leakage.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Limit {
    /// Effective limit `I_lim`: the PFET drive current at `V_D = 2.5 V`, A.
    pub i_lim: f64,
    /// The PFET's size class and gate voltage during stress, as the note
    /// gives them (context; the model sees only `i_lim`).
    pub limiter: &'static str,
    /// Measured `I_BD` at `1.2 V`: the `10 %` point, A. For a one-sided
    /// entry, the lower bound.
    pub p10: f64,
    /// The `90 %` point, A; `None` where the table gives a lower bound only.
    pub p90: Option<f64>,
}

impl Limit {
    /// True where the table gives a range (not a lower bound).
    #[must_use]
    pub const fn two_sided(&self) -> bool {
        self.p90.is_some()
    }

    /// The geometric midpoint of a two-sided range, A; `None` for a bound.
    /// A stand-in for a median the note does not give.
    #[must_use]
    pub fn midpoint(&self) -> Option<f64> {
        self.p90.map(|p90| (self.p10 * p90).sqrt())
    }
}

/// The five rows of the Fig. 6 table (p. 94), in the note's order.
pub const LIMITS: [Limit; 5] = [
    Limit {
        i_lim: 10e-6,
        limiter: "small, 2.4 V",
        p10: 16e-9,
        p90: Some(940e-9),
    },
    Limit {
        i_lim: 65e-6,
        limiter: "small, 0 V",
        p10: 450e-9,
        p90: Some(9e-6),
    },
    Limit {
        i_lim: 130e-6,
        limiter: "medium, 2.4 V",
        p10: 950e-9,
        p90: Some(8e-6),
    },
    Limit {
        i_lim: 0.95e-3,
        limiter: "medium, 0 V",
        p10: 84e-6,
        p90: Some(230e-6),
    },
    Limit {
        i_lim: 30e-3,
        limiter: "large, 0 V",
        p10: 1e-3,
        p90: None,
    },
];

/// The inputs the note does not give. The baseline is [`Inputs::BASELINE`];
/// [`variants`] changes one field at a time.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Inputs {
    /// Ambient temperature `T0`, K.
    pub t0: f64,
    /// Thermal conductivity of the film, W/(m K). Sets `R_th` through the
    /// spherical film path with [`T_OX`].
    pub kappa: f64,
    /// Heat fraction `f2` of the lumped heating.
    pub f2: f64,
    /// Activation energy `E_a` of the growth law, eV.
    pub e_a_ev: f64,
    /// Diffusivity of the growth law at `1000 K`, m^2/s.
    pub d_1000: f64,
    /// The factor `f1` of the growth law.
    pub f1: f64,
    /// Ohmic engagement voltage, V. The run starts at `G_BD0 = I_lim / v_engage`
    /// even if the QPC branch sets a different operating voltage.
    pub v_engage: f64,
    /// Observation window of the stop criterion, s.
    pub t_obs: f64,
    /// Threshold of the stop criterion on `alpha t_obs`.
    pub eps: f64,
    /// Branch cut-off `g_c` of the spot model, in units of `G0`.
    pub g_c: f64,
    /// Which contact the spot's QPC branch uses: the fixed contact of every
    /// M5 test, or the opt-in coupled contact (#857).
    pub law: SpotLaw,
    /// Time step of the growth run, s.
    pub dt: f64,
    /// Stress schedule as (step multiplier, duration in seconds).
    pub stages: &'static [(f64, f64)],
}

impl Inputs {
    /// The baseline: the `[circuit]` example's growth, stop and cut-off
    /// inputs, Palumbo et al. 2014's SiO2 conductivity (Table I) and `f2`,
    /// `300 K` and the note's engagement voltage.
    pub const BASELINE: Self = Self {
        t0: 300.0,
        kappa: KAPPA_SIO2,
        f2: 0.5,
        e_a_ev: 0.5,
        d_1000: 1e-17,
        f1: 1.0,
        v_engage: V_ENGAGE,
        t_obs: 1.0,
        eps: 5e-2,
        g_c: 1e-4,
        law: SpotLaw::Fixed,
        dt: 5e-4,
        stages: &STAGES,
    };

    /// The coupled run of #857 with the cut-off raised to [`COUPLED_G_C`],
    /// above every conductance the case reaches: the coupled branch carries
    /// every limit. The baseline otherwise.
    pub const COUPLED: Self = Self {
        law: SpotLaw::Coupled,
        g_c: COUPLED_G_C,
        ..Self::BASELINE
    };

    /// The coupled run of #857 at the sweep's cut-off ([`SWEEP_G_C`]): the
    /// three lowest limits start on the coupled branch, the two larger of
    /// them cross to ohmic as they grow, and the two largest limits are
    /// ohmic throughout, as at baseline.
    pub const COUPLED_1_G0: Self = Self {
        law: SpotLaw::Coupled,
        g_c: SWEEP_G_C,
        ..Self::BASELINE
    };

    /// `R_th` of the lumped heating, K/W: Palumbo et al. 2014, Eq. (6), the
    /// spherical film path.
    ///
    /// # Panics
    ///
    /// Never for a positive finite `kappa`.
    #[must_use]
    pub fn r_th(&self) -> f64 {
        spherical_resistance(self.kappa, T_OX).expect("kappa and t_ox are positive")
    }

    /// The growth law: `D(T) = D0 exp(-E_a / k_B T)` with `D(1000 K)` as given.
    #[must_use]
    pub fn law(&self) -> GrowthLaw {
        let e_a = self.e_a_ev * ELEMENTARY_CHARGE.value();
        let d0 = self.d_1000 * (e_a / (BOLTZMANN.value() * 1000.0)).exp();
        GrowthLaw::new(
            Parameter::assumed(d0, unit::DIFFUSIVITY),
            Parameter::assumed(e_a, unit::ENERGY),
            Parameter::assumed(self.f1, unit::DIMENSIONLESS),
            T_OX,
        )
        .expect("the inputs are finite and positive")
    }
}

/// The sensitivity variants: each input changed on its own, the others at
/// the baseline. The ranges are those of Palumbo et al. 2014 where it gives
/// one (`E_a`, `f2`) and a factor of ten either way otherwise; `413 K` is
/// the `140 °C` of the SiO2 calibration case; `2.4` and `2.6 V` bracket the
/// note's `0.8` to `1 V` drop.
#[must_use]
pub fn variants() -> Vec<(&'static str, Inputs)> {
    // End the fourth baseline stage after 2 s, for 4 s of total exposure.
    const SHORT_EXPOSURE: &[(f64, f64)] = &[STAGES[0], STAGES[1], STAGES[2], (STAGES[3].0, 2.0)];
    let b = Inputs::BASELINE;
    vec![
        ("T0 = 413 K", Inputs { t0: 413.15, ..b }),
        (
            "kappa x10",
            Inputs {
                kappa: 10.0 * KAPPA_SIO2,
                ..b
            },
        ),
        (
            "kappa /10",
            Inputs {
                kappa: KAPPA_SIO2 / 10.0,
                ..b
            },
        ),
        ("f2 = 0.25", Inputs { f2: 0.25, ..b }),
        ("f2 = 1", Inputs { f2: 1.0, ..b }),
        ("E_a = 0.3 eV", Inputs { e_a_ev: 0.3, ..b }),
        ("E_a = 0.7 eV", Inputs { e_a_ev: 0.7, ..b }),
        ("D(1000 K) x10", Inputs { d_1000: 1e-16, ..b }),
        ("D(1000 K) /10", Inputs { d_1000: 1e-18, ..b }),
        ("f1 = 0.5", Inputs { f1: 0.5, ..b }),
        ("f1 = 2", Inputs { f1: 2.0, ..b }),
        ("V_engage = 2.4 V", Inputs { v_engage: 2.4, ..b }),
        ("V_engage = 2.6 V", Inputs { v_engage: 2.6, ..b }),
        ("t_obs = 0.1 s", Inputs { t_obs: 0.1, ..b }),
        ("t_obs = 10 s", Inputs { t_obs: 10.0, ..b }),
        ("eps = 0.5", Inputs { eps: 0.5, ..b }),
        ("eps = 0.005", Inputs { eps: 0.005, ..b }),
        (
            "stress duration = 4 s",
            Inputs {
                stages: SHORT_EXPOSURE,
                ..b
            },
        ),
        (
            "g_c = 1 G0",
            Inputs {
                g_c: SWEEP_G_C,
                ..b
            },
        ),
        ("dt = 1e-3 s", Inputs { dt: 1e-3, ..b }),
    ]
}

/// The model's case at one set of [`Inputs`]: the stack, the law, the heating
/// and the criteria every limit is run with.
pub struct Setup {
    inputs: Inputs,
    r_th: f64,
    stack: StackIv,
    law: GrowthLaw,
    heating: SpotHeating,
    stop: StopCriterion,
    criteria: RegimeCriteria,
    limits: ValidityLimits,
}

impl fmt::Debug for Setup {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Setup")
            .field("inputs", &self.inputs)
            .field("r_th", &self.r_th)
            .finish_non_exhaustive()
    }
}

impl Setup {
    /// Builds the case on `lattice` from `inputs`.
    ///
    /// # Panics
    ///
    /// Never: the film's barrier and mass are the `[circuit]` example's and
    /// no current flows through the film (no mechanism), so they enter no
    /// result; the contact is the example's (one mode, `0.1 eV`, `20` per
    /// eV) and the series element and `G_P` are zero. With
    /// [`SpotLaw::Coupled`] the contact's mode count is not read.
    pub fn new(inputs: Inputs, lattice: Lattice) -> Self {
        let assumed = |v: f64, u: &'static str| Parameter::assumed(v, u);
        let film = ConductionLayer::from_ev(
            Layer::new(T_OX, 3.9),
            3.0,
            Source::Assumed,
            0.5,
            Source::Assumed,
        )
        .expect("the example's film");
        let circuit =
            SeriesCircuit::new(assumed(0.0, "ohm"), assumed(0.0, "S")).expect("a zero circuit");
        let qpc = QuantumPointContact::new(
            assumed(1.0, "1"),
            assumed(0.1 * ELEMENTARY_CHARGE.value(), "J"),
            assumed(20.0 / ELEMENTARY_CHARGE.value(), "1/J"),
        )
        .expect("the example's contact");
        let threshold = BranchThreshold::new(assumed(inputs.g_c, "1")).expect("a positive cut-off");
        let spot_model = match inputs.law {
            SpotLaw::Fixed => SpotModel::new(qpc, threshold),
            SpotLaw::Coupled => SpotModel::coupled(qpc, threshold),
        };
        debug_assert_eq!(spot_model.law(), inputs.law);
        let stack = StackIv::new(vec![film], lattice, Vec::new(), inputs.t0, circuit)
            .expect("the example's stack")
            .with_spot_model(spot_model);
        let r_th = inputs.r_th();
        Self {
            inputs,
            r_th,
            stack,
            law: inputs.law(),
            heating: SpotHeating::new(inputs.t0, r_th, assumed(inputs.f2, "1"))
                .expect("f2 in (0, 1]"),
            stop: StopCriterion::new(inputs.t_obs, inputs.eps).expect("a positive window"),
            criteria: RegimeCriteria {
                i_fail: I_FAIL,
                t_obs: inputs.t_obs,
                hard_fraction: HARD_FRACTION,
                stall_eps: inputs.eps,
            },
            limits: ValidityLimits::new(T_WARN, I_RUNAWAY, MAX_RADIUS).expect("positive limits"),
        }
    }

    /// The inputs.
    #[must_use]
    pub const fn inputs(&self) -> Inputs {
        self.inputs
    }

    /// The thermal resistance `R_th`, K/W.
    #[must_use]
    pub const fn r_th(&self) -> f64 {
        self.r_th
    }

    /// The spot temperature at a spot voltage (V) and current (A), K.
    ///
    /// # Panics
    ///
    /// Never for a finite non-negative power.
    #[must_use]
    pub fn t_spot(&self, v_spot: f64, i_bd: f64) -> f64 {
        self.heating.t_spot(v_spot, i_bd).expect("a finite power")
    }

    /// The circuit of one spot on `path`, under the clamp `i_lim`.
    fn circuit<'s>(&'s self, path: &'s [u32], i_lim: f64) -> StackCircuit<'s, 's> {
        StackCircuit::new(
            &self.stack,
            &[],
            path,
            Drive::Current {
                i_target: i_lim,
                v_max: V_STRESS,
            },
        )
    }

    /// The conduction branch M4 selects for a spot of conductance `g_bd`:
    /// [`SpotBranch::Qpc`] below the cut-off, [`SpotBranch::Ohmic`] at and
    /// above it.
    fn branch_at(&self, g_bd: f64) -> SpotBranch {
        self.stack
            .spot_model()
            .expect("the case sets a spot model")
            .threshold()
            .select(g_bd)
            .expect("a finite non-negative conductance")
    }
}

/// Why a member failed.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum MemberError {
    /// The growth run ([`GrowthLaw::simulate`]) or its final spot.
    Growth(GrowthError),
    /// The regime rule ([`classify`]).
    Classify(GrowthError),
    /// The read-out ([`read_out`]).
    Read(StackError),
}

impl MemberError {
    /// A short name for the tables.
    #[must_use]
    pub const fn short(&self) -> &'static str {
        match self {
            Self::Growth(GrowthError::Circuit(StackError::TargetUnreachable { .. }))
            | Self::Read(StackError::TargetUnreachable { .. }) => "target current not reached",
            Self::Growth(GrowthError::Ode(_)) => "the time stepper failed",
            Self::Growth(_) | Self::Classify(_) => "the growth run failed",
            Self::Read(_) => "the read-out failed",
        }
    }
}

impl fmt::Display for MemberError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Growth(e) | Self::Classify(e) => write!(f, "{e}"),
            Self::Read(e) => write!(f, "{e}"),
        }
    }
}

/// The outcome of one member of an ensemble.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Member {
    /// The regime, if the run reached the observation window and was classified.
    pub regime: Option<Regime>,
    /// The final spot, `None` if growth had not stopped within the run or the
    /// run failed.
    pub spot: Option<FinalSpot>,
    /// M4's operating point of the final spot at [`V_READ`], `None` without a
    /// final spot.
    pub read: Option<IvPoint>,
    /// Spot voltage at the first sample, V. Unavailable for a failed run.
    pub v_start: Option<f64>,
    /// The spot's conduction branch at the first sample, at the engagement
    /// conductance. `None` for a failed run. Growth only raises the
    /// conductance, so this differs from the branch at the stop ([`FinalSpot::branch`])
    /// through one crossing of the cut-off.
    pub branch_start: Option<SpotBranch>,
    /// The spot temperature at the stop, K (`NaN` without a final spot).
    pub t_spot: f64,
    /// A validity flag is set at the stop.
    pub flagged: bool,
    /// A validity flag is set at any sample of the run.
    pub flagged_any: bool,
    /// Why the run failed, if it did.
    pub error: Option<MemberError>,
}

impl Member {
    const FAILED: fn(Option<Regime>, MemberError) -> Self = |regime, error| Self {
        regime,
        spot: None,
        read: None,
        v_start: None,
        branch_start: None,
        t_spot: f64::NAN,
        flagged: false,
        flagged_any: false,
        error: Some(error),
    };
}

/// The growth run of one spot: `law.simulate` through the circuit `c` from
/// `g0`, in the `stages` `(step multiplier, duration)` over the input `dt`,
/// stitched into one trajectory on a continuous time axis. Each stage ends
/// with a shorter step if its duration is off the nominal grid.
fn trajectory<C>(
    setup: &Setup,
    mut c: C,
    g0: f64,
    stages: &[(f64, f64)],
) -> Result<Trajectory, GrowthError>
where
    C: FnMut(f64) -> Result<crate::growth::CircuitState, GrowthError>,
{
    let mut samples = Vec::new();
    let (mut g, mut t0) = (g0, 0.0);
    let mut simulate = |initial, dt, steps| {
        setup
            .law
            .simulate(&setup.heating, &mut c, initial, dt, steps, &setup.limits)
    };
    for &(mult, duration) in stages {
        crate::thermal::non_negative("stage duration", duration)?;
        let dt = mult * setup.inputs.dt;
        let mut steps = (duration / dt).round() as usize;
        // Count only full steps that fit, comparing the actual grid time so
        // division roundoff at an integer cannot put a sample past the end.
        if steps as f64 * dt > duration {
            steps -= 1;
        }
        let stage = simulate(g, dt, steps)?;
        g = stage.samples[steps].g_bd;
        // Consecutive stages share a boundary sample.
        let skip_start = usize::from(!samples.is_empty());
        samples.extend(
            stage
                .samples
                .into_iter()
                .skip(skip_start)
                .map(|s| Sample { t: t0 + s.t, ..s }),
        );
        t0 += duration;
        let remainder = duration - steps as f64 * dt;
        if remainder > 0.0 {
            let end = simulate(g, remainder, 1)?.samples[1];
            g = end.g_bd;
            samples.push(Sample { t: t0, ..end });
        }
    }
    Ok(Trajectory { samples })
}

/// One member: the spot grown on `path` under the clamp `i_lim`, from the
/// engagement conductance, and read at [`V_READ`] if it stops within the
/// exposure specified by [`Inputs::stages`].
pub fn member(setup: &Setup, path: &[u32], i_lim: f64) -> Member {
    member_in(setup, path, i_lim, setup.inputs.stages)
}

/// [`member`] with an explicit stress schedule overriding [`Inputs::stages`].
pub fn member_in(setup: &Setup, path: &[u32], i_lim: f64, stages: &[(f64, f64)]) -> Member {
    let c = setup.circuit(path, i_lim);
    let g0 = i_lim / setup.inputs.v_engage;
    let traj = match trajectory(setup, |g| c.state(g), g0, stages) {
        Ok(t) => t,
        Err(e) => return Member::FAILED(None, MemberError::Growth(e)),
    };
    let regime = match classify(&traj, &setup.criteria) {
        Ok(cl) => Some(cl.regime),
        Err(GrowthError::TrajectoryTooShort) if !traj.samples.is_empty() => None,
        Err(e) => return Member::FAILED(None, MemberError::Classify(e)),
    };
    let spot = match final_spot(&traj, &setup.stop, &c) {
        Ok(s) => s,
        Err(e) => return Member::FAILED(regime, MemberError::Growth(e)),
    };
    let v_start = traj.samples.first().map(|s| s.v_spot);
    // From the sample the growth run validated and solved, not from `g0`: its
    // `exp(ln g0)` may lie on the other side of the cut-off, and an invalid
    // `g0` must reach the growth run's error instead of the selector.
    let branch_start = traj.samples.first().map(|s| setup.branch_at(s.g_bd));
    let flagged_any = traj.samples.iter().any(|s| s.flags.any());
    let Some(spot) = spot else {
        return Member {
            regime,
            spot: None,
            read: None,
            v_start,
            branch_start,
            t_spot: f64::NAN,
            flagged: false,
            flagged_any,
            error: None,
        };
    };
    let read = match read_out(&setup.stack, &[], path, spot.g_bd, &[V_READ]) {
        Ok(v) => v[0],
        Err(e) => return Member::FAILED(regime, MemberError::Read(e)),
    };
    let stop = &traj.samples[spot.index];
    Member {
        regime,
        spot: Some(spot),
        read: Some(read),
        v_start,
        branch_start,
        t_spot: stop.t_spot,
        flagged: stop.flags.any(),
        flagged_any,
        error: None,
    }
}

/// The leakage quantiles of the stopped members at the read bias.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Quantiles {
    /// Members the quantiles are over.
    pub n: usize,
    /// The `10 %` point of the read current, A.
    pub p10: f64,
    /// The `50 %` point, A.
    pub p50: f64,
    /// The `90 %` point, A.
    pub p90: f64,
    /// Members read on the QPC branch (the others are ohmic).
    pub qpc: usize,
}

impl Quantiles {
    /// How the spread should be read.
    #[must_use]
    pub const fn availability(&self) -> Availability {
        if self.n < 2 {
            Availability::Single
        } else if self.p10 == self.p90 {
            Availability::Degenerate
        } else {
            Availability::Spread
        }
    }

    /// `log10(P90 / P10)`, decades; `0` without spread.
    #[must_use]
    pub fn spread_decades(&self) -> f64 {
        (self.p90 / self.p10).log10()
    }
}

/// Whether the simulated percentiles carry a distribution.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Availability {
    /// No run stopped: no statistic.
    Unavailable,
    /// One run stopped: P10 and P90 are that one value.
    Single,
    /// Every stopped run gives the same current: P10 = P90.
    Degenerate,
    /// A spread between runs.
    Spread,
}

impl fmt::Display for Availability {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Unavailable => "unavailable",
            Self::Single => "a single run",
            Self::Degenerate => "no spread",
            Self::Spread => "a spread",
        })
    }
}

/// The verdict on the simulated median against the measured entry.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Verdict {
    /// No statistic: no run stopped.
    Unavailable,
    /// Inside the P10–P90 range.
    Inside,
    /// Above P90, by the factor.
    Above(f64),
    /// Below P10, by the factor.
    Below(f64),
    /// A one-sided entry: the median divided by the bound, which it exceeds.
    ExceedsBound(f64),
    /// The median equals the strict lower bound.
    EqualBound,
    /// A one-sided entry: the median divided by the bound, below it.
    BelowBound(f64),
}

impl Verdict {
    /// The simulated median against the row of the table it belongs to.
    #[must_use]
    pub fn of(q: Option<Quantiles>, lim: &Limit) -> Self {
        let Some(q) = q else {
            return Self::Unavailable;
        };
        match lim.p90 {
            Some(p90) if q.p50 > p90 => Self::Above(q.p50 / p90),
            Some(_) if q.p50 < lim.p10 => Self::Below(lim.p10 / q.p50),
            Some(_) => Self::Inside,
            None if q.p50 > lim.p10 => Self::ExceedsBound(q.p50 / lim.p10),
            None if q.p50 == lim.p10 => Self::EqualBound,
            None => Self::BelowBound(q.p50 / lim.p10),
        }
    }

    /// Factor relative to the violated endpoint, or median divided by the
    /// lower bound for a one-sided entry. Inside gives `1`, unavailable gives `NaN`.
    #[must_use]
    pub fn factor(&self) -> f64 {
        match self {
            Self::Unavailable => f64::NAN,
            Self::Inside | Self::EqualBound => 1.0,
            Self::Above(x) | Self::Below(x) | Self::ExceedsBound(x) | Self::BelowBound(x) => *x,
        }
    }

    /// The verdict for the wide sensitivity table: the factor, no range named.
    #[must_use]
    pub fn short(&self) -> String {
        let x = times(self.factor());
        match self {
            Self::Unavailable => "unavailable".to_owned(),
            Self::Inside => "inside".to_owned(),
            Self::Above(_) => format!("above {x}"),
            Self::Below(_) => format!("below {x}"),
            Self::ExceedsBound(_) => format!("exceeds the bound {x}"),
            Self::EqualBound => format!("equals the bound {x}"),
            Self::BelowBound(_) => format!("below the bound {x}"),
        }
    }

    /// The same verdict as a table cell.
    #[must_use]
    pub fn cell(&self) -> String {
        match self {
            Self::Unavailable => "unavailable".to_owned(),
            Self::Inside => "inside".to_owned(),
            Self::Above(x) => format!("above, {} P90", times(*x)),
            Self::Below(x) => format!("below, {} under P10", times(*x)),
            Self::ExceedsBound(x) => format!("exceeds the bound, {}", times(*x)),
            Self::EqualBound => format!("equals the bound, {}", times(self.factor())),
            Self::BelowBound(x) => format!("below the bound, {}", times(*x)),
        }
    }
}

/// The conduction branch of the median member of a limit at three points:
/// the first stress sample (the engagement conductance `I_lim / V_engage`),
/// the stop (the grown conductance under the clamp) and the read at
/// [`V_READ`]. `None` where there is no median member, and at the stop and
/// the read when that member did not stop.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Branches {
    /// At the first stress sample.
    pub start: Option<SpotBranch>,
    /// At the stop, `None` if the member did not stop.
    pub stop: Option<SpotBranch>,
    /// At the read, `None` if the member did not stop.
    pub read: Option<SpotBranch>,
}

impl Branches {
    /// The branches of one member.
    #[must_use]
    pub fn of(member: &Member) -> Self {
        Self {
            start: member.branch_start,
            stop: member.spot.and_then(|s| s.branch()),
            read: member.read.and_then(|r| r.branch),
        }
    }

    /// True if the member changed branch between the first sample and the
    /// stop: one crossing of the cut-off, since growth only raises the
    /// conductance.
    #[must_use]
    pub const fn crossed(&self) -> bool {
        matches!(
            (self.start, self.stop),
            (Some(SpotBranch::Qpc), Some(SpotBranch::Ohmic))
                | (Some(SpotBranch::Ohmic), Some(SpotBranch::Qpc))
        )
    }
}

/// The result of one limit: an ensemble under one clamp.
#[derive(Debug, Clone, PartialEq)]
pub struct LimitResult {
    /// The row of the table this limit is compared with.
    pub limit: Limit,
    /// Members run.
    pub runs: usize,
    /// Members whose growth stopped within the run.
    pub stopped: usize,
    /// Of those, the ones that stopped at the first sample (no growth after
    /// the limiter engaged).
    pub no_growth: usize,
    /// Members still growing at the end of the run.
    pub unfinished: usize,
    /// Members that failed.
    pub failed: usize,
    /// Stopped members with a validity flag at the stop.
    pub flagged: usize,
    /// Stopped members with a validity flag at any sample of the run.
    pub flagged_any: usize,
    /// The first error met, if any.
    pub error: Option<MemberError>,
    /// Resistance quantiles (5, 50, 95 %) over stopped members and regime
    /// fractions over all non-failed members, including the unclassified
    /// fraction. `None` if every member failed.
    pub summary: Option<EnsembleSummary>,
    /// The leakage quantiles over the stopped members, `None` if none stopped.
    pub leakage: Option<Quantiles>,
    /// Index in the original run list of the lower middle member by resistance,
    /// `None` if none stopped. The nested summary indexes only non-failed runs.
    pub median_member: Option<usize>,
    /// Its spot voltage at the first sample, V.
    pub v_start: Option<f64>,
    /// Its conduction branch at the first sample, at the stop and at the read.
    pub branches: Branches,
    /// Its stop time, s (`NaN` if none stopped).
    pub t_stop: f64,
    /// Its spot temperature at the stop, K (`NaN` if none stopped).
    pub t_spot: f64,
}

impl LimitResult {
    /// The effective limit, A.
    #[must_use]
    pub const fn i_lim(&self) -> f64 {
        self.limit.i_lim
    }

    /// The verdict of the median.
    #[must_use]
    pub fn verdict(&self) -> Verdict {
        Verdict::of(self.leakage, &self.limit)
    }
}

/// The ohmic read-current floor `V_READ I_lim / v_engage` at the initial
/// conductance. A run stopping at sample zero reaches this floor up to
/// rounding. The formula only applies to an ohmic read.
#[must_use]
pub fn floor(i_lim: f64, inputs: &Inputs) -> f64 {
    V_READ * i_lim / inputs.v_engage
}

/// Reduces the members of one limit to a [`LimitResult`].
#[must_use]
pub fn summarise_members(limit: Limit, members: &[Member]) -> LimitResult {
    let kept: Vec<usize> = members
        .iter()
        .enumerate()
        .filter(|(_, m)| m.error.is_none())
        .map(|(i, _)| i)
        .collect();
    let summary = (!kept.is_empty()).then(|| {
        let outcomes = kept.iter().map(|&i| (members[i].regime, members[i].spot));
        summarise_outcomes(outcomes, &DEFAULT_QUANTILES).expect("a non-empty run list")
    });
    let stopped: Vec<&Member> = members.iter().filter(|m| m.spot.is_some()).collect();
    let mut currents: Vec<f64> = stopped
        .iter()
        .filter_map(|m| m.read.map(|r| r.i_spot))
        .collect();
    currents.sort_by(f64::total_cmp);
    let leakage = (!currents.is_empty()).then(|| {
        let q = |p: f64| quantile(&currents, p).expect("a non-empty sample");
        Quantiles {
            n: currents.len(),
            p10: q(0.1),
            p50: q(0.5),
            p90: q(0.9),
            qpc: stopped
                .iter()
                .filter(|m| m.read.is_some_and(|r| r.branch == Some(SpotBranch::Qpc)))
                .count(),
        }
    });
    let median_member = summary
        .as_ref()
        .and_then(|s| s.median_member)
        .map(|i| kept[i]);
    let median = median_member.map(|i| &members[i]);
    let no_branch = Branches {
        start: None,
        stop: None,
        read: None,
    };
    LimitResult {
        limit,
        runs: members.len(),
        stopped: stopped.len(),
        no_growth: stopped
            .iter()
            .filter(|m| m.spot.is_some_and(|s| s.index == 0))
            .count(),
        unfinished: members
            .iter()
            .filter(|m| m.error.is_none() && m.spot.is_none())
            .count(),
        failed: members.iter().filter(|m| m.error.is_some()).count(),
        flagged: stopped.iter().filter(|m| m.flagged).count(),
        flagged_any: stopped.iter().filter(|m| m.flagged_any).count(),
        error: members.iter().find_map(|m| m.error),
        summary,
        leakage,
        median_member,
        v_start: median.and_then(|m| m.v_start),
        branches: median.map_or(no_branch, Branches::of),
        t_stop: median.and_then(|m| m.spot).map_or(f64::NAN, |s| s.t_stop),
        t_spot: median.map_or(f64::NAN, |m| m.t_spot),
    }
}

/// Runs the ensemble of `samples` members at one limit.
///
/// # Panics
///
/// If `samples` is too large for [`run_samples`].
pub fn run_limit(
    setup: &Setup,
    lattice: &Lattice,
    limit: Limit,
    samples: u64,
    seed: u64,
) -> LimitResult {
    let members = run_samples(0, samples, |i| {
        let sample = percolation::run_sample(lattice, NeighbourRule::Face, seed, i);
        member(setup, &sample.path, limit.i_lim)
    })
    .expect("the sample count fits");
    summarise_members(limit, &members)
}

/// The whole case at one set of inputs: the five limits, each with
/// `samples` members of seed [`SEED`].
#[must_use]
pub fn run_case(inputs: Inputs, samples: u64) -> Vec<LimitResult> {
    let lattice = lattice();
    let setup = Setup::new(inputs, lattice);
    LIMITS
        .iter()
        .map(|&l| run_limit(&setup, &lattice, l, samples, SEED))
        .collect()
}

/// The baseline case, the report's main table.
#[must_use]
pub fn baseline() -> Vec<LimitResult> {
    run_case(Inputs::BASELINE, SAMPLES)
}

/// The coupled runs of the report in its order: every limit on the coupled
/// branch ([`Inputs::COUPLED`]), then the sweep's cut-off
/// ([`Inputs::COUPLED_1_G0`]), each with a name for the tables.
#[must_use]
pub fn coupled_runs() -> Vec<(&'static str, Inputs, Vec<LimitResult>)> {
    vec![
        (
            "every limit on the coupled branch",
            Inputs::COUPLED,
            run_case(Inputs::COUPLED, SAMPLES),
        ),
        (
            "the sweep's cut-off, with crossings",
            Inputs::COUPLED_1_G0,
            run_case(Inputs::COUPLED_1_G0, SAMPLES),
        ),
    ]
}

/// One sensitivity variant: the five limits at one member each (the members
/// of a limit are identical, which [`baseline`] shows).
#[derive(Debug, Clone, PartialEq)]
pub struct Variant {
    /// What changed.
    pub name: &'static str,
    /// The inputs.
    pub inputs: Inputs,
    /// The five limits.
    pub results: Vec<LimitResult>,
}

/// The sensitivity study: every variant of [`variants`] against `baseline`.
#[must_use]
pub fn sensitivity(baseline: &[LimitResult]) -> Vec<Variant> {
    variants()
        .into_iter()
        .map(|(name, inputs)| Variant {
            name,
            inputs,
            results: run_case(inputs, 1),
        })
        .inspect(|v| debug_assert_eq!(v.results.len(), baseline.len()))
        .collect()
}

/// The least-squares slope of `log10` median leakage (A) against `log10`
/// limit (A), over each limit of `results` that has a median.
#[must_use]
pub fn slope<'a>(results: impl IntoIterator<Item = &'a LimitResult>) -> Option<LineFit> {
    let (xs, ys): (Vec<f64>, Vec<f64>) = results
        .into_iter()
        .filter_map(|r| r.leakage.map(|q| (r.i_lim().log10(), q.p50.log10())))
        .unzip();
    line_fit(&xs, &ys)
}

/// The measured stand-in: `log10` of the geometric midpoint of each
/// two-sided range against `log10` limit.
#[must_use]
pub fn measured_slope() -> Option<LineFit> {
    let (xs, ys): (Vec<f64>, Vec<f64>) = LIMITS
        .iter()
        .filter_map(|l| l.midpoint().map(|m| (l.i_lim.log10(), m.log10())))
        .unzip();
    line_fit(&xs, &ys)
}

/// `log10(simulated median) - log10(measured midpoint)` at each two-sided
/// limit that has a median; positive is above.
#[must_use]
pub fn offsets(results: &[LimitResult]) -> Vec<(Limit, f64)> {
    results
        .iter()
        .filter_map(|r| {
            let m = r.limit.midpoint()?;
            let q = r.leakage?;
            Some((r.limit, q.p50.log10() - m.log10()))
        })
        .collect()
}

// ---------------------------------------------------------------------------
// Rendering (the report's generated blocks)
// ---------------------------------------------------------------------------

/// A current in A, with an SI prefix when available.
#[must_use]
pub fn amps(a: f64) -> String {
    scaled(a, "A")
}

/// A time in s, with an SI prefix when available.
#[must_use]
pub fn secs(t: f64) -> String {
    scaled(t, "s")
}

fn scaled(x: f64, unit: &str) -> String {
    if !x.is_finite() || x == 0.0 {
        return format!("{x:.1} {unit}");
    }
    let e = (x.abs().log10().floor() as i32).div_euclid(3) * 3;
    let prefix = match e {
        12 => "T",
        9 => "G",
        6 => "M",
        3 => "k",
        0 => "",
        -3 => "m",
        -6 => "µ",
        -9 => "n",
        -12 => "p",
        -15 => "f",
        _ => return format!("{x:.2e} {unit}"),
    };
    format!("{:.2} {prefix}{unit}", x / 10f64.powi(e))
}

fn times(x: f64) -> String {
    if x >= 100.0 {
        format!("{x:.0}x")
    } else if x >= 10.0 {
        format!("{x:.1}x")
    } else {
        format!("{x:.2}x")
    }
}

fn measured(lim: &Limit) -> String {
    match lim.p90 {
        Some(p90) => format!("{} to {}", amps(lim.p10), amps(p90)),
        None => format!("> {}", amps(lim.p10)),
    }
}

/// The main table: one row per limit.
#[must_use]
pub fn render_limits(results: &[LimitResult]) -> String {
    let mut s = String::new();
    s.push_str("| Limit | PFET | Measured `I_BD` at 1.2 V, P10 to P90 | stopped / unfinished / failed | P10 | median | P90 | Verdict on the median | `t_stop` | `T_spot` at the stop | flagged at the stop / anywhere |\n");
    s.push_str("|---|---|---|---|---|---|---|---|---|---|---|\n");
    for r in results {
        let q = r.leakage;
        let pct =
            |p: fn(&Quantiles) -> f64| q.map_or_else(|| "unavailable".to_owned(), |q| amps(p(&q)));
        let _ = writeln!(
            s,
            "| {} | {} | {} | {} ({}) / {} / {} of {} | {} | {} | {} | {} | {} | {} | {} / {} of {} |",
            amps(r.i_lim()),
            r.limit.limiter,
            measured(&r.limit),
            r.stopped,
            r.no_growth,
            r.unfinished,
            r.failed,
            r.runs,
            pct(|q| q.p10),
            pct(|q| q.p50),
            pct(|q| q.p90),
            r.verdict().cell(),
            if r.t_stop.is_finite() { secs(r.t_stop) } else { "none".to_owned() },
            kelvin(r.t_spot),
            r.flagged,
            r.flagged_any,
            r.stopped,
        );
    }
    let _ = writeln!(
        s,
        "\nSpread at every limit (P90 / P10): {}.",
        results
            .iter()
            .map(|r| {
                format!(
                    "{}: {}",
                    amps(r.i_lim()),
                    r.leakage.map_or_else(
                        || Availability::Unavailable.to_string(),
                        |q| format!("{} ({:.2})", q.availability(), q.p90 / q.p10)
                    )
                )
            })
            .collect::<Vec<_>>()
            .join(", ")
    );
    s
}

/// `log10` of `100 µA`, the abscissa at which [`render_slope`] evaluates each
/// fitted line.
const LOG_100_UA: f64 = -4.0;

/// The slopes and the offset against the measured stand-in.
#[must_use]
pub fn render_slope(results: &[LimitResult]) -> String {
    let row = |name: &str, fit: Option<LineFit>| match fit {
        Some(f) => format!(
            "| {name} | {} | {:.2} | {} |",
            f.points,
            f.slope,
            amps(10f64.powf(f.slope * LOG_100_UA + f.intercept))
        ),
        None => format!("| {name} | 0 | unavailable | unavailable |"),
    };
    let mut s = String::new();
    s.push_str(
        "| Series | Points | Slope, decades of `I_BD` per decade of limit | Line at a 100 µA limit |\n",
    );
    s.push_str("|---|---|---|---|\n");
    let _ = writeln!(
        s,
        "{}",
        row("simulated medians, five limits", slope(results))
    );
    let _ = writeln!(
        s,
        "{}",
        row(
            "simulated medians, the four two-sided limits",
            slope(results.iter().filter(|r| r.limit.two_sided()))
        )
    );
    let _ = writeln!(
        s,
        "{}",
        row(
            "measured midpoints, the four two-sided limits",
            measured_slope()
        )
    );
    let _ = writeln!(
        s,
        "\nOffset, simulated median minus measured midpoint, at the four two-sided limits: {}.",
        offsets(results)
            .iter()
            .map(|(l, d)| format!("{}: {d:+.2}", amps(l.i_lim)))
            .collect::<Vec<_>>()
            .join(", ")
    );
    s
}

/// Why a limit has no median, for a table cell.
fn outcome(r: &LimitResult) -> String {
    match r.error {
        Some(e) if r.failed == r.runs => format!("failed: {}", e.short()),
        Some(e) => format!(
            "unavailable; {} of {} failed ({})",
            r.failed,
            r.runs,
            e.short()
        ),
        None => format!("unavailable; {} unfinished of {}", r.unfinished, r.runs),
    }
}

/// The sensitivity table: each variant's median against the baseline.
#[must_use]
pub fn render_sensitivity(baseline: &[LimitResult], variants: &[Variant]) -> String {
    let mut s = String::new();
    s.push_str("| Variant | 10 µA | 65 µA | 130 µA | 0.95 mA | 30 mA |\n");
    s.push_str("|---|---|---|---|---|---|\n");
    for v in variants {
        let cells: Vec<String> = v
            .results
            .iter()
            .zip(baseline)
            .map(|(r, b)| {
                let Some(q) = r.leakage else {
                    return outcome(r);
                };
                let ratio = b
                    .leakage
                    .filter(|bq| bq.p50 > 0.0)
                    .map_or_else(String::new, |bq| {
                        format!("; {} of baseline", times(q.p50 / bq.p50))
                    });
                format!("{}{ratio}; {}", amps(q.p50), r.verdict().short())
            })
            .collect();
        let _ = writeln!(s, "| {} | {} |", v.name, cells.join(" | "));
    }
    for v in variants
        .iter()
        .filter(|v| v.inputs.g_c != Inputs::BASELINE.g_c)
    {
        let starts = v
            .results
            .iter()
            .map(|r| format!("{}: {}", amps(r.i_lim()), volts(r.v_start)));
        let _ = writeln!(
            s,
            "
Initial spot voltages for `{}` at fixed `G_BD0 = I_lim / V_engage` (first sample): {}.",
            v.name,
            starts.collect::<Vec<_>>().join(", ")
        );
    }
    s
}

/// A branch name for the tables.
fn branch_name(branch: Option<SpotBranch>) -> &'static str {
    match branch {
        Some(SpotBranch::Qpc) => "QPC",
        Some(SpotBranch::Ohmic) => "ohmic",
        None => "none",
    }
}

fn volts(v: Option<f64>) -> String {
    v.map_or_else(|| "unavailable".to_owned(), |x| format!("{x:.5} V"))
}

fn kelvin(t: f64) -> String {
    if t.is_finite() {
        format!("{t:.0} K")
    } else {
        "none".to_owned()
    }
}

/// The two-law comparison of #857: the ohmic baseline against each coupled
/// run of [`coupled_runs`], limit by limit, with the measured entry. The
/// verdict on each coupled median is against the P10 to P90 range, or the
/// strict lower bound at `30 mA`. A limit without a median shows its run
/// outcomes and the reason. The branch cell is the spot's at the first stress
/// sample, at the stop and at the read, with "crossed" when it changed branch
/// between the first sample and the stop; at the baseline every spot is
/// ohmic throughout.
#[must_use]
pub fn render_coupled(
    baseline: &[LimitResult],
    runs: &[(&str, Inputs, Vec<LimitResult>)],
) -> String {
    let mut s = String::new();
    for (name, inputs, results) in runs {
        debug_assert_eq!(inputs.law, SpotLaw::Coupled);
        if !s.is_empty() {
            s.push('\n');
        }
        let _ = writeln!(
            s,
            "**{}** (coupled contact, `g_c` = {} G0).",
            name,
            g_c_text(inputs.g_c)
        );
        s.push_str("\n| Limit | Measured `I_BD` at 1.2 V, P10 to P90 | Ohmic median | Coupled median | Coupled / ohmic | Verdict on the coupled median | Spot branch: first sample, stop, read | `t_stop` | `T_spot` at the stop | stopped / unfinished / failed |\n");
        s.push_str("|---|---|---|---|---|---|---|---|---|---|\n");
        for (b, c) in baseline.iter().zip(results) {
            debug_assert_eq!(b.limit, c.limit);
            let ohmic = b.leakage.map_or_else(|| outcome(b), |q| amps(q.p50));
            let branches = format!(
                "{} / {} / {}{}",
                branch_name(c.branches.start),
                branch_name(c.branches.stop),
                branch_name(c.branches.read),
                if c.branches.crossed() {
                    " (crossed)"
                } else {
                    ""
                }
            );
            let Some(q) = c.leakage else {
                let _ = writeln!(
                    s,
                    "| {} | {} | {ohmic} | {} | unavailable | unavailable | {branches} | none | none | {} / {} / {} |",
                    amps(c.i_lim()),
                    measured(&c.limit),
                    outcome(c),
                    c.stopped,
                    c.unfinished,
                    c.failed,
                );
                continue;
            };
            let ratio = b
                .leakage
                .filter(|bq| bq.p50 > 0.0)
                .map_or_else(String::new, |bq| times(q.p50 / bq.p50));
            let _ = writeln!(
                s,
                "| {} | {} | {ohmic} | {} | {ratio} | {} | {branches} | {} | {} | {} / {} / {} |",
                amps(c.i_lim()),
                measured(&c.limit),
                amps(q.p50),
                c.verdict().cell(),
                secs(c.t_stop),
                kelvin(c.t_spot),
                c.stopped,
                c.unfinished,
                c.failed,
            );
        }
        let starts = results
            .iter()
            .map(|r| format!("{}: {}", amps(r.i_lim()), volts(r.v_start)));
        let _ = writeln!(
            s,
            "
Initial spot voltages at fixed `G_BD0 = I_lim / V_engage` (first sample) in this run: {}.",
            starts.collect::<Vec<_>>().join(", ")
        );
    }
    s
}

/// A cut-off in units of `G0` for the tables: `1e10` or `1`.
fn g_c_text(g_c: f64) -> String {
    if g_c >= 1e4 {
        format!("{g_c:e}")
    } else {
        format!("{g_c}")
    }
}

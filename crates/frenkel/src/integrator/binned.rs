//! Binned selection on [`super::Path::BinnedHazards`] (issue #243): composition-rejection
//! over static temperature bins.
//!
//! [`super::Problem::with_binned_selection`] runs the last case above (a `General`
//! law that declares [`GenerationRate::monotone_in_temperature`], a static
//! non-uniform `T_i`, a stress that is state-dependent and piecewise
//! constant, `δ = 0`, no Joule feedback) on [`super::Path::BinnedHazards`] instead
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
//!   [`super::Path::PerCellHazards`] at `δ = 0`: **exact in distribution, not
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
//!   [`super::Path::PerCellHazards`]; no check refuses such a problem.
//! - **No termination.** The bin bounds use the static `T_lo,b` and
//!   `T_hi,b`, which include cells that have already fired. If a monotone
//!   law returns rate 0 for every vacant cell while a bound is still
//!   positive, under a stress with an infinite end and no breakpoint left,
//!   every proposal is rejected and advances `t` by a finite `Δt`, so the
//!   loop never ends; [`super::Path::PerCellHazards`] returns "no breakdown" there.
//!   No in-tree law reaches this (`ThermochemicalE` is the only law that
//!   declares monotonicity, and its rate is strictly positive); a law added
//!   later must not return 0 for a vacant cell under the stress it is
//!   declared monotone for.
//!
//! The cost per event is `O(B + 1/a)` rate calls and draws (`B` bins,
//! acceptance `a`), independent of `K`; measured in
//! `docs/reports/m10-baseline.md`.
//! [`run_sample_with_proposals`](super::run_sample_with_proposals) reports the
//! proposals of a sample.
//!

use super::per_cell::bound_bin;
use super::{
    Drive, Event, Fields, GenerationRate, Report, SampleResult, Stress, StressFailure, Thermal,
    BOUND_BINS, BOUND_RATE_SLACK,
};
use crate::percolation::Detector;
use crate::rng::{stream, uniform};

/// One temperature bin of [`super::Path::BinnedHazards`]: its vacant dielectric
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

/// [`super::Path::BinnedHazards`]: composition-rejection over static temperature
/// bins (module documentation, "Binned selection"; design
/// `docs/design/m10-events.md`, section 5.1). Every uniform of accepted
/// event `n` comes from `rng::stream(seed, sample, n)`. Returns the number of
/// proposals made.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(super) fn binned_hazards(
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

#[cfg(test)]
mod tests {
    use super::*;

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

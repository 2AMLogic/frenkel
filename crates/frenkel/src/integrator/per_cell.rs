//! The two per-cell integration paths, [`super::Path::PerCellHazards`] and
//! [`super::Path::PerCellTimeChange`], with their shared helpers.
//!
//! This is the fourth slice of the module-directory split that issue #333
//! opened and issues #543 and #568 continued: [`super::Path::BinnedHazards`]
//! lives in `binned.rs`, the error enums in `error.rs` and the cumulative-clock
//! check in `cumulative.rs`. Nothing here is `pub`: the two path functions and
//! the two bound helpers are `pub(super)` for their call sites in the parent
//! module, and the rest is private to this file.

use super::{
    charge_until, integrate, invert, overlay, power_moved, Event, Feedback, Fields, Report,
    SampleResult, Stress, BOUND_RATE_SLACK, BOUND_TIME_SLACK,
};
use crate::kinetics::{Drive, GenerationRate};
use crate::numerics::GaussLegendre;
use crate::percolation::Detector;

/// The drive of cell `cell` (a lattice index) on [`super::Path::PerCellHazards`]
/// from the stress's drive `d`: its own temperature `T_i` (from
/// `temperatures`, the segment's field) and field `E(t) · E_i / E_ref`;
/// `None` for a conductor, which never fires.
fn cell_drive(
    d: &Drive,
    cell: usize,
    temperatures: Option<&[f64]>,
    fields: Option<Fields<'_>>,
    cell_drives: Option<&[Drive]>,
) -> Option<Drive> {
    let mut d = *d;
    if let Some(c) = cell_drives {
        d = overlay(d, &c[cell]);
    }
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
        || opt(old.injected_flux, new.injected_flux)
        || opt(old.carrier_energy, new.carrier_energy)
}

/// [`super::Path::PerCellHazards`]: one unconsumed hazard `E_i − H_i` per vacant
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
pub(super) fn per_cell_hazards<V: Fn(u32) -> f64>(
    stress: &dyn Stress,
    law: &dyn GenerationRate,
    cells: usize,
    temperatures: Option<&[f64]>,
    fields: Option<Fields<'_>>,
    cell_drives: Option<&[Drive]>,
    cell_weights: Option<&[f64]>,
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
    let (mut t, mut q, mut n) = (0.0_f64, 0.0_f64, 0_u32);
    let mut drive = match stress.try_drive_at(t, &[]) {
        Ok(d) => d,
        Err(failure) => {
            result.stress_failure = Some(failure);
            return;
        }
    };
    let has_current = drive.current_density.is_some();
    report.check(&drive);
    let mut checked = drive;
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
            let Some(d) = cell_drive(&drive, c, temps.as_deref(), fields, cell_drives) else {
                continue;
            };
            // The weight of a cell (a positive finite `f64`, `1` where the
            // map has none) multiplies its rate: the same product in every
            // sample and on every thread.
            *rate = law.rate(&d) * cell_weights.map_or(1.0, |w| w[c]);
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

/// The bin of the early-exit bound that holds a cell at temperature `t`:
/// `bins` bins of equal width in `T` from `min` to `max`. The setup check
/// ([`envelope_holds`]), the integrator ([`per_cell_time_change`]) and the
/// binned selection ([`super::binned_hazards`]) all use this one function, so they
/// see the same bins.
pub(super) fn bound_bin(t: f64, min: f64, max: f64, bins: usize) -> usize {
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss
    )]
    let b = ((t - min) / (max - min) * bins as f64) as usize;
    b.min(bins - 1)
}

/// The setup check of the early-exit bound of [`super::Path::PerCellTimeChange`]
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
pub(super) fn envelope_holds(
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

/// A solved firing time on [`super::Path::PerCellTimeChange`], ordered by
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

/// [`super::Path::PerCellTimeChange`]: the random time change `Γ_i(τ_i) = E_i`
/// of every cell, solved lazily behind the early-exit bound with `bins`
/// temperature bins when `bins` is `Some` (at least 1), and for every cell
/// when it is `None` (module documentation, "Per-cell temperature"). The
/// result does not depend on `bins` as long as the envelope assumption holds
/// for that bin count at every drive (the public path checks it, by spot
/// check, for [`super::BOUND_BINS`] only). Returns the number of root solves, the
/// cost the bound saves (design note section 5.4).
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(super) fn per_cell_time_change<V: Fn(u32) -> f64>(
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
    report.check_until(stress, breakpoints, stop);
    if let Some(t) = t_bd {
        result.t_bd = Some(t);
        if has_current {
            result.q_bd = Some(charge_until(gl, stress, breakpoints, t));
        }
    }
    solves
}

#[cfg(test)]
mod tests {
    use super::super::*;
    use super::*;
    use crate::kinetics::{Bounds, DriveKind, NamedParameter, Quantity};
    use crate::lattice::NeighbourRule;
    use crate::parameter::Parameter;

    fn lattice(lateral: u32, layers: u32) -> Lattice {
        crate::testing::lattice_with(1.0e-9, lateral, layers).unwrap()
    }

    /// rate = λ · E / 1 GV/m, read from the field: separable, and with no
    /// claim on the temperature (the default `General`), so that a
    /// non-uniform temperature field picks [`Path::PerCellTimeChange`].
    struct Flat {
        lambda: f64,
        params: [NamedParameter; 1],
    }

    impl Flat {
        fn new(lambda: f64) -> Self {
            Self {
                lambda,
                params: [NamedParameter {
                    name: "lambda_ref",
                    parameter: Parameter::assumed(lambda, "1/s"),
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
            true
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

    /// The thermochemical E test law of `tests/integrator_thermal.rs`
    /// (`assumed`, `docs/data-provenance.md`).
    fn thermochemical() -> crate::kinetics::thermochemical_e::ThermochemicalE {
        let k = crate::constants::BOLTZMANN.value();
        let a = |v: f64, u: &'static str| Parameter::assumed(v, u);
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

    /// The #141 left-limit rule on the per-cell path, mirroring the test of
    /// the same name in the parent module: the breakpoint validity sweep is
    /// the same code on both random time change paths.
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
        // Two cells in one column, at different temperatures, so the
        // problem takes the per-cell path; both must fire to break down.
        let l = lattice(1, 2);
        let gl = gauss_legendre();
        let law = Flat::new(1.0);
        let with = Sawtooth { left_limit: true };
        let p = Problem::new(l, NeighbourRule::Face, &law, &with)
            .unwrap()
            .with_temperatures(&[300.0, 310.0])
            .unwrap();
        assert_eq!(p.path(), Path::PerCellTimeChange);
        // E = 0.3 for both cells: Γ(0.1) = 0.15, then rate 1 -> t_BD = 0.25,
        // past the jump.
        let r = integrate_sample(&p, &gl, 0, 0, |_| 0.3, None, None);
        assert!((r.t_bd.unwrap() - 0.25).abs() < 1e-12);
        let reported: Vec<Quantity> = r.out_of_range.iter().map(|o| o.quantity).collect();
        assert_eq!(reported, [Quantity::Field]);
        assert_eq!(r.out_of_range[0].value, 2.0e9);
        // E = 0.05: breakdown before the breakpoint, peak never reached.
        let r = integrate_sample(&p, &gl, 0, 0, |_| 0.05, None, None);
        assert!(r.t_bd.unwrap() < 0.1);
        assert!(r.out_of_range.is_empty());
        // The default (right limit only) misses it, which is why a stress
        // with such a jump overrides `drive_before`.
        let without = Sawtooth { left_limit: false };
        let p = Problem::new(l, NeighbourRule::Face, &law, &without)
            .unwrap()
            .with_temperatures(&[300.0, 310.0])
            .unwrap();
        let r = integrate_sample(&p, &gl, 0, 0, |_| 0.3, None, None);
        assert!(r.out_of_range.is_empty());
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
}

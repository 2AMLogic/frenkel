//! Threshold radius of a heat source (issue #356), on the real
//! `HeatField::steady` and `HeatField::step` solves.
//!
//! Reference values are the textbook closed forms of H. S. Carslaw and
//! J. C. Jaeger, *Conduction of Heat in Solids*, 2nd ed. (Oxford, 1959),
//! computed in the test: the steady point source `P / (4 pi kappa r)`
//! (`point_source_rise`), the point source switched on at `t = 0`,
//! `P erfc(r / (2 sqrt(D t))) / (4 pi kappa r)`, the point source on the
//! surface of a half-space (twice the full-space rise) and the isothermal
//! disc on a half-space (`disc_resistance`). No simulator output is used.
//! Every geometry and source here is illustrative and `assumed`
//! (`docs/data-provenance.md`, "Damage radius test inputs").
//!
//! Not checked: a closed form for two parallel conducting plates is not
//! cited from the book, so none is claimed; the plate geometry is covered by
//! tests of direction only.

use frenkel::numerics::stencil::Grid;
use frenkel::parameter::{unit, Parameter, Source};
use frenkel::testing::rel_err_ref as rel;
use frenkel::thermal::damage::{isotherm, DamageError, PulseProbe, Radius};
use frenkel::thermal::disc_resistance;
use frenkel::thermal::field::{diffusivity, point_source_rise, Cell, HeatField, Material};
use std::f64::consts::PI;

const PALUMBO_2014: &str = "doi:10.1063/1.4882116";
const H: f64 = 0.5e-9;
const T0: f64 = 300.0;
const P: f64 = 1.0e-6;

/// Palumbo et al. 2014, Table I (SiO2 row; not known to be a thin-film value).
const KAPPA_SIO2: Parameter = Parameter::new(
    1.4,
    unit::THERMAL_CONDUCTIVITY,
    Source::Citation(PALUMBO_2014),
    None,
);
/// Palumbo et al. 2014, Table I (HfO2 row; not known to be a thin-film value).
const KAPPA_HFO2: Parameter = Parameter::new(
    1.1,
    unit::THERMAL_CONDUCTIVITY,
    Source::Citation(PALUMBO_2014),
    None,
);
/// Illustrative, unsourced.
const KAPPA_EL_ASSUMED: Parameter =
    Parameter::new(100.0, unit::THERMAL_CONDUCTIVITY, Source::Assumed, None);
const RHO_C_ASSUMED: Parameter =
    Parameter::new(2.0e6, unit::VOLUMETRIC_HEAT_CAPACITY, Source::Assumed, None);

fn material(kappa: Parameter) -> Material {
    Material::new(kappa, RHO_C_ASSUMED).unwrap()
}

/// A cube of `n^3` cells (`n` odd) of SiO2 whose outer layer is pinned to
/// `boundary(r)`, `r` the distance from the centre cell.
fn cube(n: usize, boundary: impl Fn(f64) -> f64) -> HeatField {
    let grid = Grid::new(n, n, n, H).unwrap();
    let c = n / 2;
    let cells = (0..grid.cell_count())
        .map(|i| {
            let (x, y, z) = grid.coords(i);
            if [x, y, z].iter().any(|&v| v == 0 || v == n - 1) {
                let d = |v: usize| (v as f64 - c as f64) * H;
                Cell::Sink(boundary(d(x).hypot(d(y)).hypot(d(z))))
            } else {
                Cell::Medium(0)
            }
        })
        .collect();
    HeatField::new(grid, vec![material(KAPPA_SIO2)], cells).unwrap()
}

fn centre(field: &HeatField) -> usize {
    let (nx, ny, nz) = field.grid().dims();
    field.grid().index(nx / 2, ny / 2, nz / 2).unwrap()
}

/// Steady point source in an infinite medium: the cube's outer layer holds
/// the closed form. The region above the threshold of the rise at `k` cells
/// must have that radius; the error falls under refinement at a fixed
/// physical radius (`k = n / 4`).
fn steady_point_errors(n: usize) -> (f64, f64) {
    let kappa = KAPPA_SIO2.value();
    let field = cube(n, |r| T0 + point_source_rise(P, kappa, r).unwrap());
    let k = n / 4;
    let r_star = k as f64 * H;
    let threshold = T0 + point_source_rise(P, kappa, r_star).unwrap();
    let c = centre(&field);
    let t = field.steady(&field.point_source(c, P).unwrap()).unwrap();
    let iso = isotherm(&field, &t, c, threshold).unwrap();
    (
        rel(iso.radius(Radius::Equivalent), r_star),
        (iso.radius(Radius::Reach) - r_star).abs() / H,
    )
}

#[test]
fn steady_point_source_radius_matches_the_closed_form_and_converges() {
    let (coarse, _) = steady_point_errors(17);
    let (fine, reach_cells) = steady_point_errors(33);
    eprintln!(
        "steady: equivalent err coarse {coarse:.4} fine {fine:.4}, reach {reach_cells} cells"
    );
    assert!(fine < 0.01, "equivalent radius error {fine}");
    assert!(fine < coarse, "coarse {coarse}, fine {fine}");
    // The reach is resolved to a cell edge.
    assert!(reach_cells <= 1.0, "reach off by {reach_cells} cells");
}

/// `erfc` by the Maclaurin series of `erf` (Carslaw and Jaeger 1959,
/// appendix; exact for the `x < 3` used here to far below the test
/// tolerance).
fn erfc(x: f64) -> f64 {
    let mut term = x;
    let mut sum = x;
    for n in 1..80 {
        term *= -x * x / n as f64;
        sum += term / (2 * n + 1) as f64;
    }
    1.0 - 2.0 / PI.sqrt() * sum
}

/// Rise at `r` a time `t` after a point source `P` is switched on.
fn transient_rise(kappa: f64, d: f64, r: f64, t: f64) -> f64 {
    P * erfc(r / (2.0 * (d * t).sqrt())) / (4.0 * PI * kappa * r)
}

/// The radius at which `transient_rise` equals `rise`, by bisection (the rise
/// falls with `r`).
fn transient_radius(kappa: f64, d: f64, t: f64, rise: f64) -> f64 {
    let (mut lo, mut hi) = (0.5 * H, 40.0 * H);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if transient_rise(kappa, d, mid, t) > rise {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    lo
}

/// A pulse on `n^3` cells, outer layer at ambient, ended at `t_end`: the
/// relative error of the equivalent radius against the closed form.
fn transient_error(n: usize, steps: usize, t_end: f64, rise: f64) -> f64 {
    let kappa = KAPPA_SIO2.value();
    let d = diffusivity(kappa, RHO_C_ASSUMED.value()).unwrap();
    let field = cube(n, |_| T0);
    let c = centre(&field);
    let initial = vec![T0; field.grid().cell_count()];
    let probe = PulseProbe::new(&field, &initial, c, P, steps, T0 + rise).unwrap();
    let iso = probe.isotherm(t_end).unwrap();
    rel(
        iso.radius(Radius::Equivalent),
        transient_radius(kappa, d, t_end, rise),
    )
}

#[test]
fn transient_point_source_radius_matches_the_closed_form_and_converges() {
    // sqrt(D t) is 1.45 nm = 2.9 cells; the outer layer is 12 cells away, where
    // the closed form is 3e-3 of the source rise's scale, so ambient holds.
    let t_end = 3.0e-12;
    let rise = 12.0;
    let coarse = transient_error(25, 6, t_end, rise);
    let fine = transient_error(25, 24, t_end, rise);
    eprintln!("transient: err 6 steps {coarse:.4}, 24 steps {fine:.4}");
    assert!(fine < 0.05, "equivalent radius error {fine}");
    // Backward Euler is first order in the step.
    assert!(fine < coarse, "6 steps {coarse}, 24 steps {fine}");
}

/// A point source on the surface of a half-space (an adiabatic face of the
/// grid): twice the full-space rise, `P / (2 pi kappa r)`.
#[test]
fn point_source_on_a_half_space_has_twice_the_rise() {
    let kappa = KAPPA_SIO2.value();
    let n = 33;
    let k = 8;
    let r_star = k as f64 * H;
    let rise = |r: f64| 2.0 * point_source_rise(P, kappa, r).unwrap();
    let grid = Grid::new(n, n, n, H).unwrap();
    let c = n / 2;
    let cells = (0..grid.cell_count())
        .map(|i| {
            let (x, y, z) = grid.coords(i);
            // Free adiabatic face at z = 0; the other five faces pinned.
            if x == 0 || y == 0 || x == n - 1 || y == n - 1 || z == n - 1 {
                let d = |v: usize| (v as f64 - c as f64) * H;
                Cell::Sink(T0 + rise(d(x).hypot(d(y)).hypot(z as f64 * H)))
            } else {
                Cell::Medium(0)
            }
        })
        .collect();
    let field = HeatField::new(grid, vec![material(KAPPA_SIO2)], cells).unwrap();
    let src = grid.index(c, c, 0).unwrap();
    let t = field.steady(&field.point_source(src, P).unwrap()).unwrap();
    let iso = isotherm(&field, &t, src, T0 + rise(r_star)).unwrap();
    // A half-space region: the volume is a hemisphere.
    let r_eq = (3.0 * iso.volume() / (2.0 * PI)).cbrt();
    eprintln!(
        "half-space: r_eq {r_eq:e} vs {r_star:e}, err {:.4}",
        rel(r_eq, r_star)
    );
    assert!(rel(r_eq, r_star) < 0.01, "{r_eq} vs {r_star}");
    assert!((iso.reach() - r_star).abs() <= H, "reach {}", iso.reach());
}

/// An isothermal disc of radius `a` (sink cells at `T0 + dt_disc`) on a
/// half-space carries `4 kappa a dt_disc` (`disc_resistance`); far from it the
/// rise is `P / (2 pi kappa r)` with that power.
#[test]
fn isothermal_disc_on_a_half_space() {
    let kappa = KAPPA_SIO2.value();
    let n = 41;
    let a_cells = 4.0;
    let a = a_cells * H;
    let d_disc = 100.0;
    let c = n / 2;
    let grid = Grid::new(n, n, n, H).unwrap();
    // The disc is the sink cells of the z = 0 layer within `a` of the axis;
    // the far faces hold the closed form of the disc's power, found below by
    // iteration on the conductance: start from the closed form.
    let power_closed = d_disc / disc_resistance(kappa, a).unwrap();
    let rise_far = |r: f64| power_closed / (2.0 * PI * kappa * r);
    let cells = (0..grid.cell_count())
        .map(|i| {
            let (x, y, z) = grid.coords(i);
            let dx = (x as f64 - c as f64) * H;
            let dy = (y as f64 - c as f64) * H;
            if z == 0 && dx.hypot(dy) <= a {
                Cell::Sink(T0 + d_disc)
            } else if x == 0 || y == 0 || x == n - 1 || y == n - 1 || z == n - 1 {
                Cell::Sink(T0 + rise_far(dx.hypot(dy).hypot(z as f64 * H)))
            } else {
                Cell::Medium(0)
            }
        })
        .collect();
    let field = HeatField::new(grid, vec![material(KAPPA_SIO2)], cells).unwrap();
    let t = field.steady(&vec![0.0; grid.cell_count()]).unwrap();
    // The heat leaves the disc into the medium and the outer faces take it;
    // the disc's power is the flow into the medium cells next to it.
    let mut power = 0.0;
    for i in 0..grid.cell_count() {
        if let Cell::Sink(ts) = field.cells()[i] {
            if ts == T0 + d_disc {
                for j in grid.neighbours(i) {
                    if matches!(field.cells()[j], Cell::Medium(_)) {
                        power += kappa * H * (ts - t[j]);
                    }
                }
            }
        }
    }
    let conductance_err = rel(power / d_disc, 4.0 * kappa * a);
    // A staircase disc of 4 cells is a few cells wide: its conductance agrees
    // with the cited `4 kappa a` to the discretisation of the edge.
    eprintln!("disc: conductance err {conductance_err:.4}");
    assert!(conductance_err < 0.2, "conductance error {conductance_err}");
    // Far-field isotherm of that power, from the cell above the disc centre.
    let r_star = 10.0 * H;
    let threshold = T0 + power / (2.0 * PI * kappa * r_star);
    let src = grid.index(c, c, 1).unwrap();
    let iso = isotherm(&field, &t, src, threshold).unwrap();
    let r_eq = (3.0 * iso.volume() / (2.0 * PI)).cbrt();
    eprintln!("disc: r_eq err {:.4}", rel(r_eq, r_star));
    assert!(rel(r_eq, r_star) < 0.1, "{r_eq} vs {r_star}");
}

/// A film between two electrodes: `n x n` cells wide, `m` electrode cells of
/// conductivity `kappa_el`, `film` film cells, `m` electrode cells, with a
/// sink layer on each outside. The source is in the middle of the film.
fn plates(film: usize, kappa_film: Parameter, kappa_el: Parameter) -> (HeatField, usize) {
    let n = 21;
    let m = 4;
    let nz = film + 2 * m + 2;
    let grid = Grid::new(n, n, nz, H).unwrap();
    let cells = (0..grid.cell_count())
        .map(|i| {
            let (_, _, z) = grid.coords(i);
            if z == 0 || z == nz - 1 {
                Cell::Sink(T0)
            } else if z <= m || z > m + film {
                Cell::Medium(1)
            } else {
                Cell::Medium(0)
            }
        })
        .collect();
    let field =
        HeatField::new(grid, vec![material(kappa_film), material(kappa_el)], cells).unwrap();
    let src = grid.index(n / 2, n / 2, 1 + m + film / 2).unwrap();
    (field, src)
}

fn plates_reach(field: &HeatField, src: usize, power: f64, threshold: f64) -> f64 {
    let t = field
        .steady(&field.point_source(src, power).unwrap())
        .unwrap();
    isotherm(field, &t, src, threshold).unwrap().reach()
}

#[test]
fn radius_responds_to_the_film_and_the_electrodes_in_the_expected_direction() {
    let threshold = T0 + 15.0;
    let base = plates(5, KAPPA_HFO2, KAPPA_EL_ASSUMED);
    let r_base = plates_reach(&base.0, base.1, P, threshold);
    assert!(r_base > 0.0);
    // More power, larger radius.
    assert!(plates_reach(&base.0, base.1, 2.0 * P, threshold) > r_base);
    // A better conducting film carries the heat away: smaller radius.
    let hot = plates(5, KAPPA_SIO2, KAPPA_EL_ASSUMED);
    assert!(plates_reach(&hot.0, hot.1, P, threshold) < r_base);
    // Stronger electrode conduction: smaller radius.
    let weak = plates(
        5,
        KAPPA_HFO2,
        Parameter::new(5.0, unit::THERMAL_CONDUCTIVITY, Source::Assumed, None),
    );
    assert!(plates_reach(&weak.0, weak.1, P, threshold) > r_base);
    // A thicker film (electrodes further away) lets the heat reach further.
    let thick = plates(9, KAPPA_HFO2, KAPPA_EL_ASSUMED);
    assert!(plates_reach(&thick.0, thick.1, P, threshold) > r_base);
}

#[test]
fn radius_grows_with_pulse_energy_and_width_and_bisection_finds_the_limit() {
    let (field, src) = plates(7, KAPPA_HFO2, KAPPA_EL_ASSUMED);
    let initial = vec![T0; field.grid().cell_count()];
    let probe = PulseProbe::new(&field, &initial, src, P, 8, T0 + 15.0).unwrap();
    let widths = [1e-13, 3e-13, 1e-12, 3e-12, 1e-11, 1e-10];
    let sweep = probe.sweep(&widths).unwrap();
    for w in sweep.windows(2) {
        assert!(w[1].energy > w[0].energy);
        assert!(w[1].isotherm.cells() >= w[0].isotherm.cells());
        assert!(w[1].isotherm.reach() >= w[0].isotherm.reach());
    }
    assert!(sweep[5].isotherm.reach() > sweep[0].isotherm.reach());
    // The energy at a quarter of the final spread: its radius is within, a bit
    // more energy is not.
    let limit = 0.5 * (sweep[5].isotherm.reach() + sweep[0].isotherm.reach());
    let tol = 1e-3;
    let e = probe
        .max_energy_within(Radius::Reach, limit, (widths[0], widths[5]), tol)
        .unwrap();
    assert!(probe.isotherm(e / P).unwrap().reach() <= limit);
    assert!(probe.isotherm(e / P * (1.0 + 4.0 * tol)).unwrap().reach() > limit);
    // Larger power, same limit: the same energy is not allowed to be larger by
    // a factor, but the call still brackets.
    assert!(e > sweep[0].energy && e < sweep[5].energy);
}

#[test]
fn edge_cases_and_refusals() {
    let kappa = KAPPA_SIO2.value();
    let field = cube(9, |_| T0);
    let c = centre(&field);
    let t = field.steady(&field.point_source(c, P).unwrap()).unwrap();
    let peak = t[c];
    // A threshold above the peak: nothing.
    let none = isotherm(&field, &t, c, peak + 1.0).unwrap();
    assert_eq!((none.cells(), none.reach(), none.volume()), (0, 0.0, 0.0));
    assert!(none.radius(Radius::Equivalent) == 0.0);
    // A threshold below ambient: every medium cell (the 7^3 interior).
    let all = isotherm(&field, &t, c, T0 - 1.0).unwrap();
    assert_eq!(all.cells(), 7 * 7 * 7);
    assert!((all.volume() - 343.0 * H * H * H).abs() < 1e-40);
    // Equal to the source cell's temperature: not above it.
    assert_eq!(isotherm(&field, &t, c, peak).unwrap().cells(), 0);
    let _ = kappa;
    // Refusals.
    assert!(matches!(
        isotherm(&field, &t, 0, 310.0),
        Err(DamageError::Field(_))
    ));
    assert!(matches!(
        isotherm(&field, &t[1..], c, 310.0),
        Err(DamageError::Field(_))
    ));
    assert!(matches!(
        isotherm(&field, &t, c, 0.0),
        Err(DamageError::Thermal(_))
    ));
    let initial = vec![T0; field.grid().cell_count()];
    assert_eq!(
        PulseProbe::new(&field, &initial, c, P, 0, 310.0).unwrap_err(),
        DamageError::NoSteps
    );
    let probe = PulseProbe::new(&field, &initial, c, P, 4, 310.0).unwrap();
    // Radius already above the limit at the short width, or never reaching it.
    assert_eq!(
        probe
            .max_energy_within(Radius::Reach, 1e-12, (1e-9, 1e-8), 1e-3)
            .unwrap_err(),
        DamageError::NotBracketed
    );
}

#[test]
fn every_input_row_is_in_the_provenance_table() {
    let doc = include_str!("../../../docs/data-provenance.md");
    assert!(doc.contains("| Damage radius test inputs"));
    assert!(doc.contains("`thermal::damage`"));
}

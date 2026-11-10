//! Lateral reach of the heating of a single conducting spot (issue #349,
//! milestone M5; report `docs/reports/m5-lateral-heating-reach.md`).
//!
//! A point heat source in the mid-plane of a dielectric film between two
//! electrode layers, solved with `HeatField::steady`. The temperature is
//! turned into the Arrhenius rate enhancement `h_i = exp[(E_a/k_B)(1/T_ref -
//! 1/T_i)]` with `LatticeOnGrid::weights`, and the *reach* is the lateral
//! distance, in the film mid-plane, at which `h_i` falls below
//! [`THRESHOLD`]. References are computed from the textbook point-source
//! formula (`field::point_source_rise`, Carslaw and Jaeger 1959), never from
//! simulator output. Film conductivity: Palumbo et al. 2014, Table I (not
//! known to be a thin-film value). Every other input is illustrative and
//! `assumed` (`docs/data-provenance.md`, "M5 lateral-reach inputs").
//!
//! Run `cargo test --test m5_lateral_heating_reach -- --nocapture` to print
//! the numbers quoted in the report.

mod common;

use common::{lattice_with, p};
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::numerics::stencil::Grid;
use frenkel::parameter::{unit, Parameter, Source};
use frenkel::thermal::coupling::LatticeOnGrid;
use frenkel::thermal::field::{point_source_rise, Cell, HeatField, Material};

/// Cell edge (m). Assumed.
const H: f64 = 0.5e-9;
/// Reference (ambient and electrode) temperature (K). Assumed.
const T_REF: f64 = 300.0;
/// Rate-enhancement factor that defines the edge of the heated region.
/// Assumed.
const THRESHOLD: f64 = 1.1;
/// Film thickness in cells (4 nm). Assumed.
const FILM_CELLS: usize = 8;
/// Electrode thickness in cells (2 nm), above the fixed-temperature layer.
const ELECTRODE_CELLS: usize = 4;
/// Activation energy (eV), through `PowerLaw::with_activation_energy`.
const E_A_EV: f64 = 1.0;
/// Joules per electronvolt (exact, 2019 SI).
const J_PER_EV: f64 = 1.602_176_634e-19;
/// Film conductivity: HfO2, Palumbo, Lombardo and Eizenberg 2014, Table I.
const KAPPA_HFO2: f64 = 1.1;
/// Electrode conductivity, W/(m K). Assumed.
const KAPPA_EL: f64 = 100.0;
/// Volumetric heat capacity (unused by the steady solve), J/(m^3 K). Assumed.
const RHO_C: f64 = 2.0e6;

fn kappa_param(v: f64, src: Source) -> Parameter {
    Parameter::new(v, unit::THERMAL_CONDUCTIVITY, src, None)
}

fn material(v: f64, src: Source) -> Material {
    Material::new(
        kappa_param(v, src),
        Parameter::new(RHO_C, unit::VOLUMETRIC_HEAT_CAPACITY, Source::Assumed, None),
    )
    .unwrap()
}

/// One stack: film thickness and electrode conductivity.
#[derive(Clone, Copy)]
struct Stack {
    film_cells: usize,
    kappa_film: f64,
    kappa_el: f64,
    /// Lateral side in cells (odd, so the source column is central).
    side: usize,
}

/// The weights along the +x axis of the film mid-plane (index 0 is the
/// source column) for a spot of `power` W.
fn axis_weights(s: Stack, power: f64) -> Vec<f64> {
    let film_src = if (s.kappa_film - KAPPA_HFO2).abs() < 1e-12 {
        Source::Citation("doi:10.1063/1.4882116")
    } else {
        Source::Assumed
    };
    let materials = vec![
        material(s.kappa_film, film_src),
        material(s.kappa_el, Source::Assumed),
    ];
    let nz = 2 * (ELECTRODE_CELLS + 1) + s.film_cells;
    let grid = Grid::new(s.side, s.side, nz, H).unwrap();
    let mut cells = vec![Cell::Medium(0); grid.cell_count()];
    for z in 0..nz {
        let film_lo = ELECTRODE_CELLS + 1;
        let film_hi = film_lo + s.film_cells;
        let cell = if z == 0 || z == nz - 1 {
            Cell::Sink(T_REF)
        } else if z < film_lo || z >= film_hi {
            Cell::Medium(1)
        } else {
            Cell::Medium(0)
        };
        for y in 0..s.side {
            for x in 0..s.side {
                cells[grid.index(x, y, z).unwrap()] = cell;
            }
        }
    }
    let heat = HeatField::new(grid, materials, cells).unwrap();
    let lattice = lattice_with(H, s.side as u32, s.film_cells as u32);
    let map = LatticeOnGrid::new(lattice, &heat, ELECTRODE_CELLS + 1).unwrap();
    let c = s.side / 2;
    let zmid = ELECTRODE_CELLS + 1 + s.film_cells / 2;
    let src = grid.index(c, c, zmid).unwrap();
    let t = heat
        .steady(&heat.point_source(src, power).unwrap())
        .unwrap();
    let law = PowerLaw::with_activation_energy(4.0e-9, p(E_A_EV * J_PER_EV, "J")).unwrap();
    let w = map.weights(&t, &law, T_REF).unwrap();
    (0..=c)
        .map(|dx| {
            let lat = lattice
                .index((c + dx) as u32, c as u32, (s.film_cells / 2) as u32)
                .unwrap();
            w[lat as usize].unwrap()
        })
        .collect()
}

/// Distance (m) from the source cell centre where the weight crosses
/// [`THRESHOLD`], by linear interpolation of `ln w` between cell centres.
/// `None` if the weight never drops below it on the axis.
fn reach(w: &[f64]) -> Option<f64> {
    let k = w.iter().position(|&x| x < THRESHOLD)?;
    if k == 0 {
        return Some(0.0);
    }
    let (a, b) = (w[k - 1].ln(), w[k].ln());
    let frac = (a - THRESHOLD.ln()) / (a - b);
    Some(((k - 1) as f64 + frac) * H)
}

fn stack(side: usize) -> Stack {
    Stack {
        film_cells: FILM_CELLS,
        kappa_film: KAPPA_HFO2,
        kappa_el: KAPPA_EL,
        side,
    }
}

/// Powers of the study (W). The reach is a function of the spot power.
const POWERS: [f64; 4] = [1e-7, 1e-6, 1e-5, 1e-4];
/// Base lateral side (cells, 30 nm) and the doubled one.
const SIDE: usize = 61;

fn reach_of(s: Stack, power: f64) -> f64 {
    reach(&axis_weights(s, power)).expect("the weight drops below the threshold inside the domain")
}

#[test]
fn reach_is_a_function_of_the_spot_power() {
    let r: Vec<f64> = POWERS.iter().map(|&pw| reach_of(stack(SIDE), pw)).collect();
    for (pw, r) in POWERS.iter().zip(&r) {
        println!("P = {pw:.0e} W: reach = {:.2} nm", r * 1e9);
    }
    assert!(
        r.windows(2).all(|w| w[1] > w[0]),
        "reach grows with power: {r:?}"
    );
    // The film is 4 nm thick between sinks, so the decay is screened: the
    // reach grows by a roughly fixed length per decade of power (the
    // unscreened 1/r law would multiply it by 1000 over these 3 decades).
    assert!(r[3] < 10.0 * r[0], "screened, not 1/r: {r:?}");
}

#[test]
fn reach_does_not_depend_on_the_lateral_domain_size() {
    for &pw in &POWERS {
        let a = reach_of(stack(SIDE), pw);
        let b = reach_of(stack(2 * SIDE - 1), pw);
        println!(
            "P = {pw:.0e} W: {:.3} nm (side {SIDE}) vs {:.3} nm (side {})",
            a * 1e9,
            b * 1e9,
            2 * SIDE - 1
        );
        assert!((a - b).abs() < 0.01 * b, "P = {pw:e}: {a:e} vs {b:e}");
    }
}

#[test]
fn reach_shrinks_with_a_closer_or_stronger_sink() {
    let pw = 1e-5;
    let base = reach_of(stack(SIDE), pw);
    // Sinks twice as close (a film half as thick).
    let thin = reach_of(
        Stack {
            film_cells: FILM_CELLS / 2,
            ..stack(SIDE)
        },
        pw,
    );
    // A better-conducting electrode between the film and the sink.
    let strong = reach_of(
        Stack {
            kappa_el: 10.0 * KAPPA_EL,
            ..stack(SIDE)
        },
        pw,
    );
    // A poorer one.
    let weak = reach_of(
        Stack {
            kappa_el: KAPPA_EL / 10.0,
            ..stack(SIDE)
        },
        pw,
    );
    println!(
        "reach at 10 uW: base {:.2} nm, half film {:.2}, 10x kappa_el {:.2}, kappa_el/10 {:.2}",
        base * 1e9,
        thin * 1e9,
        strong * 1e9,
        weak * 1e9
    );
    assert!(thin < base);
    assert!(strong < base && base < weak);
}

/// In a uniform medium far from any sink the steady rise of a point source
/// follows `P / (4 pi kappa r)`. The additive offset of the distant sink
/// shell cancels in a difference of two radii on one axis, so the check is
/// on `T(r1) - T(r2)` against `point_source_rise(r1) - point_source_rise(r2)`.
/// The cells within three cell edges of the source are excluded: the source
/// is spread over one cell there.
#[test]
fn steady_profile_matches_the_point_source_closed_form() {
    let n = 65;
    let grid = Grid::new(n, n, n, H).unwrap();
    let mut cells = vec![Cell::Medium(0); grid.cell_count()];
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                if [x, y, z].iter().any(|&c| c == 0 || c == n - 1) {
                    cells[grid.index(x, y, z).unwrap()] = Cell::Sink(T_REF);
                }
            }
        }
    }
    let heat = HeatField::new(grid, vec![material(KAPPA_HFO2, Source::Assumed)], cells).unwrap();
    let c = n / 2;
    let power = 1e-6;
    let t = heat
        .steady(
            &heat
                .point_source(grid.index(c, c, c).unwrap(), power)
                .unwrap(),
        )
        .unwrap();
    let rise = |r: f64| point_source_rise(power, KAPPA_HFO2, r).unwrap();
    // The discretisation error of the cell-averaged source shrinks as the
    // radii grow (about 7 % at 3 and 6 cells, 1 % at 8 and 16): it is
    // required to shrink, and to be under 3 % from 5 cells on.
    let mut last = f64::INFINITY;
    for (k1, k2) in [(3usize, 6usize), (4, 8), (5, 10), (6, 12), (8, 16)] {
        let got = t[grid.index(c + k1, c, c).unwrap()] - t[grid.index(c + k2, c, c).unwrap()];
        let want = rise(k1 as f64 * H) - rise(k2 as f64 * H);
        let err = (got - want).abs() / want;
        println!(
            "r = {k1} and {k2} cells: {got:.3} K vs {want:.3} K ({:.1} %)",
            err * 100.0
        );
        assert!(err < last, "error shrinks with radius");
        last = err;
        if k1 >= 5 {
            assert!(err < 0.03, "{k1},{k2}: {got} vs {want}");
        }
    }
}

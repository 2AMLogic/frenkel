//! Inventory behind docs/design/m4-conduction.md §9, question 5 (#936).
//! All energies here are on the profile scale in eV, with E_F(L) = 0.
//! Sources and assumptions are recorded in docs/data-provenance.md.

use super::{
    double_barrier, dt, graded, monotone, polarity, profile, transmission_errors, DEEP, Q,
};
use frenkel::conduction::{
    ConductionLayer, DirectTunnelling, DtQuadrature, ElectrodeOffsets, Grading, ImageForce,
    InterfaceSteps, PotentialProfile, SupplyContacts,
};
use frenkel::constants::BOLTZMANN;
use frenkel::fields::{solve_stack_uncharged, solve_stack_uncharged_with_geometry, Geometry};
use frenkel::parameter::{Parameter, Source};
use frenkel::stack_validation::{
    COAXIAL_R_INNER, COAXIAL_STACK, COAXIAL_VOLTAGE, EPS_SWEEP, EPS_THICK, VOLTAGE,
};
use graded::graded;
use polarity::layer;

#[derive(Debug)]
struct Well {
    layer: usize,
    floor: f64, // propagation somewhere inside
    crest: f64, // propagation throughout
    rim: f64,   // lower of the two facing barrier edges
}

/// Require an inward drop at *both* interfaces. A field tilted against a
/// monotone staircase can make sawteeth without any such layer. Keep both
/// one-sided values at each interface, even after image-force subdivision.
fn wells(p: &PotentialProfile) -> Vec<Well> {
    let layers: Vec<_> = p.segments().chunk_by(|a, b| a.layer == b.layer).collect();
    let mut found = Vec::new();
    for w in layers.windows(3) {
        let inside = w[1];
        let left = w[0].last().unwrap().u_end;
        let right = w[2][0].u_start;
        let tol = 1e-12 * Q; // ignore roundoff at equal edges
        if left - inside[0].u_start <= tol || right - inside.last().unwrap().u_end <= tol {
            continue;
        }
        // All extrema of the piecewise-linear profile occur at endpoints.
        let edges = inside.iter().flat_map(|s| [s.u_start, s.u_end]);
        let floor = edges.clone().fold(f64::INFINITY, f64::min);
        let crest = edges.fold(f64::NEG_INFINITY, f64::max);
        let rim = left.min(right);
        if rim - floor > tol {
            found.push(Well {
                layer: inside[0].layer,
                floor: floor / Q,
                crest: crest / Q,
                rim: rim / Q,
            });
        }
    }
    found
}

fn profiles(bare: PotentialProfile) -> [PotentialProfile; 2] {
    let lowered = bare
        .with_image_force(&ImageForce::new(2.5).unwrap(), 200)
        .unwrap();
    [bare, lowered]
}

fn no_well(bare: PotentialProfile) {
    for p in profiles(bare) {
        let found = wells(&p);
        assert!(
            found.is_empty(),
            "{found:?} at {} V, {} segments",
            p.applied_voltage(),
            p.segments().len()
        );
    }
}

fn sweep(layers: &[ConductionLayer], voltages: &[f64]) {
    for &v in voltages {
        no_well(profile(layers, v));
    }
}

#[test]
fn gate_and_structure_examples() {
    // m8_polarity.rs, stack_mc_polarity.toml, stack_polarity.rs and polarity_validation.rs.
    let gate = [layer(2.0, 3.9, 3.0, 0.5), layer(2.0, 20.0, 1.5, 0.3)];
    sweep(
        &gate,
        &[-5.0, -4.0, -3.0, -2.0, -1.5, 1.5, 2.0, 3.0, 4.0, 5.0],
    );
    sweep(&[gate[1], gate[0]], &[-2.0, 2.0]);
    let mut flat = vec![layer(0.5, 3.9, 3.0, 0.5); 4];
    flat.push(gate[1]);
    sweep(&flat, &[2.0]);
    let geo = gate.map(|l| l.layer());
    let sol = solve_stack_uncharged(&geo, 2.0).unwrap();
    let shifted = ElectrodeOffsets::from_ev(0.0, Source::Assumed, 0.5, Source::Assumed).unwrap();
    no_well(PotentialProfile::with_electrodes(&gate, &sol, &shifted).unwrap());
    for v in [-2.0, 2.0] {
        radial(&gate, 20e-9, v, None);
    }
    // stack_radial.rs includes a built-in field, even at equilibrium.
    let built_in = ElectrodeOffsets::from_ev(0.3, Source::Assumed, -0.2, Source::Assumed).unwrap();
    for v in [-1.5, 0.0] {
        radial(&gate, 20e-9, v, Some(&built_in));
    }
    let sol = solve_stack_uncharged(&geo, -1.5).unwrap();
    no_well(PotentialProfile::with_electrodes(&gate, &sol, &built_in).unwrap());
    // structure_file.rs: run from the top of the JSON, HfO2 first.
    sweep(
        &[layer(2.0, 25.0, 1.5, 0.3), layer(1.0, 3.9, 3.0, 0.5)],
        &[2.0],
    );

    // m8_graded_film.rs, studies 1a and 1c. The other studies prescribe
    // delivered energies rather than solving a conduction profile.
    for n in [2, 3, 4, 6, 8, 12, 24] {
        let film = graded(
            6e-9,
            Grading::linear(3.0, 1.5),
            Grading::linear(0.5, 0.3),
            Grading::linear(3.9, 20.0),
            n,
        );
        sweep(&film, &[2.0]);
        if n == 6 {
            sweep(&film, &[3.0, 4.0, 5.0, 6.0, 6.5]);
        }
    }
}

// ImageForce is planar only. U is monotone in each logarithmic shell,
// so the same endpoint test applies to the bare radial profile.
fn radial(layers: &[ConductionLayer], radius: f64, v: f64, offsets: Option<&ElectrodeOffsets>) {
    let geo: Vec<_> = layers.iter().map(ConductionLayer::layer).collect();
    let shape = Geometry::coaxial_cylindrical(Parameter::assumed(radius, "m"));
    let sol = solve_stack_uncharged_with_geometry(&geo, shape, v).unwrap();
    let p = PotentialProfile::with_geometry(layers, &sol, offsets, None).unwrap();
    assert!(wells(&p).is_empty());
}

#[test]
fn assumed_gate_and_structure_profiles() {
    // No material identities for these field and rate fixtures. A common
    // illustrative barrier and mass exercise the geometry only.
    let film = |nm, eps| layer(nm, eps, 3.0, 0.5);
    for (nm, eps) in [(4.0, 4.0), (1.0, 8.0), (1.0, 4.0)] {
        sweep(&[film(1.0, 8.0), film(nm, eps)], &[VOLTAGE]);
    }
    for eps in EPS_SWEEP {
        for thick in [1.0, 4.0] {
            sweep(&[film(1.0, eps), film(thick, EPS_THICK)], &[VOLTAGE]);
        }
    }
    let shells = [film(1.0, 3.9), film(2.0, 22.0)];
    sweep(&shells, &[1.5]);
    for v in [-1.5, 0.0, 1.5] {
        radial(&shells, 10e-9, v, None);
    }
    let mc = [film(2.0, 5.0), film(3.0, 3.9)];
    sweep(&mc, &[2.0]);
    radial(&mc, 10e-9, 2.0, None);
    // The same five materials are left unspecified in the planar field
    // test (fields.rs) and the coaxial validation (stack_validation.rs).
    let five = COAXIAL_STACK.map(|l| graded::uniform(l.thickness, l.eps_r, 3.0, 0.5));
    sweep(&five, &[COAXIAL_VOLTAGE]);
    radial(&five, COAXIAL_R_INNER, COAXIAL_VOLTAGE, None);

    // For field-only SiO2/high-k and structure inputs, illustrate the
    // extra assumptions separately. RW15 Table 1 offsets to Si (materials.rs)
    // treated as barriers, high-k as HfO2, masses as in m8_polarity.rs.
    let il = |nm| layer(nm, 3.9, 3.2, 0.5);
    let hk = |nm, eps| layer(nm, eps, 1.4, 0.3);
    for nm in [1.0, 2.0, 3.0, 4.0] {
        sweep(&[il(nm), hk(1.0, 21.0)], &[5.0]);
    }
    for nm in [2.0, 3.0] {
        sweep(&[hk(nm, 25.0), il(1.0)], &[1.0]);
    }
}

#[test]
fn stepped_and_graded_barriers() {
    // Convergence and field checks in conduction_graded.rs.
    let u = Grading::uniform;
    sweep(&graded(3e-9, u(2.0), u(0.4), u(5.0), 7), &[0.5, 1.5, 3.0]);
    let eps = Grading {
        start: 2.0,
        end: 4.0,
        bow: 18.0,
    };
    sweep(&graded(4e-9, u(2.0), u(0.4), eps, 40), &[2.5]);
    for n in [8, 16, 32, 64, 128] {
        sweep(
            &graded(4e-9, Grading::parabolic(1.0, 1.5), u(0.4), u(8.0), n),
            &[3.0],
        );
    }
    // conduction_dt_window.rs and CLI conduction_window.rs use finer
    // triangles than Fig. 2.4, plus a one-sided ramp in the library.
    for face in [0.0, 1.0] {
        let half = |a, b| graded(10e-9, Grading::linear(a, b), u(0.3), u(10.0), 80);
        let mut triangle = half(face, 2.5);
        triangle.extend(half(2.5, face));
        let biases: &[f64] = if face == 0.0 {
            &[1.0, 4.0]
        } else {
            &[-1.0, 0.0, 0.5, 1.0]
        };
        sweep(&triangle, biases);
    }
    sweep(
        &graded(
            20e-9,
            Grading::linear(1.0, 2.5),
            u(0.3),
            Grading::linear(16.0, 4.0),
            160,
        ),
        &[-1.0],
    );

    // The graded radial case of stack_radial.rs.
    let mut shells = graded(4e-9, u(3.0), u(0.5), Grading::linear(3.9, 20.0), 10);
    shells.push(layer(2.0, 20.0, 1.5, 0.3));
    radial(&shells, 20e-9, 2.0, None);

    for (_, layers) in graded::four_stacks() {
        sweep(&layers, &[2.0, 3.0, 4.0]);
    }
    // Fig. 2.4, including the transport-model sweep. Lead depth changes
    // neither U nor the presence of a well. Both face choices are tested.
    for mass in [0.2, 0.3, 0.5, 0.7, 1.0] {
        for face in [0.0, 1.0] {
            for (_, layers) in graded::casperson_stacks(mass, 10.0, face) {
                sweep(&layers, &graded::FIG_V);
            }
        }
    }
    for (_, layers) in graded::casperson_stacks(0.3, 5.0, 0.0) {
        sweep(&layers, &[1.0, 2.0, 3.0, 4.0]);
    }
}

#[test]
fn asymmetric_stack_with_interface_steps() {
    // conduction_interface_steps.rs, including the reversed stack with
    // reversed and re-signed steps. Energies here are in eV.
    let check = |layers: &[ConductionLayer], (o, f), steps: [f64; 2], biases: &[f64]| {
        let geo: Vec<_> = layers.iter().map(ConductionLayer::layer).collect();
        let offsets = ElectrodeOffsets::from_ev(o, Source::Assumed, f, Source::Assumed).unwrap();
        let steps = InterfaceSteps::from_ev(&steps.map(|s| (s, Source::Assumed))).unwrap();
        for &v in biases {
            let sol = solve_stack_uncharged(&geo, v).unwrap();
            no_well(
                PotentialProfile::with_interface_steps(layers, &sol, Some(&offsets), &steps)
                    .unwrap(),
            );
        }
    };
    let mut layers = polarity::three_layer();
    for offsets in [(0.0, 0.0), (0.3, 0.9)] {
        check(&layers, offsets, [0.0, 0.0], &[-4.0, -0.5, 0.0, 0.5, 4.0]);
    }
    check(&layers, (0.3, 0.9), [0.5, -0.7], &[2.0]);
    check(&layers, (0.0, 0.0), [0.5, -0.8], &[0.0]);
    let both = [-5.0, -3.0, -1.5, 1.5, 3.0, 5.0];
    check(&layers, (0.2, 0.7), [0.45, -0.3], &both);
    layers.reverse();
    check(&layers, (0.7, 0.2), [0.3, -0.45], &both);
}

#[test]
fn polarity_stacks() {
    let mut three = polarity::three_layer();
    let biases = [-9.0, -6.0, 6.0, 9.0];
    sweep(&three, &biases);
    three.reverse();
    sweep(&three, &biases);
    let model = dt()
        .with_quadrature(DtQuadrature {
            window_kt: polarity::CASPERSON_WINDOW_KT,
            ..DtQuadrature::default()
        })
        .unwrap();
    for (nm, outer) in [(4.0, (7.6, 2.4)), (6.0, (40.0, 1.5))] {
        let layers = polarity::casperson_stack(nm, [outer, (9.0, 2.8), outer]);
        let geo: Vec<_> = layers.iter().map(ConductionLayer::layer).collect();
        for d in [0.4, 0.8, 1.6] {
            let offsets =
                ElectrodeOffsets::from_ev(d, Source::Assumed, 0.0, Source::Assumed).unwrap();
            let split = polarity::split_al2o3(nm, outer, d);
            // DT-window samples for the split nitride case, bare then lowered.
            for (v, expected) in [
                (-8.8, [(571, 1.697), (500, 1.246)]),
                (-5.5, [(301, 2.276), (249, 2.087)]),
                (5.5, [(425, 1.809), (379, 1.588)]),
                (8.8, [(582, 1.300), (527, 1.288)]),
            ] {
                // Fit against applied bias, then against V_eff = V - d.
                for applied in [v, v + d] {
                    let sol = solve_stack_uncharged(&geo, applied).unwrap();
                    no_well(PotentialProfile::with_electrodes(&layers, &sol, &offsets).unwrap());
                }
                // In the split variant the electrode shifts are zero.
                let bare = profile(&split, v);
                if nm == 4.0 && d == 1.6 {
                    check_split(bare, &model, expected);
                } else {
                    no_well(bare);
                }
            }
        }
    }
}

fn check_split(bare: PotentialProfile, model: &DirectTunnelling, expected: [(usize, f64); 2]) {
    for (i, p) in profiles(bare).iter().enumerate() {
        let (well, window) = describe(p, model, 300.0, 2);
        // At negative bias only part of the layer is allowed.
        assert_eq!(well.crest < well.rim, p.applied_voltage() > 0.0);
        assert!(window.0 < well.floor && well.rim < window.1);
        scan(p, (well.floor, well.rim), SLICES[i], None);
        scan(p, window, SLICES[i], Some(expected[i]));
    }
}

#[test]
fn controls() {
    no_well(monotone([1e-9; 3]));
    no_well(monotone([0.8e-9, 0.7e-9, 0.5e-9]));
    let bare = double_barrier();
    let w = &wells(&bare)[0];
    // At 1 V with uniform permittivity the two interfaces are at 2/7 and
    // 5/7 of the thickness. Check both sides on the absolute energy scale.
    assert!((w.floor - (1.5 - 5.0 / 7.0)).abs() < 1e-12);
    assert!((w.crest - (1.5 - 2.0 / 7.0)).abs() < 1e-12);
    assert!((w.rim - (3.0 - 5.0 / 7.0)).abs() < 1e-12);
    check_double(
        bare,
        300.0,
        [(2063, 8.238), (3003, 11.583)],
        [None, Some((13, 1.719))],
        false,
    );
}

#[test]
fn mirror_stacks() {
    // Both signs are built explicitly, without StackIv's mirror shortcut.
    for sign in [1.0, -1.0] {
        let mirror = |outer_nm, mass, v| {
            let a = layer(outer_nm, 3.9, 3.0, 0.5);
            let b = layer(2.0, 20.0, 1.5, mass);
            profile(&[a, b, a], sign * v)
        };
        // stack_conduction.rs and frenkel-cli/tests/stack_polarity.rs
        // have *different* outer thicknesses.
        check_double(
            mirror(1.0, 0.3, 2.0),
            413.15,
            [(2426, 9.243), (3274, 10.273)],
            [Some((303, 9.192)), Some((599, 9.917))],
            true,
        );
        check_double(
            mirror(2.0, 0.3, 2.0),
            413.15,
            [(546, 2.800), (844, 2.020)],
            [None, None],
            false,
        );
        // conduction_silc.rs supplies a barrier, but no DT model. Apply
        // the same assumed leads to the intact profile for comparison.
        check_double(
            mirror(1.5, 0.2, 1.0),
            300.0,
            [(1162, 2.463), (1671, 12.090)],
            [None, None],
            false,
        );
    }
}

// Constant midpoint slices per segment, respectively before and after
// the 200-piece lowering. Double this on the same profile as a check.
const SLICES: [usize; 2] = [400, 8];

fn check_double(
    bare: PotentialProfile,
    temp: f64,
    in_well: [(usize, f64); 2],
    in_dt: [Option<(usize, f64)>; 2],
    peak_in_dt: bool,
) {
    for (i, p) in profiles(bare).iter().enumerate() {
        let (well, window) = describe(p, &dt(), temp, 1);
        assert!(well.crest < well.rim && window.1 < well.rim);
        let peak = scan(p, (well.floor, well.rim), SLICES[i], Some(in_well[i])).unwrap();
        assert_eq!(peak < window.1, peak_in_dt);
        if peak_in_dt {
            assert!(peak > well.crest && peak > window.0);
        }
        scan(p, window, SLICES[i], in_dt[i]);
    }
}

/// Assert the well identity and overlap with the actual DT integration
/// window. Print energies relative to the cathode so mirrors read alike.
fn describe(
    p: &PotentialProfile,
    model: &DirectTunnelling,
    temp: f64,
    layer: usize,
) -> (Well, (f64, f64)) {
    let [well]: [Well; 1] = wells(p).try_into().expect("exactly one well");
    assert_eq!(well.layer, layer);
    let v = p.applied_voltage();
    let cathode = 0_f64.max(-v);
    let (_, window) = model
        .current_density_with_window(p, temp, &SupplyContacts::default())
        .unwrap();
    assert_eq!(window.window_kt_used, model.quadrature().window_kt);
    let lo = cathode - model.fermi_energy().value() / Q;
    let hi = cathode + window.window_kt_used * BOLTZMANN.value() * temp / Q;
    assert!(lo < well.rim && well.floor < hi);
    eprintln!(
        "{:.1} nm {v:+.2} V, {} segments, L{layer}: well ({:.6}, {:.6}), layer max {:.6}, DT ({:.6}, {:.6}) eV",
        p.thickness() * 1e9, p.segments().len(), well.floor - cathode,
        well.rim - cathode, well.crest - cathode, lo - cathode, hi - cathode
    );
    (well, (lo, hi))
}

/// Check the sample count and the reported maximum rounded to 0.001.
/// Return the energy at that maximum, or None for an empty DEEP window.
fn scan(
    p: &PotentialProfile,
    (lo, hi): (f64, f64),
    slices: usize,
    expected: Option<(usize, f64)>,
) -> Option<f64> {
    const N: u32 = 4096;
    let grid = (0..N).map(|i| lo + (hi - lo) * (f64::from(i) + 0.5) / f64::from(N));
    let samples = transmission_errors(p, grid.clone(), DEEP, 5.0, slices);
    let Some((n, target)) = expected else {
        // WKB exponent decreases with E. This rules out a missed sliver
        // even between the last midpoint and the upper edge.
        let min = dt().wkb_exponent(p, hi * Q);
        assert!(samples.is_empty() && min.is_finite() && min > DEEP.1);
        eprintln!("  empty, exponent at upper edge {min:.5}");
        return None;
    };
    assert!(n > 0);
    assert_eq!(samples.len(), n);
    let &(peak, worst) = samples.iter().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
    assert!((worst - target).abs() < 0.0005, "{worst} vs {target}");
    let fine = transmission_errors(p, grid, DEEP, 5.0, slices * 2);
    assert_eq!(fine.len(), n);
    let refined = fine.iter().map(|t| t.1).fold(0.0, f64::max);
    assert!((worst - refined).abs() < 0.001, "{worst} vs {refined}");
    eprintln!(
        "  {n} energies, max {worst:.6} at {:.6} eV, refined {refined:.6}",
        peak - 0_f64.max(-p.applied_voltage())
    );
    Some(peak)
}

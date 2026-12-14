//! Radial sub-slab hazards in the coaxial stack Monte Carlo (issue #754):
//! `Stack::with_geometry` reads every cell layer of a shell as a sub-slab of
//! the shared radial solve, with its local field, its potential drop and the
//! cylindrical volume measure as a hazard weight
//! (`Problem::with_cell_weights`). At positive bias the field-only fixture's
//! median time to breakdown approaches the planar one as `O(d / r_inner)`.
//! At negative bias the uncoupled planar and coaxial drives differ in sign.
//! Radial samples are bit-identical across thread counts, and conduction feeds
//! the depth drives with the built-in field of unequal electrodes.
//!
//! Every input is illustrative (`Source::Assumed`), not material data. The
//! independent references below are the closed forms of
//! `docs/design/m8-stacks.md`, section 14, written out here without the
//! library's own query functions: `S = sum_j ln_1p(d_j / r_j) / eps_j`,
//! `E(r) = V / (eps_j r S)`, the drop over `[r_lo, r_hi]` as
//! `V ln_1p((r_hi - r_lo) / r_lo) / (eps_j S)`, and the volume ratio
//! `(r_lo + r_hi) / (2 r_inner)`.

use frenkel::conduction::stack::{SeriesCircuit, StackIv, StackState};
use frenkel::conduction::{
    Conduction, ConductionLayer, DirectTunnelling, ElectrodeOffsets, FowlerNordheim, GradedLayer,
    Grading, PotentialProfile,
};
use frenkel::constants::{ELECTRON_MASS, ELEMENTARY_CHARGE};

use frenkel::fields::{
    solve_coaxial_stack_uncharged, CoaxialStackSolution, FieldError, Geometry, Layer,
};
use frenkel::integrator::{self, Path};
use frenkel::kinetics::injection_energy::InjectionEnergy;
use frenkel::kinetics::power_law::PowerLaw;
use frenkel::kinetics::{Drive, GenerationRate};
use frenkel::lattice::NeighbourRule;
use frenkel::parameter::{Parameter, Source};
use frenkel::stack::{layer_seed, run, Stack, StackError, StackLayer, StackSample};
use frenkel::stack_validation::power_law;
use frenkel::testing::{
    assert_f64_bits_identical_across_threads, lattice_with, rel_err, within_ref as close,
};

const CELL: f64 = 1.0e-9;
const T: f64 = 300.0;
const SEED: u64 = 754;
const END: f64 = 0.05;

const FRESH: StackState<'static> = StackState {
    defects: &[],
    spot: None,
};

fn m(v: f64) -> Parameter {
    Parameter::assumed(v, "m")
}

fn coaxial(r_inner: f64) -> Geometry {
    Geometry::coaxial_cylindrical(m(r_inner))
}

fn layer(lateral: u32, cells: u32, eps_r: f64) -> StackLayer {
    StackLayer {
        lattice: lattice_with(CELL, lateral, cells).unwrap(),
        eps_r,
    }
}

fn stack<'a>(layers: &'a [StackLayer], laws: &[&'a dyn GenerationRate], v: f64) -> Stack<'a> {
    Stack::new(layers, NeighbourRule::Face, laws, v, T, f64::INFINITY).unwrap()
}

/// One cell layer of a shell, from the closed forms: its local field at the
/// mid-radius (V/m), the drop across it (V) and its volume ratio to a planar
/// slab of the same reference face area at the inner electrode.
#[derive(Debug, Clone, Copy)]
struct SubSlab {
    field: f64,
    drop: f64,
    weight: f64,
}

/// The sub-slabs of `layers` around `r_inner` at `v`: per layer, one per
/// cell layer, from the inner electrode outward. Each layer's thickness is
/// cut into its lattice's cell layers of `CELL`.
fn sub_slabs(layers: &[StackLayer], r_inner: f64, v: f64) -> Vec<Vec<SubSlab>> {
    let mut r = r_inner;
    let mut s = 0.0;
    for l in layers {
        s += (l.lattice.thickness().value() / r).ln_1p() / l.eps_r;
        r += l.lattice.thickness().value();
    }
    let mut start = 0.0;
    layers
        .iter()
        .map(|l| {
            let (_, _, nz) = l.lattice.dims();
            let out = (0..nz)
                .map(|k| {
                    let depth_lo = start + f64::from(k) * CELL;
                    let depth_hi = if k + 1 == nz {
                        start + l.lattice.thickness().value()
                    } else {
                        start + f64::from(k + 1) * CELL
                    };
                    let (r_lo, r_hi) = (r_inner + depth_lo, r_inner + depth_hi);
                    SubSlab {
                        field: v / (l.eps_r * (0.5 * (r_lo + r_hi)) * s),
                        drop: v * ((r_hi - r_lo) / r_lo).ln_1p() / l.eps_r / s,
                        weight: 1.0 + (depth_lo + depth_hi) / (2.0 * r_inner),
                    }
                })
                .collect();
            start += l.lattice.thickness().value();
            out
        })
        .collect()
}

fn median(sorted: &[f64]) -> f64 {
    sorted[sorted.len() / 2]
}

fn sorted_times(samples: &[StackSample]) -> Vec<f64> {
    let mut t: Vec<f64> = samples
        .iter()
        .map(|s| s.t_bd.expect("no end time"))
        .collect();
    t.sort_by(f64::total_cmp);
    t
}

/// The firing time of every cell of a one-column lattice on its own, from
/// the variates: `E_i / (w_i rate_i)`, in `(time, cell)` order.
fn column_firing(
    law: &dyn GenerationRate,
    slabs: &[SubSlab],
    drive: impl Fn(&SubSlab) -> Drive,
    seed: u64,
    sample: u32,
) -> Vec<(f64, u32)> {
    let mut out: Vec<(f64, u32)> = slabs
        .iter()
        .enumerate()
        .map(|(c, s)| {
            let rate = law.rate(&drive(s)) * s.weight;
            (integrator::variate(seed, sample, c as u32) / rate, c as u32)
        })
        .collect();
    out.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    out
}

fn check_events(got: &[(f64, u32)], want: &[(f64, u32)]) {
    assert_eq!(got.len(), want.len(), "{got:?} vs {want:?}");
    for ((tg, cg), (tw, cw)) in got.iter().zip(want) {
        assert_eq!(cg, cw);
        assert!(close(*tg, *tw, 1.0e-12), "{tg:e} vs {tw:e}");
    }
}

#[test]
fn sub_slabs_take_their_local_field_drop_and_volume_from_the_radial_solution() {
    let v = 5.0;
    let r_inner = 10.0e-9;
    let layers = [layer(6, 4, 4.0), layer(6, 2, 8.0)];
    let laws: [&dyn GenerationRate; 2] = [&power_law(), &power_law()];
    let st = stack(&layers, &laws, v)
        .with_geometry(coaxial(r_inner))
        .unwrap();
    assert_eq!(st.geometry(), coaxial(r_inner));
    assert_eq!(st.r_inner(), Some(r_inner));
    let want = sub_slabs(&layers, r_inner, v);
    assert_eq!(st.cell_drives().len(), 2);
    assert_eq!(st.cell_weights().len(), 2);
    for (i, (l, slabs)) in layers.iter().zip(&want).enumerate() {
        let (_, _, nz) = l.lattice.dims();
        assert_eq!(slabs.len(), nz as usize);
        assert_eq!(st.cell_drives()[i].len(), l.lattice.cell_count() as usize);
        for c in 0..l.lattice.cell_count() {
            let k = l.lattice.coords(c).2 as usize;
            let s = slabs[k];
            let d = st.cell_drives()[i][c as usize];
            // The local field at the mid-radius and the drop across the
            // sub-slab, the same for every column of the cell layer.
            assert!(close(d.field.unwrap(), s.field, 1.0e-12), "{d:?} vs {s:?}");
            assert!(close(d.voltage.unwrap(), s.drop, 1.0e-12), "{d:?} vs {s:?}");
            assert!(close(st.cell_weights()[i][c as usize], s.weight, 1.0e-15));
            // Deeper in the shell: a lower field and a larger weight.
            if k > 0 {
                let p = slabs[k - 1];
                assert!(s.field < p.field && s.weight > p.weight, "{s:?} vs {p:?}");
            }
        }
        // The nominal drive is the shell's: the drop across the shell and
        // its mean field, as magnitudes; `layer_fields` stays signed.
        let drop: f64 = slabs.iter().map(|s| s.drop).sum();
        let t = l.lattice.thickness().value();
        let d = st.drives()[i];
        assert!(close(d.voltage.unwrap(), drop, 1.0e-12));
        assert!(close(d.field.unwrap(), drop / t, 1.0e-12));
        assert!(close(st.layer_fields()[i], drop / t, 1.0e-12));
        assert_eq!(d.temperature, T);
        assert!(d.injected_flux.is_none() && d.carrier_energy.is_none());
    }
    // Every layer runs on the per-cell path.
    for p in st.problems().unwrap() {
        assert_eq!(p.path(), Path::PerCellHazards);
    }
}

#[test]
fn a_column_fires_each_sub_slab_at_its_variate_over_its_weighted_rate() {
    // One column of four cells, a shell of permittivity 4 around 10 nm at
    // 5 V. The field law `(E / 1 GV/m)^4` and the voltage law each read
    // their own sub-slab entry, and the column breaks down at its fourth
    // event, so every cell's firing time is on the event list.
    let v = 5.0;
    let r_inner = 10.0e-9;
    let layers = [layer(1, 4, 4.0)];
    let want = sub_slabs(&layers, r_inner, v).remove(0);
    let field_law = power_law();
    let voltage_law = PowerLaw::new(4.0e-9).unwrap();
    type DriveOf = fn(&SubSlab) -> Drive;
    let cases: [(&dyn GenerationRate, DriveOf); 2] = [
        (&field_law, |s| Drive::new(T).with_field(s.field)),
        (&voltage_law, |s| Drive::new(T).with_voltage(s.drop)),
    ];
    for (law, drive) in cases {
        let st = stack(&layers, &[law], v)
            .with_geometry(coaxial(r_inner))
            .unwrap();
        let problems = st.problems().unwrap();
        assert_eq!(problems[0].path(), Path::PerCellHazards);
        let seed = layer_seed(SEED, 0);
        for sample in 0..16 {
            let (r, events) = integrator::run_sample_with_events(&problems[0], seed, sample);
            assert_eq!(r.t_bd, Some(events[3].time));
            let got: Vec<(f64, u32)> = events.iter().map(|e| (e.time, e.cell)).collect();
            check_events(&got, &column_firing(law, &want, drive, seed, sample));
        }
    }
}

#[test]
fn field_driven_median_approaches_the_planar_result_at_first_order() {
    // One 4 nm shell of four 1 nm cell layers: the same lattice, voltage,
    // temperature and law in both geometries, and the same seed and sample
    // indices. The reference face area is the lattice's area, on the inner
    // electrode of the coaxial stack.
    let law = power_law();
    let v = 5.0;
    let (lateral, cells, samples) = (6u32, 4u32, 4000u64);
    let layers = [layer(lateral, cells, 4.0)];
    let planar = stack(&layers, &[&law], v);
    let t_planar = median(&sorted_times(&run(&planar, SEED, 0, samples).unwrap()));
    let d = f64::from(cells) * CELL;
    let mut previous = f64::INFINITY;
    for k in 0..5 {
        let x = 0.5 / f64::from(1 << k);
        let st = stack(&layers, &[&law], v)
            .with_geometry(coaxial(d / x))
            .unwrap();
        assert_eq!(st.problems().unwrap()[0].path(), Path::PerCellHazards);
        let times = sorted_times(&run(&st, SEED, 0, samples).unwrap());
        assert_eq!(times.len(), samples as usize);
        let error = (median(&times) / t_planar - 1.0).abs();
        // Bounded by a fixed constant times `d / r_inner`, and not below a
        // first-order term: the radius trend is resolved, the error falling
        // by a factor below 0.8 per doubling of the radius.
        assert!(error <= 1.0 * x, "x = {x}: {error:e}");
        assert!(error >= 0.1 * x, "x = {x}: {error:e}");
        assert!(error < 0.8 * previous, "x = {x}: {error:e} vs {previous:e}");
        previous = error;
    }
}

#[test]
fn at_negative_bias_the_uncoupled_radial_field_approaches_the_planar_magnitude() {
    let law = frenkel::integrator_validation::thermochemical();
    let layers = [layer(1, 4, 4.0)];
    let planar = stack(&layers, &[&law], -2.0);
    let planar_drive = planar.drives()[0];
    let field = planar_drive.field.unwrap();
    assert!(field < 0.0);
    let limit = law.rate(&planar_drive.with_field(field.abs()));
    assert!(limit > law.rate(&planar_drive));
    let radial = planar.with_geometry(coaxial(1.0)).unwrap();
    for drive in &radial.cell_drives()[0] {
        assert!(close(drive.field.unwrap(), field.abs(), 1.0e-8));
        assert!(close(law.rate(drive), limit, 1.0e-8));
    }
}

#[test]
fn voltage_driven_median_approaches_the_limit_for_a_sub_slab_drop() {
    let d = 4.0e-9;
    let v = 5.0;
    let law = PowerLaw::new(d).unwrap();
    let laws: [&dyn GenerationRate; 1] = [&law];
    let layers = [layer(1, 4, 4.0)];
    let planar = stack(&layers, &laws, v);
    let t_planar = median(&sorted_times(&run(&planar, SEED, 0, 128).unwrap()));
    // With equal cell rates, matched samples scale inversely with rate.
    // A large radius gives each cell one quarter of the layer voltage.
    let rate = |voltage| law.rate(&Drive::new(T).with_voltage(voltage));
    let limit = t_planar * (rate(v) / rate(v / 4.0));
    assert!(limit > t_planar * 1.0e20);
    for radius in [1.0e-3, 1.0] {
        let radial = stack(&layers, &laws, v)
            .with_geometry(coaxial(radius))
            .unwrap();
        assert!(radial.cell_drives()[0].iter().all(|drive| close(
            drive.voltage.unwrap(),
            v / 4.0,
            1.0e-5
        )));
        let t_radial = median(&sorted_times(&run(&radial, SEED, 0, 128).unwrap()));
        assert!(
            close(t_radial, limit, 1.0e-3),
            "r = {radius}: {t_radial:e} vs {limit:e}"
        );
    }
}

#[test]
fn a_planar_stack_is_unchanged_by_its_own_geometry_and_has_no_sub_slabs() {
    let law = power_law();
    let layers = [layer(6, 1, 8.0), layer(6, 4, 4.0)];
    let laws: [&dyn GenerationRate; 2] = [&law, &law];
    let plain = stack(&layers, &laws, 5.0);
    let again = stack(&layers, &laws, 5.0)
        .with_geometry(Geometry::Planar)
        .unwrap();
    assert_eq!(plain.geometry(), Geometry::Planar);
    assert_eq!(plain.r_inner(), None);
    assert!(plain.radial_solution().is_none());
    assert!(plain.cell_drives().is_empty() && plain.cell_weights().is_empty());
    assert_eq!(plain.drives(), again.drives());
    assert_eq!(plain.layer_fields(), again.layer_fields());
    assert_eq!(
        run(&plain, SEED, 0, 32).unwrap(),
        run(&again, SEED, 0, 32).unwrap()
    );
    // The radius is validated as the field solver validates it.
    assert!(matches!(
        stack(&layers, &laws, 5.0).with_geometry(Geometry::coaxial_cylindrical(m(-1.0))),
        Err(StackError::Field(FieldError::InvalidInnerRadius(-1.0)))
    ));
    assert!(matches!(
        stack(&layers, &laws, 5.0).with_geometry(Geometry::coaxial_cylindrical(
            Parameter::assumed(1.0e-6, "cm")
        )),
        Err(StackError::Field(FieldError::WrongUnit(_)))
    ));
}

// ---- conduction in the same geometry -------------------------------------

fn conduction_layer(t: f64, eps: f64, phi_ev: f64, mass: f64) -> ConductionLayer {
    ConductionLayer::from_ev(
        Layer::new(t, eps),
        phi_ev,
        Source::Assumed,
        mass,
        Source::Assumed,
    )
    .unwrap()
}

fn iv(layers: Vec<ConductionLayer>, cells: u32, temperature: f64) -> StackIv {
    let dt = DirectTunnelling::new(
        Parameter::assumed(5.0 * ELEMENTARY_CHARGE.value(), "J"),
        Parameter::assumed(ELECTRON_MASS.value(), "kg"),
    )
    .unwrap();
    iv_with(layers, cells, temperature, vec![Box::new(dt)])
}

fn iv_with(
    layers: Vec<ConductionLayer>,
    cells: u32,
    temperature: f64,
    mechanisms: Vec<Box<dyn Conduction>>,
) -> StackIv {
    StackIv::new(
        layers,
        lattice_with(CELL, 4, cells).unwrap(),
        mechanisms,
        temperature,
        SeriesCircuit::new(Parameter::assumed(0.0, "ohm"), Parameter::assumed(0.0, "S")).unwrap(),
    )
    .unwrap()
}

#[test]
fn coaxial_conduction_requires_matching_radius_and_group_boundaries() {
    let (r, v) = (10.0e-9, 2.0);
    let law = InjectionEnergy::new();
    let layers = [layer(4, 4, 3.9)];
    let breakdown = || {
        stack(&layers, &[&law], v)
            .with_geometry(coaxial(r))
            .unwrap()
    };
    let conduction = |radius, cells| {
        iv(
            vec![conduction_layer(f64::from(cells) * CELL, 3.9, 3.0, 0.5)],
            cells,
            T,
        )
        .with_geometry(coaxial(radius))
        .injection_by_group(&FRESH, v, &[1])
        .unwrap()
    };
    assert!(matches!(
        breakdown().with_conduction(&conduction(20.0e-9, 4)),
        Err(StackError::ConductionRadius { .. })
    ));
    for cells in [1, 5] {
        assert!(matches!(
            breakdown().with_conduction(&conduction(r, cells)),
            Err(StackError::ConductionDepth { layer: 0, .. })
        ));
    }
    // Equal total thickness can still assign a shell to the wrong group.
    let layers = [layer(4, 1, 3.9), layer(4, 3, 3.9)];
    let wrong_boundary = iv(vec![conduction_layer(2.0e-9, 3.9, 3.0, 0.5); 2], 4, T)
        .with_geometry(coaxial(r))
        .injection_by_group(&FRESH, v, &[1, 1])
        .unwrap();
    let matched_total = stack(&layers, &[&law, &law], v)
        .with_geometry(coaxial(r))
        .unwrap();
    assert!(matches!(
        matched_total.with_conduction(&wrong_boundary),
        Err(StackError::ConductionDepth { layer: 0, .. })
    ));
}

fn asymmetric() -> Vec<ConductionLayer> {
    vec![
        conduction_layer(2.0e-9, 3.9, 3.0, 0.5),
        conduction_layer(2.0e-9, 20.0, 1.5, 0.3),
    ]
}

/// Every cell of `st` reads the radial solution `sol` at its sub-slab: the
/// local field at the mid-depth and the drop across the sub-slab, as
/// magnitudes, and the volume ratio of the sub-slab.
fn check_cells_against(st: &Stack<'_>, layers: &[StackLayer], sol: &CoaxialStackSolution) {
    let total = sol.total_thickness();
    let mut start = 0.0;
    for (i, l) in layers.iter().enumerate() {
        let (_, _, nz) = l.lattice.dims();
        assert_eq!(st.cell_drives()[i].len(), l.lattice.cell_count() as usize);
        for k in 0..nz {
            let lo = start + f64::from(k) * CELL;
            let hi = (start + f64::from(k + 1) * CELL).min(total);
            let c = l.lattice.index(0, 0, k).unwrap() as usize;
            let d = st.cell_drives()[i][c];
            assert!(
                close(
                    d.field.unwrap(),
                    sol.field_at_depth(0.5 * (lo + hi)).unwrap().abs(),
                    1.0e-12
                ),
                "layer {i}, cell layer {k}: {d:?}"
            );
            assert!(
                close(
                    d.voltage.unwrap(),
                    sol.voltage_drop_between(lo, hi).unwrap().abs(),
                    1.0e-12
                ),
                "layer {i}, cell layer {k}: {d:?}"
            );
            let mid = 0.5 * (lo + hi);
            assert!(
                close(st.cell_weights()[i][c], 1.0 + mid / sol.r_inner, 1.0e-15),
                "layer {i}, cell layer {k}"
            );
        }
        start += l.lattice.thickness().value();
    }
}

#[test]
fn a_conduction_solve_in_the_same_geometry_feeds_the_depth_drives_with_the_built_in_field() {
    let r = 20.0e-9;
    let (v, temperature) = (-1.5, 413.15);
    let electrodes =
        ElectrodeOffsets::from_ev(0.3, Source::Assumed, -0.2, Source::Assumed).unwrap();
    let conduction = asymmetric();
    let solve = iv(conduction.clone(), 4, temperature)
        .with_electrodes(electrodes)
        .with_geometry(coaxial(r))
        .injection_by_group(&FRESH, v, &[1, 1])
        .unwrap();
    // The solve carries the radial solution at its effective bias: the
    // stack voltage plus the built-in rise of the electrodes, `-0.5 V` here
    // (`V_fb = 0.5 V`), the one solve that holds both fields.
    let radial = solve
        .radial
        .as_ref()
        .expect("a coaxial solve carries its radial solution");
    let v_eff = v - 0.5;
    assert!(
        close(radial.voltage, v_eff, 1.0e-15),
        "{:e}",
        radial.voltage
    );
    let geo: Vec<Layer> = conduction.iter().map(|l| l.layer()).collect();
    let want = solve_coaxial_stack_uncharged(&geo, m(r), v_eff).unwrap();
    for z in [0.0, 5e-10, 1.5e-9, 2.0e-9, 3.0e-9, 4.0e-9] {
        assert!(close(
            radial.field_at_depth(z).unwrap(),
            want.field_at_depth(z).unwrap(),
            1.0e-15
        ));
    }

    // The breakdown stack takes it: its cells read the conduction stack's
    // radial solution, the built-in field included, at bias and at
    // equilibrium.
    let law = InjectionEnergy::new();
    let laws: [&dyn GenerationRate; 2] = [&law, &law];
    let layers = [layer(4, 2, 3.9), layer(4, 2, 20.0)];
    for bias in [v, 0.0] {
        let solve = iv(conduction.clone(), 4, temperature)
            .with_electrodes(electrodes)
            .with_geometry(coaxial(r))
            .injection_by_group(&FRESH, bias, &[1, 1])
            .unwrap();
        let st = stack(&layers, &laws, bias)
            .with_geometry(coaxial(r))
            .unwrap()
            .with_conduction(&solve)
            .unwrap();
        assert_eq!(st.r_inner(), Some(r));
        check_cells_against(&st, &layers, solve.radial.as_ref().unwrap());
        // The flux, the energy and the current density of the layer are in
        // every cell's drive, and every layer runs on the per-cell path.
        for (i, d) in st.cell_drives().iter().enumerate() {
            assert!(d.iter().all(|c| {
                c.injected_flux == Some(solve.flux)
                    && c.carrier_energy == Some(solve.energy[i])
                    && c.current_density == Some(solve.current_density)
                    && c.temperature == T
            }));
        }
        for p in st.problems().unwrap() {
            assert_eq!(p.path(), Path::PerCellHazards);
        }
    }
    // At equilibrium the depth drives are the built-in field alone, and it
    // is not zero.
    let equilibrium = iv(conduction.clone(), 4, temperature)
        .with_electrodes(electrodes)
        .with_geometry(coaxial(r))
        .injection_by_group(&FRESH, 0.0, &[1, 1])
        .unwrap();
    let st = stack(&layers, &laws, 0.0)
        .with_geometry(coaxial(r))
        .unwrap()
        .with_conduction(&equilibrium)
        .unwrap();
    assert!(st
        .cell_drives()
        .iter()
        .flatten()
        .all(|d| d.field.unwrap() > 0.0));
    let built_in = solve_coaxial_stack_uncharged(&geo, m(r), -0.5).unwrap();
    check_cells_against(&st, &layers, &built_in);

    // A solve made in the other geometry is refused, both ways round.
    let planar_solve = iv(conduction.clone(), 4, temperature)
        .with_electrodes(electrodes)
        .injection_by_group(&FRESH, v, &[1, 1])
        .unwrap();
    assert!(planar_solve.radial.is_none());
    assert!(matches!(
        stack(&layers, &laws, v).with_conduction(&solve),
        Err(StackError::ConductionGeometry { coaxial: false })
    ));
    assert!(matches!(
        stack(&layers, &laws, v)
            .with_geometry(coaxial(r))
            .unwrap()
            .with_conduction(&planar_solve),
        Err(StackError::ConductionGeometry { coaxial: true })
    ));
    // A planar stack keeps its uniform layers under a planar solve.
    let planar = stack(&layers, &laws, v)
        .with_conduction(&planar_solve)
        .unwrap();
    assert!(planar.cell_drives().is_empty() && planar.cell_weights().is_empty());
    assert_eq!(planar.layer_fields(), planar_solve.field.as_slice());
}

#[test]
fn fowler_nordheim_conduction_feeds_the_depth_drives_in_the_same_geometry() {
    // One 5 nm shell (3 eV, 0.5 m0) around 20 nm at -6 V, the inner
    // electrode injecting, in Fowler–Nordheim's triangular regime: the
    // radial path of the mechanism sets the flux, and the same radial
    // solution sets the drives of the cells.
    let (r, v, temperature) = (20.0e-9, -6.0, 300.0);
    let conduction = vec![conduction_layer(5.0e-9, 3.9, 3.0, 0.5)];
    let mechanisms: Vec<Box<dyn Conduction>> = vec![Box::new(FowlerNordheim)];
    let solve = iv_with(conduction.clone(), 5, temperature, mechanisms)
        .with_geometry(coaxial(r))
        .injection_by_group(&FRESH, v, &[1])
        .unwrap();
    let radial = solve.radial.as_ref().unwrap();
    assert!(close(radial.voltage, v, 1.0e-15));
    let profile = PotentialProfile::coaxial(&conduction, radial).unwrap();
    let j = FowlerNordheim
        .current_density(&profile, &[], temperature)
        .unwrap();
    assert!(j > 0.0 && close(solve.flux, j / ELEMENTARY_CHARGE.value(), 1.0e-12));
    let law = InjectionEnergy::new();
    let layers = [layer(3, 5, 3.9)];
    let st = stack(&layers, &[&law], v)
        .with_geometry(coaxial(r))
        .unwrap()
        .with_conduction(&solve)
        .unwrap();
    check_cells_against(&st, &layers, radial);
    assert!(st.cell_drives()[0]
        .iter()
        .all(|c| c.injected_flux == Some(solve.flux) && c.carrier_energy == Some(solve.energy[0])));
    let out = samples_bits(&st, 16);
    assert_eq!(out.len(), 3 * 16);
    assert!(out.iter().any(|&x| x > 0.0));
}

#[test]
fn a_graded_layer_s_sub_slabs_span_its_conduction_shells() {
    let (r, v, temperature) = (20.0e-9, 2.0, 413.15);
    let graded = GradedLayer::new(
        4.0e-9,
        Grading::uniform(3.0),
        Grading::uniform(0.5),
        Grading {
            start: 3.9,
            end: 20.0,
            bow: 0.0,
        },
        10,
        Source::Assumed,
    )
    .unwrap();
    let mut conduction = graded.expand().unwrap();
    conduction.push(conduction_layer(2.0e-9, 20.0, 1.5, 0.3));
    let solve = iv(conduction, 6, temperature)
        .with_geometry(coaxial(r))
        .injection_by_group(&FRESH, v, &[10, 1])
        .unwrap();
    let radial = solve.radial.as_ref().unwrap();
    assert_eq!(radial.layers().len(), 11);
    assert_ne!(
        radial.depth_boundaries()[10].to_bits(),
        4.0e-9_f64.to_bits()
    );
    let law = InjectionEnergy::new();
    let laws: [&dyn GenerationRate; 2] = [&law, &law];
    let layers = [layer(4, 4, 3.9), layer(4, 2, 20.0)];
    // Before the solve the cells read the stack's own radial solution, on
    // the uniform permittivity of the graded layer; the solve replaces it.
    let uniform = stack(&layers, &laws, v).with_geometry(coaxial(r)).unwrap();
    check_cells_against(&uniform, &layers, uniform.radial_solution().unwrap());
    let first = layers[0].lattice.index(0, 0, 0).unwrap() as usize;
    let last = layers[0].lattice.index(0, 0, 3).unwrap() as usize;
    let (uniform_first, uniform_last) = (
        uniform.cell_drives()[0][first].field.unwrap(),
        uniform.cell_drives()[0][last].field.unwrap(),
    );
    let st = uniform.with_conduction(&solve).unwrap();
    check_cells_against(&st, &layers, radial);
    // The four sub-slabs of the graded layer tile its ten conduction
    // shells: their drops sum to the layer's drop in the solve.
    let first_layer: Vec<f64> = (0..4)
        .map(|k| {
            st.cell_drives()[0][layers[0].lattice.index(0, 0, k).unwrap() as usize]
                .voltage
                .unwrap()
        })
        .collect();
    let want: f64 = radial.voltage_drop[..10].iter().sum();
    assert!(
        close(first_layer.iter().sum::<f64>(), want, 1.0e-12),
        "{first_layer:?} vs {want:e}"
    );
    // The permittivity grading is in the drives: against the uniform solve
    // the cell layer next to the inner electrode has another field, and the
    // field still falls with the depth in both.
    let (graded_first, graded_last) = (
        st.cell_drives()[0][first].field.unwrap(),
        st.cell_drives()[0][last].field.unwrap(),
    );
    assert!(
        rel_err(uniform_first, graded_first) > 1.0e-3,
        "{uniform_first} vs {graded_first}"
    );
    assert!(uniform_first > uniform_last && graded_first > graded_last);
}

#[test]
fn radial_samples_are_bit_identical_across_threads() {
    // A thin 1-cell shell on a 4-cell shell around 6 nm, with no end time
    // and with one that censors part of the samples, and the conduction-fed
    // two-shell stack: `t_BD`, the failing layer and each layer's `t_BD`
    // have the same bits on 1, 2 and 8 threads.
    let law = power_law();
    let laws: [&dyn GenerationRate; 2] = [&law, &law];
    let layers = [layer(6, 1, 8.0), layer(6, 4, 4.0)];
    let make = |end| {
        Stack::new(&layers, NeighbourRule::Face, &laws, 5.0, T, end)
            .unwrap()
            .with_geometry(coaxial(6.0e-9))
            .unwrap()
    };
    let out = samples_bits(&make(f64::INFINITY), 256);
    assert_eq!(out.len(), 4 * 256);
    assert!(out
        .chunks(4)
        .all(|s| s[0] > 0.0 && s[1] >= 0.0 && s[2] > 0.0 && s[3] > 0.0));
    // Both layers fail first in some samples.
    let firsts = out.chunks(4).filter(|s| s[1] == 1.0).count();
    assert!(firsts > 0 && firsts < 256, "{firsts}");
    let out = samples_bits(&make(END), 256);
    let broken = out.chunks(4).filter(|s| s[0] > 0.0).count();
    assert!(broken > 0 && broken < 256, "{broken}");

    let law = InjectionEnergy::new();
    let laws: [&dyn GenerationRate; 2] = [&law, &law];
    let layers = [layer(4, 2, 3.9), layer(4, 2, 20.0)];
    let solve = iv(asymmetric(), 4, 413.15)
        .with_geometry(coaxial(20.0e-9))
        .injection_by_group(&FRESH, 2.0, &[1, 1])
        .unwrap();
    let st = stack(&layers, &laws, 2.0)
        .with_geometry(coaxial(20.0e-9))
        .unwrap()
        .with_conduction(&solve)
        .unwrap();
    let out = samples_bits(&st, 256);
    assert_eq!(out.len(), 4 * 256);
    assert!(out.chunks(4).all(|s| s[0] > 0.0 && s[2] > 0.0));
}

/// Per sample, `t_BD` (`-1` when censored), the failing layer (`-1` for
/// none) and each layer's own `t_BD` (`-1` when censored), compared bit for
/// bit across thread counts.
fn samples_bits(st: &Stack<'_>, count: u64) -> Vec<f64> {
    assert_f64_bits_identical_across_threads(|| {
        run(st, SEED, 0, count)
            .unwrap()
            .iter()
            .flat_map(|s| {
                std::iter::once(s.t_bd.unwrap_or(-1.0))
                    .chain(std::iter::once(s.layer.map_or(-1.0, |l| l as f64)))
                    .chain(s.layer_results.iter().map(|r| r.t_bd.unwrap_or(-1.0)))
            })
            .collect()
    })
}

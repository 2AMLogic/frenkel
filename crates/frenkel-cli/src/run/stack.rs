//! The `[stack]` and `[stack_mc]` sections of `frenkel-cli run`.
//!
//! [`run_stack`] solves the field of `[stack]`: the layers, their sheet
//! charges and one voltage, with no defect and no sampling. [`run_stack_mc`]
//! runs the Monte Carlo breakdown of a multilayer stack (`frenkel::stack`) on
//! the rate law of `[rate_law]`, or the own law of a layer, at one voltage
//! and one temperature; `[stack_mc.conduction]` adds the conduction solve of
//! [`solve_stack_conduction`], whose flux, energies, fields and current
//! density feed the laws and the Monte Carlo. `stack_mc.geometry` puts both
//! in a coaxial cylindrical geometry (the keys of `[stack]`), where every
//! cell layer of a shell is a sub-slab under its local radial field and
//! volume.
//!
//! Each runner returns what the section adds to the report: its summary, the
//! parameters it reports and, for `[stack_mc]`, its CSV columns.
//! [`super::execute`] collects them. Nothing here is a public path of the
//! crate.

use std::borrow::Cow;

use super::structure::LoadedLayer;
use frenkel::conduction::stack::{GroupInjection, SeriesCircuit, StackIv, StackState};
use frenkel::conduction::{
    Conduction, ConductionError, ConductionLayer, DirectTunnelling, DtQuadrature, DtWindow,
    ElectrodeOffsets, GradedLayer, Grading, ImageForce, Lowering, PooleFrenkel,
    TrapAssistedTunnelling,
};
use frenkel::fields::{self, Geometry, GeometrySolution, Layer};
use frenkel::kinetics::{GenerationRate, OutOfRange, YieldBranch};
use frenkel::lattice::Lattice;
use frenkel::materials::Reported;
use frenkel::parameter::{Parameter, Source};
use frenkel::stack::{self, Stack, StackError, StackLayer, StackPopulation, StackPopulationError};
use frenkel::validation::SWEEP_A0;

use super::{build_law, build_law_in, path_name, reported_user, PopulationOutput, SampleOutput};
use crate::error::CliError;
use crate::input::{
    GradingKeys, MechanismInput, Number, PopulationSection, RateLawSection, StackConductionInput,
    StackGeometry, StackMcSection, StackSection, DEFAULT_IMAGE_FORCE_PIECES,
};
use crate::output::{
    Column, InterfaceField, ReportedParameter, ShellBoundaryField, StackConductionSummary,
    StackLayerConduction, StackMcSummary, StackMechanismWindow, StackSummary, WindowProvenance,
};

/// The [`Geometry`] of the `[stack]` or `[stack_mc]` section `section`, from
/// its validated `geometry` and `r_inner` keys; the radius is reported as
/// `{section}.r_inner` in metres.
fn section_geometry(
    section: &str,
    geometry: StackGeometry,
    r_inner: Option<Number>,
    reported: &mut Vec<ReportedParameter>,
) -> Result<Geometry, CliError> {
    Ok(match geometry {
        StackGeometry::Planar => Geometry::Planar,
        StackGeometry::CoaxialCylindrical => Geometry::CoaxialCylindrical {
            r_inner: reported_user(
                reported,
                &format!("{section}.r_inner"),
                r_inner.expect("validated by Input::parse"),
                "m",
            )?,
        },
    })
}

/// A layer's permittivity: the user's, or the material catalog's with its
/// citation when a structure file named a material.
fn reported_eps(
    reported: &mut Vec<ReportedParameter>,
    key: &str,
    n: Number,
    library: Option<&Reported>,
) -> Result<Parameter, CliError> {
    match library {
        Some(entry) => {
            reported.push(ReportedParameter::library(key, &entry.parameter));
            Ok(entry.parameter)
        }
        None => reported_user(reported, key, n, "1"),
    }
}

/// Solves `[stack]`: its summary and its parameters.
pub(super) fn run_stack(
    s: &StackSection,
    library: &[Option<&'static Reported>],
) -> Result<(StackSummary, Vec<ReportedParameter>), CliError> {
    let mut reported = Vec::new();
    let voltage = reported_user(&mut reported, "stack.voltage", s.voltage, "V")?.value();
    let geometry = section_geometry("stack", s.geometry_name(), s.r_inner, &mut reported)?;
    let inputs = s.layers.as_deref().unwrap_or_default();
    let mut layers = Vec::with_capacity(inputs.len());
    for (i, l) in inputs.iter().enumerate() {
        let t = reported_user(
            &mut reported,
            &format!("stack.layers[{i}].thickness"),
            l.thickness,
            "m",
        )?;
        let e = reported_eps(
            &mut reported,
            &format!("stack.layers[{i}].eps_r"),
            l.eps_r,
            library.get(i).copied().flatten(),
        )?;
        layers.push(Layer::new(t.value(), e.value()));
    }
    let mut sheet = Vec::new();
    for (j, &q) in s.sheet_charge.iter().flatten().enumerate() {
        let p = reported_user(
            &mut reported,
            &format!("stack.sheet_charge[{j}]"),
            q,
            "C/m^2",
        )?;
        sheet.push(p.value());
    }
    let sol = fields::solve_stack_with_geometry(&layers, geometry, voltage, &sheet)
        .map_err(|e| CliError::Run(format!("[stack]: {e}")))?;
    let summary = match sol {
        GeometrySolution::Planar(sol) => StackSummary {
            geometry: None,
            r_inner: None,
            voltage,
            shell_radii: None,
            boundary_potential: None,
            field: sol.field,
            voltage_drop: sol.voltage_drop,
            shell_boundary_field: None,
            interface_field: sol
                .interface_field
                .iter()
                .map(|f| InterfaceField {
                    below: f.below,
                    above: f.above,
                })
                .collect(),
            capacitance_per_area: Some(sol.capacitance_per_area),
            capacitance_per_length: None,
        },
        GeometrySolution::CoaxialCylindrical(sol) => StackSummary {
            geometry: Some(StackGeometry::CoaxialCylindrical.name().to_owned()),
            r_inner: Some(sol.r_inner),
            voltage,
            shell_radii: Some(sol.shell_radii),
            boundary_potential: Some(sol.boundary_potential),
            field: Vec::new(),
            voltage_drop: sol.voltage_drop,
            shell_boundary_field: Some(
                sol.shell_boundary_field
                    .iter()
                    .map(|f| ShellBoundaryField {
                        inner: f.inner,
                        outer: f.outer,
                    })
                    .collect(),
            ),
            interface_field: sol
                .interface_field
                .iter()
                .map(|f| InterfaceField {
                    below: f.below,
                    above: f.above,
                })
                .collect(),
            capacitance_per_area: None,
            capacitance_per_length: Some(sol.capacitance_per_length),
        },
    };
    Ok((summary, reported))
}

/// Why a stack could not be set up, as the CLI reports it (the library error
/// has no message of its own).
fn stack_error(e: &StackError) -> CliError {
    CliError::Run(match e {
        StackError::Field(f) => format!("[stack_mc]: {f}"),
        StackError::Integrator { layer, error } => {
            format!("[stack_mc].layers[{layer}]: {error}")
        }
        StackError::TooManySamples(t) => format!("[stack_mc]: {t:?}"),
        StackError::LawCount { laws, layers } => {
            format!("[stack_mc]: {laws} rate laws for {layers} layers")
        }
        StackError::InjectionCount { energies, layers } => {
            format!("[stack_mc]: {energies} carrier energies for {layers} layers")
        }
        // The one-lattice model is not reachable from the input (library
        // level, #468; the input is #467).
        StackError::DepthCount { drives, depths } => {
            format!("[stack_mc]: {drives} depth drives for {depths} cell layers")
        }
        StackError::LayersDiffer { layer } => {
            format!("[stack_mc].layers[{layer}]: cell size or lateral size differs from layer 0")
        }
        // The CLI builds the stack and its conduction solve in one geometry,
        // so this is unreachable from the input; the message names the key.
        StackError::ConductionGeometry { .. } => {
            "[stack_mc.conduction]: the solve is in another geometry than [stack_mc]".to_owned()
        }
        StackError::ConductionRadius { expected, found } => format!(
            "[stack_mc.conduction]: inner radius {found:e} m differs from [stack_mc] radius {expected:e} m"
        ),
        StackError::ConductionDepth { layer, expected, found } => format!(
            "[stack_mc.conduction]: group {layer} outer depth {found:?} differs from [stack_mc] depth {expected:e} m"
        ),
    })
}

fn stack_population_error(e: StackPopulationError) -> CliError {
    match e {
        StackPopulationError::Population(error) => error.into(),
        StackPopulationError::Stack(error) => stack_error(&error),
    }
}

/// The mechanisms of the `mechanisms` array of the conduction table `section`
/// (`stack_mc.conduction` or `stress.conduction`), which names the parameters
/// and the messages. `a0` is the cell edge of the lattice.
pub(super) fn build_mechanisms(
    section: &str,
    entries: &[MechanismInput],
    a0: Parameter,
    reported: &mut Vec<ReportedParameter>,
) -> Result<Vec<Box<dyn Conduction>>, CliError> {
    let mut mechanisms: Vec<Box<dyn Conduction>> = Vec::new();
    for (j, mech) in entries.iter().enumerate() {
        let base = format!("{section}.mechanisms[{j}]");
        let invalid = |e: ConductionError| match e {
            ConductionError::InvalidParameter { name, value } => {
                CliError::Invalid(format!("{base}.{name}: {value} is out of range"))
            }
            _ => CliError::Invalid(format!("{base}: {e}")),
        };
        let mut get = |name: &str, unit: &'static str, n: Option<Number>| {
            reported_user(
                reported,
                &format!("{base}.{name}"),
                n.expect("checked by Input::parse"),
                unit,
            )
        };
        let built: Box<dyn Conduction> = match mech.kind.as_str() {
            "direct_tunnelling" => {
                let dt = DirectTunnelling::new(
                    get("fermi_energy", "J", mech.fermi_energy)?,
                    get("transverse_mass", "kg", mech.transverse_mass)?,
                )
                .map_err(invalid)?;
                // A `window_kt` in the input makes the window exact
                // (`with_quadrature`, issue #521); without one the window
                // adapts. Finite and positive: checked by `Input::parse`.
                let dt = match mech.window_kt {
                    Some(n) => dt
                        .with_quadrature(DtQuadrature {
                            window_kt: n.value,
                            ..DtQuadrature::default()
                        })
                        .map_err(invalid)?,
                    None => dt,
                };
                Box::new(dt)
            }
            "poole_frenkel" => {
                let lowering = match mech.lowering.as_deref() {
                    Some("schottky") => Lowering::Schottky,
                    _ => Lowering::CoulombCentre,
                };
                Box::new(
                    PooleFrenkel::new(
                        get("trap_depth", "J", mech.trap_depth)?,
                        get("optical_permittivity", "1", mech.optical_permittivity)?,
                        get("mobility_dos", "1/(V m s)", mech.mobility_dos)?,
                        lowering,
                    )
                    .map_err(invalid)?,
                )
            }
            _ => Box::new(
                TrapAssistedTunnelling::new(
                    get("trap_depth", "J", mech.trap_depth)?,
                    get("attempt_frequency", "1/s", mech.attempt_frequency)?,
                    a0,
                )
                .map_err(invalid)?,
            ),
        };
        mechanisms.push(built);
    }
    Ok(mechanisms)
}

/// Each mechanism's window report with its provenance (issue #584): a
/// mechanism with a report is `direct_tunnelling`, the only kind that takes
/// `window_kt`, so its window was `given` when the key was present and
/// `adaptive` otherwise.
pub(super) fn paired_windows(
    windows: Vec<Option<DtWindow>>,
    entries: &[MechanismInput],
) -> MechanismWindows {
    windows
        .into_iter()
        .zip(entries)
        .map(|(w, mech)| {
            w.map(|w| {
                let provenance = if mech.window_kt.is_some() {
                    WindowProvenance::Given
                } else {
                    WindowProvenance::Adaptive
                };
                (w, provenance)
            })
        })
        .collect()
}

/// The window reports as the summary's map, `mechanism_<j>`.
pub(super) fn window_summaries(
    windows: MechanismWindows,
) -> std::collections::BTreeMap<String, StackMechanismWindow> {
    windows
        .into_iter()
        .enumerate()
        .filter_map(|(j, w)| {
            w.map(|(w, provenance)| {
                (
                    format!("mechanism_{j}"),
                    StackMechanismWindow {
                        window_kt_used: w.window_kt_used,
                        truncated: w.truncated,
                        provenance,
                    },
                )
            })
        })
        .collect()
}

/// Each mechanism's energy-window report paired with where its window came
/// from (`None` for a mechanism without an energy window), in mechanism
/// order (issues #521, #584).
pub(super) type MechanismWindows = Vec<Option<(DtWindow, WindowProvenance)>>;

/// The conduction solve of `[stack_mc.conduction]` at the signed `voltage`
/// in the geometry of `[stack_mc]`: one call of `StackIv::injection_by_group`,
/// whose flux, energies, fields and current density feed the laws and the
/// Monte Carlo, and whose radial solution (coaxial) the depth drives.
#[allow(clippy::too_many_arguments)]
fn solve_stack_conduction(
    c: &StackConductionInput,
    m: &StackMcSection,
    layers: &[StackLayer],
    voltage: f64,
    temperature: f64,
    geometry: Geometry,
    reported: &mut Vec<ReportedParameter>,
) -> Result<(GroupInjection, MechanismWindows), CliError> {
    let invalid = |what: &str, e: &dyn std::fmt::Display| {
        CliError::Invalid(format!("[stack_mc.conduction] {what}: {e}"))
    };
    let assumed = |v: f64, u: &'static str| Parameter::assumed(v, u);
    // One lattice for the conduction solve: the layers share the cell edge
    // and the area, so the flux and the current density are one number each.
    let first = &layers[0].lattice;
    let (a0, area) = (first.a0(), first.area());
    let mut total = 0.0;
    for (i, l) in layers.iter().enumerate() {
        if l.lattice.a0().value() != a0.value() || l.lattice.area().value() != area.value() {
            return Err(CliError::Invalid(format!(
                "stack_mc.layers[{i}]: `[stack_mc.conduction]` solves one column lattice, so \
                 every layer needs the same `a0` and `area` as layer 0"
            )));
        }
        total += l.lattice.thickness().value();
    }
    let lattice = Lattice::from_parameters(a0, area, assumed(total, "m"))
        .map_err(|e| invalid("lattice", &e))?;

    let mut conduction_layers = Vec::new();
    let mut groups = Vec::with_capacity(layers.len());
    for (i, (l, stack_layer)) in m.layers.iter().flatten().zip(layers).enumerate() {
        let key = |k: &str| format!("stack_mc.layers[{i}].{k}");
        let thickness = stack_layer.lattice.thickness().value();
        let mut quantity = |name: &str,
                            unit: &'static str,
                            uniform: Option<Number>,
                            graded: Option<GradingKeys>|
         -> Result<Grading, CliError> {
            if let Some(n) = uniform {
                return Ok(Grading::uniform(
                    reported_user(reported, &key(name), n, unit)?.value(),
                ));
            }
            let g = graded.expect("checked by Input::parse");
            let base = key(&format!("grading.{name}"));
            let start = reported_user(reported, &format!("{base}.start"), g.start, unit)?.value();
            let end = reported_user(reported, &format!("{base}.end"), g.end, unit)?.value();
            let bow = match g.bow {
                Some(b) => reported_user(reported, &format!("{base}.bow"), b, unit)?.value(),
                None => 0.0,
            };
            Ok(Grading { start, end, bow })
        };
        match &l.grading {
            None => {
                let offset = quantity("barrier_offset", "eV", l.barrier_offset, None)?;
                let mass = quantity("mass_ratio", "1", l.mass_ratio, None)?;
                conduction_layers.push(
                    ConductionLayer::from_ev(
                        Layer::new(thickness, stack_layer.eps_r),
                        offset.start,
                        Source::Assumed,
                        mass.start,
                        Source::Assumed,
                    )
                    .map_err(|e| invalid(&format!("layer {i}"), &e))?,
                );
                groups.push(1);
            }
            Some(g) => {
                let offset = quantity("barrier_offset", "eV", l.barrier_offset, g.barrier_offset)?;
                let mass = quantity("mass_ratio", "1", l.mass_ratio, g.mass_ratio)?;
                let eps = match g.eps_r {
                    Some(k) => {
                        let base = key("grading.eps_r");
                        let start =
                            reported_user(reported, &format!("{base}.start"), k.start, "1")?
                                .value();
                        let end =
                            reported_user(reported, &format!("{base}.end"), k.end, "1")?.value();
                        let bow = match k.bow {
                            Some(b) => {
                                reported_user(reported, &format!("{base}.bow"), b, "1")?.value()
                            }
                            None => 0.0,
                        };
                        Grading { start, end, bow }
                    }
                    None => Grading::uniform(stack_layer.eps_r),
                };
                let pieces = usize::try_from(g.sub_pieces)
                    .map_err(|_| CliError::Invalid(key("grading.sub_pieces is too large")))?;
                let graded =
                    GradedLayer::new(thickness, offset, mass, eps, pieces, Source::Assumed)
                        .map_err(|e| invalid(&format!("layer {i} grading"), &e))?;
                let expanded = graded
                    .expand()
                    .map_err(|e| invalid(&format!("layer {i} grading"), &e))?;
                groups.push(expanded.len());
                conduction_layers.extend(expanded);
            }
        }
    }

    let mechanisms = build_mechanisms("stack_mc.conduction", &c.mechanisms, a0, reported)?;

    // The terminal is the stack: no series resistance, no shunt.
    let circuit = SeriesCircuit::new(assumed(0.0, "ohm"), assumed(0.0, "S"))
        .map_err(|e| invalid("circuit", &e))?;
    let mut iv = StackIv::new(conduction_layers, lattice, mechanisms, temperature, circuit)
        .map_err(|e| invalid("stack", &e))?
        .with_geometry(geometry);
    if let Some(e) = &c.electrodes {
        let origin = reported_user(reported, "stack_mc.conduction.electrodes[0]", e[0], "eV")?;
        let far = reported_user(reported, "stack_mc.conduction.electrodes[1]", e[1], "eV")?;
        iv = iv.with_electrodes(
            ElectrodeOffsets::from_ev(
                origin.value(),
                Source::Assumed,
                far.value(),
                Source::Assumed,
            )
            .map_err(|e| invalid("electrodes", &e))?,
        );
    }
    if let Some(f) = &c.image_force {
        let eps = reported_user(
            reported,
            "stack_mc.conduction.image_force.optical_permittivity",
            f.optical_permittivity,
            "1",
        )?;
        let pieces = f.pieces.unwrap_or(DEFAULT_IMAGE_FORCE_PIECES);
        let pieces = usize::try_from(pieces)
            .map_err(|_| CliError::Invalid("image_force.pieces is too large".into()))?;
        iv = iv.with_image_force(
            ImageForce::new(eps.value()).map_err(|e| invalid("image_force", &e))?,
            pieces,
        );
    }
    let fresh = StackState {
        defects: &[],
        spot: None,
    };
    let injection = iv
        .injection_by_group(&fresh, voltage, &groups)
        .map_err(|e| CliError::Run(format!("[stack_mc.conduction]: {e}")))?;
    // The energy-window report of each mechanism behind that current
    // (issue #521): the summary carries it so a truncated current cannot be
    // read as a result.
    let windows = iv
        .mechanism_windows(voltage, &groups)
        .map_err(|e| CliError::Run(format!("[stack_mc.conduction]: {e}")))?;
    let windows = paired_windows(windows, &c.mechanisms);
    Ok((injection, windows))
}

/// Runs `[stack_mc]`.
pub(super) fn run_stack_mc(
    r: &RateLawSection,
    m: &StackMcSection,
    population: Option<&PopulationSection>,
    loaded: &[LoadedLayer],
) -> Result<SampleOutput<StackMcSummary>, CliError> {
    let mut reported = Vec::new();
    // The power law needs one thickness and `Input::parse` refused it, so
    // no law built here reads `t_ox`; NaN makes a slip fail loudly.
    let (law, law_reported) = build_law(r, f64::NAN)?;
    reported.extend(law_reported);
    let voltage = reported_user(&mut reported, "stack_mc.voltage", m.voltage, "V")?.value();
    let temperature =
        reported_user(&mut reported, "stack_mc.temperature", m.temperature, "K")?.value();
    let end_time = match m.end_time {
        Some(n) => reported_user(&mut reported, "stack_mc.end_time", n, "s")?.value(),
        None => f64::INFINITY,
    };
    let section = m.geometry_name();
    let geometry = section_geometry("stack_mc", section, m.r_inner, &mut reported)?;
    let inputs = m.layers.as_deref().unwrap_or_default();
    let mut layers = Vec::with_capacity(inputs.len());
    // A layer's own law, if it has one; the others use the top-level `law`.
    let mut own_laws: Vec<Option<Box<dyn GenerationRate>>> = Vec::with_capacity(inputs.len());
    let mut law_names = Vec::with_capacity(inputs.len());
    for (i, l) in inputs.iter().enumerate() {
        let key = |k: &str| format!("stack_mc.layers[{i}].{k}");
        if let Some(own) = &l.rate_law {
            let (built, own_reported) =
                build_law_in(&format!("stack_mc.layers[{i}].rate_law"), own, f64::NAN)?;
            reported.extend(own_reported);
            own_laws.push(Some(built));
            law_names.push(own.law_name().name().to_owned());
        } else {
            own_laws.push(None);
            law_names.push(r.law_name().name().to_owned());
        }
        let a0 = match l.a0 {
            Some(n) => reported_user(&mut reported, &key("a0"), n, "m")?,
            None => {
                reported.push(ReportedParameter::library(&key("a0"), &SWEEP_A0));
                SWEEP_A0
            }
        };
        let area = reported_user(&mut reported, &key("area"), l.area, "m^2")?;
        let thickness = reported_user(&mut reported, &key("thickness"), l.thickness, "m")?;
        let from_file = loaded.get(i);
        let eps_r = reported_eps(
            &mut reported,
            &key("eps_r"),
            l.eps_r,
            from_file.and_then(|f| f.library),
        )?;
        // A structure file's lattice is its integer counts: not re-derived.
        let lattice = match from_file {
            Some(f) => f.lattice,
            None => Lattice::from_parameters(a0, area, thickness)
                .map_err(|e| CliError::Run(format!("[stack_mc].layers[{i}]: {e}")))?,
        };
        layers.push(StackLayer {
            lattice,
            eps_r: eps_r.value(),
        });
    }
    let rule = m
        .neighbour_rule
        .unwrap_or(crate::input::NeighbourRule::Face);
    let laws: Vec<&dyn GenerationRate> = own_laws
        .iter()
        .map(|o| o.as_deref().unwrap_or(law.as_ref()))
        .collect();
    let first = m.first_sample.unwrap_or(0);
    // Reuse the runner's nominal stack for the field report in either case.
    let varied;
    let mut plain;
    let (stack, solve, paths, results, population) = if let Some(p) = population {
        varied = StackPopulation::new(
            p.spec(),
            &layers,
            rule.to_library(),
            &laws,
            voltage,
            temperature,
            end_time,
        )
        .map_err(stack_population_error)?;
        let samples = varied
            .run(m.seed, first, m.samples)
            .map_err(stack_population_error)?;
        let fractions = stack::failure_fractions(&samples, &p.report_times);
        let (draws, results) = samples.into_iter().map(|s| (s.draw, s.stack)).unzip();
        (
            varied.stack(),
            None,
            Vec::new(),
            results,
            Some(PopulationOutput { draws, fractions }),
        )
    } else {
        plain = Stack::new(
            &layers,
            rule.to_library(),
            &laws,
            voltage,
            temperature,
            end_time,
        )
        .map_err(|e| stack_error(&e))?
        .with_geometry(geometry)
        .map_err(|e| stack_error(&e))?;
        let solve = if let Some(c) = &m.conduction {
            let (solve, windows) = solve_stack_conduction(
                c,
                m,
                &layers,
                voltage,
                temperature,
                geometry,
                &mut reported,
            )?;
            for (j, w) in windows
                .iter()
                .enumerate()
                .filter_map(|(j, w)| w.as_ref().map(|(w, _)| (j, w)))
                .filter(|(_, w)| w.truncated)
            {
                eprintln!(
                    "warning: [stack_mc.conduction] mechanism {j} (kind = \"{}\") integrated to \
                     {} k_B T above the cathode Fermi level with the part above it not shown \
                     negligible; its current is a lower bound, not a result",
                    c.mechanisms[j].kind, w.window_kt_used
                );
            }
            plain = plain.with_conduction(&solve).map_err(|e| stack_error(&e))?;
            Some((solve, windows))
        } else {
            None
        };
        let problems = plain.problems().map_err(|e| stack_error(&e))?;
        let paths: Vec<String> = problems
            .iter()
            .map(|p| path_name(p.path()).to_owned())
            .collect();
        let results = stack::run_problems(&problems, m.seed, first, m.samples)
            .map_err(|e| stack_error(&e))?;
        (&plain, solve, paths, results, None)
    };

    let n_layers = layers.len();
    let fractions = stack::layer_fractions(n_layers, results.iter().map(|r| r.layer));
    let mut out_of_range: Vec<OutOfRange> = Vec::new();
    OutOfRange::keep_first(
        &mut out_of_range,
        results
            .iter()
            .flat_map(|r| &r.layer_results)
            .flat_map(|r| &r.out_of_range),
    );
    // As for the integrator: a sample with no breakdown is `censored` at the
    // end time, `inf` when there is none.
    let mut columns: Vec<(Cow<'static, str>, Column)> = vec![
        (
            "sample".into(),
            Column::Index(results.iter().map(|r| r.sample).collect()),
        ),
        (
            "layer".into(),
            Column::OptionalIndex(results.iter().map(|r| r.layer).collect()),
        ),
        (
            "t_BD".into(),
            Column::Float(results.iter().map(|r| r.t_bd.unwrap_or(end_time)).collect()),
        ),
        (
            "censored".into(),
            Column::Flag(results.iter().map(|r| r.t_bd.is_none()).collect()),
        ),
    ];
    for i in 0..n_layers {
        columns.push((
            Cow::Owned(format!("defects_{i}")),
            Column::Count(results.iter().map(|r| r.layer_results[i].defects).collect()),
        ));
    }
    let conduction = solve.map(|(solve, windows)| {
        let mut times: Vec<f64> = results.iter().filter_map(|r| r.t_bd).collect();
        times.sort_by(f64::total_cmp);
        let failing_layer = fractions
            .counts
            .iter()
            .enumerate()
            .filter(|&(_, &c)| c > 0)
            .fold(None, |best: Option<(usize, u64)>, (i, &c)| match best {
                Some((_, b)) if b >= c => best,
                _ => Some((i, c)),
            })
            .map(|(i, _)| i);
        let layer_conduction = (0..n_layers)
            .map(|i| {
                (
                    format!("layer_{i}"),
                    layer_conduction_summary(stack, i, solve.energy[i]),
                )
            })
            .collect();
        let mechanism_windows = window_summaries(windows);
        StackConductionSummary {
            current_density: solve.current_density,
            injected_flux: solve.flux,
            fields_include_builtin_field: true,
            median_t_bd: times.get(times.len() / 2).copied(),
            failing_layer,
            layers: layer_conduction,
            mechanism_windows,
            not_in_effect: not_in_effect(&ConductionModels::STACK_MC),
        }
    });
    let summary = StackMcSummary {
        law: r.law_name().name().to_owned(),
        geometry: (section != StackGeometry::Planar).then(|| section.name().to_owned()),
        r_inner: stack.r_inner(),
        voltage,
        layer_field: stack.layer_fields().to_vec(),
        paths,
        seed: m.seed,
        first_sample: first,
        samples: m.samples,
        neighbour_rule: rule.name().to_owned(),
        cells: layers
            .iter()
            .map(|l| {
                let (nx, ny, nz) = l.lattice.dims();
                [nx, ny, nz]
            })
            .collect(),
        broken_down: fractions.counts.iter().sum(),
        failing_layer_counts: fractions.counts,
        failing_layer_fractions: fractions.of_samples,
        // The summary holds finite numbers only: 0 when nothing broke down
        // (`broken_down` says so).
        failing_layer_fractions_of_broken_down: fractions
            .of_broken_down
            .iter()
            .map(|f| f.unwrap_or(0.0))
            .collect(),
        layer_laws: law_names,
        time_calibrated: results
            .iter()
            .flat_map(|r| &r.layer_results)
            .all(|r| r.time_calibrated),
        out_of_range: out_of_range.iter().map(ToString::to_string).collect(),
        conduction,
    };
    Ok((summary, reported, columns, population))
}

fn layer_conduction_summary(stack: &Stack<'_>, i: usize, energy: f64) -> StackLayerConduction {
    let law = stack.laws()[i];
    let validity = law.validity();
    // A coaxial sub-slab gives the same drive and weight to all of its
    // lateral cells, so one evaluation per depth gives the cell mean.
    let (drives, weights, stride, count) = if let Some(drives) = stack.cell_drives().get(i) {
        let (nx, ny, nz) = stack.layers()[i].lattice.dims();
        (
            drives.as_slice(),
            Some(&stack.cell_weights()[i]),
            (nx * ny) as usize,
            f64::from(nz),
        )
    } else {
        (std::slice::from_ref(&stack.drives()[i]), None, 1, 1.0)
    };
    let mut rate = 0.0;
    let mut branches = Vec::new();
    let mut flags: Vec<OutOfRange> = Vec::new();
    for (cell, drive) in drives.iter().enumerate().step_by(stride) {
        let weight = weights.map_or(1.0, |w| w[cell]);
        rate += law.rate(drive) * weight / count;
        if let Some(branch) = law.yield_branch(drive) {
            if !branches.contains(&branch) {
                branches.push(branch);
            }
        }
        OutOfRange::keep_first(&mut flags, &validity.check(drive));
    }
    let (yield_branch, yield_branches) = match branches.as_slice() {
        [branch] => (Some(yield_branch_token(*branch)), Vec::new()),
        _ => (None, branches.into_iter().map(yield_branch_token).collect()),
    };
    StackLayerConduction {
        field: stack.layer_fields()[i],
        energy,
        rate,
        yield_branch,
        yield_branches,
        out_of_range_count: flags.len(),
        out_of_range: flags.iter().map(ToString::to_string).collect(),
    }
}

/// The models of the conduction and breakdown chain that a `[stack_mc]` run
/// can use beyond the ones it always uses. Each flag says whether the run
/// used that model; [`not_in_effect`] lists the names of those it did not.
/// A model that reaches `[stack_mc]` is switched on here and drops out of the
/// report without any edit to the list.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct ConductionModels {
    /// Breakdown of a graded film as one percolating film (`OneLattice`).
    one_lattice: bool,
    /// Delivery of carriers that is not ballistic.
    non_ballistic_delivery: bool,
    /// Hole conduction (`with_holes`).
    holes: bool,
    /// The interface step (`with_interface_steps`).
    interface_step: bool,
    /// A semiconductor electrode (`with_semiconductor`).
    semiconductor_electrode: bool,
}

impl ConductionModels {
    /// What the `[stack_mc.conduction]` run builds today: one lattice per
    /// layer, ballistic delivery, electrons only, no interface step, metal
    /// electrodes. The yield above 3.5 eV is not a flag: it is a branch of
    /// the law, reported per layer in the yield branch fields.
    const STACK_MC: Self = Self {
        one_lattice: false,
        non_ballistic_delivery: false,
        holes: false,
        interface_step: false,
        semiconductor_electrode: false,
    };
}

/// The names of the models in `used` that the run did not use, for
/// `stack_mc.conduction.not_in_effect`.
fn not_in_effect(used: &ConductionModels) -> Vec<String> {
    [
        (used.one_lattice, "graded_film_as_one_percolating_film"),
        (used.non_ballistic_delivery, "non_ballistic_delivery"),
        (used.holes, "hole_conduction"),
        (used.interface_step, "interface_step"),
        (used.semiconductor_electrode, "semiconductor_electrode"),
    ]
    .into_iter()
    .filter(|&(in_use, _)| !in_use)
    .map(|(_, name)| name.to_owned())
    .collect()
}

/// The stable output token of a yield branch.
fn yield_branch_token(branch: YieldBranch) -> String {
    match branch {
        YieldBranch::PowerLaw => "power_law",
        YieldBranch::TabulatedHighEnergy => "tabulated_high_energy",
    }
    .to_owned()
}

#[cfg(test)]
mod not_in_effect_tests {
    use super::*;

    #[test]
    fn the_yield_above_3_5_ev_is_never_listed_as_absent() {
        let names = not_in_effect(&ConductionModels::STACK_MC);
        assert!(names.iter().all(|n| !n.contains("yield")), "{names:?}");
        assert!(names.contains(&"non_ballistic_delivery".to_owned()));
    }

    #[test]
    fn a_model_the_run_used_is_not_listed() {
        let used = ConductionModels {
            holes: true,
            semiconductor_electrode: true,
            ..ConductionModels::STACK_MC
        };
        let names = not_in_effect(&used);
        assert!(!names.contains(&"hole_conduction".to_owned()));
        assert!(!names.contains(&"semiconductor_electrode".to_owned()));
        assert_eq!(names.len(), 3);
    }
}

//! `stack.structure` and `stack_mc.structure`: layers from a structure file
//! (`frenkel::structure`, `docs/design/m6-cli.md`, "Structure files").
//!
//! The file is read by the library and written into the input as the layers it
//! stands for, which is then validated as an inline input is. A `[stack_mc]`
//! layer keeps the file's lattice, built from its integer counts.

use std::borrow::Cow;
use std::collections::{btree_map::Entry, BTreeMap};
use std::path::Path;

use frenkel::lattice::Lattice;
use frenkel::materials::Reported;
use frenkel::structure::{self, Permittivity, Structure};

use super::read_referenced_file;
use crate::error::CliError;
use crate::input::{Input, LayerInput, Number, StackMcLayerInput, StackMcSection};
use crate::output::{PermittivityProvenance, StructureFileSummary, StructureLayerSummary};

/// What the runner needs of a `[stack_mc]` layer beyond its input keys.
pub(super) struct LoadedLayer {
    pub(super) lattice: Lattice,
    pub(super) library: Option<&'static Reported>,
}

/// The files of an input, loaded. All empty for an input with no `structure`.
#[derive(Default)]
pub(super) struct Loaded {
    /// The input with the files' layers filled in.
    pub(super) input: Option<Input>,
    /// Catalog entry of each `[stack]` layer's permittivity.
    pub(super) stack_library: Vec<Option<&'static Reported>>,
    pub(super) stack_mc: Vec<LoadedLayer>,
    pub(super) summaries: Vec<StructureFileSummary>,
}

/// Reads the structure file at `path`, resolved against `base_dir`.
pub(crate) fn read_structure_file(path: &str, base_dir: Option<&Path>) -> Result<String, CliError> {
    read_referenced_file("structure", "structure file", path, base_dir)
}

fn refused(section: &str, path: &str, e: &structure::StructureError) -> CliError {
    CliError::Invalid(format!("[{section}] structure file {path}: {e}"))
}

fn library_of(p: Permittivity) -> Option<&'static Reported> {
    match p {
        Permittivity::Inline => None,
        Permittivity::Library { entry, .. } => Some(entry),
    }
}

fn number(value: f64) -> Number {
    Number {
        value,
        uncertainty: None,
    }
}

fn summary(section: &'static str, path: &str, sha256: &str, s: &Structure) -> StructureFileSummary {
    StructureFileSummary {
        section,
        path: path.to_owned(),
        sha256: sha256.to_owned(),
        entry_face: s.entry_face.name(),
        layers: s
            .layers
            .iter()
            .map(|l| StructureLayerSummary {
                name: l.name.clone(),
                thickness: l.field_layer.thickness,
                cells: l.cells().map(|(x, y, z)| [x, y, z]),
                eps_r: l.field_layer.eps_r,
                permittivity: match l.permittivity {
                    Permittivity::Inline => PermittivityProvenance::Inline,
                    Permittivity::Library { set, entry } => PermittivityProvenance::Library {
                        set,
                        reference: match entry.parameter.source() {
                            frenkel::parameter::Source::Citation(k)
                            | frenkel::parameter::Source::Formula(k) => k,
                            frenkel::parameter::Source::Assumed => "assumed",
                        },
                        kind: format!("{:?}", entry.kind).to_lowercase(),
                        conditions: entry.location,
                    },
                },
            })
            .collect(),
    }
}

/// The `[stack_mc]` layers of the file, with the settings of each by name.
fn stack_mc_layers(
    m: &StackMcSection,
    path: &str,
    s: &Structure,
    loaded: &mut Vec<LoadedLayer>,
) -> Result<Vec<StackMcLayerInput>, CliError> {
    let stack = s
        .stack_layers()
        .map_err(|e| refused("stack_mc", path, &e))?;
    let mut settings: BTreeMap<_, _> = m.layer_settings.clone().unwrap_or_default();
    let mut out = Vec::with_capacity(stack.len());
    for (l, built) in s.layers.iter().zip(stack) {
        let own = settings.remove(&l.name);
        let lattice = built.lattice;
        out.push(StackMcLayerInput {
            a0: Some(number(lattice.a0().value())),
            area: number(lattice.area().value()),
            thickness: number(lattice.thickness().value()),
            eps_r: number(built.eps_r),
            rate_law: own.as_ref().and_then(|o| o.rate_law.clone()),
            barrier_offset: own.as_ref().and_then(|o| o.barrier_offset),
            mass_ratio: own.as_ref().and_then(|o| o.mass_ratio),
            grading: own.and_then(|o| o.grading),
        });
        loaded.push(LoadedLayer {
            lattice,
            library: library_of(l.permittivity),
        });
    }
    if let Some(name) = settings.keys().next() {
        return Err(CliError::Invalid(format!(
            "stack_mc.layer_settings.{name}: the structure file {path} has no layer of that name"
        )));
    }
    Ok(out)
}

/// Loads the structure files of `input`, reading each through `read`.
pub(super) fn load<'a>(
    input: &Input,
    mut read: impl FnMut(&str) -> Result<Cow<'a, str>, CliError>,
) -> Result<Loaded, CliError> {
    input.validate_layer_sources()?;
    let stack = input.stack.as_ref().and_then(|s| s.structure.as_deref());
    let stack_mc = input.stack_mc.as_ref().and_then(|m| m.structure.as_deref());
    let mut loaded = Loaded::default();
    if stack.is_none() && stack_mc.is_none() {
        return Ok(loaded);
    }
    let mut resolved = input.clone();
    let mut files = BTreeMap::new();
    for (section, path) in [("stack", stack), ("stack_mc", stack_mc)] {
        let Some(path) = path else { continue };
        if let Entry::Vacant(entry) = files.entry(path) {
            let text = read(path)?;
            let structure = structure::read(&text).map_err(|e| refused(section, path, &e))?;
            entry.insert((structure, crate::sha256_hex(text.as_bytes())));
        }
    }
    if let (Some(path), Some(section)) = (stack, resolved.stack.as_mut()) {
        let (s, hash) = &files[path];
        section.structure = None;
        section.layers = Some(
            s.layers
                .iter()
                .map(|l| LayerInput {
                    thickness: number(l.field_layer.thickness),
                    eps_r: number(l.field_layer.eps_r),
                })
                .collect(),
        );
        loaded.stack_library = s
            .layers
            .iter()
            .map(|l| library_of(l.permittivity))
            .collect();
        loaded.summaries.push(summary("stack", path, hash, s));
    }
    if let (Some(path), Some(section)) = (stack_mc, resolved.stack_mc.as_mut()) {
        let (s, hash) = &files[path];
        section.layers = Some(stack_mc_layers(section, path, s, &mut loaded.stack_mc)?);
        section.structure = None;
        section.layer_settings = None;
        loaded.summaries.push(summary("stack_mc", path, hash, s));
    }
    resolved.validate()?;
    loaded.input = Some(resolved);
    Ok(loaded)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_path_is_read_once_with_provenance_for_both_sections() {
        let json = r#"{
            "format_version": 1, "length_unit_m": 1e-9, "entry_face": "top",
            "lattice_constant": 1, "lateral_extent": 1,
            "layers": [{"name": "il", "thickness": 1, "eps_r": [4, 0]}]
        }"#;
        let other = json.replace("[4, 0]", "[8, 0]");
        for mc_path in ["field.json", "mc.json"] {
            let input = Input::parse(&format!(
                r#"
                schema_version = 1
                [stack]
                voltage = 1
                structure = "field.json"
                [rate_law]
                law = "one_over_e"
                lambda_ref = 1e-3
                E_ref = 5e8
                G = 3e9
                [stack_mc]
                voltage = 1
                temperature = 300
                seed = 1
                samples = 1
                structure = "{mc_path}"
            "#
            ))
            .unwrap();
            let mut reads = Vec::new();
            let loaded = load(&input, |path| {
                reads.push(path.to_owned());
                Ok(Cow::Borrowed(if path == "mc.json" { &other } else { json }))
            })
            .unwrap();
            let expected = if mc_path == "field.json" {
                vec!["field.json"]
            } else {
                vec!["field.json", "mc.json"]
            };
            assert_eq!(reads, expected);
            let [field, mc] = loaded.summaries.as_slice() else {
                panic!("expected both sections")
            };
            assert_eq!(
                (field.section, field.path.as_str()),
                ("stack", "field.json")
            );
            assert_eq!((mc.section, mc.path.as_str()), ("stack_mc", mc_path));
            assert_eq!(field.sha256, crate::sha256_hex(json.as_bytes()));
            let mc_text = if mc_path == "mc.json" { &other } else { json };
            assert_eq!(mc.sha256, crate::sha256_hex(mc_text.as_bytes()));
        }
    }
}

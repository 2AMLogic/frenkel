//! Reader of the shared dielectric structure file, `format_version` 1: a JSON
//! layer stack that more than one engine reads and none owns. The format is
//! specified outside this repository; the rules this reader follows are in
//! `docs/design/shared-blocks.md`, section 13, and its input contract in
//! `docs/design/m6-cli.md`, "Structure files".
//!
//! The choices this reader makes where the format leaves them open
//! (section 13.5 of that note):
//!
//! - A file without `lattice_constant` or `lateral_extent` is read, but has
//!   no lattice: [`Structure::stack_layers`] refuses it. No cell size or area
//!   is taken from anywhere else.
//! - An open bottom layer (no `thickness`) is refused.
//! - The **top** layer of the file is at the electrode at the applied
//!   voltage and the bottom layer at the grounded one. [`Structure::layers`]
//!   is in frenkel's order, from the applied voltage to ground, which is the
//!   reverse of the file's. `entry_face` is a beam property and does not
//!   change the order.
//! - A `material` with no inline `eps_r` is looked up in
//!   [`crate::materials`], which records no phases: only the phase
//!   `"unspecified"` is mapped ([`material_set`]), and the set must hold
//!   exactly one permittivity.
//!
//! ```
//! let text = r#"{
//!     "format_version": 1, "length_unit_m": 1e-9, "entry_face": "top",
//!     "lattice_constant": 0.5, "lateral_extent": 10,
//!     "layers": [
//!         {"name": "interlayer", "thickness": 1, "eps_r": [3.9, 0]},
//!         {"name": "high-k", "thickness": 3,
//!          "material": {"key": "HfO2", "phase": "unspecified"}}
//!     ]
//! }"#;
//! let s = frenkel::structure::read(text).unwrap();
//! assert_eq!(s.layers[0].name, "high-k");
//! assert_eq!(s.layers[0].cells(), Some((20, 20, 6)));
//! assert_eq!(s.layers[0].field_layer.eps_r, 25.0);
//! ```

use std::{collections::BTreeMap, fmt};

use serde::de::{self, Deserializer, MapAccess, SeqAccess, Visitor};
use serde_json::value::RawValue;

use crate::fields::Layer;
use crate::lattice::{cell_count, Lattice, LatticeError, Quantity};
use crate::materials::{self, MaterialSet, Reported};
use crate::parameter::Parameter;
use crate::stack::StackLayer;

/// The `format_version` this reader accepts.
pub const FORMAT_VERSION: u64 = 1;

/// The one `material.phase` that resolves to a catalog set: the sets of
/// [`crate::materials`] record no phase.
pub const UNSPECIFIED_PHASE: &str = "unspecified";

const TOP_FIELDS: [&str; 7] = [
    "format_version",
    "length_unit_m",
    "entry_face",
    "lateral_extent",
    "lattice_constant",
    "layers",
    "doping",
];
const LAYER_FIELDS: [&str; 4] = ["name", "material", "thickness", "eps_r"];
const MATERIAL_FIELDS: [&str; 2] = ["key", "phase"];

/// The face a beam enters. frenkel has no entry surface and only records it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EntryFace {
    /// The top of the file's stack.
    Top,
    /// The bottom of the file's stack.
    Bottom,
}

impl EntryFace {
    /// The name in the file.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Top => "top",
            Self::Bottom => "bottom",
        }
    }
}

/// Where a layer's permittivity came from.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Permittivity {
    /// The layer's own `eps_r`.
    Inline,
    /// The one permittivity of a catalog set.
    Library {
        /// Name of the [`MaterialSet`].
        set: &'static str,
        /// The entry, with its citation, kind and stated conditions.
        entry: &'static Reported,
    },
}

/// One layer of the file.
#[derive(Debug, Clone)]
pub struct StructureLayer {
    /// The layer's `name`.
    pub name: String,
    /// Thickness (m) and relative permittivity. With a lattice the thickness
    /// is `nz * a0`, else the file's `thickness * length_unit_m`.
    pub field_layer: Layer,
    /// The layer with its lattice, when the file defines one.
    pub stack_layer: Option<StackLayer>,
    /// Provenance of the permittivity.
    pub permittivity: Permittivity,
}

impl StructureLayer {
    /// Cell counts `(nx, ny, nz)`, when the file defines a lattice.
    #[must_use]
    pub fn cells(&self) -> Option<(u32, u32, u32)> {
        self.stack_layer.map(|l| l.lattice.dims())
    }
}

/// A structure file, read.
#[derive(Debug, Clone)]
pub struct Structure {
    /// The file's `entry_face`.
    pub entry_face: EntryFace,
    /// The layers from the electrode at the applied voltage (the file's top)
    /// to the grounded one (its bottom).
    pub layers: Vec<StructureLayer>,
}

impl Structure {
    /// The layers of the field solve, in frenkel's order.
    #[must_use]
    pub fn field_layers(&self) -> Vec<Layer> {
        self.layers.iter().map(|l| l.field_layer).collect()
    }

    /// The layers with their lattices, in frenkel's order.
    ///
    /// # Errors
    ///
    /// [`StructureError::NoLattice`] if the file lacks `lattice_constant` or
    /// `lateral_extent`.
    pub fn stack_layers(&self) -> Result<Vec<StackLayer>, StructureError> {
        self.layers
            .iter()
            .map(|l| l.stack_layer.ok_or(StructureError::NoLattice))
            .collect()
    }
}

/// A layer as an error names it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LayerRef {
    /// Position in the file's `layers`, bottom first.
    pub index: usize,
    /// The `name`, when the layer has a usable one.
    pub name: Option<String>,
}

impl fmt::Display for LayerRef {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.name {
            Some(n) => write!(f, "layer `{n}` (layers[{}])", self.index),
            None => write!(f, "layers[{}]", self.index),
        }
    }
}

/// Why a structure file was refused.
#[derive(Debug, Clone, PartialEq)]
pub enum StructureError {
    /// Not JSON, or an object with a repeated key.
    Json(String),
    /// `format_version` is missing or not the integer 1.
    Version(String),
    /// A key the format does not define.
    UnknownField {
        /// The layer holding it, if any.
        layer: Option<LayerRef>,
        /// The key.
        field: String,
    },
    /// A required key is absent.
    Missing {
        /// The layer lacking it, if any.
        layer: Option<LayerRef>,
        /// The key.
        field: &'static str,
    },
    /// A value of the wrong type or out of range.
    Invalid {
        /// The layer holding it, if any.
        layer: Option<LayerRef>,
        /// The key.
        field: &'static str,
        /// What is required.
        reason: &'static str,
    },
    /// A layer `name` used twice.
    DuplicateName(LayerRef),
    /// A layer above the bottom one has no `thickness`.
    MissingThickness(LayerRef),
    /// The bottom layer is open: frenkel reads only finite dielectric layers.
    OpenLayer(LayerRef),
    /// A length is not a whole number of cells, or the lattice is too large.
    Lattice {
        /// The layer, or `None` for `lateral_extent`.
        layer: Option<LayerRef>,
        /// The lattice's reason.
        error: LatticeError,
    },
    /// The file lacks `lattice_constant` or `lateral_extent`.
    NoLattice,
    /// `eps_r` has a nonzero imaginary part: frenkel's solve has no loss.
    Lossy(LayerRef),
    /// No catalog set for `(key, phase)`: the layer needs an inline `eps_r`.
    UnknownMaterial {
        /// The layer.
        layer: LayerRef,
        /// `material.key`.
        key: String,
        /// `material.phase`.
        phase: String,
    },
    /// The catalog set does not hold exactly one permittivity: the layer
    /// needs an inline `eps_r`.
    NotOneValue {
        /// The layer.
        layer: LayerRef,
        /// Name of the set.
        set: &'static str,
        /// Permittivities it holds.
        count: usize,
    },
}

impl fmt::Display for StructureError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let at = |l: &Option<LayerRef>| l.as_ref().map_or_else(String::new, |l| format!("{l}: "));
        match self {
            Self::Json(m) => write!(f, "not a structure file: {m}"),
            Self::Version(found) => write!(
                f,
                "format_version must be the integer {FORMAT_VERSION}, found {found}"
            ),
            Self::UnknownField { layer, field } => {
                write!(f, "{}unknown field `{field}`", at(layer))
            }
            Self::Missing { layer, field } => write!(f, "{}`{field}` is required", at(layer)),
            Self::Invalid {
                layer,
                field,
                reason,
            } => write!(f, "{}`{field}` {reason}", at(layer)),
            Self::DuplicateName(l) => write!(f, "{l}: the name is already used"),
            Self::MissingThickness(l) => write!(
                f,
                "{l}: `thickness` is required on every layer above the bottom one"
            ),
            Self::OpenLayer(l) => write!(
                f,
                "{l}: the layer is open (no `thickness`); frenkel does not truncate it, \
                 give it a finite thickness"
            ),
            Self::Lattice { layer, error } => match layer {
                Some(l) => write!(f, "{l}: {error}"),
                None => write!(f, "lateral_extent: {error}"),
            },
            Self::NoLattice => f.write_str(
                "the file defines no lattice: it needs both `lattice_constant` and \
                 `lateral_extent`",
            ),
            Self::Lossy(l) => write!(f, "{l}: `eps_r` must have a zero imaginary part"),
            Self::UnknownMaterial { layer, key, phase } => write!(
                f,
                "{layer}: no permittivity is mapped for material `{key}` in phase `{phase}`; \
                 give an inline `eps_r`"
            ),
            Self::NotOneValue { layer, set, count } => write!(
                f,
                "{layer}: the material set {set} holds {count} permittivities, not one; \
                 give an inline `eps_r`"
            ),
        }
    }
}

impl std::error::Error for StructureError {}

/// The catalog set of `(key, phase)`. The sets record no phase, so only
/// [`UNSPECIFIED_PHASE`] is mapped: any other phase would take a value that
/// may be of another one.
#[must_use]
pub fn material_set(key: &str, phase: &str) -> Option<MaterialSet> {
    if phase != UNSPECIFIED_PHASE {
        return None;
    }
    [
        materials::HFO2,
        materials::AL2O3,
        materials::SIN,
        materials::SIO2,
        materials::SICOH,
    ]
    .into_iter()
    .find(|s| s.name == key)
}

type JsonObject<'a> = BTreeMap<String, Json<'a>>;

struct Json<'a> {
    raw: &'a str,
    contents: JsonContents<'a>,
}

enum JsonContents<'a> {
    Object(JsonObject<'a>),
    Array(Vec<Json<'a>>),
    String(String),
    Scalar,
}

impl<'a> Json<'a> {
    /// RawValue checks JSON syntax without converting numbers. Visit containers
    /// ourselves to catch repeated keys, including inside ignored fields.
    fn parse(raw: &'a RawValue, depth: usize) -> serde_json::Result<Self> {
        let raw = raw.get();
        let contents = match raw.as_bytes()[0] {
            token @ (b'{' | b'[') => {
                // Each child starts a fresh deserializer. Preserve serde_json's
                // nesting bound across those calls.
                if depth >= 127 {
                    return Err(de::Error::custom("recursion limit exceeded"));
                }
                let mut d = serde_json::Deserializer::from_str(raw);
                let children = Children { depth: depth + 1 };
                if token == b'{' {
                    d.deserialize_map(children)?
                } else {
                    d.deserialize_seq(children)?
                }
            }
            b'"' => JsonContents::String(serde_json::from_str(raw)?),
            _ => JsonContents::Scalar,
        };
        Ok(Self { raw, contents })
    }

    fn as_object(&self) -> Option<&JsonObject<'a>> {
        match &self.contents {
            JsonContents::Object(map) => Some(map),
            _ => None,
        }
    }

    fn as_array(&self) -> Option<&[Self]> {
        match &self.contents {
            JsonContents::Array(items) => Some(items),
            _ => None,
        }
    }

    fn as_str(&self) -> Option<&str> {
        match &self.contents {
            JsonContents::String(s) => Some(s),
            _ => None,
        }
    }

    fn as_f64(&self) -> Option<f64> {
        // Parse the original decimal directly for correct binary64 rounding,
        // independent of the serde_json features selected by other consumers.
        self.raw.parse::<f64>().ok().filter(|n| n.is_finite())
    }
}

struct Children {
    depth: usize,
}

impl<'de> Visitor<'de> for Children {
    type Value = JsonContents<'de>;

    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("a JSON object or array")
    }

    fn visit_seq<A: SeqAccess<'de>>(self, mut a: A) -> Result<Self::Value, A::Error> {
        let mut out = Vec::new();
        while let Some(raw) = a.next_element::<&RawValue>()? {
            out.push(Json::parse(raw, self.depth).map_err(de::Error::custom)?);
        }
        Ok(JsonContents::Array(out))
    }

    fn visit_map<A: MapAccess<'de>>(self, mut a: A) -> Result<Self::Value, A::Error> {
        let mut out = BTreeMap::new();
        while let Some(key) = a.next_key::<String>()? {
            if out.contains_key(&key) {
                return Err(de::Error::custom(format!("repeated key `{key}`")));
            }
            let raw: &RawValue = a.next_value()?;
            let value = Json::parse(raw, self.depth).map_err(de::Error::custom)?;
            out.insert(key, value);
        }
        Ok(JsonContents::Object(out))
    }
}

/// One object of the file, with the layer it belongs to for messages.
struct Object<'a> {
    map: &'a JsonObject<'a>,
    layer: Option<&'a LayerRef>,
}

impl<'a> Object<'a> {
    fn known(&self, fields: &[&str]) -> Result<(), StructureError> {
        match self.map.keys().find(|k| !fields.contains(&k.as_str())) {
            Some(k) => Err(StructureError::UnknownField {
                layer: self.layer.cloned(),
                field: k.clone(),
            }),
            None => Ok(()),
        }
    }

    fn invalid(&self, field: &'static str, reason: &'static str) -> StructureError {
        StructureError::Invalid {
            layer: self.layer.cloned(),
            field,
            reason,
        }
    }

    fn required(&self, field: &'static str) -> Result<&'a Json<'a>, StructureError> {
        self.map.get(field).ok_or_else(|| StructureError::Missing {
            layer: self.layer.cloned(),
            field,
        })
    }

    /// An optional finite number above zero.
    fn positive(&self, field: &'static str) -> Result<Option<f64>, StructureError> {
        self.map
            .get(field)
            .map(|v| {
                v.as_f64()
                    .filter(|x| *x > 0.0)
                    .ok_or_else(|| self.invalid(field, "must be a finite number above zero"))
            })
            .transpose()
    }

    fn string(&self, field: &'static str) -> Result<&'a str, StructureError> {
        self.required(field)?
            .as_str()
            .ok_or_else(|| self.invalid(field, "must be a string"))
    }
}

/// `length` in coordinate units as a length in metres.
fn metres(
    object: &Object<'_>,
    field: &'static str,
    length: f64,
    unit: f64,
) -> Result<f64, StructureError> {
    let m = length * unit;
    if m.is_finite() && m > 0.0 {
        Ok(m)
    } else {
        Err(object.invalid(field, "is not a finite positive length in metres"))
    }
}

/// The permittivity of a layer: its inline `eps_r`, else the catalog's.
fn permittivity(
    object: &Object<'_>,
    layer: &LayerRef,
) -> Result<(f64, Permittivity), StructureError> {
    let material = object
        .map
        .get("material")
        .map(|v| {
            let map = v
                .as_object()
                .ok_or_else(|| object.invalid("material", "must be an object"))?;
            let m = Object {
                map,
                layer: object.layer,
            };
            m.known(&MATERIAL_FIELDS)?;
            Ok::<_, StructureError>((m.string("key")?, m.string("phase")?))
        })
        .transpose()?;
    if let Some(v) = object.map.get("eps_r") {
        let invalid_pair = || object.invalid("eps_r", "must be `[re, im]`, two finite numbers");
        let Some([re, im]) = v.as_array() else {
            return Err(invalid_pair());
        };
        let re = re.as_f64().ok_or_else(invalid_pair)?;
        let im = im.as_f64().ok_or_else(invalid_pair)?;
        if im != 0.0 {
            return Err(StructureError::Lossy(layer.clone()));
        }
        if re <= 0.0 {
            return Err(object.invalid("eps_r", "must have a real part above zero"));
        }
        return Ok((re, Permittivity::Inline));
    }
    let Some((key, phase)) = material else {
        return Err(object.invalid("eps_r", "or `material` is required"));
    };
    let set = material_set(key, phase).ok_or_else(|| StructureError::UnknownMaterial {
        layer: layer.clone(),
        key: key.to_owned(),
        phase: phase.to_owned(),
    })?;
    let mut values = set.values(materials::Quantity::Permittivity);
    match (values.next(), values.count()) {
        (Some(entry), 0) => Ok((
            entry.parameter.value(),
            Permittivity::Library {
                set: set.name,
                entry,
            },
        )),
        (first, rest) => Err(StructureError::NotOneValue {
            layer: layer.clone(),
            set: set.name,
            count: usize::from(first.is_some()) + rest,
        }),
    }
}

/// A layer's name for messages, and its object.
type NamedLayer<'a> = (LayerRef, &'a JsonObject<'a>);

/// The names of the layers, checked and unique.
fn layer_refs<'a>(layers: &'a [Json<'a>]) -> Result<Vec<NamedLayer<'a>>, StructureError> {
    let mut out: Vec<NamedLayer<'_>> = Vec::with_capacity(layers.len());
    for (index, v) in layers.iter().enumerate() {
        let mut at = LayerRef { index, name: None };
        let Some(map) = v.as_object() else {
            return Err(StructureError::Invalid {
                layer: Some(at),
                field: "layers",
                reason: "entries must be objects",
            });
        };
        let object = Object {
            map,
            layer: Some(&at),
        };
        let name = object.string("name")?;
        let allowed = |c: char| c.is_ascii_alphanumeric() || "_.-".contains(c);
        if name.is_empty() || !name.chars().all(allowed) || name == "outer_boundary" {
            return Err(object.invalid(
                "name",
                "must match `[A-Za-z0-9_.-]+` and not be `outer_boundary`",
            ));
        }
        at.name = Some(name.to_owned());
        if out.iter().any(|(o, _)| o.name == at.name) {
            return Err(StructureError::DuplicateName(at));
        }
        out.push((at, map));
    }
    Ok(out)
}

/// Reads the text of a structure file.
///
/// # Errors
///
/// See [`StructureError`]. After checking JSON syntax and duplicate keys,
/// the reader checks the version before validating any other fields.
pub fn read(text: &str) -> Result<Structure, StructureError> {
    let value = serde_json::from_str(text)
        .and_then(|raw| Json::parse(raw, 0))
        .map_err(|e| StructureError::Json(e.to_string()))?;
    let Some(map) = value.as_object() else {
        return Err(StructureError::Json(
            "the top level is not an object".into(),
        ));
    };
    let top = Object { map, layer: None };
    let version = map.get("format_version");
    if version.and_then(|v| v.raw.parse().ok()) != Some(FORMAT_VERSION) {
        return Err(StructureError::Version(
            version.map_or("none", |v| v.raw).to_owned(),
        ));
    }
    top.known(&TOP_FIELDS)?;
    top.required("length_unit_m")?;
    let unit = top.positive("length_unit_m")?.unwrap_or_default();
    let entry_face = match top.string("entry_face")? {
        "top" => EntryFace::Top,
        "bottom" => EntryFace::Bottom,
        _ => return Err(top.invalid("entry_face", "must be `top` or `bottom`")),
    };
    if map.get("doping").is_some_and(|d| d.as_array().is_none()) {
        return Err(top.invalid("doping", "must be an array"));
    }
    let lateral = top.positive("lateral_extent")?;
    let constant = top.positive("lattice_constant")?;
    let a0 = constant
        .map(|c| metres(&top, "lattice_constant", c, unit))
        .transpose()?
        .map(|a| Parameter::assumed(a, "m"));
    // Ratios are taken in coordinate units (section 13.1); the lattice is
    // built from the counts and never re-derived in metres.
    let count = |layer: Option<&LayerRef>, quantity, length: f64, cell: f64| {
        cell_count(quantity, length / cell).map_err(|error| StructureError::Lattice {
            layer: layer.cloned(),
            error,
        })
    };
    let side = match (lateral, constant) {
        (Some(w), Some(c)) => Some(count(None, Quantity::Area, w, c)?),
        _ => None,
    };

    let layers = top
        .required("layers")?
        .as_array()
        .filter(|a| !a.is_empty())
        .ok_or_else(|| top.invalid("layers", "must be a non-empty array"))?;
    let mut out = Vec::with_capacity(layers.len());
    for (at, map) in layer_refs(layers)? {
        let object = Object {
            map,
            layer: Some(&at),
        };
        object.known(&LAYER_FIELDS)?;
        let Some(thickness) = object.positive("thickness")? else {
            return Err(if at.index == 0 {
                StructureError::OpenLayer(at)
            } else {
                StructureError::MissingThickness(at)
            });
        };
        let (eps_r, source) = permittivity(&object, &at)?;
        let nz = constant
            .map(|c| count(Some(&at), Quantity::Thickness, thickness, c))
            .transpose()?;
        let stack_layer = match (side, nz, a0) {
            (Some(n), Some(nz), Some(a0)) => {
                let lattice =
                    Lattice::from_cells(n, n, nz, a0).map_err(|error| StructureError::Lattice {
                        layer: Some(at.clone()),
                        error,
                    })?;
                Some(StackLayer { lattice, eps_r })
            }
            _ => None,
        };
        let t = match stack_layer {
            Some(l) => l.lattice.thickness().value(),
            None => metres(&object, "thickness", thickness, unit)?,
        };
        out.push(StructureLayer {
            name: at.name.unwrap_or_default(),
            field_layer: Layer::new(t, eps_r),
            stack_layer,
            permittivity: source,
        });
    }
    // The file lists bottom to top; frenkel from the applied voltage (top).
    out.reverse();
    Ok(Structure {
        entry_face,
        layers: out,
    })
}

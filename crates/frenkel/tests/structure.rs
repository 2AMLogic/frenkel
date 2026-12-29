//! The structure-file reader (`frenkel::structure`,
//! `docs/design/shared-blocks.md`, section 13).

use frenkel::fields::solve_stack_uncharged;
use frenkel::lattice::{LatticeError, Quantity};
use frenkel::structure::{read, EntryFace, Permittivity, StructureError};
use serde_json::{json, Value};

/// Bottom to top: an interlayer under HfO2.
fn base() -> Value {
    json!({
        "format_version": 1,
        "length_unit_m": 1e-9,
        "entry_face": "bottom",
        "lattice_constant": 0.5,
        "lateral_extent": 10,
        "layers": [
            {"name": "il", "thickness": 1.0, "eps_r": [3.9, 0]},
            {"name": "hk", "thickness": 3.0,
             "material": {"key": "HfO2", "phase": "unspecified"}}
        ]
    })
}

fn refuse(edit: impl FnOnce(&mut Value)) -> StructureError {
    let mut v = base();
    edit(&mut v);
    read(&v.to_string()).expect_err(&v.to_string())
}

fn remove(v: &mut Value, key: &str) {
    v.as_object_mut().unwrap().remove(key);
}

#[test]
fn reads_a_stack_in_the_order_from_the_voltage_electrode() {
    let s = read(&base().to_string()).unwrap();
    // The top of the file is the voltage electrode, whatever `entry_face`.
    assert_eq!(s.entry_face, EntryFace::Bottom);
    let names: Vec<&str> = s.layers.iter().map(|l| l.name.as_str()).collect();
    assert_eq!(names, ["hk", "il"]);
    assert_eq!(s.layers[0].cells(), Some((20, 20, 6)));
    assert_eq!(s.layers[1].cells(), Some((20, 20, 2)));
    assert_eq!(s.layers[1].permittivity, Permittivity::Inline);
    let Permittivity::Library { set, entry } = s.layers[0].permittivity else {
        panic!("not from the library");
    };
    assert_eq!((set, entry.parameter.value()), ("HfO2", 25.0));
    assert!(entry.location.contains("phase not stated"));
    let a0: f64 = 0.5 * 1e-9;
    let l = s.stack_layers().unwrap();
    assert_eq!(l[0].lattice.thickness().value(), 6.0 * a0);
    assert_eq!(l[0].lattice.area().value(), 400.0 * a0 * a0);
    assert_eq!(s.field_layers()[0].thickness, 6.0 * a0);
    // Asymmetric: the field of the first layer is the HfO2 one.
    let sol = solve_stack_uncharged(&s.field_layers(), 1.0).unwrap();
    assert!(sol.field[0] < sol.field[1]);
}

#[test]
fn length_unit_scales_and_doping_is_accepted() {
    let mut v = base();
    v["length_unit_m"] = json!(1e-6);
    v["doping"] = json!([{"anything": null}]);
    let s = read(&v.to_string()).unwrap();
    assert_eq!(s.layers[0].cells(), Some((20, 20, 6)));
    assert_eq!(s.layers[0].field_layer.thickness, 6.0 * (0.5 * 1e-6));
}

#[test]
fn ratios_within_the_tolerance_are_whole() {
    for (thickness, cell, n) in [(0.3, 0.1, 3), (3.000_002, 1.0, 3)] {
        let mut v = base();
        v["lattice_constant"] = json!(cell);
        v["layers"] = json!([{"name": "a", "thickness": thickness, "eps_r": [4, 0]}]);
        v["lateral_extent"] = json!(cell * 4.0);
        let s = read(&v.to_string()).unwrap();
        assert_eq!(s.layers[0].cells(), Some((4, 4, n)));
    }
}

#[test]
fn refuses_lengths_that_are_not_whole_cells() {
    let e = refuse(|v| v["layers"][1]["thickness"] = json!(3.000_01));
    let StructureError::Lattice {
        layer: Some(l),
        error: LatticeError::NotInteger { .. },
    } = e
    else {
        panic!("{e}");
    };
    assert_eq!(l.name.as_deref(), Some("hk"));
    let e = refuse(|v| v["layers"][0]["thickness"] = json!(0.2));
    assert!(
        matches!(
            e,
            StructureError::Lattice {
                error: LatticeError::BelowOneCell { .. },
                ..
            }
        ),
        "{e}"
    );
    let e = refuse(|v| v["lateral_extent"] = json!(10.25));
    assert!(
        matches!(e, StructureError::Lattice { layer: None, .. }),
        "{e}"
    );
    let e = refuse(|v| v["lateral_extent"] = json!(1e9));
    assert!(matches!(e, StructureError::Lattice { .. }), "{e}");
}

#[test]
fn unrepresentable_lattices_name_the_layer() {
    for (side, depth, unit, expected) in [
        (1 << 24, 1 << 16, 1.0, LatticeError::TooManyCells),
        (1, 1, 1e200, LatticeError::Unrepresentable(Quantity::Area)),
        (1, 1, 1e-200, LatticeError::Unrepresentable(Quantity::Area)),
    ] {
        let e = refuse(|v| {
            v["lattice_constant"] = json!(1);
            v["lateral_extent"] = json!(side);
            v["length_unit_m"] = json!(unit);
            v["layers"][0]["thickness"] = json!(depth);
        });
        assert!(
            matches!(e, StructureError::Lattice { layer: Some(ref l), error }
            if l.name.as_deref() == Some("il") && error == expected),
            "{e}"
        );
    }
}

#[test]
fn numeric_fields_require_json_number_tokens() {
    let text = r#"{
        "format_version": 1, "length_unit_m": 2.5e-9, "entry_face": "top",
        "layers": [{"name":"oxide","thickness":2,"eps_r":[3.75, 0]}]
    }"#;
    let layer = read(text).unwrap().layers[0].field_layer;
    assert_eq!((layer.thickness, layer.eps_r), (5e-9, 3.75));
    // A literal object must stay an object under feature unification, even
    // when its key matches serde_json's representation of a precise number.
    let object = text.replace("2.5e-9", r#"{"$serde_json::private::Number":"2.5e-9"}"#);
    assert!(matches!(
        read(&object),
        Err(StructureError::Invalid {
            field: "length_unit_m",
            ..
        })
    ));
}

#[test]
fn numeric_fields_round_to_the_nearest_binary64_value() {
    // Just above the midpoint between 1 and the next binary64 number.
    let text = r#"{
        "format_version": 1, "length_unit_m": 1, "entry_face": "top",
        "layers": [{"name":"oxide","thickness":2,
                    "eps_r":[1.00000000000000011102230246251565404236316680908203126, 0]}]
    }"#;
    let eps_r = read(text).unwrap().layers[0].field_layer.eps_r;
    assert_eq!(eps_r.to_bits(), 1.0_f64.to_bits() + 1);
}

#[test]
fn out_of_range_numbers_keep_their_field_context() {
    let text = r#"{
        "format_version": 1, "length_unit_m": 1, "entry_face": "top",
        "layers": [{"name":"high-k","thickness":2,"eps_r":[4, 0]}]
    }"#;
    assert!(matches!(
        read(&text.replace(r#""length_unit_m": 1"#, r#""length_unit_m": 1e400"#)),
        Err(StructureError::Invalid {
            layer: None,
            field: "length_unit_m",
            ..
        })
    ));
    for (from, to, field) in [
        (r#""thickness":2"#, r#""thickness":1e400"#, "thickness"),
        ("[4, 0]", "[1e400, 0]", "eps_r"),
        ("[4, 0]", "[4, 1e400]", "eps_r"),
    ] {
        let error = read(&text.replace(from, to)).unwrap_err();
        assert!(
            matches!(error, StructureError::Invalid { layer: Some(ref layer), field: key, .. }
                if layer.name.as_deref() == Some("high-k") && key == field),
            "{error}"
        );
    }
}

#[test]
fn numbers_in_unknown_versions_and_ignored_doping_are_not_converted() {
    for version in ["2", "1e400"] {
        let text = format!(r#"{{"format_version":{version},"new_field":1e400}}"#);
        assert_eq!(
            read(&text).unwrap_err(),
            StructureError::Version(version.to_owned())
        );
    }
    let text = base()
        .to_string()
        .replacen('{', r#"{"doping":[{"anything":1e400}],"#, 1);
    assert!(read(&text).is_ok());
    assert!(matches!(
        read(&text.replace("1e400", "1e")),
        Err(StructureError::Json(_))
    ));
}

#[test]
fn ignored_content_still_checks_duplicate_keys_and_nesting_depth() {
    let with_doping = |region: &str| {
        base()
            .to_string()
            .replacen('{', &format!(r#"{{"doping":[{region}],"#), 1)
    };
    let duplicate = with_doping(r#"{"profile":{"a":1,"\u0061":2}}"#);
    assert!(
        matches!(read(&duplicate), Err(StructureError::Json(e)) if e.contains("repeated key `a`"))
    );
    let nested = format!("{}0{}", "[".repeat(128), "]".repeat(128));
    assert!(
        matches!(read(&with_doping(&nested)), Err(StructureError::Json(e)) if e.contains("recursion limit"))
    );
}

#[test]
fn refuses_unknown_keys_and_versions() {
    for (pointer, layer) in [
        ("", None),
        ("/layers/1", Some("hk")),
        ("/layers/1/material", Some("hk")),
    ] {
        let e = refuse(|v| v.pointer_mut(pointer).unwrap()["extra"] = json!(1));
        let StructureError::UnknownField { layer: l, field } = e else {
            panic!("{e}");
        };
        assert_eq!(field, "extra");
        assert_eq!(l.and_then(|l| l.name).as_deref(), layer);
    }
    for version in [json!(2), json!(1.0), json!("1"), Value::Null] {
        // Reported as a version error even with keys of a later format.
        let e = refuse(|v| {
            v["format_version"] = version;
            v["later"] = json!(1);
        });
        assert!(matches!(e, StructureError::Version(_)), "{e}");
    }
    let text = base()
        .to_string()
        .replacen('{', "{\"format_version\": 1,", 1);
    assert!(matches!(read(&text), Err(StructureError::Json(_))));
}

#[test]
fn refuses_bad_values() {
    for name in ["", "a b", "outer_boundary"] {
        let e = refuse(|v| v["layers"][1]["name"] = json!(name));
        assert!(
            matches!(e, StructureError::Invalid { field: "name", .. }),
            "{e}"
        );
    }
    let e = refuse(|v| v["layers"][1]["name"] = json!("il"));
    assert!(matches!(e, StructureError::DuplicateName(_)), "{e}");
    let e = refuse(|v| remove(&mut v["layers"][1], "thickness"));
    assert!(
        matches!(&e, StructureError::MissingThickness(l) if l.name.as_deref() == Some("hk")),
        "{e}"
    );
    let e = refuse(|v| v["layers"][0]["eps_r"] = json!([3.9, -0.1]));
    assert!(matches!(e, StructureError::Lossy(_)), "{e}");
    for eps in [json!([0, 0]), json!([-1, 0]), json!(3.9), Value::Null] {
        let e = refuse(|v| v["layers"][0]["eps_r"] = eps);
        assert!(
            matches!(e, StructureError::Invalid { field: "eps_r", .. }),
            "{e}"
        );
    }
    for (key, value) in [
        ("length_unit_m", json!(0)),
        ("entry_face", json!("side")),
        ("lattice_constant", json!(-1)),
        ("lateral_extent", Value::Null),
        ("layers", json!([])),
        ("doping", json!(1)),
    ] {
        let e = refuse(|v| v[key] = value);
        assert!(matches!(e, StructureError::Invalid { .. }), "{key}: {e}");
    }
    let e = refuse(|v| remove(v, "entry_face"));
    assert!(matches!(e, StructureError::Missing { .. }), "{e}");
}

/// Choice 4: only the phase `unspecified` maps, and only to one value.
#[test]
fn refuses_materials_without_exactly_one_mapped_value() {
    let with = |key: &str, phase: &str| {
        refuse(|v| v["layers"][1]["material"] = json!({"key": key, "phase": phase}))
    };
    for (key, phase) in [
        ("HfO2", "cubic"),
        ("Si", "unspecified"),
        ("SiO2", "amorphous"),
    ] {
        let e = with(key, phase);
        assert!(matches!(e, StructureError::UnknownMaterial { .. }), "{e}");
    }
    // SiCOH's three values are numerically equal and still several.
    for (key, n) in [("SiO2", 2), ("Al2O3", 2), ("SiN", 4), ("SiCOH", 3)] {
        let e = with(key, "unspecified");
        assert!(
            matches!(e, StructureError::NotOneValue { count, .. } if count == n),
            "{e}"
        );
    }
    // An inline value wins over the material.
    let mut v = base();
    v["layers"][1]["eps_r"] = json!([20, 0]);
    let s = read(&v.to_string()).unwrap();
    assert_eq!(s.layers[0].field_layer.eps_r, 20.0);
}

/// Choice 1: no lattice without both keys, and nothing is taken instead.
#[test]
fn a_file_without_a_lattice_is_read_for_the_field_solve_only() {
    for key in ["lattice_constant", "lateral_extent"] {
        let mut v = base();
        remove(&mut v, key);
        let s = read(&v.to_string()).unwrap();
        assert_eq!(s.layers[0].cells(), None);
        assert_eq!(s.layers[0].field_layer.thickness, 3.0 * 1e-9);
        assert_eq!(s.stack_layers().unwrap_err(), StructureError::NoLattice);
    }
}

/// Choice 2.
#[test]
fn an_open_bottom_layer_is_refused() {
    let e = refuse(|v| remove(&mut v["layers"][0], "thickness"));
    assert!(
        matches!(&e, StructureError::OpenLayer(l) if l.name.as_deref() == Some("il")),
        "{e}"
    );
}

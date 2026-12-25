//! Python bindings for frenkel: `frenkel.run(input, threads=None)`,
//! `frenkel.sweep(spec=None, out_dir=..., threads=None, from_manifest=None)`
//! and `frenkel.validate(format="markdown", threads=None)`.
//!
//! `input` is the versioned input schema of `frenkel-cli`, as a `dict` or a
//! TOML `str`. The result is `{"summary": dict, "samples": {column: list}}`.
//! With saved growth paths it also has `grown` in the same column format.
//! Parsing and running are `frenkel-cli`'s (`run_text_threads`); the
//! conversion logic is in the pyo3-free [`core`] module.
//!
//! `sweep` takes the sweep file as a `dict` or TOML `str` (its `base` is read
//! relative to the current directory), or `from_manifest=` a path to replay,
//! and returns `(table, manifest)`: the table as `{column: list}`, the manifest
//! as a `dict`. Planning, resume, replay and the error texts are
//! `frenkel-cli`'s (`sweep`).
//!
//! `validate` runs the validation registry at the same CI-sized budget as
//! `frenkel-cli validate` (`validate_threads`, shared with `main.rs`) and
//! returns `{"text": str, "failed": int}`: the rendered report, byte-identical
//! to the one the command line writes for the same build, and how many checks
//! failed. `format` is `"markdown"` (the default) or `"json"`. A failing check
//! is **not** an exception — the command line writes the report before it
//! exits non-zero and this function has nowhere to write it, so the verdict
//! comes back in `failed`; a caller treats `failed > 0` as a failing run.
//!
//! # Unsafe code
//!
//! Unlike the `frenkel` library, which is `forbid(unsafe_code)`, this crate
//! can only `deny` it: the pyo3 macros expand to `unsafe` FFI glue. The crate
//! contains no hand-written `unsafe`.

#![deny(unsafe_code)]

pub mod core;

use std::path::PathBuf;

use pyo3::exceptions::{PyRuntimeError, PyTypeError};
use pyo3::prelude::*;
use pyo3::types::{PyBool, PyDict, PyFloat, PyInt, PyList, PyString, PyTuple};

use crate::core::Value;

fn from_py(obj: &Bound<'_, PyAny>) -> PyResult<Value> {
    if obj.is_none() {
        Ok(Value::Null)
    } else if obj.is_instance_of::<PyBool>() {
        Ok(Value::Bool(obj.extract()?))
    } else if obj.is_instance_of::<PyInt>() {
        Ok(Value::Int(obj.extract()?))
    } else if obj.is_instance_of::<PyFloat>() {
        Ok(Value::Float(obj.extract()?))
    } else if obj.is_instance_of::<PyString>() {
        Ok(Value::Str(obj.extract()?))
    } else if let Ok(d) = obj.cast::<PyDict>() {
        let mut out = Vec::with_capacity(d.len());
        for (k, v) in d.iter() {
            let k: String = k
                .extract()
                .map_err(|_| PyTypeError::new_err("input keys must be strings"))?;
            out.push((k, from_py(&v)?));
        }
        Ok(Value::Map(out))
    } else if obj.is_instance_of::<PyList>() || obj.is_instance_of::<PyTuple>() {
        obj.try_iter()?
            .map(|i| from_py(&i?))
            .collect::<PyResult<Vec<_>>>()
            .map(Value::List)
    } else {
        Err(PyTypeError::new_err(format!(
            "unsupported input value of type {}",
            obj.get_type().name()?
        )))
    }
}

fn to_py<'py>(py: Python<'py>, v: &Value) -> PyResult<Bound<'py, PyAny>> {
    Ok(match v {
        Value::Null => py.None().into_bound(py),
        Value::Bool(b) => PyBool::new(py, *b).to_owned().into_any(),
        Value::Int(i) => i.into_pyobject(py)?.into_any(),
        Value::Float(f) => PyFloat::new(py, *f).into_any(),
        Value::Str(s) => PyString::new(py, s).into_any(),
        Value::List(items) => {
            let l = PyList::empty(py);
            for i in items {
                l.append(to_py(py, i)?)?;
            }
            l.into_any()
        }
        Value::Map(entries) => {
            let d = PyDict::new(py);
            for (k, x) in entries {
                d.set_item(k, to_py(py, x)?)?;
            }
            d.into_any()
        }
    })
}

fn table_value(columns: Vec<(String, Vec<Value>)>) -> Value {
    Value::Map(
        columns
            .into_iter()
            .map(|(k, v)| (k, Value::List(v)))
            .collect(),
    )
}

/// Runs a frenkel input (dict or TOML string). See the crate docs.
#[pyfunction]
#[pyo3(signature = (input, threads=None))]
fn run<'py>(
    py: Python<'py>,
    input: &Bound<'py, PyAny>,
    threads: Option<usize>,
) -> PyResult<Bound<'py, PyDict>> {
    let text = if let Ok(s) = input.extract::<String>() {
        s
    } else {
        core::value_to_toml(&from_py(input)?).map_err(|e| PyRuntimeError::new_err(e.to_string()))?
    };
    let out = py
        .detach(|| core::run(&text, threads))
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    let d = PyDict::new(py);
    d.set_item("summary", to_py(py, &out.summary)?)?;
    d.set_item("samples", to_py(py, &table_value(out.samples))?)?;
    if let Some(grown) = out.grown {
        d.set_item("grown", to_py(py, &table_value(grown))?)?;
    }
    Ok(d)
}

/// Runs, resumes or replays a sweep; see the crate docs.
#[pyfunction]
#[pyo3(signature = (spec=None, out_dir=None, threads=None, from_manifest=None))]
fn sweep<'py>(
    py: Python<'py>,
    spec: Option<&Bound<'py, PyAny>>,
    out_dir: Option<PathBuf>,
    threads: Option<usize>,
    from_manifest: Option<PathBuf>,
) -> PyResult<Bound<'py, PyTuple>> {
    let err = |e: frenkel_cli::CliError| PyRuntimeError::new_err(e.to_string());
    let out_dir = out_dir.ok_or_else(|| {
        PyRuntimeError::new_err(
            frenkel_cli::CliError::Usage("sweep needs out_dir".to_owned()).to_string(),
        )
    })?;
    let text = match spec {
        None => None,
        Some(s) => Some(if let Ok(t) = s.extract::<String>() {
            t
        } else {
            core::value_to_toml(&from_py(s)?).map_err(err)?
        }),
    };
    let out = py
        .detach(|| core::sweep(text.as_deref(), from_manifest.as_deref(), &out_dir, threads))
        .map_err(err)?;
    let table = table_value(out.table);
    PyTuple::new(py, [to_py(py, &table)?, to_py(py, &out.manifest)?])
}

/// Runs the validation registry and returns the report; see the crate docs.
#[pyfunction]
#[pyo3(signature = (format="markdown", threads=None))]
fn validate<'py>(
    py: Python<'py>,
    format: &str,
    threads: Option<usize>,
) -> PyResult<Bound<'py, PyDict>> {
    let err = |e: frenkel_cli::CliError| PyRuntimeError::new_err(e.to_string());
    let format = core::format_from_str(format).map_err(err)?;
    let v = py.detach(|| core::validate(format, threads)).map_err(err)?;
    let d = PyDict::new(py);
    d.set_item("text", v.text)?;
    d.set_item("failed", v.failed)?;
    Ok(d)
}

#[pymodule(name = "frenkel")]
fn frenkel_module(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(run, m)?)?;
    m.add_function(wrap_pyfunction!(sweep, m)?)?;
    m.add_function(wrap_pyfunction!(validate, m)?)?;
    Ok(())
}

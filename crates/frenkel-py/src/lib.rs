//! Python bindings for frenkel: `frenkel.run(input, threads=None)`.
//!
//! `input` is the versioned input schema of `frenkel-cli`, as a `dict` or a
//! TOML `str`. The result is `{"summary": dict, "samples": {column: list}}`.
//! Parsing and running are `frenkel-cli`'s (`run_text_threads`); the
//! conversion logic is in the pyo3-free [`core`] module.
//!
//! # Unsafe code
//!
//! Unlike the `frenkel` library, which is `forbid(unsafe_code)`, this crate
//! can only `deny` it: the pyo3 macros expand to `unsafe` FFI glue. The crate
//! contains no hand-written `unsafe`.

#![deny(unsafe_code)]

pub mod core;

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

/// Runs a frenkel input (dict or TOML string); see the crate docs.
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
    let samples = Value::Map(
        out.samples
            .into_iter()
            .map(|(k, v)| (k, Value::List(v)))
            .collect(),
    );
    let d = PyDict::new(py);
    d.set_item("summary", to_py(py, &out.summary)?)?;
    d.set_item("samples", to_py(py, &samples)?)?;
    Ok(d)
}

#[pymodule(name = "frenkel")]
fn frenkel_module(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(run, m)?)?;
    Ok(())
}

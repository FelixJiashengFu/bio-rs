//! python-ihm's mmCIF loop-row writer (© 2007-2025 the python-ihm authors, MIT).
use br_ihm::{float_repr, is_plain_token, RowWriter};
use pyo3::prelude::*;
use pyo3::types::{PyBool, PyDict, PyFloat, PyInt, PyList, PyString};

/// The text of one loop row: what `_CifLoopWriter.write` would write for `values`
/// (a dict keyed by the loop's Python-safe keys; a missing key is a `None`), wrapped at
/// `line_len` columns (0 for no wrapping). `zero_as_g` and `close_bracket` select the
/// `_repr` of python-ihm before 2.11 and before 2.13 (see `br_ihm`). `known` is an object (the
/// `ihm.unknown` singleton) with the token `_repr` gives for it, so that it needs no call.
///
/// Strings, floats, ints, bools and `None` of exactly those types are formatted here; any other
/// type is passed to `fallback` (the writer's own `_repr`). `None` is returned, and nothing
/// should be assumed written, when the row has anything else (a `str` subclass, a string that
/// is not valid Unicode, an exception in `fallback`): the caller then runs upstream's code,
/// which behaves, and fails, as it always did.
#[pyfunction]
fn loop_row(
    keys: &Bound<'_, PyList>,
    values: &Bound<'_, PyDict>,
    line_len: usize,
    fallback: &Bound<'_, PyAny>,
    zero_as_g: bool,
    close_bracket: bool,
    known: Option<(Bound<'_, PyAny>, String)>,
) -> PyResult<Option<String>> {
    let mut row = RowWriter::new(line_len);
    for key in keys.iter() {
        if !key.is_exact_instance_of::<PyString>() {
            return Ok(None);
        }
        let Some(v) = values.get_item(&key)? else {
            row.token(".");
            continue;
        };
        if v.is_none() {
            row.token(".");
        } else if known.as_ref().is_some_and(|(obj, _)| v.is(obj)) {
            row.token(&known.as_ref().expect("checked above").1);
        } else if let Ok(s) = v.cast_exact::<PyString>() {
            let Ok(text) = s.to_str() else { return Ok(None) };
            if text.contains('\n') {
                row.multiline(text);
            } else if is_plain_token(text, close_bracket) {
                row.token(text);
            } else {
                let repr = v.repr()?;
                let Ok(text) = repr.to_str() else { return Ok(None) };
                row.token(text);
            }
        } else if let Ok(b) = v.cast_exact::<PyBool>() {
            row.token(if b.is_true() { "YES" } else { "NO" });
        } else if let Ok(f) = v.cast_exact::<PyFloat>() {
            row.token(&float_repr(f.value(), zero_as_g));
        } else if let Ok(i) = v.cast_exact::<PyInt>() {
            match i.extract::<i64>() {
                Ok(n) => row.token(&n.to_string()),
                Err(_) => {
                    let Some(text) = other(fallback, &v) else { return Ok(None) };
                    row.token(&text);
                }
            }
        } else if v.is_instance_of::<PyString>() {
            return Ok(None); // a str subclass may redefine `in`, `startswith`, ...
        } else {
            let Some(text) = other(fallback, &v) else { return Ok(None) };
            row.token(&text);
        }
    }
    Ok(Some(row.finish()))
}

/// `fallback(v)` as a Rust string, or `None` if it fails or is not a valid `str`.
fn other(fallback: &Bound<'_, PyAny>, v: &Bound<'_, PyAny>) -> Option<String> {
    let out = fallback.call1((v,)).ok()?;
    out.cast::<PyString>().ok()?.to_str().ok().map(str::to_owned)
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "ihm")?;
    m.add_function(wrap_pyfunction!(loop_row, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}

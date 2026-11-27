//! Pyvolve ``Evolver._evolve_branch`` site loop (``br-pyvolve``) on a NumPy bit generator.
use br_pyvolve::draw_state;
use numpy::PyReadonlyArray2;
use pyo3::exceptions::PyValueError;
use pyo3::intern;
use pyo3::prelude::*;
use pyo3::types::{PyBool, PyDict, PyFloat, PyInt, PyList, PyString, PyType};

use crate::nprng::source;

/// ``deepcopy`` returns these unchanged.
fn atomic(v: &Bound<'_, PyAny>) -> bool {
    v.is_none() || v.is_exact_instance_of::<PyInt>() || v.is_exact_instance_of::<PyFloat>()
        || v.is_exact_instance_of::<PyBool>() || v.is_exact_instance_of::<PyString>()
}

/// Evolve ``parents[start..stop]`` like Pyvolve's ``algorithm=0`` loop
/// (``new_site = deepcopy(parent); new_site.int_seq = self._generate_prob_from_unif(P[new_site.int_seq])``),
/// appending the new ``Site`` objects to ``out``. Stops at the first site it cannot do
/// exactly the same way (not a plain ``Site``, ``int_seq`` not an ``int`` row index, a
/// row that fails Pyvolve's ``sum == 1`` assertion, the end of ``parents``) and returns
/// ``(j, 0)`` with no random number drawn for site ``j``; returns ``(j, 1)`` if the draw for
/// site ``j`` ran past the end of its row (NumPy's ``IndexError`` in Pyvolve). Hold
/// ``bit_generator.lock`` while calling.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn evolve_sites<'py>(py: Python<'py>, capsule: Bound<'py, PyAny>, site_cls: Bound<'py, PyType>,
                     parents: Bound<'py, PyList>, start: usize, stop: usize, p: PyReadonlyArray2<'py, f64>,
                     row_ok: Vec<bool>, out: Bound<'py, PyList>) -> PyResult<(usize, u8)> {
    let pv = p.as_array();
    let (nrows, ncols) = pv.dim();
    if row_ok.len() != nrows || ncols == 0 {
        return Err(PyValueError::new_err("row_ok must have one entry per row of a non-empty matrix"));
    }
    let rows: Vec<Vec<f64>> = pv.rows().into_iter().map(|r| r.to_vec()).collect();
    let mut src = source(&capsule)?;
    let stop = stop.min(parents.len());
    let key = intern!(py, "int_seq");
    for j in start..stop {
        let site = parents.get_item(j)?;
        if !site.get_type().is(&site_cls) {
            return Ok((j, 0));
        }
        let d = site.getattr(intern!(py, "__dict__"))?;
        let Ok(d) = d.cast_exact::<PyDict>() else { return Ok((j, 0)) };
        let mut plain = true;
        for (k, v) in d.iter() {
            let ok_key = k.cast_exact::<PyString>().is_ok_and(|s| s.to_str().is_ok_and(|s| !s.starts_with("__")));
            if !ok_key || !atomic(&v) {
                plain = false;
                break;
            }
        }
        if !plain {
            return Ok((j, 0));
        }
        let Some(s) = d.get_item(key)? else { return Ok((j, 0)) };
        if !s.is_exact_instance_of::<PyInt>() {
            return Ok((j, 0));
        }
        let Ok(s) = s.extract::<i64>() else { return Ok((j, 0)) };
        let row = if s < 0 { s + nrows as i64 } else { s };
        if row < 0 || row >= nrows as i64 || !row_ok[row as usize] {
            return Ok((j, 0));
        }
        // deepcopy: object.__new__(Site), then the instance dict in the same order
        let new = unsafe {
            let ptr = pyo3::ffi::PyType_GenericNew(site_cls.as_type_ptr(), std::ptr::null_mut(), std::ptr::null_mut());
            Bound::from_owned_ptr_or_err(py, ptr)?
        };
        for (k, v) in d.iter() {
            new.setattr(k.cast_into::<PyString>()?, v)?;
        }
        match draw_state(&mut src, &rows[row as usize]) {
            Ok(i) => new.setattr(key, i)?,
            Err(_) => return Ok((j, 1)),
        }
        out.append(new)?;
    }
    Ok((stop, 0))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "pyvolve")?;
    m.add_function(wrap_pyfunction!(evolve_sites, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}

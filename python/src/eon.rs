//! EoN Gillespie SIR/SIS (``br-eon``) on a NumPy bit generator.
use br_eon::{gillespie, Graph, Model, Params, Stop};
use numpy::{IntoPyArray, PyArray1};
use pyo3::exceptions::{PyValueError, PyZeroDivisionError};

use crate::nprng::source;
use pyo3::prelude::*;

type Traj<'py> = (Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<i64>>);

/// Run EoN's unweighted ``Gillespie_SIR`` (``sis=False``) or ``Gillespie_SIS`` loop.
/// Returns ``(times without tmin, S, I, R)``; ``("missing", u, v)`` if EoN would raise
/// ``KeyError((u, v))``. Raises ``ZeroDivisionError`` where EoN does. Hold
/// ``bit_generator.lock`` while calling.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn gillespie_run<'py>(py: Python<'py>, capsule: Bound<'py, PyAny>, sis: bool, indptr: Vec<usize>, adj: Vec<u32>,
                      infected: Vec<u32>, recovered: Vec<u32>, tau: f64, gamma: f64, tmin: f64, tmax: f64,
                      s0: i64, i0: i64, r0: i64) -> PyResult<Bound<'py, PyAny>> {
    let mut src = source(&capsule)?;
    let n = indptr.len().saturating_sub(1);
    if infected.iter().chain(&recovered).any(|&u| u as usize >= n) {
        return Err(PyValueError::new_err("node index out of range"));
    }
    let g = Graph::new(indptr, adj).map_err(PyValueError::new_err)?;
    let model = if sis { Model::Sis } else { Model::Sir };
    let p = Params { tau, gamma, tmin, tmax, s0, i0, r0 };
    let res = py.detach(move || gillespie(model, &g, &infected, &recovered, p, &mut src));
    match res {
        Ok(t) => {
            let out: Traj<'py> = (t.times.into_pyarray(py), t.s.into_pyarray(py), t.i.into_pyarray(py),
                                  t.r.into_pyarray(py));
            Ok(out.into_pyobject(py)?.into_any())
        }
        Err(Stop::ZeroRate) => Err(PyZeroDivisionError::new_err("float division by zero")),
        Err(Stop::MissingLink(u, v)) => Ok(("missing", u, v).into_pyobject(py)?.into_any()),
    }
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "eon")?;
    m.add_function(wrap_pyfunction!(gillespie_run, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}

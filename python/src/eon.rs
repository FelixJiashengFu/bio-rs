//! EoN Gillespie SIR/SIS (``br-eon``) on a NumPy bit generator.
use std::ffi::c_void;

use br_eon::npy::{self, BitSource};
use br_eon::{gillespie, Graph, Model, Params, Stop};
use numpy::{IntoPyArray, PyArray1};
use pyo3::exceptions::{PyValueError, PyZeroDivisionError};
use pyo3::prelude::*;

/// NumPy's ``bitgen_t`` (numpy/random/bitgen.h).
#[repr(C)]
struct BitGen {
    state: *mut c_void,
    next_uint64: unsafe extern "C" fn(*mut c_void) -> u64,
    next_uint32: unsafe extern "C" fn(*mut c_void) -> u32,
    next_double: unsafe extern "C" fn(*mut c_void) -> f64,
    next_raw: unsafe extern "C" fn(*mut c_void) -> u64,
}

struct Src(*mut BitGen);

// The caller holds ``bit_generator.lock`` for the whole call, as NumPy's own methods do.
unsafe impl Send for Src {}

impl BitSource for Src {
    #[inline]
    fn next_u64(&mut self) -> u64 {
        unsafe { ((*self.0).next_uint64)((*self.0).state) }
    }
    #[inline]
    fn next_u32(&mut self) -> u32 {
        unsafe { ((*self.0).next_uint32)((*self.0).state) }
    }
    #[inline]
    fn next_f64(&mut self) -> f64 {
        unsafe { ((*self.0).next_double)((*self.0).state) }
    }
}

fn source(capsule: &Bound<'_, PyAny>) -> PyResult<Src> {
    let ptr = unsafe { pyo3::ffi::PyCapsule_GetPointer(capsule.as_ptr(), c"BitGenerator".as_ptr()) };
    if ptr.is_null() {
        return Err(PyErr::fetch(capsule.py()));
    }
    Ok(Src(ptr as *mut BitGen))
}

/// Draw like ``Generator`` methods, for checking against NumPy: each ``(op, arg)`` is
/// ``(0, _, _)`` → ``random()``, ``(1, _, n)`` → ``integers(0, n)``, ``(2, scale, _)`` →
/// ``exponential(scale)``. Hold ``bit_generator.lock`` while calling.
#[pyfunction]
fn draws(py: Python<'_>, capsule: Bound<'_, PyAny>, ops: Vec<(u8, f64, u64)>) -> PyResult<Vec<f64>> {
    let mut src = source(&capsule)?;
    if ops.iter().any(|&(op, _, n)| op > 2 || (op == 1 && !(1..=i64::MAX as u64).contains(&n))) {
        return Err(PyValueError::new_err("bad op"));
    }
    Ok(py.detach(move || {
        ops.iter()
            .map(|&(op, a, n)| match op {
                0 => npy::random(&mut src),
                1 => npy::integers(&mut src, n) as f64,
                _ => npy::exponential(&mut src, a),
            })
            .collect()
    }))
}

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
    m.add_function(wrap_pyfunction!(draws, &m)?)?;
    m.add_function(wrap_pyfunction!(gillespie_run, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}

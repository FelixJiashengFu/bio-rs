//! A NumPy bit generator (``bit_generator.capsule``) as a ``br_nprandom::BitSource``.
use std::ffi::c_void;

use br_nprandom::{self as npy, BitSource};
use pyo3::exceptions::PyValueError;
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

pub(crate) struct Src(*mut BitGen);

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

pub(crate) fn source(capsule: &Bound<'_, PyAny>) -> PyResult<Src> {
    let ptr = unsafe { pyo3::ffi::PyCapsule_GetPointer(capsule.as_ptr(), c"BitGenerator".as_ptr()) };
    if ptr.is_null() {
        return Err(PyErr::fetch(capsule.py()));
    }
    Ok(Src(ptr as *mut BitGen))
}

/// Draw like ``Generator`` methods, for checking against NumPy: each ``(op, arg)`` is
/// ``(0, _, _)`` → ``random()``, ``(1, _, n)`` → ``integers(0, n)``, ``(2, scale, _)`` →
/// ``exponential(scale)``, ``(3, high, _)`` → ``uniform(0, high)``. Hold
/// ``bit_generator.lock`` while calling.
#[pyfunction]
fn draws(py: Python<'_>, capsule: Bound<'_, PyAny>, ops: Vec<(u8, f64, u64)>) -> PyResult<Vec<f64>> {
    let mut src = source(&capsule)?;
    if ops.iter().any(|&(op, _, n)| op > 3 || (op == 1 && !(1..=i64::MAX as u64).contains(&n))) {
        return Err(PyValueError::new_err("bad op"));
    }
    Ok(py.detach(move || {
        ops.iter()
            .map(|&(op, a, n)| match op {
                0 => npy::random(&mut src),
                1 => npy::integers(&mut src, n) as f64,
                2 => npy::exponential(&mut src, a),
                _ => npy::uniform(&mut src, 0.0, a),
            })
            .collect()
    }))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "nprandom")?;
    m.add_function(wrap_pyfunction!(draws, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}

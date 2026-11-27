use numpy::{PyReadonlyArray1, PyReadonlyArray2, PyUntypedArrayMethods};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

/// ``[sum(T[c[i], c[i+k]] for i in range(n-k)) / (n-k) for k in lags]`` with CPython ``sum()``.
#[pyfunction]
fn lag_means(py: Python<'_>, codes: PyReadonlyArray1<u8>, table: PyReadonlyArray2<f64>, lags: Vec<i64>,
             compensated: bool) -> PyResult<Vec<f64>> {
    let c = codes.as_slice()?;
    let m = table.shape()[0];
    if table.shape()[1] != m || m > 256 {
        return Err(PyValueError::new_err("table must be square with at most 256 rows"));
    }
    if c.iter().any(|&x| x as usize >= m) {
        return Err(PyValueError::new_err("code out of range"));
    }
    let n = c.len() as i64;
    if lags.iter().any(|&k| k < 1 || k >= n) {
        return Err(PyValueError::new_err("lag out of range"));
    }
    let t = table.as_slice()?;
    let lags: Vec<usize> = lags.into_iter().map(|k| k as usize).collect();
    Ok(py.detach(|| br_core::lag_means(c, t, m, &lags, compensated)))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "seqstat")?;
    m.add_function(wrap_pyfunction!(lag_means, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}

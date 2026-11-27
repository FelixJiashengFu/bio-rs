use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1, PyReadonlyArray2, PyUntypedArrayMethods};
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

/// ``[numpy.sum(numpy.take(lut, codes)) / divisor for lut in luts]`` (``luts`` is ``k × m``).
#[pyfunction]
fn table_means<'py>(py: Python<'py>, codes: PyReadonlyArray1<'py, u8>, luts: PyReadonlyArray2<'py, f64>,
                    divisor: f64) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let c = codes.as_slice()?;
    let m = luts.shape()[1];
    if c.iter().any(|&x| x as usize >= m) {
        return Err(PyValueError::new_err("code out of range"));
    }
    let t = luts.as_slice()?;
    let out = py.detach(|| br_core::table_means(c, t, m.max(1), divisor));
    Ok(out.into_pyarray(py))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "seqstat")?;
    m.add_function(wrap_pyfunction!(lag_means, &m)?)?;
    m.add_function(wrap_pyfunction!(table_means, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}

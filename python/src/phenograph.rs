use numpy::{PyArray2, PyArrayMethods, PyReadonlyArray2, PyUntypedArrayMethods};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

/// Jaccard coefficients of every kNN edge, as an `n × k` float64 array laid out like `idx`
/// (an `n × k` uint32 array whose values are all `< n`).
#[pyfunction]
fn jaccard<'py>(py: Python<'py>, idx: PyReadonlyArray2<'py, u32>) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let (n, k) = (idx.shape()[0], idx.shape()[1]);
    let a = idx.as_slice()?;
    if k == 0 || a.iter().any(|&v| v as usize >= n) {
        return Err(PyValueError::new_err("need k > 0 and every index < n"));
    }
    let mut out = vec![0.0; n * k];
    let parallel = crate::par::parallel_ok();
    py.detach(|| br_phenograph::jaccard(a, k, &mut out, parallel));
    let arr = PyArray2::<f64>::zeros(py, [n, k], false);
    arr.readwrite().as_slice_mut()?.copy_from_slice(&out);
    Ok(arr)
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "phenograph")?;
    m.add_function(wrap_pyfunction!(jaccard, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}

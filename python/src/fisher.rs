use numpy::{PyArray1, PyReadonlyArray1, PyReadonlyArray2, PyUntypedArrayMethods};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

type Plans<'py> = (Bound<'py, PyArray1<u8>>, Bound<'py, PyArray1<i64>>);

/// Branch plan of SciPy's two-sided Fisher test for each row `a, b, c, d` of an `m × 4` int64
/// array, given `pexact = hypergeom.pmf(a, a+b+c+d, a+b, a+c)`. Returns `(codes, guesses)`: code 0
/// undecided, 1 p = 1.0, 2 cdf(a), 3 cdf(a) + sf(guess), 4 sf(a-1), 5 sf(a-1) + cdf(guess).
#[pyfunction]
fn plan<'py>(
    py: Python<'py>,
    tables: PyReadonlyArray2<'py, i64>,
    pexact: PyReadonlyArray1<'py, f64>,
) -> PyResult<Plans<'py>> {
    let m = pexact.len();
    if tables.shape() != [m, 4] {
        return Err(PyValueError::new_err("tables must be m x 4 and pexact of length m"));
    }
    let (t, p) = (tables.as_slice()?.to_vec(), pexact.as_slice()?.to_vec());
    let (mut codes, mut guesses) = (vec![0u8; m], vec![0i64; m]);
    let parallel = crate::par::parallel_ok();
    py.detach(|| br_fisher::plan_many(&t, &p, &mut codes, &mut guesses, parallel));
    Ok((PyArray1::from_vec(py, codes), PyArray1::from_vec(py, guesses)))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "fisher")?;
    m.add_function(wrap_pyfunction!(plan, &m)?)?;
    m.add("MAX_TOTAL", br_fisher::MAX_TOTAL)?;
    parent.add_submodule(&m)?;
    Ok(())
}

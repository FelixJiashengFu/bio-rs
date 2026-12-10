//! Generic tree kernels (`br-trees`) exposed to Python.
use numpy::{IntoPyArray, PyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyFloat, PyList};

pub(crate) fn check(children: &[Vec<u32>], edge: &[Option<f64>]) -> PyResult<()> {
    if children.len() != edge.len() {
        return Err(PyValueError::new_err("children and edge must have the same length"));
    }
    br_trees::check_postorder(children).map(|_| ()).map_err(PyValueError::new_err)
}

/// Symmetric dict-of-dicts of leaf distances, filled in `lca_pairs` order:
/// for each pair ``(u, v, d)``: ``M.setdefault(key[u], {})[key[v]] = d`` and then
/// ``M.setdefault(key[v], {})[key[u]] = d`` (the same ``d`` object in both places;
/// ``d`` is the int ``0`` if neither path had an edge length).
///
/// With ``distinct_keys=True`` (the caller guarantees that the leaves' keys are pairwise
/// distinct) each inner dict is built in one pass, which gives the same dicts with the
/// same insertion order but is much more cache friendly.
#[pyfunction]
#[pyo3(signature = (children, edge, keys, distinct_keys=false))]
fn pair_dict<'py>(py: Python<'py>, children: Vec<Vec<u32>>, edge: Vec<Option<f64>>, keys: Bound<'py, PyList>,
                  distinct_keys: bool) -> PyResult<Bound<'py, PyDict>> {
    check(&children, &edge)?;
    if keys.len() != children.len() {
        return Err(PyValueError::new_err("keys must have one entry per node"));
    }
    let keys: Vec<Bound<'py, PyAny>> = keys.iter().collect();
    let m = PyDict::new(py);
    let zero = 0i64.into_pyobject(py)?.into_any();
    let value = |d: f64, z: bool| if z { zero.clone() } else { PyFloat::new(py, d).into_any() };
    if distinct_keys {
        let mut rows: Vec<Vec<(u32, Bound<'py, PyAny>)>> = vec![Vec::new(); children.len()];
        let mut first: Vec<u32> = Vec::new();
        br_trees::lca_pairs(&children, &edge, |u, v, d, z| {
            let val = value(d, z);
            for (a, b) in [(u, v), (v, u)] {
                let row = &mut rows[a as usize];
                if row.is_empty() {
                    first.push(a);
                }
                row.push((b, val.clone()));
            }
        });
        for a in first {
            let row = std::mem::take(&mut rows[a as usize]);
            let d = PyDict::new(py);
            m.set_item(&keys[a as usize], &d)?;
            for (b, val) in row {
                d.set_item(&keys[b as usize], val)?;
            }
        }
        return Ok(m);
    }
    let mut inner: Vec<Option<Bound<'py, PyDict>>> = vec![None; children.len()];
    let mut err: Option<PyErr> = None;
    let get = |k: usize, inner: &mut Vec<Option<Bound<'py, PyDict>>>| -> PyResult<Bound<'py, PyDict>> {
        if let Some(d) = &inner[k] {
            return Ok(d.clone());
        }
        let d = match m.get_item(&keys[k])? {
            Some(d) => d.cast_into::<PyDict>()?,
            None => {
                let d = PyDict::new(py);
                m.set_item(&keys[k], &d)?;
                d
            }
        };
        inner[k] = Some(d.clone());
        Ok(d)
    };
    br_trees::lca_pairs(&children, &edge, |u, v, d, z| {
        if err.is_some() {
            return;
        }
        let r = (|| -> PyResult<()> {
            let (u, v) = (u as usize, v as usize);
            let val = value(d, z);
            get(u, &mut inner)?.set_item(&keys[v], &val)?;
            get(v, &mut inner)?.set_item(&keys[u], &val)?;
            Ok(())
        })();
        if let Err(e) = r {
            err = Some(e);
        }
    });
    match err {
        Some(e) => Err(e),
        None => Ok(m),
    }
}

/// Dense matrix of leaf distances with the same sums as `pair_dict`.
/// Returns ``(leaf node indices in postorder, matrix)``.
#[pyfunction]
fn pair_matrix<'py>(py: Python<'py>, children: Vec<Vec<u32>>, edge: Vec<Option<f64>>)
                    -> PyResult<(Vec<u32>, Bound<'py, PyArray2<f64>>)> {
    check(&children, &edge)?;
    let leaves = br_trees::leaves(&children);
    let mat = py.detach(|| {
        let mut pos = vec![u32::MAX; children.len()];
        for (i, &l) in leaves.iter().enumerate() {
            pos[l as usize] = i as u32;
        }
        let n = leaves.len();
        let mut mat = numpy::ndarray::Array2::<f64>::zeros((n, n));
        br_trees::lca_pairs(&children, &edge, |u, v, d, _| {
            let (a, b) = (pos[u as usize] as usize, pos[v as usize] as usize);
            mat[[a, b]] = d;
            mat[[b, a]] = d;
        });
        mat
    });
    Ok((leaves, mat.into_pyarray(py)))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "trees")?;
    m.add_function(wrap_pyfunction!(pair_dict, &m)?)?;
    m.add_function(wrap_pyfunction!(pair_matrix, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}

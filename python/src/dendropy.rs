use br_dendropy::{null_model, tree_length, walk, Dist, Event, Regime, Tree};
use numpy::{PyReadonlyArray1, PyReadonlyArray2, PyUntypedArrayMethods};
use numpy::{IntoPyArray, PyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyFrozenSet, PyList, PySet, PyTuple};

/// Fills the dictionaries of a ``PhylogeneticDistanceMatrix`` exactly as
/// ``compile_from_tree`` does (same insertion order, same values, same mirroring).
///
/// Returns ``(mapped_taxa, pairs, distances, steps, mrca, root_desc_paths, tree_length)``.
#[pyfunction]
#[allow(clippy::type_complexity)]
fn compile_pdm<'py>(py: Python<'py>, nodes: Vec<Bound<'py, PyAny>>, children: Vec<Vec<u32>>,
                    edge: Vec<Option<f64>>, taxa: Vec<Bound<'py, PyAny>>)
                    -> PyResult<Bound<'py, PyTuple>> {
    crate::trees::check(&children, &edge)?;
    let n = nodes.len();
    if n != children.len() || n != taxa.len() {
        return Err(PyValueError::new_err("nodes and taxa must have one entry per tree node"));
    }
    let mapped = PySet::empty(py)?;
    let pairs = PySet::empty(py)?;
    let dist = PyDict::new(py);
    let steps = PyDict::new(py);
    let mrca = PyDict::new(py);
    let mut idist: Vec<Option<Bound<'py, PyDict>>> = vec![None; n];
    let mut isteps: Vec<Option<Bound<'py, PyDict>>> = vec![None; n];
    let mut imrca: Vec<Option<Bound<'py, PyDict>>> = vec![None; n];
    let zero_f = 0.0f64.into_pyobject(py)?.into_any();
    let zero_i = 0i64.into_pyobject(py)?.into_any();
    let mut err: Option<PyErr> = None;
    let tree = Tree { children: &children, edge: &edge };
    let root = walk(&tree, |ev| {
        if err.is_some() {
            return;
        }
        let r: PyResult<()> = (|| {
            match ev {
                Event::NewTaxon { leaf } => {
                    let l = leaf as usize;
                    let t = &taxa[l];
                    mapped.add(t)?;
                    let d = PyDict::new(py);
                    d.set_item(t, &zero_f)?;
                    dist.set_item(t, &d)?;
                    let s = PyDict::new(py);
                    s.set_item(t, &zero_i)?;
                    steps.set_item(t, &s)?;
                    let m = PyDict::new(py);
                    m.set_item(t, &nodes[l])?;
                    mrca.set_item(t, &m)?;
                    idist[l] = Some(d);
                    isteps[l] = Some(s);
                    imrca[l] = Some(m);
                }
                Event::Pair { a, b, mrca: anc, dist: dv, steps: sv } => {
                    let (t1, t2) = (&taxa[a as usize], &taxa[b as usize]);
                    mapped.add(t2)?;
                    imrca[a as usize].as_ref().unwrap().set_item(t2, &nodes[anc as usize])?;
                    pairs.add(PyFrozenSet::new(py, [t1, t2])?)?;
                    idist[a as usize].as_ref().unwrap().set_item(t2, dv)?;
                    isteps[a as usize].as_ref().unwrap().set_item(t2, sv)?;
                }
            }
            Ok(())
        })();
        if let Err(e) = r {
            err = Some(e);
        }
    });
    if let Some(e) = err {
        return Err(e);
    }
    // _mirror_lookups
    for ddata in [&dist, &steps, &mrca] {
        let keys: Vec<Bound<'py, PyAny>> = ddata.keys().iter().collect();
        for t1 in keys {
            let inner = ddata.get_item(&t1)?.unwrap();
            let inner = inner.cast::<PyDict>()?;
            let items: Bound<'py, PyList> = inner.items();
            for it in items.iter() {
                let (t2, v): (Bound<'py, PyAny>, Bound<'py, PyAny>) = it.extract()?;
                let target = match ddata.get_item(&t2)? {
                    Some(x) => x,
                    None => {
                        let d = PyDict::new(py).into_any();
                        ddata.set_item(&t2, &d)?;
                        d
                    }
                };
                target.cast::<PyDict>()?.set_item(&t1, v)?;
            }
        }
    }
    let rd = PyDict::new(py);
    for (leaf, p, s) in root {
        rd.set_item(&nodes[leaf as usize], (p, s, py.None()))?;
    }
    PyTuple::new(py, [mapped.into_any(), pairs.into_any(), dist.into_any(), steps.into_any(),
                      mrca.into_any(), rd.into_any(),
                      tree_length(&edge).into_pyobject(py)?.into_any()])
}

/// Patristic distances between all leaves as a dense matrix (bit-identical to
/// ``PhylogeneticDistanceMatrix``), leaves in post-order (left-to-right) order.
/// Returns ``(leaf node indices, matrix)``.
#[pyfunction]
fn patristic_matrix<'py>(py: Python<'py>, children: Vec<Vec<u32>>, edge: Vec<Option<f64>>)
                         -> PyResult<(Vec<u32>, Bound<'py, PyArray2<f64>>)> {
    crate::trees::check(&children, &edge)?;
    let (order, mat) = py.detach(|| {
        let n = children.len();
        let tree = Tree { children: &children, edge: &edge };
        let order: Vec<u32> = (0..n as u32).filter(|&i| children[i as usize].is_empty()).collect();
        let mut slot = vec![0usize; n];
        for (k, &l) in order.iter().enumerate() {
            slot[l as usize] = k;
        }
        let m = order.len();
        let mut mat = numpy::ndarray::Array2::<f64>::zeros((m, m));
        walk(&tree, |ev| {
            if let Event::Pair { a, b, dist, .. } = ev {
                let (i, j) = (slot[a as usize], slot[b as usize]);
                mat[[i, j]] = dist;
                mat[[j, i]] = dist;
            }
        });
        (order, mat)
    });
    Ok((order, mat.into_pyarray(py)))
}

/// Null-model statistic values for ``_calculate_standardized_effect_size``.
/// ``regimes``: list of ``("mpd", a, b)`` or ``("mntd", focal, offsets, others)`` index arrays.
#[pyfunction]
#[pyo3(signature = (dist_f, dist_i, perms, regimes, norm, compensated))]
fn ses_null(py: Python<'_>, dist_f: Option<PyReadonlyArray2<f64>>, dist_i: Option<PyReadonlyArray2<i64>>,
            perms: PyReadonlyArray2<i64>, regimes: Vec<(String, Vec<PyReadonlyArray1<i64>>)>,
            norm: f64, compensated: bool) -> PyResult<Vec<Vec<f64>>> {
    let bad = || pyo3::exceptions::PyValueError::new_err("index out of range");
    let pv = perms.as_array();
    let (reps, n) = (pv.shape()[0], pv.shape()[1]);
    let mut pl: Vec<Vec<u32>> = Vec::with_capacity(reps);
    for r in 0..reps {
        let mut row = Vec::with_capacity(n);
        let mut hit = vec![false; n];
        for i in 0..n {
            let j = pv[[r, i]];
            if j < 0 || j as usize >= n || hit[j as usize] { return Err(bad()); }
            hit[j as usize] = true;
            row.push(j as u32);
        }
        pl.push(row);
    }
    let idx = |a: &PyReadonlyArray1<i64>| -> PyResult<Vec<u32>> {
        a.as_slice()?.iter().map(|&v| if v < 0 || v as usize >= n { Err(bad()) } else { Ok(v as u32) }).collect()
    };
    let mut rs = Vec::new();
    for (kind, arrs) in &regimes {
        match kind.as_str() {
            "mpd" if arrs.len() == 2 => {
                let (a, b) = (idx(&arrs[0])?, idx(&arrs[1])?);
                if a.len() != b.len() || a.is_empty() { return Err(bad()); }
                rs.push(Regime::Mpd(a.into_iter().zip(b).collect()));
            }
            "mntd" if arrs.len() == 3 => {
                let (f, off, o) = (idx(&arrs[0])?, arrs[1].as_slice()?.to_vec(), idx(&arrs[2])?);
                if off.len() != f.len() + 1 || f.is_empty() { return Err(bad()); }
                let mut q = Vec::new();
                for (k, &t) in f.iter().enumerate() {
                    let (lo, hi) = (off[k] as usize, off[k + 1] as usize);
                    if lo >= hi || hi > o.len() { return Err(bad()); }
                    q.push((t, o[lo..hi].to_vec()));
                }
                rs.push(Regime::Mntd(q));
            }
            _ => return Err(pyo3::exceptions::PyValueError::new_err("bad regime")),
        }
    }
    let df; let di;
    let d = match (&dist_f, &dist_i) {
        (Some(m), None) => { if m.shape() != [n, n] { return Err(bad()); } df = m.as_slice()?.to_vec(); Dist::Float(&df) }
        (None, Some(m)) => { if m.shape() != [n, n] { return Err(bad()); } di = m.as_slice()?.to_vec(); Dist::Int(&di) }
        _ => return Err(pyo3::exceptions::PyValueError::new_err("give exactly one distance matrix")),
    };
    Ok(py.detach(|| null_model(&d, n, &pl, &rs, norm, compensated)))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "dendropy")?;
    m.add_function(wrap_pyfunction!(compile_pdm, &m)?)?;
    m.add_function(wrap_pyfunction!(patristic_matrix, &m)?)?;
    m.add_function(wrap_pyfunction!(ses_null, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}

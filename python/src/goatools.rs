//! GOATOOLS' `get_terms` inner loop (`goatools/ratio.py`, © 2010–2018 H Tang et al., BSD-2-Clause).
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PySet};

/// Upstream's loop
///
/// ```python
/// for gene in genes:
///     for goid in assoc[gene]:
///         if goid in obo_dag:
///             term2itemids[obo_dag[goid].id].add(gene)
/// ```
///
/// with `obo_dag[goid].id` and its set looked up once per distinct GO ID instead of once per
/// annotation. Genes are added in the same order, so every set is built the same way.
#[pyfunction]
fn term_items(
    genes: &Bound<'_, PyList>,
    assoc: &Bound<'_, PyDict>,
    obo_dag: &Bound<'_, PyDict>,
    term2itemids: &Bound<'_, PyDict>,
) -> PyResult<()> {
    let py = genes.py();
    let seen = PyDict::new(py); // goid -> its term's set, or None if not in the DAG
    let none = py.None();
    for gene in genes.iter() {
        let gos = match assoc.get_item(&gene)? {
            Some(v) => v,
            None => return Err(pyo3::exceptions::PyKeyError::new_err((gene.unbind(),))),
        };
        for goid in gos.try_iter()? {
            let goid = goid?;
            if let Some(s) = seen.get_item(&goid)? {
                if !s.is_none() {
                    s.cast::<PySet>()?.add(&gene)?;
                }
                continue;
            }
            match obo_dag.get_item(&goid)? {
                None => seen.set_item(&goid, &none)?,
                Some(term) => {
                    let id = term.getattr("id")?;
                    let s = match term2itemids.get_item(&id)? {
                        Some(s) => s.cast_into::<PySet>()?,
                        None => {
                            let s = PySet::empty(py)?;
                            term2itemids.set_item(&id, &s)?;
                            s
                        }
                    };
                    s.add(&gene)?;
                    seen.set_item(&goid, &s)?;
                }
            }
        }
    }
    Ok(())
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "goatools")?;
    m.add_function(wrap_pyfunction!(term_items, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}

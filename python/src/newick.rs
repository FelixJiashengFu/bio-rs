//! `br-newick` bindings: build python-newick `Node` objects from the Rust parse.
use pyo3::intern;
use pyo3::prelude::*;
use pyo3::types::{PyList, PyString, PyType};

/// Parse ``s`` like ``newick.loads(s, strip_comments)`` and build the nodes the way
/// ``Node.__init__`` would (same attributes, set in the same order). Returns ``None`` if
/// python-newick would raise, or the nesting is deeper than ``max_depth``.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn loads<'py>(py: Python<'py>, s: &str, strip_comments: bool, max_depth: i64, node_cls: Bound<'py, PyType>,
              length_parser: Bound<'py, PyAny>, length_formatter: Bound<'py, PyAny>)
              -> PyResult<Option<Bound<'py, PyList>>> {
    let parsed = py.detach(|| br_newick::loads(s, strip_comments, max_depth));
    let Ok((nodes, roots)) = parsed else { return Ok(None) };
    let new = py.import("builtins")?.getattr("object")?.getattr("__new__")?;
    let none = py.None().into_bound(py);
    let fals = false.into_pyobject(py)?.to_owned().into_any();
    let mut objs: Vec<Bound<'py, PyAny>> = Vec::with_capacity(nodes.len());
    for nd in &nodes {
        let o = new.call1((&node_cls,))?;
        o.setattr(intern!(py, "_auto_quote"), &fals)?;
        match &nd.name {
            Some(n) => o.setattr(intern!(py, "_name"), PyString::new(py, n))?,
            None => o.setattr(intern!(py, "_name"), &none)?,
        }
        let comments = PyList::new(py, nd.comments.iter().map(|c| PyString::new(py, c)))?;
        o.setattr(intern!(py, "comments"), comments)?;
        let kids = PyList::empty(py);
        o.setattr(intern!(py, "_descendants"), &kids)?;
        for &c in &nd.children {
            objs[c].setattr(intern!(py, "ancestor"), &o)?;
            kids.append(&objs[c])?;
        }
        o.setattr(intern!(py, "ancestor"), &none)?;
        o.setattr(intern!(py, "_length_parser"), &length_parser)?;
        o.setattr(intern!(py, "_length_formatter"), &length_formatter)?;
        o.setattr(intern!(py, "_colon_before_comment"), nd.colon_before_comment)?;
        match &nd.length {
            Some(l) => o.setattr(intern!(py, "_length"), PyString::new(py, l))?,
            None => o.setattr(intern!(py, "_length"), &none)?,
        }
        objs.push(o);
    }
    Ok(Some(PyList::new(py, roots.iter().map(|&r| &objs[r]))?))
}

/// Tokenize like ``newick.NewickString(s)``: ``[(text, type value, level), ...]`` or
/// ``None`` where python-newick raises.
#[pyfunction]
fn tokenize(py: Python<'_>, s: &str) -> Option<Vec<(String, u8, i64)>> {
    let (tok, _) = py.detach(|| br_newick::tokenize(s)).ok()?;
    Some(tok.into_iter().map(|t| (t.text, t.kind as u8 + 1, t.level)).collect())
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "newick")?;
    m.add_function(wrap_pyfunction!(loads, &m)?)?;
    m.add_function(wrap_pyfunction!(tokenize, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}

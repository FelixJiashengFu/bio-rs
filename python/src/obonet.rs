use br_obonet::{parse_tag_line, sections, Kind};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyString, PyTuple};

/// ``obonet.read.get_sections`` over a list of lines; ``singular`` holds the four
/// ``*_tag_singularity`` dicts (header, term, typedef, instance). The header is ``None``
/// when the file has none (the caller logs the warning, as obonet does).
#[pyfunction]
fn get_sections<'py>(py: Python<'py>, lines: Vec<String>, singular: [Bound<'py, PyDict>; 4],
                     include_clauses: bool) -> PyResult<Bound<'py, PyTuple>> {
    let typedefs = PyList::empty(py);
    let terms = PyList::empty(py);
    let instances = PyList::empty(py);
    let mut header: Option<Bound<'py, PyDict>> = None;
    let k_tag = PyString::intern(py, "tag");
    let k_value = PyString::intern(py, "value");
    let k_tm = PyString::intern(py, "trailing_modifier");
    let k_comment = PyString::intern(py, "comment");
    for (kind, range) in sections(&lines) {
        let sing = match kind {
            Kind::Header => &singular[0],
            Kind::Term => &singular[1],
            Kind::Typedef => &singular[2],
            Kind::Instance => &singular[3],
        };
        let stanza = PyDict::new(py);
        let clauses = PyDict::new(py);
        for line in &lines[range] {
            if line.starts_with('!') {
                continue;
            }
            let Some(t) = parse_tag_line(line) else {
                return Err(PyValueError::new_err(format!("Tag-value pair parsing failed for:\n{line}")));
            };
            let tag = PyString::new(py, t.tag);
            let value = PyString::new(py, t.value);
            if include_clauses {
                let c = PyDict::new(py);
                c.set_item(&k_tag, &tag)?;
                c.set_item(&k_value, &value)?;
                c.set_item(&k_tm, t.trailing_modifier.as_deref())?;
                c.set_item(&k_comment, t.comment.as_deref())?;
                match clauses.get_item(&tag)? {
                    Some(l) => l.cast::<PyList>()?.append(c)?,
                    None => clauses.set_item(&tag, PyList::new(py, [c])?)?,
                }
            }
            let single = match sing.get_item(&tag)? {
                Some(v) => v.is_truthy()?,
                None => false,
            };
            if single {
                stanza.set_item(&tag, &value)?;
            } else {
                match stanza.get_item(&tag)? {
                    Some(l) => l.cast::<PyList>()?.append(&value)?,
                    None => stanza.set_item(&tag, PyList::new(py, [&value])?)?,
                }
            }
        }
        if include_clauses {
            stanza.set_item("_clauses", clauses)?;
        }
        match kind {
            Kind::Typedef => typedefs.append(stanza)?,
            Kind::Term => terms.append(stanza)?,
            Kind::Instance => instances.append(stanza)?,
            Kind::Header => header = Some(stanza),
        }
    }
    PyTuple::new(py, [typedefs.into_any(), terms.into_any(), instances.into_any(),
                      header.map(|h| h.into_any()).unwrap_or_else(|| py.None().into_bound(py))])
}

/// ``obonet.read.parse_tag_line`` fields, or ``None`` where obonet raises ``ValueError``.
#[pyfunction]
fn parse_tag_line_fields(line: &str) -> Option<(String, String, Option<String>, Option<String>)> {
    parse_tag_line(line).map(|t| (t.tag.to_string(), t.value.to_string(), t.trailing_modifier, t.comment))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "obonet")?;
    m.add_function(wrap_pyfunction!(get_sections, &m)?)?;
    m.add_function(wrap_pyfunction!(parse_tag_line_fields, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}

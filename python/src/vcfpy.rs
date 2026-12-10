//! vcfpy per-sample call parsing (`RecordParser._handle_calls` fast path).
use br_vcfpy::{gt_alleles, simple_float, simple_int, Allele};
use pyo3::exceptions::PyValueError;
use pyo3::intern;
use pyo3::prelude::*;
use pyo3::types::{PyBool, PyDict, PyFloat, PyList, PyString, PyType};

const INTEGER: u8 = 0;
const FLOAT: u8 = 1;
const FLAG: u8 = 2;

struct Ctx<'py> {
    py: Python<'py>,
    convert: Bound<'py, PyAny>,
}

impl<'py> Ctx<'py> {
    /// `convert_field_value(type_, v)`
    fn conv(&self, code: u8, type_name: &Bound<'py, PyAny>, v: &str) -> PyResult<Bound<'py, PyAny>> {
        let py = self.py;
        if v == "." {
            return Ok(py.None().into_bound(py));
        }
        let fast: Option<Bound<'py, PyAny>> = match code {
            INTEGER => simple_int(v).map(|x| x.into_pyobject(py).unwrap().into_any()),
            FLOAT => simple_float(v).map(|x| PyFloat::new(py, x).into_any()),
            _ if !v.contains('%') => Some(PyString::new(py, v).into_any()),
            _ => None,
        };
        match fast {
            Some(r) => Ok(r),
            None => self.convert.call1((type_name, PyString::new(py, v))),
        }
    }
}

/// Parse the sample columns ``arr[9:]`` of one record into ``Call`` objects
/// (``None`` if a column is not an exact ``str``).
///
/// ``specs[j] = (type code, number == 1)`` for ``keys[j]``; ``type_names[j]`` is the
/// header type string passed to ``convert`` (``vcfpy.parser.convert_field_value``) for
/// values Rust does not convert itself. With ``fast_call`` the ``Call`` objects are
/// created with the attributes ``Call.__init__`` sets; calls whose GT Rust cannot read are
/// created by calling ``call_cls(sample, data)``.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn parse_calls<'py>(py: Python<'py>, arr: Bound<'py, PyList>, names: Bound<'py, PyList>, keys: Bound<'py, PyList>,
                    specs: Vec<(u8, bool)>, type_names: Bound<'py, PyList>, convert: Bound<'py, PyAny>,
                    call_cls: Bound<'py, PyType>, fast_call: bool) -> PyResult<Option<Bound<'py, PyList>>> {
    let nk = keys.len();
    if specs.len() != nk || type_names.len() != nk {
        return Err(PyValueError::new_err("keys, specs and type_names must have the same length"));
    }
    if arr.len() < 9 || arr.len() - 9 < names.len() {
        return Err(PyValueError::new_err("not enough sample columns"));
    }
    let mut raws: Vec<Bound<'py, PyString>> = Vec::with_capacity(names.len());
    for i in 0..names.len() {
        match arr.get_item(9 + i)?.cast_into_exact::<PyString>() {
            Ok(s) => raws.push(s),
            Err(_) => return Ok(None),
        }
    }
    let Ok(raws) = raws.iter().map(PyStringMethods::to_str).collect::<PyResult<Vec<_>>>() else {
        return Ok(None); // Python's str permits lone surrogates.
    };
    let keys: Vec<Bound<'py, PyAny>> = keys.iter().collect();
    let tnames: Vec<Bound<'py, PyAny>> = type_names.iter().collect();
    let ctx = Ctx { py, convert };
    let new = py.import("builtins")?.getattr("object")?.getattr("__new__")?;
    let none = py.None().into_bound(py);
    let tru = PyBool::new(py, true).to_owned().into_any();
    let gt_key = intern!(py, "GT");
    let out = PyList::empty(py);
    for (i, sample) in names.iter().enumerate() {
        let raw = raws[i];
        let data = PyDict::new(py);
        for (j, v) in raw.split(':').take(nk).enumerate() {
            let (code, one) = specs[j];
            let val = if code == FLAG {
                tru.clone()
            } else if one {
                ctx.conv(code, &tnames[j], v)?
            } else if v == "." {
                PyList::empty(py).into_any()
            } else {
                let l = PyList::empty(py);
                for x in v.split(',') {
                    l.append(ctx.conv(code, &tnames[j], x)?)?;
                }
                l.into_any()
            };
            data.set_item(&keys[j], val)?;
        }
        let call = if fast_call {
            let gt = data.get_item(gt_key)?;
            let parsed = match &gt {
                None => Some(None),
                Some(g) if g.is_none() => Some(None),
                Some(g) => match g.cast::<PyString>() {
                    Ok(s) if s.is_exact_instance_of::<PyString>() => s.to_str().ok().and_then(gt_alleles).map(Some),
                    _ => None,
                },
            };
            match parsed {
                None => call_cls.call1((&sample, &data))?,
                Some(alleles) => {
                    let o = new.call1((&call_cls,))?;
                    o.setattr(intern!(py, "sample"), &sample)?;
                    o.setattr(intern!(py, "data"), &data)?;
                    o.setattr(intern!(py, "site"), &none)?;
                    match alleles {
                        None => {
                            o.setattr(intern!(py, "gt_alleles"), &none)?;
                            o.setattr(intern!(py, "called"), &none)?;
                            o.setattr(intern!(py, "ploidy"), &none)?;
                        }
                        Some(al) => {
                            let called = al.iter().all(|a| *a != Allele::NoCall);
                            let l = PyList::empty(py);
                            for a in &al {
                                match a {
                                    Allele::NoCall => l.append(&none)?,
                                    Allele::Index(k) => l.append(*k)?,
                                }
                            }
                            o.setattr(intern!(py, "gt_alleles"), l)?;
                            o.setattr(intern!(py, "called"), called)?;
                            o.setattr(intern!(py, "ploidy"), al.len())?;
                        }
                    }
                    o
                }
            }
        } else {
            call_cls.call1((&sample, &data))?
        };
        out.append(call)?;
    }
    Ok(Some(out))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "vcfpy")?;
    m.add_function(wrap_pyfunction!(parse_calls, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}

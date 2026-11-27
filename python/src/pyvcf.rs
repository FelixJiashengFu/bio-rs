//! PyVCF3 ``Reader._parse_samples`` fast path (PyVCF3 1.0, © Population Genetics
//! Technologies Ltd and John Dougherty, BSD-3-Clause AND MIT).
use br_vcfpy::{simple_float, simple_int};
use pyo3::intern;
use pyo3::prelude::*;
use pyo3::types::{PyFloat, PyList, PyString, PyTuple, PyType};

const INTEGER: u8 = 0;
const FLOAT: u8 = 2;

enum Num<'py> {
    Int(Bound<'py, PyAny>),
    Float(Bound<'py, PyAny>),
}

/// ``int(v)`` if it works, else ``None`` (Python decides for non-plain strings).
fn try_int<'py>(py: Python<'py>, int: &Bound<'py, PyAny>, v: &str) -> PyResult<Option<Bound<'py, PyAny>>> {
    if let Some(x) = simple_int(v) {
        return Ok(Some(x.into_pyobject(py)?.into_any()));
    }
    if simple_float(v).is_some() && v.bytes().any(|c| matches!(c, b'.' | b'e' | b'E')) {
        return Ok(None); // "1.5", "1e5": int() raises ValueError (long digit runs go to int())
    }
    match int.call1((v,)) {
        Ok(o) => Ok(Some(o)),
        Err(e) if e.is_instance_of::<pyo3::exceptions::PyValueError>(py) => Ok(None),
        Err(e) => Err(e),
    }
}

/// ``float(v)``, or ``Err(None)`` if Python's ``float`` raises (the caller then lets
/// PyVCF raise its own error).
fn try_float<'py>(py: Python<'py>, float: &Bound<'py, PyAny>, v: &str) -> PyResult<Option<Bound<'py, PyAny>>> {
    if let Some(x) = simple_float(v) {
        return Ok(Some(PyFloat::new(py, x).into_any()));
    }
    match float.call1((v,)) {
        Ok(o) => Ok(Some(o)),
        Err(e) if e.is_instance_of::<pyo3::exceptions::PyValueError>(py) => Ok(None),
        Err(e) => Err(e),
    }
}

fn bad(v: &str) -> bool {
    v == "." || v.is_empty() || v == "NA"
}

/// Parse the sample columns like PyVCF3's pure-Python ``_parse_samples``. ``fields`` are
/// the CallData field names, ``codes[i]`` / ``one[i]`` the entry type code and whether
/// ``entry_num == 1``. Returns ``None`` where PyVCF would raise (or for an ``FT`` field),
/// so the caller can run PyVCF itself.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn parse_samples<'py>(py: Python<'py>, names: Bound<'py, PyList>, samples: Bound<'py, PyList>,
                      calldata: Bound<'py, PyType>, fields: Vec<String>, codes: Vec<u8>, one: Vec<bool>,
                      site: Bound<'py, PyAny>, call_cls: Bound<'py, PyType>,
                      tuple_new: Option<Bound<'py, PyAny>>)
                      -> PyResult<Option<Bound<'py, PyList>>> {
    let nf = fields.len();
    if codes.len() != nf || one.len() != nf || fields.iter().any(|f| f == "FT") {
        return Ok(None);
    }
    let gt_pos = fields.iter().position(|f| f == "GT");
    let builtins = py.import("builtins")?;
    let int = builtins.getattr("int")?;
    let float = builtins.getattr("float")?;
    let none = py.None().into_bound(py);
    let n = names.len().min(samples.len());
    let out = PyList::empty(py);
    for k in 0..n {
        let sample = samples.get_item(k)?;
        let Ok(s) = sample.cast_exact::<PyString>() else { return Ok(None) };
        let s = s.to_str()?;
        let mut dat: Vec<Bound<'py, PyAny>> = vec![none.clone(); nf];
        for (i, vals) in s.split(':').enumerate() {
            if i >= nf {
                return Ok(None); // PyVCF: IndexError
            }
            if Some(i) == gt_pos {
                dat[i] = PyString::new(py, vals).into_any();
                continue;
            }
            if vals.is_empty() || vals == "." {
                continue;
            }
            let code = codes[i];
            if one[i] {
                dat[i] = match code {
                    INTEGER => match try_int(py, &int, vals)? {
                        Some(o) => o,
                        None => match try_float(py, &float, vals)? {
                            Some(o) => o,
                            None => return Ok(None),
                        },
                    },
                    FLOAT => match try_float(py, &float, vals)? {
                        Some(o) => o,
                        None => return Ok(None),
                    },
                    _ => PyString::new(py, vals).into_any(),
                };
                continue;
            }
            let parts: Vec<&str> = vals.split(',').collect();
            match code {
                INTEGER | FLOAT => {
                    let mut as_int: Option<Vec<Num>> = None;
                    if code == INTEGER {
                        let mut v = Vec::with_capacity(parts.len());
                        for p in &parts {
                            if bad(p) {
                                v.push(Num::Int(none.clone()));
                            } else if let Some(o) = try_int(py, &int, p)? {
                                v.push(Num::Int(o));
                            } else {
                                v.clear();
                                break;
                            }
                        }
                        if v.len() == parts.len() {
                            as_int = Some(v);
                        }
                    }
                    let vals = match as_int {
                        Some(v) => v,
                        None => {
                            let mut v = Vec::with_capacity(parts.len());
                            for p in &parts {
                                if bad(p) {
                                    v.push(Num::Float(none.clone()));
                                } else if let Some(o) = try_float(py, &float, p)? {
                                    v.push(Num::Float(o));
                                } else {
                                    return Ok(None);
                                }
                            }
                            v
                        }
                    };
                    let l = PyList::new(py, vals.into_iter().map(|x| match x {
                        Num::Int(o) | Num::Float(o) => o,
                    }))?;
                    dat[i] = l.into_any();
                }
                _ => {
                    dat[i] = PyList::new(py, parts.iter().map(|p| PyString::new(py, p)))?.into_any();
                }
            }
        }
        let args = PyTuple::new(py, &dat)?;
        // ``tuple.__new__(CallData, args)`` is what the namedtuple's generated ``__new__`` does
        let data = match &tuple_new {
            Some(t) => t.call1((&calldata, args))?,
            None => calldata.call1(args)?,
        };
        // object.__new__(_Call) (``_Call.__new__ is object.__new__``, checked by the caller),
        // then _Call.__init__
        let call = unsafe {
            let p = pyo3::ffi::PyType_GenericNew(call_cls.as_type_ptr(), std::ptr::null_mut(), std::ptr::null_mut());
            Bound::from_owned_ptr_or_err(py, p)?
        };
        call.setattr(intern!(py, "site"), &site)?;
        call.setattr(intern!(py, "sample"), names.get_item(k)?)?;
        call.setattr(intern!(py, "data"), &data)?;
        let gt = gt_pos.map(|i| &dat[i]).filter(|g| !g.is_none());
        match gt {
            Some(g) => {
                let gs = g.cast::<PyString>()?.to_str()?;
                let mut called = false;
                let parts: Vec<Bound<'py, PyAny>> = gs
                    .split(['|', '/'])
                    .map(|a| {
                        if a == "." {
                            none.clone()
                        } else {
                            called = true;
                            PyString::new(py, a).into_any()
                        }
                    })
                    .collect();
                let alleles = PyList::new(py, parts)?;
                let ploidy = alleles.len();
                call.setattr(intern!(py, "gt_alleles"), alleles)?;
                call.setattr(intern!(py, "ploidity"), ploidy)?;
                call.setattr(intern!(py, "called"), called)?;
                call.setattr(intern!(py, "gt_nums"), if called { g.clone() } else { none.clone() })?;
            }
            None => {
                call.setattr(intern!(py, "gt_alleles"), &none)?;
                call.setattr(intern!(py, "ploidity"), &none)?;
                call.setattr(intern!(py, "called"), &none)?;
                call.setattr(intern!(py, "gt_nums"), &none)?;
            }
        }
        out.append(call)?;
    }
    Ok(Some(out))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "pyvcf")?;
    m.add_function(wrap_pyfunction!(parse_samples, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}

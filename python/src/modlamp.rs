use std::collections::HashMap;

use numpy::{PyArray2, PyArrayMethods};
use pyo3::prelude::*;
use rayon::prelude::*;
use pyo3::types::{PyDict, PyFloat, PyInt, PyList, PyString, PyTuple};

use br_core::Num;

/// Int scale values are kept below this so that products and their sums stay in CPython's
/// C-long fast path of `sum()`.
const INT_LIMIT: i64 = 1 << 20;
/// Longest sequence handled (with `INT_LIMIT` this keeps every partial sum below 2**62).
const MAX_LEN: usize = 1 << 22;

/// The first `dim` values of a scale row, or `None` if upstream would not take the plain path.
fn row(v: &Bound<'_, PyAny>, dim: usize, out: &mut Vec<Num>) -> Option<()> {
    let items: Vec<Bound<'_, PyAny>> = if v.is_exact_instance_of::<PyList>() {
        let l = v.cast::<PyList>().ok()?;
        if l.len() < dim {
            return None;
        }
        (0..dim).map(|i| l.get_item(i)).collect::<PyResult<_>>().ok()?
    } else if v.is_exact_instance_of::<PyTuple>() {
        let t = v.cast::<PyTuple>().ok()?;
        if t.len() < dim {
            return None;
        }
        (0..dim).map(|i| t.get_item(i)).collect::<PyResult<_>>().ok()?
    } else {
        return None;
    };
    for x in items {
        if x.is_exact_instance_of::<PyFloat>() {
            out.push(Num::Float(x.cast::<PyFloat>().ok()?.value()));
        } else if x.is_exact_instance_of::<PyInt>() {
            let i: i64 = x.extract().ok()?;
            if i.abs() >= INT_LIMIT {
                return None;
            }
            out.push(Num::Int(i));
        } else {
            return None;
        }
    }
    Some(())
}

fn row_len(v: &Bound<'_, PyAny>) -> Option<usize> {
    if v.is_exact_instance_of::<PyList>() {
        Some(v.cast::<PyList>().ok()?.len())
    } else if v.is_exact_instance_of::<PyTuple>() {
        Some(v.cast::<PyTuple>().ok()?.len())
    } else {
        None
    }
}

/// `np.array([_one_autocorr(s, window, scale) for s in seqs])` (or `_one_crosscorr` when
/// `cross`), or `None` when some input is outside the plain path (then upstream runs).
#[pyfunction]
fn correlate<'py>(py: Python<'py>, scale: &Bound<'py, PyDict>, seqs: &Bound<'py, PyList>, window: i64, cross: bool,
                  compensated: bool) -> PyResult<Option<Bound<'py, PyArray2<f64>>>> {
    let w = window.max(0) as usize;
    let Some(a) = scale.get_item("A").ok().flatten() else { return Ok(None) };
    let Some(dim) = row_len(&a) else { return Ok(None) };
    let width = if cross { br_modlamp::crosscorr_len(dim, w) } else { dim * w };

    let mut rows: HashMap<char, u32> = HashMap::new();
    let mut values: Vec<Num> = Vec::new();
    let mut coded: Vec<Vec<u32>> = Vec::with_capacity(seqs.len());
    for s in seqs.iter() {
        if !s.is_exact_instance_of::<PyString>() {
            return Ok(None);
        }
        let Ok(text) = s.cast::<PyString>()?.to_str() else { return Ok(None) };
        let mut code = Vec::with_capacity(text.len());
        for ch in text.chars() {
            let r = match rows.get(&ch) {
                Some(&r) => r,
                None => {
                    let mut buf = [0u8; 4];
                    let Some(v) = scale.get_item(&*ch.encode_utf8(&mut buf)).ok().flatten() else { return Ok(None) };
                    if row(&v, dim, &mut values).is_none() {
                        return Ok(None);
                    }
                    let r = rows.len() as u32;
                    rows.insert(ch, r);
                    r
                }
            };
            code.push(r);
        }
        if code.len() < w || code.len() >= MAX_LEN {
            return Ok(None);
        }
        coded.push(code);
    }

    let n = coded.len();
    let table = br_modlamp::Table::new(&values, dim);
    let mut flat = vec![0.0; n * width];
    if width > 0 {
        // Sequences are independent; each output value is computed by one thread in
        // upstream's order, so the result does not depend on the thread count.
        let one = |(out, code): (&mut [f64], &Vec<u32>)| {
            if cross {
                br_modlamp::crosscorr(code, &table, w, compensated, out);
            } else {
                br_modlamp::autocorr(code, &table, w, compensated, out);
            }
        };
        if crate::par::parallel_ok() {
            py.detach(|| flat.par_chunks_mut(width).zip(coded.par_iter()).for_each(one));
        } else {
            flat.chunks_mut(width).zip(coded.iter()).for_each(one);
        }
    }
    let arr = PyArray2::<f64>::zeros(py, [n, width], false);
    arr.readwrite().as_slice_mut()?.copy_from_slice(&flat);
    Ok(Some(arr))
}

/// Largest int accepted in an arc scale (exactly representable as a double).
const ARC_INT_LIMIT: i64 = 1 << 53;

/// A scale row for `_one_arc`, as doubles (NumPy compares them with 0, 1 and 2).
fn arc_row(v: &Bound<'_, PyAny>, out: &mut Vec<f64>) -> Option<usize> {
    let items: Vec<Bound<'_, PyAny>> = if v.is_exact_instance_of::<PyList>() {
        v.cast::<PyList>().ok()?.iter().collect()
    } else if v.is_exact_instance_of::<PyTuple>() {
        v.cast::<PyTuple>().ok()?.iter().collect()
    } else {
        return None;
    };
    for x in &items {
        if x.is_exact_instance_of::<PyFloat>() {
            out.push(x.cast::<PyFloat>().ok()?.value());
        } else if x.is_exact_instance_of::<PyInt>() {
            let i: i64 = x.extract().ok()?;
            if i.abs() >= ARC_INT_LIMIT {
                return None;
            }
            out.push(i as f64);
        } else {
            return None;
        }
    }
    Some(items.len())
}

/// `np.array([_one_arc(s, modality, scale) for s in seqs])` with `modality` "max" (`int64`)
/// or "mean" (`float64`), or `None` when upstream would not take the plain path.
#[pyfunction]
fn arc<'py>(py: Python<'py>, scale: &Bound<'py, PyDict>, seqs: &Bound<'py, PyList>, mean: bool)
            -> PyResult<Option<Bound<'py, PyAny>>> {
    let mut rows: HashMap<char, Vec<f64>> = HashMap::new();
    let mut dim: Option<usize> = None;
    let mut translated: Vec<Vec<f64>> = Vec::with_capacity(seqs.len());
    for s in seqs.iter() {
        if !s.is_exact_instance_of::<PyString>() {
            return Ok(None);
        }
        let Ok(text) = s.cast::<PyString>()?.to_str() else { return Ok(None) };
        let mut t = Vec::new();
        for ch in text.chars() {
            let r = match rows.get(&ch) {
                Some(r) => r,
                None => {
                    let mut buf = [0u8; 4];
                    let Some(v) = scale.get_item(&*ch.encode_utf8(&mut buf)).ok().flatten() else { return Ok(None) };
                    let mut r = Vec::new();
                    let Some(n) = arc_row(&v, &mut r) else { return Ok(None) };
                    if *dim.get_or_insert(n) != n {
                        return Ok(None);
                    }
                    rows.entry(ch).or_insert(r)
                }
            };
            t.extend_from_slice(r);
        }
        translated.push(t);
    }
    let Some(d) = dim else { return Ok(None) };
    let one = |t: &Vec<f64>| {
        let mut out = Vec::new();
        br_modlamp::arcs(t, d, &mut out).map(|w| (out, w))
    };
    let per_seq: Option<Vec<(Vec<i64>, usize)>> = if crate::par::parallel_ok() {
        py.detach(|| translated.par_iter().map(one).collect())
    } else {
        translated.iter().map(one).collect()
    };
    let Some(per_seq) = per_seq else { return Ok(None) };
    let arcs: Vec<i64> = per_seq.iter().flat_map(|(a, _)| a.iter().copied()).collect();
    let windows: Vec<usize> = per_seq.iter().map(|&(_, w)| w).collect();
    let Some(dim) = dim else { return Ok(None) };
    let n = windows.len();
    let mut start = 0;
    if mean {
        let arr = PyArray2::<f64>::zeros(py, [n, dim], false);
        {
            let mut rw = arr.readwrite();
            let out = rw.as_slice_mut()?;
            for (i, &w) in windows.iter().enumerate() {
                for m in 0..dim {
                    let total: f64 = (0..w).map(|j| arcs[start + j * dim + m] as f64).sum();
                    out[i * dim + m] = total / w as f64;
                }
                start += w * dim;
            }
        }
        Ok(Some(arr.into_any()))
    } else {
        let arr = PyArray2::<i64>::zeros(py, [n, dim], false);
        {
            let mut rw = arr.readwrite();
            let out = rw.as_slice_mut()?;
            for (i, &w) in windows.iter().enumerate() {
                for m in 0..dim {
                    out[i * dim + m] = (0..w).map(|j| arcs[start + j * dim + m]).max().unwrap();
                }
                start += w * dim;
            }
        }
        Ok(Some(arr.into_any()))
    }
}

/// `GlobalDescriptor.isoelectric_point` for every sequence, as an `(n, 1)` float64 array,
/// or `None` when some sequence is not a plain `str` (then upstream runs).
#[pyfunction]
fn isoelectric_point<'py>(py: Python<'py>, seqs: &Bound<'py, PyList>, amide: bool, half: f64)
                          -> PyResult<Option<Bound<'py, PyArray2<f64>>>> {
    let mut counts: Vec<br_modlamp::ChargeCounts> = Vec::with_capacity(seqs.len());
    for s in seqs.iter() {
        if !s.is_exact_instance_of::<PyString>() {
            return Ok(None);
        }
        let Ok(text) = s.cast::<PyString>()?.to_str() else { return Ok(None) };
        let mut n = [0usize; 7];
        for b in text.bytes() {
            match b {
                b'K' => n[0] += 1,
                b'R' => n[1] += 1,
                b'H' => n[2] += 1,
                b'D' => n[3] += 1,
                b'E' => n[4] += 1,
                b'C' => n[5] += 1,
                b'Y' => n[6] += 1,
                _ => {}
            }
        }
        // `float(seq.count(a)) / 1.0`
        counts.push(n.map(|x| x as f64));
    }
    let one = |n: &br_modlamp::ChargeCounts| br_modlamp::isoelectric_point(n, amide, half);
    let res: Option<Vec<f64>> = if crate::par::parallel_ok() {
        py.detach(|| counts.par_iter().map(one).collect())
    } else {
        counts.iter().map(one).collect()
    };
    let Some(res) = res else { return Ok(None) };
    let arr = PyArray2::<f64>::zeros(py, [res.len(), 1], false);
    arr.readwrite().as_slice_mut()?.copy_from_slice(&res);
    Ok(Some(arr))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "modlamp")?;
    m.add_function(wrap_pyfunction!(correlate, &m)?)?;
    m.add_function(wrap_pyfunction!(arc, &m)?)?;
    m.add_function(wrap_pyfunction!(isoelectric_point, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}

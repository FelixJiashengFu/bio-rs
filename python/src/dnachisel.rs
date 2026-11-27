//! DNA Chisel 3.2 hot loops (© 2017 Edinburgh Genome Foundry, University of Edinburgh, MIT).
use br_dnachisel::{codon_usage_stats, group_segments, group_spread, hairpins as scan, kmer, CodonTables};
use numpy::PyArray1;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyFloat, PyInt, PySet, PyString};
use std::collections::HashMap;

const EXACT_INT: i64 = 1 << 53;
/// Bound on positions and sizes, so that no index arithmetic can overflow.
const BIG: i64 = 1 << 52;

/// An exact float, or an exact int that converts to a float exactly.
fn number(v: &Bound<'_, PyAny>) -> Option<f64> {
    if let Ok(f) = v.cast_exact::<PyFloat>() {
        return Some(f.value());
    }
    let i = v.cast_exact::<PyInt>().ok()?.extract::<i64>().ok()?;
    (i.abs() <= EXACT_INT).then_some(i as f64)
}

/// The tables of a `MatchTargetCodonUsage`, or `None` when they hold anything the plain path
/// does not cover (then upstream runs).
fn tables(translations: &Bound<'_, PyAny>, table: &Bound<'_, PyAny>) -> PyResult<Option<CodonTables>> {
    let (Ok(translations), Ok(table)) = (translations.cast_exact::<PyDict>(), table.cast_exact::<PyDict>()) else {
        return Ok(None);
    };
    let mut aa_index: HashMap<String, usize> = HashMap::new();
    let mut inner = Vec::new();
    for (aa, codons) in table.iter() {
        let (Ok(aa), Ok(codons)) = (aa.cast_exact::<PyString>(), codons.cast_into_exact::<PyDict>()) else {
            return Ok(None);
        };
        aa_index.insert(aa.to_str()?.to_owned(), inner.len());
        inner.push(codons);
    }
    let mut codons = Vec::new();
    let mut aa_of = Vec::new();
    let mut codon_index: HashMap<String, usize> = HashMap::new();
    for (codon, aa) in translations.iter() {
        let (Ok(codon), Ok(aa)) = (codon.cast_exact::<PyString>(), aa.cast_exact::<PyString>()) else {
            return Ok(None);
        };
        let codon = codon.to_str()?;
        let Some(&a) = aa_index.get(aa.to_str()?) else { return Ok(None) };
        if codon == "total" {
            return Ok(None);
        }
        codon_index.insert(codon.to_owned(), codons.len());
        codons.push(codon.as_bytes().to_vec());
        aa_of.push(a);
    }
    let mut rows = Vec::with_capacity(inner.len());
    for (a, codons_of_aa) in inner.iter().enumerate() {
        let mut row = Vec::with_capacity(codons_of_aa.len());
        for (codon, freq) in codons_of_aa.iter() {
            let Ok(codon) = codon.cast_exact::<PyString>() else { return Ok(None) };
            let Some(freq) = number(&freq) else { return Ok(None) };
            // a codon this amino acid does not own: upstream raises KeyError if the amino acid
            // occurs in the sequence, so the scorer gives up there
            let t = match codon_index.get(codon.to_str()?) {
                Some(&t) if aa_of[t] == a => t,
                _ => usize::MAX,
            };
            row.push((t, freq));
        }
        rows.push(row);
    }
    Ok(Some(CodonTables { codons, aa_of, table: rows }))
}

type Stats<'py> = (Bound<'py, PyAny>, usize, Option<(Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<i64>>)>);

/// `MatchTargetCodonUsage.codon_usage_matching_stats` followed by `codons_indices_to_locations`:
/// `(score, number of locations, (starts, ends) if want_locations)`, or `None` to let upstream
/// run. `score` is the int `0` when upstream never subtracts from it.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn match_codon_usage<'py>(
    py: Python<'py>,
    seq: &Bound<'py, PyString>,
    translations: &Bound<'py, PyAny>,
    table: &Bound<'py, PyAny>,
    reverse: bool,
    start: i64,
    end: i64,
    spread: i64,
    want_locations: bool,
) -> PyResult<Option<Stats<'py>>> {
    let s = seq.to_str()?;
    if !s.is_ascii() || s.len() % 3 != 0 || start.abs() >= BIG || end.abs() >= BIG {
        return Ok(None);
    }
    let Some(t) = tables(translations, table)? else { return Ok(None) };
    let Some(r) = codon_usage_stats(s.as_bytes(), &t) else { return Ok(None) };
    finish(py, r, reverse, start, end, spread, want_locations).map(Some)
}

fn finish<'py>(
    py: Python<'py>,
    (score, any, idx): (f64, bool, Vec<i64>),
    reverse: bool,
    start: i64,
    end: i64,
    spread: i64,
    want_locations: bool,
) -> PyResult<Stats<'py>> {
    let mut vals: Vec<i64> = if reverse {
        idx.iter().map(|&i| end - 3 * i).collect()
    } else {
        idx.iter().map(|&i| start + 3 * i).collect()
    };
    vals.sort_unstable();
    let groups = group_spread(&vals, spread);
    let score = if any { PyFloat::new(py, score).into_any() } else { PyInt::new(py, 0).into_any() };
    let locs = want_locations.then(|| {
        let mut lo = Vec::with_capacity(groups.len());
        let mut hi = Vec::with_capacity(groups.len());
        for (g, &s) in groups.iter().enumerate() {
            let e = groups.get(g + 1).copied().unwrap_or(vals.len());
            if reverse {
                lo.push(vals[s] - 3);
                hi.push(vals[e - 1]);
            } else {
                lo.push(vals[s]);
                hi.push(vals[e - 1] + 3);
            }
        }
        (PyArray1::from_vec(py, lo), PyArray1::from_vec(py, hi))
    });
    Ok((score, groups.len(), locs))
}

/// `AvoidHairpins.evaluate`'s scan and grouping: `(number of hairpins, [(start, end), ...])`
/// for `group_nearby_segments(hits, max_start_spread=spread)`, or `None` for non-ASCII input.
#[pyfunction]
fn hairpins(seq: &str, rev: &str, stem: i64, window: i64, spread: i64) -> Option<(usize, Vec<(i64, i64)>)> {
    if !seq.is_ascii() || !rev.is_ascii() || stem.abs() >= BIG || window.abs() >= BIG {
        return None;
    }
    let hits = scan(seq.as_bytes(), rev.as_bytes(), stem, window);
    Some((hits.len(), group_segments(&hits, spread)))
}

/// The k-mer strings of one sequence, kept between calls.
///
/// `kmer(i)` reads only `sequence[i:i+k]` (the reverse complement of that same window), so when
/// the sequence changes in `[lo, hi)` only the k-mers starting in `(lo - k, hi)` change. Keeping
/// the other `str` objects means `set.add` reuses their cached hashes instead of hashing every
/// k-mer again, which is most of the cost of building these sets.
struct KmerCache {
    seq: Option<Py<PyString>>,
    bytes: Vec<u8>,
    rev: Vec<u8>,
    k: i64,
    rc: bool,
    items: Vec<Option<Py<PyString>>>,
}

static KMERS: std::sync::Mutex<Option<KmerCache>> = std::sync::Mutex::new(None);

impl KmerCache {
    /// Reuse the cached k-mers that the change from the cached sequence to `seq` leaves alone.
    fn refresh(&mut self, seq: &Bound<'_, PyString>, bytes: &[u8], rev: Option<&[u8]>, k: i64, rc: bool) {
        let same = self.seq.as_ref().is_some_and(|s| s.is(seq));
        if same && self.k == k && self.rc == rc {
            return;
        }
        let keep = !same && self.k == k && self.rc == rc && self.bytes.len() == bytes.len();
        if keep {
            if let Some(lo) = (0..bytes.len()).find(|&i| bytes[i] != self.bytes[i]) {
                let hi = (lo..bytes.len()).rev().find(|&i| bytes[i] != self.bytes[i]).unwrap() + 1;
                let n = self.items.len();
                let from = ((lo as i64 - k + 1).max(0) as usize).min(n);
                for item in &mut self.items[from..hi.min(n)] {
                    *item = None;
                }
            }
        } else {
            self.items.clear();
            self.items.extend((0..bytes.len()).map(|_| None));
        }
        self.seq = Some(seq.clone().unbind());
        self.bytes.clear();
        self.bytes.extend_from_slice(bytes);
        self.rev.clear();
        self.rev.extend_from_slice(rev.unwrap_or(&[]));
        self.k = k;
        self.rc = rc;
    }
}

/// `set([extract_kmer(i) for i in indices])` for UniquifyAllKmers, adding the k-mers in the
/// iteration order of `indices` (an exact set of ints), or `None` to let upstream run.
///
/// `rev` must be the reverse complement of `seq` (`None` when the spec does not use it).
#[pyfunction]
fn kmer_set<'py>(
    py: Python<'py>,
    seq: &Bound<'py, PyString>,
    rev: Option<&str>,
    k: i64,
    indices: &Bound<'py, PyAny>,
) -> PyResult<Option<Bound<'py, PySet>>> {
    let Ok(indices) = indices.cast_exact::<PySet>() else { return Ok(None) };
    let s = seq.to_str()?;
    if !s.is_ascii() || rev.is_some_and(|r| !r.is_ascii()) || !(0..BIG).contains(&k) {
        return Ok(None);
    }
    let mut idx = Vec::with_capacity(indices.len());
    for i in indices.iter() {
        let Ok(i) = i.cast_exact::<PyInt>() else { return Ok(None) };
        let Ok(i) = i.extract::<i64>() else { return Ok(None) };
        if !(0..BIG).contains(&i) {
            return Ok(None);
        }
        idx.push(i);
    }
    let out = PySet::empty(py)?;
    let (bytes, r) = (s.as_bytes(), rev.map(str::as_bytes));
    let mut guard = KMERS.lock().expect("kmer cache");
    let cache = guard.get_or_insert_with(|| KmerCache {
        seq: None,
        bytes: Vec::new(),
        rev: Vec::new(),
        k: -1,
        rc: false,
        items: Vec::new(),
    });
    cache.refresh(seq, bytes, r, k, rev.is_some());
    for i in idx {
        let slot = cache.items.get_mut(i as usize);
        if let Some(Some(cached)) = slot.as_deref() {
            out.add(cached.bind(py))?;
            continue;
        }
        // ASCII bytes of a str slice, so always valid UTF-8
        let text = std::str::from_utf8(kmer(bytes, r, k, i)).expect("ascii");
        let value = PyString::new(py, text);
        out.add(&value)?;
        if let Some(slot) = slot {
            *slot = Some(value.unbind());
        }
    }
    Ok(Some(out))
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "dnachisel")?;
    m.add_function(wrap_pyfunction!(match_codon_usage, &m)?)?;
    m.add_function(wrap_pyfunction!(hairpins, &m)?)?;
    m.add_function(wrap_pyfunction!(kmer_set, &m)?)?;
    parent.add_submodule(&m)?;
    Ok(())
}

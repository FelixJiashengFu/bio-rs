use br_pyliftover::{IntervalTree, Iv, EXACT};
use numpy::PyReadonlyArray1;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyList, PyString, PyTuple};
use std::collections::HashMap;

struct Chain {
    target_name: Py<PyAny>,
    target_size: i64,
    minus: bool,
    score: Py<PyAny>,
    score_key: i64,
}

/// Rust copy of a `LiftOverChainFile` index: one interval tree per source chromosome.
#[pyclass(module = "bio_rs._core.pyliftover", frozen)]
struct ChainIndex {
    trees: HashMap<String, IntervalTree>,
    chains: Vec<Chain>,
    /// per indexed block: (target_from, chain index); `Iv::data` indexes this table
    blocks: Vec<(i64, u32)>,
    plus: Py<PyString>,
    minus: Py<PyString>,
}

fn small(v: i64) -> PyResult<i64> {
    if v <= -EXACT || v >= EXACT {
        Err(PyValueError::new_err("coordinate outside the exactly representable range"))
    } else {
        Ok(v)
    }
}

fn degenerate(_: br_pyliftover::DegenerateNode) -> PyErr {
    PyValueError::new_err("degenerate interval tree")
}

impl ChainIndex {
    /// Hits sorted like `results.sort(key=lambda x: x[3], reverse=True)` (stable).
    fn hits(&self, tree: &IntervalTree, pos: i64, buf: &mut Vec<Iv>) {
        buf.clear();
        tree.query(pos, buf);
        if buf.len() > 1 {
            buf.sort_by(|a, b| {
                let ka = self.chains[self.blocks[a.data as usize].1 as usize].score_key;
                let kb = self.chains[self.blocks[b.data as usize].1 as usize].score_key;
                kb.cmp(&ka)
            });
        }
    }

    fn convert<'py>(&self, py: Python<'py>, tree: &IntervalTree, pos: i64, plus: bool,
                    buf: &mut Vec<Iv>) -> PyResult<Bound<'py, PyList>> {
        self.hits(tree, pos, buf);
        let out = PyList::empty(py);
        for iv in buf.iter() {
            let (tfrom, ci) = self.blocks[iv.data as usize];
            let ch = &self.chains[ci as usize];
            let mut p = tfrom + (pos - iv.start);
            if ch.minus {
                p = ch.target_size - 1 - p;
            }
            // strand == '+' keeps the chain strand, anything else flips it
            let s = if ch.minus == plus { &self.minus } else { &self.plus };
            let t = PyTuple::new(py, [ch.target_name.bind(py).clone(), p.into_pyobject(py)?.into_any(),
                                      s.bind(py).clone().into_any(), ch.score.bind(py).clone()])?;
            out.append(t)?;
        }
        Ok(out)
    }
}

#[pymethods]
impl ChainIndex {
    /// Build from ``LiftOverChainFile.chains`` in the same order as pyliftover's ``_index_chains``.
    #[new]
    fn new(py: Python<'_>, chains: &Bound<'_, PyAny>) -> PyResult<Self> {
        let mut trees: HashMap<String, IntervalTree> = HashMap::new();
        let mut out = Vec::new();
        let mut blocks = Vec::new();
        for c in chains.try_iter()? {
            let c = c?;
            let ci = u32::try_from(out.len()).map_err(|_| PyValueError::new_err("too many chains"))?;
            let src: String = c.getattr("source_name")?.extract()?;
            let size: i64 = small(c.getattr("source_size")?.extract()?)?;
            let strand: String = c.getattr("target_strand")?.extract()?;
            let score = c.getattr("score")?;
            out.push(Chain {
                target_name: c.getattr("target_name")?.unbind(),
                target_size: small(c.getattr("target_size")?.extract()?)?,
                minus: strand == "-",
                score_key: score.extract()?,
                score: score.unbind(),
            });
            if !trees.contains_key(&src) {
                trees.insert(src.clone(), IntervalTree::new(0, size).map_err(degenerate)?);
            }
            let tree = trees.get_mut(&src).unwrap();
            for b in c.getattr("blocks")?.try_iter()? {
                let (s, e, t): (i64, i64, i64) = b?.extract()?;
                let (s, e, t) = (small(s)?, small(e)?, small(t)?);
                let bi = u32::try_from(blocks.len()).map_err(|_| PyValueError::new_err("too many blocks"))?;
                blocks.push((t, ci));
                tree.add_interval(s, e, bi).map_err(degenerate)?;
            }
        }
        for t in trees.values_mut() {
            t.sort();
        }
        Ok(ChainIndex { trees, chains: out, blocks, plus: PyString::new(py, "+").unbind(),
                        minus: PyString::new(py, "-").unbind() })
    }

    fn __contains__(&self, chrom: &str) -> bool {
        self.trees.contains_key(chrom)
    }

    /// ``LiftOver.convert_coordinate`` for a ``str`` chromosome and an ``int`` position.
    fn convert_coordinate<'py>(&self, py: Python<'py>, chrom: &str, pos: i64, plus: bool)
                               -> PyResult<Option<Bound<'py, PyList>>> {
        let Some(tree) = self.trees.get(chrom) else { return Ok(None) };
        let mut buf = Vec::new();
        Ok(Some(self.convert(py, tree, small(pos)?, plus, &mut buf)?))
    }

    /// Many conversions at once; ``chroms`` is a sequence of ``str`` (or one ``str`` for all).
    fn convert_coordinates<'py>(&self, py: Python<'py>, chroms: &Bound<'py, PyAny>,
                                positions: PyReadonlyArray1<'py, i64>, plus: bool)
                                -> PyResult<Bound<'py, PyList>> {
        let pos = positions.as_slice()?;
        let single: Option<String> = chroms.extract::<String>().ok();
        let names: Vec<String> = match &single {
            Some(_) => Vec::new(),
            None => chroms.extract()?,
        };
        if single.is_none() && names.len() != pos.len() {
            return Err(PyValueError::new_err("chromosomes and positions have different lengths"));
        }
        let out = PyList::empty(py);
        let mut buf = Vec::new();
        for (i, &p) in pos.iter().enumerate() {
            let c = single.as_deref().unwrap_or_else(|| names[i].as_str());
            match self.trees.get(c) {
                None => out.append(py.None())?,
                Some(tree) => out.append(self.convert(py, tree, small(p)?, plus, &mut buf)?)?,
            }
        }
        Ok(out)
    }

    /// Vectorised best-hit lift of one chromosome: returns (chain index of best hit or -1,
    /// target position, target strand is '-' flag, number of hits) as NumPy arrays.
    fn lift_array<'py>(&self, py: Python<'py>, chrom: &str, positions: PyReadonlyArray1<'py, i64>,
                       plus: bool) -> PyResult<Bound<'py, PyTuple>> {
        let pos = positions.as_slice()?;
        let n = pos.len();
        let (mut chain, mut tpos, mut tminus, mut nhit) =
            (vec![-1i64; n], vec![0i64; n], vec![false; n], vec![0i64; n]);
        if let Some(tree) = self.trees.get(chrom) {
            for &p in pos {
                small(p)?;
            }
            let pos = pos.to_vec();
            py.detach(|| {
                let mut buf = Vec::new();
                for i in 0..n {
                    self.hits(tree, pos[i], &mut buf);
                    nhit[i] = buf.len() as i64;
                    if let Some(iv) = buf.first() {
                        let (tfrom, ci) = self.blocks[iv.data as usize];
                        let ch = &self.chains[ci as usize];
                        let mut q = tfrom + (pos[i] - iv.start);
                        if ch.minus {
                            q = ch.target_size - 1 - q;
                        }
                        chain[i] = ci as i64;
                        tpos[i] = q;
                        tminus[i] = ch.minus == plus;
                    }
                }
            });
        }
        use numpy::IntoPyArray;
        let t = PyTuple::new(py, [chain.into_pyarray(py).into_any(), tpos.into_pyarray(py).into_any(),
                                  tminus.into_pyarray(py).into_any(), nhit.into_pyarray(py).into_any()])?;
        Ok(t)
    }
}

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    let m = PyModule::new(parent.py(), "pyliftover")?;
    m.add_class::<ChainIndex>()?;
    parent.add_submodule(&m)?;
    Ok(())
}

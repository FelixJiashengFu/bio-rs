//! Port of the unweighted ``Gillespie_SIR`` / ``Gillespie_SIS`` loops of EoN 2.0
//! (Epidemics on Networks, © Joel C. Miller, Istvan Z. Kiss and Péter L. Simon, MIT).
//!
//! EoN keeps the infected nodes and the infected→susceptible links in ``_ListDict_``
//! (a list plus an item→position dict, with swap-with-last removal) and picks a random
//! element with ``rng.choice(list)``, which converts the whole list to an array on every
//! event. Here the same lists are kept in the same order and an element is picked with the
//! same draw (``rng.integers(0, len)``), so every event, time and count is identical.

pub use br_nprandom as npy;

use npy::BitSource;

const S: u8 = 0;
const I: u8 = 1;
const R: u8 = 2;
const ABSENT: u32 = u32::MAX;

/// Undirected graph in CSR form. ``adj[indptr[u]..indptr[u+1]]`` are ``G.neighbors(u)``
/// in NetworkX order; ``rev[e]`` is the index of the edge ``adj[e] -> u``.
pub struct Graph {
    pub indptr: Vec<usize>,
    pub adj: Vec<u32>,
    pub rev: Vec<u32>,
}

impl Graph {
    /// Build ``rev``; fails if some edge has no reverse (not undirected).
    pub fn new(indptr: Vec<usize>, adj: Vec<u32>) -> Result<Graph, String> {
        let n = indptr.len().saturating_sub(1);
        if indptr.first() != Some(&0) || indptr.last() != Some(&adj.len()) || indptr.windows(2).any(|w| w[0] > w[1]) {
            return Err("bad indptr".into());
        }
        if adj.iter().any(|&v| v as usize >= n) {
            return Err("neighbour out of range".into());
        }
        let mut rev = vec![ABSENT; adj.len()];
        let mut map: std::collections::HashMap<(u32, u32), u32> = std::collections::HashMap::with_capacity(adj.len());
        for u in 0..n {
            for e in indptr[u]..indptr[u + 1] {
                if map.insert((u as u32, adj[e]), e as u32).is_some() {
                    return Err("repeated neighbour".into());
                }
            }
        }
        for u in 0..n {
            for e in indptr[u]..indptr[u + 1] {
                rev[e] = *map.get(&(adj[e], u as u32)).ok_or("graph is not symmetric")?;
            }
        }
        Ok(Graph { indptr, adj, rev })
    }

    fn row(&self, u: u32) -> std::ops::Range<usize> {
        self.indptr[u as usize]..self.indptr[u as usize + 1]
    }
}

/// ``_ListDict_`` (unweighted) over small integer keys.
struct ListDict {
    items: Vec<u32>,
    pos: Vec<u32>,
}

impl ListDict {
    fn new(cap: usize) -> Self {
        ListDict { items: Vec::new(), pos: vec![ABSENT; cap] }
    }
    fn len(&self) -> usize {
        self.items.len()
    }
    fn update(&mut self, k: u32) {
        if self.pos[k as usize] == ABSENT {
            self.items.push(k);
            self.pos[k as usize] = (self.items.len() - 1) as u32;
        }
    }
    fn remove(&mut self, k: u32) -> Result<(), u32> {
        let p = std::mem::replace(&mut self.pos[k as usize], ABSENT);
        if p == ABSENT {
            return Err(k);
        }
        let last = self.items.pop().unwrap();
        if (p as usize) != self.items.len() {
            self.items[p as usize] = last;
            self.pos[last as usize] = p;
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Model {
    Sir,
    Sis,
}

/// Why the simulation could not run the way EoN would.
#[derive(Debug, Clone, PartialEq)]
pub enum Stop {
    /// ``total_rate`` is 0 before the first event: EoN raises ``ZeroDivisionError``.
    ZeroRate,
    /// EoN would raise ``KeyError`` removing the link ``(u, v)``.
    MissingLink(u32, u32),
}

#[derive(Debug, Default, Clone, PartialEq)]
pub struct Trajectory {
    /// Event times (without ``tmin``).
    pub times: Vec<f64>,
    /// Counts including the initial ones.
    pub s: Vec<i64>,
    pub i: Vec<i64>,
    pub r: Vec<i64>,
}

#[derive(Debug, Clone, Copy)]
pub struct Params {
    pub tau: f64,
    pub gamma: f64,
    pub tmin: f64,
    pub tmax: f64,
    /// Initial ``S``, ``I`` and ``R`` as EoN computes them (from list lengths).
    pub s0: i64,
    pub i0: i64,
    pub r0: i64,
}

/// Run the simulation from EoN's ``status`` set-up onwards: ``initial_infecteds`` (in the
/// caller's order, duplicates allowed) are 'I' and ``initial_recovereds`` 'R' (SIR only).
pub fn gillespie<B: BitSource>(model: Model, g: &Graph, initial_infecteds: &[u32], initial_recovereds: &[u32],
                               p: Params, rng: &mut B) -> Result<Trajectory, Stop> {
    let n = g.indptr.len() - 1;
    let mut status = vec![S; n];
    for &u in initial_infecteds {
        status[u as usize] = I;
    }
    if model == Model::Sir {
        for &u in initial_recovereds {
            status[u as usize] = R;
        }
    }
    let mut inf = ListDict::new(n);
    let mut links = ListDict::new(g.adj.len());
    for &u in initial_infecteds {
        inf.update(u);
        for e in g.row(u) {
            if status[g.adj[e] as usize] == S {
                links.update(e as u32);
            }
        }
    }
    let mut out = Trajectory { s: vec![p.s0], i: vec![p.i0], r: vec![p.r0], ..Default::default() };
    let rates = |inf: &ListDict, links: &ListDict| {
        let rec = p.gamma * inf.len() as f64;
        let tr = p.tau * links.len() as f64;
        (rec, rec + tr)
    };
    let (mut rec_rate, mut total) = rates(&inf, &links);
    if total == 0.0 {
        return Err(Stop::ZeroRate);
    }
    let mut t = p.tmin + npy::exponential(rng, 1.0 / total);
    let missing = |g: &Graph, e: u32| {
        let v = g.adj[e as usize];
        let u = g.adj[g.rev[e as usize] as usize];
        Stop::MissingLink(u, v)
    };
    while inf.len() > 0 && t < p.tmax {
        let (ds, di, mut dr): (i64, i64, i64);
        dr = 0;
        if npy::random(rng) < rec_rate / total {
            let k = npy::integers(rng, inf.len() as u64) as usize;
            let node = inf.items[k];
            inf.remove(node).unwrap();
            match model {
                Model::Sir => {
                    status[node as usize] = R;
                    for e in g.row(node) {
                        if status[g.adj[e] as usize] == S {
                            links.remove(e as u32).map_err(|e| missing(g, e))?;
                        }
                    }
                    (ds, di, dr) = (0, -1, 1);
                }
                Model::Sis => {
                    status[node as usize] = S;
                    for e in g.row(node) {
                        let nbr = g.adj[e];
                        if nbr == node {
                            continue;
                        } else if status[nbr as usize] == S {
                            links.remove(e as u32).map_err(|e| missing(g, e))?;
                        } else {
                            links.update(g.rev[e]);
                        }
                    }
                    (ds, di) = (1, -1);
                }
            }
        } else {
            let k = npy::integers(rng, links.len() as u64) as usize;
            let recipient = g.adj[links.items[k] as usize];
            status[recipient as usize] = I;
            inf.update(recipient);
            for e in g.row(recipient) {
                let nbr = g.adj[e];
                let st = status[nbr as usize];
                if st == S {
                    links.update(e as u32);
                } else if nbr != recipient && (model == Model::Sis || st == I) {
                    let r = g.rev[e];
                    links.remove(r).map_err(|e| missing(g, e))?;
                }
            }
            (ds, di) = (-1, 1);
        }
        out.times.push(t);
        let (s, i) = (*out.s.last().unwrap(), *out.i.last().unwrap());
        out.s.push(s + ds);
        out.i.push(i + di);
        if model == Model::Sir {
            let r = *out.r.last().unwrap();
            out.r.push(r + dr);
        }
        (rec_rate, total) = rates(&inf, &links);
        let delay = if total > 0.0 { npy::exponential(rng, 1.0 / total) } else { f64::INFINITY };
        t += delay;
    }
    Ok(out)
}

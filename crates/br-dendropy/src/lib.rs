//! Port of `PhylogeneticDistanceMatrix.compile_from_tree` from DendroPy 5.1.3
//! (© 2010–2015 Jeet Sukumaran and Mark T. Holder, BSD-3-Clause).
//!
//! Nodes are given in DendroPy's post-order. The walk visits taxon pairs in exactly the order
//! DendroPy does and forms each distance with the same additions in the same order,
//! `((p1 + e1) + p2) + e2`, so every distance is bit-identical. DendroPy starts a leaf's path
//! length at the integer `0`; adding a float to integer zero gives the same result as adding it
//! to `+0.0`, so `0.0` is used here.

/// A rooted tree in post-order: `children[i]` are indices of the children of node `i`
/// (in DendroPy's child order), `edge[i]` is the length of the edge above node `i`
/// (`None` counts as `0.0` for path lengths and is skipped in the tree length).
pub struct Tree<'a> {
    pub children: &'a [Vec<u32>],
    pub edge: &'a [Option<f64>],
}

/// Events in the order DendroPy performs the corresponding dictionary updates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Event {
    /// First time the leaf's taxon is seen: its self-entries are created.
    NewTaxon { leaf: u32 },
    /// Distance between two leaves whose most recent common ancestor is `mrca`.
    Pair { a: u32, b: u32, mrca: u32, dist: f64, steps: i64 },
}

/// One entry of a node's `desc_paths`: (leaf, path length, path steps).
pub type Desc = (u32, f64, i64);

/// Walks the tree and returns the root's `desc_paths` (which DendroPy leaves on the root node).
pub fn walk(t: &Tree, mut f: impl FnMut(Event)) -> Vec<Desc> {
    let n = t.children.len();
    let mut desc: Vec<Vec<Desc>> = vec![Vec::new(); n];
    let mut seen = vec![false; n];
    for i in 0..n {
        let ch = &t.children[i];
        if ch.is_empty() {
            desc[i] = vec![(i as u32, 0.0, 0)];
            continue;
        }
        let mut here: Vec<Desc> = Vec::new();
        for (k, &c1) in ch.iter().enumerate() {
            let e1 = t.edge[c1 as usize].unwrap_or(0.0);
            let list1 = std::mem::take(&mut desc[c1 as usize]);
            for &(d1, p1, s1) in &list1 {
                let (q1, r1) = (p1 + e1, s1 + 1);
                here.push((d1, q1, r1));
                if !seen[d1 as usize] {
                    seen[d1 as usize] = true;
                    f(Event::NewTaxon { leaf: d1 });
                }
                for &c2 in &ch[k + 1..] {
                    let e2 = t.edge[c2 as usize].unwrap_or(0.0);
                    for &(d2, p2, s2) in &desc[c2 as usize] {
                        f(Event::Pair { a: d1, b: d2, mrca: i as u32, dist: q1 + p2 + e2, steps: r1 + s2 + 1 });
                    }
                }
            }
        }
        desc[i] = here;
    }
    if n == 0 { Vec::new() } else { std::mem::take(&mut desc[n - 1]) }
}

/// Tree length as DendroPy accumulates it: `0.0 + l_1 + l_2 + ...` over non-missing lengths
/// in post-order.
pub fn tree_length(edge: &[Option<f64>]) -> f64 {
    let mut s = 0.0;
    for l in edge.iter().flatten() {
        s += *l;
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn three_leaves() {
        // ((A:1,B:2):3,C:4); post-order A B (AB) C root
        let children = vec![vec![], vec![], vec![0, 1], vec![], vec![2, 3]];
        let edge = vec![Some(1.0), Some(2.0), Some(3.0), Some(4.0), None];
        let mut ev = Vec::new();
        walk(&Tree { children: &children, edge: &edge }, |e| ev.push(e));
        let pairs: Vec<_> = ev.iter().filter_map(|e| match e {
            Event::Pair { a, b, dist, .. } => Some((*a, *b, *dist)),
            _ => None,
        }).collect();
        assert_eq!(pairs, vec![(0, 1, 3.0), (0, 3, 8.0), (1, 3, 9.0)]);
        assert_eq!(tree_length(&edge), 10.0);
    }
}

/// CPython `sum()` of floats starting from the integer 0: Neumaier-compensated on
/// CPython >= 3.12 (`compensated = true`), plain left-to-right addition before.
pub fn py_sum(xs: impl IntoIterator<Item = f64>, compensated: bool) -> f64 {
    let mut it = xs.into_iter();
    let Some(first) = it.next() else { return 0.0 };
    let (mut s, mut c) = (0.0 + first, 0.0f64);
    for x in it {
        let t = s + x;
        if compensated {
            if s.abs() >= x.abs() {
                c += (s - t) + x;
            } else {
                c += (x - t) + s;
            }
        }
        s = t;
    }
    if c != 0.0 && c.is_finite() {
        s += c;
    }
    s
}

/// A community comparison regime, with taxa numbered 0..n.
pub enum Regime {
    /// Mean pairwise distance over these ordered pairs.
    Mpd(Vec<(u32, u32)>),
    /// Mean nearest-taxon distance: for each focal taxon, its comparison list in order.
    Mntd(Vec<(u32, Vec<u32>)>),
}

/// Distance values: weighted (float patristic) or unweighted (integer path steps).
pub enum Dist<'a> {
    Float(&'a [f64]),
    Int(&'a [i64]),
}

/// One statistic exactly as DendroPy's `_calculate_mean_pairwise_distance` /
/// `_calculate_mean_nearest_taxon_distance` computes it, reading `D[s[a]][s[b]]`.
pub fn statistic(d: &Dist, n: usize, s: &[u32], r: &Regime, norm: f64, compensated: bool) -> f64 {
    let at = |a: u32, b: u32| s[a as usize] as usize * n + s[b as usize] as usize;
    match (d, r) {
        (Dist::Float(m), Regime::Mpd(p)) => {
            py_sum(p.iter().map(|&(a, b)| m[at(a, b)]), compensated) / norm / (p.len() as f64)
        }
        (Dist::Int(m), Regime::Mpd(p)) => {
            (p.iter().map(|&(a, b)| m[at(a, b)]).sum::<i64>() as f64) / norm / (p.len() as f64)
        }
        (Dist::Float(m), Regime::Mntd(q)) => {
            let mins = q.iter().map(|(a, others)| {
                let mut best = m[at(*a, others[0])];
                for &b in &others[1..] {
                    let v = m[at(*a, b)];
                    if v < best {
                        best = v;
                    }
                }
                best
            });
            py_sum(mins.collect::<Vec<_>>(), compensated) / norm / (q.len() as f64)
        }
        (Dist::Int(m), Regime::Mntd(q)) => {
            let tot: i64 = q.iter().map(|(a, others)| {
                others.iter().map(|&b| m[at(*a, b)]).min().unwrap()
            }).sum();
            (tot as f64) / norm / (q.len() as f64)
        }
    }
}

/// Null-model statistics for DendroPy's `_calculate_standardized_effect_size`.
/// `perms[r][i] = j` means replicate `r` relabels taxon `i` as taxon `j`
/// (`shuffle_taxa`), composing with all earlier replicates. Returns `out[regime][rep]`.
pub fn null_model(d: &Dist, n: usize, perms: &[Vec<u32>], regimes: &[Regime], norm: f64,
                  compensated: bool) -> Vec<Vec<f64>> {
    let mut s: Vec<u32> = (0..n as u32).collect();
    let mut out = vec![Vec::with_capacity(perms.len()); regimes.len()];
    let mut next = vec![0u32; n];
    for p in perms {
        for i in 0..n {
            next[p[i] as usize] = s[i];
        }
        std::mem::swap(&mut s, &mut next);
        for (k, r) in regimes.iter().enumerate() {
            out[k].push(statistic(d, n, &s, r, norm, compensated));
        }
    }
    out
}

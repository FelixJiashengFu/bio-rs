//! PhenoGraph's Jaccard kernel (`jaccard_kernel` / `calc_jaccard` in `phenograph/core.py`,
//! © 2015 Jacob Levine, Columbia University, MIT).
//!
//! For every row `i` of the `n × k` neighbour matrix and every entry `j` of that row, upstream
//! computes `shared = len(set(idx[i]) & set(idx[j]))` and `shared / (2 * k - shared)`.

use rayon::prelude::*;

/// Sorted, de-duplicated copy of every row (the `set(idx[i])` of upstream), with offsets.
fn row_sets(idx: &[u32], k: usize) -> (Vec<u32>, Vec<usize>) {
    let mut vals = Vec::with_capacity(idx.len());
    let mut start = Vec::with_capacity(idx.len() / k.max(1) + 1);
    start.push(0);
    let mut row = Vec::with_capacity(k);
    for r in idx.chunks_exact(k) {
        row.clear();
        row.extend_from_slice(r);
        row.sort_unstable();
        row.dedup();
        vals.extend_from_slice(&row);
        start.push(vals.len());
    }
    (vals, start)
}

/// Number of common values of two sorted, de-duplicated slices.
#[inline]
fn common(a: &[u32], b: &[u32]) -> usize {
    let (mut i, mut j, mut c) = (0, 0, 0);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                c += 1;
                i += 1;
                j += 1;
            }
        }
    }
    c
}

/// Jaccard coefficients for the row-major `n × k` matrix `idx` (every value `< n`), in the
/// layout of `idx`: `out[i * k + m]` belongs to the edge `i → idx[i][m]`. Rows are spread over
/// rayon's pool when `parallel` (each value is computed by one thread either way).
pub fn jaccard(idx: &[u32], k: usize, out: &mut [f64], parallel: bool) {
    assert!(k > 0 && idx.len() % k == 0 && out.len() == idx.len());
    let n = idx.len() / k;
    assert!(idx.iter().all(|&v| (v as usize) < n));
    let (vals, start) = row_sets(idx, k);
    let set = |r: usize| &vals[start[r]..start[r + 1]];
    let denom = (2 * k) as f64; // `2 * k` is a Python int; `int - float` converts it exactly
    let fill = |(i, (o, row)): (usize, (&mut [f64], &[u32]))| {
        let a = set(i);
        for (c, &j) in o.iter_mut().zip(row) {
            let shared = common(a, set(j as usize)) as f64;
            *c = shared / (denom - shared);
        }
    };
    if parallel {
        out.par_chunks_mut(k).zip(idx.par_chunks(k)).enumerate().for_each(fill);
    } else {
        out.chunks_mut(k).zip(idx.chunks(k)).enumerate().for_each(fill);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;

    #[test]
    fn matches_set_definition() {
        let mut s = 7u64;
        let mut next = move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        for _ in 0..200 {
            let n = 1 + (next() % 40) as usize;
            let k = 1 + (next() % 8) as usize;
            let idx: Vec<u32> = (0..n * k).map(|_| (next() % n as u64) as u32).collect();
            let mut out = vec![0.0; n * k];
            jaccard(&idx, k, &mut out, n % 2 == 0);
            for i in 0..n {
                let a: HashSet<u32> = idx[i * k..(i + 1) * k].iter().copied().collect();
                for m in 0..k {
                    let j = idx[i * k + m] as usize;
                    let b: HashSet<u32> = idx[j * k..(j + 1) * k].iter().copied().collect();
                    let sh = a.intersection(&b).count() as f64;
                    assert_eq!(out[i * k + m].to_bits(), (sh / (2.0 * k as f64 - sh)).to_bits());
                }
            }
        }
    }
}

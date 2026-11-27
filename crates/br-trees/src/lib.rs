//! Generic rooted-tree kernels.
//!
//! Nodes are numbered in a postorder (every child before its parent) and described by
//! their ordered child lists and optional parent-edge lengths.

/// One leaf's running distance up to the node currently being processed.
/// `exact_zero` stays true while no edge length has been added (the Python value is the
/// integer `0`).
#[derive(Clone, Copy)]
pub struct Acc {
    pub leaf: u32,
    pub dist: f64,
    pub exact_zero: bool,
}

/// Visit every unordered pair of distinct leaves once, grouped by their lowest common
/// ancestor.
///
/// For each internal node `k` in the given postorder:
/// 1. the length of each child's parent edge (if any) is added to the running distance of
///    every leaf under that child (so a leaf's distance is summed bottom-up, left to right);
/// 2. for each pair of child positions `c1 < c2`, every leaf `u` under child `c1` is paired
///    with every leaf `v` under child `c2`, in the order the leaves were collected, and
///    `f(u, v, dist_u + dist_v, both_exact_zero)` is called;
/// 3. the leaf lists of the children are concatenated in child order.
///
/// Leaves are nodes with no children. The caller guarantees that `children` describes a
/// tree in postorder (each node is the child of at most one node, children come first).
pub fn lca_pairs<F: FnMut(u32, u32, f64, bool)>(children: &[Vec<u32>], edge: &[Option<f64>], mut f: F) {
    let n = children.len();
    let mut lists: Vec<Vec<Acc>> = vec![Vec::new(); n];
    for k in 0..n {
        let ch = &children[k];
        if ch.is_empty() {
            lists[k] = vec![Acc { leaf: k as u32, dist: 0.0, exact_zero: true }];
            continue;
        }
        for &c in ch {
            if let Some(e) = edge[c as usize] {
                for a in lists[c as usize].iter_mut() {
                    a.dist += e;
                    a.exact_zero = false;
                }
            }
        }
        for i in 0..ch.len().saturating_sub(1) {
            for j in i + 1..ch.len() {
                let (l1, l2) = (&lists[ch[i] as usize], &lists[ch[j] as usize]);
                for a in l1 {
                    for b in l2 {
                        f(a.leaf, b.leaf, a.dist + b.dist, a.exact_zero && b.exact_zero);
                    }
                }
            }
        }
        let mut merged = std::mem::take(&mut lists[ch[0] as usize]);
        for &c in &ch[1..] {
            let l = std::mem::take(&mut lists[c as usize]);
            merged.extend(l);
        }
        lists[k] = merged;
    }
}

/// Indices of the leaves in postorder.
pub fn leaves(children: &[Vec<u32>]) -> Vec<u32> {
    (0..children.len() as u32).filter(|&k| children[k as usize].is_empty()).collect()
}

/// Check that `children` is a tree in postorder: every child index is smaller than its
/// parent's and no node has two parents. Returns the root (the last node) on success.
pub fn check_postorder(children: &[Vec<u32>]) -> Result<usize, String> {
    let n = children.len();
    if n == 0 {
        return Err("empty tree".into());
    }
    let mut has_parent = vec![false; n];
    for (k, ch) in children.iter().enumerate() {
        for &c in ch {
            let c = c as usize;
            if c >= k {
                return Err(format!("child {c} does not come before its parent {k}"));
            }
            if std::mem::replace(&mut has_parent[c], true) {
                return Err(format!("node {c} has two parents"));
            }
        }
    }
    let roots = has_parent.iter().filter(|&&p| !p).count();
    if roots != 1 || has_parent[n - 1] {
        return Err("the last node must be the only root".into());
    }
    Ok(n - 1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pairs_in_lca_order() {
        // ((a:1,b:2)x:0.5,c:3)r ; postorder a b x c r
        let children = vec![vec![], vec![], vec![0, 1], vec![], vec![2, 3]];
        let edge = vec![Some(1.0), Some(2.0), Some(0.5), Some(3.0), None];
        let mut out = vec![];
        lca_pairs(&children, &edge, |u, v, d, z| out.push((u, v, d, z)));
        assert_eq!(out, vec![(0, 1, 3.0, false), (0, 3, 4.5, false), (1, 3, 5.5, false)]);
        assert_eq!(check_postorder(&children), Ok(4));
    }

    #[test]
    fn missing_lengths_keep_exact_zero() {
        let children = vec![vec![], vec![], vec![0, 1]];
        let mut out = vec![];
        lca_pairs(&children, &[None, None, None], |u, v, d, z| out.push((u, v, d, z)));
        assert_eq!(out, vec![(0, 1, 0.0, true)]);
        assert!(check_postorder(&[vec![], vec![0], vec![0]]).is_err());
    }
}

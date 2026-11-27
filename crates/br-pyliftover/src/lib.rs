//! Port of pyliftover's `IntervalTree` (pyliftover 0.4.1, © 2013 Konstantin Tretyakov, MIT).
//!
//! The tree is rebuilt with exactly the same splitting rule (centre = arithmetic mean of the
//! constructor arguments, children get `(int(min), centre)` and `(centre, int(max))`), the same
//! insertion order and the same stable sorts, so `query` returns the overlapping intervals in
//! exactly the order pyliftover returns them. That order is visible to users because
//! `convert_coordinate` only sorts the hits by chain score, and Python's sort is stable.

/// One indexed interval `[start, end)` with an opaque payload index.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Iv {
    pub start: i64,
    pub end: i64,
    pub data: u32,
}

#[derive(Debug)]
enum Single {
    Empty,
    One(Iv),
    Many,
}

#[derive(Debug)]
struct Node {
    min: i64,
    max: i64,
    center: f64,
    single: Single,
    left: Option<u32>,
    right: Option<u32>,
    by_start: Vec<Iv>,
    by_end: Vec<Iv>,
}

/// Error raised where pyliftover would raise (an `assert self.min < self.max` in a child node).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DegenerateNode;

/// Largest magnitude for which i64 -> f64 conversion is exact, so integer/float comparisons
/// agree with Python's exact mixed-type comparisons.
pub const EXACT: i64 = 1 << 53;

#[derive(Debug)]
pub struct IntervalTree {
    nodes: Vec<Node>,
}

impl IntervalTree {
    /// `IntervalTree(min, max)` with integer arguments (the root case in pyliftover).
    pub fn new(min: i64, max: i64) -> Result<Self, DegenerateNode> {
        let mut t = IntervalTree { nodes: Vec::new() };
        // (min + max) / 2 on Python ints is correctly rounded; exact below 2**53.
        t.push(min as f64, max as f64)?;
        Ok(t)
    }

    fn push(&mut self, min: f64, max: f64) -> Result<u32, DegenerateNode> {
        let (imin, imax) = (min.trunc() as i64, max.trunc() as i64);
        if imin >= imax {
            return Err(DegenerateNode);
        }
        self.nodes.push(Node {
            min: imin,
            max: imax,
            center: (min + max) / 2.0,
            single: Single::Empty,
            left: None,
            right: None,
            by_start: Vec::new(),
            by_end: Vec::new(),
        });
        Ok((self.nodes.len() - 1) as u32)
    }

    pub fn add_interval(&mut self, start: i64, end: i64, data: u32) -> Result<(), DegenerateNode> {
        self.add_at(0, Iv { start, end, data })
    }

    fn add_at(&mut self, n: u32, iv: Iv) -> Result<(), DegenerateNode> {
        if iv.end - iv.start <= 0 {
            return Ok(());
        }
        let node = &mut self.nodes[n as usize];
        match node.single {
            Single::Empty => {
                node.single = Single::One(iv);
                Ok(())
            }
            Single::Many => self.add_inner(n, iv),
            Single::One(prev) => {
                self.add_inner(n, prev)?;
                self.nodes[n as usize].single = Single::Many;
                self.add_inner(n, iv)
            }
        }
    }

    fn add_inner(&mut self, n: u32, iv: Iv) -> Result<(), DegenerateNode> {
        let (center, min, max) = {
            let nd = &self.nodes[n as usize];
            (nd.center, nd.min, nd.max)
        };
        if (iv.end as f64) <= center {
            let c = match self.nodes[n as usize].left {
                Some(c) => c,
                None => {
                    let c = self.push(min as f64, center)?;
                    self.nodes[n as usize].left = Some(c);
                    c
                }
            };
            self.add_at(c, iv)
        } else if (iv.start as f64) > center {
            let c = match self.nodes[n as usize].right {
                Some(c) => c,
                None => {
                    let c = self.push(center, max as f64)?;
                    self.nodes[n as usize].right = Some(c);
                    c
                }
            };
            self.add_at(c, iv)
        } else {
            let nd = &mut self.nodes[n as usize];
            nd.by_start.push(iv);
            nd.by_end.push(iv);
            Ok(())
        }
    }

    /// `IntervalTree.sort()`: stable sort by start, and stable sort by end with `reverse=True`
    /// (Python keeps equal keys in their original order even when reversing).
    pub fn sort(&mut self) {
        for nd in &mut self.nodes {
            if matches!(nd.single, Single::Many) {
                nd.by_start.sort_by_key(|iv| iv.start);
                nd.by_end.sort_by(|a, b| b.end.cmp(&a.end));
            }
        }
    }

    /// All intervals with `start <= x < end`, in pyliftover's order.
    pub fn query(&self, x: i64, out: &mut Vec<Iv>) {
        self.query_at(0, x, out);
    }

    fn query_at(&self, n: u32, x: i64, out: &mut Vec<Iv>) {
        let nd = &self.nodes[n as usize];
        match nd.single {
            Single::Empty => {}
            Single::One(iv) => {
                if iv.start <= x && x < iv.end {
                    out.push(iv);
                }
            }
            Single::Many => {
                if (x as f64) < nd.center {
                    if let Some(c) = nd.left {
                        self.query_at(c, x, out);
                    }
                    for iv in &nd.by_start {
                        if iv.start <= x {
                            out.push(*iv);
                        } else {
                            break;
                        }
                    }
                } else {
                    for iv in &nd.by_end {
                        if iv.end > x {
                            out.push(*iv);
                        } else {
                            break;
                        }
                    }
                    if let Some(c) = nd.right {
                        self.query_at(c, x, out);
                    }
                }
            }
        }
    }

    pub fn len(&self) -> usize {
        self.nodes
            .iter()
            .map(|n| match n.single {
                Single::Empty => 0,
                Single::One(_) => 1,
                Single::Many => n.by_start.len(),
            })
            .sum()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn doctest_example() {
        let mut t = IntervalTree::new(0, 100).unwrap();
        let mut out = Vec::new();
        t.query(2, &mut out);
        assert!(out.is_empty());
        t.add_interval(10, 25, 0).unwrap();
        t.add_interval(15, 27, 1).unwrap();
        t.sort();
        out.clear();
        t.query(10, &mut out);
        assert_eq!(out.iter().map(|i| i.data).collect::<Vec<_>>(), vec![0]);
        out.clear();
        t.query(24, &mut out);
        assert_eq!(out.iter().map(|i| i.data).collect::<Vec<_>>(), vec![0, 1]);
        out.clear();
        t.query(25, &mut out);
        assert_eq!(out.iter().map(|i| i.data).collect::<Vec<_>>(), vec![1]);
        out.clear();
        t.query(27, &mut out);
        assert!(out.is_empty());
        assert_eq!(t.len(), 2);
    }
}

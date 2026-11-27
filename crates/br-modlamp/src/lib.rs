//! Auto- and cross-correlation descriptors of modlAMP's `PeptideDescriptor`
//! (`_one_autocorr` / `_one_crosscorr` in `modlamp/descriptors.py`,
//! © Alex Müller, Gisela Gabernet, BSD-3-Clause).
//!
//! Upstream multiplies scale values that are a mix of Python `int`s and `float`s and adds the
//! products with the builtin `sum()`, so the result depends on where the first float product
//! appears. [`br_core::PySum`] reproduces that bit for bit.
//!
//! [`arcs`] is `_one_arc`: the longest run of a binary feature on the helical wheel.
//! [`isoelectric_point`] is `GlobalDescriptor.isoelectric_point` (bisection on `_charge`).

use br_core::Num;

/// Number of values `crosscorr` writes per sequence.
pub fn crosscorr_len(dim: usize, window: usize) -> usize {
    dim * (dim + 1) / 2 * window
}

/// A scale as three row-major `rows × dim` planes: `float(v)`, the int value (0 for floats)
/// and whether `v` is an `int`. Every int is below 2**20 in magnitude, so int products are
/// exact both as `i64` and as `f64`.
pub struct Table {
    pub dim: usize,
    f: Vec<f64>,
    i: Vec<i64>,
    int: Vec<bool>,
}

impl Table {
    pub fn new(values: &[Num], dim: usize) -> Self {
        assert!(dim == 0 || values.len() % dim == 0);
        let f = values.iter().map(|v| v.as_f64()).collect();
        let i = values.iter().map(|v| if let Num::Int(i) = v { *i } else { 0 }).collect();
        let int = values.iter().map(|v| matches!(v, Num::Int(_))).collect();
        Table { dim, f, i, int }
    }
}

/// One sequence translated through a [`Table`], column-major (`dim × len`), plus whether each
/// column holds only ints or only floats.
struct Cols {
    n: usize,
    f: Vec<f64>,
    i: Vec<i64>,
    int: Vec<bool>,
    all_int: Vec<bool>,
    no_int: Vec<bool>,
}

impl Cols {
    fn new(seq: &[u32], t: &Table) -> Self {
        let (n, d) = (seq.len(), t.dim);
        let mut c = Cols {
            n,
            f: Vec::with_capacity(n * d),
            i: Vec::with_capacity(n * d),
            int: Vec::with_capacity(n * d),
            all_int: Vec::with_capacity(d),
            no_int: Vec::with_capacity(d),
        };
        for a in 0..d {
            let start = c.int.len();
            for &r in seq {
                let k = r as usize * d + a;
                c.f.push(t.f[k]);
                c.i.push(t.i[k]);
                c.int.push(t.int[k]);
            }
            c.all_int.push(c.int[start..].iter().all(|&x| x));
            c.no_int.push(!c.int[start..].iter().any(|&x| x));
        }
        c
    }

    /// Indices of `len` entries of column `a`, from row `from`.
    fn range(&self, a: usize, from: usize, len: usize) -> std::ops::Range<usize> {
        a * self.n + from..a * self.n + from + len
    }
}

/// Where one output's sum stands after its int phase.
enum Start {
    /// Every product was an int: the finished `float(sum) / len`.
    Done(f64),
    /// The running float sum (after the first float product) and the next term index.
    Float(f64, usize),
}

/// Int phase of `sum(m[p][a] * m[p + dist][b] for p in range(len - dist))`: ints add exactly
/// until the first float product `x`, which gives `float(int_sum) + x`.
fn start(c: &Cols, a: usize, b: usize, dist: usize) -> Start {
    let n = c.n - dist;
    let (rx, ry) = (c.range(a, 0, n), c.range(b, dist, n));
    let mut acc = 0i64;
    let mut p = 0;
    if !(c.no_int[a] || c.no_int[b]) {
        let (xi, yi) = (&c.i[rx.clone()], &c.i[ry.clone()]);
        if c.all_int[a] && c.all_int[b] {
            let s: i64 = xi.iter().zip(yi).map(|(x, y)| x * y).sum();
            return Start::Done(s as f64 / n as f64);
        }
        let (xb, yb) = (&c.int[rx.clone()], &c.int[ry.clone()]);
        while p < n && xb[p] & yb[p] {
            acc += xi[p] * yi[p];
            p += 1;
        }
        if p == n {
            return Start::Done(acc as f64 / n as f64);
        }
    }
    Start::Float(acc as f64 + c.f[rx.start + p] * c.f[ry.start + p], p + 1)
}

/// Float phase, one term: a float product adds with Neumaier compensation (when `COMP`),
/// an int product adds `float(product)` (exact here) and no compensation, like CPython.
#[inline(always)]
fn term<const COMP: bool>(f: &mut f64, comp: &mut f64, x: f64, int: bool) {
    let s = *f + x;
    if COMP {
        // Bit masks instead of `if`s: the comparison is data-dependent and unpredictable.
        // Adding +0.0 for an int product only flips the sign of a zero `comp`, which is
        // never used (CPython adds `comp` only when it is nonzero).
        let e1 = (*f - s) + x;
        let e2 = (x - s) + *f;
        let big = ((f.abs() >= x.abs()) as u64).wrapping_neg();
        let keep = (!int as u64).wrapping_neg();
        let e = (e1.to_bits() & big) | (e2.to_bits() & !big);
        *comp += f64::from_bits(e & keep);
    }
    *f = s;
}

#[inline(always)]
fn finish(f: f64, comp: f64, n: usize) -> f64 {
    let f = if comp != 0.0 && comp.is_finite() { f + comp } else { f };
    f / n as f64
}

/// One output, scalar: terms `p..n` of lag `dist` from the running sum `f`.
fn rest<const COMP: bool>(c: &Cols, a: usize, b: usize, dist: usize, mut f: f64, mut comp: f64, p: usize) -> f64 {
    let n = c.n - dist;
    let (rx, ry) = (c.range(a, p, n - p), c.range(b, dist + p, n - p));
    let (xf, yf, xb, yb) = (&c.f[rx.clone()], &c.f[ry.clone()], &c.int[rx], &c.int[ry]);
    for q in 0..xf.len() {
        term::<COMP>(&mut f, &mut comp, xf[q] * yf[q], xb[q] & yb[q]);
    }
    finish(f, comp, n)
}

const LANES: usize = 4;

/// `res[dist] = sum(m[p][a] * m[p + dist][b] for p in range(len - dist)) / float(len - dist)`
/// for every `dist < res.len()`, with CPython `sum()` arithmetic (checked against
/// [`br_core::PySum`] in the tests). Four lags run in lockstep so that their independent
/// dependency chains overlap; each sum still adds its terms in upstream's order.
fn pair<const COMP: bool>(c: &Cols, a: usize, b: usize, res: &mut [f64]) {
    let mut d0 = 0;
    while d0 < res.len() {
        let k = LANES.min(res.len() - d0);
        let mut lanes = [(0usize, 0.0f64, 0usize); LANES]; // (dist, f, p)
        let mut live = 0;
        for dist in d0..d0 + k {
            match start(c, a, b, dist) {
                Start::Done(v) => res[dist] = v,
                Start::Float(f, p) => {
                    lanes[live] = (dist, f, p);
                    live += 1;
                }
            }
        }
        if live == LANES {
            let m = lanes.iter().map(|&(d, _, p)| c.n - d - p).min().unwrap();
            let xs: [&[f64]; LANES] = std::array::from_fn(|j| &c.f[c.range(a, lanes[j].2, m)]);
            let ys: [&[f64]; LANES] = std::array::from_fn(|j| &c.f[c.range(b, lanes[j].0 + lanes[j].2, m)]);
            let xb: [&[bool]; LANES] = std::array::from_fn(|j| &c.int[c.range(a, lanes[j].2, m)]);
            let yb: [&[bool]; LANES] = std::array::from_fn(|j| &c.int[c.range(b, lanes[j].0 + lanes[j].2, m)]);
            let mut f: [f64; LANES] = std::array::from_fn(|j| lanes[j].1);
            let mut comp = [0.0f64; LANES];
            for q in 0..m {
                for j in 0..LANES {
                    term::<COMP>(&mut f[j], &mut comp[j], xs[j][q] * ys[j][q], xb[j][q] & yb[j][q]);
                }
            }
            for j in 0..LANES {
                let (dist, _, p) = lanes[j];
                res[dist] = rest::<COMP>(c, a, b, dist, f[j], comp[j], p + m);
            }
        } else {
            for &(dist, f, p) in &lanes[..live] {
                res[dist] = rest::<COMP>(c, a, b, dist, f, 0.0, p);
            }
        }
        d0 += k;
    }
}

#[cfg(test)]
fn lagged(c: &Cols, a: usize, b: usize, dist: usize, compensated: bool) -> f64 {
    let mut res = vec![0.0; dist + 1];
    if compensated {
        pair::<true>(c, a, b, &mut res);
    } else {
        pair::<false>(c, a, b, &mut res);
    }
    res[dist]
}

fn pair_dyn(c: &Cols, a: usize, b: usize, compensated: bool, res: &mut [f64]) {
    if compensated {
        pair::<true>(c, a, b, res)
    } else {
        pair::<false>(c, a, b, res)
    }
}

/// `_one_autocorr(seq, window, scale)`: for `dist` in `0..window`, for `val` in `0..dim`,
/// `sum(m[p][val] * m[p + dist][val]) / (len - dist)`. `seq` holds row indices into the
/// rows of `t`; requires `window <= seq.len()`.
pub fn autocorr(seq: &[u32], t: &Table, window: usize, compensated: bool, out: &mut [f64]) {
    let dim = t.dim;
    assert!(window <= seq.len() && out.len() == window * dim);
    let c = Cols::new(seq, t);
    let mut res = vec![0.0; window];
    for val in 0..dim {
        pair_dyn(&c, val, val, compensated, &mut res);
        for (dist, &v) in res.iter().enumerate() {
            out[dist * dim + val] = v;
        }
    }
}

/// `_one_crosscorr(seq, window, scale)`: for `val` in `0..dim`, for `cc` with `val + cc < dim`,
/// for `dist` in `0..window`, `sum(m[p][val] * m[p + dist][val + cc]) / (len - dist)`.
pub fn crosscorr(seq: &[u32], t: &Table, window: usize, compensated: bool, out: &mut [f64]) {
    let dim = t.dim;
    assert!(window <= seq.len() && out.len() == crosscorr_len(dim, window));
    let c = Cols::new(seq, t);
    let mut k = 0;
    for val in 0..dim {
        for cc in 0..dim - val {
            pair_dyn(&c, val, val + cc, compensated, &mut out[k..k + window]);
            k += window;
        }
    }
}

/// Helical-wheel order of the 18 positions in `_one_arc`.
const ORDER: [usize; 18] = [0, 11, 4, 15, 8, 1, 12, 5, 16, 9, 2, 13, 6, 17, 10, 3, 14, 7];

/// `_one_arc(seq, modality, scale)` for one feature column of one 18-residue window.
/// `col[n]` is `ordered[n, m]` (2 for the padding of short sequences). `None` where upstream
/// raises (`all_arcs[0]` on an empty list: no 0 anywhere and an arc other than 360).
fn window_arc(col: &[f64; 18]) -> Option<i64> {
    let at = |n: usize| col[n % 18]; // `n - 1` and `n - 2` wrap like NumPy's negative indices
    // `all_arcs` is never materialised: only its first entry and the max of the rest matter.
    let mut first: Option<i64> = None;
    let mut rest_max = i64::MIN;
    let mut arc = 0i64;
    for n in 0..18 {
        let v = col[n];
        if v == 0.0 {
            match first {
                None => first = Some(arc),
                Some(_) => rest_max = rest_max.max(arc),
            }
            arc = 0;
        } else if v == 1.0 {
            arc += 20;
        } else if v == 2.0 {
            if at(n + 17) == 1.0 {
                arc += 10;
            } else if at(n + 17) == 0.0 {
            } else if at(n + 16) == 1.0 {
                arc += 10;
            }
            if n == 17 {
                if at(0) == 1.0 {
                    arc += 10;
                }
            } else if at(n + 1) == 1.0 {
                arc += 10;
            } else if at(n + 1) == 0.0 {
            } else if n == 16 {
                if at(0) == 1.0 {
                    arc += 10;
                }
            } else if at(n + 2) == 1.0 {
                arc += 10;
            }
        }
    }
    // all_arcs = [first, rest..., arc]; unless arc == 360 the last is folded into the first.
    if arc == 360 {
        Some(first.map_or(arc, |f| f.max(rest_max).max(arc)))
    } else {
        Some((first? + arc).max(rest_max))
    }
}

/// `_one_arc(seq, modality, scale)` before the final reduction: one row of `dim` arcs per
/// window (`len - 17` windows of 18 residues, or one padded window for shorter sequences).
/// `rows` is the sequence translated through the scale, row-major `len × dim`.
/// `None` where upstream raises.
pub fn arcs(rows: &[f64], dim: usize, out: &mut Vec<i64>) -> Option<usize> {
    let len = rows.len() / dim.max(1);
    if dim == 0 || len == 0 {
        return None;
    }
    let (window, windows) = if len > 18 { (18, len - 17) } else { (len, 1) };
    let mut col = [2.0f64; 18];
    for j in 0..windows {
        for m in 0..dim {
            for (c, &pos) in col.iter_mut().zip(&ORDER) {
                *c = if pos < window { rows[(j + pos) * dim + m] } else { 2.0 };
            }
            out.push(window_arc(&col)?);
        }
    }
    Some(windows)
}

/// Residue counts used by modlAMP's `_charge`: K, R, H, D, E, C, Y.
pub type ChargeCounts = [f64; 7];

/// `_charge(seq, ph, amide)` before its final `round(..., 3)`: Bjellqvist-style net charge
/// with modlAMP's CRC pKa values, summed in upstream's dict order.
pub fn raw_charge(n: &ChargeCounts, ph: f64, amide: bool) -> f64 {
    // A run-time base keeps `pow(10, x)` a call to the platform's `pow`, as in CPython.
    let ten = std::hint::black_box(10.0f64);
    let [k, r, h, d, e, c, y] = *n;
    let mut pos = 0.0;
    for (count, pk) in [(1.0, 9.38), (k, 10.67), (r, 12.10), (h, 6.04)] {
        let cr = ten.powf(pk - ph);
        pos += count * (cr / (cr + 1.0));
    }
    let mut neg = 0.0;
    for (count, pk) in [(1.0, if amide { 15.0 } else { 2.15 }), (d, 3.71), (e, 4.15), (c, 8.14), (y, 10.10)] {
        let cr = ten.powf(ph - pk);
        neg += count * (cr / (cr + 1.0));
    }
    pos - neg
}

/// `GlobalDescriptor.isoelectric_point` for one sequence: upstream's bracketing and bisection,
/// which only look at the sign of `round(charge, 3)`. That sign is `+` for `charge >= half`,
/// `-` for `charge <= -half` and zero otherwise, where `half` is the smallest double that rounds
/// to 0.001 (the caller checks it against Python's `round`). `None` if the pH would leave the
/// range where `10 ** x` stays finite (upstream raises `OverflowError` there).
pub fn isoelectric_point(n: &ChargeCounts, amide: bool, half: f64) -> Option<f64> {
    let sign = |ph: f64| -> Option<f64> {
        if ph.abs() > 250.0 {
            return None;
        }
        let c = raw_charge(n, ph, amide);
        Some(if c >= half { 1.0 } else if c <= -half { -1.0 } else { 0.0 })
    };
    let (mut ph1, mut ph2) = (0.0f64, 14.0f64);
    let mut ph = 7.0f64;
    let mut charge = sign(ph)?;
    if charge > 0.0 {
        ph1 = ph;
        let mut charge1 = charge;
        while charge1 > 0.0 {
            ph = ph1 + 1.0;
            charge = sign(ph)?;
            if charge > 0.0 {
                ph1 = ph;
                charge1 = charge;
            } else {
                ph2 = ph;
                break;
            }
        }
    } else {
        ph2 = ph;
        let mut charge2 = charge;
        while charge2 < 0.0 {
            ph = ph2 - 1.0;
            charge = sign(ph)?;
            if charge < 0.0 {
                ph2 = ph;
                charge2 = charge;
            } else {
                ph1 = ph;
                break;
            }
        }
    }
    while ph2 - ph1 > 0.0001 && charge != 0.0 {
        ph = (ph1 + ph2) / 2.0;
        charge = sign(ph)?;
        if charge > 0.0 {
            ph1 = ph;
        } else {
            ph2 = ph;
        }
    }
    Some(ph)
}

#[cfg(test)]
mod tests {
    use super::*;
    use br_core::PySum;
    use Num::{Float as F, Int as I};

    fn reference(seq: &[u32], v: &[Num], dim: usize, a: usize, b: usize, dist: usize, comp: bool) -> f64 {
        let n = seq.len() - dist;
        let mut s = PySum::new(comp);
        for p in 0..n {
            s.add(v[seq[p] as usize * dim + a].times(v[seq[p + dist] as usize * dim + b]));
        }
        s.finish().as_f64() / n as f64
    }

    #[test]
    fn small() {
        // Two residues, dim 2: rows [1, 0.5] and [2, 0.25].
        let t = Table::new(&[I(1), F(0.5), I(2), F(0.25)], 2);
        let seq = [0, 1, 1];
        let mut a = vec![0.0; 4];
        autocorr(&seq, &t, 2, true, &mut a);
        assert_eq!(a, vec![9.0 / 3.0, (0.25 + 0.0625 + 0.0625) / 3.0, 6.0 / 2.0, (0.125 + 0.0625) / 2.0]);
        let mut c = vec![0.0; crosscorr_len(2, 1)];
        crosscorr(&seq, &t, 1, true, &mut c);
        assert_eq!(c, vec![9.0 / 3.0, (0.5 + 0.5 + 0.5) / 3.0, (0.25 + 0.0625 + 0.0625) / 3.0]);
    }

    #[test]
    fn branchless_matches_py_sum() {
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let rare = [1e16, -1e16, 1e-17, 0.1, 3.0, -0.0, 1e300, f64::INFINITY];
        for _ in 0..3000 {
            let (rows, dim) = (1 + next() as usize % 6, 1 + next() as usize % 4);
            let vals: Vec<Num> = (0..rows * dim)
                .map(|_| match next() % 4 {
                    0 => I((next() % 2001) as i64 - 1000),
                    1 => I((next() % 5) as i64 - 2),
                    2 => F(rare[next() as usize % rare.len()]),
                    _ => F((next() >> 11) as f64 / (1u64 << 53) as f64 * 200.0 - 100.0),
                })
                .collect();
            let t = Table::new(&vals, dim);
            let len = 1 + next() as usize % 40;
            let seq: Vec<u32> = (0..len).map(|_| (next() % rows as u64) as u32).collect();
            let c = Cols::new(&seq, &t);
            for comp in [true, false] {
                for dist in 0..len {
                    for a in 0..dim {
                        for b in 0..dim {
                            let want = reference(&seq, &vals, dim, a, b, dist, comp);
                            let got = lagged(&c, a, b, dist, comp);
                            assert_eq!(want.to_bits(), got.to_bits());
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn arc_examples() {
        // modlAMP's docstring: PeptideDescriptor("KLLKLLKKLLKLLK", "peparc").calculate_arc()
        // gives [[200, 160, 160, 0, 0]]; peparc K = [0, 1, 1, 0, 0], L = [1, 0, 0, 0, 0].
        let (k, l) = ([0.0, 1.0, 1.0, 0.0, 0.0], [1.0, 0.0, 0.0, 0.0, 0.0]);
        let rows: Vec<f64> = "KLLKLLKKLLKLLK".chars().flat_map(|c| if c == 'K' { k } else { l }).collect();
        let mut out = vec![];
        assert_eq!(arcs(&rows, 5, &mut out), Some(1));
        assert_eq!(out, vec![200, 160, 160, 0, 0]);
        // all ones: one arc of 360; all twos with a one: no zero and arc != 360 -> upstream raises
        assert_eq!(window_arc(&[1.0; 18]), Some(360));
        let mut c = [2.0; 18];
        c[3] = 1.0;
        assert_eq!(window_arc(&c), None);
    }
}

//! Branch plan of SciPy's two-sided Fisher exact test for 2×2 tables
//! (`scipy.stats.fisher_exact` and `_binary_search_for_binom_tst`, SciPy 1.11–1.18,
//! © 2001–2002 Enthought, Inc., 2003 SciPy Developers, BSD-3-Clause).
//!
//! For a table `[[a, b], [c, d]]` SciPy evaluates the hypergeometric pmf (Boost) at the observed
//! cell `a`, at the mode, at one end of the support, and at every probe of a binary search on the
//! other side of the mode, and only then the one or two tail sums that make up the p-value. Every
//! pmf value other than the one at `a` is used only in a comparison with `pmf(a) · (1 + 1e-14)`.
//!
//! This crate decides those comparisons from `ln pmf(x) − ln pmf(a)`, the sum of the logarithms
//! of the exact term ratios `pmf(k+1)/pmf(k) = (n1−k)(n−k) / ((k+1)(n2−n+k+1))`, together with a
//! running bound on its rounding error. A comparison is trusted only when the log ratio is
//! further from zero than [`MARGIN`] plus twice that bound; Boost's pmf agrees with the exact
//! ratio to about 1e-10 in the log, a thousand times inside the margin. Anything closer, and any
//! table whose `pmf(a)` is below [`MIN_PEXACT`] or requires a long ladder, is reported as
//! undecided and goes to SciPy itself.
//!
//! The result is which branch SciPy takes and, where it searches, the index it finds, so the
//! caller evaluates only the tail sums with SciPy's own functions and gets SciPy's bits.

use rayon::prelude::*;

/// Smallest log-ratio distance from the decision threshold that is trusted.
pub const MARGIN: f64 = 1e-7;
/// Tables whose observed pmf is smaller than this are left to SciPy (underflow territory).
pub const MIN_PEXACT: f64 = 1e-290;
/// Largest grand total accepted: products of two margins stay exact in an `f64`.
pub const MAX_TOTAL: i64 = 1 << 26;
// Bound each worker's allocation and recurrence work independently of the grand total.
const MAX_LADDER_STEPS: i64 = 1 << 16;

/// What SciPy's two-sided branch does with one table.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Plan {
    /// Not decided here: ask SciPy.
    Undecided,
    /// `pexact` equals `pmode` to 1e-14: p-value is the float `1.0`.
    One,
    /// `a < mode` and `pmf(n) > pexact·γ`: p-value is `cdf(a)`.
    Lower,
    /// `a < mode`: p-value is `min(cdf(a) + sf(guess), 1.0)`.
    LowerPlusSf(i64),
    /// `a > mode` and `pmf(0) > pexact·γ`: p-value is `sf(a − 1)`.
    Upper,
    /// `a > mode`: p-value is `min(sf(a − 1) + cdf(guess), 1.0)`.
    UpperPlusCdf(i64),
}

impl Plan {
    /// `(code, guess)` with codes 0–5 in declaration order; `guess` is 0 unless searched.
    pub fn encode(self) -> (u8, i64) {
        match self {
            Plan::Undecided => (0, 0),
            Plan::One => (1, 0),
            Plan::Lower => (2, 0),
            Plan::LowerPlusSf(g) => (3, g),
            Plan::Upper => (4, 0),
            Plan::UpperPlusCdf(g) => (5, g),
        }
    }
}

/// `pmf(x)` compared with `pexact · (1 + 1e-14)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Cmp {
    Less,
    Greater,
    Unknown,
}

const U: f64 = f64::EPSILON; // 2⁻⁵², a generous unit roundoff for every step below

/// `ln pmf(x) − ln pmf(a)` for `x` from `a` towards `end` (inclusive, inside the support), with
/// a bound on the accumulated rounding error of each entry.
struct Ladder {
    start: i64,
    step: i64,
    r: Vec<f64>,
    err: Vec<f64>,
}

impl Ladder {
    fn new(a: i64, end: i64, n1: i64, n2: i64, n: i64) -> Ladder {
        let step = if end >= a { 1 } else { -1 };
        let len = ((end - a).abs() + 1) as usize;
        let (mut r, mut err) = (Vec::with_capacity(len), Vec::with_capacity(len));
        let (mut s, mut e) = (0.0f64, 0.0f64);
        r.push(s);
        err.push(e);
        let mut x = a;
        while x != end {
            // term for the move x → x + step: ln(pmf(k+1)/pmf(k)) with k = min(x, x + step)
            let k = if step > 0 { x } else { x - 1 };
            let num = ((n1 - k) * (n - k)) as f64; // exact: < 2⁵² by MAX_TOTAL
            let den = ((k + 1) * (n2 - n + k + 1)) as f64;
            let t = (num / den).ln();
            s += if step > 0 { t } else { -t };
            e += U * (1.0 + t.abs()) + U * s.abs();
            x += step;
            r.push(s);
            err.push(e);
        }
        Ladder { start: a, step, r, err }
    }

    /// Compare `pmf(x)` with `pexact · γ`, where `x` lies between `a` and the ladder's end, or
    /// outside the support (`pmf = 0`).
    fn cmp(&self, x: i64, lo_s: i64, hi_s: i64) -> Cmp {
        if x < lo_s || x > hi_s {
            return Cmp::Less; // pmf is exactly 0 there and pexact·γ > 0
        }
        let j = (x - self.start) * self.step;
        debug_assert!(j >= 0 && (j as usize) < self.r.len());
        let (r, e) = (self.r[j as usize], self.err[j as usize]);
        let m = MARGIN + 2.0 * e;
        if r < -m {
            Cmp::Less
        } else if r > m {
            Cmp::Greater
        } else {
            Cmp::Unknown
        }
    }
}

/// SciPy's `_binary_search_for_binom_tst(a, d, lo, hi)` for one element, where `less(x)` says
/// whether `a(x) < d` (`Some(true)`), `a(x) > d` (`Some(false)`), or is not decided (`None`).
/// `a(x) == d` is never decided here, so the equality branch cannot be taken.
fn search(mut lo: i64, mut hi: i64, less: impl Fn(i64) -> Option<bool>) -> Option<i64> {
    while lo < hi {
        let mid = lo + (hi - lo) / 2; // hi − lo > 0, so `/` is NumPy's floor division
        if less(mid)? {
            lo = mid + 1;
        } else {
            hi = mid - 1;
        }
    }
    // `xp.where(a(lo) <= d, lo, lo - 1)`
    Some(if less(lo)? { lo } else { lo - 1 })
}

/// SciPy's `mode = int((n + 1) * (n1 + 1) / (n1 + n2 + 2))` (int64 products, float64 division).
pub fn mode(n: i64, n1: i64, n2: i64) -> i64 {
    (((n + 1) * (n1 + 1)) as f64 / (n1 + n2 + 2) as f64) as i64
}

/// Plan for the table `[[a, b], [c, d]]`, all cells `>= 0`, every row and column sum `> 0`, the
/// grand total at most [`MAX_TOTAL`], and `pexact = hypergeom.pmf(a, a+b+c+d, a+b, a+c)` as SciPy
/// computes it.
pub fn plan(a: i64, b: i64, c: i64, d: i64, pexact: f64) -> Plan {
    if [a, b, c, d].iter().any(|v| !(0..=MAX_TOTAL).contains(v))
        || !(MIN_PEXACT..=1.0).contains(&pexact)
    {
        return Plan::Undecided;
    }
    let (n1, n2, n) = (a + b, c + d, a + c);
    if n1 == 0 || n2 == 0 || n == 0 || b + d == 0 || n1 + n2 > MAX_TOTAL {
        return Plan::Undecided;
    }
    let (lo_s, hi_s) = ((n - n2).max(0), n1.min(n));
    let mode = mode(n, n1, n2);
    if a == mode {
        // pmode is the same Boost call as pexact: |pexact − pmode| / max = 0 <= 1e-14
        return Plan::One;
    }
    if a < mode {
        // need the support from a up to min(n, hi_s) (mode and the search range [mode, n])
        if hi_s - a > MAX_LADDER_STEPS {
            return Plan::Undecided;
        }
        let lad = Ladder::new(a, hi_s, n1, n2, n);
        if lad.cmp(mode, lo_s, hi_s) == Cmp::Unknown {
            return Plan::Undecided; // pmode might equal pexact to 1e-14
        }
        match lad.cmp(n, lo_s, hi_s) {
            Cmp::Greater => return Plan::Lower,
            Cmp::Unknown => return Plan::Undecided,
            Cmp::Less => {}
        }
        // a(x) = −pmf(x), d = −pexact·γ: a(x) < d ⇔ pmf(x) > pexact·γ
        let less = |x| match lad.cmp(x, lo_s, hi_s) {
            Cmp::Greater => Some(true),
            Cmp::Less => Some(false),
            Cmp::Unknown => None,
        };
        match search(mode, n, less) {
            Some(g) => Plan::LowerPlusSf(g),
            None => Plan::Undecided,
        }
    } else {
        if a - lo_s > MAX_LADDER_STEPS {
            return Plan::Undecided;
        }
        let lad = Ladder::new(a, lo_s, n1, n2, n);
        if lad.cmp(mode, lo_s, hi_s) == Cmp::Unknown {
            return Plan::Undecided;
        }
        match lad.cmp(0, lo_s, hi_s) {
            Cmp::Greater => return Plan::Upper,
            Cmp::Unknown => return Plan::Undecided,
            Cmp::Less => {}
        }
        let less = |x| match lad.cmp(x, lo_s, hi_s) {
            Cmp::Less => Some(true),
            Cmp::Greater => Some(false),
            Cmp::Unknown => None,
        };
        match search(0, mode, less) {
            Some(g) => Plan::UpperPlusCdf(g),
            None => Plan::Undecided,
        }
    }
}

/// [`plan`] for many tables (`tables` holds `a, b, c, d` per table), encoded as codes and guesses.
pub fn plan_many(tables: &[i64], pexact: &[f64], codes: &mut [u8], guesses: &mut [i64], parallel: bool) {
    let one = |(t, (&p, (code, guess))): (&[i64], (&f64, (&mut u8, &mut i64)))| {
        let (c, g) = plan(t[0], t[1], t[2], t[3], p).encode();
        *code = c;
        *guess = g;
    };
    let it = tables.chunks_exact(4).zip(pexact.iter().zip(codes.iter_mut().zip(guesses.iter_mut())));
    if parallel && pexact.len() >= 256 {
        tables
            .par_chunks_exact(4)
            .zip(pexact.par_iter().zip(codes.par_iter_mut().zip(guesses.par_iter_mut())))
            .with_min_len(64)
            .for_each(one);
    } else {
        it.for_each(one);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Exact hypergeometric pmf by direct products, for small tables.
    fn pmf(x: i64, n1: i64, n2: i64, n: i64) -> f64 {
        fn ln_choose(n: i64, k: i64) -> f64 {
            (1..=k).map(|i| ((n - k + i) as f64 / i as f64).ln()).sum()
        }
        if x < (n - n2).max(0) || x > n1.min(n) {
            return 0.0;
        }
        (ln_choose(n1, x) + ln_choose(n2, n - x) - ln_choose(n1 + n2, n)).exp()
    }

    /// SciPy's two-sided branch with a plain pmf (decisions only; ties are not exercised).
    fn reference(a: i64, b: i64, c: i64, d: i64) -> Plan {
        let (n1, n2, n) = (a + b, c + d, a + c);
        let f = |x| pmf(x, n1, n2, n);
        let pexact = f(a);
        let g = pexact * (1.0 + 1e-14);
        let m = mode(n, n1, n2);
        if (pexact - f(m)).abs() / pexact.max(f(m)) <= 1e-14 {
            return Plan::One;
        }
        let bs = |mut lo: i64, mut hi: i64, av: &dyn Fn(i64) -> f64, dv: f64| {
            while lo < hi {
                let mid = lo + (hi - lo) / 2;
                let v = av(mid);
                if v < dv {
                    lo = mid + 1
                } else if v > dv {
                    hi = mid - 1
                } else {
                    lo = mid;
                    hi = mid
                }
            }
            if av(lo) <= dv { lo } else { lo - 1 }
        };
        if a < m {
            if f(n) > g {
                return Plan::Lower;
            }
            Plan::LowerPlusSf(bs(m, n, &|x| -f(x), -pexact * (1.0 + 1e-14)))
        } else {
            if f(0) > g {
                return Plan::Upper;
            }
            Plan::UpperPlusCdf(bs(0, m, &f, g))
        }
    }

    #[test]
    fn matches_reference_on_small_tables() {
        let (mut decided, mut total) = (0, 0);
        for a in 0..14 {
            for b in 0..14 {
                for c in 0..14 {
                    for d in 0..9 {
                        if a + b == 0 || c + d == 0 || a + c == 0 || b + d == 0 {
                            continue;
                        }
                        let n1 = a + b;
                        let p = pmf(a, n1, c + d, a + c);
                        let got = plan(a, b, c, d, p);
                        total += 1;
                        if got != Plan::Undecided {
                            decided += 1;
                            assert_eq!(got, reference(a, b, c, d), "{a} {b} {c} {d}");
                        }
                    }
                }
            }
        }
        assert!(decided * 10 > total * 8, "{decided} of {total}");
    }

    #[test]
    fn mode_matches_numpy() {
        // int((n + 1) * (n1 + 1) / (n1 + n2 + 2)) evaluated by CPython/NumPy
        assert_eq!(mode(10, 9, 7), 6);
        assert_eq!(mode(400, 400, 19600), 8);
        assert_eq!(mode(1, 1, 1), 1);
    }

    #[test]
    fn rejects_out_of_range() {
        assert_eq!(plan(0, 0, 1, 5, 1.0), Plan::Undecided);
        assert_eq!(plan(1, 2, 3, 4, 0.0), Plan::Undecided);
        assert_eq!(plan(1, 2, 3, 4, f64::NAN), Plan::Undecided);
        assert_eq!(plan(1, 2, 3, MAX_TOTAL, 0.5), Plan::Undecided);
        assert_eq!(plan(i64::MAX, 2, 3, 4, 0.5), Plan::Undecided);
        assert_eq!(plan(i64::MIN, -2, 3, 4, 0.5), Plan::Undecided);
        assert_eq!(plan(1, 2, 3, 4, 2.0), Plan::Undecided);
    }

    #[test]
    fn leaves_long_ladders_to_scipy() {
        assert_eq!(plan(500_000, 500_001, 500_001, 500_000, 0.001), Plan::Undecided);
        assert_eq!(plan(500_001, 500_000, 500_000, 500_001, 0.001), Plan::One);
        assert_eq!(plan(500_002, 500_000, 500_000, 500_002, 0.001), Plan::Undecided);
    }
}

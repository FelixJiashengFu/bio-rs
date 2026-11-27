//! Shared numerics for bio-rs.

/// CPython `sum()` of floats starting from the integer 0: Neumaier-compensated on
/// CPython >= 3.12 (`compensated = true`), plain left-to-right addition before.
/// (Algorithm from CPython's `builtin_sum_impl`, © Python Software Foundation, PSF-2.0.)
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

/// A Python number as CPython's `sum()` sees it: an exact `int` or a `float`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Num {
    Int(i64),
    Float(f64),
}

impl Num {
    /// `float(x)`, correctly rounded like `PyLong_AsDouble`.
    #[inline]
    pub fn as_f64(self) -> f64 {
        match self {
            Num::Int(i) => i as f64,
            Num::Float(f) => f,
        }
    }

    /// `a * b`: exact for two ints, otherwise `float(a) * float(b)`.
    /// The caller keeps int products inside `i64`.
    #[inline]
    pub fn times(self, b: Num) -> Num {
        match (self, b) {
            (Num::Int(x), Num::Int(y)) => Num::Int(x * y),
            _ => Num::Float(self.as_f64() * b.as_f64()),
        }
    }
}

/// CPython's `sum()` from the start value 0 over exact ints and floats (`builtin_sum_impl`,
/// © Python Software Foundation, PSF-2.0): ints accumulate exactly until the first float `x`,
/// which gives `float(int_sum) + x`; after that floats are added with Neumaier compensation
/// (CPython >= 3.12, `compensated = true`) and ints as `(double)value` without compensation.
/// The caller keeps every partial int sum inside `i64` (CPython's C-long fast path).
#[derive(Clone, Copy, Debug)]
pub struct PySum {
    i: i64,
    f: f64,
    c: f64,
    floating: bool,
    compensated: bool,
}

impl PySum {
    #[inline]
    pub fn new(compensated: bool) -> Self {
        PySum { i: 0, f: 0.0, c: 0.0, floating: false, compensated }
    }

    #[inline]
    pub fn add(&mut self, x: Num) {
        match x {
            Num::Int(v) => {
                if self.floating {
                    self.f += v as f64;
                } else {
                    self.i += v;
                }
            }
            Num::Float(x) => {
                if !self.floating {
                    self.floating = true;
                    self.f = self.i as f64 + x;
                    return;
                }
                let t = self.f + x;
                if self.compensated {
                    if self.f.abs() >= x.abs() {
                        self.c += (self.f - t) + x;
                    } else {
                        self.c += (x - t) + self.f;
                    }
                }
                self.f = t;
            }
        }
    }

    #[inline]
    pub fn finish(self) -> Num {
        if !self.floating {
            return Num::Int(self.i);
        }
        let mut f = self.f;
        if self.c != 0.0 && self.c.is_finite() {
            f += self.c;
        }
        Num::Float(f)
    }
}

/// `numpy.sum` of a contiguous float64 array: `0.0 +` NumPy's pairwise summation
/// (`pairwise_sum` in numpy/_core/src/umath/loops_utils.h.src, © NumPy Developers,
/// BSD-3-Clause): plain loop below 8 values, 8 accumulators up to 128, halves above.
pub fn numpy_sum(a: &[f64]) -> f64 {
    0.0 + pairwise(a)
}

fn pairwise(a: &[f64]) -> f64 {
    let n = a.len();
    if n < 8 {
        let mut res = 0.0;
        for &x in a {
            res += x;
        }
        res
    } else if n <= 128 {
        let mut r = [a[0], a[1], a[2], a[3], a[4], a[5], a[6], a[7]];
        let mut i = 8;
        while i < n - n % 8 {
            for (j, rj) in r.iter_mut().enumerate() {
                *rj += a[i + j];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        while i < n {
            res += a[i];
            i += 1;
        }
        res
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        pairwise(&a[..n2]) + pairwise(&a[n2..])
    }
}

/// For each row `t` of the row-major `k × m` table `luts`:
/// `numpy.sum(luts[t][codes]) / divisor`. Every code must be `< m`.
pub fn table_means(codes: &[u8], luts: &[f64], m: usize, divisor: f64) -> Vec<f64> {
    let mut buf = vec![0.0; codes.len()];
    luts.chunks_exact(m)
        .map(|lut| {
            for (b, &c) in buf.iter_mut().zip(codes) {
                *b = lut[c as usize];
            }
            numpy_sum(&buf) / divisor
        })
        .collect()
}

/// For each lag `k`: `sum(table[codes[i]][codes[i + k]] for i in range(len - k)) / (len - k)`,
/// summed like CPython's `sum()`. `table` is row-major `m × m`; every code must be `< m` and
/// every lag in `1..len`.
pub fn lag_means(codes: &[u8], table: &[f64], m: usize, lags: &[usize], compensated: bool) -> Vec<f64> {
    let n = codes.len();
    lags.iter()
        .map(|&k| {
            let it = (0..n - k).map(|i| table[codes[i] as usize * m + codes[i + k] as usize]);
            py_sum(it, compensated) / ((n - k) as f64)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn neumaier() {
        assert_eq!(py_sum([1e100, 1.0, -1e100], true), 1.0);
        assert_eq!(py_sum([1e100, 1.0, -1e100], false), 0.0);
        assert_eq!(py_sum([], true), 0.0);
    }

    fn mixed(xs: &[Num]) -> Num {
        let mut s = PySum::new(true);
        xs.iter().for_each(|&x| s.add(x));
        s.finish()
    }

    #[test]
    fn mixed_sum() {
        use Num::{Float as F, Int as I};
        // Values checked against CPython 3.13 `sum()`.
        assert_eq!(mixed(&[F(1e16), I(1), I(1), I(1), I(1)]), F(1e16));
        assert_eq!(mixed(&[F(1e16), F(1.0), F(1.0), F(1.0), F(1.0)]), F(1.0000000000000004e16));
        assert_eq!(mixed(&[I(1), F(1e16), I(1), I(1), I(1)]), F(1e16));
        assert_eq!(mixed(&[I(1 << 60), F(1.5)]), F(1.152921504606847e18));
        assert_eq!(mixed(&[I(2), I(3)]), I(5));
        assert_eq!(mixed(&[]), I(0));
    }

    #[test]
    fn lags() {
        let t = [0.0, 1.0, 2.0, 3.0];
        assert_eq!(lag_means(&[0, 1, 1, 0], &t, 2, &[1, 2], true), vec![(1.0 + 3.0 + 2.0) / 3.0, (1.0 + 2.0) / 2.0]);
    }
}

/// Whether `c` is whitespace for Python's `str.isspace()` / `str.strip()`.
pub fn py_isspace(c: char) -> bool {
    matches!(c, ' ' | '\t' | '\n' | '\r' | '\x0b' | '\x0c' | '\x1c'..='\x1f' | '\u{85}' | '\u{a0}'
        | '\u{1680}' | '\u{2000}'..='\u{200a}' | '\u{2028}' | '\u{2029}' | '\u{202f}' | '\u{205f}' | '\u{3000}')
}

/// Python's `str.strip()` with no arguments.
pub fn py_strip(s: &str) -> &str {
    s.trim_matches(py_isspace)
}

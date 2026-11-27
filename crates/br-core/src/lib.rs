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

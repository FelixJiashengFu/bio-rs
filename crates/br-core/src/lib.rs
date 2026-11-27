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

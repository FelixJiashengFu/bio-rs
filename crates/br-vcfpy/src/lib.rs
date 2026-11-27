//! Helpers for porting vcfpy 0.14's per-sample call parsing (`RecordParser._handle_calls`,
//! `parse_field_value`, `convert_field_value`, `Call._genotype_updated`;
//! vcfpy © Manuel Holtgrewe and contributors, MIT).
//!
//! Only strings whose meaning is certain are converted here: plain ASCII decimal integers
//! (which Python's `int()` and Rust agree on) and plain decimal floats (both CPython's
//! `float()` and Rust's parser round correctly, so they agree bit for bit). Everything else
//! (`int(" 7")`, `float("nan")`, `"1_000"`, non-ASCII digits, ...) is left to Python.

/// `int(s)` for `^[+-]?[0-9]{1,18}$`; `None` for anything else.
pub fn simple_int(s: &str) -> Option<i64> {
    let b = s.as_bytes();
    let digits = match b.first()? {
        b'+' | b'-' => &b[1..],
        _ => b,
    };
    if digits.is_empty() || digits.len() > 18 || !digits.iter().all(u8::is_ascii_digit) {
        return None;
    }
    s.parse().ok()
}

/// `float(s)` for `^[+-]?([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][+-]?[0-9]+)?$`; `None` otherwise.
pub fn simple_float(s: &str) -> Option<f64> {
    let b = s.as_bytes();
    let mut i = 0;
    if matches!(b.first(), Some(b'+' | b'-')) {
        i += 1;
    }
    let int_start = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    let mut ndig = i - int_start;
    if i < b.len() && b[i] == b'.' {
        i += 1;
        let frac_start = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        ndig += i - frac_start;
    }
    if ndig == 0 {
        return None;
    }
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        i += 1;
        if matches!(b.get(i), Some(b'+' | b'-')) {
            i += 1;
        }
        let exp_start = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        if i == exp_start {
            return None;
        }
    }
    if i != b.len() {
        return None;
    }
    s.parse().ok()
}

/// One allele of `Call._genotype_updated`: `"."` is a no-call.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Allele {
    NoCall,
    Index(i64),
}

/// `ALLELE_DELIM.split(gt)` with `None` for `"."` and `int()` otherwise; `None` if an
/// allele is not a plain integer (Python then decides, possibly raising).
pub fn gt_alleles(gt: &str) -> Option<Vec<Allele>> {
    gt.split(['|', '/'])
        .map(|a| if a == "." { Some(Allele::NoCall) } else { simple_int(a).map(Allele::Index) })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ints_and_floats() {
        assert_eq!(simple_int("+007"), Some(7));
        assert_eq!(simple_int("-0"), Some(0));
        for s in ["", "+", "1_0", " 1", "1.0", "٣", "1234567890123456789"] {
            assert_eq!(simple_int(s), None, "{s}");
        }
        assert_eq!(simple_float("1."), Some(1.0));
        assert_eq!(simple_float(".5e-3"), Some(0.0005));
        assert_eq!(simple_float("-1E+400"), Some(f64::NEG_INFINITY));
        for s in ["", ".", "e5", "1e", "nan", "inf", "1_0.5", " 1", "0x1p3"] {
            assert_eq!(simple_float(s), None, "{s}");
        }
    }

    #[test]
    fn genotypes() {
        assert_eq!(gt_alleles("0/1"), Some(vec![Allele::Index(0), Allele::Index(1)]));
        assert_eq!(gt_alleles("./."), Some(vec![Allele::NoCall, Allele::NoCall]));
        assert_eq!(gt_alleles("1"), Some(vec![Allele::Index(1)]));
        assert_eq!(gt_alleles("0|x"), None);
        assert_eq!(gt_alleles(""), None);
    }
}

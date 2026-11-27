//! The text python-ihm's `CifWriter` produces for one row of a CIF loop
//! (© 2007-2025 the python-ihm authors, MIT).
//!
//! Python's `ihm.format._CifLoopWriter.write` turns each value into a token (`_repr`), joins the
//! tokens with single spaces and starts a new line when a token would end past column 80. A
//! string with a newline is written as a `;`-delimited text field. This crate does the same
//! character for character. Floats follow Python's `"%.3f" % x` (and `"%.3g" % x` for tiny
//! values): both are correctly rounded decimal conversions of the exact binary value, as is
//! Rust's `{:.N}`; the code below adds Python's spelling of `inf`, `nan` and exponents.

/// `"%.3f" % x` for a finite `x`; `inf`, `-inf` and `nan` as Python spells them.
pub fn fmt_fixed3(x: f64) -> String {
    if x.is_nan() {
        "nan".to_string()
    } else if x.is_infinite() {
        if x < 0.0 { "-inf" } else { "inf" }.to_string()
    } else {
        format!("{x:.3}")
    }
}

/// `"%.3g" % x` for a finite, non-zero `x` (python-ihm uses it only below 1e-3 in magnitude).
pub fn fmt_general3(x: f64) -> String {
    // Three significant digits, correctly rounded, and the decimal exponent they imply.
    let sci = format!("{x:.2e}");
    let (mantissa, exponent) = sci.split_once('e').expect("exponent form");
    let exp: i32 = exponent.parse().expect("exponent digits");
    let negative = mantissa.starts_with('-');
    let digits: String = mantissa.chars().filter(|c| c.is_ascii_digit()).collect(); // three digits
    let sign = if negative { "-" } else { "" };
    if !(-4..3).contains(&exp) {
        let mut frac = digits[1..].to_string();
        while frac.ends_with('0') {
            frac.pop();
        }
        let dot = if frac.is_empty() { "" } else { "." };
        let esign = if exp < 0 { '-' } else { '+' };
        format!("{sign}{}{dot}{frac}e{esign}{:02}", &digits[..1], exp.abs())
    } else if exp >= 0 {
        // 1.23 (exp 0), 12.3 (exp 1), 123 (exp 2)
        let int_len = exp as usize + 1;
        let mut frac = digits[int_len..].to_string();
        while frac.ends_with('0') {
            frac.pop();
        }
        let dot = if frac.is_empty() { "" } else { "." };
        format!("{sign}{}{dot}{frac}", &digits[..int_len])
    } else {
        let mut frac = format!("{}{}", "0".repeat((-exp - 1) as usize), digits);
        while frac.ends_with('0') {
            frac.pop();
        }
        format!("{sign}0.{frac}")
    }
}

/// The float branch of `CifWriter._repr`. python-ihm before 2.11 sent zero through `"%.3g"` as
/// well (`zero_as_g`), which writes `0` where later versions write `0.000`.
pub fn float_repr(x: f64, zero_as_g: bool) -> String {
    if x.abs() < 1e-3 && (x != 0.0 || zero_as_g) {
        fmt_general3(x)
    } else {
        fmt_fixed3(x)
    }
}

/// True if `CifWriter._repr` returns a string unchanged: it needs no quoting. Only python-ihm
/// 2.13 and later quote a string that starts with `]` (`close_bracket`).
pub fn is_plain_token(s: &str, close_bracket: bool) -> bool {
    !s.is_empty()
        && !s.contains(['"', '\'', ' '])
        && !s.starts_with(['_', '['])
        && !(close_bracket && s.starts_with(']'))
        && !s.starts_with("global_")
        && !matches!(s.chars().take(5).collect::<String>().as_str(), "data_" | "save_" | "loop_" | "stop_" | "?" | ".")
}

/// Builds the text of one loop row: tokens separated by one space, wrapped at `line_len`
/// (0 = never), terminated by a newline.
pub struct RowWriter {
    out: String,
    column: usize,
    line_len: usize,
}

impl RowWriter {
    pub fn new(line_len: usize) -> Self {
        RowWriter { out: String::with_capacity(160), column: 0, line_len }
    }

    /// One value already converted to its token.
    pub fn token(&mut self, text: &str) {
        let len = text.chars().count();
        if self.column > 0 {
            if self.line_len != 0 && self.column + len + 1 > self.line_len {
                self.out.push('\n');
                self.column = 0;
            } else {
                self.out.push(' ');
                self.column += 1;
            }
        }
        self.out.push_str(text);
        self.column += len;
    }

    /// A string containing a newline: a `;`-delimited text field; the next token starts at once.
    pub fn multiline(&mut self, text: &str) {
        self.out.push_str("\n;");
        self.out.push_str(text);
        if !text.ends_with('\n') {
            self.out.push('\n');
        }
        self.out.push_str(";\n");
        self.column = 0;
    }

    pub fn finish(mut self) -> String {
        self.out.push('\n');
        self.out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed() {
        assert_eq!(fmt_fixed3(1.0), "1.000");
        assert_eq!(fmt_fixed3(-0.0), "-0.000");
        assert_eq!(fmt_fixed3(0.0004), "0.000");
        assert_eq!(fmt_fixed3(-0.0004), "-0.000");
        assert_eq!(fmt_fixed3(0.0625), "0.062"); // a tie: Python rounds half to even
        assert_eq!(fmt_fixed3(0.1875), "0.188");
        assert_eq!(fmt_fixed3(2.0005), "2.001"); // 2.0005 is just above the tie in binary
        assert_eq!(fmt_fixed3(1.0005), "1.000"); // and 1.0005 just below it
        assert_eq!(fmt_fixed3(f64::NAN), "nan");
        assert_eq!(fmt_fixed3(-f64::NAN), "nan");
        assert_eq!(fmt_fixed3(f64::NEG_INFINITY), "-inf");
        assert_eq!(fmt_fixed3(1e22), "10000000000000000000000.000");
    }

    #[test]
    fn general() {
        assert_eq!(fmt_general3(1e-5), "1e-05");
        assert_eq!(fmt_general3(1.5e-5), "1.5e-05");
        assert_eq!(fmt_general3(-1.25e-7), "-1.25e-07");
        assert_eq!(fmt_general3(1.2345e-5), "1.23e-05");
        assert_eq!(fmt_general3(5e-324), "4.94e-324");
        assert_eq!(fmt_general3(1.0e-100), "1e-100");
        assert_eq!(fmt_general3(0.000123), "0.000123");
        assert_eq!(fmt_general3(0.0005), "0.0005");
        assert_eq!(fmt_general3(0.00099996), "0.001"); // rounds up to 1.00e-3
        assert_eq!(fmt_general3(-0.0001), "-0.0001");
    }

    #[test]
    fn floats_by_version() {
        assert_eq!(float_repr(0.0, false), "0.000");
        assert_eq!(float_repr(-0.0, false), "-0.000");
        assert_eq!(float_repr(0.0, true), "0");
        assert_eq!(float_repr(-0.0, true), "-0");
        assert_eq!(float_repr(12.3456, true), "12.346");
        assert_eq!(float_repr(1e-5, false), "1e-05");
    }

    #[test]
    fn plain_tokens() {
        assert!(is_plain_token("CA", true));
        assert!(is_plain_token("a_b", true));
        assert!(!is_plain_token("", true));
        assert!(!is_plain_token("a b", true));
        assert!(!is_plain_token("it's", true));
        assert!(!is_plain_token("_x", true));
        assert!(!is_plain_token("global_x", true));
        assert!(!is_plain_token("data_", true));
        assert!(!is_plain_token("data_x", true));
        assert!(is_plain_token("data", true));
        assert!(!is_plain_token(".", true));
        assert!(!is_plain_token("?", true));
        assert!(is_plain_token(".5", true));
        assert!(is_plain_token("?x", true));
        assert!(!is_plain_token("]x", true));
        assert!(is_plain_token("]x", false));
        assert!(!is_plain_token("[x", false));
    }

    #[test]
    fn rows_wrap_at_80() {
        let mut w = RowWriter::new(80);
        for _ in 0..9 {
            w.token("aaaaaaaaa");
        }
        // 9 tokens of 9 chars + 8 separators = 89 columns: the ninth moves to a new line
        assert_eq!(w.finish(), "aaaaaaaaa aaaaaaaaa aaaaaaaaa aaaaaaaaa aaaaaaaaa aaaaaaaaa aaaaaaaaa aaaaaaaaa\naaaaaaaaa\n");
        let mut w = RowWriter::new(0);
        for _ in 0..12 {
            w.token("aaaaaaaaa");
        }
        assert!(!w.finish().trim_end().contains('\n'));
    }

    #[test]
    fn multiline_fields() {
        let mut w = RowWriter::new(80);
        w.token("1");
        w.multiline("two\nlines");
        w.token("3");
        assert_eq!(w.finish(), "1\n;two\nlines\n;\n3\n");
    }
}

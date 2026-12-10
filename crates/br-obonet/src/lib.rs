//! Port of obonet 1.3 `read.py` parsing (© 2016– Daniel Himmelstein and contributors,
//! BSD-2-Clause-Patent).
//!
//! `tag_line_pattern` is translated to a backtracking regex with Python's definitions of
//! `\s` (every character for which `str.isspace()` is true) and `$`, so the tag, value,
//! trailing modifier and comment of every line match what `re.match` returns.

use fancy_regex::Regex;
use std::sync::OnceLock;

/// Characters matched by Python's `\s` in a `str` pattern (`str.isspace()`).
const PY_WS: &str = r"[ \t\n\r\x0b\x0c\x1c-\x1f\x{85}\x{a0}\x{1680}\x{2000}-\x{200a}\x{2028}\x{2029}\x{202f}\x{205f}\x{3000}]";

fn pattern() -> &'static Regex {
    static RE: OnceLock<Regex> = OnceLock::new();
    RE.get_or_init(|| {
        let p = r"^(?P<tag>[^\n]+?):WS*(?P<value>[^\n]*?)(?:WS(?P<tm>(?<!\\)\{[^{}]*\}))?(?:WS(?P<comment>(?<!\\)![^\n]*))?WS*(?:\n?\z)"
            .replace("WS", PY_WS);
        Regex::new(&p).expect("valid pattern")
    })
}

pub use br_core::py_isspace;

/// Parsed tag line (`obonet.read.TagLine`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TagLine<'a> {
    pub tag: &'a str,
    pub value: &'a str,
    pub trailing_modifier: Option<String>,
    pub comment: Option<String>,
}

/// `parse_tag_line`; `None` where obonet raises `ValueError`.
///
/// Lines without an interior `\n` (every line read from a file) take a direct scan that
/// follows the regex engine's search order; anything else goes through the regex itself.
pub fn parse_tag_line(line: &str) -> Option<TagLine<'_>> {
    let nl = line.find('\n');
    if nl.is_some_and(|i| i + 1 != line.len()) {
        return parse_regex(line);
    }
    scan(line, false)
}

/// Common single-line syntax shared with obonet 1.4. Quoted or escaped values and
/// interior newlines are delegated to upstream, which owns the full grammar.
pub fn parse_tag_line_v14(line: &str) -> Option<TagLine<'_>> {
    let body = line.strip_suffix('\n').unwrap_or(line);
    if body.contains(['"', '\\', '\n']) {
        return None;
    }
    scan(line, true)
}

fn parse_regex(line: &str) -> Option<TagLine<'_>> {
    let caps = pattern().captures(line).ok()??;
    let tag = caps.name("tag")?.as_str();
    let value = caps.name("value").map(|m| m.as_str()).unwrap_or("");
    Some(TagLine { tag, value, trailing_modifier: tm_clean(caps.name("tm").map(|m| m.as_str())),
                   comment: comment_clean(caps.name("comment").map(|m| m.as_str())) })
}

fn tm_clean(s: Option<&str>) -> Option<String> {
    s.map(|s| if s.is_empty() { s.to_string() } else { s.trim_matches(|c| c == '{' || c == '}').to_string() })
}

fn comment_clean(s: Option<&str>) -> Option<String> {
    s.map(|s| if s.is_empty() { s.to_string() } else { s.trim_start_matches(|c| c == '!' || c == ' ').to_string() })
}

/// Direct evaluation of `^(.+?):\s*(.*?)(?:\s(\{[^{}]*\}))?(?:\s(![^\n]*))?\s*$` (the
/// `(?<!\\)` look-behinds always see the preceding `\s` character, so they never fail).
fn scan(line: &str, multiple_spaces: bool) -> Option<TagLine<'_>> {
    // body excludes the final newline; `[^\n]` parts can only match inside it
    let body = line.strip_suffix('\n').unwrap_or(line);
    let ch: Vec<(usize, char)> = body.char_indices().collect();
    let n = ch.len();
    let byte = |k: usize| if k < n { ch[k].0 } else { body.len() };
    // tag: shortest non-empty prefix followed by ':'
    let colon = (1..n).find(|&k| ch[k].1 == ':')?;
    let tag = &body[..byte(colon)];
    let mut s = colon + 1;
    while s < n && py_isspace(ch[s].1) {
        s += 1;
    }
    // ws_to_end[k]: body[k..] is all whitespace
    let mut ws_to_end = vec![true; n + 1];
    for k in (0..n).rev() {
        ws_to_end[k] = ws_to_end[k + 1] && py_isspace(ch[k].1);
    }
    // next_brace[k]: index of the first '{' or '}' at or after k (n if none)
    let mut next_brace = vec![n; n + 1];
    for k in (0..n).rev() {
        next_brace[k] = if matches!(ch[k].1, '{' | '}') { k } else { next_brace[k + 1] };
    }
    let ws_at = |k: usize| k < n && py_isspace(ch[k].1);
    // The 1.3 regex consumes exactly one separator before a clause. In 1.4,
    // it consumes a whole run, so the value ends before that run.
    let clause_start = |k: usize| {
        if !ws_at(k) {
            return None;
        }
        let mut next = k + 1;
        if multiple_spaces {
            while ws_at(next) {
                next += 1;
            }
        }
        (next < n).then_some(next)
    };
    for v in s..=n {
        if !multiple_spaces || v == s || !ws_at(v - 1) {
            if let Some(start) = clause_start(v) {
                // 1. trailing modifier present
                if ch[start].1 == '{' {
                    let close = next_brace[start + 1];
                    if close < n && ch[close].1 == '}' {
                        let p = close + 1;
                        let tm = &body[byte(start)..byte(p)];
                        if let Some(c) = clause_start(p).filter(|&i| ch[i].1 == '!') {
                            return Some(TagLine { tag, value: &body[byte(s)..byte(v)], trailing_modifier: tm_clean(Some(tm)),
                                                  comment: comment_clean(Some(&body[byte(c)..])) });
                        }
                        if ws_to_end[p] {
                            return Some(TagLine { tag, value: &body[byte(s)..byte(v)], trailing_modifier: tm_clean(Some(tm)),
                                                  comment: None });
                        }
                    }
                }
                // 2. comment only
                if ch[start].1 == '!' {
                    return Some(TagLine { tag, value: &body[byte(s)..byte(v)], trailing_modifier: None,
                                          comment: comment_clean(Some(&body[byte(start)..])) });
                }
            }
        }
        // 3. neither
        if ws_to_end[v] {
            return Some(TagLine { tag, value: &body[byte(s)..byte(v)], trailing_modifier: None, comment: None });
        }
    }
    None
}

/// The regex path, exposed for testing the scanner against it.
pub fn parse_tag_line_regex(line: &str) -> Option<TagLine<'_>> {
    parse_regex(line)
}

/// Stanza kinds as `get_sections` classifies them by their first line.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Typedef,
    Term,
    Instance,
    Header,
}

/// `itertools.groupby(lines, lambda l: l.strip() == "")` keeping non-blank groups, with each
/// group's kind and the line range to parse (`Header` groups include their first line).
pub fn sections<S: AsRef<str>>(lines: &[S]) -> Vec<(Kind, std::ops::Range<usize>)> {
    let mut out = Vec::new();
    let mut i = 0;
    let blank = |s: &str| s.chars().all(py_isspace);
    while i < lines.len() {
        if blank(lines[i].as_ref()) {
            i += 1;
            continue;
        }
        let start = i;
        while i < lines.len() && !blank(lines[i].as_ref()) {
            i += 1;
        }
        let first = lines[start].as_ref();
        let kind = if first.starts_with("[Typedef]") {
            Kind::Typedef
        } else if first.starts_with("[Term]") {
            Kind::Term
        } else if first.starts_with("[Instance]") {
            Kind::Instance
        } else {
            Kind::Header
        };
        let range = if kind == Kind::Header { start..i } else { start + 1..i };
        out.push((kind, range));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn basic() {
        let t = parse_tag_line("is_a: GO:0000001 {source=\"x\"} ! mitochondrion inheritance\n").unwrap();
        assert_eq!(t.tag, "is_a");
        assert_eq!(t.value, "GO:0000001");
        assert_eq!(t.trailing_modifier.as_deref(), Some("source=\"x\""));
        assert_eq!(t.comment.as_deref(), Some("mitochondrion inheritance"));
        assert!(parse_tag_line("no colon here").is_none());
    }
}

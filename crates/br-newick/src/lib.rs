//! Port of `newick.loads` from python-newick 1.11 (© Robert Forkel and contributors,
//! Apache-2.0): the character tokenizer of `NewickString.__init__`, `iter_subtrees`,
//! `iter_descendants` and the field extraction of `to_node`.
//!
//! Every input that python-newick rejects, and every node that `newick.Node.__init__`
//! would reject, is reported as `Err(Reject)`; the caller then runs python-newick itself
//! so that the error is exactly python-newick's.

use br_core::py_strip;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Kind {
    Word,
    QWord,
    Comment,
    Whitespace,
    OBrace,
    CBrace,
    Comma,
    Colon,
    Semicolon,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Token {
    pub text: String,
    pub kind: Kind,
    pub level: i64,
}

/// The input is one python-newick rejects (or that `Node()` rejects).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Reject;

const QUOTE: char = '\'';

fn is_escape(c: char) -> bool {
    c == '\'' || c == '\\'
}

fn is_ws(c: char) -> bool {
    matches!(c, '\t' | '\r' | '\n' | ' ')
}

fn punct(c: char) -> Option<Kind> {
    Some(match c {
        ':' => Kind::Colon,
        ';' => Kind::Semicolon,
        ',' => Kind::Comma,
        '(' => Kind::OBrace,
        ')' => Kind::CBrace,
        _ => return None,
    })
}

/// `NewickString(s)` for a `str`: the token list. Also returns the deepest level seen.
pub fn tokenize(s: &str) -> Result<(Vec<Token>, i64), Reject> {
    let mut it = s.chars();
    let mut out: Vec<Token> = Vec::new();
    let mut word = String::new();
    let mut lookahead: Option<char> = None;
    let mut level: i64 = 0;
    let mut max_level: i64 = 0;
    loop {
        let c = match lookahead.take().or_else(|| it.next()) {
            Some(c) => c,
            None => break,
        };
        if c == QUOTE {
            let mut n = String::new();
            n.push(c);
            let mut doublequote = false;
            loop {
                let mut c = lookahead.take().or_else(|| it.next()).ok_or(Reject)?;
                while !is_escape(c) {
                    n.push(c);
                    c = it.next().ok_or(Reject)?;
                }
                n.push(c);
                if doublequote && c == QUOTE {
                    doublequote = false;
                } else {
                    lookahead = it.next();
                    if lookahead == Some(QUOTE) {
                        doublequote = true;
                    } else {
                        out.push(Token { text: n, kind: Kind::QWord, level });
                        break;
                    }
                }
            }
            continue;
        }
        if c == '[' {
            let mut n = String::new();
            n.push(c);
            let mut commentlevel = 1i64;
            loop {
                let mut c = it.next().ok_or(Reject)?;
                while c != '[' && c != ']' {
                    n.push(c);
                    c = it.next().ok_or(Reject)?;
                }
                n.push(c);
                commentlevel += if c == '[' { 1 } else { -1 };
                if commentlevel == 0 {
                    out.push(Token { text: n, kind: Kind::Comment, level });
                    break;
                }
            }
            continue;
        }
        if is_ws(c) {
            if !word.is_empty() {
                out.push(Token { text: std::mem::take(&mut word), kind: Kind::Word, level });
            }
            out.push(Token { text: c.to_string(), kind: Kind::Whitespace, level });
            continue;
        }
        if c == ']' {
            return Err(Reject);
        }
        if let Some(k) = punct(c) {
            if !word.is_empty() {
                out.push(Token { text: std::mem::take(&mut word), kind: Kind::Word, level });
            }
            match k {
                Kind::CBrace => {
                    level -= 1;
                    if level < 0 {
                        return Err(Reject);
                    }
                    out.push(Token { text: c.to_string(), kind: k, level });
                }
                Kind::OBrace => {
                    out.push(Token { text: c.to_string(), kind: k, level });
                    level += 1;
                    max_level = max_level.max(level);
                }
                _ => out.push(Token { text: c.to_string(), kind: k, level }),
            }
            continue;
        }
        word.push(c);
    }
    if !word.is_empty() {
        out.push(Token { text: word, kind: Kind::Word, level });
    }
    Ok((out, max_level))
}

/// The fields `to_node` passes to `Node.create`, after `Node.__init__`'s setters.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Node {
    /// `_name`
    pub name: Option<String>,
    /// `_length` (already stripped, as `length_formatter` returns it for a `str`)
    pub length: Option<String>,
    /// `comments` (without the brackets)
    pub comments: Vec<String>,
    pub colon_before_comment: bool,
    pub children: Vec<usize>,
}

/// `check_string`: may `s` appear unquoted?
fn check_string(s: &str) -> Result<(), Reject> {
    if s.chars().any(|c| punct(c).is_some() || is_ws(c)) {
        Err(Reject)
    } else {
        Ok(())
    }
}

struct Builder<'a> {
    tok: &'a [Token],
    nodes: Vec<Node>,
}

impl Builder<'_> {
    fn to_node(&mut self, idx: &[usize]) -> Result<usize, Reject> {
        let tok = self.tok;
        let minlevel = idx.last().map_or(0, |&i| tok[i].level);
        let mut own: Vec<usize> = idx.iter().rev().copied().take_while(|&i| tok[i].level == minlevel).collect();
        if let Some(&l) = own.last() {
            if tok[l].kind == Kind::CBrace {
                own.pop();
            }
        }
        own.reverse();
        let (mut name, mut length, mut comments) = (Vec::new(), Vec::new(), Vec::new());
        let (mut icolon, mut icomment) = (-1i64, -1i64);
        for (i, &t) in own.iter().filter(|&&t| tok[t].kind != Kind::Whitespace).enumerate() {
            let t = &tok[t];
            match t.kind {
                Kind::Colon => icolon = i as i64,
                Kind::Comment => {
                    comments.push(&t.text);
                    if icomment == -1 {
                        icomment = i as i64;
                    }
                }
                _ if icolon == -1 => name.push(t.text.as_str()),
                _ => length.push(t.text.as_str()),
            }
        }
        if name.len() > 1 {
            return Err(Reject);
        }
        let name: String = name.concat();
        let name = py_strip(&name);
        let name = if name.is_empty() { None } else { Some(name.to_string()) };
        if let Some(n) = &name {
            let quoted = n.starts_with(QUOTE) && n.ends_with(QUOTE);
            if !quoted {
                check_string(n)?;
            }
        }
        let length: String = length.concat();
        let length = if length.is_empty() {
            None
        } else {
            let l = py_strip(&length);
            check_string(l)?;
            Some(l.to_string())
        };
        let comments: Vec<String> = comments.iter().map(|c| c[1..c.len() - 1].to_string()).collect();
        // iter_descendants
        let mut children = Vec::new();
        let mut cur: Vec<usize> = Vec::new();
        let mut comma = false;
        for &i in idx {
            let t = &tok[i];
            if t.kind == Kind::Comma && t.level == minlevel + 1 {
                comma = true;
                children.push(self.to_node(&cur)?);
                cur.clear();
            } else if t.level > minlevel {
                cur.push(i);
            }
        }
        if comma || !cur.is_empty() {
            children.push(self.to_node(&cur)?);
        }
        self.nodes.push(Node { name, length, comments, colon_before_comment: icolon < icomment, children });
        Ok(self.nodes.len() - 1)
    }
}

/// `newick.loads(s, strip_comments)` for a `str`: all nodes (children before parents)
/// and the root of each tree. `max_depth` bounds the nesting this port accepts, so that
/// inputs on which python-newick would recurse too deeply are left to python-newick.
pub fn loads(s: &str, strip_comments: bool, max_depth: i64) -> Result<(Vec<Node>, Vec<usize>), Reject> {
    let (tok, deepest) = tokenize(s)?;
    if deepest > max_depth {
        return Err(Reject);
    }
    let mut b = Builder { tok: &tok, nodes: Vec::new() };
    let mut roots = Vec::new();
    let mut cur: Vec<usize> = Vec::new();
    let checked = |cur: &[usize]| -> Result<(), Reject> {
        match (cur.first(), cur.last()) {
            (Some(&a), Some(&z)) if tok[a].level != tok[z].level => Err(Reject),
            _ => Ok(()),
        }
    };
    for (i, t) in tok.iter().enumerate() {
        if t.kind == Kind::Semicolon {
            checked(&cur)?;
            roots.push(b.to_node(&cur)?);
            cur.clear();
            continue;
        }
        if !(strip_comments && t.kind == Kind::Comment) {
            cur.push(i);
        }
    }
    if !cur.is_empty() {
        checked(&cur)?;
        roots.push(b.to_node(&cur)?);
    }
    Ok((b.nodes, roots))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn simple_tree() {
        let (nodes, roots) = loads("(a:1,'b c':2.5[x])r;", false, 100).unwrap();
        assert_eq!(roots, vec![2]);
        assert_eq!(nodes[0].name.as_deref(), Some("a"));
        assert_eq!(nodes[1].name.as_deref(), Some("'b c'"));
        assert_eq!(nodes[1].comments, vec!["x".to_string()]);
        assert!(nodes[1].colon_before_comment);
        assert_eq!(nodes[2].children, vec![0, 1]);
    }

    #[test]
    fn rejects() {
        for s in ["(a", "a)", "[x", "'x", "a]", "(a b)", "(a,b)c d", "(a)(b);", "'a\\b'"] {
            assert_eq!(loads(s, false, 100), Err(Reject), "{s}");
        }
    }
}

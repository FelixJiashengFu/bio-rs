"""Fast ``newick.loads`` / ``newick.load`` / ``newick.read`` for python-newick (tested with 1.11).

python-newick tokenizes one character at a time into ``Token`` objects and then copies
token lists at every level of the tree, so a 20,000-leaf tree takes about a second.
``loads`` here tokenizes and splits the tree in Rust (``br-newick``) and creates the
``newick.Node`` objects with exactly the attributes ``Node.__init__`` would give them.

Anything python-newick would reject (unbalanced brackets, unterminated quotes, names
with punctuation, ...), trees nested deeper than ``min(200, sys.getrecursionlimit() // 5)``
levels, non-``str`` input, and a ``newick`` module whose ``Node`` class or parsing
constants have been changed are handed to python-newick itself, so errors are the same.

``install()`` / ``uninstall()`` patch ``newick.loads`` and ``newick.load`` (``newick.read``
goes through ``load``). The patched ``load`` reads the whole file before parsing, so after
a parse error the file position differs from python-newick's.
"""
import itertools
import sys

import newick as _nw

from bio_rs._core import newick as _rs

__all__ = ["loads", "load", "install", "uninstall"]

_UP = {"loads": _nw.loads, "load": _nw.load}
_Node = _nw.Node
_NODE_DICT = {k: _Node.__dict__[k] for k in ("__init__", "create", "name", "length", "descendants",
                                               "add_descendant", "comments") if k in _Node.__dict__}
_FUNCS = {k: getattr(_nw, k) for k in ("length_formatter", "check_string", "NewickString", "Token")}


def _consts():
    return (_nw.QUOTE, frozenset(_nw.ESCAPE), tuple(_nw.COMMENT.items()), _nw.WHITESPACE,
            tuple(_nw.RESERVED_PUNCTUATION.items()))


_CONSTS = _consts()


def _pristine():
    return (_nw.Node is _Node and all(_Node.__dict__.get(k) is v for k, v in _NODE_DICT.items())
            and len(_Node.__dict__) == _NODE_LEN and all(getattr(_nw, k) is v for k, v in _FUNCS.items())
            and _consts() == _CONSTS)


_NODE_LEN = len(_Node.__dict__)


def _fast(text, strip_comments):
    depth = min(200, sys.getrecursionlimit() // 5)
    return _rs.loads(text, bool(strip_comments), depth, _Node, _nw.length_parser, _nw.length_formatter)


def loads(s, strip_comments=False, **kw):
    """Drop-in for ``newick.loads`` (identical result)."""
    if _pristine():
        text = None
        if isinstance(s, str):
            text = str(s)
        elif not isinstance(s, list):
            items = list(s)
            if all(type(c) is str and len(c) == 1 for c in items):
                text = "".join(items)
            else:
                s = iter(items)
        if text is not None:
            r = _fast(text, strip_comments)
            if r is not None:
                return r
            s = text
    return _UP["loads"](s, strip_comments=strip_comments, **kw)


def load(fp, strip_comments=False, **kw):
    """Drop-in for ``newick.load`` (identical result; reads the whole file first)."""
    lines = list(fp)
    kw["strip_comments"] = strip_comments
    if all(type(line) is str for line in lines):
        return _nw.loads("".join(lines), **kw)
    return _nw.loads(itertools.chain.from_iterable(lines), **kw)


def install():
    _nw.loads = loads
    _nw.load = load


def uninstall():
    _nw.loads = _UP["loads"]
    _nw.load = _UP["load"]

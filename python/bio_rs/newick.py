"""Fast ``newick.loads`` / ``newick.load`` / ``newick.read`` for python-newick (tested with 1.11).

python-newick tokenizes one character at a time into ``Token`` objects and then copies
token lists at every level of the tree.
``loads`` here tokenizes and splits the tree in Rust (``br-newick``) and creates the
``newick.Node`` objects with exactly the attributes ``Node.__init__`` would give them.

Anything python-newick would reject (unbalanced brackets, unterminated quotes, names
with punctuation, ...), trees nested deeper than ``min(200, sys.getrecursionlimit() // 5)``
levels, non-``str`` input, and modified upstream parser definitions are handed to
python-newick itself, so errors are the same.

``install()`` / ``uninstall()`` patch ``newick.loads`` and ``newick.load`` (``newick.read``
goes through ``load``). The fast file path requires a standard seekable text stream.
"""
import io
import sys

import newick as _nw

from bio_rs._core import newick as _rs

__all__ = ["loads", "load", "install", "uninstall"]

_UP = {"loads": _nw.loads, "load": _nw.load}
_Node = _nw.Node
_NODE_DICT = {k: _Node.__dict__[k] for k in ("__init__", "create", "name", "length", "descendants",
                                               "add_descendant", "comments") if k in _Node.__dict__}
_PARSER_GLOBALS = {k: getattr(_nw, k) for k in (
    "length_parser", "length_formatter", "check_string", "NewickString", "Token", "TokenType", "RP_PATTERN",
)}
_STRING_METHODS = {k: getattr(_nw.NewickString, k) for k in (
    "__init__", "iter_subtrees", "iter_descendants", "to_node",
)}


def _consts():
    return (_nw.QUOTE, frozenset(_nw.ESCAPE), tuple(_nw.COMMENT.items()), _nw.WHITESPACE,
            tuple(_nw.RESERVED_PUNCTUATION.items()))


_CONSTS = _consts()


def _pristine():
    return (getattr(_nw, "Node", None) is _Node
            and all(_Node.__dict__.get(k) is v for k, v in _NODE_DICT.items())
            and len(_Node.__dict__) == _NODE_LEN
            and all(getattr(_nw, k, None) is v for k, v in _PARSER_GLOBALS.items())
            and all(getattr(_nw.NewickString, k, None) is v for k, v in _STRING_METHODS.items())
            and _consts() == _CONSTS)


_NODE_LEN = len(_Node.__dict__)


def _fast(text, strip_comments):
    depth = min(200, sys.getrecursionlimit() // 5)
    try:
        return _rs.loads(text, strip_comments, depth, _Node, _nw.length_parser, _nw.length_formatter)
    except UnicodeEncodeError:
        # Python strings may contain lone surrogates (e.g. a surrogateescape file).
        return None


def loads(s, strip_comments=False, **kw):
    """Drop-in for ``newick.loads`` (identical result)."""
    if type(s) is str and type(strip_comments) is bool and not kw and _pristine():
        result = _fast(s, strip_comments)
        if result is not None:
            return result
    return _UP["loads"](s, strip_comments=strip_comments, **kw)


def load(fp, strip_comments=False, **kw):
    """Drop-in for ``newick.load``, with a fast path for seekable text streams."""
    stream_type = type(fp)
    if (stream_type in (io.TextIOWrapper, io.StringIO)
            and type(strip_comments) is bool and not kw
            and (_nw.loads is loads or _nw.loads is _UP["loads"]) and _pristine()):
        try:
            start = stream_type.tell(fp)
        except (OSError, ValueError):
            pass
        else:
            try:
                result = _fast(stream_type.read(fp), strip_comments)
                if result is not None:
                    return result
            except (OSError, UnicodeError):
                # Replay through the original parser to preserve streaming failures.
                pass
            stream_type.seek(fp, start)
    return _UP["load"](fp, strip_comments=strip_comments, **kw)


def install():
    _nw.loads = loads
    _nw.load = load


def uninstall():
    _nw.loads = _UP["loads"]
    _nw.load = _UP["load"]

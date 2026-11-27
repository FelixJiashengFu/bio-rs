"""Fingerprints of upstream functions, so a replacement runs only on code it was checked against.

A fingerprint is the SHA-256 of a function's syntax tree without its docstring. Formatting,
comments and type comments do not change it; any change to the code does. ``fingerprint(fn)``
works on a live function and ``fingerprint_source(text, qualname)`` on source text (for checking
releases that are not installed).
"""
import ast as _ast
import hashlib as _hashlib
import inspect as _inspect
import textwrap as _textwrap

__all__ = ["canon", "fingerprint", "fingerprint_source", "combined"]

_SKIP_FIELDS = ("type_comment", "type_params", "kind")


def canon(node):
    """Canonical text of an AST, the same for any formatting and on Python 3.10 - 3.14."""
    if isinstance(node, _ast.AST):
        parts = [type(node).__name__]
        for field in node._fields:
            value = getattr(node, field, None)
            if field in _SKIP_FIELDS or value is None or (isinstance(value, list) and not value):
                continue
            parts.append(field + "=" + canon(value))
        return "(" + " ".join(parts) + ")"
    if isinstance(node, list):
        return "[" + ",".join(canon(x) for x in node) + "]"
    return repr(node)


def _digest(node):
    body = node.body
    if body and isinstance(body[0], _ast.Expr) and isinstance(body[0].value, _ast.Constant) \
            and isinstance(body[0].value.value, str):
        node.body = body[1:]
    return _hashlib.sha256(canon(node).encode()).hexdigest()


def fingerprint(fn):
    """Full SHA-256 of a live function's syntax tree (docstring removed)."""
    return _digest(_ast.parse(_textwrap.dedent(_inspect.getsource(fn))).body[0])


def fingerprint_source(source, qualname):
    """Full SHA-256 of the function or method ``qualname`` (``"Class.method"``) in ``source``."""
    scope = _ast.parse(source).body
    node = None
    for name in qualname.split("."):
        node = next(n for n in scope if isinstance(n, (_ast.FunctionDef, _ast.AsyncFunctionDef, _ast.ClassDef))
                    and n.name == name)
        scope = node.body
    return _digest(node)


def combined(fns):
    """Sixteen hex characters identifying several functions together."""
    return _hashlib.sha256(" ".join(fingerprint(f) for f in fns).encode()).hexdigest()[:16]

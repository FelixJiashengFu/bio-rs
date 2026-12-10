"""Faster python-ihm mmCIF writing (tested with python-ihm 2.0 - 2.13).

``ihm.dumper.write`` sends every row of every table through ``_CifLoopWriter.write``: a new
``_LineWriter`` per row, then per value a ``_repr`` call (a chain of ``isinstance`` and
``startswith`` tests), a column count and a ``fh.write``. On a model of 40,000 atoms that is about
two thirds of the time, 12 microseconds per atom row.

``loop_row`` in Rust builds the same text for a whole row: the token of each value (a plain
string as it is, any other string through Python's own ``repr``, floats as ``"%.3f"`` or, below
1e-3, ``"%.3g"``, ints, ``YES``/``NO``, ``.`` for ``None``), tokens joined by one space and
wrapped before column 80, a string with a newline as a ``;`` text field. Rows with custom
values or unsupported Unicode use the original writer, preserving conversion order and
partially written output if conversion fails.

The replacement is used only for a plain ``CifWriter`` (not a subclass, with upstream's ``_repr``
and ``_boolmap``), and only if the four functions it reproduces are the checked ones: the
fingerprint of ``_write_multiline``, ``_LineWriter.write`` and ``_CifLoopWriter.write``
must be known, and ``CifWriter._repr`` selects the variant (2.0 - 2.10 write ``0.0`` as ``0``;
2.13 also quotes strings starting with ``]``). A self-test against upstream on a set of
awkward rows runs on first use.

``install()`` / ``uninstall()`` patch ``ihm.format._CifLoopWriter`` in place.
"""
import io as _io

import ihm as _ihm
from ihm import format as _fmt

from bio_rs import _core
from bio_rs import _fingerprint as _fp

__all__ = ["install", "uninstall", "enabled", "write"]

_loop_row = _core.ihm.loop_row

_CifWriter = _fmt.CifWriter
_LoopWriter = _fmt._CifLoopWriter
_LineWriter = _fmt._LineWriter
_UP_WRITE = _LoopWriter.write
_UP_REPR = _CifWriter._repr
_STABLE = (_fmt._write_multiline, _fmt._LineWriter.write, _UP_WRITE)
_BOOLMAP = {False: "NO", True: "YES"}
_NATIVE_TYPES = {str, float, int, bool, type(None)}

# Fingerprints of the upstream code this module reproduces.
KNOWN_SOURCES = {"c0ca2ab10c16035e"}  # _write_multiline, _LineWriter.write, _CifLoopWriter.write: 2.0 - 2.13
# CifWriter._repr -> (zero_as_g, close_bracket)
REPR_VARIANTS = {
    "47bb6f6be1831954": (True, False),  # 2.0 - 2.10
    "27d862c36a3279c3": (False, False),  # 2.11, 2.12
    "8bbd5c18550f2a17": (False, True),  # 2.13
}

_STATE = {}


def _variant():
    """The ``_repr`` variant of the installed python-ihm, or ``None`` if its code is not a checked one."""
    try:
        if _fp.combined(_STABLE) not in KNOWN_SOURCES:
            return None
        return REPR_VARIANTS.get(_fp.combined([_UP_REPR]))
    except (OSError, TypeError, SyntaxError, IndexError):
        return None


def enabled():
    """True if python-ihm's writer is a checked version and the self-test passed (computed once)."""
    if "ok" not in _STATE:
        _STATE["ok"] = False  # until the self-test has passed, upstream code is used
        variant = _variant()
        _STATE["variant"] = variant
        _STATE["ok"] = variant is not None and _selftest(variant)
    return _STATE["ok"]


def _pristine(loop):
    if type(loop) is not _LoopWriter:
        return False
    writer = loop.writer
    return (type(writer) is _CifWriter and _CifWriter._repr is _UP_REPR and "_repr" not in vars(writer)
            and _CifWriter._boolmap == _BOOLMAP and "_boolmap" not in vars(writer)
            and type(loop.python_keys) is list
            and type(loop._line_wrap) is bool and _fmt._write_multiline is _STABLE[0]
            and _fmt._LineWriter is _LineWriter and _LineWriter.write is _STABLE[1])


def _plan(loop, variant):
    """What ``loop`` needs to format rows in Rust, or ``False`` if it must use upstream's code."""
    if not _pristine(loop) or not all(type(k) is str for k in loop.python_keys):
        return False
    writer = loop.writer
    try:
        known = (_ihm.unknown, writer._repr(_ihm.unknown))  # the "?" of an unknown value, converted once
        if type(known[1]) is not str:
            known = None
    except Exception:  # noqa: BLE001
        known = None
    return (80 if loop._line_wrap else 0, writer._repr, variant[0], variant[1], known)


def write(self, **kwargs):
    """Drop-in for ``_CifLoopWriter.write``: write one row of the loop."""
    if not _pristine(self) or any(type(v) not in _NATIVE_TYPES and v is not _ihm.unknown for v in kwargs.values()):
        return _UP_WRITE(self, **kwargs)
    fh = self.writer.fh
    if (type(fh) not in (_io.StringIO, _io.TextIOWrapper) or "write" in vars(fh)
            or (type(fh) is _io.TextIOWrapper and fh.encoding.lower() != "utf-8")):
        return _UP_WRITE(self, **kwargs)
    plan = self.__dict__.get("_bio_rs_plan")
    if plan is None:
        plan = _plan(self, _STATE["variant"]) if enabled() else False
        self.__dict__["_bio_rs_plan"] = plan
    if plan is False or plan[1].__self__ is not self.writer:
        return _UP_WRITE(self, **kwargs)
    line_len = 80 if self._line_wrap else 0
    text = _loop_row(self.python_keys, kwargs, line_len, *plan[1:])
    if text is None:
        return _UP_WRITE(self, **kwargs)
    if self._empty_loop:
        fh.write("#\nloop_\n")
        for k in self.keys:
            fh.write("%s.%s\n" % (self.category, k))
        self._empty_loop = False
    fh.write(text)


write.__doc__ = _UP_WRITE.__doc__


class _Unprintable:
    def __str__(self):
        raise RuntimeError("no text")


class _Spelled:
    def __str__(self):
        return "spelled out"


def _selftest_rows():
    rows = []
    strings = ["", "CA", "a b", "it's", 'say "hi"', "_x", "[x", "]x", "global_x", "data_", "data_block", "save_x", "loop_",
               "stop_", "stop", "?", ".", "?x", ".5", "10", "-3", "multi\nline", "multi\nline\n", "\n", "naïve", "Ångström",
               "tab\there", "back\\slash", "x" * 70, "y" * 90, "'", '"', "é é", "☃", "data", "ATOM"]
    floats = [0.0, -0.0, 1.0, -1.5, 0.0625, 0.1875, 2.0005, 1.0005, 0.0005, 0.00049999, 1e-3, 9.99e-4, 9.9996e-4, 1e-4, 1.5e-5,
              -2.5e-7, 5e-324, 1e-300, 1e22, 1e300, -1.7976931348623157e308, float("inf"), float("-inf"), float("nan"),
              123456.789, 0.1 + 0.2, 1 / 3, 99.9995, 99.9994999]
    ints = [0, 1, -1, 42, 2**31, 2**63 - 1, -2**63, 2**63, -2**63 - 1, 2**100]
    other = [True, False, None, _ihm.unknown, _Spelled(), _Unprintable(), b"bytes", (1, 2), [3], {"a": 1}, 1 + 2j, range(3)]
    singles = strings + floats + ints + other
    keys = ["a", "b", "c", "d", "e", "f", "g", "h"]
    for k, v in enumerate(singles):
        rows.append({keys[k % 8]: v, "b": "next", "h": 7})
    for k in range(0, len(singles) - 8, 3):
        rows.append({key: singles[(k + j * 5) % len(singles)] for j, key in enumerate(keys)})
    rows.append({})
    rows.append({"zz": 1})  # a key the loop does not have
    rows.append({k: "x" * 9 for k in keys})
    rows.append({k: "x" * 10 for k in keys})
    rows.append({k: "x" * 9 + str(j) for j, k in enumerate(keys)})
    return rows


def _selftest(variant):
    """Compare with upstream on awkward rows: every kind of value, wrapped and not, one row at a time."""
    try:
        rows = _selftest_rows()
        keys = ["a", "b", "c", "d", "e", "f", "g", "h"]
        for wrap in (True, False):
            want, got = _io.StringIO(), _io.StringIO()
            wl = _fmt.CifWriter(want).loop("_cat", keys)
            gl = _fmt.CifWriter(got).loop("_cat", keys)
            wl._line_wrap = gl._line_wrap = wrap
            plan = _plan(gl, variant)
            if plan is False:
                return False
            gl.__dict__["_bio_rs_plan"] = plan  # so that write() does not ask enabled() again
            for row in rows:
                before = (want.tell(), got.tell())
                errors = []
                for loop, call in ((wl, _UP_WRITE), (gl, write)):
                    try:
                        call(loop, **row)
                        errors.append(None)
                    except Exception as e:  # noqa: BLE001
                        errors.append(type(e))
                if errors[0] is not errors[1] or want.getvalue()[before[0]:] != got.getvalue()[before[1]:]:
                    return False
            if want.getvalue() != got.getvalue():
                return False
        return True
    except Exception:  # noqa: BLE001
        return False


def install():
    _LoopWriter.write = write


def uninstall():
    _LoopWriter.write = _UP_WRITE

"""Fast modlAMP descriptors (tested with 4.3.3): auto-/cross-correlation, arcs and pI.

``PeptideDescriptor.calculate_autocorr`` and ``calculate_crosscorr`` send every sequence
through joblib to ``_one_autocorr`` / ``_one_crosscorr``: pure-Python loops that multiply
scale values and add the products with the builtin ``sum()``. modlAMP's scales mix
``int`` and ``float`` values (``z5``, ``t_scale``, ``grantham``, ...), so that ``sum()``
adds int products exactly until the first float product and then switches to float
arithmetic (with Neumaier compensation on CPython >= 3.12). The Rust kernel does the same
loops with the same arithmetic in one call and returns the same ``float64`` array, bit for
bit.

The original method runs instead whenever something is outside that plain path: a window
longer than a sequence (upstream prints its error), an unknown residue, a scale value that
is not an ``int`` (below 2**20) or ``float``, a row shorter than ``scale["A"]``,
``self.sequences`` or ``self.scale`` of another type, a window that is not an ``int``,
or a changed ``_one_*``, ``Parallel``, ``sum``, ``float`` and friends. A self-test against
upstream runs on first use.

``calculate_arc`` (``_one_arc`` per sequence, through joblib) walks the 18 helical-wheel
positions of every window with NumPy scalar indexing; the Rust version follows the same
branches on the same values and returns the same ``int64`` (``"max"``) or ``float64``
(``"mean"``) array. Anything upstream would raise on (a feature column without a 0 whose arc
is not 360, rows of different lengths, an unknown residue, another modality) runs upstream.

``GlobalDescriptor.isoelectric_point`` brackets and bisects ``_charge`` (which recounts the
residues on every call). Rust counts once and repeats the same bisection; the only thing the
loop looks at is the sign of ``round(charge, 3)``, which is ``+`` exactly for
``charge >= 0.0005`` (the double nearest 0.0005 lies above it; checked at import) and ``-``
for ``charge <= -0.0005``. ``10 ** x`` is the platform ``pow`` in both; a self-test against
upstream runs on first use.

``install()`` / ``uninstall()`` patch ``modlamp.descriptors.PeptideDescriptor`` and
``GlobalDescriptor.isoelectric_point``.
"""
import builtins as _B
import collections as _collections
import math as _math
import sys as _sys

import numpy as _np
from modlamp import core as _C
from modlamp import descriptors as _D

from bio_rs._core import modlamp as _rs

__all__ = ["install", "uninstall", "enabled", "pi_enabled"]

_COMPENSATED = _sys.version_info >= (3, 12)
_CLS = _D.PeptideDescriptor
_GLOBAL = _D.GlobalDescriptor
_UP = {name: vars(_CLS)[name] for name in ("calculate_autocorr", "calculate_crosscorr", "calculate_arc")}
_UP["isoelectric_point"] = vars(_GLOBAL)["isoelectric_point"]
_FUNCS = (_D._one_autocorr, _D._one_crosscorr, _D._one_autocorr.__code__, _D._one_crosscorr.__code__,
          _D.Parallel, _D.delayed, _D.np)
_NAMES = ("sum", "float", "range", "len", "str", "list", "print")
_BUILTINS = tuple(getattr(_B, n) for n in _NAMES)
_STATE = {"ok": None, "pi": None}
_ARC = (_D._one_arc, _D._one_arc.__code__, _D.np, _D.sys, _np.asarray, _np.max, _np.mean)
_INT = _np.asarray([0]).dtype
_CHARGE = (_D._charge, _D._charge.__code__, _D.count_aas, _C.count_aas, _C.count_aas.__code__, _C.collections,
           _collections.OrderedDict, _B.round, _B.sorted, _B.dict)
_CHARGE_NAMES = ("round", "float", "len", "sorted", "list", "dict")


def _half():
    """The smallest positive double that ``round(x, 3)`` sends to a positive value."""
    t = 0.0005
    ok = (round(t, 3) > 0 and round(_math.nextafter(t, 0.0), 3) == 0
          and round(-t, 3) < 0 and round(-_math.nextafter(t, 0.0), 3) == 0)
    return t if ok else None


_HALF = _half()


def _pristine():
    return ((_D._one_autocorr, _D._one_crosscorr, _D._one_autocorr.__code__, _D._one_crosscorr.__code__,
             _D.Parallel, _D.delayed, _D.np) == _FUNCS
            and tuple(getattr(_B, n) for n in _NAMES) == _BUILTINS
            and not any(n in vars(_D) for n in _NAMES))


def _selftest():
    # Mixed int/float rows, large and small magnitudes: exercises the int prefix of ``sum()``,
    # the switch at the first float product and the float compensation.
    scale = {"A": [1, 1e8, 0.1, -2], "B": [3, 1, 2.5, 7], "C": [1e-8, 7, 1, 0.3],
             "D": [-5, 0.7, 1e16, 1], "E": [2, -3, 1, 4]}
    seqs = ["ABCDEABCDE", "EEEEEE", "DADADBCEAC", "ABA", "CCCCCCCCCDDA"]
    for cross, one in ((False, _D._one_autocorr), (True, _D._one_crosscorr)):
        for window in (0, 1, 3):
            want = _np.array([one(s, window, scale) for s in seqs])
            got = _rs.correlate(scale, seqs, window, cross, _COMPENSATED)
            if got is None or got.shape != want.shape or got.dtype != want.dtype or got.tobytes() != want.tobytes():
                return False
    return True


def enabled():
    """Whether the Rust path passed its self-test against upstream on this interpreter."""
    if _STATE["ok"] is None:
        _STATE["ok"] = bool(_selftest())
    return _STATE["ok"]


def _fast(self, window, cross):
    seqs, scale = getattr(self, "sequences", None), getattr(self, "scale", None)
    if (type(window) is not int or type(seqs) is not list or not seqs or type(scale) is not dict
            or not _pristine() or not enabled()):
        return None
    return _rs.correlate(scale, seqs, window, cross, _COMPENSATED)


def _store(self, arr, append):
    if append:
        self.descriptor = _np.hstack((self.descriptor, arr))
    else:
        self.descriptor = arr


def calculate_autocorr(self, window, append=False):
    arr = _fast(self, window, False)
    if arr is None:
        return _UP["calculate_autocorr"](self, window, append)
    _store(self, arr, append)


def calculate_crosscorr(self, window, append=False):
    arr = _fast(self, window, True)
    if arr is None:
        return _UP["calculate_crosscorr"](self, window, append)
    _store(self, arr, append)


for _f in (calculate_autocorr, calculate_crosscorr):
    _f.__doc__ = _UP[_f.__name__].__doc__
    _f.__qualname__ = "PeptideDescriptor." + _f.__name__


def _arc_pristine():
    return ((_D._one_arc, _D._one_arc.__code__, _D.np, _D.sys, _np.asarray, _np.max, _np.mean) == _ARC
            and tuple(getattr(_B, n) for n in _NAMES) == _BUILTINS
            and not any(n in vars(_D) for n in _NAMES + ("Exception",)))


def calculate_arc(self, modality="max", append=False):
    seqs, scale = getattr(self, "sequences", None), getattr(self, "scale", None)
    arr = None
    if (type(modality) is str and modality in ("max", "mean") and type(seqs) is list and seqs
            and type(scale) is dict and _arc_pristine()):
        arr = _rs.arc(scale, seqs, modality == "mean")
    if arr is None:
        return _UP["calculate_arc"](self, modality, append)
    if modality == "max" and arr.dtype != _INT:
        arr = arr.astype(_INT)
    _store(self, arr, append)


def _charge_pristine():
    return ((_D._charge, _D._charge.__code__, _D.count_aas, _C.count_aas, _C.count_aas.__code__, _C.collections,
             _collections.OrderedDict, _B.round, _B.sorted, _B.dict) == _CHARGE
            and tuple(getattr(_B, n) for n in _NAMES) == _BUILTINS
            and not any(n in vars(_D) for n in _CHARGE_NAMES) and not any(n in vars(_C) for n in _CHARGE_NAMES))


def _pi_selftest():
    rnd = __import__("random").Random(0)
    seqs = ["".join(rnd.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(rnd.randint(1, 60))) for _ in range(200)]
    seqs += ["K" * 50, "D" * 50, "R" * 300, "E", "H", "KD", "C" * 9 + "Y" * 9, "ACGT"]
    g = _GLOBAL(seqs)
    for amide in (True, False):
        _UP["isoelectric_point"](g, amide)
        got = _rs.isoelectric_point(g.sequences, amide, _HALF)
        if got is None or got.shape != g.descriptor.shape or got.tobytes() != g.descriptor.tobytes():
            return False
    return True


def pi_enabled():
    """Whether the Rust pI passed its self-test against upstream on this interpreter."""
    if _STATE["pi"] is None:
        _STATE["pi"] = _HALF is not None and bool(_pi_selftest())
    return _STATE["pi"]


def isoelectric_point(self, amide=_D.DEFAULT_AMIDE, append=False):
    seqs = getattr(self, "sequences", None)
    arr = None
    if type(amide) is bool and type(seqs) is list and seqs and _charge_pristine() and pi_enabled():
        arr = _rs.isoelectric_point(seqs, amide, _HALF)
    if arr is None:
        return _UP["isoelectric_point"](self, amide, append)
    if append:
        self.descriptor = _np.hstack((self.descriptor, arr))
        self.featurenames.append("pI")
    else:
        self.descriptor = arr
        self.featurenames = ["pI"]


for _f in (calculate_arc, isoelectric_point):
    _f.__doc__ = _UP[_f.__name__].__doc__
calculate_arc.__qualname__ = "PeptideDescriptor.calculate_arc"
isoelectric_point.__qualname__ = "GlobalDescriptor.isoelectric_point"


def install():
    _CLS.calculate_autocorr = calculate_autocorr
    _CLS.calculate_crosscorr = calculate_crosscorr
    _CLS.calculate_arc = calculate_arc
    _GLOBAL.isoelectric_point = isoelectric_point


def uninstall():
    for name, f in _UP.items():
        setattr(_GLOBAL if name == "isoelectric_point" else _CLS, name, f)

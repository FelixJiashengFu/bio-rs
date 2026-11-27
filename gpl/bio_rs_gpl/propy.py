# SPDX-License-Identifier: GPL-2.0-only
# Adapter for propy3 2.0.1 (© Dongsheng Cao and contributors; propy3 maintained by
# Martin Thoma), which is GPL-2.0-only; this file is therefore GPL-2.0-only as well.
"""Fast pseudo amino acid composition for ``propy3`` (tested with 2.0.1).

propy computes every sequence-order correlation factor by re-normalising
the amino-acid property tables for every residue pair, so one 500-residue
protein takes seconds (``GetALL`` ≈ 3 s, almost all of it in PseAAC).
The correlation of a residue pair depends only on the two residues, so the
adapter evaluates propy's own pair function once for all 20 × 20 pairs and
lets Rust sum the table lookups along the sequence exactly like CPython's
``sum()``. Results are identical to propy's.

``install()`` / ``uninstall()`` patch the three ``*SequenceOrderCorrelationFactor*``
functions in ``propy.PseudoAAC`` (used by ``GetPAAC``, ``GetPAACp``, ``GetAPAAC``
and ``GetALL``). Sequences with residues outside the 20 standard letters, lags
outside ``1 .. len-1`` and property tables propy itself cannot use go to the
original functions, so errors are unchanged.
"""
import sys

import numpy as np
from propy import AALetter
from propy import PseudoAAC as _P

from bio_rs._core import seqstat as _rs

__all__ = ["install", "uninstall"]

_COMPENSATED = sys.version_info >= (3, 12)
_UP = {name: getattr(_P, name) for name in (
    "_GetSequenceOrderCorrelationFactor", "GetSequenceOrderCorrelationFactorForAPAAC",
    "GetSequenceOrderCorrelationFactor")}
_LUT = np.full(256, 255, dtype=np.uint8)
for _i, _c in enumerate(AALetter):
    _LUT[ord(_c)] = _i
_cache = {}


def _codes(seq):
    if type(seq) is not str or not seq.isascii():
        return None
    c = _LUT[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
    return None if (c == 255).any() else c


def _ok_lag(seq, k):
    return type(k) is int and 1 <= k < len(seq)


def _table(key, pair):
    t = _cache.get(key)
    if t is None:
        vals = [pair(a, b) for a in AALetter for b in AALetter]
        if any(type(v) is not float for v in vals):
            raise TypeError("non-float correlation")
        t = np.array(vals, dtype=np.float64).reshape(20, 20)
        if len(_cache) > 64:
            _cache.clear()
        _cache[key] = t
    return t


def _snapshot(dicts):
    return tuple(tuple(d.items()) for d in dicts)


def _GetSequenceOrderCorrelationFactor(ProteinSequence, k=1):
    codes = _codes(ProteinSequence)
    if codes is not None and _ok_lag(ProteinSequence, k):
        try:
            pair = _P._GetCorrelationFunction
            key = ("I", id(pair), _snapshot((_P._Hydrophobicity, _P._hydrophilicity, _P._residuemass)))
            t = _table(key, pair)
        except Exception:
            t = None
        if t is not None:
            return round(_rs.lag_means(codes, t, [k], _COMPENSATED)[0], 3)
    return _UP["_GetSequenceOrderCorrelationFactor"](ProteinSequence, k)


def GetSequenceOrderCorrelationFactorForAPAAC(ProteinSequence, k=1):
    codes = _codes(ProteinSequence)
    if codes is not None and _ok_lag(ProteinSequence, k):
        try:
            pair = _P._GetCorrelationFunctionForAPAAC
            key = ("II", id(pair), _snapshot((_P._Hydrophobicity, _P._hydrophilicity)))
            t1 = _table(key + (0,), lambda a, b: pair(a, b)[0])
            t2 = _table(key + (1,), lambda a, b: pair(a, b)[1])
        except Exception:
            t1 = None
        if t1 is not None:
            return [round(_rs.lag_means(codes, t1, [k], _COMPENSATED)[0], 3),
                    round(_rs.lag_means(codes, t2, [k], _COMPENSATED)[0], 3)]
    return _UP["GetSequenceOrderCorrelationFactorForAPAAC"](ProteinSequence, k)


def GetSequenceOrderCorrelationFactor(ProteinSequence, k=1, AAP=None):
    if AAP is None:
        AAP = []
    codes = _codes(ProteinSequence)
    if codes is not None and _ok_lag(ProteinSequence, k) and isinstance(AAP, (list, tuple)) and AAP \
            and all(type(d) is dict for d in AAP):
        try:
            pair = _P.GetCorrelationFunction
            key = ("P", id(pair), _snapshot(AAP))
            t = _table(key, lambda a, b: pair(a, b, AAP))
        except Exception:
            t = None
        if t is not None:
            return round(_rs.lag_means(codes, t, [k], _COMPENSATED)[0], 3)
    return _UP["GetSequenceOrderCorrelationFactor"](ProteinSequence, k, AAP)


def install():
    _P._GetSequenceOrderCorrelationFactor = _GetSequenceOrderCorrelationFactor
    _P.GetSequenceOrderCorrelationFactorForAPAAC = GetSequenceOrderCorrelationFactorForAPAAC
    _P.GetSequenceOrderCorrelationFactor = GetSequenceOrderCorrelationFactor


def uninstall():
    for name, f in _UP.items():
        setattr(_P, name, f)

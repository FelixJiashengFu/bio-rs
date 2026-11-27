# SPDX-License-Identifier: GPL-3.0-only
"""Fast table descriptors for ``peptides`` (peptides.py by Martin Larralde, GPL-3.0; tested
with 0.5.0).

``Peptide.descriptors()`` and the 17 descriptor families it is made of (``blosum_indices``,
``kidera_factors``, ``z_scales``, ...) each build a look-up table per scale, map the
sequence through it with ``numpy.take`` and average it with ``numpy.sum``: about 3 ms for a
300-residue peptide. Here every scale of every family is averaged in one Rust call that sums
exactly like ``numpy.sum`` (same pairwise order), so every value is the same
``numpy.float64``.

The look-up tables are taken from ``peptides.tables`` when this module is imported and
compared with the live tables on every call, so edited tables are still honoured (they go
to peptides' own code). Empty peptides, subclasses that override ``profile`` or
``__len__``, and peptides built without NumPy are left to peptides as well.

``install()`` / ``uninstall()`` patch ``peptides.Peptide.descriptors`` and the 17 family
methods.
"""
import array as _array

import numpy as np
import peptides as _pp
from peptides import tables as _tables

from bio_rs._core import seqstat as _rs

__all__ = ["install", "uninstall"]

_P = _pp.Peptide
_DESCRIPTORS = _P._Peptide__DESCRIPTORS
# family prefix -> name of its table group in peptides.tables (read from the method bodies)
_GROUPS = {"AF": "ATCHLEY", "BLOSUM": "BLOSUM", "PP": "CRUCIANI", "F": "FASGAI", "KF": "KIDERA",
           "MSWHIM": "MSWHIM", "E": "PCP_DESCRIPTORS", "PD": "PHYSICAL_DESCRIPTORS", "PRIN": "PRIN",
           "ProtFP": "PROTFP", "SV": "SNEATH", "ST": "ST_SCALES", "SVGER": "SVGER", "T": "T_SCALES",
           "VHSE": "VHSE", "VSTPV": "VSTPV", "Z": "Z_SCALES"}
_UP = {"descriptors": _P.descriptors}
_UP.update({f.__name__: f for f in _DESCRIPTORS.values()})
_PROFILE, _LEN = _P.profile, _P.__len__
_CODES = {name: f.__code__ for name, f in _UP.items()}


def _snapshot():
    """Per family: (prefix, method, result tuple class, group snapshot, k × 26 look-up matrix)."""
    fams = []
    for prefix, f in _DESCRIPTORS.items():
        group = getattr(_tables, _GROUPS.get(prefix, ""), None)
        cls = f.__annotations__.get("return")
        if (type(group) is not dict or not isinstance(cls, type) or not issubclass(cls, tuple)
                or any(f"{prefix}{i + 1}" not in group for i in range(len(group)))):
            return None
        luts = []
        for i in range(len(group)):
            table = group[f"{prefix}{i + 1}"]
            lut = [table.get(aa, 0.0) for aa in _pp._CODE1] if type(table) is dict else None
            # np.take(lut, ...) is float64 only when the entries are floats (or ints mixed with floats)
            if lut is None or not all(type(v) is float or type(v) is int for v in lut) \
                    or all(type(v) is int for v in lut):
                return None
            luts.append(lut)
        snap = {k: dict(v) for k, v in group.items()}
        fams.append((prefix, f.__name__, cls, _GROUPS[prefix], snap, np.array(luts, dtype=np.float64)))
    return fams


_FAMS = _snapshot()
_BY_NAME = {fam[1]: fam for fam in (_FAMS or ())}
# all scales of all families stacked, for descriptors(): one Rust call per peptide
_ALL = np.concatenate([fam[5] for fam in _FAMS]) if _FAMS else None
_KEYS = [f"{fam[0]}{i + 1}" for fam in (_FAMS or ()) for i in range(fam[5].shape[0])]


def _ready(self):
    """Same tables as at import, unchanged peptides, plain sequence: then Rust gives peptides' answer."""
    cls = type(self)
    return (_FAMS is not None and cls.profile is _PROFILE and cls.__len__ is _LEN
            and _pp._sum is np.sum and _pp.numpy is np and _P._Peptide__DESCRIPTORS is _DESCRIPTORS
            and all(_UP[n].__code__ is c for n, c in _CODES.items())
            and type(self.encoded) is _array.array and self.encoded.typecode == "B"
            and type(self.sequence) is str and len(self) > 0)


def _means(self, fam):
    prefix, name, cls, group, snap, luts = fam
    if getattr(_tables, group) != snap:
        return None
    vals = _rs.table_means(np.frombuffer(self.encoded, dtype=np.uint8), luts, float(len(self)))
    return cls(*list(vals))  # numpy.float64 values, like _sum(p) / len(self)


def _family(name):
    up = _UP[name]

    def method(self):
        fam = _BY_NAME.get(name)
        if fam is not None and _ready(self) and max(self.encoded, default=0) < 26:
            res = _means(self, fam)
            if res is not None:
                return res
        return up(self)
    method.__name__ = name
    method.__qualname__ = f"Peptide.{name}"
    method.__doc__ = up.__doc__
    return method


_FAST = {name: _family(name) for name in _UP if name != "descriptors"}


def descriptors(self):
    """Drop-in for ``peptides.Peptide.descriptors`` (identical result)."""
    if not (_ready(self) and max(self.encoded, default=0) < 26):
        return _UP["descriptors"](self)
    if any(getattr(_tables, fam[3]) != fam[4] for fam in _FAMS):
        return _UP["descriptors"](self)
    vals = _rs.table_means(np.frombuffer(self.encoded, dtype=np.uint8), _ALL, float(len(self)))
    return dict(zip(_KEYS, list(vals)))  # same keys in the same order, numpy.float64 values


descriptors.__doc__ = _UP["descriptors"].__doc__


def install():
    _P.descriptors = descriptors
    for name, f in _FAST.items():
        setattr(_P, name, f)


def uninstall():
    for name, f in _UP.items():
        setattr(_P, name, f)

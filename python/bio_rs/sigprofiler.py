"""Faster mutation counting for SigProfilerMatrixGenerator (tested with 1.6.0).

SigProfilerMatrixGenerator classifies every SNV, DBS and indel in Python and records each one
with ``matrix.at[mutation_type, sample] += 1`` on a pandas DataFrame. Each of those scalar
``.at`` reads and writes costs several microseconds, which is most of the time of a run.

The patched ``catalogue_generator_single`` and ``catalogue_generator_INDEL_single`` run
upstream's own code unchanged, but hand it count tables whose ``.at`` is a dict lookup on the
same labels; when upstream returns (or raises), the new counts are written into the original
DataFrames in one assignment per sample column. A missing label raises ``KeyError`` exactly
where pandas' ``.at`` would, so upstream's ``except`` branches skip the same mutations. The
matrices, every output file and the returned DataFrames are identical; only their counting is
faster.

The tables are swapped only when upstream returns them (``functionFlag`` true, as
``SigProfilerMatrixGeneratorFunc`` calls it) and each is an ``int64`` DataFrame with unique
labels; otherwise upstream runs as is. Pure Python: the cost was pandas' scalar access, not
arithmetic.

``install()`` / ``uninstall()`` patch ``SigProfilerMatrixGenerator.scripts.MutationMatrixGenerator``.
"""
import importlib as _importlib
import inspect as _inspect

import numpy as _np
import pandas as _pd

_mm = _importlib.import_module("SigProfilerMatrixGenerator.scripts.MutationMatrixGenerator")

__all__ = ["install", "uninstall", "catalogue_generator_single", "catalogue_generator_INDEL_single"]

_UP = {
    "catalogue_generator_single": _mm.catalogue_generator_single,
    "catalogue_generator_INDEL_single": _mm.catalogue_generator_INDEL_single,
}
_SIG = {k: _inspect.signature(f) for k, f in _UP.items()}


class _At:
    __slots__ = ("_t",)

    def __init__(self, table):
        self._t = table

    def __getitem__(self, key):
        t = self._t
        row, col = key
        k = t.rows[row] * t.ncols + t.cols[col]  # KeyError(label), as pandas' .at raises
        v = t.cur.get(k)
        return t.base.flat[k] if v is None else v

    def __setitem__(self, key, value):
        t = self._t
        row, col = key
        t.cur[t.rows[row] * t.ncols + t.cols[col]] = value


class _Counts:
    """Stand-in for an int64 count DataFrame that only supports ``.at[row, col]``."""

    __slots__ = ("df", "rows", "cols", "ncols", "base", "cur", "at")

    def __init__(self, df):
        self.df = df
        self.rows = {r: i for i, r in enumerate(df.index)}
        self.cols = {c: j for j, c in enumerate(df.columns)}
        self.ncols = len(self.cols)
        self.base = df.to_numpy(dtype=_np.int64)
        self.cur = {}
        self.at = _At(self)

    def flush(self):
        if not self.cur:
            return
        keys = _np.fromiter(self.cur.keys(), dtype=_np.int64, count=len(self.cur))
        vals = _np.array(list(self.cur.values()), dtype=_np.int64)
        i, j = _np.divmod(keys, self.ncols)
        order = _np.argsort(j, kind="stable")
        i, j, vals = i[order], j[order], vals[order]
        cuts = _np.flatnonzero(_np.diff(j)) + 1
        for ii, jj, vv in zip(_np.split(i, cuts), _np.split(j, cuts), _np.split(vals, cuts)):
            self.df.iloc[ii, int(jj[0])] = vv
        self.cur.clear()


def _countable(df):
    return (type(df) is _pd.DataFrame and df.index.is_unique and df.columns.is_unique
            and not isinstance(df.index, _pd.MultiIndex) and not isinstance(df.columns, _pd.MultiIndex)
            and not df.index.hasnans and not df.columns.hasnans
            and len(df.columns) > 0 and all(dt == _np.int64 for dt in df.dtypes))


def _bind(name, args, kwargs):
    try:
        b = _SIG[name].bind(*args, **kwargs)
    except TypeError:
        return None
    b.apply_defaults()
    return b


def catalogue_generator_single(*args, **kwargs):
    up = _UP["catalogue_generator_single"]
    b = _bind("catalogue_generator_single", args, kwargs)
    if b is None or not b.arguments["functionFlag"]:
        return up(*args, **kwargs)
    md, dinuc = b.arguments["mutation_dict"], b.arguments["mutation_dinuc_pd_all"]
    if (type(md) is not dict or "6144" not in md or md["6144"] is dinuc
            or not _countable(md["6144"]) or not _countable(dinuc)):
        return up(*args, **kwargs)
    df6 = md["6144"]
    t6, td = _Counts(df6), _Counts(dinuc)
    md["6144"] = t6
    b.arguments["mutation_dinuc_pd_all"] = td
    try:
        res = up(*b.args, **b.kwargs)
    finally:
        if md.get("6144") is t6:
            md["6144"] = df6
        t6.flush()
        td.flush()
    if type(res) is tuple and len(res) == 5 and res[4] is td:
        res = res[:4] + (dinuc,)
    return res


def catalogue_generator_INDEL_single(*args, **kwargs):
    up = _UP["catalogue_generator_INDEL_single"]
    b = _bind("catalogue_generator_INDEL_single", args, kwargs)
    if b is None or not b.arguments["functionFlag"]:
        return up(*args, **kwargs)
    mid = b.arguments["mutation_ID"]
    if (type(mid) is not dict or not all(_countable(v) for v in mid.values())
            or len({id(v) for v in mid.values()}) != len(mid)):
        return up(*args, **kwargs)
    orig = dict(mid)
    tables = {k: _Counts(v) for k, v in orig.items()}
    mid.update(tables)
    try:
        return up(*b.args, **b.kwargs)
    finally:
        for k, t in tables.items():
            if mid.get(k) is t:
                mid[k] = orig[k]
            t.flush()


for _f in (catalogue_generator_single, catalogue_generator_INDEL_single):
    _f.__doc__ = _UP[_f.__name__].__doc__
    _f.__signature__ = _SIG[_f.__name__]


def install():
    for name, f in (("catalogue_generator_single", catalogue_generator_single),
                    ("catalogue_generator_INDEL_single", catalogue_generator_INDEL_single)):
        setattr(_mm, name, f)


def uninstall():
    for name, f in _UP.items():
        setattr(_mm, name, f)

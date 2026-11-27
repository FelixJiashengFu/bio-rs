"""Fast Jaccard graph construction for PhenoGraph (tested with 1.5.7).

PhenoGraph weights every kNN edge ``i → j`` by ``len(set(idx[i]) & set(idx[j]))`` turned into a
Jaccard coefficient. ``jaccard_kernel`` (``n_jobs=1``) does this in a Python generator per edge;
``parallel_jaccard_kernel`` (the default) does the same in a ``multiprocessing.Pool``, sending a
copy of the neighbour matrix with every task. The Rust kernel computes the same counts and the
same ``shared / (2 * k - shared)`` divisions, and the patched functions return exactly what
upstream returns: the same ``i``/``j`` arrays and a list of ``numpy.float64`` for
``jaccard_kernel``, and the same ``lil_matrix`` round trip for ``parallel_jaccard_kernel``.

Neighbour matrices that are not a 2-D integer array, are empty, or hold an index outside
``0 .. n-1`` (upstream would wrap negative indices or raise) go to PhenoGraph's own code.

``install()`` / ``uninstall()`` patch ``phenograph.core`` and ``phenograph.cluster``.
"""
import importlib as _importlib

import numpy as _np

from bio_rs._core import phenograph as _rs

_core = _importlib.import_module("phenograph.core")
_cluster = _importlib.import_module("phenograph.cluster")  # ``phenograph.cluster`` the attribute is the function

__all__ = ["install", "uninstall", "jaccard_kernel", "parallel_jaccard_kernel"]

_UP = {"jaccard_kernel": _core.jaccard_kernel, "parallel_jaccard_kernel": _core.parallel_jaccard_kernel}
_DEPS = (_core.np, _core.sp, _core.sp.lil_matrix)


def _coefficients(idx):
    """Rust Jaccard coefficients (``n × k`` float64), or ``None`` to use upstream."""
    if (type(idx) is not _np.ndarray or idx.ndim != 2 or idx.dtype.kind not in "iu"
            or (_core.np, _core.sp, _core.sp.lil_matrix) != _DEPS):
        return None
    n, k = idx.shape
    if n == 0 or k == 0 or n > 2**32 - 1 or idx.min() < 0 or idx.max() >= n:
        return None
    return _rs.jaccard(_np.ascontiguousarray(idx, dtype=_np.uint32))


def jaccard_kernel(idx):
    coef = _coefficients(idx)
    if coef is None:
        return _UP["jaccard_kernel"](idx)
    n, k = idx.shape
    i = _np.repeat(_np.arange(n), k)  # ``np.concatenate([np.tile(x, (k,)) for x in range(n)])``
    j = _np.concatenate(idx)
    return i, j, list(coef.ravel())


def parallel_jaccard_kernel(idx):
    coef = _coefficients(idx)
    if coef is None:
        return _UP["parallel_jaccard_kernel"](idx)
    n = len(idx)
    graph = _core.sp.lil_matrix((n, n), dtype=float)
    rows, data = idx.tolist(), coef.tolist()
    for r in range(n):
        graph.rows[r] = rows[r]
        graph.data[r] = data[r]
    i, j = graph.nonzero()
    s = graph.tocoo().data
    return i, j, s[s > 0]


for _f in (jaccard_kernel, parallel_jaccard_kernel):
    _f.__doc__ = _UP[_f.__name__].__doc__


def install():
    for mod in (_core, _cluster):
        mod.jaccard_kernel = jaccard_kernel
        mod.parallel_jaccard_kernel = parallel_jaccard_kernel


def uninstall():
    for mod in (_core, _cluster):
        for name, f in _UP.items():
            setattr(mod, name, f)

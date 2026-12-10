"""Faster classic GO enrichment for GOATOOLS (tested with goatools 1.6.9 and SciPy 1.18).

GOATOOLS scores every GO term with ``scipy.stats.fisher_exact`` on its 2×2 table, once per
distinct table. In SciPy's two-sided test most of the time goes to the hypergeometric pmf
(Boost) at the mode, at one end of the support and at every probe of a binary search, values
that are only ever compared with ``pmf(a) · (1 + 1e-14)``. The Rust kernel (``br-fisher``)
decides those comparisons from exact term ratios with a bound on their rounding error, and says
which branch SciPy takes and what its search finds. This module then evaluates the values the
p-value is made of (``pmf(a)`` and the ``cdf``/``sf`` tails) with SciPy's own ``hypergeom`` on
whole arrays at once, which gives the same bits as SciPy's scalar calls. Tables the kernel
cannot decide (near ties, ``pmf(a) < 1e-290``) go to ``fisher_exact`` itself. ``"less"`` and
``"greater"`` need no search and are only batched.

Every p-value is the one GOATOOLS computes, with the same type (the ``float`` ``1.0`` where
SciPy returns it, ``numpy.float64`` otherwise).

The fast path is used only when the run's ``calc_pvalue`` is GOATOOLS' own
``FisherScipyStats.calc_pvalue`` behind its ``lru_cache``, with SciPy's ``fisher_exact``, and
SciPy's ``fisher_exact``, binary search and ``hypergeom`` are unchanged and match the source this
was checked against. Anything else (another p-value function, the ``elim`` algorithm, a table
GOATOOLS would reject) runs GOATOOLS' code. A short self-test against ``fisher_exact`` runs
before the first use.

``get_terms`` (the per-gene term sets built for the population when a study object is created,
and for every study) runs its loop in Rust, looking each GO ID up once instead of once per
annotation; the sets are filled in the same order and come out identical. It needs ``assoc``
to use standard dictionary lookups and the DAG to be a GOATOOLS ``GODag``.

``install()`` / ``uninstall()`` patch ``ClassicAlgorithm.run`` and ``get_terms`` (in
``goatools.ratio`` and ``goatools.go_enrichment``).
"""
import ast as _ast
import collections as _collections
import functools as _functools
import hashlib as _hashlib
import inspect as _inspect
import textwrap as _textwrap
import types as _types
import weakref as _weakref

import numpy as _np
from goatools import go_enrichment as _goe
from goatools import pvalcalc as _pvalcalc
from goatools import ratio as _ratio
from goatools.goea.algorithms import classic as _classic
from goatools.obo_parser import GODag as _GODag
from scipy.stats import _binomtest, _stats_py

from bio_rs import _fingerprint as _fp
from bio_rs._core import fisher as _rs
from bio_rs._core import goatools as _rs_go

__all__ = ["install", "uninstall", "run", "get_terms", "fisher_pvalues", "enabled"]

_UP_RUN = _classic.ClassicAlgorithm.run
_UP_GET_TERMS = _ratio.get_terms
_FS = _pvalcalc.FisherScipyStats
_CALC, _CALC_CODE = _FS.calc_pvalue, _FS.calc_pvalue.__code__
_FISHER = _stats_py.fisher_exact
_BS = _binomtest._binary_search_for_binom_tst
_HG = _stats_py.distributions.hypergeom
_HG_NAMES = ("pmf", "cdf", "sf", "_pmf", "_cdf", "_sf", "_argcheck", "_get_support", "_shape_info")
_LRU = type(_functools.lru_cache(maxsize=None)(lambda: None))
_ALTS = ("two-sided", "less", "greater")
_GOATOOLS_SOURCES = {
    "classic": ((_UP_RUN, _CALC), "94697ac38399d724"),
    "terms": ((_UP_GET_TERMS, _ratio._chk_gene2go, _ratio._prt_log_items_found), "fc88d58c3227277b"),
}


@_functools.lru_cache(maxsize=len(_GOATOOLS_SOURCES))
def _goatools_source_ok(feature):
    functions, expected = _GOATOOLS_SOURCES[feature]
    try:
        return _fp.combined(functions) == expected
    except (OSError, TypeError, SyntaxError, IndexError):
        return False


def _deps():
    return (_FISHER.__code__, _BS.__code__, _stats_py.distributions.hypergeom, _stats_py._binary_search,
            _stats_py.np, type(_HG), tuple(getattr(type(_HG), k, None) for k in _HG_NAMES),
            any(k in vars(_HG) for k in _HG_NAMES))


_DEPS = _deps()


def _fingerprint(fn):
    """SHA-256 of a function's source without its docstring, blank lines and comment lines."""
    src = _textwrap.dedent(_inspect.getsource(fn))
    node = _ast.parse(src).body[0]
    lines = src.splitlines()
    body0 = node.body[0]
    if isinstance(body0, _ast.Expr) and isinstance(body0.value, _ast.Constant) and isinstance(body0.value.value, str):
        del lines[body0.lineno - 1:body0.end_lineno]
    keep = [ln.strip() for ln in lines if ln.strip() and not ln.strip().startswith("#")]
    return _hashlib.sha256("\n".join(keep).encode()).hexdigest()


# Source fingerprints (``fisher_exact``, ``_binary_search_for_binom_tst``) of the SciPy releases
# whose two-sided 2×2 code this module reproduces. The releases differ only in ways that do not
# reach a decided table: the r×c dispatch added in 1.15, the ``xp_capabilities`` decorator of
# 1.17, and 1.18's vectorised search, which ends an equal probe the way the scalar one returns it.
KNOWN_SOURCES = {
    ("60e1a08d5f8a1553", "baf8b271bab61555"),  # 1.11 – 1.14
    ("6abd7d1c9ecf9bcc", "baf8b271bab61555"),  # 1.15 – 1.16
    ("6e8766ecc0d071da", "baf8b271bab61555"),  # 1.17
    ("1882dfd52b3bffe2", "15ab1a251aefebd0"),  # 1.18
}


def _source_ok():
    try:
        got = (_fingerprint(_FISHER)[:16], _fingerprint(_BS)[:16])
    except (OSError, TypeError, SyntaxError, IndexError):
        return False
    return got in KNOWN_SOURCES


def _alternative(calc):
    """The Fisher alternative if ``calc`` is GOATOOLS' own memoized Fisher test, else ``None``."""
    if type(calc) is not _LRU:
        return None
    w = getattr(calc, "__wrapped__", None)
    if type(w) is not _types.MethodType or w.__func__ is not _CALC or _CALC.__code__ is not _CALC_CODE:
        return None
    obj = w.__self__
    alt = getattr(obj, "alternative", None)
    if type(obj) is not _FS or getattr(obj, "pval_fnc", None) is not _FISHER or type(alt) is not str:
        return None
    if alt not in _ALTS or _deps() != _DEPS:
        return None
    return alt


def _float(v):
    return min(v, 1.0)  # ``pvalue = min(pvalue, 1.0)``: a float 1.0 above one, else the np.float64


def fisher_pvalues(tables, alternative="two-sided"):
    """Return one Fisher p-value or ``None`` per row of an ``m × 4`` integer array.

    Each row represents ``[[a, b], [c, d]]`` and must contain non-negative counts.
    ``None`` delegates that row to SciPy. It covers unsupported SciPy versions, grand totals
    above ``2**26``, and two-sided comparisons the Rust planner cannot resolve safely.
    """
    if alternative not in _ALTS:
        raise ValueError(f"alternative must be one of {_ALTS}")
    t = _np.asarray(tables)
    if t.shape in ((0,), (0, 4)):
        return []
    if t.ndim != 2 or t.shape[1] != 4 or t.dtype.kind not in "iu" or (t < 0).any():
        raise ValueError("tables must be an m x 4 integer array of non-negative counts")
    out = [None] * len(t)
    if _deps() != _DEPS or not enabled():
        return out

    # Filter each cell before conversion and addition so uint64 and int64 counts never wrap.
    keep = _np.flatnonzero((t <= _rs.MAX_TOTAL).all(axis=1))
    t = t[keep].astype(_np.int64, copy=False)
    within = t.sum(axis=1) <= _rs.MAX_TOTAL
    for i, v in zip(keep[within].tolist(), _fisher_pvalues(t[within], alternative)):
        out[i] = v
    return out


def _fisher_pvalues(t, alternative):
    out = [None] * len(t)
    a, b, c, d = t[:, 0], t[:, 1], t[:, 2], t[:, 3]
    n1, n2, n = a + b, c + d, a + c
    tot = n1 + n2
    zero = (n == 0) | (b + d == 0) | (n1 == 0) | (n2 == 0)  # ``0 in c.sum(axis=0) or c.sum(axis=1)``
    for i in _np.flatnonzero(zero).tolist():
        out[i] = 1.0
    live = _np.flatnonzero(~zero)
    if not len(live):
        return out
    a, b, d, n1, n, tot = a[live], b[live], d[live], n1[live], n[live], tot[live]
    if alternative == "less":
        vals = _HG.cdf(a, tot, n1, n)
    elif alternative == "greater":
        vals = _HG.cdf(b, tot, n1, b + d)
    else:
        vals = None
    if vals is not None:
        for i, v in zip(live.tolist(), list(_np.atleast_1d(vals))):
            out[i] = _float(v)
        return out
    pexact = _np.atleast_1d(_HG.pmf(a, tot, n1, n)).astype(_np.float64, copy=False)
    codes, guess = _rs.plan(t[live], pexact)
    res = [None] * len(live)
    for j in _np.flatnonzero(codes == 1).tolist():
        res[j] = 1.0
    low = _np.flatnonzero((codes == 2) | (codes == 3))
    if len(low):
        plower = list(_np.atleast_1d(_HG.cdf(a[low], tot[low], n1[low], n[low])))
        tail_at = _np.flatnonzero(codes[low] == 3)
        tails = {}
        if len(tail_at):
            sel = low[tail_at]
            tails = dict(zip(tail_at.tolist(), list(_np.atleast_1d(_HG.sf(guess[sel], tot[sel], n1[sel], n[sel])))))
        for k, j in enumerate(low.tolist()):
            res[j] = _float(plower[k] + tails[k]) if k in tails else plower[k]
    up = _np.flatnonzero((codes == 4) | (codes == 5))
    if len(up):
        pupper = list(_np.atleast_1d(_HG.sf(a[up] - 1, tot[up], n1[up], n[up])))
        tail_at = _np.flatnonzero(codes[up] == 5)
        tails = {}
        if len(tail_at):
            sel = up[tail_at]
            tails = dict(zip(tail_at.tolist(), list(_np.atleast_1d(_HG.cdf(guess[sel], tot[sel], n1[sel], n[sel])))))
        for k, j in enumerate(up.tolist()):
            res[j] = _float(pupper[k] + tails[k]) if k in tails else pupper[k]
    for j, i in enumerate(live.tolist()):
        out[i] = res[j]
    return out


_STATE = {}


def _same(x, y):
    return type(x) is type(y) and _np.float64(x).tobytes() == _np.float64(y).tobytes()


def _selftest():
    """Compare with ``fisher_exact`` on tables that reach every branch."""
    rng = _np.random.default_rng(20261127)
    tabs = [[0, 0, 1, 5], [8, 2, 1, 5], [3, 3, 3, 3], [1, 9, 11, 3], [10, 0, 0, 10], [0, 7, 3, 0],
            [2, 30, 1, 400], [40, 2, 300, 9000], [0, 40, 60, 9000], [12, 388, 500, 19100]]
    tabs += rng.integers(0, 40, (150, 4)).tolist()
    tabs += rng.integers(0, 3000, (15, 4)).tolist()
    seen = set()
    for alt in _ALTS:
        got = _fisher_pvalues(_np.array(tabs, dtype=_np.int64), alt)
        for tab, g in zip(tabs, got):
            if g is None:
                continue
            seen.add((alt, type(g)))
            if not _same(g, _FISHER([tab[:2], tab[2:]], alternative=alt)[1]):
                return False
    return ("two-sided", float) in seen and ("two-sided", _np.float64) in seen


def enabled():
    """True if SciPy's code is the checked version and the self-test passed (computed once)."""
    if "ok" not in _STATE:
        try:
            _STATE["ok"] = _source_ok() and _selftest()
        except Exception:
            _STATE["ok"] = False
    return _STATE["ok"]


_CACHE = _weakref.WeakKeyDictionary()


def run(self, ctx):
    calc = ctx.calc_pvalue
    study_n, pop_n = ctx.study_n, ctx.pop_n
    alt = _alternative(calc)
    if (alt is None or not _goatools_source_ok("classic") or type(study_n) is not int or type(pop_n) is not int
            or not 0 <= study_n <= pop_n <= _rs.MAX_TOTAL or not enabled()):
        return _UP_RUN(self, ctx)
    goids = list(ctx.goids)
    go2studyitems, go2popitems = ctx.go2studyitems, ctx.go2popitems
    empty = set()
    keys = [(len(go2studyitems.get(g, empty)), len(go2popitems.get(g, empty))) for g in goids]
    alternatives = _CACHE.setdefault(calc, {})
    store = alternatives.setdefault(alt, {})
    todo = list(dict.fromkeys(k for k in keys if (k[0], study_n, k[1], pop_n) not in store))
    if todo:
        tabs = _np.array([(s, study_n - s, p - s, pop_n - p - study_n + s) for s, p in todo], dtype=_np.int64)
        if (tabs < 0).any():  # GOATOOLS asserts, or fisher_exact raises: let it
            return _UP_RUN(self, ctx._replace(goids=goids) if hasattr(ctx, "_replace") else ctx)
        for (s, p), v in zip(todo, fisher_pvalues(tabs, alt)):
            store[(s, study_n, p, pop_n)] = calc(s, study_n, p, pop_n) if v is None else v
    go2pval = {g: store[(s, study_n, p, pop_n)] for g, (s, p) in zip(goids, keys)}
    return _classic.GoeaAlgoResult(go2pval=go2pval, go2flds={})


run.__doc__ = _UP_RUN.__doc__
run.__qualname__ = _UP_RUN.__qualname__


def _plain(d):
    t = type(d)
    return isinstance(d, dict) and t.__getitem__ is dict.__getitem__ and t.__contains__ is dict.__contains__


def get_terms(desc, geneset, assoc, obo_dag, log):
    if (not _goatools_source_ok("terms") or not _plain(assoc) or type(obo_dag) is not _GODag
            or _ratio.defaultdict is not _collections.defaultdict):
        return _UP_GET_TERMS(desc, geneset, assoc, obo_dag, log)
    _ratio._chk_gene2go(assoc)
    term2itemids = _ratio.defaultdict(set)
    genes = [g for g in geneset if g in assoc]
    _rs_go.term_items(genes, assoc, obo_dag, term2itemids)
    if log is not None:
        _ratio._prt_log_items_found(log, desc, genes, geneset)
    return term2itemids


get_terms.__doc__ = _UP_GET_TERMS.__doc__


def install():
    _classic.ClassicAlgorithm.run = run
    _ratio.get_terms = _goe.get_terms = get_terms


def uninstall():
    _classic.ClassicAlgorithm.run = _UP_RUN
    _ratio.get_terms = _goe.get_terms = _UP_GET_TERMS

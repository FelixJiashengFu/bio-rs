import contextlib
import io
import random

import numpy as np
import pytest

goatools = pytest.importorskip("goatools")
from goatools.go_enrichment import GOEnrichmentStudy  # noqa: E402
from goatools.goea.algorithms import classic  # noqa: E402
from goatools.goea.algorithms.base import GoeaContext  # noqa: E402
from goatools.obo_parser import GODag  # noqa: E402
from scipy.stats import fisher_exact  # noqa: E402

from bio_rs import goatools as bg  # noqa: E402


@pytest.fixture(autouse=True)
def _restore():
    yield
    bg.uninstall()


def same(x, y):
    return type(x) is type(y) and np.float64(x).tobytes() == np.float64(y).tobytes()


def tables(seed, m):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(m):
        pop = int(rng.choice([12, 60, 300, 2000, 20000, 45000]))
        sn = int(rng.integers(1, min(pop, 3000) + 1))
        pc = int(min(pop, max(1, rng.pareto(1.0) * 5)))
        sc = int(rng.integers(max(0, pc - (pop - sn)), min(pc, sn) + 1))
        out.append([sc, sn - sc, pc - sc, pop - pc - sn + sc])
    return out


def upstream(t, alt):
    return fisher_exact([t[:2], t[2:]], alternative=alt)[1]


@pytest.mark.parametrize("alt", ["two-sided", "less", "greater"])
@pytest.mark.parametrize("seed", range(3))
def test_fisher_pvalues_bit_identical(alt, seed):
    tabs = tables(seed, 1500)
    tabs += np.random.default_rng(seed).integers(0, 25, (500, 4)).tolist()
    got = bg.fisher_pvalues(np.array(tabs), alt)
    decided = 0
    for t, g in zip(tabs, got):
        if g is not None:
            decided += 1
            assert same(g, upstream(t, alt)), t
    assert decided > 0.95 * len(tabs)  # small tables often have exact ties, left to SciPy
    big = [g for t, g in zip(tabs, got) if sum(t) >= 2000]
    assert sum(g is not None for g in big) > 0.995 * len(big)


def test_every_branch_is_reached():
    tabs = np.array(tables(7, 3000) + np.random.default_rng(7).integers(0, 25, (1000, 4)).tolist())
    keep = (tabs[:, 0] + tabs[:, 1] > 0) & (tabs[:, 2] + tabs[:, 3] > 0) & (tabs[:, 0] + tabs[:, 2] > 0) & (tabs[:, 1] + tabs[:, 3] > 0)
    tabs = tabs[keep]
    a, n1, n = tabs[:, 0], tabs[:, 0] + tabs[:, 1], tabs[:, 0] + tabs[:, 2]
    pexact = bg._HG.pmf(a, tabs.sum(1), n1, n)
    codes, _ = bg._rs.plan(np.ascontiguousarray(tabs), pexact)
    assert set(np.unique(codes).tolist()) == {0, 1, 2, 3, 4, 5}


def test_near_ties_are_left_to_scipy():
    # symmetric distributions: pmf(x) == pmf(n - x) mathematically, so the search meets a tie
    tabs = [[1, 5, 5, 1], [2, 8, 8, 2], [0, 6, 6, 0], [3, 17, 17, 3], [1, 4, 4, 1]]
    got = bg.fisher_pvalues(np.array(tabs), "two-sided")
    assert all(g is None for g in got)


def test_zero_margins_and_tiny_pexact():
    tabs = [[0, 0, 1, 5], [0, 7, 0, 3], [4, 0, 6, 0], [0, 0, 0, 9], [400, 0, 0, 44600], [0, 300, 300, 0]]
    got = bg.fisher_pvalues(np.array(tabs), "two-sided")
    for t, g in zip(tabs, got):
        if g is not None:
            assert same(g, upstream(t, "two-sided"))
    assert got[4] is None  # pmf(a) underflows: SciPy decides
    assert got[0] == 1.0 and type(got[0]) is float


def test_sources_known_and_enabled():
    assert bg._source_ok()
    assert bg.enabled()
    assert bg._goatools_source_ok("classic")
    assert bg._goatools_source_ok("terms")


@pytest.mark.parametrize("bad", [[[1, 2, 3, 4, 5]], [1, 2, 3, 4], [[1.5, 2, 3, 4]], [[-1, 1, 0, 1]]])
def test_fisher_rejects_invalid_counts(bad):
    with pytest.raises(ValueError, match="integer array of non-negative counts"):
        bg.fisher_pvalues(bad)


def test_fisher_rejects_unknown_alternative():
    with pytest.raises(ValueError, match="alternative"):
        bg.fisher_pvalues([[8, 2, 1, 5]], "other")


@pytest.mark.parametrize("alt", ["two-sided", "less", "greater"])
def test_fisher_leaves_large_counts_to_scipy(alt):
    counts = [[8, 2, 1, 5], [np.iinfo(np.uint64).max, 0, 1, 0], [bg._rs.MAX_TOTAL, 1, 0, 0]]
    got = bg.fisher_pvalues(np.array(counts, dtype=np.uint64), alt)
    assert same(got[0], upstream(counts[0], alt))
    assert got[1:] == [None, None]


def test_fisher_unknown_scipy_delegates_all_rows(monkeypatch):
    monkeypatch.setattr(bg, "_STATE", {})
    monkeypatch.setattr(bg, "KNOWN_SOURCES", set())
    assert bg.fisher_pvalues([[8, 2, 1, 5]]) == [None]


# ----------------------------------------------------------------------------- GO enrichment


def obo_text(n_terms=2500, seed=0):
    rnd = random.Random(seed)
    out = ["format-version: 1.2", "data-version: releases/2026-01-01", "ontology: go", ""]
    levels, tid = [], 0
    for size in [1, 6, 30, 120, 300, 500, 600, 943]:
        levels.append(list(range(tid, tid + size)))
        tid += size
    for L, ids in enumerate(levels):
        for pos, i in enumerate(ids):
            t = ["[Term]", f"id: GO:{i:07d}", f"name: term {i}", "namespace: biological_process"]
            if i % 97 == 5:
                t.append(f"alt_id: GO:{9000000 + i:07d}")
            if L:
                up = levels[L - 1]
                c = int(pos / len(ids) * len(up))
                for p in sorted({up[min(len(up) - 1, max(0, c + rnd.randint(-2, 2)))] for _ in range(rnd.choice([1, 1, 2, 3]))}):
                    t.append(f"is_a: GO:{p:07d} ! term {p}")
            out += t + [""]
    return "\n".join(out) + "\n"


@pytest.fixture(scope="module")
def godata(tmp_path_factory):
    path = tmp_path_factory.mktemp("go") / "small.obo"
    path.write_text(obo_text())
    with contextlib.redirect_stdout(io.StringIO()):
        dag = GODag(str(path))
    rnd = random.Random(3)
    terms = sorted(t for t, rec in dag.items() if rec.depth >= 3)
    alts = [f"GO:{9000000 + i:07d}" for i in range(2500) if i % 97 == 5]
    genes = [f"G{i:05d}" for i in range(3000)]
    assoc = {}
    for g in genes:
        s = set(rnd.sample(terms, 1 + int(rnd.expovariate(1 / 4))))
        if rnd.random() < 0.05:
            s.add(rnd.choice(alts))
        if rnd.random() < 0.03:
            s.add("GO:0999999")  # not in the DAG
        assoc[g] = s
    return genes, assoc, dag


def study_of(genes, assoc, size, seed):
    rnd = random.Random(seed)
    hot = rnd.sample(sorted({t for s in assoc.values() for t in s}), 4)
    pool = [g for g in genes if assoc[g] & set(hot)]
    s = set(rnd.sample(pool, min(len(pool), size // 3)))
    return s | set(rnd.sample(genes, size - len(s)))


def records(res):
    out = []
    for r in res:
        ps = tuple((k, type(v), np.float64(v).tobytes()) for k, v in sorted(vars(r).items())
                   if k.startswith("p_") and isinstance(v, (float, np.floating)))
        out.append((r.GO, r.study_count, r.pop_count, r.ratio_in_study, r.ratio_in_pop, ps,
                    list(r.study_items), list(r.pop_items)))
    return out


def both(genes, assoc, dag, study, seed=0, **kw):
    """(upstream, patched) results of the same study, with identical random state."""
    out = []
    for patched in (False, True):
        (bg.install if patched else bg.uninstall)()
        a = {k: set(v) for k, v in assoc.items()}
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            g = GOEnrichmentStudy(genes, a, dag, log=None, **kw)
            random.seed(seed)
            out.append(records(g.run_study(study, log=None)))
    bg.uninstall()
    return out


@pytest.mark.parametrize("kw", [
    dict(methods=["fdr_bh", "bonferroni"]),
    dict(methods=["holm"], alternative="greater"),
    dict(methods=["sidak"], alternative="less"),
    dict(methods=["fdr_bh"], propagate_counts=False),
    dict(methods=["bonferroni"], algorithm="elim"),
])
@pytest.mark.parametrize("size", [40, 600])
def test_run_study_identical(godata, kw, size, monkeypatch):
    genes, assoc, dag = godata
    study = study_of(genes, assoc, size, size)
    used = []
    real = bg.fisher_pvalues
    monkeypatch.setattr(bg, "fisher_pvalues", lambda t, alt: used.append(len(t)) or real(t, alt))
    up, fast = both(genes, assoc, dag, study, **kw)
    assert up == fast and len(up) > 100
    assert bool(used) == (kw.get("algorithm") != "elim")  # elim scores terms one by one upstream


def test_resampled_fdr_identical(godata):
    genes, assoc, dag = godata
    study = study_of(genes, assoc, 150, 11)
    orig = GOEnrichmentStudy._get_pval_null
    try:  # 500 resamples are slow upstream; 25 exercise the shared cache just as well
        GOEnrichmentStudy._get_pval_null = lambda self, goids, n: orig(self, goids, n, num_samples=25)
        up, fast = both(genes, assoc, dag, study, seed=5, methods=["fdr"])
    finally:
        GOEnrichmentStudy._get_pval_null = orig
    assert up == fast


def test_study_outside_population(godata):
    genes, assoc, dag = godata
    study = set(genes[:50]) | {"NOT_A_GENE"}
    up, fast = both(genes, assoc, dag, study, methods=["fdr_bh"])
    assert up == fast


class _Ctx:
    def __init__(self, **kw):
        self.__dict__.update(kw)


def test_rejected_tables_raise_like_upstream(godata):
    genes, assoc, dag = godata
    g = GOEnrichmentStudy(genes, {k: set(v) for k, v in assoc.items()}, dag, log=None, methods=["fdr_bh"])
    ctx_kw = dict(goids={"GO:0000001", "GO:0000002"}, go2studyitems={"GO:0000001": set("abcdef")},
                  go2popitems={"GO:0000001": set("ab"), "GO:0000002": set("xyz")}, study_ids=set("abcdef"),
                  study_n=6, pop_n=3000, godag=dag, relationships=None, propagate_counts=True, log=None)
    errs = []
    for patched in (False, True):
        (bg.install if patched else bg.uninstall)()
        from functools import lru_cache
        ctx = GoeaContext(calc_pvalue=lru_cache(maxsize=None)(g.pval_obj.calc_pvalue), **ctx_kw)
        with pytest.raises(AssertionError) as e:
            classic.ClassicAlgorithm().run(ctx)
        errs.append(str(e.value))
    assert errs[0] == errs[1]


def test_batch_cache_respects_fisher_alternative():
    from functools import lru_cache

    function = bg._FS("fisher_scipy_stats", None, alternative="less")
    calc = lru_cache(maxsize=None)(function.calc_pvalue)
    ctx = _Ctx(goids=["term"], go2studyitems={"term": set(range(8))}, go2popitems={"term": set(range(9))},
               study_n=10, pop_n=16, calc_pvalue=calc)
    algorithm = classic.ClassicAlgorithm()
    assert same(bg.run(algorithm, ctx).go2pval["term"], upstream([8, 2, 1, 5], "less"))
    function.alternative = "greater"
    calc.cache_clear()
    assert same(bg.run(algorithm, ctx).go2pval["term"], upstream([8, 2, 1, 5], "greater"))


def test_foreign_pvalue_functions_fall_back(godata, monkeypatch):
    genes, assoc, dag = godata
    calls = []
    monkeypatch.setattr(bg._rs, "plan", lambda *a: calls.append(1))
    study = study_of(genes, assoc, 100, 2)

    class Mine(bg._FS):
        pass

    for tweak in ("subclass", "plain_function", "no_cache"):
        g = GOEnrichmentStudy(genes, {k: set(v) for k, v in assoc.items()}, dag, log=None, methods=["fdr_bh"])
        if tweak == "subclass":
            g.pval_obj = Mine("fisher_scipy_stats", None)
        elif tweak == "plain_function":
            g.pval_obj.pval_fnc = lambda t, alternative: fisher_exact(t, alternative=alternative)
        bg.uninstall()
        r1 = records(g.run_study(study, log=None))
        bg.install()
        if tweak == "no_cache":
            ctx_run = classic.ClassicAlgorithm.run
            monkeypatch.setattr(g, "_score_terms", lambda goids, gs, si, calc, log: ctx_run(
                g.algorithm, GoeaContext(goids, gs, g.go2popitems, si, len(si), g.pop_n, g.obo_dag,
                                                 None, True, calc.__wrapped__, log)))
        r2 = records(g.run_study(study, log=None))
        assert r1 == r2
    assert calls == []


def test_get_terms_identical(godata):
    genes, assoc, dag = godata
    a = {k: set(v) for k, v in assoc.items()}
    for geneset in (set(genes), genes[::-1], genes[:7] + ["missing"], set()):
        want = bg._UP_GET_TERMS("population", geneset, a, dag, None)
        got = bg.get_terms("population", geneset, a, dag, None)
        assert type(got) is type(want) and got.default_factory is want.default_factory
        assert list(got) == list(want)
        assert all(list(got[k]) == list(want[k]) for k in want)
    log1, log2 = io.StringIO(), io.StringIO()
    bg._UP_GET_TERMS("study", genes[:30], a, dag, log1)
    bg.get_terms("study", genes[:30], a, dag, log2)
    assert log1.getvalue() == log2.getvalue()
    with pytest.raises(RuntimeError):
        bg.get_terms("study", genes, {}, dag, None)


def test_get_terms_falls_back_for_custom_mappings(godata, monkeypatch):
    genes, assoc, dag = godata
    calls = []
    monkeypatch.setattr(bg._rs_go, "term_items", lambda *a: calls.append(1))

    class Loud(dict):
        def __getitem__(self, k):
            return dict.__getitem__(self, k)

    a = Loud({k: set(v) for k, v in assoc.items()})
    want = bg._UP_GET_TERMS("population", genes, a, dag, None)
    got = bg.get_terms("population", genes, a, dag, None)
    assert list(got) == list(want) and calls == []


def test_install_uninstall():
    from goatools import go_enrichment, ratio
    bg.install()
    assert classic.ClassicAlgorithm.run is bg.run and ratio.get_terms is bg.get_terms is go_enrichment.get_terms
    bg.uninstall()
    assert classic.ClassicAlgorithm.run is bg._UP_RUN and ratio.get_terms is bg._UP_GET_TERMS
    assert go_enrichment.get_terms is bg._UP_GET_TERMS

import contextlib
import importlib
import io

import numpy as np
import pytest

phenograph = pytest.importorskip("phenograph")
core = importlib.import_module("phenograph.core")
pcluster = importlib.import_module("phenograph.cluster")

from bio_rs import phenograph as bp  # noqa: E402


@pytest.fixture(autouse=True)
def _restore():
    yield
    bp.uninstall()


def same(a, b):
    assert type(a) is type(b)
    if isinstance(a, np.ndarray):
        assert a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes()
    elif isinstance(a, list):
        assert len(a) == len(b)
        assert all(type(x) is type(y) and np.asarray(x).tobytes() == np.asarray(y).tobytes() for x, y in zip(a, b))
    else:
        assert a == b


def outcome(fn, idx):
    try:
        return ("ok", fn(idx))
    except Exception as e:  # noqa: BLE001
        return ("err", type(e).__name__)


def check(idx, parallel=True):
    names = ("jaccard_kernel", "parallel_jaccard_kernel") if parallel else ("jaccard_kernel",)
    for name in names:
        want = outcome(bp._UP[name], idx)
        got = outcome(getattr(bp, name), idx)
        assert got[0] == want[0]
        if want[0] == "ok":
            for a, b in zip(got[1], want[1]):
                same(a, b)
        else:
            assert got == want


def knn(n, k, seed):
    rng = np.random.default_rng(seed)
    data = rng.normal(0, 1, (n, 5)) + rng.integers(0, 4, n)[:, None] * 3
    with contextlib.redirect_stdout(io.StringIO()):
        return core.find_neighbors(data, k=k, n_jobs=1)[1]


@pytest.mark.parametrize("seed", range(3))
def test_real_knn_matrices(seed):
    idx = knn(300, 15, seed)
    assert idx.dtype == np.int32
    check(idx)


def test_random_matrices_with_repeats_and_dtypes():
    rng = np.random.default_rng(5)
    for trial in range(60):
        n, k = int(rng.integers(1, 40)), int(rng.integers(1, 9))
        idx = rng.integers(0, n, (n, k))
        dtype = [np.int64, np.int32, np.uint16, np.uint64, np.int8][trial % 5]
        if n <= np.iinfo(dtype).max:
            check(idx.astype(dtype), parallel=trial % 6 == 0)


def test_non_contiguous_input():
    idx = knn(200, 20, 9)[:, ::2]
    assert not idx.flags.c_contiguous
    check(idx)


def test_unrecognized_kernel_uses_upstream(monkeypatch):
    idx = knn(20, 4, 5)
    monkeypatch.setattr(bp, "_source_ok", lambda kernel: False)
    monkeypatch.setattr(bp._rs, "jaccard", lambda a: pytest.fail("unrecognized kernel called Rust"))
    assert not bp.enabled()
    check(idx, parallel=False)


def test_changed_parallel_helper_uses_upstream(monkeypatch):
    idx = knn(20, 4, 5)
    target = object()
    assert bp.enabled()
    monkeypatch.setattr(core, "calc_jaccard", lambda i, idx: None)
    monkeypatch.setitem(bp._UP, "parallel_jaccard_kernel", lambda idx: target)
    assert bp.parallel_jaccard_kernel(idx) is target
    assert bp.enabled("serial") and not bp.enabled("parallel")


@pytest.mark.parametrize("bad", ["negative", "too_large", "float", "list", "empty_rows", "k0", "3d"])
def test_falls_back(bad, monkeypatch):
    idx = knn(50, 6, 1)
    if bad == "negative":
        idx = idx.copy()
        idx[3, 2] = -1  # upstream wraps this to the last row
    elif bad == "too_large":
        idx = idx.copy()
        idx[0, 0] = 50
    elif bad == "float":
        idx = idx.astype(float)
    elif bad == "list":
        idx = idx.tolist()
    elif bad == "empty_rows":
        idx = idx[:0]
    elif bad == "k0":
        idx = idx[:, :0]
    elif bad == "3d":
        idx = idx[None]
    calls = []
    monkeypatch.setattr(bp._rs, "jaccard", lambda a: calls.append(1))
    if bad not in ("empty_rows", "k0", "list", "3d"):
        check(idx, parallel=False)
    else:
        for name in ("jaccard_kernel",):
            want, got = outcome(bp._UP[name], idx), outcome(getattr(bp, name), idx)
            assert got[0] == want[0]
    assert calls == []


@pytest.mark.parametrize("kw", [dict(n_jobs=1), dict(n_jobs=-1), dict(n_jobs=1, directed=True),
                                dict(n_jobs=1, prune=True), dict(n_jobs=1, clustering_algo=None)])
def test_cluster_identical(kw):
    rng = np.random.default_rng(3)
    data = rng.normal(0, 1, (1500, 10)) + rng.integers(0, 5, 1500)[:, None] * 2
    kw = {"k": 20, "clustering_algo": "leiden", "seed": 0, **kw}
    with contextlib.redirect_stdout(io.StringIO()):
        bp.uninstall()
        c1, g1, q1 = phenograph.cluster(data, **kw)
        bp.install()
        c2, g2, q2 = phenograph.cluster(data, **kw)
    assert q1 == q2
    assert type(c1) is type(c2) and np.asarray(c1).tobytes() == np.asarray(c2).tobytes()
    assert g1.format == g2.format and g1.shape == g2.shape
    for attr in ("row", "col", "data"):
        same(getattr(g1, attr), getattr(g2, attr))


def test_install_uninstall():
    bp.install()
    assert pcluster.jaccard_kernel is bp.jaccard_kernel and core.parallel_jaccard_kernel is bp.parallel_jaccard_kernel
    bp.uninstall()
    assert pcluster.jaccard_kernel is bp._UP["jaccard_kernel"]
    assert core.parallel_jaccard_kernel is bp._UP["parallel_jaccard_kernel"]

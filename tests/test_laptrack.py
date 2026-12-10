import numpy as np
import pytest

pytest.importorskip("laptrack")
import networkx as nx  # noqa: E402
import pandas as pd  # noqa: E402
import laptrack  # noqa: E402
from laptrack import LapTrack  # noqa: E402
from laptrack import _tracking as tr  # noqa: E402
from laptrack import data_conversion as dc  # noqa: E402

from bio_rs import laptrack as bl  # noqa: E402

HAS_CONVERSION = bl._UP["tree_to_dataframe"] is not None


@pytest.fixture(autouse=True)
def _restore():
    yield
    bl.uninstall()


def make_coords(seed, frames=16, points=14, gap=0.12, split_at=(), merge_at=(), dim=2, dtype=np.float64, empty=()):
    rng = np.random.default_rng(seed)
    pos = rng.uniform(0, 60, (points, dim))
    out = []
    for f in range(frames):
        pos = pos + rng.normal(0, 1.5, pos.shape)
        if f in split_at:  # a point divides into two close ones
            pos = np.vstack([pos, pos[0] + rng.normal(0, 1.0, dim)])
        if f in merge_at and len(pos) > 3:  # two points come together
            pos = np.delete(pos, 1, axis=0)
            pos[0] = pos[0] + 0.5
        keep = rng.random(len(pos)) > gap
        out.append(np.empty((0, dim), dtype) if f in empty else pos[keep].astype(dtype))
    return out


def graph_key(tree):
    """Everything about a tree that a user can observe: nodes, edges and neighbours, in order, with types."""
    return repr((list(tree.nodes), list(tree.edges), {n: list(tree.adj[n]) for n in tree.nodes},
                 type(tree).__name__))


def frames_identical(a, b):
    assert list(a.columns) == list(b.columns)
    assert a.dtypes.equals(b.dtypes)
    assert a.index.equals(b.index)
    assert list(a.index.names) == list(b.index.names)
    assert a.index.dtype == b.index.dtype if not isinstance(a.index, pd.MultiIndex) else True
    pd.testing.assert_frame_equal(a, b, check_exact=True)


def predict_both(lt, coords, **kwargs):
    bl.uninstall()
    want = lt.predict(coords, **kwargs)
    bl.install()
    got = lt.predict(coords, **kwargs)
    bl.uninstall()
    return want, got


CONFIGS = [
    dict(splitting_cutoff=False, merging_cutoff=False),
    dict(splitting_cutoff=20, merging_cutoff=20),
    dict(splitting_cutoff=20, merging_cutoff=False, gap_closing_max_frame_count=3),
    dict(splitting_cutoff=False, merging_cutoff=20, gap_closing_max_frame_count=1),
    dict(gap_closing_cutoff=False, splitting_cutoff=20, merging_cutoff=20),
    dict(metric="euclidean", cutoff=5, gap_closing_metric="euclidean",
         gap_closing_cutoff=5, splitting_metric="cityblock", splitting_cutoff=6,
         merging_metric="chebyshev", merging_cutoff=4),
    dict(splitting_cutoff=20, merging_cutoff=20, alternative_cost_percentile=50,
         alternative_cost_factor=1.5, segment_start_cost=30, segment_end_cost=30),
]


def lap(**kwargs):
    base = dict(cutoff=25, gap_closing_cutoff=25, gap_closing_max_frame_count=2)
    base.update(kwargs)
    return LapTrack(**base)


def test_sources_known_and_selftests_pass():
    assert bl._source_ok("tracking") and bl.enabled("tracking")
    if HAS_CONVERSION:
        assert bl._source_ok("conversion") and bl.enabled("conversion")
        assert bl.enabled()
    else:
        assert bl.enabled("tracking") and not bl.enabled("conversion")


@pytest.mark.parametrize("config", range(len(CONFIGS)))
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_predict_is_identical(config, seed):
    coords = make_coords(seed, split_at=(5, 9), merge_at=(7, 12), gap=0.15)
    want, got = predict_both(lap(**CONFIGS[config]), coords)
    assert graph_key(want) == graph_key(got)


def test_splits_and_merges_are_exercised():
    seen_split = seen_merge = False
    for seed in range(1, 6):
        coords = make_coords(seed, split_at=(5, 9), merge_at=(7, 12))
        tree = lap(**CONFIGS[1]).predict(coords)
        seen_split |= any(tree.out_degree(n) > 1 for n in tree.nodes)
        seen_merge |= any(tree.in_degree(n) > 1 for n in tree.nodes)
    assert seen_split and seen_merge


@pytest.mark.parametrize("kwargs", [
    dict(dim=1), dict(dim=3), dict(dtype=np.float32), dict(dtype=np.int64),
    dict(empty=(0, 6, 15)), dict(frames=2, points=3), dict(points=1), dict(gap=0.7),
])
def test_predict_input_variants(kwargs):
    coords = make_coords(11, **kwargs)
    want, got = predict_both(lap(**CONFIGS[1]), coords)
    assert graph_key(want) == graph_key(got)


def test_predict_mixed_dtypes_falls_back_and_is_identical():
    coords = make_coords(5)
    coords = [c.astype(np.float32) if i % 3 == 0 else c for i, c in enumerate(coords)]
    want, got = predict_both(lap(**CONFIGS[1]), coords)
    assert graph_key(want) == graph_key(got)


def test_predict_callable_metric():
    def metric(a, b):
        return float(np.abs(a - b).sum() ** 2)

    lt = lap(metric=metric, gap_closing_metric=metric, splitting_metric=metric,
             merging_metric=metric, splitting_cutoff=30, merging_cutoff=30)
    coords = make_coords(8, frames=8, points=8, split_at=(3,), merge_at=(5,))
    want, got = predict_both(lt, coords)
    assert graph_key(want) == graph_key(got)


def test_predict_with_connected_edges():
    coords = make_coords(21, frames=10, points=10)
    edges = [((2, 0), (3, 0)), ((2, 1), (3, 1)), ((3, 1), (4, 1))]
    for validation in (True, False):
        want, got = predict_both(lap(**CONFIGS[1]), coords, connected_edges=edges, split_merge_validation=validation)
        assert graph_key(want) == graph_key(got)
    split = [((3, 2), (4, 2)), ((3, 2), (4, 3))]
    want, got = predict_both(lap(**CONFIGS[1]), coords, connected_edges=split)
    assert graph_key(want) == graph_key(got)


def tables(lt, coords):
    tree = lt.predict(coords)
    return tree, dc.tree_to_dataframe(tree, coords)


@pytest.mark.skipif(not HAS_CONVERSION, reason="LapTrack 0.17.0 converts trees with other code")
@pytest.mark.parametrize("seed", [1, 2, 3, 4])
def test_tree_to_dataframe_with_coords(seed):
    coords = make_coords(seed, split_at=(5, 9), merge_at=(7, 12), gap=0.15)
    tree = lap(**CONFIGS[1]).predict(coords)
    bl.uninstall()
    want = dc.tree_to_dataframe(tree, coords)
    bl.install()
    got = dc.tree_to_dataframe(tree, coords)
    assert dc.tree_to_dataframe is bl.tree_to_dataframe and tr.tree_to_dataframe is bl.tree_to_dataframe
    for w, g in zip(want, got):
        frames_identical(w, g)
    assert len(want[1]) or len(want[2])  # splits or merges present


@pytest.mark.skipif(not HAS_CONVERSION, reason="LapTrack 0.17.0 converts trees with other code")
def test_tree_to_dataframe_without_coords_and_with_dataframe():
    coords = make_coords(7, split_at=(4,), merge_at=(8,))
    tree = lap(**CONFIGS[1]).predict(coords)
    bl.uninstall()
    want_plain = dc.tree_to_dataframe(tree)
    nodes = sorted(tree.nodes, key=lambda n: (n[1], n[0]))  # a different order than the tree's
    df = pd.DataFrame({"a": np.arange(len(nodes)), "b": [f"s{i}" for i in range(len(nodes))]})
    want_df = dc.tree_to_dataframe(tree, dataframe=df, frame_index=nodes)
    bl.install()
    got_plain = dc.tree_to_dataframe(tree)
    got_df = dc.tree_to_dataframe(tree, dataframe=df, frame_index=nodes)
    for w, g in list(zip(want_plain, got_plain)) + list(zip(want_df, got_df)):
        frames_identical(w, g)


@pytest.mark.skipif(not HAS_CONVERSION, reason="LapTrack 0.17.0 converts trees with other code")
@pytest.mark.parametrize("config", [0, 1, 2])
def test_predict_dataframe_is_identical(config):
    coords = make_coords(31, frames=18, points=16, split_at=(6,), merge_at=(11,), gap=0.1)
    rows = [(f, c[0], c[1], f"label{f}-{i}") for f, frame in enumerate(coords) for i, c in enumerate(frame)]
    df = pd.DataFrame(rows, columns=["frame", "x", "y", "label"])
    lt = lap(**CONFIGS[config])
    for only in (True, False):
        bl.uninstall()
        want = lt.predict_dataframe(df.copy(), ["x", "y"], only_coordinate_cols=only)
        bl.install()
        got = lt.predict_dataframe(df.copy(), ["x", "y"], only_coordinate_cols=only)
        bl.uninstall()
        for w, g in zip(want, got):
            frames_identical(w, g)


@pytest.mark.skipif(not HAS_CONVERSION, reason="LapTrack 0.17.0 converts trees with other code")
def test_tree_to_dataframe_errors_are_the_same():
    coords = make_coords(3, frames=6, points=5)
    tree = lap().predict(coords)
    df = pd.DataFrame({"a": range(len(tree.nodes))})
    cases = [
        dict(dataframe=df, frame_index=None),
        dict(dataframe=df, frame_index=[(0, i) for i in range(len(tree.nodes))]),
        dict(dataframe=df.iloc[:-1], frame_index=list(tree.nodes)),
        dict(dataframe=df.assign(__frame=1), frame_index=list(tree.nodes)),
    ]

    def outcome(**kwargs):
        try:
            return "ok", dc.tree_to_dataframe(tree, **kwargs)
        except Exception as e:  # noqa: BLE001
            return type(e), str(e)

    for kwargs in cases:
        bl.uninstall()
        want = outcome(**kwargs)
        bl.install()
        got = outcome(**kwargs)
        assert want == got and want[0] is not None
    for installed in (False, True):
        bl.install() if installed else bl.uninstall()
        with pytest.raises(IndexError):
            dc.tree_to_dataframe(nx.DiGraph())


def test_install_and_uninstall_restore_everything():
    def state():
        return (tr._get_segment_df, LapTrack._get_gap_closing_matrix, LapTrack._get_splitting_merging_candidates,
                LapTrack._link_gap_split_merge_from_matrix,
                dc.tree_to_dataframe if HAS_CONVERSION else None, tr.tree_to_dataframe if HAS_CONVERSION else None)

    before = state()
    bl.install()
    assert tr._get_segment_df is bl.segment_df
    assert LapTrack._get_gap_closing_matrix is bl.gap_closing_matrix
    if HAS_CONVERSION:
        assert dc.tree_to_dataframe is bl.tree_to_dataframe and tr.tree_to_dataframe is bl.tree_to_dataframe
    bl.install()  # twice is harmless
    bl.uninstall()
    assert all(a is b for a, b in zip(before, state()))
    bl.uninstall()  # and so is uninstalling twice
    assert all(a is b for a, b in zip(before, state()))


def test_unknown_upstream_version_uses_upstream(monkeypatch):
    monkeypatch.setitem(bl.KNOWN_SOURCES, "tracking", {"0" * 16})
    monkeypatch.setattr(bl, "_STATE", {})
    called = []
    for name in ("gap", "split_merge", "link", "segment_df"):
        original = bl._UP[name]
        monkeypatch.setitem(bl._UP, name, lambda *a, _o=original, _n=name, **k: (called.append(_n), _o(*a, **k))[1])
    coords = make_coords(2, frames=8, points=8)
    lt = lap(**CONFIGS[1])
    want = lt.predict(coords)
    bl.install()
    got = lt.predict(coords)
    assert graph_key(want) == graph_key(got)
    assert not bl.enabled("tracking")
    assert {"segment_df", "gap", "split_merge", "link"} <= set(called)


def test_selftests_do_not_rebind_upstream_functions(monkeypatch):
    before = bl._tracking_functions()
    monkeypatch.setattr(bl, "_STATE", {})

    def forbid_rebind(*args):
        pytest.fail("a self-test must not modify LapTrack's live functions")

    with monkeypatch.context() as patch:
        patch.setattr(bl, "_set_tracking", forbid_rebind)
        assert bl.enabled("tracking")
        if HAS_CONVERSION:
            assert bl.enabled("conversion")
    assert bl._tracking_functions() == before


def test_selftest_failure_uses_upstream(monkeypatch):
    coords = make_coords(33, frames=4, points=4)
    lt = lap(**CONFIGS[1])
    want = lt.predict(coords)

    def fail():
        raise RuntimeError("incompatible optional dependency")

    monkeypatch.setattr(bl, "_STATE", {})
    monkeypatch.setitem(bl._SELFTEST, "tracking", fail)
    bl.install()
    assert graph_key(lt.predict(coords)) == graph_key(want)
    assert not bl.enabled("tracking")


def test_other_segment_tables_use_upstream():
    """A table that is not what ``_get_segment_df`` makes goes to upstream's method unchanged."""
    coords = make_coords(6, frames=8, points=8)
    lt = lap(**CONFIGS[1])
    tree = lt.predict(coords)
    segs = tr._get_segment_df(coords, nx.Graph(tree))
    shifted = segs.copy()
    shifted.index = shifted.index + 100  # not a RangeIndex
    assert not bl._plain_table(shifted, "first_frame")
    assert not bl._plain_table(segs.iloc[0:0], "first_frame")
    assert bl._plain_table(segs, "first_frame", "last_index")
    assert not bl._plain_table(segs, "no_such_column")
    assert bl._node_set([(1, 2), (3, 4)]) == {(1, 2), (3, 4)}
    assert bl._node_set([[1, 2], (3, 4)]) is None
    assert bl._node_set([[[1], 2]]) is None


def test_gap_closing_matrix_matches_upstream_directly():
    """The matrices themselves, including forced start and end nodes."""
    coords = make_coords(9, frames=12, points=10, gap=0.2)
    lt = lap(**CONFIGS[1])
    tree = lt._predict_links(coords, [], [])
    segs = tr._get_segment_df(coords, tree)
    ends = [(int(r.last_frame), int(r.last_index)) for r in segs.iloc[::3].itertuples()]
    starts = [(int(r.first_frame), int(r.first_index)) for r in segs.iloc[1::4].itertuples()]
    for e, s in ((ends, starts), ([], []), (ends, []), ([], starts)):
        a = bl._UP["gap"](lt, segs.copy(), force_end_nodes=e, force_start_nodes=s)
        b = bl.gap_closing_matrix(lt, segs.copy(), force_end_nodes=e, force_start_nodes=s)
        for x, y in ((a[1].row, b[1].row), (a[1].col, b[1].col), (a[1].data, b[1].data)):
            assert x.dtype == y.dtype and x.tobytes() == y.tobytes()
        assert a[1].shape == b[1].shape
        assert list(map(lambda t: [list(t[0]), list(t[1])], a[0]["gap_closing_candidates"])) == \
            list(map(lambda t: [list(t[0]), list(t[1])], b[0]["gap_closing_candidates"]))
    for prefix, metric in (("first", "sqeuclidean"), ("last", "euclidean")):
        for e, s in ((ends, starts), ([], [])):
            a = bl._UP["split_merge"](lt, segs.copy(), coords, 20, prefix, metric, force_end_nodes=e, force_start_nodes=s)
            b = bl.splitting_merging_candidates(lt, segs.copy(), coords, 20, prefix, metric,
                                                force_end_nodes=e, force_start_nodes=s)
            assert a[2].dtype == b[2].dtype and a[2].tobytes() == b[2].tobytes()
            for x, y in ((a[1].row, b[1].row), (a[1].col, b[1].col), (a[1].data, b[1].data)):
                assert x.dtype == y.dtype and x.tobytes() == y.tobytes()
            assert a[1].shape == b[1].shape


def test_fast_path_is_taken_for_plain_input(monkeypatch):
    """No upstream function runs on an ordinary serial problem: the tests above compare real replacements."""
    called = []
    for name in ("gap", "split_merge", "link", "segment_df", "tree_to_dataframe"):
        original = bl._UP[name]
        if original is None:
            continue
        monkeypatch.setitem(bl._UP, name, lambda *a, _o=original, _n=name, **k: (called.append(_n), _o(*a, **k))[1])
    coords = make_coords(4, frames=12, points=10, split_at=(4,), merge_at=(8,))
    rows = [(f, c[0], c[1]) for f, frame in enumerate(coords) for c in frame]
    df = pd.DataFrame(rows, columns=["frame", "x", "y"])
    bl.install()
    lap(**CONFIGS[1]).predict_dataframe(df, ["x", "y"])
    assert called == []

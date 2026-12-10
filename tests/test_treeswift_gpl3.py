import random

import numpy as np
import pytest

treeswift = pytest.importorskip("treeswift")
bt = pytest.importorskip("bio_rs_gpl3.treeswift")
from test_dendropy import random_newick  # noqa: E402

UP = bt._UP["distance_matrix"]


def tree(seed, n=60, **kw):
    return treeswift.read_tree_newick(random_newick(n, random.Random(seed), **kw))


def same(a, b):
    assert list(a) == list(b)
    for k in a:
        assert list(a[k]) == list(b[k])
        assert [(type(v), repr(v)) for v in a[k].values()] == [(type(v), repr(v)) for v in b[k].values()]
    for u in b:
        for v, d in b[u].items():
            if u is not v and v in b and u in b[v]:
                assert (b[v][u] is d) == (a[v][u] is a[u][v])


CASES = [dict(), dict(missing=0.3), dict(missing=1.0), dict(polytomy=0.0), dict(polytomy=0.9),
         dict(unary=0.3), dict(weird=True), dict(n=2), dict(n=3), dict(n=150)]


@pytest.mark.parametrize("seed", range(3))
@pytest.mark.parametrize("kw", CASES)
@pytest.mark.parametrize("labels", [False, True])
def test_identical(seed, kw, labels):
    t = tree(seed, **kw)
    same(UP(t, labels), bt.distance_matrix(t, labels))


def test_duplicate_and_missing_labels():
    t = tree(4, n=40)
    leaves = list(t.traverse_leaves())
    for i, nd in enumerate(leaves):
        nd.label = None if i % 7 == 0 else f"L{i % 5}"
    same(UP(t, True), bt.distance_matrix(t, True))
    same(UP(t, False), bt.distance_matrix(t, False))


def test_leaf_labels_truth_protocol_uses_upstream():
    class Alternating:
        def __init__(self):
            self.calls = 0

        def __bool__(self):
            self.calls += 1
            return self.calls % 2 == 1

    t = treeswift.read_tree_newick("(a:1,b:2,c:3);")
    ref, fast = Alternating(), Alternating()
    same(UP(t, ref), bt.distance_matrix(t, fast))
    assert ref.calls == fast.calls == 3


def test_fallbacks_and_single_node():
    t = tree(5, n=30)
    for nd in t.traverse_postorder():
        nd.edge_length = 1
    a, b = UP(t), bt.distance_matrix(t)
    same(a, b)
    assert type(next(iter(next(iter(b.values())).values()))) is int
    t = tree(6, n=30)
    for i, nd in enumerate(t.traverse_leaves()):
        nd.label = i
    same(UP(t, True), bt.distance_matrix(t, True))
    one = treeswift.read_tree_newick("a;")
    assert UP(one) == bt.distance_matrix(one) == {}


@pytest.mark.parametrize("kw", [dict(), dict(missing=0.4), dict(weird=True)])
def test_array(kw):
    t = tree(8, n=120, **kw)
    M = UP(t)
    leaves, D = bt.distance_matrix_array(t)
    assert leaves == list(t.traverse_postorder(internal=False))
    for i, u in enumerate(leaves):
        for j, v in enumerate(leaves):
            ref = 0.0 if i == j else float(M[u][v])
            assert repr(float(D[i, j])) == repr(ref)
    assert D.shape == (len(leaves), len(leaves)) and np.array_equal(D, D.T)


def test_install_uninstall():
    t = tree(9)
    ref = t.distance_matrix()
    bt.install()
    try:
        assert treeswift.Tree.distance_matrix is bt.distance_matrix
        same(ref, t.distance_matrix())
    finally:
        bt.uninstall()
    assert treeswift.Tree.distance_matrix is UP

import random

import pytest

toytree = pytest.importorskip("toytree")
btt = pytest.importorskip("bio_rs_gpl3.toytree")
from toytree.core.tree import ToyTree  # noqa: E402

from test_dendropy import random_newick  # noqa: E402


def state(t):
    nodes = [(n._idx, repr(n._height), repr(n._x), type(n._x), n.name, repr(n._dist)) for n in t]
    return nodes, t.ntips, t.nnodes, [(k, v._idx) for k, v in t._idx_dict.items()], t.write()


def both(fn):
    a = fn()
    btt.install()
    try:
        b = fn()
    finally:
        btt.uninstall()
    return a, b


CASES = [dict(), dict(missing=0.3), dict(polytomy=0.9), dict(unary=0.2), dict(weird=True),
         dict(n=2), dict(n=300)]


@pytest.mark.parametrize("seed", range(3))
@pytest.mark.parametrize("kw", CASES)
def test_parse_identical(seed, kw):
    s = random_newick(kw.pop("n", 80), random.Random(seed), **kw)
    a, b = both(lambda: state(toytree.tree(s)))
    assert a == b


def test_modifications_identical():
    s = random_newick(120, random.Random(4), missing=0.1)

    def run():
        t = toytree.tree(s)
        out = [state(t)]
        names = t.get_tip_labels()
        t2 = t.root(names[3])
        out.append(state(t2))
        out.append(state(t2.mod.ladderize()))
        out.append(state(t.mod.drop_tips(*names[:10])))
        out.append(state(toytree.rtree.unittree(50, seed=1)))
        out.append(state(toytree.rtree.bdtree(60, seed=2)))
        return out
    a, b = both(run)
    assert a == b


def test_single_node_and_broken_tree():
    a, b = both(lambda: state(toytree.tree("a;")))
    assert a == b
    t = toytree.tree(random_newick(10, random.Random(5)))
    t.treenode._children[0]._dist = None

    def run():
        try:
            t._update()
        except Exception as e:  # noqa: BLE001
            return type(e).__name__, str(e)
    a, b = both(run)
    assert a == b and a is not None


def test_node_subclass_uses_its_own_hash_protocol():
    class UnhashableNode(toytree.Node):
        __hash__ = None

    def run():
        with pytest.raises(TypeError, match="unhashable type"):
            ToyTree(UnhashableNode("a"))

    both(run)


def test_install_uninstall():
    orig = ToyTree._update
    btt.install()
    assert ToyTree._update is btt._update
    btt.uninstall()
    assert ToyTree._update is orig

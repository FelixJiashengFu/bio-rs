import logging
import math
import random
import sys
import warnings

import pytest

bt = pytest.importorskip("baltic")
bb = pytest.importorskip("bio_rs_gpl3.baltic")
from baltic import tree as T  # noqa: E402

sys.setrecursionlimit(20000)


def fmt_len(rnd):
    return rnd.choice(["", f":{rnd.random():.4f}", f":{rnd.random():.3e}", ":0", ":1", ":0.0", f":{rnd.random()}"])


def annotation(rnd):
    parts = []
    for _ in range(rnd.randint(1, 4)):
        parts.append(rnd.choice([
            f"height={rnd.random() * 10:.5f}",
            f"rate=1.{rnd.randint(0, 99)}E-3",
            f"posterior={rnd.random():.3f}",
            f'country="{rnd.choice(["UK", "USA", "New Zealand", "A+B"])}"',
            f"host={rnd.choice(['human', 'bat', 'true', 'false'])}",
            f"height_95%_HPD={{{rnd.random():.3f},{rnd.random() + 1:.3f}}}",
            f'country.set={{"UK","USA"}}',
            f"country.set.prob={{{rnd.random():.2f},{rnd.random():.2f}}}",
            f"history_all={{{{1,{rnd.random():.3f},A,B}},{{2,0.5,B,C}}}}",
            f"all_S={{{{1,{rnd.random():.3f},A,B}}}}",
            "!color=#ff0000",
        ]))
    return "[&" + ",".join(parts) + "]"


def random_tree(rnd, n, style):
    names = []
    for i in range(n):
        if style == "beast":
            names.append(str(i + 1))
        else:
            name = rnd.choice([f"t{i}", f"EPI_ISL_{i}|2020-01-{i % 28 + 1:02d}", f"'sp {i}'", f'"q{i}"', f"A.{i}/x"])
            names.append(name)

    def leaf(i):
        s = names[i]
        if style in ("beast", "annotated") and rnd.random() < 0.6:
            return s + annotation(rnd) + fmt_len(rnd) if rnd.random() < 0.5 else s + fmt_len(rnd)
        return s + fmt_len(rnd)

    nodes = [leaf(i) for i in range(n)]
    while len(nodes) > 1:
        k = rnd.choice([2, 2, 2, 3])
        k = min(k, len(nodes))
        kids = [nodes.pop(rnd.randrange(len(nodes))) for _ in range(k)]
        inner = "(" + ",".join(kids) + ")"
        if style == "labels" and rnd.random() < 0.5:
            inner += rnd.choice(["n1", "0.95", "node_x", "A/B"])
        if style in ("beast", "annotated") and rnd.random() < 0.6:
            inner += annotation(rnd)
        inner += fmt_len(rnd)
        nodes.append(inner)
    root = nodes[0]
    if root.endswith(tuple("0123456789")) and ":" in root[root.rfind(")"):]:
        root = root[:root.rfind(":")]
    return root + ";"


def snapshot(tre):
    objs = tre.Objects
    pos = {id(k): i for i, k in enumerate(objs)}

    def val(v):
        if isinstance(v, float) and math.isnan(v):
            return "nan"
        return v
    out = []
    for k in objs:
        d = {a: val(v) for a, v in vars(k).items() if a not in ("parent", "children", "target", "contribution", "subtree")}
        out.append((type(k).__name__, sorted(d.items(), key=lambda kv: kv[0]), list(vars(k)),
                    pos.get(id(k.parent)), [pos.get(id(c)) for c in getattr(k, "children", [])]))
    return out, pos.get(id(tre.root)), getattr(tre, "ySpan", None), tre.treeType


def run(text, ops):
    with warnings.catch_warnings(), _Capture() as logs:
        warnings.simplefilter("ignore")
        try:
            tre = bt.make_tree(text, "divergence")
            res = [snapshot(tre)]
            for op in ops:
                op(tre)
                res.append(snapshot(tre))
            return "ok", res, logs.records
        except Exception as e:  # noqa: BLE001
            return "err", type(e).__name__, str(e)[:300], logs.records


class _Capture(logging.Handler):
    def __enter__(self):
        self.records = []
        logging.getLogger("baltic").addHandler(self)
        return self

    def __exit__(self, *a):
        logging.getLogger("baltic").removeHandler(self)

    def emit(self, record):
        self.records.append((record.name, record.levelname, record.getMessage()))


def both(text, ops=()):
    want = run(text, ops)
    bb.install()
    try:
        got = run(text, ops)
    finally:
        bb.uninstall()
    assert want == got
    return want


LAYOUT = [lambda t: t.traverse_tree(), lambda t: t._assign_tree_coordinates(),
          lambda t: t.sort_branches(), lambda t: t.sort_branches(descending=False)]


@pytest.mark.parametrize("style", ["plain", "labels", "beast", "annotated"])
@pytest.mark.parametrize("seed", range(5))
def test_random_trees(style, seed):
    rnd = random.Random(f"{style}{seed}")
    for _ in range(6):
        n = rnd.choice([1, 2, 3, 5, 20, 200])
        res = both(random_tree(rnd, n, style), LAYOUT if n > 1 else ())
        assert res[0] in ("ok", "err")


def test_examples_from_baltic_docs():
    for s in ["((A:1.0,B:1.5):0.5,C:2.0);", "((A:1.0,B:1.0):1.0,C:1.5);", "(A,B,(C,D));",
              "((A:0,B:0):0,C:0);",  # all zero: ultrametric warning
              "((1[&height=3.0]:1.0,2:1.0)[&height=4.0]:1.0,3:2.0);",
              "((A,(B)#H1:1.0),(#H1,C));",  # reticulation
              "(A:1,B:2)12[&type=x]:1;", "('a b':1,\"c,d\":2);", "(A:1,B:2);x"]:
        both(s, LAYOUT if s.endswith(";") else ())


def test_unparseable_strings_raise_the_same():
    for s in ["(A:1,B:2", "((A,B);", "(A:1,,B:2);", "(A:1.2.3,B:2);", "(A:[&x=1],B);", "(%%,B);"]:
        both(s)  # some of these parse in baltic, some raise; either way the same


def test_string_subclass_preserves_upstream_indexing():
    class SliceRecordingText(str):
        def __getitem__(self, key):
            if isinstance(key, slice):
                self.slices.append(key)
            return super().__getitem__(key)

    reference = SliceRecordingText("(A:1,B:2);")
    actual = SliceRecordingText(reference)
    reference.slices = []
    actual.slices = []
    assert run(reference, ()) == ("ok", [snapshot(bb.make_tree(actual, "divergence"))], [])
    assert reference.slices and reference.slices == actual.slices


def test_collapsed_clades_and_padding():
    rnd = random.Random(3)
    text = random_tree(rnd, 60, "plain")

    def collapse(t, width):
        node = max(t.get_internal(), key=lambda k: (len(k.leaves), k.index) if k.parent else (-1, 0))
        t.collapse_subtree_to_clade(node, "clade1", widthFunction=lambda k: width)
        t.traverse_tree()

    for width in (3, 2.5):
        both(text, [lambda t: t.traverse_tree(), lambda t, w=width: collapse(t, w), lambda t: t._assign_tree_coordinates()])
    node_pick = lambda t: {t.get_internal()[3]: 2.0}  # noqa: E731
    both(text, [lambda t: t.traverse_tree(), lambda t: t._assign_tree_coordinates(padNodes=node_pick(t))])


def test_debug_logging_uses_baltic(monkeypatch):
    logging.getLogger("baltic").setLevel(logging.DEBUG)
    try:
        both("((A:1.0,B:1.5):0.5,C:2.0);", LAYOUT)
    finally:
        logging.getLogger("baltic").setLevel(logging.NOTSET)


def test_big_tree():
    rnd = random.Random(9)
    both(random_tree(rnd, 3000, "annotated"), LAYOUT[:2])


def test_install_uninstall():
    orig = bt.make_tree, T.Tree._assign_tree_coordinates
    bb.install()
    assert bt.make_tree is bb.make_tree and bt.io.make_tree is bb.make_tree
    assert T.Tree._assign_tree_coordinates is bb._assign_tree_coordinates
    bb.uninstall()
    assert (bt.make_tree, T.Tree._assign_tree_coordinates) == orig

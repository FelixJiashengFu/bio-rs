import io
import random
import re
import sys

import newick
import pytest

from bio_rs import newick as bn
from test_dendropy import random_newick

UP_LOADS = bn._UP["loads"]


def dump(node, parent=None):
    d = vars(node)
    assert node.ancestor is parent
    out = [(k, v if k not in ("_descendants", "ancestor") else None, type(v)) for k, v in d.items()]
    return (out, [dump(c, node) for c in node.descendants])


def outcome(fn):
    try:
        return ("ok", [dump(t) for t in fn()])
    except Exception as e:  # noqa: BLE001
        return ("err", type(e).__name__, str(e))


def same(s, strip=False):
    a = outcome(lambda: UP_LOADS(s, strip_comments=strip))
    b = outcome(lambda: bn.loads(s, strip_comments=strip))
    assert a == b, repr(s)
    return a


def decorate(s, rnd):
    """Sprinkle quoting, comments and whitespace into a valid Newick string."""
    out = []
    for ch in s:
        out.append(ch)
        r = rnd.random()
        if ch in "(),:" and r < 0.08:
            out.append(rnd.choice([" ", "\n", "\t", "  "]))
        elif ch in "),;" and r < 0.15:
            out.append(rnd.choice(["[&&NHX:S=x:D=Y]", "[&rate=0.1,{a,b}]", "[a [nested] c]", "[]"]))
    s = "".join(out)
    s = re.sub(r"\bt1(?=\W)", "'t 1'", s)
    s = re.sub(r"\bt2(?=\W)", "'it''s'", s)
    s = re.sub(r"\bt3(?=\W)", "t3[c]", s)
    return s


@pytest.mark.parametrize("seed", range(6))
@pytest.mark.parametrize("strip", [False, True])
def test_valid_trees(seed, strip):
    rnd = random.Random(seed)
    for n in (1, 2, 5, 40, 300):
        s = random_newick(n, rnd, missing=0.2, unary=0.1)
        assert same(s, strip)[0] == "ok"
        assert same(decorate(s, rnd), strip)[0] == "ok"
    multi = ";\n".join(random_newick(10, rnd) [:-1] for _ in range(5)) + ";\n"
    assert same(multi, strip)[0] == "ok"


ALPHA = list("(),:;'[] \t\nab\\1.") + ["''", "[x]", "\xa0", "é"]


@pytest.mark.parametrize("seed", range(4))
def test_fuzz(seed):
    rnd = random.Random(seed)
    oks = 0
    for _ in range(15000):
        s = "".join(rnd.choice(ALPHA) for _ in range(rnd.randint(0, 14)))
        oks += same(s, rnd.random() < 0.3)[0] == "ok"
    assert oks > 1000


def test_deep_tree_falls_back():
    s = "(" * 300 + "a" + ")" * 300 + ";"
    assert same(s)[0] == "ok"


def test_non_str_inputs_and_patched_module(monkeypatch):
    s = "(a:1,b:2)c;"
    assert outcome(lambda: bn.loads(iter(s))) == outcome(lambda: UP_LOADS(iter(s)))
    assert outcome(lambda: bn.loads([s])) == outcome(lambda: UP_LOADS([s]))
    assert outcome(lambda: bn.loads(iter(["(a,", "b);"]))) == outcome(lambda: UP_LOADS(iter(["(a,", "b);"])))
    monkeypatch.setattr(newick, "length_formatter", lambda x: "%s!" % x)
    assert not bn._pristine()
    assert outcome(lambda: bn.loads(s)) == outcome(lambda: UP_LOADS(s))


def test_python_unicode_and_string_subclass():
    class CustomText(str):
        def __iter__(self):
            return iter("(a,b);")

    assert same("(a,\udcff);")[0] == "ok"
    assert same(CustomText("ignored"))[0] == "ok"


def test_fallback_leaves_iterators_and_file_positions_at_upstream_failure():
    def chars():
        yield ")"
        raise RuntimeError("the parser must stop at the unmatched parenthesis")

    assert outcome(lambda: bn.loads(chars())) == outcome(lambda: UP_LOADS(chars()))
    fp = io.StringIO("skip this line\n)\n(a,b);")
    ref = io.StringIO(fp.getvalue())
    assert fp.readline() == ref.readline()
    assert outcome(lambda: bn.load(fp)) == outcome(lambda: bn._UP["load"](ref))
    assert fp.tell() == ref.tell()
    assert fp.readline() == ref.readline() == "(a,b);"


def test_modified_parser_method_uses_upstream(monkeypatch):
    def to_node(self):
        return newick.Node(name="replacement")

    monkeypatch.setattr(newick.NewickString, "to_node", to_node)
    assert bn.loads("(a,b);")[0].name == "replacement"


def test_load_read_install(tmp_path):
    s = random_newick(200, random.Random(9)) + "\n" + random_newick(30, random.Random(10)) + "\n"
    p = tmp_path / "t.nwk"
    p.write_text(s, encoding="utf8")
    ref_read = outcome(lambda: newick.read(str(p)))
    ref_load = outcome(lambda: newick.load(io.StringIO(s), strip_comments=True))
    bn.install()
    try:
        assert newick.loads is bn.loads and newick.load is bn.load
        assert outcome(lambda: newick.read(str(p))) == ref_read
        assert outcome(lambda: newick.load(io.StringIO(s), strip_comments=True)) == ref_load
        assert outcome(lambda: newick.load(io.BytesIO(s.encode()))) == outcome(
            lambda: bn._UP["load"](io.BytesIO(s.encode())))
    finally:
        bn.uninstall()
    assert newick.loads is UP_LOADS


def test_round_trip_and_api():
    s = random_newick(100, random.Random(11), missing=0.3)
    t = bn.loads(s)[0]
    assert t.newick + ";" == s
    assert [n.name for n in t.get_leaves()] == [n.name for n in UP_LOADS(s)[0].get_leaves()]
    assert sys.getrecursionlimit() >= 50

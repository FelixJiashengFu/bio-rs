import io
import logging
import os
import random

import networkx as nx
import obonet
import pytest
from obonet import read as R

from bio_rs import obonet as bo
from bio_rs._core import obonet as rs

UP_GET = bo._UP["get_sections"]
ALPHA = ["a", "b", ":", " ", " ", "\t", "{", "}", "!", "\\", "\x1c", "　", "\r", "x", "=", '"', "\xa0"]


def up_parse(line):
    try:
        return R.parse_tag_line(line)
    except ValueError:
        return None


@pytest.mark.parametrize("seed", range(4))
def test_tag_line_fuzz(seed):
    rnd = random.Random(seed)
    for _ in range(40000):
        s = "".join(rnd.choice(ALPHA) for _ in range(rnd.randint(0, 16)))
        if rnd.random() < 0.5:
            s += "\n"
        if rnd.random() < 0.05:
            s = s[: len(s) // 2] + "\n" + s[len(s) // 2:]
        want = up_parse(s)
        b = rs.parse_tag_line_fields(s, bo._MODERN)
        if b is not None:
            assert want == R.TagLine(*b), repr(s)
        if want is None:
            with pytest.raises(ValueError):
                bo.parse_tag_line(s)
        else:
            assert want == bo.parse_tag_line(s), repr(s)


REAL_LINES = [
    'id: GO:0000001\n',
    'name: mitochondrion inheritance\n',
    'def: "The distribution of mitochondria." [GOC:mcc, PMID:10873824] {source="x"}\n',
    'synonym: "mitochondrial inheritance" EXACT []\n',
    'is_a: GO:0048308 ! organelle inheritance\n',
    'is_a: GO:0048311 {source="y"} ! mitochondrion distribution\n',
    'relationship: part_of GO:0005739 ! mitochondrion\n',
    'xref: Wikipedia:Mitochondrion\\!escaped\n',
    'comment: has a \\{brace\\} and \\! bang\n',
    'property_value: IAO:0000589 "cell part" xsd:string {a="b", c="d"}\n',
    'namespace:biological_process\n',
    'empty:\n',
    'trailing: spaces   \n',
    'tm only: x {}\n',
]


def test_real_style_lines():
    for line in REAL_LINES:
        assert bo.parse_tag_line(line) == R.parse_tag_line(line)


def synthetic_obo(seed, n_terms=400):
    rnd = random.Random(seed)
    out = ["format-version: 1.2", "data-version: test/2026", "ontology: tst",
           "subsetdef: s1 \"subset one\"", "subsetdef: s2 \"subset two\"", "remark: x {a=b} ! c", ""]
    for i in range(6):
        out += ["[Typedef]", f"id: rel{i}", f"name: relation {i}", "is_transitive: true",
                f"xref: RO:{i:07d}", ""]
    for i in range(n_terms):
        out += ["[Term]", f"id: TST:{i:07d}", f"name: term {i} {{not a modifier", f"namespace: ns{i % 3}"]
        if rnd.random() < 0.6:
            out.append(f'def: "definition {i}." [PMID:{rnd.randint(1, 10**8)}] {{source="z"}}')
        for _ in range(rnd.randint(0, 3)):
            out.append(f'synonym: "syn {rnd.random():.3f}" {rnd.choice(["EXACT", "RELATED"])} []')
        if i:
            for _ in range(rnd.randint(1, 2)):
                j = rnd.randrange(i)
                out.append(f"is_a: TST:{j:07d} ! term {j}")
            if rnd.random() < 0.3:
                out.append(f"relationship: rel{rnd.randrange(6)} TST:{rnd.randrange(i):07d}")
        if rnd.random() < 0.05:
            out.append("is_obsolete: true")
        if rnd.random() < 0.05:
            out.append("! a comment line inside a stanza")
        out.append("   " if rnd.random() < 0.1 else "")
    out += ["[Instance]", "id: inst1", "instance_of: TST:0000001", "property_value: p v", ""]
    return "\n".join(out) + "\n"


@pytest.mark.parametrize("seed", range(3))
@pytest.mark.parametrize("include_clauses", [False, True])
def test_get_sections_identical(seed, include_clauses):
    assert bo._MODERN is not None
    lines = io.StringIO(synthetic_obo(seed)).readlines()
    got = bo.get_sections(iter(lines), include_clauses)
    want = UP_GET(iter(lines), include_clauses)
    assert type(got) is type(want)
    assert got == want


def test_obo_modifiers_comments_and_surrogate_text():
    lines = [
        "format-version: 1.4\n", "\n", "[Term]\n", "id: TST:1\n",
        'synonym: "text ! inside {quotes}" EXACT []   {source=x}   ! outside\n',
        "name: title   {source=y}   ! final comment\n",
        "comment: lone surrogate \udcff\n",
    ]
    for line in lines[4:]:
        assert bo.parse_tag_line(line) == R.parse_tag_line(line)
    assert bo.get_sections(iter(lines[:-1]), True) == UP_GET(iter(lines[:-1]), True)
    assert bo.get_sections(iter(lines), True) == UP_GET(iter(lines), True)


@pytest.mark.parametrize("ignore_obsolete", [True, False])
def test_read_obo_identical(tmp_path, ignore_obsolete):
    p = tmp_path / "t.obo"
    p.write_text(synthetic_obo(7), encoding="utf-8")
    g1 = obonet.read_obo(str(p), ignore_obsolete=ignore_obsolete)
    bo.install()
    try:
        assert R.get_sections is bo.get_sections
        g2 = obonet.read_obo(str(p), ignore_obsolete=ignore_obsolete)
    finally:
        bo.uninstall()
    assert R.get_sections is UP_GET
    assert g1.graph == g2.graph
    assert list(g1.nodes(data=True)) == list(g2.nodes(data=True))
    assert list(g1.edges(keys=True, data=True)) == list(g2.edges(keys=True, data=True))


def test_errors_and_missing_header(caplog):
    bad = ["format-version: 1.2\n", "\n", "[Term]\n", "id: X:1\n", "this line has no colon\n"]
    with pytest.raises(ValueError) as e1:
        UP_GET(iter(bad))
    with pytest.raises(ValueError) as e2:
        bo.get_sections(iter(bad))
    assert str(e1.value) == str(e2.value)
    lines = ["[Term]\n", "id: X:1\n"]
    with caplog.at_level(logging.WARNING):
        r = bo.get_sections(iter(lines))
    assert r == UP_GET(iter(lines))
    assert "got no header information" in caplog.text


@pytest.mark.skipif(not os.environ.get("BIO_RS_OBO"), reason="set BIO_RS_OBO to a real .obo file")
def test_real_file():
    lines = open(os.environ["BIO_RS_OBO"], encoding="utf-8").readlines()
    assert bo.get_sections(iter(lines), True) == UP_GET(iter(lines), True)

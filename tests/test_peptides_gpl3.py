import random
import struct
import warnings

import pytest

peptides = pytest.importorskip("peptides")
bp = pytest.importorskip("bio_rs_gpl3.peptides")
from peptides import tables  # noqa: E402

AA = "ACDEFGHIKLMNPQRSTVWY"


def bits(x):
    return type(x), struct.pack("d", float(x))


def state(p):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        d = p.descriptors()
        fams = {name: (type(getattr(p, name)()), [bits(x) for x in getattr(p, name)()]) for name in bp._FAST}
    return list(d), [bits(v) for v in d.values()], fams, [str(x.message) for x in w]


def both(seq, cls=None):
    cls = cls or peptides.Peptide
    want = state(cls(seq))
    bp.install()
    try:
        got = state(cls(seq))
    finally:
        bp.uninstall()
    assert want == got
    return want


def random_seq(rnd):
    n = rnd.choice([1, 2, 5, 7, 8, 9, 16, 17, 64, 127, 128, 129, 130, 255, 256, 257, 300, 1000, 5000])
    alphabet = AA if rnd.random() < 0.7 else AA + "OUBZJXacdx*-1 "
    return "".join(rnd.choice(alphabet) for _ in range(n))


@pytest.mark.parametrize("seed", range(6))
def test_random_sequences(seed):
    rnd = random.Random(seed)
    for _ in range(25):
        both(random_seq(rnd))


def test_examples_and_empty():
    both("SDKEVDEVDAALSDLEITLE")
    both("A")
    _, _, _, warns = both("")  # 0/0 in peptides: left to peptides, same warnings
    assert warns


def test_edited_tables_are_honoured(monkeypatch):
    table = dict(tables.Z_SCALES["Z1"])
    table["A"] = 123.0
    monkeypatch.setitem(tables.Z_SCALES, "Z1", table)
    res = both("ACDEFGHIK")
    assert dict(zip(res[0], res[1]))["Z1"] != bits(0.0)
    bp.install()
    try:
        assert peptides.Peptide("A").z_scales()[0] == 123.0
    finally:
        bp.uninstall()


def test_subclass_with_own_profile():
    class Doubled(peptides.Peptide):
        def profile(self, table, window=1, default=0.0):
            return [2 * x for x in super().profile(table, window, default)]

    both("ACDEFGHIKLMNPQ", cls=Doubled)


def test_install_uninstall():
    orig = peptides.Peptide.descriptors, peptides.Peptide.z_scales
    bp.install()
    assert peptides.Peptide.descriptors is bp.descriptors
    assert peptides.Peptide.z_scales is bp._FAST["z_scales"]
    bp.uninstall()
    assert (peptides.Peptide.descriptors, peptides.Peptide.z_scales) == orig

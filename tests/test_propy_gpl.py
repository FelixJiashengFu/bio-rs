import random

import pytest

propy = pytest.importorskip("propy")
bp = pytest.importorskip("bio_rs_gpl.propy")
from propy import PseudoAAC as P  # noqa: E402
from propy import PyPro  # noqa: E402

AA = "ACDEFGHIKLMNPQRSTVWY"


def seqs(seed, n=6):
    rnd = random.Random(seed)
    out = ["AC", "WWWWWWWW", "".join(AA)]
    out += ["".join(rnd.choice(AA) for _ in range(rnd.randint(3, 120))) for _ in range(n)]
    return out


def run(fn):
    try:
        return ("ok", fn())
    except Exception as e:  # noqa: BLE001
        return ("err", type(e).__name__, str(e))


def both(fn):
    a = run(fn)
    bp.install()
    try:
        b = run(fn)
    finally:
        bp.uninstall()
    return a, b


@pytest.mark.parametrize("seed", range(3))
def test_paac_apaac(seed):
    for s in seqs(seed):
        for lam in (1, 7, 30):
            for w in (0.05, 0.5):
                d = PyPro.GetProDes(s)
                a, b = both(lambda: (d.GetPAAC(lamda=lam, weight=w), d.GetAPAAC(lamda=lam, weight=w)))
                assert a == b


def test_paacp_custom_properties():
    d = PyPro.GetProDes(seqs(5)[7])
    aap = [P._Hydrophobicity, P._hydrophilicity, P._residuemass, P._pK1, P._pK2, P._pI]
    for k in range(1, len(aap) + 1):
        a, b = both(lambda: d.GetPAACp(lamda=12, weight=0.1, AAP=aap[:k]))
        assert a == b


def test_errors_and_unusual_input():
    cases = ["ACDXEF", "acdef", "", "A", "AC" * 3]
    for s in cases:
        for lam in (1, 3, 10):
            a, b = both(lambda: P._GetPseudoAAC(s, lamda=lam))
            assert a == b
            a, b = both(lambda: P.GetAPseudoAAC(s, lamda=lam))
            assert a == b
    bad_aap = [{"A": 1.0}]
    a, b = both(lambda: P.GetPseudoAAC("ACDEFGHIK", lamda=2, AAP=bad_aap))
    assert a == b


def test_getall():
    for s in seqs(9, n=1)[2:]:
        a, b = both(lambda: PyPro.GetProDes(s).GetALL())
        assert a == b
        assert list(a[1]) == list(b[1])


def test_install_uninstall():
    orig = P._GetSequenceOrderCorrelationFactor
    bp.install()
    assert P._GetSequenceOrderCorrelationFactor is not orig
    bp.uninstall()
    assert P._GetSequenceOrderCorrelationFactor is orig

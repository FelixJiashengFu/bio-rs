import random

import numpy as np
import pytest

pyvolve = pytest.importorskip("pyvolve")
from pyvolve import evolver as E  # noqa: E402

from bio_rs import _nprandom  # noqa: E402
from bio_rs import pyvolve as bp  # noqa: E402


def random_tree(n, seed, zero=0.0, scale=0.1):
    rnd = random.Random(seed)
    nodes = [f"t{i}:{rnd.random() * scale:.4f}" for i in range(n)]
    while len(nodes) > 1:
        a = nodes.pop(rnd.randrange(len(nodes)))
        b = nodes.pop(rnd.randrange(len(nodes)))
        bl = 0.0 if rnd.random() < zero else rnd.random() * scale
        nodes.append(f"({a},{b}):{bl:.4f}")
    return pyvolve.read_tree(tree=nodes[0].rsplit(":", 1)[0] + ";")


def simulate(tree, partitions, seed, ctor=None, **kw):
    np.random.seed(seed)  # Partition() draws site classes from NumPy's global generator
    parts = partitions()
    ev = pyvolve.Evolver(tree=tree, partitions=parts, **(ctor or {}))
    try:
        ev(seqfile=None, ratefile=None, infofile=None, seed=seed, **kw)
        res = ("ok", ev.get_sequences(), ev.get_sequences(anc=True))
    except Exception as e:  # noqa: BLE001
        res = ("err", type(e).__name__, str(e))
    sites = {k: [[(type(s).__name__, vars(s), type(s.int_seq)) for s in part] for part in v]
             for k, v in getattr(ev, "_evolved_sites", {}).items()}
    return res, ev.branch_substitution_counts, sites, ev.rng.bit_generator.state


def both(*a, **kw):
    want = simulate(*a, **kw)
    bp.install()
    try:
        got = simulate(*a, **kw)
    finally:
        bp.uninstall()
    assert want[:3] == got[:3]
    assert _nprandom.same_state(want[3], got[3])
    return want


def nuc(size=300, **kw):
    return lambda: pyvolve.Partition(models=pyvolve.Model("nucleotide", **kw), size=size)


CASES = {
    "nucleotide": nuc(),
    "nucleotide gamma": lambda: pyvolve.Partition(models=pyvolve.Model("nucleotide", alpha=0.5, num_categories=4),
                                                  size=400),
    "amino acid": lambda: pyvolve.Partition(models=pyvolve.Model("WAG"), size=100),
    "codon": lambda: pyvolve.Partition(models=pyvolve.Model("GY", {"omega": 0.5}), size=60),
    "codon dN/dS classes": lambda: pyvolve.Partition(models=pyvolve.Model("GY", {"omega": [0.1, 0.5, 1.5]}),
                                                     size=90),
    "two partitions": lambda: [nuc(120)(), nuc(80, params={"kappa": 4.0})()],
}


@pytest.mark.parametrize("seed", range(3))
@pytest.mark.parametrize("case", list(CASES))
def test_models(case, seed):
    res = both(random_tree(12, seed), CASES[case], 100 + seed)
    assert res[0][0] == "ok"


@pytest.mark.parametrize("bg", [np.random.PCG64, np.random.MT19937, np.random.Philox, np.random.SFC64])
def test_other_bit_generators(bg, monkeypatch):
    orig = np.random.default_rng
    monkeypatch.setattr(E.np.random, "default_rng", lambda seed=None: np.random.Generator(bg(seed)))
    try:
        both(random_tree(10, 1), nuc(200), 5)
    finally:
        monkeypatch.setattr(E.np.random, "default_rng", orig)


def test_zero_length_branches_and_scale():
    both(random_tree(15, 2, zero=0.3), nuc(), 7)
    both(random_tree(15, 3), nuc(), 8, scale_tree=7.5)


def test_numpy_integer_root_states_use_pyvolve_code():
    # select_root_type="max" stores np.int64 states at the root; deepcopy of those is Pyvolve's
    res = both(random_tree(8, 4), nuc(100), 9, ctor={"select_root_type": "max"})
    assert res[0][0] == "ok"


def test_gillespie_is_left_to_pyvolve():
    both(random_tree(6, 5), nuc(50), 10, algorithm=1)


def test_failed_row_check_raises_the_same(monkeypatch):
    orig = E.Evolver._exponentiate_matrix

    def broken(self, Q, t):
        P = orig(self, Q, t).copy()
        P[2] *= 1.001  # row 2 no longer sums to 1: Pyvolve asserts on the first site in state 2
        return P

    monkeypatch.setattr(E.Evolver, "_exponentiate_matrix", broken)
    res = both(random_tree(6, 6), nuc(200), 11)
    assert res[0][:2] == ("err", "AssertionError")


def test_running_past_the_row_raises_the_same(monkeypatch):
    # with ZERO = 0.6 a row may sum to 0.5, and Pyvolve's loop then runs past its end
    monkeypatch.setattr(E, "ZERO", 0.6)
    monkeypatch.setattr(E.Evolver, "_exponentiate_matrix", lambda self, Q, t: np.full((4, 4), 0.125))
    tree = pyvolve.read_tree(tree="((a:1.5,b:2.0):1.0,c:3.0);")
    res = both(tree, nuc(100), 12)
    assert res[0] == ("err", "IndexError", "index 4 is out of bounds for axis 0 with size 4")


def test_row_ok_is_exact():
    rng = np.random.default_rng(0)
    for _ in range(500):
        n = int(rng.choice([2, 4, 7, 8, 9, 20, 61, 130]))
        P = rng.random((n, n))
        P /= P.sum(axis=1, keepdims=True)
        k = int(rng.integers(0, n))
        P[k, 0] += rng.choice([0, E.ZERO, -E.ZERO, E.ZERO * (1 + 1e-9), E.ZERO * (1 - 1e-9), np.nan, np.inf])
        if rng.random() < 0.3:
            P = np.asfortranarray(P)
        assert bp._row_ok(P) == [bool(abs(np.sum(P[i]) - 1.) < E.ZERO) for i in range(n)]


def test_site_subclass_is_left_to_pyvolve():
    class MySite(E.Site):
        pass

    orig = E.Site
    E.Site = MySite
    try:
        assert not bp._site_pristine()
    finally:
        E.Site = orig
    assert bp._site_pristine()


def test_install_uninstall():
    orig = E.Evolver._evolve_branch
    bp.install()
    assert E.Evolver._evolve_branch is bp._evolve_branch
    bp.uninstall()
    assert E.Evolver._evolve_branch is orig

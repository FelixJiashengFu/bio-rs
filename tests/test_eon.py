import networkx as nx
import numpy as np
import pytest

EoN = pytest.importorskip("EoN")
from bio_rs import eon as be  # noqa: E402

UP_SIR, UP_SIS = be._UP["Gillespie_SIR"], be._UP["Gillespie_SIS"]


def outcome(f, *a, bg=np.random.PCG64, seed=0, **k):
    rng = np.random.Generator(bg(seed))
    try:
        r = f(*a, rng=rng, **k)
        res = ("ok", [(x.dtype.str, x.tolist()) for x in r]) if isinstance(r, tuple) else ("obj", type(r).__name__)
    except Exception as e:  # noqa: BLE001
        res = ("err", type(e).__name__, str(e))
    return res, rng.bit_generator.state


def same(up, fast, *a, **k):
    A, sa = outcome(up, *a, **k)
    B, sb = outcome(fast, *a, **k)
    assert A == B
    assert be._same(sa, sb)
    return A


def graphs():
    yield "gnp", nx.fast_gnp_random_graph(300, 0.02, seed=1)
    g = nx.fast_gnp_random_graph(200, 0.03, seed=2)
    g.add_edges_from([(i, i) for i in range(0, 200, 7)])
    yield "selfloops", g
    m = nx.MultiGraph(nx.fast_gnp_random_graph(150, 0.04, seed=3))
    m.add_edges_from([(0, 1), (0, 1), (2, 3)])
    yield "multigraph", m
    yield "strings", nx.relabel_nodes(nx.fast_gnp_random_graph(120, 0.05, seed=4), lambda u: f"n{u:03d}")
    g = nx.fast_gnp_random_graph(100, 0.03, seed=5)
    g.add_nodes_from(range(100, 130))
    yield "isolated", g
    yield "star", nx.star_graph(60)
    yield "complete", nx.complete_graph(25)


@pytest.mark.parametrize("name,G", list(graphs()))
@pytest.mark.parametrize("bg", [np.random.PCG64, np.random.MT19937, np.random.Philox, np.random.SFC64])
def test_sir_sis_identical(name, G, bg):
    nodes = list(G)
    for seed in range(4):
        same(UP_SIR, be.Gillespie_SIR, G, 0.7, 1.0, bg=bg, seed=seed)
        same(UP_SIR, be.Gillespie_SIR, G, 2.0, 0.5, rho=0.05, bg=bg, seed=seed)
        same(UP_SIR, be.Gillespie_SIR, G, 1.0, 1.0, initial_infecteds=nodes[:3] + nodes[:1],
             initial_recovereds=nodes[5:9], tmin=2, tmax=4.5, bg=bg, seed=seed)
        same(UP_SIS, be.Gillespie_SIS, G, 1.5, 1.0, tmax=6, bg=bg, seed=seed)
        same(UP_SIS, be.Gillespie_SIS, G, 0.8, 1.0, initial_infecteds=nodes[7], tmin=0.5, tmax=3, bg=bg, seed=seed)


def test_edge_cases():
    G = nx.path_graph(10)
    same(UP_SIR, be.Gillespie_SIR, G, 0.0, 1.0)                       # no transmission
    same(UP_SIR, be.Gillespie_SIR, G, 1.0, 0.0, tmax=3)                # no recovery
    same(UP_SIR, be.Gillespie_SIR, nx.empty_graph(5), 1.0, 0.0)        # ZeroDivisionError
    same(UP_SIR, be.Gillespie_SIR, G, 1.0, 1.0, tmax=0)                # no events: int times
    same(UP_SIR, be.Gillespie_SIR, G, 1, 1, tmin=3, tmax=3.0)
    same(UP_SIR, be.Gillespie_SIR, G, 1.0, 1.0, initial_infecteds=[0], rho=0.1)  # EoNError
    same(UP_SIR, be.Gillespie_SIR, G, 1.0, 1.0, rho=5.0)               # too many to choose
    same(UP_SIR, be.Gillespie_SIR, G, -1.0, 1.0)                       # handed to EoN
    same(UP_SIR, be.Gillespie_SIR, G, 1.0, 1.0, initial_infecteds=[99])
    same(UP_SIS, be.Gillespie_SIS, G, 1.0, 1.0, initial_infecteds=[1, 1, 2], tmax=5)


def test_fallbacks_identical():
    G = nx.fast_gnp_random_graph(80, 0.06, seed=7)
    nx.set_node_attributes(G, {u: 1.0 + (u % 3) for u in G}, "w")
    nx.set_edge_attributes(G, {e: 0.5 + (e[0] % 2) for e in G.edges}, "w")
    same(UP_SIR, be.Gillespie_SIR, G, 1.0, 1.0, recovery_weight="w")
    same(UP_SIR, be.Gillespie_SIR, G, 1.0, 1.0, transmission_weight="w")
    same(UP_SIR, be.Gillespie_SIR, G, 1.0, 1.0, return_full_data=True)
    same(UP_SIS, be.Gillespie_SIS, G, 1.0, 1.0, tmax=3, return_full_data=True)
    same(UP_SIR, be.Gillespie_SIR, nx.grid_2d_graph(5, 5), 1.0, 1.0)  # tuple nodes
    same(UP_SIR, be.Gillespie_SIR, nx.DiGraph(nx.path_graph(5)), 1.0, 1.0)


def test_rng_none_and_install():
    G = nx.fast_gnp_random_graph(100, 0.05, seed=8)
    t, S, I, R = be.Gillespie_SIR(G, 1.0, 1.0)
    assert (S + I + R == 100).all() and t.dtype == np.float64
    be.install()
    try:
        assert EoN.Gillespie_SIR is be.Gillespie_SIR and EoN.simulation.Gillespie_SIS is be.Gillespie_SIS
        r1, r2 = np.random.default_rng(3), np.random.default_rng(3)
        a = EoN.Gillespie_SIS(G, 1.0, 1.0, rng=r1, tmax=5)
    finally:
        be.uninstall()
    assert EoN.Gillespie_SIR is UP_SIR
    b = EoN.Gillespie_SIS(G, 1.0, 1.0, rng=r2, tmax=5)
    assert all(np.array_equal(x, y) for x, y in zip(a, b))

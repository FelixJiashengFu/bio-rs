"""Fast unweighted ``Gillespie_SIR`` / ``Gillespie_SIS`` for EoN (tested with EoN 2.0).

EoN picks the next infected node or infected→susceptible link with ``rng.choice(list)``,
which turns the whole list into a NumPy array on every event, so a run costs
O(events × links): 20 s for a 10,000-node network. Here the same ``_ListDict_`` lists are
kept in Rust in the same order, and every random number is drawn from your NumPy
``Generator``'s own bit generator with NumPy's algorithms (``random()``, ``integers(0, n)``
and ``exponential(scale)``, which is what ``rng.choice`` uses). Times, counts and the
generator's state afterwards are identical to EoN's.

The Rust draws are checked against NumPy for all four NumPy bit generators the first time
they are needed; if they ever differ, everything goes to EoN. Weighted runs
(``recovery_weight`` / ``transmission_weight``), ``return_full_data=True``, directed
graphs, graphs whose nodes are not all ``int`` or all ``str``, and unusual arguments are
handed to EoN as well, before any random number is drawn.

``install()`` / ``uninstall()`` patch ``EoN.Gillespie_SIR`` and ``EoN.Gillespie_SIS`` (and
the same names in ``EoN.simulation``).
"""
import random as _random

import EoN as _EoN
import numpy as np
from EoN import simulation as _sim

from bio_rs._core import eon as _rs

__all__ = ["Gillespie_SIR", "Gillespie_SIS", "install", "uninstall"]

_UP = {"Gillespie_SIR": _sim.Gillespie_SIR, "Gillespie_SIS": _sim.Gillespie_SIS}
_LISTDICT = (_sim._ListDict_, dict(vars(_sim._ListDict_)))
_OK = None
_EXACT = 2 ** 53


def _selftest():
    rnd = _random.Random(7)
    bounds = [1, 2, 3, 10, 1000, 2 ** 31, 2 ** 32 - 1, 2 ** 32, 2 ** 32 + 1, 2 ** 40, 2 ** 62, 2 ** 63 - 1]
    ops = []
    for _ in range(20000):
        k = rnd.randrange(3)
        ops.append((0, 0.0, 0) if k == 0 else (1, 0.0, rnd.choice(bounds)) if k == 1
                   else (2, rnd.choice([1.0, 0.25, 1e-3, 37.5]), 0))
    # make sure the rare ziggurat branches are reached
    ops += [(2, 1.0, 0)] * 30000
    for bg in (np.random.PCG64, np.random.MT19937, np.random.Philox, np.random.SFC64):
        g1, g2 = np.random.Generator(bg(2024)), np.random.Generator(bg(2024))
        want = []
        for op, a, n in ops:
            if op == 0:
                want.append(g1.random())
            elif op == 1:
                want.append(float(g1.integers(0, n)))
            else:
                want.append(g1.exponential(a))
        with g2.bit_generator.lock:
            got = _rs.draws(g2.bit_generator.capsule, ops)
        if got != want or not _same(g1.bit_generator.state, g2.bit_generator.state):
            return False
    return True


def _same(a, b):
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(_same(a[k], b[k]) for k in a)
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        return np.array_equal(a, b)
    return a == b


def _enabled():
    global _OK
    if _OK is None:
        try:
            _OK = _selftest()
        except Exception:  # noqa: BLE001
            _OK = False
    return _OK


def _pristine():
    cls, d = _LISTDICT
    return _sim._ListDict_ is cls and all(vars(cls).get(k) is v for k, v in d.items())


def _number(x, allow_inf=False):
    if type(x) is int:
        return -_EXACT <= x <= _EXACT
    if type(x) is float:
        return x == x and (allow_inf or abs(x) != float("inf"))
    return False


def _index(G):
    nodes = list(G)
    if not nodes:
        return None
    t = type(nodes[0])
    if t is int:
        if any(type(u) is not int or not -2 ** 62 <= u < 2 ** 62 for u in nodes):
            return None
    elif t is str:
        if any(type(u) is not str for u in nodes):
            return None
    else:
        return None
    return nodes, {u: i for i, u in enumerate(nodes)}


def _members(seq, idx):
    try:
        return [idx[u] for u in seq]
    except (KeyError, TypeError):
        return None


def _csr(G, nodes, idx):
    indptr, adj = [0], []
    for u in nodes:
        adj.extend(idx[v] for v in G.neighbors(u))
        indptr.append(len(adj))
    return indptr, adj


def _run(sis, G, tau, gamma, initial_infecteds, initial_recovereds, rho, tmin, tmax, rng):
    """EoN's set-up (same order of checks and draws), then the Rust loop. ``None`` means
    the arguments are outside the fast path (checked before anything is drawn)."""
    if not (_enabled() and _pristine()) or G.is_directed() or (rho is not None and initial_infecteds is not None):
        return None
    if rng is not None and type(rng) is not np.random.Generator:
        return None
    if not (_number(tmin) and _number(tmax, allow_inf=True)):
        return None
    try:
        ftau, fgamma = float(tau), float(gamma)
    except Exception:  # noqa: BLE001
        return None
    if not (ftau >= 0 and fgamma >= 0 and ftau != float("inf") and fgamma != float("inf")):
        return None
    ix = _index(G)
    if ix is None:
        return None
    nodes, idx = ix
    given_inf = None
    if initial_infecteds is not None:
        if G.has_node(initial_infecteds):
            given_inf = [initial_infecteds]
        elif type(initial_infecteds) in (list, tuple):
            given_inf = initial_infecteds
        else:
            return None
        if _members(given_inf, idx) is None:
            return None
    if initial_recovereds is None:
        initial_recovereds = []
    elif type(initial_recovereds) not in (list, tuple) or _members(initial_recovereds, idx) is None:
        return None
    if rho is not None and type(rho) not in (int, float):
        return None
    # --- from here on: EoN's own statements, in EoN's order ---
    if rng is None:
        rng = np.random.default_rng()
    if initial_infecteds is None:
        if rho is None:
            initial_number = 1
        else:
            initial_number = int(round(G.order() * rho))
        initial_infecteds = rng.choice(list(G), initial_number, replace=False).tolist()
    else:
        initial_infecteds = given_inf
    inf = _members(initial_infecteds, idx)
    rec = _members(initial_recovereds, idx) if not sis else []
    i0 = len(initial_infecteds)
    r0 = len(initial_recovereds) if not sis else 0
    s0 = G.order() - i0 - r0
    indptr, adj = _csr(G, nodes, idx)
    with rng.bit_generator.lock:
        res = _rs.gillespie_run(rng.bit_generator.capsule, sis, indptr, adj, inf, rec, ftau, fgamma,
                                float(tmin), float(tmax), s0, i0, r0)
    if len(res) == 3:  # EoN would fail removing a link
        raise KeyError((nodes[res[1]], nodes[res[2]]))
    times, S, I, R = res
    times = np.concatenate((np.array([tmin]), times)) if len(times) else np.array([tmin])
    return (times, S, I) if sis else (times, S, I, R)


def Gillespie_SIR(G, tau, gamma, initial_infecteds=None, initial_recovereds=None, rho=None, tmin=0,
                  tmax=float('Inf'), recovery_weight=None, transmission_weight=None, *, rng=None,
                  return_full_data=False, sim_kwargs=None):
    """Drop-in for ``EoN.Gillespie_SIR`` (identical result and generator state)."""
    if recovery_weight is None and transmission_weight is None and not return_full_data:
        r = _run(False, G, tau, gamma, initial_infecteds, initial_recovereds, rho, tmin, tmax, rng)
        if r is not None:
            return r
    return _UP["Gillespie_SIR"](G, tau, gamma, initial_infecteds, initial_recovereds, rho, tmin, tmax,
                                recovery_weight, transmission_weight, rng=rng,
                                return_full_data=return_full_data, sim_kwargs=sim_kwargs)


def Gillespie_SIS(G, tau, gamma, initial_infecteds=None, rho=None, tmin=0, tmax=100, recovery_weight=None,
                  transmission_weight=None, *, rng=None, return_full_data=False, sim_kwargs=None):
    """Drop-in for ``EoN.Gillespie_SIS`` (identical result and generator state)."""
    if recovery_weight is None and transmission_weight is None and not return_full_data:
        r = _run(True, G, tau, gamma, initial_infecteds, None, rho, tmin, tmax, rng)
        if r is not None:
            return r
    return _UP["Gillespie_SIS"](G, tau, gamma, initial_infecteds, rho, tmin, tmax, recovery_weight,
                                transmission_weight, rng=rng, return_full_data=return_full_data,
                                sim_kwargs=sim_kwargs)


def install():
    for mod in (_EoN, _sim):
        mod.Gillespie_SIR = Gillespie_SIR
        mod.Gillespie_SIS = Gillespie_SIS


def uninstall():
    for mod in (_EoN, _sim):
        mod.Gillespie_SIR = _UP["Gillespie_SIR"]
        mod.Gillespie_SIS = _UP["Gillespie_SIS"]

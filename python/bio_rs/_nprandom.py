"""Check that the Rust ``numpy.random.Generator`` draws (``br-nprandom``) match NumPy.

Used by every module whose Rust code draws from a NumPy ``Generator``'s bit generator. The
check runs once, the first time it is needed, for PCG64, MT19937, Philox and SFC64; if
anything differs, those modules leave the work to the upstream library.
"""
import random as _random

import numpy as np

from bio_rs._core import nprandom as _rs

BIT_GENERATORS = (np.random.PCG64, np.random.MT19937, np.random.Philox, np.random.SFC64)
_OK = None


def _selftest():
    rnd = _random.Random(7)
    bounds = [1, 2, 3, 10, 1000, 2 ** 31, 2 ** 32 - 1, 2 ** 32, 2 ** 32 + 1, 2 ** 40, 2 ** 62, 2 ** 63 - 1]
    ops = []
    for _ in range(20000):
        k = rnd.randrange(4)
        ops.append((0, 0.0, 0) if k == 0 else (1, 0.0, rnd.choice(bounds)) if k == 1
                   else (2, rnd.choice([1.0, 0.25, 1e-3, 37.5]), 0) if k == 2
                   else (3, rnd.choice([1.0, 1, 0.5, 3.0]), 0))
    # make sure the rare ziggurat branches are reached
    ops += [(2, 1.0, 0)] * 30000
    for bg in BIT_GENERATORS:
        g1, g2 = np.random.Generator(bg(2024)), np.random.Generator(bg(2024))
        want = []
        for op, a, n in ops:
            if op == 0:
                want.append(g1.random())
            elif op == 1:
                want.append(float(g1.integers(0, n)))
            elif op == 2:
                want.append(g1.exponential(a))
            else:
                want.append(g1.uniform(0, a))
        with g2.bit_generator.lock:
            got = _rs.draws(g2.bit_generator.capsule, [(op, float(a), n) for op, a, n in ops])
        if got != want or not same_state(g1.bit_generator.state, g2.bit_generator.state):
            return False
    return True


def same_state(a, b):
    """``a == b`` for bit generator states (which may hold NumPy arrays)."""
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(same_state(a[k], b[k]) for k in a)
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        return np.array_equal(a, b)
    return a == b


def enabled():
    """``True`` once the Rust draws have been checked against NumPy."""
    global _OK
    if _OK is None:
        try:
            _OK = _selftest()
        except Exception:  # noqa: BLE001
            _OK = False
    return _OK


def supported(rng):
    """``rng`` is a plain ``numpy.random.Generator`` on a checked bit generator."""
    return type(rng) is np.random.Generator and type(rng.bit_generator) in BIT_GENERATORS and enabled()

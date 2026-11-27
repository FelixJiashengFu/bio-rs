import multiprocessing as mp
import sys

import numpy as np
import pytest

from bio_rs._core import phenograph as rs


def _child(q, idx):
    q.put(rs.jaccard(idx).tobytes())


@pytest.mark.skipif(sys.platform == "win32", reason="no fork on Windows")
def test_parallel_kernels_work_in_a_forked_child():
    # The parent starts rayon's thread pool; a forked child has none of its threads and
    # must still finish (it computes on its own thread).
    idx = np.random.default_rng(0).integers(0, 3000, (3000, 20)).astype(np.uint32)
    want = rs.jaccard(idx).tobytes()
    ctx = mp.get_context("fork")
    q = ctx.Queue()
    p = ctx.Process(target=_child, args=(q, idx))
    p.start()
    try:
        got = q.get(timeout=60)  # read before join: a child with queued data cannot exit
    finally:
        p.join(10)
        if p.is_alive():
            p.kill()
    assert got == want

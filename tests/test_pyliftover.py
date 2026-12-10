import io
import os
import random

import numpy as np
import pytest
from pyliftover import LiftOver as UpLiftOver
from pyliftover.liftover import LiftOver as UpLO

from bio_rs import pyliftover as br

DATA = os.path.join(os.path.dirname(__file__), "data")
UP_CONVERT = UpLO.convert_coordinate


def synthetic_chain_file(seed, n_chains=60, chroms=("chrA", "chrB", "chrC"), size=200_000):
    """Random but valid .over.chain text with heavy overlap, tied scores and both strands."""
    rnd = random.Random(seed)
    out = []
    sizes = {c: size + 1000 * i for i, c in enumerate(chroms)}
    tsizes = {"t" + c: 2 * size + 77 * i for i, c in enumerate(chroms)}
    for k in range(n_chains):
        src = rnd.choice(chroms)
        tgt = "t" + rnd.choice(chroms)
        nblk = rnd.randint(1, 25)
        blocks = [(rnd.randint(1, 3000), rnd.randint(0, 500), rnd.randint(0, 500)) for _ in range(nblk)]
        span_s = sum(b[0] + b[1] for b in blocks[:-1]) + blocks[-1][0]
        span_t = sum(b[0] + b[2] for b in blocks[:-1]) + blocks[-1][0]
        s0 = rnd.randint(0, sizes[src] - span_s)
        t0 = rnd.randint(0, tsizes[tgt] - span_t)
        score = rnd.choice([1000, 2000, 5000, rnd.randint(1, 10**11)])
        strand = rnd.choice("+-")
        out.append(f"chain {score} {src} {sizes[src]} + {s0} {s0 + span_s} {tgt} {tsizes[tgt]} {strand} "
                   f"{t0} {t0 + span_t} {k}")
        for b in blocks[:-1]:
            out.append(f"{b[0]}\t{b[1]}\t{b[2]}")
        out.append(str(blocks[-1][0]))
        out.append("")
    return ("\n".join(out) + "\n").encode()


def make(data):
    return UpLiftOver(io.BytesIO(data)), br.LiftOver(io.BytesIO(data))


def query_points(lo, rnd, n):
    pts = []
    for c in lo.chain_file.chains:
        for (s, e, _) in c.blocks:
            pts += [(c.source_name, s - 1), (c.source_name, s), (c.source_name, e - 1), (c.source_name, e)]
    pts = rnd.sample(pts, min(n, len(pts)))
    names = sorted({c.source_name for c in lo.chain_file.chains})
    pts += [(rnd.choice(names), rnd.randint(-5, 400_000)) for _ in range(n)]
    pts += [("chrUnknown", 5), ("chrA", 0), ("chrA", -1)]
    return pts


@pytest.mark.parametrize("seed", range(12))
def test_synthetic_exact(seed):
    data = synthetic_chain_file(seed)
    up, fast = make(data)
    rnd = random.Random(seed)
    for chrom, pos in query_points(up, rnd, 1500):
        for strand in ("+", "-"):
            assert fast.convert_coordinate(chrom, pos, strand) == UP_CONVERT(up, chrom, pos, strand)


def test_multiple_hits_and_ties_occur():
    """The synthetic files really exercise ordering (several hits, equal scores)."""
    up, _ = make(synthetic_chain_file(3, n_chains=150))
    rnd = random.Random(0)
    multi = tie = 0
    for chrom, pos in query_points(up, rnd, 3000):
        r = UP_CONVERT(up, chrom, pos)
        if r and len(r) > 1:
            multi += 1
            tie += len({x[3] for x in r}) < len(r)
    assert multi > 50 and tie > 5


@pytest.mark.parametrize("fname", ["hg17ToHg18.over.chain.gz", "mds42.to.mg1655.liftOver"])
def test_real_chain_files(fname):
    up = UpLiftOver(os.path.join(DATA, fname))
    fast = br.LiftOver(os.path.join(DATA, fname))
    rnd = random.Random(1)
    for chrom, pos in query_points(up, rnd, 4000):
        for strand in ("+", "-"):
            assert fast.convert_coordinate(chrom, pos, strand) == UP_CONVERT(up, chrom, pos, strand)


def test_upstream_doctest_values():
    lo = br.LiftOver(os.path.join(DATA, "mds42.to.mg1655.liftOver"))
    r = lo.convert_coordinate("AP012306.1", 16000)
    assert r[0][:3] == ("Chromosome", 21175, "+")


def test_types_and_fallbacks():
    data = synthetic_chain_file(5)
    up, fast = make(data)
    c = up.chain_file.chains[0]
    s = c.blocks[0][0]
    for args in [(c.source_name.encode(), s), (c.source_name, np.int64(s)), (c.source_name, float(s)),
                 (c.source_name, True), (c.source_name, s, "x"), (c.source_name, 1 << 60), ("nope", s)]:
        a = fast.convert_coordinate(*args)
        b = UP_CONVERT(up, *args)
        assert a == b
        if a:
            assert [type(x[1]) for x in a] == [type(x[1]) for x in b]


def test_batch_methods():
    data = synthetic_chain_file(7, n_chains=100)
    up, fast = make(data)
    rnd = random.Random(2)
    pts = query_points(up, rnd, 2000)
    chroms = [p[0] for p in pts]
    pos = np.array([p[1] for p in pts], dtype=np.int64)
    exp = [UP_CONVERT(up, c, int(p), "-") for c, p in zip(chroms, pos)]
    assert fast.convert_coordinates(chroms, pos, "-") == exp
    one = [p for p in pts if p[0] == "chrB"]
    arr = np.array([p[1] for p in one])
    got = fast.lift_array("chrB", arr)
    for i, p in enumerate(arr):
        r = UP_CONVERT(up, "chrB", int(p))
        assert got["n_hits"][i] == len(r)
        if r:
            assert (got["chrom"][i], got["pos"][i], got["strand"][i], got["score"][i]) == r[0]
        else:
            assert got["chrom"][i] is None


def test_install_uninstall():
    data = synthetic_chain_file(9)
    lo = UpLiftOver(io.BytesIO(data))
    c = lo.chain_file.chains[0]
    exp = lo.convert_coordinate(c.source_name, c.blocks[0][0])
    br.install()
    try:
        assert UpLO.convert_coordinate is not UP_CONVERT
        assert lo.convert_coordinate(c.source_name, c.blocks[0][0]) == exp
        assert "_bio_rs_index" in lo.__dict__
    finally:
        br.uninstall()
    assert UpLO.convert_coordinate is UP_CONVERT


def test_batch_validation_and_empty_inputs():
    up, fast = make(synthetic_chain_file(5))
    chain = up.chain_file.chains[0]
    chrom, pos = chain.source_name, chain.blocks[0][0]
    assert fast.convert_coordinates(chrom.encode(), [[pos]]) == [up.convert_coordinate(chrom, pos)]
    assert fast.convert_coordinates(chrom, []) == []
    assert all(a.size == 0 for a in fast.lift_array(chrom.encode(), []).values())
    for positions in (np.array([2**64 - 1], dtype=np.uint64), [-2**63], [2**53]):
        with pytest.raises(ValueError, match="coordinate outside"):
            fast.convert_coordinates(chrom, positions)
        with pytest.raises(ValueError, match="coordinate outside"):
            fast.lift_array("unknown", positions)
    with pytest.raises(ValueError, match="different lengths"):
        fast.convert_coordinates([chrom], [pos, pos])
    assert fast.convert_coordinate("\ud800", pos) is None


def test_native_out_of_range_coordinate_is_a_value_error():
    _, fast = make(synthetic_chain_file(5))
    chrom = fast.chain_file.chains[0].source_name
    with pytest.raises(ValueError, match="coordinate outside"):
        br.index_for(fast).convert_coordinate(chrom, -2**63, True)

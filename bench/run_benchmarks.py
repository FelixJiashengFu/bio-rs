"""bio-rs benchmarks: upstream vs bio-rs on synthetic inputs (min of 3 interleaved rounds).

Run from the repository root after ``maturin develop --release``:
    python bench/run_benchmarks.py [--quick]
The GPL adapter benchmarks run only if ``bio-rs-gpl`` is installed.
"""
import argparse
import gc
import io
import random
import sys
import time

import numpy as np

sys.path.insert(0, "tests")


def best(fn, rounds):
    ts = []
    for _ in range(rounds):
        gc.collect()
        t = time.perf_counter()
        fn()
        ts.append(time.perf_counter() - t)
    return min(ts)


def bench_pyliftover(quick):
    from pyliftover.liftover import LiftOver as UpLO
    from test_pyliftover import synthetic_chain_file

    from bio_rs import pyliftover as br
    data = synthetic_chain_file(1, n_chains=3000, size=50_000_000)
    up = UpLO(io.BytesIO(data))
    fast = br.LiftOver(io.BytesIO(data))
    br.index_for(fast)
    rnd = random.Random(0)
    n = 20_000 if quick else 200_000
    q = [(rnd.choice(["chrA", "chrB", "chrC"]), rnd.randint(0, 50_000_000)) for _ in range(n)]
    chroms = [c for c, _ in q]
    pos = np.array([p for _, p in q])
    a = lambda: [UpLO.convert_coordinate(up, c, p) for c, p in q]
    b = lambda: [fast.convert_coordinate(c, p) for c, p in q]
    c = lambda: fast.convert_coordinates(chroms, pos)
    one = pos.copy()
    d_up = lambda: [UpLO.convert_coordinate(up, "chrA", int(p)) for p in one]
    d = lambda: fast.lift_array("chrA", one)
    return [(f"pyliftover convert_coordinate ×{n}", a, b), (f"pyliftover convert_coordinates (batch) ×{n}", a, c),
            (f"pyliftover lift_array ×{n}", d_up, d)]


def bench_dendropy(quick):
    from test_dendropy import tree

    from bio_rs import dendropy as bd
    n = 400 if quick else 1500
    t = tree(1, n=n)
    up = lambda: bd._UP["compile_from_tree"](bd._PDM(), t)
    fast = lambda: bd.compile_from_tree(bd._PDM(), t)
    mat = lambda: bd.patristic_matrix(t)
    t2 = tree(2, n=200)
    pdm = t2.phylogenetic_distance_matrix()
    taxa = list(pdm.taxon_iter())
    comms = [set(random.Random(k).sample(taxa, 30)) for k in range(3)]
    reps = 100 if quick else 1000

    def ses_up():
        pdm.standardized_effect_size_mean_pairwise_distance(comms, num_randomization_replicates=reps,
                                                            rng=random.Random(1))

    def ses_fast():
        bd.install()
        try:
            ses_up()
        finally:
            bd.uninstall()
    return [(f"DendroPy phylogenetic_distance_matrix, {n} taxa (exact dicts)", up, fast),
            (f"DendroPy patristic_matrix (new), {n} taxa", up, mat),
            (f"DendroPy SES-MPD, 200 taxa, 3 communities, {reps} replicates", ses_up, ses_fast)]


def bench_obonet(quick):
    from test_obonet import synthetic_obo

    from bio_rs import obonet as bo
    lines = io.StringIO(synthetic_obo(1, n_terms=5000 if quick else 40000)).readlines()
    up = lambda: bo._UP["get_sections"](iter(lines))
    fast = lambda: bo.get_sections(iter(lines))
    return [(f"obonet get_sections, {len(lines)} lines", up, fast)]


def bench_propy(quick):
    try:
        from bio_rs_gpl import propy as bp
    except ImportError:
        return []
    from propy import PyPro
    rnd = random.Random(2)
    seq = "".join(rnd.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(500))
    up = lambda: PyPro.GetProDes(seq).GetALL()

    def fast():
        bp.install()
        try:
            up()
        finally:
            bp.uninstall()
    fast()  # warm the 20 x 20 pair tables
    return [("propy3 GetALL, 500 residues (bio-rs-gpl)", up, fast)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    rounds = 1 if args.quick else 3
    rows = []
    for mk in (bench_pyliftover, bench_dendropy, bench_obonet, bench_propy):
        for name, up, fast in mk(args.quick):
            tu, tf = [], []
            for _ in range(rounds):
                tu.append(best(up, 1))
                tf.append(best(fast, 1))
            rows.append((name, min(tu), min(tf)))
            print(f"{name}: upstream {min(tu):.4f} s, bio-rs {min(tf):.4f} s, {min(tu) / min(tf):.1f}x", flush=True)
    print("\n| Benchmark | upstream | bio-rs | speed-up |\n|---|---|---|---|")
    for name, a, b in rows:
        print(f"| {name} | {a:.3g} s | {b:.3g} s | {a / b:.1f}× |")


if __name__ == "__main__":
    main()

"""Time upstream and bio-rs on synthetic inputs after `maturin develop --release`.

Use `--list-suites` to see the individually selectable benchmarks, and see
`bench/RESULTS.md` for an environment and a recorded run.
"""
import argparse
import gc
import io
import platform
import random
import sys
import time
from importlib import import_module
from importlib.metadata import version
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests"))


def elapsed(fn):
    gc.collect()
    start = time.perf_counter()
    fn()
    return time.perf_counter() - start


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


def bench_newick(quick):
    from test_dendropy import random_newick

    from bio_rs import newick as bn
    n = 2000 if quick else 20000
    s = random_newick(n, random.Random(1), missing=0.1)
    return [(f"newick.loads, {n} leaves", lambda: bn._UP["loads"](s), lambda: bn.loads(s))]


def synthetic_vcf(n_samples, n_records, seed=0):
    rnd = random.Random(seed)
    out = ["##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n",
           '##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">\n',
           '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">\n',
           '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n',
           '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n',
           '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n',
           '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n',
           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
           + "\t".join(f"S{i}" for i in range(n_samples)) + "\n"]
    pos = 0
    for r in range(n_records):
        pos += rnd.randint(1, 500)
        ref = rnd.choice("ACGT")
        alt = rnd.choice([c for c in "ACGT" if c != ref])
        calls = "\t".join(f"{rnd.choice(['0/0', '0/1', '1/1', './.', '0|1'])}:{rnd.randint(0, 99)}:"
                          f"{rnd.randint(0, 99)}:{rnd.randint(0, 50)},{rnd.randint(0, 50)}" for _ in range(n_samples))
        out.append(f"chr1\t{pos}\trs{r}\t{ref}\t{alt}\t{rnd.random() * 100:.2f}\tPASS\t"
                   f"DP={rnd.randint(10, 2000)};AF={rnd.random():.4f}\tGT:DP:GQ:AD\t{calls}\n")
    return "".join(out)


def bench_vcfpy(quick):
    import vcfpy

    from bio_rs import vcfpy as bv
    n = 500 if quick else 5000
    text = synthetic_vcf(100, n)

    def read():
        for rec in vcfpy.Reader.from_stream(io.StringIO(text)):
            rec.calls

    def fast():
        bv.install()
        try:
            read()
        finally:
            bv.uninstall()
    return [(f"vcfpy Reader, {n} records x 100 samples", read, fast)]


def bench_pyvcf(quick):
    import vcf

    from bio_rs import pyvcf as bp
    n = 500 if quick else 5000
    text = synthetic_vcf(100, n)

    def read():
        for rec in vcf.Reader(fsock=io.StringIO(text)):
            rec.samples

    def fast():
        bp.install()
        try:
            read()
        finally:
            bp.uninstall()
    return [(f"PyVCF3 Reader, {n} records x 100 samples", read, fast)]


def bench_pyvolve(quick):
    import numpy as np
    import pyvolve

    from bio_rs import _nprandom
    from bio_rs import pyvolve as bp
    _nprandom.enabled()  # one-time check of the Rust draws against NumPy
    rnd = random.Random(1)
    nodes = [f"t{i}:{rnd.random() * 0.1:.4f}" for i in range(50)]
    while len(nodes) > 1:
        a, b = nodes.pop(rnd.randrange(len(nodes))), nodes.pop(rnd.randrange(len(nodes)))
        nodes.append(f"({a},{b}):{rnd.random() * 0.1:.4f}")
    tree = pyvolve.read_tree(tree=nodes[0].rsplit(":", 1)[0] + ";")
    out = []
    for label, model, params, size in (("nucleotide", "nucleotide", None, 200 if quick else 2000),
                                       ("codon (GY, omega=0.5)", "GY", {"omega": 0.5}, 30 if quick else 300)):
        np.random.seed(0)
        part = pyvolve.Partition(models=pyvolve.Model(model, params), size=size)

        def run(part=part):
            pyvolve.Evolver(tree=tree, partitions=part)(seqfile=None, ratefile=None, infofile=None, seed=1)

        def fast(run=run):
            bp.install()
            try:
                run()
            finally:
                bp.uninstall()
        out.append((f"Pyvolve Evolver, 50 taxa, {size} sites, {label}", run, fast))
    return out


def bench_modlamp(quick):
    from modlamp.descriptors import GlobalDescriptor, PeptideDescriptor

    from bio_rs import modlamp as bm
    bm.enabled(), bm.pi_enabled()  # one-time self-tests against upstream
    rnd = random.Random(2)
    n = 300 if quick else 3000
    seqs = ["".join(rnd.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(rnd.randint(10, 50))) for _ in range(n)]
    out = []
    for label, scale, call in (("calculate_crosscorr(7), pepcats", "pepcats", lambda d: d.calculate_crosscorr(7)),
                               ("calculate_crosscorr(7), z5 (mixed int/float)", "z5",
                                lambda d: d.calculate_crosscorr(7)),
                               ("calculate_autocorr(7), z5", "z5", lambda d: d.calculate_autocorr(7)),
                               ("calculate_arc(), peparc", "peparc", lambda d: d.calculate_arc()),
                               ("isoelectric_point()", None, lambda d: d.isoelectric_point())):
        d = GlobalDescriptor(seqs) if scale is None else PeptideDescriptor(seqs, scale)

        def run(d=d, call=call):
            call(d)

        def fast(run=run):
            bm.install()
            try:
                run()
            finally:
                bm.uninstall()
        run()  # start joblib's worker pool outside the timing
        out.append((f"modlAMP {label}, {n} peptides of 10-50 aa", run, fast))
    return out


def bench_phenograph(quick):
    try:
        import importlib

        core = importlib.import_module("phenograph.core")
    except ImportError:
        return []
    import contextlib

    from bio_rs import phenograph as bp
    rng = np.random.default_rng(0)
    n = 4000 if quick else 20000
    data = rng.normal(0, 5, (10, 30))[rng.integers(0, 10, n)] + rng.normal(0, 1, (n, 30))
    with contextlib.redirect_stdout(io.StringIO()):
        idx = core.find_neighbors(data, k=30, n_jobs=1)[1]
    out = []
    for name in ("jaccard_kernel", "parallel_jaccard_kernel"):
        up, fast = bp._UP[name], getattr(bp, name)
        label = "n_jobs=1" if name == "jaccard_kernel" else "default n_jobs=-1, multiprocessing"
        out.append((f"PhenoGraph {name} ({label}), {n} cells, k=30",
                    lambda up=up: up(idx), lambda fast=fast: fast(idx)))
    return out


def synthetic_obo(n_terms, seed=0):
    """GO-like DAG: 13 levels per namespace, parents from a local window of the level above."""
    import random
    rnd = random.Random(seed)
    out = ["format-version: 1.2", "data-version: releases/2026-01-01", "ontology: go", ""]
    tid = 0
    for ns, share in (("biological_process", 0.62), ("molecular_function", 0.24), ("cellular_component", 0.14)):
        nk = int(n_terms * share)
        levels = []
        for w in [0, 0.002, 0.01, 0.03, 0.06, 0.1, 0.14, 0.16, 0.16, 0.13, 0.1, 0.06, 0.038]:
            sz = 1 if w == 0 else max(1, int(nk * w))
            levels.append(list(range(tid, tid + sz)))
            tid += sz
        for L, ids in enumerate(levels):
            for pos, i in enumerate(ids):
                out += ["[Term]", f"id: GO:{i:07d}", f"name: term {i}", f"namespace: {ns}"]
                if L:
                    ps = set()
                    for _ in range(1 if rnd.random() < 0.55 else (2 if rnd.random() < 0.8 else 3)):
                        cand = levels[L - 1 if L < 2 or rnd.random() < 0.85 else L - 2]
                        c = int(pos / len(ids) * len(cand)) + rnd.randint(-3, 3)
                        ps.add(cand[min(len(cand) - 1, max(0, c))])
                    out += [f"is_a: GO:{p:07d} ! term {p}" for p in sorted(ps)]
                out.append("")
    return "\n".join(out) + "\n"


def bench_goatools(quick):
    try:
        from goatools.go_enrichment import GOEnrichmentStudy
        from goatools.obo_parser import GODag
    except ImportError:
        return []
    import contextlib
    import itertools
    import os
    import random
    import tempfile

    from bio_rs import goatools as bg
    n_terms, n_genes = (12000, 6000) if quick else (45000, 20000)
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "go.obo")
        with open(path, "w") as f:
            f.write(synthetic_obo(n_terms))
        with contextlib.redirect_stdout(io.StringIO()):
            dag = GODag(path)
    rnd = random.Random(0)
    terms = sorted(t for t, rec in dag.items() if rec.depth >= 5)
    cum = list(itertools.accumulate(rnd.paretovariate(1.2) for _ in terms))
    genes = [f"G{i:05d}" for i in range(n_genes)]
    assoc = {g: set(rnd.choices(terms, cum_weights=cum, k=1 + int(rnd.expovariate(1 / 6)))) for g in genes}
    with contextlib.redirect_stdout(io.StringIO()):
        g = GOEnrichmentStudy(genes, assoc, dag, methods=["fdr_bh"], log=None)
        g_up = GOEnrichmentStudy(genes, {k: set(v) for k, v in assoc.items()}, dag, methods=["fdr_bh"],
                                 log=None, alternative="greater")
    hot = rnd.sample(terms, 5)
    pool = [x for x in genes if assoc[x] & set(hot)]
    out = []
    for size in (400, 2000):
        study = set(rnd.sample(pool, min(len(pool), size // 3)))
        study |= set(rnd.sample(genes, size - len(study)))

        def run(obj, patched, study=study):
            def f():
                (bg.install if patched else bg.uninstall)()
                try:
                    return obj.run_study(study, log=None)
                finally:
                    bg.uninstall()
            return f
        out.append((f"GOATOOLS run_study, {n_genes} genes, {len(dag)} GO IDs, {size}-gene study (two-sided)",
                    run(g, False), run(g, True)))
        if size == 400:
            out.append((f"GOATOOLS run_study, {size}-gene study, alternative='greater'",
                        run(g_up, False), run(g_up, True)))
    out.append((f"GOATOOLS get_terms (population), {n_genes} genes",
                lambda: bg._UP_GET_TERMS("population", genes, assoc, dag, None),
                lambda: bg.get_terms("population", genes, assoc, dag, None)))
    return out


def bench_sigprofiler(quick):
    try:
        from SigProfilerMatrixGenerator.scripts import SigProfilerMatrixGeneratorFunc as matgen
        from SigProfilerMatrixGenerator.scripts import reference_genome_manager as rgm
        from SigProfilerMatrixGenerator.scripts import save_tsb_192
    except ImportError:
        return []
    import atexit
    import contextlib
    import hashlib
    import pathlib
    import random
    import shutil
    import tempfile

    from bio_rs import sigprofiler as bs
    L, n_samples, n_mut = (1_000_000, 4, 10_000) if quick else (4_000_000, 10, 20_000)
    root = pathlib.Path(tempfile.mkdtemp(prefix="bio-rs-spm-"))
    atexit.register(shutil.rmtree, root, True)
    rnd = random.Random(0)
    strings = root / "chrom_string" / "biorsbench"
    strings.mkdir(parents=True)
    seqs = {}
    for c in ("1", "2", "3"):
        seqs[c] = "N" * 5000 + "".join(rnd.choices("ACGT", weights=[3, 2, 2, 3], k=L - 10000)) + "N" * 5000
        (strings / f"{c}.txt").write_text(seqs[c])
    tx = root / "tx"
    tx.mkdir()
    rows = ["Gene stable ID\tTranscript stable ID\tChromosome/scaffold name\tStrand\tTranscript start (bp)\tTranscript end (bp)"]
    for c in seqs:
        for g in range(150):
            st = rnd.randint(10_000, L - 120_000)
            rows.append(f"G{c}{g}\tT{c}{g}\t{c}\t{rnd.choice(['1', '-1'])}\t{st}\t{st + rnd.randint(2000, 100_000)}")
    (tx / "t.txt").write_text("\n".join(rows) + "\n")
    tsb = root / "tsb" / "biorsbench"
    with contextlib.redirect_stdout(io.StringIO()):
        save_tsb_192.save_tsb(str(strings) + "/", str(tx) + "/", str(tsb) + "/")
    rgm.CHECKSUMS["biorsbench"] = {p.stem: hashlib.md5(p.read_bytes()).hexdigest() for p in tsb.glob("*.txt")}
    vcf = root / "vcf"
    vcf.mkdir()
    for k in range(n_samples):
        out = []
        for _ in range(n_mut):
            c = rnd.choice("123")
            p = rnd.randint(6000, L - 6000)
            ref = seqs[c][p - 1]
            r = rnd.random()
            if r < 0.9:
                out.append((c, p, ref, rnd.choice([b for b in "ACGT" if b != ref])))
            elif r < 0.93:
                ref2 = seqs[c][p - 1:p + 1]
                out.append((c, p, ref2, "".join(rnd.choice([b for b in "ACGT" if b != x]) for x in ref2)))
            elif r < 0.97:
                out.append((c, p, seqs[c][p - 1:p + rnd.randint(1, 6)], ref))
            else:
                out.append((c, p, ref, ref + "".join(rnd.choices("ACGT", k=rnd.randint(1, 5)))))
        out.sort(key=lambda t: (t[0], t[1]))
        with open(vcf / f"S{k:02d}.vcf", "w") as f:
            f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            f.writelines(f"{c}\t{p}\t.\t{ref}\t{alt}\t.\tPASS\t.\n" for c, p, ref, alt in out)

    def run(patched):
        def f():
            d = root / "run"
            shutil.rmtree(d, ignore_errors=True)
            shutil.copytree(vcf, d)
            (bs.install if patched else bs.uninstall)()
            try:
                with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                    return matgen.SigProfilerMatrixGeneratorFunc("bench", "biorsbench", str(d) + "/", plot=False,
                                                                 seqInfo=False, volume=str(root))
            finally:
                bs.uninstall()
        return f
    total = n_samples * n_mut
    return [(f"SigProfilerMatrixGeneratorFunc, {n_samples} samples, {total} variants (SBS, DBS, ID matrices)",
             run(False), run(True))]


def bench_eon(quick):
    import EoN
    import networkx as nx

    from bio_rs import eon as be
    be._enabled()  # one-time check of the Rust draws against NumPy
    n = 2000 if quick else 10000
    G = nx.fast_gnp_random_graph(n, 8 / n, seed=2)
    H = nx.fast_gnp_random_graph(2000, 0.003, seed=1)

    def sir(f):
        return lambda: f(G, 0.4, 1.0, rho=0.001, rng=np.random.default_rng(5))

    def sis(f):
        return lambda: f(H, 0.5, 1.0, tmax=5, rng=np.random.default_rng(4))
    return [(f"EoN Gillespie_SIR, {n} nodes", sir(be._UP["Gillespie_SIR"]), sir(be.Gillespie_SIR)),
            ("EoN Gillespie_SIS, 2000 nodes, tmax=5", sis(be._UP["Gillespie_SIS"]), sis(be.Gillespie_SIS))]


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


def bench_gpl3(quick):
    try:
        from bio_rs_gpl3 import toytree as btt
        from bio_rs_gpl3 import treeswift as bts
    except ImportError:
        return []
    import toytree
    import treeswift
    from test_dendropy import random_newick
    out = []
    n = 500 if quick else 2000
    t = treeswift.read_tree_newick(random_newick(n, random.Random(1)))
    out.append((f"TreeSwift distance_matrix (dict), {n} leaves (bio-rs-gpl3)",
                lambda: bts._UP["distance_matrix"](t), lambda: bts.distance_matrix(t)))
    out.append((f"TreeSwift distance_matrix_array (new), {n} leaves (bio-rs-gpl3)",
                lambda: bts._UP["distance_matrix"](t), lambda: bts.distance_matrix_array(t)))
    n = 2000 if quick else 20000
    s = random_newick(n, random.Random(1))

    def fast():
        btt.install()
        try:
            toytree.tree(s)
        finally:
            btt.uninstall()
    out.append((f"toytree.tree (parse), {n} tips (bio-rs-gpl3)", lambda: toytree.tree(s), fast))
    try:
        import baltic

        from bio_rs_gpl3 import baltic as bbt
    except ImportError:
        baltic = None
    if baltic is not None:
        sys.setrecursionlimit(max(sys.getrecursionlimit(), 100000))

        def with_fast(f):
            def g():
                bbt.install()
                try:
                    f()
                finally:
                    bbt.uninstall()
            return g
        parse = lambda: baltic.make_tree(s, "divergence")  # noqa: E731
        out.append((f"baltic make_tree, {n} tips (bio-rs-gpl3)", parse, with_fast(parse)))
        laid = baltic.make_tree(s, "divergence")
        laid.traverse_tree()
        layout = lambda: laid.sort_branches()  # noqa: E731
        out.append((f"baltic sort_branches (layout), {n} tips (bio-rs-gpl3)", layout, with_fast(layout)))
    try:
        import peptides

        from bio_rs_gpl3 import peptides as bpp
    except ImportError:
        return out
    rnd = random.Random(0)
    k = 30 if quick else 300
    seqs = ["".join(rnd.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(300)) for _ in range(k)]

    def desc():
        for q in seqs:
            peptides.Peptide(q).descriptors()

    def desc_fast():
        bpp.install()
        try:
            desc()
        finally:
            bpp.uninstall()
    out.append((f"peptides descriptors(), {k} peptides x 300 aa (bio-rs-gpl3)", desc, desc_fast))
    return out


def bench_dnachisel(quick):
    try:
        import dnachisel as dc
    except ImportError:
        return []
    from bio_rs import dnachisel as bd

    size = 600 if quick else 3000

    def problem(scenario):
        np.random.seed(2026)
        random.seed(2026)
        seq = dc.reverse_translate(dc.random_protein_sequence(size, seed=123))
        if scenario == "match_codon_usage":
            constraints = [dc.AvoidPattern("BsaI_site"), dc.AvoidPattern("BsmBI_site"), dc.AvoidPattern("9xA"),
                           dc.EnforceGCContent(mini=0.35, maxi=0.65, window=50), dc.EnforceTranslation(),
                           dc.AvoidHairpins(stem_size=20, hairpin_window=200)]
            objectives = [dc.CodonOptimize(species="e_coli", method="match_codon_usage")]
        elif scenario == "hairpins":
            constraints = [dc.AvoidPattern("BsaI_site"), dc.EnforceGCContent(mini=0.3, maxi=0.7, window=50),
                           dc.EnforceTranslation(), dc.AvoidHairpins(stem_size=20, hairpin_window=200)]
            objectives = [dc.CodonOptimize(species="e_coli"),
                          dc.AvoidHairpins(stem_size=12, hairpin_window=100, boost=0.3)]
        elif scenario == "kmers":
            constraints = [dc.EnforceTranslation(), dc.UniquifyAllKmers(10)]
            objectives = [dc.CodonOptimize(species="e_coli")]
        return dc.DnaOptimizationProblem(sequence=seq, constraints=constraints, objectives=objectives, logger=None)

    def run(scenario, install):
        def fn():
            bd.install() if install else bd.uninstall()
            p = problem(scenario)
            p.resolve_constraints()
            p.optimize()
            bd.uninstall()
        return fn

    return [
        (f"DNA Chisel optimize, {size} codons, CodonOptimize(match_codon_usage) + AvoidHairpins",
         run("match_codon_usage", False), run("match_codon_usage", True)),
        (f"DNA Chisel optimize, {size} codons, AvoidHairpins constraint + objective",
         run("hairpins", False), run("hairpins", True)),
        (f"DNA Chisel optimize, {size} codons, UniquifyAllKmers(10) constraint",
         run("kmers", False), run("kmers", True)),
    ]


def bench_laptrack(quick):
    try:
        from laptrack import LapTrack
        from laptrack import data_conversion as dc
    except ImportError:
        return []
    import pandas as pd

    from bio_rs import laptrack as bl

    n_frames, n_cells = (80, 60) if quick else (200, 150)
    rng = np.random.default_rng(0)
    pos = rng.uniform(0, 400, (n_cells, 2))
    frames, rows = [], []
    for f in range(n_frames):
        pos = pos + rng.normal(0, 2.0, pos.shape)
        keep = rng.random(n_cells) > 0.05  # missed detections, so there are gaps to close
        frames.append(pos[keep].copy())
        rows.extend((f, x, y) for x, y in pos[keep])
    df = pd.DataFrame(rows, columns=["frame", "x", "y"])
    lt = LapTrack(metric="sqeuclidean", cutoff=25, gap_closing_max_frame_count=2, gap_closing_cutoff=25,
                  splitting_cutoff=False, merging_cutoff=False)
    bl.uninstall()
    tree = lt.predict(frames)
    bl.enabled()  # the self-test runs once, on first use; keep it out of the timings
    label = f"{n_frames} frames x {n_cells} cells ({len(df):,} detections)"

    def with_install(install, fn):
        def run():
            bl.install() if install else bl.uninstall()
            try:
                fn()
            finally:
                bl.uninstall()
        return run

    def predict():
        lt.predict(frames)

    def predict_dataframe():
        lt.predict_dataframe(df.copy(), ["x", "y"])

    def convert():
        dc.tree_to_dataframe(tree, frames)

    rows = [(f"LapTrack predict_dataframe, {label}", predict_dataframe),
            (f"LapTrack predict (coordinates), {label}", predict)]
    if bl._UP["tree_to_dataframe"] is not None:
        rows.append((f"LapTrack tree_to_dataframe, {label}", convert))
    return [(name, with_install(False, fn), with_install(True, fn)) for name, fn in rows]


def bench_atomium(quick):
    try:
        import atomium
    except ImportError:
        return []
    from bio_rs import atomium as ba

    rng = random.Random(0)
    out = []
    for n_atoms in ((1000, 2000) if quick else (4152, 8303)):
        side = (n_atoms / 0.1) ** (1 / 3)  # about the density of a protein: 0.1 atoms per cubic angstrom
        lines = []
        for k in range(n_atoms):
            lines.append("ATOM  %5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00          %2s" % (
                k + 1, "CA", "ALA", "A", k + 1, rng.uniform(0, side), rng.uniform(0, side), rng.uniform(0, side), "C"))
        lines.append("TER")
        model = atomium.utilities.parse_string("\n".join(lines) + "\nEND\n", "bench.pdb").model
        atoms = sorted(model.atoms(), key=lambda a: a.id)
        probes = atoms[:: len(atoms) // 5][:5]
        ba.uninstall()
        ba.enabled()  # the self-test runs once, on first use; keep it out of the timings

        def query(install, probes=probes):
            def run():
                ba.install() if install else ba.uninstall()
                try:
                    for atom in probes:
                        atom.nearby_atoms(8)
                finally:
                    ba.uninstall()
            return run

        out.append((f"atomium Atom.nearby_atoms(8), {n_atoms:,} atoms (5 calls; upstream builds an N x N matrix per call)",
                    query(False), query(True)))
    return out


def bench_ihm(quick):
    try:
        import ihm
        import ihm.dumper
        import ihm.model
        import ihm.representation
    except ImportError:
        return []
    from bio_rs import ihm as bi

    n_atoms = 4000 if quick else 40000
    per_chain = 500 * 8  # 500 residues of 8 atoms each; every asym unit must get atoms or the dumper refuses the assembly
    entity = ihm.Entity("ACDEFGHIKLMNPQRSTVWY" * 25, description="protein")
    asyms = [ihm.AsymUnit(entity, details=f"chain {i}") for i in range(-(-n_atoms // per_chain))]
    system = ihm.System(title="synthetic")
    system.entities.append(entity)
    system.asym_units.extend(asyms)
    assembly = ihm.Assembly(asyms, name="assembly")
    rep = ihm.representation.Representation([ihm.representation.AtomicSegment(a, rigid=True) for a in asyms])

    class Model(ihm.model.Model):
        def get_atoms(self):
            rng = random.Random(5)
            n = 0
            for a in asyms:
                for r in range(1, 501):
                    for name in ("N", "CA", "C", "O", "CB", "CG", "CD", "NE"):
                        if n == n_atoms:
                            return
                        n += 1
                        yield ihm.model.Atom(asym_unit=a, seq_id=r, atom_id=name, type_symbol=name[0], x=rng.uniform(-50, 50),
                                             y=rng.uniform(-50, 50), z=rng.uniform(-50, 50), het=False, biso=1.5, occupancy=1.0)

    model = Model(assembly=assembly, protocol=None, representation=rep, name="m1")
    system.state_groups.append(ihm.model.StateGroup([ihm.model.State([ihm.model.ModelGroup([model])])]))
    bi.uninstall()
    bi.enabled()  # the self-test runs once, on first use; keep it out of the timings

    def dump(install):
        def run():
            bi.install() if install else bi.uninstall()
            try:
                ihm.dumper.write(io.StringIO(), [system])
            finally:
                bi.uninstall()
        return run

    return [(f"python-ihm dumper.write to mmCIF, {n_atoms:,} atoms (the model's own atom generator is in the time)", dump(False), dump(True))]


SELECTABLE_SUITES = {
    "pyliftover": (bench_pyliftover, ("pyliftover", "pytest")),
    "dendropy": (bench_dendropy, ("DendroPy", "pytest")),
    "obonet": (bench_obonet, ("obonet", "networkx", "pytest")),
    "newick": (bench_newick, ("newick", "DendroPy", "pytest")),
    "vcfpy": (bench_vcfpy, ("vcfpy",)),
    "pyvcf": (bench_pyvcf, ("PyVCF3",)),
    "laptrack": (bench_laptrack, ("laptrack", "pandas", "networkx", "scipy")),
    "atomium": (bench_atomium, ("atomium", "scipy")),
    "ihm": (bench_ihm, ("ihm",)),
}

LEGACY_RUN = (
    bench_pyliftover, bench_dendropy, bench_obonet, bench_newick, bench_vcfpy,
    bench_pyvcf, bench_pyvolve, bench_modlamp, bench_phenograph, bench_goatools,
    bench_sigprofiler, bench_dnachisel, bench_laptrack, bench_atomium, bench_ihm,
    bench_eon, bench_propy, bench_gpl3,
)

FEATURE_CHECKS = {"laptrack": ("tracking", "conversion"), "atomium": (), "ihm": ()}


def positive_int(raw):
    count = int(raw)
    if count < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return count


def selected_factories(suites):
    for suite in suites:
        factory, dependencies = SELECTABLE_SUITES[suite]
        resolved = ", ".join(f"{dep}=={version(dep)}" for dep in dependencies)
        print(f"{suite}: {resolved}", flush=True)
        if suite in FEATURE_CHECKS:
            adapter = import_module(f"bio_rs.{suite}")
            for feature in FEATURE_CHECKS[suite] or (None,):
                enabled = adapter.enabled(feature) if feature else adapter.enabled()
                state = "enabled" if enabled else "disabled (upstream fallback)"
                print(f"{suite} {feature or 'fast path'}: {state}", flush=True)
        yield factory


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--quick", action="store_true", help="use smaller inputs and one measured round by default")
    ap.add_argument("--list-suites", action="store_true", help="list suites available for --suite")
    ap.add_argument("--suite", action="append", choices=SELECTABLE_SUITES, help="run only this suite; repeat to combine suites")
    ap.add_argument("--rounds", type=positive_int, help="override the number of measured rounds for selected suites")
    ap.add_argument("--warmups", type=positive_int, help="run both paths this many times before timing selected suites")
    args = ap.parse_args()
    if args.list_suites:
        for suite, (_, dependencies) in SELECTABLE_SUITES.items():
            print(f"{suite}\t{', '.join(dependencies)}")
        return
    if not args.suite and (args.rounds or args.warmups):
        ap.error("--rounds and --warmups require --suite")

    rounds = args.rounds or (1 if args.quick else 3)
    warmups = args.warmups or 0
    factories = selected_factories(dict.fromkeys(args.suite)) if args.suite else LEGACY_RUN
    rows = []
    try:
        if args.suite:
            print(f"{platform.python_implementation()} {platform.python_version()} · NumPy {np.__version__} · "
                  f"{platform.system()} {platform.machine()} · bio-rs {version('bio-rs')}", flush=True)
            print(f"{'Quick' if args.quick else 'Full-size'} inputs, minimum of {rounds} rounds per path, "
                  f"{warmups} untimed rounds per path", flush=True)
        for factory in factories:
            cases = factory(args.quick)
            if not cases:
                print(f"SKIP {factory.__name__}: optional dependencies unavailable", file=sys.stderr)
                if args.suite:
                    ap.exit(1)
            for name, upstream, fast in cases:
                for _ in range(warmups):
                    upstream()
                    fast()
                tu, tf = [], []
                for round_index in range(rounds):
                    if round_index % 2 == 0:
                        tu.append(elapsed(upstream))
                        tf.append(elapsed(fast))
                    else:
                        tf.append(elapsed(fast))
                        tu.append(elapsed(upstream))
                a, b = min(tu), min(tf)
                rows.append((name, a, b))
                print(f"{name}: upstream {a:.6g} s, bio-rs {b:.6g} s, {a / b:.1f}x", flush=True)
    except ImportError as exc:
        ap.exit(1, f"Benchmark dependency unavailable: {exc}\nUse --list-suites for per-suite dependencies.\n")
    print("\n| Benchmark | upstream | bio-rs | speed-up |\n|---|---|---|---|")
    for name, a, b in rows:
        print(f"| {name} | {a:.4g} s | {b:.4g} s | {a / b:.1f}× |")


if __name__ == "__main__":
    main()

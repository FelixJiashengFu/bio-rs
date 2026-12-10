import contextlib
import filecmp
import hashlib
import io
import os
import random
import shutil

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("SigProfilerMatrixGenerator")
from SigProfilerMatrixGenerator.scripts import SigProfilerMatrixGeneratorFunc as matgen  # noqa: E402
from SigProfilerMatrixGenerator.scripts import reference_genome_manager as rgm  # noqa: E402
from SigProfilerMatrixGenerator.scripts import save_tsb_192  # noqa: E402

from bio_rs import sigprofiler as bs  # noqa: E402

GENOME = "biorstest"


@pytest.fixture(autouse=True)
def _restore():
    yield
    bs.uninstall()


@pytest.fixture(scope="module")
def reference(tmp_path_factory):
    """A three-chromosome synthetic genome in a SigProfiler ``volume``, plus VCFs."""
    root = tmp_path_factory.mktemp("spm")
    rnd = random.Random(0)
    L = 300_000
    strings = root / "chrom_string" / GENOME
    strings.mkdir(parents=True)
    seqs = {}
    for c in ("1", "2", "X"):
        s = "".join(rnd.choices("ACGT", weights=[3, 2, 2, 3], k=L))
        s = "N" * 2000 + s[2000:150_000] + "N" * 300 + s[150_300:L - 2000] + "N" * 2000
        seqs[c] = s
        (strings / f"{c}.txt").write_text(s)
    tx = root / "tx"
    tx.mkdir()
    rows = ["Gene stable ID\tTranscript stable ID\tChromosome/scaffold name\tStrand\tTranscript start (bp)\tTranscript end (bp)"]
    for c in seqs:
        for g in range(40):
            st = rnd.randint(3000, L - 30_000)
            rows.append(f"G{c}{g}\tT{c}{g}\t{c}\t{rnd.choice(['1', '-1'])}\t{st}\t{st + rnd.randint(500, 25_000)}")
    (tx / "transcripts.txt").write_text("\n".join(rows) + "\n")
    tsb = root / "tsb" / GENOME
    with contextlib.redirect_stdout(io.StringIO()):
        save_tsb_192.save_tsb(str(strings) + "/", str(tx) + "/", str(tsb) + "/")
    checks = {p.stem: hashlib.md5(p.read_bytes()).hexdigest() for p in tsb.glob("*.txt")}
    vcf = root / "vcf"
    vcf.mkdir()
    for k in range(4):
        out = []
        for _ in range(3000):
            c = rnd.choice(list(seqs))
            p = rnd.randint(1, L - 10)
            ref = seqs[c][p - 1]
            r = rnd.random()
            if r < 0.85:
                alt = rnd.choice([b for b in "ACGT" if b != ref])
                if rnd.random() < 0.01:
                    ref = rnd.choice("ACGT")  # occasionally not the reference base
                out.append((c, p, ref, alt))
            elif r < 0.9:
                ref2 = seqs[c][p - 1:p + 1]
                out.append((c, p, ref2, "".join(rnd.choice([b for b in "ACGT" if b != x]) for x in ref2)))
                if rnd.random() < 0.3:  # an MNV
                    out.append((c, p + 2, seqs[c][p + 1], rnd.choice([b for b in "ACGT" if b != seqs[c][p + 1]])))
            elif r < 0.95:
                n = rnd.randint(1, 8)
                out.append((c, p, seqs[c][p - 1:p + n], seqs[c][p - 1]))
            else:
                out.append((c, p, ref, ref + "".join(rnd.choices("ACGT", k=rnd.randint(1, 6)))))
        out.sort(key=lambda t: (t[0], t[1]))
        with open(vcf / f"S{k}.vcf", "w") as f:
            f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for c, p, ref, alt in out:
                f.write(f"{c}\t{p}\t.\t{ref}\t{alt}\t.\tPASS\t.\n")
    return root, checks


def run(reference, tmp_path, patched, **kw):
    root, _ = reference
    d = tmp_path / ("patched" if patched else "upstream")
    shutil.copytree(root / "vcf", d)
    (bs.install if patched else bs.uninstall)()
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        res = matgen.SigProfilerMatrixGeneratorFunc("proj", GENOME, str(d) + "/", plot=False, volume=str(root), **kw)
    bs.uninstall()
    return res, d / "output"


@pytest.mark.parametrize("kw", [dict(seqInfo=False), dict(seqInfo=True), dict(chrom_based=True, seqInfo=False),
                                dict(tsb_stat=True, seqInfo=False)])
def test_matrices_and_files_identical(reference, tmp_path, monkeypatch, kw):
    monkeypatch.setitem(rgm.CHECKSUMS, GENOME, reference[1])
    made = []
    real = bs._Counts
    monkeypatch.setattr(bs, "_Counts", lambda df: made.append(1) or real(df))
    a, out_a = run(reference, tmp_path, False, **kw)
    assert made == []
    b, out_b = run(reference, tmp_path, True, **kw)
    assert made  # the fast path ran
    assert a.keys() == b.keys() and len(a) > 5
    for k in a:
        assert type(a[k]) is type(b[k])
        assert a[k].equals(b[k]) and list(a[k].dtypes) == list(b[k].dtypes)
        assert a[k].index.equals(b[k].index) and a[k].columns.equals(b[k].columns)
    files = 0
    for dp, _, fs in os.walk(out_a):
        for f in fs:
            p = os.path.join(dp, f)
            q = os.path.join(out_b, os.path.relpath(p, out_a))
            if os.sep + "logs" + os.sep in p:
                continue
            files += 1
            assert filecmp.cmp(p, q, shallow=False), p
    assert files > 5


def test_counts_table_behaves_like_at():
    rng = np.random.default_rng(0)
    rows, cols = [f"r{i}" for i in range(50)], [f"s{j}" for j in range(7)]
    df = pd.DataFrame(rng.integers(0, 5, (50, 7)), index=rows, columns=cols)
    ref = df.copy()
    t = bs._Counts(df)
    for _ in range(3000):
        r, c = rows[rng.integers(50)], cols[rng.integers(7)]
        t.at[r, c] += 1
        ref.at[r, c] += 1
    for bad in (("nope", "s0"), ("r0", "nope")):
        with pytest.raises(KeyError) as e1:
            ref.at[bad]
        with pytest.raises(KeyError) as e2:
            t.at[bad]
        assert e1.value.args == e2.value.args
    t.flush()
    assert df.equals(ref) and list(df.dtypes) == list(ref.dtypes)


def test_count_increment_preserves_int64_overflow():
    df = pd.DataFrame([[np.iinfo(np.int64).max]], index=["r"], columns=["s"])
    ref = df.copy()
    table = bs._Counts(df)
    with pytest.warns(RuntimeWarning, match="overflow"):
        ref.at["r", "s"] += 1
    with pytest.warns(RuntimeWarning, match="overflow"):
        table.at["r", "s"] += 1
    table.flush()
    pd.testing.assert_frame_equal(df, ref)


def _args(name, **over):
    args = {p: None for p in bs._SIG[name].parameters}
    args["functionFlag"] = True
    args.update(over)
    return args


def test_exception_inside_upstream_keeps_counts(monkeypatch):
    df = pd.DataFrame(0, index=["a", "b"], columns=["s"])
    din = pd.DataFrame(0, index=["d"], columns=["s"])
    md = {"6144": df}

    def boom(*a, **kw):
        kw = bs._SIG["catalogue_generator_single"].bind(*a, **kw).arguments
        kw["mutation_dict"]["6144"].at["a", "s"] += 1
        kw["mutation_dinuc_pd_all"].at["d", "s"] += 1
        kw["mutation_dict"]["6144"].at["zzz", "s"] += 1  # KeyError, like a stray label

    monkeypatch.setitem(bs._UP, "catalogue_generator_single", boom)
    with pytest.raises(KeyError):
        bs.catalogue_generator_single(**_args("catalogue_generator_single", mutation_dict=md, mutation_dinuc_pd_all=din))
    assert md["6144"] is df and df.at["a", "s"] == 1 and din.at["d", "s"] == 1


def test_unusual_tables_fall_back(monkeypatch):
    monkeypatch.setattr(bs, "_Counts", lambda df: pytest.fail("fast path used"))
    seen = []
    monkeypatch.setitem(bs._UP, "catalogue_generator_single", lambda *a, **kw: seen.append(kw) or "up")
    monkeypatch.setitem(bs._UP, "catalogue_generator_INDEL_single", lambda *a, **kw: seen.append(kw) or "up")
    f64 = pd.DataFrame(0.0, index=["a"], columns=["s"])
    dup = pd.DataFrame(0, index=["a", "a"], columns=["s"])
    ok = pd.DataFrame(0, index=["a"], columns=["s"])
    name = "catalogue_generator_single"
    assert bs.catalogue_generator_single(**_args(name, mutation_dict={"6144": f64}, mutation_dinuc_pd_all=ok)) == "up"
    assert bs.catalogue_generator_single(**_args(name, mutation_dict={"6144": ok}, mutation_dinuc_pd_all=dup)) == "up"
    assert bs.catalogue_generator_single(**_args(name, functionFlag=False, mutation_dict={"6144": ok},
                                                 mutation_dinuc_pd_all=ok)) == "up"
    assert bs.catalogue_generator_INDEL_single(**_args("catalogue_generator_INDEL_single",
                                                       mutation_ID={"ID": ok, "tsb": f64})) == "up"
    assert bs.catalogue_generator_single(**_args(name, mutation_dict={"6144": ok}, mutation_dinuc_pd_all=ok)) == "up"
    assert bs.catalogue_generator_INDEL_single(**_args("catalogue_generator_INDEL_single",
                                                       mutation_ID={"ID": ok, "tsb": ok})) == "up"
    assert len(seen) == 6


def test_install_uninstall():
    mm = bs._mm
    bs.install()
    assert mm.catalogue_generator_single is bs.catalogue_generator_single
    assert mm.catalogue_generator_INDEL_single is bs.catalogue_generator_INDEL_single
    bs.uninstall()
    assert mm.catalogue_generator_single is bs._UP["catalogue_generator_single"]

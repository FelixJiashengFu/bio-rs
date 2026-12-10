import io
import random
import warnings

import pytest

vcfpy = pytest.importorskip("vcfpy")
from vcfpy import parser as P  # noqa: E402

from bio_rs import vcfpy as bv  # noqa: E402

HEADER = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000000>
##FILTER=<ID=q10,Description="low">
##INFO=<ID=DP,Number=1,Type=Integer,Description="d">
##FORMAT=<ID=GT,Number=1,Type=String,Description="g">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">
##FORMAT=<ID=GQ,Number=1,Type=Float,Description="q">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="a">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="p">
##FORMAT=<ID=AF,Number=A,Type=Float,Description="f">
##FORMAT=<ID=XS,Number=1,Type=String,Description="s">
##FORMAT=<ID=XC,Number=1,Type=Character,Description="c">
##FORMAT=<ID=XL,Number=.,Type=String,Description="l">
##FORMAT=<ID=XF,Number=0,Type=Flag,Description="flag">
##FORMAT=<ID=X2,Number=2,Type=Float,Description="two">
##FORMAT=<ID=FT,Number=.,Type=String,Description="ft">
"""
INTS = ["0", "7", "-3", "+5", "007", ".", " 5", "1_0", "x", "0x10", "99999999999999999999", "٣", "-0"]
FLOATS = ["0.5", "1e5", "-2.5E-3", "1.", ".5", ".", "nan", "inf", "-Infinity", "1_0.5", " 1.5", "x",
          "1e400", "4.9e-324", "0.1000000000000000055511151231257827", "12345678901234567890.123"]
STRS = ["abc", ".", "a%3Ab", "%25", "x y", "é", "a%2Cb%3Bc", ""]
GTS = ["0/1", "1|0", ".", "./.", "0", "0/1/2", "0/.", ".|1", "10/12", "+1/1", " 0/1"]
BAD_GTS = ["a/b", "0//1", ""]


def value(key, rnd):
    if key == "GT":
        return rnd.choice(GTS)
    if key in ("DP",):
        return rnd.choice(INTS)
    if key in ("GQ",):
        return rnd.choice(FLOATS)
    if key in ("AD", "PL"):
        return rnd.choice([".", ",".join(rnd.choice(INTS) for _ in range(rnd.randint(1, 4)))])
    if key in ("AF", "X2"):
        return rnd.choice([".", ",".join(rnd.choice(FLOATS) for _ in range(rnd.randint(1, 3)))])
    if key in ("XS", "XC"):
        return rnd.choice(STRS)
    if key == "XL":
        return ",".join(rnd.choice(STRS) for _ in range(rnd.randint(1, 3)))
    if key == "XF":
        return rnd.choice(["1", "", "."])
    if key == "FT":
        return rnd.choice(["PASS", "q10", "nope", "."])
    return rnd.choice(STRS + INTS)


def make_vcf(seed, n_samples=6, n_records=60, keys=None, bad_gt=False, clean=False):
    rnd = random.Random(seed)
    all_keys = keys or ["GT", "DP", "GQ", "AD", "PL", "AF", "XS", "XC", "XL", "XF", "X2", "UNDEF"]
    out = [HEADER + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
           + "\t".join(f"S{i}" for i in range(n_samples)) + "\n"]
    for r in range(n_records):
        fmt = rnd.sample(all_keys, rnd.randint(1, min(6, len(all_keys))))
        if rnd.random() < 0.7 and "GT" in all_keys:
            fmt = ["GT"] + [k for k in fmt if k != "GT"]
        if rnd.random() < 0.05:
            fmt.append(fmt[-1])  # duplicate key
        cols = []
        for _ in range(n_samples):
            vals = [value(k, rnd) for k in fmt]
            if bad_gt and fmt[0] == "GT" and rnd.random() < 0.02:
                vals[0] = rnd.choice(BAD_GTS)
            k = len(vals)
            if rnd.random() < 0.15:
                k = rnd.randint(1, len(vals))  # trailing fields dropped
            col = ":".join(vals[:k])
            if clean and not col.strip():
                col = "."
            if rnd.random() < 0.05 and not clean:
                col += ":extra"
            cols.append(col)
        out.append(f"chr1\t{r + 1}\t.\tA\tC,G\t50\tPASS\tDP=3\t{':'.join(fmt)}\t" + "\t".join(cols) + "\n")
    return "".join(out)


def read_all(text, **kw):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            recs = []
            for rec in vcfpy.Reader.from_stream(io.StringIO(text), **kw):
                recs.append((rec.POS, rec.FORMAT, [
                    (c.sample, list(c.data.items()), [type(v) for v in c.data.values()], c.gt_alleles,
                     c.called, c.ploidy, c.site is rec, list(vars(c)), type(c).__name__) for c in rec.calls]))
            res = ("ok", recs)
        except Exception as e:  # noqa: BLE001
            res = ("err", type(e).__name__, str(e))
    return res, [(x.category.__name__, str(x.message)) for x in w]


def nan_safe(x):
    return repr(x)


def both(text, **kw):
    a = read_all(text, **kw)
    bv.install()
    try:
        b = read_all(text, **kw)
    finally:
        bv.uninstall()
    assert repr(a) == repr(b)
    return a


@pytest.mark.parametrize("seed", range(8))
@pytest.mark.parametrize("clean", [True, False])
def test_random_vcfs(seed, clean):
    res, warns = both(make_vcf(seed, clean=clean))
    assert warns
    if clean:
        assert res[0] == "ok"


@pytest.mark.parametrize("seed", range(4))
def test_bad_genotypes_raise_the_same(seed):
    res, _ = both(make_vcf(100 + seed, n_records=200, bad_gt=True))
    assert res[0] in ("ok", "err")


def test_fallback_paths():
    text = make_vcf(50, keys=["GT", "DP", "FT", "AD"])
    both(text)
    text = make_vcf(51)
    both(text, parsed_samples=["S1", "S3"])
    both(text, record_checks=["FORMAT", "INFO"])


def test_install_uninstall():
    orig = P.RecordParser._handle_calls
    bv.install()
    assert P.RecordParser._handle_calls is bv._handle_calls
    bv.uninstall()
    assert P.RecordParser._handle_calls is orig


def test_python_string_sample_with_surrogate():
    text = HEADER + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
    text += "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT:XS\t0/1:ordinary\t0/0:text\udcff\n"
    both(text)

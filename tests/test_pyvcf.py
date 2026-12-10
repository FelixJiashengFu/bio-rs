import io
import random

import pytest

vcf = pytest.importorskip("vcf")
from vcf import model as M  # noqa: E402
from vcf import parser as P  # noqa: E402

from bio_rs import pyvcf as bp  # noqa: E402

HEADER = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000000>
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
##FORMAT=<ID=XI,Number=.,Type=Integer,Description="int list">
##FORMAT=<ID=FT,Number=.,Type=String,Description="ft">
"""
INTS = ["0", "7", "-3", "+5", "007", ".", "1_0", "x", "0x10", "99999999999999999999", "٣", "-0", "NA",
        "1.5", "1e5", "-2E3", "123456789012345678901234567890"]
FLOATS = ["0.5", "1e5", "-2.5E-3", "1.", ".5", ".", "nan", "inf", "-Infinity", "1_0.5", "x", "NA",
          "1e400", "4.9e-324", "0.1000000000000000055511151231257827", "12345678901234567890.123", "-0.0"]
STRS = ["abc", ".", "x", "é", "NA", "", "a=b"]
GTS = ["0/1", "1|0", ".", "./.", "0", "0/1/2", "0/.", ".|1", "10/12", "a/b", "", "0//1", "/"]
# values PyVCF3 cannot convert (it raises ValueError)
INT_BAD = {"x", "0x10", "NA"}
FLOAT_BAD = {"x", "NA"}


def value(key, rnd, clean):
    ints = [v for v in INTS if not (clean and v in INT_BAD)]
    floats = [v for v in FLOATS if not (clean and v in FLOAT_BAD)]
    if key == "GT":
        return rnd.choice(GTS)
    if key == "DP":
        return rnd.choice(ints)
    if key == "GQ":
        return rnd.choice(floats)
    if key in ("AD", "PL", "XI"):
        pool = ints + ["", "NA"]
        return rnd.choice([".", ",".join(rnd.choice(pool) for _ in range(rnd.randint(1, 4)))])
    if key in ("AF", "X2"):
        pool = floats + ["", "NA"]
        return rnd.choice([".", ",".join(rnd.choice(pool) for _ in range(rnd.randint(1, 3)))])
    if key in ("XS", "XC"):
        return rnd.choice(STRS)
    if key in ("HQ", "PS"):  # reserved Integer keys, not in the header
        return ",".join(rnd.choice(ints) for _ in range(rnd.randint(1, 3)))
    if key in ("XL", "UNDEF"):
        return ",".join(rnd.choice(STRS + ints) for _ in range(rnd.randint(1, 3)))
    if key == "XF":
        return rnd.choice(["1", "", "."])
    if key == "FT":
        return rnd.choice(["PASS", "q10", "a;b", "."])
    return rnd.choice(STRS)


def make_vcf(seed, n_samples=6, n_records=60, keys=None, clean=False):
    rnd = random.Random(seed)
    all_keys = keys or ["GT", "DP", "GQ", "AD", "PL", "AF", "XS", "XC", "XL", "XF", "X2", "XI", "UNDEF", "HQ", "PS"]
    out = [HEADER + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
           + "\t".join(f"S{i}" for i in range(n_samples)) + "\n"]
    for r in range(n_records):
        fmt = rnd.sample(all_keys, rnd.randint(1, min(6, len(all_keys))))
        if rnd.random() < 0.7 and "GT" in all_keys:
            fmt = ["GT"] + [k for k in fmt if k != "GT"]
        cols = []
        for _ in range(n_samples):
            vals = [value(k, rnd, clean) for k in fmt]
            k = len(vals)
            if rnd.random() < 0.15:
                k = rnd.randint(1, len(vals))  # trailing fields dropped
            col = ":".join(vals[:k])
            if not col.strip():
                col = "."
            if rnd.random() < 0.03 and not clean:
                col += ":extra"  # more fields than FORMAT: PyVCF3 raises IndexError
            cols.append(col)
        out.append(f"chr1\t{r + 1}\t.\tA\tC,G\t50\tPASS\tDP=3\t{':'.join(fmt)}\t" + "\t".join(cols) + "\n")
    return "".join(out)


def call_state(c, rec):
    return (type(c).__name__, c.sample, repr(c.data), tuple(map(type, c.data)), type(c.data).__name__,
            c.data._fields, c.gt_alleles, c.ploidity, c.called, c.gt_nums, c.site is rec, repr(c))


def read_all(text):
    recs = []
    try:
        for rec in vcf.Reader(fsock=io.StringIO(text), strict_whitespace=True):
            recs.append((rec.POS, rec.FORMAT, [call_state(c, rec) for c in rec.samples]))
        return "ok", recs
    except Exception as e:  # noqa: BLE001
        return "err", type(e).__name__, str(e), recs


def both(text):
    a = read_all(text)
    bp.install()
    try:
        b = read_all(text)
    finally:
        bp.uninstall()
    assert repr(a) == repr(b)
    return a


@pytest.mark.parametrize("seed", range(10))
def test_random_clean_vcfs(seed):
    res = both(make_vcf(seed, clean=True))
    assert res[0] == "ok", res[:3]


@pytest.mark.parametrize("seed", range(10))
def test_random_vcfs_errors_match(seed):
    # one record per file so that every bad value gets compared, not only the first one
    rnd = random.Random(1000 + seed)
    for i in range(30):
        both(make_vcf(rnd.randrange(10**9), n_records=1))


def test_values_are_converted_like_python():
    text = HEADER + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n"
    text += ("chr1\t1\t.\tA\tC\t5\tPASS\t.\tGT:DP:GQ:XI:AF\t"
             "0/1:007:1e400:1,NA,,.,99999999999999999999:nan,.\t"
             "./.:1.5:-0.0:1,2.5:1_0.5\t"
             ".:1_0:4.9e-324:٣,1e5:.\n")
    both(text)
    bp.install()
    try:
        rec = next(vcf.Reader(fsock=io.StringIO(text)))
    finally:
        bp.uninstall()
    a, b, c = rec.samples
    assert a.data[:4] == ("0/1", 7, float("inf"), [1, None, None, None, 99999999999999999999])
    assert type(a.data.XI[-1]) is int and repr(a.data.AF) == "[nan, None]"
    assert b.data[1:] == (1.5, -0.0, [1.0, 2.5], [10.5]) and repr(b.data.GQ) == "-0.0"
    assert c.data[1:] == (10, 5e-324, [3.0, 100000.0], None)
    assert [(x.gt_alleles, x.ploidity, x.called, x.gt_nums) for x in rec.samples] == [
        (["0", "1"], 2, True, "0/1"), ([None, None], 2, False, None), ([None], 1, False, None)]


def test_fallbacks():
    both(make_vcf(5, keys=["GT", "DP", "FT", "AD"], clean=True))  # FT goes to PyVCF3
    orig_call = P._Call

    class MyCall(M._Call):
        __slots__ = ()

    P._Call = MyCall
    try:
        bp.install()
        recs = read_all(make_vcf(6, clean=True))
        assert all(c[0] == "MyCall" for r in recs[1] for c in r[2])
    finally:
        bp.uninstall()
        P._Call = orig_call

    class FakeC:
        @staticmethod
        def parse_samples(names, samples, fmt, types, nums, site):
            return ["from cparse"]

        @staticmethod
        def parse_info(info, infos, reserved):
            return {}

    P.cparse = FakeC
    try:
        bp.install()
        rec = next(vcf.Reader(fsock=io.StringIO(make_vcf(7, clean=True))))
        assert rec.samples == ["from cparse"]
    finally:
        bp.uninstall()
        P.cparse = None


def test_namedtuple_check():
    fmt = M.make_calldata_tuple(["GT", "DP"])
    assert bp._plain_namedtuple(fmt)

    class Sub(fmt):
        __slots__ = ()

        def __new__(cls, *a):
            return super().__new__(cls, *a)

    assert not bp._plain_namedtuple(Sub)
    assert not bp._plain_namedtuple(tuple)


def test_python_string_sample_with_surrogate():
    text = HEADER + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
    text += "chr1\t1\t.\tA\tC\t50\tPASS\t.\tGT:XS\t0/1:ordinary\t0/0:text\udcff\n"
    both(text)


def test_install_uninstall():
    orig = P.Reader._parse_samples
    bp.install()
    assert P.Reader._parse_samples is bp._parse_samples
    bp.uninstall()
    assert P.Reader._parse_samples is orig

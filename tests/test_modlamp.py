import random

import numpy as np
import pytest

pytest.importorskip("modlamp")
from modlamp import descriptors as D  # noqa: E402
from modlamp.core import load_scale  # noqa: E402

from bio_rs import modlamp as bm  # noqa: E402

AA = "ACDEFGHIKLMNPQRSTVWY"
SCALES = ["aasi", "abhprk", "argos", "bulkiness", "charge_phys", "charge_acid", "cougar", "eisenberg", "ez",
          "flexibility", "grantham", "gravy", "isaeci", "janin", "kytedoolittle", "levitt_alpha", "mss", "msw",
          "pepcats", "peparc", "polarity", "ppcali", "refractivity", "t_scale", "tm_tend", "z3", "z5"]
METHODS = ("calculate_autocorr", "calculate_crosscorr")


@pytest.fixture(autouse=True)
def _restore():
    yield
    bm.uninstall()


def peptides(n, seed, lo=7, hi=40, alphabet=AA):
    rnd = random.Random(seed)
    return ["".join(rnd.choice(alphabet) for _ in range(rnd.randint(lo, hi))) for _ in range(n)]


def outcome(d, method, *args, **kw):
    try:
        getattr(d, method)(*args, **kw)
    except Exception as e:  # noqa: BLE001
        return ("err", type(e).__name__, str(e))
    a = d.descriptor
    if a.dtype == object:
        return ("ok", a.dtype, a.shape, repr(a))
    return ("ok", a.dtype, a.shape, a.flags.c_contiguous, a.tobytes())


def both(seqs, scale, method, *args, **kw):
    """Same outcome through upstream (joblib) and through bio-rs."""
    d = D.PeptideDescriptor(seqs, "eisenberg")
    d.scale = scale
    bm.uninstall()
    want = outcome(d, method, *args, **kw)
    bm.install()
    got = outcome(d, method, *args, **kw)
    assert got == want
    return got


def serial(seqs, scale, window, cross):
    one = D._one_crosscorr if cross else D._one_autocorr
    return np.array([one(s, window, scale) for s in seqs])


def test_selftest_passes():
    assert bm.enabled()
    assert bm._selftest()


@pytest.mark.parametrize("name", SCALES)
def test_every_scale_matches_upstream_loops(name):
    _, scale = load_scale(name)
    seqs = peptides(30, SCALES.index(name))
    d = D.PeptideDescriptor(seqs, name)
    bm.install()
    for window in (1, 4, 7):
        for method in METHODS:
            getattr(d, method)(window)
            want = serial(seqs, scale, window, method == "calculate_crosscorr")
            assert d.descriptor.dtype == want.dtype and d.descriptor.shape == want.shape
            assert d.descriptor.tobytes() == want.tobytes()


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("name", ["pepcats", "z5", "eisenberg", "t_scale"])
def test_through_joblib(name, method):
    _, scale = load_scale(name)
    res = both(peptides(25, 7), scale, method, 5)
    assert res[0] == "ok"


@pytest.mark.parametrize("method", METHODS)
def test_append(method):
    seqs = peptides(12, 3)
    d = D.PeptideDescriptor(seqs, "z5")
    bm.uninstall()
    d.calculate_global()
    getattr(d, method)(3, append=True)
    want = d.descriptor
    bm.install()
    d.calculate_global()
    getattr(d, method)(3, append=True)
    assert d.descriptor.shape == want.shape and d.descriptor.tobytes() == want.tobytes()


@pytest.mark.parametrize("method", METHODS)
def test_mixed_int_float_sum_semantics(method):
    # Int products add exactly until the first float product; later ints add without
    # compensation; floats add with compensation (CPython >= 3.12).
    scale = {"A": [1e16, 3], "K": [1, 0.1], "L": [-1, 2], "G": [1.0, -7], "W": [524287, 1e-300]}
    seqs = ["KKKKAKKKK", "AKAKAKLLL", "KLKLKLKLA", "GGGAAAKKK", "WWWWAKLGW", "AAAAAAAA"]
    d = D.PeptideDescriptor(seqs, "eisenberg")
    d.scale = scale
    bm.install()
    getattr(d, method)(4)
    want = serial(seqs, scale, 4, method == "calculate_crosscorr")
    assert d.descriptor.tobytes() == want.tobytes()
    both(seqs, scale, method, 4)


@pytest.mark.parametrize("method", METHODS)
def test_random_mixed_scales(method):
    rnd = random.Random(11)
    for trial in range(40):
        dim = rnd.randint(1, 6)
        pool = [lambda: rnd.randint(-3, 3), lambda: rnd.randint(-1000, 1000), lambda: rnd.uniform(-5, 5),
                lambda: rnd.choice([1e16, -1e16, 0.1, 1e-17, -0.0, 3.0])]
        scale = {c: [rnd.choice(pool)() for _ in range(dim)] for c in "ACDEKLW"}
        seqs = peptides(8, trial, 3, 25, "ACDEKLW")
        window = rnd.randint(0, 3)
        d = D.PeptideDescriptor(seqs, "eisenberg")
        d.scale = scale
        bm.install()
        getattr(d, method)(window)
        want = serial(seqs, scale, window, method == "calculate_crosscorr")
        assert d.descriptor.shape == want.shape and d.descriptor.tobytes() == want.tobytes()


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("window", [0, -2])
def test_empty_window(method, window):
    _, scale = load_scale("z3")
    res = both(peptides(5, 1), scale, method, window)
    assert res[2] == (5, 0)


@pytest.mark.parametrize("method", METHODS)
def test_window_longer_than_a_sequence_falls_back(method, monkeypatch):
    _, scale = load_scale("eisenberg")
    for seqs in (["KLLKLLKKLLK", "KLL"], ["KLL", "KLLK"]):
        d = D.PeptideDescriptor(seqs, "eisenberg")
        want = outcome(d, method, 5)
        calls = []
        up = bm._UP[method]
        monkeypatch.setitem(bm._UP, method, lambda *a, **k: (calls.append(1), up(*a, **k))[1])
        bm.install()
        assert outcome(d, method, 5) == want
        assert calls == [1]
        monkeypatch.setitem(bm._UP, method, up)
        bm.uninstall()


@pytest.mark.parametrize("method", METHODS)
def test_unknown_residue(method):
    _, scale = load_scale("z5")
    assert both(["KLLKXLLK"], scale, method, 2)[0] == "err"


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("change", ["big_int", "numpy_float", "bool", "short_row", "tuple_rows", "long_rows",
                                    "no_A", "str_subclass", "numpy_window", "tuple_sequences"])
def test_unusual_inputs(method, change):
    _, scale = load_scale("z3")
    scale = {k: list(v) for k, v in scale.items()}
    seqs = peptides(6, 5)
    window = 3
    if change == "big_int":
        scale["K"][0] = 2**40
    elif change == "numpy_float":
        scale["K"][1] = np.float64(0.25)
    elif change == "bool":
        scale["L"][0] = True
    elif change == "short_row":
        scale["L"] = scale["L"][:2]
    elif change == "tuple_rows":
        scale = {k: tuple(v) for k, v in scale.items()}
    elif change == "long_rows":
        scale = {k: v + [9.5] if k != "A" else v for k, v in scale.items()}
    elif change == "no_A":
        del scale["A"]
        seqs = peptides(6, 5, alphabet=AA[1:])
    elif change == "numpy_window":
        window = np.int64(3)
    d = D.PeptideDescriptor(seqs, "eisenberg")
    d.scale = scale
    if change == "tuple_sequences":
        d.sequences = tuple(d.sequences)
    elif change == "str_subclass":
        d.sequences = [type("S", (str,), {})(s) for s in d.sequences]
    bm.uninstall()
    want = outcome(d, method, window)
    bm.install()
    assert outcome(d, method, window) == want


def test_changed_upstream_function_falls_back(monkeypatch):
    _, scale = load_scale("eisenberg")
    seen = []
    orig = D._one_autocorr

    def spy(seq, window, scale):
        seen.append(seq)
        return orig(seq, window, scale)

    monkeypatch.setattr(D, "_one_autocorr", spy)
    # run serially so that the spy sees the calls
    monkeypatch.setattr(D, "Parallel", lambda n_jobs: lambda jobs: [f(*a, **k) for f, a, k in jobs])
    bm.install()
    d = D.PeptideDescriptor(["KLLKLLKK", "GLFDIVKK"], "eisenberg")
    d.calculate_autocorr(2)
    assert seen == ["KLLKLLKK", "GLFDIVKK"]
    assert d.descriptor.tobytes() == serial(d.sequences, scale, 2, False).tobytes()


def test_shadowed_builtin_falls_back(monkeypatch):
    monkeypatch.setattr(D, "sum", lambda xs: 0.0, raising=False)
    assert not bm._pristine()
    monkeypatch.delattr(D, "sum")
    assert bm._pristine()


def test_install_uninstall():
    bm.install()
    assert D.PeptideDescriptor.calculate_crosscorr is bm.calculate_crosscorr
    bm.uninstall()
    assert D.PeptideDescriptor.calculate_crosscorr is bm._UP["calculate_crosscorr"]
    assert D.PeptideDescriptor.calculate_autocorr is bm._UP["calculate_autocorr"]


# --- calculate_arc --------------------------------------------------------------------------

def arc_outcome(seqs, scale, modality, installed):
    d = D.PeptideDescriptor(seqs, "peparc")
    d.scale = scale
    (bm.install if installed else bm.uninstall)()
    return outcome(d, "calculate_arc", modality)


@pytest.mark.parametrize("modality", ["max", "mean"])
@pytest.mark.parametrize("name", ["peparc", "pepcats", "abhprk"])
def test_arc_binary_scales(name, modality):
    _, scale = load_scale(name)
    seqs = peptides(40, 21, 1, 45)
    want = arc_outcome(seqs, scale, modality, False)
    assert arc_outcome(seqs, scale, modality, True) == want


@pytest.mark.parametrize("modality", ["max", "mean"])
def test_arc_docstring_example(modality):
    _, scale = load_scale("peparc")
    res = arc_outcome(["KLLKLLKKLLKLLK"], scale, modality, True)
    assert res[0] == "ok"
    d = D.PeptideDescriptor("KLLKLLKKLLKLLK", "peparc")
    bm.install()
    d.calculate_arc()
    assert d.descriptor.tolist() == [[200, 160, 160, 0, 0]]


def test_arc_against_one_arc_fuzz():
    from bio_rs._core import modlamp as rs
    rnd = random.Random(8)
    for trial in range(600):
        dim = rnd.randint(1, 5)
        vals = [0, 1, 2, 0.0, 1.0, 2.0, 3, 0.5, float("nan")] if trial % 2 else [0, 1]
        scale = {c: [rnd.choice(vals) for _ in range(dim)] for c in AA}
        seqs = peptides(rnd.randint(1, 4), trial, 1, 30)
        for modality in ("max", "mean"):
            try:
                want = np.array([D._one_arc(s, modality, scale) for s in seqs])
            except IndexError:
                want = None
            got = rs.arc(scale, seqs, modality == "mean")
            if want is None:
                assert got is None
            else:
                assert got.dtype == want.dtype and got.shape == want.shape and got.tobytes() == want.tobytes()


@pytest.mark.parametrize("change", ["no_zero_column", "ragged_rows", "unknown_residue", "modality", "tuple_rows",
                                    "float_rows", "bool_rows", "empty_sequence"])
def test_arc_unusual_inputs(change):
    _, scale = load_scale("peparc")
    scale = {k: list(v) for k, v in scale.items()}
    seqs = peptides(5, 2, 3, 30)
    modality = "max"
    if change == "no_zero_column":
        scale = {k: [1] + v[1:] if k in "KL" else v for k, v in scale.items()}
        seqs = ["KLKLKL", "KKKK"]
    elif change == "ragged_rows":
        scale["K"] = scale["K"] + [0]
    elif change == "unknown_residue":
        seqs = ["KLLXKL"]
    elif change == "modality":
        modality = "median"
    elif change == "tuple_rows":
        scale = {k: tuple(v) for k, v in scale.items()}
    elif change == "float_rows":
        scale = {k: [float(x) for x in v] for k, v in scale.items()}
    elif change == "bool_rows":
        scale = {k: [bool(x) for x in v] for k, v in scale.items()}
    d = D.PeptideDescriptor(seqs, "peparc")
    d.scale = scale
    if change == "empty_sequence":
        d.sequences = ["KLKL", ""]
    if change == "modality":  # upstream prints and calls sys.exit() in a worker
        bm.install()
        calls = []
        up = bm._UP["calculate_arc"]
        bm._UP["calculate_arc"] = lambda *a, **k: calls.append(a[1:])
        try:
            d.calculate_arc(modality)
        finally:
            bm._UP["calculate_arc"] = up
        assert calls == [("median", False)]
        return
    bm.uninstall()
    want = outcome(d, "calculate_arc", modality)
    bm.install()
    got = outcome(d, "calculate_arc", modality)
    if want[0] == "err":  # joblib reports whichever failing sequence finishes first
        got, want = got[:2], want[:2]
    assert got == want


def test_arc_append():
    seqs = peptides(10, 4)
    d = D.PeptideDescriptor(seqs, "peparc")
    bm.uninstall()
    d.calculate_arc("max")
    d.calculate_arc("mean", append=True)
    want = d.descriptor
    bm.install()
    d.calculate_arc("max")
    d.calculate_arc("mean", append=True)
    assert d.descriptor.dtype == want.dtype and d.descriptor.tobytes() == want.tobytes()


# --- isoelectric_point -----------------------------------------------------------------------

def pi_outcome(seqs, installed, **kw):
    g = D.GlobalDescriptor(seqs)
    (bm.install if installed else bm.uninstall)()
    res = outcome(g, "isoelectric_point", **kw)
    return res, g.featurenames


def test_pi_selftest():
    assert bm._HALF == 0.0005
    assert bm.pi_enabled()


@pytest.mark.parametrize("amide", [True, False])
def test_pi_random_peptides(amide):
    seqs = peptides(500, 31, 1, 80)
    assert pi_outcome(seqs, True, amide=amide) == pi_outcome(seqs, False, amide=amide)


def test_pi_extreme_sequences():
    seqs = ["K" * 400, "R" * 1000, "D" * 400, "E" * 1000, "Y" * 50, "C" * 50, "H" * 30, "G", "KD", "KE" * 20,
            "ACGT", "XXXX", "kkkk"]
    for amide in (True, False):
        assert pi_outcome(seqs, True, amide=amide) == pi_outcome(seqs, False, amide=amide)


def test_pi_docstring_value():
    g = D.GlobalDescriptor("KLFDIKFGHIPQRST")
    bm.install()
    g.isoelectric_point(amide=False)  # the docstring's value is for a free C-terminus
    assert g.descriptor.tolist() == [[10.6796875]]


def test_pi_append_and_calculate_all():
    seqs = peptides(50, 6)
    g = D.GlobalDescriptor(seqs)
    bm.uninstall()
    g.calculate_all()
    want = (g.descriptor.tobytes(), list(g.featurenames))
    g.length()
    g.isoelectric_point(append=True)
    want_append = (g.descriptor.tobytes(), list(g.featurenames))
    bm.install()
    g.calculate_all()
    assert (g.descriptor.tobytes(), list(g.featurenames)) == want
    g.length()
    g.isoelectric_point(append=True)
    assert (g.descriptor.tobytes(), list(g.featurenames)) == want_append


def test_pi_falls_back(monkeypatch):
    seqs = peptides(5, 9)
    calls = []
    up = bm._UP["isoelectric_point"]
    monkeypatch.setitem(bm._UP, "isoelectric_point", lambda *a, **k: (calls.append(1), up(*a, **k))[1])
    bm.install()
    g = D.GlobalDescriptor(seqs)
    g.isoelectric_point(amide=1)  # not a bool
    monkeypatch.setattr(D, "_charge", lambda seq, ph=7.0, amide=False: 1.0 if ph < 6.5 else -1.0)
    g.isoelectric_point()
    assert calls == [1, 1]

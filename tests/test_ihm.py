import io
import random
import struct
from decimal import Decimal
from fractions import Fraction

import pytest

pytest.importorskip("ihm")
import ihm  # noqa: E402
import ihm.dumper  # noqa: E402
import ihm.format as fmt  # noqa: E402
import ihm.model  # noqa: E402
import ihm.reader  # noqa: E402
import ihm.representation  # noqa: E402

from bio_rs import _core  # noqa: E402
from bio_rs import ihm as bi  # noqa: E402

KEYS = ["a", "b", "c", "d", "e", "f", "g", "h"]


@pytest.fixture(autouse=True)
def _restore():
    yield
    bi.uninstall()
    fmt.CifWriter._set_line_wrap(True)


def write_rows(rows, wrap=True, keys=KEYS, install=False, writer_class=None):
    """The text and the exceptions of writing ``rows`` through a loop, one row after another."""
    if install:
        bi.install()
    else:
        bi.uninstall()
    out = io.StringIO()
    writer = (writer_class or fmt.CifWriter)(out)
    fmt.CifWriter._set_line_wrap(wrap)
    errors = []
    with writer.loop("_cat", keys) as loop:
        for row in rows:
            try:
                loop.write(**row)
                errors.append(None)
            except Exception as e:  # noqa: BLE001
                errors.append((type(e), str(e)))
    return out.getvalue(), errors


def same_as_upstream(rows, wrap=True, **kw):
    want = write_rows(rows, wrap=wrap, install=False, **kw)
    got = write_rows(rows, wrap=wrap, install=True, **kw)
    assert got == want
    return got[0]


def test_enabled_and_variant():
    assert bi.enabled()
    assert bi._STATE["variant"] in set(bi.REPR_VARIANTS.values())
    assert bi._variant() == bi._STATE["variant"]


def test_the_rows_of_the_selftest():
    rows = bi._selftest_rows()
    assert len(rows) > 100
    for wrap in (True, False):
        same_as_upstream(rows, wrap=wrap)


def test_install_uninstall_are_idempotent():
    assert fmt._CifLoopWriter.write is bi._UP_WRITE
    bi.install()
    bi.install()
    assert fmt._CifLoopWriter.write is bi.write
    assert bi.write.__doc__ == bi._UP_WRITE.__doc__
    bi.uninstall()
    bi.uninstall()
    assert fmt._CifLoopWriter.write is bi._UP_WRITE


def float_bits(rng, n):
    """Floats from random bit patterns: every exponent, denormals, infinities and nans included."""
    return [struct.unpack("<d", struct.pack("<Q", rng.getrandbits(64)))[0] for _ in range(n)]


def float_edges():
    out = [0.0, -0.0, 1e-3, -1e-3, 5e-324, -5e-324, 1.7976931348623157e308, 2.2250738585072014e-308, float("inf"), float("-inf"), float("nan")]
    for k in range(-340, 310):
        base = float("1e%d" % k) if -323 <= k <= 308 else 0.0
        out += [base, -base, 9.995 * base, 9.9995 * base, 9.99949 * base, 1.0005 * base, 1.5 * base, 4.9995 * base, 4.5 * base]
    for k in range(1, 4000):
        out += [k / 16.0, k / 16.0 + 0.0005, -k / 16.0, k / 2048.0, k / 32768.0, k / 1000.0, k / 1e6, k / 1e7, k * 1e-5, k / 3.0 * 1e-3]
    return out


def test_floats_from_random_bit_patterns():
    rng = random.Random(1)
    values = float_bits(rng, 40000) + float_edges()
    rows = [{KEYS[i]: v for i, v in enumerate(values[k:k + 8])} for k in range(0, len(values), 8)]
    same_as_upstream(rows, wrap=True)


def test_floats_in_the_ranges_people_use():
    rng = random.Random(2)
    values = []
    for scale in (1e-9, 1e-6, 1e-4, 1e-3, 1e-2, 1, 10, 100, 1000, 1e5, 1e7):
        values += [rng.uniform(-1, 1) * scale for _ in range(2500)]
        values += [round(rng.uniform(-1, 1) * scale, rng.randrange(0, 7)) for _ in range(1500)]
        values += [rng.gauss(0, scale) for _ in range(2500)]
    rows = [{KEYS[i]: v for i, v in enumerate(values[k:k + 8])} for k in range(0, len(values), 8)]
    same_as_upstream(rows, wrap=False)


def test_the_rounding_of_ties_is_pythons():
    # every float that is exactly halfway between two 3-decimal numbers is of the form odd/16 (+ whole numbers)
    ties = [(2 * j + 1) / 16.0 + whole for j in range(0, 8) for whole in (0, 1, 7, 1000, 123456)]
    ties += [-t for t in ties]
    rows = [{"a": t} for t in ties]
    out = same_as_upstream(rows)
    assert "0.062" in out and "0.188" in out and "-0.312" in out


def random_string(rng):
    alphabet = ["a", "B", "7", "_", "[", "]", " ", "'", '"', "\n", "\t", ".", "?", "é", "Å", "☃", "\U0001f600", "\\", "#", ";", "data_", "loop_",
                "save_", "stop_", "global_"]
    return "".join(rng.choice(alphabet) for _ in range(rng.choice([0, 1, 2, 3, 5, 8, 20, 60])))


def test_random_strings_of_every_kind():
    rng = random.Random(3)
    values = [random_string(rng) for _ in range(12000)]
    rows = [{KEYS[i]: v for i, v in enumerate(values[k:k + 4])} for k in range(0, len(values), 4)]
    same_as_upstream(rows, wrap=True)
    same_as_upstream(rows, wrap=False)


@pytest.mark.parametrize("prefix", ["_", "[", "]", "global_", "data_", "save_", "loop_", "stop_", "?", ".", "data", "x"])
def test_strings_that_need_quoting(prefix):
    rows = [{"a": prefix}, {"a": prefix + "x"}, {"a": prefix + " y"}, {"a": prefix * 3}]
    same_as_upstream(rows)


def test_long_rows_wrap_where_upstream_wraps():
    rng = random.Random(4)
    rows = []
    for _ in range(3000):
        row = {}
        for k in KEYS:
            n = rng.choice([1, 3, 9, 10, 11, 20, 40, 70, 77, 78, 79, 80, 81, 90])
            ch = rng.choice(["x", "é", "☃", "\U0001f600"])  # length is in characters, not bytes
            row[k] = ch * n if rng.random() < 0.8 else rng.uniform(-1e5, 1e5)
        rows.append(row)
    same_as_upstream(rows, wrap=True)
    same_as_upstream(rows, wrap=False)


def test_text_fields_reset_the_column():
    rows = []
    for text in ("one\ntwo", "one\ntwo\n", "\n", "a\n\nb", "x" * 79 + "\n"):
        rows.append({"a": "start", "b": text, "c": "after" * 3, "d": "y" * 70, "e": "z" * 20})
        rows.append({"a": text, "b": text, "c": 1.5})
        rows.append({"h": text})
    out = same_as_upstream(rows)
    assert "\n;one\ntwo\n;\n" in out


def test_ints_bools_none_and_missing_keys():
    big = [0, 1, -1, 2**31, -2**31, 2**63 - 1, -2**63, 2**63, -2**63 - 1, 2**100, -2**200, 10**30]
    rows = [{"a": v, "b": True, "c": False, "d": None} for v in big]
    rows += [{}, {"zz": 5}, {"a": None}, {"h": 0, "g": False}]
    out = same_as_upstream(rows)
    assert "YES NO ." in out


class IntLike(int):
    pass


class FloatLike(float):
    pass


class StrLike(str):
    pass


class Shouting:
    def __str__(self):
        return "LOUD"


class Broken:
    def __str__(self):
        raise RuntimeError("cannot print")


def test_other_types_go_through_the_writers_own_repr():
    import numpy as np

    values = [np.float64(1.23456), np.float64(1e-5), np.float32(2.5), np.int64(7), np.int32(-3), np.bool_(True), Decimal("1.50"), Fraction(1, 3),
              FloatLike(0.00001234), FloatLike(2.0005), IntLike(12), 1 + 2j, b"bytes", (1, 2), [3, 4], {"k": 1}, Shouting(), ihm.unknown, None,
              range(3), frozenset({1})]
    rows = [{KEYS[i % 8]: v, "h": "tail"} for i, v in enumerate(values)]
    rows += [{"a": values[i], "b": values[-i - 1], "c": values[(3 * i) % len(values)]} for i in range(len(values))]
    out = same_as_upstream(rows)
    assert "LOUD" in out and "?" in out


def test_str_subclasses_and_odd_strings_run_upstream_code():
    rows = [{"a": StrLike("sub class"), "b": "ok"}, {"a": StrLike("plain")}, {"a": StrLike("multi\nline")}, {"a": "\ud800"}, {"a": "x\udfffy z"}]
    want = write_rows(rows, install=False)
    got = write_rows(rows, install=True)
    assert got == want
    # the Rust function itself declines these rows
    for row in rows:
        keys = list(row)
        assert _core.ihm.loop_row(keys, row, 80, fmt.CifWriter(io.StringIO())._repr, False, True, None) is None


def test_an_exception_while_converting_is_upstreams_exception():
    rows = [{"a": "before", "b": 1.5, "c": Broken(), "d": "after"}, {"a": "next"}]
    want = write_rows(rows, install=False)
    got = write_rows(rows, install=True)
    assert got == want
    assert want[1][0] == (RuntimeError, "cannot print")  # and the half-written row is what upstream leaves


def test_custom_conversion_is_not_retried():
    class FailsOnce:
        calls = 0

        def __str__(self):
            self.calls += 1
            if self.calls == 1:
                raise RuntimeError("first call")
            return "second call"

    value = FailsOnce()
    out, errors = write_rows([{"a": "first", "b": value}], install=True)
    assert errors == [(RuntimeError, "first call")]
    assert value.calls == 1 and out.endswith("first#\n")


def test_an_override_on_an_existing_loop_is_respected():
    out = io.StringIO()
    writer = fmt.CifWriter(out)
    bi.install()
    with writer.loop("_c", ["a"]) as loop:
        loop.write(a=1)
        writer._repr = lambda obj: "new-" + str(obj)
        loop.write(a=2)
    assert out.getvalue() == "#\nloop_\n_c.a\n1\nnew-2\n#\n"


def test_the_unknown_singleton_is_not_called_for():
    plan = bi._plan(fmt.CifWriter(io.StringIO()).loop("_c", KEYS), bi._STATE["variant"])
    assert plan[4] == (ihm.unknown, "?")
    row = {"a": ihm.unknown, "b": ihm.unknown, "c": "x"}
    calls = []
    text = _core.ihm.loop_row(KEYS, row, 80, lambda v: calls.append(v) or "WRONG", False, True, plan[4])
    assert text == "? ? x . . . . .\n" and not calls


def test_the_fast_path_is_taken(monkeypatch):
    calls = []
    real = bi._loop_row
    monkeypatch.setattr(bi, "_loop_row", lambda *a: (calls.append(real(*a)), calls[-1])[1])
    rows = [{"a": "CA", "b": 1.5, "c": 3, "d": None, "e": True}] * 5
    write_rows(rows, install=True)
    assert len(calls) == 5 and all(isinstance(c, str) for c in calls)
    assert calls[0] == "CA 1.500 3 . YES . . .\n"


# --- the older python-ihm releases: what their _repr and line writer did, as plain Python ---------------

def _repr_before_2_11(obj):  # python-ihm 2.0 - 2.10 (CifWriter._boolmap = {False: "NO", True: "YES"})
    if isinstance(obj, str) and '"' not in obj and "'" not in obj and " " not in obj and len(obj) > 0 \
       and not obj.startswith("_") and not obj.startswith("global_") and not obj.startswith("[") \
       and obj[:5] not in ("data_", "save_", "loop_", "stop_", "?", "."):
        return obj
    elif isinstance(obj, float):
        return "%.3g" % obj if abs(obj) < 1e-3 else "%.3f" % obj
    elif isinstance(obj, bool):
        return {False: "NO", True: "YES"}[obj]
    elif isinstance(obj, str):
        return repr(obj)
    return str(obj)


def _repr_2_11(obj):  # python-ihm 2.11 and 2.12
    if isinstance(obj, float):
        return "%.3g" % obj if abs(obj) < 1e-3 and obj != 0.0 else "%.3f" % obj
    return _repr_before_2_11(obj)


def _repr_2_13(obj):  # python-ihm 2.13
    if isinstance(obj, str) and obj.startswith("]"):
        return repr(obj) if obj else obj
    return _repr_2_11(obj)


def reference_row(row, repr_fn, line_len):
    """_CifLoopWriter.write and _LineWriter.write of python-ihm 2.x, written out."""
    out, column = [], 0
    for k in KEYS:
        val = row.get(k, None)
        if isinstance(val, str) and "\n" in val:
            out.append("\n;" + val + ("" if val.endswith("\n") else "\n") + ";\n")
            column = 0
            continue
        val = "." if val is None else repr_fn(val)
        if column > 0:
            if line_len and column + len(val) + 1 > line_len:
                out.append("\n")
                column = 0
            else:
                out.append(" ")
                column += 1
        out.append(val)
        column += len(val)
    out.append("\n")
    return "".join(out)


VARIANTS = [((True, False), _repr_before_2_11), ((False, False), _repr_2_11), ((False, True), _repr_2_13)]


@pytest.mark.parametrize("flags,repr_fn", VARIANTS)
@pytest.mark.parametrize("line_len", [80, 0])
def test_every_python_ihm_variant_by_flags(flags, repr_fn, line_len):
    rng = random.Random(5)
    values = float_bits(rng, 4000) + float_edges()[:6000] + [random_string(rng) for _ in range(4000)] \
        + [0, 1, -7, 2**40, True, False, None, "]", "]x", "]]", "", "?", "]\n", "[", "[x"]
    rng.shuffle(values)
    plan_known = None
    for k in range(0, len(values), 5):
        row = {KEYS[i]: v for i, v in enumerate(values[k:k + 5])}
        want = reference_row(row, repr_fn, line_len)
        got = _core.ihm.loop_row(KEYS, row, line_len, repr_fn, flags[0], flags[1], plan_known)
        assert got == want, (row, got, want)
    # zero and negative zero are where 2.0 - 2.10 differ
    for zero in (0.0, -0.0):
        assert _core.ihm.loop_row(["a"], {"a": zero}, 80, repr_fn, flags[0], flags[1], None) == repr_fn(zero) + "\n"


def test_the_variants_cover_every_checked_release():
    # fingerprints of CifWriter._repr from python-ihm 2.0 - 2.13 (see bio_rs/ihm.py): three kinds of code
    assert set(bi.REPR_VARIANTS.values()) == {(True, False), (False, False), (False, True)}


def fast_path_forbidden(monkeypatch):
    monkeypatch.setattr(bi, "_loop_row", lambda *a: pytest.fail("the Rust row writer must not run"))


def test_unknown_upstream_version_uses_upstream(monkeypatch):
    monkeypatch.setattr(bi, "KNOWN_SOURCES", {"0" * 16})
    monkeypatch.setattr(bi, "_STATE", {})
    fast_path_forbidden(monkeypatch)
    rows = bi._selftest_rows()[:60]
    want = write_rows(rows, install=False)
    assert write_rows(rows, install=True) == want
    assert not bi.enabled()


def test_unknown_repr_code_uses_upstream(monkeypatch):
    monkeypatch.setattr(bi, "REPR_VARIANTS", {})
    monkeypatch.setattr(bi, "_STATE", {})
    fast_path_forbidden(monkeypatch)
    rows = bi._selftest_rows()[:60]
    assert write_rows(rows, install=True) == write_rows(rows, install=False)
    assert not bi.enabled()


def test_a_failing_selftest_uses_upstream(monkeypatch):
    monkeypatch.setattr(bi, "_STATE", {})
    monkeypatch.setattr(bi, "_selftest", lambda variant: False)
    fast_path_forbidden(monkeypatch)
    rows = [{"a": "x", "b": 1.5}]
    assert write_rows(rows, install=True) == write_rows(rows, install=False)


def test_the_selftest_catches_a_wrong_row_writer(monkeypatch):
    variant = bi._STATE["variant"]
    assert bi._selftest(variant)
    real = bi._loop_row
    monkeypatch.setattr(bi, "_loop_row", lambda *a: real(*a).replace("1.500", "1.501"))
    assert not bi._selftest(variant)
    monkeypatch.setattr(bi, "_loop_row", lambda *a: real(*a)[:-1] + " \n")
    assert not bi._selftest(variant)
    monkeypatch.setattr(bi, "_loop_row", real)
    assert bi._selftest(variant)


class MyWriter(fmt.CifWriter):
    pass


class LoudWriter(fmt.CifWriter):
    def _repr(self, obj):
        return "<%s>" % super()._repr(obj)


def test_other_writers_keep_their_own_behaviour(monkeypatch):
    rows = [{"a": "x", "b": 1.5, "c": True, "d": None, "e": "a b"}] * 3
    bi.enabled()
    fast_path_forbidden(monkeypatch)
    for cls in (MyWriter, LoudWriter):
        want = write_rows(rows, install=False, writer_class=cls)
        assert write_rows(rows, install=True, writer_class=cls) == want
    assert "<1.500>" in write_rows(rows, install=True, writer_class=LoudWriter)[0]


def test_an_instance_level_override_is_respected(monkeypatch):
    bi.enabled()
    fast_path_forbidden(monkeypatch)
    bi.install()
    out = io.StringIO()
    writer = fmt.CifWriter(out)
    writer._repr = lambda obj: "R" + str(obj)
    with writer.loop("_c", ["a", "b"]) as loop:
        loop.write(a=1, b="x")
    assert "R1 Rx" in out.getvalue()


def test_a_changed_boolmap_is_respected(monkeypatch):
    bi.enabled()
    monkeypatch.setattr(fmt._Writer, "_boolmap", {False: "no", True: "yes"})
    fast_path_forbidden(monkeypatch)
    got = write_rows([{"a": True, "b": False}], install=True)
    assert "yes no" in got[0]


def test_line_wrap_setting_follows_the_writer():
    rows = [{k: "x" * 30 for k in KEYS}]
    wrapped = same_as_upstream(rows, wrap=True)
    flat = same_as_upstream(rows, wrap=False)
    assert wrapped.count("\n") > flat.count("\n")


def test_other_loop_keys_and_names():
    keys = ["id", "U[1][1]", "U[2][2]", "type_symbol"]
    out = io.StringIO()
    bi.install()
    with fmt.CifWriter(out).loop("_atom_site_anisotrop", keys) as loop:
        loop.write(id=1, U11=0.5, U22=2.5, type_symbol="C")
        loop.write(id=2, U11=1e-5)
    bi.uninstall()
    want = io.StringIO()
    with fmt.CifWriter(want).loop("_atom_site_anisotrop", keys) as loop:
        loop.write(id=1, U11=0.5, U22=2.5, type_symbol="C")
        loop.write(id=2, U11=1e-5)
    assert out.getvalue() == want.getvalue() and "1e-05" in out.getvalue()


def test_empty_loops_and_the_header_are_written_once():
    for install in (False, True):
        bi.install() if install else bi.uninstall()
        out = io.StringIO()
        w = fmt.CifWriter(out)
        with w.loop("_empty", ["a"]):
            pass
        with w.loop("_one", ["a", "b"]) as loop:
            loop.write(a=1)
            loop.write(a=2, b=3)
        assert out.getvalue() == "#\nloop_\n_one.a\n_one.b\n1 .\n2 3\n#\n"


def test_category_and_comment_writers_are_untouched():
    out = io.StringIO()
    bi.install()
    w = fmt.CifWriter(out)
    w.start_block("x")
    with w.category("_cat") as c:
        c.write(id=1, name="a b", value=2.5)
    w.write_comment("hello")
    assert out.getvalue() == "data_x\n_cat.id 1\n_cat.name 'a b'\n_cat.value 2.500\n# hello\n"


def system_with_many_tables(atoms=200, seed=0):
    system = ihm.System(title='A synthetic model: "quoted"; semi-colons', id="SYN1")
    system.citations.append(ihm.Citation(pmid="12345", title="A title with spaces & 'quotes'", journal="J. Synth. Biol.", volume=5, page_range=(10, 20),
                                         year=2020, authors=["Doe, J.", "O'Neil, P."], doi="10.1000/xyz"))
    system.software.append(ihm.Software(name="synth", classification="test", description="line one\nline two", location="https://example.org/x y", version="1.0"))
    entity = ihm.Entity("ACDEFGHIKLMNPQRSTVWYACDEFG", description="protein")
    system.entities.append(entity)
    asyms = [ihm.AsymUnit(entity, details="chain %d" % i) for i in range(3)]
    system.asym_units.extend(asyms)
    assembly = ihm.Assembly(asyms, name="all")
    rep = ihm.representation.Representation([ihm.representation.AtomicSegment(a, rigid=True) for a in asyms])

    class M(ihm.model.Model):
        def get_atoms(self):
            rng = random.Random(seed)  # the same atoms every time the model is dumped
            n = 0
            for a in asyms:
                for r in range(1, 27):
                    for name in ("N", "CA", "C"):
                        n += 1
                        if n > atoms:
                            return
                        yield ihm.model.Atom(asym_unit=a, seq_id=r, atom_id=name, type_symbol=name[0], x=rng.uniform(-50, 50), y=rng.gauss(0, 1e-4),
                                             z=rng.choice([0.0, -0.0, 1e-5, 123456.7891, rng.uniform(0, 1)]), het=False,
                                             biso=rng.choice([1.5, ihm.unknown, 0.0]), occupancy=rng.choice([1.0, 0.5]))

    model = M(assembly=assembly, protocol=None, representation=rep, name="model 1")
    system.state_groups.append(ihm.model.StateGroup([ihm.model.State([ihm.model.ModelGroup([model], name="group")])]))
    return system


@pytest.mark.parametrize("wrap", [True, False])
def test_a_whole_dump_is_byte_identical(wrap):
    fmt.CifWriter._set_line_wrap(wrap)
    system = system_with_many_tables()
    outputs = []
    for install in (False, True):
        bi.install() if install else bi.uninstall()
        fh = io.StringIO()
        ihm.dumper.write(fh, [system])
        outputs.append(fh.getvalue())
    assert outputs[0] == outputs[1]
    assert outputs[0].count("\nATOM ") == 200 and "_atom_site.Cartn_x" in outputs[0] and "e-05" in outputs[0]
    # and it reads back as the same system
    a = ihm.reader.read(io.StringIO(outputs[0]))[0]
    assert len(a.entities) == 1 and a.title == system.title

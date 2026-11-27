import random
import types

import numpy as np
import pytest

pytest.importorskip("dnachisel")
import dnachisel as dc  # noqa: E402
from dnachisel import Location  # noqa: E402
from dnachisel.biotools import reverse_complement  # noqa: E402
import python_codon_tables as pct  # noqa: E402

from bio_rs import dnachisel as bd  # noqa: E402

MTCU = dc.MatchTargetCodonUsage


@pytest.fixture(autouse=True)
def _restore():
    yield
    bd.uninstall()


class Problem:
    def __init__(self, sequence):
        self.sequence = sequence


def loc_key(x):
    return type(x.start), repr(x.start), type(x.end), repr(x.end), x.strand


def same(a, b):
    assert type(a.score) is type(b.score)
    assert repr(a.score) == repr(b.score)
    assert a.message == b.message
    assert a.specification is b.specification
    assert a.problem is b.problem
    assert list(map(loc_key, a.locations)) == list(map(loc_key, b.locations))


def with_state(fn):
    np.random.seed(7)
    out = fn()
    return out, repr(np.random.get_state())


def test_enabled_and_sources_known():
    for feature in ("codons", "scores", "hairpins", "kmers"):
        assert bd._source_ok(feature), feature
        assert bd._SELFTEST[feature](), feature
    assert bd.enabled()


def test_fingerprint_ignores_formatting():
    src_a = "def f(x):\n    '''doc'''\n    return g(x,\n             1)  # c\n"
    src_b = "def f(x):\n    return g(x, 1)\n"
    ns_a, ns_b = {}, {}
    exec(compile(src_a, "a", "exec"), ns_a)
    exec(compile(src_b, "b", "exec"), ns_b)
    import ast

    canon = [bd._canon(ast.parse(s).body[0].body[-1]) for s in (src_a, src_b)]
    assert canon[0] == canon[1]


def random_cds(rng, table, n):
    codons = [c for aa, d in table.items() if len(aa) == 1 for c in d]
    return "".join(rng.choice(codons) for _ in range(n))


@pytest.mark.parametrize("species", ["e_coli", "h_sapiens", "s_cerevisiae", "b_subtilis"])
@pytest.mark.parametrize("strand", [0, 1, -1])
def test_match_codon_usage_evaluate(species, strand):
    rng = random.Random(f"{species}{strand}")
    table = pct.get_codons_table(species)
    for n in (0, 1, 2, 5, 60, 400):
        pad = random_cds(rng, table, 3)
        cds = random_cds(rng, table, n)
        body = reverse_complement(cds) if strand == -1 else cds
        seq = pad + body + pad
        spec = MTCU(species=species, location=Location(9, 9 + 3 * n, strand))
        problem = Problem(seq)
        want, s1 = with_state(lambda: bd._UP["mtcu_evaluate"](spec, problem))
        bd.install()
        got, s2 = with_state(lambda: spec.evaluate(problem))
        bd.uninstall()
        same(want, got)
        assert s1 == s2
        r = bd._mtcu_stats(spec, problem, False)
        assert r is not None and r[1] == len(got.locations)


def test_match_codon_usage_spread_and_custom_tables():
    rng = random.Random(3)
    table = {"K": {"AAA": 0.7, "AAG": 0.3}, "M": {"ATG": 1}, "XX": {"NNN": 0.5}, "F": {"TTT": 0, "TTC": 1}}
    for spread in (0, 1, 3, 7, 100):
        cds = random_cds(rng, {k: v for k, v in table.items() if k != "XX"}, 90)
        problem = Problem(cds)
        spec = MTCU(codon_usage_table=table)
        spec = spec.initialized_on_problem(problem, None)
        spec.localization_group_spread = spread
        want, s1 = with_state(lambda: bd._UP["mtcu_evaluate"](spec, problem))
        bd.install()
        got, s2 = with_state(lambda: spec.evaluate(problem))
        bd.uninstall()
        same(want, got)
        assert s1 == s2
        assert bd._mtcu_stats(spec, problem, True) is not None


def outcome(fn):
    try:
        return "ok", fn()
    except Exception as e:  # noqa: BLE001
        return type(e), str(e)


@pytest.mark.parametrize("seq,table", [
    ("AAANNN", None),  # unknown codon: KeyError
    ("AAAA", None),  # length not a multiple of 3: ValueError
    ("AAAATG", {"K": {"AAA": 0.7, "ATG": 0.3}, "M": {"ATG": 1.0}}),  # ATG listed under K too
    ("ATGATG", {"K": {"AAA": 0.7, "ATG": 0.3}, "M": {"ATG": 1.0}}),
    ("AAAAAG", {"K": {"AAA": np.float64(0.7), "AAG": 0.3}}),  # NumPy floats: upstream runs
    ("AAAAAG", {"K": {"AAA": True, "AAG": 0.3}}),
    ("AAAAAG", {"K": {"AAA": 2 ** 60, "AAG": 0.3}}),
    ("aaaaag", {"K": {"aaa": 0.5, "aag": 0.5}}),
    ("AAAAAÉ", {"K": {"AAA": 0.5, "AAÉ": 0.5}}),
])
def test_match_codon_usage_unusual_inputs_behave_like_upstream(seq, table):
    table = table or {"K": {"AAA": 0.7, "AAG": 0.3}, "M": {"ATG": 1.0}}
    spec = MTCU(codon_usage_table=table, location=Location(0, len(seq)))
    problem = Problem(seq)
    want = outcome(lambda: with_state(lambda: bd._UP["mtcu_evaluate"](spec, problem)))
    bd.install()
    got = outcome(lambda: with_state(lambda: spec.evaluate(problem)))
    if want[0] == "ok":
        same(want[1][0], got[1][0])
        assert want[1][1] == got[1][1]
    else:
        assert want == got


def test_match_codon_usage_subclass_and_overrides_fall_back():
    calls = []

    class Sub(MTCU):
        def codon_usage_matching_stats(self, problem):
            calls.append(1)
            return MTCU.codon_usage_matching_stats(self, problem)

    bd.install()
    seq = "AAAATGAAG"
    spec = Sub(species="e_coli", location=Location(0, 9))
    spec.evaluate(Problem(seq))
    assert calls == [1]
    spec = MTCU(species="e_coli", location=Location(0, 9))
    spec.compare_frequencies = lambda codons: calls.append(2) or MTCU.compare_frequencies(spec, codons)
    spec.evaluate(Problem(seq))
    assert calls == [1, 2]
    assert bd._mtcu_stats(MTCU(species="e_coli", location=Location(np.int64(0), 9)), Problem(seq), True) is None


def planted(rng, n, stem):
    seq = "".join(rng.choice("ACGT") for _ in range(n))
    for _ in range(n // 150):
        i = rng.randrange(0, max(1, n - 3 * stem))
        j = min(n - stem, i + rng.randrange(stem, 4 * stem))
        seq = seq[:j] + reverse_complement(seq[i:i + stem]) + seq[j + stem:]
    return seq[:n]



@pytest.mark.parametrize("stem,window", [(20, 200), (8, 50), (5, 12), (4, 3), (6, 6), (0, 10), (3, 0), (7, -4)])
def test_hairpins_evaluate(stem, window):
    rng = random.Random(stem * 1000 + window)
    for n in (0, 3, 25, 400, 1500):
        seq = planted(rng, n, max(stem, 1))
        for location in (None, Location(n // 5, n - n // 7), Location(n // 4, n, -1)):
            spec = dc.AvoidHairpins(stem_size=stem, hairpin_window=window, location=location)
            spec = spec.initialized_on_problem(Problem(seq))
            problem = Problem(seq)
            want = bd._UP["ah_evaluate"](spec, problem)
            bd.install()
            got = spec.evaluate(problem)
            bd.uninstall()
            same(want, got)


def test_hairpins_unusual_inputs_fall_back():
    seq = "ACGTACGTACGTACGT"
    for kwargs in ({"stem_size": np.int64(4)}, {"hairpin_window": True}, {"stem_size": 4.0}):
        spec = dc.AvoidHairpins(location=Location(0, len(seq)), **kwargs)
        problem = Problem(seq)
        want = outcome(lambda: bd._UP["ah_evaluate"](spec, problem))
        bd.install()
        got = outcome(lambda: spec.evaluate(problem))
        bd.uninstall()
        if want[0] == "ok":
            same(want[1], got[1])
        else:
            assert want[0] is got[0]

    class Sub(dc.AvoidHairpins):
        pass

    bd.install()
    spec = Sub(stem_size=3, hairpin_window=8, location=Location(0, len(seq)))
    problem = Problem(seq)
    same(bd._UP["ah_evaluate"](spec, problem), spec.evaluate(problem))


def no_rust(monkeypatch):
    """Make every Rust call fail the test, so only an upstream path can succeed."""
    def fail(*args, **kwargs):
        raise AssertionError("the Rust path was taken")

    monkeypatch.setattr(bd, "_rs", types.SimpleNamespace(match_codon_usage=fail, hairpins=fail, kmer_set=fail))


@pytest.mark.parametrize("table", [
    {"K": {"AAA": np.float64(0.7), "AAG": 0.3}},
    {"K": {"AAA": True, "AAG": 0.3}},
    {"K": {"AAA": 2 ** 60, "AAG": 0.3}},
    {"K": {"AAA": 0.7, "AAG": 0.3}, "M": {"ATG": 1.0, 7: 0.0}},
])
def test_match_codon_usage_non_plain_tables_use_upstream(table):
    spec = MTCU(codon_usage_table=table, location=Location(0, 6))
    problem = Problem("AAAAAG")
    assert bd._mtcu_stats(spec, problem, True) is None  # rejected by the Rust binding
    want, s1 = with_state(lambda: bd._UP["mtcu_evaluate"](spec, problem))
    bd.install()
    got, s2 = with_state(lambda: spec.evaluate(problem))
    same(want, got)
    assert s1 == s2


def test_unknown_upstream_version_uses_upstream(monkeypatch):
    monkeypatch.setitem(bd.KNOWN_SOURCES, "codons", {"0" * 16})
    monkeypatch.setattr(bd, "_STATE", {})
    no_rust(monkeypatch)
    bd.install()
    problem = Problem("AAAATGAAG")
    spec = MTCU(species="e_coli", location=Location(0, 9))
    same(bd._UP["mtcu_evaluate"](spec, problem), spec.evaluate(problem))
    assert not bd.enabled("codons")
    assert bd._source_ok("hairpins")


def test_patched_upstream_function_uses_upstream(monkeypatch):
    monkeypatch.setattr(bd._ah, "group_nearby_segments", bd._io.group_nearby_segments)
    monkeypatch.setattr(bd._uk, "get_kmer_extractor", bd._uk.get_kmer_extractor)
    assert bd._live("hairpins") and bd._live("kmers")
    monkeypatch.setattr(bd._ah, "group_nearby_segments", lambda *a, **k: [])
    monkeypatch.setattr(bd._uk, "get_kmer_extractor", lambda *a, **k: None)
    assert not bd._live("hairpins") and not bd._live("kmers")
    no_rust(monkeypatch)
    bd.install()
    seq = "ACGT" * 5
    problem = Problem(seq)
    spec = dc.AvoidHairpins(stem_size=3, hairpin_window=9, location=Location(0, len(seq)))
    assert spec.evaluate(problem).locations == []  # upstream's patched grouping, not ours


def localization_key(spec):
    data = spec.localization_data
    return (spec.location.to_tuple(), {
        label: (sorted(data[label]["fixed_kmers"]), sorted(data[label]["changing_indices"]))
        for label in ("location", "extended")
    })


@pytest.mark.parametrize("k,rc", [(10, True), (5, True), (8, False), (1, True), (2, False)])
def test_kmers_localized(k, rc):
    rng = random.Random(k * 10 + rc)
    seq = "".join(rng.choice("ACGTAAAC") for _ in range(600))
    problem = Problem(seq)
    for location, reference in ((None, None), (Location(100, 400), None), ((100, 400), (50, 500))):
        spec = dc.UniquifyAllKmers(k, location=location, reference=reference, include_reverse_complement=rc)
        spec = spec.initialized_on_problem(problem)
        for window in (Location(0, 15), Location(120, 140), Location(390, 420), Location(580, 600)):
            for righthand in (True, False):
                want = bd._UP["uk_localized"](spec, window, problem, righthand)
                bd.install()
                got = spec.localized(window, problem, righthand)
                bd.uninstall()
                if want is None:
                    assert got is None
                    continue
                assert localization_key(want) == localization_key(got)
                assert type(got.localization_data["location"]["fixed_kmers"]) is set
                a = want.localization_data["location"]["fixed_kmers"]
                b = got.localization_data["location"]["fixed_kmers"]
                assert [type(x) for x in a] == [str] * len(a) == [type(x) for x in b]


def test_kmers_localized_falls_back(monkeypatch):
    seq = "ACGT" * 50
    problem = Problem(seq)
    bd.install()
    for spec, rust in ((dc.UniquifyAllKmers(np.int64(5)), False),
                       (dc.UniquifyAllKmers(5, include_reverse_complement=1), False),
                       (dc.UniquifyAllKmers(3, include_reverse_complement=False), True)):
        spec = spec.initialized_on_problem(problem)
        if not rust:  # rejected before any Rust call
            no_rust(monkeypatch)
        want = bd._UP["uk_localized"](spec, Location(0, 10), problem)
        assert localization_key(want) == localization_key(spec.localized(Location(0, 10), problem))
        monkeypatch.undo()
        bd.install()
    # a sequence that is not plain ASCII: upstream's own extractor builds the sets
    odd = Problem("ACGé" * 20)
    spec = dc.UniquifyAllKmers(3, include_reverse_complement=False).initialized_on_problem(odd)
    assert bd._rs.kmer_set(odd.sequence, None, 3, {0, 1}) is None  # the Rust binding rejects it
    want = bd._UP["uk_localized"](spec, Location(0, 6), odd)
    assert localization_key(want) == localization_key(spec.localized(Location(0, 6), odd))
    assert spec.localized(Location(0, 6), None) is spec
    assert spec.localized(Location(500, 600), odd) is None


def test_circular_problem_falls_back(monkeypatch):
    def fail(*args, **kwargs):
        raise AssertionError("the summed-scores path was taken")

    monkeypatch.setattr(bd, "_scores_sum", fail)
    bd.install()
    seq = "ATG" + "".join(random.Random(4).choice(["AAA", "AAG", "CTG"]) for _ in range(40)) + "TAA"
    problem = dc.CircularDnaOptimizationProblem(
        sequence=seq, objectives=[MTCU(species="e_coli")], logger=None)
    assert type(problem).objectives_evaluations is not bd._OM.objectives_evaluations
    assert problem.objective_scores_sum() == bd._UP["objective_scores_sum"](problem)


def optimized(scenario, size, install):
    np.random.seed(2026)
    random.seed(2026)
    if install:
        bd.install()
    else:
        bd.uninstall()
    seq = dc.reverse_translate(dc.random_protein_sequence(size, seed=123))
    if scenario == "match_codon_usage":
        constraints = [dc.AvoidPattern("BsaI_site"), dc.EnforceGCContent(mini=0.35, maxi=0.65, window=50),
                       dc.EnforceTranslation(), dc.AvoidHairpins(stem_size=20, hairpin_window=200)]
        objectives = [dc.CodonOptimize(species="e_coli", method="match_codon_usage")]
    elif scenario == "reverse_strand":
        cds = seq
        seq = "ATGC" * 6 + dc.reverse_complement(cds) + "GGCC" * 6
        location = (24, 24 + len(cds), -1)
        constraints = [dc.EnforceTranslation(location=location), dc.AvoidPattern("BsaI_site")]
        objectives = [dc.CodonOptimize(species="e_coli", method="match_codon_usage", location=location),
                      dc.EnforceGCContent(mini=0.4, maxi=0.6, window=60)]
    elif scenario == "hairpins_and_kmers":
        constraints = [dc.EnforceTranslation(), dc.UniquifyAllKmers(10),
                       dc.AvoidHairpins(stem_size=18, hairpin_window=150)]
        objectives = [dc.CodonOptimize(species="e_coli"),
                      dc.AvoidHairpins(stem_size=12, hairpin_window=100, boost=0.3)]
    problem = dc.DnaOptimizationProblem(sequence=seq, constraints=constraints, objectives=objectives, logger=None)
    problem.resolve_constraints()
    problem.optimize()
    evaluations = problem.objectives_evaluations()
    return (problem.sequence, repr(problem.objective_scores_sum()), problem.all_constraints_pass(),
            [(type(e.score), repr(e.score), e.message, list(map(loc_key, e.locations))) for e in evaluations],
            repr(np.random.get_state()), random.random())


@pytest.mark.parametrize("scenario", ["match_codon_usage", "reverse_strand", "hairpins_and_kmers"])
def test_full_optimization_is_identical(scenario):
    size = 120
    assert optimized(scenario, size, False) == optimized(scenario, size, True)
    assert bd.enabled()


def kmers_upstream(seq, k, rc, indices):
    extract = bd._uk.get_kmer_extractor(seq, include_reverse_complement=rc, k=k)
    return set(extract(i) for i in indices)


def test_kmer_set_cache_tracks_sequence_changes():
    """The cached k-mer strings must be dropped wherever the sequence changed."""
    rng = random.Random(9)
    seq = "".join(rng.choice("ACGT") for _ in range(400))
    for step in range(40):
        k = rng.choice([1, 4, 10, 25])
        rc = rng.random() < 0.5
        if step % 7 == 3:  # a different length forces a full rebuild
            seq = seq[: rng.randrange(100, 400)]
        else:
            i = rng.randrange(0, len(seq) - 3)
            seq = seq[:i] + "".join(rng.choice("ACGT") for _ in range(3)) + seq[i + 3:]
        rev = reverse_complement(seq) if rc else None
        indices = set(rng.sample(range(len(seq)), min(len(seq), 120)))
        got = bd._rs.kmer_set(seq, rev, k, indices)
        assert got == kmers_upstream(seq, k, rc, indices)
        # the same sequence object again, and with other parameters
        assert bd._rs.kmer_set(seq, rev, k, indices) == got
        assert bd._rs.kmer_set(seq, rev, k + 1, indices) == kmers_upstream(seq, k + 1, rc, indices)
        other = reverse_complement(seq) if rev is None else None
        assert bd._rs.kmer_set(seq, other, k, indices) == kmers_upstream(seq, k, other is not None, indices)


def test_kmer_set_rejects_odd_inputs():
    seq = "ACGT" * 10
    rev = reverse_complement(seq)
    assert bd._rs.kmer_set(seq, rev, 4, [0, 1]) is None  # a list, not a set
    assert bd._rs.kmer_set(seq, rev, 4, {0, 1.0}) is None
    assert bd._rs.kmer_set(seq, rev, 4, {0, -1}) is None
    assert bd._rs.kmer_set(seq, rev, -4, {0}) is None
    assert bd._rs.kmer_set(seq, rev, 4, {2 ** 60}) is None
    assert bd._rs.kmer_set("ACGé", None, 2, {0}) is None
    assert bd._rs.kmer_set(seq, rev, 4, set()) == set()

"""Faster DNA Chisel scoring (tested with DNA Chisel 3.2.12 – 3.2.16).

Three pure-Python loops dominate DNA Chisel optimisations that use them:

* ``MatchTargetCodonUsage.evaluate`` (``CodonOptimize(method="match_codon_usage")``) counts
  codons and compares their frequencies with dicts, then turns every over-represented codon
  into a ``Location``. It is evaluated on the whole sequence for every candidate variant,
  because the objective cannot be localised.
* ``AvoidHairpins.evaluate`` slices and searches two strings at every position.
* ``UniquifyAllKmers.localized`` extracts every k-mer outside the window being changed, once per
  window.

The counts, the score, the hairpin scan and the k-mer sets are computed in Rust with the same
float operations in the same order, so scores are the same floats (the int ``0`` where upstream
keeps it), locations hold the same values and types (``numpy.int64`` for codon locations, as
upstream's arithmetic makes them), and k-mer sets are built by adding the same strings in the
same order.

``DnaOptimizationProblem.objective_scores_sum``, which the optimisers call for every variant,
only needs scores. There a plain ``MatchTargetCodonUsage`` objective is scored without building
its ``Location`` list; upstream's ``np.random.shuffle`` of that list is still made, on a list
of the same length, so the global NumPy random state advances exactly as upstream (the legacy
shuffle draws only depend on the length). Every other objective is evaluated as upstream does,
in the same order, and the boosted scores are summed with the same ``sum``. Optimised
sequences, scores and the random state after a run are identical.

Each replacement checks that the upstream code it reproduces is a known version (source
fingerprints) and that its inputs are the plain types (exact ``str`` sequences in ASCII, ``int``
parameters, ``dict`` tables of ``float``/``int``); anything else, subclasses included, runs
upstream's code. A self-test against upstream runs on first use.

``install()`` / ``uninstall()`` patch ``MatchTargetCodonUsage.evaluate``,
``AvoidHairpins.evaluate``, ``UniquifyAllKmers.localized`` and
``ObjectivesMaximizerMixin.objective_scores_sum``.
"""
import ast as _ast
import hashlib as _hashlib
import importlib as _importlib
import inspect as _inspect
import textwrap as _textwrap

import numpy as _np

from bio_rs._core import dnachisel as _rs

_mt = _importlib.import_module("dnachisel.builtin_specifications.codon_optimization.MatchTargetCodonUsage")
_bc = _importlib.import_module("dnachisel.builtin_specifications.codon_optimization.BaseCodonOptimizationClass")
_ah = _importlib.import_module("dnachisel.builtin_specifications.AvoidHairpins")
_uk = _importlib.import_module("dnachisel.builtin_specifications.UniquifyAllKmers")
_om = _importlib.import_module("dnachisel.DnaOptimizationProblem.mixins.ObjectivesMaximizerMixin")
_io = _importlib.import_module("dnachisel.biotools.indices_operations")
_loc = _importlib.import_module("dnachisel.Location")
_pe = _importlib.import_module("dnachisel.Specification.SpecEvaluation.ProblemObjectivesEvaluations")
_se = _importlib.import_module("dnachisel.Specification.SpecEvaluation.SpecEvaluations")

__all__ = ["install", "uninstall", "enabled", "match_codon_usage_evaluate", "hairpins_evaluate",
           "kmers_localized", "objective_scores_sum"]

_MTCU = _mt.MatchTargetCodonUsage
_AH = _ah.AvoidHairpins
_UK = _uk.UniquifyAllKmers
_OM = _om.ObjectivesMaximizerMixin
_POE = _pe.ProblemObjectivesEvaluations
_Location = _loc.Location

_UP = {
    "mtcu_evaluate": _MTCU.evaluate,
    "ah_evaluate": _AH.evaluate,
    "uk_localized": _UK.localized,
    "objective_scores_sum": _OM.objective_scores_sum,
}
_ORIG = {  # the code the replacements reproduce or rely on, by feature
    "codons": (_MTCU.evaluate, _MTCU.codon_usage_matching_stats, _MTCU.compare_frequencies,
               _bc.BaseCodonOptimizationClass.get_codons, _bc.BaseCodonOptimizationClass.codons_indices_to_locations,
               _io.group_nearby_indices),
    "scores": (_OM.objective_scores_sum, _OM.objectives_evaluations, _POE.from_problem, _se.SpecEvaluations.scores_sum),
    "hairpins": (_AH.evaluate, _io.group_nearby_segments),
    "kmers": (_UK.localized, _UK.get_kmer_extractor, _uk.get_kmer_extractor,
              _uk.get_kmer_extractor_cached.__wrapped__),
}
_LIVE = {  # where those functions are looked up at run time
    "codons": lambda: (_UP["mtcu_evaluate"], _MTCU.codon_usage_matching_stats, _MTCU.compare_frequencies,
                       _MTCU.get_codons, _MTCU.codons_indices_to_locations, _bc.group_nearby_indices),
    "scores": lambda: (_UP["objective_scores_sum"], _OM.objectives_evaluations, _POE.from_problem, _POE.scores_sum),
    "hairpins": lambda: (_UP["ah_evaluate"], _ah.group_nearby_segments),
    "kmers": lambda: (_UP["uk_localized"], _UK.get_kmer_extractor, _uk.get_kmer_extractor,
                      getattr(_uk.get_kmer_extractor_cached, "__wrapped__", None)),
}
_MTCU_NAMES = frozenset(("evaluate", "codon_usage_matching_stats", "compare_frequencies", "get_codons",
                         "codons_indices_to_locations"))
_UK_NAMES = frozenset(("localized", "get_kmer_extractor"))
_BIG = 1 << 52


_SKIP_FIELDS = ("type_comment", "type_params", "kind")


def _canon(node):
    """Canonical text of an AST, the same for any formatting and on Python 3.10 – 3.14."""
    if isinstance(node, _ast.AST):
        parts = [type(node).__name__]
        for field in node._fields:
            value = getattr(node, field, None)
            if field in _SKIP_FIELDS or value is None or (isinstance(value, list) and not value):
                continue
            parts.append(field + "=" + _canon(value))
        return "(" + " ".join(parts) + ")"
    if isinstance(node, list):
        return "[" + ",".join(_canon(x) for x in node) + "]"
    return repr(node)


def _fingerprint(fn):
    """SHA-256 of a function's syntax tree without its docstring (formatting and comments ignored)."""
    node = _ast.parse(_textwrap.dedent(_inspect.getsource(fn))).body[0]
    body = node.body
    if body and isinstance(body[0], _ast.Expr) and isinstance(body[0].value, _ast.Constant) \
            and isinstance(body[0].value.value, str):
        node.body = body[1:]
    return _hashlib.sha256(_canon(node).encode()).hexdigest()


def _feature_fingerprint(fns):
    return _hashlib.sha256(" ".join(_fingerprint(f) for f in fns).encode()).hexdigest()[:16]


# Fingerprints of the upstream code each feature reproduces; the same in DNA Chisel 3.2.12 – 3.2.16.
KNOWN_SOURCES = {
    "codons": {"134f6185fe9cfdf6"},
    "scores": {"4496b6dae20791ec"},
    "hairpins": {"29d4fee086f0be7e"},
    "kmers": {"08279027b160055a"},
}

_STATE = {}


def _source_ok(feature):
    try:
        return _feature_fingerprint(_ORIG[feature]) in KNOWN_SOURCES[feature]
    except (OSError, TypeError, SyntaxError, IndexError):
        return False


def enabled(feature=None):
    """True if the upstream code is a checked version and the self-test passed (computed once).

    ``feature`` is one of ``"codons"``, ``"scores"``, ``"hairpins"``, ``"kmers"``; without it,
    whether all of them are enabled.
    """
    if feature is None:
        return all(enabled(f) for f in _ORIG)
    if feature not in _STATE:
        _STATE[feature] = False  # while the self-test runs, upstream code is used
        _STATE[feature] = _source_ok(feature) and _SELFTEST[feature]()
    return _STATE[feature]


def _live(feature):
    return all(a is b for a, b in zip(_LIVE[feature](), _ORIG[feature]))


# --- MatchTargetCodonUsage -------------------------------------------------------------------

def _mtcu_stats(spec, problem, want_locations, check=True):
    """``(score, number of locations, (starts, ends))`` from Rust, or ``None`` for upstream."""
    if type(spec) is not _MTCU or not _MTCU_NAMES.isdisjoint(vars(spec)):
        return None
    loc, spread = spec.location, spec.localization_group_spread
    if type(loc) is not _Location or type(spread) is not int or not -_BIG < spread < _BIG:
        return None
    start, end = loc.start, loc.end
    if type(start) is not int or type(end) is not int:
        return None
    if check and not (_live("codons") and enabled("codons")):
        return None
    sub = loc.extract_sequence(problem.sequence)
    if type(sub) is not str:
        return None
    return _rs.match_codon_usage(sub, spec.codons_translations, spec.codon_usage_table, loc.strand == -1,
                                 start, end, spread, want_locations)


def _locations(spec, lo, hi):
    location = _bc.Location
    if spec.location.strand == -1:
        return [location(a, b, strand=-1) for a, b in zip(lo, hi)]
    return [location(a, b) for a, b in zip(lo, hi)]


def _mtcu_evaluate(self, problem, check=True):
    r = _mtcu_stats(self, problem, True, check)
    if r is None:
        return _UP["mtcu_evaluate"](self, problem)
    score, _, (lo, hi) = r
    locations = _locations(self, lo, hi)
    _mt.np.random.shuffle(locations)
    return _mt.SpecEvaluation(
        self,
        problem,
        score=score,
        locations=locations,
        message="Codon opt. on window %s scored %.02E" % (self.location, score),
    )


def match_codon_usage_evaluate(self, problem):
    """``MatchTargetCodonUsage.evaluate``."""
    return _mtcu_evaluate(self, problem)


def _scores_sum(self, check=True):
    evaluated = []
    for spec in self.objectives:
        if type(spec) is _MTCU and type(spec).evaluate in _MTCU_EVALUATES:
            r = _mtcu_stats(spec, self, False, check)
            if r is not None:
                score, n, _ = r
                _mt.np.random.shuffle([None] * n)  # upstream shuffles its n locations here
                evaluated.append((spec, score))
                continue
        ev = spec.evaluate(self)
        evaluated.append((ev.specification, ev.score))
    return sum([spec.boost * score for spec, score in evaluated])


def objective_scores_sum(self):
    """``DnaOptimizationProblem.objective_scores_sum``."""
    if (type(self).objectives_evaluations is not _OM.objectives_evaluations or "objectives_evaluations" in vars(self)
            or not (_live("scores") and enabled("scores"))):
        return _UP["objective_scores_sum"](self)
    return _scores_sum(self)


_MTCU_EVALUATES = (match_codon_usage_evaluate, _UP["mtcu_evaluate"])


# --- AvoidHairpins ---------------------------------------------------------------------------

def _hairpins_evaluate(self, problem, check=True):
    stem, window = self.stem_size, self.hairpin_window
    if (type(self) is not _AH or "evaluate" in vars(self) or type(stem) is not int or type(window) is not int
            or not -_BIG < stem < _BIG or not -_BIG < window < _BIG
            or (check and not (_live("hairpins") and enabled("hairpins")))):
        return _UP["ah_evaluate"](self, problem)
    sequence = self.location.extract_sequence(problem.sequence)
    reverse = _ah.reverse_complement(sequence) if type(sequence) is str else None
    r = _rs.hairpins(sequence, reverse, stem, window, 10) if type(reverse) is str else None
    if r is None:
        return _UP["ah_evaluate"](self, problem)
    n, groups = r
    locations = sorted([_ah.Location(a, b) for a, b in groups])
    return _ah.SpecEvaluation(self, problem, -n, locations=locations)


def hairpins_evaluate(self, problem):
    """``AvoidHairpins.evaluate``."""
    return _hairpins_evaluate(self, problem)


# --- UniquifyAllKmers ------------------------------------------------------------------------

_REV = [None, None]  # the last (sequence, reverse complement)


def _reverse(seq):
    if _REV[0] is not seq:
        _REV[1] = _uk.reverse_complement(seq)
        _REV[0] = seq
    return _REV[1]


def _kmers_localized(self, location, problem=None, with_righthand=True, check=True):
    k, rc = self.k, self.include_reverse_complement
    if (type(self) is not _UK or not _UK_NAMES.isdisjoint(vars(self)) or type(k) is not int or not -_BIG < k < _BIG
            or type(rc) is not bool or (check and not (_live("kmers") and enabled("kmers")))):
        return _UP["uk_localized"](self, location, problem, with_righthand)
    if location.overlap_region(self.reference) is None:
        return None
    if problem is None:
        return self
    sequence = problem.sequence
    extract_kmer = self.get_kmer_extractor(sequence)
    fast = type(sequence) is str and sequence.isascii()
    rev = _reverse(sequence) if fast and rc else None
    if rc and type(rev) is not str:
        fast = False
    k = self.k
    reference = location.extended(k - 1, right=with_righthand)
    changing_kmers_zone = reference.overlap_region(self.reference)
    changing_kmer_indices = set(changing_kmers_zone.indices[: -k + 1])
    localization_data = {}
    for loc, label in [
        (self.location, "location"),
        (self.reference, "extended"),
    ]:
        kmer_indices = set(loc.indices[: -self.k])
        fixed_kmer_indices = kmer_indices.difference(changing_kmer_indices)
        fixed_kmers = _rs.kmer_set(sequence, rev, k, fixed_kmer_indices) if fast else None
        if fixed_kmers is None:
            fixed_kmers = set([extract_kmer(i) for i in fixed_kmer_indices])
        changing_inds = kmer_indices.intersection(changing_kmer_indices)
        localization_data[label] = {
            "fixed_kmers": fixed_kmers,
            "changing_indices": changing_inds,
        }
    localization_data["extended"]["changing_indices"].difference_update(
        localization_data["location"]["changing_indices"]
    )
    return self.copy_with_changes(
        localization_data=localization_data, location=changing_kmers_zone
    )


def kmers_localized(self, location, problem=None, with_righthand=True):
    """``UniquifyAllKmers.localized``, with the fixed k-mer sets built in Rust."""
    return _kmers_localized(self, location, problem, with_righthand)


# --- self-tests ------------------------------------------------------------------------------

def _rand_dna(rng, n, alphabet="ACGT"):
    return "".join(rng.choice(list(alphabet), n))


def _loc_key(x):
    return type(x.start), x.start, type(x.end), x.end, x.strand


def _same_evaluation(a, b):
    return (type(a.score) is type(b.score) and repr(a.score) == repr(b.score) and a.message == b.message
            and a.specification is b.specification and a.problem is b.problem
            and list(map(_loc_key, a.locations)) == list(map(_loc_key, b.locations)))


class _Problem:
    def __init__(self, sequence):
        self.sequence = sequence


_TABLE = {"K": {"AAA": 0.74, "AAG": 0.26}, "M": {"ATG": 1.0}, "*": {"TAA": 0.61, "TAG": 0.09, "TGA": 0.3},
          "L": {"CTG": 0.47, "TTA": 0.14, "TTG": 0.13, "CTT": 0.12, "CTC": 0.1, "CTA": 0.04}, "W": {"TGG": 1}}


def _with_state(fn):
    """``fn()`` and the legacy NumPy random state after it, leaving the state unchanged."""
    state = _mt.np.random.get_state()
    try:
        return fn(), repr(_mt.np.random.get_state())
    finally:
        _mt.np.random.set_state(state)


def _selftest_codons():
    rng = _np.random.default_rng(20261127)
    codons = [c for d in _TABLE.values() for c in d]
    for strand in (0, 1, -1):
        for n in (0, 1, 7, 200):
            fwd = "".join(rng.choice(codons, n))
            seq = _ah.reverse_complement(fwd) if strand == -1 else fwd
            spec = _MTCU(codon_usage_table=_TABLE, location=_Location(0, 3 * n, strand))
            problem = _Problem(seq)
            want, s1 = _with_state(lambda: _UP["mtcu_evaluate"](spec, problem))
            got, s2 = _with_state(lambda: _mtcu_evaluate(spec, problem, check=False))
            if s1 != s2 or not _same_evaluation(want, got):
                return False
    spec = _MTCU(codon_usage_table=_TABLE, location=_Location(0, 6))
    return _mtcu_stats(spec, _Problem("AAANNN"), False, check=False) is None


def _selftest_scores():
    import dnachisel as _dc

    rng = _np.random.default_rng(112720)
    codons = [c for d in _TABLE.values() for c in d]
    seq = ("".join(rng.choice(codons, 10)) + _ah.reverse_complement("".join(rng.choice(codons, 70)))
           + "".join(rng.choice(codons, 40)))
    objectives = [_MTCU(codon_usage_table=_TABLE, location=(0, 30), boost=0.5),
                  _dc.EnforceGCContent(mini=0.4, maxi=0.6, window=30),
                  _MTCU(codon_usage_table=_TABLE, location=(30, 240, -1), boost=2),
                  _MTCU(codon_usage_table=_TABLE, location=(240, 360))]
    problem = _dc.DnaOptimizationProblem(sequence=seq, objectives=objectives, logger=None)
    want, s1 = _with_state(lambda: _UP["objective_scores_sum"](problem))
    got, s2 = _with_state(lambda: _scores_sum(problem, check=False))
    return s1 == s2 and type(want) is type(got) and repr(want) == repr(got)


def _selftest_hairpins():
    rng = _np.random.default_rng(1127)
    for n, stem, window in ((0, 20, 200), (30, 5, 12), (400, 6, 40), (400, 4, 3), (300, 0, 10), (300, 8, -5)):
        half = _rand_dna(rng, n // 2)
        seq = half + _rand_dna(rng, n % 13) + _ah.reverse_complement(half)[: n - n // 2]
        spec = _AH(stem_size=stem, hairpin_window=window, location=_Location(0, len(seq)))
        problem = _Problem(seq)
        if not _same_evaluation(_UP["ah_evaluate"](spec, problem), _hairpins_evaluate(spec, problem, check=False)):
            return False
    return True


def _selftest_kmers():
    rng = _np.random.default_rng(271127)
    seq = _rand_dna(rng, 300, "ACGTAAAAC")
    problem = _Problem(seq)
    for k, rc in ((5, True), (8, False), (1, True)):
        spec = _UK(k, include_reverse_complement=rc).initialized_on_problem(problem, None)
        for window in (_Location(0, 20), _Location(100, 130), _Location(280, 300)):
            want = _UP["uk_localized"](spec, window, problem)
            got = _kmers_localized(spec, window, problem, check=False)
            a, b = want.localization_data, got.localization_data
            for label in ("location", "extended"):
                for key in ("fixed_kmers", "changing_indices"):
                    if list(a[label][key]) != list(b[label][key]):
                        return False
            if want.location != got.location or vars(want).keys() != vars(got).keys():
                return False
    return True


_SELFTEST = {"codons": _selftest_codons, "scores": _selftest_scores, "hairpins": _selftest_hairpins,
             "kmers": _selftest_kmers}


def install():
    _MTCU.evaluate = match_codon_usage_evaluate
    _AH.evaluate = hairpins_evaluate
    _UK.localized = kmers_localized
    _OM.objective_scores_sum = objective_scores_sum


def uninstall():
    _MTCU.evaluate = _UP["mtcu_evaluate"]
    _AH.evaluate = _UP["ah_evaluate"]
    _UK.localized = _UP["uk_localized"]
    _OM.objective_scores_sum = _UP["objective_scores_sum"]

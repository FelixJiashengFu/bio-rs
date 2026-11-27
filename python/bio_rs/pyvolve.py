"""Fast site loop for Pyvolve's ``Evolver`` (tested with Pyvolve 1.1).

With the default ``algorithm=0``, Pyvolve evolves every site on every branch with
``deepcopy(site)`` and ``_generate_prob_from_unif``, which calls ``np.sum`` on the
transition-matrix row and then ``rng.uniform(0, 1)``. That loop is ~95 % of a simulation.
``_evolve_branch`` here runs it in Rust: the new ``Site`` objects are built the way
``deepcopy`` builds them, the uniform draws come from your ``Evolver``'s own NumPy
``Generator`` with NumPy's algorithm, and the states are picked with the same running sum,
so the alignments, the substitution counts and the generator state afterwards are
identical. Matrix exponentiation and substitution counting are still Pyvolve's code.

Sites Rust cannot copy exactly (for example an ``int_seq`` that is a NumPy integer) and
matrix rows that fail Pyvolve's ``sum == 1`` check go through Pyvolve's own per-site code at
the same point of the loop, so errors are Pyvolve's too. Zero-length branches, the
Gillespie ``algorithm=1``, subclasses of ``Site`` and changed Pyvolve methods are left to
Pyvolve.

``install()`` / ``uninstall()`` patch ``pyvolve.evolver.Evolver._evolve_branch``.
"""
import copy as _copy
import copyreg as _copyreg

import numpy as np
from pyvolve import evolver as _E

from bio_rs import _nprandom
from bio_rs._core import pyvolve as _rs

__all__ = ["install", "uninstall"]

_UP = {"_evolve_branch": _E.Evolver._evolve_branch}
_GEN = _E.Evolver._generate_prob_from_unif
_SITE = (_E.Site, dict(vars(_E.Site)))
_SITE_KEYS = {"__module__", "__qualname__", "__doc__", "__init__", "__dict__", "__weakref__",
              "__firstlineno__", "__static_attributes__",
              "__slotnames__"}  # cached by copyreg on the first deepcopy


def _site_pristine():
    cls, d = _SITE
    return (_E.Site is cls and all(vars(cls).get(k) is v for k, v in d.items()) and set(vars(cls)) <= _SITE_KEYS
            and vars(cls).get("__slotnames__", []) == []
            and cls.__bases__ == (object,) and type(cls) is type and cls.__new__ is object.__new__
            and cls.__reduce_ex__ is object.__reduce_ex__ and cls.__reduce__ is object.__reduce__
            and cls.__getstate__ is object.__getstate__ and not hasattr(cls, "__setstate__")
            and not hasattr(cls, "__deepcopy__") and cls not in _copy._deepcopy_dispatch
            and cls not in _copyreg.dispatch_table and _E.deepcopy is _copy.deepcopy)


def _fast(self):
    return (self.algorithm == 0 and type(self)._generate_prob_from_unif is _GEN
            and "_generate_prob_from_unif" not in vars(self) and _nprandom.supported(self.rng)
            and _site_pristine() and _E.np is np)


def _row_ok(P):
    """``[abs(np.sum(P[k]) - 1.) < ZERO for k ...]``, the check ``_generate_prob_from_unif``
    makes on every site. Row sums are taken all at once; only rows within rounding distance
    of the threshold are summed again one by one with ``np.sum``, so the answer is exact."""
    ZERO = _E.ZERO
    with np.errstate(all="ignore"):
        d = np.abs(P.sum(axis=1) - 1.)
        # two summation orders of n terms differ by at most (n - 1) * eps * sum(|x|)
        bound = 4.0 * P.shape[1] * np.finfo(np.float64).eps * (np.abs(P).sum(axis=1) + 1.)
        sure = np.abs(d - ZERO) > bound  # False for NaN
    return [bool(dk < ZERO) if sk else bool(abs(np.sum(P[k]) - 1.) < ZERO)
            for k, (dk, sk) in enumerate(zip(d.tolist(), sure.tolist()))]


def _evolve_sites(self, part_parent_seq, P_matrix, count, part_new_seq):
    """``for j in range(count)`` of Pyvolve's ``algorithm == 0`` branch loop."""
    if type(P_matrix) is not np.ndarray or P_matrix.dtype != np.float64 or P_matrix.ndim != 2 \
            or P_matrix.shape[1] == 0 or type(part_parent_seq) is not list:
        j = 0
    else:
        row_ok = _row_ok(P_matrix)
        bg = self.rng.bit_generator
        j = 0
        while True:
            with bg.lock:
                j, overran = _rs.evolve_sites(bg.capsule, _E.Site, part_parent_seq, j, count, P_matrix, row_ok,
                                              part_new_seq)
            if overran:
                n = P_matrix.shape[1]
                raise IndexError(f"index {n} is out of bounds for axis 0 with size {n}")
            if j >= count:
                return
            # Pyvolve's own code for a site Rust left alone, then back to Rust
            new_site = _E.deepcopy(part_parent_seq[j])
            new_site.int_seq = self._generate_prob_from_unif(P_matrix[new_site.int_seq])
            part_new_seq.append(new_site)
            j += 1
    for j in range(j, count):
        new_site = _E.deepcopy(part_parent_seq[j])
        new_site.int_seq = self._generate_prob_from_unif(P_matrix[new_site.int_seq])
        part_new_seq.append(new_site)


def _evolve_branch(self, current_node, parent_node):
    """Drop-in for ``pyvolve.evolver.Evolver._evolve_branch`` (identical result)."""
    if not _fast(self) or current_node.branch_length <= _E.ZERO:
        return _UP["_evolve_branch"](self, current_node, parent_node)
    # from here on, Pyvolve's ``_evolve_branch`` for a branch longer than ZERO
    self._check_parent_branch(parent_node, current_node)
    branch_length = self.scale_tree * float(current_node.branch_length)
    new_seq = []
    for p in range(len(self.partitions)):
        part = self.partitions[p]
        current_model = self._obtain_model(part, current_node.model_flag)
        index = 0
        part_new_seq = []
        for i in range(current_model.num_classes()):
            Q_matrix = None
            if current_model.is_hetcodon_model():
                Q_matrix = current_model.matrix[i]
            else:
                Q_matrix = current_model.matrix * current_model.rate_factors[i]
            assert (Q_matrix is not None), "\n\nCouldn't retrieve instantaneous rate matrix."
            part_parent_seq = parent_node.seq[p][index: index + part.size[i]]
            P_matrix = self._exponentiate_matrix(Q_matrix, branch_length)
            count = len(range(part.size[i]))
            _evolve_sites(self, part_parent_seq, P_matrix, count, part_new_seq)
            index += count
            self._count_substitutions_branch(part_parent_seq, part_new_seq, current_node.name)
        new_seq.append(part_new_seq)
    return new_seq


def install():
    _E.Evolver._evolve_branch = _evolve_branch


def uninstall():
    _E.Evolver._evolve_branch = _UP["_evolve_branch"]

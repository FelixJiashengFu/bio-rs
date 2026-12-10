"""Linear-time atomium neighbour search (atomium 1.0.11).

``AtomStructure.atoms_in_sphere`` is behind ``Atom.nearby_atoms``, ``nearby_hets``,
``nearby_chains`` and every other "what is near this" question. In atomium 1.0.11 it makes N
copies of the query point, calls ``scipy.spatial.distance.cdist`` on two N x 3 arrays and keeps
row 0 of the N x N result. The matrix costs 8 N^2 bytes and N^2 distance evaluations for N
numbers that are needed: a model of 41,520 atoms asks for 12.8 GiB per call (a ``MemoryError``
unless that much memory is free) and one of 4,152 atoms takes 74 ms per call, where atomium 1.0.10 and earlier compared
atom by atom.

This replacement selects the candidate atoms the same way (the optimised distance grid when
``optimise_distances`` has been called, ``self.atoms(...)`` otherwise), then calls ``cdist`` with
the single query point, so each distance is the same pairwise evaluation as in upstream's row 0
and the same atoms come back. An empty candidate set keeps upstream's distance error without
repeating the query. Unusual query point types and unchecked upstream implementations use
upstream's code. A self-test against upstream on a small synthetic structure runs on first use.

``install()`` / ``uninstall()`` patch ``atomium.structures.AtomStructure`` in place. Pure Python:
the cost was an algorithmic slip, not the interpreter.
"""
import math as _math

import numpy as _np
from atomium import structures as _st
from scipy.spatial.distance import cdist as _cdist

from bio_rs import _fingerprint as _fp

__all__ = ["install", "uninstall", "enabled", "atoms_in_sphere"]

_UP = _st.AtomStructure.atoms_in_sphere
_LOCATION = _st.Atom.location.fget  # tuple(self._location): read directly below, so it is fingerprinted too

# Fingerprint of the upstream code this module reproduces.
KNOWN_SOURCES = {
    "06f4b3f57fdeb4d5",  # atomium 1.0.11 (1.0.2 - 1.0.10 compare atom by atom, 0.12.2 - 1.0.1 differently)
}

_STATE = {}
_POINT_TYPES = frozenset((int, float, bool, *(_np.dtype(code).type
                                          for code in _np.typecodes["AllInteger"] + _np.typecodes["Float"])))


def _source_ok():
    try:
        return _fp.combined([_UP, _LOCATION]) in KNOWN_SOURCES
    except (OSError, TypeError, SyntaxError, IndexError):
        return False


def enabled():
    """True if atomium's ``atoms_in_sphere`` is a checked version and the self-test passed."""
    if "ok" not in _STATE:
        _STATE["ok"] = False  # until the self-test has passed, upstream code is used
        _STATE["ok"] = _source_ok() and _selftest()
    return _STATE["ok"]


def _plain_point(location):
    """``location`` as a (1, 3) array if it is three ordinary numbers, else ``None``."""
    if type(location) is _np.ndarray:
        point = location
    elif type(location) in (tuple, list) and len(location) == 3 and all(type(x) in _POINT_TYPES for x in location):
        point = _np.asarray(location)
    else:
        return None
    if point.shape != (3,) or point.dtype.kind not in "iuf":
        return None
    return point.reshape(1, 3)


def _fast(self, location, radius, *args, **kwargs):
    point = _plain_point(location)
    if point is None:
        return _UP(self, location, radius, *args, **kwargs)
    # The candidate selection is upstream's, line for line.
    if "_internal_grid" in self.__dict__ and self._internal_grid:
        r, atoms = _math.ceil(radius / 10), set()
        x, y, z = [int(_math.floor(n / 10)) * 10 for n in location]
        x_range, y_range, z_range = [
         [(val - (n * 10)) for n in range(1, r + 1)][::-1] + [val] + [
          (val + n * 10) for n in range(1, r + 1)
         ] for val in (x, y, z)
        ]
        for x in x_range:
            for y in y_range:
                for z in z_range:
                    atoms = atoms.union(self._internal_grid[x][y][z])
        atoms = _st.StructureSet(*atoms)
        atoms = _st.query(lambda self: atoms)(self, *args, **kwargs)
    else:
        atoms = self.atoms(*args, **kwargs)
    if len(atoms) == 0:
        point = point[:0]  # Keep upstream's empty-array error without querying again.
    if _st.Atom.location.fget is _LOCATION and all(type(a) is _st.Atom for a in atoms):
        Y = _np.array([a._location for a in atoms])  # the same numbers as a.location, without the tuples
    else:
        Y = _np.array([a.location for a in atoms])
    distances = _cdist(point, Y)[0]
    return {a for index, a in enumerate(atoms) if distances[index] <= radius}


def atoms_in_sphere(self, location, radius, *args, **kwargs):
    """Drop-in for ``AtomStructure.atoms_in_sphere``: all atoms within ``radius`` of ``location``."""
    if not enabled():
        return _UP(self, location, radius, *args, **kwargs)
    return _fast(self, location, radius, *args, **kwargs)


atoms_in_sphere.__doc__ = _UP.__doc__


def _selftest():
    """Compare with upstream on a small synthetic structure, with and without the distance grid."""
    try:
        import random
        import atomium

        rng = random.Random(20261127)
        lines = []
        serial = 0
        for chain, res_count in (("A", 14), ("B", 9)):
            for res in range(1, res_count + 1):
                for name, element in (("N", "N"), ("CA", "C"), ("C", "C"), ("O", "O")):
                    serial += 1
                    lines.append("ATOM  %5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00           %s" % (
                        serial, name, "ALA", chain, res,
                        rng.uniform(0, 30), rng.uniform(0, 30), rng.uniform(0, 30), element))
            lines.append("TER")
        model = atomium.utilities.parse_string("\n".join(lines) + "\nEND\n", "selftest.pdb").model
        atoms = sorted(model.atoms(), key=lambda a: a.id)
        for grid in (False, True):
            if grid:
                model.optimise_distances()
            for centre in (atoms[0].location, (15.0, 15, 15.0), [4.5, 7.5, 1.0], _np.array([0.0, 0.0, 0.0])):
                for radius in (0, 3.7, 8, 12.5, 100):
                    for kwargs in ({}, {"element": "C"}, {"name": "CA"}):
                        want = _UP(model, centre, radius, **kwargs)
                        got = _fast(model, centre, radius, **kwargs)
                        if {a.id for a in want} != {a.id for a in got}:
                            return False
            for atom in atoms[:6]:
                if {a.id for a in atom.nearby_atoms(6)} != {a.id for a in _fast_nearby(atom, 6)}:
                    return False
        return True
    except Exception:
        return False


def _fast_nearby(atom, cutoff):
    found = _fast(atom.model, atom.location, cutoff)
    found.discard(atom)
    return found


def install():
    _st.AtomStructure.atoms_in_sphere = atoms_in_sphere


def uninstall():
    _st.AtomStructure.atoms_in_sphere = _UP

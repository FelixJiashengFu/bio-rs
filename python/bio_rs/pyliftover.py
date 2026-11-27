"""Fast coordinate lookups for ``pyliftover`` (tested with 0.4.1).

pyliftover answers each ``convert_coordinate`` call by walking a pure-Python
interval tree (about 3 µs per query). bio-rs rebuilds the same tree in Rust,
with the same split points, insertion order and stable sorts, so every query
returns the same hits in the same order as upstream.

* ``install()`` / ``uninstall()`` — after ``install()``, every
  ``pyliftover.LiftOver`` answers ``convert_coordinate`` from the Rust index.
  Inputs outside the fast path (non-``str`` chromosome names, non-``int``
  positions such as NumPy integers, coordinates of 2**53 or more) go to the
  original method, so results and exceptions are unchanged.
* ``LiftOver`` — a subclass of ``pyliftover.LiftOver`` with the fast method
  plus two batch methods:
  ``convert_coordinates(chroms, positions, strand="+")`` (list of results,
  identical to calling ``convert_coordinate`` in a loop) and
  ``lift_array(chrom, positions, strand="+")`` (NumPy arrays of the best hit).
"""
import numpy as np
import pyliftover as _pl
from pyliftover import liftover as _lo

from ._core import pyliftover as _rs

__all__ = ["LiftOver", "index_for", "install", "uninstall"]

_UP = {"convert_coordinate": _lo.LiftOver.convert_coordinate}


def index_for(lo):
    """Return (building it on first use) the Rust index of a ``LiftOver`` object."""
    idx = lo.__dict__.get("_bio_rs_index")
    if idx is None:
        idx = _rs.ChainIndex(lo.chain_file.chains)
        lo.__dict__["_bio_rs_index"] = idx
    return idx


def _fast(self, chromosome, position, strand="+"):
    if type(position) is int and -(1 << 53) < position < (1 << 53):
        if type(chromosome) is bytes:
            try:
                chromosome = chromosome.decode("ascii")
            except UnicodeDecodeError:
                return _UP["convert_coordinate"](self, chromosome, position, strand)
        if type(chromosome) is str:
            try:
                idx = index_for(self)
            except Exception:
                return _UP["convert_coordinate"](self, chromosome, position, strand)
            return idx.convert_coordinate(chromosome, position, strand == "+")
    return _UP["convert_coordinate"](self, chromosome, position, strand)


def _as_positions(positions):
    a = np.asarray(positions)
    if a.dtype.kind not in "iub":
        raise TypeError("positions must be integers")
    return np.ascontiguousarray(a.astype(np.int64, copy=False).ravel())


class LiftOver(_lo.LiftOver):
    """``pyliftover.LiftOver`` with a Rust-backed index."""

    convert_coordinate = _fast

    def convert_coordinates(self, chroms, positions, strand="+"):
        """``[self.convert_coordinate(c, p, strand) for c, p in zip(chroms, positions)]``.

        ``chroms`` may be one ``str`` used for every position. Positions are
        returned as Python ``int`` whatever their input dtype.
        """
        if not isinstance(chroms, str):
            chroms = [c.decode("ascii") if type(c) is bytes else c for c in chroms]
            if not all(type(c) is str for c in chroms):
                raise TypeError("chromosome names must be str or bytes")
        return index_for(self).convert_coordinates(chroms, _as_positions(positions), strand == "+")

    def lift_array(self, chrom, positions, strand="+"):
        """Best (highest-score) hit for each position on one source chromosome.

        Returns a dict of NumPy arrays: ``chrom`` (target chromosome name, or
        ``None`` where there is no hit), ``pos``, ``strand`` ('+'/'-'), ``score``
        and ``n_hits`` (how many chains cover the position).
        """
        chains = self.chain_file.chains
        ci, pos, minus, nhit = index_for(self).lift_array(chrom, _as_positions(positions), strand == "+")
        names = np.array([c.target_name for c in chains] + [None], dtype=object)
        scores = np.array([c.score for c in chains] + [0], dtype=np.int64)
        return {"chrom": names[ci], "pos": pos, "strand": np.where(minus, "-", "+"),
                "score": scores[ci], "n_hits": nhit}


def install():
    """Patch ``pyliftover.LiftOver.convert_coordinate`` with the Rust lookup."""
    _lo.LiftOver.convert_coordinate = _fast
    _pl.LiftOver.convert_coordinate = _fast


def uninstall():
    _lo.LiftOver.convert_coordinate = _UP["convert_coordinate"]

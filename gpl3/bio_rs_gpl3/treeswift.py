# SPDX-License-Identifier: GPL-3.0-only
# Adapter for TreeSwift 1.1 (© Niema Moshiri), which is GPL-3.0-or-later.
"""Fast leaf distance matrices for ``treeswift`` (tested with 1.1.51).

``Tree.distance_matrix()`` returns a dict of dicts with every pair of leaves; TreeSwift
fills it with four nested Python loops. ``distance_matrix`` here produces the same dict
(same keys, same insertion order, same float sums, the same ``d`` object in ``M[u][v]``
and ``M[v][u]``) from Rust; ``distance_matrix_array`` returns a NumPy matrix instead,
which is what most callers convert the dict into anyway.

``install()`` / ``uninstall()`` patch ``treeswift.Tree.distance_matrix``. Custom tree or
node subclasses, non-boolean ``leaf_labels`` arguments, trees with
edge lengths that are not ``float`` or ``None`` (for example ints set by hand), leaf
labels that are not ``str`` or ``None`` when ``leaf_labels=True``, or a node reachable
twice go to the original method, so results and errors are unchanged.
"""
import numpy as np
import treeswift as _ts

from bio_rs._core import trees as _rs

__all__ = ["distance_matrix", "distance_matrix_array", "install", "uninstall"]

_UP = {"distance_matrix": _ts.Tree.distance_matrix}


def _flatten(tree, standard_nodes_only=False):
    order = list(tree.traverse_postorder())
    idx = {id(n): k for k, n in enumerate(order)}
    if len(idx) != len(order):
        return None
    children, edge = [], []
    last = len(order) - 1
    for k, n in enumerate(order):
        if standard_nodes_only and type(n) is not _ts.Node:
            return None
        children.append([idx[id(c)] for c in n.children])
        e = n.edge_length
        if k != last and e is not None and type(e) is not float:
            return None
        edge.append(e if k != last and e is not None else None)
    return order, children, edge


def distance_matrix(self, leaf_labels=False):
    """Drop-in for ``treeswift.Tree.distance_matrix`` (identical result)."""
    if type(self) is not _ts.Tree or type(leaf_labels) is not bool:
        return _UP["distance_matrix"](self, leaf_labels)
    flat = _flatten(self, standard_nodes_only=True)
    if flat is None:
        return _UP["distance_matrix"](self, leaf_labels)
    order, children, edge = flat
    if leaf_labels:
        keys = [n.label for n in order]
        leaf_keys = [k for k, ch in zip(keys, children) if not ch]
        if any(k is not None and type(k) is not str for k in leaf_keys):
            return _UP["distance_matrix"](self, leaf_labels)
        distinct = len(set(leaf_keys)) == len(leaf_keys)
    else:
        keys, distinct = order, True
    return _rs.pair_dict(children, edge, keys, distinct)


def distance_matrix_array(tree):
    """Leaf distance matrix as ``(leaves, D)``, with ``D[i, j]`` equal to
    ``tree.distance_matrix()[leaves[i]][leaves[j]]`` (and ``0.0`` on the diagonal).
    ``leaves`` are the leaf ``Node`` objects in postorder."""
    flat = _flatten(tree)
    if flat is None:
        raise ValueError("edge lengths must be float or None and every node reachable once")
    order, children, edge = flat
    leaves, mat = _rs.pair_matrix(children, edge)
    return [order[i] for i in leaves], mat


def install():
    _ts.Tree.distance_matrix = distance_matrix


def uninstall():
    _ts.Tree.distance_matrix = _UP["distance_matrix"]

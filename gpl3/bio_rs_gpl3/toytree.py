# SPDX-License-Identifier: GPL-3.0-only
# Adapter for toytree 3 (© Deren Eaton / eaton-lab). toytree's package metadata says
# GPLv3 while its LICENSE.txt is BSD-3-Clause; this file follows the stricter of the two.
"""Linear-time ``ToyTree._update`` for ``toytree`` (tested with 3.0.11).

``ToyTree._update`` runs after every parse and every topology change. It keeps node
depths in a dict keyed by ``Node``, and ``Node.__hash__`` is ``hash(repr(node))``. Before
``_update`` has numbered the nodes, every unnamed internal node has the same repr
(``<Node()>``), so all of them land in one hash bucket and the dict degrades to a list:
reading a 20,000-tip tree spends a minute in ``_update`` alone.

This replacement keys the same dict by ``id(node)``. Because ``Node`` compares by
identity, that is the same mapping with the same insertion order, so every height,
x coordinate, index and ``max`` is computed in the same order with the same floats.
No Rust is needed: the fix is the key, not the language.

``install()`` / ``uninstall()`` patch ``toytree.ToyTree._update``. If ``Node`` ever
defines its own ``__eq__`` (so two distinct nodes could be equal keys), ``install()``
refuses to patch.
"""
from toytree.core.node import Node as _Node
from toytree.core.tree import ToyTree as _ToyTree

__all__ = ["install", "uninstall"]

_UP = {"_update": _ToyTree._update}


def _update(self) -> None:
    root = self.treenode
    if type(root) is not _Node or _Node.__eq__ is not object.__eq__:
        return _UP["_update"](self)
    depths = {id(root): 0.}
    queue = list(root._children)
    if queue:
        inner_stack = [root]
        outer_stack = []
    else:
        inner_stack = []
        outer_stack = [root]
    while queue:
        node = queue.pop()
        if type(node) is not _Node:
            return _UP["_update"](self)
        try:
            depths[id(node)] = depths[id(node._up)] + node._dist
        except KeyError:
            return _UP["_update"](self)
        if node.is_leaf():
            outer_stack.append(node)
        else:
            inner_stack.append(node)
        queue.extend(node._children)
    max_depth = max(depths.values())
    idx = 0
    self._idx_dict.clear()
    while outer_stack:
        node = outer_stack.pop()
        node._height = max_depth - depths[id(node)]
        node._x = idx
        node._idx = idx
        self._idx_dict[idx] = node
        idx += 1
    self.ntips = idx
    while inner_stack:
        node = inner_stack.pop()
        node._height = max_depth - depths[id(node)]
        node._x = sum(i._x for i in node._children) / len(node._children)
        node._idx = idx
        self._idx_dict[idx] = node
        idx += 1
    self.nnodes = idx


def install():
    if _Node.__eq__ is not object.__eq__:
        raise RuntimeError("toytree.Node defines __eq__; the id-keyed _update would not be equivalent")
    _ToyTree._update = _update


def uninstall():
    _ToyTree._update = _UP["_update"]

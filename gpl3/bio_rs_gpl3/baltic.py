# SPDX-License-Identifier: GPL-3.0-only
"""Linear-time tree parsing and layout for baltic (© Gytis Dudas and contributors, GPL-3.0;
tested with baltic 1.0.0).

Two quadratic spots, both fixed in pure Python with identical results:

- ``make_tree`` matches two of its regular expressions against ``data[i:]``, a fresh copy of
  the rest of the tree string at every step. Here the same compiled patterns are matched at
  position ``i`` of the string itself (``pattern.match(data, i)``), which finds exactly the
  same matches, so the tree, its traits and its warnings are the same.
- ``Tree._assign_tree_coordinates`` (used by ``sort_branches``, ``plot_tree``, ...) puts
  every tip at ``sum(skips[i:])``, a sum over all later tips, then sweeps all internal nodes
  once per tree level. Here the tip positions come from running sums (when every skip is an
  ``int``, so the sums are exact) and each internal node is placed once, as soon as all its
  children are, with baltic's own formula; every ``x``, ``y`` and ``yRange`` is the same.

With DEBUG logging enabled for baltic, unusual inputs (unhashable node indices, objects
outside ``tree.Objects``, collapsed clades of non-integer width) and when baltic's own
functions have been replaced, baltic's code runs instead.

``install()`` / ``uninstall()`` patch ``baltic.make_tree`` (also in ``baltic.baltic`` and
``baltic.io``) and ``baltic.tree.Tree._assign_tree_coordinates``.
"""
import logging
import re

import baltic as _bt
from baltic import baltic as _B
from baltic import io as _IO
from baltic import tree as _T

__all__ = ["make_tree", "install", "uninstall"]

_UP = {"make_tree": _B.make_tree, "_assign_tree_coordinates": _T.Tree._assign_tree_coordinates}
_ORIG = (_B.Tree, _B.Reticulation, _B.logger, _T.Leaf, _T.Clade, _T.logger,
         _T.Tree.add_node, _T.Tree.add_leaf, _T.Tree.add_reticulation, _T.Tree.get_internal,
         _T.Tree.traverse_tree, _T.Tree.get_parameter_list, _T.Tree.get_external)

_BEAST_TIP = re.compile(r'(\(|,)([0-9]+)(\[|\:)')
_NON_BEAST_TIP = re.compile(r'(\(|,)(\'|\")*([^\(\):\[\'\"#,]+)(\'|\"|)*(\[)*')
_MULTITYPE = re.compile(r'\)([0-9]+)\[')
_RETIC_OUT = re.compile(r'[\(,](#[A-Za-z0-9]+)')
_RETIC_IN = re.compile(r'\)(#[A-Za-z0-9]+)')
_COMMENT = re.compile(r'(\:)*\[(&[A-Za-z\_\-{}\,0-9\.\%=\"\'\+!# :\/\(\)\&]+)\]')
_LABEL = re.compile(r'([A-Za-z\_\-0-9\.\/]+)(\:|\;|\[)')
_LENGTH = re.compile(r'(\:)*([0-9\.\-Ee]+)')


def _pristine():
    return (_B.Tree, _B.Reticulation, _B.logger, _T.Leaf, _T.Clade, _T.logger,
            _T.Tree.add_node, _T.Tree.add_leaf, _T.Tree.add_reticulation, _T.Tree.get_internal,
            _T.Tree.traverse_tree, _T.Tree.get_parameter_list, _T.Tree.get_external) == _ORIG


def _window(pattern, data, lo, hi):
    """``pattern.match(data[lo:hi])`` without copying (a negative ``lo`` keeps slice semantics)."""
    if lo < 0:
        return pattern.match(data[lo:hi])
    return pattern.match(data, lo, hi)


def make_tree(data, treeType, tre=None):
    """Drop-in for ``baltic.make_tree`` (identical tree)."""
    if not _pristine() or _B.logger.isEnabledFor(logging.DEBUG):
        return _UP["make_tree"](data, treeType, tre)
    # baltic's make_tree, with ``re.match(p, data[a:b])`` written as ``p.match(data, a, b)``
    # and its debug-only log calls left out (DEBUG is off here)
    logger = _B.logger
    Reticulation = _B.Reticulation
    if not isinstance(data, str):
        data = str(data)
    assert data.endswith(";"), "Improperly formatted string: must end in semicolon"
    assert data.count("(") == data.count(")"), "Improperly formatted string: must have matching parentheses"
    if tre is None:
        tre = _B.Tree(treeType)
    i = 0
    storedI = None
    while i < len(data):
        assert (storedI != i), f'\nTree string unparseable\nStopped at >>{data[i]}<<\nstring region looks like this: {data[i:i+5000]}'
        storedI = i

        if data[i] == '(':
            tre.add_node(i)
            i += 1

        match = _window(_BEAST_TIP, data, i - 1, i + 100)
        if match:
            tre.add_leaf(i, match.group(2))
            i += len(match.group(2))

        match = _window(_NON_BEAST_TIP, data, i - 1, i + 200)
        if match:
            tre.add_leaf(i, match.group(3).strip('"').strip("'"))
            i += len(match.group(3)) + match.group().count("'") + match.group().count('"')

        match = _window(_MULTITYPE, data, i - 1, i + 100)
        if match:
            i += len(match.group(1))

        match = _window(_RETIC_OUT, data, i - 1, i + 200)
        if match:
            tre.add_reticulation(match.group(1))
            destination = None
            for k in tre.Objects:
                if 'label' in k.traits and k.traits['label'] == match.group(1):
                    if destination is None:
                        destination = k
                    else:
                        raise Exception(f'Reticulate branch not unique: {match.group(1)} seen elsewhere in the tree')
            if destination:
                tre.curNode.target = destination
                setattr(destination, "contribution", tre.curNode)
            i += len(match.group()) - 1

        match = _window(_RETIC_IN, data, i - 1, i + 200)
        if match:
            tre.curNode.traits['label'] = match.group(1)
            origin = None
            for k in tre.Objects:
                if isinstance(k, Reticulation) and k.name == match.group(1):
                    if origin is None:
                        origin = k
                    else:
                        raise Exception(f'Reticulate branch not unique: {match.group(1)} seen elsewhere in the tree')
            if origin:
                origin.target = tre.curNode
                setattr(tre.curNode, "contribution", origin)
            i += len(match.group()) - 1

        match = _COMMENT.match(data, i) if i >= 0 else _COMMENT.match(data[i:])
        if match:
            comment = match.group(2)
            numerics = re.findall(r'[,&][A-Za-z\_\.\-0-9]+=[0-9\-Ee\.]+', comment)
            strings = re.findall(r'[,&][A-Za-z\_\.\-0-9]+=["|\']*[A-Za-z\_0-9\.\+ :\/\(\)\&\-]+[\"|\']*', comment)
            treelist = re.findall(r'[,&][A-Za-z\_\.\-0-9]+={[A-Za-z\_\-,+{}0-9\. :\/\(\)\&]+}', comment)
            sets = re.findall(r'[,&][A-Za-z\_\.\-0-9\%]+={[A-Za-z\.\-0-9eE,\"\_ :\/\(\)\&]+}', comment)
            figtree = re.findall(r'\![A-Za-z]+=[A-Za-z0-9# :\/\(\)\&]+', comment)

            for vals in strings:
                tr, val = vals.split('=')
                tr = tr[1:]
                if '+' in val:
                    val = val.split('+')[0]
                tre.curNode.traits[tr] = val.strip('"')
                if tre.curNode.traits[tr] in ['true', 'false']:
                    tre.curNode.traits[tr] = True if tre.curNode.traits[tr] == 'true' else False

            for vals in numerics:
                tr, val = vals.split('=')
                tr = tr[1:]
                if val.replace('E', '', 1).replace('e', '', 1).replace('-', '', 1).replace('.', '', 1).isdigit():
                    tre.curNode.traits[tr] = float(val)

            for val in treelist:
                tr, val = val.split('=')
                tr = tr[1:]
                tre.curNode.traits[tr] = []
                for entry in re.findall(r'{([^{}]+)}', val):
                    fields = [field.strip() for field in entry.split(',')]
                    if len(fields) in [3, 4]:
                        if tr in ['all_S', 'all_N'] or tr.endswith(('.all_S', '.all_N')):
                            fields = [int(fields[0]), float(fields[1])] + fields[2:]
                        tre.curNode.traits[tr].append(fields)

            for vals in sets:
                tr, val = vals.split('=')
                tr = tr[1:]
                if 'set' in tr:
                    tre.curNode.traits[tr] = []
                    for v in val[1:-1].split(','):
                        if 'set.prob' in tr:
                            tre.curNode.traits[tr].append(float(v))
                        else:
                            tre.curNode.traits[tr].append(v.strip('"'))
                else:
                    try:
                        tre.curNode.traits[tr] = list(map(float, val[1:-1].split(',')))
                    except:  # noqa: E722  (as in baltic)
                        logger.error(f'some other trait: {vals}')

            if len(figtree) > 0:
                logger.info('FigTree comment found, ignoring')

            i += len(match.group())

        match = _LABEL.match(data, i) if i >= 0 else _LABEL.match(data[i:])
        if match:
            tre.curNode.traits['label'] = match.group(1)
            i += len(match.group(1))

        micromatch = _window(_LENGTH, data, i, i + 100)
        if micromatch is not None:
            length = float(micromatch.group(2))  # baltic evaluates this first, in its debug message
            tre.curNode.length = length
            i += len(micromatch.group())

        if data[i] == ',' or data[i] == ')':
            i += 1
            tre.curNode = tre.curNode.parent

        if data[i] == ';':
            if sum(tre.get_parameter_list('length')) == 0.0:
                logger.warning("All branch lengths 0.0, setting branch lengths to make tree ultrametric with a height of 1.0")

                maxLvl = 0
                for k in tre.get_external():
                    k.height = 1.0

                    pathLen = len(k.get_path_to_root()) - 1
                    if pathLen > maxLvl:
                        maxLvl = pathLen

                heightless = tre.get_internal(lambda k: k.height is None)

                while len(heightless) > 0:
                    for node in heightless:
                        if len(node.children) == len([ch for ch in node.children if ch.height is not None]):
                            node.height = min((ch.height - (1.0 / maxLvl)) for ch in node.children)
                    heightless = tre.get_internal(lambda k: k.height is None)

                for k in tre.Objects:
                    k.length = (k.height - k.parent.height) if k.parent else 0.0

                tre.traverse_tree()

            return tre


make_tree.__doc__ = _UP["make_tree"].__doc__


def _assign_tree_coordinates(self, order=None, padNodes=None):
    """Drop-in for ``baltic.tree.Tree._assign_tree_coordinates`` (identical coordinates)."""
    logger = _T.logger
    if not _pristine() or logger.isEnabledFor(logging.DEBUG):
        return _UP["_assign_tree_coordinates"](self, order, padNodes)
    Leaf, Clade = _T.Leaf, _T.Clade
    objects = self.Objects
    try:
        indices = {k.index for k in objects}
    except TypeError:
        indices = None
    if indices is None or len(indices) != len(objects) or type(objects) is not list:
        return _UP["_assign_tree_coordinates"](self, order, padNodes)

    # --- baltic's code, unchanged except for the running sum ---
    if order is None:
        order = self.traverse_tree(includeCondition=lambda k: k.is_leaflike())

    nameOrder = {x.name: i for i, x in enumerate(order)}
    assert len(nameOrder) == len(order), "Non-unique names present in tree"

    skips = [1 if isinstance(x, Leaf) else x.width + 1 for x in order]

    for k in objects:
        k.x = None
        k.y = None

    # suffix[i] == sum(skips[i:]) exactly when every skip is an int
    exact = all(type(s) is int for s in skips)
    if exact:
        suffix = [0] * (len(skips) + 1)
        for j in range(len(skips) - 1, -1, -1):
            suffix[j] = suffix[j + 1] + skips[j]

    drawn = {}
    for k in order:
        x = k.height
        y_idx = nameOrder[k.name]
        y = (suffix[y_idx] if exact else sum(skips[y_idx:])) - skips[y_idx] / 2.0

        k.x = x
        k.y = y
        drawn[k.index] = None
        if isinstance(k, Clade):
            for collapsedBranch in k.subtree:
                collapsedBranch.x = collapsedBranch.height
                collapsedBranch.y = y

    if padNodes is not None:
        for n in padNodes:
            idx = (sorted([nameOrder[lf] for lf in n.leaves]) if n.is_node() else [order.index(n)])
            for i, k in enumerate(order):
                if i < idx[0]:
                    k.y += padNodes[n]
                if (i - 1) < idx[-1]:
                    k.y += padNodes[n]

        allYs = filter(None, self.get_parameter_list("y"))
        minY = min(allYs)
        for k in self.get_external(onlyLeaves=False):
            k.y -= minY - 0.5

    assert len([k for k in objects if k.is_leaflike()]) == len(order), \
        "Number of tips in tree does not match number of unique tips, check if two or more collapsed clades were assigned the same name."

    # --- baltic sweeps the internal nodes once per tree level until all are placed; a node is
    # placed (x, y, yRange) once every child has a y. Place each node as soon as that holds. ---
    internal = self.get_internal()
    inside = {id(k) for k in internal}
    if any(not k.children or any(q.is_node() and id(q) not in inside for q in k.children) for k in internal):
        # a childless node (ZeroDivisionError) or a child node outside the tree: baltic's error
        return _UP["_assign_tree_coordinates"](self, order, padNodes)
    waiting = {}  # id(child node) -> parents still waiting for it (one entry per occurrence)
    missing = {}
    ready = []
    for k in internal:
        if k.index in drawn:
            continue
        n_missing = 0
        for q in k.children:
            if q.y is None:
                n_missing += 1
                waiting.setdefault(id(q), []).append(k)
        missing[id(k)] = n_missing
        if n_missing == 0:
            ready.append(k)
    placed = []
    while ready:
        k = ready.pop()
        if k.index in drawn:
            continue
        x = k.height
        childrenYCoords = [q.y for q in k.children if q.y is not None]
        y = sum(childrenYCoords) / float(len(childrenYCoords))
        k.x = x
        k.y = y
        drawn[k.index] = None
        placed.append(k)
        minYRange = min([min(child.yRange) if child.is_node() else child.y for child in k.children])
        maxYRange = max([max(child.yRange) if child.is_node() else child.y for child in k.children])
        setattr(k, "yRange", [minYRange, maxYRange])
        for parent in waiting.pop(id(k), ()):
            missing[id(parent)] -= 1
            if missing[id(parent)] == 0:
                ready.append(parent)
    if len(drawn) != len(objects):
        # baltic would get stuck here and raise; let it do so from the start
        return _UP["_assign_tree_coordinates"](self, order, padNodes)

    yValues = [k.y for k in objects]
    self.ySpan = (max(yValues) - min(yValues) + min(yValues) * 2)

    if self.root.is_node():
        self.root.x = min([q.x - q.length for q in self.root.children if q.x is not None])
        childrenYCoords = [q.y for q in self.root.children if q.y is not None]
        self.root.y = sum(childrenYCoords) / float(len(childrenYCoords))
    else:
        self.root.x = self.root.length


_assign_tree_coordinates.__doc__ = _UP["_assign_tree_coordinates"].__doc__


def install():
    _B.make_tree = _bt.make_tree = _IO.make_tree = make_tree
    _T.Tree._assign_tree_coordinates = _assign_tree_coordinates


def uninstall():
    _B.make_tree = _bt.make_tree = _IO.make_tree = _UP["make_tree"]
    _T.Tree._assign_tree_coordinates = _UP["_assign_tree_coordinates"]

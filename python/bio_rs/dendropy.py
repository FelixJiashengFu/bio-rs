"""Fast patristic distance matrices for ``DendroPy`` (tested with 5.1.3).

``Tree.phylogenetic_distance_matrix()`` (``PhylogeneticDistanceMatrix.
compile_from_tree``) walks every pair of taxa in Python; 2,000 taxa take about
16 s. bio-rs runs the same walk in Rust and fills the same dictionaries in the
same order, with each distance summed in the same order, so the resulting
object compares equal to (and iterates like) the upstream one.

* ``install()`` / ``uninstall()`` — patch ``PhylogeneticDistanceMatrix.
  compile_from_tree``. Trees outside the fast path (``is_store_path_edges``,
  edge lengths that are not ``float``/``None``, leaves without a unique taxon,
  fewer than two leaves) use the original method unchanged.
* The standardized-effect-size null models (``standardized_effect_size_mean_
  pairwise_distance`` / ``..._mean_nearest_taxon_distance``, i.e. SES-MPD,
  SES-MNTD, NRI/NTI) rebuild an n × n dictionary for every randomization
  replicate. With ``install()`` the replicates are evaluated in Rust: the
  random shuffles are still drawn with the same ``rng.shuffle`` calls on the
  same lists, and each statistic is summed exactly like CPython's ``sum()``,
  so the results (and the RNG state afterwards) are identical.
* ``patristic_matrix(tree)`` (new) — ``(taxa, ndarray)`` of all leaf-to-leaf
  distances in left-to-right leaf order, without building any dictionaries.
"""
import collections
import math
import sys

import numpy as np
from dendropy.calculate import phylogeneticdistance as _pd
from dendropy.calculate import statistics as _stats

from ._core import dendropy as _rs

__all__ = ["install", "uninstall", "patristic_matrix", "compile_from_tree"]

_PDM = _pd.PhylogeneticDistanceMatrix
_UP = {"compile_from_tree": _PDM.compile_from_tree,
       "_calculate_standardized_effect_size": _PDM._calculate_standardized_effect_size}
_STATS = {"_calculate_mean_pairwise_distance": "mpd", "_calculate_mean_nearest_taxon_distance": "mntd"}
_COMPENSATED = sys.version_info >= (3, 12)


def _flatten(tree):
    """Post-order nodes, child index lists, edge lengths; ``None`` if not on the fast path."""
    nodes = list(tree.postorder_node_iter())
    index = {id(nd): i for i, nd in enumerate(nodes)}
    children, edge, taxa = [], [], []
    seen = set()
    nleaves = 0
    for nd in nodes:
        ch = nd._child_nodes
        children.append([index[id(c)] for c in ch])
        length = nd.edge.length
        if length is not None and type(length) is not float:
            return None
        edge.append(length)
        tx = nd.taxon
        if not ch:
            nleaves += 1
            if tx is None or id(tx) in seen:
                return None
            seen.add(id(tx))
        taxa.append(tx)
    if nleaves < 2:
        return None
    return nodes, children, edge, taxa


def compile_from_tree(self, tree):
    """Drop-in ``PhylogeneticDistanceMatrix.compile_from_tree``."""
    flat = None if self.is_store_path_edges else _flatten(tree)
    if flat is None:
        return _UP["compile_from_tree"](self, tree)
    nodes, children, edge, taxa = flat
    mapped, pairs, dist, steps, mrca, root_desc, length = _rs.compile_pdm(nodes, children, edge, taxa)
    self.clear()
    self.taxon_namespace = tree.taxon_namespace
    self._tree_length = length
    self._num_edges = len(nodes)
    self._mapped_taxa = mapped
    self._all_distinct_mapped_taxa_pairs = pairs
    self._taxon_phylogenetic_distances = dist
    self._taxon_phylogenetic_path_steps = steps
    self._mrca = mrca
    # upstream leaves the walk's bookkeeping on the root node
    nodes[-1].desc_paths = root_desc


def patristic_matrix(tree):
    """``(taxa, D)``: ``D[i, j]`` is the patristic distance between leaf taxa ``i`` and ``j``.

    Values are bit-identical to ``tree.phylogenetic_distance_matrix().patristic_distance``.
    Missing edge lengths count as 0, as in DendroPy.
    """
    nodes = list(tree.postorder_node_iter())
    index = {id(nd): i for i, nd in enumerate(nodes)}
    children = [[index[id(c)] for c in nd._child_nodes] for nd in nodes]
    edge = []
    for nd in nodes:
        length = nd.edge.length
        edge.append(None if length is None else float(length))
    order, mat = _rs.patristic_matrix(children, edge)
    return [nodes[i].taxon for i in order], mat


def _distance_table(dmatrix, taxa, weighted):
    """Dense copy of ``dmatrix`` over ``taxa`` or ``None`` if a value has an unexpected type."""
    want = float if weighted else int
    rows = []
    for t1 in taxa:
        row = dmatrix.get(t1)
        if row is None:
            return None
        vals = [row.get(t2) for t2 in taxa]
        if not all(type(v) is want for v in vals):
            return None
        rows.append(vals)
    return np.array(rows, dtype=np.float64 if weighted else np.int64)


def _calculate_standardized_effect_size(self, statisticf_name, comparison_regimes,
                                        is_weighted_edge_distances, is_normalize_by_tree_size,
                                        null_model_type="taxa.label", num_randomization_replicates=1000,
                                        rng=None):
    """Drop-in ``PhylogeneticDistanceMatrix._calculate_standardized_effect_size``."""
    up = _UP["_calculate_standardized_effect_size"]
    args = (self, statisticf_name, comparison_regimes, is_weighted_edge_distances,
            is_normalize_by_tree_size, null_model_type, num_randomization_replicates, rng)
    kind = _STATS.get(statisticf_name)
    if (kind is None or type(self) is not _PDM or type(num_randomization_replicates) is not int
            or num_randomization_replicates < 1 or self._taxon_phylogenetic_path_edges):
        return up(*args)
    # the null-model matrix is a clone whose taxon set is set(self._mapped_taxa)
    taxa = list(set(self._mapped_taxa))
    pos = {id(t): i for i, t in enumerate(taxa)}
    if len(pos) != len(taxa):
        return up(*args)
    dmatrix, norm = self._get_distance_matrix_and_normalization_factor(
        is_weighted_edge_distances=is_weighted_edge_distances,
        is_normalize_by_tree_size=is_normalize_by_tree_size)
    if type(norm) is not float or set(map(id, dmatrix)) != set(pos):
        return up(*args)
    table = _distance_table(dmatrix, taxa, is_weighted_edge_distances)
    if table is None:
        return up(*args)
    enc = []
    try:
        for regime in comparison_regimes:
            if kind == "mpd":
                pairs = list(regime)
                if not pairs:
                    return up(*args)
                a = np.array([pos[id(t1)] for t1, _ in pairs], dtype=np.int64)
                b = np.array([pos[id(t2)] for _, t2 in pairs], dtype=np.int64)
                enc.append(("mpd", [a, b]))
            else:
                if not isinstance(regime, dict) or not regime:
                    return up(*args)
                focal, offsets, others = [], [0], []
                for t1 in regime:
                    lst = regime[t1]
                    if not lst:
                        return up(*args)
                    focal.append(pos[id(t1)])
                    others.extend(pos[id(t2)] for t2 in lst)
                    offsets.append(len(others))
                enc.append(("mntd", [np.array(focal, dtype=np.int64), np.array(offsets, dtype=np.int64),
                                     np.array(others, dtype=np.int64)]))
    except (KeyError, TypeError, ValueError):
        return up(*args)
    statisticf_kwargs = {"is_weighted_edge_distances": is_weighted_edge_distances,
                         "is_normalize_by_tree_size": is_normalize_by_tree_size}
    observed = []
    for regime in comparison_regimes:
        observed.append(getattr(self, statisticf_name)(comparison_regime=regime, **statisticf_kwargs))
    if rng is None:
        rng = _pd.GLOBAL_RNG
    perms = np.empty((num_randomization_replicates, len(taxa)), dtype=np.int64)
    for r in range(num_randomization_replicates):
        reordered = list(taxa)
        rng.shuffle(reordered)
        perms[r] = [pos[id(t)] for t in reordered]
    if is_weighted_edge_distances:
        null = _rs.ses_null(table, None, perms, enc, norm, _COMPENSATED)
    else:
        null = _rs.ses_null(None, table, perms, enc, norm, _COMPENSATED)
    result_type = collections.namedtuple("PhylogeneticCommunityStandardizedEffectSizeStatisticCalculationResult",
                                         ["obs", "null_model_mean", "null_model_sd", "z", "rank", "p"])
    results = []
    for obs_value, stat_values in zip(observed, null):
        null_model_mean, null_model_var = _stats.mean_and_sample_variance(stat_values)
        rank = _stats.rank(value_to_be_ranked=obs_value, value_providing_rank=stat_values)
        if null_model_var > 0:
            null_model_sd = math.sqrt(null_model_var)
            z = (obs_value - null_model_mean) / null_model_sd
        else:
            null_model_sd = 0.0
            z = None
        p = float(rank) / len(stat_values)
        results.append(result_type(obs=obs_value, null_model_mean=null_model_mean,
                                   null_model_sd=null_model_sd, z=z, rank=rank, p=p))
    return results


def install():
    _PDM.compile_from_tree = compile_from_tree
    _PDM._calculate_standardized_effect_size = _calculate_standardized_effect_size


def uninstall():
    _PDM.compile_from_tree = _UP["compile_from_tree"]
    _PDM._calculate_standardized_effect_size = _UP["_calculate_standardized_effect_size"]

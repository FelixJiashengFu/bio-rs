"""Faster LapTrack tracking and track-table conversion (tested with LapTrack 0.17.0 and 0.17.1).

LapTrack builds its candidate and cost matrices with pandas row loops: ``DataFrame.apply`` and
``iterrows`` once per track segment, a ``coo_matrix_builder.append`` that copies the whole array
on every call, and ``sum(list_of_lists, [])``. ``tree_to_dataframe`` sets ``tree_id`` and
``track_id`` with one scalar ``track_df.loc[(frame, index), column] = value`` per node. On a
28,000-detection data set ``predict_dataframe`` spent 34 of its 45 seconds in that last
function and 8 more in the gap-closing step.

These replacements do the same operations on NumPy arrays and Python lists:

* ``_get_segment_df``, ``LapTrack._get_gap_closing_matrix``,
  ``LapTrack._get_splitting_merging_candidates`` and
  ``LapTrack._link_gap_split_merge_from_matrix`` call ``cdist``, ``np.unique``, the cost-matrix
  builder and the LAP solver exactly as upstream does, with the same arguments, one row at a
  time, so distances, the cost matrix and the tracks are the same floats and the same edges, added
  in the same order with the same node objects. The sparse matrices are built in one pass from
  the entries upstream appends one by one (same order, same ``float32`` rounding).
* ``tree_to_dataframe`` (0.17.1) assigns the two id columns once; the coordinate columns are
  filled from the same NumPy scalars, so every column has the same dtype and values.

A replacement is used only on the plain serial path (``parallel_backend`` serial, an ordinary
segment table, all coordinates of one dtype); otherwise, and for any LapTrack version whose
source differs from the two checked ones (the functions are fingerprinted), upstream's code runs.
A self-test against upstream on a small synthetic problem runs on first use.

``install()`` / ``uninstall()`` patch the ``laptrack`` modules in place. Pure Python: the cost was
pandas, not arithmetic.
"""
import itertools as _itertools
import sys as _sys
from contextvars import ContextVar as _ContextVar

import networkx as _nx
import numpy as _np
import pandas as _pd
from laptrack import _coo_matrix_builder as _cmb
from laptrack import _tracking as _tr
from laptrack import data_conversion as _dc

from bio_rs import _fingerprint as _fp

__all__ = ["install", "uninstall", "enabled"]

_LapTrack = _tr.LapTrack
_METHODS = ("_get_gap_closing_matrix", "_get_splitting_merging_candidates", "_link_gap_split_merge_from_matrix")
_CONVERT_NAME = "tree_to_dataframe"  # 0.17.0 called it convert_tree_to_dataframe, with other code

_UP = {
    "segment_df": _tr._get_segment_df,
    "gap": _LapTrack._get_gap_closing_matrix,
    "split_merge": _LapTrack._get_splitting_merging_candidates,
    "link": _LapTrack._link_gap_split_merge_from_matrix,
    "tree_to_dataframe": getattr(_dc, _CONVERT_NAME, None),
}

_TRACKING_PARTS = (
    ("segment_df", _UP["segment_df"]),
    ("gap", _UP["gap"]),
    ("split_merge", _UP["split_merge"]),
    ("link", _UP["link"]),
    ("predict", _LapTrack._predict_gap_split_merge),
    ("builder_init", _cmb.coo_matrix_builder.__init__),
    ("builder_append", _cmb.coo_matrix_builder.append),
    ("builder_setitem", _cmb.coo_matrix_builder.__setitem__),
)
def _tracking_fingerprint():
    return _fp.combined([fn for _, fn in _TRACKING_PARTS])


def _conversion_fingerprint():
    return _fp.combined([_UP["tree_to_dataframe"]]) if _UP["tree_to_dataframe"] is not None else None


# Fingerprints of the upstream code each feature reproduces.
KNOWN_SOURCES = {
    "tracking": {"27b26b96df7e6c76"},  # LapTrack 0.17.0, 0.17.1
    "conversion": {"13f6428d2cd54bb8"},  # LapTrack 0.17.1
}

_STATE = {}
_SELFTESTING = _ContextVar("bio_rs_laptrack_selftesting", default=None)


def _source_ok(feature):
    try:
        got = _tracking_fingerprint() if feature == "tracking" else _conversion_fingerprint()
    except (OSError, TypeError, SyntaxError, IndexError):
        return False
    return got in KNOWN_SOURCES[feature]


def enabled(feature=None):
    """True if LapTrack's code is a checked version and the self-test passed (computed once).

    ``feature`` is ``"tracking"`` or ``"conversion"``; without it, whether both are enabled.
    """
    if feature is None:
        return enabled("tracking") and enabled("conversion")
    if feature == _SELFTESTING.get():
        return True
    if feature not in _STATE:
        _STATE[feature] = False  # until the self-test has passed, upstream code is used
        ok = _source_ok(feature)
        if ok:
            token = _SELFTESTING.set(feature)
            try:
                ok = _SELFTEST[feature]()
            except Exception:
                ok = False
            finally:
                _SELFTESTING.reset(token)
        _STATE[feature] = ok
    return _STATE[feature]


_PREDICT = _LapTrack._predict_gap_split_merge
_BUILDER = (_cmb.coo_matrix_builder.__init__, _cmb.coo_matrix_builder.append, _cmb.coo_matrix_builder.__setitem__)


def _tracking_functions():
    return (_tr._get_segment_df, _LapTrack._get_gap_closing_matrix, _LapTrack._get_splitting_merging_candidates,
            _LapTrack._link_gap_split_merge_from_matrix)


def _live(feature):
    """Whether the code this module relies on is still upstream's own (or our replacement of it)."""
    if feature != "tracking":
        return True
    ours = (segment_df, gap_closing_matrix, splitting_merging_candidates, link_gap_split_merge_from_matrix)
    upstream = (_UP["segment_df"], _UP["gap"], _UP["split_merge"], _UP["link"])
    return (all(c is u or c is o for c, u, o in zip(_tracking_functions(), upstream, ours))
            and _LapTrack._predict_gap_split_merge is _PREDICT
            and (_cmb.coo_matrix_builder.__init__, _cmb.coo_matrix_builder.append,
                 _cmb.coo_matrix_builder.__setitem__) == _BUILDER)


# --- segment table and candidate matrices ----------------------------------------------------

def _object_column(values, index):
    out = _np.empty(len(values), dtype=object)
    for k, v in enumerate(values):
        out[k] = v
    return _pd.Series(out, index=index)


def segment_df(coords, track_tree):
    """``_get_segment_df`` with the two ``DataFrame.apply`` calls replaced by list lookups."""
    if not (_live("tracking") and enabled("tracking")):
        return _UP["segment_df"](coords, track_tree)
    segments = list(_nx.connected_components(track_tree))
    if not segments:
        return _UP["segment_df"](coords, track_tree)
    first_nodes = _np.array(list(map(lambda segment: min(segment, key=lambda node: node[0]), segments)))
    last_nodes = _np.array(list(map(lambda segment: max(segment, key=lambda node: node[0]), segments)))
    segments_df = _pd.DataFrame(
        {
            "segment": segments,
            "first_frame": first_nodes[:, 0],
            "first_index": first_nodes[:, 1],
            "last_frame": last_nodes[:, 0],
            "last_index": last_nodes[:, 1],
        }
    ).reset_index()
    for prefix in ["first", "last"]:
        frames = segments_df[f"{prefix}_frame"].tolist()
        indices = segments_df[f"{prefix}_index"].tolist()
        segments_df[f"{prefix}_frame_coords"] = _object_column(
            [coords[f][i] for f, i in zip(frames, indices)], segments_df.index)
    return segments_df


def _plain_table(segments_df, *columns):
    return (type(segments_df) is _pd.DataFrame and segments_df.index.equals(_pd.RangeIndex(len(segments_df)))
            and len(segments_df) > 0 and segments_df.columns.is_unique
            and all(c in segments_df.columns for c in columns))


def _node_set(nodes):
    # LapTrack's public prediction path supplies lists of integer tuples. Arbitrary
    # iterables may be consumed by set construction or compare differently with a tuple.
    if type(nodes) not in (list, tuple) or any(
        type(n) is not tuple or len(n) != 2 or any(type(v) is not int for v in n) for n in nodes
    ):
        return None
    return set(nodes)


def _builder(shape, rows, cols, data):
    """The ``coo_matrix_builder`` that appending these chunks in order would give."""
    if rows:
        row, col, val = _np.concatenate(rows), _np.concatenate(cols), _np.concatenate(data)
    else:
        row, col, val = [], [], []
    return _cmb.coo_matrix_builder(shape, row=row, col=col, data=val, dtype=_np.float32)


def gap_closing_matrix(self, segments_df, *, force_end_nodes=[], force_start_nodes=[]):
    """``LapTrack._get_gap_closing_matrix`` without pandas row loops."""
    def up():
        return _UP["gap"](self, segments_df, force_end_nodes=force_end_nodes, force_start_nodes=force_start_nodes)

    columns = ("first_frame", "first_index", "last_frame", "last_index", "first_frame_coords", "last_frame_coords")
    end_set, start_set = _node_set(force_end_nodes), _node_set(force_start_nodes)
    if (self.parallel_backend != _tr.ParallelBackend.serial or not _plain_table(segments_df, *columns)
            or end_set is None or start_set is None or not (_live("tracking") and enabled("tracking"))):
        return up()
    n = len(segments_df)
    if self.gap_closing_cutoff:
        first_coords_list = segments_df["first_frame_coords"].tolist()
        first = first_coords_list[0]
        if (type(first) is not _np.ndarray or first.ndim != 1
                or any(type(c) is not _np.ndarray or c.dtype != first.dtype or c.shape != first.shape
                       for c in first_coords_list)):
            return up()
        first_coords = _np.stack(first_coords_list)
        last_coords = segments_df["last_frame_coords"].tolist()
        first_frame = segments_df["first_frame"].to_numpy()
        first_index = segments_df["first_index"].tolist()
        last_frame = segments_df["last_frame"].tolist()
        last_index = segments_df["last_index"].tolist()
        is_start = (_np.array([(f, i) in start_set for f, i in zip(first_frame.tolist(), first_index)])
                    if start_set else _np.zeros(n, dtype=bool))
        out = _np.empty(n, dtype=object)
        rows, cols, data = [], [], []
        for r in range(n):
            if end_set and (last_frame[r], last_index[r]) in end_set:
                out[r] = ([], [])
                continue
            frame_diff = first_frame - last_frame[r]
            keep = _np.flatnonzero((1 <= frame_diff) & (frame_diff <= self.gap_closing_max_frame_count) & ~is_start)
            if len(keep) > 0:
                dist = _tr.cdist([last_coords[r]], first_coords[keep], metric=self.gap_closing_metric)
                assert dist.shape[0] == 1
                sel = _np.where(dist[0] < self.gap_closing_cutoff)[0]
                found = (keep[sel], dist[0][sel])
            else:
                found = ([], [])
            out[r] = found
            if len(found[0]) > 0:
                rows.append(_np.ones(len(found[0]), dtype=_np.int64) * r)
                cols.append(_np.array(found[0]))
                data.append(_np.array(found[1]))
        segments_df["gap_closing_candidates"] = _pd.Series(out, index=segments_df.index)
        return segments_df, _builder((n, n), rows, cols, data)
    segments_df["gap_closing_candidates"] = [([], [])] * len(segments_df)
    return segments_df, _builder((n, n), [], [], [])


def splitting_merging_candidates(self, segments_df, coords, cutoff, prefix, dist_metric, *,
                                 force_end_nodes=[], force_start_nodes=[]):
    """``LapTrack._get_splitting_merging_candidates`` without pandas row loops."""
    def up():
        return _UP["split_merge"](self, segments_df, coords, cutoff, prefix, dist_metric,
                                  force_end_nodes=force_end_nodes, force_start_nodes=force_start_nodes)

    columns = (f"{prefix}_frame", f"{prefix}_index", f"{prefix}_frame_coords")
    end_set, start_set = _node_set(force_end_nodes), _node_set(force_start_nodes)
    if (prefix not in ("first", "last") or self.parallel_backend != _tr.ParallelBackend.serial
            or not _plain_table(segments_df, *columns) or end_set is None or start_set is None
            or not (_live("tracking") and enabled("tracking"))):
        return up()
    n = len(segments_df)
    if cutoff:
        frames = segments_df[f"{prefix}_frame"].tolist()
        indices = segments_df[f"{prefix}_index"].tolist()
        targets = segments_df[f"{prefix}_frame_coords"].tolist()
        row_forced = start_set if prefix == "first" else end_set
        other_nodes = force_end_nodes if prefix == "first" else force_start_nodes
        by_frame = {}
        for node in other_nodes:
            by_frame.setdefault(node[0], []).append(node[1])
        shift = -1 if prefix == "first" else 1
        found = _np.empty(n, dtype=object)
        for r in range(n):
            other_frame = frames[r] + shift
            if (frames[r], indices[r]) in row_forced:
                found[r] = ([], [])
                continue
            if other_frame < 0 or len(coords) <= other_frame or _tr._coord_is_empty(coords[other_frame]):
                found[r] = ([], [])
                continue
            dist = _tr.cdist([targets[r]], coords[other_frame], metric=dist_metric)
            assert dist.shape[0] == 1
            dist[0, by_frame.get(other_frame, [])] = _np.inf
            hit = _np.where(dist[0] < cutoff)[0]
            found[r] = ([(other_frame, index) for index in hit], dist[0][hit])
        segments_df[f"{prefix}_candidates"] = _pd.Series(found, index=segments_df.index)
        flat = list(_itertools.chain.from_iterable(list(c[0]) for c in found))
    else:
        segments_df[f"{prefix}_candidates"] = [([], [])] * len(segments_df)
        found = segments_df[f"{prefix}_candidates"].tolist()
        flat = []
    middle_point_candidates = _np.unique(flat, axis=0)
    middle = {tuple(val): i for i, val in enumerate(middle_point_candidates)}
    rows, cols, data = [], [], []
    for r in range(n):
        candidate_frame_indices, costs = found[r]
        if len(candidate_frame_indices) == 0:
            continue
        rows.append(_np.ones(len(candidate_frame_indices), dtype=_np.int64) * r)
        cols.append(_np.array([middle[tuple(fi)] for fi in candidate_frame_indices]))
        data.append(_np.array(costs))
    return segments_df, _builder((n, len(middle_point_candidates)), rows, cols, data), middle_point_candidates


def link_gap_split_merge_from_matrix(self, segments_df, track_tree, gap_closing_dist_matrix, splitting_dist_matrix,
                                     merging_dist_matrix, splitting_all_candidates, merging_all_candidates):
    """``LapTrack._link_gap_split_merge_from_matrix`` without the per-row ``iterrows``/``loc``."""
    columns = ("first_frame", "first_index", "last_frame", "last_index")
    if not _plain_table(segments_df, *columns) or not (_live("tracking") and enabled("tracking")):
        return _UP["link"](self, segments_df, track_tree, gap_closing_dist_matrix, splitting_dist_matrix,
                           merging_dist_matrix, splitting_all_candidates, merging_all_candidates)
    cost_matrix = _tr.build_segment_cost_matrix(
        gap_closing_dist_matrix,
        splitting_dist_matrix,
        merging_dist_matrix,
        self.segment_start_cost,
        self.segment_end_cost,
        self.no_splitting_cost,
        self.no_merging_cost,
        self.alternative_cost_factor,
        self.alternative_cost_percentile,
        self.alternative_cost_percentile_interpolation,
    )
    if cost_matrix is not None:
        xs, ys = _tr.lap_optimization(cost_matrix)
        M = gap_closing_dist_matrix.shape[0]
        N1 = splitting_dist_matrix.shape[1]
        N2 = merging_dist_matrix.shape[1]
        first_frame = segments_df["first_frame"].tolist()
        first_index = segments_df["first_index"].tolist()
        last_frame = segments_df["last_frame"].tolist()
        last_index = segments_df["last_index"].tolist()
        # Pandas 2 boxes the selected cells as NumPy scalars when iterating an object
        # Series. Pandas 3 keeps the numeric dtype and iterates with Python scalars.
        target = segments_df.loc[0, ["first_frame", "first_index"]]
        if isinstance(next(iter(target)), _np.generic):
            target_frames = segments_df["first_frame"].to_numpy()
            target_indices = segments_df["first_index"].to_numpy()
        else:
            target_frames, target_indices = first_frame, first_index
        add_edge = track_tree.add_edge
        for ind in range(len(first_frame)):
            col_ind = xs[ind]
            first_frame_index = (first_frame[ind], first_index[ind])
            last_frame_index = (last_frame[ind], last_index[ind])
            if col_ind < M:
                add_edge(last_frame_index, (target_frames[col_ind], target_indices[col_ind]))
            elif col_ind < M + N2:
                add_edge(last_frame_index, tuple(merging_all_candidates[col_ind - M]))
            row_ind = ys[ind]
            if M <= row_ind and row_ind < M + N1:
                add_edge(first_frame_index, tuple(splitting_all_candidates[row_ind - M]))
    return track_tree


# --- tree_to_dataframe -----------------------------------------------------------------------

def _assign_ids(track_df, components, column):
    """Set ``column`` of every node of ``components`` to its component number, as one column."""
    position = {node: i for i, node in enumerate(track_df.index)}
    ids = _np.full(len(track_df), _np.nan)
    for track_id, nodes in enumerate(components):
        for (frame, index) in nodes:
            ids[position[(frame, index)]] = track_id
    track_df[column] = ids


def tree_to_dataframe(tree, coords=None, dataframe=None, frame_index=None):
    """``tree_to_dataframe`` (LapTrack 0.17.1) with the per-node ``.loc`` assignments made once."""
    if _UP["tree_to_dataframe"] is None:
        raise RuntimeError("this LapTrack version has no tree_to_dataframe to replace")
    if not (_live("conversion") and enabled("conversion")):
        return _UP["tree_to_dataframe"](tree, coords, dataframe, frame_index)
    df_data = []
    node_values = _np.array(list(tree.nodes))
    frames = _np.unique(node_values[:, 0])
    for frame in frames:
        indices = node_values[node_values[:, 0] == frame, 1]
        df_data.append(
            _pd.DataFrame(
                {
                    "__frame": [frame] * len(indices),
                    "__index": indices,
                }
            )
        )
    track_df = _pd.concat(df_data)
    if coords is not None:
        frame_list = track_df["__frame"].tolist()
        index_list = track_df["__index"].tolist()
        for i in range(coords[0].shape[1]):
            track_df[f"coord-{i}"] = [
                coords[int(f)][int(j), i] for f, j in zip(frame_list, index_list)
            ]
    elif dataframe is not None:
        data = dataframe.copy()
        assert len(track_df) == len(dataframe)
        df_len = len(track_df)
        if frame_index is None:
            raise ValueError("frame_index must not be None if dataframe is not None")
        frame_index_test = set(
            [
                tuple([int(v) for v in vv])
                for vv in track_df[["__frame", "__index"]].to_numpy()
            ]
        )
        assert (
            set(list(frame_index)) == frame_index_test
        ), "inverse map (frame,index) is incorrect"

        assert (
            "__frame" not in dataframe.columns
        ), "__frame is reserved and cannot be used."
        assert (
            "__index" not in dataframe.columns
        ), "__index is reserved and cannot be used."
        data["__frame"] = [x[0] for x in frame_index]
        data["__index"] = [x[1] for x in frame_index]
        track_df = _pd.merge(
            track_df,
            data,
            on=["__frame", "__index"],
            how="outer",
        )
        assert len(track_df) == df_len

    track_df = track_df.set_index(["__frame", "__index"])
    if not track_df.index.is_unique:
        return _UP["tree_to_dataframe"](tree, coords, dataframe, frame_index)
    connected_components = list(_nx.connected_components(_nx.Graph(tree)))
    _assign_ids(track_df, connected_components, "tree_id")
    tree2 = tree.copy()

    splits = []
    merges = []
    split_nodes, merge_nodes = set(), set()
    for node in tree.nodes:
        children = list(tree.successors(node))
        parents = list(tree.predecessors(node))
        if len(children) > 1:
            for child in children:
                if tree2.has_edge(node, child):
                    tree2.remove_edge(node, child)
            if node not in split_nodes:
                split_nodes.add(node)
                splits.append((node, children))
        if len(parents) > 1:
            for parent in parents:
                if tree2.has_edge(parent, node):
                    tree2.remove_edge(parent, node)
            if node not in merge_nodes:
                merge_nodes.add(node)
                merges.append((node, parents))

    connected_components = list(_nx.connected_components(_nx.Graph(tree2)))
    _assign_ids(track_df, connected_components, "track_id")

    for k in ["tree_id", "track_id"]:
        track_df[k] = track_df[k].astype(int)

    track_id_of = dict(zip(track_df.index, track_df["track_id"].tolist()))
    split_df_data = []
    for (node, children) in splits:
        for child in children:
            split_df_data.append(
                {
                    "parent_track_id": track_id_of[node],
                    "child_track_id": track_id_of[child],
                }
            )
    split_df = _pd.DataFrame.from_records(split_df_data).astype(int)

    merge_df_data = []
    for (node, parents) in merges:
        for parent in parents:
            merge_df_data.append(
                {
                    "parent_track_id": track_id_of[parent],
                    "child_track_id": track_id_of[node],
                }
            )
    merge_df = _pd.DataFrame.from_records(merge_df_data).astype(int)

    if dataframe is not None:
        track_df = track_df.reset_index(drop=True)
    else:
        assert track_df.index.names == ["__frame", "__index"]
        track_df.index = track_df.index.set_names(["frame", "index"])

    return track_df, split_df, merge_df


# --- self-tests ------------------------------------------------------------------------------

def _problem(seed, frames=14, points=12):
    rng = _np.random.default_rng(seed)
    pos = rng.uniform(0, 60, (points, 2))
    coords = []
    for _ in range(frames):
        pos = pos + rng.normal(0, 1.5, pos.shape)
        keep = rng.random(points) > 0.12
        coords.append(pos[keep].copy())
    return coords


def _graph_key(tree):
    return repr((list(tree.nodes), list(tree.edges), {n: list(tree.adj[n]) for n in tree.nodes}))


def _frames_equal(a, b):
    return (list(a.columns) == list(b.columns) and a.dtypes.equals(b.dtypes) and a.index.equals(b.index)
            and list(a.index.names) == list(b.index.names) and a.equals(b))


def _set_tracking(functions):
    (_tr._get_segment_df, _LapTrack._get_gap_closing_matrix, _LapTrack._get_splitting_merging_candidates,
     _LapTrack._link_gap_split_merge_from_matrix) = functions


_UPSTREAM_FUNCTIONS = (_UP["segment_df"], _UP["gap"], _UP["split_merge"], _UP["link"])
_OUR_FUNCTIONS = (segment_df, gap_closing_matrix, splitting_merging_candidates, link_gap_split_merge_from_matrix)


def _test_prediction(lt, coords, functions):
    """Exercise the four stage functions without rebinding LapTrack's process-wide methods."""
    segment, gap, split_merge, link = functions
    tree = lt._predict_links(coords, [], [])
    table, gap_dist = gap(lt, segment(coords, tree))
    table, split_dist, split_nodes = split_merge(lt, table, coords, lt.splitting_cutoff, "first", lt.splitting_metric)
    table, merge_dist, merge_nodes = split_merge(lt, table, coords, lt.merging_cutoff, "last", lt.merging_metric)
    return link(lt, table, tree, gap_dist, split_dist, merge_dist, split_nodes, merge_nodes)


def _selftest_tracking():
    for seed, kwargs in ((1, dict(splitting_cutoff=False, merging_cutoff=False)),
                         (2, dict(splitting_cutoff=20, merging_cutoff=20)),
                         (3, dict(splitting_cutoff=20, merging_cutoff=False, gap_closing_max_frame_count=3))):
        coords = _problem(seed)
        lt = _LapTrack(cutoff=25, gap_closing_cutoff=25, **{"gap_closing_max_frame_count": 2, **kwargs})
        if _graph_key(_test_prediction(lt, coords, _UPSTREAM_FUNCTIONS)) != _graph_key(
            _test_prediction(lt, coords, _OUR_FUNCTIONS)
        ):
            return False
    return True


def _selftest_conversion():
    coords = _problem(4, frames=2)
    # A graph with a natural split, a merge and an isolated node validates all id tables.
    tree = _nx.DiGraph()
    tree.add_edges_from([((0, 0), (1, 0)), ((0, 0), (1, 1)), ((0, 1), (1, 0))])
    tree.add_node((0, 2))
    for kwargs in ({"coords": coords}, {}):
        want = _UP["tree_to_dataframe"](tree, **kwargs)
        got = tree_to_dataframe(tree, **kwargs)
        if not all(_frames_equal(w, g) for w, g in zip(want, got)):
            return False
    return True


_SELFTEST = {"tracking": _selftest_tracking, "conversion": _selftest_conversion}


# --- install ---------------------------------------------------------------------------------

_REBOUND = []  # (module, name) of the references to tree_to_dataframe that were replaced


def install():
    _set_tracking(_OUR_FUNCTIONS)
    original = _UP["tree_to_dataframe"]
    if original is not None and not _REBOUND:
        for name, module in list(_sys.modules.items()):
            if module is not None and (name == "laptrack" or name.startswith("laptrack.")):
                for attr, value in list(vars(module).items()):
                    if value is original:
                        _REBOUND.append((module, attr))
                        setattr(module, attr, tree_to_dataframe)


def uninstall():
    _set_tracking(_UPSTREAM_FUNCTIONS)
    for module, attr in _REBOUND:
        setattr(module, attr, _UP["tree_to_dataframe"])
    _REBOUND.clear()

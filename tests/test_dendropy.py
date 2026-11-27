import random

import dendropy
import numpy as np
import pytest

from bio_rs import dendropy as bd

PDM = bd._PDM
UP_COMPILE = bd._UP["compile_from_tree"]
UP_SES = bd._UP["_calculate_standardized_effect_size"]


def random_newick(n, rnd, missing=0.0, polytomy=0.3, unary=0.0, weird=False):
    def length():
        if rnd.random() < missing:
            return ""
        if weird and rnd.random() < 0.1:
            return ":" + rnd.choice(["0", "-0.0", "1e-300", "-2.5", "1e300"])
        return f":{rnd.random():.{rnd.randint(1, 17)}g}"
    nodes = [f"t{i}{length()}" for i in range(n)]
    while len(nodes) > 1:
        k = 3 if rnd.random() < polytomy else 2
        k = min(k, len(nodes))
        parts = [nodes.pop(rnd.randrange(len(nodes))) for _ in range(k)]
        node = f"({','.join(parts)}){length()}"
        if rnd.random() < unary:
            node = f"({node}){length()}"
        nodes.append(node)
    return nodes[0] + ";"


def tree(seed, n=60, **kw):
    rnd = random.Random(seed)
    return dendropy.Tree.get(data=random_newick(n, rnd, **kw), schema="newick")


def assert_same(a, b, ta, tb):
    assert a == b
    for attr in ("_taxon_phylogenetic_distances", "_taxon_phylogenetic_path_steps", "_mrca"):
        A, B = getattr(a, attr), getattr(b, attr)
        assert list(A) == list(B)
        for k in A:
            assert list(A[k].items()) == list(B[k].items())
            assert [type(v) for v in A[k].values()] == [type(v) for v in B[k].values()]
    assert list(a._mapped_taxa) == list(b._mapped_taxa)
    assert list(a._all_distinct_mapped_taxa_pairs) == list(b._all_distinct_mapped_taxa_pairs)
    assert repr(a._tree_length) == repr(b._tree_length) and a._num_edges == b._num_edges
    assert list(ta.seed_node.desc_paths.items()) == list(tb.seed_node.desc_paths.items())
    for nd in ta.preorder_node_iter():
        if nd is not ta.seed_node:
            assert not hasattr(nd, "desc_paths")


CASES = [dict(), dict(missing=0.2), dict(polytomy=0.0), dict(polytomy=0.8), dict(unary=0.2),
         dict(weird=True), dict(n=2), dict(n=3), dict(n=200)]


@pytest.mark.parametrize("seed", range(3))
@pytest.mark.parametrize("kw", CASES)
def test_compile_identical(seed, kw):
    ta, tb = tree(seed, **kw), tree(seed, **kw)
    # same tree for both; the taxon namespace differs but distances compare by structure,
    # so compare against an upstream run on the *same* tree object
    a = PDM()
    UP_COMPILE(a, ta)
    up_desc = ta.seed_node.desc_paths
    b = PDM()
    bd.compile_from_tree(b, ta)
    assert list(up_desc.items()) == list(ta.seed_node.desc_paths.items())
    assert_same(a, b, ta, ta)


def test_fallbacks():
    t = tree(1)
    # integer edge lengths -> upstream (results contain ints)
    for nd in t.postorder_node_iter():
        nd.edge.length = 1
    a, b = PDM(), PDM()
    UP_COMPILE(a, t)
    bd.compile_from_tree(b, t)
    assert a == b
    # path edges requested -> upstream
    t = tree(2)
    a, b = PDM(is_store_path_edges=True), PDM(is_store_path_edges=True)
    UP_COMPILE(a, t)
    bd.compile_from_tree(b, t)
    assert a == b
    # leaf without taxon -> upstream raises the same AssertionError
    t = tree(3)
    t.leaf_nodes()[0].taxon = None
    with pytest.raises(AssertionError):
        UP_COMPILE(PDM(), t)
    with pytest.raises(AssertionError):
        bd.compile_from_tree(PDM(), t)


def test_install_uninstall():
    bd.install()
    try:
        assert PDM.compile_from_tree is bd.compile_from_tree
        t = tree(4)
        pdm = t.phylogenetic_distance_matrix()
    finally:
        bd.uninstall()
    assert PDM.compile_from_tree is UP_COMPILE
    assert PDM._calculate_standardized_effect_size is UP_SES
    ref = t.phylogenetic_distance_matrix()
    assert pdm == ref


@pytest.mark.parametrize("kw", [dict(), dict(missing=0.3), dict(weird=True)])
def test_patristic_matrix(kw):
    t = tree(7, n=120, **kw)
    pdm = t.phylogenetic_distance_matrix()
    taxa, D = bd.patristic_matrix(t)
    assert [nd.taxon for nd in t.leaf_node_iter()] == taxa
    for i in range(len(taxa)):
        for j in range(len(taxa)):
            v = pdm.patristic_distance(taxa[i], taxa[j])
            assert D[i, j] == v or (np.isnan(v) and np.isnan(D[i, j]))


SES = ["standardized_effect_size_mean_pairwise_distance",
       "standardized_effect_size_mean_nearest_taxon_distance"]


@pytest.mark.parametrize("method", SES)
@pytest.mark.parametrize("weighted", [True, False])
@pytest.mark.parametrize("normalize", [False, True])
def test_ses_identical(method, weighted, normalize):
    t = tree(11, n=90, missing=0.1)
    pdm = t.phylogenetic_distance_matrix()
    taxa = list(pdm.taxon_iter())
    rnd = random.Random(3)
    comms = [set(rnd.sample(taxa, k)) for k in (2, 7, 30, 90)]
    kw = dict(num_randomization_replicates=60, is_weighted_edge_distances=weighted,
              is_normalize_by_tree_size=normalize)
    r1, r2 = random.Random(8), random.Random(8)
    a = getattr(pdm, method)(comms, rng=r1, **kw)
    bd.install()
    try:
        b = getattr(pdm, method)(comms, rng=r2, **kw)
    finally:
        bd.uninstall()
    assert a == b
    assert [type(x.obs) for x in a] == [type(x.obs) for x in b]
    assert r1.getstate() == r2.getstate()


def test_ses_default_assemblage_and_errors():
    t = tree(12, n=40)
    pdm = t.phylogenetic_distance_matrix()
    r1, r2 = random.Random(1), random.Random(1)
    a = pdm.standardized_effect_size_mean_pairwise_distance(None, num_randomization_replicates=30, rng=r1)
    bd.install()
    try:
        b = pdm.standardized_effect_size_mean_pairwise_distance(None, num_randomization_replicates=30, rng=r2)
        with pytest.raises(dendropy.utility.error.SingleTaxonAssemblageException):
            pdm.standardized_effect_size_mean_pairwise_distance([{next(pdm.taxon_iter())}], rng=r2)
        with pytest.raises(KeyError):
            pdm.standardized_effect_size_mean_pairwise_distance([set()], num_randomization_replicates=0)
    finally:
        bd.uninstall()
    assert a == b

"""Known optima without enumeration, extending the NetworkX PR's analytical cases."""

from fractions import Fraction

import numpy as np
import pytest

import partition_reference as ref
from test_partitioning import check_result, graph_function, raster_function


def balanced_masses(n, q):
    """Majorization: integer masses with equal sum are best if within one."""
    a, r = divmod(n, q)
    return [a + 1] * r + [a] * (q - r)


def path(n):
    dirs = np.full((1, n), 5, dtype=np.uint8)
    dirs[0, -1] = 0
    return dirs


def raster_cases():
    # All unit paths can attain the lower bound from the global mean.
    yield path(5000), 7, None, None, balanced_masses(5000, 7)
    # Each consecutive [2,3] block has mass 5, the exact global mean.
    yield path(6000), 3000, np.tile([2, 3], (1, 3000)), None, [5] * 3000
    # A comb has one leaf per spine cell; cut the spine into equal blocks.
    comb = np.vstack((np.full((1, 1200), 7, dtype=np.uint8), path(1200)))
    yield comb, 60, None, None, [40] * 60
    # All four roots get three parts in this globally balanced forest.
    yield np.repeat(path(240), 4, axis=0), 12, None, None, [80] * 12
    # Different roots require different counts to reach the global mean.
    yield np.array([[5, 5, 5, 0, 255, 5, 0]], dtype=np.uint8), 3, None, 255, [2] * 3
    star = np.array([[6, 7, 8], [5, 0, 1], [4, 3, 2]], dtype=np.uint8)
    # A star's cut choices all give the same masses with unit leaves.
    yield star, 4, None, None, [6, 1, 1, 1]
    # Pre-cut accumulation at the center is 9; five uncut leaves add 5.
    yield star, 4, np.array(
        [[1, 1, 1], [1, 9, 1], [1, 1, 1]], dtype=np.float64
    ), None, [14, 1, 1, 1]
    # The only q=2 path cuts give triangular prefix masses. All six
    # objectives minimize the absolute difference for two parts.
    n = 5000
    total = n * (n + 1) // 2
    a = min((k * (k + 1) // 2 for k in range(1, n)), key=lambda k: abs(2 * k - total))
    yield path(n), 2, np.arange(1, n + 1, dtype=np.float64)[None, :], None, [
        a,
        total - a,
    ]
    # Weighted source accumulation: each prefix mass is twice triangular.
    yield path(n), 2, 2 * np.arange(1, n + 1, dtype=np.int64)[None, :], None, [
        2 * a,
        2 * (total - a),
    ]


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_known_raster_optima(objective):
    func = raster_function(objective)
    for dirs, q, weights, nodata, masses in raster_cases():
        nodes, parent = ref.d8_forest(dirs, nodata)
        expected_weights = ref.node_weights(nodes, parent, weights)
        result = func(dirs, q, return_labels=True, nodata=nodata, weights=weights)
        check_result(
            result,
            dirs,
            nodes,
            parent,
            expected_weights,
            q,
            objective,
            known_optimum=ref.value(objective, masses),
        )


@pytest.mark.parametrize(
    "objective,expected",
    list(zip(ref.OBJECTIVES, (39, 4, Fraction(39, 2), 36, 48, 745))),
)
def test_distinct_objectives_known_optima(objective, expected):
    # Five nodes, four parts: precisely one edge remains. Possible
    # mass vectors (one for each edge) are:
    # (43,23,11,1), (62,4,11,1), (39,4,34,1), (40,4,23,11).
    # Evaluating these four explicitly shows why objectives differ.
    func = raster_function(objective)
    dirs = np.array([[5, 0, 1], [255, 3, 3]], dtype=np.uint8)
    weights = np.array([[4, 39, 23], [0, 1, 11]], dtype=np.int64)
    nodes, parent = ref.d8_forest(dirs, 255)
    result = func(dirs, 4, return_labels=True, nodata=255, weights=weights)
    check_result(
        result,
        dirs,
        nodes,
        parent,
        ref.node_weights(nodes, parent, weights),
        4,
        objective,
        known_optimum=expected,
    )


def graph_cases(nx):
    # Balanced integer masses can be attained on paths.
    yield nx.path_graph(5000), 7, balanced_masses(5000, 7)
    # Every cut of the star removes a leaf.
    yield nx.star_graph(2000), 5, [1997, 1, 1, 1, 1]
    # The closest-to-half cut in full binary/ternary trees is a root edge.
    yield nx.balanced_tree(2, 3), 2, [8, 7]
    yield nx.balanced_tree(3, 4), 2, [81, 40]
    # Binomial trees split into equal smaller binomial trees.
    yield nx.binomial_tree(6), 4, [16] * 4
    yield nx.binomial_tree(7), 2, [64] * 2
    # Cutting the caterpillar spine gives equal parts.
    T = nx.path_graph(100)
    T.add_edges_from((v, (v, i)) for v in range(100) for i in range(5))
    yield T, 100, [6] * 100
    # Weighted paths, including extreme exact integer magnitudes. For
    # two parts, all six objectives select the closest prefix to half.
    for weights, masses in (
        ([3, 1, 1, 3], [4, 4]),
        ([1, 1, 10, 1, 1], [12, 2]),
        ([10**400] * 4, [2 * 10**400] * 2),
        ([10**100, 3, 2, 10**100], [10**100 + 3, 10**100 + 2]),
        ([0, 4, 0, 4, 0], [4, 4]),
    ):
        G = nx.path_graph(len(weights))
        nx.set_node_attributes(G, dict(enumerate(weights)), "weight")
        yield G, 2, masses
    # A globally balanced forest allocates unequally across components.
    yield nx.disjoint_union(nx.path_graph(400), nx.path_graph(200)), 3, [200] * 3


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
@pytest.mark.parametrize("implementation", ["fork", "richdem"])
def test_known_graph_optima(objective, implementation):
    nx = pytest.importorskip("networkx")
    if implementation == "fork":
        func = getattr(nx, objective + "_tree_partition", None)
        if func is None:
            pytest.skip("NetworkX fork's partitioning PRs are not installed")
    else:
        func = graph_function(objective, False)
    for G, q, masses in graph_cases(nx):
        if not nx.is_tree(G):
            if implementation == "fork":
                continue  # NetworkX PRs require a single tree.
            func = graph_function(objective, True)
        parts = func(G, q, node_weight="weight")
        assert len(parts) == q and set().union(*parts) == set(G)
        assert sum(map(len, parts)) == len(G)
        assert all(
            isinstance(p, frozenset) and nx.is_connected(G.subgraph(p)) for p in parts
        )
        weights = [sum(G.nodes[v].get("weight", 1) for v in part) for part in parts]
        assert ref.value(objective, weights) == ref.value(objective, masses)


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_known_masked_optima(objective):
    func = raster_function(objective)
    dirs = path(12)
    dividers = np.zeros(dirs.shape, dtype=bool)
    dividers[0, [2, 8]] = True
    nodes, parent = ref.d8_forest(dirs)
    weights = ref.node_weights(nodes, parent)
    # Only two possible cuts; q=3 forces both and q=2 prefers index 8.
    for q, masses in [(2, [8, 4]), (3, [2, 6, 4])]:
        result = func(dirs, q, return_labels=True, divider_mask=dividers)
        check_result(
            result,
            dirs,
            nodes,
            parent,
            weights,
            q,
            objective,
            known_optimum=ref.value(objective, masses),
            divider_mask=dividers,
        )

    # All eight incoming edges may be cut at a single marked divider.
    # Marking upstream leaves instead would not authorize these cuts.
    dirs = np.array([[6, 7, 8], [5, 0, 1], [4, 3, 2]], dtype=np.uint8)
    dividers = np.zeros(dirs.shape, dtype=bool)
    dividers[1, 1] = True
    nodes, parent = ref.d8_forest(dirs)
    result = func(dirs, 9, return_labels=True, divider_mask=dividers)
    check_result(
        result,
        dirs,
        nodes,
        parent,
        ref.node_weights(nodes, parent),
        9,
        objective,
        known_optimum=ref.value(objective, [1] * 9),
        divider_mask=dividers,
    )
    with pytest.raises(ValueError):
        func(dirs, 2, divider_mask=~dividers)

    # A divider outside the partition domain has no effect.
    dirs = path(6)
    domain = np.array([[True, True, False, True, True, True]])
    dividers = np.array([[False, False, True, False, True, False]])
    nodes, parent = ref.d8_forest(dirs, mask=domain)
    result = func(
        dirs, 3, return_labels=True, partition_mask=domain, divider_mask=dividers
    )
    check_result(
        result,
        dirs,
        nodes,
        parent,
        ref.node_weights(nodes, parent),
        3,
        objective,
        known_optimum=ref.value(objective, [2, 1, 2]),
        divider_mask=dividers,
    )
    with pytest.raises(ValueError):
        func(dirs, 4, partition_mask=domain, divider_mask=dividers)

    # Mandatory merges can destroy accumulation structure: 1+2+3 > 4.
    # The original field is still an ordinary accumulation.
    dirs = path(4)
    weights = np.array([[1, 2, 3, 4]], dtype=np.float64)
    dividers = np.array([[False, False, False, True]])
    nodes, parent = ref.d8_forest(dirs)
    result = func(dirs, 2, return_labels=True, weights=weights, divider_mask=dividers)
    check_result(
        result,
        dirs,
        nodes,
        parent,
        ref.node_weights(nodes, parent, weights),
        2,
        objective,
        known_optimum=ref.value(objective, [6, 4]),
        divider_mask=dividers,
    )


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_known_global_forest_optimum(objective):
    nx = pytest.importorskip("networkx")
    func = graph_function(objective, True)
    # Exact balance requires allocating three parts to one tree and two
    # to the other, rather than splitting the requested count equally.
    G = nx.disjoint_union(nx.path_graph(60), nx.path_graph(40))
    parts = func(G, 5)
    assert len(parts) == 5
    assert all(len(p) == 20 and nx.is_connected(G.subgraph(p)) for p in parts)
    assert set().union(*parts) == set(G)

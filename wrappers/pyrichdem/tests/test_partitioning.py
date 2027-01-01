"""Correctness contract shared by graph and raster partitioning implementations.

The reference oracle tests run without RichDEM or NetworkX. Acceptance tests
are expected failures only while their named entry points do not exist.
"""

from fractions import Fraction
import pickle

import numpy as np
import pytest

import partition_reference as ref


def raster_function(objective):
    rd = pytest.importorskip("richdem")
    name = objective + "_partition_from_d8"
    if not hasattr(rd, name):
        pytest.xfail(f"Pending implementation: richdem.{name}")
    return getattr(rd, name)


def graph_function(objective, forest):
    pytest.importorskip("networkx")
    from richdem import networkx as rnx

    name = objective + ("_forest_partition" if forest else "_tree_partition")
    return getattr(rnx, name)


def test_reference_path():
    dirs = np.array([[5, 5, 5, 5, 0]], dtype=np.uint8)
    nodes, parent = ref.d8_forest(dirs)
    assert parent == {0: 1, 1: 2, 2: 3, 3: 4}
    assert ref.node_weights(nodes, parent, accumulate=True) == dict(
        enumerate([1, 2, 3, 4, 5])
    )
    expected = (3, 2, Fraction(1, 2), 1, 1, Fraction(1, 2))
    for objective, answer in zip(ref.OBJECTIVES, expected):
        assert (
            ref.optimum(nodes, parent, dict.fromkeys(nodes, 1), 2, objective) == answer
        )


def test_reference_global_forest():
    # Two disjoint paths; a global optimum need not give them equal counts.
    dirs = np.array([[5, 5, 5, 0, 255, 5, 0]], dtype=np.uint8)
    nodes, parent = ref.d8_forest(dirs, nodata=255)
    assert len(nodes) - len(parent) == 2
    weights = dict.fromkeys(nodes, 1)
    for objective in ref.OBJECTIVES:
        expected = 2 if objective in ("min_max", "max_min") else 0
        assert ref.optimum(nodes, parent, weights, 3, objective) == expected


def test_reference_diagonal_edges():
    dirs = np.array([[6, 7, 8], [5, 0, 1], [4, 3, 2]], dtype=np.uint8)
    nodes, parent = ref.d8_forest(dirs)
    assert parent == {v: 4 for v in nodes if v != 4}
    assert ref.node_weights(nodes, parent, accumulate=True)[4] == 9


def test_reference_rejects_cycle():
    with pytest.raises(ValueError, match="cycle"):
        ref.d8_forest(np.array([[5, 1]]))


def cases():
    yield np.array([[5, 5, 5, 5, 0]], dtype=np.uint8), None, None
    yield np.array([[6, 7, 8], [5, 0, 1], [4, 3, 2]], dtype=np.uint8), None, None
    yield np.array([[5, 5, 5, 0, 255, 5, 0]], dtype=np.uint8), 255, None
    # Exit off-grid and into NoData, plus selecting a single watershed.
    yield np.array([[1, 1, 255, 5, 5]], dtype=np.uint8), 255, None
    yield np.array([[5, 5, 0, 5, 0]], dtype=np.uint8), None, np.array(
        [[True, True, True, False, False]]
    )
    yield np.array([[0]], dtype=np.uint8), None, None
    rng = np.random.default_rng(47)
    offsets = (
        (0, 0),
        (0, -1),
        (-1, -1),
        (-1, 0),
        (-1, 1),
        (0, 1),
        (1, 1),
        (1, 0),
        (1, -1),
    )
    for _ in range(4):
        rank = rng.permutation(9).reshape(3, 3)
        dirs = np.zeros((3, 3), dtype=np.uint8)
        for r, c in np.ndindex(dirs.shape):
            choices = [
                d
                for d, (dr, dc) in enumerate(offsets)
                if 0 <= r + dr < 3
                and 0 <= c + dc < 3
                and rank[r + dr, c + dc] < rank[r, c]
            ]
            if choices:
                dirs[r, c] = rng.choice(choices)
        yield dirs, None, None


def check_result(
    result,
    dirs,
    nodes,
    parent,
    weights,
    q,
    objective,
    known_optimum=None,
    divider_mask=None,
):
    labels = result.labels
    assert labels.shape == dirs.shape
    assert labels.dtype == np.int32
    flat = labels.ravel()
    assert all(flat[v] == -1 for v in range(flat.size) if v not in nodes)
    assert {int(flat[v]) for v in nodes} == set(range(1, q + 1))

    # Check connectivity independently: exactly these inter-label edges
    # must have been cut. A label may not span disconnected components.
    cuts = {(v, u) for v, u in parent.items() if flat[v] != flat[u]}
    assert cuts <= set(ref.eligible_edges(parent, divider_mask))
    expected_parts = {frozenset(p) for p in ref.components(nodes, parent, cuts)}
    groups = [set() for _ in range(q)]
    for v in nodes:
        groups[flat[v] - 1].add(v)
    assert expected_parts == set(map(frozenset, groups)) and len(expected_parts) == q

    edges = np.asarray(result.cut_edges)
    assert edges.shape == (q - (len(nodes) - len(parent)), 2)
    assert edges.dtype.kind in "iu"
    assert set(map(tuple, edges.tolist())) == cuts
    dividers = np.asarray(result.divider_cells)
    assert dividers.ndim == 1 and dividers.dtype.kind in "iu"
    assert sorted(dividers.tolist()) == sorted({u for _, u in cuts})

    part_weights = [sum(weights[v] for v in group) for group in groups]
    assert list(result.partition_weights) == part_weights
    optimum = (
        ref.optimum(nodes, parent, weights, q, objective, divider_mask)
        if known_optimum is None
        else known_optimum
    )
    assert ref.value(objective, part_weights) == optimum
    assert result.objective_value == optimum
    if result.lower_bound is not None:
        assert result.lower_bound <= optimum
    if result.upper_bound is not None:
        assert result.upper_bound >= optimum


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
@pytest.mark.parametrize(
    "mode", ["cells", "local", "accumulation", "weighted_accumulation"]
)
def test_raster_against_exhaustive_oracle(objective, mode):
    func = raster_function(objective)
    rng = np.random.default_rng(89)
    for dirs, nodata, mask in cases():
        nodes, parent = ref.d8_forest(dirs, nodata, mask)
        weights = (
            rng.integers(0, 10, dirs.shape, dtype=np.int64)
            if mode in ("local", "weighted_accumulation")
            else None
        )
        accumulate = mode in ("accumulation", "weighted_accumulation")
        expected_weights = ref.node_weights(nodes, parent, weights, accumulate)
        if accumulate:
            # The partitioner receives accumulation values, never local
            # sources to accumulate internally. float64 is the dtype
            # returned by RichDEM's existing accumulation API.
            weights = np.full(dirs.shape, -1, dtype=np.float64)
            for v, w in expected_weights.items():
                weights.flat[v] = w
        roots = len(nodes) - len(parent)
        for q in range(roots, len(nodes) + 1):
            result = func(
                dirs,
                q,
                return_labels=True,
                nodata=nodata,
                partition_mask=mask,
                weights=weights,
            )
            check_result(result, dirs, nodes, parent, expected_weights, q, objective)


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_raster_invalid_input(objective):
    func = raster_function(objective)
    forest = np.array([[0, 0, 0]], dtype=np.uint8)
    for q in (0, 2, 4, True, 3.0):
        with pytest.raises(ValueError):
            func(forest, q)
    with pytest.raises(ValueError):
        func(np.array([[5, 1]], dtype=np.uint8), 1)
    with pytest.raises(ValueError):
        func(np.array([[9]], dtype=np.uint8), 1)
    with pytest.raises(ValueError):
        func(np.array([[255]], dtype=np.uint8), 1, nodata=255)
    with pytest.raises(ValueError):
        func(forest, 3, weights=np.array([[1, -1, 1]]))
    with pytest.raises(ValueError):
        func(forest, 3, weights=np.array([1, 2, 3]))


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_large_integer_weights_and_zero(objective):
    func = raster_function(objective)
    dirs = np.array([[5, 5, 5, 5, 0]], dtype=np.uint8)
    nodes, parent = ref.d8_forest(dirs)
    for weights in (
        np.zeros_like(dirs),
        np.array([[2**54 + 1, 0, 2**54, 3, 5]], dtype=np.int64),
    ):
        for q in (2, 3):
            result = func(dirs, q, return_labels=True, weights=weights)
            check_result(
                result,
                dirs,
                nodes,
                parent,
                ref.node_weights(nodes, parent, weights),
                q,
                objective,
            )


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
@pytest.mark.parametrize("forest", [False, True])
def test_networkx_compatible_graph_api(objective, forest):
    nx = pytest.importorskip("networkx")
    func = graph_function(objective, forest)
    # Degree greater than D8 is intentional for the general graph API.
    G = nx.star_graph(9)
    if forest:
        G = nx.disjoint_union(G, nx.path_graph(3))
    parent = {v: u for root in (0, 10) if root in G for u, v in nx.bfs_edges(G, root)}
    nodes = set(G)
    rng = np.random.default_rng(11)
    weights = {v: int(rng.integers(0, 10)) for v in G}
    nx.set_node_attributes(G, weights, "w")
    for q in (2 if forest else 1, 3, 5, len(G)):
        for attribute in (None, "w"):
            expected = weights if attribute else dict.fromkeys(nodes, 1)
            parts = func(G, q, node_weight=attribute)
            assert len(parts) == q and all(
                isinstance(p, frozenset) and nx.is_connected(G.subgraph(p))
                for p in parts
            )
            assert set().union(*parts) == nodes and sum(map(len, parts)) == len(nodes)
            masses = [sum(expected[v] for v in p) for p in parts]
            assert masses == sorted(masses, reverse=objective != "max_min")
            assert ref.value(objective, masses) == ref.optimum(
                nodes, parent, expected, q, objective
            )


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_bundled_tree_solver_against_oracle(objective):
    """Independently check the general-purpose algorithms, when installed."""
    nx = pytest.importorskip("networkx")
    from richdem import _tree_partition

    func = getattr(_tree_partition, objective + "_tree_partition")
    for dirs, nodata, mask in cases():
        nodes, parent = ref.d8_forest(dirs, nodata, mask)
        if len(nodes) - len(parent) != 1:
            continue
        G = nx.Graph()
        G.add_nodes_from(nodes)
        G.add_edges_from(parent.items())
        for accumulate in (False, True):
            weights = ref.node_weights(nodes, parent, accumulate=accumulate)
            nx.set_node_attributes(G, weights, "w")
            for q in range(1, len(nodes) + 1):
                parts = func(G, q, node_weight="w")
                masses = [sum(weights[v] for v in part) for part in parts]
                assert ref.value(objective, masses) == ref.optimum(
                    nodes, parent, weights, q, objective
                )


def test_downstream_divider_contract():
    # Two edges enter the same downstream divider, so there is only one
    # divider ID despite there being two cut edges.
    from types import SimpleNamespace

    dirs = np.array([[5, 0, 1]], dtype=np.uint8)
    nodes, parent = ref.d8_forest(dirs)
    result = SimpleNamespace(
        labels=np.array([[1, 2, 3]], dtype=np.int32),
        cut_edges=np.array([[0, 1], [2, 1]], dtype=np.uint32),
        divider_cells=np.array([1], dtype=np.uint32),
        partition_weights=[1, 1, 1],
        objective_value=0,
        lower_bound=0,
        upper_bound=0,
    )
    check_result(result, dirs, nodes, parent, dict.fromkeys(nodes, 1), 3, "min_range")


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_dispatch_accumulation_confluence(objective):
    func = raster_function(objective)
    dirs = np.array([[5, 0, 1]], dtype=np.uint8)
    nodes, parent = ref.d8_forest(dirs)
    # Center is >= each incoming weight in all cases, but not their
    # sum in the first. None of these inputs may be re-accumulated.
    for weights in (
        np.array([[2, 3, 2]]),
        np.array([[2, 4, 2]]),
        np.array([[2, 5, 2]], dtype=np.float64),
    ):
        for q in (1, 2, 3):
            result = func(dirs, q, return_labels=True, weights=weights)
            check_result(
                result,
                dirs,
                nodes,
                parent,
                ref.node_weights(nodes, parent, weights),
                q,
                objective,
            )


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_partition_mask_preserves_supplied_weights(objective):
    func = raster_function(objective)
    dirs = np.array([[5, 5, 5, 0]], dtype=np.uint8)
    # These are accumulations computed on the original full path.
    weights = np.array([[1, 2, 3, 4]], dtype=np.float64)
    mask = np.array([[False, False, True, True]])
    nodes, parent = ref.d8_forest(dirs, mask=mask)
    result = func(dirs, 1, return_labels=True, weights=weights, partition_mask=mask)
    check_result(
        result,
        dirs,
        nodes,
        parent,
        ref.node_weights(nodes, parent, weights),
        1,
        objective,
    )


def test_reference_divider_mask():
    dirs = np.array([[5, 5, 5, 5, 5, 0]], dtype=np.uint8)
    nodes, parent = ref.d8_forest(dirs)
    weights = dict.fromkeys(nodes, 1)
    mask = np.array([[True, False, True, False, False, False]])
    assert ref.eligible_edges(parent, mask) == [(1, 2)]
    assert ref.optimum(nodes, parent, weights, 2, "min_range", mask) == 2
    with pytest.raises(ValueError, match="infeasible"):
        ref.optimum(nodes, parent, weights, 3, "min_range", mask)


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_divider_mask_exhaustive(objective):
    func = raster_function(objective)
    rng = np.random.default_rng(211)
    for dirs, nodata, partition_mask in cases():
        nodes, parent = ref.d8_forest(dirs, nodata, partition_mask)
        roots = len(nodes) - len(parent)
        weights = rng.integers(0, 10, dirs.shape, dtype=np.int64)
        expected_weights = ref.node_weights(nodes, parent, weights)
        for divider_mask in (
            np.ones(dirs.shape, dtype=bool),
            rng.random(dirs.shape) < 0.5,
            np.zeros(dirs.shape, dtype=bool),
        ):
            capacity = roots + len(ref.eligible_edges(parent, divider_mask))
            for q in range(roots, capacity + 1):
                result = func(
                    dirs,
                    q,
                    return_labels=True,
                    nodata=nodata,
                    weights=weights,
                    partition_mask=partition_mask,
                    divider_mask=divider_mask,
                )
                check_result(
                    result,
                    dirs,
                    nodes,
                    parent,
                    expected_weights,
                    q,
                    objective,
                    divider_mask=divider_mask,
                )
            with pytest.raises(ValueError):
                func(
                    dirs,
                    capacity + 1,
                    nodata=nodata,
                    weights=weights,
                    partition_mask=partition_mask,
                    divider_mask=divider_mask,
                )


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_divider_mask_shape(objective):
    func = raster_function(objective)
    with pytest.raises(ValueError):
        func(np.array([[5, 0]], dtype=np.uint8), 1, divider_mask=np.array([True, True]))


def test_reference_sparse_and_complement_masks():
    shape = (2, 3)
    marked = np.array([[True, False, False], [False, True, False]])
    for mask in (marked, [4, 0, 4], np.array([4, 0], dtype=np.uint32)):
        np.testing.assert_array_equal(ref.mask_membership(mask, shape), marked)
        np.testing.assert_array_equal(
            ref.mask_membership(mask, shape, "exclude"), ~marked
        )
    for mode in ("include", "exclude"):
        assert ref.mask_membership(None, shape, mode).all()
    assert not ref.mask_membership([], shape).any()
    assert ref.mask_membership([], shape, "exclude").all()


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
@pytest.mark.parametrize("mask_kind", ["dense", "sparse"])
def test_mask_representations_and_modes(objective, mask_kind):
    func = raster_function(objective)
    dirs = np.array([[6, 7, 8], [5, 0, 1], [4, 3, 2]], dtype=np.uint8)
    # Remove one leaf; allow cuts into the center only. Sparse arrays
    # may be unsorted and have duplicate indices. Test complementary
    # representations of the same effective selection.
    domain = np.ones(dirs.shape, dtype=bool)
    domain[0, 0] = False
    dividers = np.zeros(dirs.shape, dtype=bool)
    dividers[1, 1] = True
    nodes, parent = ref.d8_forest(dirs, mask=domain)
    weights = ref.node_weights(nodes, parent)
    capacity = len(nodes) - len(parent) + len(ref.eligible_edges(parent, dividers))

    def encode(membership, mode):
        marked = membership if mode == "include" else ~membership
        if mask_kind == "dense":
            return marked.copy()
        indices = np.flatnonzero(marked).astype(np.uint32)[::-1]
        return np.concatenate((indices, indices[:1]))

    for partition_mode in ("include", "exclude"):
        for divider_mode in ("include", "exclude"):
            partition_mask = encode(domain, partition_mode)
            divider_mask = encode(dividers, divider_mode)
            before_partition = partition_mask.copy()
            before_divider = divider_mask.copy()
            for q in (1, 3, capacity):
                result = func(
                    dirs,
                    q,
                    return_labels=True,
                    partition_mask=partition_mask,
                    partition_mask_mode=partition_mode,
                    divider_mask=divider_mask,
                    divider_mask_mode=divider_mode,
                )
                check_result(
                    result,
                    dirs,
                    nodes,
                    parent,
                    weights,
                    q,
                    objective,
                    divider_mask=dividers,
                )
            np.testing.assert_array_equal(partition_mask, before_partition)
            np.testing.assert_array_equal(divider_mask, before_divider)


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_empty_sparse_masks(objective):
    func = raster_function(objective)
    dirs = np.array([[5, 5, 0]], dtype=np.uint8)
    nodes, parent = ref.d8_forest(dirs)
    weights = ref.node_weights(nodes, parent)
    empty = np.array([], dtype=np.uint32)
    result = func(
        dirs,
        2,
        return_labels=True,
        partition_mask=empty,
        partition_mask_mode="exclude",
        divider_mask=empty,
        divider_mask_mode="exclude",
    )
    check_result(result, dirs, nodes, parent, weights, 2, objective)
    # Including no dividers permits only the original drainage tree.
    result = func(dirs, 1, return_labels=True, divider_mask=[])
    check_result(
        result,
        dirs,
        nodes,
        parent,
        weights,
        1,
        objective,
        divider_mask=np.zeros(dirs.shape, dtype=bool),
    )
    with pytest.raises(ValueError):
        func(dirs, 2, divider_mask=[])
    with pytest.raises(ValueError):
        func(dirs, 1, partition_mask=[])


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
@pytest.mark.parametrize("mask_name", ["partition_mask", "divider_mask"])
def test_invalid_sparse_masks(objective, mask_name):
    func = raster_function(objective)
    dirs = np.array([[5, 0]], dtype=np.uint8)
    for invalid in ([-1], [2], [0.5], np.array([[0, 1]])):
        with pytest.raises(ValueError):
            func(dirs, 1, **{mask_name: invalid})
    with pytest.raises(ValueError):
        func(dirs, 1, **{mask_name: [0], mask_name + "_mode": "invalid"})


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_undirected_graphs_only(objective):
    nx = pytest.importorskip("networkx")
    for forest in (False, True):
        func = graph_function(objective, forest)
        with pytest.raises(nx.NetworkXNotImplemented):
            func(nx.DiGraph([(0, 1), (1, 2)]), 2)
        with pytest.raises(nx.NetworkXNotImplemented):
            func(nx.MultiGraph([(0, 1), (1, 2)]), 2)


def test_reference_fractional_weights():
    dirs = np.array([[5, 5, 5, 0]], dtype=np.uint8)
    nodes, parent = ref.d8_forest(dirs)
    weights = ref.node_weights(
        nodes, parent, np.array([[0.5, 1.25, 0.5, 1.25]], dtype=np.float32)
    )
    assert weights == {
        0: Fraction(1, 2),
        1: Fraction(5, 4),
        2: Fraction(1, 2),
        3: Fraction(5, 4),
    }
    for obj in ref.OBJECTIVES:
        expected = Fraction(7, 4) if obj in ("min_max", "max_min") else 0
        assert ref.optimum(nodes, parent, weights, 2, obj) == expected
    decimal = np.array([[0.1, 0.2, 0.3, 0.4]], dtype=np.float64)
    assert ref.node_weights(nodes, parent, decimal)[0] == Fraction.from_float(0.1)


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_fractional_raster_weights(objective, dtype):
    func = raster_function(objective)
    dirs = np.array([[5, 5, 5, 5, 0]], dtype=np.uint8)
    nodes, parent = ref.d8_forest(dirs)
    for values in ([0.5, 1.25, 0.5, 1.25, 0.0], [0.1, 0.2, 0.3, 0.4, 0.5]):
        weights = np.array([values], dtype=dtype)
        expected = ref.node_weights(nodes, parent, weights)
        for q in (2, 3):
            result = func(dirs, q, return_labels=True, weights=weights)
            check_result(result, dirs, nodes, parent, expected, q, objective)


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
@pytest.mark.parametrize("forest", [False, True])
def test_fractional_graph_weights(objective, forest):
    nx = pytest.importorskip("networkx")
    func = graph_function(objective, forest)
    G = nx.path_graph(5)
    if forest:
        G = nx.disjoint_union(G, nx.path_graph(2))
    parent = {
        v: u for root in ([0, 5] if forest else [0]) for u, v in nx.bfs_edges(G, root)
    }
    for values in (
        [0.5, 1.25, 0.5, 1.25, 0.0, 0.5, 1.0],
        [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7],
    ):
        nx.set_node_attributes(G, {v: values[v] for v in G}, "w")
        weights = {v: Fraction.from_float(values[v]) for v in G}
        for q in (2, 3):
            parts = func(G, q, node_weight="w")
            assert len(parts) == q and set().union(*parts) == set(G)
            assert sum(map(len, parts)) == len(G)
            assert all(nx.is_connected(G.subgraph(p)) for p in parts)
            masses = [sum(weights[v] for v in part) for part in parts]
            assert ref.value(objective, masses) == ref.optimum(
                set(G), parent, weights, q, objective
            )


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
@pytest.mark.parametrize("forest", [False, True])
def test_graph_mask_modes(objective, forest):
    nx = pytest.importorskip("networkx")
    func = graph_function(objective, forest)
    # Heterogeneous node labels make canonicalizing edges by sorting invalid.
    labels = [("head", 0), "b", 2, ("middle", 3), "e", 5, "g", 7]
    G = nx.relabel_nodes(nx.path_graph(8), dict(enumerate(labels)))
    nx.set_node_attributes(G, {v: i + 1 for i, v in enumerate(labels)}, "w")
    selected = set(labels[:6]) if not forest else set(labels) - {labels[3]}
    H = G.subgraph(selected)
    parent = {
        v: u
        for component in nx.connected_components(H)
        for u, v in nx.bfs_edges(H, next(iter(component)))
    }
    allowed = {frozenset((labels[1], labels[2])), frozenset((labels[4], labels[5]))}
    all_edges = {frozenset(e) for e in G.edges}
    weights = {v: G.nodes[v]["w"] for v in selected}
    roots = nx.number_connected_components(H)
    capacity = roots + len(allowed)
    for partition_mode in ("include", "exclude"):
        for divider_mode in ("include", "exclude"):
            node_mask = list(
                selected if partition_mode == "include" else set(G) - selected
            )
            edge_mask = [
                tuple(e)
                for e in (allowed if divider_mode == "include" else all_edges - allowed)
            ]
            # Add reversed duplicates: order within an undirected edge is irrelevant.
            edge_mask += [edge[::-1] for edge in edge_mask]
            initial_nodes = node_mask.copy()
            initial_edges = edge_mask.copy()
            for q in range(roots, capacity + 1):
                parts = func(
                    G,
                    q,
                    node_weight="w",
                    partition_mask=node_mask,
                    partition_mask_mode=partition_mode,
                    divider_mask=edge_mask,
                    divider_mask_mode=divider_mode,
                )
                assert len(parts) == q and set().union(*parts) == selected
                assert sum(map(len, parts)) == len(selected)
                assert all(
                    isinstance(p, frozenset) and nx.is_connected(H.subgraph(p))
                    for p in parts
                )
                part_id = {v: i for i, part in enumerate(parts) for v in part}
                cuts = {
                    frozenset((u, v)) for u, v in H.edges if part_id[u] != part_id[v]
                }
                assert cuts <= allowed
                masses = [sum(weights[v] for v in p) for p in parts]
                assert masses == sorted(masses, reverse=objective != "max_min")
                assert ref.value(objective, masses) == ref.optimum(
                    selected, parent, weights, q, objective, allowed_edges=allowed
                )
            with pytest.raises(nx.NetworkXError):
                func(
                    G,
                    capacity + 1,
                    node_weight="w",
                    partition_mask=node_mask,
                    partition_mask_mode=partition_mode,
                    divider_mask=edge_mask,
                    divider_mask_mode=divider_mode,
                )
            assert node_mask == initial_nodes and edge_mask == initial_edges
            assert set(G) == set(labels) and G.number_of_edges() == 7


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_graph_mask_validation_and_single_tree_contract(objective):
    nx = pytest.importorskip("networkx")
    tree = graph_function(objective, False)
    forest = graph_function(objective, True)
    G = nx.path_graph(5)
    for func in (tree, forest):
        for kwargs in (
            {"partition_mask": [99]},
            {"divider_mask": [(0, 4)]},
            {"divider_mask": [(0,)]},
            {"partition_mask_mode": "invalid"},
            {"divider_mask_mode": "invalid"},
            {"partition_mask": []},
        ):
            with pytest.raises(nx.NetworkXError):
                func(G, 1, **kwargs)
        # Empty inclusion prohibits every cut; empty exclusion permits all.
        assert func(G, 1, divider_mask=[]) == [frozenset(G)]
        with pytest.raises(nx.NetworkXError):
            func(G, 2, divider_mask=[])
        parts = func(
            G,
            5,
            partition_mask=[],
            partition_mask_mode="exclude",
            divider_mask=[],
            divider_mask_mode="exclude",
        )
        assert set(parts) == {frozenset([v]) for v in G}
    # Removing an internal vertex splits the domain into two trees.
    with pytest.raises((nx.NetworkXError, nx.NotATree)):
        tree(G, 2, partition_mask=[2], partition_mask_mode="exclude")
    assert set(forest(G, 2, partition_mask=[2], partition_mask_mode="exclude")) == {
        frozenset([0, 1]),
        frozenset([3, 4]),
    }


@pytest.mark.parametrize("objective", ["min_max", "max_min"])
def test_graph_mask_edge_weights(objective):
    nx = pytest.importorskip("networkx")
    func = graph_function(objective, False)
    G = nx.path_graph(4)
    nx.set_edge_attributes(G, {(0, 1): 5, (1, 2): 11, (2, 3): 7}, "w")
    # The middle edge is the sole eligible cut. Edge weights in the two
    # mandatory groups must be retained, but the cut edge contributes zero.
    result = func(G, 2, edge_weight="w", divider_mask=[(2, 1)])
    assert set(result) == {frozenset([0, 1]), frozenset([2, 3])}
    masses = [G.subgraph(p).size(weight="w") for p in result]
    assert masses == ([7, 5] if objective == "min_max" else [5, 7])


def test_reference_undirected_divider_edges():
    nodes = {"a", ("b", 1), 2, "d"}
    parent = {"a": ("b", 1), ("b", 1): 2, 2: "d"}
    allowed = {frozenset((2, ("b", 1)))}
    for objective in ref.OBJECTIVES:
        expected = 2 if objective in ("min_max", "max_min") else 0
        assert (
            ref.optimum(
                nodes,
                parent,
                dict.fromkeys(nodes, 1),
                2,
                objective,
                allowed_edges=allowed,
            )
            == expected
        )


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_random_forest_against_exhaustive_oracle(objective):
    nx = pytest.importorskip("networkx")
    func = graph_function(objective, True)
    rng = np.random.default_rng(708)
    for _ in range(30):
        G = nx.random_labeled_tree(9, seed=int(rng.integers(2**31)))
        G.remove_edges_from([list(G.edges)[int(rng.integers(8))]])
        weights = {v: int(rng.integers(9)) for v in G}
        nx.set_node_attributes(G, weights, "w")
        parent = {
            v: u
            for component in nx.connected_components(G)
            for u, v in nx.bfs_edges(G, next(iter(component)))
        }
        allowed = {frozenset(e) for e in G.edges if rng.integers(4)}
        for q in range(2, 3 + len(allowed)):
            parts = func(G, q, node_weight="w", divider_mask=allowed)
            masses = [sum(weights[v] for v in p) for p in parts]
            assert len(parts) == q and set().union(*parts) == set(G)
            assert sum(map(len, parts)) == len(G)
            assert all(nx.is_connected(G.subgraph(p)) for p in parts)
            assert ref.value(objective, masses) == ref.optimum(
                set(G), parent, weights, q, objective, allowed_edges=allowed
            )


@pytest.mark.parametrize("objective", ["min_max", "max_min"])
def test_random_edge_weighted_forest(objective):
    from itertools import combinations

    nx = pytest.importorskip("networkx")
    func = graph_function(objective, True)
    rng = np.random.default_rng(709)
    for _ in range(30):
        G = nx.random_labeled_tree(9, seed=int(rng.integers(2**31)))
        G.remove_edge(*next(iter(G.edges)))
        nx.set_edge_attributes(G, {e: int(rng.integers(9)) for e in G.edges}, "w")
        allowed = [e for e in G.edges if rng.integers(4)]
        for q in range(2, len(allowed) + 3):

            def value(parts):
                return ref.value(
                    objective, [G.subgraph(p).size(weight="w") for p in parts]
                )

            optimum = (min if objective == "min_max" else max)(
                value(nx.connected_components(nx.restricted_view(G, [], cuts)))
                for cuts in combinations(allowed, q - 2)
            )
            parts = func(G, q, edge_weight="w", divider_mask=allowed)
            assert len(parts) == q and value(parts) == optimum


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_native_exact_weight_overflow(objective):
    func = raster_function(objective)
    dirs = np.array([[5, 0]], dtype=np.uint8)
    with pytest.raises(OverflowError):
        func(dirs, 1, weights=np.array([[2**63 + 1, 2**63]], dtype=np.uint64))
    with pytest.raises(OverflowError):
        func(dirs, 1, weights=np.array([[1.0, np.nextafter(0.0, 1.0)]]))
    # Excluded cells do not enter validation or exact scaling.
    result = func(
        dirs,
        1,
        return_labels=True,
        partition_mask=[1],
        weights=np.array([[np.nan, 3.0]]),
    )
    assert result.objective_value == ref.value(objective, [3])
    assert result.labels.tolist() == [[-1, 1]]


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_random_native_masked_forests(objective):
    func = raster_function(objective)
    rng = np.random.default_rng(12301)
    offsets = [
        (0, 0),
        (0, -1),
        (-1, -1),
        (-1, 0),
        (-1, 1),
        (0, 1),
        (1, 1),
        (1, 0),
        (1, -1),
    ]
    for _ in range(60):
        rank = rng.permutation(12).reshape(3, 4)
        dirs = np.zeros(rank.shape, dtype=np.uint8)
        for r, c in np.ndindex(rank.shape):
            choices = [
                d
                for d, (dr, dc) in enumerate(offsets)
                if 0 <= r + dr < 3
                and 0 <= c + dc < 4
                and rank[r + dr, c + dc] < rank[r, c]
            ]
            if choices:
                dirs[r, c] = rng.choice(choices)
        domain = rng.random(rank.shape) > 0.15
        dividers = rng.random(rank.shape) > 0.3
        nodes, parent = ref.d8_forest(dirs, mask=domain)
        if not nodes:
            continue
        weights = rng.integers(0, 12, rank.shape, dtype=np.uint64)
        roots = len(nodes) - len(parent)
        for q in range(roots, roots + len(ref.eligible_edges(parent, dividers)) + 1):
            result = func(
                dirs,
                q,
                return_labels=True,
                weights=weights,
                partition_mask=np.flatnonzero(~domain),
                partition_mask_mode="exclude",
                divider_mask=dividers,
            )
            check_result(
                result,
                dirs,
                nodes,
                parent,
                ref.node_weights(nodes, parent, weights),
                q,
                objective,
                divider_mask=dividers,
            )


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_native_near_uint64_total(objective):
    func = raster_function(objective)
    # Nontrivial choices with W close to UINT64_MAX. Scaled deviations
    # exceed 64 bits, and squared penalties require 128-bit arithmetic.
    dirs = np.array([[5, 0, 1, 255, 5, 0], [3, 3, 3, 255, 3, 3]], dtype=np.uint8)
    weights = np.array(
        [
            [2**61 + 1, 2**62, 2**60, 0, 2**60, 2**61],
            [2**59, 2**58, 2**60, 0, 2**59, 2**58],
        ],
        dtype=np.uint64,
    )
    nodes, parent = ref.d8_forest(dirs, 255)
    for q in (3, 4, 5, 6):
        result = func(
            dirs, np.int64(q), return_labels=True, nodata=255, weights=weights
        )
        check_result(
            result,
            dirs,
            nodes,
            parent,
            ref.node_weights(nodes, parent, weights),
            q,
            objective,
        )


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_native_common_positive_power_of_two(objective):
    func = raster_function(objective)
    dirs = np.array([[5, 5, 5, 0]], dtype=np.uint8)
    nodes, parent = ref.d8_forest(dirs)
    for weights in (
        np.array([[2**63, 2**63, 2**62, 2**62]], dtype=np.uint64),
        np.array([[2.0**100, 2.0**101, 2.0**102, 2.0**100]]),
        np.array([[2.0**1023, 2.0**1022, 2.0**1023, 2.0**1022]]),
    ):
        for q in (1, 2, 3, 4):
            result = func(dirs, q, return_labels=True, weights=weights)
            check_result(
                result,
                dirs,
                nodes,
                parent,
                ref.node_weights(nodes, parent, weights),
                q,
                objective,
            )


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_native_cuts_only(objective):
    func = raster_function(objective)
    rng = np.random.default_rng(3416)
    for dirs, nodata, domain in cases():
        nodes, parent = ref.d8_forest(dirs, nodata, domain)
        weights = rng.integers(0, 9, dirs.shape, dtype=np.int64) / 4
        divider = rng.random(dirs.shape) > 0.25
        roots = len(nodes) - len(parent)
        for q in range(roots, roots + len(ref.eligible_edges(parent, divider)) + 1):
            kwargs = dict(
                nodata=nodata,
                weights=weights,
                partition_mask=domain,
                divider_mask=divider,
            )
            full = func(dirs, q, return_labels=True, **kwargs)
            cuts = func(dirs, q, **kwargs)
            assert cuts.labels is None
            assert np.array_equal(cuts.cut_edges, full.cut_edges)
            assert np.array_equal(cuts.divider_cells, full.divider_cells)
            assert list(cuts.partition_weights) == list(full.partition_weights)
            assert (
                cuts.objective_value
                == cuts.lower_bound
                == cuts.upper_bound
                == full.objective_value
            )


def test_raster_api_contract():
    """Keep the named entry points, defaults and result fields stable."""
    from dataclasses import fields
    from inspect import signature

    import richdem
    from richdem.partitioning import PartitionResult

    raster_signature = (
        "(flowdirs, q, nodata=None, weights=None, *, "
        "partition_mask=None, partition_mask_mode='include', "
        "divider_mask=None, divider_mask_mode='include', return_labels=False, root=None)"
    )
    for objective in ref.OBJECTIVES:
        raster = getattr(richdem, objective + "_partition_from_d8")
        assert str(signature(raster)) == raster_signature
        result = raster(np.array([[5, 0]], dtype=np.uint8), 2)
        assert isinstance(result, PartitionResult)
        assert result.labels is None
        assert result.cut_edges.tolist() == [[0, 1]]
        assert result.divider_cells.tolist() == [1]
        assert result.objective_value == result.lower_bound == result.upper_bound
    assert {field.name for field in fields(PartitionResult)} == {
        "labels",
        "cut_edges",
        "partition_weights",
        "objective_value",
        "lower_bound",
        "upper_bound",
    }


def test_exact_large_objective_value():
    import richdem as rd

    dirs = np.array([[5, 0]], dtype=np.uint8)
    weights = np.array([[2**64 - 1, 0]], dtype=np.uint64)
    result = rd.min_sum_squared_dev_partition_from_d8(dirs, 2, weights=weights)
    assert result.objective_value == Fraction((2**64 - 1) ** 2, 2)
    assert result.lower_bound == result.upper_bound == result.objective_value


def test_graph_api_contract():
    from inspect import signature

    masks = (
        "*, partition_mask=None, partition_mask_mode='include', "
        "divider_mask=None, divider_mask_mode='include')"
    )
    for objective in ref.OBJECTIVES:
        for forest in (False, True):
            graph = graph_function(objective, forest)
            edge = "edge_weight=None, " if objective in ("min_max", "max_min") else ""
            assert str(signature(graph)) == "(T, q, node_weight=None, " + edge + masks


@pytest.mark.parametrize("argument", ["flowdirs", "weights", "partition_mask", "divider_mask"])
def test_reject_masked_arrays(argument):
    dirs = np.array([[5, 5, 5, 0]], dtype=np.uint8)
    args = {"flowdirs": dirs}
    data = dirs if argument == "flowdirs" else np.ones_like(dirs, dtype=bool)
    if argument == "weights":
        data = [[1, 1000, 1, 1]]
    args[argument] = np.ma.array(data, mask=[[False, True, False, False]])
    with pytest.raises(TypeError, match="MaskedArray"):
        raster_function("min_max")(q=2, **args)


@pytest.mark.parametrize("sparse", [False, True])
def test_pickled_masks(sparse):
    dirs = np.array([[5, 5, 5, 0]], dtype=np.uint8)
    domain = np.ones_like(dirs, dtype=bool)
    dividers = np.array([[False, True, False, False]])
    if sparse:
        domain = np.flatnonzero(domain).astype(np.uint32)
        dividers = np.flatnonzero(dividers).astype(np.uint32)
    domain, dividers = pickle.loads(pickle.dumps((domain, dividers)))
    result = raster_function("min_max")(dirs, 2, partition_mask=domain, divider_mask=dividers)
    assert result.cut_edges.tolist() == [[0, 1]]
    assert result.objective_value == 3


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_noncanonical_boolean_masks(objective):
    func = raster_function(objective)
    dirs = np.array([[5, 5, 5, 0]], dtype=np.uint8)
    raw = np.array([[255, 0, 0, 0]], dtype=np.uint8)
    result = func(
        dirs, 1, partition_mask=raw.view(bool),
        partition_mask_mode="exclude", return_labels=True,
    )
    assert result.labels.tolist() == [[-1, 1, 1, 1]]
    blocked = np.array([[0, 255, 0, 2]], dtype=np.uint8)
    result = func(
        dirs, 2, divider_mask=blocked.view(bool), divider_mask_mode="exclude"
    )
    assert result.cut_edges.tolist() == [[1, 2]]
    assert blocked.tolist() == [[0, 255, 0, 2]]


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_float32_directions_round_nodata(objective):
    func = raster_function(objective)
    dirs = np.array([[5, -9999.1, 0]], dtype=np.float32)
    result = func(dirs, 2, nodata=np.float64(-9999.1), return_labels=True)
    assert result.labels[0, 1] == -1
    assert sorted(result.labels[0]) == [-1, 1, 2]


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_partition_weight_array_exact_units(objective):
    func = raster_function(objective)
    dirs = np.array([[5, 0]], dtype=np.uint8)
    for values, dtype, expected in (
        ([1, 4], np.uint64, 5),
        ([2, 4], np.uint64, 6),
        ([0.25, 0.5], object, Fraction(3, 4)),
        ([2**63, 2**63], object, 2**64),
        ([2.0**100, 2.0**100], object, 2**101),
    ):
        masses = func(dirs, 1, weights=np.array([values])).partition_weights
        assert isinstance(masses, np.ndarray)
        assert masses.dtype == dtype
        assert masses.max() == expected


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_fractional_weight_limit_is_explicit(objective):
    func = raster_function(objective)
    assert "uint64" in func.__doc__
    dirs = np.array([[5, 5, 0]], dtype=np.uint8)
    # Scaling by 2**63 gives 2**63 + 2**63 + 1, beyond uint64.
    weights = np.array([[1.0, 1.0, 2.0**-63]])
    with pytest.raises(OverflowError, match="uint64.*integer units.*float32"):
        func(dirs, 2, weights=weights)


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_rooted_river_system(objective):
    func = raster_function(objective)
    # Cell 6 drains into 7 and then 8. Seven neighbors drain into 6.
    dirs = np.array([[6, 7, 8, 7, 7], [5, 5, 5, 5, 0], [4, 3, 2, 3, 3]], np.uint8)
    original = dirs.copy()
    nodes = {0, 1, 2, 5, 6, 10, 11, 12}
    parent = {0: 6, 1: 6, 2: 6, 5: 6, 10: 6, 11: 6, 12: 6}
    weights = np.full(dirs.shape, np.nan)
    for v in nodes:
        weights.flat[v] = v + 1
    expected = {v: v + 1 for v in nodes}
    for q in range(1, len(nodes) + 1):
        result = func(dirs, q, root=(1, 1), weights=weights, return_labels=True)
        check_result(result, dirs, nodes, parent, expected, q, objective)
        flat = func(dirs, q, root=np.int64(6), weights=weights)
        assert flat.labels is None
        np.testing.assert_array_equal(flat.cut_edges, result.cut_edges)
    np.testing.assert_array_equal(dirs, original)


@pytest.mark.parametrize("objective", ref.OBJECTIVES)
def test_root_with_masks_and_nodata(objective):
    func = raster_function(objective)
    dirs = np.array([[5, 5, 5, 5, 5, 5, 0]], dtype=np.uint8)
    result = func(
        dirs, 2, root=5, partition_mask=[1], partition_mask_mode="exclude",
        divider_mask=[4], return_labels=True,
    )
    assert result.cut_edges.tolist() == [[3, 4]]
    assert sorted(result.partition_weights) == [2, 2]
    assert result.labels[0, [0, 1, 6]].tolist() == [-1, -1, -1]
    dirs[0, 1] = 255
    other = func(dirs, 2, root=(0, 5), nodata=255, return_labels=True)
    np.testing.assert_array_equal(other.labels, result.labels)
    assert func(dirs, 1, root=0, nodata=255).partition_weights.tolist() == [1]
    with pytest.raises(ValueError):
        func(dirs, 5, root=5, nodata=255)


def test_root_validation_and_unrelated_cycles():
    func = raster_function("min_max")
    dirs = np.array([[5, 1, 5, 0, 255]], dtype=np.uint8)
    assert func(dirs, 1, root=3, nodata=255).partition_weights.tolist() == [2]
    with pytest.raises(ValueError, match="cycle"):
        func(dirs, 1, root=0, nodata=255)
    with pytest.raises(ValueError, match="root"):
        func(dirs, 1, root=3, partition_mask=[2])
    for root in (-1, 5, 4, True, 2.0, (1, 0), (0, 5), (0, -1), (0,), (False, 1)):
        with pytest.raises(ValueError, match="root"):
            func(dirs, 1, root=root, nodata=255)


def test_root_coordinate_sequences():
    func = raster_function("min_max")
    dirs = np.array([[5, 5, 0]], dtype=np.uint8)
    for root in ([0, 2], np.argwhere(dirs == 0)[0], range(2)):
        result = func(dirs, 1, root=root)
        assert result.partition_weights.tolist() == [int(root[1]) + 1]
    for root in ([True, 2], [0], [0, 3], np.array(1), np.array([[0, 2]]),
                 np.array([0.0, 2.0]), "02", bytes([0, 2])):
        with pytest.raises(ValueError, match="root"):
            func(dirs, 1, root=root)
    with pytest.raises(TypeError, match="root"):
        func(dirs, 1, root=np.ma.array([0, 2], mask=[False, True]))


def test_root_limits_direction_validation():
    func = raster_function("min_max")
    dirs = np.array([[5, 77, 5, 0]], dtype=np.uint8)
    for root in (None, 1):
        with pytest.raises(ValueError, match="invalid D8 direction"):
            func(dirs, 1, root=root)
    result = func(dirs, 1, root=3, return_labels=True)
    assert result.partition_weights.tolist() == [2]
    assert result.labels.tolist() == [[-1, -1, 1, 1]]

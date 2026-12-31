"""Exact connected tree and forest partitioning for NetworkX graphs.

Requires NetworkX with the tree equipartition extensions (PRs #1 and #3
on the RichDEM author's fork). Native RichDEM does not depend on NetworkX.
"""

from fractions import Fraction
from math import isqrt, lcm
from numbers import Integral

try:
    import networkx as nx
    from networkx.algorithms.tree.equipartition import (
        _Tree,
        _first_true,
        _lower_envelope,
    )
    from networkx.algorithms.tree.minmax_partitioning import (
        _weight,
        _minmax_probe,
        _maxmin_probe,
    )
except ImportError as exc:
    raise ImportError(
        "richdem.networkx requires the r-barnes/networkx fork on branch "
        "feature/tree-equipartition (PR #3, including PR #1). "
        "Raster partitioning does not require NetworkX."
    ) from exc


def _integer_weights(values):
    values = {k: _weight(w) for k, w in values.items()}
    if all(isinstance(w, int) for w in values.values()):
        return values
    values = {
        k: (
            Fraction(*w.as_integer_ratio())
            if hasattr(w, "as_integer_ratio")
            else Fraction(w)
        )
        for k, w in values.items()
    }
    scale = lcm(*(w.denominator for w in values.values()))
    # A common positive factor preserves all six objectives.
    return {k: int(w * scale) for k, w in values.items()}


def _mask(mask, mode, normalize):
    if mode not in ("include", "exclude"):
        raise nx.NetworkXError("mask mode must be 'include' or 'exclude'")
    if mask is None:
        return lambda item: True
    try:
        marked = {normalize(item) for item in mask}
    except (TypeError, ValueError) as err:
        raise nx.NetworkXError("invalid mask") from err
    return lambda item: (item in marked) == (mode == "include")


def _quotient(
    G,
    forest,
    node_weight,
    edge_weight,
    partition_mask,
    partition_mask_mode,
    divider_mask,
    divider_mask_mode,
):
    if G.is_directed() or G.is_multigraph():
        raise nx.NetworkXNotImplemented("requires a simple undirected graph")
    if not (nx.is_forest(G) if forest else nx.is_tree(G)):
        raise nx.NotATree(
            "input must be a forest" if forest else "input must be a tree"
        )
    if node_weight is not None and edge_weight is not None:
        raise nx.NetworkXError("specify at most one weight attribute")

    def node(v):
        if v not in G:
            raise nx.NetworkXError("unknown masked node")
        return v

    def edge(pair):
        u, v = pair
        if not G.has_edge(u, v):
            raise nx.NetworkXError("unknown masked edge")
        return frozenset((u, v))

    selected = _mask(partition_mask, partition_mask_mode, node)
    eligible = _mask(divider_mask, divider_mask_mode, edge)
    H = G.subgraph([v for v in G if selected(v)])
    if not H or (not forest and not nx.is_connected(H)):
        raise nx.NetworkXError("selected domain must be a nonempty tree or forest")
    allowed = [(u, v) for u, v in H.edges if eligible(frozenset((u, v)))]
    groups = list(nx.connected_components(nx.restricted_view(H, [], allowed)))
    owner = {v: i for i, group in enumerate(groups) for v in group}
    Q = nx.Graph()
    Q.add_nodes_from(range(len(groups)), weight=0)
    Q.add_edges_from((owner[u], owner[v], {"weight": 0}) for u, v in allowed)
    if edge_weight is None:
        weights = _integer_weights(
            {v: 1 if node_weight is None else H.nodes[v].get(node_weight, 1) for v in H}
        )
        for v, w in weights.items():
            Q.nodes[owner[v]]["weight"] += w
    else:
        weights = _integer_weights(
            {(u, v): d.get(edge_weight, 1) for u, v, d in H.edges(data=True)}
        )
        for (u, v), w in weights.items():
            a, b = owner[u], owner[v]
            if a == b:
                Q.nodes[a]["weight"] += w
            else:
                Q[a][b]["weight"] = w
    return Q, groups


class _Forest:
    def __init__(self, G, q):
        self.G = G
        self.q = q
        self.trees = []
        self.edges = {}
        self.weights = dict(G.nodes(data="weight"))
        for component in nx.connected_components(G):
            root = next(iter(component))
            parent = {v: u for u, v in nx.bfs_edges(G, root)}
            tree = _Tree(root, parent, {v: self.weights[v] for v in component})
            self.trees.append(tree)
            self.edges.update({v: G[v][u]["weight"] for v, u in parent.items()})
        self.r = len(self.trees)
        self.W = sum(self.weights.values()) + sum(self.edges.values())

    def parts(self, cuts):
        return list(nx.connected_components(nx.restricted_view(self.G, [], cuts)))

    def mass(self, part):
        return sum(self.weights[v] for v in part) + sum(
            self.G[u][v]["weight"] for u, v in self.G.subgraph(part).edges
        )

    def masses(self, cuts):
        return [self.mass(part) for part in self.parts(cuts)]

    def upper(self, U):
        if U < max(self.weights.values()):
            return None
        cuts = []
        for t in self.trees:
            c, _ = _minmax_probe(
                t.root, t.children, t.weights, self.edges, len(t.weights), U
            )
            cuts.extend(c)
        remaining = self.q - self.r - len(cuts)
        if remaining < 0:
            return None
        cut = set(cuts)
        for t in self.trees:
            for e in t.parent.items():
                if remaining and e not in cut:
                    cuts.append(e)
                    remaining -= 1
        return cuts

    def lower(self, L):
        cuts = []
        remaining = self.q - self.r
        for t in self.trees:
            c, _ = _maxmin_probe(t.parent, t.weights, self.edges, 1, L)
            if c is None:
                return None
            # The root remainder may be too light; in that case one cut
            # must be removed. All prefixes up to this capacity are valid.
            full, _ = _maxmin_probe(t.parent, t.weights, self.edges, len(c) + 1, L)
            take = min(remaining, len(c) - (full is None))
            cuts.extend(c[:take])
            remaining -= take
        return cuts if remaining == 0 else None

    def extremes(self):
        U = _first_true(
            max(self.weights.values()), self.W, lambda x: self.upper(x) is not None
        )
        L = _first_true(0, self.W // self.q + 1, lambda x: self.lower(x) is None) - 1
        return U, L, self.upper(U), self.lower(L)

    def solve(self, L, U, witness=False):
        """Allocate the global part count among trees sharing one window."""
        L = max(0, L)
        if L > U or not self.q * L <= self.W <= self.q * U:
            return None if witness else False
        if L == 0 or U >= self.W:
            cuts = self.upper(U) if L == 0 else self.lower(L)
            return cuts if witness else cuts is not None
        counts = {0: None}
        stages = []
        for i, t in enumerate(self.trees):
            W = t.total[t.root]
            low = max(1, (W + U - 1) // U)
            high = min(len(t.weights), W // L, self.q - self.r + 1)
            following = {}
            for k in range(low, high + 1):
                if t.solve(k, L, U):
                    for n in counts:
                        if n + k <= self.q - (self.r - i - 1):
                            following[n + k] = k
            counts = following
            if not counts:
                break
            if witness:
                stages.append(counts)
        if self.q not in counts or (witness and len(stages) != self.r):
            return None if witness else False
        if not witness:
            return True
        cuts, n = [], self.q
        for t, stage in zip(reversed(self.trees), reversed(stages)):
            k = stage[n]
            cuts.extend(t.solve(k, L, U, True))
            n -= k
        return cuts

    def maxdev(self, bounds):
        M, m, a, b = bounds
        q, W = self.q, self.W

        def dev(cuts):
            return max(abs(q * x - W) for x in self.masses(cuts))

        incumbent = min((a, b), key=dev)
        lo, hi = max(q * M - W, W - q * m), dev(incumbent)
        if lo == hi:
            return incumbent

        def probe(d, witness=False):
            return self.solve((W - d + q - 1) // q, (W + d) // q, witness)

        return probe(_first_true(lo, hi, probe), True)

    def range(self, bounds, devcuts):
        M, m, a, b = bounds

        def spread(cuts):
            masses = self.masses(cuts)
            return max(masses) - min(masses)

        incumbent = min((a, b, devcuts), key=spread)
        best = spread(incumbent)
        D = max(abs(self.q * x - self.W) for x in self.masses(devcuts))
        bound = max(M - m, (D + self.q - 1) // self.q)
        lower, upper = max(0, M - best + 1), M
        while lower <= m and best > bound:
            limit = m + best - 1
            if upper > limit:
                break
            start, step = upper, 1
            while not self.solve(lower, upper):
                if upper == limit:
                    return incumbent
                start = upper + 1
                upper = min(limit, upper + step)
                step *= 2
            upper = _first_true(start, upper, lambda u: self.solve(lower, u))
            cuts = self.solve(lower, upper, True)
            value = spread(cuts)
            if value < best:
                best, incumbent = value, cuts
            lower = max(lower + 1, upper - best + 1)
        return incumbent

    def additive(self, incumbent, squared):
        q, W = self.q, self.W

        def cost(x):
            d = q * x - W
            return d * d if squared else max(0, d)

        E = sum(map(cost, self.masses(incumbent)))
        if E == 0:
            return incumbent
        dmax = isqrt(E * (q - 1) // q) if squared else E
        L, U = max(0, (W - dmax + q - 1) // q), (W + dmax) // q
        capacity = q - self.r + 1

        def initial(B):
            return {(0, B): (0, None)} if B <= U else {}

        def merge(table, child, B, edge):
            closed = {}
            for (j, y), (b, pb) in child.items():
                value = b + cost(y)
                if value < closed.get(j, (E,))[0]:
                    closed[j] = value, pb
            merged = {}

            def retain(k, x, value, pointer):
                if k < capacity and x <= U and value < merged.get((k, x), (E,))[0]:
                    merged[k, x] = value, pointer

            for (i, x), (a, pa) in table.items():
                for (j, y), (b, pb) in child.items():
                    retain(i + j, x + y, a + b, (pa, pb, None))
                for j, (b, pb) in closed.items():
                    retain(i + j + 1, x, a + b, (pa, pb, edge))
            return _lower_envelope(merged, q, W, W - B, U, squared)

        totals = {0: (0, None)}
        for i, t in enumerate(self.trees):
            tables, _ = t.fold(L, initial, merge)
            closed = {}
            for (k, x), (a, p) in tables[t.root].items():
                value = a + cost(x)
                if value < closed.get(k + 1, (E,))[0]:
                    closed[k + 1] = value, p
            following = {}
            for n, (a, pa) in totals.items():
                for k, (b, pb) in closed.items():
                    if n + k <= q - (self.r - i - 1):
                        if a + b < following.get(n + k, (E,))[0]:
                            following[n + k] = a + b, (pa, pb, None)
            totals = following
        if q not in totals:
            return incumbent
        stack, cuts = [totals[q][1]], []
        while stack:
            pointer = stack.pop()
            if pointer is not None:
                a, b, edge = pointer
                stack.extend((a, b))
                if edge is not None:
                    cuts.append(edge)
        return cuts

    def partition(self, objective):
        if self.q == self.r:
            cuts = []
        elif self.q == len(self.G) or self.W == 0:
            cuts = list(self.G.edges)[: self.q - self.r]
        elif objective == "min_max":
            U = _first_true(
                max(self.weights.values()), self.W, lambda x: self.upper(x) is not None
            )
            cuts = self.upper(U)
        elif objective == "max_min":
            L = (
                _first_true(0, self.W // self.q + 1, lambda x: self.lower(x) is None)
                - 1
            )
            cuts = self.lower(L)
        else:
            bounds = self.extremes()
            cuts = self.maxdev(bounds)
            if objective == "min_range":
                cuts = self.range(bounds, cuts)
            elif objective != "min_max_abs_dev":
                cuts = self.additive(cuts, objective == "min_sum_squared_dev")
        return sorted(self.parts(cuts), key=self.mass, reverse=objective != "max_min")


def _partition(
    G,
    q,
    objective,
    forest,
    node_weight,
    edge_weight,
    partition_mask,
    partition_mask_mode,
    divider_mask,
    divider_mask_mode,
):
    # Unit-weight trees need neither integer rescaling nor contraction.
    # The fork checks tree type and partition count on the original graph.
    if (
        not forest
        and objective != "max_min"
        and node_weight is None
        and edge_weight is None
        and partition_mask is None
        and divider_mask is None
        and partition_mask_mode == divider_mask_mode == "include"
    ):
        return getattr(nx, objective + "_tree_partition")(G, q)

    Q, groups = _quotient(
        G,
        forest,
        node_weight,
        edge_weight,
        partition_mask,
        partition_mask_mode,
        divider_mask,
        divider_mask_mode,
    )
    r = nx.number_connected_components(Q)
    if isinstance(q, bool) or not isinstance(q, Integral) or not r <= q <= len(Q):
        raise nx.NetworkXError(f"q must be an integer in [{r}, {len(Q)}]")
    q = int(q)
    if r == 1 and edge_weight is None:
        parts = getattr(nx, objective + "_tree_partition")(Q, q, node_weight="weight")
    else:
        parts = _Forest(Q, q).partition(objective)
    return [frozenset(v for i in part for v in groups[i]) for part in parts]


def _entry_point(objective, forest):
    """Give each objective the corresponding upstream-compatible signature."""

    def node_partition(
        T,
        q,
        node_weight=None,
        *,
        partition_mask=None,
        partition_mask_mode="include",
        divider_mask=None,
        divider_mask_mode="include",
    ):
        return _partition(
            T,
            q,
            objective,
            forest,
            node_weight,
            None,
            partition_mask,
            partition_mask_mode,
            divider_mask,
            divider_mask_mode,
        )

    def edge_partition(
        T,
        q,
        node_weight=None,
        edge_weight=None,
        *,
        partition_mask=None,
        partition_mask_mode="include",
        divider_mask=None,
        divider_mask_mode="include",
    ):
        return _partition(
            T,
            q,
            objective,
            forest,
            node_weight,
            edge_weight,
            partition_mask,
            partition_mask_mode,
            divider_mask,
            divider_mask_mode,
        )

    function = edge_partition if objective in ("min_max", "max_min") else node_partition
    domain = "forest" if forest else "tree"
    function.__name__ = function.__qualname__ = f"{objective}_{domain}_partition"
    function.__doc__ = (
        f"Partition an undirected {domain} into q connected parts ({objective})."
        "\n\n"
        "Node weights default to one; masks select allowed nodes and cut edges. "
        "Each mask mode is 'include' or 'exclude'; None is unrestricted."
    )
    return function


min_max_tree_partition = _entry_point("min_max", False)
max_min_tree_partition = _entry_point("max_min", False)
min_max_abs_dev_tree_partition = _entry_point("min_max_abs_dev", False)
min_range_tree_partition = _entry_point("min_range", False)
min_total_abs_dev_tree_partition = _entry_point("min_total_abs_dev", False)
min_sum_squared_dev_tree_partition = _entry_point("min_sum_squared_dev", False)
min_max_forest_partition = _entry_point("min_max", True)
max_min_forest_partition = _entry_point("max_min", True)
min_max_abs_dev_forest_partition = _entry_point("min_max_abs_dev", True)
min_range_forest_partition = _entry_point("min_range", True)
min_total_abs_dev_forest_partition = _entry_point("min_total_abs_dev", True)
min_sum_squared_dev_forest_partition = _entry_point("min_sum_squared_dev", True)

__all__ = [
    name
    for name in globals()
    if name.endswith("_partition") and not name.startswith("_")
]

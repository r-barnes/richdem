"""Tree solvers for stock NetworkX, pending upstream availability.

Adapted from r-barnes/networkx at c571508e8cb201e09e61e17507691fdf107a2f4b,
networkx/algorithms/tree/{minmax_partitioning,equipartition}.py.
See LICENSE-NetworkX.txt (BSD-3-Clause). No NetworkX dispatch registration.
"""

import math
import numbers
from fractions import Fraction
from itertools import islice
from math import isqrt, lcm

import networkx as nx


def _weight(w):
    """Validate a single weight; integers become exact Python ints."""
    if isinstance(w, numbers.Integral):
        w = int(w)  # fixed-width (e.g. numpy) integers could overflow
    if not (isinstance(w, numbers.Real) and 0 <= w < math.inf):
        raise nx.NetworkXError(
            f"weights must be finite and nonnegative real numbers, got {w!r}"
        )
    return w


def _rooted_weights(T, node_weight, edge_weight, *, exact=False):
    """Root `T` at an arbitrary node and read its weights.

    Returns ``(root, parent, node_w, edge_w)``.  `parent` maps every non-root
    node to its parent, in BFS order, so iterating it in reverse visits
    children before parents.  `node_w` maps every node to its weight and
    `edge_w` maps every non-root node to the weight of the edge to its parent.
    With `exact=True`, preserve validated real weights without float conversion.
    """
    if node_weight is not None and edge_weight is not None:
        raise nx.NetworkXError("Specify at most one of node_weight and edge_weight")
    if not nx.is_tree(T):
        raise nx.NotATree("input graph is not a tree")
    root = nx.utils.arbitrary_element(T)
    parent = {v: u for u, v in nx.bfs_edges(T, root)}
    if edge_weight is not None:
        weights = {v: _weight(T[v][u].get(edge_weight, 1)) for v, u in parent.items()}
    elif node_weight is not None:
        weights = {v: _weight(d.get(node_weight, 1)) for v, d in T.nodes(data=True)}
    else:
        return root, parent, dict.fromkeys(T, 1), dict.fromkeys(parent, 0)

    if not exact and not all(isinstance(w, int) for w in weights.values()):
        try:
            weights = {v: float(w) for v, w in weights.items()}
            math.fsum(weights.values())
        except OverflowError as err:
            raise nx.NetworkXError("total tree weight overflowed") from err

    if edge_weight is not None:
        return root, parent, dict.fromkeys(T, 0), weights
    return root, parent, weights, dict.fromkeys(parent, 0)


def _part_weight(part, parent, node_w, edge_w):
    """Weight of a part under the selected weighting.

    `parent`, `node_w` and `edge_w` are as returned by `_rooted_weights`.
    """
    return sum(node_w[v] for v in part) + sum(
        edge_w[v] for v in part if parent.get(v) in part
    )


def _search(probe, cuts, good, limit):
    """Return the cuts of an optimal partition.

    `cuts` is a list of ``(child, parent)`` edges whose removal gives a
    partition with objective value `good`, and `limit` bounds the optimum
    from the other side.  ``probe(threshold)`` returns either
    ``(cuts, achieved)`` if `threshold` is feasible, where `achieved` is at
    least as good as `threshold`, or ``(None, bound)`` otherwise, where `bound`
    is a tighter limit on the optimum.  A feasible probe can achieve the
    threshold exactly. An infeasible probe moves `limit` strictly past it.
    """
    while good != limit:
        gap = limit - good
        mid = good + (gap // 2 if isinstance(gap, int) else gap / 2)
        if mid == good:
            mid = limit
        new_cuts, value = probe(mid)
        if new_cuts is None:
            limit = value
        else:
            cuts, good = new_cuts, value
    return cuts


def _sorted_parts(T, cuts, parent, node_w, edge_w, reverse):
    """Remove the edges `cuts` from `T` and return the parts sorted by weight.

    The parts are frozensets of nodes, heaviest first if `reverse` is true.
    `parent`, `node_w` and `edge_w` are as returned by `_rooted_weights`.
    """
    parts = map(frozenset, nx.connected_components(nx.restricted_view(T, [], cuts)))
    return sorted(
        parts,
        key=lambda part: _part_weight(part, parent, node_w, edge_w),
        reverse=reverse,
    )


def _validate_q(T, q):
    """Raise unless `q` is an integer between 1 and the number of nodes."""
    if isinstance(q, bool) or not isinstance(q, numbers.Integral):
        raise nx.NetworkXError("q must be an integer")
    if not 1 <= q <= len(T):
        raise nx.NetworkXError(f"q must satisfy 1 <= q <= {len(T)}, got {q}")


def _children(root, parent):
    """Children in breadth-first order (root first)."""
    children = {root: []}
    for v, u in parent.items():
        children[u].append(v)
        children[v] = []
    return children


def _extend_cuts(parent, cuts, q):
    # Splitting parts further cannot increase the maximum weight.
    cut = set(cuts)
    cuts.extend(
        islice((e for e in parent.items() if e not in cut), q - 1 - len(cuts))
    )
    return cuts


def _minmax_probe(root, children, node_w, edge_w, q, threshold, total=None):
    """Greedy upper-bound oracle, optionally skipping subtrees that fit."""
    if total is None:
        order = children
    else:
        order = [root]
        for v in order:
            order.extend(c for c in children[v] if total[c] > threshold)
    part = {}
    cuts = []
    rejected = math.inf
    for v in reversed(order):
        cs = children[v]
        if total is not None:
            for c in cs:
                if c not in part:
                    part[c] = total[c]
        w = node_w[v]
        for c in sorted(cs, key=lambda c: part[c] + edge_w.get(c, 0)):
            merged = w + (part[c] + edge_w.get(c, 0))
            if merged <= threshold:
                w = merged
            else:
                cuts.append((c, v))
                rejected = min(rejected, merged)
        part[v] = w
    if len(cuts) < q:
        return cuts, max([part[root], *(part[c] for c, _ in cuts)])
    return None, rejected


def _maxmin_probe(parent, node_w, edge_w, q, threshold):
    """Greedy lower-bound oracle."""
    part = dict(node_w)
    cuts = []
    for v, u in reversed(parent.items()):
        if part[v] >= threshold:
            cuts.append((v, u))
        else:
            part[u] += part[v] + edge_w.get(v, 0)
            if part[u] == math.inf:
                raise nx.NetworkXError("total tree weight overflowed")
    heavy = [w for w in part.values() if w >= threshold]
    if len(heavy) >= q:
        return cuts, min(heavy)
    # Lowering the threshold above every light subtree preserves all cuts.
    return None, max((w for w in part.values() if w < threshold), default=0)


@nx.utils.not_implemented_for("directed")
@nx.utils.not_implemented_for("multigraph")
def min_max_tree_partition(T, q, node_weight=None, edge_weight=None):
    root, parent, node_w, edge_w = _rooted_weights(T, node_weight, edge_weight)
    _validate_q(T, q)

    children = _children(root, parent)

    def probe(threshold):
        return _minmax_probe(root, children, node_w, edge_w, q, threshold)

    cuts, whole = probe(math.inf)
    if whole == math.inf:
        raise nx.NetworkXError("total tree weight overflowed")
    cuts = _search(probe, cuts, whole, max(node_w.values()))
    _extend_cuts(parent, cuts, q)
    return _sorted_parts(T, cuts, parent, node_w, edge_w, reverse=True)


@nx.utils.not_implemented_for("directed")
@nx.utils.not_implemented_for("multigraph")
def max_min_tree_partition(T, q, node_weight=None, edge_weight=None):
    _, parent, node_w, edge_w = _rooted_weights(T, node_weight, edge_weight)
    _validate_q(T, q)

    def probe(threshold):
        return _maxmin_probe(parent, node_w, edge_w, q, threshold)

    # Cutting every edge is feasible; no part is heavier than the whole tree.
    cuts, lightest = probe(0)
    cuts = _search(probe, cuts, lightest, probe(math.inf)[1])
    # Merging parts cannot make the lightest part lighter, as long as the
    # root's part, the only one that may be light, is merged with another.
    # The last cut always borders the root's part, so undo the last cuts.
    return _sorted_parts(T, cuts[: q - 1], parent, node_w, edge_w, reverse=False)


def _compress(spans, width, upper):
    # Store only the endpoints of runs of attainable masses whose gaps
    # do not exceed the query width. Any window of that width intersects
    # a run iff it intersects an attainable mass in the run.
    result = []
    for lo, hi in sorted(spans):
        if lo > upper:
            break
        if result and lo <= result[-1][1] + width:
            a, b = result[-1]
            result[-1] = (a, max(b, hi))
        else:
            result.append((lo, hi))
    return result


def _hits(spans, lower, upper):
    return any(lo <= upper and hi >= lower for lo, hi in spans)


class _Tree:
    def __init__(self, root, parent, weights):
        self.weights = weights
        self.root = root
        self.parent = parent
        self.children = _children(root, parent)
        self.total = weights.copy()
        self.max_weight = max(weights.values())
        for v, u in reversed(parent.items()):
            self.total[u] += self.total[v]

    def contract(self, lower):
        """Keep subtrees that can contain a part of weight at least lower."""
        order = [self.root]
        children = {}
        for v in order:
            children[v] = [c for c in self.children[v] if self.total[c] >= lower]
            order.extend(children[v])
        return children

    def greedy(self, q, threshold, minmax):
        if minmax:
            return _minmax_probe(
                self.root, self.children, self.weights, {}, q, threshold, self.total
            )
        children = self.contract(threshold)
        parent = {c: v for v, cs in children.items() for c in cs}
        weights = {
            v: self.total[v] - sum(self.total[c] for c in cs)
            for v, cs in children.items()
        }
        cuts, value = _maxmin_probe(parent, weights, {}, q, threshold)
        # Contracted light subtrees may become cuttable at lower thresholds.
        return cuts, threshold - 1 if cuts is None else value

    def fold(self, lower, initial, merge, trace=False):
        """Fold rooted subtrees, retaining intermediate tables only for traceback."""
        children = self.contract(lower)
        tables = {}
        for v, cs in reversed(children.items()):
            B = self.total[v] - sum(self.total[c] for c in cs)
            table = initial(B)
            if trace:
                stages = [table]
            for c in cs:
                B += self.total[c]
                child = tables[c][-1] if trace else tables.pop(c)
                table = merge(table, child, B, (c, v))
                if trace:
                    stages.append(table)
            tables[v] = stages if trace else table
        return tables, children

    def solve(self, q, lower, upper, witness=False):
        """Return feasibility, or a cut list (None if infeasible)."""
        lower = max(0, lower)
        W = self.total[self.root]
        if lower > upper or not q * lower <= W <= q * upper:
            return None if witness else False
        if lower == 0 or upper >= W:
            minmax = lower == 0
            if minmax and upper < self.max_weight:
                return None if witness else False
            cuts, _ = self.greedy(q, upper if minmax else lower, minmax)
            if not witness:
                return cuts is not None
            if cuts is not None:
                return _extend_cuts(self.parent, cuts, q) if minmax else cuts[: q - 1]
            return None

        # Table: number of closed parts -> spans of possible open masses.
        def initial(w):
            return {0: [(w, w)]} if w <= upper else {}

        def merge(table, child, B, edge):
            candidates = {}
            for i, a in table.items():
                for j, b in child.items():
                    if i + j < q:
                        candidates.setdefault(i + j, []).extend(
                            (x + z, y + t) for x, y in a for z, t in b
                        )
                    if i + j + 1 < q and _hits(b, lower, upper):
                        candidates.setdefault(i + j + 1, []).extend(a)
            result = {}
            for k, spans in candidates.items():
                # Open mass and unprocessed mass must fund q-k parts.
                # Never clip a span.
                min_open = max(0, (q - k) * lower - (W - B))
                max_open = min(upper, (q - k) * upper - (W - B))
                kept = [
                    span
                    for span in _compress(spans, upper - lower, max_open)
                    if span[1] >= min_open
                ]
                if kept:
                    result[k] = kept
            return result

        tables, active = self.fold(lower, initial, merge, witness)
        final = tables[self.root][-1] if witness else tables[self.root]
        if not _hits(final.get(q - 1, []), lower, upper):
            return None if witness else False
        if not witness:
            return True

        # Recover a feasible open mass for each query. A keep first
        # recovers a parent mass, then shifts the child's query.
        cuts = []

        def recover(v, stage, k, lo, hi):
            if stage == 0:
                return tables[v][0][0][0][0]
            c = active[v][stage - 1]
            i, j, span = _transition(
                tables[v][stage - 1], tables[c][-1], k, lo, hi, lower, upper
            )
            if span is None:
                cuts.append((c, v))
                yield (c, len(active[c]), j, lower, upper)
                return (yield (v, stage - 1, i, lo, hi))
            a, b = span
            x = yield (v, stage - 1, i, lo - b, hi - a)
            return x + (yield (c, len(active[c]), j, lo - x, hi - x))

        # Explicit generator stack avoids Python's recursion limit.
        stack = [recover(self.root, len(active[self.root]), q - 1, lower, upper)]
        mass = None
        while stack:
            try:
                stack.append(recover(*stack[-1].send(mass)))
                mass = None
            except StopIteration as done:
                mass = done.value
                stack.pop()
        assert lower <= mass <= upper and len(cuts) == q - 1
        return cuts


def _transition(parent, child, k, lo, hi, lower, upper):
    for i, a in parent.items():
        j = k - i - 1
        if j in child and _hits(a, lo, hi) and _hits(child[j], lower, upper):
            return i, j, None
        j = k - i
        if j in child:
            for x, y in a:
                for z, t in child[j]:
                    if x + z <= hi and y + t >= lo:
                        return i, j, (z, t)
    return None


def _part_weights(tree, cuts):
    """Component weights using only paths between cut edges, not all vertices."""
    roots = {v for v, _ in cuts}
    roots.add(tree.root)
    masses = {v: tree.total[v] for v in roots}
    nearest = {v: v for v in roots}
    for v, _ in cuts:
        u = tree.parent[v]
        path = []
        while u not in nearest:
            path.append(u)
            u = tree.parent[u]
        ancestor = nearest[u]
        nearest.update(dict.fromkeys(path, ancestor))
        masses[ancestor] -= tree.total[v]
    return list(masses.values())


def _extreme_bounds(tree, q):
    W = tree.total[tree.root]

    def upper_probe(x):
        return tree.greedy(q, x, True)

    def lower_probe(x):
        return tree.greedy(q, x, False)

    a = _search(upper_probe, [], W, max(tree.max_weight, (W + q - 1) // q))
    _extend_cuts(tree.parent, a, q)
    b = _search(
        lower_probe,
        list(reversed(tree.parent.items())),
        min(tree.weights.values()),
        W // q,
    )
    b = b[: q - 1]
    return max(_part_weights(tree, a)), min(_part_weights(tree, b)), a, b


def _first_true(lo, hi, probe):
    """First feasible integer in [lo, hi], given a feasible hi."""
    while lo < hi:
        mid = (lo + hi) // 2
        if probe(mid):
            hi = mid
        else:
            lo = mid + 1
    return lo


def _maxdev_cuts(tree, q, bounds=None):
    W = tree.total[tree.root]
    M, m, a, b = _extreme_bounds(tree, q) if bounds is None else bounds
    lo = max(q * M - W, W - q * m)

    def deviation(cuts):
        return max(abs(q * x - W) for x in _part_weights(tree, cuts))

    incumbent = min((a, b), key=deviation)
    hi = deviation(incumbent)
    if lo == hi:
        return incumbent

    # Component weights are integral, so round the two endpoints inward.
    # This avoids constructing another copy of the tree with scaled weights.
    def probe(d, witness=False):
        return tree.solve(q, (W - d + q - 1) // q, (W + d) // q, witness)

    return probe(_first_true(lo, hi, probe), True)


def _range_cuts(tree, q):
    M, m, a, b = _extreme_bounds(tree, q)
    devcuts = _maxdev_cuts(tree, q, (M, m, a, b))

    def spread(cuts):
        weights = _part_weights(tree, cuts)
        return max(weights) - min(weights)

    incumbent = min((a, b, devcuts), key=spread)
    best = spread(incumbent)
    W = tree.total[tree.root]
    D = max(abs(q * x - W) for x in _part_weights(tree, devcuts))
    bound = max(M - m, (D + q - 1) // q)
    lower, upper = max(0, M - best + 1), M
    while lower <= m and best > bound:
        # If the lower endpoint excludes the negative optimal deviation,
        # the window must contain the positive one instead.
        if q * lower > W - D:
            upper = max(upper, (W + D + q - 1) // q)
            lower = max(lower, upper - best + 1)
        limit = m + best - 1
        if upper > limit:
            break
        # Minimum feasible upper endpoints are nondecreasing. Gallop
        # from the previous one, then bisect the last gap.
        start, step = upper, 1
        while not tree.solve(q, lower, upper):
            if upper == limit:
                return incumbent
            start = upper + 1
            upper = min(limit, upper + step)
            step *= 2
        upper = _first_true(start, upper, lambda u: tree.solve(q, lower, u))
        cuts = tree.solve(q, lower, upper, True)
        value = spread(cuts)
        if value < best:
            best, incumbent = value, cuts
        # Any skipped lower endpoint requires an upper endpoint < upper
        # to improve the incumbent, which is impossible by monotonicity.
        lower = max(lower + 1, upper - best + 1)
    return incumbent


def _lower_envelope(table, q, W, remaining, U, squared):
    """Retain states minimizing closed cost + cost of the extended open part.

    For each count, process open masses in decreasing order. Because the
    penalty is convex, a smaller mass can overtake a larger one only once.
    Store the first integer extension at which each state is optimal.
    """
    groups = {}
    for (k, x), entry in table.items():
        groups.setdefault(k, []).append((x, entry))
    result = {}
    for k, group in groups.items():
        if len(group) == 1:
            x, entry = group[0]
            result[k, x] = entry
            continue
        hull = []
        for x, entry in sorted(group, key=lambda pair: pair[0], reverse=True):
            start = 0
            while hull:
                y, old, old_start = hull[-1]
                # First t >= 0 with cost(x+t)+entry[0] <= cost(y+t)+old[0].
                delta = entry[0] - old[0]
                if squared:
                    dx, dy = q * x - W, q * y - W
                    start = max(
                        0, -((dy * dy - dx * dx - delta) // (2 * q * (dy - dx)))
                    )
                # For positive-part cost the difference of the penalties
                # rises from zero to q*(y-x), then stays constant.
                elif delta <= 0:
                    start = 0
                elif delta > q * (y - x):
                    start = float("inf")
                    break
                else:
                    start = max(0, (W + delta + q - 1) // q - y)
                if start > old_start:
                    break
                hull.pop()
            if not hull:
                start = 0
            if start != float("inf"):
                hull.append((x, entry, start))
        # No improving completion can extend past the remaining total
        # mass or the incumbent's component upper bound.
        tmax = min(remaining, max(0, U - min(x for x, _ in group)))
        for x, entry, start in hull:
            if start > tmax:
                break
            result[k, x] = entry
    return result


def _additive_cuts(tree, q, incumbent, squared):
    W = tree.total[tree.root]

    def cost(x):
        d = abs(q * x - W)
        return d * d if squared else max(0, q * x - W)

    E = sum(map(cost, _part_weights(tree, incumbent)))
    if E == 0:
        return incumbent

    # The optimum cannot exceed the incumbent; conservation bounds the
    # largest individual deviation more tightly than the full cost budget.
    dmax = isqrt(E * (q - 1) // q) if squared else E
    L = max(0, (W - dmax + q - 1) // q)
    U = (W + dmax) // q

    def promising(k, x, value, B):
        if k >= q or x > U or value >= E:
            return False
        # Total signed deviation of the already closed components.
        S = q * (B - x) - k * W
        r = q - k
        d0 = q * x - W
        if not squared:
            # Unfinished components must cancel S; open mass cannot decrease.
            return value + max(0, -S, d0) < E
        if S * S >= (E - value) * r:
            return False
        # If open mass already exceeds the unconstrained optimum of the
        # remaining components, the constrained quadratic bound is stronger.
        if r > 1 and r * d0 > -S:
            return d0 * d0 * (r - 1) + (S + d0) ** 2 < (E - value) * (r - 1)
        return True

    def initial(B):
        return {(0, B): (0, None)} if promising(0, B, 0, B) else {}

    def merge(table, child, B, edge):
        # The cheapest closure for each count is independent of the
        # parent's state.
        closed = {}
        for (j, y), (b, pb) in child.items():
            value = b + cost(y)
            if j not in closed or value < closed[j][0]:
                closed[j] = value, pb
        merged = {}

        def retain(k, x, value, pointer):
            key = k, x
            if (
                promising(k, x, value, B)
                and value < merged.get(key, (float("inf"),))[0]
            ):
                merged[key] = value, pointer

        for (i, x), (a, pa) in table.items():
            for (j, y), (b, pb) in child.items():
                retain(i + j, x + y, a + b, (pa, pb, None))
            for j, (b, pb) in closed.items():
                retain(i + j + 1, x, a + b, (pa, pb, edge))
        return _lower_envelope(merged, q, W, W - B, U, squared)

    tables, _ = tree.fold(L, initial, merge)
    best = min(
        (
            (a + cost(x), p)
            for (k, x), (a, p) in tables[tree.root].items()
            if k == q - 1
        ),
        key=lambda pair: pair[0],
        default=None,
    )
    if best is None or best[0] >= E:
        return incumbent
    stack = [best[1]]
    cuts = []
    while stack:
        pointer = stack.pop()
        if pointer is not None:
            a, b, edge = pointer
            stack.extend((a, b))
            if edge is not None:
                cuts.append(edge)
    return cuts


def _partition(T, q, node_weight, objective):
    root, parent, weights, edge_w = _rooted_weights(T, node_weight, None, exact=True)
    _validate_q(T, q)
    q = int(q)
    if not all(isinstance(w, int) for w in weights.values()):
        if objective != "maxdev":
            raise nx.NetworkXError("weights must be nonnegative integers")
        rational = {
            v: (
                Fraction(*w.as_integer_ratio())
                if hasattr(w, "as_integer_ratio")
                else Fraction(w)
            )
            for v, w in weights.items()
        }
        scale = lcm(*(w.denominator for w in rational.values()))
        weights = {v: int(w * scale) for v, w in rational.items()}
    tree = _Tree(root, parent, weights)
    if q == 1:
        cuts = []
    elif q == len(T) or tree.total[root] == 0:
        cuts = list(islice(parent.items(), q - 1))
    elif q == 2:
        # With two parts all four objectives minimize the same imbalance.
        v = min(parent, key=lambda v: abs(2 * tree.total[v] - tree.total[root]))
        cuts = [(v, parent[v])]
    elif objective == "range":
        cuts = _range_cuts(tree, q)
    else:
        cuts = _maxdev_cuts(tree, q)
        if objective != "maxdev":
            cuts = _additive_cuts(tree, q, cuts, objective == "squared")
    return _sorted_parts(T, cuts, parent, weights, edge_w, reverse=True)


@nx.utils.not_implemented_for("directed")
@nx.utils.not_implemented_for("multigraph")
def min_max_abs_dev_tree_partition(T, q, node_weight=None):
    return _partition(T, q, node_weight, "maxdev")


@nx.utils.not_implemented_for("directed")
@nx.utils.not_implemented_for("multigraph")
def min_range_tree_partition(T, q, node_weight=None):
    return _partition(T, q, node_weight, "range")


@nx.utils.not_implemented_for("directed")
@nx.utils.not_implemented_for("multigraph")
def min_total_abs_dev_tree_partition(T, q, node_weight=None):
    return _partition(T, q, node_weight, "absolute")


@nx.utils.not_implemented_for("directed")
@nx.utils.not_implemented_for("multigraph")
def min_sum_squared_dev_tree_partition(T, q, node_weight=None):
    return _partition(T, q, node_weight, "squared")

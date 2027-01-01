"""Exponential, deliberately independent oracle for small tree/forest partitions."""

from fractions import Fraction
from itertools import combinations

import numpy as np

OBJECTIVES = (
    "min_max",
    "max_min",
    "min_max_abs_dev",
    "min_range",
    "min_total_abs_dev",
    "min_sum_squared_dev",
)


def mask_membership(mask, shape, mode="include"):
    """Independent tiny-instance normalization to dense inclusion membership.

    This intentionally uses dense arrays only in the test oracle, not the
    production solver.
    """
    if mode not in ("include", "exclude"):
        raise ValueError("invalid mask mode")
    if mask is None:
        return np.ones(shape, dtype=bool)
    array = np.asarray(mask)
    if array.dtype.kind == "b":
        if array.shape != shape:
            raise ValueError("invalid dense mask shape")
        marked = array
    else:
        if array.ndim != 1 or (array.size and array.dtype.kind not in "iu"):
            raise ValueError("invalid sparse mask")
        if np.any(array < 0) or np.any(array >= np.prod(shape)):
            raise ValueError("mask index outside raster")
        marked = np.zeros(shape, dtype=bool)
        marked.flat[array.astype(np.intp)] = True
    return marked if mode == "include" else ~marked


def d8_forest(flowdirs, nodata=None, mask=None):
    """Return valid flat cell IDs and child-to-parent edges."""
    rows, cols = flowdirs.shape
    valid = np.ones(flowdirs.shape, dtype=bool)
    if nodata is not None:
        valid &= ~np.isnan(flowdirs) if np.isnan(nodata) else flowdirs != nodata
    if mask is not None:
        valid &= mask
    nodes = set(map(int, np.flatnonzero(valid)))
    # RichDEM D8 convention, written out independently of native code.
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
    parent = {}
    for v in nodes:
        row, col = divmod(v, cols)
        direction = flowdirs[row, col]
        if direction not in range(9):
            raise ValueError("invalid direction")
        if direction:
            dr, dc = offsets[int(direction)]
            r, c = row + dr, col + dc
            if 0 <= r < rows and 0 <= c < cols and r * cols + c in nodes:
                parent[v] = r * cols + c
    # No cycle can exist in a single-receiver forest.
    done = set()
    for v in nodes:
        seen = set()
        while v in parent and v not in done:
            if v in seen:
                raise ValueError("flow cycle")
            seen.add(v)
            v = parent[v]
        done.update(seen)
    return nodes, parent


def node_weights(nodes, parent, weights=None, accumulate=False):
    """Path-walk each source independently; do not use flow accumulation code."""

    def exact(w):
        if isinstance(w, (float, np.floating)):
            return Fraction(*w.as_integer_ratio())
        return int(w)

    local = {v: 1 if weights is None else exact(weights.flat[v]) for v in nodes}
    if not accumulate:
        return local
    result = dict.fromkeys(nodes, 0)
    for source, weight in local.items():
        v = source
        while True:
            result[v] += weight
            if v not in parent:
                break
            v = parent[v]
    return result


def components(nodes, parent, cuts):
    """Group cells by the downstream-most node after removing cuts."""
    cut = set(cuts)
    groups = {}
    roots = {}
    for v in nodes:
        path = []
        root = v
        while root not in roots and root in parent and (root, parent[root]) not in cut:
            path.append(root)
            root = parent[root]
        root = roots.get(root, root)
        roots.update(dict.fromkeys(path, root))
        groups.setdefault(root, set()).add(v)
    return list(groups.values())


def value(objective, part_weights):
    if objective == "min_max":
        return max(part_weights)
    if objective == "max_min":
        return min(part_weights)
    if objective == "min_range":
        return max(part_weights) - min(part_weights)
    mean = Fraction(sum(part_weights), len(part_weights))
    deviations = [abs(w - mean) for w in part_weights]
    if objective == "min_max_abs_dev":
        return max(deviations)
    if objective == "min_total_abs_dev":
        return sum(deviations)
    if objective == "min_sum_squared_dev":
        return sum(d * d for d in deviations)
    raise ValueError(objective)


def eligible_edges(parent, divider_mask=None):
    """Only the downstream endpoint determines whether an edge can be cut."""
    return [
        (v, u)
        for v, u in parent.items()
        if divider_mask is None or divider_mask.flat[u]
    ]


def optimum(
    nodes, parent, weights, q, objective, divider_mask=None, *, allowed_edges=None
):
    roots = len(nodes) - len(parent)
    eligible = (
        eligible_edges(parent, divider_mask)
        if allowed_edges is None
        else [(v, u) for v, u in parent.items() if frozenset((v, u)) in allowed_edges]
    )
    if not roots <= q <= roots + len(eligible) or not nodes:
        raise ValueError("infeasible part count")
    outcomes = (
        value(
            objective,
            [sum(weights[v] for v in part) for part in components(nodes, parent, cuts)],
        )
        for cuts in combinations(eligible, q - roots)
    )
    return (max if objective == "max_min" else min)(outcomes)

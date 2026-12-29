"""Slow but simple implementations of what RichDEM's algorithms calculate.

These are written so that it's easy to see that they're correct. They share
neither code nor approach with RichDEM so that they're unlikely to share bugs.
"""

import numpy as np

# Offsets of neighbours 1-8 in RichDEM's numbering
#     2 3 4
#     1 0 5
#     8 7 6
DX = (0, -1, -1, 0, 1, 1, 1, 0, -1)
DY = (0, 0, -1, -1, -1, 0, 1, 1, 1)
NEIGHBOURS = {"D8": range(1, 9), "D4": (1, 3, 5, 7)}


def shift(grid, n, fill):
    """Value of each cell's nth neighbour, or `fill` if that's off the grid"""
    padded = np.pad(grid, 1, constant_values=fill)
    h, w = grid.shape
    return padded[1 + DY[n] : 1 + DY[n] + h, 1 + DX[n] : 1 + DX[n] + w]


def edge_mask(shape):
    edge = np.ones(shape, dtype=bool)
    edge[1:-1, 1:-1] = False
    return edge


def fill(dem, valid, topology="D8"):
    """Planchon and Darboux (2002): flood the terrain and let the water drain"""
    z = np.where(valid, dem.astype(float), -np.inf)
    outlet = edge_mask(dem.shape) | ~valid
    water = np.where(outlet, z, np.inf)
    while True:
        lowest = np.min([shift(water, n, np.inf) for n in NEIGHBOURS[topology]], axis=0)
        new = np.where(outlet, z, np.maximum(z, lowest))
        if np.array_equal(new, water):
            return np.where(valid, water, dem)
        water = new


def undrained(dem, valid, topology="D8"):
    """Cells which aren't at the edge of the terrain and have no lower neighbour"""
    z = np.where(valid, dem.astype(float), -np.inf)
    lowest = np.min([shift(z, n, np.inf) for n in NEIGHBOURS[topology]], axis=0)
    return valid & ~edge_mask(dem.shape) & ~(lowest < z)


def accumulate(proportions, weights):
    """Solve `flow = weights + (flow from neighbours)` as a set of linear equations"""
    h, w, _ = proportions.shape
    valid = proportions[:, :, 0] != -2
    system = np.eye(h * w)
    for y in range(h):
        for x in range(w):
            for n in range(1, 9):
                if valid[y, x] and proportions[y, x, n] > 0:
                    ny, nx = y + DY[n], x + DX[n]
                    if valid[ny, nx]:
                        system[ny * w + nx, y * w + x] -= proportions[y, x, n]
    flow = np.linalg.solve(system, np.where(valid, weights, 0).ravel()).reshape(h, w)
    return np.where(valid, flow, -1)


def horn(dem, valid, cell_x, cell_y):
    """Gradient per Horn (1981). Absent neighbours have the elevation of the
    central cell. x increases to the right and y increases downwards."""
    z = dem.astype(float)
    v = {}
    for n in range(1, 9):
        present = shift(valid, n, False)
        v[n] = np.where(present, shift(z, n, 0), z)
    dzdx = ((v[4] + 2 * v[5] + v[6]) - (v[2] + 2 * v[1] + v[8])) / (8 * cell_x)
    dzdy = ((v[8] + 2 * v[7] + v[6]) - (v[2] + 2 * v[3] + v[4])) / (8 * cell_y)
    return dzdx, dzdy


def follow(flowdirs, valid, combine, start):
    """Move along the flow directions from every cell at once until leaving the terrain

    `combine(values, cells)` is called with the flat indices of the cells which have been
    reached. Returns the values and the last cell on each path.
    """
    h, w = flowdirs.shape
    y, x = np.mgrid[:h, :w]
    values = start
    active = valid.copy()
    for _ in range(h * w + 1):
        if not active.any():
            return values, y * w + x
        n = np.where(active, flowdirs[y, x], 0)
        ny, nx = y + np.take(DY, n), x + np.take(DX, n)
        inside = (ny >= 0) & (ny < h) & (nx >= 0) & (nx < w)
        active &= inside
        active[active] &= valid[ny[active], nx[active]]
        assert (n[active] > 0).all(), "A cell doesn't drain"
        y, x = np.where(active, ny, y), np.where(active, nx, x)
        values = combine(values, y * w + x)
    raise AssertionError("The flow directions contain a loop")


def upslope(flows, targets):
    """`flows[y, x, n]` is whether a cell sends flow to its nth neighbour. Repeatedly add
    the cells which send flow to one which has already been found."""
    found = targets.copy()
    while True:
        new = found | np.any(
            [flows[:, :, n] & shift(found, n, False) for n in NEIGHBOURS["D8"]], axis=0
        )
        if np.array_equal(new, found):
            return found
        found = new

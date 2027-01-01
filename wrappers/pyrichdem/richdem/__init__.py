"""RichDEM: High-Performance Terrain Analysis

Every function in this module takes and returns ordinary NumPy arrays.

* Two-dimensional arrays are indexed ``[y, x]``. They may have any memory
  layout and any integer, ``float32``, or ``float64`` type.
* Inputs are never modified. Results are returned as new arrays.
* ``nodata`` is the value of cells which aren't part of the terrain. It may be
  any value which the array can hold, including NaN. If it is ``None``, every
  cell contains data. The value never affects the results: ``-9999`` and
  ``9999`` work equally well.
* Functions which return elevations leave NoData cells as they were. Functions
  which return other quantities mark them with NaN, except that flow
  accumulation and watershed labels use ``-1`` and flow directions use ``255``.

RichDEM doesn't read files or track projections. Use a library such as
`rasterio <https://rasterio.readthedocs.io>`_ for this.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Optional, Sequence, Tuple, Union

import numpy as np

from . import _richdem
from ._richdem import Depression, Depressions
from .plot import show
from .partitioning import (
    PartitionResult,
    min_max_partition_from_d8,
    max_min_partition_from_d8,
    min_max_abs_dev_partition_from_d8,
    min_range_partition_from_d8,
    min_total_abs_dev_partition_from_d8,
    min_sum_squared_dev_partition_from_d8,
)

__version__: str = _richdem.version

__all__ = [
    "Depression",
    "DepressionHierarchy",
    "Depressions",
    "NO_VALUE",
    "OCEAN",
    "PartitionResult",
    "aspect",
    "breach_depressions",
    "breach_depressions_constrained",
    "breach_depressions_selective",
    "check_flow_proportions",
    "curvature",
    "d8_from_arcgis",
    "depression_hierarchy",
    "fill_depressions",
    "fill_depressions_epsilon",
    "fill_small_depressions",
    "fill_spill_merge",
    "flow_accumulation",
    "flow_accumulation_from_d8",
    "flow_directions_d8",
    "flow_directions_least_cost",
    "flow_proportions_d4",
    "flow_proportions_d8",
    "flow_proportions_dinf",
    "flow_proportions_freeman",
    "flow_proportions_holmgren",
    "flow_proportions_quinn",
    "flow_proportions_rho4",
    "flow_proportions_rho8",
    "has_depressions",
    "max_min_partition_from_d8",
    "maximum_curvature",
    "min_max_abs_dev_partition_from_d8",
    "min_max_partition_from_d8",
    "min_range_partition_from_d8",
    "min_sum_squared_dev_partition_from_d8",
    "min_total_abs_dev_partition_from_d8",
    "minimum_curvature",
    "ocean_from_edge",
    "perimeter",
    "perlin_terrain",
    "planform_curvature",
    "profile_curvature",
    "resolve_flats",
    "show",
    "slope",
    "stream_power_index",
    "surface_area",
    "topographic_wetness_index",
    "upslope_cells",
    "upslope_cells_from_d8",
    "watersheds",
]

#: Label of the ocean in a :py:class:`DepressionHierarchy`
OCEAN: int = _richdem.OCEAN

#: Indicates that a property of a :py:class:`Depression`, such as a child, is absent
NO_VALUE: int = _richdem.NO_VALUE

Number = Union[int, float]


def _choice(enum: Any, value: str, what: str) -> Any:
    """Translate a case-insensitive string to a member of an enum"""
    for name, member in enum.__members__.items():
        if name.lower() == str(value).lower():
            return member
    raise ValueError(f"Unknown {what} '{value}'. Options: {', '.join(enum.__members__)}")


def _grid(array: Any, name: str, dtype: Any = None) -> np.ndarray:
    """Check that something is a grid of numbers"""
    if isinstance(array, np.ma.MaskedArray):
        raise TypeError(
            f"The {name} is a masked array. Use `array.filled(value)` and pass `nodata=value` instead."
        )
    array = np.asarray(array, dtype=dtype)
    if array.ndim != 2:
        raise ValueError(f"The {name} must have two dimensions, not {array.ndim}!")
    if array.size == 0:
        raise ValueError(f"The {name} must have at least one cell!")
    return array


def _nodata(nodata: Optional[Number], dtype: np.dtype) -> Optional[Number]:
    """Check that a NoData value can be held by an array"""
    if nodata is None:
        return None
    if dtype.kind in "iu":
        info = np.iinfo(dtype)
        if not math.isfinite(nodata) or nodata != int(nodata) or not info.min <= nodata <= info.max:
            raise ValueError(f"An array of type {dtype} can't hold a nodata value of {nodata}!")
        return int(nodata)
    nodata = float(nodata)
    if dtype.kind == "f" and dtype.itemsize == 4 and np.isfinite(nodata):
        limit = float(np.finfo(np.float32).max)
        # Some files store the decimal representation of the most extreme float32,
        # which may be ever so slightly out of range
        if abs(nodata) > 1.000001 * limit:
            raise ValueError(f"An array of type {dtype} can't hold a nodata value of {nodata}!")
        nodata = min(max(nodata, -limit), limit)
        # Round it as the cells were, so that it matches if they're converted to float64
        nodata = float(np.float32(nodata))
    return nodata


def _weights(weights: Any) -> Optional[np.ndarray]:
    return None if weights is None else _grid(weights, "weights", dtype=np.float64)


def fill_depressions(
    dem: np.ndarray, nodata: Optional[Number] = None, topology: str = "D8"
) -> np.ndarray:
    """Raise the cells of each depression to the level of its outlet.

    This leaves flat areas. For an alternative, see
    :py:func:`fill_depressions_epsilon`.

    Args:
        dem: Elevations
        nodata: Value of cells which aren't part of the terrain. Water can drain
            into these.
        topology: Whether water can move to all 8 neighbours (``D8``) or only the
            4 which share an edge (``D4``)

    Returns:
        Elevations without depressions
    """
    dem = _grid(dem, "DEM")
    topo = _choice(_richdem.Topology, topology, "topology")
    return _richdem.fill_depressions(dem, _nodata(nodata, dem.dtype), topo)


def fill_depressions_epsilon(
    dem: np.ndarray, nodata: Optional[Number] = None, topology: str = "D8"
) -> np.ndarray:
    """Fill depressions, sloping them ever so slightly so that every cell drains.

    Args:
        dem: Elevations. Must be a floating-point type. ``float64`` is recommended,
            since ``float32`` may lack the necessary precision.
        nodata: Value of cells which aren't part of the terrain. Water can drain
            into these.
        topology: Whether water can move to all 8 neighbours (``D8``) or only the
            4 which share an edge (``D4``)

    Returns:
        Elevations without depressions or flats
    """
    dem = _grid(dem, "DEM")
    topo = _choice(_richdem.Topology, topology, "topology")
    return _richdem.fill_depressions_epsilon(dem, _nodata(nodata, dem.dtype), topo)


def fill_small_depressions(
    dem: np.ndarray, max_size: int, nodata: Optional[Number] = None, topology: str = "D8"
) -> np.ndarray:
    """Fill depressions, but only if they're small.

    A depression is a connected set of cells which are lower than the level at which
    water escapes from them. Those which share an outlet are measured separately.

    Args:
        dem: Elevations
        max_size: Greatest number of cells in a depression which is filled
        nodata: Value of cells which aren't part of the terrain. Water can drain
            into these.
        topology: Whether water can move to all 8 neighbours (``D8``) or only the
            4 which share an edge (``D4``)

    Returns:
        Elevations without small depressions
    """
    dem = _grid(dem, "DEM")
    topo = _choice(_richdem.Topology, topology, "topology")
    if max_size < 0:
        raise ValueError("max_size must not be negative")
    return _richdem.fill_small_depressions(dem, max_size, _nodata(nodata, dem.dtype), topo)


def breach_depressions(
    dem: np.ndarray,
    nodata: Optional[Number] = None,
    topology: str = "D8",
    gradient: float = 0,
) -> np.ndarray:
    """Carve a channel from the bottom of each depression to a lower cell.

    Flat areas may remain afterwards. See :py:func:`resolve_flats`.

    Args:
        dem: Elevations
        nodata: Value of cells which aren't part of the terrain. Water can drain
            into these.
        topology: Whether water can move to all 8 neighbours (``D8``) or only the
            4 which share an edge (``D4``)
        gradient: How far channels fall with each cell, regardless of whether they move
            diagonally. If this isn't zero, it's rounded up to a number with few digits,
            which is at most 1.5 times as large, and elevations must be floating-point.
            Only channels slope: other flat areas stay flat.

    Returns:
        Elevations without depressions
    """
    dem = _grid(dem, "DEM")
    topo = _choice(_richdem.Topology, topology, "topology")
    return _richdem.breach_depressions(
        dem, _nodata(nodata, dem.dtype), topo, float(gradient)
    )


def _max_length(max_length: int) -> int:
    if max_length < 0:
        raise ValueError("max_length must not be negative")
    # No channel can be longer than this, since grids can't have so many cells
    return min(max_length, 2**32 - 1)


def breach_depressions_selective(
    dem: np.ndarray,
    max_length: int,
    max_depth: float,
    nodata: Optional[Number] = None,
    topology: str = "D8",
    gradient: float = 0,
) -> np.ndarray:
    """Breach only those depressions which don't need a long or deep channel.

    Other depressions remain. To eliminate them, use :py:func:`fill_depressions` on the
    result.

    Args:
        dem: Elevations
        max_length: Greatest number of cells in a channel, including the one at the
            bottom of the depression
        max_depth: Greatest amount by which a cell can be lowered. Can be ``np.inf``.
        nodata: Value of cells which aren't part of the terrain. Water can drain
            into these.
        topology: Whether water can move to all 8 neighbours (``D8``) or only the
            4 which share an edge (``D4``)
        gradient: How far channels fall with each cell, regardless of whether they move
            diagonally. If this isn't zero, it's rounded up to a number with few digits,
            which is at most 1.5 times as large, and elevations must be floating-point.
            Only channels slope: other flat areas stay flat. This counts towards
            ``max_depth``.

    Returns:
        Elevations with fewer depressions
    """
    dem = _grid(dem, "DEM")
    topo = _choice(_richdem.Topology, topology, "topology")
    return _richdem.breach_depressions_selective(
        dem, _max_length(max_length), float(max_depth), _nodata(nodata, dem.dtype), topo, float(gradient)
    )


def breach_depressions_constrained(
    dem: np.ndarray,
    max_length: int,
    max_depth: float,
    nodata: Optional[Number] = None,
    topology: str = "D8",
    gradient: float = 0,
) -> np.ndarray:
    """Breach depressions as far as limits on the length and depth of channels permit.

    Each depression is drained to the lowest level for which its channel respects the
    limits. This leaves shallower depressions. To eliminate them, use
    :py:func:`fill_depressions` on the result.

    Args:
        dem: Elevations
        max_length: Greatest number of cells which a channel can lower
        max_depth: Greatest amount by which a cell can be lowered. Can be ``np.inf``.
        nodata: Value of cells which aren't part of the terrain. Water can drain
            into these.
        topology: Whether water can move to all 8 neighbours (``D8``) or only the
            4 which share an edge (``D4``)
        gradient: How far channels fall with each cell, regardless of whether they move
            diagonally. If this isn't zero, it's rounded up to a number with few digits,
            which is at most 1.5 times as large, and elevations must be floating-point.
            Only channels slope: other flat areas stay flat. This counts towards
            ``max_depth``.

    Returns:
        Elevations with fewer and shallower depressions
    """
    dem = _grid(dem, "DEM")
    topo = _choice(_richdem.Topology, topology, "topology")
    return _richdem.breach_depressions_constrained(
        dem, _max_length(max_length), float(max_depth), _nodata(nodata, dem.dtype), topo, float(gradient)
    )


def has_depressions(
    dem: np.ndarray,
    nodata: Optional[Number] = None,
    topology: str = "D8",
) -> bool:
    """Whether there are cells which water can't leave without moving uphill.

    Args:
        dem: Elevations
        nodata: Value of cells which aren't part of the terrain. Water can drain
            into these.
        topology: Whether water can move to all 8 neighbours (``D8``) or only the
            4 which share an edge (``D4``)
    """
    dem = _grid(dem, "DEM")
    topo = _choice(_richdem.Topology, topology, "topology")
    return _richdem.has_depressions(dem, _nodata(nodata, dem.dtype), topo)


def resolve_flats(dem: np.ndarray, nodata: Optional[Number] = None) -> np.ndarray:
    """Slope flat areas ever so slightly so that they drain.

    Flats without outlets are unaffected, so remove depressions first. Uses a D8
    topology.

    Args:
        dem: Elevations. Must be floating-point; ``float64`` is recommended.
        nodata: Value of cells which aren't part of the terrain

    Returns:
        Elevations without drainable flats
    """
    dem = _grid(dem, "DEM")
    return _richdem.resolve_flats(dem, _nodata(nodata, dem.dtype))


def flow_proportions_d8(dem: np.ndarray, nodata: Optional[Number] = None) -> np.ndarray:
    """Send all of each cell's flow to the steepest of its 8 neighbours.

    From O'Callaghan and Mark (1984).

    All of the ``flow_proportions`` functions accept a DEM and return an array of
    the same form. Cells on the edge of the grid don't direct flow anywhere. Water
    drains into NoData, so a cell with a NoData neighbour sends all of its flow to
    one such neighbour, where it leaves the terrain. Cells are assumed to be square.

    Args:
        dem: Elevations. Remove depressions and flats first, or flow will stop at
            them.
        nodata: Value of cells which aren't part of the terrain

    Returns:
        A ``float32`` array with the shape ``(height, width, 9)``. Element 0 of
        each cell is 0 if the cell produces flow, -1 if it doesn't, and -2 if it
        is NoData. Elements 1-8 are the proportions of the cell's flow which go to
        the corresponding neighbours. Those which aren't positive receive no flow.
        Pass this to :py:func:`flow_accumulation`.
    """
    dem = _grid(dem, "DEM")
    return _richdem.flow_proportions_d8(dem, _nodata(nodata, dem.dtype))


def flow_proportions_d4(dem: np.ndarray, nodata: Optional[Number] = None) -> np.ndarray:
    """Send all of each cell's flow to the steepest of its 4 neighbours.

    From O'Callaghan and Mark (1984).

    Args:
        dem: Elevations
        nodata: Value of cells which aren't part of the terrain

    Returns:
        An array like that returned by :py:func:`flow_proportions_d8`
    """
    dem = _grid(dem, "DEM")
    return _richdem.flow_proportions_d4(dem, _nodata(nodata, dem.dtype))


def flow_proportions_rho8(
    dem: np.ndarray, nodata: Optional[Number] = None, seed: int = 0
) -> np.ndarray:
    """Send all of each cell's flow to one of its 8 neighbours, chosen with some randomness.

    From Fairfield and Leymarie (1991).

    Args:
        dem: Elevations
        nodata: Value of cells which aren't part of the terrain
        seed: The same seed always gives the same result

    Returns:
        An array like that returned by :py:func:`flow_proportions_d8`
    """
    dem = _grid(dem, "DEM")
    return _richdem.flow_proportions_rho8(dem, _nodata(nodata, dem.dtype), seed)


def flow_proportions_rho4(
    dem: np.ndarray, nodata: Optional[Number] = None, seed: int = 0
) -> np.ndarray:
    """Send all of each cell's flow to one of its 4 neighbours, chosen with some randomness.

    From Fairfield and Leymarie (1991).

    Args:
        dem: Elevations
        nodata: Value of cells which aren't part of the terrain
        seed: The same seed always gives the same result

    Returns:
        An array like that returned by :py:func:`flow_proportions_d8`
    """
    dem = _grid(dem, "DEM")
    return _richdem.flow_proportions_rho4(dem, _nodata(nodata, dem.dtype), seed)


def flow_proportions_dinf(dem: np.ndarray, nodata: Optional[Number] = None) -> np.ndarray:
    """Divide each cell's flow between the two neighbours nearest its downhill direction.

    D-infinity, from Tarboton (1997).

    Args:
        dem: Elevations
        nodata: Value of cells which aren't part of the terrain

    Returns:
        An array like that returned by :py:func:`flow_proportions_d8`
    """
    dem = _grid(dem, "DEM")
    return _richdem.flow_proportions_dinf(dem, _nodata(nodata, dem.dtype))


def flow_proportions_quinn(dem: np.ndarray, nodata: Optional[Number] = None) -> np.ndarray:
    """Divide each cell's flow among all lower neighbours by slope and contour length.

    From Quinn et al. (1991).

    Args:
        dem: Elevations
        nodata: Value of cells which aren't part of the terrain

    Returns:
        An array like that returned by :py:func:`flow_proportions_d8`
    """
    dem = _grid(dem, "DEM")
    return _richdem.flow_proportions_quinn(dem, _nodata(nodata, dem.dtype))


def flow_proportions_holmgren(
    dem: np.ndarray, exponent: float, nodata: Optional[Number] = None
) -> np.ndarray:
    """Divide each cell's flow among all lower neighbours by slope raised to an exponent.

    From Holmgren (1994).

    Args:
        dem: Elevations
        exponent: Greater values concentrate flow in steeper directions. Holmgren
            recommends 4-6.
        nodata: Value of cells which aren't part of the terrain

    Returns:
        An array like that returned by :py:func:`flow_proportions_d8`
    """
    dem = _grid(dem, "DEM")
    return _richdem.flow_proportions_holmgren(dem, exponent, _nodata(nodata, dem.dtype))


def flow_proportions_freeman(
    dem: np.ndarray, exponent: float, nodata: Optional[Number] = None
) -> np.ndarray:
    """Divide each cell's flow among all lower neighbours by slope raised to an exponent.

    From Freeman (1991).

    Args:
        dem: Elevations
        exponent: Greater values concentrate flow in steeper directions. Freeman
            recommends about 1.1.
        nodata: Value of cells which aren't part of the terrain

    Returns:
        An array like that returned by :py:func:`flow_proportions_d8`
    """
    dem = _grid(dem, "DEM")
    return _richdem.flow_proportions_freeman(dem, exponent, _nodata(nodata, dem.dtype))


def check_flow_proportions(proportions: np.ndarray) -> None:
    """Check flow proportions which you've made or modified yourself.

    This examines every value, so :py:func:`flow_accumulation` doesn't do it for you.

    Args:
        proportions: An array like that returned by :py:func:`flow_proportions_d8`

    Raises:
        ValueError: If any value is infinite or NaN, or if the proportions of any
            cell add up to more than 1
    """
    _richdem.check_flow_proportions(np.asarray(proportions))


def flow_accumulation(
    proportions: np.ndarray, weights: Optional[np.ndarray] = None
) -> np.ndarray:
    """Determine how much flow passes through each cell.

    For instance::

        rd.flow_accumulation(rd.flow_proportions_d8(dem, nodata=-9999))

    Args:
        proportions: An array like that returned by :py:func:`flow_proportions_d8`
            and similar functions. Cells on the edge of the grid mustn't direct
            flow anywhere and flow mustn't go in a loop. If you made or modified the
            proportions yourself, consider using :py:func:`check_flow_proportions`.
        weights: Flow generated by each cell. If None, each generates one unit. It's
            an error for a cell to have a negative or NaN weight, unless it's NoData.

    Returns:
        A ``float64`` array of the flow passing through each cell, including the
        flow the cell itself generates. Multiply this by the area of a cell to get
        the upstream area. NoData cells are ``-1``, which is never an accumulation.
    """
    return _richdem.flow_accumulation(np.asarray(proportions), _weights(weights))


def flow_accumulation_from_d8(
    flowdirs: np.ndarray,
    nodata: Optional[Number] = None,
    weights: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Determine how much flow passes through each cell given D8 flow directions.

    Args:
        flowdirs: Directions. 0 indicates no flow and 1-8 indicate flow to the
            corresponding neighbour. See :py:func:`d8_from_arcgis` for converting
            directions generated by other software.
        nodata: Value of cells which aren't part of the terrain
        weights: Flow generated by each cell. If None, each generates one unit. It's
            an error for a cell to have a negative or NaN weight, unless it's NoData.

    Returns:
        A ``float64`` array like that returned by :py:func:`flow_accumulation`
    """
    flowdirs = _grid(flowdirs, "flow directions")
    return _richdem.flow_accumulation_from_d8(
        flowdirs, _nodata(nodata, flowdirs.dtype), _weights(weights)
    )


def flow_directions_d8(dem: np.ndarray, nodata: Optional[Number] = None) -> np.ndarray:
    """Determine the direction in which each cell drains, including those of flats.

    Each cell drains to the steepest of its 8 neighbours. Cells in flats drain towards
    the flat's outlet. Fill or breach depressions first, or see
    :py:func:`flow_directions_least_cost`.

    Args:
        dem: Elevations
        nodata: Value of cells which aren't part of the terrain

    Returns:
        A ``uint8`` array in which 1-8 indicate flow to the corresponding neighbour and 0
        indicates no flow. Cells on the edge of the grid direct flow off of it. NoData
        cells are ``255``.
    """
    dem = _grid(dem, "DEM")
    return _richdem.flow_directions_d8(dem, _nodata(nodata, dem.dtype))


def flow_directions_least_cost(dem: np.ndarray, nodata: Optional[Number] = None) -> np.ndarray:
    """Determine where each cell drains without altering the terrain.

    Water leaves depressions along the lowest path out of them, so there's no need to
    fill or breach them. From Metz et al. (2011).

    Every cell drains and no directions form a loop. Cells drain to the neighbour which
    is on the lowest path. This is usually, but not always, the steepest neighbour.

    For instance::

        flowdirs = rd.flow_directions_least_cost(dem, nodata=-9999)
        accumulation = rd.flow_accumulation_from_d8(flowdirs, nodata=255)

    Args:
        dem: Elevations
        nodata: Value of cells which aren't part of the terrain

    Returns:
        A ``uint8`` array in which 1-8 indicate flow to the corresponding neighbour.
        Cells on the edge of the grid direct flow off of it. NoData cells are ``255``.
    """
    dem = _grid(dem, "DEM")
    return _richdem.flow_directions_least_cost(dem, _nodata(nodata, dem.dtype))


def watersheds(dem: np.ndarray, nodata: Optional[Number] = None) -> np.ndarray:
    """Label the cells which drain to the same place.

    Each cell from which water leaves the terrain, on the edge of the grid or next to
    NoData, has its own watershed, so many are tiny. Water moves as in
    :py:func:`flow_directions_least_cost`, so there's no need to fill or breach
    depressions. From Barnes et al. (2014).

    Args:
        dem: Elevations
        nodata: Value of cells which aren't part of the terrain

    Returns:
        An ``int32`` array of labels, which count up from 1. NoData cells are ``-1``.
    """
    dem = _grid(dem, "DEM")
    return _richdem.watersheds(dem, _nodata(nodata, dem.dtype))


def upslope_cells(proportions: np.ndarray, targets: np.ndarray) -> np.ndarray:
    """Find the cells from which any flow reaches a set of targets.

    With a metric which divides flow between neighbours, the upslope cells of different
    targets can overlap. Water stops at the bottom of depressions, so fill or breach them
    first, or use :py:func:`upslope_cells_from_d8`.

    For instance, to find the cells which contribute to the one at ``row, column``::

        targets = np.zeros(dem.shape, bool)
        targets[row, column] = True
        proportions = rd.flow_proportions_quinn(dem, nodata=-9999)
        upslope = rd.upslope_cells(proportions, targets)

    Args:
        proportions: Array of shape ``(height, width, 9)`` from one of the
            ``flow_proportions`` functions. Cells on the edge of the grid don't direct
            flow anywhere, so they're only included if they're targets.
        targets: Cells which aren't zero are targets. They can be NoData, such as those
            of a lake.

    Returns:
        A boolean array which is true for the targets and the cells upslope of them
    """
    targets = _grid(targets, "targets").astype(bool)
    return _richdem.upslope_cells(np.asarray(proportions), targets).astype(bool)


def upslope_cells_from_d8(
    flowdirs: np.ndarray, targets: np.ndarray, nodata: Optional[Number] = None
) -> np.ndarray:
    """Find the cells from which flow reaches a set of targets using D8 flow directions.

    Use :py:func:`flow_directions_least_cost` to include cells whose water has to leave a
    depression first::

        flowdirs = rd.flow_directions_least_cost(dem, nodata=-9999)
        upslope = rd.upslope_cells_from_d8(flowdirs, targets, nodata=255)

    Args:
        flowdirs: Directions from 0 (no flow) to 8
        targets: Cells which aren't zero are targets. They can be NoData, such as those
            of a lake.
        nodata: Value of NoData cells in ``flowdirs``

    Returns:
        A boolean array which is true for the targets and the cells upslope of them
    """
    flowdirs = _grid(flowdirs, "flow directions")
    targets = _grid(targets, "targets").astype(bool)
    nodata = _nodata(nodata, flowdirs.dtype)
    return _richdem.upslope_cells_from_d8(flowdirs, targets, nodata).astype(bool)


def d8_from_arcgis(flowdirs: np.ndarray, nodata: Optional[Number] = None) -> np.ndarray:
    """Convert D8 flow directions from the ArcGIS convention to RichDEM's.

    ArcGIS uses powers of two, beginning with 1 for east and moving clockwise.

    Args:
        flowdirs: Directions in the ArcGIS convention. 0 indicates no flow.
        nodata: Value of cells which aren't part of the terrain

    Returns:
        A ``uint8`` array in which NoData cells have the value 255
    """
    flowdirs = _grid(flowdirs, "flow directions")
    nodata = _nodata(nodata, flowdirs.dtype)
    result = np.full(flowdirs.shape, 255, dtype=np.uint8)
    converted = np.zeros(flowdirs.shape, dtype=bool)
    if nodata is not None:
        converted |= np.isnan(flowdirs) if np.isnan(nodata) else flowdirs == nodata
    for arcgis, richdem in {0: 0, 1: 5, 2: 6, 4: 7, 8: 8, 16: 1, 32: 2, 64: 3, 128: 4}.items():
        matches = ~converted & (flowdirs == arcgis)
        result[matches] = richdem
        converted |= matches
    if not converted.all():
        raise ValueError(f"Unknown ArcGIS flow direction {flowdirs[~converted][0]}!")
    return result


def _cell_size(cell_size: Union[float, Sequence[float]]) -> Tuple[float, float]:
    if np.ndim(cell_size) == 0:
        return (float(cell_size),) * 2  # type: ignore[arg-type,return-value]
    x, y = cell_size  # type: ignore[misc]
    return float(x), float(y)


def slope(
    dem: np.ndarray,
    cell_size: Union[float, Sequence[float]] = 1,
    nodata: Optional[Number] = None,
) -> np.ndarray:
    """Calculate the slope of each cell as rise over run.

    From Horn (1981). For degrees, use ``np.degrees(np.arctan(slope))``. For
    percentages, multiply by 100.

    Args:
        dem: Elevations
        cell_size: Length of a cell's side, or its ``(width, height)``, in the same
            units as the elevations. If the units differ, multiply the slopes by
            the number of horizontal units in a vertical unit.
        nodata: Value of cells which aren't part of the terrain

    Returns:
        A ``float32`` array of slopes
    """
    dem = _grid(dem, "DEM")
    return _richdem.slope(dem, *_cell_size(cell_size), _nodata(nodata, dem.dtype))


def aspect(
    dem: np.ndarray,
    cell_size: Union[float, Sequence[float]] = 1,
    nodata: Optional[Number] = None,
) -> np.ndarray:
    """Calculate the direction each cell faces.

    From Horn (1981).

    Args:
        dem: Elevations
        cell_size: Length of a cell's side, or its ``(width, height)``. Only needed
            if cells aren't square.
        nodata: Value of cells which aren't part of the terrain

    Returns:
        A ``float32`` array of degrees clockwise from the top of the grid. Flat
        cells have an aspect of -1.
    """
    dem = _grid(dem, "DEM")
    return _richdem.aspect(dem, *_cell_size(cell_size), _nodata(nodata, dem.dtype))


def curvature(
    dem: np.ndarray, cell_size: float = 1, nodata: Optional[Number] = None
) -> np.ndarray:
    """Calculate the overall curvature of each cell.

    From Zevenbergen and Thorne (1987).

    Args:
        dem: Elevations
        cell_size: Length of a cell's side, in the same units as the elevations.
            Cells must be square.
        nodata: Value of cells which aren't part of the terrain

    Returns:
        A ``float32`` array of curvatures, multiplied by 100
    """
    dem = _grid(dem, "DEM")
    return _richdem.curvature(dem, float(cell_size), _nodata(nodata, dem.dtype))


def planform_curvature(
    dem: np.ndarray, cell_size: float = 1, nodata: Optional[Number] = None
) -> np.ndarray:
    """Calculate curvature perpendicular to the slope, where flow converges or diverges.

    From Zevenbergen and Thorne (1987).

    Args:
        dem: Elevations
        cell_size: Length of a cell's side, in the same units as the elevations.
            Cells must be square.
        nodata: Value of cells which aren't part of the terrain

    Returns:
        A ``float32`` array of curvatures, multiplied by 100
    """
    dem = _grid(dem, "DEM")
    return _richdem.planform_curvature(dem, float(cell_size), _nodata(nodata, dem.dtype))


def profile_curvature(
    dem: np.ndarray, cell_size: float = 1, nodata: Optional[Number] = None
) -> np.ndarray:
    """Calculate curvature parallel to the slope, where flow accelerates or slows.

    From Zevenbergen and Thorne (1987).

    Args:
        dem: Elevations
        cell_size: Length of a cell's side, in the same units as the elevations.
            Cells must be square.
        nodata: Value of cells which aren't part of the terrain

    Returns:
        A ``float32`` array of curvatures, multiplied by 100
    """
    dem = _grid(dem, "DEM")
    return _richdem.profile_curvature(dem, float(cell_size), _nodata(nodata, dem.dtype))


def minimum_curvature(
    dem: np.ndarray, cell_size: float = 1, nodata: Optional[Number] = None
) -> np.ndarray:
    """Calculate curvature in whichever direction it is least.

    From Wood (1996). This doesn't depend on the direction of the slope. It's negative in
    valleys. The minimum and maximum curvatures add up to :py:func:`curvature`.

    Args:
        dem: Elevations
        cell_size: Length of a cell's side, in the same units as the elevations.
            Cells must be square.
        nodata: Value of cells which aren't part of the terrain

    Returns:
        A ``float32`` array of curvatures, multiplied by 100
    """
    dem = _grid(dem, "DEM")
    return _richdem.minimum_curvature(dem, float(cell_size), _nodata(nodata, dem.dtype))


def maximum_curvature(
    dem: np.ndarray, cell_size: float = 1, nodata: Optional[Number] = None
) -> np.ndarray:
    """Calculate curvature in whichever direction it is greatest.

    From Wood (1996). It's positive on ridges. See :py:func:`minimum_curvature`.

    Args:
        dem: Elevations
        cell_size: Length of a cell's side, in the same units as the elevations.
            Cells must be square.
        nodata: Value of cells which aren't part of the terrain

    Returns:
        A ``float32`` array of curvatures, multiplied by 100
    """
    dem = _grid(dem, "DEM")
    return _richdem.maximum_curvature(dem, float(cell_size), _nodata(nodata, dem.dtype))


def topographic_wetness_index(
    accumulation: np.ndarray,
    slope: np.ndarray,
    cell_size: Union[float, Sequence[float]] = 1,
    min_slope: float = 0.001,
) -> np.ndarray:
    """Calculate where water tends to gather. Also called the compound topographic index.

    From Beven and Kirkby (1979). This is ``ln(a / slope)``, where ``a`` is the specific
    catchment area: the area upstream of a cell divided by the cell's width.

    Args:
        accumulation: Number of cells upstream of each cell, from
            :py:func:`flow_accumulation` or :py:func:`flow_accumulation_from_d8`.
            NoData cells are ``-1``.
        slope: Rise over run, from :py:func:`slope`. NoData cells are NaN. Prefer
            slopes of the original terrain, not those of filled depressions.
        cell_size: Length of a cell's side, or its ``(width, height)``
        min_slope: Lesser slopes are raised to this, since the index of flat cells would
            otherwise be infinite

    Returns:
        A ``float32`` array in which NoData cells are NaN
    """
    accumulation = _grid(accumulation, "accumulation", dtype=np.float64)
    slope = _grid(slope, "slope", dtype=np.float32)
    return _richdem.topographic_wetness_index(
        accumulation, slope, *_cell_size(cell_size), float(min_slope)
    )


def stream_power_index(
    accumulation: np.ndarray,
    slope: np.ndarray,
    cell_size: Union[float, Sequence[float]] = 1,
) -> np.ndarray:
    """Calculate the erosive power of flowing water.

    From Moore et al. (1991). This is ``a * slope``, where ``a`` is the specific
    catchment area: the area upstream of a cell divided by the cell's width. Some authors
    use its logarithm.

    Args:
        accumulation: Number of cells upstream of each cell, from
            :py:func:`flow_accumulation` or :py:func:`flow_accumulation_from_d8`.
            NoData cells are ``-1``.
        slope: Rise over run, from :py:func:`slope`. NoData cells are NaN. Prefer
            slopes of the original terrain, not those of filled depressions.
        cell_size: Length of a cell's side, or its ``(width, height)``

    Returns:
        A ``float32`` array in which NoData cells are NaN
    """
    accumulation = _grid(accumulation, "accumulation", dtype=np.float64)
    slope = _grid(slope, "slope", dtype=np.float32)
    return _richdem.stream_power_index(accumulation, slope, *_cell_size(cell_size))


def surface_area(
    dem: np.ndarray,
    cell_size: Union[float, Sequence[float]] = 1,
    z_scale: float = 1,
    nodata: Optional[Number] = None,
) -> float:
    """Calculate the surface area of the terrain, accounting for its slopes.

    From Jenness (2004).

    Args:
        dem: Elevations
        cell_size: Length of a cell's side, or its ``(width, height)``
        z_scale: Number of horizontal units in a vertical unit
        nodata: Value of cells which aren't part of the terrain

    Returns:
        Area in square horizontal units
    """
    dem = _grid(dem, "DEM")
    return _richdem.surface_area(
        dem, *_cell_size(cell_size), float(z_scale), _nodata(nodata, dem.dtype)
    )


def perimeter(
    dem: np.ndarray,
    cell_size: Union[float, Sequence[float]] = 1,
    nodata: Optional[Number] = None,
) -> float:
    """Calculate the length of the terrain's border with NoData and the edge of the grid.

    Args:
        dem: Elevations
        cell_size: Length of a cell's side, or its ``(width, height)``
        nodata: Value of cells which aren't part of the terrain
    """
    dem = _grid(dem, "DEM")
    return _richdem.perimeter(dem, *_cell_size(cell_size), _nodata(nodata, dem.dtype))


@dataclass(frozen=True)
class DepressionHierarchy:
    """How depressions nest within and spill into one another.

    Generate this with :py:func:`depression_hierarchy`.
    """

    #: Sequence of every :py:class:`Depression`, indexed by label. The first is the
    #: ocean.
    depressions: Depressions
    #: Label of the leaf depression to which each cell belongs
    labels: np.ndarray
    #: Direction (0-8) in which each cell drains
    flowdirs: np.ndarray


def ocean_from_edge(
    dem: np.ndarray, level: float, nodata: Optional[Number] = None
) -> np.ndarray:
    """Find low-lying cells which are connected to the edge of the grid.

    Args:
        dem: Elevations
        level: Elevation at and below which a cell can be ocean
        nodata: Value of cells which aren't part of the terrain. These are always
            ocean.

    Returns:
        A boolean array suitable for :py:func:`depression_hierarchy`
    """
    dem = _grid(dem, "DEM")
    nodata = _nodata(nodata, dem.dtype)
    return _richdem.ocean_from_edge(dem.astype(np.float64), float(level), nodata).astype(bool)


def depression_hierarchy(
    dem: np.ndarray, ocean: np.ndarray, nodata: Optional[Number] = None
) -> DepressionHierarchy:
    """Determine how depressions nest within and spill into one another.

    Water can only leave the grid by way of ocean cells.

    Args:
        dem: Elevations
        ocean: Boolean array indicating the cells to which water ultimately drains.
            At least one must be True. See :py:func:`ocean_from_edge`.
        nodata: Value of cells which aren't part of the terrain. These are treated
            as ocean.
    """
    dem = _grid(dem, "DEM")
    ocean = _grid(ocean, "ocean").astype(bool)
    return DepressionHierarchy(
        *_richdem.depression_hierarchy(
            dem.astype(np.float64), ocean, _nodata(nodata, dem.dtype)
        )
    )


def fill_spill_merge(
    dem: np.ndarray, hierarchy: DepressionHierarchy, water_depth: np.ndarray
) -> np.ndarray:
    """Move water downhill until it reaches the ocean or fills depressions.

    Args:
        dem: Elevations. Must be those used to generate the hierarchy.
        hierarchy: The result of :py:func:`depression_hierarchy`. The ``water_vol`` of
            its depressions is updated. It can be reused.
        water_depth: Depth of the water table: positive for standing water and
            negative for soil which can absorb water.

    Returns:
        The new depth of the water table
    """
    dem = _grid(dem, "DEM", dtype=np.float64)
    water_depth = _grid(water_depth, "water depth", dtype=np.float64)
    return _richdem.fill_spill_merge(
        dem, hierarchy.labels, hierarchy.flowdirs, hierarchy.depressions, water_depth
    )


def perlin_terrain(size: int, seed: int) -> np.ndarray:
    """Generate a square of random terrain using Perlin noise.

    Args:
        size: Width and height of the terrain
        seed: The same seed always gives the same terrain
    """
    if size < 1:
        raise ValueError("The size must be positive!")
    return _richdem.perlin_terrain(size, seed)

"""Direct D8 partitioning. The native kernels do not materialize graphs."""

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from numbers import Integral

import numpy as np


@dataclass(frozen=True)
class PartitionResult:
    labels: np.ndarray | None
    cut_edges: np.ndarray
    partition_weights: np.ndarray
    objective_value: int | Fraction
    lower_bound: int | Fraction
    upper_bound: int | Fraction

    @property
    def divider_cells(self):
        return np.unique(self.cut_edges[:, 1])


def _asarray(value):
    if np.ma.isMaskedArray(value):
        raise TypeError("MaskedArray is unsupported. Use partition_mask to exclude cells.")
    return np.asarray(value)


def _mask(mask, mode, shape):
    if mode not in ("include", "exclude"):
        raise ValueError("mask mode must be 'include' or 'exclude'")
    if mask is None:
        return None
    a = _asarray(mask)
    if a.dtype.kind == "b":
        if a.shape != shape:
            raise ValueError("boolean mask must match flowdirs")
        return np.require(a, requirements=["C", "A"])
    if a.ndim != 1 or (a.size and a.dtype.kind not in "iu"):
        raise ValueError("sparse mask must contain flat integer indices")
    if a.size and (a.min() < 0 or a.max() >= shape[0] * shape[1]):
        raise ValueError("sparse mask index out of bounds")
    return np.unique(a.astype(np.uint32))


def _directions(flowdirs, nodata):
    a = _asarray(flowdirs)
    if a.ndim != 2 or not a.size or a.size > np.iinfo(np.int32).max:
        raise ValueError(
            "flowdirs must be a nonempty 2D array with at most INT32_MAX cells"
        )
    if a.dtype.kind not in "iuf":
        raise ValueError("flowdirs must be numeric")
    # The usual uint8 case needs no conversion. General inputs are
    # normalized in small blocks; invalid excluded cells are ignored.
    if a.dtype == np.uint8 and (
        nodata is None or (isinstance(nodata, Integral) and 0 <= nodata <= 255)
    ):
        return np.require(a, requirements=["C", "A"]), (
            -1 if nodata is None else int(nodata)
        )
    if nodata is not None and a.dtype.kind == "f" and a.itemsize == 4:
        from . import _nodata

        nodata = _nodata(nodata, a.dtype)
    out = np.empty(a.shape, dtype=np.uint8)
    for source, target in np.nditer(
        [a, out],
        flags=["external_loop", "buffered"],
        order="C",
        op_flags=[["readonly"], ["writeonly"]],
        buffersize=65536,
    ):
        valid = (source >= 0) & (source <= 8) & (source == np.floor(source))
        target[:] = 254
        target[valid] = source[valid]
        if nodata is not None:
            missing = np.isnan(source) if np.isnan(nodata) else source == nodata
            target[missing] = 255
    return out, 255


def _root_index(root, shape):
    if root is None:
        return None

    def index(value, size):
        if (
            isinstance(value, (bool, np.bool_))
            or not isinstance(value, Integral)
            or not 0 <= value < size
        ):
            raise ValueError("root must be an in-bounds flat index or (row, col)")
        return int(value)

    rows, cols = shape
    if isinstance(root, np.ma.MaskedArray):
        raise TypeError("root must not be a masked array")
    if isinstance(root, np.ndarray):
        if root.ndim != 1:
            raise ValueError("root array must be one-dimensional")
    if (
        isinstance(root, (Sequence, np.ndarray))
        and not isinstance(root, (str, bytes))
        and len(root) == 2
    ):
        return index(root[0], rows) * cols + index(root[1], cols)
    return index(root, rows * cols)


def _solve(
    flowdirs,
    q,
    nodata,
    weights,
    partition_mask,
    partition_mask_mode,
    divider_mask,
    divider_mask_mode,
    objective,
    return_labels,
    root,
):
    if (
        isinstance(q, (bool, np.bool_))
        or not isinstance(q, Integral)
        or not 1 <= q <= np.iinfo(np.int32).max
    ):
        raise ValueError("q must be a positive integer")
    q = int(q)
    dirs, missing = _directions(flowdirs, nodata)
    domain = _mask(partition_mask, partition_mask_mode, dirs.shape)
    dividers = _mask(divider_mask, divider_mask_mode, dirs.shape)
    if weights is not None:
        weights = _asarray(weights)
        if weights.shape != dirs.shape or weights.dtype.kind not in "iuf":
            raise ValueError("weights must be a numeric array matching flowdirs")
        dtype = weights.dtype.newbyteorder("=")
        if dtype == np.float16:
            dtype = np.dtype(np.float32)
        weights = np.require(weights, dtype=dtype, requirements=["C", "A"])
    from . import _partition

    labels, edges, masses, exponent, value = _partition.partition(
        dirs,
        int(q),
        missing,
        weights,
        domain,
        partition_mask_mode == "exclude",
        dividers,
        divider_mask_mode == "exclude",
        objective,
        return_labels,
        _root_index(root, dirs.shape),
    )
    hi, lo, remainder, denominator, value_exponent = value
    whole = (hi << 64) | lo
    optimum = Fraction(whole * denominator + remainder, denominator)
    if value_exponent < 0:
        optimum /= 1 << -value_exponent
    elif value_exponent > 0:
        optimum *= 1 << value_exponent
    if objective in (0, 1, 3) and value_exponent >= 0:
        optimum = int(optimum)
    if exponent < 0:
        scale = 1 << -exponent
        masses = np.fromiter(
            (Fraction(int(w), scale) for w in masses), dtype=object, count=q
        )
    elif exponent > 0:
        if exponent < 64 and int(masses.max()) <= (2**64 - 1) >> exponent:
            masses <<= exponent
        else:
            masses = np.fromiter(
                (int(w) << exponent for w in masses), dtype=object, count=q
            )
    return PartitionResult(labels, edges, masses, optimum, optimum, optimum)


def _entry_point(name, objective, doc):
    def partition(
        flowdirs,
        q,
        nodata=None,
        weights=None,
        *,
        partition_mask=None,
        partition_mask_mode="include",
        divider_mask=None,
        divider_mask_mode="include",
        return_labels=False,
        root=None,
    ):
        return _solve(
            flowdirs,
            q,
            nodata,
            weights,
            partition_mask,
            partition_mask_mode,
            divider_mask,
            divider_mask_mode,
            objective,
            return_labels,
            root,
        )

    partition.__name__ = partition.__qualname__ = name + "_partition_from_d8"
    partition.__doc__ = doc + (
        "\n\nWeights are scaled exactly by a common power of two. Each scaled "
        "weight and their sum must fit uint64. Fractional float64 weights can "
        "raise OverflowError even for small rasters. If less precision is "
        "acceptable, use float32 or round to integer units. "
        "partition_weights is a NumPy array in label order, with dtype uint64 "
        "or object for fractions and larger integers."
        "\n\nSet root to a zero-based (row, col) sequence, 1-D integer array, "
        "or row-major flat index to "
        "partition only that cell and its upstream contributors. The root "
        "must be selected. NoData and excluded cells stop the traversal. "
        "Only the root itself is checked for an invalid direction code. "
        "Invalid codes elsewhere can silently disconnect upstream branches. "
        "With root=None the entire selected forest is partitioned."
        "\n\nSet return_labels=True to also allocate and return a label raster."
    )
    if objective >= 2:
        partition.__doc__ += (
            " Exact dynamic programming can be slow and memory-intensive for many "
            "parts or large scaled weights. Ctrl-C can interrupt a main-thread solve."
        )
    return partition


min_max_partition_from_d8 = _entry_point(
    "min_max",
    0,
    "Minimize the largest connected part weight over an induced D8 forest.",
)
max_min_partition_from_d8 = _entry_point(
    "max_min",
    1,
    "Maximize the smallest connected part weight over an induced D8 forest.",
)
min_max_abs_dev_partition_from_d8 = _entry_point(
    "min_max_abs_dev",
    2,
    "Minimize the maximum absolute deviation from the global mean.",
)
min_range_partition_from_d8 = _entry_point(
    "min_range", 3, "Minimize the range of connected part weights."
)
min_total_abs_dev_partition_from_d8 = _entry_point(
    "min_total_abs_dev",
    4,
    "Minimize the total absolute deviation from the global mean.",
)
min_sum_squared_dev_partition_from_d8 = _entry_point(
    "min_sum_squared_dev",
    5,
    "Minimize the sum of squared deviations from the global mean.",
)

__all__ = ["PartitionResult"] + [
    name for name in globals() if name.endswith("_partition_from_d8")
]

"""Command-line tools

Those which share a name with an app in RichDEM's `apps` directory behave the same way.

These read a raster, run one of RichDEM's functions on its cells, and write the
result using the georeferencing and metadata of the input. The command itself is
appended to the output's processing history.
"""

from __future__ import annotations

import argparse
import datetime
import functools
import sys
from dataclasses import dataclass
from typing import Any, Callable, Dict, Optional

import numpy as np

import richdem as rd

try:
    import rasterio
except ImportError:
    sys.exit("The command-line tools require rasterio. Try: pip install 'richdem[cli]'")

HISTORY_TAG = "PROCESSING_HISTORY"

#: Function for each flow metric and the option, if any, which it uses
FLOW_METRICS = {
    "D8": (rd.flow_proportions_d8, None),
    "D4": (rd.flow_proportions_d4, None),
    "Rho8": (rd.flow_proportions_rho8, "seed"),
    "Rho4": (rd.flow_proportions_rho4, "seed"),
    "Dinf": (rd.flow_proportions_dinf, None),
    "Quinn": (rd.flow_proportions_quinn, None),
    "Holmgren": (rd.flow_proportions_holmgren, "exponent"),
    "Freeman": (rd.flow_proportions_freeman, "exponent"),
}

#: Function for each terrain attribute and a conversion to apply to its result
TERRAIN_ATTRIBUTES = {
    "slope_riserun": (rd.slope, np.positive),
    "slope_percentage": (rd.slope, lambda x: x * 100),
    "slope_degrees": (rd.slope, lambda x: np.degrees(np.arctan(x))),
    "slope_radians": (rd.slope, np.arctan),
    "aspect": (rd.aspect, None),
    "curvature": (rd.curvature, np.positive),
    "planform_curvature": (rd.planform_curvature, np.positive),
    "profile_curvature": (rd.profile_curvature, np.positive),
    "minimum_curvature": (rd.minimum_curvature, np.positive),
    "maximum_curvature": (rd.maximum_curvature, np.positive),
}


@dataclass
class Raster:
    """The first band of a raster file along with everything needed to write
    another like it"""

    cells: np.ndarray
    nodata: Optional[float]
    crs: Any
    transform: Any
    tags: Dict[str, str]

    @property
    def cell_size(self) -> tuple:
        t = self.transform
        # The off-diagonal terms are zero unless the raster is rotated
        return (float(np.hypot(t.a, t.d)), float(np.hypot(t.b, t.e)))

    @property
    def is_nodata(self) -> np.ndarray:
        ret = np.isnan(self.cells)
        if self.nodata is not None:
            ret |= self.cells == self.nodata
        return ret


def read_raster(filename: str) -> Raster:
    with rasterio.open(filename) as src:
        cells = src.read(1)
        nodata = src.nodata
        if nodata is not None and cells.dtype.kind in "iu":
            # Files may claim a NoData value which none of their cells could hold
            info = np.iinfo(cells.dtype)
            if not (info.min <= nodata <= info.max and nodata == int(nodata)):
                nodata = None
            else:
                nodata = int(nodata)  # Comparing cells with a float would round them
        elif nodata is not None and cells.dtype == np.float32:
            if np.isfinite(nodata) and abs(nodata) > 1.000001 * float(np.finfo(np.float32).max):
                nodata = None
        return Raster(cells, nodata, src.crs, src.transform, src.tags())


def write_raster(filename: str, cells: np.ndarray, nodata: Optional[float], like: Raster) -> None:
    """Write cells using the metadata of the raster they were derived from"""
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")
    software = f"RichDEM v{rd.__version__} (hash={rd._richdem.git_hash})"

    tags = dict(like.tags)
    history = [tags[HISTORY_TAG]] if tags.get(HISTORY_TAG) else []
    tags[HISTORY_TAG] = "\n".join([*history, f"{now} | {software} | {' '.join(sys.argv)}"])
    tags["TIFFTAG_DATETIME"] = now
    tags["TIFFTAG_SOFTWARE"] = software

    with rasterio.open(
        filename,
        "w",
        driver="GTiff",
        height=cells.shape[0],
        width=cells.shape[1],
        count=1,
        dtype=cells.dtype,
        nodata=nodata,
        crs=like.crs,
        transform=like.transform,
    ) as dst:
        dst.write(cells, 1)
        dst.update_tags(**tags)


def _tool(function: Callable[[], None]) -> Callable[[], None]:
    """Display errors, rather than a traceback, and report failure"""

    @functools.wraps(function)
    def wrapper() -> None:
        try:
            function()
        except (ValueError, OSError, rasterio.errors.RasterioError) as error:
            print(f"Error: {error}", file=sys.stderr)
            sys.exit(2)

    return wrapper


def _count(text: str) -> int:
    value = int(text)
    if value < 0:
        raise argparse.ArgumentTypeError("must not be negative")
    return value


def _parser(description: str) -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("-v", "--version", action="version", version=rd.__version__)
    return parser


def _add_files(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("input", help="Elevation model")
    parser.add_argument("output", help="Name of output file")


def _add_topology(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "-t",
        "--topology",
        choices=["D8", "D4"],
        default="D8",
        help="Whether water can move diagonally (D8) or not (D4)",
    )


@_tool
def fill_depressions() -> None:
    parser = _parser("Fill depressions")
    _add_files(parser)
    _add_topology(parser)
    kind = parser.add_mutually_exclusive_group()
    kind.add_argument(
        "-m",
        "--max-size",
        type=_count,
        help="Only fill depressions with at most this many cells",
    )
    kind.add_argument(
        "-g",
        "--gradient",
        action="store_true",
        help="Slope filled depressions ever so slightly so that every cell drains",
    )
    args = parser.parse_args()

    dem = read_raster(args.input)
    options = {"nodata": dem.nodata, "topology": args.topology}
    if args.max_size is not None:
        out = rd.fill_small_depressions(dem.cells, args.max_size, **options)
    elif args.gradient:
        out = rd.fill_depressions_epsilon(dem.cells, **options)
    else:
        out = rd.fill_depressions(dem.cells, **options)
    write_raster(args.output, out, dem.nodata, like=dem)


@_tool
def breach_depressions() -> None:
    parser = _parser("Breach depressions")
    _add_files(parser)
    _add_topology(parser)
    parser.add_argument(
        "-l", "--max-length", type=_count, help="Greatest number of cells in a channel"
    )
    parser.add_argument(
        "-d", "--max-depth", type=float, help="Greatest amount by which a cell can be lowered"
    )
    parser.add_argument(
        "-c",
        "--constrained",
        action="store_true",
        help="Breach depressions which would exceed the limits as far as the limits permit",
    )
    parser.add_argument(
        "-g",
        "--gradient",
        type=float,
        default=0,
        help="How far channels fall with each cell. Requires floating-point elevations. "
        "By default, channels are flat.",
    )
    parser.epilog = (
        "If limits are given, depressions which would exceed them aren't breached unless "
        "--constrained is used. Use "
        "rd_fill_depressions on the output to fill them."
    )
    args = parser.parse_args()
    if args.max_depth is not None and not args.max_depth >= 0:
        parser.error("--max-depth must not be negative")
    if not 0 <= args.gradient < np.inf:
        parser.error("--gradient must be a non-negative number")
    limited = args.max_length is not None or args.max_depth is not None
    if args.constrained and not limited:
        parser.error("--constrained requires --max-length or --max-depth")

    dem = read_raster(args.input)
    options = {"nodata": dem.nodata, "topology": args.topology, "gradient": args.gradient}
    if not limited:
        out = rd.breach_depressions(dem.cells, **options)
    else:
        max_length = 2**32 - 1 if args.max_length is None else args.max_length
        max_depth = np.inf if args.max_depth is None else args.max_depth
        breach = (
            rd.breach_depressions_constrained
            if args.constrained
            else rd.breach_depressions_selective
        )
        out = breach(dem.cells, max_length, max_depth, **options)
    write_raster(args.output, out, dem.nodata, like=dem)


def _add_metric(parser: argparse.ArgumentParser, required: bool, description: str) -> None:
    parser.add_argument("-m", "--method", required=required, choices=FLOW_METRICS, help=description)
    parser.add_argument(
        "-e",
        "--exponent",
        type=float,
        help="Required by Holmgren (suggested: 4-6) and Freeman (suggested: 1.1)",
    )
    parser.add_argument(
        "-s", "--seed", type=_count, help="Used by Rho8 and Rho4. Random if it isn't given"
    )


def _metric(parser: argparse.ArgumentParser, args: argparse.Namespace) -> Optional[Callable]:
    """The metric the user chose, which takes a DEM and its NoData value"""
    metric, option = FLOW_METRICS[args.method] if args.method else (None, None)
    options = {k: getattr(args, k) for k in ("exponent", "seed") if getattr(args, k) is not None}
    for name in options:
        if name != option:
            parser.error(f"{args.method or 'The default method'} doesn't use --{name}")
    if option == "exponent" and not options:
        parser.error(f"{args.method} requires --exponent")
    return metric and functools.partial(metric, **options)


@_tool
def flow_accumulation() -> None:
    parser = _parser("Calculate the number of cells whose flow passes through each cell")
    _add_files(parser)
    _add_metric(parser, required=True, description="How to apportion flow")
    args = parser.parse_args()
    metric = _metric(parser, args)

    dem = read_raster(args.input)
    out = rd.flow_accumulation(metric(dem.cells, nodata=dem.nodata))
    write_raster(args.output, out, -1, like=dem)


@_tool
def upslope_cells() -> None:
    parser = _parser(
        "Find the cells from which water reaches any of a set of targets, such as a gauge, "
        "stream, or lake"
    )
    parser.add_argument("input", help="Elevation model")
    parser.add_argument("targets", help="Raster in which cells other than 0 and NoData are targets")
    parser.add_argument(
        "output", help="Raster in which 1 indicates the targets and the cells upslope of them"
    )
    _add_metric(
        parser,
        required=False,
        description="How to apportion flow. Water stops in depressions. By default, water goes "
        "to one neighbour and leaves depressions along the lowest path, so don't fill or breach "
        "them.",
    )
    args = parser.parse_args()
    metric = _metric(parser, args)

    dem = read_raster(args.input)
    targets = read_raster(args.targets)
    mask = (targets.cells != 0) & ~targets.is_nodata
    if metric is None:
        flowdirs = rd.flow_directions_least_cost(dem.cells, nodata=dem.nodata)
        upslope = rd.upslope_cells_from_d8(flowdirs, mask, nodata=255)
    else:
        upslope = rd.upslope_cells(metric(dem.cells, nodata=dem.nodata), mask)
    out = np.where(dem.is_nodata, 255, upslope).astype(np.uint8)
    write_raster(args.output, out, 255, like=dem)


@_tool
def terrain_attribute() -> None:
    parser = _parser("Calculate a terrain attribute")
    _add_files(parser)
    parser.add_argument(
        "-a",
        "--attrib",
        required=True,
        choices=TERRAIN_ATTRIBUTES,
        help="Terrain attribute to calculate",
    )
    parser.add_argument(
        "-z",
        "--zscale",
        type=float,
        default=1.0,
        help="Scale elevations by this factor. Use it to convert them to horizontal units.",
    )
    args = parser.parse_args()
    if not 0 < args.zscale < np.inf:
        parser.error("--zscale must be positive")

    dem = read_raster(args.input)
    function, convert = TERRAIN_ATTRIBUTES[args.attrib]
    cell_size: Any = dem.cell_size
    if function not in (rd.slope, rd.aspect):
        if not np.isclose(*cell_size):
            raise ValueError("Curvatures can only be calculated for square cells!")
        cell_size = cell_size[0]
    out = function(dem.cells, cell_size=cell_size, nodata=dem.nodata)
    # Slopes and curvatures are proportional to the elevations. Aspects don't change.
    if convert is not None:
        out = convert(out.astype(np.float64) * args.zscale).astype(np.float32)
    write_raster(args.output, out, np.nan, like=dem)


@_tool
def flow_directions_least_cost() -> None:
    parser = _parser(
        "Determine D8 flow directions. Water leaves depressions along the lowest path, so "
        "don't fill or breach them."
    )
    _add_files(parser)
    args = parser.parse_args()

    dem = read_raster(args.input)
    out = rd.flow_directions_least_cost(dem.cells, nodata=dem.nodata)
    write_raster(args.output, out, 255, like=dem)


@_tool
def watersheds() -> None:
    parser = _parser(
        "Label the cells which drain to the same place on the edge of the DEM or next to "
        "NoData. Water leaves depressions along the lowest path, so don't fill or breach them."
    )
    _add_files(parser)
    args = parser.parse_args()

    dem = read_raster(args.input)
    out = rd.watersheds(dem.cells, nodata=dem.nodata)
    write_raster(args.output, out, -1, like=dem)


def _add_index_files(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("accumulation", help="Number of cells upstream, from rd_flow_accumulation")
    parser.add_argument("slope", help="From rd_terrain_attribute --attrib slope_riserun")
    parser.add_argument("output", help="Name of output file")


def _write_index(args: argparse.Namespace, function: Callable, **options: float) -> None:
    accum = read_raster(args.accumulation)
    slope = read_raster(args.slope)
    out = function(
        np.where(accum.is_nodata, -1, accum.cells),
        np.where(slope.is_nodata, np.nan, slope.cells),
        cell_size=accum.cell_size,
        **options,
    )
    write_raster(args.output, out, np.nan, like=accum)


@_tool
def topographic_wetness_index() -> None:
    parser = _parser(
        "Calculate the topographic wetness index, which shows where water tends to gather"
    )
    _add_index_files(parser)
    parser.add_argument(
        "-m",
        "--min-slope",
        type=float,
        default=0.001,
        help="Lesser slopes are raised to this (Default: 0.001)",
    )
    args = parser.parse_args()
    if not 0 < args.min_slope < np.inf:
        parser.error("--min-slope must be positive")
    _write_index(args, rd.topographic_wetness_index, min_slope=args.min_slope)


@_tool
def stream_power_index() -> None:
    parser = _parser(
        "Calculate the stream power index, which is the erosive power of flowing water"
    )
    _add_index_files(parser)
    _write_index(parser.parse_args(), rd.stream_power_index)


@_tool
def info() -> None:
    parser = _parser("Display information about a raster")
    parser.add_argument("raster", help="Raster to inspect")
    parser.add_argument("-s", "--show", action="store_true", help="Plot the raster")
    parser.add_argument("--cmap", default="jet", help="Colormap (Default: jet)")
    parser.add_argument("--vmin", type=float, help="Value at the bottom of the colormap")
    parser.add_argument("--vmax", type=float, help="Value at the top of the colormap")
    args = parser.parse_args()

    raster = read_raster(args.raster)
    height, width = raster.cells.shape

    print(f"File      = {args.raster}")
    print(f"Data type = {raster.cells.dtype}")
    print(f"Width     = {width}")
    print(f"Height    = {height}")
    print(f"NoData    = {raster.nodata}")
    print(f"Cell size = {raster.cell_size[0]} x {raster.cell_size[1]}")
    print(f"CRS       = {raster.crs}")
    print("Metadata:")
    for key, value in raster.tags.items():
        if key != HISTORY_TAG:
            print(f"\t{key} = {value}")
    print("Processing History:")
    for line in raster.tags.get(HISTORY_TAG, "").splitlines():
        if line.strip():
            print(f"\t{line.strip()}")

    if args.show:
        rd.show(raster.cells, nodata=raster.nodata, cmap=args.cmap, vmin=args.vmin, vmax=args.vmax)


@_tool
def compare() -> None:
    parser = _parser(
        "Compare two rasters. The exit status is 0 if they're the same and 1 if they differ."
    )
    parser.add_argument("raster1")
    parser.add_argument("raster2")
    args = parser.parse_args()

    a = read_raster(args.raster1)
    b = read_raster(args.raster2)
    differs = False

    def parts(cells: np.ndarray) -> tuple:
        """Two float64 arrays whose sum is exactly equal to the cells"""
        if cells.dtype not in (np.int64, np.uint64):
            return cells.astype(np.float64), 0.0
        # This has the sign of the cell, so both parts do
        low = np.fmod(cells, cells.dtype.type(2**32))
        return (cells - low).astype(np.float64), low.astype(np.float64)

    def report(message: str) -> None:
        nonlocal differs
        differs = True
        print(message)

    if a.nodata != b.nodata and not (
        a.nodata is not None and b.nodata is not None and np.isnan([a.nodata, b.nodata]).all()
    ):
        report("NoData values differ")
    if a.transform != b.transform:
        report("Geotransforms differ")
    if a.crs != b.crs:
        report("Projections differ")
    if a.cells.shape != b.cells.shape:
        report("Dimensions differ")
        sys.exit(1)

    nodata_a, nodata_b = a.is_nodata, b.is_nodata
    both = ~nodata_a & ~nodata_b
    # Converting 64-bit integers to float64 would round them. Subtracting their parts is
    # only zero if they're equal.
    (high_a, low_a), (high_b, low_b) = parts(a.cells[both]), parts(b.cells[both])
    diff = np.abs((high_a - high_b) + (low_a - low_b))
    diff[np.isnan(diff)] = 0  # Infinite cells which are equal
    count = np.count_nonzero(nodata_a != nodata_b) + np.count_nonzero(diff)
    print(f"Number of cells which differ = {count}")
    if diff.size > 0:
        greatest = diff.max()
        # Scale the differences so that squaring or summing them can't overflow or underflow
        scale = greatest if 0 < greatest < np.inf else 1.0
        scaled = diff / scale
        print(f"Greatest difference = {greatest:.6g}")
        print(f"Mean difference = {scale * scaled.mean():.6g}")
        print(f"RMS difference = {scale * np.sqrt(np.mean(scaled**2)):.6g}")
    sys.exit(int(differs or count > 0))

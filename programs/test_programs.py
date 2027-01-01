"""Check the results of the tiled MPI programs

The programs must be built first. Point RICHDEM_BUILD at the build directory:

    cmake -S . -B build && cmake --build build
    pip install numpy pytest rasterio
    RICHDEM_BUILD=build pytest programs/test_programs.py

The algorithms have their own, far more thorough, tests in `tests/tiled_tests.cpp`. These tests are of reading, writing, and communicating.
"""

import heapq
import os
import subprocess
from pathlib import Path

import numpy as np
import pytest
import rasterio
from rasterio.transform import Affine

BUILD = Path(os.environ.get("RICHDEM_BUILD", "build")).resolve()
FILL = BUILD / "programs/parallel_priority_flood/parallel_pf.exe"
FILL_COMPRESSED = FILL.with_name("parallel_pf_with_compression.exe")
BREACH = BUILD / "programs/parallel_breach/parallel_breach.exe"
FLATS = BUILD / "programs/parallel_flat_resolution/parallel_flat_resolution.exe"
ACCUMULATE = BUILD / "programs/parallel_d8_accum/parallel_d8_accum.exe"

#: RichDEM's flow directions, as (dy, dx). 0 is no flow.
D8 = [(0, 0), (0, -1), (-1, -1), (-1, 0), (-1, 1), (0, 1), (1, 1), (1, 0), (1, -1)]


def mpirun(processes, *args, fails=False):
    command = ["mpirun", "-n", processes, *args]
    env = {
        **os.environ,
        # Open MPI refuses to use more processes than there are cores, or to run as
        # root (which containers do), unless told otherwise
        "OMPI_MCA_rmaps_base_oversubscribe": "1",
        "PRTE_MCA_rmaps_default_mapping_policy": ":oversubscribe",  # Open MPI 5
        "OMPI_ALLOW_RUN_AS_ROOT": "1",
        "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM": "1",
    }
    result = subprocess.run(
        [str(c) for c in command], env=env, capture_output=True, text=True, timeout=60
    )
    if fails:
        assert result.returncode != 0
    else:
        assert result.returncode == 0, result.stderr[-3000:]
    return result.stderr


def write(path, cells, nodata, transform=Affine(1, 0, 500, 0, -1, 900)):
    height, width = cells.shape
    with rasterio.open(
        path, "w", driver="GTiff", height=height, width=width, count=1,
        dtype=cells.dtype, nodata=nodata, transform=transform, crs="EPSG:32615",
    ) as dst:  # fmt: skip
        dst.write(cells, 1)


def read_tiles(folder, shape, dtype, x0=500, y0=900):
    """Put tiles back together using their georeferencing"""
    out = np.full(shape, 77, dtype=dtype)
    count = np.zeros(shape, dtype=int)
    for path in folder.glob("*.tif"):
        with rasterio.open(path) as src:
            cells = src.read(1)
            x = round(src.transform.c - x0)
            y = round(y0 - src.transform.f)
        window = np.s_[y : y + cells.shape[0], x : x + cells.shape[1]]
        out[window] = cells
        count[window] += 1
    return out, count


def neighbours(shape, y, x):
    for n in range(1, 9):
        ny, nx = y + D8[n][0], x + D8[n][1]
        yield n, ny, nx, 0 <= ny < shape[0] and 0 <= nx < shape[1]


def fill(dem, nodata):
    """Priority-Flood. Also returns flow directions which drain every cell."""
    filled = dem.copy()
    flowdirs = np.full(dem.shape, 255, dtype=np.uint8)
    done = dem == nodata
    queue = []
    for y, x in np.argwhere(~done):
        for n, ny, nx, inside in neighbours(dem.shape, y, x):
            if not inside or dem[ny, nx] == nodata:
                heapq.heappush(queue, (dem[y, x], y, x))
                flowdirs[y, x] = n
                break
    for _, y, x in queue:
        done[y, x] = True
    while queue:
        z, y, x = heapq.heappop(queue)
        for n, ny, nx, inside in neighbours(dem.shape, y, x):
            if inside and not done[ny, nx]:
                done[ny, nx] = True
                filled[ny, nx] = max(z, dem[ny, nx])
                flowdirs[ny, nx] = (n + 3) % 8 + 1
                heapq.heappush(queue, (filled[ny, nx], ny, nx))
    return filled, flowdirs


def accumulate(flowdirs, nodata):
    accum = (flowdirs != nodata).astype(int)
    waiting = np.zeros(flowdirs.shape, dtype=int)
    target = {}
    for y, x in np.argwhere(flowdirs != nodata):
        ny, nx = y + D8[flowdirs[y, x]][0], x + D8[flowdirs[y, x]][1]
        inside = 0 <= ny < flowdirs.shape[0] and 0 <= nx < flowdirs.shape[1]
        if inside and flowdirs[ny, nx] != nodata:
            target[y, x] = (ny, nx)
            waiting[ny, nx] += 1
    ready = [tuple(c) for c in np.argwhere((waiting == 0) & (flowdirs != nodata))]
    while ready:
        c = ready.pop()
        if c in target:
            accum[target[c]] += accum[c]
            waiting[target[c]] -= 1
            if waiting[target[c]] == 0:
                ready.append(target[c])
    return accum


def terrain(shape, dtype, nodata):
    rng = np.random.default_rng(5)
    dem = rng.integers(1, 60, shape).astype(dtype)
    # Put holes in it, some of which cross tiles
    dem[rng.random(shape) < 0.01] = nodata
    dem[20:35, 30:70] = nodata
    return dem


@pytest.mark.parametrize("retention", ("@evict", "@retain", "disk"))
@pytest.mark.parametrize("processes", (1, 2, 5))
@pytest.mark.parametrize("tile", ((40, 30), (7, 93), (-1, -1)))
@pytest.mark.parametrize("dtype,nodata", (("float32", -9999), ("int16", 32767)))
def test_fill(tmp_path, retention, processes, tile, dtype, nodata):
    dem = terrain((93, 121), dtype, nodata)
    write(tmp_path / "dem.tif", dem, nodata)
    out = tmp_path / "out"
    out.mkdir()
    if retention == "disk":
        retention = tmp_path / "cache-%n-"
    mpirun(
        processes, FILL, "-w", tile[0], "-h", tile[1],
        "one", retention, tmp_path / "dem.tif", out / "%n.tif",
    )  # fmt: skip
    result, count = read_tiles(out, dem.shape, dtype)
    assert (count == 1).all()
    np.testing.assert_array_equal(result, fill(dem, nodata)[0])


def split(tmp_path, dem, nodata, tile, missing, flipped):
    """Write a 3x4 grid of tiles and a layout file"""
    step = -1 if flipped else 1
    layout = []
    for ty in range(3):
        row = []
        for tx in range(4):
            if (ty, tx) in missing:
                row.append("")
                continue
            cells = dem[ty * tile : (ty + 1) * tile, tx * tile : (tx + 1) * tile][::step]
            top = 900 - ty * tile - (tile if flipped else 0)
            write(tmp_path / f"in{ty}{tx}.tif", cells, nodata, Affine(1, 0, tx * tile, 0, -step, top))
            row.append(f"in{ty}{tx}.tif")
        layout.append(",".join(row))
    (tmp_path / "in.layout").write_text("\n".join(layout) + "\n")


def check_layout(out, expected, tile, missing, flipped):
    step = -1 if flipped else 1
    for ty in range(3):
        for tx in range(4):
            if (ty, tx) in missing:
                continue
            with rasterio.open(out / f"in{ty}{tx}.tif") as src:
                result = src.read(1)[::step]
            want = expected[ty * tile : (ty + 1) * tile, tx * tile : (tx + 1) * tile]
            np.testing.assert_array_equal(result, want)


@pytest.mark.parametrize("flipped", (False, True))
def test_fill_layout(tmp_path, flipped):
    """Tiles from separate files. Some are missing. North can be at the bottom."""
    nodata = -9999
    tile = 20
    dem = terrain((60, 80), "float32", nodata)
    missing = {(0, 0), (1, 2)}
    for ty, tx in missing:
        dem[ty * tile : (ty + 1) * tile, tx * tile : (tx + 1) * tile] = nodata

    out = tmp_path / "out"
    out.mkdir()
    split(tmp_path, dem, nodata, tile, missing, flipped)
    mpirun(3, FILL, "many", "@evict", tmp_path / "in.layout", out / "%f.tif")

    check_layout(out, fill(dem, nodata)[0], tile, missing, flipped)


@pytest.mark.skipif(not FILL_COMPRESSED.exists(), reason="Built without Boost")
def test_fill_compressed(tmp_path):
    """Intermediate results are the same after being compressed"""
    dem = terrain((93, 121), "float32", -9999)
    write(tmp_path / "dem.tif", dem, -9999)
    out = tmp_path / "out"
    out.mkdir()
    cache = tmp_path / "cache"
    cache.mkdir()
    mpirun(
        2, FILL_COMPRESSED, "-w", 40, "-h", 30,
        "one", cache / "%n-", tmp_path / "dem.tif", out / "%n.tif",
    )  # fmt: skip
    result, count = read_tiles(out, dem.shape, "float32")
    assert (count == 1).all()
    np.testing.assert_array_equal(result, fill(dem, -9999)[0])
    assert not list(cache.iterdir())  # It cleans up after itself


@pytest.mark.parametrize("processes", (1, 4))
def test_failure_on_one_process(tmp_path, processes):
    """If one process fails, the others stop rather than waiting for it"""
    dem = terrain((60, 80), "float32", -9999)
    split(tmp_path, dem, -9999, 20, set(), False)
    (tmp_path / "in12.tif").write_text("This is not a raster")
    args = (FILL, "many", "@evict", tmp_path / "in.layout", tmp_path / "%f-out.tif")
    assert "in12.tif" in mpirun(processes, *args, fails=True)


def test_mismatched_tiles(tmp_path):
    dem = terrain((60, 80), "float32", -9999)
    split(tmp_path, dem, -9999, 20, set(), False)
    args = (FILL, "many", "@evict", tmp_path / "in.layout", tmp_path / "%f-out.tif")
    tile = tmp_path / "in12.tif"
    write(tile, dem[:20, :20].astype("int16"), -9999)
    assert "data type" in mpirun(3, *args, fails=True)
    write(tile, dem[:20, :19], -9999)
    mpirun(3, *args, fails=True)


@pytest.mark.parametrize(
    "args,message",
    (
        ((), "Expected 4 arguments"),
        (("few", "@evict", "in.tif", "%n.tif"), "'many' or 'one'"),
        (("one", "@keep", "in.tif", "%n.tif"), "retention"),
        (("one", "@evict", "in.tif", "out.tif"), "%n"),
        (("one", "@evict", "in.tif", "%f.tif"), "%f"),
        (("one", "%n", "in.tif", "%n"), "differ"),
        (("one", "@evict", "in.tif", "%n.tif", "-w"), "number"),
        (("one", "@evict", "in.tif", "%n.tif", "-w", "5x"), "5x"),
        (("one", "@evict", "in.tif", "%n.tif", "-w", "0"), "'0'"),
        (("one", "@evict", "in.tif", "%n.tif", "--bad"), "--bad"),
    ),
)
def test_bad_arguments(args, message):
    assert message in mpirun(2, FILL, *args, fails=True)


@pytest.mark.parametrize("retention", ("@evict", "@retain", "disk"))
@pytest.mark.parametrize("tile", ((40, 30), (7, 93), (1, 50), (50, 1), (-1, -1)))
def test_accumulate(tmp_path, retention, tile):
    nodata = 255
    flowdirs = fill(terrain((93, 121), "float32", -9999), -9999)[1]
    write(tmp_path / "flowdirs.tif", flowdirs, nodata)
    out = tmp_path / "out"
    out.mkdir()
    if retention == "disk":
        retention = tmp_path / "cache-%n-"
    mpirun(
        4, ACCUMULATE, "-w", tile[0], "-h", tile[1],
        "one", retention, tmp_path / "flowdirs.tif", out / "%n.tif",
    )  # fmt: skip
    result, count = read_tiles(out, flowdirs.shape, float)
    assert (count == 1).all()
    data = flowdirs != nodata
    np.testing.assert_array_equal(result[data], accumulate(flowdirs, nodata)[data])
    assert len(np.unique(result[~data])) == 1


@pytest.mark.parametrize("flipped", (False, True))
def test_accumulate_layout(tmp_path, flipped):
    """Tiles from separate files. Some are missing. North can be at the bottom."""
    nodata = 255
    tile = 20
    dem = terrain((60, 80), "float32", -9999)
    missing = {(0, 0), (1, 2)}
    for ty, tx in missing:
        dem[ty * tile : (ty + 1) * tile, tx * tile : (tx + 1) * tile] = -9999
    flowdirs = fill(dem, -9999)[1]

    out = tmp_path / "out"
    out.mkdir()
    split(tmp_path, flowdirs, nodata, tile, missing, flipped)
    mpirun(3, ACCUMULATE, "many", "@evict", tmp_path / "in.layout", out / "%f.tif")

    expected = accumulate(flowdirs, nodata)
    expected[flowdirs == nodata] = -1
    check_layout(out, expected, tile, missing, flipped)


def steps_from(sources, flat, dem):
    """One more than the distance to the nearest source at the same elevation, walking through flats"""
    steps = np.zeros(flat.shape, dtype=int)
    queue = [tuple(c) for c in np.argwhere(sources)]
    for c in queue:
        steps[c] = 1
    for y, x in queue:
        for _, ny, nx, inside in neighbours(flat.shape, y, x):
            if inside and flat[ny, nx] and dem[ny, nx] == dem[y, x] and steps[ny, nx] == 0:
                steps[ny, nx] = steps[y, x] + 1
                queue.append((ny, nx))
    return steps


def flat_directions(dem, nodata):
    """D8 flow directions, including those of flats"""
    flowdirs = np.zeros(dem.shape, dtype=np.uint8)
    flowdirs[dem == nodata] = 255
    height, width = dem.shape
    # The edges of the DEM drain outwards
    edges = {(0, 0): 2, (0, width - 1): 4, (height - 1, width - 1): 6, (height - 1, 0): 8}
    for y, x in np.argwhere(dem != nodata):
        if (y, x) in edges:
            flowdirs[y, x] = edges[y, x]
        elif x in (0, width - 1):
            flowdirs[y, x] = 1 if x == 0 else 5
        elif y in (0, height - 1):
            flowdirs[y, x] = 3 if y == 0 else 7
        else:
            around = [(n, dem[ny, nx]) for n, ny, nx, _ in neighbours(dem.shape, y, x)]
            holes = sorted((1 - n % 2, n) for n, z in around if z == nodata)
            slopes = [(-(float(dem[y, x]) - z) / (1 if n % 2 else 2**0.5), n) for n, z in around]
            if holes:
                flowdirs[y, x] = holes[0][1]
            elif min(slopes)[0] < 0:
                flowdirs[y, x] = min(slopes)[1]

    flat = flowdirs == 0
    low = np.zeros(dem.shape, dtype=bool)
    high = np.zeros(dem.shape, dtype=bool)
    for y, x in np.argwhere(flat):
        for _, ny, nx, _ in neighbours(dem.shape, y, x):
            low[ny, nx] |= dem[ny, nx] == dem[y, x] and not flat[ny, nx]
            high[y, x] |= dem[ny, nx] > dem[y, x]
    towards = steps_from(low, flat, dem)
    increments = 2 * towards - steps_from(high, flat, dem)
    increments[low] = increments.min() - 1
    for y, x in np.argwhere(flat & (towards > 0)):
        flowdirs[y, x] = min(
            (increments[ny, nx], 1 - n % 2, n)
            for n, ny, nx, _ in neighbours(dem.shape, y, x)
            if dem[ny, nx] == dem[y, x]
        )[2]
    return flowdirs


def lakes(shape, dtype, nodata):
    """Terrain with flats which cover many tiles and have islands, once it's filled"""
    dem = terrain(shape, dtype, nodata)
    rng = np.random.default_rng(6)
    dem[5:-5, 5:-5] = np.where(rng.random((shape[0] - 10, shape[1] - 10)) < 0.9, 3, dem[5:-5, 5:-5])
    dem[20:35, 30:70] = 50
    return fill(dem, nodata)[0]


@pytest.mark.parametrize("retention", ("@evict", "@retain", "disk"))
@pytest.mark.parametrize("processes,tile", ((1, (40, 30)), (4, (7, 93)), (4, (9, 8)), (2, (-1, -1))))
@pytest.mark.parametrize("dtype,nodata", (("float32", -9999), ("int16", 32767)))
def test_flats(tmp_path, retention, processes, tile, dtype, nodata):
    dem = lakes((93, 121), dtype, nodata)
    write(tmp_path / "dem.tif", dem, nodata)
    out = tmp_path / "out"
    out.mkdir()
    if retention == "disk":
        retention = tmp_path / "cache-%n-"
    mpirun(
        processes, FLATS, "-w", tile[0], "-h", tile[1],
        "one", retention, tmp_path / "dem.tif", out / "%n.tif",
    )  # fmt: skip
    result, count = read_tiles(out, dem.shape, "uint8")
    assert (count == 1).all()
    assert (result != 0).all()  # Everything drains
    np.testing.assert_array_equal(result, flat_directions(dem, nodata))
    assert not list(tmp_path.glob("cache*"))


@pytest.mark.parametrize("flipped", (False, True))
def test_flats_layout(tmp_path, flipped):
    """Tiles from separate files. Some are missing. North can be at the bottom."""
    nodata = -9999
    tile = 20
    dem = lakes((60, 80), "float32", nodata)
    missing = {(0, 0), (1, 2)}
    for ty, tx in missing:
        dem[ty * tile : (ty + 1) * tile, tx * tile : (tx + 1) * tile] = nodata

    out = tmp_path / "out"
    out.mkdir()
    split(tmp_path, dem, nodata, tile, missing, flipped)
    mpirun(3, FLATS, "many", "@evict", tmp_path / "in.layout", out / "%f.tif")

    check_layout(out, flat_directions(dem, nodata), tile, missing, flipped)


def breach(tmp_path, dem, nodata, *args, processes=1, retention="@retain"):
    """Breach a DEM with the given options and put the resulting tiles back together"""
    out = tmp_path / f"out{len(list(tmp_path.iterdir()))}"
    out.mkdir()
    if retention == "disk":
        retention = out / "cache-%n-"
    write(tmp_path / "dem.tif", dem, nodata)
    mpirun(processes, BREACH, *args, "one", retention, tmp_path / "dem.tif", out / "%n.tif")
    result, count = read_tiles(out, dem.shape, dem.dtype)
    assert (count == 1).all()
    assert not list(out.glob("*.dat"))
    return result


@pytest.mark.parametrize("retention", ("@evict", "@retain", "disk"))
@pytest.mark.parametrize("tile", ((40, 30), (7, 93)))
@pytest.mark.parametrize("dtype,nodata", (("float32", -9999), ("int16", 32767)))
def test_breach(tmp_path, retention, tile, dtype, nodata):
    dem = terrain((93, 121), dtype, nodata)
    limits = ("--max-depth", 20, "--max-length", 3)
    tiles = ("-w", tile[0], "-h", tile[1])

    whole = breach(tmp_path, dem, nodata, *limits)
    tiled = breach(tmp_path, dem, nodata, *limits, *tiles, processes=4, retention=retention)
    np.testing.assert_array_equal(tiled, whole)
    assert (whole <= dem).all() and (whole < dem).any()
    assert (dem - whole <= 20).all()

    # This has another round
    filled = breach(tmp_path, dem, nodata, "--fill", *limits, *tiles, processes=3, retention=retention)
    np.testing.assert_array_equal(filled, fill(whole, nodata)[0])


@pytest.mark.parametrize("retention", ("@evict", "disk"))
def test_breach_gradient(tmp_path, retention):
    nodata = -9999
    dem = terrain((93, 121), "float32", nodata)
    options = ("--gradient", 0.01, "--max-depth", 30)
    whole = breach(tmp_path, dem, nodata, *options)
    tiled = breach(tmp_path, dem, nodata, *options, "-w", 40, "-h", 30, processes=3, retention=retention)
    np.testing.assert_array_equal(tiled, whole)
    flat = breach(tmp_path, dem, nodata, "--max-depth", 30)
    assert (whole != flat).any()

    # Water can always move downwards from cells which were lowered
    for y, x in np.argwhere(whole < dem):
        assert any(
            not inside or dem[ny, nx] == nodata or whole[ny, nx] < whole[y, x]
            for _, ny, nx, inside in neighbours(dem.shape, y, x)
        )

    write(tmp_path / "dem.tif", dem.astype("int16"), nodata)
    args = ("one", "@evict", tmp_path / "dem.tif", tmp_path / "%n.tif", *options)
    assert "floating-point" in mpirun(2, BREACH, *args, fails=True)


def test_breach_options(tmp_path):
    nodata = -9999
    dem = terrain((60, 80), "float32", nodata)
    complete = breach(tmp_path, dem, nodata)
    np.testing.assert_array_equal(complete, fill(complete, nodata)[0])
    partial = breach(tmp_path, dem, nodata, "--max-depth", 20)
    selective = breach(tmp_path, dem, nodata, "--max-depth", 20, "--all-or-nothing")
    assert (complete <= partial).all() and (partial <= selective).all()
    assert (complete < partial).any() and (partial < selective).any()
    np.testing.assert_array_equal(breach(tmp_path, dem, nodata, "--max-depth", 0), dem)


@pytest.mark.parametrize("value", ("-1", "nan", "5x", "", None))
def test_breach_bad_limits(value):
    args = ("--max-depth",) if value is None else ("--max-depth", value)
    assert "E " in mpirun(2, BREACH, "one", "@evict", "in.tif", "%n.tif", *args, fails=True)


def test_breach_bad_length():
    args = ("one", "@evict", "in.tif", "%n.tif", "--max-length", "2.5")
    assert "whole number" in mpirun(2, BREACH, *args, fails=True)

"""Check the results of the command-line apps

The apps must be built first. Point RICHDEM_BUILD at the build directory:

    cmake -S . -B build && cmake --build build
    pip install numpy pytest rasterio
    RICHDEM_BUILD=build pytest apps/test_apps.py

The algorithms have their own tests. These tests are of whether the apps choose the
right algorithm and handle files, NoData, and errors properly.
"""

import os
import subprocess
from pathlib import Path

import numpy as np
import pytest
import rasterio
from rasterio.transform import Affine

APPS = Path(os.environ["RICHDEM_BUILD"]).resolve() / "apps"
N = -9999


def run(app, *args, fails=False):
    ret = subprocess.run([APPS / f"{app}.exe", *map(str, args)], capture_output=True, text=True)
    assert (ret.returncode != 0) == fails, ret.stdout + ret.stderr
    return ret.stderr if fails else ret.stdout


def write(path, cells, nodata=N, dtype="float32", cell=(1, 1)):
    cells = np.asarray(cells, dtype=dtype)
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=cells.shape[0],
        width=cells.shape[1],
        count=1,
        dtype=cells.dtype,
        nodata=nodata,
        transform=Affine(cell[0], 0, 500, 0, -cell[1], 900),
    ) as dst:
        dst.write(cells, 1)
    return path


def read(path):
    """Read a raster, replacing NoData with NaN"""
    with rasterio.open(path) as src:
        assert src.transform.c == 500 and src.transform.f == 900
        assert "PROCESSING_HISTORY" in src.tags()
        return src.read(1, masked=True).astype(float).filled(np.nan)


@pytest.fixture
def dem(tmp_path):
    """Contains two depressions, one of which drains into NoData"""
    return write(
        tmp_path / "dem.tif",
        [
            [9, 9, 9, 9, 9, 9],
            [9, 1, 9, 2, 3, 9],
            [9, 9, 9, 9, 9, N],
        ],
    )


def test_flood(tmp_path, dem):
    out = tmp_path / "out.tif"
    run("rd_fill_depressions", dem, out)
    expected = np.full((3, 6), 9.0)
    expected[1, 3:5] = 3  # The 3 drains into NoData
    expected[2, 5] = np.nan
    np.testing.assert_array_equal(read(out), expected)


def test_flood_small(tmp_path):
    dem = write(tmp_path / "dem.tif", [[9] * 6, [9, 1, 9, 2, 3, 9], [9] * 6])
    out = tmp_path / "out.tif"
    run("rd_fill_depressions", dem, out, "--max-size", 1)
    np.testing.assert_array_equal(read(out)[1], [9, 9, 9, 2, 3, 9])


def test_mask_and_has(tmp_path, dem):
    out = tmp_path / "out.tif"
    run("rd_depressions_mask", dem, out)
    np.testing.assert_array_equal(
        read(out), [[0, 0, 0, 0, 0, 0], [0, 1, 0, 1, 0, 0], [0, 0, 0, 0, 0, np.nan]]
    )
    assert "m Depressions found." in run("rd_depressions_has", dem)
    run("rd_fill_depressions", dem, out)
    assert "m No depressions found." in run("rd_depressions_has", out)


def test_breach(tmp_path):
    dem = write(tmp_path / "dem.tif", [[9] * 5, [9, 2, 2, 5, 0], [9] * 5])
    out = tmp_path / "out.tif"
    breached = [9, 2, 2, 2, 0]
    unchanged = [9, 2, 2, 5, 0]
    for limits, expected in [
        ([], breached),
        (["-l", 2, "-d", 3], breached),
        (["-l", 2], breached),
        (["-l", 1], unchanged),
        (["-l", 1, "-d", 3], unchanged),
        (["-d", 2], unchanged),
    ]:
        run("rd_breach_depressions", dem, out, *limits)
        np.testing.assert_array_equal(read(out)[1], expected)


def test_flow_directions(tmp_path):
    dem = write(tmp_path / "dem.tif", [[9] * 5, [9, 5, 5, 5, 1], [9, 9, 9, 9, N]])
    out = tmp_path / "out"
    run("rd_d8_flowdirs", dem, out)
    a = read(f"{out}-flowdirs.tif")
    np.testing.assert_array_equal(a[1, 1:4], [5, 5, 6])
    assert np.isnan(a[2, 4])
    run("rd_flood_for_flowdirs", dem, f"{out}.tif")
    np.testing.assert_array_equal(read(f"{out}.tif"), a)
    assert "m No loops found." in run("rd_loop_check", f"{out}.tif")


def test_loop_check(tmp_path):
    # A long path isn't a loop
    path = write(tmp_path / "path.tif", np.full((50, 3), 7), dtype="uint8", nodata=255)
    assert "m No loops found." in run("rd_loop_check", path)
    loop = write(tmp_path / "loop.tif", [[0, 0, 0, 0], [0, 5, 1, 0]], dtype="uint8", nodata=255)
    assert "loop" in run("rd_loop_check", loop, fails=True)


METHODS = [
    ["D8"],
    ["D4"],
    ["Rho8"],
    ["Rho4", "-s", 5],
    ["Dinf"],
    ["Quinn"],
    ["Holmgren", "-e", 5],
    ["Freeman", "-e", 1.1],
]


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("nodata,dtype", [(N, "float32"), (np.nan, "float64"), (255, "uint8")])
def test_flow_accumulation(tmp_path, method, nodata, dtype):
    # A valley which drains to the south. The result is a number of cells, whatever their size.
    y, x = np.mgrid[:20, :11]
    cells = 100.0 - y + 5 * abs(x - 5)
    cells[0, 0] = nodata
    dem = write(tmp_path / "dem.tif", cells, nodata=nodata, dtype=dtype, cell=(2, 2))
    out = tmp_path / "out.tif"
    run("rd_flow_accumulation", dem, out, "-m", *method)
    with rasterio.open(out) as src:
        assert src.nodata == -1
        a = src.read(1)
    assert a[0, 0] == -1 and (a == -1).sum() == 1
    assert a[0, 10] == 1  # The highest cell only receives its own flow
    assert a[19, 5] == a[19].max() > 50


def test_seed_is_random_by_default(tmp_path):
    dem = write(tmp_path / "dem.tif", np.random.default_rng(1).random((50, 50)))
    results = []
    for _ in range(2):
        run("rd_flow_accumulation", dem, tmp_path / "out.tif", "-m", "Rho8")
        results.append(read(tmp_path / "out.tif"))
    assert np.any(results[0] != results[1])


def test_seed(tmp_path):
    dem = write(tmp_path / "dem.tif", np.random.default_rng(1).random((30, 30)))
    results = []
    for seed in (1, 1, 2):
        run("rd_flow_accumulation", dem, tmp_path / "out.tif", "-m", "Rho8", "-s", seed)
        results.append(read(tmp_path / "out.tif"))
    np.testing.assert_array_equal(results[0], results[1])
    assert (results[0] != results[2]).any()


@pytest.mark.parametrize(
    "app,args",
    [
        ("rd_flow_accumulation", []),
        ("rd_flow_accumulation", ["-m", "Orlandini"]),
        ("rd_flow_accumulation", ["-m", "Holmgren"]),
        ("rd_flow_accumulation", ["-m", "D8", "-e", 4]),
        ("rd_flow_accumulation", ["-m", "D8", "-s", 4]),
        ("rd_terrain_attribute", []),
        ("rd_terrain_attribute", ["-a", "steepness"]),
        ("rd_terrain_attribute", ["-a", "aspect", "-z", 0]),
        ("rd_breach_depressions", ["-d", -1]),
        ("rd_breach_depressions", ["-c"]),
        ("rd_breach_depressions", ["-g", -1]),
        ("rd_breach_depressions", ["-g", "inf"]),
        ("rd_breach_depressions", ["-g", "nan"]),
        ("rd_fill_depressions", ["-m", -1]),
        ("rd_fill_depressions", ["-m", 1, "-g"]),
        ("rd_fill_depressions", ["-t", "D6"]),
        ("rd_depressions_mask", ["surplus"]),
    ],
)
def test_bad_arguments(tmp_path, dem, app, args):
    out = tmp_path / "out.tif"
    run(app, dem, out, *args, fails=True)
    assert not out.exists()


@pytest.mark.parametrize("app", sorted(p.stem for p in APPS.glob("rd_*.exe")))
def test_help(app):
    assert "Usage:" in run(app, "--help") or "OPTIONS:" in run(app, "--help")
    run(app, fails=True)


def test_depression_hierarchy(tmp_path):
    """Two pits, which are separated by a sill, within a rim beside the ocean"""
    cells = np.full((5, 8), 9.0)
    cells[:, 0] = -5
    cells[2, 2:7] = [1, 2, 5, 3, 1]
    dem = write(tmp_path / "dem.tif", cells)
    prefix = tmp_path / "out"
    run("rd_depression_hierarchy", dem, prefix, -5)
    labels = read(tmp_path / "out-label.tif")
    assert (labels[:, :2] == 0).all()  # The rim beside the ocean drains into it
    assert (labels[:, 2:] > 0).all()
    assert labels[2, 2] == labels[2, 3] != labels[2, 5] == labels[2, 6]
    header, *rows = (tmp_path / "out-graph.csv").read_text().split()
    assert header == "parent,child,oceanlink"
    parents = {int(child): int(parent) for parent, child, _ in (r.split(",") for r in rows)}
    # The pits merge into a third depression, which overflows into the ocean
    assert len(parents) == 3
    assert parents[labels[2, 2]] == parents[labels[2, 6]] == 3
    assert parents[3] == 0

    for args in ([], ["sea"], [-5, 7]):
        run("rd_depression_hierarchy", dem, tmp_path / "bad", *args, fails=True)
    assert not list(tmp_path.glob("bad*"))


def test_terrain_properties(tmp_path):
    # A plane which rises by 3 for every 2 units to the east, once scaled
    dem = write(tmp_path / "dem.tif", np.tile(np.arange(7.0), (6, 1)), cell=(2, 4))
    out = tmp_path / "out.tif"
    slope = 3 / 2
    for attribute, expected in [
        ("slope_riserun", slope),
        ("slope_percentage", 100 * slope),
        ("slope_degrees", np.degrees(np.arctan(slope))),
        ("slope_radians", np.arctan(slope)),
        ("aspect", 270),
    ]:
        run("rd_terrain_attribute", dem, out, "-a", attribute, "-z", 3)
        np.testing.assert_allclose(read(out)[1:-1, 1:-1], expected, rtol=1e-6)
    error = run("rd_terrain_attribute", dem, out, "-a", "curvature", fails=True)
    assert "square cells" in error

    # Curvature of a trough: z=x^2, so the second derivative is 2 in one direction
    dem = write(tmp_path / "dem.tif", np.tile((np.arange(7.0) * 2) ** 2, (6, 1)), cell=(2, 2))
    for attribute, expected in [
        ("curvature", -100 * 2 * 3),
        ("planform_curvature", 0),
        ("profile_curvature", 100 * 2 * 3),
    ]:
        run("rd_terrain_attribute", dem, out, "-a", attribute, "-z", 3)
        # Exclude the bottom of the trough, which has no slope
        np.testing.assert_allclose(read(out)[1:-1, 1:-1], expected, rtol=1e-6)


def test_least_cost_flowdirs_and_watersheds(tmp_path):
    cells = np.full((4, 5), 9)
    cells[1, 1] = 1
    cells[2, 2:] = [3, 2, 0]
    cells[0, 4] = 200
    dem = write(tmp_path / "dem.tif", cells, nodata=200, dtype="uint8")
    out = tmp_path / "out.tif"
    run("rd_flow_directions_least_cost", dem, out)
    flowdirs = read(out)
    assert np.isnan(flowdirs[0, 4]) and np.isnan(flowdirs).sum() == 1
    assert flowdirs[1, 1] == 6
    assert (flowdirs[2, 2:] == 5).all()
    assert "Watersheds = " in run("rd_watersheds", dem, out)
    labels = read(out)
    assert np.isnan(labels[0, 4]) and np.isnan(labels).sum() == 1
    assert labels[1, 1] == labels[2, 2] == labels[2, 4] != labels[0, 0]


def test_upslope_cells(tmp_path):
    dem = write(tmp_path / "dem.tif", [[5, 4, 3, 4, 5, N]])
    out = tmp_path / "out.tif"
    run("rd_upslope_cells", dem, write(tmp_path / "a.tif", [[0, 0, 0, 0, 1, N]]), out)
    np.testing.assert_array_equal(read(out), [[0, 0, 0, 0, 1, np.nan]])
    wrong = write(tmp_path / "b.tif", [[1, 1]])
    assert "dimensions" in run("rd_upslope_cells", dem, wrong, out, fails=True)
    # Water leaves a pit even though it isn't filled, unless a flow metric is given
    dem = write(tmp_path / "dem.tif", [[9] * 5, [9, 1, 3, 2, 0], [9] * 5])
    targets = write(tmp_path / "c.tif", [[0] * 5, [0, 0, 0, 0, 1], [0] * 5])
    run("rd_upslope_cells", dem, targets, out)
    np.testing.assert_array_equal(read(out)[1], [0, 1, 1, 1, 1])
    run("rd_upslope_cells", dem, targets, out, "-m", "D8")
    np.testing.assert_array_equal(read(out)[1], [0, 0, 0, 1, 1])


@pytest.mark.parametrize("nodata", (-9999, np.nan))
def test_flow_indices(tmp_path, nodata):
    """Files can use any value of NoData. Accumulations are in cells."""
    area = write(tmp_path / "area.tif", [[1, 2, nodata, 1]], nodata=nodata, cell=(2, 4))
    slope = write(tmp_path / "slope.tif", [[0.5, 0, 1, nodata]], nodata=nodata, cell=(2, 4))
    out = tmp_path / "out.tif"
    width = np.sqrt(8)  # Each cell has an area of 8
    none = np.nan
    run("rd_topographic_wetness_index", area, slope, out)
    expected = [[np.log(8 / width / 0.5), np.log(16 / width / 0.001), none, none]]
    np.testing.assert_allclose(read(out), expected, rtol=1e-6)
    run("rd_topographic_wetness_index", area, slope, out, "-m", 0.1)
    expected[0][1] = np.log(16 / width / 0.1)
    np.testing.assert_allclose(read(out), expected, rtol=1e-6)
    run("rd_stream_power_index", area, slope, out)
    np.testing.assert_allclose(read(out), [[8 / width * 0.5, 0, none, none]], rtol=1e-6)
    wide = write(tmp_path / "wide.tif", [[1, 2, 3, 4, 5]])
    assert "dimensions" in run("rd_topographic_wetness_index", area, wide, out, fails=True)


def test_surface_area(tmp_path):
    dem = write(tmp_path / "dem.tif", [[5, 5, 5], [5, N, 5]], cell=(2, 3))
    out = run("rd_surface_area", dem)
    values = {k.strip(): v for k, v in (x.split("=") for x in out.splitlines() if x[1] != " ")}
    # The surface is flat, so its area is that of 5 cells. NoData adds to its perimeter.
    assert float(values["Surface area with topography"]) == pytest.approx(30)
    assert float(values["Surface area without topography"]) == pytest.approx(30)
    assert float(values["Perimeter"]) == pytest.approx(6 * 2 + 6 * 3)


def test_errors(tmp_path):
    assert "Error: " in run("rd_depressions_has", tmp_path / "missing.tif", fails=True)
    # NaN which isn't marked as NoData
    dem = write(tmp_path / "dem.tif", [[1, 2, 3], [1, np.nan, 3], [1, 2, 3]])
    assert "Error: The DEM contains" in run("rd_depressions_has", dem, fails=True)


# --- Utilities ---


def lines(output):
    """The output without the header"""
    return [x for x in output.splitlines() if x[:2] not in ("c ", "a ")]


def test_no_data(tmp_path):
    out = tmp_path / "out.tif"
    dem = write(tmp_path / "dem.tif", [[1, 2]], nodata=None)
    assert lines(run("rd_no_data", dem)) == ["none"]
    for value in (-9999, -0.5, 1e10, "nan", "-inf"):
        run("rd_no_data", dem, out, *(["--"] if value == "-inf" else []), value)
        with rasterio.open(out) as src:
            np.testing.assert_equal(src.nodata, float(value))
            np.testing.assert_array_equal(src.read(1), [[1, 2]])
    run("rd_no_data", dem, out, fails=True)


@pytest.mark.parametrize(
    "dtype,value",
    [("uint8", 300), ("uint8", -1), ("int16", 1.5), ("int32", "nan"), ("float32", 1e300)],
)
def test_no_data_must_be_representable(tmp_path, dtype, value):
    out = tmp_path / "out.tif"
    dem = write(tmp_path / "dem.tif", [[1, 2]], nodata=None, dtype=dtype)
    assert "can't hold" in run("rd_no_data", dem, out, value, fails=True)
    assert not out.exists()


def test_geotransform(tmp_path):
    out = tmp_path / "out.tif"
    dem = write(tmp_path / "dem.tif", [[1, 2]])
    assert "Width:  2" in run("rd_geotransform", dem)
    run("rd_geotransform", dem, out, "x", 3, "x", "x", "x", -4.5)
    with rasterio.open(out) as src:
        assert src.transform.to_gdal() == (500, 3, 0, 900, 0, -4.5)
    run("rd_geotransform", dem, out, 1, 2, 3, fails=True)


def test_projection(tmp_path):
    a = write(tmp_path / "a.tif", [[1, 2]])
    wkt = rasterio.crs.CRS.from_epsg(26915).to_wkt()
    run("rd_projection", a, tmp_path / "b.tif", ":" + wkt)
    run("rd_projection", a, tmp_path / "c.tif", tmp_path / "b.tif")
    with rasterio.open(tmp_path / "c.tif") as src:
        assert src.crs == "EPSG:26915"


def test_expand_dimensions(tmp_path):
    out = tmp_path / "out.tif"
    run("rd_expand_dimensions", write(tmp_path / "dem.tif", [[1, 2]]), out, 3, 2)
    np.testing.assert_array_equal(read(out), [[1, 2, np.nan], [np.nan] * 3])


def test_taudem(tmp_path):
    out = tmp_path / "out.tif"
    dem = write(tmp_path / "dem.tif", [[1, 2, 3, 4, 5, 6, 7, 8, 0, 255]], nodata=255, dtype="uint8")
    run("rd_taudem_d8_to_richdem_d8", dem, out)
    np.testing.assert_array_equal(read(out), [[5, 4, 3, 2, 1, 8, 7, 6, 0, np.nan]])


def test_processing_history(tmp_path):
    dem = write(tmp_path / "dem.tif", [[1, 2]])
    assert "No processing history!" in run("rd_processing_history", dem)
    run("rd_no_data", dem, tmp_path / "out.tif", 5)
    assert "rd_no_data.exe" in run("rd_processing_history", tmp_path / "out.tif")


@pytest.mark.parametrize(
    "dtype,nodata,cells,expected",
    [
        ("uint8", 255, [65, 65, 3], {"65": 2, "3": 1}),
        ("int16", -1, [-1, 4, 4], {"-1": 1, "4": 2}),
        ("float32", np.nan, [np.nan, np.nan, 1.5], {"nan": 2, "1.5": 1}),
        ("float64", None, [0.25, 7, 7], {"0.25": 1, "7": 2}),
    ],
)
def test_hist_and_display(tmp_path, dtype, nodata, cells, expected):
    """Every type of cell and value of NoData is printed as a number"""
    dem = write(tmp_path / "dem.tif", [cells], nodata=nodata, dtype=dtype)
    header, *rows = lines(run("rd_hist", dem))
    assert header == f"Nodata: {'none' if nodata is None else nodata}"
    assert {k: int(v) for k, v in map(str.split, rows)} == expected
    row = run("rd_raster_display", dem).splitlines()[-1].split()
    np.testing.assert_array_equal([float(x) for x in row], cells)
    row = run("rd_raster_display", dem, "--flipH").splitlines()[-1].split()
    np.testing.assert_array_equal([float(x) for x in row], cells[::-1])


def test_inspect(tmp_path):
    dem = write(tmp_path / "dem.tif", np.arange(20).reshape(4, 5), dtype="uint8", nodata=255)
    rows = [x.split() for x in run("rd_raster_inspect", dem, 1, 2, 2, 3).splitlines()[-3:]]
    assert rows == [["1", "2"], ["2", "11", "12"], ["3", "16", "17"]]
    assert "\033[" in run("rd_raster_inspect", dem, 1, 2, 1)
    run("rd_raster_inspect", dem, 1, 2, fails=True)


def compare(a, b, differ):
    ret = subprocess.run([APPS / "rd_compare.exe", a, b], capture_output=True, text=True)
    assert ret.returncode == int(differ), ret.stdout + ret.stderr
    return ret.stdout


def test_compare_statistics(tmp_path):
    a = write(tmp_path / "a.tif", [[1, 2, 3, N]])
    b = write(tmp_path / "b.tif", [[1, 5, 7, N]])
    out = compare(a, b, differ=True).splitlines()[-4:]
    assert [float(x.split(" = ")[1]) for x in out] == [2, 4, 2.33333, 2.88675]
    assert "Dimensions differ" in compare(a, write(tmp_path / "c.tif", [[1]]), differ=True)
    run("rd_compare", a, tmp_path / "missing.tif", fails=True)


@pytest.mark.parametrize(
    "a,b,differ",
    [
        # -1 becomes the greatest uint32 if it's converted to one
        (("int32", -1), ("uint32", 2**32 - 1), 1),
        # These are equal once they're converted to float32
        (("int32", 2**24 + 1), ("float32", 2**24), 1),
        (("int32", 2**24), ("float32", 2**24), 0),
        (("float32", np.nan), ("float64", np.nan), 0),
        (("float32", np.nan), ("int16", 0), 1),
        (("uint8", 7), ("float64", 7), 0),
    ],
)
def test_compare_types(tmp_path, a, b, differ):
    files = [
        write(tmp_path / f"{i}.tif", [[value]], nodata=None, dtype=dtype)
        for i, (dtype, value) in enumerate((a, b))
    ]
    for pair in (files, files[::-1]):
        out = compare(*pair, differ=bool(differ))
        assert f"Number of cells which differ = {differ}" in out
        assert "NoData values differ" not in out


def test_compare_no_data(tmp_path):
    def file(name, nodata, dtype="float32"):
        cell = 0 if nodata is None else nodata
        return write(tmp_path / name, [[5, cell]], nodata=nodata, dtype=dtype)

    a = file("a.tif", np.nan)
    b = file("b.tif", -9999, "int16")
    out = compare(a, b, differ=True)
    assert "NoData values differ" in out
    assert "Number of cells which differ = 0" in out  # Cells are NoData in both
    assert "NoData values differ" not in compare(b, file("c.tif", -9999), differ=False)
    assert "NoData values differ" in compare(b, file("c.tif", None), differ=True)

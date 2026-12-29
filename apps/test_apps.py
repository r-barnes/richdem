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
    run("rd_depressions_flood", dem, out, 0)
    expected = np.full((3, 6), 9.0)
    expected[1, 3:5] = 3  # The 3 drains into NoData
    expected[2, 5] = np.nan
    np.testing.assert_array_equal(read(out), expected)


def test_flood_small(tmp_path):
    dem = write(tmp_path / "dem.tif", [[9] * 6, [9, 1, 9, 2, 3, 9], [9] * 6])
    out = tmp_path / "out.tif"
    run("rd_depressions_flood", dem, out, 1)
    np.testing.assert_array_equal(read(out)[1], [9, 9, 9, 2, 3, 9])


def test_mask_and_has(tmp_path, dem):
    out = tmp_path / "out.tif"
    run("rd_depressions_mask", dem, out)
    np.testing.assert_array_equal(
        read(out), [[0, 0, 0, 0, 0, 0], [0, 1, 0, 1, 0, 0], [0, 0, 0, 0, 0, np.nan]]
    )
    assert "m Depressions found." in run("rd_depressions_has", dem)
    run("rd_depressions_flood", dem, out, 0)
    assert "m No depressions found." in run("rd_depressions_has", out)


def test_breach(tmp_path):
    dem = write(tmp_path / "dem.tif", [[9] * 5, [9, 2, 2, 5, 0], [9] * 5])
    out = tmp_path / "out.tif"
    breached = [9, 2, 2, 2, 0]
    unchanged = [9, 2, 2, 5, 0]
    for limits, expected in [
        ([], breached),
        ([2, 3], breached),
        ([1, 3], unchanged),
        ([2, 2], unchanged),
    ]:
        run("rd_depressions_breach", dem, out, *limits)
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


@pytest.mark.parametrize("algorithm", [[1], [2], [3], [4, 5], [5, 1.1], [6]])
def test_flow_accumulation(tmp_path, algorithm):
    # A valley which drains to the south. Areas account for the size of the cells.
    y, x = np.mgrid[:20, :11]
    cells = 100.0 - y + 5 * abs(x - 5)
    cells[0, 0] = N
    dem = write(tmp_path / "dem.tif", cells, cell=(2, 2))
    out = tmp_path / "out.tif"
    run("rd_flow_accumulation", dem, out, *algorithm)
    a = read(out)
    assert np.isnan(a[0, 0]) and np.isnan(a).sum() == 1
    assert a[0, 10] == 4  # The highest cell only receives its own flow
    assert a[19, 5] == a[19].max() > 4 * 50


@pytest.mark.parametrize("algorithm", [0, 7, 8, 9])
def test_unknown_algorithms(tmp_path, dem, algorithm):
    for app in ("rd_flow_accumulation", "rd_terrain_property"):
        if app == "rd_terrain_property" and algorithm in (7, 8):
            continue
        out = tmp_path / "out.tif"
        assert "Unrecognised algorithm" in run(app, dem, out, algorithm, 1, fails=True)
        assert not out.exists()


def test_terrain_properties(tmp_path):
    # A plane which rises by 3 for every 2 units to the east, once scaled
    dem = write(tmp_path / "dem.tif", np.tile(np.arange(7.0), (6, 1)), cell=(2, 4))
    out = tmp_path / "out.tif"
    slope = 3 / 2
    for algorithm, expected in [
        (1, slope),
        (2, 100 * slope),
        (3, np.degrees(np.arctan(slope))),
        (4, np.arctan(slope)),
        (5, 270),
    ]:
        run("rd_terrain_property", dem, out, algorithm, 3)
        np.testing.assert_allclose(read(out)[1:-1, 1:-1], expected, rtol=1e-6)
    assert "square cells" in run("rd_terrain_property", dem, out, 6, 3, fails=True)

    # Curvature of a trough: z=x^2, so the second derivative is 2 in one direction
    dem = write(tmp_path / "dem.tif", np.tile((np.arange(7.0) * 2) ** 2, (6, 1)), cell=(2, 2))
    run("rd_terrain_property", dem, out, 6, 3)
    np.testing.assert_allclose(read(out)[1:-1, 1:-1], -100 * 2 * 3, rtol=1e-6)


def test_surface_area(tmp_path):
    dem = write(tmp_path / "dem.tif", [[5, 5, 5], [5, N, 5]], cell=(2, 3))
    out = run("rd_surface_area", dem, 1)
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

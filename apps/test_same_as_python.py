"""Check that the apps and the command-line tools of the Python package are the same

A tool which is in both must accept the same arguments and give the same result. This
requires both to be installed. See test_apps.py for how to build the apps.
"""

import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import rasterio
from rasterio.transform import Affine

APPS = Path(os.environ["RICHDEM_BUILD"]).resolve() / "apps"
SCRIPTS = Path(sys.executable).parent
TOOLS = sorted({p.stem for p in APPS.glob("rd_*.exe")} & {p.name for p in SCRIPTS.glob("rd_*")})


def run(program, *args, status=0):
    ret = subprocess.run([program, *map(str, args)], capture_output=True, text=True)
    assert ret.returncode == status, ret.stdout + ret.stderr
    return ret.stdout


def both(tmp_path, tool, *args):
    """Run both tools and return the paths of their outputs. The output is the last argument."""
    outputs = [tmp_path / f"{tool}-{x}.tif" for x in ("app", "python")]
    run(APPS / f"{tool}.exe", *args, outputs[0])
    run(SCRIPTS / tool, *args, outputs[1])
    return outputs


def check(app, python):
    with rasterio.open(app) as a, rasterio.open(python) as p:
        assert a.dtypes == p.dtypes
        np.testing.assert_equal(a.nodata, p.nodata)
        assert a.crs == p.crs
        assert a.transform == p.transform
        assert a.tags()["SOURCE"] == p.tags()["SOURCE"] == "survey"
        # Terrain attributes are converted using different maths libraries
        np.testing.assert_allclose(a.read(1), p.read(1), rtol=1e-6, atol=0)


@pytest.fixture(params=[("float32", -9999), ("float64", np.nan), ("uint8", 255)])
def dem(tmp_path, request):
    dtype, nodata = request.param
    cells = np.random.default_rng(1).integers(0, 40, (40, 50)).astype(dtype)
    cells[10:13, 20:28] = nodata
    path = tmp_path / "dem.tif"
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=40,
        width=50,
        count=1,
        dtype=dtype,
        nodata=nodata,
        crs="EPSG:26915",
        transform=Affine(30, 0, 500, 0, -30, 900),
    ) as dst:
        dst.write(cells, 1)
        dst.update_tags(SOURCE="survey")
    return path


def test_tools_are_found():
    """Otherwise the other tests would silently check nothing"""
    assert len(TOOLS) >= 10


@pytest.mark.parametrize("tool", TOOLS)
def test_options(tool):
    def options(program):
        found = re.findall(r"^ +(-\w), +(--[\w-]+)", run(program, "--help"), re.MULTILINE)
        return set(found) - {("-v", "--version")}

    # argparse displays the value of each option between its names
    text = re.sub(r"^( +-\w) [^ -][^,\n]*,", r"\1,", run(SCRIPTS / tool, "--help"), flags=re.M)
    python = set(re.findall(r"^ +(-\w), +(--[\w-]+)", text, re.MULTILINE))
    assert options(APPS / f"{tool}.exe") == python - {("-v", "--version")}


@pytest.mark.parametrize(
    "tool,args",
    [
        ("rd_fill_depressions", []),
        ("rd_fill_depressions", ["-t", "D4"]),
        ("rd_fill_depressions", ["-m", 3]),
        ("rd_breach_depressions", []),
        ("rd_breach_depressions", ["-l", 4, "-d", 9, "-t", "D4"]),
        ("rd_breach_depressions", ["-l", 4]),
        ("rd_breach_depressions", ["-d", 9]),
        ("rd_breach_depressions", ["-c", "-l", 4, "-d", 9]),
        ("rd_flow_directions_least_cost", []),
        ("rd_watersheds", []),
        *(
            ("rd_flow_accumulation", ["-m", *method.split()])
            for method in (
                "D8",
                "D4",
                "Rho8 -s 5",
                "Rho4 -s 5",
                "Dinf",
                "Quinn",
                "Holmgren -e 5",
                "Freeman -e 1.1",
            )
        ),
        *(
            ("rd_terrain_attribute", ["-z", 0.3, "-a", attribute])
            for attribute in (
                "slope_riserun",
                "slope_percentage",
                "slope_degrees",
                "slope_radians",
                "aspect",
                "curvature",
                "planform_curvature",
                "profile_curvature",
                "minimum_curvature",
                "maximum_curvature",
            )
        ),
    ],
)
def test_results(tmp_path, dem, tool, args):
    check(*both(tmp_path, tool, *args, dem))


def test_gradient(tmp_path, dem):
    if "uint8" not in rasterio.open(dem).dtypes:
        check(*both(tmp_path, "rd_fill_depressions", "-g", dem))
        check(*both(tmp_path, "rd_breach_depressions", "-g", 0.5, dem))
        check(*both(tmp_path, "rd_breach_depressions", "-g", 0.5, "-c", "-d", 9, dem))
        return
    for program in (APPS / "rd_fill_depressions.exe", SCRIPTS / "rd_fill_depressions"):
        ret = subprocess.run([program, "-g", dem, tmp_path / "out.tif"], capture_output=True)
        assert ret.returncode != 0
        assert b"Error: " in ret.stderr


def test_indices(tmp_path, dem):
    """The outputs of either can be used by the other"""
    accum = both(tmp_path, "rd_flow_accumulation", "-m", "Quinn", dem)
    slope = both(tmp_path, "rd_terrain_attribute", "-a", "slope_riserun", dem)
    for index in (["rd_topographic_wetness_index", "-m", 0.1], ["rd_stream_power_index"]):
        app, python = both(tmp_path, *index, accum[0], slope[1])
        check(app, python)


@pytest.mark.parametrize("method", ([], ["-m", "Dinf"], ["-m", "Freeman", "-e", 1.1]))
def test_upslope_cells(tmp_path, dem, method):
    targets = tmp_path / "targets.tif"
    cells = np.zeros((40, 50), np.uint8)
    cells[8:12, 5:25] = 3
    cells[30, 30] = 7  # NoData
    with rasterio.open(
        targets, "w", driver="GTiff", height=40, width=50, count=1, dtype="uint8", nodata=7
    ) as dst:
        dst.write(cells, 1)
    check(*both(tmp_path, "rd_upslope_cells", *method, dem, targets))


def test_compare(tmp_path, dem):
    for args, status in (((dem, dem), 0), ((dem, tmp_path / "filled.tif"), 1)):
        if status:
            run(APPS / "rd_fill_depressions.exe", *args)
        app = run(APPS / "rd_compare.exe", *args, status=status).splitlines()
        python = run(SCRIPTS / "rd_compare", *args, status=status).splitlines()
        assert len(python) == 4
        assert app[-4:] == python

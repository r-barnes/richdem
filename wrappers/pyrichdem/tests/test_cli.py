"""Tests that the command-line tools carry metadata from input to output"""

import sys

import numpy as np
import pytest

import richdem as rd

rasterio = pytest.importorskip("rasterio")
from richdem import cli  # noqa: E402

TRANSFORM = rasterio.Affine(30, 0, 481568, 0, -30, 4878699)


@pytest.fixture
def dem(tmp_path):
    cells = (np.random.default_rng(1).random((20, 30)) * 100).astype(np.float32)
    cells[3:5, 3:8] = -9999
    path = tmp_path / "dem.tif"
    with rasterio.open(
        path, "w", driver="GTiff", height=20, width=30, count=1, dtype="float32",
        crs="EPSG:26915", transform=TRANSFORM, nodata=-9999,
    ) as dst:  # fmt: skip
        dst.write(cells, 1)
        dst.update_tags(SOURCE="survey", PROCESSING_HISTORY="step one")
    return path, cells


def run(monkeypatch, tool, *args):
    monkeypatch.setattr(sys, "argv", ["tool", *map(str, args)])
    tool()


@pytest.mark.parametrize(
    "tool,args,expected",
    (
        (cli.fill_depressions, [], lambda d: rd.fill_depressions(d, -9999)),
        (cli.fill_depressions, ["-g"], lambda d: rd.fill_depressions_epsilon(d, -9999)),
        (cli.fill_depressions, ["-m", 2], lambda d: rd.fill_small_depressions(d, 2, -9999)),
        (
            cli.breach_depressions,
            ["-l", 3, "-d", 20],
            lambda d: rd.breach_depressions_selective(d, 3, 20, -9999),
        ),
        (cli.breach_depressions, ["-t", "D4"], lambda d: rd.breach_depressions(d, -9999, "D4")),
        (
            cli.flow_accumulation,
            ["-m", "Holmgren", "-e", 4],
            lambda d: rd.flow_accumulation(rd.flow_proportions_holmgren(d, 4, -9999)),
        ),
        (
            cli.flow_directions_least_cost,
            [],
            lambda d: rd.flow_directions_least_cost(d, -9999),
        ),
        (cli.watersheds, [], lambda d: rd.watersheds(d, -9999)),
        (
            cli.terrain_attribute,
            ["-a", "slope_degrees", "-z", 2],
            lambda d: np.degrees(np.arctan(rd.slope(d, 30, -9999) * 2)),
        ),
    ),
)
def test_tools(monkeypatch, tmp_path, dem, tool, args, expected):
    path, cells = dem
    out = tmp_path / "out.tif"
    run(monkeypatch, tool, path, out, *args)
    expected = expected(cells)
    with rasterio.open(out) as src:
        np.testing.assert_allclose(src.read(1), expected, rtol=1e-6)
        assert src.dtypes[0] == expected.dtype
        np.testing.assert_equal(src.nodata, expected[3, 3])
        assert src.crs == "EPSG:26915"
        assert src.transform == TRANSFORM
        assert src.tags()["SOURCE"] == "survey"
        history = src.tags()["PROCESSING_HISTORY"].splitlines()
    assert history[0] == "step one"
    assert len(history) == 2
    assert str(out) in history[1]


@pytest.mark.parametrize(
    "args", (["Holmgren"], ["D8", "-e", 4], ["Quinn", "-s", 1], ["Rho8", "-e", 4], ["Unknown"])
)
def test_flow_metric_options(monkeypatch, tmp_path, dem, args):
    with pytest.raises(SystemExit) as error:
        run(monkeypatch, cli.flow_accumulation, dem[0], tmp_path / "out.tif", "-m", *args)
    assert error.value.code == 2


@pytest.mark.parametrize("attribute", cli.TERRAIN_ATTRIBUTES)
def test_terrain_attribute_scales_elevations(monkeypatch, tmp_path, dem, attribute):
    """Scaling the result is the same as scaling the elevations"""
    path, cells = dem
    out = tmp_path / "out.tif"
    run(monkeypatch, cli.terrain_attribute, path, out, "-a", attribute, "-z", 3)
    function, convert = cli.TERRAIN_ATTRIBUTES[attribute]
    scaled = np.where(cells == -9999, -9999, cells.astype(float) * 3)
    expected = function(scaled, 30, -9999)
    with rasterio.open(out) as src:
        result = src.read(1)
    expected = expected if convert is None else convert(expected)
    np.testing.assert_allclose(result, expected, rtol=1e-3, atol=1e-3)


def test_indices(monkeypatch, tmp_path, dem):
    path, cells = dem
    accum_file, slope_file, out = (tmp_path / f"{x}.tif" for x in ("accum", "slope", "out"))
    run(monkeypatch, cli.flow_accumulation, path, accum_file, "-m", "Quinn")
    run(monkeypatch, cli.terrain_attribute, path, slope_file, "-a", "slope_riserun", "-z", 2)
    accum = rd.flow_accumulation(rd.flow_proportions_quinn(cells, -9999))
    slope = rd.slope(cells, 30, -9999) * 2
    for tool, args, expected in (
        (cli.topographic_wetness_index, [], rd.topographic_wetness_index(accum, slope, 30)),
        (
            cli.topographic_wetness_index,
            ["-m", 0.5],
            rd.topographic_wetness_index(accum, slope, 30, 0.5),
        ),
        (cli.stream_power_index, [], rd.stream_power_index(accum, slope, 30)),
    ):
        run(monkeypatch, tool, accum_file, slope_file, out, *args)
        with rasterio.open(out) as src:
            np.testing.assert_allclose(src.read(1), expected, rtol=1e-6)
            assert np.isnan(src.nodata)
            assert src.transform == TRANSFORM


def test_upslope_cells(monkeypatch, tmp_path, dem):
    path, cells = dem
    targets = tmp_path / "targets.tif"
    mask = np.zeros(cells.shape, np.float32)
    mask[10, 10] = 1
    mask[0, 0] = -5  # NoData, so this isn't a target
    with rasterio.open(
        targets, "w", driver="GTiff", height=20, width=30, count=1, dtype="float32", nodata=-5
    ) as dst:
        dst.write(mask, 1)
    mask = mask > 0
    flowdirs = rd.flow_directions_least_cost(cells, -9999)
    for args, expected in (
        ([], rd.upslope_cells_from_d8(flowdirs, mask, 255)),
        (["-m", "Quinn"], rd.upslope_cells(rd.flow_proportions_quinn(cells, -9999), mask)),
    ):
        run(monkeypatch, cli.upslope_cells, path, targets, tmp_path / "out.tif", *args)
        with rasterio.open(tmp_path / "out.tif") as src:
            assert src.nodata == 255
            np.testing.assert_array_equal(src.read(1), np.where(cells == -9999, 255, expected))
    for args in (["-e", 4], ["-s", 1]):  # These need a method
        with pytest.raises(SystemExit) as error:
            run(monkeypatch, cli.upslope_cells, path, targets, tmp_path / "out.tif", *args)
        assert error.value.code == 2


def test_history_grows(monkeypatch, tmp_path, dem, capsys):
    run(monkeypatch, cli.breach_depressions, dem[0], tmp_path / "a.tif")
    run(monkeypatch, cli.flow_accumulation, tmp_path / "a.tif", tmp_path / "b.tif", "-m", "D8")
    run(monkeypatch, cli.info, tmp_path / "b.tif")
    output = capsys.readouterr().out
    assert output.index("step one") < output.index("a.tif") < output.rindex("b.tif")
    assert "survey" in output


def test_errors_are_reported(monkeypatch, tmp_path, dem, capsys):
    for args in ([tmp_path / "missing.tif", tmp_path / "out.tif"], [dem[0], dem[0], "-m", -1]):
        with pytest.raises(SystemExit) as error:
            run(monkeypatch, cli.fill_depressions, *args)
        assert error.value.code == 2
    assert "Error: " in capsys.readouterr().err


def test_compare(monkeypatch, tmp_path, dem, capsys):
    with pytest.raises(SystemExit) as same:
        run(monkeypatch, cli.compare, dem[0], dem[0])
    assert same.value.code == 0
    run(monkeypatch, cli.fill_depressions, dem[0], tmp_path / "a.tif")
    with pytest.raises(SystemExit) as different:
        run(monkeypatch, cli.compare, dem[0], tmp_path / "a.tif")
    assert different.value.code == 1


def test_seed(monkeypatch, tmp_path, dem):
    def flow(*args):
        out = tmp_path / "out.tif"
        run(monkeypatch, cli.flow_accumulation, dem[0], out, "-m", "Rho8", *args)
        with rasterio.open(out) as src:
            return src.read(1)

    np.testing.assert_array_equal(flow("-s", 5), flow("-s", 5))
    assert np.any(flow("-s", 5) != flow("-s", 6))
    np.testing.assert_array_equal(flow(), flow("-s", 0))

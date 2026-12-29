"""Lock in how special values behave for every function and type of cell

- NoData may be any value which the cells can hold. It never affects the result.
- NoData cells are marked with
    - their original value, by functions which return elevations
    - -1, by flow accumulation, since integers can hold this too
    - -2, as the first value of flow proportions
    - 255, by D8 flow directions
    - -1, by watershed labels
    - nothing, by functions which return booleans
    - NaN, by everything else, since any number might be a genuine result
- The type of the output doesn't depend on that of the input, except that functions
  which return elevations return the type they were given.
- A NoData value which the cells can't hold is an error, as are NaN and infinite cells
  which aren't NoData.
"""

import sys

import numpy as np
import pytest

import richdem as rd

INTS = [np.int8, np.int16, np.int32, np.int64, np.uint8, np.uint16, np.uint32, np.uint64]
FLOATS = [np.float32, np.float64]
SAME = "same as the input"


def flowdirs(dem, nodata):
    """Flow directions of the same type as the DEM: each cell flows to the right"""
    valid = ~np.isnan(dem) if nodata != nodata else dem != nodata
    return np.where(valid, np.array(5, dem.dtype), dem)


# name: (function, value of NoData cells or None if they aren't marked, type of the output)
FUNCTIONS = {
    "fill_depressions": (rd.fill_depressions, SAME, SAME),
    "fill_small_depressions": (
        lambda d, nd: rd.fill_small_depressions(d, 3, nd),
        SAME,
        SAME,
    ),
    "breach_depressions": (rd.breach_depressions, SAME, SAME),
    "breach_depressions_constrained": (
        lambda d, nd: rd.breach_depressions_constrained(d, 3, 9, nd),
        SAME,
        SAME,
    ),
    "breach_depressions_selective": (
        lambda d, nd: rd.breach_depressions_selective(d, 3, 9, nd),
        SAME,
        SAME,
    ),
    "slope": (lambda d, nd: rd.slope(d, nodata=nd), np.nan, np.float32),
    "aspect": (lambda d, nd: rd.aspect(d, nodata=nd), np.nan, np.float32),
    "curvature": (lambda d, nd: rd.curvature(d, nodata=nd), np.nan, np.float32),
    "planform_curvature": (lambda d, nd: rd.planform_curvature(d, nodata=nd), np.nan, np.float32),
    "profile_curvature": (lambda d, nd: rd.profile_curvature(d, nodata=nd), np.nan, np.float32),
    "minimum_curvature": (lambda d, nd: rd.minimum_curvature(d, nodata=nd), np.nan, np.float32),
    "maximum_curvature": (lambda d, nd: rd.maximum_curvature(d, nodata=nd), np.nan, np.float32),
    "flow_accumulation_from_d8": (
        lambda d, nd: rd.flow_accumulation_from_d8(flowdirs(d, nd), nd),
        -1,
        np.float64,
    ),
    "upslope_cells_from_d8": (
        lambda d, nd: rd.upslope_cells_from_d8(flowdirs(d, nd), np.eye(*d.shape), nd),
        None,
        bool,
    ),
    "flow_directions_d8": (rd.flow_directions_d8, 255, np.uint8),
    "flow_directions_least_cost": (rd.flow_directions_least_cost, 255, np.uint8),
    "watersheds": (rd.watersheds, -1, np.int32),
    "ocean_from_edge": (lambda d, nd: rd.ocean_from_edge(d, 3, nd), True, bool),
    "depression_hierarchy": (
        lambda d, nd: rd.depression_hierarchy(d, rd.ocean_from_edge(d, 3, nd), nd).labels,
        rd.OCEAN,
        np.uint32,
    ),
}
FLOAT_FUNCTIONS = {
    "fill_depressions_epsilon": (rd.fill_depressions_epsilon, SAME, SAME),
    "resolve_flats": (rd.resolve_flats, SAME, SAME),
}
METRICS = {
    "d8": rd.flow_proportions_d8,
    "d4": rd.flow_proportions_d4,
    "rho8": lambda d, nodata: rd.flow_proportions_rho8(d, seed=1, nodata=nodata),
    "rho4": lambda d, nodata: rd.flow_proportions_rho4(d, seed=1, nodata=nodata),
    "dinf": rd.flow_proportions_dinf,
    "quinn": rd.flow_proportions_quinn,
    "holmgren": lambda d, nodata: rd.flow_proportions_holmgren(d, exponent=4, nodata=nodata),
    "freeman": lambda d, nodata: rd.flow_proportions_freeman(d, exponent=1.1, nodata=nodata),
}
for _name, _metric in METRICS.items():
    FUNCTIONS[f"flow_proportions_{_name}"] = (
        lambda d, nd, metric=_metric: metric(d, nodata=nd),
        -2,
        np.float32,
    )
    FUNCTIONS[f"flow_accumulation_{_name}"] = (
        lambda d, nd, metric=_metric: rd.flow_accumulation(metric(d, nodata=nd)),
        -1,
        np.float64,
    )


def nodata_values(dtype):
    """Values of every kind which aren't among the elevations of terrain()"""
    if dtype in FLOATS:
        most = float(np.finfo(dtype).max)
        # The last of these isn't exactly representable
        return [-9999, 9999, 0, -1, most, -most, np.inf, -np.inf, np.nan, -9999.9]
    info = np.iinfo(dtype)
    # 64-bit cells can't be at the extremes, but NoData can
    return [info.max, info.min, 0, 101] + ([-1] if info.min < 0 else [])


def terrain(dtype, nodata):
    rng = np.random.default_rng(6)
    dem = rng.integers(2, 100, (12, 15)).astype(dtype)
    missing = rng.random(dem.shape) < 0.1
    missing[4:7, 5:9] = True
    dem[missing] = nodata
    return dem, missing


CASES = [
    (name, dtype, nodata)
    for functions, dtypes in ((FUNCTIONS, INTS + FLOATS), (FLOAT_FUNCTIONS, FLOATS))
    for name in functions
    for dtype in dtypes
    for nodata in nodata_values(dtype)
    # 0 is a flow direction
    if not (name.endswith("_from_d8") and nodata == 0)
]


@pytest.mark.parametrize("name,dtype,nodata", CASES)
def test_nodata(name, dtype, nodata):
    function, marker, out_type = {**FUNCTIONS, **FLOAT_FUNCTIONS}[name]
    dem, missing = terrain(dtype, nodata)
    result = function(dem, nodata)

    assert result.dtype == (dtype if out_type is SAME else out_type)
    marks = result[..., 0] if result.ndim == 3 else result
    if marker is not None:
        expected = dem[missing] if marker is SAME else np.full(missing.sum(), marker)
        np.testing.assert_array_equal(marks[missing], expected)

    # Other cells have finite values which don't depend on the type or value of NoData
    reference_type = dtype if name in FLOAT_FUNCTIONS else np.float64
    reference = function(terrain(reference_type, -9999)[0], -9999)
    assert np.isfinite(result[~missing]).all()
    np.testing.assert_array_equal(result[~missing], reference[~missing])
    if marker == -1:
        assert (result[~missing] >= 1).all()


@pytest.mark.parametrize("dtype", INTS)
def test_epsilon_requires_floats(dtype):
    """There's no room between integers for a gradient"""
    dem, _ = terrain(dtype, 0)
    for function in (rd.fill_depressions_epsilon, rd.resolve_flats):
        with pytest.raises((TypeError, ValueError)):
            function(dem, 0)


UNREPRESENTABLE = (
    [(dtype, value) for dtype in INTS for value in (np.nan, np.inf, -np.inf, 1.5)]
    + [(dtype, np.iinfo(dtype).max + 1) for dtype in INTS]
    + [(dtype, np.iinfo(dtype).min - 1) for dtype in INTS]
    + [(np.float32, 1e300), (np.float32, -1e300)]
)


@pytest.mark.parametrize("name", FUNCTIONS)
@pytest.mark.parametrize("dtype,nodata", UNREPRESENTABLE)
def test_nodata_must_be_representable(name, dtype, nodata):
    dem = np.full((4, 4), 5, dtype)
    with pytest.raises(ValueError, match="can't hold"):
        FUNCTIONS[name][0](dem, nodata)


@pytest.mark.parametrize("name", [*FUNCTIONS, *FLOAT_FUNCTIONS])
@pytest.mark.parametrize("dtype", FLOATS)
@pytest.mark.parametrize("value", (np.nan, np.inf, -np.inf))
def test_unmarked_special_values_are_errors(name, dtype, value):
    dem, _ = terrain(dtype, -9999)
    dem[1, 1] = value
    if name == "flow_accumulation_from_d8":
        function = rd.flow_accumulation_from_d8
    elif name == "upslope_cells_from_d8":

        def function(directions, nodata):
            return rd.upslope_cells_from_d8(directions, np.eye(*dem.shape), nodata)
    else:
        function = {**FUNCTIONS, **FLOAT_FUNCTIONS}[name][0]
    with pytest.raises(ValueError):
        function(dem, -9999)


def test_flat_cells_have_an_aspect_of_minus_one():
    for dtype in INTS + FLOATS:
        assert (rd.aspect(np.full((4, 4), 5, dtype)) == -1).all()


def test_weights_of_nodata_cells_are_irrelevant():
    """Weights are often derived from the DEM, so they can be NaN too"""
    dem, missing = terrain(np.float64, np.nan)
    props = rd.flow_proportions_quinn(dem, nodata=np.nan)
    directions = np.where(missing, 255, 5)
    for accumulate in (
        lambda weights: rd.flow_accumulation(props, weights),
        lambda weights: rd.flow_accumulation_from_d8(directions, 255, weights),
    ):
        expected = accumulate(np.ones(dem.shape))
        for value in (np.nan, np.inf, -5):
            weights = np.where(missing, value, 1)
            np.testing.assert_array_equal(accumulate(weights), expected)


@pytest.mark.parametrize("value", (-1, -1e-300, -np.inf, np.nan))
def test_weights_must_not_be_negative(value):
    """Otherwise, an accumulation could be mistaken for NoData"""
    dem, missing = terrain(np.float64, np.nan)
    props = rd.flow_proportions_quinn(dem, nodata=np.nan)
    directions = np.where(missing, 255, 5)
    weights = np.ones(dem.shape)
    weights[tuple(np.argwhere(~missing)[-1])] = value
    with pytest.raises(ValueError, match="must not be negative"):
        rd.flow_accumulation(props, weights)
    with pytest.raises(ValueError, match="must not be negative"):
        rd.flow_accumulation_from_d8(directions, 255, weights)


def test_weights_can_be_zero():
    dem, missing = terrain(np.float64, np.nan)
    props = rd.flow_proportions_quinn(dem, nodata=np.nan)
    for zero in (0.0, -0.0):
        accum = rd.flow_accumulation(props, np.full(dem.shape, zero))
        np.testing.assert_array_equal(accum, np.where(missing, -1, 0))


def test_arcgis_nodata():
    for dtype, nodata in [(np.uint8, 255), (np.int16, -1), (np.float32, np.nan)]:
        result = rd.d8_from_arcgis(np.array([[1, 0, nodata]], dtype), nodata)
        assert result.dtype == np.uint8
        np.testing.assert_array_equal(result, [[5, 0, 255]])
    with pytest.raises(ValueError, match="can't hold"):
        rd.d8_from_arcgis(np.array([[1, 0]], np.uint8), np.nan)


@pytest.mark.parametrize(
    "dtype,gdal_type,nodata,expected",
    [
        ("float32", "Float32", "-9999.9", float(np.float32(-9999.9))),
        ("float32", "Float32", "nan", np.nan),
        ("float32", "Float32", "1e300", None),
        ("float64", "Float64", "1e300", 1e300),
        ("uint8", "Byte", "255", 255),
        ("uint8", "Byte", "-9999", None),
        ("uint8", "Byte", "1.5", None),
        ("int16", "Int16", "nan", None),
    ],
)
def test_nodata_of_files(tmp_path, dtype, gdal_type, nodata, expected):
    """Files may claim a NoData value which none of their cells could hold"""
    rasterio = pytest.importorskip("rasterio")
    from richdem import cli

    cells = np.ones((3, 4), dtype)
    if expected is not None:
        cells[1, 1] = expected
    with rasterio.open(
        tmp_path / "dem.tif", "w", driver="GTiff", height=3, width=4, count=1, dtype=dtype
    ) as dst:
        dst.write(cells, 1)
    # Unlike a GeoTIFF, this can be given any value
    (tmp_path / "dem.vrt").write_text(
        f"""<VRTDataset rasterXSize="4" rasterYSize="3">
              <VRTRasterBand dataType="{gdal_type}" band="1">
                <NoDataValue>{nodata}</NoDataValue>
                <SimpleSource>
                  <SourceFilename relativeToVRT="1">dem.tif</SourceFilename>
                  <SourceBand>1</SourceBand>
                </SimpleSource>
              </VRTRasterBand>
            </VRTDataset>"""
    )
    raster = cli.read_raster(tmp_path / "dem.vrt")
    if expected is None:
        assert raster.nodata is None
    ocean = rd.ocean_from_edge(raster.cells, -1e301, raster.nodata)
    assert ocean.sum() == (expected is not None)


BIG = 2**53


@pytest.mark.parametrize(
    "a,b,difference",
    [
        # These are equal once they're converted to float64
        (np.uint64(BIG + 1), np.uint64(BIG), 1),
        (np.int64(-BIG - 1), np.int64(-BIG), 1),
        (np.uint64(BIG + 1), np.float64(BIG), 1),
        (np.int64(-BIG - 1), np.float64(-BIG), 1),
        (np.int64(BIG + 1), np.uint64(BIG), 1),
        (np.int64(BIG + 1), np.float32(BIG), 1),
        (np.uint64(2**64 - 1), np.float64(2**64), 1),
        (np.int64(-1), np.float64(-1 - 2**-52), 2**-52),
        (np.int64(-(2**63)), np.uint64(2**64 - 1), 2**63 + 2**64),
        (np.int64(-1), np.uint64(2**64 - 1), 2**64),
        (np.uint64(BIG + 1), np.int64(BIG + 1), 0),
        (np.int64(-(2**63)), np.float64(-(2**63)), 0),
        (np.int64(7), np.uint8(7), 0),
        (np.uint8(3), np.uint8(5), 2),
        (np.float32(np.inf), np.float64(np.inf), 0),
        (np.float64(-np.inf), np.float64(np.inf), np.inf),
    ],
)
def test_compare_types(monkeypatch, capsys, a, b, difference):
    pytest.importorskip("rasterio")
    from richdem import cli

    rasters = {
        name: cli.Raster(np.array([[value, 1]], value.dtype), None, None, None, {})
        for name, value in (("a", a), ("b", b))
    }
    monkeypatch.setattr(cli, "read_raster", rasters.get)
    for names in (["a", "b"], ["b", "a"]):
        monkeypatch.setattr(sys, "argv", ["rd_compare", *names])
        with pytest.raises(SystemExit) as error:
            cli.compare()
        assert error.value.code == int(difference != 0)
        lines = capsys.readouterr().out.splitlines()
        assert lines[0] == f"Number of cells which differ = {int(difference != 0)}"
        assert lines[1] == f"Greatest difference = {float(difference):.6g}"


@pytest.mark.parametrize("size", (0, 1e-320, 1e-200, 1, 1e200, 1.5e308, np.inf))
def test_compare_statistics(monkeypatch, capsys, size):
    """Squaring or summing differences could overflow or underflow"""
    pytest.importorskip("rasterio")
    from richdem import cli

    rasters = {
        "a": cli.Raster(np.zeros((1, 4)), None, None, None, {}),
        "b": cli.Raster(np.full((1, 4), float(size)), None, None, None, {}),
    }
    monkeypatch.setattr(cli, "read_raster", rasters.get)
    monkeypatch.setattr(sys, "argv", ["rd_compare", "a", "b"])
    with pytest.raises(SystemExit) as error:
        cli.compare()
    assert error.value.code == int(size != 0)
    count, *statistics = [float(x.split()[-1]) for x in capsys.readouterr().out.splitlines()]
    assert count == (4 if size else 0)
    assert len(statistics) == 3
    np.testing.assert_allclose(statistics, size, rtol=1e-3)


def test_nodata_of_large_integers(tmp_path):
    """Comparing a cell with a NoData value of type float would round the cell"""
    rasterio = pytest.importorskip("rasterio")
    from richdem import cli

    path = tmp_path / "dem.tif"
    with rasterio.open(
        path, "w", driver="GTiff", height=1, width=2, count=1, dtype="int64", nodata=-BIG
    ) as dst:
        dst.write(np.array([[-BIG, -BIG - 1]]), 1)
    raster = cli.read_raster(path)
    np.testing.assert_array_equal(raster.cells == raster.nodata, [[True, False]])

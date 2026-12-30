import numpy as np
import functools
import pytest

import reference as ref
import richdem as rd

FLOATS = (np.float32, np.float64)
INTS = (np.int8, np.int16, np.int32, np.int64, np.uint8, np.uint16, np.uint32, np.uint64)
SHAPES = ((1, 1), (1, 7), (7, 1), (2, 2), (2, 9), (3, 3), (3, 8), (17, 23), (40, 31))
FLOW_METRICS = {
    "D8": rd.flow_proportions_d8,
    "D4": rd.flow_proportions_d4,
    "Rho8": rd.flow_proportions_rho8,
    "Rho4": rd.flow_proportions_rho4,
    "Dinf": rd.flow_proportions_dinf,
    "Quinn": rd.flow_proportions_quinn,
    "Holmgren": lambda dem, nodata=None: rd.flow_proportions_holmgren(dem, 5, nodata=nodata),
    "Freeman": lambda dem, nodata=None: rd.flow_proportions_freeman(dem, 1.1, nodata=nodata),
}


def terrains():
    """Yields (dem, valid) for terrain which is rough, has flats, has holes in the
    data, or is very small"""
    rng = np.random.default_rng(12345)
    for shape in SHAPES:
        for levels in (3, 10, 1000):
            for missing in (0, 0.1, 0.5):
                dem = rng.integers(0, levels, shape).astype(float)
                yield dem, rng.random(shape) >= missing


CASES = list(terrains())


def with_nodata(dem, valid, nodata, dtype=np.float64):
    return np.where(valid, dem, nodata).astype(dtype)


def no_flats(dem, valid, nodata=-9999.0):
    """Terrain on which every cell drains"""
    return rd.fill_depressions_epsilon(with_nodata(dem, valid, nodata), nodata=nodata)


@pytest.fixture(params=range(len(CASES)), ids=lambda i: f"{CASES[i][0].shape}-{i}")
def case(request):
    return CASES[request.param]


# --- Depressions ---


@pytest.mark.parametrize("topology", ("D8", "D4"))
def test_fill_matches_reference(case, topology):
    dem, valid = case
    dem = with_nodata(dem, valid, -9999)
    filled = rd.fill_depressions(dem, nodata=-9999, topology=topology)
    np.testing.assert_array_equal(filled, ref.fill(dem, valid, topology))
    assert not rd.has_depressions(filled, nodata=-9999, topology=topology)
    assert rd.has_depressions(dem, nodata=-9999, topology=topology) == np.any(filled != dem)


@pytest.mark.parametrize("dtype", FLOATS)
@pytest.mark.parametrize("topology", ("D8", "D4"))
def test_epsilon_fill_drains_everywhere(case, topology, dtype):
    dem, valid = case
    dem = with_nodata(dem, valid, -9999, dtype)
    filled = rd.fill_depressions_epsilon(dem, nodata=-9999, topology=topology)
    assert not ref.undrained(filled, valid, topology).any()
    flat = ref.fill(dem, valid, topology)
    assert np.all(filled >= flat)
    np.testing.assert_allclose(filled, flat, rtol=1e-4, atol=1e-30)


@pytest.mark.parametrize("topology", ("D8", "D4"))
def test_breaching_removes_depressions(case, topology):
    dem, valid = case
    dem = with_nodata(dem, valid, -9999)
    breached = rd.breach_depressions(dem, nodata=-9999, topology=topology)
    np.testing.assert_array_equal(breached, ref.fill(breached, valid, topology))
    np.testing.assert_array_equal(breached[~valid], -9999)
    # Breaching only raises pits, and never above the level of filling them
    assert np.all(breached <= ref.fill(dem, valid, topology))


def test_breaching_leaves_good_terrain_alone(case):
    dem, valid = case
    dem = no_flats(dem, valid)
    np.testing.assert_array_equal(rd.breach_depressions(dem, nodata=-9999), dem)


@pytest.mark.parametrize("dtype", FLOATS)
def test_resolving_flats_drains_everywhere(case, dtype):
    dem, valid = case
    # Avoid 0, near which the least increment is too small to be cumulative
    filled = rd.fill_depressions(with_nodata(dem + 1, valid, -9999, dtype), nodata=-9999)
    resolved = rd.resolve_flats(filled, nodata=-9999)
    assert not ref.undrained(resolved, valid).any()
    assert np.all(resolved >= filled)
    np.testing.assert_allclose(resolved, filled, rtol=1e-4)
    # Cells which aren't part of a flat aren't affected
    in_flat = np.any([ref.shift(filled, n, -1) == filled for n in range(1, 9)], axis=0)
    np.testing.assert_array_equal(resolved[~in_flat], filled[~in_flat])


# --- Conventions shared by all functions ---

GRID_FUNCTIONS = {
    "fill": lambda dem, nd: rd.fill_depressions(dem, nodata=nd),
    "breach": lambda dem, nd: rd.breach_depressions(dem, nodata=nd),
    "accumulation": lambda dem, nd: rd.flow_accumulation(rd.flow_proportions_d8(dem, nodata=nd)),
    "proportions": lambda dem, nd: rd.flow_proportions_dinf(dem, nodata=nd),
    "slope": lambda dem, nd: rd.slope(dem, nodata=nd),
}
KEEPS_ELEVATIONS = ("fill", "breach")


@pytest.fixture(params=GRID_FUNCTIONS)
def function(request):
    return request.param, GRID_FUNCTIONS[request.param]


@pytest.mark.parametrize("nodata", (-9999, 9999, -np.inf, np.inf, np.nan, 5.5, 1e300))
def test_value_of_nodata_is_irrelevant(function, nodata):
    name, func = function
    dem, valid = CASES[-2]
    expected = func(with_nodata(dem, valid, -9999), -9999)
    result = func(with_nodata(dem, valid, nodata), nodata)
    np.testing.assert_array_equal(result[valid], expected[valid])
    if name in KEEPS_ELEVATIONS:
        np.testing.assert_array_equal(result[~valid], nodata)
    elif name == "proportions":
        assert np.all(result[~valid][:, 0] == -2)
    elif name == "accumulation":
        assert np.all(result[~valid] == -1)
    else:
        assert np.isnan(result[~valid]).all()


@pytest.mark.parametrize("dtype", FLOATS + INTS)
def test_types_agree(function, dtype):
    name, func = function
    dem, valid = CASES[-2]
    dem = dem % 100
    expected = func(with_nodata(dem, valid, 101), 101)
    result = func(with_nodata(dem, valid, 101, dtype), 101)
    if name in KEEPS_ELEVATIONS:
        assert result.dtype == dtype
    np.testing.assert_array_equal(result, expected)


def test_extreme_integers():
    for dtype in INTS:
        info = np.iinfo(dtype)
        # The extremes of the type can be used as data unless it's 64-bit
        low = info.min + 1 if dtype == np.int64 else info.min
        high = np.iinfo(np.int64).max if dtype == np.uint64 else info.max
        dem = np.full((5, 5), high, dtype=dtype)
        dem[2, 2] = low
        assert np.all(rd.fill_depressions(dem) == high)
        dem[0, 0] = high - 1
        dem[1, 1] = high - 1
        assert rd.fill_depressions(dem)[2, 2] == high - 1
    with pytest.raises(ValueError, match="too large"):
        rd.fill_depressions(np.full((3, 3), np.iinfo(np.int64).min))
    with pytest.raises(ValueError, match="too large"):
        rd.fill_depressions(np.full((3, 3), np.iinfo(np.uint64).max))


def test_memory_layout_is_irrelevant(function):
    _, func = function
    dem, _ = CASES[-1]
    expected = func(dem.copy(), None)
    every_other = np.zeros((2 * dem.shape[0], 3 * dem.shape[1]))
    every_other[::2, ::3] = dem
    unaligned = np.frombuffer(b"\0" + dem.tobytes(), dtype=np.uint8)[1:]
    for layout in (
        np.asfortranarray(dem),
        every_other[::2, ::3],
        dem[::-1, ::-1].copy()[::-1, ::-1],
        dem.astype(dem.dtype.newbyteorder()),
        np.ndarray(dem.shape, dtype=dem.dtype, buffer=unaligned),
        dem.tolist(),
    ):
        np.testing.assert_array_equal(func(layout, None), expected)


def test_inputs_are_unmodified(function):
    _, func = function
    dem, valid = CASES[-2]
    dem = with_nodata(dem, valid, -9999)
    original = dem.copy()
    dem.flags.writeable = False
    result = func(dem, -9999)
    np.testing.assert_array_equal(dem, original)
    assert not np.shares_memory(result, dem)
    assert result.flags.writeable


def test_symmetry(function):
    """Rotating the terrain rotates the result"""
    name, func = function
    if name == "proportions":
        pytest.skip("Neighbours are renumbered")
    # Continuous elevations, so that there are no ties to be broken arbitrarily
    dem = np.random.default_rng(1).random((21, 34))
    for transform in (np.fliplr, np.flipud, np.transpose):
        np.testing.assert_allclose(
            func(transform(dem), None), transform(func(dem, None)), rtol=1e-6
        )


def test_all_nodata(function):
    name, func = function
    result = func(np.full((5, 6), -1.0), -1)
    if name in KEEPS_ELEVATIONS or name == "accumulation":
        assert np.all(result == -1)
    elif name != "proportions":
        assert np.isnan(result).all()


# --- Flow ---


@pytest.mark.parametrize("method", FLOW_METRICS)
def test_proportions(case, method):
    dem, valid = case
    dem = no_flats(dem, valid)
    props = FLOW_METRICS[method](dem, nodata=-9999)
    assert props.shape == dem.shape + (9,)
    status, flow = props[:, :, 0], np.maximum(props[:, :, 1:], 0)

    edge = ref.edge_mask(dem.shape)
    np.testing.assert_array_equal(status == -2, ~valid)
    assert np.all(flow[edge | ~valid] == 0)

    # All of a cell's flow goes somewhere, or else none of it does
    total = flow.sum(axis=2)
    np.testing.assert_array_equal(status == 0, total > 0)
    np.testing.assert_allclose(total[status == 0], 1, rtol=1e-5)

    step = 2 if method in ("Rho4", "D4") else 1
    absent = np.stack([ref.shift(~valid, n, False) for n in range(1, 9)], axis=2)
    z = np.where(valid, dem, np.inf)
    lower = np.stack([ref.shift(z, n, np.inf) < z for n in range(1, 9)], axis=2)

    # A cell beside NoData drains into it, no matter what its other neighbours are
    beside_nodata = absent[:, :, ::step].any(axis=2) & valid & ~edge
    np.testing.assert_array_equal(flow[beside_nodata].max(axis=1), 1)
    assert np.all(absent[beside_nodata][flow[beside_nodata] > 0])

    # Otherwise, flow only goes to lower neighbours
    elsewhere = (status == 0) & ~beside_nodata
    if method == "Dinf":
        # Directions fall between two neighbours. At least one is lower.
        assert np.all(((flow > 0) & lower).any(axis=2)[elsewhere])
    else:
        assert np.all(lower[elsewhere][flow[elsewhere] > 0])

    # Cells with somewhere to send flow do so
    if method != "Dinf":
        drains = beside_nodata | (lower[:, :, ::step].any(axis=2) & valid & ~edge)
        np.testing.assert_array_equal(status == 0, drains)


@pytest.mark.parametrize("topology", ("D8", "D4"))
def test_d8_flows_to_steepest_neighbour(topology):
    dem = np.random.default_rng(3).random((20, 30))
    props = FLOW_METRICS[topology](dem)
    neighbours = np.array(list(ref.NEIGHBOURS[topology]))
    slopes = np.stack(
        [(dem - ref.shift(dem, n, np.inf)) / np.hypot(ref.DX[n], ref.DY[n]) for n in neighbours]
    )
    ys, xs = np.nonzero((slopes.max(axis=0) > 0) & ~ref.edge_mask(dem.shape))
    receivers = np.argmax(props[ys, xs, 1:], axis=1) + 1
    np.testing.assert_array_equal(receivers, neighbours[slopes.argmax(axis=0)[ys, xs]])


@pytest.mark.parametrize("dtype", (np.float32, np.float64, np.int16, np.uint8, np.int64))
@pytest.mark.parametrize("diagonal,receiver", ((88, 5), (80, 6)))
def test_d8_accounts_for_diagonal_distance(dtype, diagonal, receiver):
    # The southeast neighbour is always the lowest, but the east neighbour is
    # steeper unless the drop to the southeast is sqrt(2) times greater
    dem = np.array([[120, 120, 120], [120, 100, 90], [120, 120, diagonal]], dtype=dtype)
    assert np.argmax(rd.flow_proportions_d8(dem)[1, 1, 1:]) + 1 == receiver


def test_d8_extreme_integers():
    # Subtracting these would overflow a 32-bit integer
    info = np.iinfo(np.int32)
    dem = np.full((3, 3), info.max, dtype=np.int32)
    dem[1, 2] = info.min
    dem[2, 2] = 0
    assert np.argmax(rd.flow_proportions_d8(dem)[1, 1, 1:]) + 1 == 5


@pytest.mark.parametrize(
    "method,power",
    (("Quinn", 1), ("Holmgren", 1), ("Holmgren", 4), ("Freeman", 1.1), ("Freeman", 4)),
)
def test_multiple_flow_directions(method, power):
    dem = np.random.default_rng(4).random((20, 30))
    if method == "Quinn":
        props = rd.flow_proportions_quinn(dem)
    elif method == "Holmgren":
        props = rd.flow_proportions_holmgren(dem, power)
    else:
        props = rd.flow_proportions_freeman(dem, power)
    expected = np.zeros(dem.shape + (9,))
    for n in range(1, 9):
        diagonal = ref.DX[n] != 0 and ref.DY[n] != 0
        distance = np.sqrt(2) if diagonal else 1
        contour = np.sqrt(2) / 4 if diagonal and method == "Quinn" else 0.5
        slope = np.maximum(dem - ref.shift(dem, n, np.inf), 0) / distance
        expected[:, :, n] = contour * slope**power
    interior = ~ref.edge_mask(dem.shape) & (expected.sum(axis=2) > 0)
    expected = expected[interior] / expected[interior].sum(axis=1, keepdims=True)
    np.testing.assert_allclose(np.maximum(props[interior], 0), expected, atol=1e-5)


@pytest.mark.parametrize("degrees", range(0, 360, 15))
def test_dinf_on_planes(degrees):
    """On a plane, the average direction of flow is directly downhill"""
    angle = np.radians(degrees)
    y, x = np.mgrid[0:7, 0:9]
    dem = 100 - (np.cos(angle) * x + np.sin(angle) * y)
    flow = np.maximum(rd.flow_proportions_dinf(dem)[3, 4], 0)
    flow[0] = 0
    directions = np.arctan2(ref.DY, ref.DX)
    receivers = np.nonzero(flow > 1e-5)[0]
    assert 1 <= len(receivers) <= 2
    # Angle of each receiver from the downhill direction
    offsets = (directions[receivers] - angle + np.pi) % (2 * np.pi) - np.pi
    assert abs(np.sum(flow[receivers] * offsets)) < 1e-4


def test_random_methods_are_reproducible():
    dem = np.random.default_rng(6).random((50, 60))
    for metric in (rd.flow_proportions_rho8, rd.flow_proportions_rho4):
        a = metric(dem, seed=1)
        np.testing.assert_array_equal(a, metric(dem, seed=1))
        assert np.any(a != metric(dem, seed=2))


def test_rho8_is_unbiased():
    """The point of Rho8 is that flow paths on a plane go downhill on average,
    whereas D8 only permits multiples of 45 degrees"""
    y, x = np.mgrid[0:200, 0:200]
    angle = np.radians(25)
    dem = 1000 - (np.cos(angle) * x + np.sin(angle) * y)
    flow = np.maximum(rd.flow_proportions_rho8(dem, seed=7)[1:-1, 1:-1], 0)
    flow[:, :, 0] = 0
    dx = (flow * ref.DX).sum()
    dy = (flow * ref.DY).sum()
    assert np.degrees(np.arctan2(dy, dx)) == pytest.approx(25, abs=3)


@pytest.mark.parametrize("method", FLOW_METRICS)
def test_accumulation_matches_reference(method):
    rng = np.random.default_rng(8)
    for dem, valid in CASES[:-18] + [(rng.random((15, 18)), rng.random((15, 18)) > 0.1)]:
        dem = no_flats(dem, valid)
        weights = rng.random(dem.shape)
        props = FLOW_METRICS[method](dem, nodata=-9999)
        accum = rd.flow_accumulation(props, weights=weights)
        np.testing.assert_allclose(accum, ref.accumulate(props, weights), rtol=1e-5)
        accum = rd.flow_accumulation(props)
        np.testing.assert_allclose(accum, ref.accumulate(props, np.ones(dem.shape)), rtol=1e-5)


def test_accumulation_from_d8_matches_proportions(case):
    dem, valid = case
    dem = no_flats(dem, valid)
    props = rd.flow_proportions_d8(dem, nodata=-9999)
    d8 = np.where(props[:, :, 0] == 0, np.argmax(props[:, :, 1:], axis=2) + 1, 0)
    d8 = np.where(valid, d8, 255).astype(np.uint8)
    weights = np.random.default_rng(9).random(dem.shape)
    np.testing.assert_allclose(
        rd.flow_accumulation_from_d8(d8, nodata=255, weights=weights),
        rd.flow_accumulation(props, weights=weights),
    )


def test_least_cost_directions(case):
    """Each cell's path climbs no higher than the level to which filling would raise it"""
    dem, valid = case
    z = with_nodata(dem, valid, -9999)
    flowdirs = rd.flow_directions_least_cost(z, nodata=-9999)
    assert flowdirs.dtype == np.uint8
    assert ((flowdirs >= 1) & (flowdirs <= 8))[valid].all()
    assert (flowdirs[~valid] == 255).all()

    highest, outlets = ref.follow(
        flowdirs, valid, lambda high, cells: np.maximum(high, z.flat[cells]), z
    )
    filled = ref.fill(z, valid)
    np.testing.assert_array_equal(highest[valid], filled[valid])

    # Watersheds consist of the cells which leave the terrain at the same place
    labels = rd.watersheds(z, nodata=-9999)
    assert labels.dtype == np.int32
    assert (labels[~valid] == -1).all()
    pairs = set(zip(labels[valid].tolist(), outlets[valid].tolist()))
    assert len(pairs) == len({p[0] for p in pairs}) == len({p[1] for p in pairs})
    assert {p[0] for p in pairs} == set(range(1, len(pairs) + 1))

    # The flow through an outlet is the size of its watershed
    accum = rd.flow_accumulation_from_d8(flowdirs, nodata=255)
    for label, outlet in pairs:
        assert accum.flat[outlet] == (labels == label).sum()


def test_small_depressions():
    dem = np.array([[9] * 6, [9, 1, 9, 2, 3, 9], [9] * 6])
    np.testing.assert_array_equal(rd.fill_small_depressions(dem, 1)[1], [9, 9, 9, 2, 3, 9])
    np.testing.assert_array_equal(rd.fill_small_depressions(dem, 0), dem)
    np.testing.assert_array_equal(rd.fill_small_depressions(dem, 2), rd.fill_depressions(dem))
    with pytest.raises(ValueError, match="negative"):
        rd.fill_small_depressions(dem, -1)


def breach_functions(max_length=2**32, max_depth=np.inf):
    yield rd.breach_depressions
    for function in (rd.breach_depressions_selective, rd.breach_depressions_constrained):
        yield functools.partial(function, max_length=max_length, max_depth=max_depth)


@pytest.mark.parametrize("topology", ("D8", "D4"))
def test_breaching_with_a_gradient(case, topology):
    dem, valid = case
    dem = with_nodata(dem, valid, -9999).astype(float)
    options = {"nodata": -9999, "topology": topology}
    results = [breach(dem, gradient=0.25, **options) for breach in breach_functions()]
    for result in results:
        assert not rd.has_depressions(result, **options)
        np.testing.assert_array_equal(result, results[0])
    # Every cell of a channel has a neighbour to which water falls, or is on the edge
    lowered = results[0] < dem
    lowest = np.min(
        [
            ref.shift(np.where(valid, results[0], -np.inf), n, -np.inf)
            for n in ref.NEIGHBOURS[topology]
        ],
        axis=0,
    )
    assert (results[0] - lowest)[lowered].min(initial=np.inf) >= 0.25
    # Nothing is raised, unlike without a gradient
    assert (results[0] <= dem).all()
    for breach in breach_functions(6, 3.0):
        if breach is not rd.breach_depressions:
            assert (dem - breach(dem, gradient=0.25, **options)).max() <= 3


@pytest.mark.parametrize("topology", ("D8", "D4"))
@pytest.mark.parametrize("has_flats", (False, True))
def test_water_is_only_stuck_in_original_flats(topology, has_flats):
    def lowest_neighbour(z):
        return np.min([ref.shift(z, n, -np.inf) for n in ref.NEIGHBOURS[topology]], axis=0)

    rng = np.random.default_rng(12)
    pits = 0
    for _ in range(20):
        dem = rng.integers(0, 8, (30, 40)).astype(float) if has_flats else rng.random((30, 40)) * 50
        pits += (dem < lowest_neighbour(dem)).sum()
        flat = np.any([ref.shift(dem, n, np.nan) == dem for n in ref.NEIGHBOURS[topology]], axis=0)
        for breach in breach_functions():
            result = breach(dem, topology=topology, gradient=0.001)
            stuck = result <= lowest_neighbour(result)
            assert not (stuck & ~flat).any()
            assert (result <= dem).all()
            assert not rd.has_depressions(result, topology=topology)
    assert pits > 500


def test_gradients_of_channels():
    dem = np.full((3, 6), 9.0)
    dem[1] = [9, 2, 2, 5, 4, 0]
    for breach in breach_functions():
        # The bottom of the depression stays flat
        np.testing.assert_array_equal(breach(dem, gradient=0.5)[1], [9, 2, 2, 1.5, 1, 0])
        np.testing.assert_array_equal(breach(dem)[1], [9, 2, 2, 2, 2, 0])
        for gradient in (-1, np.nan, np.inf):
            with pytest.raises(ValueError, match="gradient"):
                breach(dem, gradient=gradient)
        with pytest.raises(ValueError, match="floating-point"):
            breach(dem.astype(int), gradient=1)
        with pytest.raises(ValueError, match="precise"):
            breach((dem + 5000).astype(np.float32), gradient=1e-5)
    # The gradient counts towards the depth
    for depth, selective, constrained in (
        (3.5, [9, 2, 2, 1.5, 1, 0], [9, 2, 2, 1.5, 1, 0]),
        (3, dem[1], [9, 2, 2, 2, 1.5, 0]),
    ):
        _, a, b = breach_functions(max_depth=depth)
        np.testing.assert_array_equal(a(dem, gradient=0.5)[1], selective)
        np.testing.assert_array_equal(b(dem, gradient=0.5)[1], constrained)


def test_channels_which_cannot_be_represented():
    def valley(wall, cells, dtype):
        dem = np.full((3, len(cells)), wall, dtype)
        dem[1] = cells
        return dem

    # Channels fall to where 32-bit elevations aren't precise enough
    cells = [-1048570, -1048575.9375, -1048575.9375, -1048574, -1048574, -1048576]
    dem = valley(-1048570, cells, np.float32)
    for breach in breach_functions(max_depth=2.1875):
        if breach is rd.breach_depressions or breach.func is rd.breach_depressions_selective:
            with pytest.raises(ValueError, match="precise"):
                breach(dem, topology="D4", gradient=0.125)
        assert np.isfinite(breach(dem.astype(float), topology="D4", gradient=0.125)).all()

    dem = valley(100, [100, 2, 2, 5, 4, 0], float)
    for breach in breach_functions():
        with pytest.raises(ValueError, match="too large"):
            breach(dem, gradient=1e308)

    # Channels must not become NoData
    dem = valley(9, [9, 2, 2, 6, 4, 0], int)
    with pytest.raises(ValueError, match="NoData"):
        rd.breach_depressions_constrained(dem, 100, 3, nodata=3, topology="D4")
    for breach in breach_functions():
        with pytest.raises(ValueError, match="NoData"):
            breach(dem.astype(float), nodata=1.5, gradient=0.5)
    for function in (rd.fill_depressions_epsilon, rd.resolve_flats):
        flat = valley(9, [9, 2, 2, 2, 2, 9], float)
        result = function(flat)
        raised = result[result != flat]
        if raised.size:
            with pytest.raises(ValueError, match="NoData"):
                function(flat, nodata=raised[0])


def test_constrained_breaching():
    dem = np.full((3, 6), 9)
    dem[1] = [9, 2, 6, 5, 4, 0]
    for limits, expected in (
        ((9, np.inf), [9, 2, 2, 2, 2, 0]),
        ((0, np.inf), dem[1]),
        ((1, np.inf), [9, 2, 5, 5, 4, 0]),
        ((9, 2), [9, 2, 4, 4, 4, 0]),
    ):
        # Pits are raised first, but this one has a flat bottom
        flat = np.insert(dem, 1, dem[:, 1], axis=1)
        result = rd.breach_depressions_constrained(flat, *limits)
        np.testing.assert_array_equal(result[1], np.insert(expected, 1, 2))
    for limits in ((-1, 5), (3, -1), (3, np.nan)):
        with pytest.raises(ValueError):
            rd.breach_depressions_constrained(dem, *limits)


def test_selective_breaching():
    dem = np.array([[9] * 5, [9, 2, 2, 5, 0], [9] * 5])
    for limits, expected in (((2, 3), 2), ((2**40, np.inf), 2), ((1, 3), 5), ((2, 2), 5)):
        assert rd.breach_depressions_selective(dem, *limits)[1, 3] == expected
    for limits in ((-1, 3), (2, -1), (2, np.nan)):
        with pytest.raises(ValueError):
            rd.breach_depressions_selective(dem, *limits)


def test_d8_directions(case):
    dem, valid = case
    dem = no_flats(dem, valid)
    flowdirs = rd.flow_directions_d8(dem, nodata=-9999)
    assert (flowdirs[~valid] == 255).all()
    # Unlike flow proportions, directions can lead off of the grid
    inside = valid & ~ref.edge_mask(dem.shape)
    props = rd.flow_proportions_d8(dem, nodata=-9999)
    expected = np.where(props[:, :, 0] == 0, np.argmax(props[:, :, 1:], axis=2) + 1, 0)
    np.testing.assert_array_equal(flowdirs[inside], expected[inside])


def test_surface_area_and_perimeter():
    # A plane which rises by 3 for every 4 units to the east
    dem = np.tile(np.arange(6.0), (5, 1))
    area = rd.surface_area(dem, cell_size=(4, 2), z_scale=3)
    flat = rd.surface_area(np.zeros((5, 6)), cell_size=(4, 2))
    assert flat == pytest.approx(5 * 6 * 8)
    assert flat < area < flat * 1.25 + 1e-9
    assert rd.perimeter(dem, cell_size=(4, 2)) == 2 * (6 * 4 + 5 * 2)
    dem[2, 2] = np.nan
    assert rd.perimeter(dem, cell_size=(4, 2), nodata=np.nan) == 2 * (6 * 4 + 5 * 2) + 2 * (4 + 2)
    for function in (rd.surface_area, rd.perimeter):
        with pytest.raises(ValueError):
            function(dem, cell_size=0, nodata=np.nan)
        assert function(np.full((3, 3), 7), nodata=7) == 0


def test_least_cost_directions_leave_depressions():
    dem = [
        [9, 9, 9, 9, 9],
        [9, 1, 9, 9, 9],
        [9, 9, 3, 2, 0],
        [9, 9, 9, 9, 9],
    ]
    flowdirs = rd.flow_directions_least_cost(np.array(dem, np.uint8))
    assert flowdirs[1, 1] == 6  # Climbs out of the pit
    assert flowdirs[2, 2] == flowdirs[2, 3] == flowdirs[2, 4] == 5
    labels = rd.watersheds(np.array(dem, np.uint8))
    assert labels[1, 1] == labels[2, 2] == labels[2, 3] == labels[2, 4] != labels[0, 0]


@pytest.mark.parametrize("cell_size,width", ((1, 1), (30, 30), ((2, 8), 4)))
def test_flow_indices(case, cell_size, width):
    dem, valid = case
    dem = with_nodata(dem, valid, -9999)
    slope = rd.slope(dem, cell_size, nodata=-9999)
    flowdirs = rd.flow_directions_least_cost(dem, nodata=-9999)
    accum = rd.flow_accumulation_from_d8(flowdirs, nodata=255)

    area = np.where(valid, accum, np.nan) * width
    wetness = rd.topographic_wetness_index(accum, slope, cell_size)
    np.testing.assert_allclose(
        wetness, np.log(area / np.maximum(slope, 0.001)), rtol=1e-5, atol=1e-5
    )
    wetness = rd.topographic_wetness_index(accum, slope, cell_size, min_slope=0.5)
    np.testing.assert_allclose(wetness, np.log(area / np.maximum(slope, 0.5)), rtol=1e-5, atol=1e-5)
    power = rd.stream_power_index(accum, slope, cell_size)
    np.testing.assert_allclose(power, area * slope, rtol=1e-5)
    assert wetness.dtype == power.dtype == np.float32


@pytest.mark.parametrize("method", FLOW_METRICS)
def test_upslope_cells_match_reference(method):
    rng = np.random.default_rng(3)
    for dem, valid in CASES:
        props = FLOW_METRICS[method](with_nodata(dem, valid, -9999), nodata=-9999)
        for chance in (0, 0.02, 0.2):
            targets = rng.random(dem.shape) < chance  # Some are NoData
            result = rd.upslope_cells(props, targets)
            assert result.dtype == bool
            np.testing.assert_array_equal(result, ref.upslope(props > 0, targets))


def test_upslope_cells_from_d8(case):
    dem, valid = case
    dem = with_nodata(dem, valid, -9999)
    flowdirs = rd.flow_directions_least_cost(dem, nodata=-9999)
    flows = flowdirs[:, :, None] == np.arange(9)
    targets = np.random.default_rng(4).random(dem.shape) < 0.05
    result = rd.upslope_cells_from_d8(flowdirs, targets, nodata=255)
    np.testing.assert_array_equal(result, ref.upslope(flows, targets))

    # Accumulation is the number of cells upslope
    accum = rd.flow_accumulation_from_d8(flowdirs, nodata=255)
    for y, x in np.argwhere(valid)[::29]:
        target = np.zeros(dem.shape, bool)
        target[y, x] = True
        assert rd.upslope_cells_from_d8(flowdirs, target, nodata=255).sum() == accum[y, x]


def test_upslope_cells_of_divergent_flow():
    # The example of pull request #53. Cells on the edge don't direct flow anywhere.
    dem = np.tile(np.arange(1, 6), (5, 1))
    targets = np.zeros((5, 5), int)
    targets[2, 0] = 1
    expected = [
        [0, 0, 0, 0, 0],
        [0, 1, 1, 1, 0],
        [1, 1, 1, 1, 0],
        [0, 1, 1, 1, 0],
        [0, 0, 0, 0, 0],
    ]
    np.testing.assert_array_equal(
        rd.upslope_cells(rd.flow_proportions_quinn(dem), targets), expected
    )
    # With D8, flow stays in its row
    result = rd.upslope_cells(rd.flow_proportions_d8(dem), targets)
    np.testing.assert_array_equal(np.argwhere(result), [[2, 0], [2, 1], [2, 2], [2, 3]])


def test_upslope_cells_reject_bad_inputs():
    props = rd.flow_proportions_d8(np.ones((3, 4)))
    with pytest.raises(ValueError, match="dimensions"):
        rd.upslope_cells(props, np.ones((4, 3)))
    with pytest.raises(ValueError, match="dimensions"):
        rd.upslope_cells_from_d8(np.ones((3, 4), int), np.ones((4, 3)))
    for direction in (9, -1, 1.5):
        with pytest.raises(ValueError, match="range"):
            rd.upslope_cells_from_d8(np.full((3, 4), direction), np.zeros((3, 4)))
    # A loop has no bottom, but its cells are upslope of each other
    np.testing.assert_array_equal(
        rd.upslope_cells_from_d8([[5, 1, 0]], [[1, 0, 0]]), [[True, True, False]]
    )


def test_flow_indices_reject_bad_inputs():
    one = np.ones((2, 2))
    for index in (rd.topographic_wetness_index, rd.stream_power_index):
        with pytest.raises(ValueError, match="dimensions"):
            index(one, np.ones((3, 2)))
        with pytest.raises(ValueError, match="positive"):
            index(one, one, cell_size=0)
        for accum, slope in ((-2, 1), (np.nan, 1), (1, -1)):
            with pytest.raises(ValueError, match="must not be negative"):
                index(accum * one, slope * one)
        assert np.isnan(index(-one, one)).all()
        assert np.isnan(index(one, np.nan * one)).all()
    for min_slope in (0, -1, np.nan, np.inf):
        with pytest.raises(ValueError, match="minimum slope"):
            rd.topographic_wetness_index(one, one, min_slope=min_slope)


def test_flow_proportions_from_elsewhere():
    props = np.full((3, 4, 9), -1, dtype=np.float32)
    rd.check_flow_proportions(props)

    # NaN doesn't direct flow, so it can't lead off of the grid
    props[:] = np.nan
    np.testing.assert_array_equal(rd.flow_accumulation(props), np.ones((3, 4)))
    with pytest.raises(ValueError, match="NaN"):
        rd.check_flow_proportions(props)

    props[:] = -1
    props[1, 1, 3] = props[1, 1, 7] = 0.75
    with pytest.raises(ValueError, match="more than 1"):
        rd.check_flow_proportions(props)

    props[:] = -1
    props[1, 1, 5] = props[1, 2, 1] = 1
    with pytest.raises(ValueError, match="loop"):
        rd.flow_accumulation(props)

    for function in (rd.flow_accumulation, rd.check_flow_proportions):
        with pytest.raises(ValueError, match="shape"):
            function(props[:, :, :8])


def test_accumulation_from_d8():
    # Unlike the output of the flow metrics, directions may lead along or off the edge
    flowdirs = [[5, 5, 5], [3, 0, 3], [1, 5, 3]]
    np.testing.assert_array_equal(
        rd.flow_accumulation_from_d8(flowdirs), [[2, 3, 7], [1, 1, 3], [1, 1, 2]]
    )
    with pytest.raises(ValueError, match="loop"):
        rd.flow_accumulation_from_d8([[5, 1]])
    with pytest.raises(ValueError, match="range"):
        rd.flow_accumulation_from_d8([[9, 1]])


def test_d8_from_arcgis():
    arcgis = np.array([[32, 64, 128], [16, 0, 1], [8, 4, 2]])
    np.testing.assert_array_equal(rd.d8_from_arcgis(arcgis), [[2, 3, 4], [1, 0, 5], [8, 7, 6]])
    arcgis[0, 0] = -1
    assert rd.d8_from_arcgis(arcgis, nodata=-1)[0, 0] == 255
    with pytest.raises(ValueError, match="-1"):
        rd.d8_from_arcgis(arcgis)


# --- Terrain attributes ---


def test_slope_and_aspect_match_reference(case):
    dem, valid = case
    dem = with_nodata(dem, valid, -9999)
    cell = (2.5, 4)
    dzdx, dzdy = ref.horn(dem, valid, *cell)
    slope = np.where(valid, np.hypot(dzdx, dzdy), np.nan)
    # Bearing of the downhill direction from the top of the grid
    aspect = np.degrees(np.arctan2(-dzdx, dzdy)) % 360
    aspect = np.where(slope == 0, -1, aspect)
    aspect = np.where(valid, aspect, np.nan)

    result = rd.slope(dem, cell_size=cell, nodata=-9999)
    np.testing.assert_allclose(result, slope, rtol=1e-5, atol=1e-6)
    result = rd.aspect(dem, cell_size=cell, nodata=-9999)
    difference = (result - aspect + 180) % 360 - 180
    np.testing.assert_allclose(difference[valid], 0, atol=1e-3)


@pytest.mark.parametrize(
    "gradient,bearing", (((0, 1), 0), ((-1, 0), 90), ((0, -1), 180), ((1, 0), 270), ((-1, 1), 45))
)
def test_aspect_of_planes(gradient, bearing):
    """Terrain which falls to the right of the grid faces 90 degrees"""
    y, x = np.mgrid[0:5, 0:5]
    aspect = rd.aspect(gradient[0] * x + gradient[1] * y)
    assert aspect[2, 2] % 360 == pytest.approx(bearing)


def test_curvature():
    y, x = (a - 5.0 for a in np.mgrid[0:11, 0:11])
    cell = 2.0

    def attribute(function, dem):
        return function(dem, cell_size=cell)[1:-1, 1:-1]

    # Curvature is -2(D+E)*100 where z=Dx^2+Ey^2 at the centre of the cell, so
    # hills are positive and valleys are negative
    bowl = 0.3 * (cell * x) ** 2 + 0.2 * (cell * y) ** 2
    np.testing.assert_allclose(attribute(rd.curvature, bowl), -100, rtol=1e-4)
    np.testing.assert_allclose(attribute(rd.curvature, -bowl), 100, rtol=1e-4)

    # Planes aren't curved
    for function in (rd.curvature, rd.planform_curvature, rd.profile_curvature):
        np.testing.assert_allclose(attribute(function, 3 * x + 2 * y), 0, atol=1e-4)

    # The curvature of a trough is all in the direction of its slope
    trough = 0.3 * (cell * x) ** 2
    sloped = np.abs(x[1:-1, 1:-1]) > 0
    np.testing.assert_allclose(attribute(rd.planform_curvature, trough)[sloped], 0, atol=1e-4)
    np.testing.assert_allclose(
        np.abs(attribute(rd.profile_curvature, trough)[sloped]), 60, rtol=1e-4
    )


# --- Depression hierarchy and Fill-Spill-Merge ---


def test_deluge_fills_every_depression(case):
    """Given enough rain, water rises to the level to which depressions fill"""
    dem, valid = case
    dem = with_nodata(dem, valid, -9999)
    ocean = ref.edge_mask(dem.shape)
    hierarchy = rd.depression_hierarchy(dem, ocean, nodata=-9999)
    water = rd.fill_spill_merge(dem, hierarchy, np.full(dem.shape, 1e6))
    land = valid & ~ocean
    expected = np.where(land, ref.fill(dem, valid) - dem, 0)
    np.testing.assert_allclose(water, expected, atol=1e-6)


def test_water_is_conserved(case):
    dem, valid = case
    dem = with_nodata(dem, valid, -9999)
    ocean = ref.edge_mask(dem.shape)
    land = valid & ~ocean
    if not land.any():
        pytest.skip("There is no land")
    hierarchy = rd.depression_hierarchy(dem, ocean, nodata=-9999)
    rng = np.random.default_rng(10)
    for scale in (0.01, 0.3, 5):
        before = np.where(land, scale * rng.random(dem.shape), 0)
        after, volumes = rd.fill_spill_merge(dem, hierarchy, before, return_volumes=True)
        assert np.all(after >= -1e-9)
        assert np.all(after <= ref.fill(dem, valid) - dem + 1e-6)
        assert volumes.shape == (len(hierarchy.depressions),)
        lost = volumes[rd.OCEAN]
        assert after.sum() + lost == pytest.approx(before.sum())


def test_water_volumes_are_returned_on_request():
    #     One pit of volume 6 within a rim
    dem = np.array([
        [0, 0, 0, 0, 0],
        [0, 9, 9, 9, 0],
        [0, 9, 3, 9, 0],
        [0, 9, 9, 9, 0],
        [0, 0, 0, 0, 0],
    ], dtype=float)
    hierarchy = rd.depression_hierarchy(dem, ref.edge_mask(dem.shape))
    pit = hierarchy.labels[2, 2]
    water = np.zeros(dem.shape)
    water[2, 2] = 102

    depth = rd.fill_spill_merge(dem, hierarchy, water)
    assert isinstance(depth, np.ndarray)
    assert depth[2, 2] == pytest.approx(6)

    depth, volumes = rd.fill_spill_merge(dem, hierarchy, water, return_volumes=True)
    assert depth[2, 2] == pytest.approx(6)
    assert volumes.dtype == np.float64
    assert volumes.shape == (len(hierarchy.depressions),)
    assert volumes[pit] == pytest.approx(6)
    assert volumes[rd.OCEAN] == pytest.approx(96)

    # Each call starts afresh: the hierarchy doesn't remember the water
    _, again = rd.fill_spill_merge(dem, hierarchy, water, return_volumes=True)
    np.testing.assert_array_equal(volumes, again)
    _, dry = rd.fill_spill_merge(dem, hierarchy, np.zeros(dem.shape), return_volumes=True)
    assert not dry.any()


def test_groundwater_absorbs_water():
    dem = np.random.default_rng(11).random((20, 20))
    hierarchy = rd.depression_hierarchy(dem, ref.edge_mask(dem.shape))
    dry = np.where(ref.edge_mask(dem.shape), 0, -5.0)
    np.testing.assert_array_equal(rd.fill_spill_merge(dem, hierarchy, dry), dry)


def test_hierarchy_structure():
    #     Two pits, separated by a low ridge, within a rim
    row = [9, 5, 1, 5, 2, 5, 9]
    dem = np.full((3, 7), 9.0)
    dem[1] = row
    dem[1, 3] = 4
    hierarchy = rd.depression_hierarchy(dem, ref.edge_mask(dem.shape))
    deps = hierarchy.depressions
    assert len(deps) == 4  # Ocean, two leaves, and their parent
    leaves = [d for d in deps if d.lchild == rd.NO_VALUE and d.dep_label != rd.OCEAN]
    assert sorted(d.pit_elev for d in leaves) == [1, 2]
    assert sorted(d.dep_vol for d in leaves) == [2, 3]
    assert {d.parent for d in leaves} == {deps[-1].dep_label}
    assert deps[-1].dep_vol == sum(9 - z for z in dem[1, 1:-1])
    assert deps[-1].out_elev == 9
    with pytest.raises(IndexError):
        deps[4]


def test_ocean_from_edge():
    dem = np.array(
        [
            [5, 5, 5, 5, 5, 5],
            [0, 0, 5, 0, 5, 5],
            [5, 5, 0, 5, 5, 0],
            [5, 5, 5, 5, 0, 5],
            [5, 0, 5, 5, 5, 5],
            [5, 5, 5, 5, 5, 5],
        ]
    )
    expected = dem == 0
    expected[4, 1] = False  # Surrounded
    np.testing.assert_array_equal(rd.ocean_from_edge(dem, 0), expected)
    expected[5, 3] = True
    dem[5, 3] = 99
    np.testing.assert_array_equal(rd.ocean_from_edge(dem, 0, nodata=99), expected)


# --- Errors ---


@pytest.mark.parametrize(
    "call",
    (
        lambda d: rd.fill_depressions(d[0]),
        lambda d: rd.fill_depressions(d[:0]),
        lambda d: rd.fill_depressions(np.where(d == d[1, 1], np.nan, d)),
        lambda d: rd.fill_depressions(np.where(d == d[1, 1], np.inf, d)),
        lambda d: rd.fill_depressions(d, topology="D6"),
        lambda d: rd.fill_depressions_epsilon(d.astype(int)),
        lambda d: rd.fill_depressions(d.astype(np.uint8), nodata=-1),
        lambda d: rd.fill_depressions(d.astype(np.uint8), nodata=1.5),
        lambda d: rd.fill_depressions(d.astype(np.int16), nodata=np.nan),
        lambda d: rd.fill_depressions(d.astype(np.float32), nodata=1e300),
        lambda d: rd.resolve_flats(d.astype(int)),
        lambda d: rd.flow_proportions_holmgren(d, -1),
        lambda d: rd.flow_proportions_freeman(d, np.nan),
        lambda d: rd.flow_accumulation(d),
        lambda d: rd.flow_accumulation(rd.flow_proportions_d8(d), weights=np.ones((2, 2))),
        lambda d: rd.flow_accumulation(np.ones((4, 4, 9))),
        lambda d: rd.flow_accumulation(np.ones((4, 4))),
        lambda d: rd.slope(d, cell_size=0),
        lambda d: rd.aspect(d, cell_size=(1, -1)),
        lambda d: rd.curvature(d, cell_size=np.nan),
        lambda d: rd.depression_hierarchy(d, np.zeros(d.shape)),
        lambda d: rd.depression_hierarchy(d, np.ones((2, 2))),
        lambda d: rd.perlin_terrain(0, 1),
    ),
)
def test_bad_values(call):
    with pytest.raises(ValueError):
        call(np.random.default_rng(12).random((10, 12)))


def test_bad_types():
    with pytest.raises(TypeError, match="masked"):
        rd.fill_depressions(np.ma.masked_equal(np.ones((3, 3)), 1))
    for dtype in (bool, complex, np.float16, object):
        with pytest.raises(TypeError, match="Unsupported data type"):
            rd.fill_depressions(np.ones((3, 3), dtype=dtype))


def test_slightly_out_of_range_float32_nodata():
    lowest = np.finfo(np.float32).min
    dem = np.full((3, 3), 1, dtype=np.float32)
    dem[1, 1] = lowest
    result = rd.slope(dem, nodata=-3.40282347e38)
    assert np.isnan(result[1, 1])


def test_perlin_terrain():
    a = rd.perlin_terrain(30, 1)
    assert a.shape == (30, 30)
    np.testing.assert_array_equal(a, rd.perlin_terrain(30, 1))
    assert np.any(a != rd.perlin_terrain(30, 2))


def test_show():
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    dem = np.arange(100.0).reshape(10, 10)
    dem[0, 0] = -9999
    limits = rd.show(dem, nodata=-9999, zoom=(1, 3, 1, 3), axes=False, block=False)
    assert 0 < limits["vmin"] < limits["vmax"] < 100
    assert dem[0, 0] == -9999

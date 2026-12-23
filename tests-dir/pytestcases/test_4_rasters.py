import copy
import os
import warnings

import numpy as np
import pygplates
import pytest
from gplately.utils.longitude_convert import (
    to_longitude_positive_360,
    to_longitude_signed_180,
    upwrap_antimeridian_wraparound,
)
from conftest import (
    gplately_merdith_raster,
    gplately_merdith_static_geometries,
    gplately_plate_reconstruction_object,
)
from conftest import gplately_raster_object as graster
from conftest import logger, muller_2019_model, pt_lat, pt_lon

import gplately

logger.info(__name__)
# ========================================= <gplately.Raster> =========================================

""" 
A series of automated tests that ensure GPlately's <DataServer> object collects the 0 and 100 Ma
age grids from Müller et al. (2019) to initialise the <Raster> object. The following 
methods in the object are tested:

    - __init__ 
    - interpolate
    - resample
    - resize
    - fill_NaNs
    - reconstruct
        For the test, the present-day Müller et al. 2019 age grid is reconstructed to its
        configuration at 50 Ma.
"""


def test_longitude_conversions():
    """
    Test the longitude conversion functions in gplately.utils.longitude_convert module.
    The functions tested are:
        - to_longitude_positive_360
        - to_longitude_signed_180
        - upwrap_antimeridian_wraparound
    The tests cover various scenarios, including global and regional grids, with and without duplicate columns, and crossing the antimeridian.
    """
    # Global, no duplicate
    lons = np.array([-180, -90, 0, 90])
    grid = np.array([[1, 2, 3, 4], [5, 6, 7, 8]])
    g, lo = to_longitude_positive_360(grid, lons)
    assert np.allclose(lo, [0, 90, 180, 270])
    assert np.allclose(g, [[3, 4, 1, 2], [7, 8, 5, 6]])

    # Global, duplicate closing column
    lons = np.array([-180, -90, 0, 90, 180])
    grid = np.array([[1, 2, 3, 4, 1], [5, 6, 7, 8, 5]])
    g, lo = to_longitude_positive_360(grid, lons)
    assert np.allclose(lo, [0, 90, 180, 270, 360])
    assert np.allclose(g, [[3, 4, 1, 2, 3], [7, 8, 5, 6, 7]])

    # Regional, on the edge of 0-360, but not crossing the antimeridian
    lons = np.array([-160, -100, -50, 0])
    grid = np.array([[1, 2, 3, 4], [5, 6, 7, 8]])
    g, lo = to_longitude_positive_360(grid, lons)
    assert np.allclose(lo, [200, 260, 310, 360])
    assert np.allclose(g, [[1, 2, 3, 4], [5, 6, 7, 8]])

    # Genuine regional crossing -> raise ValueError
    lons = np.array([-10, 0, 10])
    grid = np.array([[1, 2, 3]])
    with pytest.raises(ValueError):
        to_longitude_positive_360(grid, lons)

    # Regional, no crossing
    lons = np.array([180, 190, 210, 360])
    grid = np.array([[1, 2, 3, 4], [5, 6, 7, 8]])
    g, lo = to_longitude_signed_180(grid, lons)
    assert np.allclose(lo, [-180, -170, -150, 0])
    assert np.allclose(g, [[1, 2, 3, 4], [5, 6, 7, 8]])

    # Global, 0-360 input, no duplicate
    lons = np.array([0, 90, 180, 270])
    grid = np.array([[1, 2, 3, 4], [5, 6, 7, 8]])
    g, lo = to_longitude_signed_180(grid, lons)
    assert np.allclose(lo, [-180, -90, 0, 90])
    assert np.allclose(g, [[3, 4, 1, 2], [7, 8, 5, 6]])

    # Global, 0-360 input, duplicate closing column
    lons = np.array([0, 90, 180, 270, 360])
    grid = np.array([[1, 2, 3, 4, 1], [5, 6, 7, 8, 5]])
    g, lo = to_longitude_signed_180(grid, lons)
    assert np.allclose(lo, [-180, -90, 0, 90, 180])
    assert np.allclose(g, [[3, 4, 1, 2, 3], [7, 8, 5, 6, 7]])

    # Regional crossing -> should error
    lons = np.array([170, 175, 180, 185, 190])
    grid = np.array([[1, 2, 3, 4, 5]])
    with pytest.raises(ValueError):
        to_longitude_signed_180(grid, lons)

    # upwrap_antimeridian_wraparound
    lons = [160, 170, 180, -170, -160]
    unwrapped_lons = upwrap_antimeridian_wraparound(lons)
    assert np.allclose(unwrapped_lons, [160, 170, 180, 190, 200])

    lons = np.array([340, 350, 360, 10, 20])
    unwrapped_lons = upwrap_antimeridian_wraparound(lons)
    assert np.allclose(unwrapped_lons, [-20, -10, 0, 10, 20])


# TEST LINEAR POINT DATA INTERPOLATION (WITH PT. COORDS FROM CONFTEST)
def test_point_interpolation(graster):
    interpolated_points = graster.interpolate(
        pt_lon,
        pt_lat,
        method="linear",
        return_indices=False,
    )
    assert interpolated_points.any(), "Unable to interpolate points"


def test_bilinear_interpolation():
    array = np.array([[0, 1], [1, 2]], dtype=float)
    graster = gplately.Raster(data=array, extent=(0, 1, 0, 1))

    ilon = ilat = 2.0 / 3
    result = 1.0 + 1.0 / 3
    interp = graster.interpolate(ilon, ilat, method="linear")
    assert np.isclose(interp, result), "Linear interpolation in x direction failed"

    # get interpolation coordinates
    interp, (ci, cj) = graster.interpolate(
        ilon, ilat, method="linear", return_indices=True
    )
    assert ci == 1 and cj == 1, "Indices of interpolation are incorrect"


def test_nearest_neighbour_interpolation():
    array = np.array([[0, 1], [1, 2]], dtype=float)
    graster = gplately.Raster(data=array, extent=(0, 1, 0, 1))

    ilon = ilat = 2.0 / 3
    result = 2
    interp = graster.interpolate(ilon, ilat, method="nearest")
    assert np.isclose(interp, result), "Linear interpolation in x direction failed"

    # get interpolation coordinates
    interp, (ci, cj) = graster.interpolate(
        ilon, ilat, method="nearest", return_indices=True
    )
    assert ci == 1 and cj == 1, "Indices of interpolation are incorrect"


def test_clip_by_polygons_rgb_uses_channel_aware_default_fill_value():
    data = np.full((3, 3, 3), 255, dtype=np.uint8)
    raster = gplately.Raster(data=data, extent=(0.0, 2.0, 0.0, 2.0))
    polygon = pygplates.PolygonOnSphere(
        [(0.0, 0.0), (0.0, 1.0), (1.0, 1.0), (1.0, 0.0)]
    )

    clipped = raster.clip_by_polygons([polygon])

    assert np.array_equal(clipped.data[0, 0], [255, 255, 255])
    assert np.array_equal(clipped.data[-1, -1], [0, 0, 0])


def test_clip_by_polygons_preserves_upper_origin():
    data = np.full((3, 3), 255, dtype=np.uint8)
    raster = gplately.Raster(data=data, extent=(0.0, 2.0, 0.0, 2.0), origin="upper")
    polygon = pygplates.PolygonOnSphere(
        [(0.0, 0.0), (0.0, 1.0), (1.0, 1.0), (1.0, 0.0)]
    )

    clipped = raster.clip_by_polygons([polygon], fill_value=0)

    assert clipped.origin == "upper"
    assert clipped.data[-1, 0] == 255
    assert clipped.data[0, -1] == 0


def test_rotate_reference_frames_ignores_masked_fill_values():
    fill_value = np.float64(9.969209968386869e36)
    data = np.linspace(0, 100, 100).reshape(10, 10).astype(float)
    data[3:6, 3:6] = fill_value
    masked_data = np.ma.masked_values(data, fill_value)

    raster = gplately.Raster(data=masked_data, extent=(-180, 180, -90, 90))
    empty_rotation_model = pygplates.FeatureCollection()
    rotated = raster.rotate_reference_frames(
        grid_spacing_degrees=0.5,
        reconstruction_time=0,
        from_rotation_features_or_model=empty_rotation_model,
        to_rotation_features_or_model=empty_rotation_model,
    )
    rotated_data = np.asarray(rotated.data)

    assert not np.any(np.abs(rotated_data) > 1e20)


def test_rotate_reference_frames_defaults_to_input_resolution():
    data = np.arange(24, dtype=float).reshape(4, 6)
    raster = gplately.Raster(data=data, extent=(10.0, 40.0, -20.0, 20.0))
    empty_rotation_model = pygplates.FeatureCollection()

    rotated = raster.rotate_reference_frames(
        reconstruction_time=0,
        from_rotation_features_or_model=empty_rotation_model,
        to_rotation_features_or_model=empty_rotation_model,
    )

    assert rotated.data.shape == raster.data.shape
    assert np.allclose(rotated.extent, raster.extent)


# TEST AGE GRID RESIZING (AT RESOLUTIONS OF RES_X = 1000, RES_Y = 400)
def test_resizing(graster):
    resized_agegrid = graster.resize(1000, 400, return_array=True)
    assert np.shape(resized_agegrid) == (400, 1000), "Unable to rezise"


# TEST THAT RESAMPLED AXES LAND EXACTLY ON THE REQUESTED EXTENT
@pytest.mark.parametrize("spacing", [0.05, 0.1, 0.2, 0.25, 0.5, 1.0])
def test_resample_axis_endpoints_are_exact(spacing):
    """Resampled axes must not drift past the poles or the dateline.

    Building these axes with ``np.arange`` accumulates floating-point error, so a
    0.2-degree global latitude axis used to end at 90.00000000000256 and trip the
    pole-clipping warning in ``sample_grid``.
    """
    raster = gplately.Raster(
        data=np.zeros((181, 361)), extent=(-180.0, 180.0, -90.0, 90.0)
    )

    with warnings.catch_warnings():
        warnings.filterwarnings("error", message="Invalid values encountered in lat")
        resampled = raster.resample(spacing, spacing)

    assert resampled.lats[0] == -90.0 and resampled.lats[-1] == 90.0
    assert resampled.lons[0] == -180.0 and resampled.lons[-1] == 180.0


# TEST FILLING NaNs IN AGE GRIDS
def test_fill_NaNs(graster):
    no_NaNs = graster.fill_NaNs(return_array=True)
    assert not np.isnan(no_NaNs).any(), "Unable to fill NaNs"


def _nearest_valid_by_brute_force(raster, valid):
    """For each invalid cell (in row-major order): the index, among the valid cells, of the nearest one in degrees of
    longitude and latitude, and whether another valid cell is as near."""
    lon_grid, lat_grid = np.meshgrid(raster.lons, raster.lats)
    squared_distances = (lon_grid[~valid][:, None] - lon_grid[valid][None, :]) ** 2 + (
        lat_grid[~valid][:, None] - lat_grid[valid][None, :]
    ) ** 2
    two_nearest = np.argsort(squared_distances, axis=1)[:, :2]
    rows = np.arange(len(squared_distances))
    tie = np.isclose(
        squared_distances[rows, two_nearest[:, 0]],
        squared_distances[rows, two_nearest[:, 1]],
    )
    return two_nearest[:, 0], tie


def _uneven_grid_with_gaps(seed=0):
    # Longitude spacing (10 degrees) differs from latitude spacing (3 degrees), so a fill that measured distance in
    # grid cells rather than degrees would choose other cells.
    rng = np.random.default_rng(seed)
    data = rng.uniform(0, 100, (61, 37))
    valid = rng.random(data.shape) < 0.2
    return data, valid


def test_fill_gaps_nearest():
    data, valid = _uneven_grid_with_gaps()
    data[~valid] = np.nan
    raster = gplately.Raster(data=data, extent=(-180, 180, -90, 90))

    filled = np.asarray(raster.fill_gaps(method="nearest").data)

    nearest, tie = _nearest_valid_by_brute_force(raster, valid)
    assert np.count_nonzero(~tie) > 0.75 * len(tie)
    assert np.array_equal(filled[~valid][~tie], data[valid][nearest][~tie])
    assert np.all(np.isfinite(filled))
    assert np.array_equal(filled[valid], data[valid])


def test_fill_NaNs_as_gplately_2_0():
    # On an equally spaced grid, fill_NaNs() fills as GPlately 2.0's did with fill_raster(), ties included. Here the
    # spacings are 0.1 degrees but differ in their last bits (as an age grid's do): scaling distances by them would
    # resolve thousands of ties differently.
    from gplately.grids._grids import fill_raster

    rng = np.random.default_rng(5)
    data = rng.uniform(0, 100, (181, 361))
    data[rng.random(data.shape) < 0.7] = np.nan
    raster = gplately.Raster(data=data, extent=(-18, 18, -9, 9))

    assert np.array_equal(raster.fill_NaNs(return_array=True), fill_raster(data))


def test_fill_gaps_nearest_irregular_grid():
    # Irregularly spaced longitudes: filled by scipy.interpolate.griddata, which must agree.
    data, valid = _uneven_grid_with_gaps(seed=1)
    data[~valid] = np.nan
    raster = gplately.Raster(data=data, extent=(-180, 180, -90, 90))
    lons = raster.lons.copy()
    lons[1:-1] += np.random.default_rng(2).uniform(-2, 2, lons.size - 2)
    raster.lons = lons

    filled = np.asarray(raster.fill_gaps(method="nearest").data)

    nearest, tie = _nearest_valid_by_brute_force(raster, valid)
    assert np.array_equal(filled[~valid][~tie], data[valid][nearest][~tie])


def test_fill_gaps_nearest_rgb():
    data, valid = _uneven_grid_with_gaps(seed=3)
    image = np.stack([data, 100 - data, data / 2], axis=2).round().astype(np.uint8)
    raster = gplately.Raster(data=image, extent=(-180, 180, -90, 90))

    filled = np.asarray(raster.fill_gaps(method="nearest", valid_mask=valid).data)

    nearest, tie = _nearest_valid_by_brute_force(raster, valid)
    assert filled.dtype == np.uint8
    assert np.array_equal(filled[~valid][~tie], image[valid][nearest][~tie])


def test_fill_gaps_linear_inside_valid_area(monkeypatch):
    # Every gap is inside the valid cells' convex hull (the grid's edges are valid), so linear interpolation fills them
    # all, and the nearest valid cells (which take memory on a large grid) needn't be worked out.
    rng = np.random.default_rng(6)
    data = rng.uniform(0, 100, (21, 41))
    valid = rng.random(data.shape) < 0.5
    valid[[0, -1], :] = True
    valid[:, [0, -1]] = True
    data[~valid] = np.nan
    raster = gplately.Raster(data=data, extent=(-180, 180, -90, 90))

    def not_needed(self, gap_mask):
        raise AssertionError("the nearest valid cells were worked out")

    monkeypatch.setattr(gplately.Raster, "_nearest_valid_cells", not_needed)
    filled = np.asarray(raster.fill_gaps(method="linear").data)

    assert np.all(np.isfinite(filled))


def test_fill_gaps_linear_outside_valid_area():
    # Linear interpolation fills the gaps inside the valid cells' convex hull (here none: it's a block of valid cells),
    # and the nearest valid cell fills the rest.
    data = np.random.default_rng(4).uniform(0, 100, (61, 37))
    valid = np.zeros(data.shape, dtype=bool)
    valid[20:40, 10:20] = True
    data[~valid] = np.nan
    raster = gplately.Raster(data=data, extent=(-180, 180, -90, 90))

    filled = np.asarray(raster.fill_gaps(method="linear").data)

    nearest, tie = _nearest_valid_by_brute_force(raster, valid)
    assert not tie.any()
    assert np.allclose(filled[~valid], data[valid][nearest])


def test_reconstruct(graster):
    graster_downsampled = graster.resample(1.0, 1.0)
    reconstructed_raster = graster_downsampled.reconstruct(50)
    assert np.shape(reconstructed_raster) == np.shape(
        graster_downsampled
    ), "The shape of the reconstructed raster does not match the original raster."

    # test inplace reconstruction with anchor_plate_id=701
    ra = graster_downsampled.copy()
    ra.reconstruct(100, inplace=True, anchor_plate_id=701)
    assert ra.plate_reconstruction is not None
    assert ra.plate_reconstruction.rotation_model
    assert ra.plate_reconstruction.rotation_model.get_default_anchor_plate_id() == 701

    # test return a new Raster obj with anchor_plate_id=701
    ret = graster_downsampled.reconstruct(150, return_array=False, anchor_plate_id=701)
    assert isinstance(ret, gplately.Raster)
    assert ret.plate_reconstruction is not None
    assert ret.plate_reconstruction.rotation_model
    assert ret.plate_reconstruction.rotation_model.get_default_anchor_plate_id() == 701
    assert graster_downsampled.plate_reconstruction is not None
    assert graster_downsampled.plate_reconstruction.rotation_model
    assert (
        graster_downsampled.plate_reconstruction.rotation_model.get_default_anchor_plate_id()
        != 701
    )


@pytest.mark.skipif(
    int(os.getenv("GPLATELY_TEST_LEVEL", 0)) < 1,
    reason="This testcase downloads a large file from Internet and takes long time to finish. Set GPLATELY_TEST_LEVEL higher than 1 to activate it.",
)
def test_reverse_reconstruct(
    gplately_merdith_raster,
    gplately_merdith_static_geometries,
):
    continents = gplately_merdith_static_geometries[1]
    original_data = np.array(gplately_merdith_raster.data)

    gplately_merdith_raster.reconstruct(
        50,
        partitioning_features=continents,
        inplace=True,
    )
    gplately_merdith_raster.reconstruct(
        0,
        partitioning_features=continents,
        inplace=True,
    )
    diff = gplately_merdith_raster.data - original_data
    # RMS error after reconstructing and reverse reconstructing
    # should be fairly small if reconstruction is working well
    rmse = np.sqrt(np.nanmean(diff**2))
    assert rmse < 250.0  # make sure RMSE is within a reasonable limit


@pytest.mark.skipif(
    int(os.getenv("GPLATELY_TEST_LEVEL", 0)) < 1,
    reason="This testcase is computationally heavy and can be slow. Set GPLATELY_TEST_LEVEL>=1 to activate it.",
)
def test_reverse_reconstruct_1(
    graster,
    gplately_muller_static_geometries,
):
    continents = gplately_muller_static_geometries[1]
    original_data = np.array(graster.data)

    graster.reconstruct(
        50,
        partitioning_features=continents,
        inplace=True,
    )
    graster.reconstruct(
        0,
        partitioning_features=continents,
        inplace=True,
    )
    diff = graster.data - original_data
    # RMS error after reconstructing and reverse reconstructing
    # should be fairly small if reconstruction is working well
    rmse = np.sqrt(np.nanmean(diff**2))
    logger.info(f"test_reverse_reconstruct_1: the rmse is {rmse}.")
    assert rmse < 250.0  # make sure RMSE is within a reasonable limit


@pytest.mark.skipif(
    int(os.getenv("GPLATELY_TEST_LEVEL", 0)) < 1,
    reason="No need to run this testcase everytime. Set GPLATELY_TEST_LEVEL>=1 to activate it.",
)
def test_copy(graster):
    new = graster.copy()
    assert np.allclose(new.data, graster.data, equal_nan=True)


@pytest.mark.skipif(
    int(os.getenv("GPLATELY_TEST_LEVEL", 0)) < 1,
    reason="No need to run this testcase everytime. Set GPLATELY_TEST_LEVEL>=1 to activate it.",
)
def test_new(graster):
    new = gplately.Raster(graster)
    assert np.allclose(new.data, graster.data, equal_nan=True)


@pytest.mark.skipif(
    int(os.getenv("GPLATELY_TEST_LEVEL", 0)) < 1,
    reason="No need to run this testcase everytime. Set GPLATELY_TEST_LEVEL>=1 to activate it.",
)
def test_array(graster):
    arr = np.array(graster)
    assert np.allclose(arr, graster.data, equal_nan=True)


@pytest.mark.skipif(
    int(os.getenv("GPLATELY_TEST_LEVEL", 0)) < 1,
    reason="No need to run this testcase everytime. Set GPLATELY_TEST_LEVEL>=1 to activate it.",
)
def test_add(graster):
    data = graster.data
    other = gplately.Raster(data=np.ones_like(graster.data))

    assert np.allclose((graster + 1).data, data + 1, equal_nan=True)
    assert np.allclose((1 + graster).data, 1 + data, equal_nan=True)
    assert isinstance(graster + 1, gplately.Raster)
    assert isinstance(1 + graster, gplately.Raster)
    assert np.allclose(graster + other, data + 1, equal_nan=True)
    assert np.allclose(other + graster, 1 + data, equal_nan=True)


@pytest.mark.skipif(
    int(os.getenv("GPLATELY_TEST_LEVEL", 0)) < 1,
    reason="No need to run this testcase everytime. Set GPLATELY_TEST_LEVEL>=1 to activate it.",
)
def test_sub(graster):
    data = graster.data
    other = gplately.Raster(data=np.ones_like(graster.data))

    assert np.allclose((graster - 1).data, data - 1, equal_nan=True)
    assert np.allclose((1 - graster).data, 1 - data, equal_nan=True)
    assert isinstance(graster - 1, gplately.Raster)
    assert isinstance(1 - graster, gplately.Raster)
    assert np.allclose(graster - other, data - 1, equal_nan=True)
    assert np.allclose(other - graster, 1 - data, equal_nan=True)


@pytest.mark.skipif(
    int(os.getenv("GPLATELY_TEST_LEVEL", 0)) < 1,
    reason="No need to run this testcase everytime. Set GPLATELY_TEST_LEVEL>=1 to activate it.",
)
def test_mul(graster):
    data = graster.data
    other = gplately.Raster(data=np.full_like(graster.data, 2))

    assert np.allclose((graster * 2).data, data * 2, equal_nan=True)
    assert np.allclose((2 * graster).data, 2 * data, equal_nan=True)
    assert isinstance(graster * 2, gplately.Raster)
    assert isinstance(2 * graster, gplately.Raster)
    assert np.allclose(graster * other, data * 2, equal_nan=True)
    assert np.allclose(other * graster, 2 * data, equal_nan=True)


@pytest.mark.skipif(
    int(os.getenv("GPLATELY_TEST_LEVEL", 0)) < 1,
    reason="No need to run this testcase everytime. Set GPLATELY_TEST_LEVEL>=1 to activate it.",
)
def test_truediv(graster):
    data = graster.data
    other = gplately.Raster(data=np.full_like(graster.data, 2))

    assert np.allclose((graster / 2).data, data / 2, equal_nan=True)
    assert np.allclose((2 / graster).data, 2 / data, equal_nan=True)
    assert isinstance(graster / 2, gplately.Raster)
    assert isinstance(2 / graster, gplately.Raster)
    assert np.allclose(graster / other, data / 2, equal_nan=True)
    assert np.allclose(other / graster, 2 / data, equal_nan=True)


@pytest.mark.skipif(
    int(os.getenv("GPLATELY_TEST_LEVEL", 0)) < 1,
    reason="No need to run this testcase everytime. Set GPLATELY_TEST_LEVEL>=1 to activate it.",
)
def test_floordiv(graster):
    data = graster.data
    other = gplately.Raster(data=np.full_like(graster.data, 2))

    assert np.allclose((graster // 2).data, data // 2, equal_nan=True)
    assert np.allclose((2 // graster).data, 2 // data, equal_nan=True)
    assert isinstance(graster // 2, gplately.Raster)
    assert isinstance(2 // graster, gplately.Raster)
    assert np.allclose(graster // other, data // 2, equal_nan=True)
    assert np.allclose(other // graster, 2 // data, equal_nan=True)


@pytest.mark.skipif(
    int(os.getenv("GPLATELY_TEST_LEVEL", 0)) < 1,
    reason="No need to run this testcase everytime. Set GPLATELY_TEST_LEVEL>=1 to activate it.",
)
@pytest.mark.filterwarnings("ignore:invalid value", "ignore:divide by zero")
def test_mod(graster):
    data = graster.data.astype(np.int_)
    graster.data = data

    other = gplately.Raster(data=np.full_like(graster.data, 2))

    assert np.allclose((graster % 2).data, data % 2, equal_nan=True)
    assert np.allclose((2 % graster).data, 2 % data, equal_nan=True)
    assert isinstance(graster % 2, gplately.Raster)
    assert isinstance(2 % graster, gplately.Raster)
    assert np.allclose(graster % other, data % 2, equal_nan=True)
    assert np.allclose(other % graster, 2 % data, equal_nan=True)


@pytest.mark.skipif(
    int(os.getenv("GPLATELY_TEST_LEVEL", 0)) < 1,
    reason="No need to run this testcase everytime. Set GPLATELY_TEST_LEVEL>=1 to activate it.",
)
@pytest.mark.filterwarnings("ignore:invalid value", "ignore:divide by zero")
def test_pow(graster):
    graster = graster.copy()
    data = graster.data
    data = data + np.nanmin(data)
    data = data / np.nanmax(data)
    graster.data = data

    other = gplately.Raster(data=np.full_like(graster.data, 2))

    assert np.allclose((graster**2).data, data**2, equal_nan=True)
    assert np.allclose((2**graster), 2**data, equal_nan=True)
    assert isinstance(graster**2, gplately.Raster)
    assert isinstance(2**graster, gplately.Raster)
    assert np.allclose(graster**other, data**2, equal_nan=True)
    assert np.allclose(other**graster, 2**data, equal_nan=True)


# ========================================= <gplately.grids.rasterise> =========================================


def test_rasterise_geometries_as_well_as_features():
    # Given anything but features, 'rasterise' falls back to geometries when pyGPlates raises
    # 'pygplates.ArgumentError'. Each form of the same polygon should rasterise to the same grid.
    # (If 'rasterise' doesn't catch the error, the geometry and reconstructed geometry raise it.)
    polygon = pygplates.PolygonOnSphere([(-10, -20), (-10, 20), (10, 20), (10, -20)])
    feature = pygplates.Feature()
    feature.set_geometry(polygon)
    reconstructed = []
    pygplates.reconstruct(
        [feature], pygplates.RotationModel(pygplates.Feature()), reconstructed, 0.0
    )
    assert len(reconstructed) == 1

    grids = [
        gplately.grids.rasterise(features, key=1.0, shape=(91, 181))
        for features in ([feature], [polygon], reconstructed)
    ]
    filled = np.isfinite(grids[0])
    assert 0 < filled.sum() < filled.size
    for grid in grids[1:]:
        np.testing.assert_array_equal(np.isfinite(grid), filled)


# ========================================= <gplately.grids.sample_grid> =========================================


def _smooth_field(lon, lat):
    """A field that is periodic in longitude and differs between the poles."""
    return 50.0 * np.cos(np.radians(lon)) + 20.0 * np.sin(np.radians(2 * lon)) + lat


def _plain_sample(lon, lat, grid, extent, order):
    """Interpolation between the nodes of `grid`, with nothing done at its edges: what
    sample_grid() gives for points within the grid."""
    from scipy.ndimage import map_coordinates

    dx = (extent[1] - extent[0]) / (grid.shape[1] - 1)
    dy = (extent[3] - extent[2]) / (grid.shape[0] - 1)
    coords = np.vstack(((lat - extent[2]) / dy, (lon - extent[0]) / dx))
    return map_coordinates(grid, coords, order=order, mode="nearest")


@pytest.mark.parametrize("order", [0, 1])
def test_sample_grid_within_a_grid_is_plain_interpolation(order):
    """Whatever the grid (global or regional, stored south or north first), at points
    within it."""
    from gplately.grids import sample_grid

    rng = np.random.default_rng(4)
    lon = rng.uniform(-179.9, 179.9, 5000)
    lat = rng.uniform(-89.9, 89.9, 5000)
    grid = rng.uniform(0.0, 100.0, (37, 73))
    grid[:, -1] = grid[:, 0]
    extent = (-180.0, 180.0, -90.0, 90.0)
    expected = _plain_sample(lon, lat, grid, extent, order)
    np.testing.assert_array_equal(sample_grid(lon, lat, grid, method=order), expected)
    # Stored north first (the same, but for the rounding of the points' rows).
    for kwargs in ({"extent": (-180, 180, 90, -90)}, {"origin": "upper"}):
        np.testing.assert_allclose(
            sample_grid(lon, lat, grid[::-1], method=order, **kwargs),
            expected,
            rtol=1e-11,
        )
    # A scalar point, and the indices of the nearest nodes.
    assert sample_grid(lon[0], lat[0], grid, method=order) == expected[0]
    values, (rows, columns) = sample_grid(
        lon, lat, grid, method=order, return_indices=True
    )
    np.testing.assert_array_equal(values, expected)
    np.testing.assert_array_equal(rows, np.rint((lat + 90.0) / 5.0))
    np.testing.assert_array_equal(columns, np.rint((lon + 180.0) / 5.0))
    # A regional grid, at points within it.
    region = (20.0, 80.0, -30.0, 10.0)
    regional = rng.uniform(0.0, 100.0, (9, 13))
    lon, lat = rng.uniform(20.0, 80.0, 2000), rng.uniform(-30.0, 10.0, 2000)
    np.testing.assert_array_equal(
        sample_grid(lon, lat, regional, method=order, extent=region),
        _plain_sample(lon, lat, regional, region, order),
    )


@pytest.mark.parametrize("order", [1, 3])
def test_sample_grid_wraps_a_gridline_registered_global_grid_in_longitude_only(order):
    """Its first and last columns are the same meridian, and its first and last rows the
    poles. It was sampled as wrapping after one more column, and round the poles too."""
    from gplately.grids import sample_grid

    grid_lon, grid_lat = np.linspace(-180, 180, 361), np.linspace(-90, 90, 181)
    grid = _smooth_field(*np.meshgrid(grid_lon, grid_lat))
    rng = np.random.default_rng(5)
    # (Away from the poles, where a spline is not as close to the field: see below.)
    lat = rng.uniform(-85.0, 85.0, 4000)

    # A point is found whatever its longitude (it was a column out, 360 degrees on).
    for lon in (rng.uniform(180.0, 540.0, 4000), rng.uniform(-540.0, -180.0, 4000)):
        np.testing.assert_allclose(
            sample_grid(lon, lat, grid, method=order),
            _smooth_field(lon, lat),
            atol=0.01,
        )
    # As it is on longitudes of 0 to 360.
    lon = rng.uniform(-180.0, 180.0, 4000)
    np.testing.assert_allclose(
        sample_grid(
            lon,
            lat,
            _smooth_field(*np.meshgrid(np.linspace(0, 360, 361), grid_lat)),
            method=order,
            extent=(0, 360, -90, 90),
        ),
        _smooth_field(lon, lat),
        atol=0.01,
    )
    # Nothing is interpolated across a pole: beside the North Pole the values are those
    # of the north (a spline took in rows from beside the South Pole, 180 degrees of
    # latitude away).
    lat = rng.uniform(89.0, 90.0, 4000)
    np.testing.assert_allclose(
        sample_grid(lon, lat, grid, method=order), _smooth_field(lon, lat), atol=0.2
    )


def test_sample_grid_last_row_and_column_do_not_take_nan_from_the_first():
    """At a node of the last row, the row "after" it was the first row (the other pole),
    with no weight: but no weight times NaN is NaN."""
    from gplately.grids import sample_grid

    grid_lon, grid_lat = np.linspace(-180, 180, 37), np.linspace(-90, 90, 19)
    lon, lat = np.meshgrid(grid_lon, grid_lat)
    grid = _smooth_field(lon, lat)
    grid[0, :] = np.nan  # the South Pole
    sampled = sample_grid(lon, lat, grid)
    np.testing.assert_array_equal(sampled[-1], grid[-1])
    np.testing.assert_array_equal(np.isnan(sampled), np.isnan(grid))


@pytest.mark.parametrize("order", [0, 1, 3])
def test_sample_grid_pixel_registered_global_grid(order):
    """Its columns wrap after the last (which is a cell from the first, across the
    dateline), and its first and last rows are half a cell from the poles: a point between
    takes the row's value. Each pole had the mean of the two rows."""
    from gplately.grids import sample_grid

    grid_lon, grid_lat = np.arange(-179.5, 180, 1.0), np.arange(-89.5, 90, 1.0)
    grid = _smooth_field(*np.meshgrid(grid_lon, grid_lat))
    extent = (grid_lon[0], grid_lon[-1], grid_lat[0], grid_lat[-1])
    rng = np.random.default_rng(6)
    lon, lat = rng.uniform(-180.0, 180.0, 6000), rng.uniform(-90.0, 90.0, 6000)
    # Points on the dateline and at the poles themselves, too.
    lon[:4], lat[:4] = [180.0, -180.0, 0.0, 0.0], [0.0, 0.0, 90.0, -90.0]
    sampled = sample_grid(lon, lat, grid, method=order, extent=extent)
    # To within the half cell of latitude a pole is from the last row (and for the nearest
    # node, half a cell either way).
    tolerance = 1.5 if order == 0 else 0.51
    np.testing.assert_allclose(sampled, _smooth_field(lon, lat), atol=tolerance)
    if order:
        # Across the dateline it is interpolated between the last column and the first.
        across = np.abs(lon) > 179.5
        between = np.abs(lat) < 89.0
        assert across.sum() > 10
        np.testing.assert_allclose(
            sampled[across & between],
            _smooth_field(lon, lat)[across & between],
            atol=0.03,
        )
    # Longitudes 360 degrees on.
    np.testing.assert_allclose(
        sample_grid(lon + 360.0, lat, grid, method=order, extent=extent),
        sampled,
        atol=1e-9,
    )


def test_sample_grid_global_grid_with_32_bit_coordinates():
    """A grid's coordinates are often stored as 32-bit numbers, and 179.95 or 89.95 is then
    out by more than the rounding of 64-bit ones: the grid must still be seen to go all
    the way round, and to reach the poles."""
    from gplately.grids import sample_grid

    grid_lon = np.linspace(-179.95, 179.95, 3600).astype("float32")
    grid_lat = np.linspace(-89.95, 89.95, 1800).astype("float32")
    grid = _smooth_field(
        *np.meshgrid(
            np.linspace(-179.95, 179.95, 3600), np.linspace(-89.95, 89.95, 1800)
        )
    )
    extent = tuple(
        float(c) for c in (grid_lon[0], grid_lon[-1], grid_lat[0], grid_lat[-1])
    )
    lon = np.array([180.0, -180.0, 0.0, 0.0, 179.99, 12.34])
    lat = np.array([0.0, 0.0, 90.0, -90.0, 89.99, -56.78])
    sampled = sample_grid(lon, lat, grid, extent=extent)
    np.testing.assert_allclose(sampled, _smooth_field(lon, lat), atol=0.06)
    # And without a repeated column, on longitudes of 0 to 359.9.
    grid_lon = np.linspace(0.0, 359.9, 3600).astype("float32")
    grid = _smooth_field(
        *np.meshgrid(np.linspace(0.0, 359.9, 3600), np.linspace(-90, 90, 181))
    )
    lon = np.array([359.95, -0.05, 180.0, -180.0])
    np.testing.assert_allclose(
        sample_grid(
            lon, np.zeros(4), grid, extent=(0.0, float(grid_lon[-1]), -90.0, 90.0)
        ),
        _smooth_field(lon, np.zeros(4)),
        atol=1e-3,
    )


@pytest.mark.parametrize("method", ["nearest", "linear", "cubic"])
def test_sample_grid_a_point_with_no_coordinate_has_no_value(method):
    """The nearest node to NaN was the first."""
    from gplately.grids import sample_grid

    grid = _smooth_field(
        *np.meshgrid(np.linspace(-180, 180, 37), np.linspace(-90, 90, 19))
    )
    lon = np.array([np.nan, 10.0, np.nan, 10.0])
    lat = np.array([10.0, np.nan, np.nan, 10.0])
    for kwargs in ({}, {"nearest_where_nan": True}):
        sampled = sample_grid(lon, lat, grid, method=method, **kwargs)
        np.testing.assert_array_equal(np.isnan(sampled), [True, True, True, False])
    np.testing.assert_array_equal(
        np.isnan(gplately.Raster(data=grid).interpolate(lon, lat, method=method)),
        [True, True, True, False],
    )


def test_sample_grid_has_no_values_outside_a_regional_grid():
    """A grid that does not span the globe was repeated all over it."""
    from gplately.grids import sample_grid

    # 0 to 90 E, 0 to 40 N, every 10 degrees; each node's value is its longitude + latitude.
    extent = (0.0, 90.0, 0.0, 40.0)
    grid = np.add.outer(np.arange(0.0, 41.0, 10.0), np.arange(0.0, 91.0, 10.0))
    lon, lat = np.meshgrid(np.linspace(-180, 180, 37), np.linspace(-90, 90, 19))
    inside = (lon >= 0) & (lon <= 90) & (lat >= 0) & (lat <= 40)
    assert inside.sum() == 50

    for method in ("nearest", "linear", "cubic"):
        sampled = sample_grid(lon, lat, grid, method=method, extent=extent)
        np.testing.assert_array_equal(np.isfinite(sampled), inside)
        np.testing.assert_allclose(sampled[inside], (lon + lat)[inside], atol=1e-9)

    # Within half a cell of its edge a point takes the edge's value; further out, none.
    np.testing.assert_array_equal(
        sample_grid(
            np.array([-4.9, -5.2, 94.9, 95.2, 45.0, 45.0, 45.0, 45.0]),
            np.array([20.0, 20.0, 20.0, 20.0, 44.9, 45.2, -4.9, -5.2]),
            grid,
            extent=extent,
        ),
        [20.0, np.nan, 110.0, np.nan, 85.0, np.nan, 45.0, np.nan],
    )
    # Longitudes are periodic: the same points, 360 degrees on.
    np.testing.assert_array_equal(
        sample_grid(
            np.array([405.0, -315.0, 500.0]), np.full(3, 20.0), grid, extent=extent
        ),
        [65.0, 65.0, np.nan],
    )
    # A region across the dateline, on longitudes that run on below -180.
    np.testing.assert_array_equal(
        sample_grid(
            np.array([170.0, 180.0, -180.0, -170.0, 140.0, 0.0]),
            np.full(6, 20.0),
            np.add.outer(np.arange(0.0, 41.0, 10.0), np.arange(-210.0, -149.0, 10.0)),
            extent=(-210.0, -150.0, 0.0, 40.0),
        ),
        [-170.0, -160.0, -160.0, -150.0, np.nan, np.nan],
    )
    # Stored north first.
    np.testing.assert_array_equal(
        np.isfinite(sample_grid(lon, lat, grid[::-1], extent=(0.0, 90.0, 40.0, 0.0))),
        inside,
    )

    # The nearest nodes' indices are within the grid.
    _, (rows, columns) = sample_grid(lon, lat, grid, extent=extent, return_indices=True)
    assert rows.min() == 0 and rows.max() == 4
    assert columns.min() == 0 and columns.max() == 9

    # A grid of integers, which has no NaN: its own type at points within it, as before,
    # and floating-point numbers if any is outside.
    integers = grid.astype(int)
    within = sample_grid(
        np.array([10.0, 20.0]), np.array([10.0, 30.0]), integers, extent=extent
    )
    assert within.dtype == integers.dtype
    np.testing.assert_array_equal(within, [20, 50])
    np.testing.assert_array_equal(
        sample_grid(
            np.array([10.0, 200.0]), np.array([10.0, 10.0]), integers, extent=extent
        ),
        [20.0, np.nan],
    )


def test_sample_grid_takes_the_nearest_node_where_interpolation_has_no_value():
    """Linear interpolation gives NaN beside a node that is NaN: a band around every area
    of a grid with no data. ``nearest_where_nan`` gives a point a value wherever its nearest
    node has one."""
    from gplately.grids import sample_grid

    rng = np.random.default_rng(7)
    grid = rng.uniform(0.0, 100.0, (19, 37))
    grid[rng.uniform(size=grid.shape) < 0.3] = np.nan
    grid[:, -1] = grid[:, 0]
    lon, lat = rng.uniform(-180.0, 180.0, 5000), rng.uniform(-90.0, 90.0, 5000)

    linear = sample_grid(lon, lat, grid)
    nearest = sample_grid(lon, lat, grid, method="nearest")
    sampled = sample_grid(lon, lat, grid, nearest_where_nan=True)
    assert np.isnan(linear).sum() > np.isnan(nearest).sum() > 0
    np.testing.assert_array_equal(sampled, np.where(np.isnan(linear), nearest, linear))
    # A masked array's masked values are no value either.
    masked = np.ma.masked_invalid(grid)
    masked.data[masked.mask] = -9999.0
    np.testing.assert_array_equal(
        sample_grid(lon, lat, masked, nearest_where_nan=True), sampled
    )
    # It changes nothing for the nearest node, nor where there is no NaN.
    np.testing.assert_array_equal(
        sample_grid(lon, lat, grid, method="nearest", nearest_where_nan=True), nearest
    )
    full = np.nan_to_num(grid)
    np.testing.assert_array_equal(
        sample_grid(lon, lat, full, nearest_where_nan=True), sample_grid(lon, lat, full)
    )


def test_sample_grid_images_keep_their_data_type():
    from gplately.grids import sample_grid

    rng = np.random.default_rng(8)
    image = rng.integers(0, 255, (19, 37, 3)).astype("u1")
    image[:, -1] = image[:, 0]
    lon, lat = rng.uniform(-180.0, 180.0, 500), rng.uniform(-90.0, 90.0, 500)
    sampled = sample_grid(lon, lat, image, method="nearest")
    assert sampled.shape == (500, 3) and sampled.dtype == image.dtype
    rows, columns = np.rint((lat + 90.0) / 10.0).astype(int), np.rint(
        (lon + 180.0) / 10.0
    ).astype(int)
    np.testing.assert_array_equal(sampled, image[rows, columns])
    assert sample_grid(lon, lat, image).dtype == image.dtype


def test_sample_grid_rounds_to_the_nearest_integer():
    """Interpolated values were cut off to integers rather than rounded: rounding in the
    coordinates made 104.99999 of 105, and so 104, even at the grid's own nodes."""
    from gplately.grids import sample_grid

    lon, lat = np.linspace(-180.0, 180.0, 3601), np.array([-90.0, 0.0, 90.0])
    grid = np.tile(np.arange(3601, dtype=np.int16), (3, 1))
    point_lon = -180.0 + 0.3 * np.arange(1201)
    for method in ("nearest", "linear", "cubic"):
        values = sample_grid(point_lon, 0.0, grid, method=method)
        assert values.dtype == np.int16
        # (The dateline is not smooth, which a spline makes something of.)
        within = slice(20, -20) if method == "cubic" else slice(None)
        np.testing.assert_array_equal(values[within], np.arange(0, 3601, 3)[within])

    # The same integers where a point is outside the grid, though as floating-point numbers.
    region, extent = np.array([[0, 10], [0, 10]], dtype=np.uint8), (0, 10, 0, 10)
    np.testing.assert_array_equal(
        sample_grid(np.array([2.6, 50.0]), np.array([5.0, 5.0]), region, extent=extent),
        [3.0, np.nan],
    )
    # A spline that goes beyond the integers there are stops at them (-3 was 253).
    step = np.repeat(np.array([[0, 0, 0, 0, 255, 255, 255, 255]], np.uint8), 8, axis=0)
    values = sample_grid(
        np.linspace(0.0, 7.0, 71), 3.5, step, method="cubic", extent=(0, 7, 0, 7)
    )
    assert values.dtype == np.uint8
    assert (values[:31] < 30).all() and (values[40:] > 225).all()


def test_raster_interpolate_is_sample_grid():
    """Raster.interpolate() had a copy of the sampling, with the same wrapping."""
    from gplately.grids import sample_grid

    rng = np.random.default_rng(9)
    lon, lat = rng.uniform(-180.0, 180.0, 2000), rng.uniform(-90.0, 90.0, 2000)

    # A global raster, lower and upper origin.
    data = _smooth_field(
        *np.meshgrid(np.linspace(-180, 180, 73), np.linspace(-90, 90, 37))
    )
    for raster, grid, extent in (
        (gplately.Raster(data=data), data, (-180, 180, -90, 90)),
        (
            gplately.Raster(data=data[::-1], origin="upper"),
            data[::-1],
            (-180, 180, 90, -90),
        ),
    ):
        for method in ("nearest", "linear", "cubic"):
            np.testing.assert_array_equal(
                raster.interpolate(lon, lat, method=method),
                sample_grid(lon, lat, grid, method=method, extent=extent),
            )
        values, indices = raster.interpolate(lon, lat, return_indices=True)
        expected, expected_indices = sample_grid(
            lon, lat, grid, extent=extent, return_indices=True
        )
        np.testing.assert_array_equal(values, expected)
        np.testing.assert_array_equal(indices, expected_indices)

    # A regional raster has no values outside it (it was repeated over the globe).
    regional = gplately.Raster(
        data=np.add.outer(np.arange(0.0, 41.0, 10.0), np.arange(0.0, 91.0, 10.0)),
        extent=(0, 90, 0, 40),
    )
    np.testing.assert_array_equal(
        regional.interpolate(
            np.array([45.0, 45.0, 200.0]), np.array([20.0, 80.0, 20.0])
        ),
        [65.0, np.nan, np.nan],
    )
    # Latitudes a hair past a pole (rounding) are still clipped without a warning.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        gplately.Raster(data=data).interpolate(
            np.array([0.0]), np.array([90.0 + 1e-10])
        )


@pytest.mark.parametrize("inplace", [False, True])
def test_resample_has_no_value_outside_a_regional_raster(inplace):
    """The last column at 14 is outside a raster that ends at 13. A raster of integers
    became one of floating-point numbers there only in place, and otherwise had zeros.
    """
    data = np.arange(1, 13, dtype=np.int16).reshape(3, 4)
    extent = (10.0, 13.0, 1.0, 3.0)
    raster = gplately.Raster(data, extent=extent)
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # "invalid value encountered in cast"
        resampled = raster.resample(2.0, 2.0, inplace=inplace)
    assert (resampled is raster) == inplace
    assert resampled.extent == (10.0, 14.0, 1.0, 3.0)
    np.testing.assert_array_equal(resampled.data, [[1, 3, np.nan], [9, 11, np.nan]])

    # Integers stay integers where there is a value everywhere.
    raster = gplately.Raster(data, extent=extent)
    resampled = raster.resample(1.0, 2.0, inplace=inplace)
    assert resampled.data.dtype == np.int16
    np.testing.assert_array_equal(resampled.data, data[::2])

    # An image stays an image (its colours would be 0 to 1 in one of floating-point numbers).
    for channels in (3, 4):
        image = np.full((3, 4, channels), 200, dtype=np.uint8)
        resampled = gplately.Raster(image, extent=extent).resample(
            2.0, 2.0, inplace=inplace
        )
        assert resampled.data.dtype == np.uint8
        np.testing.assert_array_equal(resampled.data[:, :2], 200)
        np.testing.assert_array_equal(resampled.data[:, 2], 0)


# ========================================= <gplately.read_netcdf_grid> =========================================


def _write_grid_with_fill_value(
    path, lon, lat, values, missing, fill_value, dtype="f8"
):
    import netCDF4

    with netCDF4.Dataset(str(path), "w") as cdf:
        cdf.createDimension("lon", len(lon))
        cdf.createDimension("lat", len(lat))
        cdf.createVariable("lon", "f8", ("lon",))[:] = lon
        cdf.createVariable("lat", "f8", ("lat",))[:] = lat
        z = cdf.createVariable("z", dtype, ("lat", "lon"), fill_value=fill_value)
        z[:, :] = np.ma.masked_array(values, mask=missing)
    return str(path)


@pytest.mark.parametrize("fill_value", [-9999.0, None, np.nan])
@pytest.mark.parametrize("longitudes", ["-180 to 180", "0 to 360"])
def test_read_netcdf_grid_has_nan_under_the_mask(tmp_path, fill_value, longitudes):
    """A file's missing values come back masked, with the file's fill value (-9999, or
    netCDF's default 9.97e36) in the data under the mask: which np.asarray() returns, and
    most arithmetic uses. They are NaN there now, and still masked."""
    lon = (
        np.linspace(-180.0, 180.0, 37)
        if longitudes == "-180 to 180"
        else np.linspace(0.0, 360.0, 37)
    )
    lat = np.linspace(-90.0, 90.0, 19)
    values = np.add.outer(lat, np.abs(np.linspace(-180.0, 180.0, 37)))
    missing = np.zeros(values.shape, dtype=bool)
    missing[5:8, 10:20] = True
    missing[5:8, 0] = missing[5:8, -1] = True
    filename = _write_grid_with_fill_value(
        tmp_path / "grid.nc", lon, lat, values, missing, fill_value
    )

    grid = gplately.read_netcdf_grid(filename)
    plain = np.asarray(grid)
    assert np.isnan(plain).sum() == missing.sum()
    assert np.nanmax(plain) < 1000.0 and np.nanmin(plain) > -1000.0
    if longitudes == "-180 to 180":
        # Not realigned: the mask is the file's, and the values are untouched.
        assert np.ma.isMaskedArray(grid)
        np.testing.assert_array_equal(np.ma.getmaskarray(grid), missing)
        np.testing.assert_array_equal(plain[~missing], values[~missing])
        np.testing.assert_array_equal(np.isnan(grid.filled()), missing)
        assert grid.count() == (~missing).sum()


def test_read_netcdf_grid_realigned_keeps_its_mask(tmp_path):
    """A grid on longitudes of 0 to 360 is realigned to -180 to 180, with its mask."""
    lon = np.arange(5.0, 360.0, 10.0)
    lat = np.arange(-85.0, 90.0, 10.0)
    values = np.full((lat.size, lon.size), 80.0)
    missing = np.zeros(values.shape, dtype=bool)
    missing[5:8, 10:20] = True
    missing[3, 0] = True  # at 5 E ...
    missing[4, -1] = True  # ... at 355 E
    missing[9, 17] = True  # and at 175 E, the last column once realigned
    for fill_value in (-9999.0, None):
        filename = _write_grid_with_fill_value(
            tmp_path / "grid.nc", lon, lat, values, missing, fill_value
        )
        grid, grid_lon, _ = gplately.read_netcdf_grid(filename, return_grids=True)
        assert np.ma.isMaskedArray(grid)
        np.testing.assert_array_equal(grid_lon, np.arange(-175.0, 180.0, 10.0))
        # The columns as they were, 185 E first: masked where missing, with NaN under it.
        realigned = np.hstack([missing[:, 18:], missing[:, :18]])
        np.testing.assert_array_equal(np.ma.getmaskarray(grid), realigned)
        np.testing.assert_array_equal(np.isnan(np.asarray(grid)), realigned)
        np.testing.assert_array_equal(np.isnan(grid.filled()), realigned)


def _wave(lon, lat):
    """A field on the globe, the same 360 degrees of longitude on."""
    lon, lat = (np.radians(np.asarray(x, dtype=float)) for x in (lon, lat))
    return 100.0 * np.cos(lat) * np.cos(lon - 0.5) + 50.0 * np.sin(lat)


def _write_wave(path, lon, lat, dtype="f8"):
    values = _wave(*np.meshgrid(lon, lat))
    return _write_grid_with_fill_value(
        path, lon, lat, values, np.zeros(values.shape, dtype=bool), None, dtype
    )


@pytest.mark.parametrize(
    "file_lon, expected_lon",
    [
        # Global: 0 to 360, without 360, and starting elsewhere.
        (np.arange(0.0, 361.0, 10.0), np.arange(-180.0, 181.0, 10.0)),
        (np.arange(0.0, 360.0, 10.0), np.arange(-180.0, 181.0, 10.0)),
        (np.arange(-30.0, 331.0, 10.0), np.arange(-180.0, 181.0, 10.0)),
        # Global with no column at 180: pixel-registered, and with a repeated column. (A
        # column was put in at -180, half a cell before the next.)
        (np.arange(5.0, 360.0, 10.0), np.arange(-175.0, 180.0, 10.0)),
        (np.arange(-5.0, 356.0, 10.0), np.arange(-175.0, 180.0, 10.0)),
        # 0.1 degree pixels at 32 bits, which are not quite evenly spaced.
        (
            np.arange(0.05, 360.0, 0.1).astype(np.float32),
            np.linspace(-179.95, 179.95, 3600),
        ),
        # Regional, all beyond 180, and starting there. (The second got a column at 180 too.)
        (np.arange(200.0, 301.0, 10.0), np.arange(-160.0, -59.0, 10.0)),
        (np.arange(180.0, 301.0, 10.0), np.arange(-180.0, -59.0, 10.0)),
        # Regional across the dateline. (It was in two pieces, at either end of -180 to 180.)
        (np.arange(100.0, 201.0, 10.0), np.arange(100.0, 201.0, 10.0)),
        (np.arange(105.0, 200.0, 10.0), np.arange(105.0, 200.0, 10.0)),
        # Regional across Greenwich, stored as two pieces: in one. (It got a column at -180.)
        (
            np.concatenate(
                (np.arange(0.0, 101.0, 10.0), np.arange(260.0, 360.0, 10.0))
            ),
            np.arange(-100.0, 101.0, 10.0),
        ),
        # Regional across both, so stored as two pieces too.
        (
            np.concatenate((np.arange(0.0, 191.0, 10.0), [340.0, 350.0])),
            np.arange(-20.0, 191.0, 10.0),
        ),
        (
            np.concatenate(([0.0, 10.0], np.arange(100.0, 360.0, 10.0))),
            np.arange(100.0, 371.0, 10.0),
        ),
    ],
)
@pytest.mark.parametrize("north_first", [False, True])
def test_read_netcdf_grid_realigns_longitudes(
    tmp_path, file_lon, expected_lon, north_first
):
    """Longitudes beyond 180 are put between -180 and 180 where the grid is in one piece
    there, evenly spaced, and every value stays at its own longitude and latitude."""
    lat = np.arange(-40.0, 41.0, 20.0)
    filename = _write_wave(
        tmp_path / "grid.nc", file_lon, lat[::-1] if north_first else lat
    )
    grid, grid_lon, grid_lat = gplately.read_netcdf_grid(filename, return_grids=True)
    np.testing.assert_allclose(grid_lon, expected_lon, atol=2e-5)
    np.testing.assert_array_equal(grid_lat, lat)
    np.testing.assert_allclose(
        grid, _wave(*np.meshgrid(grid_lon, grid_lat)), atol=1e-10
    )


@pytest.mark.parametrize(
    "file_lon", [np.arange(0.5, 360.0), np.arange(0.0, 361.0), np.arange(-179.5, 180.0)]
)
def test_global_grids_read_and_sampled_at_their_own_longitudes(tmp_path, file_lon):
    """The extent of a grid as read_netcdf_grid() returns it is all sample_grid() needs. (A
    pixel-registered grid on 0 to 360 was up to half a cell out: 0.6 here.)"""
    from gplately.grids import sample_grid

    filename = _write_wave(tmp_path / "grid.nc", file_lon, np.arange(-90.0, 91.0))
    grid, lon, lat = gplately.read_netcdf_grid(filename, return_grids=True)
    rng = np.random.default_rng(0)
    point_lon, point_lat = rng.uniform(-180, 360, 2000), rng.uniform(-90, 90, 2000)
    np.testing.assert_allclose(
        sample_grid(
            point_lon, point_lat, grid, extent=(lon[0], lon[-1], lat[0], lat[-1])
        ),
        _wave(point_lon, point_lat),
        atol=0.02,
    )


def test_regional_grid_across_the_dateline_read_and_sampled(tmp_path):
    from gplately.grids import sample_grid

    filename = _write_wave(
        tmp_path / "grid.nc", np.arange(100.0, 201.0), np.arange(-40.0, 41.0)
    )
    grid, lon, lat = gplately.read_netcdf_grid(filename, return_grids=True)
    # (-150 is 210, and 0 is on the other side of the globe.)
    point_lon = np.array([100.0, 150.0, 180.0, -180.0, 190.0, -170.0, -150.0, 0.0])
    expected = np.where(np.arange(8) < 6, _wave(point_lon, 0.0), np.nan)
    np.testing.assert_allclose(
        sample_grid(
            point_lon, np.zeros(8), grid, extent=(lon[0], lon[-1], lat[0], lat[-1])
        ),
        expected,
        atol=1e-10,
    )
    # Resampled as it is read, too.
    grid, lon, lat = gplately.read_netcdf_grid(
        filename, return_grids=True, resample=(5.0, 5.0)
    )
    np.testing.assert_array_equal(lon, np.arange(100.0, 201.0, 5.0))
    np.testing.assert_allclose(grid, _wave(*np.meshgrid(lon, lat)), atol=1e-10)


@pytest.mark.parametrize("spacing", [None, 5.0])
@pytest.mark.parametrize(
    "file_lon, file_lat, extent",
    [
        # As the command always labelled its output.
        (np.arange(0.0, 361.0), np.arange(-90.0, 91.0), (-180, 180, -90, 90)),
        # North first: written upside down.
        (np.arange(-180.0, 181.0), np.arange(90.0, -91.0, -1.0), (-180, 180, 90, -90)),
        # Regional, and pixel-registered: stretched over the globe.
        (np.arange(10.0, 51.0), np.arange(-40.0, 1.0), (10, 50, -40, 0)),
        (np.arange(100.0, 201.0), np.arange(-40.0, 1.0), (100, 200, -40, 0)),
        (
            np.arange(2.5, 360.0, 5),
            np.arange(-87.5, 90, 5),
            (-177.5, 177.5, -87.5, 87.5),
        ),
    ],
)
def test_regrid_command_keeps_the_coordinates(
    tmp_path, file_lon, file_lat, extent, spacing
):
    """'gplately regrid' wrote every grid as if its extent were -180 to 180 and -90 to 90."""
    import netCDF4

    from gplately.commands.regrid import _batch_regrid_netcdf4

    filename = _write_wave(tmp_path / "in.nc", file_lon, file_lat)
    _batch_regrid_netcdf4(
        filename,
        str(tmp_path / "out.nc"),
        resample=None if spacing is None else (spacing, spacing),
    )
    with netCDF4.Dataset(str(tmp_path / "out.nc")) as cdf:
        lon, lat, values = (np.asarray(cdf[name][:]) for name in ("lon", "lat", "z"))
    if spacing is not None:
        assert np.diff(lon) == pytest.approx(spacing)
        # (Resampling puts the south first.)
        extent = (*extent[:2], *sorted(extent[2:]))
    np.testing.assert_allclose((lon[0], lon[-1], lat[0], lat[-1]), extent)
    np.testing.assert_allclose(values, _wave(*np.meshgrid(lon, lat)), atol=1e-10)


@pytest.mark.parametrize("spacing", [0.25, 0.5, 5.0])
@pytest.mark.parametrize(
    "file_lon, file_lat",
    [
        (np.arange(0.5, 360.0), np.arange(-89.5, 90.0)),
        (np.arange(-179.5, 180.0), np.arange(-89.5, 90.0)),
        (np.arange(-179.5, 180.0), np.arange(89.5, -90.0, -1.0)),
        (np.arange(-180.0, 180.0), np.arange(-90.0, 91.0)),
    ],
)
def test_global_grids_resampled_as_they_are_read_are_still_global(
    tmp_path, file_lon, file_lat, spacing
):
    """A pixel-registered global grid was resampled at nodes from its first to its last (from
    -179.5 to 179.5): at a finer spacing, that leaves a gap of several cells at the dateline
    and the poles. It is another pixel-registered grid now, that spans the globe."""
    from gplately.grids import sample_grid

    filename = _write_wave(tmp_path / "grid.nc", file_lon, file_lat)
    grid, lon, lat = gplately.read_netcdf_grid(
        filename, return_grids=True, resample=(spacing, spacing)
    )
    assert np.diff(lon) == pytest.approx(spacing)
    assert np.diff(lat) == pytest.approx(spacing)
    assert lon.size == 360 / spacing
    if file_lat.size == 180:
        assert (lon[0], lat[0]) == (-180 + spacing / 2, -90 + spacing / 2)
        assert (lon[-1], lat[-1]) == (180 - spacing / 2, 90 - spacing / 2)
    else:
        assert (lon[0], lat[0], lat[-1]) == (-180.0, -90.0, 90.0)
    # Each node has the value of the nearest node of the grid read, a cell away at most.
    np.testing.assert_allclose(grid, _wave(*np.meshgrid(lon, lat)), atol=2.0)
    everywhere = sample_grid(
        np.linspace(-180.0, 180.0, 50),
        np.linspace(-90.0, 90.0, 50),
        grid,
        extent=(lon[0], lon[-1], lat[0], lat[-1]),
    )
    assert np.isfinite(everywhere).all()


def _regrid(*arguments):
    """'gplately regrid' with these arguments."""
    import argparse

    from gplately.commands import regrid

    parser = argparse.ArgumentParser()
    regrid.add_parser(parser.add_subparsers())
    args = parser.parse_args(["regrid", *(str(argument) for argument in arguments)])
    args.func(args)


@pytest.mark.parametrize("jobs", [(), ("-j", 1), ("-j", 2)])
def test_regrid_command_on_a_directory(tmp_path, jobs):
    """The output directory did not have to exist for one grid, but did for a directory of
    them; and '-j' was refused by multiprocessing, as a string."""
    (tmp_path / "in").mkdir()
    for name in ("a.nc", "b.nc"):
        _write_wave(
            tmp_path / "in" / name, np.arange(10.0, 51.0), np.arange(-40.0, 1.0)
        )
    _regrid(tmp_path / "in", tmp_path / "out", *jobs)
    for name in ("a.nc", "b.nc"):
        grid, lon, lat = gplately.read_netcdf_grid(
            str(tmp_path / "out" / name), return_grids=True
        )
        assert (lon[0], lon[-1], lat[0], lat[-1]) == (10.0, 50.0, -40.0, 0.0)
        np.testing.assert_allclose(grid, _wave(*np.meshgrid(lon, lat)), atol=1e-10)


def test_regrid_command_rounds_only_floating_point_grids(tmp_path):
    """netCDF refuses to round integers to a number of significant digits: it said only
    "NetCDF: Invalid argument"."""
    lon, lat = np.arange(10.0, 51.0), np.arange(-40.0, 1.0)
    values = np.arange(41 * 41).reshape(41, 41)
    for name, integers in (("mask", values % 2), ("integers", values)):
        filename = _write_grid_with_fill_value(
            tmp_path / f"{name}.nc", lon, lat, integers, False, None, dtype="i4"
        )
        _regrid(filename, tmp_path / f"{name}_out.nc", "-d", 2)
        grid = gplately.read_netcdf_grid(str(tmp_path / f"{name}_out.nc"))
        np.testing.assert_array_equal(np.asarray(grid), integers)
    _regrid(
        _write_wave(tmp_path / "wave.nc", lon, lat), tmp_path / "wave_out.nc", "-d", 2
    )
    grid = np.asarray(gplately.read_netcdf_grid(str(tmp_path / "wave_out.nc")))
    expected = _wave(*np.meshgrid(lon, lat))
    assert 0 < np.max(np.abs(grid - expected) / np.abs(expected)) < 0.05


def test_regrid_command_refuses_unevenly_spaced_grids(tmp_path):
    """The coordinates written are evenly spaced: this region across the dateline, stored at
    either end of -180 to 180, was stretched over the globe."""
    lon = np.concatenate((np.arange(-180.0, -159.0), np.arange(100.0, 181.0)))
    filename = _write_wave(tmp_path / "grid.nc", lon, np.arange(-40.0, 1.0))
    with pytest.raises(ValueError, match="not evenly spaced"):
        _regrid(filename, tmp_path / "out.nc")
    assert not (tmp_path / "out.nc").exists()


def test_read_netcdf_grid_leaves_integer_grids_as_they_are(tmp_path):
    lon, lat = np.linspace(-180.0, 180.0, 37), np.linspace(-90.0, 90.0, 19)
    values = np.arange(19 * 37).reshape(19, 37) % 7
    missing = np.zeros(values.shape, dtype=bool)
    missing[5:8, 10:20] = True
    filename = _write_grid_with_fill_value(
        tmp_path / "grid.nc", lon, lat, values, missing, -1, dtype="i4"
    )
    grid = gplately.read_netcdf_grid(filename)
    assert np.issubdtype(grid.dtype, np.integer)
    np.testing.assert_array_equal(np.ma.getmaskarray(grid), missing)
    np.testing.assert_array_equal(np.asarray(grid)[~missing], values[~missing])
    np.testing.assert_array_equal(np.asarray(grid)[missing], -1)

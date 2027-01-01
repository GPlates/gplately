import copy
import logging
import os
import warnings
from contextlib import nullcontext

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
        with warnings.catch_warnings():
            warnings.simplefilter("error")  # (NaN can be cast to anything)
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
        grid, grid_lon, _ = gplately.read_netcdf_grid(
            filename, return_grids=True, realign=True
        )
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
    grid, grid_lon, grid_lat = gplately.read_netcdf_grid(
        filename, return_grids=True, realign=True
    )
    np.testing.assert_allclose(grid_lon, expected_lon, atol=2e-5)
    np.testing.assert_array_equal(grid_lat, lat)
    np.testing.assert_allclose(
        grid, _wave(*np.meshgrid(grid_lon, grid_lat)), atol=1e-10
    )


def test_read_netcdf_grid_keeps_the_coordinates_of_the_file(tmp_path):
    """As in GPlately 2.0, unless asked to realign them. (For a while it always realigned.)"""
    for lons, lats in (
        (np.arange(0.0, 361.0, 10.0), np.arange(-90.0, 91.0, 10.0)),
        (np.arange(5.0, 360.0, 10.0), np.arange(85.0, -90.0, -10.0)),
        (np.arange(200.0, 301.0, 10.0), np.arange(-40.0, 41.0, 10.0)),
    ):
        filename = _write_wave(tmp_path / "grid.nc", lons, lats)
        grid, grid_lons, grid_lats = gplately.read_netcdf_grid(
            filename, return_grids=True
        )
        np.testing.assert_array_equal(grid_lons, lons)
        np.testing.assert_array_equal(grid_lats, lats)
        np.testing.assert_array_equal(grid, _wave(*np.meshgrid(lons, lats)))
    # Realigned, the south is first, whatever the longitudes were.
    filename = _write_wave(tmp_path / "grid.nc", np.arange(-20.0, 21.0), lats[::-1])
    grid, grid_lons, grid_lats = gplately.read_netcdf_grid(
        filename, return_grids=True, realign=True
    )
    np.testing.assert_array_equal(grid_lats, lats)
    np.testing.assert_array_equal(grid, _wave(*np.meshgrid(grid_lons, lats)))


@pytest.mark.parametrize("realign", [False, True])
@pytest.mark.parametrize(
    "file_lon", [np.arange(0.5, 360.0), np.arange(0.0, 361.0), np.arange(-179.5, 180.0)]
)
def test_global_grids_read_and_sampled_at_their_own_longitudes(
    tmp_path, file_lon, realign
):
    """The extent of a grid as read_netcdf_grid() returns it is all sample_grid() needs. (A
    pixel-registered grid on 0 to 360 was up to half a cell out: 0.6 here.)"""
    from gplately.grids import sample_grid

    filename = _write_wave(tmp_path / "grid.nc", file_lon, np.arange(-90.0, 91.0))
    grid, lon, lat = gplately.read_netcdf_grid(
        filename, return_grids=True, realign=realign
    )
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
        (np.arange(-180.0, 181.0), np.arange(-90.0, 91.0), (-180, 180, -90, 90)),
        # On 0 to 360: moved to -180 to 180.
        (np.arange(0.0, 361.0), np.arange(-90.0, 91.0), (0, 360, -90, 90)),
        # North first: written upside down.
        (np.arange(-180.0, 181.0), np.arange(90.0, -91.0, -1.0), (-180, 180, 90, -90)),
        # Regional, and pixel-registered: stretched over the globe.
        (np.arange(10.0, 51.0), np.arange(-40.0, 1.0), (10, 50, -40, 0)),
        (np.arange(100.0, 201.0), np.arange(-40.0, 1.0), (100, 200, -40, 0)),
        (
            np.arange(2.5, 360.0, 5),
            np.arange(-87.5, 90, 5),
            (2.5, 357.5, -87.5, 87.5),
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
    west = np.floor(file_lon[0])  # -180 or 0
    if file_lat.size == 180:
        assert (lon[0], lat[0]) == (west + spacing / 2, -90 + spacing / 2)
        assert (lon[-1], lat[-1]) == (west + 360 - spacing / 2, 90 - spacing / 2)
    else:
        assert (lon[0], lat[0], lat[-1]) == (west, -90.0, 90.0)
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


def test_regrid_command_with_an_unevenly_spaced_grid(tmp_path):
    """This region across the dateline, stored at either end of -180 to 180, was stretched
    over the globe: the coordinates written were evenly spaced, whatever they were."""
    lon = np.concatenate((np.arange(-180.0, -159.0), np.arange(100.0, 181.0)))
    lat = np.array([-40.0, -20.0, -10.0, 0.0])
    filename = _write_wave(tmp_path / "grid.nc", lon, lat)
    _regrid(filename, tmp_path / "out.nc")
    grid, out_lon, out_lat = gplately.read_netcdf_grid(
        str(tmp_path / "out.nc"), return_grids=True
    )
    np.testing.assert_array_equal(out_lon, lon)
    np.testing.assert_array_equal(out_lat, lat)
    np.testing.assert_allclose(grid, _wave(*np.meshgrid(lon, lat)), atol=1e-10)
    # Resampled, it is in one piece, with the values of the nearest nodes.
    _regrid(filename, tmp_path / "resampled.nc", "-r", 5)
    grid, out_lon, out_lat = gplately.read_netcdf_grid(
        str(tmp_path / "resampled.nc"), return_grids=True
    )
    np.testing.assert_allclose(out_lon, np.arange(100.0, 201.0, 5.0))
    np.testing.assert_allclose(out_lat, np.arange(-40.0, 1.0, 5.0))
    np.testing.assert_allclose(
        grid[[0, 4, 6, 8]], _wave(*np.meshgrid(out_lon, lat)), atol=1e-10
    )


@pytest.mark.parametrize("attribute", ["_FillValue", "missing_value"])
def test_read_netcdf_grid_keeps_values_near_the_missing_value(tmp_path, attribute):
    """Everything within 10% of it was taken to be missing: with -9999, all depths of more than
    9000 metres or so."""
    import netCDF4

    depths = np.array([[-8000.0, -9100.0, -9998.0], [-9999.0, -10500.0, -10994.0]])
    filename = str(tmp_path / "grid.nc")
    with netCDF4.Dataset(filename, "w") as cdf:
        for name, values in (("lon", [0.0, 1.0, 2.0]), ("lat", [0.0, 1.0])):
            cdf.createDimension(name, len(values))
            cdf.createVariable(name, "f8", (name,))[:] = values
        fill_value = -9999.0 if attribute == "_FillValue" else None
        z = cdf.createVariable("z", "f4", ("lat", "lon"), fill_value=fill_value)
        if attribute == "missing_value":
            z.missing_value = -9999.0
        z[:] = depths
    expected = np.where(depths == -9999.0, np.nan, depths)
    np.testing.assert_array_equal(
        np.asarray(gplately.read_netcdf_grid(filename)), expected
    )
    np.testing.assert_array_equal(gplately.Raster(filename).data, expected)


@pytest.mark.parametrize("fill_value", [None, np.nan, -9999.0, 1e35])
@pytest.mark.parametrize("dtype", [np.float32, np.float64])
@pytest.mark.parametrize("masked", [False, True])
def test_missing_values_survive_lossy_compression(tmp_path, fill_value, dtype, masked):
    """netCDF writes NaN as zero if it rounds data to a number of significant digits: the
    continents of an age grid saved like that were 0 Ma."""
    lons, lats = np.arange(-180.0, 181.0, 10.0), np.arange(-90.0, 91.0, 10.0)
    data = 1000.0 + _wave(*np.meshgrid(lons, lats)).astype(dtype)
    missing = np.zeros(data.shape, dtype=bool)
    missing[5:9, 10:20] = True
    data[missing] = np.nan
    grid = np.ma.masked_invalid(data) if masked else data
    filename = str(tmp_path / "grid.nc")
    gplately.write_netcdf_grid(
        filename, grid, significant_digits=3, fill_value=fill_value
    )
    for saved in (gplately.read_netcdf_grid(filename), gplately.Raster(filename).data):
        saved = np.asarray(saved)
        np.testing.assert_array_equal(np.isnan(saved), missing)
        np.testing.assert_allclose(saved[~missing], data[~missing], rtol=5e-3)
    # (The caller's array is left alone.)
    np.testing.assert_array_equal(np.isnan(np.asarray(data)), missing)

    gplately.Raster(data, lons=lons, lats=lats).save_to_netcdf4(
        filename, significant_digits=3
    )
    np.testing.assert_array_equal(np.isnan(gplately.Raster(filename).data), missing)
    if not masked:
        with pytest.raises(ValueError, match="NaN"):
            gplately.write_netcdf_grid(
                filename, data, significant_digits=3, fill_value=False
            )


@pytest.mark.parametrize("missing_value", [-9999.0, 1e35, 1e20, -1e30, -11000.0])
@pytest.mark.parametrize("digits", [2, 3, 6])
def test_missing_values_rounded_by_gplately_2_0(tmp_path, missing_value, digits):
    """It wrote only a ``missing_value`` attribute, so lossy compression rounded the missing
    values with the rest."""
    import netCDF4

    data = np.array([[-8000.0, missing_value], [missing_value, 3000.0], [10.0, 20.0]])
    filename = str(tmp_path / "grid.nc")
    with netCDF4.Dataset(filename, "w") as cdf:
        for name, size in (("lon", 2), ("lat", 3)):
            cdf.createDimension(name, size)
            cdf.createVariable(name, "f8", (name,))[:] = np.arange(size)
        z = cdf.createVariable(
            "z",
            "f4",
            ("lat", "lon"),
            significant_digits=digits,
            quantize_mode="GranularBitRound",
        )
        z.missing_value = np.float32(missing_value)
        z[:] = data
    for saved in (gplately.read_netcdf_grid(filename), gplately.Raster(filename).data):
        np.testing.assert_array_equal(
            np.isnan(np.asarray(saved)), data == missing_value
        )


@pytest.mark.parametrize("dtype, digits", [("f4", 7), ("f4", 20), ("f8", 16)])
def test_more_significant_digits_than_a_grid_has(tmp_path, dtype, digits):
    """It was an error of netCDF. (For the first, only of recent versions.)"""
    grid = np.random.default_rng(0).normal(size=(19, 37)).astype(dtype)
    grid[3, 4] = np.nan
    filename = str(tmp_path / "grid.nc")
    gplately.write_netcdf_grid(filename, grid, significant_digits=digits)
    saved = gplately.read_netcdf_grid(filename)
    assert saved.dtype == grid.dtype
    np.testing.assert_array_equal(saved, grid)
    # The fill value that it uses is what this says.
    assert np.isnan(gplately.grids.default_netcdf_fill_value(grid, digits))
    assert gplately.grids.default_netcdf_fill_value(grid, 3) > 1e36


def _write_as_gplately_2_0(filename, stored, actual_range, mode="GranularBitRound"):
    """Write a lossy grid of the values that netCDF would store (which is not rounded again)."""
    import netCDF4

    with netCDF4.Dataset(filename, "w") as cdf:
        for name, size in zip(("lat", "lon"), stored.shape):
            cdf.createDimension(name, size)
            cdf.createVariable(name, "f8", (name,))[:] = np.arange(size)
        z = cdf.createVariable("z", stored.dtype, ("lat", "lon"))
        z.missing_value = np.array(np.nan, dtype=stored.dtype)
        z.actual_range = actual_range
        if mode is not None:
            z.setncattr(f"_Quantize{mode}NumberOfSignificantDigits", np.int32(3))
        z[:] = stored


@pytest.mark.parametrize("dtype", ["f4", "f8"])
@pytest.mark.parametrize(
    "stored, actual_range, is_missing",
    [
        # An age grid. (netCDF stores np.nan as -0.0.)
        ([0.0, -0.0, 1e-30, 100.0], (0.0, 100.0), [False, True, False, False]),
        ([-5.0, -0.0, 0.0, 100.0], (-5.0, 100.0), [False, True, False, False]),
        # Depths: no zero is one, whatever its sign.
        ([-3000.0, -0.0, 0.0, -5.0], (-3000.0, -5.0), [False, True, True, False]),
        ([3000.0, -0.0, 0.0, 5.0], (5.0, 3000.0), [False, True, True, False]),
        # Zero is the highest value.
        ([-3000.0, -0.0, 0.0, -5.0], (-3000.0, 0.0), [False, True, False, False]),
        # An age grid multiplied by -1, in which they can't be told from the real zeros.
        ([-100.0, -0.0, 0.0, -5.0], (-100.0, -0.0), [False] * 4),
    ],
)
def test_missing_values_lost_by_gplately_2_0(
    tmp_path, dtype, stored, actual_range, is_missing
):
    """It wrote NaN as the missing value of lossy grids, which netCDF made zeros: continents of
    the age grids that it made were 0 Ma."""
    filename = str(tmp_path / "grid.nc")
    stored = np.array([stored, stored], dtype=dtype)

    def missing():
        in_grid, in_raster = (
            np.isnan(np.ma.filled(grid, np.nan))
            for grid in (
                gplately.read_netcdf_grid(filename),
                gplately.Raster(filename).data,
            )
        )
        np.testing.assert_array_equal(in_grid, in_raster)
        return in_grid

    _write_as_gplately_2_0(filename, stored, actual_range)
    np.testing.assert_array_equal(missing(), [is_missing, is_missing])

    # The other ways to round data keep NaN, and so does no rounding.
    for mode in ("BitGroom", "BitRound", None):
        _write_as_gplately_2_0(filename, stored, actual_range, mode)
        assert not missing().any()


@pytest.mark.parametrize("digits", [2, 3])
def test_values_near_the_fill_value_survive_lossy_compression(tmp_path, digits):
    """netCDF rounds the data but not the cells that are the fill value, so nothing near it is
    taken as missing. (Only a value that is rounded to it is.)"""
    data = np.array([[-9800.0, -9900.0, np.nan], [-9950.0, -10040.0, -10100.0]])
    filename = str(tmp_path / "grid.nc")
    gplately.write_netcdf_grid(
        filename, data, significant_digits=digits, fill_value=-9999.0
    )
    for saved in (gplately.read_netcdf_grid(filename), gplately.Raster(filename).data):
        np.testing.assert_array_equal(np.isnan(np.asarray(saved)), np.isnan(data))


@pytest.mark.parametrize("fill_value", [None, np.nan, -9999.0])
@pytest.mark.parametrize("significant_digits", [None, 2])
@pytest.mark.parametrize("masked", [False, True])
def test_write_netcdf_grid_with_no_values(
    tmp_path, fill_value, significant_digits, masked
):
    data = np.full((3, 4), np.nan, dtype=np.float32)
    filename = str(tmp_path / "grid.nc")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        gplately.write_netcdf_grid(
            filename,
            np.ma.masked_invalid(data) if masked else data,
            significant_digits=significant_digits,
            fill_value=fill_value,
        )
    assert np.isnan(np.asarray(gplately.read_netcdf_grid(filename))).all()


def test_infinite_values_are_missing_in_lossy_compression(tmp_path):
    """netCDF writes them as zeros."""
    filename = str(tmp_path / "grid.nc")
    gplately.write_netcdf_grid(
        filename, np.array([[np.inf, 1.0], [-np.inf, 2.0]]), significant_digits=3
    )
    grid = np.asarray(gplately.read_netcdf_grid(filename))
    np.testing.assert_array_equal(np.isnan(grid), [[True, False], [True, False]])


def test_write_netcdf_grid_takes_any_sequence_as_extent(tmp_path):
    filename = str(tmp_path / "grid.nc")
    for extent in ((10, 40, -10, 10), [10, 40, -10, 10], np.array([10, 40, -10, 10])):
        gplately.write_netcdf_grid(filename, np.zeros((3, 4)), extent)
        assert gplately.Raster(filename).extent == (10, 40, -10, 10)


@pytest.mark.parametrize("dtype", ["f4", "f8", "i2", "i1"])
def test_grids_resampled_as_they_are_read_keep_their_data_type(tmp_path, dtype):
    """They were all 64-bit floating-point: a grid is read as a masked array, and that was what
    sample_grid() made of any."""
    from gplately.grids import sample_grid

    lons, lats = np.arange(-180.0, 181.0, 10.0), np.arange(-90.0, 91.0, 10.0)
    values = np.random.default_rng(0).integers(0, 2 if dtype == "i1" else 100, (19, 37))
    fill_value = -127 if dtype == "i1" else None  # (bytes have no default one)
    for missing in (False, values == 1):
        filename = _write_grid_with_fill_value(
            tmp_path / "grid.nc", lons, lats, values, missing, fill_value, dtype=dtype
        )
        expected = gplately.read_netcdf_grid(filename).dtype
        if missing is not False and not np.issubdtype(expected, np.floating):
            expected = np.dtype(float)  # (for NaN)
        for change in (dict(resample=(5.0, 5.0)), dict(resize=(73, 37))):
            assert gplately.read_netcdf_grid(filename, **change).dtype == expected
    # Any masked array, of which it keeps the type and the values under the mask.
    grid = np.ma.masked_array(np.ones((19, 37), dtype=np.float32), mask=False)
    grid[3, 4] = np.ma.masked
    sampled = sample_grid(lons, np.full(37, lats[3]), grid, method="nearest")
    assert sampled.dtype == np.float32
    np.testing.assert_array_equal(np.isnan(sampled), np.arange(37) == 4)
    assert np.ma.getdata(grid)[3, 4] == 1.0


def test_sample_grid_takes_return_indices_by_position():
    """As in GPlately 2.0."""
    from gplately.grids import sample_grid

    grid = np.arange(12.0).reshape(3, 4)
    value, (row, column) = sample_grid(
        12.0, 1.0, grid, "nearest", (10, 13, 0, 2), None, True
    )
    assert (value, row, column) == (6.0, 1, 2)


@pytest.mark.parametrize("num_lats", [3, 5])
def test_read_netcdf_grid_with_a_row_for_each_longitude(tmp_path, num_lats):
    import xarray as xr

    lons, lats = np.arange(3.0), np.arange(float(num_lats))
    data = _wave(*np.meshgrid(lons, lats))
    filename = str(tmp_path / "grid.nc")
    xr.DataArray(
        data.T, coords={"lon": lons, "lat": lats}, dims=("lon", "lat"), name="z"
    ).to_netcdf(filename)
    np.testing.assert_array_equal(gplately.read_netcdf_grid(filename), data)
    np.testing.assert_array_equal(gplately.Raster(filename).data, data)


@pytest.mark.parametrize(
    "names", [("lon", "lat"), ("Longitude", "LATITUDE"), ("a", "b")]
)
@pytest.mark.parametrize("order", [(0, 1, 2), (2, 0, 1), (0, 2, 1)])
def test_raster_from_a_file_with_coordinates_not_named_after_its_dimensions(
    tmp_path, two_plate_model, names, order
):
    """Such as lon(nx) and lat(ny). It was taken to be global, as if it had none."""
    import netCDF4

    lons, lats = np.arange(100.0, 161.0, 5.0), np.arange(-40.0, 41.0, 5.0)
    values = _wave(*np.meshgrid(lons, lats))
    for dimensions, others in (
        (("ny", "nx"), ()),
        (("nx", "ny"), ()),
        # With other variables for the dimensions: their numbers, say.
        (("ny", "nx"), ("ny", "nx")),
        (("y", "x"), ("y", "x")),
    ):
        filename = str(tmp_path / f"{dimensions[0]}{len(others)}.nc")
        row, column = sorted(dimensions, key=lambda name: "x" in name)
        with netCDF4.Dataset(filename, "w") as cdf:
            cdf.createDimension(column, len(lons))
            cdf.createDimension(row, len(lats))
            for name in others:
                size = len(cdf.dimensions[name])
                cdf.createVariable(name, "f8", (name,))[:] = np.arange(size)
            variables = [
                (names[0], (column,), lons),
                (names[1], (row,), lats),
                ("z", dimensions, values if dimensions[0] == row else values.T),
            ]
            for index in order:
                name, its_dimensions, data = variables[index]
                cdf.createVariable(name, "f8", its_dimensions)[:] = data
        options = {}
        if names[0] == "a":
            options = dict(x_dimension_name=names[0], y_dimension_name=names[1])
        raster = gplately.Raster(filename, **options)
        assert raster.extent == (100.0, 160.0, -40.0, 40.0)
        np.testing.assert_allclose(raster.data, values)
        grid = gplately.read_netcdf_grid(filename, return_grids=True, **options)
        for found, expected in zip(grid, (values, lons, lats)):
            np.testing.assert_allclose(found, expected)
        if not options:
            picture = _plot_grid_from_netcdf(
                tmp_path, two_plate_model, "cartopy", filename
            )
            is_drawn = np.isfinite(picture[len(picture) // 2])
            assert is_drawn.mean() * 360.0 == pytest.approx(65.0, abs=2.0)


@pytest.mark.parametrize("in_a_file", [False, True])
def test_raster_from_a_data_array_with_other_longitudes_than_of_its_columns(
    tmp_path, in_a_file
):
    """Those of each cell, or of a single place."""
    import xarray as xr

    lons, lats = np.arange(100.0, 161.0, 5.0), np.arange(-40.0, 41.0, 5.0)
    values = _wave(*np.meshgrid(lons, lats))
    of_each_cell = [(("y", "x"), array) for array in np.meshgrid(lons, lats)]
    for filename, others in (("a.nc", of_each_cell), ("b.nc", (3.0, 4.0))):
        data_array = xr.DataArray(
            values,
            coords={"y": lats, "x": lons, **dict(zip(("lon", "lat"), others))},
            dims=("y", "x"),
            name="z",
        )
        if in_a_file:
            data_array.to_netcdf(tmp_path / filename)
            data_array = str(tmp_path / filename)
        raster = gplately.Raster(data_array)
        assert raster.extent == (100.0, 160.0, -40.0, 40.0)
        np.testing.assert_allclose(raster.data, values)
        if in_a_file:
            grid = gplately.read_netcdf_grid(data_array, return_grids=True)
            for found, expected in zip(grid, (values, lons, lats)):
                np.testing.assert_allclose(found, expected)


def test_square_grid_whose_coordinates_share_a_dimension(tmp_path):
    """Which of its dimensions is which cannot be told: it was taken to have a row for each
    longitude."""
    import netCDF4

    lons, lats = np.arange(100.0, 161.0, 5.0), np.arange(-40.0, 21.0, 5.0)
    values = _wave(*np.meshgrid(lons, lats))
    filename = str(tmp_path / "square.nc")
    with netCDF4.Dataset(filename, "w") as cdf:
        cdf.createDimension("n", len(lons))
        cdf.createVariable("lon", "f8", ("n",))[:] = lons
        cdf.createVariable("lat", "f8", ("n",))[:] = lats
        cdf.createVariable("z", "f8", ("n", "n"))[:] = values
    np.testing.assert_allclose(gplately.read_netcdf_grid(filename), values)
    np.testing.assert_allclose(gplately.Raster(filename).data, values)


@pytest.mark.parametrize("step", [1, -1])
def test_read_netcdf_grid_realigns_longitudes_that_wrap(tmp_path, step):
    """A region was in two pieces, at either end of -180 to 180, and looked like a global grid."""
    lats = np.arange(-40.0, 41.0, 5.0)
    for lons in (np.arange(100.0, 261.0, 5.0), np.arange(0.0, 356.0, 5.0)):
        wrapped = np.where(lons > 180.0, lons - 360.0, lons)[::step]
        filename = _write_wave(tmp_path / f"{step}{lons[0]}.nc", wrapped, lats)
        grid, new_lons, _ = gplately.read_netcdf_grid(filename, True, realign=True)
        expected = lons if lons[0] == 100.0 else np.arange(-180.0, 181.0, 5.0)
        np.testing.assert_allclose(new_lons, expected)
        np.testing.assert_allclose(grid, _wave(*np.meshgrid(expected, lats)))


def test_names_that_the_grids_module_exports():
    """Not what it uses of other modules, which could not be renamed after a release."""
    import gplately.grids

    from_elsewhere = {
        name
        for name, value in vars(gplately.grids).items()
        if getattr(value, "__module__", "").startswith(
            ("gplately.lib", "gplately.utils")
        )
        and not name.startswith("_")
    }
    assert from_elsewhere == set()


def test_raster_from_a_file_that_cannot_be_read(tmp_path):
    """The error was that the raster has no dimensions."""
    with pytest.raises(FileNotFoundError, match="none.nc"):
        gplately.Raster(str(tmp_path / "none.nc"))
    (tmp_path / "text.nc").write_text("not a grid")
    with pytest.raises(Exception) as error:
        gplately.Raster(tmp_path / "text.nc")
    assert "dimension" not in str(error.value) and "0D" not in str(error.value)


@pytest.mark.parametrize("coordinates", ["none", "other names", "only latitudes"])
def test_raster_from_a_file_with_no_longitudes_and_latitudes(tmp_path, coordinates):
    """It was taken to be global: a region was stretched over the globe."""
    import xarray as xr

    lons, lats = np.arange(100.0, 161.0, 5.0), np.arange(-40.0, 41.0, 5.0)
    values = _wave(*np.meshgrid(lons, lats))
    coords = {
        "none": {},
        "other names": {"nav_lat": ("j", lats), "nav_lon": ("i", lons)},
        "only latitudes": {"lat": ("j", lats)},
    }[coordinates]
    filename = tmp_path / "grid.nc"
    xr.DataArray(values, coords, ("j", "i"), "z").to_netcdf(filename)
    for name in (filename, str(filename)):
        for options in (
            {},
            {"extent": "global"},
            {"lats": lats},
            {"x_dimension_name": "nav_long", "y_dimension_name": "nav_lat"},
            {"resample": (1.0, 1.0)},
        ):
            with pytest.raises(ValueError, match="Cannot find the longitudes and lat"):
                gplately.Raster(name, **options)
    with pytest.raises(ValueError):
        gplately.read_netcdf_grid(filename)
    # Unless it is said what they are.
    region = (100.0, 160.0, -40.0, 40.0)
    options = [
        ({"extent": region}, region),
        ({"extent": (-180, 180, -90, 90)}, (-180.0, 180.0, -90.0, 90.0)),
        ({"lons": lons, "lats": lats}, region),
    ]
    if coordinates == "other names":
        names = {"x_dimension_name": "nav_lon", "y_dimension_name": "nav_lat"}
        options.append((names, region))
    for arguments, extent in options:
        raster = gplately.Raster(filename, **arguments)
        assert raster.extent == extent
        np.testing.assert_array_equal(raster.data, values)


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


# ========================================= <gplately.Raster: any extent and registration> =========================================


@pytest.fixture(scope="module")
def two_plate_model():
    """Plate 1 is at longitudes of 100 to 250 (across the dateline) and latitudes of -60 to
    60, and turns 0.5 degrees per million years eastwards about the North Pole. Plate 2 is at
    longitudes of -20 to 40, and goes over the North Pole: 85 degrees north by 100 Ma.

    (Their edges are 0.3 degrees more than that: at no node of the rasters here, where
    rounding would decide which side of them it is.)"""

    def polygon(west, east, plate_id):
        # (With points every degree, so that the sides are along parallels.)
        lons, lats = np.arange(west, east + 1.0) + 0.3, np.arange(-60.0, 61.0) + 0.3
        points = [(lats[0], lon) for lon in lons] + [
            (lat, lons[-1]) for lat in lats[1:]
        ]
        points += [(lats[-1], lon) for lon in lons[-2::-1]]
        points += [(lat, lons[0]) for lat in lats[-2:0:-1]]
        feature = pygplates.Feature()
        feature.set_geometry(pygplates.PolygonOnSphere(points))
        feature.set_reconstruction_plate_id(plate_id)
        feature.set_valid_time(200.0, 0.0)
        return feature

    def rotation(plate_id, pole, degrees_per_myr):
        samples = [
            pygplates.GpmlTimeSample(
                pygplates.GpmlFiniteRotation(
                    pygplates.FiniteRotation(pole, np.radians(degrees_per_myr * time))
                ),
                time,
            )
            for time in (0.0, 200.0)
        ]
        # (Less than half a turn between samples.)
        return pygplates.Feature.create_total_reconstruction_sequence(
            0, plate_id, pygplates.GpmlIrregularSampling(samples)
        )

    return gplately.PlateReconstruction(
        pygplates.RotationModel(
            [rotation(1, (90.0, 0.0), 0.5), rotation(2, (0.0, -80.0), 0.85)]
        ),
        static_polygons=pygplates.FeatureCollection(
            [polygon(100.0, 250.0, 1), polygon(-20.0, 40.0, 2)]
        ),
    )


def _where_it_was(model, lons, lats, time, from_time=0.0):
    """The longitude and latitude at `from_time` of each node of a grid at `time`, and NaN if
    it is on no plate: found a point at a time with pyGPlates."""
    polygons = [
        (feature.get_geometry(), feature.get_reconstruction_plate_id())
        for feature in model.static_polygons
    ]
    was = np.full((len(lats), len(lons), 2), np.nan)
    for i, lat in enumerate(lats):
        for j, lon in enumerate(lons):
            for polygon, plate_id in polygons:
                rotation = model.rotation_model.get_rotation(float(time), plate_id)
                present = rotation.get_inverse() * pygplates.PointOnSphere(lat, lon)
                if polygon.is_point_in_polygon(present):
                    point = (
                        model.rotation_model.get_rotation(float(from_time), plate_id)
                        * present
                    )
                    was[i, j] = point.to_lat_lon()[::-1]
    return was[..., 0], was[..., 1]


def _assert_reconstructed(raster, model, time, spacing, extent=None, from_time=0.0):
    """Every node of `raster`, a `_wave` reconstructed to `time`, has the value of where it
    was, and those that were on no plate or outside `extent` (of the cells) have none.
    """
    lon, lat = _where_it_was(model, raster.lons, raster.lats, time, from_time)
    inside = np.isfinite(lon)
    margin = np.zeros(lon.shape, dtype=bool)
    if extent is not None:
        west, east, south, north = extent
        around = np.mod(lon - west, 360.0)
        inside &= (around <= east - west) & (lat >= south) & (lat <= north)
        # Rounding decides for the nodes on the edges of the cells.
        for distance in (
            np.abs(around),
            np.abs(around - 360.0),
            np.abs(around - (east - west)),
            np.abs(lat - south),
            np.abs(lat - north),
        ):
            margin |= distance < 0.02 * spacing
    np.testing.assert_array_equal((np.isfinite(raster.data) == inside) | margin, True)
    both = inside & np.isfinite(raster.data)
    assert both.sum() > 20
    # The value of the nearest node: _wave changes by less than 2 a degree.
    error = np.abs(raster.data - _wave(lon, lat))[both]
    assert error.max() < 2.0 * np.hypot(spacing, spacing) / 2.0


def _wave_raster(lons, lats, model=None, **kwargs):
    lons, lats = np.asarray(lons, dtype=float), np.asarray(lats, dtype=float)
    return gplately.Raster(
        _wave(*np.meshgrid(lons, lats)), model, lons=lons, lats=lats, **kwargs
    )


@pytest.mark.parametrize("use_spatial_tree", [False, True])
@pytest.mark.parametrize("north_first", [False, True])
@pytest.mark.parametrize(
    "lons, lats",
    [
        (np.arange(-180.0, 181.0, 5.0), np.arange(-90.0, 91.0, 5.0)),
        (np.arange(0.0, 361.0, 5.0), np.arange(-90.0, 91.0, 5.0)),
        (np.arange(-180.0, 180.0, 5.0), np.arange(-90.0, 91.0, 5.0)),
        (np.arange(0.0, 360.0, 5.0), np.arange(-90.0, 91.0, 5.0)),
        (np.arange(-177.5, 180.0, 5.0), np.arange(-87.5, 90.0, 5.0)),
        (np.arange(2.5, 360.0, 5.0), np.arange(-87.5, 90.0, 5.0)),
    ],
)
def test_reconstruct_global_raster(
    two_plate_model, lons, lats, north_first, use_spatial_tree
):
    """A pixel-registered raster was an error, and one without the first meridian repeated at
    the end came back on other longitudes. And the plates of nodes were looked up as much as
    half a cell away."""
    lats = lats[::-1] if north_first else lats
    raster = _wave_raster(lons, lats, two_plate_model)
    assert raster.is_global()
    reconstructed = raster.reconstruct(50, use_spatial_tree=use_spatial_tree)
    np.testing.assert_array_equal(reconstructed.lons, lons)
    np.testing.assert_array_equal(reconstructed.lats, lats)
    assert reconstructed.time == 50
    if not use_spatial_tree:  # (which can take a value from another plate)
        _assert_reconstructed(reconstructed, two_plate_model, 50, 5.0)
    # And back again.
    _assert_reconstructed(
        _wave_raster(lons, lats, two_plate_model, time=50).reconstruct(0),
        two_plate_model,
        0,
        5.0,
        from_time=50,
    )


@pytest.mark.parametrize(
    "lons, lats, time, expected_lons, expected_lats",
    [
        # 25 degrees east: across the dateline, in one piece.
        ((110, 160), (-30, 20), 50, (135, 185), (-30, 20)),
        # On longitudes that go past 180 already, or 0 to 360, it stays on them.
        ((160, 210), (-30, 20), 50, (185, 235), (-30, 20)),
        ((200, 240), (-30, 20), 50, (225, 265), (-30, 20)),
        # All beyond the dateline, on -180 to 180.
        ((-160, -120), (-30, 20), 50, (-135, -95), (-30, 20)),
        # Only what is on a plate: longitudes from 100, and latitudes to 60.
        ((80, 130), (30, 80), 50, (125, 155), (30, 60)),
    ],
)
@pytest.mark.parametrize("spacing", [1.0, 2.5])
@pytest.mark.parametrize("north_first", [False, True])
def test_reconstruct_regional_raster(
    two_plate_model,
    lons,
    lats,
    time,
    expected_lons,
    expected_lats,
    spacing,
    north_first,
):
    """It was an error. The raster covers the region its cells move to, at its own spacing."""
    lons, lats = (np.arange(x[0], x[1] + 0.1, spacing) for x in (lons, lats))
    lats = lats[::-1] if north_first else lats
    raster = _wave_raster(lons, lats, two_plate_model)
    assert not raster.is_global()
    reconstructed = raster.reconstruct(time)
    assert np.diff(reconstructed.lons) == pytest.approx(spacing)
    assert np.diff(reconstructed.lats) == pytest.approx(
        -spacing if north_first else spacing
    )
    # To a cell, where the plate does not go to the edge of one.
    np.testing.assert_allclose(reconstructed.extent[:2], expected_lons, atol=spacing)
    np.testing.assert_allclose(
        sorted(reconstructed.extent[2:]), expected_lats, atol=spacing
    )
    half = 0.5 * spacing
    _assert_reconstructed(
        reconstructed,
        two_plate_model,
        time,
        spacing,
        (lons[0] - half, lons[-1] + half, lats.min() - half, lats.max() + half),
    )
    # In place, too, with its coordinates.
    assert raster.reconstruct(time, inplace=True) is raster
    np.testing.assert_array_equal(raster.data, reconstructed.data)
    np.testing.assert_array_equal(raster.lons, reconstructed.lons)
    np.testing.assert_array_equal(raster.lats, reconstructed.lats)


@pytest.mark.parametrize("spacing", [2.0, 1.1, 7.0])
def test_reconstruct_regional_raster_over_a_pole(two_plate_model, spacing):
    """This one is on the North Pole at 100 Ma, so it has all longitudes there."""
    lons, lats = np.arange(-10.0, 30.1, spacing), np.arange(-20.0, 30.1, spacing)
    raster = _wave_raster(lons, lats, two_plate_model)
    reconstructed = raster.reconstruct(100)
    np.testing.assert_allclose(np.diff(reconstructed.lons), spacing)
    np.testing.assert_allclose(np.diff(reconstructed.lats), spacing)
    if spacing == 2.0:
        assert reconstructed.lats[-1] == 90.0
        np.testing.assert_array_equal(reconstructed.lons, np.arange(-180.0, 181.0, 2.0))
    half = 0.5 * spacing
    _assert_reconstructed(
        reconstructed,
        two_plate_model,
        100,
        spacing,
        (lons[0] - half, lons[-1] + half, lats[0] - half, lats[-1] + half),
    )
    # It wraps: there are values all round the pole, whatever the longitude.
    around = np.linspace(-180.0, 180.0, 1000)
    assert np.isfinite(reconstructed.query(around, np.full(1000, 89.0))).all()


def test_reconstruct_raster_with_no_values_on_a_plate(two_plate_model):
    raster = _wave_raster(
        np.arange(50.0, 81.0), np.arange(-20.0, 21.0), two_plate_model
    )
    reconstructed = raster.reconstruct(50)
    assert reconstructed.extent == raster.extent
    assert np.isnan(reconstructed.data).all()


def test_reconstruct_with_the_spatial_tree(two_plate_model):
    """An output node has the value of the node that is nearest once they have moved, which can be
    on the other plate."""
    raster = _wave_raster(
        np.arange(-180.0, 181.0, 5.0), np.arange(-90.0, 91.0, 5.0), two_plate_model
    )
    default, tree = (
        raster.reconstruct(100, use_spatial_tree=use) for use in (False, True)
    )
    np.testing.assert_array_equal(np.isnan(default.data), np.isnan(tree.data))
    different = (default.data != tree.data) & np.isfinite(default.data)
    assert 0 < different.sum() < 0.25 * np.isfinite(default.data).sum()
    # A plate between the nodes of a raster, that moves onto one: there is none to take from it.
    # (That was an error.)
    model = _one_plate_model(
        pygplates.PolygonOnSphere([(-3, 2), (-3, 8), (3, 8), (3, 2)]), (90, 0), 5.0
    )
    raster = _wave_raster(
        np.arange(-20.0, 21.0, 10.0), np.arange(-20.0, 21.0, 10.0), model
    )
    default, tree = (
        raster.reconstruct(100, use_spatial_tree=use) for use in (False, True)
    )
    np.testing.assert_array_equal(default.data, tree.data)
    assert np.isfinite(tree.data).sum() == 1


def test_reconstruct_from_a_past_time_with_another_anchor_plate(two_plate_model):
    """The raster stays in the frame of the anchor plate that it was in."""
    model = gplately.PlateReconstruction(
        two_plate_model.rotation_model,
        static_polygons=two_plate_model.static_polygons,
        anchor_plate_id=0,
    )
    lons, lats = np.arange(-180.0, 181.0, 5.0), np.arange(-90.0, 91.0, 5.0)
    raster = _wave_raster(lons, lats, model, time=40)
    moved = raster.reconstruct(60, anchor_plate_id=1)
    # Relative to plate 1, which is 0.5 degrees east for each million years.
    in_frame_of_0 = raster.reconstruct(60)
    np.testing.assert_allclose(
        moved.interpolate(np.array([140.0, 170.0]), np.array([10.0, -20.0]), "nearest"),
        in_frame_of_0.interpolate(
            np.array([170.0, 200.0]), np.array([10.0, -20.0]), "nearest"
        ),
    )


@pytest.mark.parametrize("dtype", [np.int16, np.uint8])
def test_reconstruct_integers_and_images(two_plate_model, dtype):
    lons, lats = np.arange(-180.0, 180.0, 5.0), np.arange(-90.0, 91.0, 5.0)
    data = np.random.default_rng(0).integers(1, 200, (37, 72)).astype(dtype)
    lon, lat = _where_it_was(two_plate_model, lons, lats, 20)
    on_plate = np.isfinite(lon)
    rows = np.rint((lat[on_plate] + 90.0) / 5.0).astype(int)
    columns = np.rint((lon[on_plate] + 180.0) / 5.0).astype(int) % 72

    raster = gplately.Raster(data, two_plate_model, lons=lons, lats=lats)
    reconstructed = raster.reconstruct(20)
    assert reconstructed.data.dtype == dtype
    np.testing.assert_array_equal(reconstructed.data[on_plate], data[rows, columns])
    # The data type's value for none.
    info = np.iinfo(dtype)
    np.testing.assert_array_equal(
        reconstructed.data[~on_plate], info.min if info.min < 0 else info.max
    )

    image = np.stack((data, data + 1, data + 2), axis=-1).astype(np.uint8)
    reconstructed = gplately.Raster(
        image, two_plate_model, lons=lons, lats=lats
    ).reconstruct(20, fill_value=(1, 2, 3))
    assert reconstructed.data.dtype == np.uint8
    np.testing.assert_array_equal(reconstructed.data[on_plate], image[rows, columns])
    np.testing.assert_array_equal(
        reconstructed.data[~on_plate],
        np.broadcast_to([1, 2, 3], ((~on_plate).sum(), 3)),
    )


def test_reconstruct_unevenly_spaced_raster(two_plate_model):
    # Of equal areas: 1.9 degrees apart at the equator, and 3.8 at 60 degrees north.
    lats = np.degrees(np.arcsin(np.linspace(-1.0, 1.0, 61)))
    raster = _wave_raster(np.arange(-180.0, 181.0, 2.5), lats, two_plate_model)
    reconstructed = raster.reconstruct(50)
    np.testing.assert_array_equal(reconstructed.lats, lats)
    _assert_reconstructed(reconstructed, two_plate_model, 50, 3.0)

    # A regional raster moves to evenly spaced nodes.
    raster = _wave_raster(np.arange(110.0, 161.0, 2.5), lats[15:46], two_plate_model)
    reconstructed = raster.reconstruct(50)
    assert np.diff(reconstructed.lats).std() < 1e-10
    _assert_reconstructed(
        reconstructed, two_plate_model, 50, 5.0, (108.75, 161.25, -31.0, 31.0)
    )
    # Each has the value of the nearest node of the raster itself. (It was made evenly spaced
    # before that, so many had that of the next one.) Plate 1 turns 25 degrees about the North Pole.
    lons = 110.0 + 50.0 * np.linspace(0.0, 1.0, 24) ** 1.5
    raster = gplately.Raster(
        np.tile(lons, (31, 1)), two_plate_model, lons=lons, lats=lats[15:46]
    )
    moved = raster.reconstruct(50)
    has_value = np.isfinite(moved.data)
    assert has_value.sum() > 400
    distances = np.abs(np.subtract.outer(moved.lons - 25.0, lons)).min(axis=1)
    np.testing.assert_allclose(
        np.abs(moved.data - (moved.lons - 25.0))[has_value],
        np.broadcast_to(distances, moved.shape)[has_value],
        atol=1e-9,
    )


def test_outer_edges_of_an_unevenly_spaced_raster():
    """It has values as far as half of its mean spacing from its nodes, and polygons that are
    further than that from it have none of it."""
    lons = 110.0 + 50.0 * np.linspace(0.0, 1.0, 24) ** 1.5
    lats = -20.0 + 60.0 * np.linspace(0.0, 1.0, 20) ** 2
    raster = _wave_raster(lons, lats)
    west, east, south, north = raster._outer_edges()
    lon_cell, lat_cell = 50.0 / 23, 60.0 / 19
    for edges, coords, cell in (
        ((west, east), lons, lon_cell),
        ((south, north), lats, lat_cell),
    ):
        assert 0.5 * cell < coords[0] - edges[0] < 0.6 * cell
        assert 0.5 * cell < edges[1] - coords[-1] < 0.6 * cell
    out = np.array([-0.49, -0.53])
    assert list(np.isnan(raster.query(110.0 + out * lon_cell, np.zeros(2)))) == [
        False,
        True,
    ]
    assert list(np.isnan(raster.query(np.full(2, 130.0), -20.0 + out * lat_cell))) == [
        False,
        True,
    ]


def test_raster_with_gaussian_latitudes_is_global(two_plate_model):
    """Its first and last rows are 0.77 of a cell from the poles: no further row would fit."""
    lats = np.degrees(np.arcsin(np.polynomial.legendre.leggauss(96)[0]))
    raster = _wave_raster(np.arange(0.0, 360.0, 1.875), lats, two_plate_model)
    assert raster.is_global()
    np.testing.assert_array_equal(
        raster.query(np.array([0.0, 0.0]), np.array([-90.0, 90.0])),
        raster.data[[0, -1], 0],
    )
    reconstructed = raster.reconstruct(50)
    np.testing.assert_array_equal(reconstructed.lats, lats)
    _assert_reconstructed(reconstructed, two_plate_model, 50, 1.9)


def test_reconstruct_raster_that_only_touches_a_plate(two_plate_model):
    """Plate 1 begins within the last column's cells (at 100.3), but no node is on it."""
    raster = _wave_raster(
        np.arange(50.0, 101.0), np.arange(-20.0, 21.0), two_plate_model
    )
    reconstructed = raster.reconstruct(50)
    assert reconstructed.extent == raster.extent
    assert np.isnan(reconstructed.data).all()


def test_reconstruct_with_no_partitioning_features(two_plate_model, tmp_path):
    """A file that cannot be read, say: not a raster with no values."""
    raster = _wave_raster(
        np.arange(110.0, 161.0), np.arange(-20.0, 21.0), two_plate_model
    )
    data = raster.data.copy()
    for features in (pygplates.FeatureCollection(), str(tmp_path / "none.gpml")):
        with pytest.raises(Exception):
            raster.reconstruct(50, partitioning_features=features, inplace=True)
    assert raster.time == 0
    np.testing.assert_array_equal(raster.data, data)


def test_reconstruct_to_an_array_warns_if_its_coordinates_change(two_plate_model):
    """An array does not say where it is."""
    lats = np.arange(-30.0, 21.0, 5.0)
    region = _wave_raster(np.arange(110.0, 161.0, 5.0), lats, two_plate_model)
    with pytest.warns(UserWarning, match=r"covers \(135.0, 185.0, ") as warned:
        array = region.reconstruct(50, return_array=True)
    # (Other packages can warn too.)
    [ours] = [warning for warning in warned if "covers" in str(warning.message)]
    assert ours.filename == __file__
    np.testing.assert_array_equal(array, region.reconstruct(50).data)
    everywhere = [np.arange(0.0, 360.0, 5.0), np.arange(90.0, -91.0, -5.0)]
    globe = _wave_raster(*everywhere, two_plate_model)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        assert globe.reconstruct(50, return_array=True).shape == globe.shape
        # These give its coordinates.
        region.reconstruct(50)
        region.reconstruct(50, return_array=True, inplace=True)
    assert region.extent == (135.0, 185.0, -30.0, 20.0)


def test_reconstruct_in_place_leaves_the_plate_reconstruction_alone(two_plate_model):
    """Another anchor plate changed that of everything that uses the plate reconstruction."""
    raster = _wave_raster(
        np.arange(-180.0, 181.0, 5.0), np.arange(-90.0, 91.0, 5.0), two_plate_model
    )
    raster.reconstruct(50, anchor_plate_id=1, inplace=True)
    model = raster.plate_reconstruction.rotation_model
    assert model.get_default_anchor_plate_id() == 1
    assert two_plate_model.rotation_model.get_default_anchor_plate_id() == 0


def test_rasters_do_not_share_their_coordinates(two_plate_model):
    lons, lats = np.arange(-180.0, 181.0, 5.0), np.arange(-90.0, 91.0, 5.0)
    raster = _wave_raster(lons, lats, two_plate_model)
    for other in (raster.reconstruct(50), raster.resample(5, 5), raster.resize(73, 37)):
        other.lons[:] += 360.0
        other.lats[:] = 0.0
    np.testing.assert_array_equal(raster.lons, np.arange(-180.0, 181.0, 5.0))
    np.testing.assert_array_equal(raster.lats, np.arange(-90.0, 91.0, 5.0))
    np.testing.assert_array_equal(lons, np.arange(-180.0, 181.0, 5.0))


def test_raster_whose_longitudes_wrap_at_the_dateline():
    """These are in one piece: 170 to 190."""
    lons, lats = [170, 175, 180, -175, -170], [-10, 0, 10]
    data = np.arange(15.0).reshape(3, 5)
    raster = gplately.Raster(data, lons=lons, lats=lats)
    np.testing.assert_array_equal(raster.lons, np.arange(170, 191, 5))
    for values in (
        raster.query(np.array([175.0, -175.0, 185.0, 0.0]), np.zeros(4)),
        raster.interpolate(np.array([175.0, -175.0, 185.0, 0.0]), np.zeros(4)),
    ):
        np.testing.assert_array_equal(values, [6, 8, 8, np.nan])
    raster.lons = lons
    np.testing.assert_array_equal(raster.lons, np.arange(170, 191, 5))


@pytest.mark.parametrize(
    "lons, expected",
    [
        # At either end of 0 to 360, without and with 360, and of -180 to 180.
        (np.r_[0.0:51.0:5, 310.0:360.0:5], np.arange(-50.0, 51.0, 5.0)),
        (np.r_[0.0:51.0:5, 310.0:361.0:5], np.arange(-50.0, 51.0, 5.0)),
        (np.r_[-180.0:-149.0:5, 160.0:181.0:5], np.arange(160.0, 211.0, 5.0)),
        (np.r_[2.5:50.0:5, 312.5:360.0:5], np.arange(-47.5, 48.0, 5.0)),
        # In decreasing order.
        (np.r_[355.0:309.0:-5, 50.0:-1.0:-5], np.arange(50.0, -51.0, -5.0)),
        # Of 0 to 357 every 7 degrees, which does not go into 360: its last is 3 from its first.
        (np.r_[0.0:50.0:7, 308.0:358.0:7], np.r_[-52.0:-2.0:7, 0.0:50.0:7]),
    ],
)
def test_raster_stored_as_two_ends_is_put_in_one_piece(
    tmp_path, two_plate_model, lons, expected
):
    """It was taken to go all the way round, with values in the gap between them."""
    lats = np.arange(-40.0, 41.0, 5.0)
    filename = _write_wave(tmp_path / "grid.nc", lons, lats)
    in_one_piece = _wave_raster(expected, lats, two_plate_model)
    for raster in (
        gplately.Raster(filename, two_plate_model),
        _wave_raster(lons, lats, two_plate_model),
    ):
        np.testing.assert_array_equal(raster.lons, expected)
        np.testing.assert_allclose(raster.data, in_one_piece.data, atol=1e-10)
        assert not raster.is_global()
        beside = np.array([expected.min() - 20.0, expected.max() + 20.0])
        assert np.isnan(raster.interpolate(beside, np.zeros(2))).all()
        moved, expected_moved = raster.reconstruct(50), in_one_piece.reconstruct(50)
        np.testing.assert_allclose(moved.lons, expected_moved.lons)
        np.testing.assert_allclose(moved.data, expected_moved.data, atol=1e-10)
    # As it is read, if it is to be resampled. (Else it is as it is in the file.)
    grid, grid_lons, _ = gplately.read_netcdf_grid(filename, return_grids=True)
    assert grid.shape == (17, len(lons)) and grid_lons[0] == lons[0]
    for options in (dict(resample=(2.3, 2.3)), dict(resize=(41, 33))):
        _assert_resampled(filename, lons, lats, options, expected[[0, -1]])


def _assert_resampled(filename, lons, lats, options, ends):
    """That `read_netcdf_grid` with these options gives nodes evenly spaced from one of `ends` to
    the other, with the value of the nearest node of the file, whose are `lons` and `lats`.
    """
    grid, new_lons, new_lats = gplately.read_netcdf_grid(
        filename, return_grids=True, **options
    )
    if (
        max(ends) - min(ends) < 300.0
    ):  # (or the last is a cell of the new ones from the first)
        assert sorted(ends) == pytest.approx([new_lons.min(), new_lons.max()])
    for coords in (new_lons, new_lats):
        np.testing.assert_allclose(np.diff(coords), coords[1] - coords[0])
    from_lons = np.mod(np.subtract.outer(new_lons, lons) + 180.0, 360.0) - 180.0
    nearest_lons = lons[np.abs(from_lons).argmin(axis=1)]
    nearest_lats = lats[np.abs(np.subtract.outer(new_lats, lats)).argmin(axis=1)]
    # (But for those half way between two.)
    is_tie = np.zeros(grid.shape, dtype=bool)
    for from_nodes, shape in (
        (np.abs(from_lons), (1, -1)),
        (np.abs(np.subtract.outer(new_lats, lats)), (-1, 1)),
    ):
        nearest, next_nearest = np.sort(from_nodes, axis=1)[:, :2].T
        is_tie |= ((next_nearest - nearest < 1e-6) & (next_nearest > 1e-6)).reshape(
            shape
        )
    assert is_tie.mean() < 0.8
    np.testing.assert_allclose(
        np.asarray(grid)[~is_tie],
        _wave(*np.meshgrid(nearest_lons, nearest_lats))[~is_tie],
        atol=1e-10,
    )


@pytest.mark.parametrize(
    "lons, ends",
    [
        # In the order that they are in when cut from 0 to 360 or -180 to 180, and then put in one
        # piece without changing them.
        (np.r_[310.0:360.0:5, 0.0:51.0:5], (-50.0, 50.0)),
        (np.r_[160.0:181.0:5, -175.0:-149.0:5], (160.0, 210.0)),
        (np.r_[50.0:-1.0:-5, 355.0:309.0:-5], (-50.0, 50.0)),
        # Of the globe.
        (np.r_[180.0:360.0:5, 0.0:180.0:5], (-180.0, 175.0)),
        # Decreasing.
        (np.arange(200.0, 99.0, -5.0), (100.0, 200.0)),
    ],
)
def test_grid_with_longitudes_that_wrap_is_resampled(tmp_path, lons, ends):
    """Its columns were sorted by longitude, or taken to be evenly spaced from the first to the last."""
    lats = np.arange(-40.0, 41.0, 5.0)
    filename = _write_wave(tmp_path / "grid.nc", lons, lats)
    for options in (dict(resample=(2.3, 2.3)), dict(resize=(41, 30))):
        _assert_resampled(filename, lons, lats, options, ends)
    # And with 'gplately regrid'. (Which leaves them as they are, unless it resamples.)
    for spacing in (None, 2.5):
        options = () if spacing is None else ("-r", spacing)
        _regrid(filename, tmp_path / "out.nc", *options)
        grid, new_lons, new_lats = gplately.read_netcdf_grid(
            str(tmp_path / "out.nc"), return_grids=True
        )
        if spacing is None:
            np.testing.assert_array_equal(new_lons, lons)
        else:
            resampled = gplately.read_netcdf_grid(filename, resample=(2.5, 2.5))
            np.testing.assert_allclose(grid, resampled, atol=1e-10)
            grid, new_lons = grid[::2, ::2], new_lons[::2]
            np.testing.assert_allclose(np.diff(new_lons), 5.0)
            assert len(new_lons) == len(lons)
        np.testing.assert_allclose(
            grid, _wave(*np.meshgrid(new_lons, lats)), atol=1e-10
        )
    # As a Raster has them.
    raster = gplately.Raster(filename)
    assert sorted((raster.lons[0], raster.lons[-1])) == sorted(ends)
    np.testing.assert_allclose(
        raster.data, _wave(*np.meshgrid(raster.lons, lats)), atol=1e-10
    )


def test_grid_that_is_not_in_order_is_not_resampled(tmp_path):
    lons, lats = np.array([0.0, 10.0, 5.0, 15.0]), np.arange(-40.0, 41.0, 5.0)
    for index, (x, y, name) in enumerate(
        ((lons, lats, "longitudes"), (lats, lons, "latitudes"))
    ):
        filename = _write_wave(tmp_path / f"grid{index}.nc", x, y)
        assert gplately.read_netcdf_grid(filename).shape == (len(y), len(x))
        for options in (dict(resample=(2.5, 2.5)), dict(resize=(41, 33))):
            with pytest.raises(ValueError, match=f"{name} .* in order"):
                gplately.read_netcdf_grid(filename, **options)


def test_longitudes_of_a_raster_stored_as_two_ends_cannot_be_set_again():
    """Its data is not in that order any more, so they would be those of other columns."""
    lons, lats = np.r_[0.0:51.0:5, 310.0:360.0:5], np.arange(-40.0, 41.0, 5.0)
    raster = _wave_raster(lons, lats)
    in_one_piece = np.arange(-50.0, 51.0, 5.0)
    with pytest.raises(ValueError, match="two ends"):
        raster.lons = lons
    np.testing.assert_array_equal(raster.lons, in_one_piece)
    np.testing.assert_array_equal(raster.copy().lons, in_one_piece)
    # (Those that wrap are in the order of the data.)
    raster.lons = np.r_[310.0:360.0:5, 0.0:51.0:5]
    np.testing.assert_array_equal(raster.lons, in_one_piece)
    # Nor can any that are in no order, as when it was made.
    for name in ("lons", "lats"):
        coords = getattr(raster, name)
        with pytest.raises(ValueError, match="in order"):
            setattr(raster, name, np.roll(np.sort(coords), 1) / 4.0)
        np.testing.assert_array_equal(getattr(raster, name), coords)


@pytest.mark.parametrize(
    "lons, first",
    [
        # With a single column missing.
        (np.delete(np.arange(0.0, 360.0, 5.0), 36), -175.0),
        (np.delete(np.arange(-180.0, 181.0, 5.0), 40), -335.0),
        # The last cell is 10 degrees from the first here, since 7 does not go into 360...
        (np.delete(np.arange(3.5, 360.0, 7.0), [20, 21]), -202.5),
        # ...and there are two columns missing here (355 and 0), but more elsewhere.
        (np.r_[5.0:51.0:5, 310.0:351.0:5], -50.0),
    ],
)
def test_join_ends_of_region(lons, first):
    from gplately.utils.longitude_convert import join_ends_of_region

    for step in (1, -1):
        columns, joined = join_ends_of_region(lons[::step])
        assert joined[::step][0] == first
        assert (np.diff(joined[::step]) > 0).all()
        np.testing.assert_allclose(np.mod(joined - lons[::step][columns], 360.0), 0.0)
        assert len(set(np.mod(joined, 360.0))) == len(set(np.mod(lons, 360.0)))


def test_rasters_with_gaps_that_are_not_two_ends():
    lats = np.arange(-10.0, 11.0, 5.0)
    for lons in (
        np.arange(0.0, 360.0, 5.0),
        np.arange(-180.0, 181.0, 5.0),
        np.arange(100.0, 201.0, 5.0),
        np.array([10.0, 11.0, 13.0, 17.0, 25.0]),
        np.r_[0.0:51.0:5, 200.0:251.0:5],
        np.arange(360.0, 0.0, -5.0),
        # Finer near Greenwich, and near the dateline.
        np.r_[0.0:20.0:0.5, 20.0:340.0:5, 340.0:360.0:0.5],
        np.r_[-180.0:-160.0:0.5, -160.0:160.0:5, 160.0:180.1:0.5],
        np.array([0.0, 100.0, 200.0, 350.0]),
        np.array([-170.0, -120.0, -60.0, 0.0, 60.0, 150.0, 175.0]),
    ):
        raster = _wave_raster(lons, lats)
        np.testing.assert_array_equal(raster.lons, lons)


def test_read_netcdf_grid_resamples_an_unevenly_spaced_grid(tmp_path):
    """Its latitudes were taken to be evenly spaced."""
    lons = np.arange(-20.0, 21.0, 2.0)
    lats = np.array([-60.0, -30.0, -15.0, -5.0, 0.0, 5.0, 15.0, 30.0, 60.0])
    values = np.tile(lats[:, np.newaxis], (1, len(lons)))
    filename = _write_grid_with_fill_value(
        tmp_path / "grid.nc", lons, lats, values, np.zeros(values.shape, bool), None
    )
    for options in (dict(resample=(2.0, 15.0)), dict(resize=(21, 17))):
        grid, _, grid_lats = gplately.read_netcdf_grid(
            filename, return_grids=True, **options
        )
        np.testing.assert_allclose(np.diff(grid_lats), grid_lats[1] - grid_lats[0])
        assert len(grid_lats) != len(lats) or grid_lats[1] == -45.0
        # Each has the value of the nearest row, which is its latitude.
        distances = np.abs(np.subtract.outer(grid_lats, lats))
        np.testing.assert_allclose(
            np.abs(grid[:, 0] - grid_lats), distances.min(axis=1)
        )


def test_setting_the_time_reconstructs_the_raster(two_plate_model):
    """It set the time first, and so reconstructed from there to there: the raster said 50 Ma
    and was as at present day."""
    raster = _wave_raster(
        np.arange(-180.0, 181.0, 5.0), np.arange(-90.0, 91.0, 5.0), two_plate_model
    )
    expected = raster.reconstruct(50)
    raster.time = 50
    assert raster.time == 50
    np.testing.assert_array_equal(raster.data, expected.data)
    # One with no plate reconstruction cannot be, and keeps the time it has.
    raster = _wave_raster(np.arange(-180.0, 181.0, 5.0), np.arange(-90.0, 91.0, 5.0))
    with pytest.raises(AssertionError):
        raster.time = 50
    assert raster.time == 0


@pytest.mark.parametrize(
    "lons, lats, is_global",
    [
        (np.arange(-180.0, 181.0), np.arange(-90.0, 91.0), True),
        (np.arange(0.0, 360.0), np.arange(90.0, -91.0, -1.0), True),
        (np.arange(-179.5, 180.0), np.arange(-89.5, 90.0), True),
        (np.arange(0.5, 360.0), np.arange(-89.5, 90.0), True),
        (np.arange(-180.0, 179.0), np.arange(-90.0, 91.0), False),
        (np.arange(-180.0, 181.0), np.arange(-89.0, 90.0), False),
        (np.arange(0.0, 181.0), np.arange(-90.0, 91.0), False),
    ],
)
def test_is_global(lons, lats, is_global):
    assert _wave_raster(lons, lats).is_global() is is_global


@pytest.mark.parametrize(
    "lons, lats",
    [
        (np.linspace(-180.0, 180.0, 37), np.linspace(-90.0, 90.0, 19)),
        (np.linspace(0.0, 360.0, 37), np.linspace(90.0, -90.0, 19)),
        (np.linspace(-175.0, 175.0, 36), np.linspace(-85.0, 85.0, 18)),
        (np.linspace(150.0, 230.0, 33), np.linspace(-40.0, 40.0, 33)),
        (np.linspace(-200.0, -120.0, 33), np.linspace(-40.0, 40.0, 33)),
    ],
)
def test_nodes_are_in_the_polygons_that_pygplates_says(lons, lats):
    """Of rasterise(), and so of everything that asks which plate a node is on. They were
    looked up as much as half a cell from where they are."""
    polygons = [
        pygplates.PolygonOnSphere([(-33.3, 141.7), (52.1, 163.3), (17.7, 233.9)]),
        pygplates.PolygonOnSphere([(-71.3, 11.1), (-68.7, 131.3), (-73.9, 251.7)]),
        pygplates.PolygonOnSphere([(3.1, -51.7), (48.3, -33.1), (21.9, 57.7)]),
    ]
    # rasterise() by its spacing and extent, and by its shape.
    spacing = abs(lons[1] - lons[0])
    extent = (lons[0], lons[-1], lats[0], lats[-1])
    expected = np.zeros((lats.size, lons.size))
    for value, polygon in enumerate(polygons, start=1):
        for i, lat in enumerate(lats):
            for j, lon in enumerate(lons):
                if polygon.is_point_in_polygon(pygplates.PointOnSphere(lat, lon)):
                    expected[i, j] = value
    assert len(np.unique(expected)) > 1
    for size in (
        dict(resx=spacing, resy=abs(lats[1] - lats[0])),
        dict(shape=expected.shape),
    ):
        grid = gplately.grids.rasterise(
            polygons, key=[1.0, 2.0, 3.0], extent=extent, **size
        )
        np.testing.assert_array_equal(np.nan_to_num(grid), expected)
    # And Raster.clip_by_polygons().
    clipped = gplately.Raster(np.ones(expected.shape), lons=lons, lats=lats)
    clipped = clipped.clip_by_polygons(polygons)
    np.testing.assert_array_equal(np.isfinite(clipped.data), expected > 0)
    np.testing.assert_array_equal(clipped.lons, lons)


@pytest.mark.parametrize("lons", [np.arange(-180, 181, 10.0), np.arange(5, 360, 10.0)])
def test_interp_and_query_are_sample_grid(lons):
    """They took no account of the dateline, and gave 0 outside a raster of integers."""
    from gplately.lib.enums import InterpMethod

    lats = np.arange(-90.0, 91.0, 10.0)
    raster = _wave_raster(lons, lats)
    rng = np.random.default_rng(0)
    point_lons, point_lats = rng.uniform(-180, 360, 200), rng.uniform(-90, 90, 200)
    for method in ("nearest", "linear", "cubic"):
        expected = raster.interpolate(point_lons, point_lats, method=method)
        assert np.isfinite(expected).all()
        for values in (
            raster.interp(
                lons=point_lons, lats=point_lats, method=InterpMethod(method)
            ),
            raster.query(point_lons, point_lats, interpolation_method=method),
        ):
            np.testing.assert_array_equal(values, expected)
        # On a grid of points.
        np.testing.assert_array_equal(
            raster.query(
                point_lons[:5],
                point_lats[:4],
                interpolation_method=method,
                pointwise=False,
            ),
            raster.interpolate(
                *np.meshgrid(point_lons[:5], point_lats[:4]), method=method
            ),
        )
    with pytest.raises(ValueError, match="cannot be interpolated"):
        raster.query(point_lons, point_lats, interpolation_method="polynomial")


def test_interp_and_query_outside_a_regional_raster():
    data = np.arange(1, 13, dtype=np.int16).reshape(3, 4)
    raster = gplately.Raster(data, extent=(10.0, 13.0, 1.0, 3.0))
    lons, lats = np.array([11.0, 50.0]), np.array([2.0, 2.0])
    np.testing.assert_array_equal(raster.query(lons, lats), [6, np.nan])
    np.testing.assert_array_equal(raster.interp(lons=lons, lats=lats), [6, np.nan])
    values = raster.interp(lons=lons, lats=lats, fill_value=-1)
    assert values.dtype == np.int16
    np.testing.assert_array_equal(values, [6, -1])
    assert raster.query(lons[:1], lats[:1]).dtype == np.int16


def test_unevenly_spaced_raster_is_sampled_and_saved_at_its_coordinates(tmp_path):
    lons, lats = np.array([10.0, 11, 13, 17, 25]), np.array([50.0, 40, 35, 10])
    raster = gplately.Raster(np.add.outer(lats, 2 * lons), lons=lons, lats=lats)
    np.testing.assert_allclose(
        raster.interpolate(np.array([12.0, 21.0, 370 + 2.0]), np.array([45.0, 20, 37])),
        [45 + 24, 20 + 42, 37 + 24],
    )
    # The nearest in degrees, not by the evenly spaced nodes there would be.
    np.testing.assert_array_equal(
        raster.query(np.array([20.9, 21.1]), np.array([23.0, 22.0])), [35 + 34, 10 + 50]
    )
    raster.save_to_netcdf4(tmp_path / "grid.nc")
    saved = gplately.Raster(str(tmp_path / "grid.nc"))
    np.testing.assert_array_equal(saved.lons, lons)
    np.testing.assert_array_equal(saved.lats, lats)
    np.testing.assert_array_equal(saved.data, raster.data)
    # Resampled to evenly spaced nodes, even at the mean spacing it has.
    resampled = raster.resample(3.75, 40 / 3)
    np.testing.assert_allclose(np.diff(resampled.lons), 3.75)
    np.testing.assert_allclose(
        resampled.data, np.add.outer(resampled.lats, 2 * resampled.lons)
    )


def test_write_netcdf_grid_checks_its_coordinates(tmp_path):
    grid = np.zeros((3, 4))
    with pytest.raises(ValueError, match="both"):
        gplately.write_netcdf_grid(str(tmp_path / "g.nc"), grid, lons=np.arange(4))
    with pytest.raises(ValueError, match="4 columns and 3 rows"):
        gplately.write_netcdf_grid(
            str(tmp_path / "g.nc"), grid, lons=np.arange(3), lats=np.arange(4)
        )


def test_resample_and_resize_pixel_registered_global_raster():
    """At nodes from the first of its own to the last, there was a gap at the dateline and the
    poles."""
    raster = _wave_raster(np.arange(-178.0, 180.0, 4), np.arange(88.0, -90.0, -4))
    for finer in (
        raster.resample(1.0, 1.0),
        raster.resample(1.0, 1.0, strict_spacing=False),
        raster.resize(360, 180),
    ):
        np.testing.assert_allclose(finer.lons, np.arange(-179.5, 180.0))
        np.testing.assert_allclose(finer.lats, np.arange(89.5, -90.0, -1.0))
        assert finer.is_global()
        away_from_poles = np.abs(finer.lats) < 87
        np.testing.assert_allclose(
            finer.data[away_from_poles],
            _wave(*np.meshgrid(finer.lons, finer.lats))[away_from_poles],
            atol=0.2,
        )


@pytest.mark.parametrize("spacing", [0.7, 1.1, 1.3, 7.0])
@pytest.mark.parametrize(
    "lons, lats",
    [
        (np.arange(-180.0, 181.0), np.arange(-90.0, 91.0)),
        (np.arange(0.5, 360.0), np.arange(89.5, -90.0, -1.0)),
        (np.arange(-180.0, 180.0), np.arange(-90.0, 91.0)),
    ],
)
def test_resample_global_raster_at_a_spacing_that_does_not_divide_it(
    lons, lats, spacing
):
    """It goes past no pole, and is still global: there is a value everywhere."""
    raster = _wave_raster(lons, lats)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        resampled = raster.resample(spacing, spacing)
    np.testing.assert_allclose(np.abs(np.diff(resampled.lats)), spacing)
    np.testing.assert_allclose(np.diff(resampled.lons), spacing)
    assert np.abs(resampled.lats).max() <= 90.0
    assert resampled.is_global()
    points = np.linspace(-180.0, 180.0, 200), np.linspace(-90.0, 90.0, 200)
    assert np.isfinite(resampled.interpolate(*points)).all()


def test_raster_from_a_file_is_resampled_and_resized(tmp_path):
    """Both were ignored for a file, without a word."""
    filename = _write_wave(
        tmp_path / "grid.nc", np.arange(-180.0, 181.0, 5), np.arange(-90.0, 91.0, 5)
    )
    assert gplately.Raster(filename, resample=(10, 30)).shape == (7, 37)
    assert gplately.Raster(filename, resize=(37, 7)).shape == (7, 37)


def test_raster_from_a_data_array_with_longitude_first():
    import xarray as xr

    lons, lats = np.arange(0.0, 50.0, 10.0), np.arange(-20.0, 30.0, 10.0)
    data = _wave(*np.meshgrid(lons, lats))
    raster = gplately.Raster(
        xr.DataArray(data.T, coords={"lon": lons, "lat": lats}, dims=("lon", "lat"))
    )
    np.testing.assert_array_equal(raster.data, data)
    np.testing.assert_array_equal(raster.lons, lons)


@pytest.mark.parametrize("north_first", [False, True])
@pytest.mark.parametrize(
    "lons, lats, extent, expected",
    [
        # (Outwards to the nodes around it.)
        ((10, 50), (-40, 0), (20.5, 30, -30, -20), (20, 30, -30, -20)),
        ((-179.5, 179.5), (-89.5, 89.5), (-10, 10, 0, 5), (-10.5, 10.5, -0.5, 5.5)),
        ((0, 360), (-90, 90), (200, 210, 0, 5), (200, 210, 0, 5)),
        ((0, 360), (-90, 90), (-160, -150, 0, 5), (200, 210, 0, 5)),
        ((-180, 180), (-90, 90), (-180, 180, -90, 90), (-180, 180, -90, 90)),
    ],
)
def test_clip_by_extent(lons, lats, extent, expected, north_first):
    """The clipped raster's coordinates were right only if the raster's began at -180 and
    -90."""
    lats = np.arange(lats[0], lats[1] + 0.1)
    raster = _wave_raster(
        np.arange(lons[0], lons[1] + 0.1), lats[::-1] if north_first else lats
    )
    clipped = raster.clip_by_extent(extent)
    west, east, south, north = expected
    assert clipped.extent == (
        (west, east, north, south) if north_first else (west, east, south, north)
    )
    np.testing.assert_allclose(
        clipped.data, _wave(*np.meshgrid(clipped.lons, clipped.lats)), atol=1e-10
    )
    for bad in ((20, 10, 0, 5), (0, 10, -95, 5), (0, 400, 0, 5)):
        with pytest.raises(ValueError, match="Invalid extent"):
            raster.clip_by_extent(bad)
    if lons == (10, 50):
        with pytest.raises(ValueError, match="out of scope"):
            raster.clip_by_extent((40, 60, -30, -20))


def test_reconstruct_grid_takes_the_coordinates_of_a_file(tmp_path, two_plate_model):
    """It took every file to be global and south first."""
    from gplately.grids import reconstruct_grid

    lons, lats = np.arange(110.0, 161.0, 2.0), np.arange(20.0, -31.0, -2.0)
    filename = _write_wave(tmp_path / "grid.nc", lons, lats)
    grid = reconstruct_grid(
        filename, two_plate_model.static_polygons, two_plate_model.rotation_model, 20
    )
    assert grid.shape == (26, 26)
    # 10 degrees east. (The nearest value was given to all of the plate, however far away.)
    assert np.isnan(grid[:, :5]).all()
    np.testing.assert_allclose(
        grid[:, 5:], _wave(*np.meshgrid(lons[:-5], lats)), atol=1e-10
    )


def test_rotate_reference_frames_arguments_by_position(two_plate_model):
    """In the order of GPlately 2.0, with the spacing first."""
    model = two_plate_model.rotation_model
    raster = _wave_raster(np.arange(-180.0, 181.0, 10.0), np.arange(-90.0, 91.0, 10.0))
    by_position = raster.rotate_reference_frames(5.0, 40, model, model, 1, 0, 2)
    by_name = raster.rotate_reference_frames(
        grid_spacing_degrees=5.0,
        reconstruction_time=40,
        from_rotation_features_or_model=model,
        to_rotation_features_or_model=model,
        from_rotation_reference_plate=1,
        to_rotation_reference_plate=0,
        non_reference_plate=2,
    )
    assert by_position.shape == (37, 73)
    np.testing.assert_array_equal(by_position.data, by_name.data)


@pytest.mark.parametrize(
    "lons, lats",
    [
        (np.arange(-180.0, 181.0, 2.0), np.arange(-90.0, 91.0, 2.0)),
        (np.arange(1.0, 360.0, 2.0), np.arange(89.0, -90.0, -2.0)),
        (np.arange(100.0, 171.0, 2.0), np.arange(-40.0, 21.0, 2.0)),
    ],
)
def test_rotate_reference_frames(two_plate_model, lons, lats, tmp_path):
    """From the frame of plate 1 to that of the anchor: at 40 Ma, 20 degrees east. (What was
    beyond a regional raster had the nearest value in it.)"""
    raster = _wave_raster(lons, lats, time=40)
    model = two_plate_model.rotation_model
    rotated = raster.rotate_reference_frames(
        None,  # (the spacing: that of the raster)
        40,
        model,
        model,
        from_rotation_reference_plate=1,
        non_reference_plate=2,
        output_name=str(tmp_path / "rotated.nc"),
    )
    expected_lons = lons if raster.is_global() else lons + 20.0
    np.testing.assert_allclose(rotated.lons, expected_lons)
    np.testing.assert_allclose(rotated.lats, lats)
    assert rotated.time == 40
    np.testing.assert_allclose(
        rotated.data,
        _wave(*np.meshgrid(expected_lons - 20.0, lats)),
        atol=1e-6,
    )
    saved = gplately.Raster(str(tmp_path / "rotated.nc"))
    np.testing.assert_allclose(saved.lons, expected_lons)
    np.testing.assert_array_equal(saved.data, rotated.data)


def test_plot_puts_nodes_where_they_are():
    """The image's edges were at the first and last nodes, rather than at the edges of their
    cells: nodes near them were drawn half a cell in."""
    import matplotlib.pyplot as plt

    for lats in (np.arange(-20.0, 21.0, 10.0), np.arange(20.0, -21.0, -10.0)):
        figure, axes = plt.subplots()
        image = _wave_raster(np.arange(100.0, 151.0, 10.0), lats).plot(axes)
        assert tuple(image.get_extent()) == (95.0, 155.0, -25.0, 25.0)
        plt.close(figure)
    figure, axes = plt.subplots()
    image = _wave_raster([10.0, 20.0], [5.0]).plot(axes)
    assert tuple(image.get_extent()) == (5.0, 25.0, 4.5, 5.5)
    plt.close(figure)


@pytest.mark.parametrize("north_first", [False, True])
@pytest.mark.parametrize(
    "lons", [(-180, 180), (0, 360), (160, 210), (190, 240), (-230, -190)]
)
def test_plot_on_a_map(lons, north_first):
    """A pixel at each of some nodes, by both ways to plot a raster with Cartopy. One stored
    north first was upside down in PlotTopologies.plot_grid(), and one past the dateline was
    180 degrees from where it is."""
    import cartopy.crs as ccrs
    import matplotlib.pyplot as plt
    from gplately.plot.cartopy_plot import CartopyPlotEngine

    lons, lats = np.arange(lons[0], lons[1] + 1.0, 10.0), np.arange(-40.0, 61.0, 10.0)
    data = np.zeros((lats.size, lons.size))
    row, column = 7, 1  # at 30 degrees north
    data[row, column] = 1.0
    if north_first:
        lats, data = lats[::-1], data[::-1]
    raster = gplately.Raster(data, lons=lons, lats=lats)
    for engine in (False, True):
        figure = plt.figure(figsize=(7.2, 3.6), dpi=100)
        axes = figure.add_axes(
            (0, 0, 1, 1), projection=ccrs.PlateCarree(), frameon=False
        )
        axes.set_global()
        style = dict(cmap="gray_r", vmin=0, vmax=1)
        if engine:
            CartopyPlotEngine().plot_grid(
                axes, raster, projection=ccrs.PlateCarree(), **style
            )
        else:
            raster.plot(axes, **style)
        figure.canvas.draw()
        black = np.asarray(figure.canvas.buffer_rgba())[..., 0] < 100
        plt.close(figure)
        # Two pixels a degree, north first.
        rows, columns = np.nonzero(black)
        assert abs(90.0 - (rows.mean() + 0.5) / 2.0 - 30.0) < 1.0
        lon = (columns.mean() + 0.5) / 2.0 - 180.0
        assert abs((lon - lons[column] + 180.0) % 360.0 - 180.0) < 1.0
        assert 350 < black.sum() < 450  # 10 by 10 degrees


def test_data_arrays_for_pygmt_are_in_one_piece():
    """Longitudes past the dateline were wrapped to -180 to 180 and sorted: a region across it
    was left in two pieces, which GMT stretched over the globe."""
    import xarray as xr
    from gplately.utils.io_utils import to_geographic_data_array

    pytest.importorskip("pygmt")  # (which gives data arrays the attribute it sets)

    for lons, expected in (
        ([170, 180, 190, 200], [170, 180, 190, 200]),
        ([170, 180, -170, -160], [170, 180, 190, 200]),
        ([0, 120, 240, 360], [0, 120, 240, 360]),
        ([-180, -60, 60, 180], [-180, -60, 60, 180]),
        ([30, 20, 10, 0], [0, 10, 20, 30]),
        ([200, 190, 180, 170], [170, 180, 190, 200]),
    ):
        data = np.arange(8.0).reshape(2, 4)
        array = to_geographic_data_array(
            xr.DataArray(data, coords={"y": [0.0, 1.0], "x": lons}, dims=("y", "x"))
        )
        np.testing.assert_array_equal(array.lon, expected)
        is_decreasing = lons[0] in (30, 200)
        np.testing.assert_array_equal(array, data[:, ::-1] if is_decreasing else data)
    # The two ends of 0 to 360, and in no order at all.
    for lons, expected, columns in (
        ([0, 10, 340, 350], [-20, -10, 0, 10], [2, 3, 0, 1]),
        ([350, 340, 10, 0], [-20, -10, 0, 10], [1, 0, 3, 2]),
        ([20, 0, 30, 10], [0, 10, 20, 30], [1, 3, 0, 2]),
    ):
        array = to_geographic_data_array(
            xr.DataArray(data, coords={"y": [0.0, 1.0], "x": lons}, dims=("y", "x"))
        )
        np.testing.assert_array_equal(array.lon, expected)
        np.testing.assert_array_equal(array, data[:, columns])


def test_clip_by_polygons_of_an_unevenly_spaced_raster():
    lats = np.degrees(np.arcsin(np.linspace(-1.0, 1.0, 61)))
    raster = _wave_raster(np.arange(-180.0, 181.0, 5.0), lats)
    corners = [(25.0, lon) for lon in range(-52, 53)] + [
        (35.0, lon) for lon in range(52, -53, -1)
    ]
    clipped = raster.clip_by_polygons([pygplates.PolygonOnSphere(corners)])
    kept = np.isfinite(clipped.data)
    np.testing.assert_array_equal(
        lats[kept.any(axis=1)], lats[(lats > 25.0) & (lats < 35.0)]
    )
    np.testing.assert_array_equal(
        raster.lons[kept.any(axis=0)], np.arange(-50.0, 51.0, 5.0)
    )


def test_reconstruct_grid_with_one_node_on_a_plate(two_plate_model):
    from gplately.grids import reconstruct_grid

    grid = np.arange(4.0).reshape(2, 2)
    reconstructed = reconstruct_grid(
        grid,
        two_plate_model.static_polygons,
        two_plate_model.rotation_model,
        1,
        extent=(99.0, 101.0, 59.0, 61.0),
    )
    np.testing.assert_array_equal(reconstructed, [[np.nan, 1.0], [np.nan, np.nan]])


def test_regrid_command_resamples_a_region_stored_as_two_pieces(tmp_path):
    lon = np.concatenate((np.arange(0.0, 51.0), np.arange(310.0, 360.0)))
    filename = _write_wave(tmp_path / "grid.nc", lon, np.arange(-40.0, 1.0))
    _regrid(filename, tmp_path / "out.nc", "-r", 5)
    grid, lons, lats = gplately.read_netcdf_grid(
        str(tmp_path / "out.nc"), return_grids=True
    )
    np.testing.assert_array_equal(lons, np.arange(-50.0, 51.0, 5.0))
    np.testing.assert_allclose(grid, _wave(*np.meshgrid(lons, lats)), atol=1e-10)


def test_raster_realign_is_deprecated(tmp_path):
    """GPlately 2.0 took it: to -180 to 180, with the south first. It was an error."""
    lons, lats = np.arange(0.0, 361.0, 10.0), np.arange(90.0, -91.0, -10.0)
    filename = _write_wave(tmp_path / "grid.nc", lons, lats)
    for realign in (False, True):
        for data in (filename, _wave(*np.meshgrid(lons, lats))):
            with pytest.warns(DeprecationWarning, match="realign"):
                raster = gplately.Raster(
                    data, extent=(0, 360, 90, -90), realign=realign
                )
            assert raster.extent == (
                (-180, 180, -90, 90) if realign else (0, 360, 90, -90)
            )
            np.testing.assert_allclose(
                raster.data, _wave(*np.meshgrid(raster.lons, raster.lats)), atol=1e-10
            )
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        gplately.Raster(filename)


@pytest.mark.parametrize(
    "lons",
    [
        np.arange(-180.0, 181.0, 10.0),
        np.arange(-180.0, 180.0, 10.0),
        np.arange(0.0, 361.0, 10.0),
        np.arange(180.0, -181.0, -10.0),
        np.arange(100.0, 181.0, 10.0),
        np.arange(-180.0, -99.0, 10.0),
        np.arange(150.0, 211.0, 10.0),
    ],
)
def test_nodes_on_the_dateline_are_in_polygons_that_end_there(lons):
    """Polygons are often cut at the dateline. One that only has the side of it that a node
    was not looked up on had no such node: half of them, in the two columns that are the
    dateline."""
    lats = np.arange(-85.0, 86.0, 10.0)
    polygons = [  # (none has an edge along a parallel that has nodes)
        pygplates.PolygonOnSphere([(-48, 142), (-48, 180), (-2, 180), (-2, 142)]),
        pygplates.PolygonOnSphere([(3, -180), (3, -142), (47, -142), (47, -180)]),
        pygplates.PolygonOnSphere([(61, 141), (62, 180), (72, 180), (72, 141)]),
        pygplates.PolygonOnSphere([(61, -141), (62, -180), (72, -180), (72, -141)]),
    ]
    grid = gplately.grids.rasterise(
        polygons,
        key=[1.0, 2.0, 3.0, 3.0],
        extent=(lons[0], lons[-1], lats[0], lats[-1]),
        shape=(lats.size, lons.size),
    )
    expected = np.zeros((lats.size, lons.size))
    for value, polygon in zip((1, 2, 3, 3), polygons):
        for i, lat in enumerate(lats):
            for j, lon in enumerate(lons):
                if polygon.is_point_in_polygon(pygplates.PointOnSphere(lat, lon)):
                    expected[i, j] = value
    assert (expected[:, np.abs(lons) == 180] > 0).any()
    np.testing.assert_array_equal(np.nan_to_num(grid), expected)


@pytest.mark.parametrize("spacings", [(2.0, 2.0), (4.0, 0.5), (0.5, 4.0)])
def test_reconstruct_grid_regional(two_plate_model, spacings):
    """A node has a value if it was in the grid before it moved with its plate, and otherwise
    has none. (Near the edges, that was decided by its distance from the nearest node.)
    """
    from gplately.grids import reconstruct_grid

    lons = np.arange(110.0, 150.1, spacings[0])
    lats = np.arange(30.0, 70.1, spacings[1])
    grid = reconstruct_grid(
        _wave(*np.meshgrid(lons, lats)),
        two_plate_model.static_polygons,
        two_plate_model.rotation_model,
        15,  # 7.5 degrees, so not a whole number of cells
        extent=(110, 150, 30, 70),
    )
    raster = gplately.Raster(grid, lons=lons, lats=lats)
    half_a_cell = 0.5 * np.array(spacings)
    _assert_reconstructed(
        raster,
        two_plate_model,
        15,
        max(spacings),
        (
            110 - half_a_cell[0],
            150 + half_a_cell[0],
            30 - half_a_cell[1],
            70 + half_a_cell[1],
        ),
    )


def test_reconstruct_grid_with_nothing_on_a_plate(two_plate_model):
    from gplately.grids import reconstruct_grid

    reconstructed = reconstruct_grid(
        np.zeros((5, 5)),
        two_plate_model.static_polygons,
        two_plate_model.rotation_model,
        10,
        extent=(50, 60, -10, 10),
    )
    assert np.isnan(reconstructed).all()


def test_reconstruct_grid_to_the_same_time_reads_the_file(tmp_path, two_plate_model):
    """It returned the filename."""
    from gplately.grids import reconstruct_grid

    lons, lats = np.arange(110.0, 161.0, 5.0), np.arange(-20.0, 21.0, 5.0)
    filename = _write_wave(tmp_path / "grid.nc", lons, lats)
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # (It warned that it had nothing to do.)
        grid = reconstruct_grid(
            filename,
            two_plate_model.static_polygons,
            two_plate_model.rotation_model,
            0,
        )
    np.testing.assert_array_equal(grid, _wave(*np.meshgrid(lons, lats)))


@pytest.mark.parametrize("extent", [(-20, 60, -40, 40), (140, 220, -40, 40)])
def test_nodes_in_the_hole_of_a_polygon_are_not_in_it(extent):
    """Holes were ignored: a node in one was on the plate of the polygon around it."""
    west, east, south, north = extent

    def box(margin):
        return [
            (south + margin, west + margin),
            (south + margin, east - margin),
            (north - margin, east - margin),
            (north - margin, west + margin),
        ]

    polygon = pygplates.PolygonOnSphere(box(5.0), [box(25.0)])
    raster = gplately.Raster(np.ones((41, 41)), extent=extent)
    kept = np.isfinite(raster.clip_by_polygons([polygon]).data)
    expected = [
        [
            polygon.is_point_in_polygon(pygplates.PointOnSphere(lat, lon))
            for lon in raster.lons
        ]
        for lat in raster.lats
    ]
    assert not kept[20, 20] and kept[8, 8]
    np.testing.assert_array_equal(kept, expected)

    for options in (
        {},
        dict(force_ccw=True),
        dict(validate=True),
        dict(force_ccw=True, validate=True),
    ):
        shapes = gplately.geometry.pygplates_to_shapely(polygon, **options)
        area = sum(shape.area for shape in getattr(shapes, "geoms", [shapes]))
        assert area == pytest.approx(70**2 - 30**2, rel=0.1)
        if "force_ccw" in options:
            # (Matplotlib fills the holes that go the same way as the exterior.)
            for shape in getattr(shapes, "geoms", [shapes]):
                assert shape.exterior.is_ccw
                assert not any(hole.is_ccw for hole in shape.interiors)


@pytest.fixture(scope="module")
def six_plate_model():
    """Six plates that cover the globe (the faces of a cube, turned a little so that their edges
    are at no node), and go up to 100 degrees by 100 Ma, about poles all over the globe.
    """
    turned = pygplates.FiniteRotation((37.0, 23.0), 0.3)
    corners = [
        turned * pygplates.PointOnSphere(*(np.array(corner) / np.sqrt(3.0)))
        for corner in (
            (1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1),
            (-1, 1, 1), (-1, 1, -1), (-1, -1, 1), (-1, -1, -1),
        )
    ]  # fmt: skip
    rng = np.random.default_rng(5)
    polygons, rotations = [], []
    for plate_id, face in enumerate(
        (
            (0, 1, 3, 2),
            (4, 5, 7, 6),
            (0, 1, 5, 4),
            (2, 3, 7, 6),
            (0, 2, 6, 4),
            (1, 3, 7, 5),
        ),
        start=1,
    ):
        feature = pygplates.Feature()
        feature.set_geometry(pygplates.PolygonOnSphere([corners[i] for i in face]))
        feature.set_reconstruction_plate_id(plate_id)
        feature.set_valid_time(200.0, 0.0)
        polygons.append(feature)
        pole, angle = rng.normal(size=3), rng.uniform(-100.0, 100.0)
        pole = pygplates.PointOnSphere(*(pole / np.linalg.norm(pole)))
        rotations.append(
            pygplates.Feature.create_total_reconstruction_sequence(
                0,
                plate_id,
                pygplates.GpmlIrregularSampling(
                    [
                        pygplates.GpmlTimeSample(
                            pygplates.GpmlFiniteRotation(
                                pygplates.FiniteRotation(
                                    pole, np.radians(angle * time / 100.0)
                                )
                            ),
                            time,
                        )
                        for time in (0.0, 100.0)
                    ]
                ),
            )
        )
    return gplately.PlateReconstruction(
        pygplates.RotationModel(rotations),
        static_polygons=pygplates.FeatureCollection(polygons),
    )


def _in_a_global_raster(raster, model, spacing):
    """`raster` as part of a global one, that has no values around it."""
    lons = raster.lons[0] + spacing * np.arange(round(360 / spacing))
    lats = np.arange(-90.0 + (raster.lats[0] + 90.0) % spacing, 90.1, spacing)
    data = np.full((lats.size, lons.size), np.nan)
    row = round((raster.lats[0] - lats[0]) / spacing)
    data[row : row + raster.lats.size, : raster.lons.size] = raster.data
    return gplately.Raster(data, model, lons=lons, lats=lats)


def _assert_has_all_of(regional, whole):
    """Every value of the global raster `whole` is in `regional`, at its longitude and
    latitude."""
    rows, columns = np.nonzero(np.isfinite(whole.data))
    lons, lats = whole.lons[columns], whole.lats[rows]
    assert rows.size > 0
    # (Its value at the node: NaN if the node is not in it.)
    values = regional.query(lons, lats)
    at_node = np.min(np.abs(np.subtract.outer(lats, regional.lats)), axis=1) < 1e-6
    around = np.mod(np.subtract.outer(lons, regional.lons) + 180.0, 360.0) - 180.0
    at_node &= np.min(np.abs(around), axis=1) < 1e-6
    lost = ~at_node | np.isnan(values)
    assert not lost.any(), (lost.sum(), rows.size, lons[lost][:5], lats[lost][:5])
    np.testing.assert_array_equal(values, whole.data[rows, columns])


@pytest.mark.parametrize("seed", range(32))
def test_no_value_is_outside_a_reconstructed_regional_raster(
    monkeypatch, six_plate_model, seed
):
    """Its extent was worked out from the corners of cells, and then from the outlines of what
    is on each plate. Both left out rows or columns with values, near the poles above all.
    """
    rng = np.random.default_rng(seed)
    spacing = (2.0, 4.0, 5.0)[seed % 3]
    west, south = spacing * rng.integers(-180 // spacing, 180 // spacing), -90.0
    # A quarter of them go nearly all the way round, and a quarter have a row at a pole, or one
    # next to it. (Half of those are narrow.)
    width = (
        360 - spacing * rng.integers(2, 6) if seed % 4 == 0 else rng.uniform(20, 330)
    )
    height = rng.uniform(25, 60) if seed % 4 == 1 else rng.uniform(10, 170)
    south += spacing * rng.integers(1, (180 - height) // spacing)
    if seed % 4 == 1:
        width = rng.uniform(20, 35) if seed % 16 < 8 else width
        beside_the_pole = spacing * rng.integers(0, 2)
        south = (
            -90.0 + beside_the_pole
            if seed % 8 == 1
            else 90.0 - beside_the_pole - spacing * (height // spacing - 1)
        )
    lons = west + spacing * np.arange(max(width // spacing, 2))
    lats = south + spacing * np.arange(max(height // spacing, 2))
    raster = _wave_raster(lons, lats[lats <= 90.0], six_plate_model)

    reconstructed = raster.reconstruct(100)
    whole = _in_a_global_raster(raster, six_plate_model, spacing).reconstruct(100)
    _assert_has_all_of(reconstructed, whole)
    # And there is no more of it than need be. (But two rows and columns, at least.)
    has_values = np.isfinite(reconstructed.data)
    assert has_values[[0, -1]].any(axis=1).all() or len(has_values) == 2
    if reconstructed.lons[-1] - reconstructed.lons[0] < 350.0:
        assert has_values[:, [0, -1]].any(axis=0).all() or has_values.shape[1] == 2
        # From -180 to 180 on, unless that goes on past 360.
        first, last = reconstructed.lons[[0, -1]]
        assert -180.0 <= first < 180.0 or (first < -180.0 and last + 360.0 > 360.0)
        assert last <= 360.0

    # The same for all of it with one rotation: the frame of plate 1 to that of plate 2.
    options = dict(from_rotation_reference_plate=1, to_rotation_reference_plate=2)
    model = six_plate_model.rotation_model
    options.update(
        reconstruction_time=70,
        from_rotation_features_or_model=model,
        to_rotation_features_or_model=model,
    )
    rotated = raster.rotate_reference_frames(**options)
    _assert_has_all_of(
        rotated,
        _in_a_global_raster(raster, None, spacing).rotate_reference_frames(**options),
    )

    # Working out where it could go only saves time. The result is the same with more steps of
    # that, and with none: all of the globe.
    for name, value in (
        ("_MANY_NODES", 10),
        ("Raster._window_moved_to", lambda *_: (-180.0, 180.0, -90.0, 90.0)),
    ):
        with monkeypatch.context() as patch:
            patch.setattr(f"gplately.raster.{name}", value)
            for result, again in (
                (reconstructed, raster.reconstruct(100)),
                (rotated, raster.rotate_reference_frames(**options)),
            ):
                np.testing.assert_allclose(again.lons, result.lons, atol=1e-9)
                np.testing.assert_allclose(again.lats, result.lats, atol=1e-9)
                np.testing.assert_array_equal(again.data, result.data)


@pytest.mark.parametrize("seed", range(12))
def test_nowhere_is_ruled_out_that_a_regional_raster_goes_to(
    monkeypatch, six_plate_model, seed
):
    """With cells much smaller than the blocks of the globe that are ruled out (2 degrees)."""
    rng = np.random.default_rng(seed)
    spacing, size = 0.25, rng.integers(8, 50, 2)
    # Half of them in the few degrees at a pole, and a quarter around the dateline.
    west = (
        180.0 - spacing * rng.integers(0, 8)
        if seed % 4 == 1
        else rng.uniform(-180, 180)
    )
    south = rng.uniform(-90.0, 90.0 - spacing * size[0])
    if seed % 2 == 0:
        south = (-90.0 if seed % 4 == 0 else 90.0 - spacing * (size[0] - 1)) + (
            spacing * rng.integers(0, 3) * (1 if seed % 4 == 0 else -1)
        )
    raster = _wave_raster(
        west + spacing * np.arange(size[1]),
        south + spacing * np.arange(size[0]),
        six_plate_model,
    )
    options = dict(from_rotation_reference_plate=1, to_rotation_reference_plate=2)
    model = six_plate_model.rotation_model

    def results():
        yield raster.reconstruct(100)
        yield raster.rotate_reference_frames(None, seed + 1.0, model, model, **options)

    expected = list(results())
    monkeypatch.setattr(
        "gplately.raster.Raster._window_moved_to",
        lambda *_: (-180.0, 180.0, -90.0, 90.0),
    )
    for result, again in zip(expected, results()):
        assert result.shape == again.shape
        np.testing.assert_allclose(result.lons, again.lons, atol=1e-9)
        np.testing.assert_allclose(result.lats, again.lats, atol=1e-9)
        np.testing.assert_array_equal(result.data, again.data)


@pytest.mark.parametrize("south_first", [True, False])
@pytest.mark.parametrize("window", [(-150, 208, -90, 90), (-180, 180, -90, 90)])
def test_part_of_the_globe_with_something_in_it(window, south_first):
    """The rows and columns of the raster that a regional one moves to."""
    from gplately.lib.move_raster import fitted, nodes_within

    lons, lats = np.arange(10.0, 51.0, 10.0), np.arange(-20.0, 21.0, 10.0)
    lats = lats if south_first else lats[::-1]
    # All longitudes, if no more than a cell of them is ruled out.
    all_lons, all_lats = nodes_within(lons, lats, window)
    np.testing.assert_allclose(all_lons, np.arange(-180.0, 181.0, 10.0))
    np.testing.assert_allclose(np.sort(all_lats), np.arange(-90.0, 91.0, 10.0))
    assert (all_lats[0] < all_lats[-1]) == south_first

    def part(at_lons, at_lats, among=all_lons):
        rows = np.array([np.argmin(np.abs(all_lats - lat)) for lat in at_lats])
        columns = np.array([np.argmin(np.abs(among - lon)) for lon in at_lons])
        new_lons, new_lats, rows, columns = fitted(
            among, all_lats, rows, columns, lons, lats
        )
        # Everything is still where it was.
        np.testing.assert_allclose(new_lats[rows], at_lats)
        np.testing.assert_allclose(np.mod(new_lons[columns] - at_lons, 360.0), 0.0)
        assert (new_lats[0] < new_lats[-1]) == south_first
        return new_lons.tolist(), sorted(new_lats)

    # Across the dateline.
    assert part([170, -170], [0, 30]) == ([170, 180, 190], [0, 10, 20, 30])
    # A single node: two rows and columns, so that they have a spacing.
    for lat in (-90, 0, 90):
        part_lons, part_lats = part([50], [lat])
        assert part_lons == [50, 60]
        assert len(part_lats) == 2 and part_lats[1] - part_lats[0] == 10
        assert -90 <= part_lats[0] and part_lats[1] <= 90
    # Two gaps are the widest: which is left out does not depend on where the nodes start.
    from_40 = 40.0 + 10.0 * np.arange(35)
    assert part([-90, 90], [0, 10]) == part([270, 90], [0, 10], among=from_40)


def test_regional_raster_reaches_a_pole_if_less_than_a_cell_from_it():
    raster = gplately.Raster(
        np.ones((3, 4)), lons=np.arange(4.0) * 4.0, lats=np.array([77.5, 82.5, 87.5])
    )
    west, east, south, north = raster._outer_edges()
    assert north == 90.0 and 74.0 < south <= 75.0
    opposite = gplately.Raster(raster.data, lons=raster.lons, lats=-raster.lats)
    assert opposite._outer_edges() == (west, east, -north, -south)
    assert -2.5 < west <= -2.0 and 14.0 <= east < 14.5
    raster = gplately.Raster(
        np.ones((3, 4)), lons=np.arange(4.0), lats=np.array([-86.0, -87.0, -88.0])
    )
    assert -89.0 < raster._outer_edges()[2] < -88.5
    # (As when it is sampled.)
    assert np.isnan(raster.query(np.array([1.0]), np.array([-89.0])))[0]


@pytest.mark.parametrize("distance", [0.01, 1.0, 20.0])
@pytest.mark.parametrize(
    "edges",
    [(-20, 30, -10, 40), (170, 200, 60, 89), (100, 101, -90, -85), (0, 350, -5, 5)],
)
def test_points_in_or_near_a_rectangle(edges, distance):
    from gplately.lib.move_raster import in_or_near

    west, east, south, north = edges
    rng = np.random.default_rng(3)
    # Points that are at that distance from some on the edges of it, and inside it.
    lons, lats = rng.uniform(west, east, 4000), rng.uniform(south, north, 4000)
    lons[:1000], lons[1000:2000] = west, east
    lats[2000:3000], lats[3000:] = south, north
    bearings = rng.uniform(0.0, 2.0 * np.pi, 4000)
    lat, far = np.radians(lats), np.radians(distance)
    far_lats = np.arcsin(
        np.sin(lat) * np.cos(far) + np.cos(lat) * np.sin(far) * np.cos(bearings)
    )
    far_lons = lons + np.degrees(
        np.arctan2(
            np.sin(bearings) * np.sin(far) * np.cos(lat),
            np.cos(far) - np.sin(lat) * np.sin(far_lats),
        )
    )
    far_lons = np.mod(far_lons + 180.0, 360.0) - 180.0
    far_lats = np.degrees(far_lats)
    assert in_or_near(lons, lats, edges, distance).all()
    assert in_or_near(far_lons, far_lats, edges, distance * (1.0 + 1e-6)).all()
    # But not all of the globe is.
    if distance <= 1.0:
        middle = np.array([0.5 * (south + north)])
        assert not in_or_near(np.array([west - 4.0]), middle, edges, 0.01).any()
        assert not in_or_near(np.array([east + 4.0]), middle, edges, 0.01).any()


@pytest.mark.parametrize("seed", range(4))
def test_only_blocks_and_polygons_with_none_of_a_regional_raster_are_ruled_out(
    monkeypatch, gplately_plate_reconstruction_object, seed
):
    """Each block of the globe, and each polygon, of a real model. (Leaving out one often makes no
    difference to the raster, so the tests of that would not notice.)"""
    from gplately.raster import Raster

    model = gplately_plate_reconstruction_object
    rng = np.random.default_rng(seed)
    whole_globe = (-180.0, 180.0, -90.0, 90.0)
    moves = []

    def window(self, *args):
        moves.append(self._blocks_moved_to(whole_globe, *args))
        return whole_globe

    monkeypatch.setattr(Raster, "_window_moved_to", window)
    in_polygons = 0
    for index in range(12):
        spacing = (0.5, 0.25, 1.0)[index % 3]
        shape = rng.integers(3, 60, 2)
        south = rng.uniform(-90.0, 90.0 - spacing * (shape[0] - 1))
        if index % 4 == 0:
            south = -90.0 + spacing * rng.integers(0, 2)
        west = rng.uniform(-180.0, 180.0)
        raster = _wave_raster(
            west + spacing * np.arange(shape[1]),
            south + spacing * np.arange(shape[0]),
            model,
        )
        time = float(rng.choice([5, 60, 170, 220]))
        moved = raster.reconstruct(time)
        rows, columns = np.nonzero(np.isfinite(moved.data))
        # (A node that is on the edge of a block can be in either.)
        ruled_out = np.ones(len(rows), dtype=bool)
        for nudge in (-1e-6, 1e-6):
            in_rows = (moved.lats[rows] + 90.0 + nudge) / 2.0
            in_columns = np.mod(moved.lons[columns] + 180.0 + nudge, 360.0) / 2.0
            ruled_out &= ~moves[-1][
                np.clip(in_rows, 0, 89).astype(int), in_columns.astype(int)
            ]
        assert not ruled_out.any()

        # The polygons that some points of it are in, out to the edges of its cells.
        polygons, _ = raster._get_partitioning_polygons(
            model.static_polygons, 0.0, time
        )
        might_be_in = set(raster._might_be_in(polygons))
        assert len(might_be_in) < 0.5 * len(polygons)
        lons = rng.uniform(-0.5, shape[1] - 0.5, 60) * spacing + west
        lats = rng.uniform(-0.5, shape[0] - 0.5, 60) * spacing + south
        # (Not at a pole itself: some polygons only touch the raster there.)
        points = [
            pygplates.PointOnSphere(lat, lon)
            for lat, lon in zip(np.clip(lats, -89.99, 89.99), lons)
        ]
        for polygon_index, polygon in enumerate(polygons):
            if any(polygon.is_point_in_polygon(point) for point in points):
                assert polygon_index in might_be_in
                in_polygons += 1
    assert in_polygons > 20


@pytest.mark.parametrize("width", [130.0, 338.0, 345.0])
@pytest.mark.parametrize("spacing", [7.0, 3.7, 0.7])
@pytest.mark.parametrize("west", [-175.0, 0.0])
def test_regional_raster_with_a_spacing_that_does_not_divide_360(
    six_plate_model, west, spacing, width
):
    """It could be on more than a turn of longitudes (some of it twice), or on some past 360."""
    lons = west + spacing * np.arange(int(width / spacing) + 1)
    lats = np.arange(-40.0, 41.0, 8.0)
    raster = _wave_raster(lons, lats, six_plate_model)
    model = six_plate_model.rotation_model
    for index, moved in enumerate(
        (
            raster.rotate_reference_frames(
                None, 20, model, model, non_reference_plate=1
            ),
            raster.rotate_reference_frames(
                None,
                20,
                model,
                model,
                to_rotation_reference_plate=2,
                non_reference_plate=3,
            ),
            raster.reconstruct(5),
            raster.reconstruct(100),
        )
    ):
        np.testing.assert_allclose(np.diff(moved.lons), spacing)
        assert moved.lons[-1] - moved.lons[0] < 360.0
        assert moved.lons[0] < 180.0 and moved.lons[-1] <= 360.0
        assert np.isfinite(moved.data[:, [0, -1]]).any(axis=0).all()
        if index < 2:
            # It has the same area as it had. (The plates leave gaps, and overlap.)
            rows, _ = np.nonzero(np.isfinite(moved.data))
            area = np.cos(np.radians(moved.lats[rows])).sum()
            expected = np.cos(np.radians(lats)).sum() * len(lons)
            assert area == pytest.approx(expected, rel=0.05)


@pytest.mark.parametrize("spacing", [0.7, 0.5])
@pytest.mark.parametrize("west", [200.0, -160.0, 10.0])
def test_regional_raster_that_does_not_move_keeps_its_nodes(west, spacing):
    """They were up to half a cell out, on 0 to 360 and at a spacing that does not divide it."""
    lons = west + spacing * np.arange(60)
    model = _one_plate_model(
        pygplates.PolygonOnSphere([(0, 0), (0, 1), (1, 0)]), (90, 0), 0.0
    )
    raster = _wave_raster(lons, np.arange(-10.0, 11.0), model)
    models = (model.rotation_model, model.rotation_model)
    still = raster.rotate_reference_frames(None, 50, *models, non_reference_plate=1)
    np.testing.assert_allclose(still.lons, lons, atol=1e-9)
    np.testing.assert_array_equal(still.lats, raster.lats)
    np.testing.assert_array_equal(still.data, raster.data)


@pytest.mark.parametrize("west, angle", [(-179.0, -14.0), (150.0, 35.0), (2.0, -21.0)])
def test_regional_raster_that_moves_a_whole_number_of_cells(west, angle):
    """Round the pole, across the dateline or Greenwich: each node goes to a node."""
    lons = west + 0.7 * np.arange(40)
    polygon = pygplates.PolygonOnSphere([(0, 0), (0, 1), (1, 0)])
    still, moved = (
        _one_plate_model(polygon, (90, 0), by).rotation_model for by in (0.0, angle)
    )
    raster = _wave_raster(lons, np.arange(-10.0, 11.0), None)
    # (From the frame of one model to that of the other: the opposite way to the plate.)
    rotated = raster.rotate_reference_frames(
        None, 100, moved, still, non_reference_plate=1
    )
    np.testing.assert_array_equal(rotated.data, raster.data)
    np.testing.assert_allclose(
        np.mod(rotated.lons - (lons - angle) + 180.0, 360.0), 180.0, atol=1e-6
    )


def test_reconstruct_a_regional_raster_that_goes_between_two_nodes(
    gplately_plate_reconstruction_object,
):
    """There is no node at all where it might have gone."""
    raster = _wave_raster(
        np.array([-110.0, -90.0]),
        np.array([-38.0, -18.0]),
        gplately_plate_reconstruction_object,
    )
    moved = raster.reconstruct(100)
    assert np.isnan(moved.data).all()
    np.testing.assert_array_equal(moved.lons, raster.lons)
    np.testing.assert_array_equal(moved.lats, raster.lats)


def test_polygons_with_none_of_a_regional_raster_do_not_hide_it():
    """Where polygons overlap once they have moved, the last one has the node."""
    polygons = []
    for plate_id, west in ((1, 0), (2, 100)):
        feature = pygplates.Feature()
        feature.set_geometry(
            pygplates.PolygonOnSphere(
                [(-10, west), (10, west), (10, west + 20), (-10, west + 20)]
            )
        )
        feature.set_reconstruction_plate_id(plate_id)
        feature.set_valid_time(200.0, 0.0)
        polygons.append(feature)
    model = gplately.PlateReconstruction(
        pygplates.RotationModel(
            [_rotation_feature(1, (90, 0), 0.0), _rotation_feature(2, (90, 0), -90.0)]
        ),
        static_polygons=pygplates.FeatureCollection(polygons),
    )
    lats = np.arange(-5.0, 6.0)
    # The second plate goes from 100-120 E to 10-30 E, over half of the first. If it has none of
    # the raster then the first keeps all of its own.
    alone = _wave_raster(np.arange(2.0, 19.0), lats, model).reconstruct(100)
    np.testing.assert_array_equal(alone.lons, np.arange(2.0, 19.0))
    assert np.isfinite(alone.data).all()
    # And if it has, it covers the first, also where it brings nothing.
    both = _wave_raster(np.arange(2.0, 106.0), lats, model).reconstruct(100)
    row = both.data[5]
    np.testing.assert_allclose(
        row[both.lons == 5.0], _wave(np.array([5.0]), np.array([0.0]))
    )
    np.testing.assert_allclose(
        row[both.lons == 12.0], _wave(np.array([102.0]), np.array([0.0]))
    )


def _rotation_feature(plate_id, pole, angle):
    """That of a plate that rotates about a pole by 100 Ma."""
    samples = [
        pygplates.GpmlTimeSample(
            pygplates.GpmlFiniteRotation(
                pygplates.FiniteRotation(pole, np.radians(angle * time / 100.0))
            ),
            time,
        )
        for time in (0.0, 100.0)
    ]
    return pygplates.Feature.create_total_reconstruction_sequence(
        0, plate_id, pygplates.GpmlIrregularSampling(samples)
    )


def _one_plate_model(polygon, pole, angle):
    """A plate, with one polygon, that rotates about a pole by 100 Ma."""
    feature = pygplates.Feature()
    feature.set_geometry(polygon)
    feature.set_reconstruction_plate_id(1)
    feature.set_valid_time(200.0, 0.0)
    return gplately.PlateReconstruction(
        pygplates.RotationModel([_rotation_feature(1, pole, angle)]),
        static_polygons=pygplates.FeatureCollection([feature]),
    )


@pytest.mark.parametrize(
    "outline, hole, lons, lats",
    [
        # The raster starts in a hole of the polygon, and is all within its exterior.
        (
            [(-60, 60), (-60, 180), (20, 180), (20, 60)],
            [[(-30, 110), (-30, 125), (-10, 125), (-10, 110)]],
            (115, 140),
            (-25, -15),
        ),
        # The raster has a row at the pole, which is just outside the polygon.
        ([(-60, 70), (-60, 115), (-60, 160), (-89.7, 160), (-89.7, 70)], [], (100, 130), (-90, -70)),
    ],
)  # fmt: skip
def test_reconstruct_a_regional_raster_with_little_of_a_polygons_outline(
    outline, hole, lons, lats
):
    """Such a polygon was taken not to be in the raster."""
    model = _one_plate_model(pygplates.PolygonOnSphere(outline, hole), (10, 40), 35)
    raster = _wave_raster(
        np.arange(lons[0], lons[1] + 1.0), np.arange(lats[0], lats[1] + 1.0), model
    )
    whole = _in_a_global_raster(raster, model, 1.0).reconstruct(100)
    assert np.isfinite(whole.data).sum() > 100
    _assert_has_all_of(raster.reconstruct(100), whole)


@pytest.mark.parametrize("dtype", [float, bool])
@pytest.mark.parametrize(
    "lons, lats", [((0, 1, 2), (87, 88, 89)), ((10,), (60,)), ((0, 1, 2, 3), (85,))]
)
def test_rotate_reference_frames_of_a_raster_with_few_nodes(lons, lats, dtype):
    """It was an error if no node of the output was in it, which for a raster with small cells
    is about half the time."""
    data = np.ones((len(lats), len(lons)), dtype=dtype)
    raster = gplately.Raster(data, lons=np.array(lons), lats=np.array(lats))
    still = _one_plate_model(
        pygplates.PolygonOnSphere([(0, 0), (0, 1), (1, 0)]), (90, 0), 0.0
    )
    numbers = []
    for pole in ((0, 0), (20, 50), (-40, 130), (60, 200), (5, 300)):
        for angle in (20.0, 70.0, 130.0):
            moved = _one_plate_model(
                pygplates.PolygonOnSphere([(0, 0), (0, 1), (1, 0)]), pole, angle
            )
            rotated = raster.rotate_reference_frames(
                None,
                100,
                still.rotation_model,
                moved.rotation_model,
                non_reference_plate=1,
            )
            assert rotated.data.dtype == dtype
            has_value = np.nan_to_num(rotated.data.astype(float)) == 1.0
            numbers.append(int(has_value.sum()))
            if numbers[-1] == 0:
                np.testing.assert_array_equal(rotated.lons, raster.lons)
                np.testing.assert_array_equal(rotated.lats, raster.lats)
    assert min(numbers) == 0 and max(numbers) > 0


@pytest.mark.parametrize("spacing", [0.1, 1.0, 5.0])
@pytest.mark.parametrize("west", [-180.0, 0.0, 150.0])
def test_rasterise_lines_beside_the_dateline(west, spacing):
    """The columns on it had all the lines that are within half a degree, whatever the spacing."""
    from gplately.grids._grids import _rasterise_at_nodes

    width = 360.0 if west < 150.0 else 60.0
    lons = west + spacing * np.arange(round(width / spacing) + 1)
    lats = np.arange(-60.0, 61.0, 5.0)
    distances = (0.3, -0.3, 2.0, -2.0)
    lines = [
        pygplates.PolylineOnSphere(
            [(15 * index - 40, 180 + distance), (15 * index - 28, 180 + distance)]
        )
        for index, distance in enumerate(distances)
    ]
    grid = _rasterise_at_nodes(lines, range(1, 5), lons, lats, 0, int)
    on_dateline = np.abs(np.mod(lons, 360.0) - 180.0) < 1e-6
    assert on_dateline.any()
    for index, distance in enumerate(distances):
        in_line = grid[:, on_dateline] == index + 1
        assert in_line.any(axis=0).all() == (abs(distance) < 0.5 * spacing)
        assert in_line.any() == (abs(distance) < 0.5 * spacing)
        assert (grid == index + 1).any()


def test_reconstructed_regional_raster_keeps_its_longitudes(two_plate_model):
    """Whether -180 to 180 or 0 to 360, when it hardly moves."""
    for west, east in ((-180, -130), (180, 230), (130, 180), (105, 200)):
        raster = _wave_raster(
            np.arange(west, east + 1.0), np.arange(-9.0, 10), two_plate_model
        )
        reconstructed = raster.reconstruct(2)  # one degree
        assert reconstructed.extent[:2] == (west + 1, east + 1)
    raster = _wave_raster(np.arange(0.0, 41.0), np.arange(-9.0, 10), two_plate_model)
    reconstructed = raster.reconstruct(1)
    assert (reconstructed.lons[0], reconstructed.lons[-1]) == (0, 40)


def test_reconstruct_booleans(two_plate_model):
    """There is no value for none, and NaN is True: so it is False, unless given."""
    lons, lats = np.arange(-180.0, 181.0, 5.0), np.arange(-90.0, 91.0, 5.0)
    raster = gplately.Raster(
        np.ones((37, 73), dtype=bool), two_plate_model, lons=lons, lats=lats
    )
    on_plate = np.isfinite(_where_it_was(two_plate_model, lons, lats, 20)[0])
    for fill_value, expected in ((None, on_plate), (False, on_plate), (True, True)):
        reconstructed = raster.reconstruct(20, fill_value=fill_value)
        assert reconstructed.data.dtype == bool
        np.testing.assert_array_equal(reconstructed.data, expected)


@pytest.mark.parametrize("shape", [(1, 10), (10, 1), (1, 1)])
def test_raster_with_one_row_or_column(two_plate_model, shape):
    """A single one is a degree wide."""
    lons, lats = 120.0 + np.arange(shape[1]), -20.0 + np.arange(shape[0])
    data = np.arange(1.0, np.prod(shape) + 1.0).reshape(shape)
    raster = gplately.Raster(data, two_plate_model, lons=lons, lats=lats)
    points = np.array([lons[-1] + 0.4, lons[-1] + 0.6]), np.array([lats[-1]] * 2)
    for values in (
        raster.query(*points),
        raster.interpolate(*points),
        raster.interp(lons=points[0], lats=points[1]),
    ):
        np.testing.assert_array_equal(values, [data[-1, -1], np.nan])
    reconstructed = raster.reconstruct(10)  # 5 degrees east
    np.testing.assert_array_equal(
        reconstructed.query(lons + 5.0, np.full(lons.size, lats[0])), data[0]
    )


def test_raster_takes_arguments_by_position_as_in_gplately_2_0():
    data = np.zeros((19, 37))
    raster = gplately.Raster(data, None, "global", None, None, None, 10.0, "upper")
    assert (raster.time, raster.origin) == (10.0, "upper")
    with pytest.warns(DeprecationWarning, match="realign"):
        gplately.Raster(data, None, "global", False)
    with pytest.raises(ValueError, match="cannot be negative"):
        gplately.Raster(data, time=-1)


def test_raster_checks_its_coordinates():
    data = np.zeros((3, 4))
    with pytest.raises(ValueError, match="both"):
        gplately.Raster(data, lons=[1, 2, 3, 4])
    with pytest.raises(ValueError, match="longitudes .* in order"):
        gplately.Raster(data, lons=[1, 3, 2, 4], lats=[1, 2, 3])
    with pytest.raises(ValueError, match="latitudes .* in order"):
        gplately.Raster(data, lons=[1, 2, 3, 4], lats=[1, 2, 2])


def test_setting_data_of_another_shape_keeps_the_origin():
    """A raster stored north first was taken to be south first."""
    raster = gplately.Raster(np.zeros((3, 4)), extent=(0, 30, 20, 0))
    raster.data = np.ones((5, 7))
    assert raster.shape == (5, 7) and raster.extent == (0, 30, 20, 0)


def test_missing_values_of_packed_data_are_not_those_of_the_unpacked(tmp_path):
    """The file's missing value is in the units it is packed in."""
    import netCDF4

    filename = str(tmp_path / "grid.nc")
    with netCDF4.Dataset(filename, "w") as cdf:
        for name, size in (("lon", 3), ("lat", 2)):
            cdf.createDimension(name, size)
            cdf.createVariable(name, "f8", (name,))[:] = np.arange(size)
        z = cdf.createVariable("z", "i2", ("lat", "lon"), fill_value=-100)
        z.scale_factor = 0.1
        z[:] = np.ma.masked_equal([[-100.0, 20.0, 30.0], [40.0, 50.0, -999.0]], -999.0)
    expected = [[-100, 20, 30], [40, 50, np.nan]]
    np.testing.assert_allclose(
        np.asarray(gplately.read_netcdf_grid(filename)), expected
    )
    np.testing.assert_allclose(gplately.Raster(filename).data, expected)


def _values_on_map(lons, lats):
    """1 in a box around the dateline, 0.5 in one at 40 to 70 E, and 0 elsewhere."""
    lons, lats = np.meshgrid(np.mod(lons, 360.0), lats)
    in_box = (np.abs(lons - 185.0) < 15.0) & (np.abs(lats - 45.0) < 15.0)
    in_other_box = (np.abs(lons - 55.0) < 15.0) & (np.abs(lats - 45.0) < 12.0)
    return np.where(in_box, 1.0, np.where(in_other_box, 0.5, 0.0))


def _draw_values_on_map(figure):
    """Those boxes as polygons, in the colours that viridis has for them."""
    for west, east, south, north, colour in (
        (170, 180, 30, 60, "253/231/37"),
        (180, 200, 30, 60, "253/231/37"),
        (
            -180,
            -160,
            30,
            60,
            "253/231/37",
        ),  # (they do not wrap on a map with no projection)
        (40, 70, 33, 57, "33/145/140"),
    ):
        lons, lats = np.arange(west, east + 1.0), np.arange(south, north + 1.0)
        figure.plot(
            x=np.r_[lons, 0 * lats + east, lons[::-1], 0 * lats + west],
            y=np.r_[0 * lons + south, lats, 0 * lons + north, lats[::-1]],
            fill=colour,
        )


def _picture(figure, tmp_path, dpi=80):
    import matplotlib.image

    filename = str(tmp_path / "map.png")
    figure.savefig(filename, dpi=dpi, crop=True)
    return matplotlib.image.imread(filename)[..., :3]


def _pygmt_map(tmp_path, grid, region, projection, **kwargs):
    """The picture that ``plot_grid()`` draws, on red."""
    pygmt = pytest.importorskip("pygmt")
    from gplately.plot.pygmt_plot import PygmtPlotEngine

    figure = pygmt.Figure()
    figure.basemap(region=region, projection=projection, frame="+gred")
    PygmtPlotEngine().plot_grid(figure, grid, **dict(dict(cmap="viridis"), **kwargs))
    return _picture(figure, tmp_path)


def _pygmt_maps(tmp_path, draws, region, projection, background="red"):
    """A picture of a column of maps, with what each of `draws` draws on one. (They are on one
    figure since it takes longest to save it.)"""
    pygmt = pytest.importorskip("pygmt")

    figure = pygmt.Figure()
    for draw in draws:
        figure.basemap(region=region, projection=projection, frame=f"+g{background}")
        draw(figure)
        figure.shift_origin(yshift="11c")
    return _picture(figure, tmp_path)


@pytest.mark.parametrize(
    "region, projection",
    [
        ("d", "Q0/10c"),  # cylindrical equidistant
        ("g", "Q180/10c"),
        ("d", "N180/10c"),  # Robinson, GPlately's own map
        ("d", "H0/10c"),  # Hammer
        ("-180/180/20/90", "S0/90/10c"),  # polar stereographic
        ("-180/180/-75/75", "M0/10c"),  # Mercator
        ("150/230/20/80", "Q190/10c"),
        ("-180/180/-90/90", "X10c/5c"),  # not a projection
        ("-90/270/-90/90", "X10c/5c"),
    ],
)
def test_pygmt_draws_grids_where_they_are(tmp_path, region, projection):
    """GMT misplaces some: a global one on 0 to 360 without its first column again at the end, a
    region across the edge of the map (in the projection of the first two), and one that goes
    nearly all the way round."""
    pytest.importorskip("pygmt")
    from scipy.ndimage import binary_dilation, binary_erosion
    from gplately.plot.pygmt_plot import PygmtPlotEngine

    lats = np.arange(-90.0, 91.0, 1.0)
    is_whole_globe = not region.endswith(("90", "80")) or projection.startswith("X")
    grids = [
        (np.arange(-180.0, 181.0), lats),
        (np.arange(0.0, 361.0), lats[::-1]),
        (np.arange(0.0, 360.0), lats),
        (np.arange(0.125, 360.0, 0.25), lats),
        # (Not quite once round, by rounding.)
        (((np.arange(4320) + 0.5) / 12.0).astype("f4"), lats),
        (np.arange(-179.5, 180.0), lats),
        (np.arange(-179.5, 180.0), np.arange(-89.5, 90.0)),
        (np.arange(-180.0, 181.0), lats[110:]),  # (from memory, not there in Mercator)
        (np.arange(-200.0, 161.0), lats),
        (np.arange(35.0, 236.0), lats),
        (np.arange(30.0, 231.0), lats[100:171]),
        # GMT took these to be a cell wider than they are, from the rounding of their first step.
        (np.linspace(-180.0, 180.0, 1081), lats),
        (np.linspace(-180.0, 180.0, 2161, dtype=np.float32), lats),
    ]
    if is_whole_globe and not projection.startswith("X"):
        grids += [
            (-30.0 + 0.7 * np.arange(515), lats),
            (0.3 + 0.7 * np.arange(515), lats[::-1]),
        ]

    def draw(lons, lats):
        raster = gplately.Raster(_values_on_map(lons, lats), lons=lons, lats=lats)
        return lambda figure: PygmtPlotEngine().plot_grid(
            figure, raster, cmap="viridis"
        )

    expected, drawn = (
        _pygmt_maps(tmp_path, draws, region, projection, background)
        for draws, background in (
            ([_draw_values_on_map] * len(grids), "68/1/84"),
            ([draw(*grid) for grid in grids], "red"),
        )
    )
    assert expected.shape == drawn.shape
    expected, drawn = (
        [
            np.abs(picture - colour).max(axis=-1) < 0.1
            for colour in ((0.99, 0.91, 0.14), (0.13, 0.57, 0.55))
        ]
        for picture in (expected, drawn)
    )
    # To within a cell or so, which is a few pixels. (GMT interpolates between them.)
    outside = ~binary_dilation(expected[0] | expected[1], iterations=5)
    assert outside.mean() > 0.4
    for box, expected_box, is_there in zip(drawn, expected, (True, is_whole_globe)):
        inside = binary_erosion(
            expected_box, iterations=5 if projection.startswith("S") else 3
        )
        assert inside.any() or not is_there
        for wrong in (inside & ~box, outside & box):
            # (The last grid is on the map at the top.)
            rows = np.flatnonzero(wrong.any(axis=1)) / len(wrong)
            which = {len(grids) - 1 - int(row * len(grids)) for row in rows}
            assert not wrong.any(), [grids[k][0][[0, -1]] for k in sorted(which)]


@pytest.mark.parametrize(
    "region, projection",
    [("d", "Q0/12c"), ("g", "Q180/12c"), ("d", "N180/12c"), ("d", "H0/12c")],
)
def test_pygmt_draws_regions_beside_the_edge_of_the_map(tmp_path, region, projection):
    """GMT stretched or squeezed those that were given on the turn beside that of the map."""
    pytest.importorskip("pygmt")
    from gplately.plot.pygmt_plot import PygmtPlotEngine

    def draw(lons, lats):
        values = np.add.outer(np.cos(np.radians(lats)), np.sin(np.radians(3 * lons)))
        raster = gplately.Raster(values, lons=lons, lats=lats)
        return lambda figure: PygmtPlotEngine().plot_grid(
            figure, raster, cmap="viridis", nan_transparent=True
        )

    # 70 degrees either side of the dateline and of Greenwich, by nodes and by cells.
    grids, widths = [], []
    for first, spacing, offset in (
        (110.0, 1.0, 0.0),
        (180.0, 1.0, 0.0),
        (0.0, 1.0, 0.0),
        (290.0, 1.0, 0.0),
        (110.0, 1.0, 0.75),
        (180.0, 0.5, 0.25),
        (290.0, 0.5, 0.25),
        (112.0, 8.0, 4.0),  # its last cell, from 176 to 184, is across the dateline
    ):
        lons = first + offset + spacing * np.arange(round(70 / spacing) + (offset == 0))
        south = -64.0 if spacing == 8.0 else -60.0
        lats = np.arange(south + offset % spacing, 60.1, spacing)
        grids.append((lons, 360.0 if first < 180 else -360.0, lats))
        # (The last is of 72 degrees, but across the edge GMT draws only to the outer nodes.)
        widths.append(pytest.approx(70.0, abs=2.5 if spacing < 8.0 else 6.0))
    drawn, on_another_turn = (
        _pygmt_maps(
            tmp_path,
            [draw(lons + is_turned * turn, lats) for lons, turn, lats in grids],
            region,
            projection,
        )
        for is_turned in (0, 1)
    )
    np.testing.assert_allclose(drawn, on_another_turn, atol=0.02)
    if projection.startswith("Q"):
        # Along the middle of each map: they are 11 cm from one to the next, and 6 cm high.
        rows = len(drawn) - 1 - ((np.arange(8) * 11.0 + 3.0) / 2.54 * 80).astype(int)
        for row, width in zip(rows, widths):
            is_drawn = np.abs(drawn[row] - (1, 0, 0)).max(axis=-1) > 0.1
            assert is_drawn.mean() * 360.0 == width


@pytest.mark.parametrize("dtype", [bool, "u1", "i2", "i8", "f4"])
def test_pygmt_draws_grids_of_any_type(tmp_path, dtype):
    lons, lats = np.arange(-180.0, 181.0, 5.0), np.arange(-90.0, 91.0, 5.0)
    picture = _pygmt_map(
        tmp_path,
        gplately.Raster(
            (_values_on_map(lons, lats) > 0.0).astype(dtype), lons=lons, lats=lats
        ),
        "d",
        "Q0/10c",
    )
    is_yellow = np.abs(picture - (0.99, 0.91, 0.14)).max(axis=-1) < 0.1
    is_purple = np.abs(picture - (0.27, 0.0, 0.33)).max(axis=-1) < 0.1
    assert is_yellow.mean() > 0.01 and is_purple.mean() > 0.9


@pytest.mark.parametrize(
    "lons, lats, region",
    [
        ((-180, 181), (-90, 91), (-180, 180, -90, 90)),
        ((20, 61), (30, -31), (20, 60, -30, 30)),
        ((150, 211), (0, 31), (150, 210, 0, 30)),
        (
            (-179.5, 180),
            (-89.5, 90),
            (-180, 180, -90, 90),
        ),  # out to the edges of its cells
    ],
)
def test_pygmt_draws_a_grid_first(tmp_path, capfd, lons, lats, region):
    """With no map yet, it has the region of the grid. GMT took that of an earlier command."""
    pygmt = pytest.importorskip("pygmt")
    import matplotlib.image
    from gplately.plot.pygmt_plot import PygmtPlotEngine

    lons = np.arange(*lons, 1.0)
    lats = np.arange(*lats, 1.0 if lats[0] < lats[1] else -1.0)
    other, figure = pygmt.Figure(), pygmt.Figure()
    other.basemap(region="d", projection="X5c/3c", frame="+gred")
    figure._activate_figure()
    points = np.arange(5.0)
    pygmt.blockmean(x=points, y=points, z=points, region=[0, 10, 0, 10], spacing=1)
    raster = gplately.Raster(np.add.outer(lats, lons), lons=lons, lats=lats)
    PygmtPlotEngine().plot_grid(figure, raster, cmap="turbo")
    np.testing.assert_allclose(figure.region, region)
    filename = str(tmp_path / "map.png")
    figure.savefig(filename, dpi=50, crop=True)
    height, width, _ = matplotlib.image.imread(filename).shape
    shape = (region[1] - region[0]) / (region[3] - region[2])
    assert width / height == pytest.approx(shape, rel=0.03)
    assert max(width, height) == pytest.approx(15.0 / 2.54 * 50, abs=4)
    # (GMT's error that there is no map.)
    assert "ERROR" not in "".join(capfd.readouterr())


@pytest.mark.parametrize(
    "raster", ["array", "resample", "resize", "32 bits", "0 to 359"]
)
def test_pygmt_draws_a_global_grid_first(tmp_path, raster):
    """A map past a pole, or of more than once round, is an error of GMT, if only by rounding."""
    pygmt = pytest.importorskip("pygmt")
    from gplately.plot.pygmt_plot import PygmtPlotEngine

    lons, lats = np.arange(-179.5, 180.0), np.arange(-89.5, 90.0)
    raster = {
        "array": lambda: gplately.Raster(np.ones((180, 360))),
        "resample": lambda: _wave_raster(lons, lats).resample(0.4, 0.4),
        "resize": lambda: _wave_raster(lons, lats).resize(900, 450),
        # (By rounding, the edges of its cells are past the poles, and not quite at the dateline.)
        "32 bits": lambda: gplately.Raster(
            np.ones((2160, 4320), dtype=np.uint8),
            lons=((np.arange(4320) + 0.5) / 12.0 - 180.0).astype("f4"),
            lats=((np.arange(2160) + 0.5) / 12.0 - 90.0).astype("f4"),
        ),
        "0 to 359": lambda: _wave_raster(np.arange(360.0), np.arange(-90.0, 91.0)),
    }[raster]()
    figure = pygmt.Figure()
    PygmtPlotEngine().plot_grid(figure, raster, cmap="turbo")
    picture = _picture(figure, tmp_path)
    assert picture.shape[1] / picture.shape[0] == pytest.approx(2.0, rel=0.03)
    # A colour everywhere, and no white, black or gray. (But at the edge of the paper.)
    assert np.ptp(picture[2:-2, 2:-2], axis=-1).min() > 0.1
    # (Not exactly: PyGMT 0.20 gives a west of -179.99999999999997 for "32 bits".)
    west, east, south, north = figure.region
    assert (south, north) == pytest.approx((-90.0, 90.0))
    assert west == pytest.approx(-180.0) or west == pytest.approx(0.0)
    assert east - west == pytest.approx(360.0)


@pytest.mark.parametrize(
    "where", ["shifted", "panel", "logo", "colorbar", "colorbar from -2"]
)
def test_pygmt_draws_a_grid_first_after_something_that_is_not_a_map(
    tmp_path, capfd, where
):
    """It is the map that GMT makes for a grid. Asking GMT for its region made that a square."""
    pygmt = pytest.importorskip("pygmt")
    import matplotlib.image
    import xarray as xr
    from gplately.plot.pygmt_plot import PygmtPlotEngine

    lons, lats = np.arange(100.0, 161.0), np.arange(-50.0, 1.0)
    grid = xr.DataArray(
        np.add.outer(lats, lons),
        coords={"lat": lats, "lon": lons},
        dims=("lat", "lon"),
    )
    grid.gmt.gtype = 1
    PygmtPlotEngine()  # (its fonts and pens, which are set once, move a panel a little)
    pictures = []
    points = np.arange(5.0)
    for draw in (
        lambda figure: figure.grdimage(grid, cmap="turbo"),
        lambda figure: PygmtPlotEngine().plot_grid(figure, grid, cmap="turbo"),
    ):
        figure = pygmt.Figure()
        if len(pictures) == 1:
            # GMT would take the region of this. (So not when it draws the grid by itself.)
            figure._activate_figure()
            pygmt.blockmean(
                x=points, y=points, z=points, region=[0, 9, 0, 9], spacing=1
            )
        if where != "panel":
            if where == "shifted":
                figure.shift_origin(xshift="1c")
            elif where == "logo":
                figure.logo()
            else:
                # (GMT takes the range of its colours for the longitudes of a map.)
                pygmt.makecpt(
                    cmap="turbo", series=[0, 1] if where == "colorbar" else [-2, 2]
                )
                figure.colorbar(position="x2c/2c+w5c")
            draw(figure)
        else:
            with figure.subplot(nrows=1, ncols=2, figsize=("12c", "6c")):
                with figure.set_panel(panel=0):
                    draw(figure)
        filename = str(tmp_path / "map.png")
        figure.savefig(filename, dpi=60, crop=True)
        pictures.append(matplotlib.image.imread(filename)[..., :3])
    assert pictures[0].shape == pictures[1].shape
    different = np.abs(pictures[0] - pictures[1]).max(axis=-1) > 0.1
    assert different.mean() < 0.02
    # (How to use the projection of a panel, where there is none.)
    printed = "".join(capfd.readouterr())
    assert "-J" not in printed and "ERROR" not in printed


@pytest.mark.parametrize("first", ["shifted", "logo", "map from 0 E, 0 N", "polar map"])
@pytest.mark.parametrize(
    "region, projection",
    [
        ("g", "G190/40/15c"),
        ([0, 360, 0, 90], "S180/90/15c"),
        ([150, 210, 10, 70], "Q15c"),
    ],
)
def test_pygmt_draws_on_a_square_map_of_15_cm(tmp_path, first, region, projection):
    """GMT makes such a map up if it is asked for the region of the map, and there is none. So this
    was taken for none, after something whose region is from 0, 0."""
    pygmt = pytest.importorskip("pygmt")
    from gplately.plot.pygmt_plot import PygmtPlotEngine

    lons, lats = np.arange(-180.0, 181.0), np.arange(-90.0, 91.0)
    raster = gplately.Raster(_values_on_map(lons, lats), lons=lons, lats=lats)
    pictures = []
    for draw, background in (
        (_draw_values_on_map, "68/1/84"),
        (lambda f: PygmtPlotEngine().plot_grid(f, raster, cmap="viridis"), "red"),
    ):
        figure = pygmt.Figure()
        if first == "logo":
            figure.logo()
        elif first == "map from 0 E, 0 N":
            figure.basemap(region=[0, 60, 0, 40], projection="M4c", frame="+gblue")
        elif first == "polar map":
            figure.basemap(
                region=[0, 360, 0, 90], projection="S0/90/15c", frame="+gblue"
            )
        figure.shift_origin(xshift="17c")
        figure.basemap(region=region, projection=projection, frame=f"+g{background}")
        draw(figure)
        pictures.append(_picture(figure, tmp_path, dpi=40))
    assert pictures[0].shape == pictures[1].shape
    different = np.abs(pictures[0] - pictures[1]).max(axis=-1) > 0.2
    assert different.mean() < 0.05  # (along the edges of the boxes)


@pytest.mark.parametrize(
    "lons, lats, region, projection",
    [
        # Cells whose edge is that of the map, and nodes on it. (GMT made an image of no size of
        # the first, with which a figure can't be saved.)
        ((180.5, 250), (0.5, 40), [100, 180, 0, 40], "Q10c"),
        ((180.5, 250), (0.5, 40), [100, 180, 0, 40], "M10c"),
        ((20.5, 60), (0.5, 40), [60, 120, 0, 40], "Q10c"),
        ((20, 61), (0, 41), [60, 120, 0, 40], "Q10c"),
        ((0.5, 60), (10.5, 20), [0, 60, 20, 60], "Q10c"),
        # Nowhere near it.
        ((20, 61), (0, 41), [100, 180, 0, 40], "M10c"),
        ((20, 61), (0, 41), "-180/180/50/90", "S0/90/10c"),
        # And one that is on the map on no turn, but not far from all the way round. (GMT did not
        # return.)
        ((-100, 101), (-60, 71), [100, 180, 10, 75], "M10c"),
    ],
)
def test_pygmt_draws_nothing_of_a_grid_that_is_not_on_the_map(
    tmp_path, monkeypatch, lons, lats, region, projection
):
    pytest.importorskip("pygmt")
    from gplately.plot import pygmt_plot

    messages = []
    monkeypatch.setattr(pygmt_plot.logger, "warning", messages.append)
    lons, lats = np.arange(*lons, 1.0), np.arange(*lats, 1.0)
    raster = _wave_raster(lons, lats)
    picture = _pygmt_map(tmp_path, raster, region, projection)
    is_red = np.abs(picture - (1, 0, 0)).max(axis=-1) < 0.1
    assert is_red[5:-5, 5:-5].mean() > (0.7 if projection.startswith("S") else 0.99)
    assert messages == ["None of the grid is on the map."]


@pytest.mark.parametrize("projection", ["M12c", "Q12c", "X12c"])
@pytest.mark.parametrize(
    "lons, region, expected",
    [
        # Both ends of a grid that goes nearly all the way round. (GMT drew one.)
        ((-170, 170), (150, 210), [(150, 170), (190, 210)]),
        ((10, 350), (-30, 30), [(-30, -10), (10, 30)]),
        ((-179, 179), (150, 210), [(150, 179), (181, 210)]),
        # GMT did not return.
        ((-150, 150), (150, 230), [(210, 230)]),
        ((-149, 149), (150, 230), [(211, 230)]),
        # On this turn or that.
        ((550, 610), (-170, -110), [(-170, -110)]),
        ((-560, -530), (150, 210), [(160, 190)]),
        ((190, 250), (-180, -100), [(-170, -110)]),
        ((-20, 20), (330, 390), [(340, 380)]),
        ((150, 210), (120, 180), [(150, 180)]),
        ((-60, 60), (-30, 30), [(-30, 30)]),
        # All the way round.
        ((-180, 180), (150, 210), [(150, 210)]),
        ((0, 359), (-30, 30), [(-30, 30)]),
        ((0.5, 359.5), (330, 390), [(330, 390)]),
    ],
)
def test_pygmt_draws_the_part_of_a_grid_that_is_on_the_map(
    tmp_path, projection, lons, region, expected
):
    """On a map of a region."""
    lons, lats = np.arange(lons[0], lons[1] + 1.0), np.arange(-30.0, 31.0)
    # White from 0 to 20 E, 40 to 60 E, and so on, and black between them.
    values = np.broadcast_to(np.mod(lons, 40.0) < 20.0, (61, len(lons))).astype(float)
    picture = _pygmt_map(
        tmp_path,
        gplately.Raster(values, lons=lons, lats=lats),
        [*region, -20, 20],
        projection + "/6c" if projection.startswith("X") else projection,
        cmap="gray",
        nan_transparent=True,
    )
    row = picture[picture.shape[0] // 2]
    lon = region[0] + (np.arange(len(row)) + 0.5) * (region[1] - region[0]) / len(row)
    # (But within a cell and a half of the ends of the grid, of the stripes and of the map.)
    from_stripe = np.abs(np.mod(lon + 10.0, 20.0) - 10.0)
    ends = [region, *expected]
    from_end = np.min([np.abs(lon - end) for pair in ends for end in pair], axis=0)
    is_clear = (from_stripe > 1.5) & (from_end > 1.5)
    is_in = np.any([(lon > west) & (lon < east) for west, east in expected], axis=0)
    is_red = np.abs(row - (1, 0, 0)).max(axis=-1) < 0.1
    np.testing.assert_array_equal(is_red[is_clear], ~is_in[is_clear])
    np.testing.assert_allclose(
        row[is_clear & is_in][:, 1],
        (np.mod(lon, 40.0) < 20.0)[is_clear & is_in],
        atol=0.1,
    )


def test_pygmt_draws_a_grid_with_a_temporary_folder_not_in_ascii(tmp_path, monkeypatch):
    """GMT has grids as temporary files, but on Windows netCDF can't write one there, except by the
    short name of the folder. And GMT has a meaning for "=": it has them from memory then.
    """
    import tempfile
    from gplately.plot import pygmt_plot

    lons, lats = np.arange(-180.0, 181.0, 5.0), np.arange(-90.0, 91.0, 5.0)
    cell_lons, cell_lats = lons[:-1] + 2.5, lats[:-1] + 2.5
    values, cell_values = (
        _values_on_map(lons, lats),
        _values_on_map(cell_lons, cell_lats),
    )
    rasters = [
        gplately.Raster(values, lons=lons, lats=lats),
        gplately.Raster(values[::-1], lons=lons, lats=lats[::-1]),
        gplately.Raster(cell_values, lons=cell_lons, lats=cell_lats),
        gplately.Raster(cell_values[::-1], lons=cell_lons, lats=cell_lats[::-1]),
        gplately.Raster(
            values > 0.0, lons=lons, lats=lats
        ),  # (PyGMT takes no booleans)
    ]
    # (GMT would not know that this is on the globe, on a map of that turn.)
    region = gplately.Raster(
        _values_on_map(lons[60:] - 360.0, lats), lons=lons[60:] - 360.0, lats=lats
    )
    expected = [_pygmt_map(tmp_path, raster, "d", "Q0/10c") for raster in rasters]
    expected_region = _pygmt_map(tmp_path, region, "g", "N180/10c")
    assert (np.abs(expected_region - (0.99, 0.91, 0.14)).max(axis=-1) < 0.1).any()
    np.testing.assert_allclose(expected[2], expected[3], atol=0.02)
    real = tempfile.TemporaryDirectory
    for name in ("Jos\u00e9", "a=b"):
        folder = tmp_path / name
        folder.mkdir()
        path = pygmt_plot._path_for_gmt(str(folder))
        if name == "a=b":
            assert path is None
            assert pygmt_plot._path_for_gmt(str(tmp_path / "O'Brien")) is not None
        elif path is not None:  # (a disk can be without short names)
            assert str(path).isascii() and path.samefile(folder)
        with monkeypatch.context() as patch:
            patch.setattr(
                "gplately.plot.pygmt_plot.tempfile.TemporaryDirectory",
                lambda: real(dir=str(folder)),
            )
            for raster, picture in zip(rasters, expected):
                from_memory = _pygmt_map(tmp_path, raster, "d", "Q0/10c")
                np.testing.assert_allclose(from_memory, picture, atol=0.02)
            from_memory = _pygmt_map(tmp_path, region, "g", "N180/10c")
            np.testing.assert_allclose(from_memory, expected_region, atol=0.02)


def test_pygmt_draws_part_of_a_grid_from_a_file(tmp_path):
    """Its coordinates still had the range of the whole grid, which GMT stretched it over."""
    import xarray as xr

    lons, lats = np.arange(-180.0, 181.0, 5.0), np.arange(-90.0, 91.0, 5.0)
    filename = str(tmp_path / "grid.nc")
    gplately.write_netcdf_grid(filename, _values_on_map(lons, lats))
    with xr.open_dataset(filename) as dataset:
        part = dataset["z"].sel(lon=slice(0, 90), lat=slice(-30, 60)).load()
    assert "actual_range" in part.lon.attrs
    raster = gplately.Raster(part.values, lons=part.lon.values, lats=part.lat.values)
    expected = _pygmt_map(tmp_path, raster, "d", "Q0/10c")
    is_drawn = np.abs(expected - (1, 0, 0)).max(axis=-1) > 0.1
    assert 0.1 < is_drawn.mean() < 0.16
    # With a coordinate that is not one of its axes, too, which GMT took for the values.
    with_areas = part.assign_coords(area=(("lat", "lon"), np.zeros(part.shape)))
    for grid in (part, with_areas):
        np.testing.assert_array_equal(
            _pygmt_map(tmp_path, grid, "d", "Q0/10c"), expected
        )


def test_pygmt_draws_on_the_last_of_several_maps(tmp_path):
    """PyGMT gives the region of the first."""
    pygmt = pytest.importorskip("pygmt")
    import matplotlib.image
    from gplately.plot.pygmt_plot import PygmtPlotEngine

    lats = np.arange(-90.0, 91.0)

    def width_drawn(first_map, lons, second_map, in_inset=False):
        """That of the grid on the second map, as a fraction of it."""
        raster = gplately.Raster(np.ones((181, len(lons))), lons=lons, lats=lats)
        raster.data[:, 20:] = 2.0
        figure = pygmt.Figure()
        figure.basemap(region=first_map[0], projection=first_map[1], frame="+gred")
        if not in_inset:
            figure.shift_origin(yshift="20c")
        with figure.inset(position="jBL+w12c/6c") if in_inset else nullcontext():
            figure.basemap(
                region=second_map[0], projection=second_map[1], frame="+gred"
            )
            PygmtPlotEngine().plot_grid(
                figure, raster, cmap="viridis", nan_transparent=True
            )
        filename = str(tmp_path / "map.png")
        figure.savefig(filename, dpi=50, crop=True)
        picture = matplotlib.image.imread(filename)[..., :3]
        # Half way up the inset, or the map on top of the other.
        row = picture[-60 if in_inset else 60]
        row = row[: round(12.0 / 2.54 * 50)]
        return (np.abs(row - (1, 0, 0)).max(axis=-1) > 0.1).mean()

    region, globe = ([100, 160, -50, 0], "M4c"), ("d", "Q0/12c")
    from_0_0 = (
        [0, 60, 0, 40],
        "M4c",
    )  # (as the size of something that is not a map is)
    # Across its edge, and beside that of the first map.
    for first_map, lons, second_map in (
        (region, np.arange(150.0, 211.0), globe),
        (from_0_0, np.arange(150.0, 211.0), globe),
        (from_0_0, np.arange(180.0, 241.0), globe),
        (globe, np.arange(-30.0, 31.0), ("g", "Q180/12c")),
        (globe, np.arange(180.0, 241.0), ("g", "Q180/12c")),
    ):
        width = width_drawn(first_map, lons, second_map)
        assert width == pytest.approx(60 / 360, abs=0.03)
    width = width_drawn(
        ([130, 240, -50, 50], "M14c"), np.arange(150.0, 211.0), globe, in_inset=True
    )
    assert width == pytest.approx(60 / 360, abs=0.03)


@pytest.mark.parametrize(
    "first", [150.0, 180.0]
)  # across the edge of the map, or beside it
def test_pygmt_draws_a_region_in_a_subplot(tmp_path, first):
    pygmt = pytest.importorskip("pygmt")
    import matplotlib.image
    from gplately.plot.pygmt_plot import PygmtPlotEngine

    lons, lats = np.arange(first, first + 61.0), np.arange(-90.0, 91.0)
    raster = gplately.Raster(np.ones((181, 61)), lons=lons, lats=lats)
    raster.data[:, 20:] = 2.0
    figure = pygmt.Figure()
    with figure.subplot(nrows=2, ncols=1, figsize=("12c", "13c"), frame="+n"):
        for panel in range(2):
            with figure.set_panel(panel=panel):
                figure.basemap(region="d", projection="Q0/?", frame="+gred")
                PygmtPlotEngine().plot_grid(
                    figure, raster, cmap="viridis", nan_transparent=True
                )
    filename = str(tmp_path / "map.png")
    figure.savefig(filename, dpi=50, crop=True)
    picture = matplotlib.image.imread(filename)[..., :3]
    for row in (picture[50], picture[-50]):
        is_red = np.abs(row - (1, 0, 0)).max(axis=-1) < 0.1
        assert is_red.mean() == pytest.approx(300 / 360, abs=0.03)


@pytest.mark.parametrize("north_first", [False, True])
@pytest.mark.parametrize(
    "lons, lats, is_pixel_registered",
    [
        ((-179.5, 1.0, 360), (-89.5, 1.0, 180), True),
        ((150.25, 0.5, 80), (-59.75, 0.5, 100), True),
        ((-180.0, 1.0, 361), (-90.0, 1.0, 181), False),
        ((0.0, 1.0, 360), (-90.0, 1.0, 181), False),
        ((110.75, 1.0, 70), (-60.0, 1.0, 121), False),
        # Half a cell off in one of them only.
        ((0.5, 1.0, 360), (-90.0, 1.0, 181), False),
        ((0.0, 1.0, 361), (-89.5, 1.0, 180), False),
        # An even number of nodes, on the poles and once round.
        ((-180.0, 360 / 359, 360), (-90.0, 180 / 179, 180), False),
        ((0.5, 1.0, 10), (-90.0, 180 / 179, 180), False),
        # An even number of nodes once round, on a band of latitudes.
        ((-180.0, 360 / 359, 360), (-60.0, 120 / 119, 120), False),
        # A step that 32 bits don't hold to within 0.1% (GMT says so).
        ((340.005, 0.01, 500), (-1.995, 0.01, 200), True),
    ],
)
def test_file_for_gmt(tmp_path, capfd, lons, lats, is_pixel_registered, north_first):
    """GMT has the grid that it is of: from node to node, or out to the edges of the cells."""
    pygmt = pytest.importorskip("pygmt")
    import xarray as xr
    from gplately.plot import pygmt_plot

    lons, lats = (
        first + spacing * np.arange(size, dtype=float)
        for first, spacing, size in (lons, lats)
    )
    assert (
        pygmt_plot._is_pixel_registered(lons, lats[::-1] if north_first else lats)
        == is_pixel_registered
    )
    values = np.add.outer(lats, lons)
    grid = xr.DataArray(values, coords={"lat": lats, "lon": lons}, dims=("lat", "lon"))
    grid.lon.attrs["actual_range"] = [-180.0, 180.0]  # of another grid
    if north_first:
        grid = grid[::-1]
    for bits in ("f8", "f4"):
        grid = grid.assign_coords(lon=lons.astype(bits))
        for_gmt = pygmt_plot._grid_for_gmt(grid, is_pixel_registered)
        assert (np.diff(for_gmt.lat) > 0).all()  # south first
        assert for_gmt.gmt.registration == is_pixel_registered
        assert for_gmt.gmt.gtype == 1  # geographic
        filename = str(tmp_path / f"{bits}.nc")
        pygmt_plot._write_for_gmt(for_gmt, is_pixel_registered, filename)
        info = pygmt.grdinfo(filename, per_column=True).split()
        half_cells = [0.5 * (c[1] - c[0]) * is_pixel_registered for c in (lons, lats)]
        # The first column is there again at the end, if that is once round.
        goes_round = len(lons) == 360 and not is_pixel_registered
        is_closed = goes_round and lons[-1] - lons[0] < 359.5
        expected = [
            lons[0] - half_cells[0],
            lons[-1] + is_closed + half_cells[0],
            lats[0] - half_cells[1],
            lats[-1] + half_cells[1],
        ]
        np.testing.assert_allclose(np.array(info[:4], dtype=float), expected, atol=1e-4)
        assert int(info[10]) == is_pixel_registered
        # GMT has nothing to say about it.
        assert "grdinfo [" not in "".join(capfd.readouterr())
        np.testing.assert_allclose(for_gmt.values[:, : len(lons)], values, rtol=1e-5)
        if is_closed:
            np.testing.assert_array_equal(for_gmt.values[:, -1], for_gmt.values[:, 0])


@pytest.mark.parametrize(
    "lons, west, expected",
    [
        ((170, 200, 1), -180, (0, True)),
        ((-200, -170, 1), -180, (360, True)),
        ((530, 560, 1), -180, (-360, True)),
        ((110, 180, 1), -180, (0, False)),  # it ends on the edge
        ((-180, -110, 1), -180, (0, False)),
        ((180, 250, 1), -180, (-360, False)),  # beside the map
        ((-70, 0, 1), 0, (360, False)),
        ((170, 200, 1), 0, (0, False)),
        ((330, 400, 1), 0, (0, True)),
        ((0, 359, 1), -180, (0, False)),  # it goes all the way round
        ((0.3, 360.1, 0.7), 0, (0, True)),
    ],
)
def test_place_of_a_grid_on_a_map_of_the_globe(lons, west, expected):
    from gplately.plot.pygmt_plot import _is_pixel_registered, _place_on_globe

    first, last, spacing = lons
    lons = first + spacing * np.arange(round((last - first) / spacing) + 1)
    lats = np.arange(-10.0, 10.5, spacing)
    assert _place_on_globe(lons, west, 0.0) == expected
    assert not _is_pixel_registered(lons, lats)
    # The centres of cells that are between those longitudes.
    lons, lats = lons[:-1] + 0.5 * spacing, lats[:-1] + 0.5 * spacing
    if (first, last) != (0, 359):
        assert _place_on_globe(lons, west, 0.5 * spacing) == expected
        assert spacing != 1 or _is_pixel_registered(lons, lats[::-1])


@pytest.mark.parametrize(
    "lons, map_edges, expected_places, first",
    [
        # Those on the map, and a few beside it. (On this turn, and on another.)
        ((-180, 180, 1), (20, 40), np.arange(197, 224), 17),
        ((0, 359, 1), (-160, -140), np.arange(197, 224), -163),
        ((100, 160, 1), (90, 170), np.arange(0, 61), 100),
        # In smaller steps (at least 50 of them), if it ends on the map with only a few there.
        ((100, 160, 1), (150, 210), np.arange(49.4, 60.1, 0.2), 149.4),
        ((-160, -100, 1), (150, 210), np.arange(0.0, 10.7, 0.2), 200),
        # Both ends of one that goes nearly all the way round, with what is missing between them.
        (
            *((-178, 178, 1), (170, 190)),
            *(np.r_[345:357, [np.nan] * 3, 0:12], 167),
        ),
        # On the turn of the wider end, if its spacing does not go into 360 degrees. (The other is
        # half a cell out here: there are 3 degrees from 350 to 353, where it starts again.)
        ((0, 350, 7), (-30, 40), np.r_[43:51, 0:10], -56),
        ((0, 350, 7), (-60, 20), np.r_[42:51, 0:8], -66),
        ((0, 357, 7), (340, 359), np.r_[48:52, 1:5], 336),
        # Fewer past one edge, where GMT would garble it.
        ((-180, 180, 1), (20, 40.5), np.arange(197, 222), 17),
        ((-180, 180, 1), (20, 40.3), np.arange(197, 225), 17),
        # As far as it can past both, rather than the most in all.
        ((-180, 180, 1), (20, 23.75), np.arange(197, 206), 17),
        # Steps of a third, where that would be too few: also from the last column to the first.
        ((-180, 180, 1), (20.25, 40.75), 200 + np.arange(67) / 3, 20),
        ((0, 359, 1), (359.2, 359.7), np.r_[1077:1080, 0:4] / 3, 359),
        # (If it only just reaches the map, too.)
        (
            *((100, 160, 1), (159.99, 260)),
            *(60 - np.arange(5, -1, -1) / 187, 160 - 5 / 187),
        ),
        # None. (It touches the map.)
        ((20, 60, 1), (60, 120), [], None),
        ((20, 60, 1), (100, 120), [], None),
    ],
)
def test_part_of_a_grid_on_a_map_of_a_region(lons, map_edges, expected_places, first):
    from gplately.plot.pygmt_plot import _columns_on_map

    west, east, spacing = lons
    lons = np.arange(west, east + 0.5 * spacing, spacing, dtype=float)
    places, new_lons = _columns_on_map(lons, *map_edges, by_cells=False)
    np.testing.assert_allclose(places, expected_places, atol=1e-9)
    if first is not None:
        step = spacing * (places[1] - places[0])
        np.testing.assert_allclose(new_lons, first + step * np.arange(len(places)))
        is_there = np.isfinite(places)
        lons_there = lons[0] + spacing * places[is_there]
        turns = (new_lons[is_there] - lons_there) / 360.0
        out_by = 360.0 * np.abs(turns - np.round(turns))
        assert out_by.max() <= (0.5 * spacing if spacing == 7 else 1e-9)


@pytest.mark.parametrize("by_cells", [False, True])
@pytest.mark.parametrize("columns", [2, 3, 4, 6, 8, 36, 360])
def test_part_of_a_grid_does_not_go_all_the_way_round(columns, by_cells):
    """Or all but a column of it: GMT takes that to go round, and can never return."""
    from gplately.plot.pygmt_plot import _columns_on_map

    spacing = 360.0 / columns
    lons = -180.0 + spacing * (np.arange(columns + (not by_cells)) + 0.5 * by_cells)
    for region in ((121.3, 124.1), (112, 138), (100, 160), (-175.5, 174.0)):
        places, new_lons = _columns_on_map(lons, *region, by_cells)
        step = new_lons[1] - new_lons[0]
        assert len(places) > 1 and len(new_lons) * step < 360.0 - 1e-3 * step
        # And it is all that the map needs.
        half = 0.5 * step * by_cells
        assert new_lons[0] - half <= region[0] and new_lons[-1] + half >= region[1]
    # (It is not split for that, if it can do with fewer beside the map.)
    lons = np.arange(-180.0, 181.0)
    places, _ = _columns_on_map(lons, -177.5, 177.5, by_cells=False)
    np.testing.assert_array_equal(places, np.arange(1.0, 360.0))


def test_part_of_a_grid_next_to_a_pole():
    from gplately.plot.pygmt_plot import _part_on_map

    # Without a division by zero, where none of a part is on the map but the pole that it leaves out.
    with np.errstate(all="raise"):
        for spacing, *edges in ((1.0, -89.5, -89.0), (2.5, 87.5, 89.34), (5.0, 85, 89)):
            lats = np.arange(-90.0, 90.1, spacing)
            _part_on_map(np.arange(len(lats)), lats, *edges, by_cells=False, pole=90.0)
    # No more than 3 times the rows, or 2000, for a map that ends just short of the pole.
    for size, most in ((1801, 5403), (181, 2000)):
        lats = np.linspace(-90.0, 90.0, size)
        args = (np.arange(size), lats, -89.999, 89.999)
        places, new_lats = _part_on_map(*args, by_cells=False, pole=90.0)
        assert size < len(places) <= most and np.abs(new_lats).max() < 90.0


def test_part_of_a_grid_is_never_a_single_column():
    """GMT does not read a grid of one. (There is none instead, if it is a hair of the map.)"""
    from gplately.plot.pygmt_plot import _columns_on_map

    lons = np.arange(100.5, 138.0)
    sizes = [
        len(_columns_on_map(lons, west, west + 22.5, by_cells=True)[0])
        for west in (137.0, 137.9, 137.99, 137.997, 137.9995)
    ]
    assert min(sizes[:3]) > 1 and sizes[3:] == [0, 0]


@pytest.mark.parametrize(
    "edges, by_cells, expected_places, first",
    [
        # Without the pole (split until it is not beside the map), unless the map goes to it.
        ((30.0, 82.0), False, np.arange(33, 54) / 3, 20.0),
        ((88.0, 89.9), False, 18 - np.arange(41, 0, -1) / 187, 90 - 410 / 187),
        ((30.0, 90.0), False, np.arange(9.0, 19.0), 0.0),
        ((-84.0, -60.0), True, np.repeat([0, 1, 2, 3], [2, 3, 3, 3]), -85.0),
        ((-90.0, -60.0), True, np.arange(0.0, 6.0), -85.0),
        # In a cell, however small the map is. (There are 2 or more, or GMT would not read it.)
        ((22.0, 26.0), True, np.repeat([10, 11, 12], [3, 3, 2]), 35 / 3),
        ((24.9999, 25.0001), True, np.arange(8.0, 15.0), -5.0),
        ((24.995, 25.005), True, np.r_[9, np.repeat([10, 11, 12], 2), 13], 7.5),
    ],
)
def test_rows_of_a_grid_on_a_map(edges, by_cells, expected_places, first):
    from gplately.plot.pygmt_plot import _part_on_map

    lats = np.arange(-85.0, 90.0, 10.0) if by_cells else np.arange(-90.0, 91.0, 10.0)
    places, new_lats = _part_on_map(
        np.arange(len(lats)), lats, *edges, by_cells, pole=90.0
    )
    np.testing.assert_allclose(places, expected_places, atol=1e-9)
    np.testing.assert_allclose(new_lats, np.linspace(first, new_lats[-1], len(places)))
    # (Where they are in the grid. The first third of a cell is a third from its middle.)
    nearest = np.abs(new_lats - np.interp(places, np.arange(len(lats)), lats))
    assert nearest.max() < 5.0 * by_cells + 1e-9


@pytest.mark.parametrize("spacing", [0.1, 1 / 3, 0.025, -0.05])
@pytest.mark.parametrize("first", [300.0, 0.0, -72.0])
def test_rounding_of_coordinates(first, spacing):
    pytest.importorskip("pygmt")
    import xarray as xr
    from gplately.plot.pygmt_plot import (
        _grid_for_gmt,
        _is_pixel_registered,
        _without_rounding,
    )

    for is_pixel_registered in (False, True):
        coords = first + spacing * (np.arange(9) + 0.5 * is_pixel_registered)
        in_32_bits = coords.astype("float32").astype(float)
        found = _without_rounding(in_32_bits)
        np.testing.assert_allclose(found, coords, rtol=0.0, atol=1e-12)
        lats = np.arange(9) + 0.5
        assert _is_pixel_registered(in_32_bits, lats) == is_pixel_registered
    # Not if they are not whole.
    coords = 20.0 + np.arange(5) / 7.0
    np.testing.assert_allclose(_without_rounding(coords), coords, rtol=0.0, atol=1e-12)
    uneven = np.array([0.0, 1.0, 2.1, 3.0])
    assert _without_rounding(uneven) is uneven
    # And none is past a pole.
    for size in range(2, 200):
        lats = np.linspace(-90.0, 90.0, size)
        grid = xr.DataArray(
            np.ones((size, 2)), {"lat": lats, "lon": [0.0, 1.0]}, ("lat", "lon")
        )
        assert np.abs(_grid_for_gmt(grid, False).lat.values).max() <= 90.0


def test_values_between_the_nodes_of_a_grid():
    from gplately.plot.pygmt_plot import _values_at

    nan = np.nan
    values = np.array([[0.0, 1.0, nan, 3.0, 5.0]], dtype="float32")
    places = [0.0, 0.25, 1.0, 1.25, 1.75, 2.0, 2.75, 3.5, 4.0, 4.75, nan]
    # (The first again after the last. As the nearer one, if the other is not a number.)
    expected = [[0.0, 0.25, 1.0, 1.0, nan, nan, 3.0, 4.0, 5.0, 1.25, nan]]
    found = _values_at(values, np.array(places), axis=1)
    np.testing.assert_array_equal(found, expected)
    assert found.dtype == "float32"
    found = _values_at(values.T, np.array(places[:-2]), axis=0)
    np.testing.assert_array_equal(found.T, np.array(expected)[:, :-2])


@pytest.mark.parametrize("shading", [True, "+a45+ne0.6+m0.1"])
def test_pygmt_shades_a_split_grid(tmp_path, shading):
    """From its own cells: there are steps between the parts of them, and none in them."""
    pygmt = pytest.importorskip("pygmt")
    import xarray as xr

    lons, lats = np.arange(101.0, 160.0, 2.0), np.arange(-29.0, 30.0, 2.0)
    raster = _wave_raster(lons, lats)
    region, projection = [100, 160, -30, 30], "Q12c"
    picture = _pygmt_map(tmp_path, raster, region, projection, shading=shading)
    # GMT draws the grid itself rightly here, without gaps.
    grid = xr.DataArray(
        raster.data.astype("float32"),
        coords={"lat": lats, "lon": lons},
        dims=("lat", "lon"),
        name="z",
    )
    grid.gmt.gtype, grid.gmt.registration = 1, 1
    figure = pygmt.Figure()
    figure.basemap(region=region, projection=projection, frame="+gred")
    figure.grdimage(grid, cmap="viridis", shading=shading)
    np.testing.assert_allclose(picture, _picture(figure, tmp_path), atol=0.02)


@pytest.mark.parametrize("shading", [True, "+a45+nt1"])
@pytest.mark.parametrize(
    # (Where cells are split, only those on the map count. GMT has two more itself.)
    "region, more",
    [([100.3, 119.8, -31.3, -19.6], 0.0), ([100, 120, -31, -20], 2.0)],
)
def test_pygmt_shades_by_the_slopes_on_the_map(tmp_path, region, more, shading):
    """As GMT does: slopes elsewhere made no difference, unless the cells were split."""
    lons, lats = np.arange(-179.5, 180.0), np.arange(-89.5, 90.0)
    gentle = _wave_raster(lons, lats)
    is_beside = np.logical_or.outer(
        np.abs(lats + 25.5) > 6.1 + more, np.abs(lons - 110.0) > 9.6 + more
    )
    steep_beside = gplately.Raster(
        gentle.data + is_beside * 1e4 * np.sin(np.radians(40.0 * lons)),
        lons=lons,
        lats=lats,
    )
    palette = str(tmp_path / "gray.cpt")
    pytest.importorskip("pygmt").makecpt(
        cmap="gray", series=(-1e6, 1e6), output=palette
    )
    pictures = [
        _pygmt_map(tmp_path, raster, region, "M8c", cmap=palette, shading=shading)
        for raster in (gentle, steep_beside)
    ]
    inside = pictures[0][3:-3, 3:-3]
    assert np.ptp(inside) > 0.1  # there is some shading
    np.testing.assert_allclose(pictures[1], pictures[0], atol=0.02)


@pytest.mark.parametrize(
    "region, projection, is_over_a_pole",
    [
        # By its corners, or by distances from the pole.
        ("-30.3/60.2/150.4/70.7+r", "S10/90/8c", True),
        ("-60/50/120/50+r", "A0/90/8c", True),
        ("-135/-50/45/-50+r", "S0/-90/8c", True),
        ("-3000/3000/-2000/2000+uk", "S0/90/8c", True),
        ("26.9/55.5/77.4/89.9+r", "B52/75/65/85/8c", True),  # with paper past the pole
        ("100/-40/160/-10+r", "A130/-25/8c", False),
        # By its region.
        ([-180, 180, 60, 85], "S0/90/8c", False),
        ([0, 270, 60, 85], "S0/90/8c", False),
        ([-170, 170, -60, 60], "J8c", False),
        ([100, 160, 30, 90], "Q8c", False),
        ([100, 160, 30, 90], "X8c/-6c", False),  # with south at the top
        ([100, 160, -50, 10], "T130/8c", False),
        ([100, 160, 50, 89.5], "T130/8c", False),
        ([100, 160, 30, 89.5], "L130/60/40/80/8c", False),
        ([91.9, 93.9, -90, 1.4], "L92.9/-44/-67/-21/8c", False),
        ([-110, -90, 83.1, 90], "G-100/90/8c", False),
        ([105, 140, 86.7, 90], "N122.6/8c", False),
    ],
)
def test_pygmt_draws_around_a_pole_inside_a_map(
    tmp_path, region, projection, is_over_a_pole
):
    """GMT only says what latitudes the edges of a map have, and the rest of it was bare."""
    pygmt = pytest.importorskip("pygmt")
    from gplately.plot.pygmt_plot import PygmtPlotEngine, _region_of_map

    figure = pygmt.Figure()
    figure.basemap(region=region, projection=projection, frame="+gred")
    engine = PygmtPlotEngine()
    found = _region_of_map(figure, (-180.0, 180.0, -90.0, 90.0))
    assert (found == "unknown") == is_over_a_pole
    if isinstance(region, list):
        np.testing.assert_allclose(found, region)
    # The values are the latitudes.
    lons, lats = np.arange(-180.0, 181.0), np.arange(-90.0, 91.0)
    raster = gplately.Raster(np.tile(lats[:, None], 361), lons=lons, lats=lats)
    palette = str(tmp_path / "gray.cpt")
    with pygmt.config(COLOR_NAN="red"):
        pygmt.makecpt(cmap="gray", series=(-90, 90, 1), output=palette, continuous=True)
    engine.plot_grid(figure, raster, cmap=palette)
    picture = _picture(figure, tmp_path)[3:-3, 3:-3]
    is_red = np.ptp(picture, axis=-1) > 0.3
    assert is_red.mean() < 0.002
    if is_over_a_pole:
        drawn = 180.0 * picture[..., 0] - 90.0
        assert np.abs(drawn).max() == pytest.approx(90.0, abs=1.5)
        assert np.abs(drawn).min() > 48.0


def test_pygmt_draws_a_small_region_to_its_edges(tmp_path):
    """It was bare for up to half a cell at the edges where it ends, which was most of this one."""
    # 2 by 2 cells of a node each way from (102, -42), on a map that goes further.
    lons, lats = np.arange(100.0, 105.0, 2.0), np.arange(-44.0, -39.0, 2.0)
    raster = gplately.Raster(np.ones((3, 3)), lons=lons, lats=lats)
    raster.data[1, 1] = 2.0
    region, projection = [97, 107, -47, -37], "L102/-42/-45/-39/8c"
    picture = _pygmt_map(tmp_path, raster, region, projection, nan_transparent=True)
    is_red = np.abs(picture - (1, 0, 0)).max(axis=-1) < 0.1
    is_white = picture.min(axis=-1) > 0.95  # beside the map
    drawn = (~is_red & ~is_white).sum() / (~is_white).sum()
    expected = 4.0 * 4.0 / (10.0 * 10.0)  # (of latitudes on both sides of the middle)
    assert drawn == pytest.approx(expected, rel=0.1)


def test_pygmt_shades_a_map_in_a_cell_and_missing_columns(tmp_path):
    pygmt = pytest.importorskip("pygmt")
    palette = str(tmp_path / "gray.cpt")
    with pygmt.config(COLOR_NAN="red"):
        pygmt.makecpt(cmap="gray", series=(-120, 120), output=palette)
    options = dict(cmap=palette, shading=True)

    def is_red(picture):
        return np.ptp(picture, axis=-1) > 0.3

    # In one cell, there are no slopes.
    lons, lats = np.arange(-177.5, 178.0), np.arange(-89.5, 90.0)
    raster = _wave_raster(lons, lats)
    picture = _pygmt_map(tmp_path, raster, [100.2, 100.8, 20.1, 20.7], "M6c", **options)
    picture = picture[3:-3, 3:-3]
    assert not is_red(picture).any() and np.ptp(picture, axis=(0, 1)).max() < 0.02
    # The raster ends at 178 E, and starts at 178 W.
    region = [170.3, 189.6, -10.3, 9.2]
    picture = _pygmt_map(tmp_path, raster, region, "Q8c", **options)[3:-3, 3:-3]
    lon = np.linspace(*region[:2], picture.shape[1] + 6)[3:-3]
    missing = is_red(picture).mean(axis=0)
    assert (missing[np.abs(lon - 180.0) < 1.7] == 1.0).all()
    assert (missing[np.abs(lon - 180.0) > 2.3] == 0.0).all()


@pytest.mark.parametrize("first", [-179.5, 0.5])
@pytest.mark.parametrize("region", [[-180, 180, -60.7, 60.8], [0, 360, -60.7, 60.8]])
def test_pygmt_shades_all_of_a_map_that_goes_all_the_way_round(tmp_path, first, region):
    """Where only the rows are split, and the longitudes of the grid are on another turn."""
    lons, lats = first + np.arange(360.0), np.arange(-89.5, 90.0)
    slopes = np.sin(np.radians(15.0 * lons)) * np.cos(np.radians(9.0 * lats[:, None]))
    raster = gplately.Raster(1000.0 * slopes, lons=lons, lats=lats)
    palette = str(tmp_path / "gray.cpt")
    pytest.importorskip("pygmt").makecpt(
        cmap="gray", series=(-1e6, 1e6), output=palette
    )
    picture = _pygmt_map(tmp_path, raster, region, "M12c", cmap=palette, shading=True)[
        3:-3, 3:-3, 0
    ]
    # The slopes are the same in every quarter of the globe (but for the frame).
    quarters = [part.std() for part in np.array_split(picture, 4, axis=1)]
    assert min(quarters) > 0.05 and max(quarters) < 1.1 * min(quarters)
    along_rows = [
        np.ptp(part, axis=1).mean() for part in np.array_split(picture, 4, axis=1)
    ]
    assert min(along_rows) > 0.8 * max(along_rows)


@pytest.mark.parametrize("projection", ["Q12c", "M12c"])
def test_pygmt_draws_missing_values_of_a_split_grid(tmp_path, projection):
    """Each is a cell wide and high, in rows and columns with even and odd numbers. (The steps of
    this raster are split, since it ends on the map.)"""
    lons, lats = np.arange(100.0, 161.0, 2.0), np.arange(-30.0, 31.0, 2.0)
    values = np.ones((31, 31))
    holes = [(5, 5), (12, 6), (17, 15), (24, 10), (25, 24), (9, 22)]
    for row, column in holes:
        values[row, column] = np.nan
    raster = gplately.Raster(values, lons=lons, lats=lats)
    region = [100, 160, -30, 30]
    picture = _pygmt_map(tmp_path, raster, region, projection, nan_transparent=True)
    is_red = np.abs(picture - (1, 0, 0)).max(axis=-1) < 0.3
    height, width = is_red.shape
    to_y = lambda lat: (
        np.log(np.tan(np.radians(45.0 + 0.5 * lat))) if projection[0] == "M" else lat
    )
    top = to_y(30.0)
    for row, column in holes:
        # Within a cell and a half of it.
        edges = to_y(lats[row] + np.array([3.0, 1.0, -1.0, -3.0]))
        rows = np.round((top - edges) / (2.0 * top) * height).astype(int)
        columns = np.round((lons[column] + np.array([-3, 3]) - 100) / 60 * width)
        around = is_red[rows[0] : rows[-1], slice(*columns.astype(int))]
        cell = (rows[2] - rows[1], width / 30)
        assert around.any(axis=1).sum() == pytest.approx(cell[0], abs=0.25 * cell[0])
        assert around.any(axis=0).sum() == pytest.approx(cell[1], abs=0.25 * cell[1])


@pytest.mark.parametrize(
    "past_map, columns, by_cells, is_garbled",
    [
        ((3.0, 3.0), 60.0, False, False),
        ((3.0, 3.5), 60.5, False, True),
        ((3.0, 0.5), 60.5, False, False),
        ((3.0, 3.6), 60.4, False, False),
        ((2.6, 0.9), 7.5, False, False),
        ((0.0, 1.5), 7.5, False, True),
        ((0.0, 1.5), 7.5, True, False),
        ((0.0, 2.5), 7.5, True, False),
        ((1.25, 1.25), 7.5, True, True),
        # (A cell past the map, but for rounding.)
        ((1.0, 1.59), 10.41, False, True),
        ((0.99997, 1.59), 10.41, False, True),
    ],
)
@pytest.mark.parametrize("spacing", [1.0, 0.1])
def test_grids_that_gmt_garbles(past_map, columns, by_cells, is_garbled, spacing):
    """As GMT 6.5 draws grids that go so many cells past a map of so many columns."""
    from gplately.plot.pygmt_plot import _is_garbled_by_gmt

    past_map = [past * spacing for past in past_map]
    for past in (past_map, past_map[::-1]):
        assert is_garbled == _is_garbled_by_gmt(
            past, columns * spacing, spacing, by_cells
        )


@pytest.mark.parametrize("by_cells", [False, True])
@pytest.mark.parametrize(
    "projection, spacing",
    [("M12c", 1.0), ("M12c", 5.0), ("Q12c", 5.0), ("J130/12c", 1.0)],
)
def test_pygmt_draws_grids_on_maps_with_edges_between_their_nodes(
    tmp_path, projection, by_cells, spacing
):
    """GMT draws each row a column further along than the last, or has one row too many, on some
    that are not a whole number of cells wide or high."""
    pygmt = pytest.importorskip("pygmt")
    from gplately.plot.pygmt_plot import PygmtPlotEngine

    offset = 0.5 * spacing if by_cells else 0.0
    lons = np.arange(-180.0 + offset, 180.1, spacing)
    lats = np.arange(-90.0 + offset, 90.1, spacing)

    def waves(some_lons, some_lats):  # of 12 cells and 8 rows
        return (
            0.5
            + 0.25 * np.sin(2 * np.pi * some_lons / (12.0 * spacing))
            + 0.2 * np.sin(2 * np.pi * some_lats[:, np.newaxis] / (8.0 * spacing))
        )

    # How far north a latitude is on the map.
    to_y = {
        "Q": lambda lat: lat,
        "M": lambda lat: np.log(np.tan(np.radians(45.0 + 0.5 * lat))),
        "J": lambda lat: np.log(np.tan(np.radians(45.0 + 0.4 * lat))),  # Miller
    }[projection[0]]
    raster = gplately.Raster(waves(lons, lats), lons=lons, lats=lats)
    region_only = gplately.Raster(
        waves(lons, lats)[
            np.ix_(abs(lats + 40.0) < 4.1 * spacing, abs(lons - 110.0) < 9.1 * spacing)
        ],
        lons=lons[abs(lons - 110.0) < 9.1 * spacing],
        lats=lats[abs(lats + 40.0) < 4.1 * spacing],
    )
    palette = str(tmp_path / "gray.cpt")
    with pygmt.config(COLOR_NAN="red"):
        pygmt.makecpt(cmap="gray", series=(0, 1), output=palette)
    for west, south, columns, rows in (  # from 100 E and 45 S, in cells
        (0.0, 0.0, 12.5, 7.0),
        (0.0, 0.0, 12.0, 7.5),
        (0.5, 0.0, 30.5, 9.5),
        (0.25, 0.5, 20.5, 7.5),
        (0.0, 0.3, 5.3, 6.4),
        (0.25, 0.1, 8.5, 5.5),
        (0.3, 0.0, 12.0, 7.0),
        # On both sides of where a raster ends.
        (0.4, 0.2, 25.6, 12.5),
        # In a single cell, or row or column of them.
        (0.25, 0.3, 0.35, 0.4),
        (0.2, 0.25, 2.7, 0.35),
        (0.6, 0.1, 0.3, 4.5),
    ):
        region = [100 + west * spacing, 0, -45 + south * spacing, 0]
        region[1] = region[0] + columns * spacing
        region[3] = region[2] + rows * spacing
        for grid in (raster, region_only) if rows == 12.5 else (raster,):
            figure = pygmt.Figure()
            figure.basemap(region=region, projection=projection, frame="+gred")
            PygmtPlotEngine().plot_grid(figure, grid, cmap=palette)
            # (Without the frame, at the edges.)
            picture = _picture(figure, tmp_path, dpi=50)
            height, width = picture.shape[:2]
            lon = region[0] + (np.arange(width) + 0.5) * columns * spacing / width
            some_lats = np.linspace(region[2], region[3], 1000)
            bottom, top = to_y(some_lats[[0, -1]])
            y = top - (np.arange(height) + 0.5) * (top - bottom) / height
            lat = np.interp(y, to_y(some_lats), some_lats)
            picture, lon, lat = picture[3:-3, 3:-3], lon[3:-3], lat[3:-3]
            assert picture.size > 0
            is_red = np.ptp(picture, axis=-1) > 0.05  # the rest is gray
            to_nodes = (
                np.abs(np.subtract.outer(lat, grid.lats)).min(axis=1),
                np.abs(np.subtract.outer(lon, grid.lons)).min(axis=1),
            )
            # (Nodes go to the last of them, and cells to half a cell further.)
            is_in = np.logical_and.outer(*(to < 0.45 * spacing for to in to_nodes))
            is_out = np.logical_or.outer(*(to > 0.6 * spacing for to in to_nodes))
            if grid is region_only:
                is_in &= (
                    np.logical_and.outer(
                        (lat > grid.lats[0]) & (lat < grid.lats[-1]),
                        (lon > grid.lons[0]) & (lon < grid.lons[-1]),
                    )
                    | by_cells
                )
                assert is_in.any() and is_out.any()
                assert is_red[is_out].all(), region
            assert not is_red[is_in].any(), region
            # Each is the value of its longitude and latitude, to about half a cell.
            out_by = np.abs(picture[..., 1] - waves(lon, lat))
            assert out_by[is_in].max() < 0.2, region


@pytest.mark.parametrize("by_cells", [False, True])
@pytest.mark.parametrize(
    "region, projection",
    [
        # From an edge on the nodes, or not, and in a single cell.
        ("100/101.6/-48/-46.4", "L100.8/-47/-47.5/-46.5/6c"),
        ("100.3/101.6/-47.65/-46.35", "L101/-47/-47.5/-46.5/6c"),
        ("100.3/100.6/-47.65/-47.35", "S100.45/-90/6c"),
        ("100.3/102.9/-47.65/-45.05", "T101.6/6c"),
        # By its corners.
        ("100.2/-47.8/100.8/-47.3+r", "A100.5/-47.5/6c"),
    ],
)
def test_pygmt_leaves_no_gaps_on_maps_of_a_few_cells(
    tmp_path, region, projection, by_cells
):
    """GMT does at edges that are curved, if there are no nodes past them: all of some was bare."""
    offset = 0.5 if by_cells else 0.0
    raster = _wave_raster(
        np.arange(-180.0 + offset, 180.1), np.arange(-90.0 + offset, 90.1)
    )
    picture = _pygmt_map(tmp_path, raster, region, projection, nan_transparent=True)
    is_red = np.abs(picture - (1, 0, 0)).max(axis=-1) < 0.1
    is_white = picture.min(axis=-1) > 0.95  # beside the map
    assert is_red.sum() < 0.01 * (~is_white).sum()


@pytest.mark.parametrize("cells", [0.775, 10.41])
def test_pygmt_draws_grids_with_coordinates_in_32_bits(tmp_path, cells):
    """GMT reads a grid from 100.30000305 as from 100.3, and that is a whole cell from the edge."""
    lons, lats = np.arange(1003, 1600) / 10.0, np.arange(-493, 1) / 10.0
    values = 0.5 + 0.4 * np.sin(np.add.outer(8.0 * lats, 5.0 * lons))
    region = [100.6, 100.6 + 0.1 * cells, -49.0, -49.0 + 0.1 * cells]
    pictures = [
        _pygmt_map(
            tmp_path,
            gplately.Raster(values, lons=lons.astype(kind), lats=lats.astype(kind)),
            *(region, "M6c"),
        )
        for kind in ("float64", "float32")
    ]
    assert np.abs(pictures[0] - pictures[1]).max() < 0.05


@pytest.mark.parametrize("name", ["Jos\u00e9", "a+b", "a=b", "O'Brien"])
def test_pygmt_draws_on_a_second_map_whatever_the_temporary_folder(
    tmp_path, monkeypatch, capfd, name
):
    """GMT could not say what map there is, if it could not write to the folder. So the grid was
    drawn as if on the first map, or Python died."""
    pygmt = pytest.importorskip("pygmt")
    import tempfile
    from gplately.plot.pygmt_plot import PygmtPlotEngine

    raster = _wave_raster(np.arange(150.0, 211.0, 5.0), np.arange(-60.0, 61.0, 5.0))
    pictures = []
    for folder in (None, tmp_path / name):
        if folder is not None:
            folder.mkdir()
            monkeypatch.setattr(tempfile, "tempdir", str(folder))
        figure = pygmt.Figure()
        figure.basemap(region=[0, 60, -20, 20], projection="M4c", frame="+gblue")
        figure.shift_origin(xshift="5c")
        figure.basemap(region="d", projection="N0/10c", frame="+gred")
        PygmtPlotEngine().plot_grid(figure, raster, cmap="turbo", nan_transparent=True)
        pictures.append(_picture(figure, tmp_path, dpi=60))
    np.testing.assert_allclose(pictures[1], pictures[0], atol=0.02)
    assert (np.abs(pictures[0] - (1, 0, 0)).max(axis=-1) > 0.1).mean() > 0.2
    assert "ERROR" not in "".join(capfd.readouterr())


@pytest.mark.parametrize("by_cells", [False, True])
@pytest.mark.parametrize("spacing", [5.0, 10.0])
@pytest.mark.parametrize(
    "region",
    [
        [-30, 60, 30, 80],
        [-30, 60, -85, 0],
        [100, 140, -86, -70],
        [-180, 180, 0, 84],
        [0, 360, -86, -40],
    ],
)
def test_pygmt_draws_a_grid_near_a_pole_in_mercator(
    tmp_path, region, spacing, by_cells
):
    """GMT drew nothing, if a row that it was given is at the pole."""
    pygmt = pytest.importorskip("pygmt")

    offset = 0.5 * spacing if by_cells else 0.0
    lons = np.arange(-180.0 + offset, 180.1, spacing)
    lats = np.arange(-90.0 + offset, 90.1, spacing)
    # The values are the latitudes.
    values = np.broadcast_to(lats[:, np.newaxis], (len(lats), len(lons)))
    raster = gplately.Raster(values, lons=lons, lats=lats)
    palette = str(tmp_path / "gray.cpt")
    pygmt.makecpt(cmap="gray", series=(-90, 90), output=palette)
    picture = _pygmt_map(tmp_path, raster, region, "M8c", cmap=palette)
    height = len(picture)
    picture = picture[3:-3, 3:-3]  # without the frame
    assert np.ptp(picture, axis=-1).max() < 0.05  # gray, and not red
    south, north = np.log(np.tan(np.radians(45.0 + 0.5 * np.array(region[2:]))))
    y = north - (np.arange(height) + 0.5) * (north - south) / height
    lat = 2.0 * np.degrees(np.arctan(np.exp(y))) - 90.0
    out_by = np.abs(180.0 * picture[..., 0] - 90.0 - lat[3:-3, np.newaxis])
    # (GMT draws a coarse grid in steps, of up to a cell or so.)
    assert out_by.mean() < 0.4 * spacing and out_by.max() < 1.5 * spacing


@pytest.mark.parametrize("offset", [0.0, 2.5])
def test_pygmt_draws_a_grid_on_a_map_of_a_region_with_a_pole(tmp_path, offset):
    lons, lats = np.arange(-180.0 + offset, 181, 5), np.arange(-90.0 + offset, 91, 5)
    picture = _pygmt_map(tmp_path, _wave_raster(lons, lats), [-30, 60, 30, 90], "Q8c")
    is_red = np.abs(picture - (1, 0, 0)).max(axis=-1) < 0.1
    assert not is_red[3:-3, 3:-3].any()


def test_pygmt_shades_a_grid_on_a_map_of_a_region(tmp_path):
    """Only that part of a grid is drawn, so only that part of its shading is used."""
    import xarray as xr

    lons, lats = np.arange(-180.0, 181.0), np.arange(-90.0, 91.0)
    slope = 1000.0 * np.sin(np.radians(12.0 * np.add.outer(0.5 * lats, lons)))
    shading = xr.DataArray(slope, {"lat": lats, "lon": lons}, ("lat", "lon"))
    raster = gplately.Raster(np.ones((181, 361)), lons=lons, lats=lats)
    raster.data[:, 200:] = 2.0
    pictures = []
    # Of the globe, and of the region alone, with what is needed around it.
    for west, east, south, north in ((-180, 180, -90, 90), (15, 65, -25, 25)):
        is_in = (lats >= south) & (lats <= north), (lons >= west) & (lons <= east)
        part = gplately.Raster(
            raster.data[np.ix_(*is_in)], lons=lons[is_in[1]], lats=lats[is_in[0]]
        )
        some_shading = shading.sel(lat=slice(south, north), lon=slice(west, east))
        for value in (some_shading, None):
            pictures.append(
                _pygmt_map(tmp_path, part, [20, 60, -20, 20], "M8c", shading=value)
            )
    whole, not_shaded, region, _ = pictures
    changed, changed_too = (
        (picture - not_shaded).sum(axis=-1) for picture in (whole, region)
    )

    def alike(shift, axis):
        inside = (slice(20, -20), slice(20, -20))
        moved = np.roll(changed, shift, axis)[inside]
        return np.corrcoef(moved.ravel(), changed_too[inside].ravel())[0, 1]

    # It is in the same place. (But not as bright, which is relative to the slopes in all of it.)
    in_place = alike(0, 0)
    assert in_place > 0.7
    for shift in (-3, 3):
        assert alike(shift, 0) < in_place and alike(shift, 1) < in_place


def test_pygmt_draws_the_whole_grid_if_gmt_cannot_say_what_map_there_is(
    tmp_path, monkeypatch
):
    pytest.importorskip("pygmt")
    from gplately.plot import pygmt_plot

    raster = _wave_raster(np.arange(-180.0, 181.0, 5.0), np.arange(-90.0, 91.0, 5.0))
    expected = _pygmt_map(tmp_path, raster, "d", "N0/10c")

    def fail(*_):
        raise RuntimeError("no answer")

    monkeypatch.setattr(pygmt_plot, "_region_of_map", fail)
    messages = []
    monkeypatch.setattr(pygmt_plot.logger, "warning", messages.append)
    picture = _pygmt_map(tmp_path, raster, "d", "N0/10c")
    np.testing.assert_allclose(picture, expected, atol=0.02)
    assert len(messages) == 1 and "no answer" in messages[0]


def test_pygmt_draws_on_the_figure_it_is_given(tmp_path):
    """Not that which was drawn on last."""
    pygmt = pytest.importorskip("pygmt")
    from gplately.plot.pygmt_plot import PygmtPlotEngine

    lons, lats = np.arange(150.0, 211.0), np.arange(-60.0, 61.0)
    raster = _wave_raster(lons, lats)
    expected = _pygmt_map(tmp_path, raster, "d", "Q0/10c")
    figure, other = pygmt.Figure(), pygmt.Figure()
    figure.basemap(region="d", projection="Q0/10c", frame="+gred")
    other.basemap(region=[0, 60, 0, 40], projection="M4c", frame="+gblue")
    PygmtPlotEngine().plot_grid(figure, raster, cmap="viridis")
    np.testing.assert_allclose(_picture(figure, tmp_path), expected, atol=0.02)


def test_asking_gmt_for_the_map_does_not_make_one(tmp_path):
    """GMT makes one up to answer, and then draws the next thing on it: a square of 15 cm."""
    pygmt = pytest.importorskip("pygmt")
    import xarray as xr
    from gplately.plot.pygmt_plot import PygmtPlotEngine, _region_of_map

    PygmtPlotEngine()  # (which imports PyGMT)
    lons, lats = np.arange(100.0, 161.0), np.arange(-30.0, 1.0)
    grid = xr.DataArray(
        np.add.outer(lats, lons), {"lat": lats, "lon": lons}, ("lat", "lon")
    )
    grid.gmt.gtype = 1
    shapes = []
    for is_asked in (False, True):
        figure = pygmt.Figure()
        if is_asked:
            assert _region_of_map(figure, (100.0, 160.0, -30.0, 0.0)) is None
        figure.grdimage(grid, cmap="viridis")
        shapes.append(_picture(figure, tmp_path, dpi=40).shape)
        assert _region_of_map(figure, (0.0, 10.0, 0.0, 10.0)) == pytest.approx(
            (100.0, 160.0, -30.0, 0.0), abs=1e-6
        )
    assert shapes[0] == shapes[1]


def test_pygmt_cannot_draw_a_single_row(tmp_path):
    raster = gplately.Raster(
        np.ones((1, 5)), lons=np.arange(5.0), lats=np.array([10.0])
    )
    with pytest.raises(ValueError, match="single row"):
        _pygmt_map(tmp_path, raster, "d", "Q0/10c")


def test_pygmt_shades_a_region_across_the_map_edge(tmp_path):
    """With shading of its own coordinates, or others."""
    import xarray as xr

    lons, lats = np.arange(150.0, 211.0), np.arange(-60.0, 61.0)
    raster = gplately.Raster(np.ones((121, 61)), lons=lons, lats=lats)
    raster.data[:, 40:] = 2.0
    for step in (1, 2):
        slope, _ = np.meshgrid(1000.0 * (np.arange(0, 61, step) % 20), lats[::step])
        shading = xr.DataArray(
            slope,
            coords={"lat": lats[::step], "lon": lons[::step]},
            dims=("lat", "lon"),
        )
        plain, shaded = (
            _pygmt_map(tmp_path, raster, "d", "Q0/10c", shading=value)
            for value in (None, shading)
        )
        is_drawn = (np.abs(plain - (1, 0, 0)).max(axis=-1) > 0.1) & (
            np.abs(plain - 0.502).max(axis=-1) > 0.05
        )
        changed = np.abs(plain - shaded).max(axis=-1) > 0.05
        # Beside the map, where the shading has to be put on its turn too.
        beside, on_map = (
            _pygmt_map(
                tmp_path,
                gplately.Raster(raster.data, lons=lons + shift, lats=lats),
                "d",
                "Q0/10c",
                shading=shading.assign_coords(lon=shading.lon + shift),
            )
            for shift in (30.0, -330.0)
        )
        np.testing.assert_array_equal(beside, on_map)
        # On both sides of the map.
        middle = plain.shape[1] // 2
        for side in (slice(None, middle), slice(middle, None)):
            assert is_drawn[:, side].any()
            assert changed[:, side][is_drawn[:, side]].mean() > 0.5
        assert not changed[~is_drawn].any()


@pytest.mark.parametrize("clockwise", [True, False])
def test_cartopy_does_not_fill_the_hole_of_a_feature(clockwise):
    """`plot_pygplates_features()` did, if it went the same way round as the exterior."""
    import cartopy.crs as ccrs
    import matplotlib.pyplot as plt
    from gplately.plot.cartopy_plot import CartopyPlotEngine

    def box(size):
        return [(-size, -size), (-size, size), (size, size), (size, -size)]

    feature = pygplates.Feature()
    exterior = box(60)[::-1] if clockwise else box(60)
    feature.set_geometry(pygplates.PolygonOnSphere(exterior, [box(30)]))
    figure = plt.figure(figsize=(4, 2), dpi=50)
    ax = figure.add_axes((0, 0, 1, 1), projection=ccrs.PlateCarree())
    ax.set_global()
    CartopyPlotEngine().plot_pygplates_features(ax, feature, facecolor="red")
    figure.canvas.draw()
    image = np.asarray(figure.canvas.buffer_rgba())[..., :3]
    plt.close(figure)
    assert tuple(image[50, 100]) == (255, 255, 255)  # in the hole, at 0, 0
    assert tuple(image[50, 125]) == (255, 0, 0)  # at 45 E


def _plot_grid_from_netcdf(tmp_path, model, engine, filename, middle=0):
    """A picture of a map of the globe with a grid on it, whose values from -120 to 120 are black to
    white, and which is red where there is none: the values, NaN where it is red."""
    import matplotlib.image
    import matplotlib.pyplot as plt
    from gplately.plot.cartopy_plot import CartopyPlotEngine
    from gplately.plot.pygmt_plot import PygmtPlotEngine

    if engine == "pygmt":
        pygmt = pytest.importorskip("pygmt")
        plot = gplately.PlotTopologies(model, plot_engine=PygmtPlotEngine())
        palette, picture = str(tmp_path / "gray.cpt"), str(tmp_path / "map.png")
        with pygmt.config(COLOR_NAN="red"):  # (else it is a gray that values have too)
            pygmt.makecpt(cmap="gray", series=(-120, 120), output=palette)
        figure = pygmt.Figure()
        figure.basemap(
            region=[middle - 180, middle + 180, -90, 90],
            projection=f"Q{middle}/10c",
            frame="+gred",
        )
        plot.plot_grid_from_netCDF(figure, filename, cmap=palette)
        figure.savefig(picture, dpi=100, crop=True)
        image = matplotlib.image.imread(picture)[..., :3]
    else:
        import cartopy.crs as ccrs

        plot = gplately.PlotTopologies(model, plot_engine=CartopyPlotEngine())
        figure = plt.figure(figsize=(4, 2), dpi=100)
        ax = figure.add_axes((0, 0, 1, 1), projection=ccrs.PlateCarree(middle))
        ax.set_global()
        ax.set_facecolor("red")
        # (Without blending the edges of a grid with what is behind it.)
        options = dict(vmin=-120, vmax=120, interpolation="nearest")
        plot.plot_grid_from_netCDF(ax, filename, cmap="gray", **options)
        figure.canvas.draw()
        image = np.asarray(figure.canvas.buffer_rgba())[..., :3] / 255.0
        plt.close(figure)
    is_red = image[..., 0] - image[..., 1] > 0.5
    return np.where(is_red, np.nan, 240.0 * image[..., 1] - 120.0)


@pytest.mark.parametrize("engine", ["cartopy", "pygmt"])
@pytest.mark.parametrize(
    "lons",
    [
        np.arange(-180.0, 181.0, 5.0),
        np.arange(0.0, 361.0, 5.0),
        np.arange(-177.5, 180.0, 5.0),
        np.arange(150.0, 211.0, 5.0),
        np.r_[0.0:360.0:5],
    ],
)
def test_plot_grid_from_netcdf(tmp_path, two_plate_model, lons, engine):
    """Global grids with their first column again at the end were an error."""
    filename = _write_wave(tmp_path / "grid.nc", lons, np.arange(-90.0, 91.0, 5.0))
    is_region = lons[-1] - lons[0] < 300.0
    for middle in (0, 180):
        values = _plot_grid_from_netcdf(
            tmp_path, two_plate_model, engine, filename, middle
        )
        height, width = values.shape
        lon = (np.arange(width) + 0.5) * 360.0 / width + middle - 180.0
        lat = 90.0 - (np.arange(height) + 0.5) * 180.0 / height
        # (Not at the edge of the map, where its frame is.)
        values, lon, lat = values[5:-5, 5:-5], lon[5:-5], lat[5:-5]
        # Each is that of a node no more than a cell and a half away.
        assert np.nanmax(np.abs(values - _wave(*np.meshgrid(lon, lat)))) < 14.0
        from_180 = np.abs(np.mod(lon, 360.0) - 180.0)
        assert np.isfinite(values[:, from_180 < (27.0 if is_region else 181.0)]).all()
        assert np.isnan(values[:, from_180 > (38.0 if is_region else 181.0)]).all()


@pytest.mark.parametrize("engine", ["cartopy", "pygmt"])
def test_plot_grid_from_netcdf_with_no_coordinates(tmp_path, two_plate_model, engine):
    """It was stretched over the globe."""
    import xarray as xr

    values = _wave(*np.meshgrid(np.arange(100.0, 161.0), np.arange(-40.0, 41.0)))
    data_arrays = {
        "none": xr.DataArray(values, dims=("lat", "lon"), name="z"),
        "of other names": xr.DataArray(
            values, {"yc": np.arange(81.0), "xc": np.arange(61.0)}, ("yc", "xc"), "z"
        ),
        "only one": xr.DataArray(
            values, {"lat": np.arange(-40.0, 41.0)}, ("lat", "lon"), "z"
        ),
    }
    for name, data_array in data_arrays.items():
        filename = str(tmp_path / f"{name}.nc")
        data_array.to_netcdf(filename)
        with pytest.raises(
            ValueError, match="Cannot find the longitudes and latitudes"
        ):
            _plot_grid_from_netcdf(tmp_path, two_plate_model, engine, filename)
    filename = str(tmp_path / "three dimensions.nc")
    xr.DataArray(
        values[np.newaxis],
        {"time": [0.0], "lat": np.arange(-40.0, 41.0), "lon": np.arange(100.0, 161.0)},
        ("time", "lat", "lon"),
        "z",
    ).to_netcdf(filename)
    with pytest.raises(ValueError, match="two-dimensional"):
        _plot_grid_from_netcdf(tmp_path, two_plate_model, engine, filename)


@pytest.mark.parametrize(
    "lons, num_columns",
    [
        (np.arange(0.0, 361.0), 361),
        (np.arange(0.0, 360.0), 361),
        (np.arange(360.0, -1.0, -1.0), 361),
        (np.arange(-300.0, 61.0), 361),
        (np.arange(0.5, 360.0), 360),
        (np.arange(0.0, 360.01, 0.1).astype(np.float32), 3601),
        (np.arange(-180.0, 181.0), 361),
        (np.arange(-180.0, 180.0), 361),
        # With a column more at the start. (Cartopy resamples those that stick out by over half a
        # degree.)
        (np.arange(0.9, 360.0), None),
        (0.15 + 0.25 * np.arange(1440), 1441),
        (np.arange(4.5, 360.0, 5.0), None),
        # As they are: evenly spaced, but not once they are moved round. (Cartopy resamples it.)
        (np.arange(0.0, 360.0, 0.7), None),
    ],
)
def test_cartopy_draws_global_rasters_as_they_are(lons, num_columns):
    """One on 0 to 360 was resampled to 750 rows, on a map of the same projection."""
    import cartopy.crs as ccrs
    import matplotlib.pyplot as plt
    from gplately.plot.cartopy_plot import CartopyPlotEngine

    lats = np.arange(-89.5, 90.0)
    raster = _wave_raster(lons, lats)
    alpha = np.broadcast_to(np.mod(raster.lons, 360.0) / 360.0, raster.shape)
    for options in ({}, dict(shading=True), dict(alpha=alpha)):
        figure = plt.figure(figsize=(4, 2), dpi=100)
        ax = figure.add_axes((0, 0, 1, 1), projection=ccrs.PlateCarree())
        ax.set_facecolor("red")
        image = CartopyPlotEngine().plot_grid(
            ax, raster, projection=ccrs.PlateCarree(), cmap="gray", **options
        )
        if num_columns is not None:
            assert image.get_array().shape[:2] == (180, num_columns)
            if "alpha" in options:  # in the order of the columns drawn
                west, east = image.get_extent()[:2]
                drawn = west + (np.arange(num_columns) + 0.5) * (
                    (east - west) / num_columns
                )
                turns = np.mod(image.get_alpha()[0] - drawn / 360.0 + 0.5, 1.0) - 0.5
                np.testing.assert_allclose(turns, 0.0, atol=1e-5)
        np.testing.assert_allclose(ax.get_extent(), (-180.0, 180.0, -90.0, 90.0))
        figure.canvas.draw()
        picture = np.asarray(figure.canvas.buffer_rgba())[..., :3].astype(int)
        plt.close(figure)
        if "shading" not in options:
            # Raster.plot() draws the same.
            figure = plt.figure(figsize=(4, 2), dpi=100)
            ax = figure.add_axes((0, 0, 1, 1), projection=ccrs.PlateCarree())
            other = raster.plot(ax, cmap="gray", **options)
            np.testing.assert_array_equal(other.get_array(), image.get_array())
            np.testing.assert_array_equal(other.get_alpha(), image.get_alpha())
            assert other.get_extent() == image.get_extent()
            plt.close(figure)
        if options:
            continue
        # Brightest where the field is highest. (Not at the edges, where the frame of the map is.)
        lon = ((np.arange(400) + 0.5) * 0.9 - 180.0)[4:-4]
        row = picture[100, 4:-4]
        assert np.max(row[:, 0] - row[:, 1]) < 10
        peak = lon[row[:, 1] == row[:, 1].max()].mean()
        assert peak == pytest.approx(
            np.degrees(0.5), abs=3.0 if len(lons) < 100 else 1.0
        )


@pytest.mark.parametrize("middle", [0, 180])
@pytest.mark.parametrize("spacing", [1.0, 5.0])
def test_cartopy_draws_all_of_the_globe(middle, spacing):
    """Up to half a cell of it was left out at 180 degrees, whichever longitude the first column of
    a global raster is on."""
    import cartopy.crs as ccrs
    import matplotlib.pyplot as plt
    from gplately.plot.cartopy_plot import CartopyPlotEngine

    offsets = (0.0, 0.4, 0.6, 0.9)
    figure, axes = plt.subplots(
        *(len(offsets), 3),
        figsize=(12, 8),
        dpi=100,
        gridspec_kw=dict(left=0, right=1, bottom=0, top=1, wspace=0, hspace=0),
        subplot_kw=dict(projection=ccrs.PlateCarree(middle)),
    )
    for offset, row in zip(offsets, axes):
        for first, ax in zip((-180.0, 0.0, 97.0), row):
            lons = first + spacing * (offset + np.arange(360 / spacing))
            raster = _wave_raster(lons, np.arange(-90.0, 91.0, spacing))
            ax.set_global()
            ax.set_facecolor("red")
            ax.spines["geo"].set_visible(False)
            with warnings.catch_warnings():
                # (That it does not resample this one, when it does not.)
                warnings.filterwarnings("ignore", message="ignoring regrid_shape")
                CartopyPlotEngine().plot_grid(
                    ax, raster, ccrs.PlateCarree(), cmap="gray", regrid_shape=200
                )
    figure.canvas.draw()
    picture = np.asarray(figure.canvas.buffer_rgba())[..., :3].astype(int)
    plt.close(figure)
    is_red = picture[..., 0] - picture[..., 1] > 30
    # (Where one map is next to another there can be a pixel of both.)
    maps = is_red.reshape(len(offsets), 200, 3, 400)[:, 2:-2, :, 2:-2]
    assert not maps.any(), np.argwhere(maps.any(axis=(1, 3)))


@pytest.mark.parametrize(
    "lons", [np.r_[0.0:51.0:5, 310.0:361.0:5], np.arange(73) * 5.0]
)
def test_cartopy_shades_with_a_data_array(lons):
    """Whose rows and columns can be in another order than those of the raster."""
    import cartopy.crs as ccrs
    import matplotlib.pyplot as plt
    import xarray as xr
    from gplately.plot.cartopy_plot import CartopyPlotEngine

    lats = np.arange(-40.0, 41.0, 5.0)
    raster = _wave_raster(lons, lats)

    def slope(some_lons):
        return 1000.0 * np.sin(np.radians(3.0 * np.add.outer(lats, some_lons)))

    shading = xr.DataArray(slope(lons), {"lat": lats, "lon": lons}, ("lat", "lon"))
    pictures = []
    for value in (slope(raster.lons), shading, shading.T):
        for in_dict in (False, True):
            figure = plt.figure()
            ax = figure.add_subplot(projection=ccrs.Robinson())
            options = dict(intensity=value, scale=10.0) if in_dict else value
            image = CartopyPlotEngine().plot_grid(
                ax, raster, projection=ccrs.PlateCarree(), shading=options
            )
            pictures.append(np.ma.filled(image.get_array(), 0.0))
            plt.close(figure)
    for picture in pictures[1:]:
        np.testing.assert_allclose(picture, pictures[0], atol=1e-6)


_EQUAL_AREAS = np.degrees(np.arcsin(np.linspace(-1.0, 1.0, 61)))
_FINER_AT_GREENWICH = np.r_[0.0:20.0:0.5, 20.0:340.0:5, 340.0:360.0:0.5]


@pytest.mark.parametrize("how", ["plot_grid", "plot", "pygmt", "pygmt_data_array"])
@pytest.mark.parametrize(
    "lons, lats",
    [
        (np.arange(0.0, 360.0, 5.0), _EQUAL_AREAS),
        (np.arange(-180.0, 180.0, 5.0), _EQUAL_AREAS[::-1]),
        (_FINER_AT_GREENWICH, np.arange(-90.0, 91.0, 5.0)),
        (_FINER_AT_GREENWICH, _EQUAL_AREAS),
        # Gaussian: as good as evenly spaced, but for a strip at the poles that was left out.
        (
            np.arange(0.0, 360.0, 3.75),
            np.degrees(np.arcsin(np.polynomial.legendre.leggauss(48)[0])),
        ),
        # A region.
        (
            100.0 + 50.0 * np.linspace(0.0, 1.0, 30) ** 1.5,
            -40.0 + 60.0 * np.linspace(0.0, 1.0, 25) ** 1.5,
        ),
        (
            100.0 + 50.0 * np.linspace(1.0, 0.0, 30) ** 1.5,
            -40.0 + 60.0 * np.linspace(1.0, 0.0, 25) ** 1.5,
        ),
        # With cells along the other axis.
        (np.arange(102.5, 160.0, 5.0), -40.0 + 60.0 * np.linspace(0.0, 1.0, 25) ** 1.5),
        # Across 180.
        (
            150.0 + 60.0 * np.linspace(0.0, 1.0, 30) ** 1.5,
            -40.0 + 60.0 * np.linspace(0.0, 1.0, 25) ** 1.5,
        ),
    ],
)
def test_unevenly_spaced_rasters_are_drawn_where_they_are(tmp_path, lons, lats, how):
    """They were drawn as if evenly spaced."""
    import cartopy.crs as ccrs
    import matplotlib.image
    import matplotlib.pyplot as plt
    from gplately.plot.cartopy_plot import CartopyPlotEngine
    from gplately.plot.pygmt_plot import PygmtPlotEngine

    raster = _wave_raster(lons, lats)
    if how.startswith("pygmt"):
        pygmt = pytest.importorskip("pygmt")
        palette, picture = str(tmp_path / "gray.cpt"), str(tmp_path / "map.png")
        with pygmt.config(COLOR_NAN="red"):
            pygmt.makecpt(cmap="gray", series=(-120, 120), output=palette)
        figure = pygmt.Figure()
        figure.basemap(region="d", projection="Q0/18c", frame="+gred")
        grid = raster if how == "pygmt" else raster.to_data_array()
        PygmtPlotEngine().plot_grid(figure, grid, cmap=palette)
        figure.savefig(picture, dpi=100, crop=True)
        image = matplotlib.image.imread(picture)[..., :3]
    else:
        figure = plt.figure(figsize=(7.2, 3.6), dpi=100)
        ax = figure.add_axes((0, 0, 1, 1), projection=ccrs.PlateCarree())
        ax.set_global()
        ax.set_facecolor("red")
        options = dict(cmap="gray", vmin=-120, vmax=120, interpolation="nearest")
        if how == "plot":
            raster.plot(ax, **options)
        else:
            CartopyPlotEngine().plot_grid(
                ax, raster, projection=ccrs.PlateCarree(), **options
            )
        figure.canvas.draw()
        image = np.asarray(figure.canvas.buffer_rgba())[..., :3] / 255.0
        plt.close(figure)
    height, width = image.shape[:2]
    lon = (np.arange(width) + 0.5) * 360.0 / width - 180.0
    lat = 90.0 - (np.arange(height) + 0.5) * 180.0 / height
    # (Not at the edge of the map, where its frame is.)
    image, lon, lat = image[4:-4, 4:-4], lon[4:-4], lat[4:-4]
    to_lons = np.abs(np.mod(np.subtract.outer(lon, lons) + 180.0, 360.0) - 180.0)
    to_lats = np.abs(np.subtract.outer(lat, lats))
    # Each pixel is that of the nearest node (unless it is as good as half way between two).
    expected = raster.data[np.ix_(to_lats.argmin(axis=1), to_lons.argmin(axis=1))]
    is_clear = np.logical_and.outer(
        *(
            np.subtract(*np.sort(distances, axis=1)[:, 1::-1].T) > 1.0
            for distances in (to_lats, to_lons)
        )
    )
    is_in = np.full(expected.shape, True)
    if np.ptp(lons) < 300.0:
        # (Out to the edges of its cells, but for a pixel.)
        south, west = (
            coords.min() - 0.5 * np.abs(np.diff(np.sort(coords)))[0] + 0.6
            for coords in (lats, lons)
        )
        north, east = (
            coords.max() + 0.5 * np.abs(np.diff(np.sort(coords)))[-1] - 0.6
            for coords in (lats, lons)
        )
        lon = west + np.mod(lon - west, 360.0)
        is_in = np.logical_and.outer((lat > south) & (lat < north), lon < east)
    is_red = image[..., 0] - image[..., 1] > 0.3
    assert not is_red[is_in].any()
    different = np.abs(240.0 * image[..., 1] - 120.0 - expected)
    assert (is_clear & is_in).mean() > (0.01 if np.ptp(lons) < 300.0 else 0.3)
    assert (different[is_clear & is_in] < 3.0).all()


@pytest.mark.parametrize("how", ["plot", "plot_grid", "array"])
def test_transparency_of_a_raster_with_north_first(how):
    """Cartopy turns over such an image if it resamples it, but not its transparency."""
    import cartopy.crs as ccrs
    import matplotlib.pyplot as plt
    from gplately.plot.cartopy_plot import CartopyPlotEngine

    lons, lats = np.arange(-180.0, 181.0, 5.0), np.arange(-90.0, 91.0, 5.0)
    alpha = np.broadcast_to((90.0 + lats[:, None]) / 180.0, (len(lats), len(lons)))
    for projection in (ccrs.PlateCarree(), ccrs.Robinson()):
        pictures = []
        for step in (1, -1):
            raster = _wave_raster(lons, lats[::step])
            figure = plt.figure()
            ax = figure.add_subplot(projection=projection)
            ax.set_global()
            if how == "plot":
                raster.plot(ax, alpha=alpha[::step])
            else:
                options = dict(projection=ccrs.PlateCarree(), alpha=alpha[::step])
                if how == "array":
                    options["origin"] = raster.origin
                    raster = raster.data
                CartopyPlotEngine().plot_grid(ax, raster, **options)
            figure.canvas.draw()
            pictures.append(np.asarray(figure.canvas.buffer_rgba()) / 255.0)
            plt.close(figure)
        # (But for pixels between two rows.)
        differs = np.abs(pictures[0] - pictures[1]).max(axis=-1) > 0.02
        assert differs.mean() < 0.02


def test_images_across_180_degrees_are_centred_for_cartopy():
    """It wraps each cell of them otherwise, and takes minutes for many. The map does not zoom in."""
    import cartopy.crs as ccrs
    import matplotlib.pyplot as plt
    from gplately.plot.cartopy_plot import CartopyPlotEngine
    from gplately.plot._raster_image import _centred_on_image

    extent = (150.0, 210.0, -40.0, 20.0)
    raster = _wave_raster(np.arange(151.0, 210.0, 2.0), np.arange(-39.0, 20.0, 2.0))
    for projection in (
        ccrs.PlateCarree(),
        ccrs.PlateCarree(central_longitude=180),
        ccrs.Robinson(),
        ccrs.SouthPolarStereo(),
    ):
        figure = plt.figure()
        ax = figure.add_subplot(projection=projection)
        ax.set_global()
        limits = ax.get_extent()
        # As Cartopy draws it itself.
        as_it_is = ax.imshow(
            raster.data, extent=extent, origin="lower", transform=ccrs.PlateCarree()
        ).get_array()
        transform, new_extent = _centred_on_image(ax, ccrs.PlateCarree(), extent)
        assert -180.0 <= new_extent[0] < new_extent[1] <= 180.0
        assert transform != ccrs.PlateCarree() and transform != projection
        for image in (
            raster.plot(ax),
            CartopyPlotEngine().plot_grid(ax, raster, projection=ccrs.PlateCarree()),
            CartopyPlotEngine().plot_grid(
                ax, raster.data, ccrs.PlateCarree(), extent=(151, 209, -39, 19)
            ),
        ):
            is_there = ~np.ma.getmaskarray(as_it_is)
            differs = np.ma.getmaskarray(image.get_array()) == is_there
            assert is_there.any() and differs.mean() < 1e-3
            differs |= is_there & (image.get_array().filled(0) != as_it_is.filled(0))
            assert differs.mean() < 0.01 * is_there.mean()
            assert ax.get_extent() == limits
        plt.close(figure)
        # One that does not go past 180 is left as it is, and one that goes past on both sides
        # (since it goes all the way round), and one of another projection.
        for args in (
            (ccrs.PlateCarree(), (100.0, 180.0, -40.0, 20.0)),
            (ccrs.PlateCarree(), (-182.5, 182.5, -40.0, 20.0)),
            (ccrs.Mercator(), extent),
        ):
            assert _centred_on_image(ax, *args) == args
        # Nor one that goes less than half a degree past it, if Cartopy draws it as it is.
        args = (ccrs.PlateCarree(), (100.0, 180.4, -40.0, 20.0))
        is_drawn_as_it_is = projection == ccrs.PlateCarree()
        assert (_centred_on_image(ax, *args) == args) == is_drawn_as_it_is


@pytest.mark.parametrize("projection", ["Q8c", "M8c"])
@pytest.mark.parametrize("uneven", ["lats", "lons"])
def test_pygmt_draws_all_cells_if_only_the_other_axis_is_uneven(
    tmp_path, projection, uneven
):
    """They were drawn from the middle of the first to that of the last."""
    # Of cells from 100 to 160 E and 30 S to 30 N, but for those that are not even.
    lons, lats = np.arange(102.5, 160.0, 5.0), np.arange(-27.5, 30.0, 5.0)
    if uneven == "lats":
        lats = -30.0 + 60.0 * np.linspace(0.0, 1.0, 25) ** 1.5
    else:
        lons = 100.0 + 60.0 * np.linspace(0.0, 1.0, 25) ** 1.5
    values = np.where(
        np.add.outer(np.arange(len(lats)), np.arange(len(lons))) % 2, 1, 2
    )
    raster = gplately.Raster(values.astype(float), lons=lons, lats=lats)
    picture = _pygmt_map(tmp_path, raster, [90, 170, -40, 40], projection)
    is_drawn = np.abs(picture - (1, 0, 0)).max(axis=-1) > 0.3
    height, width = is_drawn.shape
    if uneven == "lats":
        is_drawn = is_drawn[height // 2]
        first, last = 100.0, 160.0
        coords = 90.0 + 80.0 * (np.arange(width) + 0.5) / width
    else:
        is_drawn = is_drawn[::-1, width // 2]
        first, last = -30.0, 30.0
        y = 2.0 * (np.arange(height) + 0.5) / height - 1.0
        coords = 40.0 * y
        if projection == "M8c":
            y *= np.arctanh(np.sin(np.radians(40.0)))
            coords = np.degrees(np.arcsin(np.tanh(y)))
    is_drawn[:3] = is_drawn[-3:] = False  # (the frame)
    drawn = coords[np.flatnonzero(is_drawn)[[0, -1]]]
    np.testing.assert_allclose(drawn, (first, last), atol=0.6)


def test_raster_at_evenly_spaced_nodes():
    """Along both axes, but not all the way round if those are even: it has no edges there."""
    from gplately.plot._raster_image import evenly_spaced

    even, uneven = np.arange(0.0, 360.0, 5.0), _FINER_AT_GREENWICH
    region = np.arange(102.5, 160.0, 5.0)
    for lons, lats, are_same in (
        (even, np.arange(-90.0, 91.0, 5.0), (True, True)),
        (even, _EQUAL_AREAS, (True, False)),
        (uneven, np.arange(-90.0, 91.0, 5.0), (False, False)),
        (region, _EQUAL_AREAS, (False, False)),
    ):
        raster = _wave_raster(lons, lats)
        new_raster = evenly_spaced(raster)
        assert (new_raster is raster) == all(are_same)
        assert np.array_equal(new_raster.lons, lons) == are_same[0]
        assert np.array_equal(new_raster.lats, lats) == are_same[1]


def test_evenly_spaced_nodes():
    from gplately.plot._raster_image import evenly_spaced_nodes

    for coords, is_longitude in (
        (np.arange(-180.0, 181.0, 5.0), True),
        (np.arange(360.0, -1.0, -5.0), True),
        (np.arange(-87.5, 90.0, 5.0), False),
        (np.arange(-90.0, 91.0, 5.0), False),
        (np.arange(20.0, 50.0), False),
        (np.array([10.0]), False),
        (np.array([10.0, 20.0]), True),
    ):
        index, nodes = evenly_spaced_nodes(coords, is_longitude)
        assert index is None
        np.testing.assert_array_equal(nodes, coords)
        if len(coords) == 1:
            continue
        # From edge to edge, if they are to be.
        index, nodes = evenly_spaced_nodes(coords, is_longitude, or_none=False)
        half = 0.5 * (coords[1] - coords[0])
        is_round = abs(coords[-1] - coords[0]) == 360.0
        edges = (coords[0] - half, coords[-1] + half)
        edges = coords[[0, -1]] if is_round else edges
        edges = np.clip(edges, -90, 90) if not is_longitude else edges
        np.testing.assert_allclose((nodes[0], nodes[-1]), edges)
        assert np.abs(coords[index] - nodes)[1:-1].max() <= abs(half) + 1e-9
    # All the way round, with the first again at the end.
    index, nodes = evenly_spaced_nodes(_FINER_AT_GREENWICH, True)
    np.testing.assert_allclose((nodes[0], nodes[-1]), (-0.25, 359.75))
    assert index[0] == index[-1] == 0
    np.testing.assert_allclose(np.diff(nodes), nodes[1] - nodes[0])
    np.testing.assert_array_equal(np.unique(index), np.arange(len(_FINER_AT_GREENWICH)))
    # Out to the poles, and in the same order.
    for lats in (_EQUAL_AREAS, _EQUAL_AREAS[::-1]):
        index, nodes = evenly_spaced_nodes(lats, False)
        np.testing.assert_allclose((nodes[0], nodes[-1]), lats[[0, -1]])
        assert np.abs(lats[index] - nodes).max() < 0.51 * np.diff(_EQUAL_AREAS).max()
    # From edge to edge, but no more than are worth it if some are very narrow.
    index, nodes = evenly_spaced_nodes(np.array([10.0, 10.0001, 20.0, 40.0]), False)
    assert len(nodes) == 4001 and nodes[0] == 9.99995 and nodes[-1] == 50.0


def test_transparency_and_shading_of_an_unevenly_spaced_raster():
    """They are arrays of its rows and columns."""
    import cartopy.crs as ccrs
    import matplotlib.pyplot as plt
    from gplately.plot.cartopy_plot import CartopyPlotEngine

    lons = np.arange(-180.0, 181.0)  # (Cartopy resamples wider cells)
    raster = _wave_raster(lons, _EQUAL_AREAS)
    alpha = np.broadcast_to((90.0 + _EQUAL_AREAS[:, None]) / 180.0, raster.shape)
    for how in ("plot_grid", "plot"):
        figure = plt.figure()
        ax = figure.add_subplot(projection=ccrs.PlateCarree())
        if how == "plot":
            image = raster.plot(ax, alpha=alpha)
        else:
            image = CartopyPlotEngine().plot_grid(
                ax, raster, projection=ccrs.PlateCarree(), alpha=alpha
            )
        drawn, south, north = image.get_alpha(), *image.get_extent()[2:]
        assert drawn.shape == image.get_array().shape[:2]
        half = 0.5 * (north - south) / len(drawn)
        lats = np.linspace(south + half, north - half, len(drawn))
        # Each is that of the nearest row.
        nearest = np.abs(np.subtract.outer(lats, _EQUAL_AREAS))
        from_middle = np.abs(180.0 * drawn[:, 0] - 90.0 - lats)
        np.testing.assert_allclose(from_middle, nearest.min(axis=1), atol=1e-6)
        # And it is drawn: white, on black.
        image.set(cmap="gray", clim=(-1001.0, -1000.0))
        ax.set_facecolor("black")
        ax.spines[:].set_visible(False)
        figure.canvas.draw()
        inside = ax.get_window_extent()
        picture = np.asarray(figure.canvas.buffer_rgba())[::-1, :, 0] / 255.0
        rows = np.linspace(inside.y0, inside.y1, 9)[1:-1]
        seen = picture[rows.astype(int), int(0.5 * (inside.x0 + inside.x1))]
        np.testing.assert_allclose(seen, np.linspace(0, 1, 9)[1:-1], atol=0.03)
        plt.close(figure)
    # One colour, on slopes in the north and on the flat in the south.
    slope = 1000.0 * np.sin(np.radians(6.0 * lons)) * (_EQUAL_AREAS[:, None] > 0.0)
    raster = gplately.Raster(np.ones(raster.shape), lons=lons, lats=_EQUAL_AREAS)
    figure = plt.figure()
    ax = figure.add_subplot(projection=ccrs.PlateCarree())
    image = CartopyPlotEngine().plot_grid(
        ax, raster, projection=ccrs.PlateCarree(), shading=slope
    )
    differs = np.ptp(np.asarray(image.get_array()), axis=1).max(axis=-1) > 1e-3
    lats = np.linspace(*image.get_extent()[2:], len(differs))
    plt.close(figure)
    # (The slope at the last row on the flat is that from it to the next.)
    assert differs[lats > 3.0].all() and not differs[lats < -5.0].any()


def test_pygmt_shades_an_unevenly_spaced_raster(tmp_path):
    """With shading on its own rows, which were taken to be evenly spaced too."""
    pygmt = pytest.importorskip("pygmt")
    import matplotlib.image
    from gplately.plot.pygmt_plot import PygmtPlotEngine

    lons = np.arange(0.0, 360.0, 5.0)
    raster = gplately.Raster(np.ones((61, 72)), lons=lons, lats=_EQUAL_AREAS)
    raster.data[0] = 2.0
    # Slopes to the north of 40 degrees, where row 50 of 61 is. (60, if they were evenly spaced.)
    slope = 1000.0 * np.sin(np.radians(6.0 * lons)) * (_EQUAL_AREAS[:, None] > 40.0)
    shading = gplately.Raster(slope, lons=lons, lats=_EQUAL_AREAS).to_data_array()
    figure = pygmt.Figure()
    figure.basemap(region="d", projection="Q0/12c", frame="+gred")
    PygmtPlotEngine().plot_grid(figure, raster, cmap="viridis", shading=shading)
    picture = str(tmp_path / "map.png")
    figure.savefig(picture, dpi=80, crop=True)
    image = matplotlib.image.imread(picture)[4:-4, 4:-4, :3]
    differs = np.ptp(image, axis=1).max(axis=-1) > 0.05
    lat = np.linspace(87.0, -87.0, len(differs))
    assert differs[(lat > 45.0) & (lat < 80.0)].mean() > 0.9
    assert not differs[(lat < 35.0) & (lat > -70.0)].any()


def test_cartopy_draws_an_array_where_its_extent_says():
    """Its nodes, which go from one to the other: the image is half a cell more."""
    import cartopy.crs as ccrs
    import matplotlib.pyplot as plt
    from gplately.plot.cartopy_plot import CartopyPlotEngine

    figure = plt.figure()
    ax = figure.add_subplot(projection=ccrs.PlateCarree())
    data = _wave(
        *np.meshgrid(np.arange(10.0, 51.0, 10.0), np.arange(-20.0, 21.0, 10.0))
    )
    image = CartopyPlotEngine().plot_grid(ax, data, extent=(10, 50, -20, 20))
    np.testing.assert_allclose(image.get_extent(), (5.0, 55.0, -25.0, 25.0))
    plt.close(figure)


def test_reconstruct_grid_to_the_same_time_returns_a_copy(two_plate_model):
    """It returned the grid itself, so changing the result changed what it was given."""
    from gplately.grids import reconstruct_grid

    for grid in (np.ones((5, 5)), np.ma.masked_equal(np.eye(5), 0.0)):
        copied = reconstruct_grid(
            grid, two_plate_model.static_polygons, two_plate_model.rotation_model, 0
        )
        assert type(copied) is type(grid)
        np.testing.assert_array_equal(copied, grid)
        np.testing.assert_array_equal(np.ma.getmask(copied), np.ma.getmask(grid))
        assert not np.shares_memory(copied, grid)


def test_rasters_do_not_warn_when_there_is_nothing_to_do(two_plate_model, caplog):
    """A loop over times that starts at the raster's own, say, is not a mistake."""
    raster = gplately.Raster(
        np.ones((19, 37)), plate_reconstruction=two_plate_model, extent="global"
    )
    # The "gplately" logger does not propagate to the root logger.
    gplately_logger = logging.getLogger("gplately")
    gplately_logger.addHandler(caplog.handler)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            reconstructed = raster.reconstruct(0)
            raster.time = 0
            converted = raster.to_longitude_signed_180()
    finally:
        gplately_logger.removeHandler(caplog.handler)
    # These are copies: changing one does not change the raster that it is of.
    for other in (reconstructed, converted):
        np.testing.assert_array_equal(other.data, raster.data)
        assert other is not raster
        assert not np.shares_memory(other.data, raster.data)
    assert raster.to_longitude_signed_180(inplace=True) is raster
    assert [r.message for r in caplog.records if r.levelno >= logging.WARNING] == []


def test_deprecated_arguments_warn_of_the_line_that_calls(tmp_path, two_plate_model):
    # Python only shows a DeprecationWarning that is of a line of the user's script, by default.
    lons, lats = np.arange(110.0, 161.0, 5.0), np.arange(-20.0, 21.0, 5.0)
    filename = _write_wave(tmp_path / "grid.nc", lons, lats)
    for kwargs in (
        {"filename": filename},
        {"array": np.ones((19, 37))},
        {"data": np.ones((19, 37)), "PlateReconstruction_object": two_plate_model},
    ):
        name = list(kwargs)[-1]
        with pytest.warns(DeprecationWarning, match=name) as warned:
            gplately.Raster(**kwargs)
        assert [w.filename for w in warned if name in str(w.message)] == [__file__]

#
#    Copyright (C) 2024-2026 The University of Sydney, Australia
#
#    This program is free software; you can redistribute it and/or modify it under
#    the terms of the GNU General Public License, version 2, as published by
#    the Free Software Foundation.
#
#    This program is distributed in the hope that it will be useful, but WITHOUT
#    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
#    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
#    for more details.
#
#    You should have received a copy of the GNU General Public License along
#    with this program; if not, write to Free Software Foundation, Inc.,
#    51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
#

"""This sub-module contains tools for working with MaskedArray, ndarray and netCDF4 rasters, as well as gridded-data."""

import logging
import math
import os
import warnings
from multiprocessing import cpu_count
from typing import Tuple, Union, cast, overload, Literal

import matplotlib.colors
import netCDF4
import numpy as np
import pygplates
from pygplates import (
    RotationModel as _RotationModel,
    FiniteRotation as _FiniteRotation,
    Feature as _Feature,
    FeaturesFunctionArgument as _FeaturesFunctionArgument,
    FeatureCollection as _FeatureCollection,
)
from rasterio.enums import MergeAlg
from rasterio.features import rasterize as _rasterize
from rasterio.transform import from_bounds as _from_bounds
from scipy.ndimage import distance_transform_edt, map_coordinates
from scipy.spatial import (
    cKDTree as _cKDTree,  # pyright: ignore[reportAttributeAccessIssue]
)
from scipy.spatial.transform import Rotation as _Rotation
from shapely.ops import transform as shapely_transform

from ..geometry import pygplates_to_shapely
from ..lib.move_raster import rotate_points
from ..utils.longitude_convert import join_ends_of_region, unwrap_longitudes

logger = logging.getLogger("gplately")


def fill_raster(data, invalid=None):
    """Search a grid of ``data`` for invalid cells (i.e NaN-type entries) and fill each
    invalid cell with the value of its nearest valid neighbour.

    .. note::

        Uses scipy's ``distance_transform_edt`` function to perform an Exact Euclidean
        Distance Transform (EEDT). This locates the nearest valid neighbours of an invalid
        ``data`` cell.

        An optional parameter, ``invalid``, is a binary ndarray with the same dimensions
        as ``data`` and the following entries:

        * 1 if its corresponding entry in ``data`` is of NaN-type;
        * 0 if not NaN-type

        This will be used to locate nearest neighbour fill values during the Exact Euclidian
        Distance Transform. If ``invalid`` is not passed to ``fill_raster``, it will be created
        for the user.

    Parameters
    ----------
    data : MaskedArray
        A MaskedArray of data that may have invalid cells (i.e. entries of type NaN).

    invalid : ndarray, optional, default=None
        An ndarray with the same shape as ``data`` whose elements are 1 if its corresponding
        elements in ``data`` are of type ``NaN``, and 0 if its corresponding entries in ``data``
        are valid. An optional parameter - this will be created for the user if it isn't
        provided.

    Returns
    -------
    data : ndarray
        An updated ``data`` array where each invalid cell has been replaced with the value
        of its nearest valid neighbour.
    """
    masked_array = hasattr(data, "fill_value")
    mask_fill_value = None
    if masked_array:
        mask_fill_value = data.data == data.fill_value
        data = data.data.copy()
        data[mask_fill_value] = np.nan
    else:
        data = data.copy()

    if invalid is None:
        invalid = np.isnan(data)
        if masked_array:
            invalid += mask_fill_value
    ind = distance_transform_edt(invalid, return_distances=False, return_indices=True)
    assert ind is not None
    return data[tuple(ind)]


def _realign_grid(array, lons, lats):
    """A grid with longitudes beyond 180, such as 0 to 360, put on longitudes of -180 to 180
    if it is in one piece there, with its longitudes and latitudes in increasing order.

    * A global grid, evenly spaced all the way round, has its columns moved round. If one of
      them is at 180 the grid returned has it at both -180 and 180, as a gridline-registered
      global grid does. If none is (a pixel-registered grid, say) its columns are only moved:
      as evenly spaced as they were.
    * A regional grid is kept in one piece, or put in one piece if it is stored as the two
      ends of 0 to 360: it starts after the widest gap between its columns. Its longitudes
      start between -180 and 180. So 200 to 300 becomes -160 to -60, but one across the
      dateline (100 to 200) keeps its longitudes: from -180 to 180 it would be in two pieces,
      one at either end, and look like a global grid.
    """
    lons = np.asarray(lons, dtype=float)
    lats = np.asarray(lats)

    # There must not be any duplicate longitudes or duplicate latitudes.
    lon_differences = np.diff(lons)
    if np.any(lon_differences == 0):
        raise ValueError("Longitudes contain duplicate values.")
    lat_differences = np.diff(lats)
    if np.any(lat_differences == 0):
        raise ValueError("Latitudes contain duplicate values.")

    # Check if longitudes and latitudes are in increasing order. If not then sort them.
    if not np.all(lon_differences > 0):
        sort_indices = np.argsort(lons)
        array = array[:, sort_indices]
        lons = lons[sort_indices]
    if not np.all(lat_differences > 0):
        sort_indices = np.argsort(lats)
        array = array[sort_indices, :]
        lats = lats[sort_indices]

    if lons[-1] <= 180:
        return array, lons, lats

    # Without the first column repeated at the end (0 and 360), if it is.
    spacing = np.median(np.diff(lons)) if lons.size > 1 else 0.0
    rounding = _SAMPLING_ROUNDING * spacing
    columns = np.flatnonzero(lons < lons[0] + 360.0 - rounding)
    lons = lons[columns]
    # The gaps between columns, all the way round: the last is from the last to the first.
    gaps = np.diff(lons, append=lons[0] + 360.0)

    if lons.size == 1 or np.max(np.abs(gaps - spacing)) > _UNEVEN_SPACING * spacing:
        # Regional (or unevenly spaced): in one piece, from after its widest gap.
        widest = int(np.argmax(gaps))
        first = (widest + 1) % lons.size if gaps[widest] > 1.5 * spacing else 0
        columns = np.roll(columns, -first)
        lons = np.concatenate((lons[first:], lons[:first] + 360.0))
        if lons[0] >= 180.0 - rounding:
            lons = lons - 360.0
        return array[:, columns], lons, lats

    # Global: every longitude more than -180 and up to 180 (a hair either side of it is 180)...
    lons = lons - 360.0 * np.ceil((lons - 180.0 - rounding) / 360.0)
    order = np.argsort(lons)
    columns, lons = columns[order], lons[order]
    # ...and a column at 180 at -180 too.
    if lons[-1] >= 180.0 - rounding:
        columns = np.concatenate((columns[-1:], columns))
        lons = np.concatenate(([-180.0], lons[:-1], [180.0]))
    # (Indexing a masked array keeps its mask.)
    return array[:, columns], lons, lats


def _guess_data_variable_name(cdf: netCDF4.Dataset, x_name: str, y_name: str) -> Union[str, None]:  # type: ignore
    """best effort to find out the data variable name"""
    vars = cdf.variables.keys()
    for var in vars:
        dimensions = cdf.variables[var].dimensions
        if len(dimensions) != 2:  # only consider two-dimensional data
            continue
        else:
            if dimensions[0] == y_name and dimensions[1] == x_name:
                return var
    return None


def _is_a_common_name_for_longitude(name: str) -> bool:
    """Return True if the `name` parameter is a possible common name for longitude."""
    return name in ["lon", "lons", "longitude", "x", "east", "easting", "eastings"]


def _is_a_common_name_for_latitude(name: str) -> bool:
    """Return True if the `name` parameter is a possible common name for latitude."""
    return name in ["lat", "lats", "latitude", "y", "north", "northing", "northings"]


def _spaced_axis(start, stop, step):
    """Build an inclusive coordinate axis from `start` to `stop`, sampled every `step`.

    Equivalent to ``np.arange(start, stop + step, step)``, but with exact endpoints.
    Accumulated floating-point error in ``np.arange`` can push the final sample past
    `stop` — a 0.2-degree global latitude axis ends at 90.00000000000256, which trips
    the pole-clipping guard in `sample_grid`. Deriving the sample count and handing it
    to `np.linspace` keeps both endpoints exact.

    `step` must share the sign of ``stop - start``, so descending axes (as produced by
    an ``upper`` origin) are handled the same way as ascending ones. As with
    ``np.arange``, a mis-signed `step` yields an empty axis.
    """
    n = int(round((stop - start) / step)) + 1
    return np.linspace(start, stop, max(n, 0))


# How far from even, as a part of a cell, the coordinates of an evenly spaced grid may be.
# More than the rounding of 32-bit coordinates of even a very fine grid.
_UNEVEN_SPACING = 0.1
# And how far if it is only by rounding (to 32 bits, at 1 arc-minute). A few Gaussian latitudes
# are 0.005 from even.
_EVEN_BUT_FOR_ROUNDING = 2e-3


def _is_evenly_spaced(coords, tolerance=_UNEVEN_SPACING):
    """Whether the longitudes or latitudes of a grid are evenly spaced from first to last, as
    `sample_grid` and `write_netcdf_grid` take them to be: to `tolerance` of a cell."""
    coords = np.ma.getdata(coords).astype(float)
    if coords.size < 3:
        return True
    even, spacing = np.linspace(coords[0], coords[-1], coords.size, retstep=True)
    return bool(np.max(np.abs(coords - even)) <= tolerance * abs(spacing))


def _spans_globe(lons, lats):
    """Whether a grid with these longitudes and latitudes (in either order) spans the globe:
    360 degrees of longitude (its first and last columns the same meridian, or no more than a
    cell apart across it), and latitudes to less than a cell from both poles, where no further
    row would fit. So a gridline-registered or a pixel-registered global grid, or one with
    Gaussian latitudes."""
    if len(lons) < 2 or len(lats) < 2:
        return False
    lon_range, lat_range = (abs(float(x[-1]) - float(x[0])) for x in (lons, lats))
    lon_spacing, lat_spacing = lon_range / (len(lons) - 1), lat_range / (len(lats) - 1)
    to_a_pole = (1.0 - _SAMPLING_ROUNDING) * lat_spacing
    return bool(
        360.0 - lon_range <= (1.0 + _SAMPLING_ROUNDING) * lon_spacing
        and np.min(lats) < -90.0 + to_a_pole
        and np.max(lats) > 90.0 - to_a_pole
    )


def _resampled_axis(coords, span, spacing=None, size=None, exact_spacing=False):
    """The longitudes or latitudes to resample a grid at, given those it has (`coords`, evenly
    spaced, in either order): every `spacing` degrees, or `size` of them, from its first.

    They go to its last, so the spacing may differ a little from `spacing`; or, if
    `exact_spacing`, to about its last.

    `span` is that of the whole globe: 360 or 180. The cells of a global pixel-registered
    grid span it, and its first and last coordinates do not (-179.5 to 179.5), so those
    returned are the centres of new cells that span it (-179.75 to 179.75). Nodes from its
    first to its last coordinate would leave out a strip at the dateline, and at the poles,
    wider than the new spacing: it would not be global.
    """
    first, last = float(coords[0]), float(coords[-1])
    if len(coords) == 1:
        return np.array([first])  # there is nothing to go to
    old_spacing = (last - first) / (len(coords) - 1)  # negative if they decrease
    direction = 1.0 if old_spacing >= 0 else -1.0
    rounding = _SAMPLING_ROUNDING * abs(old_spacing)
    if abs(abs(last - first + old_spacing) - span) > rounding:
        if size is None:
            if not exact_spacing:
                return _spaced_axis(first, last, direction * spacing)
            size = int(round(abs(last - first) / spacing)) + 1
            return first + direction * spacing * np.arange(size, dtype=float)
        return np.linspace(first, last, size)

    # The cells either side of its coordinates span the globe.
    if size is None:
        # (At an exact spacing, no fewer than span it: else there is a gap of over a cell.)
        cells = span / spacing
        size = max(int(np.ceil(cells - 1e-6) if exact_spacing else round(cells)), 1)
    if not exact_spacing:
        spacing = span / size
    edge = first - 0.5 * old_spacing
    if abs(edge - 90.0 * round(edge / 90.0)) <= rounding:
        # Those of a pixel-registered grid: the first starts at a pole, or -180 or 0.
        first = edge + 0.5 * direction * spacing
    # (Otherwise, longitudes of -180 to 179: from the first, and with none repeated.)
    return first + direction * spacing * np.arange(size, dtype=float)


def _even_coordinates(points, coords, period=None):
    """Longitudes or latitudes of `points` where a grid whose own are `coords` would have them
    if it were evenly spaced from its first to its last: so that a grid that is not (one with
    Gaussian latitudes, say) can be sampled as if it were.

    With `period` (360, for longitude), points are looked for among `coords` that many degrees
    either way. Points beyond the first and last of `coords` are left as they are.
    """
    if _is_evenly_spaced(coords, _EVEN_BUT_FOR_ROUNDING):
        return points
    coords = np.asarray(coords, dtype=float)
    even = np.linspace(coords[0], coords[-1], coords.size)
    if coords[0] > coords[-1]:
        coords, even = coords[::-1], even[::-1]
    points = np.asarray(points, dtype=float)
    within = points
    if period is not None:
        within = coords[0] + np.mod(points - coords[0], period)
    return np.where(
        (within >= coords[0]) & (within <= coords[-1]),
        np.interp(within, coords, even),
        points,
    )


def _find_extent_from_data(
    data, origin
) -> Union[Tuple[float, float, float, float], None]:
    """Try to find the extent from data. Return None if data doesn't contain coordinates.
    As of 2025-12-10, only support xarray.DataArray."""
    extent = None
    lons = None
    lats = None
    try:
        for name in data.coords:
            if not lats and _is_a_common_name_for_latitude(name):
                lats = data.coords[name]
            elif not lons and _is_a_common_name_for_longitude(name):
                lons = data.coords[name]
        if lons is not None and lats is not None:
            extent = (
                float(lons.min()),
                float(lons.max()),
                float(lats.min()),
                float(lats.max()),
            )
    except Exception as ex:
        logger.debug(ex)
        return None

    return _adjust_extent_for_origin(extent, origin)


def _find_label(keys, labels):
    for label in labels:
        if label in keys:
            return label
    return None


def _with_capitalised_and_upper_case(labels):
    return (
        labels
        + [label.capitalize() for label in labels]
        + [label.upper() for label in labels]
    )


# The names a netCDF grid's coordinate variables go by.
_LONGITUDE_LABELS = _with_capitalised_and_upper_case(
    ["lon", "lons", "longitude", "x", "east", "easting", "eastings"]
)
_LATITUDE_LABELS = _with_capitalised_and_upper_case(
    ["lat", "lats", "latitude", "y", "north", "northing", "northings"]
)
# And the names of its data variable.
_Z_LABELS = _with_capitalised_and_upper_case(
    ["z", "data", "values", "Band1", "__xarray_dataarray_variable__"]
)


def _is_missing_value(data, attributes):
    """Which of floating-point `data` is a missing value, given the attributes that a netCDF
    file has for it: ``missing_value`` and ``_FillValue``.

    Those that are exactly one of them have mostly been found already, by netCDF4 or xarray.
    This is for those that are not: 32-bit values of a 64-bit one, and those that GPlately 2.0
    wrote with lossy compression. It gave files a ``missing_value`` only, so netCDF rounded it
    with the data. (It leaves the cells that are the ``_FillValue`` as they are.)

    By default, GPlately 2.0 gave them a missing value of NaN, and netCDF stored those as zeros:
    ``np.nan`` as -0.0 (and as 0.0 a NaN with a sign, which arithmetic can make). So in such a file:

    - All zeros are missing if zero is outside the range that it says the data has.
    - Otherwise those with a minus sign are. (Real data can have them, but rarely does.)
    - None are if the highest value is -0.0, as in an age grid multiplied by -1: that gives a
      minus sign to its zeros, and to its NaN. Which are which can't be told.

    Nothing more is taken as missing, or real data goes too: depths of more than 9000 m are
    within 10% of -9999. But no data is near a value as large as netCDF's default, 9.97e36.
    """

    def number(name):
        try:
            value = float(attributes[name])
        except (KeyError, TypeError, ValueError):
            return None
        return value if np.isfinite(value) else None

    is_missing = np.zeros(np.shape(data), dtype=bool)
    if "scale_factor" in attributes or "add_offset" in attributes:
        return is_missing  # they are of the packed data, not of this
    missing_values = [number("_FillValue")]
    if number("missing_value") != number("_FillValue"):
        missing_values.append(number("missing_value"))
        if number("missing_value") is not None:
            missing_values += _rounded_by_netcdf(
                number("missing_value"), np.asarray(data).dtype, attributes
            )
    if _is_nan(attributes.get("missing_value")) and any(
        name.startswith("_QuantizeGranularBitRound") for name in attributes
    ):
        lowest, highest = -np.inf, np.inf
        if np.size(attributes.get("actual_range")) == 2:
            lowest, highest = np.asarray(attributes["actual_range"], dtype=float)
        is_zero = np.ma.filled(np.equal(data, 0.0), False)
        if lowest > 0.0 or highest < 0.0:
            is_missing |= is_zero
        elif not (highest == 0.0 and np.signbit(highest)):
            is_missing |= is_zero & np.signbit(np.ma.getdata(data))
    for value in missing_values:
        if value is not None:
            tolerance = 0.1 if abs(value) > 1e30 else 1e-6
            is_missing |= np.ma.filled(
                np.isclose(data, value, rtol=tolerance, atol=0.0), False
            )
    return is_missing


def _is_nan(value):
    return isinstance(value, (float, np.floating)) and bool(np.isnan(value))


def _rounded_by_netcdf(value, dtype, attributes):
    """What a number is stored as in a variable of a netCDF file with these attributes, if they
    say that netCDF rounded its data (lossy compression): a list, empty if they do not.
    """
    prefix, suffix = "_Quantize", "NumberOfSignificantDigits"
    for name, digits in attributes.items():
        if name.startswith(prefix) and name.endswith(suffix):
            try:
                # (In memory: nothing is written to disk.)
                with netCDF4.Dataset("rounded.nc", "w", diskless=True) as cdf:
                    cdf.createDimension("value", 2)  # some modes alternate between two
                    variable = cdf.createVariable(
                        "rounded",
                        dtype,
                        ("value",),
                        significant_digits=int(digits),
                        quantize_mode=name[len(prefix) : -len(suffix)],
                    )
                    variable[:] = [value, value]
                    return np.unique(np.ma.getdata(variable[:])).tolist()
            except Exception as error:
                # (Not of 7 digits in 32 bits: netCDF 4.9 rounded to those, but later ones can't.)
                if _is_rounded_by_netcdf(dtype, digits):
                    logger.warning(
                        f"Could not find what netCDF rounded the missing value {value} to: {error}"
                    )
    return []


def _netcdf_coordinate_names(cdf, x_dimension_name="", y_dimension_name=""):
    """The names of the longitude and latitude variables of an open netCDF grid: those given,
    or else the first of the common names it has."""
    keys = cdf.variables.keys()
    key_lon = x_dimension_name or _find_label(keys, _LONGITUDE_LABELS)
    key_lat = y_dimension_name or _find_label(keys, _LATITUDE_LABELS)
    if key_lon is None or key_lat is None:
        raise ValueError(
            f"Cannot find x,y or lon/lat coordinates in netcdf. The dimensions in the file are {cdf.dimensions.keys()}"
        )
    return key_lon, key_lat


def read_netcdf_grid(
    filename,
    return_grids: bool = False,
    realign: bool = False,
    resample=None,
    resize=None,
    x_dimension_name: str = "",
    y_dimension_name: str = "",
    data_variable_name: str = "",
) -> Union[Tuple[np.ndarray, np.ndarray, np.ndarray], np.ndarray]:
    """Read grid data from a NetCDF (.nc) file.

    Parameters
    ----------
    filename : str
        Full path to the ``netCDF`` raster file.
    return_grids : bool, optional, default=False
        If set to ``True``, returns lon, lat arrays associated with the grid data.
    realign : bool, optional, default=False
        If set to ``True``, a grid with longitudes beyond 180 degrees is realigned to longitudes
        between -180 and 180, and the grid is returned with its longitudes and latitudes in
        increasing order (so the south first):

        * A global grid's columns are moved round, without changing their spacing. If it has
          a column at 180 degrees (0 to 360 degrees, gridline-registered) that column is at
          both -180 and 180; if not (0.5 to 359.5, pixel-registered) the grid has the same
          columns as before (-179.5 to 179.5).
        * A regional grid beyond 180 degrees (200 to 300) is moved as it is (-160 to -60),
          and one across Greenwich (0 to 50, and 310 to 359) is put in one piece (-50 to 50).
        * A regional grid across the dateline (100 to 200) keeps its longitudes, since it
          would be in two pieces between -180 and 180.
    resample : tuple, optional, default=None
        If provided as ``resample = (spacingX, spacingY)``, the grid data will be resampled with these x and y resolutions.
        A global pixel-registered grid (-179.5 to 179.5) is resampled to another (-179.75 to 179.75).
        Longitudes that wrap at the dateline (170, 180, -170) are unwrapped first (170, 180, 190), and
        a region stored as two ends (0 to 50, and 310 to 360) is put in one piece (-50 to 50).
    resize : tuple, optional, default=None
        If provided as ``resize = (resX, resY)``, the grid data will be resized to the number of columns (resX) and rows (resY).
        Its longitudes are put in one piece first, as they are for ``resample``.
    x_dimension_name : str, optional, default=""
        If the grid file uses the comman names, such as ``x``, ``lon``, ``lons`` or ``longitude``,
        you need not to provide this parameter. Otherwise, you need to tell us what the x dimension name is.
    y_dimension_name : str, optional, default=""
        If the grid file uses the comman names, such as ``y``, ``lat``, ``lats`` or ``latitude``,
        you need not to provide this parameter. Otherwise, you need to tell us what the y dimension name is.
    data_variable_name : str, optional, default=""
        GPlately will try its best to guess the data variable name.
        However, it would be much better if you tell us what the data variable name is.
        Otherwise, GPlately's guess may/may not be correct.

    Returns
    -------
    grid_z : `MaskedArray`_
        A `MaskedArray`_ object containing the grid data.
        Missing values of floating-point data are NaN, as well as masked where the file has
        a fill value for them: ``np.asarray(grid_z)`` has NaN there (not the file's fill
        value), and so has ``grid_z.filled()``. (A grid that is resampled or resized is a
        plain array, with NaN for them.)
    lon, lat : `MaskedArray`_
        When ``return_grids`` is ``True``, return two additional arrays containing the longitudes and latitudes of the grid data.

        They are those in the file, unless ``realign`` or ``resample`` or ``resize`` changes them.
        So take the grid's extent from them (``lon[0], lon[-1], lat[0], lat[-1]``), rather
        than assume it is -180 to 180 with the south first. :func:`gplately.grids.sample_grid`
        needs no realigning: given that extent, it finds a point whichever way its longitude is
        written (190 or -170).

    .. _MaskedArray: https://numpy.org/doc/stable/reference/maskedarray.generic.html
    """

    with netCDF4.Dataset(filename, "r") as cdf:
        keys = cdf.variables.keys()

        # find the names of variables
        if data_variable_name:
            key_z = data_variable_name
        else:
            key_z = _find_label(keys, _Z_LABELS)
        key_lon, key_lat = _netcdf_coordinate_names(
            cdf, x_dimension_name, y_dimension_name
        )

        if key_z is None:
            key_z = _guess_data_variable_name(cdf, key_lon, key_lat)

        if key_z is None:
            raise ValueError(
                f"Cannot find z data in netcdf. The variables in the file are {cdf.variables.keys()}"
            )

        # extract data from cdf variables
        if len(cdf[key_z].dimensions) != 2:
            raise Exception(
                "The data in the netcdf file is not two-dimensional. This function can only handle two-dimensional data. "
                f"The dimensions of {key_z!r} in the file are {cdf[key_z].dimensions}."
            )
        cdf_grid = cdf[key_z][:]
        cdf_lon = cdf[key_lon][:]
        cdf_lat = cdf[key_lat][:]
        lon_dimensions, lat_dimensions = (
            cdf[name].dimensions for name in (key_lon, key_lat)
        )
        if (
            cdf[key_z].dimensions == (*lon_dimensions, *lat_dimensions)
            and lon_dimensions != lat_dimensions
        ):
            # Stored with a row for each longitude: the grid has a row for each latitude.
            cdf_grid = cdf_grid.T

        # fill missing values
        if np.issubdtype(cdf_grid.dtype, np.floating):
            attributes = {
                name: getattr(cdf[key_z], name) for name in cdf[key_z].ncattrs()
            }
            cdf_grid[_is_missing_value(cdf_grid, attributes)] = np.nan
            # A file's missing values come masked (the step above leaves them as they are:
            # its comparison is masked there too), with the file's fill value, such as -9999
            # or 9.97e36, still in the data under the mask: which is what np.asarray(), and
            # so most arithmetic, sees. They are made NaN there, and the mask is kept.
            if np.ma.isMaskedArray(cdf_grid):
                missing = np.ma.getmaskarray(cdf_grid)
                if missing.any():
                    np.ma.getdata(cdf_grid)[missing] = np.nan
                cdf_grid.fill_value = np.nan

        # convert to boolean array
        if np.issubdtype(cdf_grid.dtype, np.integer):
            unique_grid = np.unique(cdf_grid)
            if len(unique_grid) == 2:
                if (unique_grid == [0, 1]).all():
                    cdf_grid = cdf_grid.astype(bool)

    if realign:
        cdf_grid_z, cdf_lon, cdf_lat = _realign_grid(cdf_grid, cdf_lon, cdf_lat)
    else:
        cdf_grid_z = cdf_grid

    if resample is not None or resize is not None:
        cdf_lon = unwrap_longitudes(cdf_lon)
        columns, joined_lon = join_ends_of_region(cdf_lon)
        if columns is not None:
            # (Or there would be new columns in the gap between its two ends.)
            cdf_grid_z, cdf_lon = cdf_grid_z[:, columns], joined_lon
        for name, coords in (("longitudes", cdf_lon), ("latitudes", cdf_lat)):
            steps = np.diff(coords)
            if not (np.all(steps > 0) or np.all(steps < 0)):
                raise ValueError(
                    f"The {name} of a grid have to be in order for it to be resampled or resized."
                )

    def sample_nearest(lonq, latq):
        # At the nodes of the grid, evenly spaced or not.
        return sample_grid(
            _even_coordinates(lonq, cdf_lon, 360.0),
            _even_coordinates(latq, cdf_lat),
            cdf_grid_z,
            method="nearest",
            extent=(cdf_lon[0], cdf_lon[-1], cdf_lat[0], cdf_lat[-1]),
            return_indices=False,
        )

    # resample
    if resample is not None:
        spacingX, spacingY = resample

        # don't resample if already the same resolution
        dX = np.diff(cdf_lon).mean()
        dY = np.diff(cdf_lat).mean()

        if not (
            np.isclose(dX, spacingX)
            and np.isclose(dY, spacingY)
            and _is_evenly_spaced(cdf_lon)
            and _is_evenly_spaced(cdf_lat)
        ):
            lon_grid = _resampled_axis(np.sort(cdf_lon), 360.0, spacing=spacingX)
            lat_grid = _resampled_axis(np.sort(cdf_lat), 180.0, spacing=spacingY)
            cdf_grid_z = sample_nearest(*np.meshgrid(lon_grid, lat_grid))
            cdf_lon = lon_grid
            cdf_lat = lat_grid

    # resize
    if resize is not None:
        resX, resY = resize

        # don't resize if already the same shape
        if resX != cdf_grid_z.shape[1] or resY != cdf_grid_z.shape[0]:  # type: ignore
            lon_grid = _resampled_axis(cdf_lon, 360.0, size=resX)
            lat_grid = _resampled_axis(cdf_lat, 180.0, size=resY)
            cdf_grid_z = sample_nearest(*np.meshgrid(lon_grid, lat_grid))
            cdf_lon = lon_grid
            cdf_lat = lat_grid

    # Fix grids with 9e36 as the fill value for nan.
    # cdf_grid_z.fill_value = float('nan')
    # cdf_grid_z.data[cdf_grid_z.data > 1e36] = cdf_grid_z.fill_value

    if return_grids:
        return cdf_grid_z, cdf_lon, cdf_lat
    else:
        return cdf_grid_z


def write_netcdf_grid(
    filename,
    grid,
    extent: Union[tuple, str] = "global",
    significant_digits=None,
    fill_value: Union[str, float, bool, None] = None,
    metadata: Union[dict, None] = None,
    title: Union[str, None] = None,
    *,
    lons=None,
    lats=None,
):
    """Write geological data contained in a ``grid`` to a netCDF4 grid with a specified ``filename``.

    Notes
    -----
    The written netCDF4 grid has the same latitudinal and longitudinal (row and column) dimensions as ``grid``.
    It has three variables:

    * Latitudes of ``grid`` data
    * Longitudes of ``grid`` data
    * The data stored in ``grid``

    The latitudes and longitudes are those given by ``lons`` and ``lats``. Without them, they are evenly
    spaced over ``extent``, which is global by default: `extent=[-180,180,-90,90]`.

    Parameters
    ----------
    filename : str
        The full path (including a filename and the ".nc" extension) to save the created netCDF4 ``grid`` to.

    grid : array-like
        An ndarray grid containing data to be written into a `netCDF` (.nc) file. Note: Rows correspond to
        the data's latitudes, while the columns correspond to the data's longitudes.

    extent : list, default=[-180,180,-90,90]
        Four elements that specify the longitudes of the first and last columns of ``grid``, and the
        latitudes of its first and last rows: [min lon, max lon, min lat, max lat], or with the latitudes
        the other way round for a grid stored north first. The others are evenly spaced between them.
        If neither this nor ``lons`` and ``lats`` are supplied, the full global extent
        `[-180, 180, -90, 90]` is assumed. Not used if ``lons`` and ``lats`` are supplied.

    significant_digits : int, optional
        Optionally applies lossy data compression up to a specified number of significant digits.
        This significantly reduces file size, but make sure the required precision is preserved in the
        saved netcdf file. It has no effect on a grid of integers, or if it is more than the digits
        that the grid has: 6 for 32-bit floating-point, and 15 for 64-bit.

    fill_value : scalar or False or None, default=None
        Value used to fill in missing data.

        With ``significant_digits``, NaN elements of a floating-point ``grid`` are written as the fill value,
        since `netCDF` would otherwise write them as zeros. If the fill value is NaN, the default one is used.

        If ``False`` is specified then no fill value is used, and you must ensure that data was written to *all* elements of ``grid``.
        And any NaN elements will be written as the raw bit pattern for NaN (rather than automatically converted to a fill value).

        If ``None`` is specified then a default fill value is used, as follows:

        * If ``significant_digits`` is NOT specified (or is more than the grid data type has) and the grid data type is
          floating-point then the default is `np.nan`.
          This essentially means that `np.nan` is only used (as the default) when *losslessly* compressing *floating-point* data.
          This is because *lossy* compression with a NaN fill value appears to *not* always mask out NaN regions.
        * In all other cases the default is determined by `netCDF` based on the grid type.
          For example, the default for floating-point types is 9.969209968386869e+36 (see `netCDF4.default_fillvals`) and
          the default for *signed* integers is the largest negative value supported by the integer type (for *unsigned* its largest value).
          In this case, please ensure the default is outside the range of your valid grid data, otherwise specify a custom fill value.

        ...and to query the default value associated with ``None`` you can call :func:`default_netcdf_fill_value`.

    metadata : dict, default=None
        Optional metadata to store as global netCDF attributes.

    title : str, default=None
        Title to store as the global ``title`` netCDF attribute. If ``None``,
        defaults to ``"Grid produced by gplately <version>"``.

    lons, lats : array-like, optional
        The longitude of each column and the latitude of each row, such as
        :func:`gplately.read_netcdf_grid` returns. Supply both or neither: they are used instead
        of ``extent``, and need not be evenly spaced (Gaussian latitudes, say).

    Returns
    -------
    A netCDF grid will be saved to the path specified in ``filename``.
    """
    from gplately import __version__ as _version

    if isinstance(extent, str) and extent.lower() == "global":
        extent = (-180, 180, -90, 90)
    else:
        extent = tuple(extent)
        assert len(extent) == 4, "specify the [min lon, max lon, min lat, max lat]"

    nrows, ncols = np.shape(grid)

    if (lons is None) != (lats is None):
        raise ValueError("Specify both `lons` and `lats`, or neither.")
    if lons is not None:
        lon_grid, lat_grid = (
            np.ma.getdata(coords).astype(float) for coords in (lons, lats)
        )
        if lon_grid.shape != (ncols,) or lat_grid.shape != (nrows,):
            raise ValueError(
                f"`lons` and `lats` have shapes {lon_grid.shape} and {lat_grid.shape}, "
                f"but the grid has {ncols} columns and {nrows} rows."
            )
        extent = (lon_grid[0], lon_grid[-1], lat_grid[0], lat_grid[-1])
    else:
        lon_grid = np.linspace(extent[0], extent[1], ncols)
        lat_grid = np.linspace(extent[2], extent[3], nrows)

    data_kwds = {"compression": "zlib", "complevel": 6}

    def _compute_coordinate_bounds(coords):
        coords = np.asarray(coords, dtype=float)
        if coords.size == 1:
            edges = np.array([coords[0] - 0.5, coords[0] + 0.5], dtype=float)
        else:
            edges = np.empty(coords.size + 1, dtype=float)
            mids = 0.5 * (coords[:-1] + coords[1:])
            edges[1:-1] = mids
            edges[0] = coords[0] - (mids[0] - coords[0])
            edges[-1] = coords[-1] + (coords[-1] - mids[-1])
        return np.column_stack((edges[:-1], edges[1:]))

    with netCDF4.Dataset(filename, "w", driver=None) as cdf:
        if title is None:
            cdf.title = "Grid produced by gplately " + str(_version)
        else:
            cdf.title = str(title)
        if metadata:
            for key, value in metadata.items():
                if value is None:
                    continue
                attr_name = str(key).strip()
                if not attr_name:
                    continue
                if isinstance(value, np.generic):
                    value = value.item()
                elif isinstance(value, tuple):
                    value = list(value)
                elif isinstance(value, (list, dict, str, int, float, bool)):
                    pass
                else:
                    value = str(value)
                cdf.setncattr(attr_name, value)

        # ACDD-style geospatial discovery metadata derived from extent.
        lon_min = float(min(extent[0], extent[1]))
        lon_max = float(max(extent[0], extent[1]))
        lat_min = float(min(extent[2], extent[3]))
        lat_max = float(max(extent[2], extent[3]))
        cdf.geospatial_lon_min = lon_min
        cdf.geospatial_lon_max = lon_max
        cdf.geospatial_lat_min = lat_min
        cdf.geospatial_lat_max = lat_max
        cdf.geospatial_bounds = (
            f"POLYGON (({lon_min} {lat_min}, {lon_max} {lat_min}, "
            f"{lon_max} {lat_max}, {lon_min} {lat_max}, {lon_min} {lat_min}))"
        )

        cdf.createDimension("lon", lon_grid.size)
        cdf.createDimension("lat", lat_grid.size)
        cdf.createDimension("bnds", 2)
        cdf_lon = cdf.createVariable("lon", lon_grid.dtype, ("lon",), **data_kwds)
        cdf_lat = cdf.createVariable("lat", lat_grid.dtype, ("lat",), **data_kwds)
        cdf_lon[:] = lon_grid
        cdf_lat[:] = lat_grid

        cdf_lon.units = "degrees_east"
        cdf_lon.standard_name = "lon"
        cdf_lon.bounds = "lon_bnds"
        cdf_lon.actual_range = [lon_grid[0], lon_grid[-1]]

        cdf_lat.units = "degrees_north"
        cdf_lat.standard_name = "lat"
        cdf_lat.bounds = "lat_bnds"
        cdf_lat.actual_range = [lat_grid[0], lat_grid[-1]]

        # create container variable for CRS: lon/lat WGS84 datum
        crso = cdf.createVariable("crs", "i4")
        crso.long_name = "Lon/Lat Coords in WGS84"
        crso.grid_mapping_name = "latitude_longitude"
        crso.longitude_of_prime_meridian = 0.0
        crso.semi_major_axis = 6378137.0
        crso.inverse_flattening = 298.257223563
        crso.spatial_ref = """GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563,AUTHORITY["EPSG","7030"]],AUTHORITY["EPSG","6326"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.01745329251994328,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4326"]]"""

        # add more keyword arguments for quantizing data
        is_lossy = _is_rounded_by_netcdf(grid.dtype, significant_digits)
        if is_lossy:
            data_kwds["significant_digits"] = int(significant_digits)
            data_kwds["quantize_mode"] = "GranularBitRound"

        # The fill value can be False, but not True.
        if isinstance(fill_value, bool):
            if fill_value:
                raise ValueError(
                    "'fill_value' cannot be True; it should be False, None or a number"
                )

        if grid.dtype is np.dtype(bool):
            # Boolean arrays need to be converted to integers since
            # there's no such thing as a mask on a boolean array.
            grid = grid.astype("i1")
            fill_value = False  # no pre-filling

        if fill_value is None:
            # The fill value was not specified, so we'll set it to the default.
            fill_value = default_netcdf_fill_value(grid, significant_digits)
            if fill_value is None:
                raise ValueError(
                    "Grid type does not have a default fill value (according to netCDF4)"
                )

        if is_lossy:
            # netCDF does not keep NaN when it rounds data (it comes back as zero, and so do
            # infinities), only the fill value: so NaN is written as that, which cannot be NaN
            # either.
            if not isinstance(fill_value, bool) and np.isnan(fill_value):
                fill_value = default_netcdf_fill_value(grid, significant_digits)
            if isinstance(grid, np.ma.MaskedArray) and not isinstance(fill_value, bool):
                grid = grid.filled(fill_value)
            no_number = ~np.isfinite(np.ma.getdata(grid))
            if no_number.any():
                if isinstance(fill_value, bool):
                    raise ValueError(
                        "A grid with NaN or infinite values cannot be written with `significant_digits` "
                        "and no fill value: netCDF would write them as zeros."
                    )
                grid = np.where(
                    no_number, np.asarray(fill_value, dtype=grid.dtype), grid
                )

        # Set the fill value keyword argument.
        #
        # If this is None then netCDF4 will pre-fill using its default fill value (for the grid type).
        # If this is False then netCDF4 will not pre-fill. Note that True is not really a valid value (it behaves as the value 1).
        # Otherwise netCDF4 will pre-fill using the specified value.
        #
        # Note: It seems better to set the 'fill_value' keyword argument (when creating z variable)
        #       rather than set the 'missing_value' attribute (on the z variable after creating it).
        #       This translates to setting the '_FillValue' attribute instead of the 'missing_value' attribute.
        #       And this appears to work better when compressing/quantizing (eg, with 'significant_digits').
        data_kwds["fill_value"] = fill_value

        cdf_data = cdf.createVariable("z", grid.dtype, ("lat", "lon"), **data_kwds)

        # Ensure min and max z values are properly registered. (Fill value False is none, so all
        # values are expected to be valid. NaN is no value, whatever the fill value.)
        valid = np.ma.compressed(grid)
        if not isinstance(fill_value, bool):
            valid = valid[valid != fill_value]
        if np.issubdtype(valid.dtype, np.floating):
            valid = valid[~np.isnan(valid)]
        if valid.size > 0:
            cdf_data.actual_range = [np.min(valid), np.max(valid)]
        else:
            cdf_data.actual_range = [np.nan, np.nan]

        cdf_data.standard_name = "z"

        # cdf_data.add_offset = 0.0
        cdf_data.grid_mapping = "crs"
        # cdf_data.set_auto_maskandscale(False)

        #
        # NOTE: Create the lon/lat bounds variables AFTER creating the z variable so that 'gmt grdinfo' reports correctly.
        #
        #       Otherwise it reports, for example, (x_min, x_max) = (0, 1) and (y_min, y_max) = (179.9, -179.9) instead of
        #       (x_min, x_max) = (-180, 180) and (y_min, y_max) = (-90, 90) for a grid with 0.2 degree resolution.
        #       Apparently GMT scans variables based on the order they were written to the binary file structure, so if
        #       'z' is created before 'lon_bnds' then GMT processes 'z' first. And since 'lon_bnds' is a 2D variable
        #       with a column dimension of 2, we don't want GMT to get confused and try to read it as a grid plane.
        #
        cdf_lon_bnds = cdf.createVariable("lon_bnds", "f8", ("lon", "bnds"))
        cdf_lon_bnds[:, :] = _compute_coordinate_bounds(lon_grid)
        #
        cdf_lat_bnds = cdf.createVariable("lat_bnds", "f8", ("lat", "bnds"))
        cdf_lat_bnds[:, :] = _compute_coordinate_bounds(lat_grid)

        # write data
        cdf_data[:, :] = grid


def _is_rounded_by_netcdf(dtype, significant_digits):
    """Whether netCDF rounds data of this type that is written with ``significant_digits``.

    It only does so for floating-point data: integers keep all of their digits. And it is an error
    to ask for more than there are, so such data is written as it is."""
    return (
        bool(significant_digits)
        and np.issubdtype(dtype, np.floating)
        and int(significant_digits) <= np.finfo(dtype).precision
    )


def default_netcdf_fill_value(grid, significant_digits=None):
    """Return the default fill value that would be used when calling ``write_netcdf_grid`` with ``fill_value=None``.

    Notes
    -----
    This is useful when you need to set some values in ``grid`` to a fill value (eg, masking out continents from a seafloor age grid)
    before writing out the grid with ``write_netcdf_grid``.

    If ``significant_digits`` is NOT specified (ie, None), or is more than the grid data type has (6 for 32-bit, 15 for 64-bit),
    and the grid data type is floating-point then the default is `np.nan`.
    This essentially means that `np.nan` is only used (as the default) when *losslessly* compressing *floating-point* data.
    This is because *lossy* compression with a NaN fill value appears to *not* always mask out NaN regions.

    In all other cases the default is determined by `netCDF` based on the grid type.
    For example, the default for floating-point types is 9.969209968386869e+36 (see `netCDF4.default_fillvals`).
    In this case, please ensure the default is outside the range of your valid grid data, otherwise you should specify
    a custom fill value when calling ``write_netcdf_grid``.

    Parameters
    ----------
    grid : ndarray
        The grid that the default fill value will be used for (when writing the grid data to a `netCDF` file).

    significant_digits : int, optional
        Whether lossy data compression will be applied when writing the grid data to a `netCDF` file.
        This should be the same value that you will pass to ``write_netcdf_grid``.

    Returns
    -------
    The default fill value, or None if the grid type does not have a default value (according to netCDF4).
    """
    # If we're NOT using *lossy* compression and the grid type is floating-point
    # then set the fill value to np.nan.
    if np.issubdtype(grid.dtype, np.floating) and not _is_rounded_by_netcdf(
        grid.dtype, significant_digits
    ):
        return np.nan

    # When using *lossy* compression, we can't seem to use NaN as a fill value
    # because reading the resultant grid does not seem to mask out the NaN regions.
    # It was reported in https://github.com/GPlates/gplately/pull/125
    # that 2 significant digits was enough to preserve NaN masks, but
    # it doesn't seem to work for me (using netCDF4 1.7.2 on Windows).
    # Even 7 significant digits doesn't work.
    #
    # Instead we just use the default '_FillValue' provided by netCDF4.
    # These default values differ depending on the grid type, and can be accessed with 'netCDF4.default_fillvals'.
    # For example, the default for floating-point types is 9.969209968386869e+36.
    #
    # Note: This will return None if netCDF4 does not have a default fill value for the grid type.
    return netCDF4.default_fillvals.get(
        grid.dtype.str.lstrip("<>=|")  # Remove endianness/alignment prefixes
    )


@overload
def sample_grid(
    lon,
    lat,
    grid,
    method: str = "linear",
    extent: Union[tuple, str] = "global",
    origin=None,
    return_indices: Literal[False] = False,
    *,
    nearest_where_nan: bool = False,
) -> np.ndarray: ...
@overload
def sample_grid(
    lon,
    lat,
    grid,
    method: str = "linear",
    extent: Union[tuple, str] = "global",
    origin=None,
    *,
    return_indices: Literal[True],
    nearest_where_nan: bool = False,
) -> Tuple[np.ndarray, Tuple[np.ndarray, np.ndarray]]: ...
def sample_grid(
    lon,
    lat,
    grid,
    method="linear",
    extent: Union[tuple, str] = "global",
    origin=None,
    return_indices=False,
    *,
    nearest_where_nan=False,
):
    """Sample point data with given `lon` and `lat` coordinates onto a `grid`
    using spline interpolation.

    The grid's nodes are evenly spaced from the first to the last coordinate of `extent`,
    whichever way round they are stored. Whether it wraps round the globe is read from that:

    * A grid that spans 360 degrees of longitude wraps in longitude, so a point is found
      whatever its longitude (190 as -170). That is a gridline-registered global grid, whose
      first and last columns are the same meridian (-180 and 180, or 0 and 360), or one
      without the repeated column (a pixel-registered one, say, whose first and last columns
      are a cell apart across that meridian, and are interpolated between).
    * Latitude never wraps: nothing is interpolated across a pole. A point between the last
      row and the pole takes the last row's value, if there is less than a cell between them
      (in a pixel-registered grid there is half a cell).
    * A grid that does not span the globe has no value outside it: a point more than half
      a cell beyond its first or last row or column is NaN (in longitude, after trying it 360
      degrees either way), and within that half cell takes the edge's value.

    Parameters
    ----------
    lon, lat : array_like
        The longitudes and latitudes of the points to interpolate onto the
        gridded data. Must be broadcastable to a common shape.
    grid : Raster or array_like
        An array whose elements define a grid. The number of rows corresponds
        to the number of point latitudes, while the number of columns
        corresponds to the number of point longitudes.
    method : str or int; default: 'linear'
        The order of spline interpolation. Must be an integer in the range
        0-5. 'nearest', 'linear', and 'cubic' are aliases for 0, 1, and 3,
        respectively.
    extent : str or 4-tuple, default: 'global'
        4-tuple to specify (min_lon, max_lon, min_lat, max_lat) extents
        of the raster: the coordinates of its first and last columns and rows (for a
        pixel-registered grid, of their centres). If no extents are supplied, full global
        extent [-180,180,-90,90] is assumed (equivalent to `extent='global'`).
        For array data with an upper-left origin, make sure `min_lat` is
        greater than `max_lat`, or specify `origin` parameter.
    origin : {'lower', 'upper'}, optional
        When `data` is an array, use this parameter to specify the origin
        (upper left or lower left) of the data (overriding `extent`).
    return_indices : bool, default=False
        Whether to return the row and column indices of the nearest grid
        points.
    nearest_where_nan : bool, default=False
        Where interpolating gives NaN because a neighbouring node is NaN (or masked), take
        the value of the nearest node instead, so that a point has a value wherever its
        nearest node does. Interpolation otherwise loses a band of points around every
        area of the grid with no data: half a cell wide and more, and even points at the
        grid's own nodes, where rounding in their coordinates can bring a neighbouring
        node into the interpolation.

    Returns
    -------
    numpy.ndarray
        The values interpolated at the input points, of the grid's data type (rounded to the
        nearest integer, if that is of integers). NaN at a point
        outside a grid that does not span the globe: if the grid's data type has no NaN
        (integers, say), the values are then floating-point numbers.
    indices : 2-tuple of numpy.ndarray
        The i- and j-indices of the nearest grid points to the input
        points, only present if `return_indices=True`.

    Raises
    ------
    ValueError
        If an invalid `method` is provided.
    RuntimeWarning
        If `lat` contains any invalid values outside of the interval
        [-90, 90]. Invalid values will be clipped to this interval.

    Notes
    -----
    If `return_indices` is set to `True`, the nearest array indices
    are returned as a tuple of arrays, in (i, j) or (lat, lon) format.

    An example output:

        # The first array holds the rows of the raster where point data spatially falls near.
        # The second array holds the columns of the raster where point data spatially falls near.
        sampled_indices = (array([1019, 1019, 1019, ..., 1086, 1086, 1087]), array([2237, 2237, 2237, ...,  983,  983,  983]))
    """
    order = {
        "nearest": 0,
        "linear": 1,
        "cubic": 3,
    }.get(method, method)
    if order not in {0, 1, 2, 3, 4, 5}:
        raise ValueError(f"Invalid `method` parameter: {method}")

    lons = lats = None
    try:
        extent, data = grid.extent, grid.data
        lons, lats = grid.lons, grid.lats
    except AttributeError:
        extent = _parse_extent(extent, origin)
        grid = _check_grid(_with_nan_where_masked(grid))
    else:
        grid = np.asarray(_with_nan_where_masked(data))

    # Do not wrap from North to South Pole (or vice versa)
    if np.any(np.abs(lat) > 90.0):
        warnings.warn(
            "Invalid values encountered in lat; clipping to [-90, 90]",
            RuntimeWarning,
        )
        lat = np.clip(lat, -90.0, 90.0)

    lon, lat = np.broadcast_arrays(
        np.asarray(lon, dtype=float), np.asarray(lat, dtype=float)
    )
    if lons is not None:
        # A Raster has all of its coordinates, which need not be evenly spaced.
        lon, lat = _even_coordinates(lon, lons, 360.0), _even_coordinates(lat, lats)
    interpolated, indices, outside = _sample_evenly_spaced_grid(
        lon, lat, grid, extent, order, nearest_where_nan
    )
    if outside.any():
        if not np.issubdtype(grid.dtype, np.floating):
            # No NaN in the grid's data type: the same values as floating-point numbers, so
            # that the points outside the grid are told from those inside.
            interpolated = interpolated.astype(float)
        interpolated[outside] = np.nan
    if return_indices:
        return interpolated, indices
    return interpolated


def _with_nan_where_masked(grid):
    """A plain array of a masked one, with NaN where it is masked: of its own data type, unless
    that has no NaN and something is masked. (Any other grid as it is.)"""
    if not np.ma.isMaskedArray(grid):
        return grid
    if not np.ma.getmaskarray(grid).any():
        return np.ma.getdata(grid)
    if not np.issubdtype(grid.dtype, np.floating):
        grid = grid.astype(float)
    return grid.filled(np.nan)


def _sample_evenly_spaced_grid(lon, lat, grid, extent, order, nearest_where_nan=False):
    """`sample_grid` for a plain array and points of one shape, its latitudes within the
    poles, with interpolation of spline `order`.

    Returns ``(values, indices, outside)``: the values, of the grid's data type; the row and
    column of the node nearest each point (flattened); and whether each point is outside the
    grid, where its value means nothing.
    """
    num_rows, num_columns = np.shape(grid)[:2]
    point_i, point_j, outside, wrap, pad = _grid_sampling_coordinates(
        lon, lat, extent, num_rows, num_columns, order
    )
    point_coords = np.vstack((np.ravel(point_i), np.ravel(point_j) + pad))

    def sample(layer, coords, order):
        # The columns wrap by being repeated either side (map_coordinates has one mode for
        # both axes, and its wrapping modes would wrap the rows round the poles too); the
        # rows, and the columns of a grid that does not wrap, end at their edges.
        return map_coordinates(
            _with_wrapped_columns(layer, wrap, pad),
            coords,
            order=order,
            mode="nearest",
            prefilter=order > 1,
        )

    def sample_layers(coords, order):
        if np.ndim(grid) == 2:
            return sample(np.asarray(grid, dtype="float"), coords, order)
        # (The layers of an image as they are: map_coordinates rounds to their data type.)
        return np.stack(
            [sample(grid[..., k], coords, order) for k in range(np.shape(grid)[2])],
            axis=-1,
        )

    interpolated = sample_layers(point_coords, order)
    if nearest_where_nan and order > 0:
        # Among the nodes interpolated between was one with no value: the nearest node's.
        no_value = np.isnan(interpolated)
        if np.ndim(grid) == 3:
            no_value = no_value.any(axis=-1)
        if no_value.any():
            interpolated[no_value] = sample_layers(point_coords[:, no_value], 0)

    interpolated = np.reshape(interpolated, np.shape(lon) + np.shape(grid)[2:])
    if np.issubdtype(grid.dtype, np.integer):
        # To the nearest integer: converting only would cut 104.99999 off to 104. (And a
        # spline can go beyond the integers its data type has.)
        limits = np.iinfo(grid.dtype)
        interpolated = np.clip(np.rint(interpolated), limits.min, limits.max)
    interpolated = interpolated.astype(grid.dtype)
    # (Of a grid that wraps without a repeated column, the column after the last is the
    # first.)
    indices = (
        np.rint(np.ravel(point_i)).astype(np.int_),
        np.rint(np.ravel(point_j)).astype(np.int_) % num_columns,
    )
    return interpolated, indices, outside


# Two columns are the same meridian, or a point is on a column, to within this much of a
# cell. Far more than the rounding of 64-bit coordinates, because a grid's coordinates are
# often stored as 32-bit numbers: 179.95 and 89.95 are then out by 3e-5 of a 0.1 degree
# cell, and by more of a finer one.
_SAMPLING_ROUNDING = 1e-2
# How far beyond the first or last row or column of a grid a point may be and still be
# within it: half a cell (as the edge of a pixel-registered grid's cells is), and that much
# for rounding.
_SAMPLING_SLACK = 0.5 + _SAMPLING_ROUNDING


def _grid_sampling_coordinates(lon, lat, extent, num_rows, num_columns, order):
    """Where to sample a grid of `num_rows` by `num_columns` nodes, evenly spaced over
    `extent`, for the points at `lon` and `lat` (arrays of one shape): for `sample_grid`.

    Returns ``(point_i, point_j, outside, wrap, pad)``: the row and column coordinates of
    each point, in nodes, within the grid (wrapped round in longitude, or brought to the
    edge it is within half a cell of); whether each point is outside the grid, and so has no
    value; and how the columns wrap, with how many columns must be repeated either side to
    interpolate across the wrap (see `_with_wrapped_columns`): ``"closed"`` (the first and
    last columns are the same meridian), ``"open"`` (they are a cell apart across it, or
    less) or None (the grid does not span 360 degrees of longitude).

    Rows never wrap. In coordinates of nodes, the way round a grid is stored (north or south
    first, west or east first) makes no difference.
    """
    # Degrees, signed. (A single column or row is a degree wide.)
    column_spacing = (
        (extent[1] - extent[0]) / (num_columns - 1) if num_columns > 1 else 1.0
    )
    row_spacing = (extent[3] - extent[2]) / (num_rows - 1) if num_rows > 1 else 1.0
    point_i = (lat - extent[2]) / row_spacing
    point_j = (lon - extent[0]) / column_spacing
    last_row, last_column = num_rows - 1, num_columns - 1

    # A point with no longitude or latitude (NaN) is nowhere: outside. (Sampled as it is,
    # the nearest node to it would be the first.)
    nowhere = ~(np.isfinite(point_i) & np.isfinite(point_j))
    if nowhere.any():
        point_i = np.where(nowhere, 0.0, point_i)
        point_j = np.where(nowhere, 0.0, point_j)
    # Beyond the first and last rows a point is within the grid up to half a cell from them,
    # or as far as the pole if no further row would fit before it.
    first_pole, last_pole = (-90.0, 90.0) if row_spacing > 0 else (90.0, -90.0)
    first_slack, last_slack = (
        (
            to_pole + _SAMPLING_ROUNDING
            if _SAMPLING_SLACK < to_pole < 1.0 - _SAMPLING_ROUNDING
            else _SAMPLING_SLACK
        )
        for to_pole in (
            (extent[2] - first_pole) / row_spacing,
            (last_pole - extent[3]) / row_spacing,
        )
    )
    outside = nowhere | (point_i < -first_slack) | (point_i > last_row + last_slack)
    point_i = np.clip(point_i, 0.0, last_row)

    # A point that rounding has put a hair before the first column or past the last is on it.
    point_j = np.where((point_j < 0) & (point_j >= -_SAMPLING_ROUNDING), 0.0, point_j)
    point_j = np.where(
        (point_j > last_column) & (point_j <= last_column + _SAMPLING_ROUNDING),
        last_column,
        point_j,
    )
    # The others not within the columns are brought to within 360 degrees after the first:
    # within them, or in the gap between the last column and the first one again.
    columns_in_360_degrees = 360.0 / abs(column_spacing)
    not_within = (point_j < 0) | (point_j > last_column)
    if not_within.any():
        point_j = np.where(not_within, np.mod(point_j, columns_in_360_degrees), point_j)
    gap = columns_in_360_degrees - last_column
    in_gap = point_j > last_column

    if gap <= _SAMPLING_ROUNDING:
        # The first and last columns are the same meridian (or the grid goes further round
        # than that): no gap to speak of.
        wrap = "closed"
        point_j = np.where(in_gap, last_column, point_j)
    elif gap <= 1.0 + _SAMPLING_ROUNDING:
        # No further apart across that meridian than columns are: interpolated between,
        # with the first column repeated after the last, a column on.
        wrap = "open"
        point_j = np.where(in_gap, last_column + (point_j - last_column) / gap, point_j)
    else:
        # The grid does not go all the way round: a point in the gap is outside it, unless
        # within half a cell of the column on either side.
        wrap = None
        past_last_column = point_j - last_column
        before_first_column = columns_in_360_degrees - point_j
        outside = outside | (
            in_gap
            & (past_last_column > _SAMPLING_SLACK)
            & (before_first_column > _SAMPLING_SLACK)
        )
        point_j = np.where(
            in_gap,
            np.where(past_last_column <= before_first_column, last_column, 0.0),
            point_j,
        )

    # Columns to repeat either side, so that interpolating near the first and last columns
    # of a grid that wraps sees the columns round the other side: none for the nearest node
    # or between two nodes (but the one after the last, of a grid without a repeated
    # column), and for a spline enough for it to be the spline of the wrapped grid there.
    if wrap is None or (order <= 1 and wrap == "closed"):
        pad = 0
    elif order <= 1:
        pad = 1
    else:
        pad = min(8 * order, num_columns - 1)
    return point_i, point_j, outside, wrap, pad


def _with_wrapped_columns(grid, wrap, pad):
    """`grid` (2-D) with `pad` of its columns repeated on either side, as they wrap round the
    globe: see `_grid_sampling_coordinates`."""
    if not pad:
        return grid
    if wrap == "closed":
        # The last column is the first again: the columns before it come before the first.
        return np.concatenate(
            (grid[:, -1 - pad : -1], grid, grid[:, 1 : 1 + pad]), axis=1
        )
    return np.concatenate((grid[:, -pad:], grid, grid[:, :pad]), axis=1)


def _check_age_grid_is_global(age_grid_filename, grid_lon=None, grid_lat=None):
    """Raise ValueError unless the seafloor-age grid in `age_grid_filename` spans the globe.

    The paleobathymetry workflow works on the whole globe: Step 2's ocean points and the
    grids of every step are global, and so are pyBacktrack's in Step 5. A regional age grid
    is refused, rather than given a meaning outside its region.

    Global is what `_spans_globe` says. And it must be evenly spaced: a regional grid across
    the dateline can be stored as two pieces at either end of -180 to 180.

    `grid_lon` and `grid_lat` are its coordinates, if it has been read; otherwise they are
    read from the file (without its data).
    """
    if grid_lon is None or grid_lat is None:
        grid_lon, grid_lat = _netcdf_grid_coordinates(age_grid_filename)
    grid_lon = np.ma.getdata(grid_lon).astype(float)
    grid_lat = np.ma.getdata(grid_lat).astype(float)
    is_global = (
        _spans_globe(grid_lon, grid_lat)
        and _is_evenly_spaced(grid_lon)
        and _is_evenly_spaced(grid_lat)
    )
    if not is_global:
        raise ValueError(
            f"The age grid {os.fspath(age_grid_filename)!r} is not global: it has "
            f"{grid_lon.size} longitudes from {grid_lon[0]:g} to {grid_lon[-1]:g} and "
            f"{grid_lat.size} latitudes from {grid_lat[0]:g} to {grid_lat[-1]:g}. The "
            "paleobathymetry workflow needs age grids that span the globe, evenly spaced: "
            "360 degrees of longitude, and latitudes to less than a cell from both poles "
            "(its own grids are global, and so are pyBacktrack's)."
        )


def _netcdf_grid_coordinates(filename):
    """The longitudes and latitudes of a netCDF grid as the file has them (not realigned),
    without reading its data."""
    with netCDF4.Dataset(filename, "r") as cdf:
        key_lon, key_lat = _netcdf_coordinate_names(cdf)
        return cdf[key_lon][:], cdf[key_lat][:]


def _check_present_day_age_grid_is_global(age_grid_filename):
    """`_check_age_grid_is_global`, for Step 5's present-day age grid, if its coordinates
    can be read here.

    GPlately does not read that grid: pyBacktrack does, through GMT, which reads grids that
    netCDF4 does not (and names such as ``age.nc?z``). One that cannot be read here, or is
    not there, is left for pyBacktrack to report.
    """
    try:
        grid_lon, grid_lat = _netcdf_grid_coordinates(age_grid_filename)
    except (OSError, ValueError, KeyError, IndexError):
        return
    _check_age_grid_is_global(age_grid_filename, grid_lon, grid_lat)


def _sample_age_grid_file(age_grid_filename, lon, lat, nearest_only=False):
    """The ages of the seafloor-age grid in `age_grid_filename`, which must be global, at
    points.

    Linearly, and where that gives no age because a neighbouring node has none, at the
    nearest node (`sample_grid`'s ``nearest_where_nan``). Linear interpolation alone loses
    the ocean points beside the continents (wherever the age grid has no age, submerged
    continental crust included) -- even at the age grid's own nodes, where rounding in the
    points' coordinates can bring a neighbouring node into the interpolation (about 0.8% of
    the ocean at 0.1 degrees). With the nearest node there, a point has an age wherever its
    nearest node does: the ocean that Step 2's filter writes distances for, so Steps 1, 3
    and 4 cover the same points. With `nearest_only`, every point takes its nearest node's
    age (or none): the age grid's ocean, as Step 2's filter needs it.

    Raises
    ------
    ValueError
        If the age grid is not global (see `_check_age_grid_is_global`).
    """
    age_grid, grid_lon, grid_lat = read_netcdf_grid(
        age_grid_filename, return_grids=True
    )
    _check_age_grid_is_global(age_grid_filename, grid_lon, grid_lat)
    return sample_grid(
        lon,
        lat,
        age_grid,
        method="nearest" if nearest_only else "linear",
        # First/last coordinates, not min/max: a descending latitude axis must keep its
        # sign, since that is how sample_grid() knows the row order of the grid.
        extent=(
            float(grid_lon[0]),
            float(grid_lon[-1]),
            float(grid_lat[0]),
            float(grid_lat[-1]),
        ),
        nearest_where_nan=True,
    )


def reconstruct_grid(
    grid,
    partitioning_features,
    rotation_model,
    to_time,
    from_time=0.0,
    extent: Union[tuple, str] = "global",
    origin=None,
    fill_value=None,
    threads=1,
    anchor_plate_id=None,
    x_dimension_name: str = "",
    y_dimension_name: str = "",
    data_variable_name: str = "",
):
    """Reconstruct a gridded dataset to a given reconstruction time.

    .. note::

        Use :meth:`Raster.reconstruct` whenever is possible. This :func:`reconstruct_grid` is better to be private.

    Parameters
    ----------
    grid : array_like, or str
        The grid to be reconstructed. If ``grid`` is a filename, it will be loaded using :meth:`read_netcdf_grid`.
    partitioning_features : valid argument to pygplates.FeaturesFunctionArgument
        Features used to partition the ``grid`` by plate ID, usually a static
        polygons file. The ``partitioning_features`` may be a single
        ``pygplates.Feature`` object, a ``pygplates.FeatureCollection``, a filename (:class:`str`), or a (potentially
        nested) sequence of any combination of the above types.
    rotation_model : valid argument to pygplates.RotationModel
        The rotation model used to reconstruct the ``grid``.
        The ``rotation_model`` may be a ``pygplates.RotationModel`` object, a rotation ``pygplates.FeatureCollection``, a rotation filename
        (:class:`str`), a rotation ``pygplates.Feature``, a sequence of
        rotation features, or a (potentially nested) sequence of any combination of the above types.
    to_time : float
        Time to which ``grid`` will be reconstructed.
    from_time : float, default=0.0
        Time from which to reconstruct the ``grid``.
    extent : tuple or str, default="global"
        Extent of the ``grid``. Valid arguments are a tuple of the form (xmin, xmax, ymin, ymax), or the string "global",
        equivalent to (-180.0, 180.0, -90.0, 90.0). If ``grid`` is a filename, and this is "global", it is
        the extent of the grid in the file (and ``origin`` is not used).
    origin : {"upper", "lower"}, optional
        Origin of the ``grid`` - either lower-left or upper-left. By default, determined from `extent`.
    fill_value : float, int, or tuple, optional, default=None
        The value to be used for regions outside of ``partitioning_features``
        at ``to_time``. If not provided, this value will be determined based on the input.
    threads : int, default=1
        Number of threads to use for certain computationally heavy routines.
    anchor_plate_id : int, optional, default=None
        ID of the anchored plate. By default, use the default anchor plate ID of ``rotation_model``
        if it's a ``pygplates.RotationModel`` (otherwise zero).
    x_dimension_name : str, optional, default=""
        If the grid file uses comman names, such as "x", "lon", "lons" or "longitude", you need not set this parameter.
        Otherwise, you need to tell us what the x dimension name is.
    y_dimension_name : str, optional, default=""
        If the grid file uses comman names, such as "y", "lat", "lats" or "latitude", you need not set this parameter.
        Otherwise, you need to tell us what the y dimension name is.
    data_variable_name : str, optional, default=""
        The program will try its best to determine the data variable name.
        However, it would be better if you could tell us what the data variable name is.
        Otherwise, the program will guess. The result may/may not be correct.

    Returns
    -------
    numpy.ndarray
        The reconstructed grid. Areas for which no plate ID could be
        determined from ``partitioning_features`` will be filled with ``fill_value``.


    .. note::

        For two-dimensional grids, ``fill_value`` should be a single
        number. The default value will be ``np.nan`` for float or
        complex types, the minimum value for integer types, and the
        maximum value for unsigned types.
        For RGB image grids, ``fill_value`` should be a 3-tuple RGB
        colour code or a matplotlib colour name. The default value
        will be black (0.0, 0.0, 0.0).
        For RGBA image grids, ``fill_value`` should be a 4-tuple RGBA
        colour code or a matplotlib colour name. The default fill
        value will be transparent black (0.0, 0.0, 0.0, 0.0).
    """
    # first, try and see if the `grid` is a file path.
    if isinstance(grid, (str, bytes, os.PathLike)) and os.path.isfile(grid):
        grid, file_lons, file_lats = read_netcdf_grid(
            grid,
            return_grids=True,
            x_dimension_name=x_dimension_name,
            y_dimension_name=y_dimension_name,
            data_variable_name=data_variable_name,
        )
        grid = np.array(grid)
        if isinstance(extent, str):
            # Not given: the file's own, whichever way round its rows are.
            extent = (file_lons[0], file_lons[-1], file_lats[0], file_lats[-1])
            origin = None

    if math.isclose(to_time, from_time):
        warnings.warn(
            "Reconstruction time is the same as the original time; returning input grid unchanged",
            UserWarning,
        )
        return grid
    assert rotation_model is not None, "`rotation_model` cannot be None."

    # Convert grid data to numpy array. This will make a copy of the input grid.
    grid = np.array(grid)

    extent = _parse_extent(extent, origin)
    dtype = grid.dtype

    # Determine number of threads to use
    if isinstance(threads, str):
        if threads.lower() in {"all", "max"}:
            threads = cpu_count()
        else:
            raise ValueError(f"Invalid `threads` value: {threads}")
    threads = min([int(threads), cpu_count()])
    threads = max([threads, 1])

    grid = grid.squeeze()
    grid = _check_grid(grid)

    # Determine fill_value
    if fill_value is None:
        if grid.ndim == 2:
            if dtype.kind == "i":
                fill_value = np.iinfo(dtype).min
            elif dtype.kind == "u":
                fill_value = np.iinfo(dtype).max
            else:  # dtype.kind in ("f", "c")
                fill_value = np.nan
        else:  # grid.ndim == 3
            if dtype.kind in ("i", "u"):
                fill_value = tuple([0] * grid.shape[2])
            else:  # dtype.kind == "f"
                fill_value = tuple([0.0] * grid.shape[2])
    if isinstance(fill_value, str):
        if grid.ndim == 2:
            raise TypeError(f"Invalid fill_value for 2D grid: {fill_value}")
        fill_value = np.array(matplotlib.colors.to_rgba(fill_value))
        if dtype.kind == "u":
            fill_value = (fill_value * 255.0).astype("u1")
            fill_value = np.clip(fill_value, 0, 255)
        fill_value = tuple(fill_value)[: grid.shape[2]]

    if (
        grid.ndim == 3
        and grid.shape[2] == 4
        and hasattr(fill_value, "__len__")
        and len(fill_value) == 3  # type: ignore
    ):  # give fill colour maximum alpha value if not specified
        fill_alpha = 255 if dtype.kind in ("i", "u") else 1.0
        fill_value = (*fill_value, fill_alpha)  # type: ignore
    if np.size(fill_value) != np.atleast_3d(grid).shape[-1]:
        raise ValueError(
            f"Shape mismatch: fill_value size: {np.size(fill_value)}, grid shape: {np.shape(grid)}"
        )

    xmin, xmax, ymin, ymax = extent
    ny, nx = grid.shape[:2]

    if isinstance(partitioning_features, _FeaturesFunctionArgument):
        partitioning_features = _FeatureCollection(partitioning_features.get_features())
    elif not isinstance(partitioning_features, _FeatureCollection):
        partitioning_features = _FeatureCollection(
            _FeaturesFunctionArgument(partitioning_features).get_features()
        )

    if not isinstance(rotation_model, _RotationModel):
        rotation_model = _RotationModel(rotation_model)

    lons = np.linspace(xmin, xmax, nx)
    lats = np.linspace(ymin, ymax, ny)
    m_lons, m_lats = np.meshgrid(lons, lats)

    valid_partitioning_features = [
        i
        for i in partitioning_features
        if i.is_valid_at_time(from_time) and i.is_valid_at_time(to_time)
    ]
    plate_ids = rasterise(
        features=valid_partitioning_features,
        rotation_model=rotation_model,
        key="plate_id",
        time=from_time,
        extent=extent,
        shape=grid.shape[:2],
        origin=origin,
        anchor_plate_id=anchor_plate_id,
    )
    output_plate_ids = rasterise(
        features=valid_partitioning_features,
        rotation_model=rotation_model,
        key="plate_id",
        time=to_time,
        extent=extent,
        shape=grid.shape[:2],
        origin=origin,
        anchor_plate_id=anchor_plate_id,
    )
    valid_output_mask = output_plate_ids != -1

    valid_mask = plate_ids != -1
    valid_m_lons = m_lons[valid_mask]
    valid_m_lats = m_lats[valid_mask]
    assert plate_ids is not None
    valid_plate_ids = plate_ids[valid_mask]
    if grid.ndim == 2:
        valid_data = grid[valid_mask]
    else:
        valid_data = np.empty(
            (grid.shape[2], np.sum(valid_mask)),
            dtype=dtype,
        )
        for k in range(grid.shape[2]):
            valid_data[k, :] = grid[..., k][valid_mask]

    if grid.ndim == 2:
        output_grid = np.full(grid.shape, fill_value)
    else:
        output_grid = np.empty(grid.shape, dtype=dtype)
        for k in range(grid.shape[2]):
            output_grid[..., k] = fill_value[k]  # type: ignore
    output_lons = m_lons[valid_output_mask]
    output_lats = m_lats[valid_output_mask]
    if not (valid_mask.any() and valid_output_mask.any()):
        return output_grid  # none of the grid is on a plate, before or after

    unique_plate_ids, inv = np.unique(valid_plate_ids, return_inverse=True)
    rotations_dict = {}
    for plate in unique_plate_ids:
        rot = rotation_model.get_rotation(
            to_time=float(to_time),
            from_time=float(from_time),
            moving_plate_id=int(plate),
            anchor_plate_id=anchor_plate_id,  # if None then uses default anchor plate of 'rotation_model'
        )
        if not isinstance(rot, _FiniteRotation):
            raise ValueError(f"No rotation found for plate ID: {plate}")
        lat, lon, angle = rot.get_lat_lon_euler_pole_and_angle_degrees()
        angle = np.deg2rad(angle)
        vec = _lat_lon_to_vector(lat, lon, degrees=True)
        rotations_dict[plate] = vec * angle
    rotations_array = np.array([rotations_dict[x] for x in unique_plate_ids])[inv]
    combined_rotations = _Rotation.from_rotvec(rotations_array)

    point_vecs = _lat_lon_to_vector(
        np.ravel(valid_m_lats),
        np.ravel(valid_m_lons),
        degrees=True,
    )
    rotated_vecs = combined_rotations.apply(point_vecs)

    tree = _cKDTree(rotated_vecs)
    output_vecs = _lat_lon_to_vector(
        output_lats,
        output_lons,
        degrees=True,
    )
    output_vecs = np.atleast_2d(output_vecs)  # (even for one node)
    # Compatibility with older versions of SciPy:
    # 'n_jobs' argument was replaced with 'workers'
    try:
        _, indices = tree.query(output_vecs, k=1, workers=threads)
    except TypeError:
        _, indices = tree.query(output_vecs, k=1, n_jobs=threads)
    if not _spans_globe(lons, lats):
        # A regional grid has no value for a node that was outside it, before moving with the
        # plate the node is on. (It was given that of the nearest, however far away.)
        plates, parts = np.unique(
            output_plate_ids[valid_output_mask], return_inverse=True
        )
        previous_lons, previous_lats = rotate_points(
            output_lons,
            output_lats,
            np.ravel(parts),
            [
                rotation_model.get_rotation(
                    to_time=float(from_time),
                    moving_plate_id=int(plate),
                    from_time=float(to_time),
                    anchor_plate_id=anchor_plate_id,
                )
                for plate in plates
            ],
        )
        within = ~_grid_sampling_coordinates(
            previous_lons, previous_lats, extent, ny, nx, order=0
        )[2]
        valid_output_mask[valid_output_mask] = within
        indices = indices[within]

    if grid.ndim == 2:
        output_data = valid_data[indices]
        output_grid[valid_output_mask] = output_data
    else:
        for k in range(grid.shape[2]):
            output_data = valid_data[k, indices]
            output_grid[..., k][valid_output_mask] = output_data

    return output_grid


def rasterise(
    features,
    rotation_model=None,
    key: Union[str, float, int, list] = "plate_id",
    time=None,
    resx=1.0,
    resy=1.0,
    shape=None,
    extent: Union[tuple, str] = "global",
    origin=None,
    tessellate_degrees=0.1,
    anchor_plate_id=None,
):
    """Rasterise geometries or GPlates features at a given reconstruction time.

    This function is particularly useful for rasterising static polygons
    to extract a grid of plate IDs.

    Parameters
    ----------
    features : geometries or features
        `features` may be a single `pygplates.Feature`, a
        `pygplates.FeatureCollection`, a `str` filename,
        or a (potentially nested) sequence of any combination of the
        above types.
        Alternatively, `features` may also be a sequence of geometry types
        (`pygplates.GeometryOnSphere` or `pygplates.ReconstructionGeometry`).
        In this case, `rotation_model` and `time` will be ignored, and
        `key` must be an array_like of the same length as `features`.
    rotation_model : valid argument for pygplates.RotationModel, optional
        `rotation_model` may be a `pygplates.RotationModel`, a rotation
        feature collection (pygplates.FeatureCollection), a rotation filename
        (`str`), a rotation feature (`pygplates.Feature`), a sequence of
        rotation features, or a (potentially nested) sequence of any
        combination of the above types.
        Alternatively, if time not given, a rotation model is
        not usually required.
    key : str or array_like, default "plate_id"
        The value used to create the rasterised grid. May be any of
        the following values:
        - "plate_id"
        - "conjugate_plate_id"
        - "from_age"
        - "to_age"
        - "left_plate"
        - "right_plate"
        Alternatively, `key` may be a sequence of the same length as
        `features`.
    time : float, optional
        Reconstruction time at which to perform rasterisation. If given,
        `rotation_model` must also be specified.
    resx, resy : float, default 1.0
        Resolution (in degrees) of the rasterised grid.
    shape : tuple, optional
        If given, the output grid will have the specified shape,
        overriding `resx` and `resy`.
    extent : tuple or "global", default "global"
        Extent of the rasterised grid. Valid arguments are a tuple of
        the form (xmin, xmax, ymin, ymax), or the string "global",
        equivalent to (-180.0, 180.0, -90.0, 90.0).
    origin : {"upper", "lower"}, optional
        Origin (upper-left or lower-left) of the output array. By default,
        determined from `extent`.
    tessellate_degrees : float, default 0.1
        Densify pyGPlates geometries to this resolution before conversion.
        Can be disabled by specifying `tessellate_degrees=None`, but this
        may provide inaccurate results for low-resolution input geometries.

    Returns
    -------
    grid : numpy.ndarray
        The output array will have the shape specified in `shape`, if given.
        The origin of the array will be in the lower-left corner of
        the area specified in `extent`, unless `resx` or `resy` is negative.

    Raises
    ------
    ValueError
        If an invalid `key` value is passed.
    TypeError
        If `rotation_model` is not supplied and `time` is not `None`.

    Notes
    -----
    This function is used by gplately.grids.reconstruct_grids to rasterise
    static polygons in order to extract their plate IDs.
    """
    valid_keys = {
        "plate_id",
        "conjugate_plate_id",
        "from_age",
        "to_age",
        "left_plate",
        "right_plate",
    }
    if isinstance(key, str):
        key = key.lower()
        if key not in valid_keys:
            raise ValueError(
                "Invalid key: {}".format(key)
                + "\nkey must be one of {}".format(valid_keys)
            )

    extent = _parse_extent(extent, origin)
    minx, maxx, miny, maxy = extent

    if minx > maxx:
        resx = -1.0 * np.abs(resx)
    if miny > maxy:
        resy = -1.0 * np.abs(resy)

    if shape is not None:
        lons = np.linspace(minx, maxx, shape[1], endpoint=True)
        lats = np.linspace(miny, maxy, shape[0], endpoint=True)
    else:
        lons = _spaced_axis(minx, maxx, resx)
        lats = _spaced_axis(miny, maxy, resy)
    nx = lons.size
    ny = lats.size

    try:
        features = _FeaturesFunctionArgument(features).get_features()
        geometries = None
    except pygplates.ArgumentError:
        # Not features (eg, geometries, or reconstructed geometries). Caught by its class, not its
        # message: pyGPlates 1.1.0rc1 changed the message's first line, which this once checked.
        if isinstance(
            features,
            (
                pygplates.GeometryOnSphere,
                pygplates.LatLonPoint,
                pygplates.ReconstructionGeometry,
            ),
        ):
            features = [features]
        geometries = list(features)

    reconstructed = []
    if geometries is None:
        if rotation_model is None:
            if time is not None:
                raise TypeError(
                    "Rotation model must be provided if `time` is not `None`"
                )
            rotation_model = _RotationModel(_Feature())
            time = 0.0
        features = _FeaturesFunctionArgument(features).get_features()
        if time is None:
            time = 0.0
        time = float(time)

        pygplates.reconstruct(  # type: ignore
            features,
            rotation_model,
            reconstructed,
            time,
            anchor_plate_id=anchor_plate_id,
        )
        geometries = reconstructed

    if isinstance(key, str):
        values, fill_value, dtype = _get_rasterise_values(key, reconstructed)
    else:
        if isinstance(key, (int, float)):
            key = [key] * len(geometries)
        if len(key) != len(geometries):
            raise ValueError(
                f"Shape mismatch: len(key) = {len(key)}, len(geometries) = {len(geometries)}"
            )
        values = np.array(key)
        dtype = values.dtype
        if dtype.kind == "u":
            fill_value = np.iinfo(dtype).max
        elif dtype.kind == "i":
            fill_value = -1
        elif dtype.kind == "f":
            fill_value = np.nan
        else:
            raise TypeError("Unrecognised dtype for `key`: {}".format(dtype))

    return _rasterise_at_nodes(
        geometries, values, lons, lats, fill_value, dtype, tessellate_degrees
    )


def _get_rasterise_values(
    key,
    reconstructed,
):
    valid_keys = {
        "plate_id",
        "conjugate_plate_id",
        "from_age",
        "to_age",
        "left_plate",
        "right_plate",
    }
    if key == "plate_id":
        values = [i.get_feature().get_reconstruction_plate_id() for i in reconstructed]
        fill_value = -1
        dtype = np.int32
    elif key == "conjugate_plate_id":
        values = [i.get_feature().get_conjugate_plate_id() for i in reconstructed]
        fill_value = -1
        dtype = np.int32
    elif key == "from_age":
        values = [i.get_feature().get_valid_time()[0] for i in reconstructed]
        fill_value = np.nan
        dtype = np.float32
    elif key == "to_age":
        values = [i.get_feature().get_valid_time()[1] for i in reconstructed]
        fill_value = np.nan
        dtype = np.float32
    elif key == "left_plate":
        values = [i.get_feature().get_left_plate() for i in reconstructed]
        fill_value = -1
        dtype = np.int32
    elif key == "right_plate":
        values = [i.get_feature().get_right_plate() for i in reconstructed]
        fill_value = -1
        dtype = np.int32
    else:
        raise ValueError(
            "Invalid key: {}".format(key) + "\nkey must be one of {}".format(valid_keys)
        )
    return values, fill_value, dtype


def _rasterise_at_nodes(
    geometries, values, lons, lats, fill_value, dtype, tessellate_degrees=0.1
):
    """The value of the geometry (of pyGPlates) that each node of a grid is in, or
    `fill_value` if none: the last of `geometries`, if it is in more than one.

    The grid has a column at each of `lons` and a row at each of `lats`, in either order, and
    longitudes are on any range of up to 360 degrees.
    """
    lons, lats = np.asarray(lons, dtype=float), np.asarray(lats, dtype=float)
    if len(geometries) == 0:
        return np.full((lats.size, lons.size), fill_value, dtype=dtype)
    west, east, south, north = lons.min(), lons.max(), lats.min(), lats.max()

    def pixel_edges(first, last, size):
        # The outer edges of `size` pixels with their centres at the nodes, from the first
        # to the last. (Not edges at the first and last nodes, which moves the nodes near
        # them half a cell in.) A hair in from them, since geometries end at the poles, and
        # at the meridian they are cut at, and a pixel centred on an edge can be out.
        if size == 1:
            return first - 0.5, last + 0.5
        inwards = 1e-6
        spacing = (last - first - 2.0 * inwards) / (size - 1)
        return first + inwards - 0.5 * spacing, last - inwards + 0.5 * spacing

    # Cut at the meridian opposite the middle of the grid, and so not within it. (The middle
    # has to be from -180 to 180: beyond that, pyGPlates gives other longitudes.)
    middle = 0.5 * (west + east)
    turns = 360.0 * np.ceil((middle - 180.0) / 360.0)
    middle -= turns
    shapes = pygplates_to_shapely(
        list(geometries),
        central_meridian=middle,
        tessellate_degrees=tessellate_degrees,
    )

    def even(shape_lons):
        return _even_coordinates(np.asarray(shape_lons) + turns, lons) - turns

    if not (
        _is_evenly_spaced(lons, _EVEN_BUT_FOR_ROUNDING)
        and _is_evenly_spaced(lats, _EVEN_BUT_FOR_ROUNDING)
    ):
        # Move the geometries' points as the nodes would be to make them evenly spaced.
        def to_even_coordinates(x, y, z=None):
            return even(x), _even_coordinates(np.asarray(y), lats)

        shapes = [shapely_transform(to_even_coordinates, shape) for shape in shapes]

    def values_between(left, right, size):
        # At a row for each of `lats`, and `size` columns between two longitudes (of the shapes).
        bottom, top = pixel_edges(south, north, lats.size)
        in_reach = [
            (shape, value)
            for shape, value, (shape_west, _, shape_east, _) in zip(
                shapes, values, bounds
            )
            if shape_west <= right and shape_east >= left
        ]
        if len(in_reach) == 0:
            return np.full((lats.size, size), fill_value, dtype=dtype)
        grid = _rasterize(
            shapes=in_reach,
            out_shape=(lats.size, size),
            fill=fill_value,
            dtype=dtype,
            merge_alg=MergeAlg.replace,
            transform=_from_bounds(left, bottom, right, top, size, lats.size),
        )
        return np.flipud(grid) if lats[0] <= lats[-1] else grid  # (north first)

    bounds = [shape.bounds or (np.nan,) * 4 for shape in shapes]  # (none if empty)
    left, right = pixel_edges(west - turns, east - turns, lons.size)
    grid = values_between(left, right, lons.size)
    if lons[0] > lons[-1]:
        grid = np.fliplr(grid)

    # Polygons often end at the dateline, and all are cut opposite the middle of the grid. A node
    # there is in those on either side of it: so look on both, in a column just off it (as wide as
    # the others, for the lines and points that are in it).
    half_a_column = 0.5 * (right - left) / lons.size
    for meridian in {180.0, float(np.mod(middle - 180.0, 360.0))}:
        off_it = np.mod(lons - meridian + 180.0, 360.0) - 180.0
        columns = np.flatnonzero(np.abs(off_it) < 1e-6)
        if columns.size > 0:
            west_side, east_side = (
                values_between(lon - half_a_column, lon + half_a_column, 1)[:, 0]
                for lon in even(
                    np.mod(meridian + np.array([-1e-6, 1e-6]) - middle + 180.0, 360.0)
                    + middle
                    - 180.0
                )
            )
            empty = (
                np.isnan(west_side)
                if fill_value != fill_value
                else west_side == fill_value
            )
            grid[:, columns] = np.where(empty, east_side, west_side)[:, np.newaxis]
    return grid


rasterize = rasterise  # alias for American English spelling


def _lat_lon_to_vector(lat, lon, degrees=False):
    """Convert (lat, lon) coordinates (degrees or radians) to vectors on
    the unit sphere. Returns a vector of shape (3,) if `lat` and `lon` are
    single values, else an array of shape (N, 3) containing N (x, y, z)
    row vectors, where N is the size of `lat` and `lon`.
    """
    lon = np.atleast_1d(lon).flatten()
    lat = np.atleast_1d(lat).flatten()
    if degrees:
        lat = np.deg2rad(lat)
        lon = np.deg2rad(lon)

    x = np.cos(lat) * np.cos(lon)
    y = np.cos(lat) * np.sin(lon)
    z = np.sin(lat)

    size = x.size
    if size == 1:
        x = np.atleast_1d(np.squeeze(x))[0]
        y = np.atleast_1d(np.squeeze(y))[0]
        z = np.atleast_1d(np.squeeze(z))[0]
        return np.array((x, y, z))

    x = x.reshape((-1, 1))
    y = y.reshape((-1, 1))
    z = z.reshape((-1, 1))
    return np.hstack((x, y, z))


def _vector_to_lat_lon(
    x,
    y,
    z,
    degrees=False,
    return_array=False,
):
    """Convert one or more (x, y, z) vectors (on the unit sphere) to
    (lat, lon) coordinate pairs, in degrees or radians.
    """
    x = np.atleast_1d(x).flatten()
    y = np.atleast_1d(y).flatten()
    z = np.atleast_1d(z).flatten()

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        lat = np.arcsin(z)
        lon = np.arctan2(y, x)
        if degrees:
            lat = np.rad2deg(lat)
            lon = np.rad2deg(lon)

    if lat.size == 1 and not return_array:
        lat = np.atleast_1d(np.squeeze(lat))[0]
        lon = np.atleast_1d(np.squeeze(lon))[0]
        return (lat, lon)

    lat = lat.reshape((-1, 1))
    lon = lon.reshape((-1, 1))
    return lat, lon


def _check_grid_shape(data):
    """Check data is a 2D grid or a 3D RGB(A) image."""
    ndim = np.ndim(data)
    shape = np.shape(data)
    valid = True
    if ndim not in (2, 3):
        # ndim == 2: greyscale image/grid
        # ndim == 3: colour RGB(A) image
        valid = False
    if ndim == 3 and shape[2] not in (3, 4):
        # shape[2] == 3: colour image (RGB)
        # shape[2] == 4: colour image w/ transparency (RGBA)
        valid = False

    if not valid:
        raise ValueError("Invalid grid shape: {}".format(shape))


def _check_image_values(data):
    """Check values are within correct range for an RGB(A) image."""
    dtype = data.dtype
    if dtype.kind == "i":
        data = data.astype("u1")
        dtype = data.dtype
    min_value = np.nanmin(data)
    max_value = np.nanmax(data)
    if min_value < 0:
        raise ValueError("Invalid value for RGB(A) image: {}".format(min_value))
    if (dtype.kind == "f" and max_value > 1.0) or (
        dtype.kind == "u" and max_value > 255
    ):
        raise ValueError("Invalid value for RGB(A) image: {}".format(max_value))
    return data


def _check_grid(data):
    """Check grid shape and values make sense."""
    if not isinstance(data, np.ndarray):
        data = np.array(data)

    _check_grid_shape(data)
    if data.ndim == 3:
        # data is an RGB(A) image
        data = _check_image_values(data)
    return data


def _parse_extent(extent, origin) -> Tuple[float, float, float, float]:
    """Default values: extent='global', origin=None"""
    if hasattr(extent, "lower"):  # i.e. a string
        extent = extent.lower()

    if extent is None or extent == "global":
        extent = (-180.0, 180.0, -90.0, 90.0)
    elif len(extent) != 4:
        raise TypeError("`extent` must be a four-element tuple, 'global', or None")

    extent = tuple(float(i) for i in extent)
    return cast(
        Tuple[float, float, float, float], _adjust_extent_for_origin(extent, origin)
    )


def _adjust_extent_for_origin(
    extent, origin
) -> Union[Tuple[float, float, float, float], None]:
    """Adjust upper/lower bounds of extent according to origin."""
    if extent is None:
        return None

    if origin is None:
        return extent

    origin = str(origin).lower()
    if origin == "lower" and extent[2] > extent[3]:
        extent = (
            extent[0],
            extent[1],
            extent[3],
            extent[2],
        )
    if origin == "upper" and extent[2] < extent[3]:
        extent = (
            extent[0],
            extent[1],
            extent[3],
            extent[2],
        )

    return extent


# class TimeRaster(Raster):
#     """A class for the temporal manipulation of raster data. To be added soon!"""
#     def __init__(self, plate_reconstruction=None, filename=None, array=None, extent=None, resample=None):
#         raise NotImplementedError(
#             "This class has not been implemented; use `Raster` instead"
#         )
#         super(TimeRaster, self).__init__(plate_reconstruction)

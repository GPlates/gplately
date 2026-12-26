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

import copy
import functools
import logging
import math
import numbers
import os
from pathlib import Path
import warnings
from multiprocessing import cpu_count
from typing import List, Tuple, Union, cast, overload, Literal

import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
import xarray as xr
import pygplates
from pygplates import (
    RotationModel as _RotationModel,
    PolygonOnSphere as _PolygonOnSphere,
    FeatureCollection as _FeatureCollection,
    FiniteRotation as _FiniteRotation,
)
from cartopy.crs import PlateCarree as _PlateCarree
from cartopy.mpl.geoaxes import GeoAxes as _GeoAxes
from rasterio.features import rasterize as _rasterize
from rasterio.transform import from_bounds as _from_bounds
from shapely.geometry import box as _box
from shapely.prepared import prep as _prepared
from scipy.spatial import (
    cKDTree as _cKDTree,  # pyright: ignore[reportAttributeAccessIssue]
)
from scipy.ndimage import distance_transform_edt, maximum_filter

from .utils.longitude_convert import (
    _convert_longitude,
    join_ends_of_region,
    unwrap_longitudes,
    upwrap_antimeridian_wraparound,
)
from .geometry import pygplates_to_shapely
from .lib.exceptions import NegativeReconstructionTime
from .lib.enums import GridRegistration, LongitudeConvention, InterpMethod
from .lib.move_raster import (
    evenly_spaced_nodes,
    fitted,
    goes_all_the_way_round,
    in_or_near,
    nodes_within,
    rotate_points,
    spacing_of,
    widest_gap,
)

from .reconstruction import PlateReconstruction
from .utils.io_utils import (
    LATITUDE_NAMES,
    LONGITUDE_NAMES,
    load_data_array_from_netcdf,
    load_feature_collection,
)

logger = logging.getLogger("gplately")

# So many that it is worth working out more finely which of them could have a value.
_MANY_NODES = 4e6


__all__ = [
    "GridRegistration",
    "Raster",
]


def _image_extent_of_nodes(extent, shape, on_map=True):
    """The edges of the cells of a grid as an image, for ``imshow()``: half a cell out from its
    nodes, whose longitudes and latitudes go from first to last as `extent` has them. For a map
    of Cartopy, or else (if not `on_map`) at the longitudes given."""

    def edges(first, last, size):
        half_a_cell = 0.5 * (last - first) / (size - 1) if size > 1 else 0.5
        return float(first - half_a_cell), float(last + half_a_cell)

    west, east = edges(extent[0], extent[1], shape[1])
    if on_map:
        # Cartopy draws an image that starts at or after 180 at 180 degrees from where it is,
        # and leaves out the part of one that is before -180.
        if min(extent[:2]) >= 180.0:
            west, east = west - 360.0, east - 360.0
        elif min(extent[:2]) < -180.0 - 1e-6:
            west, east = west + 360.0, east + 360.0
    return (west, east, *edges(extent[2], extent[3], shape[0]))


def _centred_on_image(ax, transform, extent):
    """The projection and extent of an image to give a map of Cartopy: those that it has, or if it
    is of a region that goes past 180 degrees, those on a `PlateCarree` centred on it. Cartopy wraps
    each cell of it otherwise, which takes minutes for an image of many."""
    west, east = extent[:2]
    if (
        transform != _PlateCarree()
        or not -180.0 <= west < 180.0 < east
        # (That is drawn as it is.)
        or (ax.projection == transform and east <= 180.0 + transform.threshold)
    ):
        return transform, extent
    middle = 0.5 * (west + east)
    if ax.projection == _PlateCarree(central_longitude=middle):
        middle -= 1.0  # (or the map would zoom in on it)
    extent = (west - middle, east - middle, *extent[2:])
    return _PlateCarree(central_longitude=middle), extent


def _columns_from_180_west(lons):
    """The columns of a raster with these longitudes, and their longitudes, to draw it with on a map
    of Cartopy from 180 W to 180 E, if it goes all the way round: on 0 to 360, say. The first of
    them is at the end too, or the last at the start, if there is more of the map there. None and
    `lons` for a raster to draw as it is.

    Cartopy draws an image that is within the bounds of a map (to half a degree) as it is, if it is
    of the same projection. It resamples any other to 750 rows, which is slower, and coarser than
    many grids.
    """
    from .grids._grids import _is_evenly_spaced

    lons = np.asarray(lons, dtype=float)
    spacing = spacing_of(lons)
    rounding = 1e-2 * spacing
    # A cell reaches the edge of the map if its node is this far from Greenwich.
    limit = 180.0 - 0.5 * spacing - rounding
    is_from_180_west = (
        -180.0 - rounding <= np.min(lons) <= -limit
        and limit <= np.max(lons) <= 180.0 + rounding
    )
    if is_from_180_west or not goes_all_the_way_round(lons):
        return None, lons
    # From -180 up to 180, which is -180 again (as one a hair to the west of it is).
    signed_lons = np.mod(lons + 180.0 + rounding, 360.0) - 180.0 - rounding
    columns = np.argsort(signed_lons)
    signed_lons = signed_lons[columns]
    is_first = np.diff(signed_lons, prepend=-np.inf) > 2.0 * rounding
    columns, signed_lons = columns[is_first], signed_lons[is_first]
    more = int(signed_lons[0] > -limit), int(signed_lons[-1] < limit)
    columns, signed_lons = (
        np.pad(values, more, mode="wrap") for values in (columns, signed_lons)
    )
    signed_lons[: more[0]] -= 360.0
    signed_lons[len(signed_lons) - more[1] :] += 360.0
    if not _is_evenly_spaced(signed_lons):
        return None, lons  # an image is: at a spacing that does not divide 360, say
    return columns, signed_lons


def _check_order(coords, name):
    """That the longitudes or latitudes of a raster are in increasing or decreasing order."""
    steps = np.diff(coords)
    if not (np.all(steps > 0) or np.all(steps < 0)):
        raise ValueError(f"The {name} of a raster have to be in order.")


def _with_value(values, outside, value):
    """`values` with `value` where `outside`: as floating-point numbers, if `value` is NaN and
    they are of a type without one (integers, say)."""
    if not np.any(outside):
        return values
    if np.any(np.isnan(value)) and values.dtype.kind not in "fc":
        values = values.astype(float)
    else:
        values = values.copy()
    values[outside] = value
    return values


class Raster(object):
    """A class to represent a raster grid with time-dependent reconstruction capabilities."""

    def __init__(
        self,
        data=None,
        plate_reconstruction=None,
        extent: Union[str, tuple] = "global",
        realign: Union[bool, None] = None,
        resample=None,
        resize=None,
        time=0.0,
        origin=None,
        *,
        lons=None,
        lats=None,
        grid_registration=GridRegistration.Gridline,
        x_dimension_name: str = "",
        y_dimension_name: str = "",
        data_variable_name: str = "",
        **kwargs,
    ):
        """Create a :class:`Raster` object.

        Parameters
        ----------
        data : str or array-like or :class:`Raster`
            The raster data, either as a file path (:class:`str`) or array data or a ``Raster`` object.
            If a ``Raster`` object is specified then all other arguments are ignored except ``plate_reconstruction``
            which, if it is not ``None``, will override the plate reconstruction of the ``Raster`` object.
            The data parameter accepts `numpy.ndarray`, `xarray.DataArray` or or any object that can be converted to a `numpy.ndarray`.
            Use `xarray.DataArray` if you want to specify the longitudes and latitudes of the raster data. If you use `numpy.ndarray`, then you must specify the `extent` parameter to tell us the longitudes and latitudes of the raster data.
            The default value is ``None``, which is for backwards compatibility only. In the future, this parameter will be required and the default value will be removed.
        plate_reconstruction : PlateReconstruction
            A :class:`PlateReconstruction` object for raster reconstruction.
        extent : str or 4-tuple, default: 'global'
            4-tuple to specify (min_lon, max_lon, min_lat, max_lat) extents
            of the raster. If no extents are supplied, full global extent
            (-180, 180, -90, 90) is assumed (equivalent to ``extent='global'``).
            For array data with an upper-left origin, make sure ``min_lat`` is
            greater than ``max_lat``, or specify ``origin`` parameter.
            Warning: The coordinates embeded in the data or the ``lons`` and ``lats`` parameters will override ``extent``.
        realign : bool, optional
            Deprecated. If ``True``, longitudes beyond 180 are put between -180 and 180, with the south
            first. A raster can have any longitudes: use :meth:`to_longitude_signed_180` to change them.

        resample : 2-tuple, optional
            Optionally resample grid, pass spacing in X and Y direction as a
            2-tuple e.g. resample=(spacingX, spacingY).
        resize : 2-tuple, optional
            Optionally resample grid to X-columns, Y-rows as a
            2-tuple e.g. resample=(resX, resY).
        time : float, default: 0.0
            The geological time of the time-dependant raster data.
        origin : {'lower', 'upper'}, optional
            When ``data`` is a plain numpy array, use this parameter to specify the origin
            (upper left or lower left) of the data.
            Warning: The coordinates embeded in the data or the ``lons`` and ``lats`` parameters will override ``origin``.
        lons : array-like, optional
            1D array of longitude values. If not provided, will be inferred from the extent, origin and the shape of the data.
            Longitudes that wrap at the dateline (170, 180, -170) are unwrapped (170, 180, 190).
            A region stored as two ends (0 to 50, and 310 to 360) is put in one piece (-50 to 50). So the
            columns of the raster are not in the order of ``data`` then, and one that is there twice (360,
            which is 0 again) is left out: use the :attr:`data` and :attr:`lons` of the raster together.
        lats : array-like, optional
            1D array of latitude values. If not provided, will be inferred from the extent, origin and the shape of the data.
        grid_registration : {'gridline', 'pixel'}, optional, default: 'gridline'
            Specify whether the raster data is gridline-registered or pixel-registered.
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

        **kwargs
            Handle deprecated arguments such as ``PlateReconstruction_object``, ``filename``, and ``array``.
        """
        # initialise the attribute to None to avoid potential issues with the setter method
        self._plate_reconstruction = None
        # set the initial reconstruction time of the Raster. This will not reconstruct the raster data.
        # the initial reconstruction time is used to indicate the geological time of the provided raster data.
        # later, when the user calls the setter method of the `time` property, the raster data will be reconstructed to the new time.
        self._time = self._get_valid_reconstruction_time(time)
        self._grid_registration = grid_registration
        self._lon_name = x_dimension_name
        self._lat_name = y_dimension_name
        self._data_var_name = data_variable_name
        self._lons = None
        self._lats = None
        self._fill_value = None
        self._filename = None
        self._data_mask = None
        self._spatial_cKDTree = None
        self._spatial_cKDTree_values = None

        # deal with deprecated arguments, such as ``PlateReconstruction_object``, ``filename``, and ``array``
        # if, in some exceptional cases, the user has to use the deprecated arguments,
        # we will still allow them to do so only when the new `data` and `plate_reconstruction` parameters are not provided,
        # but we will raise warnings and errors as needed.
        # and this function will check for unexpected keyword arguments.
        if realign is not None:
            warnings.warn(
                "The `realign` argument of Raster is deprecated: rasters can have longitudes of -180 to 180, 0 to 360 or any others. Use Raster.to_longitude_signed_180() to change them.",
                DeprecationWarning,
                stacklevel=2,
            )
        data, plate_reconstruction = self._handle_deprecated_args(
            data, plate_reconstruction, kwargs
        )

        # If the "data" parameter is a "Raster" object, we do a copy from the other Raster object.
        # We also allow the user to override the plate reconstruction of the other Raster object by
        # providing a new plate reconstruction object.
        if isinstance(data, self.__class__):
            self._copy_from_other(data)
            if plate_reconstruction is not None:
                self.plate_reconstruction = plate_reconstruction
            return

        self.plate_reconstruction = plate_reconstruction
        assert (
            data is not None
        ), "`data` argument (or `filename` or `array`) is required."

        # Now we load the data. The data can be from the several sources:
        # - a path to a NetCDF file
        # - a numpy array object
        # - an xarray.DataArray object
        # - an xarray.Dataset object
        load_data_success = False
        if isinstance(data, (str, os.PathLike)):
            # (If this fails, its error says why.)
            self._load_data_from_file(filename=data)
            load_data_success = True

        if not load_data_success and isinstance(data, xr.Dataset):
            # if the "data" parameter is an xarray.Dataset object, we will try to get a DataArray by the data_variable_name
            # or the first data variable in the Dataset will be used.
            if isinstance(data, xr.Dataset):
                if data_variable_name and data_variable_name in data.data_vars:
                    data = data[data_variable_name]
                else:
                    first_var = next(iter(data.data_vars))
                    data = data[first_var]
                    logger.debug(
                        f"Raster.__init__(): Using the first data variable({first_var}) in the xarray.Dataset object as the raster data."
                    )
                # at this point, the data variable is now an xarray.DataArray object, and we will continue to load the data from the DataArray object.

        if not load_data_success and isinstance(data, xr.DataArray):
            logger.debug(
                "Raster.__init__(): Loading data from xarray.DataArray object."
            )
            # load self._data, self._lons, self._lats, self._extent from the input data if it is an xarray.DataArray object
            self._load_data_from_data_array(data.copy())
            load_data_success = True

        if np.ma.isMaskedArray(data):
            logger.debug("Raster.__init__(): Loading data from masked array.")
            # If the input data is a masked array, we will convert it to a regular numpy array and fill the masked values with np.nan
            # (So integers become floating-point numbers: they have no value for none.)
            self._data = np.ma.asarray(data, dtype=float).filled(np.nan)
            load_data_success = True

        if not load_data_success:
            logger.debug(
                "Raster.__init__(): Loading data from numpy array or other array-like object."
            )
            self._data = np.array(data)  # copy to avoid modifying original data

        self._validate_data()

        # if we cannot find reliable lons and lats from the input data, try the user provided `lons` and `lats`.
        if self._lons is None or self._lats is None:
            if (lons is None) != (lats is None):
                raise ValueError("Specify both `lons` and `lats`, or neither.")
            self._lons = lons
            self._lats = lats
        # if user did not provide lons and lats, we will generate them based on the extent and the shape of the data
        if self._lons is None or self._lats is None:
            self._lats, self._lons = self._get_lats_lons_from_extent_origin(
                extent, origin
            )
        # (Copies: the caller's own arrays, such as those of another raster, are left alone.)
        self._lons = unwrap_longitudes(self._lons)
        self._lats = np.array(self._lats).ravel()
        columns, joined_lons = join_ends_of_region(self._lons)
        if columns is not None and len(self._lons) == self._data.shape[1]:
            # (Or it would be taken to go all the way round, with a wide cell in it.)
            self._data, self._lons = self._data[:, columns], joined_lons
        if realign:
            from .grids._grids import _realign_grid

            self._data, self._lons, self._lats = _realign_grid(
                self._data, self._lons, self._lats
            )

        assert (
            self._lons is not None and self._lats is not None
        ), "Failed to determine the longitudes and latitudes of the raster data."
        _check_order(self._lons, "longitudes")
        _check_order(self._lats, "latitudes")

        assert (
            len(self._lons) == self._data.shape[1]
        ), "The length of the longitude array does not match the number of columns in the data array."
        assert (
            len(self._lats) == self._data.shape[0]
        ), "The length of the latitude array does not match the number of rows in the data array."

        if resample is not None:
            self.resample(*resample, inplace=True)

        if resize is not None:
            self.resize(*resize, inplace=True)

    @property
    def time(self) -> float:
        """The geological time of the time-dependant raster data."""
        return self._time

    @time.setter
    def time(self, new_time: float):
        """Set a new reconstruction time and reconstruct the raster data."""
        new_time_f = self._get_valid_reconstruction_time(new_time)
        if not math.isclose(self._time, new_time_f):
            logger.info(
                f"Reconstructing raster data inplace from current time {self._time} to a new time {new_time_f} Ma."
            )
            # (This sets the time: it reconstructs from the time the raster has until then.)
            self.reconstruct(new_time_f, inplace=True)
        else:
            logger.warning(
                f"The given reconstruction time {new_time_f} Ma is the same as the current time {self._time} Ma. Nothing will be done."
            )

    @property
    def fill_value(self):
        """The fill value used for the raster data.

        This property is being set when this Raster object is being created with Raster reconstruction.
        The `fill_value` means there is no valid data at the corresponding location.

        The value of this property could be:

            - None, which means this raster data was never created by reconstruction.
            - a single number for 2D scalar rasters, such as np.nan, minimum value for signed integer, and the
                maximum value for unsigned interger.
            - a 3-tuple RGB colour code, such as black (0.0, 0.0, 0.0) or (0, 0, 0).
            - a 4-tuple RGBA colour code, such as transparent black (0.0, 0.0, 0.0, 0.0) or (0, 0, 0, 0).
        """
        return self._fill_value

    @fill_value.setter
    def fill_value(self, value):
        assert value is None or isinstance(
            value, (numbers.Number, tuple)
        ), f"fill_value must be None, a number, or a tuple. Got {type(value)}: {value}."
        if isinstance(value, tuple):
            assert len(value) in (3, 4), "fill_value tuple must be of length 3 or 4."
            for v in value:
                assert isinstance(
                    v, numbers.Number
                ), f"fill_value tuple must contain only numbers. Got {type(value)}: {value}."
        self._fill_value = value

    @property
    def data(self) -> np.ndarray:
        """Numpy array containing the raster data: a row for each of :attr:`lats`, and a column for
        each of :attr:`lons`.

        Data to replace it needs to be in that order too. It is that of the data that the raster was
        made from, unless that was a region stored as two ends (0 to 50, and 310 to 360).
        """
        return self._data

    @data.setter
    def data(self, z, extent=None):
        _old_data_shape = np.shape(self.data)
        self._data = np.asarray(z)
        if self._data.shape != _old_data_shape:
            logger.warning(
                f"The new data shape {self._data.shape} is different from the old shape {_old_data_shape}"
            )
            # recalculate the longitude and latitude coordinates based on the new extent if provided, otherwise use the one it has
            self.extent = extent if extent is not None else self.extent
        if extent is not None:
            self.extent = extent
        self._invalidate_spatial_cache()

    @property
    def masked_data(self) -> np.ma.masked_array:
        """Masked Numpy array for the raster data."""
        if self._data_mask is None:
            self._data_mask = np.isnan(self._data)
        return np.ma.masked_array(self._data, mask=self._data_mask)

    @property
    def lons(self) -> np.ndarray:
        """The longitude coordinates of the raster data: those of the columns of :attr:`data`.

        They cannot be set to those of a region stored as two ends (0 to 50, and 310 to 360): make
        a new raster from its data and longitudes, which puts it in one piece.
        """
        assert self._lons is not None, "Longitude coordinates are not set."
        return self._lons

    @lons.setter
    def lons(self, x):
        x = unwrap_longitudes(x)
        if x.size != np.shape(self.data)[1]:
            raise ValueError(
                f"The length of the new longitude array ({x.size}) does not match the number of columns in the data array ({np.shape(self.data)[1]})"
            )
        _check_order(x, "longitudes")
        if join_ends_of_region(x)[0] is not None:
            # (Whether the data is in the same order cannot be told: that of a raster made from
            # these longitudes is not, since it was put in one piece.)
            raise ValueError(
                "The new longitudes are those of a region stored as two ends. Give them to a new Raster, with the data that they are of: Raster(data, lons=lons, lats=lats)."
            )
        self._lons = x
        self._invalidate_spatial_cache()

    @property
    def lats(self) -> np.ndarray:
        """The latitude coordinates of the raster data."""
        assert self._lats is not None, "Latitude coordinates are not set."
        return self._lats

    @lats.setter
    def lats(self, y):
        y = np.array(y).ravel()
        if y.size != np.shape(self.data)[0]:
            raise ValueError(
                f"The length of the new latitude array ({y.size}) does not match the number of rows in the data array ({np.shape(self.data)[0]})"
            )
        _check_order(y, "latitudes")
        self._lats = y
        self._invalidate_spatial_cache()

    @property
    def extent(self) -> Tuple[float, float, float, float]:
        """The spatial extent ``(x0, x1, y0, y1)`` of the data. If not supplied, global extent ``(-180, 180, -90, 90)`` is assumed.

        If y0 < y1, the origin is the lower-left corner; else the upper-left.

        :type:  tuple of 4 floats
        """
        return (
            float(self.lons[0]),
            float(self.lons[-1]),
            float(self.lats[0]),
            float(self.lats[-1]),
        )

    @extent.setter
    def extent(self, new_extent: Tuple[float, float, float, float]):
        """Set a new spatial extent for the raster data. The extent is specified as a 4-tuple ``(x0, x1, y0, y1)``. If y0 < y1, the origin is the lower-left corner; else the upper-left."""
        if new_extent[3] < new_extent[2]:
            self.lats, self.lons = self._get_lats_lons_from_extent_origin(
                new_extent, "upper"
            )
        else:
            self.lats, self.lons = self._get_lats_lons_from_extent_origin(
                new_extent, "lower"
            )

    @property
    def longitude_convention(self) -> LongitudeConvention:
        """The longitude convention of the raster data.

        :type:  LongitudeConvention
        """
        if np.all((self.lons >= 0) & (self.lons <= 180)):
            return LongitudeConvention.POSITIVE_180
        elif np.all((self.lons >= 0) & (self.lons <= 360)) and np.any(
            (self.lons > 180)
        ):
            return LongitudeConvention.POSITIVE_360
        elif np.all((self.lons >= -180) & (self.lons <= 180)) and np.any(
            (self.lons < 0)
        ):
            return LongitudeConvention.SIGNED_180
        else:
            return LongitudeConvention.OTHER

    @property
    def normalized_extent(self) -> Tuple[float, float, float, float]:
        """The conventional spatial extent of the data.
        The "extent" property above may not be in the conventional order,
        especially when the origin is the upper-left corner.
        The "normalized_extent" property always returns the extent in the conventional order.

        Regardless of origin, extent is always:
            extent = [left, right, bottom, top]
            or
            extent = [xmin, xmax, ymin, ymax]

        The format never changes — bottom always means the smaller y value, top always means the larger y value.

        :type:  tuple of 4 floats
        """
        _lon_diffs = np.diff(self.lons)
        increasing_lon = np.all(_lon_diffs > 0)
        decreasing_lon = np.all(_lon_diffs < 0)
        assert (
            increasing_lon or decreasing_lon
        ), "Longitudes are neither strictly increasing nor decreasing"

        _lat_diffs = np.diff(self.lats)
        increasing_lat = np.all(_lat_diffs > 0)
        decreasing_lat = np.all(_lat_diffs < 0)
        assert (
            increasing_lat or decreasing_lat
        ), "Latitudes are neither strictly increasing nor decreasing"

        return (
            np.min(self.lons),
            np.max(self.lons),
            np.min(self.lats),
            np.max(self.lats),
        )

    @property
    def origin(self) -> Literal["lower", "upper"]:
        """The origin (``lower`` or ``upper``) of the data array."""
        if self.lats[0] < self.lats[-1]:
            return "lower"
        else:
            return "upper"

    @property
    def shape(self) -> Tuple[int, int]:
        """The shape of the data array."""
        return np.shape(self.data)

    @property
    def size(self) -> int:
        """The size of the data array."""
        return np.size(self.data)

    @property
    def dtype(self) -> np.dtype:
        """The data type of the array."""
        return self.data.dtype

    @property
    def ndim(self) -> int:
        """The number of dimensions in the array."""
        return np.ndim(self.data)

    @property
    def filename(self) -> Union[str, None]:
        """The filename used to create the :class:`Raster` object.
        If the object was created directly from an array, this attribute is ``None``."""
        return self._filename

    @property
    def plate_reconstruction(self) -> Union[PlateReconstruction, None]:
        """A :class:`PlateReconstruction` object for raster reconstruction."""
        return self._plate_reconstruction

    @plate_reconstruction.setter
    def plate_reconstruction(self, new_plate_recon_obj):
        if new_plate_recon_obj is not None and not isinstance(
            new_plate_recon_obj, PlateReconstruction
        ):
            # Convert to a `PlateReconstruction` if possible
            try:
                new_plate_recon_obj = PlateReconstruction(*new_plate_recon_obj)
            except Exception:
                new_plate_recon_obj = PlateReconstruction(new_plate_recon_obj)
        self._plate_reconstruction = new_plate_recon_obj

    @classmethod
    def from_points(
        cls,
        lon,
        lat,
        values,
        region=None,
        spacing="0.1d",
        tension=0.35,
        preprocess="blockmean",
        **surface_kwargs,
    ) -> "Raster":
        """
        Class method to create a :class:`Raster` object from scattered geographic points.
        Interpolate scattered geographic points onto a regular grid using
        PyGMT's `surface` (Green's-function-based minimum-curvature gridding),
        with optional block-averaging preprocessing to avoid duplicate/
        near-duplicate point errors.

        Parameters
        ----------
        lon, lat, values : array-like
            1D arrays (or lists) of equal length giving the longitude,
            latitude, and data value of each scattered point.
        region : str or list, optional
            GMT-style region specification [xmin, xmax, ymin, ymax].
            If None, it is inferred from the data extent (with no padding).
        spacing : str or float, optional
            Grid spacing passed to `surface`/`blockmean` (e.g. "0.1d" for
            0.1 degree, or "10k" for 10 km). Default "0.1d".
        tension : float, optional
            Tension factor for `surface`, between 0 (minimum curvature,
            can overshoot) and 1 (harmonic, no overshoot). Default 0.35.
        preprocess : {"blockmean", "blockmedian", None}, optional
            Whether to pre-bin the scattered points onto the target grid
            spacing before running `surface`. `surface` requires at most
            one point per grid cell, so this is standard practice for
            real-world (noisy / clustered / duplicate) data. Set to None
            to skip and pass points to `surface` directly. Default
            "blockmean".
        **surface_kwargs :
            Any additional keyword arguments forwarded to `pygmt.surface`
            (e.g. `maxradius`, `convergence`, etc.).

        Returns
        -------
        Raster
            A Raster object containing the gridded surface.

        Example
        -------
        >>> import numpy as np
        >>> lon = np.random.uniform(120, 130, 500)
        >>> lat = np.random.uniform(30, 40, 500)
        >>> val = np.random.uniform(0, 100, 500)
        >>> raster = Raster.from_points(lon, lat, val, spacing="0.05d")
        """
        import pygmt

        lon = np.asarray(lon, dtype=float)
        lat = np.asarray(lat, dtype=float)
        values = np.asarray(values, dtype=float)

        if not (len(lon) == len(lat) == len(values)):
            raise ValueError("lon, lat, and values must have the same length")

        df = pd.DataFrame({"x": lon, "y": lat, "z": values})

        if region is None:
            # Snap bounding box outward to an integer multiple of `spacing`
            region = pygmt.info(data=df[["x", "y"]], spacing=spacing)

        region = tuple(region)  # Ensure region is a tuple for PyGMT

        if preprocess == "blockmean":
            df = pygmt.blockmean(data=df, region=region, spacing=spacing)
        elif preprocess == "blockmedian":
            df = pygmt.blockmedian(data=df, region=region, spacing=spacing)
        elif preprocess is not None:
            raise ValueError(
                "preprocess must be one of 'blockmean', 'blockmedian', or None"
            )
        with pygmt.config(GMT_VERBOSE="q"):
            grid = pygmt.surface(
                data=df,
                region=region,
                spacing=spacing,
                tension=tension,
                **surface_kwargs,
            )

        assert (
            grid is not None
        ), "PyGMT surface gridding returned None. Maybe `outgrid` is set (grid output will be stored in file set by `outgrid`)"
        return cls(grid)

    def to_data_array(self, name=""):
        """Convert the raster to an xarray DataArray with spatial coordinates.

        Supports both:

        - 2D scalar rasters with dimensions ``(lat, lon)``
        - 3D RGB/RGBA rasters with dimensions ``(lat, lon, band)``
        """
        if not name:
            name = self._data_var_name if self._data_var_name else "z"

        coords = {
            "lat": (
                "lat",
                self.lats,
                {
                    "standard_name": "latitude",
                    "long_name": "latitude",
                    "units": "degrees_north",
                },
            ),
            "lon": (
                "lon",
                self.lons,
                {
                    "standard_name": "longitude",
                    "long_name": "longitude",
                    "units": "degrees_east",
                },
            ),
        }

        if self.data.ndim == 2:
            dims = ["lat", "lon"]
        elif self.data.ndim == 3:
            if self.data.shape[2] == 3:
                band_labels = np.array(["r", "g", "b"], dtype=object)
            elif self.data.shape[2] == 4:
                band_labels = np.array(["r", "g", "b", "a"], dtype=object)
            else:
                raise ValueError(
                    "3D raster data must have 3 (RGB) or 4 (RGBA) channels."
                )

            coords["band"] = (
                "band",
                band_labels,
                {
                    "long_name": "color channel",
                },
            )
            dims = ["lat", "lon", "band"]
        else:
            raise ValueError(
                f"Unsupported raster dimensionality {self.data.ndim}; expected 2D or 3D data."
            )

        return xr.DataArray(
            self.data,
            coords=coords,
            dims=dims,
            name=name,
        )

    @overload
    def reconstruct(
        self,
        time,
        *,
        fill_value=None,
        partitioning_features=None,
        threads=1,
        anchor_plate_id=None,
        inplace=False,
        return_array: Literal[False] = False,
        use_spatial_tree: bool = False,
        use_old_implementation: bool = False,
    ) -> "Raster": ...

    @overload
    def reconstruct(
        self,
        time,
        *,
        fill_value=None,
        partitioning_features=None,
        threads=1,
        anchor_plate_id=None,
        inplace=False,
        return_array: Literal[True],
        use_spatial_tree: bool = False,
        use_old_implementation: bool = False,
    ) -> np.ndarray: ...

    def reconstruct(
        self,
        time,
        *,
        fill_value=None,
        partitioning_features=None,
        threads=1,
        anchor_plate_id=None,
        inplace=False,
        return_array=False,
        use_spatial_tree: bool = False,
        use_old_implementation: bool = False,
    ) -> Union["Raster", np.ndarray]:
        """Reconstruct the raster from its current time to a new time.

        Parameters
        ----------
        time : float
            Time to which the data will be reconstructed.
        fill_value : float, int, str, or tuple, optional
            The value to be used for regions outside of the static polygons
            at ``time``. By default (``fill_value=None``), this value will be
            determined based on the input.
        partitioning_features : sequence of Feature or str, optional
            The features used to partition the raster grid and assign plate
            IDs. By default, ``self.plate_reconstruction.static_polygons``
            will be used, but alternatively any valid argument to
            ``pygplates.FeaturesFunctionArgument`` can be specified here.
        threads : int or "all", default 1
            Number of threads to use, with `use_spatial_tree` or `use_old_implementation`. (There is
            no use for them otherwise.)
        anchor_plate_id : int, optional
            ID of the anchored plate. By default, reconstructions are made with respect to
            the anchor plate ID specified in the :class:`PlateReconstruction` object.
        inplace : bool, default False
            Perform the reconstruction in-place (replace the raster's data with the reconstructed data).
        return_array : bool, default False
            Return a ``numpy.ndarray``, rather than a :class:`Raster`.
        use_spatial_tree : bool, default False
            How an output node gets its value. By default it is rotated back to the raster's
            current time with its plate, and takes the value of the node nearest to there. If
            ``True``, it takes the value of the raster's node that is nearest to it once they
            have all moved to the new time, which can be one on another plate.
        use_old_implementation : bool, default False
            Use :func:`gplately.grids.reconstruct_grid`. It differs in that it keeps the extent of
            a regional raster, so whatever moves out of that is lost; and, if `anchor_plate_id`
            is given, in taking a raster at a past time to be in that plate's frame already. For
            a global raster it is otherwise the same as `use_spatial_tree`. Kept for now, in case
            it is needed.

        Returns
        -------
        Raster or np.ndarray
            The reconstructed Raster as a Raster object or a numpy array.
            Areas with no valid data will be filled with ``fill_value``.

            A global raster has the same longitudes and latitudes once reconstructed. A
            regional raster has those of the region its cells move to (those on a plate, at
            both times), with the same spacing (the mean spacing, if it is unevenly spaced). If
            that region crosses the dateline it is in one piece, with longitudes that go on past
            180 (170 to 200, say). So use the :class:`Raster` returned, rather than an array, for
            a regional raster.


        .. note::

            For two-dimensional grids, ``fill_value`` should be a single
            number. The default value will be ``np.nan`` for float or
            complex types, the minimum value for integer types, the
            maximum value for unsigned types, and ``False`` for booleans.
            For RGB image grids, ``fill_value`` should be a 3-tuple RGB
            colour code or a matplotlib colour string. The default value
            will be black (0.0, 0.0, 0.0) or (0, 0, 0).
            For RGBA image grids, ``fill_value`` should be a 4-tuple RGBA
            colour code or a matplotlib colour string. The default fill
            value will be transparent black (0.0, 0.0, 0.0, 0.0) or
            (0, 0, 0, 0).
        """
        to_time_f = self._get_valid_reconstruction_time(time)

        assert (
            self.plate_reconstruction is not None
        ), "A valid PlateReconstruction object is required!"

        assert (
            self.plate_reconstruction.rotation_model is not None
        ), "A valid RotationModel object is required!"

        if partitioning_features is None:
            partitioning_features = self.plate_reconstruction.static_polygons

        assert (
            partitioning_features is not None
        ), "Partitioning features, such as static polygons, are required! They can be provided either in the PlateReconstruction object or as an argument to this function."

        # Flag to roll back to the old implementation quickly if needed.
        # Keep this flag here for a while until the dust settles. -- MC 2026-07-20
        if not use_old_implementation:
            rotation_model = None  # if this is None, the default rotation model in self.plate_reconstruction.rotation_model will be used
            if anchor_plate_id is not None:
                # the self._get_rotation_model_with_a_different_default_anchor_plate_id() returns None if the anchor_plate_id is the same as the default anchor plate ID in the current rotation model
                # but it doesn't matter for the function call self._reconstruct_raster() because it will use the default rotation model in self.plate_reconstruction.rotation_model if rotation_model is None
                rotation_model = (
                    self._get_rotation_model_with_a_different_default_anchor_plate_id(
                        anchor_plate_id
                    )
                )
            _parsed_fill_value = self._parse_fill_value(fill_value)
            _reconstructed_raster = self._reconstruct_impl(
                to_time=to_time_f,
                rotation_model=rotation_model,
                partitioning_features=partitioning_features,
                threads=threads,
                fill_value=_parsed_fill_value,
                use_spatial_tree=use_spatial_tree,
            )

            if inplace:
                # (With its coordinates: a regional raster moves.)
                self._data = _reconstructed_raster.data
                self._lons = _reconstructed_raster.lons
                self._lats = _reconstructed_raster.lats
                self._invalidate_spatial_cache()
                self._time = to_time_f
                self.fill_value = _parsed_fill_value
                if rotation_model is not None:
                    # (In a copy: other objects may be using the same plate reconstruction.)
                    self._plate_reconstruction = copy.copy(self.plate_reconstruction)
                    self.plate_reconstruction.rotation_model = rotation_model
                if return_array:
                    return self.data
                return self
            else:
                if return_array:
                    return _reconstructed_raster.data
                return _reconstructed_raster
        else:
            # Code below uses the old implementation for reconstruction
            _result = self._reconstruct_grid(
                grid=self.data,
                partitioning_features=partitioning_features,
                rotation_model=self.plate_reconstruction.rotation_model,
                from_time=self.time,
                to_time=to_time_f,
                extent=self.extent,
                origin=self.origin,
                fill_value=fill_value,
                threads=threads,
                anchor_plate_id=anchor_plate_id,
            )
            # Use the new reconstructed raster data to replace the data in the current Raster object.
            # Put anchor_plate_id into rotation_model if it is not None.
            if inplace:
                self.data = _result
                self._time = to_time_f
                if (
                    anchor_plate_id is not None
                    and (
                        rot_model := self._get_rotation_model_with_a_different_default_anchor_plate_id(
                            anchor_plate_id
                        )
                    )
                    is not None
                ):
                    self._plate_reconstruction = copy.copy(self.plate_reconstruction)
                    self.plate_reconstruction.rotation_model = rot_model
                if return_array:
                    return _result
                return self

            # If `inplace` is False, create a new Raster object to return
            if not return_array:
                _result = Raster(
                    data=_result,
                    plate_reconstruction=copy.copy(self.plate_reconstruction),
                    extent=self.extent,
                    time=to_time_f,
                    origin=self.origin,
                )
                if (
                    _result.plate_reconstruction is not None
                    and anchor_plate_id is not None
                    and (
                        rot_model := self._get_rotation_model_with_a_different_default_anchor_plate_id(
                            anchor_plate_id
                        )
                    )
                    is not None
                ):
                    _result.plate_reconstruction.rotation_model = rot_model
            return _result

    def plot(self, ax_or_fig=None, projection=None, use_gmt=False, **kwargs):
        """Plot the raster data using either matplotlib or pygmt.

        Parameters
        ----------
        ax_or_fig : matplotlib.axes.Axes or matplotlib.figure.Figure, optional
            If specified, the image will be drawn within these axes or figure.
        projection : cartopy.crs.Projection, optional
            The map projection to be used. If both ``ax_or_fig`` and ``projection`
            are specified, this will be checked against the ``projection``
            attribute of ``ax_or_fig``, if it exists.
        use_gmt : bool, default False
            If True, use pygmt to plot the raster data. If False, use matplotlib.
        **kwargs : dict, optional
            Any further keyword arguments are passed to the plotting function.
        """
        if not use_gmt:
            ax = kwargs.pop("ax", None)
            if ax_or_fig and ax:
                raise ValueError("Only one of `ax_or_fig` or `ax` can be specified.")
            if ax and ax_or_fig is None:
                ax_or_fig = ax
            return self.imshow(ax=ax_or_fig, projection=projection, **kwargs)
        else:
            from .plot.pygmt_plot import PygmtPlotEngine

            fig = kwargs.pop("fig", None)
            if ax_or_fig and fig:
                raise ValueError("Only one of `ax_or_fig` or `fig` can be specified.")
            if fig and ax_or_fig is None:
                ax_or_fig = fig
            if not ax_or_fig:
                raise ValueError(
                    "When `use_gmt` is True, either `ax_or_fig` or `fig` must be specified."
                )
            return PygmtPlotEngine().plot_grid(
                ax_or_fig=ax_or_fig, grid=self, projection=projection, **kwargs
            )

    def copy(self) -> "Raster":
        """Return a copy of the :class:`Raster` object."""
        new_obj = self.__class__.__new__(self.__class__)
        new_obj._copy_from_other(self)
        return new_obj

    def is_global(self) -> bool:
        """Check if the raster covers the whole globe.

        That is 360 degrees of longitude, with or without the first meridian repeated in the
        last column (-180 to 180, or -180 to 179), and latitudes to less than a cell from both
        poles. So a pixel-registered global raster (-179.5 to 179.5, and -89.5 to 89.5) is
        global too, and so is one with Gaussian latitudes.
        """
        from .grids._grids import _spans_globe

        return _spans_globe(self.lons, self.lats)

    def is_normalized(self) -> bool:
        """Check if the raster is normalized.

        For now, the normalized raster means longitude: [-180, 180] and latitude: [-90, 90].
        """
        return (
            self.longitude_convention == LongitudeConvention.SIGNED_180
            and self.origin == "lower"
        )

    def is_longitude_wrapped(self) -> bool:
        """Check if the longitude coordinates have wrapped around the antimeridian."""
        if np.any(np.abs(np.diff(self.lons)) > 180):
            return True
        return False

    def unwrap_longitude(self):
        """Unwrap the longitude coordinates around the antimeridian.
        For example, if the longitude coordinates are [170, 175, 180, -175, -170] in range[-180, 180], they will be unwrapped to [170, 175, 180, 185, 190] in range[0, 360].

        .. note:: There is no need to rearrange the raster data because unwrapping the longitude coordinates does not change the order of the data.
            The data will still be in the same order as before, but the longitude coordinates will be adjusted to avoid wrapping around the antimeridian.
        """
        if self.is_longitude_wrapped():
            self.lons = upwrap_antimeridian_wraparound(self.lons)

    def normalized(self) -> "Raster":
        """Return a normalized Raster object.

        For now, the normalized raster means longitude: [-180, 180] and latitude: [-90, 90].

        Returns
        -------
        Raster
            A new Raster object with normalized longitude and latitude.
            If the current Raster object is already normalized, it will return itself.
        """
        if (
            self.longitude_convention == LongitudeConvention.SIGNED_180
            and self.origin == "lower"
        ):
            return self

        if self.longitude_convention != LongitudeConvention.SIGNED_180:
            _normalized_raster = self.to_longitude_signed_180()
        else:
            _normalized_raster = self.copy()

        if _normalized_raster.origin == "upper":
            _normalized_raster.data = np.flipud(_normalized_raster.data)
            _normalized_raster.lats = np.flip(_normalized_raster.lats)
        return _normalized_raster

    def fill_gaps(
        self,
        *,
        method="nearest",
        use_gmt=False,
        use_spatial_tree=False,
        inplace=False,
        valid_mask=None,
        invalid_value=None,
    ) -> "Raster":
        """Fill invalid cells in a raster using interpolation.

        Supports both scalar rasters (``ny x nx``) and image rasters
        (``ny x nx x channels``) where ``channels`` is 3 (RGB) or 4 (RGBA).

        Parameters
        ----------
        method : str, default: 'nearest'
            Interpolation method: ``'nearest'``, ``'linear'`` or ``'cubic'``, as for
            :func:`scipy.interpolate.griddata`, which does the ``'linear'`` and ``'cubic'``
            interpolation. ``'nearest'`` gives each invalid cell the value of the valid cell
            nearest to it in longitude and latitude (as ``griddata`` would, except where two
            are equally near).
        use_gmt : bool, default: False
            If ``True``, use PyGMT ``grdfill``/``fillgrd`` for filling gaps.
            This option currently supports only 2D scalar rasters.
        use_spatial_tree : bool, default: False
            If ``True``, use method :meth:`Raster._query_by_KDTree` to fill the gaps.
            Mutually exclusive with ``use_gmt``. This option support both 2D scalar rasters and 3D RGB/RGBA rasters.
        inplace : bool, default: False
            If ``True``, modify and return the current object. Otherwise,
            return a new :class:`Raster`.
        valid_mask : array-like of bool, optional
            A 2D mask with shape ``(len(lats), len(lons))`` indicating valid
            source pixels (``True`` = valid). If omitted, validity is inferred
            from finite values and, if provided, ``invalid_value``.
        invalid_value : scalar or sequence, optional
            Additional marker for invalid pixels.

            - For scalar rasters, cells equal to this value are treated as invalid.
            - For RGB/RGBA rasters, this can be a scalar (applied to all channels)
              or a sequence with length equal to the channel count.

        Returns
        -------
        Raster
            A raster with gaps filled.

        Raises
        ------
        ValueError
            If raster dimensionality/channel count is unsupported, mask shape is
            invalid, or no valid points are available for interpolation.
        """
        data = np.asarray(self.data)
        is_image = self._validate_fill_gaps_data(data)

        if use_gmt and use_spatial_tree:
            raise ValueError("`use_gmt` and `use_spatial_tree` are mutually exclusive.")
        if use_spatial_tree and str(method).lower() != "nearest":
            raise ValueError(
                "use_spatial_tree=True currently supports only method='nearest'."
            )

        effective_valid_mask = self._build_fill_gaps_valid_mask(
            data,
            is_image=is_image,
            valid_mask=valid_mask,
            invalid_value=invalid_value,
        )

        if np.all(effective_valid_mask):
            return self if inplace else self.copy()

        if not np.any(effective_valid_mask):
            raise ValueError("No valid points available to interpolate gaps.")

        gap_mask = ~effective_valid_mask

        if use_gmt:
            filled_data = self._fill_gaps_with_gmt(data, gap_mask, is_image, method)
        elif use_spatial_tree:
            filled_data = self._fill_gaps_with_spatial_tree(
                data,
                gap_mask,
                effective_valid_mask,
            )
        else:
            filled_data = self._fill_gaps_with_griddata(
                data,
                gap_mask,
                effective_valid_mask,
                is_image,
                method,
            )

        if np.issubdtype(data.dtype, np.integer):
            info = np.iinfo(data.dtype)
            filled_data = np.clip(np.rint(filled_data), info.min, info.max).astype(
                data.dtype
            )
        else:
            filled_data = filled_data.astype(data.dtype, copy=False)

        if inplace:
            self.data = filled_data
            return self
        ret = self.copy()
        ret.data = filled_data
        return ret

    @overload
    def interpolate(
        self,
        lons,
        lats,
        method="linear",
        *,
        return_indices: Literal[False] = False,
    ) -> np.ndarray: ...

    @overload
    def interpolate(
        self,
        lons,
        lats,
        method="linear",
        *,
        return_indices: Literal[True],
    ) -> tuple[np.ndarray, tuple[np.ndarray, np.ndarray]]: ...

    def interpolate(
        self,
        lons,
        lats,
        method="linear",
        *,
        return_indices=False,
    ) -> Union[np.ndarray, tuple[np.ndarray, tuple[np.ndarray, np.ndarray]]]:
        """Sample grid data at a set of points using spline interpolation.

        Parameters
        ----------
        lons, lats : array_like
            The longitudes and latitudes of the points to interpolate onto the
            gridded data. Must be broadcastable to a common shape.
        method : str or int; default: 'linear'
            The order of spline interpolation. Must be an integer in the range
            0-5. ``nearest``, ``linear``, and ``cubic`` are aliases for 0, 1, and 3,
            respectively.
        return_indices : bool, default=False
            Whether to return the row and column indices of the nearest grid
            points.

        Returns
        -------
        numpy.ndarray
            The values interpolated at the input points. A raster that spans 360 degrees of
            longitude wraps in longitude; no raster wraps across a pole; and a point outside
            a raster that does not span the globe is NaN (see
            :func:`gplately.grids.sample_grid`, which does the sampling).
        indices : 2-tuple of numpy.ndarray
            The i- and j-indices of the nearest grid points to the input
            points, only present if ``return_indices=True``.

        Raises
        ------
        ValueError
            If an invalid ``method`` is provided.
        RuntimeWarning
            If ``lats`` contains any invalid values outside of the interval
            [-90, 90]. Invalid values will be clipped to this interval.


        .. note::

            If ``return_indices`` is set to ``True``, the nearest array indices
            are returned as a tuple of arrays, in ``(i, j)`` or ``(lat, lon)`` format.


        An example output:

        .. code:: console

            # The first array holds the rows of the raster where point data spatially falls near.
            # The second array holds the columns of the raster where point data spatially falls near.
            sampled_indices = (array([1019, 1019, 1019, ..., 1086, 1086, 1087]), array([2237, 2237, 2237, ...,  983,  983,  983]))
        """
        values, indices = self.sample_values(
            lons=lons,
            lats=lats,
            method=method,
        )
        if return_indices:
            return values, indices
        return values

    def interp(
        self,
        *,
        lons,
        lats,
        data: Union[xr.DataArray, None] = None,
        method: InterpMethod = InterpMethod.LINEAR,
        fill_value=np.nan,
        pointwise=True,
    ) -> np.ndarray:
        """Interpolate the raster at given longitude/latitude locations.

        The sampling is that of :func:`gplately.grids.sample_grid`, as in :meth:`interpolate`:
        across the dateline if the raster spans 360 degrees of longitude, and whichever way a
        longitude is given (190 or -170).

        Parameters
        ----------
        lons, lats : array_like
            The locations. See `pointwise`.
        data : xarray.DataArray, optional
            Interpolate this, with its own coordinates, instead of this raster.
        method : InterpMethod, default: InterpMethod.LINEAR
            ``NEAREST``, ``LINEAR`` (or ``SLINEAR``), ``QUADRATIC``, ``CUBIC`` or ``QUINTIC``.
        fill_value : float or int, default: NaN
            The value for locations outside a raster that does not span the globe. If it is NaN
            and there are such locations, those of a raster of integers are given as
            floating-point numbers.
        pointwise : bool
            If True (default), `lons`/`lats` are treated as paired query
            points (lons[i], lats[i]) — e.g. sampling at scattered station
            locations. Output shape: (N,) or (N, C).

            If False, `lons`/`lats` define a new rectangular grid (outer
            product) — e.g. resampling the whole image onto a new lat/lon
            mesh. Output shape: (len(lats), len(lons)) or
            (len(lats), len(lons), C).

        Returns
        -------
        np.ndarray
        """
        raster = self if data is None else Raster(data)

        orders = {
            InterpMethod.NEAREST: 0,
            InterpMethod.LINEAR: 1,
            InterpMethod.SLINEAR: 1,
            InterpMethod.QUADRATIC: 2,
            InterpMethod.CUBIC: 3,
            InterpMethod.QUINTIC: 5,
        }
        method = InterpMethod(method)
        if method not in orders:
            raise ValueError(f"Rasters cannot be interpolated with method {method}.")

        lons, lats = np.asarray(lons, dtype=float), np.asarray(lats, dtype=float)
        if pointwise:
            if lons.shape != lats.shape:
                raise ValueError(
                    "lons and lats must have the same shape for pointwise interp"
                )
        else:
            lons, lats = np.meshgrid(lons, lats)

        values, _, outside = raster._sample(lons, lats, order=orders[method])
        return _with_value(values, outside, fill_value)

    def _sample(self, lons, lats, *, order):
        """Sample the raster at points, with interpolation of spline `order`. As
        :func:`gplately.grids.sample_grid`, but returns ``(values, indices, outside)``: the
        values in the raster's data type, the rows and columns of the nearest nodes, and
        whether each point is outside the raster (its value means nothing)."""
        from .grids._grids import _even_coordinates, _sample_evenly_spaced_grid

        return _sample_evenly_spaced_grid(
            _even_coordinates(lons, self.lons, 360.0),
            _even_coordinates(np.clip(lats, -90.0, 90.0), self.lats),
            self.data,
            self.extent,
            order,
        )

    def resample(
        self,
        spacingX: float,
        spacingY: float,
        method="linear",
        inplace=False,
        strict_spacing: bool = True,
    ):
        """Resample raster data onto a new lon-lat grid.

        .. note::

            This method changes the lat-lon resolution of the gridded data. Larger
            spacing values produce a coarser grid.

            New latitude and longitude arrays are created from ``spacingX`` and
            ``spacingY``, and data values are interpolated onto that target grid.
            If ``inplace`` is ``True``, the current :class:`Raster` object is updated.

        Parameters
        ----------
        spacingX, spacingY : float
            Target spacing in degrees in the X (longitude) and Y (latitude)
            directions. Both must be positive.

        method : str or int; default: 'linear'
            The order of spline interpolation. Must be an integer in the range
            0-5. 'nearest', 'linear', and 'cubic' are aliases for 0, 1, and 3,
            respectively.

        inplace : bool, default=False
            Choose to overwrite the data (the ``self.data`` attribute), latitude array
            (``self.lats``) and longitude array (``self.lons``) currently attributed to the
            :class:`Raster` object.

        strict_spacing : bool, default=True
            Controls whether spacing or extent is preserved exactly. (That of a
            pixel-registered global raster, -179.5 to 179.5 say, is the extent of its cells:
            it is resampled to another, -179.75 to 179.75.)

            - If ``True``, output spacing is exactly ``spacingX``/``spacingY`` and
                the output extent may differ slightly from the input extent.
            - If ``False``, output extent is preserved exactly and the effective
                spacing may differ slightly from ``spacingX``/``spacingY``.


        Returns
        -------
        Raster
            The resampled grid. Its nodes that are outside a regional raster (with
            ``strict_spacing``, the last row and column can be) have no value: NaN, which
            makes a raster of integers one of floating-point numbers, or black in an RGB
            image of integers (transparent black in an RGBA image).

            If ``inplace`` is set to ``True`` the returned raster is ``self``,
            otherwise a new :class:`Raster` object is returned.
        """
        from .grids._grids import _is_evenly_spaced, _resampled_axis

        if not (np.isfinite(spacingX) and np.isfinite(spacingY)):
            raise ValueError("Spacing values must be finite numbers.")
        if spacingX <= 0.0 or spacingY <= 0.0:
            raise ValueError("Spacing must be positive.")

        # Don't need to resample if the spacings are the same.
        dX = np.abs(np.diff(self.lons)).mean()
        dY = np.abs(np.diff(self.lats)).mean()
        if (
            np.isclose(dX, spacingX)
            and np.isclose(dY, spacingY)
            and _is_evenly_spaced(self.lons)
            and _is_evenly_spaced(self.lats)
        ):
            if inplace:
                return self
            else:
                return Raster(
                    self.data,  # note: this gets copied in Raster constructor
                    self.plate_reconstruction,
                    time=self.time,
                    lons=self.lons,
                    lats=self.lats,
                )

        lons = _resampled_axis(
            self.lons, 360.0, spacing=spacingX, exact_spacing=strict_spacing
        )
        lats = _resampled_axis(
            self.lats, 180.0, spacing=spacingY, exact_spacing=strict_spacing
        )
        # An exact spacing can go past a pole.
        lats = lats[np.abs(lats) <= 90.0 + 1e-6 * spacingY]
        nx, ny = lons.size, lats.size
        if nx < 2 or ny < 2:
            raise ValueError(
                f"Resampling spacings are too large for the given extent. Resulting grid would have shape ({ny}, {nx})."
            )
        if nx > 3601 or ny > 1801:
            logger.warning(
                f"The resulting grid after resampling would have shape ({ny}, {nx}). It may take too long to reconstruct. Consider using smaller spacings."
            )
        lonq, latq = np.meshgrid(lons, lats)

        data = np.asarray(self.interpolate(lonq, latq, method=method))
        if data.ndim == 3 and data.dtype != self.data.dtype:
            # An image of integers with nodes outside it, where it is NaN. It has to stay an
            # image of integers: the colours of one of floating-point numbers are 0 to 1.
            no_value = self._parse_fill_value(None)
            data = np.where(np.isnan(data), no_value, data).astype(self.data.dtype)
        if inplace:
            self._data = data
            self._lons = lons
            self._lats = lats
            self._invalidate_spatial_cache()
            return self
        else:
            return Raster(
                data,
                self.plate_reconstruction,
                time=self.time,
                lons=lons,
                lats=lats,
            )

    @overload
    def resize(
        self,
        resX: int,
        resY: int,
        inplace=False,
        method="linear",
        *,
        return_array: Literal[True],
    ) -> np.ndarray: ...
    @overload
    def resize(
        self,
        resX: int,
        resY: int,
        inplace=False,
        method="linear",
        *,
        return_array: Literal[False] = False,
    ) -> "Raster": ...
    def resize(
        self,
        resX: int,
        resY: int,
        inplace=False,
        method="linear",
        *,
        return_array=False,
    ) -> Union[np.ndarray, "Raster"]:
        """Resize the grid with a new resolution (``resX`` and ``resY``) using linear interpolation.

        .. note::

            Ultimately, The :meth:`resize` "stretches" a raster in the x and y directions. The larger
            the resolutions in x and y, the more stretched the raster appears in x and y.

            It creates new latitude and longitude arrays with specific resolutions in
            the X and Y directions (``resX`` and ``resY``). These arrays are linearly interpolated
            into a new raster. If ``inplace`` is set to ``True``, the resized latitude, longitude
            arrays and raster will inplace the ones currently attributed to the :class:`Raster` object.

        Parameters
        ----------
        resX, resY : int
            Specify the resolutions with which to resize the raster. The larger ``resX`` is,
            the more longitudinally-stretched the raster becomes. The larger ``resY`` is, the
            more latitudinally-stretched the raster becomes.

        method : str or int; default: 'linear'
            The order of spline interpolation. Must be an integer in the range
            0-5. 'nearest', 'linear', and 'cubic' are aliases for 0, 1, and 3,
            respectively.

        inplace : bool, default=False
            Choose to overwrite the data (the ``self.data`` attribute), latitude array
            (``self.lats``) and longitude array (``self.lons``) currently attributed to the
            :class:`Raster` object.

        return_array : bool, default False
            Return a ``numpy.ndarray``, rather than a :class:`Raster` object.

        Returns
        -------
        Raster or numpy.ndarray
            The resized grid. If ``inplace`` is set to ``True`` the returned raster is ``self``
            (or returned array is ``self.data`` if ``return_array`` is ``True``), otherwise a new :class:`Raster`
            object is returned (or a new data array if ``return_array`` is ``True``).
        """
        # Don't need to resize if the shape is the same.
        if resX == len(self.lons) and resY == len(self.lats):
            if inplace:
                # Return the current data or Raster.
                return self.data if return_array else self
            else:
                # Return a COPY of the current data or Raster.
                return (
                    self.data.copy()
                    if return_array
                    else Raster(
                        self.data,  # note: this gets copied in Raster constructor
                        self.plate_reconstruction,
                        time=self.time,
                        lons=self.lons,
                        lats=self.lats,
                    )
                )

        # construct grid
        from .grids._grids import _resampled_axis

        lons = _resampled_axis(self.lons, 360.0, size=resX)
        lats = _resampled_axis(self.lats, 180.0, size=resY)
        lonq, latq = np.meshgrid(lons, lats)

        data: np.ndarray = self.interpolate(lonq, latq, method=method)

        if inplace:
            self._data = data
            self._lons = lons
            self._lats = lats
            self._invalidate_spatial_cache()
            # Return the current data or Raster.
            if return_array:
                return self.data
            else:
                return self
        else:
            # Return the new data or Raster.
            if return_array:
                return data
            else:
                return Raster(
                    data,
                    self.plate_reconstruction,
                    time=self.time,
                    lons=lons,
                    lats=lats,
                )

    def fill_NaNs(self, inplace=False, return_array=False):
        """Deprecated, use :meth:`fill_gaps` instead. This method will be removed in a future version of the library."""
        r = self.fill_gaps(inplace=inplace, method="nearest")
        if return_array:
            return r.data
        else:
            return r

    def save_to_netcdf4(self, filename, significant_digits=None, fill_value=None):
        """Saves the :class:`Raster` object as a netCDF4 file."""
        self._write_netcdf_grid(
            str(filename),
            self.data,
            significant_digits=significant_digits,
            fill_value=fill_value,
            lons=self.lons,
            lats=self.lats,
        )

    def save_as_image(
        self,
        filename,
        projection=None,
        cmap="viridis",
        vmin=None,
        vmax=None,
        dpi=300,
        colorbar_label="",
        data_only=False,
    ):
        """Saves the :class:`Raster` object as a image."""
        if not data_only:
            if projection is None:
                projection = _PlateCarree()

            fig = plt.figure(figsize=(12, 6), dpi=dpi)
            ax = fig.add_subplot(111, projection=projection)
            im = self.plot(ax=ax, cmap=cmap, vmin=vmin, vmax=vmax)
            if im is not None:
                fig.colorbar(
                    im,
                    orientation="horizontal",
                    shrink=0.4,
                    pad=0.05,
                    label=colorbar_label,
                )
            plt.savefig(filename, dpi=dpi, bbox_inches="tight")
        else:
            plt.imsave(filename, np.flipud(self.data), cmap=cmap, vmin=vmin, vmax=vmax)

        plt.close()

    def rotate_reference_frames(
        self,
        grid_spacing_degrees=None,
        reconstruction_time=None,
        from_rotation_features_or_model=None,
        to_rotation_features_or_model=None,
        from_rotation_reference_plate=0,
        to_rotation_reference_plate=0,
        non_reference_plate=701,
        output_name=None,
    ):
        """Rotate a grid defined in one plate model reference frame
        within a :class:`Raster` object to another plate reconstruction model reference frame.

        Parameters
        ----------
        grid_spacing_degrees : float, optional
            The spacing (in degrees) for the output rotated grid.
            If not specified, the output grid keeps that of the input raster.
        reconstruction_time : float
            The time at which to rotate the input grid.
        from_rotation_features_or_model : str, list of str, instance of pygplates.RotationModel, filename(s), or pyGPlates feature(s)/collection(s)
            A filename, or a list of filenames, or a pyGPlates
            RotationModel object that defines the rotation model
            that the input grid is currently associated with.
        to_rotation_features_or_model : str, list of str, instance of pygplates.RotationModel, filename(s), or pyGPlates feature(s)/collection(s)
            A filename, or a list of filenames, or a pyGPlates
            RotationModel object that defines the rotation model
            that the input grid shall be rotated with.
        from_rotation_reference_plate : int, default = 0
            The current reference plate for the plate model the grid
            is defined in. Defaults to the anchor plate 0.
        to_rotation_reference_plate : int, default = 0
            The desired reference plate for the plate model the grid
            is being rotated to. Defaults to the anchor plate 0.
        non_reference_plate : int, default = 701
            An arbitrary placeholder reference frame with which
            to define the "from" and "to" reference frames.
        output_name : str, default None
            If passed, the rotated grid is saved as a netCDF grid to this filename.

        Returns
        -------
        Raster
            An instance of the :class:`Raster` object containing the rotated grid. If the
            raster is regional, it covers the region that this one rotates to (across the
            dateline, with longitudes that go on past 180), and has no value around it.
        """

        if reconstruction_time is None:
            raise ValueError("`reconstruction_time` is required.")

        if from_rotation_features_or_model is None:
            if self.plate_reconstruction is None:
                raise ValueError("Set a plate reconstruction model")
            from_rotation_features_or_model = self.plate_reconstruction.rotation_model
        if to_rotation_features_or_model is None:
            if self.plate_reconstruction is None:
                raise ValueError("Set a plate reconstruction model")
            to_rotation_features_or_model = self.plate_reconstruction.rotation_model

        # Create the pygplates.FiniteRotation that rotates
        # between the two reference frames.
        from_rotation_model = _RotationModel(from_rotation_features_or_model)
        to_rotation_model = _RotationModel(to_rotation_features_or_model)
        from_rotation = from_rotation_model.get_rotation(
            reconstruction_time,
            non_reference_plate,
            anchor_plate_id=from_rotation_reference_plate,
        )
        to_rotation = to_rotation_model.get_rotation(
            reconstruction_time,
            non_reference_plate,
            anchor_plate_id=to_rotation_reference_plate,
        )
        reference_frame_conversion_rotation = to_rotation * from_rotation.get_inverse()

        # Resample the input grid to the specified output resolution before rotating.
        raster = self
        if grid_spacing_degrees is not None:
            if not np.isfinite(grid_spacing_degrees) or grid_spacing_degrees <= 0:
                raise ValueError(
                    "`grid_spacing_degrees` must be a positive finite number."
                )
            raster = raster.resample(
                grid_spacing_degrees, grid_spacing_degrees, strict_spacing=False
            )
            spacing = abs(raster.lons[1] - raster.lons[0])
            if not math.isclose(spacing, grid_spacing_degrees, rel_tol=1e-6):
                logger.warning(
                    f"A grid spacing of {grid_spacing_degrees} degrees does not divide the extent of the raster evenly. Using {spacing} degrees."
                )

        # The whole raster moves with one rotation. Each output node has the value of the input
        # node nearest to where it rotates back to.
        lons, lats, rows, columns, _, values = raster._move(
            [reference_frame_conversion_rotation]
        )
        outside = np.ones((len(lats), len(lons)), dtype=bool)
        outside[rows, columns] = False
        data = np.zeros(outside.shape + raster.data.shape[2:], dtype=raster.data.dtype)
        data[rows, columns] = values
        no_value = np.nan
        if data.dtype.kind == "b" or (data.ndim == 3 and data.dtype.kind in "iu"):
            no_value = self._parse_fill_value(None)
        rotated = Raster(
            _with_value(data, outside, no_value), time=self.time, lons=lons, lats=lats
        )

        # Write output grid to netCDF if requested.
        if output_name:
            rotated.save_to_netcdf4(output_name)

        return rotated

    def sample_values(self, *, lons, lats, method="linear"):
        """Sample grid data at a set of locations. This function is superseded by :meth:`Raster.query` and is kept for backward compatibility."""
        from .grids import sample_grid as _sample_grid

        # Do not wrap from North to South Pole (or vice versa)
        lats = np.asarray(lats, dtype=float)
        if np.any(np.abs(lats) > 90.0):
            if np.any(np.abs(lats) > 90.0 + 1e-8):
                # Only raise a warning when the values are really invalid, not just slightly out of bounds due to floating point errors.
                warnings.warn(
                    f"Invalid values({lats[np.abs(lats) > 90.0]}) encountered in latitudes; clipping to [-90, 90]",
                    RuntimeWarning,
                )
            lats = np.clip(lats, -90.0, 90.0)

        # One implementation of the sampling, which decides from the extent how the raster
        # wraps round the globe: in longitude if it spans 360 degrees, never across a pole,
        # and not at all (NaN outside it) if it is regional.
        return _sample_grid(lons, lats, self, method=method, return_indices=True)

    def query(
        self,
        lons: np.ndarray,
        lats: np.ndarray,
        *,
        interpolation_method: str = "nearest",
        region_of_interest: Union[None, float] = None,
        pointwise: bool = True,
    ):
        """Query raster values at given longitude/latitude coordinates.

        A point outside a raster that does not span the globe is NaN, and the values are then
        floating-point numbers, even those of a raster of integers.

        Parameters
        ----------
        lons, lats : np.ndarray
            Longitude and latitude coordinates.
        interpolation_method : str, default "nearest"
            Interpolation method, such as "linear" or "nearest". See `Raster.InterpMethod` for details.
        pointwise : bool, default True
            If True, sample paired points `(lons[i], lats[i])`. If False,
            treat `lons` and `lats` as 1D axes of an output grid.


        Returns
        -------
        numpy.ndarray
            Sampled values at the given coordinates.
        """
        if region_of_interest is not None:
            try:
                roi_float = float(region_of_interest)
            except (ValueError, TypeError):
                raise ValueError(
                    f"Invalid value for region_of_interest: {region_of_interest}"
                )
            if roi_float < 0:
                raise ValueError(
                    f"Invalid value for region_of_interest: {region_of_interest}. It must be non-negative."
                )
            return self._query_by_KDTree(
                lons,
                lats,
                roi_float,
                pointwise=pointwise,
            )

        return self.interp(
            lons=lons,
            lats=lats,
            method=InterpMethod(interpolation_method),
            pointwise=pointwise,
        )

    def clip_by_extent(self, extent):
        """Clip the raster according to a given extent ``(x_min, x_max, y_min, y_max)``.
        The extent of the returned raster may be slightly bigger than the given extent.
        This happens when the border of the given extent fall between two gird lines.

        Parameters
        ----------
        extent: tuple
            A tuple of 4 (min_lon, max_lon, min_lat, max_lat) extent.

        Returns
        --------
        Raster
            The clipped raster.
        """
        x_min, x_max, y_min, y_max = (float(x) for x in extent)
        if (
            x_min >= x_max
            or x_max - x_min > 360
            or y_min >= y_max
            or y_min < -90
            or y_max > 90
        ):
            raise ValueError(f"Invalid extent: {extent}")

        # The raster's longitudes may be 0 to 360, or go past 180, and those given -180 to 180.
        lons, lats = np.sort(self.lons), np.sort(self.lats)
        rounding = 1e-6
        for shift in (0.0, 360.0, -360.0):
            if (
                x_min + shift >= lons[0] - rounding
                and x_max + shift <= lons[-1] + rounding
            ):
                break
        else:
            shift = None
        if shift is None or y_min < lats[0] - rounding or y_max > lats[-1] + rounding:
            raise ValueError(
                f"The given extent is out of scope. {extent} -- {self.normalized_extent}"
            )

        def nodes_around(coords, lowest, highest):
            # From the last node before (or at) the lowest to the first after the highest.
            first = np.searchsorted(coords, lowest + rounding, side="right") - 1
            last = np.searchsorted(coords, highest - rounding, side="left")
            return slice(max(first, 0), last + 1)

        columns = nodes_around(lons, x_min + shift, x_max + shift)
        rows = nodes_around(lats, y_min, y_max)
        if self.lons[0] > self.lons[-1]:
            columns = slice(lons.size - columns.stop, lons.size - columns.start)
        if self.origin == "upper":
            rows = slice(lats.size - rows.stop, lats.size - rows.start)

        ret = self.copy()
        ret._data = self.data[rows, columns].copy()
        ret._lons = self.lons[columns].copy()
        ret._lats = self.lats[rows].copy()
        ret._invalidate_spatial_cache()
        return ret

    def clip_by_polygons(
        self, polygons: list[_PolygonOnSphere], fill_value=None
    ) -> "Raster":
        """Clip the raster according to a given list of polygons defined on a sphere.

        Parameters
        ----------
        polygons : list of pygplates.PolygonOnSphere
            A list of polygons defined on a sphere.
        fill_value : int, float, tuple, or None, optional
            The value to use for data outside the clipped area. If None, the default fill value is used.

        Returns
        -------
        Raster
            The clipped raster.
        """
        for polygon in polygons:
            if not isinstance(polygon, _PolygonOnSphere):
                raise TypeError(
                    f"Expected a list of pygplates.PolygonOnSphere objects, got {type(polygon)}"
                )

        from .grids._grids import _rasterise_at_nodes

        polygon_mask = _rasterise_at_nodes(
            polygons, [1] * len(polygons), self.lons, self.lats, 0, np.uint8
        ).astype(bool)

        if self.data.ndim == 3:
            polygon_mask = polygon_mask[..., np.newaxis]

        fill_value = self._parse_fill_value(fill_value)
        clipped_data = np.where(
            polygon_mask,
            self.data,
            cast(
                int | float | complex | np.generic,
                fill_value,
            ),
        )

        ret = self.copy()
        ret.data = np.asarray(clipped_data, dtype=self.data.dtype)
        ret.fill_value = fill_value
        return ret

    def to_longitude_positive_360(self, inplace=False):
        """Convert a grid's longitude coordinates to the [0, 360] convention."""
        _grid_data, _lons = _convert_longitude(
            self.data,
            self.lons,
            map_fn=lambda l: l % 360,
            valid_max=360,
            seam_name="0/360",
        )
        if inplace:
            self._data = _grid_data
            self._lons = _lons
            self._invalidate_spatial_cache()
            return self
        else:
            new_raster = self.copy()
            new_raster._data = _grid_data
            new_raster._lons = _lons
            return new_raster

    def to_longitude_signed_180(self, inplace=False):
        """Convert a grid's longitude coordinates to the [-180, 180] convention."""
        if self.longitude_convention == LongitudeConvention.SIGNED_180:
            logger.warning(
                "The raster is already in the [-180, 180] longitude convention. No conversion is performed. Returning the original raster object."
            )
            return self
        _grid_data, _lons = _convert_longitude(
            self.data,
            self.lons,
            map_fn=lambda l: ((l + 180) % 360) - 180,
            valid_max=180,
            seam_name="-180/180",
        )
        if inplace:
            self._data = _grid_data
            self._lons = _lons
            self._invalidate_spatial_cache()
            return self
        else:
            new_raster = self.copy()
            new_raster._data = _grid_data
            new_raster._lons = _lons
            return new_raster

    def imshow(self, ax=None, projection=None, **kwargs):
        """Deprecated, use :meth:`plot` instead. Plot the raster data using matplotlib."""
        for kw in ("origin", "extent"):
            if kw in kwargs.keys():
                raise TypeError(
                    "imshow got an unexpected keyword argument: {}".format(kw)
                )
        if ax is None:
            existing_figure = len(plt.get_fignums()) > 0
            current_axes = plt.gca()
            if projection is None:
                ax = current_axes
            elif (
                isinstance(current_axes, _GeoAxes)
                and current_axes.projection == projection
            ):
                ax = current_axes
            else:
                if not existing_figure:
                    current_axes.remove()
                ax = plt.axes(projection=projection)
        elif projection is not None:
            # projection and ax both specified
            if isinstance(ax, _GeoAxes) and ax.projection == projection:
                pass  # projections match
            else:
                raise ValueError(
                    "Both `projection` and `ax` were specified, but"
                    + " `projection` does not match `ax.projection`"
                )

        if isinstance(ax, _GeoAxes) and "transform" not in kwargs.keys():
            kwargs["transform"] = _PlateCarree()
        data, extent, take = self._image(on_map=isinstance(ax, _GeoAxes))
        data, origin = take(data), self.origin
        if np.ndim(kwargs.get("alpha")) == 2:
            kwargs["alpha"] = take(np.asarray(kwargs["alpha"]))
            if origin == "upper":
                # (Cartopy turns over the image, but not this.)
                data, origin = data[::-1], "lower"
                kwargs["alpha"] = kwargs["alpha"][::-1]
            # (Or Matplotlib 3.10.0 leaves it out, unless the image is drawn at 3 times its size.)
            kwargs.setdefault("interpolation_stage", "data")
        if isinstance(ax, _GeoAxes):
            kwargs["transform"], extent = _centred_on_image(
                ax, kwargs["transform"], extent
            )
        im = ax.imshow(data, origin=origin, extent=extent, **kwargs)
        return im

    def _image(self, on_map=True):
        """How to draw the raster with ``imshow()``, which has all rows and columns the same
        distance apart: its data, the extent of the image, and a function that takes the rows and
        columns to draw from the data, or from another array for them (of transparency, say).

        Those are its own, if they are evenly spaced (see `evenly_spaced_nodes`). On a map of
        Cartopy, they are from 180 W to 180 E if it goes all the way round (see
        `_columns_from_180_west`)."""
        rows, lats = evenly_spaced_nodes(self.lats, is_longitude=False)
        columns, lons = evenly_spaced_nodes(self.lons, is_longitude=True)
        moved = None
        if on_map:
            moved, lons = _columns_from_180_west(lons)

        def take(values):
            values = values if rows is None else values[rows]
            for some_columns in (columns, moved):
                values = values if some_columns is None else values[:, some_columns]
            return values

        extent = _image_extent_of_nodes(
            (lons[0], lons[-1], np.min(lats), np.max(lats)),
            (len(lats), len(lons)),
            # (From 180 W, it is where Cartopy draws all of it.)
            on_map=on_map and moved is None,
        )
        return self.data, extent, take

    def _evenly_spaced(self) -> "Raster":
        """This raster, or one with its values at evenly spaced nodes if its own are not (see
        `evenly_spaced_nodes`), to draw with PyGMT."""
        rows, lats = evenly_spaced_nodes(self.lats, is_longitude=False)
        columns, lons = evenly_spaced_nodes(self.lons, is_longitude=True)
        if rows is None and columns is None:
            return self
        data = self.data if rows is None else self.data[rows]
        data = data if columns is None else data[:, columns]
        return self.__class__(data, lons=lons, lats=lats)

    def _reconstruct_impl(
        self,
        to_time: float,
        rotation_model: Union[_RotationModel, None] = None,
        partitioning_features: Union[_FeatureCollection, None] = None,
        *,
        fill_value: Union[float, int, str, tuple],
        threads: Union[int, None] = None,
        use_spatial_tree: bool = False,
    ) -> "Raster":
        """Reconstruct the raster from its current time to a new time.

        This is a private method and not intended to be called directly by users.
        Instead, users should call the public method :meth:`reconstruct` to reconstruct the raster data.
        The doc is provided here for developers/AI assistants who want to understand the implementation of the raster reconstruction.

        How it works, with the numbers of a regional raster from 110 to 180 E and 50 to 10 S,
        every degree, reconstructed to 60 Ma with the static polygons of Muller et al. (2019):

        A. **Which polygons might have some of this raster in them?** Those that are in the
           rectangle that it is in longitude and latitude at `from_time`, or within 0.1 degrees
           of it: 128 of 931, on 34 plates. The rest play no further part. (They could only hide
           some of it, where polygons overlap at `to_time`.)
        B. **Where can none of it have gone?** The globe is divided into blocks of 2 by 2
           degrees. For each plate that is in a block at `to_time` (or in one beside it), the
           middle of the block is rotated back to `from_time` with that plate. If it is further
           from this raster than the corners of the block are from its middle, that plate brought
           nothing to the block. Of the 16,200 blocks, 912 are left. They are in a window from 82
           to 208 E and 74 to 20 S. Longitudes are taken as a circle, that is only broken at the
           widest gap: so 180 is a column like any other, and a region across the dateline is not
           split in two.
        C. **Which nodes might have values?** Those in that window, at the spacing of this raster:
           6,985 of them.
        D. **Fill them, working backwards.** For each node: find the plate that is there at
           `to_time`, from the rotated polygons; rotate the node back to `from_time` with that
           plate; and take the value of the node of this raster nearest to there. It has none
           if it is on no plate, or was outside this raster (even if another plate, that it is on
           too, brought something there: the last polygon has it).
           (Moving the values of this raster forwards instead would leave holes and overlaps
           between its cells.)
        E. **Trim it** to the first and last rows and columns that have something: 87 to 206 E,
           and 70 to 22 S. That is 5,880 nodes, of which 2,604 have values.

        A global raster only needs step D, since the output has the nodes that it has. B and C
        only save time: with all of the globe as the window, the result is the same. (If the
        spacing divides 360 degrees, that is. If not, which nodes there are depends on the
        longitude that they start at.) So a regional raster has all that it would have as part of
        a global one, and with step A, what other polygons would hide there.

        A is :meth:`_might_be_in`. The other steps are in :meth:`_move`, which
        :meth:`rotate_reference_frames` uses too, with all of the raster on one plate. B is
        :meth:`_window_moved_to`, and what C and E need is in :mod:`gplately.lib.move_raster`.

        With `use_spatial_tree`, step D gives an output node the value of the node of this raster
        that is nearest to it once they have all moved to `to_time`, which can be on another
        plate. (The old implementation, :func:`gplately.grids.reconstruct_grid`, does that too.)

        None of this converts the raster to longitudes of -180 to 180. Rotations are in 3D, and
        sampling finds a point whichever way its longitude is written. Only finding the plate of
        a node uses the polygons' longitudes, and `_rasterise_at_nodes` has pyGPlates give those
        on the longitudes of the raster. Rows can be in either order.

        Parameters
        ----------
        to_time : float
            Time to which the data will be reconstructed.
        rotation_model : Union[pygplates.RotationModel, None], default None
            The rotation model used to reconstruct the raster data to the `to_time`.
            If None is provided, the default rotation model in self.plate_reconstruction.rotation_model will be used.
            (The one in self.plate_reconstruction is the one the raster is in at its current time.)
        partitioning_features : Union[pygplates.FeatureCollection, None], default None
            The features used to partition the raster grid and assign plate IDs, such as static polygons.
            If None is provided, the `self.plate_reconstruction.static_polygons` will be used.
        fill_value : Union[float, int, str, tuple]
            The value to be used for regions outside of the static polygons at ``to_time``.
            The fill value must have been parsed, see :meth:`_parse_fill_value`.
        threads : int, optional
            Number of threads to use with `use_spatial_tree` (all cores but two, by default).
        use_spatial_tree : bool, default False
            How an output node gets its value. By default it is rotated back to the raster's
            current time with its plate, and takes the value of the node nearest to there. If
            ``True``, it takes the value of the raster's node that is nearest to it once they
            have all moved to the new time, which can be one on another plate.

        Returns
        -------
        Raster
            The reconstructed raster. Areas outside of the partitioning polygons will be filled with invalid/default values.
        """
        from .grids._grids import _rasterise_at_nodes

        # The original time of the raster data, which is the time when the raster data was created or last reconstructed.
        from_time = self.time

        # If the intended reconstruction time is the same as the original time,
        # and no different rotation model is provided, we will not perform any reconstruction and return the raster data unchanged.
        # When user provides a different rotation model, but the same `to_time` and `from_time`,
        # it means user wants to reconstruct the raster data using a different anchor plate ID or
        # even a different compatible rotation model, we go ahead and reconstruct it.
        if rotation_model is None and math.isclose(to_time, from_time):
            warnings.warn(
                "Reconstruction time is the same as the original time and no other rotation model is provided; returning input grid unchanged",
                UserWarning,
            )
            return self.copy()

        assert (
            self.plate_reconstruction is not None
        ), "A valid PlateReconstruction object is required here!"
        if partitioning_features is None:
            partitioning_features = self.plate_reconstruction.static_polygons

        # Accept all supported forms (filenames, FeatureCollection, Feature, lists)
        # and normalize them before feature-level operations.
        partitioning_features = load_feature_collection(partitioning_features)
        if len(partitioning_features) == 0:
            raise ValueError(
                "There are no partitioning features to reconstruct the raster with (see the log for any problem reading them)."
            )
        polygons, plate_ids = self._get_partitioning_polygons(
            partitioning_features, from_time, to_time
        )
        # (The nodes of a global raster stay where they are, so they can be anywhere. Those of
        # a regional one move to others at the same spacing.)
        if not self.is_global():
            might_be_in = self._might_be_in(polygons)
            polygons = [polygons[index] for index in might_be_in]
            plate_ids = [plate_ids[index] for index in might_be_in]
        # The parts of the raster that move are its plates.
        plates, plate_of_polygon = np.unique(
            np.array(plate_ids, dtype=int), return_inverse=True
        )
        rotations = [
            self._get_plate_rotation(int(plate_id), from_time, to_time, rotation_model)
            for plate_id in plates
        ]
        moved_polygons = [
            rotations[plate] * polygon
            for plate, polygon in zip(plate_of_polygon, polygons)
        ]
        lons, lats, rows, columns, _, values = self._move(
            rotations, moved_polygons, plate_of_polygon
        )
        if len(rows) == 0:
            logger.warning(
                f"The reconstructed raster has no values: none of the raster is on a partitioning polygon at both {from_time} and {to_time} Ma (or too little to reach a node)."
            )
        elif use_spatial_tree:
            # Not those of the nodes nearest to where each came from, but of the nodes that are
            # nearest to it once they have moved. (If any are on the polygons.)
            nearest_moved = self._nearest_moved_values(
                _rasterise_at_nodes(
                    polygons, plate_of_polygon, self.lons, self.lats, -1, np.int32
                ),
                rotations,
                lons[columns],
                lats[rows],
                threads,
            )
            values = values if nearest_moved is None else nearest_moved

        # The interpolated values may contain a few old fill value, which is a tiny problem by itself(just a small number near the polgyon boundaries).
        # However, the issue will be amplified when use the method `Raster.fill_gaps()` to fill the gaps in the raster, which will propagate the old fill value to a much larger area.
        # We need to replace the old fill value with the new fill value.
        if self.fill_value is not None and self.fill_value != fill_value:
            logger.debug(
                f"Replacing fill value {self.fill_value} with new fill value {fill_value}."
            )
            Raster._replace_values(values, self.fill_value, fill_value)

        # Preserve trailing dimensions (eg RGB/RGBA channels) so per-cell assignment
        # accepts vector pixel values from multiband source rasters.
        output_data = np.full(
            (len(lats), len(lons)) + self.data.shape[2:],
            fill_value,
            dtype=self.data.dtype,
        )
        output_data[rows, columns] = values

        ret_raster_obj = Raster(output_data, time=to_time, lons=lons, lats=lats)
        ret_raster_obj.plate_reconstruction = copy.copy(self.plate_reconstruction)
        if rotation_model is not None:
            ret_raster_obj.plate_reconstruction.rotation_model = rotation_model
        ret_raster_obj.fill_value = fill_value
        return ret_raster_obj

    def _move(self, rotations, moved_polygons=None, part_of_polygon=None):
        """Move parts of the raster, each with a rotation of its own, and find what is at the
        nodes of the raster they make. See :meth:`_reconstruct_impl` for how.

        Parameters
        ----------
        rotations : list of pygplates.FiniteRotation
            That of each part.
        moved_polygons : list of pygplates.PolygonOnSphere, optional
            What each part is in once it has moved. (All of the raster is one part, without.)
        part_of_polygon : sequence of int, optional
            The index of the part (and so in `rotations`) of each of `moved_polygons`.

        Returns
        -------
        lons, lats : 1-D arrays
            The longitudes and latitudes of the raster they make: those of this one, if it is
            global, or if nothing is at any node.
        rows, columns : 1-D arrays
            Of the nodes that something is at.
        parts : 1-D array
            The part that is at each.
        values : array
            The value at each: of the node of this raster nearest to where it came from.
        """
        from .grids._grids import _rasterise_at_nodes

        lons, lats = self.lons, self.lats
        is_regional = not self.is_global()
        if is_regional:
            window = self._window_moved_to(rotations, moved_polygons, part_of_polygon)
            if window is not None:
                lons, lats = nodes_within(lons, lats, window)
            if window is None or len(lons) == 0 or len(lats) == 0:
                nowhere = np.empty(0, dtype=int)
                return (
                    *(self.lons, self.lats),
                    *(nowhere, nowhere, nowhere),
                    self.data[:0, 0],
                )

        if moved_polygons is None:
            part_at_node = np.zeros((len(lats), len(lons)), dtype=np.int32)
        else:
            part_at_node = _rasterise_at_nodes(
                moved_polygons, part_of_polygon, lons, lats, -1, np.int32
            )
        rows, columns = np.nonzero(part_at_node != -1)
        parts = part_at_node[rows, columns]
        values, _, outside = self._sample(
            *rotate_points(
                lons[columns],
                lats[rows],
                parts,
                [rotation.get_inverse() for rotation in rotations],
            ),
            order=0,
        )
        # Only what came from inside this raster.
        rows, columns, parts, values = (
            of_node[~outside] for of_node in (rows, columns, parts, values)
        )
        if len(rows) == 0:
            return self.lons, self.lats, rows, columns, parts, values
        if is_regional:
            lons, lats, rows, columns = fitted(
                lons, lats, rows, columns, self.lons, self.lats
            )
        return lons, lats, rows, columns, parts, values

    def _window_moved_to(self, rotations, moved_polygons, part_of_polygon):
        """The west, east, south and north edges of a window that has everywhere that `_move`
        (whose arguments these are) moves something of this regional raster to.

        It has more than that, but never less: it is what is left of the globe after ruling out
        blocks of it that nothing can have moved to. None if that is all of them.
        """
        window = (-180.0, 180.0, -90.0, 90.0)
        while True:
            is_possible = self._blocks_moved_to(
                window, rotations, moved_polygons, part_of_polygon
            )
            west, east, south, north = window
            num_rows, num_columns = is_possible.shape
            width, height = (east - west) / num_columns, (north - south) / num_rows
            if not is_possible.any():
                return None

            used_rows = np.flatnonzero(is_possible.any(axis=1))
            used_columns = is_possible.any(axis=0)
            if east - west >= 360.0 - 1e-6:
                first, gap = widest_gap(used_columns)
                last = first + num_columns - gap - 1
            else:
                first, last = np.flatnonzero(used_columns)[[0, -1]]
            window = (
                west + width * first,
                west + width * (last + 1),
                max(south + height * used_rows[0], -90.0),
                min(south + height * (used_rows[-1] + 1), 90.0),
            )
            # Again with the blocks of that, if it has a lot of nodes and is getting smaller.
            size = (window[1] - window[0]) * (window[3] - window[2])
            num_nodes = size / (spacing_of(self.lons) * spacing_of(self.lats))
            if num_nodes < _MANY_NODES or size > 0.5 * (east - west) * (north - south):
                return window

    def _blocks_moved_to(self, window, rotations, moved_polygons, part_of_polygon):
        """Which of the 90 rows and 180 columns of blocks of a window might have something of this
        raster in them, once `_move` has moved it."""
        num_rows, num_columns = 90, 180
        west, east, south, north = window
        width, height = (east - west) / num_columns, (north - south) / num_rows
        block_lons = west + width * (np.arange(num_columns) + 0.5)
        block_lats = south + height * (np.arange(num_rows) + 0.5)
        is_possible = np.zeros((num_rows, num_columns), dtype=bool)
        for part, has_part in self._blocks_with_parts(
            window, len(rotations), moved_polygons, part_of_polygon
        ):
            # A block can have something if its middle came from no further from this raster
            # than the corners of the block are from the middle.
            rows, columns = np.nonzero(has_part & ~is_possible)
            is_possible[rows, columns] = in_or_near(
                *rotate_points(
                    block_lons[columns],
                    block_lats[rows],
                    np.zeros(len(rows), dtype=int),
                    [rotations[part].get_inverse()],
                ),
                self._outer_edges(),
                1.01 * np.hypot(0.5 * width, 0.5 * height),
            )
        return is_possible

    def _outer_edges(self):
        """West, east, south and north edges that a point has to be within to be in this raster:
        a little more than half a cell from its nodes (half the mean spacing, if they are not
        evenly spaced: see `_sample`), or at a pole if there is less than a cell between it and
        the last row.
        """
        half_lon, half_lat = (
            0.55 * spacing_of(coords) for coords in (self.lons, self.lats)
        )
        south, north = np.min(self.lats), np.max(self.lats)
        return (
            np.min(self.lons) - half_lon,
            np.max(self.lons) + half_lon,
            -90.0 if south - 2.0 * half_lat < -90.0 else south - half_lat,
            90.0 if north + 2.0 * half_lat > 90.0 else north + half_lat,
        )

    def _might_be_in(self, polygons):
        """The indices of the polygons that some of this regional raster might be in: all that it
        is, and those within 0.1 degrees of it."""
        west, east, south, north = self._outer_edges()
        middle = 0.5 * (west + east)
        turns = 360.0 * np.ceil((middle - 180.0) / 360.0)
        # (In longitude and latitude, in which the raster is a rectangle.)
        shapes = pygplates_to_shapely(
            list(polygons), central_meridian=middle - turns, tessellate_degrees=0.1
        )
        rectangle = _prepared(
            _box(west - turns - 0.1, south - 0.1, east - turns + 0.1, north + 0.1)
        )
        return [
            index for index, shape in enumerate(shapes) if rectangle.intersects(shape)
        ]

    @staticmethod
    def _blocks_with_parts(window, num_parts, moved_polygons, part_of_polygon):
        """Yield each part (its index) with which of the 90 rows and 180 columns of blocks of a
        window have some of it in them, or in a block beside them."""
        num_rows, num_columns = 90, 180
        if moved_polygons is None:
            for part in range(num_parts):
                yield part, np.ones((num_rows, num_columns), dtype=bool)
            return

        west, east, south, north = window
        middle = 0.5 * (west + east)
        turns = 360.0 * np.ceil((middle - 180.0) / 360.0)
        shapes = pygplates_to_shapely(
            list(moved_polygons),
            central_meridian=middle - turns,
            tessellate_degrees=0.5,
        )
        transform = _from_bounds(
            west - turns, south, east - turns, north, num_columns, num_rows
        )
        goes_round = east - west >= 360.0 - 1e-6
        for part in range(num_parts):
            has_part = np.flipud(
                _rasterize(
                    [
                        shape
                        for shape, its_part in zip(shapes, part_of_polygon)
                        if its_part == part
                    ],
                    out_shape=(num_rows, num_columns),
                    transform=transform,
                    all_touched=True,
                    dtype=np.uint8,
                )
            )
            yield part, maximum_filter(
                has_part, size=3, mode=("nearest", "wrap" if goes_round else "nearest")
            ).astype(bool)

    def _get_partitioning_polygons(
        self, partitioning_features, from_time: float, to_time: float
    ) -> Tuple[List[_PolygonOnSphere], List[int]]:
        """The partitioning polygons at `from_time` of the features valid at both `from_time`
        and `to_time`, and their plate IDs."""
        assert self.plate_reconstruction is not None
        features = [
            feature
            for feature in partitioning_features
            if feature.is_valid_at_time(from_time) and feature.is_valid_at_time(to_time)
        ]
        if from_time > 0.0:
            reconstructed: list = []
            pygplates.reconstruct(  # type: ignore
                features,
                self.plate_reconstruction.rotation_model,
                reconstructed,
                from_time,
            )
            geometries = [
                (rfg.get_reconstructed_geometry(), rfg.get_feature())
                for rfg in reconstructed
            ]
        else:
            # At 0 Ma they are where they are in the features.
            geometries = [
                (geometry, feature)
                for feature in features
                for geometry in feature.get_all_geometries()
            ]
        geometries = [
            (geometry, feature)
            for geometry, feature in geometries
            if isinstance(geometry, _PolygonOnSphere)
        ]
        return (
            [geometry for geometry, _ in geometries],
            [feature.get_reconstruction_plate_id() for _, feature in geometries],
        )

    def _get_plate_rotation(
        self,
        plate_id: int,
        from_time: float,
        to_time: float,
        rotation_model: Union[_RotationModel, None],
    ) -> _FiniteRotation:
        """The rotation of a plate from `from_time` to `to_time`, in the rotation model of this
        raster at `from_time` and in `rotation_model` (if it is not None) at `to_time`.
        """
        assert self.plate_reconstruction is not None
        original_model = self.plate_reconstruction.rotation_model
        if rotation_model is None or rotation_model is original_model:
            rotation = original_model.get_rotation(
                to_time=float(to_time),
                moving_plate_id=plate_id,
                from_time=float(from_time),
            )
        else:
            # From `from_time` to present day with the original model,
            # then from present day to `to_time` with the provided model.
            rotation = rotation_model.get_rotation(
                to_time=float(to_time), moving_plate_id=plate_id, from_time=0.0
            )
            if not math.isclose(from_time, 0.0):
                rotation = rotation * original_model.get_rotation(
                    to_time=0.0,
                    moving_plate_id=plate_id,
                    from_time=float(from_time),
                )
        if not isinstance(rotation, _FiniteRotation):
            raise ValueError(f"No rotation found for plate ID: {plate_id}")
        return rotation

    def _nearest_moved_values(self, parts, rotations, lons, lats, threads):
        """The values at points of the raster's nodes nearest to them, once each node has moved
        by the rotation of its part (see :mod:`gplately.lib.move_raster`). Or None if none is in
        a part."""
        if threads is None:
            # leave 2 cores for other tasks
            threads = max(cpu_count() - 2, 1)
        elif isinstance(threads, str):
            if threads.lower() not in ("all", "max"):
                raise ValueError(f"Invalid `threads` value: {threads}")
            threads = cpu_count()
        threads = max(int(threads), 1)
        rows, columns = np.nonzero(parts != -1)
        if len(rows) == 0:
            # The parts are smaller than its cells, and between its nodes.
            return None
        moved_lons, moved_lats = rotate_points(
            self.lons[columns], self.lats[rows], parts[rows, columns], rotations
        )
        tree = _cKDTree(
            np.atleast_2d(self._lat_lon_to_vector(moved_lats, moved_lons, degrees=True))
        )
        _, nearest = tree.query(
            np.atleast_2d(self._lat_lon_to_vector(lats, lons, degrees=True)),
            k=1,
            workers=threads,
        )
        return self.data[rows[nearest], columns[nearest]]

    def _query_by_KDTree(
        self,
        lons: np.ndarray,
        lats: np.ndarray,
        region_of_interest: float = np.inf,
        pointwise: bool = True,
    ):
        """Given a list of location coordinates, return the nearest valid raster values at these locations.
        If `region_of_interest` is given, don't consider the cells out of the region of interest.

        Parameters
        ----------
        lons: list
            a list of longitudes of the location coordinates
        lats: list
            a list of latitude of the location coordinates
        region_of_interest: float
            the radius of the region of interest in km. This is the great arch length.
        pointwise : bool
            If True (default), `lons`/`lats` are treated as paired query
            points (lons[i], lats[i]) — e.g. sampling at scattered station
            locations. Output shape: (N,) or (N, C).

            If False, `lons`/`lats` define a new rectangular grid (outer
            product) — e.g. resampling the whole image onto a new lat/lon
            mesh. Output shape: (len(lats), len(lons)) or
            (len(lats), len(lons), C).

        Returns
        -------
        list
            a list of grid values for the given locations.
        """

        lons_arr = np.asarray(lons, dtype=float)
        lats_arr = np.asarray(lats, dtype=float)

        if pointwise:
            if lons_arr.shape != lats_arr.shape:
                raise ValueError(
                    "lons and lats must have the same shape for pointwise query"
                )
            output_shape = (lons_arr.size,)
            query_lons = lons_arr.ravel()
            query_lats = lats_arr.ravel()
        else:
            if lons_arr.ndim != 1 or lats_arr.ndim != 1:
                raise ValueError(
                    "When pointwise is False, lons and lats must be 1D arrays."
                )
            output_shape = (lats_arr.size, lons_arr.size)
            lon_array, lat_array = np.meshgrid(lons_arr, lats_arr)
            query_lons = lon_array.ravel()
            query_lats = lat_array.ravel()

        result_dtype = np.result_type(self.data.dtype, float)

        if self._spatial_cKDTree is None or self._spatial_cKDTree_values is None:
            # The tree has not been built yet. Build the spatial tree.
            masked_data = np.ma.asarray(self.masked_data)
            mask = np.ma.getmaskarray(masked_data)

            if masked_data.ndim == 2:
                valid_mask = ~mask
            else:
                valid_mask = ~np.any(mask, axis=2)

            if not np.any(valid_mask):
                empty_shape = output_shape
                if self.data.ndim == 3:
                    empty_shape = empty_shape + (self.data.shape[2],)
                return np.full(empty_shape, np.nan, dtype=result_dtype)

            lon_grid, lat_grid = np.meshgrid(self.lons, self.lats)
            valid_grid_points = self._lat_lon_to_vector(
                lat_grid[valid_mask], lon_grid[valid_mask], degrees=True
            )
            valid_grid_points = np.atleast_2d(valid_grid_points)
            self._spatial_cKDTree = _cKDTree(valid_grid_points)
            self._spatial_cKDTree_values = np.asarray(self.data)[valid_mask]

        query_points = self._lat_lon_to_vector(query_lats, query_lons, degrees=True)

        if region_of_interest < 0:
            raise ValueError("region_of_interest must be non-negative.")

        distance_upper_bound = np.inf
        if np.isfinite(region_of_interest):
            distance_upper_bound = 2 * math.sin(
                region_of_interest
                / pygplates.Earth.mean_radius_in_kms  # pyright: ignore[reportAttributeAccessIssue]
                / 2.0
            )

        _, indices = self._spatial_cKDTree.query(
            query_points, k=1, distance_upper_bound=distance_upper_bound
        )
        indices = np.asarray(indices, dtype=np.int_)
        if indices.ndim == 0:
            indices = indices.reshape(1)
        values = self._spatial_cKDTree_values
        assert values is not None

        valid_hits = indices < len(values)

        if values.ndim == 1:
            result = np.full(indices.shape, np.nan, dtype=result_dtype)
            result[valid_hits] = values[indices[valid_hits]]
            return result.reshape(output_shape)

        channel_count = values.shape[1]
        result = np.full((indices.size, channel_count), np.nan, dtype=result_dtype)
        result[valid_hits] = values[indices[valid_hits]]
        return result.reshape(output_shape + (channel_count,))

    def _get_rotation_model_with_a_different_default_anchor_plate_id(
        self, anchor_plate_id: int
    ) -> Union[_RotationModel, None]:
        """Check if the specified anchor plate id is different from the default anchor plate id in the current rotation model.
        If they are different, create and return a new rotation model with the specified default anchor plate id.
        Otherwise, return None."""
        assert (
            self.plate_reconstruction and self.plate_reconstruction.rotation_model
        ), "The self.plate_reconstruction.rotation_model must be valid here!"
        if (
            anchor_plate_id
            != self.plate_reconstruction.rotation_model.get_default_anchor_plate_id()
        ):
            return _RotationModel(
                self.plate_reconstruction.rotation_model,
                default_anchor_plate_id=anchor_plate_id,
            )
        return None

    def _validate_fill_gaps_data(self, data: np.ndarray) -> bool:
        if data.ndim == 2:
            return False
        if data.ndim == 3 and data.shape[2] in (3, 4):
            return True
        raise ValueError(
            "fill_gaps supports either 2D scalar rasters or 3D RGB/RGBA rasters."
        )

    def _build_fill_gaps_valid_mask(
        self,
        data: np.ndarray,
        *,
        is_image: bool,
        valid_mask,
        invalid_value,
    ) -> np.ndarray:
        ny, nx = data.shape[:2]
        finite_mask = np.isfinite(data).all(axis=2) if is_image else np.isfinite(data)

        invalid_mask = np.zeros((ny, nx), dtype=bool)
        if invalid_value is not None:
            if is_image:
                invalid_arr = np.asarray(invalid_value)
                if invalid_arr.ndim == 0:
                    invalid_mask = np.all(data == invalid_arr.item(), axis=2)
                else:
                    invalid_arr = invalid_arr.ravel()
                    if invalid_arr.size != data.shape[2]:
                        raise ValueError(
                            "For RGB/RGBA rasters, invalid_value must be a scalar "
                            "or have one value per channel."
                        )
                    invalid_mask = np.all(
                        data == invalid_arr.reshape((1, 1, -1)), axis=2
                    )
            else:
                invalid_mask = data == invalid_value

        inferred_valid_mask = finite_mask & (~invalid_mask)
        if valid_mask is None:
            return inferred_valid_mask

        user_valid_mask = np.asarray(valid_mask, dtype=bool)
        if user_valid_mask.shape != (ny, nx):
            raise ValueError(
                f"valid_mask shape mismatch: expected {(ny, nx)}, got {user_valid_mask.shape}."
            )
        return user_valid_mask & inferred_valid_mask

    def _fill_gaps_with_gmt(
        self,
        data: np.ndarray,
        gap_mask: np.ndarray,
        is_image: bool,
        method,
    ) -> np.ndarray:
        if is_image:
            raise ValueError("use_gmt=True is only supported for 2D scalar rasters.")

        try:
            import pygmt
        except Exception as exc:
            raise ImportError(
                "PyGMT is required when use_gmt=True, but it could not be imported."
            ) from exc

        gmt_fill = getattr(pygmt, "grdfill", None)
        if gmt_fill is None:
            gmt_fill = getattr(pygmt, "fillgrd", None)
        if gmt_fill is None:
            raise AttributeError(
                "PyGMT does not provide grdfill/fillgrd in this environment."
            )

        method_l = str(method).lower()
        from packaging.version import parse as _parse_version

        if _parse_version(pygmt.__version__) < _parse_version("0.16.0"):
            fill_option_map = {
                "nearest": {"neighborfill": True},
                "linear": {"splinefill": True},
                "cubic": {"splinefill": True},
                "spline": {"splinefill": True},
            }
        else:
            fill_option_map = {
                "nearest": {"neighbor_fill": True},
                "linear": {"spline_fill": True},
                "cubic": {"spline_fill": True},
                "spline": {"spline_fill": True},
            }
        fill_kwargs = fill_option_map.get(method_l)
        if fill_kwargs is None:
            raise ValueError(
                "Unsupported method for use_gmt=True. "
                "Use one of: nearest, linear, cubic, spline."
            )

        gmt_input = np.asarray(data, dtype=np.float64).copy()
        gmt_input[gap_mask] = np.nan
        gmt_grid = xr.DataArray(
            gmt_input,
            dims=("lat", "lon"),
            coords={"lat": self.lats, "lon": self.lons},
            name=self._data_var_name if self._data_var_name else "z",
        )

        try:
            gmt_filled = gmt_fill(grid=gmt_grid, **fill_kwargs)
        except TypeError:
            legacy_mode_map = {
                "nearest": "n",
                "linear": "s",
                "cubic": "s",
                "spline": "s",
            }
            gmt_filled = gmt_fill(grid=gmt_grid, mode=legacy_mode_map[method_l])

        filled_data = np.asarray(data, dtype=np.float64).copy()
        gmt_filled = np.asarray(gmt_filled)
        filled_data[gap_mask] = gmt_filled[gap_mask]
        return filled_data

    def _fill_gaps_with_griddata(
        self,
        data: np.ndarray,
        gap_mask: np.ndarray,
        effective_valid_mask: np.ndarray,
        is_image: bool,
        method,
    ) -> np.ndarray:
        @functools.cache
        def nearest_cells():
            # The nearest valid cell to each cell, or None if the grid isn't uniformly spaced. Worked out only when
            # needed (for "nearest", and for any gaps "linear" or "cubic" leave): on a large grid it takes memory.
            return self._nearest_valid_cells(gap_mask)

        if method != "nearest" or nearest_cells() is None:
            lon_grid, lat_grid = np.meshgrid(self.lons, self.lats)
            valid_points = np.column_stack(
                (lon_grid[effective_valid_mask], lat_grid[effective_valid_mask])
            )

        from scipy.interpolate import griddata

        def nearest(values):
            if nearest_cells() is not None:
                return values[nearest_cells()]
            return griddata(
                valid_points,
                values[effective_valid_mask],
                (lon_grid, lat_grid),
                method="nearest",
            )

        def interpolate(values):
            if method == "nearest":
                return nearest(values)
            interpolated = griddata(
                valid_points,
                values[effective_valid_mask],
                (lon_grid, lat_grid),
                method=method,
            )
            if np.any(np.isnan(interpolated[gap_mask])):
                interpolated = np.where(
                    np.isnan(interpolated), nearest(values), interpolated
                )
            return interpolated

        filled_data = np.asarray(data, dtype=np.float64).copy()
        if is_image:
            for channel_idx in range(data.shape[2]):
                filled_data[:, :, channel_idx][gap_mask] = interpolate(
                    data[:, :, channel_idx]
                )[gap_mask]
        else:
            filled_data[gap_mask] = interpolate(data)[gap_mask]

        return filled_data

    def _nearest_valid_cells(self, gap_mask: np.ndarray):
        """Return the (row, column) indices of the valid cell nearest to each cell, or None if the grid isn't uniform.

        A valid cell is its own nearest. Distance is measured in degrees of longitude and latitude, as
        ``scipy.interpolate.griddata(method="nearest")`` measures it, so only a cell with two equally near valid cells
        may get a different one. It is much faster than ``griddata``, which queries a k-d tree with every cell.
        """
        spacing = []
        for coords in (self.lats, self.lons):
            steps = np.diff(np.asarray(coords, dtype=np.float64))
            if steps.size == 0:
                spacing.append(
                    1.0
                )  # only one row or column, so its spacing doesn't matter
                continue
            if not np.allclose(steps, steps[0], rtol=1e-6, atol=0):
                return None
            spacing.append(abs(steps[0]))
        if np.isclose(spacing[0], spacing[1], rtol=1e-6, atol=0):
            # Equal spacing: measure in cells. The nearest cells are the same, and ties are resolved as GPlately 2.0's
            # fill_NaNs() resolved them (distances scaled by the spacing can round differently).
            spacing = None
        indices = distance_transform_edt(
            gap_mask, sampling=spacing, return_distances=False, return_indices=True
        )
        return tuple(indices)  # type: ignore

    def _fill_gaps_with_spatial_tree(
        self,
        data: np.ndarray,
        gap_mask: np.ndarray,
        effective_valid_mask: np.ndarray,
    ) -> np.ndarray:
        if not np.any(gap_mask):
            return np.asarray(data, dtype=np.float64).copy()

        lon_grid, lat_grid = np.meshgrid(self.lons, self.lats)
        query_lons = lon_grid[gap_mask]
        query_lats = lat_grid[gap_mask]

        old_data_mask = self._data_mask
        old_tree = self._spatial_cKDTree
        old_tree_values = self._spatial_cKDTree_values
        try:
            invalid_mask = ~effective_valid_mask
            if data.ndim == 3:
                invalid_mask = np.repeat(
                    invalid_mask[:, :, np.newaxis], data.shape[2], axis=2
                )

            self._data_mask = invalid_mask
            self._spatial_cKDTree = None
            self._spatial_cKDTree_values = None

            sampled = self._query_by_KDTree(
                query_lons,
                query_lats,
                region_of_interest=np.inf,
                pointwise=True,
            )
        finally:
            self._data_mask = old_data_mask
            self._spatial_cKDTree = old_tree
            self._spatial_cKDTree_values = old_tree_values

        filled_data = np.asarray(data, dtype=np.float64).copy()
        filled_data[gap_mask] = sampled
        return filled_data

    def _get_valid_reconstruction_time(self, new_time) -> float:
        """Validate the new reconstruction time and return it as a float.
        Raise a ValueError if the new reconstruction time is invalid (e.g., negative or not a number).
        """
        try:
            new_time_f = float(new_time)
        except ValueError:
            raise ValueError(
                f"Invalid reconstruction time: {new_time}. Must be a number that is not negative."
            )
        if new_time_f < 0.0:
            raise NegativeReconstructionTime(new_time_f)
        return new_time_f

    def _copy_from_other(self, other: "Raster"):
        _other_dict = other.__dict__.copy()
        _other_dict.pop("_plate_reconstruction", None)

        self.__dict__.update(_other_dict)

        self.data = other.data.copy()
        self.lons = other.lons.copy()
        self.lats = other.lats.copy()
        self._plate_reconstruction = copy.copy(other.plate_reconstruction)

    def _load_data_from_file(self, filename):
        """Load raster data from a file, such as a NetCDF file or an image file.

        Parameters
        ----------
        filename : str
            The path to the file containing the raster data.

        Raises
        ------
        FileNotFoundError
            If the specified file does not exist.
        ValueError
            If the file format is not supported or if there is an error reading the file.
        """
        if not Path(filename).is_file():
            raise FileNotFoundError(
                f"Raster._load_data_from_file(): File not found: {filename}."
            )

        x_data_array = load_data_array_from_netcdf(
            filename, self._data_var_name, (self._lon_name, self._lat_name)
        )
        self._load_data_from_data_array(x_data_array)
        self._filename = filename

        if self._lons is None or self._lats is None:
            logger.warning(
                f"Raster._load_data_from_file(): Could not find longitude and latitude coordinates in the file: {filename}."
                + f"The coordinate names in the file are {list(x_data_array.coords.keys())}."
            )

    def _names_of_coordinates(self, x_data_array: xr.DataArray):
        """The names of the longitudes and latitudes of a DataArray: None for one it has not got."""

        def first_of(common_names):
            # (Not those of a single value, or of each cell.)
            names = {
                str(name).lower(): name
                for name, coord in x_data_array.coords.items()
                if coord.ndim == 1
            }
            return next((names[name] for name in common_names if name in names), None)

        lon_name = first_of(LONGITUDE_NAMES)
        lat_name = first_of(LATITUDE_NAMES)
        if self._lon_name in x_data_array.coords:
            lon_name = self._lon_name
        if self._lat_name in x_data_array.coords:
            lat_name = self._lat_name
        return lon_name, lat_name

    def _load_data_from_data_array(self, x_data_array: xr.DataArray):
        """Load raster data from an xarray DataArray."""
        # get the lons and lats
        lon_name, lat_name = self._names_of_coordinates(x_data_array)
        lon_dims, lat_dims = (
            () if name is None else x_data_array.coords[name].dims
            for name in (lon_name, lat_name)
        )
        if len(lon_dims) == len(lat_dims) == 1 and lon_dims != lat_dims:
            # The rows are latitudes, whichever way round the data has them.
            x_data_array = x_data_array.transpose(*lat_dims, *lon_dims, ...)
        if lon_name is not None:
            self._lons = x_data_array.coords[lon_name].to_numpy()
        if lat_name is not None:
            self._lats = x_data_array.coords[lat_name].to_numpy()
        # get the data
        self._data = x_data_array.to_numpy()
        if np.issubdtype(self._data.dtype, np.floating):
            from .grids._grids import _is_missing_value

            # (What xarray leaves: those that are not exactly the file's missing value.)
            missing = _is_missing_value(
                self._data, {**x_data_array.attrs, **x_data_array.encoding}
            )
            if missing.any():
                self._data = np.where(missing, np.nan, self._data)

    def _handle_deprecated_args(self, data, plate_reconstruction, kwargs):
        _data = data
        _plate_reconstruction = plate_reconstruction

        if not plate_reconstruction and "PlateReconstruction_object" in kwargs.keys():
            warnings.warn(
                "`PlateReconstruction_object` keyword argument is deprecated, use `plate_reconstruction` instead",
                DeprecationWarning,
            )
            _plate_reconstruction = kwargs.pop("PlateReconstruction_object")

        if "filename" in kwargs.keys() and "array" in kwargs.keys():
            raise TypeError(
                "The `filename` and `array` arguments are mutually exclusive and both are deprecated. Use `data` instead."
            )

        if data is None and "filename" in kwargs.keys():
            warnings.warn(
                "The `filename` keyword argument is deprecated, use `data` instead",
                DeprecationWarning,
            )
            _data = kwargs.pop("filename")

        if data is None and "array" in kwargs.keys():
            warnings.warn(
                "The `array` keyword argument is deprecated, use `data` instead",
                DeprecationWarning,
            )
            _data = kwargs.pop("array")

        for key in kwargs.keys():
            raise TypeError(
                f"Raster.__init__() got an unexpected keyword argument '{key}'."
            )

        return _data, _plate_reconstruction

    def _lat_lon_to_vector(self, lat, lon, degrees=False):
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

    def _invalidate_spatial_cache(self):
        self._data_mask = None
        self._spatial_cKDTree = None
        self._spatial_cKDTree_values = None

    def _is_a_common_name_for_longitude(self, name: str) -> bool:
        """Return True if the `name` parameter is a possible common name for longitude."""
        return name.lower() in LONGITUDE_NAMES

    def _is_a_common_name_for_latitude(self, name: str) -> bool:
        """Return True if the `name` parameter is a possible common name for latitude."""
        return name.lower() in LATITUDE_NAMES

    def _parse_fill_value(self, fill_value):
        """Normalize ``fill_value`` to match raster dimensionality and dtype.

        Rules
        -----
        - 2D rasters return a scalar.
        - 3D rasters return a tuple with one value per channel.
        - ``None`` chooses a dtype-aware default:
        - 2D integer: dtype minimum (signed) or maximum (unsigned)
        - 2D boolean: ``False``
        - 2D float/complex: ``np.nan``
        - 3D integer: all zeros
        - 3D float/complex: all zeros as float
        - Color strings (for example ``"black"`` or ``"#ff0000"``) are
        supported for 3D rasters only and converted through RGBA.
        - For RGBA rasters, RGB input is accepted and an opaque alpha is appended.
        - For 3D rasters, scalar numeric input is broadcast to all channels.

        Parameters
        ----------
        fill_value : scalar, str, sequence, or None
            Fill value provided by caller.

        Returns
        -------
        scalar or tuple
            Scalar for 2D rasters, tuple for 3D rasters.

        Raises
        ------
        ValueError
            If dimensionality is unsupported, the value shape is invalid,
            or conversion to target dtype is impossible.
        TypeError
            If a color string is supplied for a 2D raster.
        """
        grid = self.data
        dtype = grid.dtype
        kind = dtype.kind

        if grid.ndim not in (2, 3):
            raise ValueError(
                f"Unsupported raster dimensionality {grid.ndim}; expected 2D or 3D data."
            )

        n_channels = 1 if grid.ndim == 2 else int(grid.shape[2])

        # --- single source of truth for casting a scalar into the raster's dtype ---
        def _coerce_scalar(value):
            if kind == "b":
                return bool(value)

            if kind in ("i", "u"):
                if isinstance(value, numbers.Real) and not math.isfinite(value):
                    raise ValueError(
                        f"Non-finite fill_value {value!r} is not allowed for integer dtype {dtype}."
                    )
                info = np.iinfo(dtype)
                ivalue = int(np.rint(float(value)))
                return int(np.clip(ivalue, info.min, info.max))

            if kind == "f":
                return float(value)

            raise ValueError(f"Unsupported dtype for fill_value normalization: {dtype}")

        # --- normalize any array-like into exactly `n` coerced values ---
        def _coerce_sequence(
            values, n, *, allow_broadcast=True, allow_rgb_to_rgba=False
        ):
            arr = np.asarray(values).ravel()

            if allow_rgb_to_rgba and n == 4 and arr.size == 3:
                alpha = np.iinfo(dtype).max if kind in ("i", "u") else 1.0
                arr = np.append(arr, alpha)
            elif allow_broadcast and arr.size == 1:
                arr = np.repeat(arr, n)

            if arr.size != n:
                raise ValueError(
                    f"Shape mismatch: fill_value size {arr.size}, expected {n}, "
                    f"grid shape {grid.shape}."
                )

            return tuple(_coerce_scalar(v) for v in arr)

        # --- None: dtype-aware default ---
        if fill_value is None:
            if grid.ndim == 2:
                if kind == "i":
                    return np.iinfo(dtype).min
                if kind == "u":
                    return np.iinfo(dtype).max
                if kind == "b":
                    return False  # (NaN would be True)
                return np.nan  # float/complex
            base = 0 if kind in ("i", "u", "b") else 0.0
            return tuple([base] * n_channels)

        # --- color string: only valid for 3D (RGB/RGBA) rasters ---
        if isinstance(fill_value, str):
            if grid.ndim == 2:
                raise TypeError(f"Invalid fill_value for 2D grid: {fill_value!r}")
            if kind == "c":
                raise ValueError(
                    "Complex raster dtypes are not supported for fill_value normalization."
                )

            import matplotlib.colors

            try:
                rgba = matplotlib.colors.to_rgba(fill_value)  # 4 floats in [0, 1]
            except ValueError as exc:
                raise ValueError(
                    f"Invalid color specification: {fill_value!r}"
                ) from exc

            # Scale [0, 1] floats up to dtype range before coercing (uint8 "blue"
            # should become (0, 0, 255, 255), not (0., 0., 1., 1.)).
            if kind in ("i", "u"):
                scale = np.iinfo(dtype).max
                rgba = [v * scale for v in rgba]

            return _coerce_sequence(
                rgba[:n_channels], n_channels, allow_broadcast=False
            )

        if kind == "c":
            raise ValueError(
                "Complex raster dtypes are not supported for fill_value normalization."
            )

        # --- 2D: must reduce to a single scalar ---
        if grid.ndim == 2:
            if np.isscalar(fill_value):
                return _coerce_scalar(fill_value)
            return _coerce_sequence(fill_value, 1, allow_broadcast=False)[0]

        # --- 3D: broadcast scalar, or match/expand a sequence ---
        if np.isscalar(fill_value):
            return _coerce_sequence(
                [fill_value] * n_channels, n_channels, allow_broadcast=False
            )

        return _coerce_sequence(
            fill_value, n_channels, allow_broadcast=True, allow_rgb_to_rgba=True
        )

    def _validate_data(self):
        _data = self.data
        assert isinstance(_data, np.ndarray), "Raster data must be a numpy ndarray"

        _ndim = np.ndim(_data)
        _shape = np.shape(_data)
        if _ndim not in (2, 3):
            # ndim == 2: greyscale image/grid
            # ndim == 3: colour RGB(A) image
            raise ValueError(
                f"Raster data must be 2D or 3D, but got {_ndim}D with shape {_shape}"
            )
        if _ndim == 3 and _shape[2] not in (3, 4):
            # shape[2] == 3: colour image (RGB)
            # shape[2] == 4: colour image w/ transparency (RGBA)
            raise ValueError(
                f"Image data must have 3 (RGB) or 4 (RGBA) channels, but got {_shape[2]} channels"
            )
        if _data.ndim == 3:
            # data is an RGB(A) image
            _dtype = _data.dtype
            if _dtype.kind == "i":
                _data = _data.astype("u1")
                _dtype = _data.dtype
            _min_value = np.nanmin(_data)
            _max_value = np.nanmax(_data)
            if _min_value < 0:
                raise ValueError(f"Invalid value for RGB(A) image: {_min_value}")
            if (_dtype.kind == "f" and _max_value > 1.0) or (
                _dtype.kind == "u" and _max_value > 255
            ):
                raise ValueError(f"Invalid value for RGB(A) image: {_max_value}")

    def _get_lats_lons_from_extent_origin(
        self,
        extent: Union[str, Tuple[float, float, float, float], None],
        origin: Union[Literal["lower", "upper"], str, None],
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Build latitude and longitude coordinate vectors from raster extent.

        Parameters
        ----------
        extent : {'global', None} or 4-tuple
            Spatial bounds as ``(min_lon, max_lon, min_lat, max_lat)``.
            ``None`` or ``'global'`` maps to ``(-180, 180, -90, 90)``.
        origin : {'lower', 'upper'} or None
            Desired vertical axis direction for latitude values.
            If provided, latitude bounds are reordered to match:
            - ``'lower'`` -> ascending latitudes
            - ``'upper'`` -> descending latitudes

        Returns
        -------
        tuple[numpy.ndarray, numpy.ndarray]
            ``(lats, lons)`` matching ``self.data.shape`` as
            ``(n_rows, n_cols)``.

        Raises
        ------
        TypeError
            If ``extent`` is not ``None``, ``'global'``, or a 4-element sequence.
        ValueError
            If ``origin`` is not one of ``'lower'`` or ``'upper'``.
        """
        # Normalise extent input.
        if extent is None:
            min_lon, max_lon, min_lat, max_lat = (
                -180.0,
                180.0,
                -90.0,
                90.0,
            )
        elif isinstance(extent, str):
            if extent.lower() != "global":
                raise ValueError(
                    "`extent` string must be 'global' (or use a 4-element tuple)."
                )
            min_lon, max_lon, min_lat, max_lat = (-180.0, 180.0, -90.0, 90.0)
        else:
            if len(extent) != 4:
                raise TypeError(
                    "`extent` must be a four-element tuple, 'global', or None"
                )
            min_lon, max_lon, min_lat, max_lat = (
                float(extent[0]),
                float(extent[1]),
                float(extent[2]),
                float(extent[3]),
            )

        if origin is not None:
            origin_str = str(origin).lower()
            if origin_str not in ("lower", "upper"):
                raise ValueError("`origin` must be one of: 'lower', 'upper', or None")

            if origin_str == "lower" and min_lat > max_lat:
                # increasing latitudes for 'lower' origin
                min_lat, max_lat = max_lat, min_lat
            elif origin_str == "upper" and min_lat < max_lat:
                # decreasing latitudes for 'upper' origin
                min_lat, max_lat = max_lat, min_lat

        lons = np.linspace(min_lon, max_lon, self.data.shape[1])
        lats = np.linspace(min_lat, max_lat, self.data.shape[0])

        return lats, lons

    @staticmethod
    def _replace_values(values: np.ndarray, search_value, replace_value):
        """Replace all occurrences of `search_value` in `values` with `replace_value`.

        Parameters
        ----------
        values : numpy.ndarray
            The array in which to search and replace values.
        search_value : scalar or array-like
            The value(s) to search for in `values`. Can be a scalar or an array of the same shape as `values`.
        replace_value : scalar or array-like
            The value(s) to replace `search_value` with. Can be a scalar or an array of the same shape as `values`.
        """
        if values.ndim == 1:
            # for a np array of scalar values.
            if np.isscalar(search_value) and np.isnan(search_value):
                search_mask = np.isnan(values)
            else:
                search_mask = values == search_value
            values[search_mask] = replace_value
        else:
            # for a np array of multiple values.
            search_arr = np.asarray(search_value)
            if search_arr.ndim == 0:
                search_mask = np.all(values == search_arr.item(), axis=1)
            else:
                search_mask = np.all(values == search_arr.reshape((1, -1)), axis=1)

            target_fill_arr = np.asarray(replace_value)
            if target_fill_arr.ndim == 0:
                values[search_mask, :] = target_fill_arr.item()
            else:
                values[search_mask, :] = target_fill_arr.reshape((1, -1))
        return

    def __array__(self):
        return np.array(self.data)

    def __add__(self, other):
        if isinstance(other, Raster):
            # Return array, since we don't know which Raster to take properties from
            return self.data + other.data

        # Return Raster with new data
        new_raster = self.copy()
        new_data = self.data + other
        new_raster.data = new_data
        return new_raster

    def __radd__(self, other):
        return self + other

    def __sub__(self, other):
        if isinstance(other, Raster):
            # Return array, since we don't know which Raster
            # to take properties from
            return self.data - other.data

        # Return Raster with new data
        new_raster = self.copy()
        new_data = self.data - other
        new_raster.data = new_data
        return new_raster

    def __rsub__(self, other):
        if isinstance(other, Raster):
            # Return array, since we don't know which Raster
            # to take properties from
            return other.data - self.data

        # Return Raster with new data
        new_raster = self.copy()
        new_data = other - self.data
        new_raster.data = new_data
        return new_raster

    def __mul__(self, other):
        if isinstance(other, Raster):
            # Return array, since we don't know which Raster
            # to take properties from
            return self.data * other.data

        # Return Raster with new data
        new_raster = self.copy()
        new_data = self.data * other
        new_raster.data = new_data
        return new_raster

    def __rmul__(self, other):
        return self * other

    def __truediv__(self, other):
        if isinstance(other, Raster):
            # Return array, since we don't know which Raster
            # to take properties from
            return self.data / other.data

        # Return Raster with new data
        new_raster = self.copy()
        new_data = self.data / other
        new_raster.data = new_data
        return new_raster

    def __rtruediv__(self, other):
        if isinstance(other, Raster):
            # Return array, since we don't know which Raster
            # to take properties from
            return other.data / self.data

        # Return Raster with new data
        new_raster = self.copy()
        new_data = other / self.data
        new_raster.data = new_data
        return new_raster

    def __floordiv__(self, other):
        if isinstance(other, Raster):
            # Return array, since we don't know which Raster
            # to take properties from
            return self.data // other.data

        # Return Raster with new data
        new_raster = self.copy()
        new_data = self.data // other
        new_raster.data = new_data
        return new_raster

    def __rfloordiv__(self, other):
        if isinstance(other, Raster):
            # Return array, since we don't know which Raster
            # to take properties from
            return other.data // self.data

        # Return Raster with new data
        new_raster = self.copy()
        new_data = other // self.data
        new_raster.data = new_data
        return new_raster

    def __mod__(self, other):
        if isinstance(other, Raster):
            # Return array, since we don't know which Raster
            # to take properties from
            return self.data % other.data

        # Return Raster with new data
        new_raster = self.copy()
        new_data = self.data % other
        new_raster.data = new_data
        return new_raster

    def __rmod__(self, other):
        if isinstance(other, Raster):
            # Return array, since we don't know which Raster
            # to take properties from
            return other.data % self.data

        # Return Raster with new data
        new_raster = self.copy()
        new_data = other % self.data
        new_raster.data = new_data
        return new_raster

    def __pow__(self, other):
        if isinstance(other, Raster):
            # Return array, since we don't know which Raster
            # to take properties from
            return self.data**other.data

        # Return Raster with new data
        new_raster = self.copy()
        new_data = self.data**other
        new_raster.data = new_data
        return new_raster

    def __rpow__(self, other):
        if isinstance(other, Raster):
            # Return array, since we don't know which Raster
            # to take properties from
            return other.data**self.data

        # Return Raster with new data
        new_raster = self.copy()
        new_data = other**self.data
        new_raster.data = new_data
        return new_raster

    # NOTE: Raster/GridRegistration were moved from grids.py into this module.
    # A number of low-level helper functions are still implemented in grids.py.
    # We provide lazy wrappers here to avoid import-time circular dependencies.
    # TODO: sort out this issue later
    def _write_netcdf_grid(self, *args, **kwargs):
        from .grids import write_netcdf_grid as _impl

        return _impl(*args, **kwargs)

    def _reconstruct_grid(self, *args, **kwargs):
        from .grids import reconstruct_grid as _impl

        return _impl(*args, **kwargs)

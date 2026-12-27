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

"""
Tools to read geometry data from input files and output them as `Shapely`
geometries. These geometries can be plotted directly with GPlately's
`PlotTopologies` object.

By default, input files are read with `GeoPandas` and output as a
`geopandas.GeoSeries` object that contains `Shapely` geometries.
If `GeoPandas` is not found on the system, input files are read with
`Shapely` instead and are still returned as `Shapely` geometries.

"""

import logging
from pathlib import Path
from collections.abc import Sequence

# pyright: reportMissingImports=false
# pyright: reportMissingModuleSource=false


import numpy as np
import pygplates
from shapely.geometry import shape
from shapely.geometry.base import BaseGeometry
import xarray as xr

from .longitude_convert import upwrap_antimeridian_wraparound

logger = logging.getLogger("gplately")

# A feature collection, or something that can be loaded into one (filename(s),
# Path(s), feature(s), etc.) via load_feature_collection().
FeatureCollectionInput = (
    pygplates.FeatureCollection
    | str
    | Path
    | pygplates.Feature
    | Sequence[str]
    | Sequence[Path]
    | Sequence[pygplates.Feature]
)

gpd = None
shpreader = None
try:
    import geopandas as gpd

    USE_GEOPANDAS = True
except ImportError:
    import shapefile as shpreader

    USE_GEOPANDAS = False

__all__ = [
    "get_geometries",
    "get_valid_geometries",
]


def get_geometries(filename, buffer=None):
    """Read a file and return feature geometries.

    If `geopandas` is available, it will be used to read the file,
    returning a `geopandas.GeoSeries`. If `geopandas` is not found,
    only shapefiles can be read, and a list of `shapely` geometries
    will be returned instead of a `geopandas.GeoSeries`.

    Parameters
    ----------
    filename : str
        Path to the file to be read.

    Returns
    -------
    geometries : list or geopandas.GeoSeries
        `shapely` geometries that define the feature geometry held in the
        shapefile.
    """
    if USE_GEOPANDAS:
        return _get_geometries_geopandas(filename, buffer=buffer)
    return _get_geometries_cartopy(filename, buffer=buffer)


def get_valid_geometries(filename):
    """Read a file and return valid feature geometries.

    If `geopandas` is available, it will be used to read the file,
    returning a `geopandas.GeoSeries`. If `geopandas` is not found,
    only shapefiles can be read, and a list of `shapely` geometries
    will be returned instead of a `geopandas.GeoSeries`.

    Parameters
    ----------
    filename : str
        Path to the file to be read.

    Returns
    -------
    geometries : list or geopandas.GeoSeries
        Valid `shapely` geometries that define the feature geometry held in the
        shapefile.
    """
    return get_geometries(filename, buffer=0.0)


def _get_geometries_geopandas(filename, buffer=None):
    def buffer_func(geoms, buffer=None):
        if buffer is not None:
            geoms = geoms.buffer(buffer)
        return geoms

    if gpd is None:
        raise ImportError(
            "Geopandas is not available. Please install geopandas to read files with geopandas."
        )

    if isinstance(filename, gpd.GeoDataFrame):
        return buffer_func(filename.geometry, buffer)
    if isinstance(filename, gpd.GeoSeries):
        return buffer_func(filename, buffer)
    if isinstance(filename, BaseGeometry):
        return buffer_func(gpd.GeoSeries([filename]), buffer)
    try:
        for i in filename:
            if isinstance(i, BaseGeometry):
                # Iterable of geometries
                return buffer_func(gpd.GeoSeries(filename), buffer)
            break
    except TypeError:
        # Not an iterable
        # Since strings are iterable, anything that's not an iterable
        # will probably fail at the next step anyway
        pass
    # If it gets to this line, `filename` should actually be a filename
    gdf = gpd.read_file(filename)
    return buffer_func(gdf.geometry, buffer)


def _get_geometries_cartopy(filename, buffer=None):
    def buffer_func(geoms, buffer=None):
        if buffer is None:
            return list(geoms)
        out = []
        for i in geoms:
            out.append(i.buffer(buffer))
        return out

    if isinstance(filename, BaseGeometry):
        return buffer_func([filename], buffer)
    try:
        for i in filename:
            if isinstance(i, BaseGeometry):
                return buffer_func(filename, buffer)
            break
    except TypeError:
        pass

    if shpreader is None:
        raise ImportError(
            "Shapefile reader is not available. Please install pyshp to read shapefiles without geopandas."
        )

    with shpreader.Reader(filename) as reader:
        shape_records = reader.shapeRecords()
        shapes = [i.shape for i in shape_records]
        geoms = [shape(i.__geo_interface__) for i in shapes]  # type: ignore #why call __geo_interface__? consider using public API instead of private attribute.
    return buffer_func(geoms, buffer)


# The common names of longitudes and latitudes, in lower case. The first of them that there is.
LONGITUDE_NAMES = ("lon", "lons", "longitude", "x", "east", "easting", "eastings")
LATITUDE_NAMES = ("lat", "lats", "latitude", "y", "north", "northing", "northings")


def name_of_coordinate(variables, common_names, num_dims=(1,)):
    """The first of these common names (in any case) among some variables of a netCDF file, or
    coordinates of a DataArray: a dict of them by their names. Of those with so many dimensions: one
    has a value for each row or column, and not for each cell, or for a single place. Or None.
    """
    names = {
        str(name).lower(): name
        for name, variable in variables.items()
        if variable.ndim in num_dims
    }
    return next((names[name] for name in common_names if name in names), None)


def load_data_array_from_netcdf(filename, var_name=None, coordinate_names=()):
    """Load an xarray.DataArray object from a netCDF file.

    Parameters
    ----------
    filename : str
        Path to the netCDF file to be read.
    var_name : str, optional
        The variable name of the raster data in the netCDF file.
        If not provided, the program will try the best to guess.
    coordinate_names : sequence of str, optional
        The names of the longitudes and latitudes in the file, if they are not common ones.

    Returns
    -------
    data_array : xarray.DataArray
        The data array loaded from the netCDF file.
    """
    raster_xr = None
    try:
        raster_xr = xr.open_dataarray(filename)
    except ValueError:
        # Fallback for NetCDF files with multiple variables.
        dataset = xr.open_dataset(filename, decode_times=False)
        # Those that are not named after their dimensions, lon(nx) and lat(ny), are data to xarray.
        names = (*LONGITUDE_NAMES, *LATITUDE_NAMES, *coordinate_names)
        dataset = dataset.set_coords(
            [
                name
                for name, variable in dataset.data_vars.items()
                if variable.ndim == 1 and (name in names or name.lower() in names)
            ]
        )

        def has_its_own(data_array):
            # Two dimensions, and longitudes and latitudes for them.
            has = {name.lower() for name in data_array.coords} | set(data_array.coords)
            return data_array.ndim == 2 and (
                len(data_array.coords) == 2
                or (has & set(LONGITUDE_NAMES) and has & set(LATITUDE_NAMES))
                or (any(coordinate_names) and has.issuperset(coordinate_names))
            )

        if var_name and var_name in dataset.data_vars:
            raster_xr = dataset[var_name]
        else:
            for name in ["z", "data", "values"]:
                if name in dataset.data_vars:
                    raster_xr = dataset[name]
                    if has_its_own(raster_xr):
                        return raster_xr

            for name in dataset.data_vars:
                raster_xr = dataset[name]
                if has_its_own(raster_xr):
                    return raster_xr
    assert (
        raster_xr is not None
    ), f"Failed to load a 2D data array from the netCDF file: {filename}"
    return raster_xr


def to_geographic_data_array(data_array):
    """Convert a DataArray to a geographic grid format that PyGMT can understand.

    This function ensures that the DataArray has the correct coordinate names and attributes for PyGMT
    to treat it as a geographic grid. Specifically, it sets the 'gmt.gtype' attribute to 1 (indicating a geographic grid)
    and ensures that the coordinate names are 'lat' and 'lon'.

    Parameters
    ----------
    data_array : xarray.DataArray
        The input DataArray with lat/lon coordinates.

    Returns
    -------
    xarray.DataArray
        A DataArray formatted for use with PyGMT, with appropriate attributes set.
    """
    if data_array.ndim != 2:
        raise ValueError("Input data array must be 2-dimensional.")
    ret_da = data_array.copy()

    if (
        "x" in ret_da.dims
        and "y" in ret_da.dims
        or "x" in ret_da.coords
        and "y" in ret_da.coords
    ):
        ret_da = ret_da.rename({"x": "lon", "y": "lat"})
    elif (
        "longitude" in ret_da.dims
        and "latitude" in ret_da.dims
        or "longitude" in ret_da.coords
        and "latitude" in ret_da.coords
    ):
        ret_da = ret_da.rename({"longitude": "lon", "latitude": "lat"})
    else:
        pass  # assume the dims are already 'lon' and 'lat'

    if "lon" not in ret_da.coords or "lat" not in ret_da.coords:
        raise ValueError("Input data array must contain 'lon' and 'lat' coordinates.")

    # Put the longitudes on -180 to 180, in increasing order. But not those of a region across the
    # dateline (170 to 200, say): they would be in two pieces, which GMT stretches over the globe.
    lon = np.array(ret_da.coords["lon"].values, dtype=float)
    if lon.size > 1 and np.all(np.diff(lon) < 0):
        ret_da = ret_da.isel(lon=slice(None, None, -1))
        lon = lon[::-1]
    wrapped_lon = (lon + 180.0) % 360.0 - 180.0
    if np.any(np.diff(wrapped_lon) < 0):
        try:
            # (Those that wrap there, such as 170, 180 and -170, go on past it.)
            lon = upwrap_antimeridian_wraparound(lon.copy())
            is_region = lon[-1] - lon[0] < 360.0 - 1.01 * np.mean(np.diff(lon))
        except ValueError:
            is_region = False  # they are not in order, even so
        if is_region:
            wrapped_lon = lon
    if not np.array_equal(wrapped_lon, ret_da.coords["lon"].values):
        ret_da = ret_da.assign_coords(lon=("lon", wrapped_lon))
        if np.any(np.diff(wrapped_lon) < 0):
            ret_da = ret_da.sortby("lon")

    ret_da.coords["lon"].attrs.update(
        {
            "standard_name": "longitude",
            "long_name": "longitude",
            "units": "degrees_east",
        }
    )

    ret_da.coords["lat"].attrs.update(
        {
            "standard_name": "latitude",
            "long_name": "latitude",
            "units": "degrees_north",
        }
    )

    ret_da.gmt.gtype = 1  # 1 = geographic
    # ret_da.gmt.registration = 0  # 0 = gridline node
    return ret_da


def load_feature_collection(
    source: FeatureCollectionInput,
) -> pygplates.FeatureCollection:
    """Load and return a `pygplates.FeatureCollection` object.

    Parameters
    ----------
    source : str/`os.PathLike`, or a sequence (eg, `list` or `tuple`) of instances of `pygplates.Feature`_, or a single instance of `pygplates.Feature`_, or an instance of `pygplates.FeatureCollection`_, or a sequence of any combination of those four types
        Can be a filename, a sequence of features, a single feature,
        a feature collection, or a sequence (eg, a list or tuple) of any combination of those four types.

    Returns
    -------
    `pygplates.FeatureCollection`_
        A feature collection containing all features. If loading fails, an empty feature collection is returned instead.


    .. _pygplates.Feature: https://www.gplates.org/docs/pygplates/generated/pygplates.feature#pygplates.Feature
    .. _pygplates.FeatureCollection: https://www.gplates.org/docs/pygplates/generated/pygplates.featurecollection#pygplates.FeatureCollection
    """
    try:
        return pygplates.FeatureCollection(
            pygplates.FeaturesFunctionArgument(source).get_features()
        )
    except Exception as e:
        logger.error(
            "Failed to load feature collection. Expected a feature collection, a filename, a feature, a sequence of features, or a sequence (eg, list or tuple) of any combination of aforementioned four types."
            + f"The source provided is of {source}. An empty feature collection will be returned."
        )
        logger.error(f"Error details: {e}")
        return pygplates.FeatureCollection()

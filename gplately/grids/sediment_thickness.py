#
#    Copyright (C) 2026 The University of Sydney, Australia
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

"""Predicted sediment-thickness grids for ocean crust (Step 3 of the paleobathymetry workflow).

A port of the grid-level driver in EarthByte's `predicting-sediment-thickness
<https://github.com/EarthByte/predicting-sediment-thickness>`__
(``predict_sediment_thickness.py``; see `gplately#444
<https://github.com/GPlates/gplately/issues/444>`__).

* :func:`generate_sediment_thickness_grids` -- combine a seafloor-age grid with the distance
  grid from :func:`gplately.generate_passive_margin_distance_grids` (Step 2, in
  :mod:`gplately.grids.distance_grids`) into a predicted sediment-thickness grid, via
  :func:`gplately.dutkiewicz_2017_sediment_thickness`.
"""

import math
import os

import numpy as np

from ._grids import (
    _check_age_grid_is_global,
    _netcdf_grid_coordinates,
    _sample_age_grid_file,
    read_netcdf_grid,
    write_netcdf_grid,
)
from ._utils import (
    DEFAULT_DECIMAL_PLACES_IN_TIME,
    check_times_are_distinct_in_filenames,
    check_times_are_not_negative,
    format_time_in_filename,
    resolve_decimal_places_in_time,
)
from ..lib.paleobathymetry import _float_array, dutkiewicz_2017_sediment_thickness

__all__ = ["generate_sediment_thickness_grids"]


def generate_sediment_thickness_grids(
    age_grid_filenames_and_times,
    distance_grids,
    # Everything after this point must be passed by name. These signatures are long, and
    # several of their parameters are interchangeable by type but not by meaning -- passing
    # topological features where proximity features go is silent and produces a plausible
    # grid. This is also the only chance to impose it: the names are about to be released.
    *,
    output_directory=None,
    decimal_places_in_time=None,
    return_grids=True,
    **sediment_thickness_kwargs,
):
    """Predict compacted sediment thickness by combining seafloor-age and distance-to-margin grids.

    For each time, samples the age grid onto the distance grid's points and evaluates
    :func:`gplately.dutkiewicz_2017_sediment_thickness`.

    Parameters
    ----------
    age_grid_filenames_and_times : sequence of (str, float)
        ``(age_grid_filename, time)`` pairs, as passed to
        :func:`generate_passive_margin_distance_grids`. The age grids must be global, as
        for that function.
    distance_grids : dict
        The return value of :func:`generate_passive_margin_distance_grids`: maps time to a
        ``(lon, lat, distance_km)`` tuple (with ``return_grids=True``, its default), or to the
        filename of a distance grid (with ``return_grids=False``), on the grid that the output
        sediment-thickness grid will also be on. That is the global grid
        :func:`generate_passive_margin_distance_grids` produces: longitudes from -180 to 180
        and latitudes from -90 to 90 (south first), both ends included. Any other is refused,
        since the output is written as that grid. A file is read when its time comes, so only
        one distance grid need be in memory at a time.
    output_directory : str, optional
        If given, write each time's grid to
        ``<output_directory>/sediment_thickness_<time>Ma.nc``.
    decimal_places_in_time : int, optional
        Decimal places of the reconstruction time in the output filenames. Defaults to 0,
        reproducing the filenames of the workflow this was ported from. Times that are not
        distinct at this resolution would overwrite each other, so a clash raises
        `ValueError` rather than silently discarding grids -- raise this value when using a
        fractional time step. It is the same rule as pyBacktrack's
        ``output_file_decimal_places_in_time``.
    return_grids : bool, default: True
        Whether to return the grids. ``False`` returns each grid's filename instead, and
        keeps no grid once it is written, so it needs `output_directory`.
    **sediment_thickness_kwargs
        Passed through to
        :func:`gplately.dutkiewicz_2017_sediment_thickness` (e.g. to override
        the default Dutkiewicz et al. 2017 constants).

    Returns
    -------
    dict
        Maps each time to a ``(lon, lat, grid)`` tuple (or, if `return_grids` is false, to
        the filename written): 1-D longitude/latitude coordinate arrays and a 2-D
        ``(lat, lon)`` array of predicted sediment thickness in metres.

    Raises
    ------
    KeyError
        If `distance_grids` has no grid for one of the times.
    ValueError
        If an age grid is not global or its time is negative, a distance grid is not on
        the global grid described above, `return_grids` is false without
        `output_directory`, or two of the times would be written to the same file.
    """
    if not return_grids and not output_directory:
        raise ValueError(
            "return_grids=False needs output_directory: otherwise the grids would be neither "
            "kept nor written."
        )
    # Materialised because the filename check below walks it before the main loop does.
    age_grid_filenames_and_times = list(age_grid_filenames_and_times)
    check_times_are_not_negative(time for _, time in age_grid_filenames_and_times)

    decimal_places_in_time = resolve_decimal_places_in_time(
        decimal_places_in_time, DEFAULT_DECIMAL_PLACES_IN_TIME
    )
    if output_directory:
        check_times_are_distinct_in_filenames(
            [time for _, time in age_grid_filenames_and_times],
            decimal_places_in_time,
            "sediment_thickness_{}Ma.nc",
        )
        os.makedirs(output_directory, exist_ok=True)
    # Before any grid is made: every time has a distance grid, on Step 2's grid, and every
    # age grid is global.
    _check_each_time_has_a_distance_grid(age_grid_filenames_and_times, distance_grids)
    for age_grid_filename, time in age_grid_filenames_and_times:
        _check_given_distance_grid(distance_grids[time], time)
        _check_age_grid_is_global(age_grid_filename)

    results = {}
    for age_grid_filename, time in age_grid_filenames_and_times:
        lon, lat, distance_km = _distance_grid(distance_grids[time], time)
        sediment_thickness_m = dutkiewicz_2017_sediment_thickness(
            _sample_ages_on_grid(age_grid_filename, lon, lat),
            distance_km,
            **sediment_thickness_kwargs,
        )

        output_path = None
        if output_directory:
            output_path = os.path.join(
                output_directory,
                _sediment_thickness_filename(time, decimal_places_in_time),
            )
            write_netcdf_grid(output_path, sediment_thickness_m)
        results[time] = (
            (lon, lat, sediment_thickness_m) if return_grids else output_path
        )

    return results


def _check_each_time_has_a_distance_grid(age_grid_filenames_and_times, distance_grids):
    """Raise KeyError if `distance_grids` has no grid for the time of one of the age grids."""
    for age_grid_filename, time in age_grid_filenames_and_times:
        if time not in distance_grids:
            raise KeyError(
                f"No distance grid for time {time} (age grid {age_grid_filename!r}); "
                "either a different age_grid_filenames_and_times was passed to "
                "generate_passive_margin_distance_grids, or it skipped this age grid because none of the "
                "input points fell inside it (check the log for a warning)."
            )


def _distance_grid(given, time, grid_spacing=None):
    """The distance grid given for `time`, a ``(lon, lat, distance_km)`` tuple or a filename
    to read, as ``(lon, lat, distance_km)``, with NaN wherever it has no distance (a masked
    array's masked cells, as a grid read from a file has its missing ones). It must be on
    the grid Step 2 produces (see `_check_distance_grid_is_on_step_2s_grid`).
    """
    if isinstance(given, (str, os.PathLike)):
        distance_km, lon, lat = read_netcdf_grid(given, return_grids=True, realign=True)
    else:
        lon, lat, distance_km = given
    lon = np.asarray(lon)
    lat = np.asarray(lat)
    distance_km = _float_array(distance_km)
    _check_distance_grid_is_on_step_2s_grid(lon, lat, distance_km, time, grid_spacing)
    return lon, lat, distance_km


def _check_given_distance_grid(given, time, grid_spacing=None):
    """`_check_distance_grid_is_on_step_2s_grid` for the distance grid given for `time`,
    before any grid is made, without reading the data of one given as a filename.

    A file is checked by its coordinates alone (its shape is checked when it is read). One
    on longitudes of 0 to 360 is left until then too: reading it realigns it.
    """
    if not isinstance(given, (str, os.PathLike)):
        lon, lat, distance_km = given
        _check_distance_grid_is_on_step_2s_grid(
            np.asarray(lon), np.asarray(lat), distance_km, time, grid_spacing
        )
        return
    lon, lat = (
        np.ma.getdata(coordinates) for coordinates in _netcdf_grid_coordinates(given)
    )
    if lon.size and np.max(lon) <= 180:
        _check_distance_grid_is_on_step_2s_grid(lon, lat, None, time, grid_spacing)


def _check_distance_grid_is_on_step_2s_grid(
    lon, lat, distance_km, time, grid_spacing=None
):
    """Raise ValueError unless the distance grid for `time` is on the grid Step 2 produces.

    The grids made from it are written as that grid (longitudes from -180 to 180, latitudes
    from -90 to 90, south first, both ends included), so one that is not on it is refused: a
    north-up, regional or pixel-registered one would be written with the wrong coordinates.
    Given `grid_spacing`, it must be at that spacing too. `distance_km` may be None, for a
    grid whose coordinates alone have been read.
    """
    shape = (lat.size, lon.size) if distance_km is None else np.shape(distance_km)
    if (
        lon.ndim != 1
        or lat.ndim != 1
        or lon.size < 2
        or lat.size < 2
        or shape != (lat.size, lon.size)
        or not all(
            math.isclose(actual, expected, abs_tol=1e-4)
            for actual, expected in (
                (lon[0], -180.0),
                (lon[-1], 180.0),
                (lat[0], -90.0),
                (lat[-1], 90.0),
            )
        )
    ):
        raise ValueError(
            f"The distance grid for {time} Ma is not on the global grid Step 2 produces "
            "(longitudes from -180 to 180 and latitudes from -90 to 90, south first, both "
            "ends included): it has "
            + (
                f"longitudes from {lon[0]:g} to {lon[-1]:g}, latitudes from {lat[0]:g} to "
                f"{lat[-1]:g}"
                if lon.size and lat.size and lon.ndim == lat.ndim == 1
                else "no such axes"
            )
            + f" and shape {shape}. The grids made from it are written as that "
            "grid, so it would be written with the wrong coordinates: resample it first."
        )
    if grid_spacing is not None:
        spacing = (lon[-1] - lon[0]) / (lon.size - 1)
        if not math.isclose(spacing, grid_spacing, rel_tol=1e-6):
            raise ValueError(
                f"The distance grid for {time} Ma is at {spacing:g} degrees, not "
                f"grid_spacing ({grid_spacing:g}): Steps 3 and 4 produce grids on "
                "Step 2's."
            )


def _sample_ages_on_grid(age_grid_filename, lon, lat):
    """Sample an age grid (which must be global) at every node of the grid with 1-D axes
    `lon`, `lat` (linearly, or at the nearest node beside the continents: see
    `_sample_age_grid_file()`)."""
    lon_2d, lat_2d = np.meshgrid(lon, lat)
    return _sample_age_grid_file(age_grid_filename, lon_2d, lat_2d)


def _sediment_thickness_filename(time, decimal_places_in_time):
    """Name of the sediment-thickness grid for one time (decimal places already resolved)."""
    return "sediment_thickness_{}Ma.nc".format(
        format_time_in_filename(time, decimal_places_in_time)
    )

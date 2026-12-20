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
<https://github.com/EarthByte/predicting-sediment-thickness>`__ (``predict_sediment_thickness.py``),
used by both that repository's own workflow and by `simple_paleobathymetry
<https://github.com/EarthByte/simple_paleobathymetry>`__'s Step 3 (see `gplately#444
<https://github.com/GPlates/gplately/issues/444>`__).

* :func:`generate_sediment_thickness_grids` -- combine a seafloor-age grid with the distance
  grid from :func:`gplately.generate_passive_margin_distance_grids` (Step 2, in
  :mod:`gplately.grids.distance_grids`) into a predicted sediment-thickness grid, via
  :func:`gplately.dutkiewicz_2017_sediment_thickness`.
"""

import os

import numpy as np

from ._grids import read_netcdf_grid, sample_grid, write_netcdf_grid
from ._utils import (
    DEFAULT_DECIMAL_PLACES_IN_TIME,
    check_times_are_distinct_in_filenames,
    format_time_in_filename,
    resolve_decimal_places_in_time,
)
from ..lib.paleobathymetry import dutkiewicz_2017_sediment_thickness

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
        ``(age_grid_filename, time)`` pairs, as passed to :func:`generate_passive_margin_distance_grids`.
    distance_grids : dict
        The return value of :func:`generate_passive_margin_distance_grids`: maps time to a
        ``(lon, lat, distance_km)`` tuple (with ``return_grids=True``, its default), or to the
        filename of a distance grid (with ``return_grids=False``), on the grid that the output
        sediment-thickness grid will also be on. A file is read when its time comes, so only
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
    """
    if not return_grids and not output_directory:
        raise ValueError(
            "return_grids=False needs output_directory: otherwise the grids would be neither "
            "kept nor written."
        )
    # Materialised because the filename check below walks it before the main loop does.
    age_grid_filenames_and_times = list(age_grid_filenames_and_times)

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

    results = {}
    for age_grid_filename, time in age_grid_filenames_and_times:
        if time not in distance_grids:
            raise KeyError(
                f"No distance grid for time {time} (age grid {age_grid_filename!r}); "
                "either a different age_grid_filenames_and_times was passed to "
                "generate_passive_margin_distance_grids, or it skipped this age grid because none of the "
                "input points fell inside it (check the log for a warning)."
            )
        if isinstance(distance_grids[time], (str, os.PathLike)):
            distance_km, lon, lat = read_netcdf_grid(
                distance_grids[time], return_grids=True
            )
        else:
            lon, lat, distance_km = distance_grids[time]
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


def _sample_ages_on_grid(age_grid_filename, lon, lat):
    """Sample an age grid (linearly) at every node of the grid with 1-D axes `lon`, `lat`."""
    age_grid, grid_lon, grid_lat = read_netcdf_grid(
        age_grid_filename, return_grids=True
    )
    lon_2d, lat_2d = np.meshgrid(lon, lat)
    return sample_grid(
        lon_2d,
        lat_2d,
        age_grid,
        method="linear",
        # First/last coordinates, not min/max: a descending latitude axis must keep its
        # sign, since that is how sample_grid() knows the row order of the grid.
        extent=(
            float(grid_lon[0]),
            float(grid_lon[-1]),
            float(grid_lat[0]),
            float(grid_lat[-1]),
        ),
    )


def _sediment_thickness_filename(time, decimal_places_in_time):
    """Name of the sediment-thickness grid for one time (decimal places already resolved)."""
    return "sediment_thickness_{}Ma.nc".format(
        format_time_in_filename(time, decimal_places_in_time)
    )

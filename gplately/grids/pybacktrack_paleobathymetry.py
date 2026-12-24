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

"""Merge pyBacktrack's paleobathymetry with :func:`gplately.generate_paleobathymetry_grids`'s output.

This is Step 5 of the paleobathymetry workflow (`gplately#447
<https://github.com/GPlates/gplately/issues/447>`__). Steps 1-4
(:func:`gplately.generate_paleobathymetry_grids`) give the paleobathymetry of **oceanic**
crust: wherever each time's seafloor-age grid has an age, which includes the ocean floor of
that time that has since been subducted. They leave submerged continental crust as NaN.

`pyBacktrack <https://github.com/EarthByte/pyBacktrack>`__ (Muller, Cannon, Williams &
Dutkiewicz, 2018) fills that gap: it backtracks/backstrips a uniform grid of synthetic drill
sites on *present-day* crust -- including submerged continental crust -- back through time. It
cannot generate paleobathymetry for crust that no longer exists today (already subducted), so
this module merges the two (pyBacktrack's own ``merge_paleo_bathymetry_filename_format``
support): pyBacktrack's values wherever it has them -- on submerged continental crust, which
Steps 1-4 lack, and on ocean floor that survives to the present day, where they replace Step
4's -- and the Steps 1-4 grids everywhere else, the subducted ocean floor above all.

This module requires the optional `pybacktrack <https://github.com/EarthByte/pyBacktrack>`__
package, version 1.5 or later (not a gplately dependency -- ``pip install "pybacktrack>=1.5"``
or ``conda install -c conda-forge "pybacktrack>=1.5"``), imported lazily inside
:func:`merge_pybacktrack_paleobathymetry` so that importing gplately never requires it.
"""

import difflib
import functools
import inspect
import logging
import math
import numbers
import os
import re
from importlib.metadata import PackageNotFoundError, version
from string import Template

import numpy as np
from packaging.version import Version

from ._utils import (
    DEFAULT_DECIMAL_PLACES_IN_TIME,
    check_times_are_distinct_in_filenames,
    format_time_in_filename,
    intervals_in_180_degrees,
    resolve_decimal_places_in_time,
)
from ..lib.paleobathymetry import (
    _age_depth_model_name,
    _age_to_basement_depth_scalar,
    age_to_basement_depth,
)
from ._grids import _check_present_day_age_grid_is_global

logger = logging.getLogger("gplately")

# The merge options (merge_paleo_bathymetry_filename_format and the decimal places of time
# in filenames) that Step 5 passes to pyBacktrack arrived in pyBacktrack 1.5.
_MINIMUM_PYBACKTRACK_VERSION = Version("1.5")

# The arguments of pybacktrack.reconstruct_paleo_bathymetry_grids() that
# merge_pybacktrack_paleobathymetry() sets itself, so its pybacktrack_kwargs cannot. (A test
# checks these are exactly the ones it passes.)
_PYBACKTRACK_ARGUMENTS_SET_HERE = frozenset(
    {
        "grid_spacing_degrees",
        "oldest_time",
        "youngest_time",
        "time_increment",
        "age_grid_filename",
        "rotation_filenames",
        "static_polygon_filename",
        "ocean_age_to_depth_model",
        "anchor_plate_id",
        "merge_paleo_bathymetry_filename_format",
        "merge_paleo_bathymetry_file_decimal_places_in_time",
        "merge_paleo_bathymetry_is_positive_below_sea_level",
        "output_positive_bathymetry_below_sea_level",
        "output_file_decimal_places_in_time",
        "use_all_cpus",
    }
)


# pyBacktrack's memory, measured with pyBacktrack 1.5.0 and Muller et al. (2019): pyBacktrack
# keeps every output time's results until it has backtracked them all, so its memory grows
# with the number of times in a call, and merge_pybacktrack_paleobathymetry() calls it on
# chunks of times to stay within the memory limit. Each figure is a little above what was
# measured.
#
# The fraction of pyBacktrack's grid of points that it backtracks at 0 Ma (where its bundled
# sediment-thickness grid has a value): 0.66 measured.
_PYBACKTRACK_POINT_FRACTION = 0.7
# At older times there are fewer: ocean points drop out once the time passes their age, while
# continental ones stay. Modelled as this share of continental points, plus ocean points in
# proportion to (1 - time / 180 Myr) ** 2 (the ocean floor's roughly triangular distribution of
# ages, to about 180 Ma). That gives the 0.9% fewer per Myr measured near 0 Ma, and 0.64 of the
# 0 Ma count on average over 0-100 Ma, in line with the 0.6-0.7 that the memory measured for a
# whole 0-100 Ma run (about 50 GB at 0.1 degrees) implies.
_PYBACKTRACK_CONTINENTAL_POINT_SHARE = 0.2
_OLDEST_OCEAN_FLOOR_AGE = 180.0
# Per point of the grid, in the main process, however many times (about 200 bytes measured).
_PYBACKTRACK_BYTES_PER_GRID_POINT = 250
# Per process, however many points or times (0.25-0.27 GB measured), for the process hosting
# pyBacktrack and each of its workers: its own interpreter, imports and copies of the grids
# it samples.
_PYBACKTRACK_WORKER_BYTES = int(0.3e9)
# Per backtracked point per output time, in one process (about 190 bytes measured) ...
_PYBACKTRACK_BYTES_PER_POINT_TIME = 250
# ... and with workers, which also hold copies of their share of the results while sending
# them back: 140-170 bytes measured at 0.1 degrees (8 and 30 workers), where memory matters.
# (600 at 0.5 degrees with 30 workers, where the generous fixed figures above cover it.)
_PYBACKTRACK_BYTES_PER_POINT_TIME_WITH_WORKERS = 350
# Run time, in seconds at 0.1 degrees (scaled by the number of grid points at other spacings),
# used only to choose between plans that fit: each call repeats pyBacktrack's setup (about
# 150 s, plus 600 s divided between its processes: 170 s measured on 30 workers, 230 s on 8),
# and backtracking each time takes about 100 s divided between them.
_PYBACKTRACK_SETUP_SECONDS = 150
_PYBACKTRACK_SETUP_SECONDS_PER_PROCESS = 600
_PYBACKTRACK_SECONDS_PER_TIME = 100
# With more than one process, each call also starts pyBacktrack's own, whatever the grid:
# about 3.3 s, plus 0.25 s per process (measured on Windows at 10 degrees, in the process
# hosting pyBacktrack: 4.5 s on one process, 8.3 s on 2, 15.5 s on 31). Negligible at 0.1
# degrees, it is what decides on small grids. (Starting the host, about 2 s, is the same
# whatever the plan.)
_PYBACKTRACK_PROCESSES_START_SECONDS = 3.3
_PYBACKTRACK_START_SECONDS_PER_PROCESS = 0.25


def _pybacktrack_point_share(time):
    """pyBacktrack's points at `time`, as a share of those at 0 Ma (see the constants above)."""
    ocean = max(0.0, 1.0 - time / _OLDEST_OCEAN_FLOOR_AGE) ** 2
    return (
        _PYBACKTRACK_CONTINENTAL_POINT_SHARE
        + (1.0 - _PYBACKTRACK_CONTINENTAL_POINT_SHARE) * ocean
    )


def _plan_pybacktrack_calls(
    times,
    grid_spacing,
    max_workers,
    budget_bytes,
    available_cpus=None,
    point_fraction=_PYBACKTRACK_POINT_FRACTION,
):
    """How to split `times` between pyBacktrack calls, and how many worker processes to use.

    A call's memory is the grid's, the host process's and each worker's (fixed), plus the
    results of every time in it, which shrink with age (fewer points). For each number of
    workers up to `max_workers` (and no more than the CPUs, which more could not speed up),
    the times are taken in order and each call filled with as many as fit; of those plans,
    the one estimated to finish soonest. More workers backtrack faster but leave room for
    fewer times per call, and each call repeats pyBacktrack's setup.

    `grid_spacing` is the spacing pyBacktrack is given (see `_pybacktrack_grid_spacing`), from
    which it counts its points.

    Returns ``(chunks, num_workers, fits)``: `chunks` is a list of lists of consecutive times
    (in order), and `fits` is false if even one time on one worker is estimated to exceed
    `budget_bytes` (when `chunks` has one time each).
    """
    from ..utils.compute_resources import available_cpu_count

    times = sorted(times)
    if not times:
        return [], 1, True
    grid_points = (math.floor(360.0 / grid_spacing) + 1) * (
        math.floor(180.0 / grid_spacing) + 1
    )
    points = [
        point_fraction * grid_points * _pybacktrack_point_share(time) for time in times
    ]
    # The measured run times are for 0.1 degrees; they scale with the number of points.
    seconds_scale = grid_points / ((3600 + 1) * (1800 + 1))
    cpus = available_cpus if available_cpus is not None else available_cpu_count()

    def plan_for(workers):
        # The process hosting pyBacktrack (see merge_pybacktrack_paleobathymetry), and its
        # workers if it has more than one, which cost about the same each.
        if workers > 1:
            fixed = _PYBACKTRACK_WORKER_BYTES * (workers + 1)
            bytes_per_point = _PYBACKTRACK_BYTES_PER_POINT_TIME_WITH_WORKERS
        else:
            fixed = _PYBACKTRACK_WORKER_BYTES
            bytes_per_point = _PYBACKTRACK_BYTES_PER_POINT_TIME
        fixed += _PYBACKTRACK_BYTES_PER_GRID_POINT * grid_points
        chunks = []
        chunk_bytes = fixed
        for time, time_points in zip(times, points):
            time_bytes = time_points * bytes_per_point
            if fixed + time_bytes > budget_bytes:
                return None
            if chunks and chunk_bytes + time_bytes <= budget_bytes:
                chunks[-1].append(time)
                chunk_bytes += time_bytes
            else:
                chunks.append([time])
                chunk_bytes = fixed + time_bytes
        seconds = seconds_scale * (
            len(chunks)
            * (
                _PYBACKTRACK_SETUP_SECONDS
                + _PYBACKTRACK_SETUP_SECONDS_PER_PROCESS / workers
            )
            + sum(_pybacktrack_point_share(time) for time in times)
            * _PYBACKTRACK_SECONDS_PER_TIME
            / workers
        )
        if workers > 1:
            seconds += len(chunks) * (
                _PYBACKTRACK_PROCESSES_START_SECONDS
                + _PYBACKTRACK_START_SECONDS_PER_PROCESS * workers
            )
        return seconds, workers, chunks

    plans = [
        plan_for(workers) for workers in range(1, max(1, min(max_workers, cpus)) + 1)
    ]
    plans = [plan for plan in plans if plan is not None]
    if not plans:
        return [[time] for time in times], 1, False
    _, workers, chunks = min(plans, key=lambda plan: (plan[0], plan[1]))
    return chunks, workers, True


def _import_pybacktrack():
    """Import pyBacktrack, or raise ImportError if it is missing or older than 1.5.

    Called by :func:`gplately.generate_paleobathymetry_grids` before Steps 1-4 run, so that an
    unusable pyBacktrack is reported then rather than when Step 5 starts.
    """
    try:
        import pybacktrack
    except ImportError as exc:
        raise ImportError(
            "Step 5 (merging in pyBacktrack's paleobathymetry) requires the optional "
            f"'pybacktrack' package, version {_MINIMUM_PYBACKTRACK_VERSION} or later "
            "(`pip install pybacktrack` or `conda install -c conda-forge pybacktrack`); "
            "see https://github.com/EarthByte/pyBacktrack."
        ) from exc
    try:
        installed = Version(version("pybacktrack"))
    except PackageNotFoundError:
        # Imported from a source tree rather than installed, so there is no version to
        # check; take it as current.
        return pybacktrack
    if installed < _MINIMUM_PYBACKTRACK_VERSION:
        raise ImportError(
            f"Step 5 requires pybacktrack {_MINIMUM_PYBACKTRACK_VERSION} or later, but "
            f"{installed} is installed (`pip install -U pybacktrack` or "
            "`conda install -c conda-forge 'pybacktrack>=1.5'`)."
        )
    return pybacktrack


__all__ = ["merge_pybacktrack_paleobathymetry", "ocean_age_to_depth_function"]


def _ocean_age_to_depth(age, age_depth_model, richards_table_filename):
    """pyBacktrack's ocean age -> depth callback, backed by gplately's own conversion.

    Module-level, and reached through a :func:`functools.partial`, so that it survives the
    pickling pyBacktrack does when ``use_all_cpus`` is set -- a closure would not.

    pyBacktrack measures depth positive-down; this module measures it negative-down.

    pyBacktrack calls this once per ocean point per decompaction step, each with its own
    age (an age grid hardly repeats a value: 3.0 million distinct ones among Muller et al.
    (2019)'s 3.2 million ocean nodes at 0 Ma, so remembering results would not pay). So it
    converts one age without the array machinery of :func:`gplately.age_to_basement_depth`,
    which costs many times the conversion itself -- to the same value, exactly.
    """
    return -_age_to_basement_depth_scalar(
        float(age), age_depth_model, richards_table_filename
    )


def ocean_age_to_depth_function(age_depth_model, richards_table_filename=None):
    """The age -> depth callable to hand pyBacktrack for `age_depth_model`.

    pyBacktrack accepts either one of its own enumerated models or a function of age, so it
    is given gplately's conversion rather than the nearest-looking built-in. Steps 1-4 and
    Step 5 then use one implementation between them, and agree exactly instead of
    approximately -- which matters because Step 5's output is merged into Steps 1-4's, and
    any difference between the two shows up as a step change at the merge boundary.

    Passing a built-in instead would be wrong in three ways. pyBacktrack's ``CROSBY_2007``
    is not gplately's ``"crosby09"`` despite the name -- the plate-cooling model of Crosby's
    2007 thesis, against the empirical piecewise fit of Crosby & McKenzie (2009), differing
    by up to 218 m over 0-200 Ma. ``"parsons_sclater"`` has no built-in at all. And a
    substituted `richards_table_filename` cannot be handed to pyBacktrack in any form.

    Parameters
    ----------
    age_depth_model : str
        Any model name or alias :func:`gplately.age_to_basement_depth` accepts.
    richards_table_filename : str, optional
        The lookup table for ``"rhcw18"``, if not the one gplately ships.

    Returns
    -------
    callable
        Takes a single non-negative age (Ma) and returns depth in metres, positive-down.

    Raises
    ------
    ValueError
        If `age_depth_model` is not a model gplately knows.
    """
    # Validate now rather than on first call, which happens deep inside pyBacktrack.
    age_to_basement_depth(
        0.0, model=age_depth_model, richards_table_filename=richards_table_filename
    )
    return functools.partial(
        _ocean_age_to_depth,
        # The model's own name, found once, here: another spelling of it would be looked
        # up at every call.
        age_depth_model=_age_depth_model_name(age_depth_model),
        richards_table_filename=richards_table_filename,
    )


def merge_pybacktrack_paleobathymetry(
    output_file_prefix,
    # Everything after this point must be passed by name. These signatures are long, and
    # several of their parameters are interchangeable by type but not by meaning -- passing
    # topological features where proximity features go is silent and produces a plausible
    # grid. This is also the only chance to impose it: the names are about to be released.
    *,
    merge_paleobathymetry_filename_format,
    rotation_filenames,
    static_polygon_filename,
    present_day_age_grid_filename,
    grid_spacing_degrees,
    oldest_time,
    youngest_time=0.0,
    time_step=1,
    age_depth_model="gdh1",
    anchor_plate_id=0,
    use_all_cpus=-2,
    max_memory_usage_in_gb=None,
    richards_table_filename=None,
    decimal_places_in_time=None,
    **pybacktrack_kwargs,
):
    """Compute pyBacktrack paleobathymetry and merge in ``gplately``'s Steps 1-4 grids.

    A wrapper around ``pybacktrack.reconstruct_paleo_bathymetry_grids()``'s merge support,
    using the same plate model / ocean age-depth model / grid settings as Steps 1-4 so the two
    paleobathymetry sources stay aligned.

    pyBacktrack keeps every time's results in memory until it has done them all -- at 0.1
    degrees over 0-100 Ma in 1 Myr steps, about 50 GB -- so this calls it on chunks of the
    times that fit `max_memory_usage_in_gb`. Each worker process also needs about 0.3 GB of
    its own, and each call repeats pyBacktrack's setup (at 0.1 degrees, about two and a half
    minutes plus ten divided between the processes: three to four minutes on 8 or more, over
    twelve on one), so the number of processes (up to `use_all_cpus`) and how the times are
    split between calls are chosen together, as the combination estimated to finish soonest.

    The grids are written by pyBacktrack (through GMT) with longitudes from 0 to 360 and
    32-bit values, where Steps 1-4 write theirs with longitudes from -180 to 180 and 64-bit
    values: the same nodes, labelled differently. :func:`gplately.read_netcdf_grid` reads
    both onto -180 to 180 with ``realign=True``.

    Parameters
    ----------
    output_file_prefix : str
        Passed straight through to pyBacktrack: either a plain path prefix (output files are
        named ``<output_file_prefix>_<time>.nc``), or a `Python Template string
        <https://docs.python.org/3/library/string.html#template-strings>`__ containing
        ``${time}`` (e.g. ``"output/paleobathymetry_${time}Ma.nc"``), anywhere in the path.
        pyBacktrack then fills in the time with :meth:`str.format`, so a ``{`` or ``}`` that
        is part of the path must be doubled (and, in a template, a ``$`` too).
    merge_paleobathymetry_filename_format : str
        A Template string containing ``${time}`` identifying the Steps-1-4 paleobathymetry grid
        for each time -- e.g. the ``paleobathymetry_${time}Ma.nc`` files written by
        :func:`gplately.generate_paleobathymetry_grids` when given an
        `output_directory`. Braces and ``$`` as for `output_file_prefix`.
    rotation_filenames : str or list of str
        Rotation file path(s). Unlike elsewhere in gplately, this must be filename(s) --
        pyBacktrack builds its own rotation model internally and does not accept an already
        constructed :class:`pygplates.RotationModel`.
    static_polygon_filename : str
        Static polygons, used by pyBacktrack to assign plate IDs to its synthetic drill sites.
    present_day_age_grid_filename : str
        The seafloor-age grid at 0 Ma (regardless of the time range being computed --
        pyBacktrack backtracks from the present day). It must be global, as pyBacktrack's
        grid of points is (checked here if it is a netCDF file this can read the
        coordinates of).
    grid_spacing_degrees : float
        Should match the `grid_spacing` used for Steps 1-4, so the merge lines up. It must
        divide 180 degrees into a whole number of intervals (to within a millionth, as for
        Steps 1-4, so that 0.01666667 is an arc-minute); pyBacktrack is given the spacing of
        that whole number, so that its grid has the same nodes as theirs, poles included.
    oldest_time, youngest_time : float
        Time range (Ma) to compute, inclusive. (Unlike pyBacktrack's, `oldest_time` has no
        default: the times have to be known to split them between calls.)
    time_step : float, default: 1
        The spacing (Myr) of the times, from `youngest_time` to `oldest_time`: the times Steps
        1-4 produced grids for, which pyBacktrack generates again from this (its
        ``time_increment``). Not the increment Step 2 reconstructs by
        (:func:`gplately.generate_passive_margin_distance_grids`'s `time_increment`), which is
        usually finer.
    age_depth_model : str, default: "gdh1"
        Any of :data:`gplately.AGE_DEPTH_MODELS`, or an alias
        :func:`gplately.age_to_basement_depth` accepts. Should match the `age_depth_model`
        used for Steps 1-4: pyBacktrack is given gplately's own conversion rather than one
        of its built-in models, so whichever is chosen, both sides compute the same depths.
        (pyBacktrack's ``CROSBY_2007`` is not ``"crosby09"``, differing from it by up to
        218 m, and it has no built-in for ``"parsons_sclater"``.)
    richards_table_filename : str, optional
        The ``"rhcw18"`` lookup table, if not the one gplately ships. Should match the one
        used for Steps 1-4, for the same reason.
    anchor_plate_id : int, default: 0
        Should match the `anchor_plate_id` used for Steps 1-4.
    use_all_cpus : bool or int, default: -2
        The most processes pyBacktrack may use: a number, a negative one counting back from all
        the CPUs (the default, -2, is all but one, as for `nprocs` elsewhere in GPlately);
        ``True`` for all of them, or ``False`` for one. Fewer may be used, if that is estimated
        to finish sooner within the memory limit (on a small grid, starting the processes
        takes longer than they save). pyBacktrack runs in a separate (loky) process, started
        for each call: the processes it starts then need no ``if __name__ == "__main__":``
        guard in the calling script, and each call's memory is given back when it ends.
    max_memory_usage_in_gb : float, optional
        The memory (GB) pyBacktrack may use, counting this process's. Defaults to 75% of the
        memory available (the machine's, or less if a cgroup or SLURM job limits it).
    decimal_places_in_time : int, optional
        Decimal places of the reconstruction time in both the output filenames and the
        ``merge_paleobathymetry_filename_format`` names used to find the Steps 1-4 grids.
        Defaults to 0, reproducing the filenames of the workflow this was ported from. Times
        that are not distinct at this resolution would overwrite each other, so a clash
        raises `ValueError` rather than silently discarding grids -- raise this value when
        using a fractional time step. It is the same rule as pyBacktrack's
        ``output_file_decimal_places_in_time``.
    **pybacktrack_kwargs
        Extra keyword arguments passed to ``pybacktrack.reconstruct_paleo_bathymetry_grids()``
        (e.g. to override its bundled
        lithology/topography/sediment-thickness/crustal-thickness data -- see its
        docstring). By default pyBacktrack's own bundled global data is used, as recommended
        by pyBacktrack's documentation when swapping in a different plate model. Not those
        of its arguments this sets itself from the parameters above (such as
        ``age_grid_filename``, ``ocean_age_to_depth_model`` and
        ``output_file_decimal_places_in_time``): those are a `TypeError`. The memory plan
        assumes pyBacktrack's bundled sediment-thickness grid, which has values at about 70%
        of the points; with another ``total_sediment_thickness_filename``, it assumes all of
        them. ``output_rift_stretching_factor_grid_filename``, a present-day grid, is
        written by the first call only.

    Raises
    ------
    ImportError
        If the optional `pybacktrack` package is not installed, or is older than 1.5.
    TypeError
        If `pybacktrack_kwargs` gives an argument this sets itself, or one that
        ``pybacktrack.reconstruct_paleo_bathymetry_grids()`` does not have, or `use_all_cpus`
        is not a bool or an integer.
    ValueError
        If `age_depth_model` is not a model gplately knows; `grid_spacing_degrees` is not
        positive or does not divide 180 degrees; `time_step` is not positive; a time is
        negative, or `oldest_time` is younger than
        `youngest_time`; two of the times would have the same filename at
        `decimal_places_in_time`, or a time would get a different name in one of the calls
        than it has over the whole range (times on a rounding boundary of
        `decimal_places_in_time`); `output_file_prefix` or
        `merge_paleobathymetry_filename_format` has a brace that :meth:`str.format` cannot
        read, or the latter has no ``${time}``; the present-day age grid is not global; or `max_memory_usage_in_gb` is not
        a positive number.

    References
    ----------
    Muller, R.D., Cannon, J., Williams, S. & Dutkiewicz, A. (2018). PyBacktrack 1.0: A tool for
    reconstructing paleobathymetry on oceanic and continental crust. *Geochemistry, Geophysics,
    Geosystems*, 19, 1898-1909, doi: 10.1029/2017GC007313.
    """
    if "time_increment" in pybacktrack_kwargs:
        # pyBacktrack's name for it, and this function's before 2.1 was released.
        raise TypeError(
            "merge_pybacktrack_paleobathymetry() takes the spacing of the times as "
            "time_step, not time_increment (which pyBacktrack is given from time_step)."
        )
    set_here = sorted(set(pybacktrack_kwargs) & _PYBACKTRACK_ARGUMENTS_SET_HERE)
    if set_here:
        raise TypeError(
            f"pybacktrack_kwargs cannot set {', '.join(set_here)}: "
            "merge_pybacktrack_paleobathymetry() sets them itself, from its own parameters."
        )
    # A misspelt name would otherwise be pyBacktrack's TypeError, in its own process.
    _check_pybacktrack_kwargs(_import_pybacktrack(), pybacktrack_kwargs)

    decimal_places_in_time = resolve_decimal_places_in_time(
        decimal_places_in_time, DEFAULT_DECIMAL_PLACES_IN_TIME
    )

    ocean_age_to_depth_model = ocean_age_to_depth_function(
        age_depth_model, richards_table_filename
    )

    max_cpus = _pybacktrack_cpus(use_all_cpus)
    from ..utils.compute_resources import memory_limit_and_budget_bytes

    limit_bytes, budget_bytes = memory_limit_and_budget_bytes(max_memory_usage_in_gb)

    # pyBacktrack's own checks, made before working out its times from them.
    # Not pyBacktrack's own check: it would stretch a spacing that does not divide 180
    # degrees, as Steps 1-4 refuse to. And the spacing it is given is that of the whole
    # number of intervals, so that it makes the grid Steps 1-4 made.
    pybacktrack_grid_spacing = _pybacktrack_grid_spacing(grid_spacing_degrees)
    if oldest_time is None:
        raise ValueError(
            "oldest_time is required: the times have to be known to split them between "
            "pyBacktrack calls within the memory limit."
        )
    if youngest_time < 0 or oldest_time < 0:
        raise ValueError("youngest_time and oldest_time should not be negative")
    if oldest_time < youngest_time:
        raise ValueError(
            f"oldest_time ({oldest_time}) is younger than youngest_time ({youngest_time})"
        )
    if not time_step > 0:
        raise ValueError("time_step should be positive")
    # The times pyBacktrack generates from these (in its reconstruct_paleo_bathymetry_grids).
    times = _pybacktrack_times(youngest_time, oldest_time, time_step)
    # Each time's grid is written to, and merged with, a file named by the time to
    # `decimal_places_in_time`: times that round to the same name would overwrite each
    # other (and, in different calls, could not even be noticed by pyBacktrack).
    check_times_are_distinct_in_filenames(
        times, decimal_places_in_time, _filename_template(output_file_prefix)
    )
    # pyBacktrack fills in the time with str.format(), at the end of each call: a brace it
    # cannot read is found now instead.
    _check_pybacktrack_filename_format("output_file_prefix", output_file_prefix)
    _check_pybacktrack_filename_format(
        "merge_paleobathymetry_filename_format",
        merge_paleobathymetry_filename_format,
        must_be_a_template=True,
    )
    # pyBacktrack's grid of points is global, and its ocean is where this grid has an age.
    _check_present_day_age_grid_is_global(present_day_age_grid_filename)

    # Planned once: pyBacktrack runs in a process of its own for each call (below), so what
    # this process uses does not change between calls.
    chunks, num_cpus, fits = _plan_pybacktrack_calls(
        times,
        pybacktrack_grid_spacing,
        max_cpus,
        budget_bytes,
        # pyBacktrack backtracks the points where the sediment-thickness grid has a value. Of
        # its bundled grid's, that is measured; of another, it could be all of them.
        point_fraction=(
            1.0
            if "total_sediment_thickness_filename" in pybacktrack_kwargs
            else _PYBACKTRACK_POINT_FRACTION
        ),
    )
    logger.info(
        "pyBacktrack: %d time(s) in %d call(s), on %d process(es)",
        len(times),
        len(chunks),
        num_cpus,
    )
    if not fits:
        logger.warning(
            "pyBacktrack may exceed the memory limit (%.1f GB) even one time at a time, on "
            "one process. Raise max_memory_usage_in_gb (--max-memory-gb), or use a coarser "
            "grid spacing.",
            limit_bytes / 1e9,
        )

    # Each call generates its times again, from its first: checked before any call that they
    # come out with the names they have above.
    for chunk in chunks:
        _check_pybacktrack_call_times(chunk, time_step, decimal_places_in_time)

    for chunk_index, chunk in enumerate(chunks):
        chunk_kwargs = dict(pybacktrack_kwargs)
        if chunk_index > 0:
            # A present-day grid, the same from every call: written by the first.
            chunk_kwargs.pop("output_rift_stretching_factor_grid_filename", None)
        pybacktrack_call_kwargs = dict(
            grid_spacing_degrees=pybacktrack_grid_spacing,
            # pyBacktrack regenerates the chunk's times from these, as above.
            oldest_time=chunk[-1],
            youngest_time=chunk[0],
            time_increment=time_step,
            age_grid_filename=present_day_age_grid_filename,
            rotation_filenames=rotation_filenames,
            static_polygon_filename=static_polygon_filename,
            ocean_age_to_depth_model=ocean_age_to_depth_model,
            anchor_plate_id=anchor_plate_id,
            merge_paleo_bathymetry_filename_format=merge_paleobathymetry_filename_format,
            merge_paleo_bathymetry_file_decimal_places_in_time=decimal_places_in_time,
            merge_paleo_bathymetry_is_positive_below_sea_level=False,
            output_positive_bathymetry_below_sea_level=False,
            output_file_decimal_places_in_time=decimal_places_in_time,
            use_all_cpus=num_cpus if num_cpus > 1 else False,
            **chunk_kwargs,
        )
        # In a loky worker of its own, started for the call and stopped after it, even with
        # one process: pyBacktrack keeps every time's results until the call ends, and a
        # process that ends gives all of its memory back, where this one need not. And
        # pyBacktrack 1.5 starts its processes with the standard library's multiprocessing,
        # whose processes (with the 'spawn' and 'forkserver' start methods: on Windows and
        # macOS, and on Linux from Python 3.14) re-import the __main__ module of the process
        # that starts them. Run from here, that would be the caller's script, which would
        # then need an `if __name__ == "__main__":` guard; run from a loky worker, it is
        # loky's own module instead.
        _call_in_worker_process(
            _reconstruct_paleo_bathymetry_grids,
            output_file_prefix,
            # pyBacktrack's processes share the CPUs, and start from this one.
            processes_sharing_cpus=num_cpus,
            **pybacktrack_call_kwargs,
        )


# -----------------------------------------------------------------------------------------
# Work-arounds for pyBacktrack 1.5. The plan is to remove them when pyBacktrack 1.6 makes
# them unnecessary (and GPlately requires it):
#
# * _pybacktrack_grid_spacing: pyBacktrack 1.5 takes floor(180 / spacing) + 1 latitudes, so
#   a spacing a hair above a whole number of intervals loses it a row and a column. (1.6 is
#   planned to refuse or round such a spacing.)
# * _pybacktrack_times, _check_generated_times, _rounding_boundary_error,
#   _check_pybacktrack_call_times and _check_pybacktrack_times: 1.5 is given a first time, a
#   last time and an increment, and generates the times between, which can differ in their
#   last bits from the times Step 4 named its grids for. (1.6 is planned to take the times
#   themselves.)
# * _pybacktrack_filename_format, _check_pybacktrack_filename_format and
#   _literal_in_template: 1.5 fills in the time of a file prefix with str.format(), which
#   reads every brace of the path. (1.6 is planned to substitute "${time}" and nothing
#   else. _filename_template, which words messages, would then make its template itself.)
# * _ocean_age_to_depth and ocean_age_to_depth_function, above, and
#   gplately.lib.paleobathymetry._age_to_basement_depth_scalar: 1.5 converts one age at a
#   time, with a function it is given or a model of its own, which are not all of
#   GPlately's. (1.6 is planned to take arrays of ages, and to have the models.)
#
# _check_pybacktrack_kwargs, after them, is not one: it stays, to report a misspelt argument
# before Steps 1-4 run.
# -----------------------------------------------------------------------------------------

# As pyBacktrack decides whether a file prefix is a template: "${time}", or "$time" followed
# by a character that cannot continue a name.
_TIME_TEMPLATE = re.compile(r"(\$\{time\}|\$time[^A-Za-z0-9_])")


def _pybacktrack_filename_format(file_prefix, time_format):
    """The ``str.format()`` string pyBacktrack makes of `file_prefix` (as it makes it), with
    `time_format` where each time goes."""
    if _TIME_TEMPLATE.search(file_prefix):
        return Template(file_prefix).safe_substitute(time=time_format)
    return f"{file_prefix}_{time_format}.nc"


def _filename_template(output_file_prefix):
    """`output_file_prefix`'s filenames, with ``{0}`` where the time goes (for messages,
    and it may go in more than one place): the name alone, or the whole path if the time is
    in one of its directories."""
    # (A character no path has, to find again.)
    path = _pybacktrack_filename_format(output_file_prefix, "\0")
    name = os.path.basename(path)
    if "\0" not in name:
        name = path
    return name.replace("{", "{{").replace("}", "}}").replace("\0", "{0}")


def _check_pybacktrack_filename_format(name, file_prefix, must_be_a_template=False):
    """Raise ValueError if pyBacktrack could not fill in the time in `file_prefix` (the
    argument `name`), as it does with ``str.format()``; or if it has no ``${time}`` for it
    and `must_be_a_template` (pyBacktrack appends the time to an output prefix that has
    none, but refuses a merge format that has none, once it has backtracked)."""
    if must_be_a_template and not _TIME_TEMPLATE.search(file_prefix):
        raise ValueError(
            f"{name} ({file_prefix!r}) must have '${{time}}' where the time goes: it names "
            "the Steps 1-4 grid of each time."
        )
    try:
        _pybacktrack_filename_format(file_prefix, "{time:.0f}").format(time=0.0)
    except (IndexError, KeyError, ValueError):
        raise ValueError(
            f"{name} ({file_prefix!r}) has a '{{' or '}}' that pyBacktrack, which fills in "
            "the time with str.format(), cannot read: double each one that is part of the "
            "path ('{{' and '}}')."
        ) from None


def _literal_in_template(path):
    """`path` (a directory, say) as it must be written in a file prefix that is a template
    for pyBacktrack to mean itself: its ``$`` doubled for ``string.Template``, and its braces
    for ``str.format()``."""
    return os.fspath(path).replace("$", "$$").replace("{", "{{").replace("}", "}}")


def _pybacktrack_grid_spacing(grid_spacing_degrees):
    """The grid spacing to give pyBacktrack for `grid_spacing_degrees`, which is checked as
    Steps 1-4 check theirs.

    pyBacktrack takes ``floor(180 / spacing) + 1`` latitudes (and ``floor(360 / spacing) + 1``
    longitudes), so a spacing a hair above a whole number of intervals -- 0.01666667 for an
    arc-minute, which Steps 1-4 take as one -- loses it the row at the North Pole and the
    column at 180, which its merged grids then have as NaN. It is given 180 over the whole
    number of intervals instead: the spacing itself wherever that is exact (0.1, 0.25), and
    a hair less where that division rounds up.
    """
    intervals = intervals_in_180_degrees("grid_spacing_degrees", grid_spacing_degrees)
    spacing = 180.0 / intervals
    while (
        math.floor(180.0 / spacing) < intervals
        or math.floor(360.0 / spacing) < 2 * intervals
    ):
        spacing = math.nextafter(spacing, 0.0)
    return spacing


def _pybacktrack_times(youngest_time, oldest_time, time_step):
    """The times pyBacktrack generates for a call (in its reconstruct_paleo_bathymetry)."""
    return [
        float(time) for time in np.arange(youngest_time, oldest_time + 1e-6, time_step)
    ]


def _check_generated_times(times, generated_times, time_step, decimal_places_in_time):
    """Raise ValueError unless `generated_times`, which a pyBacktrack call would generate
    for `times`, are as many and have their names (as filenames have them)."""
    if len(generated_times) != len(times):
        raise ValueError(
            f"pyBacktrack would generate {len(generated_times)} time(s) from "
            f"{times[0]!r} to {times[-1]!r} Ma every {time_step!r} Myr, not the "
            f"{len(times)} expected: use a time step that divides the range of times."
        )
    times = np.asarray(times, dtype=float)
    generated_times = np.asarray(generated_times, dtype=float)
    # Only those that differ can have another name, and of those that differ in their last
    # bits, only one next to a rounding boundary of the decimal places (within far more than
    # those bits, and than the error in working this out): few or none, where comparing
    # every name of a long, fractional series of times, for each call, would take seconds.
    scaled = np.abs(times) * 10.0**decimal_places_in_time
    next_to_boundary = np.abs(scaled - np.floor(scaled) - 0.5) < 1e-6 + 1e-9 * scaled
    far_apart = np.abs(generated_times - times) > 1e-9 * np.maximum(1.0, np.abs(times))
    for index in np.flatnonzero(
        (generated_times != times) & (next_to_boundary | far_apart)
    ):
        time, generated_time = float(times[index]), float(generated_times[index])
        name = format_time_in_filename(time, decimal_places_in_time)
        generated_name = format_time_in_filename(generated_time, decimal_places_in_time)
        if generated_name != name:
            raise _rounding_boundary_error(
                time, name, generated_time, generated_name, decimal_places_in_time
            )


def _rounding_boundary_error(time, name, generated_time, generated_name, places):
    return ValueError(
        f"Step 5 cannot use {places} decimal place(s) of time in filenames for these "
        f"times: the grid for {time!r} Ma is named for {name} Ma, but pyBacktrack, which "
        "generates the times again from the first time of each of its calls and the time "
        f"step, would get {generated_time!r} Ma and look for {generated_name} Ma. The times "
        "fall on a rounding boundary: pass decimal_places_in_time="
        f"{places + 1} (or higher), or use times that need fewer decimal places."
    )


def _check_pybacktrack_call_times(times, time_step, decimal_places_in_time):
    """Raise ValueError unless a pyBacktrack call from the first of `times` to the last
    generates times with their names (as filenames have them)."""
    _check_generated_times(
        times,
        np.arange(times[0], times[-1] + 1e-6, time_step),
        time_step,
        decimal_places_in_time,
    )


def _check_pybacktrack_times(times, time_step, decimal_places_in_time):
    """Raise ValueError unless pyBacktrack would find a Step 4 grid for each of `times`
    (sorted, `time_step` apart), however Step 5 splits them between its calls.

    Step 4 names each grid by its time, to `decimal_places_in_time`. pyBacktrack is given
    the first and last time of a call and the time step, and generates the times between
    again, which can differ from `times` in their last bits: enough, for a time on a
    rounding boundary of `decimal_places_in_time` (0.45 at one decimal place, or 16.5 at
    none), to give it another name. Which calls there will be is decided when Step 5 runs
    (by the memory there is then), so every time is tried as the first of a call.
    """
    times = np.array(sorted(set(times)), dtype=float)
    if times.size < 2:
        return
    # One call for them all, as merge_pybacktrack_paleobathymetry() works them out ...
    all_generated_times = np.arange(times[0], times[-1] + 1e-6, time_step)
    _check_generated_times(
        times, all_generated_times, time_step, decimal_places_in_time
    )
    # ... and a call from each of those on.
    for first in range(1, times.size - 1):
        generated_times = np.arange(
            all_generated_times[first], all_generated_times[-1] + 1e-6, time_step
        )
        _check_generated_times(
            times[first:], generated_times, time_step, decimal_places_in_time
        )


def _check_pybacktrack_kwargs(pybacktrack, pybacktrack_kwargs):
    """Raise TypeError if `pybacktrack_kwargs` has a name that is not an argument of
    ``pybacktrack.reconstruct_paleo_bathymetry_grids()``: a misspelt one, say."""
    function = getattr(pybacktrack, "reconstruct_paleo_bathymetry_grids", None)
    if function is None or not pybacktrack_kwargs:
        return
    try:
        parameters = inspect.signature(function).parameters
    except (TypeError, ValueError):
        return
    if any(
        parameter.kind is inspect.Parameter.VAR_KEYWORD
        for parameter in parameters.values()
    ):
        return
    unknown = sorted(set(pybacktrack_kwargs) - set(parameters))
    if unknown:
        suggestions = [
            f"{name} (did you mean {close[0]}?)" if close else name
            for name in unknown
            for close in [difflib.get_close_matches(name, parameters, n=1)]
        ]
        raise TypeError(
            "pybacktrack.reconstruct_paleo_bathymetry_grids() has no argument named "
            f"{', '.join(suggestions)}: pybacktrack_kwargs are passed on to it."
        )


def _reconstruct_paleo_bathymetry_grids(*args, **kwargs):
    """``pybacktrack.reconstruct_paleo_bathymetry_grids``, at module level so it pickles."""
    import pybacktrack

    return pybacktrack.reconstruct_paleo_bathymetry_grids(*args, **kwargs)


def _call_in_worker_process(function, *args, processes_sharing_cpus=None, **kwargs):
    """Call `function` in a loky worker process, and return what it returns.

    For code that starts processes with the standard library's multiprocessing, as
    pyBacktrack 1.5 does: those processes import the __main__ module of the process starting
    them, and a loky worker's is loky's own rather than the caller's script, so the script
    needs no ``if __name__ == "__main__":`` guard. loky's workers are not daemonic, so they
    may start processes. The worker is started for this call, in the caller's current working
    directory (so relative paths mean what they mean to the caller), and stopped after it,
    even if it fails. `processes_sharing_cpus`, if the function starts processes, is how many:
    the threads of each one's numerical libraries are limited to its share of the CPUs.
    """
    from ..utils.compute_resources import worker_processes

    with worker_processes(1, processes_sharing_cpus) as executor:
        return executor.submit(function, *args, **kwargs).result()


def _pybacktrack_cpus(use_all_cpus):
    """The number of CPUs `use_all_cpus` asks pyBacktrack for.

    ``True`` (numpy's too) means all the CPUs this process may use; ``False``, ``None`` or 0
    means one. An integer is a count, and a negative one counts back from all of them, as
    `nprocs` does elsewhere in GPlately (``-1`` for all, ``-2`` for all but one).
    """
    from ..utils.compute_resources import available_cpu_count, resolve_nprocs

    if use_all_cpus is None or isinstance(use_all_cpus, (bool, np.bool_)):
        return available_cpu_count() if use_all_cpus else 1
    if isinstance(use_all_cpus, numbers.Integral):
        return resolve_nprocs(int(use_all_cpus)) if use_all_cpus else 1
    raise TypeError(
        f"use_all_cpus must be a bool or an integer, not {type(use_all_cpus).__name__}"
    )

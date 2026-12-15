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

"""The *simple_paleobathymetry* workflow, end to end.

A port of EarthByte's `simple_paleobathymetry
<https://github.com/EarthByte/simple_paleobathymetry>`__ workflow (see its README for the
full derivation and references). :func:`simple_paleobathymetry` runs its Steps 1-4, and
optionally Step 5, over a series of seafloor-age grids:

* Steps 1, 3 and 4 apply the formulas in :mod:`gplately.lib.paleobathymetry` -- seafloor age
  -> basement depth, age and distance to a passive margin -> sediment thickness, and the
  combination of the two into paleobathymetry, corrected for sediment loading.
* Step 2 calls :mod:`gplately.grids.sediment_thickness` (`gplately#445
  <https://github.com/GPlates/gplately/issues/445>`__) for each ocean point's lifetime-mean
  distance to the nearest passive continental margin, which Step 3 needs.
* Step 5 calls :mod:`gplately.grids.pybacktrack_paleobathymetry` (`gplately#447
  <https://github.com/GPlates/gplately/issues/447>`__) to merge in pyBacktrack's present-day
  paleobathymetry (requires the optional ``pybacktrack`` package).
"""

import contextlib
import logging
import math
import os

import pygplates

from ..lib.paleobathymetry import (
    age_to_basement_depth,
    dutkiewicz_2017_sediment_thickness,
    paleobathymetry,
)
from ._grids import write_netcdf_grid
from ._utils import (
    DEFAULT_DECIMAL_PLACES_IN_TIME,
    check_times_are_distinct_in_filenames,
    format_time_in_filename,
    resolve_decimal_places_in_time,
    uniform_time_step,
)
from .pybacktrack_paleobathymetry import (
    _import_pybacktrack,
    _pybacktrack_cpus,
    merge_pybacktrack_paleobathymetry,
)
from .sediment_thickness import (
    _distance_grids,
    _sample_ages_on_grid,
    _sediment_thickness_filename,
)

logger = logging.getLogger("gplately")

__all__ = ["simple_paleobathymetry"]

# pyBacktrack's memory in Step 5, measured with pyBacktrack 1.5.0 and Muller et al. (2019):
# pyBacktrack keeps every output time's results until it has backtracked them all, so its
# memory grows with the number of times in a call, and Step 5 calls it on chunks of times to
# stay within the memory limit. Each figure is a little above what was measured.
#
# The fraction of pyBacktrack's grid of points that it backtracks at 0 Ma (where its bundled
# sediment-thickness grid has a value): 0.66 measured.
_PYBACKTRACK_POINT_FRACTION = 0.7
# At older times there are fewer: ocean points drop out once the time passes their age, while
# continental ones stay. Modelled as this share of continental points, plus ocean points in
# proportion to (1 - time / 180 Myr) ** 2 (the ocean floor's roughly triangular distribution of
# ages, to about 180 Ma). It matches what was measured: 0.9% fewer per Myr near 0 Ma, and 0.66
# of the 0 Ma count on average over 0-100 Ma.
_PYBACKTRACK_CONTINENTAL_POINT_SHARE = 0.2
_OLDEST_OCEAN_FLOOR_AGE = 180.0
# Per point of the grid, in the main process, however many times (about 200 bytes measured).
_PYBACKTRACK_BYTES_PER_GRID_POINT = 250
# Per worker process, however many points or times (0.25-0.27 GB measured): its own
# interpreter, imports and copies of the grids it samples.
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


def _pybacktrack_point_share(time):
    """pyBacktrack's points at `time`, as a share of those at 0 Ma (see the constants above)."""
    ocean = max(0.0, 1.0 - time / _OLDEST_OCEAN_FLOOR_AGE) ** 2
    return (
        _PYBACKTRACK_CONTINENTAL_POINT_SHARE
        + (1.0 - _PYBACKTRACK_CONTINENTAL_POINT_SHARE) * ocean
    )


def _plan_step_5(times, grid_spacing, max_workers, budget_bytes, available_cpus=None):
    """How to split `times` between pyBacktrack calls, and how many worker processes to use.

    A call's memory is the grid's and each worker's (fixed), plus the results of every time in
    it, which shrink with age (fewer points). For each number of workers up to `max_workers`
    (and no more than the CPUs, which more could not speed up), the times are taken in order
    and each call filled with as many as fit; of those plans, the one estimated to finish
    soonest. More workers backtrack faster but leave room for fewer times per call, and each
    call repeats pyBacktrack's setup.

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
        _PYBACKTRACK_POINT_FRACTION * grid_points * _pybacktrack_point_share(time)
        for time in times
    ]
    # The measured run times are for 0.1 degrees; they scale with the number of points.
    seconds_scale = grid_points / ((3600 + 1) * (1800 + 1))
    cpus = available_cpus if available_cpus is not None else available_cpu_count()

    def plan_for(workers):
        if workers > 1:
            # The workers, and the process hosting pyBacktrack (see
            # merge_pybacktrack_paleobathymetry), which costs about the same.
            fixed = _PYBACKTRACK_WORKER_BYTES * (workers + 1)
            bytes_per_point = _PYBACKTRACK_BYTES_PER_POINT_TIME_WITH_WORKERS
        else:
            fixed = 0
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
        return seconds, workers, chunks

    plans = [
        plan_for(workers) for workers in range(1, max(1, min(max_workers, cpus)) + 1)
    ]
    plans = [plan for plan in plans if plan is not None]
    if not plans:
        return [[time] for time in times], 1, False
    _, workers, chunks = min(plans, key=lambda plan: (plan[0], plan[1]))
    return chunks, workers, True


def _refuse_step_5(skipped):
    raise ValueError(
        "Step 5 cannot run because Step 2 skipped "
        f"{len(skipped)} age grid(s) with no usable data ({skipped}): it merges the "
        "Step 4 grids by filename, and those times have no grid. Remove those "
        "age grids from age_grid_filenames_and_times, or set pybacktrack=False."
    )


def simple_paleobathymetry(
    rotation_model,
    # Everything after this point must be passed by name. These signatures are long, and
    # several of their parameters are interchangeable by type but not by meaning -- passing
    # topological features where proximity features go is silent and produces a plausible
    # grid. This is also the only chance to impose it: the names are about to be released.
    *,
    proximity_features,
    topological_features,
    age_grid_filenames_and_times,
    age_depth_model="gdh1",
    grid_spacing=0.1,
    internal_grid_spacing=0.5,
    time_increment=1,
    max_reconstruction_time=None,
    anchor_plate_id=0,
    clamp_distance_km=3000.0,
    richards_table_filename=None,
    output_directory=None,
    sediment_thickness_kwargs=None,
    continent_obstacle_features=None,
    plate_boundary_obstacle_feature_types=None,
    shortest_path_grid_subdivision_depth=6,
    pybacktrack=False,
    static_polygon_filename=None,
    present_day_age_grid_filename=None,
    pybacktrack_kwargs=None,
    decimal_places_in_time=None,
    return_grids=True,
    nprocs=-2,
    max_memory_usage_in_gb=None,
):
    """Run the full *simple_paleobathymetry* workflow (Steps 1-4, optionally 5) end to end.

    For each given time: Step 2 reconstructs ocean points backward through time to compute
    their lifetime-mean distance to the nearest passive continental margin
    (:func:`gplately.generate_distance_grids`); Step 3 predicts sediment
    thickness from that distance and seafloor age
    (:func:`gplately.dutkiewicz_2017_sediment_thickness`, as
    :func:`gplately.generate_sediment_thickness_grids` does); Step 1 converts seafloor age to
    basement depth (:func:`gplately.age_to_basement_depth`); and Step 4 combines them into
    paleobathymetry (:func:`gplately.paleobathymetry`). If `pybacktrack` is true, Step 5 additionally merges in
    pyBacktrack's present-day paleobathymetry (see
    :func:`gplately.merge_pybacktrack_paleobathymetry`) to
    also cover submerged continental crust and crust that has since subducted.

    Parameters
    ----------
    rotation_model, proximity_features, topological_features, age_grid_filenames_and_times, time_increment, max_reconstruction_time, anchor_plate_id, clamp_distance_km
        Passed to :func:`gplately.generate_distance_grids`; see its
        docstring. `proximity_features` should be passive-margin continent-ocean-boundary line
        segments (not polygons -- see the *simple_paleobathymetry* README's Step 2 for why).
    grid_spacing : float, default: 0.1
        Spacing (degrees) of every grid this produces: Steps 1-4's, and Step 5's. The
        default matches the original workflow's output spacing, and the age grids that
        GPlately generates and that its plate models provide.
    internal_grid_spacing : float or None, default: 0.5
        Spacing (degrees) that Step 2 computes distances at, before filtering them up to
        `grid_spacing`, as the original workflow does; ``None`` computes them directly at
        `grid_spacing`. See :func:`gplately.generate_distance_grids`.
    age_depth_model : str, default: "gdh1"
        Passed to :func:`gplately.age_to_basement_depth` as `model`.
    richards_table_filename : str, optional
        Passed to :func:`gplately.age_to_basement_depth` (only used when `age_depth_model` is
        ``"rhcw18"``). Forwarded to Step 5 as well, so both sides use the same table.
    output_directory : str, optional
        If given, intermediate distance/sediment-thickness grids and the final paleobathymetry
        grids (``paleobathymetry_<time>Ma.nc``) are all written under this directory (in
        ``Distances/``, ``SedimentThickness/`` and directly here, respectively). **Required**
        if `pybacktrack` is true, since Step 5 merges the Step 4 grids by reading them back off
        disk.
    decimal_places_in_time : int, optional
        Decimal places of the reconstruction time in the filenames this writes, and in the
        names Step 5 uses to find the Step 4 grids again. Defaults to 0 for the
        sediment-thickness and paleobathymetry grids and 1 for the intermediate distance
        grids, reproducing the filenames of the workflows each was ported from -- an
        explicit value applies to all of them. Times that are not
        distinct at this resolution would overwrite each other, so a clash raises
        `ValueError` rather than silently discarding grids -- raise this value when using a
        fractional time step. It is the same rule as pyBacktrack's
        ``output_file_decimal_places_in_time``.
    sediment_thickness_kwargs : dict, optional
        Extra keyword arguments passed to
        :func:`gplately.dutkiewicz_2017_sediment_thickness` in Step 3, e.g. to override the
        default Dutkiewicz et al. (2017) constants.
    continent_obstacle_features, plate_boundary_obstacle_feature_types, shortest_path_grid_subdivision_depth
        Passed to :func:`gplately.generate_distance_grids` (Step 2). If
        `continent_obstacle_features` is given, distances are routed *around* continents
        instead of taking a great-circle straight line -- see that function's docstring.

        Note the asymmetry with the command line: ``gplately paleobathymetry`` routes around
        continents by *default*, as the original workflow does, by sourcing the geometries
        from the plate model. This function takes features rather than a model, so it has no
        way to do that, and a straight line is all it can default to.
    pybacktrack : bool, default: False
        If true, additionally run Step 5 (requires the optional `pybacktrack` package, 1.5
        or later, plus `output_directory`, `static_polygon_filename` and
        `present_day_age_grid_filename`).
        pyBacktrack generates its output at a single increment rather than at a list of
        times, so that increment is taken from the spacing of the times in
        `age_grid_filenames_and_times`, which must therefore be evenly spaced.

        pyBacktrack then regenerates those times from that increment, so they have to
        survive the round trip through `decimal_places_in_time`. They will unless the chosen
        precision falls exactly at the step's own rounding boundary -- times
        ``[0, 0.15, 0.3, 0.45]`` at one decimal place, for instance, where Step 4 writes
        ``_0.5Ma.nc`` and pyBacktrack looks for ``_0.4Ma.nc``. Give the times one more
        decimal place than the step needs and the question does not arise. The failure is
        loud, not silent: Step 5 stops on the missing file.

        Step 5 uses as many processes as `nprocs` allows, as Step 2 does, unless
        `pybacktrack_kwargs` sets ``use_all_cpus`` (``True`` for every CPU, or a number, a
        negative one counting back from all of them as for `nprocs`). With
        more than one, pyBacktrack runs in a separate process, so the processes it starts need
        no ``if __name__ == "__main__":`` guard in the calling script.

        pyBacktrack keeps every time's results in memory until it has done them all -- at 0.1
        degrees over 0-100 Ma in 1 Myr steps, about 50 GB -- so Step 5 calls it on chunks of
        the times that fit `max_memory_usage_in_gb`. Each worker process also needs about
        0.3 GB of its own, and each call repeats pyBacktrack's setup (two to four minutes at
        0.1 degrees), so the number of workers (up to those asked for) and of times per call
        are chosen together, as the combination estimated to finish soonest.
    static_polygon_filename : str, optional
        Static polygons for Step 5 (pyBacktrack uses these to assign plate IDs); required if
        `pybacktrack` is true.
    present_day_age_grid_filename : str, optional
        The seafloor-age grid at 0 Ma, for Step 5 (regardless of the times being computed --
        pyBacktrack backtracks from the present day); required if `pybacktrack` is true.
    return_grids : bool, default: True
        Whether to return the paleobathymetry grids. ``False`` returns each grid's filename
        instead, and keeps no grid once it is written, so it needs `output_directory`. Use
        it for long runs at fine spacings: at 0.1 degrees each grid is about 52 MB.
    nprocs, max_memory_usage_in_gb
        The most processes to use (default all CPUs but one), and the most memory (default
        75% of what this process may use), in Step 2 (see
        :func:`gplately.generate_distance_grids`) and Step 5 (see `pybacktrack`). Steps 1, 3
        and 4 run in this process, on each age grid as Step 2 finishes it, while later age
        grids are still being computed.
    pybacktrack_kwargs : dict, optional
        Extra keyword arguments passed to
        :func:`gplately.merge_pybacktrack_paleobathymetry`.

    Returns
    -------
    dict
        Maps each time (as given in `age_grid_filenames_and_times`) to a ``(lon, lat, grid)``
        tuple (or, if `return_grids` is false, to the filename written): 1-D
        longitude/latitude coordinate arrays and a 2-D ``(lat, lon)`` array of
        paleobathymetry in metres, negative downwards. It is NaN wherever Step 2's distance
        grid is (see :func:`gplately.generate_distance_grids`). Reflects Step 4's output even when
        `pybacktrack` is true (Step 5's merged grids are written to
        ``<output_directory>/PaleobathymetryPyBacktrack/`` but not re-loaded into the returned
        dict, to avoid a second, potentially large, disk read).
    """
    distance_output_dir = (
        os.path.join(output_directory, "Distances") if output_directory else None
    )
    sediment_thickness_output_dir = (
        os.path.join(output_directory, "SedimentThickness")
        if output_directory
        else None
    )

    distance_grid_kwargs = {}
    if continent_obstacle_features is not None:
        distance_grid_kwargs["continent_obstacle_features"] = (
            continent_obstacle_features
        )
        distance_grid_kwargs["shortest_path_grid_subdivision_depth"] = (
            shortest_path_grid_subdivision_depth
        )
        if plate_boundary_obstacle_feature_types is not None:
            distance_grid_kwargs["plate_boundary_obstacle_feature_types"] = (
                plate_boundary_obstacle_feature_types
            )

    age_grid_filenames_and_times = list(age_grid_filenames_and_times)

    if not return_grids and not output_directory:
        raise ValueError(
            "return_grids=False needs output_directory: otherwise the grids would be neither "
            "kept nor written."
        )

    # Probed now, and the result thrown away, so that an unusable model name or an
    # unreadable lookup table is reported before Step 2 runs rather than from Step 4 at the
    # end of it. (The table is cached, so Step 4 does not pay for this twice.)
    age_to_basement_depth(
        0.0, model=age_depth_model, richards_table_filename=richards_table_filename
    )

    # Every Step 5 prerequisite is checked here rather than at the Step 5 call at the end
    # of this function, so that a request Step 5 cannot satisfy is rejected before Steps
    # 1-4 spend hours producing grids it will not be able to merge.
    pybacktrack_time_increment = None
    if pybacktrack:
        if not output_directory:
            raise ValueError(
                "pybacktrack=True requires output_directory (Step 5 merges the Step 4 "
                "grids by reading them back off disk)."
            )
        if not static_polygon_filename:
            raise ValueError("pybacktrack=True requires static_polygon_filename.")
        if not present_day_age_grid_filename:
            raise ValueError(
                "pybacktrack=True requires present_day_age_grid_filename (the age grid at 0 Ma)."
            )
        if isinstance(rotation_model, pygplates.RotationModel):
            raise TypeError(
                "pybacktrack=True requires rotation_model to be filename(s), not an "
                "already-constructed pygplates.RotationModel -- pyBacktrack builds its own "
                "rotation model internally and needs the raw file path(s)."
            )
        # Imported here, not at module level, because pybacktrack is an optional dependency.
        # Importing it now is also the check -- finding out it is missing, or too old, after
        # Steps 1-4 have run is finding out too late. The module it returns is not kept, so
        # the `pybacktrack` parameter keeps its value.
        _import_pybacktrack()
        if pybacktrack_kwargs and "use_all_cpus" in pybacktrack_kwargs:
            # Checked now rather than when Step 5 starts.
            _pybacktrack_cpus(pybacktrack_kwargs["use_all_cpus"])

        # pyBacktrack generates output at one increment between two times, rather than at a
        # list of times, so the times it is asked for must be describable that way.
        pybacktrack_time_increment = uniform_time_step(
            [time for _, time in age_grid_filenames_and_times]
        )

    # Forward the caller's value unresolved to each step, so that when it is None each
    # output keeps the default that reproduces its own original workflow -- in particular
    # the distance grids carry one decimal place of time where these grids carry none.
    # Resolving it here instead would rename the distance grids that the
    # 'generate-sediment-grids' subcommand later goes looking for.
    requested_decimal_places_in_time = decimal_places_in_time
    decimal_places_in_time = resolve_decimal_places_in_time(
        decimal_places_in_time, DEFAULT_DECIMAL_PLACES_IN_TIME
    )
    if output_directory:
        check_times_are_distinct_in_filenames(
            [time for _, time in age_grid_filenames_and_times],
            decimal_places_in_time,
            "paleobathymetry_{}Ma.nc",
        )

    # Nothing is computed until a grid is asked for. The age grids Step 2 will skip (with no
    # ocean points) are known now, though, so a skip that rules out Step 5 stops the run here.
    skipped, distance_grids = _distance_grids(
        rotation_model,
        proximity_features=proximity_features,
        topological_features=topological_features,
        age_grid_filenames_and_times=age_grid_filenames_and_times,
        grid_spacing=grid_spacing,
        internal_grid_spacing=internal_grid_spacing,
        time_increment=time_increment,
        max_reconstruction_time=max_reconstruction_time,
        anchor_plate_id=anchor_plate_id,
        clamp_distance_km=clamp_distance_km,
        output_directory=distance_output_dir,
        decimal_places_in_time=requested_decimal_places_in_time,
        nprocs=nprocs,
        max_memory_usage_in_gb=max_memory_usage_in_gb,
        # The paleobathymetry grids returned are kept until the end.
        kept_output_grids=len(age_grid_filenames_and_times) if return_grids else 0,
        **distance_grid_kwargs,
    )
    if skipped:
        if pybacktrack:
            _refuse_step_5(skipped)
        logger.warning(
            "Continuing without %d age grid(s) that Step 2 will skip: %s",
            len(skipped),
            skipped,
        )

    # clamp_distance_km is the default for max_distance_km, but an explicit
    # sediment_thickness_kwargs["max_distance_km"] (a documented override) must win rather
    # than colliding with it as a duplicate keyword argument.
    sediment_thickness_grid_kwargs = {"max_distance_km": clamp_distance_km}
    sediment_thickness_grid_kwargs.update(sediment_thickness_kwargs or {})

    if sediment_thickness_output_dir:
        os.makedirs(sediment_thickness_output_dir, exist_ok=True)
    if output_directory:
        os.makedirs(output_directory, exist_ok=True)

    # Steps 3 and 4 run on each age grid as soon as Step 2 hands it over, and keep nothing of
    # it but the result. At 0.1 degrees each grid is about 52 MB, so holding every time's
    # distance, sediment-thickness and paleobathymetry grids until the end took about 16 GB
    # for 101 times.
    results = {}
    # Closed even if a step fails, so Step 2's workers are stopped rather than left
    # running.
    with contextlib.closing(distance_grids):
        for age_grid_filename, time, lon, lat, distance_km, _ in distance_grids:
            # Steps 1 and 3 both need the ages at the output grid's nodes.
            ages_on_output_grid = _sample_ages_on_grid(age_grid_filename, lon, lat)

            sediment_thickness_m = dutkiewicz_2017_sediment_thickness(
                ages_on_output_grid, distance_km, **sediment_thickness_grid_kwargs
            )
            if sediment_thickness_output_dir:
                write_netcdf_grid(
                    os.path.join(
                        sediment_thickness_output_dir,
                        _sediment_thickness_filename(time, decimal_places_in_time),
                    ),
                    sediment_thickness_m,
                )

            basement_depth_m = age_to_basement_depth(
                ages_on_output_grid,
                model=age_depth_model,
                richards_table_filename=richards_table_filename,
            )
            paleobathymetry_m = paleobathymetry(basement_depth_m, sediment_thickness_m)

            output_path = None
            if output_directory:
                output_path = os.path.join(
                    output_directory,
                    "paleobathymetry_{}Ma.nc".format(
                        format_time_in_filename(time, decimal_places_in_time)
                    ),
                )
                write_netcdf_grid(output_path, paleobathymetry_m)
            results[time] = (
                (lon, lat, paleobathymetry_m) if return_grids else output_path
            )

    # In order of time, whatever order Step 2's tasks finished in.
    results = dict(sorted(results.items()))

    if pybacktrack:
        times = sorted(time for _, time in age_grid_filenames_and_times)
        pybacktrack_output_dir = os.path.join(
            output_directory, "PaleobathymetryPyBacktrack"
        )
        os.makedirs(pybacktrack_output_dir, exist_ok=True)

        # pyBacktrack keeps every time's results in memory until it has done them all, which
        # at 0.1 degrees over 101 times is about 50 GB, so it is called on chunks of times
        # sized to the memory limit (see _plan_step_5). (Step 2's workers are gone by now:
        # they were its own, stopped when it finished.)
        from ..utils.compute_resources import (
            memory_limit_bytes,
            process_memory_bytes,
            resolve_nprocs,
        )

        # As many processes as Step 2, unless pybacktrack_kwargs says otherwise.
        step_5_kwargs = dict(pybacktrack_kwargs or {})
        if "use_all_cpus" in step_5_kwargs:
            max_step_5_workers = _pybacktrack_cpus(step_5_kwargs.pop("use_all_cpus"))
        else:
            max_step_5_workers = resolve_nprocs(nprocs)
        limit_bytes = memory_limit_bytes(max_memory_usage_in_gb)
        chunks, step_5_workers, fits = _plan_step_5(
            times,
            grid_spacing,
            max_step_5_workers,
            limit_bytes - process_memory_bytes(),
        )
        if times:
            logger.info(
                "Step 5: %d time(s) in %d pyBacktrack call(s), on %d process(es)",
                len(times),
                len(chunks),
                step_5_workers,
            )
        if times and not fits:
            logger.warning(
                "Step 5 may exceed the memory limit (%.1f GB) even one time at a time, on one "
                "process. Raise max_memory_usage_in_gb (--max-memory-gb), or use a coarser "
                "grid_spacing.",
                limit_bytes / 1e9,
            )

        for chunk in chunks:
            merge_pybacktrack_paleobathymetry(
                output_file_prefix=os.path.join(
                    pybacktrack_output_dir, "paleobathymetry_${time}Ma.nc"
                ),
                merge_paleobathymetry_filename_format=os.path.join(
                    output_directory, "paleobathymetry_${time}Ma.nc"
                ),
                rotation_filenames=rotation_model,
                static_polygon_filename=static_polygon_filename,
                present_day_age_grid_filename=present_day_age_grid_filename,
                grid_spacing_degrees=grid_spacing,
                oldest_time=chunk[-1],
                youngest_time=chunk[0],
                # pyBacktrack's time_increment is the increment its *output* is generated at,
                # between youngest_time and oldest_time -- not the increment Step 2 steps the
                # reconstruction by. Passing the latter makes pyBacktrack generate a different
                # set of times than Steps 1-4 did, and then look for Step 4 grids at times that
                # were never written.
                time_increment=pybacktrack_time_increment,
                age_depth_model=age_depth_model,
                richards_table_filename=richards_table_filename,
                anchor_plate_id=anchor_plate_id,
                decimal_places_in_time=requested_decimal_places_in_time,
                use_all_cpus=step_5_workers if step_5_workers > 1 else False,
                **step_5_kwargs,
            )

    return results

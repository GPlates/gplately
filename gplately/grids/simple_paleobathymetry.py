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
import inspect
import logging
import math
import os

import numpy as np
import pygplates

from ..lib.paleobathymetry import (
    age_to_basement_depth,
    dutkiewicz_2017_sediment_thickness,
    paleobathymetry,
)
from ._grids import read_netcdf_grid, write_netcdf_grid
from ._utils import (
    DEFAULT_DECIMAL_PLACES_IN_TIME,
    check_times_are_distinct_in_filenames,
    format_time_in_filename,
    resolve_decimal_places_in_time,
    uniform_time_step,
)
from .pybacktrack_paleobathymetry import (
    _PYBACKTRACK_ARGUMENTS_SET_HERE,
    _import_pybacktrack,
    _pybacktrack_cpus,
    merge_pybacktrack_paleobathymetry,
)
from .passive_margins import _checked_contouring_options, generate_passive_margins
from .sediment_thickness import (
    _checked_step_2_arguments,
    _distance_grids,
    _sample_ages_on_grid,
    _sediment_thickness_filename,
    _step_2_extent,
)

logger = logging.getLogger("gplately")

__all__ = ["simple_paleobathymetry"]


def _refuse_step_5(skipped):
    raise ValueError(
        f"Step 5 cannot run because {len(skipped)} age grid(s) have no distance grid "
        f"({skipped}), Step 2 having found no usable data in them, or distance_grids "
        "having none for their times: it merges the Step 4 grids by filename, and those "
        "times have no grid. Remove those age grids from age_grid_filenames_and_times, or "
        "set pybacktrack=False."
    )


# generate_passive_margins()'s parameters that simple_paleobathymetry() sets from its own.
_CONTOURING_ARGUMENTS_SET_HERE = frozenset(
    {
        "rotation_model",
        "continent_features",
        "topological_features",
        "times",
        "time_step",
        "anchor_plate_id",
        "output_directory",
        "decimal_places_in_time",
        "nprocs",
        "max_memory_usage_in_gb",
    }
)


def _decimal_places_to_tell_apart(times, requested_decimal_places_in_time):
    """At least the decimal places requested (or the default), and enough to tell `times`
    apart in filenames."""
    decimal_places = resolve_decimal_places_in_time(
        requested_decimal_places_in_time, DEFAULT_DECIMAL_PLACES_IN_TIME
    )
    distinct_times = set(times)
    while (
        len({format_time_in_filename(time, decimal_places) for time in distinct_times})
        < len(distinct_times)
        and decimal_places < 10
    ):
        decimal_places += 1
    return decimal_places


def _contour_times(extent, age_grid_times, time_increment):
    """The times to contour for Step 2, as ``times`` and ``time_step`` keyword arguments.

    At the age grids' time step (Step 2's time increment if they are not evenly spaced),
    from the youngest age grid Step 2 computes back to the oldest time it reconstructs, so
    that every one of its time steps falls within a contour's half step either side.
    """
    try:
        time_step = uniform_time_step(age_grid_times, default=time_increment)
    except ValueError:
        time_step = time_increment
    youngest, oldest = extent.time_range()
    # Each contour is valid from half a step younger to just short of half a step older, so
    # a time exactly half a step past one is the next one's.
    num_times = math.floor((oldest - youngest) / time_step + 0.5 + 1e-9) + 1
    return {
        "times": [youngest + index * time_step for index in range(num_times)],
        "time_step": time_step,
    }


def _given_distance_grids(distance_grids, age_grid_filenames_and_times, grid_spacing):
    """Step 2's grids from an earlier run, as ``(skipped, iterator)`` like _distance_grids.

    Each grid is read (if a filename) only when its time comes, so only one is held.
    """
    skipped = [
        filename
        for filename, time in age_grid_filenames_and_times
        if time not in distance_grids
    ]
    # (Reported, once, by the caller.)
    if age_grid_filenames_and_times and len(skipped) == len(
        age_grid_filenames_and_times
    ):
        raise ValueError(
            "distance_grids has none of the age grids' times "
            f"({[time for _, time in age_grid_filenames_and_times]}); its times are "
            f"{sorted(distance_grids, key=repr)}."
        )

    def iterate():
        for age_grid_filename, time in age_grid_filenames_and_times:
            if time not in distance_grids:
                continue
            given = distance_grids[time]
            if isinstance(given, (str, os.PathLike)):
                distance_km, lon, lat = read_netcdf_grid(given, return_grids=True)
            else:
                lon, lat, distance_km = given
            lon = np.asarray(lon)
            spacing = (lon[-1] - lon[0]) / (lon.size - 1) if lon.size > 1 else 0.0
            if not math.isclose(abs(spacing), grid_spacing, rel_tol=1e-6):
                raise ValueError(
                    f"The distance grid for {time} Ma is at {abs(spacing):g} degrees, not "
                    f"grid_spacing ({grid_spacing:g}): Steps 3 and 4 produce grids on "
                    "Step 2's."
                )
            yield age_grid_filename, time, lon, lat, distance_km, None

    return skipped, iterate()


def simple_paleobathymetry(
    rotation_model,
    # Everything after this point must be passed by name. These signatures are long, and
    # several of their parameters are interchangeable by type but not by meaning -- passing
    # topological features where proximity features go is silent and produces a plausible
    # grid. This is also the only chance to impose it: the names are about to be released.
    *,
    proximity_features=None,
    topological_features=None,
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
    proximity_feature_types=None,
    continent_obstacle_features=None,
    plate_boundary_obstacle_feature_types=None,
    shortest_path_grid_subdivision_depth=6,
    continent_features=None,
    contouring_kwargs=None,
    contours_as_obstacles=True,
    distance_grids=None,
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
    rotation_model, proximity_features, topological_features, age_grid_filenames_and_times, time_increment, max_reconstruction_time, anchor_plate_id, clamp_distance_km, proximity_feature_types
        Passed to :func:`gplately.generate_distance_grids`; see its
        docstring. `proximity_features` should be passive-margin continent-ocean-boundary line
        segments (not polygons -- see the *simple_paleobathymetry* README's Step 2 for why),
        and default to the ones *simple_paleobathymetry* ships. `topological_features` is
        needed unless `distance_grids` is given (and `rotation_model` only for Step 5).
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
    continent_features : any argument accepted by pygplates.FeaturesFunctionArgument, optional
        Continental polygons to contour into continents for Step 2, as the original
        workflow's ``use_continent_contouring`` does: :func:`gplately.generate_passive_margins`
        contours them, and its passive margins become Step 2's proximity features and its
        continent contours Step 2's continent obstacles (instead of `proximity_features` and
        `continent_obstacle_features`, which cannot be given with them). Needed for deep
        time, beyond about 250 Ma, where present-day continent-ocean boundaries miss
        pre-Pangea passive margins. The continents are contoured at the age grids' time step
        (Step 2's `time_increment` if they are not evenly spaced), from the youngest age
        grid's time back to the oldest time Step 2 reconstructs. The original contours only
        the age grids' times, so past the oldest of them it measures to no margins at all:
        every such step adds the greatest distance to a point's mean. Given an
        `output_directory`, the contours are written to its ``ContinentContours`` folder (see
        :func:`gplately.generate_passive_margins`); a later run can reuse them by giving them
        as `proximity_features` and `continent_obstacle_features`.
    contouring_kwargs : dict, optional
        Options for :func:`gplately.generate_passive_margins`, with `continent_features`:
        its thresholds (any of which can vary with time), ``point_spacing_degrees``,
        ``buffer_and_gap_distance_kms`` (:func:`gplately.buffer_and_gap_ramp`, say) and so
        on. Not those this function sets from its own parameters (the rotations,
        topologies, times, anchor plate, output, processes and memory limit).
    contours_as_obstacles : bool, default: True
        With `continent_features`, route Step 2's distances around the contoured continents,
        as the original does by default. False for straight-line distances.
    distance_grids : dict, optional
        Step 2's grids from an earlier run, to use instead of computing them again (Step 2
        is by far the slowest step, except Step 5): what
        :func:`gplately.generate_distance_grids` returns, mapping each time to a
        ``(lon, lat, distance_km)`` tuple or to a distance grid's filename (read when its
        time comes). They must be at `grid_spacing`. An age grid whose time has none is
        skipped, as Step 2 skips one with no ocean points; none for any of them is an
        error. Step 2's own parameters are not used: giving `proximity_features`,
        `topological_features`, `proximity_feature_types`, `max_reconstruction_time`, the
        obstacles, `continent_features` or `contouring_kwargs` too is an error, and
        `internal_grid_spacing`, `time_increment` and `shortest_path_grid_subdivision_depth`
        are ignored.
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

        Step 5 uses at most as many processes as `nprocs` allows, as Step 2 does, unless
        `pybacktrack_kwargs` sets ``use_all_cpus`` (``True`` for every CPU, or a number, a
        negative one counting back from all of them as for `nprocs`). pyBacktrack runs in a
        separate process, so the processes it starts need no ``if __name__ == "__main__":``
        guard in the calling script.

        Step 5 keeps within `max_memory_usage_in_gb` too: pyBacktrack keeps every time's
        results in memory until it has done them all, so it is called on chunks of the times
        (see :func:`gplately.merge_pybacktrack_paleobathymetry`), and may use fewer
        processes if that is estimated to finish sooner.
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
        Extra keyword arguments for pyBacktrack, passed on (through
        :func:`gplately.merge_pybacktrack_paleobathymetry`) to
        ``pybacktrack.reconstruct_paleo_bathymetry_grids()``: for example, to override
        pyBacktrack's bundled data. ``use_all_cpus`` is the most processes Step 5 may use, if
        not `nprocs` (see `pybacktrack`). The rest of
        :func:`gplately.merge_pybacktrack_paleobathymetry`'s arguments (Step 5's memory limit
        among them), and the pyBacktrack arguments it sets itself (such as
        ``age_grid_filename``), come from this function's own, so giving them here is a
        `TypeError`.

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

    step_2_arguments = {
        "proximity_features": proximity_features,
        "continent_features": continent_features,
        "contouring_kwargs": contouring_kwargs,
        "topological_features": topological_features,
        "proximity_feature_types": proximity_feature_types,
        "max_reconstruction_time": max_reconstruction_time,
        "continent_obstacle_features": continent_obstacle_features,
        "plate_boundary_obstacle_feature_types": plate_boundary_obstacle_feature_types,
    }
    if distance_grids is not None:
        given = [name for name, value in step_2_arguments.items() if value is not None]
        if given:
            raise ValueError(
                f"{', '.join(given)} {'is' if len(given) == 1 else 'are'} for computing "
                "Step 2's distance grids, which distance_grids replaces."
            )
    elif topological_features is None:
        raise TypeError(
            "topological_features is needed to compute Step 2's distance grids (unless "
            "distance_grids gives them)."
        )
    elif rotation_model is None:
        raise TypeError("rotation_model is needed to compute Step 2's distance grids.")
    if continent_features is not None:
        given = [
            name
            for name, value in (
                ("proximity_features", proximity_features),
                # (Which the contoured passive margins, plain features, would not pass.)
                ("proximity_feature_types", proximity_feature_types),
                ("continent_obstacle_features", continent_obstacle_features),
            )
            if value is not None
        ]
        if given:
            raise ValueError(
                f"{', '.join(given)} cannot be given with continent_features: the "
                "contoured passive margins and continents take their place."
            )
        set_here = sorted(set(contouring_kwargs or {}) & _CONTOURING_ARGUMENTS_SET_HERE)
        if set_here:
            raise TypeError(
                f"contouring_kwargs cannot set {', '.join(set_here)}: simple_paleobathymetry() "
                "sets them from its own parameters."
            )
        # Its keys and values checked now, rather than when contouring starts.
        _checked_contouring_options(contouring_kwargs or {})
        if (
            not contours_as_obstacles
            and plate_boundary_obstacle_feature_types is not None
        ):
            raise ValueError(
                "plate_boundary_obstacle_feature_types is for routing around obstacles, "
                "which contours_as_obstacles=False switches off."
            )
    else:
        if contouring_kwargs:
            raise ValueError("contouring_kwargs needs continent_features (to contour).")
        if not contours_as_obstacles:
            raise ValueError(
                "contours_as_obstacles=False needs continent_features (to contour); without "
                "them, leave out continent_obstacle_features for straight-line distances."
            )

    distance_grid_kwargs = {}
    if proximity_feature_types is not None:
        distance_grid_kwargs["proximity_feature_types"] = proximity_feature_types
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
        if rotation_model is None or isinstance(
            rotation_model, pygplates.RotationModel
        ):
            raise TypeError(
                "pybacktrack=True requires rotation_model to be filename(s), not "
                + (
                    "None."
                    if rotation_model is None
                    else "an already-constructed pygplates.RotationModel -- pyBacktrack "
                    "builds its own rotation model internally and needs the raw file "
                    "path(s)."
                )
            )
        # Imported here, not at module level, because pybacktrack is an optional dependency.
        # Importing it now is also the check -- finding out it is missing, or too old, after
        # Steps 1-4 have run is finding out too late. The module it returns is not kept, so
        # the `pybacktrack` parameter keeps its value.
        _import_pybacktrack()
        # Checked now rather than when Step 5 starts. pybacktrack_kwargs is for pyBacktrack's
        # own arguments, other than those Step 5 sets itself from this function's own: the
        # rest of merge_pybacktrack_paleobathymetry()'s, and the pyBacktrack arguments it
        # sets. use_all_cpus may be given, as the most processes Step 5 may use.
        set_here = sorted(
            set(pybacktrack_kwargs or {})
            & (
                {
                    name
                    for name, parameter in inspect.signature(
                        merge_pybacktrack_paleobathymetry
                    ).parameters.items()
                    if parameter.kind is not inspect.Parameter.VAR_KEYWORD
                }
                | _PYBACKTRACK_ARGUMENTS_SET_HERE
            )
            - {"use_all_cpus"}
        )
        if set_here:
            raise TypeError(
                f"pybacktrack_kwargs cannot set {', '.join(set_here)}: Step 5 sets them "
                "itself, from simple_paleobathymetry()'s own parameters (its memory limit is "
                "max_memory_usage_in_gb)."
            )
        if pybacktrack_kwargs and "use_all_cpus" in pybacktrack_kwargs:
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
    # ocean points, or no grid given) are known now, though, so a skip that rules out Step 5
    # stops the run here.
    if distance_grids is not None:
        skipped, distance_grids = _given_distance_grids(
            distance_grids, age_grid_filenames_and_times, grid_spacing
        )
    else:
        extent = None
        if continent_features is not None:
            # Step 2's arguments checked before the contouring, rather than after it; and its
            # age grids, as Step 2 has them (with absolute filenames), for its extent.
            step_2_age_grids, *_ = _checked_step_2_arguments(
                age_grid_filenames_and_times,
                grid_spacing=grid_spacing,
                internal_grid_spacing=internal_grid_spacing,
                time_increment=time_increment,
                output_directory=distance_output_dir,
                decimal_places_in_time=requested_decimal_places_in_time,
                nprocs=nprocs,
                max_memory_usage_in_gb=max_memory_usage_in_gb,
            )
            extent = _step_2_extent(
                rotation_model,
                topological_features=topological_features,
                age_grid_filenames_and_times=step_2_age_grids,
                grid_spacing=grid_spacing,
                internal_grid_spacing=internal_grid_spacing,
                time_increment=time_increment,
                max_reconstruction_time=max_reconstruction_time,
                anchor_plate_id=anchor_plate_id,
            )
        if continent_features is not None and extent.time_range() is not None:
            # Contoured first, back as far as Step 2 will reconstruct, which is worked out
            # above (and passed on, so that the age grids are not read twice).
            contour_times = _contour_times(
                extent,
                [time for _, time in age_grid_filenames_and_times],
                time_increment,
            )
            contoured = generate_passive_margins(
                rotation_model,
                continent_features=continent_features,
                topological_features=topological_features,
                **contour_times,
                anchor_plate_id=anchor_plate_id,
                output_directory=(
                    os.path.join(output_directory, "ContinentContours")
                    if output_directory
                    else None
                ),
                # Enough for the contours' own times, which can be finer than the age
                # grids' (in their own folder, so no other names change).
                decimal_places_in_time=_decimal_places_to_tell_apart(
                    contour_times["times"], requested_decimal_places_in_time
                ),
                nprocs=nprocs,
                max_memory_usage_in_gb=max_memory_usage_in_gb,
                **(contouring_kwargs or {}),
            )
            proximity_features = contoured["passive_margin_features"]
            if not len(proximity_features):
                raise ValueError(
                    "Contouring the continents found no passive margins at any of "
                    f"{contour_times['times']} Ma, for Step 2 to measure distances to: "
                    "check continent_features (do they exist at those times?) and "
                    "contouring_kwargs (is max_distance_of_subduction_from_active_margin_kms "
                    "so large that every margin is active?)."
                )
            if contours_as_obstacles:
                distance_grid_kwargs["continent_obstacle_features"] = contoured[
                    "continent_contour_features"
                ]
                distance_grid_kwargs["shortest_path_grid_subdivision_depth"] = (
                    shortest_path_grid_subdivision_depth
                )
                if plate_boundary_obstacle_feature_types is not None:
                    distance_grid_kwargs["plate_boundary_obstacle_feature_types"] = (
                        plate_boundary_obstacle_feature_types
                    )
            # (Not the continent masks, which Step 2 does not need.)
            del contoured
        if extent is not None and extent.time_range() is None:
            # No age grid has ocean points: nothing to contour for, or to measure from.
            skipped, distance_grids = list(extent.skipped), (grid for grid in ())
        else:
            skipped, distance_grids = _distance_grids(
                rotation_model,
                extent=extent,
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
                kept_output_grids=(
                    len(age_grid_filenames_and_times) if return_grids else 0
                ),
                **distance_grid_kwargs,
            )
    if skipped:
        if pybacktrack:
            _refuse_step_5(skipped)
        logger.warning(
            "Continuing without %d age grid(s) with no distance grid: %s",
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

        # At most as many processes as Step 2, unless pybacktrack_kwargs says otherwise.
        # (Step 2's workers are gone by now: they were its own, stopped when it finished.)
        step_5_kwargs = dict(pybacktrack_kwargs or {})
        step_5_kwargs.setdefault("use_all_cpus", nprocs)
        if times:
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
                oldest_time=times[-1],
                youngest_time=times[0],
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
                # The same memory limit as Steps 1-4.
                max_memory_usage_in_gb=max_memory_usage_in_gb,
                **step_5_kwargs,
            )

    return results

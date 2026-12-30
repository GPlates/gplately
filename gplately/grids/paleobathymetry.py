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

"""Paleobathymetry from seafloor-age grids, end to end.

:func:`generate_paleobathymetry_grids` runs Steps 1-4, and optionally Step 5, over a series of
seafloor-age grids:

* Steps 1, 3 and 4 apply the formulas in :mod:`gplately.lib.paleobathymetry` -- seafloor age
  -> basement depth, age and distance to a passive margin -> sediment thickness, and the
  combination of the two into paleobathymetry, corrected for sediment loading.
* Step 2 calls :mod:`gplately.grids.distance_grids` (`gplately#445
  <https://github.com/GPlates/gplately/issues/445>`__) for each ocean point's lifetime-mean
  distance to the nearest passive continental margin, which Step 3 needs.
* Step 5 calls :mod:`gplately.grids.pybacktrack_paleobathymetry` (`gplately#447
  <https://github.com/GPlates/gplately/issues/447>`__) to merge these grids with
  pyBacktrack's paleobathymetry of the crust that exists today, which adds submerged
  continental crust (requires the optional ``pybacktrack`` package).

The method comes from EarthByte's `paleobathymetry-workflow
<https://github.com/EarthByte/paleobathymetry-workflow>`__ (Nicky Wright): its "traditional"
paleobathymetry, from seafloor age and sediment thickness (without its reconstruction of large
igneous provinces and seamounts), and its "enhanced" merge with pyBacktrack. The port started
from `simple_paleobathymetry <https://github.com/EarthByte/simple_paleobathymetry>`__, a
simplified version of it, and uses ports of `predicting-sediment-thickness
<https://github.com/EarthByte/predicting-sediment-thickness>`__ (Steps 2 and 3) and
`continent-contouring <https://github.com/EarthByte/continent-contouring>`__ (passive margins
for deep time).
"""

import contextlib
import inspect
import logging
import os

import pygplates

from ..lib.paleobathymetry import (
    age_to_basement_depth,
    dutkiewicz_2017_sediment_thickness,
    add_sediment_to_basement_depth,
)
from ._grids import (
    _check_age_grid_is_global,
    _check_present_day_age_grid_is_global,
    write_netcdf_grid,
)
from ._utils import (
    DEFAULT_DECIMAL_PLACES_IN_TIME,
    check_times_are_distinct_in_filenames,
    check_times_are_not_negative,
    format_time_in_filename,
    intervals_in_180_degrees,
    resolve_decimal_places_in_time,
    uniform_time_step,
)
from .pybacktrack_paleobathymetry import (
    _PYBACKTRACK_ARGUMENTS_SET_HERE,
    _check_pybacktrack_kwargs,
    _check_pybacktrack_times,
    _import_pybacktrack,
    _literal_in_template,
    _pybacktrack_cpus,
    merge_pybacktrack_paleobathymetry,
)
from .distance_grids import _distance_grids
from ..utils.compute_resources import check_max_memory_usage_in_gb, resolve_nprocs
from .sediment_thickness import (
    _check_given_distance_grid,
    _distance_grid,
    _sample_ages_on_grid,
    _sediment_thickness_filename,
)

logger = logging.getLogger("gplately")

__all__ = ["generate_paleobathymetry_grids"]


def _refuse_step_5(skipped):
    raise ValueError(
        f"Step 5 cannot run because {len(skipped)} age grid(s) have no distance grid "
        f"({skipped}), Step 2 having found no usable data in them, or distance_grids "
        "having none for their times: it merges the Step 4 grids by filename, and those "
        "times have no grid. Remove those age grids from age_grid_filenames_and_times, or "
        "set pybacktrack=False."
    )


def _given_distance_grids(distance_grids, age_grid_filenames_and_times, grid_spacing):
    """Step 2's grids from an earlier run, as ``(skipped, iterator)`` like _distance_grids.

    Each grid is read (if a filename) only when its time comes, so only one is held.
    """
    # As Step 2 checks it when it runs.
    intervals_in_180_degrees("grid_spacing", grid_spacing)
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
    # As Step 2 refuses a negative time, and an age grid that is not global (when it reads
    # them all at its start); and every distance grid must be on Step 2's grid. Before any
    # grid is made, not when a grid's time comes.
    check_times_are_not_negative(time for _, time in age_grid_filenames_and_times)
    for age_grid_filename, time in age_grid_filenames_and_times:
        if time in distance_grids:
            _check_given_distance_grid(distance_grids[time], time, grid_spacing)
            _check_age_grid_is_global(age_grid_filename)

    def iterate():
        for age_grid_filename, time in age_grid_filenames_and_times:
            if time not in distance_grids:
                continue
            # On Step 2's grid (and NaN where it has no distance), or refused.
            lon, lat, distance_km = _distance_grid(
                distance_grids[time], time, grid_spacing
            )
            yield age_grid_filename, time, lon, lat, distance_km, None

    return skipped, iterate()


def _check_step_2_arguments_or_distance_grids(
    distance_grids, rotation_model, **step_2_arguments
):
    """Raise unless Step 2 can be computed (it has topologies and rotations), or
    `distance_grids` is given without the arguments for computing it (`step_2_arguments`,
    by name)."""
    topological_features = step_2_arguments["topological_features"]
    # (An empty dict is no options, as Step 2 has it.)
    step_2_arguments["contouring_kwargs"] = (
        step_2_arguments["contouring_kwargs"] or None
    )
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


def _checked_step_5_arguments(
    rotation_model,
    *,
    times,
    output_directory,
    static_polygon_filename,
    present_day_age_grid_filename,
    pybacktrack_kwargs,
    decimal_places_in_time,
):
    """Step 5's prerequisites, checked before Steps 1-4 run: what
    generate_paleobathymetry_grids() must be given for it, a usable pyBacktrack, and times
    (those of the age grids) that pyBacktrack can be asked for.

    Returns the spacing of `times`, which is the time increment pyBacktrack is given.
    """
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
    if rotation_model is None or isinstance(rotation_model, pygplates.RotationModel):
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
    # Steps 1-4 have run is finding out too late. (Not named `pybacktrack`, so that the
    # parameter keeps its value.)
    pybacktrack_module = _import_pybacktrack()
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
            "itself, from generate_paleobathymetry_grids()'s own parameters (its memory limit is "
            "max_memory_usage_in_gb)."
        )
    # And that the rest are pyBacktrack's: a misspelt name is its TypeError otherwise,
    # once Step 5 starts.
    _check_pybacktrack_kwargs(pybacktrack_module, pybacktrack_kwargs or {})
    if pybacktrack_kwargs and "use_all_cpus" in pybacktrack_kwargs:
        _pybacktrack_cpus(pybacktrack_kwargs["use_all_cpus"])

    # pyBacktrack generates output at one increment between two times, rather than at a
    # list of times, so the times it is asked for must be describable that way.
    pybacktrack_time_step = uniform_time_step(times)
    # And it generates them again, from the first of each of its calls: they must come
    # out with the names Step 4 writes its grids under, or Step 5 would look for grids
    # that are not there.
    _check_pybacktrack_times(
        sorted(times),
        pybacktrack_time_step,
        resolve_decimal_places_in_time(
            decimal_places_in_time, DEFAULT_DECIMAL_PLACES_IN_TIME
        ),
    )
    # pyBacktrack's grid of points is global, and its ocean is where this grid has an age.
    _check_present_day_age_grid_is_global(present_day_age_grid_filename)
    return pybacktrack_time_step


def generate_paleobathymetry_grids(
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
    continent_polygon_features=None,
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
    """Generate paleobathymetry grids from seafloor-age grids (Steps 1-4, optionally 5).

    For each given time: Step 2 reconstructs ocean points backward through time to compute
    their lifetime-mean distance to the nearest passive continental margin
    (:func:`gplately.generate_passive_margin_distance_grids`); Step 3 predicts sediment
    thickness from that distance and seafloor age
    (:func:`gplately.dutkiewicz_2017_sediment_thickness`, as
    :func:`gplately.generate_sediment_thickness_grids` does); Step 1 converts seafloor age to
    basement depth (:func:`gplately.age_to_basement_depth`); and Step 4 combines them into
    paleobathymetry (:func:`gplately.add_sediment_to_basement_depth`). Each time's age grid
    has the ocean floor of that time, so these cover ocean floor that has since been
    subducted. If `pybacktrack` is true, Step 5 additionally merges them with pyBacktrack's
    paleobathymetry of the crust that exists today (see
    :func:`gplately.merge_pybacktrack_paleobathymetry`), which adds submerged continental
    crust, and replaces Step 4's values on ocean floor that survives to the present day.

    Parameters
    ----------
    rotation_model, proximity_features, topological_features, age_grid_filenames_and_times, time_increment, max_reconstruction_time, anchor_plate_id, proximity_feature_types
        Passed to :func:`gplately.generate_passive_margin_distance_grids`; see its
        docstring. `proximity_features` should be passive-margin continent-ocean-boundary
        line segments (not polygons -- see
        :func:`gplately.generate_passive_margin_distance_grids` for why), and default to
        :data:`gplately.PRESENT_DAY_PASSIVE_MARGINS_FILENAME`. `topological_features` is
        needed unless `distance_grids` is given (and `rotation_model` only for Step 5).
    clamp_distance_km : float or None, default: 3000.0
        Step 2 clamps mean distances above this (km) to it, in the distance grids it
        computes (and writes); ``None`` does not clamp them. Passed to
        :func:`gplately.generate_passive_margin_distance_grids`, and to nothing else: Step 3
        has a limit of its own, the ``max_distance_km`` of
        :func:`gplately.dutkiewicz_2017_sediment_thickness` (3000 km, the greatest distance
        its relationship was fitted over), which holds whatever this is, and which
        `sediment_thickness_kwargs` can change. Not used with `distance_grids`, which are
        taken as they are.
    grid_spacing : float, default: 0.1
        Spacing (degrees) of every grid this produces: Steps 1-4's, and Step 5's. The
        default is that of the age grids GPlately generates and its plate models provide. It
        must divide 180 degrees into a whole number of intervals, as must
        `internal_grid_spacing`.
    internal_grid_spacing : float or None, default: 0.5
        Spacing (degrees) that Step 2 computes distances at, before filtering them up to
        `grid_spacing` (much faster than computing them at `grid_spacing`); ``None``
        computes them directly at `grid_spacing`. See
        :func:`gplately.generate_passive_margin_distance_grids`.
    age_depth_model : str, default: "gdh1"
        Passed to :func:`gplately.age_to_basement_depth` as `model`.
    richards_table_filename : str, optional
        Passed to :func:`gplately.age_to_basement_depth` (only used when `age_depth_model` is
        ``"rhcw18"``). Forwarded to Step 5 as well, so both sides use the same table.
    output_directory : str, optional
        If given, the paleobathymetry grids are written to this directory
        (``paleobathymetry_<time>Ma.nc``), and Step 2's and Step 3's grids to its ``Distances``
        and ``SedimentThickness`` folders (``mean_distance_<grid_spacing>d_<time>.nc`` and
        ``sediment_thickness_<time>Ma.nc``; see `decimal_places_in_time` for how the times
        are written). **Required** if `pybacktrack` is true, since Step 5 merges the Step 4
        grids by reading them back off disk.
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
        default Dutkiewicz et al. (2017) constants, or its ``max_distance_km`` (the greatest
        distance it predicts sediment thickness for: a greater one is taken as that). They
        are checked before Step 2 runs.
    continent_obstacle_features, plate_boundary_obstacle_feature_types, shortest_path_grid_subdivision_depth
        Passed to :func:`gplately.generate_passive_margin_distance_grids` (Step 2). If
        `continent_obstacle_features` is given, distances are routed *around* continents
        instead of taking a great-circle straight line -- see that function's docstring.

        Note the asymmetry with the command line: ``gplately paleobathymetry`` routes around
        continents by *default*, taking the geometries from the plate model. This function
        takes features rather than a model, so it has no way to do that, and a straight line
        is all it can default to.
    continent_polygon_features, contouring_kwargs, contours_as_obstacles
        Passed to :func:`gplately.generate_passive_margin_distance_grids` (Step 2); see its
        docstring. `continent_polygon_features` are continental polygons to contour into
        continents: the passive margins found become Step 2's proximity features and, unless
        `contours_as_obstacles` is false, the continent contours its continent obstacles
        (instead of `proximity_features` and `continent_obstacle_features`, which cannot be
        given with them). Needed for deep time, beyond about 250 Ma, where present-day
        continent-ocean boundaries miss pre-Pangea passive margins. `contouring_kwargs` are
        options for
        :func:`gplately.generate_passive_margins` (its thresholds, say). The continents are
        contoured at every `time_increment`, back as far as Step 2 reconstructs, once the
        checks that could stop the run (Step 5's among them) have passed. Given an
        `output_directory`, the contours, passive margins and subduction zones are written to
        its ``ContinentContours`` folder (see :func:`gplately.generate_passive_margins`; but
        not the continent masks); a later run can reuse them by giving them as
        `proximity_features` and `continent_obstacle_features`.
    distance_grids : dict, optional
        Step 2's grids from an earlier run, to use instead of computing them again (Step 2
        is by far the slowest step, except Step 5): what
        :func:`gplately.generate_passive_margin_distance_grids` returns, mapping each time to a
        ``(lon, lat, distance_km)`` tuple or to a distance grid's filename (read when its
        time comes). They must be on the grid Step 2 produces at `grid_spacing`: longitudes
        from -180 to 180 and latitudes from -90 to 90 (south first), both ends included. Any
        other (north-up, regional or pixel-registered) is refused, since the grids made from
        it are written as that grid. An age grid whose time has none is
        skipped, as Step 2 skips one with no ocean points; none for any of them is an
        error. Step 2's own parameters are not used: giving `proximity_features`,
        `topological_features`, `proximity_feature_types`, `max_reconstruction_time`, the
        obstacles, `continent_polygon_features` or `contouring_kwargs` too is an error, and
        `internal_grid_spacing`, `time_increment`, `clamp_distance_km`,
        `shortest_path_grid_subdivision_depth` and `contours_as_obstacles` are ignored (the
        distances are used as given, clamped or not).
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
        ``[0, 0.15, 0.3, 0.45]`` at one decimal place, for instance, where Step 4 would
        write ``_0.5Ma.nc`` and pyBacktrack look for ``_0.4Ma.nc``. That is refused before
        any step runs (a `ValueError`): give the times one more decimal place than the step
        needs and the question does not arise.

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
        pyBacktrack backtracks from the present day); required if `pybacktrack` is true. It
        must be global, as the other age grids must (see
        :func:`gplately.generate_passive_margin_distance_grids`).
    return_grids : bool, default: True
        Whether to return the paleobathymetry grids. ``False`` returns each grid's filename
        instead, and keeps no grid once it is written, so it needs `output_directory`. Use
        it for long runs at fine spacings: at 0.1 degrees each grid is about 52 MB.
    nprocs, max_memory_usage_in_gb
        The most processes to use (default all CPUs but one), and the most memory (default
        75% of what this process may use), in Step 2 (see
        :func:`gplately.generate_passive_margin_distance_grids`) and Step 5 (see `pybacktrack`). Steps 1, 3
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
        grid is (see :func:`gplately.generate_passive_margin_distance_grids`). Reflects Step
        4's output even when `pybacktrack` is true (Step 5's merged grids are written to
        ``<output_directory>/PaleobathymetryPyBacktrack/`` but not re-loaded into the
        returned dict, to avoid a second, potentially large, disk read).

        The grids Steps 1-4 write have longitudes from -180 to 180 and 64-bit values; those
        pyBacktrack writes in Step 5 have longitudes from 0 to 360 and 32-bit values, on the
        same nodes. :func:`gplately.read_netcdf_grid` reads both onto -180 to 180 with
        ``realign=True``.
    """
    distance_output_dir = (
        os.path.join(output_directory, "Distances") if output_directory else None
    )
    sediment_thickness_output_dir = (
        os.path.join(output_directory, "SedimentThickness")
        if output_directory
        else None
    )

    _check_step_2_arguments_or_distance_grids(
        distance_grids,
        rotation_model,
        proximity_features=proximity_features,
        continent_polygon_features=continent_polygon_features,
        contouring_kwargs=contouring_kwargs,
        topological_features=topological_features,
        proximity_feature_types=proximity_feature_types,
        max_reconstruction_time=max_reconstruction_time,
        continent_obstacle_features=continent_obstacle_features,
        plate_boundary_obstacle_feature_types=plate_boundary_obstacle_feature_types,
    )
    # Step 2's own default unless given.
    distance_grid_kwargs = {}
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
    # Step 2 checks these when it runs. Checked here for when it does not (with
    # distance_grids), and Step 5 would otherwise be the first to: after Steps 1-4.
    resolve_nprocs(nprocs)
    check_max_memory_usage_in_gb(max_memory_usage_in_gb)

    # Probed now, and the result thrown away, so that an unusable model name or an
    # unreadable lookup table is reported before Step 2 runs rather than from Step 4 at the
    # end of it. (The table is cached, so Step 4 does not pay for this twice.)
    age_to_basement_depth(
        0.0, model=age_depth_model, richards_table_filename=richards_table_filename
    )
    # Step 3's arguments likewise: a misspelt name, or too few coefficients, would otherwise
    # be reported when Step 2 hands over its first grid. (Step 3 has its own distance limit:
    # clamp_distance_km is Step 2's, and clamps the distance grids only.)
    sediment_thickness_grid_kwargs = dict(sediment_thickness_kwargs or {})
    dutkiewicz_2017_sediment_thickness(0.0, 0.0, **sediment_thickness_grid_kwargs)

    # Every Step 5 prerequisite is checked here rather than at the Step 5 call at the end
    # of this function, so that a request Step 5 cannot satisfy is rejected before Steps
    # 1-4 spend hours producing grids it will not be able to merge.
    pybacktrack_time_step = None
    if pybacktrack:
        pybacktrack_time_step = _checked_step_5_arguments(
            rotation_model,
            times=[time for _, time in age_grid_filenames_and_times],
            output_directory=output_directory,
            static_polygon_filename=static_polygon_filename,
            present_day_age_grid_filename=present_day_age_grid_filename,
            pybacktrack_kwargs=pybacktrack_kwargs,
            decimal_places_in_time=decimal_places_in_time,
        )

    # Forward the caller's value unresolved to each step, so that when it is None each
    # output keeps the default that reproduces the filenames of the workflow it was ported
    # from -- in particular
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

    # Nothing is computed (nor any continent contoured) until a grid is asked for. The age
    # grids Step 2 will skip (with no ocean points, or no grid given) are known now, though,
    # so a skip that rules out Step 5 stops the run here.
    if distance_grids is not None:
        skipped, distance_grids = _given_distance_grids(
            distance_grids, age_grid_filenames_and_times, grid_spacing
        )
    else:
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
            proximity_feature_types=proximity_feature_types,
            continent_obstacle_features=continent_obstacle_features,
            shortest_path_grid_subdivision_depth=shortest_path_grid_subdivision_depth,
            continent_polygon_features=continent_polygon_features,
            contouring_kwargs=contouring_kwargs,
            contours_as_obstacles=contours_as_obstacles,
            contour_output_directory=(
                os.path.join(output_directory, "ContinentContours")
                if output_directory
                else None
            ),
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
            paleobathymetry_m = add_sediment_to_basement_depth(
                basement_depth_m, sediment_thickness_m
            )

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
                # (The directories as they are, whatever characters they have: only the
                # filenames are templates.)
                output_file_prefix=os.path.join(
                    _literal_in_template(pybacktrack_output_dir),
                    "paleobathymetry_${time}Ma.nc",
                ),
                merge_paleobathymetry_filename_format=os.path.join(
                    _literal_in_template(output_directory),
                    "paleobathymetry_${time}Ma.nc",
                ),
                rotation_filenames=rotation_model,
                static_polygon_filename=static_polygon_filename,
                present_day_age_grid_filename=present_day_age_grid_filename,
                grid_spacing_degrees=grid_spacing,
                oldest_time=times[-1],
                youngest_time=times[0],
                # The spacing of the times Steps 1-4 produced grids for -- not the increment
                # Step 2 reconstructs by. Passing the latter makes pyBacktrack generate a
                # different set of times than Steps 1-4 did, and then look for Step 4 grids at
                # times that were never written.
                time_step=pybacktrack_time_step,
                age_depth_model=age_depth_model,
                richards_table_filename=richards_table_filename,
                anchor_plate_id=anchor_plate_id,
                decimal_places_in_time=requested_decimal_places_in_time,
                # The same memory limit as Steps 1-4.
                max_memory_usage_in_gb=max_memory_usage_in_gb,
                **step_5_kwargs,
            )

    return results

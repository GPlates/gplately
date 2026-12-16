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

"""Dynamically-contoured passive margins through time.

A port of `simple_paleobathymetry
<https://github.com/EarthByte/simple_paleobathymetry>`__'s
``generate_continent_contours.py``, built entirely on gplately's own continent-contouring
engine (:class:`gplately.ptt.continent_contours.ContinentContouring`). See `gplately#446
<https://github.com/GPlates/gplately/issues/446>`__.

The same use case exists in EarthByte's `continent-contouring
<https://github.com/EarthByte/continent-contouring>`__ as ``create_passive_margins.py``, but
this descends from the *simple_paleobathymetry* version rather than that one: it splits a
contour by walking ``get_points()`` where ``create_passive_margins.py`` walks
``get_segments()``, and it inherits bug fixes the other had not had applied. One behaviour
*is* taken from ``create_passive_margins.py`` -- the valid-time epsilon below, which the
ancestor lacks. The
parameter defaults here likewise follow the `paleobathymetry-workflow
<https://github.com/EarthByte/paleobathymetry-workflow>`__ set that
*simple_paleobathymetry* adopted (0.25 degree spacing, no area threshold, an
800,000 km2 exclusion threshold, no buffer, 500 km subduction distance) -- they are
defensible against that set, and differ from ``create_passive_margins.py``'s.

For each requested time, reconstructed continental polygons are contoured into continents
(:class:`gplately.ptt.continent_contours.ContouredContinent` -- see that engine); each contour
is then split into **passive margin** segments by removing the parts that lie close to a
subduction zone (those are **active** margins). This is also what
`simple_paleobathymetry <https://github.com/EarthByte/simple_paleobathymetry>`__ uses as its
optional dynamically-contoured alternative to a static continent-ocean-boundary (COB)
line-segment file for :func:`gplately.generate_distance_grids`'s proximity target (see that
function's docstring, and *simple_paleobathymetry*'s README, "Step 2") -- unlike a static COB
file, contouring re-derives every paleo-margin at each time step, so it also captures passive
margins that existed in the past but not at present day.

* :func:`passive_margin_polylines` -- split one continent-contour polyline into its
  passive-margin segments (the core "use case" logic).
* :func:`generate_passive_margins` -- the full driver: contour continents through time and
  split each contour, using :class:`gplately.ptt.continent_contours.ContinentContouring`.
"""

import itertools
import logging
import math
import os

import pygplates

from ._grids import write_netcdf_grid
from ._utils import (
    DEFAULT_DECIMAL_PLACES_IN_TIME,
    check_times_are_distinct_in_filenames,
    format_time_in_filename,
    resolve_decimal_places_in_time,
)
from ..ptt.continent_contours import ContinentContouring

logger = logging.getLogger("gplately")

# Subtracted from each feature's begin time so that a feature covering one time slice ends
# just before the next slice's feature begins. Taken from continent-contouring's
# create_passive_margins.py, which does this in three places; the ancestor this module
# otherwise follows (simple_paleobathymetry's generate_continent_contours.py) has no
# equivalent, so this is adopted from the sibling rather than restored from the ancestor. Without it the slices share their boundary
# instant and every feature overlaps its neighbour there, which shows up in GPlates as two
# sets of margins drawn on top of each other at every interval boundary.
_VALID_TIME_EPSILON = 1e-4

__all__ = ["passive_margin_polylines", "generate_passive_margins"]

# A contouring process's memory, generously: measured with Muller et al. (2019) at 0.25 degree
# spacing, a process peaks at about 0.6 GB -- about 0.3 GB for Python, gplately and the
# features, and 170 bytes per point of the contouring grid. Used only to cap how many run.
_CONTOUR_PROCESS_BYTES = int(1e9)
_CONTOUR_BYTES_PER_GRID_POINT = 250


def passive_margin_polylines(
    contour_polyline, subduction_zone_lines, max_distance_radians
):
    """Split a continent-contour polyline into its passive-margin segments.

    A great-circle-arc segment of the contour is an **active margin** if it lies within
    `max_distance_radians` of any subduction-zone line; everything else is a **passive
    margin**. Consecutive passive-margin arcs are joined into single polylines.

    Parameters
    ----------
    contour_polyline : pygplates.PolylineOnSphere
        One contour of a contoured continent (see
        :meth:`gplately.ptt.continent_contours.ContouredContinent.get_contours`).
    subduction_zone_lines : sequence of pygplates.GeometryOnSphere
        Resolved subduction-zone geometries at the same reconstruction time.
    max_distance_radians : float
        A contour segment within this distance (radians) of a subduction zone is active;
        everything else is passive.

    Returns
    -------
    list of pygplates.PolylineOnSphere
        The passive-margin segments of `contour_polyline` (possibly empty, if the whole
        contour is an active margin).
    """
    points = list(contour_polyline.get_points())
    if len(points) < 2:
        return []

    def _near_subduction(point0, point1):
        if not subduction_zone_lines:
            return False
        segment = pygplates.PolylineOnSphere([point0, point1])
        for subduction_zone_line in subduction_zone_lines:
            if (
                pygplates.GeometryOnSphere.distance(
                    segment, subduction_zone_line, max_distance_radians
                )
                is not None
            ):
                return True
        return False

    # Continent contours are closed rings (points[0] == points[-1]). If we split them
    # starting from points[0] as-is, a passive-margin stretch that happens to straddle that
    # arbitrary start/end point would be cut into two separate output polylines instead of
    # one. Avoid this by rotating the ring to start right after an active edge (if any),
    # so the array boundary never falls in the middle of a passive stretch.
    #
    # This is a deliberate deviation, not a port: no ancestor does it -- neither
    # simple_paleobathymetry's generate_continent_contours.py nor continent-contouring's
    # create_passive_margins.py rotates the ring. It is an improvement, in that where a
    # passive stretch straddles the seam they emit two polylines for what is one margin,
    # but it means feature counts and individual polyline lengths differ from those
    # workflows' reference passive_margin_features.gpmlz. The union of arcs is unchanged,
    # so any comparison against a reference should be made on that rather than on counts.
    if points[0] == points[-1] and len(points) > 2:
        unique_points = points[:-1]
        n = len(unique_points)
        for offset in range(n):
            if _near_subduction(unique_points[offset - 1], unique_points[offset]):
                rotated = unique_points[offset:] + unique_points[:offset]
                points = rotated + [rotated[0]]
                break
        # If no active edge was found, the whole ring is one passive margin; leave `points`
        # as-is (the loop below will still return it as a single closed polyline).

    margins = []
    run = [points[0]]
    for i in range(1, len(points)):
        if _near_subduction(points[i - 1], points[i]):
            if len(run) >= 2:
                margins.append(pygplates.PolylineOnSphere(run))
            run = [points[i]]
        else:
            run.append(points[i])
    if len(run) >= 2:
        margins.append(pygplates.PolylineOnSphere(run))
    return margins


def generate_passive_margins(
    rotation_model,
    # Everything after this point must be passed by name. These signatures are long, and
    # several of their parameters are interchangeable by type but not by meaning -- passing
    # topological features where proximity features go is silent and produces a plausible
    # grid. This is also the only chance to impose it: the names are about to be released.
    *,
    continent_features,
    topological_features,
    times,
    point_spacing_degrees=0.25,
    area_threshold_square_kms=0.0,
    buffer_and_gap_distance_kms=0.0,
    exclusion_area_threshold_square_kms=800000.0,
    separation_distance_threshold_radians=None,
    max_distance_of_subduction_from_active_margin_kms=500.0,
    anchor_plate_id=0,
    time_step=1.0,
    output_directory=None,
    decimal_places_in_time=None,
    nprocs=-2,
    max_memory_usage_in_gb=None,
):
    """Dynamically contour continents through time and split each contour into passive margins.

    Parameters
    ----------
    rotation_model : pygplates.RotationModel, or any argument accepted by its constructor
        The rotation model.
    continent_features : any argument accepted by pygplates.FeaturesFunctionArgument
        The continental polygons (or cratons) to contour -- *not* COB line segments or
        boundaries; see :class:`gplately.ptt.continent_contours.ContinentContouring`.
    topological_features : any argument accepted by pygplates.FeaturesFunctionArgument
        The topological plate boundary / network features, used to resolve subduction zones
        (which mark active margins) at each time.
    times : sequence of float
        Reconstruction times (Ma) to contour.
    point_spacing_degrees : float, default: 0.25
        Grid spacing (degrees) of the point grid used to contour/aggregate the continental
        polygons into continents.
    area_threshold_square_kms : float, default: 0.0
        Contoured continents smaller than this are excluded.
    buffer_and_gap_distance_kms : float, default: 0.0
        Expand continents ocean-ward by this distance (also closes small gaps between nearby
        continental polygons) before contouring.
    exclusion_area_threshold_square_kms : float, default: 800000.0
        Enclosed interior gaps (e.g. lakes) smaller than this are dropped (i.e. filled in as
        continental crust) rather than left as holes in the contour.
    separation_distance_threshold_radians : float, optional
        Continental polygons closer than this are merged into the same continent. Defaults to
        :data:`gplately.ptt.continent_contours.DEFAULT_CONTINENT_SEPARATION_DISTANCE_THRESHOLD_RADIANS`
        (a small numerical-tolerance value) if not given.
    max_distance_of_subduction_from_active_margin_kms : float, default: 500.0
        A contour segment within this distance of a subduction zone is an active margin;
        everything else is a passive margin (see :func:`passive_margin_polylines`).
    anchor_plate_id : int, default: 0
        Anchor plate used to build `rotation_model` (ignored if `rotation_model` is already a
        :class:`pygplates.RotationModel`).
    time_step : float, default: 1.0
        Used only to set each output feature's valid-time window (``time +/- 0.5 *
        time_step``), so a feature is only "visible" at its own reconstruction time when
        loaded back into GPlates. Should match the spacing of `times`, if they're evenly
        spaced.
    output_directory : str, optional
        If given, writes ``continent_contour_features.gpmlz`` and
        ``passive_margin_features.gpmlz`` (the aggregated feature collections, across all
        `times`), plus one ``continent_mask_<time>.nc`` per time (a global grid, 1.0 where
        continental crust, 0.0 elsewhere, at `point_spacing_degrees` resolution).
    decimal_places_in_time : int, optional
        Decimal places of the reconstruction time in the ``continent_mask_<time>.nc`` filenames. Defaults to 0,
        reproducing the filenames of the workflow this was ported from. Times that are not
        distinct at this resolution would overwrite each other, so a clash raises
        `ValueError` rather than silently discarding grids -- raise this value when using a
        fractional time step. It is the same rule as pyBacktrack's
        ``output_file_decimal_places_in_time``.
    nprocs : int, default: -2
        The most processes to contour in: a positive number, or a negative number counting
        back from all the CPUs this process may use (``-1`` for all of them, ``-2``, the
        default, for all but one), as for :class:`gplately.TopologySeafloorGrid`. The times
        are independent, so they are split between the processes, which are started with
        loky (through joblib) and need no ``if __name__ == "__main__":`` guard in the
        calling script. The results are the same however many run. Fewer run if there are
        fewer times, or too little memory (see `max_memory_usage_in_gb`).
    max_memory_usage_in_gb : float, optional
        The most memory (GB) to use, counting this process's as well as the contouring
        processes' (as for :func:`gplately.generate_distance_grids`). Defaults to 75% of the
        memory this process may use. A contouring process is reckoned at about 1 GB plus 250
        bytes per point of the contouring grid, which is generous: about 0.6 GB at the default
        spacing. If even one does not fit, a warning is logged and contouring goes ahead on
        one. Every time's continent mask is kept, to be returned, and counted against the limit:
        about 1 MB per time at the default spacing, and 6.5 MB at 0.1 degrees.

    Returns
    -------
    dict
        ``{"continent_contour_features": pygplates.FeatureCollection,
        "passive_margin_features": pygplates.FeatureCollection,
        "continent_masks": {time: numpy.ndarray}}`` -- the continent-ocean-boundary contours
        (every contour around continental crust, both passive and active margins), the
        passive-margin subset of those contours, and each time's continental-crust mask.
    """
    earth_radius_km = pygplates.Earth.mean_radius_in_kms

    rotation_model = pygplates.RotationModel(
        rotation_model, default_anchor_plate_id=anchor_plate_id
    )
    continent_feature_list = pygplates.FeaturesFunctionArgument(
        continent_features
    ).get_features()
    topological_feature_list = pygplates.FeaturesFunctionArgument(
        topological_features
    ).get_features()

    # Omitted rather than passed as None when unset, and it has to stay that way: the
    # engine reads an explicit None as *zero* separation
    # (gplately.ptt.continent_contours.ContinentContouring), which merges nothing and is a
    # different result from its own default. "Simplifying" this into an unconditional
    # keyword argument would change the output without changing anything visible here.
    contourer_kwargs = {}
    if separation_distance_threshold_radians is not None:
        contourer_kwargs["continent_separation_distance_threshold_radians"] = (
            separation_distance_threshold_radians
        )
    contourer_kwargs.update(
        continent_contouring_point_spacing_degrees=point_spacing_degrees,
        continent_contouring_area_threshold_steradians=(
            area_threshold_square_kms / (earth_radius_km * earth_radius_km)
        ),
        continent_contouring_buffer_and_gap_distance_radians=(
            buffer_and_gap_distance_kms / earth_radius_km
        ),
        continent_exclusion_area_threshold_steradians=(
            exclusion_area_threshold_square_kms / (earth_radius_km * earth_radius_km)
        ),
    )
    from ..utils.compute_resources import (
        check_max_memory_usage_in_gb,
        memory_limit_and_budget_bytes,
        resolve_nprocs,
        worker_processes,
    )

    max_workers = resolve_nprocs(nprocs)
    check_max_memory_usage_in_gb(max_memory_usage_in_gb)
    # Checked here, so a bad value is reported now, rather than from inside each process
    # after the features have been sent to it (or not at all, with no times).
    if not (math.isfinite(point_spacing_degrees) and point_spacing_degrees > 0):
        raise ValueError(
            f"point_spacing_degrees must be positive, not {point_spacing_degrees!r}."
        )
    for name, value in (
        ("area_threshold_square_kms", area_threshold_square_kms),
        ("buffer_and_gap_distance_kms", buffer_and_gap_distance_kms),
        ("exclusion_area_threshold_square_kms", exclusion_area_threshold_square_kms),
        (
            "max_distance_of_subduction_from_active_margin_kms",
            max_distance_of_subduction_from_active_margin_kms,
        ),
        (
            "separation_distance_threshold_radians",
            separation_distance_threshold_radians,
        ),
    ):
        if value is not None and not (math.isfinite(value) and value >= 0):
            raise ValueError(f"{name} must not be negative, not {value!r}.")
    # Materialised because the filename check below walks it before the main loop does.
    times = [float(time) for time in times]
    decimal_places_in_time = resolve_decimal_places_in_time(
        decimal_places_in_time, DEFAULT_DECIMAL_PLACES_IN_TIME
    )
    if output_directory:
        check_times_are_distinct_in_filenames(
            times, decimal_places_in_time, "continent_mask_{}.nc"
        )
        os.makedirs(output_directory, exist_ok=True)

    # Everything a worker needs, in a form that pickles.
    setup = {
        "rotation_model": rotation_model,
        "continent_features": continent_feature_list,
        "topological_features": topological_feature_list,
        "contourer_kwargs": contourer_kwargs,
        "max_distance_radians": (
            max_distance_of_subduction_from_active_margin_kms / earth_radius_km
        ),
    }
    # As many processes as the memory allows.
    grid_points = (math.floor(360.0 / point_spacing_degrees) + 1) * (
        math.floor(180.0 / point_spacing_degrees) + 1
    )
    # Less the continent masks this process keeps, to return: one byte per point per time.
    limit_bytes, budget_bytes = memory_limit_and_budget_bytes(
        max_memory_usage_in_gb, reserve_bytes=grid_points * len(times)
    )
    process_bytes = _CONTOUR_PROCESS_BYTES + _CONTOUR_BYTES_PER_GRID_POINT * grid_points
    processes_that_fit = int(budget_bytes // process_bytes)
    if times and processes_that_fit < 1:
        logger.warning(
            "Contouring may exceed the memory limit (%.1f GB) even on one process. Raise "
            "max_memory_usage_in_gb (--max-memory-gb), or use a coarser "
            "point_spacing_degrees.",
            limit_bytes / 1e9,
        )
    max_workers = max(1, min(max_workers, processes_that_fit))

    # Chunks of consecutive times, two per process, so each process's setup (a contourer, and
    # the features sent to it) is shared by several times.
    num_workers = min(max_workers, len(times)) if times else 1
    chunk_size = max(1, math.ceil(len(times) / (2 * num_workers)))
    chunks = [
        times[start : start + chunk_size] for start in range(0, len(times), chunk_size)
    ]
    num_workers = min(num_workers, len(chunks)) if chunks else 1
    # Features are built here, in order of time, so the output is the same however many
    # processes contoured it.
    contour_features = []
    passive_margin_features = []
    continent_masks = {}

    def add(chunk_result):
        for time, continent_mask, contours_and_margins in chunk_result:
            continent_masks[time] = continent_mask
            for contour, margins in contours_and_margins:
                contour_feature = pygplates.Feature()
                contour_feature.set_geometry(contour)
                contour_feature.set_valid_time(
                    time + 0.5 * time_step - _VALID_TIME_EPSILON,
                    time - 0.5 * time_step,
                )
                contour_features.append(contour_feature)
                for margin in margins:
                    margin_feature = pygplates.Feature()
                    margin_feature.set_geometry(margin)
                    margin_feature.set_valid_time(
                        time + 0.5 * time_step - _VALID_TIME_EPSILON,
                        time - 0.5 * time_step,
                    )
                    passive_margin_features.append(margin_feature)
            if output_directory:
                mask_path = os.path.join(
                    output_directory,
                    "continent_mask_{}.nc".format(
                        format_time_in_filename(time, decimal_places_in_time)
                    ),
                )
                write_netcdf_grid(mask_path, continent_mask.astype("float64"))

    if num_workers == 1:
        for chunk in chunks:
            add(_contour_times(setup, chunk))
    else:
        # Workers of this call's own, stopped when it is done (or fails). In order of time.
        # (Every result is kept, so there is nothing to gain by limiting how many wait.)
        with worker_processes(num_workers) as executor:
            for chunk_result in executor.map(
                _contour_times, itertools.repeat(setup, len(chunks)), chunks
            ):
                add(chunk_result)
    contour_feature_collection = pygplates.FeatureCollection(contour_features)
    passive_margin_feature_collection = pygplates.FeatureCollection(
        passive_margin_features
    )

    if output_directory:
        contour_feature_collection.write(
            os.path.join(output_directory, "continent_contour_features.gpmlz")
        )
        passive_margin_feature_collection.write(
            os.path.join(output_directory, "passive_margin_features.gpmlz")
        )

    return {
        "continent_contour_features": contour_feature_collection,
        "passive_margin_features": passive_margin_feature_collection,
        "continent_masks": continent_masks,
    }


def _contour_times(setup, times):
    """Contour the continents at each of `times`, and split each contour into passive margins.

    Runs in the main process or a worker, so it takes only what pickles (see
    `generate_passive_margins`). Returns a list of
    ``(time, continent_mask, [(contour, passive_margins), ...])``, in the order of `times`.
    """
    contourer = ContinentContouring(
        setup["rotation_model"],
        setup["continent_features"],
        **setup["contourer_kwargs"],
    )
    results = []
    for time in times:
        subduction_zone_lines = []
        resolved_topologies = []
        shared_boundary_sections = []
        pygplates.resolve_topologies(
            setup["topological_features"],
            setup["rotation_model"],
            resolved_topologies,
            time,
            shared_boundary_sections,
        )
        for shared_boundary_section in shared_boundary_sections:
            if (
                shared_boundary_section.get_feature().get_feature_type()
                == pygplates.FeatureType.gpml_subduction_zone
            ):
                for (
                    shared_sub_segment
                ) in shared_boundary_section.get_shared_sub_segments():
                    subduction_zone_lines.append(
                        shared_sub_segment.get_resolved_geometry()
                    )
        continent_mask, contoured_continents = (
            contourer.get_continent_mask_and_contoured_continents(time)
        )
        contours_and_margins = []
        for contoured_continent in contoured_continents:
            for contour in contoured_continent.get_contours():
                contours_and_margins.append(
                    (
                        contour,
                        passive_margin_polylines(
                            contour,
                            subduction_zone_lines,
                            setup["max_distance_radians"],
                        ),
                    )
                )
        results.append((time, continent_mask, contours_and_margins))
    return results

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
engine (:class:`gplately.ContinentContouring`). See `gplately#446
<https://github.com/GPlates/gplately/issues/446>`__.

The same use case exists in EarthByte's `continent-contouring
<https://github.com/EarthByte/continent-contouring>`__ as ``create_passive_margins.py``, but
this descends from the *simple_paleobathymetry* version rather than that one: it splits a
contour by walking ``get_points()`` where ``create_passive_margins.py`` walks
``get_segments()``, and it inherits bug fixes the other had not had applied. Some behaviour
*is* taken from ``create_passive_margins.py``, which the ancestor lacks: the valid-time
epsilon below, the ``subduction_zone_features`` output, thresholds that can be functions of
time (and the buffer/gap of continent or polygon), and a buffer/gap per continental polygon.
The ancestor's own opt-in buffer/gap ramp is :func:`buffer_and_gap_ramp`. The
parameter defaults here likewise follow the `paleobathymetry-workflow
<https://github.com/EarthByte/paleobathymetry-workflow>`__ set that
*simple_paleobathymetry* adopted (0.25 degree spacing, no area threshold, an
800,000 km2 exclusion threshold, no buffer, 500 km subduction distance) -- they are
defensible against that set, and differ from ``create_passive_margins.py``'s.

For each requested time, reconstructed continental polygons are contoured into continents
(:class:`gplately.ContouredContinent` -- see that engine); each contour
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
  split each contour, using :class:`gplately.ContinentContouring`.
* :func:`buffer_and_gap_ramp` -- a buffer/gap distance that ramps down through Pangea's
  assembly, for deep-time runs.
"""

import inspect
import itertools
import logging
import math
import os

import numpy as np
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

__all__ = [
    "passive_margin_polylines",
    "generate_passive_margins",
    "buffer_and_gap_ramp",
]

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
        :meth:`gplately.ContouredContinent.get_contours`).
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
        # Whether the arc ending at each point is active, tested once per arc: finding an
        # active edge here and the split below both need it, and it is where the time goes.
        arc_ending_at_is_active = [
            _near_subduction(unique_points[index - 1], unique_points[index])
            for index in range(n)
        ]
        offset = next(
            (index for index in range(n) if arc_ending_at_is_active[index]), None
        )
        if offset is not None:
            rotated = unique_points[offset:] + unique_points[:offset]
            points = rotated + [rotated[0]]
        else:
            # No active edge, so the whole ring is one passive margin; leave `points` as-is
            # (the loop below will still return it as a single closed polyline).
            offset = 0
        # The arcs of `points`, in order.
        is_active = [arc_ending_at_is_active[(offset + i) % n] for i in range(1, n + 1)]
    else:
        is_active = [
            _near_subduction(points[i - 1], points[i]) for i in range(1, len(points))
        ]

    margins = []
    run = [points[0]]
    for i in range(1, len(points)):
        if is_active[i - 1]:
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
    buffer_and_gap_distance_kms=None,
    polygon_buffer_and_gap_distance_kms=None,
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

    The thresholds below can each be a number or a function, as in EarthByte's
    ``create_passive_margins.py``, which can vary them with time (and, for the buffer/gap
    distances, by continent or polygon). They are given in km and km² (the separation
    distance in radians), as in *simple_paleobathymetry*, and a function returns the same
    units. They are converted to radians and steradians, the units of
    :class:`gplately.ContinentContouring`, with the Earth's mean radius
    (:data:`pygplates.Earth.mean_radius_in_kms`, 6371.009 km).

    Parameters
    ----------
    rotation_model : pygplates.RotationModel, or any argument accepted by its constructor
        The rotation model.
    continent_features : any argument accepted by pygplates.FeaturesFunctionArgument
        The continental polygons (or cratons) to contour -- *not* COB line segments or
        boundaries; see :class:`gplately.ContinentContouring`.
    topological_features : any argument accepted by pygplates.FeaturesFunctionArgument
        The topological plate boundary / network features, used to resolve subduction zones
        (which mark active margins) at each time.
    times : sequence of float
        Reconstruction times (Ma) to contour.
    point_spacing_degrees : float, default: 0.25
        Grid spacing (degrees) of the point grid used to contour/aggregate the continental
        polygons into continents.
    area_threshold_square_kms : float or callable, default: 0.0
        Contoured continents smaller than this are excluded. A function takes the time (Ma).
    buffer_and_gap_distance_kms : float or callable, optional
        Expand each contoured continent ocean-ward by this distance (also closing small gaps
        between nearby continents) before contouring. None, the default, is no buffer. A
        function takes the time (Ma), and optionally the contoured continent
        (:class:`gplately.ContouredContinent`), and optionally a list of
        the ``pygplates.ReconstructedFeatureGeometry`` polygons it contours (whose features give
        their plate IDs). :func:`buffer_and_gap_ramp` makes one that ramps down through Pangea's
        assembly, for deep-time runs.
    polygon_buffer_and_gap_distance_kms : float or callable, optional
        Expand each continental polygon instead, by this distance, before contouring. A
        function takes the time (Ma), and optionally the polygon (a
        ``pygplates.ReconstructedFeatureGeometry``, whose feature gives its plate ID). Cannot
        be given with `buffer_and_gap_distance_kms`.
    exclusion_area_threshold_square_kms : float or callable, default: 800000.0
        Enclosed interior gaps (e.g. lakes) smaller than this are dropped (i.e. filled in as
        continental crust) rather than left as holes in the contour. A function takes the time
        (Ma).
    separation_distance_threshold_radians : float or callable, optional
        Continental polygons closer than this are merged into the same continent. A function
        takes the time (Ma). Defaults to :class:`gplately.ContinentContouring`'s default,
        1e-4 radians (about 0.6 km), a numerical tolerance for polygons that abut.
    max_distance_of_subduction_from_active_margin_kms : float, default: 500.0
        A contour segment within this distance of a subduction zone is an active margin;
        everything else is a passive margin (see :func:`passive_margin_polylines`).
    anchor_plate_id : int, default: 0
        The anchor plate: the frame everything is computed in. It applies even when
        `rotation_model` is already a :class:`pygplates.RotationModel`, overriding that
        model's own default anchor plate.
    time_step : float, default: 1.0
        Used only to set each output feature's valid-time window (``time +/- 0.5 *
        time_step``), so a feature is only "visible" at its own reconstruction time when
        loaded back into GPlates. Should match the spacing of `times`, if they're evenly
        spaced.
    output_directory : str, optional
        If given, writes ``continent_contour_features.gpmlz``,
        ``passive_margin_features.gpmlz`` and ``subduction_zone_features.gpmlz`` (the
        aggregated feature collections, across all `times`), plus one
        ``continent_mask_<time>.nc`` per time (a global grid, 1.0 where continental crust, 0.0
        elsewhere, at `point_spacing_degrees` resolution).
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
        "subduction_zone_features": pygplates.FeatureCollection,
        "continent_masks": {time: numpy.ndarray}}`` -- the continent-ocean-boundary contours
        (every contour around continental crust, both passive and active margins), the
        passive-margin subset of those contours, the subduction zones that made the rest
        active margins (one feature per subduction zone per time), and each time's
        continental-crust mask.

    Examples
    --------
    *simple_paleobathymetry*'s deep-time buffer/gap ramp, for each contoured continent:

    .. code-block:: python

        margins = gplately.generate_passive_margins(
            rotation_files,
            continent_features=continental_polygons,
            topological_features=topologies,
            times=range(0, 410, 10),
            time_step=10,
            buffer_and_gap_distance_kms=gplately.buffer_and_gap_ramp(),
        )

    Or a buffer/gap for each continental polygon, from its plate ID (here 100 km for two
    plates before 200 Ma, and none otherwise):

    .. code-block:: python

        def polygon_buffer_and_gap_kms(time, polygon):
            plate_id = polygon.get_feature().get_reconstruction_plate_id()
            return 100.0 if time > 200 and plate_id in (701, 714) else 0.0

        margins = gplately.generate_passive_margins(
            rotation_files,
            continent_features=continental_polygons,
            topological_features=topologies,
            times=range(0, 410, 10),
            time_step=10,
            polygon_buffer_and_gap_distance_kms=polygon_buffer_and_gap_kms,
        )
    """
    # Checked (and converted for the engine) before anything is loaded.
    contourer_kwargs = _contourer_kwargs(
        point_spacing_degrees=point_spacing_degrees,
        area_threshold_square_kms=area_threshold_square_kms,
        buffer_and_gap_distance_kms=buffer_and_gap_distance_kms,
        polygon_buffer_and_gap_distance_kms=polygon_buffer_and_gap_distance_kms,
        exclusion_area_threshold_square_kms=exclusion_area_threshold_square_kms,
        separation_distance_threshold_radians=separation_distance_threshold_radians,
        max_distance_of_subduction_from_active_margin_kms=(
            max_distance_of_subduction_from_active_margin_kms
        ),
    )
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

    from ..utils.compute_resources import (
        check_max_memory_usage_in_gb,
        memory_limit_and_budget_bytes,
        resolve_nprocs,
        worker_processes,
    )

    max_workers = resolve_nprocs(nprocs)
    check_max_memory_usage_in_gb(max_memory_usage_in_gb)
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
    subduction_zone_features = []
    continent_masks = {}

    def snapshot(geometry, time):
        """A feature of `geometry` as it is at `time`, valid for that time step only.

        Its plate is the anchor plate, so it reconstructs to where it is at its own time
        (the contouring is in the anchor plate's frame), and to the right place in another
        anchor plate's frame. Without one it would be plate 0, which only stays put when the
        anchor plate is 0 too.
        """
        feature = pygplates.Feature()
        feature.set_geometry(geometry)
        feature.set_reconstruction_plate_id(anchor_plate_id)
        feature.set_valid_time(
            time + 0.5 * time_step - _VALID_TIME_EPSILON,
            time - 0.5 * time_step,
        )
        return feature

    def add(chunk_result):
        for (
            time,
            continent_mask,
            contours_and_margins,
            subduction_zone_sections,
        ) in chunk_result:
            continent_masks[time] = continent_mask
            # One feature per subduction zone, with the parts of it that bound plates at this
            # time. As create_passive_margins.py writes them (to show which margins were
            # active, for checking): plain features, without the subduction zone's type,
            # name or polarity.
            for subduction_zone_lines in subduction_zone_sections:
                subduction_zone_features.append(snapshot(subduction_zone_lines, time))
            for contour, margins in contours_and_margins:
                contour_features.append(snapshot(contour, time))
                for margin in margins:
                    passive_margin_features.append(snapshot(margin, time))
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
    subduction_zone_feature_collection = pygplates.FeatureCollection(
        subduction_zone_features
    )

    if output_directory:
        contour_feature_collection.write(
            os.path.join(output_directory, "continent_contour_features.gpmlz")
        )
        passive_margin_feature_collection.write(
            os.path.join(output_directory, "passive_margin_features.gpmlz")
        )
        subduction_zone_feature_collection.write(
            os.path.join(output_directory, "subduction_zone_features.gpmlz")
        )

    return {
        "continent_contour_features": contour_feature_collection,
        "passive_margin_features": passive_margin_feature_collection,
        "subduction_zone_features": subduction_zone_feature_collection,
        "continent_masks": continent_masks,
    }


def buffer_and_gap_ramp(
    pre_pangea_time=300.0,
    post_pangea_time=250.0,
    pre_pangea_distance_degrees=2.5,
    post_pangea_distance_degrees=0.0,
    small_continent_area_threshold_square_kms=500000.0,
):
    """A buffer/gap distance that ramps down through Pangea's assembly, for deep-time runs.

    *simple_paleobathymetry*'s opt-in ``buffer_and_gap_mode: ramp``, with its defaults. Pass
    the result as :func:`generate_passive_margins`'s `buffer_and_gap_distance_kms`. Before
    `pre_pangea_time` (Ma) each contoured continent is expanded by
    `pre_pangea_distance_degrees`, after `post_pangea_time` by
    `post_pangea_distance_degrees`, and in between by a linear interpolation of the two; a
    continent smaller than `small_continent_area_threshold_square_kms` gets that distance
    reduced in proportion to its area. Pre-Pangea passive margins are poorly captured by
    present-day continent-ocean boundaries, and the larger buffer closes the gaps between
    the continental blocks that assembled it.

    Returns
    -------
    callable
        A function of the time (Ma) and the contoured continent, returning the buffer/gap
        distance in km.
    """
    for name, value in (
        ("pre_pangea_time", pre_pangea_time),
        ("post_pangea_time", post_pangea_time),
        ("pre_pangea_distance_degrees", pre_pangea_distance_degrees),
        ("post_pangea_distance_degrees", post_pangea_distance_degrees),
        (
            "small_continent_area_threshold_square_kms",
            small_continent_area_threshold_square_kms,
        ),
    ):
        if not (math.isfinite(value) and value >= 0):
            raise ValueError(f"{name} must not be negative, not {value!r}.")
    if not pre_pangea_time > post_pangea_time:
        raise ValueError(
            f"pre_pangea_time ({pre_pangea_time}) must be older than post_pangea_time "
            f"({post_pangea_time})."
        )
    return _BufferAndGapRamp(
        float(pre_pangea_time),
        float(post_pangea_time),
        float(pre_pangea_distance_degrees),
        float(post_pangea_distance_degrees),
        float(small_continent_area_threshold_square_kms),
    )


class _BufferAndGapRamp:
    """What :func:`buffer_and_gap_ramp` returns (a class, so that it pickles and prints)."""

    def __init__(
        self,
        pre_pangea_time,
        post_pangea_time,
        pre_pangea_distance_degrees,
        post_pangea_distance_degrees,
        small_continent_area_threshold_square_kms,
    ):
        self.pre_pangea_time = pre_pangea_time
        self.post_pangea_time = post_pangea_time
        self.pre_pangea_distance_degrees = pre_pangea_distance_degrees
        self.post_pangea_distance_degrees = post_pangea_distance_degrees
        self.small_continent_area_threshold_square_kms = (
            small_continent_area_threshold_square_kms
        )

    def __call__(self, time, contoured_continent):
        # As simple_paleobathymetry's _make_buffer_and_gap_ramp(), in radians and steradians.
        earth_radius_km = pygplates.Earth.mean_radius_in_kms
        pre_radians = math.radians(self.pre_pangea_distance_degrees)
        post_radians = math.radians(self.post_pangea_distance_degrees)
        if time > self.pre_pangea_time:
            distance_radians = pre_radians
        elif time < self.post_pangea_time:
            distance_radians = post_radians
        else:
            interp = float(time - self.post_pangea_time) / (
                self.pre_pangea_time - self.post_pangea_time
            )
            distance_radians = interp * pre_radians + (1 - interp) * post_radians
        area_threshold_steradians = self.small_continent_area_threshold_square_kms / (
            earth_radius_km * earth_radius_km
        )
        area_steradians = contoured_continent.get_area()
        if area_steradians < area_threshold_steradians:
            distance_radians *= area_steradians / area_threshold_steradians
        return distance_radians * earth_radius_km

    def __repr__(self):
        return (
            f"buffer_and_gap_ramp(pre_pangea_time={self.pre_pangea_time!r}, "
            f"post_pangea_time={self.post_pangea_time!r}, "
            f"pre_pangea_distance_degrees={self.pre_pangea_distance_degrees!r}, "
            f"post_pangea_distance_degrees={self.post_pangea_distance_degrees!r}, "
            "small_continent_area_threshold_square_kms="
            f"{self.small_continent_area_threshold_square_kms!r})"
        )


def _contourer_kwargs(
    *,
    point_spacing_degrees,
    area_threshold_square_kms,
    buffer_and_gap_distance_kms,
    polygon_buffer_and_gap_distance_kms,
    exclusion_area_threshold_square_kms,
    separation_distance_threshold_radians,
    max_distance_of_subduction_from_active_margin_kms,
):
    """generate_passive_margins()'s contouring options, checked, as ContinentContouring's.

    Loads nothing, so a bad value is reported before any work: here rather than from inside
    each process after the features have been sent to it (or not at all, with no times).
    """
    earth_radius_km = pygplates.Earth.mean_radius_in_kms
    if (
        buffer_and_gap_distance_kms is not None
        and polygon_buffer_and_gap_distance_kms is not None
    ):
        raise ValueError(
            "Give buffer_and_gap_distance_kms (per contoured continent) or "
            "polygon_buffer_and_gap_distance_kms (per continental polygon), not both."
        )
    if isinstance(polygon_buffer_and_gap_distance_kms, _BufferAndGapRamp):
        raise TypeError(
            "buffer_and_gap_ramp() is a buffer/gap for each contoured continent (it scales "
            "by a continent's area): pass it as buffer_and_gap_distance_kms, not "
            "polygon_buffer_and_gap_distance_kms."
        )
    radians = earth_radius_km
    steradians = earth_radius_km * earth_radius_km
    # Omitted rather than passed as None when unset, and it has to stay that way: the
    # engine reads an explicit None as *zero* separation
    # (gplately.ptt.continent_contours.ContinentContouring), which merges nothing and is a
    # different result from its own default. "Simplifying" this into an unconditional
    # keyword argument would change the output without changing anything visible here.
    contourer_kwargs = {}
    if separation_distance_threshold_radians is not None:
        contourer_kwargs["continent_separation_distance_threshold_radians"] = (
            _in_engine_units(
                "separation_distance_threshold_radians",
                separation_distance_threshold_radians,
                1.0,
            )
        )
    # Likewise omitted when unset: the engine takes a different path for a polygon buffer of
    # zero than for none.
    if polygon_buffer_and_gap_distance_kms is not None:
        contourer_kwargs["continent_polygon_buffer_and_gap_distance_radians"] = (
            _in_engine_units(
                "polygon_buffer_and_gap_distance_kms",
                polygon_buffer_and_gap_distance_kms,
                radians,
                max_arguments=2,
            )
        )
    contourer_kwargs.update(
        continent_contouring_point_spacing_degrees=point_spacing_degrees,
        continent_contouring_area_threshold_steradians=_in_engine_units(
            "area_threshold_square_kms", area_threshold_square_kms, steradians
        ),
        # None (no buffer) is the same to the engine as zero.
        continent_contouring_buffer_and_gap_distance_radians=_in_engine_units(
            "buffer_and_gap_distance_kms",
            buffer_and_gap_distance_kms,
            radians,
            max_arguments=3,
        ),
        continent_exclusion_area_threshold_steradians=_in_engine_units(
            "exclusion_area_threshold_square_kms",
            exclusion_area_threshold_square_kms,
            steradians,
        ),
    )
    if not (math.isfinite(point_spacing_degrees) and point_spacing_degrees > 0):
        raise ValueError(
            f"point_spacing_degrees must be positive, not {point_spacing_degrees!r}."
        )
    # (The thresholds are checked as they are converted, above.)
    if not (
        math.isfinite(max_distance_of_subduction_from_active_margin_kms)
        and max_distance_of_subduction_from_active_margin_kms >= 0
    ):
        raise ValueError(
            "max_distance_of_subduction_from_active_margin_kms must not be negative, not "
            f"{max_distance_of_subduction_from_active_margin_kms!r}."
        )
    return contourer_kwargs


def _checked_contouring_options(options):
    """Check `options` for generate_passive_margins() before any work: its own, and valid."""
    parameters = inspect.signature(generate_passive_margins).parameters
    unknown = sorted(set(options) - set(parameters))
    if unknown:
        raise TypeError(
            f"{', '.join(unknown)} {'is' if len(unknown) == 1 else 'are'} not "
            "generate_passive_margins() options."
        )
    _contourer_kwargs(
        **{
            name: options.get(name, parameters[name].default)
            for name in inspect.signature(_contourer_kwargs).parameters
        }
    )


def _in_engine_units(name, value, per_engine_unit, max_arguments=1):
    """`value` (a number, or a function returning one) in ContinentContouring's units.

    `per_engine_unit` is how many of `value`'s units make one of the engine's (km per radian,
    say). A function is wrapped to check and convert what it returns, keeping its number of
    arguments, which the engine reads to decide what to pass it.
    """
    if value is None:
        return None
    if not callable(value):
        return _non_negative_number(name, value) / per_engine_unit
    try:
        num_arguments = len(inspect.signature(value).parameters)
    except (TypeError, ValueError):
        raise TypeError(
            f"{name} is a function whose arguments cannot be told (from its signature)."
        ) from None
    if not 1 <= num_arguments <= max_arguments:
        raise TypeError(
            f"{name} is a function of {num_arguments} argument(s), not "
            + ("1 (the time)." if max_arguments == 1 else f"1 to {max_arguments}.")
        )

    def checked(result, time):
        return _non_negative_number(name, result, time) / per_engine_unit

    if num_arguments == 1:

        def converted(time):
            return checked(value(time), time)

    elif num_arguments == 2:

        def converted(time, second):
            return checked(value(time, second), time)

    else:

        def converted(time, second, third):
            return checked(value(time, second, third), time)

    return converted


def _non_negative_number(name, value, time=None):
    """`value` as a float, if it is a non-negative number (`time` if a function returned it)."""
    what = name if time is None else f"{name}'s function, at {time} Ma,"
    number = None
    if not isinstance(value, (bool, np.bool_, str, bytes)):
        try:
            number = float(value)
        except (TypeError, ValueError):
            pass
    if number is None:
        raise TypeError(
            f"{name} must be a number, or a function returning one, not {value!r}."
            if time is None
            else f"{what} returned {value!r}, not a number."
        )
    if not (math.isfinite(number) and number >= 0):
        raise ValueError(
            f"{name} must not be negative, not {value!r}."
            if time is None
            else f"{what} returned {value!r}, which must not be negative."
        )
    return number


def _contour_times(setup, times):
    """Contour the continents at each of `times`, and split each contour into passive margins.

    Runs in the main process or a worker, so it takes only what pickles (see
    `generate_passive_margins`). Returns a list of
    ``(time, continent_mask, [(contour, passive_margins), ...], subduction_zone_sections)``,
    in the order of `times`, where `subduction_zone_sections` has a list of lines for each
    subduction zone.
    """
    contourer = ContinentContouring(
        setup["rotation_model"],
        setup["continent_features"],
        **setup["contourer_kwargs"],
    )
    results = []
    for time in times:
        subduction_zone_lines = []
        subduction_zone_sections = []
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
                section_lines = [
                    shared_sub_segment.get_resolved_geometry()
                    for shared_sub_segment in shared_boundary_section.get_shared_sub_segments()
                ]
                subduction_zone_lines.extend(section_lines)
                subduction_zone_sections.append(section_lines)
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
        results.append(
            (time, continent_mask, contours_and_margins, subduction_zone_sections)
        )
    return results

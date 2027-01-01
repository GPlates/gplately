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

For each requested time, reconstructed continental polygons are contoured into continents
(:class:`gplately.ContouredContinent` -- see that engine); each contour is then split into
**passive margin** segments by removing the parts that lie close to a subduction zone (those
are **active** margins). The passive margins can be the proximity target of
:func:`gplately.generate_passive_margin_distance_grids`, in place of a static
continent-ocean-boundary (COB) line-segment file: contouring re-derives every paleo-margin at
each time step, so it also captures passive margins that existed in the past but not at
present day. See `gplately#446 <https://github.com/GPlates/gplately/issues/446>`__.

Built on gplately's own continent-contouring engine (:class:`gplately.ContinentContouring`),
this is a port of simple_paleobathymetry's ``generate_continent_contours.py``. EarthByte's
`continent-contouring <https://github.com/EarthByte/continent-contouring>`__ does the same in
``create_passive_margins.py``, splitting a contour by walking ``get_segments()`` where this
walks ``get_points()``, and some of its behaviour is taken here too: the valid-time epsilon (in
``continent_contouring.py``), the ``subduction_zone_features`` output, thresholds that can be
functions of time (and of the buffer/gap of continent or polygon), and a buffer/gap per
continental polygon. The parameter defaults follow `paleobathymetry-workflow
<https://github.com/EarthByte/paleobathymetry-workflow>`__ (0.25 degree spacing, no area
threshold, an 800,000 km2 exclusion threshold, no buffer, 500 km subduction distance), and
differ from ``create_passive_margins.py``'s. A deep-time buffer/gap ramp is
:func:`gplately.continent_contouring_buffer_and_gap_ramp`.

* ``_passive_margin_polylines()`` (private) -- split one continent-contour polyline into its
  passive-margin segments (the core "use case" logic).
* :func:`generate_passive_margins` -- the full driver: contour continents through time and
  split each contour. The contouring through time is ``continent_contouring.py``'s, which
  :func:`gplately.continent_contouring_buffer_and_gap_ramp` is from too.
"""

import inspect
import logging
import math
import os

import pygplates

from .continent_contouring import (
    _CONTOUR_OPTIONS,
    _check_time_step,
    _contour_through_time,
    _contourer_kwargs,
    _snapshot,
)

logger = logging.getLogger("gplately")

__all__ = [
    "generate_passive_margins",
]

# The options that shape the contours and the passive margins: what a caller that sets the
# rest of generate_passive_margins()'s parameters from its own (Step 2, say) lets its callers
# give it.
_CONTOURING_OPTIONS = (
    *_CONTOUR_OPTIONS,
    "max_distance_of_subduction_from_active_margin_kms",
)


def _passive_margin_polylines(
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
    continent_polygon_features,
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

    The contouring is :func:`gplately.generate_continent_contours`'s (which is for the
    contours alone, without topologies).

    The thresholds below can each be a number or a function, as in EarthByte's
    ``create_passive_margins.py``, which can vary them with time (and, for the buffer/gap
    distances, by continent or polygon). They are given in km and km² (the separation
    distance in radians), and a function returns the same
    units. They are converted to radians and steradians, the units of
    :class:`gplately.ContinentContouring`, with the Earth's mean radius
    (:data:`pygplates.Earth.mean_radius_in_kms`, 6371.009 km).

    Parameters
    ----------
    rotation_model : pygplates.RotationModel, or any argument accepted by its constructor
        The rotation model.
    continent_polygon_features : any argument accepted by pygplates.FeaturesFunctionArgument
        The continental polygons (or cratons) to contour -- *not* COB line segments or
        boundaries; see :class:`gplately.ContinentContouring`.
    topological_features : any argument accepted by pygplates.FeaturesFunctionArgument
        The topological plate boundary / network features, used to resolve subduction zones
        (which mark active margins) at each time.
    times : sequence of float
        Reconstruction times (Ma) to contour. Each time's passive margins are valid for its
        own time step only (see `time_step`). So as the proximity features of
        :func:`gplately.generate_passive_margin_distance_grids` (Step 2 of the
        paleobathymetry workflow), they are needed at every time step it takes: every one
        of its `time_increment` from its youngest age grid's time back to the oldest time
        it reconstructs ocean points to, which is far past the oldest age grid's time (the
        age of the oldest ocean floor in the age grids, or its `max_reconstruction_time`),
        with `time_step` equal to that increment. At a time step with none, Step 2 has
        nothing to measure to, and warns. Its `continent_polygon_features` contours at
        those time steps itself.
    point_spacing_degrees : float, default: 0.25
        Grid spacing (degrees) of the point grid used to contour/aggregate the continental
        polygons into continents.
    area_threshold_square_kms : float or callable, default: 0.0
        Contoured continents smaller than this are excluded. A function takes the time (Ma).
    buffer_and_gap_distance_kms : float or callable, optional
        Expand each contoured continent ocean-ward by this distance (also closing small gaps
        between nearby continents) before contouring. None, the default, is no buffer. A
        function takes the time (Ma), and optionally the contoured continent
        (:class:`gplately.ContouredContinent`), and optionally a list of the
        ``pygplates.ReconstructedFeatureGeometry`` polygons it contours (whose features give
        their plate IDs). :func:`gplately.continent_contouring_buffer_and_gap_ramp` makes
        one that ramps down through Pangea's assembly, for deep-time runs.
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
        everything else is a passive margin.
    anchor_plate_id : int, default: 0
        The anchor plate: the frame everything is computed in. It applies even when
        `rotation_model` is already a :class:`pygplates.RotationModel`, overriding that
        model's own default anchor plate.
    time_step : float, default: 1.0
        Used only to set each output feature's valid-time window (``time +/- 0.5 *
        time_step``), so a feature is only "visible" at its own reconstruction time when
        loaded back into GPlates. Should match the spacing of `times`, if they're evenly
        spaced: with a smaller one, the times between have no features (see `times`). Must
        be positive.
    output_directory : str, optional
        If given, writes ``continent_contour_features.gpmlz``,
        ``passive_margin_features.gpmlz`` and ``subduction_zone_features.gpmlz`` (the
        aggregated feature collections, across all `times`), plus one
        ``continent_mask_<time>.nc`` per time (a global grid, 1.0 where continental crust, 0.0
        elsewhere, at `point_spacing_degrees` resolution).
    decimal_places_in_time : int, optional
        Decimal places of the reconstruction time in the ``continent_mask_<time>.nc``
        filenames. Defaults to 0, reproducing the filenames of the workflow this was ported
        from. Times that are not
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
        processes' (as for :func:`gplately.generate_passive_margin_distance_grids`).
        Defaults to 75% of the memory this process may use. A contouring process is reckoned
        at about 1 GB plus 250 bytes per point of the contouring grid (1.3 GB at the default
        spacing), which is generous: one was measured at about 0.6 GB there. If even one
        does not fit, a warning is logged
        and contouring goes ahead on one. Every time's continent mask is kept, to be
        returned, and counted against the limit: about 1 MB per time at the default spacing,
        and 6.5 MB at 0.1 degrees.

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
    The deep-time buffer/gap ramp, for each contoured continent:

    .. code-block:: python

        margins = gplately.generate_passive_margins(
            rotation_files,
            continent_polygon_features=continental_polygons,
            topological_features=topologies,
            times=range(0, 410, 10),
            time_step=10,
            buffer_and_gap_distance_kms=gplately.continent_contouring_buffer_and_gap_ramp(),
        )

    Or a buffer/gap for each continental polygon, from its plate ID (here 100 km for two
    plates before 200 Ma, and none otherwise):

    .. code-block:: python

        def polygon_buffer_and_gap_kms(time, polygon):
            plate_id = polygon.get_feature().get_reconstruction_plate_id()
            return 100.0 if time > 200 and plate_id in (701, 714) else 0.0

        margins = gplately.generate_passive_margins(
            rotation_files,
            continent_polygon_features=continental_polygons,
            topological_features=topologies,
            times=range(0, 410, 10),
            time_step=10,
            polygon_buffer_and_gap_distance_kms=polygon_buffer_and_gap_kms,
        )
    """
    return _generate_passive_margins(
        rotation_model,
        continent_polygon_features=continent_polygon_features,
        topological_features=topological_features,
        times=times,
        contouring_options={
            "point_spacing_degrees": point_spacing_degrees,
            "area_threshold_square_kms": area_threshold_square_kms,
            "buffer_and_gap_distance_kms": buffer_and_gap_distance_kms,
            "polygon_buffer_and_gap_distance_kms": polygon_buffer_and_gap_distance_kms,
            "exclusion_area_threshold_square_kms": exclusion_area_threshold_square_kms,
            "separation_distance_threshold_radians": separation_distance_threshold_radians,
            "max_distance_of_subduction_from_active_margin_kms": (
                max_distance_of_subduction_from_active_margin_kms
            ),
        },
        anchor_plate_id=anchor_plate_id,
        time_step=time_step,
        output_directory=output_directory,
        decimal_places_in_time=decimal_places_in_time,
        nprocs=nprocs,
        max_memory_usage_in_gb=max_memory_usage_in_gb,
    )


def _generate_passive_margins(
    rotation_model,
    *,
    continent_polygon_features,
    topological_features,
    times,
    contouring_options,
    anchor_plate_id,
    time_step,
    output_directory,
    decimal_places_in_time,
    nprocs,
    max_memory_usage_in_gb,
    continent_masks=True,
    keep_continent_masks=True,
):
    """generate_passive_margins(), with its contouring options as a dict
    (``_CONTOURING_OPTIONS``, any not given their defaults: Step 2's `contouring_kwargs`), and
    without the continent masks for a caller with no use for them (``continent_masks=False``:
    then neither kept, returned nor written), or without keeping them to return, for one that
    only wants the files written (``keep_continent_masks=False``)."""
    # Checked (and converted for the engine) before anything is loaded.
    _check_time_step(time_step)
    contourer_kwargs, max_distance_of_subduction_from_active_margin_kms = (
        _checked_contouring_options(contouring_options)
    )

    rotation_model = pygplates.RotationModel(
        rotation_model, default_anchor_plate_id=anchor_plate_id
    )
    continent_feature_list = pygplates.FeaturesFunctionArgument(
        continent_polygon_features
    ).get_features()
    topological_feature_list = pygplates.FeaturesFunctionArgument(
        topological_features
    ).get_features()

    contour_features, continent_masks, used = _contour_through_time(
        rotation_model,
        continent_feature_list,
        times,
        contourer_kwargs=contourer_kwargs,
        point_spacing_degrees=contourer_kwargs[
            "continent_contouring_point_spacing_degrees"
        ],
        anchor_plate_id=anchor_plate_id,
        time_step=time_step,
        output_directory=output_directory,
        decimal_places_in_time=decimal_places_in_time,
        nprocs=nprocs,
        max_memory_usage_in_gb=max_memory_usage_in_gb,
        continent_masks=continent_masks,
        keep_continent_masks=keep_continent_masks,
        use=_passive_margins_at,
        use_setup={
            "rotation_model": rotation_model,
            "topological_features": topological_feature_list,
            "max_distance_radians": (
                max_distance_of_subduction_from_active_margin_kms
                / pygplates.Earth.mean_radius_in_kms
            ),
        },
    )
    # In order of time, as the contours are.
    passive_margin_features = []
    subduction_zone_features = []
    for time, (margins_of_each_contour, subduction_zone_sections) in used:
        # One feature per subduction zone, with the parts of it that bound plates at this
        # time. As create_passive_margins.py writes them (to show which margins were active,
        # for checking): plain features, without the subduction zone's type, name or
        # polarity.
        subduction_zone_features.extend(
            _snapshot(subduction_zone_lines, time, time_step, anchor_plate_id)
            for subduction_zone_lines in subduction_zone_sections
        )
        passive_margin_features.extend(
            _snapshot(margin, time, time_step, anchor_plate_id)
            for margins in margins_of_each_contour
            for margin in margins
        )
    passive_margin_feature_collection = pygplates.FeatureCollection(
        passive_margin_features
    )
    subduction_zone_feature_collection = pygplates.FeatureCollection(
        subduction_zone_features
    )
    if output_directory:
        passive_margin_feature_collection.write(
            os.path.join(output_directory, "passive_margin_features.gpmlz")
        )
        subduction_zone_feature_collection.write(
            os.path.join(output_directory, "subduction_zone_features.gpmlz")
        )

    return {
        "continent_contour_features": contour_features,
        "passive_margin_features": passive_margin_feature_collection,
        "subduction_zone_features": subduction_zone_feature_collection,
        "continent_masks": continent_masks,
    }


def _check_max_distance_of_subduction(
    max_distance_of_subduction_from_active_margin_kms,
):
    if not math.isfinite(max_distance_of_subduction_from_active_margin_kms):
        raise ValueError(
            "max_distance_of_subduction_from_active_margin_kms must be a finite number, "
            f"not {max_distance_of_subduction_from_active_margin_kms!r}."
        )
    if max_distance_of_subduction_from_active_margin_kms < 0:
        raise ValueError(
            "max_distance_of_subduction_from_active_margin_kms must not be negative, not "
            f"{max_distance_of_subduction_from_active_margin_kms!r}."
        )


def _checked_contouring_options(options):
    """Check `options` for generate_passive_margins() before any work: contouring options
    (``_CONTOURING_OPTIONS``), and valid.

    Returns ContinentContouring's arguments for them (any not given, their defaults), and the
    distance from a subduction zone within which a margin is active (km).
    """
    unknown = sorted(set(options) - set(_CONTOURING_OPTIONS))
    if unknown:
        raise TypeError(
            f"{', '.join(unknown)} "
            + (
                "is not a contouring option"
                if len(unknown) == 1
                else "are not contouring options"
            )
            + f"; those are {', '.join(_CONTOURING_OPTIONS)}."
        )
    parameters = inspect.signature(generate_passive_margins).parameters
    values = {
        name: options.get(name, parameters[name].default)
        for name in _CONTOURING_OPTIONS
    }
    contourer_kwargs = _contourer_kwargs(
        **{name: values[name] for name in _CONTOUR_OPTIONS}
    )
    max_distance_kms = values["max_distance_of_subduction_from_active_margin_kms"]
    _check_max_distance_of_subduction(max_distance_kms)
    return contourer_kwargs, max_distance_kms


def _passive_margins_at(use_setup, time, contours):
    """The passive margins of each of `contours`, at `time`, and the subduction zones that
    make the rest of them active margins (a list of lines for each subduction zone).

    Runs where the contours are contoured, perhaps in another process (see
    `_contour_through_time`).
    """
    subduction_zone_lines = []
    subduction_zone_sections = []
    resolved_topologies = []
    shared_boundary_sections = []
    pygplates.resolve_topologies(
        use_setup["topological_features"],
        use_setup["rotation_model"],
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
    margins_of_each_contour = [
        _passive_margin_polylines(
            contour, subduction_zone_lines, use_setup["max_distance_radians"]
        )
        for contour in contours
    ]
    return margins_of_each_contour, subduction_zone_sections

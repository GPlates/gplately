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

"""Distance-to-passive-margin grids for ocean crust (Step 2 of the paleobathymetry workflow).

This is a port of the core engine in EarthByte's `predicting-sediment-thickness
<https://github.com/EarthByte/predicting-sediment-thickness>`__
(``ocean_basin_proximity.py``; see `gplately#445
<https://github.com/GPlates/gplately/issues/445>`__). Step 3, which predicts sediment
thickness from these grids, is :mod:`gplately.grids.sediment_thickness`.

* :func:`generate_passive_margin_distance_grids` -- for each ocean point in a seafloor-age
  grid, reconstruct it backward through time (from the reconstruction time to its formation
  age at a mid-ocean ridge) and compute its *lifetime-mean* distance to the nearest
  "proximity" feature (typically passive-margin continent-ocean-boundary line segments).

Its `proximity_features` need not be a static COB line-segment file --
:func:`gplately.generate_passive_margins`'s dynamically-contoured ``passive_margin_features``
(`gplately#446 <https://github.com/GPlates/gplately/issues/446>`__) can be passed straight in
instead, which also captures passive margins that existed in the past but not at present day
(see that function's docstring).

Its `continent_obstacle_features` routes distances *around* continents (rather than a
great-circle straight line that may cut through land) -- see its docstring and
:mod:`gplately.lib.shortest_path`, a port of predicting-sediment-thickness's
``shortest_path.py``.

**Not yet included here:** the "topological proximity features" mode of
``ocean_basin_proximity.py`` (measuring distance to resolved plate-boundary sections rather
than static/reconstructed features) -- only non-topological proximity features (e.g. COB line
segments, or the ``passive_margin_features`` from
:func:`gplately.generate_passive_margins`) are supported.
"""

import contextlib
import logging
import math
import numbers
import os
from importlib.resources import files

import numpy as np
import pygplates

from ._grids import _sample_age_grid, read_netcdf_grid, write_netcdf_grid
from ._utils import (
    DEFAULT_DISTANCE_GRID_DECIMAL_PLACES_IN_TIME,
    check_time_increment_covers_times,
    check_times_are_distinct_in_filenames,
    time_index_at_or_after,
    distance_grid_filename,
    format_spacing_in_filename,
    intervals_in_180_degrees,
    resolve_decimal_places_in_time,
)
from ..lib import shortest_path
from ..ptt.utils.proximity_query import find_closest_geometries_to_points

#: The present-day passive-margin continent-ocean-boundary (COB) line segments that GPlately
#: ships (Müller et al., 2016, made compatible with Zahirovic et al., 2022), as an absolute
#: filename. Step 2 (:func:`gplately.generate_passive_margin_distance_grids`, and so
#: :func:`gplately.generate_paleobathymetry_grids`) measures distances to them unless given proximity
#: features of its own. They suit most EarthByte Mesozoic-Cenozoic plate models published up to
#: 2022, but not those with substantially altered continent-ocean boundaries (the Clennett and
#: Alfonso families), nor passive margins from before Pangea's breakup (beyond about 250 Ma).
#: See ``gplately/data/Global_EarthByte_GPlates_PresentDay_COBs.README.md``.
PRESENT_DAY_PASSIVE_MARGINS_FILENAME = str(
    files("gplately").joinpath("data", "Global_EarthByte_GPlates_PresentDay_COBs.gpmlz")
)
# They do not capture passive margins from before Pangea's breakup.
_DEFAULT_PROXIMITY_FEATURES_OLDEST_TIME = 250.0
# Step 2 warns of that only if more than this share of the ocean points formed before then:
# most models have a patch or two of older crust (Zahirovic et al., 2022: 0.02-0.13% of the
# points, in the eastern Mediterranean), too little for the warning to mean much.
_DEFAULT_PROXIMITY_FEATURES_WARNING_SHARE = 0.01

_DEFAULT_PLATE_BOUNDARY_OBSTACLE_FEATURE_TYPES = (
    pygplates.FeatureType.gpml_mid_ocean_ridge,
    pygplates.FeatureType.gpml_subduction_zone,
)

logger = logging.getLogger("gplately")

__all__ = [
    "PRESENT_DAY_PASSIVE_MARGINS_FILENAME",
    "generate_passive_margin_distance_grids",
]


def _generate_input_points_grid(grid_spacing_degrees):
    """Generate a global, gridline-registered lon/lat point grid at the given spacing.

    Parameters
    ----------
    grid_spacing_degrees : float
        Spacing between points, in degrees. Must be positive, and divide 180 degrees into a
        whole number of intervals.

    Returns
    -------
    lon_1d, lat_1d : numpy.ndarray
        1-D coordinate arrays, from -180 to 180 and from -90 to 90, both endpoints included.
    lon_flat, lat_flat : numpy.ndarray
        The corresponding flattened (lon, lat) coordinates of every point in the grid, in
        row-major (lat-major) order matching a ``(lat, lon)``-shaped 2-D grid.

    Raises
    ------
    ValueError
        If `grid_spacing_degrees` is not positive, or does not divide 180 degrees.
    """
    intervals = intervals_in_180_degrees("grid_spacing_degrees", grid_spacing_degrees)

    num_lon = 2 * intervals + 1
    num_lat = intervals + 1
    lon_1d = np.linspace(-180.0, 180.0, num_lon)
    lat_1d = np.linspace(-90.0, 90.0, num_lat)

    lon_grid, lat_grid = np.meshgrid(lon_1d, lat_1d)  # each shaped (num_lat, num_lon)
    return lon_1d, lat_1d, lon_grid.ravel(), lat_grid.ravel()


# Upscaled points are queried this many at a time, to bound the memory of the neighbour
# arrays (6 distances and 6 indices per point) at fine output spacings.
_UPSCALE_POINTS_PER_QUERY = 500_000


def _upscale_mean_distances(
    mean_distance_km,
    internal_lon_flat,
    internal_lat_flat,
    internal_grid_spacing,
    output_lon_flat,
    output_lat_flat,
    output_is_ocean,
):
    """Filter mean distances from a coarse internal grid up to a finer output grid.

    A port of ``calculate_upscaled_mask_interpolation_params()`` and
    ``write_upscaled_grd_file()`` in predicting-sediment-thickness's
    ``ocean_basin_proximity.py``. Each output point the age grid marks as ocean takes a
    weighted average of the internal points within ``1.2 * internal_grid_spacing`` of it (at
    most 6, for a uniform grid), with a weight that falls from its maximum at zero distance
    to nearly zero at that radius. Distances are measured in longitude/latitude degrees, as
    in ``ocean_basin_proximity.py``, not along the sphere. An
    output point that is not ocean, or that has no internal point with a mean distance within
    the radius, is NaN.

    Parameters
    ----------
    mean_distance_km : numpy.ndarray
        Mean distance at each internal point (NaN where there is none), flattened to match
        `internal_lon_flat` and `internal_lat_flat`.
    internal_lon_flat, internal_lat_flat : numpy.ndarray
        Coordinates (degrees) of the internal points.
    internal_grid_spacing : float
        Spacing (degrees) of the internal points.
    output_lon_flat, output_lat_flat : numpy.ndarray
        Coordinates (degrees) of the output points.
    output_is_ocean : numpy.ndarray of bool
        Whether the age grid has a value at each output point.

    Returns
    -------
    numpy.ndarray
        The filtered mean distance at each output point.
    """
    from scipy.spatial import cKDTree

    upscaled = np.full(output_lon_flat.shape, np.nan)

    has_mean = np.isfinite(mean_distance_km)
    source_lon_lats = np.column_stack(
        (internal_lon_flat[has_mean], internal_lat_flat[has_mean])
    )
    source_means = mean_distance_km[has_mean]
    num_sources = source_means.size
    if num_sources == 0:
        return upscaled

    # Between sqrt(1^2 + 0.5^2) = 1.118 and sqrt(1^2 + 1^2) = 1.414 grid spacings, so it
    # captures at most the 6 nearest internal points.
    search_radius = 1.2 * internal_grid_spacing
    source_kdtree = cKDTree(source_lon_lats)

    ocean_indices = np.flatnonzero(output_is_ocean)
    for start in range(0, ocean_indices.size, _UPSCALE_POINTS_PER_QUERY):
        indices = ocean_indices[start : start + _UPSCALE_POINTS_PER_QUERY]
        distances, neighbours = source_kdtree.query(
            np.column_stack((output_lon_flat[indices], output_lat_flat[indices])),
            k=6,
            # ocean_basin_proximity.py includes a point exactly at the search radius (it uses
            # query_ball_tree), whereas this bound is exclusive.
            distance_upper_bound=np.nextafter(search_radius, np.inf),
        )
        found = np.isfinite(distances)
        # A missing neighbour's distance is infinite; its weight is zeroed below.
        distances = np.where(found, distances, 0.0)

        # Linear from 'search_radius' at the centre to ~0 at the radius, divided by a term
        # linear from 1 at the centre to 3 at the radius for a steeper drop-off. The 1.0001
        # keeps the weight non-zero at the radius itself, so the normalisation below never
        # divides by zero for a point with at least one neighbour.
        weights = np.where(
            found,
            (1.0001 * search_radius - distances) / (1 + 2 * distances / search_radius),
            0.0,
        )
        has_neighbour = found.any(axis=1)
        weights = weights[has_neighbour]
        weights *= (1.0 / weights.sum(axis=1))[:, np.newaxis]

        # Missing neighbours are indexed `num_sources`; their weight is zero, so any valid
        # index will do in their place.
        neighbours = np.where(found, neighbours, 0)[has_neighbour]
        upscaled[indices[has_neighbour]] = np.sum(
            source_means[neighbours] * weights, axis=1
        )

    return upscaled


# Each task processes at least this many consecutive age grids, so that the work done once per
# time step for all of them -- resolving topologies, reconstructing the proximity features,
# building the obstacle grid and its distance grid -- is shared widely. From
# ocean_basin_proximity.py's min_num_age_grids_per_task.
_MIN_AGE_GRIDS_PER_TASK = 10

# A task's memory is estimated from these until it is measured, and is measured only when
# these say memory might limit the plan. They are deliberately generous:
# predicting-sediment-thickness's figure for a task's fixed cost (2.3 GB), and about 1.5
# times the per-point costs measured with pyGPlates 1.1 (126 bytes per point held, 600-700
# more while stepping).
_GENEROUS_TASK_FIXED_BYTES = int(2.5e9)
_GENEROUS_HELD_BYTES_PER_POINT = 200
_GENEROUS_STEP_BYTES_PER_POINT = 1000

# The part of a task's routing grid (shortest_path.Grid, with its obstacle and distance grids)
# that grows with its subdivision depth, at the default depth of 6: each extra depth takes
# four times as much of it. Measured with pyGPlates 1.1, routing around Müller et al. (2019)'s
# coastlines took a task about 90 MB at depth 6 (which the fixed cost above covers), 190 MB
# at 7, 730 MB at 8 and 2.9 GB at 9: about three quarters of it the grids themselves, and the
# rest what building them at each time step needs for a while.
_ROUTING_GRID_GROWING_BYTES_AT_DEPTH_6 = int(5e7)

# Building a routing grid's obstacle and distance grids at a time step takes this much more
# memory for a while, as a share of what is held once they are built (it measured 0.35 at
# depths 7 to 9). Measuring a task only sees what is held.
_ROUTING_GRID_BUILD_SHARE = 0.4

# Lower bounds on measured per-point costs, in case the allocator reuses memory freed earlier
# and the measured increase comes out near zero.
_MIN_HELD_BYTES_PER_POINT = 100
_MIN_STEP_BYTES_PER_POINT = 400

# Measured memory figures go into the plan multiplied by this, for what measuring at one time
# misses (topologies differ through time) and for the noise in measuring at all.
_MEMORY_SAFETY_FACTOR = 1.25

# The main process holds about this many output-sized grids at once while it finishes each
# age grid (filtering up, writing, and in generate_paleobathymetry_grids() Steps 3, 1 and 4).
_PARENT_OUTPUT_GRIDS_HELD = 16


class _OceanBasinReconstruction(object):
    """One age grid's ocean points, reconstructed backward through time one step at a time.

    Ported from the ``OceanBasinReconstruction`` class in ``proximity()`` of
    predicting-sediment-thickness's ``ocean_basin_proximity.py``. Each point's distance to the
    nearest proximity feature is summed over the time steps it exists in; a point is retired
    when the topological model deactivates it, or when stepping back would go past the time
    its crust formed at the ridge.
    """

    def __init__(
        self,
        age_grid_filename,
        age_grid_time,
        flat_indices,
        lons,
        lats,
        ages,
        position=0,
    ):
        self.age_grid_filename = age_grid_filename
        self.age_grid_time = age_grid_time
        # Where this age grid is in its task's list of them.
        self.position = position
        # Each point's position in the full (flattened) grid of points.
        self.flat_indices = np.asarray(flat_indices, dtype="int64")
        # When each point's crust formed at the ridge (Ma).
        self.formation_time = age_grid_time + np.asarray(ages, dtype="float64")
        self.sum_distance_km = np.zeros(self.flat_indices.size, dtype="float64")
        self.num_distances = np.zeros(self.flat_indices.size, dtype="int64")
        # The still-active points, and their positions in the arrays above.
        self.current_points = [
            pygplates.PointOnSphere(float(lat), float(lon))
            for lon, lat in zip(lons, lats)
        ]
        self.current_positions = np.arange(self.flat_indices.size, dtype="int64")

    def is_active(self):
        return bool(self.current_points)

    def add_distances(self, distances_radians):
        """Add one distance per current point (radians, in the order of `current_points`)."""
        self.sum_distance_km[self.current_positions] += (
            np.asarray(distances_radians, dtype="float64")
            * pygplates.Earth.mean_radius_in_kms
        )
        self.num_distances[self.current_positions] += 1

    def reconstruct_time_step(self, topological_model, time, time_increment):
        """Reconstruct the current points from `time` back to ``time + time_increment``."""
        reconstructed_time_span = topological_model.reconstruct_geometry(
            self.current_points,
            initial_time=time,
            oldest_time=time + time_increment,
            youngest_time=time,
            time_increment=time_increment,
            deactivate_points=None,
        )
        reconstructed_points = reconstructed_time_span.get_geometry_points(
            time + time_increment, return_inactive_points=True
        )

        next_points = []
        next_positions = []
        if reconstructed_points:  # None if every point was deactivated
            for point, position in zip(reconstructed_points, self.current_positions):
                if point is None:
                    continue
                if time + time_increment > self.formation_time[position]:
                    continue
                next_points.append(point)
                next_positions.append(position)
        self.current_points = next_points
        self.current_positions = np.asarray(next_positions, dtype="int64")

    def mean_distances(self, num_points):
        """Each point's mean distance (km) in the full grid of points; NaN where none."""
        means = np.full(num_points, np.nan, dtype="float64")
        with np.errstate(invalid="ignore"):
            means[self.flat_indices] = np.where(
                self.num_distances > 0,
                self.sum_distance_km / np.maximum(self.num_distances, 1),
                np.nan,
            )
        return means


def _oldest_time_topologies_resolve(
    topological_features,
    rotation_model,
    youngest_time,
    oldest_time,
    time_increment,
):
    """The oldest of Step 2's time steps, from `youngest_time` to `oldest_time`, at which
    any topologies resolve; None if they resolve at all of them.

    A topological model's features have times of appearance, so no topologies resolve past
    its oldest time. Assuming they resolve at every time up to that (as plate models' do),
    this is found by bisection: a handful of resolutions rather than one per step.

    Raises
    ------
    ValueError
        If none resolve even at the first step: nothing could be reconstructed.
    """
    first = time_index_at_or_after(youngest_time, time_increment)
    last = time_index_at_or_after(oldest_time, time_increment)
    topological_model = pygplates.TopologicalModel(topological_features, rotation_model)

    def resolve(index):
        return bool(
            topological_model.topological_snapshot(
                index * time_increment
            ).get_resolved_topologies()
        )

    if resolve(last):
        return None
    if not resolve(first):
        raise ValueError(
            f"No topologies resolve at {first * time_increment:g} Ma, the youngest age "
            "grid's time: topological_features do not cover the age grids' times."
        )
    # Topologies resolve at `first` and not at `last`.
    while last - first > 1:
        middle = (first + last) // 2
        if resolve(middle):
            first = middle
        else:
            last = middle
    return first * time_increment


def _check_contouring_arguments(
    contouring_kwargs,
    *,
    proximity_features,
    proximity_feature_types,
    continent_obstacle_features,
):
    """Step 2's checks when contouring, made before any work."""
    from .passive_margins import _checked_contouring_options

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
            f"{', '.join(given)} cannot be given with continent_polygon_features: the "
            "contoured passive margins and continents take their place."
        )
    # Its keys (only the contouring options: Step 2 sets the rest of
    # generate_passive_margins()'s parameters from its own) and values, now rather than when
    # contouring starts.
    _checked_contouring_options(contouring_kwargs or {})


def _contour_times(extent, time_increment):
    """The times to contour for Step 2: each time it measures distances at, from the youngest
    age grid's time back to the oldest time it reconstructs (as multiples of the increment,
    as it works them out)."""
    youngest, oldest = extent.time_range()
    first = time_index_at_or_after(youngest, time_increment)
    last = max(first, math.floor(oldest / time_increment + 1e-9))
    return [float(index * time_increment) for index in range(first, last + 1)]


def _contour_for_step_2(
    setup,
    extent,
    *,
    continent_polygon_feature_list,
    contouring_kwargs,
    contours_as_obstacles,
    anchor_plate_id,
    output_directory,
    nprocs,
    max_memory_usage_in_gb,
):
    """Contour the continents at Step 2's time steps, and put the passive margins found (and
    the contours, as obstacles) in its `setup`. Given `output_directory`, the contours, passive
    margins and subduction zones are written to it, but not the continent masks, which Step 2
    has no use for.

    Contoured at Step 2's own time increment, each contour valid for its time step, so every
    step measures to the margins at its own time. (Contouring only the output times would
    leave the steps past the oldest of them no margins at all.)
    """
    from .passive_margins import _generate_passive_margins

    times = _contour_times(extent, setup["time_increment"])
    logger.info(
        "Step 2: contouring the continents at %d time(s), %g to %g Ma",
        len(times),
        times[0],
        times[-1],
    )
    contoured = _generate_passive_margins(
        setup["rotation_model"],
        continent_polygon_features=continent_polygon_feature_list,
        topological_features=setup["topological_features"],
        times=times,
        contouring_options=contouring_kwargs,
        time_step=setup["time_increment"],
        anchor_plate_id=anchor_plate_id,
        output_directory=output_directory,
        # (Only the continent masks' filenames have times in them.)
        decimal_places_in_time=None,
        nprocs=nprocs,
        max_memory_usage_in_gb=max_memory_usage_in_gb,
        # Neither kept (a megabyte or more each, at hundreds of time steps) nor written.
        continent_masks=False,
    )
    time_increment = setup["time_increment"]
    # Each time step's own, so that each step reconstructs only those (rather than every
    # step's, most of them not valid at its time).
    passive_margins = _by_time_index(
        contoured["passive_margin_features"], time_increment
    )
    without = [
        time
        for time in times
        if time_index_at_or_after(time, time_increment) not in passive_margins
    ]
    # (In the command line's terms too: gdg and pb report this as it is.)
    advice = (
        "check the continents contoured (continent_polygon_features, or "
        "--contour-continents/--continents-to-contour: do they exist at those times?) and "
        "the contouring options (is max_distance_of_subduction_from_active_margin_kms, or "
        "--max-distance-active-margin-km, so large that every margin is active?)"
    )
    if len(without) == len(times):
        raise ValueError(
            "Contouring the continents found no passive margins for Step 2 to measure "
            f"distances to, at any of its {len(times)} time step(s) ({_times_text(times)} "
            f"Ma): {advice}."
        )
    if without:
        logger.warning(
            "Step 2: contouring the continents found no passive margins at %d of its %d "
            "time steps (%s Ma). At those, every ocean point is recorded at the greatest "
            "distance there is (half the Earth's circumference), raising its mean: %s.",
            len(without),
            len(times),
            _times_text(without),
            advice,
        )
    setup["proximity_features"] = passive_margins
    if contours_as_obstacles:
        setup["continent_obstacle_features"] = _by_time_index(
            contoured["continent_contour_features"], time_increment
        )


def _percentage(share):
    """`share` (a fraction) as a percentage: "0.142%", "1.04%", "37%", "100%" (to three
    significant figures below 10%, so that a share just over 1% does not read as 1%)."""
    percent = 100 * share
    return f"{percent:.0f}%" if percent >= 10 else f"{percent:.3g}%"


def _times_text(times):
    """`times`, or the first and last few of many, for a message. (To 10 significant digits:
    enough for any time step's, and not a multiple's float error, as 0.30000000000000004.)
    """
    if len(times) <= 6:
        return ", ".join(f"{time:.10g}" for time in times)
    return (
        ", ".join(f"{time:.10g}" for time in times[:3])
        + ", ..., "
        + ", ".join(f"{time:.10g}" for time in times[-3:])
    )


def _by_time_index(features, time_increment):
    """Contoured `features`, each valid for one of Step 2's time steps, by the index of that
    step (its time over `time_increment`), as `_features_at` takes them."""
    by_time_index = {}
    for feature in features:
        _, end_time = feature.get_valid_time()
        # Valid from exactly half a step younger than its time (to just short of half a step
        # older, so not the middle of the two).
        time_index = time_index_at_or_after(
            end_time + 0.5 * time_increment, time_increment
        )
        by_time_index.setdefault(time_index, []).append(feature)
    return by_time_index


def _features_at(features, time, time_increment):
    """The proximity or obstacle `features` to reconstruct at `time`: all of them, or for
    contoured ones (by time index, from `_by_time_index`), that time step's."""
    if isinstance(features, dict):
        return features.get(time_index_at_or_after(time, time_increment), [])
    return features


def _times_without_valid_features(features, times):
    """Those of `times` at which none of `features` is valid (by its valid time)."""
    # Many features share a valid time (the passive margins of one time step, say).
    valid_times = {feature.get_valid_time() for feature in features}
    begin_times = np.array([begin for begin, _ in valid_times], dtype=float)
    end_times = np.array([end for _, end in valid_times], dtype=float)
    times_array = np.asarray(times, dtype=float)
    # (Distant past is infinity, distant future minus infinity.)
    has_valid_feature = (
        (begin_times[:, np.newaxis] >= times_array[np.newaxis, :])
        & (end_times[:, np.newaxis] <= times_array[np.newaxis, :])
    ).any(axis=0)
    return [time for time, has in zip(times, has_valid_feature) if not has]


def _check_proximity_features_cover_step_2(proximity_features, extent, time_increment):
    """Warn if none of the proximity features given is valid at some of Step 2's time steps,
    and refuse if at all of them, as `_contour_for_step_2` does for those it contours.

    Features are reconstructed only at times they are valid at, so such a time step has
    nothing to measure to: every ocean point is recorded at the greatest distance, with no
    other sign of it. Passive margins from generate_passive_margins() are each valid for one
    time step, so this is what happens with those made only at the age grids' times (Step 2
    reconstructs far past the oldest of them), or further apart than Step 2's steps.
    """
    times = _contour_times(extent, time_increment)
    without = _times_without_valid_features(proximity_features, times)
    if not without:
        return
    advice = (
        "Passive margins from gplately.generate_passive_margins() (or 'gplately "
        "generate-passive-margins') are each valid for one time step, so Step 2 needs "
        f"them at every time step it takes: every {time_increment:g} Myr (its "
        f"time_increment, which their time_step should equal) from {times[0]:g} Ma back to "
        f"{times[-1]:g} Ma, the oldest time it reconstructs ocean points to, not only at "
        "the age grids' times. Or have Step 2 contour the continents itself "
        "(continent_polygon_features, or --contour-continents), which does that"
    )
    if len(without) == len(times):
        raise ValueError(
            "None of the proximity features given is valid at any of Step 2's "
            f"{len(times)} time step(s) ({_times_text(times)} Ma), by their valid times, "
            f"so there is nothing to measure distances to. {advice}."
        )
    logger.warning(
        "Step 2: none of the proximity features given is valid at %d of its %d time steps "
        "(%s Ma), by their valid times. At those, every ocean point is recorded at the "
        "greatest distance there is (half the Earth's circumference), raising its mean. "
        "%s.",
        len(without),
        len(times),
        _times_text(without),
        advice,
    )


def _check_clamp_distance_km(clamp_distance_km):
    """Raise ValueError unless `clamp_distance_km` is None (no clamp) or positive."""
    if clamp_distance_km is not None and not (
        isinstance(clamp_distance_km, numbers.Real)
        and not isinstance(clamp_distance_km, (bool, np.bool_))
        and clamp_distance_km > 0
    ):
        raise ValueError(
            "clamp_distance_km must be positive, or None for no clamp, not "
            f"{clamp_distance_km!r}: every mean distance would be clamped to it."
        )


def _checked_step_2_arguments(
    age_grid_filenames_and_times,
    *,
    grid_spacing,
    internal_grid_spacing,
    time_increment,
    output_directory,
    decimal_places_in_time,
    nprocs,
    max_memory_usage_in_gb,
    shortest_path_grid_subdivision_depth,
):
    """Step 2's cheap checks, for `_distance_grids` and for a caller with work to do first.

    Returns ``(age_grid_filenames_and_times, upscale, max_workers, decimal_places_in_time)``:
    the age grids with absolute filenames, whether distances are filtered up from
    `internal_grid_spacing`, the most processes, and the decimal places of time resolved.
    """
    # Absolute paths, since the age grids are also opened by worker processes, which need
    # not share this process's working directory.
    age_grid_filenames_and_times = [
        (os.path.abspath(os.fspath(filename)), time)
        for filename, time in age_grid_filenames_and_times
    ]
    intervals_in_180_degrees("grid_spacing", grid_spacing)
    if internal_grid_spacing is not None:
        intervals_in_180_degrees("internal_grid_spacing", internal_grid_spacing)
    upscale = internal_grid_spacing is not None and internal_grid_spacing > grid_spacing
    # Depth 0 fails only once a worker builds its grid, after everything has been loaded.
    if not (
        isinstance(shortest_path_grid_subdivision_depth, numbers.Integral)
        and not isinstance(shortest_path_grid_subdivision_depth, bool)
        and shortest_path_grid_subdivision_depth >= 1
    ):
        raise ValueError(
            "shortest_path_grid_subdivision_depth must be a whole number, at least 1, not "
            f"{shortest_path_grid_subdivision_depth!r}."
        )
    from ..utils.compute_resources import check_max_memory_usage_in_gb, resolve_nprocs

    max_workers = resolve_nprocs(nprocs)
    check_max_memory_usage_in_gb(max_memory_usage_in_gb)

    age_grid_times = [time for _, time in age_grid_filenames_and_times]
    for time in age_grid_times:
        # (Not `time < 0`: NaN is refused too.)
        if not time >= 0:
            raise ValueError(
                f"An age grid's time must not be negative, but one is {time!r} Ma: times "
                "are ages, in Ma before present."
            )
    check_time_increment_covers_times(age_grid_times, time_increment)
    decimal_places_in_time = resolve_decimal_places_in_time(
        decimal_places_in_time, DEFAULT_DISTANCE_GRID_DECIMAL_PLACES_IN_TIME
    )
    if output_directory:
        check_times_are_distinct_in_filenames(
            age_grid_times,
            decimal_places_in_time,
            "mean_distance_{}d_{{}}.nc".format(
                format_spacing_in_filename(grid_spacing)
            ),
        )

    return age_grid_filenames_and_times, upscale, max_workers, decimal_places_in_time


class _Step2Extent(object):
    """Which age grids Step 2 computes, and how far back it reconstructs.

    `skipped`: the filenames of the age grids it skips (with no ocean points, or past the
    oldest time reconstructed); `age_grid_point_counts`: ``(filename, time, num_ocean_points)``
    for the rest, by time; `oldest_formation_time`: when the oldest of their points formed
    (None if they have none); `max_reconstruction_time`: the oldest time reconstructed (None
    if back to the points' formation), within the topologies; `points_formed_before`: for
    each of the rest (by ``(filename, time)``), how many of its points formed before the
    default proximity features' oldest time.
    """

    def __init__(
        self,
        skipped,
        age_grid_point_counts,
        oldest_formation_time,
        max_reconstruction_time,
        points_formed_before=None,
    ):
        self.skipped = skipped
        self.age_grid_point_counts = age_grid_point_counts
        self.oldest_formation_time = oldest_formation_time
        self.max_reconstruction_time = max_reconstruction_time
        self.points_formed_before = points_formed_before or {}

    def time_range(self):
        """``(youngest, oldest)``: the times Step 2 reconstructs from and to, or None."""
        if not self.age_grid_point_counts:
            return None
        oldest = self.oldest_formation_time
        if self.max_reconstruction_time is not None:
            oldest = min(oldest, self.max_reconstruction_time)
        return self.age_grid_point_counts[0][1], oldest


def _step_2_extent_of(
    rotation_model,
    topological_feature_list,
    age_grid_filenames_and_times,
    lon_flat,
    lat_flat,
    time_increment,
    max_reconstruction_time,
):
    """Which age grids Step 2 computes, and how far back (a `_Step2Extent`), on its loaded
    features and grid of points."""
    # Which age grids have ocean points, and how many: an age grid with none is skipped, and
    # the counts size the tasks. (Sampled again by the task when it gets there, rather than
    # held: at fine spacings every age grid's points at once would not fit.)
    skipped = []
    age_grid_point_counts = []
    # When the oldest point formed, which is as far back as any is reconstructed.
    oldest_formation_time = None
    # How many of each age grid's points formed before the default proximity features' oldest.
    points_formed_before = {}
    for age_grid_filename, age_grid_time in age_grid_filenames_and_times:
        flat_indices, ages = _age_grid_ocean_points(
            age_grid_filename, lon_flat, lat_flat
        )
        if flat_indices.size:
            formation_time = age_grid_time + float(np.max(ages))
            if oldest_formation_time is None or formation_time > oldest_formation_time:
                oldest_formation_time = formation_time
            points_formed_before[(age_grid_filename, age_grid_time)] = int(
                np.count_nonzero(
                    age_grid_time + ages > _DEFAULT_PROXIMITY_FEATURES_OLDEST_TIME
                )
            )
        if flat_indices.size == 0:
            # No output for this age grid at all, rather than a grid of NaN: a file full of
            # NaN is indistinguishable from a real result until something reads it.
            logger.warning(
                "Skipping %s: all input points are outside the age grid",
                age_grid_filename,
            )
            skipped.append(age_grid_filename)
        else:
            age_grid_point_counts.append(
                (age_grid_filename, age_grid_time, flat_indices.size)
            )
    age_grid_point_counts.sort(key=lambda entry: entry[1])

    # No further back than the topologies go. Past their oldest time none resolve, so the
    # points stop moving, and every further step would add to their means a distance from
    # where they stopped to margins reconstructed by rotations that may have run out too.
    # (Searched no further back than the reconstruction goes anyway.)
    if age_grid_point_counts:
        search_to = oldest_formation_time
        if max_reconstruction_time is not None:
            search_to = min(search_to, max_reconstruction_time)
        if search_to >= age_grid_point_counts[0][1]:
            oldest_topology_time = _oldest_time_topologies_resolve(
                topological_feature_list,
                rotation_model,
                age_grid_point_counts[0][1],
                search_to,
                time_increment,
            )
            if oldest_topology_time is not None and (
                max_reconstruction_time is None
                or oldest_topology_time < max_reconstruction_time
            ):
                logger.warning(
                    "Step 2: the topologies resolve no further back than %g Ma, so ocean "
                    "points are reconstructed no further back than that (their mean "
                    "distances are over the time steps before). The oldest point formed at "
                    "%g Ma.",
                    oldest_topology_time,
                    oldest_formation_time,
                )
                max_reconstruction_time = oldest_topology_time

    # An age grid whose first time step is past the limit would get no distances at all, so
    # it is skipped like one with no ocean points, rather than written as a grid of NaN.
    if max_reconstruction_time is not None:
        beyond = [
            (filename, time)
            for filename, time, _ in age_grid_point_counts
            if time_index_at_or_after(time, time_increment) * time_increment
            > max_reconstruction_time
        ]
        for filename, time in beyond:
            logger.warning(
                "Skipping %s: its time (%g Ma) is past the oldest time reconstructed "
                "(%g Ma)",
                filename,
                time,
                max_reconstruction_time,
            )
            skipped.append(filename)
        age_grid_point_counts = [
            entry for entry in age_grid_point_counts if entry[:2] not in beyond
        ]

    return _Step2Extent(
        skipped,
        age_grid_point_counts,
        oldest_formation_time,
        max_reconstruction_time,
        {
            (filename, time): points_formed_before[(filename, time)]
            for filename, time, _ in age_grid_point_counts
        },
    )


def _age_grid_ocean_points(age_grid_filename, lon_flat, lat_flat):
    """The points (indices into the flattened grid) where an age grid has an age, and the ages."""
    age_grid, grid_lon, grid_lat = read_netcdf_grid(
        age_grid_filename, return_grids=True
    )
    ages = _sample_age_grid(lon_flat, lat_flat, age_grid, grid_lon, grid_lat)
    flat_indices = np.flatnonzero(np.isfinite(ages))
    return flat_indices, ages[flat_indices]


def _resolve_proximity_geometries(setup, time):
    reconstructed_feature_geometries = []
    pygplates.reconstruct(
        _features_at(setup["proximity_features"], time, setup["time_increment"]),
        setup["rotation_model"],
        reconstructed_feature_geometries,
        time,
    )
    return [
        reconstructed_feature_geometry.get_reconstructed_geometry()
        for reconstructed_feature_geometry in reconstructed_feature_geometries
    ]


def _create_shortest_path_distance_grid(
    setup, shortest_path_grid, topological_model, proximity_geometries, time
):
    """Distances to the proximity geometries routed around obstacles, at one time.

    The obstacles are the continents, reconstructed, plus the plate boundary sections of the
    requested feature types.
    """
    reconstructed_obstacle_feature_geometries = []
    pygplates.reconstruct(
        _features_at(
            setup["continent_obstacle_features"], time, setup["time_increment"]
        ),
        setup["rotation_model"],
        reconstructed_obstacle_feature_geometries,
        time,
    )
    obstacle_geometries = [
        reconstructed_obstacle_feature_geometry.get_reconstructed_geometry()
        for reconstructed_obstacle_feature_geometry in reconstructed_obstacle_feature_geometries
    ]
    plate_boundary_obstacle_feature_types = setup[
        "plate_boundary_obstacle_feature_types"
    ]
    if plate_boundary_obstacle_feature_types:
        for resolved_topological_section in topological_model.topological_snapshot(
            time
        ).get_resolved_topological_sections():
            if (
                resolved_topological_section.get_feature().get_feature_type()
                not in plate_boundary_obstacle_feature_types
            ):
                continue
            for (
                shared_sub_segment
            ) in resolved_topological_section.get_shared_sub_segments():
                obstacle_geometries.append(shared_sub_segment.get_resolved_geometry())

    obstacle_grid = shortest_path_grid.create_obstacle_grid(obstacle_geometries)
    return obstacle_grid.create_distance_grid(
        proximity_geometries, setup["distance_threshold_radians"]
    )


def _distance_task(setup, age_grids):
    """Mean distances for a batch of age grids, sharing one pass back through time.

    Ported from ``proximity()`` in predicting-sediment-thickness's
    ``ocean_basin_proximity.py``.
    Age grids join as the pass reaches their time, and leave when all their points have
    retired. At each time step the work that does not depend on the points -- building the
    topological model, reconstructing the proximity features, and (when routing around
    continents) building the obstacle grid and its distance grid -- is done once and shared by
    every age grid then active. That is the point of batching: the age grids of nearby times
    overlap for most of their pass.

    Runs in the main process or in a worker process, so it takes only what pickles: `setup`, a
    dict of the loaded features and parameters (see `_distance_grids`), and `age_grids`, a list
    of ``(age_grid_filename, time)`` sorted by time.

    Returns a list of ``(age_grid_filename, time, mean_distances)``, in the order of
    `age_grids`, where `mean_distances` is each point's lifetime-mean distance (km) in the
    flattened grid of points at ``setup["point_spacing"]``, NaN where there is none.
    """
    _, _, lon_flat, lat_flat = _generate_input_points_grid(setup["point_spacing"])
    num_points = lon_flat.size
    time_increment = setup["time_increment"]
    max_reconstruction_time = setup["max_reconstruction_time"]
    shortest_path_grid = (
        shortest_path.Grid(setup["shortest_path_grid_subdivision_depth"])
        if setup["continent_obstacle_features"] is not None
        else None
    )

    # Each age grid joins at the first time step at or after its time, as when it ran alone.
    # (Results are kept by position in `age_grids`, which stays distinct even if two age
    # grids were given the same time.)
    pending = [
        (time_index_at_or_after(time, time_increment), position, filename, time)
        for position, (filename, time) in enumerate(age_grids)
    ]
    pending.sort(key=lambda entry: entry[0])
    active = []
    mean_distances = {}

    time_index = pending[0][0] if pending else 0
    while pending or active:
        time = time_index * time_increment
        if max_reconstruction_time is not None and time > max_reconstruction_time:
            break

        while pending and pending[0][0] <= time_index:
            _, position, filename, age_grid_time = pending.pop(0)
            flat_indices, ages = _age_grid_ocean_points(filename, lon_flat, lat_flat)
            reconstruction = _OceanBasinReconstruction(
                filename,
                age_grid_time,
                flat_indices,
                lon_flat[flat_indices],
                lat_flat[flat_indices],
                ages,
                position,
            )
            active.append(reconstruction)
        active_now = [
            reconstruction for reconstruction in active if reconstruction.is_active()
        ]
        if active_now:
            # Built each time step rather than once, as ocean_basin_proximity.py does: a
            # topological model caches every snapshot it resolves, about 1 GB over a full
            # time range.
            topological_model = pygplates.TopologicalModel(
                setup["topological_features"], setup["rotation_model"]
            )
            proximity_geometries = _resolve_proximity_geometries(setup, time)

            if shortest_path_grid is not None:
                distance_grid = _create_shortest_path_distance_grid(
                    setup,
                    shortest_path_grid,
                    topological_model,
                    proximity_geometries,
                    time,
                )
                for reconstruction in active_now:
                    distances = distance_grid.shortest_distances(
                        reconstruction.current_points
                    )
                    # NaN: unreachable around the obstacles, or beyond the threshold.
                    reconstruction.add_distances(
                        np.where(np.isnan(distances), math.pi, distances)
                    )
                del distance_grid
            else:
                for reconstruction in active_now:
                    closest_geometries = find_closest_geometries_to_points(
                        reconstruction.current_points,
                        proximity_geometries,
                        distance_threshold_radians=setup["distance_threshold_radians"],
                    )
                    # None: beyond the threshold.
                    reconstruction.add_distances(
                        [
                            math.pi if closest is None else closest[0]
                            for closest in closest_geometries
                        ]
                    )

            for reconstruction in active_now:
                reconstruction.reconstruct_time_step(
                    topological_model, time, time_increment
                )
            del topological_model, proximity_geometries

        for reconstruction in [r for r in active if not r.is_active()]:
            mean_distances[reconstruction.position] = reconstruction.mean_distances(
                num_points
            )
            active.remove(reconstruction)
        time_index += 1

    # Stopped at max_reconstruction_time: what is still active keeps what it has, and an age
    # grid whose time is beyond it got no distances at all.
    for reconstruction in active:
        mean_distances[reconstruction.position] = reconstruction.mean_distances(
            num_points
        )
    for _, position, _, _ in pending:
        mean_distances[position] = np.full(num_points, np.nan, dtype="float64")

    return [
        (filename, age_grid_time, mean_distances[position])
        for position, (filename, age_grid_time) in enumerate(age_grids)
    ]


def _measure_task_memory(setup, age_grid_filename, age_grid_time):
    """Measure what a task needs, where tasks run (a worker process or the main process).

    Builds what a task builds for one time step -- the topological model and a snapshot, the
    reconstructed proximity features and, when routing around continents, the obstacle grid
    and its distance grid -- then one age grid's points, then steps them back one time step,
    measuring the process's memory after each. (And adding, for the routing grids, an
    allowance for what building them needs beyond what they hold.)

    Returns ``(memory_at_start, memory_after_setup, held_bytes_per_point,
    step_bytes_per_point)``. In a worker, `memory_after_setup` is a task's whole fixed cost
    (the worker's interpreter and imports included); in the main process, the fixed cost is
    the difference from `memory_at_start`.
    """
    from ..utils.compute_resources import process_memory_bytes

    memory_at_start = process_memory_bytes()
    time_increment = setup["time_increment"]
    time = time_index_at_or_after(age_grid_time, time_increment) * time_increment

    topological_model = pygplates.TopologicalModel(
        setup["topological_features"], setup["rotation_model"]
    )
    topological_model.topological_snapshot(time)
    proximity_geometries = _resolve_proximity_geometries(setup, time)
    distance_grid = None
    routing_build_bytes = 0
    if setup["continent_obstacle_features"] is not None:
        memory_before_routing = process_memory_bytes()
        distance_grid = _create_shortest_path_distance_grid(
            setup,
            shortest_path.Grid(setup["shortest_path_grid_subdivision_depth"]),
            topological_model,
            proximity_geometries,
            time,
        )
        # What building the grids needed for a while, which is no longer there to measure.
        routing_build_bytes = int(
            _ROUTING_GRID_BUILD_SHARE
            * max(0, process_memory_bytes() - memory_before_routing)
        )
    memory_after_setup = process_memory_bytes() + routing_build_bytes

    _, _, lon_flat, lat_flat = _generate_input_points_grid(setup["point_spacing"])
    flat_indices, ages = _age_grid_ocean_points(age_grid_filename, lon_flat, lat_flat)
    # A sample is enough to measure per-point costs, and keeps this quick at fine spacings.
    flat_indices, ages = flat_indices[:200_000], ages[:200_000]
    num_points = max(1, flat_indices.size)
    memory_before_points = process_memory_bytes()
    reconstruction = _OceanBasinReconstruction(
        age_grid_filename,
        age_grid_time,
        flat_indices,
        lon_flat[flat_indices],
        lat_flat[flat_indices],
        ages,
    )
    memory_after_points = process_memory_bytes()
    # Kept alive, as they are while a time step is in progress.
    reconstructed_time_span = topological_model.reconstruct_geometry(
        reconstruction.current_points,
        initial_time=time,
        oldest_time=time + time_increment,
        youngest_time=time,
        time_increment=time_increment,
        deactivate_points=None,
    )
    reconstructed_points = reconstructed_time_span.get_geometry_points(
        time + time_increment, return_inactive_points=True
    )
    memory_after_step = process_memory_bytes()
    del reconstructed_time_span, reconstructed_points, reconstruction, distance_grid

    return (
        memory_at_start,
        memory_after_setup,
        (memory_after_points - memory_before_points) / num_points,
        (memory_after_step - memory_after_points) / num_points,
    )


class _DistanceTaskPlan(object):
    """How to split age grids into tasks, and how many processes to run them on."""

    def __init__(self, batch_size, num_workers, task_bytes, budget_bytes):
        self.batch_size = batch_size
        self.num_workers = num_workers
        # The largest task's estimated memory, with its results waiting in the main process.
        self.task_bytes = task_bytes
        self.budget_bytes = budget_bytes

    @property
    def fits(self):
        return self.num_workers * self.task_bytes <= self.budget_bytes


def _plan_distance_tasks(
    point_counts,
    max_workers,
    budget_bytes,
    task_fixed_bytes,
    held_bytes_per_point,
    step_bytes_per_point,
    result_bytes_per_age_grid=0,
    min_age_grids_per_task=None,
):
    """Choose how many consecutive age grids each task takes, and how many processes run.

    Sharing a pass back through time saves work, but only within a task, so bigger tasks do
    less work in all; more processes finish sooner. Following ocean_basin_proximity.py's
    ``generate_and_write_proximity_data_parallel()``, a task takes at least
    `min_age_grids_per_task` age grids, and no more than gives each process two tasks (which
    balances processes whose tasks take different times) -- but only where there are enough
    age grids to give every process a task that size. Otherwise each process gets one task,
    since a process left idle costs more than the sharing it would save: at the default
    spacings a point's own work is comparable to the work each time step shares. One process
    takes every age grid in one task.

    Then memory. A process holds a task's points (every point of its age grids at once), the
    extra while stepping its largest age grid back, and its results; and the results of a
    finished task can wait in the main process until it gets to them, so they count twice. If
    the processes would exceed `budget_bytes`, as many run as fit with tasks of that size,
    and their tasks are then made as big as still fit (up to the size chosen for that many
    processes). If only one fits, or not even one, one process takes as many age grids per
    task as fit.

    Parameters
    ----------
    point_counts : sequence of int
        Each age grid's number of ocean points, in the order the tasks take them.
    max_workers : int
        The most processes to run.
    budget_bytes : float
        The memory the processes, and the results waiting for the main process, may use.
    task_fixed_bytes, held_bytes_per_point, step_bytes_per_point : float
        A task's memory before any age grid, per point held, and per point extra while a
        point is stepped back.
    result_bytes_per_age_grid : float, optional
        The memory of one age grid's result (the mean distances over the whole grid of
        points).
    min_age_grids_per_task : int, optional
        Defaults to ``_MIN_AGE_GRIDS_PER_TASK``.
    """
    if min_age_grids_per_task is None:
        min_age_grids_per_task = _MIN_AGE_GRIDS_PER_TASK
    num_age_grids = len(point_counts)
    if num_age_grids == 0:
        return _DistanceTaskPlan(0, 1, 0, budget_bytes)

    def bytes_per_process(batch_size):
        """The largest task's memory, plus its results waiting in the main process."""
        largest = 0
        for start in range(0, num_age_grids, batch_size):
            counts = point_counts[start : start + batch_size]
            largest = max(
                largest,
                task_fixed_bytes
                + held_bytes_per_point * sum(counts)
                + step_bytes_per_point * max(counts)
                + 2 * result_bytes_per_age_grid * len(counts),
            )
        return largest

    def batch_size_for(num_workers):
        if num_workers == 1:
            return num_age_grids
        if num_age_grids >= num_workers * min_age_grids_per_task:
            return max(
                min_age_grids_per_task, math.ceil(num_age_grids / (2 * num_workers))
            )
        return math.ceil(num_age_grids / num_workers)

    batch_size = batch_size_for(max_workers)
    num_workers = min(max_workers, math.ceil(num_age_grids / batch_size))
    process_bytes = bytes_per_process(batch_size)
    if num_workers * process_bytes <= budget_bytes:
        return _DistanceTaskPlan(batch_size, num_workers, process_bytes, budget_bytes)

    # Fewer processes: as many as fit with tasks of this size. (Not the tasks chosen for
    # that many, which are bigger and need more memory each, so that fewer still would fit:
    # choosing again and again could end on one process where several fit.)
    num_workers = int(budget_bytes // process_bytes)
    if num_workers >= 2:
        # Then tasks as big as still fit, for the sharing, while each process has one.
        for larger_batch_size in range(batch_size_for(num_workers), batch_size, -1):
            larger_process_bytes = bytes_per_process(larger_batch_size)
            if (
                math.ceil(num_age_grids / larger_batch_size) >= num_workers
                and num_workers * larger_process_bytes <= budget_bytes
            ):
                batch_size, process_bytes = larger_batch_size, larger_process_bytes
                break
        return _DistanceTaskPlan(batch_size, num_workers, process_bytes, budget_bytes)

    # One process: every age grid in one task, or if that is too big, smaller tasks.
    batch_size = num_age_grids
    process_bytes = bytes_per_process(batch_size)
    while batch_size > 1 and process_bytes > budget_bytes:
        batch_size -= 1
        process_bytes = bytes_per_process(batch_size)
    return _DistanceTaskPlan(batch_size, 1, process_bytes, budget_bytes)


def _generous_task_fixed_bytes(setup):
    """The generous estimate of a task's fixed cost: _GENEROUS_TASK_FIXED_BYTES, and when it
    routes around obstacles on a grid deeper than the default, that grid's extra too."""
    depth = setup.get("shortest_path_grid_subdivision_depth", 6)
    if setup.get("continent_obstacle_features") is None or depth <= 6:
        return _GENEROUS_TASK_FIXED_BYTES
    return _GENEROUS_TASK_FIXED_BYTES + int(
        1.5 * _ROUTING_GRID_GROWING_BYTES_AT_DEPTH_6 * (4 ** (depth - 6) - 1)
    )


def _choose_distance_tasks(
    setup,
    age_grid_point_counts,
    max_workers,
    max_memory_usage_in_gb,
    num_points,
    num_output_points,
    kept_output_grids=0,
):
    """Plan the tasks for `_distance_grids`, measuring memory only if it might matter.

    `age_grid_point_counts` is a list of ``(age_grid_filename, time, num_ocean_points)``
    sorted by time; `num_points` is the size of the grid of points distances are computed at,
    and `num_output_points` the size of the output grids, of which the caller keeps
    `kept_output_grids` (returning them) until the end. Returns ``(plan, tasks)``, where
    `tasks` is a list of lists of ``(age_grid_filename, time)``.
    """
    from ..utils.compute_resources import (
        memory_limit_and_budget_bytes,
        worker_processes,
    )

    # Less what the main process already uses, what it holds while finishing each grid, and
    # the grids its caller keeps.
    limit_bytes, budget_bytes = memory_limit_and_budget_bytes(
        max_memory_usage_in_gb,
        reserve_bytes=8
        * num_output_points
        * (_PARENT_OUTPUT_GRIDS_HELD + kept_output_grids),
    )

    point_counts = [count for _, _, count in age_grid_point_counts]
    result_bytes_per_age_grid = 8 * num_points
    plan = _plan_distance_tasks(
        point_counts,
        max_workers,
        budget_bytes,
        _generous_task_fixed_bytes(setup),
        _GENEROUS_HELD_BYTES_PER_POINT,
        _GENEROUS_STEP_BYTES_PER_POINT,
        result_bytes_per_age_grid,
    )
    unconstrained = _plan_distance_tasks(
        point_counts, max_workers, float("inf"), 0, 0, 0
    )
    measured = False
    if not plan.fits or (plan.batch_size, plan.num_workers) != (
        unconstrained.batch_size,
        unconstrained.num_workers,
    ):
        # Memory might limit the plan, or the estimate says it will not fit: measure what a
        # task needs rather than guess.
        # The age grid with the most points, so per-point costs are measured on plenty.
        largest_filename, largest_time, _ = max(
            age_grid_point_counts, key=lambda entry: entry[2]
        )
        if unconstrained.num_workers > 1:
            # In a worker, so that the worker's own interpreter and imports are counted, and
            # with the thread limits the tasks' workers will have.
            with worker_processes(1, unconstrained.num_workers) as executor:
                memory_at_start, memory_after_setup, held, step = executor.submit(
                    _measure_task_memory, setup, largest_filename, largest_time
                ).result()
            task_fixed_bytes = memory_after_setup
        else:
            memory_at_start, memory_after_setup, held, step = _measure_task_memory(
                setup, largest_filename, largest_time
            )
            # The features are already loaded here, so this is what a task adds.
            task_fixed_bytes = max(0, memory_after_setup - memory_at_start)
        measured_costs = (
            _MEMORY_SAFETY_FACTOR * max(held, _MIN_HELD_BYTES_PER_POINT),
            _MEMORY_SAFETY_FACTOR * max(step, _MIN_STEP_BYTES_PER_POINT),
            result_bytes_per_age_grid,
        )
        plan = _plan_distance_tasks(
            point_counts,
            max_workers,
            budget_bytes,
            _MEMORY_SAFETY_FACTOR * task_fixed_bytes,
            *measured_costs,
        )
        if plan.num_workers == 1 and unconstrained.num_workers > 1:
            # One process is this one (no worker is started for it), where the features are
            # already loaded and a task costs only what it adds: planned again with that,
            # rather than with a worker's whole cost (and a warning that it may not fit).
            plan = _plan_distance_tasks(
                point_counts,
                1,
                budget_bytes,
                _MEMORY_SAFETY_FACTOR * max(0, memory_after_setup - memory_at_start),
                *measured_costs,
            )
        measured = True

    logger.info(
        "Step 2: %d age grid(s), %d per task, on %d process(es); %s %.1f GB per task, of "
        "%.1f GB available to them",
        len(point_counts),
        plan.batch_size,
        plan.num_workers,
        # Unmeasured, it is the generous estimate, which did not limit the plan.
        "about" if measured else "at most about",
        plan.task_bytes / 1e9,
        budget_bytes / 1e9,
    )
    if not plan.fits:
        logger.warning(
            "Step 2 may exceed the memory limit (%.1f GB): even one age grid per task, on one "
            "process, needs about %.1f GB, where %.1f GB is left (besides what this process "
            "uses and holds). Raise max_memory_usage_in_gb (--max-memory-gb), or use a "
            "coarser internal_grid_spacing.",
            limit_bytes / 1e9,
            plan.task_bytes / 1e9,
            budget_bytes / 1e9,
        )

    entries = [(filename, time) for filename, time, _ in age_grid_point_counts]
    tasks = [
        entries[start : start + plan.batch_size]
        for start in range(0, len(entries), max(1, plan.batch_size))
    ]
    return plan, tasks


def _check_proximity_features(proximity_features, proximity_feature_types=None):
    """Refuse proximity features that cannot give a meaningful distance to a margin.

    Both cases here produce a complete, plausible-looking grid of wrong numbers rather than
    an error: nothing to measure to puts every point at the maximum possible distance, and a
    polygon measures to the wrong thing.

    Passing whole continent-ocean boundary polygons here is the easy mistake to make, since
    plate models ship them and they are named for the same thing. A polygon outline wraps
    the *whole* continent, active margins included, so ocean points beside a subduction zone
    come out close to a "margin" when the workflow means passive margins only. The result is
    a plausible grid of wrong numbers, so it is refused rather than warned about.
    """
    if not proximity_features:
        raise ValueError(
            "proximity_features is empty"
            + (
                f" after filtering by proximity_feature_types {list(proximity_feature_types)}"
                if proximity_feature_types
                else ""
            )
            + ": every point would be reported at the maximum possible distance (half the "
            "Earth's circumference) rather than at a distance to anything."
        )

    for feature in proximity_features:
        for geometry in feature.get_all_geometries():
            if isinstance(geometry, pygplates.PolygonOnSphere):
                raise ValueError(
                    "proximity_features contains a polygon "
                    f"({feature.get_name() or feature.get_feature_id().get_string()!r}), "
                    "but this expects passive-margin line segments. A continent-ocean "
                    "boundary polygon outlines the whole continent, active margins "
                    "included, so ocean points near a subduction zone would be reported "
                    "as close to a passive margin. Use line geometries -- e.g. the output "
                    "of gplately.generate_passive_margins()."
                )


def generate_passive_margin_distance_grids(
    rotation_model,
    # Everything after this point must be passed by name. These signatures are long, and
    # several of their parameters are interchangeable by type but not by meaning -- passing
    # topological features where proximity features go is silent and produces a plausible
    # grid. This is also the only chance to impose it: the names are about to be released.
    *,
    proximity_features=None,
    topological_features,
    age_grid_filenames_and_times,
    grid_spacing=0.1,
    internal_grid_spacing=0.5,
    time_increment=1,
    max_reconstruction_time=None,
    anchor_plate_id=0,
    clamp_distance_km=None,
    proximity_feature_types=None,
    distance_threshold_radians=None,
    continent_obstacle_features=None,
    continent_polygon_features=None,
    contouring_kwargs=None,
    contours_as_obstacles=True,
    plate_boundary_obstacle_feature_types=_DEFAULT_PLATE_BOUNDARY_OBSTACLE_FEATURE_TYPES,
    shortest_path_grid_subdivision_depth=6,
    output_directory=None,
    decimal_places_in_time=None,
    return_grids=True,
    nprocs=-2,
    max_memory_usage_in_gb=None,
):
    """For each ocean point in each age grid, compute its lifetime-mean distance (km) to the
    nearest proximity feature (typically passive continental margins).

    Each ocean point is reconstructed backward through time -- from the reconstruction time to
    the moment its crust formed at a mid-ocean ridge (its age) -- and its distance to the
    nearest (reconstructed) proximity feature is sampled at every ``time_increment``. The
    returned/written grid is the mean of those samples.

    Parameters
    ----------
    rotation_model : pygplates.RotationModel, or any argument accepted by its constructor
        The rotation model.
    proximity_features : any argument accepted by pygplates.FeaturesFunctionArgument, optional
        Non-topological features to measure distance to -- e.g. passive-margin
        continent-ocean-boundary line segments, or the ``passive_margin_features`` from
        :func:`gplately.generate_passive_margins`. Must be line (or point) geometries, and
        not topological plate boundaries. Polygons are refused: a continent outline runs
        along active margins as well as passive ones, so measuring to it gives plausible
        numbers that mean the wrong thing. Defaults to
        :data:`gplately.PRESENT_DAY_PASSIVE_MARGINS_FILENAME`, the present-day passive-margin
        line segments that GPlately ships (Müller et al., 2016, made compatible with Zahirovic
        et al., 2022; see
        ``gplately/data/Global_EarthByte_GPlates_PresentDay_COBs.README.md``). They suit most
        EarthByte Mesozoic-Cenozoic plate models published up to 2022, but not those with
        substantially altered continent-ocean boundaries (the Clennett and Alfonso
        families), nor passive margins from before Pangea's breakup (beyond about 250 Ma).

        A feature is measured to only at the times it is valid at. So features with valid
        times, as :func:`gplately.generate_passive_margins`'s have (each for its own time
        step), must between them be valid at every time step taken here: every
        `time_increment` from the youngest age grid's time back to the oldest time any
        ocean point is reconstructed to (its formation, or `max_reconstruction_time`), which
        is far past the oldest age grid's time. At a time step with none, every ocean point
        is recorded at the greatest distance there is: that is warned of, and refused if no
        time step has any. (`continent_polygon_features` makes them at those time steps.)
    topological_features : any argument accepted by pygplates.FeaturesFunctionArgument
        The topological plate boundary / network features used to reconstruct ocean points
        backward through time.
    age_grid_filenames_and_times : sequence of (str, float)
        ``(age_grid_filename, reconstruction_time)`` pairs. Each age grid gives the age (Ma) of
        the ocean crust at its reconstruction time; NaN (or masked) cells are treated as
        non-ocean and excluded. An age grid need not be global: points outside it (by more
        than half a cell) are not ocean either, so the grids are NaN there. Times must not
        be negative.
    grid_spacing : float, default: 0.1
        Spacing (degrees) of the returned (and written) mean-distance grids. It must
        divide 180 degrees into a whole number of intervals, as must
        `internal_grid_spacing`.
    internal_grid_spacing : float or None, default: 0.5
        Spacing (degrees) that distances are computed at, when it is coarser than
        `grid_spacing`. The mean distances are then filtered up to `grid_spacing`: each
        output point the age grid marks as ocean takes a
        weighted average of the computed points within 1.2 internal spacings of it. Computing
        distances is the expensive part, and much of its cost grows with the number of
        points, of which a 0.1 degree grid has about 25 times as many as a 0.5 degree one.

        ``None``, or a spacing no coarser than `grid_spacing`, computes distances directly at
        `grid_spacing` instead, with no filter. The two paths do not give identical grids: the
        filter smooths. GPlately's defaults (0.5 degrees internal, 0.1 output) use the filter,
        as predicting-sediment-thickness's do, so a comparison with grids made that way should
        too.
    time_increment : float, default: 1
        Time increment (Myr) used both for stepping the backward reconstruction and for
        sampling distance along each point's lifetime. This is independent of the spacing of
        the times in `age_grid_filenames_and_times`: a coarser set of output times does not
        mean coarser sampling. Every one of those times must however be a multiple of this
        increment, because each age grid's walk starts at its own time snapped up onto the
        shared grid of multiples -- a time that does not land on that grid would be
        reconstructed from the wrong starting time. Must be positive.
    max_reconstruction_time : float, optional
        Reconstruct ocean points no further back than this (Ma); each point's mean distance
        is then over its time steps up to here. ``None`` (the default) reconstructs them back
        to their formation age. Either way, they are reconstructed no further back than the
        oldest time at which `topological_features` resolve any topologies (with a
        warning), since past that the points would stop moving. So this is for stopping
        earlier: at a plate model's stated oldest time, where its topologies resolve past it
        but are not meant to be used there (Müller et al. 2016's overlap past 230 Ma, for
        instance), or to limit the reconstruction for any other reason. That oldest time
        assumes the topologies cover the globe at every time they resolve: one whose
        coverage is broken or partial at its oldest times (a few stray topologies, say) is
        not detected, so give its stated oldest time here. ``gplately paleobathymetry`` and
        ``generate-distance-grids`` do, with ``-m/--model``.
    anchor_plate_id : int, default: 0
        The anchor plate: the frame everything is computed in. It applies even when
        `rotation_model` is already a :class:`pygplates.RotationModel`, overriding that
        model's own default anchor plate.
    clamp_distance_km : float, optional
        If given, mean distances above this (km) are clamped to it, in the grids returned
        and written. It must be positive; ``None`` (the default) does not clamp them. (The
        sediment-thickness relationship of Step 3 is fitted over distances up to 3000 km,
        and clamps the distances it is given to that by itself, whatever this is: see
        :func:`gplately.dutkiewicz_2017_sediment_thickness`'s ``max_distance_km``.)
    proximity_feature_types : sequence of str, optional
        If given, restrict `proximity_features` to these qualified feature type names (e.g.
        ``["gpml:PassiveContinentalBoundary"]``) before measuring distance.
    distance_threshold_radians : float, optional
        Stop looking for a proximity feature beyond this distance (radians). ``None`` (the
        default) means no limit.

        A point with no proximity feature within the threshold is *not* dropped from its own
        lifetime mean. It is recorded at ``math.pi`` radians -- half the Earth's
        circumference, about 20,015 km -- and averaged in like any other sample. The same
        substitution is made for a point that cannot be reached at all when routing around
        continent obstacles.

        This is deliberate (`gplately#465
        <https://github.com/GPlates/gplately/issues/465>`__). A point that far from a passive
        margin receives no sediment from it, so it should pull its mean distance up, towards
        less sediment. Leaving it out would average only its nearer samples, and predict
        more sediment than it should get. The true distance of a point beyond the threshold
        lies somewhere between the threshold and ``math.pi``, so this errs towards the far
        end: each such sample pulls the mean as much as about 6.7 samples at 3,000 km (the
        distance :func:`gplately.generate_paleobathymetry_grids` clamps mean distances to).
    continent_obstacle_features : any argument accepted by pygplates.FeaturesFunctionArgument, optional
        If given, distances are routed *around* these (reconstructed) obstacle geometries
        (typically continent/coastline polygons) instead of being a great-circle straight line
        -- see :mod:`gplately.lib.shortest_path`. ``None`` (the default) uses plain great-circle
        distance, which can be misleading where land lies between a point and the nearest
        margin (e.g. across a narrow isthmus).
    continent_polygon_features : any argument accepted by pygplates.FeaturesFunctionArgument, optional
        Continental polygons to contour into continents:
        :func:`gplately.generate_passive_margins` contours them, and the passive margins it
        finds are measured to (instead of `proximity_features`), and the continent contours
        routed around (instead of `continent_obstacle_features`; see
        `contours_as_obstacles`). Neither of those, nor `proximity_feature_types`, can be
        given with them. Needed for deep time, beyond about 250 Ma, where present-day
        continent-ocean boundaries miss pre-Pangea passive margins.

        The continents are contoured at every `time_increment`, from the youngest age grid's
        time back to the oldest time any ocean point is reconstructed to, each contour
        standing for its own time step, so that every step measures to the margins at its own
        time. (Contouring only the age grids' times would leave every step past the oldest of
        them no margins to measure to, each adding the greatest distance to a point's
        mean.) This happens when the first grid is computed, after the arguments are
        checked and the age grids read. Given an `output_directory`, the contours, passive
        margins and subduction zones are written to its ``ContinentContours`` folder (see
        :func:`gplately.generate_passive_margins`; but not the continent masks); a later run
        can reuse them by giving them as `proximity_features` and
        `continent_obstacle_features`.
    contouring_kwargs : dict, optional
        Contouring options for :func:`gplately.generate_passive_margins`, with
        `continent_polygon_features`: ``point_spacing_degrees``,
        ``area_threshold_square_kms``, ``buffer_and_gap_distance_kms``
        (:func:`gplately.continent_contouring_buffer_and_gap_ramp`, say),
        ``polygon_buffer_and_gap_distance_kms``, ``exclusion_area_threshold_square_kms``,
        ``separation_distance_threshold_radians`` and
        ``max_distance_of_subduction_from_active_margin_kms`` (the thresholds can vary with
        time). Its other parameters (the rotations, topologies, times, anchor plate, output,
        processes and memory limit) are set from this function's own.
    contours_as_obstacles : bool, default: True
        With `continent_polygon_features`, route distances around the contoured continents (and
        `plate_boundary_obstacle_feature_types`). ``False``
        measures straight-line distances to the contoured passive margins.
    plate_boundary_obstacle_feature_types : sequence of pygplates.FeatureType, optional
        Only used when routing around obstacles (`continent_obstacle_features`, or contoured
        continents): resolved plate-boundary sections of these feature types are *also*
        treated as obstacles at each time (default: mid-ocean ridges and subduction zones,
        which sediment does not typically flow across). Pass an empty sequence to only use
        the continents.
    shortest_path_grid_subdivision_depth : int, default: 6
        Only used when routing around obstacles: subdivision depth of the
        :class:`gplately.lib.shortest_path.Grid` used to route around obstacles -- spacing is
        ``90 / 2^depth`` degrees (default: 1.40625 degrees).
        At least 1. Higher values are more accurate, but take more memory and time: routing
        around Müller et al. (2019)'s coastlines, about 90 MB per process and 0.3 seconds per
        time step at 6, 730 MB and 1.6 seconds at 8, and about four times as much for each
        depth after that.
    output_directory : str, optional
        If given, write each time's grid to
        ``<output_directory>/mean_distance_<grid_spacing>d_<time>.nc``.
    decimal_places_in_time : int, optional
        Decimal places of the reconstruction time in the output filenames. Defaults to 1,
        reproducing the filenames of the workflow this was ported from. Times that are not
        distinct at this resolution would overwrite each other, so a clash raises
        `ValueError` rather than silently discarding grids -- raise this value when using a
        fractional time step. It is the same rule as pyBacktrack's
        ``output_file_decimal_places_in_time``.
    return_grids : bool, default: True
        Whether to return the grids. ``False`` returns each grid's filename instead, and
        keeps no grid once it is written, so it needs `output_directory`. Use it for long
        runs at fine spacings: at 0.1 degrees each grid is about 52 MB, so 101 times hold
        over 5 GB.
    nprocs : int, default: -2
        The most processes to compute distances in: a positive number, or a negative number
        counting back from all the CPUs this process may use (``-1`` for all of them, ``-2``,
        the default, for all but one), as for :class:`gplately.TopologySeafloorGrid`. Fewer
        run if there are too few age grids to share between them, or too little memory (see
        `max_memory_usage_in_gb`). The age grids are split into tasks of consecutive times,
        each processed in one pass back through time that shares the work of each time step
        between them -- at least 10 age grids per task where there are enough. Workers are
        started with loky (through joblib), so a script that uses them needs no ``if
        __name__ == "__main__":`` guard.
    max_memory_usage_in_gb : float, optional
        The most memory (GB) to use, between the processes and this one. Defaults to 75% of
        the memory this process may use: the machine's, or less where a Linux cgroup or SLURM
        allocation limits it (as on HPC systems and in containers). When it might limit the
        plan, what a task needs is measured before any task starts, and fewer processes, or
        smaller tasks, are used to stay within it.

    Returns
    -------
    dict
        Maps reconstruction time to a ``(lon, lat, grid)`` tuple (or, if `return_grids` is
        false, to the filename written): 1-D longitude/latitude coordinate arrays and a 2-D
        ``(lat, lon)`` array of lifetime-mean distance in kilometres. It is NaN where the
        age grid has no data and, when filtering up from `internal_grid_spacing`, at the
        few ocean points with no computed point within 1.2 internal spacings -- narrow seas
        the coarser grid misses (a few hundred nodes, under 0.01% of the ocean, at the
        defaults). An age grid with
        no input points inside it at all is warned about and skipped, so it has no entry
        here and no output file -- callers should not assume every time in
        `age_grid_filenames_and_times` is present.

    Raises
    ------
    ValueError
        If `grid_spacing`, or `internal_grid_spacing` (unless ``None``), is not positive or
        does not divide 180 degrees into a whole number of intervals, if
        `shortest_path_grid_subdivision_depth` is not a whole number of at least 1, if
        `return_grids` is false without `output_directory`, if
        `time_increment` is not positive, if some time in
        `age_grid_filenames_and_times` is negative or not a multiple of it, if two of those
        times would be written to the same file, if `clamp_distance_km` is not positive, if
        `proximity_features` is empty, contains polygons, or has none valid at any time step,
        if no topologies resolve at the youngest age grid's time (so nothing could
        be reconstructed), if `continent_polygon_features` is given with
        `proximity_features`, `proximity_feature_types` or `continent_obstacle_features`, if
        `contouring_kwargs`
        is given without it or has an invalid value, or if contouring finds no passive
        margins.
    TypeError
        If `contouring_kwargs` has a key that is not one of the contouring options.
    """
    if not return_grids and not output_directory:
        raise ValueError(
            "return_grids=False needs output_directory: otherwise the grids would be neither "
            "kept nor written."
        )
    # Counted below, so a one-pass iterator is materialised first.
    age_grid_filenames_and_times = list(age_grid_filenames_and_times)
    _, distance_grids = _distance_grids(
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
        distance_threshold_radians=distance_threshold_radians,
        continent_obstacle_features=continent_obstacle_features,
        continent_polygon_features=continent_polygon_features,
        contouring_kwargs=contouring_kwargs,
        contours_as_obstacles=contours_as_obstacles,
        contour_output_directory=(
            os.path.join(output_directory, "ContinentContours")
            if output_directory
            else None
        ),
        plate_boundary_obstacle_feature_types=plate_boundary_obstacle_feature_types,
        shortest_path_grid_subdivision_depth=shortest_path_grid_subdivision_depth,
        output_directory=output_directory,
        decimal_places_in_time=decimal_places_in_time,
        nprocs=nprocs,
        max_memory_usage_in_gb=max_memory_usage_in_gb,
        kept_output_grids=len(age_grid_filenames_and_times) if return_grids else 0,
    )
    results = {}
    # Closed even if this fails, so Step 2's workers are stopped rather than left running.
    with contextlib.closing(distance_grids):
        for _, time, lon, lat, grid, output_path in distance_grids:
            results[time] = (lon, lat, grid) if return_grids else output_path
    # In order of time, whatever order the tasks finished in.
    return dict(sorted(results.items()))


def _distance_grids(
    rotation_model,
    # Keyword-only, as in generate_passive_margin_distance_grids().
    *,
    proximity_features=None,
    topological_features,
    age_grid_filenames_and_times,
    grid_spacing=0.1,
    internal_grid_spacing=0.5,
    time_increment=1,
    max_reconstruction_time=None,
    anchor_plate_id=0,
    clamp_distance_km=None,
    proximity_feature_types=None,
    distance_threshold_radians=None,
    continent_obstacle_features=None,
    plate_boundary_obstacle_feature_types=_DEFAULT_PLATE_BOUNDARY_OBSTACLE_FEATURE_TYPES,
    shortest_path_grid_subdivision_depth=6,
    output_directory=None,
    decimal_places_in_time=None,
    nprocs=-2,
    max_memory_usage_in_gb=None,
    kept_output_grids=0,
    continent_polygon_features=None,
    contouring_kwargs=None,
    contours_as_obstacles=True,
    contour_output_directory=None,
):
    """The work of :func:`generate_passive_margin_distance_grids`, one age grid at a time.

    Checks its arguments, loads the features and finds which age grids have ocean points
    straight away, then returns ``(skipped, distance_grids)``: the filenames of the age grids
    with none (skipped, with a warning), and an iterator yielding
    ``(age_grid_filename, time, lon, lat, grid, output_path)`` for the rest, in the order their
    tasks finish. The filenames it yields are absolute (worker processes keep the working
    directory they started in). Nothing is computed until the iterator is first asked for a
    grid. Each grid is finished (filtered up to `grid_spacing`, clamped and, given
    `output_directory`, written) in this process as its task's results arrive, while other
    tasks are still being computed. A caller that is done with each grid before asking for the
    next holds only one output grid at a time: about 52 MB at 0.1 degrees. A caller that keeps
    them says how many in `kept_output_grids`, so the memory limit allows for them. With
    `continent_polygon_features`, the continents are contoured (into
    `contour_output_directory`, if given) when the iterator is first asked, before any
    distances are computed.
    """
    # Everything cheap is validated up front, before a single file is opened or a single
    # point reconstructed: these are the mistakes that would otherwise surface as a wrong
    # number or a missing grid at the end of a long run.
    contouring = continent_polygon_features is not None
    if contouring:
        _check_contouring_arguments(
            contouring_kwargs,
            proximity_features=proximity_features,
            proximity_feature_types=proximity_feature_types,
            continent_obstacle_features=continent_obstacle_features,
        )
    elif contouring_kwargs:
        raise ValueError(
            "contouring_kwargs needs continent_polygon_features (to contour)."
        )
    (
        age_grid_filenames_and_times,
        upscale,
        max_workers,
        decimal_places_in_time,
    ) = _checked_step_2_arguments(
        age_grid_filenames_and_times,
        grid_spacing=grid_spacing,
        internal_grid_spacing=internal_grid_spacing,
        time_increment=time_increment,
        output_directory=output_directory,
        decimal_places_in_time=decimal_places_in_time,
        nprocs=nprocs,
        max_memory_usage_in_gb=max_memory_usage_in_gb,
        shortest_path_grid_subdivision_depth=shortest_path_grid_subdivision_depth,
    )
    _check_clamp_distance_km(clamp_distance_km)

    rotation_model = pygplates.RotationModel(
        rotation_model, default_anchor_plate_id=anchor_plate_id
    )

    # (With contouring, the proximity features are the passive margins it finds, later. The
    # continents it contours are loaded now, as the proximity features are otherwise, so
    # that a missing file is reported before the age grids are read.)
    using_default_proximity_features = False
    proximity_feature_list = None
    continent_polygon_feature_list = None
    if contouring:
        continent_polygon_feature_list = pygplates.FeaturesFunctionArgument(
            continent_polygon_features
        ).get_features()
    else:
        # Checked before anything is reconstructed, but necessarily after the features are
        # loaded, since it is their geometry type that matters.
        using_default_proximity_features = proximity_features is None
        if using_default_proximity_features:
            logger.info(
                "Step 2: measuring distance to GPlately's present-day passive-margin "
                "continent-ocean-boundary line segments (%s): Muller et al. (2016), made "
                "compatible with Zahirovic et al. (2022). Give proximity features of your own "
                "for plate models these do not match, or for before about 250 Ma.",
                PRESENT_DAY_PASSIVE_MARGINS_FILENAME,
            )
            proximity_features = PRESENT_DAY_PASSIVE_MARGINS_FILENAME
        proximity_feature_list = pygplates.FeaturesFunctionArgument(
            proximity_features
        ).get_features()
        if proximity_feature_types:
            feature_types = [
                pygplates.FeatureType.create_from_qualified_string(feature_type)
                for feature_type in proximity_feature_types
            ]
            proximity_feature_list = [
                feature
                for feature in proximity_feature_list
                if feature.get_feature_type() in feature_types
            ]
        _check_proximity_features(proximity_feature_list, proximity_feature_types)

    topological_feature_list = pygplates.FeaturesFunctionArgument(
        topological_features
    ).get_features()

    continent_obstacle_feature_list = None
    if continent_obstacle_features is not None:
        continent_obstacle_feature_list = pygplates.FeaturesFunctionArgument(
            continent_obstacle_features
        ).get_features()
    if continent_obstacle_features is not None or (
        contouring and contours_as_obstacles
    ):
        plate_boundary_obstacle_feature_types = [
            (
                pygplates.FeatureType.create_from_qualified_string(feature_type)
                if isinstance(feature_type, str)
                else feature_type
            )
            for feature_type in (plate_boundary_obstacle_feature_types or [])
        ]

    # The points distances are computed at, and the points of the output grids. They are the
    # same points unless the mean distances are filtered up to a finer output grid.
    point_spacing = internal_grid_spacing if upscale else grid_spacing
    _, _, lon_flat, lat_flat = _generate_input_points_grid(point_spacing)
    output_lon_1d, output_lat_1d, output_lon_flat, output_lat_flat = (
        _generate_input_points_grid(grid_spacing)
    )

    extent = _step_2_extent_of(
        rotation_model,
        topological_feature_list,
        age_grid_filenames_and_times,
        lon_flat,
        lat_flat,
        time_increment,
        max_reconstruction_time,
    )
    skipped = list(extent.skipped)
    age_grid_point_counts = extent.age_grid_point_counts
    max_reconstruction_time = extent.max_reconstruction_time

    # The bundled passive margins are present-day, Mesozoic-Cenozoic ones. Points that formed
    # before them are reconstructed past them unless the reconstruction stops first. Each age
    # grid's share is judged on its own: one age grid of old crust among many young ones is
    # still measured to margins that did not exist.
    if using_default_proximity_features and (
        max_reconstruction_time is None
        or max_reconstruction_time > _DEFAULT_PROXIMITY_FEATURES_OLDEST_TIME
    ):
        old_shares = [
            (time, extent.points_formed_before.get((filename, time), 0) / count)
            for filename, time, count in age_grid_point_counts
        ]
        mostly_old = [
            (time, share)
            for time, share in old_shares
            if share > _DEFAULT_PROXIMITY_FEATURES_WARNING_SHARE
        ]
        if mostly_old:
            oldest_time, largest_share = max(mostly_old, key=lambda entry: entry[1])
            logger.warning(
                "Step 2: in %d of the %d age grids (%s Ma), more than %s of the ocean points "
                "formed before about %g Ma (as many as %s, at %g Ma), but the default "
                "proximity features, present-day passive margins, do not capture passive "
                "margins from before then (before Pangea's breakup). Give proximity features "
                "that do: contour continents (continent_polygon_features, or "
                "--contour-continents on the command line), or give passive margins from "
                "gplately.generate_passive_margins().",
                len(mostly_old),
                len(old_shares),
                _times_text([time for time, _ in mostly_old]),
                _percentage(_DEFAULT_PROXIMITY_FEATURES_WARNING_SHARE),
                _DEFAULT_PROXIMITY_FEATURES_OLDEST_TIME,
                _percentage(largest_share),
                oldest_time,
            )
        elif any(share > 0 for _, share in old_shares):
            num_points = sum(count for _, _, count in age_grid_point_counts)
            logger.info(
                "Step 2: %s of the ocean points formed before about %g Ma (at most %s in any "
                "one age grid), earlier than the default proximity features capture passive "
                "margins; too few to matter much.",
                _percentage(sum(extent.points_formed_before.values()) / num_points),
                _DEFAULT_PROXIMITY_FEATURES_OLDEST_TIME,
                _percentage(max(share for _, share in old_shares)),
            )

    # Everything a task needs, in a form that pickles (for worker processes).
    setup = {
        "rotation_model": rotation_model,
        "proximity_features": proximity_feature_list,
        "topological_features": topological_feature_list,
        "continent_obstacle_features": continent_obstacle_feature_list,
        "plate_boundary_obstacle_feature_types": plate_boundary_obstacle_feature_types,
        "shortest_path_grid_subdivision_depth": shortest_path_grid_subdivision_depth,
        "distance_threshold_radians": distance_threshold_radians,
        "time_increment": time_increment,
        "max_reconstruction_time": max_reconstruction_time,
        "point_spacing": point_spacing,
    }

    # Proximity features that were given (the default ones are present-day passive margins,
    # whose reach back in time is reported above; contoured ones are checked when contoured)
    # must be valid at the time steps Step 2 takes, or there is nothing to measure to.
    if (
        proximity_feature_list is not None
        and not using_default_proximity_features
        and age_grid_point_counts
    ):
        _check_proximity_features_cover_step_2(
            proximity_feature_list, extent, time_increment
        )

    if output_directory:
        os.makedirs(output_directory, exist_ok=True)

    def finish(age_grid_filename, age_grid_time, mean_distance_km):
        """Clamp, filter up to the output spacing, write; return what the iterator yields."""
        if clamp_distance_km is not None:
            mean_distance_km = np.where(
                mean_distance_km > clamp_distance_km,
                clamp_distance_km,
                mean_distance_km,
            )
        if upscale:
            age_grid, grid_lon, grid_lat = read_netcdf_grid(
                age_grid_filename, return_grids=True
            )
            # Nearest, not linear: linear sampling makes NaN spread one cell into the ocean
            # around it. On an age grid at the output spacing the output points are its own
            # nodes, so this is exactly the age grid's ocean. (And none of it outside a
            # regional age grid.)
            output_is_ocean = np.isfinite(
                _sample_age_grid(
                    output_lon_flat,
                    output_lat_flat,
                    age_grid,
                    grid_lon,
                    grid_lat,
                    nearest_only=True,
                )
            )
            del age_grid
            mean_distance_km = _upscale_mean_distances(
                mean_distance_km,
                lon_flat,
                lat_flat,
                internal_grid_spacing,
                output_lon_flat,
                output_lat_flat,
                output_is_ocean,
            )

        grid = mean_distance_km.reshape(output_lat_1d.size, output_lon_1d.size)

        output_path = None
        if output_directory:
            output_path = os.path.join(
                output_directory,
                distance_grid_filename(
                    grid_spacing, age_grid_time, decimal_places_in_time
                ),
            )
            write_netcdf_grid(output_path, grid)

        return (
            age_grid_filename,
            age_grid_time,
            output_lon_1d,
            output_lat_1d,
            grid,
            output_path,
        )

    def iterate():
        if not age_grid_point_counts:
            return
        if contouring:
            # The passive margins to measure to, and the continents to route around, at each
            # of the time steps the reconstruction will take.
            _contour_for_step_2(
                setup,
                extent,
                continent_polygon_feature_list=continent_polygon_feature_list,
                contouring_kwargs=contouring_kwargs or {},
                contours_as_obstacles=contours_as_obstacles,
                anchor_plate_id=anchor_plate_id,
                output_directory=contour_output_directory,
                nprocs=nprocs,
                max_memory_usage_in_gb=max_memory_usage_in_gb,
            )
        plan, tasks = _choose_distance_tasks(
            setup,
            age_grid_point_counts,
            max_workers,
            max_memory_usage_in_gb,
            lon_flat.size,
            output_lon_flat.size,
            kept_output_grids,
        )
        if plan.num_workers == 1:
            for task in tasks:
                for entry in _distance_task(setup, task):
                    yield finish(*entry)
            return

        from ..utils.compute_resources import results_as_completed, worker_processes

        # Workers of this run's own, stopped when Step 2 is done (or abandoned).
        with worker_processes(plan.num_workers) as executor:
            # Each as soon as it is done, whatever the order, so that finished results do
            # not wait behind a slower earlier task (holding memory) while later tasks run;
            # each released once handled; and no more than one task per worker submitted
            # and not yet handled, so results cannot pile up here if this process falls
            # behind (the plan allows for one waiting per worker).
            for task_result in results_as_completed(
                executor,
                _distance_task,
                [(setup, task) for task in tasks],
                max_in_flight=plan.num_workers,
            ):
                for entry in task_result:
                    yield finish(*entry)
                # Not held while waiting for the next.
                entry = task_result = None

    return skipped, iterate()

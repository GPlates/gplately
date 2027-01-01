#
#    Copyright (C) 2024-2026 The University of Sydney, Australia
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
import logging
import math
import os
from typing import Optional, Union

import numpy as np
import pygplates

from .. import ptt as _ptt
from ..grids import read_netcdf_grid

logger = logging.getLogger("gplately")


class ReconstructByTopologies(object):
    """Reconstruct points using topologies and deactivates those that subduct at converging plate boundaries.

    This uses a new approach to collision detection of seed points
    (to determine if they get subducted going forward in time and hence deactivated).
    Previously we detected if the velocity delta of a seed point exceeded a threshold (when that point
    transitioned from one plate to another) - and the point had to be close enough to the boundary.
    Instead, we now take the plate containing a seed point at the current time and resolve it at the next time
    (ie, current time plus time step) and see if its resolved shape still contains that seed point
    (reconstructed to the next time). If it does then the seed point remains active (otherwise it's deactivated).
    Note that the *same* plate is resolved at the current and next times. Usually when you resolve topologies
    at a different time you will get different plates (eg, there could be plate merges or splits).
    So, to resolve the *same* plate, some fenagling is required to ensure that a resolved plate boundary at the
    current time can also be resolved at the next time. The end result is that any boundary around a plate that
    converges will naturally deactivate seed points near that boundary (without having to use thresholds, etc).
    And this doesn't require plate boundaries to be labelled as converging (ie, subduction zones).
    """

    # A warning is logged when, in one time step, more than this fraction of the active points fall outside all
    # topologies (and get deactivated), and more than this number of them do. Cracks between topologies (a point or two,
    # common in some models) stay below both, as does a crack among a small set of points (such as the seed points created at
    # one time along the ridges), whereas a real gap does not (eg, an inverted topology in one model leaves over 10% of the
    # globe uncovered for two time steps).
    #
    # So the warning adapts to how densely the points cover the globe. With 10,000 points or more, the fraction decides. With
    # fewer, the number does: the gap has to be larger the sparser the points are (eg, over about 1% of 1,000 points).
    UNCOVERED_POINTS_WARNING_FRACTION = 0.001
    UNCOVERED_POINTS_WARNING_MIN_COUNT = 10

    def __init__(
        self,
        plate_reconstruction,
        reconstruction_begin_time,
        reconstruction_end_time,
        reconstruction_time_interval,
        points,
        *,
        point_begin_times: Union[np.ndarray, list, None] = None,
        point_end_times: Union[np.ndarray, list, None] = None,
        continent_mask_filepath_format=None,
        uncovered_points_warning_times: Optional[set] = None,
    ):
        """
        continent_mask_filepath_format: str
            The format of the file path of the continental mask grids that is converted to a
            file path using ``continent_mask_filepath_format.format(time)``.
        uncovered_points_warning_times: set, optional
            The times at which a warning has already been logged about points that fell outside all topologies. There's no
            further warning at those times, and any new ones are added to the set. So reconstructions that share a set warn
            once about the gap at a time, rather than once each.
        """

        self.plate_reconstruction = plate_reconstruction

        # Set up an array of reconstruction times covering the reconstruction time span.
        self.reconstruction_begin_time = reconstruction_begin_time
        self.reconstruction_end_time = reconstruction_end_time
        if reconstruction_time_interval <= 0.0:
            raise ValueError("'reconstruction_time_interval' must be positive.")
        # Reconstruction can go forward or backward in time.
        if self.reconstruction_begin_time > self.reconstruction_end_time:
            self._reconstruction_time_step = -reconstruction_time_interval
        else:
            self._reconstruction_time_step = reconstruction_time_interval
        # Get number of times including end time if time span is a multiple of time step.
        # The '1' is because, for example, 2 time intervals is 3 times.
        # The '1e-6' deals with limited floating-point precision, eg, we want (3.0 - 0.0) / 1.0 to be 3.0 and not 2.999999 (which gets truncated to 2).
        self._num_times = 1 + int(
            math.floor(
                1e-6
                + float(self.reconstruction_end_time - self.reconstruction_begin_time)
                / self._reconstruction_time_step
            )
        )
        # It's possible the time step is larger than the time span, in which case we change it to equal the time span
        # unless the reconstruction begin and end times are equal (in which case there'll be only one reconstruction snapshot).
        # This guarantees there'll be at least one time step (which has two times; one at either end of interval).
        if (
            self._num_times == 1
            and self.reconstruction_end_time != self.reconstruction_begin_time
        ):
            self._num_times = 2
            self._reconstruction_time_step = (
                self.reconstruction_end_time - self.reconstruction_begin_time
            )
        self._reconstruction_time_interval = math.fabs(self._reconstruction_time_step)

        self._last_time_index = self._num_times - 1

        self.points = points
        self.num_points = len(points)

        # Use the specified point begin times if provided (otherwise use 'inf').
        if point_begin_times is None:
            self.point_begin_times = np.full(self.num_points, np.inf)
        else:
            # Make sure numpy array (if not already).
            self.point_begin_times = np.asarray(point_begin_times)
            if len(self.point_begin_times) != self.num_points:
                raise ValueError(
                    "Length of 'point_begin_times' must match length of 'points'."
                )

        # Use the specified point end times if provided (otherwise use '-inf').
        if point_end_times is None:
            self.point_end_times = np.full(self.num_points, -np.inf)
        else:
            # Make sure numpy array (if not already).
            self.point_end_times = np.asarray(point_end_times)
            if len(self.point_end_times) != self.num_points:
                raise ValueError(
                    "Length of 'point_end_times' must match length of 'points'."
                )

        self._continent_mask_filepath_format = continent_mask_filepath_format

        # Note: Don't replace an *empty* set (it's the caller's, to share).
        if uncovered_points_warning_times is None:
            uncovered_points_warning_times = set()
        self._uncovered_points_warning_times = uncovered_points_warning_times

    def reconstruct(self):
        # Initialise the reconstruction.
        self.begin_reconstruction()

        # Loop over the reconstruction times until reached end of the reconstruction time span, or
        # all points have entered their valid time range *and* either exited their time range or
        # have been deactivated (subducted forward in time or consumed by MOR backward in time).
        while self.reconstruct_to_next_time():
            pass

        return self.get_current_active_points()

    def begin_reconstruction(self):
        self._current_time_index = 0

        # Store active and inactive points here.
        #
        # NOTE: Deactivated points will NOT get reset to None - we'll just ignore them.
        self._all_current_points = [None] * self.num_points

        # A boolean array indicating which points (in 'self._all_current_points') are active.
        self._point_is_currently_active = np.zeros(self.num_points, dtype=bool)

        # Each point can only get activated once (after deactivation it cannot be reactivated).
        self._point_has_been_activated = np.zeros(self.num_points, dtype=bool)

        # Activate any original points whose begin time is equal to (or older than) the newly updated current time.
        # Deactivate any activated points whose end time is equal to (or younger than) the newly updated current time.
        self._activate_deactivate_points_using_their_begin_end_times()

        # Deactivate any newly actived points that are masked by the continents.
        self._deactivate_continent_masked_points()

    def get_current_time_index(self):
        return self._current_time_index

    def get_current_time(self):
        return (
            self.reconstruction_begin_time
            + self._current_time_index * self._reconstruction_time_step
        )

    def get_current_active_points(self):
        """Return those points that are currently active."""
        return [
            self._all_current_points[point_index]
            for point_index in self.get_current_active_point_indices()
        ]

    def get_current_active_point_indices(self):
        """Return the indices of the currently active points (into the original points)."""
        return np.where(self._point_is_currently_active)[0]

    def reconstruct_to_next_time(self):
        # If we're at the last time then there is no next time to reconstruct to.
        if self._current_time_index == self._last_time_index:
            return False

        # If all points have been previously activated, but none are currently active then we're finished.
        # This means all points have entered their valid time range *and* either exited their time range or
        # have been deactivated (subducted forward in time or consumed by MOR backward in time).
        if np.all(self._point_has_been_activated) and not np.any(
            self._point_is_currently_active
        ):
            return False

        # Call the main implementation.
        self._reconstruct_to_next_time_impl()

        # Move the current time to the next time.
        self._current_time_index += 1

        # Activate any original points whose begin time is equal to (or older than) the newly updated current time.
        # Deactivate any activated points whose end time is equal to (or younger than) the newly updated current time.
        self._activate_deactivate_points_using_their_begin_end_times()

        # Deactivate any active points that are masked by the continents.
        #
        # This includes deactivating any newly activated points.
        #
        # Note: This is done at the newly updated current time.
        self._deactivate_continent_masked_points()

        # We successfully reconstructed to the next time.
        return True

    def _reconstruct_to_next_time_impl(self):

        current_time = self.get_current_time()
        # Positive/negative time step means reconstructing backward/forward in time.
        next_time = current_time + self._reconstruction_time_step

        # Resolved the topologies at the current time.
        curr_topological_snapshot = self.plate_reconstruction.topological_snapshot(
            current_time, include_topological_slab_boundaries=False
        )

        # Get the resolved networks and rigid plates.
        curr_resolved_networks = curr_topological_snapshot.get_resolved_topologies(
            pygplates.ResolveTopologyType.network  # type: ignore
        )
        curr_resolved_boundaries = curr_topological_snapshot.get_resolved_topologies(
            pygplates.ResolveTopologyType.boundary  # type: ignore
        )

        # Get the currently active points and their indices (into the original points).
        curr_active_point_indices = self.get_current_active_point_indices()
        curr_active_points = [
            self._all_current_points[point_index]
            for point_index in curr_active_point_indices
        ]

        # For each active current point find the resolved topology network or rigid plate containing it.
        curr_active_points_spatial_tree = (
            _ptt.utils.points_spatial_tree.PointsSpatialTree(curr_active_points)
        )
        curr_active_point_resolved_networks = (
            _ptt.utils.points_in_polygons.find_polygons_using_points_spatial_tree(
                curr_active_points,
                curr_active_points_spatial_tree,
                [
                    resolved_topology.get_resolved_boundary()
                    for resolved_topology in curr_resolved_networks
                ],
                curr_resolved_networks,
            )
        )
        # For rigid plates, find *all* those containing each point, so that where rigid plates overlap the smallest one
        # can be chosen (below). A plate drawn inside a larger one, without a hole for it, is presumably meant to be carved
        # out of the larger one. (Asking for the first hit with the polygons sorted smallest first would not do this:
        # the spatial tree fills a node lying entirely inside a large plate with that plate, and stops.)
        curr_active_point_resolved_boundaries = (
            _ptt.utils.points_in_polygons.find_polygons_using_points_spatial_tree(
                curr_active_points,
                curr_active_points_spatial_tree,
                [
                    resolved_topology.get_resolved_boundary()
                    for resolved_topology in curr_resolved_boundaries
                ],
                curr_resolved_boundaries,
                all_polygons=True,
            )
        )
        curr_resolved_boundary_areas = {
            resolved_topology: resolved_topology.get_resolved_boundary().get_area()
            for resolved_topology in curr_resolved_boundaries
        }

        if len(curr_active_point_resolved_networks) != len(
            curr_active_point_resolved_boundaries
        ):
            raise RuntimeError(
                "Unexpected length mismatch of arrays of resolved topologies containing points."
            )

        # Map of current resolved topologies to the active points contained within them (their point indices).
        map_curr_resolved_topology_to_active_point_indices = {}

        # Iterate over the resolved topologies containing all currently active points and get a list of the unique resolved topologies.
        #
        # Note: A resolved topology for a currently active point can be None if it fell outside all resolved topologies.
        #       In this case we'll just deactivate the point. Previously we would keep it active but just not reconstruct it
        #       (ie, the current and next positions would be the same). However the point might end up in weird locations.
        #       Nor would moving it rigidly with a plate ID do: a seafloor point has no plate ID that is right for its whole
        #       history, and a point of plate 0 would still move when the anchor plate is not 0. Besides, we don't know what
        #       a gap is or how long it lasts, and a large one is usually an error in the model (eg, an inverted topology),
        #       so points there can't be trusted anyway. How often it happens depends on the model: rarely, and a point or two
        #       at a time, in most; but a model with real gaps can lose many points (so a warning is logged below, when the
        #       loss is large enough not to be a crack between topologies).
        num_curr_active_points = len(curr_active_points)
        num_uncovered_points = 0
        for index in range(len(curr_active_points)):

            # Index into the active and inactive points 'self._all_current_points'.
            curr_point_index = curr_active_point_indices[index]

            # If point is inside a resolved *network* then prefer that, otherwise see if it's inside a rigid plate.
            # This is because deforming networks can overlay rigid plates.
            curr_active_point_resolved_topology = curr_active_point_resolved_networks[
                index
            ]
            if curr_active_point_resolved_topology is None:
                # Where rigid plates overlap, the smallest one containing the point wins.
                curr_active_point_containing_boundaries = (
                    curr_active_point_resolved_boundaries[index]
                )
                if curr_active_point_containing_boundaries:
                    curr_active_point_resolved_topology = min(
                        curr_active_point_containing_boundaries,
                        key=curr_resolved_boundary_areas.__getitem__,
                    )

            # See if current active point fell outside all current resolved topologies.
            if curr_active_point_resolved_topology is None:
                # Current point is currently active but it fell outside all resolved topologies.
                # So we deactivate it.
                self._point_is_currently_active[curr_point_index] = False
                num_uncovered_points += 1

                # Continue to next active point.
                continue

            # If resolved topology has not been encountered yet then give it an empty list of point indices.
            if (
                curr_active_point_resolved_topology
                not in map_curr_resolved_topology_to_active_point_indices
            ):
                map_curr_resolved_topology_to_active_point_indices[
                    curr_active_point_resolved_topology
                ] = []

            # Add the index of the currently active point to the resolved topology containing it.
            map_curr_resolved_topology_to_active_point_indices[
                curr_active_point_resolved_topology
            ].append(curr_point_index)

        # Warn if enough points fell outside all resolved topologies that it isn't just a crack between topologies
        # (unless there's already been a warning at this time).
        #
        # Note: Reconstructions sharing these times can begin at different times, so their current times can differ by rounding.
        warning_time = round(float(current_time), 6)
        if (
            num_uncovered_points > self.UNCOVERED_POINTS_WARNING_MIN_COUNT
            and num_uncovered_points
            > self.UNCOVERED_POINTS_WARNING_FRACTION * num_curr_active_points
            and warning_time not in self._uncovered_points_warning_times
        ):
            self._uncovered_points_warning_times.add(warning_time)
            logger.warning(
                "Reconstructing from %g to %g Ma: deactivated %d of %d active points (%.2f%%) that fell outside all topologies "
                "at %g Ma. The topologies leave a gap there, which may be an error in the plate model.",
                current_time,
                next_time,
                num_uncovered_points,
                num_curr_active_points,
                100.0 * num_uncovered_points / num_curr_active_points,
                current_time,
            )

        # Prevent usage since might no longer be representative of the active points because
        # we might've just deactivated some points that fell outside all resolved topologies.
        del curr_active_points
        del curr_active_point_indices

        # The current resolved topologies that contain active points.
        curr_active_resolved_topologies = list(
            map_curr_resolved_topology_to_active_point_indices.keys()
        )

        # Decides which plates can't be trusted to place things at the next time (and extrapolates what they move).
        next_time_placement = self._NextTimePlacement(
            self.plate_reconstruction,
            curr_topological_snapshot,
            current_time - self._reconstruction_time_step,  # the previous time
            current_time,
            next_time,
        )

        # The *next* topology features and their topological section features.
        next_topological_features = self._NextTopologicalFeatures(
            next_time, next_time_placement
        )
        # Map of each *next* topology boundary feature to the current resolved topology it was created from.
        map_next_topology_boundary_feature_to_curr_resolved_topology = {}
        # Current resolved topologies that could not be carried to the next time, and why.
        curr_resolved_topology_failures = {}
        # For each current resolved topology, create a corresponding *next* topological boundary feature and
        # all the topological section features referenced by them.
        for curr_resolved_topology in curr_active_resolved_topologies:
            try:
                next_topology_boundary_feature = (
                    next_topological_features.add_current_topology(
                        curr_resolved_topology
                    )
                )
            except (RuntimeError, pygplates.GPlatesError) as error:  # type: ignore
                # One unusual topology shouldn't abort the whole reconstruction (which may be hours into a gridding run).
                # Its points get deactivated below, as for a topology that cannot be resolved at the next time.
                #
                # Note: Any section features already added for it are harmless (only other topologies that share them use them).
                curr_resolved_topology_failures[curr_resolved_topology] = (
                    "its boundary could not be rebuilt for the next time ({}: {})".format(
                        type(error).__name__, error
                    )
                )
                continue
            map_next_topology_boundary_feature_to_curr_resolved_topology[
                next_topology_boundary_feature
            ] = curr_resolved_topology

        # Resolve the topologies to the *next* time step.
        next_topological_snapshot = pygplates.TopologicalSnapshot(  # type: ignore
            next_topological_features.next_topological_section_features
            + next_topological_features.next_topological_boundary_features,
            self.plate_reconstruction.rotation_model,
            next_time,
        )

        # Map each current resolved topology to its next resolved topology.
        map_curr_to_next_resolved_topologies = {}
        for (
            next_resolved_topology
        ) in next_topological_snapshot.get_resolved_topologies():
            curr_resolved_topology = (
                map_next_topology_boundary_feature_to_curr_resolved_topology.get(
                    next_resolved_topology.get_feature()
                )
            )
            # It's possible that the next topology could not get resolved at the next time step.
            # This generally shouldn't happen though.
            if curr_resolved_topology is not None:
                map_curr_to_next_resolved_topologies[curr_resolved_topology] = (
                    next_resolved_topology
                )

        # Iterate over all currently active points to reconstruct them to the next time step and
        # see if they've been consumed by a convergent plate boundary.
        #
        # Note: Active points are grouped by the current resolved topology containing them.
        for (
            curr_resolved_topology,
            curr_resolved_topology_active_point_indices,
        ) in map_curr_resolved_topology_to_active_point_indices.items():

            # The next resolved topology associated with the current resolved topology.
            next_resolved_topology = map_curr_to_next_resolved_topologies.get(
                curr_resolved_topology
            )
            if next_resolved_topology is None:
                # The current topology could not be resolved to the next time step.
                # So we deactivate all points that it contains. This generally shouldn't happen though
                # (it happened in none of about 180,000 topology-steps over 11 plate models).
                self._deactivate_topology_points(
                    curr_resolved_topology,
                    curr_resolved_topology_active_point_indices,
                    curr_resolved_topology_failures.get(
                        curr_resolved_topology,
                        "it could not be resolved at the next time",
                    ),
                    current_time,
                    next_time,
                )
                continue

            # Get the boundary polygon of the next resolved topology.
            #
            # If the next resolved topology is consistent with the current resolved topology then we're fine,
            # otherwise we need to replace the boundary of the next resolved topology with something more consistent.
            try:
                next_resolved_topology_boundary = self._NextTopologicalBoundary(
                    curr_resolved_topology,
                    next_resolved_topology,
                    self.plate_reconstruction.rotation_model,
                    next_time_placement,
                ).get_next_resolved_topology_boundary()
            except (RuntimeError, pygplates.GPlatesError) as error:  # type: ignore
                # As above, one unusual topology shouldn't abort the whole reconstruction.
                self._deactivate_topology_points(
                    curr_resolved_topology,
                    curr_resolved_topology_active_point_indices,
                    "its boundary at the next time could not be built ({}: {})".format(
                        type(error).__name__, error
                    ),
                    current_time,
                    next_time,
                )
                continue

            # How to move the topology's points to the next time.
            #
            # If its plate (or, for a deforming network, the plate of any of its boundary sections) can't be trusted at the
            # next time then each point instead continues its motion over the previous time step for one more step:
            # by the plate's stage rotation (rigid plate), or along each point's own previous motion (deforming network,
            # whose deformation pyGPlates calculates from the plates of its nearby vertices).
            #
            # Note: A network's own plate ID is not used (it needn't name a plate that moves it).
            extrapolation_rotation = None
            extrapolate_each_point = False
            if isinstance(
                curr_resolved_topology, pygplates.ResolvedTopologicalNetwork  # type: ignore
            ):
                extrapolate_each_point = (
                    next_time_placement.is_topology_boundary_untrusted(
                        curr_resolved_topology
                    )
                )
            else:
                plate_id = (
                    curr_resolved_topology.get_feature().get_reconstruction_plate_id(
                        None
                    )
                )
                if plate_id is not None and next_time_placement.is_plate_untrusted(
                    plate_id
                ):
                    extrapolation_rotation = (
                        next_time_placement.get_rigid_plate_extrapolation_rotation(
                            plate_id
                        )
                    )

            # Iterate over the currently active points contained by the current resolved topology.
            for point_index in curr_resolved_topology_active_point_indices:

                # Reconstruct the currently active point from its position at current time to its position at the next time step.
                curr_active_point = self._all_current_points[point_index]
                if extrapolation_rotation is not None:
                    next_active_point = extrapolation_rotation * curr_active_point
                elif extrapolate_each_point:
                    previous_active_point = curr_resolved_topology.reconstruct_point(
                        curr_active_point, next_time_placement.previous_time
                    )
                    next_active_point = (
                        next_time_placement.extrapolate_geometry(
                            previous_active_point, curr_active_point
                        )
                        if previous_active_point is not None
                        else None
                    )
                else:
                    next_active_point = curr_resolved_topology.reconstruct_point(
                        curr_active_point, next_time
                    )
                # This should not be None because the currently active point has previously been determined to be inside
                # the current resolved topology. But if it is, the point can't be moved, so deactivate it.
                if next_active_point is None:
                    self._point_is_currently_active[point_index] = False
                    continue

                # See if the location (of the current active point) reconstructed to the *next* time step
                # is inside the current topology resolved to the *next* time step.
                #
                # If it is outside then it is subducting going forward in time (or consumed by a mid-ocean ridge going backward in time).
                # It doesn't necessarily have to happen at a subduction zone (or mid-ocean ridge). It can be any part of a plate boundary
                # that is convergent forward in time (or divergent forward in time; which is convergent backward in time).
                if not next_resolved_topology_boundary.is_point_in_polygon(
                    next_active_point
                ):
                    self._point_is_currently_active[point_index] = False
                    continue

                # The current active point was not consumed by a plate boundary.
                # So update its position.
                self._all_current_points[point_index] = next_active_point

    def _deactivate_topology_points(
        self,
        curr_resolved_topology,
        curr_resolved_topology_active_point_indices,
        reason,
        current_time,
        next_time,
    ):
        """Deactivate the active points of a topology that cannot be carried to the next time, and log why."""

        self._point_is_currently_active[curr_resolved_topology_active_point_indices] = (
            False
        )

        feature = curr_resolved_topology.get_feature()
        logger.warning(
            "Reconstructing from %g to %g Ma: deactivated %d point(s) in topology '%s' (plate %s, feature ID %s): %s.",
            current_time,
            next_time,
            len(curr_resolved_topology_active_point_indices),
            feature.get_name(),
            feature.get_reconstruction_plate_id(None),
            feature.get_feature_id().get_string(),
            reason,
        )

    def _activate_deactivate_points_using_their_begin_end_times(self):
        current_time = self.get_current_time()

        # Get indices of points that are not active and have never been activated.
        curr_inactive_and_not_yet_activated_point_indices = np.where(
            ~self._point_is_currently_active & ~self._point_has_been_activated
        )[0]
        # See which of those points we can activate.
        activate_point_indices = curr_inactive_and_not_yet_activated_point_indices[
            (
                current_time
                <= self.point_begin_times[
                    curr_inactive_and_not_yet_activated_point_indices
                ]
            )
            & (
                current_time
                >= self.point_end_times[
                    curr_inactive_and_not_yet_activated_point_indices
                ]
            )
        ]
        # Activate those points.
        self._point_is_currently_active[activate_point_indices] = True
        # Copy original point into currently active points array.
        for point_index in activate_point_indices:
            self._all_current_points[point_index] = self.points[point_index]
        # Mark those points as having been activated.
        self._point_has_been_activated[activate_point_indices] = True

        # Get indices of points that are active (and hence must have been previously activated).
        curr_active_point_indices = np.where(self._point_is_currently_active)[0]
        # See which of those points we can deactivate.
        deactivate_point_indices = curr_active_point_indices[
            ~(
                (current_time <= self.point_begin_times[curr_active_point_indices])
                & (current_time >= self.point_end_times[curr_active_point_indices])
            )
        ]
        # Deactivate those points.
        self._point_is_currently_active[deactivate_point_indices] = False
        # Leave deactivated points in the currently active points array (we'll just ignore them).

    def _deactivate_continent_masked_points(self):
        # If no continental collision detection requested then just return.
        if self._continent_mask_filepath_format is None:
            return

        # Get the currently active points and their indices (into the original points).
        curr_active_point_indices = self.get_current_active_point_indices()
        if len(curr_active_point_indices) == 0:
            # There are no active points so nothing to do.
            return
        curr_active_points = [
            self._all_current_points[point_index]
            for point_index in curr_active_point_indices
        ]

        # Convert points to lat/lon.
        curr_points_lat = np.empty(len(curr_active_points))
        curr_points_lon = np.empty(len(curr_active_points))
        for index, point in enumerate(curr_active_points):
            point_lat, point_lon = point.to_lat_lon()
            curr_points_lat[index] = point_lat
            curr_points_lon[index] = point_lon

        # Read the continent mask at the current time.
        continent_mask_filepath = self._continent_mask_filepath_format.format(
            self.get_current_time()
        )
        gridZ, gridX, gridY = read_netcdf_grid(
            continent_mask_filepath, return_grids=True, realign=True
        )
        ni, nj = gridZ.shape
        xmin = np.nanmin(gridX)
        xmax = np.nanmax(gridX)
        ymin = np.nanmin(gridY)
        ymax = np.nanmax(gridY)

        # Sample continent mask grid, which is one over continents and zero over oceans.
        points_i = (ni - 1) * ((curr_points_lat - ymin) / (ymax - ymin))
        points_j = (nj - 1) * ((curr_points_lon - xmin) / (xmax - xmin))
        points_i_uint = np.rint(points_i).astype(np.uint)
        points_j_uint = np.rint(points_j).astype(np.uint)
        try:
            mask_values = gridZ[points_i_uint, points_j_uint]
        except IndexError:
            points_i = np.clip(np.rint(points_i), 0, ni - 1).astype(np.int_)
            points_j = np.clip(np.rint(points_j), 0, nj - 1).astype(np.int_)
            mask_values = gridZ[points_i, points_j]

        # Deactivate any points that sampled inside the continent mask.
        self._point_is_currently_active[
            curr_active_point_indices[np.where(mask_values >= 0.5)[0]]
        ] = False

    class _NextTimePlacement(object):
        """Decides which plates can't be trusted to place things at the next time, and extrapolates what they would move.

        A plate's rotation at the next time is not trusted if:

        1. the rotation model has no rotation for the plate at the next time (pyGPlates then uses the identity rotation, ie,
           places it at its present-day position), or
        2. the plate has ended (it has a rigid topology at the current time but none at the next time, so nobody need have
           checked its rotations beyond that), *and* its rotation over the step is implausible: it moves the plate more than
           ``IMPLAUSIBLE_MOTION_RATIO`` times as far as over the previous step, and faster than
           ``IMPLAUSIBLE_MOTION_KMS_PER_MYR``.

        In some models such a rotation jumps thousands of kms in one step (eg, the Paleotethys plate at 275 Ma in Merdith2021
        and Zahirovic2022), throwing the plate's points, and its boundary sections, across other plates. Having a rotation
        doesn't make it a sensible one, so this can't be left to the first test.

        But the rotations of most ended plates carry on sensibly (eg, those of a plate that merges into another then follow
        it), so a plate having ended is not enough on its own. Nor is a topology *feature* ending: models routinely split a
        persistent plate into a series of short-lived features. And the jumps of a plate that carries on (up to a few hundred
        kms per Myr, at times where many plates change motion at once) are the rotation model's own motion, which moves a
        plate's points and its boundary sections together.

        Anything that an untrusted plate moves is instead extrapolated: it continues its motion over the previous time step
        (from the previous time to the current time) for one more step. So a plate with no rotation at either of those times
        is left to pyGPlates, since it has no motion to continue.
        """

        IMPLAUSIBLE_MOTION_RATIO = 3.0
        IMPLAUSIBLE_MOTION_KMS_PER_MYR = 150.0

        def __init__(
            self,
            plate_reconstruction,
            curr_topological_snapshot,
            previous_time,
            current_time,
            next_time,
        ):
            self.rotation_model = plate_reconstruction.rotation_model
            self.anchor_plate_id = self.rotation_model.get_default_anchor_plate_id()
            self.previous_time = previous_time
            self.current_time = current_time
            self.next_time = next_time

            # The boundaries of the plates that have rigid topologies at the current time, and the plates that have them at
            # the next time.
            #
            # Note: The next step resolves the topologies at this next time anyway (as its current time),
            #       and PlateReconstruction keeps the last snapshot it resolved, so this costs one extra resolve in a whole
            #       reconstruction (at its end time).
            self._curr_rigid_plate_boundaries = self._get_rigid_plate_boundaries(
                curr_topological_snapshot
            )
            self._next_rigid_plate_ids = set(
                self._get_rigid_plate_boundaries(
                    plate_reconstruction.topological_snapshot(
                        next_time, include_topological_slab_boundaries=False
                    )
                )
            )

            # Cache of whether each plate (that has been asked about) is untrusted at the next time.
            self._is_plate_untrusted = {}

        @staticmethod
        def _get_rigid_plate_boundaries(topological_snapshot):
            """The resolved boundaries of each rigid plate (by plate ID).

            Deforming networks are left out. A network's plate ID moves nothing (neither its boundary sections nor the points
            inside it), so it needn't name a plate, and could make a plate that has ended look as if it carries on.
            """
            rigid_plate_boundaries = {}
            for resolved_topology in topological_snapshot.get_resolved_topologies(
                pygplates.ResolveTopologyType.boundary  # type: ignore
            ):
                plate_id = resolved_topology.get_feature().get_reconstruction_plate_id(
                    None
                )
                if plate_id is not None:
                    rigid_plate_boundaries.setdefault(plate_id, []).append(
                        resolved_topology.get_resolved_boundary()
                    )
            return rigid_plate_boundaries

        def is_plate_untrusted(self, plate_id):
            """Whether the rotation of the plate at the next time can't be trusted (see the class docstring).

            If so, what the plate moves is extrapolated. So this is False for a plate with no motion over the previous step:
            not because its rotation is known to be good, but because there's no motion to continue in its place.
            """
            is_untrusted = self._is_plate_untrusted.get(plate_id)
            if is_untrusted is None:
                has_ended = (
                    plate_id in self._curr_rigid_plate_boundaries
                    and plate_id not in self._next_rigid_plate_ids
                )
                is_untrusted = self._has_previous_motion(plate_id) and (
                    not self._has_rotation(plate_id, self.next_time)
                    or (has_ended and self._is_motion_implausible(plate_id))
                )
                self._is_plate_untrusted[plate_id] = is_untrusted
            return is_untrusted

        def _has_rotation(self, plate_id, time):
            """Whether the rotation model has a rotation for the plate at the time."""
            return (
                self.rotation_model.get_rotation(
                    time, plate_id, use_identity_for_missing_plate_ids=False
                )
                is not None
            )

        def _has_previous_motion(self, plate_id):
            """Whether the plate has a motion over the previous step (to continue, or to compare with)."""
            return self._has_rotation(plate_id, self.previous_time) and self._has_rotation(
                plate_id, self.current_time
            )

        def _is_motion_implausible(self, plate_id):
            """Whether the plate's rotation over this step moves its boundary implausibly far, given the previous step."""
            points = [
                point
                for boundary in self._curr_rigid_plate_boundaries[plate_id]
                for point in boundary.get_exterior_ring_points()
            ]

            def mean_displacement_in_kms(time):
                # From the current time to 'time' (the distance is the same in the other direction).
                rotation = self.rotation_model.get_rotation(
                    time, plate_id, self.current_time
                )
                return (
                    pygplates.Earth.mean_radius_in_kms  # type: ignore
                    * sum(
                        pygplates.GeometryOnSphere.distance(point, rotation * point)  # type: ignore
                        for point in points
                    )
                    / len(points)
                )

            next_displacement = mean_displacement_in_kms(self.next_time)
            return (
                next_displacement
                > self.IMPLAUSIBLE_MOTION_KMS_PER_MYR
                * abs(self.next_time - self.current_time)
                and next_displacement
                > self.IMPLAUSIBLE_MOTION_RATIO
                * mean_displacement_in_kms(self.previous_time)
            )

        @staticmethod
        def get_feature_plate_ids(feature):
            """The plates that move a (topological section) feature, according to its reconstruction method.

            A feature reconstructed by half-stage rotation (eg, a mid-ocean ridge) moves with both its left and right plates.
            Note: This goes by the reconstruction method, not the feature type (a mid-ocean ridge can be reconstructed by
            plate ID, and features of other types can be reconstructed by half-stage rotation).
            """
            reconstruction_method = feature.get_enumeration(
                pygplates.PropertyName.gpml_reconstruction_method, "ByPlateId"  # type: ignore
            )
            if reconstruction_method.startswith("HalfStageRotation"):
                plate_ids = (feature.get_left_plate(None), feature.get_right_plate(None))
            else:
                plate_ids = (feature.get_reconstruction_plate_id(None),)
            return [plate_id for plate_id in plate_ids if plate_id is not None]

        def is_feature_untrusted(self, feature):
            """Whether any plate that moves the (topological section) feature is untrusted at the next time.

            If so, the feature is extrapolated, which needs a previous motion for *all* the plates that move it.
            """
            plate_ids = self.get_feature_plate_ids(feature)
            return any(
                self.is_plate_untrusted(plate_id) for plate_id in plate_ids
            ) and all(self._has_previous_motion(plate_id) for plate_id in plate_ids)

        def is_topology_boundary_untrusted(self, resolved_topology):
            """Whether the plate of any boundary section of the resolved topology is untrusted at the next time."""
            for boundary_sub_segment in resolved_topology.get_boundary_sub_segments():
                # A topological *line* section is moved by the features of its own sub-segments.
                line_sub_segments = boundary_sub_segment.get_sub_segments()
                if line_sub_segments:
                    if any(
                        self.is_feature_untrusted(line_sub_segment.get_feature())
                        for line_sub_segment in line_sub_segments
                    ):
                        return True
                elif self.is_feature_untrusted(boundary_sub_segment.get_feature()):
                    return True
            return False

        def get_rigid_plate_extrapolation_rotation(self, plate_id):
            """The plate's stage rotation over the previous step (previous time to current time), to apply once more."""
            return self.rotation_model.get_rotation(
                self.current_time, plate_id, self.previous_time
            )

        @staticmethod
        def extrapolate_geometry(previous_geometry, current_geometry):
            """Continue a geometry's motion, from the previous to the current time, for one more step."""
            previous_points = previous_geometry.get_points()
            current_points = current_geometry.get_points()
            # The geometry moves rigidly (however it's reconstructed), so two of its points give its rotation.
            #
            # Use its first point, and the one whose distance from that is nearest 90 degrees. A point close to the first
            # one, or to its antipode, says little about the rotation around the first one.
            def distance_from_first_point_or_its_antipode(index):
                distance = pygplates.GeometryOnSphere.distance(  # type: ignore
                    current_points[0], current_points[index]
                )
                return min(distance, math.pi - distance)

            other_index = max(
                range(len(current_points)),
                key=distance_from_first_point_or_its_antipode,
            )
            # Note: If the two points coincide (a single point, or a geometry only a few metres long) then this is the
            #       rotation along the great circle from the previous to the current position.
            rotation = pygplates.FiniteRotation.create_segment_rotation(  # type: ignore
                previous_points[0],
                previous_points[other_index],
                current_points[0],
                current_points[other_index],
            )
            return rotation * current_geometry

        def _reconstruct_geometry(self, feature, geometry_property_name, time):
            """Reconstruct the feature's first geometry with the property name to the time (even outside its valid time)."""
            if not feature.is_valid_at_time(time):
                feature = feature.clone()
                feature.set_valid_time(
                    pygplates.GeoTimeInstant.create_distant_past(),  # type: ignore
                    pygplates.GeoTimeInstant.create_distant_future(),  # type: ignore
                )
            for reconstructed_geometry in pygplates.ReconstructSnapshot(  # type: ignore
                feature, self.rotation_model, time
            ).get_reconstructed_geometries(same_order_as_reconstructable_features=True):
                if reconstructed_geometry.get_property().get_name() == geometry_property_name:
                    return reconstructed_geometry.get_reconstructed_geometry()
            raise RuntimeError(
                "Unable to reconstruct the geometry '{}' of a topological section.".format(
                    geometry_property_name.to_qualified_string()
                )
            )

        def extrapolate_feature_geometry(self, feature, geometry_property_name):
            """The feature's geometry (first one with the property name) extrapolated to the next time."""
            return self.extrapolate_geometry(
                self._reconstruct_geometry(feature, geometry_property_name, self.previous_time),
                self._reconstruct_geometry(feature, geometry_property_name, self.current_time),
            )

        def _reconstruct_single_geometry(self, feature, time):
            """Reconstruct a feature holding a single geometry to the time (even outside its valid time)."""
            if not feature.is_valid_at_time(time):
                feature = feature.clone()
                feature.set_valid_time(
                    pygplates.GeoTimeInstant.create_distant_past(),  # type: ignore
                    pygplates.GeoTimeInstant.create_distant_future(),  # type: ignore
                )
            reconstructed_geometries = pygplates.ReconstructSnapshot(  # type: ignore
                feature, self.rotation_model, time
            ).get_reconstructed_geometries()
            if len(reconstructed_geometries) != 1:
                raise RuntimeError("Expected a single reconstructed geometry.")
            return reconstructed_geometries[0].get_reconstructed_geometry()

        def get_next_points_of_present_day_feature(self, feature):
            """The points, at the next time, of a feature holding a single geometry (at present day).

            Extrapolated if a plate moving it is untrusted at the next time, otherwise reconstructed to the next time.
            """
            if self.is_feature_untrusted(feature):
                next_geometry = self.extrapolate_geometry(
                    self._reconstruct_single_geometry(feature, self.previous_time),
                    self._reconstruct_single_geometry(feature, self.current_time),
                )
            else:
                next_geometry = self._reconstruct_single_geometry(feature, self.next_time)
            if isinstance(next_geometry, pygplates.PointOnSphere):  # type: ignore
                return [next_geometry]
            if isinstance(next_geometry, pygplates.PolygonOnSphere):  # type: ignore
                return list(next_geometry.get_exterior_ring_points())
            return list(next_geometry.get_points())

        def create_pinned_feature(self, feature, geometry_property_name, geometry):
            """A copy of the feature holding the geometry where it is (at the next time), pinned to the anchor plate.

            Reconstructed by the anchor plate (by plate ID, whatever the feature's own reconstruction method), the geometry
            stays where it is at any time. That's all the next topologies need of it: they are only used for their boundary
            polygons (no velocities are calculated from them), so its motion doesn't matter.
            """
            pinned_feature = feature.clone()
            # Reconstruct it by plate ID. Remove the reconstruction method (rather than set it to 'ByPlateId') since many
            # feature types don't allow that property (eg, gpml:Fault, gpml:Coastline, gpml:Suture), and absent it means 'ByPlateId'.
            pinned_feature.remove(pygplates.PropertyName.gpml_reconstruction_method)  # type: ignore
            # Note: Don't verify any of these against the information model. In particular, the feature already has a geometry
            #       with this property name, but files can hold property names that the feature type doesn't list.
            pinned_feature.set_reconstruction_plate_id(
                self.anchor_plate_id,
                verify_information_model=pygplates.VerifyInformationModel.no,  # type: ignore
            )
            pinned_feature.set_valid_time(
                pygplates.GeoTimeInstant.create_distant_past(),  # type: ignore
                pygplates.GeoTimeInstant.create_distant_future(),  # type: ignore
                verify_information_model=pygplates.VerifyInformationModel.no,  # type: ignore
            )
            pinned_feature.set_geometry(
                geometry,
                geometry_property_name,
                verify_information_model=pygplates.VerifyInformationModel.no,  # type: ignore
            )
            return pinned_feature

    class _NextTopologicalFeatures(object):
        """The *next* topology boundary features and their topological section features.

        These are essentially the same as the *current* topology features (and their topological section features) but
        with their valid time periods modified (if needed) to include the *next* time.
        """

        def __init__(self, next_time, next_time_placement):

            self.next_time = next_time
            # Decides which section features can't be placed at the next time by their plates (and extrapolates them).
            self._next_time_placement = next_time_placement
            # All topology *boundary* features and their referenced topological *section* features ready to be resolved at the next time.
            #
            # Note: Topological *section* features can include topological lines.
            self.next_topological_boundary_features = []
            self.next_topological_section_features = []

            # Map of each current topological section feature to its corresponding *next* topological section feature.
            self._map_curr_to_next_topological_section_feature = {}

        def add_current_topology(self, curr_resolved_topology):

            # Iterate over the boundary sub-segments of the current resolved topology and create a new topological
            # section feature for each one (if its topological section feature hasn't been encountered yet).
            next_boundary_section_property_values = []
            for (
                curr_boundary_sub_segment
            ) in curr_resolved_topology.get_boundary_sub_segments():  # type: ignore

                curr_boundary_section_feature = curr_boundary_sub_segment.get_feature()
                # If the current boundary section feature hasn't been encountered yet then create an associated
                # *next* boundary section feature that is either the same as the current boundary section feature
                # (if it's still valid at the *next* time) or a clone of the current boundary section feature with
                # the valid time range modified to be valid at the *next* time.
                if (
                    curr_boundary_section_feature
                    not in self._map_curr_to_next_topological_section_feature
                ):
                    curr_boundary_section_recon_geom = (
                        curr_boundary_sub_segment.get_topological_section()
                    )
                    # Boundary section is either a ReconstructedFeatureGeometry or a ResolvedTopologicalLine.
                    #
                    # If it's a ResolvedTopologicalLine then we need to iterate through its sub-segments and create a
                    # new line section for each one, and finally create a new topological line feature from them.
                    if isinstance(
                        curr_boundary_section_recon_geom, pygplates.ResolvedTopologicalLine  # type: ignore
                    ):

                        # Iterate over the sub-segments of the current resolved topological line and create a new line
                        # section feature for each one (if its topological section feature hasn't been encountered yet).
                        next_line_section_property_values = []
                        for (
                            curr_line_sub_segment
                        ) in curr_boundary_section_recon_geom.get_line_sub_segments():  # type: ignore
                            curr_line_section_feature = (
                                curr_line_sub_segment.get_feature()
                            )
                            # If the current line section feature hasn't been encountered yet then create an associated
                            # *next* line section feature that is either the same as the current line section feature
                            # (if it's still valid at the *next* time) or a clone of the current line section feature with
                            # the valid time range modified to be valid at the *next* time.
                            if (
                                curr_line_section_feature
                                not in self._map_curr_to_next_topological_section_feature
                            ):
                                # Line section must be a ReconstructedFeatureGeometry (ie, can't be ResolvedTopologicalLine)
                                # since a topological line cannot have sections that are also topological lines.

                                # If a plate moving the feature can't be trusted at 'next_time' then use a copy of the feature
                                # holding its geometry extrapolated to 'next_time'.
                                if self._next_time_placement.is_feature_untrusted(
                                    curr_line_section_feature
                                ):
                                    curr_line_section_geometry_property_name = (
                                        curr_line_sub_segment.get_topological_section()
                                        .get_property()
                                        .get_name()
                                    )
                                    next_line_section_feature = self._next_time_placement.create_pinned_feature(
                                        curr_line_section_feature,
                                        curr_line_section_geometry_property_name,
                                        self._next_time_placement.extrapolate_feature_geometry(
                                            curr_line_section_feature,
                                            curr_line_section_geometry_property_name,
                                        ),
                                    )
                                # If feature is not valid at 'next_time' then clone the feature and set a valid time that includes 'next_time'.
                                elif not curr_line_section_feature.is_valid_at_time(
                                    self.next_time
                                ):
                                    next_line_section_feature = (
                                        curr_line_section_feature.clone()
                                    )
                                    next_line_section_feature.set_valid_time(
                                        pygplates.GeoTimeInstant.create_distant_past(), 0.0  # type: ignore
                                    )
                                else:
                                    next_line_section_feature = (
                                        curr_line_section_feature
                                    )

                                self.next_topological_section_features.append(
                                    next_line_section_feature
                                )

                                # Map the current to the next (line section feature).
                                self._map_curr_to_next_topological_section_feature[
                                    curr_line_section_feature
                                ] = next_line_section_feature

                            # Get the next line section feature associated with the current one.
                            next_line_section_feature = (
                                self._map_curr_to_next_topological_section_feature[
                                    curr_line_section_feature
                                ]
                            )

                            # The property name of the geometry referenced by the next line section.
                            next_line_section_geometry_property_name = (
                                curr_line_sub_segment.get_topological_section()
                                .get_property()
                                .get_name()
                            )
                            # Whether to reverse the geometry referenced by the next line section.
                            next_line_section_reverse_order = (
                                curr_line_sub_segment.was_geometry_reversed_in_topology()
                            )

                            # Create the *next* line section associated with the current one.
                            #
                            # Note: Use the *first* geometry with the property name. The feature is referenced by the
                            #       current topology, which resolves using the first one found (a topological section
                            #       can't say which of several same-named geometries it means).
                            next_line_section_property_value = pygplates.GpmlTopologicalSection.create(  # type: ignore
                                next_line_section_feature,
                                geometry_property_name=next_line_section_geometry_property_name,
                                reverse_order=next_line_section_reverse_order,
                                topological_geometry_type=pygplates.GpmlTopologicalLine,  # type: ignore
                                property_return=pygplates.PropertyReturn.first,  # type: ignore
                            )
                            if not next_line_section_property_value:
                                raise RuntimeError(
                                    "Unable to create topological section for a topological line."
                                )
                            next_line_section_property_values.append(
                                next_line_section_property_value
                            )

                        # Create a topological line feature that enables the current topological line
                        # to be resolved to the *next* time step.
                        #
                        # Note: 'valid_time' argument is not specified which means valid for all time.
                        #       This works for us since we only need it to be valid at the *next* time step.
                        next_line_feature = pygplates.Feature(  # type: ignore
                            pygplates.FeatureType.gpml_unclassified_feature  # type: ignore
                        )
                        next_line_feature.set_topological_geometry(
                            pygplates.GpmlTopologicalLine(  # type: ignore
                                next_line_section_property_values
                            ),
                            # Use the same geometry property name as the current boundary sub-segment so
                            # that it can be found by the topological polygon(s) that will reference it...
                            curr_boundary_sub_segment.get_topological_section()
                            .get_property()
                            .get_name(),
                        )

                        next_boundary_section_feature = next_line_feature

                    else:  # boundary section is a ReconstructedFeatureGeometry ...

                        # If a plate moving the feature can't be trusted at 'next_time' then use a copy of the feature
                        # holding its geometry extrapolated to 'next_time'.
                        if self._next_time_placement.is_feature_untrusted(
                            curr_boundary_section_feature
                        ):
                            curr_boundary_section_geometry_property_name = (
                                curr_boundary_sub_segment.get_topological_section()
                                .get_property()
                                .get_name()
                            )
                            next_boundary_section_feature = self._next_time_placement.create_pinned_feature(
                                curr_boundary_section_feature,
                                curr_boundary_section_geometry_property_name,
                                self._next_time_placement.extrapolate_feature_geometry(
                                    curr_boundary_section_feature,
                                    curr_boundary_section_geometry_property_name,
                                ),
                            )
                        # If feature is not valid at 'next_time' then clone the feature and set a valid time that includes 'next_time'.
                        elif not curr_boundary_section_feature.is_valid_at_time(
                            self.next_time
                        ):
                            next_boundary_section_feature = (
                                curr_boundary_section_feature.clone()
                            )
                            next_boundary_section_feature.set_valid_time(
                                pygplates.GeoTimeInstant.create_distant_past(), 0.0  # type: ignore
                            )
                        else:
                            next_boundary_section_feature = (
                                curr_boundary_section_feature
                            )

                    self.next_topological_section_features.append(
                        next_boundary_section_feature
                    )

                    # Map the current to the next (boundary section feature).
                    self._map_curr_to_next_topological_section_feature[
                        curr_boundary_section_feature
                    ] = next_boundary_section_feature

                # Get the next boundary section feature associated with the current one.
                next_boundary_section_feature = (
                    self._map_curr_to_next_topological_section_feature[
                        curr_boundary_section_feature
                    ]
                )

                # The property name of the geometry referenced by the next boundary section.
                next_boundary_section_geometry_property_name = (
                    curr_boundary_sub_segment.get_topological_section()
                    .get_property()
                    .get_name()
                )
                # Whether to reverse the geometry referenced by the next boundary section.
                next_boundary_section_reverse_order = (
                    curr_boundary_sub_segment.was_geometry_reversed_in_topology()
                )

                # Create the *next* boundary section associated with the current one.
                #
                # Note: Use the *first* geometry with the property name (see the line section above).
                next_boundary_section_property_value = pygplates.GpmlTopologicalSection.create(  # type: ignore
                    next_boundary_section_feature,
                    geometry_property_name=next_boundary_section_geometry_property_name,
                    reverse_order=next_boundary_section_reverse_order,
                    topological_geometry_type=pygplates.GpmlTopologicalPolygon,  # type: ignore
                    property_return=pygplates.PropertyReturn.first,  # type: ignore
                )
                if not next_boundary_section_property_value:
                    raise RuntimeError(
                        "Unable to create topological section for a topological polygon."
                    )
                next_boundary_section_property_values.append(
                    next_boundary_section_property_value
                )

            # Create a topological boundary feature that enables the current topological boundary
            # to be resolved to the *next* time step.
            #
            # Note: If the current topology is a deforming network we still create a topological closed plate boundary
            #       (which is normally used for rigid plates) because we only need to detect if a seed point
            #       reconstructed to the next time step is contained within the network's *boundary*.
            #
            # Note: 'valid_time' argument is not specified which means valid for all time.
            #       This works for us since we only need it to be valid at the *next* time step.
            next_boundary_feature = pygplates.Feature.create_topological_feature(  # type: ignore
                pygplates.FeatureType.gpml_topological_closed_plate_boundary,  # type: ignore
                pygplates.GpmlTopologicalPolygon(  # type: ignore
                    next_boundary_section_property_values
                ),
            )
            self.next_topological_boundary_features.append(next_boundary_feature)

            return next_boundary_feature

    class _NextTopologicalBoundary(object):
        """The next resolved topology boundary.

        If the next resolved topology is NOT consistent with the current resolved topology then we need to replace
        replace any inconsistent boundary sub-segments of the next resolved topology with the equivalent ones in the
        current resolved topology (but moved to the next time). For each inconsistent boundary sub-segment, this involves
        taking the boundary sub-segment of the *current* resolved topology and moving it to the *next* time, and using that
        (instead of the boundary sub-segment of the *next* resolved topology). This is not as ideal as actually resolving the
        all the *unclipped* boundary sections of the current topology at the *next* time, which would produce a more accurate
        plate boundary for the next resolved topology. But the inconsistency forces us to take an alternative approach.
        However this case shouldn't happen very often.

        The next resolved topology is not consistent with the current resolved topology if its boundary sections don't have
        the same number of intersections with neighbouring sections. For example, a boundary section of the current resolved topology
        intersects its neighbour once (as expected) but the same boundary section of the next resolved topology (which is really
        just the same topology resolved to the next time) intersects the same neighbour twice. In this case, the next resolved topology
        would likely have an unexpectedly different plate boundary shape than the current resolved topology, which might deactivate
        a bunch of points that it shouldn't. This happens because pyGPlates only considers the first intersection (if there are two or more).
        Usually the topological model is built such that each neighbouring section only intersects once. However, when you resolve
        that same topology at a different time (even if it's just 1 Myr different) then the intersections may not be what the
        model builder intended (especially if the current topology's time period does not include the *next* time).
        """

        # Distance from a polyline-polyline intersection such that if we clipped that much distance off the polylines
        # around that intersection then the clipped polylines are unlikely to intersect (unless they're almost parallel).
        #
        # We are a little conversative on this (ie, a little big) to ensure we don't get too close.
        INTERSECTION_THRESHOLD_RADIANS = 1e-4  # approx 600 metres

        # Maximum number of intersections to test between two intersecting polylines.
        #
        # If two polylines reach the max number of intersections then we've likely detected a partial overlap
        # between the two polylines (where a segment from each polyline are on top of each other and
        # hence essentially have an infinite number of intersections).
        MAX_NUM_INTERSECTIONS = 5

        def __init__(
            self,
            curr_resolved_topology,
            next_resolved_topology,
            rotation_model,
            next_time_placement,
        ):

            self.next_time_placement = next_time_placement
            self.curr_resolved_topology = curr_resolved_topology
            self.next_resolved_topology = next_resolved_topology

            self.curr_boundary_sub_segments = (
                curr_resolved_topology.get_boundary_sub_segments()
            )
            self.next_boundary_sub_segments = (
                next_resolved_topology.get_boundary_sub_segments()
            )

            if len(self.curr_boundary_sub_segments) != len(
                self.next_boundary_sub_segments
            ):
                raise RuntimeError(
                    "Expected current and next topologies have the same number of boundary sub-segments."
                )
            self.num_boundary_sub_segments = len(self.curr_boundary_sub_segments)

            self.curr_time = curr_resolved_topology.get_reconstruction_time()
            self.next_time = next_resolved_topology.get_reconstruction_time()
            self.rotation_model = rotation_model

        def get_next_resolved_topology_boundary(self):

            # If the current and next resolved topologies are consistent then
            # just return the resolved boundary of the next resolved topology.
            inconsistent_boundary_sub_segment_indices = (
                self._get_inconsistent_boundary_sub_segments()
            )
            if not inconsistent_boundary_sub_segment_indices:
                return self.next_resolved_topology.get_resolved_boundary()

            # Instead of returning the boundary of the next resolved topology, replace any inconsistent boundary sub-segments
            # of the next resolved topology with the equivalent ones in the current resolved topology (but moved to the next time).
            return self._get_next_boundary_from_consistent_boundary_sub_segments(
                inconsistent_boundary_sub_segment_indices
            )

        def _get_next_boundary_from_consistent_boundary_sub_segments(
            self, inconsistent_boundary_sub_segment_indices
        ):

            #
            # Instead of the resolved boundary of the *next* resolved topology we'll replace the inconsistent boundary sub-segments
            # of the *next* resolved topology with the equivalent ones in the *current* resolved topology (but moved to the next time).
            #

            # Iterate over the next boundary sub-segments and join them to form a polygon boundary.
            next_boundary_polygon_points = []
            for boundary_sub_segment_index in range(self.num_boundary_sub_segments):

                # If the boundary sub-segment is consistent (ie, not inconsistent) then just add the
                # (potentially reversed) points of the boundary sub-segment of the *next* resolved topology.
                if (
                    boundary_sub_segment_index
                    not in inconsistent_boundary_sub_segment_indices
                ):
                    next_boundary_sub_segment = self.next_boundary_sub_segments[
                        boundary_sub_segment_index
                    ]
                    next_boundary_polygon_points.extend(
                        reversed(
                            next_boundary_sub_segment.get_resolved_geometry_points()
                        )
                        if next_boundary_sub_segment.was_geometry_reversed_in_topology()
                        else next_boundary_sub_segment.get_resolved_geometry_points()
                    )

                    continue

                #
                # The boundary sub-segment is inconsistent.
                #
                # So take the boundary sub-segment of the *current* resolved topology and move it to the *next* time,
                # and use that (instead of the boundary sub-segment of the *next* resolved topology).
                #

                curr_boundary_sub_segment = self.curr_boundary_sub_segments[
                    boundary_sub_segment_index
                ]
                curr_boundary_sub_segment_reversal = (
                    curr_boundary_sub_segment.was_geometry_reversed_in_topology()
                )

                # See if the boundary sub-segment is from a topological *line*.
                curr_boundary_sub_sub_segments = (
                    curr_boundary_sub_segment.get_sub_segments()
                )
                if not curr_boundary_sub_sub_segments:
                    #
                    # Boundary sub-segment is NOT from a topological *line*.
                    #
                    curr_boundary_sub_segment_feature = (
                        curr_boundary_sub_segment.get_resolved_feature()
                    )

                    # The sub-segment resolved feature is already reconstructed to 'curr_time'.
                    # So we need to reverse reconstruct it to present day (before we can reconstruct it to 'next_time').
                    #
                    # Note: We don't need to clone this feature before modifying it because it was already essentially cloned
                    #       when 'ResolvedTopologicalSubSegment.get_resolved_feature()' was called.
                    pygplates.reverse_reconstruct(  # type: ignore
                        curr_boundary_sub_segment_feature,
                        self.rotation_model,
                        self.curr_time,
                    )

                    # Move it to 'next_time' (reconstructed, or extrapolated if a plate moving it can't be trusted there).
                    next_boundary_sub_segment_points = self.next_time_placement.get_next_points_of_present_day_feature(
                        curr_boundary_sub_segment_feature
                    )

                    # Add the (potentially reversed) points of the sub-segment to the next polygon boundary.
                    next_boundary_polygon_points.extend(
                        reversed(next_boundary_sub_segment_points)
                        if curr_boundary_sub_segment_reversal
                        else next_boundary_sub_segment_points
                    )

                    continue

                #
                # The boundary sub-segment IS from a topological *line*, so we need to iterate over its sub-segments.
                # This is because we need features that are *reconstructable*.
                # Topological lines are not reconstructable (because they're topologies linking reconstructable features).
                # Only the sub-segments of topological lines are reconstructable.
                #
                # Each sub-segment of the resolved topological *line* will contribute to the boundary sub-segment.
                #
                # Note: Only a sub-section of the full resolved topological *line* will contribute
                #       to the boundary of the current resolved topological boundary/network.
                #       Hence not all the sub-segments of the resolved topological *line* will contribute
                #       to the boundary of the current resolved topological boundary/network.
                #

                # Collect the sub-sub-segment features to use for the next boundary.
                #
                # Note: We need to reverse the order of sub-sub-segments if the resolved topological *line* is reversed
                #       in the current resolved boundary.
                curr_boundary_sub_sub_segment_features = [
                    sub_sub_segment.get_resolved_feature()
                    for sub_sub_segment in (
                        reversed(curr_boundary_sub_sub_segments)
                        if curr_boundary_sub_segment_reversal
                        else curr_boundary_sub_sub_segments
                    )
                ]
                # If a sub-sub-segment is reversed in the resolved topological *line* which is, in turn, reversed in the
                # current resolved boundary then the sub-sub-segment is NOT reversed in the current resolved boundary.
                curr_boundary_sub_sub_segment_reversals = [
                    curr_boundary_sub_segment_reversal
                    ^ sub_sub_segment.was_geometry_reversed_in_topology()
                    for sub_sub_segment in (
                        reversed(curr_boundary_sub_sub_segments)
                        if curr_boundary_sub_segment_reversal
                        else curr_boundary_sub_sub_segments
                    )
                ]

                # The sub-segment resolved features are already reconstructed to 'curr_time'.
                # So we need to reverse reconstruct them to present day (before we can reconstruct them to 'next_time').
                #
                # Note: We don't need to clone these features before modifying them because they were already essentially cloned
                #       when 'ResolvedTopologicalSubSegment.get_resolved_feature()' was called.
                pygplates.reverse_reconstruct(  # type: ignore
                    curr_boundary_sub_sub_segment_features,
                    self.rotation_model,
                    self.curr_time,
                )

                # Move each to 'next_time' (reconstructed, or extrapolated if a plate moving it can't be trusted there),
                # and add its (potentially reversed) points to the next polygon boundary.
                for feature_index, feature in enumerate(
                    curr_boundary_sub_sub_segment_features
                ):
                    next_boundary_sub_sub_segment_points = (
                        self.next_time_placement.get_next_points_of_present_day_feature(
                            feature
                        )
                    )
                    next_boundary_polygon_points.extend(
                        reversed(next_boundary_sub_sub_segment_points)
                        if curr_boundary_sub_sub_segment_reversals[feature_index]
                        else next_boundary_sub_sub_segment_points
                    )

            # Join the (potentially reversed) points of the boundary sub-segments and join them together into a polygon boundary.
            # Each sub-segment is either from the *current* or *next* resolved topology.
            return pygplates.PolygonOnSphere(  # type: ignore
                next_boundary_polygon_points
            )

        def _get_inconsistent_boundary_sub_segments(self):
            """Returns a set of indices of any boundary sub-segments that are inconsistent, otherwise None."""

            # If there's only 1 sub-segment then it cannot intersect with itself (but it can still be converted to a polygon).
            #
            # Note: If there's 2 sub-segments then they can intersect each other twice (to form a closed polygon).
            #       We will still process them to make sure they stay consistent (same number of intersections at current and next times).
            if self.num_boundary_sub_segments <= 1:
                return None

            inconsistent_boundary_sub_segment_indices = None

            # Compare number of neighbour intersections for the current and next boundary sub-segments.
            for boundary_sub_segment_index in range(self.num_boundary_sub_segments):
                curr_boundary_sub_segment = self.curr_boundary_sub_segments[
                    boundary_sub_segment_index
                ]
                next_boundary_sub_segment = self.next_boundary_sub_segments[
                    boundary_sub_segment_index
                ]

                prev_boundary_sub_segment_index = boundary_sub_segment_index - 1
                if prev_boundary_sub_segment_index < 0:
                    prev_boundary_sub_segment_index += self.num_boundary_sub_segments

                # Previous neighbour sub-segment (for the current and next resolved topologies).
                prev_curr_boundary_sub_segment = self.curr_boundary_sub_segments[
                    prev_boundary_sub_segment_index
                ]
                prev_next_boundary_sub_segment = self.next_boundary_sub_segments[
                    prev_boundary_sub_segment_index
                ]

                # Number of neighbour intersections of sub-segment (for the current and next resolved topologies).
                curr_num_intersections = self._get_num_intersections(
                    prev_curr_boundary_sub_segment.get_topological_section_geometry(),
                    curr_boundary_sub_segment.get_topological_section_geometry(),
                )
                next_num_intersections = self._get_num_intersections(
                    prev_next_boundary_sub_segment.get_topological_section_geometry(),
                    next_boundary_sub_segment.get_topological_section_geometry(),
                )

                # If the number of intersections differ then the current and next resolved topologies are inconsistent.
                if curr_num_intersections != next_num_intersections:
                    # We only create a set when we actually need one
                    # (most often we won't since most resolved topologies are consistent).
                    if inconsistent_boundary_sub_segment_indices is None:
                        inconsistent_boundary_sub_segment_indices = set()
                    # Add the previous and current sub-segments affected by the intersection(s).
                    inconsistent_boundary_sub_segment_indices.add(
                        prev_boundary_sub_segment_index
                    )
                    inconsistent_boundary_sub_segment_indices.add(
                        boundary_sub_segment_index
                    )

            return inconsistent_boundary_sub_segment_indices

        def _get_num_intersections(self, polyline1, polyline2, num_intersections=0):

            distance_tuple = pygplates.GeometryOnSphere.distance(  # type: ignore
                polyline1,
                polyline2,
                # We're only detecting zero distance (an intersection), so as an optimisation we
                # don't need to calculate an accurate non-zero distance (instead just return None)...
                distance_threshold_radians=self.INTERSECTION_THRESHOLD_RADIANS,
                return_closest_positions=True,
                return_closest_indices=True,
            )

            if distance_tuple is not None:
                (
                    distance,
                    polyline1_intersection,
                    polyline2_intersection,
                    polyline1_segment_index,
                    polyline2_segment_index,
                ) = distance_tuple

                if distance == 0.0:
                    # We found an intersection (between 'polyline1' and 'polyline2').
                    num_intersections += 1

                    # If we reached the max number of intersections then we've likely detected a partial overlap
                    # between the two polylines (where a segment from each polyline are on top of each other and
                    # hence essentially have an infinite number of intersections).
                    #
                    # In this case we'll just return the maximum number of intersections. This means if both the
                    # polylines overlap at both the current and next times then they'll return the same number
                    # of intersections (max) and compare equal and hence be considered consistent.
                    if num_intersections == self.MAX_NUM_INTERSECTIONS:
                        return num_intersections

                    # Split 'polyline1' into two polylines at its intersection point.
                    polyline1a = self._pre_split_polyline(
                        polyline1, polyline1_segment_index, polyline1_intersection
                    )
                    polyline1b = self._post_split_polyline(
                        polyline1, polyline1_segment_index, polyline1_intersection
                    )

                    # Split 'polyline2' into two polylines at its intersection point.
                    polyline2a = self._pre_split_polyline(
                        polyline2, polyline2_segment_index, polyline2_intersection
                    )
                    polyline2b = self._post_split_polyline(
                        polyline2, polyline2_segment_index, polyline2_intersection
                    )

                    # Test for intersections among the four combinations of split polylines.
                    #
                    # Note: It's possible there may be less than four split polylines if
                    #       either (or both) polylines were intersected at one of their end points.
                    if polyline1a:
                        if polyline2a:
                            num_intersections = self._get_num_intersections(
                                polyline1a, polyline2a, num_intersections
                            )
                            if num_intersections == self.MAX_NUM_INTERSECTIONS:
                                return num_intersections
                        if polyline2b:
                            num_intersections = self._get_num_intersections(
                                polyline1a, polyline2b, num_intersections
                            )
                            if num_intersections == self.MAX_NUM_INTERSECTIONS:
                                return num_intersections
                    if polyline1b:
                        if polyline2a:
                            num_intersections = self._get_num_intersections(
                                polyline1b, polyline2a, num_intersections
                            )
                            if num_intersections == self.MAX_NUM_INTERSECTIONS:
                                return num_intersections
                        if polyline2b:
                            num_intersections = self._get_num_intersections(
                                polyline1b, polyline2b, num_intersections
                            )
                            if num_intersections == self.MAX_NUM_INTERSECTIONS:
                                return num_intersections

            return num_intersections

        def _pre_split_polyline(
            self, polyline, polyline_segment_index, polyline_intersection
        ):
            # Get the points *before* the intersection (including the intersection).
            # This will have at least two points (needed for creating a polyline).
            pre_split_points = list(polyline[: polyline_segment_index + 1])
            pre_split_points.append(polyline_intersection)

            # Remove any zero length segments next to the intersected end of the polyline.
            # Because we've already detected the intersection and don't want it detected in subsequent intersection tests.
            while True:
                pre_split_last_segment = pygplates.GreatCircleArc(  # type: ignore
                    pre_split_points[-2],
                    pre_split_points[-1],
                )
                if not pre_split_last_segment.is_zero_length():
                    break

                # Remove the last segment (by removing last point).
                del pre_split_points[-1]
                if len(pre_split_points) < 2:
                    # All segments before the intersection are zero length.
                    # So there's no pre-split polyline.
                    return None

            # We've encountered a non-zero length segment. Let's shorten it such that it will no longer intersect the intersection point.
            # Because we've already detected the intersection and don't want it detected in subsequent intersection tests.
            if (
                self.INTERSECTION_THRESHOLD_RADIANS
                < pre_split_last_segment.get_arc_length()
            ):
                # Last segment is *longer* than the intersection threshold, so shorten it by that amount.
                # Replace last point with rotated point.
                pre_split_points[-1] = (
                    pygplates.FiniteRotation(  # type: ignore
                        pre_split_last_segment.get_rotation_axis(),
                        -self.INTERSECTION_THRESHOLD_RADIANS,  # negative rotates away from segment *end* point
                    )
                    * pre_split_points[-1]
                )
            else:
                # Last segment is *shorter* than the intersection threshold. But we know it's not a zero length segment,
                # so it should be far enough away from the intersection point. So just remove the segment (by removing last point).
                del pre_split_points[-1]
                if len(pre_split_points) < 2:
                    # There are no segments before the intersection.
                    # So there's no pre-split polyline.
                    return None

            return pygplates.PolylineOnSphere(pre_split_points)  # type: ignore

        def _post_split_polyline(
            self, polyline, polyline_segment_index, polyline_intersection
        ):
            # Get the points *after* the intersection (including the intersection).
            # This will have at least two points (needed for creating a polyline).
            post_split_points = [polyline_intersection]
            post_split_points.extend(polyline[polyline_segment_index + 1 :])

            # Remove any zero length segments next to the intersected start of the polyline.
            # Because we've already detected the intersection and don't want it detected in subsequent intersection tests.
            while True:
                post_split_first_segment = pygplates.GreatCircleArc(  # type: ignore
                    post_split_points[0],
                    post_split_points[1],
                )
                if not post_split_first_segment.is_zero_length():
                    break

                # Remove the first segment (by removing first point).
                del post_split_points[0]
                if len(post_split_points) < 2:
                    # All segments after the intersection are zero length.
                    # So there's no post-split polyline.
                    return None

            # We've encountered a non-zero length segment. Let's shorten it such that it will no longer intersect the intersection point.
            # Because we've already detected the intersection and don't want it detected in subsequent intersection tests.
            if (
                self.INTERSECTION_THRESHOLD_RADIANS
                < post_split_first_segment.get_arc_length()
            ):
                # First segment is *longer* than the intersection threshold, so shorten it by that amount.
                # Replace first point with rotated point.
                post_split_points[0] = (
                    pygplates.FiniteRotation(  # type: ignore
                        post_split_first_segment.get_rotation_axis(),
                        self.INTERSECTION_THRESHOLD_RADIANS,
                    )
                    * post_split_points[0]
                )
            else:
                # First segment is *shorter* than the intersection threshold. But we know it's not a zero length segment,
                # so it should be far enough away from the intersection point. So just remove the segment (by removing first point).
                del post_split_points[0]
                if len(post_split_points) < 2:
                    # There are no segments after the intersection.
                    # So there's no post-split polyline.
                    return None

            return pygplates.PolylineOnSphere(post_split_points)  # type: ignore


def reconstruct_points_by_topologies(
    plate_reconstruction,
    reconstruction_begin_time,
    reconstruction_end_time,
    reconstruction_time_interval,
    points,
    *,
    point_begin_times=None,
    point_end_times=None,
    continent_mask_filepath_format=None,
):
    """Reconstruct points using topologies."""

    topology_reconstruction = ReconstructByTopologies(
        plate_reconstruction,
        reconstruction_begin_time,
        reconstruction_end_time,
        reconstruction_time_interval,
        points,
        point_begin_times=point_begin_times,
        point_end_times=point_end_times,
        continent_mask_filepath_format=continent_mask_filepath_format,
    )

    return topology_reconstruction.reconstruct()

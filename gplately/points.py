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
import copy as _copy
import logging
from typing import Union

import numpy as np
import pygplates
from pygplates import (
    RotationModel as _RotationModel,
    Feature as _Feature,
    FeatureCollection as _FeatureCollection,
    PointOnSphere as _PointOnSphere,
    MultiPointOnSphere as _MultiPointOnSphere,
    VelocityDeltaTimeType as _VelocityDeltaTimeType,
    VelocityUnits as _VelocityUnits,
    Earth as _Earth,
)

from . import tools as _tools

logger = logging.getLogger("gplately")


class Points(object):
    """Reconstruct and work with geological point data.

    The locations and plate velocities of point data can be calculated at a specific geological time.
    The :py:class:`Points` class depends on the :py:class:`PlateReconstruction` class,
    as it provides essential components for reconstructing plate motions.
    Specifically, it uses the :py:attr:`PlateReconstruction.rotation_model` to compute point rotations through time,
    and the :py:attr:`PlateReconstruction.static_polygons` to assign points to their respective tectonic plates.
    """

    def __init__(
        self,
        plate_reconstruction,
        lons,
        lats,
        time: Union[float, np.ndarray] = 0,
        plate_id=None,
        age: Union[float, np.ndarray, None] = np.inf,
        *,
        anchor_plate_id=None,
        remove_unreconstructable_points=False,
    ):
        """
        Parameters
        ----------
        plate_reconstruction : PlateReconstruction
            Object to provide the following essential components for reconstructing points.

            * :py:attr:`PlateReconstruction.rotation_model`
            * :py:attr:`PlateReconstruction.topology_featues`
            * :py:attr:`PlateReconstruction.static_polygons`

        lons : float or 1D array
            Longitudes of the initial points at the initial ``time``.

        lats : float or 1D array
            Latitudes of the initial points at the initial ``time``.

        time : float or 1D array, default=0
            The initial time (Ma) of the points.
            The ``lons`` and ``lats`` are the initial coordinates of the points at this time.
            By default, it is set to the present day (0 Ma).

            If a single float then all points share the same initial time.
            If a 1D array then each element specifies the initial time of the corresponding point,
            and the length must match the number of points. This allows points to be defined
            at different initial times, which is useful for spatio-temporal datasets where
            palaeo-coordinates are known at different geological times.

        plate_id : int or 1D array or None, default=None
            Plate ID(s) of a particular tectonic plate on which point data lies, if known.
            If it is a single integer then all points will have the same plate ID. If it is a 1D array then length must match the number of points.
            If ``None`` then plate IDs are determined using the :py:attr:`PlateReconstruction.static_polygons`.
            By default, the plate IDs are determined using the static polygons.

        age : float or 1D array or None, default=numpy.inf
            Age(s) at which each point appears, if known.
            If it is a single float then all points will have the same age.
            If it is a 1D array then length must match the number of points.
            If ``None`` then ages are determined using the :py:attr:`PlateReconstruction.static_polygons`.
            For points on oceanic crust this is when they were created at a mid-ocean ridge.
            By default, all points exist for all time (ie, time of appearance is infinity). This default is for backward
            compatibility, but you'll typically only want this if all your points are on **continental** crust (not *oceanic*).

        anchor_plate_id : int, optional
            Anchor plate ID that the specified ``lons`` and ``lats`` are relative to.
            Defaults to the current anchor plate ID of ``plate_reconstruction`` (its ``anchor_plate_id`` attribute).

        remove_unreconstructable_points : bool or list, default=False
            Whether to remove points that cannot be reconstructed.
            By default, all unreconstructable points are retained.
            A point cannot be reconstructed if it cannot be assigned a plate ID, or cannot be assigned an age, because it did not
            intersect any reconstructed static polygons (note that this can only happen when ``plate_id`` and/or ``age`` is None).
            Also, a point cannot be reconstructed if point ages were **explicitly** provided (ie, ``age`` was **not** None) and
            a point's age was less than (younger than) its ``time``, meaning it did not exist as far back as ``time``.
            Additionally, if this variable is a :py:class:`list` then the indices (into the supplied ``lons`` and ``lats`` arguments)
            of any removed points (ie, that are unreconstructable) are appended to that list.


        .. _points-note:
        .. note::

            If ``time`` is non-zero (ie, not present day) then ``lons`` and ``lats`` are assumed to be the **reconstructed** point
            locations at ``time``. And the reconstructed positions are assumed to be relative to the anchor plate
            (which is ``plate_reconstruction.anchor_plate_id`` if ``anchor_plate_id`` is None).
            When ``time`` is a 1D array each point is treated as a snapshot at its own initial time.

            If ``plate_id`` and/or ``age`` is None then the plate ID and/or age of each point is determined by reconstructing the static polygons
            of ``plate_reconstruction`` to the point's ``time`` and reconstructing relative to the anchor plate (regardless of whether ``time`` is present day or not).
            And then, for each point, assigning the plate ID and/or time-of-appearance (begin time) of the static polygon containing the point.

            A point is considered unreconstructable if it does not exist at its ``time``. This can happen if its age was explicitly provided (ie, ``age`` is **not** None)
            but is younger than ``time``. It can also happen if the point is automatically assigned a plate ID (ie, ``plate_id`` is None) or an age (ie, ``age`` is None)
            but does not intersect any reconstructed static polygons (at ``time``). In either of these cases it is marked as unreconstructable and will not be available
            for any method outputing a reconstruction, such as :meth:`reconstruct()`, or any method depending on a reconstruction, such as :meth:`plate_velocity`.
            However, all the initial locations and their associated plate IDs and ages will still be accessible as attributes, regardless of whether all the points
            are reconstructable or not. That is, unless ``remove_unreconstructable_points`` is True (or a :py:class:`list`),
            in which case only the reconstructable points are retained.
        """
        # If anchor plate is None then use default anchor plate of 'plate_reconstruction'.
        if anchor_plate_id is None:
            anchor_plate_id = plate_reconstruction.anchor_plate_id
        else:
            anchor_plate_id = self._check_anchor_plate_id(anchor_plate_id)

        # Note: I'm not sure why this code was added because these variables always get initialised further below
        #       regardless of whether 'age' and 'plate_id' are each None or not.
        point_ages = np.array([])
        point_plate_ids = np.array([])

        # The caller can specify a 'list' for the 'remove_unreconstructable_points' argument if they want us to
        # return the indices of any points that are NOT reconstructable.
        #
        # Otherwise 'remove_unreconstructable_points' must be true or false.
        if isinstance(remove_unreconstructable_points, list):
            unreconstructable_point_indices_list = remove_unreconstructable_points
            remove_unreconstructable_points = True
        else:
            unreconstructable_point_indices_list = None

        # Most common case first: both are sequences.
        if not np.isscalar(lons) and not np.isscalar(lats):
            # Make sure numpy arrays (if not already).
            lons = np.asarray(lons)
            lats = np.asarray(lats)
            if len(lons) != len(lats):
                raise ValueError(
                    "'lons' and 'lats' must be of equal length ({} != {})".format(
                        len(lons), len(lats)
                    )
                )
        elif np.isscalar(lons) and np.isscalar(lats):
            # Both are scalars. Convert to arrays with one element.
            lons = np.atleast_1d(lons)
            lats = np.atleast_1d(lats)
        else:
            raise ValueError(
                "Both 'lats' and 'lons' must both be a sequence or both a scalar"
            )

        num_points = len(lons)

        # Handle 'time' as scalar or 1D array.
        if not np.isscalar(time):
            time = np.asarray(time, dtype=float)
            if time.ndim != 1:
                raise ValueError(
                    "'time' must be a scalar or a 1D array, got array with {} dimensions".format(
                        time.ndim
                    )
                )
            if len(time) != num_points:
                raise ValueError(
                    "'time' array must be 1D with the same length as 'lons' and 'lats' ({} != {})".format(
                        len(time), num_points
                    )
                )

        # If caller provided plate IDs.
        if plate_id is not None:
            # If plate ID is a scalar then all points have the same plate ID.
            if np.isscalar(plate_id):
                point_plate_ids = np.full(num_points, plate_id)
            else:
                point_plate_ids = np.asarray(plate_id)
                if len(point_plate_ids) != num_points:
                    raise ValueError(
                        "'plate_id' must be same length as 'lons' and 'lats' ({} != {})".format(
                            len(point_plate_ids), num_points
                        )
                    )

        # If caller provided begin ages.
        if age is not None:
            # If age is a scalar then all points have the same age.
            if np.isscalar(age):
                point_ages = np.full(num_points, age)
            else:
                point_ages = np.asarray(age)
                if len(point_ages) != num_points:
                    raise ValueError(
                        "'age' must be same length as 'lons' and 'lats' ({} != {})".format(
                            len(point_ages), num_points
                        )
                    )

        # Create pygplates points.
        points = [_PointOnSphere(lat, lon) for lon, lat in zip(lons, lats)]

        # If plate IDs and/or ages are automatically assigned using reconstructed static polygons then
        # some points might be outside all reconstructed static polygons, and hence not reconstructable.
        #
        # However, if the user provided both plate IDs and ages then all points will be reconstructable.
        points_are_reconstructable = np.full(num_points, True)

        # If caller did not provide plate IDs or begin ages then
        # we need to determine them using the static polygons.
        if plate_id is None or age is None:
            if plate_id is None:
                point_plate_ids = np.empty(num_points, dtype=int)
            if age is None:
                point_ages = np.empty(num_points)

            # When 'time' is a scalar, all points share the same snapshot; when it is an array
            # we group points by their unique initial times and call the snapshot once per unique time.
            if np.isscalar(time):
                unique_lookup_times = [time]
            else:
                unique_lookup_times = np.unique(time)

            for lookup_time in unique_lookup_times:
                if np.isscalar(time):
                    time_point_indices = range(num_points)
                    time_points = points
                else:
                    time_point_indices = np.where(time == lookup_time)[0]
                    time_points = [points[i] for i in time_point_indices]

                # Assign a plate ID to each point based on which reconstructed static polygon it's inside.
                static_polygons_snapshot = (
                    plate_reconstruction.static_polygons_snapshot(
                        lookup_time,
                        anchor_plate_id=anchor_plate_id,
                    )
                )
                reconstructed_static_polygons_containing_points = (
                    static_polygons_snapshot.get_point_locations(time_points)
                )
                for local_index, point_index in enumerate(time_point_indices):
                    reconstructed_static_polygon = (
                        reconstructed_static_polygons_containing_points[local_index]
                    )

                    # If current point is inside a reconstructed static polygon then assign its plate ID to the point,
                    # otherwise assign the anchor plate to the point.
                    if reconstructed_static_polygon is not None:
                        reconstructed_static_polygon_feature = (
                            reconstructed_static_polygon.get_feature()
                        )

                        if plate_id is None:
                            point_plate_ids[point_index] = (
                                reconstructed_static_polygon_feature.get_reconstruction_plate_id()
                            )
                        if age is None:
                            point_ages[point_index], _ = (
                                reconstructed_static_polygon_feature.get_valid_time()
                            )

                    else:  # current point did NOT intersect a reconstructed static polygon ...

                        # We're trying to assign a plate ID or assign an age (or both), neither of which we can assign.
                        # That essentially makes the current point unreconstructable.
                        #
                        # Mark the current point as unreconstructable.
                        points_are_reconstructable[point_index] = False

                        if plate_id is None:
                            # Assign the anchor plate ID to indicate we could NOT assign a proper plate ID.
                            point_plate_ids[point_index] = anchor_plate_id
                        if age is None:
                            # Assign the distant future (not distant past) to indicate we could NOT assign a proper age.
                            point_ages[point_index] = -np.inf  # distant future

        # If point ages were explicitly provided by the caller then we need to check if points existed at 'time'.
        # This comparison works element-wise whether 'time' is a scalar or a numpy array.
        if age is not None:
            # Any point with an age younger than its own 'time' did not exist at 'time' and hence is not reconstructable.
            points_are_reconstructable[point_ages < time] = False  # type: ignore

        # If requested, remove any unreconstructable points.
        if remove_unreconstructable_points and not points_are_reconstructable.all():
            if unreconstructable_point_indices_list is not None:
                # Caller requested the indices of points that are NOT reconstructable.
                unreconstructable_point_indices_list.extend(
                    np.where(points_are_reconstructable == False)[0]
                )
            lons = lons[points_are_reconstructable]
            lats = lats[points_are_reconstructable]
            if not np.isscalar(time):
                time = time[points_are_reconstructable]  # type: ignore
            point_plate_ids = point_plate_ids[points_are_reconstructable]
            point_ages = point_ages[points_are_reconstructable]
            points = [
                points[point_index]
                for point_index in range(num_points)
                if points_are_reconstructable[point_index]
            ]
            num_points = len(points)
            # All points are now reconstructable.
            points_are_reconstructable = np.full(num_points, True)

        # Map each unique plate ID to indices of points assigned that plate ID.
        unique_plate_id_groups = {}
        unique_plate_ids = np.unique(point_plate_ids)
        for unique_plate_id in unique_plate_ids:
            # Determine which points have the current unique plate ID.
            unique_plate_id_point_indices = np.where(
                point_plate_ids == unique_plate_id
            )[
                0
            ]  # convert 1-tuple of 1D array to 1D array
            unique_plate_id_groups[unique_plate_id] = unique_plate_id_point_indices

        #
        # Assign data members.
        #

        # Note: These are documented attributes (in class docstring).
        #       And they cannot be changed later (they are properties with no setter).
        #       The other attributes probably should be readonly too (but at least they're not documented).
        self._plate_reconstruction = plate_reconstruction
        self._lons = lons
        self._lats = lats
        self._time = time
        self._plate_id = point_plate_ids
        self._age = point_ages
        self._anchor_plate_id = anchor_plate_id

        # get Cartesian coordinates
        self.x, self.y, self.z = _tools.lonlat2xyz(lons, lats, degrees=False)
        # scale by average radius of the Earth
        self.x *= _tools.EARTH_RADIUS
        self.y *= _tools.EARTH_RADIUS
        self.z *= _tools.EARTH_RADIUS
        # store concatenated arrays
        self.lonlat = np.c_[lons, lats]
        self.xyz = np.c_[self.x, self.y, self.z]

        self.points = points

        self.attributes = dict()

        self._reconstructable = points_are_reconstructable
        self._unique_plate_id_groups = unique_plate_id_groups

        # Create a feature for each point.
        #
        # Each feature has a point, a plate ID and a valid time range.
        #
        # Note: The valid time range always includes present day.
        self.features = self._create_point_features(
            points,
            point_plate_ids,
            point_ages,
            plate_reconstruction,
            time,
            anchor_plate_id,
        )
        self.feature_collection = _FeatureCollection(self.features)

    @staticmethod
    def _create_point_features(
        points, point_plate_ids, point_ages, plate_reconstruction, time, anchor_plate_id
    ):
        # Create a feature for each point.
        #
        # Each feature has a point, a plate ID and a valid time range.
        #
        # Note: The valid time range always includes present day.
        point_features = []
        for point_index in range(len(points)):
            point_feature = _Feature()
            # Set the geometry.
            point_feature.set_geometry(points[point_index])
            # Set the plate ID.
            point_feature.set_reconstruction_plate_id(point_plate_ids[point_index])  # type: ignore
            # Set the begin/end time.
            point_feature.set_valid_time(
                point_ages[point_index],  # begin (age)
                -np.inf,  # end (distant future; could also be zero for present day)
            )  # type: ignore
            point_features.append(point_feature)

        # If the points represent a snapshot at a *past* geological time then we need to reverse reconstruct them
        # such that their features contain present-day points.
        if np.isscalar(time):
            if time != 0:
                pygplates.reverse_reconstruct(  # type: ignore
                    point_features,
                    plate_reconstruction.rotation_model,
                    time,
                    anchor_plate_id=anchor_plate_id,
                )
        else:
            # 'time' is a 1D array: group features by their unique initial times and
            # call reverse_reconstruct once per unique non-zero time.
            for unique_t in np.unique(time):
                if unique_t != 0:
                    time_indices = np.where(time == unique_t)[0]
                    features_at_t = [point_features[i] for i in time_indices]
                    pygplates.reverse_reconstruct(  # type: ignore
                        features_at_t,
                        plate_reconstruction.rotation_model,
                        unique_t,
                        anchor_plate_id=anchor_plate_id,
                    )

        return point_features

    def __getstate__(self):
        state = self.__dict__.copy()

        # Set data members containing pyGPlates objects to None to avoid pickling them.
        #
        # Instead we can rebuild them from the pickled data members (during unpickling).
        # It's faster to rebuild them (when unpickling) than it is to pickle/unpickle pyGPlates objects: a list of
        # pygplates.PointOnSphere has no fast path in pyGPlates' pickling (unlike a multi-point, polyline or polygon).
        # With pyGPlates 1.1, 100,000 points pickled as pyGPlates objects took about 11 s and 100 MB, against about 2 s
        # and 10 MB rebuilt from the coordinate arrays.
        state["points"] = None
        state["features"] = None
        state["feature_collection"] = None

        # Remove the unpicklable entries.
        #
        # This includes pygplates reconstructed feature geometries and resolved topological geometries.
        # Note: PyGPlates features and features collections (and rotation models) can be pickled though.
        #

        return state

    def __setstate__(self, state):
        self.__dict__.update(state)

        # Rebuild data members containing pyGPlates objects (from the pickled data members).
        #
        # It's faster to rebuild them than it is to pickle/unpickle pyGPlates objects.
        #
        # Create pygplates points.
        self.points = [
            _PointOnSphere(lat, lon) for lon, lat in zip(self.lons, self.lats)
        ]
        # Create a feature for each point.
        self.features = self._create_point_features(
            self.points,
            self.plate_id,
            self.age,
            self.plate_reconstruction,
            self.time,
            self.anchor_plate_id,
        )
        # Create a collection of the point features.
        self.feature_collection = _FeatureCollection(self.features)

        # Restore the point attributes on the (rebuilt) point features.
        self._set_feature_attributes(self.attributes.keys())

        # Restore the unpicklable entries.
        #
        # This includes pygplates reconstructed feature geometries and resolved topological geometries.
        # Note: PyGPlates features and features collections (and rotation models) can be pickled though.
        #

    @property
    def plate_reconstruction(self):
        """
        Object to provide the following essential components for reconstructing points.

        * :py:attr:`PlateReconstruction.rotation_model`
        * :py:attr:`PlateReconstruction.topology_featues`
        * :py:attr:`PlateReconstruction.static_polygons`

        :type: PlateReconstruction

        """
        return self._plate_reconstruction

    @property
    def lons(self):
        """
        Longitudes of the initial points at the initial ``time``.

        :type: float 1D array
        """
        return self._lons

    @property
    def lats(self):
        """
        Latitudes of the initial points at the initial ``time``.

        :type: float 1D array
        """
        return self._lats

    @property
    def plate_id(self):
        """
        A 1D array containing the plate IDs of the points.
        The length must match that of ``lons`` and ``lats``.

        :type: int 1D array
        """
        return self._plate_id

    @property
    def age(self):
        """
        A 1D array containing the ages (time of appearance) of the points.
        The length must match that of ``lons`` and ``lats``.
        For points on oceanic crust this is when they were created at a mid-ocean ridge.
        Any points existing for all time will have a value of ``numpy.inf`` (equivalent to ``float('inf')``).

        :type: float 1D array
        """
        return self._age

    @property
    def size(self):
        """
        Number of points.
        This is the size of ``lons``, ``lats``, ``plate_id`` and ``age``.

        :type: int
        """
        return len(self.points)

    @property
    def time(self):
        """
        The initial time (Ma) of the points.
        The initial ``lons`` and ``lats`` are the coordinates of the points at this time.

        If a single float then all points share the same initial time.
        If a 1D ``numpy.ndarray`` then each element gives the initial time of the corresponding point.

        :type: float or 1D numpy.ndarray
        """
        return self._time

    @property
    def anchor_plate_id(self):
        """
        Anchor plate that the initial ``lons`` and ``lats`` are relative to, at the initial ``time``.
        This is also used as the default anchor plate when reconstructing the points.
        It does not change, even if the anchor plate of ``plate_reconstruction`` subsequently changes.

        :type: int
        """
        return self._anchor_plate_id

    @staticmethod
    def _check_anchor_plate_id(id):
        id = int(id)
        if id < 0:
            raise ValueError("Invalid anchor plate ID: {}".format(id))
        return id

    def copy(self):
        """Returns a copy of the :py:class:`Points` object

        Returns
        -------
        Points
            A copy of the current :py:class:`Points` object
        """
        time_copy = self.time.copy() if not np.isscalar(self.time) else self.time  # type: ignore
        gpts = Points(
            self.plate_reconstruction,
            self.lons.copy(),
            self.lats.copy(),
            time_copy,  # type: ignore
            self.plate_id.copy(),
            self.age.copy(),
            anchor_plate_id=self.anchor_plate_id,
        )
        # Deep copy the attributes so the copy does not share attribute arrays/lists with this object.
        gpts.add_attributes(**_copy.deepcopy(self.attributes))

        return gpts

    def add_attributes(self, **kwargs):
        """Adds the value of a feature attribute associated with a key.

        Parameters
        ----------
        **kwargs : sequence of key=item/s
            A single key=value pair, or a sequence of key=value pairs denoting the name and
            value of an attribute.

        Example
        -------
        .. code-block:: python
            :linenos:

            # Define latitudes and longitudes to set up a Points object
            pt_lons = np.array([140., 150., 160.])
            pt_lats = np.array([-30., -40., -50.])

            gpts = gplately.Points(model, pt_lons, pt_lats)

            # Add the attributes a, b and c to the points in the Points object
            gpts.add_attributes(
                a=[10,2,2],
                b=[2,3,3],
                c=[30,0,0],
            )

            print(gpts.attributes)

        The output would be:

        .. code:: console

            {'a': [10, 2, 2], 'b': [2, 3, 3], 'c': [30, 0, 0]}


        .. note::

            An **assertion** is raised if the number of points in the Points object is not equal
            to the number of values associated with an attribute key. For example, consider an instance
            of the Points object with 3 points. If the points are ascribed an attribute ``temperature``,
            there must be one ``temperature`` value per point, i.e. ``temperature = [20, 15, 17.5]``.

        """
        keys = kwargs.keys()

        for key in kwargs:
            attribute = kwargs[key]

            # make sure attribute is the same size as self.lons
            if type(attribute) is int or type(attribute) is float:
                array = np.full(self.lons.size, attribute)
                attribute = array
            elif isinstance(attribute, np.ndarray):
                if attribute.size == 1:
                    array = np.full(self.lons.size, attribute, dtype=attribute.dtype)
                    attribute = array

            assert (
                len(attribute) == self.lons.size
            ), "Size mismatch, ensure attributes have the same number of entries as Points"
            self.attributes[key] = attribute

        if any(kwargs):
            # add these to the FeatureCollection
            self._set_feature_attributes(keys)

    def _set_feature_attributes(self, keys):
        """Set the attributes with the specified keys (in :py:attr:`attributes`) on the point features.

        The attribute values are matched to the point features by *position*
        (eg, a pandas Series is not indexed by its labels).
        """
        for key in keys:
            # Iterating over an attribute (list, tuple, numpy array, pandas Series, etc) is by position.
            for feature, value in zip(self.feature_collection, self.attributes[key]):
                feature.set_shapefile_attribute(key, value)

    def get_geopandas_dataframe(self):
        """Return a ``geopandas.GeoDataFrame`` object for the points.

        Returns
        -------
        GeoDataFrame : geopandas.GeoDataFrame
            A ``geopandas.GeoDataFrame`` object with rows equal to the number of points in the :class:`Points` object,
            and an additional column containing a shapely ``geometry`` attribute.

        Example
        -------

        .. code-block:: python
            :linenos:

            pt_lons = np.array([140., 150., 160.])
            pt_lats = np.array([-30., -40., -50.])

            gpts = gplately.Points(model, pt_lons, pt_lats)

            # Add sample attributes a, b and c to the points in the Points object
            gpts.add_attributes(
                a=[10,2,2],
                b=[2,3,3],
                c=[30,0,0],
            )

            gpts.get_geopandas_dataframe()

        has the output:

        .. code:: console

                a  b   c                     geometry
            0  10  2  30  POINT (140.00000 -30.00000)
            1   2  3   0  POINT (150.00000 -40.00000)
            2   2  3   0  POINT (160.00000 -50.00000)


        """
        import geopandas as gpd
        from shapely import geometry

        # create shapely points
        points = []
        for lon, lat in zip(self.lons, self.lats):
            points.append(geometry.Point(lon, lat))

        attributes = self.attributes.copy()
        attributes["geometry"] = points

        return gpd.GeoDataFrame(attributes, geometry="geometry")

    def get_geodataframe(self):
        """The same as :meth:`get_geopandas_dataframe`."""
        return self.get_geopandas_dataframe()

    def _initial_times_for_indices(self, point_indices):
        """Return a 1D array of per-point initial times for the given point indices.

        Works whether :py:attr:`time` (``self._time``) is a scalar (broadcast to all points) or a
        per-point 1D array (indexed by ``point_indices``).
        """
        if np.isscalar(self._time):
            return np.full(len(point_indices), self._time)
        return self._time[point_indices]  # type: ignore

    def _attributes_subset(self, point_indices):
        """Return a copy of :py:attr:`attributes` restricted to a subset of the points.

        ``point_indices`` is an integer array of point indices (into ``self.lons``, ``self.lats``, etc),
        so that each attribute stays aligned with the points kept (eg, the points that are reconstructed).

        Each attribute is indexed by *position* and keeps its type: a numpy array, list, tuple or
        pandas Series is returned as the same type. Any other sequence is returned as a numpy array.
        """
        attributes_subset = {}
        for key, attribute in self.attributes.items():
            if isinstance(attribute, np.ndarray):
                attribute_subset = attribute[point_indices]
            elif isinstance(attribute, list):
                attribute_subset = [attribute[index] for index in point_indices]
            elif isinstance(attribute, tuple):
                attribute_subset = tuple(attribute[index] for index in point_indices)
            elif hasattr(attribute, "iloc"):
                # A pandas Series (index by position, not by label).
                attribute_subset = attribute.iloc[point_indices]
            else:
                attribute_subset = np.asarray(attribute)[point_indices]
            attributes_subset[key] = attribute_subset
        return attributes_subset

    def _subset(
        self,
        point_indices,
        lons,
        lats,
        time,
        anchor_plate_id,
        plate_reconstruction=None,
    ):
        """Return a new :class:`Points` containing a subset of the points at new locations.

        ``point_indices`` is an integer array of point indices (into ``self.lons``, ``self.lats``, etc).
        ``lons`` and ``lats`` are the new locations of those points (eg, reconstructed to ``time``,
        relative to ``anchor_plate_id``), and so must be the same size as ``point_indices``.

        The new :class:`Points` uses ``plate_reconstruction`` (``self.plate_reconstruction`` if None),
        which must be the plate reconstruction that ``lons`` and ``lats`` are in.

        All per-point data (plate IDs, ages and attributes) is restricted to the same subset of points,
        so it stays aligned with ``lons`` and ``lats``.
        """
        if plate_reconstruction is None:
            plate_reconstruction = self.plate_reconstruction

        points_subset = Points(
            plate_reconstruction,
            lons,
            lats,
            time=time,
            plate_id=self.plate_id[point_indices],
            age=self.age[point_indices],
            anchor_plate_id=anchor_plate_id,
        )
        points_subset.add_attributes(**self._attributes_subset(point_indices))
        return points_subset

    def reconstruct(
        self, time, anchor_plate_id=None, return_array=False, return_point_indices=False
    ):
        """Reconstruct points from the initial time (``self.time``) to the specified time (``time``).

        Only those points that are reconstructable (See :ref:`Notes <points-note>`) and that have ages greater than or equal
        to ``time`` (ie, at points that exist at ``time``) are reconstructed.

        What is returned depends on ``return_array`` and ``return_point_indices``:

        * Both False: ``reconstructed_points`` (a single :class:`Points` object, not a tuple).
        * Only ``return_point_indices`` True: ``(reconstructed_points, point_indices)``.
        * Only ``return_array`` True: ``(rlons, rlats)``.
        * Both True: ``(rlons, rlats, point_indices)``.

        .. note::

            Longitudes come before latitudes, following the GMT convention used throughout GPlately.
            This is the opposite of pyGPlates, where ``pygplates.PointOnSphere.to_lat_lon()`` returns ``(lat, lon)``.

        Parameters
        ----------
        time : float
            The specific geological time (Ma) to reconstruct features to.

        anchor_plate_id : int, optional
            Reconstruct features with respect to a certain anchor plate.
            By default, reconstructions are made with respect to ``self.anchor_plate_id``
            (which is the anchor plate that the initial points at the initial time are relative to).

        return_array : bool, default=False
            Return longitude and latitude arrays, in that order, rather than a
            :class:`Points` object. If ``return_point_indices`` is also True,
            append the point indices to the returned tuple.

        return_point_indices : bool, default=False
            Return the indices of the points that are reconstructed.
            Those points with an age less than ``time`` have not yet appeared at ``time``, and therefore are not reconstructed.
            These are indices into ``self.lons``, ``self.lats``, ``self.plate_id`` and ``self.age``.

        Returns
        -------
        reconstructed_points : :class:`Points`
            If ``return_array`` is False, return the reconstructed points in a :class:`Points` object.
        rlons, rlats : ndarray
            If ``return_array`` is True, return the longitude and latitude coordinate arrays of the reconstructed points.
        point_indices : ndarray
            If ``return_point_indices`` is True, return the indices of the returned points (that are reconstructed).
            This array is the same size as ``rlons`` and ``rlats`` (or size of ``reconstructed_points``).
            These are indices into ``self.lons``, ``self.lats``, ``self.plate_id`` and ``self.age``.
        """
        if anchor_plate_id is None:
            anchor_plate_id = self.anchor_plate_id

        point_indices, rlons, rlats = self._reconstruct_valid_points(
            time, self.plate_reconstruction.rotation_model, anchor_plate_id
        )

        return_tuple = ()

        if return_array:
            return_tuple += rlons, rlats
        else:
            reconstructed_points = self._subset(
                point_indices, rlons, rlats, time, anchor_plate_id
            )
            return_tuple += (reconstructed_points,)

        if return_point_indices:
            return_tuple += (point_indices,)

        # Return tuple of objects (unless only a single object, eg, just a 'Points' object).
        if len(return_tuple) == 1:
            return return_tuple[0]
        else:
            return return_tuple

    def _reconstruct_valid_points(
        self, time, present_to_time_rotation_model, present_to_time_anchor_plate_id
    ):
        """Reconstruct the valid points from their initial time(s) to ``time``.

        Each point is reconstructed in two steps:

        * from its initial time to present day, using ``self.plate_reconstruction.rotation_model``
          and ``self.anchor_plate_id`` (the model and anchor plate that the initial points are defined in), then
        * from present day to ``time``, using ``present_to_time_rotation_model``
          and ``present_to_time_anchor_plate_id``.

        Only those points that are reconstructable and that have ages greater than or equal to ``time`` are valid.

        Returns
        -------
        point_indices : ndarray
            Indices of the valid points (into ``self.lons``, ``self.lats``, ``self.plate_id`` and ``self.age``).
        rlons, rlats : ndarray
            The reconstructed longitudes and latitudes of the valid points.
        """
        # Start with an empty array.
        lat_lon_points = np.empty((self.size, 2))

        # Determine which points are valid.
        #
        # These are those points that are reconstructable and have appeared before (or at) 'time'
        # (ie, have a time-of-appearance that's greater than or equal to 'time').
        valid_mask = self._reconstructable & (self.age >= time)

        # Iterate over groups of points with the same plate ID.
        for (
            plate_id,
            point_indices_with_plate_id,
        ) in self._unique_plate_id_groups.items():

            # Determine which points (indices) with the current unique plate ID are valid.
            point_indices_with_plate_id = point_indices_with_plate_id[
                valid_mask[point_indices_with_plate_id]
            ]
            # If none of the points (with the current unique plate ID) are valid then skip to next unique plate ID.
            if point_indices_with_plate_id.size == 0:
                continue

            # Get the per-point initial times for this plate group. When 'self._time' is a scalar all
            # points share the same initial time; when it is an array we iterate over unique times.
            initial_times_for_group = self._initial_times_for_indices(
                point_indices_with_plate_id
            )
            unique_initial_times = np.unique(initial_times_for_group)

            # Rotation from present day to 'time' (using the *requested* rotation model and anchor plate ID).
            # This is independent of the initial time, so compute it once for this plate ID.
            present_to_time_rotation = present_to_time_rotation_model.get_rotation(
                to_time=time,
                moving_plate_id=plate_id,
                from_time=0,
                anchor_plate_id=present_to_time_anchor_plate_id,
            )

            for init_t in unique_initial_times:
                sub_mask = initial_times_for_group == init_t
                sub_indices = point_indices_with_plate_id[sub_mask]

                # Get the points at 'init_t' for the current plate ID and initial time.
                reconstructed_points_sub = _MultiPointOnSphere(
                    self.points[point_index] for point_index in sub_indices
                )

                # First reconstruct the internal points from the initial time ('init_t') to present day using
                # our internal rotation model and anchor plate ID (the same anchor plate used in '__init__').
                # Then reconstruct from present day to 'time' using the *requested* rotation model and anchor plate ID.
                #
                # Note 'self.points' (and hence 'reconstructed_points_sub') are the locations at 'init_t'
                #      (just like 'self.lons' and 'self.lats').
                reconstruct_rotation = (
                    present_to_time_rotation
                    * self.plate_reconstruction.rotation_model.get_rotation(
                        to_time=0,
                        moving_plate_id=plate_id,
                        from_time=init_t,
                        anchor_plate_id=self.anchor_plate_id,
                    )
                )
                reconstructed_points_sub = (
                    reconstruct_rotation * reconstructed_points_sub
                )

                # Write the reconstructed points.
                lat_lon_points[sub_indices] = [
                    rpoint.to_lat_lon() for rpoint in reconstructed_points_sub
                ]

        # Indices of the valid points (used to remove invalid points).
        point_indices = np.flatnonzero(valid_mask)

        rlonslats = lat_lon_points[point_indices]
        rlons = rlonslats[:, 1]
        rlats = rlonslats[:, 0]

        return point_indices, rlons, rlats

    def reconstruct_to_birth_age(
        self, ages, anchor_plate_id=None, return_point_indices=False
    ):
        """Reconstruct points from the initial time (``self.time``) to a range of times.

        The number of supplied times must equal the number of points supplied to this :class:`Points` object (ie, ``self.size`` attribute).
        Only those points that are reconstructable (See :ref:`Notes <points-note>`) and that have ages greater than or equal
        to the respective supplied ages (ie, at points that exist at the supplied ages) are reconstructed.

        Parameters
        ----------
        ages : array
            Geological times to reconstruct points to. Must have the same length as the number of points (``self.size`` attribute).

        anchor_plate_id : int, optional
            Reconstruct points with respect to a certain anchor plate.
            By default, reconstructions are made with respect to ``self.anchor_plate_id``
            (which is the anchor plate that the initial points at the initial time are relative to).

        return_point_indices : bool, default=False
            Return the indices of the points that are reconstructed.
            Those points with an age less than their respective supplied age have not yet appeared, and therefore are not reconstructed.
            These are indices into ``self.lons``, ``self.lats``, ``self.plate_id`` and ``self.age``.

        Raises
        ------
        ValueError
            If the number of ages is not equal to the number of points supplied to this :class:`Points` object.

        Returns
        -------
        rlons, rlats : ndarray
            The longitude and latitude coordinate arrays of points reconstructed to the specified ages.
        point_indices : ndarray
            Only provided if ``return_point_indices`` is True.
            The indices of the returned points (that are reconstructed).
            This array is the same size as ``rlons`` and ``rlats``.
            These are indices into ``self.lons``, ``self.lats``, ``self.plate_id`` and ``self.age``.

        Examples
        --------
        To reconstruct n seed points to B Ma (for this example n=2, with (lon,lat) = (78,30) and (56,22) at time=0 Ma,
        and we reconstruct to B=10 Ma):

        .. code-block:: python
            :linenos:

            # Longitude and latitude of n=2 seed points
            pt_lon = np.array([78., 56])
            pt_lat = np.array([30., 22])

            # Call the Points object!
            gpts = gplately.Points(model, pt_lon, pt_lat)
            print(gpts.features[0].get_all_geometries())   # Confirms we have features represented as points on a sphere

            ages = numpy.linspace(10,10, len(pt_lon))
            rlons, rlats = gpts.reconstruct_to_birth_age(ages)

        """
        if anchor_plate_id is None:
            anchor_plate_id = self.anchor_plate_id

        # Call it 'reconstruct_ages' to avoid confusion with 'self.age' (which is time-of-appearance of points).
        reconstruct_ages = np.asarray(ages)

        if len(reconstruct_ages) != self.size:
            raise ValueError(
                "'ages' must be same length as number of points ({} != {})".format(
                    len(reconstruct_ages), self.size
                )
            )

        # Start with an empty array.
        lat_lon_points = np.empty((self.size, 2))

        # Determine which points are valid.
        #
        # These are those points that are reconstructable and have appeared before (or at) their respective reconstruct ages
        # (ie, have a time-of-appearance that's greater than or equal to the respective reconstruct age).
        valid_mask = self._reconstructable & (self.age >= reconstruct_ages)

        # Iterate over groups of points with the same plate ID.
        for (
            plate_id,
            point_indices_with_plate_id,
        ) in self._unique_plate_id_groups.items():

            # Determine which points (indices) with the current unique plate ID are valid.
            point_indices_with_plate_id = point_indices_with_plate_id[
                valid_mask[point_indices_with_plate_id]
            ]
            # If none of the points (with the current unique plate ID) are valid then skip to next unique plate ID.
            if point_indices_with_plate_id.size == 0:
                continue

            # Get the per-point initial times for this plate group.
            initial_times_for_group = self._initial_times_for_indices(
                point_indices_with_plate_id
            )
            unique_initial_times = np.unique(initial_times_for_group)

            for init_t in unique_initial_times:
                init_t_mask = initial_times_for_group == init_t
                indices_with_init_t = point_indices_with_plate_id[init_t_mask]

                # Get all the unique reconstruct ages of all valid points with the current plate ID and initial time.
                point_reconstruct_ages_sub = reconstruct_ages[indices_with_init_t]
                unique_reconstruct_ages_sub = np.unique(point_reconstruct_ages_sub)

                # Rotation from the initial time ('init_t') to present day (using our internal anchor
                # plate ID). This is independent of the reconstruct age, so compute it once per initial time.
                init_t_to_present_rotation = (
                    self.plate_reconstruction.rotation_model.get_rotation(
                        to_time=0,
                        moving_plate_id=plate_id,
                        from_time=init_t,
                        anchor_plate_id=self.anchor_plate_id,
                    )
                )

                for reconstruct_age in unique_reconstruct_ages_sub:
                    # Indices of points with the current plate ID, initial time, and reconstruct age.
                    point_indices_sub = indices_with_init_t[
                        point_reconstruct_ages_sub == reconstruct_age
                    ]

                    # Get the points at 'init_t' for the current plate ID and reconstruct age.
                    reconstructed_points_sub = _MultiPointOnSphere(
                        self.points[point_index] for point_index in point_indices_sub
                    )

                    # First reconstruct the internal points from the initial time ('init_t') to present day using
                    # our internal anchor plate ID (the same anchor plate used in '__init__').
                    # Then reconstruct from present day to 'reconstruct_age' using the *requested* anchor plate ID.
                    #
                    # Note 'self.points' (and hence 'reconstructed_points_sub') are the locations at 'init_t'
                    #      (just like 'self.lons' and 'self.lats').
                    reconstruct_rotation = (
                        self.plate_reconstruction.rotation_model.get_rotation(
                            to_time=reconstruct_age,
                            moving_plate_id=plate_id,
                            from_time=0,
                            anchor_plate_id=anchor_plate_id,
                        )
                        * init_t_to_present_rotation
                    )
                    reconstructed_points_sub = (
                        reconstruct_rotation * reconstructed_points_sub
                    )

                    # Write the reconstructed points.
                    lat_lon_points[point_indices_sub] = [
                        rpoint.to_lat_lon() for rpoint in reconstructed_points_sub
                    ]

        # Indices of the valid points (used to remove invalid points).
        point_indices = np.flatnonzero(valid_mask)

        rlonslats = lat_lon_points[point_indices]
        rlons = rlonslats[:, 1]
        rlats = rlonslats[:, 0]

        return_tuple = (rlons, rlats)

        if return_point_indices:
            return_tuple += (point_indices,)

        return return_tuple

    def plate_velocity(
        self,
        time,
        delta_time=1.0,
        *,
        velocity_delta_time_type=_VelocityDeltaTimeType.t_plus_delta_t_to_t,
        velocity_units=_VelocityUnits.cms_per_yr,
        earth_radius_in_kms=_Earth.mean_radius_in_kms,
        anchor_plate_id=None,
        return_reconstructed_points=False,
        return_point_indices=False,
    ):
        """Calculates the east and north components of the tectonic plate velocities of the internal points at a particular geological time.

        The point velocities are calculated using the plate IDs of the internal points and the rotation model of the internal :class:`PlateReconstruction` object.
        If the requested ``time`` differs from the initial time (``self.time``) then the internal points are first reconstructed to ``time`` before calculating velocities.
        Velocities are only calculated at points that are reconstructable (See :ref:`Notes <points-note>`) and that have ages greater than or equal to
        ``time`` (ie, at points that exist at ``time``).

        Parameters
        ----------
        time : float
            The specific geological time (Ma) at which to calculate plate velocities.

        delta_time : float, default=1.0
            The time interval used for velocity calculations. 1.0Ma by default.

        velocity_delta_time_type : pygplates.VelocityDeltaTimeType, default=pygplates.VelocityDeltaTimeType.t_plus_delta_t_to_t
            How the two velocity times are calculated relative to ``time`` (defaults to ``[time + velocity_delta_time, time]``).

        velocity_units : pygplates.VelocityUnits, default=pygplates.VelocityUnits.cms_per_yr
            Whether to return velocities in centimetres per year or kilometres per million years (defaults to centimetres per year).

        earth_radius_in_kms : float, default=pygplates.Earth.mean_radius_in_kms
            Radius of the Earth in kilometres.
            This is only used to calculate velocities (strain rates always use ``pygplates.Earth.equatorial_radius_in_kms``).

        anchor_plate_id : int, optional
            Anchor plate used to reconstruct the points and calculate velocities at their locations.
            By default, reconstructions are made with respect to ``self.anchor_plate_id``
            (which is the anchor plate that the initial points at the initial time are relative to).

        return_reconstructed_points : bool, default=False
            Return the reconstructed points (as longitude and latitude arrays) in addition to the velocities.

        return_point_indices : bool, default=False
            Return the indices of those internal points at which velocities are calculated.
            These are indices into ``self.lons``, ``self.lats``, ``self.plate_id`` and ``self.age``.
            Those points with an age less than ``time`` have not yet appeared at ``time``, and therefore will not have velocities returned.

        Returns
        -------
        velocity_lons, velocity_lats : ndarray
            The velocity arrays containing the **east** (longitude) and *north* (latitude) components of the velocity
            of each internal point that exists at ``time`` (ie, whose age greater than or equal to ``time``).
        rlons, rlats : ndarray
            Only provided if ``return_reconstructed_points`` is True.
            The longitude and latitude coordinate arrays of the reconstructed points (at which velocities are calculated).
            These arrays are the same size as ``velocity_lons`` and ``velocity_lats``.
        point_indices : ndarray
            Only provided if ``return_point_indices`` is True.
            The indices of the returned points (at which velocities are calculated).
            These are indices into ``self.lons``, ``self.lats``, ``self.plate_id`` and ``self.age``.
            This array is the same size as ``velocity_lons`` and ``velocity_lats``.


        .. note::

            The velocities are in **centimetres per year** by default (not **kilometres per million years**, the default
            in :meth:`PlateReconstruction.get_point_velocities`).
            This difference is maintained for backward compatibility.

            For each velocity, the *east** component is first followed by the *north* component.
            This is different to :meth:`PlateReconstruction.get_point_velocities` where the **north** component is first.
            This difference is maintained for backward compatibility.


        .. seealso::

            :meth:`PlateReconstruction.get_point_velocities` : Velocities of points calculated using topologies instead of plate IDs (assigned from static polygons).

        """
        if anchor_plate_id is None:
            anchor_plate_id = self.anchor_plate_id

        # Start with empty arrays.
        north_east_velocities = np.empty((self.size, 2))
        if return_reconstructed_points:
            lat_lon_points = np.empty((self.size, 2))
        else:
            lat_lon_points = np.array([])

        # Determine time interval for velocity calculation.
        if velocity_delta_time_type == _VelocityDeltaTimeType.t_plus_delta_t_to_t:
            from_time = time + delta_time
            to_time = time
        elif velocity_delta_time_type == _VelocityDeltaTimeType.t_to_t_minus_delta_t:
            from_time = time
            to_time = time - delta_time
        elif (
            velocity_delta_time_type == _VelocityDeltaTimeType.t_plus_minus_half_delta_t
        ):
            from_time = time + delta_time / 2
            to_time = time - delta_time / 2
        else:
            raise ValueError(
                "'velocity_delta_time_type' value not one of pygplates.VelocityDeltaTimeType enumerated values"
            )
        # Make sure time interval is non-negative.
        if to_time < 0:
            from_time -= to_time
            to_time = 0

        # Determine which points are valid.
        #
        # These are those points that are reconstructable and have appeared before (or at) 'time'
        # (ie, have a time-of-appearance that's greater than or equal to 'time').
        valid_mask = self._reconstructable & (self.age >= time)

        # Iterate over groups of points with the same plate ID.
        for (
            plate_id,
            point_indices_with_plate_id,
        ) in self._unique_plate_id_groups.items():

            # Determine which points (indices) with the current unique plate ID are valid.
            point_indices_with_plate_id = point_indices_with_plate_id[
                valid_mask[point_indices_with_plate_id]
            ]
            # If none of the points (with the current unique plate ID) are valid then skip to next unique plate ID.
            if point_indices_with_plate_id.size == 0:
                continue

            # Stage rotation for the current unique plate ID (shared by all initial-time sub-groups).
            velocity_equivalent_stage_rotation = (
                self.plate_reconstruction.rotation_model.get_rotation(
                    to_time, plate_id, from_time, anchor_plate_id=anchor_plate_id
                )
            )

            # Get the per-point initial times for this plate group.
            initial_times_for_group = self._initial_times_for_indices(
                point_indices_with_plate_id
            )
            unique_initial_times = np.unique(initial_times_for_group)

            # Rotation from present day to 'time' (using the *requested* anchor plate ID).
            # This is independent of the initial time, so compute it once for this plate ID.
            present_to_time_rotation = (
                self.plate_reconstruction.rotation_model.get_rotation(
                    to_time=time,
                    moving_plate_id=plate_id,
                    from_time=0,
                    anchor_plate_id=anchor_plate_id,
                )
            )

            for init_t in unique_initial_times:
                sub_mask = initial_times_for_group == init_t
                sub_indices = point_indices_with_plate_id[sub_mask]

                # Get the points at 'init_t' for the current plate ID.
                reconstructed_points_sub = _MultiPointOnSphere(
                    self.points[point_index] for point_index in sub_indices
                )

                # First reconstruct the internal points from the initial time ('init_t') to present day using
                # our internal anchor plate ID (the same anchor plate used in '__init__').
                # Then reconstruct from present day to 'time' using the *requested* anchor plate ID.
                #
                # Note 'self.points' (and hence 'reconstructed_points_sub') are the locations at 'init_t'
                #      (just like 'self.lons' and 'self.lats').
                reconstruct_rotation = (
                    present_to_time_rotation
                    * self.plate_reconstruction.rotation_model.get_rotation(
                        to_time=0,
                        moving_plate_id=plate_id,
                        from_time=init_t,
                        anchor_plate_id=self.anchor_plate_id,
                    )
                )
                reconstructed_points_sub = (
                    reconstruct_rotation * reconstructed_points_sub
                )

                velocity_vectors_sub = pygplates.calculate_velocities(  # type: ignore
                    reconstructed_points_sub,
                    velocity_equivalent_stage_rotation,
                    delta_time,
                    velocity_units=velocity_units,
                    earth_radius_in_kms=earth_radius_in_kms,
                )

                north_east_down_velocities_sub = pygplates.LocalCartesian.convert_from_geocentric_to_north_east_down(  # type: ignore
                    reconstructed_points_sub, velocity_vectors_sub
                )

                # Write velocities of points as (north, east) components.
                north_east_velocities[sub_indices] = [
                    (ned.get_x(), ned.get_y())  # north, east
                    for ned in north_east_down_velocities_sub
                ]

                # Also write the reconstructed points (if requested).
                if return_reconstructed_points:
                    lat_lon_points[sub_indices] = [
                        rpoint.to_lat_lon() for rpoint in reconstructed_points_sub
                    ]

        # Indices of the valid points (used to remove invalid points).
        point_indices = np.flatnonzero(valid_mask)

        velocities = north_east_velocities[point_indices]
        velocity_lons = velocities[:, 1]  # east
        velocity_lats = velocities[:, 0]  # north

        return_tuple = velocity_lons, velocity_lats

        if return_reconstructed_points:
            rlonslats = lat_lon_points[point_indices]
            rlons = rlonslats[:, 1]
            rlats = rlonslats[:, 0]
            return_tuple += (rlons, rlats)

        if return_point_indices:
            return_tuple += (point_indices,)

        return return_tuple

    def _reconstruct_paths_with_array_time(
        self,
        rec_times,
        num_reconstructable_points,
        num_position_arrays,
        per_group_func,
        return_times,
        return_rate_of_motion,
    ):
        """Assemble motion-path/flowline results when 'self._time' is a per-point array.

        The seed points (already restricted to the *reconstructable* points) are grouped by their
        unique initial times. For each unique initial time, ``per_group_func(group_indices, from_time)``
        is called (a thin wrapper around :meth:`PlateReconstruction.create_motion_path` or
        :meth:`~PlateReconstruction.create_flowline`) with a *scalar* ``from_time``. Each call must
        request ``return_times=True`` and pass through ``return_rate_of_motion``, so its result is
        ``(pos_0, ..., pos_{num_position_arrays-1}, rtimes[, rate_of_motion])``.

        The per-group 2D result rows are scattered back into full ``(n, m)`` arrays in the original
        point order. The reconstruction time (``to_time``) is shared across all groups, so every group
        returns the same number of columns ``m`` and the same ``rtimes`` (see plan/PR notes).
        """
        out_positions = None
        out_rate = None
        rtimes = None

        for from_time in np.unique(rec_times):
            group_indices = np.where(rec_times == from_time)[0]

            result = per_group_func(group_indices, from_time)
            position_arrays = result[:num_position_arrays]
            rtimes_group = result[num_position_arrays]
            if return_rate_of_motion:
                rate_group = result[num_position_arrays + 1]

            # Allocate the full-size output arrays from the first group (all groups share 'to_time'
            # and therefore share the number of columns and the 'rtimes' array).
            if out_positions is None:
                num_columns = position_arrays[0].shape[1]
                out_positions = [
                    np.empty((num_reconstructable_points, num_columns))
                    for _ in range(num_position_arrays)
                ]
                rtimes = rtimes_group
                if return_rate_of_motion:
                    out_rate = np.empty(
                        (num_reconstructable_points, rate_group.shape[1])  # type: ignore
                    )

            # Scatter this group's rows back into the original point order.
            for out_array, position_array in zip(out_positions, position_arrays):
                out_array[group_indices] = position_array
            if return_rate_of_motion:
                out_rate[group_indices] = rate_group  # type: ignore

        return_tuple = tuple(out_positions)  # type: ignore
        if return_times:
            return_tuple += (rtimes,)
        if return_rate_of_motion:
            return_tuple += (out_rate,)

        return return_tuple

    def motion_path(
        self,
        time_array,
        *,
        time=None,
        relative_plate_id=None,
        anchor_plate_id=None,
        return_times=False,
        return_rate_of_motion=False,
    ):
        """Create a path of points to mark the trajectory of a plate's motion through geological time.

        One motion path is created for each point that is reconstructable (see :ref:`Notes <points-note>`) using its plate ID.
        Each motion path is reconstructed to ``time``.

        Parameters
        ----------
        time_array : float or 1D array
            An array of reconstruction times at which to determine the trajectory of the points.
            For example:

            .. code-block:: python
                :linenos:

                import numpy as np
                min_time = 30
                max_time = 100
                time_step = 2.5
                time_array = np.arange(min_time, max_time + time_step, time_step)

            Note that the time array will be sorted in ascending order (if it is not already).

        time : float, optional
            The reconstruction time (Ma) to reconstruct the motion path to.
            Defaults to the current time (:py:attr:`time` attribute).

            If this :py:class:`Points` object was created with per-point initial times (ie, the
            :py:attr:`time` attribute is a 1D array) then ``time`` **must** be specified explicitly,
            otherwise a :class:`ValueError` is raised. This is because each point would otherwise be
            reconstructed to its own initial time, giving motion paths of differing lengths that
            cannot be returned as rectangular 2D arrays.
        relative_plate_id : int, optional
            The ID of the plate that the motion path is relative to. Defaults to ``anchor_plate_id`` which itself
            defaults to the current anchor plate ID (:py:attr:`anchor_plate_id` attribute).
        anchor_plate_id : int, optional
            Anchor plate ID. Defaults to the current anchor plate ID (:py:attr:`anchor_plate_id` attribute).
        return_times : bool, default=False
            Choose whether to return the times in ``time_array`` that are older than the reconstruction time
            (ie, where ``time_array[i] > time``). This includes the reconstruction time (``to_time``)
            unless it is outside the time range of ``time_array``.
        return_rate_of_motion : bool, default=False
            Choose whether to return the rate of plate motion through time for each time step between the times in ``time_array``
            that are older than the reconstruction time (ie, where ``time_array[i] > time``). This includes the reconstruction time
            (``to_time``) unless it is outside the time range of ``time_array``.

        Returns
        -------
        rlons : 2D array
            A 2D array with each row containing the history of longitudes of a reconstructable point at each time in ``time_array`` that is
            older than the reconstruction time (ie, where ``time_array[i] >= to_time``).
            There are n rows for n reconstructable points.
        rlats : 2D array
            A 2D array with each row containing the history of latitudes of a reconstructable point at each time in ``time_array`` that is
            older than the reconstruction time (ie, where ``time_array[i] >= to_time``).
            There are n rows for n reconstructable points.
        rtimes : 1D array
            Only provided if ``return_times`` is True.
            A 1D array with the times in ``time_array`` that are older than the reconstruction time (ie, where ``time_array[i] >= to_time``).
            The size of this array is the same as the number of columns in ``rlons`` and ``rlats``.
        rate_of_motion : 2D array
            Only provided if ``return_rate_of_motion`` is True.
            The rate of plate motion (in cm/yr) for each time step between the times in ``time_array`` that are older than the
            reconstruction time (ie, where ``time_array[i] >= to_time``).
            The number of columns is one less than the number of columns in ``rlons`` and ``rlats``.
            There are n rows for n reconstructable points.


        .. note::

            If ``max(time_array) <= time`` then there will be no history in the returned arrays
            (ie, the number of columns will be zero for each returned array, including ``rtimes`` and ``rate_of_motion`` if requested).

        Examples
        --------
        To access the latitudes and longitudes of each point's motion path:

        .. code-block:: python
            :linenos:

            lons = [...]
            lats = [...]
            gpts = gplately.Points(model, lons, lats)

            time_array = [0, 10, 20, 30, 40, 50]
            rlons, rlats = gpts.motion_path(time_array)

            for i in range(len(rlons)):
                current_lons = rlons[i]
                current_lats = rlats[i]
        """
        # Create a motion path for each point that is *reconstructable*.
        reconstructable = self._reconstructable

        # When all points share a single initial time we can pass it straight through as a scalar
        # 'from_time' (the common, backward-compatible case).
        if np.isscalar(self._time):
            return self.plate_reconstruction.create_motion_path(
                self.lons[reconstructable],
                self.lats[reconstructable],
                time_array,
                from_time=self.time,
                to_time=time,  # if None then defaults to 'self.time'
                plate_id=self.plate_id[reconstructable],
                relative_plate_id=relative_plate_id,
                anchor_plate_id=anchor_plate_id,
                return_times=return_times,
                return_rate_of_motion=return_rate_of_motion,
            )

        # Otherwise each point has its own initial time. 'create_motion_path' only accepts a scalar
        # 'from_time', so we group points by unique initial time and call it once per group.
        # A common reconstruction time ('to_time') is required so that all groups produce the same
        # number of columns (see the 'time' parameter documentation above).
        if time is None:
            raise ValueError(
                "When 'Points' has per-point initial times, 'time' must be specified explicitly "
                "for motion_path()."
            )

        # Note: 'self._time' is masked (alongside lons/lats/plate_id) so it stays aligned.
        rec_lons = self.lons[reconstructable]
        rec_lats = self.lats[reconstructable]
        rec_plate_ids = self.plate_id[reconstructable]
        rec_times = self._time[reconstructable]  # type: ignore

        # No reconstructable points: delegate a single call (with a scalar 'from_time') so the
        # empty-output shape matches the scalar code path.
        if rec_lons.size == 0:
            return self.plate_reconstruction.create_motion_path(
                rec_lons,
                rec_lats,
                time_array,
                from_time=time,
                to_time=time,
                plate_id=rec_plate_ids,
                relative_plate_id=relative_plate_id,
                anchor_plate_id=anchor_plate_id,
                return_times=return_times,
                return_rate_of_motion=return_rate_of_motion,
            )

        def create_motion_path_for_group(group_indices, from_time):
            return self.plate_reconstruction.create_motion_path(
                rec_lons[group_indices],
                rec_lats[group_indices],
                time_array,
                from_time=from_time,
                to_time=time,
                plate_id=rec_plate_ids[group_indices],
                relative_plate_id=relative_plate_id,
                anchor_plate_id=anchor_plate_id,
                return_times=True,  # needed internally to size outputs / capture shared 'rtimes'
                return_rate_of_motion=return_rate_of_motion,
            )

        return self._reconstruct_paths_with_array_time(
            rec_times,
            rec_lons.size,
            2,  # rlons, rlats
            create_motion_path_for_group,
            return_times,
            return_rate_of_motion,
        )

    def flowline(
        self,
        time_array,
        left_plate_id,
        right_plate_id,
        *,
        time=None,
        anchor_plate_id=None,
        return_times=False,
        return_rate_of_motion=False,
    ):
        """Create a path of points to track plate motion away from spreading ridges over time using half-stage rotations.

        One flowline is created for each point that is reconstructable (see :ref:`Notes <points-note>`).
        Each flowline is reconstructed to ``time``.

        Parameters
        ----------
        time_array : float or 1D array
            An array of reconstruction times at which to track spreading of the points.
            For example:

            .. code-block:: python
                :linenos:

                import numpy as np
                min_time = 30
                max_time = 100
                time_step = 2.5
                time_array = np.arange(min_time, max_time + time_step, time_step)

            Note that the time array will be sorted in ascending order (if it is not already).

        left_plate_id : int
            The plate ID of the plate to the left of the spreading ridge.
        right_plate_id : int
            The plate ID of the plate to the right of the spreading ridge.
        time : float, optional
            The reconstruction time (Ma) to reconstruct the flowline to.
            Defaults to the current time (:py:attr:`time` attribute).

            If this :py:class:`Points` object was created with per-point initial times (ie, the
            :py:attr:`time` attribute is a 1D array) then ``time`` **must** be specified explicitly,
            otherwise a :class:`ValueError` is raised. This is because each point would otherwise be
            reconstructed to its own initial time, giving flowlines of differing lengths that cannot
            be returned as rectangular 2D arrays.
        anchor_plate_id : int, optional
            Anchor plate ID. Defaults to the current anchor plate ID (:py:attr:`anchor_plate_id` attribute).
        return_times : bool, default=False
            Choose whether to return the times in ``time_array`` that are older than the reconstruction time
            (ie, where ``time_array[i] > time``). This includes the reconstruction time (``to_time``)
            unless it is outside the time range of ``time_array``.
        return_rate_of_motion : bool, default=False
            Choose whether to return the rate of spreading through time for each time step between the times in ``time_array``
            that are older than the reconstruction time (ie, where ``time_array[i] > time``). This includes the reconstruction time
            (``to_time``) unless it is outside the time range of ``time_array``.

        Returns
        -------
        left_rlons : 2D array
            A 2D array with each row containing the **left** plate spreading history of longitudes of a reconstructable point
            at each time in ``time_array`` that is older than the reconstruction time (ie, where ``time_array[i] >= to_time``).
            There are n rows for n reconstructable points.
        left_rlats : 2D array
            A 2D array with each row containing the **left** plate spreading history of latitudes of a reconstructable point
            at each time in ``time_array`` that is older than the reconstruction time (ie, where ``time_array[i] >= to_time``).
            There are n rows for n reconstructable points.
        right_rlons : 2D array
            A 2D array with each row containing the **right** plate spreading history of longitudes of a reconstructable point
            at each time in ``time_array`` that is older than the reconstruction time (ie, where ``time_array[i] >= to_time``).
            There are n rows for n reconstructable points.
        right_rlats : 2D array
            A 2D array with each row containing the **right** plate spreading history of latitudes of a reconstructable point
            at each time in ``time_array`` that is older than the reconstruction time (ie, where ``time_array[i] >= to_time``).
            There are n rows for n reconstructable points.
        rtimes : 1D array
            Only provided if ``return_times`` is True.
            A 1D array with the times in ``time_array`` that are older than the reconstruction time (ie, where ``time_array[i] >= to_time``).
            The size of this array is the same as the number of columns in ``left_rlons`, ``left_rlats``, ``right_rlons` and ``right_rlats``.
        rate_of_motion : 2D array
            Only provided if ``return_rate_of_motion`` is True.
            The rate of plate motion (in cm/yr) for each time step between the times in ``time_array`` that are older than the
            reconstruction time (ie, where ``time_array[i] >= to_time``).
            The number of columns is one less than the number of columns in ``left_rlons`, ``left_rlats``, ``right_rlons` and ``right_rlats``.
            There are n rows for n reconstructable points.


        .. note::

            If ``max(time_array) <= time`` then there will be no history in the returned arrays
            (ie, the number of columns will be zero for each returned array, including ``rtimes`` and ``rate_of_motion`` if requested).

        Examples
        --------
        To access the latitudes and longitudes of each point's flowline:

        .. code-block:: python
            :linenos:

            lons = [...]
            lats = [...]
            gpts = gplately.Points(model, lons, lats)

            time_array = [0, 10, 20, 30, 40, 50]
            left_plate_ID=201
            right_plate_ID=701
            left_rlons, left_rlats, right_rlons, right_rlats = gpts.flowline(time_array, left_plate_ID, right_plate_ID)

            # Left flowline.
            for i in range(len(left_rlons)):
                current_left_lons = left_rlons[i]
                current_left_lats = left_rlats[i]

            # Right flowline.
            for i in range(len(right_rlons)):
                current_right_lons = right_rlons[i]
                current_right_lats = right_rlats[i]
        """
        # Create a flowline for each point that is *reconstructable*.
        reconstructable = self._reconstructable

        # When all points share a single initial time we can pass it straight through as a scalar
        # 'from_time' (the common, backward-compatible case).
        if np.isscalar(self._time):
            return self.plate_reconstruction.create_flowline(
                self.lons[reconstructable],
                self.lats[reconstructable],
                time_array,
                left_plate_id,
                right_plate_id,
                from_time=self.time,
                to_time=time,  # if None then defaults to 'self.time'
                anchor_plate_id=anchor_plate_id,
                return_times=return_times,
                return_rate_of_motion=return_rate_of_motion,
            )

        # Otherwise each point has its own initial time. 'create_flowline' only accepts a scalar
        # 'from_time', so we group points by unique initial time and call it once per group.
        # A common reconstruction time ('to_time') is required so that all groups produce the same
        # number of columns (see the 'time' parameter documentation above).
        if time is None:
            raise ValueError(
                "When 'Points' has per-point initial times, 'time' must be specified explicitly "
                "for flowline()."
            )

        # Note: 'self._time' is masked (alongside lons/lats) so it stays aligned.
        rec_lons = self.lons[reconstructable]
        rec_lats = self.lats[reconstructable]
        rec_times = self._time[reconstructable]  # type: ignore

        # No reconstructable points: delegate a single call (with a scalar 'from_time') so the
        # empty-output shape matches the scalar code path.
        if rec_lons.size == 0:
            return self.plate_reconstruction.create_flowline(
                rec_lons,
                rec_lats,
                time_array,
                left_plate_id,
                right_plate_id,
                from_time=time,
                to_time=time,
                anchor_plate_id=anchor_plate_id,
                return_times=return_times,
                return_rate_of_motion=return_rate_of_motion,
            )

        def create_flowline_for_group(group_indices, from_time):
            return self.plate_reconstruction.create_flowline(
                rec_lons[group_indices],
                rec_lats[group_indices],
                time_array,
                left_plate_id,
                right_plate_id,
                from_time=from_time,
                to_time=time,
                anchor_plate_id=anchor_plate_id,
                return_times=True,  # needed internally to size outputs / capture shared 'rtimes'
                return_rate_of_motion=return_rate_of_motion,
            )

        return self._reconstruct_paths_with_array_time(
            rec_times,
            rec_lons.size,
            4,  # left_rlons, left_rlats, right_rlons, right_rlats
            create_flowline_for_group,
            return_times,
            return_rate_of_motion,
        )

    def _get_dataframe(self):
        import geopandas as gpd

        data = dict()
        data["Longitude"] = self.lons
        data["Latitude"] = self.lats
        data["Plate_ID"] = self.plate_id
        for key in self.attributes:
            data[key] = self.attributes[key]

        return gpd.GeoDataFrame(data)

    def save(self, filename):
        """Saves the feature collection used in the Points object under a given filename to the current directory.

        The file format is determined from the filename extension.

        Parameters
        ----------
        filename : str
            Can be provided as a string including the filename and the file format needed.

        Returns
        -------
        Feature collection saved under given filename to current directory.
        """
        filename = str(filename)

        if filename.endswith((".csv", ".txt", ".dat")):
            df = self._get_dataframe()
            df.to_csv(filename, index=False)

        elif filename.endswith((".xls", ".xlsx")):
            df = self._get_dataframe()
            df.to_excel(filename, index=False)

        elif filename.endswith("xml"):
            df = self._get_dataframe()
            df.to_xml(filename, index=False)

        elif (
            filename.endswith(".gpml")
            or filename.endswith(".gpmlz")
            or filename.endswith(".shp")
        ):
            self.feature_collection.write(filename)

        else:
            raise ValueError(
                "Cannot save to specified file type. Use csv, gpml, shp or xls file extension."
            )

    def rotate_reference_frames(
        self,
        reconstruction_time,
        from_rotation_features_or_model=None,  # filename(s), or pyGPlates feature(s)/collection(s) or a RotationModel
        to_rotation_features_or_model=None,  # filename(s), or pyGPlates feature(s)/collection(s) or a RotationModel
        from_rotation_reference_plate=0,
        to_rotation_reference_plate=0,
        non_reference_plate=701,
        output_name=None,
        return_array=False,
        return_point_indices=False,
    ):
        """Reconstruct the points to ``reconstruction_time``, then rotate them from one plate model reference frame
        to another plate reconstruction model reference frame.

        The points are first reconstructed from their initial time(s) to present day using ``self.plate_reconstruction``
        (the plate reconstruction the initial points are defined in). They are then reconstructed from present day to
        ``reconstruction_time`` using the "from" rotation model (relative to ``from_rotation_reference_plate``), and finally
        rotated into the "to" reference frame (relative to ``to_rotation_reference_plate``) using the rotation that takes
        ``non_reference_plate`` from the "from" frame to the "to" frame.

        The "from" and "to" rotation models are assumed to use the same plate IDs as ``self.plate_reconstruction``.
        If a non-default rotation model or reference plate is specified then a warning is logged for any plate IDs
        that have no rotation at ``reconstruction_time`` (pyGPlates uses identity rotations for those, which gives wrong positions).

        As with :meth:`reconstruct`, only those points that are reconstructable (See :ref:`Notes <points-note>`) and that
        have ages greater than or equal to ``reconstruction_time`` are returned.
        So the number of returned points can be less than ``self.size``. Use ``return_point_indices`` to find out
        which points were returned.

        What is returned depends on ``return_array`` and ``return_point_indices``:

        * Both False: ``rotated_points`` (a single :class:`Points` object, not a tuple).
        * Only ``return_point_indices`` True: ``(rotated_points, point_indices)``.
        * Only ``return_array`` True: ``(rlons, rlats)``.
        * Both True: ``(rlons, rlats, point_indices)``.

        Parameters
        ----------
        reconstruction_time : float
            The time at which to rotate the reconstructed points.
        from_rotation_features_or_model : str/os.PathLike, list of str/os.PathLike, or instance of pygplates.RotationModel
            A filename, or a list of filenames, or a pyGPlates
            RotationModel object that defines the rotation model
            of the "from" reference frame. It is used to reconstruct the points from present day to ``reconstruction_time``.
            ``self.plate_reconstruction.rotation_model`` is default.
            Only None, or the ``self.plate_reconstruction.rotation_model`` object itself, counts as the default model.
            An equivalent model (eg, the same rotation files) is treated as a different model.
        to_rotation_features_or_model : str/os.PathLike, list of str/os.PathLike, or instance of pygplates.RotationModel
            A filename, or a list of filenames, or a pyGPlates
            RotationModel object that defines the rotation model
            of the "to" reference frame that the points are rotated into.
            ``self.plate_reconstruction.rotation_model`` is default (and, as with the "from" model, only None or that
            object itself counts as the default model).
            If it is not the default model then the returned :class:`Points` uses a new
            :class:`PlateReconstruction` with this rotation model (and the topologies and static polygons of
            ``self.plate_reconstruction``), with its anchor plate set to ``to_rotation_reference_plate``.
            The plate model (:py:attr:`PlateReconstruction.plate_model`) of ``self.plate_reconstruction`` is not carried over,
            since it describes the "from" model.
        from_rotation_reference_plate : int or None, default = 0
            The reference plate of the "from" reference frame (the anchor plate that the points are reconstructed relative to).
            Note that the default is plate 0, not ``self.anchor_plate_id``. If None then ``self.anchor_plate_id`` is used.
        to_rotation_reference_plate : int or None, default = 0
            The reference plate of the "to" reference frame (the anchor plate that the rotated points are relative to,
            and the anchor plate of the returned :class:`Points`).
            Note that the default is plate 0, not ``self.anchor_plate_id``. So, by default, the rotated points are relative to
            plate 0 (even if ``self.anchor_plate_id`` is non-zero). If None then ``self.anchor_plate_id`` is used.
        non_reference_plate : int, default = 701
            An arbitrary placeholder reference frame with which
            to define the "from" and "to" reference frames.
        output_name : str, default None
            Not yet implemented. Passing anything other than None raises ``NotImplementedError``.
        return_array : bool, default=False
            Return longitude and latitude arrays, in that order, rather than a
            :class:`Points` object. If ``return_point_indices`` is also True,
            append the point indices to the returned tuple.
        return_point_indices : bool, default=False
            Return the indices of the points that are rotated.
            Those points with an age less than ``reconstruction_time`` have not yet appeared at ``reconstruction_time``,
            and therefore are not rotated.
            These are indices into ``self.lons``, ``self.lats``, ``self.plate_id`` and ``self.age``.

        Returns
        -------
        rotated_points : :class:`Points`
            If ``return_array`` is False, return the rotated points in a :class:`Points` object.
        rlons, rlats : ndarray
            If ``return_array`` is True, return the longitude and latitude coordinate arrays of the rotated points.
        point_indices : ndarray
            If ``return_point_indices`` is True, return the indices of the returned points (that are rotated).
            This array is the same size as ``rlons`` and ``rlats`` (or size of ``rotated_points``).
            These are indices into ``self.lons``, ``self.lats``, ``self.plate_id`` and ``self.age``.
        """
        if output_name is not None:
            raise NotImplementedError("'output_name' parameter is not implemented")

        # A reference plate of None means our anchor plate
        # (as it did when the points were reconstructed using 'reconstruct()').
        if from_rotation_reference_plate is None:
            from_rotation_reference_plate = self.anchor_plate_id
        if to_rotation_reference_plate is None:
            to_rotation_reference_plate = self.anchor_plate_id

        # The "from" and "to" rotation models default to our rotation model.
        #
        # Note: A model is considered specified (non-default) only if it's not our rotation model.
        from_rotation_model_specified = (
            from_rotation_features_or_model is not None
            and from_rotation_features_or_model
            is not self.plate_reconstruction.rotation_model
        )
        to_rotation_model_specified = (
            to_rotation_features_or_model is not None
            and to_rotation_features_or_model
            is not self.plate_reconstruction.rotation_model
        )
        from_rotation_model = (
            _RotationModel(from_rotation_features_or_model)
            if from_rotation_model_specified
            else self.plate_reconstruction.rotation_model
        )
        if not to_rotation_model_specified:
            to_rotation_model = self.plate_reconstruction.rotation_model
        elif to_rotation_features_or_model is from_rotation_features_or_model:
            # Avoid loading the same rotation files again.
            to_rotation_model = from_rotation_model
        else:
            to_rotation_model = _RotationModel(to_rotation_features_or_model)

        # Create the pygplates.FiniteRotation that rotates
        # between the two reference frames.
        from_rotation = from_rotation_model.get_rotation(
            reconstruction_time,
            non_reference_plate,
            anchor_plate_id=from_rotation_reference_plate,
        )
        to_rotation = to_rotation_model.get_rotation(
            reconstruction_time,
            non_reference_plate,
            anchor_plate_id=to_rotation_reference_plate,
        )
        reference_frame_conversion_rotation = to_rotation * from_rotation.get_inverse()

        # Reconstruct the points to 'reconstruction_time' in the "from" reference frame.
        #
        # The points are first reconstructed from their initial time(s) to present day using our rotation model
        # (the model the initial points are defined in), and then from present day to 'reconstruction_time'
        # using the "from" rotation model (relative to the "from" reference plate).
        #
        # Note: Only the valid points are reconstructed (see 'reconstruct()'), so we also need their indices
        #       to keep the plate IDs and ages aligned with the rotated points.
        point_indices, lons, lats = self._reconstruct_valid_points(
            reconstruction_time,
            from_rotation_model,
            from_rotation_reference_plate,
        )

        # Warn about any plate IDs missing from the "from" or "to" rotation models
        # (pyGPlates uses identity rotations for them, so the rotated positions would be wrong).
        #
        # This is only done for a non-default rotation model or reference/non-reference plate. Our own rotation model
        # is used elsewhere (eg, 'reconstruct()') for the points' plate IDs without any warning.
        frame_plates_specified = (
            from_rotation_reference_plate != 0
            or to_rotation_reference_plate != 0
            or non_reference_plate != 701
        )
        point_plate_ids = np.unique(self.plate_id[point_indices])
        # The "from" model reconstructs the points (to 'reconstruction_time').
        self._warn_missing_rotations(
            "from",
            from_rotation_model,
            reconstruction_time,
            from_rotation_reference_plate,
            non_reference_plate,
            point_plate_ids if from_rotation_model_specified else None,
            from_rotation_model_specified or frame_plates_specified,
        )
        # The "to" model is only used for the points' plate IDs when the returned 'Points' is created
        # (since it reverse reconstructs the rotated points to present day using the "to" model).
        self._warn_missing_rotations(
            "to",
            to_rotation_model,
            reconstruction_time,
            to_rotation_reference_plate,
            non_reference_plate,
            (
                point_plate_ids
                if to_rotation_model_specified and not return_array
                else None
            ),
            to_rotation_model_specified or frame_plates_specified,
        )

        if point_indices.size > 0:
            # Rotate the reconstructed points to the other reference frame.
            input_points = _MultiPointOnSphere(
                (lat, lon) for lon, lat in zip(lons, lats)  # type: ignore
            )
            output_points = reference_frame_conversion_rotation * input_points

            out_lat_lon = output_points.to_lat_lon_array()
            out_lon = out_lat_lon[:, 1]
            out_lat = out_lat_lon[:, 0]
        else:
            # No points were reconstructed (and pyGPlates cannot create an empty multipoint).
            out_lon = np.empty(0)
            out_lat = np.empty(0)

        return_tuple = ()

        if return_array:
            return_tuple += out_lon, out_lat
        else:
            # The rotated points are in the "to" reference frame, so the returned 'Points' must use the "to" rotation model
            # (eg, its constructor reverse reconstructs the rotated points to present day using it).
            if to_rotation_model_specified:
                # Keep our topologies and static polygons (assumes the "to" model uses the same plate IDs).
                #
                # Note: Using 'type()' avoids importing the 'reconstruction' module (and keeps any subclass).
                rotated_plate_reconstruction = type(self.plate_reconstruction)(
                    to_rotation_model,
                    topology_features=self.plate_reconstruction.topology_features,
                    static_polygons=self.plate_reconstruction.static_polygons,
                    anchor_plate_id=to_rotation_reference_plate,
                )
            else:
                rotated_plate_reconstruction = self.plate_reconstruction

            rotated_points = self._subset(
                point_indices,
                out_lon,
                out_lat,
                reconstruction_time,
                to_rotation_reference_plate,
                rotated_plate_reconstruction,
            )
            return_tuple += (rotated_points,)

        if return_point_indices:
            return_tuple += (point_indices,)

        # Return tuple of objects (unless only a single object, eg, just a 'Points' object).
        if len(return_tuple) == 1:
            return return_tuple[0]
        else:
            return return_tuple

    @staticmethod
    def _warn_missing_rotations(
        model_name,
        rotation_model,
        time,
        reference_plate,
        non_reference_plate,
        plate_ids,
        check_frame,
    ):
        """Log a warning for plate IDs that have no rotation (relative to ``reference_plate``) at ``time``.

        pyGPlates uses an identity rotation for a missing plate ID, which would silently give wrong positions.

        If ``check_frame`` is True then ``non_reference_plate`` is checked (which also checks ``reference_plate``).
        If ``plate_ids`` is not None then those plate IDs are checked (unless the frame check already failed,
        in which case every plate ID would be missing and the frame warning is enough).
        """

        def has_rotation(plate_id):
            return (
                rotation_model.get_rotation(
                    time,
                    int(plate_id),
                    anchor_plate_id=reference_plate,
                    use_identity_for_missing_plate_ids=False,
                )
                is not None
            )

        if check_frame and not has_rotation(non_reference_plate):
            logger.warning(
                "rotate_reference_frames: the '%s' rotation model has no rotation for non-reference plate %s "
                "relative to reference plate %s at %s Ma, so the rotated positions will be wrong.",
                model_name,
                non_reference_plate,
                reference_plate,
                time,
            )
            return

        if plate_ids is not None:
            missing_plate_ids = [
                int(plate_id) for plate_id in plate_ids if not has_rotation(plate_id)
            ]
            if missing_plate_ids:
                logger.warning(
                    "rotate_reference_frames: the '%s' rotation model has no rotations for plate ID(s) %s "
                    "relative to reference plate %s at %s Ma, so pyGPlates uses identity rotations "
                    "and the positions of points with those plate IDs will be wrong.",
                    model_name,
                    missing_plate_ids,
                    reference_plate,
                    time,
                )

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

"""Geometry for moving the cells of a raster round the globe, for :class:`gplately.Raster`.

Each part of a raster (what is on one plate, say) has an index, 0 and up, and a rotation: a
:class:`pygplates.FiniteRotation`, at that index of a list.
"""

import numpy as np


def _rotation_matrix(rotation):
    lat, lon, angle = rotation.get_lat_lon_euler_pole_and_angle_degrees()
    from scipy.spatial.transform import Rotation

    lat, lon = np.radians(lat), np.radians(lon)
    axis = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
    return Rotation.from_rotvec(np.radians(angle) * axis).as_matrix()


def rotate_points(lons, lats, parts, rotations):
    """The longitudes (-180 to 180) and latitudes that points rotate to: each by the rotation
    of its part. The three are arrays of one shape."""
    shape = np.shape(lons)
    lons, lats = np.radians(np.ravel(lons)), np.radians(np.ravel(lats))
    parts = np.ravel(parts)
    points = np.stack(
        (np.cos(lats) * np.cos(lons), np.cos(lats) * np.sin(lons), np.sin(lats)),
        axis=-1,
    )
    # A part's points at a time: they are next to each other in this order.
    order = np.argsort(parts, kind="stable")
    different_parts, first = np.unique(parts[order], return_index=True)
    for part, of_part in zip(different_parts, np.split(order, first[1:])):
        points[of_part] = points[of_part] @ _rotation_matrix(rotations[part]).T
    return (
        np.degrees(np.arctan2(points[:, 1], points[:, 0])).reshape(shape),
        np.degrees(np.arcsin(np.clip(points[:, 2], -1.0, 1.0))).reshape(shape),
    )


def spacing_of(coords):
    """The spacing of evenly spaced longitudes or latitudes, or 1 degree if there is only one."""
    if len(coords) < 2:
        return 1.0
    return abs(float(coords[-1]) - float(coords[0])) / (len(coords) - 1)


def moved_axes(lons, lats, moved_segments, moved_poles):
    """The longitudes and latitudes of a raster that covers where parts of another have moved
    (step C of ``Raster._reconstruct_impl()``, which has an example).

    Its nodes continue those of the other raster (they are a whole number of its cells away),
    in the same order. It covers a few cells more than the parts, since they are only as good
    as their outlines: see `trimmed`.

    A region across the dateline is in one piece, with longitudes that go on past 180. The
    raster has all longitudes if the other has, if a part covers a pole once moved, or if no
    more than a few cells of them are left out.

    Parameters
    ----------
    lons, lats : 1-D arrays
        The longitudes and latitudes of the other raster's nodes, evenly spaced.
    moved_segments : tuple of 4 arrays
        The outlines of the parts, once moved: the start longitudes and latitudes, and the end
        longitudes and latitudes, of short segments.
    moved_poles : iterable of float
        Which of the poles (their latitudes, -90 and 90) a part covers once moved.

    Returns
    -------
    new_lons, new_lats : 1-D arrays
    all_the_way_round : bool
        Whether the raster has all longitudes.
    """
    lon_spacing, lat_spacing = spacing_of(lons), spacing_of(lats)
    start_lons, start_lats, end_lons, end_lats = moved_segments

    # From the lowest latitude to the highest.
    south = min(np.min(start_lats), np.min(end_lats), *moved_poles, 90.0)
    north = max(np.max(start_lats), np.max(end_lats), *moved_poles, -90.0)
    new_lats = _continued(np.min(lats), lat_spacing, south, north)
    new_lats = new_lats[np.abs(new_lats) <= 90.0 + 1e-6 * lat_spacing]

    # All longitudes but the widest gap between those of the segments, going round the circle.
    # Nothing goes there, so starting after it leaves the region in one piece: the dateline is
    # nowhere special in it. (A segment covers the longitudes from one end of it to the other,
    # which can be far apart near a pole. So the gaps between points are not enough.)
    across = np.mod(end_lons - start_lons + 180.0, 360.0) - 180.0
    starts = np.mod(start_lons + np.minimum(across, 0.0), 360.0)
    order = np.argsort(starts)
    starts, ends = starts[order], (starts + np.abs(across))[order]
    # The furthest that those before each go, and those that go on past 360.
    ends_before = np.maximum.accumulate(np.append(np.max(ends) - 360.0, ends[:-1]))
    gaps = starts - ends_before
    widest = int(np.argmax(gaps))

    all_the_way_round = (
        360.0 - (np.max(lons) - np.min(lons)) <= 1.01 * lon_spacing
        or len(moved_poles) > 0
        or gaps[widest] <= (2 * _SPARE_CELLS + 2) * lon_spacing
    )
    if all_the_way_round:
        new_lons = _all_longitudes(lons, lon_spacing)
    else:
        west = starts[widest]
        new_lons = _continued(
            np.min(lons), lon_spacing, west, west + 360.0 - gaps[widest]
        )

    if lons[0] > lons[-1]:
        new_lons = new_lons[::-1]
    if lats[0] > lats[-1]:
        new_lats = new_lats[::-1]
    return new_lons, new_lats, all_the_way_round


# How many cells more than the region that it is for `moved_axes` covers, on each side.
_SPARE_CELLS = 2


def _continued(node, spacing, lowest, highest):
    """The nodes from `lowest` to `highest`, and `_SPARE_CELLS` more on either side, in
    increasing order, that are a whole number of `spacing` from `node`."""
    first = np.floor((lowest - node) / spacing) - _SPARE_CELLS
    last = np.ceil((highest - node) / spacing) + _SPARE_CELLS
    return node + spacing * np.arange(first, last + 1)


def _all_longitudes(lons, spacing):
    """Longitudes all the way round, that continue `lons`: those themselves if they are."""
    if 360.0 - (np.max(lons) - np.min(lons)) <= 1.01 * spacing:
        return np.sort(lons)
    earliest = 0.0 if np.max(lons) > 180.0 else -180.0
    node = np.min(lons)
    first = node + spacing * np.ceil((earliest - node) / spacing - 1e-6)
    # As many as leave no more than a cell between the last and the first.
    rounding = 1e-2
    all_lons = first + spacing * np.arange(int(np.ceil(360.0 / spacing - rounding)))
    if (
        abs(first - earliest) <= rounding * spacing
        and abs(all_lons[-1] + spacing - (first + 360.0)) <= rounding * spacing
    ):
        # With the meridian they start at again at the end, as -180 to 180 or 0 to 360 have.
        all_lons = np.append(all_lons, first + 360.0)
    return all_lons


def trimmed(new_lons, new_lats, all_the_way_round, rows, columns, lons):
    """(Step E.) What `moved_axes` returned without the rows and columns around the edges that turned out
    to have nothing in them, given the rows and columns of the nodes that have something.

    Returns ``(new_lons, new_lats, row_slice, column_slice)``. The longitudes start between -180
    and 180 if those of the other raster, `lons`, do not go past 180, and between 0 and 360
    otherwise. (But a turn before that, if they would go on past 360.)
    """

    def from_first_to_last(indices, size):
        first, last = int(np.min(indices)), int(np.max(indices))
        if first == last and size > 1:
            # Two at least, so that there is a spacing.
            first, last = (first, last + 1) if last + 1 < size else (first - 1, last)
        return slice(first, last + 1)

    row_slice = from_first_to_last(rows, len(new_lats))
    if all_the_way_round:
        return new_lons, new_lats[row_slice], row_slice, slice(None)

    column_slice = from_first_to_last(columns, len(new_lons))
    new_lons = new_lons[column_slice]
    earliest = 0.0 if np.max(lons) > 180.0 else -180.0
    rounding = 1e-6 * spacing_of(lons)
    turns = np.floor((np.min(new_lons) - earliest + rounding) / 360.0)
    if np.max(new_lons) - 360.0 * turns > 360.0 + rounding:
        turns += 1
    # (Exactly those of the other raster, if it did not move by a turn.)
    if turns != 0:
        new_lons = new_lons - 360.0 * turns
    return new_lons, new_lats[row_slice], row_slice, column_slice

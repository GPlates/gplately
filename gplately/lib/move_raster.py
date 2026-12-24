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


def in_or_near(lons, lats, edges, distance):
    """Which points are in a rectangle of longitude and latitude, or no further than `distance`
    degrees from it. Some that are a little further are too, and never fewer.

    `edges` are its west, east, south and north edges, with its longitudes on any turn.
    """
    west, east, south, north = edges
    # How far `distance` goes in longitude, at the latitude of each point: all the way round, if
    # as far as a pole.
    reaches = np.full(np.shape(lats), 180.0)
    below_pole = np.abs(lats) + distance < 89.9
    reaches[below_pole] = np.degrees(
        np.arcsin(np.sin(np.radians(distance)) / np.cos(np.radians(lats[below_pole])))
    )
    from_west = np.mod(lons - (west - reaches), 360.0)
    return (
        (lats >= south - distance)
        & (lats <= north + distance)
        & ((from_west <= east - west + 2.0 * reaches) | (from_west > 360.0 - 1e-9))
    )


def widest_gap(is_used):
    """The longest run of False in a sequence that goes round in a circle, as the index after it
    and its length. (The first and 0 if there is none.)"""
    used = np.flatnonzero(is_used)
    gaps = np.diff(used, prepend=used[-1] - len(is_used)) - 1
    widest = int(np.argmax(gaps))
    return (int(used[widest]), int(gaps[widest])) if gaps[widest] > 0 else (0, 0)


def nodes_within(lons, lats, window):
    """The nodes that continue those of a raster with these `lons` and `lats` (they are a whole
    number of its cells away, and in the same order) over a window: its west, east, south and
    north edges. All longitudes, if the window or the raster goes all the way round."""
    lon_spacing, lat_spacing = spacing_of(lons), spacing_of(lats)
    west, east, south, north = window
    new_lats = _continued(np.min(lats), lat_spacing, south, north)
    new_lats = new_lats[np.abs(new_lats) <= 90.0 + 1e-6 * lat_spacing]
    if east - west >= 360.0 - 1e-6 or goes_all_the_way_round(lons):
        new_lons = _all_longitudes(lons, lon_spacing)
    else:
        new_lons = _continued(np.min(lons), lon_spacing, west, east)
    if lons[0] > lons[-1]:
        new_lons = new_lons[::-1]
    if lats[0] > lats[-1]:
        new_lats = new_lats[::-1]
    return new_lons, new_lats


def goes_all_the_way_round(lons):
    """Whether evenly spaced longitudes do, to within a cell."""
    return 360.0 - (np.max(lons) - np.min(lons)) <= 1.01 * spacing_of(lons)


def _continued(node, spacing, lowest, highest):
    """The nodes from `lowest` to `highest`, and one more on either side, in increasing order, that
    are a whole number of `spacing` from `node`."""
    first = np.floor((lowest - node) / spacing) - 1
    last = np.ceil((highest - node) / spacing) + 1
    return node + spacing * np.arange(first, last + 1)


def _all_longitudes(lons, spacing):
    """Longitudes all the way round, that continue `lons`: those themselves if they are."""
    if goes_all_the_way_round(lons):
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


def fitted(new_lons, new_lats, rows, columns, lons):
    """The part of a raster that has something in it, given its longitudes and latitudes
    (`new_lons` and `new_lats`, from `nodes_within`), and the `rows` and `columns` of the nodes
    that have something: from the first row to the last, and all columns but the widest gap
    between them, going round the circle.

    Starting after the gap leaves a region in one piece: the dateline is nowhere special in it.
    It is on longitudes that start between -180 and 180 if those of the raster that moved, `lons`,
    do not go past 180, and between 0 and 360 otherwise. (But a turn before that, if they would
    go on past 360.) If that raster goes all the way round, so does this.

    Returns ``(lons, lats, rows, columns)``: those of the part, and where in it each node is.
    """
    first_row, last_row = _two_at_least(np.min(rows), np.max(rows), len(new_lats))
    new_lats, rows = new_lats[first_row : last_row + 1], rows - first_row
    if goes_all_the_way_round(lons):
        return new_lons, new_lats, rows, columns

    spacing = spacing_of(new_lons)
    direction = 1.0 if new_lons[0] <= new_lons[-1] else -1.0
    turn = int(round(360.0 / spacing))  # in columns
    is_used = np.zeros(len(new_lons), dtype=bool)
    is_used[columns] = True
    if goes_all_the_way_round(new_lons):
        if abs(turn * spacing - 360.0) > 1e-3 * spacing:
            return new_lons, new_lats, rows, columns  # none is a turn from another
        # (The first may be there again at the end.)
        is_used = np.logical_or.reduceat(
            np.append(is_used, np.zeros(2 * turn - len(is_used), dtype=bool)).reshape(
                2, turn
            ),
            [0],
            axis=0,
        )[0]
        start, gap = widest_gap(is_used)
        if gap == 0:
            return new_lons, new_lats, rows, columns
        first_column, last_column = _two_at_least(
            start, start + turn - gap - 1, 2 * turn
        )
        new_lons = new_lons[0] + direction * spacing * np.arange(
            first_column, last_column + 1
        )
        columns = np.mod(columns - first_column, turn)
    else:
        first_column, last_column = _two_at_least(
            np.min(columns), np.max(columns), len(new_lons)
        )
        new_lons = new_lons[first_column : last_column + 1]
        columns = columns - first_column

    earliest = 0.0 if np.max(lons) > 180.0 else -180.0
    rounding = 1e-6 * spacing
    turns = np.floor((np.min(new_lons) - earliest + rounding) / 360.0)
    if np.max(new_lons) - 360.0 * turns > 360.0 + rounding:
        turns += 1
    if turns != 0:
        new_lons = new_lons - 360.0 * turns
    return new_lons, new_lats, rows, columns


def _two_at_least(first, last, size):
    """The first and last index, one further apart if they are the same (and there are two), so
    that there is a spacing."""
    first, last = int(first), int(last)
    if first == last and size > 1:
        return (first, last + 1) if last + 1 < size else (first - 1, last)
    return first, last

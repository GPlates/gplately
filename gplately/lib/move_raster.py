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

"""Geometry for moving the cells of a raster round the globe, and for drawing them, for
:class:`gplately.Raster`.

Each part of a raster (what is on one plate, say) has an index, 0 and up, and a rotation: a
:class:`pygplates.FiniteRotation`, at that index of a list.
"""

import numpy as np


def _rotation_matrix(rotation):
    from scipy.spatial.transform import Rotation

    lat, lon, angle = rotation.get_lat_lon_euler_pole_and_angle_degrees()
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
    number of its cells away, on the turn of its longitudes that is nearest, and in the same
    order), and are in a window: its west, east, south and north edges. All longitudes, if the
    window or the raster goes all the way round."""
    west, east, south, north = window
    new_lats = _between(lats, max(south, -90.0), min(north, 90.0))
    if east - west < 360.0 - 1e-6 and not goes_all_the_way_round(lons):
        # (From the turn of `lons` that is nearest to the window: those of another are not a whole
        # number of cells away, if the spacing does not divide 360 degrees.)
        middle = 0.5 * (np.min(lons) + np.max(lons))
        turns = np.round((0.5 * (west + east) - middle) / 360.0)
        new_lons = _between(lons + 360.0 * turns, west, east)
        if len(new_lons) == 0 or not goes_all_the_way_round(new_lons, spacing_of(lons)):
            return new_lons, new_lats
    new_lons = _all_longitudes(lons, spacing_of(lons))
    return new_lons if lons[0] <= lons[-1] else new_lons[::-1], new_lats


def goes_all_the_way_round(lons, spacing=None):
    """Whether evenly spaced longitudes do, to within a cell."""
    spacing = spacing_of(lons) if spacing is None else spacing
    return 360.0 - (np.max(lons) - np.min(lons)) <= 1.01 * spacing


def _between(coords, lowest, highest):
    """The nodes from `lowest` to `highest` that are a whole number of cells from `coords`, in
    the same order."""
    spacing, node, rounding = spacing_of(coords), np.min(coords), 1e-6
    first = np.ceil((lowest - node) / spacing - rounding)
    last = np.floor((highest - node) / spacing + rounding)
    nodes = node + spacing * np.arange(first, last + 1)
    return nodes if coords[0] <= coords[-1] else nodes[::-1]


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


def evenly_spaced_nodes(coords, is_longitude):
    """How to draw the longitudes or latitudes of a raster that are not evenly spaced, as those of
    an image and of a grid of GMT are.

    Returns the index of the row or column that each of some evenly spaced nodes takes its values
    from, and their coordinates: in the same order as `coords`, from one edge of the raster to the
    other (or all the way round), and close enough together for its narrowest cells. Or None and
    `coords`, if those can be drawn as they are.

    A raster reaches a pole that is less than a cell from its last row, as it does if it is
    sampled. So Gaussian latitudes, which are as good as evenly spaced, are not drawn as they are.
    """
    from ..grids._grids import _is_evenly_spaced

    coords = np.asarray(coords, dtype=float)
    if len(coords) < 2:
        return None, coords
    if coords[0] > coords[-1]:
        index, nodes = evenly_spaced_nodes(coords[::-1], is_longitude)
        if index is not None:
            index = len(coords) - 1 - index[::-1]
        return index, nodes[::-1]
    # A cell goes half way to the next node on either side.
    steps = np.diff(coords)
    first, last = coords[0] - 0.5 * steps[0], coords[-1] + 0.5 * steps[-1]
    is_round = is_longitude and goes_all_the_way_round(coords)
    is_short_of_a_pole = False
    if is_round:
        to_first = max(coords[0] + 360.0 - coords[-1], 0.0)
        first, last = coords[0] - 0.5 * to_first, coords[-1] + 0.5 * to_first
    elif not is_longitude:
        # (But for a tenth of a cell, that is not worth it.)
        is_short_of_a_pole = (
            0.1 * steps[0] < first + 90.0 < 0.499 * steps[0]
            or 0.1 * steps[-1] < 90.0 - last < 0.499 * steps[-1]
        )
        first = -90.0 if first + 90.0 < 0.499 * steps[0] else first
        last = 90.0 if 90.0 - last < 0.499 * steps[-1] else last
    if _is_evenly_spaced(coords) and not is_short_of_a_pole:
        return None, coords
    # Two for its narrowest cell, or up to eight if that is not many. But no more than is worth
    # drawing, if some cells are very narrow.
    cells = (last - first) / steps.min()
    size = min(max(2.0 * cells, min(8.0 * cells, 1500)), max(4000, 4 * len(coords)))
    size = int(np.ceil(size)) + 1
    nodes = np.linspace(first, last, size)
    index = np.searchsorted(coords[:-1] + 0.5 * steps, nodes)
    if is_round:
        index[-1] = index[0]  # (the same meridian)
    return index, nodes


def fitted(new_lons, new_lats, rows, columns, lons, lats):
    """The part of a raster that has something in it, given its longitudes and latitudes
    (`new_lons` and `new_lats`, from `nodes_within`), the `rows` and `columns` of the nodes that
    have something, and the `lons` and `lats` of the raster that moved. It is from the first row
    to the last, and all columns but the widest gap between them, going round the circle. (Or
    from the first to the last, if the spacing does not divide 360 degrees: then no column is a
    turn from another.)

    Starting after the gap leaves a region in one piece: the dateline is nowhere special in it.
    It is on longitudes that start between -180 and 180 if `lons` do not go past 180, and
    between 0 and 360 otherwise. (But a turn before that, if they would go on past 360.) If
    `lons` go all the way round, so does this.

    Returns ``(lons, lats, rows, columns)``: those of the part, and where in it each node is.
    """
    # (Two rows and columns at least, so that they have a spacing.)
    step = spacing_of(lats) * (1.0 if lats[0] <= lats[-1] else -1.0)
    first, last = int(np.min(rows)), int(np.max(rows))
    if first == last:
        beyond_a_pole = abs(new_lats[0] + step * (last + 1)) > 90.0 + 1e-6 * abs(step)
        first, last = (first - 1, last) if beyond_a_pole else (first, last + 1)
    new_lats, rows = _from_first_to_last(new_lats, step, first, last), rows - first
    if goes_all_the_way_round(lons):
        return new_lons, new_lats, rows, columns

    spacing = spacing_of(lons)
    step = spacing * (1.0 if lons[0] <= lons[-1] else -1.0)
    turn = int(round(360.0 / spacing))  # in columns
    if abs(turn * spacing - 360.0) <= 1e-3 * spacing:
        # Counted from the first column of the raster that moved, so that which gap is the
        # widest does not depend on where these start, if there are two.
        offset = int(round((new_lons[0] - lons[0]) / step))
        is_used = np.zeros(turn, dtype=bool)
        is_used[np.mod(columns + offset, turn)] = True
        first, gap = widest_gap(is_used)
        if gap == 0:
            return new_lons, new_lats, rows, columns
        last = first + turn - gap - 1
        columns = np.mod(columns + offset - first, turn)
        first, last = first - offset, last - offset
    else:
        first, last = int(np.min(columns)), int(np.max(columns))
        columns = columns - first
    if first == last:
        last += 1
    new_lons = _from_first_to_last(new_lons, step, first, last)

    earliest = 0.0 if np.max(lons) > 180.0 else -180.0
    rounding = 1e-6 * spacing
    turns = np.floor((np.min(new_lons) - earliest + rounding) / 360.0)
    if np.max(new_lons) - 360.0 * turns > 360.0 + rounding:
        turns += 1
    if turns != 0:
        new_lons = new_lons - 360.0 * turns
    return new_lons, new_lats, rows, columns


def _from_first_to_last(coords, step, first, last):
    """The coordinates from one index of `coords` (which are `step` apart) to another, either of
    which can be beyond them."""
    if first >= 0 and last < len(coords):
        return coords[first : last + 1]
    return coords[0] + step * np.arange(first, last + 1)

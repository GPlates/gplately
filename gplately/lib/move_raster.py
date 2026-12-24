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

Each part of a raster (such as the cells on one plate) has an index, 0 and up, and a rotation:
a :class:`pygplates.FiniteRotation`, at that index of a list. A part of -1 is none of them.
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
    of its part (none of which is -1). The three are arrays of one shape."""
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


def moved_axes(lons, lats, parts, rotations, moved_poles):
    """The longitudes and latitudes of a raster that covers where the cells of another go.

    Its nodes continue those of the other raster (they are a whole number of its cells away),
    in the same order, over the region its cells move to. A region across the dateline is in
    one piece, with longitudes that go on past 180 (or before 0, for a raster on longitudes of
    0 to 360). A raster that goes all the way round, or that covers a pole once moved, has all
    longitudes.

    Parameters
    ----------
    lons, lats : 1-D arrays
        The longitudes and latitudes of the raster's nodes, evenly spaced.
    parts : 2-D array of int
        The part that each node is in, or -1 if it is in none and so goes nowhere. At least
        one node is in a part.
    rotations : list of pygplates.FiniteRotation
        The rotation of each part.
    moved_poles : iterable of float
        Which of the poles (their latitudes, -90 and 90) a cell moves to.
    """
    lon_spacing, lat_spacing = (abs(x[-1] - x[0]) / (len(x) - 1) for x in (lons, lats))

    # Where do the cells go? (Step B of Raster._reconstruct_impl(), which has an example.) Each
    # part moves rigidly, so none of its cells goes further than those along its edges do.
    # Those are the ones beside another part, or none: rotate their corners.
    padded = np.pad(parts, 1, constant_values=-1)
    beside_another = np.zeros(parts.shape, dtype=bool)
    for neighbours in (
        padded[:-2, 1:-1],
        padded[2:, 1:-1],
        padded[1:-1, :-2],
        padded[1:-1, 2:],
    ):
        beside_another |= neighbours != parts
    rows, columns = np.nonzero(beside_another & (parts != -1))
    corner_lons = (
        lons[columns]
        + np.multiply.outer([-0.5, 0.5, -0.5, 0.5], lon_spacing)[:, np.newaxis]
    )
    corner_lats = (
        lats[rows]
        + np.multiply.outer([-0.5, -0.5, 0.5, 0.5], lat_spacing)[:, np.newaxis]
    )
    moved_lons, moved_lats = rotate_points(
        corner_lons,
        np.clip(corner_lats, -90.0, 90.0),
        np.broadcast_to(parts[rows, columns], corner_lons.shape),
        rotations,
    )

    # What nodes cover that? (Step C.) From the lowest latitude to the highest...
    south = min(np.min(moved_lats), *moved_poles, 90.0)
    north = max(np.max(moved_lats), *moved_poles, -90.0)
    new_lats = _continued(np.min(lats), lat_spacing, south, north)
    new_lats = new_lats[np.abs(new_lats) <= 90.0 + 1e-6 * lat_spacing]

    # ...and all longitudes but the widest gap between them, going round the circle. The gap is
    # where nothing goes, so starting after it leaves the region in one piece: the dateline is
    # nowhere special in it.
    around = np.sort(np.mod(moved_lons, 360.0), axis=None)
    gaps = np.diff(around, append=around[0] + 360.0)
    widest = int(np.argmax(gaps))
    all_the_way_round = 360.0 - abs(lons[-1] - lons[0]) <= 1.01 * lon_spacing
    if all_the_way_round or len(moved_poles) > 0 or gaps[widest] <= 1.01 * lon_spacing:
        new_lons = _all_longitudes(lons, lon_spacing)
    else:
        west = around[(widest + 1) % around.size]
        # Starting from -180 to 180 for a raster on those, and 0 to 360 for one on those (but
        # before 0, if it would go on past 360).
        earliest = 0.0 if np.max(lons) > 180.0 else -180.0
        west -= 360.0 * np.floor((west - earliest) / 360.0)
        east = west + 360.0 - gaps[widest]
        if east > 360.0:
            west, east = west - 360.0, east - 360.0
        new_lons = _continued(np.min(lons), lon_spacing, west, east)

    if lons[0] > lons[-1]:
        new_lons = new_lons[::-1]
    if lats[0] > lats[-1]:
        new_lats = new_lats[::-1]
    return new_lons, new_lats


def _continued(node, spacing, lowest, highest):
    """The nodes from `lowest` to `highest`, in increasing order, that are a whole number of
    `spacing` from `node`: two at least, so a little beyond them if need be."""
    first = (lowest - node) / spacing
    last = (highest - node) / spacing
    rounding = 1e-6
    first_within, last_within = np.ceil(first - rounding), np.floor(last + rounding)
    if last_within - first_within < 1:
        first_within, last_within = np.floor(first), np.ceil(last)
        if last_within - first_within < 1:
            last_within += 1
    return node + spacing * np.arange(first_within, last_within + 1)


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

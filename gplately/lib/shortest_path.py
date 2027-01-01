#
#    Copyright (C) 2017-2026 The University of Sydney, Australia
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

"""Shortest-distance path, around geometry obstacles, from source geometries to a target.

A port of EarthByte's `predicting-sediment-thickness
<https://github.com/EarthByte/predicting-sediment-thickness>`__ ``shortest_path.py``, used by
:mod:`gplately.grids.distance_grids` (`gplately#445
<https://github.com/GPlates/gplately/issues/445>`__) to route distances *around* continents
(rather than a great-circle straight line) when a straight line would otherwise cut through
land -- see that module's ``continent_obstacle_features`` argument, and its docstring for why
this matters.

Obstacles can be both polygons and polylines. Paths cannot go into the interior of polygons; if
a source (or target) geometry is entirely inside an obstacle polygon, the closest points on the
polygon's outline are used instead.

Example
-------
::

    grid = Grid(subdivision_depth=6)  # a spacing of (90 / 2^6) = 1.40625 degrees

    obstacle_grid = grid.create_obstacle_grid(obstacle_geometries)

    # Distances from every non-obstacle grid node to the nearest source geometry,
    # routed around the obstacles.
    distance_grid = obstacle_grid.create_distance_grid(source_geometries)

    distance_radians = distance_grid.shortest_distance(target_geometry)
    if distance_radians is not None:
        distance_km = distance_radians * pygplates.Earth.mean_radius_in_kms
    else:
        # Target is unreachable from every source (completely blocked by obstacles), or
        # exceeded an optional distance threshold.
        ...

    # Many target points at once (much faster than one at a time): an array of distances,
    # NaN where 'shortest_distance()' would return None.
    distances_radians = distance_grid.shortest_distances(target_points)

Implementation
--------------
A :class:`Grid` is a fixed lon/lat mesh of points that doubles as a graph: each grid node is
connected to its ~16 nearest neighbours. An :class:`ObstacleGrid` removes nodes that fall inside an obstacle polygon, and
removes any node-to-neighbour edge that crosses an obstacle outline -- so paths through the
remaining graph can never cross an obstacle. A :class:`DistanceGrid` then runs Dijkstra's
algorithm from a set of source geometries across that graph, giving every remaining grid node
its shortest obstacle-respecting distance to the nearest source; :meth:`DistanceGrid.shortest_distance`
looks up (and locally interpolates) an arbitrary target point's distance from that precomputed
grid.

A grid is built once and then given new obstacles and sources many times (once per time step,
in :mod:`gplately.grids.distance_grids`), so what does not depend on the obstacles is worked out
when the grid is built and kept in arrays: where the nodes are, which nodes are neighbours, and
the edge between each two neighbours (its length, and its great circle). The work that is left
for each set of obstacles is done on whole arrays at once, with pyGPlates still deciding
everything that is close:

- *Which nodes are inside an obstacle polygon*: pyGPlates is asked about each node that is
  within a polygon's bounding circle.
- *Which edges cross an obstacle outline* is decided here rather than by pyGPlates, for all the
  edges near all the obstacles' line segments together (``_classify_crossings()``). Two arcs
  that clearly cross, or are clearly apart, need no more than the signs of a few dot products.
  The few that come within ``_CROSSING_MARGIN`` of touching are too close to call that way,
  and those are put to pyGPlates, an edge and an obstacle geometry at a time -- so an edge is
  blocked precisely when pyGPlates says it touches an obstacle.
- *Which nodes are next to each source* (where paths start) are found for all the sources
  together, and pyGPlates measures the distance of each from its source.
- *Dijkstra's algorithm* is SciPy's, on the edges that are left.
- *Distances of target points* (``DistanceGrid.shortest_distances()``) are interpolated for
  all the points together, with the arithmetic that pyGPlates does for one point; a point too
  close to a node, a pole, or a row or column of nodes for that arithmetic to be relied on is
  left to pyGPlates.

A quad tree of the grid's nodes (for fast spatial queries) serves the targets that are not
points, and is built only if there is one.

Keeping the results the same
----------------------------
The arrays are there for speed only: every distance should be what pyGPlates would work out by
itself, node by node and edge by edge (the distance grids were compared, to the last bit, with
those of the module before it worked on arrays). A change should keep these rules:

- *pyGPlates decides whatever it might decide differently.* Two arcs closer than
  ``_CROSSING_MARGIN`` are put to pyGPlates (seven times its own 1.4e-6 radians, within which
  it calls geometries touching). Whether a node is inside a polygon is asked of pyGPlates for
  every node in the polygon's bounding circle, widened by more than that tolerance (for every
  node, if the polygon is wider than ``_WIDE_POLYGON_COSINE`` allows). A target point that
  ``_UNSURE_DISTANCE`` or ``_UNSURE_GRID_POSITION`` puts in doubt goes to
  ``shortest_distance()``, which asks pyGPlates.
- *Lengths come from pyGPlates*: each edge's, and each source's distance from the nodes next to
  it. Dijkstra's sums of them do not depend on the order in which nodes are visited.
- *The one distance worked out here* is a target point's from its nearest nodes, with NumPy's
  ``arccos`` (in ``shortest_distances()``). It is pyGPlates's where NumPy rounds an inverse
  cosine as the C library does, and can differ in its last bit where it does not.

``tests-dir/pytestcases/test_12_paleobathymetry.py`` pins these against pyGPlates and
straightforward reference code, among them
``test_arcs_are_classified_as_crossing_or_apart_only_when_pygplates_agrees``,
``test_obstacle_grid_is_what_pygplates_finds_node_by_node``,
``test_distance_grid_is_dijkstra_from_the_nodes_next_to_each_source``,
``test_shortest_distances_of_many_points_are_those_of_each_point`` and
``test_routed_distances_around_a_wall_are_the_known_ones`` (whose values are from before the
module worked on arrays).
"""

import math
import numbers
from itertools import chain

import numpy as np
import pygplates
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree

__all__ = ["Grid", "ObstacleGrid", "DistanceGrid"]


# Where a node's neighbours are, as (latitude index, longitude index) offsets from it, in the
# order 'Grid.get_neighbour_grid_nodes()' returns them: the nearest and second nearest to the
# left, then to the right, then the nearest below and above. It is a 5x5 pattern without its
# corners, its middle row and column (apart from the nearest) and the node itself. Longitudes
# wrap around the dateline; a neighbour beyond the bottom or top row of nodes does not exist.
_NEIGHBOUR_OFFSETS = (
    (0, -1),
    (-1, -1),
    (-1, -2),
    (-2, -1),
    (1, -1),
    (1, -2),
    (2, -1),
    (0, 1),
    (-1, 1),
    (-1, 2),
    (-2, 1),
    (1, 1),
    (1, 2),
    (2, 1),
    (-1, 0),
    (1, 0),
)

# An edge is blocked if 'pygplates.GeometryOnSphere.distance()' between it and an obstacle is
# zero. This threshold is passed to that function for efficiency: it is arbitrarily small since
# only a zero distance (an intersection) is of interest.
_INTERSECTION_DISTANCE_THRESHOLD = 1e-4

# How far apart (radians, about 64 m) two arcs must be -- or, if they cross, how far the ends
# of each must be from the other's great circle -- for '_classify_crossings()' to decide for
# itself whether they touch. pyGPlates 1.1 gives a distance of exactly zero to geometries that
# cross and also to geometries within about 1.4e-6 radians (9 m) of each other (it compares
# the cosines of distances to within 1e-12), so this margin leaves a factor of seven between
# what is decided here and anything pyGPlates might decide differently.
_CROSSING_MARGIN = 1e-5

# In '_classify_crossings()', arcs not decided by which side of each other's great circles
# their ends are on are apart if every end is at least this far (radians) from the other arc.
_CLEAR_DISTANCE = 1e-4

# An obstacle arc shorter than this (radians, about 0.6 m) has no reliable great circle.
_SHORT_ARC = 1e-7

# An obstacle arc at least 60 degrees long (the cosine of its length is less than this) is
# never called apart on the distances of its ends alone: see '_classify_crossings()'.
_LONG_ARC_COSINE = 0.5

# For testing against a grid's edges, obstacle arcs are gathered into groups no longer than
# about this many grid spacings (and longer arcs divided into pieces no longer than it), this
# many groups at a time, which bounds the memory used while testing them.
_GROUP_GRID_SPACINGS = 0.5
_GROUPS_PER_BATCH = 1 << 15

# The edges near an obstacle are looked up in trees, each with one search radius. An edge can
# be anything up to sqrt(5) grid spacings long (and much shorter near the poles), so there is
# a tree for the edges in each of these ranges of length, as fractions of the longest edge: the
# search for short edges is then not as wide as the longest edge needs.
_EDGE_LENGTH_CLASSES = (0.23, 0.46, 0.65, 0.84, 1.0)

# A grid's edges are worked out this many at a time.
_EDGES_PER_BATCH = 1 << 17

# pyGPlates treats numbers within 1e-12 of each other as equal, in a few places that matter
# here: two points whose dot product is within that of one are no distance apart, and a point
# whose x and y are both within that of zero (it is at a pole) has a longitude of zero. The
# arithmetic of 'Grid._nearest_grid_nodes_of_points()' does not reproduce that. It leaves any
# point within a hundred times that of such a case to pyGPlates, as it does a point whose
# position among the rows and columns of nodes is this close to changing its nearest nodes.
_UNSURE_DISTANCE = 1e-10
_UNSURE_GRID_POSITION = 1e-9

# A polygon whose bounding circle is wider than this (the cosine of 75 degrees) is tested
# against every node rather than those in the circle: a polygon can then cover so much of the
# globe that its inside need not be within the circle.
_WIDE_POLYGON_COSINE = math.cos(math.radians(75))


def _points_to_xyz(points):
    """An (N, 3) array of the unit vectors of a sequence of ``pygplates.PointOnSphere``."""
    return np.fromiter(
        chain.from_iterable(map(pygplates.PointOnSphere.to_xyz, points)),
        dtype=np.float64,
        count=3 * len(points),
    ).reshape(-1, 3)


def _dot(a, b):
    """Row-wise dot products of two (N, 3) arrays, summed as pyGPlates sums them.

    The terms are added in the order x, y, z -- not as ``numpy.einsum`` or ``numpy.dot`` would
    -- so that this is the same number, to the last bit, as the dot product pyGPlates takes
    the inverse cosine of for the distance between two points.
    """
    return a[:, 0] * b[:, 0] + a[:, 1] * b[:, 1] + a[:, 2] * b[:, 2]


def _same_side(side0, side1):
    """Whether both ends of an arc are on the same side of a great circle, clear of it by
    `_CROSSING_MARGIN`, given the (signed, sine of the) distance of each end from it."""
    return ((side0 > _CROSSING_MARGIN) & (side1 > _CROSSING_MARGIN)) | (
        (side0 < -_CROSSING_MARGIN) & (side1 < -_CROSSING_MARGIN)
    )


def _distance_point_to_arc(point, arc_start, arc_end, arc_normal):
    """A lower bound on the distance (radians) of each point from an arc with a reliable
    great circle (unit `arc_normal`), and very nearly the distance where that is small.
    (N, 3) arrays.
    """
    # Where the nearest position on the great circle is on the arc, that is the nearest
    # position on the arc (and the sine of its distance is at most its distance). Elsewhere the
    # nearest end of the arc is (and the chord to it is shorter than the arc to it).
    nearest_is_on_arc = (_dot(np.cross(arc_start, point), arc_normal) >= 0) & (
        _dot(np.cross(point, arc_end), arc_normal) >= 0
    )
    return np.where(
        nearest_is_on_arc,
        np.abs(_dot(point, arc_normal)),
        np.minimum(
            np.linalg.norm(point - arc_start, axis=1),
            np.linalg.norm(point - arc_end, axis=1),
        ),
    )


def _classify_crossings(a_start, a_end, a_normal, b_start, b_end):
    """Whether each great circle arc `a` crosses its arc `b`: yes, no, or too close to call.

    Parameters
    ----------
    a_start, a_end : (N, 3) arrays
        The ends (unit vectors) of the arcs `a`, which are edges of a :class:`Grid`: none is
        short, and none is as long as 120 degrees.
    a_normal : (N, 3) array
        The unit normals of the great circles of `a`: ``cross(a_start, a_end)``, normalised.
    b_start, b_end : (N, 3) arrays
        The ends of the arcs `b`, which are segments of obstacles: of any length under 180
        degrees, including none (a point).

    Returns
    -------
    crosses, uncertain : (N,) arrays of bool
        `crosses` is where `a` and `b` cross with every end of each at least
        `_CROSSING_MARGIN` from the other's great circle: ``pygplates.GeometryOnSphere.distance()``
        between them is certainly zero. Where neither `crosses` nor `uncertain`, no part of
        one is within `_CROSSING_MARGIN` of the other: that distance is certainly not zero.
        `uncertain` is the rest, which only pyGPlates can decide the way pyGPlates does.

    Notes
    -----
    The (sine of the) distance of a point from a great circle is its dot product with the
    circle's unit normal, and its sign says which side the point is on. An arc shorter than
    180 degrees with both ends on one side of a great circle is nowhere nearer that great
    circle than its nearer end is, so:

    - If both ends of one arc are on the same side of the other's great circle, clear of it by
      the margin, the whole arc is, and the arcs are that far apart.
    - Otherwise, if all four ends are clear of the other arc's great circle, each arc crosses
      the other's great circle exactly once, at one of the two (antipodal) points the circles
      share. The arcs cross if that is the same point for both. If it is not they are apart,
      since arcs that do not cross are nearest each other at an end of one of them.
    - That leaves arcs with an end within the margin of the other's great circle (and an arc
      `b` too short to have a great circle). They are apart if every end is `_CLEAR_DISTANCE`
      from the other arc -- arcs like that could still cross, but only if `b` reached almost
      half way around the globe from where they cross, so a long `b` is left uncertain.
    """
    num_arcs = a_start.shape[0]
    crosses = np.zeros(num_arcs, dtype=bool)
    uncertain = np.zeros(num_arcs, dtype=bool)

    # Most arcs 'b' are clearly on one side of the great circle of 'a'. The rest of the work
    # is done only for those that are not.
    b_start_side = _dot(b_start, a_normal)
    b_end_side = _dot(b_end, a_normal)
    undecided = np.flatnonzero(~_same_side(b_start_side, b_end_side))
    if undecided.size == 0:
        return crosses, uncertain
    a_start, a_end, a_normal = a_start[undecided], a_end[undecided], a_normal[undecided]
    b_start, b_end = b_start[undecided], b_end[undecided]
    b_start_side, b_end_side = b_start_side[undecided], b_end_side[undecided]

    b_normal = np.cross(b_start, b_end)
    b_normal_length = np.linalg.norm(b_normal, axis=1)
    b_is_short = b_normal_length < _SHORT_ARC
    b_normal /= np.where(b_is_short, 1.0, b_normal_length)[:, np.newaxis]
    a_start_side = _dot(a_start, b_normal)
    a_end_side = _dot(a_end, b_normal)

    a_on_one_side = ~b_is_short & _same_side(a_start_side, a_end_side)
    # Every end is clear of the other arc's great circle. Then the ends of 'b' are on opposite
    # sides of the great circle of 'a' (they are not on the same side: see 'undecided'), and
    # so are the ends of 'a' unless 'a_on_one_side'.
    ends_are_clear = (
        ~b_is_short
        & (np.abs(a_start_side) > _CROSSING_MARGIN)
        & (np.abs(a_end_side) > _CROSSING_MARGIN)
        & (np.abs(b_start_side) > _CROSSING_MARGIN)
        & (np.abs(b_end_side) > _CROSSING_MARGIN)
    )
    both_cross_great_circles = ends_are_clear & ~a_on_one_side
    # Where each arc crosses the other's great circle (not normalised): the two ends weighted
    # by how far the other end is from that great circle.
    a_crossing = (
        a_start * np.abs(a_end_side)[:, np.newaxis]
        + a_end * np.abs(a_start_side)[:, np.newaxis]
    )
    b_crossing = (
        b_start * np.abs(b_end_side)[:, np.newaxis]
        + b_end * np.abs(b_start_side)[:, np.newaxis]
    )
    crosses[
        undecided[both_cross_great_circles & (_dot(a_crossing, b_crossing) > 0)]
    ] = True

    # Arcs with an end too near the other's great circle to say which side it is on.
    rest = np.flatnonzero(~a_on_one_side & ~both_cross_great_circles)
    if rest.size:
        a_start, a_end, a_normal = a_start[rest], a_end[rest], a_normal[rest]
        b_start, b_end, b_normal = b_start[rest], b_end[rest], b_normal[rest]
        b_is_short = b_is_short[rest]
        nearest = np.minimum(
            _distance_point_to_arc(b_start, a_start, a_end, a_normal),
            _distance_point_to_arc(b_end, a_start, a_end, a_normal),
        )
        # The ends of 'a' from 'b': from its ends if 'b' is too short to be more than a point.
        for a_point in (a_start, a_end):
            nearest = np.minimum(
                nearest,
                np.where(
                    b_is_short,
                    np.minimum(
                        np.linalg.norm(a_point - b_start, axis=1),
                        np.linalg.norm(a_point - b_end, axis=1),
                    ),
                    _distance_point_to_arc(a_point, b_start, b_end, b_normal),
                ),
            )
        b_is_long = _dot(b_start, b_end) < _LONG_ARC_COSINE
        uncertain[undecided[rest[(nearest <= _CLEAR_DISTANCE) | b_is_long]]] = True

    return crosses, uncertain


def _divide_arcs(arc_start_xyz, arc_end_xyz, max_length):
    """Divide the arcs longer than `max_length` (radians) into pieces no longer than that.

    Returns ``(piece_arcs, piece_start_xyz, piece_end_xyz)``: the index of the arc each piece
    is part of (an arc that is not divided is one piece), and the ends of each piece.
    """
    # The part of each arc's end that is at right angles to its start is as long as the sine
    # of the arc's length. The length from that and its cosine is accurate whatever it is
    # (from the cosine alone it would not be, for an arc of nearly 180 degrees).
    arc_cos_lengths = _dot(arc_start_xyz, arc_end_xyz)
    arc_directions = arc_end_xyz - arc_cos_lengths[:, np.newaxis] * arc_start_xyz
    arc_sin_lengths = np.linalg.norm(arc_directions, axis=1)
    arc_lengths = np.arctan2(arc_sin_lengths, arc_cos_lengths)
    num_pieces = np.maximum(np.ceil(arc_lengths / max_length).astype(np.intp), 1)

    piece_arcs = np.repeat(np.arange(num_pieces.size), num_pieces)
    piece_start_xyz = arc_start_xyz[piece_arcs]
    piece_end_xyz = arc_end_xyz[piece_arcs]

    # The ends of the pieces of the arcs that are divided: each a distance along its arc from
    # the arc's start, in the direction (a unit vector) the arc sets off in.
    is_divided = num_pieces[piece_arcs] > 1
    if is_divided.any():
        arc = piece_arcs[is_divided]
        first_piece_of_arc = np.cumsum(num_pieces) - num_pieces
        piece_in_arc = np.flatnonzero(is_divided) - first_piece_of_arc[arc]
        arc_direction = arc_directions[arc] / arc_sin_lengths[arc][:, np.newaxis]
        for piece_xyz, piece_end in ((piece_start_xyz, 0), (piece_end_xyz, 1)):
            distance = (piece_in_arc + piece_end) / num_pieces[arc] * arc_lengths[arc]
            piece_xyz[is_divided] = (
                np.cos(distance)[:, np.newaxis] * arc_start_xyz[arc]
                + np.sin(distance)[:, np.newaxis] * arc_direction
            )

    return piece_arcs, piece_start_xyz, piece_end_xyz


class Grid(object):
    # Each quad tree node has:
    #   (1 << GRID_NODE_DEPTH_PER_QUAD_TREE_NODE) * (1 << GRID_NODE_DEPTH_PER_QUAD_TREE_NODE)
    # ...grid points.
    GRID_NODE_DEPTH_PER_QUAD_TREE_NODE = 2  # 16 grid points

    def __init__(self, subdivision_depth):
        # Depth 0 is a 90 degree grid, too coarse to route on: neighbouring nodes can be
        # antipodal, which pyGPlates cannot join with a great circle arc.
        if not (
            isinstance(subdivision_depth, numbers.Integral)
            and not isinstance(subdivision_depth, bool)
            and subdivision_depth >= 1
        ):
            raise ValueError(
                f"Subdivision depth must be a whole number, at least 1, not "
                f"{subdivision_depth!r}."
            )

        self.num_latitudes = 2 * (1 << subdivision_depth)
        self.num_longitudes = 2 * self.num_latitudes
        self.grid_spacing_degrees = 180.0 / self.num_latitudes
        self.spacing_radians = math.radians(self.grid_spacing_degrees)
        self.subdivision_depth = subdivision_depth

        self._init_grid()
        self._init_edges()
        # The quad tree is built when it is first needed: see 'root_quad_tree_nodes'.
        self._root_quad_tree_nodes = None

    @property
    def root_quad_tree_nodes(self):
        """The quad tree of the grid nodes: its eight root nodes, each a quadrant of a
        hemisphere. Only `DistanceGrid.shortest_distance` uses it (for a target that is not a
        point, or a point with no grid node outside the obstacles next to it), so it is built
        the first time it is asked for."""
        if self._root_quad_tree_nodes is None:
            self._init_quad_tree()
        return self._root_quad_tree_nodes

    def create_obstacle_grid(self, obstacle_geometries):
        return ObstacleGrid(self, obstacle_geometries)

    # Returns a list of 2-tuples (distance_radians, node_index) for up to 4 nearest grid nodes to 'point'.
    def get_nearest_grid_nodes(self, point):
        lat, lon = point.to_lat_lon()

        right_lat_index = int(0.5 + (lat - (-90)) / self.grid_spacing_degrees)
        right_lon_index = int(0.5 + (lon - (-180)) / self.grid_spacing_degrees)

        if right_lon_index == 0:
            left_lon_index = self.num_longitudes - 1
        elif right_lon_index == self.num_longitudes:
            left_lon_index = self.num_longitudes - 1
            right_lon_index = 0
        else:
            left_lon_index = right_lon_index - 1

        if right_lat_index == 0:
            lat_lon_indices = ((0, left_lon_index), (0, right_lon_index))
        elif right_lat_index == self.num_latitudes:
            lat_lon_indices = (
                (self.num_latitudes - 1, left_lon_index),
                (self.num_latitudes - 1, right_lon_index),
            )
        else:
            left_lat_index = right_lat_index - 1
            lat_lon_indices = (
                (left_lat_index, left_lon_index),
                (left_lat_index, right_lon_index),
                (right_lat_index, left_lon_index),
                (right_lat_index, right_lon_index),
            )

        nearest_grid_nodes = []
        for lat_index, lon_index in lat_lon_indices:
            node_index = lat_index * self.num_longitudes + lon_index
            distance_to_node = pygplates.GeometryOnSphere.distance(
                point, self.node_points[node_index]
            )
            nearest_grid_nodes.append((distance_to_node, node_index))

        return nearest_grid_nodes

    def _nearest_grid_nodes_of_points(self, points_xyz):
        """What 'get_nearest_grid_nodes()' returns, for many points (an (N, 3) array) at once.

        Returns ``(node_indices, distances, exists, is_unsure)``. The first three are (N, 4)
        arrays: the nearest grid nodes of each point in the order of
        'get_nearest_grid_nodes()', the distance (radians) of the point from each, and whether
        there is such a node -- a point below the bottom row of nodes, or above the top row,
        has two nearest nodes rather than four.

        Each number is calculated with the arithmetic pyGPlates calculates it with: the
        latitude and longitude of a point as ``PointOnSphere.to_lat_lon()`` does, and the
        distance between two points as ``GeometryOnSphere.distance()`` does. So it is the
        same number, to the last bit where NumPy rounds an inverse cosine as the C library
        pyGPlates uses does (and to within that rounding anywhere else). pyGPlates does more
        than that arithmetic in a few places, though, and `is_unsure` (an (N,) array) is
        where a point is anywhere near one of them, or near where the least difference in
        its latitude or longitude would change which nodes are nearest. For those points use
        'get_nearest_grid_nodes()'.
        """
        num_latitudes = self.num_latitudes
        num_longitudes = self.num_longitudes

        lat = np.degrees(np.arcsin(np.clip(points_xyz[:, 2], -1.0, 1.0)))
        lon = np.degrees(np.arctan2(points_xyz[:, 1], points_xyz[:, 0]))
        lat_position = 0.5 + (lat - (-90)) / self.grid_spacing_degrees
        lon_position = 0.5 + (lon - (-180)) / self.grid_spacing_degrees
        right_lat_index = lat_position.astype(np.intp)
        right_lon_index = lon_position.astype(np.intp)

        left_lon_index = np.where(
            (right_lon_index == 0) | (right_lon_index == num_longitudes),
            num_longitudes - 1,
            right_lon_index - 1,
        )
        right_lon_index = np.where(
            right_lon_index == num_longitudes, 0, right_lon_index
        )

        # A point with one row of nearest nodes has them in the first two places.
        has_two_rows = (right_lat_index != 0) & (right_lat_index != num_latitudes)
        first_row = np.where(
            right_lat_index == 0,
            0,
            np.where(
                right_lat_index == num_latitudes,
                num_latitudes - 1,
                right_lat_index - 1,
            ),
        )
        second_row = np.where(has_two_rows, right_lat_index, first_row)

        node_indices = np.stack(
            (
                first_row * num_longitudes + left_lon_index,
                first_row * num_longitudes + right_lon_index,
                second_row * num_longitudes + left_lon_index,
                second_row * num_longitudes + right_lon_index,
            ),
            axis=1,
        )
        exists = np.ones(node_indices.shape, dtype=bool)
        exists[:, 2] = exists[:, 3] = has_two_rows

        node_xyz = self.node_xyz
        cos_distances = np.stack(
            [_dot(points_xyz, node_xyz[node_indices[:, i]]) for i in range(4)], axis=1
        )
        distances = np.arccos(np.clip(cos_distances, -1.0, 1.0))

        is_unsure = (
            # The nearest nodes change where a position is a whole number: a point in line
            # with a row or a column of nodes.
            (np.abs(lat_position - np.rint(lat_position)) < _UNSURE_GRID_POSITION)
            | (np.abs(lon_position - np.rint(lon_position)) < _UNSURE_GRID_POSITION)
            # pyGPlates gives a point this near a pole a longitude of zero...
            | (
                (np.abs(points_xyz[:, 0]) < _UNSURE_DISTANCE)
                & (np.abs(points_xyz[:, 1]) < _UNSURE_DISTANCE)
            )
            # ...and two points this near each other a distance of zero.
            | (cos_distances > 1.0 - _UNSURE_DISTANCE).any(axis=1)
        )
        return node_indices, distances, exists, is_unsure

    # Returns a list of 2-tuples (distance_radians, node_index) for neighbour grid nodes of 'node_index'.
    def get_neighbour_grid_nodes(self, node_index):
        return [
            (edge_length, neighbour_node_index)
            for edge_length, neighbour_node_index in zip(
                self._edge_lengths[self._neighbour_edges[node_index]].tolist(),
                self._neighbours[node_index].tolist(),
            )
            if neighbour_node_index >= 0
        ]

    def _init_grid(self):

        num_latitudes = self.num_latitudes
        num_longitudes = self.num_longitudes
        grid_spacing_degrees = self.grid_spacing_degrees

        node_points = []

        # Create the nodes.
        for lat_index in range(num_latitudes):
            # The 0.5 puts the point in the centre of the grid pixel.
            # This also avoids sampling right on the poles.
            lat = -90 + (lat_index + 0.5) * grid_spacing_degrees

            for lon_index in range(num_longitudes):
                # The 0.5 puts the point in the centre of the grid pixel.
                # This also avoids sampling right on the dateline where there might be
                # age grid or static polygon artifacts.
                lon = -180 + (lon_index + 0.5) * grid_spacing_degrees

                node_points.append(pygplates.PointOnSphere(lat, lon))

        # The node at (lat_index, lon_index) has index 'lat_index * num_longitudes + lon_index'.
        self.node_points = node_points
        self.node_xyz = _points_to_xyz(node_points)
        # For finding the nodes within a distance of a position.
        self._node_tree = cKDTree(self.node_xyz)

    def _init_edges(self):
        """The graph: which nodes are neighbours, and the edge between each two that are."""
        num_latitudes = self.num_latitudes
        num_longitudes = self.num_longitudes
        num_nodes = num_latitudes * num_longitudes
        node_points = self.node_points
        node_xyz = self.node_xyz

        # The neighbours of each node, in the order of '_NEIGHBOUR_OFFSETS': -1 where a node
        # has no such neighbour.
        #
        # We sample 16 nearest neighbours. The 5x5 sampling pattern is such that the furthest
        # neighbour is sqrt(2^2 + 1^2) pixels away. We don't sample corners of 5x5 pattern
        # (that would make it sqrt(2^2 + 2^2)).
        lat_index, lon_index = np.divmod(
            np.arange(num_nodes, dtype=np.int32), num_longitudes
        )
        neighbours = np.full((num_nodes, len(_NEIGHBOUR_OFFSETS)), -1, dtype=np.int32)
        for slot, (lat_offset, lon_offset) in enumerate(_NEIGHBOUR_OFFSETS):
            neighbour_lat_index = lat_index + lat_offset
            exists = (neighbour_lat_index >= 0) & (neighbour_lat_index < num_latitudes)
            neighbours[exists, slot] = (
                neighbour_lat_index[exists] * num_longitudes
                + (lon_index[exists] + lon_offset) % num_longitudes
            )
        self._neighbours = neighbours

        # Two neighbours are each other's neighbour: one edge, which can be travelled either
        # way. Edges are numbered in the order of their lower-numbered nodes (and of each
        # node's neighbours), and '_neighbour_edges' has the edge to each neighbour. From an
        # edge's other node, it is the edge to the opposite neighbour.
        starts_edge = neighbours > np.arange(num_nodes, dtype=np.int32)[:, np.newaxis]
        edge_start_nodes, edge_slots = np.nonzero(starts_edge)
        edge_start_nodes = edge_start_nodes.astype(np.int32)
        edge_end_nodes = neighbours[starts_edge]
        num_edges = edge_start_nodes.size
        opposite_slots = np.array(
            [
                _NEIGHBOUR_OFFSETS.index((-lat_offset, -lon_offset))
                for lat_offset, lon_offset in _NEIGHBOUR_OFFSETS
            ]
        )
        edge_indices = np.arange(num_edges, dtype=np.int32)
        neighbour_edges = np.full(neighbours.shape, -1, dtype=np.int32)
        neighbour_edges[starts_edge] = edge_indices
        neighbour_edges[edge_end_nodes, opposite_slots[edge_slots]] = edge_indices
        self._edge_start_nodes = edge_start_nodes
        self._edge_end_nodes = edge_end_nodes
        self._neighbour_edges = neighbour_edges

        # The length of each edge is the distance between its nodes, from pyGPlates.
        #
        # And each edge as a great circle arc, for testing against obstacles: the unit normal
        # of its great circle and, for finding what is near it with a tree, the sphere that
        # contains it (an arc is within half the length of its chord of the middle of its
        # chord).
        #
        # These are filled in some edges at a time, so that building a deep grid takes little
        # more memory than the grid does.
        self._edge_lengths = np.empty(num_edges)
        self._edge_normals = np.empty((num_edges, 3))
        self._edge_midpoints = np.empty((num_edges, 3))
        self._edge_radii = np.empty(num_edges)
        distance = pygplates.GeometryOnSphere.distance
        for first_edge in range(0, num_edges, _EDGES_PER_BATCH):
            edges = slice(first_edge, first_edge + _EDGES_PER_BATCH)
            start_nodes = edge_start_nodes[edges]
            end_nodes = edge_end_nodes[edges]
            self._edge_lengths[edges] = [
                distance(node_points[start_node], node_points[end_node])
                for start_node, end_node in zip(
                    start_nodes.tolist(), end_nodes.tolist()
                )
            ]
            start_xyz = node_xyz[start_nodes]
            end_xyz = node_xyz[end_nodes]
            normals = np.cross(start_xyz, end_xyz)
            normals /= np.linalg.norm(normals, axis=1)[:, np.newaxis]
            self._edge_normals[edges] = normals
            self._edge_midpoints[edges] = 0.5 * (start_xyz + end_xyz)
            self._edge_radii[edges] = 0.5 * np.linalg.norm(end_xyz - start_xyz, axis=1)

        # Which range of lengths each edge is in (see '_EDGE_LENGTH_CLASSES').
        self._edge_length_classes = np.searchsorted(
            float(self._edge_radii.max()) * np.array(_EDGE_LENGTH_CLASSES),
            self._edge_radii,
        ).astype(np.int8)

    def _init_quad_tree(self):

        root_quad_tree_nodes = []

        # Each root quad tree node is quadrant of the globe (square in lat/lon space of size 90 x 90 degrees).
        for root_node_lat_index in range(2):
            for root_node_lon_index in range(4):
                root_node = self._create_quad_tree_node(
                    root_node_lon_index, root_node_lat_index, 0
                )
                root_quad_tree_nodes.append(root_node)

        self._root_quad_tree_nodes = root_quad_tree_nodes

    def _create_quad_tree_node(self, node_lon_index, node_lat_index, level):

        # Create the points of the polygon bounding the current quad tree node.
        bounding_polygon_points = []

        quad_tree_node_to_grid_node_factor = 1 << (self.subdivision_depth - level)

        start_lat_index = node_lat_index * quad_tree_node_to_grid_node_factor
        stop_lat_index = (node_lat_index + 1) * quad_tree_node_to_grid_node_factor
        start_lon_index = node_lon_index * quad_tree_node_to_grid_node_factor
        stop_lon_index = (node_lon_index + 1) * quad_tree_node_to_grid_node_factor

        left_lon = -180 + start_lon_index * self.grid_spacing_degrees
        right_lon = -180 + stop_lon_index * self.grid_spacing_degrees
        bottom_lat = -90 + start_lat_index * self.grid_spacing_degrees
        top_lat = -90 + stop_lat_index * self.grid_spacing_degrees

        # Northern and southern hemispheres handled separately.
        if start_lat_index >= self.num_latitudes / 2:
            # Northern hemisphere.
            left_boundary = pygplates.PolylineOnSphere([(0, left_lon), (90, left_lon)])
            right_boundary = pygplates.PolylineOnSphere(
                [(0, right_lon), (90, right_lon)]
            )

            # Midpoint of small circle arc bounding the bottom of quad tree node.
            bottom_mid_point = pygplates.PointOnSphere(
                bottom_lat, 0.5 * (left_lon + right_lon)
            )

            # Find the great circle (rotation) that passes through the bottom midpoint (and is oriented towards North pole).
            bottom_great_circle_rotation_axis = pygplates.Vector3D.cross(
                bottom_mid_point.to_xyz(),
                pygplates.Vector3D.cross(
                    pygplates.PointOnSphere.north_pole.to_xyz(),
                    bottom_mid_point.to_xyz(),
                ),
            ).to_normalised()
            bottom_great_circle_rotation = pygplates.FiniteRotation(
                bottom_great_circle_rotation_axis.to_xyz(), 0.5 * math.pi
            )

            # Intersect great circle bottom boundary with left and right boundaries to find bottom-left and bottom-right points.
            # The bottom boundary is actually a small circle (due to lat/lon grid), but since we need to use *great* circle arcs
            # in our geometries we need to be a bit loose with our bottom boundary otherwise it will go inside the quad tree node.
            bottom_boundary = pygplates.PolylineOnSphere(
                [
                    bottom_great_circle_rotation * bottom_mid_point,
                    bottom_mid_point,
                    bottom_great_circle_rotation.get_inverse() * bottom_mid_point,
                ]
            )
            _, _, bottom_left_point = pygplates.GeometryOnSphere.distance(
                bottom_boundary, left_boundary, return_closest_positions=True
            )
            _, _, bottom_right_point = pygplates.GeometryOnSphere.distance(
                bottom_boundary, right_boundary, return_closest_positions=True
            )

            bounding_polygon_points.append(bottom_left_point)
            bounding_polygon_points.append(bottom_right_point)

            bounding_polygon_points.append(pygplates.PointOnSphere(top_lat, right_lon))
            bounding_polygon_points.append(pygplates.PointOnSphere(top_lat, left_lon))
        else:
            # Southern hemisphere.
            left_boundary = pygplates.PolylineOnSphere([(0, left_lon), (-90, left_lon)])
            right_boundary = pygplates.PolylineOnSphere(
                [(0, right_lon), (-90, right_lon)]
            )

            # Midpoint of small circle arc bounding the top of quad tree node.
            top_mid_point = pygplates.PointOnSphere(
                top_lat, 0.5 * (left_lon + right_lon)
            )

            # Find the great circle (rotation) that passes through the top midpoint (and is oriented towards North pole).
            top_great_circle_rotation_axis = pygplates.Vector3D.cross(
                top_mid_point.to_xyz(),
                pygplates.Vector3D.cross(
                    pygplates.PointOnSphere.north_pole.to_xyz(), top_mid_point.to_xyz()
                ),
            ).to_normalised()
            top_great_circle_rotation = pygplates.FiniteRotation(
                top_great_circle_rotation_axis.to_xyz(), 0.5 * math.pi
            )

            # Intersect great circle top boundary with left and right boundaries to find top-left and top-right points.
            # The top boundary is actually a small circle (due to lat/lon grid), but since we need to use *great* circle arcs
            # in our geometries we need to be a bit loose with our top boundary otherwise it will go inside the quad tree node.
            top_boundary = pygplates.PolylineOnSphere(
                [
                    top_great_circle_rotation * top_mid_point,
                    top_mid_point,
                    top_great_circle_rotation.get_inverse() * top_mid_point,
                ]
            )
            _, _, top_left_point = pygplates.GeometryOnSphere.distance(
                top_boundary, left_boundary, return_closest_positions=True
            )
            _, _, top_right_point = pygplates.GeometryOnSphere.distance(
                top_boundary, right_boundary, return_closest_positions=True
            )

            bounding_polygon_points.append(top_left_point)
            bounding_polygon_points.append(top_right_point)

            bounding_polygon_points.append(
                pygplates.PointOnSphere(bottom_lat, right_lon)
            )
            bounding_polygon_points.append(
                pygplates.PointOnSphere(bottom_lat, left_lon)
            )

        bounding_polygon = pygplates.PolygonOnSphere(bounding_polygon_points)
        quad_tree_node = GridQuadTreeNode(bounding_polygon)

        if level + Grid.GRID_NODE_DEPTH_PER_QUAD_TREE_NODE >= self.subdivision_depth:
            # Reached leaf quad tree node, so add the grid point indices.
            quad_tree_node.grid_node_indices = []
            for lat_index in range(start_lat_index, stop_lat_index):
                for lon_index in range(start_lon_index, stop_lon_index):
                    node_index = lat_index * self.num_longitudes + lon_index
                    quad_tree_node.grid_node_indices.append(node_index)
        else:
            # Create four child quad tree nodes.
            quad_tree_node.child_quad_tree_nodes = []
            for child_node_lat_offset in range(2):
                for child_node_lon_offset in range(2):
                    quad_tree_node.child_quad_tree_nodes.append(
                        self._create_quad_tree_node(
                            2 * node_lon_index + child_node_lon_offset,
                            2 * node_lat_index + child_node_lat_offset,
                            level + 1,
                        )
                    )

        return quad_tree_node


class GridQuadTreeNode(object):
    def __init__(self, bounding_polygon):
        self.bounding_polygon = bounding_polygon
        # If an internal quad tree node then 'child_quad_tree_nodes' will be a list of
        # 4 child quad tree nodes and 'grid_node_indices' will be None.
        # Otherwise quad tree node is a leaf node where 'grid_node_indices' is a list of grid nodes and
        # 'child_quad_tree_nodes' will be None.
        self.child_quad_tree_nodes = None
        self.grid_node_indices = None


class _GeometryArcs(object):
    """The vertices of geometries, and the great circle arcs between them, as arrays.

    A polyline is the arcs joining its points, a polygon the arcs of each of its rings (the
    interior rings too, and the arc that closes each ring), and a point (or each point of a
    multipoint) an arc of no length.

    Attributes
    ----------
    xyz : (V, 3) array
        Every vertex (a unit vector), geometry by geometry in the order of the geometries.
    geometry_starts : (G,) array
        The index in `xyz` of the first vertex of each geometry.
    start, end : (A,) arrays
        The indices in `xyz` of the two ends of each arc.
    ring : (A,) array
        Which ring each arc belongs to: a number for each ring of each polygon, each polyline
        and each multipoint or point. Arcs are in the order of the vertices they start at.
    geometry : (A,) array
        The index of the geometry each arc belongs to.
    """

    def __init__(self, geometries):
        points = []
        # Each ring of a polygon, polyline, or group of separate points: how many vertices,
        # whether its last vertex joins its first, and whether its vertices are joined at all.
        ring_sizes = []
        ring_is_closed = []
        ring_is_joined = []
        ring_geometries = []
        geometry_starts = []
        for geometry_index, geometry in enumerate(geometries):
            geometry_starts.append(len(points))
            is_closed = False
            is_joined = True
            if isinstance(geometry, pygplates.PolygonOnSphere):
                rings = [geometry.get_exterior_ring_points()]
                for interior_ring_index in range(
                    geometry.get_number_of_interior_rings()
                ):
                    rings.append(geometry.get_interior_ring_points(interior_ring_index))
                is_closed = True
            elif isinstance(geometry, pygplates.PolylineOnSphere):
                rings = [geometry.get_points()]
            elif isinstance(geometry, pygplates.MultiPointOnSphere):
                rings = [geometry.get_points()]
                is_joined = False
            else:
                # A point.
                rings = [[geometry]]
                is_joined = False
            for ring in rings:
                ring_size = len(ring)
                # A slice gives all the points in one call. (Iterating over them ends with an
                # exception inside pyGPlates, which costs more than a small geometry's points.)
                points.extend(ring[0:ring_size])
                ring_sizes.append(ring_size)
                ring_is_closed.append(is_closed)
                ring_is_joined.append(is_joined)
                ring_geometries.append(geometry_index)

        self.xyz = _points_to_xyz(points)
        self.geometry_starts = np.array(geometry_starts, dtype=np.intp)

        ring_sizes = np.array(ring_sizes, dtype=np.intp)
        ring_is_closed = np.array(ring_is_closed, dtype=bool)
        ring_is_joined = np.array(ring_is_joined, dtype=bool)
        ring_starts = np.cumsum(ring_sizes) - ring_sizes
        # Each vertex starts an arc to the next vertex of its ring, except that the last vertex
        # of a ring starts an arc to the ring's first vertex if the ring is closed, and none
        # otherwise; and a vertex that is not joined to others starts an arc to itself.
        vertex = np.arange(len(points))
        ring = np.repeat(np.arange(ring_sizes.size), ring_sizes)
        is_last = vertex == (ring_starts + ring_sizes - 1)[ring]
        is_joined = ring_is_joined[ring]
        next_vertex = np.where(is_last, ring_starts[ring], vertex + 1)
        next_vertex = np.where(is_joined, next_vertex, vertex)
        starts_arc = ~(is_last & is_joined & ~ring_is_closed[ring])
        self.start = vertex[starts_arc]
        self.end = next_vertex[starts_arc]
        self.ring = ring[starts_arc]
        self.geometry = np.array(ring_geometries, dtype=np.intp)[self.ring]


class ObstacleGrid(object):
    def __init__(self, grid, obstacle_geometries):
        self.grid = grid
        self.obstacle_geometries = obstacle_geometries = list(obstacle_geometries)
        # A tree of the nodes outside the obstacle polygons is built when it is first needed:
        # see '_outside_node_tree()'.
        self._outside_node_tree_and_indices = None

        obstacle_arcs = _GeometryArcs(obstacle_geometries)
        self._init_nodes_outside_obstacle_polygons(obstacle_arcs)
        self._init_blocked_edges(obstacle_arcs)

    def create_distance_grid(self, source_geometries, distance_threshold_radians=None):
        return DistanceGrid(self, source_geometries, distance_threshold_radians)

    # Returns a list of 2-tuples (distance_radians, node_index) for neighbour grid nodes of 'node_index'.
    # This is similar to Grid.get_neighbour_grid_nodes() except neighbours that are inside obstacle polygons,
    # and neighbours that cross obstacle outlines, are removed. A node inside an obstacle polygon has none.
    def get_neighbour_grid_nodes(self, node_index):
        grid = self.grid
        return [
            (edge_length, neighbour_node_index)
            for edge_length, neighbour_node_index, is_open in zip(
                grid._edge_lengths[grid._neighbour_edges[node_index]].tolist(),
                grid._neighbours[node_index].tolist(),
                self._neighbour_is_open[node_index].tolist(),
            )
            if is_open
        ]

    def _init_nodes_outside_obstacle_polygons(self, obstacle_arcs):
        """Mark the grid nodes that are inside an obstacle polygon.

        Sets `node_is_outside_obstacle_polygons`, a list with an entry for each grid node.
        """
        grid = self.grid
        node_points = grid.node_points
        num_nodes = len(node_points)

        # By default all grid nodes are outside obstacles.
        # If any are found to be inside then we'll set the relevant grid nodes to False.
        node_is_outside_obstacle_polygons = [True] * num_nodes

        obstacle_geometries = self.obstacle_geometries
        polygon_indices = [
            geometry_index
            for geometry_index, geometry in enumerate(obstacle_geometries)
            if isinstance(geometry, pygplates.PolygonOnSphere)
        ]
        if polygon_indices:
            # A circle around each polygon: centred on the mean of its vertices, and reaching
            # the vertex furthest from that. A circle no wider than a hemisphere contains the
            # arcs between the vertices in it, so the polygon's outline is in the circle and,
            # unless the polygon is very wide (see '_WIDE_POLYGON_COSINE'), so is its inside.
            # Only the nodes in the circle need a point-in-polygon test, and most polygons
            # (islands) are too small for theirs to have any.
            xyz = obstacle_arcs.xyz
            geometry_starts = obstacle_arcs.geometry_starts
            centres = np.add.reduceat(xyz, geometry_starts, axis=0)
            centre_lengths = np.linalg.norm(centres, axis=1)
            centres /= np.where(centre_lengths > 0, centre_lengths, 1.0)[:, np.newaxis]
            vertex_geometry = np.repeat(
                np.arange(geometry_starts.size),
                np.diff(np.append(geometry_starts, xyz.shape[0])),
            )
            cos_radii = np.minimum.reduceat(
                _dot(xyz, centres[vertex_geometry]), geometry_starts
            )

            polygon_indices = np.array(polygon_indices)
            centres = centres[polygon_indices]
            cos_radii = cos_radii[polygon_indices]
            is_wide = (centre_lengths[polygon_indices] < 1e-6) | (
                cos_radii < _WIDE_POLYGON_COSINE
            )
            # The radii as straight-line distances, as the tree of nodes measures them. A
            # little is added because pyGPlates counts a point just outside a polygon's outline
            # (by up to about 1.4e-6 radians) as inside it. A wide polygon's nodes are not
            # looked up: all the nodes are tested.
            radii = np.sqrt(np.maximum(2.0 - 2.0 * cos_radii, 0.0)) + _CROSSING_MARGIN
            nodes_in_circles = grid._node_tree.query_ball_point(
                centres, np.where(is_wide, 0.0, radii)
            )

            # Visit the widest polygons first: most nodes inside a polygon are inside one of
            # these, and a node already found to be inside a polygon is not tested again.
            for index in np.argsort(cos_radii, kind="stable").tolist():
                polygon = obstacle_geometries[polygon_indices[index]]
                if is_wide[index]:
                    node_indices = range(num_nodes)
                else:
                    node_indices = nodes_in_circles[index]
                for node_index in node_indices:
                    if node_is_outside_obstacle_polygons[
                        node_index
                    ] and polygon.is_point_in_polygon(node_points[node_index]):
                        # Node is inside an obstacle.
                        node_is_outside_obstacle_polygons[node_index] = False

        self.node_is_outside_obstacle_polygons = node_is_outside_obstacle_polygons
        self._node_is_outside = np.array(node_is_outside_obstacle_polygons, dtype=bool)

    def _init_blocked_edges(self, obstacle_arcs):
        """Find the edges that paths can follow: those between two nodes outside the obstacle
        polygons that do not touch an obstacle.

        Sets `_neighbour_is_open`, which has an entry for each neighbour of each node (in the
        arrangement of ``Grid._neighbours``): whether the node's neighbours include it here.
        An edge is tested once, with the arrays of this module, and that decides it both ways
        unless it comes too close to an obstacle to be sure of: then pyGPlates is asked about
        the edge from the node to its neighbour, and about the edge from the neighbour to the
        node, which is how `get_neighbour_grid_nodes` would be answered one node at a time.
        """
        grid = self.grid
        node_xyz = grid.node_xyz
        node_is_outside = self._node_is_outside
        edge_start_nodes = grid._edge_start_nodes
        edge_end_nodes = grid._edge_end_nodes
        edge_normals = grid._edge_normals
        edge_radii = grid._edge_radii

        # Edges that certainly touch an obstacle and, for the edges too close to an obstacle
        # to be sure, which obstacle geometries.
        edge_is_blocked = np.zeros(edge_start_nodes.size, dtype=bool)
        uncertain_edges = []
        uncertain_geometries = []

        arc_start_xyz = obstacle_arcs.xyz[obstacle_arcs.start]
        arc_end_xyz = obstacle_arcs.xyz[obstacle_arcs.end]

        # Testing every edge against every obstacle arc would take far too long, and nearly
        # all of them are nowhere near each other. So the arcs are gathered into small groups
        # of neighbouring arcs, each group within a circle, and two things are asked of an
        # edge and a group before any arc is looked at. Are the spheres containing the edge
        # and the group near each other? (That is asked of all the edges at once, with trees
        # of the edges.) And does the group's circle reach the great circle of the edge? If it
        # does not, each of the group's arcs is clear of that great circle on one side, which
        # is the first thing '_classify_crossings()' would find of it.
        (
            piece_arcs,
            group_first_pieces,
            group_centres,
            group_radii,
        ) = self._group_arcs(obstacle_arcs.ring, arc_start_xyz, arc_end_xyz)
        num_groups = group_radii.size
        group_num_pieces = np.diff(np.append(group_first_pieces, piece_arcs.size))
        # A circle (on the globe) of this radius is within a sphere of this radius.
        group_sphere_radii = 2.0 * np.sin(0.5 * group_radii)
        group_sin_radii = np.sin(group_radii)
        max_group_sphere_radius = float(group_sphere_radii.max()) if num_groups else 0.0

        # The groups in trees, a batch of them in each.
        group_trees = [
            (
                batch_start,
                cKDTree(
                    group_centres[batch_start : batch_start + _GROUPS_PER_BATCH],
                    balanced_tree=False,
                    compact_nodes=False,
                ),
            )
            for batch_start in range(0, num_groups, _GROUPS_PER_BATCH)
        ]
        # Only an edge between two nodes outside the obstacle polygons can be followed, so
        # only those are tested: a tree of them for each range of edge lengths, one tree at a
        # time. (Trees are built the quick way: they are used once.)
        wanted_edges = np.flatnonzero(
            node_is_outside[edge_start_nodes] & node_is_outside[edge_end_nodes]
        )
        class_of_wanted_edge = grid._edge_length_classes[wanted_edges]
        for edge_class in range(len(_EDGE_LENGTH_CLASSES) if num_groups else 0):
            class_edges = wanted_edges[class_of_wanted_edge == edge_class]
            if class_edges.size == 0:
                continue
            class_edge_tree = cKDTree(
                grid._edge_midpoints[class_edges],
                balanced_tree=False,
                compact_nodes=False,
            )
            class_max_edge_radius = float(edge_radii[class_edges].max())
            for batch_start, group_tree in group_trees:
                near = class_edge_tree.sparse_distance_matrix(
                    group_tree,
                    class_max_edge_radius + max_group_sphere_radius + _CLEAR_DISTANCE,
                    output_type="ndarray",
                )
                edge = class_edges[near["i"]]
                group = near["j"] + batch_start
                is_near = (
                    near["v"]
                    <= edge_radii[edge] + group_sphere_radii[group] + _CLEAR_DISTANCE
                )
                edge = edge[is_near]
                group = group[is_near]
                reaches_great_circle = (
                    np.abs(_dot(group_centres[group], edge_normals[edge]))
                    <= group_sin_radii[group] + _CROSSING_MARGIN
                )
                edge = edge[reaches_great_circle]
                group = group[reaches_great_circle]

                # Each arc of each group that is left, with the group's edge. (An arc in
                # several pieces is there once for each piece in the group, which changes
                # nothing.)
                num_pieces = group_num_pieces[group]
                first_of_group = np.cumsum(num_pieces) - num_pieces
                arc = piece_arcs[
                    np.repeat(group_first_pieces[group] - first_of_group, num_pieces)
                    + np.arange(num_pieces.sum())
                ]
                edge = np.repeat(edge, num_pieces)

                # Most of the arcs are still clearly on one side of the edge's great circle.
                # (Done here before gathering everything else '_classify_crossings()' needs.)
                is_candidate = ~_same_side(
                    _dot(arc_start_xyz[arc], edge_normals[edge]),
                    _dot(arc_end_xyz[arc], edge_normals[edge]),
                )
                edge = edge[is_candidate]
                arc = arc[is_candidate]

                crosses, uncertain = _classify_crossings(
                    node_xyz[edge_start_nodes[edge]],
                    node_xyz[edge_end_nodes[edge]],
                    edge_normals[edge],
                    arc_start_xyz[arc],
                    arc_end_xyz[arc],
                )
                edge_is_blocked[edge[crosses]] = True
                uncertain_edges.append(edge[uncertain])
                uncertain_geometries.append(obstacle_arcs.geometry[arc[uncertain]])

        neighbours = grid._neighbours
        neighbour_is_open = (
            (neighbours >= 0)
            & node_is_outside[:, np.newaxis]
            & node_is_outside[neighbours]
            & ~edge_is_blocked[grid._neighbour_edges]
        )

        # Ask pyGPlates about the edges that could not be decided above, each way: whether the
        # edge touches the obstacle geometry it came too close to.
        if uncertain_edges:
            uncertain_edges = np.concatenate(uncertain_edges)
            uncertain_geometries = np.concatenate(uncertain_geometries)
            is_undecided = ~edge_is_blocked[uncertain_edges]
            node_points = grid.node_points
            obstacle_geometries = self.obstacle_geometries
            for edge_index, geometry_index in sorted(
                set(
                    zip(
                        uncertain_edges[is_undecided].tolist(),
                        uncertain_geometries[is_undecided].tolist(),
                    )
                )
            ):
                start_node = int(edge_start_nodes[edge_index])
                end_node = int(edge_end_nodes[edge_index])
                for node_index, neighbour_node_index in (
                    (start_node, end_node),
                    (end_node, start_node),
                ):
                    slot = np.flatnonzero(
                        neighbours[node_index] == neighbour_node_index
                    )[0]
                    if not neighbour_is_open[node_index, slot]:
                        continue
                    # Single segment polyline from node point to neighbour node point.
                    node_to_neighbour_line = pygplates.PolylineOnSphere(
                        (
                            node_points[node_index],
                            node_points[neighbour_node_index],
                        )
                    )
                    # If intersects the obstacle outline then it is not a neighbour.
                    if (
                        pygplates.GeometryOnSphere.distance(
                            node_to_neighbour_line,
                            obstacle_geometries[geometry_index],
                            _INTERSECTION_DISTANCE_THRESHOLD,
                        )
                        == 0
                    ):
                        neighbour_is_open[node_index, slot] = False

        self._neighbour_is_open = neighbour_is_open

    def _group_arcs(self, arc_rings, arc_start_xyz, arc_end_xyz):
        """Gather the obstacle arcs into small groups of neighbouring arcs, each in a circle.

        An arc longer than `_GROUP_GRID_SPACINGS` grid spacings is first divided into pieces
        no longer than that. A group is then consecutive pieces of one ring (of a polygon, or
        a polyline, or the points of a multipoint) that start within that distance of each
        other along the ring, so that its circle is small next to the grid's edges.

        Returns ``(piece_arcs, group_first_pieces, group_centres, group_radii)``: the index
        of the arc each piece is part of (most arcs are one piece); the index of the first
        piece of each group (a group's pieces are consecutive); and the centre (unit vectors,
        an (N, 3) array) and radius (radians) of a circle on the globe that contains each
        group's pieces.
        """
        max_length = _GROUP_GRID_SPACINGS * self.grid.spacing_radians
        piece_arcs, piece_start_xyz, piece_end_xyz = _divide_arcs(
            arc_start_xyz, arc_end_xyz, max_length
        )

        if piece_arcs.size == 0:
            return piece_arcs, piece_arcs, piece_start_xyz, np.empty(0)

        # How far along the sequence of pieces each piece starts: a new group starts where
        # that passes a multiple of the maximum length, and where a new ring starts. (From one
        # piece to the next of a ring is the length of the piece, or for the separate points
        # of a multipoint, how far apart they are.)
        steps = np.linalg.norm(piece_start_xyz[1:] - piece_start_xyz[:-1], axis=1)
        length_bins = np.floor(
            np.concatenate(([0.0], np.cumsum(steps))) / max_length
        ).astype(np.int64)
        piece_rings = arc_rings[piece_arcs]
        group_first_pieces = np.flatnonzero(
            np.concatenate(
                (
                    [True],
                    (length_bins[1:] != length_bins[:-1])
                    | (piece_rings[1:] != piece_rings[:-1]),
                )
            )
        )

        # A circle around each group: centred on the mean of the ends of its pieces, and
        # reaching the end furthest from that. These circles are much smaller than a
        # hemisphere, so a circle contains the arcs between the ends in it. (The little added
        # to the radius is for the rounding of an inverse cosine near one.)
        group_centres = np.add.reduceat(
            piece_start_xyz + piece_end_xyz, group_first_pieces, axis=0
        )
        group_centres /= np.linalg.norm(group_centres, axis=1)[:, np.newaxis]
        piece_groups = np.repeat(
            np.arange(group_first_pieces.size),
            np.diff(np.append(group_first_pieces, piece_arcs.size)),
        )
        piece_centres = group_centres[piece_groups]
        group_radii = (
            np.arccos(
                np.clip(
                    np.minimum.reduceat(
                        np.minimum(
                            _dot(piece_start_xyz, piece_centres),
                            _dot(piece_end_xyz, piece_centres),
                        ),
                        group_first_pieces,
                    ),
                    -1.0,
                    1.0,
                )
            )
            + 1e-7
        )
        return piece_arcs, group_first_pieces, group_centres, group_radii

    def _path_graph(self, start_nodes, start_distances):
        """The graph that paths can follow, as a sparse matrix for SciPy's shortest paths.

        Its nodes are the grid nodes, with an edge from each to every neighbour that is open
        to it (as long as the edge between them), and one more node after them: a start, with
        an edge to each of the grid nodes `start_nodes` as long as its `start_distances`.
        """
        grid = self.grid
        neighbour_is_open = self._neighbour_is_open
        num_nodes = neighbour_is_open.shape[0]
        # In compressed sparse row form: the edges of row ``i`` are entries ``row_starts[i]``
        # to ``row_starts[i + 1]`` of the lengths and of the nodes they lead to.
        row_starts = np.empty(num_nodes + 2, dtype=np.int64)
        row_starts[0] = 0
        np.cumsum(neighbour_is_open.sum(axis=1), out=row_starts[1 : num_nodes + 1])
        num_open = int(row_starts[num_nodes])
        row_starts[num_nodes + 1] = num_open + start_nodes.size
        lengths = np.empty(num_open + start_nodes.size)
        np.take(
            grid._edge_lengths,
            grid._neighbour_edges[neighbour_is_open],
            out=lengths[:num_open],
        )
        lengths[num_open:] = start_distances
        nodes = np.empty(lengths.size, dtype=np.int32)
        nodes[:num_open] = grid._neighbours[neighbour_is_open]
        nodes[num_open:] = start_nodes
        return csr_matrix(
            (lengths, nodes, row_starts), shape=(num_nodes + 1, num_nodes + 1)
        )

    def _outside_node_tree(self):
        """A tree of the grid nodes outside the obstacle polygons, and their node indices (the
        tree numbers them in that order). Built when first needed."""
        if self._outside_node_tree_and_indices is None:
            outside_node_indices = np.flatnonzero(self._node_is_outside)
            self._outside_node_tree_and_indices = (
                cKDTree(self.grid.node_xyz[outside_node_indices]),
                outside_node_indices,
            )
        return self._outside_node_tree_and_indices

    def _nodes_outside_obstacle_polygons_near_points(self, points_xyz, extra_distance):
        """The grid nodes outside the obstacle polygons that are near each of some points.

        For each point (a row of the (N, 3) array `points_xyz`), a list of the indices of
        every such node no further from the point than the nearest of them is plus
        `extra_distance` (radians) -- and maybe a few just beyond that.
        """
        outside_node_tree, outside_node_indices = self._outside_node_tree()
        if outside_node_indices.size == 0:
            return [[] for _ in range(points_xyz.shape[0])]

        # The tree measures straight-line distances: a chord of 2 sin(angle / 2).
        nearest_chords, _ = outside_node_tree.query(points_xyz)
        nearest_distances = 2.0 * np.arcsin(np.minimum(0.5 * nearest_chords, 1.0))
        search_distances = np.minimum(
            nearest_distances + extra_distance + 1e-9, math.pi
        )
        nodes_near_points = outside_node_tree.query_ball_point(
            points_xyz, 2.0 * np.sin(0.5 * search_distances) + 1e-9
        )
        return [
            outside_node_indices[nodes_near_point].tolist()
            for nodes_near_point in nodes_near_points
        ]

    def _nodes_outside_obstacle_polygons_near_geometries(
        self, geometries, extra_distance
    ):
        """The grid nodes outside the obstacle polygons that are near each of some geometries.

        Returns ``(node_indices, search_distances)``, each with an entry for each geometry.
        The node indices (an array) include every such node no further from the geometry than
        the nearest of them is plus `extra_distance` (radians), and usually some beyond that.
        Every node that near the geometry is within its search distance (radians) of it.
        """
        num_geometries = len(geometries)
        outside_node_tree, outside_node_indices = self._outside_node_tree()
        if num_geometries == 0 or outside_node_indices.size == 0:
            return [outside_node_indices[:0]] * num_geometries, np.zeros(num_geometries)

        # The middle of each arc of each geometry, with long arcs divided into pieces: every
        # position on a geometry is within half the length of a piece of one of these.
        geometry_arcs = _GeometryArcs(geometries)
        max_piece_length = _GROUP_GRID_SPACINGS * self.grid.spacing_radians
        piece_arcs, piece_start_xyz, piece_end_xyz = _divide_arcs(
            geometry_arcs.xyz[geometry_arcs.start],
            geometry_arcs.xyz[geometry_arcs.end],
            max_piece_length,
        )
        piece_middle_xyz = piece_start_xyz + piece_end_xyz
        piece_middle_xyz /= np.linalg.norm(piece_middle_xyz, axis=1)[:, np.newaxis]
        # Pieces are in the order of their geometries, and every geometry has some.
        piece_geometries = geometry_arcs.geometry[piece_arcs]
        geometry_first_pieces = np.flatnonzero(np.diff(piece_geometries, prepend=-1))

        # The nearest node to a geometry is no further from it than the nearest node to any
        # of those middles is from that middle. So the nodes wanted are within that distance,
        # plus the extra distance, of the geometry: and so within that, plus half a piece, of
        # one of the middles. (The tree measures straight-line distances: a chord of
        # 2 sin(angle / 2).)
        nearest_chords, _ = outside_node_tree.query(piece_middle_xyz)
        nearest_distances = 2.0 * np.arcsin(
            np.minimum(
                0.5 * np.minimum.reduceat(nearest_chords, geometry_first_pieces), 1.0
            )
        )
        search_distances = np.minimum(
            nearest_distances + extra_distance + 0.5 * max_piece_length + 1e-9,
            math.pi,
        )
        nodes_near_pieces = outside_node_tree.query_ball_point(
            piece_middle_xyz,
            (2.0 * np.sin(0.5 * search_distances) + 1e-9)[piece_geometries],
        )

        # The nodes near any piece of each geometry, each node once.
        num_nodes_near_pieces = np.fromiter(
            map(len, nodes_near_pieces), dtype=np.intp, count=piece_arcs.size
        )
        nodes = np.fromiter(
            chain.from_iterable(nodes_near_pieces),
            dtype=np.intp,
            count=int(num_nodes_near_pieces.sum()),
        )
        geometry_of_node, nodes = np.divmod(
            np.unique(
                np.repeat(piece_geometries, num_nodes_near_pieces)
                * outside_node_indices.size
                + nodes
            ),
            outside_node_indices.size,
        )
        node_indices = np.split(
            outside_node_indices[nodes],
            np.searchsorted(geometry_of_node, np.arange(1, num_geometries)),
        )
        return node_indices, search_distances


class DistanceGrid(object):
    def __init__(
        self, obstacle_grid, source_geometries, distance_threshold_radians=None
    ):
        # As pyGPlates says of the same threshold, which it is given below.
        if distance_threshold_radians is not None and math.isnan(
            distance_threshold_radians
        ):
            raise ValueError("Distance threshold must not be NaN.")

        self.obstacle_grid = obstacle_grid
        self.grid = obstacle_grid.grid
        self.distance_threshold_radians = distance_threshold_radians

        # Distance around a source or target geometry that nodes must be within.
        # A grid spacing multiple of 0.5 is slightly too small and 1.0 includes a bit too many nodes.
        self._node_to_geometry_distance_threshold = 0.7 * self.grid.spacing_radians
        self._init_source_distances(source_geometries)

    def shortest_distance(self, target_geometry):
        # If target geometry is a point then use an optimised path.
        if isinstance(target_geometry, pygplates.PointOnSphere):
            nearest_grid_nodes = self.grid.get_nearest_grid_nodes(target_geometry)
            node_distances = self._node_distances

            # Find smoothed distance based with neighbour weights based on distance from target point.
            sum_weights = 0.0
            sum_weighted_distances = 0.0
            any_node_outside_obstacles = False
            for distance_node_to_target, node_index in nearest_grid_nodes:
                node_distance = float(node_distances[node_index])
                if node_distance != math.inf:
                    # Node must be outside obstacles if we have a distance for it.
                    any_node_outside_obstacles = True
                    # If node right on target point then return it.
                    if distance_node_to_target == 0.0:
                        return node_distance
                    # Weight node based on its distance from target geometry.
                    weight = 1.0 / distance_node_to_target
                    sum_weights += weight
                    sum_weighted_distances += weight * node_distance
                elif self.obstacle_grid.node_is_outside_obstacle_polygons[node_index]:
                    # Node is unreachable (has no distance) but is still outside obstacles.
                    any_node_outside_obstacles = True

            if sum_weights != 0.0:
                return sum_weighted_distances / sum_weights
            elif any_node_outside_obstacles:
                # There is at least one nearest node outside obstacles but it is unreachable (has no distance)
                # so return None.
                return
            # else all nearest nodes are inside obstacles so we fall through and use code below
            # which searches wider to find the nearest nodes outside obstacles...

        # Multipoints, polylines and polygons use the code below.

        # Use a quad tree for efficiency - enables to visit closer groups of nodes first and hence
        # reduce the distance threshold such that the further groups (visited afterwards) are culled.
        node_to_target_infos = []
        self._get_node_to_geometry_distances(
            self.grid.root_quad_tree_nodes,
            target_geometry,
            node_to_target_infos,
            # If threshold is None then set it to PI so we have something to compare against...
            (
                self.distance_threshold_radians
                if self.distance_threshold_radians is not None
                else math.pi
            ),
        )

        return self._shortest_distance_via_nodes(node_to_target_infos)

    def shortest_distances(self, target_points):
        """The shortest distance of each of many target points: what `shortest_distance`
        returns for each, but for all of them at once, which is much faster.

        The distances are the same as `shortest_distance` returns to within the rounding of
        the last bit of a number -- and exactly the same on a computer where NumPy rounds an
        inverse cosine as the C library that pyGPlates uses does.

        Parameters
        ----------
        target_points : sequence of pygplates.PointOnSphere

        Returns
        -------
        numpy.ndarray
            The distance (radians) of each point, NaN where `shortest_distance` returns None:
            the point is unreachable from every source, or further than the distance threshold.
        """
        target_points = list(target_points)
        num_points = len(target_points)
        if num_points == 0:
            return np.empty(0)

        points_xyz = _points_to_xyz(target_points)
        node_indices, distances_node_to_target, exists, is_unsure = (
            self.grid._nearest_grid_nodes_of_points(points_xyz)
        )
        # A nearest node has a distance only if it is outside obstacles (and reachable).
        nearest_node_distances = self._node_distances[node_indices]
        has_distance = exists & np.isfinite(nearest_node_distances)

        # Find smoothed distance based with neighbour weights based on distance from target point.
        #
        # The nodes are added one after another (rather than with a sum over an axis, which
        # adds in another order) so that each result is the same, to the last bit, as adding
        # them in a loop over the nodes. A node that does not count adds zero.
        sum_weights = np.zeros(num_points)
        sum_weighted_distances = np.zeros(num_points)
        with np.errstate(divide="ignore", invalid="ignore"):
            for i in range(4):
                # Weight node based on its distance from target geometry.
                weight = np.where(
                    has_distance[:, i], 1.0 / distances_node_to_target[:, i], 0.0
                )
                sum_weights += weight
                sum_weighted_distances += np.where(
                    has_distance[:, i], weight * nearest_node_distances[:, i], 0.0
                )
            # Where no nearest node has a distance this is NaN, which is right unless...
            shortest_distances = sum_weighted_distances / sum_weights

        # ...all nearest nodes are inside obstacles: then search wider to find the nearest
        # nodes outside obstacles.
        any_node_outside_obstacles = (
            exists & self.obstacle_grid._node_is_outside[node_indices]
        ).any(axis=1)
        is_inside_obstacles = np.flatnonzero(~any_node_outside_obstacles & ~is_unsure)
        if is_inside_obstacles.size:
            # The nodes that 'shortest_distance()' ends up with for such a point.
            nodes_near_points = (
                self.obstacle_grid._nodes_outside_obstacle_polygons_near_points(
                    points_xyz[is_inside_obstacles],
                    self._node_to_geometry_distance_threshold,
                )
            )
            node_points = self.grid.node_points
            # If threshold is None then set it to PI so we have something to compare against...
            distance_threshold_radians = (
                self.distance_threshold_radians
                if self.distance_threshold_radians is not None
                else math.pi
            )
            for point_index, nodes_near_point in zip(
                is_inside_obstacles.tolist(), nodes_near_points
            ):
                target_point = target_points[point_index]
                node_to_target_infos = []
                for node_index in nodes_near_point:
                    distance_node_to_target = pygplates.GeometryOnSphere.distance(
                        node_points[node_index],
                        target_point,
                        distance_threshold_radians,
                    )
                    if distance_node_to_target is not None:
                        node_to_target_infos.append(
                            (distance_node_to_target, node_index)
                        )
                shortest_distance = self._shortest_distance_via_nodes(
                    node_to_target_infos
                )
                shortest_distances[point_index] = (
                    np.nan if shortest_distance is None else shortest_distance
                )

        # The few points (usually none) whose nearest nodes are for pyGPlates to work out.
        for point_index in np.flatnonzero(is_unsure).tolist():
            shortest_distance = self.shortest_distance(target_points[point_index])
            shortest_distances[point_index] = (
                np.nan if shortest_distance is None else shortest_distance
            )

        return shortest_distances

    def _shortest_distance_via_nodes(self, node_to_target_infos):
        """The shortest distance of a target by way of the nodes near it: the least sum of a
        node's distance from the target and the node's distance from a source.

        `node_to_target_infos` is a list of ``(distance_node_to_target, node_index)`` that
        includes every node outside the obstacle polygons that is no further from the target
        than the nearest of them is plus `_node_to_geometry_distance_threshold`.
        """
        if not node_to_target_infos:
            return

        node_to_target_infos.sort()
        distance_closest_node_to_target, closest_node_index = node_to_target_infos[0]

        distance_threshold_node_to_target = (
            distance_closest_node_to_target + self._node_to_geometry_distance_threshold
        )
        if distance_threshold_node_to_target > math.pi:
            distance_threshold_node_to_target = math.pi

        node_distances = self._node_distances
        min_distance_node_to_target = None
        for distance_node_to_target, node_index in node_to_target_infos:
            if distance_node_to_target > distance_threshold_node_to_target:
                # Skip all remaining nodes since their distance will be larger (since list sorted by distance).
                break

            node_distance = float(node_distances[node_index])
            if node_distance != math.inf:
                # Find node with shortest distance from source geometry.
                if (
                    min_distance_node_to_target is None
                    or distance_node_to_target + node_distance
                    < min_distance_node_to_target
                ):
                    min_distance_node_to_target = (
                        distance_node_to_target + node_distance
                    )

        # Can be None if the target is unreachable from the source (ie, no path around obstacles) or
        # if the shortest path exceeds a user-specified threshold.
        return min_distance_node_to_target

    def _init_source_distances(self, source_geometries):
        """Find the distance of every reachable grid node from the nearest source geometry.

        Sets `_node_distances`, an array with the distance (radians) of each grid node:
        infinity for a node that is inside an obstacle polygon, cannot be reached from a
        source, or is further from every source than the distance threshold.
        """
        distance_threshold_radians = self.distance_threshold_radians
        obstacle_grid = self.obstacle_grid
        grid = self.grid
        num_nodes = len(grid.node_points)

        # The distance of each grid node that is next to a source geometry from the nearest
        # such source. These are where paths start.
        source_node_distances = {}

        # Find the grid nodes that we will initialise with our source geometries: for each
        # source, the nodes (outside obstacles) no further from it than the nearest of them is
        # plus '_node_to_geometry_distance_threshold'. They are among the nodes found here for
        # all the sources at once, and pyGPlates gives the distance of each from the source.
        source_geometries = list(source_geometries)
        node_points = grid.node_points
        nodes_near_sources, search_distances = (
            obstacle_grid._nodes_outside_obstacle_polygons_near_geometries(
                source_geometries, self._node_to_geometry_distance_threshold
            )
        )
        for source, nodes_near_source, search_distance in zip(
            source_geometries, nodes_near_sources, search_distances.tolist()
        ):
            # A node further than this from the source is not wanted: either it is further
            # than every node that is, or it is beyond the distance threshold.
            node_distance_threshold = (
                search_distance
                if distance_threshold_radians is None
                else min(search_distance, distance_threshold_radians)
            )
            node_to_source_infos = []
            for node_index in nodes_near_source.tolist():
                distance_node_to_source = pygplates.GeometryOnSphere.distance(
                    node_points[node_index], source, node_distance_threshold
                )
                if distance_node_to_source is not None:
                    node_to_source_infos.append((distance_node_to_source, node_index))

            if node_to_source_infos:
                node_to_source_infos.sort()
                distance_closest_node_to_source, closest_node_index = (
                    node_to_source_infos[0]
                )

                # The source geometry might be deep inside the obstacle polygons so we need to expand
                # the minimum distance from source geometry to candidate grid nodes so that grid nodes
                # outside all obstacles can be found and initialised.
                # We choose the closest outside grid node and add the grid spacing to ensure it gets included.
                distance_threshold_node_to_source = (
                    distance_closest_node_to_source
                    + self._node_to_geometry_distance_threshold
                )
                if distance_threshold_node_to_source > math.pi:
                    distance_threshold_node_to_source = math.pi

                for distance_node_to_source, node_index in node_to_source_infos:
                    if distance_node_to_source > distance_threshold_node_to_source:
                        # Skip all remaining nodes since their distance will be larger (since list sorted by distance).
                        break

                    # Keep the distance if first time visiting this grid node, or if it is less
                    # than the distance from a previous source geometry.
                    if distance_node_to_source < source_node_distances.get(
                        node_index, math.inf
                    ):
                        source_node_distances[node_index] = distance_node_to_source

        source_nodes = np.fromiter(
            source_node_distances.keys(),
            dtype=np.int64,
            count=len(source_node_distances),
        )
        source_distances = np.fromiter(
            source_node_distances.values(),
            dtype=np.float64,
            count=len(source_node_distances),
        )

        # Propagate the source grid nodes initialised above to all outside grid nodes within
        # the threshold distance, or until can propagate no further (eg, if blocked by obstacles),
        # using Dijkstra's algorithm.
        #
        # The graph is the edges that are open, plus one more node: a start, with an edge to
        # each source grid node as long as that node's distance from its source. Then the
        # distances of the grid nodes from the start are their distances from the sources.
        # Dijkstra's algorithm gives each node the least, over the nodes with an open edge to
        # it, of that node's distance plus the length of the edge (leaving out any sum that
        # exceeds the threshold). Those sums are the same in whatever order nodes are visited,
        # so the distances do not depend on how the algorithm is implemented.
        graph = obstacle_grid._path_graph(source_nodes, source_distances)
        node_distances = dijkstra(
            graph,
            directed=True,
            indices=num_nodes,
            # No node is within a negative threshold of a source, so there is nowhere to
            # start from and zero does as well (SciPy does not take a negative limit).
            limit=(
                max(distance_threshold_radians, 0.0)
                if distance_threshold_radians is not None
                else np.inf
            ),
        )[:num_nodes]
        # A source grid node keeps the distance from its source even if that is (by the last
        # bit of a number, which is as far over as pyGPlates would return it) over the
        # threshold; nothing is reached from such a node.
        node_distances[source_nodes] = np.minimum(
            node_distances[source_nodes], source_distances
        )
        self._node_distances = node_distances

    def _get_node_to_geometry_distances(
        self,
        quad_tree_nodes,
        geometry,
        node_to_geometry_infos,
        current_distance_threshold_radians,
    ):
        # Sort quad tree nodes by distance.
        # This makes it very quick to converge on the minimum distance and means we can skip
        # processing a large number of subsequently visited nodes that are further away.
        distance_sorted_quad_tree_nodes = []
        for quad_tree_node in quad_tree_nodes:
            distance_geometry_to_quad_tree_node = pygplates.GeometryOnSphere.distance(
                quad_tree_node.bounding_polygon,
                geometry,
                current_distance_threshold_radians,
                geometry1_is_solid=True,
            )
            if distance_geometry_to_quad_tree_node is not None:
                distance_sorted_quad_tree_nodes.append(
                    (distance_geometry_to_quad_tree_node, quad_tree_node)
                )

        if not distance_sorted_quad_tree_nodes:
            return current_distance_threshold_radians

        # Visit the closest quad tree nodes first since they will reduce the distance threshold.
        distance_sorted_quad_tree_nodes.sort(key=lambda d: d[0])
        for (
            distance_geometry_to_quad_tree_node,
            quad_tree_node,
        ) in distance_sorted_quad_tree_nodes:
            if distance_geometry_to_quad_tree_node < current_distance_threshold_radians:
                # Visit child nodes (if internal node) or test each grid point (if leaf node).
                if quad_tree_node.child_quad_tree_nodes:
                    current_distance_threshold_radians = (
                        self._get_node_to_geometry_distances(
                            quad_tree_node.child_quad_tree_nodes,
                            geometry,
                            node_to_geometry_infos,
                            current_distance_threshold_radians,
                        )
                    )
                else:
                    node_points = self.grid.node_points
                    node_to_geometry_distance_threshold = (
                        self._node_to_geometry_distance_threshold
                    )
                    node_is_outside_obstacle_polygons = (
                        self.obstacle_grid.node_is_outside_obstacle_polygons
                    )
                    for node_index in quad_tree_node.grid_node_indices:
                        if node_is_outside_obstacle_polygons[node_index]:
                            distance_node_to_geometry = (
                                pygplates.GeometryOnSphere.distance(
                                    node_points[node_index],
                                    geometry,
                                    current_distance_threshold_radians,
                                )
                            )

                            if distance_node_to_geometry is not None:
                                # Reduce the distance threshold if possible, so we can converge quicker.
                                if (
                                    distance_node_to_geometry
                                    + node_to_geometry_distance_threshold
                                    < current_distance_threshold_radians
                                ):
                                    current_distance_threshold_radians = (
                                        distance_node_to_geometry
                                        + node_to_geometry_distance_threshold
                                    )

                                node_to_geometry_infos.append(
                                    (distance_node_to_geometry, node_index)
                                )

        return current_distance_threshold_radians

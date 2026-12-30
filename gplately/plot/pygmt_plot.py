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
import contextlib, ctypes, io, logging, os, re, tempfile
from pathlib import Path
from typing import Any
import numpy as np
import xarray as xr

from geopandas.geodataframe import GeoDataFrame
import pygplates
from ..grids import sample_grid
from ..raster import Raster
from ..geometry import geographic_circle
from ._raster_image import evenly_spaced
from .plot_engine import PlotEngine
from ..utils.io_utils import to_geographic_data_array, load_data_array_from_netcdf

logger = logging.getLogger("gplately")
pygmt = None
_pygmt_import_attempted = False


def _ensure_pygmt():
    """Import pygmt (and apply its one-time config) on first use, not at module load --
    PyGMT is a large, slow-to-import optional plotting backend (see gplately#451), so
    importing gplately should not pay its cost unless PygmtPlotEngine is actually used.
    """
    global pygmt, _pygmt_import_attempted
    if _pygmt_import_attempted:
        return pygmt
    _pygmt_import_attempted = True
    try:
        import pygmt as _pygmt_module

        _pygmt_module.config(
            FONT_ANNOT=8,
            FONT_LABEL=8,
            FONT=8,
            MAP_TICK_PEN="0.75p",
            MAP_FRAME_PEN="0.75p",
            MAP_TICK_LENGTH_PRIMARY="4p",
        )
        pygmt = _pygmt_module
    except Exception:
        logger.error("Failed to import PyGMT. PyGMT requires Python>=3.11.")
    return pygmt


# What GMT 6.5 to 6.7 does to some grids, without an error, and what deals with it here. (The tests of
# these are those named test_pygmt_... in test_4_rasters.py.)
#
# - It misplaces some global grids that it has from memory, and can crash: `_write_for_gmt`.
# - It guesses whether nodes are the centres of cells, from rounding: `_is_pixel_registered`,
#   `_without_rounding`, `_write_for_gmt`.
# - It believes the range that a file gives for the grid that this is a part of, and leaves a gap in a
#   global grid without its first column again at the end: `_grid_for_gmt`.
# - It takes any grid to be evenly spaced: `evenly_spaced` (in _raster_image.py).
# - It stretches a grid that is on another turn than the map, or across its edge: `_place_on_globe`.
# - It draws one end of a grid that goes nearly all the way round, or never returns: `_columns_on_map`.
# - It shears a grid on a map that is not a whole number of cells wide: `_is_garbled_by_gmt`
#   (https://github.com/GenericMappingTools/gmt/issues/9425, fixed after GMT 6.7.0).
# - It leaves gaps at edges of a map that are curved, unless the grid goes past them, does not read a
#   single row or column, and draws nothing in Mercator if a row is at a pole: `_part_on_map`.
# - It has the slopes of the steps between split cells for its shading: `_shading_of_split_cells`.
# - PyGMT has the region of the first map on a figure only, and GMT that of the last command:
#   `_region_of_map`. And that has only the edges of a map over a pole: `_is_over_a_pole`.
#
# It also draws a coarse grid in as many rows as it reads of it, in most projections: in broad bands on
# a polar map, say. Nothing deals with that.


def _region_of_map(fig, region_of_grid):
    """The west, east, south and north of the map that is being drawn on in a PyGMT figure (the
    last of several, or that of this panel or inset), or None if there is no map yet. Or "unknown", if
    there is a pole inside a map that is not given by its region.

    PyGMT only has the region of the first map, and GMT has one always: without a map, it is that
    of the last command that had one but drew nothing. So such a command is given a region that no
    map has: that of the grid that is to be drawn (`region_of_grid`), less a hair."""
    assert pygmt is not None, "PyGMT must be available to use PygmtPlotEngine."
    if hasattr(fig, "_activate_figure"):
        fig._activate_figure()  # (settings, and what GMT remembers, are of the active figure)
    west, east, south, north = region_of_grid
    no_map = (west, east, south + 1.25e-7, north)
    region = "-R" + "/".join(repr(float(edge)) for edge in no_map)
    size = f"-I{east - west!r}/{north - no_map[2]!r}"
    # (GMT writes to memory, since it can't to some temporary folders.)
    with pygmt.config(GMT_VERBOSE="quiet"):
        with (
            pygmt.clib.Session() as session,
            session.virtualfile_out(kind="grid") as grid,
        ):
            session.call_module("grdmath", [region, size, "0", "=", grid])
        # (Read only, or GMT draws next on the map that it makes up to answer this.)
        with (
            pygmt.config(GMT_HISTORY="readonly"),
            pygmt.clib.Session() as session,
            session.virtualfile_out(kind="dataset") as answer,
        ):
            session.call_module("mapproject", ["-WR", f"->{answer}"])
            (region,) = session.virtualfile_to_dataset(answer, output_type="strings")
    west, east, south, north = (
        float(edge) for edge in region.removeprefix("-R").split("/")
    )
    if np.allclose((west, east, south, north), no_map, rtol=0.0, atol=2e-8):
        return None
    is_globe = east - west >= 360.0 and north - south >= 180.0
    if not is_globe and _is_over_a_pole(west, east, south, north):
        return "unknown"
    return west, east, south, north


def _is_over_a_pole(west, east, south, north):
    """Whether the map that is being drawn on is given by its corners, rather than by its region, and
    has a pole inside it or next to it: one of the Arctic, say. GMT has only its edges between these
    longitudes and latitudes then, and draws all of a grid rightly there, but not a part of it.
    """
    assert pygmt is not None, "PyGMT must be available to use PygmtPlotEngine."
    with (
        pygmt.config(GMT_HISTORY="readonly", GMT_VERBOSE="quiet"),
        pygmt.clib.Session() as session,
    ):
        with session.virtualfile_out(kind="dataset") as answer:
            session.call_module("mapproject", ["-W", f"->{answer}"])
            size = session.virtualfile_to_dataset(answer, output_type="numpy")
        # Where some points are, from corner to corner of the rectangle that the map is in.
        x, y = np.meshgrid(*(np.linspace(0.0, side, 41) for side in np.ravel(size)[:2]))
        with (
            session.virtualfile_in(data=np.column_stack((x.ravel(), y.ravel()))) as xy,
            session.virtualfile_out(kind="dataset") as answer,
        ):
            session.call_module("mapproject", [xy, "-I", f"->{answer}"])
            points = session.virtualfile_to_dataset(answer, output_type="numpy")
    lats = points[:, 1]
    # The corners of the rectangle are on the edges of a map that is given by them. At least one is
    # outside any other, unless its edges are straight, and they are those of its region.
    corner_lons, corner_lats = points[[0, 40, -41, -1]].T
    past_west = np.mod(corner_lons - west + 1e-6, 360.0) - 1e-6
    is_inside = (corner_lats > south - 1e-6) & (corner_lats < north + 1e-6)
    if not (is_inside & (past_west < east - west + 1e-6)).all():
        return False
    # The latitudes in a map are between those of its edges, unless there is a pole in it.
    if (lats < south - 1e-2).any() or (lats > north + 1e-2).any():
        return True
    is_region = np.allclose(
        np.sort(corner_lats), (south, south, north, north), rtol=0.0, atol=1e-2
    )
    return not is_region and (south < -89.0 or north > 89.0)


def _spacing(coords):
    return (coords[-1] - coords[0]) / (len(coords) - 1)


def _cells_in_360(spacing):
    """How many cells of longitude go once round the globe, or None if not a whole number."""
    cells = round(360.0 / spacing)
    return cells if abs(360.0 / spacing - cells) < 1e-2 else None


def _without_rounding(coords):
    """These longitudes or latitudes as they would be but for rounding: exactly evenly spaced, by whole
    arc seconds if they are to 32 bits, and from a multiple of half a cell if nearly from one.

    GMT takes the grid of a file to be so (from 100.3 if it is from 100.30000305, which is 100.3 in
    32 bits), and `_is_garbled_by_gmt` has to know where GMT has it."""
    spacing, cells = _spacing(coords), len(coords) - 1
    even = coords[0] + spacing * np.arange(cells + 1)
    if np.abs(coords - even).max() >= 1e-2 * abs(spacing):
        return coords
    whole = np.round(3600.0 * spacing) / 3600.0
    if whole != 0.0 and abs(whole - spacing) * cells < 1.2e-7 * np.abs(coords).max():
        spacing = whole
    first = np.round(coords[0] / (0.5 * spacing)) * (0.5 * spacing)
    first = first if abs(first - coords[0]) < 1e-2 * abs(spacing) else coords[0]
    return first + spacing * np.arange(cells + 1)


def _is_pixel_registered(lons, lats):
    """Whether the nodes of a grid are the centres of cells: half a cell off a multiple of the
    spacing (0.5 to 359.5 by -89.5 to 89.5, say). GMT has the grid out to the edges of the cells
    then, so not if those are past a pole, or more than once round. (Nodes on -180 and 180, or
    on both poles, can be half a cell off too: an even number of them is.)"""
    lons, lats = _without_rounding(lons), _without_rounding(lats)
    for coords in (lons, lats):
        if abs(np.mod(coords[0] / _spacing(coords), 1.0) - 0.5) > 1e-2:
            return False
    lon_spacing, lat_spacing = _spacing(lons), abs(_spacing(lats))
    return bool(
        lons[-1] - lons[0] + lon_spacing <= 360.0 + 1e-2 * lon_spacing
        and np.max(np.abs(lats)) + 0.5 * lat_spacing <= 90.0 + 1e-2 * lat_spacing
    )


def _place_on_globe(lons, west, half_a_cell):
    """How to draw a grid with these longitudes on a map of the whole globe that starts at
    `west`: the longitude to add to them (some turns), and whether the grid is then across the
    east edge of the map, such as one from 170 to 200 on a map from -180 to 180.

    GMT does not put a grid on the turn that the map is on in all projections, if it is beside
    the map: one from 180 to 250 on that map, which is on it from -180 to -110."""
    spacing = _spacing(lons)
    cells = _cells_in_360(spacing)
    if cells is not None and len(lons) >= cells:
        # It goes all the way round, so the edge is nowhere special in it.
        return 0.0, False
    rounding = 1e-3 * spacing
    turns = -360.0 * np.floor((lons[0] - half_a_cell - west + rounding) / 360.0)
    return turns, bool(lons[-1] + half_a_cell + turns > west + 360.0 + rounding)


def _is_garbled_by_gmt(past_map, size_of_map, spacing, is_pixel_registered):
    """Whether GMT 6.5 to 6.7 draws each row of a grid a column further along than the last, on a map of
    a region. `past_map` is how far the grid goes past the edges of the map, on either side (less
    than 0 where it ends on it), and `size_of_map` how far it is from one edge to the other: in
    degrees of longitude, or of latitude (for which it is the number of rows that goes wrong).

    To fit the colours to the values that are on the map, `grdimage` has the grid end at the edge
    of the map for a moment, if it goes a cell or more past it. That gives it another spacing, if
    the map is not a whole number of cells wide, and the spacing is not put back (in GMT's
    `grdimage_reset_grd_minmax()`). From that, GMT then has the number of columns wrong by one,
    unless the spacing is so little different that it is rounded away. (Not for nodes in cylindrical
    equidistant projections, for which GMT reads no more of a grid than it needs.)"""
    # GMT only reads so much of the grid.
    needed = (0.5 if is_pixel_registered else 1.5) * spacing
    past_map = [
        past - spacing * max(np.floor((past - needed) / spacing + 1e-4), 0.0)
        for past in past_map
    ]
    cells = (size_of_map + sum(past_map)) / spacing
    # (More are garbled if they end there, so they are taken to if they go a cell past but for rounding.)
    cells_then = (
        size_of_map + sum(past for past in past_map if past < (1.0 - 1e-4) * spacing)
    ) / spacing
    cells_then = max(
        cells_then, 1e-9
    )  # (none is on the map, for a pole that is left out)
    return bool(abs(cells * np.round(cells_then) / cells_then - cells) > 0.49)


def _split(places, coords, by_cells, times):
    """The rows or columns of a grid with each cell in so many, or so many steps from each node to the
    next: the place that each is at in the grid (0.2 is between the first two nodes), and their
    coordinates."""
    step = _spacing(coords) / times
    if by_cells:
        steps = np.arange(len(coords) * times)
        return places[steps // times], coords[0] + step * (steps - 0.5 * (times - 1))
    steps = np.arange((len(coords) - 1) * times + 1)
    # (NaN next to one that the grid does not have.)
    is_there = np.isfinite(places[(steps + times - 1) // times])
    places = np.where(is_there, places[steps // times] + steps % times / times, np.nan)
    return places, coords[0] + step * steps


def _largest_part(places, coords, lowest, highest, by_cells, pole=np.inf):
    """The first and last (and one more) of the rows or columns that `_part_on_map` gives GMT, if it is
    to be of these, and whether that is enough."""
    spacing = _spacing(coords)
    half_a_cell = 0.5 * spacing if by_cells else 0.0

    def past_map(part):
        return (
            lowest - (coords[part[0]] - half_a_cell),
            (coords[part[1]] + half_a_cell) - highest,
        )

    is_there = np.isfinite(places)
    to_pole = pole - np.abs(coords) - half_a_cell
    is_at_pole = to_pole < 1e-3 * spacing
    is_past_map = np.where(coords > 0.0, highest < pole - 1e-6, lowest > 1e-6 - pole)
    can_be_given = is_there & ~(is_at_pole & is_past_map)
    on_map = np.flatnonzero(
        _is_needed(coords, lowest, highest, by_cells) & can_be_given
    )
    if len(on_map) == 0:
        return 0, 0, False
    first, last = on_map[0], on_map[-1]
    parts = [
        (first - before, last + after)
        for before in range(min(first, 3) + 1)
        for after in range(min(len(coords) - 1 - last, 3) + 1)
        if can_be_given[first - before : first].all()
        and can_be_given[last + 1 : last + 1 + after].all()
    ]

    def is_round(part):
        # (GMT takes one to go all the way round if it does but for a column, and may never return.)
        return coords[part[1]] - coords[part[0]] > 360.0 - 1.01 * spacing

    # (Without any more, there is less than a cell past the map, and GMT leaves it as it is.)
    parts = [
        part
        for part in parts
        if part == (first, last)
        or not is_round(part)
        and not _is_garbled_by_gmt(past_map(part), highest - lowest, spacing, by_cells)
    ]
    first, last = part = max(
        parts, key=lambda part: (min(past_map(part)), sum(past_map(part)))
    )
    is_end_of_grid = (
        first == 0 or not is_there[first - 1],
        last == len(coords) - 1 or not is_there[last + 1],
    )
    is_enough = (last > first and not is_round(part)) and all(
        past >= 0.499 * spacing or at_pole or (is_end and last - first >= 50)
        for past, at_pole, is_end in zip(
            past_map(part), is_at_pole[[first, last]], is_end_of_grid
        )
    )
    return first, last + 1, is_enough


def _is_needed(coords, lowest, highest, by_cells):
    """Which rows or columns a map from `lowest` to `highest` needs: the cells that any of is on it, or
    the nodes on it and next to it."""
    spacing = _spacing(coords)
    reach = (0.5 if by_cells else 1.0) * spacing
    reach -= 1e-3 * min(spacing, highest - lowest)
    return (coords > lowest - reach) & (coords < highest + reach)


def _part_on_map(places, coords, lowest, highest, by_cells, pole=np.inf):
    """The part of a grid to give GMT for a map that goes from `lowest` to `highest`, of these
    longitudes or latitudes: the place of each of its rows or columns in the grid (of `places`, which
    has NaN for those that the grid does not have), and their coordinates. None of them, if nothing
    of the grid is there, or it only touches the map.

    They are rows and columns of the grid itself, or whole parts of its cells, so that each cell is
    drawn where it is: those that the map needs, and up to 3 more on each side to interpolate with:
    as many as it draws rightly on a map of a region. There is none at a pole that the map does not go
    to: a pole is nowhere in Mercator, and GMT draws nothing then.

    If those are too few, the cells of the grid are split. GMT does not read a grid of a single row or
    column. And it leaves gaps of up to half a cell at edges that are curved, unless the grid goes
    that far past them. A grid that ends there, or on the map, can't (but at a pole there are none),
    so it has at least 50 rows or columns: the gaps are small then. (Or as small as they get with 3
    times those of the grid, or with 2000: a map can end next to a pole.)"""
    spacing = _spacing(coords)
    needed = np.flatnonzero(
        _is_needed(coords, lowest, highest, by_cells) & np.isfinite(places)
    )
    if len(needed) == 0:
        return places[:0], coords[:0]
    half_a_cell = 0.5 * spacing if by_cells else 0.0
    size_on_map = min(coords[needed[-1]] + half_a_cell, highest) - max(
        coords[needed[0]] - half_a_cell, lowest
    )
    if size_on_map < 1e-3 * min(spacing, highest - lowest):
        return places[:0], coords[:0]
    # (Only those near the map, which can be a tiny part of a cell.)
    near = slice(max(needed[0] - 3, 0), needed[-1] + 4)
    places, coords = places[near], coords[near]
    times = 1
    while True:
        split_places, split_coords = _split(places, coords, by_cells, times)
        first, end, is_enough = _largest_part(
            split_places, split_coords, lowest, highest, by_cells, pole
        )
        times = max(times + 1, int(1.5 * times))
        if not by_cells:
            # (Odd: none is half way then between a node that has a value and one that does not.)
            times |= 1
        if is_enough or times * len(coords) > max(2000, 3 * len(coords)):
            # (If there is still only one, it is a hair at the edge of the map.)
            end = end if end - first > 1 else first
            return split_places[first:end], split_coords[first:end]


def _columns_on_map(lons, west, east, by_cells):
    """The part of a grid with these longitudes to give GMT for a map of a region from `west` to
    `east`, as `_part_on_map` has it: on the turn of the map.

    If both ends of a grid that goes nearly all the way round are on the map, it is from one to
    the other, and the place is NaN for the columns between them. GMT would only draw one end. (It
    has some other wide grids on the wrong turn, or never returns.) The narrower end is up to half
    a cell out, if the spacing of the grid does not go into 360 degrees."""
    spacing = _spacing(lons)
    # The turn on which there is most of it on the map.
    turns = 360.0 * np.arange(
        np.floor((west - lons[-1]) / 360.0), np.ceil((east - lons[0]) / 360.0) + 1
    )
    on_map = np.minimum(lons[-1] + turns, east) - np.maximum(lons[0] + turns, west)
    first = lons[0] + turns[np.argmax(on_map)]
    # Counted on from there, past both edges of the map, however often round.
    counts = np.arange(
        np.floor((west - first) / spacing) - 5.0,
        np.ceil((east - first) / spacing) + 6.0,
    )
    columns = round(360.0 / spacing)
    is_there = np.mod(counts, columns) < len(lons)
    places, new_lons = _part_on_map(
        *(np.where(is_there, counts, np.nan), first + spacing * counts),
        *(west, east, by_cells),
    )
    # (There can be one more than go once round.)
    is_on_this_turn = (places >= 0.0) & (places <= len(lons) - 1.0)
    return np.where(is_on_this_turn, places, np.mod(places, columns)), new_lons


def _values_at(values, places, axis):
    """The values of a grid at these places along one of its axes (from `_part_on_map`): NaN where the
    grid has none. Those between two nodes are in between theirs, or that of the nearer one if they
    are not both numbers. After the last column is the first."""
    is_there = np.isfinite(places)
    places = np.where(is_there, places, 0.0)

    def at(whole_places):
        return values.take(np.mod(whole_places.astype(int), values.shape[axis]), axis)

    found = at(np.rint(places))
    part = places - np.floor(places)
    if part.any():
        part = part if axis == 1 else part[:, np.newaxis]
        between = (1.0 - part) * at(np.floor(places)) + part * at(np.ceil(places))
        found = np.where(np.isfinite(between), between, found)
    is_there = is_there if axis == 1 else is_there[:, np.newaxis]
    return np.where(is_there, found, np.nan).astype(values.dtype)


def _grid_for_gmt(grid, is_pixel_registered):
    """A grid with only what GMT needs: its values, in 32 bits as GMT has all grids, and its two
    coordinates, exactly evenly spaced if they are but for rounding. (GMT believes attributes that
    they have from a file, such as the range of a grid that this is a part of.)

    One that goes all the way round does so exactly, and has its first column again at the end,
    unless it is pixel-registered. Without that, some maps have a gap there. And its rows are
    south first: PyGMT has the others half a cell out, if they are pixel-registered."""
    lats, lons = (grid.coords[name].values.astype(float) for name in ("lat", "lon"))
    values = grid.transpose("lat", "lon").values.astype("float32")
    if lats[0] > lats[-1]:
        lats, values = lats[::-1], values[::-1]
    columns = _cells_in_360(_spacing(lons))
    if columns is not None and len(lons) >= columns:
        if not is_pixel_registered and len(lons) == columns:
            values = np.append(values, values[:, :1], axis=1)
        lons = lons[0] + 360.0 / columns * np.arange(values.shape[1])
    lats, lons = np.clip(_without_rounding(lats), -90.0, 90.0), _without_rounding(lons)
    return _as_geographic(values, lats, lons, is_pixel_registered)


def _as_geographic(values, lats, lons, is_pixel_registered):
    """A grid as PyGMT takes it to be on the globe, and registered as it is."""
    coords = {
        "lat": ("lat", lats, {"units": "degrees_north"}),
        "lon": ("lon", lons, {"units": "degrees_east"}),
    }
    grid = xr.DataArray(values, coords=coords, dims=("lat", "lon"), name="z")
    grid.gmt.gtype = 1  # geographic
    grid.gmt.registration = int(is_pixel_registered)
    return grid


def _cells_on_map(places, coords, lowest, highest):
    """Of the rows or columns of a grid whose cells are split (from `_part_on_map`): the places of its
    cells that are on the map, and the index in those of the cell that each row or column is of (of
    the nearest, beside the map)."""
    places = np.nan_to_num(places, nan=-1.0)
    is_first = np.diff(places, prepend=np.nan) != 0.0
    cells, index = places[is_first], np.cumsum(is_first) - 1
    half = 0.499 * _spacing(coords)
    on_map = index[(coords + half > lowest) & (coords - half < highest)]
    on_map = on_map if len(on_map) > 0 else index  # (a map between two cells)
    cells = cells[on_map[0] : on_map[-1] + 1]
    index = np.clip(index - on_map[0], 0, len(cells) - 1)
    return np.where(cells < 0.0, np.nan, cells), index


def _shading_of_split_cells(grid, rows, lats, columns, lons, region, shading):
    """The shading that `grdimage` works out from a grid, with True or such options as "+a45+nt1", for
    the parts of its cells at these places. GMT would have the slopes of the steps between them.

    It is from the cells on the map, as GMT's is: how strong it is depends on their slopes.
    """
    assert pygmt is not None, "PyGMT must be available to use PygmtPlotEngine."
    west, east, south, north = region
    if east - west >= 360.0 - 1e-6:
        west, east = -np.inf, np.inf  # they are all on it, whichever turn they are on
    row_cells, row_index = _cells_on_map(rows, lats, south, north)
    column_cells, column_index = _cells_on_map(columns, lons, west, east)
    if min(len(row_cells), len(column_cells)) < 2:
        return np.zeros((len(rows), len(columns)), dtype="float32")
    values = _values_at(_values_at(grid.values, row_cells, 0), column_cells, 1)
    options = dict(re.findall(r"\+([amn])([^+]*)", "" if shading is True else shading))
    intensities = pygmt.grdgradient(
        grid=_as_geographic(
            values,
            grid.lat.values[row_cells.astype(int)],
            # (Wherever they are: slopes only depend on the latitude.)
            _spacing(grid.lon.values) * (np.arange(len(column_cells)) + 0.5),
            is_pixel_registered=True,
        ),
        azimuth=options.get("a") or "-45",
        normalize=f"{options.get('n') or 't1'}+a{options.get('m') or 0}",
    )
    return intensities.values[np.ix_(row_index, column_index)]


def _region_of_grid(grid, is_pixel_registered):
    """The west, east, south and north of a grid (from `_grid_for_gmt`)."""
    edges = []
    for coords in (grid.lon.values, grid.lat.values):
        half_a_cell = 0.5 * _spacing(coords) if is_pixel_registered else 0.0
        edges += [coords[0] - half_a_cell, coords[-1] + half_a_cell]
    west, east, south, north = (float(edge) for edge in edges)
    # (GMT takes none that are past a pole or more than once round, if only by rounding.)
    return west, min(east, west + 360.0), max(south, -90.0), min(north, 90.0)


def _write_for_gmt(grid, is_pixel_registered, filename):
    """Write a grid (from `_grid_for_gmt`) as a file that says how it is registered. Otherwise GMT
    guesses, from whether its first node is a multiple of its first step, and so from rounding.
    """
    for name in ("lon", "lat"):
        coords = grid.coords[name]
        coords.attrs["actual_range"] = [float(coords[0]), float(coords[-1])]
    grid.to_dataset().assign_attrs(node_offset=np.int32(is_pixel_registered)).to_netcdf(
        filename
    )


def _path_for_gmt(folder):
    """A path of a folder that netCDF can write to and GMT read from, or None if there is none.

    On Windows netCDF can't write to one that is not in ASCII, but such folders have a short name
    that is. And these characters mean something in the names that GMT is given."""
    if os.name == "nt" and not folder.isascii():
        buffer = ctypes.create_unicode_buffer(1024)
        if ctypes.windll.kernel32.GetShortPathNameW(folder, buffer, len(buffer)):
            folder = buffer.value
    can_be_used = folder.isascii() and not set("+=?*[]") & set(folder)
    return Path(folder) if can_be_used else None


def _part_for_map(lons, lats, region, is_pixel_registered):
    """What to give GMT of a grid with these longitudes and latitudes, for a map of this region (from
    `_region_of_map`): the places of its rows in the grid and their latitudes, the same for its
    columns, and whether it is across the east edge of a map of the whole globe. None, if nothing
    of the grid is on the map."""
    rows, columns = np.arange(len(lats)), np.arange(len(lons))
    if region is None or region == "unknown":
        return rows, lats, columns, lons, False  # all of it
    west, east, south, north = region
    rows, lats = _part_on_map(rows, lats, south, north, is_pixel_registered, pole=90.0)
    is_across_the_edge = False
    if east - west >= 360.0 - 1e-6:
        half_a_cell = 0.5 * _spacing(lons) if is_pixel_registered else 0.0
        turns, is_across_the_edge = _place_on_globe(lons, west, half_a_cell)
        lons = lons + turns
    else:
        columns, lons = _columns_on_map(lons, west, east, is_pixel_registered)
    if len(rows) == 0 or len(columns) == 0:
        return None
    return rows, lats, columns, lons, is_across_the_edge


class PygmtPlotEngine(PlotEngine):
    """Use PyGMT for map plotting."""

    # NW's example is at https://gist.github.com/nickywright/f53018a8eda29223cca6f39ab2cfa25d

    def __init__(self):
        _ensure_pygmt()
        assert pygmt is not None, "PyGMT must be available to use PygmtPlotEngine."
        super().__init__()

    def plot_geo_data_frame(self, ax_or_fig, gdf: GeoDataFrame, **kwargs):
        """Use PyGMT to plot geometries in a GeoDataFrame object onto a map.

        Parameters
        ----------
        ax_or_fig : pygmt.Figure()
            pygmt Figure object
        gdf : GeoDataFrame
            GeoPandas GeoDataFrame object
        edgecolor : str
            For polygons, it is the border colour. For polylines, it is the line colour.
            Currently, only colour names are tested and officially supported, for example, "red", "blue", etc.
        facecolor : str
            The colour used to fill the polygon.
        fill : str
            GMT "fill" parameter
        pen : str
            GMT "pen" parameter
        style : str
            GMT "style" parameter
        gmtlabel : str
            GMT "label" parameter for lines and polygons
        pointlabel : str
            Optional label applied only to point geometries.

        """
        line_color = kwargs.pop("edgecolor", "blue")
        line_width = f"{kwargs.pop('linewidth',0.5)}p"

        fill = kwargs.pop("facecolor", None)
        if fill and fill.lower() == "none":
            fill = None
        fill = kwargs.pop("fill", fill)  # the "fill" parameter override the "facecolor"

        if line_color.lower() == "none":
            # line_width = "0"
            # line_color = fill
            pen = None
        else:
            pen = kwargs.pop("pen", f"{line_width},{line_color}")
        style = kwargs.pop("style", None)
        kwargs.pop("label", None)
        label = kwargs.pop("gmtlabel", None)
        point_label = kwargs.pop("pointlabel", None)

        point_geometries = []
        line_geometries = []
        polygon_geometries = []
        for geometry in gdf.geometry:
            geom_type = getattr(geometry, "geom_type", "")
            if geom_type in ("Point", "MultiPoint"):
                point_geometries.append(geometry)
            elif geom_type in ("LineString", "MultiLineString"):
                line_geometries.append(geometry)
            else:
                polygon_geometries.append(geometry)

        if point_geometries:
            point_xs = []
            point_ys = []
            for geometry in point_geometries:
                geom_type = getattr(geometry, "geom_type", "")
                if geom_type == "Point":
                    point_xs.append(geometry.x)
                    point_ys.append(geometry.y)
                elif geom_type == "MultiPoint":
                    for point in getattr(geometry, "geoms", ()):
                        x = getattr(point, "x", None)
                        y = getattr(point, "y", None)
                        if x is None or y is None:
                            continue
                        point_xs.append(x)
                        point_ys.append(y)

            if point_xs and point_ys:
                point_style = kwargs.pop("pointstyle", "c0.08c")
                point_fill = kwargs.pop("pointfill", None)
                if point_fill in (None, "none"):
                    point_fill = line_color
                point_pen = kwargs.pop("pointpen", None)

                ax_or_fig.plot(
                    x=point_xs,
                    y=point_ys,
                    pen=point_pen,
                    fill=point_fill,
                    style=point_style,
                    transparency=0,
                    label=point_label,
                    **kwargs,
                )

        if line_geometries:
            line_gdf = GeoDataFrame(
                {"geometry": line_geometries}, geometry="geometry", crs=gdf.crs
            )
            ax_or_fig.plot(
                data=line_gdf.geometry,
                pen=pen,
                transparency=0,
                label=label,
                **kwargs,
            )

        if not polygon_geometries:
            return ax_or_fig

        gdf = GeoDataFrame(
            {"geometry": polygon_geometries}, geometry="geometry", crs=gdf.crs
        )

        ax_or_fig.plot(
            data=gdf.geometry,
            pen=pen,
            fill=fill,
            style=style,
            transparency=0,
            label=label,
        )

    def plot_pygplates_features(self, ax_or_fig, features, **kwargs):
        """Use PyGMT to plot one or more pygplates features onto a map.

        Parameters
        ----------
        ax_or_fig : pygmt.Figure()
            pygmt Figure object
        features : pygplates.Feature or list of pygplates.Feature
            One or more pygplates.Feature objects to be plotted.
        edgecolor : str
            For polygons, it is the border colour. For polylines, it is the line colour.
        facecolor : str
            The colour used to fill the polygon.
        fill : str
            GMT "fill" parameter
        pen : str
            GMT "pen" parameter

        Warnings
        --------
        This method will not check features' valid time. It just simply plots all the geometries in the features.
        You need to filter features by valid time yourself before passing them to this method if you want to plot features at a specific time.

        .. seealso::

            Use the class :class:`ValidTimeFilter` for filtering features by valid time.
        """
        from gplately.geometry import pygplates_to_shapely

        if isinstance(features, pygplates.Feature):
            features = [features]

        shapely_geometries = []
        for feature in features:
            geometries = feature.get_all_geometries()  # type: ignore
            if not geometries:
                continue

            for geometry in geometries:
                shapely_geometry = pygplates_to_shapely(geometry)  # type: ignore
                if shapely_geometry is not None:
                    shapely_geometries.append(shapely_geometry)

        gdf = GeoDataFrame(
            {"geometry": shapely_geometries}, geometry="geometry", crs="EPSG:4326"
        )
        if len(gdf) == 0:
            return ax_or_fig

        return self.plot_geo_data_frame(ax_or_fig, gdf, **kwargs)

    def plot_subduction_zones(
        self,
        ax_or_fig,
        gdf_subduction_left: GeoDataFrame,
        gdf_subduction_right: GeoDataFrame,
        color="blue",
        **kwargs,
    ):
        """Use PyGMT to plot subduction zones with "teeth"

        Parameters
        ----------
        ax_or_fig : pygmt.Figure()
            pygmt Figure object
        gdf_subduction_left : GeoDataFrame
            subduction zone with "left" polarity
        gdf_subduction_right : GeoDataFrame
            subduction zone with "right" polarity
        color : str
            The colour used to fill the "teeth".
        gmtlabel : str
            GMT "label" parameter
        """
        label = kwargs.pop("gmtlabel", None)

        ax_or_fig.plot(
            data=gdf_subduction_left,
            pen=f"0.5p,{color}",
            fill=color,
            style="f0.2/0.08+l+t",
            label=label,
        )
        ax_or_fig.plot(
            data=gdf_subduction_right,
            pen=f"0.5p,{color}",
            fill=color,
            style="f0.2/0.08+r+t",
        )

    def plot_grid(
        self,
        ax_or_fig,
        grid,
        projection=None,
        extent=(-180, 180, -90, 90),
        cmap="gmt/geo",
        nan_transparent=False,
        shading=None,
        **kwargs,
    ):
        """Use PyGMT to plot a grid onto a map.

        Without a map on the figure yet, it gets one of the region of the grid. Nothing is drawn if
        none of the grid is on the map.

        A grid is drawn out to the edges of its cells if they are half a cell off multiples of its
        spacing (0.5 to 359.5 by -89.5 to 89.5, say), and from its first node to its last otherwise.

        GMT has the grid as a temporary file. If it cannot (on Windows, with some temporary folders
        whose names are not in ASCII), it has it from memory, and GMT 6.5 then misplaces some global
        grids on maps that are not of the whole globe.

        Parameters
        ----------
        ax_or_fig : pygmt.Figure()
            A PyGMT Figure object.
        grid : Raster
            A gplately Raster object or 2D array-like grid data.
        projection : str
            Not used currently.
        extent : str or tuple
            Not used currently.
        cmap : str
            A built-in GMT colormaps name or a CPT file path.
        nan_transparent : bool
            If True, NaN values in the grid will be plotted as transparent. Otherwise they have the
            colour that the colour map has for them, and so can the parts of the map beside a
            regional grid that is across its edge (or, in most projections, any regional grid).
            Not with `shading`: GMT draws nothing then.
        shading : bool, str, or grid-like, optional
            Apply illumination/hillshading to the grid image. Accepted values are:

            - ``True``: use default shading parameters (equivalent to GMT ``-I+d``).
            - A string such as ``"+a315+ne0.6"`` to pass directly as the GMT ``-I``
              option (azimuth and intensity specification).
            - An ``xarray.DataArray``, the :func:`pygmt.grdgradient` will be called upon this DataArray inside this function to compute the illumination grid from the provided data array.
            - Full file path pointing to a grid which will be used for illumination. The :func:`pygmt.grdgradient` will be called upon the grid inside this function.
            - ``None`` (default): no shading is applied.
        **kwargs :
            Not used currently.
        """

        if not isinstance(grid, Raster):
            grid = Raster(to_geographic_data_array(xr.DataArray(grid)))
        data = to_geographic_data_array(evenly_spaced(grid).to_data_array())

        # check exisence if cmap is a CPT file
        if cmap.endswith(".cpt"):
            if not Path(cmap).exists():
                raise FileNotFoundError(f"The CPT file '{cmap}' does not exist.")

        if min(data.shape) < 2:
            raise ValueError("PyGMT cannot draw a grid of a single row or column.")
        grdimage_kwargs: dict[str, Any] = dict(
            cmap=cmap, nan_transparent=nan_transparent, shading=shading
        )

        if shading is not None:
            if isinstance(shading, (str, bytes, os.PathLike)) and os.path.isfile(
                shading
            ):
                shading = load_data_array_from_netcdf(shading)
            # check if shading is a xr.DataArray, if so, check the shape and coordinates
            # to make sure it matches the grid data, then pass it to grdimage_kwargs
            if isinstance(shading, xr.DataArray):
                assert (
                    pygmt is not None
                ), "PyGMT must be available to use PygmtPlotEngine."
                shading_raster = Raster(shading)
                even_shading = evenly_spaced(shading_raster)
                if even_shading is not shading_raster:
                    # (Interpolated, so that its slopes are.)
                    shading = shading_raster.resize(
                        *even_shading.shape[::-1], method="linear"
                    ).to_data_array()
                shading = pygmt.grdgradient(grid=shading, radiance=[315, 45])
                shading = to_geographic_data_array(shading)
                if shading.shape != data.shape or not all(
                    shading.coords[dim].equals(data.coords[dim]) for dim in data.dims
                ):
                    # try to resample the shading to match the grid data
                    lat_coords, lon_coords = xr.broadcast(
                        data.coords["lat"], data.coords["lon"]
                    )
                    resampled = sample_grid(
                        lat=lat_coords.values,
                        lon=lon_coords.values,
                        grid=shading.data,
                        # (Its own, which need not be that of the data.)
                        extent=tuple(
                            float(shading.coords[name][end])
                            for name in ("lon", "lat")
                            for end in (0, -1)
                        ),
                    )
                    shading = data.copy(data=resampled)

        is_pixel_registered = _is_pixel_registered(
            *(data.coords[name].values.astype(float) for name in ("lon", "lat"))
        )
        grids = {"grid": _grid_for_gmt(data, is_pixel_registered)}
        if isinstance(shading, xr.DataArray):  # (on the coordinates of the data)
            grids["shading"] = _grid_for_gmt(shading, is_pixel_registered)
        lons, lats = (grids["grid"][name].values for name in ("lon", "lat"))
        region_of_grid = _region_of_grid(grids["grid"], is_pixel_registered)
        try:
            region = _region_of_map(ax_or_fig, region_of_grid)
        except Exception as error:
            # (GMT can draw the grid even so.)
            logger.warning(
                f"GMT did not say what map there is, so the grid can be out of place: {error}"
            )
            region = "unknown"
        part = _part_for_map(lons, lats, region, is_pixel_registered)
        if part is None:
            # (GMT can leave a figure that can't be saved, if they only touch.)
            logger.warning("None of the grid is on the map.")
            return
        rows, lats, columns, lons, is_across_the_edge = part
        if is_across_the_edge:
            # Have GMT project the grid, which puts it on both sides. It does so anyway, but in
            # cylindrical equidistant projections: there, it stretches such a grid over the map.
            grdimage_kwargs["dpi"] = 300

        values_for_gmt = {
            name: _values_at(
                _values_at(some_grid.values, rows, axis=0), columns, axis=1
            )
            for name, some_grid in grids.items()
        }
        is_split = (np.diff(rows) == 0.0).any() or (np.diff(columns) == 0.0).any()
        if is_split and (shading is True or str(shading).startswith("+")):
            values_for_gmt["shading"] = _shading_of_split_cells(
                grids["grid"], rows, lats, columns, lons, region, shading
            )

        # As files, since GMT 6.5 misplaces some global grids that it has from memory, on maps that
        # are not of the whole globe (around a pole, or in Mercator), and can crash.
        with tempfile.TemporaryDirectory() as folder:
            path = _path_for_gmt(folder)
            for name, values in values_for_gmt.items():
                grid_for_gmt = _as_geographic(values, lats, lons, is_pixel_registered)
                if path is not None:
                    filename = str(path / f"{name}.nc")
                    _write_for_gmt(grid_for_gmt, is_pixel_registered, filename)
                    grid_for_gmt = filename
                grdimage_kwargs[name] = grid_for_gmt
            if region is not None:
                ax_or_fig.grdimage(**grdimage_kwargs)
                return
            # The map that GMT makes for a grid if there is none: as wide as the panel, in a
            # subplot (which is an error if this is not one), or else no more than 15 cm either
            # way. (GMT could take the region of another command for that of the grid.)
            grdimage_kwargs["region"] = region_of_grid
            try:
                # (GMT says how to use it, at length, if it can't take a projection.)
                with contextlib.redirect_stderr(io.StringIO()):
                    ax_or_fig.grdimage(**grdimage_kwargs, projection="Q?")
            except Exception:
                ax_or_fig.grdimage(**grdimage_kwargs, projection="Q15c+du")

    def plot_plate_motion_vectors(
        self,
        ax_or_fig,
        gdf_motion_vectors: GeoDataFrame,
        projection=None,
        scale_factor=1.0,
        color="black",
        **kwargs,
    ):

        return ax_or_fig.velo(
            data=gdf_motion_vectors,
            spec="e0.2/0.39/18",  # arrows + ellipses; 0.2 cm/(mm/yr); 1-sigma
            vector="0.1c+p1p+e+gred",  # arrowhead 0.1 cm, red fill
            pen=f"0.3p,{color}",
            fill=color,  # arrow fill (v0.12+)
            uncertaintyfill="lightgray@50",  # ellipse fill (v0.12+, no underscore)
        )

    def plot_pole(self, ax_or_fig, lon, lat, a95, color="green"):
        """Plot a paleomagnetic pole onto a map using PyGMT."""
        lons, lats = geographic_circle(lon, lat, a95)
        # Filled polygon
        ax_or_fig.plot(
            x=lons,
            y=lats,
            fill=f"{color}@60",
            pen="1.5p,black",
            straight_line=False,  # use great-circle segments between vertices
            close=True,
        )

        # Centre marker
        ax_or_fig.plot(
            x=[lon],
            y=[lat],
            style="c0.25c",  # circle symbol, 0.25 cm diameter
            fill="white",
            pen="1p,black",
        )
        return ax_or_fig

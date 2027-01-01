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

"""How a :class:`gplately.Raster` is drawn: as an image, by Matplotlib and Cartopy, and as a grid of
GMT. Both have all rows and columns the same distance apart."""

import numpy as np
from cartopy.crs import PlateCarree as _PlateCarree
from cartopy.mpl.geoaxes import GeoAxes as _GeoAxes

from ..grids._grids import _is_evenly_spaced
from ..lib.move_raster import goes_all_the_way_round, spacing_of


def draw_image(ax, data, extent, take=None, origin="lower", transform=None, **kwargs):
    """``imshow()`` of some data, on axes of Matplotlib or a map of Cartopy.

    A 2-D ``alpha`` among `kwargs` has a value for each of the data. The `extent` of the image is
    that of what `take` takes from both, if it is given (see `image_of_nodes`)."""
    if take is None:
        take = np.asanyarray
    data = take(data)
    if np.ndim(kwargs.get("alpha")) == 2:
        kwargs["alpha"] = take(np.asarray(kwargs["alpha"]))
        if origin == "upper":
            # (Cartopy turns over the image, but not this.)
            data, origin = data[::-1], "lower"
            kwargs["alpha"] = kwargs["alpha"][::-1]
        # (Or Matplotlib 3.10.0 leaves it out, unless the image is drawn at 3 times its size.)
        kwargs.setdefault("interpolation_stage", "data")
    if isinstance(ax, _GeoAxes):
        transform, extent = _centred_on_image(ax, transform, extent)
    if transform is not None:
        kwargs["transform"] = transform
    return ax.imshow(data, origin=origin, extent=extent, **kwargs)


def image_of_nodes(lons, lats, on_map=True):
    """The extent of an image of a raster with these longitudes and latitudes, and a function that
    takes the rows and columns to draw from its data, or from another array for them (of
    transparency, say).

    Those are its own, if they are evenly spaced (see `evenly_spaced_nodes`). On a map of Cartopy,
    they are from 180 W to 180 E if it goes all the way round (see `_columns_from_180_west`).
    """
    rows, lats = evenly_spaced_nodes(lats, is_longitude=False)
    columns, lons = evenly_spaced_nodes(lons, is_longitude=True)
    moved = None
    if on_map:
        moved, lons = _columns_from_180_west(lons)

    def take(values):
        values = values if rows is None else values[rows]
        for some_columns in (columns, moved):
            values = values if some_columns is None else values[:, some_columns]
        return values

    extent = image_extent_of_nodes(
        (lons[0], lons[-1], np.min(lats), np.max(lats)),
        (len(lats), len(lons)),
        # (From 180 W, it is where Cartopy draws all of it.)
        on_map=on_map and moved is None,
    )
    return extent, take


def image_extent_of_nodes(extent, shape, on_map=True):
    """The edges of the cells of a grid as an image, for ``imshow()``: half a cell out from its
    nodes, whose longitudes and latitudes go from first to last as `extent` has them. For a map
    of Cartopy, or else (if not `on_map`) at the longitudes given."""

    def edges(first, last, size):
        half_a_cell = 0.5 * (last - first) / (size - 1) if size > 1 else 0.5
        return float(first - half_a_cell), float(last + half_a_cell)

    west, east = edges(extent[0], extent[1], shape[1])
    if on_map:
        # Cartopy draws an image that starts at or after 180 at 180 degrees from where it is,
        # and leaves out the part of one that is before -180.
        if min(extent[:2]) >= 180.0:
            west, east = west - 360.0, east - 360.0
        elif min(extent[:2]) < -180.0 - 1e-6:
            west, east = west + 360.0, east + 360.0
    return (west, east, *edges(extent[2], extent[3], shape[0]))


def _centred_on_image(ax, transform, extent):
    """The projection and extent of an image to give a map of Cartopy: those that it has, or if it
    is of a region that goes past 180 degrees, those on a `PlateCarree` centred on it. Cartopy wraps
    each cell of it otherwise, which takes minutes for an image of many."""
    west, east = extent[:2]
    if (
        transform != _PlateCarree()
        or not -180.0 <= west < 180.0 < east
        # (That is drawn as it is.)
        or (ax.projection == transform and east <= 180.0 + transform.threshold)
    ):
        return transform, extent
    middle = 0.5 * (west + east)
    if ax.projection == _PlateCarree(central_longitude=middle):
        middle -= 1.0  # (or the map would zoom in on it)
    extent = (west - middle, east - middle, *extent[2:])
    return _PlateCarree(central_longitude=middle), extent


def _columns_from_180_west(lons):
    """The columns of a raster with these longitudes, and their longitudes, to draw it with on a map
    of Cartopy from 180 W to 180 E, if it goes all the way round: on 0 to 360, say. The first of
    them is at the end too, or the last at the start, if there is more of the map there. None and
    `lons` for a raster to draw as it is.

    Cartopy draws an image that is within the bounds of a map (to half a degree) as it is, if it is
    of the same projection. It resamples any other to 750 rows, which is slower, and coarser than
    many grids.
    """
    lons = np.asarray(lons, dtype=float)
    spacing = spacing_of(lons)
    rounding = 1e-2 * spacing
    # A cell reaches the edge of the map if its node is this far from Greenwich.
    limit = 180.0 - 0.5 * spacing - rounding
    is_from_180_west = (
        -180.0 - rounding <= np.min(lons) <= -limit
        and limit <= np.max(lons) <= 180.0 + rounding
    )
    if is_from_180_west or not goes_all_the_way_round(lons):
        return None, lons
    # From -180 up to 180, which is -180 again (as one a hair to the west of it is).
    signed_lons = np.mod(lons + 180.0 + rounding, 360.0) - 180.0 - rounding
    columns = np.argsort(signed_lons)
    signed_lons = signed_lons[columns]
    is_first = np.diff(signed_lons, prepend=-np.inf) > 2.0 * rounding
    columns, signed_lons = columns[is_first], signed_lons[is_first]
    more = int(signed_lons[0] > -limit), int(signed_lons[-1] < limit)
    columns, signed_lons = (
        np.pad(values, more, mode="wrap") for values in (columns, signed_lons)
    )
    signed_lons[: more[0]] -= 360.0
    signed_lons[len(signed_lons) - more[1] :] += 360.0
    if not _is_evenly_spaced(signed_lons):
        return None, lons  # an image is: at a spacing that does not divide 360, say
    return columns, signed_lons


def evenly_spaced(raster):
    """This raster, or one with its values at evenly spaced nodes if its own are not (see
    `evenly_spaced_nodes`), to draw with PyGMT."""
    rows, lats = evenly_spaced_nodes(raster.lats, is_longitude=False)
    columns, lons = evenly_spaced_nodes(raster.lons, is_longitude=True)
    if rows is None and columns is None:
        return raster
    # (GMT draws a grid from its first node to its last along both axes, or out to the edges of
    # its cells along both. So this goes from edge to edge of the cells of both, unless it has
    # no edge.)
    if rows is None:
        rows, lats = evenly_spaced_nodes(raster.lats, False, or_none=False)
    if columns is None and not goes_all_the_way_round(raster.lons):
        columns, lons = evenly_spaced_nodes(raster.lons, True, or_none=False)
    data = raster.data if rows is None else raster.data[rows]
    data = data if columns is None else data[:, columns]
    return raster.__class__(data, lons=lons, lats=lats)


def evenly_spaced_nodes(coords, is_longitude, or_none=True):
    """How to draw the longitudes or latitudes of a raster that are not evenly spaced, as those of
    an image and of a grid of GMT are.

    Returns the index of the row or column that each of some evenly spaced nodes takes its values
    from, and their coordinates: in the same order as `coords`, from one edge of the raster to the
    other (or all the way round), and close enough together for its narrowest cells. Or None and
    `coords`, if those can be drawn as they are (and `or_none`).

    A raster reaches a pole that is less than a cell from its last row, as it does if it is
    sampled. So Gaussian latitudes, which are as good as evenly spaced, are not drawn as they are.
    """
    coords = np.asarray(coords, dtype=float)
    if len(coords) < 2:
        return None, coords
    if coords[0] > coords[-1]:
        index, nodes = evenly_spaced_nodes(coords[::-1], is_longitude, or_none)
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
    if or_none and _is_evenly_spaced(coords) and not is_short_of_a_pole:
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

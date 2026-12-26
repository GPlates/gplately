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
import contextlib, ctypes, io, logging, os, tempfile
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


def _region_of_map(fig, region_of_grid):
    """The west, east, south and north of the map that is being drawn on in a PyGMT figure (the
    last of several, or that of this panel or inset), or None if there is no map yet.

    PyGMT only has the region of the first map, and GMT has one always: without a map, it is that
    of the last command that had one but drew nothing. So such a command is given a region that no
    map has: that of the grid that is to be drawn (`region_of_grid`), less a hair."""
    assert pygmt is not None, "PyGMT must be available to use PygmtPlotEngine."
    if hasattr(fig, "_activate_figure"):
        fig._activate_figure()  # (settings, and what GMT remembers, are of the active figure)
    west, east, south, north = region_of_grid
    no_map = (west, east, south + 1.25e-7, north)
    try:
        with (
            pygmt.config(GMT_VERBOSE="quiet"),
            pygmt.helpers.GMTTempFile(suffix=".nc") as grid_file,
            pygmt.helpers.GMTTempFile() as file,
        ):
            region = "-R" + "/".join(repr(float(edge)) for edge in no_map)
            size = f"-I{east - west!r}/{north - no_map[2]!r}"
            with pygmt.clib.Session() as session:
                session.call_module("grdmath", [region, size, "0", "=", grid_file.name])
            # (Read only, or GMT draws next on the map that it makes up to answer this.)
            with pygmt.config(GMT_HISTORY="readonly"), pygmt.clib.Session() as session:
                session.call_module("mapproject", ["-WR", f"->{file.name}"])
            edges = file.read().strip().removeprefix("-R").split("/")
        west, east, south, north = (float(edge) for edge in edges)
    except Exception as error:
        logger.debug(f"GMT did not say what map there is: {error}")
        try:
            return tuple(float(edge) for edge in fig.region)
        except Exception:
            return None
    if np.allclose((west, east, south, north), no_map, rtol=0.0, atol=2e-8):
        return None
    return west, east, south, north


def _spacing(coords):
    return (coords[-1] - coords[0]) / (len(coords) - 1)


def _is_pixel_registered(lons, lats):
    """Whether the nodes of a grid are the centres of cells: half a cell off a multiple of the
    spacing (0.5 to 359.5 by -89.5 to 89.5, say). GMT has the grid out to the edges of the cells
    then, so not if those are past a pole, or more than once round. (Nodes on -180 and 180, or
    on both poles, can be half a cell off too: an even number of them is.)"""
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
    columns = 360.0 / spacing
    if len(lons) > columns - 1e-3 and abs(columns - round(columns)) < 1e-3:
        # It goes all the way round, so the edge is nowhere special in it.
        return 0.0, False
    rounding = 1e-3 * spacing
    turns = -360.0 * np.floor((lons[0] - half_a_cell - west + rounding) / 360.0)
    return turns, bool(lons[-1] + half_a_cell + turns > west + 360.0 + rounding)


def _part_on_map(lons, west, east, half_a_cell):
    """The part of a grid with these longitudes that is on a map of a region from `west` to
    `east`: the index of each of its columns, and their longitudes, on the turn of the map. (No
    columns, if there is nothing of it there.)

    If both ends of a grid that goes nearly all the way round are on the map, it is from one to
    the other, and the index is -1 for the columns between them. GMT would only draw one end. (It
    has some other wide grids on the wrong turn, or never returns.)"""
    spacing = _spacing(lons)
    in_360 = 360.0 / spacing  # columns
    is_whole = abs(in_360 - round(in_360)) < 1e-3
    # On each turn, the columns that are on the map or beside it, and some more for GMT to
    # interpolate with. But not if the grid only touches the map there.
    margin = 3
    pieces = []
    for turn in range(
        int(np.floor((west - lons[-1] - half_a_cell) / 360.0)),
        int(np.ceil((east - lons[0] + half_a_cell) / 360.0)) + 1,
    ):
        on_turn = lons + 360.0 * turn
        width = min(on_turn[-1] + half_a_cell, east) - max(
            on_turn[0] - half_a_cell, west
        )
        if width > 1e-3 * spacing:
            on_map = np.flatnonzero(
                (on_turn > west - spacing) & (on_turn < east + spacing)
            )
            first = max(on_map[0] - margin, 0)
            last = min(on_map[-1] + margin, len(lons) - 1)
            pieces.append((turn, first, last, width))
    if len(pieces) == 0:
        return np.array([], dtype=int), np.array([])
    if len(pieces) == 1 or not is_whole:
        # (Of two ends whose columns are not a whole number of cells apart, the wider.)
        turn, first, last, _ = max(pieces, key=lambda piece: piece[3])
        columns = np.arange(first, last + 1)
        return columns, lons[columns] + 360.0 * turn
    # Every column from the first to the last, counted from the first of the grid.
    in_360 = int(round(in_360))
    counts = np.arange(
        pieces[0][1] + in_360 * pieces[0][0], pieces[-1][2] + in_360 * pieces[-1][0] + 1
    )
    columns = np.mod(counts, in_360)
    return np.where(columns < len(lons), columns, -1), lons[0] + spacing * counts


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
    lats, lons = (
        even if np.abs(coords - even).max() < 1e-2 * _spacing(coords) else coords
        for coords, even in (
            (coords, np.linspace(coords[0], coords[-1], len(coords)))
            for coords in (lats, lons)
        )
    )
    columns = int(round(360.0 / _spacing(lons)))
    if len(lons) >= columns and abs(360.0 / _spacing(lons) - columns) < 1e-2:
        spacing = 360.0 / columns
        # (The first is a multiple of half a cell too, if it is but for rounding.)
        half_cells = np.round(lons[0] / (0.5 * spacing))
        first = half_cells * 0.5 * spacing
        first = first if abs(first - lons[0]) < 1e-2 * spacing else lons[0]
        if not is_pixel_registered and len(lons) == columns:
            values = np.append(values, values[:, :1], axis=1)
        lons = first + spacing * np.arange(values.shape[1])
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
    grid = grid.copy()
    for name in ("lon", "lat"):
        coords = grid.coords[name]
        coords.attrs["actual_range"] = [float(coords[0]), float(coords[-1])]
    grid.to_dataset().assign_attrs(node_offset=np.int32(is_pixel_registered)).to_netcdf(
        filename
    )


def _path_for_gmt(folder):
    """A path of a folder that netCDF can write to and GMT read from, or None if there is none.

    On Windows neither takes one that is not in ASCII, but such folders have a short name that is.
    And these characters mean something in the names that GMT is given."""
    if os.name == "nt" and not folder.isascii():
        buffer = ctypes.create_unicode_buffer(1024)
        if ctypes.windll.kernel32.GetShortPathNameW(folder, buffer, len(buffer)):
            folder = buffer.value
    can_be_used = folder.isascii() and not set("+=?*[]'`") & set(folder)
    return Path(folder) if can_be_used else None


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
            (xmin, xmax, ymin, ymax). See details at
            https://www.pygmt.org/dev/tutorials/basics/regions.html
        cmap : str
            A built-in GMT colormaps name or a CPT file path.
        nan_transparent : bool
            If True, NaN values in the grid will be plotted as transparent. Otherwise they have the
            colour that the colour map has for them, and so can the parts of the map beside a
            regional grid that is across its edge (or, in most projections, any regional grid).
        shading : bool, str, or grid-like, optional
            Apply illumination/hillshading to the grid image. Accepted values are:

            - ``True``: use default shading parameters (equivalent to GMT ``-I+d``).
            - A string such as ``"+a315+ne0.6"`` to pass directly as the GMT ``-I``
              option (azimuth and intensity specification).
            - An ``xarray.DataArray``, the :func:`pygmt.grdgradient` will be called upon this DataArray inside this function to compute the illumination grid from the provided data array.
            - Full file path pointing to a grid which will be used for illumination. The :func:`pygmt.grdgradient` will be called upon the grid inside this function.
            - ``None`` (default): no shading is applied.
        **kwargs :
            Additional keyword arguments.
        """

        # we need to convert the grid data to xarray.DataArray for pygmt.grdimage().
        if isinstance(grid, Raster):
            grid = evenly_spaced(grid)
            data = xr.DataArray(
                data=grid.data,
                dims=["lat", "lon"],
                coords=dict(
                    lon=(["lon"], grid.lons),
                    lat=(["lat"], grid.lats),
                ),
            )
        else:
            data = xr.DataArray(grid)

        # check exisence if cmap is a CPT file
        if cmap.endswith(".cpt"):
            if not Path(cmap).exists():
                raise FileNotFoundError(f"The CPT file '{cmap}' does not exist.")

        data = to_geographic_data_array(data)
        if min(data.shape) < 2:
            raise ValueError("PyGMT cannot draw a grid of a single row or column.")
        grdimage_kwargs: dict[str, Any] = dict(
            grid=data,
            cmap=cmap,
            nan_transparent=nan_transparent,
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
            grdimage_kwargs["shading"] = shading

        is_pixel_registered = _is_pixel_registered(
            *(data.coords[name].values.astype(float) for name in ("lon", "lat"))
        )
        grids = {"grid": _grid_for_gmt(data, is_pixel_registered)}
        if isinstance(shading, xr.DataArray):  # (on the coordinates of the data)
            grids["shading"] = _grid_for_gmt(shading, is_pixel_registered)
        lons, lats = (grids["grid"][name].values for name in ("lon", "lat"))
        region_of_grid = _region_of_grid(grids["grid"], is_pixel_registered)
        region = _region_of_map(ax_or_fig, region_of_grid)
        columns = np.arange(len(lons))
        maps: list = [{}]  # what to give GMT of the map: nothing, if there is one
        if region is None:
            # The map that GMT makes for a grid if there is none: as wide as the panel, in a
            # subplot (which is an error if this is not one), or else no more than 15 cm either
            # way. (GMT could take the region of another command for that of the grid.)
            maps = [
                dict(region=region_of_grid, projection=projection)
                for projection in ("Q?", "Q15c+du")
            ]
        else:
            west, east, south, north = region
            half_a_cell = 0.5 * _spacing(lons) if is_pixel_registered else 0.0
            is_on_map = region_of_grid[2] < north and region_of_grid[3] > south
            if east - west >= 360.0 - 1e-6:
                turns, is_across_the_edge = _place_on_globe(lons, west, half_a_cell)
                lons = lons + turns
                if is_across_the_edge:
                    # Have GMT project the grid, which puts it on both sides. It does so anyway,
                    # but in cylindrical equidistant projections: there, it stretches such a grid
                    # over the map.
                    grdimage_kwargs["dpi"] = 300
            else:
                columns, lons = _part_on_map(lons, west, east, half_a_cell)
                is_on_map = is_on_map and len(columns) > 0
            if not is_on_map:
                # (GMT can leave a figure that can't be saved, if they only touch.)
                logger.warning("None of the grid is on the map.")
                return

        # As files, since GMT 6.5 misplaces some global grids that it has from memory, on maps that
        # are not of the whole globe (around a pole, or in Mercator), and can crash.
        with tempfile.TemporaryDirectory() as folder:
            path = _path_for_gmt(folder)
            for name, grid_for_gmt in grids.items():
                values = grid_for_gmt.values[:, columns]
                values[:, columns == -1] = np.nan
                grid_for_gmt = _as_geographic(values, lats, lons, is_pixel_registered)
                if path is not None:
                    filename = str(path / f"{name}.nc")
                    _write_for_gmt(grid_for_gmt, is_pixel_registered, filename)
                    grid_for_gmt = filename
                grdimage_kwargs[name] = grid_for_gmt
            for map_kwargs in maps[:-1]:
                try:
                    # (GMT says how to use it, at length, if it can't take a projection.)
                    with contextlib.redirect_stderr(io.StringIO()):
                        ax_or_fig.grdimage(**grdimage_kwargs, **map_kwargs)
                    return
                except Exception:
                    pass
            ax_or_fig.grdimage(**grdimage_kwargs, **maps[-1])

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

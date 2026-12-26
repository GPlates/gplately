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
import logging, os, tempfile
from contextlib import nullcontext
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


def _ask_mapproject(option):
    """What GMT's mapproject says of the map that is being drawn on."""
    assert pygmt is not None, "PyGMT must be available to use PygmtPlotEngine."
    with pygmt.clib.Session() as session, pygmt.helpers.GMTTempFile() as file:
        session.call_module("mapproject", [option, f"->{file.name}"])
        return file.read().strip()


def _region_of_map(fig):
    """The west, east, south and north of the map that is being drawn on in a PyGMT figure, or
    None if there is no map yet; and whether that can be in an empty panel of a subplot.
    """
    # GMT says that there is nothing on a figure, as an error. Have it not, but only for this
    # figure: settings are those of the active one, so it has to be that first.
    quiet: Any = nullcontext()
    if pygmt is not None and hasattr(fig, "_activate_figure"):
        fig._activate_figure()
        quiet = pygmt.config(GMT_VERBOSE="quiet")
    with quiet:
        try:
            # That of the first map on the page. Or if there is something else there first, the
            # size of that from 0, 0: a subplot, a logo, or nothing but a shift of the origin.
            first = tuple(float(edge) for edge in fig.region)
        except Exception:
            return None, False
        try:
            # GMT knows that of the last map, or of the one in this panel or inset.
            west, east, south, north = (
                float(edge)
                for edge in _ask_mapproject("-WR").removeprefix("-R").split("/")
            )
            # But if there is none it makes one up (and draws on it next): a square of 15 cm, of
            # the region of an earlier command, or else of all of the globe.
            if (
                (first[0], first[2]) == (0.0, 0.0)
                and (west, east, south, north) != first
                and _ask_mapproject("-Ww") == _ask_mapproject("-Wh") == "15"
            ):
                return None, first[1] > 0.0
            return (west, east, south, north), False
        except Exception:
            return first, False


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
        return (
            0.0,
            False,
        )  # it goes all the way round, so the edge is nowhere special in it
    rounding = 1e-3 * spacing
    turns = -360.0 * np.floor((lons[0] - half_a_cell - west + rounding) / 360.0)
    return turns, bool(lons[-1] + half_a_cell + turns > west + 360.0 + rounding)


def _grid_for_gmt(grid, turns, is_pixel_registered):
    """A grid with only what GMT needs: its values, in 32 bits as GMT has all grids, and its two
    coordinates, exactly evenly spaced if they are but for rounding. (GMT believes attributes that
    they have from a file, such as the range of a grid that this is a part of.)

    One that goes all the way round has its first column again at the end, unless it is
    pixel-registered. Without it, some maps have a gap there. And its rows are south first:
    PyGMT has the others half a cell out, if they are pixel-registered."""
    coords = {}
    for name, offset in (("lat", 0.0), ("lon", turns)):
        nodes = grid.coords[name].values.astype(float) + offset
        even = np.linspace(nodes[0], nodes[-1], len(nodes))
        is_even = np.abs(nodes - even).max() < 1e-2 * abs(_spacing(nodes))
        units = {"units": "degrees_north" if name == "lat" else "degrees_east"}
        coords[name] = (name, even if is_even else nodes, units)
    values = grid.transpose("lat", "lon").values.astype("float32")
    if coords["lat"][1][0] > coords["lat"][1][-1]:
        coords["lat"] = ("lat", coords["lat"][1][::-1], coords["lat"][2])
        values = values[::-1]
    lons, units = coords["lon"][1:]
    spacing = _spacing(lons)
    if not is_pixel_registered and abs(lons[-1] + spacing - lons[0] - 360.0) < (
        1e-3 * spacing
    ):
        coords["lon"] = ("lon", np.append(lons, lons[0] + 360.0), units)
        values = np.append(values, values[:, :1], axis=1)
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
    # (GMT takes none that are past a pole or more than once round, if only by rounding.)
    west, east, south, north = (float(np.round(edge, 6)) for edge in edges)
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

        Without a map on the figure yet, it gets one of the region of the grid.

        On a map of a region, GMT draws only one end of a grid that goes nearly all the way round,
        if both ends are on the map. Draw a part of it instead.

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

        lons, lats = (data.coords[name].values.astype(float) for name in ("lon", "lat"))
        is_pixel_registered = _is_pixel_registered(lons, lats)
        turns = 0.0
        region, can_be_panel = _region_of_map(ax_or_fig)
        if region is not None and region[1] - region[0] >= 360.0 - 1e-6:
            half_a_cell = 0.5 * _spacing(lons) if is_pixel_registered else 0.0
            turns, is_across_the_edge = _place_on_globe(lons, region[0], half_a_cell)
            if is_across_the_edge:
                # Have GMT project the grid, which puts it on both sides. It does so anyway, but
                # in cylindrical equidistant projections: there, it stretches such a grid over
                # the map.
                grdimage_kwargs["dpi"] = 300
        for name in ("grid", "shading"):
            if isinstance(grdimage_kwargs.get(name), xr.DataArray):
                grdimage_kwargs[name] = _grid_for_gmt(
                    grdimage_kwargs[name], turns, is_pixel_registered
                )

        maps: list = [{}]  # what to give GMT of the map: nothing, if there is one
        if region is None:
            # The map that GMT makes for a grid if there is none, which is no more than 15 cm
            # either way. (It can take the region of another command for that of the grid.)
            region = _region_of_grid(grdimage_kwargs["grid"], is_pixel_registered)
            shape = (region[1] - region[0]) / (region[3] - region[2])
            maps = [dict(region=region, projection=f"Q{15.0 * min(shape, 1.0)}c")]
            if can_be_panel:
                # In a panel it is as wide as that. (Which is an error if this is not one.)
                maps.insert(0, dict(region=region, projection="Q?"))

        # As files, since GMT 6.5 misplaces some global grids that it has from memory, on a map of
        # a region above all, and can crash.
        with tempfile.TemporaryDirectory() as folder:
            # (On Windows, neither netCDF nor GMT takes a path that is not in ASCII. And these
            # mean something in the names that GMT is given.)
            if folder.isascii() and not set("+=?*[]'`") & set(folder):
                for name in ("grid", "shading"):
                    if isinstance(grdimage_kwargs.get(name), xr.DataArray):
                        filename = str(Path(folder) / f"{name}.nc")
                        _write_for_gmt(
                            grdimage_kwargs[name], is_pixel_registered, filename
                        )
                        grdimage_kwargs[name] = filename
            for index, map_kwargs in enumerate(maps):
                is_last = index == len(maps) - 1
                with nullcontext() if is_last else pygmt.config(GMT_VERBOSE="quiet"):
                    try:
                        ax_or_fig.grdimage(**grdimage_kwargs, **map_kwargs)
                        break
                    except Exception:
                        if is_last:
                            raise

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

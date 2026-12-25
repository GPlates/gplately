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


def _region_of_map(fig):
    """The west, east, south and north of the map on a PyGMT figure, or None if there is none."""
    # GMT says that there is none, as an error. Have it not, but only for this figure: settings
    # are those of the active one, so it has to be that first.
    quiet: Any = nullcontext()
    if pygmt is not None and hasattr(fig, "_activate_figure"):
        fig._activate_figure()
        quiet = pygmt.config(GMT_VERBOSE="quiet")
    with quiet:
        try:
            region = fig.region
        except Exception:
            return None
        # In a subplot or an inset, that is not the region of its map. GMT knows it.
        try:
            assert pygmt is not None
            with pygmt.clib.Session() as session, pygmt.helpers.GMTTempFile() as file:
                session.call_module("mapproject", ["-WR", f"->{file.name}"])
                edges = file.read().strip().removeprefix("-R").split("/")
            if len(edges) == 4:
                region = [float(edge) for edge in edges]
        except Exception:
            pass
    return tuple(float(edge) for edge in region)


def _is_across_the_edge(lons, west, east):
    """Whether a grid with these longitudes has nodes on both sides of a map of the whole globe,
    such as one from 170 to 200 on a map from -180 to 180.

    Not a grid that goes all the way round, if that is a whole number of its columns: the edge of
    the map is then nowhere special in it."""
    if east - west < 360.0 - 1e-6:
        return False
    width = lons[-1] - lons[0]
    spacing = width / (len(lons) - 1)
    columns = 360.0 / spacing
    if len(lons) > columns - 1e-3 and abs(columns - round(columns)) < 1e-3:
        return False
    rounding = 1e-3 * spacing
    # (From where the turn of the map that it starts in does.)
    return bool(
        np.mod(lons[0] - west + rounding, 360.0) + width > 360.0 + 2.0 * rounding
    )


def _write_for_gmt(grid, filename):
    """Write a grid as a file that GMT takes as it is.

    That is only its values and its two coordinates. GMT believes the attributes that they might
    have from another file, such as the range of a grid that this is a part of.

    And without a range, it takes a grid to be pixel-registered, so a cell wider than it is, if
    its first step is any more than the average. Rounding is enough for that (at a spacing of 5
    minutes, say). So if the coordinates are evenly spaced, they are made exactly so, but for the
    first step: that is less by a billionth."""
    coords = {}
    for name, units in (("lat", "degrees_north"), ("lon", "degrees_east")):
        nodes = grid.coords[name].values.astype(float)
        even = np.linspace(nodes[0], nodes[-1], len(nodes))
        spacing = even[1] - even[0]
        if np.abs(nodes - even).max() < 1e-2 * abs(spacing):
            nodes = even
            if len(nodes) > 2:
                nodes[1] -= 1e-9 * spacing
        coords[name] = (name, nodes, {"units": units})
    xr.DataArray(
        grid.transpose("lat", "lon").values,
        coords=coords,
        dims=("lat", "lon"),
        name="z",
    ).to_netcdf(filename)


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
        region = _region_of_map(ax_or_fig)
        if region is None:
            # The map that GMT makes for a grid if there is none, which is no more than 15 cm
            # either way. (It can take the region of another command for that of the grid.)
            region = (lons[0], lons[-1], np.min(lats), np.max(lats))
            shape = (region[1] - region[0]) / (region[3] - region[2])
            grdimage_kwargs["region"] = region
            grdimage_kwargs["projection"] = f"Q{15.0 * min(shape, 1.0)}c"
        if _is_across_the_edge(lons, *region[:2]):
            # Have GMT project the grid, which puts it on both sides. It does so anyway, but in
            # cylindrical equidistant projections: there, it stretches such a grid over the map.
            grdimage_kwargs["dpi"] = 300

        # As files, since GMT 6.5 misplaces some grids that it has from memory: the west of a
        # global one on 0 to 360, unless its first column is there again at the end.
        with tempfile.TemporaryDirectory() as folder:
            # (On Windows, neither netCDF nor GMT takes a path that is not in ASCII. And these
            # mean something in the names that GMT is given.)
            is_path_for_gmt = folder.isascii() and not set("+=?'") & set(folder)
            for name in ("grid", "shading"):
                grid_or_shading = grdimage_kwargs.get(name)
                if isinstance(grid_or_shading, xr.DataArray):
                    # (GMT has all grids in 32 bits.)
                    grid_or_shading = grid_or_shading.astype("float32")
                    grid_or_shading.gmt.gtype = 1  # geographic
                    if is_path_for_gmt:
                        filename = str(Path(folder) / f"{name}.nc")
                        _write_for_gmt(grid_or_shading, filename)
                        grid_or_shading = filename
                    grdimage_kwargs[name] = grid_or_shading
            ax_or_fig.grdimage(**grdimage_kwargs)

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

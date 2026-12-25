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
from contextlib import contextmanager, nullcontext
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


def _columns_either_side_of_the_map_edge(fig, data):
    """How to draw a grid on a PyGMT figure: a list of functions, each of which takes the grid (or
    its shading) and returns the part of it to draw.

    There is one, that returns all of it, unless the grid is regional and goes across the west and
    east edges of the map (such as the dateline). GMT draws such a grid all over the globe in some
    projections (cylindrical equidistant ones), so there is one for each side.
    """

    def all_columns(grid):
        return grid

    lons = np.asarray(data.coords["lon"].values, dtype=float)
    try:
        west, east = (float(edge) for edge in fig.region[:2])
    except Exception:
        return [all_columns]  # there is no map yet
    if lons.size < 2 or east - west < 360.0 - 1e-6:
        return [all_columns]
    spacing = (lons[-1] - lons[0]) / (lons.size - 1)
    goes_round = lons[-1] - lons[0] >= 360.0 - 1.01 * spacing
    if goes_round and abs(360.0 / spacing - round(360.0 / spacing)) < 1e-3:
        return [
            all_columns
        ]  # (GMT only takes it to, with a whole number of columns in 360)

    # The turn of the map that the first column is in, and where that ends.
    shift = -360.0 * np.floor((lons[0] - west) / 360.0 + 1e-9)
    edge = west + 360.0 - shift
    if lons[-1] <= edge + 1e-6 * spacing:
        return [all_columns]

    # Each side goes exactly to the edge, or GMT takes it to go across it. So if no column is
    # there, take narrower ones that have one there: half as wide, for a pixel-registered grid.
    beyond = np.mod((edge - lons[0]) / spacing, 1.0)
    if min(beyond, 1.0 - beyond) < 1e-3:
        step, margin = spacing, 0.0
    else:
        step, margin = spacing / (2 if abs(beyond - 0.5) < 1e-3 else 4), 0.5 * spacing
    before = max(int(np.floor((edge - lons[0] + margin) / step + 1e-6)), 1)
    after = max(int(np.floor((lons[-1] + margin - edge) / step + 1e-6)), 1)

    def side(columns, shift):
        def select(grid):
            part = grid.sel(lon=columns, method="nearest")
            part = part.assign_coords(lon=columns + shift)
            part.gmt.gtype = 1  # geographic
            return part

        return select

    return [
        side(edge + step * np.arange(-before, 1), shift),
        side(edge + step * np.arange(after + 1), shift - 360.0),
    ]


@contextmanager
def _colours_of_all(data, cmap):
    """A colour map to draw a grid a part at a time with. Given the name of one, GMT stretches it
    over the values of what it draws, and so differently for each part: this is a (temporary)
    file with it stretched over those of all of the grid.

    Those that GMT does not stretch are as they were: files, lists of colours, and those for
    categories."""
    values = data.values[np.isfinite(data.values)]
    is_stretched = not (cmap.endswith(".cpt") or "," in cmap or os.path.isfile(cmap))
    if not is_stretched or values.size == 0 or values.min() == values.max():
        yield cmap
        return
    assert pygmt is not None, "PyGMT must be available to use PygmtPlotEngine."
    with tempfile.TemporaryDirectory() as folder:
        cpt = Path(folder) / "all.cpt"
        pygmt.makecpt(
            cmap=cmap,
            series=[values.min(), values.max()],
            output=str(cpt),
            verbose="quiet",
        )
        if not cpt.exists():
            yield cmap
            return
        # What GMT starts those that it stretches with: a colour bar then has a label every so
        # often, and not one at each of the colours.
        cpt.write_text("# ENABLE_B_OPTION\n" + cpt.read_text())
        yield str(cpt)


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
            If True, NaN values in the grid will be plotted as transparent.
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
                    shading = xr.DataArray(
                        data=resampled,
                        dims=("lat", "lon"),
                        coords={
                            "lat": data.coords["lat"].values,
                            "lon": data.coords["lon"].values,
                        },
                        name="z",
                    )
            grdimage_kwargs["shading"] = shading

        sides = _columns_either_side_of_the_map_edge(ax_or_fig, data)
        with (
            _colours_of_all(data, cmap) if len(sides) > 1 else nullcontext(cmap)
        ) as cpt:
            for columns in sides:
                part: dict[str, Any] = dict(grdimage_kwargs, cmap=cpt)
                for name in ("grid", "shading"):
                    if isinstance(part.get(name), xr.DataArray):
                        part[name] = columns(part[name])
                ax_or_fig.grdimage(**part)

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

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
import logging
import math
import warnings

# pyright: reportMissingImports=false
# pyright: reportMissingModuleSource=false
import pygplates
from pygplates import Feature as _Feature  # pyright: ignore[reportAttributeAccessIssue]
import cartopy.crs as ccrs
from geopandas.geodataframe import GeoDataFrame
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from ..raster import Raster, _image_extent_of_nodes

from ..tools import EARTH_RADIUS
from .utils import plot_subduction_teeth
from .plot_engine import PlotEngine
from ..lib.move_raster import goes_all_the_way_round, spacing_of
from .hillshade import set_shade
from ..geometry import geographic_circle

logger = logging.getLogger("gplately")

DEFAULT_CARTOPY_PROJECTION = ccrs.PlateCarree()


class CartopyPlotEngine(PlotEngine):
    """Use Cartopy for map plotting."""

    def __init__(self):
        super().__init__()

    def plot_geo_data_frame(self, ax_or_fig, gdf: GeoDataFrame, **kwargs):
        """Use Cartopy to plot geometries in a GeoDataFrame object onto a map

        Parameters
        ----------
        ax_or_fig : cartopy.mpl.geoaxes.GeoAxes
            Cartopy GeoAxes instance
        gdf : GeoDataFrame
            GeoPandas GeoDataFrame object

        """
        if hasattr(ax_or_fig, "projection"):
            if gdf.crs is None:
                gdf.crs = ccrs.PlateCarree()
            gdf = gdf.to_crs(ax_or_fig.projection)
        else:
            kwargs["transform"] = DEFAULT_CARTOPY_PROJECTION

        return gdf.plot(ax=ax_or_fig, **kwargs)

    def plot_pygplates_features(self, ax_or_fig, features, **kwargs):
        """Use Cartopy to plot one or more pygplates features onto a map.

        Point-like geometries are rendered with ``scatter`` so marker styling
        behaves as expected, while line/polygon geometries are rendered with
        ``add_geometries``.

        Parameters
        ----------
        ax_or_fig : cartopy.mpl.geoaxes.GeoAxes
            Cartopy GeoAxes instance
        features : pygplates.Feature or list of pygplates.Feature
            One or more pygplates features to plot
        edgecolor : str
            For polygons, it is the border colour. For polylines, it is the line colour.
        facecolor : str
            The colour used to fill the polygon.
        crs : cartopy.crs.Projection
            The coordinate reference system of the input geometries. Default is PlateCarree (lon/lat).
        **kwargs :
            Keyword arguments for plotting the features.
            see Matplotlib's ``plot()`` and ``scatter()`` keyword arguments for line/polygon and point geometries, respectively.

        Warnings
        --------
        This method will not check features' valid time. It just simply plots all the geometries in the features.
        You need to filter features by valid time yourself before passing them to this method if you want to plot features at a specific time.

        .. seealso::

            Use the class :class:`ValidTimeFilter` for filtering features by valid time.
        """
        from gplately.geometry import pygplates_to_shapely

        if isinstance(features, _Feature):
            features = [features]

        edgecolor = kwargs.pop("edgecolor", "blue")
        facecolor = kwargs.pop("facecolor", "none")
        crs = kwargs.pop("crs", ccrs.PlateCarree())

        for feature in features:
            geometries = feature.get_all_geometries()  # type: ignore
            if not geometries:
                continue

            for geometry in geometries:
                # (So that holes are not filled.)
                shapely_geometry = pygplates_to_shapely(geometry, force_ccw=True)  # type: ignore
                if shapely_geometry is None:
                    continue

                geom_type = getattr(shapely_geometry, "geom_type", "")
                if geom_type in ("Point", "MultiPoint"):
                    if geom_type == "Point":
                        coords = getattr(shapely_geometry, "coords", None)
                        if not coords:
                            continue
                        xs = [coords[0][0]]
                        ys = [coords[0][1]]
                    else:
                        geoms = getattr(shapely_geometry, "geoms", ())
                        xs = [
                            getattr(pt, "x", None)
                            for pt in geoms
                            if getattr(pt, "x", None) is not None
                        ]
                        ys = [
                            getattr(pt, "y", None)
                            for pt in geoms
                            if getattr(pt, "y", None) is not None
                        ]
                        if not xs or not ys:
                            continue

                    point_kwargs = kwargs.copy()
                    point_kwargs.pop("transform", None)
                    point_kwargs.pop("color", None)
                    point_kwargs.pop("c", None)

                    # Use small, filled dots for points unless explicitly overridden.
                    point_size = point_kwargs.pop("s", 12)
                    point_color = point_kwargs.pop("facecolors", None)
                    if point_color in (None, "none"):
                        point_color = edgecolor
                    point_edgecolors = point_kwargs.pop("edgecolors", "none")

                    ax_or_fig.scatter(  # type: ignore
                        xs,
                        ys,
                        transform=crs,
                        s=point_size,
                        edgecolors=point_edgecolors,
                        facecolors=point_color,
                        **point_kwargs,
                    )
                    continue

                ax_or_fig.add_geometries(  # type: ignore
                    [shapely_geometry],
                    crs=crs,
                    edgecolor=edgecolor,
                    facecolor=facecolor,
                    **kwargs,
                )
        return ax_or_fig

    def plot_subduction_zones(
        self,
        ax_or_fig,
        gdf_subduction_left: GeoDataFrame,
        gdf_subduction_right: GeoDataFrame,
        color="blue",
        **kwargs,
    ):
        """Use Cartopy to plot subduction zones with "teeth" onto a map

        Parameters
        ----------
        ax_or_fig : cartopy.mpl.geoaxes.GeoAxes
            Cartopy GeoAxes instance
        gdf_subduction_left : GeoDataFrame
            subduction zone with "left" polarity
        gdf_subduction_right : GeoDataFrame
            subduction zone with "right" polarity
        color : str
            The colour used to fill the "teeth".

        """
        if "transform" in kwargs.keys():
            logger.warning(
                "'transform' keyword argument is ignored by CartopyPlotEngine."
            )
            kwargs.pop("transform")

        spacing = kwargs.pop("spacing")
        size = kwargs.pop("size")
        aspect = kwargs.pop("aspect")

        try:
            projection = ax_or_fig.projection
        except AttributeError:
            raise ValueError(
                "The ax.projection does not exist. You must set projection to plot Cartopy maps, such as ax = plt.subplot(211, projection=cartopy.crs.PlateCarree())"
            )

        if isinstance(projection, ccrs.PlateCarree):
            spacing = math.degrees(spacing)
        else:
            spacing = spacing * EARTH_RADIUS * 1e3

        if aspect is None:
            aspect = 2.0 / 3.0
        if size is None:
            size = spacing * 0.5

        height = size * aspect

        plot_subduction_teeth(
            gdf_subduction_left,
            size,
            "l",
            height,
            spacing,
            projection=projection,
            ax=ax_or_fig,
            color=color,
            **kwargs,
        )
        plot_subduction_teeth(
            gdf_subduction_right,
            size,
            "r",
            height,
            spacing,
            projection=projection,
            ax=ax_or_fig,
            color=color,
            **kwargs,
        )

    def plot_grid(
        self,
        ax_or_fig,
        grid,
        projection=None,
        extent=(-180, 180, -90, 90),
        shading=None,
        **kwargs,
    ):
        """Plot a grid onto a map using Cartopy

        Parameters
        ----------
        ax_or_fig : cartopy.mpl.geoaxes.GeoAxes
            Cartopy GeoAxes instance
        grid : 2D array-like
            The grid data to be plotted
        projection : cartopy.crs.Projection
            The projection to use for the grid
        extent : tuple
            The extent of the grid in the form (min_lon, max_lon, min_lat, max_lat)
        shading : bool, xarray.DataArray, array-like, or dict, optional
            Apply illumination/hillshading to the plotted grid.

            - ``None`` or ``False`` (default): no shading is applied.
            - ``True``: derive hillshade from ``grid`` using default parameters.
            - ``xarray.DataArray`` or array-like: use this as the intensity grid
              for shading (for example, a topography raster).
            - ``dict``: configure shading with keys:

              - ``intensity``: optional intensity grid (DataArray or array-like).
              - ``scale``: hillshade scale (default ``10.0``).
              - ``azdeg``: light azimuth in degrees (default ``165.0``).
              - ``altdeg``: light altitude in degrees (default ``45.0``).
              - ``cmap``: colormap used to colorize ``grid`` before shading.
              - ``vmin``/``vmax``: normalization bounds for the base colormap.

            Any unknown keys in the dict raise a ``ValueError``.
        **kwargs :
            Keyword arguments for plotting the grid which are the same as Matplotlib's ``imshow()`` keyword arguments.


        """
        # Override matplotlib default origin ('upper')
        origin = kwargs.pop("origin", "lower")

        columns = None
        if isinstance(grid, Raster):
            columns, lons = _columns_from_180_west(grid.lons)
            extent = _image_extent_of_nodes(
                (lons[0], lons[-1], np.min(grid.lats), np.max(grid.lats)),
                (len(grid.lats), len(lons)),
            )
            origin = grid.origin
            data = grid.data
        else:
            data = grid
            extent = _image_extent_of_nodes(extent, np.shape(data))

        if shading is not None and shading is not False:
            cmap = kwargs.pop("cmap", "jet")
            if isinstance(cmap, str):
                cmap = getattr(plt, "get_cmap")(cmap)

            shading_kwargs = {}
            intensity = None
            if isinstance(shading, dict):
                shading_kwargs = dict(shading)
                intensity = shading_kwargs.pop("intensity", None)

                cmap = shading_kwargs.pop("cmap", cmap)
                if isinstance(cmap, str):
                    cmap = getattr(plt, "get_cmap")(cmap)

                allowed = {"scale", "azdeg", "altdeg", "vmin", "vmax"}
                unknown = set(shading_kwargs.keys()) - allowed
                if unknown:
                    unknown_keys = ", ".join(sorted(unknown))
                    raise ValueError(
                        f"Unknown shading option(s): {unknown_keys}. "
                        "Allowed options are intensity, cmap, scale, azdeg, altdeg, vmin, vmax."
                    )
            elif isinstance(shading, xr.DataArray):
                # (With its rows and columns in the order that a raster has them.)
                intensity = Raster(shading).data
            elif shading is True:
                intensity = None
            elif hasattr(shading, "shape") and not isinstance(shading, str):
                intensity = shading
            else:
                raise TypeError(
                    "shading must be None, False, True, xarray.DataArray, array-like, or a dict of shading options."
                )

            data = set_shade(
                data,
                intensity=intensity,
                cmap=cmap,
                **shading_kwargs,
            )

        if columns is not None:
            data = data[:, columns]
            if np.ndim(kwargs.get("alpha")) == 2:
                kwargs["alpha"] = np.asarray(kwargs["alpha"])[:, columns]

        return ax_or_fig.imshow(
            data,
            extent=extent,
            transform=projection,
            origin=origin,
            **kwargs,
        )

    def plot_plate_motion_vectors(
        self,
        ax_or_fig,
        gdf_motion_vectors: GeoDataFrame,
        projection=None,
        scale_factor=1.0,
        color="black",
        **kwargs,
    ):
        """Plot plate motion vectors onto a map using Cartopy"""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            return ax_or_fig.quiver(
                gdf_motion_vectors["lon"],
                gdf_motion_vectors["lat"],
                gdf_motion_vectors["east_vel"],
                gdf_motion_vectors["north_vel"],
                transform=projection,
                color=color,
                **kwargs,
            )

    def plot_pole(self, ax_or_fig, lon, lat, a95, color="green"):
        """Plot a paleomagnetic pole onto a map using Cartopy"""
        lons, lats = geographic_circle(lon, lat, a95)
        # Filled polygon — transform=geo tells Cartopy the data is in lon/lat
        ax_or_fig.fill(
            lons, lats, transform=ccrs.PlateCarree(), color=color, alpha=0.4, zorder=3
        )

        # Outline
        ax_or_fig.plot(
            lons,
            lats,
            transform=ccrs.PlateCarree(),
            color="black",
            linewidth=1.5,
            zorder=4,
        )

        # Centre marker
        ax_or_fig.plot(
            lon,
            lat,
            transform=ccrs.PlateCarree(),
            marker="o",
            markersize=6,
            color="white",
            markeredgecolor="black",
            markeredgewidth=1,
            zorder=5,
        )
        return ax_or_fig


def _columns_from_180_west(lons):
    """The columns of a raster with these longitudes, and their longitudes, to draw it with from
    180 W to 180 E if it goes all the way round on others (0 to 360, say): the first of them at the
    end too, if they leave out some of the map there. None and `lons` for a raster to draw as it is.

    Cartopy draws an image that is within the bounds of a map as it is, if it is of the same
    projection. It resamples any other to 750 rows, which is slower, and coarser than many grids.
    """
    from ..grids._grids import _is_evenly_spaced

    lons = np.asarray(lons, dtype=float)
    is_beyond = np.max(lons) > 180.0 or np.min(lons) < -180.0 - 1e-6
    if not is_beyond or not goes_all_the_way_round(lons):
        return None, lons
    spacing = spacing_of(lons)
    rounding = 1e-2 * spacing
    # From -180 up to 180, which is -180 again (as one a hair to the west of it is).
    signed_lons = np.mod(lons + 180.0 + rounding, 360.0) - 180.0 - rounding
    columns = np.argsort(signed_lons)
    signed_lons = signed_lons[columns]
    is_first = np.diff(signed_lons, prepend=-np.inf) > 2.0 * rounding
    columns, signed_lons = columns[is_first], signed_lons[is_first]
    if signed_lons[-1] + 0.5 * spacing < 180.0 - rounding:
        columns = np.append(columns, columns[0])
        signed_lons = np.append(signed_lons, signed_lons[0] + 360.0)
    if not _is_evenly_spaced(signed_lons):
        return None, lons  # an image is: at a spacing that does not divide 360, say
    return columns, signed_lons


def _create_a_basic_cartopy_ax(
    ax=None,
    figsize=(8, 4),
    projection=ccrs.Robinson(central_longitude=180),
    add_gridlines=True,
):
    """Helper function to create a basic Cartopy GeoAxes with gridlines and labels.
    Not part of the public API.
    Mostly this function is for testing and debugging purposes,
    and to provide a simple example of how to set up a Cartopy map.
    """
    import cartopy.crs as ccrs  # type: ignore
    import matplotlib.pyplot as plt  # type: ignore
    from cartopy.mpl.ticker import LongitudeFormatter, LatitudeFormatter
    import matplotlib.ticker as mticker

    if ax is None:
        fig = plt.figure(figsize=figsize, dpi=72)
        ax = fig.add_subplot(111, projection=projection)

    ax.set_global()  # type: ignore

    if add_gridlines:
        # Add gridlines and lat/lon labels.
        gl = ax.gridlines(  # type: ignore
            draw_labels=True,
            linewidth=0.8,
            color="gray",
            alpha=0.6,
            linestyle="--",
        )

        # Hide labels on top/right if you want cleaner maps
        # Newer Cartopy
        if hasattr(gl, "top_labels"):
            gl.top_labels = False
        if hasattr(gl, "right_labels"):
            gl.right_labels = False

        # Older Cartopy
        if hasattr(gl, "xlabels_top"):
            gl.xlabels_top = False
        if hasattr(gl, "ylabels_right"):
            gl.ylabels_right = False

        # Control tick locations
        gl.xlocator = mticker.FixedLocator(range(-180, 181, 60))
        gl.ylocator = mticker.FixedLocator(range(-90, 91, 30))

        # Nice lon/lat formatting
        gl.xformatter = LongitudeFormatter(number_format=".0f", degree_symbol="°")
        gl.yformatter = LatitudeFormatter(number_format=".0f", degree_symbol="°")

        # Label style
        gl.xlabel_style = {"size": 10}
        gl.ylabel_style = {"size": 10}

    return ax


def _plot_feature_collection(
    feature_collection: pygplates.FeatureCollection,  # type: ignore
    title: str = "Untitled Feature Collection",
    ax=None,
    figsize=(8, 4),
    projection=ccrs.Robinson(central_longitude=180),
    add_gridlines=True,
):
    """Helper function to plot a pygplates FeatureCollection using Cartopy.
    Not part of the public API.
    Mostly this function is for testing and debugging purposes,
    and to provide a simple example of how to plot pygplates features with Cartopy.
    """
    ax = _create_a_basic_cartopy_ax(
        ax=ax,
        figsize=figsize,
        projection=projection,
        add_gridlines=add_gridlines,
    )

    cartopy_plot_engine = CartopyPlotEngine()
    cartopy_plot_engine.plot_pygplates_features(ax, feature_collection)

    ax.set_title(title)
    # plt.show()

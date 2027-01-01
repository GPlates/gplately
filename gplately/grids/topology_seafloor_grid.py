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
import os
import warnings
from functools import partial, wraps
from multiprocessing import Pool, Process, cpu_count
from pathlib import Path
from typing import Any, Tuple, Union

import numpy as np
import pandas as pd
import pygplates

from ._grids import (
    read_netcdf_grid,
    write_netcdf_grid,
    default_netcdf_fill_value,
    rasterise,
)
from .. import tools
from ..lib.reconstruct_by_topologies import (
    _ContinentCollision,
    _DefaultCollision,
    _ReconstructByTopologiesImpl,
    _ReconstructByTopologicalModelImpl,
)
from ..lib.reconstruct_continents import ReconstructContinents
from ..lib.icosahedron import get_mesh, xyz2lonlat
from ..ptt import continent_contours
from ..ptt.utils import points_in_polygons, points_spatial_tree
from ._utils import num_grid_points as _num_grid_points
from ..utils.log_utils import get_debug_level
from ..raster import Raster

logger = logging.getLogger("gplately")


class TopologySeafloorGrid(object):
    """Generate grids that track data atop global ocean basin points (which emerge from mid-ocean ridges) through geological time.

    This generates grids of seafloor age, seafloor spreading rate and other oceanic data from the :class:`gplately.PlateReconstruction` object.
    By default, continental polygons are reconstructed to mask out continental regions.

    Gridding methods in this class have been adapted from Simon Williams' development repository for an
    `auto-age-gridding workflow <https://github.com/siwill22/agegrid-0.1>`__.

    The sample jupyter notebook `10-SeafloorGrids <https://github.com/GPlates/gplately/blob/master/Notebooks/10-SeafloorGrids.ipynb>`__
    demonstrates how the functionalities within this class work. Below you can find documentation for each of these functionalities.

    Methodology
    -----------
    There are two main steps that this class follows to generate grids:

    1. Preparation for reconstruction by topologies
    2. Reconstruction by topologies

    The preparation step involves building a:

    * global domain of initial points that populate the seafloor at ``max_time``,
    * continental mask that separates ocean points from continent regions per timestep, and
    * set of points that emerge to the left and right of mid-ocean ridge segments per timestep, as well as the z-value to allocate to these points.

    First, the global domain of initial points is created using `stripy's <https://github.com/underworldcode/stripy/blob/master/stripy/spherical_meshes.py#L27>`__
    icosahedral triangulated mesh. The number of points in this mesh can be controlled using a ``refinement_levels`` integer (the larger this integer,
    the more resolved the initial ocean basin will be).

    .. image:: https://raw.githubusercontent.com/GPlates/gplately/master/Notebooks/NotebookFiles/pdoc_Files/seafloorgrid_refinement.png
        :alt: RefinementLevels

    These points are spatially partitioned by plate ID so they can be passed into a point-in-polygon routine.
    This identifies points that lie within continental polygon boundaries and those that are in the ocean. From this, continental masks are built
    per timestep, and the initial seed points are allocated ages at the first reconstruction timestep ``max_time``. Each point's initial age
    is calculated by dividing its proximity to the nearest MOR segment by half its assumed spreading rate. This spreading rate
    (``initial_ocean_mean_spreading_rate``) is assumed to be uniform for all points.

    These initial points momentarily fill the global ocean basin, and all have uniform spreading rates.
    Thus, the spreading rate grid at ``max_time`` will be uniformly populated with the ``initial_ocean_mean_spreading_rate`` (mm/yr).
    The age grid at ``max_time`` will look like a series of smooth, linear age gradients clearly partitioned by tectonic plates with unique plate IDs:

    .. image:: https://raw.githubusercontent.com/GPlates/gplately/master/Notebooks/NotebookFiles/pdoc_Files/max_time_grids.png
        :alt: MaxTimeGrids

    Ridge "line" topologies are resolved at each reconstruction time step and partitioned into segments with a valid stage rotation.
    Each segment is further divided into points at a specified ridge sampling spacing (``ridge_sampling``).
    Each point is ascribed a latitude, longitude, spreading rate and age (from plate reconstruction model files, as opposed to ages of the initial ocean mesh points),
    a point index and the general z-value that will be gridded onto it.

    .. image:: https://raw.githubusercontent.com/GPlates/gplately/master/Notebooks/NotebookFiles/pdoc_Files/new_ridge_points.png
        :alt: NewRidgePoints

    Reconstruction by topologies involves determining which points are active and inactive (collided with a continent or subducted at a trench)
    for each reconstruction time step. This is done using a hidden object in :class:`PlateReconstruction` called ``ReconstructByTopologies``.

    If an ocean point with a certain velocity on one plate ID transitions into another rigid plate ID at another timestep (with another velocity),
    the velocity difference between both plates is calculated. The point may have subducted/collided with a continent if this velocity difference
    is higher than a specified velocity threshold (which can be controlled with ``subduction_collision_parameters``). To ascertain whether the point
    should be deactivated, a displacement test is conducted. If the proximity of the point's previous time position to the polygon boundary it is
    approaching is higher than a set distance threshold, then the point is far enough away from the boundary that it cannot be subducted or consumed by it,
    and hence the point is still active. Otherwise, it is deemed inactive and deleted from the ocean basin mesh.

    With each reconstruction time step, points from mid-ocean ridges (which have more accurate spreading rates and attributed valid times) will spread across
    the ocean floor. Eventually, points will be pushed into continental boundaries or subduction zones, where they are deleted. Ideally, all initial ocean points
    (from the Stripy icosahedral mesh) should be deleted over time. However, not all will be deleted - such points typically reside near continental boundaries.
    This happens if the emerged ridge points do not spread far enough to "phase out" these points at collision regions - likely due to insufficient reconstruction detail.
    These undeleted points form artefacts of anomalously high seafloor age that append over the reconstruction time range.

    Once reconstruction by topologies determines the ocean basin snapshot per timestep, a data frame of all longitudes, latitudes, seafloor ages, spreading rates and
    any other attributed z values will be written to a gridding input file per timestep.

    Each active longitude, latitude and chosen z value is gridded using nearest-neighbour interpolation and written to a netCDF4 format.
    """

    # Keys (column headers) of the gridded data.
    CURRENT_LONGITUDES_KEY = "CURRENT_LONGITUDES"
    CURRENT_LATITUDES_KEY = "CURRENT_LATITUDES"
    SEAFLOOR_AGE_KEY = "SEAFLOOR_AGE"
    SPREADING_RATE_KEY = "SPREADING_RATE"

    # Enum for which debug files to create for reconstructed ocean seed point data.
    #
    # All debug files (single and individual).
    _GENERATE_ALL_DEBUG_FILES_CONTAINING_RECONSTRUCTED_SEED_POINTS = 0
    # Only single debug file with all seeds.
    _GENERATE_SINGLE_DEBUG_FILE_CONTAINING_ALL_RECONSTRUCTED_SEEDS = 1
    # Only individual debug files (for each time).
    _GENERATE_INDIVIDUAL_DEBUG_FILES_CONTAINING_RECONSTRUCTED_SEEDS = 2

    # Handle deprecated arguments in __init__().
    @staticmethod
    def _deprecated_init_args_decorator(init):
        @wraps(init)
        def wrapper(self, *args, **kwargs):

            #
            # Handle the deprecated 'PlateReconstruction_object' argument.
            #
            if "PlateReconstruction_object" in kwargs:
                warnings.warn(
                    "`PlateReconstruction_object` argument has been deprecated, use `plate_reconstruction` instead",
                    DeprecationWarning,
                    stacklevel=2,  # this wrapper of __init__(), the caller
                )
                # See if 'plate_reconstruction' is also specified (as first positional argument or a keyword argument).
                if len(args) >= 1 or "plate_reconstruction" in kwargs:
                    raise TypeError(
                        "Cannot specify both the 'PlateReconstruction_object' and 'plate_reconstruction' arguments"
                    )
                kwargs["plate_reconstruction"] = kwargs.pop(
                    "PlateReconstruction_object"
                )

            #
            # Handle the deprecated 'PlotTopologies_object' argument.
            #
            # If a deprecated PlotTopologies object was specified then replace it with a 'continent_polygon_features' argument.
            #
            _plot_topologies = None
            if len(args) >= 2:
                from ..plot import PlotTopologies

                # Previously the second positional argument could be of type PlotTopologies.
                # It has since been removed and replaced by the keyword-only argument 'continent_polygon_features'.
                if isinstance(args[1], PlotTopologies):
                    _plot_topologies = args[1]
                    args = args[:1] + args[2:]  # remove it as a positional arg
            elif "PlotTopologies_object" in kwargs:
                _plot_topologies = kwargs.pop("PlotTopologies_object")
            if _plot_topologies:
                warnings.warn(
                    "`PlotTopologies_object` argument has been deprecated, use `continent_polygon_features` instead",
                    DeprecationWarning,
                    stacklevel=2,  # this wrapper of __init__(), the caller
                )
                # Get the features from the PlotTopologies object
                # (not the reconstructed geometries at a specific time, as it was previously used for).
                continent_polygon_features = _plot_topologies._continents
                if "continent_polygon_features" in kwargs:
                    raise TypeError(
                        "Cannot specify a PlotTopologies object and use the 'continent_polygon_features' argument"
                    )
                kwargs["continent_polygon_features"] = continent_polygon_features

            #
            # Handle the deprecated 'zval_names' argument.
            #
            if kwargs.pop("zval_names", None):
                warnings.warn(
                    "`zval_names` keyword argument has been deprecated, it is no longer used",
                    DeprecationWarning,
                    stacklevel=2,  # this wrapper of __init__(), the caller
                )

            init(self, *args, **kwargs)

        return wrapper

    @_deprecated_init_args_decorator
    def __init__(
        self,
        plate_reconstruction,
        max_time: Union[float, int],
        min_time: Union[float, int],
        ridge_time_step: Union[float, int],
        *,
        save_directory: Union[str, Path] = "seafloor-grid-output",
        file_collection: str = "",
        refinement_levels: int = 6,
        ridge_sampling: float = 0.5,
        extent: Tuple = (-180, 180, -90, 90),
        grid_spacing: float = 0.1,
        subduction_collision_parameters=(5.0, 10.0),
        initial_ocean_mean_spreading_rate: float = 75.0,
        resume_from_checkpoints=False,
        continent_polygon_features=None,
        use_continent_contouring=False,
        continent_mask_filename=None,
        nprocs=-2,
    ):
        """Constructor. Create a :class:`TopologySeafloorGrid` object.

        Parameters
        ----------
        plate_reconstruction : PlateReconstruction
            A :class:`PlateReconstruction` object to provide the following essential components for seafloor gridding.

            * :py:attr:`PlateReconstruction.rotation_model`
            * :py:attr:`PlateReconstruction.topology_featues`

        max_time : float
            The maximum time for age gridding.
        min_time : float
            The minimum time for age gridding.
        ridge_time_step : float
            The delta time for resolving ridges (and thus age gridding).
        save_directory : str, default=None
            The top-level directory to save all outputs to.
        file_collection : str, default=""
            A string to identify the plate model used (will be automated later).
        refinement_levels : int, default=6
            Control the number of points in the icosahedral mesh (higher integer means higher resolution of initial ocean basin).
        ridge_sampling : float, default=0.5
            Spatial resolution (in degrees) at which points that emerge from ridges are tessellated.
        extent : tuple of 4, default=(-180.,180.,-90.,90.)
            A tuple containing the mininum longitude, maximum longitude, minimum latitude and
            maximum latitude extents for all masking and final grids.
        grid_spacing : float, default=0.1
            The degree spacing/interval with which to space grid points across all masking and
            final grids. If ``grid_spacing`` is provided, all grids will use it. If not, ``grid_spacing`` defaults to 0.1.
        subduction_collision_parameters : len-2 tuple of float, default=(5.0, 10.0)
            A 2-tuple of (threshold velocity delta in kms/my, threshold distance to boundary per My in kms/my)
        initial_ocean_mean_spreading_rate : float, default=75.
            A spreading rate to uniformly allocate to points that define the initial ocean
            basin. These points will have inaccurate ages, but most of them will be phased
            out after points with plate-model prescribed ages emerge from ridges and spread
            to push them towards collision boundaries (where they are deleted).
        resume_from_checkpoints : bool, default=False
            If set to ``True``, and gridding was interrupted in a previous run, then gridding will resume.
            All other parameters and input data should remain unchanged when resuming (otherwise the results will be indeterminate).
            If set to ``False``, gridding will start from scratch.
        continent_polygon_features : str/`os.PathLike`, or a sequence (eg, `list` or `tuple`) of instances of `pygplates.Feature`_, or a single instance of `pygplates.Feature`_, or an instance of `pygplates.FeatureCollection`_, or a sequence of any combination of those four types, optional
            Note that this is ignored if ``continent_mask_filename`` is specified, otherwise this argument must be specified.
            These are the continental polygon or COB terrane polygon features to mask the seafloor grids with.
            Can be provided as a continental polygon filename, or a sequence of continental polygon features, or a single continental polygon feature,
            or a continental polygon feature collection, or a sequence (eg, a list or tuple) of any combination of those four types.
        use_continent_contouring: bool, default=False
            Note that this is ignored if ``continent_mask_filename`` is specified.
            If ``True`` then builds the continent mask for a given time using ptt's 'continent contouring' method
            (for more information about 'Continent Contouring', visit https://github.com/EarthByte/continent-contouring).
            If ``False`` then builds the continent masks using the continents of ``continent_polygon_features``.
        continent_mask_filename : str, optional
            An optional parameter pointing to the full path to a continental mask for each timestep.
            Assuming the time is in the filename, i.e. ``/path/to/continent_mask_0Ma.nc``, it should be
            passed as ``/path/to/continent_mask_{}Ma.nc`` with curly brackets. Include decimal formatting if needed.
        nprocs : int, default=-2
            The number of CPUs to use for parts of the code that are parallelized.
            Must be an integer or convertible to an integer (eg, float is rounded towards zero).
            If positive then uses that many CPUs.
            If ``1`` then executes in serial (ie, is not parallelized).
            If ``0`` then a ``ValueError`` is raised.
            If ``-1`` then all available CPUs are used.
            If ``-2`` then all available CPUs except one are used, etc.
            Defaults to ``-2`` (ie, uses all available CPUs except one to keep system responsive).



        .. _pygplates.RotationModel: https://www.gplates.org/docs/pygplates/generated/pygplates.rotationmodel
        .. _pygplates.Feature: https://www.gplates.org/docs/pygplates/generated/pygplates.feature#pygplates.Feature
        .. _pygplates.FeatureCollection: https://www.gplates.org/docs/pygplates/generated/pygplates.featurecollection#pygplates.FeatureCollection
        """

        # Determine number of CPUs to use.
        self.num_cpus = _get_num_cpus(nprocs)

        self.plate_reconstruction = plate_reconstruction

        self.file_collection = file_collection

        if continent_mask_filename:
            self.continent_mask_is_provided = True

            # Filename for continental masks that the user can provide instead of building it here
            self.continent_mask_filepath = continent_mask_filename
        else:
            self.continent_mask_is_provided = False

            self.use_continent_contouring = use_continent_contouring
            # Create an object to reconstruct the continental polygons.
            if not continent_polygon_features:
                raise ValueError(
                    "'continent_polygon_features' must be specified since 'continent_mask_filename' was not specified"
                )
            self.reconstruct_continents = ReconstructContinents(
                continent_polygon_features,
                max_time,
                min_time,
                ridge_time_step,
            )

        # Topological parameters
        self.refinement_levels = refinement_levels
        self.ridge_sampling = ridge_sampling
        self.subduction_collision_parameters = subduction_collision_parameters
        self.initial_ocean_mean_spreading_rate = initial_ocean_mean_spreading_rate

        # Gridding parameters
        self.extent = extent
        self.spacingX = _num_grid_points(grid_spacing, self.extent[0], self.extent[1])
        self.spacingY = _num_grid_points(grid_spacing, self.extent[2], self.extent[3])

        self.resume_from_checkpoints = resume_from_checkpoints

        # Temporal parameters
        self._max_time = max_time
        self._min_time = min_time
        self._ridge_time_step = ridge_time_step
        self._times = np.arange(
            self._max_time, self._min_time - 1e-4, -self._ridge_time_step
        )

        self._setup_output_paths(save_directory)

    def _map_res_to_node_percentage(self, continent_mask_filename):
        """Determine which percentage to use to scale the continent mask resolution at max time."""
        maskY, maskX = read_netcdf_grid(
            continent_mask_filename.format(self._max_time), realign=True
        ).shape  # pyright: ignore[reportAttributeAccessIssue]

        mask_deg = (self.extent[1] - self.extent[0]) / (maskX - 1)  # extent / spacing

        if mask_deg <= 0.1:
            percentage = 0.1
        elif mask_deg <= 0.25:
            percentage = 0.3
        elif mask_deg <= 0.5:
            percentage = 0.5
        elif mask_deg < 0.75:
            percentage = 0.6
        elif mask_deg >= 1:
            percentage = 0.75
        else:
            raise Exception(
                "Unable to determine percentage. The code here is suspicious. I am unsure about it."
            )
        return mask_deg, percentage

    def _setup_output_paths(self, save_directory):
        """Create various folders for output files."""
        self.save_directory = Path(save_directory)

        # continent mask files
        # only generate continent mask files if user does not provide them
        if not self.continent_mask_is_provided:
            self.continent_mask_directory = os.path.join(
                self.save_directory, "continent_mask"
            )
            Path(self.continent_mask_directory).mkdir(parents=True, exist_ok=True)

            if self.use_continent_contouring:
                continent_mask_file_basename = (
                    "continent_mask_ptt_continent_contouring_{:0.2f}Ma.nc"
                )
            else:
                continent_mask_file_basename = "continent_mask_{:0.2f}Ma.nc"

            if self.file_collection:
                continent_mask_file_basename = (
                    self.file_collection + "_" + continent_mask_file_basename
                )

            self.continent_mask_filepath = os.path.join(
                self.continent_mask_directory, continent_mask_file_basename
            )

            # If we're not resuming from checkpoints then we need to remove any checkpoint files.
            # This is in case we get interrupted in this run and the user wants to resume in another run.
            # The resumed run should then only generate those files that have not been generated by this run.
            # And it can only do that if the file is missing.
            if not self.resume_from_checkpoints:
                # Remove the continent mask file for each time in our time range.
                for time in self._times:
                    file_to_remove = Path(self.continent_mask_filepath.format(time))
                    try:
                        file_to_remove.unlink(missing_ok=True)
                    except PermissionError:
                        logger.warning(
                            f"Insufficient permissions to remove '{file_to_remove}'."
                        )

        # gridding input files
        self.gridding_input_directory = os.path.join(
            self.save_directory, "gridding_input"
        )
        Path(self.gridding_input_directory).mkdir(parents=True, exist_ok=True)
        gridding_input_basename = "gridding_input_{:0.2f}Ma.npz"
        if self.file_collection:
            gridding_input_basename = (
                self.file_collection + "_" + gridding_input_basename
            )
        self.gridding_input_filepath = os.path.join(
            self.gridding_input_directory, gridding_input_basename
        )

        # Reconstructed seed points files.
        self.reconstructed_seed_points_directory = os.path.join(
            self.save_directory, "reconstructed_seed_points"
        )
        Path(self.reconstructed_seed_points_directory).mkdir(
            parents=True, exist_ok=True
        )
        reconstructed_seed_points_basename = "reconstructed_seed_points_{:0.2f}Ma.npz"
        if self.file_collection:
            reconstructed_seed_points_basename = (
                self.file_collection + "_" + reconstructed_seed_points_basename
            )
        self.reconstructed_seed_points_filepath = os.path.join(
            self.reconstructed_seed_points_directory, reconstructed_seed_points_basename
        )
        # If we're not resuming from checkpoints then we need to remove any checkpoint files.
        # This is in case we get interrupted in this run and the user wants to resume in another run.
        # The resumed run should then only generate those files that have not been generated by this run.
        # And it can only do that if the file is missing.
        if not self.resume_from_checkpoints:
            # Remove the reconstructed seed point data file for each time in our time range.
            for time in self._times:
                file_to_remove = Path(
                    self.reconstructed_seed_points_filepath.format(time)
                )
                try:
                    file_to_remove.unlink(missing_ok=True)
                except PermissionError:
                    logger.warning(
                        f"Insufficient permissions to remove '{file_to_remove}'."
                    )

        # Debug files (if debug level is high enough).
        self._generate_debug_output_files = get_debug_level() > 100
        if self._generate_debug_output_files:
            self.debug_dir = os.path.join(self.save_directory, "debug")
            Path(self.debug_dir).mkdir(parents=True, exist_ok=True)

            # Filename for initial ocean basin seed points created at 'max_time'.
            debug_initial_ocean_basin_reconstructed_seed_points_file_format = "initial_ocean_basin_reconstructed_seed_points_created_at_{:0.2f}_Ma.gpmlz"
            if self.file_collection:
                self.debug_initial_ocean_basin_reconstructed_seed_points_filepath = os.path.join(
                    self.debug_dir,
                    self.file_collection
                    + "_"
                    + debug_initial_ocean_basin_reconstructed_seed_points_file_format,
                )
            else:
                self.debug_initial_ocean_basin_reconstructed_seed_points_filepath = (
                    os.path.join(
                        self.debug_dir,
                        debug_initial_ocean_basin_reconstructed_seed_points_file_format,
                    )
                )

            # Filename format for mid-ocean ridge seed points created at a specific reconstruction time.
            #
            # A separate debug file is created for each time that is later (younger) than 'max_time'.
            debug_mid_ocean_ridge_reconstructed_seed_points_file_format = (
                "mid_ocean_ridge_reconstructed_seed_points_created_at_{:0.2f}_Ma.gpmlz"
            )
            if self.file_collection:
                self.debug_mid_ocean_ridge_reconstructed_seed_points_filepath = (
                    os.path.join(
                        self.debug_dir,
                        self.file_collection
                        + "_"
                        + debug_mid_ocean_ridge_reconstructed_seed_points_file_format,
                    )
                )
            else:
                self.debug_mid_ocean_ridge_reconstructed_seed_points_filepath = (
                    os.path.join(
                        self.debug_dir,
                        debug_mid_ocean_ridge_reconstructed_seed_points_file_format,
                    )
                )

            # Filename for ALL seed points created at ALL reconstruction times.
            #
            # A single file containing the initial seed points at the initial time and
            # the mid-ocean ridges created at later times.
            debug_all_reconstructed_seed_points_filename = (
                "all_reconstructed_seed_points.gpmlz"
            )
            if self.file_collection:
                self.debug_all_reconstructed_seed_points_filepath = os.path.join(
                    self.debug_dir,
                    self.file_collection
                    + "_"
                    + debug_all_reconstructed_seed_points_filename,
                )
            else:
                self.debug_all_reconstructed_seed_points_filepath = os.path.join(
                    self.debug_dir, debug_all_reconstructed_seed_points_filename
                )

    # Allow TopologySeafloorGrid max time to be updated.
    @property
    def max_time(self):
        """The maximum time for age gridding.

        :type: float
        """
        return self._max_time

    @max_time.setter
    def max_time(self, var):
        if var >= 0:
            self._max_time = float(var)
        else:
            raise ValueError("Enter a valid time >= 0")

    def _generate_initial_ocean_points_from_built_continent_mask(
        self, icosahedral_multi_point
    ):
        """Generate ocean points (using the icosahedral mesh) from a continental mask built at the initial time."""

        # Get the reconstructed continents at the max time.
        reconstructed_continents = (
            self.reconstruct_continents.get_reconstructed_continents(
                self._max_time, self.plate_reconstruction
            )
        )

        # Find which reconstructed continent (if any) each point is ine.
        points_in_continent = points_in_polygons.find_polygons(
            icosahedral_multi_point,
            [
                reconstructed_continent.get_reconstructed_geometry()
                for reconstructed_continent in reconstructed_continents
            ],
        )

        # Extract the points in ocean (ie, not in continent).
        ocean_basin_point_mesh = pygplates.MultiPointOnSphere(  # type: ignore
            icosahedral_multi_point[index]
            for index, point_in_continent in enumerate(points_in_continent)
            if not point_in_continent
        )

        ocean_pt_feature = pygplates.Feature()  # type: ignore
        ocean_pt_feature.set_geometry(ocean_basin_point_mesh)
        return ocean_pt_feature

    def _generate_initial_ocean_points_from_built_continent_mask_with_contouring(
        self, icosahedral_multi_point
    ):
        """Generate ocean points (using the icosahedral mesh) from the contoured continents built at the initial time."""

        # Get the reconstructed continent contours at the max time.
        continent_contouring = self._get_continent_contouring()
        contoured_continents = continent_contouring.get_contoured_continents(
            self._max_time
        )

        icosahedral_multi_point_spatial_tree = points_spatial_tree.PointsSpatialTree(
            icosahedral_multi_point
        )

        # Test all points against each contoured continent.
        points_in_continent = np.full(len(icosahedral_multi_point), False)
        for contoured_continent in contoured_continents:
            points_inside_contoured_continent = contoured_continent.are_points_inside(
                icosahedral_multi_point,
                icosahedral_multi_point_spatial_tree,
            )

            # Combine the results of current contoured continent with previous contoured continents.
            points_in_continent[points_inside_contoured_continent] = True

        # Extract the points in ocean (ie, not in continent).
        ocean_basin_point_mesh = pygplates.MultiPointOnSphere(  # type: ignore
            icosahedral_multi_point[index]
            for index, point_in_continent in enumerate(points_in_continent)
            if not point_in_continent
        )

        ocean_pt_feature = pygplates.Feature()  # type: ignore
        ocean_pt_feature.set_geometry(ocean_basin_point_mesh)
        return ocean_pt_feature

    def _generate_initial_ocean_points_from_provided_continent_mask(self):
        """Get the ocean points from the user-provided continent mask grid."""
        max_time_cont_mask = Raster(self.continent_mask_filepath.format(self._max_time))
        # If the user provides a continental mask filename, we need to downsize the mask
        # resolution for when we create the initial ocean mesh. The mesh does not need to be high-res.
        # If the input grid is at 0.5 degree uniform spacing, then the input
        # grid is 7x more populated than a 6-level stripy icosahedral mesh and
        # using this resolution for the initial ocean mesh will dramatically slow down reconstruction by topologies.
        # Scale down the resolution based on the input mask resolution
        _, percentage = self._map_res_to_node_percentage(self.continent_mask_filepath)
        max_time_cont_mask.resize(
            int(max_time_cont_mask.shape[0] * percentage),
            int(max_time_cont_mask.shape[1] * percentage),
            inplace=True,
        )

        lat = np.linspace(-90, 90, max_time_cont_mask.shape[0])
        lon = np.linspace(-180, 180, max_time_cont_mask.shape[1])

        llon, llat = np.meshgrid(lon, lat)

        mask_inds = np.where(max_time_cont_mask.data.flatten() == 0)
        mask_vals = max_time_cont_mask.data.flatten()
        mask_lon = llon.flatten()[mask_inds]
        mask_lat = llat.flatten()[mask_inds]

        ocean_pt_feature = pygplates.Feature()  # type: ignore
        ocean_pt_feature.set_geometry(
            pygplates.MultiPointOnSphere(zip(mask_lat, mask_lon))  # type: ignore
        )
        return ocean_pt_feature

    def _build_initial_ocean_seed_points(self):
        """Create the initial ocean basin seed point domain (at ``max_time`` only)
        using Stripy's icosahedral triangulation with the specified ``self.refinement_levels``.

        The ocean mesh starts off as a global-spanning Stripy icosahedral mesh.
        ``create_initial_ocean_seed_points`` passes the continental polygons
        (which can be from a COB terrane file or a continental polygon file) into
        Plate Tectonic Tools' point-in-polygon routine. It identifies ocean basin points
        that lie outside the reconstructed continental polygons (the ocean basin point domain).

        .. note::

            This point mesh represents ocean basin seafloor that was produced
            before :attr:`TopologySeafloorGrid.max_time`, and thus has unknown properties like valid
            time and spreading rate. As time passes, the plate reconstruction model sees
            points emerging from MORs. These new points spread to occupy the ocean basins,
            moving the initial filler points closer to subduction zones and continental
            polygons with which they can collide. If a collision is detected, these points are deleted.

            Ideally, if a reconstruction tree spans a large time range, **all** initial mesh
            points would collide with a continent or be subducted, leaving behind a mesh of
            well-defined MOR-emerged ocean basin points that data can be attributed to.
            However, some of these initial points situated close to continental boundaries are
            retained through time - these form point artefacts with anomalously high ages. Even
            deep-time plate models (e.g. 1 Ga) will have these artefacts - removing them would
            require more detail to be added to the reconstruction model.

        Returns
        -------
        points : list of `pygplates.PointOnSphere`_
            The initial ocean seed point locations.
        ages, spreading_rates : ndarray
            The initial ocean seed point ages and spreading rates.


        .. _pygplates.PointOnSphere: https://www.gplates.org/docs/pygplates/generated/pygplates.pointonsphere#pygplates.PointOnSphere
        """

        if self.continent_mask_is_provided:
            if not os.path.isfile(self.continent_mask_filepath.format(self._max_time)):
                raise FileNotFoundError(
                    f"Provided continent mask template '{self.continent_mask_filepath}' does not map to an existing file at time {self._max_time}."
                )

            # If a set of continent masks was passed, we can use max_time's continental
            # mask to build the initial profile of seafloor age.
            ocean_points_feature = (
                self._generate_initial_ocean_points_from_provided_continent_mask()
            )
        else:
            # A uniform distribution of points across the globe.
            icosahedral_multi_point = _create_icosahedral_mesh(self.refinement_levels)

            # Generate the initial ocean points from the continental mask at 'max_time'.
            if self.use_continent_contouring:
                ocean_points_feature = self._generate_initial_ocean_points_from_built_continent_mask_with_contouring(
                    icosahedral_multi_point
                )
            else:
                ocean_points_feature = (
                    self._generate_initial_ocean_points_from_built_continent_mask(
                        icosahedral_multi_point
                    )
                )

        # Now that we have ocean points...
        # Determine age of ocean basin points using their proximity to MOR features
        # and an assumed globally-uniform ocean basin mean spreading rate.
        # We need resolved topologies at the `max_time` to pass into the proximity function
        resolved_topologies = self.plate_reconstruction.topological_snapshot(
            self._max_time
        ).get_resolved_topologies()
        ocean_points, distances_to_ridge = tools.find_distance_to_nearest_ridge(
            resolved_topologies,
            [ocean_points_feature],  # must be a sequence of features
        )

        # Divide spreading rate by 2 to use half the mean spreading rate
        ages = np.array(distances_to_ridge) / (
            self.initial_ocean_mean_spreading_rate / 2.0
        )

        # Constant initial spreading rate.
        spreading_rates = np.full(
            len(ocean_points), self.initial_ocean_mean_spreading_rate
        )

        logger.info(
            f"Finished building initial ocean seed points at {self._max_time} Ma!"
        )

        return ocean_points, ages, spreading_rates

    def _build_all_continental_masks(self):
        """Create a continental mask to define the ocean basin for all times between ``min_time`` and ``max_time``.

        .. note::

            Continental masking progress is safeguarded if ever masking is interrupted,
            provided that ``resume_from_checkpoints`` is set to ``True``.

            The continental masks will be saved to ``continent_mask_{time}Ma.nc`` as compressed netCDF4 files.
        """
        if not self.continent_mask_is_provided:
            overwrite = True
            if self.resume_from_checkpoints:
                overwrite = False

            #
            # Temporary parallelisation modification to avoid a large slowdown due to pickling pygplates.RotationModel and pygplates.FeatureCollection.
            # Instead of pickling pygplates.RotationModel and pygplates.FeatureCollection we instead pickle 'self' which pickles
            # 'self.plate_reconstruction' in turn which already attempts to avoid pickling those pygplates objects.
            #
            # Note: This only works when 'self.plate_reconstruction` was created using rotation *filenames* and topology *filenames*
            #       (which is the case for the plate models downloaded by the PlateModelManager).
            #       When they're not filenames then pygplates.RotationModel and pygplates.FeatureCollection get pickled anyway.
            #
            # TODO: When pyGPlates can pickle pygplates.RotationModel and pygplates.FeatureCollection noticeably faster
            #       (than it currently does in pyGPlates 1.0), then we could go back to pickling only the parts of 'self' that
            #       are actually needed. For example, the topology features aren't needed here, so no point pickling them.
            #
            if self.use_continent_contouring:
                # Note: When continent contouring we currently don't reconstruct the continental polygons before
                #       building the continent masks. This is because the continent contouring reconstructs the continental polygons
                #       itself. An update would be to enable the continent contouring to use
                #       the reconstructed continental polygons provided by class ReconstructContinents.
                if self.num_cpus > 1:
                    with Pool(self.num_cpus) as pool:
                        pool.map(
                            partial(
                                _build_continental_mask_with_contouring_parallel,
                                seafloor_grid=self,
                                overwrite=overwrite,
                            ),
                            self._times,
                        )
                else:
                    for time in self._times:
                        self._build_continental_mask_with_contouring(
                            time,
                            overwrite=overwrite,
                        )
            else:
                # Build the continental masks from the reconstructed continental polygons.
                if self.num_cpus > 1:
                    with Pool(self.num_cpus) as pool:
                        pool.map(
                            partial(
                                _build_continental_mask_parallel,
                                seafloor_grid=self,
                                overwrite=overwrite,
                            ),
                            self._times,
                        )
                else:
                    for time in self._times:
                        self._build_continental_mask(time, overwrite=overwrite)

    def _build_continental_mask(
        self,
        time: float,
        overwrite=False,
    ):
        """Create a continental mask for a given time."""
        mask_fn = self.continent_mask_filepath.format(time)
        if os.path.isfile(mask_fn) and not overwrite:
            logger.info(
                f"Continent mask file exists and will not create again -- {mask_fn}"
            )
            return

        # Get the reconstructed continents at the requested time.
        reconstructed_continents = (
            self.reconstruct_continents.get_reconstructed_continents(
                time, self.plate_reconstruction
            )
        )

        final_grid = rasterise(
            reconstructed_continents,
            self.plate_reconstruction.rotation_model,
            key=1.0,
            shape=(self.spacingY, self.spacingX),
            extent=self.extent,
            origin="lower",
        )
        assert final_grid is not None
        final_grid[np.isnan(final_grid)] = 0.0

        write_netcdf_grid(
            self.continent_mask_filepath.format(time),
            final_grid.astype("i1"),
            extent=(-180, 180, -90, 90),
            fill_value=False,
        )
        logger.info(f"Finished building a continental mask at {time} Ma!")

    def _build_continental_mask_with_contouring(
        self,
        time: float,
        overwrite=False,
    ):
        """Build the continent mask for a given time using ptt's 'continent contouring' method.
        For more information about 'Continent Contouring', visit https://github.com/EarthByte/continent-contouring.
        """
        mask_fn = self.continent_mask_filepath.format(time)
        if os.path.isfile(mask_fn) and not overwrite:
            logger.info(
                f"Continent mask file exists and will not create again -- {mask_fn}"
            )
            return

        # Get the reconstructed continent contours mask at the max time.
        continent_contouring = self._get_continent_contouring()
        continent_mask, _ = (
            continent_contouring.get_continent_mask_and_contoured_continents(time)
        )

        write_netcdf_grid(
            self.continent_mask_filepath.format(time),
            continent_mask.astype("i1"),
            extent=(-180, 180, -90, 90),
            fill_value=False,
        )
        logger.info(
            f"Finished building a continental mask at {time} Ma using ptt's 'Continent Contouring'!"
            + " For more information about 'Continent Contouring', visit https://github.com/EarthByte/continent-contouring."
        )

    def _get_continent_contouring(self):
        """Create a ``continent_contours.ContinentContouring`` object that can be used to generate continent contours."""
        continent_contouring_point_spacing_degrees = 0.25
        continent_contouring_area_threshold_square_kms = 0
        continent_contouring_area_threshold_steradians = (
            continent_contouring_area_threshold_square_kms
            / (
                pygplates.Earth.mean_radius_in_kms  # type: ignore
                * pygplates.Earth.mean_radius_in_kms  # type: ignore
            )
        )
        continent_exclusion_area_threshold_square_kms = 800000
        continent_exclusion_area_threshold_steradians = (
            continent_exclusion_area_threshold_square_kms
            / (
                pygplates.Earth.mean_radius_in_kms  # type: ignore
                * pygplates.Earth.mean_radius_in_kms  # type: ignore
            )
        )
        continent_separation_distance_threshold_radians = (
            continent_contours.DEFAULT_CONTINENT_SEPARATION_DISTANCE_THRESHOLD_RADIANS
        )

        def continent_contouring_buffer_and_gap_distance_radians(
            time, contoured_continent
        ):
            # One distance for time interval [1000, 300] and another for time interval [250, 0].
            # And linearly interpolate between them over the time interval [300, 250].
            pre_pangea_distance_radians = math.radians(
                2.5
            )  # convert degrees to radians
            post_pangea_distance_radians = math.radians(
                0.0
            )  # convert degrees to radians
            if time > 300:
                buffer_and_gap_distance_radians = pre_pangea_distance_radians
            elif time < 250:
                buffer_and_gap_distance_radians = post_pangea_distance_radians
            else:
                # Linearly interpolate between 250 and 300 Ma.
                interp = float(time - 250) / (300 - 250)
                buffer_and_gap_distance_radians = (
                    interp * pre_pangea_distance_radians
                    + (1 - interp) * post_pangea_distance_radians
                )

            # Area of the contoured continent.
            area_steradians = contoured_continent.get_area()

            # Linearly reduce the buffer/gap distance for contoured continents with area smaller than 1 million km^2.
            area_threshold_square_kms = 500000
            area_threshold_steradians = area_threshold_square_kms / (
                pygplates.Earth.mean_radius_in_kms  # type: ignore
                * pygplates.Earth.mean_radius_in_kms  # type: ignore
            )
            if area_steradians < area_threshold_steradians:
                buffer_and_gap_distance_radians *= (
                    area_steradians / area_threshold_steradians
                )

            return buffer_and_gap_distance_radians

        return continent_contours.ContinentContouring(
            self.plate_reconstruction.rotation_model,
            self.reconstruct_continents.continent_features,
            continent_contouring_point_spacing_degrees,
            continent_contouring_area_threshold_steradians,
            continent_contouring_buffer_and_gap_distance_radians,
            continent_exclusion_area_threshold_steradians,
            continent_separation_distance_threshold_radians,
        )

    def _build_mid_ocean_ridge_seed_points(
        self,
        time: float,
    ):
        """Resolve mid-ocean ridges at ``time`` and divide them into uniformly spaced points.
        Rotate these points to the left and right of the ridge using the left and right plate velocities so that they spread from the ridge.

        .. note::

            This supports spreading asymmetry across the ridge. Each point is shifted by a small angle (0.01 degrees) to the left and right of the ridge.
            The left and right spreading rates are calculated as the difference between the left and right plate velocities and the ridge velocity at the point.
        """

        velocity_delta_time = 1.0  # Myr - the time interval over which to calculate velocity changes for the spreading rate calculation.

        # Generate statistics at uniformly spaced points along mid-ocean ridges.
        mor_boundary_statistics_dict = self.plate_reconstruction.topological_snapshot(
            time,
            # Ignore topological slab boundaries since they are not *plate* boundaries...
            include_topological_slab_boundaries=False,
        ).calculate_plate_boundary_statistics(
            uniform_point_spacing_radians=np.radians(self.ridge_sampling),
            velocity_delta_time=velocity_delta_time,
            velocity_delta_time_type=pygplates.VelocityDeltaTimeType.t_plus_delta_t_to_t,  # [t+1, t] # type: ignore
            velocity_units=pygplates.VelocityUnits.kms_per_my,  # km/Myr is the same as mm/yr # type: ignore
            boundary_section_filter=pygplates.FeatureType.gpml_mid_ocean_ridge,  # type: ignore
            return_shared_sub_segment_dict=True,
        )

        def _could_mor_have_anomalous_velocity(mor_feature):
            """Returns True if the MOR feature could have an anomalous velocity.

            The MOR velocity is calculated from [time + velocity_delta_time, time] because we specified
            'pygplates.VelocityDeltaTimeType.t_plus_delta_t_to_t' above.
            The current 'time' should have valid rotations, but 'time + velocity_delta_time' might not.
            If it doesn't then the MOR velocity can be all wrong (eg, an anomalously high value) and we return True.
            """

            # The MOR is reconstructing either by plate ID or by half stage rotation.
            mor_reconstruction_method = mor_feature.get_reconstruction_method(None)
            if (
                mor_reconstruction_method is not None
                and mor_reconstruction_method.startswith("HalfStageRotation")
            ):  # reconstruction is by half stage rotation...

                # See if MOR feature has left and right plate ids.
                left_plate_id = mor_feature.get_left_plate(None)
                right_plate_id = mor_feature.get_right_plate(None)
                if left_plate_id is not None and right_plate_id is not None:
                    # Check that valid rotations exist for the left and right plate IDs at 'time' and 'time + velocity_delta_time'.
                    # We can do this in one call to 'get_rotation' by using 'use_identity_for_missing_plate_ids=False' and checking if the result is None.
                    if (
                        self.plate_reconstruction.rotation_model.get_rotation(
                            time,
                            right_plate_id,
                            time + velocity_delta_time,
                            left_plate_id,
                            use_identity_for_missing_plate_ids=False,
                        )
                        is None
                    ):
                        return True
                # else the MOR feature doesn't have left and right plate IDs so it'll end up using zero plate IDs
                # which, while inaccurate, are not anomalous.

            else:  # reconstruction is by plate ID...

                # See if MOR feature has a reconstruction plate ID.
                reconstruction_plate_id = mor_feature.get_reconstruction_plate_id(None)
                if reconstruction_plate_id is not None:
                    # Check that valid rotations exist for the reconstruction plate ID at 'time' and 'time + velocity_delta_time'.
                    # We can do this in one call to 'get_rotation' by using 'use_identity_for_missing_plate_ids=False' and checking if the result is None.
                    if (
                        self.plate_reconstruction.rotation_model.get_rotation(
                            time,
                            reconstruction_plate_id,
                            time + velocity_delta_time,
                            use_identity_for_missing_plate_ids=False,
                        )
                        is None
                    ):
                        return True
                # else the MOR feature doesn't have a reconstruction plate ID so it'll end up using a zero plate ID
                # which, while inaccurate, is not anomalous.

            return False

        # How much to rotate each ridge point off the ridge to get a point definitely inside the plate for later topological reconstruction.
        boundary_rotation_angle_radians = np.radians(0.01)

        def _calc_shifted_mor_point_and_spreading_rate(
            stat, is_left_plate, mor_has_anomalous_velocity
        ):
            """Shift the mid-ocean ridge point at 'stat' to the left (or right) of the ridge and calculate the spreading rate for the left (or right) plate.

            If there's no left (or right) plate then return NaN for the spreading rate.
            Also if 'mor_has_anomalous_velocity' is True then return NaN for the spreading rate.
            """

            # Get the pole of rotation to shift the point to the left (or right) of the ridge.
            # The pole is perpendicular to both the boundary point (vector from Earth centre) and
            # the boundary normal to the left (or right) plate.
            #
            # Note: The boundary normal should always be perpendicular to the boundary point.
            #       So the cross product should be a non-zero vector and hence can be normalised.
            boundary_rotation_pole = pygplates.Vector3D.cross(  # type: ignore
                stat.boundary_point.to_xyz(), stat.boundary_normal
            ).to_normalised()
            # The boundary normal 'stat.boundary_normal' is defined to point to the left, so reverse it if the plate is to the right.
            if not is_left_plate:
                boundary_rotation_pole = -boundary_rotation_pole

            # Shift the boundary point into the left (or right) plate.
            # This should shift it off the ridge and thus definitely inside the plate for later topological reconstruction.
            boundary_rotation = pygplates.FiniteRotation(  # type: ignore
                boundary_rotation_pole.to_xyz(),
                boundary_rotation_angle_radians,
            )
            shifted_boundary_point = boundary_rotation * stat.boundary_point

            # If the MOR has an anomalous velocity then use NaN for the spreading rate.
            # This is because 'stat.boundary_velocity' could return an anomalously high velocity.
            if mor_has_anomalous_velocity:
                spreading_rate = np.nan
                return shifted_boundary_point, spreading_rate

            # Get the left (or right) plate velocity.
            if is_left_plate:
                plate_velocity = stat.left_plate_velocity
            else:
                plate_velocity = stat.right_plate_velocity

            if plate_velocity:
                # The spreading rate is the left (or right) plate velocity relative to the ridge velocity.
                spreading_rate = (
                    plate_velocity - stat.boundary_velocity
                ).get_magnitude()
            else:
                # There's no left (or right) plate so the spreading rate is NaN.
                # This can happen if there are gaps in plate/network coverage in a global topological model.
                spreading_rate = np.nan

            return shifted_boundary_point, spreading_rate

        # Points and their spreading rates that emerge from MORs at this time.
        shifted_mor_points = []
        point_spreading_rates = []

        # Iterate over the MOR shared sub-segments.
        for (
            mor_shared_sub_segment,
            mor_boundary_statistics,
        ) in mor_boundary_statistics_dict.items():

            # If the MOR feature could have an anomalously high velocity then we should use NaN for its spreading rate.
            #
            # The MOR velocity is calculated as a stage rotation from [time + velocity_delta_time, time].
            # The current 'time' should have valid rotations, but 'time + velocity_delta_time' might not because
            # it might be prior to the time of appearance of the MOR feature (and hence might have no rotations in rotation file).
            # That can cause the MOR velocity to be all wrong (eg, an anomalously high value).
            mor_has_anomalous_velocity = _could_mor_have_anomalous_velocity(
                mor_shared_sub_segment.get_feature()
            )

            # Iterate over the MOR boundary points in the current MOR shared sub-segment
            # and shift each point to the left and right plates.
            for stat in mor_boundary_statistics:

                # Shift boundary point to the left and caculate spreading rate for the left plate.
                left_shifted_mor_point, left_spreading_rate = (
                    _calc_shifted_mor_point_and_spreading_rate(
                        stat,
                        True,  # is_left_plate
                        mor_has_anomalous_velocity,
                    )
                )
                shifted_mor_points.append(left_shifted_mor_point)
                point_spreading_rates.append(left_spreading_rate)

                # Shift boundary point to the right and caculate spreading rate for the right plate.
                right_shifted_mor_point, right_spreading_rate = (
                    _calc_shifted_mor_point_and_spreading_rate(
                        stat,
                        False,  # is_left_plate
                        mor_has_anomalous_velocity,
                    )
                )
                shifted_mor_points.append(right_shifted_mor_point)
                point_spreading_rates.append(right_spreading_rate)

        logger.info(f"Finished building MOR seedpoints at {time} Ma!")

        return shifted_mor_points, np.array(point_spreading_rates)

    def generate(self, use_topological_model=True):
        """
        Call :meth:`reconstruct_by_topological_model` or :meth:`reconstruct_by_topologies` to generate the seafloor grids using topologies.

        Parameters
        ----------
        use_topological_model : bool, optional
            If True, use the `pygplates.TopologicalModel <https://www.gplates.org/docs/pygplates/generated/pygplates.TopologicalModel.html>`_  class to reconstruct seed points.
            If False, use the GPlately Python code to reconstruct. Default is True.

        """
        if use_topological_model:
            return self.reconstruct_by_topological_model()
        else:
            return self.reconstruct_by_topologies()

    def reconstruct_by_topologies(self):
        """Obtain all active ocean seed points which are points that have not been consumed at subduction zones
        or have not collided with continental polygons. Active points' latitudes, longitues, seafloor ages, spreading rates and all
        other general z-values are saved to a gridding input file (.npz).
        """
        self._reconstruct_by_topologies_impl(use_topological_model=False)

    def reconstruct_by_topological_model(self):
        """Use `pygplates.TopologicalModel <https://www.gplates.org/docs/pygplates/generated/pygplates.TopologicalModel.html>`_  class to reconstruct seed points.
        This method is an alternative to :meth:`reconstruct_by_topologies()` which uses Python code to do the reconstruction.
        """
        self._reconstruct_by_topologies_impl(use_topological_model=True)

    def _reconstruct_by_topologies_impl(self, use_topological_model):

        logger.info("Preparing to reconstruct ocean seed points using topologies...")

        #
        # There are three main input data sets for seafloor data gridding:
        #
        # - Initial ocean seed points (at `max_time`)
        # - Continental masks (from `max_time` to `min_time`)
        # - Mid-ocean ridge seed points (from `max_time` to `min_time`)
        #
        # We create all the continental masks up front.
        # But the initial ocean seed points and the mid-ocean ridge seed points are created at their respectives times.
        # For initial ocean seed points this is `max_time`. And for mid-ocean ridge seed points this is a time (where `min_time <= time < max_time`).
        #

        # If we're building continental masks from reconstructed continental polygons (without contouring) then
        # we first need to reconstruct the continental polygons.
        if not self.continent_mask_is_provided and not self.use_continent_contouring:
            self.reconstruct_continents.reconstruct_continent_features(
                self.plate_reconstruction, self.num_cpus
            )

        # Create a continental mask to define the ocean basin for all times between `min_time` and `max_time`.
        self._build_all_continental_masks()

        logger.info("Reconstructing ocean seed points using topologies...")

        # At each time (between `min_time` and `max_time`) generate seed points (for that time) and reconstruct them to `min_time`.
        #
        # When time is `max_time` the seed points will be the *initial* ocean seed points, and
        # for later (younger) times the seed points will be the *mid-ocean ridge* seed points created at that time.
        if self.num_cpus > 1:
            with Pool(self.num_cpus) as pool:
                #
                # The entire TopologySeafloorGrid object 'self' gets pickled.
                # We could have instead pickled individual attributes of 'self', but we need so many of them that it's
                # just easier and cleaner to pickle the entire object 'self'.
                #
                # Note: This means any changes to the pickled object will not be reflected back in the original object 'self'.
                #
                # Note: Attributes (like 'self.plate_reconstruction') that contain pyGPlates objects can be expensive to pickle
                #       (since pyGPlates 1.0 currently takes a long time to pickle objects like pygplates.RotationModel and pygplates.FeatureCollection).
                #       However if 'self.plate_reconstruction` was created using rotation *filenames* and topology *filenames*
                #       (which is the case for the plate models downloaded by the PlateModelManager) then pickling is much faster.
                #       When they're not filenames then pygplates.RotationModel and pygplates.FeatureCollection get pickled anyway (ie, slow).
                #
                pool.map(
                    partial(
                        _build_and_reconstruct_ocean_seed_points_parallel,
                        seafloor_grid=self,
                        use_topological_model=use_topological_model,
                    ),
                    self._times,
                )
        else:
            for time in self._times:
                self._build_and_reconstruct_ocean_seed_points(
                    time, use_topological_model=use_topological_model
                )

        logger.info(
            "Aggregating reconstructed ocean seed point data for gridding input..."
        )

        #
        # First gather all the reconstructed seed point data.
        #

        # List of reconstructed seed point data at each 'time' (indexed by time index).
        all_reconstructed_seed_point_data = []

        # Iterate from 'max_time' to 'min_time' to read the reconstructed seed point data (at each time) from files.
        for start_time in self._times:

            # Load the reconstructed seed point data at the current 'start_time'.
            #
            # This contains the full reconstruction (from 'start_time' to 'min_time') of seed points created at 'start_time'.
            # For initial ocean seed points this from 'max_time' to 'min_time'.
            # For mid-ocean ridge seed points this is from 'start_time' to 'min_time' (where 'min_time <= start_time < max_time').
            with np.load(
                self.reconstructed_seed_points_filepath.format(start_time),
                allow_pickle=True,
            ) as reconstructed_seed_point_data_file:
                # A Python dictionary mapping keys to arrays of reconstructed seed point data.
                reconstructed_seed_point_data = reconstructed_seed_point_data_file[
                    "data"
                ].item()
                # Keep track of reconstructed seed point data at ALL times.
                all_reconstructed_seed_point_data.append(reconstructed_seed_point_data)

        #
        # Then generate gridding input files from the reconstructed seed point data.
        #
        self._generate_gridding_input_from_reconstructed_ocean_seed_point_data(
            all_reconstructed_seed_point_data
        )

        #
        # Finally, if requested, generate debug files containing reconstructed ocean seed point data.
        #
        # These are located in the "debug" sub-directory of the save directory.
        # They can be loaded into GPlates to visualise the reconstruction of the seed points.
        #
        if self._generate_debug_output_files:
            logger.info(
                "Generating debug files containing reconstructed ocean seed point data..."
            )

            if self.num_cpus > 1:
                # Use two parallel processes.
                #
                # One to write out the single large debug file containing all reconstructed seed point data.
                # And one to write out all the individual debug files containing seed point data reconstructed from each time.
                #
                # Writing out the single large debug file takes a long time.
                # So much so that writing out all the individual files takes a comparable amount of time.
                single_debug_file_process = Process(
                    target=_generate_debug_files_containing_reconstructed_ocean_seed_point_data_parallel,
                    args=(
                        self,
                        all_reconstructed_seed_point_data,
                        self._GENERATE_SINGLE_DEBUG_FILE_CONTAINING_ALL_RECONSTRUCTED_SEEDS,
                    ),
                )
                individual_debug_files_process = Process(
                    target=_generate_debug_files_containing_reconstructed_ocean_seed_point_data_parallel,
                    args=(
                        self,
                        all_reconstructed_seed_point_data,
                        self._GENERATE_INDIVIDUAL_DEBUG_FILES_CONTAINING_RECONSTRUCTED_SEEDS,
                    ),
                )

                single_debug_file_process.start()
                individual_debug_files_process.start()

                single_debug_file_process.join()
                individual_debug_files_process.join()

            else:
                self._generate_debug_files_containing_reconstructed_ocean_seed_point_data(
                    all_reconstructed_seed_point_data
                )

    def _build_and_reconstruct_ocean_seed_points(
        self, from_time, use_topological_model
    ):
        """Creates ocean seed points at `from_time` and reconstructs them to `min_time`.

        Ocean seed points can be either the *initial* ocean seed points at `from_time=max_time` or
        *mid-ocean ridge* seed points at `from_time` (in between `max_time` and `min_time`).

        .. note::

            Progress building and reconstructing seed points at each `from_time` is safeguarded if it is ever interrupted,
            provided that ``resume_from_checkpoints`` is set to ``True``.
        """

        # The reconstructed seed point data file.
        reconstructed_seed_points_filename = (
            self.reconstructed_seed_points_filepath.format(from_time)
        )

        # If resume-from-checkpoints is enabled then return early if a reconstructed seed point data file exists for the current 'from_time'.
        if self.resume_from_checkpoints:
            if os.path.isfile(reconstructed_seed_points_filename):
                logger.info(
                    f"Reconstructed seed point data file exists and will not be created again -- {reconstructed_seed_points_filename}"
                )
                return

        # If 'from_time' is 'max_time' then create initial ocean seed points and reconstruct them.
        # Otherwise create MOR seed points at 'from_time' (where `min_time <= from_time < max_time`).
        build_and_reconstruct_initial_ocean_seed_points = from_time == self._max_time
        if build_and_reconstruct_initial_ocean_seed_points:
            # Create the initial ocean seed points.
            points, ages, spreading_rates = self._build_initial_ocean_seed_points()

            # Appearance time of initial points is their initial ages plus the initial time ('from_time=max_time').
            appearance_times = from_time + ages

            logger.info(
                f"Reconstructing {len(points)} initial ocean seed points from {from_time:.2f} Ma to {self._min_time:.2f} Ma..."
            )

        else:
            # Create mid-ocean ridge seed points.
            points, spreading_rates = self._build_mid_ocean_ridge_seed_points(from_time)

            # All MOR points have zero age at 'from_time'.
            ages = np.zeros(len(points))

            # All MOR points appear at 'from_time'.
            appearance_times = np.full(len(points), from_time)

            logger.info(
                f"Reconstructing {len(points)} mid-ocean ridge seed points from {from_time:.2f} Ma to {self._min_time:.2f} Ma..."
            )

        # A dictionary mapping keys to arrays of reconstructed seed point data.
        #
        # First two arrays are the seafloor ages and spreading rates at 'from_time'.
        # Later we'll add the reconstructed locations of active points (and their point indices) at each reconstruction time.
        #
        # Note: We don't need to store the seafloor ages and spreading rates at each reconstruction 'time' because
        #       (1) the seafloor ages at 'time' equal those at 'from_time' plus 'from_time - time' and
        #       (2) the spreading rates don't change over time.
        reconstructed_seed_point_data: dict[Union[str, int], Any] = {
            self.SEAFLOOR_AGE_KEY: ages,
            self.SPREADING_RATE_KEY: spreading_rates,
        }

        #
        # Begin the reconstruction by topology process.
        #

        # Specify the default collision detection region as subduction zones
        default_collision = _DefaultCollision(
            feature_specific_collision_parameters=[
                (
                    pygplates.FeatureType.gpml_subduction_zone,  # type: ignore
                    self.subduction_collision_parameters,
                )
            ]
        )
        # In addition to the default subduction detection, also detect continental collisions
        collision_spec = _ContinentCollision(
            # This filename string should not have a time formatted into it - this is
            # taken care of later.
            self.continent_mask_filepath,
            default_collision,
            verbose=False,
        )

        # Call the reconstruct by topologies object
        if use_topological_model:
            topology_reconstruction = _ReconstructByTopologicalModelImpl(
                self.plate_reconstruction.rotation_model,
                self.plate_reconstruction.topology_features,
                from_time,
                self._min_time,
                self._ridge_time_step,
                points,
                point_begin_times=appearance_times,
                detect_collisions=collision_spec,
            )
        else:
            topology_reconstruction = _ReconstructByTopologiesImpl(
                self.plate_reconstruction.rotation_model,
                self.plate_reconstruction.topology_features,
                from_time,
                self._min_time,
                self._ridge_time_step,
                points,
                point_begin_times=appearance_times,
                detect_collisions=collision_spec,
            )

        # Initialise the reconstruction.
        topology_reconstruction.begin_reconstruction()

        # Loop over the reconstruction times until the end of the reconstruction time span, or until
        # all points have entered their valid time range *and* either exited their time range or
        # have been deactivated (subducted forward in time or consumed by MOR backward in time).
        while True:

            # Get *all* (active and inactive) points at the current time step.
            #
            # This is the same size as 'points', which is either the initial ocean points at `time=max_time` or the MOR seed points at `time`.
            # Here 'current_points', despite being the same size, differs in that any *inactive* points at the current time
            # are None and the *active* points are at their reconstructed position at the current time.
            current_points = topology_reconstruction.get_all_current_points()

            # Get the indices of the currently *active* points into all the points.
            #
            # Note: Points that are None represent currently *inactive* points.
            #       These are points that have either:
            #         1) not been activated yet because the current time is older than their appearance time, or
            #         2) have been deactivated because the current time is younger than their dissappearance time, or
            #         3) have been deactivated through collision detection (ie, collided with a continent or trench).
            #       However, note that (2) does not apply here because the points currently don't have a hardwired disappearance time
            #       (it's implicitly '-inf'). Instead we rely on collision detection to deactivate points.
            #       And note that (1) does not apply here either, because the initial ocean seed points all exist at 'time=max_time' and
            #       all MOR seed points created at 'time' also exist at 'time'.
            #
            active_point_indices = np.fromiter(
                (
                    point_index
                    for point_index, point in enumerate(current_points)
                    if point is not None
                ),
                dtype=np.int32,
            )

            # logger.debug(
            #    f"At {time:.2f} Ma, {len(active_point_indices)} of the {len(points)} points created at {from_time:.2f} Ma are still active."
            # )

            # Store the reconstructed seed point data if any seed points are currently active.
            if len(active_point_indices) > 0:

                # Latitudes and longitudes of the active points.
                # Store as 32-bit floating-point to save memory/disk-space.
                active_latitudes = np.empty(len(active_point_indices), dtype=np.float32)
                active_longitudes = np.empty(
                    len(active_point_indices), dtype=np.float32
                )
                for index, point_index in enumerate(active_point_indices):
                    active_latitudes[index], active_longitudes[index] = current_points[
                        point_index
                    ].to_lat_lon()

                # Store the active reconstructed seed point locations their active point indices for the current time.
                #
                # Use a time "index" (associated with the current time - in the range `min_time <= time <= from_time`).
                time_index = topology_reconstruction.get_current_time_index()
                reconstructed_seed_point_data[time_index] = (
                    active_point_indices,
                    active_longitudes,
                    active_latitudes,
                )

            if not topology_reconstruction.reconstruct_to_next_time():
                break

        # Save the reconstructed seed point data to file.
        #
        # Store Python dict as a single-entry NumPy object array, and use the 'data' keyword (we'll use same keyword when loading).
        np.savez_compressed(
            reconstructed_seed_points_filename,
            data=np.array(reconstructed_seed_point_data, dtype=object),
        )

        if build_and_reconstruct_initial_ocean_seed_points:
            logger.info(
                f"...finished reconstructing {len(points)} initial ocean seed points from {from_time:.2f} Ma to {self._min_time:.2f} Ma."
            )
        else:
            logger.info(
                f"...finished reconstructing {len(points)} mid-ocean ridge seed points from {from_time:.2f} Ma to {self._min_time:.2f} Ma."
            )

    def _generate_gridding_input_from_reconstructed_ocean_seed_point_data(
        self, all_reconstructed_seed_point_data
    ):
        """Generate gridding input files from the reconstructed seed point data.

        The gridding input files will be used later when the user generates NetCDF grids of seafloor age and spreading rate.
        """

        # Iterate from 'max_time' to 'min_time' to aggregrate the reconstructed seed point data (at each time).
        for time_index, time in enumerate(self._times):

            # Store as 32-bit floating-point to save memory/disk-space.
            all_active_longitudes_at_time = np.empty(0, dtype=np.float32)
            all_active_latitudes_at_time = np.empty(0, dtype=np.float32)
            all_active_seafloor_ages_at_time = np.empty(0, dtype=np.float32)
            all_active_spreading_rates_at_time = np.empty(0, dtype=np.float32)

            # All reconstructed seed point data for seed points created at any time between 'max_time'
            # and the current 'time' will contain *reconstructed* seed points at the current 'time'.
            # So let's iterate through them and aggregrate their data.
            for start_time_index in range(0, time_index + 1):
                start_time = self._times[start_time_index]

                # Reconstructed seed point data for seed points created at 'start_time'.
                reconstructed_seed_point_data = all_reconstructed_seed_point_data[
                    start_time_index
                ]

                # There are two arrays containing the seafloor ages and spreading rates at 'start_time'.
                seafloor_ages_at_start_time = reconstructed_seed_point_data[
                    self.SEAFLOOR_AGE_KEY
                ]
                spreading_rates_at_start_time = reconstructed_seed_point_data[
                    self.SPREADING_RATE_KEY
                ]

                # Seafloor ages at 'time' equal those at 'start_time' plus 'start_time - time'.
                seafloor_ages_at_time = seafloor_ages_at_start_time + (
                    start_time - time
                )
                # Spreading rates don't change with time.
                spreading_rates_at_time = spreading_rates_at_start_time

                # Then we have the reconstructed locations of active points (and their point indices) at all times from 'start_time' to 'min_time'.
                # They are indexed using integer indices where 0 corresponds to 'start_time', 1 corresponds to 'start_time - time_increment', etc.
                #
                # However, we only need them at the current 'time'.
                # So we need to create a time index that matches 'time'.
                time_index_relative_to_start = time_index - start_time_index
                # Get the active reconstructed seed point locations their active point indices at the current time.
                reconstructed_seed_point_data_at_time = (
                    reconstructed_seed_point_data.get(time_index_relative_to_start)
                )
                # Not all reconstruction times will contain active points.
                # For example, ALL seed points (created at 'start_time') might have collided with continents and been deactivated by 'time'.
                if reconstructed_seed_point_data_at_time:
                    (
                        active_point_indices_at_time,
                        active_longitudes_at_time,
                        active_latitudes_at_time,
                    ) = reconstructed_seed_point_data_at_time

                    # Not all seed points (and hence their seafloor ages and spreading rates) at 'start_time' are active at the current 'time'.
                    # Some are still active though - otherwise we couldn't get here.
                    active_seafloor_ages_at_time = seafloor_ages_at_time[
                        active_point_indices_at_time
                    ]
                    active_spreading_rates_at_time = spreading_rates_at_time[
                        active_point_indices_at_time
                    ]

                    # Accumulate the gridding input data (that contains all data for the current 'time').
                    all_active_longitudes_at_time = np.concatenate(
                        (all_active_longitudes_at_time, active_longitudes_at_time)
                    )
                    all_active_latitudes_at_time = np.concatenate(
                        (all_active_latitudes_at_time, active_latitudes_at_time)
                    )
                    all_active_seafloor_ages_at_time = np.concatenate(
                        (all_active_seafloor_ages_at_time, active_seafloor_ages_at_time)
                    )
                    all_active_spreading_rates_at_time = np.concatenate(
                        (
                            all_active_spreading_rates_at_time,
                            active_spreading_rates_at_time,
                        )
                    )

            # Save the gridded input data (for the current time) to a file.
            gridding_input_filename = self.gridding_input_filepath.format(time)
            # Save arrays using *keyword* arguments will store each key as the name of its array (rather than just "arr_0", "arr_1", etc).
            # This way when it's loaded (with 'np.load') the arrays will be indexed by these same keys.
            gridding_input_dict = {
                self.CURRENT_LONGITUDES_KEY: all_active_longitudes_at_time,
                self.CURRENT_LATITUDES_KEY: all_active_latitudes_at_time,
                self.SEAFLOOR_AGE_KEY: all_active_seafloor_ages_at_time,
                self.SPREADING_RATE_KEY: all_active_spreading_rates_at_time,
            }
            np.savez_compressed(
                gridding_input_filename,
                **gridding_input_dict,  # pyright: ignore[reportArgumentType]
            )

    def _generate_debug_files_containing_reconstructed_ocean_seed_point_data(
        self,
        all_reconstructed_seed_point_data,
        generate_debug_files=_GENERATE_ALL_DEBUG_FILES_CONTAINING_RECONSTRUCTED_SEED_POINTS,
    ):
        """Generate debug files containing reconstructed ocean seed point data."""

        # Whether to generate the single debug file with all reconstructed seed point data.
        generate_single_debug_file_containing_all_reconstructed_seeds = (
            generate_debug_files
            == self._GENERATE_ALL_DEBUG_FILES_CONTAINING_RECONSTRUCTED_SEED_POINTS
            or generate_debug_files
            == self._GENERATE_SINGLE_DEBUG_FILE_CONTAINING_ALL_RECONSTRUCTED_SEEDS
        )
        # Whether to generate the individual debug files (for each start time).
        generate_individual_debug_files_containing_reconstructed_seeds = (
            generate_debug_files
            == self._GENERATE_ALL_DEBUG_FILES_CONTAINING_RECONSTRUCTED_SEED_POINTS
            or generate_debug_files
            == self._GENERATE_INDIVIDUAL_DEBUG_FILES_CONTAINING_RECONSTRUCTED_SEEDS
        )

        # All reconstructed seed points at ALL reconstruction times get written to single large debug file.
        all_reconstructed_seed_point_features = []

        # Iterate from 'max_time' to 'min_time' to read the reconstructed seed point data (at each time) from files.
        for start_time_index, start_time in enumerate(self._times):

            # All the seed points reconstructed from 'start_time' (to 'min_time') get written to a separate debug file
            # (with 'start_time' in the filename).
            seed_point_features_reconstructed_from_start_time = []

            # Reconstructed seed point data for seed points created at 'start_time'.
            reconstructed_seed_point_data = all_reconstructed_seed_point_data[
                start_time_index
            ]

            # There are two arrays containing the seafloor ages and spreading rates at 'start_time'.
            seafloor_ages_at_start_time = reconstructed_seed_point_data[
                self.SEAFLOOR_AGE_KEY
            ]
            spreading_rates_at_start_time = reconstructed_seed_point_data[
                self.SPREADING_RATE_KEY
            ]

            # Iterate from 'start_time' to 'min_time' to collect all reconstructions of the seed points that were created at 'start_time'.
            for time_index in range(start_time_index, len(self._times)):
                time = self._times[time_index]

                # Seafloor ages at 'time' equal those at 'start_time' plus 'start_time - time'.
                seafloor_ages_at_time = seafloor_ages_at_start_time + (
                    start_time - time
                )
                # Spreading rates don't change with time.
                spreading_rates_at_time = spreading_rates_at_start_time

                # Then we have the reconstructed locations of active points (and their point indices) at all times from 'start_time' to 'min_time'.
                # They are indexed using integer indices where 0 corresponds to 'start_time', 1 corresponds to 'start_time - time_increment', etc.
                #
                # However, we only need them at the current 'time'.
                # So we need to create a time index that matches 'time'.
                time_index_relative_to_start = time_index - start_time_index
                # Get the active reconstructed seed point locations their active point indices at the current time.
                reconstructed_seed_point_data_at_time = (
                    reconstructed_seed_point_data.get(time_index_relative_to_start)
                )
                # Not all reconstruction times will contain active points.
                # For example, ALL seed points (created at 'start_time') might have collided with continents and been deactivated by 'time'.
                if reconstructed_seed_point_data_at_time:
                    (
                        active_point_indices_at_time,
                        active_longitudes_at_time,
                        active_latitudes_at_time,
                    ) = reconstructed_seed_point_data_at_time

                    # Not all seed points (and hence their seafloor ages and spreading rates) at 'start_time' are active at the current 'time'.
                    # Some are still active though - otherwise we couldn't get here.
                    active_seafloor_ages_at_time = seafloor_ages_at_time[
                        active_point_indices_at_time
                    ]
                    active_spreading_rates_at_time = spreading_rates_at_time[
                        active_point_indices_at_time
                    ]

                    #
                    # Save currently active reconstructed seed points and their seafloor ages and spreading rates as a coverage to GPML.
                    #

                    seed_points_feature = pygplates.Feature()  # type: ignore
                    seed_points_coverage_geometry = pygplates.MultiPointOnSphere(  # type: ignore
                        zip(active_latitudes_at_time, active_longitudes_at_time)
                    )
                    seed_points_coverage_scalars = {
                        pygplates.ScalarType.create_gpml(  # type: ignore
                            "SeafloorAge"
                        ): active_seafloor_ages_at_time,
                        pygplates.ScalarType.create_gpml(  # type: ignore
                            "SpreadingRate"
                        ): active_spreading_rates_at_time,
                    }
                    seed_points_feature.set_geometry(
                        (seed_points_coverage_geometry, seed_points_coverage_scalars)
                    )
                    # Only visible at current time.
                    seed_points_feature.set_valid_time(
                        time + 0.5 * self._ridge_time_step,
                        time - 0.5 * self._ridge_time_step,
                    )  # type: ignore

                    # The feature name provides clues as to when and where the reconstructed seed points originated.
                    seed_points_feature.set_name(
                        f"Seed points created at {start_time} Ma"
                    )

                    # Store with the seed points reconstructed from 'start_time'.
                    if generate_individual_debug_files_containing_reconstructed_seeds:
                        seed_point_features_reconstructed_from_start_time.append(
                            seed_points_feature
                        )
                    # Store with all reconstructed seed points.
                    if generate_single_debug_file_containing_all_reconstructed_seeds:
                        all_reconstructed_seed_point_features.append(
                            seed_points_feature
                        )

            # Write a debug file containing the seed points reconstructed from 'start_time' to 'min_time'.
            if generate_individual_debug_files_containing_reconstructed_seeds:
                # When 'start_time' is 'max_time' then this is the initial ocean basin seed points.
                # Otherwise 'start_time' satisfies 'min_time <= start_time < max_time' and this is the mid-ocean ridge seed points created at 'start_time'.
                if start_time == self._max_time:
                    # Filename already has 'max_time' in it.
                    debug_reconstructed_seed_points_filename = self.debug_initial_ocean_basin_reconstructed_seed_points_filepath.format(
                        start_time
                    )
                else:
                    # Generate a filename with 'start_time' in it.
                    debug_reconstructed_seed_points_filename = self.debug_mid_ocean_ridge_reconstructed_seed_points_filepath.format(
                        start_time
                    )
                pygplates.FeatureCollection(  # type: ignore
                    seed_point_features_reconstructed_from_start_time
                ).write(debug_reconstructed_seed_points_filename)

        if generate_single_debug_file_containing_all_reconstructed_seeds:
            # Write one big debug file containing ALL seed points at ALL reconstruction times.
            #
            # This includes the initial seed points as well as the mid-ocean ridges created at later times.
            # Including all their reconstructions back to 'min_time'.
            pygplates.FeatureCollection(  # type: ignore
                all_reconstructed_seed_point_features
            ).write(self.debug_all_reconstructed_seed_points_filepath)

    def lat_lon_z_to_netCDF(
        self,
        zval_name,
        time_arr=None,
        unmasked=False,
        nprocs=None,
    ):
        """Produce a netCDF4 grid of a z-value identified by its ``zval_name`` for a given time range in ``time_arr``.

        Seafloor age can be gridded by passing ``zval_name`` as ``SEAFLOOR_AGE``, and spreading
        rate can be gridded with ``SPREADING_RATE``.

        Saves all grids to compressed netCDF format in the attributed directory. Grids
        can be read into ndarray format using :func:`gplately.read_netcdf_grid()`.

        Parameters
        ----------
        zval_name : str
            A string identifier for the z-value.
        time_arr : list of float, default=None
            A time range to turn lons, lats and z-values into netCDF4 grids. If not provided,
            ``time_arr`` defaults to the full ``time_array`` provided to :class:`TopologySeafloorGrid`.
        unmasked : bool, default=False
            Save unmasked grids, in addition to masked versions.
        nprocs : int, optional
            Optional number of CPUs to use for producing grids.
            If not specified then defaults to the number of CPUs specified in :py:meth:`__init__`.
            If specified then must be an integer or convertible to an integer (eg, float is rounded towards zero).
            If positive then uses that many CPUs.
            If ``1`` then executes in serial (ie, is not parallelized).
            If ``0`` then a ``ValueError`` is raised.
            If ``-1`` then all available CPUs are used.
            If ``-2`` then all available CPUs except one are used, etc.
        """

        # User can put any time array within TopologySeafloorGrid bounds, but if none
        # is provided, it defaults to the attributed time array
        if time_arr is None:
            time_arr = self._times

        if nprocs is None:
            # Use default number of CPUs (specified in '__init__()').
            num_cpus = self.num_cpus
        else:
            # Determine number of CPUs to use.
            num_cpus = _get_num_cpus(nprocs)

        if num_cpus > 1:
            with Pool(num_cpus) as pool:
                pool.map(
                    partial(
                        _lat_lon_z_to_netCDF_time,
                        zval_name=zval_name,
                        file_collection=self.file_collection,
                        save_directory=self.save_directory,
                        extent=self.extent,
                        resX=self.spacingX,
                        resY=self.spacingY,
                        unmasked=unmasked,
                        continent_mask_filename=self.continent_mask_filepath,
                        gridding_input_filename=self.gridding_input_filepath,
                    ),
                    time_arr,
                )
        else:
            for time in time_arr:
                _lat_lon_z_to_netCDF_time(
                    time=time,
                    zval_name=zval_name,
                    file_collection=self.file_collection,
                    save_directory=self.save_directory,
                    extent=self.extent,
                    resX=self.spacingX,
                    resY=self.spacingY,
                    unmasked=unmasked,
                    continent_mask_filename=self.continent_mask_filepath,
                    gridding_input_filename=self.gridding_input_filepath,
                )


# 'SeafloorGrid' is the pre-2.1 name of TopologySeafloorGrid, kept as a deprecated alias.
#
# It is the *same* class (not a subclass), so 'isinstance()' checks and type comparisons work with
# either name. The warning is raised when the name is looked up (module '__getattr__', PEP 562),
# which also covers 'gplately.oceans' and 'gplately.grids.oceans' (aliases of this module) and
# unpickling objects pickled under the old name.
SEAFLOOR_GRID_DEPRECATION_MESSAGE = (
    "`SeafloorGrid` has been deprecated, use `TopologySeafloorGrid` instead"
)


def __getattr__(name):
    if name == "SeafloorGrid":
        warnings.warn(SEAFLOOR_GRID_DEPRECATION_MESSAGE, DeprecationWarning, stacklevel=2)  # this, the caller
        return TopologySeafloorGrid
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def _lat_lon_z_to_netCDF_time(
    time,
    zval_name,
    file_collection,
    save_directory: Union[str, Path],
    extent,
    resX,
    resY,
    continent_mask_filename: str,
    gridding_input_filename: str,
    unmasked=False,
):
    # Read the gridding input made by ReconstructByTopologies:
    # Use pandas to load in lons, lats and z values from npz files
    with np.load(gridding_input_filename.format(time)) as npz_loaded:
        curr_data = pd.DataFrame.from_dict(
            # The key names become the column headers...
            {column: npz_loaded[column] for column in npz_loaded.files},
            orient="columns",
        )

    # drop invalid data
    curr_data = curr_data.replace([np.inf, -np.inf], np.nan)
    curr_data = curr_data.dropna(
        subset=[
            TopologySeafloorGrid.CURRENT_LONGITUDES_KEY,
            TopologySeafloorGrid.CURRENT_LATITUDES_KEY,
            zval_name,
        ]
    )

    # drop data with seafloor age greater than a certain threshold
    # TODO: we may need some explaination -- MC 2026-05-30
    seafloor_age_threshold_ma = 350.0
    if TopologySeafloorGrid.SEAFLOOR_AGE_KEY == zval_name:
        curr_data = curr_data.drop(
            curr_data[curr_data.SEAFLOOR_AGE > seafloor_age_threshold_ma].index
        )

    # Drop duplicate latitudes and longitudes
    unique_data = curr_data.drop_duplicates(
        subset=[TopologySeafloorGrid.CURRENT_LONGITUDES_KEY, TopologySeafloorGrid.CURRENT_LATITUDES_KEY]
    )

    # Acquire lons, lats and zvalues for each time
    lons = unique_data[TopologySeafloorGrid.CURRENT_LONGITUDES_KEY].to_list()
    lats = unique_data[TopologySeafloorGrid.CURRENT_LATITUDES_KEY].to_list()
    zdata = np.array(unique_data[zval_name].to_list())

    # zdata = np.where(zdata > 375, float("nan"), zdata), to deal with vmax in the future
    # zdata = np.nan_to_num(zdata)

    # Create a regular grid on which to interpolate lats, lons and zdata
    extent_globe = extent
    grid_lon = np.linspace(extent_globe[0], extent_globe[1], resX)
    grid_lat = np.linspace(extent_globe[2], extent_globe[3], resY)
    X, Y = np.meshgrid(grid_lon, grid_lat)

    # Interpolate lons, lats and zvals over a regular grid using nearest neighbour interpolation
    interpolation_method = "nearest"
    Z = tools.griddata_sphere((lons, lats), zdata, (X, Y), method=interpolation_method)
    Z = Z.astype("f4")  # float32 precision

    unmasked_basename = f"{zval_name}_grid_unmasked_{time:0.2f}Ma.nc"
    grid_basename = f"{zval_name}_grid_{time:0.2f}Ma.nc"
    if file_collection:
        unmasked_basename = f"{file_collection}_{unmasked_basename}"
        grid_basename = f"{file_collection}_{grid_basename}"
    output_dir = os.path.join(save_directory, zval_name)
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    grid_output_unmasked = os.path.join(output_dir, unmasked_basename)
    grid_output = os.path.join(output_dir, grid_basename)

    common_metadata = {
        # Still the class's pre-2.1 name (now a deprecated alias), so that grids written by
        # TopologySeafloorGrid are labelled the same as before.
        "metadata_source": "GPlately.SeafloorGrid",
        "zvalue_name": zval_name,
        "reconstruction_time_ma": float(time),
        "model_name": file_collection if file_collection else "",
        "interpolation_method": interpolation_method,
        "input_point_count": int(len(curr_data)),
        "unique_input_point_count": int(len(unique_data)),
        "grid_lon_count": int(resX),
        "grid_lat_count": int(resY),
        "grid_extent": list(extent),
        "continent_mask_file": continent_mask_filename.format(time),
        "gridding_input_file": gridding_input_filename.format(time),
        "zvalue_min": float(np.nanmin(zdata)) if len(zdata) else None,
        "zvalue_max": float(np.nanmax(zdata)) if len(zdata) else None,
    }
    if zval_name == "SEAFLOOR_AGE":
        common_metadata["seafloor_age_threshold_ma"] = seafloor_age_threshold_ma

    # Whether to enable *lossy* compression, or not (None).
    #
    # Lossy compression reduces *spreading rate* grid file sizes quite significantly.
    # Not so much for *seafloor age*.
    # However we still enable it for both.
    #
    # Note: Previously this was quantised to 2 significant digits.
    #       However we want reasonable accuracy for the seafloor age grid, so setting
    #       it to 3 significant digits since ages can be 3 digits (before the decimal point).
    #       We also use 3 significant digits for spreading rate.
    significant_digits = None
    if TopologySeafloorGrid.SEAFLOOR_AGE_KEY == zval_name:
        significant_digits = 3
    elif TopologySeafloorGrid.SPREADING_RATE_KEY == zval_name:
        significant_digits = 3

    if unmasked:
        write_netcdf_grid(
            grid_output_unmasked,
            Z,
            extent=extent,
            significant_digits=significant_digits,
            fill_value=None,
            metadata=common_metadata,
        )

    # Identify regions in the grid in the continental mask
    # We need the continental mask to match the number of nodes
    # in the uniform grid defined above. This is important if we
    # pass our own continental mask to TopologySeafloorGrid
    cont_mask = read_netcdf_grid(
        continent_mask_filename.format(time), realign=True, resize=(resX, resY)
    )

    # The fill value to use for masking out continents.
    masked_fill_value = default_netcdf_fill_value(Z, significant_digits)

    # Use the continental mask to mask out continents
    Z[cont_mask.astype(bool)] = masked_fill_value  # type: ignore

    write_netcdf_grid(
        grid_output,
        Z,
        extent=extent,
        significant_digits=significant_digits,
        fill_value=masked_fill_value,
        metadata=common_metadata,
    )
    logger.info(f"{zval_name} netCDF grids for {time:0.2f} Ma complete!")


def _build_continental_mask_parallel(
    time: float,
    seafloor_grid,
    overwrite,
):
    # Dispatch from parallel helper function to TopologySeafloorGrid class method.
    seafloor_grid._build_continental_mask(time=time, overwrite=overwrite)


def _build_continental_mask_with_contouring_parallel(
    time: float,
    seafloor_grid,
    overwrite,
):
    # Dispatch from parallel helper function to TopologySeafloorGrid class method.
    seafloor_grid._build_continental_mask_with_contouring(
        time=time, overwrite=overwrite
    )


def _generate_debug_files_containing_reconstructed_ocean_seed_point_data_parallel(
    seafloor_grid,
    all_reconstructed_seed_point_data,
    generate_debug_files,
):
    # Dispatch from parallel helper function to TopologySeafloorGrid class method.
    seafloor_grid._generate_debug_files_containing_reconstructed_ocean_seed_point_data(
        all_reconstructed_seed_point_data, generate_debug_files
    )


def _build_and_reconstruct_ocean_seed_points_parallel(
    time,
    seafloor_grid,
    use_topological_model,
):
    # Dispatch from parallel helper function to TopologySeafloorGrid class method.
    seafloor_grid._build_and_reconstruct_ocean_seed_points(
        time, use_topological_model=use_topological_model
    )


def _create_icosahedral_mesh(refinement_levels):
    """Return an icosahedral mesh as a `pygplates.MultiPointOnSphere` object.

    This global mesh will later be masked with a set of continental or COB terrane
    polygons to define the ocean basin at a given reconstruction time.
    The `refinement_levels` integer is proportional to the resolution of the
    mesh and the ocean/continent boundary.

    Parameters
    ----------
    refinement_levels : int
        Refine the number of points in the triangulation. The larger the
        refinement level, the sharper the ocean basin resolution.

    Returns
    -------
    multi_point : `pygplates.MultiPointOnSphere`
        The longitues and latitudes that make up the icosahedral ocean mesh
        collated into a `pygplates.MultiPointOnSphere` object.
    """

    # Create the ocean basin mesh (icosahedral spherical mesh)
    vertices, _ = get_mesh(refinement_levels, use_stripy_icosahedron=True)
    return pygplates.MultiPointOnSphere(
        [tuple(reversed(xyz2lonlat(v[0], v[1], v[2]))) for v in vertices]
    )


def _get_num_cpus(nprocs):
    """Return the number of CPUs to use. The multiprocessing.Pool doesn't support negative numbers like joblib does,
    so we need this function to convert negative numbers to positive numbers.

    Parameters
    ----------
    nprocs : int
        The number of CPUs to use for parts of the code that are parallelized.
        Must be an integer or convertible to an integer (eg, float is rounded towards zero).
        If positive then uses that many CPUs.
        If ``1`` then executes in serial (ie, is not parallelized).
        If ``0`` then a ``ValueError`` is raised.
        If ``-1`` then all available CPUs are used.
        If ``-2`` then all available CPUs except one are used, etc.
    """

    try:
        nprocs = int(nprocs)
    except ValueError:
        raise TypeError('"nprocs" should be an integer, or convertible to integer')

    if nprocs == 0:
        raise ValueError('"nprocs" should not be zero')

    if nprocs > 0:
        # A positive integer specifying the number of CPUs to use.
        num_cpus = nprocs
    else:  # nprocs < 0
        #
        # A negative integer specifying the number of CPUs to NOT use.
        # '-1' means use all CPUs. '-2' means use all CPUs but one. Etc.
        try:
            num_cpus = cpu_count() + 1 + nprocs
            # If specified more CPUs to NOT use than there are CPUs available.
            if num_cpus < 1:
                num_cpus = 1
        except NotImplementedError:
            num_cpus = 1

    return num_cpus

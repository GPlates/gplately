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
import logging as _logging

from .utils import settings
from .utils.check_pmm import (
    ensure_plate_model_manager_compatible,
    get_required_pmm_version,
)
from .utils.log_utils import setup_logging
from .utils.version import get_distribution_version

setup_logging()
del setup_logging

REQUIRED_PMM_VERSION = get_required_pmm_version()

__version__ = get_distribution_version()


# GPlately itself does not use this.
if any(s in __version__ for s in ["post", "git", "dirty"]):
    USING_DEV_VERSION = True
else:
    USING_DEV_VERSION = False

# The version is that of the last install: an editable install can have newer code.
_logging.getLogger("gplately").debug(
    "GPlately, installed as version %s, in %s", __version__, __path__[0]
)

ensure_plate_model_manager_compatible(REQUIRED_PMM_VERSION)
del ensure_plate_model_manager_compatible
del get_required_pmm_version

from plate_model_manager import PlateModel, PlateModelManager, PresentDayRasterManager

from . import auxiliary, ptt

from .auxiliary import get_plate_reconstruction, get_gplot
from .data_server import DataServer
from .raster import Raster
from .lib.paleobathymetry import (
    AGE_DEPTH_MODELS,
    DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS,
    age_to_basement_depth,
    dutkiewicz_2017_sediment_thickness,
    sediment_isostatic_correction,
    add_sediment_to_basement_depth,
)
from .grids.paleobathymetry import generate_paleobathymetry_grids
from .grids.distance_grids import (
    PRESENT_DAY_PASSIVE_MARGINS_FILENAME,
    generate_passive_margin_distance_grids,
)
from .grids.sediment_thickness import generate_sediment_thickness_grids
from .grids.pybacktrack_paleobathymetry import merge_pybacktrack_paleobathymetry
from .grids.continent_contouring import (
    continent_contouring_buffer_and_gap_ramp,
    generate_continent_contours,
)
from .grids.passive_margins import generate_passive_margins
from .grids import (
    read_netcdf_grid,
    write_netcdf_grid,
    default_netcdf_fill_value,
    reconstruct_grid,
)
from .lib.reconstruct import (
    reconstruct_points,
    reconstruct_points_with_model_files,
    reverse_reconstruct_points,
    reverse_reconstruct_points_with_model_files,
)
from .plot.cartopy_plot import CartopyPlotEngine
from .plot.plot_engine import PlotEngine
from .plot.pygmt_plot import PygmtPlotEngine
from .plot.hillshade import get_topo_cmap
from .grids.topology_seafloor_grid import TopologySeafloorGrid
from .grids.isochron_seafloor_grid import IsochronSeafloorGrid, OutputScalarType

from .plot import PlotTopologies
from .points import Points
from .ptt.continent_contours import ContinentContouring, ContouredContinent
from .ptt.resolve_topologies import (
    resolve_topological_snapshot,
    resolve_topological_snapshot_into_features,
    resolve_topologies,
    resolve_topologies_into_features,
)
from .ptt.ridge_spreading_rate import spreading_rates as ridge_spreading_rate
from .ptt.subduction_convergence import subduction_convergence
from .reconstruction import PlateReconstruction
from .tools import EARTH_RADIUS
from .geometry import pygplates_to_shapely
from .utils.io_utils import load_feature_collection

# To make the `gplately.mapping` module available for backward compatibility, we import the `plot` module
# and assign it to `sys.modules["gplately.mapping"]`. This allows users to access the plotting functionalities through
# the `gplately.mapping` namespace, even though the actual implementation resides in the `plot` module.
# And also do the same thing for deprecated modules for backward compatibility.
import sys
from . import plot as _plot
from .grids import topology_seafloor_grid as _topology_seafloor_grid

# Import the deprecated modules for backward compatibility
from .deprecated import (
    pygplates as _pygplates,
    download as _download,
    data as _data,
    parallel as _parallel,
)

sys.modules["gplately.mapping"] = _plot
sys.modules["gplately.pygplates"] = _pygplates
sys.modules["gplately.download"] = _download
sys.modules["gplately.data"] = _data
sys.modules["gplately.parallel"] = _parallel
# The module holding SeafloorGrid (now a deprecated alias of TopologySeafloorGrid) used to be "gplately.oceans"
# and, in 2.1.0rc0, "gplately.grids.oceans" (also reachable as attributes; see "__getattr__" below and in "grids").
sys.modules["gplately.oceans"] = _topology_seafloor_grid
sys.modules["gplately.grids.oceans"] = _topology_seafloor_grid

# Clean up namespace
del _download
del _data
del _pygplates
del _plot
del _parallel
del _topology_seafloor_grid
del sys

__all__ = [
    # modules
    "auxiliary",
    "ptt",
    # main classes
    "DataServer",
    "PlateReconstruction",
    "PlotTopologies",
    "Points",
    "Raster",
    "IsochronSeafloorGrid",
    "TopologySeafloorGrid",
    # other classes
    "ContinentContouring",
    "ContouredContinent",
    "PlateModel",
    "PlateModelManager",
    "PresentDayRasterManager",
    "PlotEngine",
    "CartopyPlotEngine",
    "PygmtPlotEngine",
    # functions
    "read_netcdf_grid",
    "write_netcdf_grid",
    "default_netcdf_fill_value",
    "reconstruct_grid",
    "reconstruct_points",
    "reconstruct_points_with_model_files",
    "ridge_spreading_rate",
    "subduction_convergence",
    "load_feature_collection",
    "get_plate_reconstruction",
    "get_gplot",
    # paleobathymetry workflow (steps 1-5)
    "age_to_basement_depth",
    "generate_passive_margin_distance_grids",
    "generate_continent_contours",
    "generate_passive_margins",
    "continent_contouring_buffer_and_gap_ramp",
    "generate_sediment_thickness_grids",
    "dutkiewicz_2017_sediment_thickness",
    "sediment_isostatic_correction",
    "add_sediment_to_basement_depth",
    "generate_paleobathymetry_grids",
    "merge_pybacktrack_paleobathymetry",
    # constants
    "EARTH_RADIUS",
    "AGE_DEPTH_MODELS",
    "DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS",
    "PRESENT_DAY_PASSIVE_MARGINS_FILENAME",
]


def __getattr__(name):
    # 'SeafloorGrid' is a deprecated alias of TopologySeafloorGrid (the same class), so warn when it's looked up.
    # Note: It's not in '__all__', so that 'from gplately import *' doesn't warn.
    if name == "SeafloorGrid":
        import warnings
        from .grids.topology_seafloor_grid import SEAFLOOR_GRID_DEPRECATION_MESSAGE

        warnings.warn(
            SEAFLOOR_GRID_DEPRECATION_MESSAGE,
            DeprecationWarning,
            stacklevel=2,  # this, the caller
        )
        return TopologySeafloorGrid
    # 'gplately.oceans' is in 'sys.modules' (above), but importing it that way doesn't make it an attribute.
    if name == "oceans":
        from .grids import topology_seafloor_grid

        return topology_seafloor_grid
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

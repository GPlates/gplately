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

import argparse
import logging
import os
import tempfile

import pygplates

from ..grids.simple_paleobathymetry import simple_paleobathymetry
from ..lib.paleobathymetry import AGE_DEPTH_MODELS
from .passive_margins import (
    _add_contouring_arguments,
    _contouring_kwargs,
    _contouring_options_given,
    _resolve_continent_files,
)
from .sediment_thickness import (
    _add_common_arguments,
    _add_distance_arguments,
    _find_distance_grids,
    _max_reconstruction_time,
    _resolve_age_grid_filenames_and_times,
    _resolve_distance_grid_kwargs,
    _resolve_rotation_topology_proximity_files,
)

_logger = logging.getLogger("gplately")


def _run_paleobathymetry(args):
    # The merged static-polygons file below, if one is needed, is written inside this and
    # goes away with it. It used to be a NamedTemporaryFile(delete=False), which nothing
    # ever deleted -- one abandoned .gpmlz in the system temp directory per run.
    # ignore_cleanup_errors: the grids are already written by the time this unwinds, so a
    # file still held open here (Windows, in particular) must not turn a finished run into a
    # traceback.
    with tempfile.TemporaryDirectory(
        prefix="gplately-paleobathymetry-", ignore_cleanup_errors=True
    ) as scratch_dir:
        _run_paleobathymetry_in(args, scratch_dir)


def _run_paleobathymetry_in(args, scratch_dir):
    # The contouring options checked before anything is fetched.
    contouring_options = _contouring_options_given(args, "--contour-point-spacing")
    if args.continent_filenames:
        contouring_options.insert(0, "--continents")
    if contouring_options and not args.contour_continents:
        raise Exception(
            f"{', '.join(contouring_options)} {'needs' if len(contouring_options) == 1 else 'need'} "
            "--contour-continents."
        )
    contouring_kwargs = _contouring_kwargs(args) if args.contour_continents else None

    age_grid_filenames_and_times, plate_model = _resolve_age_grid_filenames_and_times(
        args
    )
    if args.distance_grids_dir:
        # Step 2's grids from an earlier run: nothing of Step 2's is needed, except the
        # rotations for Step 5.
        step_2_options = [
            flag
            for flag, value in (
                ("--proximity-features", args.proximity_filenames),
                ("--proximity-feature-types", args.proximity_feature_types),
                ("--topologies", args.topology_filenames),
                ("--continent-obstacles", args.continent_obstacle_filenames),
                ("--route-around-continents", args.route_around_continents),
                ("--max-reconstruction-time", args.max_reconstruction_time),
                ("--contour-continents", args.contour_continents or None),
            )
            if value is not None and value != []
        ]
        if step_2_options:
            raise Exception(
                f"{', '.join(step_2_options)} {'is' if len(step_2_options) == 1 else 'are'} "
                "for computing Step 2's distance grids, which --distance-grids-dir replaces."
            )
        rotation_files = args.rotation_filenames or (
            plate_model.get_rotation_model() if plate_model else None
        )
        if args.pybacktrack and not rotation_files:
            raise Exception(
                "--pybacktrack needs rotation files: use -m/--model, or --rotations."
            )
        # Times with none are left to the library, which skips them (or, with
        # --pybacktrack, refuses), and says so.
        kwargs = dict(
            distance_grids=_find_distance_grids(
                args, age_grid_filenames_and_times, warn_of_missing=False
            )
        )
    elif args.contour_continents:
        # The contoured passive margins and continents are Step 2's proximity features and
        # obstacles.
        replaced = [
            flag
            for flag, value in (
                ("--proximity-features", args.proximity_filenames),
                ("--proximity-feature-types", args.proximity_feature_types),
                ("--continent-obstacles", args.continent_obstacle_filenames),
            )
            if value
        ]
        if replaced:
            raise Exception(
                f"{', '.join(replaced)} cannot be given with --contour-continents: the "
                "contoured passive margins and continents take their place."
            )
        rotation_files, topology_files, _ = _resolve_rotation_topology_proximity_files(
            args, plate_model, contouring=True
        )
        kwargs = dict(
            topological_features=topology_files,
            continent_features=_resolve_continent_files(args, plate_model),
            contouring_kwargs=contouring_kwargs,
            contours_as_obstacles=args.route_around_continents is not False,
            shortest_path_grid_subdivision_depth=args.shortest_path_grid_depth,
            max_reconstruction_time=_max_reconstruction_time(args, plate_model),
        )
    else:
        rotation_files, topology_files, proximity_files = (
            _resolve_rotation_topology_proximity_files(args, plate_model)
        )
        kwargs = _resolve_distance_grid_kwargs(args, plate_model)
        kwargs.update(
            proximity_features=proximity_files,
            topological_features=topology_files,
            proximity_feature_types=args.proximity_feature_types,
            max_reconstruction_time=_max_reconstruction_time(args, plate_model),
        )
    if args.pybacktrack:
        static_polygon_filename = args.static_polygons or (
            plate_model.get_layer("StaticPolygons") if plate_model else None
        )
        present_day_age_grid_filename = args.present_day_age_grid or (
            plate_model.get_age_grid(0) if plate_model else None
        )
        if not static_polygon_filename:
            raise Exception(
                "--pybacktrack requires --static-polygons (unless -m/--model's plate "
                "model provides a StaticPolygons layer)."
            )
        if not present_day_age_grid_filename:
            raise Exception(
                "--pybacktrack requires --present-day-age-grid (unless -m/--model is used, "
                "which fetches the age grid at 0 Ma automatically)."
            )
        if isinstance(static_polygon_filename, (list, tuple)):
            if len(static_polygon_filename) > 1:
                # pyBacktrack's static_polygon_filename takes exactly one file; merge
                # rather than silently dropping every file but the first.
                merged = pygplates.FeatureCollection()
                for filename in static_polygon_filename:
                    merged.add(pygplates.FeatureCollection(filename))
                merged_filename = os.path.join(
                    scratch_dir, "merged_static_polygons.gpmlz"
                )
                merged.write(merged_filename)
                _logger.info(
                    f"Merged {len(static_polygon_filename)} StaticPolygons files into "
                    f"{merged_filename} for --pybacktrack"
                )
                static_polygon_filename = merged_filename
            else:
                static_polygon_filename = static_polygon_filename[0]
        kwargs.update(
            pybacktrack=True,
            static_polygon_filename=static_polygon_filename,
            present_day_age_grid_filename=present_day_age_grid_filename,
        )

    simple_paleobathymetry(
        rotation_model=rotation_files,
        age_grid_filenames_and_times=age_grid_filenames_and_times,
        age_depth_model=args.age_depth_model,
        grid_spacing=args.grid_spacing,
        internal_grid_spacing=args.internal_grid_spacing,
        time_increment=args.time_increment,
        anchor_plate_id=args.anchor_plate_id or 0,
        clamp_distance_km=args.clamp_distance_km,
        richards_table_filename=args.richards_table,
        output_directory=args.output_dir,
        decimal_places_in_time=args.decimal_places_in_time,
        # Written, so not kept: at 0.1 degrees each grid is about 52 MB.
        return_grids=False,
        nprocs=args.nprocs,
        max_memory_usage_in_gb=args.max_memory_usage_in_gb,
        **kwargs,
    )
    _logger.info(f"Paleobathymetry grids written to {args.output_dir}")


def add_parser(parser):
    """add command line argument parser for 'paleobathymetry'"""

    cmd = parser.add_parser(
        "paleobathymetry",
        aliases=("pb",),
        help="Run the simple_paleobathymetry workflow (Steps 1-4, optionally 5) end to end.",
        add_help=True,
        description=(
            "Reconstruct paleobathymetry of ocean crust from a seafloor-age grid: age -> "
            "basement depth (Step 1), distance to the nearest passive continental margin "
            "(Step 2), predicted sediment thickness (Step 3), and isostatically-compensated "
            "paleobathymetry (Step 4). Optionally (--pybacktrack) also merge in pyBacktrack's "
            "present-day paleobathymetry (Step 5) to also cover submerged continental crust "
            "and crust that has since subducted. A port of EarthByte's simple_paleobathymetry "
            "workflow; see gplately.simple_paleobathymetry() for the Python API. Step 2 "
            "routes distances around continents by default, as the original workflow "
            "does; pass --no-route-around-continents for straight-line great-circle "
            "distances.\n\n"
            "Example usage:\n"
            "    gplately pb output_dir -m muller2025 -e 0 -s 10\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    _add_common_arguments(cmd)
    _add_distance_arguments(cmd)
    cmd.add_argument(
        "--contour-continents",
        action="store_true",
        dest="contour_continents",
        help="contour continental polygons through time, as 'generate-passive-margins' "
        "does, and measure Step 2's distances to the passive margins found (routing around "
        "the contoured continents, unless --no-route-around-continents): needed for deep "
        "time, beyond about 250 Ma. The polygons are -m/--model's continental polygons (and "
        "cratons), or --continents. Contoured at every --time-increment, back as far as "
        "Step 2 reconstructs, and written to output_dir/ContinentContours",
    )
    cmd.add_argument(
        "--continents",
        metavar="continent_filenames",
        nargs="+",
        dest="continent_filenames",
        default=[],
        help="with --contour-continents, continental polygon (or craton) file(s) to "
        "contour; alternative to -m/--model",
    )
    _add_contouring_arguments(
        cmd,
        point_spacing_flags=("--contour-point-spacing",),
        condition="--contour-continents",
    )
    cmd.add_argument(
        "--distance-grids-dir",
        metavar="distance_grids_dir",
        default=None,
        dest="distance_grids_dir",
        help="reuse Step 2's distance grids from an earlier run (the Distances folder of "
        "an earlier 'paleobathymetry' run, or a 'generate-distance-grids' output directory) "
        "rather than computing them again; Steps 1, 3 and 4 (and 5) run as usual. They "
        "must be at --grid-spacing",
    )
    cmd.add_argument(
        "--age-depth-model",
        metavar="age_depth_model",
        choices=AGE_DEPTH_MODELS,
        default="gdh1",
        dest="age_depth_model",
        help="thermal-subsidence (age -> basement depth) model; default: gdh1. Also used "
        "by --pybacktrack, so Steps 1-4 and Step 5 agree",
    )
    cmd.add_argument(
        "--richards-table",
        metavar="richards_table",
        default=None,
        dest="richards_table",
        help="age-depth lookup table for --age-depth-model rhcw18, used by --pybacktrack "
        "as well; "
        "default: the table shipped with gplately",
    )
    cmd.add_argument(
        "--pybacktrack",
        action="store_true",
        dest="pybacktrack",
        help="also run Step 5: merge in pyBacktrack's present-day paleobathymetry, to also "
        "cover submerged continental crust and crust that has since subducted. Requires the "
        "optional 'pybacktrack' package, 1.5 or later (pip install 'pybacktrack>=1.5', or "
        "gplately[paleobathymetry]). Uses the processes -j/--n-jobs allows, in chunks of "
        "times sized to --max-memory-gb.",
    )
    cmd.add_argument(
        "--static-polygons",
        metavar="static_polygon_filename",
        default=None,
        dest="static_polygons",
        help="static polygons, for --pybacktrack (pyBacktrack uses these to assign plate IDs); "
        "required unless -m/--model's plate model provides a StaticPolygons layer",
    )
    cmd.add_argument(
        "--present-day-age-grid",
        metavar="present_day_age_grid_filename",
        default=None,
        dest="present_day_age_grid",
        help="the seafloor-age grid at 0 Ma, for --pybacktrack (regardless of -e/-s, since "
        "pyBacktrack backtracks from the present day); default: fetched automatically "
        "when -m/--model is used",
    )
    cmd.set_defaults(func=_run_paleobathymetry)

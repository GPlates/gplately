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
import inspect
import logging

from plate_model_manager import PlateModelManager

from ..grids.passive_margins import buffer_and_gap_ramp, generate_passive_margins
from .sediment_thickness import _add_parallel_arguments, _time_range

_logger = logging.getLogger("gplately")


# The --ramp-* options: flag, destination (and buffer_and_gap_ramp() parameter), help, default.
_RAMP_OPTIONS = [
    (
        "--ramp-pre-pangea-time",
        "pre_pangea_time",
        "the time (Ma) before which the pre-Pangea distance applies",
        inspect.signature(buffer_and_gap_ramp).parameters["pre_pangea_time"].default,
    ),
    (
        "--ramp-post-pangea-time",
        "post_pangea_time",
        "the time (Ma) after which the post-Pangea distance applies",
        inspect.signature(buffer_and_gap_ramp).parameters["post_pangea_time"].default,
    ),
    (
        "--ramp-pre-pangea-degrees",
        "pre_pangea_distance_degrees",
        "the buffer/gap distance (degrees) before Pangea",
        inspect.signature(buffer_and_gap_ramp)
        .parameters["pre_pangea_distance_degrees"]
        .default,
    ),
    (
        "--ramp-post-pangea-degrees",
        "post_pangea_distance_degrees",
        "the buffer/gap distance (degrees) after Pangea",
        inspect.signature(buffer_and_gap_ramp)
        .parameters["post_pangea_distance_degrees"]
        .default,
    ),
    (
        "--ramp-small-continent-area-km2",
        "small_continent_area_threshold_square_kms",
        "the area (km^2) below which a continent's distance is reduced in proportion",
        inspect.signature(buffer_and_gap_ramp)
        .parameters["small_continent_area_threshold_square_kms"]
        .default,
    ),
]


def _buffer_and_gap(args):
    """The buffer/gap distance --buffer-and-gap-km or --buffer-and-gap-ramp asks for."""
    ramp_values = {
        dest: getattr(args, dest)
        for _, dest, _, _ in _RAMP_OPTIONS
        if getattr(args, dest) is not None
    }
    if not args.buffer_and_gap_ramp:
        if ramp_values:
            raise ValueError(
                "The --ramp-* options need --buffer-and-gap-ramp: "
                + ", ".join(
                    flag for flag, dest, _, _ in _RAMP_OPTIONS if dest in ramp_values
                )
            )
        return args.buffer_and_gap_km
    try:
        return buffer_and_gap_ramp(**ramp_values)
    except ValueError as error:
        # In the terms of the command line.
        message = str(error)
        for flag, dest, _, _ in _RAMP_OPTIONS:
            message = message.replace(dest, flag)
        raise ValueError(message) from None


def _resolve_continent_files(args, plate_model):
    """--continents, or the plate model's continental polygons (and Cratons)."""
    continent_files = args.continent_filenames or (
        plate_model.get_layer("ContinentalPolygons", return_none_if_not_exist=True)
        if plate_model
        else None
    )
    if (
        not args.continent_filenames
        and continent_files
        and "Cratons" in plate_model.get_avail_layers()
    ):
        # Cratons are stored as a separate layer for some models, so merge them into the
        # model's continental polygons -- but not into continents given with --continents,
        # which are the user's whole choice. This matches gplately agegrid's own
        # continent-file resolution (commands/seafloor_grids.py).
        continent_files = continent_files + plate_model.get_layer("Cratons")
    if not continent_files:
        raise Exception(
            "No continental polygon files found: use -m/--model, or --continents."
        )
    _logger.info(f"Using continent files: {continent_files}")
    return continent_files


# The contouring options: flag(s), destination, generate_passive_margins() parameter, type,
# default, help.
_CONTOURING_OPTIONS = [
    (
        ("-r", "--point-spacing"),
        "point_spacing",
        "point_spacing_degrees",
        float,
        0.25,
        "grid spacing (degrees) used to contour/aggregate continental polygons",
    ),
    (
        ("--area-threshold-km2",),
        "area_threshold_km2",
        "area_threshold_square_kms",
        float,
        0.0,
        "exclude contoured continents smaller than this (km^2)",
    ),
    (
        ("--exclusion-area-threshold-km2",),
        "exclusion_area_threshold_km2",
        "exclusion_area_threshold_square_kms",
        float,
        800000.0,
        "drop enclosed interior gaps (e.g. lakes) smaller than this (km^2)",
    ),
    (
        ("--max-distance-active-margin-km",),
        "max_distance_active_margin_km",
        "max_distance_of_subduction_from_active_margin_kms",
        float,
        500.0,
        "a contour segment within this distance (km) of a subduction zone is an active "
        "margin",
    ),
]


def _add_contouring_arguments(cmd, point_spacing_flags=None, condition=None):
    """The contouring options, as 'gplately generate-passive-margins' has them.

    `point_spacing_flags` replaces ``-r/--point-spacing`` (for a command where they are
    taken). With a `condition` (the flag they need, such as ``--contour-continents``), the
    options default to None, so that `_contouring_options_given` can tell which were given.
    """
    prefix = f"with {condition}, " if condition else ""
    for flags, dest, _, value_type, default, help_text in _CONTOURING_OPTIONS:
        if dest == "point_spacing" and point_spacing_flags:
            flags = point_spacing_flags
        cmd.add_argument(
            *flags,
            metavar=dest,
            type=value_type,
            default=None if condition else default,
            dest=dest,
            help=f"{prefix}{help_text}; default: {default:g}",
        )
    buffer_and_gap = cmd.add_mutually_exclusive_group()
    buffer_and_gap.add_argument(
        "--buffer-and-gap-km",
        metavar="buffer_and_gap_km",
        type=float,
        default=None if condition else 0.0,
        dest="buffer_and_gap_km",
        help=f"{prefix}expand continents ocean-ward by this distance (km) before "
        "contouring; default: 0",
    )
    buffer_and_gap.add_argument(
        "--buffer-and-gap-ramp",
        action="store_true",
        dest="buffer_and_gap_ramp",
        help=f"{prefix}instead, a buffer/gap distance that ramps down through Pangea's "
        "assembly, for deep-time runs (simple_paleobathymetry's buffer_and_gap_mode: "
        "ramp): see the --ramp-* options for its values",
    )
    for flag, dest, help_text, default in _RAMP_OPTIONS:
        cmd.add_argument(
            flag,
            # Its units.
            metavar=(
                flag.rsplit("-", 1)[-1] if flag.endswith(("degrees", "km2")) else "ma"
            ),
            type=float,
            default=None,
            dest=dest,
            help=f"with --buffer-and-gap-ramp, {help_text}; default: {default:g}",
        )


def _contouring_kwargs(args):
    """generate_passive_margins()'s arguments from the contouring options (those given)."""
    kwargs = {
        parameter: getattr(args, dest)
        for _, dest, parameter, _, _, _ in _CONTOURING_OPTIONS
        if getattr(args, dest) is not None
    }
    buffer_and_gap_distance_kms = _buffer_and_gap(args)
    if buffer_and_gap_distance_kms is not None:
        kwargs["buffer_and_gap_distance_kms"] = buffer_and_gap_distance_kms
    return kwargs


def _contouring_options_given(args, point_spacing_flag):
    """The contouring options given (for a command where they need another flag)."""
    given = [
        point_spacing_flag if dest == "point_spacing" else flags[-1]
        for flags, dest, _, _, _, _ in _CONTOURING_OPTIONS
        if getattr(args, dest) is not None
    ]
    if args.buffer_and_gap_km is not None:
        given.append("--buffer-and-gap-km")
    if args.buffer_and_gap_ramp:
        given.append("--buffer-and-gap-ramp")
    given.extend(
        flag for flag, dest, _, _ in _RAMP_OPTIONS if getattr(args, dest) is not None
    )
    return given


def _run_generate_passive_margins(args):
    times = _time_range(args.min_time, args.max_time, args.time_step)
    # Checked before anything is loaded.
    contouring_kwargs = _contouring_kwargs(args)

    plate_model = None
    if args.model_name:
        plate_model = PlateModelManager().get_model(
            args.model_name, data_dir=args.plate_model_repo
        )
        if not plate_model:
            raise Exception(
                f"Unable to create PlateModel object for model {args.model_name}."
            )

    rotation_files = args.rotation_filenames or (
        plate_model.get_rotation_model() if plate_model else None
    )
    topology_files = args.topology_filenames or (
        plate_model.get_layer("Topologies", return_none_if_not_exist=True)
        if plate_model
        else None
    )
    continent_files = _resolve_continent_files(args, plate_model)
    if not rotation_files or not topology_files:
        raise Exception(
            "No rotation/topology files found: use -m/--model, or --rotations/--topologies."
        )

    _logger.info(f"Using rotation files: {rotation_files}")
    _logger.info(f"Using topology files: {topology_files}")

    generate_passive_margins(
        rotation_model=rotation_files,
        continent_features=continent_files,
        topological_features=topology_files,
        times=times,
        anchor_plate_id=args.anchor_plate_id or 0,
        time_step=args.time_step,
        output_directory=args.output_dir,
        decimal_places_in_time=args.decimal_places_in_time,
        nprocs=args.nprocs,
        max_memory_usage_in_gb=args.max_memory_usage_in_gb,
        **contouring_kwargs,
    )
    _logger.info(
        f"Passive margins, continent contours and subduction zones written to "
        f"{args.output_dir}"
    )


def add_parser(parser):
    """add command line argument parser for 'generate-passive-margins'"""

    cmd = parser.add_parser(
        "generate-passive-margins",
        aliases=("gpm",),
        help="Dynamically contour continents through time and split each contour into "
        "passive margins.",
        add_help=True,
        description=(
            "For each time, contour continental polygons into continents (gplately's "
            "ContinentContouring engine), then split each contour into passive-margin "
            "segments by removing the parts close to a subduction zone. A port of "
            "EarthByte's simple_paleobathymetry generate_continent_contours.py (its "
            "defaults differ from continent-contouring's create_passive_margins.py).\n\n"
            "Example usage:\n"
            "    gplately gpm output_dir -m muller2025 -e 0 -s 100\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    cmd.set_defaults(func=_run_generate_passive_margins)
    _add_parallel_arguments(cmd)
    cmd.add_argument(
        metavar="output_dir",
        help="(required) output directory",
        dest="output_dir",
    )
    cmd.add_argument(
        "-m",
        "--model",
        metavar="model_name",
        dest="model_name",
        default=None,
        help="reconstruction model name (fetched via the Plate Model Manager); "
        "supplies rotations/topologies/continental polygons unless overridden below",
    )
    cmd.add_argument(
        "-f",
        "--plate-model-repo",
        metavar="plate_model_repo",
        dest="plate_model_repo",
        default="plate-model-repo",
        help="local cache directory for -m/--model",
    )
    cmd.add_argument(
        "--rotations",
        metavar="rotation_filenames",
        nargs="+",
        dest="rotation_filenames",
        default=[],
        help="alternative to -m/--model",
    )
    cmd.add_argument(
        "--topologies",
        metavar="topology_filenames",
        nargs="+",
        dest="topology_filenames",
        default=[],
        help="alternative to -m/--model",
    )
    cmd.add_argument(
        "--continents",
        metavar="continent_filenames",
        nargs="+",
        dest="continent_filenames",
        default=[],
        help="continental polygon (or craton) file(s) to contour; alternative to -m/--model",
    )
    cmd.add_argument(
        "-e",
        "--min-time",
        metavar="min_time",
        type=float,
        default=0,
        dest="min_time",
        help="minimum time (Ma); default: 0",
    )
    cmd.add_argument(
        "-s",
        "--max-time",
        metavar="max_time",
        type=float,
        default=100,
        dest="max_time",
        help="maximum time (Ma); default: 100",
    )
    cmd.add_argument(
        "--time-step",
        metavar="time_step",
        type=float,
        default=1,
        dest="time_step",
        help="time increment (Myr); default: 1",
    )
    cmd.add_argument(
        "--decimal-places-in-time",
        metavar="decimal_places_in_time",
        type=int,
        default=None,
        dest="decimal_places_in_time",
        help="decimal places of the reconstruction time in output filenames; default: 0, "
        "which reproduces the original workflow's names. Raise it when using a fractional "
        "time step, otherwise consecutive times share a filename and only the last is kept",
    )
    _add_contouring_arguments(cmd)
    cmd.add_argument(
        "-a",
        "--anchor-plate-id",
        metavar="anchor_plate_id",
        type=int,
        default=None,
        dest="anchor_plate_id",
        help="anchor plate ID; default: 0",
    )

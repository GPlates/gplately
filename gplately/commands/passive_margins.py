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

from plate_model_manager import PlateModelManager

from ..grids.passive_margins import generate_passive_margins
from ._contouring_args import (
    _add_contouring_arguments,
    _contouring_kwargs,
    _resolve_continent_files,
)
from .sediment_thickness import _add_parallel_arguments, _time_range

_logger = logging.getLogger("gplately")


def _plate_model(args):
    """-m/--model's plate model, or None."""
    if not args.model_name:
        return None
    plate_model = PlateModelManager().get_model(
        args.model_name, data_dir=args.plate_model_repo
    )
    if not plate_model:
        raise Exception(
            f"Unable to create PlateModel object for model {args.model_name}."
        )
    return plate_model


def _run_generate_passive_margins(args):
    times = _time_range(args.min_time, args.max_time, args.time_step)
    # Checked before anything is loaded.
    contouring_kwargs = _contouring_kwargs(args)

    plate_model = _plate_model(args)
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
    _add_contouring_command_arguments(cmd, passive_margins=True)


def _add_contouring_command_arguments(cmd, *, passive_margins):
    """The arguments of a command that contours continents through time:
    'generate-passive-margins', or without the topologies and the option for finding passive
    margins, 'generate-continent-contours'."""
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
        + (
            "supplies rotations/topologies/continental polygons"
            if passive_margins
            else "supplies rotations/continental polygons"
        )
        + " unless overridden below",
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
    if passive_margins:
        cmd.add_argument(
            "--topologies",
            metavar="topology_filenames",
            nargs="+",
            dest="topology_filenames",
            default=[],
            help="alternative to -m/--model",
        )
    cmd.add_argument(
        "--continents-to-contour",
        metavar="continents_to_contour_filenames",
        nargs="+",
        dest="continents_to_contour_filenames",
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
    _add_contouring_arguments(
        cmd.add_argument_group("continent contouring"),
        # -r for short, as before. (The other commands' -r is --grid-spacing.)
        point_spacing_flags=("-r", "--contour-point-spacing"),
        passive_margins=passive_margins,
    )
    cmd.add_argument(
        "-a",
        "--anchor-plate-id",
        metavar="anchor_plate_id",
        type=int,
        default=None,
        dest="anchor_plate_id",
        help="anchor plate ID; default: 0",
    )

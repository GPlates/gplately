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

from ..grids.passive_margins import generate_passive_margins
from ._contouring_args import (
    _add_contouring_command_arguments,
    _add_passive_margin_arguments,
    _contouring_kwargs,
    _resolve_continent_files,
)
from ._common_args import _plate_model, _time_range

_logger = logging.getLogger("gplately")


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
        continent_polygon_features=continent_files,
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
    _add_passive_margin_command_arguments(cmd)


def _add_passive_margin_command_arguments(cmd):
    """'generate-continent-contours''s arguments, and the topologies and the option for finding
    passive margins in the contours."""
    contouring = _add_contouring_command_arguments(cmd)
    cmd.add_argument(
        "--topologies",
        metavar="topology_filenames",
        nargs="+",
        dest="topology_filenames",
        default=[],
        help="alternative to -m/--model",
    )
    _add_passive_margin_arguments(contouring)

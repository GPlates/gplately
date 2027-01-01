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

from ..grids.continent_contouring import _generate_continent_contours
from ._contouring_args import (
    _add_contouring_command_arguments,
    _contouring_kwargs,
    _resolve_continent_files,
)
from ._common_args import (
    _decimal_places_advice_as_the_flag,
    _plate_model,
    _time_range,
)

_logger = logging.getLogger("gplately")


def _run_generate_continent_contours(args):
    times = _time_range(args.min_time, args.max_time, args.time_step)
    # Checked before anything is loaded.
    contouring_kwargs = _contouring_kwargs(args)

    plate_model = _plate_model(args)
    rotation_files = args.rotation_filenames or (
        plate_model.get_rotation_model() if plate_model else None
    )
    continent_files = _resolve_continent_files(args, plate_model)
    if not rotation_files:
        raise Exception("No rotation files found: use -m/--model, or --rotations.")
    _logger.info(f"Using rotation files: {rotation_files}")

    # gplately.generate_continent_contours(), but each continent mask is written and let
    # go, where that keeps every one to return (6.5 MB a time at 0.1 degrees).
    with _decimal_places_advice_as_the_flag():
        _generate_continent_contours(
            rotation_model=rotation_files,
            continent_polygon_features=continent_files,
            times=times,
            contouring_options=contouring_kwargs,
            anchor_plate_id=args.anchor_plate_id or 0,
            time_step=args.time_step,
            output_directory=args.output_dir,
            decimal_places_in_time=args.decimal_places_in_time,
            nprocs=args.nprocs,
            max_memory_usage_in_gb=args.max_memory_usage_in_gb,
            keep_continent_masks=False,
        )
    _logger.info(f"Continent contours and masks written to {args.output_dir}")


def add_parser(parser):
    """add command line argument parser for 'generate-continent-contours'"""

    cmd = parser.add_parser(
        "generate-continent-contours",
        # Not "gcc", which is a letter from 'get-cli-config-example''s "gcce" (and the C
        # compiler).
        aliases=("gcont",),
        help="Dynamically contour continents through time.",
        add_help=True,
        description=(
            "For each time, contour continental polygons into continents (gplately's "
            "ContinentContouring engine), and write the contours (continent-ocean "
            "boundaries, passive and active margins alike) and a continent mask. "
            "'generate-passive-margins' also splits the contours into passive margins.\n\n"
            "Example usage:\n"
            "    gplately gcont output_dir -m muller2022 -e 0 -s 400 --time-step 10 "
            "--buffer-and-gap-ramp\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    cmd.set_defaults(func=_run_generate_continent_contours)
    _add_contouring_command_arguments(cmd)

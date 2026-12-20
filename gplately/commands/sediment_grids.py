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

from ..grids._utils import (
    DEFAULT_DISTANCE_GRID_DECIMAL_PLACES_IN_TIME,
    distance_grid_filename,
    resolve_decimal_places_in_time,
)
from ..grids.sediment_thickness import generate_sediment_thickness_grids
from ._common_args import (
    _add_age_grid_arguments,
    _decimal_places_advice_as_the_flag,
    _resolve_age_grid_filenames_and_times,
)

_logger = logging.getLogger("gplately")


def _find_distance_grids(args, age_grid_filenames_and_times, warn_of_missing=True):
    """The distance grids in --distance-grids-dir for each time, as filenames.

    Times with none are left out (with a warning): 'generate-distance-grids' writes nothing
    for an age grid it found no usable data in. None at all is an error.
    """
    # Must match the names generate_passive_margin_distance_grids() wrote, which default to
    # one decimal place of time rather than the zero used by the paleobathymetry grids.
    distance_grid_decimal_places = resolve_decimal_places_in_time(
        args.decimal_places_in_time, DEFAULT_DISTANCE_GRID_DECIMAL_PLACES_IN_TIME
    )
    distance_paths = {}
    missing = []
    for _, t in age_grid_filenames_and_times:
        distance_path = os.path.join(
            args.distance_grids_dir,
            distance_grid_filename(args.grid_spacing, t, distance_grid_decimal_places),
        )
        if os.path.isfile(distance_path):
            distance_paths[t] = distance_path
        else:
            missing.append(distance_path)

    if not distance_paths:
        raise Exception(
            f"No distance grids found in {args.distance_grids_dir!r} for times "
            f"{[t for _, t in age_grid_filenames_and_times]}. Check --distance-grids-dir, "
            "--grid-spacing and --decimal-places-in-time match the run that produced them."
        )
    if missing and warn_of_missing:
        _logger.warning(
            "Skipping %d time(s) with no distance grid: %s", len(missing), missing
        )
    return distance_paths


def _run_generate_sediment_grids(args):
    age_grid_filenames_and_times, _ = _resolve_age_grid_filenames_and_times(args)

    distance_paths = _find_distance_grids(args, age_grid_filenames_and_times)
    age_grid_filenames_and_times = [
        (filename, t)
        for filename, t in age_grid_filenames_and_times
        if t in distance_paths
    ]

    # Given filenames, the library reads one distance grid at a time (at 0.1 degrees each is
    # about 52 MB), after checking the output names.
    with _decimal_places_advice_as_the_flag():
        generate_sediment_thickness_grids(
            age_grid_filenames_and_times,
            distance_paths,
            output_directory=args.output_dir,
            decimal_places_in_time=args.decimal_places_in_time,
            return_grids=False,
        )
    _logger.info(f"Sediment thickness grids written to {args.output_dir}")


def add_parser(parser):
    """add command line argument parser for 'generate-sediment-grids'"""

    sediment_cmd = parser.add_parser(
        "generate-sediment-grids",
        aliases=("gsg",),
        help="Predict sediment-thickness grids from seafloor age and distance-to-margin grids.",
        add_help=True,
        description=(
            "Combine a seafloor-age grid with the distance-to-passive-margin grids from "
            "'generate-distance-grids' into predicted compacted sediment-thickness grids "
            "(Dutkiewicz et al., 2017).\n\n"
            "Example usage:\n"
            "    gplately gsg output_dir -m muller2025 --distance-grids-dir distances/ -e 0 -s 10\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    _add_age_grid_arguments(
        sediment_cmd,
        grid_spacing_help="spacing (degrees) of the distance grids to read, as it appears "
        "in their filenames, which is also the spacing of the output grids; default: 0.1, "
        "what 'generate-distance-grids' writes by default",
    )
    sediment_cmd.add_argument(
        "--distance-grids-dir",
        metavar="distance_grids_dir",
        required=True,
        dest="distance_grids_dir",
        help="directory of mean_distance_<spacing>d_<time>.nc grids from 'generate-distance-grids'",
    )
    sediment_cmd.set_defaults(func=_run_generate_sediment_grids)

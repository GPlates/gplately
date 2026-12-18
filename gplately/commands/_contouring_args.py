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

"""The continent-contouring options of the commands that contour continents.

'generate-continent-contours' contours them; 'generate-passive-margins' does so for their
passive margins, and 'generate-distance-grids' and 'paleobathymetry' as part of Step 2. Their
defaults are the library's. Also the arguments 'generate-continent-contours' and
'generate-passive-margins' share (`_add_contouring_command_arguments`): passive margins build on
continent contouring, so neither command imports the other's module.
"""

import inspect
import logging

from ..grids.continent_contouring import _CONTOUR_OPTIONS, buffer_and_gap_ramp
from ..grids.passive_margins import (
    _checked_contouring_options,
    generate_passive_margins,
)

from ._common_args import _add_parallel_arguments

_logger = logging.getLogger("gplately")


def _default(function, parameter):
    return inspect.signature(function).parameters[parameter].default


# The contouring options: flag(s), destination, generate_passive_margins() parameter, help.
_CONTOURING_OPTIONS = [
    (
        ("--contour-point-spacing",),
        "point_spacing",
        "point_spacing_degrees",
        "spacing (degrees) of the grid of points that contours the continental polygons",
    ),
    (
        ("--area-threshold-km2",),
        "area_threshold_km2",
        "area_threshold_square_kms",
        "exclude contoured continents smaller than this (km^2)",
    ),
    (
        ("--exclusion-area-threshold-km2",),
        "exclusion_area_threshold_km2",
        "exclusion_area_threshold_square_kms",
        "drop enclosed interior gaps (e.g. lakes) smaller than this (km^2)",
    ),
    (
        ("--max-distance-active-margin-km",),
        "max_distance_active_margin_km",
        "max_distance_of_subduction_from_active_margin_kms",
        "a contour segment within this distance (km) of a subduction zone is an active "
        "margin",
    ),
]

# The --ramp-* options: flag, destination (and buffer_and_gap_ramp() parameter), help.
_RAMP_OPTIONS = [
    (
        "--ramp-pre-pangea-time",
        "pre_pangea_time",
        "the time (Ma) before which the pre-Pangea distance applies",
    ),
    (
        "--ramp-post-pangea-time",
        "post_pangea_time",
        "the time (Ma) after which the post-Pangea distance applies",
    ),
    (
        "--ramp-pre-pangea-degrees",
        "pre_pangea_distance_degrees",
        "the buffer/gap distance (degrees) before Pangea",
    ),
    (
        "--ramp-post-pangea-degrees",
        "post_pangea_distance_degrees",
        "the buffer/gap distance (degrees) after Pangea",
    ),
    (
        "--ramp-small-continent-area-km2",
        "small_continent_area_threshold_square_kms",
        "the area (km^2) below which a continent's distance is reduced in proportion",
    ),
]

# Each generate_passive_margins() parameter the options set, and its flag (for messages).
_FLAGS = {parameter: flags[-1] for flags, _, parameter, _ in _CONTOURING_OPTIONS} | {
    "buffer_and_gap_distance_kms": "--buffer-and-gap-km"
}


def _add_contouring_arguments(
    group, *, point_spacing_flags=None, optional=False, passive_margins=True
):
    """The contouring options, in `group` (an argument group, say).

    `point_spacing_flags` replaces ``--contour-point-spacing`` (to add a short flag). If
    `optional` (for a command that contours only when asked to), the options default to None,
    so that `_contouring_options_given` can tell which were given. Without `passive_margins`,
    the option for finding them (--max-distance-active-margin-km) is left out.
    """
    for flags, dest, parameter, help_text in _CONTOURING_OPTIONS:
        if parameter not in _CONTOUR_OPTIONS and not passive_margins:
            continue
        if dest == "point_spacing" and point_spacing_flags:
            flags = point_spacing_flags
        default = _default(generate_passive_margins, parameter)
        group.add_argument(
            *flags,
            metavar=dest,
            type=float,
            default=None if optional else default,
            dest=dest,
            help=f"{help_text}; default: {default:g}",
        )
    buffer_and_gap = group.add_mutually_exclusive_group()
    buffer_and_gap.add_argument(
        "--buffer-and-gap-km",
        metavar="buffer_and_gap_km",
        type=float,
        default=None,
        dest="buffer_and_gap_km",
        help="expand continents ocean-ward by this distance (km) before contouring; "
        "default: none",
    )
    buffer_and_gap.add_argument(
        "--buffer-and-gap-ramp",
        action="store_true",
        dest="buffer_and_gap_ramp",
        help="instead, a buffer/gap distance that ramps down through Pangea's assembly, "
        "for deep-time runs (simple_paleobathymetry's buffer_and_gap_mode: ramp): see the "
        "--ramp-* options for its values",
    )
    for flag, dest, help_text in _RAMP_OPTIONS:
        group.add_argument(
            flag,
            # Its units.
            metavar=(
                flag.rsplit("-", 1)[-1] if flag.endswith(("degrees", "km2")) else "ma"
            ),
            type=float,
            default=None,
            dest=dest,
            help=f"with --buffer-and-gap-ramp, {help_text}; default: "
            f"{_default(buffer_and_gap_ramp, dest):g}",
        )


def _contouring_options_given(args):
    """The flags of the contouring options given (for a command that needs another flag to
    contour)."""
    given = [
        flags[-1]
        for flags, dest, _, _ in _CONTOURING_OPTIONS
        if getattr(args, dest, None) is not None
    ]
    if args.buffer_and_gap_km is not None:
        given.append("--buffer-and-gap-km")
    if args.buffer_and_gap_ramp:
        given.append("--buffer-and-gap-ramp")
    given.extend(
        flag for flag, dest, _ in _RAMP_OPTIONS if getattr(args, dest) is not None
    )
    return given


def _contouring_kwargs(args):
    """generate_passive_margins()'s arguments from the contouring options (those given),
    checked, so that a bad value is reported before anything is fetched."""
    kwargs = {
        parameter: getattr(args, dest)
        # (A command without passive margins has no option for them.)
        for _, dest, parameter, _ in _CONTOURING_OPTIONS
        if getattr(args, dest, None) is not None
    }
    try:
        buffer_and_gap_distance_kms = _buffer_and_gap(args)
        if buffer_and_gap_distance_kms is not None:
            kwargs["buffer_and_gap_distance_kms"] = buffer_and_gap_distance_kms
        _checked_contouring_options(kwargs)
    except (TypeError, ValueError) as error:
        # In the terms of the command line. (Longest first: some names end with others.)
        message = str(error)
        for name, flag in sorted(
            [*((dest, flag) for flag, dest, _ in _RAMP_OPTIONS), *_FLAGS.items()],
            key=lambda name_and_flag: -len(name_and_flag[0]),
        ):
            message = message.replace(name, flag)
        raise type(error)(message) from None
    return kwargs


def _buffer_and_gap(args):
    """The buffer/gap distance --buffer-and-gap-km or --buffer-and-gap-ramp asks for."""
    ramp_values = {
        dest: getattr(args, dest)
        for _, dest, _ in _RAMP_OPTIONS
        if getattr(args, dest) is not None
    }
    if not args.buffer_and_gap_ramp:
        if ramp_values:
            raise ValueError(
                "The --ramp-* options need --buffer-and-gap-ramp: "
                + ", ".join(
                    flag for flag, dest, _ in _RAMP_OPTIONS if dest in ramp_values
                )
            )
        return args.buffer_and_gap_km
    return buffer_and_gap_ramp(**ramp_values)


def _resolve_continent_files(args, plate_model):
    """--continents-to-contour, or the plate model's continental polygons (and Cratons)."""
    continent_files = args.continents_to_contour_filenames or (
        plate_model.get_layer("ContinentalPolygons", return_none_if_not_exist=True)
        if plate_model
        else None
    )
    if (
        not args.continents_to_contour_filenames
        and continent_files
        and "Cratons" in plate_model.get_avail_layers()
    ):
        # Cratons are stored as a separate layer for some models, so merge them into the
        # model's continental polygons -- but not into continents given with
        # --continents-to-contour, which are the user's whole choice. This matches gplately
        # agegrid's own continent-file resolution (commands/seafloor_grids.py).
        continent_files = continent_files + plate_model.get_layer("Cratons")
    if not continent_files:
        raise Exception(
            "No continental polygon files found: use -m/--model, or "
            "--continents-to-contour."
        )
    _logger.info(f"Using continent files: {continent_files}")
    return continent_files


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

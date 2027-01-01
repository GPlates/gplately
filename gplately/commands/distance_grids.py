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
import math

from ..grids.distance_grids import generate_passive_margin_distance_grids
from ._contouring_args import (
    _add_contouring_arguments,
    _add_passive_margin_arguments,
    _contouring_kwargs,
    _contouring_options_given,
    _resolve_continent_files,
)
from ._common_args import (
    _add_age_grid_arguments,
    _add_parallel_arguments,
    _decimal_places_advice_as_the_flag,
    _grid_spacing,
    _positive_int,
    _resolve_age_grid_filenames_and_times,
)

_logger = logging.getLogger("gplately")


def _clamp_distance_km(value):
    """argparse type for --clamp-distance-km: a positive distance, or 'none' (None) for no
    clamp. Not 0, which would clamp every distance to 0."""
    if value.strip().lower() in ("none", "inf", "infinity"):
        return None
    try:
        number = float(value)
    except ValueError:
        raise argparse.ArgumentTypeError(
            f"must be a positive number, or 'none' for no clamp, not {value!r}"
        )
    if math.isinf(number) and number > 0:
        return None
    if not (math.isfinite(number) and number > 0):
        raise argparse.ArgumentTypeError(
            f"must be positive, not {value!r}: use 'none' for no clamp"
        )
    return number


def _resolve_rotation_topology_proximity_files(args, plate_model, contouring=False):
    rotation_files = args.rotation_filenames or (
        plate_model.get_rotation_model() if plate_model else None
    )
    topology_files = args.topology_filenames or (
        plate_model.get_layer("Topologies", return_none_if_not_exist=True)
        if plate_model
        else None
    )
    # Deliberately not falling back to plate_model.get_layer("COBs") (simple_paleobathymetry
    # refuses to in three separate places). A COBs layer traces the whole
    # continent-ocean boundary, active margins included, where this workflow wants passive
    # margins only -- so ocean points beside a subduction zone come out close to a "margin".
    # What the layer contains also varies by model: muller2019's is line segments, while
    # merdith2021's and the COB Terranes sets are largely polygons, which are worse again.
    # Without --proximity-features, the library uses the passive-margin line segments the
    # original ships (and says so).
    proximity_files = args.proximity_filenames or None
    if not rotation_files or not topology_files:
        raise Exception(
            "No rotation/topology files found: use -m/--model, or --rotations/--topologies."
        )

    _logger.info(f"Using rotation files: {rotation_files}")
    _logger.info(f"Using topology files: {topology_files}")
    if proximity_files:
        _logger.info(f"Using proximity feature files: {proximity_files}")
    elif (
        not contouring
        and getattr(args, "model_name", None)
        and args.model_name.lower().startswith(
            _MODELS_THE_DEFAULT_PROXIMITY_FEATURES_DO_NOT_SUIT
        )
    ):
        _logger.warning(
            f"The default proximity features, present-day passive margins made compatible "
            f"with Zahirovic et al. (2022), do not suit {args.model_name}, whose "
            "continent-ocean boundaries differ substantially: give --proximity-features "
            "that match it."
        )
    return rotation_files, topology_files, proximity_files


# Plate model families whose continent-ocean boundaries differ substantially from the
# default proximity features'.
_MODELS_THE_DEFAULT_PROXIMITY_FEATURES_DO_NOT_SUIT = ("clennett", "alfonso")


def _max_reconstruction_time(args, plate_model):
    """--max-reconstruction-time, or with -m/--model the plate model's oldest time.

    Some models resolve topologies past their stated oldest time that are not meant to be
    used.
    """
    if (
        args.max_reconstruction_time is not None
        or plate_model is None
        # Not the model's topologies, so not the model's oldest time.
        or args.topology_filenames
    ):
        return args.max_reconstruction_time
    oldest_time = float(plate_model.get_big_time())
    _logger.info(
        f"Reconstructing ocean points no further back than {oldest_time:g} Ma, the plate "
        "model's oldest time (--max-reconstruction-time to change it)"
    )
    return oldest_time


def _step_2_contouring_kwargs(args):
    """With --contour-continents or --continents-to-contour, Step 2's `contouring_kwargs`, from
    the contouring options; otherwise None.

    Checked before anything is fetched: the options need contouring, their values must be
    valid, and the options contouring replaces must not be given.
    """
    if not (args.contour_continents or args.continents_to_contour_filenames):
        given = _contouring_options_given(args)
        if given:
            raise Exception(
                f"{', '.join(given)} {'needs' if len(given) == 1 else 'need'} "
                "--contour-continents (or --continents-to-contour)."
            )
        return None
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
            f"{', '.join(replaced)} cannot be given when contouring continents: the "
            "contoured passive margins and continents take their place."
        )
    return _contouring_kwargs(args)


def _resolve_distance_grid_kwargs(args, plate_model, contouring_kwargs=None):
    """Resolve the continent-obstacle-routing (and contouring) kwargs shared by
    'generate-distance-grids' and 'paleobathymetry'. Returns a dict suitable for
    **-splatting into generate_passive_margin_distance_grids() (or gplately.generate_paleobathymetry_grids()) --
    empty if neither obstacle routing nor contouring was requested. `contouring_kwargs` is
    what `_step_2_contouring_kwargs` returned.
    """
    if contouring_kwargs is not None:
        # The contoured continents are the obstacles (not the plate model's coastlines).
        return dict(
            continent_polygon_features=_resolve_continent_files(args, plate_model),
            contouring_kwargs=contouring_kwargs,
            contours_as_obstacles=args.route_around_continents is not False,
            shortest_path_grid_subdivision_depth=args.shortest_path_grid_depth,
        )
    if args.continent_obstacle_filenames and args.route_around_continents is False:
        raise Exception(
            "--continent-obstacles and --no-route-around-continents contradict each other: "
            "the files would be ignored. Drop one."
        )
    if args.route_around_continents is False:
        return {}

    continent_obstacle_files = args.continent_obstacle_filenames
    if not continent_obstacle_files and plate_model:
        try:
            continent_obstacle_files = plate_model.get_layer(
                "Coastlines", return_none_if_not_exist=True
            )
        except Exception as exc:
            # This is reached on every -m/--model run now that routing is on by default, and
            # obtaining the layer can go to the network. A failure here should not take down
            # a run that would otherwise have worked -- unless routing was asked for.
            if args.route_around_continents is True:
                raise
            _logger.warning(
                "Could not obtain the plate model's Coastlines layer (%s). Falling back to "
                "straight-line great-circle distances; pass --continent-obstacles to route "
                "around continents, or --no-route-around-continents to silence this.",
                exc,
            )
            return {}

    if not continent_obstacle_files:
        # Only reachable without --continent-obstacles: files given are always used.
        if args.route_around_continents is True:
            raise Exception(
                "--route-around-continents requires continent/coastline files: use "
                "--continent-obstacles, or -m/--model's plate model must provide a "
                "Coastlines layer."
            )
        # Routing is on by default, but a plate model without coastlines cannot do it. Fall
        # back rather than refusing to run at all, and say so -- the distances will differ.
        _logger.warning(
            "Routing around continents is on by default, but no continent/coastline files "
            "are available (no --continent-obstacles, and "
            + (
                "-m/--model's plate model has no Coastlines layer"
                if plate_model
                else "no -m/--model to take a Coastlines layer from"
            )
            + "). Falling back to straight-line great-circle distances, which will differ "
            "from routed ones. Pass --no-route-around-continents to "
            "silence this."
        )
        return {}
    _logger.info(f"Using continent obstacle files: {continent_obstacle_files}")

    return dict(
        continent_obstacle_features=continent_obstacle_files,
        shortest_path_grid_subdivision_depth=args.shortest_path_grid_depth,
    )


def _run_generate_distance_grids(args):
    # Checked before anything is fetched.
    contouring_kwargs = _step_2_contouring_kwargs(args)
    age_grid_filenames_and_times, plate_model = _resolve_age_grid_filenames_and_times(
        args
    )
    rotation_files, topology_files, proximity_files = (
        _resolve_rotation_topology_proximity_files(
            args, plate_model, contouring=contouring_kwargs is not None
        )
    )
    distance_grid_kwargs = _resolve_distance_grid_kwargs(
        args, plate_model, contouring_kwargs
    )

    max_reconstruction_time = _max_reconstruction_time(args, plate_model)
    with _decimal_places_advice_as_the_flag():
        generate_passive_margin_distance_grids(
            rotation_model=rotation_files,
            proximity_features=proximity_files,
            topological_features=topology_files,
            age_grid_filenames_and_times=age_grid_filenames_and_times,
            grid_spacing=args.grid_spacing,
            internal_grid_spacing=args.internal_grid_spacing,
            time_increment=args.time_increment,
            max_reconstruction_time=max_reconstruction_time,
            anchor_plate_id=args.anchor_plate_id or 0,
            clamp_distance_km=args.clamp_distance_km,
            proximity_feature_types=args.proximity_feature_types,
            output_directory=args.output_dir,
            decimal_places_in_time=args.decimal_places_in_time,
            # Written, so not kept: at 0.1 degrees each grid is about 52 MB.
            return_grids=False,
            nprocs=args.nprocs,
            max_memory_usage_in_gb=args.max_memory_usage_in_gb,
            **distance_grid_kwargs,
        )
    _logger.info(f"Distance grids written to {args.output_dir}")


def _add_distance_arguments(cmd):
    _add_parallel_arguments(cmd)
    cmd.add_argument(
        "--internal-grid-spacing",
        metavar="internal_grid_spacing",
        type=_grid_spacing,
        default=0.5,
        dest="internal_grid_spacing",
        help="spacing (degrees) that distances are computed at, before being filtered up to "
        "--grid-spacing (much faster); it must divide 180 degrees into a "
        "whole number of intervals; default: 0.5. A spacing no coarser "
        "than --grid-spacing computes distances directly at --grid-spacing, without the "
        "filter, which is much slower at fine spacings",
    )
    cmd.add_argument(
        "--time-increment",
        metavar="time_increment",
        type=float,
        default=1,
        dest="time_increment",
        help="increment (Myr) used to step the backward reconstruction and sample distance "
        "along each ocean point's lifetime; default: 1. This is "
        "independent of --time-step: coarser output does not mean coarser sampling",
    )
    cmd.add_argument(
        "--proximity-features",
        metavar="proximity_filenames",
        nargs="+",
        dest="proximity_filenames",
        default=[],
        help="passive-margin continent-ocean-boundary line-segment file(s); default: the "
        "present-day ones GPlately ships (Muller et al. 2016, made compatible "
        "with Zahirovic et al. 2022), which suit most EarthByte Mesozoic-Cenozoic plate "
        "models up to 2022. Not taken from -m/--model's plate model, whose COBs layer "
        "traces the whole continent-ocean boundary including active margins. Use "
        "'gplately generate-passive-margins' to produce passive margins: each is valid for "
        "its own time step, so make them at every --time-increment back to the oldest time "
        "ocean points are reconstructed to, which is far past --max-time (a time step with "
        "none is warned of). --contour-continents does that as part of this run",
    )
    cmd.add_argument(
        "--proximity-feature-types",
        metavar="feature_type",
        nargs="+",
        dest="proximity_feature_types",
        default=None,
        help="use only the proximity features of these types, e.g. "
        "gpml:PassiveContinentalBoundary (for a file that also has isochrons, say); "
        "default: all of them",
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
        "--max-reconstruction-time",
        metavar="max_reconstruction_time",
        type=float,
        default=None,
        dest="max_reconstruction_time",
        help="do not reconstruct ocean points older than this (Ma); default: with "
        "-m/--model, the plate model's oldest time, otherwise unlimited (either way, no "
        "further back than its topologies resolve)",
    )
    cmd.add_argument(
        "--clamp-distance-km",
        metavar="clamp_distance_km",
        type=_clamp_distance_km,
        default=3000.0,
        dest="clamp_distance_km",
        help="clamp mean distances above this (km), in the distance grids; default: 3000, "
        "or 'none' for no clamp. (Sediment thickness is predicted for distances up to "
        "3000 km whatever this is.)",
    )
    cmd.add_argument(
        "--route-around-continents",
        action=argparse.BooleanOptionalAction,
        # None means "not specified": on, but willing to fall back if the plate model has no
        # coastlines. An explicit --route-around-continents is not willing to fall back.
        default=None,
        dest="route_around_continents",
        help="route distances around continents instead of a great-circle straight line; on "
        "by default. Continent files come from "
        "--continent-obstacles, or from -m/--model's Coastlines layer. Pass "
        "--no-route-around-continents for straight-line distances",
    )
    cmd.add_argument(
        "--continent-obstacles",
        metavar="continent_obstacle_filenames",
        nargs="+",
        dest="continent_obstacle_filenames",
        default=[],
        help="continent/coastline file(s) to route around; default: -m/--model's "
        "Coastlines layer. Routing is on by default, so this chooses where the files come "
        "from rather than switching anything on. It cannot be combined with "
        "--no-route-around-continents, nor with contouring, which routes around the "
        "contoured continents",
    )
    cmd.add_argument(
        "--shortest-path-grid-depth",
        metavar="shortest_path_grid_subdivision_depth",
        type=_positive_int,
        default=6,
        dest="shortest_path_grid_depth",
        help="subdivision depth of the grid used for continent-obstacle routing "
        "(spacing = 90/2^depth degrees), at least 1; default: 6. Deeper grids take more "
        "memory and time: about 90 MB per process at 6, 730 MB at 8 and 2.9 GB at 9",
    )

    contouring = cmd.add_argument_group(
        "continent contouring",
        "Contour continental polygons through time, as 'generate-passive-margins' does, and "
        "measure Step 2's distances to the passive margins found (instead of "
        "--proximity-features), routing around the contoured continents (instead of "
        "--continent-obstacles) unless --no-route-around-continents: needed for deep time, "
        "beyond about 250 Ma. The continents are contoured at every --time-increment, back "
        "as far as Step 2 reconstructs, and written to output_dir/ContinentContours. The "
        "options below need --contour-continents or --continents-to-contour.",
    )
    contouring.add_argument(
        "--contour-continents",
        action="store_true",
        dest="contour_continents",
        help="contour -m/--model's continental polygons (and cratons)",
    )
    contouring.add_argument(
        "--continents-to-contour",
        metavar="continents_to_contour_filenames",
        nargs="+",
        dest="continents_to_contour_filenames",
        default=[],
        help="contour these continental polygon (or craton) file(s) instead (no need for "
        "--contour-continents as well)",
    )
    _add_contouring_arguments(contouring, optional=True)
    _add_passive_margin_arguments(contouring, optional=True)


def add_parser(parser):
    """add command line argument parser for 'generate-distance-grids'"""

    distance_cmd = parser.add_parser(
        "generate-distance-grids",
        aliases=("gdg",),
        help="Generate distance-to-passive-margin grids (for predicting sediment thickness).",
        add_help=True,
        description=(
            "For each ocean point in a seafloor-age grid, reconstruct it backward through "
            "time and compute its lifetime-mean distance to the nearest passive-margin "
            "continent-ocean-boundary line segment, or (--contour-continents) to the "
            "nearest passive margin of continents contoured through time.\n\n"
            "Example usage:\n"
            "    gplately gdg output_dir -m muller2025 --proximity-features cobs.gpml -e 0 -s 10\n"
            "    gplately gdg output_dir -m muller2022 -e 300 -s 400 --time-step 10 "
            "--contour-continents\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    _add_age_grid_arguments(distance_cmd)
    _add_distance_arguments(distance_cmd)
    distance_cmd.set_defaults(func=_run_generate_distance_grids)

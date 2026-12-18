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
import os

from plate_model_manager import PlateModelManager

from ..grids._utils import (
    DEFAULT_DISTANCE_GRID_DECIMAL_PLACES_IN_TIME,
    distance_grid_filename,
    resolve_decimal_places_in_time,
)
from ..grids.sediment_thickness import (
    generate_distance_grids,
    generate_sediment_thickness_grids,
)
from ._contouring_args import (
    _add_contouring_arguments,
    _contouring_kwargs,
    _contouring_options_given,
    _resolve_continent_files,
)

_logger = logging.getLogger("gplately")


def _positive_float(value):
    """argparse type for a spacing: checked as it is parsed, before anything is downloaded."""
    number = float(value)
    if not (math.isfinite(number) and number > 0):
        raise argparse.ArgumentTypeError(f"must be a positive number, not {value!r}")
    return number


def _nonzero_int(value):
    """argparse type for a number of processes: positive, or negative counting back from all."""
    try:
        number = int(value)
    except ValueError:
        raise argparse.ArgumentTypeError(f"must be a whole number, not {value!r}")
    if number == 0:
        raise argparse.ArgumentTypeError(
            "must not be 0: use a positive number, or -1 for all CPUs, -2 for all but one"
        )
    return number


def _add_parallel_arguments(cmd):
    """-j/--n-jobs, as for 'gplately agegrid', and --max-memory-gb."""
    cmd.add_argument(
        "-j",
        "--n-jobs",
        metavar="n_jobs",
        type=_nonzero_int,
        default=-2,
        dest="nprocs",
        help="number of processes: a positive number, or -1 for all CPUs, -2 for all but "
        "one, and so on; default: -2. Fewer run if there is too little work or memory (see "
        "--max-memory-gb)",
    )
    cmd.add_argument(
        "--max-memory-gb",
        metavar="max_memory_gb",
        type=_positive_float,
        default=None,
        dest="max_memory_usage_in_gb",
        help="most memory (GB) to use, across all processes; default: 75%% of the "
        "memory available to this process (the machine's, or a cgroup or SLURM "
        "allocation's, if smaller)",
    )


def _time_range(min_time, max_time, time_step):
    """min_time, max_time, time_step -> a list of times, min_time to max_time inclusive.

    Unlike ``range(int(min_time), int(max_time) + 1, int(time_step))``, this works for
    fractional (sub-Myr) values -- --min-time/--max-time/--time-step are all declared as
    floats on the CLI, so truncating them to int here would silently corrupt (or, for a
    time_step below 1, crash outright: ``range()`` rejects a step of 0) a perfectly valid
    request like ``--time-step 0.5``.
    """
    if time_step <= 0:
        raise ValueError("time_step must be positive.")
    num_steps = int(round((max_time - min_time) / time_step)) + 1
    return [min_time + i * time_step for i in range(num_steps)]


def _resolve_age_grid_filenames_and_times(args):
    times = _time_range(args.min_time, args.max_time, args.time_step)
    if args.model_name:
        plate_model = PlateModelManager().get_model(
            args.model_name, data_dir=args.plate_model_repo
        )
        if not plate_model:
            raise Exception(
                f"Unable to create PlateModel object for model {args.model_name}."
            )
        age_grid_filenames_and_times = [
            (plate_model.get_age_grid(t), float(t)) for t in times
        ]
    elif args.age_grid_template:
        age_grid_filenames_and_times = [
            (args.age_grid_template.format(time=t), float(t)) for t in times
        ]
    else:
        raise Exception(
            "No age grid source given: use -m/--model or --age-grid-template."
        )
    return age_grid_filenames_and_times, plate_model if args.model_name else None


def _resolve_rotation_topology_proximity_files(args, plate_model, contouring=False):
    rotation_files = args.rotation_filenames or (
        plate_model.get_rotation_model() if plate_model else None
    )
    topology_files = args.topology_filenames or (
        plate_model.get_layer("Topologies", return_none_if_not_exist=True)
        if plate_model
        else None
    )
    # Deliberately not falling back to plate_model.get_layer("COBs"), as the original
    # workflow refuses to in three separate places. A COBs layer traces the whole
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
# default proximity features' (as simple_paleobathymetry's config.yml says).
_MODELS_THE_DEFAULT_PROXIMITY_FEATURES_DO_NOT_SUIT = ("clennett", "alfonso")


def _max_reconstruction_time(args, plate_model):
    """--max-reconstruction-time, or with -m/--model the plate model's oldest time.

    As the original workflow does with a downloaded plate model: some models resolve
    topologies past their stated oldest time that are not meant to be used.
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


def _find_distance_grids(args, age_grid_filenames_and_times, warn_of_missing=True):
    """The distance grids in --distance-grids-dir for each time, as filenames.

    Times with none are left out (with a warning): 'generate-distance-grids' writes nothing
    for an age grid it found no usable data in. None at all is an error.
    """
    # Must match the names generate_distance_grids() wrote, which default to one decimal
    # place of time rather than the zero used by the paleobathymetry grids.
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
    **-splatting into generate_distance_grids() (or gplately.simple_paleobathymetry()) --
    empty if neither obstacle routing nor contouring was requested. `contouring_kwargs` is
    what `_step_2_contouring_kwargs` returned.
    """
    if contouring_kwargs is not None:
        # The contoured continents are the obstacles (not the plate model's coastlines).
        return dict(
            continent_features=_resolve_continent_files(args, plate_model),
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
            "are available (no --continent-obstacles, and -m/--model has no Coastlines "
            "layer). Falling back to straight-line great-circle distances, which will differ "
            "from the original workflow's output. Pass --no-route-around-continents to "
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

    generate_distance_grids(
        rotation_model=rotation_files,
        proximity_features=proximity_files,
        topological_features=topology_files,
        age_grid_filenames_and_times=age_grid_filenames_and_times,
        grid_spacing=args.grid_spacing,
        internal_grid_spacing=args.internal_grid_spacing,
        time_increment=args.time_increment,
        max_reconstruction_time=_max_reconstruction_time(args, plate_model),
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
    generate_sediment_thickness_grids(
        age_grid_filenames_and_times,
        distance_paths,
        output_directory=args.output_dir,
        decimal_places_in_time=args.decimal_places_in_time,
        return_grids=False,
    )
    _logger.info(f"Sediment thickness grids written to {args.output_dir}")


def _add_common_arguments(cmd, grid_spacing_help=None):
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
        "supplies rotations/topologies/age-grids unless overridden below",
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
        "--age-grid-template",
        metavar="age_grid_template",
        dest="age_grid_template",
        default=None,
        help="alternative to -m/--model: a filename template for local age grids, "
        "using '{time}' for the reconstruction age in Ma, e.g. 'agegrids/age_{time:.0f}Ma.nc'",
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
        help="spacing (Myr) of the times to generate output for, between --min-time and "
        "--max-time; default: 1. This selects which times get output; how finely each "
        "point's lifetime is sampled is --time-increment, which every output time must be "
        "a multiple of (so a fractional step below 1 Myr needs --time-increment set to "
        "match)",
    )
    cmd.add_argument(
        "--decimal-places-in-time",
        metavar="decimal_places_in_time",
        type=int,
        default=None,
        dest="decimal_places_in_time",
        help="decimal places of the reconstruction time in output filenames; by default 1 "
        "for the mean-distance grids and 0 for all the others, which reproduces the "
        "original workflows' names. Raise it when using a fractional time step, otherwise "
        "consecutive times share a filename and only the last is kept",
    )
    cmd.add_argument(
        "-r",
        "--grid-spacing",
        metavar="grid_spacing",
        type=_positive_float,
        default=0.1,
        dest="grid_spacing",
        help=grid_spacing_help
        or "spacing (degrees) of the output grids; default: 0.1, the original workflow's "
        "output spacing",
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


def _add_distance_arguments(cmd):
    _add_parallel_arguments(cmd)
    cmd.add_argument(
        "--internal-grid-spacing",
        metavar="internal_grid_spacing",
        type=_positive_float,
        default=0.5,
        dest="internal_grid_spacing",
        help="spacing (degrees) that distances are computed at, before being filtered up to "
        "--grid-spacing, as the original workflow does; default: 0.5. A spacing no coarser "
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
        "along each ocean point's lifetime; default: 1, as in the original workflow. This is "
        "independent of --time-step: coarser output does not mean coarser sampling",
    )
    cmd.add_argument(
        "--proximity-features",
        metavar="proximity_filenames",
        nargs="+",
        dest="proximity_filenames",
        default=[],
        help="passive-margin continent-ocean-boundary line-segment file(s); default: the "
        "present-day ones simple_paleobathymetry ships (Muller et al. 2016, made compatible "
        "with Zahirovic et al. 2022), which suit most EarthByte Mesozoic-Cenozoic plate "
        "models up to 2022. Not taken from -m/--model's plate model, whose COBs layer "
        "traces the whole continent-ocean boundary including active margins. Use "
        "'gplately generate-passive-margins' to produce passive margins",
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
        type=float,
        default=3000.0,
        dest="clamp_distance_km",
        help="clamp mean distances above this (km); default: 3000",
    )
    cmd.add_argument(
        "--route-around-continents",
        action=argparse.BooleanOptionalAction,
        # None means "not specified": on, but willing to fall back if the plate model has no
        # coastlines. An explicit --route-around-continents is not willing to fall back.
        default=None,
        dest="route_around_continents",
        help="route distances around continents instead of a great-circle straight line, as "
        "the original workflow does; on by default. Continent files come from "
        "--continent-obstacles, or from -m/--model's Coastlines layer. Pass "
        "--no-route-around-continents for straight-line distances",
    )
    cmd.add_argument(
        "--continent-obstacles",
        metavar="continent_obstacle_filenames",
        nargs="+",
        dest="continent_obstacle_filenames",
        default=[],
        help="continent/coastline file(s) to route around. Routing is on by default, so "
        "this chooses where the files come from rather than switching anything on, and it "
        "cannot be combined with --no-route-around-continents",
    )
    cmd.add_argument(
        "--shortest-path-grid-depth",
        metavar="shortest_path_grid_subdivision_depth",
        type=int,
        default=6,
        dest="shortest_path_grid_depth",
        help="subdivision depth of the grid used for continent-obstacle routing "
        "(spacing = 90/2^depth degrees); default: 6",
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


def add_parser(parser):
    """add command line argument parsers for 'generate-distance-grids' and 'generate-sediment-grids'"""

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
    _add_common_arguments(distance_cmd)
    _add_distance_arguments(distance_cmd)
    distance_cmd.set_defaults(func=_run_generate_distance_grids)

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
    _add_common_arguments(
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

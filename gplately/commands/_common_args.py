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

"""Arguments and helpers shared by the paleobathymetry workflow's commands.

'paleobathymetry', 'generate-distance-grids', 'generate-sediment-grids',
'generate-passive-margins' and 'generate-continent-contours'. Of the library, it imports only
gplately.grids._utils, the checks the workflow's modules share, so every command module can
import it.
"""

import argparse
import math

from plate_model_manager import PlateModelManager

from ..grids._utils import intervals_in_180_degrees
from ._plate_model_args import DEFAULT_MODEL_REPO


def _positive_float(value):
    """argparse type for a spacing: checked as it is parsed, before anything is downloaded."""
    number = float(value)
    if not (math.isfinite(number) and number > 0):
        raise argparse.ArgumentTypeError(f"must be a positive number, not {value!r}")
    return number


def _finite_float(value):
    """argparse type for a time: any number but infinity or NaN."""
    number = float(value)
    if not math.isfinite(number):
        raise argparse.ArgumentTypeError(f"must be a finite number, not {value!r}")
    return number


def _grid_spacing(value):
    """argparse type for a grid spacing: positive, and dividing 180 degrees."""
    number = _positive_float(value)
    try:
        intervals_in_180_degrees("the spacing", number)
    except ValueError as error:
        raise argparse.ArgumentTypeError(str(error))
    return number


def _positive_int(value):
    """argparse type for a whole number of at least 1."""
    try:
        number = int(value)
    except ValueError:
        raise argparse.ArgumentTypeError(f"must be a whole number, not {value!r}")
    if number < 1:
        raise argparse.ArgumentTypeError(f"must be at least 1, not {value!r}")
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
    """The times from min_time to max_time, time_step apart, as the original workflows'
    ``range(min_time, max_time + 1, time_step)`` gives them, but for fractional values too.

    --min-time/--max-time/--time-step are all floats on the CLI, so truncating them to int
    would silently corrupt (or, for a time_step below 1, crash outright: ``range()`` rejects
    a step of 0) a valid request like ``--time-step 0.5``. As with ``range()``, no time is
    past max_time, which is included when it falls on a step. Each time is rounded, so that
    it is 0.3 and not 0.30000000000000004, which an age-grid template's ``{time}`` would
    print as it is. Unlike ``range()``, a range with no times is refused.
    """
    if time_step <= 0:
        raise ValueError("time_step must be positive.")
    # (The tolerance keeps a max_time that falls on a step, when floating-point error puts it
    # just short: 0.3 / 0.1 is 2.9999999999999996.)
    num_steps = math.floor((max_time - min_time) / time_step + 1e-9) + 1
    # Rather than run, do nothing and say it is done.
    if num_steps < 1:
        raise ValueError(
            f"There are no times from --min-time {min_time:g} to --max-time {max_time:g}: "
            "--min-time is the youngest."
        )
    return [round(min_time + i * time_step, 9) for i in range(num_steps)]


def _resolve_age_grid_filenames_and_times(args):
    times = _time_range(args.min_time, args.max_time, args.time_step)
    plate_model = _plate_model(args)
    if plate_model:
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
    return age_grid_filenames_and_times, plate_model


def _plate_model(args):
    """-m/--model's plate model, or None."""
    if not args.model_name:
        return None
    plate_model = PlateModelManager().get_model(
        args.model_name, data_dir=args.model_repo
    )
    if not plate_model:
        raise Exception(
            f"Unable to create PlateModel object for model {args.model_name}."
        )
    return plate_model


def _add_output_and_model_arguments(cmd, *, supplies):
    """output_dir, and -m/--model (which `supplies` the inputs it names) with its cache."""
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
        f"supplies {supplies} unless overridden below",
    )
    cmd.add_argument(
        "--model-repo",
        metavar="DIR",
        dest="model_repo",
        default=DEFAULT_MODEL_REPO,
        help="folder to download plate models to (only used with -m/--model); default: "
        f"{DEFAULT_MODEL_REPO}",
    )


def _add_time_arguments(cmd, *, time_step_help, decimal_places_help):
    """-e/--min-time, -s/--max-time, --time-step and --decimal-places-in-time."""
    cmd.add_argument(
        "-e",
        "--min-time",
        metavar="min_time",
        type=_finite_float,
        default=0,
        dest="min_time",
        help="minimum time (Ma); default: 0",
    )
    cmd.add_argument(
        "-s",
        "--max-time",
        metavar="max_time",
        type=_finite_float,
        default=100,
        dest="max_time",
        help="maximum time (Ma); default: 100",
    )
    cmd.add_argument(
        "--time-step",
        metavar="time_step",
        type=_positive_float,
        default=1,
        dest="time_step",
        help=time_step_help,
    )
    cmd.add_argument(
        "--decimal-places-in-time",
        metavar="decimal_places_in_time",
        type=int,
        default=None,
        dest="decimal_places_in_time",
        help=decimal_places_help,
    )


def _add_anchor_plate_argument(cmd):
    cmd.add_argument(
        "-a",
        "--anchor-plate-id",
        metavar="anchor_plate_id",
        type=int,
        default=None,
        dest="anchor_plate_id",
        help="anchor plate ID; default: 0",
    )


def _add_age_grid_arguments(cmd, grid_spacing_help=None):
    """The arguments of a command that runs on age grids: 'paleobathymetry',
    'generate-distance-grids' and 'generate-sediment-grids'."""
    _add_output_and_model_arguments(cmd, supplies="rotations/topologies/age-grids")
    cmd.add_argument(
        "--age-grid-template",
        metavar="age_grid_template",
        dest="age_grid_template",
        default=None,
        help="alternative to -m/--model: a filename template for local age grids, "
        "using '{time}' for the reconstruction age in Ma, e.g. 'agegrids/age_{time:.0f}Ma.nc'",
    )
    _add_time_arguments(
        cmd,
        time_step_help="spacing (Myr) of the times to generate output for, between "
        "--min-time and --max-time; default: 1. This selects which times get output; how "
        "finely each point's lifetime is sampled is --time-increment, which every output "
        "time must be a multiple of (so a fractional step below 1 Myr needs "
        "--time-increment set to match)",
        decimal_places_help="decimal places of the reconstruction time in output "
        "filenames; by default 1 for the mean-distance grids and 0 for all the others, "
        "which reproduces the original workflows' names. Raise it when using a fractional "
        "time step, otherwise consecutive times share a filename and only the last is kept",
    )
    cmd.add_argument(
        "-r",
        "--grid-spacing",
        metavar="grid_spacing",
        type=_grid_spacing,
        default=0.1,
        dest="grid_spacing",
        help=grid_spacing_help
        or "spacing (degrees) of the output grids, which must divide 180 degrees into a "
        "whole number of intervals; default: 0.1, the original workflow's output spacing",
    )
    _add_anchor_plate_argument(cmd)

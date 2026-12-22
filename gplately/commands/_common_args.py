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
import contextlib
import math
import re
import string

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


@contextlib.contextmanager
def _decimal_places_advice_as_the_flag():
    """Around a call into the library: its advice to "pass decimal_places_in_time=1" (when
    two times would be written to the same file) is given as the command's flag."""
    try:
        yield
    except ValueError as error:
        message = str(error)
        as_flag = re.sub(
            r"\bdecimal_places_in_time=(\d+)", r"--decimal-places-in-time \1", message
        )
        if as_flag == message:
            raise
        raise ValueError(as_flag) from None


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
    """The times from min_time to max_time, time_step apart, as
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
    # The template first: with -m/--model too, the age grids are the template's (as
    # --rotations and --topologies take the place of the model's), and the model need not
    # have any.
    if args.age_grid_template:
        age_grid_filenames_and_times = [
            (_age_grid_from_template(args.age_grid_template, t), float(t))
            for t in times
        ]
        filenames = {}
        for filename, t in age_grid_filenames_and_times:
            if filenames.setdefault(filename, t) != t:
                raise Exception(
                    f"--age-grid-template {args.age_grid_template!r} names the same age "
                    f"grid ({filename}) for {filenames[filename]:g} Ma and {t:g} Ma: it "
                    "needs '{time}', with enough decimal places for the times (as "
                    "'{time:.1f}' has)."
                )
    elif plate_model:
        _check_model_names_age_grids_at(plate_model, args.model_name, times)
        age_grid_filenames_and_times = [
            (plate_model.get_age_grid(t), float(t)) for t in times
        ]
    else:
        raise Exception(
            "No age grid source given: use -m/--model or --age-grid-template."
        )
    return age_grid_filenames_and_times, plate_model


def _age_grid_from_template(age_grid_template, time):
    """--age-grid-template's filename for `time`.

    A whole time is given to the template as an integer, so that '{time}' is '5' (not
    '5.0') and '{time:d}' and '{time:03d}' work; '{time:.0f}' and '{time:.1f}' format an
    integer as they do a float.
    """
    if time == int(time):
        time = int(time)
    try:
        return age_grid_template.format(time=time)
    except (IndexError, KeyError):
        raise Exception(
            f"--age-grid-template {age_grid_template!r} must have '{{time}}' where the "
            "time (Ma) goes, and no other '{...}' field (double a brace that is part of "
            "the filename)."
        ) from None
    except ValueError as error:
        raise Exception(
            f"--age-grid-template {age_grid_template!r} cannot name the age grid for "
            f"{time} Ma ({error}): for times that are not whole numbers use a format such "
            "as '{time:.1f}'."
        ) from None


def _check_model_names_age_grids_at(plate_model, model_name, times):
    """Refuse times that -m/--model's age grids cannot be named for.

    A plate model's age grids are named by time with a fixed number of decimal places, often
    none ('...AgeGrid-{:.0f}.nc'), which gives 0.5 Ma the grid for 0 Ma and 1.5 Ma the one
    for 2 Ma. Only times that are not whole numbers can be misnamed; for those, the format
    is read from the model (and if it cannot be, they are refused).
    """
    fractional_times = [time for time in times if time != int(time)]
    if not fractional_times:
        return
    advice = (
        "Use whole-number times (--min-time, --max-time, --time-step), or age grids of "
        "your own for those times, with --age-grid-template."
    )
    cannot_tell = Exception(
        f"-m/--model {model_name}: cannot tell whether its age grids are named for "
        f"times that are not whole numbers ({fractional_times[0]:g} Ma), and a model's "
        f"age grids are usually at whole numbers of Myr. {advice}"
    )
    # (Not part of the Plate Model Manager's documented interface: hence the fallbacks.)
    try:
        time_dependent_rasters = plate_model.model["TimeDepRasters"]
        resolve_raster_name = plate_model._resolve_raster_name
    except (AttributeError, KeyError, TypeError):
        if getattr(plate_model, "model", None) is None:
            raise cannot_tell from None
        # A model with no time-dependent rasters at all: it says so itself, when asked for
        # an age grid.
        return
    try:
        age_grids_name = resolve_raster_name("AgeGrids", None, None)
    except Exception:
        # No age grids among them: likewise.
        return
    try:
        url_format = time_dependent_rasters[age_grids_name]
        format_specs = [
            format_spec
            for _, field_name, format_spec, _ in string.Formatter().parse(url_format)
            if field_name is not None
        ]
        named_as = [
            [float(format(time, format_spec)) for format_spec in format_specs]
            for time in fractional_times
        ]
    except Exception:
        raise cannot_tell from None
    for time, names in zip(fractional_times, named_as):
        for name in names:
            if not math.isclose(name, time, rel_tol=1e-9, abs_tol=1e-9):
                raise Exception(
                    f"-m/--model {model_name} has no age grid for {time:g} Ma: its age "
                    f"grids are named for times as {url_format.rsplit('/', 1)[-1]!r}, so "
                    f"the one for {name:g} Ma would be used instead. {advice}"
                )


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
        help="a filename template for local age grids (global ones), instead of "
        "-m/--model's (which can still supply the other files), using '{time}' for the "
        "reconstruction age in "
        "Ma, e.g. 'agegrids/age_{time}Ma.nc' (a whole time is written as '5'), or "
        "'{time:.1f}' for times that are not whole numbers",
    )
    _add_time_arguments(
        cmd,
        time_step_help="spacing (Myr) of the times to generate output for, between "
        "--min-time and --max-time; default: 1. This selects which times get output; how "
        "finely each point's lifetime is sampled is --time-increment, which every output "
        "time must be a multiple of (so a fractional step below 1 Myr needs "
        "--time-increment set to match)",
        decimal_places_help="decimal places of the reconstruction time in output "
        "filenames; by default 1 for the mean-distance grids and 0 for all the others (as "
        "the workflows these were ported from name them). Raise it when using a fractional "
        "time step: times that would share a filename are refused",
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
        "whole number of intervals; default: 0.1, the spacing of GPlately's age grids",
    )
    _add_anchor_plate_argument(cmd)

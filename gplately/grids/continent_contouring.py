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

"""Continents contoured through time, on several processes within a memory limit.

The core that its uses share: :func:`gplately.generate_passive_margins` splits the contours
into passive margins (``passive_margins.py``), and Step 2 measures distances to those
(``distance_grids.py``). It drives gplately's continent-contouring engine
(:class:`gplately.ContinentContouring`) through time, in the options' units (km and km², and
functions of time), and makes each time's contours features valid for that time step.

* :func:`generate_continent_contours` -- the contours (and continent masks) themselves.
* :func:`continent_contouring_buffer_and_gap_ramp` -- a buffer/gap distance that ramps down through Pangea's
  assembly, for deep-time runs.
"""

import inspect
import itertools
import logging
import math
import numbers
import os

import numpy as np
import pygplates

from ._grids import write_netcdf_grid
from ._utils import (
    DEFAULT_DECIMAL_PLACES_IN_TIME,
    check_times_are_distinct_in_filenames,
    format_time_in_filename,
    resolve_decimal_places_in_time,
)
from ..ptt.continent_contours import ContinentContouring

logger = logging.getLogger("gplately")

__all__ = ["generate_continent_contours", "continent_contouring_buffer_and_gap_ramp"]

# Subtracted from each feature's begin time so that a feature covering one time slice ends
# just before the next slice's feature begins. Taken from continent-contouring's
# create_passive_margins.py, which does this in three places; the ancestor this otherwise
# follows (simple_paleobathymetry's generate_continent_contours.py) has no equivalent, so
# this is adopted from the sibling rather than restored from the ancestor. Without it the
# slices share their boundary instant and every feature overlaps its neighbour there, which
# shows up in GPlates as two sets of margins drawn on top of each other at every interval
# boundary.
_VALID_TIME_EPSILON = 1e-4

# A contouring process's memory, generously: measured with Muller et al. (2019) at 0.25 degree
# spacing, a process finding passive margins peaks at about 0.6 GB -- about 0.3 GB for
# Python, gplately and the features, and 170 bytes per point of the contouring grid. Used
# only to cap how many run.
_CONTOUR_PROCESS_BYTES = int(1e9)
_CONTOUR_BYTES_PER_GRID_POINT = 250


def generate_continent_contours(
    rotation_model,
    # Everything after this point must be passed by name, as in generate_passive_margins().
    *,
    continent_polygon_features,
    times,
    point_spacing_degrees=0.25,
    area_threshold_square_kms=0.0,
    buffer_and_gap_distance_kms=None,
    polygon_buffer_and_gap_distance_kms=None,
    exclusion_area_threshold_square_kms=800000.0,
    separation_distance_threshold_radians=None,
    anchor_plate_id=0,
    time_step=1.0,
    output_directory=None,
    decimal_places_in_time=None,
    nprocs=-2,
    max_memory_usage_in_gb=None,
):
    """Dynamically contour continents through time.

    At each time, the continental polygons are reconstructed and contoured into continents
    (:class:`gplately.ContouredContinent`), whose contours are the continent-ocean boundaries
    at that time, passive and active margins alike. Each contour becomes a feature valid for
    its own time step. :func:`gplately.generate_passive_margins` does this too, and splits the
    contours into passive and active margins; this is for the contours (and masks)
    themselves, for continents of the past that no present-day outline captures, say. It
    needs no topologies.

    The thresholds below can each be a number or a function, as in EarthByte's
    ``create_passive_margins.py``, which can vary them with time (and, for the buffer/gap
    distances, by continent or polygon). They are given in km and km² (the separation
    distance in radians), and a function returns the same
    units. They are converted to radians and steradians, the units of
    :class:`gplately.ContinentContouring`, with the Earth's mean radius
    (:data:`pygplates.Earth.mean_radius_in_kms`, 6371.009 km).

    Parameters
    ----------
    rotation_model : pygplates.RotationModel, or any argument accepted by its constructor
        The rotation model.
    continent_polygon_features : any argument accepted by pygplates.FeaturesFunctionArgument
        The continental polygons (or cratons) to contour -- *not* COB line segments or
        boundaries; see :class:`gplately.ContinentContouring`.
    times : sequence of float
        Reconstruction times (Ma) to contour.
    point_spacing_degrees : float, default: 0.25
        Grid spacing (degrees) of the point grid used to contour/aggregate the continental
        polygons into continents.
    area_threshold_square_kms : float or callable, default: 0.0
        Contoured continents smaller than this are excluded. A function takes the time (Ma).
    buffer_and_gap_distance_kms : float or callable, optional
        Expand each contoured continent ocean-ward by this distance (also closing small gaps
        between nearby continents) before contouring. None, the default, is no buffer. A
        function takes the time (Ma), and optionally the contoured continent
        (:class:`gplately.ContouredContinent`), and optionally a list of the
        ``pygplates.ReconstructedFeatureGeometry`` polygons it contours (whose features give
        their plate IDs). :func:`gplately.continent_contouring_buffer_and_gap_ramp` makes
        one that ramps down through Pangea's assembly, for deep-time runs.
    polygon_buffer_and_gap_distance_kms : float or callable, optional
        Expand each continental polygon instead, by this distance, before contouring. A
        function takes the time (Ma), and optionally the polygon (a
        ``pygplates.ReconstructedFeatureGeometry``, whose feature gives its plate ID). Cannot
        be given with `buffer_and_gap_distance_kms`.
    exclusion_area_threshold_square_kms : float or callable, default: 800000.0
        Enclosed interior gaps (e.g. lakes) smaller than this are dropped (i.e. filled in as
        continental crust) rather than left as holes in the contour. A function takes the time
        (Ma).
    separation_distance_threshold_radians : float or callable, optional
        Continental polygons closer than this are merged into the same continent. A function
        takes the time (Ma). Defaults to :class:`gplately.ContinentContouring`'s default,
        1e-4 radians (about 0.6 km), a numerical tolerance for polygons that abut.
    anchor_plate_id : int, default: 0
        The anchor plate: the frame everything is computed in. It applies even when
        `rotation_model` is already a :class:`pygplates.RotationModel`, overriding that
        model's own default anchor plate. Each contour feature's plate is the anchor plate,
        so that it reconstructs to where it was contoured.
    time_step : float, default: 1.0
        Used only to set each contour feature's valid-time window (``time +/- 0.5 *
        time_step``), so a feature is only "visible" at its own reconstruction time when
        loaded back into GPlates. Should match the spacing of `times`, if they're evenly
        spaced. Must be positive.
    output_directory : str, optional
        If given, writes ``continent_contour_features.gpmlz`` (the contours of all `times`),
        plus one ``continent_mask_<time>.nc`` per time (a global grid, 1.0 where continental
        crust, 0.0 elsewhere, at `point_spacing_degrees` resolution).
    decimal_places_in_time : int, optional
        Decimal places of the reconstruction time in the ``continent_mask_<time>.nc``
        filenames. Defaults to 0, reproducing the filenames of the workflow this was ported
        from. Times that are not distinct at this resolution would overwrite each other, so a
        clash raises `ValueError` rather than silently discarding grids -- raise this value
        when using a fractional time step.
    nprocs : int, default: -2
        The most processes to contour in: a positive number, or a negative number counting
        back from all the CPUs this process may use (``-1`` for all of them, ``-2``, the
        default, for all but one), as for :class:`gplately.TopologySeafloorGrid`. The times
        are independent, so they are split between the processes, which are started with
        loky (through joblib) and need no ``if __name__ == "__main__":`` guard in the
        calling script. The results are the same however many run. Fewer run if there are
        fewer times, or too little memory (see `max_memory_usage_in_gb`).
    max_memory_usage_in_gb : float, optional
        The most memory (GB) to use, counting this process's as well as the contouring
        processes' (as for :func:`gplately.generate_passive_margin_distance_grids`).
        Defaults to 75% of the memory this process may use. A contouring process is reckoned
        at about 1 GB plus 250 bytes per point of the contouring grid (1.3 GB at the default
        spacing), which is generous: one was measured at about 0.6 GB there. If
        even one does not fit, a warning is logged and contouring goes ahead on one. Every
        time's continent mask is kept, to be returned, and counted against the limit: about
        1 MB per time at the default spacing, and 6.5 MB at 0.1 degrees.

    Returns
    -------
    dict
        ``{"continent_contour_features": pygplates.FeatureCollection,
        "continent_masks": {time: numpy.ndarray}}`` -- the contours (every contour around
        continental crust), and each time's continental-crust mask.

    Examples
    --------
    Continents back to 400 Ma, with the deep-time buffer/gap ramp:

    .. code-block:: python

        contours = gplately.generate_continent_contours(
            rotation_files,
            continent_polygon_features=continental_polygons,
            times=range(0, 410, 10),
            time_step=10,
            buffer_and_gap_distance_kms=gplately.continent_contouring_buffer_and_gap_ramp(),
        )
    """
    return _generate_continent_contours(
        rotation_model,
        continent_polygon_features=continent_polygon_features,
        times=times,
        contouring_options={
            "point_spacing_degrees": point_spacing_degrees,
            "area_threshold_square_kms": area_threshold_square_kms,
            "buffer_and_gap_distance_kms": buffer_and_gap_distance_kms,
            "polygon_buffer_and_gap_distance_kms": polygon_buffer_and_gap_distance_kms,
            "exclusion_area_threshold_square_kms": exclusion_area_threshold_square_kms,
            "separation_distance_threshold_radians": separation_distance_threshold_radians,
        },
        anchor_plate_id=anchor_plate_id,
        time_step=time_step,
        output_directory=output_directory,
        decimal_places_in_time=decimal_places_in_time,
        nprocs=nprocs,
        max_memory_usage_in_gb=max_memory_usage_in_gb,
    )


def _generate_continent_contours(
    rotation_model,
    *,
    continent_polygon_features,
    times,
    contouring_options,
    anchor_plate_id,
    time_step,
    output_directory,
    decimal_places_in_time,
    nprocs,
    max_memory_usage_in_gb,
    keep_continent_masks=True,
):
    """generate_continent_contours(), with its contouring options as a dict
    (``_CONTOUR_OPTIONS``, any not given their defaults), and for a caller that only wants
    the files written (``keep_continent_masks=False``), without keeping every time's
    continent mask to return."""
    # Checked (and converted for the engine) before anything is loaded.
    _check_time_step(time_step)
    contourer_kwargs = _checked_contourer_kwargs(contouring_options)

    contour_features, continent_masks, _ = _contour_through_time(
        pygplates.RotationModel(
            rotation_model, default_anchor_plate_id=anchor_plate_id
        ),
        pygplates.FeaturesFunctionArgument(continent_polygon_features).get_features(),
        times,
        contourer_kwargs=contourer_kwargs,
        point_spacing_degrees=contourer_kwargs[
            "continent_contouring_point_spacing_degrees"
        ],
        anchor_plate_id=anchor_plate_id,
        time_step=time_step,
        output_directory=output_directory,
        decimal_places_in_time=decimal_places_in_time,
        nprocs=nprocs,
        max_memory_usage_in_gb=max_memory_usage_in_gb,
        keep_continent_masks=keep_continent_masks,
    )
    return {
        "continent_contour_features": contour_features,
        "continent_masks": continent_masks,
    }


def _checked_contourer_kwargs(contouring_options):
    """Check the contouring options given (a dict, by the names in ``_CONTOUR_OPTIONS``),
    and return :class:`gplately.ContinentContouring`'s arguments for them.

    Any option not given has generate_continent_contours()'s default. `_contourer_kwargs`
    checks their values and converts them to the engine's units. Loads nothing.

    Raises
    ------
    TypeError
        If a name is not a contouring option, or a value is of the wrong type.
    ValueError
        If a value is not valid.
    """
    unknown = sorted(set(contouring_options) - set(_CONTOUR_OPTIONS))
    if unknown:
        raise TypeError(
            f"{', '.join(unknown)}: not among the contouring options, which are "
            f"{', '.join(_CONTOUR_OPTIONS)}."
        )
    defaults = inspect.signature(generate_continent_contours).parameters
    return _contourer_kwargs(
        **{
            name: contouring_options.get(name, defaults[name].default)
            for name in _CONTOUR_OPTIONS
        }
    )


def _check_time_step(time_step):
    """Raise ValueError unless `time_step` gives a feature a valid time: the feature of a
    time is valid from half a step older (less `_VALID_TIME_EPSILON`) to half a step younger,
    which a step of zero or less would turn round (an error with no message, from pyGPlates,
    once the contouring is done), and one below the epsilon would leave not valid at its own
    time."""
    if not (
        isinstance(time_step, numbers.Real)
        and not isinstance(time_step, (bool, np.bool_))
        and math.isfinite(time_step)
        and time_step > 2 * _VALID_TIME_EPSILON
    ):
        raise ValueError(
            f"time_step must be positive (more than {2 * _VALID_TIME_EPSILON:g} Myr), not "
            f"{time_step!r}: it is the spacing of the times, whatever their order."
        )


def continent_contouring_buffer_and_gap_ramp(
    pre_pangea_time=300.0,
    post_pangea_time=250.0,
    pre_pangea_distance_degrees=2.5,
    post_pangea_distance_degrees=0.0,
    small_continent_area_threshold_square_kms=500000.0,
):
    """A buffer/gap distance that ramps down through Pangea's assembly, for deep-time runs.

    Its defaults are those of the ramp :class:`gplately.TopologySeafloorGrid` uses when it
    contours continents. Pass the result as :func:`gplately.generate_passive_margins`'s
    `buffer_and_gap_distance_kms` (or in the `contouring_kwargs` of
    :func:`gplately.generate_passive_margin_distance_grids` and
    :func:`gplately.generate_paleobathymetry_grids`). Before `pre_pangea_time` (Ma) each
    contoured continent is expanded by `pre_pangea_distance_degrees`, after `post_pangea_time` by
    `post_pangea_distance_degrees`, and in between by a linear interpolation of the two; a
    continent smaller than `small_continent_area_threshold_square_kms` gets that distance
    reduced in proportion to its area. Pre-Pangea passive margins are poorly captured by
    present-day continent-ocean boundaries, and the larger buffer closes the gaps between
    the continental blocks that assembled it.

    Returns
    -------
    callable
        A function of the time (Ma) and the contoured continent, returning the buffer/gap
        distance in km.
    """
    for name, value in (
        ("pre_pangea_time", pre_pangea_time),
        ("post_pangea_time", post_pangea_time),
        ("pre_pangea_distance_degrees", pre_pangea_distance_degrees),
        ("post_pangea_distance_degrees", post_pangea_distance_degrees),
        (
            "small_continent_area_threshold_square_kms",
            small_continent_area_threshold_square_kms,
        ),
    ):
        if not math.isfinite(value):
            raise ValueError(f"{name} must be a finite number, not {value!r}.")
        if value < 0:
            raise ValueError(f"{name} must not be negative, not {value!r}.")
    if not pre_pangea_time > post_pangea_time:
        raise ValueError(
            f"pre_pangea_time ({pre_pangea_time}) must be older than post_pangea_time "
            f"({post_pangea_time})."
        )
    return _BufferAndGapRamp(
        float(pre_pangea_time),
        float(post_pangea_time),
        float(pre_pangea_distance_degrees),
        float(post_pangea_distance_degrees),
        float(small_continent_area_threshold_square_kms),
    )


class _BufferAndGapRamp:
    """What :func:`continent_contouring_buffer_and_gap_ramp` returns (a class, so that it pickles and prints)."""

    def __init__(
        self,
        pre_pangea_time,
        post_pangea_time,
        pre_pangea_distance_degrees,
        post_pangea_distance_degrees,
        small_continent_area_threshold_square_kms,
    ):
        self.pre_pangea_time = pre_pangea_time
        self.post_pangea_time = post_pangea_time
        self.pre_pangea_distance_degrees = pre_pangea_distance_degrees
        self.post_pangea_distance_degrees = post_pangea_distance_degrees
        self.small_continent_area_threshold_square_kms = (
            small_continent_area_threshold_square_kms
        )

    def __call__(self, time, contoured_continent):
        # As simple_paleobathymetry's _make_buffer_and_gap_ramp(), in radians and steradians.
        earth_radius_km = pygplates.Earth.mean_radius_in_kms
        pre_radians = math.radians(self.pre_pangea_distance_degrees)
        post_radians = math.radians(self.post_pangea_distance_degrees)
        if time > self.pre_pangea_time:
            distance_radians = pre_radians
        elif time < self.post_pangea_time:
            distance_radians = post_radians
        else:
            interp = float(time - self.post_pangea_time) / (
                self.pre_pangea_time - self.post_pangea_time
            )
            distance_radians = interp * pre_radians + (1 - interp) * post_radians
        area_threshold_steradians = self.small_continent_area_threshold_square_kms / (
            earth_radius_km * earth_radius_km
        )
        area_steradians = contoured_continent.get_area()
        if area_steradians < area_threshold_steradians:
            distance_radians *= area_steradians / area_threshold_steradians
        return distance_radians * earth_radius_km

    def __repr__(self):
        return (
            f"continent_contouring_buffer_and_gap_ramp(pre_pangea_time={self.pre_pangea_time!r}, "
            f"post_pangea_time={self.post_pangea_time!r}, "
            f"pre_pangea_distance_degrees={self.pre_pangea_distance_degrees!r}, "
            f"post_pangea_distance_degrees={self.post_pangea_distance_degrees!r}, "
            "small_continent_area_threshold_square_kms="
            f"{self.small_continent_area_threshold_square_kms!r})"
        )


def _contourer_kwargs(
    *,
    point_spacing_degrees,
    area_threshold_square_kms,
    buffer_and_gap_distance_kms,
    polygon_buffer_and_gap_distance_kms,
    exclusion_area_threshold_square_kms,
    separation_distance_threshold_radians,
):
    """The contouring options, checked, as ContinentContouring's.

    Loads nothing, so a bad value is reported before any work: here rather than from inside
    each process after the features have been sent to it (or not at all, with no times).
    """
    earth_radius_km = pygplates.Earth.mean_radius_in_kms
    if (
        buffer_and_gap_distance_kms is not None
        and polygon_buffer_and_gap_distance_kms is not None
    ):
        raise ValueError(
            "Give buffer_and_gap_distance_kms (per contoured continent) or "
            "polygon_buffer_and_gap_distance_kms (per continental polygon), not both."
        )
    if isinstance(polygon_buffer_and_gap_distance_kms, _BufferAndGapRamp):
        raise TypeError(
            "continent_contouring_buffer_and_gap_ramp() is a buffer/gap for each contoured continent (it scales "
            "by a continent's area): pass it as buffer_and_gap_distance_kms, not "
            "polygon_buffer_and_gap_distance_kms."
        )
    radians = earth_radius_km
    steradians = earth_radius_km * earth_radius_km
    # Omitted rather than passed as None when unset, and it has to stay that way: the
    # engine reads an explicit None as *zero* separation
    # (gplately.ptt.continent_contours.ContinentContouring), which merges nothing and is a
    # different result from its own default. "Simplifying" this into an unconditional
    # keyword argument would change the output without changing anything visible here.
    contourer_kwargs = {}
    if separation_distance_threshold_radians is not None:
        contourer_kwargs["continent_separation_distance_threshold_radians"] = (
            _in_engine_units(
                "separation_distance_threshold_radians",
                separation_distance_threshold_radians,
                1.0,
            )
        )
    # Likewise omitted when unset: the engine takes a different path for a polygon buffer of
    # zero than for none.
    if polygon_buffer_and_gap_distance_kms is not None:
        contourer_kwargs["continent_polygon_buffer_and_gap_distance_radians"] = (
            _in_engine_units(
                "polygon_buffer_and_gap_distance_kms",
                polygon_buffer_and_gap_distance_kms,
                radians,
                max_arguments=2,
            )
        )
    contourer_kwargs.update(
        continent_contouring_point_spacing_degrees=point_spacing_degrees,
        continent_contouring_area_threshold_steradians=_in_engine_units(
            "area_threshold_square_kms", area_threshold_square_kms, steradians
        ),
        # None (no buffer) is the same to the engine as zero.
        continent_contouring_buffer_and_gap_distance_radians=_in_engine_units(
            "buffer_and_gap_distance_kms",
            buffer_and_gap_distance_kms,
            radians,
            max_arguments=3,
        ),
        continent_exclusion_area_threshold_steradians=_in_engine_units(
            "exclusion_area_threshold_square_kms",
            exclusion_area_threshold_square_kms,
            steradians,
        ),
    )
    if not (math.isfinite(point_spacing_degrees) and point_spacing_degrees > 0):
        raise ValueError(
            f"point_spacing_degrees must be positive, not {point_spacing_degrees!r}."
        )
    # (The thresholds are checked as they are converted, above.)
    return contourer_kwargs


# The options that shape the contours: `_contourer_kwargs`'s parameters.
_CONTOUR_OPTIONS = tuple(inspect.signature(_contourer_kwargs).parameters)


def _in_engine_units(name, value, per_engine_unit, max_arguments=1):
    """`value` (a number, or a function returning one) in ContinentContouring's units.

    `per_engine_unit` is how many of `value`'s units make one of the engine's (km per radian,
    say). A function is wrapped to check and convert what it returns, keeping its number of
    arguments, which the engine reads to decide what to pass it.
    """
    if value is None:
        return None
    if not callable(value):
        return _non_negative_number(name, value) / per_engine_unit
    try:
        num_arguments = len(inspect.signature(value).parameters)
    except (TypeError, ValueError):
        raise TypeError(
            f"{name} is a function whose arguments cannot be told (from its signature)."
        ) from None
    if not 1 <= num_arguments <= max_arguments:
        raise TypeError(
            f"{name} is a function of {num_arguments} argument(s), not "
            + ("1 (the time)." if max_arguments == 1 else f"1 to {max_arguments}.")
        )

    def checked(result, time):
        return _non_negative_number(name, result, time) / per_engine_unit

    if num_arguments == 1:

        def converted(time):
            return checked(value(time), time)

    elif num_arguments == 2:

        def converted(time, second):
            return checked(value(time, second), time)

    else:

        def converted(time, second, third):
            return checked(value(time, second, third), time)

    return converted


def _non_negative_number(name, value, time=None):
    """`value` as a float, if it is a non-negative number (`time` if a function returned it)."""
    what = name if time is None else f"{name}'s function, at {time} Ma,"
    number = None
    if not isinstance(value, (bool, np.bool_, str, bytes)):
        try:
            number = float(value)
        except (TypeError, ValueError):
            pass
    if number is None:
        raise TypeError(
            f"{name} must be a number, or a function returning one, not {value!r}."
            if time is None
            else f"{what} returned {value!r}, not a number."
        )
    if not math.isfinite(number):
        raise ValueError(
            f"{name} must be a finite number, not {value!r}."
            if time is None
            else f"{what} returned {value!r}, which is not a finite number."
        )
    if number < 0:
        raise ValueError(
            f"{name} must not be negative, not {value!r}."
            if time is None
            else f"{what} returned {value!r}, which must not be negative."
        )
    return number


def _snapshot(geometry, time, time_step, anchor_plate_id):
    """A feature of `geometry` as it is at `time`, valid for that time step only.

    Its plate is the anchor plate, so it reconstructs to where it is at its own time (the
    contouring is in the anchor plate's frame), and to the right place in another anchor
    plate's frame. Without one it would be plate 0, which only stays put when the anchor plate
    is 0 too.
    """
    feature = pygplates.Feature()
    feature.set_geometry(geometry)
    feature.set_reconstruction_plate_id(anchor_plate_id)
    feature.set_valid_time(
        time + 0.5 * time_step - _VALID_TIME_EPSILON,
        time - 0.5 * time_step,
    )
    return feature


def _contour_through_time(
    rotation_model,
    continent_feature_list,
    times,
    *,
    contourer_kwargs,
    point_spacing_degrees,
    anchor_plate_id,
    time_step,
    output_directory,
    decimal_places_in_time,
    nprocs,
    max_memory_usage_in_gb,
    use=None,
    use_setup=None,
    continent_masks=True,
    keep_continent_masks=True,
):
    """Contour `continent_feature_list` at each of `times`, on processes within the memory
    limit.

    The work of the public functions whose parameters these are, with `rotation_model` a
    :class:`pygplates.RotationModel` in the anchor plate's frame, and `contourer_kwargs` from
    `_contourer_kwargs`. Given `output_directory`, writes each time's continent mask, and
    ``continent_contour_features.gpmlz``. Without `continent_masks`, the masks are neither
    kept (nor counted against the memory limit) nor written, for a caller with no use for
    them; without `keep_continent_masks`, they are written but not kept (nor counted), for
    one that only wants the files.

    `use(use_setup, time, contours)`, if given, is called on each time's contours where they
    are contoured (perhaps in another process, so it is a module-level function, and
    `use_setup` must pickle): to find the passive margins in them, say.

    Returns ``(contour_features, continent_masks, used)``: a pygplates.FeatureCollection of
    the contours, each valid for its own time step; each time's continental-crust mask (none
    without `continent_masks` or `keep_continent_masks`); and
    ``[(time, what use returned), ...]``, in order of time (empty without `use`).
    """
    from ..utils.compute_resources import (
        check_max_memory_usage_in_gb,
        memory_limit_and_budget_bytes,
        resolve_nprocs,
        worker_processes,
    )

    max_workers = resolve_nprocs(nprocs)
    check_max_memory_usage_in_gb(max_memory_usage_in_gb)
    _check_time_step(time_step)
    keep_continent_masks = bool(continent_masks and keep_continent_masks)
    # Materialised because the filename check below walks it before the main loop does.
    times = [float(time) for time in times]
    decimal_places_in_time = resolve_decimal_places_in_time(
        decimal_places_in_time, DEFAULT_DECIMAL_PLACES_IN_TIME
    )
    if output_directory:
        if continent_masks:
            check_times_are_distinct_in_filenames(
                times, decimal_places_in_time, "continent_mask_{}.nc"
            )
        os.makedirs(output_directory, exist_ok=True)

    # Everything a worker needs, in a form that pickles.
    setup = {
        "rotation_model": rotation_model,
        "continent_features": continent_feature_list,
        "contourer_kwargs": contourer_kwargs,
        "use": use,
        "use_setup": use_setup,
        # Not sent back if not wanted: they are not counted against the memory limit then.
        "continent_masks": continent_masks,
    }
    # As many processes as the memory allows.
    grid_points = (math.floor(360.0 / point_spacing_degrees) + 1) * (
        math.floor(180.0 / point_spacing_degrees) + 1
    )
    # Less the continent masks this process keeps, to return: one byte per point per time.
    limit_bytes, budget_bytes = memory_limit_and_budget_bytes(
        max_memory_usage_in_gb,
        reserve_bytes=grid_points * len(times) if keep_continent_masks else 0,
    )
    process_bytes = _CONTOUR_PROCESS_BYTES + _CONTOUR_BYTES_PER_GRID_POINT * grid_points
    processes_that_fit = int(budget_bytes // process_bytes)
    if times and processes_that_fit < 1:
        logger.warning(
            "Contouring may exceed the memory limit (%.1f GB) even on one process. Raise "
            "max_memory_usage_in_gb (--max-memory-gb), or use a coarser "
            "point_spacing_degrees.",
            limit_bytes / 1e9,
        )
    max_workers = max(1, min(max_workers, processes_that_fit))

    # Chunks of consecutive times, two per process, so each process's setup (a contourer, and
    # the features sent to it) is shared by several times.
    num_workers = min(max_workers, len(times)) if times else 1
    chunk_size = max(1, math.ceil(len(times) / (2 * num_workers)))
    chunks = [
        times[start : start + chunk_size] for start in range(0, len(times), chunk_size)
    ]
    num_workers = min(num_workers, len(chunks)) if chunks else 1
    # Features are built here, in order of time, so the output is the same however many
    # processes contoured it.
    contour_features = []
    masks = {}
    used = []

    def add(chunk_result):
        for time, continent_mask, contours, use_result in chunk_result:
            contour_features.extend(
                _snapshot(contour, time, time_step, anchor_plate_id)
                for contour in contours
            )
            if use is not None:
                used.append((time, use_result))
            if not continent_masks:
                continue
            if keep_continent_masks:
                masks[time] = continent_mask
            if output_directory:
                mask_path = os.path.join(
                    output_directory,
                    "continent_mask_{}.nc".format(
                        format_time_in_filename(time, decimal_places_in_time)
                    ),
                )
                write_netcdf_grid(mask_path, continent_mask.astype("float64"))

    if num_workers == 1:
        for chunk in chunks:
            add(_contour_chunk(setup, chunk))
    else:
        # Workers of this call's own, stopped when it is done (or fails). In order of time.
        # (The contours of every result are kept, so there is little to gain by limiting
        # how many wait.)
        with worker_processes(num_workers) as executor:
            for chunk_result in executor.map(
                _contour_chunk, itertools.repeat(setup, len(chunks)), chunks
            ):
                add(chunk_result)
    contour_feature_collection = pygplates.FeatureCollection(contour_features)
    if output_directory:
        contour_feature_collection.write(
            os.path.join(output_directory, "continent_contour_features.gpmlz")
        )
    return contour_feature_collection, masks, used


def _contour_chunk(setup, times):
    """Contour the continents at each of `times` (and use the contours, if asked to).

    Runs in the main process or a worker, so it takes only what pickles (see
    `_contour_through_time`). Returns a list of
    ``(time, continent_mask, contours, what setup["use"] returned)``, in the order of `times`,
    with each mask None unless ``setup["continent_masks"]``.
    """
    contourer = ContinentContouring(
        setup["rotation_model"],
        setup["continent_features"],
        **setup["contourer_kwargs"],
    )
    use = setup["use"]
    results = []
    for time in times:
        continent_mask, contoured_continents = (
            contourer.get_continent_mask_and_contoured_continents(time)
        )
        contours = [
            contour
            for contoured_continent in contoured_continents
            for contour in contoured_continent.get_contours()
        ]
        results.append(
            (
                time,
                continent_mask if setup["continent_masks"] else None,
                contours,
                use(setup["use_setup"], time, contours) if use is not None else None,
            )
        )
    return results

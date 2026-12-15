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

"""Merge pyBacktrack's paleobathymetry with :func:`gplately.simple_paleobathymetry`'s output.

This is Step 5 of EarthByte's `simple_paleobathymetry
<https://github.com/EarthByte/simple_paleobathymetry>`__ workflow (`gplately#447
<https://github.com/GPlates/gplately/issues/447>`__). Steps 1-4
(:func:`gplately.simple_paleobathymetry`) only reconstruct **oceanic**
crust that is defined in the seafloor-age grids; they leave submerged continental crust, and
ocean crust that has since subducted (and so no longer appears in a present-day age grid), as
NaN.

`pyBacktrack <https://github.com/EarthByte/pyBacktrack>`__ (Muller, Cannon, Williams &
Dutkiewicz, 2018) fills that gap: it backtracks/backstrips a uniform grid of synthetic drill
sites on *present-day* crust -- including submerged continental crust -- back through time. It
cannot generate paleobathymetry for crust that no longer exists today (already subducted), so
this module merges in the Steps 1-4 grids to fill those regions (pyBacktrack's own
``merge_paleo_bathymetry_filename_format`` support: its reconstructed values take precedence on
crust that still exists today, the merged-in grids fill in the rest).

This module requires the optional `pybacktrack <https://github.com/EarthByte/pyBacktrack>`__
package, version 1.5 or later (not a gplately dependency -- ``pip install "pybacktrack>=1.5"``
or ``conda install -c conda-forge "pybacktrack>=1.5"``), imported lazily inside
:func:`merge_pybacktrack_paleobathymetry` so that importing gplately never requires it.
"""

import functools
import numbers
from importlib.metadata import PackageNotFoundError, version

import numpy as np
from packaging.version import Version

from ._utils import (
    DEFAULT_DECIMAL_PLACES_IN_TIME,
    resolve_decimal_places_in_time,
)
from ..lib.paleobathymetry import age_to_basement_depth

# The merge options (merge_paleo_bathymetry_filename_format and the decimal places of time
# in filenames) that Step 5 passes to pyBacktrack arrived in pyBacktrack 1.5.
_MINIMUM_PYBACKTRACK_VERSION = Version("1.5")


def _import_pybacktrack():
    """Import pyBacktrack, or raise ImportError if it is missing or older than 1.5.

    Called by :func:`gplately.simple_paleobathymetry` before Steps 1-4 run, so that an
    unusable pyBacktrack is reported then rather than when Step 5 starts.
    """
    try:
        import pybacktrack
    except ImportError as exc:
        raise ImportError(
            "Step 5 (merging in pyBacktrack's paleobathymetry) requires the optional "
            f"'pybacktrack' package, version {_MINIMUM_PYBACKTRACK_VERSION} or later "
            "(`pip install pybacktrack` or `conda install -c conda-forge pybacktrack`); "
            "see https://github.com/EarthByte/pyBacktrack."
        ) from exc
    try:
        installed = Version(version("pybacktrack"))
    except PackageNotFoundError:
        # Imported from a source tree rather than installed, so there is no version to
        # check; take it as current.
        return pybacktrack
    if installed < _MINIMUM_PYBACKTRACK_VERSION:
        raise ImportError(
            f"Step 5 requires pybacktrack {_MINIMUM_PYBACKTRACK_VERSION} or later, but "
            f"{installed} is installed (`pip install -U pybacktrack` or "
            "`conda install -c conda-forge 'pybacktrack>=1.5'`)."
        )
    return pybacktrack


__all__ = ["merge_pybacktrack_paleobathymetry", "ocean_age_to_depth_function"]


@functools.lru_cache(maxsize=1 << 16)
def _ocean_age_to_depth(age, age_depth_model, richards_table_filename):
    """pyBacktrack's ocean age -> depth callback, backed by gplately's own conversion.

    Module-level, and reached through a :func:`functools.partial`, so that it survives the
    pickling pyBacktrack does when ``use_all_cpus`` is set -- a closure would not.

    pyBacktrack measures depth positive-down; this module measures it negative-down.

    Memoised on the exact age, with no rounding, so the values are identical either way.
    pyBacktrack calls this once per ocean point per decompaction step, and age grids repeat
    their values heavily, while each call otherwise goes through the array machinery of
    :func:`gplately.age_to_basement_depth` for a single scalar.
    """
    return -float(
        age_to_basement_depth(
            float(age),
            model=age_depth_model,
            richards_table_filename=richards_table_filename,
        )
    )


def ocean_age_to_depth_function(age_depth_model, richards_table_filename=None):
    """The age -> depth callable to hand pyBacktrack for `age_depth_model`.

    pyBacktrack accepts either one of its own enumerated models or a function of age, so it
    is given gplately's conversion rather than the nearest-looking built-in. Steps 1-4 and
    Step 5 then use one implementation between them, and agree exactly instead of
    approximately -- which matters because Step 5's output is merged into Steps 1-4's, and
    any difference between the two shows up as a step change at the merge boundary.

    Passing a built-in instead would be wrong in three ways. pyBacktrack's ``CROSBY_2007``
    is not gplately's ``"crosby09"`` despite the name -- the plate-cooling model of Crosby's
    2007 thesis, against the empirical piecewise fit of Crosby & McKenzie (2009), differing
    by up to 218 m over 0-200 Ma. ``"parsons_sclater"`` has no built-in at all. And a
    substituted `richards_table_filename` cannot be handed to pyBacktrack in any form.

    Parameters
    ----------
    age_depth_model : str
        Any model name or alias :func:`gplately.age_to_basement_depth` accepts.
    richards_table_filename : str, optional
        The lookup table for ``"rhcw18"``, if not the one gplately ships.

    Returns
    -------
    callable
        Takes a single non-negative age (Ma) and returns depth in metres, positive-down.

    Raises
    ------
    ValueError
        If `age_depth_model` is not a model gplately knows.
    """
    # Validate now rather than on first call, which happens deep inside pyBacktrack.
    age_to_basement_depth(
        0.0, model=age_depth_model, richards_table_filename=richards_table_filename
    )
    return functools.partial(
        _ocean_age_to_depth,
        age_depth_model=age_depth_model,
        richards_table_filename=richards_table_filename,
    )


def merge_pybacktrack_paleobathymetry(
    output_file_prefix,
    # Everything after this point must be passed by name. These signatures are long, and
    # several of their parameters are interchangeable by type but not by meaning -- passing
    # topological features where proximity features go is silent and produces a plausible
    # grid. This is also the only chance to impose it: the names are about to be released.
    *,
    merge_paleobathymetry_filename_format,
    rotation_filenames,
    static_polygon_filename,
    present_day_age_grid_filename,
    grid_spacing_degrees,
    oldest_time,
    youngest_time=0.0,
    time_increment=1,
    age_depth_model="gdh1",
    anchor_plate_id=0,
    use_all_cpus=False,
    richards_table_filename=None,
    decimal_places_in_time=None,
    **pybacktrack_kwargs,
):
    """Compute pyBacktrack paleobathymetry and merge in ``gplately``'s Steps 1-4 grids.

    A thin wrapper around ``pybacktrack.reconstruct_paleo_bathymetry_grids()``'s merge support,
    using the same plate model / ocean age-depth model / grid settings as Steps 1-4 so the two
    paleobathymetry sources stay aligned (see the *simple_paleobathymetry* README's Step 5).

    Parameters
    ----------
    output_file_prefix : str
        Passed straight through to pyBacktrack: either a plain path prefix (output files are
        named ``<output_file_prefix>_<time>.nc``), or a `Python Template string
        <https://docs.python.org/3/library/string.html#template-strings>`__ containing
        ``${time}`` (e.g. ``"output/paleobathymetry_${time}Ma.nc"``).
    merge_paleobathymetry_filename_format : str
        A Template string containing ``${time}`` identifying the Steps-1-4 paleobathymetry grid
        for each time -- e.g. the ``paleobathymetry_${time}Ma.nc`` files written by
        :func:`gplately.simple_paleobathymetry` when given an
        `output_directory`.
    rotation_filenames : str or list of str
        Rotation file path(s). Unlike elsewhere in gplately, this must be filename(s) --
        pyBacktrack builds its own rotation model internally and does not accept an already
        constructed :class:`pygplates.RotationModel`.
    static_polygon_filename : str
        Static polygons, used by pyBacktrack to assign plate IDs to its synthetic drill sites.
    present_day_age_grid_filename : str
        The seafloor-age grid at 0 Ma (regardless of the time range being computed -- pyBacktrack
        backtracks from the present day).
    grid_spacing_degrees : float
        Should match the `grid_spacing` used for Steps 1-4, so the merge lines up.
    oldest_time, youngest_time : float
        Time range (Ma) to compute, inclusive.
    time_increment : float, default: 1
        The increment (Myr) that pyBacktrack generates its output at, between `youngest_time`
        and `oldest_time`. This is the *output* time step -- the spacing of the times Steps
        1-4 produced grids for -- and not the increment Step 2 stepped its reconstruction by
        (:func:`gplately.generate_distance_grids`'s `time_increment`), which is a different
        quantity and is usually finer.
    age_depth_model : str, default: "gdh1"
        Any of :data:`gplately.AGE_DEPTH_MODELS`, or an alias
        :func:`gplately.age_to_basement_depth` accepts. Should match the `age_depth_model`
        used for Steps 1-4: pyBacktrack is given gplately's own conversion rather than one
        of its built-in models (see :func:`ocean_age_to_depth_function`), so whichever is
        chosen, both sides compute the same depths.
    richards_table_filename : str, optional
        The ``"rhcw18"`` lookup table, if not the one gplately ships. Should match the one
        used for Steps 1-4, for the same reason.
    anchor_plate_id : int, default: 0
        Should match the `anchor_plate_id` used for Steps 1-4.
    use_all_cpus : bool or int, default: False
        Passed to pyBacktrack: ``True`` to use all CPUs, or a number of CPUs (a negative
        number counting back from all of them, as for `nprocs` elsewhere in GPlately). With
        more than one, pyBacktrack runs in a separate (loky) process, so that the processes it
        starts need no ``if __name__ == "__main__":`` guard in the calling script.
    decimal_places_in_time : int, optional
        Decimal places of the reconstruction time in both the output filenames and the ``merge_paleobathymetry_filename_format`` names used to find the Steps 1-4 grids. Defaults to 0,
        reproducing the filenames of the workflow this was ported from. Times that are not
        distinct at this resolution would overwrite each other, so a clash raises
        `ValueError` rather than silently discarding grids -- raise this value when using a
        fractional time step. It is the same rule as pyBacktrack's
        ``output_file_decimal_places_in_time``.
    **pybacktrack_kwargs
        Extra keyword arguments passed to ``pybacktrack.reconstruct_paleo_bathymetry_grids()``
        (e.g. to override its bundled lithology/topography/sediment-thickness/crustal-thickness
        data -- see its docstring). By default pyBacktrack's own bundled global data is used, as
        recommended by pyBacktrack's documentation when swapping in a different plate model.

    Raises
    ------
    ImportError
        If the optional `pybacktrack` package is not installed, or is older than 1.5.
    ValueError
        If `age_depth_model` is not a model gplately knows.

    References
    ----------
    Muller, R.D., Cannon, J., Williams, S. & Dutkiewicz, A. (2018). PyBacktrack 1.0: A tool for
    reconstructing paleobathymetry on oceanic and continental crust. *Geochemistry, Geophysics,
    Geosystems*, 19, 1898-1909, doi: 10.1029/2017GC007313.
    """
    pybacktrack = _import_pybacktrack()

    decimal_places_in_time = resolve_decimal_places_in_time(
        decimal_places_in_time, DEFAULT_DECIMAL_PLACES_IN_TIME
    )

    ocean_age_to_depth_model = ocean_age_to_depth_function(
        age_depth_model, richards_table_filename
    )

    num_cpus = _pybacktrack_cpus(use_all_cpus)

    pybacktrack_call_kwargs = dict(
        grid_spacing_degrees=grid_spacing_degrees,
        oldest_time=oldest_time,
        youngest_time=youngest_time,
        time_increment=time_increment,
        age_grid_filename=present_day_age_grid_filename,
        rotation_filenames=rotation_filenames,
        static_polygon_filename=static_polygon_filename,
        ocean_age_to_depth_model=ocean_age_to_depth_model,
        anchor_plate_id=anchor_plate_id,
        merge_paleo_bathymetry_filename_format=merge_paleobathymetry_filename_format,
        merge_paleo_bathymetry_file_decimal_places_in_time=decimal_places_in_time,
        merge_paleo_bathymetry_is_positive_below_sea_level=False,
        output_positive_bathymetry_below_sea_level=False,
        output_file_decimal_places_in_time=decimal_places_in_time,
        use_all_cpus=num_cpus if num_cpus > 1 else False,
        **pybacktrack_kwargs,
    )
    if num_cpus > 1:
        # pyBacktrack 1.5 starts its processes with the standard library's multiprocessing,
        # whose processes (with the 'spawn' and 'forkserver' start methods: on Windows and
        # macOS, and on Linux from Python 3.14) re-import the __main__ module of the process
        # that starts them. Run from here, that would be the caller's script, which would
        # then need an `if __name__ == "__main__":` guard. Run from a loky worker, it is
        # loky's own module instead.
        _call_in_worker_process(
            _reconstruct_paleo_bathymetry_grids,
            output_file_prefix,
            # pyBacktrack's processes share the CPUs, and start from this one.
            processes_sharing_cpus=num_cpus,
            **pybacktrack_call_kwargs,
        )
    else:
        pybacktrack.reconstruct_paleo_bathymetry_grids(
            output_file_prefix, **pybacktrack_call_kwargs
        )


def _reconstruct_paleo_bathymetry_grids(*args, **kwargs):
    """``pybacktrack.reconstruct_paleo_bathymetry_grids``, at module level so it pickles."""
    import pybacktrack

    return pybacktrack.reconstruct_paleo_bathymetry_grids(*args, **kwargs)


def _call_in_worker_process(function, *args, processes_sharing_cpus=None, **kwargs):
    """Call `function` in a loky worker process, and return what it returns.

    For code that starts processes with the standard library's multiprocessing, as
    pyBacktrack 1.5 does: those processes import the __main__ module of the process starting
    them, and a loky worker's is loky's own rather than the caller's script, so the script
    needs no ``if __name__ == "__main__":`` guard. loky's workers are not daemonic, so they
    may start processes. The worker is started for this call, in the caller's current working
    directory (so relative paths mean what they mean to the caller), and stopped after it,
    even if it fails. `processes_sharing_cpus`, if the function starts processes, is how many:
    the threads of each one's numerical libraries are limited to its share of the CPUs.
    """
    from ..utils.compute_resources import worker_processes

    with worker_processes(1, processes_sharing_cpus) as executor:
        return executor.submit(function, *args, **kwargs).result()


def _pybacktrack_cpus(use_all_cpus):
    """The number of CPUs `use_all_cpus` asks pyBacktrack for.

    ``True`` (numpy's too) means all the CPUs this process may use; ``False``, ``None`` or 0
    means one. An integer is a count, and a negative one counts back from all of them, as
    `nprocs` does elsewhere in GPlately (``-1`` for all, ``-2`` for all but one).
    """
    from ..utils.compute_resources import available_cpu_count, resolve_nprocs

    if use_all_cpus is None or isinstance(use_all_cpus, (bool, np.bool_)):
        return available_cpu_count() if use_all_cpus else 1
    if isinstance(use_all_cpus, numbers.Integral):
        return resolve_nprocs(int(use_all_cpus)) if use_all_cpus else 1
    raise TypeError(
        f"use_all_cpus must be a bool or an integer, not {type(use_all_cpus).__name__}"
    )

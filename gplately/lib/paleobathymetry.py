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

"""The physics of paleobathymetry: array-to-array conversions, with no grids or plate model.

These are the formulas the paleobathymetry workflow
(:func:`gplately.generate_paleobathymetry_grids`) applies cell by cell; each function's
docstring gives its references. Paleobathymetry is computed as::

    paleobathymetry = basement_depth + sediment_thickness - isostatic_correction

* :func:`age_to_basement_depth` -- seafloor age -> depth to igneous basement (thermal
  subsidence; Step 1).
* :func:`dutkiewicz_2017_sediment_thickness` -- seafloor age + distance to the nearest
  passive continental margin -> predicted compacted sediment thickness (Dutkiewicz et al.,
  2017; Step 3).
* :func:`sediment_isostatic_correction` / :func:`add_sediment_to_basement_depth` -- combine
  basement depth and sediment thickness into paleobathymetry, correcting for sediment loading
  (Sykes, 1996; Step 4).

Each takes arrays (or numbers) and returns arrays. A masked array's masked values are taken as
NaN (no value), as :func:`gplately.read_netcdf_grid` returns a grid's missing cells, rather
than as whatever fill value lies under the mask.

The workflow that builds the grids these are applied to is
:func:`gplately.generate_paleobathymetry_grids`.
"""

import math
from importlib.resources import files

import numpy as np

__all__ = [
    "AGE_DEPTH_MODELS",
    "DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS",
    "age_to_basement_depth",
    "dutkiewicz_2017_sediment_thickness",
    "sediment_isostatic_correction",
    "add_sediment_to_basement_depth",
]


#: The four published thermal-subsidence (age -> basement depth) models, by the names
#: :func:`gplately.age_to_basement_depth`'s `model` takes (it also accepts some other
#: spellings, such as ``"parsons"`` for ``"parsons_sclater"``).
AGE_DEPTH_MODELS = ("gdh1", "rhcw18", "parsons_sclater", "crosby09")

_AGE_DEPTH_MODEL_ALIASES = {
    "gdh1": "gdh1",
    "ghd1": "gdh1",
    "stein_stein": "gdh1",
    "steinstein": "gdh1",
    "rhcw18": "rhcw18",
    "rchw18": "rhcw18",
    "richards": "rhcw18",
    "richards18": "rhcw18",
    "r18": "rhcw18",
    "parsons_sclater": "parsons_sclater",
    "ps": "parsons_sclater",
    "ps_tbl": "parsons_sclater",
    "parsons": "parsons_sclater",
    "crosby09": "crosby09",
    "crosby": "crosby09",
    "crosby_2009": "crosby09",
    "cmk09": "crosby09",
}

# The Richards, Hoggard, Cowton & White (2018) age-depth relationship has no closed-form
# expression, so it ships as a lookup table (age in Ma, depth in m) that we interpolate.
_DEFAULT_RICHARDS_TABLE_FILENAME = str(
    files("gplately").joinpath("data", "RHCW18_age_depth.dat")
)
_richards_table_cache = {}


def _float_array(values):
    """`values` as a float64 array, with NaN where a masked array is masked.

    ``np.asarray()`` alone returns what lies under a mask: a netCDF fill value such as
    9.97e36 or -9999, which the formulas would take for an age or a distance.
    """
    if np.ma.isMaskedArray(values):
        return np.ma.filled(np.ma.asarray(values, dtype="float64"), np.nan)
    return np.asarray(values, dtype="float64")


def _load_richards_table(richards_table_filename=None):
    path = str(richards_table_filename or _DEFAULT_RICHARDS_TABLE_FILENAME)
    if path not in _richards_table_cache:
        table = np.loadtxt(path)
        order = np.argsort(table[:, 0])
        _richards_table_cache[path] = (table[order, 0], table[order, 1])
    return _richards_table_cache[path]


def _age_depth_model_name(model):
    """The name in :data:`AGE_DEPTH_MODELS` of `model`, which may be another spelling of it."""
    model_name = _AGE_DEPTH_MODEL_ALIASES.get(str(model).strip().lower())
    if model_name is None:
        raise ValueError(
            f"Unknown age-depth model {model!r}. Choose one of: "
            + ", ".join(AGE_DEPTH_MODELS)
        )
    return model_name


def age_to_basement_depth(age, model="gdh1", richards_table_filename=None):
    """Convert seafloor age to depth-to-basement using a thermal subsidence model.

    Depth to basement is the seafloor depth *before* any sediment is added on top: as oceanic
    lithosphere moves away from a mid-ocean ridge it cools, the mantle lithosphere thickens and
    becomes denser, and the column subsides isostatically.

    Parameters
    ----------
    age : array_like
        Seafloor age in Ma. NaN (no age, e.g. continental crust), or masked in a masked
        array, stays NaN in the output.
    model : str, default: "gdh1"
        One of ``"gdh1"`` (Stein & Stein, 1992), ``"rhcw18"`` (Richards, Hoggard, Cowton &
        White, 2018), ``"parsons_sclater"`` (Parsons & Sclater, 1977) or ``"crosby09"``
        (Crosby & McKenzie, 2009; see also Crosby, McKenzie & Sclater, 2006); see
        :data:`AGE_DEPTH_MODELS`. Common alternative spellings are also accepted.
    richards_table_filename : str, optional
        Path to the two-column (age Ma, depth m) age-depth lookup table used by the
        ``"rhcw18"`` model. Defaults to the table shipped with GPlately (the RHCW18 preferred
        parameters from the `RHCW18_Plate_Model
        <https://github.com/freddrichards/RHCW18_Plate_Model>`__ repository).

    Returns
    -------
    numpy.ndarray
        Depth to basement in metres, negative downwards, NaN where ``age`` is NaN.

    References
    ----------
    * Stein, C.A. & Stein, S. (1992). A model for the global variation in oceanic depth and
      heat flow with lithospheric age. *Nature*, 359, 123-129.
    * Parsons, B. & Sclater, J.G. (1977). An analysis of the variation of ocean floor
      bathymetry and heat flow with age. *JGR*, 82, 803-827.
    * Crosby, A.G., McKenzie, D. & Sclater, J.G. (2006); Crosby, A.G. & McKenzie, D. (2009).
      The relationship between depth, age and gravity in the oceans; and an analysis of young
      ocean depth, gravity and global residual topography. *GJI*.
    * Richards, F.D., Hoggard, M.J., Cowton, L.R. & White, N.J. (2018). Reassessing the
      thermal structure of oceanic lithosphere with revised global inventories of basement
      depths and heat flow measurements. *JGR: Solid Earth*, 123, 9136-9161.
    """
    age = _float_array(age)
    depth = np.full(age.shape, np.nan, dtype="float64")
    valid = ~np.isnan(age)

    model_name = _age_depth_model_name(model)

    if model_name == "gdh1":
        # Stein & Stein use the square-root formula for t < 20 Ma, and the exponential one from
        # 20 Ma on (pyBacktrack does the same). The two are 0.41 m apart at 20 Ma itself.
        neg = valid & (age < 0)
        young = valid & (age >= 0) & (age < 20)
        old = valid & (age >= 20)
        depth[neg] = -2600.0
        depth[young] = -(2600.0 + 365.0 * np.sqrt(age[young]))
        depth[old] = -(5651.0 - 2473.0 * np.exp(-0.0278 * age[old]))

    elif model_name == "rhcw18":
        ages_tbl, depths_tbl = _load_richards_table(richards_table_filename)
        # Ages older than the table's range are held at its deepest value (np.interp's
        # default `right`); depths are negated to match this module's sign convention.
        # Tiny negative ages (floating-point/grid-interpolation noise right at a ridge) are
        # clamped to 0 first, so they get the table's actual ridge-crest depth rather than
        # np.interp's `left` fallback (which would otherwise be taken literally as 0 m --
        # sea level -- like the other three models, this model's zero-age depth should be
        # ~-2500 m, not 0 m).
        clamped_age = np.clip(age[valid], 0.0, None)
        depth[valid] = -1.0 * np.interp(clamped_age, ages_tbl, depths_tbl)

    elif model_name == "parsons_sclater":
        neg = valid & (age < 0)
        young = valid & (age >= 0) & (age < 70)
        old = valid & (age >= 70)
        depth[neg] = -2500.0
        depth[young] = -(2500.0 + 350.0 * np.sqrt(age[young]))
        depth[old] = -(6400.0 - 3200.0 * np.exp(-age[old] / 62.8))

    else:  # crosby09
        young = valid & (age >= 0) & (age <= 75)
        mid = valid & (age > 75) & (age <= 160)
        old = valid & (age > 160)
        depth[young] = -(2652.0 + 324.0 * np.sqrt(age[young]))
        depth[mid] = -(
            5028.0 + 5.26 * age[mid] - 250.0 * np.sin((age[mid] - 75.0) / 30.0)
        )
        depth[old] = -5750.0

    return depth


def _age_to_basement_depth_scalar(age, model="gdh1", richards_table_filename=None):
    """:func:`age_to_basement_depth` for one age: a float in, and the same value out as a
    float, without the arrays.

    For a caller that converts one age at a time, millions of times (pyBacktrack 1.5, in
    Step 5), where building an array for each costs many times the conversion. The same
    expressions as :func:`age_to_basement_depth`'s, branch for branch, evaluated by the same
    NumPy functions on a NumPy scalar (not the `math` module's, whose `exp` and `sin` can
    differ from NumPy's in the last bit), so that the two agree exactly: a test compares
    them. Keep the two in step. (To be removed once pyBacktrack takes arrays of ages: see
    ``gplately/grids/pybacktrack_paleobathymetry.py``.)
    """
    # (One of the names itself is not looked up again, at every call.)
    model_name = model if model in AGE_DEPTH_MODELS else _age_depth_model_name(model)
    if age != age:  # NaN
        return age

    if model_name == "gdh1":
        if age < 0:
            return -2600.0
        if age < 20:
            return -(2600.0 + 365.0 * float(np.sqrt(np.float64(age))))
        return -(5651.0 - 2473.0 * float(np.exp(np.float64(-0.0278 * age))))

    if model_name == "rhcw18":
        ages_tbl, depths_tbl = _load_richards_table(richards_table_filename)
        return -1.0 * float(np.interp(age if age > 0.0 else 0.0, ages_tbl, depths_tbl))

    if model_name == "parsons_sclater":
        if age < 0:
            return -2500.0
        if age < 70:
            return -(2500.0 + 350.0 * float(np.sqrt(np.float64(age))))
        return -(6400.0 - 3200.0 * float(np.exp(np.float64(-age / 62.8))))

    # crosby09
    if age < 0:
        return float("nan")
    if age <= 75:
        return -(2652.0 + 324.0 * float(np.sqrt(np.float64(age))))
    if age <= 160:
        return -(
            5028.0 + 5.26 * age - 250.0 * float(np.sin(np.float64((age - 75.0) / 30.0)))
        )
    return -5750.0


#: The published constants of the Dutkiewicz et al. (2017) relationship between seafloor age,
#: distance to the nearest passive continental margin, and compacted sediment thickness, which
#: :func:`gplately.dutkiewicz_2017_sediment_thickness` uses unless given others. Its keys are
#: that function's parameters:
#:
#: * ``mean_age`` (Ma) and ``variance_age`` (Ma²) standardise the seafloor age:
#:   ``a = (age - mean_age) / sqrt(variance_age)``.
#: * ``mean_distance_km`` (km) and ``variance_distance_km2`` (km²) standardise the distance:
#:   ``d = (distance - mean_distance_km) / sqrt(variance_distance_km2)``.
#: * ``polynomial_coefficients`` are the ten coefficients of the degree-3 polynomial in ``a``
#:   and ``d`` that gives the natural logarithm of the sediment thickness in metres, of
#:   ``1, a, d, a², a·d, d², a³, a²·d, a·d², d³`` in that order.
#: * ``max_age`` (Ma) and ``max_distance_km`` (km): an age or distance above these is clamped
#:   to them first, the range the polynomial was fitted over.
#:
#: Distances are in kilometres, matching the 0-3000 km range they were fitted over.
#: (*simple_paleobathymetry*'s README describes the same constants as metres, which appears to
#: be a documentation error: see `gplately#444
#: <https://github.com/GPlates/gplately/issues/444>`__.) They are also the defaults of
#: EarthByte's predicting-sediment-thickness.
#:
#: Dutkiewicz, A., Müller, R.D., Wang, X., O'Callaghan, S., Cannon, J. & Wright, N.M. (2017).
#: Predicting sediment thickness on vanished ocean crust since 200 Ma. *Geochemistry,
#: Geophysics, Geosystems*, 18, 4586-4603.
DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS = {
    "mean_age": 61.18406823,
    "mean_distance_km": 1835.28118479,
    "variance_age": 1934.6999014,
    "variance_distance_km2": 1207521.8995806,
    "max_age": 191.87276,
    "max_distance_km": 3000.0,
    "polynomial_coefficients": (
        5.441401190368497,
        0.46893096,
        -0.07320928,
        -0.24077496,
        -0.10840657,
        0.00381672,
        0.06831728,
        0.01179914,
        0.01158149,
        -0.39880562,
    ),
}


def dutkiewicz_2017_sediment_thickness(
    age,
    distance_to_margin_km,
    mean_age=DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS["mean_age"],
    mean_distance_km=DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS["mean_distance_km"],
    variance_age=DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS["variance_age"],
    variance_distance_km2=DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS[
        "variance_distance_km2"
    ],
    polynomial_coefficients=DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS[
        "polynomial_coefficients"
    ],
    max_age=DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS["max_age"],
    max_distance_km=DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS["max_distance_km"],
):
    """dutkiewicz_2017_sediment_thickness(age, distance_to_margin_km, mean_age=..., mean_distance_km=..., variance_age=..., variance_distance_km2=..., polynomial_coefficients=..., max_age=..., max_distance_km=...)

    Predict compacted sediment thickness from seafloor age and distance to a passive margin.

    Implements the Dutkiewicz et al. (2017) relationship: a degree-3 polynomial, fitted to a
    global compilation of sediment-thickness measurements, relating the logarithm of compacted
    sediment thickness to standardised seafloor age and standardised distance to the nearest
    passive continental margin (older, nearer-margin crust has thicker sediment cover). Its
    constants default to the published ones, in
    :data:`~gplately.DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS`, which explains them;
    give others to use a relationship refitted to a different present-day age grid or
    sediment-thickness dataset.

    Parameters
    ----------
    age : array_like
        Seafloor age in Ma.
    distance_to_margin_km : array_like
        Distance to the nearest passive continental margin, in kilometres -- typically the
        *lifetime-mean* distance of each point of ocean floor to the nearest passive margin,
        as it drifted from the ridge to its current position (computed by
        :func:`gplately.generate_passive_margin_distance_grids`).
    mean_age : float, optional
        The mean seafloor age (Ma) that standardises the ages. Defaults to the published value
        (:data:`~gplately.DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS`).
    mean_distance_km : float, optional
        The mean distance (km) that standardises the distances. Defaults to the published value
        (:data:`~gplately.DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS`).
    variance_age : float, optional
        The variance of the seafloor ages (Ma²) that standardises them. Defaults to the
        published value (:data:`~gplately.DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS`).
    variance_distance_km2 : float, optional
        The variance of the distances (km²) that standardises them. Defaults to the published
        value (:data:`~gplately.DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS`).
    polynomial_coefficients : sequence of float, optional
        The ten coefficients of the degree-3 polynomial in standardised age and distance.
        Default to the published values
        (:data:`~gplately.DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS`, which says what each
        multiplies).
    max_age : float or None, optional
        An age above this (Ma) is clamped to it before standardising, since the fit is only
        meaningful within the range it was fitted over. ``None`` does not clamp ages.
        Defaults to the published value
        (:data:`~gplately.DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS`).
    max_distance_km : float or None, optional
        A distance above this (km) is clamped to it, likewise. ``None`` does not clamp
        distances. Defaults to the published value
        (:data:`~gplately.DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS`).

    Returns
    -------
    numpy.ndarray
        Predicted compacted sediment thickness in metres (positive). NaN (or masked) in, NaN
        out.

    References
    ----------
    Dutkiewicz, A., Muller, R.D., Wang, X., O'Callaghan, S., Cannon, J. & Wright, N.M. (2017).
    Predicting sediment thickness on vanished ocean crust since 200 Ma. *Geochemistry,
    Geophysics, Geosystems*, 18, 4586-4603.
    """
    age = _float_array(age)
    distance_km = _float_array(distance_to_margin_km)

    if max_age is not None:
        age = np.where(age > max_age, max_age, age)
    if max_distance_km is not None:
        distance_km = np.where(
            distance_km > max_distance_km, max_distance_km, distance_km
        )

    a = (age - mean_age) / math.sqrt(variance_age)
    d = (distance_km - mean_distance_km) / math.sqrt(variance_distance_km2)

    c = polynomial_coefficients
    log_sediment_thickness = (
        c[0] * 1.0
        + c[1] * a
        + c[2] * d
        + c[3] * a * a
        + c[4] * a * d
        + c[5] * d * d
        + c[6] * a * a * a
        + c[7] * a * a * d
        + c[8] * a * d * d
        + c[9] * d * d * d
    )
    return np.exp(log_sediment_thickness)


def sediment_isostatic_correction(sediment_thickness_m):
    """Isostatic correction (Sykes, 1996) for the seafloor depression caused by sediment load.

    Adding a sediment pile on top of basement does not raise the seafloor by the full pile
    thickness, because the added weight pushes the crust down. This is the correction to
    subtract.

    Parameters
    ----------
    sediment_thickness_m : array_like
        Sediment thickness in metres (positive).

    Returns
    -------
    numpy.ndarray
        Isostatic correction in metres (positive; clamped to >= 0), NaN where
        ``sediment_thickness_m`` is NaN (or masked).

    References
    ----------
    Sykes, T.J.S. (1996). A correction for sediment load upon the ocean floor: uniform versus
    varying sediment density estimations. *Marine Geology*, 133, 35-49.
    """
    h_km = _float_array(sediment_thickness_m) / 1000.0
    correction_m = (0.43422 * h_km - 0.010395 * h_km * h_km) * 1000.0
    # np.clip (unlike `np.where(correction_m >= 0, ...)`) propagates NaN rather than silently
    # turning masked (non-ocean) NaN cells into 0.
    return np.clip(correction_m, 0.0, None)


def add_sediment_to_basement_depth(basement_depth_m, sediment_thickness_m):
    """Combine basement depth and sediment thickness into isostatically-compensated paleobathymetry.

    ``paleobathymetry = basement_depth + sediment_thickness - isostatic_correction`` (see
    :func:`sediment_isostatic_correction`). This describes oceanic crust only -- crust whose
    age is defined in the seafloor-age grid that ``basement_depth_m`` was derived from (see
    :func:`age_to_basement_depth`), which at a past time includes ocean floor that has since
    been subducted; it does not cover submerged continental crust (Step 5,
    :func:`gplately.merge_pybacktrack_paleobathymetry`, adds that).

    Parameters
    ----------
    basement_depth_m : array_like
        Depth to igneous basement in metres, negative downwards
        (:func:`age_to_basement_depth`).
    sediment_thickness_m : array_like
        Sediment thickness in metres, positive (e.g.
        :func:`dutkiewicz_2017_sediment_thickness`).

    Returns
    -------
    numpy.ndarray
        Paleobathymetry (depth of the sediment-covered ocean floor) in metres, negative
        downwards, NaN where either input is NaN (or masked).
    """
    basement_depth_m = _float_array(basement_depth_m)
    sediment_thickness_m = _float_array(sediment_thickness_m)
    correction_m = sediment_isostatic_correction(sediment_thickness_m)
    return basement_depth_m + sediment_thickness_m - correction_m

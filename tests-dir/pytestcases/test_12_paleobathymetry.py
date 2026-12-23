import argparse
import atexit
import functools
import inspect
import logging
import math
import os
import pathlib
import re
import shutil
import sys
import tempfile

import netCDF4
import numpy as np
import pygplates
import pytest
from conftest import logger

import gplately
from gplately.__main__ import main as gplately_main

# Aliased to avoid clashing with the Step 4 `paleobathymetry` function imported below --
# these are the gplately.commands modules backing the CLI subcommands of the same name.
from gplately.commands import _common_args as common_args_cmd
from gplately.commands import distance_grids as distance_grids_cmd
from gplately.commands import paleobathymetry as paleobathymetry_cmd
from gplately.commands import passive_margins as passive_margins_cmd
from gplately.commands import sediment_grids as sediment_grids_cmd
from gplately.grids._utils import (
    DEFAULT_DECIMAL_PLACES_IN_TIME,
    DEFAULT_DISTANCE_GRID_DECIMAL_PLACES_IN_TIME,
    check_time_increment_covers_times,
    distance_grid_filename,
    format_time_in_filename,
    resolve_decimal_places_in_time,
    time_index_at_or_after,
    uniform_time_step,
)
from gplately.grids.continent_contouring import _VALID_TIME_EPSILON
from gplately.grids.passive_margins import (
    generate_passive_margins,
    _passive_margin_polylines,
)
from gplately.grids.pybacktrack_paleobathymetry import (
    merge_pybacktrack_paleobathymetry,
    ocean_age_to_depth_function,
)
from gplately.grids.distance_grids import (
    _check_proximity_features,
    _upscale_mean_distances,
    generate_passive_margin_distance_grids,
    _generate_input_points_grid,
)
from gplately.grids.sediment_thickness import generate_sediment_thickness_grids
from gplately.grids.paleobathymetry import generate_paleobathymetry_grids
from gplately.lib import shortest_path
from gplately.lib.paleobathymetry import (
    AGE_DEPTH_MODELS,
    age_to_basement_depth,
    add_sediment_to_basement_depth,
    dutkiewicz_2017_sediment_thickness,
    sediment_isostatic_correction,
)

try:
    import pybacktrack  # noqa: F401

    HAS_PYBACKTRACK = True
except ImportError:
    HAS_PYBACKTRACK = False

requires_pybacktrack = pytest.mark.skipif(
    not HAS_PYBACKTRACK,
    reason="pybacktrack is an optional dependency (gplately[paleobathymetry])",
)

logger.info(__name__)


# =============================================================================
# gplately.lib.paleobathymetry -- Steps 1, 3, 4 (age_to_basement_depth,
# dutkiewicz_2017_sediment_thickness, sediment_isostatic_correction, paleobathymetry)
# =============================================================================


@pytest.mark.parametrize("model", AGE_DEPTH_MODELS)
def test_age_to_basement_depth_shape_and_sign(model):
    age = np.array([np.nan, 0.0, 5.0, 50.0, 150.0])
    depth = age_to_basement_depth(age, model=model)

    assert depth.shape == age.shape
    assert np.isnan(depth[0])
    # basement depth is negative (below sea level) everywhere age is defined
    assert np.all(depth[1:] < 0)
    # older crust is deeper (more negative) than younger crust
    assert np.all(np.diff(depth[1:]) < 0)


def test_the_vendored_age_depth_table_ships_with_its_attribution():
    """The table has no upstream licence, so its provenance must not get separated from it.

    This checks both are present and readable through the package's own resource path. It
    does not prove they are packaged: under an editable or source install
    ``importlib.resources.files("gplately")`` resolves to the in-tree directory, so a
    regression in pyproject's ``data/*.*`` pattern would still pass here. Verifying that
    needs the built wheel, which is out of scope for this suite.
    """
    from importlib.resources import files

    data = files("gplately") / "data"
    table = data / "RHCW18_age_depth.dat"
    readme = data / "RHCW18_age_depth.README.md"

    assert table.is_file(), "the RHCW18 age-depth table is not installed"
    assert (
        readme.is_file()
    ), "the RHCW18 attribution note is not installed beside the table"

    text = readme.read_text(encoding="utf-8")
    assert "Richards" in text and "no licence" in text.lower()


def test_the_vendored_age_depth_table_is_the_one_published():
    """The table's rows, and what Step 1 reads from it at its ends.

    The comparison with the original workflow reads this same table, so it cannot notice the
    table itself changing: a truncated or re-sampled copy would still pass it.
    """
    from importlib.resources import files

    table = np.loadtxt(str(files("gplately") / "data" / "RHCW18_age_depth.dat"))
    assert table.shape == (3001, 2)
    ages, depths = table[:, 0], table[:, 1]
    assert np.all(np.diff(ages) > 0)
    assert ages[0] == 0.0 and depths[0] == 0.2500000006347747e4
    assert ages[-1] == 0.3000010466711368e3 and depths[-1] == 0.6266478132468194e4

    # Below sea level, as basement depths are, and held at the last row past its age.
    depth = age_to_basement_depth(
        np.array([0.0, ages[-1], 400.0, 1000.0]), model="rhcw18"
    )
    np.testing.assert_array_equal(
        depth, [-depths[0], -depths[-1], -depths[-1], -depths[-1]]
    )


def test_every_data_file_is_packaged():
    """Each file in gplately/data matches the patterns that put it into wheels and sdists.

    The tests read the data from the source tree, even in CI, where 'python -m pytest' run
    from the repository imports it rather than the installed package. So a pattern that
    stopped matching (the RHCW18 table, say, or the default passive margins) would go
    unnoticed until a user's installed GPlately could not find the file.
    """
    import fnmatch

    try:
        import tomllib
    except ImportError:  # Python 3.10
        import tomli as tomllib

    package_directory = pathlib.Path(gplately.__file__).parent
    repository = package_directory.parent
    if not (repository / "pyproject.toml").is_file():
        pytest.skip("gplately is not imported from its source tree")

    with open(repository / "pyproject.toml", "rb") as pyproject:
        package_data = tomllib.load(pyproject)["tool"]["setuptools"]["package-data"]
    manifest_lines = [
        line.split() for line in (repository / "MANIFEST.in").read_text().splitlines()
    ]
    manifest_patterns = [
        pattern
        for words in manifest_lines
        if words and words[0] == "include"
        for pattern in words[1:]
    ]
    # Other commands (recursive-include, graft, exclude, ...) are not read here, so this
    # would not see what they do to the data files.
    assert not [
        words
        for words in manifest_lines
        if words
        and words[0] != "include"
        and any("gplately/data" in word for word in words[1:])
    ], "update this test for how MANIFEST.in now selects the data files"

    data_files = sorted(
        path.relative_to(package_directory).as_posix()
        for path in (package_directory / "data").iterdir()
        if path.is_file()
    )
    assert "data/RHCW18_age_depth.dat" in data_files
    assert "data/Global_EarthByte_GPlates_PresentDay_COBs.gpmlz" in data_files
    for data_file in data_files:
        assert any(
            fnmatch.fnmatch(data_file, pattern) for pattern in package_data["gplately"]
        ), f"{data_file} is not in pyproject.toml's package-data"
        assert any(
            fnmatch.fnmatch(f"gplately/{data_file}", pattern)
            for pattern in manifest_patterns
        ), f"{data_file} is not in MANIFEST.in"


def test_age_to_basement_depth_unknown_model():
    with pytest.raises(ValueError):
        age_to_basement_depth(np.array([10.0]), model="not-a-model")


def test_age_to_basement_depth_gdh1_reference_values():
    # Stein & Stein (1992) GDH1, checked against the published formula by hand: the
    # square-root formula is for t < 20 Ma, and the exponential one applies from 20 Ma on.
    age = np.array([0.0, 19.9, 20.0, 100.0])
    depth = age_to_basement_depth(age, model="gdh1")
    expected = np.array(
        [
            -2600.0,
            -(2600.0 + 365.0 * np.sqrt(19.9)),
            -(5651.0 - 2473.0 * np.exp(-0.0278 * 20.0)),
            -(5651.0 - 2473.0 * np.exp(-0.0278 * 100.0)),
        ]
    )
    np.testing.assert_allclose(depth, expected)


def test_age_to_basement_depth_rhcw18_negative_age_is_ridge_crest_not_sea_level():
    # Tiny negative ages (floating-point/grid-interpolation noise right at a ridge) must be
    # clamped to the table's ridge-crest depth (~-2500 m), not fall through to np.interp's
    # `left` fallback taken literally as 0 m (sea level) -- see age_to_basement_depth().
    depth = age_to_basement_depth(np.array([-0.01, 0.0]), model="rhcw18")
    assert depth[0] < -2000.0
    np.testing.assert_allclose(depth[0], depth[1], atol=1.0)


def test_dutkiewicz_sediment_thickness_positive_and_masked():
    age = np.array([np.nan, 0.0, 100.0, 100.0])
    distance_km = np.array(
        [np.nan, 500.0, 500.0, 3500.0]
    )  # last value exceeds the clamp

    thickness = dutkiewicz_2017_sediment_thickness(age, distance_km)

    assert np.isnan(thickness[0])
    assert np.all(thickness[1:] > 0)
    # clamped distance (3500 -> 3000 km) must match evaluating at exactly the clamp.
    clamped = dutkiewicz_2017_sediment_thickness(np.array([100.0]), np.array([3000.0]))
    np.testing.assert_allclose(thickness[3], clamped[0])


def test_sediment_isostatic_correction_nan_propagates_and_nonnegative():
    sediment_thickness_m = np.array([np.nan, 0.0, 500.0, 5000.0])
    correction = sediment_isostatic_correction(sediment_thickness_m)

    assert np.isnan(correction[0])
    assert np.all(correction[1:] >= 0.0)


def test_paleobathymetry_combines_basement_and_sediment():
    basement_depth_m = np.array([-3000.0, -4000.0])
    sediment_thickness_m = np.array([0.0, 500.0])

    result = add_sediment_to_basement_depth(basement_depth_m, sediment_thickness_m)
    correction = sediment_isostatic_correction(sediment_thickness_m)

    np.testing.assert_allclose(
        result, basement_depth_m + sediment_thickness_m - correction
    )
    # zero sediment thickness means paleobathymetry equals basement depth exactly.
    assert result[0] == basement_depth_m[0]


# -----------------------------------------------------------------------------
# Steps 1, 3 and 4 against the code they were ported from (#464).
#
# Those steps retype about 40 digits of published constants, and a transposed digit gives a
# plausible grid and no error. So these tests compare against literal transcriptions of the
# original workflows, rather than against the formulas a second time. Transcribed from:
#
#   EarthByte/simple_paleobathymetry b03232e, run_paleobathymetry.py:
#       convert_age_to_depth() and _load_age_depth_table() (Step 1),
#       step_paleobathymetry() (Step 4), and config.yml's `sediment_thickness:` (Step 3)
#   EarthByte/predicting-sediment-thickness 4dc393a, predict_sediment_thickness.py:
#       predict_sediment_thickness(), and the NaN and clamp handling in
#       get_ages_and_distances() (Step 3)
#
# The transcriptions are the reference, so leave them as they are rather than tidying them.
# -----------------------------------------------------------------------------


def _original_convert_age_to_depth(age, model, richards_table_path):
    import pandas as pd

    age = np.asarray(age, dtype="float64")
    depth = np.full(age.shape, np.nan, dtype="float64")
    valid = ~np.isnan(age)

    if model == "gdh1":
        neg = valid & (age < 0)
        young = valid & (age >= 0) & (age <= 20)
        old = valid & (age > 20)
        depth[neg] = -2600.0  # zero-age ridge depth
        depth[young] = -(2600.0 + 365.0 * np.sqrt(age[young]))
        depth[old] = -(5651.0 - 2473.0 * np.exp(-0.0278 * age[old]))

    elif model == "rhcw18":
        # _load_age_depth_table(), without its cache.
        tbl = pd.read_csv(
            richards_table_path,
            sep=r"\s+",
            header=None,
            names=["age", "depth"],
            engine="python",
        )
        tbl = tbl.dropna().sort_values("age")
        ages_tbl = tbl["age"].to_numpy(dtype="float64")
        depths_tbl = tbl["depth"].to_numpy(dtype="float64")
        depth[valid] = -1.0 * np.interp(age[valid], ages_tbl, depths_tbl, left=0.0)

    elif model == "parsons_sclater":
        neg = valid & (age < 0)
        young = valid & (age >= 0) & (age < 70)
        old = valid & (age >= 70)
        depth[neg] = -2500.0  # zero-age ridge depth
        depth[young] = -(2500.0 + 350.0 * np.sqrt(age[young]))
        depth[old] = -(6400.0 - 3200.0 * np.exp(-age[old] / 62.8))

    elif model == "crosby09":
        young = valid & (age >= 0) & (age <= 75)
        mid = valid & (age > 75) & (age <= 160)
        old = valid & (age > 160)
        depth[young] = -(2652.0 + 324.0 * np.sqrt(age[young]))
        depth[mid] = -(
            5028.0 + 5.26 * age[mid] - 250.0 * np.sin((age[mid] - 75.0) / 30.0)
        )
        depth[old] = -5750.0

    return depth


@pytest.mark.parametrize("model", AGE_DEPTH_MODELS)
def test_age_depth_models_match_the_original(model):
    from importlib.resources import files

    richards_table_path = str(files("gplately") / "data" / "RHCW18_age_depth.dat")

    # Every branch boundary of every model, ages past the end of the RHCW18 table, NaN, and a
    # dense sweep in between.
    age = np.concatenate(
        [
            [np.nan, 0.0, 20.0, 70.0, 75.0, 160.0, 299.9, 300.0, 400.0, 1000.0],
            np.linspace(0.0, 350.0, 7001),
        ]
    )
    if model != "rhcw18":
        # The original treats negative ages as the ridge crest (or as no data, for crosby09).
        # For rhcw18 the port deliberately does not follow it: np.interp's `left=0.0` puts
        # negative ages at sea level, which is
        # test_age_to_basement_depth_rhcw18_negative_age_is_ridge_crest_not_sea_level.
        age = np.concatenate([age, [-1e-9, -0.01, -5.0]])

    if model == "gdh1":
        # The port deliberately puts exactly 20 Ma on the other side of GDH1's step from the
        # original, as the paper does; that is test_age_to_basement_depth_gdh1_reference_values.
        age = age[age != 20.0]

    ours = age_to_basement_depth(age, model=model)
    original = _original_convert_age_to_depth(age, model, richards_table_path)
    if model == "rhcw18":
        # Both read the same table, but np.loadtxt and pandas parse a few of its entries one
        # bit apart (1.6e-16 relative), and the interpolation carries that through.
        np.testing.assert_allclose(ours, original, rtol=1e-15, atol=0)
    else:
        np.testing.assert_array_equal(ours, original)


def _original_predict_sediment_thickness(
    age,
    distance,
    mean_age,
    mean_distance,
    std_deviation_age,
    std_deviation_distance,
    age_distance_polynomial_coefficients,
):
    # We need to remove the mean and scale to unit variance (for the age and distance values)
    # based on the machine learning training scaler.
    age = (age - mean_age) / std_deviation_age
    distance = (distance - mean_distance) / std_deviation_distance

    age_distance_polynomial_features = [
        1,
        age,
        distance,
        age * age,
        age * distance,
        distance * distance,
        age * age * age,
        age * age * distance,
        age * distance * distance,
        distance * distance * distance,
    ]

    # Evaluate the polynomial to get the log of the predicated sediment thickness.
    log_sediment_thickness = sum(
        age_distance_polynomial_coefficients[i] * age_distance_polynomial_features[i]
        for i in range(10)
    )

    # Return the predicted sediment thickness (not as a logarithm).
    return math.exp(log_sediment_thickness)


# simple_paleobathymetry's config.yml, `sediment_thickness:`.
_ORIGINAL_SEDIMENT_THICKNESS_CONFIG = {
    "max_age": 191.87276,
    "mean_age": 61.18406823,
    "mean_distance": 1835.28118479,
    "variance_age": 1934.6999014,
    "variance_distance": 1207521.8995806,
    "max_distance": 3000,
    "polynomial_coefficients": [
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
    ],
}


def test_dutkiewicz_constants_are_the_originals():
    """Exactly, digit for digit: some digits change the result by less than rounding noise.

    A transposed pair in the last digits of the first coefficient, for example, moves the
    prediction by about 2e-14 relative -- too little for the comparison with the original
    code below to tell from rounding differences.
    """
    original = _ORIGINAL_SEDIMENT_THICKNESS_CONFIG
    ours = gplately.DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS
    assert ours["max_age"] == original["max_age"]
    assert ours["mean_age"] == original["mean_age"]
    assert ours["mean_distance_km"] == original["mean_distance"]
    assert ours["variance_age"] == original["variance_age"]
    assert ours["variance_distance_km2"] == original["variance_distance"]
    assert ours["max_distance_km"] == original["max_distance"]
    assert list(ours["polynomial_coefficients"]) == original["polynomial_coefficients"]


def test_dutkiewicz_matches_the_original_scalar_implementation():
    original = _ORIGINAL_SEDIMENT_THICKNESS_CONFIG
    std_deviation_age = math.sqrt(original["variance_age"])
    std_deviation_distance = math.sqrt(original["variance_distance"])

    rng = np.random.default_rng(2017)
    num_samples = 10_000
    # Negative values, and values past both clamps (191.9 Ma and 3000 km), are included.
    age = rng.uniform(-10.0, 260.0, num_samples)
    distance_km = rng.uniform(-100.0, 4500.0, num_samples)
    age[:6] = [0.0, original["max_age"], original["max_age"] + 1e-9, 100.0, 100.0, 1e3]
    distance_km[:6] = [0.0, 1000.0, 1000.0, 3000.0, 3000.0 + 1e-9, 1e6]
    age[::97] = np.nan
    distance_km[::89] = np.nan

    # Called with its defaults, so the defaults are what is being compared.
    ours = dutkiewicz_2017_sediment_thickness(age, distance_km)

    expected = np.full(num_samples, np.nan)
    for index in range(num_samples):
        point_age = float(age[index])
        point_distance = float(distance_km[index])
        # get_ages_and_distances(): a point with a NaN age or distance gets no output, and
        # the others are clamped to the maxima.
        if math.isnan(point_age) or math.isnan(point_distance):
            continue
        if point_age > original["max_age"]:
            point_age = original["max_age"]
        if point_distance > original["max_distance"]:
            point_distance = original["max_distance"]
        expected[index] = _original_predict_sediment_thickness(
            point_age,
            point_distance,
            original["mean_age"],
            original["mean_distance"],
            std_deviation_age,
            std_deviation_distance,
            original["polynomial_coefficients"],
        )

    np.testing.assert_array_equal(np.isnan(ours), np.isnan(expected))
    # Not bit for bit: the cubic terms multiply in a different order, and `math.exp` and
    # numpy's `exp` can round the last bit differently. Together that is up to about 4e-15
    # relative (measured over 200,000 samples); a wrong digit in any of the constants is
    # 1e-9 or more, except in the last few digits, which the test above checks exactly.
    np.testing.assert_allclose(ours, expected, rtol=1e-13, atol=0)


def _original_step_4(sed_m, basement_m):
    # Isostatic sediment-load correction (Sykes, 1996), thickness in km:
    #   correction(m) = (0.43422 * h_km - 0.010395 * h_km^2) * 1000, >= 0
    h_km = sed_m / 1000.0
    iso = (0.43422 * h_km - 0.010395 * (h_km**2)) * 1000.0
    iso = np.where(iso >= 0.0, iso, 0.0)

    # Seafloor depth including the (isostatically compensated) sediment pile.
    paleobath = basement_m + sed_m - iso
    return iso, paleobath


def test_isostatic_correction_and_paleobathymetry_match_the_original():
    rng = np.random.default_rng(1996)
    # Past about 41.8 km of sediment the correction formula goes negative and is clamped to 0.
    sediment_thickness_m = np.concatenate(
        [[0.0, 41772.0, 41773.0, 60000.0], rng.uniform(0.0, 60000.0, 10_000)]
    )
    basement_depth_m = rng.uniform(-6500.0, -2500.0, sediment_thickness_m.size)

    original_correction, original_paleobathymetry = _original_step_4(
        sediment_thickness_m, basement_depth_m
    )
    # Not bit for bit: the port multiplies `0.010395 * h_km * h_km` where the original has
    # `0.010395 * (h_km**2)`, and the two terms nearly cancel close to the 41.8 km crossover,
    # which magnifies the last-bit difference (to about 4e-12 m here). A wrong digit in either
    # coefficient is metres.
    np.testing.assert_allclose(
        sediment_isostatic_correction(sediment_thickness_m),
        original_correction,
        rtol=0,
        atol=1e-8,
    )
    np.testing.assert_allclose(
        add_sediment_to_basement_depth(basement_depth_m, sediment_thickness_m),
        original_paleobathymetry,
        rtol=0,
        atol=1e-8,
    )

    # NaN sediment thickness: the original's correction is 0 there (np.where), the port's is
    # NaN (np.clip), deliberately -- but the paleobathymetry is NaN either way.
    nan = np.array([np.nan])
    assert np.isnan(sediment_isostatic_correction(nan)[0])
    assert np.isnan(add_sediment_to_basement_depth(np.array([-4000.0]), nan)[0])
    assert np.isnan(_original_step_4(nan, np.array([-4000.0]))[1][0])


@requires_pybacktrack
@pytest.mark.parametrize(
    "model, pybacktrack_model_name",
    [("gdh1", "AGE_TO_DEPTH_MODEL_GDH1"), ("rhcw18", "AGE_TO_DEPTH_MODEL_RHCW18")],
)
def test_gdh1_and_rhcw18_match_pybacktracks_own_models(model, pybacktrack_model_name):
    """Two independent implementations of the same models agree, so neither has drifted.

    (This is not the Step 5 hand-off, which now uses gplately's conversion for every model;
    see test_step_5_depths_match_steps_1_to_4_exactly.)
    """
    import pybacktrack

    pybacktrack_model = getattr(pybacktrack, pybacktrack_model_name)
    # Includes exactly 20 Ma, where GDH1 steps by 0.41 m.
    ages = np.arange(0.0, 300.5, 0.5)
    ours = -age_to_basement_depth(ages, model=model)
    theirs = np.array(
        [
            pybacktrack.convert_age_to_depth(float(age), pybacktrack_model)
            for age in ages
        ]
    )
    np.testing.assert_allclose(ours, theirs, rtol=0, atol=1e-6)


_SPHINX_FUNCTIONS_RST = (
    pathlib.Path(__file__).resolve().parents[2]
    / "sphinx-doc"
    / "source"
    / "functions.rst"
)


def _assert_public(name):
    """A name is public when all three of these agree, not just the first.

    `hasattr` alone is what let the whole ported API sit outside ``__all__`` (so
    ``from gplately import *`` omitted it) and outside the docs (so its docstrings never
    rendered) while the export tests stayed green.
    """
    assert hasattr(gplately, name), f"{name} is not importable from gplately"
    assert name in gplately.__all__, f"{name} is missing from gplately.__all__"
    if not _SPHINX_FUNCTIONS_RST.is_file():
        # Running against an installed package rather than the source tree. Say so, rather
        # than quietly degrading to the check this was written to replace.
        pytest.skip(f"no sphinx-doc/ beside the package ({_SPHINX_FUNCTIONS_RST})")
    assert f"gplately.{name}" in _SPHINX_FUNCTIONS_RST.read_text(
        encoding="utf-8"
    ), f"{name} is missing from sphinx-doc/source/functions.rst"


def test_star_import_brings_in_the_paleobathymetry_workflow():
    """``from gplately import *`` used to omit every one of these."""
    namespace = {}
    exec("from gplately import *", namespace)
    for name in (
        "generate_paleobathymetry_grids",
        "generate_passive_margin_distance_grids",
        "generate_passive_margins",
        "merge_pybacktrack_paleobathymetry",
        "AGE_DEPTH_MODELS",
    ):
        assert name in namespace, f"{name} did not survive a star import"


@pytest.mark.parametrize(
    "name",
    [
        "generate_passive_margin_distance_grids",
        "generate_paleobathymetry_grids",
        "generate_sediment_thickness_grids",
        "generate_passive_margins",
        "merge_pybacktrack_paleobathymetry",
    ],
)
def test_optional_parameters_are_keyword_only(name):
    """No optional parameter of a workflow entry point may be passed positionally.

    These signatures run to twenty parameters, several interchangeable by type but not by
    meaning, so a positional call is a silent hazard rather than a convenience. Asserted as
    a property rather than a list, so a parameter added later is covered too.
    """
    signature = inspect.signature(getattr(gplately, name))
    positional = [
        parameter
        for parameter in signature.parameters.values()
        if parameter.kind is inspect.Parameter.POSITIONAL_OR_KEYWORD
    ]
    defaulted = [
        parameter.name
        for parameter in positional
        if parameter.default is not inspect.Parameter.empty
    ]
    assert not defaulted, f"{name} can take {defaulted} positionally"


def test_everything_in_all_actually_exists():
    """A stale __all__ entry breaks ``import *`` for everything after it."""
    missing = [name for name in gplately.__all__ if not hasattr(gplately, name)]
    assert not missing, f"gplately.__all__ names things that do not exist: {missing}"


def test_public_api_exports_paleobathymetry():
    for name in (
        "AGE_DEPTH_MODELS",
        "DUTKIEWICZ_2017_SEDIMENT_THICKNESS_CONSTANTS",
        "age_to_basement_depth",
        "dutkiewicz_2017_sediment_thickness",
        "sediment_isostatic_correction",
        "add_sediment_to_basement_depth",
    ):
        _assert_public(name)


# =============================================================================
# gplately.grids.distance_grids -- Step 2 (generate_passive_margin_distance_grids) -- and
# gplately.grids.sediment_thickness -- Step 3's grid-level driver
# (generate_sediment_thickness_grids)
# =============================================================================


@pytest.fixture(scope="module")
def synthetic_age_grid_filename(tmp_path_factory):
    # A coarse, synthetic seafloor-age grid (not real data): a smooth age field with a
    # "continental" (NaN) patch, just to exercise masking/reconstruction end to end without
    # depending on a large downloaded age grid.
    lon = np.linspace(-180.0, 180.0, 37)  # 10 degree spacing
    lat = np.linspace(-90.0, 90.0, 19)
    lon_2d, lat_2d = np.meshgrid(lon, lat)

    age = np.abs(lon_2d) / 4.0  # 0-45 Ma, smoothly varying with longitude
    continent = (lat_2d > 20) & (lat_2d < 40) & (lon_2d > -20) & (lon_2d < 20)
    age[continent] = np.nan

    path = tmp_path_factory.mktemp("sediment_thickness") / "synthetic_age_0Ma.nc"
    gplately.write_netcdf_grid(str(path), age)
    return str(path)


def test_generate_input_points_grid():
    lon_1d, lat_1d, lon_flat, lat_flat = _generate_input_points_grid(10.0)
    assert lon_1d.min() == -180.0
    assert lon_1d.max() == 180.0
    assert lat_1d.min() == -90.0
    assert lat_1d.max() == 90.0
    assert lon_flat.size == lat_flat.size == lon_1d.size * lat_1d.size


@pytest.mark.parametrize("spacing", [0.05, 0.1, 0.2, 0.25, 0.3, 0.5, 1.5, 10.0, 180.0])
def test_generate_input_points_grid_spacing_is_exact(spacing):
    """The points are the spacing asked for apart, from edge to edge of the globe."""
    lon_1d, lat_1d, _, _ = _generate_input_points_grid(spacing)
    for coordinates, extent in ((lon_1d, 360.0), (lat_1d, 180.0)):
        assert coordinates[0] == -extent / 2 and coordinates[-1] == extent / 2
        assert coordinates.size == round(extent / spacing) + 1
        np.testing.assert_allclose(np.diff(coordinates), spacing, rtol=1e-9)


@pytest.mark.parametrize(
    "spacing, message",
    [
        (0.0, "must be positive"),
        (-1.0, "must be positive"),
        (float("nan"), "must be positive"),
        (float("inf"), "must be positive"),
        (True, "must be positive"),
        # The original workflow stretched these: 0.7 to 0.700389 degrees, in grids whose
        # filenames still said 0.7.
        (0.7, "must divide 180 degrees"),
        (0.1501, "must divide 180 degrees"),
        (200.0, "must divide 180 degrees"),
    ],
)
def test_generate_input_points_grid_invalid_spacing(spacing, message):
    with pytest.raises(ValueError, match=f"grid_spacing_degrees {message}"):
        _generate_input_points_grid(spacing)


def test_arc_minute_spacings_are_taken_at_seven_significant_figures():
    """A spacing within a millionth of dividing 180 degrees is taken to, as its whole
    number of intervals. (The grids themselves would be too big for a test.)"""
    from gplately.grids._utils import intervals_in_180_degrees

    assert intervals_in_180_degrees("spacing", 0.0833333) == 180 * 12  # 5 arc-minutes
    assert intervals_in_180_degrees("spacing", 0.01666667) == 180 * 60  # 1 arc-minute
    with pytest.raises(ValueError, match="7 significant figures"):
        intervals_in_180_degrees("spacing", 0.0166667)


def test_generate_distance_grids(
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
    synthetic_age_grid_filename,
):
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, _, cobs = gplately_muller_static_geometries

    age_grid_filenames_and_times = [(synthetic_age_grid_filename, 0.0)]

    distance_grids = generate_passive_margin_distance_grids(
        rotation_model=rotation_model,
        proximity_features=cobs,
        topological_features=topology_features,
        age_grid_filenames_and_times=age_grid_filenames_and_times,
        grid_spacing=10.0,
        time_increment=1,
        max_reconstruction_time=5,
        clamp_distance_km=3000.0,
    )

    assert set(distance_grids.keys()) == {0.0}
    lon, lat, grid = distance_grids[0.0]
    assert grid.shape == (lat.size, lon.size)

    finite = np.isfinite(grid)
    assert finite.any()
    assert np.all(grid[finite] >= 0.0)
    assert np.all(grid[finite] <= 3000.0)


# -----------------------------------------------------------------------------
# Computing distances at a coarse internal spacing and filtering them up (#460)
# -----------------------------------------------------------------------------


def _original_upscale(
    src_lon_lats, src_grid_spacing, upscaled_masked_lon_lats, scalars
):
    # Transcribed from EarthByte/predicting-sediment-thickness 4dc393a, ocean_basin_proximity.py:
    # calculate_upscaled_mask_interpolation_params() from just after its GMT sampling of the
    # age grid (`upscaled_masked_lon_lats` is what that produces), then the scalar calculation
    # in write_upscaled_grd_file() up to its GMT xyz2grd. Left as transcribed, profiling and
    # comments aside: it is the reference.
    from scipy.spatial import KDTree

    num_upscaled_points = len(upscaled_masked_lon_lats)
    src_kdtree = KDTree(src_lon_lats)
    upscaled_masked_lon_lat_index6_weight6 = np.zeros(
        num_upscaled_points,
        dtype=[("lon", "f8"), ("lat", "f8"), ("index", "i4", 6), ("weight", "f8", 6)],
    )
    upscaled_masked_valid_index = 0
    max_upscaled_points_per_kdtree = 100 * 1000
    upscaled_point_base_index = 0
    while upscaled_point_base_index < num_upscaled_points:
        upscaled_masked_kdtree = KDTree(
            upscaled_masked_lon_lats[
                upscaled_point_base_index : upscaled_point_base_index
                + max_upscaled_points_per_kdtree
            ]
        )
        search_radius = 1.2 * src_grid_spacing
        upscaled_src_indices = upscaled_masked_kdtree.query_ball_tree(
            src_kdtree, search_radius
        )
        for upscaled_point_index, src_indices in enumerate(upscaled_src_indices):
            if not src_indices:
                continue
            upscaled_lon, upscaled_lat = upscaled_masked_lon_lats[
                upscaled_point_base_index + upscaled_point_index
            ]
            upscaled_lon, upscaled_lat = float(upscaled_lon), float(upscaled_lat)
            upscaled_src_index6 = [0, 0, 0, 0, 0, 0]
            upscaled_src_weight6 = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
            current_src_weight_index = 0
            for src_index in src_indices:
                src_lon, src_lat = src_lon_lats[src_index]
                src_lon, src_lat = float(src_lon), float(src_lat)
                delta_lon = upscaled_lon - src_lon
                delta_lat = upscaled_lat - src_lat
                distance = math.sqrt(delta_lon * delta_lon + delta_lat * delta_lat)
                upscaled_src_weight6[current_src_weight_index] = (
                    1.0001 * search_radius - distance
                ) / (1 + 2 * distance / search_radius)
                upscaled_src_index6[current_src_weight_index] = src_index
                current_src_weight_index += 1
                if current_src_weight_index == 6:
                    break
            inv_sum_upscaled_src_weight6 = 1.0 / sum(upscaled_src_weight6)
            upscaled_src_weight6[0] *= inv_sum_upscaled_src_weight6
            upscaled_src_weight6[1] *= inv_sum_upscaled_src_weight6
            upscaled_src_weight6[2] *= inv_sum_upscaled_src_weight6
            upscaled_src_weight6[3] *= inv_sum_upscaled_src_weight6
            upscaled_src_weight6[4] *= inv_sum_upscaled_src_weight6
            upscaled_src_weight6[5] *= inv_sum_upscaled_src_weight6
            upscaled_masked_lon_lat_index6_weight6[upscaled_masked_valid_index] = (
                upscaled_lon,
                upscaled_lat,
                upscaled_src_index6,
                upscaled_src_weight6,
            )
            upscaled_masked_valid_index += 1
        upscaled_point_base_index += max_upscaled_points_per_kdtree
    upscaled_masked_lon_lat_index6_weight6 = upscaled_masked_lon_lat_index6_weight6[
        :upscaled_masked_valid_index
    ]

    # write_upscaled_grd_file()
    upscaled_lon_lat_scalars = np.column_stack(
        (
            upscaled_masked_lon_lat_index6_weight6["lon"],
            upscaled_masked_lon_lat_index6_weight6["lat"],
            np.sum(
                scalars[upscaled_masked_lon_lat_index6_weight6["index"]]
                * upscaled_masked_lon_lat_index6_weight6["weight"],
                axis=1,
            ),
        )
    )
    return upscaled_lon_lat_scalars


def test_ages_beside_the_continents_come_from_the_nearest_node(tmp_path):
    """Linear sampling alone gives no age beside a node with none, losing the ocean beside the
    continents (wherever the age grid has no age) -- even at the age grid's own nodes, once rounding moves a point off its node. So
    there the nearest node's age is taken: a point has an age wherever its nearest node does,
    and elsewhere the linear interpolation as before. Steps 1-4 all sample this way."""
    from gplately.grids._grids import sample_grid, write_netcdf_grid
    from gplately.grids.distance_grids import _age_grid_ocean_points

    grid_lon = np.linspace(-180.0, 180.0, 37)
    grid_lat = np.linspace(-90.0, 90.0, 19)
    lon_2d, lat_2d = np.meshgrid(grid_lon, grid_lat)
    age = 100.0 + 0.1 * lon_2d + 0.2 * lat_2d
    is_continent = (lon_2d >= 0) & (lon_2d <= 40) & (lat_2d >= 0) & (lat_2d <= 30)
    age[is_continent] = np.nan

    # The age grid's own nodes, each a little off its node, as rounding leaves them.
    off_lon, off_lat = lon_2d + 1e-9, lat_2d - 1e-9
    linear = sample_grid(off_lon, off_lat, age, method="linear", extent="global")
    assert np.isfinite(linear).sum() < (~is_continent).sum()
    ages = sample_grid(off_lon, off_lat, age, nearest_where_nan=True)
    np.testing.assert_array_equal(np.isfinite(ages), ~is_continent)
    np.testing.assert_allclose(ages[~is_continent], age[~is_continent], rtol=1e-9)

    # Between nodes: the linear interpolation in open ocean; beside the coast, the nearest
    # node's age if that is ocean, and none if it is continent.
    points_lon = np.array([-95.0, -6.0, 4.0])
    points_lat = np.array([-45.0, 10.0, 10.0])
    ages = sample_grid(points_lon, points_lat, age, nearest_where_nan=True)
    assert ages[0] == pytest.approx(100.0 + 0.1 * -95.0 + 0.2 * -45.0)
    assert ages[1] == pytest.approx(100.0 + 0.1 * -10.0 + 0.2 * 10.0)
    assert np.isnan(ages[2])

    # Step 2 picks its ocean points the same way.
    age_grid_filename = str(tmp_path / "ages.nc")
    write_netcdf_grid(age_grid_filename, age, extent=(-180, 180, -90, 90))
    flat_indices, flat_ages = _age_grid_ocean_points(
        age_grid_filename, off_lon.ravel(), off_lat.ravel()
    )
    np.testing.assert_array_equal(flat_indices, np.flatnonzero(~is_continent.ravel()))
    np.testing.assert_allclose(flat_ages, age.ravel()[flat_indices], rtol=1e-6)


def test_upscaling_matches_the_original_filter():
    rng = np.random.default_rng(460)
    # A 2 degree output grid puts some output points exactly 1.2 internal spacings (12
    # degrees) from an internal point, the search radius, which the original includes.
    _, _, internal_lon_flat, internal_lat_flat = _generate_input_points_grid(10.0)
    _, _, output_lon_flat, output_lat_flat = _generate_input_points_grid(2.0)

    mean_distance_km = rng.uniform(0.0, 3000.0, internal_lon_flat.size)
    mean_distance_km[rng.random(internal_lon_flat.size) < 0.2] = np.nan
    output_is_ocean = rng.random(output_lon_flat.size) < 0.8

    ours = _upscale_mean_distances(
        mean_distance_km,
        internal_lon_flat,
        internal_lat_flat,
        10.0,
        output_lon_flat,
        output_lat_flat,
        output_is_ocean,
    )

    has_mean = np.isfinite(mean_distance_km)
    original_rows = _original_upscale(
        np.column_stack((internal_lon_flat[has_mean], internal_lat_flat[has_mean])),
        10.0,
        np.column_stack(
            (output_lon_flat[output_is_ocean], output_lat_flat[output_is_ocean])
        ),
        mean_distance_km[has_mean],
    )
    # The original returns rows only for the ocean points with a neighbour.
    original_by_point = {(lon, lat): value for lon, lat, value in original_rows}
    original = np.array(
        [
            original_by_point.get((lon, lat), np.nan)
            for lon, lat in zip(output_lon_flat, output_lat_flat)
        ]
    )

    assert np.isfinite(original).sum() > 1000
    np.testing.assert_array_equal(np.isnan(ours), np.isnan(original))
    # Not bit for bit: the neighbours are summed in a different order.
    np.testing.assert_allclose(ours, original, rtol=1e-12, atol=0)


def test_distance_grids_are_filtered_up_from_the_internal_spacing(
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
    synthetic_age_grid_filename,
    tmp_path,
):
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, _, cobs = gplately_muller_static_geometries
    common = dict(
        rotation_model=rotation_model,
        proximity_features=cobs,
        topological_features=topology_features,
        age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
        max_reconstruction_time=5,
        clamp_distance_km=3000.0,
    )

    internal_lon, internal_lat, internal_grid = generate_passive_margin_distance_grids(
        grid_spacing=20.0, internal_grid_spacing=None, **common
    )[0.0]
    lon, lat, grid = generate_passive_margin_distance_grids(
        grid_spacing=10.0,
        internal_grid_spacing=20.0,
        output_directory=str(tmp_path),
        **common,
    )[0.0]

    # The output spacing names the file and sets the grid; the internal one does neither.
    assert [path.name for path in tmp_path.iterdir()] == ["mean_distance_10.0d_0.0.nc"]
    assert lon.size == 37 and lat.size == 19

    # It is the filter applied to the distances computed at the internal spacing. The age
    # grid is at the output spacing, so the ocean mask is exactly its own.
    ages, _, _ = gplately.read_netcdf_grid(
        synthetic_age_grid_filename, return_grids=True
    )
    internal_lon_2d, internal_lat_2d = np.meshgrid(internal_lon, internal_lat)
    lon_2d, lat_2d = np.meshgrid(lon, lat)
    expected = _upscale_mean_distances(
        internal_grid.ravel(),
        internal_lon_2d.ravel(),
        internal_lat_2d.ravel(),
        20.0,
        lon_2d.ravel(),
        lat_2d.ravel(),
        np.isfinite(np.asarray(ages, dtype=float)).ravel(),
    ).reshape(grid.shape)
    np.testing.assert_array_equal(grid, expected)
    assert np.isnan(grid[~np.isfinite(np.asarray(ages, dtype=float))]).all()


@pytest.mark.parametrize("internal_grid_spacing", [20.0, 10.0])
def test_an_internal_spacing_no_coarser_than_the_output_computes_directly(
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
    synthetic_age_grid_filename,
    internal_grid_spacing,
):
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, _, cobs = gplately_muller_static_geometries
    common = dict(
        rotation_model=rotation_model,
        proximity_features=cobs,
        topological_features=topology_features,
        age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
        grid_spacing=20.0,
        max_reconstruction_time=5,
    )
    _, _, direct = generate_passive_margin_distance_grids(
        internal_grid_spacing=None, **common
    )[0.0]
    _, _, grid = generate_passive_margin_distance_grids(
        internal_grid_spacing=internal_grid_spacing, **common
    )[0.0]
    np.testing.assert_array_equal(grid, direct)


@pytest.mark.parametrize(
    "spacing_kwargs, message",
    [
        ({"internal_grid_spacing": 0.0}, "internal_grid_spacing"),
        ({"internal_grid_spacing": -0.5}, "internal_grid_spacing"),
        ({"internal_grid_spacing": float("nan")}, "internal_grid_spacing"),
        ({"internal_grid_spacing": 0.7}, "internal_grid_spacing must divide 180"),
        ({"grid_spacing": 0.0}, "grid_spacing must be positive"),
        ({"grid_spacing": float("nan")}, "grid_spacing must be positive"),
        ({"grid_spacing": 0.7}, "^grid_spacing must divide 180"),
    ],
)
def test_spacings_are_checked_before_anything_is_loaded(spacing_kwargs, message):
    # The filenames do not exist, so loading anything would fail differently.
    with pytest.raises(ValueError, match=message):
        generate_passive_margin_distance_grids(
            rotation_model="unused.rot",
            proximity_features="unused.gpml",
            topological_features="unused.gpml",
            age_grid_filenames_and_times=[("unused.nc", 0.0)],
            **spacing_kwargs,
        )


@pytest.mark.parametrize(
    "add_parser, argv",
    [
        (
            distance_grids_cmd.add_parser,
            ["generate-distance-grids", "out", "--internal-grid-spacing", "0"],
        ),
        (distance_grids_cmd.add_parser, ["generate-distance-grids", "out", "-r", "-1"]),
        (
            distance_grids_cmd.add_parser,
            ["generate-distance-grids", "out", "-r", "0.7"],
        ),
        (
            distance_grids_cmd.add_parser,
            ["generate-distance-grids", "out", "--internal-grid-spacing", "0.7"],
        ),
        (paleobathymetry_cmd.add_parser, ["paleobathymetry", "out", "-r", "0.7"]),
        # Which would write sediment thickness grids at the stretched spacing of distance
        # grids named 0.7d.
        (
            sediment_grids_cmd.add_parser,
            [
                "generate-sediment-grids",
                "out",
                "--distance-grids-dir",
                "d",
                "-r",
                "0.7",
            ],
        ),
        (
            sediment_grids_cmd.add_parser,
            [
                "generate-sediment-grids",
                "out",
                "--distance-grids-dir",
                "d",
                "-r",
                "nan",
            ],
        ),
    ],
)
def test_cli_rejects_a_bad_spacing_as_it_parses(add_parser, argv, capsys):
    """Not positive, or not dividing 180 degrees: refused before the plate model and its age
    grids are downloaded, not after."""
    parser = _build_subparser(add_parser)
    with pytest.raises(SystemExit):
        parser.parse_args(argv)
    if argv[-1] == "0.7":
        assert "the spacing must divide 180 degrees" in capsys.readouterr().err


@pytest.mark.parametrize(
    "add_parser, argv",
    [
        (
            distance_grids_cmd.add_parser,
            ["generate-distance-grids", "out", "-j", "0"],
        ),
        (paleobathymetry_cmd.add_parser, ["paleobathymetry", "out", "-j", "two"]),
        (
            passive_margins_cmd.add_parser,
            ["generate-passive-margins", "out", "-j", "0"],
        ),
        (
            distance_grids_cmd.add_parser,
            ["generate-distance-grids", "out", "--max-memory-gb", "0"],
        ),
    ],
)
def test_cli_rejects_bad_parallel_options_as_it_parses(add_parser, argv):
    parser = _build_subparser(add_parser)
    with pytest.raises(SystemExit):
        parser.parse_args(argv)


@pytest.mark.parametrize(
    "spacing_kwargs, expected",
    [
        # The defaults: compute at 0.5 degrees, filter up to 0.1 (the original workflow's).
        ({}, (0.1, 0.5)),
        ({"grid_spacing": 2.0, "internal_grid_spacing": None}, (2.0, None)),
    ],
)
def test_generate_paleobathymetry_grids_passes_both_spacings_to_step_2(
    monkeypatch, synthetic_age_grid_filename, spacing_kwargs, expected
):
    from gplately.grids import paleobathymetry as paleobathymetry_module

    seen = {}
    lon = np.linspace(-180.0, 180.0, 37)
    lat = np.linspace(-90.0, 90.0, 19)

    # Step 2 is the expensive step, so it is stubbed; Steps 1, 3 and 4 run for real.
    def fake_distance_grids(rotation_model, *, age_grid_filenames_and_times, **kwargs):
        seen.update(kwargs)
        for filename, time in age_grid_filenames_and_times:
            yield filename, time, lon, lat, np.full((lat.size, lon.size), 500.0), None

    monkeypatch.setattr(
        paleobathymetry_module,
        "_distance_grids",
        lambda *args, **kwargs: ([], fake_distance_grids(*args, **kwargs)),
    )

    generate_paleobathymetry_grids(
        rotation_model="unused.rot",
        proximity_features="unused.gpml",
        topological_features="unused.gpml",
        age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
        **spacing_kwargs,
    )

    assert (seen["grid_spacing"], seen["internal_grid_spacing"]) == expected


def test_paleobathymetry_cli_passes_both_spacings(monkeypatch, tmp_path):
    captured = {}
    monkeypatch.setattr(
        paleobathymetry_cmd,
        "_resolve_age_grid_filenames_and_times",
        lambda args: ([("unused.nc", 0.0)], None),
    )
    monkeypatch.setattr(
        paleobathymetry_cmd,
        "_resolve_rotation_topology_proximity_files",
        lambda args, plate_model, contouring=False: ("rot", "topo", "cobs"),
    )
    monkeypatch.setattr(
        paleobathymetry_cmd,
        "_resolve_distance_grid_kwargs",
        lambda args, model, contouring_kwargs=None: {},
    )
    monkeypatch.setattr(
        paleobathymetry_cmd,
        "generate_paleobathymetry_grids",
        lambda **kwargs: captured.update(kwargs),
    )

    parser = _build_subparser(paleobathymetry_cmd.add_parser)
    paleobathymetry_cmd._run_paleobathymetry(parser.parse_args(["pb", str(tmp_path)]))
    assert (captured["grid_spacing"], captured["internal_grid_spacing"]) == (0.1, 0.5)
    assert captured["return_grids"] is False
    assert (captured["nprocs"], captured["max_memory_usage_in_gb"]) == (-2, None)

    paleobathymetry_cmd._run_paleobathymetry(
        parser.parse_args(["pb", str(tmp_path), "-j", "3", "--max-memory-gb", "8"])
    )
    assert (captured["nprocs"], captured["max_memory_usage_in_gb"]) == (3, 8.0)

    paleobathymetry_cmd._run_paleobathymetry(
        parser.parse_args(
            ["pb", str(tmp_path), "-r", "1", "--internal-grid-spacing", "4"]
        )
    )
    assert (captured["grid_spacing"], captured["internal_grid_spacing"]) == (1.0, 4.0)

    # And Step 5 on every CPU: the command line's entry point is guarded against the
    # re-import that worker processes do on Windows and macOS (#461).
    paleobathymetry_cmd._run_paleobathymetry(
        parser.parse_args(
            [
                "pb",
                str(tmp_path),
                "--pybacktrack",
                "--static-polygons",
                "static.gpml",
                "--present-day-age-grid",
                "age_0Ma.nc",
            ]
        )
    )
    # Step 5 follows nprocs, as Step 2 does, so nothing more is passed for it.
    assert "pybacktrack_kwargs" not in captured

    # -j limits Step 5's processes as well as Step 2's.
    paleobathymetry_cmd._run_paleobathymetry(
        parser.parse_args(
            [
                "pb",
                str(tmp_path),
                "-j",
                "3",
                "--pybacktrack",
                "--static-polygons",
                "static.gpml",
                "--present-day-age-grid",
                "age_0Ma.nc",
            ]
        )
    )
    assert captured["nprocs"] == 3
    assert "pybacktrack_kwargs" not in captured


# -----------------------------------------------------------------------------
# Holding one age grid's grids at a time (#460: at 0.1 degrees each is about 52 MB)
# -----------------------------------------------------------------------------


def test_generate_paleobathymetry_grids_finishes_each_age_grid_before_step_2_starts_the_next(
    monkeypatch, synthetic_age_grid_filename, tmp_path
):
    from gplately.grids import paleobathymetry as paleobathymetry_module

    events = []
    lon = np.linspace(-180.0, 180.0, 37)
    lat = np.linspace(-90.0, 90.0, 19)

    def fake_distance_grids(rotation_model, *, age_grid_filenames_and_times, **kwargs):
        for filename, time in age_grid_filenames_and_times:
            events.append(f"step 2 at {time:g}")
            yield filename, time, lon, lat, np.full((lat.size, lon.size), 500.0), None

    real_write = paleobathymetry_module.write_netcdf_grid

    def recording_write(path, grid, *args, **kwargs):
        events.append(f"write {os.path.basename(path)}")
        return real_write(path, grid, *args, **kwargs)

    monkeypatch.setattr(
        paleobathymetry_module,
        "_distance_grids",
        lambda *args, **kwargs: ([], fake_distance_grids(*args, **kwargs)),
    )
    monkeypatch.setattr(paleobathymetry_module, "write_netcdf_grid", recording_write)

    results = generate_paleobathymetry_grids(
        rotation_model="unused.rot",
        proximity_features="unused.gpml",
        topological_features="unused.gpml",
        age_grid_filenames_and_times=[
            (synthetic_age_grid_filename, 0.0),
            (synthetic_age_grid_filename, 10.0),
        ],
        output_directory=str(tmp_path),
        return_grids=False,
    )

    assert events == [
        "step 2 at 0",
        "write sediment_thickness_0Ma.nc",
        "write paleobathymetry_0Ma.nc",
        "step 2 at 10",
        "write sediment_thickness_10Ma.nc",
        "write paleobathymetry_10Ma.nc",
    ]
    # Filenames, not grids.
    assert results == {
        0.0: str(tmp_path / "paleobathymetry_0Ma.nc"),
        10.0: str(tmp_path / "paleobathymetry_10Ma.nc"),
    }


def test_return_grids_false_needs_an_output_directory(
    monkeypatch, synthetic_age_grid_filename
):
    """Without one the grids would be neither kept nor written. Refused before any work."""
    from gplately.grids import paleobathymetry as paleobathymetry_module

    def fail_if_called(*args, **kwargs):
        raise AssertionError("Step 2 ran")

    monkeypatch.setattr(paleobathymetry_module, "_distance_grids", fail_if_called)

    unused = dict(
        rotation_model="unused.rot",
        proximity_features="unused.gpml",
        topological_features="unused.gpml",
        age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
        return_grids=False,
    )
    with pytest.raises(ValueError, match="return_grids=False needs output_directory"):
        generate_paleobathymetry_grids(**unused)
    with pytest.raises(ValueError, match="return_grids=False needs output_directory"):
        generate_passive_margin_distance_grids(**unused)
    with pytest.raises(ValueError, match="return_grids=False needs output_directory"):
        generate_sediment_thickness_grids(
            [(synthetic_age_grid_filename, 0.0)],
            _flat_distance_grids([0.0]),
            return_grids=False,
        )


def test_return_grids_false_returns_the_filenames_written(
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
    synthetic_age_grid_filename,
    tmp_path,
):
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, _, cobs = gplately_muller_static_geometries

    distance_paths = generate_passive_margin_distance_grids(
        rotation_model=rotation_model,
        proximity_features=cobs,
        topological_features=topology_features,
        age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
        grid_spacing=20.0,
        max_reconstruction_time=5,
        output_directory=str(tmp_path / "distances"),
        return_grids=False,
    )
    assert distance_paths == {
        0.0: str(tmp_path / "distances" / "mean_distance_20.0d_0.0.nc")
    }
    assert os.path.isfile(distance_paths[0.0])

    sediment_paths = generate_sediment_thickness_grids(
        [(synthetic_age_grid_filename, 0.0)],
        _flat_distance_grids([0.0]),
        output_directory=str(tmp_path / "sediment"),
        return_grids=False,
    )
    assert sediment_paths == {
        0.0: str(tmp_path / "sediment" / "sediment_thickness_0Ma.nc")
    }
    assert os.path.isfile(sediment_paths[0.0])


def test_sediment_grids_cli_hands_the_library_distance_grid_filenames(
    monkeypatch, tmp_path
):
    """Which it reads one at a time."""
    times = [0.0, 1.0]
    monkeypatch.setattr(
        sediment_grids_cmd,
        "_resolve_age_grid_filenames_and_times",
        lambda args: ([("unused.nc", time) for time in times], None),
    )
    calls = []
    monkeypatch.setattr(
        sediment_grids_cmd,
        "generate_sediment_thickness_grids",
        lambda pairs, distance_grids, **kwargs: calls.append(
            (list(pairs), dict(distance_grids), kwargs["return_grids"])
        ),
    )
    for time in times:
        (tmp_path / distance_grid_filename(0.1, time, 1)).write_text("")

    parser = _build_subparser(sediment_grids_cmd.add_parser)
    sediment_grids_cmd._run_generate_sediment_grids(
        parser.parse_args(
            [
                "generate-sediment-grids",
                str(tmp_path),
                "--distance-grids-dir",
                str(tmp_path),
            ]
        )
    )

    assert calls == [
        (
            [("unused.nc", time) for time in times],
            {
                time: os.path.join(str(tmp_path), distance_grid_filename(0.1, time, 1))
                for time in times
            },
            False,
        )
    ]


@requires_pybacktrack
def test_a_skip_that_rules_out_step_5_stops_the_run_before_any_work(
    monkeypatch, synthetic_age_grid_filename, tmp_path
):
    """Step 2 finds the age grids with no ocean points before computing anything."""
    from gplately.grids import paleobathymetry as paleobathymetry_module

    lon = np.linspace(-180.0, 180.0, 37)
    lat = np.linspace(-90.0, 90.0, 19)
    handed_over = []

    def fake_distance_grids(rotation_model, *, age_grid_filenames_and_times, **kwargs):
        # 0 Ma has no ocean points, so Step 2 will skip it.
        def grids():
            for filename, time in age_grid_filenames_and_times[1:]:
                handed_over.append(time)
                yield filename, time, lon, lat, np.full(
                    (lat.size, lon.size), 500.0
                ), None

        return [age_grid_filenames_and_times[0][0]], grids()

    monkeypatch.setattr(paleobathymetry_module, "_distance_grids", fake_distance_grids)

    with pytest.raises(
        ValueError,
        match="Step 5 cannot run because 1 age grid\\(s\\) have no distance grid",
    ):
        generate_paleobathymetry_grids(
            rotation_model="rotations.rot",
            proximity_features="cobs.gpml",
            topological_features="topologies.gpml",
            age_grid_filenames_and_times=[
                (synthetic_age_grid_filename, time) for time in (0.0, 10.0, 20.0)
            ],
            output_directory=str(tmp_path),
            pybacktrack=True,
            static_polygon_filename="static_polygons.gpml",
            present_day_age_grid_filename=synthetic_age_grid_filename,
        )

    # Not one age grid asked for.
    assert handed_over == []
    assert not list(tmp_path.glob("**/*.nc"))


def test_sediment_thickness_grids_read_distance_grid_files(
    synthetic_age_grid_filename, tmp_path
):
    """As generate_passive_margin_distance_grids(return_grids=False) returns them: the same results."""
    from gplately.grids._grids import write_netcdf_grid

    times = [0.0, 1.0]
    distance_grids = _flat_distance_grids(times)
    distance_paths = {}
    for time, (lon, lat, grid) in distance_grids.items():
        distance_paths[time] = str(tmp_path / f"distance_{time}.nc")
        write_netcdf_grid(distance_paths[time], grid)
    pairs = [(synthetic_age_grid_filename, time) for time in times]

    from_grids = generate_sediment_thickness_grids(pairs, distance_grids)
    from_files = generate_sediment_thickness_grids(pairs, distance_paths)
    assert sorted(from_files) == times
    for time in times:
        for expected, actual in zip(from_grids[time], from_files[time]):
            np.testing.assert_allclose(actual, expected)


# =============================================================================
# Step 2's shared time loop (#459) and its parallelism (#461)
# =============================================================================


def _worker_processes_left_running(before):
    """Child processes started since `before` that are still running, but not loky's resource
    tracker (one small helper per session, which loky keeps by design)."""
    import psutil

    left = []
    for child in psutil.Process().children(recursive=True):
        if child.pid in before:
            continue
        try:
            if "resource_tracker" in " ".join(child.cmdline()):
                continue
        except psutil.Error:
            continue  # gone already
        left.append(child.pid)
    return left


def _child_pids():
    import psutil

    return {child.pid for child in psutil.Process().children(recursive=True)}


def _distance_grids_kwargs(
    gplately_muller_reconstruction_files, gplately_muller_static_geometries, **extra
):
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    coastlines, _, cobs = gplately_muller_static_geometries
    kwargs = dict(
        rotation_model=rotation_model,
        proximity_features=cobs,
        topological_features=topology_features,
        grid_spacing=10.0,
        internal_grid_spacing=None,
        max_reconstruction_time=1,
        # Routed around the coastlines: the obstacle and distance grids are what the age
        # grids share at each time step. (A coarse routing grid keeps this quick.)
        continent_obstacle_features=coastlines,
        shortest_path_grid_subdivision_depth=4,
    )
    kwargs.update(extra)
    return kwargs


def test_age_grids_processed_together_equal_age_grids_processed_alone(
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
    synthetic_age_grid_filename,
):
    """The test #459 asks for: sharing a pass back through time changes no number.

    The age grids of a call share one pass, joining as it reaches their times, and share the
    obstacle and distance grids built at each step. Each age grid's distances must still be
    exactly those it gets alone.
    """
    kwargs = _distance_grids_kwargs(
        gplately_muller_reconstruction_files,
        gplately_muller_static_geometries,
        nprocs=1,
    )
    times = [0.0, 1.0]
    together = generate_passive_margin_distance_grids(
        age_grid_filenames_and_times=[
            (synthetic_age_grid_filename, time) for time in times
        ],
        **kwargs,
    )
    for time in times:
        [(_, _, alone)] = generate_passive_margin_distance_grids(
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, time)], **kwargs
        ).values()
        np.testing.assert_array_equal(together[time][2], alone)
        assert np.isfinite(alone).any()


@pytest.mark.parametrize(
    "max_reconstruction_time, times",
    [(3.0, [0.0, 1.0, 2.0, 3.0]), (2.5, [0.0, 1.0, 2.0])],
)
def test_the_oldest_time_reconstructed_is_max_reconstruction_time_itself(
    monkeypatch,
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
    synthetic_age_grid_filename,
    max_reconstruction_time,
    times,
):
    """As the original, which stops at the first time *past* it (ocean_basin_proximity.py's
    'time > max_topological_reconstruction_time', EarthByte/predicting-sediment-thickness
    fa80c8d). The synthetic age grid's oceans are up to 45 Myr old, so they would go on.
    """
    from gplately.grids import distance_grids as distance_grids_module

    times_measured = []
    resolve = distance_grids_module._resolve_proximity_geometries

    def recording_resolve(setup, time):
        times_measured.append(time)
        return resolve(setup, time)

    monkeypatch.setattr(
        distance_grids_module, "_resolve_proximity_geometries", recording_resolve
    )
    kwargs = _distance_grids_kwargs(
        gplately_muller_reconstruction_files,
        gplately_muller_static_geometries,
        nprocs=1,
    )
    # (No routing, which this does not need, to keep it quick.)
    kwargs.update(
        max_reconstruction_time=max_reconstruction_time,
        continent_obstacle_features=None,
    )
    generate_passive_margin_distance_grids(
        age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)], **kwargs
    )
    # (Distinct, since measuring a task's memory, if the plan needs it, resolves the first.)
    assert sorted(set(times_measured)) == times


def test_distances_computed_in_worker_processes_equal_those_computed_here(
    monkeypatch,
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
    synthetic_age_grid_filename,
):
    from gplately.grids import distance_grids as distance_grids_module

    # One age grid per task, so two age grids make two tasks, one for each process.
    monkeypatch.setattr(distance_grids_module, "_MIN_AGE_GRIDS_PER_TASK", 1)
    kwargs = _distance_grids_kwargs(
        gplately_muller_reconstruction_files,
        gplately_muller_static_geometries,
        age_grid_filenames_and_times=[
            (synthetic_age_grid_filename, time) for time in (0.0, 1.0)
        ],
    )
    here = generate_passive_margin_distance_grids(nprocs=1, **kwargs)
    before = _child_pids()
    in_workers = generate_passive_margin_distance_grids(nprocs=2, **kwargs)
    # The workers were this call's own, and stopped with it.
    assert _worker_processes_left_running(before) == []

    assert list(in_workers) == list(here) == [0.0, 1.0]
    for time in here:
        np.testing.assert_array_equal(in_workers[time][2], here[time][2])


@pytest.mark.parametrize(
    "bad, message",
    [
        ({"nprocs": 0}, "nprocs must not be zero"),
        ({"nprocs": 1.5}, "nprocs must be an integer"),
        ({"max_memory_usage_in_gb": 0}, "max_memory_usage_in_gb"),
        ({"max_memory_usage_in_gb": float("nan")}, "max_memory_usage_in_gb"),
    ],
)
def test_parallel_options_are_checked_before_anything_is_loaded(bad, message):
    with pytest.raises((ValueError, TypeError), match=message):
        generate_passive_margin_distance_grids(
            rotation_model="unused.rot",
            proximity_features="unused.gpml",
            topological_features="unused.gpml",
            age_grid_filenames_and_times=[("unused.nc", 0.0)],
            **bad,
        )


def test_task_memory_is_measured_where_it_is_built(
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
    synthetic_age_grid_filename,
):
    from gplately.grids.distance_grids import _measure_task_memory

    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    coastlines, _, cobs = gplately_muller_static_geometries
    setup = {
        "rotation_model": rotation_model,
        "proximity_features": list(cobs),
        "topological_features": list(topology_features),
        "continent_obstacle_features": list(coastlines),
        "plate_boundary_obstacle_feature_types": [],
        "shortest_path_grid_subdivision_depth": 4,
        "distance_threshold_radians": None,
        "time_increment": 1,
        "max_reconstruction_time": None,
        "point_spacing": 2.0,
    }
    at_start, after_setup, held, step = _measure_task_memory(
        setup, synthetic_age_grid_filename, 0.0
    )
    assert 0 < at_start <= after_setup
    assert math.isfinite(held) and math.isfinite(step)


def test_measured_task_memory_allows_for_building_the_routing_grids(
    monkeypatch,
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
    synthetic_age_grid_filename,
):
    """Building a routing grid's obstacle and distance grids takes more memory for a while
    than they hold afterwards, which a measurement taken afterwards does not see: a share of
    what they hold is added for it."""
    from gplately.grids import distance_grids as distance_grids_module
    from gplately.utils import compute_resources

    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    coastlines, _, cobs = gplately_muller_static_geometries
    setup = {
        "rotation_model": rotation_model,
        "proximity_features": list(cobs),
        "topological_features": list(topology_features),
        "continent_obstacle_features": None,
        "plate_boundary_obstacle_feature_types": [],
        "shortest_path_grid_subdivision_depth": 3,
        "distance_threshold_radians": None,
        "time_increment": 1,
        "max_reconstruction_time": None,
        "point_spacing": 5.0,
    }
    # Each time the process's memory is read it has grown by 100 bytes.
    readings = iter(range(100, 10_000, 100))
    monkeypatch.setattr(
        compute_resources, "process_memory_bytes", lambda: next(readings)
    )
    at_start, after_setup, _, _ = distance_grids_module._measure_task_memory(
        setup, synthetic_age_grid_filename, 0.0
    )
    assert (at_start, after_setup) == (100, 200)

    # Routing: memory is read before the grids are built and after (100 bytes more), and
    # again for the whole set-up, to which the share of those 100 bytes is added.
    setup["continent_obstacle_features"] = list(coastlines)
    readings = iter(range(100, 10_000, 100))
    at_start, after_setup, _, _ = distance_grids_module._measure_task_memory(
        setup, synthetic_age_grid_filename, 0.0
    )
    share = distance_grids_module._ROUTING_GRID_BUILD_SHARE
    assert 0.3 < share < 1
    assert (at_start, after_setup) == (100, 400 + int(share * 100))


def test_worker_processes_are_given_absolute_age_grid_paths(
    monkeypatch,
    tmp_path,
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
    synthetic_age_grid_filename,
):
    """Workers keep the working directory they started in, which can since have changed."""
    import shutil

    from gplately.grids import distance_grids as distance_grids_module

    shutil.copy(synthetic_age_grid_filename, tmp_path / "age.nc")
    monkeypatch.chdir(tmp_path)
    given = []

    def fake_task(setup, age_grids):
        given.extend(filename for filename, _ in age_grids)
        num_points = _generate_input_points_grid(setup["point_spacing"])[2].size
        return [(f, t, np.full(num_points, np.nan)) for f, t in age_grids]

    monkeypatch.setattr(distance_grids_module, "_distance_task", fake_task)
    kwargs = _distance_grids_kwargs(
        gplately_muller_reconstruction_files,
        gplately_muller_static_geometries,
        nprocs=1,
    )
    generate_passive_margin_distance_grids(
        age_grid_filenames_and_times=[("age.nc", 0.0)], **kwargs
    )
    assert given == [str(tmp_path / "age.nc")]


@pytest.mark.parametrize(
    "bad, message",
    [
        ({"point_spacing_degrees": 0.0}, "point_spacing_degrees"),
        ({"buffer_and_gap_distance_kms": -1.0}, "buffer_and_gap_distance_kms"),
        ({"separation_distance_threshold_radians": -0.1}, "separation_distance"),
        ({"max_memory_usage_in_gb": -1}, "max_memory_usage_in_gb"),
        ({"nprocs": 0}, "nprocs must not be zero"),
    ],
)
def test_passive_margin_parameters_are_checked_before_any_contouring(
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
    bad,
    message,
):
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, continental_polygons, _ = gplately_muller_static_geometries
    with pytest.raises(ValueError, match=message):
        generate_passive_margins(
            rotation_model=rotation_model,
            continent_polygon_features=continental_polygons,
            topological_features=topology_features,
            times=[],
            **bad,
        )


@pytest.fixture
def gplately_caplog(caplog):
    """`caplog`, seeing the "gplately" logger, which does not propagate to the root logger."""
    gplately_logger = logging.getLogger("gplately")
    gplately_logger.addHandler(caplog.handler)
    try:
        yield caplog
    finally:
        gplately_logger.removeHandler(caplog.handler)


def test_passive_margins_run_in_fewer_processes_when_memory_is_short(
    monkeypatch,
    gplately_caplog,
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
):
    from gplately.grids import continent_contouring as continent_contouring_module

    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, continental_polygons, _ = gplately_muller_static_geometries
    contoured_here = []
    real_contour_chunk = continent_contouring_module._contour_chunk

    def recording_contour_chunk(setup, times):
        contoured_here.extend(times)
        return real_contour_chunk(setup, times)

    monkeypatch.setattr(
        continent_contouring_module, "_contour_chunk", recording_contour_chunk
    )
    # Too little memory for even one contouring process, so it runs here, in one, and says
    # it may not fit.
    with gplately_caplog.at_level("WARNING", logger="gplately"):
        generate_passive_margins(
            rotation_model=rotation_model,
            continent_polygon_features=continental_polygons,
            topological_features=topology_features,
            times=[0.0, 1.0],
            point_spacing_degrees=2.0,
            nprocs=4,
            max_memory_usage_in_gb=0.001,
        )
    assert contoured_here == [0.0, 1.0]
    assert "Contouring may exceed the memory limit" in gplately_caplog.text


def test_unwanted_continent_masks_are_not_sent_back(
    monkeypatch, gplately_muller_reconstruction_files, gplately_muller_static_geometries
):
    """Without continent masks (Step 2's contouring), none are reserved memory for, so none
    may come back from where the continents are contoured either."""
    from gplately.grids import continent_contouring as continent_contouring_module
    from gplately.grids.passive_margins import _generate_passive_margins

    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, continental_polygons, _ = gplately_muller_static_geometries
    sent_back = []
    real_contour_chunk = continent_contouring_module._contour_chunk

    def recording_contour_chunk(setup, times):
        results = real_contour_chunk(setup, times)
        sent_back.extend(mask for _, mask, _, _ in results)
        return results

    monkeypatch.setattr(
        continent_contouring_module, "_contour_chunk", recording_contour_chunk
    )
    common = dict(
        continent_polygon_features=continental_polygons,
        topological_features=topology_features,
        times=[0.0, 1.0],
        contouring_options={"point_spacing_degrees": 2.0},
        anchor_plate_id=0,
        time_step=1.0,
        output_directory=None,
        decimal_places_in_time=None,
        nprocs=1,
        max_memory_usage_in_gb=None,
    )
    result = _generate_passive_margins(rotation_model, continent_masks=False, **common)
    assert result["continent_masks"] == {}
    assert sent_back == [None, None]
    assert len(result["passive_margin_features"])

    sent_back.clear()
    result = _generate_passive_margins(rotation_model, **common)
    assert sorted(result["continent_masks"]) == [0.0, 1.0]
    assert all(mask is not None for mask in sent_back)


# -- How tasks are planned ------------------------------------------------------


def _plan(
    point_counts, max_workers, budget_gb, fixed_gb=0.5, held=126, step=700, **kwargs
):
    from gplately.grids.distance_grids import _plan_distance_tasks

    return _plan_distance_tasks(
        point_counts, max_workers, budget_gb * 1e9, fixed_gb * 1e9, held, step, **kwargs
    )


def test_one_process_takes_every_age_grid_in_one_task():
    """Nothing to balance between processes, so all the sharing there can be."""
    plan = _plan([125_000] * 101, max_workers=1, budget_gb=64)
    assert (plan.batch_size, plan.num_workers) == (101, 1)
    assert plan.fits


def test_several_processes_share_widely_only_when_none_is_left_idle():
    # Enough age grids for every process to get tasks of 10 or more: two tasks each, as in
    # the original. 101 age grids on 4 processes: 13 per task, 8 tasks.
    plan = _plan([125_000] * 101, max_workers=4, budget_gb=64)
    assert (plan.batch_size, plan.num_workers) == (13, 4)
    # Not enough (101 on 15 processes would leave 4 idle at 10 per task): one task each.
    plan = _plan([125_000] * 101, max_workers=15, budget_gb=64)
    assert (plan.batch_size, plan.num_workers) == (7, 15)
    # Fewer age grids than processes: one age grid each.
    plan = _plan([125_000] * 7, max_workers=15, budget_gb=64)
    assert (plan.batch_size, plan.num_workers) == (1, 7)


def test_too_little_memory_runs_fewer_processes_first():
    # 15 processes with 7 age grids each need about 0.7 GB apiece, and 3 GB fits four. Four
    # run, on tasks as big as still fit: 10 age grids (0.745 GB), not the 13 chosen for four
    # processes with memory to spare (0.79 GB, which only three fit).
    plan = _plan([125_000] * 101, max_workers=15, budget_gb=3.0)
    assert (plan.batch_size, plan.num_workers) == (10, 4)
    assert plan.fits


def test_too_little_memory_does_not_drop_to_one_process_when_several_fit():
    """Choosing the tasks again for each smaller number of processes made them bigger each
    time (two tasks per process), so that fewer and fewer fit: one process, with a very
    large task, where three fit."""
    # 251 age grids at 0.5 degrees on 8 processes, with 4 GB to spare (an 8 GB laptop):
    # 16 per task at 1.2 GB, of which three fit.
    plan = _plan(
        [156_000] * 251,
        max_workers=8,
        budget_gb=4.0,
        fixed_gb=0.6,
        held=200,
        step=1000,
        result_bytes_per_age_grid=8 * 721 * 361,
    )
    assert plan.fits
    assert plan.num_workers == 3
    # Tasks no smaller than those chosen for 8 processes, and each process has one.
    assert 16 <= plan.batch_size <= 42
    # With room for only one, it takes them all in one task if that fits ...
    plan = _plan([125_000] * 8, max_workers=8, budget_gb=1.0)
    assert (plan.batch_size, plan.num_workers) == (8, 1) and plan.fits
    # ... and with room for the 15, nothing changes.
    plan = _plan([125_000] * 101, max_workers=15, budget_gb=64)
    assert (plan.batch_size, plan.num_workers) == (7, 15)


def test_then_smaller_tasks_if_even_one_task_is_too_big():
    # Computing directly at 0.1 degrees: about 3.1 million ocean points per age grid.
    plan = _plan([3_100_000] * 30, max_workers=8, budget_gb=4.0)
    assert plan.num_workers == 1
    assert plan.batch_size < 10
    assert plan.fits


def test_a_plan_that_cannot_fit_says_so():
    plan = _plan([3_100_000] * 30, max_workers=8, budget_gb=1.0)
    assert (plan.batch_size, plan.num_workers) == (1, 1)
    assert not plan.fits


def test_each_age_grids_result_counts_twice_against_its_task():
    """Held by the process that computed it, then waiting in the main process."""
    without = _plan([100_000] * 20, max_workers=1, budget_gb=64)
    with_results = _plan(
        [100_000] * 20, max_workers=1, budget_gb=64, result_bytes_per_age_grid=52e6
    )
    assert with_results.task_bytes == pytest.approx(without.task_bytes + 2 * 20 * 52e6)


def test_grids_kept_for_the_caller_come_out_of_the_budget(monkeypatch):
    from gplately.grids import distance_grids as distance_grids_module
    from gplately.utils import compute_resources

    monkeypatch.setattr(compute_resources, "process_memory_bytes", lambda: 0)
    counts = [(f"age_{time}.nc", float(time), 1000) for time in range(101)]
    # 0.1 degree output grids: 6.5 million points, 52 MB each.
    output_points = 3601 * 1801

    def budget(kept):
        plan, _ = distance_grids_module._choose_distance_tasks(
            {}, counts, 1, 20.0, 1000, output_points, kept_output_grids=kept
        )
        return plan.budget_bytes

    assert budget(0) - budget(101) == pytest.approx(101 * 8 * output_points)


def test_memory_is_measured_only_when_it_might_limit_the_plan(monkeypatch):
    from gplately.grids import distance_grids as distance_grids_module
    from gplately.utils import compute_resources

    measured = []

    def fake_measure(setup, filename, time):
        measured.append(filename)
        # 0.4 GB of fixed cost; 120 and 650 bytes per point.
        return (1e9, 1.4e9, 120.0, 650.0)

    monkeypatch.setattr(distance_grids_module, "_measure_task_memory", fake_measure)
    monkeypatch.setattr(compute_resources, "process_memory_bytes", lambda: 0)
    counts = [(f"age_{time}.nc", float(time), 125_000) for time in range(30)]

    # Plenty of memory: the generous estimate does not limit the plan, so nothing is measured.
    plan, tasks = distance_grids_module._choose_distance_tasks(
        {}, counts, 1, 64.0, num_points=260_000, num_output_points=0
    )
    assert measured == []
    assert (plan.batch_size, len(tasks)) == (30, 1)

    # 1.5 GB: the generous estimate (2.5 GB per task) would not fit; measured, it does.
    plan, tasks = distance_grids_module._choose_distance_tasks(
        {}, counts, 1, 1.5, num_points=260_000, num_output_points=0
    )
    assert measured == ["age_0.nc"]
    assert plan.fits
    assert sum(len(task) for task in tasks) == 30
    assert [entry for task in tasks for entry in task] == [
        (filename, time) for filename, time, _ in counts
    ]


def test_a_deeper_routing_grid_is_counted_in_the_estimate(monkeypatch):
    """Each extra depth takes four times the memory, which a fixed estimate would miss: at
    depth 9 about 3 GB, more than the whole of the generous estimate for depth 6."""
    from gplately.grids import distance_grids as distance_grids_module
    from gplately.utils import compute_resources

    def routing(depth):
        return {
            "continent_obstacle_features": [],
            "shortest_path_grid_subdivision_depth": depth,
        }

    generous = distance_grids_module._generous_task_fixed_bytes
    default = distance_grids_module._GENEROUS_TASK_FIXED_BYTES
    assert generous({}) == generous(routing(6)) == generous(routing(2)) == default
    # Not routing, the depth is not used.
    assert generous({"shortest_path_grid_subdivision_depth": 9}) == default
    assert generous(routing(7)) > default
    assert generous(routing(9)) - default > 3e9

    measured = []

    def fake_measure(setup, filename, time):
        measured.append(setup["shortest_path_grid_subdivision_depth"])
        return (1e9, 1.4e9, 120.0, 650.0)

    monkeypatch.setattr(distance_grids_module, "_measure_task_memory", fake_measure)
    monkeypatch.setattr(compute_resources, "process_memory_bytes", lambda: 0)
    counts = [(f"age_{time}.nc", float(time), 125_000) for time in range(30)]
    # In 8 GB, the generous estimate fits at depth 6, so nothing is measured; at depth 9 it
    # does not, so a task is measured.
    for depth in (6, 9):
        distance_grids_module._choose_distance_tasks(
            routing(depth), counts, 1, 8.0, num_points=260_000, num_output_points=0
        )
    assert measured == [9]


def test_step_2_warns_when_even_one_age_grid_on_one_process_may_not_fit(
    monkeypatch, gplately_caplog
):
    from gplately.grids import distance_grids as distance_grids_module
    from gplately.utils import compute_resources

    monkeypatch.setattr(
        distance_grids_module,
        "_measure_task_memory",
        lambda setup, filename, time: (1e9, 1.4e9, 120.0, 650.0),
    )
    monkeypatch.setattr(compute_resources, "process_memory_bytes", lambda: 0)
    counts = [(f"age_{time}.nc", float(time), 125_000) for time in range(3)]
    plan, tasks = distance_grids_module._choose_distance_tasks(
        {}, counts, 1, 0.1, num_points=260_000, num_output_points=0
    )
    assert not plan.fits
    assert sum(len(task) for task in tasks) == 3
    assert "Step 2 may exceed the memory limit (0.1 GB)" in gplately_caplog.text


# -- What the process may use ---------------------------------------------------


def test_nprocs_counts_back_from_the_cpus_available():
    from gplately.utils.compute_resources import available_cpu_count, resolve_nprocs

    available = available_cpu_count()
    assert resolve_nprocs(3) == 3
    assert resolve_nprocs(np.int64(2)) == 2
    assert resolve_nprocs(-1) == available
    assert resolve_nprocs(-2) == max(1, available - 1)
    assert resolve_nprocs(-10_000) == 1
    with pytest.raises(ValueError):
        resolve_nprocs(0)
    for bad in (1.5, True, "2"):
        with pytest.raises(TypeError):
            resolve_nprocs(bad)


def test_a_cgroup_v2_limit_on_this_process_or_an_ancestor_applies(tmp_path):
    from gplately.utils.compute_resources import _cgroup_memory_limit_bytes

    proc_self_cgroup = tmp_path / "proc_self_cgroup"
    proc_self_cgroup.write_text("0::/slurm/job_1/step_0\n")
    root = tmp_path / "cgroup"
    (root / "slurm" / "job_1" / "step_0").mkdir(parents=True)
    (root / "slurm" / "job_1" / "step_0" / "memory.max").write_text("max\n")
    (root / "slurm" / "job_1" / "memory.max").write_text(f"{8 * 2**30}\n")
    (root / "memory.max").write_text("max\n")

    assert _cgroup_memory_limit_bytes(str(root), str(proc_self_cgroup)) == 8 * 2**30


def test_a_cgroup_v1_limit_applies_and_its_unlimited_value_does_not(tmp_path):
    from gplately.utils.compute_resources import _cgroup_memory_limit_bytes

    proc_self_cgroup = tmp_path / "proc_self_cgroup"
    proc_self_cgroup.write_text("7:cpu,cpuacct:/job\n5:memory:/job\n")
    root = tmp_path / "cgroup"
    (root / "memory" / "job").mkdir(parents=True)
    (root / "memory" / "job" / "memory.limit_in_bytes").write_text(f"{4 * 2**30}\n")
    (root / "memory" / "memory.limit_in_bytes").write_text("9223372036854771712\n")
    assert _cgroup_memory_limit_bytes(str(root), str(proc_self_cgroup)) == 4 * 2**30

    (root / "memory" / "job" / "memory.limit_in_bytes").write_text(
        "9223372036854771712\n"
    )
    assert _cgroup_memory_limit_bytes(str(root), str(proc_self_cgroup)) is None


def test_no_cgroups_means_no_cgroup_limit(tmp_path):
    from gplately.utils.compute_resources import _cgroup_memory_limit_bytes

    assert (
        _cgroup_memory_limit_bytes(
            str(tmp_path / "no-cgroup"), str(tmp_path / "no-proc-file")
        )
        is None
    )


@pytest.mark.parametrize(
    "environ, expected",
    [
        ({"SLURM_MEM_PER_NODE": "16000"}, 16000 * 2**20),
        ({"SLURM_MEM_PER_CPU": "2000", "SLURM_CPUS_ON_NODE": "8"}, 16000 * 2**20),
        ({"SLURM_MEM_PER_CPU": "2000"}, None),
        ({"SLURM_MEM_PER_NODE": "lots"}, None),
        # --mem=0: all of the node's memory, so no limit (not none at all).
        ({"SLURM_MEM_PER_NODE": "0"}, None),
        ({}, None),
    ],
)
def test_slurms_memory_allocation_is_read_from_its_environment(environ, expected):
    from gplately.utils.compute_resources import _slurm_memory_limit_bytes

    assert _slurm_memory_limit_bytes(environ) == expected


def test_the_memory_available_is_the_smallest_of_the_limits(tmp_path):
    import psutil

    from gplately.utils.compute_resources import available_memory_bytes

    physical = psutil.virtual_memory().total
    root = tmp_path / "cgroup"
    root.mkdir()
    # No cgroup listing for this process: only the root of the (fake) cgroup tree is read,
    # whatever this machine's own cgroups are.
    no_listing = str(tmp_path / "no-proc-self-cgroup")
    assert available_memory_bytes(str(root), {}, no_listing) == physical
    (root / "memory.max").write_text(f"{physical // 4}\n")
    assert available_memory_bytes(str(root), {}, no_listing) == physical // 4
    assert (
        available_memory_bytes(str(root), {"SLURM_MEM_PER_NODE": "1"}, no_listing)
        == 2**20
    )


# -- Contouring in parallel ------------------------------------------------------


def test_passive_margins_count_the_masks_they_keep_against_the_limit(
    monkeypatch, gplately_muller_reconstruction_files, gplately_muller_static_geometries
):
    from gplately.utils import compute_resources

    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, continental_polygons, _ = gplately_muller_static_geometries
    reserved = []

    class Stop(Exception):
        pass

    def record(max_memory_usage_in_gb, reserve_bytes=0):
        reserved.append(reserve_bytes)
        raise Stop

    monkeypatch.setattr(compute_resources, "memory_limit_and_budget_bytes", record)
    with pytest.raises(Stop):
        generate_passive_margins(
            rotation_model=rotation_model,
            continent_polygon_features=continental_polygons,
            topological_features=topology_features,
            times=[0.0, 1.0, 2.0],
            point_spacing_degrees=2.0,
        )
    # One byte per point of the 2-degree grid, per time.
    assert reserved == [181 * 91 * 3]


def test_passive_margins_contoured_in_worker_processes_equal_those_contoured_here(
    gplately_muller_reconstruction_files, gplately_muller_static_geometries
):
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, continental_polygons, _ = gplately_muller_static_geometries
    kwargs = dict(
        rotation_model=rotation_model,
        continent_polygon_features=continental_polygons,
        topological_features=topology_features,
        times=[0.0, 1.0, 2.0],
        point_spacing_degrees=2.0,
    )
    here = generate_passive_margins(nprocs=1, **kwargs)
    before = _child_pids()
    in_workers = generate_passive_margins(nprocs=2, **kwargs)
    assert _worker_processes_left_running(before) == []

    for key in ("continent_contour_features", "passive_margin_features"):
        here_features, worker_features = list(here[key]), list(in_workers[key])
        assert len(here_features) == len(worker_features) > 0
        for a, b in zip(here_features, worker_features):
            assert a.get_valid_time() == b.get_valid_time()
            assert list(a.get_geometry().to_lat_lon_list()) == list(
                b.get_geometry().to_lat_lon_list()
            )
    assert list(in_workers["continent_masks"]) == [0.0, 1.0, 2.0]
    for time, mask in here["continent_masks"].items():
        np.testing.assert_array_equal(in_workers["continent_masks"][time], mask)


def test_generate_distance_grids_with_continent_obstacles(
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
    synthetic_age_grid_filename,
):
    # Routing around continents should never produce a *shorter* path than a great-circle
    # line, on average -- some individual grid points can come out slightly shorter due to
    # the underlying grid's node-interpolation smoothing (see gplately.lib.shortest_path),
    # but the aggregate effect across many points should be unambiguously non-negative, and
    # at least some points (where a great-circle line cuts through land) should come out
    # meaningfully longer.
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    coastlines, _, cobs = gplately_muller_static_geometries

    age_grid_filenames_and_times = [(synthetic_age_grid_filename, 0.0)]
    common_kwargs = dict(
        rotation_model=rotation_model,
        proximity_features=cobs,
        topological_features=topology_features,
        age_grid_filenames_and_times=age_grid_filenames_and_times,
        grid_spacing=10.0,
        time_increment=1,
        max_reconstruction_time=5,
        clamp_distance_km=None,
    )

    great_circle_grids = generate_passive_margin_distance_grids(**common_kwargs)
    routed_grids = generate_passive_margin_distance_grids(
        continent_obstacle_features=coastlines,
        shortest_path_grid_subdivision_depth=5,
        **common_kwargs,
    )

    _, _, great_circle_grid = great_circle_grids[0.0]
    _, _, routed_grid = routed_grids[0.0]

    finite = np.isfinite(great_circle_grid) & np.isfinite(routed_grid)
    assert finite.any()
    diff = routed_grid[finite] - great_circle_grid[finite]

    assert diff.mean() >= 0.0
    assert diff.max() > 20.0  # at least one point should show real routing effect


def test_generate_distance_grids_output_directory(
    tmp_path,
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
    synthetic_age_grid_filename,
):
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, _, cobs = gplately_muller_static_geometries
    age_grid_filenames_and_times = [(synthetic_age_grid_filename, 0.0)]
    output_dir = tmp_path / "distances"

    generate_passive_margin_distance_grids(
        rotation_model=rotation_model,
        proximity_features=cobs,
        topological_features=topology_features,
        age_grid_filenames_and_times=age_grid_filenames_and_times,
        grid_spacing=10.0,
        time_increment=1,
        max_reconstruction_time=5,
        output_directory=str(output_dir),
    )

    assert (output_dir / "mean_distance_10.0d_0.0.nc").is_file()
    # On the points of every other grid the workflow writes (see
    # test_grids_are_registered_as_the_original_workflows_were).
    lon_1d, lat_1d, _, _ = _generate_input_points_grid(10.0)
    _, lon, lat = gplately.read_netcdf_grid(
        str(output_dir / "mean_distance_10.0d_0.0.nc"), return_grids=True
    )
    np.testing.assert_array_equal(lon, lon_1d)
    np.testing.assert_array_equal(lat, lat_1d)


def test_generate_sediment_thickness_grids(
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
    synthetic_age_grid_filename,
):
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, _, cobs = gplately_muller_static_geometries
    age_grid_filenames_and_times = [(synthetic_age_grid_filename, 0.0)]

    distance_grids = generate_passive_margin_distance_grids(
        rotation_model=rotation_model,
        proximity_features=cobs,
        topological_features=topology_features,
        age_grid_filenames_and_times=age_grid_filenames_and_times,
        grid_spacing=10.0,
        time_increment=1,
        max_reconstruction_time=5,
        clamp_distance_km=3000.0,
    )

    sediment_grids = generate_sediment_thickness_grids(
        age_grid_filenames_and_times, distance_grids
    )

    dist_lon, dist_lat, _ = distance_grids[0.0]
    lon, lat, thickness = sediment_grids[0.0]
    np.testing.assert_array_equal(lon, dist_lon)
    np.testing.assert_array_equal(lat, dist_lat)

    finite = np.isfinite(thickness)
    assert finite.any()
    assert np.all(thickness[finite] > 0.0)


def test_generate_sediment_thickness_grids_missing_time_raises():
    with pytest.raises(KeyError):
        generate_sediment_thickness_grids(
            [("does-not-matter.nc", 0.0)],
            distance_grids={},  # no entry for time 0.0
        )


# =============================================================================
# Grid registration
# =============================================================================


def test_grids_are_registered_as_the_original_workflows_were(
    tmp_path, synthetic_age_grid_filename
):
    """Gridline-registered, from -180 to 180 and from -90 to 90 degrees, each value at its
    point, as the original workflows' GMT xyz2grd output was. GMT no longer writes them, so
    this is what keeps the port's grids where theirs were.
    """
    lon_1d, lat_1d, _, _ = _generate_input_points_grid(10.0)
    # Not symmetric in either direction, so a flip or a transpose cannot go unnoticed.
    ramp = 100.0 * np.arange(lat_1d.size)[:, np.newaxis] + np.arange(lon_1d.size)

    path = str(tmp_path / "ramp.nc")
    gplately.write_netcdf_grid(path, ramp)
    with netCDF4.Dataset(path) as cdf:
        np.testing.assert_array_equal(cdf["lon"][:], lon_1d)
        np.testing.assert_array_equal(cdf["lat"][:], lat_1d)
        assert cdf["z"].dimensions == ("lat", "lon")
        np.testing.assert_array_equal(cdf["z"][:], ramp)

    grid, lon, lat = gplately.read_netcdf_grid(path, return_grids=True)
    np.testing.assert_array_equal(lon, lon_1d)
    np.testing.assert_array_equal(lat, lat_1d)
    # Each value is sampled back at its own point, poles and the antimeridian included.
    rows, columns = np.meshgrid(
        [0, 1, lat_1d.size // 2, lat_1d.size - 1], [0, 7, lon_1d.size - 1]
    )
    np.testing.assert_allclose(
        gplately.grids.sample_grid(lon_1d[columns], lat_1d[rows], grid),
        ramp[rows, columns],
        rtol=1e-12,
    )

    # And the grids the workflow writes are on those points.
    generate_paleobathymetry_grids(
        rotation_model=None,
        age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
        grid_spacing=10.0,
        distance_grids=_flat_distance_grids([0.0]),
        output_directory=str(tmp_path / "output"),
    )
    written = sorted((tmp_path / "output").rglob("*.nc"))
    assert len(written) == 2  # Steps 3 and 4 (Step 2's were given)
    for filename in written:
        _, lon, lat = gplately.read_netcdf_grid(str(filename), return_grids=True)
        np.testing.assert_array_equal(lon, lon_1d)
        np.testing.assert_array_equal(lat, lat_1d)


# =============================================================================
# Age grids stored with descending latitude
# =============================================================================


def _write_age_grid_verbatim(path, lon, lat, age):
    """Write an age grid to netCDF with its coordinate order exactly as given.

    ``gplately.write_netcdf_grid()`` always writes latitude ascending, so it cannot
    produce the north-up (descending latitude) grids that GDAL writes -- and therefore
    that any GeoTIFF or GIS round-trip produces. These tests need both orders, so they
    write the netCDF directly.
    """
    with netCDF4.Dataset(str(path), "w") as cdf:
        cdf.createDimension("lon", len(lon))
        cdf.createDimension("lat", len(lat))
        cdf_lon = cdf.createVariable("lon", "f8", ("lon",))
        cdf_lat = cdf.createVariable("lat", "f8", ("lat",))
        cdf_z = cdf.createVariable("z", "f4", ("lat", "lon"), fill_value=np.nan)
        cdf_lon.units = "degrees_east"
        cdf_lat.units = "degrees_north"
        cdf_lon[:] = np.asarray(lon)
        cdf_lat[:] = np.asarray(lat)
        cdf_z[:, :] = np.asarray(age)
    return str(path)


@pytest.fixture(scope="module")
def latitude_ordered_age_grids(tmp_path_factory):
    """The same synthetic age field written twice: latitude ascending, then descending.

    The field increases monotonically from south to north, so reading one as though it
    were the other mirrors every row rather than leaving the result unchanged.

    The field has no NaNs on purpose. ``sample_grid()`` interpolates with
    ``scipy.ndimage.map_coordinates(order=1)``, which blends row *i* with row *i+1* even
    at an exact node; since ``0 * NaN`` is ``NaN``, every NaN spreads one row towards the
    start of the array. That direction is south in an ascending grid and north in a
    descending one, so a masked region is never flip-invariant and would mask the
    geometric property being tested here.
    """
    lon = np.linspace(-180.0, 180.0, 37)  # 10 degree spacing
    lat = np.linspace(-90.0, 90.0, 19)
    _, lat_2d = np.meshgrid(lon, lat)

    age = (lat_2d + 90.0) / 4.0  # 0-45 Ma, increasing from south to north

    directory = tmp_path_factory.mktemp("latitude_order")
    ascending = _write_age_grid_verbatim(
        directory / "age_ascending_0Ma.nc", lon, lat, age
    )
    descending = _write_age_grid_verbatim(
        directory / "age_descending_0Ma.nc", lon, lat[::-1], age[::-1, :]
    )
    return ascending, descending


def test_descending_latitude_age_grid_stays_descending(latitude_ordered_age_grids):
    """The fixture must really give us two different storage orders.

    ``read_netcdf_grid()`` re-sorts latitude only when it also has to realign longitudes
    from 0-360, which these grids do not need, so the descending file comes back
    descending. Without this the tests below could pass vacuously.
    """
    ascending, descending = latitude_ordered_age_grids

    age_up, _, lat_up = gplately.read_netcdf_grid(ascending, return_grids=True)
    age_down, _, lat_down = gplately.read_netcdf_grid(descending, return_grids=True)

    assert lat_up[0] < lat_up[-1]
    assert lat_down[0] > lat_down[-1]
    # The same field, just stored the other way up.
    np.testing.assert_array_equal(lat_down, lat_up[::-1])
    np.testing.assert_array_equal(age_down, age_up[::-1, :])


# =============================================================================
# Refusing inputs that produce plausible but wrong numbers
# =============================================================================


def _feature_with_geometry(geometry, name):
    feature = pygplates.Feature()
    feature.set_geometry(geometry)
    feature.set_name(name)
    return feature


def test_proximity_polylines_are_accepted():
    _check_proximity_features(
        [
            _feature_with_geometry(
                pygplates.PolylineOnSphere([(0, 0), (0, 10), (10, 10)]), "a margin"
            )
        ]
    )


def test_proximity_polygons_are_refused():
    """A continent-ocean boundary polygon wraps active margins as well as passive ones.

    Plate models ship exactly such polygons under the name "COBs", so this is the easy
    mistake to make, and it yields a plausible grid of wrong numbers rather than an error.
    """
    polygon = _feature_with_geometry(
        pygplates.PolygonOnSphere([(0, 0), (0, 10), (10, 10)]), "Africa COB"
    )
    with pytest.raises(ValueError, match="polygon"):
        _check_proximity_features([polygon])
    with pytest.raises(ValueError, match="Africa COB"):
        _check_proximity_features([polygon])


def test_empty_proximity_features_are_refused():
    """Nothing to measure to means every point reports half the Earth's circumference.

    Reachable through a proximity_feature_types filter that matches nothing, which produces
    a full grid of ~20,000 km rather than an error.
    """
    with pytest.raises(ValueError, match="empty"):
        _check_proximity_features([])

    # The reachable way to get here: a feature-type filter that matches nothing.
    with pytest.raises(ValueError, match="gpml:PassiveContinentalBoundary"):
        _check_proximity_features([], ["gpml:PassiveContinentalBoundary"])


def test_cli_skips_times_whose_distance_grid_was_never_written(monkeypatch, tmp_path):
    """'generate-distance-grids' writes nothing for an age grid it skipped.

    One absent file is that skip, and the remaining times should still be processed; all of
    them absent means the directory or the naming options are wrong, which is an error.
    """
    times = [0.0, 1.0]
    monkeypatch.setattr(
        sediment_grids_cmd,
        "_resolve_age_grid_filenames_and_times",
        lambda args: ([("unused.nc", time) for time in times], None),
    )
    captured = {}
    monkeypatch.setattr(
        sediment_grids_cmd,
        "generate_sediment_thickness_grids",
        lambda pairs, distance_grids, **kwargs: captured.update(
            pairs=pairs, distance_grids=distance_grids
        ),
    )

    args = argparse.Namespace(
        distance_grids_dir=str(tmp_path),
        grid_spacing=0.5,
        output_dir=str(tmp_path),
        decimal_places_in_time=None,
    )

    # Nothing written at all: that is a mistake, not a skip.
    with pytest.raises(Exception, match="No distance grids found"):
        sediment_grids_cmd._run_generate_sediment_grids(args)

    # Only 1 Ma written: 0 Ma was skipped upstream, so carry on with what exists.
    (tmp_path / distance_grid_filename(0.5, 1.0, 1)).write_text("")
    sediment_grids_cmd._run_generate_sediment_grids(args)
    assert [time for _, time in captured["pairs"]] == [1.0]
    assert sorted(captured["distance_grids"]) == [1.0]


def test_cli_does_not_take_proximity_features_from_the_plate_model():
    """The plate model's COBs layer must not be used: the library's default is, instead."""
    layers = []

    class PlateModelWithCOBs:
        def get_rotation_model(self):
            return ["rotations.rot"]

        def get_layer(self, name, return_none_if_not_exist=False):
            layers.append(name)
            return [f"{name.lower()}.gpml"]

    args = argparse.Namespace(
        rotation_filenames=None, topology_filenames=None, proximity_filenames=[]
    )
    _, _, proximity_files = (
        distance_grids_cmd._resolve_rotation_topology_proximity_files(
            args, PlateModelWithCOBs()
        )
    )
    # None: the library's default, the passive-margin line segments GPlately ships.
    assert proximity_files is None
    assert "COBs" not in layers


@pytest.mark.parametrize(
    "continents_args, expected_continent_files",
    [
        # From the plate model: its separate Cratons layer is merged in.
        ([], ["continentalpolygons.gpml", "cratons.gpml"]),
        # Given with --continents-to-contour: used as they are, even though -m supplies
        # the rest.
        (["--continents-to-contour", "mine.gpml"], ["mine.gpml"]),
    ],
)
def test_passive_margins_cli_merges_cratons_only_into_the_models_continents(
    monkeypatch, continents_args, expected_continent_files
):
    class PlateModelWithCratons:
        def get_rotation_model(self):
            return ["rotations.rot"]

        def get_layer(self, name, return_none_if_not_exist=False):
            return [f"{name.lower()}.gpml"]

        def get_avail_layers(self):
            return ["Rotations", "Topologies", "ContinentalPolygons", "Cratons"]

    class FakePlateModelManager:
        def get_model(self, model_name, data_dir=None):
            return PlateModelWithCratons()

    captured = {}
    monkeypatch.setattr(common_args_cmd, "PlateModelManager", FakePlateModelManager)
    monkeypatch.setattr(
        passive_margins_cmd,
        "_generate_passive_margins",
        lambda **kwargs: captured.update(kwargs),
    )

    parser = _build_subparser(passive_margins_cmd.add_parser)
    args = parser.parse_args(
        ["generate-passive-margins", "outdir", "-m", "some-model", *continents_args]
    )
    args.func(args)

    assert captured["continent_polygon_features"] == expected_continent_files
    assert (captured["nprocs"], captured["max_memory_usage_in_gb"]) == (-2, None)
    # Written, not kept to be returned: the command returns nothing.
    assert captured["keep_continent_masks"] is False
    assert captured["contouring_options"] == {
        "point_spacing_degrees": 0.25,
        "area_threshold_square_kms": 0.0,
        "exclusion_area_threshold_square_kms": 800000.0,
        "max_distance_of_subduction_from_active_margin_kms": 500.0,
    }


def test_an_all_nan_age_grid_produces_no_output(
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
    tmp_path,
):
    """An age grid with nothing usable in it used to write a grid of NaN.

    A file full of NaN is indistinguishable from a real result until something reads it, so
    the original workflow warns and moves on instead.
    """
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, _, cobs = gplately_muller_static_geometries

    empty_age_grid = str(tmp_path / "all_nan_0Ma.nc")
    gplately.write_netcdf_grid(empty_age_grid, np.full((19, 37), np.nan))

    results = generate_passive_margin_distance_grids(
        rotation_model=rotation_model,
        proximity_features=cobs,
        topological_features=topology_features,
        age_grid_filenames_and_times=[(empty_age_grid, 0.0)],
        grid_spacing=10.0,
        max_reconstruction_time=3,
        output_directory=str(tmp_path),
    )

    assert results == {}
    assert list(tmp_path.glob("mean_distance_*.nc")) == []


def test_adjacent_time_slices_do_not_overlap(
    gplately_muller_reconstruction_files, gplately_muller_static_geometries
):
    """Each slice's features must end just before the next slice's begin.

    Without the epsilon both slices are valid at the instant they share, and GPlates draws
    two sets of margins on top of each other at every interval boundary.
    """
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, continental_polygons, _ = gplately_muller_static_geometries
    time_step = 1.0

    result = generate_passive_margins(
        rotation_model=rotation_model,
        continent_polygon_features=continental_polygons,
        topological_features=topology_features,
        times=[0.0, time_step],
        point_spacing_degrees=4.0,
        time_step=time_step,
    )

    valid_times = [
        feature.get_valid_time() for feature in result["continent_contour_features"]
    ]
    boundary = 0.0 + 0.5 * time_step  # shared by the 0 Ma and 1 Ma slices
    valid_at_boundary = [
        (begin, end) for begin, end in valid_times if end <= boundary <= begin
    ]
    # Exactly one slice may claim the boundary instant, never both -- and at least one
    # feature must reach it, or this would pass simply by finding no features.
    assert valid_at_boundary
    assert all(
        math.isclose(end, boundary, rel_tol=0, abs_tol=1e-9)
        for begin, end in valid_at_boundary
    ), valid_at_boundary
    assert _VALID_TIME_EPSILON > 0


# =============================================================================
# Output time step vs reconstruction time increment
# =============================================================================


def test_uniform_time_step_recovers_the_output_spacing():
    assert uniform_time_step([0.0, 10.0, 20.0]) == 10.0
    assert uniform_time_step([0.0, 0.5, 1.0]) == 0.5
    assert uniform_time_step([20.0, 0.0, 10.0]) == 10.0  # order must not matter
    assert uniform_time_step([5.0]) == 1.0  # one time: any positive increment will do


def test_uniform_time_step_rejects_uneven_times():
    """pyBacktrack takes one increment, so uneven times cannot be honoured silently."""
    with pytest.raises(ValueError, match="evenly spaced"):
        uniform_time_step([0.0, 10.0, 25.0])


def test_time_increment_must_divide_the_output_times():
    """Each age grid's walk starts at its time snapped up to a multiple of the increment.

    That snapping is what puts every age grid on one shared grid of times, so it stays --
    but a time that is not a multiple of the increment is then reconstructed from the wrong
    starting time, which has to be refused rather than silently tolerated.
    """
    check_time_increment_covers_times([0.0, 1.0, 2.0], 1.0)
    check_time_increment_covers_times([0.0, 0.5, 1.0], 0.5)
    check_time_increment_covers_times([0.0, 10.0, 20.0], 2.0)

    with pytest.raises(ValueError, match="not a multiple of"):
        check_time_increment_covers_times([0.0, 0.5, 1.0], 1.0)


@pytest.mark.parametrize("bad", [0, -1.0])
def test_time_increment_must_be_positive(bad):
    """0 used to surface as a bare ZeroDivisionError, and a negative walked backwards."""
    with pytest.raises(ValueError, match="must be positive"):
        check_time_increment_covers_times([0.0, 1.0], bad)


def test_times_from_a_fractional_step_snap_to_themselves():
    """Accumulated float error must not push a valid time up onto the next increment.

    The times a fractional step produces are not exact: 0 + 3 * 0.1 is
    0.30000000000000004, and 0.30000000000000004 / 0.1 is 3.0000000000000004, which a plain
    ceil() sends to 4 -- reconstructing a 0.3 Ma grid from 0.4 Ma. The validator and the
    snap share one rule so that every time the validator accepts maps to itself.
    """
    times = [i * 0.1 for i in range(11)]
    assert repr(times[3]) == "0.30000000000000004"  # the case this guards

    check_time_increment_covers_times(times, 0.1)
    for time in times:
        snapped = time_index_at_or_after(time, 0.1) * 0.1
        assert math.isclose(snapped, time, rel_tol=1e-9, abs_tol=1e-9)

    # A time genuinely off the grid still snaps forward, as it must.
    assert time_index_at_or_after(0.35, 0.1) == 4


@pytest.mark.parametrize(
    "missing",
    ["output_directory", "static_polygon_filename", "present_day_age_grid_filename"],
)
def test_step_5_prerequisites_checked_before_steps_1_to_4(
    synthetic_age_grid_filename, missing
):
    """These used to be checked at the end, after the whole pipeline had already run."""
    kwargs = dict(
        rotation_model="does-not-exist.rot",
        proximity_features="does-not-exist.gpml",
        topological_features="does-not-exist.gpml",
        age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
        output_directory="unused",
        pybacktrack=True,
        static_polygon_filename="does-not-exist.gpml",
        present_day_age_grid_filename=synthetic_age_grid_filename,
    )
    kwargs[missing] = None

    with pytest.raises(ValueError, match=missing):
        generate_paleobathymetry_grids(**kwargs)


def test_distance_grids_validate_before_opening_any_file():
    """The check has to precede the rotation/topology file loading, not follow it.

    Every filename here is nonexistent, so anything other than the ValueError below means
    the validation happened too late to be useful.
    """
    with pytest.raises(ValueError, match="not a multiple of"):
        generate_passive_margin_distance_grids(
            rotation_model="does-not-exist.rot",
            proximity_features="does-not-exist.gpml",
            topological_features="does-not-exist.gpml",
            age_grid_filenames_and_times=[("does-not-exist.nc", 0.5)],
            time_increment=1,
        )


def test_uneven_times_rejected_before_steps_1_to_4_run(synthetic_age_grid_filename):
    """Step 5 cannot express uneven times, and saying so afterwards is no use."""
    with pytest.raises(ValueError, match="evenly spaced"):
        generate_paleobathymetry_grids(
            rotation_model="does-not-exist.rot",
            proximity_features="does-not-exist.gpml",
            topological_features="does-not-exist.gpml",
            age_grid_filenames_and_times=[
                (synthetic_age_grid_filename, time) for time in (0.0, 10.0, 25.0)
            ],
            output_directory="unused",
            pybacktrack=True,
            static_polygon_filename="does-not-exist.gpml",
            present_day_age_grid_filename=synthetic_age_grid_filename,
        )


@requires_pybacktrack
def test_pybacktrack_gets_the_output_step_not_the_reconstruction_increment(
    monkeypatch, synthetic_age_grid_filename, tmp_path
):
    """Step 5's increment is the spacing of the grids Steps 1-4 wrote.

    It used to be handed Step 2's reconstruction increment. With output every 10 Myr and
    the default 1 Myr reconstruction increment, pyBacktrack generated 0, 1, 2 ... 20 Ma and
    went looking for paleobathymetry_1Ma.nc -- files Step 4 never wrote.
    """
    from gplately.grids import paleobathymetry as paleobathymetry_module

    lon = np.linspace(-180.0, 180.0, 37)
    lat = np.linspace(-90.0, 90.0, 19)
    times = [0.0, 10.0, 20.0]
    captured = {}

    def fake_distance_grids(rotation_model, *, age_grid_filenames_and_times, **kwargs):
        for filename, time in age_grid_filenames_and_times:
            yield filename, time, lon, lat, np.full((lat.size, lon.size), 500.0), None

    monkeypatch.setattr(
        paleobathymetry_module,
        "_distance_grids",
        lambda *args, **kwargs: ([], fake_distance_grids(*args, **kwargs)),
    )
    monkeypatch.setattr(
        paleobathymetry_module,
        "merge_pybacktrack_paleobathymetry",
        lambda **kwargs: captured.update(kwargs),
    )

    generate_paleobathymetry_grids(
        rotation_model="rotations.rot",
        proximity_features="cobs.gpml",
        topological_features="topologies.gpml",
        age_grid_filenames_and_times=[
            (synthetic_age_grid_filename, time) for time in times
        ],
        time_increment=1,
        output_directory=str(tmp_path),
        pybacktrack=True,
        static_polygon_filename="static_polygons.gpml",
        present_day_age_grid_filename=synthetic_age_grid_filename,
        max_memory_usage_in_gb=10_000,
    )

    assert captured["time_step"] == 10.0
    assert captured["oldest_time"] == 20.0
    assert captured["youngest_time"] == 0.0
    # The same memory limit as Steps 1-4 ...
    assert captured["max_memory_usage_in_gb"] == 10_000
    # ... and at most as many processes as nprocs (all CPUs but one, by default), as Step 2 ...
    assert captured["use_all_cpus"] == -2

    # ... unless pybacktrack_kwargs says otherwise.
    generate_paleobathymetry_grids(
        rotation_model="rotations.rot",
        proximity_features="cobs.gpml",
        topological_features="topologies.gpml",
        age_grid_filenames_and_times=[
            (synthetic_age_grid_filename, time) for time in times
        ],
        output_directory=str(tmp_path),
        pybacktrack=True,
        static_polygon_filename="static_polygons.gpml",
        present_day_age_grid_filename=synthetic_age_grid_filename,
        pybacktrack_kwargs={"use_all_cpus": 2},
        max_memory_usage_in_gb=10_000,
    )
    assert captured["use_all_cpus"] == 2
    assert captured["max_memory_usage_in_gb"] == 10_000


# -----------------------------------------------------------------------------
# Step 5 in chunks of times, within the memory limit
# -----------------------------------------------------------------------------


_TIMES_0_TO_100 = [float(time) for time in range(101)]


def test_step_5_takes_every_time_in_one_call_when_memory_allows():
    from gplately.grids.pybacktrack_paleobathymetry import _plan_pybacktrack_calls

    chunks, workers, fits = _plan_pybacktrack_calls(
        _TIMES_0_TO_100, 0.5, 8, budget_bytes=64e9, available_cpus=8
    )
    assert (chunks, workers, fits) == ([_TIMES_0_TO_100], 8, True)


def test_step_5_trades_times_per_call_for_workers_where_that_finishes_sooner():
    from gplately.grids.pybacktrack_paleobathymetry import _plan_pybacktrack_calls

    # 0.1 degrees, 0-100 Ma, on a machine with 15 CPUs and room for many times per call.
    chunks, workers, fits = _plan_pybacktrack_calls(
        _TIMES_0_TO_100, 0.1, 15, budget_bytes=24e9, available_cpus=15
    )
    assert fits and workers > 10
    # With less, still several workers on fewer times per call, rather than one process on
    # more: each call repeats pyBacktrack's setup, but one process backtracks far slower.
    fewer_chunks, fewer_workers, fewer_fits = _plan_pybacktrack_calls(
        _TIMES_0_TO_100, 0.1, 15, budget_bytes=11e9, available_cpus=15
    )
    assert fewer_fits
    assert 1 < fewer_workers
    assert len(fewer_chunks) > len(chunks)


def test_step_5_chunks_take_the_times_in_order_and_more_of_the_older_ones():
    from gplately.grids.pybacktrack_paleobathymetry import _plan_pybacktrack_calls

    chunks, _, _ = _plan_pybacktrack_calls(
        _TIMES_0_TO_100, 0.1, 15, budget_bytes=24e9, available_cpus=15
    )
    assert [time for chunk in chunks for time in chunk] == _TIMES_0_TO_100
    # Fewer points at older times (ocean floor younger than the time is gone), so a call
    # holds more of them; the last may be a remainder.
    sizes = [len(chunk) for chunk in chunks[:-1]]
    assert sizes == sorted(sizes) and sizes[0] < sizes[-1]


def test_pybacktracks_points_drop_with_time_as_measured():
    from gplately.grids.pybacktrack_paleobathymetry import _pybacktrack_point_share

    # With pyBacktrack 1.5.0 and Muller et al. (2019): 0.9% fewer per Myr measured near 0 Ma,
    # and on average over 0-100 Ma the 0.6-0.7 of the 0 Ma count that the memory measured for
    # a whole 0-100 Ma run implies.
    assert _pybacktrack_point_share(0.0) == 1.0
    assert 1 - _pybacktrack_point_share(1.0) == pytest.approx(0.009, abs=0.002)
    average = sum(map(_pybacktrack_point_share, _TIMES_0_TO_100)) / 101
    assert 0.6 <= average <= 0.7
    # Only continental points remain once the time is older than all ocean floor.
    assert _pybacktrack_point_share(300.0) == pytest.approx(0.2)


def test_step_5_uses_no_more_workers_than_there_are_cpus():
    from gplately.grids.pybacktrack_paleobathymetry import _plan_pybacktrack_calls

    _, workers, _ = _plan_pybacktrack_calls(
        _TIMES_0_TO_100, 0.1, 32, budget_bytes=24e9, available_cpus=8
    )
    assert workers <= 8


def test_step_5_uses_one_process_when_workers_leave_no_room():
    from gplately.grids.pybacktrack_paleobathymetry import _plan_pybacktrack_calls

    chunks, workers, fits = _plan_pybacktrack_calls(
        _TIMES_0_TO_100, 0.1, 8, budget_bytes=4e9, available_cpus=8
    )
    assert (workers, fits) == (1, True)
    assert max(len(chunk) for chunk in chunks) < 10


def test_step_5_says_when_not_even_one_time_fits():
    from gplately.grids.pybacktrack_paleobathymetry import _plan_pybacktrack_calls

    chunks, workers, fits = _plan_pybacktrack_calls(
        _TIMES_0_TO_100, 0.1, 30, budget_bytes=1e9, available_cpus=30
    )
    assert (workers, fits) == (1, False)
    assert chunks == [[time] for time in _TIMES_0_TO_100]


class _FakePyBacktrack:
    """Records the times of each call that would have gone to pyBacktrack."""

    def __init__(self, monkeypatch):
        from gplately.grids import pybacktrack_paleobathymetry as module

        self.calls = []

        def record(output_file_prefix, **kwargs):
            self.calls.append(
                (
                    kwargs["youngest_time"],
                    kwargs["oldest_time"],
                    kwargs["time_increment"],
                    kwargs["use_all_cpus"],
                )
            )

        def record_in_worker(
            function, output_file_prefix, processes_sharing_cpus, **kwargs
        ):
            assert processes_sharing_cpus == (kwargs["use_all_cpus"] or 1)
            record(output_file_prefix, **kwargs)

        self.reconstruct_paleo_bathymetry_grids = record
        monkeypatch.setattr(module, "_import_pybacktrack", lambda: self)
        monkeypatch.setattr(module, "_call_in_worker_process", record_in_worker)


@functools.lru_cache(maxsize=None)
def _global_age_grid_filename():
    """A (coarse) global age grid, for Step 5's present-day age grid where pyBacktrack is
    faked: Step 5 checks, before it calls pyBacktrack, that it is there and global."""
    directory = tempfile.mkdtemp(prefix="gplately-test-age-grid-")
    atexit.register(shutil.rmtree, directory, ignore_errors=True)
    age_grid_filename = os.path.join(directory, "age_0Ma.nc")
    gplately.write_netcdf_grid(age_grid_filename, np.full((19, 37), 10.0))
    return age_grid_filename


def _merge_with_fake_pybacktrack(**kwargs):
    kwargs.setdefault("present_day_age_grid_filename", _global_age_grid_filename())
    return merge_pybacktrack_paleobathymetry(
        output_file_prefix="out/paleobathymetry_${time}Ma.nc",
        merge_paleobathymetry_filename_format="paleobathymetry_${time}Ma.nc",
        rotation_filenames="rotations.rot",
        static_polygon_filename="static_polygons.gpml",
        **kwargs,
    )


def test_step_5_points_time_increment_to_time_step():
    """time_increment (pyBacktrack's name for the spacing of the times, and this function's
    until it was renamed before release) would otherwise be taken as a pyBacktrack argument
    this function sets itself."""
    with pytest.raises(TypeError, match="takes the spacing of the times as time_step"):
        _merge_with_fake_pybacktrack(
            grid_spacing_degrees=0.5,
            youngest_time=0.0,
            oldest_time=10.0,
            time_increment=5,
        )


def test_pybacktrack_is_called_on_consecutive_chunks_of_the_times(monkeypatch):
    from gplately.grids import pybacktrack_paleobathymetry as module

    pybacktrack = _FakePyBacktrack(monkeypatch)
    planned = []

    def plan(times, grid_spacing, max_workers, budget_bytes, **kwargs):
        planned.append((times, max_workers))
        # Two times per call, on three workers.
        return [times[0:2], times[2:4], times[4:]], 3, True

    monkeypatch.setattr(module, "_plan_pybacktrack_calls", plan)
    _merge_with_fake_pybacktrack(
        grid_spacing_degrees=0.5,
        youngest_time=0.0,
        # Not a whole number of steps: the times are pyBacktrack's, up to 40 Ma.
        oldest_time=45.0,
        time_step=10.0,
        use_all_cpus=4,
    )
    assert planned == [([0.0, 10.0, 20.0, 30.0, 40.0], 4)]
    assert pybacktrack.calls == [
        (0.0, 10.0, 10.0, 3),
        (20.0, 30.0, 10.0, 3),
        (40.0, 40.0, 10.0, 3),
    ]


def test_merge_pybacktrack_paleobathymetry_keeps_within_the_memory_limit(monkeypatch):
    """Called directly too, not only from generate_paleobathymetry_grids()."""
    from gplately.utils import compute_resources

    pybacktrack = _FakePyBacktrack(monkeypatch)
    # This process's own memory, the same wherever the test runs.
    monkeypatch.setattr(compute_resources, "process_memory_bytes", lambda: int(0.5e9))
    _merge_with_fake_pybacktrack(
        grid_spacing_degrees=0.1,
        youngest_time=0.0,
        oldest_time=100.0,
        use_all_cpus=False,
        max_memory_usage_in_gb=10,
    )
    # One process, on chunks that each fit.
    assert len(pybacktrack.calls) > 1
    assert all(use_all_cpus is False for *_, use_all_cpus in pybacktrack.calls)
    times = []
    for youngest, oldest, increment, _ in pybacktrack.calls:
        assert increment == 1
        times.extend(np.arange(youngest, oldest + 1e-6, increment))
    assert times == _TIMES_0_TO_100


def test_merge_pybacktrack_paleobathymetry_refuses_what_pybacktrack_cannot_do(
    monkeypatch,
):
    pybacktrack = _FakePyBacktrack(monkeypatch)
    with pytest.raises(ValueError, match="oldest_time is required"):
        _merge_with_fake_pybacktrack(
            grid_spacing_degrees=0.5, youngest_time=0.0, oldest_time=None
        )
    for bad in (
        dict(youngest_time=-1.0, oldest_time=10.0),
        dict(youngest_time=20.0, oldest_time=10.0),
        dict(youngest_time=0.0, oldest_time=10.0, time_step=0),
        dict(youngest_time=0.0, oldest_time=10.0, grid_spacing_degrees=0),
        dict(youngest_time=0.0, oldest_time=10.0, max_memory_usage_in_gb=0),
    ):
        with pytest.raises(ValueError):
            _merge_with_fake_pybacktrack(**{"grid_spacing_degrees": 0.5, **bad})
    # pyBacktrack would stretch it, as Steps 1-4 refuse to.
    with pytest.raises(
        ValueError, match="grid_spacing_degrees must divide 180 degrees"
    ):
        _merge_with_fake_pybacktrack(
            grid_spacing_degrees=0.7, youngest_time=0.0, oldest_time=10.0
        )
    # 0.5 and 1 Ma would both be written to paleobathymetry_1Ma.nc (whole Ma, by default).
    with pytest.raises(ValueError, match="paleobathymetry_"):
        _merge_with_fake_pybacktrack(
            grid_spacing_degrees=0.5,
            youngest_time=0.0,
            oldest_time=10.0,
            time_step=0.5,
        )
    assert pybacktrack.calls == []


def test_pybacktrack_arguments_set_here_are_those_passed(monkeypatch):
    """So that the arguments pybacktrack_kwargs cannot give are listed in one place."""
    from gplately.grids import pybacktrack_paleobathymetry as module

    passed = []
    monkeypatch.setattr(module, "_import_pybacktrack", lambda: None)
    monkeypatch.setattr(
        module,
        "_call_in_worker_process",
        lambda function, output_file_prefix, processes_sharing_cpus, **kwargs: (
            passed.append(set(kwargs))
        ),
    )
    _merge_with_fake_pybacktrack(
        grid_spacing_degrees=10.0,
        youngest_time=0.0,
        oldest_time=1.0,
        use_all_cpus=False,
    )
    assert passed == [set(module._PYBACKTRACK_ARGUMENTS_SET_HERE)]


def test_pybacktracks_points_are_all_assumed_with_another_sediment_thickness_grid(
    monkeypatch,
):
    from gplately.grids import pybacktrack_paleobathymetry as module

    _FakePyBacktrack(monkeypatch)
    fractions = []

    def plan(times, grid_spacing, max_workers, budget_bytes, point_fraction):
        fractions.append(point_fraction)
        return [times], 1, True

    monkeypatch.setattr(module, "_plan_pybacktrack_calls", plan)
    _merge_with_fake_pybacktrack(
        grid_spacing_degrees=0.5, youngest_time=0.0, oldest_time=1.0
    )
    _merge_with_fake_pybacktrack(
        grid_spacing_degrees=0.5,
        youngest_time=0.0,
        oldest_time=1.0,
        total_sediment_thickness_filename="sediment.nc",
    )
    assert fractions == [module._PYBACKTRACK_POINT_FRACTION, 1.0]


def test_pybacktracks_present_day_grid_is_written_by_the_first_call_only(monkeypatch):
    from gplately.grids import pybacktrack_paleobathymetry as module

    monkeypatch.setattr(module, "_import_pybacktrack", lambda: None)
    monkeypatch.setattr(
        module,
        "_plan_pybacktrack_calls",
        lambda times, *args, **kwargs: ([[time] for time in times], 1, True),
    )
    written = []
    monkeypatch.setattr(
        module,
        "_call_in_worker_process",
        lambda function, output_file_prefix, processes_sharing_cpus, **kwargs: (
            written.append(kwargs.get("output_rift_stretching_factor_grid_filename"))
        ),
    )
    _merge_with_fake_pybacktrack(
        grid_spacing_degrees=0.5,
        youngest_time=0.0,
        oldest_time=2.0,
        output_rift_stretching_factor_grid_filename="stretching.nc",
    )
    assert written == ["stretching.nc", None, None]


@pytest.mark.parametrize(
    "output_file_prefix, template",
    [
        ("out/bathymetry_${time}Ma.nc", "bathymetry_{0}Ma.nc"),
        ("out/bathymetry_$time.nc", "bathymetry_{0}.nc"),
        # Not a template to pyBacktrack: "$time" at the end, or followed by more of a name.
        ("out/bathymetry_$time", "bathymetry_$time_{0}.nc"),
        ("out/bathymetry_$timeMa", "bathymetry_$timeMa_{0}.nc"),
        ("out/bathymetry", "bathymetry_{0}.nc"),
        # The time in a directory, and twice.
        ("out/${time}Ma/bathymetry.nc", "out/{0}Ma/bathymetry.nc"),
        ("out/bathymetry_${time}_${time}.nc", "bathymetry_{0}_{0}.nc"),
        # A brace that is part of the name stays one, in a message.
        ("out/{{a}}/bathymetry_${time}.nc", "bathymetry_{0}.nc"),
        ("out/bathymetry_{{a}}", "bathymetry_{{{{a}}}}_{0}.nc"),
    ],
)
def test_clashing_times_are_reported_with_pybacktracks_filenames(
    output_file_prefix, template
):
    from gplately.grids.pybacktrack_paleobathymetry import _filename_template

    assert _filename_template(output_file_prefix) == template


def test_pybacktrack_kwargs_cannot_set_what_merge_sets(monkeypatch):
    pybacktrack = _FakePyBacktrack(monkeypatch)
    with pytest.raises(
        TypeError, match="pybacktrack_kwargs cannot set ocean_age_to_depth_model"
    ):
        _merge_with_fake_pybacktrack(
            grid_spacing_degrees=0.5,
            youngest_time=0.0,
            oldest_time=1.0,
            ocean_age_to_depth_model=lambda age: -2500.0,
        )
    assert pybacktrack.calls == []


def test_merge_pybacktrack_paleobathymetry_uses_all_cpus_but_one_by_default(
    monkeypatch,
):
    from gplately.grids import pybacktrack_paleobathymetry as module
    from gplately.utils.compute_resources import resolve_nprocs

    _FakePyBacktrack(monkeypatch)
    most = []

    def plan(times, grid_spacing, max_workers, budget_bytes, **kwargs):
        most.append(max_workers)
        return [times], 1, True

    monkeypatch.setattr(module, "_plan_pybacktrack_calls", plan)
    _merge_with_fake_pybacktrack(
        grid_spacing_degrees=0.5, youngest_time=0.0, oldest_time=2.0
    )
    assert most == [resolve_nprocs(-2)]


def test_pybacktrack_uses_one_process_where_starting_more_would_not_pay():
    from gplately.grids.pybacktrack_paleobathymetry import _plan_pybacktrack_calls

    # A coarse grid: starting processes takes longer than they would save ...
    _, workers, _ = _plan_pybacktrack_calls(
        [0.0, 1.0], 10.0, 31, budget_bytes=24e9, available_cpus=31
    )
    assert workers == 1
    # ... unlike a fine one.
    _, workers, _ = _plan_pybacktrack_calls(
        _TIMES_0_TO_100, 0.5, 31, budget_bytes=24e9, available_cpus=31
    )
    assert workers > 8


@pytest.mark.parametrize(
    "add_parser, argv",
    [
        (paleobathymetry_cmd.add_parser, ["paleobathymetry", "outdir"]),
        (distance_grids_cmd.add_parser, ["generate-distance-grids", "outdir"]),
    ],
)
def test_time_step_and_time_increment_are_independent(add_parser, argv):
    """--time-step used to set both, so a coarse output step coarsened the sampling too."""
    parser = _build_subparser(add_parser)

    defaults = parser.parse_args(argv + ["--time-step", "10"])
    assert defaults.time_step == 10
    assert defaults.time_increment == 1

    both = parser.parse_args(argv + ["--time-step", "10", "--time-increment", "0.5"])
    assert both.time_step == 10
    assert both.time_increment == 0.5


def test_distance_grids_cli_passes_the_reconstruction_increment(monkeypatch, tmp_path):
    """The CLI must hand generate_passive_margin_distance_grids() --time-increment, not --time-step."""
    captured = {}
    monkeypatch.setattr(
        distance_grids_cmd,
        "_resolve_age_grid_filenames_and_times",
        lambda args: ([("unused.nc", 0.0)], None),
    )
    monkeypatch.setattr(
        distance_grids_cmd,
        "_resolve_rotation_topology_proximity_files",
        lambda args, plate_model, contouring=False: ("rot", "topo", "cobs"),
    )
    monkeypatch.setattr(
        distance_grids_cmd,
        "_resolve_distance_grid_kwargs",
        lambda args, model, contouring_kwargs=None: {},
    )
    monkeypatch.setattr(
        distance_grids_cmd,
        "generate_passive_margin_distance_grids",
        lambda **kwargs: captured.update(kwargs),
    )

    parser = _build_subparser(distance_grids_cmd.add_parser)
    args = parser.parse_args(
        ["generate-distance-grids", str(tmp_path), "--time-step", "10"]
    )
    distance_grids_cmd._run_generate_distance_grids(args)

    assert captured["time_increment"] == 1
    # And both spacings, at their defaults: compute at 0.5 degrees, filter up to 0.1.
    assert (captured["grid_spacing"], captured["internal_grid_spacing"]) == (0.1, 0.5)
    # The grids are written, so they are not kept too.
    assert captured["return_grids"] is False
    # All CPUs but one, and the default memory limit.
    assert captured["nprocs"] == -2
    assert captured["max_memory_usage_in_gb"] is None


# =============================================================================
# Time in output filenames
# =============================================================================


def _flat_distance_grids(times, value_km=500.0):
    lon = np.linspace(-180.0, 180.0, 37)
    lat = np.linspace(-90.0, 90.0, 19)
    grid = np.full((lat.size, lon.size), value_km)
    return {time: (lon, lat, grid) for time in times}


def test_time_in_filename_matches_pybacktrack_format():
    """Our filenames and pyBacktrack's must be generated by the same rule.

    pyBacktrack builds its own format as ``{time:.Nf}`` from
    ``output_file_decimal_places_in_time`` (and the ``merge_...`` equivalent), and goes
    looking for the Steps 1-4 grids written here. If the two rules ever diverge, Step 5
    silently finds nothing to merge.
    """
    for places in range(4):
        for time in (0.0, 1.0, 2.5, 10.25, 137.0):
            assert format_time_in_filename(time, places) == "{:.{}f}".format(
                time, places
            )


@pytest.mark.parametrize(
    "grid_spacing, name",
    [
        (0.1, "mean_distance_0.1d_0.0.nc"),
        (1, "mean_distance_1.0d_0.0.nc"),
        (10.0, "mean_distance_10.0d_0.0.nc"),
        # One decimal place would name these 0.1d (overwriting a 0.1 degree run) and 0.2d.
        (0.05, "mean_distance_0.05d_0.0.nc"),
        (0.25, "mean_distance_0.25d_0.0.nc"),
    ],
)
def test_distance_grid_filename_keeps_every_digit_of_the_spacing(grid_spacing, name):
    assert distance_grid_filename(grid_spacing, 0.0, 1) == name


def test_distance_grid_filename_reproduces_original_workflow_names():
    """The default must not rename what the predicting-sediment-thickness workflow wrote."""
    assert (
        distance_grid_filename(0.5, 0.0, DEFAULT_DISTANCE_GRID_DECIMAL_PLACES_IN_TIME)
        == "mean_distance_0.5d_0.0.nc"
    )
    assert (
        distance_grid_filename(0.1, 137.0, DEFAULT_DISTANCE_GRID_DECIMAL_PLACES_IN_TIME)
        == "mean_distance_0.1d_137.0.nc"
    )


def test_integer_times_keep_their_original_filenames(
    synthetic_age_grid_filename, tmp_path
):
    """Whole-number times must be named exactly as before this parameter existed."""
    times = [0.0, 1.0, 2.0]
    generate_sediment_thickness_grids(
        [(synthetic_age_grid_filename, time) for time in times],
        _flat_distance_grids(times),
        output_directory=str(tmp_path),
    )
    assert sorted(path.name for path in tmp_path.glob("*.nc")) == [
        "sediment_thickness_0Ma.nc",
        "sediment_thickness_1Ma.nc",
        "sediment_thickness_2Ma.nc",
    ]


def test_colliding_times_raise_before_doing_any_work(
    synthetic_age_grid_filename, tmp_path
):
    """A fractional time step at zero decimal places used to overwrite silently.

    0, 0.5, 1, 1.5 and 2 Ma all formatted to three distinct names, so five grids were
    computed and three written. The error has to arrive before the computation, not after.
    """
    times = [0.0, 0.5, 1.0, 1.5, 2.0]
    with pytest.raises(ValueError, match="decimal_places_in_time"):
        generate_sediment_thickness_grids(
            [(synthetic_age_grid_filename, time) for time in times],
            _flat_distance_grids(times),
            output_directory=str(tmp_path),
        )
    assert list(tmp_path.iterdir()) == []


def test_fractional_times_are_written_once_decimal_places_allow_it(
    synthetic_age_grid_filename, tmp_path
):
    times = [0.0, 0.5, 1.0, 1.5, 2.0]
    generate_sediment_thickness_grids(
        [(synthetic_age_grid_filename, time) for time in times],
        _flat_distance_grids(times),
        output_directory=str(tmp_path),
        decimal_places_in_time=1,
    )
    assert sorted(path.name for path in tmp_path.glob("*.nc")) == [
        "sediment_thickness_0.0Ma.nc",
        "sediment_thickness_0.5Ma.nc",
        "sediment_thickness_1.0Ma.nc",
        "sediment_thickness_1.5Ma.nc",
        "sediment_thickness_2.0Ma.nc",
    ]


def test_no_output_directory_means_no_filename_constraint(synthetic_age_grid_filename):
    """Times that could not be named distinctly are still fine in memory."""
    times = [0.0, 0.5, 1.0]
    results = generate_sediment_thickness_grids(
        [(synthetic_age_grid_filename, time) for time in times],
        _flat_distance_grids(times),
    )
    assert sorted(results) == times


@pytest.mark.parametrize("bad", [-1, 1.5, "1", True])
def test_decimal_places_in_time_must_be_a_non_negative_int(bad):
    with pytest.raises(ValueError, match="non-negative integer"):
        resolve_decimal_places_in_time(bad, DEFAULT_DECIMAL_PLACES_IN_TIME)


def test_decimal_places_in_time_accepts_numpy_integers():
    """Times and steps often come from numpy, so np.int64 must not be rejected."""
    assert resolve_decimal_places_in_time(np.int64(2), 0) == 2
    assert resolve_decimal_places_in_time(np.int32(0), 1) == 0


def test_age_grid_times_may_be_an_iterator(synthetic_age_grid_filename, tmp_path):
    """The filename check walks the input before the main loop, so it must be materialised.

    A generator would otherwise be exhausted by the check, leaving the main loop with
    nothing to do -- no grids written, no error raised.
    """
    times = [0.0, 1.0]
    results = generate_sediment_thickness_grids(
        ((synthetic_age_grid_filename, time) for time in times),
        _flat_distance_grids(times),
        output_directory=str(tmp_path),
    )
    assert sorted(results) == times
    assert len(list(tmp_path.glob("*.nc"))) == 2


def test_cli_rejects_colliding_times_before_reading_distance_grids(
    monkeypatch, tmp_path
):
    """The library checks the output names before it reads a distance grid."""
    from gplately.grids import sediment_thickness as sediment_thickness_module

    times = [0.0, 0.5, 1.0]
    monkeypatch.setattr(
        sediment_grids_cmd,
        "_resolve_age_grid_filenames_and_times",
        lambda args: ([("unused.nc", time) for time in times], None),
    )

    def fail_if_read(*args, **kwargs):
        raise AssertionError("distance grids were read before the collision was caught")

    monkeypatch.setattr(sediment_thickness_module, "read_netcdf_grid", fail_if_read)
    # Distinct at the distance grids' one decimal place, so all of them are found.
    for time in times:
        (tmp_path / distance_grid_filename(0.5, time, 1)).write_text("")

    args = argparse.Namespace(
        distance_grids_dir=str(tmp_path),
        grid_spacing=0.5,
        output_dir=str(tmp_path),
        decimal_places_in_time=None,
    )
    # (The library's advice, "pass decimal_places_in_time=1", in the command line's terms.)
    with pytest.raises(ValueError, match="pass --decimal-places-in-time 1 "):
        sediment_grids_cmd._run_generate_sediment_grids(args)


def test_decimal_places_in_time_defaults_when_none():
    assert resolve_decimal_places_in_time(None, 1) == 1
    assert resolve_decimal_places_in_time(0, 1) == 0


def test_generate_paleobathymetry_grids_leaves_each_step_its_own_default(
    monkeypatch, synthetic_age_grid_filename, tmp_path
):
    """Step 2's grids must stay findable by the 'generate-sediment-grids' subcommand.

    The distance grids carry one decimal place of time and these grids carry none, both
    inherited from the workflows they came from. Resolving the default here and pushing it
    down would rename the distance grids to something the CLI reader does not look for, so
    an unset value has to reach each step unresolved.
    """
    from gplately.grids import paleobathymetry as paleobathymetry_module

    seen = {}
    lon = np.linspace(-180.0, 180.0, 37)
    lat = np.linspace(-90.0, 90.0, 19)

    def fake_distance_grids(rotation_model, *, age_grid_filenames_and_times, **kwargs):
        seen["distance"] = kwargs.get("decimal_places_in_time")
        for filename, time in age_grid_filenames_and_times:
            yield filename, time, lon, lat, np.full((lat.size, lon.size), 500.0), None

    monkeypatch.setattr(
        paleobathymetry_module,
        "_distance_grids",
        lambda *args, **kwargs: ([], fake_distance_grids(*args, **kwargs)),
    )

    generate_paleobathymetry_grids(
        rotation_model="unused.rot",
        proximity_features="unused.gpml",
        topological_features="unused.gpml",
        age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
        output_directory=str(tmp_path),
    )

    # Step 2 gets the value unresolved (so its own default of one decimal place applies);
    # the sediment-thickness and paleobathymetry grids keep theirs, of none.
    assert seen == {"distance": None}
    assert (tmp_path / "SedimentThickness" / "sediment_thickness_0Ma.nc").is_file()
    assert (tmp_path / "paleobathymetry_0Ma.nc").is_file()


@pytest.mark.skipif(not HAS_PYBACKTRACK, reason="requires the pybacktrack package")
@pytest.mark.parametrize("decimal_places", [None, 0, 2])
def test_decimal_places_forwarded_to_both_pybacktrack_parameters(
    monkeypatch, decimal_places
):
    """Step 5 names its own output, and finds ours, using two separate pyBacktrack knobs.

    Both were hardwired to 0, so a fractional time step broke the hand-off in step with
    the writers. They must now follow the same value the writers used.
    """
    from gplately.grids import pybacktrack_paleobathymetry as pybacktrack_module

    captured = {}
    monkeypatch.setattr(
        pybacktrack_module,
        "_call_in_worker_process",
        lambda function, output_file_prefix, processes_sharing_cpus, **kwargs: (
            captured.update(kwargs)
        ),
    )

    merge_pybacktrack_paleobathymetry(
        output_file_prefix="out/paleobathymetry_${time}Ma.nc",
        merge_paleobathymetry_filename_format="in/paleobathymetry_${time}Ma.nc",
        rotation_filenames="rotations.rot",
        static_polygon_filename="static_polygons.gpml",
        present_day_age_grid_filename=_global_age_grid_filename(),
        grid_spacing_degrees=0.5,
        oldest_time=2.0,
        decimal_places_in_time=decimal_places,
    )

    expected = (
        DEFAULT_DECIMAL_PLACES_IN_TIME if decimal_places is None else decimal_places
    )
    assert captured["output_file_decimal_places_in_time"] == expected
    assert captured["merge_paleo_bathymetry_file_decimal_places_in_time"] == expected


def test_sediment_thickness_grids_invariant_to_age_grid_latitude_order(
    latitude_ordered_age_grids,
):
    """Step 3 must read the same ages from a grid whichever way up it is stored.

    ``generate_sediment_thickness_grids()`` samples the age grid onto the distance grid's
    points. Handing ``sample_grid()`` an unsigned extent reads a descending-latitude grid
    upside-down, applying southern-hemisphere ages to northern points -- silently, and
    with entirely plausible-looking output.
    """
    ascending, descending = latitude_ordered_age_grids

    lon = np.linspace(-180.0, 180.0, 37)
    lat = np.linspace(-90.0, 90.0, 19)
    distance_grids = {0.0: (lon, lat, np.full((lat.size, lon.size), 500.0))}

    _, _, thickness_up = generate_sediment_thickness_grids(
        [(ascending, 0.0)], distance_grids
    )[0.0]
    _, _, thickness_down = generate_sediment_thickness_grids(
        [(descending, 0.0)], distance_grids
    )[0.0]

    assert np.isfinite(thickness_up).any()
    np.testing.assert_allclose(thickness_down, thickness_up, rtol=1e-9)


def test_generate_paleobathymetry_grids_invariant_to_age_grid_latitude_order(
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
    latitude_ordered_age_grids,
):
    """The same property end to end, covering the other two age-grid sampling sites.

    ``generate_paleobathymetry_grids()`` samples the age grid once inside
    ``generate_passive_margin_distance_grids()`` (to decide which points are ocean, and how old each is)
    and again for Step 1's basement depth.
    """
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, _, cobs = gplately_muller_static_geometries
    ascending, descending = latitude_ordered_age_grids

    def run(age_grid_filename):
        return generate_paleobathymetry_grids(
            rotation_model=rotation_model,
            proximity_features=cobs,
            topological_features=topology_features,
            age_grid_filenames_and_times=[(age_grid_filename, 0.0)],
            grid_spacing=10.0,
            time_increment=1,
            max_reconstruction_time=5,
        )[0.0]

    _, _, depth_up = run(ascending)
    _, _, depth_down = run(descending)

    assert np.isfinite(depth_up).any()
    np.testing.assert_allclose(depth_down, depth_up, rtol=1e-9)


def test_generate_paleobathymetry_grids_sediment_thickness_kwargs_can_override_max_distance_km(
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
    synthetic_age_grid_filename,
):
    # Step 3's distance limit is its own (max_distance_km, 3000 km unless
    # sediment_thickness_kwargs gives another), apart from clamp_distance_km, which clamps
    # Step 2's distance grids: giving both is not a clash.
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, _, cobs = gplately_muller_static_geometries

    result = generate_paleobathymetry_grids(
        rotation_model=rotation_model,
        proximity_features=cobs,
        topological_features=topology_features,
        age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
        grid_spacing=10.0,
        max_reconstruction_time=5,
        clamp_distance_km=3000.0,
        sediment_thickness_kwargs={"max_distance_km": 5000.0},
    )

    assert set(result.keys()) == {0.0}


def test_public_api_exports_sediment_thickness():
    for name in (
        "generate_passive_margin_distance_grids",
        "generate_sediment_thickness_grids",
        "generate_paleobathymetry_grids",
    ):
        _assert_public(name)


# =============================================================================
# gplately.grids.pybacktrack_paleobathymetry -- Step 5 (merge_pybacktrack_paleobathymetry)
# =============================================================================


@pytest.fixture(scope="module")
def synthetic_paleobathymetry_grid_filenames(tmp_path_factory):
    # Coarse, synthetic Steps-1-4 paleobathymetry grids (not real data) at the same spacing as
    # pybacktrack's bundled reconstruction, just to exercise the merge plumbing end to end
    # without depending on a full gplately.generate_paleobathymetry_grids() run.
    lon = np.linspace(-180.0, 180.0, 37)  # 10 degree spacing
    lat = np.linspace(-90.0, 90.0, 19)
    lon_2d, lat_2d = np.meshgrid(lon, lat)

    out_dir = tmp_path_factory.mktemp("pybacktrack_merge_input")
    for time in (0.0, 1.0):
        depth = -2000.0 - 10.0 * time - np.abs(lat_2d)  # arbitrary smooth "ocean" depth
        ocean = np.abs(lon_2d) < 90.0  # arbitrary ocean/continent split
        depth = np.where(ocean, depth, np.nan)
        gplately.write_netcdf_grid(
            str(out_dir / "paleobathymetry_{:.0f}Ma.nc".format(time)), depth
        )
    return str(out_dir / "paleobathymetry_${time}Ma.nc")


@requires_pybacktrack
def test_merge_pybacktrack_paleobathymetry(
    tmp_path, synthetic_paleobathymetry_grid_filenames
):
    import pybacktrack.bundle_data as bundle_data

    output_dir = tmp_path / "pybacktrack_output"
    output_dir.mkdir()

    gplately.merge_pybacktrack_paleobathymetry(
        output_file_prefix=str(output_dir / "paleobathymetry_${time}Ma.nc"),
        merge_paleobathymetry_filename_format=synthetic_paleobathymetry_grid_filenames,
        rotation_filenames=bundle_data.BUNDLE_RECONSTRUCTION_ROTATION_FILENAMES,
        static_polygon_filename=bundle_data.BUNDLE_RECONSTRUCTION_STATIC_POLYGON_FILENAME,
        present_day_age_grid_filename=bundle_data.BUNDLE_AGE_GRID_FILENAME,
        grid_spacing_degrees=10.0,
        oldest_time=1,
        youngest_time=0,
        time_step=1,
        age_depth_model="gdh1",
    )

    merged_path = output_dir / "paleobathymetry_0Ma.nc"
    assert merged_path.is_file()

    merged, lon, lat = gplately.read_netcdf_grid(str(merged_path), return_grids=True)
    finite = np.isfinite(merged)
    assert finite.any()

    # pyBacktrack's whole purpose is to fill in cells the merged-in Steps-1-4 grid left as NaN
    # (submerged continental crust / crust that has since subducted); the merged output should
    # therefore have at least as much coverage as the input.
    step4, _, _ = gplately.read_netcdf_grid(
        synthetic_paleobathymetry_grid_filenames.replace("${time}", "0"),
        return_grids=True,
    )
    assert finite.sum() >= np.isfinite(step4).sum()


@requires_pybacktrack
def test_merge_pybacktrack_paleobathymetry_unknown_age_depth_model(
    synthetic_paleobathymetry_grid_filenames,
):
    import pybacktrack.bundle_data as bundle_data

    with pytest.raises(ValueError):
        gplately.merge_pybacktrack_paleobathymetry(
            output_file_prefix="unused_${time}",
            merge_paleobathymetry_filename_format=synthetic_paleobathymetry_grid_filenames,
            rotation_filenames=bundle_data.BUNDLE_RECONSTRUCTION_ROTATION_FILENAMES,
            static_polygon_filename=bundle_data.BUNDLE_RECONSTRUCTION_STATIC_POLYGON_FILENAME,
            present_day_age_grid_filename=bundle_data.BUNDLE_AGE_GRID_FILENAME,
            grid_spacing_degrees=10.0,
            oldest_time=1,
            # "parsons_sclater" used to belong here, as the one model with no pyBacktrack
            # counterpart. pyBacktrack is now given gplately's own conversion instead of one
            # of its built-in models, so every model gplately knows works -- only a name it
            # does not know is an error.
            age_depth_model="not-a-model",
        )


# -----------------------------------------------------------------------------
# Steps 1-4 and Step 5 must compute depth with the same model
# -----------------------------------------------------------------------------


@pytest.mark.parametrize("model", AGE_DEPTH_MODELS)
def test_every_age_depth_model_can_be_handed_to_pybacktrack(model):
    """pyBacktrack takes a function of age, so none of gplately's models is out of reach."""
    assert callable(ocean_age_to_depth_function(model))


@pytest.mark.parametrize("alias", ["richards", "r18", "RHCW18", "ghd1", "stein_stein"])
def test_age_depth_model_aliases_are_accepted(alias):
    assert callable(ocean_age_to_depth_function(alias))


def test_unknown_age_depth_model_is_refused():
    with pytest.raises(ValueError, match="Unknown age-depth model"):
        ocean_age_to_depth_function("not-a-model")


def test_the_age_to_depth_callable_survives_pickling():
    """pyBacktrack pickles this when use_all_cpus is set, and a closure would not survive."""
    import pickle

    function = ocean_age_to_depth_function("gdh1")
    assert pickle.loads(pickle.dumps(function))(50.0) == function(50.0)


@pytest.mark.skipif(not HAS_PYBACKTRACK, reason="requires the pybacktrack package")
@pytest.mark.parametrize("model", AGE_DEPTH_MODELS)
def test_step_5_depths_match_steps_1_to_4_exactly(model):
    """The property the whole arrangement exists for.

    Step 5's output is merged into Steps 1-4's, so any disagreement between the two shows
    up as a step change at the merge boundary. Going through gplately's own conversion
    makes them the same computation rather than two implementations that ought to match.
    """
    import pybacktrack

    ages = np.arange(0.0, 200.5, 0.5)
    ours = -np.asarray(age_to_basement_depth(ages, model=model), dtype=float)
    theirs = np.array(
        [
            pybacktrack.convert_age_to_depth(
                float(age), ocean_age_to_depth_function(model)
            )
            for age in ages
        ]
    )
    np.testing.assert_allclose(theirs, ours, rtol=0, atol=0)


@pytest.mark.skipif(not HAS_PYBACKTRACK, reason="requires the pybacktrack package")
def test_a_substituted_richards_table_reaches_step_5_too(tmp_path):
    """Replacing the RHCW18 table changes the model, so Step 5 has to be given it as well."""
    import pybacktrack

    table = tmp_path / "table.dat"
    ages = np.arange(0.0, 401.0, 1.0)
    np.savetxt(table, np.column_stack([ages, -(2400.0 + 30.0 * np.sqrt(ages))]))

    function = ocean_age_to_depth_function("rhcw18", str(table))
    sample = np.arange(0.0, 200.5, 0.5)
    ours = -np.asarray(
        age_to_basement_depth(
            sample, model="rhcw18", richards_table_filename=str(table)
        ),
        dtype=float,
    )
    theirs = np.array(
        [pybacktrack.convert_age_to_depth(float(age), function) for age in sample]
    )
    np.testing.assert_allclose(theirs, ours, rtol=0, atol=0)

    # And it is genuinely a different relationship from the shipped table.
    shipped = -np.asarray(age_to_basement_depth(sample, model="rhcw18"), dtype=float)
    assert np.nanmax(np.abs(ours - shipped)) > 100.0


@pytest.mark.skipif(not HAS_PYBACKTRACK, reason="requires the pybacktrack package")
def test_crosby09_is_not_pybacktracks_crosby_2007():
    """Why a built-in model is not used, recorded as a measurement.

    gplately's "crosby09" is Crosby & McKenzie (2009)'s empirical piecewise fit;
    pyBacktrack's CROSBY_2007 is the plate-cooling model of Crosby's 2007 thesis. The names
    line up, the models do not, and picking the built-in by name would put a step change at
    the merge boundary.
    """
    import pybacktrack

    ages = np.arange(0.0, 200.5, 0.5)
    built_in = np.array(
        [
            pybacktrack.convert_age_to_depth(
                float(age), pybacktrack.AGE_TO_DEPTH_MODEL_CROSBY_2007
            )
            for age in ages
        ]
    )
    ours = -np.asarray(age_to_basement_depth(ages, model="crosby09"), dtype=float)

    assert np.nanmax(np.abs(ours - built_in)) > 100.0
    assert abs(ours[0] - built_in[0]) > 25.0  # they differ at the ridge crest too


@pytest.mark.parametrize("model", AGE_DEPTH_MODELS)
def test_the_age_to_depth_callable_converts_one_age_without_arrays(model, monkeypatch):
    """pyBacktrack calls it once per ocean point per decompaction step, each with an age of
    its own, so it converts one age without the array machinery of age_to_basement_depth()
    (several times the cost of the conversion) -- to exactly the same value, at every branch
    of every model, or Step 5's grids would change."""
    from gplately.grids import pybacktrack_paleobathymetry as module

    rng = np.random.default_rng(12)
    ages = np.concatenate(
        [
            rng.uniform(-5.0, 400.0, 5000),
            # Each model's branches, and a hair either side of them.
            [0.0, -0.0, -1e-300, 1e-300, 20.0, 70.0, 75.0, 160.0, 1000.0],
            np.nextafter([20.0, 70.0, 75.0, 160.0], 0.0),
            np.nextafter([20.0, 70.0, 75.0, 160.0], 1000.0),
            # The last age of the shipped RHCW18 table.
            [0.3000010466711368e3],
        ]
    )
    from_arrays = -age_to_basement_depth(ages, model=model)
    function = ocean_age_to_depth_function(model)

    def fail_if_called(*args, **kwargs):
        raise AssertionError("the array conversion was used for one age")

    # (An alias gives the same function of age.)
    stein_stein, gdh1 = (
        ocean_age_to_depth_function(name) for name in ("stein_stein", "gdh1")
    )

    monkeypatch.setattr(module, "age_to_basement_depth", fail_if_called)
    one_at_a_time = np.array([function(float(age)) for age in ages])
    np.testing.assert_array_equal(one_at_a_time, from_arrays)
    assert all(type(function(float(age))) is float for age in ages[:10])
    assert np.isnan(function(float("nan")))
    assert stein_stein(50.0) == gdh1(50.0)


def test_missing_pybacktrack_reported_before_steps_1_to_4_run(
    monkeypatch, synthetic_age_grid_filename, tmp_path
):
    """The costliest Step 5 prerequisite is that the package is installed at all.

    Every other prerequisite is checked up front; this one used to surface from the import
    at the Step 5 call, after Steps 1-4 had already run.
    """
    import sys

    # Binding the name to None makes `import pybacktrack` raise ImportError.
    monkeypatch.setitem(sys.modules, "pybacktrack", None)

    with pytest.raises(ImportError):
        generate_paleobathymetry_grids(
            rotation_model="does-not-exist.rot",
            proximity_features="does-not-exist.gpml",
            topological_features="does-not-exist.gpml",
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
            output_directory=str(tmp_path),
            pybacktrack=True,
            static_polygon_filename="does-not-exist.gpml",
            present_day_age_grid_filename=synthetic_age_grid_filename,
        )
    # Nothing was computed on the way to finding out.
    assert list(tmp_path.iterdir()) == []


@requires_pybacktrack
def test_too_old_pybacktrack_reported_before_steps_1_to_4_run(
    monkeypatch, synthetic_age_grid_filename, tmp_path
):
    """Step 5 passes options pyBacktrack added in 1.5; with 1.4 it failed only at Step 5."""
    from gplately.grids import pybacktrack_paleobathymetry as pybacktrack_module

    monkeypatch.setattr(pybacktrack_module, "version", lambda name: "1.4.0")

    with pytest.raises(ImportError, match="1.5 or later, but 1.4.0 is installed"):
        generate_paleobathymetry_grids(
            rotation_model="does-not-exist.rot",
            proximity_features="does-not-exist.gpml",
            topological_features="does-not-exist.gpml",
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
            output_directory=str(tmp_path),
            pybacktrack=True,
            static_polygon_filename="does-not-exist.gpml",
            present_day_age_grid_filename=synthetic_age_grid_filename,
        )
    assert list(tmp_path.iterdir()) == []


@requires_pybacktrack
def test_the_installed_pybacktrack_is_new_enough():
    """CI installs pybacktrack>=1.5 (tests-dir/test-env.yml); this is what Step 5 checks."""
    from gplately.grids.pybacktrack_paleobathymetry import _import_pybacktrack

    assert _import_pybacktrack() is not None


@pytest.mark.parametrize("pybacktrack_enabled", [False, True])
def test_unusable_age_depth_model_reported_before_steps_1_to_4_run(
    pybacktrack_enabled, synthetic_age_grid_filename, tmp_path
):
    """Finding out from Step 4, after Step 2 has run for hours, is too late."""
    with pytest.raises(ValueError, match="Unknown age-depth model"):
        generate_paleobathymetry_grids(
            rotation_model="does-not-exist.rot",
            proximity_features="does-not-exist.gpml",
            topological_features="does-not-exist.gpml",
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
            age_depth_model="not-a-model",
            output_directory=str(tmp_path),
            pybacktrack=pybacktrack_enabled,
            static_polygon_filename="does-not-exist.gpml",
            present_day_age_grid_filename=synthetic_age_grid_filename,
        )


def test_public_api_exports_pybacktrack_paleobathymetry():
    _assert_public("merge_pybacktrack_paleobathymetry")


# =============================================================================
# gplately.grids.passive_margins -- dynamically-contoured passive margins
# =============================================================================


def test_passive_margin_polylines_no_subduction_zones():
    contour = pygplates.PolylineOnSphere(
        [(0.0, 0.0), (0.0, 10.0), (0.0, 20.0), (0.0, 30.0)]
    )
    margins = _passive_margin_polylines(contour, [], max_distance_radians=0.1)
    assert len(margins) == 1
    assert list(margins[0].get_points()) == list(contour.get_points())


def test_passive_margin_polylines_entirely_active():
    contour = pygplates.PolylineOnSphere([(0.0, 0.0), (0.0, 10.0), (0.0, 20.0)])
    # A subduction zone running right alongside the whole contour.
    subduction_zone = pygplates.PolylineOnSphere([(1.0, 0.0), (1.0, 10.0), (1.0, 20.0)])
    margins = _passive_margin_polylines(
        contour, [subduction_zone], max_distance_radians=np.radians(2.0)
    )
    assert margins == []


def test_passive_margin_polylines_splits_around_active_segment():
    # A contour running along longitude 0, latitude 0 to 30.
    # Widely-spaced points so that non-adjacent segments stay far from the subduction zone
    # even accounting for it being close to a shared vertex of two segments.
    contour = pygplates.PolylineOnSphere(
        [(0.0, lon) for lon in (0.0, 20.0, 40.0, 60.0, 80.0)]
    )
    # A subduction zone entirely within the middle segment's longitude range (40-60), not
    # touching either of its endpoints, so only that segment is classified as active.
    subduction_zone = pygplates.PolylineOnSphere([(2.0, 45.0), (2.0, 55.0)])
    margins = _passive_margin_polylines(
        contour, [subduction_zone], max_distance_radians=np.radians(3.0)
    )
    # The lon [0, 20, 40] run and the lon [60, 80] run should survive as two separate
    # polylines, with the lon [40, 60] segment (active margin) removed between them.
    assert len(margins) == 2
    margin_lons = [
        [round(lon, 6) for _, lon in (p.to_lat_lon() for p in margin.get_points())]
        for margin in margins
    ]
    assert margin_lons == [[0.0, 20.0, 40.0], [60.0, 80.0]]


def test_passive_margin_polylines_merges_across_closed_ring_seam():
    # A closed ring (points[0] == points[-1], as continent contours are) with exactly one
    # active edge, located away from the arbitrary start/end point. Without the seam fix,
    # the single remaining passive arc would be incorrectly split into two polylines at the
    # array boundary (points[0]/points[-1]) instead of returned as one.
    lons = [0.0, 45.0, 90.0, 135.0, 180.0, 225.0, 270.0, 315.0, 0.0]
    ring = pygplates.PolylineOnSphere([(0.0, lon) for lon in lons])
    # Near the midpoint of the (180, 225) edge only.
    subduction_zone = pygplates.PolylineOnSphere([(0.5, 195.0), (0.5, 210.0)])

    margins = _passive_margin_polylines(
        ring, [subduction_zone], max_distance_radians=np.radians(1.1)
    )

    assert len(margins) == 1
    assert len(list(margins[0].get_points())) == len(lons) - 1


_RING_LONGITUDES = [0.0, 45.0, 90.0, 135.0, 180.0, 225.0, 270.0, 315.0, 0.0]


@pytest.mark.parametrize(
    "subduction_zones",
    [[], [pygplates.PolylineOnSphere([(60.0, 0.0), (60.0, 10.0)])]],
)
def test_a_closed_ring_with_no_active_arc_is_one_closed_margin(subduction_zones):
    ring = pygplates.PolylineOnSphere([(0.0, lon) for lon in _RING_LONGITUDES])

    [margin] = _passive_margin_polylines(
        ring, subduction_zones, max_distance_radians=np.radians(1.1)
    )

    # Every point, so still closed.
    assert list(margin.get_points()) == list(ring.get_points())


def test_a_closed_ring_whose_closing_arc_is_active_is_not_rotated():
    """Its passive stretch already starts and ends at the ring's start, as the originals'
    would: one margin, in the ring's own order."""
    ring = pygplates.PolylineOnSphere([(0.0, lon) for lon in _RING_LONGITUDES])
    # Near the midpoint of the (315, 0) arc only.
    subduction_zone = pygplates.PolylineOnSphere([(0.5, 330.0), (0.5, 345.0)])

    [margin] = _passive_margin_polylines(
        ring, [subduction_zone], max_distance_radians=np.radians(1.1)
    )

    assert [
        round(lon % 360.0, 6) for _, lon in (p.to_lat_lon() for p in margin)
    ] == _RING_LONGITUDES[:-1]


def _square_continent(centre_lon, half_side):
    """A continental polygon from -half_side to half_side degrees of latitude, and the same
    either side of `centre_lon`, with a point every degree along its sides."""
    edge = np.linspace(-half_side, half_side, int(2 * half_side) + 1)
    polygon = pygplates.PolygonOnSphere(
        [(-half_side, centre_lon + offset) for offset in edge]
        + [(lat, centre_lon + half_side) for lat in edge[1:]]
        + [(half_side, centre_lon + offset) for offset in edge[::-1][1:]]
        + [(lat, centre_lon - half_side) for lat in edge[::-1][1:-1]]
    )
    feature = pygplates.Feature()
    feature.set_geometry(polygon)
    feature.set_reconstruction_plate_id(0)
    return feature


def test_a_margin_across_a_real_contours_start_is_one_polyline():
    """Contours are closed rings (their first point is their last), which is what makes
    _passive_margin_polylines join a passive stretch running across a contour's start.
    """
    contouring = gplately.ContinentContouring(
        pygplates.RotationModel([]), [_square_continent(10.0, 10.0)], 1.0
    )
    [continent] = contouring.get_contoured_continents(0.0)
    [contour] = continent.get_contours()
    points = list(contour.get_points())
    assert points[0] == points[-1]

    # A subduction zone a degree off the middle of the contour's side farthest from its
    # start, so the passive stretch runs right across the start. (The contour runs half a
    # contouring grid spacing outside the square, from -10.5 to 10.5 degrees of latitude and
    # -0.5 to 20.5 of longitude.)
    middles_and_subduction_zones = [
        ((-10.5, 10.0), [(-11.5, 7.0), (-11.5, 13.0)]),  # south
        ((10.5, 10.0), [(11.5, 7.0), (11.5, 13.0)]),  # north
        ((0.0, -0.5), [(-3.0, -1.5), (3.0, -1.5)]),  # west
        ((0.0, 20.5), [(-3.0, 21.5), (3.0, 21.5)]),  # east
    ]
    _, subduction_zone_points = max(
        middles_and_subduction_zones,
        key=lambda middle_and_line: pygplates.GeometryOnSphere.distance(
            points[0], pygplates.PointOnSphere(*middle_and_line[0])
        ),
    )
    subduction_zone = pygplates.PolylineOnSphere(subduction_zone_points)
    max_distance_radians = np.radians(1.5)

    margins = _passive_margin_polylines(
        contour, [subduction_zone], max_distance_radians
    )

    assert len(margins) == 1
    # Where the originals give two, split at the start.
    original_margins = _original_passive_margin_polylines(
        contour, [subduction_zone], max_distance_radians
    )
    assert len(original_margins) == 2
    assert _arcs(margins) == _arcs(original_margins)


def _original_find_passive_margin_geometries_on_contour(
    passive_margin_geometries,
    subduction_zone_lines,
    contoured_continent_segments,
    max_distance_of_subduction_zone_from_active_margin_radians,
):
    """create_passive_margins.py's _find_passive_margin_geometries_on_contour()
    (EarthByte/continent-contouring 47bf3df), transcribed. Its module-level
    max_distance_of_subduction_zone_from_active_margin_radians is passed in."""
    passive_margin_adjacent_points = []
    for contoured_continent_segment in contoured_continent_segments:
        contoured_continent_line_segment = pygplates.PolylineOnSphere(
            (
                contoured_continent_segment.get_start_point(),
                contoured_continent_segment.get_end_point(),
            )
        )
        is_active_margin = False
        for subduction_zone_line in subduction_zone_lines:
            if (
                pygplates.GeometryOnSphere.distance(
                    contoured_continent_line_segment,
                    subduction_zone_line,
                    max_distance_of_subduction_zone_from_active_margin_radians,
                )
                is not None
            ):
                is_active_margin = True
                break
        is_passive_margin = not is_active_margin
        if is_passive_margin:
            if not passive_margin_adjacent_points:
                passive_margin_adjacent_points.append(
                    contoured_continent_line_segment[0]
                )
            passive_margin_adjacent_points.append(contoured_continent_line_segment[1])
        else:
            if passive_margin_adjacent_points:
                passive_margin_geometries.append(
                    pygplates.PolylineOnSphere(passive_margin_adjacent_points)
                )
                del passive_margin_adjacent_points[:]
    if passive_margin_adjacent_points:
        passive_margin_geometries.append(
            pygplates.PolylineOnSphere(passive_margin_adjacent_points)
        )


def _original_passive_margin_polylines(
    contour_polyline, subduction_lines, max_distance_radians
):
    """simple_paleobathymetry's _passive_margin_polylines() (generate_continent_contours.py at
    EarthByte/simple_paleobathymetry 32789a0), transcribed (it is passed pygplates)."""
    points = list(contour_polyline.get_points())
    if len(points) < 2:
        return []

    def _near_subduction(p0, p1):
        if not subduction_lines:
            return False
        seg = pygplates.PolylineOnSphere([p0, p1])
        for sub in subduction_lines:
            if (
                pygplates.GeometryOnSphere.distance(seg, sub, max_distance_radians)
                is not None
            ):
                return True
        return False

    margins = []
    run = [points[0]]
    for i in range(1, len(points)):
        if _near_subduction(points[i - 1], points[i]):
            if len(run) >= 2:
                margins.append(pygplates.PolylineOnSphere(run))
            run = [points[i]]
        else:
            run.append(points[i])
    if len(run) >= 2:
        margins.append(pygplates.PolylineOnSphere(run))
    return margins


def _original_subduction_zone_lines(topology_features, rotation_model, time):
    """The subduction zone lines create_passive_margins.py's find_passive_margins() tests
    contours against (EarthByte/continent-contouring 47bf3df), transcribed."""
    resolved_topologies = []
    shared_boundary_sections = []
    pygplates.resolve_topologies(
        topology_features,
        rotation_model,
        resolved_topologies,
        time,
        shared_boundary_sections,
    )
    subduction_zone_lines = []
    for shared_boundary_section in shared_boundary_sections:
        if (
            shared_boundary_section.get_feature().get_feature_type()
            == pygplates.FeatureType.gpml_subduction_zone
        ):
            subduction_zone_lines.extend(
                shared_sub_segment.get_resolved_geometry()
                for shared_sub_segment in shared_boundary_section.get_shared_sub_segments()
            )
    return subduction_zone_lines


def _arcs(polylines):
    """Each great circle arc of `polylines`, as a (start, end) pair, counted."""
    from collections import Counter

    arcs = Counter()
    for polyline in polylines:
        points = [point.to_xyz() for point in polyline.get_points()]
        arcs.update(zip(points[:-1], points[1:]))
    return arcs


def test_passive_margins_match_both_originals(
    gplately_muller_reconstruction_files, gplately_muller_static_geometries
):
    """The arcs both originals call passive margin, and no others.

    Compared as arcs, since the polylines they make up can differ: _passive_margin_polylines
    joins a passive stretch running across a contour's start, which the originals split in
    two. So there can only be fewer of them here. The topologies are resolved as the
    originals resolve them, and 500 km (generate_passive_margins' default, and theirs)
    converted to radians as they convert it.
    """
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, continental_polygons, _ = gplately_muller_static_geometries
    times = [0.0, 50.0, 100.0]
    result = generate_passive_margins(
        rotation_model=rotation_model,
        continent_polygon_features=continental_polygons,
        topological_features=topology_features,
        times=times,
        point_spacing_degrees=2.0,
        nprocs=1,
    )
    max_distance_radians = 500.0 / pygplates.Earth.mean_radius_in_kms

    joined_somewhere = False
    for time in times:

        def geometries_at(key):
            return [
                geometry
                for feature in result[key]
                if feature.is_valid_at_time(time)
                for geometry in feature.get_geometries()
            ]

        contours = geometries_at("continent_contour_features")
        margins = geometries_at("passive_margin_features")
        subduction_zone_lines = _original_subduction_zone_lines(
            topology_features, rotation_model, time
        )
        create_passive_margins = []
        for contour in contours:
            _original_find_passive_margin_geometries_on_contour(
                create_passive_margins,
                subduction_zone_lines,
                contour.get_segments(),
                max_distance_radians,
            )
        simple_paleobathymetry_margins = [
            margin
            for contour in contours
            for margin in _original_passive_margin_polylines(
                contour, subduction_zone_lines, max_distance_radians
            )
        ]

        assert contours and margins
        assert (
            _arcs(margins)
            == _arcs(create_passive_margins)
            == _arcs(simple_paleobathymetry_margins)
        )
        assert len(simple_paleobathymetry_margins) == len(create_passive_margins)
        assert len(margins) <= len(create_passive_margins)
        joined_somewhere |= len(margins) < len(create_passive_margins)
    # So the partitions really were compared.
    assert joined_somewhere


def test_generate_passive_margins(
    gplately_muller_reconstruction_files, gplately_muller_static_geometries
):
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, continental_polygons, _ = gplately_muller_static_geometries

    result = generate_passive_margins(
        rotation_model=rotation_model,
        continent_polygon_features=continental_polygons,
        topological_features=topology_features,
        times=[0.0],
        point_spacing_degrees=2.0,
    )

    assert set(result.keys()) == {
        "continent_contour_features",
        "passive_margin_features",
        "subduction_zone_features",
        "continent_masks",
    }
    assert len(result["continent_contour_features"]) > 0
    # Passive margins are what's left of the contours after removing active (near-subduction)
    # segments; a single contour can fragment into several passive-margin polylines, so there
    # can legitimately be more passive-margin features than contour features. Just check some
    # were found (Earth has plenty of passive margins).
    assert len(result["passive_margin_features"]) > 0

    mask = result["continent_masks"][0.0]
    assert mask.dtype == bool
    # Some, but not all, of the globe should be continental crust.
    assert 0.0 < mask.mean() < 1.0


def test_generate_passive_margins_output_directory(
    tmp_path, gplately_muller_reconstruction_files, gplately_muller_static_geometries
):
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, continental_polygons, _ = gplately_muller_static_geometries

    output_dir = tmp_path / "passive_margins"
    generate_passive_margins(
        rotation_model=rotation_model,
        continent_polygon_features=continental_polygons,
        topological_features=topology_features,
        times=[0.0],
        point_spacing_degrees=2.0,
        output_directory=str(output_dir),
    )

    assert (output_dir / "continent_contour_features.gpmlz").is_file()
    assert (output_dir / "passive_margin_features.gpmlz").is_file()
    assert (output_dir / "subduction_zone_features.gpmlz").is_file()
    assert (output_dir / "continent_mask_0.nc").is_file()


# -- Thresholds that vary (#462) ------------------------------------------------


def _feature_points(feature_collection):
    return [
        [point.to_lat_lon() for point in geometry.get_points()]
        for feature in feature_collection
        for geometry in feature.get_geometries()
    ]


@pytest.mark.parametrize("nprocs", [1, 2])
def test_passive_margin_thresholds_can_be_functions(
    gplately_muller_reconstruction_files, gplately_muller_static_geometries, nprocs
):
    """A function returning a number gives what the number does, in the same units.

    On two processes too, so the (unpicklable by the standard library) lambdas reach them.
    """
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, continental_polygons, _ = gplately_muller_static_geometries
    common = dict(
        rotation_model=rotation_model,
        continent_polygon_features=continental_polygons,
        topological_features=topology_features,
        times=[0.0, 10.0],
        point_spacing_degrees=2.0,
        nprocs=nprocs,
    )
    numbers = generate_passive_margins(
        area_threshold_square_kms=100000.0,
        buffer_and_gap_distance_kms=200.0,
        exclusion_area_threshold_square_kms=500000.0,
        separation_distance_threshold_radians=0.01,
        **common,
    )
    functions = generate_passive_margins(
        area_threshold_square_kms=lambda time: 100000.0,
        buffer_and_gap_distance_kms=lambda time, continent, polygons: 200.0,
        exclusion_area_threshold_square_kms=lambda time: 500000.0,
        separation_distance_threshold_radians=lambda time: 0.01,
        **common,
    )
    for key in ("continent_contour_features", "passive_margin_features"):
        assert _feature_points(functions[key]) == _feature_points(numbers[key])
    # And the buffer made a difference, so the comparison means something.
    unbuffered = generate_passive_margins(
        area_threshold_square_kms=100000.0,
        exclusion_area_threshold_square_kms=500000.0,
        separation_distance_threshold_radians=0.01,
        **common,
    )
    assert _feature_points(unbuffered["continent_contour_features"]) != _feature_points(
        numbers["continent_contour_features"]
    )


def test_contouring_options_reach_the_engine_in_its_units():
    """Areas over the Earth's radius squared, distances over its radius.

    A misplaced square is a factor of 6,371 out, which keeps every continent, or none, rather
    than failing.
    """
    from gplately.grids.continent_contouring import _contourer_kwargs

    earth_radius_km = pygplates.Earth.mean_radius_in_kms
    options = dict(
        point_spacing_degrees=0.5,
        area_threshold_square_kms=4e6,
        buffer_and_gap_distance_kms=100.0,
        polygon_buffer_and_gap_distance_kms=None,
        exclusion_area_threshold_square_kms=8e5,
        separation_distance_threshold_radians=0.01,
    )
    assert _contourer_kwargs(**options) == pytest.approx(
        {
            "continent_contouring_point_spacing_degrees": 0.5,
            "continent_contouring_area_threshold_steradians": 4e6 / earth_radius_km**2,
            "continent_contouring_buffer_and_gap_distance_radians": 100.0
            / earth_radius_km,
            "continent_exclusion_area_threshold_steradians": 8e5 / earth_radius_km**2,
            "continent_separation_distance_threshold_radians": 0.01,
        },
        rel=1e-15,
    )
    options.update(
        buffer_and_gap_distance_kms=None, polygon_buffer_and_gap_distance_kms=50.0
    )
    assert _contourer_kwargs(**options)[
        "continent_polygon_buffer_and_gap_distance_radians"
    ] == pytest.approx(50.0 / earth_radius_km, rel=1e-15)


def test_an_area_threshold_in_square_kms_keeps_what_steradians_keep():
    """4 million square kilometres, between a continent of about 3 million and one of about 5
    million (as contoured), keeps the larger: as the engine does with 4 million over the
    Earth's radius squared steradians."""
    # Of about 2.8 and 4.9 million square kilometres (contoured half a degree outside them).
    features = [_square_continent(0.0, 7.5), _square_continent(90.0, 10.0)]
    common = dict(
        continent_polygon_features=features,
        times=[0.0],
        point_spacing_degrees=1.0,
        nprocs=1,
    )
    contour_features = gplately.generate_continent_contours(
        pygplates.RotationModel([]), area_threshold_square_kms=4e6, **common
    )["continent_contour_features"]
    [contour] = [
        geometry
        for feature in contour_features
        for geometry in feature.get_geometries()
    ]
    assert min(lon for _, lon in (point.to_lat_lon() for point in contour)) > 70.0

    earth_radius_km = pygplates.Earth.mean_radius_in_kms
    engine = gplately.ContinentContouring(
        pygplates.RotationModel([]),
        features,
        1.0,
        continent_contouring_area_threshold_steradians=4e6 / earth_radius_km**2,
        continent_exclusion_area_threshold_steradians=8e5 / earth_radius_km**2,
    )
    [continent] = engine.get_contoured_continents(0.0)
    [engine_contour] = continent.get_contours()
    assert [point.to_xyz() for point in contour] == [
        point.to_xyz() for point in engine_contour
    ]

    # Both, without the threshold.
    assert (
        len(
            gplately.generate_continent_contours(
                pygplates.RotationModel([]), area_threshold_square_kms=0.0, **common
            )["continent_contour_features"]
        )
        == 2
    )


def test_threshold_functions_are_converted_keeping_their_arguments():
    """The engine decides what to pass a function by how many arguments it takes."""
    import inspect

    from gplately.grids.continent_contouring import _in_engine_units

    class Schedule:
        def __call__(self, time, continent, polygons):
            return 3.0 * time

    for function, arguments in (
        (lambda time: 2.0 * time, (5.0,)),
        (lambda time, continent: 2.0 * time, (5.0, None)),
        (lambda time, continent, polygons: 2.0 * time, (5.0, None, None)),
        (Schedule(), (5.0, None, None)),
    ):
        converted = _in_engine_units("distance_kms", function, 2.0, max_arguments=3)
        assert len(inspect.signature(converted).parameters) == len(arguments)
        assert converted(*arguments) == function(*arguments) / 2.0
    assert _in_engine_units("distance_kms", 6.0, 2.0) == 3.0
    assert _in_engine_units("distance_kms", None, 2.0) is None
    # Anything that is a number, as before.
    import decimal

    assert _in_engine_units("distance_kms", np.array(6.0), 2.0) == 3.0
    assert _in_engine_units("distance_kms", decimal.Decimal("6"), 2.0) == 3.0

    with pytest.raises(TypeError, match="1 \\(the time\\)"):
        _in_engine_units("area_kms", lambda time, continent: 1.0, 2.0)
    with pytest.raises(TypeError, match="1 to 3"):
        _in_engine_units("distance_kms", lambda a, b, c, d: 1.0, 2.0, max_arguments=3)
    with pytest.raises(ValueError, match="must not be negative, not -1.0"):
        _in_engine_units("distance_kms", -1.0, 2.0)
    # (Not "must not be negative", which neither is.)
    for bad in (float("nan"), float("inf")):
        with pytest.raises(ValueError, match="distance_kms must be a finite number"):
            _in_engine_units("distance_kms", bad, 2.0)
    for bad in (True, "100"):
        with pytest.raises(TypeError, match="must be a number"):
            _in_engine_units("distance_kms", bad, 2.0)

    # What a function returns is checked as a number is, when it is called (in radians too).
    for per_engine_unit in (2.0, 1.0):
        negative = _in_engine_units("distance_kms", lambda time: -1.0, per_engine_unit)
        with pytest.raises(ValueError, match="distance_kms's function, at 5.0 Ma"):
            negative(5.0)
        not_a_number = _in_engine_units(
            "distance_kms", lambda time: "x", per_engine_unit
        )
        with pytest.raises(TypeError, match="not a number"):
            not_a_number(5.0)


def _simple_paleobathymetry_buffer_and_gap_ramp(ramp_cfg, earth_r):
    """simple_paleobathymetry's _make_buffer_and_gap_ramp() (generate_continent_contours.py at
    EarthByte/simple_paleobathymetry 32789a0), transcribed."""
    pre_rad = math.radians(float(ramp_cfg.get("pre_pangea_distance_degrees", 2.5)))
    post_rad = math.radians(float(ramp_cfg.get("post_pangea_distance_degrees", 0.0)))
    pre_time = float(ramp_cfg.get("pre_pangea_time_ma", 300))
    post_time = float(ramp_cfg.get("post_pangea_time_ma", 250))
    area_threshold_sr = float(
        ramp_cfg.get("small_continent_area_threshold_square_kms", 500000)
    ) / (earth_r * earth_r)

    def buffer_and_gap(time, contoured_continent):
        if time > pre_time:
            distance_rad = pre_rad
        elif time < post_time:
            distance_rad = post_rad
        else:
            interp = float(time - post_time) / (pre_time - post_time)
            distance_rad = interp * pre_rad + (1 - interp) * post_rad

        area_sr = contoured_continent.get_area()
        if area_sr < area_threshold_sr:
            distance_rad *= area_sr / area_threshold_sr
        return distance_rad

    return buffer_and_gap


@pytest.mark.parametrize(
    "ramp_cfg",
    [
        {},
        {
            "pre_pangea_time_ma": 1000,
            "post_pangea_time_ma": 200,
            "pre_pangea_distance_degrees": 3.0,
            "post_pangea_distance_degrees": 0.5,
            "small_continent_area_threshold_square_kms": 1000000,
        },
    ],
)
def test_buffer_and_gap_ramp_matches_simple_paleobathymetry(ramp_cfg):
    import pickle

    from gplately import continent_contouring_buffer_and_gap_ramp

    earth_radius_km = pygplates.Earth.mean_radius_in_kms

    class Continent:
        def __init__(self, area_square_kms):
            self.area_steradians = area_square_kms / earth_radius_km**2

        def get_area(self):
            return self.area_steradians

    original = _simple_paleobathymetry_buffer_and_gap_ramp(ramp_cfg, earth_radius_km)
    ramp = continent_contouring_buffer_and_gap_ramp(
        **{
            name: ramp_cfg[key]
            for name, key in (
                ("pre_pangea_time", "pre_pangea_time_ma"),
                ("post_pangea_time", "post_pangea_time_ma"),
                ("pre_pangea_distance_degrees", "pre_pangea_distance_degrees"),
                ("post_pangea_distance_degrees", "post_pangea_distance_degrees"),
                (
                    "small_continent_area_threshold_square_kms",
                    "small_continent_area_threshold_square_kms",
                ),
            )
            if key in ramp_cfg
        }
    )
    # It pickles (with the standard library), and says what it is.
    ramp = pickle.loads(pickle.dumps(ramp))
    assert repr(ramp).startswith("continent_contouring_buffer_and_gap_ramp(")
    for time in (
        0.0,
        100.0,
        199.0,
        200.0,
        249.0,
        250.0,
        275.0,
        300.0,
        301.0,
        999.0,
        1001.0,
    ):
        for area in (1.0e4, 2.5e5, 5.0e5, 8.0e5, 1.0e6, 2.0e7):
            continent = Continent(area)
            # In km, for buffer_and_gap_distance_kms.
            assert ramp(time, continent) / earth_radius_km == pytest.approx(
                original(time, continent), rel=1e-14, abs=1e-18
            )


def test_buffer_and_gap_ramp_checks_its_values():
    from gplately import continent_contouring_buffer_and_gap_ramp

    with pytest.raises(ValueError, match="must be older"):
        continent_contouring_buffer_and_gap_ramp(
            pre_pangea_time=250.0, post_pangea_time=250.0
        )
    with pytest.raises(ValueError, match="pre_pangea_distance_degrees"):
        continent_contouring_buffer_and_gap_ramp(pre_pangea_distance_degrees=-1.0)


def test_passive_margins_take_a_buffer_per_polygon_or_per_continent_not_both(
    monkeypatch, gplately_muller_reconstruction_files, gplately_muller_static_geometries
):
    from gplately.grids import continent_contouring as continent_contouring_module

    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, continental_polygons, _ = gplately_muller_static_geometries
    common = dict(
        rotation_model=rotation_model,
        continent_polygon_features=continental_polygons,
        topological_features=topology_features,
        times=[0.0],
        point_spacing_degrees=2.0,
        nprocs=1,
    )
    with pytest.raises(ValueError, match="not both"):
        generate_passive_margins(
            buffer_and_gap_distance_kms=100.0,
            polygon_buffer_and_gap_distance_kms=100.0,
            **common,
        )
    # The ramp scales by a contoured continent's area, so it is not for polygons.
    with pytest.raises(TypeError, match="pass it as buffer_and_gap_distance_kms"):
        generate_passive_margins(
            polygon_buffer_and_gap_distance_kms=gplately.continent_contouring_buffer_and_gap_ramp(),
            **common,
        )

    # What the engine is given: the polygon buffer in radians, and no continent buffer.
    given = []

    class Stop(Exception):
        pass

    def record(rotation_model, continent_features, **kwargs):
        given.append(kwargs)
        raise Stop

    monkeypatch.setattr(continent_contouring_module, "ContinentContouring", record)
    earth_radius_km = pygplates.Earth.mean_radius_in_kms
    for polygon_buffer in (111.0, lambda time, polygon: 111.0):
        with pytest.raises(Stop):
            generate_passive_margins(
                polygon_buffer_and_gap_distance_kms=polygon_buffer, **common
            )
    for kwargs in given:
        assert kwargs["continent_contouring_buffer_and_gap_distance_radians"] is None
        polygon_buffer = kwargs["continent_polygon_buffer_and_gap_distance_radians"]
        if callable(polygon_buffer):
            polygon_buffer = polygon_buffer(0.0, None)
        assert polygon_buffer == pytest.approx(111.0 / earth_radius_km)
    monkeypatch.undo()

    # And the engine takes it.
    result = generate_passive_margins(
        polygon_buffer_and_gap_distance_kms=lambda time, polygon: 50.0, **common
    )
    assert len(result["continent_contour_features"]) > 0


def test_passive_margins_return_the_subduction_zones_that_made_margins_active(
    gplately_muller_reconstruction_files, gplately_muller_static_geometries
):
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, continental_polygons, _ = gplately_muller_static_geometries
    result = generate_passive_margins(
        rotation_model=rotation_model,
        continent_polygon_features=continental_polygons,
        topological_features=topology_features,
        times=[0.0, 10.0],
        point_spacing_degrees=2.0,
        time_step=10.0,
        nprocs=1,
    )
    # One feature per subduction zone bounding plates at each time, as
    # create_passive_margins.py writes them.
    expected = 0
    for time in (0.0, 10.0):
        shared_boundary_sections = []
        pygplates.resolve_topologies(
            topology_features,
            rotation_model,
            [],
            time,
            shared_boundary_sections,
        )
        expected += sum(
            section.get_feature().get_feature_type()
            == pygplates.FeatureType.gpml_subduction_zone
            for section in shared_boundary_sections
        )
    features = list(result["subduction_zone_features"])
    assert len(features) == expected > 0
    # Valid for their own time step, as the contours and margins are.

    begin, end = features[0].get_valid_time()
    assert begin == pytest.approx(5.0 - _VALID_TIME_EPSILON)
    assert end == pytest.approx(-5.0)


def test_each_contour_arc_is_tested_against_the_subduction_zones_once():
    """Finding an active edge and splitting the contour share each arc's test."""
    from gplately.grids.passive_margins import _passive_margin_polylines

    class CountedLines(list):
        iterations = 0

        def __iter__(self):
            CountedLines.iterations += 1
            return super().__iter__()

    # A closed ring of 8 arcs, the last two near a subduction zone.
    ring = [(0.0, longitude) for longitude in range(0, 80, 10)]
    contour = pygplates.PolylineOnSphere(ring + [ring[0]])
    subduction_zone = pygplates.PolylineOnSphere([(-1.0, 65.0), (-1.0, 75.0)])
    margins = _passive_margin_polylines(contour, CountedLines([subduction_zone]), 0.01)
    assert CountedLines.iterations == 8
    assert len(margins) == 1


def test_gpm_buffer_and_gap_ramp_options():
    from gplately.commands._contouring_args import _contouring_kwargs

    def buffer_and_gap(args):
        return _contouring_kwargs(args).get("buffer_and_gap_distance_kms")

    parser = _build_subparser(passive_margins_cmd.add_parser)

    args = parser.parse_args(
        ["gpm", "outdir", "--buffer-and-gap-ramp", "--ramp-pre-pangea-degrees", "3"]
    )
    ramp = buffer_and_gap(args)
    assert ramp.pre_pangea_distance_degrees == 3.0
    # The rest are continent_contouring_buffer_and_gap_ramp()'s defaults.
    assert (ramp.pre_pangea_time, ramp.post_pangea_time) == (300.0, 250.0)

    # A constant distance otherwise.
    args = parser.parse_args(["gpm", "outdir", "--buffer-and-gap-km", "50"])
    assert buffer_and_gap(args) == 50.0
    # None, the library's default, given neither.
    assert buffer_and_gap(parser.parse_args(["gpm", "outdir"])) is None

    # Not both; and the ramp's values only with the ramp.
    with pytest.raises(SystemExit):
        parser.parse_args(
            ["gpm", "outdir", "--buffer-and-gap-km", "50", "--buffer-and-gap-ramp"]
        )
    args = parser.parse_args(["gpm", "outdir", "--ramp-pre-pangea-time", "400"])
    with pytest.raises(ValueError, match="--ramp-pre-pangea-time"):
        buffer_and_gap(args)
    # A bad value is reported in terms of the flags.
    args = parser.parse_args(
        ["gpm", "outdir", "--buffer-and-gap-ramp", "--ramp-pre-pangea-time", "200"]
    )
    with pytest.raises(
        ValueError, match="--ramp-pre-pangea-time .* older than --ramp-post-pangea-time"
    ):
        buffer_and_gap(args)


# -- The contouring engine (ContinentContouring) ----------------------------------


def _continent_band(south, north):
    """Continental polygons covering latitudes `south` to `north` all round the globe."""
    features = []
    for west in range(-180, 180, 45):
        longitudes = np.arange(west, west + 45.5, 1.0)
        polygon = pygplates.PolygonOnSphere(
            [(south, lon) for lon in longitudes]
            + [(north, lon) for lon in longitudes[::-1]]
        )
        feature = pygplates.Feature()
        feature.set_geometry(polygon)
        feature.set_reconstruction_plate_id(0)
        features.append(feature)
    return features


@pytest.mark.parametrize(
    "south, north, continent_polygons, ocean_polygons, inside, outside",
    [
        # A cap round the south pole, its contour crossing the dateline: one polygon.
        (-90.0 + 1e-6, -70.0, 1, 0, [(-80.0, 179.0), (-89.0, 0.0)], [(0.0, 0.0)]),
        # Bigger than a hemisphere: the globe except two oceanic caps.
        (-40.0, 70.0, 0, 2, [(0.0, 179.0), (60.0, 0.0)], [(80.0, 0.0), (-60.0, 0.0)]),
        # A band round the globe, smaller than a hemisphere but on the larger side of both
        # its contours: likewise the globe except two caps.
        (-20.0, 20.0, 0, 2, [(0.0, -179.0), (10.0, 90.0)], [(60.0, 0.0), (-60.0, 0.0)]),
    ],
)
def test_continents_that_wrap_round_the_globe_are_contoured(
    south, north, continent_polygons, ocean_polygons, inside, outside
):
    """pyGPlates 1.1 makes a ring's inside its smaller side, which the engine's polygons rely on."""
    import gplately.ptt.continent_contours as continent_contours_module

    # The engine, from where users find it.
    assert gplately.ContinentContouring is continent_contours_module.ContinentContouring
    assert gplately.ContouredContinent is continent_contours_module.ContouredContinent

    contouring = gplately.ContinentContouring(
        pygplates.RotationModel([]), _continent_band(south, north), 1.0
    )
    [continent] = contouring.get_contoured_continents(0.0)
    assert len(continent.get_continent_polygons()) == continent_polygons
    assert len(continent.get_ocean_polygons()) == ocean_polygons
    assert len(continent.get_contours()) == continent_polygons + ocean_polygons

    # Marching squares puts a contour midway between the grid points either side of it, so
    # half a grid spacing (0.5 degrees) outside the polygons' edges.
    contoured_south = max(south - 0.5, -90.0)
    contoured_north = min(north + 0.5, 90.0)
    contoured_area = (
        2
        * math.pi
        * (
            math.sin(math.radians(contoured_north))
            - math.sin(math.radians(contoured_south))
        )
    )
    assert continent.get_area() == pytest.approx(contoured_area, abs=0.005)
    if ocean_polygons:
        assert continent.get_area() == pytest.approx(
            4 * math.pi
            - sum(polygon.get_area() for polygon in continent.get_ocean_polygons())
        )

    # Without a spatial tree of the points, which used to fail.
    points = [pygplates.PointOnSphere(*lat_lon) for lat_lon in inside + outside]
    assert list(continent.are_points_inside(points)) == [True] * len(inside) + [
        False
    ] * len(outside)


def test_contouring_reads_continental_polygons_from_files_once(tmp_path):
    """Not at every time they are reconstructed."""
    filename = str(tmp_path / "continents.gpml")
    pygplates.FeatureCollection(_continent_band(-20.0, 20.0)).write(filename)
    contouring = gplately.ContinentContouring(
        pygplates.RotationModel([]), filename, 2.0
    )
    assert len(contouring.continent_features) == 8
    assert all(
        isinstance(feature, pygplates.Feature)
        for feature in contouring.continent_features
    )
    [continent] = contouring.get_contoured_continents(0.0)
    assert len(continent.get_ocean_polygons()) == 2


def test_public_api_exports_passive_margins():
    from gplately.grids import continent_contouring as continent_contouring_module

    for name in (
        "continent_contouring_buffer_and_gap_ramp",
        "generate_continent_contours",
    ):
        _assert_public(name)
        assert name in continent_contouring_module.__all__
    _assert_public("generate_passive_margins")
    # Private: Step 2's grid of points, and a step of generate_passive_margins().
    for name in ("_generate_input_points_grid", "_passive_margin_polylines"):
        assert not hasattr(gplately, name)


def test_continent_contours_are_those_passive_margins_are_found_in(
    tmp_path, gplately_muller_reconstruction_files, gplately_muller_static_geometries
):
    """generate_continent_contours() is generate_passive_margins()'s contouring, alone."""
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, continental_polygons, _ = gplately_muller_static_geometries
    kwargs = dict(
        rotation_model=rotation_model,
        continent_polygon_features=continental_polygons,
        times=[0.0, 50.0],
        time_step=50.0,
        point_spacing_degrees=2.0,
        buffer_and_gap_distance_kms=gplately.continent_contouring_buffer_and_gap_ramp(),
        anchor_plate_id=701,
        nprocs=1,
    )
    contours = gplately.generate_continent_contours(
        output_directory=str(tmp_path), **kwargs
    )
    margins = generate_passive_margins(topological_features=topology_features, **kwargs)

    assert set(contours) == {"continent_contour_features", "continent_masks"}
    contour_features = list(contours["continent_contour_features"])
    margin_contour_features = list(margins["continent_contour_features"])
    assert len(contour_features) == len(margin_contour_features) > 0
    for a, b in zip(contour_features, margin_contour_features):
        assert a.get_valid_time() == b.get_valid_time()
        assert a.get_reconstruction_plate_id() == b.get_reconstruction_plate_id() == 701
        assert list(a.get_geometry().to_lat_lon_list()) == list(
            b.get_geometry().to_lat_lon_list()
        )
    assert list(contours["continent_masks"]) == [0.0, 50.0]
    for time, mask in margins["continent_masks"].items():
        np.testing.assert_array_equal(contours["continent_masks"][time], mask)
    # The contours and masks, and nothing of passive margins.
    assert sorted(path.name for path in tmp_path.iterdir()) == [
        "continent_contour_features.gpmlz",
        "continent_mask_0.nc",
        "continent_mask_50.nc",
    ]


def test_continent_contours_and_passive_margins_default_alike():
    from gplately.grids.continent_contouring import _CONTOUR_OPTIONS

    contours = inspect.signature(gplately.generate_continent_contours).parameters
    margins = inspect.signature(generate_passive_margins).parameters
    assert set(contours) == set(margins) - {
        "topological_features",
        "max_distance_of_subduction_from_active_margin_kms",
    }
    for name in contours:
        assert contours[name].default == margins[name].default, name
    assert set(_CONTOUR_OPTIONS) <= set(contours)


@pytest.mark.parametrize(
    "kwargs, error, message",
    [
        ({"point_spacing_degrees": 0.0}, ValueError, "positive"),
        ({"area_threshold_square_kms": -1.0}, ValueError, "must not be negative"),
        (
            {
                "buffer_and_gap_distance_kms": 1.0,
                "polygon_buffer_and_gap_distance_kms": 1.0,
            },
            ValueError,
            "not both",
        ),
    ],
)
def test_continent_contours_check_their_options_before_loading(kwargs, error, message):
    with pytest.raises(error, match=message):
        gplately.generate_continent_contours(
            "no-such-rotations.rot",
            continent_polygon_features="no-such-continents.gpml",
            times=[0.0],
            **kwargs,
        )


# =============================================================================
# gplately.lib.shortest_path -- shortest-path-around-obstacles engine backing
# generate_passive_margin_distance_grids()'s continent_obstacle_features option
# =============================================================================


def test_routed_distance_around_obstacle_is_longer_than_great_circle():
    grid = shortest_path.Grid(subdivision_depth=5)  # ~2.8 degree spacing

    # A square "continent" straddling the equator between longitude -10 and 10.
    obstacle = pygplates.PolygonOnSphere([(20, -10), (20, 10), (-20, 10), (-20, -10)])
    obstacle_grid = grid.create_obstacle_grid([obstacle])

    source = pygplates.PointOnSphere(0.0, -30.0)
    distance_grid = obstacle_grid.create_distance_grid([source])

    # Directly on the other side of the obstacle: a great-circle line would cut through it.
    target = pygplates.PointOnSphere(0.0, 30.0)
    routed_distance = distance_grid.shortest_distance(target)
    great_circle_distance = pygplates.GeometryOnSphere.distance(source, target)

    assert routed_distance is not None
    assert routed_distance > great_circle_distance


def test_routed_distance_matches_great_circle_when_path_is_clear():
    grid = shortest_path.Grid(subdivision_depth=5)

    obstacle = pygplates.PolygonOnSphere([(20, -10), (20, 10), (-20, 10), (-20, -10)])
    obstacle_grid = grid.create_obstacle_grid([obstacle])

    source = pygplates.PointOnSphere(0.0, -30.0)
    distance_grid = obstacle_grid.create_distance_grid([source])

    # Same side as the source, well away from the obstacle: no detour needed.
    target = pygplates.PointOnSphere(0.0, -35.0)
    routed_distance = distance_grid.shortest_distance(target)
    great_circle_distance = pygplates.GeometryOnSphere.distance(source, target)

    assert routed_distance is not None
    # Grid discretisation introduces a small amount of noise, but a clear path should stay
    # close to the great-circle distance.
    assert routed_distance == pytest.approx(
        great_circle_distance, abs=math.radians(1.0)
    )


def test_target_unreachable_when_completely_enclosed():
    grid = shortest_path.Grid(subdivision_depth=5)

    # A source inside a fully-enclosed obstacle can't reach a target outside it (and vice
    # versa) -- here we enclose the *target* instead, with the source outside.
    enclosing_obstacle = pygplates.PolygonOnSphere([(5, -5), (5, 5), (-5, 5), (-5, -5)])
    obstacle_grid = grid.create_obstacle_grid([enclosing_obstacle])

    source = pygplates.PointOnSphere(0.0, -60.0)
    # distance_threshold_radians small enough that the long way around is excluded.
    distance_grid = obstacle_grid.create_distance_grid(
        [source], distance_threshold_radians=math.radians(30.0)
    )

    target = pygplates.PointOnSphere(0.0, 60.0)
    routed_distance = distance_grid.shortest_distance(target)
    assert routed_distance is None


@pytest.mark.parametrize("subdivision_depth", [1, 2])
def test_the_coarsest_routing_grids_still_route(subdivision_depth):
    """Depth was hardwired at 6 in the original. Now that it is a parameter, the coarsest
    grids must still route around an obstacle, if roughly."""
    grid = shortest_path.Grid(subdivision_depth=subdivision_depth)
    obstacle = pygplates.PolygonOnSphere([(20, -10), (20, 10), (-20, 10), (-20, -10)])
    source = pygplates.PointOnSphere(0.0, -30.0)
    distance_grid = grid.create_obstacle_grid([obstacle]).create_distance_grid([source])

    target = pygplates.PointOnSphere(0.0, 30.0)
    routed_distance = distance_grid.shortest_distance(target)
    assert routed_distance is not None
    assert routed_distance > pygplates.GeometryOnSphere.distance(source, target)


def test_routed_distances_around_a_wall_are_the_known_ones():
    """A wall (a line up a meridian) between a source and a target on the equator: the
    shortest way around it passes the wall's northern end, the nearer one. The route along
    the grid's edges is a little longer than that."""
    wall = pygplates.PolylineOnSphere([(-40, 0), (25, 0)])
    island = pygplates.PolygonOnSphere([(10, 30), (10, 50), (-10, 50), (-10, 30)])
    source = pygplates.PointOnSphere(0, -20)
    grid = shortest_path.Grid(subdivision_depth=5)
    distance_grid = grid.create_obstacle_grid([wall, island]).create_distance_grid(
        [source]
    )

    target = pygplates.PointOnSphere(0, 20)
    northern_end = pygplates.PointOnSphere(25, 0)
    around_the_wall = pygplates.GeometryOnSphere.distance(
        source, northern_end
    ) + pygplates.GeometryOnSphere.distance(northern_end, target)
    routed_distance = distance_grid.shortest_distance(target)
    assert around_the_wall < routed_distance < 1.06 * around_the_wall

    # The distances this grid gave before its obstacle tests, its Dijkstra's algorithm and
    # its interpolation were rewritten to work on arrays: none of that may change a result.
    # (The targets are beyond the wall, beyond the island, beside the wall's ends, inside the
    # island, next to the source, and near each pole.)
    targets_and_distances = [
        ((0, 20), 1.1588172161514836),
        ((0, 60), 1.7057450001816672),
        ((30, 10), 0.7504660657299501),
        ((-50, 5), 0.9665538821343006),
        ((0, 40), 1.4067489904608796),
        ((5, -25), 0.13159396111262678),
        ((80, 100), 1.7035430034467753),
        ((-89.9, 0), 1.5566987480671253),
    ]
    targets = [pygplates.PointOnSphere(*target) for target, _ in targets_and_distances]
    expected = [distance for _, distance in targets_and_distances]
    assert [distance_grid.shortest_distance(target) for target in targets] == (
        pytest.approx(expected, rel=1e-9)
    )
    np.testing.assert_allclose(
        distance_grid.shortest_distances(targets), expected, rtol=1e-9
    )

    # With a distance threshold of 70 degrees (1.22 radians), the same distances where they
    # are within it. And for the target inside the island, which is given the distance of a
    # node outside the island (within the threshold) plus its own distance from that node.
    distance_grid = grid.create_obstacle_grid([wall, island]).create_distance_grid(
        [source], distance_threshold_radians=math.radians(70)
    )
    expected = [
        distance if distance < math.radians(70) or target == (0, 40) else None
        for target, distance in targets_and_distances
    ]
    assert expected.count(None) == 3
    assert [distance_grid.shortest_distance(target) for target in targets] == [
        distance if distance is None else pytest.approx(distance, rel=1e-9)
        for distance in expected
    ]
    np.testing.assert_allclose(
        distance_grid.shortest_distances(targets),
        [np.nan if distance is None else distance for distance in expected],
        rtol=1e-9,
    )


@pytest.mark.parametrize("subdivision_depth", [1, 2, 4])
def test_routing_grid_neighbours_are_a_5x5_pattern_without_its_corners(
    subdivision_depth,
):
    """A node's neighbours are the nodes one or two rows and columns away, apart from the
    four corners of that 5x5 square and the four in line with the node two away: 16 of them,
    or fewer beside the bottom and top rows. Columns wrap around the dateline."""
    grid = shortest_path.Grid(subdivision_depth=subdivision_depth)
    num_latitudes, num_longitudes = grid.num_latitudes, grid.num_longitudes
    assert len(grid.node_points) == num_latitudes * num_longitudes

    offsets = [
        (lat_offset, lon_offset)
        for lat_offset in range(-2, 3)
        for lon_offset in range(-2, 3)
        if sorted((abs(lat_offset), abs(lon_offset))) in ([0, 1], [1, 1], [1, 2])
    ]
    assert len(offsets) == 16
    all_neighbours = []
    for node_index, node_point in enumerate(grid.node_points):
        lat_index, lon_index = divmod(node_index, num_longitudes)
        assert node_point.to_lat_lon() == pytest.approx(
            (
                -90 + (lat_index + 0.5) * grid.grid_spacing_degrees,
                -180 + (lon_index + 0.5) * grid.grid_spacing_degrees,
            )
        )
        expected = {
            (lat_index + lat_offset) * num_longitudes
            + (lon_index + lon_offset) % num_longitudes
            for lat_offset, lon_offset in offsets
            if 0 <= lat_index + lat_offset < num_latitudes
        }
        neighbours = grid.get_neighbour_grid_nodes(node_index)
        all_neighbours.append(neighbours)
        assert len(neighbours) == len(expected)
        assert {neighbour for _, neighbour in neighbours} == expected
        # The length of the edge to each is the distance pyGPlates measures.
        assert neighbours == [
            (
                pygplates.GeometryOnSphere.distance(
                    node_point, grid.node_points[neighbour]
                ),
                neighbour,
            )
            for _, neighbour in neighbours
        ]
    # Each is its neighbours' neighbour, the same distance away.
    for node_index, neighbours in enumerate(all_neighbours):
        for length, neighbour in neighbours:
            assert (length, node_index) in all_neighbours[neighbour]


def _unit_vectors(rng, count):
    vectors = rng.normal(size=(count, 3))
    return vectors / np.linalg.norm(vectors, axis=1)[:, np.newaxis]


def _points_along(start, direction, distance):
    """The points `distance` (radians) from each `start`, towards each `direction`: unit
    vectors, with every direction at right angles to its start."""
    distance = np.broadcast_to(distance, start.shape[:1])[:, np.newaxis]
    points = np.cos(distance) * start + np.sin(distance) * direction
    return points / np.linalg.norm(points, axis=1)[:, np.newaxis]


def _right_angle_directions(rng, start):
    directions = np.cross(start, _unit_vectors(rng, start.shape[0]))
    return directions / np.linalg.norm(directions, axis=1)[:, np.newaxis]


def test_arcs_are_classified_as_crossing_or_apart_only_when_pygplates_agrees():
    """Whether an edge of the routing grid is blocked is decided by arithmetic on arrays
    wherever that is safe, and by pyGPlates otherwise. What is safe: arcs called crossing
    must be a distance of zero apart to pyGPlates, arcs called apart must not be, and the
    arcs left for pyGPlates must be few."""
    rng = np.random.default_rng(12)

    # Arcs 'a' like a grid's edges (up to about 100 degrees long), and arcs 'b' like the
    # segments of obstacles (any length, including none), near enough to often cross.
    count = 6000
    a_start = _unit_vectors(rng, count)
    a_direction = _right_angle_directions(rng, a_start)
    a_length = rng.uniform(0.01, 1.7, count)
    a_end = _points_along(a_start, a_direction, a_length)
    a_middle = _points_along(a_start, a_direction, rng.uniform(0, 1, count) * a_length)
    b_start = _points_along(
        a_middle, _right_angle_directions(rng, a_middle), rng.uniform(0, 0.5, count)
    )
    b_end = _points_along(
        b_start,
        _right_angle_directions(rng, b_start),
        rng.choice([0.0, 1e-9, 1e-4, 0.01, 0.3, 1.0, 2.9], count)
        * rng.uniform(0.5, 1, count),
    )
    num_random = count

    # And arcs 'b' that only just reach 'a', or only just do not: starting from a little to
    # one side of a position along 'a' (or beyond its ends, or exactly on it) and heading
    # away. pyGPlates calls anything within 1.4e-6 radians touching.
    count = 4000
    along = rng.choice([-1e-3, -1e-6, 0.0, 1e-7, 0.3, 0.5, 1.0, 1.0 + 1e-6], count)
    a_start_2 = _unit_vectors(rng, count)
    a_direction_2 = _right_angle_directions(rng, a_start_2)
    a_length_2 = rng.uniform(0.01, 1.7, count)
    a_end_2 = _points_along(a_start_2, a_direction_2, a_length_2)
    on_a = _points_along(a_start_2, a_direction_2, along * a_length_2)
    sideways = np.cross(a_start_2, a_end_2)
    sideways /= np.linalg.norm(sideways, axis=1)[:, np.newaxis]
    offset = rng.choice([0.0, 1e-12, 1e-8, 1e-6, 2e-6, 9e-6, 2e-5, 1e-3], count)
    b_start_2 = _points_along(on_a, sideways, offset)
    b_direction_2 = sideways + rng.choice([0.0, 0.3, 30.0], count)[
        :, np.newaxis
    ] * _unit_vectors(rng, count)
    b_direction_2 = np.cross(np.cross(b_start_2, b_direction_2), b_start_2)
    b_direction_2 /= np.linalg.norm(b_direction_2, axis=1)[:, np.newaxis]
    b_end_2 = _points_along(
        b_start_2, b_direction_2, rng.choice([0.0, 1e-5, 0.02, 1.5, 3.0], count)
    )

    def as_points(xyz):
        return [pygplates.PointOnSphere(*vector) for vector in xyz.tolist()]

    a_start_points = as_points(np.concatenate((a_start, a_start_2)))
    a_end_points = as_points(np.concatenate((a_end, a_end_2)))
    b_start_points = as_points(np.concatenate((b_start, b_start_2)))
    b_end_points = as_points(np.concatenate((b_end, b_end_2)))
    # The coordinates pyGPlates holds, which are what a grid and its obstacles are tested on.
    a_start, a_end, b_start, b_end = (
        np.array([point.to_xyz() for point in points])
        for points in (a_start_points, a_end_points, b_start_points, b_end_points)
    )
    a_normal = np.cross(a_start, a_end)
    a_normal /= np.linalg.norm(a_normal, axis=1)[:, np.newaxis]

    crosses, uncertain = shortest_path._classify_crossings(
        a_start, a_end, a_normal, b_start, b_end
    )
    touches = np.array(
        [
            pygplates.GeometryOnSphere.distance(
                pygplates.PolylineOnSphere((a_start_point, a_end_point)),
                pygplates.PolylineOnSphere((b_start_point, b_end_point)),
                1e-4,
            )
            == 0
            for a_start_point, a_end_point, b_start_point, b_end_point in zip(
                a_start_points, a_end_points, b_start_points, b_end_points
            )
        ]
    )
    assert not (crosses & uncertain).any()
    assert touches[crosses].all()
    assert not touches[~crosses & ~uncertain].any()
    # Both answers occur in each set of arcs, and both ways among those left to pyGPlates.
    for arcs, at_least in ((slice(0, num_random), 300), (slice(num_random, None), 30)):
        assert crosses[arcs].sum() > at_least
        assert (~crosses & ~uncertain)[arcs].sum() > at_least
    assert touches[uncertain].sum() > 300
    assert (~touches[uncertain]).sum() > 100
    # Arcs that are not contrived to nearly touch are hardly ever left to pyGPlates.
    assert uncertain[:num_random].mean() < 0.01


def _awkward_obstacles(rng, grid):
    """Obstacles of every kind `ObstacleGrid` accepts, placed at random, and others placed
    where they are hardest to get right: on, along and only just short of a grid's edges.
    """
    node_points = grid.node_points
    num_nodes = len(node_points)

    def random_point():
        return pygplates.PointOnSphere(*_unit_vectors(rng, 1)[0].tolist())

    def around(centre, radius, count, least=0.6):
        """Points in a ring around the point `centre`, in order: each between `least` times
        `radius` (radians) and `radius` from it."""
        centre_xyz = np.array([centre.to_xyz()])
        east = _right_angle_directions(rng, centre_xyz)
        north = np.cross(centre_xyz, east)
        return [
            pygplates.PointOnSphere(
                *_points_along(
                    centre_xyz,
                    math.cos(angle) * east + math.sin(angle) * north,
                    radius * rng.uniform(least, 1.0),
                )[0].tolist()
            )
            for angle in np.sort(rng.uniform(0, 2 * math.pi, count))
        ]

    def towards(point1, point2, distance):
        """The point this `distance` (radians) from one point, towards the other."""
        start = np.array([point1.to_xyz()])
        direction = np.cross(np.cross(start, [point2.to_xyz()]), start)
        direction /= np.linalg.norm(direction)
        return pygplates.PointOnSphere(
            *_points_along(start, direction, distance)[0].tolist()
        )

    def between(point1, point2, fraction):
        """The point this `fraction` of the way along the arc from one point to the other."""
        return towards(
            point1,
            point2,
            fraction * pygplates.GeometryOnSphere.distance(point1, point2),
        )

    def random_edge():
        node_index = int(rng.integers(num_nodes))
        neighbours = grid.get_neighbour_grid_nodes(node_index)
        _, neighbour = neighbours[int(rng.integers(len(neighbours)))]
        return node_points[node_index], node_points[neighbour]

    obstacles = []
    # Polygons, from continents down to islands smaller than the grid's cells: some
    # clockwise and some not, and one with a hole in it.
    for radius in (0.6, 0.4, 0.3, 0.2, 0.2, 0.1, 0.05, 0.01, 0.01, 1e-3):
        ring = around(random_point(), radius, int(rng.integers(3, 12)))
        obstacles.append(pygplates.PolygonOnSphere(ring[:: rng.choice([1, -1])]))
    centre = random_point()
    obstacles.append(
        pygplates.PolygonOnSphere(around(centre, 0.5, 9), [around(centre, 0.2, 5)])
    )
    # A polygon around most of a hemisphere: too wide for its inside to be assumed.
    obstacles.append(
        pygplates.PolygonOnSphere(
            around(pygplates.PointOnSphere(80, 30), 1.45, 14, least=1.0)
        )
    )
    # Lines, short and long (with arcs of nearly 150 degrees, and of all but 180 degrees),
    # and one that repeats a point (an arc of no length).
    for _ in range(8):
        ring = around(random_point(), rng.choice([0.05, 0.3, 0.8]), 6)
        obstacles.append(pygplates.PolylineOnSphere(ring[: int(rng.integers(2, 6))]))
    start = random_point()
    obstacles.append(
        pygplates.PolylineOnSphere([start, towards(start, random_point(), 2.6)])
    )
    start = random_point()
    obstacles.append(
        pygplates.PolylineOnSphere(
            [start, towards(start, random_point(), math.pi - 3e-6)]
        )
    )
    ring = around(random_point(), 0.2, 3)
    obstacles.append(pygplates.PolylineOnSphere([ring[0], ring[1], ring[1], ring[2]]))
    # Points: at random, on a node, and on an edge (which blocks the edge).
    obstacles.append(random_point())
    obstacles.append(node_points[int(rng.integers(num_nodes))])
    obstacles.append(
        pygplates.MultiPointOnSphere(
            [random_point(), between(*random_edge(), 0.3), random_point()]
        )
    )
    # Lines that end on an edge, at a node, and a little short of an edge: pyGPlates calls
    # anything within 1.4e-6 radians touching.
    for fraction in (0.0, 0.5, 1.0):
        obstacles.append(
            pygplates.PolylineOnSphere(
                [between(*random_edge(), fraction), random_point()]
            )
        )
    for gap in (1e-9, 1e-7, 1e-6, 2e-6, 5e-6, 2e-5):
        node_point, neighbour_point = random_edge()
        on_edge = between(node_point, neighbour_point, 0.4)
        far = around(on_edge, 0.3, 1)[0]
        obstacles.append(pygplates.PolylineOnSphere([towards(on_edge, far, gap), far]))

    # Lines from node to node: along a row, up a column (which lies along the edges of that
    # column), and along part of a diagonal edge.
    def node(row, column):
        return node_points[
            (grid.num_latitudes // 2 - 1 + row) * grid.num_longitudes
            + column % grid.num_longitudes
        ]

    obstacles.append(pygplates.PolylineOnSphere([node(0, 2), node(0, 5)]))
    obstacles.append(pygplates.PolylineOnSphere([node(0, 9), node(2, 9)]))
    diagonal = node(0, 12), node(1, 13)
    obstacles.append(
        pygplates.PolylineOnSphere([between(*diagonal, 0.2), between(*diagonal, 0.7)])
    )
    return obstacles


def _obstacle_grid_node_by_node(grid, obstacle_geometries):
    """What an `ObstacleGrid` works out, the slow and obvious way: which nodes are outside
    every obstacle polygon, and for each of those, the neighbours (also outside) that
    pyGPlates finds it can reach along an edge that touches no obstacle."""
    node_points = grid.node_points
    polygons = [
        geometry
        for geometry in obstacle_geometries
        if isinstance(geometry, pygplates.PolygonOnSphere)
    ]
    node_is_outside = [
        not any(polygon.is_point_in_polygon(node_point) for polygon in polygons)
        for node_point in node_points
    ]
    neighbours = []
    for node_index, node_point in enumerate(node_points):
        neighbours.append([])
        if not node_is_outside[node_index]:
            continue
        for length, neighbour in grid.get_neighbour_grid_nodes(node_index):
            if not node_is_outside[neighbour]:
                continue
            edge = pygplates.PolylineOnSphere((node_point, node_points[neighbour]))
            if not any(
                pygplates.GeometryOnSphere.distance(edge, geometry, 1e-4) == 0
                for geometry in obstacle_geometries
            ):
                neighbours[-1].append((length, neighbour))
    return node_is_outside, neighbours


@pytest.mark.parametrize("subdivision_depth, seed", [(2, 1), (3, 2), (3, 3), (4, 4)])
def test_obstacle_grid_is_what_pygplates_finds_node_by_node(
    subdivision_depth, seed, monkeypatch
):
    """The nodes inside obstacle polygons, and the edges that obstacles block, are found
    for all nodes and edges at once: they must be the ones pyGPlates finds when asked about
    each node and each edge. That includes the edges left to pyGPlates because an obstacle
    all but touches them, which the obstacles here are placed to make plenty of."""
    left_to_pygplates = []
    classify_crossings = shortest_path._classify_crossings

    def count(*args):
        crosses, uncertain = classify_crossings(*args)
        left_to_pygplates.append(int(uncertain.sum()))
        return crosses, uncertain

    monkeypatch.setattr(shortest_path, "_classify_crossings", count)

    grid = shortest_path.Grid(subdivision_depth=subdivision_depth)
    obstacles = _awkward_obstacles(np.random.default_rng(seed), grid)
    obstacle_grid = grid.create_obstacle_grid(obstacles)
    node_is_outside, neighbours = _obstacle_grid_node_by_node(grid, obstacles)

    assert obstacle_grid.node_is_outside_obstacle_polygons == node_is_outside
    assert 0.2 < np.mean(node_is_outside) < 0.9
    assert [
        obstacle_grid.get_neighbour_grid_nodes(node_index)
        for node_index in range(len(grid.node_points))
    ] == neighbours
    # Some edges are blocked, and some had to be left to pyGPlates.
    num_open = sum(map(len, neighbours))
    num_between_nodes_outside = sum(
        node_is_outside[neighbour]
        for node_index in range(len(grid.node_points))
        if node_is_outside[node_index]
        for _, neighbour in grid.get_neighbour_grid_nodes(node_index)
    )
    assert 0 < num_open < num_between_nodes_outside
    assert sum(left_to_pygplates) > 10


def test_an_obstacle_arc_of_all_but_180_degrees_blocks_the_edges_it_crosses():
    """Such an arc is divided into pieces to find the edges near it, and where its pieces
    are is hard to work out accurately: the cosine of its length hardly changes with its
    length. On a grid as fine as the default, getting that a little wrong missed edges.
    """
    grid = shortest_path.Grid(subdivision_depth=6)
    start = np.array([pygplates.PointOnSphere(20, 30).to_xyz()])
    direction = np.cross(start, [pygplates.PointOnSphere(-50, 100).to_xyz()])
    direction /= np.linalg.norm(direction)
    end = _points_along(start, direction, math.pi - 3e-6)
    obstacles = [
        pygplates.PolylineOnSphere(
            [pygplates.PointOnSphere(*start[0].tolist()), tuple(end[0].tolist())]
        )
    ]
    node_is_outside, neighbours = _obstacle_grid_node_by_node(grid, obstacles)
    obstacle_grid = grid.create_obstacle_grid(obstacles)
    assert [
        obstacle_grid.get_neighbour_grid_nodes(node_index)
        for node_index in range(len(grid.node_points))
    ] == neighbours
    # The arc blocks several edges at each of the couple of hundred nodes along it.
    num_blocked = sum(
        len(grid.get_neighbour_grid_nodes(node_index)) - len(neighbours[node_index])
        for node_index in range(len(grid.node_points))
    )
    assert num_blocked > 1000


def test_a_node_a_hair_outside_a_polygon_is_inside_it_if_pygplates_says_so():
    """pyGPlates counts a point within about 1.4e-6 radians of a polygon's outline as inside
    the polygon, from either side. A node that far beyond the vertex of a polygon furthest
    from its middle is outside the circle around the polygon, where nodes are looked for.
    """
    grid = shortest_path.Grid(subdivision_depth=3)
    node_index = 300
    node = np.array([grid.node_points[node_index].to_xyz()])
    # A triangle beside the node, with its sharpest corner 1.2e-6 radians short of the node.
    middle = _points_along(
        node, _right_angle_directions(np.random.default_rng(11), node), 0.05
    )
    towards_node = np.cross(np.cross(middle, node), middle)
    towards_node /= np.linalg.norm(towards_node)
    sideways = np.cross(middle, towards_node)
    corners = [
        _points_along(middle, direction, distance)
        for direction, distance in (
            (towards_node, 0.05 - 1.2e-6),
            (-0.5 * towards_node + 0.866 * sideways, 0.02),
            (-0.5 * towards_node - 0.866 * sideways, 0.02),
        )
    ]
    polygon = pygplates.PolygonOnSphere(
        [tuple(corner[0].tolist()) for corner in corners]
    )
    # The node is beyond the corner, yet in the polygon.
    assert np.linalg.norm(node - corners[0]) == pytest.approx(1.2e-6, rel=0.01)
    assert np.linalg.norm(node - middle) > np.linalg.norm(corners[0] - middle) + 1e-6
    assert polygon.is_point_in_polygon(grid.node_points[node_index])

    obstacle_grid = grid.create_obstacle_grid([polygon])
    assert not obstacle_grid.node_is_outside_obstacle_polygons[node_index]
    assert sum(obstacle_grid.node_is_outside_obstacle_polygons) == (
        len(grid.node_points) - 1
    )


def test_obstacle_grid_without_obstacles_blocks_nothing():
    grid = shortest_path.Grid(subdivision_depth=2)
    obstacle_grid = grid.create_obstacle_grid([])
    assert all(obstacle_grid.node_is_outside_obstacle_polygons)
    for node_index in range(len(grid.node_points)):
        assert obstacle_grid.get_neighbour_grid_nodes(
            node_index
        ) == grid.get_neighbour_grid_nodes(node_index)

    # With nothing in the way, a route is nearly a great circle.
    source = pygplates.PointOnSphere(10, 20)
    target = pygplates.PointOnSphere(-30, 100)
    grid = shortest_path.Grid(subdivision_depth=5)
    distance_grid = grid.create_obstacle_grid([]).create_distance_grid([source])
    assert distance_grid.shortest_distance(target) == pytest.approx(
        pygplates.GeometryOnSphere.distance(source, target), rel=0.03
    )
    # And with no sources there are no distances.
    distance_grid = grid.create_obstacle_grid([]).create_distance_grid([])
    assert distance_grid.shortest_distance(target) is None
    assert np.isnan(distance_grid.shortest_distances([source, target])).all()
    assert distance_grid.shortest_distances([]).shape == (0,)


def _node_distances_by_dijkstra(obstacle_grid, source_geometries, threshold):
    """The distance of each node from the nearest source, the slow and obvious way.

    Each source starts paths at the nodes (outside obstacle polygons) no further from it
    than the nearest of them is plus 0.7 grid spacings, at their distances from it. Dijkstra's
    algorithm, with a heap, then spreads those along the edges the obstacles leave open,
    no further than the threshold.
    """
    import heapq

    grid = obstacle_grid.grid
    node_is_outside = obstacle_grid.node_is_outside_obstacle_polygons
    distances = {}
    heap = []
    for source in source_geometries:
        node_to_source = sorted(
            (distance, node_index)
            for node_index, node_point in enumerate(grid.node_points)
            if node_is_outside[node_index]
            for distance in [
                pygplates.GeometryOnSphere.distance(
                    node_point, source, math.pi if threshold is None else threshold
                )
            ]
            if distance is not None
        )
        for distance, node_index in node_to_source:
            if distance > min(
                node_to_source[0][0] + 0.7 * grid.spacing_radians, math.pi
            ):
                break
            if distance < distances.get(node_index, math.inf):
                distances[node_index] = distance
                heapq.heappush(heap, (distance, node_index))

    visited = set()
    while heap:
        _, node_index = heapq.heappop(heap)
        if node_index in visited:
            continue
        visited.add(node_index)
        for length, neighbour in obstacle_grid.get_neighbour_grid_nodes(node_index):
            distance = distances[node_index] + length
            if (
                neighbour not in visited
                and (threshold is None or distance <= threshold)
                and distance < distances.get(neighbour, math.inf)
            ):
                distances[neighbour] = distance
                heapq.heappush(heap, (distance, neighbour))

    node_distances = np.full(len(grid.node_points), np.inf)
    node_distances[list(distances)] = list(distances.values())
    return node_distances


@pytest.mark.parametrize("threshold", [None, 0.6])
@pytest.mark.parametrize("subdivision_depth, seed", [(3, 5), (4, 6)])
def test_distance_grid_is_dijkstra_from_the_nodes_next_to_each_source(
    subdivision_depth, seed, threshold
):
    """The nodes that paths start from are found for all the sources at once, and the
    shortest paths by SciPy rather than node by node: the distances must be the same, to the
    last bit, as starting from each source's nodes and running Dijkstra's algorithm."""
    rng = np.random.default_rng(seed)
    grid = shortest_path.Grid(subdivision_depth=subdivision_depth)
    obstacles = _awkward_obstacles(rng, grid)
    obstacle_grid = grid.create_obstacle_grid(obstacles)

    def random_points(count):
        return [
            pygplates.PointOnSphere(*vector)
            for vector in _unit_vectors(rng, count).tolist()
        ]

    # Sources of every kind: points (one on a node, and probably some inside obstacle
    # polygons, which start from the nearest nodes outside), lines, a polygon and a
    # multipoint.
    sources = random_points(6)
    sources.append(grid.node_points[int(rng.integers(len(grid.node_points)))])
    sources.extend(
        pygplates.PolylineOnSphere(random_points(int(rng.integers(2, 5))))
        for _ in range(4)
    )
    sources.append(pygplates.PolygonOnSphere(random_points(3)))
    sources.append(pygplates.MultiPointOnSphere(random_points(3)))

    distance_grid = obstacle_grid.create_distance_grid(sources, threshold)
    expected = _node_distances_by_dijkstra(obstacle_grid, sources, threshold)
    np.testing.assert_array_equal(distance_grid._node_distances, expected)
    # Some nodes are reached and some are not (they are inside polygons, if nothing else).
    assert 0.1 < np.isfinite(expected).mean() < 0.95
    if threshold is not None:
        assert expected[np.isfinite(expected)].max() <= threshold
        assert (
            np.isfinite(expected).sum()
            < np.isfinite(
                obstacle_grid.create_distance_grid(sources)._node_distances
            ).sum()
        )


def test_distance_threshold_keeps_every_node_within_it_and_no_other():
    """A node whose distance is exactly the threshold is within it."""
    rng = np.random.default_rng(10)
    grid = shortest_path.Grid(subdivision_depth=4)
    obstacle_grid = grid.create_obstacle_grid(_awkward_obstacles(rng, grid))
    sources = [
        pygplates.PointOnSphere(*vector) for vector in _unit_vectors(rng, 4).tolist()
    ]
    node_distances = obstacle_grid.create_distance_grid(sources)._node_distances
    reached = np.sort(node_distances[np.isfinite(node_distances)])
    assert reached.size > 1000

    for threshold in reached[[reached.size // 4, reached.size // 2]].tolist():
        np.testing.assert_array_equal(
            obstacle_grid.create_distance_grid(sources, threshold)._node_distances,
            np.where(node_distances <= threshold, node_distances, np.inf),
        )


def test_a_distance_threshold_that_nothing_is_within_gives_no_distances():
    """A threshold of nothing, or less, is no error: no target has a distance. Not a number
    is refused, as pyGPlates refuses it."""
    grid = shortest_path.Grid(subdivision_depth=3)
    obstacle_grid = grid.create_obstacle_grid(
        [pygplates.PolygonOnSphere([(20, -10), (20, 10), (-20, 10), (-20, -10)])]
    )
    # One source is on a node, which is no distance from it.
    sources = [pygplates.PointOnSphere(0.0, -30.0), grid.node_points[100]]
    targets = [pygplates.PointOnSphere(0.0, -31.0), pygplates.PointOnSphere(0.0, 30.0)]
    for threshold in (-1.0, 0.0):
        distance_grid = obstacle_grid.create_distance_grid(sources, threshold)
        assert distance_grid.shortest_distance(targets[0]) is None
        assert np.isnan(distance_grid.shortest_distances(targets)).all()
    assert distance_grid.shortest_distance(grid.node_points[100]) == 0.0

    with pytest.raises(ValueError, match="must not be NaN"):
        obstacle_grid.create_distance_grid(sources, math.nan)


def _routing_target_points(rng, grid, count):
    """Target points at random, and where they are hardest to get right: on and beside the
    poles and the dateline, on nodes, and in line with rows and columns of nodes."""
    points = [
        pygplates.PointOnSphere(*vector)
        for vector in _unit_vectors(rng, count).tolist()
    ]
    points.extend(
        pygplates.PointOnSphere(lat, lon)
        for lat in (-90, -89.999, 89.9, 90)
        for lon in (-180, -179.99, 0, 77, 180)
    )
    spacing = grid.grid_spacing_degrees
    for node_index in rng.integers(len(grid.node_points), size=40).tolist():
        node_point = grid.node_points[node_index]
        lat, lon = node_point.to_lat_lon()
        points.append(node_point)
        points.append(pygplates.PointOnSphere(lat, lon + 0.3 * spacing))
        points.append(pygplates.PointOnSphere(lat + 0.3 * spacing, lon))
        points.append(pygplates.PointOnSphere(lat + 1e-11, lon - 1e-11))
    return points


def test_nearest_grid_nodes_of_many_points_are_those_of_each_point():
    rng = np.random.default_rng(7)
    grid = shortest_path.Grid(subdivision_depth=3)
    points = _routing_target_points(rng, grid, 2000)
    node_indices, distances, exists, is_unsure = grid._nearest_grid_nodes_of_points(
        np.array([point.to_xyz() for point in points])
    )

    # The points on and beside nodes, in line with them, and at the poles are left to
    # pyGPlates (which gives a point on a node a distance of exactly zero from it); hardly
    # any others are.
    assert is_unsure[2000:].sum() >= 10 + 40 * 4
    assert is_unsure[:2000].sum() < 5
    for point, point_node_indices, point_distances, point_exists in zip(
        np.array(points, dtype=object)[~is_unsure],
        node_indices[~is_unsure],
        distances[~is_unsure],
        exists[~is_unsure],
    ):
        nearest = grid.get_nearest_grid_nodes(point)
        assert len(nearest) == point_exists.sum() and len(nearest) in (2, 4)
        assert point_exists[: len(nearest)].all()
        assert point_node_indices[: len(nearest)].tolist() == [
            node_index for _, node_index in nearest
        ]
        assert point_distances[: len(nearest)].tolist() == pytest.approx(
            [distance for distance, _ in nearest], rel=1e-9
        )
    # Both kinds of point are there: with four nearest nodes, and (beside a pole) with two.
    assert 0 < (~exists[~is_unsure].all(axis=1)).sum() < (~is_unsure).sum()


@pytest.mark.parametrize("threshold", [None, 0.6])
def test_shortest_distances_of_many_points_are_those_of_each_point(threshold):
    """`shortest_distances` works on arrays what `shortest_distance` works out for one
    point with pyGPlates. It must come to the same, for every kind of point: between
    reachable nodes, on a node, beside nodes that cannot be reached, deep inside an
    obstacle polygon (where the nearest nodes outside it are searched for), and
    unreachable."""
    rng = np.random.default_rng(8)
    grid = shortest_path.Grid(subdivision_depth=4)
    obstacles = _awkward_obstacles(rng, grid)
    obstacle_grid = grid.create_obstacle_grid(obstacles)
    sources = [
        pygplates.PointOnSphere(*vector) for vector in _unit_vectors(rng, 5).tolist()
    ]
    distance_grid = obstacle_grid.create_distance_grid(sources, threshold)

    points = _routing_target_points(rng, grid, 3000)
    one_by_one = [distance_grid.shortest_distance(point) for point in points]
    together = distance_grid.shortest_distances(points)

    assert together.shape == (len(points),)
    assert np.isnan(together).tolist() == [distance is None for distance in one_by_one]
    has_distance = ~np.isnan(together)
    # Not compared to the last bit: these are the same on a computer whose NumPy rounds an
    # inverse cosine as its C library does, and can differ in the last bit on one where it
    # does not.
    np.testing.assert_allclose(
        together[has_distance],
        [distance for distance in one_by_one if distance is not None],
        rtol=1e-9,
    )
    # Every kind of point is there.
    nearest = [grid.get_nearest_grid_nodes(point) for point in points]
    node_is_outside = obstacle_grid.node_is_outside_obstacle_polygons
    is_inside_obstacles = np.array(
        [not any(node_is_outside[node] for _, node in nodes) for nodes in nearest]
    )
    assert is_inside_obstacles.sum() > 100
    assert has_distance[is_inside_obstacles].sum() > 50
    assert has_distance[~is_inside_obstacles].sum() > 200
    if threshold is not None:
        assert (~has_distance[~is_inside_obstacles]).sum() > 50
        assert (~has_distance[is_inside_obstacles]).sum() > 20


def test_routing_grids_pickle():
    """Routing runs in worker processes, where a grid and what is made from it might be
    sent: they pickle, and give the same distances afterwards."""
    import pickle

    rng = np.random.default_rng(9)
    grid = shortest_path.Grid(subdivision_depth=3)
    obstacles = _awkward_obstacles(rng, grid)
    sources = [pygplates.PointOnSphere(0, 0), pygplates.PointOnSphere(40, 170)]
    targets = _routing_target_points(rng, grid, 200)
    line = pygplates.PolylineOnSphere([(10, 10), (20, 30)])

    distance_grid = grid.create_obstacle_grid(obstacles).create_distance_grid(sources)
    expected = distance_grid.shortest_distances(targets)
    assert np.isfinite(expected).sum() > 100

    pickled_grid = pickle.loads(pickle.dumps(grid))
    np.testing.assert_array_equal(
        pickled_grid.create_obstacle_grid(obstacles)
        .create_distance_grid(sources)
        .shortest_distances(targets),
        expected,
    )
    # A distance grid too: before and after it has built what it builds only when needed.
    for _ in range(2):
        pickled_distance_grid = pickle.loads(pickle.dumps(distance_grid))
        np.testing.assert_array_equal(
            pickled_distance_grid.shortest_distances(targets), expected
        )
        assert pickled_distance_grid.shortest_distance(
            line
        ) == distance_grid.shortest_distance(line)


@pytest.mark.parametrize("subdivision_depth", [0, -1, 6.0, True])
def test_a_routing_grid_of_depth_0_is_refused(subdivision_depth):
    """A 90 degree grid, whose neighbouring nodes can be antipodal: it used to fail only when
    pyGPlates was asked for an arc between two of them. And only whole numbers: 6.0 failed in
    a bit shift, and True made a grid of depth 1."""
    with pytest.raises(ValueError, match="whole number, at least 1"):
        shortest_path.Grid(subdivision_depth=subdivision_depth)


@pytest.mark.parametrize("subdivision_depth", [0, -1, 6.0, True, "6"])
def test_routing_grid_depth_is_checked_before_anything_is_loaded(subdivision_depth):
    # The filenames do not exist, so loading anything would fail differently.
    with pytest.raises(
        ValueError,
        match="shortest_path_grid_subdivision_depth must be a whole number, at least 1",
    ):
        generate_passive_margin_distance_grids(
            rotation_model="unused.rot",
            proximity_features="unused.gpml",
            topological_features="unused.gpml",
            age_grid_filenames_and_times=[("unused.nc", 0.0)],
            shortest_path_grid_subdivision_depth=subdivision_depth,
        )


@pytest.mark.parametrize(
    "add_parser, argv",
    [
        (
            distance_grids_cmd.add_parser,
            ["generate-distance-grids", "out", "--shortest-path-grid-depth", "0"],
        ),
        (
            paleobathymetry_cmd.add_parser,
            ["paleobathymetry", "out", "--shortest-path-grid-depth", "1.5"],
        ),
    ],
)
def test_cli_rejects_a_bad_routing_grid_depth_as_it_parses(add_parser, argv):
    parser = _build_subparser(add_parser)
    with pytest.raises(SystemExit):
        parser.parse_args(argv)


# =============================================================================
# gplately.commands.{paleobathymetry,distance_grids,sediment_grids,passive_margins} -- CLI
# argument-parsing for 'paleobathymetry'/'pb', 'generate-distance-grids'/'gdg',
# 'generate-sediment-grids'/'gsg' and 'generate-passive-margins'/'gpm' (#463). These are
# fast and offline: they parse arguments without running the commands.
# =============================================================================


def _build_subparser(add_parser_func):
    """Register a single subcommand via *add_parser_func* on a fresh top-level parser."""
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest="command")
    add_parser_func(subparsers)
    return parser


@pytest.mark.parametrize(
    "subcommand, name",
    [
        ("paleobathymetry", "paleobathymetry"),
        ("pb", "paleobathymetry"),
        ("generate-distance-grids", "generate-distance-grids"),
        ("gdg", "generate-distance-grids"),
        ("generate-sediment-grids", "generate-sediment-grids"),
        ("gsg", "generate-sediment-grids"),
        ("generate-passive-margins", "generate-passive-margins"),
        ("gpm", "generate-passive-margins"),
        ("generate-continent-contours", "generate-continent-contours"),
        ("gcont", "generate-continent-contours"),
    ],
)
def test_gplately_command_registers_the_subcommand(
    monkeypatch, capsys, subcommand, name
):
    # The other tests here build each module's parser on its own. This one goes through the
    # real `gplately` entry point, so it fails if `__main__.py` stops registering a subcommand
    # (argparse then exits with 2, 'invalid choice') or an alias names the wrong one.
    monkeypatch.setattr(sys, "argv", ["gplately", subcommand, "-h"])
    with pytest.raises(SystemExit) as exit_info:
        gplately_main()
    assert exit_info.value.code == 0
    assert f"gplately {name}" in capsys.readouterr().out


@pytest.mark.parametrize(
    "min_time, max_time, time_step, times",
    [
        # As the original workflows' range(min_time, max_time + 1, time_step).
        (0.0, 100.0, 1.0, [float(time) for time in range(0, 101, 1)]),
        (0.0, 10.0, 3.0, [0.0, 3.0, 6.0, 9.0]),
        (4.0, 4.0, 1.0, [4.0]),
        # Never past max_time, where a step does not divide the range.
        (0.0, 1.0, 0.6, [0.0, 0.6]),
        # max_time kept, though 0.3 / 0.1 is 2.9999999999999996.
        (0.0, 0.3, 0.1, [0.0, 0.1, 0.2, 0.3]),
        (0.5, 2.0, 0.5, [0.5, 1.0, 1.5, 2.0]),
        (0.0, 1.0, 0.1, [i / 10 for i in range(11)]),
    ],
)
def test_cli_times_are_those_range_gives(min_time, max_time, time_step, times):
    given = common_args_cmd._time_range(min_time, max_time, time_step)
    # Exactly, not approximately: 0.3 and not 0.30000000000000004, which an age-grid
    # template's {time} would print.
    assert given == times
    assert [f"{time}" for time in given] == [f"{time}" for time in times]


def test_cli_time_step_must_be_positive():
    with pytest.raises(ValueError, match="time_step must be positive"):
        common_args_cmd._time_range(0.0, 1.0, 0.0)


def test_cli_refuses_a_range_with_no_times():
    """-e is the youngest time and -s the oldest, so they are easily swapped: that used to
    write nothing and say the grids were written."""
    with pytest.raises(
        ValueError, match="no times from --min-time 100 to --max-time 0"
    ):
        common_args_cmd._time_range(100.0, 0.0, 1.0)


@pytest.mark.parametrize(
    "add_parser, name",
    [
        (paleobathymetry_cmd.add_parser, "paleobathymetry"),
        (passive_margins_cmd.add_parser, "generate-passive-margins"),
    ],
)
@pytest.mark.parametrize(
    "flags",
    [
        ["--time-step", "0"],
        ["--time-step", "-1"],
        ["--time-step", "nan"],
        ["--max-time", "inf"],
        ["--min-time", "nan"],
    ],
)
def test_cli_rejects_bad_times_as_it_parses(add_parser, name, flags):
    parser = _build_subparser(add_parser)
    with pytest.raises(SystemExit):
        parser.parse_args([name, "out", *flags])


def test_paleobathymetry_parser_defaults():
    parser = _build_subparser(paleobathymetry_cmd.add_parser)
    args = parser.parse_args(["paleobathymetry", "outdir"])

    assert args.command == "paleobathymetry"
    assert args.output_dir == "outdir"
    assert args.model_name is None
    assert args.model_repo == "plate-model-repo"
    assert args.age_grid_template is None
    assert args.min_time == 0
    assert args.max_time == 100
    assert args.time_step == 1
    assert args.grid_spacing == 0.1
    assert args.internal_grid_spacing == 0.5
    assert args.nprocs == -2
    assert args.max_memory_usage_in_gb is None
    assert args.anchor_plate_id is None
    assert args.proximity_filenames == []
    assert args.rotation_filenames == []
    assert args.topology_filenames == []
    assert args.max_reconstruction_time is None
    assert args.clamp_distance_km == 3000.0
    # Unset, meaning on-but-willing-to-fall-back: routing around continents is the
    # original workflow's default, and --no-route-around-continents turns it off.
    assert args.route_around_continents is None
    assert args.continent_obstacle_filenames == []
    assert args.shortest_path_grid_depth == 6
    assert args.age_depth_model == "gdh1"
    assert args.richards_table is None
    assert args.pybacktrack is False
    assert args.static_polygons is None
    assert args.present_day_age_grid is None
    assert args.func is paleobathymetry_cmd._run_paleobathymetry


def test_paleobathymetry_parser_all_flags():
    parser = _build_subparser(paleobathymetry_cmd.add_parser)
    args = parser.parse_args(
        [
            "paleobathymetry",
            "outdir",
            "-m",
            "muller2025",
            "--model-repo",
            "my-repo",
            "--age-grid-template",
            "agegrids/age_{time:.0f}Ma.nc",
            "-e",
            "0",
            "-s",
            "50",
            "--time-step",
            "2",
            "-r",
            "0.25",
            "--internal-grid-spacing",
            "1.0",
            "-a",
            "701",
            "--proximity-features",
            "cobs1.gpml",
            "cobs2.gpml",
            "--rotations",
            "a.rot",
            "b.rot",
            "--topologies",
            "topo.gpml",
            "--max-reconstruction-time",
            "180",
            "--clamp-distance-km",
            "2000",
            "--route-around-continents",
            "--continent-obstacles",
            "coastlines.gpml",
            "--shortest-path-grid-depth",
            "8",
            "--age-depth-model",
            "rhcw18",
            "--richards-table",
            "table.txt",
            "--pybacktrack",
            "--static-polygons",
            "statics.gpml",
            "--present-day-age-grid",
            "age_0Ma.nc",
        ]
    )

    assert args.output_dir == "outdir"
    assert args.model_name == "muller2025"
    assert args.model_repo == "my-repo"
    assert args.age_grid_template == "agegrids/age_{time:.0f}Ma.nc"
    assert args.min_time == 0
    assert args.max_time == 50
    assert args.time_step == 2
    assert args.grid_spacing == 0.25
    assert args.internal_grid_spacing == 1.0
    assert args.anchor_plate_id == 701
    assert args.proximity_filenames == ["cobs1.gpml", "cobs2.gpml"]
    assert args.rotation_filenames == ["a.rot", "b.rot"]
    assert args.topology_filenames == ["topo.gpml"]
    assert args.max_reconstruction_time == 180
    assert args.clamp_distance_km == 2000
    assert args.route_around_continents is True
    assert args.continent_obstacle_filenames == ["coastlines.gpml"]
    assert args.shortest_path_grid_depth == 8
    assert args.age_depth_model == "rhcw18"
    assert args.richards_table == "table.txt"
    assert args.pybacktrack is True
    assert args.static_polygons == "statics.gpml"
    assert args.present_day_age_grid == "age_0Ma.nc"


def test_paleobathymetry_alias_pb_resolves_same_subcommand():
    parser = _build_subparser(paleobathymetry_cmd.add_parser)
    args = parser.parse_args(["pb", "outdir"])
    assert args.output_dir == "outdir"
    assert args.func is paleobathymetry_cmd._run_paleobathymetry


def test_paleobathymetry_rejects_unknown_age_depth_model():
    parser = _build_subparser(paleobathymetry_cmd.add_parser)
    with pytest.raises(SystemExit):
        parser.parse_args(
            ["paleobathymetry", "outdir", "--age-depth-model", "no-such-model"]
        )


def test_paleobathymetry_requires_output_dir():
    parser = _build_subparser(paleobathymetry_cmd.add_parser)
    with pytest.raises(SystemExit):
        parser.parse_args(["paleobathymetry"])


class _PlateModelStub:
    """Stands in for a plate_model, with or without a Coastlines layer."""

    def __init__(self, layers):
        self._layers = layers

    def get_rotation_model(self):
        return ["rotations.rot"]

    def get_layer(self, name, return_none_if_not_exist=False):
        layer = self._layers.get(name)
        if isinstance(layer, Exception):
            raise layer
        return layer


def _distance_grid_kwargs(argv, layers):
    parser = _build_subparser(distance_grids_cmd.add_parser)
    args = parser.parse_args(["generate-distance-grids", "outdir"] + argv)
    return distance_grids_cmd._resolve_distance_grid_kwargs(
        args, _PlateModelStub(layers)
    )


def test_continent_obstacle_routing_is_on_by_default():
    """The original workflow ships use_continent_obstacles: true; the port had it off."""
    kwargs = _distance_grid_kwargs([], {"Coastlines": ["coastlines.gpml"]})
    assert kwargs["continent_obstacle_features"] == ["coastlines.gpml"]


def test_continent_obstacle_routing_can_be_turned_off():
    assert (
        _distance_grid_kwargs(
            ["--no-route-around-continents"], {"Coastlines": ["coastlines.gpml"]}
        )
        == {}
    )


def test_default_routing_falls_back_when_the_model_has_no_coastlines():
    """On by default must not mean unable to run against a model without coastlines."""
    assert _distance_grid_kwargs([], {}) == {}


def test_explicitly_requested_routing_will_not_fall_back():
    """Asking for it and silently not getting it is the failure mode worth avoiding."""
    with pytest.raises(Exception, match="requires continent/coastline files"):
        _distance_grid_kwargs(["--route-around-continents"], {})

    # Supplying the files is its own answer -- there is nothing to fall back from.
    assert _distance_grid_kwargs(["--continent-obstacles", "mine.gpml"], {})[
        "continent_obstacle_features"
    ] == ["mine.gpml"]


def test_contradictory_obstacle_flags_are_refused():
    """Supplying files and then switching routing off used to discard them in silence."""
    with pytest.raises(Exception, match="contradict each other"):
        _distance_grid_kwargs(
            ["--continent-obstacles", "mine.gpml", "--no-route-around-continents"], {}
        )


def test_a_failed_coastlines_lookup_does_not_abort_a_default_run():
    """Routing on by default means every -m/--model run now reaches for Coastlines.

    That lookup can go to the network, and a failure there should not take down a run that
    never asked to route in the first place.
    """
    layers = {"Coastlines": ConnectionError("network is down")}
    assert _distance_grid_kwargs([], layers) == {}


def test_a_failed_coastlines_lookup_does_abort_when_routing_was_asked_for():
    layers = {"Coastlines": ConnectionError("network is down")}
    with pytest.raises(ConnectionError):
        _distance_grid_kwargs(["--route-around-continents"], layers)


def test_generate_distance_grids_parser_defaults():
    parser = _build_subparser(distance_grids_cmd.add_parser)
    args = parser.parse_args(["generate-distance-grids", "outdir"])

    assert args.command == "generate-distance-grids"
    assert args.output_dir == "outdir"
    assert args.model_name is None
    assert args.min_time == 0
    assert args.max_time == 100
    assert args.time_step == 1
    assert args.grid_spacing == 0.1
    assert args.internal_grid_spacing == 0.5
    assert args.nprocs == -2
    assert args.max_memory_usage_in_gb is None
    assert args.anchor_plate_id is None
    assert args.proximity_filenames == []
    assert args.rotation_filenames == []
    assert args.topology_filenames == []
    assert args.max_reconstruction_time is None
    assert args.clamp_distance_km == 3000.0
    # Unset, meaning on-but-willing-to-fall-back: routing around continents is the
    # original workflow's default, and --no-route-around-continents turns it off.
    assert args.route_around_continents is None
    assert args.continent_obstacle_filenames == []
    assert args.shortest_path_grid_depth == 6
    assert args.func is distance_grids_cmd._run_generate_distance_grids


def test_generate_distance_grids_parser_all_flags():
    parser = _build_subparser(distance_grids_cmd.add_parser)
    args = parser.parse_args(
        [
            "generate-distance-grids",
            "outdir",
            "-m",
            "muller2025",
            "--model-repo",
            "my-repo",
            "--age-grid-template",
            "agegrids/age_{time:.0f}Ma.nc",
            "-e",
            "10",
            "-s",
            "60",
            "--time-step",
            "5",
            "-r",
            "1.0",
            "--internal-grid-spacing",
            "2.0",
            "-a",
            "701",
            "--proximity-features",
            "cobs.gpml",
            "--rotations",
            "a.rot",
            "--topologies",
            "topo.gpml",
            "--max-reconstruction-time",
            "170",
            "--clamp-distance-km",
            "1500",
            "--route-around-continents",
            "--continent-obstacles",
            "coastlines.gpml",
            "--shortest-path-grid-depth",
            "7",
        ]
    )

    assert args.output_dir == "outdir"
    assert args.model_name == "muller2025"
    assert args.model_repo == "my-repo"
    assert args.age_grid_template == "agegrids/age_{time:.0f}Ma.nc"
    assert args.min_time == 10
    assert args.max_time == 60
    assert args.time_step == 5
    assert args.grid_spacing == 1.0
    assert args.internal_grid_spacing == 2.0
    assert args.anchor_plate_id == 701
    assert args.proximity_filenames == ["cobs.gpml"]
    assert args.rotation_filenames == ["a.rot"]
    assert args.topology_filenames == ["topo.gpml"]
    assert args.max_reconstruction_time == 170
    assert args.clamp_distance_km == 1500
    assert args.route_around_continents is True
    assert args.continent_obstacle_filenames == ["coastlines.gpml"]
    assert args.shortest_path_grid_depth == 7


def test_generate_distance_grids_alias_gdg_resolves_same_subcommand():
    parser = _build_subparser(distance_grids_cmd.add_parser)
    args = parser.parse_args(["gdg", "outdir"])
    assert args.output_dir == "outdir"
    assert args.func is distance_grids_cmd._run_generate_distance_grids


def test_generate_sediment_grids_parser_defaults():
    parser = _build_subparser(sediment_grids_cmd.add_parser)
    args = parser.parse_args(
        ["generate-sediment-grids", "outdir", "--distance-grids-dir", "distances"]
    )

    assert args.command == "generate-sediment-grids"
    assert args.output_dir == "outdir"
    assert args.distance_grids_dir == "distances"
    assert args.model_name is None
    assert args.min_time == 0
    assert args.max_time == 100
    assert args.time_step == 1
    assert args.grid_spacing == 0.1
    assert args.anchor_plate_id is None
    assert args.func is sediment_grids_cmd._run_generate_sediment_grids


@pytest.mark.parametrize(
    "add_parser, argv",
    [
        (paleobathymetry_cmd.add_parser, ["paleobathymetry", "outdir"]),
        (distance_grids_cmd.add_parser, ["generate-distance-grids", "outdir"]),
        (
            sediment_grids_cmd.add_parser,
            ["generate-sediment-grids", "outdir", "--distance-grids-dir", "distances"],
        ),
        (passive_margins_cmd.add_parser, ["generate-passive-margins", "outdir"]),
    ],
)
def test_decimal_places_in_time_flag_on_every_subcommand(add_parser, argv):
    """All four subcommands write time-stamped files, so all four need the flag."""
    parser = _build_subparser(add_parser)

    assert parser.parse_args(argv).decimal_places_in_time is None
    assert (
        parser.parse_args(
            argv + ["--decimal-places-in-time", "2"]
        ).decimal_places_in_time
        == 2
    )


def test_generate_sediment_grids_requires_distance_grids_dir():
    # --distance-grids-dir is the one flag marked required=True across all four parsers --
    # this is real argparse-enforced validation, not just a default, so it's worth pinning.
    parser = _build_subparser(sediment_grids_cmd.add_parser)
    with pytest.raises(SystemExit):
        parser.parse_args(["generate-sediment-grids", "outdir"])


def test_generate_sediment_grids_alias_gsg_resolves_same_subcommand():
    parser = _build_subparser(sediment_grids_cmd.add_parser)
    args = parser.parse_args(["gsg", "outdir", "--distance-grids-dir", "distances"])
    assert args.output_dir == "outdir"
    assert args.distance_grids_dir == "distances"
    assert args.func is sediment_grids_cmd._run_generate_sediment_grids


def test_generate_passive_margins_parser_defaults():
    parser = _build_subparser(passive_margins_cmd.add_parser)
    args = parser.parse_args(["generate-passive-margins", "outdir"])

    assert args.command == "generate-passive-margins"
    assert args.output_dir == "outdir"
    assert args.model_name is None
    assert args.model_repo == "plate-model-repo"
    assert args.nprocs == -2
    assert args.max_memory_usage_in_gb is None
    assert args.rotation_filenames == []
    assert args.topology_filenames == []
    assert args.continents_to_contour_filenames == []
    assert args.min_time == 0
    assert args.max_time == 100
    assert args.time_step == 1
    assert args.point_spacing == 0.25
    assert args.area_threshold_km2 == 0.0
    # None, the library's default (no buffer).
    assert args.buffer_and_gap_km is None
    assert args.buffer_and_gap_ramp is False
    assert args.pre_pangea_time is None
    assert args.exclusion_area_threshold_km2 == 800000.0
    assert args.max_distance_active_margin_km == 500.0
    assert args.anchor_plate_id is None
    assert args.func is passive_margins_cmd._run_generate_passive_margins


def test_generate_passive_margins_parser_all_flags():
    parser = _build_subparser(passive_margins_cmd.add_parser)
    args = parser.parse_args(
        [
            "generate-passive-margins",
            "outdir",
            "-m",
            "muller2025",
            "--model-repo",
            "my-repo",
            "--rotations",
            "a.rot",
            "--topologies",
            "topo.gpml",
            "--continents-to-contour",
            "continents.gpml",
            "-e",
            "0",
            "-s",
            "200",
            "--time-step",
            "10",
            "--contour-point-spacing",
            "0.5",
            "--area-threshold-km2",
            "1000",
            "--buffer-and-gap-km",
            "50",
            "--exclusion-area-threshold-km2",
            "500000",
            "--max-distance-active-margin-km",
            "300",
            "-a",
            "701",
        ]
    )

    assert args.output_dir == "outdir"
    assert args.model_name == "muller2025"
    assert args.model_repo == "my-repo"
    assert args.rotation_filenames == ["a.rot"]
    assert args.topology_filenames == ["topo.gpml"]
    assert args.continents_to_contour_filenames == ["continents.gpml"]
    assert args.min_time == 0
    assert args.max_time == 200
    assert args.time_step == 10
    assert args.point_spacing == 0.5
    assert args.area_threshold_km2 == 1000
    assert args.buffer_and_gap_km == 50
    assert args.exclusion_area_threshold_km2 == 500000
    assert args.max_distance_active_margin_km == 300
    assert args.anchor_plate_id == 701
    # -r is --grid-spacing in the commands that have one, so not the point spacing here.
    with pytest.raises(SystemExit):
        parser.parse_args(["gpm", "outdir", "-r", "0.5"])


def test_generate_passive_margins_alias_gpm_resolves_same_subcommand():
    parser = _build_subparser(passive_margins_cmd.add_parser)
    args = parser.parse_args(["gpm", "outdir"])
    assert args.output_dir == "outdir"
    assert args.func is passive_margins_cmd._run_generate_passive_margins


def test_generate_passive_margins_requires_output_dir():
    parser = _build_subparser(passive_margins_cmd.add_parser)
    with pytest.raises(SystemExit):
        parser.parse_args(["generate-passive-margins"])


def test_generate_continent_contours_command(monkeypatch):
    """gpm's arguments, but no topologies, nor the option for finding passive margins."""
    from gplately.commands import continent_contours as continent_contours_cmd

    parser = _build_subparser(continent_contours_cmd.add_parser)
    args = parser.parse_args(["gcont", "outdir"])
    assert args.func is continent_contours_cmd._run_generate_continent_contours
    assert args.point_spacing == 0.25
    assert args.exclusion_area_threshold_km2 == 800000.0
    assert not hasattr(args, "max_distance_active_margin_km")
    assert not hasattr(args, "topology_filenames")
    for options in (
        ["--topologies", "topologies.gpml"],
        ["--max-distance-active-margin-km", "100"],
    ):
        with pytest.raises(SystemExit):
            parser.parse_args(["gcont", "outdir", *options])

    class PlateModel:
        def get_rotation_model(self):
            return ["rotations.rot"]

        def get_layer(self, name, return_none_if_not_exist=False):
            return [f"{name.lower()}.gpml"]

        def get_avail_layers(self):
            return ["Rotations", "ContinentalPolygons", "Cratons"]

    class FakePlateModelManager:
        def get_model(self, model_name, data_dir=None):
            return PlateModel()

    passed = {}
    monkeypatch.setattr(common_args_cmd, "PlateModelManager", FakePlateModelManager)
    monkeypatch.setattr(
        continent_contours_cmd,
        "_generate_continent_contours",
        lambda **kwargs: passed.update(kwargs),
    )
    args = parser.parse_args(
        [
            "generate-continent-contours",
            "outdir",
            "-m",
            "a-model",
            "-s",
            "20",
            "--time-step",
            "10",
            "--contour-point-spacing",
            "1",
            "--buffer-and-gap-ramp",
            "-a",
            "701",
        ]
    )
    args.func(args)
    assert passed["rotation_model"] == ["rotations.rot"]
    assert passed["continent_polygon_features"] == [
        "continentalpolygons.gpml",
        "cratons.gpml",
    ]
    assert passed["times"] == [0.0, 10.0, 20.0]
    assert passed["time_step"] == 10.0
    options = passed["contouring_options"]
    assert options["point_spacing_degrees"] == 1.0
    assert options["buffer_and_gap_distance_kms"].pre_pangea_time == 300.0
    assert passed["anchor_plate_id"] == 701
    assert passed["output_directory"] == "outdir"
    assert "topological_features" not in passed
    # Each continent mask is written and let go, not kept to be returned.
    assert passed["keep_continent_masks"] is False

    # A bad value is reported before anything is fetched, in terms of the flags.
    monkeypatch.setattr(continent_contours_cmd, "_plate_model", None)
    with pytest.raises(ValueError, match="--contour-point-spacing must be positive"):
        args.func(
            parser.parse_args(["gcont", "outdir", "--contour-point-spacing", "0"])
        )


def test_generate_continent_contours_command_end_to_end(
    monkeypatch, tmp_path, muller_2019_model
):
    out = tmp_path / "contours"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "gplately",
            "gcont",
            str(out),
            "--rotations",
            *muller_2019_model.get_rotation_model(),
            "--continents-to-contour",
            *muller_2019_model.get_layer("ContinentalPolygons"),
            "-s",
            "10",
            "--time-step",
            "10",
            "--contour-point-spacing",
            "5",
            "-j",
            "1",
        ],
    )
    gplately_main()
    assert sorted(path.name for path in out.iterdir()) == [
        "continent_contour_features.gpmlz",
        "continent_mask_0.nc",
        "continent_mask_10.nc",
    ]
    assert len(
        pygplates.FeatureCollection(str(out / "continent_contour_features.gpmlz"))
    )


@requires_pybacktrack
@pytest.mark.parametrize(
    "use_all_cpus, passed_on",
    [(2, 2), (True, None), (1, False), (False, False)],
)
def test_pybacktrack_always_runs_in_a_separate_process(
    monkeypatch, tmp_path, use_all_cpus, passed_on
):
    """Even on one process, so that each call's memory is given back when it ends."""
    import pybacktrack

    from gplately.grids import pybacktrack_paleobathymetry as pybacktrack_module
    from gplately.utils.compute_resources import available_cpu_count

    if use_all_cpus is True:
        passed_on = available_cpu_count() if available_cpu_count() > 1 else False
    calls = []
    # As many processes as use_all_cpus allows. (The planner may choose fewer.)
    monkeypatch.setattr(
        pybacktrack_module,
        "_plan_pybacktrack_calls",
        lambda times, grid_spacing, max_workers, budget_bytes, **kwargs: (
            [times],
            max_workers,
            True,
        ),
    )
    monkeypatch.setattr(
        pybacktrack_module,
        "_call_in_worker_process",
        lambda function, *args, **kwargs: calls.append(("worker", kwargs)),
    )
    monkeypatch.setattr(
        pybacktrack,
        "reconstruct_paleo_bathymetry_grids",
        lambda *args, **kwargs: calls.append(("here", kwargs)),
    )
    merge_pybacktrack_paleobathymetry(
        output_file_prefix=str(tmp_path / "paleobathymetry_${time}Ma.nc"),
        merge_paleobathymetry_filename_format=str(tmp_path / "p_${time}Ma.nc"),
        rotation_filenames="rotations.rot",
        static_polygon_filename="static.gpml",
        present_day_age_grid_filename=_global_age_grid_filename(),
        grid_spacing_degrees=1.0,
        oldest_time=10.0,
        use_all_cpus=use_all_cpus,
    )
    [(where, kwargs)] = calls
    assert where == "worker"
    assert kwargs["use_all_cpus"] == passed_on


def test_processes_started_in_a_worker_process_need_no_main_guard(tmp_path):
    """The reason for `_call_in_worker_process`, checked on every OS CI runs on.

    A script with no ``if __name__ == "__main__":`` guard starts a standard-library pool (as
    pyBacktrack 1.5 does) through `_call_in_worker_process`. Started directly, the pool's
    processes would re-run the script and fail (with 'spawn' and 'forkserver').
    """
    import subprocess
    import textwrap

    (tmp_path / "pool_module.py").write_text(textwrap.dedent("""
            import multiprocessing


            def square(x):
                return x * x


            def squares_in_a_pool():
                with multiprocessing.Pool(2) as pool:
                    return pool.map(square, range(5))
            """))
    (tmp_path / "unguarded.py").write_text(textwrap.dedent("""
            import os, sys
            sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
            print("script body ran", flush=True)
            from gplately.grids.pybacktrack_paleobathymetry import _call_in_worker_process
            from pool_module import squares_in_a_pool
            print("squares", _call_in_worker_process(squares_in_a_pool), flush=True)
            """))
    result = subprocess.run(
        [sys.executable, str(tmp_path / "unguarded.py")],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=300,
        env={**os.environ, "GPLATELY_DISABLE_DEV_WARNING": "true"},
    )
    assert result.returncode == 0, result.stderr[-2000:]
    assert result.stdout.count("script body ran") == 1
    assert "squares [0, 1, 4, 9, 16]" in result.stdout


def test_a_worker_process_is_started_for_the_call_where_the_caller_is(
    monkeypatch, tmp_path
):
    """So relative paths mean what they mean to the caller, and no worker is left running."""
    from gplately.grids.pybacktrack_paleobathymetry import _call_in_worker_process

    monkeypatch.chdir(tmp_path)
    before = _child_pids()
    worker_pid, worker_directory = _call_in_worker_process(_pid_and_directory)
    assert worker_pid != os.getpid()
    assert os.path.samefile(worker_directory, tmp_path)
    assert _worker_processes_left_running(before) == []


def _pid_and_directory():
    return os.getpid(), os.getcwd()


def test_a_worker_process_is_stopped_when_its_call_fails():
    from gplately.grids.pybacktrack_paleobathymetry import _call_in_worker_process

    before = _child_pids()
    with pytest.raises(ZeroDivisionError):
        _call_in_worker_process(divmod, 1, 0)
    assert _worker_processes_left_running(before) == []


def test_use_all_cpus_is_read_as_nprocs_is():
    from gplately.grids.pybacktrack_paleobathymetry import _pybacktrack_cpus
    from gplately.utils.compute_resources import available_cpu_count

    available = available_cpu_count()
    assert _pybacktrack_cpus(True) == _pybacktrack_cpus(np.True_) == available
    assert (
        _pybacktrack_cpus(False) == _pybacktrack_cpus(None) == _pybacktrack_cpus(0) == 1
    )
    assert _pybacktrack_cpus(np.False_) == 1
    assert _pybacktrack_cpus(3) == _pybacktrack_cpus(np.int64(3)) == 3
    # Negative counts back from all of them, not (silently) one.
    assert _pybacktrack_cpus(-1) == available
    assert _pybacktrack_cpus(-2) == max(1, available - 1)
    for bad in (1.5, "2"):
        with pytest.raises(TypeError):
            _pybacktrack_cpus(bad)


@requires_pybacktrack
def test_step_5_with_no_times_plans_nothing_and_warns_nothing(
    monkeypatch, gplately_caplog, synthetic_age_grid_filename, tmp_path
):
    from gplately.grids import paleobathymetry as paleobathymetry_module

    calls = []
    monkeypatch.setattr(
        paleobathymetry_module,
        "_distance_grids",
        lambda *args, **kwargs: ([], (grid for grid in ())),
    )
    monkeypatch.setattr(
        paleobathymetry_module,
        "merge_pybacktrack_paleobathymetry",
        lambda **kwargs: calls.append(kwargs),
    )
    with gplately_caplog.at_level("WARNING", logger="gplately"):
        generate_paleobathymetry_grids(
            rotation_model="rotations.rot",
            proximity_features="cobs.gpml",
            topological_features="topologies.gpml",
            age_grid_filenames_and_times=[],
            output_directory=str(tmp_path),
            pybacktrack=True,
            static_polygon_filename="static_polygons.gpml",
            present_day_age_grid_filename=synthetic_age_grid_filename,
        )
    assert calls == []
    assert "memory limit" not in gplately_caplog.text


def test_the_memory_budget_is_the_limit_less_this_process_and_what_it_will_hold(
    monkeypatch,
):
    from gplately.utils import compute_resources

    monkeypatch.setattr(compute_resources, "process_memory_bytes", lambda: int(1e9))
    assert compute_resources.memory_limit_and_budget_bytes(4) == (4e9, 3e9)
    assert compute_resources.memory_limit_and_budget_bytes(
        4, reserve_bytes=int(0.5e9)
    ) == (4e9, 2.5e9)
    # Never below nothing.
    assert compute_resources.memory_limit_and_budget_bytes(0.5) == (0.5e9, 0.0)


def test_the_memory_limit_is_the_one_given_or_a_share_of_what_is_available(
    monkeypatch,
):
    from gplately.utils import compute_resources

    assert compute_resources.memory_limit_bytes(2.5) == 2.5e9
    monkeypatch.setattr(compute_resources, "available_memory_bytes", lambda: 16e9)
    assert compute_resources.memory_limit_bytes(None) == pytest.approx(
        compute_resources.DEFAULT_MEMORY_FRACTION * 16e9
    )
    for bad in (0, -1, float("nan"), float("inf"), "8", True, np.True_):
        with pytest.raises(ValueError):
            compute_resources.check_max_memory_usage_in_gb(bad)
    compute_resources.check_max_memory_usage_in_gb(None)
    compute_resources.check_max_memory_usage_in_gb(8)


def test_a_result_is_released_once_it_has_been_handled():
    """Keeping every finished future would keep every result until the last is done."""
    import concurrent.futures
    import gc
    import weakref

    from gplately.utils import compute_resources

    futures = []

    class RecordingExecutor(concurrent.futures.ThreadPoolExecutor):
        def submit(self, *args, **kwargs):
            future = super().submit(*args, **kwargs)
            futures.append(weakref.ref(future))
            return future

    with RecordingExecutor(max_workers=1) as executor:
        results = compute_resources.results_as_completed(
            executor, pow, [(2, exponent) for exponent in range(4)]
        )
        handled = [next(results)]
        handled.append(next(results))
        gc.collect()
        # The first has been handled, and the caller has moved on from it.
        assert sum(future() is None for future in futures) >= 1
        handled.extend(results)
    assert sorted(handled) == [1, 2, 4, 8]


def test_no_more_calls_than_allowed_wait_to_be_handed_over():
    """If the caller is slower than the workers, finished results wait in bounded numbers."""
    import concurrent.futures

    from gplately.utils import compute_resources

    submitted = []

    class CountingExecutor(concurrent.futures.ThreadPoolExecutor):
        def submit(self, *args, **kwargs):
            submitted.append(args)
            return super().submit(*args, **kwargs)

    handed_over = []
    most_outstanding = 0
    with CountingExecutor(max_workers=4) as executor:
        for result in compute_resources.results_as_completed(
            executor, pow, [(2, exponent) for exponent in range(10)], max_in_flight=3
        ):
            handed_over.append(result)
            # Submitted and not yet handed over, besides this one. (Its replacement is
            # submitted before it is handed over, so that its worker stays busy.)
            most_outstanding = max(most_outstanding, len(submitted) - len(handed_over))
    assert most_outstanding <= 3
    assert sorted(handed_over) == [2**exponent for exponent in range(10)]


def test_at_least_one_call_must_be_allowed_in_flight():
    import concurrent.futures

    from gplately.utils import compute_resources

    with concurrent.futures.ThreadPoolExecutor(max_workers=1) as executor:
        with pytest.raises(ValueError, match="max_in_flight"):
            next(
                compute_resources.results_as_completed(
                    executor, pow, [(2, 1)], max_in_flight=0
                )
            )


def test_workers_numerical_threads_are_limited_to_their_share(monkeypatch):
    from gplately.utils.compute_resources import available_cpu_count, worker_processes

    # Read in the worker. (Not `os.environ.get` itself: a bound method would be pickled with a
    # copy of this process's environment.)
    def threads_in_worker():
        return os.environ.get("OMP_NUM_THREADS")

    monkeypatch.delenv("OMP_NUM_THREADS", raising=False)
    with worker_processes(2) as executor:
        threads = executor.submit(threads_in_worker).result()
    assert threads == str(max(1, available_cpu_count() // 2))

    # A limit the caller has set is left alone.
    monkeypatch.setenv("OMP_NUM_THREADS", "3")
    with worker_processes(2) as executor:
        assert executor.submit(threads_in_worker).result() == "3"


@requires_pybacktrack
def test_use_all_cpus_is_checked_before_steps_1_to_4(
    monkeypatch, synthetic_age_grid_filename, tmp_path
):
    from gplately.grids import paleobathymetry as paleobathymetry_module

    def fail_if_called(*args, **kwargs):
        raise AssertionError("Step 2 ran")

    monkeypatch.setattr(paleobathymetry_module, "_distance_grids", fail_if_called)
    with pytest.raises(TypeError, match="use_all_cpus"):
        generate_paleobathymetry_grids(
            rotation_model="rotations.rot",
            proximity_features="cobs.gpml",
            topological_features="topologies.gpml",
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
            output_directory=str(tmp_path),
            pybacktrack=True,
            static_polygon_filename="static_polygons.gpml",
            present_day_age_grid_filename=synthetic_age_grid_filename,
            pybacktrack_kwargs={"use_all_cpus": 4.0},
        )


@requires_pybacktrack
@pytest.mark.parametrize(
    "name",
    [
        # merge_pybacktrack_paleobathymetry()'s own ...
        "max_memory_usage_in_gb",
        "grid_spacing_degrees",
        # ... and pyBacktrack's, which it sets.
        "age_grid_filename",
        "output_file_decimal_places_in_time",
    ],
)
def test_pybacktrack_kwargs_cannot_set_what_generate_paleobathymetry_grids_sets(
    monkeypatch, synthetic_age_grid_filename, tmp_path, name
):
    """Only pyBacktrack's own arguments, refused before Steps 1-4 rather than at Step 5."""
    from gplately.grids import paleobathymetry as paleobathymetry_module

    def fail_if_called(*args, **kwargs):
        raise AssertionError("Step 2 ran")

    monkeypatch.setattr(paleobathymetry_module, "_distance_grids", fail_if_called)
    with pytest.raises(TypeError, match=f"pybacktrack_kwargs cannot set {name}"):
        generate_paleobathymetry_grids(
            rotation_model="rotations.rot",
            proximity_features="cobs.gpml",
            topological_features="topologies.gpml",
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
            output_directory=str(tmp_path),
            pybacktrack=True,
            static_polygon_filename="static_polygons.gpml",
            present_day_age_grid_filename=synthetic_age_grid_filename,
            pybacktrack_kwargs={name: 5},
        )


def test_step_2_is_closed_when_a_later_step_fails(
    monkeypatch, synthetic_age_grid_filename, tmp_path
):
    """Closing Step 2's iterator is what stops its workers."""
    from gplately.grids import paleobathymetry as paleobathymetry_module

    lon = np.linspace(-180.0, 180.0, 37)
    lat = np.linspace(-90.0, 90.0, 19)
    closed = []

    def fake_distance_grids(rotation_model, *, age_grid_filenames_and_times, **kwargs):
        def grids():
            try:
                for filename, time in age_grid_filenames_and_times:
                    yield filename, time, lon, lat, np.full(
                        (lat.size, lon.size), 500.0
                    ), None
            finally:
                closed.append(True)

        return [], grids()

    def full_disk(*args, **kwargs):
        raise OSError("No space left on device")

    monkeypatch.setattr(paleobathymetry_module, "_distance_grids", fake_distance_grids)
    monkeypatch.setattr(paleobathymetry_module, "write_netcdf_grid", full_disk)
    with pytest.raises(OSError, match="No space left"):
        generate_paleobathymetry_grids(
            rotation_model="rotations.rot",
            proximity_features="cobs.gpml",
            topological_features="topologies.gpml",
            age_grid_filenames_and_times=[
                (synthetic_age_grid_filename, time) for time in (0.0, 1.0)
            ],
            output_directory=str(tmp_path),
        )
    assert closed == [True]


# =============================================================================
# What the final audit of the workflow found
# =============================================================================

# -- Age grids must be global -------------------------------------------------------


@pytest.mark.parametrize(
    "grid_lon, grid_lat, is_global",
    [
        # Gridline-registered: the first and last columns are the same meridian.
        (np.linspace(-180.0, 180.0, 37), np.linspace(-90.0, 90.0, 19), True),
        (np.linspace(0.0, 360.0, 37), np.linspace(-90.0, 90.0, 19), True),
        # North first.
        (np.linspace(-180.0, 180.0, 37), np.linspace(90.0, -90.0, 19), True),
        # Without the repeated column.
        (np.linspace(-180.0, 170.0, 36), np.linspace(-90.0, 90.0, 19), True),
        # Pixel-registered: rows and columns at the centres of the cells.
        (np.linspace(-175.0, 175.0, 36), np.linspace(-85.0, 85.0, 18), True),
        (np.linspace(5.0, 355.0, 36), np.linspace(85.0, -85.0, 18), True),
        # With coordinates stored as 32-bit numbers, which are not quite 179.95 and 89.95.
        (
            np.linspace(-179.95, 179.95, 3600).astype("float32"),
            np.linspace(-89.95, 89.95, 1800).astype("float32"),
            True,
        ),
        # Regional.
        (np.linspace(40.0, 100.0, 7), np.linspace(-40.0, 0.0, 5), False),
        # All the way round, but not to the poles; and to the poles, but not all the way.
        (np.linspace(-180.0, 180.0, 37), np.linspace(-80.0, 80.0, 17), False),
        (np.linspace(-180.0, 150.0, 34), np.linspace(-90.0, 90.0, 19), False),
        (np.linspace(-180.0, 180.0, 37), np.linspace(0.0, 90.0, 10), False),
    ],
)
def test_which_age_grids_are_global(tmp_path, grid_lon, grid_lat, is_global):
    from gplately.grids._grids import _check_age_grid_is_global, _sample_age_grid_file

    age_grid_filename = _write_age_grid_verbatim(
        tmp_path / "ages.nc",
        grid_lon,
        grid_lat,
        np.full((grid_lat.size, grid_lon.size), 7.0),
    )
    points = np.array([0.0, 180.0, -180.0, 37.0]), np.array([0.0, 90.0, -90.0, -41.0])
    if is_global:
        # Read from the file (its coordinates alone), and given them.
        _check_age_grid_is_global(age_grid_filename)
        _check_age_grid_is_global(age_grid_filename, grid_lon, grid_lat)
        # It has ages everywhere, the poles and the dateline included.
        np.testing.assert_array_equal(
            _sample_age_grid_file(age_grid_filename, *points), np.full(4, 7.0)
        )
    else:
        for arguments in ((), (grid_lon, grid_lat)):
            with pytest.raises(ValueError, match="ages.nc' is not global: it has"):
                _check_age_grid_is_global(age_grid_filename, *arguments)
        with pytest.raises(ValueError, match="is not global"):
            _sample_age_grid_file(age_grid_filename, *points)


def test_a_pixel_registered_age_grid_on_0_to_360_is_sampled_at_its_own_columns(
    tmp_path,
):
    """Reading it used to put in a column at -180, half a cell before the next: taken as
    evenly spaced with the rest, every column was sampled up to half a cell off."""
    from gplately.grids._grids import _sample_age_grid_file

    grid_lon = np.arange(5.0, 360.0, 10.0)
    grid_lat = np.arange(-85.0, 90.0, 10.0)
    # The age at each longitude is how far it is from 180 (so 175 Ma either side of 0).
    age = np.repeat(np.abs(grid_lon - 180.0)[np.newaxis, :], grid_lat.size, axis=0)
    age_grid_filename = _write_age_grid_verbatim(
        tmp_path / "ages.nc", grid_lon, grid_lat, age
    )
    lon = np.array([-175.0, -170.0, -95.0, 0.0, 5.0, 90.0, 172.0, 180.0, -180.0])
    np.testing.assert_allclose(
        _sample_age_grid_file(age_grid_filename, lon, np.full(lon.size, 20.0)),
        [5.0, 10.0, 85.0, 175.0, 175.0, 90.0, 8.0, 5.0, 5.0],
        atol=1e-4,
    )


def test_an_age_grid_in_two_pieces_is_not_global():
    """A regional grid across the dateline stored as two pieces, at either end of -180 to
    180: all the way round, to look at its first and last columns."""
    from gplately.grids._grids import _check_age_grid_is_global

    with pytest.raises(ValueError, match="is not global"):
        _check_age_grid_is_global(
            "ages.nc",
            np.array([-180.0, -170.0, -160.0, -150.0, 150.0, 160.0, 170.0, 180.0]),
            np.linspace(-90.0, 90.0, 19),
        )


def test_an_unevenly_spaced_age_grid_is_refused(tmp_path):
    """Earlier versions read a pixel-registered grid on 0 to 360 with a column put in at
    -180, half a cell before the next. One saved like that is sampled as if it were evenly
    spaced, up to half a cell off."""
    from gplately.grids._grids import _sample_age_grid_file

    grid_lon = np.concatenate(([-180.0], np.arange(-179.5, 180.0)))
    grid_lat = np.arange(-89.5, 90.0)
    age_grid_filename = _write_age_grid_verbatim(
        tmp_path / "ages.nc", grid_lon, grid_lat, np.full((180, 361), 7.0)
    )
    with pytest.raises(ValueError, match="evenly spaced"):
        _sample_age_grid_file(age_grid_filename, np.zeros(1), np.zeros(1))


def test_an_age_grid_that_is_not_global_is_refused_by_every_step(
    monkeypatch,
    tmp_path,
    synthetic_age_grid_filename,
    gplately_muller_reconstruction_files,
):
    """It was sampled as if it wrapped round the globe: repeated all over it, in Step 2's
    ocean points and in the ages of Steps 1, 3 and 4. The workflow is global (and
    pyBacktrack's grids are), so it is refused, before any grid is made."""
    from gplately.grids import paleobathymetry as paleobathymetry_module
    from gplately.grids._grids import write_netcdf_grid

    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    # 40 to 100 E, 40 S to 0, every 10 degrees.
    regional = str(tmp_path / "regional_ages.nc")
    write_netcdf_grid(regional, np.full((5, 7), 3.0), extent=(40.0, 100.0, -40.0, 0.0))
    # (After a global one, which is fine.)
    age_grids = [(synthetic_age_grid_filename, 0.0), (regional, 1.0)]
    refused = pytest.raises(ValueError, match="regional_ages.nc' is not global")

    # Step 2.
    with refused:
        generate_passive_margin_distance_grids(
            rotation_model,
            topological_features=topology_features,
            age_grid_filenames_and_times=age_grids,
            grid_spacing=10.0,
            internal_grid_spacing=None,
            max_reconstruction_time=2,
            output_directory=str(tmp_path / "distances"),
        )
    # Step 3.
    with refused:
        generate_sediment_thickness_grids(
            age_grids,
            _flat_distance_grids([0.0, 1.0]),
            output_directory=str(tmp_path / "sediment"),
        )
    # Steps 1, 3 and 4, on distance grids from an earlier run.
    with refused:
        generate_paleobathymetry_grids(
            None,
            age_grid_filenames_and_times=age_grids,
            distance_grids=_flat_distance_grids([0.0, 1.0]),
            grid_spacing=10.0,
            output_directory=str(tmp_path / "paleobathymetry"),
        )
    # No grid of the global age grid before it was written first.
    assert [
        path for path in tmp_path.rglob("*.nc") if path.name != "regional_ages.nc"
    ] == []

    # Step 5's present-day age grid: before Steps 1-4 ...
    def fail_if_called(*args, **kwargs):
        raise AssertionError("Step 2 ran")

    monkeypatch.setattr(paleobathymetry_module, "_import_pybacktrack", lambda: None)
    monkeypatch.setattr(paleobathymetry_module, "_distance_grids", fail_if_called)
    with refused:
        generate_paleobathymetry_grids(
            **_step_5_arguments(tmp_path, synthetic_age_grid_filename, [0.0])
            | {"present_day_age_grid_filename": regional}
        )
    # ... and from merge_pybacktrack_paleobathymetry() itself, before pyBacktrack is called.
    pybacktrack = _FakePyBacktrack(monkeypatch)
    with refused:
        _merge_with_fake_pybacktrack(
            grid_spacing_degrees=10.0,
            oldest_time=1.0,
            present_day_age_grid_filename=regional,
        )
    assert pybacktrack.calls == []


def test_a_pixel_registered_age_grid_gives_each_pole_its_own_rows_ages(tmp_path):
    """Its first and last rows are half a cell from the poles. Sampling wrapped round the
    poles, so each pole's row of the output had the mean of the two rows' ages."""
    grid_lon = np.arange(-175.0, 176.0, 10.0)
    grid_lat = np.arange(-85.0, 86.0, 10.0)
    # 5 Ma in the southernmost row, to 90 Ma in the northernmost.
    age = np.repeat(((grid_lat + 95.0) / 2.0)[:, np.newaxis], grid_lon.size, axis=1)
    age_grid_filename = _write_age_grid_verbatim(
        tmp_path / "pixel_ages.nc", grid_lon, grid_lat, age
    )
    _, _, depth = generate_paleobathymetry_grids(
        None,
        age_grid_filenames_and_times=[(age_grid_filename, 0.0)],
        distance_grids=_flat_distance_grids([0.0]),
        grid_spacing=10.0,
    )[0.0]

    def depth_at(age):
        return add_sediment_to_basement_depth(
            age_to_basement_depth(age), dutkiewicz_2017_sediment_thickness(age, 500.0)
        )

    assert np.isfinite(depth).all()
    np.testing.assert_allclose(depth[0], depth_at(5.0))
    np.testing.assert_allclose(depth[-1], depth_at(90.0))
    # And across the dateline, the same as beside it.
    np.testing.assert_allclose(depth[:, 0], depth[:, 1])
    np.testing.assert_allclose(depth[:, -1], depth[:, 0])


# -- Proximity features that are not valid at Step 2's time steps -------------------


def _margin_valid(begin_time, end_time):
    feature = pygplates.Feature()
    feature.set_geometry(pygplates.PolylineOnSphere([(0.0, -30.0), (40.0, -30.0)]))
    feature.set_reconstruction_plate_id(0)
    feature.set_valid_time(begin_time, end_time)
    return feature


def test_time_steps_with_no_valid_feature_are_found():
    from gplately.grids.distance_grids import _times_without_valid_features

    times = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]
    always = pygplates.Feature()
    assert _times_without_valid_features([always], times) == []
    assert _times_without_valid_features([_margin_valid(2.0, 0.0)], times) == [
        3.0,
        4.0,
        5.0,
    ]
    # Each valid for its own time step, as generate_passive_margins() makes them: every 2
    # Myr with a time step of 1 leaves the steps between with none.
    margins = [
        _margin_valid(time + 0.5 - _VALID_TIME_EPSILON, time - 0.5)
        for time in (0.0, 2.0, 4.0)
    ]
    assert _times_without_valid_features(margins, times) == [1.0, 3.0, 5.0]
    assert _times_without_valid_features(margins + [always], times) == []


def test_step_2_warns_of_time_steps_its_proximity_features_are_not_valid_at(
    gplately_caplog,
    synthetic_age_grid_filename,
    gplately_muller_reconstruction_files,
):
    """Features are reconstructed only where valid, so a time step with none has nothing to
    measure to, and every ocean point was recorded at the greatest distance there is with no
    message: passive margins made only at the age grids' times (Step 2 reconstructs far past
    them), or further apart than Step 2's steps."""
    from gplately.grids import distance_grids as distance_grids_module

    rotation_model, topology_features, _ = gplately_muller_reconstruction_files

    def step_2(proximity_features):
        gplately_caplog.clear()
        # Reconstructed from 0 Ma back to 5 Ma: six time steps.
        _, grids = distance_grids_module._distance_grids(
            rotation_model,
            proximity_features=proximity_features,
            topological_features=topology_features,
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
            grid_spacing=10.0,
            internal_grid_spacing=None,
            max_reconstruction_time=5,
        )
        grids.close()
        return [
            record.getMessage()
            for record in gplately_caplog.records
            if record.levelname == "WARNING"
        ]

    # Margins that stop at 2 Ma.
    (warning,) = step_2([_margin_valid(2.0, 0.0)])
    assert (
        "none of the proximity features given is valid at 3 of its 6 time steps "
        "(3, 4, 5 Ma)"
    ) in warning
    assert "every 1 Myr" in warning and "from 0 Ma back to 5 Ma" in warning
    # Margins every 2 Myr, each valid for 1 Myr.
    (warning,) = step_2(
        [
            _margin_valid(time + 0.5 - _VALID_TIME_EPSILON, time - 0.5)
            for time in (0.0, 2.0, 4.0)
        ]
    )
    assert "valid at 3 of its 6 time steps (1, 3, 5 Ma)" in warning
    # Valid throughout (or with no valid time at all): nothing to say.
    assert step_2([_margin_valid(5.0, 0.0)]) == []
    assert step_2([_margin_valid(float("inf"), float("-inf"))]) == []
    # None valid at any step: nothing to measure to at all, as with no features.
    with pytest.raises(
        ValueError, match="None of the proximity features given is valid at any"
    ):
        step_2([_margin_valid(100.0, 50.0)])


# -- Step 2's own arguments ---------------------------------------------------------


@pytest.mark.parametrize("time", [-2.0, float("nan")])
def test_a_negative_age_grid_time_is_refused(time):
    with pytest.raises(ValueError, match="age grid's time must not be negative"):
        generate_passive_margin_distance_grids(
            "does-not-exist.rot",
            topological_features="does-not-exist.gpml",
            age_grid_filenames_and_times=[("does-not-exist.nc", time)],
        )


@pytest.mark.parametrize("clamp_distance_km", [0, 0.0, -1.0, float("nan"), "3000"])
def test_a_clamp_that_is_not_positive_is_refused(clamp_distance_km):
    """0 clamped every mean distance to 0: a grid of zeros."""
    with pytest.raises(ValueError, match="clamp_distance_km must be positive"):
        generate_passive_margin_distance_grids(
            "does-not-exist.rot",
            topological_features="does-not-exist.gpml",
            age_grid_filenames_and_times=[("does-not-exist.nc", 0.0)],
            clamp_distance_km=clamp_distance_km,
        )


def test_cli_clamp_distance_is_positive_or_none():
    for add_parser, name in (
        (distance_grids_cmd.add_parser, "generate-distance-grids"),
        (paleobathymetry_cmd.add_parser, "paleobathymetry"),
    ):
        parser = _build_subparser(add_parser)
        assert parser.parse_args([name, "out"]).clamp_distance_km == 3000.0
        for value, clamp in (("2500", 2500.0), ("none", None), ("inf", None)):
            args = parser.parse_args([name, "out", "--clamp-distance-km", value])
            assert args.clamp_distance_km == clamp
        for value in ("0", "-5", "nan", "off"):
            with pytest.raises(SystemExit):
                parser.parse_args([name, "out", "--clamp-distance-km", value])


def test_one_process_is_planned_with_what_a_task_adds_to_this_one(
    monkeypatch, gplately_caplog
):
    """A task's memory is measured in a worker, whose whole memory a task on a worker costs.
    A plan that ends on one process runs in this one, where the features are loaded already:
    sized with a worker's cost it took fewer age grids per task, and warned that Step 2 may
    exceed a limit it fits."""
    import contextlib

    from gplately.grids import distance_grids as distance_grids_module
    from gplately.utils import compute_resources

    class InThisProcess:
        def submit(self, function, *args):
            class Result:
                def result(self):
                    return function(*args)

            return Result()

    @contextlib.contextmanager
    def fake_worker_processes(*args):
        yield InThisProcess()

    # A worker with 1.0 GB before a task is set up and 1.4 GB after: 0.4 GB added.
    monkeypatch.setattr(
        distance_grids_module,
        "_measure_task_memory",
        lambda setup, filename, time: (1.0e9, 1.4e9, 120.0, 650.0),
    )
    monkeypatch.setattr(compute_resources, "worker_processes", fake_worker_processes)
    monkeypatch.setattr(compute_resources, "process_memory_bytes", lambda: 0)
    counts = [(f"age_{time}.nc", float(time), 125_000) for time in range(30)]

    # 1.5 GB: not even one worker (1.75 GB with the safety factor), but this process can.
    plan, tasks = distance_grids_module._choose_distance_tasks(
        {}, counts, 4, 1.5, num_points=260_000, num_output_points=0
    )
    assert plan.num_workers == 1 and plan.fits
    assert plan.task_bytes < 1.5e9
    assert (plan.batch_size, len(tasks)) == (30, 1)
    assert "may exceed the memory limit" not in gplately_caplog.text

    # With room for workers, a task is still sized with a worker's whole cost.
    plan, _ = distance_grids_module._choose_distance_tasks(
        {}, counts, 4, 6.0, num_points=260_000, num_output_points=0
    )
    assert plan.num_workers > 1 and plan.task_bytes > 1.75e9


# -- The driver: Step 3's distance limit, and what it is given ----------------------


def _driver_with_distances(monkeypatch, distance_km, seen=None):
    """generate_paleobathymetry_grids() with Step 2 replaced by a grid of `distance_km`."""
    from gplately.grids import paleobathymetry as paleobathymetry_module

    lon = np.linspace(-180.0, 180.0, 37)
    lat = np.linspace(-90.0, 90.0, 19)

    def fake_distance_grids(rotation_model, *, age_grid_filenames_and_times, **kwargs):
        if seen is not None:
            seen.update(kwargs)
        return [], (
            (filename, time, lon, lat, np.full((lat.size, lon.size), distance_km), None)
            for filename, time in age_grid_filenames_and_times
        )

    monkeypatch.setattr(paleobathymetry_module, "_distance_grids", fake_distance_grids)


def test_clamp_distance_km_does_not_set_step_3s_distance_limit(
    monkeypatch, synthetic_age_grid_filename
):
    """The sediment-thickness relationship was fitted over distances up to 3000 km, and Step
    3 clamps to that itself. Step 2's clamp also set it, so that with no clamp, or a larger
    one, Step 3 evaluated its polynomial beyond its range."""
    seen = {}
    _driver_with_distances(monkeypatch, 3600.0, seen)

    def run(**kwargs):
        return generate_paleobathymetry_grids(
            "rotations.rot",
            topological_features="topologies.gpml",
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
            grid_spacing=10.0,
            **kwargs,
        )[0.0][2]

    default = run()
    assert seen["clamp_distance_km"] == 3000.0
    for clamp_distance_km in (None, 5000.0, 1000.0):
        np.testing.assert_array_equal(run(clamp_distance_km=clamp_distance_km), default)
        # (Passed on to Step 2, whose grids it clamps.)
        assert seen["clamp_distance_km"] == clamp_distance_km
    # Step 3's limit is set through its own arguments.
    further = run(sediment_thickness_kwargs={"max_distance_km": 5000.0})
    ocean = np.isfinite(default)
    assert ocean.any() and np.all(further[ocean] < default[ocean])
    assert np.max(default[ocean] - further[ocean]) > 1.0


@pytest.mark.parametrize(
    "sediment_thickness_kwargs, error",
    [
        # (predicting-sediment-thickness's name for mean_distance_km.)
        ({"mean_distance": 1835.0}, TypeError),
        ({"polynomial_coefficients": (1.0,) * 9}, IndexError),
    ],
)
def test_sediment_thickness_kwargs_are_checked_before_step_2_runs(
    monkeypatch, synthetic_age_grid_filename, sediment_thickness_kwargs, error
):
    from gplately.grids import paleobathymetry as paleobathymetry_module

    def fail_if_called(*args, **kwargs):
        raise AssertionError("Step 2 ran")

    monkeypatch.setattr(paleobathymetry_module, "_distance_grids", fail_if_called)
    with pytest.raises(error):
        generate_paleobathymetry_grids(
            "rotations.rot",
            topological_features="topologies.gpml",
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
            sediment_thickness_kwargs=sediment_thickness_kwargs,
        )


@pytest.mark.parametrize(
    "nprocs, error", [(0, ValueError), (2.5, TypeError), ("2", TypeError)]
)
def test_nprocs_is_checked_when_step_2_does_not_run(
    monkeypatch, synthetic_age_grid_filename, nprocs, error
):
    """Given distance grids, Step 5 was the first to look at it: after Steps 1, 3 and 4 (and
    it took 0 for one process)."""
    from gplately.grids import paleobathymetry as paleobathymetry_module

    def fail_if_called(*args, **kwargs):
        raise AssertionError("the distance grids were taken up")

    monkeypatch.setattr(paleobathymetry_module, "_given_distance_grids", fail_if_called)
    with pytest.raises(error, match="nprocs"):
        generate_paleobathymetry_grids(
            None,
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
            distance_grids=_flat_distance_grids([0.0]),
            grid_spacing=10.0,
            nprocs=nprocs,
        )


def _distance_grid_on(lon, lat):
    return lon, lat, np.full((len(lat), len(lon)), 500.0)


@pytest.mark.parametrize(
    "lon, lat",
    [
        # North-up, as GDAL writes grids.
        (np.linspace(-180.0, 180.0, 37), np.linspace(90.0, -90.0, 19)),
        # Regional.
        (np.linspace(0.0, 90.0, 10), np.linspace(0.0, 40.0, 5)),
        # Pixel-registered.
        (np.linspace(-175.0, 175.0, 36), np.linspace(-85.0, 85.0, 18)),
        # On longitudes of 0 to 360.
        (np.linspace(0.0, 360.0, 37), np.linspace(-90.0, 90.0, 19)),
    ],
)
def test_a_distance_grid_that_is_not_on_step_2s_grid_is_refused(
    synthetic_age_grid_filename, tmp_path, lon, lat
):
    """The grids made from it are written as the global grid Step 2 produces, whatever its
    own coordinates: a north-up one upside down, a regional one stretched over the globe.
    """
    with pytest.raises(ValueError, match="not on the global grid Step 2 produces"):
        generate_paleobathymetry_grids(
            None,
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
            distance_grids={0.0: _distance_grid_on(lon, lat)},
            grid_spacing=10.0,
            output_directory=str(tmp_path),
        )
    with pytest.raises(ValueError, match="not on the global grid Step 2 produces"):
        generate_sediment_thickness_grids(
            [(synthetic_age_grid_filename, 0.0)],
            {0.0: _distance_grid_on(lon, lat)},
            output_directory=str(tmp_path),
        )
    assert list(tmp_path.iterdir()) in ([], [tmp_path / "SedimentThickness"])


def test_distance_grids_are_checked_before_any_grid_is_made(
    synthetic_age_grid_filename, tmp_path
):
    """One that is not on Step 2's grid was refused when its time came, after the grids of
    the times before it had been made and written."""
    lon = np.linspace(-180.0, 180.0, 37)
    north_up = _distance_grid_on(lon, np.linspace(90.0, -90.0, 19))
    north_up_filename = _write_age_grid_verbatim(tmp_path / "distance.nc", *north_up)
    age_grids = [(synthetic_age_grid_filename, time) for time in (0.0, 1.0)]
    for last in (north_up, north_up_filename):
        distance_grids = _flat_distance_grids([0.0]) | {1.0: last}
        with pytest.raises(ValueError, match="for 1.0 Ma is not on the global grid"):
            generate_paleobathymetry_grids(
                None,
                age_grid_filenames_and_times=age_grids,
                distance_grids=distance_grids,
                grid_spacing=10.0,
                output_directory=str(tmp_path / "paleobathymetry"),
            )
        with pytest.raises(ValueError, match="for 1.0 Ma is not on the global grid"):
            generate_sediment_thickness_grids(
                age_grids, distance_grids, output_directory=str(tmp_path / "sediment")
            )
    assert [path.name for path in tmp_path.rglob("*.nc")] == ["distance.nc"]


def test_a_negative_time_is_refused_when_step_2_does_not_run(
    synthetic_age_grid_filename, tmp_path
):
    age_grids = [(synthetic_age_grid_filename, time) for time in (0.0, -1.0)]
    with pytest.raises(ValueError, match="age grid's time must not be negative"):
        generate_paleobathymetry_grids(
            None,
            age_grid_filenames_and_times=age_grids,
            distance_grids=_flat_distance_grids([0.0, -1.0]),
            grid_spacing=10.0,
            output_directory=str(tmp_path),
        )
    with pytest.raises(ValueError, match="age grid's time must not be negative"):
        generate_sediment_thickness_grids(
            age_grids,
            _flat_distance_grids([0.0, -1.0]),
            output_directory=str(tmp_path),
        )
    assert list(tmp_path.rglob("*.nc")) == []


def test_a_north_up_distance_grid_file_is_refused(
    synthetic_age_grid_filename, tmp_path
):
    lon = np.linspace(-180.0, 180.0, 37)
    lat = np.linspace(90.0, -90.0, 19)
    distance_filename = _write_age_grid_verbatim(
        tmp_path / "distance.nc", lon, lat, np.full((19, 37), 500.0)
    )
    with pytest.raises(ValueError, match="latitudes from 90 to -90"):
        generate_paleobathymetry_grids(
            None,
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
            distance_grids={0.0: distance_filename},
            grid_spacing=10.0,
        )


# -- Masked arrays ------------------------------------------------------------------


def test_masked_values_are_no_value_to_the_formulas():
    """np.asarray() returns what lies under a mask (a fill value such as -9999 or 9.97e36),
    which was taken for an age, a distance or a depth."""
    masked = np.ma.masked_array([50.0, -9999.0, 9.96921e36], mask=[False, True, True])
    plain = np.array([50.0, np.nan, np.nan])

    for model in AGE_DEPTH_MODELS:
        depth = age_to_basement_depth(masked, model=model)
        assert not np.ma.isMaskedArray(depth)
        np.testing.assert_array_equal(depth, age_to_basement_depth(plain, model=model))
    for age, distance in ((masked, np.full(3, 500.0)), (np.full(3, 50.0), masked)):
        thickness = dutkiewicz_2017_sediment_thickness(age, distance)
        assert not np.ma.isMaskedArray(thickness)
        np.testing.assert_array_equal(np.isnan(thickness), [False, True, True])
    np.testing.assert_array_equal(
        np.isnan(sediment_isostatic_correction(masked)), [False, True, True]
    )
    for basement, sediment in (
        (masked, np.full(3, 100.0)),
        (-np.full(3, 4000.0), masked),
    ):
        np.testing.assert_array_equal(
            np.isnan(add_sediment_to_basement_depth(basement, sediment)),
            [False, True, True],
        )
    # Integer masked arrays too, and nothing masked.
    np.testing.assert_array_equal(
        np.isnan(
            age_to_basement_depth(np.ma.masked_array([50, 60], mask=[True, False]))
        ),
        [True, False],
    )
    np.testing.assert_array_equal(
        age_to_basement_depth(np.ma.masked_array([50.0, 60.0])),
        age_to_basement_depth([50.0, 60.0]),
    )


@pytest.mark.parametrize("fill_value", [-9999.0, None])
def test_a_distance_grid_files_missing_values_give_no_sediment(
    synthetic_age_grid_filename, tmp_path, fill_value
):
    """A distance grid whose missing values are a fill value, not NaN (as any file written
    with ``significant_digits`` has them), is read as a masked array: the fill value was
    taken for a distance, giving 7.8e218 m of sediment for -9999, or 120 m for the netCDF
    default."""
    lon = np.linspace(-180.0, 180.0, 37)
    lat = np.linspace(-90.0, 90.0, 19)
    distance = np.full((19, 37), 500.0)
    no_distance = np.zeros((19, 37), dtype=bool)
    no_distance[5:8, 10:20] = True
    distance_filename = str(tmp_path / "distance.nc")
    with netCDF4.Dataset(distance_filename, "w") as cdf:
        cdf.createDimension("lon", lon.size)
        cdf.createDimension("lat", lat.size)
        cdf.createVariable("lon", "f8", ("lon",))[:] = lon
        cdf.createVariable("lat", "f8", ("lat",))[:] = lat
        z = cdf.createVariable("z", "f8", ("lat", "lon"), fill_value=fill_value)
        z[:, :] = np.ma.masked_array(distance, mask=no_distance)

    age = gplately.read_netcdf_grid(synthetic_age_grid_filename)
    expected = np.isfinite(np.ma.filled(age, np.nan)) & ~no_distance
    _, _, thickness = generate_sediment_thickness_grids(
        [(synthetic_age_grid_filename, 0.0)], {0.0: distance_filename}
    )[0.0]
    np.testing.assert_array_equal(np.isfinite(thickness), expected)
    assert thickness[expected].max() < 1000.0
    _, _, depth = generate_paleobathymetry_grids(
        None,
        age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
        distance_grids={0.0: distance_filename},
        grid_spacing=10.0,
    )[0.0]
    np.testing.assert_array_equal(np.isfinite(depth), expected)
    assert depth[expected].min() > -7000.0


# -- Step 5 ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "grid_spacing, intervals",
    [
        # Arc-minute spacings to 7 significant figures, which round up ...
        (0.1666667, 1080),
        (0.04166667, 4320),
        (0.01666667, 10800),
        (0.6666667, 270),
        (5.000001, 36),
        # ... or down ...
        (0.0833333, 2160),
        (0.3333333, 540),
        # ... and exact ones, which are given as they are.
        (0.1, 1800),
        (0.25, 720),
        (0.5, 360),
        (10.0, 18),
    ],
)
def test_pybacktrack_is_given_a_spacing_that_keeps_the_north_pole(
    grid_spacing, intervals
):
    """pyBacktrack takes floor(180 / spacing) + 1 latitudes, so a spacing a hair above a
    whole number of intervals (which Steps 1-4 take as that number) lost it the row at the
    North Pole and the column at 180: NaN in its merged grids, where Step 4 has values.
    """
    from gplately.grids.pybacktrack_paleobathymetry import _pybacktrack_grid_spacing

    spacing = _pybacktrack_grid_spacing(grid_spacing)
    assert math.floor(180.0 / spacing) == intervals
    assert math.floor(360.0 / spacing) == 2 * intervals
    assert spacing == pytest.approx(grid_spacing, rel=1e-6)
    if intervals * grid_spacing == 180.0:
        assert spacing == grid_spacing
    # Every whole number of intervals to an arc-second: the nodes Steps 1-4 have.
    assert _generate_input_points_grid(grid_spacing)[1].size == intervals + 1


def test_every_spacing_given_to_pybacktrack_keeps_its_grid():
    from gplately.grids.pybacktrack_paleobathymetry import _pybacktrack_grid_spacing

    for intervals in range(1, 21601, 7):
        spacing = _pybacktrack_grid_spacing(180.0 / intervals)
        assert math.floor(180.0 / spacing) == intervals
        assert math.floor(360.0 / spacing) == 2 * intervals


def test_step_5_passes_pybacktrack_and_its_memory_plan_that_spacing(monkeypatch):
    from gplately.grids import pybacktrack_paleobathymetry as module

    passed = []
    planned = []
    plan = module._plan_pybacktrack_calls

    def record_plan(times, grid_spacing, *args, **kwargs):
        planned.append(grid_spacing)
        return plan(times, grid_spacing, *args, **kwargs)

    monkeypatch.setattr(module, "_import_pybacktrack", lambda: None)
    monkeypatch.setattr(module, "_plan_pybacktrack_calls", record_plan)
    monkeypatch.setattr(
        module,
        "_call_in_worker_process",
        lambda function, output_file_prefix, processes_sharing_cpus, **kwargs: (
            passed.append(kwargs["grid_spacing_degrees"])
        ),
    )
    _merge_with_fake_pybacktrack(
        grid_spacing_degrees=5.000001,
        youngest_time=0.0,
        oldest_time=1.0,
        use_all_cpus=False,
    )
    assert passed == planned == [5.0]


@requires_pybacktrack
def test_pybacktracks_grid_at_that_spacing_reaches_the_north_pole():
    import pybacktrack

    from gplately.grids.pybacktrack_paleobathymetry import _pybacktrack_grid_spacing

    points = pybacktrack.generate_lon_lat_points(_pybacktrack_grid_spacing(5.000001))
    assert len(points) == 73 * 37
    assert max(lat for _, lat in points) == pytest.approx(90.0)
    assert max(lon for lon, _ in points) == pytest.approx(180.0)
    # As it was given before.
    assert len(pybacktrack.generate_lon_lat_points(5.000001)) == 72 * 36


def _step_5_arguments(tmp_path, synthetic_age_grid_filename, times, **kwargs):
    return dict(
        rotation_model="rotations.rot",
        proximity_features="cobs.gpml",
        topological_features="topologies.gpml",
        age_grid_filenames_and_times=[
            (synthetic_age_grid_filename, time) for time in times
        ],
        output_directory=str(tmp_path),
        pybacktrack=True,
        static_polygon_filename="static_polygons.gpml",
        present_day_age_grid_filename=synthetic_age_grid_filename,
        **kwargs,
    )


@pytest.mark.parametrize(
    "times, time_increment, decimal_places_in_time, in_first_call",
    [
        # The documented case: Step 4 would write _0.5Ma.nc, pyBacktrack look for _0.4Ma.nc.
        ([0.0, 0.15, 0.3, 0.45], 0.15, 1, True),
        # Only in a later call, whose times pyBacktrack generates again from its first: 16.5
        # (named 16) comes out 16.500000000000004 (named 17) from 1.1, say. Which time is
        # the first to differ depends on the computer: NumPy's arange() rounds once for each
        # time where its multiply and add are fused (macOS on Apple silicon), twice elsewhere.
        ([round(1.1 * step, 9) for step in range(31)], 1.1, 0, False),
    ],
)
def test_times_pybacktrack_would_name_differently_are_refused_before_steps_1_to_4(
    monkeypatch,
    synthetic_age_grid_filename,
    tmp_path,
    times,
    time_increment,
    decimal_places_in_time,
    in_first_call,
):
    """pyBacktrack is given the first and last time of a call and their spacing, and
    generates the times between again. On a rounding boundary of the decimal places, one can
    come out with another name: Step 5 then looked for a Step 4 grid that was not there,
    after Steps 1-4 and the backtracking."""
    from gplately.grids import paleobathymetry as paleobathymetry_module

    def fail_if_called(*args, **kwargs):
        raise AssertionError("Step 2 ran")

    monkeypatch.setattr(paleobathymetry_module, "_import_pybacktrack", lambda: None)
    monkeypatch.setattr(paleobathymetry_module, "_distance_grids", fail_if_called)
    arguments = _step_5_arguments(
        tmp_path, synthetic_age_grid_filename, times, time_increment=time_increment
    )
    with pytest.raises(ValueError, match="rounding boundary") as error:
        generate_paleobathymetry_grids(
            decimal_places_in_time=decimal_places_in_time, **arguments
        )
    time, name, generated_time, generated_name = re.search(
        r"the grid for (\S+) Ma is named for (\S+) Ma, but pyBacktrack, .* would get "
        r"(\S+) Ma and look for (\S+) Ma",
        str(error.value),
    ).groups()
    assert float(time) in times
    assert name == f"{float(time):.{decimal_places_in_time}f}"
    assert generated_name == f"{float(generated_time):.{decimal_places_in_time}f}"
    assert generated_name != name
    # It is a time NumPy generates on this computer, in the first call or only in a later one.
    all_times = np.arange(times[0], times[-1] + 1e-6, time_increment)
    assert (float(generated_time) in all_times) == in_first_call
    assert any(
        float(generated_time) in np.arange(first, times[-1] + 1e-6, time_increment)
        for first in all_times
    )
    assert f"decimal_places_in_time={decimal_places_in_time + 1}" in str(error.value)
    # One more decimal place, and the question does not arise: on to Step 2.
    with pytest.raises(AssertionError, match="Step 2 ran"):
        generate_paleobathymetry_grids(
            decimal_places_in_time=decimal_places_in_time + 1, **arguments
        )


def test_the_check_of_pybacktracks_times_is_the_comparison_of_every_name():
    """It compares only the names that could differ; so does it miss none."""
    from gplately.grids.pybacktrack_paleobathymetry import _check_pybacktrack_times

    def every_name_agrees(times, time_step, places):
        generated = [float(t) for t in np.arange(times[0], times[-1] + 1e-6, time_step)]
        calls = [(times, generated)] + [
            (
                times[first:],
                [
                    float(t)
                    for t in np.arange(
                        generated[first], generated[-1] + 1e-6, time_step
                    )
                ],
            )
            for first in range(1, len(times) - 1)
        ]
        return all(
            len(expected) == len(call_times)
            and all(
                format_time_in_filename(a, places) == format_time_in_filename(b, places)
                for a, b in zip(expected, call_times)
            )
            for expected, call_times in calls
        )

    refused = 0
    for time_step in (0.1, 0.15, 0.25, 0.3, 0.5, 0.7, 1.1, 1.5, 2.5, 0.05, 1, 5):
        for start in (0, 0.05, 0.5, 3.3, 100):
            for places in (0, 1, 2):
                times = [round(start + step * time_step, 9) for step in range(40)]
                try:
                    _check_pybacktrack_times(times, time_step, places)
                    accepted = True
                except ValueError:
                    accepted = False
                    refused += 1
                assert accepted == every_name_agrees(times, time_step, places), (
                    time_step,
                    start,
                    places,
                )
    assert refused > 10
    # Whole times, the usual case, at any number of them.
    _check_pybacktrack_times([float(time) for time in range(0, 1001)], 1.0, 0)
    _check_pybacktrack_times([0.0], 1.0, 0)


def test_each_pybacktrack_call_is_checked_for_the_names_of_its_times(monkeypatch):
    """Called directly, with the times in several calls: refused before the first."""
    from gplately.grids import pybacktrack_paleobathymetry as module

    pybacktrack = _FakePyBacktrack(monkeypatch)
    monkeypatch.setattr(
        module,
        "_plan_pybacktrack_calls",
        lambda times, *args, **kwargs: ([times[:5], times[5:]], 1, True),
    )
    with pytest.raises(ValueError, match="rounding boundary"):
        _merge_with_fake_pybacktrack(
            grid_spacing_degrees=10.0,
            youngest_time=0.0,
            oldest_time=33.0,
            time_step=1.1,
            decimal_places_in_time=0,
        )
    assert pybacktrack.calls == []
    _merge_with_fake_pybacktrack(
        grid_spacing_degrees=10.0,
        youngest_time=0.0,
        oldest_time=33.0,
        time_step=1.1,
        decimal_places_in_time=1,
    )
    assert [call[:2] for call in pybacktrack.calls] == [
        (0.0, 4.4),
        (5.5, pytest.approx(33.0)),
    ]


@pytest.mark.parametrize(
    "directory", ["runs/{8}", "runs/{name}", "runs/$time", "runs/${time}Ma", "runs/a$b"]
)
def test_step_5_is_given_the_output_directory_as_it_is(
    monkeypatch, synthetic_age_grid_filename, tmp_path, directory
):
    """pyBacktrack makes a template of the path and then fills in the time with
    str.format(): a brace in the output directory was an IndexError or a KeyError from it,
    after Steps 1-4 and the backtracking (and a "$time" was taken for the time)."""
    from gplately.grids import paleobathymetry as paleobathymetry_module
    from gplately.grids.pybacktrack_paleobathymetry import _pybacktrack_filename_format

    _driver_with_distances(monkeypatch, 500.0)
    passed = {}
    monkeypatch.setattr(paleobathymetry_module, "_import_pybacktrack", lambda: None)
    monkeypatch.setattr(
        paleobathymetry_module,
        "merge_pybacktrack_paleobathymetry",
        lambda **kwargs: passed.update(kwargs),
    )
    output_directory = os.path.join(str(tmp_path), *directory.split("/"))
    generate_paleobathymetry_grids(
        **_step_5_arguments(
            tmp_path, synthetic_age_grid_filename, [0.0, 1.0], grid_spacing=10.0
        )
        | {"output_directory": output_directory}
    )
    assert os.path.isfile(os.path.join(output_directory, "paleobathymetry_1Ma.nc"))

    # As pyBacktrack names its files, and finds Step 4's.
    def filename(file_prefix):
        return _pybacktrack_filename_format(file_prefix, "{time:.0f}").format(time=1.0)

    assert filename(passed["merge_paleobathymetry_filename_format"]) == os.path.join(
        output_directory, "paleobathymetry_1Ma.nc"
    )
    assert filename(passed["output_file_prefix"]) == os.path.join(
        output_directory, "PaleobathymetryPyBacktrack", "paleobathymetry_1Ma.nc"
    )


def test_merge_refuses_a_file_prefix_pybacktrack_could_not_format(monkeypatch):
    pybacktrack = _FakePyBacktrack(monkeypatch)
    arguments = dict(
        rotation_filenames="rotations.rot",
        static_polygon_filename="static_polygons.gpml",
        present_day_age_grid_filename=_global_age_grid_filename(),
        grid_spacing_degrees=10.0,
        oldest_time=1.0,
    )
    for output_file_prefix, merge_format, name in (
        ("runs/{8}/pb", "pb_${time}Ma.nc", "output_file_prefix"),
        ("runs/pb_${time}.nc", "runs/{name}/pb_${time}Ma.nc", "merge_paleobathymetry"),
        ("runs/{/pb_${time}.nc", "pb_${time}Ma.nc", "output_file_prefix"),
    ):
        with pytest.raises(ValueError, match=f"^{name}.* has a '{{' or '}}'"):
            merge_pybacktrack_paleobathymetry(
                output_file_prefix=output_file_prefix,
                merge_paleobathymetry_filename_format=merge_format,
                **arguments,
            )
    assert pybacktrack.calls == []
    # Doubled, a brace is part of the path.
    merge_pybacktrack_paleobathymetry(
        output_file_prefix="runs/{{8}}/pb",
        merge_paleobathymetry_filename_format="runs/{{8}}/pb_${time}Ma.nc",
        **arguments,
    )
    assert len(pybacktrack.calls) == 1


def test_merge_refuses_a_merge_format_with_no_time_before_backtracking(monkeypatch):
    """pyBacktrack appends the time to an output prefix that has no "${time}", but refuses
    such a merge format: once it has backtracked."""
    pybacktrack = _FakePyBacktrack(monkeypatch)
    for merge_format in ("steps/paleobathymetry_{time}Ma.nc", "steps/paleobathymetry"):
        with pytest.raises(
            ValueError, match="^merge_paleobathymetry_filename_format .* must have"
        ):
            merge_pybacktrack_paleobathymetry(
                output_file_prefix="out/paleobathymetry",
                merge_paleobathymetry_filename_format=merge_format,
                rotation_filenames="rotations.rot",
                static_polygon_filename="static_polygons.gpml",
                present_day_age_grid_filename=_global_age_grid_filename(),
                grid_spacing_degrees=10.0,
                oldest_time=1.0,
            )
    assert pybacktrack.calls == []


@pytest.mark.parametrize("present_day_age_grid_filename", ["age.nc?z", "not-there.nc"])
def test_a_present_day_age_grid_that_cannot_be_read_here_is_left_to_pybacktrack(
    monkeypatch, present_day_age_grid_filename
):
    """GPlately does not read it: pyBacktrack does, through GMT, which reads grids (and
    names) that netCDF4 does not. Only one whose coordinates can be read is checked."""
    pybacktrack = _FakePyBacktrack(monkeypatch)
    _merge_with_fake_pybacktrack(
        grid_spacing_degrees=10.0,
        oldest_time=1.0,
        present_day_age_grid_filename=present_day_age_grid_filename,
    )
    assert len(pybacktrack.calls) == 1


def test_the_time_may_be_in_a_directory_of_the_file_prefix_or_there_twice():
    """Both are templates to pyBacktrack. The first was refused (as every time having the
    same filename), and the second an IndexError."""
    from gplately.grids._utils import check_times_are_distinct_in_filenames
    from gplately.grids.pybacktrack_paleobathymetry import _filename_template

    template = _filename_template("out/${time}Ma/paleobathymetry.nc")
    check_times_are_distinct_in_filenames([0.0, 1.0], 0, template)
    with pytest.raises(ValueError, match="'out/0Ma/paleobathymetry.nc'"):
        check_times_are_distinct_in_filenames([0.0, 0.25], 0, template)
    template = _filename_template("out/pb_${time}_${time}.nc")
    check_times_are_distinct_in_filenames([0.0, 1.0], 0, template)
    with pytest.raises(ValueError, match="'pb_0_0.nc'"):
        check_times_are_distinct_in_filenames([0.0, 0.25], 0, template)


@requires_pybacktrack
def test_a_misspelt_pybacktrack_argument_is_reported_before_steps_1_to_4(
    monkeypatch, synthetic_age_grid_filename, tmp_path
):
    """It was pyBacktrack's TypeError, when Step 5 started."""
    from gplately.grids import paleobathymetry as paleobathymetry_module

    def fail_if_called(*args, **kwargs):
        raise AssertionError("Step 2 ran")

    monkeypatch.setattr(paleobathymetry_module, "_distance_grids", fail_if_called)
    with pytest.raises(
        TypeError,
        match="no argument named sea_level \\(did you mean sea_level_model\\?\\), zzz",
    ):
        generate_paleobathymetry_grids(
            **_step_5_arguments(
                tmp_path,
                synthetic_age_grid_filename,
                [0.0],
                pybacktrack_kwargs={"sea_level": "Haq87_SealevelCurve", "zzz": 1},
            )
        )
    # And from merge_pybacktrack_paleobathymetry(), called directly.
    with pytest.raises(TypeError, match="no argument named sea_level "):
        _merge_with_fake_pybacktrack(
            grid_spacing_degrees=10.0,
            oldest_time=1.0,
            sea_level="Haq87_SealevelCurve",
        )
    # One of pyBacktrack's own is passed on.
    with pytest.raises(AssertionError, match="Step 2 ran"):
        generate_paleobathymetry_grids(
            **_step_5_arguments(
                tmp_path,
                synthetic_age_grid_filename,
                [0.0],
                pybacktrack_kwargs={"sea_level_model": "Haq87_SealevelCurve"},
            )
        )


# -- Contouring -----------------------------------------------------------------------


@pytest.mark.parametrize("time_step", [0.0, -1.0, 1e-4, float("nan"), None])
def test_a_time_step_that_is_not_positive_is_refused_before_contouring(time_step):
    """Each feature is valid for its time step: zero or less was an error with no message,
    from pyGPlates, once the first times had been contoured."""
    from gplately import generate_continent_contours

    for function, kwargs in (
        (generate_passive_margins, {"topological_features": "does-not-exist.gpml"}),
        (generate_continent_contours, {}),
    ):
        with pytest.raises(ValueError, match="time_step must be positive"):
            function(
                "does-not-exist.rot",
                continent_polygon_features="does-not-exist.gpml",
                times=[0.0, 1.0],
                time_step=time_step,
                **kwargs,
            )


def test_continent_masks_can_be_written_without_being_kept(
    monkeypatch,
    tmp_path,
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
):
    """The commands return nothing, so they keep no mask once it is written (6.5 MB a time
    at 0.1 degrees), and reserve no memory for them."""
    from gplately.grids import continent_contouring as continent_contouring_module
    from gplately.utils import compute_resources

    rotation_model, _, _ = gplately_muller_reconstruction_files
    _, continents, _ = gplately_muller_static_geometries
    reserved = []
    memory_limit_and_budget_bytes = compute_resources.memory_limit_and_budget_bytes

    def record_reserve(max_memory_usage_in_gb=None, reserve_bytes=0):
        reserved.append(reserve_bytes)
        return memory_limit_and_budget_bytes(max_memory_usage_in_gb, reserve_bytes)

    monkeypatch.setattr(
        compute_resources, "memory_limit_and_budget_bytes", record_reserve
    )
    common = dict(
        continent_polygon_features=continents,
        times=[0.0, 10.0],
        contouring_options={"point_spacing_degrees": 5.0},
        anchor_plate_id=0,
        time_step=10.0,
        decimal_places_in_time=None,
        nprocs=1,
        max_memory_usage_in_gb=None,
    )
    kept = continent_contouring_module._generate_continent_contours(
        rotation_model, output_directory=str(tmp_path / "kept"), **common
    )
    written = continent_contouring_module._generate_continent_contours(
        rotation_model,
        output_directory=str(tmp_path / "written"),
        keep_continent_masks=False,
        **common,
    )
    assert sorted(kept["continent_masks"]) == [0.0, 10.0]
    assert written["continent_masks"] == {}
    assert reserved == [73 * 37 * 2, 0]
    for name in ("continent_mask_0.nc", "continent_mask_10.nc"):
        np.testing.assert_array_equal(
            gplately.read_netcdf_grid(str(tmp_path / "written" / name)),
            gplately.read_netcdf_grid(str(tmp_path / "kept" / name)),
        )
    assert len(written["continent_contour_features"]) == len(
        kept["continent_contour_features"]
    )


def test_a_threshold_that_is_not_a_finite_number_is_said_to_be_that():
    """Not "must not be negative, not nan"."""
    from gplately import continent_contouring_buffer_and_gap_ramp
    from gplately.grids.passive_margins import _checked_contouring_options

    for options in (
        {"area_threshold_square_kms": float("nan")},
        {"max_distance_of_subduction_from_active_margin_kms": float("inf")},
    ):
        with pytest.raises(ValueError, match="must be a finite number, not (nan|inf)"):
            _checked_contouring_options(options)
    with pytest.raises(ValueError, match="pre_pangea_time must be a finite number"):
        continent_contouring_buffer_and_gap_ramp(pre_pangea_time=float("nan"))
    with pytest.raises(ValueError, match="must not be negative, not -1.0"):
        _checked_contouring_options(
            {"max_distance_of_subduction_from_active_margin_kms": -1.0}
        )


def test_gcont_gives_the_librarys_advice_as_its_flag(tmp_path, muller_2019_model):
    from gplately.commands import continent_contours as continent_contours_cmd

    parser = _build_subparser(continent_contours_cmd.add_parser)
    args = parser.parse_args(
        [
            "gcont",
            str(tmp_path),
            "--rotations",
            *muller_2019_model.get_rotation_model(),
            "--continents-to-contour",
            *muller_2019_model.get_layer("ContinentalPolygons"),
            "-s",
            "1",
            "--time-step",
            "0.5",
        ]
    )
    with pytest.raises(ValueError, match="pass --decimal-places-in-time 1 ") as error:
        args.func(args)
    assert "decimal_places_in_time=" not in str(error.value)


# -- The commands' age grids --------------------------------------------------------


class _PlateModelWithAgeGrids:
    """A plate model whose age grids are named for times as `age_grid_format`."""

    def __init__(self, age_grid_format="https://example.org/AgeGrid-{:.0f}.nc"):
        self.model = {"TimeDepRasters": {"AgeGrids": age_grid_format}}
        self.requested = []

    def _resolve_raster_name(self, raster_name, reference_frame, generated_from):
        return raster_name

    def get_age_grid(self, time):
        self.requested.append(time)
        return self.model["TimeDepRasters"]["AgeGrids"].format(time).rsplit("/", 1)[-1]

    def get_rotation_model(self):
        return ["rotations.rot"]

    def get_layer(self, name, return_none_if_not_exist=False):
        return None if name == "StaticPolygons" else [f"{name.lower()}.gpml"]

    def get_big_time(self):
        return 250


def _resolve_age_grids(monkeypatch, argv, plate_model=None):
    monkeypatch.setattr(common_args_cmd, "_plate_model", lambda args: plate_model)
    parser = _build_subparser(distance_grids_cmd.add_parser)
    args = parser.parse_args(["generate-distance-grids", "outdir", *argv])
    return common_args_cmd._resolve_age_grid_filenames_and_times(args)[0]


def test_an_age_grid_template_takes_the_place_of_the_models_age_grids(monkeypatch):
    """With both, the template was ignored without a word (and a model with no age grids of
    its own could not be combined with local ones at all)."""
    plate_model = _PlateModelWithAgeGrids()
    age_grids = _resolve_age_grids(
        monkeypatch,
        ["-m", "a-model", "--age-grid-template", "mine/age_{time}Ma.nc", "-s", "2"],
        plate_model,
    )
    assert age_grids == [
        ("mine/age_0Ma.nc", 0.0),
        ("mine/age_1Ma.nc", 1.0),
        ("mine/age_2Ma.nc", 2.0),
    ]
    assert plate_model.requested == []
    # Without one, the model's.
    assert _resolve_age_grids(
        monkeypatch, ["-m", "a-model", "-s", "1"], plate_model
    ) == [
        ("AgeGrid-0.nc", 0.0),
        ("AgeGrid-1.nc", 1.0),
    ]


@pytest.mark.parametrize(
    "template, names",
    [
        # A whole time is given as an integer: these were "age_5.0Ma.nc", and a crash.
        ("age_{time}Ma.nc", ["age_5Ma.nc", "age_10Ma.nc"]),
        ("age_{time:d}Ma.nc", ["age_5Ma.nc", "age_10Ma.nc"]),
        ("age_{time:03d}Ma.nc", ["age_005Ma.nc", "age_010Ma.nc"]),
        # As before.
        ("age_{time:.0f}Ma.nc", ["age_5Ma.nc", "age_10Ma.nc"]),
        ("age_{time:.1f}Ma.nc", ["age_5.0Ma.nc", "age_10.0Ma.nc"]),
        ("age_{{{time}}}Ma.nc", ["age_{5}Ma.nc", "age_{10}Ma.nc"]),
    ],
)
def test_an_age_grid_template_is_given_whole_times_as_integers(
    monkeypatch, template, names
):
    age_grids = _resolve_age_grids(
        monkeypatch,
        ["--age-grid-template", template, "-e", "5", "-s", "10", "--time-step", "5"],
    )
    assert age_grids == [(names[0], 5.0), (names[1], 10.0)]


def test_an_age_grid_template_that_cannot_name_the_times_is_refused(monkeypatch):
    fractional = ["-s", "1", "--time-step", "0.5", "--time-increment", "0.5"]
    assert _resolve_age_grids(
        monkeypatch, ["--age-grid-template", "age_{time:.1f}.nc", *fractional]
    ) == [("age_0.0.nc", 0.0), ("age_0.5.nc", 0.5), ("age_1.0.nc", 1.0)]
    assert [
        name
        for name, _ in _resolve_age_grids(
            monkeypatch, ["--age-grid-template", "age_{time}.nc", *fractional]
        )
    ] == ["age_0.nc", "age_0.5.nc", "age_1.nc"]
    for template, message in (
        ("age_{time:d}.nc", "cannot name the age grid for 0.5 Ma"),
        # 0 and 0.5 Ma would both be "age_0.nc".
        (
            "age_{time:.0f}.nc",
            "names the same age grid \\(age_0.nc\\) for 0 Ma and 0.5",
        ),
        ("age.nc", "names the same age grid"),
        ("age_{t}.nc", "must have '{time}'"),
        ("age_{}.nc", "must have '{time}'"),
    ):
        with pytest.raises(Exception, match=message):
            _resolve_age_grids(
                monkeypatch, ["--age-grid-template", template, *fractional]
            )
    # One time needs no time in the name.
    assert _resolve_age_grids(
        monkeypatch, ["--age-grid-template", "age.nc", "-s", "0"]
    ) == [("age.nc", 0.0)]


def test_times_a_models_age_grids_cannot_be_named_for_are_refused(monkeypatch):
    """Most models name their age grids to no decimal places: 0.5 Ma was given the grid for
    0 Ma, and 1.5 Ma the one for 2 Ma."""
    fractional = ["-m", "a-model", "-s", "2", "--time-step", "0.5"]
    plate_model = _PlateModelWithAgeGrids()
    with pytest.raises(
        Exception,
        match="a-model has no age grid for 0.5 Ma: .*'AgeGrid-{:.0f}.nc'.* 0 Ma would",
    ):
        _resolve_age_grids(monkeypatch, fractional, plate_model)
    assert plate_model.requested == []
    # A model whose names have the decimal places does.
    plate_model = _PlateModelWithAgeGrids("https://example.org/AgeGrid-{:.1f}.nc")
    assert [
        name for name, _ in _resolve_age_grids(monkeypatch, fractional, plate_model)
    ] == [f"AgeGrid-{time:.1f}.nc" for time in (0.0, 0.5, 1.0, 1.5, 2.0)]
    with pytest.raises(Exception, match="has no age grid for 0.25 Ma"):
        _resolve_age_grids(
            monkeypatch,
            ["-m", "a-model", "-s", "1", "--time-step", "0.25"],
            plate_model,
        )

    # If how it names them cannot be told, times that are not whole are refused.
    class PlateModel:
        def get_age_grid(self, time):
            return f"AgeGrid-{time:.0f}.nc"

    with pytest.raises(Exception, match="cannot tell whether its age grids are named"):
        _resolve_age_grids(monkeypatch, fractional, PlateModel())

    # A model with no age grids says so itself, rather than that their names cannot be told.
    class PlateModelWithoutAgeGrids(_PlateModelWithAgeGrids):
        def __init__(self):
            self.model = {}

        def get_age_grid(self, time):
            raise Exception("No time-dependent rasters found in this model")

    with pytest.raises(Exception, match="^No time-dependent rasters found"):
        _resolve_age_grids(monkeypatch, fractional, PlateModelWithoutAgeGrids())

    # Whole times are as before, whatever the model.
    assert _resolve_age_grids(
        monkeypatch, ["-m", "a-model", "-s", "1"], PlateModel()
    ) == [
        ("AgeGrid-0.nc", 0.0),
        ("AgeGrid-1.nc", 1.0),
    ]


def _run_pb(monkeypatch, argv, plate_model=None):
    """What 'paleobathymetry' passes generate_paleobathymetry_grids() for `argv`."""
    monkeypatch.setattr(common_args_cmd, "_plate_model", lambda args: plate_model)
    passed = {}
    monkeypatch.setattr(
        paleobathymetry_cmd,
        "generate_paleobathymetry_grids",
        lambda **kwargs: passed.update(kwargs),
    )
    parser = _build_subparser(paleobathymetry_cmd.add_parser)
    paleobathymetry_cmd._run_paleobathymetry(
        parser.parse_args(["paleobathymetry", "outdir", *argv])
    )
    return passed


def test_pb_takes_step_5s_present_day_age_grid_from_the_template(monkeypatch, tmp_path):
    """With a template, --present-day-age-grid was required (and with -m/--model too, the
    model's was used, though the other age grids were not its own)."""
    template = str(tmp_path / "age_{time}Ma.nc")
    local_files = [
        "--age-grid-template",
        template,
        "--static-polygons",
        "static_polygons.gpml",
        "--pybacktrack",
        "-e",
        "5",
        "-s",
        "6",
    ]
    files = ["--rotations", "rotations.rot", "--topologies", "topologies.gpml"]
    plate_model = _PlateModelWithAgeGrids()

    # It has to be there.
    with pytest.raises(Exception, match="age_0Ma.nc\\) does not\\s+exist"):
        _run_pb(monkeypatch, local_files + files)
    (tmp_path / "age_0Ma.nc").write_text("")
    for argv, model in (
        (local_files + files, None),
        (local_files + ["-m", "x"], plate_model),
    ):
        passed = _run_pb(monkeypatch, argv, model)
        assert passed["present_day_age_grid_filename"] == str(tmp_path / "age_0Ma.nc")
        assert [name for name, _ in passed["age_grid_filenames_and_times"]] == [
            str(tmp_path / "age_5Ma.nc"),
            str(tmp_path / "age_6Ma.nc"),
        ]
    assert plate_model.requested == []
    # --present-day-age-grid still has the last word.
    passed = _run_pb(
        monkeypatch, local_files + files + ["--present-day-age-grid", "now.nc"]
    )
    assert passed["present_day_age_grid_filename"] == "now.nc"
    # And without a template, the model's.
    passed = _run_pb(
        monkeypatch,
        ["-m", "x", "--pybacktrack", "--static-polygons", "static_polygons.gpml"],
        plate_model,
    )
    assert passed["present_day_age_grid_filename"] == "AgeGrid-0.nc"


def test_pb_says_what_step_5_needs_of_a_model_without_static_polygons(monkeypatch):
    """The model's own error for a missing layer came first."""

    class PlateModel(_PlateModelWithAgeGrids):
        def get_layer(self, name, return_none_if_not_exist=False):
            if name == "StaticPolygons" and not return_none_if_not_exist:
                raise LookupError("LayerNotFoundInModel")
            return super().get_layer(name)

    with pytest.raises(Exception, match="--pybacktrack requires --static-polygons"):
        _run_pb(monkeypatch, ["-m", "x", "--pybacktrack"], PlateModel())


def test_pb_names_the_routing_flag_it_refuses_as_it_was_given(monkeypatch, tmp_path):
    for flag in ("--no-route-around-continents", "--route-around-continents"):
        with pytest.raises(Exception, match=f"^{flag} is for computing Step 2"):
            _run_pb(monkeypatch, ["--distance-grids-dir", str(tmp_path), flag])


def test_the_fallback_to_straight_lines_says_where_coastlines_could_come_from(
    gplately_caplog,
):
    """It said the model has no Coastlines layer when there was no model."""
    parser = _build_subparser(distance_grids_cmd.add_parser)
    args = parser.parse_args(["generate-distance-grids", "outdir"])
    assert distance_grids_cmd._resolve_distance_grid_kwargs(args, None) == {}
    assert "no -m/--model to take a Coastlines layer from" in gplately_caplog.text
    gplately_caplog.clear()
    assert _distance_grid_kwargs([], {}) == {}
    assert "-m/--model's plate model has no Coastlines layer" in gplately_caplog.text


# =============================================================================
# What simple_paleobathymetry's config.yml offers
# =============================================================================


def test_the_default_proximity_features_are_the_passive_margins_shipped():
    """The passive margins GPlately ships, which no plate model provides: the public constant
    names them, and Step 2 measures to them by default."""
    from importlib.resources import files

    from gplately.grids import distance_grids as distance_grids_module

    data = files("gplately").joinpath("data")
    path = data.joinpath("Global_EarthByte_GPlates_PresentDay_COBs.gpmlz")
    assert gplately.PRESENT_DAY_PASSIVE_MARGINS_FILENAME == str(path)
    assert os.path.isabs(gplately.PRESENT_DAY_PASSIVE_MARGINS_FILENAME)
    assert (
        distance_grids_module.PRESENT_DAY_PASSIVE_MARGINS_FILENAME
        is gplately.PRESENT_DAY_PASSIVE_MARGINS_FILENAME
    )
    assert data.joinpath("Global_EarthByte_GPlates_PresentDay_COBs.README.md").is_file()
    features = list(pygplates.FeatureCollection(str(path)))
    assert len(features) == 695
    assert {str(feature.get_feature_type()) for feature in features} == {
        "gpml:PassiveContinentalBoundary"
    }
    # Lines, not polygons.
    _check_proximity_features(features)


def test_distance_grids_measure_to_the_shipped_passive_margins_by_default(
    monkeypatch, synthetic_age_grid_filename, gplately_muller_reconstruction_files
):
    from gplately.grids import distance_grids as distance_grids_module

    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    checked = []

    class Stop(Exception):
        pass

    def record(features, feature_types=None):
        checked.append(len(features))
        raise Stop

    monkeypatch.setattr(distance_grids_module, "_check_proximity_features", record)
    with pytest.raises(Stop):
        generate_passive_margin_distance_grids(
            rotation_model,
            topological_features=topology_features,
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
        )
    assert checked == [695]


def test_step_2_finds_the_oldest_time_its_topologies_resolve(
    gplately_muller_reconstruction_files,
):
    """Muller et al. (2019)'s topologies stop at about 250 Ma."""
    from gplately.grids.distance_grids import _oldest_time_topologies_resolve

    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    topologies = list(topology_features)
    oldest = _oldest_time_topologies_resolve(
        topologies, rotation_model, 200.0, 400.0, 1.0
    )
    model = pygplates.TopologicalModel(topologies, rotation_model)
    assert model.topological_snapshot(oldest).get_resolved_topologies()
    assert not model.topological_snapshot(oldest + 1).get_resolved_topologies()
    assert 245 <= oldest < 260
    # Topologies at every step: no limit.
    assert (
        _oldest_time_topologies_resolve(topologies, rotation_model, 0.0, 100.0, 5.0)
        is None
    )
    # None even at the first step: nothing could be reconstructed.
    with pytest.raises(ValueError, match="No topologies resolve at 300 Ma"):
        _oldest_time_topologies_resolve(topologies, rotation_model, 300.0, 400.0, 1.0)


@pytest.mark.parametrize("given, applied", [(None, 5.0), (3.0, 3.0), (50.0, 5.0)])
def test_step_2_reconstructs_no_further_back_than_its_topologies(
    monkeypatch,
    gplately_caplog,
    synthetic_age_grid_filename,
    gplately_muller_reconstruction_files,
    given,
    applied,
):
    """Past them the points would stop moving, and every step would add to their means."""
    from gplately.grids import distance_grids as distance_grids_module

    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    monkeypatch.setattr(
        distance_grids_module,
        "_oldest_time_topologies_resolve",
        lambda *args: 5.0,
    )
    applied_times = []

    class Stop(Exception):
        pass

    def record(setup, *args, **kwargs):
        applied_times.append(setup["max_reconstruction_time"])
        raise Stop

    monkeypatch.setattr(distance_grids_module, "_choose_distance_tasks", record)
    with pytest.raises(Stop):
        generate_passive_margin_distance_grids(
            rotation_model,
            topological_features=topology_features,
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
            max_reconstruction_time=given,
        )
    assert applied_times == [applied]
    # Said, when it limits the reconstruction.
    assert ("no further back than 5 Ma" in gplately_caplog.text) == (applied == 5.0)


def test_cli_reconstructs_no_further_back_than_the_plate_models_oldest_time():
    """As the original does with a downloaded plate model."""

    class PlateModel:
        def get_big_time(self):
            return 250

    args = argparse.Namespace(max_reconstruction_time=None, topology_filenames=[])
    assert distance_grids_cmd._max_reconstruction_time(args, PlateModel()) == 250.0
    assert distance_grids_cmd._max_reconstruction_time(args, None) is None
    # Not with topologies of one's own, which the model's oldest time says nothing about.
    args.topology_filenames = ["deep_time_topologies.gpml"]
    assert distance_grids_cmd._max_reconstruction_time(args, PlateModel()) is None
    args.max_reconstruction_time = 100.0
    assert distance_grids_cmd._max_reconstruction_time(args, PlateModel()) == 100.0


@pytest.mark.parametrize(
    "add_parser, command",
    [
        (distance_grids_cmd.add_parser, "generate-distance-grids"),
        (paleobathymetry_cmd.add_parser, "paleobathymetry"),
    ],
)
def test_cli_restricts_proximity_features_to_feature_types(add_parser, command):
    parser = _build_subparser(add_parser)
    assert parser.parse_args([command, "out"]).proximity_feature_types is None
    args = parser.parse_args(
        [command, "out", "--proximity-feature-types", "gpml:PassiveContinentalBoundary"]
    )
    assert args.proximity_feature_types == ["gpml:PassiveContinentalBoundary"]


def test_generate_paleobathymetry_grids_passes_on_proximity_feature_types(
    monkeypatch, synthetic_age_grid_filename
):
    from gplately.grids import paleobathymetry as paleobathymetry_module

    passed = {}

    def record(rotation_model, **kwargs):
        passed.update(kwargs)
        return [], (grid for grid in ())

    monkeypatch.setattr(paleobathymetry_module, "_distance_grids", record)
    generate_paleobathymetry_grids(
        rotation_model="rotations.rot",
        topological_features="topologies.gpml",
        age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
        proximity_feature_types=["gpml:PassiveContinentalBoundary"],
    )
    assert passed["proximity_feature_types"] == ["gpml:PassiveContinentalBoundary"]
    # The library's default.
    assert passed["proximity_features"] is None


def test_step_2_grids_from_an_earlier_run_give_the_same_paleobathymetry(
    monkeypatch, synthetic_age_grid_filename, tmp_path
):
    from gplately.grids import paleobathymetry as paleobathymetry_module
    from gplately.grids._grids import write_netcdf_grid

    times = [0.0, 1.0]
    pairs = [(synthetic_age_grid_filename, time) for time in times]
    # At 10 degrees.
    distance_grids = _flat_distance_grids(times)

    def computed(rotation_model, *, age_grid_filenames_and_times, **kwargs):
        def grids():
            for filename, time in age_grid_filenames_and_times:
                lon, lat, grid = distance_grids[time]
                yield filename, time, lon, lat, grid, None

        return [], grids()

    monkeypatch.setattr(paleobathymetry_module, "_distance_grids", computed)
    expected = generate_paleobathymetry_grids(
        rotation_model="rotations.rot",
        topological_features="topologies.gpml",
        age_grid_filenames_and_times=pairs,
        grid_spacing=10.0,
    )
    monkeypatch.undo()

    distance_paths = {}
    for time, (lon, lat, grid) in distance_grids.items():
        distance_paths[time] = str(tmp_path / f"distance_{time}.nc")
        write_netcdf_grid(distance_paths[time], grid)
    for given in (distance_grids, distance_paths):
        # Neither rotations nor topologies, without Step 2 or 5.
        reused = generate_paleobathymetry_grids(
            rotation_model=None,
            age_grid_filenames_and_times=pairs,
            grid_spacing=10.0,
            distance_grids=given,
        )
        assert sorted(reused) == times
        for time in times:
            np.testing.assert_allclose(reused[time][2], expected[time][2])

    # A time with none is skipped, as Step 2 skips an age grid with no ocean points.
    assert sorted(
        generate_paleobathymetry_grids(
            rotation_model=None,
            age_grid_filenames_and_times=pairs,
            grid_spacing=10.0,
            distance_grids={0.0: distance_grids[0.0]},
        )
    ) == [0.0]
    # At another spacing they would not line up.
    with pytest.raises(ValueError, match="at 10 degrees, not grid_spacing"):
        generate_paleobathymetry_grids(
            rotation_model=None,
            age_grid_filenames_and_times=pairs,
            grid_spacing=5.0,
            distance_grids=distance_grids,
        )


def test_step_2_arguments_go_with_computing_step_2(synthetic_age_grid_filename):
    pairs = [(synthetic_age_grid_filename, 0.0)]
    with pytest.raises(ValueError, match="topological_features is for computing"):
        generate_paleobathymetry_grids(
            rotation_model=None,
            topological_features="topologies.gpml",
            age_grid_filenames_and_times=pairs,
            distance_grids=_flat_distance_grids([0.0]),
        )
    with pytest.raises(ValueError, match="max_reconstruction_time is for computing"):
        generate_paleobathymetry_grids(
            rotation_model=None,
            age_grid_filenames_and_times=pairs,
            max_reconstruction_time=100.0,
            distance_grids=_flat_distance_grids([0.0]),
        )
    # No contouring options is none.
    assert generate_paleobathymetry_grids(
        rotation_model=None,
        age_grid_filenames_and_times=pairs,
        grid_spacing=10.0,
        contouring_kwargs={},
        distance_grids=_flat_distance_grids([0.0]),
    ).keys() == {0.0}
    # Named as the parameter is.
    with pytest.raises(
        ValueError, match="^continent_polygon_features is for computing"
    ):
        generate_paleobathymetry_grids(
            rotation_model=None,
            age_grid_filenames_and_times=pairs,
            continent_polygon_features="continents.gpml",
            distance_grids=_flat_distance_grids([0.0]),
        )
    with pytest.raises(TypeError, match="topological_features is needed"):
        generate_paleobathymetry_grids(
            rotation_model="rotations.rot", age_grid_filenames_and_times=pairs
        )
    # A spacing Step 2 would refuse, refused before the grids are read.
    with pytest.raises(ValueError, match="grid_spacing must divide 180 degrees"):
        generate_paleobathymetry_grids(
            rotation_model=None,
            age_grid_filenames_and_times=pairs,
            grid_spacing=0.7,
            distance_grids={0.0: "does-not-exist.nc"},
        )
    # None of the age grids' times: an error, not a run that does nothing.
    with pytest.raises(ValueError, match="distance_grids has none of the age grids"):
        generate_paleobathymetry_grids(
            rotation_model=None,
            age_grid_filenames_and_times=pairs,
            grid_spacing=10.0,
            distance_grids={"0": "distance_0.nc"},
        )


def test_pb_reuses_distance_grids_from_an_earlier_run(monkeypatch, tmp_path):
    times = [0.0, 1.0]
    monkeypatch.setattr(
        paleobathymetry_cmd,
        "_resolve_age_grid_filenames_and_times",
        lambda args: ([("unused.nc", time) for time in times], None),
    )
    passed = {}
    monkeypatch.setattr(
        paleobathymetry_cmd,
        "generate_paleobathymetry_grids",
        lambda **kwargs: passed.update(kwargs),
    )
    for time in times:
        (tmp_path / distance_grid_filename(0.1, time, 1)).write_text("")
    parser = _build_subparser(paleobathymetry_cmd.add_parser)

    paleobathymetry_cmd._run_paleobathymetry(
        parser.parse_args(
            [
                "paleobathymetry",
                str(tmp_path / "out"),
                "--distance-grids-dir",
                str(tmp_path),
            ]
        )
    )
    assert sorted(passed["distance_grids"]) == times
    assert "topological_features" not in passed
    assert "proximity_features" not in passed

    # Step 5 still needs the rotations.
    with pytest.raises(Exception, match="--pybacktrack needs rotation files"):
        paleobathymetry_cmd._run_paleobathymetry(
            parser.parse_args(
                [
                    "paleobathymetry",
                    str(tmp_path / "out"),
                    "--distance-grids-dir",
                    str(tmp_path),
                    "--pybacktrack",
                ]
            )
        )

    # Step 2's own options are refused with it.
    with pytest.raises(Exception, match="--topologies is for computing Step 2"):
        paleobathymetry_cmd._run_paleobathymetry(
            parser.parse_args(
                [
                    "paleobathymetry",
                    str(tmp_path / "out"),
                    "--distance-grids-dir",
                    str(tmp_path),
                    "--topologies",
                    "topologies.gpml",
                ]
            )
        )
    # Contouring's too, before anything is fetched, and saying so (not that they need
    # --contour-continents, which is refused here too).
    monkeypatch.setattr(
        paleobathymetry_cmd,
        "_resolve_age_grid_filenames_and_times",
        lambda args: pytest.fail("fetched"),
    )
    with pytest.raises(
        Exception, match="^--buffer-and-gap-ramp is for computing Step 2"
    ):
        paleobathymetry_cmd._run_paleobathymetry(
            parser.parse_args(
                [
                    "paleobathymetry",
                    str(tmp_path / "out"),
                    "--distance-grids-dir",
                    str(tmp_path),
                    "--buffer-and-gap-ramp",
                ]
            )
        )


def test_age_grids_past_the_oldest_time_reconstructed_are_skipped(
    monkeypatch, synthetic_age_grid_filename, gplately_muller_reconstruction_files
):
    """Rather than written as grids of NaN, so that Step 5 is refused up front."""
    from gplately.grids import distance_grids as distance_grids_module

    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    monkeypatch.setattr(
        distance_grids_module, "_oldest_time_topologies_resolve", lambda *args: 5.0
    )
    skipped, grids = distance_grids_module._distance_grids(
        rotation_model,
        topological_features=topology_features,
        age_grid_filenames_and_times=[
            (synthetic_age_grid_filename, 0.0),
            (synthetic_age_grid_filename, 10.0),
        ],
    )
    grids.close()
    assert skipped == [synthetic_age_grid_filename]


def test_the_default_proximity_features_are_said_not_to_reach_deep_time(
    monkeypatch,
    gplately_caplog,
    synthetic_age_grid_filename,
    gplately_muller_reconstruction_files,
):
    from gplately.grids import distance_grids as distance_grids_module

    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    monkeypatch.setattr(
        distance_grids_module, "_oldest_time_topologies_resolve", lambda *args: None
    )
    for time, warned in ((0.0, False), (260.0, True)):
        gplately_caplog.clear()
        _, grids = distance_grids_module._distance_grids(
            rotation_model,
            topological_features=topology_features,
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, time)],
        )
        grids.close()
        assert ("do not capture passive margins" in gplately_caplog.text) == warned


def test_a_few_points_older_than_the_default_proximity_features_are_only_noted(
    monkeypatch, gplately_caplog, tmp_path, gplately_muller_reconstruction_files
):
    """Most models have a patch of crust older than the default passive margins capture
    (Zahirovic et al., 2022: a fraction of a percent of the ocean). The warning is for an age
    grid with more than 1% of its points that old -- judged grid by grid, so one old age grid
    among many young ones still warns; less is noted at INFO, with the share; and nothing is
    said when no point that is computed formed that early."""
    from gplately.grids import distance_grids as distance_grids_module
    from gplately.grids._grids import write_netcdf_grid

    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    monkeypatch.setattr(
        distance_grids_module, "_oldest_time_topologies_resolve", lambda *args: None
    )
    # One of the 703 nodes of a 10 degree grid formed at 300 Ma, the rest at 10 Ma.
    age = np.full((19, 37), 10.0)
    age[9, 18] = 300.0
    patch_filename = str(tmp_path / "patch.nc")
    write_netcdf_grid(patch_filename, age, extent=(-180, 180, -90, 90))
    young_filename = str(tmp_path / "young.nc")
    write_netcdf_grid(
        young_filename, np.full((19, 37), 10.0), extent=(-180, 180, -90, 90)
    )

    def messages(age_grid_filenames_and_times, **kwargs):
        gplately_caplog.clear()
        _, grids = distance_grids_module._distance_grids(
            rotation_model,
            topological_features=topology_features,
            age_grid_filenames_and_times=age_grid_filenames_and_times,
            grid_spacing=10.0,
            internal_grid_spacing=None,
            **kwargs,
        )
        grids.close()
        return [
            (record.levelname, record.getMessage())
            for record in gplately_caplog.records
            if "formed before about 250 Ma" in record.getMessage()
        ]

    # A patch: 1 point in 703, 0.142%.
    [(level, message)] = messages([(patch_filename, 0.0)])
    assert level == "INFO" and message.startswith("Step 2: 0.142% of the ocean points")
    # An age grid that is all older crust, even among 101 young ones.
    [(level, message)] = messages(
        [(young_filename, float(time)) for time in range(101)]
        + [(young_filename, 250.0)]
    )
    assert level == "WARNING"
    assert "in 1 of the 102 age grids (250 Ma)" in message
    assert "as many as 100%, at 250 Ma" in message
    # Nothing to say when the old age grid is skipped, past the oldest time reconstructed.
    assert (
        messages(
            [(young_filename, 0.0), (young_filename, 400.0)],
            max_reconstruction_time=300.0,
        )
        == []
    )


def test_cli_says_the_default_proximity_features_do_not_suit_some_models(
    gplately_caplog,
):
    class PlateModel:
        def get_rotation_model(self):
            return ["rotations.rot"]

        def get_layer(self, name, return_none_if_not_exist=False):
            return [f"{name.lower()}.gpml"]

    for model_name, warned in (("alfonso2024", True), ("muller2019", False)):
        gplately_caplog.clear()
        args = argparse.Namespace(
            model_name=model_name,
            rotation_filenames=None,
            topology_filenames=None,
            proximity_filenames=[],
        )
        distance_grids_cmd._resolve_rotation_topology_proximity_files(
            args, PlateModel()
        )
        assert ("do not suit" in gplately_caplog.text) == warned


# =============================================================================
# Contouring continents as part of Step 2 (#496)
# =============================================================================


class _Extent:
    """A stand-in for Step 2's extent, reconstructing over `time_range`."""

    def __init__(self, time_range, skipped=()):
        self._time_range = time_range
        self.skipped = list(skipped)

    def time_range(self):
        return self._time_range


@pytest.mark.parametrize(
    "time_increment, time_range, times",
    [
        # Every time step, back past the oldest age grid to the oldest time reconstructed.
        (1, (0.0, 3.5), [0.0, 1.0, 2.0, 3.0]),
        (5, (10.0, 25.0), [10.0, 15.0, 20.0, 25.0]),
        (1, (5.0, 5.0), [5.0]),
        # A fractional increment's multiples, as Step 2 steps through them.
        (0.1, (0.3, 0.6), [0.3, 0.4, 0.5, 0.6]),
    ],
)
def test_continents_are_contoured_at_each_step_2_time_step(
    time_increment, time_range, times
):
    from gplately.grids.distance_grids import _contour_times

    assert _contour_times(_Extent(time_range), time_increment) == pytest.approx(times)


@pytest.fixture
def fake_step_2_contouring(monkeypatch):
    """Step 2 with contouring, an extent and its tasks faked: records what contouring is
    given (``contoured``) and the setup Step 2's tasks would get (``setups``), and sets how
    far back the extent goes (``oldest``, None for no ocean points) and the times contouring
    finds passive margins at (``margin_times``, None for all of them)."""
    from gplately.grids import passive_margins as passive_margins_module
    from gplately.grids import distance_grids as distance_grids_module

    fake = argparse.Namespace(contoured={}, setups=[], oldest=23.0, margin_times=None)

    def patch_contouring(function):
        monkeypatch.setattr(
            passive_margins_module, "_generate_passive_margins", function
        )

    fake.patch_contouring = patch_contouring

    def contour(rotation_model, **kwargs):
        fake.contoured.clear()
        fake.contoured.update(kwargs)

        # A feature at each time, valid for its time step, as contouring's are.
        def at_each_time(times):
            features = []
            for time in times:
                feature = pygplates.Feature()
                feature.set_valid_time(
                    time + 0.5 * kwargs["time_step"] - 1e-4,
                    time - 0.5 * kwargs["time_step"],
                )
                features.append(feature)
            return features

        return {
            "passive_margin_features": at_each_time(
                kwargs["times"] if fake.margin_times is None else fake.margin_times
            ),
            "continent_contour_features": at_each_time(kwargs["times"]),
            "subduction_zone_features": [],
            "continent_masks": {},
        }

    def extent(rotation_model, topological_features, age_grid_filenames_and_times, *_):
        return distance_grids_module._Step2Extent(
            [],
            (
                [(filename, time, 1) for filename, time in age_grid_filenames_and_times]
                if fake.oldest is not None
                else []
            ),
            fake.oldest,
            None,
        )

    def choose_tasks(setup, *_):
        fake.setups.append(dict(setup))
        return argparse.Namespace(num_workers=1), []

    patch_contouring(contour)
    monkeypatch.setattr(distance_grids_module, "_step_2_extent_of", extent)
    monkeypatch.setattr(distance_grids_module, "_choose_distance_tasks", choose_tasks)
    return fake


def test_contoured_passive_margins_and_continents_feed_step_2(
    fake_step_2_contouring,
    gplately_caplog,
    tmp_path,
    synthetic_age_grid_filename,
    gplately_muller_reconstruction_files,
):
    from gplately.grids import distance_grids as distance_grids_module

    fake = fake_step_2_contouring
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    common = dict(
        topological_features=topology_features,
        age_grid_filenames_and_times=[
            (synthetic_age_grid_filename, time) for time in (0.0, 10.0)
        ],
        # (Loaded by Step 2, then contoured by the fake.)
        continent_polygon_features=[pygplates.Feature()],
        contouring_kwargs={"point_spacing_degrees": 1.0},
        output_directory=str(tmp_path),
        anchor_plate_id=701,
    )
    assert generate_passive_margin_distance_grids(rotation_model, **common) == {}
    # At every time step, back to the oldest time reconstructed (past the oldest age grid),
    # each contour standing for its own time step.
    assert fake.contoured["times"] == [float(time) for time in range(24)]
    assert fake.contoured["time_step"] == 1
    assert fake.contoured["contouring_options"] == {"point_spacing_degrees": 1.0}
    assert fake.contoured["anchor_plate_id"] == 701
    assert fake.contoured["output_directory"] == os.path.join(
        str(tmp_path), "ContinentContours"
    )
    # Step 2 has no use for the continent masks, at hundreds of time steps in deep time.
    assert fake.contoured["continent_masks"] is False
    # Step 2 measures to the contoured passive margins, around the contoured continents
    # and the plate boundaries: each time step to its own.
    [setup] = fake.setups
    for features in (
        setup["proximity_features"],
        setup["continent_obstacle_features"],
    ):
        assert sorted(features) == list(range(24))
        assert all(len(at_time) == 1 for at_time in features.values())
    assert setup["plate_boundary_obstacle_feature_types"] and all(
        isinstance(feature_type, pygplates.FeatureType)
        for feature_type in setup["plate_boundary_obstacle_feature_types"]
    )

    # Or in straight lines.
    fake.setups.clear()
    generate_passive_margin_distance_grids(
        rotation_model, contours_as_obstacles=False, **common
    )
    [setup] = fake.setups
    assert sorted(setup["proximity_features"]) == list(range(24))
    assert setup["continent_obstacle_features"] is None

    # Contouring waits until the first grid is asked for: after the checks, and after the
    # age grids Step 2 skips are known (so a caller can stop first, as Step 5 does).
    fake.contoured.clear()
    _, distance_grids = distance_grids_module._distance_grids(rotation_model, **common)
    assert not fake.contoured
    assert list(distance_grids) == []
    assert fake.contoured

    # At a fractional increment, its multiples.
    fake.oldest = 2.0
    generate_passive_margin_distance_grids(
        rotation_model,
        **{
            **common,
            "age_grid_filenames_and_times": [
                (synthetic_age_grid_filename, time) for time in (0.0, 1.5)
            ],
        },
        time_increment=0.5,
    )
    assert fake.contoured["times"] == [0.0, 0.5, 1.0, 1.5, 2.0]

    # Time steps with no passive margins are warned of, and summarised when many.
    fake.oldest = 23.0
    fake.margin_times = [0.0, 1.0]
    with gplately_caplog.at_level("WARNING", logger="gplately"):
        generate_passive_margin_distance_grids(rotation_model, **common)
    assert (
        "no passive margins at 22 of its 24 time steps (2, 3, 4, ..., 21, 22, 23 Ma)"
        in gplately_caplog.text
    )
    # With advice in the command line's terms too.
    assert "--max-distance-active-margin-km" in gplately_caplog.text
    fake.margin_times = None

    # Contouring that finds no passive margins says so.
    fake.patch_contouring(
        lambda rotation_model, **kwargs: {
            "passive_margin_features": [],
            "continent_contour_features": [],
        },
    )
    with pytest.raises(
        ValueError,
        match=r"any of its 24 time step\(s\) \(0, 1, 2, ..., 21, 22, 23 Ma\)",
    ):
        generate_passive_margin_distance_grids(rotation_model, **common)

    # With no ocean points in any age grid there is nothing to contour, or to measure.
    def fail(*args, **kwargs):
        raise AssertionError("called")

    fake.patch_contouring(fail)
    fake.oldest = None
    assert generate_passive_margin_distance_grids(rotation_model, **common) == {}


def test_each_time_step_reconstructs_only_its_own_contoured_features():
    """Not every time step's, most of them not valid at its time."""
    from gplately.grids.distance_grids import (
        _by_time_index,
        _features_at,
        _resolve_proximity_geometries,
    )

    def at(time, time_step, latitude):
        feature = pygplates.Feature()
        feature.set_geometry(pygplates.PointOnSphere(latitude, 0.0))
        feature.set_valid_time(time + 0.5 * time_step - 1e-4, time - 0.5 * time_step)
        return feature

    features = [
        at(time, 0.5, latitude) for time, latitude in ((0.0, 10.0), (0.5, 20.0))
    ]
    by_time_index = _by_time_index(features, 0.5)
    assert sorted(by_time_index) == [0, 1]
    setup = {
        "proximity_features": by_time_index,
        "rotation_model": pygplates.RotationModel(pygplates.FeatureCollection()),
        "time_increment": 0.5,
    }
    [geometry] = _resolve_proximity_geometries(setup, 0.5)
    assert geometry.to_lat_lon() == pytest.approx((20.0, 0.0))
    # None at a time step with none; and features not by time step are all of them.
    assert _features_at(by_time_index, 1.0, 0.5) == []
    assert _features_at(features, 1.0, 0.5) is features
    # Even at an increment as fine as the valid times' epsilon.
    fine = [at(time, 1e-4, 0.0) for time in (0.0, 1e-4, 2e-4)]
    assert sorted(_by_time_index(fine, 1e-4)) == [0, 1, 2]


def test_a_missing_continents_file_is_reported_before_the_age_grids_are_read(
    monkeypatch,
    tmp_path,
    synthetic_age_grid_filename,
    gplately_muller_reconstruction_files,
):
    """As a missing proximity-features file is, and before any output folder is made."""
    from gplately.grids import distance_grids as distance_grids_module

    def fail(*args, **kwargs):
        raise AssertionError("the age grids were read")

    monkeypatch.setattr(distance_grids_module, "_step_2_extent_of", fail)
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    with pytest.raises(pygplates.OpenFileForReadingError):
        generate_paleobathymetry_grids(
            rotation_model,
            topological_features=topology_features,
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
            continent_polygon_features=str(tmp_path / "no-such-continents.gpml"),
            output_directory=str(tmp_path / "out"),
        )
    assert not (tmp_path / "out").exists()


def test_times_in_messages_are_told_apart():
    from gplately.grids.distance_grids import _times_text

    assert _times_text([1234.0, 1234.125, 1234.25]) == "1234, 1234.125, 1234.25"
    assert _times_text([3 * 0.1]) == "0.3"
    assert _times_text([float(time) for time in range(10)]) == "0, 1, 2, ..., 7, 8, 9"


def test_generate_paleobathymetry_grids_passes_contouring_to_step_2(
    monkeypatch, tmp_path, synthetic_age_grid_filename
):
    from gplately.grids import paleobathymetry as paleobathymetry_module

    passed = {}

    def fake_distance_grids(rotation_model, **kwargs):
        passed.clear()
        passed.update(kwargs)
        return [], (grid for grid in ())

    monkeypatch.setattr(paleobathymetry_module, "_distance_grids", fake_distance_grids)
    generate_paleobathymetry_grids(
        rotation_model="rotations.rot",
        topological_features="topologies.gpml",
        age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
        continent_polygon_features="continents.gpml",
        contouring_kwargs={"point_spacing_degrees": 1.0},
        contours_as_obstacles=False,
        output_directory=str(tmp_path),
    )
    assert passed["continent_polygon_features"] == "continents.gpml"
    assert passed["contouring_kwargs"] == {"point_spacing_degrees": 1.0}
    assert passed["contours_as_obstacles"] is False
    # Beside the Distances folder, not in it.
    assert passed["contour_output_directory"] == os.path.join(
        str(tmp_path), "ContinentContours"
    )
    assert passed["output_directory"] == os.path.join(str(tmp_path), "Distances")
    # Step 2's own default.
    assert "plate_boundary_obstacle_feature_types" not in passed


@pytest.mark.parametrize(
    "function",
    ["generate_paleobathymetry_grids", "generate_passive_margin_distance_grids"],
)
@pytest.mark.parametrize(
    "extra, error, message",
    [
        ({"proximity_features": "cobs.gpml"}, ValueError, "cannot be given with"),
        (
            {"continent_obstacle_features": "coast.gpml"},
            ValueError,
            "cannot be given with",
        ),
        (
            {"proximity_feature_types": ["gpml:PassiveContinentalBoundary"]},
            ValueError,
            "cannot be given with",
        ),
        # Step 2 sets the rest of generate_passive_margins()'s parameters.
        (
            {"contouring_kwargs": {"times": [0.0]}},
            TypeError,
            "times is not a contouring option",
        ),
    ],
)
def test_contouring_replaces_step_2s_proximity_features_and_obstacles(
    synthetic_age_grid_filename, function, extra, error, message
):
    function = {
        "generate_paleobathymetry_grids": generate_paleobathymetry_grids,
        "generate_passive_margin_distance_grids": generate_passive_margin_distance_grids,
    }[function]
    with pytest.raises(error, match=message):
        function(
            rotation_model="rotations.rot",
            topological_features="topologies.gpml",
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
            continent_polygon_features="continents.gpml",
            **extra,
        )
    with pytest.raises(
        ValueError, match="contouring_kwargs needs continent_polygon_features"
    ):
        function(
            rotation_model="rotations.rot",
            topological_features="topologies.gpml",
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
            contouring_kwargs={"point_spacing_degrees": 1.0},
        )


@pytest.mark.parametrize(
    "contouring_kwargs, error, message",
    [
        # Not a generate_passive_margins() option (the CLI's spelling).
        ({"area_threshold_km2": 1e5}, TypeError, "not "),
        ({"point_spacing_degrees": -1.0}, ValueError, "positive"),
    ],
)
def test_contouring_options_are_checked_before_any_work(
    monkeypatch, synthetic_age_grid_filename, contouring_kwargs, error, message
):
    from gplately.grids import distance_grids as distance_grids_module

    def fail(*args, **kwargs):
        raise AssertionError("work started")

    monkeypatch.setattr(distance_grids_module, "_step_2_extent_of", fail)
    with pytest.raises(error, match=message):
        generate_paleobathymetry_grids(
            rotation_model="rotations.rot",
            topological_features="topologies.gpml",
            age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
            continent_polygon_features="continents.gpml",
            contouring_kwargs=contouring_kwargs,
        )


def test_contouring_switches_without_contouring_change_nothing(
    fake_step_2_contouring,
    synthetic_age_grid_filename,
    gplately_muller_reconstruction_files,
):
    """As plate_boundary_obstacle_feature_types does nothing without obstacles."""
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    generate_passive_margin_distance_grids(
        rotation_model,
        topological_features=topology_features,
        age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
        contours_as_obstacles=False,
        # An empty dict is no options.
        contouring_kwargs={},
    )
    assert not fake_step_2_contouring.contoured
    [setup] = fake_step_2_contouring.setups
    assert setup["continent_obstacle_features"] is None
    # (The default proximity features, the bundled COBs.)
    assert setup["proximity_features"]


def test_generate_paleobathymetry_grids_contours_continents_end_to_end(
    tmp_path,
    synthetic_age_grid_filename,
    gplately_muller_reconstruction_files,
    gplately_muller_static_geometries,
):
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, continental_polygons, _ = gplately_muller_static_geometries
    result = generate_paleobathymetry_grids(
        rotation_model,
        topological_features=topology_features,
        # Ages to 45 Ma.
        age_grid_filenames_and_times=[(synthetic_age_grid_filename, 0.0)],
        grid_spacing=10.0,
        internal_grid_spacing=None,
        time_increment=5,
        continent_polygon_features=continental_polygons,
        contouring_kwargs={"point_spacing_degrees": 2.0},
        output_directory=str(tmp_path),
        nprocs=1,
    )
    assert np.isfinite(result[0.0][2]).any()
    contours = tmp_path / "ContinentContours"
    for name in (
        "passive_margin_features.gpmlz",
        "continent_contour_features.gpmlz",
        "subduction_zone_features.gpmlz",
    ):
        assert (contours / name).is_file()
    # Not the continent masks, which Step 2 has no use for.
    assert not list(contours.glob("continent_mask_*.nc"))
    # Back to the oldest point's formation (45 Ma), at Step 2's increment.
    assert {
        round(0.5 * sum(feature.get_valid_time()))
        for feature in pygplates.FeatureCollection(
            str(contours / "continent_contour_features.gpmlz")
        )
    } == set(range(0, 50, 5))


def test_contoured_features_reconstruct_in_place_with_any_anchor_plate(
    gplately_muller_reconstruction_files, gplately_muller_static_geometries
):
    """They were plate 0, which stays put only when the anchor plate is 0 too."""
    rotation_model, topology_features, _ = gplately_muller_reconstruction_files
    _, continental_polygons, _ = gplately_muller_static_geometries
    result = generate_passive_margins(
        rotation_model=rotation_model,
        continent_polygon_features=continental_polygons,
        topological_features=topology_features,
        times=[100.0],
        point_spacing_degrees=2.0,
        anchor_plate_id=701,
        nprocs=1,
    )
    [feature, *_] = result["continent_contour_features"]
    assert feature.get_reconstruction_plate_id() == 701
    point = feature.get_geometry().get_points()[0]
    for anchor in (701, 0):
        reconstructed = []
        pygplates.reconstruct(
            [feature],
            pygplates.RotationModel(rotation_model, default_anchor_plate_id=anchor),
            reconstructed,
            100.0,
        )
        expected = (
            point
            if anchor == 701
            else rotation_model.get_rotation(100.0, 701, anchor_plate_id=0) * point
        )
        assert pygplates.GeometryOnSphere.distance(
            reconstructed[0].get_reconstructed_geometry().get_points()[0], expected
        ) == pytest.approx(0.0, abs=1e-9)


def test_pb_contours_continents(monkeypatch, tmp_path):
    class PlateModel:
        def get_rotation_model(self):
            return ["rotations.rot"]

        def get_layer(self, name, return_none_if_not_exist=False):
            return [f"{name.lower()}.gpml"]

        def get_avail_layers(self):
            return ["Rotations", "Topologies", "ContinentalPolygons", "Cratons"]

        def get_big_time(self):
            return 250

    monkeypatch.setattr(
        paleobathymetry_cmd,
        "_resolve_age_grid_filenames_and_times",
        lambda args: ([("age_0.nc", 0.0)], PlateModel()),
    )
    passed = {}
    monkeypatch.setattr(
        paleobathymetry_cmd,
        "generate_paleobathymetry_grids",
        lambda **kwargs: passed.update(kwargs),
    )
    parser = _build_subparser(paleobathymetry_cmd.add_parser)

    def run(*options):
        passed.clear()
        paleobathymetry_cmd._run_paleobathymetry(
            parser.parse_args(["paleobathymetry", str(tmp_path / "out"), *options])
        )

    run(
        "--contour-continents",
        "--contour-point-spacing",
        "1",
        "--buffer-and-gap-ramp",
    )
    assert passed["continent_polygon_features"] == [
        "continentalpolygons.gpml",
        "cratons.gpml",
    ]
    assert passed["contouring_kwargs"]["point_spacing_degrees"] == 1.0
    assert (
        passed["contouring_kwargs"]["buffer_and_gap_distance_kms"].pre_pangea_time
        == 300.0
    )
    # Only the options given: the library's defaults otherwise.
    assert "area_threshold_square_kms" not in passed["contouring_kwargs"]
    assert passed["contours_as_obstacles"] is True
    assert passed["proximity_features"] is None
    assert passed["max_reconstruction_time"] == 250.0

    run("--contour-continents", "--no-route-around-continents")
    assert passed["contours_as_obstacles"] is False

    # Giving the continents to contour is asking for contouring.
    run("--continents-to-contour", "mine.gpml")
    assert passed["continent_polygon_features"] == ["mine.gpml"]
    assert passed["contouring_kwargs"] == {}

    # The options need contouring, and their values are checked, before anything is
    # fetched; and the contoured margins replace the proximity features.
    def fail(args):
        raise AssertionError("fetched")

    with monkeypatch.context() as patch:
        patch.setattr(
            paleobathymetry_cmd, "_resolve_age_grid_filenames_and_times", fail
        )
        with pytest.raises(
            Exception,
            match="--buffer-and-gap-ramp needs --contour-continents "
            r"\(or --continents-to-contour\)",
        ):
            run("--buffer-and-gap-ramp")
        with pytest.raises(
            ValueError, match="--contour-point-spacing must be positive"
        ):
            run("--contour-continents", "--contour-point-spacing", "-1")
        # (A name that ends another's, translated whole.)
        with pytest.raises(
            ValueError, match="^--exclusion-area-threshold-km2 must not be negative"
        ):
            run("--contour-continents", "--exclusion-area-threshold-km2", "-1")
        with pytest.raises(ValueError, match="--ramp-pre-pangea-time"):
            run(
                "--contour-continents",
                "--buffer-and-gap-ramp",
                "--ramp-pre-pangea-time",
                "100",
            )
        with pytest.raises(Exception, match="--proximity-features cannot be given"):
            run("--contour-continents", "--proximity-features", "cobs.gpml")


def test_gdg_contours_continents(monkeypatch, tmp_path):
    class PlateModel:
        def get_rotation_model(self):
            return ["rotations.rot"]

        def get_layer(self, name, return_none_if_not_exist=False):
            return [f"{name.lower()}.gpml"]

        def get_avail_layers(self):
            return ["Rotations", "Topologies", "ContinentalPolygons", "Coastlines"]

        def get_big_time(self):
            return 250

    monkeypatch.setattr(
        distance_grids_cmd,
        "_resolve_age_grid_filenames_and_times",
        lambda args: ([("age_0.nc", 0.0)], PlateModel()),
    )
    passed = {}
    monkeypatch.setattr(
        distance_grids_cmd,
        "generate_passive_margin_distance_grids",
        lambda **kwargs: passed.update(kwargs),
    )
    parser = _build_subparser(distance_grids_cmd.add_parser)

    def run(*options):
        passed.clear()
        distance_grids_cmd._run_generate_distance_grids(
            parser.parse_args(["gdg", str(tmp_path / "out"), *options])
        )

    run("--contour-continents", "--area-threshold-km2", "1000")
    assert passed["continent_polygon_features"] == ["continentalpolygons.gpml"]
    assert passed["contouring_kwargs"] == {"area_threshold_square_kms": 1000.0}
    assert passed["contours_as_obstacles"] is True
    # Not the plate model's coastlines: the contoured continents are the obstacles.
    assert "continent_obstacle_features" not in passed
    assert passed["proximity_features"] is None

    run("--continents-to-contour", "mine.gpml", "--no-route-around-continents")
    assert passed["continent_polygon_features"] == ["mine.gpml"]
    assert passed["contours_as_obstacles"] is False

    # Without contouring, as before.
    run()
    assert "continent_polygon_features" not in passed
    assert passed["continent_obstacle_features"] == ["coastlines.gpml"]
    with pytest.raises(
        Exception, match="--area-threshold-km2 needs --contour-continents"
    ):
        run("--area-threshold-km2", "1000")
    with pytest.raises(Exception, match="--continent-obstacles cannot be given"):
        run("--contour-continents", "--continent-obstacles", "coast.gpml")

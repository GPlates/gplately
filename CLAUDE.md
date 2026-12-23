# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project overview

GPlately is an object-oriented Python interface to pyGPlates for plate tectonic reconstruction (points, lines, polygons, and rasters through deep geologic time, plate velocities, subduction/spreading rates, and paleomap plotting).

`pygplates` is a required native dependency, declared in `pyproject.toml` as `pygplates>=1.1.0`. PyPI ships wheels for CPython 3.9–3.15, so a plain `pip install` works on those versions. conda-forge builds pyGPlates 1.1 for Python 3.11 and up, and GPlately's conda recipe needs 3.12 or later (`conda/conda_build_config.yaml` says why). Dev/test environments are conda/micromamba-based (see `tests-dir/test-env.yml`, `conda/`, `docker/`).

## Commands

Install in editable mode (env must already have pygplates, e.g. via conda-forge):
```
pip install -e .
pip install -e ".[dev]"   # adds black, isort, bumpver, pip-tools, pytest
```

Run the standard automated suite (what CI runs, matches `pytest.ini`'s `testpaths`):
```
python -m pytest -vv tests-dir/pytestcases
```

Run a single test file or test:
```
python -m pytest tests-dir/pytestcases/test_2_points.py
python -m pytest tests-dir/pytestcases/test_2_points.py::test_name
```

Run the full test suite, including slow/network-heavy cases gated behind `GPLATELY_TEST_LEVEL` (see `os.getenv("GPLATELY_TEST_LEVEL", 0)` checks in `tests-dir/pytestcases/test_4_rasters.py`):
```
GPLATELY_TEST_LEVEL=100 python -m pytest -vv tests-dir/pytestcases
```

Other test entry points (see `tests-dir/readme.md`):
```
./tests-dir/test-cli.sh                       # CLI smoke tests
./tests-dir/unittest/run_all.sh               # human-verified scripts, not run in CI
./tests-dir/unittest/test-seafloor-gridding.sh
./scripts/run_all_notebooks.sh                # executes example notebooks
```

Build docs:
```
./scripts/build-sphinx-doc.sh
```

CLI entry point (`gplately = "gplately.__main__:main"`), exposes many subcommands (`list_models`, `combine`, `feature_filter`, `reset-feature-type`, `seafloor_grids`, `regrid`, `rotate-grid`, `generate-distance-grids`, `generate-sediment-grids`, `paleobathymetry`, `generate-passive-margins`, `generate-continent-contours`, `fix-crossovers`, `remove-rotations`, `cleanup-topologies`, `convert-xy-to-gplates`, `diagnose-rotations`, `resolve-topologies`, `rotation-tools`, `separate-ridge-transform-segments`, `subduction-convergence`, `ridge-spreading-rate`, `gpmdb`, `get-cli-config-example`). Subcommand names use hyphens, not underscores (issue #450); most also have a short alias (e.g. `rft` for `reset-feature-type` - run `gplately <subcommand> -h` to see it), and the old underscore-separated names still work as backward-compatible aliases.
```
gplately <subcommand> --help
```

## CI behaviour to know about

`.github/workflows/build_and_test.yml` first diffs the PR/push against its base and only runs the (matrixed, multi-OS/multi-Python) test job if the change touches `gplately/**`. Changes confined to notebooks, docs, or `tests-dir/` won't trigger the full matrix — keep this in mind when reasoning about whether CI will exercise a change.

## Architecture

Everything lives under `gplately/`. `gplately/__init__.py` is the public API surface — check it to see what's actually exported vs. internal.

**Core user-facing classes**, one per top-level module:
- `PlateReconstruction` (`reconstruction.py`) — wraps a rotation model + topology/static-polygon features; the central object most other classes take as a constructor argument.
- `Points` (`points.py`) — reconstructs point data through time using a `PlateReconstruction`.
- `Raster` (`raster.py`) — reconstructs gridded/raster data through time.
- `PlotTopologies` (`plot/plot_topologies.py`) — builds geopandas GeoDataFrames of reconstructed geometries for a given reconstruction time.
- `DataServer` (`data_server.py`) — legacy data-fetching interface; newer code should prefer `plate_model_manager`'s `PlateModelManager`/`PresentDayRasterManager`, which `gplately` re-exports directly.
- `TopologySeafloorGrid` / `IsochronSeafloorGrid` (`grids/`) — seafloor age/spreading-rate gridding through time. `SeafloorGrid` is a deprecated alias of `TopologySeafloorGrid`.
- `auxiliary.py` — `get_plate_reconstruction()` / `get_gplot()` convenience factories that wire the above together from a model name.

**Plotting** (`plot/`): `PlotEngine` (`plot_engine.py`) is an abstract base class with two backends, `CartopyPlotEngine` and `PygmtPlotEngine`; `PlotTopologies` is injected with one of these to render. Add new plotting backends by subclassing `PlotEngine`.

**Gridding** (`grids/`): `topology_seafloor_grid.py` holds `TopologySeafloorGrid` (and the deprecated `SeafloorGrid` alias), `isochron_seafloor_grid.py` holds `IsochronSeafloorGrid`; `_grids.py` holds the shared netCDF grid I/O and sampling helpers used across the grid classes, and `_utils.py` the time and filename helpers the paleobathymetry modules share (decimal places of time in filenames, time steps). The paleobathymetry workflow, ported from EarthByte's simple_paleobathymetry, a simplified version of its paleobathymetry-workflow (tracking issue #448, follow-ups #457), also lives here as functions rather than classes: `paleobathymetry.py` (the `generate_paleobathymetry_grids()` driver for Steps 1-5), `distance_grids.py` (Step 2's distance-to-passive-margin grids, ported from predicting-sediment-thickness's `ocean_basin_proximity.py`: one pass back through time shared by a batch of age grids, batches run in parallel through joblib/loky and sized to a memory limit), `sediment_thickness.py` (Step 3's sediment-thickness grids), `continent_contouring.py` (continents contoured through time on several processes within a memory limit, with the contouring engine in `ptt/continent_contours.py`; and `continent_contouring_buffer_and_gap_ramp()`), `passive_margins.py` (the passive margins of those contours, which Step 2 can contour for and measure to) and `pybacktrack_paleobathymetry.py` (Step 5, which needs the optional `pybacktrack` package, called on chunks of times sized to a memory limit). The formulas Steps 1, 3 and 4 apply cell by cell are in `lib/paleobathymetry.py`.

**Low-level reconstruction math** (`lib/`): `reconstruct.py` (point/velocity reconstruction functions used by `Points`), plus `rotation.py`, `icosahedron.py`, `isopolate.py`, `polyline.py`, `quaternions.py`, `shortest_path.py` (Step 2's routing around continents) — geometric/numerical primitives, not typically touched directly by end users. The exception is `paleobathymetry.py` (the paleobathymetry formulas: age to depth, sediment thickness, the isostatic correction), whose functions and constants are public API, re-exported from `gplately`.

**PTT — PlateTectonicTools** (`ptt/`): a vendored/ported toolkit (topology resolution, subduction convergence, ridge spreading rate, rotation-file diagnostics, crossover fixing, etc.). Most modules are both importable from Python and wired up as a `gplately` CLI subcommand in `__main__.py`; the `subduction-convergence` subcommand is the exception (see `commands/` below).

**CLI subcommands** (`commands/`): implementations for `gplately`-CLI-only subcommands (`feature_filter_cmd.py`, `list_models.py`, `regrid.py`, `reset_feature_type.py`, `rotate_grid.py`, `seafloor_grids.py`, `subduction_convergence.py`, `ridge_spreading_rate.py`, and the paleobathymetry commands `paleobathymetry.py`, `distance_grids.py`, `sediment_grids.py`, `passive_margins.py` and `continent_contours.py`, with `_common_args.py` for what they share) that aren't part of `ptt/`. `subduction_convergence.py` reuses the PTT module's arguments and output writers, but calculates with `PlateReconstruction.tessellate_subduction_zones()` (`--use-ptt` selects the old PTT calculation). `_plate_model_args.py` adds `--model`/`--model-repo` (rotation and topology files from a plate model name, instead of `-r`/`-m`) to `subduction-convergence`, `ridge-spreading-rate` and `resolve-topologies`. `_contouring_args.py` has the continent-contouring options (defaults read from the library's signatures) shared by `generate-continent-contours`, `generate-passive-margins`, and by `generate-distance-grids` and `paleobathymetry`, which contour as part of Step 2 with `--contour-continents` or `--continents-to-contour`. `ridge_spreading_rate.py` is the mid-ocean ridge equivalent, using `PlateReconstruction.tessellate_mid_ocean_ridges()` (PTT's `ridge_spreading_rate.py` has no CLI of its own). Each module exposes an `add_parser(subparser)` used by `__main__.py`.

**Backward compatibility** (`deprecated/`): `gplately/__init__.py` registers these modules into `sys.modules` under old import paths (`gplately.mapping`, `gplately.pygplates`, `gplately.download`, `gplately.data`, `gplately.parallel`, `gplately.oceans`, `gplately.grids.oceans`) so pre-refactor import paths keep working. Registering in `sys.modules` makes `import x.y` work but not attribute access (`gplately.oceans`), which the package's module-level `__getattr__` provides; a deprecated class alias such as `SeafloorGrid` is also served from a `__getattr__` that warns. When renaming/moving public functionality that has been in a release, add a shim here rather than breaking old imports; names no release has contained can simply change.

**Shared utilities** (`utils/`): `check_pmm.py` enforces the `plate-model-manager` version required by the installed `gplately` (via `REQUIRED_PMM_VERSION`, checked at import time in `__init__.py`); `log_utils.py` sets up logging on import (`gplately.log`, `gplately-pytest.log`, `ptt.log` files); `feature_filter.py` / `feature_transformer.py` back the `feature_filter` CLI command; `io_utils.py` has `load_feature_collection`; `compute_resources.py` reports the CPUs (loky's count) and memory (psutil, capped by Linux cgroup or SLURM limits) this process may use, for sizing parallel work, and `worker_processes()` gives a loky process pool of its own (no main guard needed, stopped when the work ends; not joblib's shared, reusable one).

## Testing layout

`tests-dir/` (named to avoid clashing with Python packaging conventions, not `tests/`):
- `pytestcases/` — the formal, CI-run suite. Files are numbered by feature area (`test_0_imports.py`, `test_1_reconstructions.py`, `test_2_points.py`, `test_3_plottopologies.py`, `test_4_rasters.py`, `test_5_seafloorgrid.py`, `test_6_geometry.py`, `test_7_models.py`, `test_8_feature_filter.py`, `test_9_cli.py`, `test_10_tools.py`, `test_12_paleobathymetry.py`). Shared fixtures (reconstruction/points/raster/seafloorgrid objects built from the Müller et al. 2019 model) live in `pytestcases/conftest.py`.
- `unittest/` — scripts needing human/visual verification; explicitly excluded from `pytest.ini`'s default run and not part of CI.
- `debug_utils/` — ad hoc developer scripts for reproducing bugs/perf tuning; not a formal test suite.
- `data/` — test data files.

Tests pull real plate models/rasters at run time via `plate_model_manager` (`PlateModelManager`, `PresentDayRasterManager`) rather than committed fixtures — expect network access and caching directories (`data-cache/`, `plate-model-repo/`) to appear when running tests locally.

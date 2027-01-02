## GPlately 2.1.0 Release Notes (TBD)

> This file is a living document and work in progress. The checklist below tracks what needs
> to be done before the 2.1.0 release can be announced. Items marked ✅ are complete.

---

### Pre-release Checklist

#### Code / Feature Work

- [x] Raster reconstruction performance tuning ([#419](https://github.com/GPlates/gplately/pull/419))
- [x] Add shallow copy function to `PlateReconstruction` class ([#419](https://github.com/GPlates/gplately/pull/419)) — replaced by `copy.copy()` support, which needs no file reading ([#366](https://github.com/GPlates/gplately/issues/366))
- [x] New function to create a `Raster` object from scattered points ([#419](https://github.com/GPlates/gplately/pull/419))
- [x] Enhance `Raster.copy()` function ([#419](https://github.com/GPlates/gplately/pull/419))
- [x] Enhance how `fill_value` is handled in `Raster` ([#419](https://github.com/GPlates/gplately/pull/419))
- [x] Improve seed point reconstruction in seafloor gridding ([#413](https://github.com/GPlates/gplately/pull/413))
- [ ] ~~Deform continental polygons in seafloor gridding ([#414](https://github.com/GPlates/gplately/pull/414)) — milestone: release 2.1 (still open/draft; depends on #413)~~ Not in this release.
- [ ] Paleobathymetry workflow, ported from EarthByte's paleobathymetry workflows and their dependencies ([#448](https://github.com/GPlates/gplately/issues/448)) — the port is [#449](https://github.com/GPlates/gplately/pull/449), with follow-up work in [#457](https://github.com/GPlates/gplately/issues/457)
- [x] Support regional raster reconstruction ([#417](https://github.com/GPlates/gplately/issues/417))
- [x] Create a new `plot` sub-folder and reorganise plotting code ([#409](https://github.com/GPlates/gplately/issues/409)) — decision needed; backward compatibility via re-exports required
- [x] Fix `PlateModel.__getstate__` `KeyError: 'executor'` during pickling ([#386](https://github.com/GPlates/gplately/issues/386)) — simple `pop(…, None)` fix in `plate_model_manager`; decide whether to fix upstream or work around in gplately
- [x] Fix runtime error for incomplete pickle support ([#366](https://github.com/GPlates/gplately/issues/366))
- [x] Document return-tuple order of `Points.reconstruct(time, return_array=True)` ([#398](https://github.com/GPlates/gplately/issues/398))
- [x] Clarify `get_layer` vs `get_raster` for time-dependent rasters ([#397](https://github.com/GPlates/gplately/issues/397))
- [x] Update example notebooks in `Notebooks/Examples` ([#420](https://github.com/GPlates/gplately/issues/420) / [#421](https://github.com/GPlates/gplately/pull/421))
- [ ] ~~Fix misspellings across the codebase ([#394](https://github.com/GPlates/gplately/issues/394))~~
- [ ] ~~Add CONTRIBUTING and CODE_OF_CONDUCT files ([#395](https://github.com/GPlates/gplately/issues/395)) — optional for this release~~

#### Documentation

- [ ] Write/update the 2.1.0 release notes in this file (new features, bug fixes, breaking changes, performance improvements)
- [ ] Create the 2.1.0 documentation folder in the `gh-pages` branch
- [ ] Check the online documentation for errors or broken links
- [ ] Update the plate models list documentation if any new models have been added
- [ ] Check the [PyPI page](https://pypi.org/project/gplately/) — especially images and links

#### Testing & Validation

- [ ] Run `pytest` against all test cases
- [ ] Make sure all Jupyter notebooks run without errors
- [ ] Make sure all examples run without errors
- [ ] Check pip installation on Windows, macOS and Ubuntu
- [ ] Check conda installation on Windows, macOS and Ubuntu
- [ ] Check all `gplately` CLI commands work as expected
- [ ] Make sure the Docker images work correctly

#### Release Mechanics

- [ ] Verify the version number is correct (tag / `pyproject.toml` / `__init__.py`)
- [ ] Update `docker/build-docker-image-version.txt` to `v2.1.0`
- [ ] Tag the release commit as `v2.1.0`

---

### Breaking Changes

Code written for GPlately 2.0 may need these changes:

* `Raster` is imported from `gplately`: `gplately.grids.Raster` is an error that says so. `gplately.grids.RegularGridInterpolator` is gone.
* Some arguments of `Raster` have to be named: in `Raster.reconstruct()`, all after `time` (`raster.reconstruct(50, fill_value=np.nan)`); in `Raster.query()`, `region_of_interest`; in `Raster.interpolate()`, `return_indices`; in `Raster.resize()`, `return_array`; and in `Raster()`, `x_dimension_name`, `y_dimension_name` and `data_variable_name`.

And these give something else, without an error:

* The seafloor age and spreading rate grids of `TopologySeafloorGrid` (`SeafloorGrid` in 2.0) differ, since seed points are now deactivated in another way (see *New Features* below).
* A regional `Raster` has another shape and extent once it is reconstructed, those of the region that its cells move to. So have its data with `return_array=True` (there is a warning), and its longitudes and latitudes change with `inplace=True`: use the `lons` and `lats` of the `Raster` that is returned. The same goes for `Raster.rotate_reference_frames()`.
* Setting `Raster.time` reconstructs the raster, where it only changed the time.
* The `data` of a `Raster` of a file is an array with NaN where values are missing, and not a masked array. So integers are floating-point if the file has a missing value for them. Integers that are all 0 or 1 stay integers, rather than become booleans.
* A `Raster` of a masked array has NaN where that is masked. The mask was ignored.
* `Raster(filename, resample=...)` and `resize=...` interpolate linearly, as for arrays, rather than take the nearest value.
* `Raster.resample()` keeps to the spacing it is given, so the last row and column can be past the data, and NaN. `strict_spacing=False` changes the spacing to fit, as 2.0 did.
* `sample_grid()` and `Raster.interpolate()` give NaN outside a regional grid, which was repeated over the globe (and so floating-point values for a grid of integers, if any point is outside).
* `Raster.reconstruct()`, `rasterise()` and `reconstruct_grid()` give other values along some plate boundaries, and in holes in polygons (see "Bug Fixes").

### New Features (draft — to be expanded)

* Raster reconstruction performance improvements.
* `Raster.reconstruct()` works on any raster: global or regional ([#417](https://github.com/GPlates/gplately/issues/417)), gridline- or pixel-registered, on longitudes of -180 to 180 or 0 to 360, and with its rows in either order. A reconstructed regional raster covers the region its cells move to, at its own spacing, and is in one piece if that crosses the dateline (longitudes of 170 to 200, say). `Raster.rotate_reference_frames()` does the same, instead of filling the original region with the nearest values.
* `write_netcdf_grid()` can be given the longitude of each column and the latitude of each row (`lons` and `lats`), which need not be evenly spaced. `Raster` samples and saves unevenly spaced rasters at their own coordinates.
* New `Raster.from_points()` constructor (create a raster from scattered data points).
* Enhanced `Raster.copy()` and `fill_value` handling.
* Seafloor gridding has two classes, each with a `generate()` method: `TopologySeafloorGrid` (by reconstructing seed points with topologies) and the new `IsochronSeafloorGrid` (by interpolating between isochrons). `TopologySeafloorGrid` is the former `SeafloorGrid`, which remains as a deprecated alias (also importable from `gplately.oceans`).
* Improved seafloor seed-point reconstruction algorithm — naturally deactivates seed points at convergent boundaries without empirical velocity/distance thresholds ([#413](https://github.com/GPlates/gplately/pull/413)).
  * There is now one reconstruction method, so these are deprecated: the `subduction_collision_parameters` argument of `TopologySeafloorGrid` (ignored), and `TopologySeafloorGrid.reconstruct_by_topological_model()` (now an alias of `reconstruct_by_topologies()`).
  * A seed point that falls outside all topologies (a gap in the plate model) is now deactivated, rather than kept where it is; a warning is logged when a time step loses more than a few such points, since a large gap is usually an error in the plate model.
  * `gplately.lib.reconstruct_by_topologies.reconstruct_points_by_topologies()` (internal and undocumented) now takes a `PlateReconstruction` in place of a rotation model and topology features, and no longer takes `point_plate_ids` or `detect_collisions`. The original algorithm, with its thresholds, remains as `gplately.ptt.utils.reconstruct_by_topologies.reconstruct_points()`.
* ~~*(pending)* Continental polygon deformation support in seafloor gridding ([#414](https://github.com/GPlates/gplately/pull/414)).~~ Not in this release.
* Paleobathymetry from seafloor age grids ([#449](https://github.com/GPlates/gplately/pull/449)): the method of EarthByte's [paleobathymetry-workflow](https://github.com/EarthByte/paleobathymetry-workflow), ported from its simplified version, [simple_paleobathymetry](https://github.com/EarthByte/simple_paleobathymetry). `generate_paleobathymetry_grids()` (CLI: `gplately paleobathymetry`) runs it end to end, and its parts are also available on their own: age to basement depth, distance-to-passive-margin and sediment-thickness grids (`generate-distance-grids`, `generate-sediment-grids`), dynamically contoured passive margins (`generate-passive-margins`), and, with pyBacktrack installed, merging with its paleobathymetry of the crust that exists today, which adds submerged continental crust.
* The paleobathymetry workflow offers the options of the workflows it was ported from: GPlately ships its present-day passive-margin continent-ocean-boundary line segments (Müller et al. 2016) as the default distance-to-margin target; Step 2 reconstructs ocean points no further back than the plate model's topologies (or, with `-m/--model`, its oldest time); proximity features can be restricted by feature type (`--proximity-feature-types`); and a run can reuse an earlier run's distance grids (`generate_paleobathymetry_grids(distance_grids=...)`, `gplately pb --distance-grids-dir`), the slowest step. For deep time, it can contour the continents as part of the run and measure to the passive margins found at each of Step 2's time steps (the `continent_polygon_features` of `generate_paleobathymetry_grids()` and `generate_passive_margin_distance_grids()`, and `--contour-continents` or `--continents-to-contour` of `gplately pb` and `gplately gdg`, [#496](https://github.com/GPlates/gplately/issues/496)). `generate_continent_contours()` (`gplately generate-continent-contours`, `gcont`) contours continents through time on their own, without topologies.
* Continent contouring is documented, as `gplately.ContinentContouring` and `gplately.ContouredContinent` (from `gplately.ptt.continent_contours`), and gives continents as polygons as well as contours. `generate_passive_margins()`'s thresholds can vary with time, as in EarthByte's `create_passive_margins.py`, including a deep-time buffer/gap ramp (`continent_contouring_buffer_and_gap_ramp()`, `gplately gpm --buffer-and-gap-ramp`), and it also returns the subduction zones that make margins active ([#462](https://github.com/GPlates/gplately/issues/462)).

### Bug Fixes (draft — to be expanded)

* *(pending)* Fix `PlateModel.__getstate__` `KeyError: 'executor'` during multiprocessing pickling ([#386](https://github.com/GPlates/gplately/issues/386)).
* Fix incomplete pickle support runtime error ([#366](https://github.com/GPlates/gplately/issues/366)): fixed by pyGPlates 1.1, which GPlately now requires, so GPlately's workaround is removed. Pickling a `PlateReconstruction`, `PlotTopologies` or `ReconstructContinents` now keeps its feature collections (including features added or removed since it was created) rather than re-reading them from their files, which is also faster with pyGPlates 1.1; and copying a `PlateReconstruction` (eg, when a `Raster` is copied or clipped) no longer re-reads its files.
* Grids are sampled at the right place whatever their extent and registration ([#505](https://github.com/GPlates/gplately/pull/505)): `sample_grid()` and `Raster.interpolate()` wrap in longitude only for a grid that spans the globe, never across a pole, and give NaN outside a regional grid (which was repeated over the globe). A grid reaches a pole if there is less than a cell between it and its last row, as with Gaussian latitudes. Integer grids sampled outside their extent give floating-point values, with NaN there, and interpolated integers are rounded to the nearest (they were cut off, often one too low).
* `read_netcdf_grid()` returns NaN, rather than the file's fill value, under the mask of a floating-point grid ([#505](https://github.com/GPlates/gplately/pull/505)). With `realign=True` (longitudes of 0 to 360 put on -180 to 180), a pixel-registered grid is no longer moved by a column (it becomes -179.5 to 179.5, say), and a regional grid across the dateline (100 to 200) keeps its longitudes rather than being split in two. Resampling a pixel-registered global grid as it is read gives another, rather than one with a gap at the dateline.
* Missing values are kept when a grid is written with `significant_digits`, by `write_netcdf_grid()` or `Raster.save_to_netcdf4()`: NaN was written as zero, which made the continents of an age grid 0 Ma. That includes the masked grids that `SeafloorGrid` wrote in GPlately 2.0: their missing values can still be told from real zeros (they are -0.0), so `Raster` and `read_netcdf_grid()` give them as NaN. (But not in a grid that was multiplied by -1 before it was written, or if arithmetic made the NaN: there they are still zeros, unless all of the real data is above zero or below it.)
* `read_netcdf_grid()` keeps values near a file's missing value. It took all those within 10% of it as missing: with a missing value of -9999, ocean depths of more than about 9000 m.
* `read_netcdf_grid()` and `Raster` read a file that has a row for each longitude, rather than for each latitude, the right way round. A `Raster` of a file that does not exist, or cannot be read, says so.
* `gplately regrid` writes a grid with its own longitudes and latitudes. It labelled every grid as -180 to 180 and -90 to 90, which stretched regional and pixel-registered grids over the globe and turned grids stored north first upside down. The `-j` option works, `-d` leaves integers as they are, and an output directory is made if it does not exist. A region stored as the two ends of 0 to 360, one whose longitudes wrap (310 to 355, then 0 to 50), and a grid that is not evenly spaced can be resampled.
* `Raster.resample()`, `Raster.interp()` and `Raster.query()` give points outside a regional raster of integers no value (NaN, in floating-point data) rather than 0.
* Polygons with holes are no longer taken to include them, in `rasterise()`, `Raster` and plots: a node in a hole was on the plate of the polygon around it.
* The plate that each node of a raster is on was looked up as much as half a cell from the node, by `Raster.reconstruct()`, `Raster.clip_by_polygons()`, `rasterise()` and `reconstruct_grid()`. So some nodes along plate boundaries change, and so can the continent masks of `TopologySeafloorGrid`.
* `Raster.plot()` and `PlotTopologies.plot_grid()` draw each node where it is, rather than up to half a cell away, and as much as 19 degrees away in rasters that are not evenly spaced (with latitudes of equal areas, say). With Cartopy, `PlotTopologies.plot_grid()` no longer draws a raster stored north first upside down, and both draw a global one on 0 to 360 as they do one on -180 to 180: at its own resolution on a `PlateCarree()` map, unless its cells stick out of the map by more than half a degree. With PyGMT it no longer stretches a region across the dateline over the globe, or misplaces a global raster (by half a turn on a map of 0 to 360, or by a column or less on others).
* `Raster`'s coordinates have to be in order, also when they are set, and `lons` and `lats` given together. A region stored as the two ends of 0 to 360 (0 to 50 and 310 to 359, say) is put in one piece (-50 to 50), rather than taken to go all the way round, so use its `data` and `lons` together. A `Raster` of booleans is `False` where a reconstruction has no value.
* Setting `Raster.time` reconstructs the raster: it only changed the time. Reconstructing in place with another anchor plate no longer changes that of the `PlateReconstruction` it was given.
* `Raster.clip_by_extent()` returns the right coordinates for rasters that do not start at -180 and -90.
* Resampling or resizing a pixel-registered global `Raster` gives another, rather than one with a gap at the dateline and the poles.
* `PlateReconstruction.total_continental_arc_length()` accepts a filename again, and `reconstruct_grid()` takes the coordinates of a file from the file.
* Python shows the deprecation warnings of `PlotTopologies.get_ridges_and_transforms()`, and of the old arguments of `Raster` (`filename`, `array` and `PlateReconstruction_object`) and `SeafloorGrid` (`PlateReconstruction_object`, `PlotTopologies_object` and `zval_names`). They were hidden by default, since they were of a line in GPlately rather than of the line that calls it.

### Other Changes

* The `realign` argument of `Raster` is deprecated, since `Raster` works on any longitudes. A global one can be put on -180 to 180 with `Raster.to_longitude_signed_180()`.
* `PlotTopologies` no longer warns that its ridges and transforms changed in GPlately 2.0.0 ([#502](https://github.com/GPlates/gplately/issues/502)), which it did each time they were plotted or looked up. The change itself is under "Breaking Changes" in the [2.0.0 release notes](release-notes-2.0.0.md).
* `Raster` and `reconstruct_grid()` no longer warn when there is nothing to do: reconstructing to the time that the raster is already at (as a loop over times from 0 Ma does), or converting one that is already on longitudes of -180 to 180. They return a copy then, where `reconstruct_grid()` and `Raster.to_longitude_signed_180()` returned what they were given.
* Development versions of GPlately no longer print a warning each time they are imported, which was once for each process ([#253](https://github.com/GPlates/gplately/issues/253)). So the environment variable that turned it off does nothing: `DISABLE_GPLATELY_DEV_WARNING` in 2.0.0, and `GPLATELY_DISABLE_DEV_WARNING` in 2.1.0rc0. Debug logging (`GPLATELY_DEBUG=1`) gives the version and location of GPlately.
* `ContinentContouring`'s first parameter is renamed from `rotaton_model_or_features` (a misspelling) to `rotation_model_or_features`. Code that passes it by name needs the new name.
* Adds joblib and psutil as dependencies, used by the paleobathymetry workflow to run in parallel within a memory limit.
* Requires pyGPlates 1.1.0 or later. With conda, GPlately now needs Python 3.12 or later (conda-forge's rasterio can't be installed with pyGPlates 1.1 on earlier Pythons); with pip, Python 3.10 or later, as before.

See [all changes](https://github.com/GPlates/gplately/compare/v2.0.0...v2.1.0) since GPlately 2.0.0.

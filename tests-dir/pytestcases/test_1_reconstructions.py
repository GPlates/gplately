import pathlib

import numpy as np
import pytest
from conftest import gplately_plate_reconstruction_object as model
from conftest import logger, muller_2019_model, reconstruction_times
from pygplates import FeatureCollection, RotationModel

import gplately

logger.info(__name__)


# ========================================= <gplately.PlateReconstruction> =====================================

""" 
A series of automated tests that ensure GPlately's <DataServer> object collects the necessary
rotation files, topology features and static polygons to initialise the <PlateReconstruction> 
object with the Müller et al. (2019) plate reconstruction model. The following methods in the 
object are tested:

    - __init__
    - tessellate_subduction_zones
    - tessellate_mid_ocean_ridges

    Using pyGPlates and Plate Tectonic Tools:
    - total_subduction_zone_length
    - total_ridge_length
    - total_continental_arc_length

    - get_point_velocities
"""

# TESSELLATION OF TRENCHES AND RIDGES
"""
Contents are:
    0 - longitude of sampled point
    1 - latitude of sampled point
    2 - subducting convergence (relative to trench) velocity magnitude (in cm/yr)
    3 - subducting convergence velocity obliquity angle (angle between trench normal vector and convergence velocity vector)
    4 - trench absolute (relative to anchor plate) velocity magnitude (in cm/yr)
    5 - trench absolute velocity obliquity angle (angle between trench normal vector and trench absolute velocity vector)
    6 - length of arc segment (in degrees) that current point is on
    7 - trench normal azimuth angle (clockwise starting at North, ie, 0 to 360 degrees) at current point
    8 - subducting plate ID
    9 - trench plate ID
"""


@pytest.mark.parametrize("time", reconstruction_times)
def test_tessellate_trenches(time, model):
    subduction_data = model.tessellate_subduction_zones(time, ignore_warnings=True)
    # CONDITIONS
    assert (
        subduction_data.any()
    ), "There is no trench data inside Muller et al. (2019) at {} Ma.".format(time)
    assert (
        np.abs(subduction_data[:, 0]) <= 180
    ).all(), "Some trench lons exceed a magnitude of 180 degrees in Muller et al. (2019) at {} Ma.".format(
        time
    )
    assert (
        np.abs(subduction_data[:, 1]) <= 90
    ).all(), "Some trench lats exceed a magnitude of 90 degrees in Muller et al. (2019) at {} Ma.".format(
        time
    )
    assert (
        np.abs(subduction_data[:, 2]) <= 50
    ).all(), "Some trench convergence velocities exceed 50 cm/yr in Muller et al. (2019) at {} Ma.".format(
        time
    )


@pytest.mark.parametrize("time", reconstruction_times)
def test_tessellate_ridges(time, model):
    ridge_data = model.tessellate_mid_ocean_ridges(time, ignore_warnings=False)
    assert (
        ridge_data.any()
    ), "There is no ridge data inside Müller et al. (2019) at {} Ma.".format(time)
    assert (
        np.abs(ridge_data[:, 0]) <= 180
    ).all(), "Some ridge lons exceed a magnitude of 180 degrees in Muller et al. (2019) at {} Ma.".format(
        time
    )
    assert (
        np.abs(ridge_data[:, 1]) <= 90
    ).all(), "Some ridge lats exceed a magnitude of 90 degrees in Muller et al. (2019) at {} Ma.".format(
        time
    )
    assert (
        np.abs(ridge_data[:, 2]) <= 50
    ).all(), "Some ridge convergence velocities exceed 50 cm/yr in Muller et al. (2019) at {} Ma.".format(
        time
    )


# TOTAL TRENCH AND RIDGE LENGTHS: PYGPLATES
@pytest.mark.parametrize("time", reconstruction_times)
def test_pygplates_trench_length(time, model):
    total_sz_length = model.total_subduction_zone_length(time, use_ptt=False)
    assert (
        50000 <= total_sz_length <= 100000
    ), "Could not calculate total SZ lengths for Muller et al. (2019) at {} Ma.".format(
        time
    )
    total_sz_length_using_ptt = model.total_subduction_zone_length(
        time, use_ptt=True, ignore_warnings=True
    )
    assert (
        50000 <= total_sz_length_using_ptt <= 100000
    ), "Could not calculate total SZ lengths for Muller et al. (2019) at {} Ma.".format(
        time
    )
    # There are some differences in subduction zone length with and without using PTT.
    diffs = {
        # PTT misses some subduction zones at 0 Ma. Eg, one is duplicated, and mislabelled as a Transform
        # (the duplicate that's attached to the subducting plate)...
        0: 4000,
        100: 200,
    }
    assert np.abs(total_sz_length - total_sz_length_using_ptt) < diffs.get(
        time,
        # Default diff when value for this time has not been computed...
        1000.0,
    ), "Could not calculate total SZ lengths for Muller et al. (2019) at {} Ma.".format(
        time
    )


@pytest.mark.parametrize("time", reconstruction_times)
def test_pygplates_ridge_length(time, model):
    total_ridge_length = model.total_ridge_length(time, use_ptt=False)
    assert (
        total_ridge_length
    ), "Could not calculate total MOR lengths for Muller et al. (2019) at {} Ma.".format(
        time
    )
    total_ridge_length_using_ptt = model.total_ridge_length(
        time, use_ptt=True, ignore_warnings=True
    )
    # There are some differences in ridge length with and without using PTT since
    # PTT uses stage rotations for spreading whereas not using PTT uses divergence velocities.
    assert (
        np.abs(total_ridge_length - total_ridge_length_using_ptt) < 3000.0
    ), "Could not calculate total MOR lengths for Muller et al. (2019) at {} Ma.".format(
        time
    )


# TOTAL CONTINENTAL ARC LENGTHS AT 0 AND 100 MA
def test_cont_arc_length_of_a_file(model, muller_2019_model, tmp_path):
    """A continental grid can be given as a filename, which was a TypeError. And its extent is
    the file's: this one is pixel-registered on longitudes of 0 to 360."""
    agegrid = gplately.Raster(muller_2019_model.get_raster("AgeGrids", 0))
    lengths = []
    for lons, lats in (
        (np.arange(-180.0, 180.1, 0.5), np.arange(-90.0, 90.1, 0.5)),
        (np.arange(0.25, 360.0, 0.5), np.arange(-89.75, 90.0, 0.5)),
    ):
        continental_grid = np.isnan(agegrid.query(lons, lats, pointwise=False))
        filename = str(tmp_path / f"continents_{lons[0]}.nc")
        gplately.write_netcdf_grid(
            filename, continental_grid.astype(float), lons=lons, lats=lats
        )
        for grid in (filename, pathlib.Path(filename)):
            lengths.append(
                model.total_continental_arc_length(0, grid, 281, ignore_warnings=True)
            )
        if lons[0] == -180.0:
            # As an array, which is taken to be this one's extent.
            lengths.append(
                model.total_continental_arc_length(
                    0, continental_grid.astype(float), 281, ignore_warnings=True
                )
            )
    assert lengths[0] == lengths[1] == lengths[2] > 40000
    assert lengths[3] == lengths[4] == pytest.approx(lengths[0], rel=0.03)


@pytest.mark.parametrize("time", reconstruction_times)
def test_cont_arc_length(time, model, muller_2019_model):
    agegrid_path = muller_2019_model.get_raster("AgeGrids", time)
    agegrid = gplately.Raster(
        data=agegrid_path,
        plate_reconstruction=model,
        extent=(-180, 180, -90, 90),
    )

    continental_grid = np.isnan(np.array(agegrid))
    # Use 281km as the trench-arc distance 281 km; the median distance frin global analysis at the present-day (Pall et al. 2018)
    trench_arc_distance = 281
    total_cont_arc_length = model.total_continental_arc_length(
        time,
        continental_grid,
        trench_arc_distance,
        ignore_warnings=True,
    )
    approx_lengths = {
        0: 52200,
        100: 46000,
    }
    err_msg = (
        "Could not calculate total continental arc lengths for Muller et "
        + "al. (2019) at {} Ma.".format(time)
    )
    if time in approx_lengths.keys():
        # Check arc length approximately matches precomputed value
        cmp = approx_lengths[time]
        diff = np.abs(total_cont_arc_length - cmp)
        assert diff <= 1000.0, err_msg
    else:
        # Value for this time has not been computed, so just make sure no
        # errors were encountered
        assert total_cont_arc_length >= 0.0, err_msg


# POINT VELOCITIES
@pytest.mark.parametrize("time", reconstruction_times)
def test_point_velocities(time, model):
    lons = [-30]
    lats = [15]
    point_velocities = model.get_point_velocities(lons, lats, time, delta_time=1.0)
    assert (
        point_velocities.any()
    ), "Could not calculate point data velocities for Muller et al. (2019) at {} Ma.".format(
        time
    )


def test_rotation_model_copy(model):
    rot_model = model.rotation_model
    rot_model_copy = RotationModel(rot_model)
    rot1 = rot_model.get_rotation(50, 101)
    rot2 = rot_model_copy.get_rotation(50, 101)
    assert rot1 == rot2


def test_pickle_reconstruction(model, muller_2019_model):
    import pickle

    # Also create a model from actual pygplates objects (instead of filenames).
    pygplates_rotation_model = RotationModel(muller_2019_model.get_rotation_model())
    pygplates_topology_features = [
        FeatureCollection(f) for f in muller_2019_model.get_topologies()
    ]
    pygplates_static_polygons = [
        FeatureCollection(f) for f in muller_2019_model.get_static_polygons()
    ]
    pygplates_model = gplately.PlateReconstruction(
        rotation_model=pygplates_rotation_model,
        topology_features=pygplates_topology_features,
        static_polygons=pygplates_static_polygons,
    )

    # Test both the model created using PlateModelManager (ie, using filenames) and
    # the model created using actual pygplates objects (ie, not filenames).
    #
    # The former's rotation model is rebuilt from its files when unpickled; the latter's is pickled.
    for m in (model, pygplates_model):
        pickled_model = pickle.loads(pickle.dumps(m))

        time = 100.0
        plate_id = 701

        # Test pickled rotation model, topology features and static polygons.
        # Since these are handled specially when pickling.
        assert pickled_model.rotation_model.get_rotation(
            time, plate_id
        ) == m.rotation_model.get_rotation(  # type: ignore
            time, plate_id
        )
        assert pickled_model.topology_features and len(m.topology_features) == len(  # type: ignore
            pickled_model.topology_features
        )
        assert pickled_model.static_polygons and len(m.static_polygons) == len(  # type: ignore
            pickled_model.static_polygons
        )

        # The snapshots in the pickled model get rebuilt (rather than pickled).
        pickled_topological_snapshot = pickled_model.topological_snapshot(
            time, anchor_plate_id=plate_id
        )
        assert pickled_topological_snapshot.get_reconstruction_time() == time
        assert pickled_topological_snapshot.get_anchor_plate_id() == plate_id
        pickled_static_polygons_snapshot = pickled_model.static_polygons_snapshot(
            time, anchor_plate_id=plate_id
        )
        assert pickled_static_polygons_snapshot.get_reconstruction_time() == time
        assert pickled_static_polygons_snapshot.get_anchor_plate_id() == plate_id


def test_deepcopy_reconstruction(model, muller_2019_model):
    import copy

    #
    # This test adds an attribute to a pyGPlates object (RotationModel) and then
    # pickles it (via deep copying a PlateReconstruction).
    #
    # Version 1.0 of pyGPlates produces the error (gplately#366):
    #   RuntimeError: Incomplete pickle support (__getstate_manages_dict__ not set)
    # ...which is fixed in pyGPlates 1.1 (so no workaround here).
    #

    # Create a model from actual pygplates objects (instead of filenames).
    pygplates_rotation_model = RotationModel(muller_2019_model.get_rotation_model())
    pygplates_rotation_model.reconstruction_identifier = "RotationModel"
    pygplates_topology_features = [
        FeatureCollection(f) for f in muller_2019_model.get_topologies()
    ]
    pygplates_static_polygons = [
        FeatureCollection(f) for f in muller_2019_model.get_static_polygons()
    ]
    reconstruction_model = gplately.PlateReconstruction(
        rotation_model=pygplates_rotation_model,
        topology_features=pygplates_topology_features,
        static_polygons=pygplates_static_polygons,
    )

    reconstruction_model_copy = copy.deepcopy(reconstruction_model)
    assert (
        reconstruction_model_copy.rotation_model.reconstruction_identifier  # type: ignore
        == "RotationModel"
    )


def _plate_999_rotation_model():
    """A rotation model of a single plate (999) rotating about the north pole, unlike any plate model's."""
    import pygplates

    sequence = pygplates.Feature.create_total_reconstruction_sequence(
        0,
        999,
        pygplates.GpmlIrregularSampling(
            [
                pygplates.GpmlTimeSample(pygplates.GpmlFiniteRotation(pygplates.FiniteRotation()), 0.0),
                pygplates.GpmlTimeSample(
                    pygplates.GpmlFiniteRotation(pygplates.FiniteRotation((90.0, 0.0), 0.5)), 100.0
                ),
            ]
        ),
    )
    return RotationModel([sequence])


def _fail_on_reading_features(*args, **kwargs):
    raise AssertionError("feature collections were re-read (from files) rather than pickled or copied")


def test_pickle_reconstruction_keeps_changes(muller_2019_model, monkeypatch):
    import pickle

    import pygplates

    # A model from filenames, changed after construction: a topology feature added, and a different rotation model.
    m = gplately.PlateReconstruction(
        muller_2019_model.get_rotation_model(),
        muller_2019_model.get_topologies(),
        muller_2019_model.get_static_polygons(),
    )
    m.topology_features.add(pygplates.Feature())  # type: ignore
    num_topology_features = len(m.topology_features)  # type: ignore
    m.rotation_model = _plate_999_rotation_model()

    # A model whose anchor plate has changed (same rotations).
    m2 = gplately.PlateReconstruction(muller_2019_model.get_rotation_model())
    m2.anchor_plate_id = 701

    # The feature collections are pickled (gplately#366), not re-read from their files.
    monkeypatch.setattr(gplately.reconstruction, "_load_FeatureCollection", _fail_on_reading_features)
    pickled_model = pickle.loads(pickle.dumps(m))

    assert len(pickled_model.topology_features) == num_topology_features
    assert len(pickled_model.static_polygons) == len(m.static_polygons)  # type: ignore
    # The assigned rotation model is pickled as it is (not rebuilt from the rotation files).
    assert pickled_model.rotation_model.get_rotation(50.0, 999) == m.rotation_model.get_rotation(50.0, 999)
    assert pickled_model.rotation_model.get_rotation(50.0, 999) != pygplates.FiniteRotation()

    # A changed anchor plate (same rotations) is still rebuilt from the rotation files, with the new anchor plate.
    pickled_model2 = pickle.loads(pickle.dumps(m2))
    assert pickled_model2.anchor_plate_id == 701
    assert pickled_model2.rotation_model.get_rotation(100.0, 801) == m2.rotation_model.get_rotation(100.0, 801)


def test_unpickle_gplately_2_0_reconstruction(muller_2019_model):
    import pickle

    m = gplately.PlateReconstruction(
        muller_2019_model.get_rotation_model(),
        muller_2019_model.get_topologies(),
        muller_2019_model.get_static_polygons(),
    )
    # The state GPlately 2.0's __getstate__ gave: the __init__ arguments of the feature collections, not the collections.
    state = {k: v for k, v in m.__dict__.items() if k != "_rotation_model_from_pickle"}
    state.update(
        rotation_model=None,
        topology_features=None,
        static_polygons=None,
        _topological_snapshot=None,
        _static_polygons_snapshot=None,
        _anchor_plate_id_pickle=m.anchor_plate_id,
        _topology_features_pickle=muller_2019_model.get_topologies(),
        _static_polygons_pickle=muller_2019_model.get_static_polygons(),
    )
    old = gplately.PlateReconstruction.__new__(gplately.PlateReconstruction)
    old.__setstate__(state)

    assert len(old.topology_features) == len(m.topology_features)  # type: ignore
    assert len(old.static_polygons) == len(m.static_polygons)  # type: ignore
    assert old.rotation_model.get_rotation(100.0, 701) == m.rotation_model.get_rotation(100.0, 701)  # type: ignore
    # It pickles (and changes anchor plate) as a current one does.
    old.anchor_plate_id = 801
    assert pickle.loads(pickle.dumps(old)).anchor_plate_id == 801


def test_copy_reconstruction(muller_2019_model, monkeypatch):
    import copy

    import pygplates

    m = gplately.PlateReconstruction(
        muller_2019_model.get_rotation_model(),
        muller_2019_model.get_topologies(),
        muller_2019_model.get_static_polygons(),
    )
    num_topology_features = len(m.topology_features)  # type: ignore

    # Copying doesn't re-read anything from files.
    monkeypatch.setattr(gplately.reconstruction, "_load_FeatureCollection", _fail_on_reading_features)
    m_copy = copy.copy(m)

    # New collections: adding a feature to the copy's doesn't add it to the original's.
    assert m_copy.topology_features is not m.topology_features
    m_copy.topology_features.add(pygplates.Feature())  # type: ignore
    assert len(m_copy.topology_features) == num_topology_features + 1  # type: ignore
    assert len(m.topology_features) == num_topology_features  # type: ignore
    assert len(m_copy.static_polygons) == len(m.static_polygons)  # type: ignore

    # ...of the same features: modifying one in the copy modifies it in the original.
    feature = next(iter(m_copy.static_polygons))  # type: ignore
    feature.set_name("gplately#366 copy test")
    original = m.static_polygons.get(lambda f: f.get_feature_id() == feature.get_feature_id())  # type: ignore
    assert original.get_name() == "gplately#366 copy test"

    # The rotation model (which can't be modified) is shared.
    assert m_copy.rotation_model is m.rotation_model


def test_pickle_reconstruct_continents(muller_2019_model, monkeypatch):
    import pickle

    from gplately.lib.reconstruct_continents import ReconstructContinents

    continents = ReconstructContinents(muller_2019_model.get_continental_polygons(), 100.0, 0.0, 10.0)
    # The continent features are pickled (gplately#366), not re-read from their files.
    monkeypatch.setattr(
        "gplately.lib.reconstruct_continents._load_FeatureCollection", _fail_on_reading_features
    )
    pickled_continents = pickle.loads(pickle.dumps(continents))
    assert len(pickled_continents.continent_features) == len(continents.continent_features)


def test_auxiliary_get_plate_reconstruction():
    from gplately import auxiliary

    m = auxiliary.get_plate_reconstruction("Muller2022")
    assert isinstance(m, gplately.PlateReconstruction)

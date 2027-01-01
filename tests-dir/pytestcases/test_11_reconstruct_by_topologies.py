"""Tests of ReconstructByTopologies (the reconstruction of seed points in seafloor gridding).

They use a small synthetic model, so that each answer is known exactly. At 10 Ma there are two plates
either side of a north-south trench at longitude 0:

    plate A (ID 1): longitude -40 to 0, latitude -20 to 20; moves east at 1 degree/Myr going forward in time.
    plate B (ID 2): longitude 0 to 40, latitude -20 to 20; the trench belongs to it.

Rotations are about the north pole, so a point on the equator moves along it, by exactly the rotation angle.
A point on A is consumed by a 10 to 9 Ma step if it crosses the trench (as the trench is at 9 Ma).
"""

import logging

import numpy as np
import pygplates
import pytest

import gplately
from gplately.grids import write_netcdf_grid
from gplately.lib.reconstruct_by_topologies import ReconstructByTopologies

REF_TIME = 10.0
# Longitudes, on the equator, of the test points at 10 Ma.
LONS = [-30.0, -5.0, -3.5, -2.5, -1.5, -0.9, -0.5, -0.1, 0.5, 5.0]

# Plate A moves east at 1 degree/Myr, plate B is fixed.
FIXED_TRENCH_ROTATIONS = [
    "1 0.0 90.0 0.0 0.0 0",
    "1 30.0 90.0 0.0 -30.0 0",
    "2 0.0 90.0 0.0 0.0 0",
    "2 30.0 90.0 0.0 0.0 0",
]
# Plate A moves east at 1 degree/Myr, plate B (and its trench) west at 2 degrees/Myr.
CONVERGING_TRENCH_ROTATIONS = [
    "1 0.0 90.0 0.0 0.0 0",
    "1 30.0 90.0 0.0 -30.0 0",
    "2 0.0 90.0 0.0 0.0 0",
    "2 30.0 90.0 0.0 60.0 0",
]


def _rotation_model(tmp_path, rotation_lines):
    path = tmp_path / "synthetic.rot"
    path.write_text("".join(line + " !\n" for line in rotation_lines))
    return pygplates.RotationModel(str(path))


def _densify(start, end, num=9):
    """Points from 'start' to 'end' (lat, lon) inclusive, linear in latitude and longitude."""
    return [
        (
            start[0] + (end[0] - start[0]) * i / (num - 1),
            start[1] + (end[1] - start[1]) * i / (num - 1),
        )
        for i in range(num)
    ]


def _line_feature(
    rotation_model, name, plate_id, lat_lon_points, valid_time=(30.0, 0.0), feature_type=None
):
    """A line digitised at REF_TIME (and reverse reconstructed to present day)."""
    feature = pygplates.Feature(
        feature_type or pygplates.FeatureType.gpml_unclassified_feature
    )
    feature.set_name(name)
    feature.set_reconstruction_plate_id(plate_id)
    feature.set_valid_time(*valid_time)
    feature.set_geometry(
        pygplates.PolylineOnSphere(lat_lon_points),
        reverse_reconstruct=(rotation_model, REF_TIME),
    )
    return feature


def _section(feature):
    section = pygplates.GpmlTopologicalSection.create(
        feature, topological_geometry_type=pygplates.GpmlTopologicalPolygon
    )
    assert section
    return section


def _plate_feature(name, plate_id, sections, valid_time=(30.0, 0.0)):
    feature = pygplates.Feature.create_topological_feature(
        pygplates.FeatureType.gpml_topological_closed_plate_boundary,
        pygplates.GpmlTopologicalPolygon(sections),
        name=name,
        valid_time=valid_time,
    )
    feature.set_reconstruction_plate_id(plate_id)
    return feature


def _two_plate_model(
    rotation_model,
    trench_valid_time=(30.0, 0.0),
    trench_feature_type=pygplates.FeatureType.gpml_subduction_zone,
    plate_a_valid_time=(30.0, 0.0),
):
    """Returns the features of the two plates (and their sections), and the sections by name."""
    sections = {
        # The lines overshoot so that each intersects its neighbours.
        "T": _line_feature(
            rotation_model,
            "T",
            2,
            _densify((-30, 0), (30, 0)),
            valid_time=trench_valid_time,
            feature_type=trench_feature_type,
        ),
        "W": _line_feature(rotation_model, "W", 1, _densify((-30, -40), (30, -40))),
        "NA": _line_feature(rotation_model, "NA", 1, _densify((20, -50), (20, 10))),
        "SA": _line_feature(rotation_model, "SA", 1, _densify((-20, -50), (-20, 10))),
        "E": _line_feature(rotation_model, "E", 2, _densify((-30, 40), (30, 40))),
        "NB": _line_feature(rotation_model, "NB", 2, _densify((20, -10), (20, 50))),
        "SB": _line_feature(rotation_model, "SB", 2, _densify((-20, -10), (-20, 50))),
    }
    plate_a = _plate_feature(
        "A",
        1,
        [_section(sections[name]) for name in ("W", "NA", "T", "SA")],
        valid_time=plate_a_valid_time,
    )
    plate_b = _plate_feature(
        "B", 2, [_section(sections[name]) for name in ("T", "NB", "E", "SB")]
    )
    return list(sections.values()) + [plate_a, plate_b], sections


def _reconstruct(rotation_model, features, lons, lat=0.0, begin=10.0, end=9.0, **kwargs):
    """Reconstruct points (on a line of latitude) one step, returning {start longitude: final (lat, lon)} of the active ones."""
    plate_reconstruction = gplately.PlateReconstruction(
        rotation_model, topology_features=features
    )
    points = [pygplates.PointOnSphere(lat, lon) for lon in lons]
    reconstruction = ReconstructByTopologies(
        plate_reconstruction, begin, end, abs(end - begin), points, **kwargs
    )
    active_points = reconstruction.reconstruct()
    return {
        lons[index]: point.to_lat_lon()
        for index, point in zip(
            reconstruction.get_current_active_point_indices(), active_points
        )
    }


def _assert_moved(active, expected_lons):
    """'expected_lons' maps start longitude to final longitude, of exactly the points expected to remain active."""
    assert sorted(active) == sorted(expected_lons)
    for start_lon, expected_lon in expected_lons.items():
        lat, lon = active[start_lon]
        assert lat == pytest.approx(0.0, abs=1e-6)
        assert lon == pytest.approx(expected_lon, abs=1e-6)


def test_points_crossing_the_trench_are_deactivated(tmp_path):
    rotation_model = _rotation_model(tmp_path, FIXED_TRENCH_ROTATIONS)
    features, _ = _two_plate_model(rotation_model)
    active = _reconstruct(rotation_model, features, LONS)
    # Points on A move 1 degree east; those within 1 degree of the (fixed) trench cross it. Points on B stay put.
    _assert_moved(
        active,
        {-30.0: -29.0, -5.0: -4.0, -3.5: -2.5, -2.5: -1.5, -1.5: -0.5, 0.5: 0.5, 5.0: 5.0},
    )


def test_points_crossing_a_converging_trench_are_deactivated(tmp_path):
    rotation_model = _rotation_model(tmp_path, CONVERGING_TRENCH_ROTATIONS)
    features, _ = _two_plate_model(rotation_model)
    active = _reconstruct(rotation_model, features, LONS)
    # 3 degrees/Myr of convergence: points on A within 3 degrees of the trench are consumed. Points on B move west.
    _assert_moved(active, {-30.0: -29.0, -5.0: -4.0, -3.5: -2.5, 0.5: -1.5, 5.0: 3.0})


def test_plate_without_rotation_at_next_time_moves_by_its_previous_motion(tmp_path):
    # Plate A's rotations stop at 9.5 Ma, so it has none at 9 Ma: its points (and boundaries) continue their motion
    # over the previous step (1 degree/Myr east), rather than staying put or jumping to their present-day position.
    rotation_model = _rotation_model(
        tmp_path,
        ["1 9.5 90.0 0.0 -9.5 0", "1 30.0 90.0 0.0 -30.0 0"]
        + FIXED_TRENCH_ROTATIONS[2:],
    )
    features, _ = _two_plate_model(rotation_model)
    active = _reconstruct(rotation_model, features, LONS)
    _assert_moved(
        active,
        {-30.0: -29.0, -5.0: -4.0, -3.5: -2.5, -2.5: -1.5, -1.5: -0.5, 0.5: 0.5, 5.0: 5.0},
    )


@pytest.mark.parametrize(
    "trench_feature_type",
    [
        pygplates.FeatureType.gpml_subduction_zone,
        # A feature type that doesn't allow a reconstruction method property.
        pygplates.FeatureType.gpml_fault,
    ],
)
def test_trench_without_rotation_at_next_time_moves_by_its_previous_motion(
    tmp_path, trench_feature_type
):
    # Plate B (and its trench) has no rotation at 9 Ma (its rotations stop at 9.5 Ma, as does the trench). Placed at
    # 9 Ma with no rotation, the trench would be at its present-day position (20 degrees west), consuming no points.
    # Instead it continues its motion over the previous step, so the answer is that of the converging trench.
    rotation_model = _rotation_model(
        tmp_path,
        CONVERGING_TRENCH_ROTATIONS[:2]
        + ["2 9.5 90.0 0.0 19.0 0", "2 30.0 90.0 0.0 60.0 0"],
    )
    features, _ = _two_plate_model(
        rotation_model,
        trench_valid_time=(30.0, 9.5),
        trench_feature_type=trench_feature_type,
    )
    active = _reconstruct(rotation_model, features, LONS)
    _assert_moved(active, {-30.0: -29.0, -5.0: -4.0, -3.5: -2.5, 0.5: -1.5, 5.0: 3.0})


def test_plate_without_a_previous_motion_is_not_extrapolated(tmp_path):
    # Two steps past the end of plate A's rotations (at 9.5 Ma). The first step continues its previous motion. In the second,
    # it has no rotation at the current time either, so there's no motion over the previous step to continue: pyGPlates
    # places it (at its present-day position, at both times), and its points and boundaries stay where they are.
    rotation_model = _rotation_model(
        tmp_path,
        ["1 9.5 90.0 0.0 -9.5 0", "1 30.0 90.0 0.0 -30.0 0"]
        + FIXED_TRENCH_ROTATIONS[2:],
    )
    features, _ = _two_plate_model(rotation_model)
    # Plate A's western boundary is at longitude -30 when placed at its present-day position.
    lons = [-25.0, -15.0, -5.0, -0.5, 5.0]
    active = _reconstruct(rotation_model, features, lons, begin=9.0, end=8.0)
    _assert_moved(active, {lon: lon for lon in lons})


def test_plate_with_a_rotation_at_the_current_time_only_is_not_extrapolated(tmp_path):
    # Plate B (and its trench) has rotations from 10.5 to 9.5 Ma only: it has a rotation at 10 Ma, but none at 11 or 9 Ma. So it
    # has no motion over the previous step, and pyGPlates places the trench at its present-day position (longitude 5) at 9 Ma.
    # (Continuing its apparent motion over the previous step, from its present-day position at 11 Ma to longitude 0 at 10 Ma,
    # would place it at longitude -5, consuming points on A.)
    rotation_model = _rotation_model(
        tmp_path,
        FIXED_TRENCH_ROTATIONS[:2] + ["2 9.5 90.0 0.0 -5.0 0", "2 10.5 90.0 0.0 -5.0 0"],
    )
    features, _ = _two_plate_model(rotation_model)
    active = _reconstruct(rotation_model, features, [-30.0, -3.0, -0.5, 2.0, 20.0])
    # Plate B's points stay where they are, so the one the trench has passed over is deactivated.
    _assert_moved(active, {-30.0: -29.0, -3.0: -2.0, -0.5: 0.5, 20.0: 20.0})


def _plate_a_rotations(lon_moved_in_step):
    """Plate A moves east at 1 degree/Myr until 10 Ma, then by this many degrees over the 10 to 9 Ma step."""
    return [
        "1 0.0 90.0 0.0 0.0 0",
        "1 9.0 90.0 0.0 {} 0".format(-10.0 + lon_moved_in_step),
        "1 10.0 90.0 0.0 -10.0 0",
        "1 30.0 90.0 0.0 -30.0 0",
    ] + FIXED_TRENCH_ROTATIONS[2:]


def test_plate_that_has_ended_is_not_extrapolated_if_its_rotation_is_plausible(tmp_path):
    # Plate A's topology ends at 9.5 Ma, but its rotations carry on sensibly (2 degrees/Myr, after 1 degree/Myr), as those
    # of a plate that merges into another do. So they're used, rather than continuing its previous motion.
    rotation_model = _rotation_model(tmp_path, _plate_a_rotations(2.0))
    features, _ = _two_plate_model(rotation_model, plate_a_valid_time=(30.0, 9.5))
    active = _reconstruct(rotation_model, features, LONS)
    _assert_moved(active, {-30.0: -28.0, -5.0: -3.0, -3.5: -1.5, -2.5: -0.5, 0.5: 0.5, 5.0: 5.0})


@pytest.mark.parametrize("network_with_plate_id_of_a", [False, True])
def test_plate_that_has_ended_is_extrapolated_if_its_rotation_is_implausible(
    tmp_path, network_with_plate_id_of_a
):
    # Plate A's topology ends at 9.5 Ma, and its rotations then jump 20 degrees (as in some models, since nobody need have
    # checked them). So it continues its previous motion (1 degree/Myr) instead.
    rotation_model = _rotation_model(tmp_path, _plate_a_rotations(20.0))
    features, sections = _two_plate_model(rotation_model, plate_a_valid_time=(30.0, 9.5))
    if network_with_plate_id_of_a:
        # A deforming network that appears after plate A ends, and has its plate ID, doesn't mean plate A carries on.
        network = pygplates.Feature.create_topological_feature(
            pygplates.FeatureType.gpml_topological_network,
            pygplates.GpmlTopologicalNetwork(
                [_section(sections[name]) for name in ("T", "NB", "E", "SB")]
            ),
            name="N",
            valid_time=(9.5, 0.0),
        )
        network.set_reconstruction_plate_id(1)
        features.append(network)
        # The network resolves at the next time.
        snapshot = pygplates.TopologicalSnapshot(features, rotation_model, 9.0)
        assert len(snapshot.get_resolved_topologies(pygplates.ResolveTopologyType.network)) == 1
    active = _reconstruct(rotation_model, features, LONS)
    _assert_moved(
        active,
        {-30.0: -29.0, -5.0: -4.0, -3.5: -2.5, -2.5: -1.5, -1.5: -0.5, 0.5: 0.5, 5.0: 5.0},
    )


def test_plate_that_has_ended_without_a_previous_motion_keeps_its_rotation(tmp_path):
    # The same jump after plate A's topology ends, but its rotations begin at 10 Ma. So it has no motion over the previous
    # step, to compare the jump with or to continue.
    rotations = _plate_a_rotations(20.0)
    rotation_model = _rotation_model(tmp_path, rotations[:3] + FIXED_TRENCH_ROTATIONS[2:])
    features, _ = _two_plate_model(rotation_model, plate_a_valid_time=(30.0, 9.5))
    active = _reconstruct(rotation_model, features, LONS)
    _assert_moved(active, {-30.0: -10.0, 0.5: 0.5, 5.0: 5.0})


def test_plate_that_carries_on_keeps_its_rotation_however_fast(tmp_path):
    # The same jump, but plate A carries on, so it's the rotation model's own motion (which moves its boundaries too).
    rotation_model = _rotation_model(tmp_path, _plate_a_rotations(20.0))
    features, _ = _two_plate_model(rotation_model)
    active = _reconstruct(rotation_model, features, LONS)
    _assert_moved(active, {-30.0: -10.0, 0.5: 0.5, 5.0: 5.0})


@pytest.mark.parametrize(
    "geometry",
    [
        pygplates.PolylineOnSphere([(0, 0), (10, 5), (20, 30)]),
        # Its last point is the antipode of its first, so says nothing about the rotation around the first.
        pygplates.PolylineOnSphere([(0, 0), (30, 90), (0, 180)]),
        pygplates.MultiPointOnSphere([(0, 0), (0, 0), (10, 5)]),
        pygplates.PolygonOnSphere(
            [(0, 0), (0, 20), (20, 20), (20, 0)], [[(5, 5), (5, 10), (10, 10)]]
        ),
    ],
)
def test_extrapolated_geometry_keeps_its_shape(geometry):
    # A stage rotation whose pole is close to the geometry, so that it spins (moving each point of it along its own great
    # circle would distort it).
    stage_rotation = pygplates.FiniteRotation((5, 5), 0.5)
    extrapolated = ReconstructByTopologies._NextTimePlacement.extrapolate_geometry(
        geometry, stage_rotation * geometry
    )
    expected = stage_rotation * (stage_rotation * geometry)
    assert type(extrapolated) is type(geometry)
    assert all(
        pygplates.GeometryOnSphere.distance(point, expected_point) < 1e-5
        for point, expected_point in zip(extrapolated.get_points(), expected.get_points())
    )
    if isinstance(geometry, pygplates.PolygonOnSphere):
        assert extrapolated.get_number_of_interior_rings() == 1


@pytest.mark.parametrize("moved", [0.0, 1e-9, 1e-5, 10.0])
def test_extrapolated_point_continues_along_its_great_circle(moved):
    # Including a point that hasn't moved, or has barely moved.
    previous, current = pygplates.PointOnSphere(0, 0), pygplates.PointOnSphere(0, moved)
    extrapolated = ReconstructByTopologies._NextTimePlacement.extrapolate_geometry(
        previous, current
    )
    # (pyGPlates treats points within a few metres of each other as the same.)
    assert extrapolated.to_lat_lon() == pytest.approx((0.0, 2 * moved), abs=2e-4)


def test_smallest_of_overlapping_plates_wins(tmp_path):
    # Plate C (ID 3, fixed) is drawn inside plate A, without a hole in A for it.
    rotation_model = _rotation_model(
        tmp_path,
        FIXED_TRENCH_ROTATIONS + ["3 0.0 90.0 0.0 0.0 0", "3 30.0 90.0 0.0 0.0 0"],
    )
    features, _ = _two_plate_model(rotation_model)
    plate_c_sections = [
        _line_feature(rotation_model, "WC", 3, _densify((-10, -35), (10, -35))),
        _line_feature(rotation_model, "NC", 3, _densify((5, -40), (5, -20))),
        _line_feature(rotation_model, "EC", 3, _densify((10, -25), (-10, -25))),
        _line_feature(rotation_model, "SC", 3, _densify((-5, -20), (-5, -40))),
    ]
    plate_c = _plate_feature("C", 3, [_section(feature) for feature in plate_c_sections])
    active = _reconstruct(
        rotation_model, features + plate_c_sections + [plate_c], [-30.0, -10.0]
    )
    # The point inside C stays put (with C), rather than moving 1 degree east with A.
    _assert_moved(active, {-30.0: -30.0, -10.0: -9.0})


def test_points_outside_all_topologies_are_deactivated_with_a_warning(tmp_path, caplog):
    rotation_model = _rotation_model(tmp_path, FIXED_TRENCH_ROTATIONS)
    features, _ = _two_plate_model(rotation_model)
    # Latitude 40 is outside both plates (which span latitudes -20 to 20).
    lons = [-35.0 + index for index in range(20)]
    with caplog.at_level(logging.WARNING, logger="gplately"):
        active = _reconstruct(rotation_model, features, lons, lat=40.0)
    assert active == {}
    assert any(
        "fell outside all topologies" in record.getMessage() for record in caplog.records
    )


def test_a_few_points_outside_all_topologies_are_not_warned_about(tmp_path, caplog):
    rotation_model = _rotation_model(tmp_path, FIXED_TRENCH_ROTATIONS)
    features, _ = _two_plate_model(rotation_model)
    # One point outside both plates (as in a crack between topologies).
    with caplog.at_level(logging.WARNING, logger="gplately"):
        active = _reconstruct(rotation_model, features, [-30.0, -20.0, -10.0])
        outside = _reconstruct(rotation_model, features, [-30.0], lat=40.0)
    assert sorted(active) == [-30.0, -20.0, -10.0]
    assert outside == {}
    assert not any(
        "fell outside all topologies" in record.getMessage() for record in caplog.records
    )


@pytest.mark.parametrize("lons_outside_mask", [[-20.0], [35.0], [-20.0, 35.0]])
def test_points_east_or_west_of_a_regional_continent_mask_use_its_nearest_edge(
    tmp_path, lons_outside_mask
):
    rotation_model = _rotation_model(tmp_path, FIXED_TRENCH_ROTATIONS)
    features, _ = _two_plate_model(rotation_model)
    # The mask covers longitudes -10 to 30 (every 1 degree), and is continent from 15 to 30.
    mask = np.zeros((41, 41), dtype="i1")
    mask[:, 25:] = 1
    mask_filepath_format = str(tmp_path / "mask_{:0.2f}Ma.nc")
    for time in (10.0, 9.0):
        write_netcdf_grid(
            mask_filepath_format.format(time), mask, extent=(-10, 30, -20, 20), fill_value=False
        )
    active = _reconstruct(
        rotation_model,
        features,
        [-5.0, 10.0, 25.0] + lons_outside_mask,
        continent_mask_filepath_format=mask_filepath_format,
    )
    # The point at 25 is on the continent. The mask's western edge is ocean, and its eastern edge is continent.
    expected = {-5.0: -4.0, 10.0: 10.0}
    if -20.0 in lons_outside_mask:
        expected[-20.0] = -19.0
    _assert_moved(active, expected)


@pytest.mark.parametrize("lat, expected_lons", [(-10.0, [-5.0, 10.0]), (10.0, [])])
def test_points_north_or_south_of_a_regional_continent_mask_use_its_nearest_edge(
    tmp_path, lat, expected_lons
):
    rotation_model = _rotation_model(tmp_path, FIXED_TRENCH_ROTATIONS)
    features, _ = _two_plate_model(rotation_model)
    # The mask covers latitudes -5 to 5 (every 1 degree), and is continent from 1 to 5.
    mask = np.zeros((11, 81), dtype="i1")
    mask[6:, :] = 1
    mask_filepath_format = str(tmp_path / "mask_{:0.2f}Ma.nc")
    for time in (10.0, 9.0):
        write_netcdf_grid(
            mask_filepath_format.format(time), mask, extent=(-40, 40, -5, 5), fill_value=False
        )
    active = _reconstruct(
        rotation_model,
        features,
        [-5.0, 10.0],
        lat=lat,
        continent_mask_filepath_format=mask_filepath_format,
    )
    # The mask's southern edge is ocean, and its northern edge is continent.
    assert sorted(active) == expected_lons


def _uncovered_points_warnings(caplog):
    return [
        record.getMessage()
        for record in caplog.records
        if "fell outside all topologies" in record.getMessage()
    ]


def test_reconstructions_sharing_warning_times_warn_once_about_a_gap(tmp_path, caplog):
    rotation_model = _rotation_model(tmp_path, FIXED_TRENCH_ROTATIONS)
    features, _ = _two_plate_model(rotation_model)
    plate_reconstruction = gplately.PlateReconstruction(
        rotation_model, topology_features=features
    )
    # Latitude 40 is outside both plates.
    points = [pygplates.PointOnSphere(40, lon) for lon in range(-10, 10)]

    def num_warnings(begin_time, **kwargs):
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="gplately"):
            ReconstructByTopologies(
                plate_reconstruction, begin_time, begin_time - 1, 1.0, points, **kwargs
            ).reconstruct()
        return len(_uncovered_points_warnings(caplog))

    warning_times = set()
    assert num_warnings(10.0, uncovered_points_warning_times=warning_times) == 1
    assert num_warnings(10.0, uncovered_points_warning_times=warning_times) == 0
    # The same time, other than rounding.
    assert num_warnings(10.0 + 1e-9, uncovered_points_warning_times=warning_times) == 0
    # The gap at another time.
    assert num_warnings(9.0, uncovered_points_warning_times=warning_times) == 1
    assert warning_times == {10.0, 9.0}
    # Reconstructions that don't share the times always warn.
    assert num_warnings(10.0) == 1
    assert num_warnings(10.0) == 1


def _spreading_grid(tmp_path, **kwargs):
    """Gridding, from 11 to 8 Ma, of plates A and B spreading apart (A moves west at 1 degree/Myr) until both end at 9.5 Ma."""
    rotation_model = _rotation_model(
        tmp_path,
        ["1 0.0 90.0 0.0 0.0 0", "1 30.0 90.0 0.0 30.0 0"] + FIXED_TRENCH_ROTATIONS[2:],
    )
    features, _ = _two_plate_model(
        rotation_model, trench_feature_type=pygplates.FeatureType.gpml_mid_ocean_ridge
    )
    plate_a, plate_b = features[-2:]
    for plate in (plate_a, plate_b):
        plate.set_valid_time(30.0, 9.5)
    continent = pygplates.Feature()
    continent.set_reconstruction_plate_id(2)
    continent.set_geometry(pygplates.PolygonOnSphere([(5, 25), (5, 30), (10, 30), (10, 25)]))

    return gplately.TopologySeafloorGrid(
        gplately.PlateReconstruction(rotation_model, topology_features=features),
        max_time=11,
        min_time=8,
        ridge_time_step=1,
        save_directory=str(tmp_path / "grids"),
        grid_spacing=1.0,
        refinement_levels=3,
        continent_polygon_features=[continent],
        nprocs=1,
        **kwargs,
    )


def test_each_gridding_run_warns_once_about_a_gap(tmp_path, caplog):
    grid = _spreading_grid(tmp_path)
    # The initial seed points (covering the globe) meet the gap around the two plates at 11 Ma, and those left meet the gap
    # at 9 Ma (the whole globe, since both plates have ended). The ridge seed points created at 10 Ma also meet the gap at
    # 9 Ma, but that has already been warned about.
    # The second run warns again.
    for _ in range(2):
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger="gplately"):
            grid.reconstruct_by_topologies()
        messages = _uncovered_points_warnings(caplog)
        assert [message.split(":")[0] for message in messages] == [
            "Reconstructing from 11 to 10 Ma",
            "Reconstructing from 9 to 8 Ma",
        ]


def test_arguments_and_methods_of_the_old_algorithm_are_deprecated(tmp_path):
    # Each warns of the line that calls it (Python only shows a DeprecationWarning of a line of the user's script, by default).
    with pytest.warns(DeprecationWarning) as warned:
        grid = _spreading_grid(tmp_path, subduction_collision_parameters=(5.0, 10.0))
        grid.generate(use_topological_model=True)
        grid.reconstruct_by_topological_model()
    for name in (
        "subduction_collision_parameters",
        "use_topological_model",
        "reconstruct_by_topological_model",
    ):
        assert [w.filename for w in warned if name in str(w.message)] == [__file__]


def test_topology_that_cannot_be_rebuilt_deactivates_only_its_points(tmp_path, caplog):
    rotation_model = _rotation_model(tmp_path, FIXED_TRENCH_ROTATIONS)
    features, sections = _two_plate_model(rotation_model)
    # Plate A's western boundary is a multipoint, which resolves, but which GpmlTopologicalSection.create() refuses,
    # so A's boundary can't be rebuilt for the next time.
    multipoint_feature = pygplates.Feature()
    multipoint_feature.set_name("W-multipoint")
    multipoint_feature.set_reconstruction_plate_id(1)
    multipoint_feature.set_valid_time(30.0, 0.0)
    multipoint_feature.set_geometry(
        pygplates.MultiPointOnSphere([(-19.0, -40.0), (0.0, -40.0), (19.0, -40.0)]),
        reverse_reconstruct=(rotation_model, REF_TIME),
    )
    multipoint_section = pygplates.GpmlTopologicalLineSection(
        pygplates.GpmlPropertyDelegate(
            multipoint_feature.get_feature_id(),
            pygplates.PropertyName.gpml_unclassified_geometry,
            pygplates.GmlMultiPoint,
        ),
        False,
    )
    plate_a = _plate_feature(
        "A-with-multipoint",
        1,
        [multipoint_section] + [_section(sections[name]) for name in ("NA", "T", "SA")],
    )
    features = [
        feature for feature in features if feature.get_name() not in ("A", "W")
    ] + [multipoint_feature, plate_a]
    with caplog.at_level(logging.WARNING, logger="gplately"):
        active = _reconstruct(rotation_model, features, LONS)
    # A's points are deactivated (with a warning naming A), rather than the whole reconstruction failing; B's carry on.
    _assert_moved(active, {0.5: 0.5, 5.0: 5.0})
    assert any("A-with-multipoint" in record.getMessage() for record in caplog.records)

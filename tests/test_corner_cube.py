"""Separate passage, projected area and apparent opening angle on eight spheres."""

from fractions import Fraction as F
from itertools import permutations, product
from math import pi, sqrt

import numpy as np
import pytest

from devtools.benchlab.boundary_projection import angular_pattern, projection
from devtools.benchlab.check_shared_faces import check_witness_partitions
from devtools.benchlab.exposed_walls import integrate
from devtools.benchlab.opening_bands import opening_areas
from devtools.benchlab.probe_access_volumes import native_data
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.wall_sections import _interval, _prepare
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.power_cells import topology_certificate
from devtools.reference_validator.verify._interval import _exact, _pi, _sqrt
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.edge_volume import _angle
from devtools.reference_validator.verify.geometry import segment_is_free

B = F(0.175)
A = F(0.188)


def _cube(pm):
    domain = Box(point([-B] * 3), point([B] * 3))
    return Model.from_spheres(
        list(product((-B, B), repeat=3)), [A] * 8, F(pm / 1000), domain=domain
    ).with_center_hull()


def _solid_angle(b, r, order):
    # One eighth of z=b. Split where the diagonal meets the circular arc.
    nodes, weights = np.polynomial.legendre.leggauss(order)
    t, w = (nodes + 1) / 2, weights / 2
    mid = b - r / sqrt(2)
    end = b - sqrt(r * r - b * b)
    x = np.concatenate((mid * t, mid + (end - mid) * t))
    dx = np.concatenate((mid * w, (end - mid) * w))
    limit = np.minimum(x, b - np.sqrt(r * r - (b - x) ** 2))
    y = np.outer(limit, t)
    area = np.outer(dx * limit, w)
    xyz = np.column_stack((np.repeat(x, order), y.ravel(), np.full(y.size, b)))
    omega = b * area.ravel() / np.linalg.norm(xyz, axis=1) ** 3
    directions = np.vstack(
        [
            xyz[:, ids] * signs
            for ids in permutations(range(3))
            for signs in product((-1, 1), repeat=3)
        ]
    )
    return (
        48 * omega.sum() / (4 * pi),
        *angular_pattern(directions, np.tile(omega, 48)),
    )


def _face_area(radius):
    h = _sqrt(radius**2 - B**2, 256)
    lens = _exact(radius**2) * _angle(h / _exact(B), 256) - _exact(B) * h
    return _exact(4 * B**2) - _pi(60) * _exact(radius**2) + _exact(4) * lens


def test_a_disk_with_less_area_than_the_physical_hole_can_still_be_blocked():
    model = _cube(60)
    hole = _face_area(A)
    assert hole.lower > (_pi(60) * _exact(model.probe**2)).upper
    assert float(hole.lower * 100) == pytest.approx(1.62603427)
    assert 2 * B**2 < (A + model.probe) ** 2 < 3 * B**2
    assert not segment_is_free(model, point([0] * 3), point([0, 0, B]))


@pytest.mark.parametrize(
    'pm,visible',
    [
        (10, 0.15481554),
        (20, 0.09899560),
        (30, 0.05529066),
        (40, 0.02409457),
        (50, 0.00567323),
        (55, 0.00126277),
        (59, 0.00001482),
        (60, 0),
        (120, 0),
    ],
)
def test_eight_corner_spheres(pm, visible):
    model = _cube(pm)
    radius = A + model.probe
    expected = int(radius**2 < 3 * B**2)
    windows = 6 if radius**2 < 2 * B**2 else 0
    checker = CheckedTopology(model, topology_certificate(model))
    assert checker.result['n_components'] == expected
    assert checker.result['n_boundary_patches'] == windows
    data = native_data(model, backend='python')
    graph = data.dfn.region_graph
    assert len(graph['components']) == expected and len(graph['openings']) == windows
    check_witness_partitions(graph, checker)
    assert segment_is_free(model, point([0] * 3), point([0, 0, B])) == bool(windows)
    if not windows:
        assert not visible
        return
    # Four disk sectors minus the four half lenses on one face.
    circle = _pi(60)
    face = _face_area(radius)
    wall = circle * _exact(4 * radius * (3 * B - 2 * radius))
    rows = opening_areas(model, graph, 'z')
    assert all(agree(row['total'], face) for row in rows.values())
    whole = integrate(model)[0]
    assert agree(wall, whole['wall']) and agree(face * _exact(6), whole['hull'])
    # Each line parallel to z that meets free volume has two boundary hits.
    total = _exact(2) * (_exact(4 * B**2) - circle * _exact(radius**2 - B**2))
    projected = projection(model, _prepare(model, data), (0, 0, 1))
    assert agree(_interval(projected['hull_nm2']), face * _exact(2))
    assert agree(_interval(projected['wall_nm2']), total - face * _exact(2))
    sample = _solid_angle(float(B), float(radius), 20)
    assert sample == pytest.approx(_solid_angle(float(B), float(radius), 14), abs=1e-10)
    angle, first, second, fourth = sample
    assert angle == pytest.approx(visible, abs=1e-8)
    assert first < 1e-12 and second < 1e-12
    assert 0.4 < fourth < sqrt(7 / 12)
    disk = face / (circle * _exact(model.probe**2))
    assert disk.lower > 1 if pm <= 30 else disk.upper < 1
    print(
        pm,
        'pm (W%, Wz%, H/disk, visible%, degree 4)',
        *[
            round(float(v), 7)
            for v in (
                100 * (wall / (wall + _exact(6) * face)).lower,
                100 * F(projected['fraction'][0]),
                disk.lower,
                100 * angle,
                fourth,
            )
        ],
    )

"""Check continuous paired wall coverage and independent free-volume bounds."""

import gzip
import json
from fractions import Fraction as F
from math import pi, sqrt

import pytest

from devtools.benchlab.opposing_walls import CASE
from devtools.benchlab.wall_extent import free_volume, paired_bands
from devtools.reference_validator.model import Box, Model, point


def test_staggered_walls_with_identical_area_supply_no_paired_length():
    hull = Box(point((0, -4, -1)), point((10, 4, 1)))
    bands = [(-F(1, 2), F(1, 2))]
    course = [(F(0), F(0)), (F(10), F(0))]
    outputs = []
    for right_x in (2, 8):
        model = Model.from_spheres(
            [(2, -2, 0), (right_x, 2, 0)], [F(3, 4)] * 2, F(1, 4), domain=hull
        )
        row = paired_bands(model, course, bands, F(3))[0]
        outputs.append([float(F(value)) for value in row['paired_length_nm']])

    assert outputs[0] == pytest.approx([sqrt(3), 2])
    assert outputs[1] == [0, 0]


def test_subdivision_brackets_the_free_volume_of_a_spherical_octant():
    pitch = F(3, 8)
    hull = Box(point((0, 0, 0)), point([pitch] * 3))
    model = Model.from_spheres([(0, 0, 0)], [pitch], 0, domain=hull)
    coarse, fine = free_volume(model, 2), free_volume(model, 5)
    expected = float(pitch**3) * (1 - pi / 6)
    assert coarse[0] < fine[0] < expected < fine[1] < coarse[1]


def test_archived_extent_and_volume_evidence():
    with gzip.open(CASE / 'wall_extent_v1.json.gz', 'rt') as stream:
        panel = json.load(stream)
    for shallow, deep in zip(
        panel['walls']['shallow'], panel['walls']['deep'], strict=True
    ):
        a = [float(F(x)) for x in shallow['projected_support_nm2']]
        b = [float(F(x)) for x in deep['projected_support_nm2']]
        assert 0 <= a[0] <= a[1] and 0 <= b[0] <= b[1]
        if F(shallow['reach_nm']) == 3 * F(shallow['probe_nm']):
            assert 0 < a[0] <= a[1] < b[0] <= b[1]

    by_radius = {row['probe_angstrom']: row for row in panel['deep_volumes']}
    assert by_radius[1.4]['open_components'] == 1
    assert by_radius[1.4]['model_sha256'] == panel['walls']['deep'][0]['model_sha256']
    assert by_radius[1.4]['enclosed_nm3'] == [0, 0]
    assert by_radius[5.85]['open_components'] == 1
    assert by_radius[5.85]['enclosed_components'] == 3
    for r in (5.851, 6):
        row = by_radius[r]
        lo, hi = [float(F(x)) for x in row['independent_fit_nm3']]
        assert 0 < lo <= row['enclosed_nm3'][0] <= row['enclosed_nm3'][1] <= hi
        assert row['open_components'] == 0
        assert 0 < row['enclosed_fraction'][0] <= row['enclosed_fraction'][1] < 1

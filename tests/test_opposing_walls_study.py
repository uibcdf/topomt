"""Contrast paired walls and a compact well at matched transverse depth."""

import json
from fractions import Fraction as F

import numpy as np
import pytest

from devtools.benchlab.opposing_walls import (
    CASE,
    facing_projection,
    fixture_pair,
    orientation,
    paired_area,
)


def test_opposite_normals_on_the_same_side_do_not_supply_a_second_wall():
    areas = np.ones(2)
    signed_normals = np.array([1.0, -1.0])
    assert facing_projection(np.array([-1.0, -1.0]), signed_normals, areas) == (1, 0)
    assert facing_projection(np.array([-1.0, 1.0]), signed_normals, areas) == (1, 1)


def test_two_orthogonal_wall_pairs_have_no_preferred_axis():
    normals = np.array([[1, 0], [-1, 0], [0, 1], [0, -1]], dtype=float)
    assert orientation(normals, np.ones(4)) == pytest.approx((2, 2, 0))
    assert orientation(normals[:2], np.ones(2)) == pytest.approx((2, 0, 1))
    assert orientation(normals[:2], np.array([2, 1])) == pytest.approx((3, 0, 1))


def test_wall_pair_has_positive_continuous_transverse_support():
    well, trench = fixture_pair()
    np.testing.assert_array_equal(well[well[:, 0] == 0], trench[trench[:, 0] == 0])
    assert paired_area(trench) == F('136.8')


def test_saved_study_requires_shape_and_escape_evidence():
    result = json.loads((CASE / 'opposing_walls_v1.json').read_text())
    well, trench = (result['matched'][key] for key in ('well', 'trench'))
    assert well['depth_angstrom'] == pytest.approx(trench['depth_angstrom'])
    assert well['width_angstrom'] == pytest.approx(trench['width_angstrom'])
    assert well['fine']['anisotropy'] < 0.01
    assert trench['fine']['anisotropy'] > 0.5
    assert abs(trench['fine']['anisotropy'] - trench['coarse']['anisotropy']) < 0.02

    cuts = result['section_panels']
    for shallow, deep in zip(cuts['shallow'], cuts['deep'], strict=True):
        assert shallow['probe_nm'] == deep['probe_nm']
        for a, b in zip(shallow['stations'], deep['stations'], strict=True):
            assert a['depth_over_width'] < b['depth_over_width']
            assert min(a['projection_ratio'], b['projection_ratio']) > 1.25
            assert (
                min(
                    *a['inward_projection_angstrom2'], *b['inward_projection_angstrom2']
                )
                > 0
            )

    escape = result['deep_escape']
    assert F(escape['roof_distance2_nm2']) == F(153, 256)
    assert F(escape['fit_distance2_nm2']) == F(81, 128)
    assert [s['access'] for s in escape['public']] == [
        'open',
        'open',
        'enclosed',
        'enclosed',
        'excluded',
    ]
    assert escape['public'][3]['feature_type'] == 'void'
    assert escape['fit_limit_nm'] / escape['escape_limit_nm'] == pytest.approx(
        escape['compatibility_occlusion']
    )
    visible_lo, visible_hi = map(F, result['covered_frame_x_interval_nm'])
    assert -F('0.8') < visible_lo < 0 < visible_hi

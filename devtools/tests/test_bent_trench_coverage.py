from fractions import Fraction as F

import numpy as np

from devtools.benchlab import bent_trench_coverage as coverage
from devtools.benchlab.asymmetric_chamber import _read


def test_floor_and_column_bounds_in_empty_and_filled_squares():
    floor, column, area = coverage.square_bounds((0, 0), (), (0, 4, 8), (0, 4, 8), 8)
    assert np.all(floor[0] == 0) and np.all(floor[1] == 32)
    assert np.all(column[0] > 8**2) and np.all(column[1] > 8**2)
    assert np.all(area == 16)
    occupied = ((0, 0), (0, 1), (1, 0), (1, 1))
    floor, column, area = coverage.square_bounds(
        (0, 0), occupied, (0, 1, 2, 4, 8), (0, 4, 8), 8
    )
    volume, roof = coverage.square_weights(floor, column, area, 8)
    assert not np.any(volume) and not np.any(roof)


def test_periodic_vertical_intervals_and_clipping():
    length = coverage.vertical_prefix(
        np.array([0, 2, 4, 5, 8, 15, 32]), np.array([2] * 7), 8
    )
    assert length.tolist() == [0, 0, 2, 3, 4, 8, 16]


def test_partition_keeps_intersection_and_remainder_separate():
    assert [coverage.kind(i, j) for i, j in ((1, 0), (2, 1), (1, 1), (0, 2))] == [
        'cleft_only',
        'groove_only',
        'overlap',
        'outside',
    ]
    assert coverage.share((F(2), F(3)), (F(9), F(10))) == (F(1, 5), F(1, 3))


def test_axis_plane_uses_the_coefficient_when_reading_its_position():
    assert coverage.axis_plane({'normal': [3, 0, 0], 'offset_nm': '-13/8'}) == (
        0,
        F(-13, 24),
    )
    assert coverage.axis_plane({'normal': [0, 2, 0], 'offset_nm': '47/12'}) == (
        1,
        F(47, 24),
    )


def test_frozen_coverage_closes_the_balance_without_promoting_overlap():
    archive = _read(
        coverage.CASE / 'coverage_v1.json.gz',
        'cd2793ef4e5766448e89397caa1774cf19b0a4bd8555bb5b681d958261bbea87',
    )
    assert archive['course_sha256'] == coverage.COURSE
    public = archive['public']
    ref_volume = archive['reference']['volume_nm3']
    total = tuple(map(F, public['total_nm3']))
    assert coverage._checked(total, ref_volume['total'])
    assert coverage._checked(
        tuple(map(F, public['opening_nm2'])),
        archive['reference']['opening_nm2']['total'],
    )
    for sector, bounds in public['volume_sectors_nm3'].items():
        assert coverage._checked(tuple(map(F, bounds)), ref_volume['sectors'][sector])
    for band, bounds in public['volume_shares'].items():
        assert coverage._checked(tuple(map(F, bounds)), ref_volume['shares'][band])
    sums = [
        sum(F(bounds[i]) for bounds in public['volume_measures_nm3'].values())
        for i in (0, 1)
    ]
    assert max(sums[0], total[0]) <= min(sums[1], total[1])
    assert F(public['volume_shares']['outside'][0]) > F(1, 5)
    assert F(public['volume_shares']['overlap'][0]) > F(3, 50)
    assert F(public['volume_sectors_nm3']['0,1'][0]) > 0
    assert F(public['volume_sectors_nm3']['1,2'][0]) > 0
    assert '1,2' not in public['opening_sectors']

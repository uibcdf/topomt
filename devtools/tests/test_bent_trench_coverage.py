from fractions import Fraction as F

import numpy as np

from devtools.benchlab import bent_trench_coverage as coverage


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

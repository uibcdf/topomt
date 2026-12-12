"""Analytic controls for bounded free areas on planar DFN supports."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import crossing_area as study
from devtools.reference_validator.verify._interval import _exact, _pi, _sqrt
from topomt.dfnd.core.probe_regions import ProbeAtlas


def _areas(atlas, points):
    return list(
        study.areas(
            atlas, tuple(tuple(x * atlas.scale for x in p) for p in points)
        ).values()
    )


SQUARE = [(-1, -1, 0), (1, -1, 0), (1, 1, 0), (-1, 1, 0)]


@pytest.mark.parametrize('height', [0, F(1, 4), F(1, 2), F(3, 4)])
def test_circle_cut_in_a_square_and_tangent_points(height):
    atlas = ProbeAtlas([(0, 0, height)], [F(1, 2)], 0)
    (area,) = _areas(atlas, SQUARE)
    expected = _exact(4) - _pi(55) * _exact(max(F(0), F(1, 4) - height**2))
    assert study.agree(area, expected)
    assert area.upper - area.lower < F(1, 10**25)


def test_disk_splits_a_square_into_four_equal_corners():
    atlas = ProbeAtlas([(0, 0, 0)], [1], 0)
    parts = _areas(atlas, SQUARE)
    assert len(parts) == 4
    for part in parts:
        assert study.agree(part, _exact(1) - _pi(55) / _exact(4))


def test_coplanar_bisector_and_tilted_triangle():
    # Tied sites have the same disk on this plane and must count once.
    atlas = ProbeAtlas([(0, 0, F(1, 2)), (0, 0, F(-1, 2))], [1, 1], 0)
    (area,) = _areas(atlas, SQUARE)
    assert study.agree(area, _exact(4) - _pi(55) * _exact(F(3, 4)))
    far = ProbeAtlas([(4, 3, 2)], [1], 0)
    a, b, c = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    for face in ((a, b, c), (b, a, c)):
        (part,) = _areas(far, face)
        assert study.agree(part, _sqrt(F(3), 128) / _exact(2))


def test_opposite_diagonals_partition_the_same_free_square():
    atlas = ProbeAtlas([(0, 0, 0)], [F(1, 2)], 0)
    a, b, c, d = SQUARE
    for half in [(a, b, c), (c, d, a), (b, c, d), (d, a, b)]:
        total = study._sum(_areas(atlas, half))
        assert study.agree(total, _exact(2) - _pi(55) / _exact(8))
    for i, p in enumerate(SQUARE):
        (overlap,) = _areas(atlas, [(0, 0, 0), p, SQUARE[(i + 1) % 4]])
        assert study.agree(overlap, _exact(1) - _pi(55) / _exact(16))

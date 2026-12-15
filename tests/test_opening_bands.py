"""A true aperture area can cross a strip boundary or lie entirely on it."""

from fractions import Fraction as F

import pytest

from devtools.benchlab.opening_bands import slices
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.regional_volumes import agree
from devtools.reference_validator.model import point
from devtools.reference_validator.verify._interval import _exact, _pi, _sqrt


def _bands(vertices, axis, shift=0, weight=0):
    a, b, c, d = map(point, vertices)
    return slices(
        [
            ((a, b, c), point((0, 0, 0)), F(weight)),
            ((c, d, a), point((0, 0, 0)), F(weight)),
        ],
        axis,
        F(shift),
    )


def test_band_edges_and_disk_area_are_additive():
    # A 6 by 6 angstrom square with a circular obstacle of radius 1 A.
    r = F(3, 10)
    vertices = [(-r, -r, 0), (r, -r, 0), (r, r, 0), (-r, r, 0)]
    bands = _bands(vertices, 0, weight=F(1, 100))
    assert sorted(bands) == [-1, 0, 1]
    assert agree(bands[0], _exact(F(18, 100)) - _pi(50) * _exact(F(1, 100)))
    assert agree(bands[-1], _exact(F(9, 100)))
    assert agree(bands[-1], bands[1])
    shifted = _bands(vertices, 0, F(3, 20), F(1, 100))
    assert sorted(shifted) == [-1, 0]
    assert agree(shifted[-1], shifted[0])
    assert agree(_sum(shifted.values()), _sum(bands.values()))


def test_plane_on_cut_is_counted_once_and_tilt_keeps_the_true_area():
    s = F(3, 20)
    face = [(s, 0, 0), (s, 1, 0), (s, 1, 1), (s, 0, 1)]
    assert _bands(face, 0) == {1: _exact(1)}
    tilted = [(s + y, y, z) for _, y, z in face]
    assert agree(_sum(_bands(tilted, 0).values()), _sqrt(F(2), 150))
    with pytest.raises(ValueError, match='axis'):
        _bands(face, 3)

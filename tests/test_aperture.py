"""Analytic controls for connected transverse moments in arbitrary planes."""

from fractions import Fraction as F

import pytest

from devtools.benchlab.aperture import Sections
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify._interval import _exact, _pi, _sqrt


def setup_cut(center, radius, bounds=(1, 1, 1)):
    box = Box(point([-x for x in bounds]), point(bounds))
    model = Model.from_spheres([center], [F(radius)], F(0), domain=box)
    return Sections(model)


def check(value, expected):
    assert value.lower <= expected.upper and value.upper >= expected.lower
    assert value.upper - value.lower < F(1, 10**12)


@pytest.mark.parametrize('sign', [-1, 1])
def test_tilted_rectangle_and_station_inside_it(sign):
    model = setup_cut((0, 0, 1), F(1, 4), (1, 2, 1))
    p = point((F(1, 4), 0, F(-1, 4)))
    cut = model.cut(p, (sign, 0, sign))
    assert cut.selected == 0
    (part,) = cut.parts
    check(part.area, _sqrt(F(128), 192))
    check(cut.disk, _sqrt(F(9, 8), 192))
    for coord in part.centroid:
        check(coord, _exact(0))
    for width, var in zip(part.widths, [F(2, 3), F(4, 3)]):
        check(width, _exact(4) * _sqrt(var, 192))
    assert part.centroid_state == 'inside'
    with pytest.raises(ValueError):
        cut.locate(point((0, 0, 1)))
    with pytest.raises(ValueError):
        cut.locate(point((2, 0, -2)))


def test_off_center_disk_has_expected_moments_even_when_centroid_is_blocked():
    model = setup_cut((F(1, 8), 0, 0), F(1, 2))
    cut = model.cut(point((0, 0, 0)), (0, 0, 1))
    assert cut.selected is None and cut.disk is None
    (part,) = cut.parts
    assert part.centroid_state == 'blocked'
    removed = _pi(64) / _exact(4)
    area = _exact(4) - removed
    center = (_exact(0) - removed) / (_exact(8) * area)
    yy = (_exact(F(4, 3)) - removed / _exact(16)) / area
    xx = yy - removed / (_exact(64) * area) - center.square()
    check(part.area, area)
    check(part.centroid[0], center)
    check(part.centroid[1], _exact(0))
    for w, v in zip(part.widths, (xx, yy)):
        check(w.square(), _exact(16) * v)


def test_corner_pieces_never_pool_and_station_disk_is_wall_limited():
    model = setup_cut((0, 0, 0), 1)
    p = point((F(7, 8), F(7, 8), 0))
    cut = model.cut(p, (0, 0, 1))
    assert len(cut.parts) == 4 and cut.selected == cut.locate(p)
    assert cut.locate(point((0, 1, 0))) is None
    check(cut.disk, _exact(F(1, 8)))
    for part in cut.parts:
        check(part.area, _exact(1) - _pi(64) / _exact(4))
        assert part.centroid_state == 'inside'
    other = cut.locate(point((-1, 1, 0)))
    assert other is not None and other != cut.selected
    assert cut.parts[other].centroid[0].upper < 0


def test_empty_and_degenerate_sections():
    model = setup_cut((0, 0, 0), 2)
    cut = model.cut(point((0, 0, 0)), (0, 1, 0))
    assert not cut.parts and cut.selected is None
    with pytest.raises(ValueError):
        model.cut(point((0, 0, 0)), (0, 0, 0))
    with pytest.raises(ValueError):
        model.cut(point((1, 1, 1)), (1, 1, 1))


def test_diagonal_offset_changes_the_principal_axes():
    solver = setup_cut((F(1, 8), F(1, 8), 0), F(1, 2))
    (part,) = solver.cut(point((0, 0, 0)), (0, 0, 1)).parts
    removed = _pi(64) / _exact(4)
    area = _exact(4) - removed
    transverse = (_exact(F(4, 3)) - removed / _exact(16)) / area
    diagonal = transverse - _exact(F(1, 8)) * removed / area.square()
    for width, variance in zip(part.widths, (diagonal, transverse)):
        check(width.square(), _exact(16) * variance)

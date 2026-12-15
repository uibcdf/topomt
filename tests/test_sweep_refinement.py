"""Control the error from enclosing continuously many admissible centers."""

from fractions import Fraction as F

import pytest

from devtools.benchlab.shore_bounds import _checked_local, _region_labels
from devtools.benchlab.swept_union import _measure, _precision, _refine
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify._interval import _exact, _pi
from devtools.reference_validator.verify.geometry import point_is_free


def _octant():
    origin = point((0, 0, 0))
    box = Box(origin, point((2, 2, 2)))
    model = Model.from_spheres([origin], [1], F(1, 2), domain=box)
    partition = _checked_local(model, box)
    _, labels = _region_labels(partition, {7: box.upper})
    (cell,) = partition[3]
    return model, cell, labels


def _samples(source):
    yield from source.inner
    for child in source.children:
        yield from _samples(child)


def test_clipped_power_cell_keeps_the_two_sides_of_a_barrier_separate():
    h = F(1, 4)
    box = Box(point((-2, -h, -h)), point((2, h, h)))
    model = Model.from_spheres([point((0, 0, 0))], [1], F(1, 2), domain=box)
    partition = _checked_local(model, box)
    _, labels = _region_labels(partition, {-1: box.lower, 1: box.upper})
    (cell,) = partition[3]
    for side in (-1, 1):
        cloud = _refine(cell, model.atoms[0], model.probe, labels, side, 3)
        assert cloud.children
        assert any(x not in cloud.inner for x in _samples(cloud))
        assert all(side * x[0] > 1 and point_is_free(model, x) for x in _samples(cloud))
        opposite = [point((-2 * side, y, z)) for y, z in ((h, h), (h, -h), (-h, -h))]
        result = _measure(opposite, model.probe, ([cloud], []), depth=0)
        assert result['union'] == _exact(0)


@pytest.mark.parametrize('volume', [False, True])
def test_refine_centers_with_fixed_target_on_a_spherical_octant(volume):
    model, cell, labels = _octant()
    # For centers in [0,2]^3 the swept points within the box have norm
    # strictly greater than one. Both supports contain the entire cut.
    vertices = [
        point(x)
        for x in ((0, 0, 0), (2, 0, 0), (0, 0, 2) if volume else (2, 2, 0), (0, 2, 0))
    ]
    pi = _pi(24)
    exact = _exact(F(4, 3)) - pi / _exact(6) if volume else _exact(4) - pi / _exact(4)
    previous = None
    for level in (0, 3, 6):
        source = _refine(cell, model.atoms[0], model.probe, labels, 7, level)
        assert all(point_is_free(model, x) for x in _samples(source))
        value = _measure(
            vertices,
            model.probe,
            ([source], []),
            volume=volume,
            depth=12 if volume else 9,
        )['union']
        assert value.lower <= exact.lower <= exact.upper <= value.upper
        if previous is not None:
            assert previous.lower <= value.lower and value.upper <= previous.upper
            assert value.upper - value.lower < previous.upper - previous.lower
        previous = value
    assert _precision(value, F(1, 100))['status'] == 'unresolved'
    assert _precision(value, F(2, 5))['status'] == 'met'


def test_requested_precision_is_explicit_and_inclusive():
    model, cell, labels = _octant()
    with pytest.raises(ValueError, match='source depth'):
        _refine(cell, model.atoms[0], model.probe, labels, 7, 99)
    with pytest.raises(ValueError, match='width'):
        _precision(_exact(0), F(-1))
    assert _precision(_exact(0), F(0))['status'] == 'met'

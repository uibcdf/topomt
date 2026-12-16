"""A true aperture area can cross a strip boundary or lie entirely on it."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import opening_bands as study
from devtools.benchlab.opening_bands import slices
from devtools.benchlab.probe_access_volumes import _sum, native_data
from devtools.benchlab.regional_volumes import agree
from devtools.reference_validator.model import point
from devtools.reference_validator.verify._interval import _exact, _Interval, _pi, _sqrt
from tests.test_wall_sections import _cube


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


@pytest.mark.parametrize('slope', [0, 1])
def test_cut_near_a_vertex_retains_a_strictly_positive_free_sliver(slope):
    # A reduced version of the lattice cut at x = -4.5 angstroms.
    delta, cut, span = F(1, 2**54), F(-9, 20), F(1, 5)
    corners = [(cut - delta, F()), (cut + span, -delta), (cut + span, F())]
    tri = tuple(point((x, F(1, 4) + y, slope * y)) for x, y in corners)
    center = point((-1, 0, 0))
    # The whole triangle lies beyond the sphere, including the cut piece.
    total = _exact((span + delta) * delta / 2) * _sqrt(F(1 + slope**2), 192)
    tip = total * _exact((delta / (span + delta)) ** 2)
    for vertices in (tri, tri[::-1]):
        bands = slices([(vertices, center, F(1, 16))], 0, F())
        assert bands[-2].lower > 0
        assert agree(bands[-2], tip)
        assert agree(bands[-1], total - tip)
        assert agree(_sum(bands.values()), total)


def test_an_interior_disk_is_detected_even_if_every_vertex_is_free():
    # The inscribed disk is tangent to the three sides of a 3–4–5 triangle.
    tri = tuple(map(point, [(-1, -1, 0), (3, -1, 0), (-1, 2, 0)]))
    actual = slices([(tri, point((0, 0, 0)), F(1))], 2, F())
    assert agree(actual[0], _exact(6) - _pi(55))


def test_unresolved_band_keeps_its_interval_and_widest_fragment(monkeypatch):
    tri = tuple(map(point, [(0, 0, 0), (1, 0, 0), (0, 1, 0)]))
    part = (tri, point((0, 0, 0)), F(1, 4))
    wide = _Interval(F(-1, 10**8), F(1, 10**8))
    monkeypatch.setattr(study, '_triangle', lambda *args: wide)
    with pytest.raises(ArithmeticError, match='Unresolved surface area') as err:
        slices([part], 2, F())
    note = err.value.__notes__[0]
    for value in ('axis=z', 'shift=0', 'band=0', str(wide), str(tri)):
        assert value in note


def test_failed_opening_reports_the_exact_model_and_owner(monkeypatch):
    model = _cube(F(2))
    graph = native_data(model, backend='python').dfn.region_graph
    (opening,) = graph['openings']

    def unresolved(*args):
        raise ArithmeticError('Unresolved surface area')

    monkeypatch.setattr(study, 'slices', unresolved)
    with pytest.raises(ArithmeticError, match='Unresolved surface area') as err:
        study.opening_areas(model, graph, 'x')
    assert err.value.__notes__ == [f'opening={opening["id"]}, model={model.digest}']

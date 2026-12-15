"""Analytic wall, aperture and volume controls on a closed hull."""

from dataclasses import replace
from fractions import Fraction as F
from itertools import product

import pytest

from devtools.benchlab.exposed_walls import integrate
from devtools.benchlab.opening_bands import opening_areas
from devtools.benchlab.probe_access_volumes import _sum, native_data
from devtools.benchlab.regional_volumes import agree
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.verify._interval import _exact, _pi, _sqrt
from devtools.reference_validator.verify.edge_volume import _angle


def _control(coords, radius):
    atoms = tuple(Atom(10 + i, point(p), radius) for i, p in enumerate(coords))
    box = Box(point((-2, -2, -2)), point((2, 2, 2)))
    return Model(atoms, F(0), box, '0' * 64).with_center_hull()


def test_four_equal_sectors_and_integrated_wall_reproduce_volume_loss():
    # A regular tetrahedron in rational coordinates. Every expanded sphere
    # intersects the hull in one complete sector throughout this interval.
    model = _control([(1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1)], F(1, 2))
    omega = _exact(3) * _angle(_sqrt(F(8), 256), 256) - _pi(64)
    areas, volumes = [], []
    for probe in [F(0), F(1, 4), F(1, 2)]:
        row = integrate(replace(model, probe=probe))[0]
        assert set(row['walls']) == set(range(10, 14))
        expected = omega * _exact((F(1, 2) + probe) ** 2)
        assert all(agree(area, expected) for area in row['walls'].values())
        areas.append(_sum(row['walls'].values()))
        volumes.append(row['raw'][0])
    # Simpson's rule is exact for a quadratic wall area.
    integral = (areas[0] + _exact(4) * areas[1] + areas[2]) / _exact(12)
    assert agree(integral, volumes[0] - volumes[2])
    # A sector's area scales with the square of its radius. The ideal
    # 5.3 Å-edge control has a 2.5 Å expanded radius below half the edge.
    assert float(areas[2].lower) * 2.5**2 == pytest.approx(13.78214, abs=5e-6)
    smaller = replace(model.atoms[0], radius=F(21, 25))
    mixed = integrate(
        replace(
            model, atoms=(smaller, *(replace(a, radius=F(1)) for a in model.atoms[1:]))
        )
    )[0]
    assert agree(
        mixed['walls'][10] / mixed['wall'], _exact(F(21**2, 21**2 + 3 * 25**2))
    )


@pytest.mark.parametrize('r', [F(1), F(2), F(21, 10)])
def test_cube_octants_remove_three_quarter_caps_per_vertex_after_overlap(r):
    row = integrate(_control(product((-2, 2), repeat=3), r))[0]
    h = max(F(), r - 2)
    expected = _pi(64) * _exact((r * r - 3 * r * h) / 2)
    for area in row['walls'].values():
        assert agree(area, expected)
    occupied = _pi(64) * _exact(8 * (r**3 / 6 - h**2 * (3 * r - h) / 4))
    assert agree(row['raw'][0], _exact(64) - occupied)
    if r <= 2:
        assert agree(row['hull'], _exact(96) - _pi(64) * _exact(6 * r * r))


def test_wall_ownership_requires_distinct_centers_and_positive_expanded_radii():
    coords = list(product((-2, 2), repeat=3))
    model = _control(coords, F(0))
    with pytest.raises(ValueError, match='positive'):
        integrate(model)
    with pytest.raises(ValueError, match='distinct'):
        integrate(_control([*coords, coords[0]], F(1)))


def test_whole_cube_free_boundary_agrees_with_the_strict_opening():
    model = replace(_control(product((-2, 2), repeat=3), F(1, 2)), probe=F(1, 2))
    data = native_data(model, backend='python')
    graph = data.dfn.region_graph
    assert graph is not None
    (opening,) = opening_areas(model, graph, 'xy').values()
    (row,) = integrate(model, data).values()
    assert agree(opening['total'], row['hull'])
    assert agree(opening['total'], _exact(96) - _pi(64) * _exact(6))
    assert agree(row['wall'], _pi(64) * _exact(4))
    with pytest.raises(ValueError, match='Unowned'):
        opening_areas(model, dict(graph, openings=[]), 'xy')

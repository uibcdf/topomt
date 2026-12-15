"""Check that clipped cells cover all boundary edges and reject omissions."""

from fractions import Fraction as F
from itertools import product

import pytest

from devtools.benchlab import helical_clipped as clipped
from devtools.benchlab.helical_paths import Sites
from devtools.reference_validator.model import Box, Model, point


def cube():
    pts = list(product((-1, 1), repeat=3))
    return Model.from_spheres(
        pts, [F(1, 4)] * 8, F(1, 2), domain=Box(point(pts[0]), point(pts[-1]))
    )


def test_cube_recovers_clipped_edge_stations_and_the_exact_cut():
    sites = Sites(cube())
    points, edges, supports = clipped.skeleton(sites)
    assert len(points) == 27 and len(edges) == 54 and len(supports) == 8
    assert point((0, 0, 0)) in points
    left = {p for p, x in enumerate(points) if x[0] == -1}
    right = {p for p, x in enumerate(points) if x[0] == 1}
    result = clipped.boundary_limit(sites, points, edges, left, right)
    assert F(result['upper']['d2_nm2']) == 2
    assert set(result['side']).isdisjoint(right)


def test_omitting_a_required_station_or_plane_is_detected():
    model = cube()
    forms = clipped._power_forms(model)
    atom = model.atoms[0]
    pts = tuple(sorted(map(point, product((-1, 0), repeat=3))))
    result = clipped.check_cell(model, atom, forms, pts)
    assert len(result[1]) == 12
    with pytest.raises(ValueError):
        clipped.check_cell(model, atom, forms, pts[1:])
    with pytest.raises(ValueError):
        clipped.check_cell(model, atom, forms, tuple(model.domain.vertices))

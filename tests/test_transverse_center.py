"""Bound a transverse aperture and keep deformations in the same passage."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import transverse_center as center
from devtools.reference_validator.model import Atom, Box, Model, point
from devtools.reference_validator.verify.geometry import _squared, segment_is_free


def _box(sites, limits=(-1, 1), probe=F(1, 10)):
    domain = Box(point((limits[0], -1, -1)), point((limits[1], 1, 1)))
    atoms = tuple(Atom(i, point(p), F(r)) for i, (p, r) in enumerate(sites))
    return Model(atoms, probe, domain, '0' * 64)


def _square():
    return _box([((x, y, 0), F(1, 2)) for x in (-1, 1) for y in (-1, 1)])


def test_bound_displaced_seed_and_reversed_secant():
    model = _square()
    seed = point((F(1, 4), 0, 0))
    row = center.station(model, seed, (0, 0, 1), half=F(2))
    assert row == center.station(model, seed, (0, 0, -1), half=F(2))
    lo, hi = map(F, row['bounds_nm'])
    assert row['resolved'] and row['perimeter_closed'] and row['connected']
    assert (lo + F(1, 2)) ** 2 <= 2 <= (hi + F(1, 2)) ** 2
    assert hi - lo <= F(1, 10000)
    assert _squared(center.coordinates(row), point((0, 0, 0))) < F(1, 1000) ** 2
    assert row['possible_cells']


def test_an_unresolved_window_or_budget_cannot_qualify_an_optimum():
    model = _square()
    seed = point((0, 0, 0))
    local = center.station(model, seed, (0, 0, 1), half=F(1, 2))
    assert not local['perimeter_closed'] and not local['resolved']
    spent = center.station(model, seed, (0, 0, 1), half=F(2), budget=0)
    assert not spent['resolved'] and spent['splits'] == 0
    assert F(spent['bounds_nm'][1]) > 1
    for p, n in [((0, 0, 0), (0, 0, 0)), ((1, 1, 0), (0, 0, 1))]:
        with pytest.raises(ValueError):
            center.station(model, p, n)


def test_a_larger_disconnected_lobe_must_not_steal_the_seed():
    model = _box([((0, 0, 0), 1)], limits=(-2, 3))
    row = center.station(model, (-F(3, 2), 0, 0), (0, 0, 1), half=F(5))
    assert row['perimeter_closed'] and not row['connected']
    assert not row['resolved']
    lo, hi = map(F, row['bounds_nm'])
    assert lo <= F(1, 2) and hi >= 2


def test_tied_lobes_are_retained_in_outer_cover():
    model = _box([((0, 0, 0), F(1, 3))])
    row = center.station(model, (F(1, 2), 0, 0), (0, 0, 1), half=F(2))
    # None of the four equal, farthest corners can be discarded.
    for x in (F(-3, 4), F(1, 4)):
        for y in (F(-1, 2), F(1, 2)):
            assert any(
                abs(i - y * center.GRID) <= h and abs(j + x * center.GRID) <= h
                for i, j, h in row['possible_cells']
            )


def test_strip_interior_and_strict_contact_matter():
    model = _box([((0, 0, 0), F(1, 10))])
    a, b = point((-1, 0, 0)), point((1, 0, 0))
    before = [a, point((0, -1, 0)), b]
    after = [a, point((0, 1, 0)), b]
    for path in (before, after):
        assert all(segment_is_free(model, x, y) for x, y in zip(path, path[1:]))
    assert not center.strip_is_free(model, before, after)
    assert center.strip_is_free(model, before, before)
    # The projected center is strictly inside. Every edge clears.
    tri = [point((x, y, F(1, 5))) for x, y in ((-1, -1), (1, -1), (0, 1))]
    assert all(segment_is_free(model, p, q) for p, q in zip(tri, tri[1:] + tri[:1]))
    assert not center.triangle_is_free(model, *tri)
    shifted = [point((x, y, z + F(1, 2**100))) for x, y, z in tri]
    assert center.triangle_is_free(model, *shifted)
    with pytest.raises(ValueError):
        center.strip_is_free(model, before, after[:-1])


def test_oblique_rectangle_bounds_contain_all_corners_with_mixed_radii():
    from itertools import product

    from devtools.reference_validator.verify.polytope import _dot

    model = _box([((0, 1, 0), F(1, 3)), ((0, -1, 0), F(1, 5)), ((1, 0, 0), F(1, 4))])
    w = center._Window(model, point((0, 0, 0)), (1, 3, -4), F(1, 4))
    assert _dot(w.u, w.v) == _dot(w.u, w.normal) == _dot(w.v, w.normal) == 0
    low, high = w.bounds(20, -8, 32, 60)
    corners = [w.position(20 + u, -8 + v) for u, v in product((-32, 32), (-60, 60))]
    assert all(
        (_squared(w.position(20, -8), a.center) >= (F(low, w.scale) + a.radius) ** 2)
        for a in model.atoms
    )
    assert any(
        all(
            _squared(p, a.center) <= (F(high, w.scale) + a.radius) ** 2 for p in corners
        )
        for a in model.atoms
    )

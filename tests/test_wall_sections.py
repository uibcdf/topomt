"""Measure actual patches, cut-plane ownership and center volume in bands."""

from dataclasses import replace
from fractions import Fraction as F
from itertools import product

import pytest

from devtools.benchlab.exposed_walls import _face_terms, integrate
from devtools.benchlab.limiting_contacts import _contacts
from devtools.benchlab.opening_bands import SHIFTS, WIDTH, opening_areas
from devtools.benchlab.probe_access_volumes import _sum, native_data
from devtools.benchlab.regional_volumes import agree
from devtools.benchlab.wall_sections import _profiles, _reconcile
from devtools.reference_validator.verify._interval import _exact, _pi
from tests.test_exposed_walls import _control
from tests.test_limiting_contacts import _tip
from tests.test_swept_component import _split


def _cube(half):
    m = _control(product((-half, half), repeat=3), F(1, 2))
    return replace(m, probe=F(1, 2))


def test_cube_quarter_belts_and_hull_cuts_have_exact_controls():
    model = _cube(F(2))
    data = native_data(model, backend='python')
    whole = integrate(model, data)[1]
    (mouth,) = opening_areas(model, data.dfn.region_graph, 'z').values()
    profiles = _profiles(model, data, 2)
    assert profiles.keys() == set(SHIFTS)
    for shift, rows in profiles.items():
        apertures = mouth['bands']['z shifted' if shift else 'z']
        _reconcile(rows, whole['raw'][0], whole['walls'], apertures)
        for index, row in rows.items():
            lo = index * WIDTH + shift - WIDTH / 2
            hi = lo + WIDTH
            for atom in model.atoms:
                sign = 1 if atom.center[2] > 0 else -1
                a, b = sorted((sign * lo, sign * hi))
                extent = max(F(), min(b, F(2)) - max(a, F(1)))
                expected = _pi(32) * _exact(extent / 2)
                assert (atom.source_id in row['patches']) == bool(extent)
                assert agree(row['walls'].get(atom.source_id, _exact(0)), expected)
            assert agree(row['contact'], row['wall'] * _exact(F(1, 4)))
        middle = rows[0]
        assert agree(middle['volume'], _exact(16 * WIDTH))
        assert agree(middle['hull'], _exact(16 * WIDTH))
        assert not middle['patches']
        assert agree(_sum(row['hull'] for row in rows.values()), whole['hull'])


def test_a_hull_face_in_a_cut_belongs_to_the_band_starting_there():
    model = _cube(F(3, 2))
    data = native_data(model, backend='python')
    rows = _profiles(model, data, 0)[WIDTH / 2]
    assert rows[5]['volume'] == rows[5]['wall'] == _exact(0)
    assert agree(rows[5]['hull'], _exact(9) - _pi(32))
    assert rows[-5]['hull'].lower > rows[5]['hull'].upper


def test_mixed_atomic_radii_rescale_each_octant_before_adding():
    model = _cube(F(2))
    smaller = replace(model.atoms[0], radius=F(1, 4))
    model = replace(model, atoms=(smaller, *model.atoms[1:]))
    data = native_data(model, backend='python')
    for rows in _profiles(model, data, 2).values():
        # Each physical octant has area pi R_i^2 / 2, regardless of probe size.
        expected = _pi(32) * _exact((F(1, 16) + 7 * F(1, 4)) / 2)
        assert agree(_sum(r['contact'] for r in rows.values()), expected)
        assert any(
            smaller.source_id in r['patches'] and len(r['patches']) > 1
            for r in rows.values()
        )


def test_per_atom_and_per_band_closure_matter_even_if_totals_match():
    model = _cube(F(2))
    data = native_data(model, backend='python')
    rows = _profiles(model, data, 1)[0]
    whole = integrate(model, data)[1]
    volume = whole['raw'][0]
    hull = {i: r['hull'] for i, r in rows.items()}
    walls = dict(whole['walls'])
    a, b = sorted(walls)[:2]
    walls[a] += walls.pop(b)
    with pytest.raises(ArithmeticError, match='atom'):
        _reconcile(rows, volume, walls, hull)
    bad = dict(hull)
    bad[0] += bad.pop(1)
    with pytest.raises(ArithmeticError, match='opening'):
        _reconcile(rows, volume, whole['walls'], bad)
    with pytest.raises(ArithmeticError, match='volume'):
        _reconcile(rows, _exact(0), whole['walls'], hull)


def test_disconnected_parents_cannot_share_a_wall_profile():
    model, data = _split()
    with pytest.raises(ValueError, match='one finite'):
        _profiles(model, data, 0)


def test_degenerate_triangles_add_no_atom_to_the_wall_inventory():
    x = (F(0), F(0), F(0))
    assert _face_terms(x, F(1), (x, x, x), _exact(0), set()) is None


@pytest.mark.parametrize('height,kind', [(F(5, 2), 'isolated'), (F(19, 8), 'patch')])
def test_the_opposite_dry_tip_needs_positive_area_to_enter_a_band(height, kind):
    model, data = _tip(height)
    tip = _contacts(model, data)[1, 4]
    assert tip['kind'] == kind
    for rows in _profiles(model, data, 2).values():
        touched = [r for r in rows.values() if 4 in r['patches']]
        assert bool(touched) == (kind == 'patch')
        assert agree(_sum(r['walls'][4] for r in touched), tip['wall_area_nm2'])

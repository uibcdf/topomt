"""Independent, fixed-probe ground truth for the strict contact study."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

from devtools.benchlab.shore_bounds import _bound_shore
from devtools.reference_validator.model import Model, Tetrahedron, point
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
)
from tests.test_dfnd_contact_controls import _FIVE, _PYRAMIDS, _UNIT


def _five(radius, probe, *, tip=-3):
    sites = _FIVE[:4] + [point((0, 0, tip * _UNIT))]
    wet = Tetrahedron(tuple(sites[:4]))
    dry = Tetrahedron((*sites[:3], sites[4]))
    model = Model.from_spheres(sites, [radius * _UNIT] * 5, probe * _UNIT, domain=wet)
    # One admissible anchor fixes the component, independently of DFND.
    anchor = point((0, 0, F(79, 16) * _UNIT))
    assert point_is_free(model, anchor)
    return model, wet, dry, sites[:3], {17: anchor}


@pytest.mark.parametrize(
    'radius,probe,status',
    [
        (F(5, 2), F(7, 2), 'reached'),
        (F(5, 2), F(15, 4) - F(1, 2**30), 'reached'),
        (F(5, 2), F(15, 4), 'threshold'),
        (F(5, 2), F(15, 4) + F(1, 2**30), 'excluded'),
        (F(5, 2), F(31, 8), 'gap'),
        (F(5, 2), F(4), 'gap'),
        (F(5, 2), F(9, 2), 'gap'),
        (F(2), F(5), 'reached'),
    ],
)
def test_prove_both_sides_of_the_exact_threshold(radius, probe, status):
    model, wet, dry, base, owners = _five(radius, probe)
    result = _bound_shore(model, wet, dry, base, owners)[17]
    assert result['status'] == status
    distance2 = ((radius + probe) ** 2 - 25) * _UNIT**2
    if status == 'reached':
        x, q, y = result['center_nm'], result['beach_nm'], result['past_beach_nm']
        assert point_is_free(model, x)
        assert contains(wet, q) and contains(dry, q)
        assert contains(dry, y) and not contains(wet, y)
        assert distance2 < _squared(x, q) < model.probe**2
        assert _squared(x, y) < model.probe**2
    elif status == 'threshold':
        assert result['distance_lower_nm'] == model.probe
        assert result['limit_nm'] == (0, 0, model.probe)
        assert not point_is_free(model, result['limit_nm'])
        assert point_is_free(model, result['approach_nm'])
    elif status == 'excluded':
        assert result['distance_lower_nm'] == model.probe
        assert model.probe**2 < distance2
    else:
        assert model.probe**2 < result['distance_lower_nm'] ** 2 <= distance2


def test_opposite_dry_tip_and_two_halves_of_one_shore():
    model, wet, dry, base, owners = _five(F(5, 2), F(7, 2), tip=-F(21, 8))
    a, b, c = base
    m = point([sum(pair) / 2 for pair in zip(a, b)])
    for polygon in (base, [a, m, c], [m, b, c]):
        row = _bound_shore(model, wet, dry, polygon, owners)[17]
        assert row['status'] == 'reached'
        assert row['center_nm'][2] > F(27, 8) * _UNIT
        assert row['past_beach_nm'][2] < 0


def test_refuse_incomplete_ownership_and_invalid_contact_geometry():
    model, wet, dry, base, owners = _five(F(5, 2), F(7, 2))
    with pytest.raises(ValueError, match='region'):
        _bound_shore(model, wet, dry, base, {})
    with pytest.raises(ValueError, match='region'):
        _bound_shore(model, wet, dry, base, {**owners, 99: owners[17]})
    with pytest.raises(ValueError, match='region'):
        _bound_shore(model, wet, dry, base, {17: base[0]})
    with pytest.raises(ValueError, match='polygon'):
        _bound_shore(model, wet, dry, [base[0], base[1], wet.vertices[3]], owners)
    with pytest.raises(ValueError, match='polygon'):
        _bound_shore(model, wet, dry, base[:2], owners)
    with pytest.raises(ValueError, match='polygon'):
        _bound_shore(model, wet, dry, base + base, owners)
    with pytest.raises(ValueError, match='cuts'):
        _bound_shore(model, wet, dry, base, owners, max_cuts=-1)
    with pytest.raises(ValueError, match='dry'):
        _bound_shore(replace(model, probe=F(1, 16)), wet, dry, base, owners)


def test_two_disconnected_owners_reach_different_halves_of_one_shore():
    a, b, c, d, t, _ = map(point, _PYRAMIDS)
    wet, dry = Tetrahedron((a, b, c, t)), Tetrahedron((a, c, d, t))
    model = Model.from_spheres(
        _PYRAMIDS, [F(1, 4)] * 3 + [F(3, 4), F(3, 2), F(3, 2)], F(5, 8), domain=wet
    )
    anchors = {12: point((1, 0, 0)), 1: point((0, -1, 0))}
    m = point((0, 0, 0))
    with pytest.raises(ValueError, match='region'):
        _bound_shore(model, wet, dry, [a, c, t], {12: anchors[12]})
    both = _bound_shore(model, wet, dry, [t, c, a], anchors)
    assert {v['status'] for v in both.values()} == {'reached'}
    for polygon, near, far in (([a, m, t], 1, 12), ([m, c, t], 12, 1)):
        coarse = _bound_shore(model, wet, dry, polygon, anchors, max_cuts=0)
        assert coarse[far] == {'status': 'unresolved'}
        refined = _bound_shore(model, wet, dry, polygon, anchors)
        assert refined[near]['status'] == 'reached'
        assert refined[far]['status'] == 'gap'
        assert refined[far]['distance_lower_nm'] > model.probe
        x, y, z = refined[near]['beach_nm']
        assert x == y and z > 0
        assert x < 0 if near == 1 else x > 0

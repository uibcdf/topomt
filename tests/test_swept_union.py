"""Known measures, strict contact and center ownership for the sweep study."""

from fractions import Fraction as F

import pytest

from devtools.benchlab.swept_union import (
    _enclose,
    _measure,
    _shared,
    _Source,
    _study,
    _targets,
)
from devtools.reference_validator.model import point
from devtools.reference_validator.verify._interval import _exact, _pi, _sqrt
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    point_is_free,
)
from tests.test_component_shore_reach import _asymmetric, _query
from tests.test_dfnd_contact_controls import _PYRAMIDS

_SQUARE = tuple(map(point, [(-2, -2, 0), (2, -2, 0), (2, 2, 0), (-2, 2, 0)]))
_TET = tuple(map(point, [(-3, -3, -3), (3, 3, -3), (3, -3, 3), (-3, 3, 3)]))


def _fixed(x):
    w = (point((x, 0, 0)),)
    return _Source(w, w)


@pytest.mark.parametrize('volume', [False, True])
def test_two_fixed_spheres_count_the_lens_once(volume):
    a, b = _fixed(-F(1, 2)), _fixed(F(1, 2))
    support = _TET if volume else _SQUARE

    def measure(sources, depth):
        return _measure(support, F(1), sources, volume=volume, depth=depth)

    pi = _pi(24)
    if volume:
        expected = dict(union=pi * _exact(F(9, 4)), overlap=pi * _exact(F(5, 12)))
    else:
        lens = pi * _exact(F(2, 3)) - _sqrt(F(3), 80) * _exact(F(1, 2))
        expected = dict(union=pi * _exact(2) - lens, overlap=lens)
    coarse = measure(([a], [b]), 6)
    fine = measure(([a], [b]), 15 if volume else 11)
    for key, exact in expected.items():
        u, v = coarse[key], fine[key]
        assert u.lower <= v.lower <= exact.lower < exact.upper <= v.upper <= u.upper
        assert v.lower > 0 and v.upper - v.lower < u.upper - u.lower
    assert fine['union'].lower > fine['overlap'].upper
    assert measure(([a, a], [b, b]), 6) == coarse


def test_full_empty_and_uncertain_pieces_are_accounted_for():
    a = _fixed(0)
    same = _measure(_SQUARE, F(3), ([a], [a]), depth=0)
    assert same['overlap'] == same['union'] == _exact(16)
    # A pair of far endpoints span a possible center over the square.
    outer = _Source((), (point((-6, 0, 0)), point((6, 0, 0))))
    row = _measure(_SQUARE, F(1), ([outer], []), depth=0)
    assert row['union'].lower == 0 and row['union'].upper == 16
    assert row['overlap'] == _exact(0)
    far = _measure(_TET, F(1), ([_fixed(10)], []), volume=True, depth=0)
    assert far['union'] == _exact(0)
    with pytest.raises(ValueError, match='depth'):
        _measure(_SQUARE, F(1), ([a], []), depth=36)
    with pytest.raises(ValueError, match='polygon'):
        _measure(_SQUARE + _SQUARE, F(3), ([a], []))
    for key in ('local', 'remote', 'union', 'overlap'):
        halves = [
            _measure(tri, F(3), ([a], [a]), depth=0)[key]
            for tri in (_SQUARE[:3], (_SQUARE[0], *_SQUARE[2:]))
        ]
        assert halves[0] + halves[1] == same[key]


@pytest.mark.parametrize('volume', [False, True])
def test_continuous_sweep_along_two_adjacent_segments(volume):
    # The complete path sweeps a capsule. The two half-paths share
    # exactly the unit ball about their common endpoint.
    def half(sign):
        samples = tuple(point((sign * F(i, 4), 0, 0)) for i in range(5))
        return [_Source(samples, (samples[0], samples[-1]))]

    pi = _pi(24)
    exact = (
        (pi * _exact(F(10, 3)), pi * _exact(F(4, 3)))
        if volume
        else (pi + _exact(4), pi)
    )
    row = _measure(
        _TET if volume else _SQUARE,
        F(1),
        (half(-1), half(1)),
        volume=volume,
        depth=14 if volume else 11,
    )
    for name, value in zip(('union', 'overlap'), exact, strict=True):
        assert 0 < row[name].lower <= value.lower < value.upper <= row[name].upper
        assert row[name].upper < row['total'].lower


def test_an_edge_can_be_blocked_between_two_free_ends():
    a, b = point((-2, 0, 0)), point((2, 0, 0))
    atom = point((0, 0, 0))
    # The selected connected part ends strictly before the origin.
    left = _enclose((a, b), [0], atom, F(1))
    assert min(x[0] for x in left.inner) == -2
    assert -1 - F(1, 2**30) < max(x[0] for x in left.inner) < -1
    assert -1 <= max(x[0] for x in left.outer) < -1 + F(1, 2**30)
    tangent = _enclose((a, b), [0], point((0, 1, 0)), F(1))
    assert max(x[0] for x in tangent.inner) < 0
    assert max(x[0] for x in tangent.outer) == 0


def test_complete_component_has_positive_area_and_volume_from_another_cell():
    model, data = _asymmetric()
    interface = next(
        r for r in data.raw['dry_interfaces'] if r['atom_indices'] == [0, 2, 4]
    )
    row = _study(
        model, data, interface['dry_interface_id'], 1, area_depth=11, volume_depth=14
    )
    for k in ('area_nm2', 'volume_nm3'):
        result = row[k]
        assert (
            0 < result['union'].lower <= result['union'].upper < result['total'].upper
        )
    assert row['area_nm2']['overlap'] == _exact(0)


def test_shared_polygon_preserves_both_component_identities():
    xyz = list(_PYRAMIDS)
    h = F(63, 64)
    xyz[0], xyz[2] = (-h, -h, 0), (h, h, 0)
    model, data = _query(
        xyz, [F(1, 4)] * 3 + [F(3, 4), F(3, 2), F(3, 2)], F(5, 8), (2, 2)
    )
    seen = set()
    for target in _targets(model, data):
        pair = target['interface_id'], target['component_id']
        seen.add(pair)
        common = _shared(model, target)
        assert common
        for region, center in common['poses']:
            assert data.dfn.region_graph['nodes'][region]['component_id'] == pair[1]
            assert point_is_free(model, center)
            for key in ('beach_nm', 'past_beach_nm'):
                assert contains(target['dry'], common[key])
                assert _squared(center, common[key]) < model.probe**2
        assert common['poses'][0][1][2] * common['poses'][1][1][2] < 0
    assert len(seen) == 4

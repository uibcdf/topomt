"""Independent gates, spherical caps and balances for pose reach."""

from collections import Counter
from dataclasses import replace
from fractions import Fraction as F
from itertools import combinations_with_replacement

import pytest

from devtools.benchlab.bounded_feature_ownership import _capture, _gates
from devtools.benchlab.chamber_atom_roles import _tube_model
from devtools.benchlab.pose_reach import _certified, measure_pose_reach
from devtools.reference_validator.model import Atom, Box, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _exact, _Interval, _pi, _sqrt
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import locate_anchor

PI = _pi(80)
ZERO = _exact(0)
LEFT = point((-F(3, 8), 0, F(1, 8)))
RIGHT = point((-LEFT[0], 0, LEFT[2]))


def _sphere(r):
    return PI * _exact(F(4, 3) * r**3)


def _check(actual, expected, pose):
    assert max(actual.lower, expected.lower) <= min(actual.upper, expected.upper)
    assert actual.lower >= 0
    assert actual.upper - actual.lower <= pose.lower / 10**8


def _case(large):
    model = _gates()
    if large:
        model = replace(model, probe=F(0.16))
    topo = _capture(model)
    pockets = {
        topo[i].component_id: i for i in topo if topo[i].feature_type == 'pocket'
    }
    assert len(pockets) == 2

    def resolved(q):
        answer = locate_anchor(
            topo.dfnd, puw.quantity(list(map(float, q)), 'nm'), backend='python'
        )
        return pockets[f'WET-{answer["component_id"]}']

    return model, topo, resolved(LEFT), resolved(RIGHT)


def _four():
    return tuple(
        Atom(i, point(q), F(1, 1024))
        for i, q in enumerate(
            (LEFT, RIGHT, point((0, 0, F(101, 512))), point((0, 0, 0)))
        )
    )


@pytest.mark.parametrize('large', [False, True])
def test_four_ball_partition_and_selection(large):
    model, topo, left, right = _case(large)
    pose = _four()
    single = _sphere(pose[0].radius)
    total = single * _exact(4)
    both = ZERO if large else single
    before = topo.to_records()
    row = measure_pose_reach(topo, (left, right), model, pose)
    assert row.status == 'bounded'
    assert row.result_key == topo.dfnd.dfn.parameters['result_key']
    assert row.component_keys == {k: topo[k].component_key for k in (left, right)}
    _check(row.balance.occupied, total, total)
    _check(row.volume_for(left), single, total)
    _check(row.volume_for(right), single, total)
    _check(row.volume_for(right, left), both, total)
    _check(row.shared, both, total)
    if large:
        assert row.shared == ZERO
    for owner in (left, right):
        _check(row.by_feature[owner], single + both, total)
    _check(row.volume_for(), single + single - both, total)
    _check(row.reached, single + single + both, total)
    assert (
        sum(row.certified.values()) + row.unresolved_upper == row.balance.occupied.upper
    )
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        again = measure_pose_reach(topo, (right, left), model, pose[::-1])
        selected = measure_pose_reach(topo, (left,), model, pose)
    assert again.certified == row.certified
    assert selected.shared == ZERO
    _check(selected.volume_for(left), single + both, total)
    _check(selected.volume_for(), total - single - both, total)
    with pytest.raises(ValueError):
        selected.volume_for(right)
    assert topo.to_records() == before


def _lens(model, ball, side):
    # On this gate the closest limiting center is at (side*g, 0, c).
    # Verify the sufficient inequalities on the whole ball independently
    # of the DFND support routine. See the study for the proof.
    (r,) = {a.radius for a in model.atoms}
    a, b, c = (
        model.atoms[4].center[0],
        model.atoms[1].center[1],
        model.atoms[4].center[2],
    )
    assert [v.center for v in model.atoms] == [
        (0, -b, 0),
        (0, b, 0),
        (-a, 0, c),
        (-a, 0, -c),
        (a, 0, c),
        (a, 0, -c),
    ]
    p, t = model.probe, ball.radius
    x, y, z = ball.center
    assert y == 0
    for *n, offset in domain_planes(model):
        d = offset - sum(i * j for i, j in zip(n, ball.center, strict=True))
        assert d > 0 and d * d > t * t * sum(i * i for i in n)
    assert all(_squared(ball.center, v.center) > (r + t) ** 2 for v in model.atoms)
    g = _sqrt((r + p) ** 2 - b * b - c * c, 160)
    k = F(3, 4)
    assert side * x + t < (1 - k) * g.lower and t < k * b and z - t > (1 - k) * c
    # On the hull edge move from just beyond the infimum to the
    # side control's x. End atoms stay clear and central distances grow.
    anchor = LEFT if side < 0 else RIGHT
    assert g.upper < abs(anchor[0]) < a - r - p
    assert segment_is_free(model, (anchor[0], F(0), c), anchor)
    d2 = (g - _exact(side * x)).square() + _exact((c - z) ** 2)
    if d2.upper < (p - t) ** 2:
        return _sphere(t)
    if d2.lower > (p + t) ** 2:
        return ZERO
    assert (p - t) ** 2 < d2.lower <= d2.upper < (p + t) ** 2
    distance = _Interval(_sqrt(d2.lower, 160).lower, _sqrt(d2.upper, 160).upper)
    cut = (d2 + _exact(t * t - p * p)) / (_exact(2) * distance)

    def cap(radius, height):
        assert 0 < height.lower <= height.upper < 2 * radius
        return PI * height.square() * (_exact(radius) - height / _exact(3))

    return cap(t, _exact(t) - cut) + cap(p, _exact(p) - distance + cut)


@pytest.mark.parametrize('large', [False, True])
def test_partial_reach_against_two_independent_caps(large):
    model, topo, left, right = _case(large)
    pose = (Atom(0, point((F(1, 64), 0, F(11, 64))), F(1, 128)),)
    whole = _sphere(pose[0].radius)
    a, b = (_lens(model, pose[0], sign) for sign in (-1, 1))
    if large:
        assert a == ZERO and 0 < b.lower < b.upper < whole.lower
    else:
        assert b == whole and 0 < a.lower < a.upper < whole.lower
    row = measure_pose_reach(topo, (left, right), model, pose)
    assert row.status == 'bounded'
    _check(row.volume_for(left), ZERO, whole)
    _check(row.volume_for(right), b - a, whole)
    _check(row.shared, a, whole)
    _check(row.reached, b, whole)
    _check(row.volume_for(), whole - b, whole)
    strict = measure_pose_reach(
        topo, (left, right), model, pose, max_unresolved_fraction=F(0)
    )
    assert strict.status == 'unresolved'
    assert strict.unresolved_upper > 0 and strict.certified == row.certified


@pytest.mark.parametrize('large', [False, True])
def test_two_partial_owners_need_joint_spatial_information(large):
    model, topo, left, right = _case(large)
    ball = Atom(0, point((0, 0, F(11, 64))), F(1, 64))
    whole = _sphere(ball.radius)
    lens = _lens(model, ball, 1)
    assert lens == _lens(model, ball, -1)
    assert 0 < lens.lower < lens.upper < whole.lower
    b, c = model.atoms[1].center[1], model.atoms[4].center[2]
    p = model.probe
    g2 = (model.atoms[0].radius + p) ** 2 - b * b - c * c
    if large:
        assert g2 > p * p
        union, shared, exclusive = lens + lens, ZERO, lens
    else:
        assert g2 + (c - ball.center[2] + ball.radius) ** 2 < p * p
        union, shared, exclusive = whole, lens + lens - whole, whole - lens
    coarse = measure_pose_reach(topo, (left, right), model, (ball,), target_depth=0)
    assert coarse.status == 'unresolved'
    assert coarse.shared.lower <= shared.upper and coarse.shared.upper >= shared.lower
    assert coarse.reached.lower <= union.upper and coarse.reached.upper >= union.lower
    for owner in (left, right):
        _check(coarse.by_feature[owner], lens, whole)
    assert coarse.reached.lower >= coarse.by_feature[left].lower
    row = measure_pose_reach(topo, (left, right), model, (ball,), target_depth=1)
    assert row.status == 'bounded'
    assert row.unresolved_upper < coarse.unresolved_upper
    _check(row.reached, union, whole)
    _check(row.shared, shared, whole)
    if large:
        assert row.shared == ZERO
    _check(row.volume_for(), whole - union, whole)
    for owner in (left, right):
        _check(row.volume_for(owner), exclusive, whole)
        _check(row.by_feature[owner], lens, whole)


def test_overlapping_pose_and_window_cuts():
    model, topo, left, right = _case(False)
    t = F(1, 128)
    one = Atom(0, LEFT, t)
    two = Atom(1, (LEFT[0] + t, *LEFT[1:]), t)
    double = (one, two, replace(one, source_id=2))
    whole = _sphere(t)
    row = measure_pose_reach(topo, (left, right), model, double)
    _check(row.volume_for(left), whole * _exact(F(27, 16)), whole)
    section = Box(point((-1, -1, -1)), (LEFT[0], F(1), F(1)))
    cut = measure_pose_reach(topo, (left, right), model, double, section=section)
    _check(cut.reached, whole * _exact(F(1, 2)), whole)
    _check(cut.volume_for(), ZERO, whole)
    clash = Atom(3, (F(0), F(1, 8), F(0)), t)
    row = measure_pose_reach(topo, (left, right), model, (one, clash))
    _check(row.reached, whole, whole)
    _check(row.volume_for(), ZERO, whole)
    _check(row.balance.clash, whole, whole)
    outside = Box(point((2, 2, 2)), point((3, 3, 3)))
    row = measure_pose_reach(topo, (left,), model, (one,), section=outside)
    assert row.reached == ZERO and row.volume_for() == ZERO
    assert row.unresolved_upper == 0


def test_triple_coverage_and_ambiguous_marginals():
    assert _certified(_exact(1), {'a': _exact(1), 'b': _exact(1), 'c': _exact(1)}) == {
        ('a', 'b', 'c'): F(1)
    }
    # Knowing each owner covers half says nothing about their intersection.
    half = _exact(F(1, 2))
    assert not _certified(_exact(1), {'a': half, 'b': half})


def test_certified_classes_against_discrete_three_owner_partitions():
    # Exhaust all allocations of five equal volumes to the eight possible
    # covering sets. Check the minimum across allocations with identical
    # marginals, independently of the prefix search.
    owners = ('a', 'b', 'c')
    keys = [
        tuple(i for j, i in enumerate(owners) if mask & (1 << j)) for mask in range(8)
    ]
    minima: dict[tuple[int, ...], list[int]] = {}
    for bins in combinations_with_replacement(keys, 5):
        actual = Counter(bins)
        margins = tuple(sum(i in key for key in bins) for i in owners)
        before = minima.get(margins, [5] * len(keys))
        minima[margins] = [min(v, actual[k]) for k, v in zip(keys, before, strict=True)]
    for margins, expected in minima.items():
        hits = {i: _exact(v) for i, v in zip(owners, margins, strict=True)}
        assert _certified(_exact(5), hits) == {
            k: v for k, v in zip(keys, expected, strict=True) if v
        }


def test_reject_stale_model_owner_or_budget():
    model, topo, left, right = _case(False)
    for keys in ((), (left, left)):
        with pytest.raises(ValueError):
            measure_pose_reach(topo, keys, model, _four())
    with pytest.raises(ValueError):
        measure_pose_reach(topo, (left,), replace(model, probe=F(0.16)), _four())
    other_frame = replace(
        model, domain=Box(point((-1,) * 3), point((1,) * 3)), frame_index=1
    ).with_center_hull()
    with pytest.raises(ValueError, match='frame'):
        measure_pose_reach(topo, (left,), other_frame, _four())
    with pytest.raises(ValueError):
        measure_pose_reach(topo, (left,), model, _four(), max_unresolved_fraction=-1)
    with pytest.raises(ValueError):
        measure_pose_reach(topo, (left,), model, _four(), source_depth=True)
    with pytest.raises(ValueError):
        measure_pose_reach(topo, (left,), model, _four(), target_depth=-1)
    topo[left].region_ids = list(topo[right].region_ids)
    with pytest.raises(ValueError):
        measure_pose_reach(topo, (left,), model, _four())


def test_reach_has_one_calculation_credit_and_detached_owners(monkeypatch):
    from topomt import _ackredit

    ackredit = pytest.importorskip('ackredit')
    model, topo, left, right = _case(False)
    pose = _four()[:1]
    with ackredit.session('pose attribution'), ackredit.capture('reach') as log:
        row = measure_pose_reach(topo, (left, right), model, pose, source_depth=1)
    assert [use['used_by'] for use in log.attribution.to_dict()['uses']] == [
        'devtools.benchlab.pose_reach.measure_pose_reach'
    ]
    topo.rename_feature(left, 'left')
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    again = measure_pose_reach(topo, ('left', right), model, pose, source_depth=1)
    assert again.component_keys['left'] == row.component_keys[left]
    assert row.by_feature[left] == again.by_feature['left']
    assert row.volume_for(left) == again.volume_for('left')
    assert row.volume_for(right) == again.volume_for(right) == ZERO


@pytest.mark.parametrize('name', ['original', 'buried'])
def test_pose_covered_even_in_dry_cells(name):
    model, _ = _tube_model(name)
    topo = _capture(model)
    keys = tuple(k for k in topo if topo[k].feature_type == 'channel')
    ball = Atom(0, point([F(i, 64) for i in (-19, 17, 1)]), F(0.1))
    row = measure_pose_reach(topo, keys, model, (ball,))
    assert len(keys) == 1
    assert row.status == 'bounded'
    _check(row.reached, _sphere(ball.radius), _sphere(ball.radius))
    assert row.volume_for().lower == 0
    assert row.shared == ZERO

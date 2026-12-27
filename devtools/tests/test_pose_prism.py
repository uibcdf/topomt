"""Independent bounds for three simultaneous partial sweeps on one pose atom."""

from fractions import Fraction as F
from itertools import combinations, product

import pytest

from devtools.benchlab.pose_reach import measure_pose_reach
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import Atom, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _exact, _Interval, _sqrt
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from devtools.reference_validator.verify.polytope import _canonical, _dot, _vertices
from devtools.tests.test_pose_reach import ZERO, _check, _prism, _sphere, _two_caps

EPSILON = F(1, 2**90)


def _sub(a, b):
    return point(tuple(x - y for x, y in zip(a, b, strict=True)))


def _mid(a, b):
    return point(tuple((x + y) / 2 for x, y in zip(a, b, strict=True)))


def _wedge(model, vertex, adjacent):
    """Bound a top pocket by radial walls and a completely blocked floor."""
    v = vertex.center
    planes = [*domain_planes(model), (0, 0, -8, -1)]
    origin = point((0, 0, 0))
    for site in adjacent:
        x, y, _ = site.center
        sign = 1 if v[0] * y - v[1] * x < 0 else -1
        planes.append(_canonical((sign * y, -sign * x, F(0), F(0))))
        edge = point((2 * x, 2 * y, 0))
        a, b = _mid(origin, v), _mid(edge, v)
        for atom, corners in ((site, (origin, edge, a, b)), (vertex, (v, a, b))):
            for u in corners:
                floor = point((*u[:2], F(1, 8)))
                assert _squared(floor, atom.center) < (atom.radius + model.probe) ** 2
    return planes


def _witness(model, vertex, adjacent):
    """Approach the top intersection from the admissible side on its bisector."""
    s, t = adjacent
    assert s.radius == t.radius
    v = vertex.center
    c = F(3, 16)
    middle = _mid(s.center, t.center)
    x, y, _ = _sub(s.center, t.center)
    square = ((s.radius + model.probe) ** 2 - c * c) / (x * x + y * y) - F(1, 4)
    factor = _sqrt(square, 120).upper + F(1, 2**120)
    if v[0] * y - v[1] * x < 0:
        factor = -factor
    trial = point((middle[0] + factor * y, middle[1] - factor * x, c))
    anchor = point((3 * v[0] / 8, 3 * v[1] / 8, F(95, 512)))
    assert segment_is_free(model, trial, anchor)
    return trial


def _source_bound(model, ball, i):
    """Exclude every source center that could improve the trial beyond epsilon."""
    vertex = model.atoms[9 + i]
    adjacent = [a for j, a in enumerate(model.atoms[6:9]) if j != i]
    planes = _wedge(model, vertex, adjacent)
    w = _witness(model, vertex, adjacent)
    # A clipped convex polyhedron lies inside a ball if all its vertices do.
    # Test each nearer obstacle separately, using only rational plane triples.
    for a, b in (adjacent, adjacent[::-1]):
        x, y, _ = _sub(b.center, a.center)
        bisector = _canonical(
            (2 * x, 2 * y, F(0), _dot(b.center, b.center) - _dot(a.center, a.center))
        )
        for signs in product((-1, 1), repeat=3):
            u = tuple(
                q + sign * ball.radius
                for q, sign in zip(ball.center, signs, strict=True)
            )
            n = _sub(w, u)
            cut = _canonical((*n, _dot(n, w) - EPSILON))
            for corner in _vertices((*planes, bisector, cut), HullLimits()):
                assert _squared(corner, a.center) < (a.radius + model.probe) ** 2
    return w


def _pose(upper):
    return Atom(0, point((0, 0, F(191, 2048) if upper else F(19, 256))), F(1, 128))


def _reference(model, owners, upper):
    ball = _pose(upper)
    t, p, q = ball.radius, model.probe, ball.center
    whole = _sphere(t)
    for *n, offset in domain_planes(model):
        assert offset - _dot(tuple(map(F, n)), q) > t * sum(map(abs, n))
    assert all(_squared(q, a.center) > (t + a.radius) ** 2 for a in model.atoms[:12])
    clash = ZERO
    if len(model.atoms) == 13:
        extra = model.atoms[-1]
        clash = _two_caps(t, extra.radius, _exact(_squared(extra.center, q)))
        assert 0 < clash.lower < clash.upper < whole.lower
    witnesses = [_source_bound(model, ball, i) for i in range(3)]
    outer2 = p * p + 2 * EPSILON
    for a, b in combinations(witnesses, 2):
        # Extremes of the mean of the two squared distances on the entire ball.
        d = _sqrt(_squared(q, _mid(a, b)), 160)
        gap = _squared(a, b) / 4
        if upper:
            assert (d.upper + t) ** 2 + gap < p * p
        else:
            assert d.lower > t and (d.lower - t) ** 2 + gap > outer2
    lenses = {}
    for fid, w in zip(owners, witnesses, strict=True):
        d2 = _exact(_squared(q, w))
        lo = _two_caps(t, p, d2).lower
        hi = _two_caps(t, _sqrt(outer2, 160).upper, d2).upper
        assert 0 < lo < hi < whole.lower
        lenses[fid] = _Interval(lo, hi)
    total = sum(lenses.values(), ZERO)
    classes = {}
    if upper:
        classes[owners] = total - whole - whole
        for fid in owners:
            classes[tuple(i for i in owners if i != fid)] = whole - lenses[fid]
        union = shared = whole
    else:
        classes = {(fid,): lens for fid, lens in lenses.items()}
        classes[()] = whole - clash - total
        union, shared = total, ZERO
    assert all(v.lower > 0 for v in classes.values())
    return whole, clash, lenses, classes, union, shared


@pytest.mark.parametrize(
    ('upper', 'with_clash'), [(True, False), (False, False), (False, True)]
)
def test_three_partial_sweeps_on_the_same_pose_ball(upper, with_clash):
    model, topo, owners, _ = _prism(with_clash=with_clash)
    whole, clash, lenses, classes, union, shared = _reference(model, owners, upper)
    row = measure_pose_reach(
        topo, owners, model, (_pose(upper),), target_depth=0, use_cap_bounds=True
    )
    assert row.use_cap_bounds and row.target_depth == 0
    _check(row.balance.pose_volume, whole, whole)
    _check(row.balance.clash, clash, whole)
    _check(row.balance.occupied, whole - clash, whole)
    assert row.balance.outside == ZERO
    for fid, lens in lenses.items():
        _check(row.by_feature[fid], lens, whole)
    assert row.status == 'bounded'
    _check(row.reached, union, whole)
    _check(row.shared, shared, whole)
    for k in range(4):
        for group in combinations(owners, k):
            _check(row.volume_for(*group), classes.get(group, ZERO), whole)
    assert (
        sum(row.certified.values()) + row.unresolved_upper == row.balance.occupied.upper
    )


def test_directional_caps_abstain_for_overlaps_ties_and_invalid_monotonicity():
    from topomt.dfnd.core.pose_ownership import _disjoint_caps

    ball = Atom(0, point((0, 0, 0)), F(1))
    x, y = point((3, 0, 0)), point((-3, 0, 0))
    # The two cones overlap when the witness balls coincide.
    assert not _disjoint_caps(ball, [(x, F(5, 2), F(5, 2))] * 2, misses=False)
    # Two identical tangent points. Keep equality unresolved.
    tangent = [(point((3, 0, 0)), F(0), F(2)), (point((3, 0, 0)), F(0), F(2))]
    assert not _disjoint_caps(ball, tangent, misses=False)
    # Centers just outside the expanded spheres can see a wider cone at
    # an interior radius than at the surface of the pose.
    assert not _disjoint_caps(
        ball, [(w, F(0), F(299, 100)) for w in (x, y)], misses=False
    )
    assert not _disjoint_caps(ball, [(w, F(3), F(3)) for w in (x, y)], misses=True)


def test_intermediate_pose_allows_both_triple_reach_and_an_unreached_part():
    model, topo, owners, _ = _prism()
    ball = Atom(0, point((0, 0, F(43, 512))), F(1, 128))
    # Strict inequalities at both ends persist on positive-volume
    # neighborhoods within the pose. Neither disjointness rule applies.
    low, high = (point((0, 0, ball.center[2] + sign * ball.radius)) for sign in (-1, 1))
    for i in range(3):
        w = _source_bound(model, ball, i)
        assert _squared(high, w) < model.probe**2
        assert _squared(low, w) > model.probe**2 + 2 * EPSILON
    row = measure_pose_reach(
        topo, owners, model, (ball,), target_depth=0, use_cap_bounds=True
    )
    assert row.status == 'unresolved'
    assert row.volume_for(*owners).upper > 0
    assert row.volume_for().upper > 0

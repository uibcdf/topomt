"""Check mixed reach by computing the complementary sets of missed points."""

from fractions import Fraction as F
from itertools import combinations

import pytest

from devtools.benchlab.pose_reach import measure_pose_batch, measure_pose_reach
from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import Atom, Box, Model, decode_scalar, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _exact, _Interval, _sqrt
from devtools.reference_validator.verify.edge_volume import triangle_flux
from devtools.reference_validator.verify.geometry import _squared, volume
from devtools.reference_validator.verify.polytope import _dot, _result, _vertices
from devtools.reference_validator.verify.power_cells import _planes
from devtools.tests.test_pose_prism import EPSILON, _source_bound
from devtools.tests.test_pose_reach import PI, ZERO, _check, _prism, _sphere, _two_caps

Z = F(43, 512)
T = F(1, 128)
R = T / 2
D = T / 4
BOX = Box(point((-T, -T, Z - T)), point((T, T, Z + T)))
SINGLE = (Atom(0, point((0, 0, Z)), T),)
CHAIN = tuple(Atom(k + 2, point((0, 0, Z + k * D)), R) for k in range(-2, 3))
STEP = 3 * T / 2
LONG = tuple(Atom(k + 8, point((0, 0, Z + k * STEP)), T) for k in range(-8, 9))


def _outside(sites):
    """Free box volume by the validator's minimum power cells and plane triples."""
    if not sites:
        return _exact(volume(BOX))
    assert len({a.center for a in sites}) == len(sites)
    model = Model.from_spheres(
        [a.center for a in sites], [a.radius for a in sites], 0, domain=BOX
    )
    size = F(0)
    free = ZERO
    for a in model.atoms:
        planes = _planes(model, a)
        vertices = _vertices(planes, HullLimits())
        cell = _result(vertices, planes)
        size += decode_scalar(cell['geometric_volume'])
        for facet in cell['facets']:
            face = [vertices[j] for j in facet['vertex_indices']]
            for j in range(1, len(face) - 1):
                triangle = (face[0], face[j], face[j + 1])
                free += triangle_flux(a.center, a.radius, triangle, 256)
    assert size == volume(BOX)
    return free.clip(F(0), size)


def _reference(model, owners, pose):
    """Integrate misses for each subset and bound the three source shells."""
    for *normal, offset in domain_planes(model):
        assert all(_dot(tuple(map(F, normal)), v) < offset for v in BOX.vertices)
    assert all(
        _squared(b.center, a.center) > (b.radius + a.radius) ** 2
        for b in pose
        for a in model.atoms
    )
    assert all(
        lo + b.radius <= q <= hi - b.radius
        for b in pose
        for q, lo, hi in zip(b.center, BOX.lower, BOX.upper, strict=True)
    )
    probe = model.probe
    witnesses = {
        fid: Atom(i, _source_bound(model, SINGLE[0], i), probe)
        for i, fid in enumerate(owners)
    }
    outer = _sqrt(probe**2 + 2 * EPSILON, 160).upper
    error = 3 * (_sphere(outer) - _sphere(probe)).upper
    whole = (
        _sphere(T)
        if pose == SINGLE
        else _sphere(R) + PI * _exact(4 * (D * R**2 - D**3 / 12))
    )
    exact: dict[frozenset[str], _Interval] = {}
    for n in range(4):
        for group in combinations(owners, n):
            hits = frozenset(group)
            missed = tuple(w for i, w in witnesses.items() if i not in hits)
            # Points missed by the complement have a subset of these owners.
            part = _outside(missed) - _outside(missed + pose)
            exact[hits] = part - sum((v for k, v in exact.items() if k < hits), ZERO)
    _check(sum(exact.values(), ZERO), whole, whole)
    assert all(v.lower > error for v in exact.values())
    assert all(
        v.upper - v.lower + 2 * error < whole.lower / 10**15 for v in exact.values()
    )
    if pose == SINGLE:
        for fid, w in witnesses.items():
            lens = _two_caps(T, probe, _exact(_squared(SINGLE[0].center, w.center)))
            _check(sum((v for k, v in exact.items() if fid in k), ZERO), lens, whole)
    return whole, {k: v + _Interval(-error, error) for k, v in exact.items()}


@pytest.fixture(scope='module')
def prism():
    return _prism()[:3]


@pytest.fixture(scope='module')
def single_reference(prism):
    model, _, owners = prism
    return _reference(model, owners, SINGLE)


def _compare(row, owners, reference):
    whole, classes = reference
    assert row.use_intersection_bounds and row.status == 'bounded'
    assert row.unresolved_upper <= whole.lower / 10**8
    _check(row.balance.pose_volume, whole, whole)
    _check(row.balance.occupied, whole, whole)
    assert row.balance.clash == row.balance.outside == ZERO

    def expected(predicate):
        return sum(
            (v for k, v in classes.items() if predicate(k.intersection(owners))), ZERO
        )

    def encloses(actual, truth):
        _check(actual, truth, whole)
        assert actual.lower <= truth.lower <= truth.upper <= actual.upper

    encloses(row.reached, expected(bool))
    encloses(row.shared, expected(lambda k: len(k) > 1))
    for fid in owners:
        encloses(row.by_feature[fid], expected(lambda k: fid in k))
    for n in range(len(owners) + 1):
        for group in combinations(owners, n):
            encloses(row.volume_for(*group), expected(lambda k: k == set(group)))
    assert row.volume_for().lower > 0 and row.volume_for(*owners).lower > 0
    assert (
        sum(row.certified.values()) + row.unresolved_upper == row.balance.occupied.upper
    )


def test_mixed_prism_with_neither_disjoint_hits_nor_disjoint_misses(
    prism, single_reference
):
    model, topo, owners = prism
    row = measure_pose_reach(
        topo, owners, model, SINGLE, target_depth=0, use_intersection_bounds=True
    )
    _compare(row, owners, single_reference)


def test_overlapping_pose_and_owner_order_in_a_shared_batch(prism, single_reference):
    model, topo, owners = prism
    chain_reference = _reference(model, owners, CHAIN)
    one, many = measure_pose_batch(
        topo,
        owners[::-1],
        model,
        (SINGLE, CHAIN[::-1]),
        target_depth=0,
        use_cap_bounds=True,
        use_intersection_bounds=True,
    )
    _compare(one, owners, single_reference)
    _compare(many, owners, chain_reference)


def _long_reference(model, owners, reference):
    """Add eight overlapping spheres of known membership at each end."""
    whole, classes = reference
    for ball in LONG:
        for *n, offset in domain_planes(model):
            height = offset - _dot(tuple(map(F, n)), ball.center)
            assert height > 0 and height**2 > T**2 * sum(x * x for x in n)
        for a in model.atoms:
            assert _squared(ball.center, a.center) > (T + a.radius) ** 2
    # All admissible source centers lie above the three blocked floors.
    # Translating a missed point down from the first lower sphere can
    # only increase its distance from each of these sources.
    lower = LONG[7]
    assert lower.center[2] + T < F(1, 8)
    for i in range(3):
        w = _source_bound(model, lower, i)
        outer = _sqrt(model.probe**2 + 2 * EPSILON, 160).upper
        assert _squared(lower.center, w) > (T + outer) ** 2
        for upper in LONG[9:]:
            assert _squared(upper.center, w) < (model.probe - T) ** 2
    extension = PI * _exact(8 * (STEP * T**2 - STEP**3 / 12))
    expanded = whole + extension + extension
    _check(expanded, whole * _exact(F(125, 8)), whole)
    expected = classes.copy()
    expected[frozenset(owners)] += extension
    expected[frozenset()] += extension
    return expanded, expected


def test_long_pose_adds_only_triple_and_unreached_volume(prism, single_reference):
    model, topo, owners = prism
    expected = _long_reference(model, owners, single_reference)
    row = measure_pose_reach(
        topo, owners, model, LONG, target_depth=0, use_intersection_bounds=True
    )
    _compare(row, owners, expected)


def test_projection_to_two_owners_and_a_stricter_budget(prism, single_reference):
    model, topo, owners = prism
    subset = owners[1:]
    row = measure_pose_reach(
        topo, subset, model, SINGLE, target_depth=1, use_intersection_bounds=True
    )
    _compare(row, subset, single_reference)
    strict = measure_pose_reach(
        topo,
        subset,
        model,
        SINGLE,
        target_depth=0,
        use_intersection_bounds=True,
        max_unresolved_fraction=0,
    )
    assert strict.status == 'unresolved' and strict.unresolved_upper > 0
    assert strict.volume_for(*subset).lower > 0
    with pytest.raises(ValueError, match='intersection'):
        measure_pose_reach(topo, subset, model, SINGLE, use_intersection_bounds=1)


def test_clipped_half_has_half_the_symmetric_totals(prism, single_reference):
    model, topo, owners = prism
    whole, classes = single_reference
    half = Box(point((-T, 0, Z - T)), BOX.upper)
    row = measure_pose_reach(
        topo,
        owners,
        model,
        SINGLE,
        section=half,
        target_depth=0,
        use_intersection_bounds=True,
    )
    assert row.status == 'bounded'
    _check(row.balance.outside, whole / _exact(2), whole)
    _check(row.balance.occupied, whole / _exact(2), whole)
    # Reflection in y exchanges sectors 1 and 2, leaving sector 0 fixed.
    swap = dict(zip(owners, (owners[0], owners[2], owners[1]), strict=True))
    for k, expected in classes.items():
        mirror = tuple(swap[i] for i in k)
        _check(row.volume_for(*k) + row.volume_for(*mirror), expected, whole)


def test_extreme_power_cells_keep_duplicate_nested_and_tangent_bounds():
    from devtools.benchlab.pose_intersections import _intersection
    from devtools.benchlab.probe_access_volumes import _domain

    window = Box(point((-2,) * 3), point((2,) * 3))
    cell = _domain(Model.from_spheres([], [], 0, domain=window), 8, None)
    small = Atom(0, point((0, 0, 0)), F(1, 2))
    other = Atom(1, point((F(1, 2), 0, 0)), F(1, 2))
    nested = Atom(2, point((0, 0, 0)), F(1))
    tangent = Atom(3, point((1, 0, 0)), F(1, 2))
    whole = _sphere(small.radius)
    _check(_intersection(cell, 8, (small, nested, small)), whole, whole)
    pair = _two_caps(small.radius, other.radius, _exact(F(1, 4)))
    _check(_intersection(cell, 8, (small, nested, other, small)), pair, whole)
    assert _intersection(cell, 8, (small, nested, tangent)) == ZERO


def test_joint_bounds_limit_partial_count_and_preserve_existing_proofs():
    from devtools.benchlab.pose_intersections import _joint_lower_bounds

    center = SINGLE[0].center
    trials = {i: (center, T, T) for i in 'abcd'}
    hits = {i: _exact(1) for i in trials}
    # More than three simultaneous partial witnesses requires another policy.
    assert _joint_lower_bounds((), 1, SINGLE[0], _exact(2), hits, trials) == {}


def test_uncertain_witness_shells_and_a_fixed_owner(monkeypatch):
    from devtools.benchlab import pose_intersections

    # Two nested inner sets of size 4 and 5 in a volume of 10.
    # Each can grow by 1, and an additional owner can miss up to 1/4.
    monkeypatch.setattr(pose_intersections, '_intersection', lambda *args: _exact(4))
    hits = {
        'a': _Interval(F(4), F(5)),
        'b': _Interval(F(5), F(6)),
        'full': _Interval(F(39, 4), F(10)),
        'empty': ZERO,
    }
    trials = {i: (SINGLE[0].center, T, T * 2) for i in 'ab'}
    known = pose_intersections._joint_lower_bounds(
        (), 1, SINGLE[0], _exact(10), hits, trials
    )
    assert known == {('a', 'b', 'full'): F(15, 4), ('full',): F(11, 4)}


def test_disjoint_directions_do_not_need_the_more_expensive_intersections(
    prism, monkeypatch
):
    from devtools.benchlab import pose_intersections
    from devtools.tests.test_pose_prism import _pose

    def unexpected(*args):
        pytest.fail('Disjoint directions already prove all possible classes')

    monkeypatch.setattr(pose_intersections, '_intersection', unexpected)
    model, topo, owners = prism
    row = measure_pose_reach(
        topo,
        owners,
        model,
        (_pose(False),),
        target_depth=0,
        use_cap_bounds=True,
        use_intersection_bounds=True,
    )
    assert row.status == 'bounded' and row.shared == ZERO

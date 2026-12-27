"""Analytic and geometric controls on a frozen spatial window."""

from dataclasses import replace
from fractions import Fraction as F
from itertools import combinations

import pytest

from devtools.benchlab.bounded_feature_ownership import _capture, _gates
from devtools.benchlab.chamber_atom_roles import _tube_model
from devtools.benchlab.fixed_pose_space import fixed_pose_balance
from devtools.reference_validator.model import Atom, Box, Model, Tetrahedron, point
from devtools.reference_validator.power_contracts import bounding_box, domain_planes
from devtools.reference_validator.verify._interval import _exact, _Interval, _pi
from devtools.reference_validator.verify.boundary_volume import coefficient
from devtools.reference_validator.verify.edge_volume import triangle_flux
from devtools.reference_validator.verify.geometry import (
    _squared,
    point_is_free,
    segment_is_free,
    volume,
)
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import locate_anchor

PI = _pi(80)
ZERO = _exact(0)


def _check(got, truth):
    assert max(got.lower, truth.lower) <= min(got.upper, truth.upper)
    width = got.upper - got.lower
    assert width <= F(1, 10**12)
    if truth.lower > 0:
        assert got.lower > 0 and width <= got.lower / 10**9
    else:
        assert got == ZERO


def _sphere(r):
    return PI * _exact(F(4, 3) * r**3)


def _cap(r, h):
    return PI * _exact(h**2 * (r - h / 3))


def _partition(model, pose, cut):
    box = bounding_box(model)
    left = Box(box.lower, (cut, *box.upper[1:]))
    right = Box((cut, *box.lower[1:]), box.upper)
    rows = [
        fixed_pose_balance(model, pose, section=side) for side in (None, left, right)
    ]
    assert len({r.domain_key for r in rows}) == 3
    assert all(r.reference == model and r.pose == pose for r in rows)
    parent, a, b = rows
    for key in ('empty', 'occupied', 'clash'):
        _check(getattr(parent, key), getattr(a, key) + getattr(b, key))
    for row in rows:
        _check(row.pose_volume, row.occupied + row.clash + row.outside)
    return rows


def _empty_half(d):
    # Four octants of each radius and four quarter-lenses in a half-box.
    a, b = F(1, 4), F(5, 16)
    lens = (a + b - d) ** 2 * (d**2 + 2 * d * (a + b) - 3 * (a - b) ** 2) / (12 * d)
    return _exact(F(9, 16) * d) - PI * _exact(F(2, 3) * (a**3 + b**3) - lens)


@pytest.mark.parametrize('shift', [0, 1])
@pytest.mark.parametrize('case', ['original', 'buried', 'offset'])
def test_fixed_chambers_split_pose_and_preserve_invariant_empty_volume(case, shift):
    model, cut = _tube_model(case)
    r = F(0.1)
    delta = shift * r / 2
    pose = (Atom(0, point((cut + delta, 0, 0)), r),)
    whole, a, b = _partition(model, pose, cut)
    _check(whole.pose_volume, _sphere(r))
    _check(whole.pose_fraction, _exact(1))
    _check(whole.outside, ZERO)
    for row, sign in ((a, -1), (b, 1)):
        reference = _empty_half(F(1, 2) - sign * cut)
        part = _cap(r, r + sign * delta)
        _check(row.empty, reference)
        _check(row.occupied, part)
        _check(row.clash, ZERO)
        _check(row.outside, _sphere(r) - part)
        _check(row.space_fraction, part / reference)
        _check(row.pose_fraction, part / _sphere(r))
    topo = _capture(model)
    (channel,) = [k for k in topo if topo[k].feature_type == 'channel']
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        resident = topo.evaluate_feature_pose(
            channel,
            puw.quantity([[float(v) for v in pose[0].center]], 'nm'),
            puw.quantity([float(r)], 'nm'),
            pose_id='sphere',
            cutoff=puw.quantity(0, 'nm'),
        )['occupancy']

    def bounds(key):
        return tuple(
            F(puw.get_value(v, to_unit='nm**3')) for v in resident[key]['interval']
        )

    lo, hi = bounds('occupied_volume')
    assert lo <= whole.occupied.lower <= whole.occupied.upper <= hi
    lo, hi = bounds('reference_volume')
    if case == 'buried':
        assert (whole.empty.lower - hi) * 1000 == pytest.approx(66.500196, abs=1e-6)
    else:
        assert lo <= whole.empty.lower <= whole.empty.upper <= hi


def test_even_an_invisible_site_can_move_a_rebuilt_hull():
    model, _ = _tube_model('original')
    tip = Atom(12, (-F(5, 8), -F(3, 8), -F(3, 8)), F(1, 16))
    parent = model.atoms[0]
    assert _squared(parent.center, tip.center) < (parent.radius - tip.radius) ** 2
    extra = Model.from_spheres(
        [a.center for a in (*model.atoms, tip)],
        [a.radius for a in (*model.atoms, tip)],
        model.probe,
        domain=model.domain,
    )
    pose = (Atom(4, point((0, 0, 0)), F(1, 8)),)
    original = fixed_pose_balance(model, pose)
    frozen = fixed_pose_balance(extra, pose)
    moved = fixed_pose_balance(extra.with_center_hull(), pose)
    assert frozen.domain_key == original.domain_key != moved.domain_key
    assert frozen.reference.digest != original.reference.digest
    _check(frozen.empty, original.empty)
    _check(frozen.space_fraction, original.space_fraction)
    assert moved.empty.lower > frozen.empty.upper
    _check(moved.occupied, frozen.occupied)
    reordered = replace(extra, atoms=extra.atoms[::-1], probe=F(1, 4))
    again = fixed_pose_balance(reordered, pose)
    assert again.domain_key == frozen.domain_key
    _check(again.empty, frozen.empty)
    _check(again.occupied, frozen.occupied)


def _inside(model, center, radius):
    for *normal, offset in domain_planes(model):
        d = offset - sum(n * x for n, x in zip(normal, center, strict=True))
        assert d > 0 and d * d > radius * radius * sum(n * n for n in normal)


def _in_dry(model, cells, ball):
    # The pose lies wholly outside reference atoms. Integrate its complement
    # on each dry simplex directly, without the resident power partition.
    total = ZERO
    for cell in cells:
        if cell['region_ids'] or cell['rule'] == 'flat':
            continue
        vertices = tuple(model.atoms[i].center for i in cell['atom_indices'])
        size = volume(Tetrahedron(vertices))
        free = ZERO
        for k, opposite in enumerate(vertices):
            face = vertices[:k] + vertices[k + 1 :]
            if coefficient(opposite, face) < 0:
                face = face[::-1]
            free += triangle_flux(ball.center, ball.radius, face, 256)
        total += (_exact(size) - free).clip(F(0), size)
    return total


def test_entire_wall_pose_is_reached_even_with_a_dry_part():
    ball = Atom(0, point([F(i, 64) for i in (-19, 17, 1)]), F(0.1))
    source = point([F(i, 64) for i in (-20, 10, 0)])
    core = point((-F(5, 16), 0, 0))
    inside = point([F(i, 64) for i in (-19, 22, 1)])
    small = F(1, 64)
    assert _squared(inside, ball.center) < (ball.radius - small) ** 2
    for name in ('original', 'buried'):
        model, _ = _tube_model(name)
        assert segment_is_free(model, core, source)
        assert model.probe > ball.radius
        assert _squared(source, ball.center) < (model.probe - ball.radius) ** 2
        _inside(model, ball.center, ball.radius)
        topo = _capture(model)
        (channel,) = [k for k in topo if topo[k].feature_type == 'channel']
        if name == 'buried':
            cells = topo.dfnd.dfn.region_graph['cells']
            ids = (2, 3, 7, 12)
            (cell,) = [c for c in cells if tuple(sorted(c['atom_indices'])) == ids]
            assert not cell['region_ids'] and cell['rule'] != 'flat'
            tet = Tetrahedron(tuple(model.atoms[i].center for i in ids))
            _inside(replace(model, domain=tet), inside, small)
        physical = fixed_pose_balance(model, (ball,))
        _check(physical.occupied, _sphere(ball.radius))
        _check(physical.pose_fraction, _exact(1))
        row = topo.evaluate_feature_pose(
            channel,
            puw.quantity([list(map(float, ball.center))], 'nm'),
            puw.quantity([float(ball.radius)], 'nm'),
            pose_id='wall',
            cutoff=puw.quantity(0, 'nm'),
        )
        value = row['occupancy']['occupied_volume']
        assert value['status'] == 'bounded'
        lo, hi = (F(puw.get_value(q, to_unit='nm**3')) for q in value['interval'])
        if name == 'original':
            assert lo <= physical.occupied.lower <= physical.occupied.upper <= hi
        else:
            assert 0 < lo <= hi < physical.occupied.lower - _sphere(small).upper
            dry = _in_dry(model, cells, ball)
            assert dry.lower > _sphere(small).upper
            _check(dry + _Interval(lo, hi), _sphere(ball.radius))
            assert float(dry.lower * 1000) == pytest.approx(0.6641838252, abs=1e-9)


def test_unions_order_caps_clashes_and_zero_denominators():
    domain = Box(point((-1,) * 3), point((1,) * 3))
    r = F(1, 4)
    model = Model.from_spheres([(0, 0, 0)], [r], F(1, 8), domain=domain)
    # Equal spheres separated by r share two caps of height r/2.
    pose = tuple(Atom(i, point((x, 0, 0)), r) for i, x in ((0, r), (2, 2 * r), (7, r)))
    ball, lens = _sphere(r), _cap(r, r / 2) * _exact(2)
    blocking = fixed_pose_balance(model, model.atoms)
    _check(blocking.occupied, ZERO)
    _check(blocking.clash, ball)
    _check(blocking.pose_fraction, ZERO)
    for atoms in (pose, pose[::-1]):
        row = fixed_pose_balance(model, atoms)
        _check(row.empty, _exact(8) - ball)
        _check(row.pose_volume, ball + ball - lens)
        _check(row.clash, lens)
        _check(row.occupied, ball + ball - lens - lens)
        _check(row.outside, ZERO)
    outside = fixed_pose_balance(model, (Atom(0, point((1 + r / 2, 0, 0)), r),))
    _check(outside.occupied, _cap(r, r / 2))
    _check(outside.outside, ball - _cap(r, r / 2))
    tangent = fixed_pose_balance(model, (Atom(0, point((1 + r, 0, 0)), r),))
    _check(tangent.occupied, ZERO)
    _check(tangent.outside, ball)
    covered = fixed_pose_balance(model, pose, section=Box((-r / 2,) * 3, (r / 2,) * 3))
    assert covered.empty == ZERO and covered.space_fraction is None
    _check(covered.pose_fraction, ZERO)
    absent = fixed_pose_balance(
        model, pose, section=Box(point((2,) * 3), point((3,) * 3))
    )
    assert absent.empty == ZERO and absent.space_fraction is None
    _check(absent.outside, absent.pose_volume)
    with pytest.raises(ValueError):
        fixed_pose_balance(model, ())
    with pytest.raises(ValueError):
        fixed_pose_balance(model, (pose[0], pose[0]))
    with pytest.raises(ValueError):
        fixed_pose_balance(model, (replace(pose[0], radius=F(0)),))


def test_one_ball_can_fill_clash_and_extend_outside_simultaneously():
    r = F(1, 4)
    domain = Box(point((-1,) * 3), point((0, 1, 1)))
    model = Model.from_spheres([(-r, 0, 0)], [r], F(1, 8), domain=domain)
    row = fixed_pose_balance(model, (Atom(0, point((0, 0, 0)), r),))
    # The reference ends at the cut. Both caps of the lens lie on the left.
    ball, lens = _sphere(r), _cap(r, r / 2) * _exact(2)
    _check(row.pose_volume, ball)
    _check(row.outside, ball * _exact(F(1, 2)))
    _check(row.clash, lens)
    _check(row.occupied, ball * _exact(F(1, 2)) - lens)
    _check(row.pose_fraction, _exact(F(3, 16)))
    _check(row.occupied + row.clash + row.outside, ball)


def _owner(topo, x):
    return locate_anchor(
        topo.dfnd, puw.quantity(list(map(float, x)), 'nm'), backend='python'
    )['component_id']


def test_gates_have_equal_spatial_fills_and_three_different_sweep_owners():
    model = _gates()
    # The closest central site imposes x² > gap² everywhere in the hull.
    a, b, c = (
        model.atoms[4].center[0],
        model.atoms[1].center[1],
        model.atoms[4].center[2],
    )
    assert [atom.center for atom in model.atoms] == [
        (0, -b, 0),
        (0, b, 0),
        (-a, 0, c),
        (-a, 0, -c),
        (a, 0, c),
        (a, 0, -c),
    ]
    (r,) = {atom.radius for atom in model.atoms}
    p, t = model.probe, F(1, 1024)
    assert (r + p) ** 2 - b * b - c * c > 0
    left = point((-F(3, 8), 0, F(1, 8)))
    near = point((0, 0, F(101, 512)))
    gap = point((0, 0, 0))
    # Every test ball lies wholly in the empty hull.
    rows = []
    for q in (left, near, gap):
        _inside(model, q, t)
        assert all(_squared(q, atom.center) > (r + t) ** 2 for atom in model.atoms)
        pose = (Atom(0, q, t),)
        whole, x, y = _partition(model, pose, 0)
        _check(whole.occupied, _sphere(t))
        _check(whole.pose_fraction, _exact(1))
        _check(x.empty, y.empty)
        _check(x.pose_fraction, _exact(1 if q == left else F(1, 2)))
        _check(y.pose_fraction, _exact(0 if q == left else F(1, 2)))
        rows.append(whole)
    assert volume(model.domain) == F(8, 3) * a * b * c
    _check(rows[0].space_fraction, rows[1].space_fraction)
    _check(rows[1].space_fraction, rows[2].space_fraction)
    # Left ball fits a probe from its side. No right-hand center can reach it.
    assert point_is_free(model, left) and -left[0] > p + t and t < p
    # A free probe from each side contains the complete near ball.
    witnesses = [point((s * F(35, 256), 0, near[2])) for s in (-1, 1)]
    assert segment_is_free(model, left, witnesses[0])
    for witness in witnesses:
        assert point_is_free(model, witness) and _squared(witness, near) < (p - t) ** 2
    # A center reaching the origin ball would be within p+t of the origin,
    # hence blocked by the nearer central atom.
    assert (p + t) ** 2 + b * b < (r + p) ** 2
    topo = _capture(model)
    pockets = [i for i in topo if topo[i].feature_type == 'pocket']
    assert len(pockets) == 2
    view = topo.get_swept_volume(pockets, depth=9)

    assert (
        _owner(topo, left) == _owner(topo, witnesses[0]) != _owner(topo, witnesses[1])
    )
    assert {_owner(topo, x) for x in witnesses} == {
        row['component_id'] for row in view['owners'].values()
    }
    low, high = (
        F(puw.get_value(v, to_unit='nm**3')) for v in view['overlap']['interval']
    )
    assert low > 0 and high >= _sphere(t).lower
    assert rows[0].empty.lower > F(
        puw.get_value(view['union']['interval'][1], to_unit='nm**3')
    )
    # An exactly balanced spatial split hides four distinct reach classes.
    right = point((-left[0], *left[1:]))
    assert segment_is_free(model, right, witnesses[1])
    assert _owner(topo, right) == _owner(topo, witnesses[1])
    centers = (left, right, near, gap)
    assert all(_squared(u, v) > (2 * t) ** 2 for u, v in combinations(centers, 2))
    balls = tuple(Atom(i, q, t) for i, q in enumerate(centers))
    whole, x, y = _partition(model, balls, 0)
    _check(whole.occupied, _sphere(t) * _exact(4))
    _check(whole.pose_fraction, _exact(1))
    for half in (x, y):
        _check(half.pose_fraction, _exact(F(1, 2)))

    # At 1.6 Å all probe centers are farther than p+t from x=0.
    # Both axial-side controls remain reachable by their respective owners.
    larger = replace(model, probe=F(0.16))
    p = larger.probe
    assert (p + t) ** 2 < (r + p) ** 2 - b * b - c * c
    assert point_is_free(larger, left) and point_is_free(larger, right)
    again = fixed_pose_balance(larger, balls)
    assert again.domain_key == whole.domain_key
    _check(again.occupied, whole.occupied)
    _check(again.space_fraction, whole.space_fraction)
    topo = _capture(larger)
    pockets = [i for i in topo if topo[i].feature_type == 'pocket']
    assert len(pockets) == 2
    view = topo.get_swept_volume(pockets, depth=6)
    assert {_owner(topo, left), _owner(topo, right)} == {
        row['component_id'] for row in view['owners'].values()
    }
    assert view['overlap']['status'] == 'exact'
    assert all(
        puw.get_value(v, to_unit='nm**3') == 0 for v in view['overlap']['interval']
    )

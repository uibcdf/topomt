"""Probe two prescribed top anchors without borrowing the split height."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import u_join_study as study
from devtools.benchlab import u_section_reference as ref
from devtools.benchlab.face_join import FaceJoin, top_anchors
from devtools.benchlab.slab_exits import SlabExits
from devtools.benchlab.transverse_exits import section
from devtools.reference_validator.model import Box, Model, point
from devtools.reference_validator.verify.geometry import segment_is_free

A = point([F(-1, 2), 0, 1])
B = point([F(1, 2), 0, 1])
TANGENT = F(13, 16)
EPS = F(1, 10**9)


def pair(dx=F(0)):
    return Model.from_spheres(
        [[dx, 0, 1], [0, 0, F(1, 4)]],
        [F(3, 16), F(3, 16)],
        F(1, 8),
        domain=Box(point([-1, F(-1, 4), 0]), point([1, F(1, 4), 1])),
    )


def test_straight_witness_separator_and_slab_each_decide_a_trial():
    solver = FaceJoin(pair(), A, B)
    assert solver.decide(F(5, 8)) == (True, 'path')
    assert solver.decide(TANGENT) == (False, 'barrier')
    assert solver.decide(TANGENT - EPS) == (True, 'slab')
    assert solver.decide(TANGENT + EPS) == (False, 'barrier')
    for floor in (TANGENT - EPS, TANGENT, TANGENT + EPS):
        assert solver.spatial(floor) == (floor < TANGENT)


def test_hole_in_a_separator_cannot_establish_connection():
    # Moving the upper obstacle opens the midpoint, but blocks x=1/4.
    model = pair(F(1, 4))
    b = point([F(3, 4), 0, 1])
    a = point([-F(3, 4), 0, 1])
    solver = FaceJoin(model, a, b)
    assert solver.decide(TANGENT) == (False, 'slab')
    assert solver.decide(TANGENT - EPS) == (True, 'slab')


def test_floor_can_be_disconnected_after_a_join():
    model = pair()
    floor = F(1, 4)
    lo, hi = [point([p[0], 0, floor]) for p in (A, B)]
    plane = section(model, {'a': lo, 'b': hi}, (0, 0, 1))
    assert len(set(plane['stations'].values())) == 2
    assert not segment_is_free(model, lo, hi)
    solver = FaceJoin(model, A, B)
    assert solver.decide(floor) == (True, 'slab')
    assert solver.spatial(floor)


def test_exact_tangency_and_incomplete_search():
    model = pair()
    a, b = top_anchors(model)
    assert a[0] < 0 < b[0] and a[2] == b[2] == 1
    for left, right in ((A, B), (B, A), (a, b)):
        solver = FaceJoin(model, left, right)
        result = solver.search(EPS)
        assert result['status'] == 'resolved'
        assert F(result['separate_nm']) == TANGENT
        assert 0 < TANGENT - F(result['connected_nm']) <= EPS
        partial = solver.search(EPS, max_steps=2)
        assert partial['status'] == 'unresolved'
        assert F(partial['connected_nm']) < TANGENT <= F(partial['separate_nm'])


def test_invalid_anchors_budgets_and_empty_top():
    model = pair()
    with pytest.raises(ValueError, match='free'):
        FaceJoin(model, A, point([0, 0, 1]))
    with pytest.raises(ValueError, match='top'):
        FaceJoin(model, A, point([0, 0, F(5, 8)]))
    with pytest.raises(ValueError, match='distinct'):
        FaceJoin(model, A, A)
    with pytest.raises(ValueError, match='floor'):
        FaceJoin(model, A, B).decide(F(-1, 2))
    with pytest.raises(ValueError, match='budget'):
        FaceJoin(model, A, B).search(F(0))
    with pytest.raises(ValueError, match='budget'):
        FaceJoin(model, A, B).search(EPS, max_steps=-1)
    blocked = Model.from_spheres([[0, 0, 1]], [2], F(1, 8), domain=model.domain)
    with pytest.raises(ValueError, match='two'):
        top_anchors(blocked)
    with pytest.raises(ValueError, match='opening'):
        SlabExits(model).cut({'middle': point([0, 0, F(5, 8)])}, (0, 0, 1), F(1, 9))


def test_first_join_both_sides_have_independent_clipped_certificates():
    model = pair()
    search = FaceJoin(model, A, B).search(EPS)
    proof = study.certify(model, (A, B), search)
    assert proof['connected']['regions'] == 1
    assert proof['separate']['regions'] == 2
    with pytest.raises(ArithmeticError, match='separate'):
        study.certify(model, (A, B), dict(search, separate_nm=str(TANGENT - EPS / 2)))


def test_both_arms_recovered_before_comparing_with_the_reference(monkeypatch):
    models = {k: ref.model(k) for k in ref.CASES}
    expected = {k: ref.thresholds(m)['split'] for k, m in models.items()}

    def forbidden(*args, **kwargs):
        pytest.fail('The search must not use the prescribed path or heights')

    for key in ('path', 'thresholds', 'targets'):
        monkeypatch.setattr(ref, key, forbidden)
    for name, model in models.items():
        result = study.estimate(model)
        assert result['family'] == 'channel'
        assert len(set(result['mouths'].values())) == (2 if name == 'original' else 3)
        assert len(set(result['selected'])) == 2
        search = result['search']
        lo, hi = F(search['connected_nm']), F(search['separate_nm'])
        assert search['status'] == 'resolved'
        assert 0 < hi - lo <= EPS
        assert lo < F(expected[name][0]) <= F(expected[name][1]) < hi
        assert result['spatial'] == {'connected': True, 'separate': False}
        assert len(search['trials']) <= 50
        for row in search['trials']:
            assert (F(row['floor_nm']) <= lo) == row['connected']

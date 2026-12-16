"""Probe two prescribed top anchors without borrowing the split height."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import u_join_study as study
from devtools.benchlab import u_section_reference as ref
from devtools.benchlab.face_join import FaceJoin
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
    automatic = FaceJoin(model)
    a, b = automatic.a, automatic.b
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
        FaceJoin(blocked)
    with pytest.raises(ValueError, match='both anchors'):
        FaceJoin(model, A)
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


def test_proved_midpoint_connection_does_not_need_a_whole_domain_cut(monkeypatch):
    # Omit the lower ball so that the very first straight crossing is clear.
    model = Model.from_spheres([[0, 0, 1]], [F(3, 16)], F(1, 8), domain=pair().domain)
    solver = FaceJoin(model, A, B)

    def unexpected(*args):
        pytest.fail('Inclusion already proves connectivity at the bottom')

    monkeypatch.setattr(solver, 'spatial', unexpected)
    answer = solver.search(EPS, max_steps=1)
    assert answer['status'] == 'unresolved'
    assert F(answer['connected_nm']) == F(1, 2)


def test_unknown_bottom_is_checked_even_when_the_search_budget_is_empty():
    solver = FaceJoin(pair(), A, B)
    result = solver.search(EPS, max_steps=0)
    assert result['status'] == 'unresolved'
    assert any(F(t['floor_nm']) == 0 and t['connected'] for t in result['trials'])
    wall = Model.from_spheres(
        [[0, 0, F(1, 2)]], [F(1, 2)], F(1, 8), domain=pair().domain
    )
    for steps in (0, 8):
        with pytest.raises(ValueError, match='disconnected'):
            FaceJoin(wall, A, B).search(EPS, max_steps=steps)


def test_automatic_anchors_and_deferred_bottom_preserve_all_refinement_steps():
    raw = (ref.ROOT / 'devguide/evidence/dfnd_u_join_initial_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '24f146c48a70bb2a41214af1328fbd9991de648346624d231d12dcaea3c76bb8'
    )
    original = json.loads(gzip.decompress(raw))
    latest = (ref.CASE / 'join_v1.json.gz').read_bytes()
    assert (
        sha256(latest).hexdigest()
        == '6a0f0f5e46b3798435d42adde9b0ed0b1247a107608ecf6533690c2af029fe11'
    )
    saved = json.loads(gzip.decompress(latest))
    assert (
        saved['protocol_sha256']
        == sha256((ref.CASE / 'join_protocol.md').read_bytes()).hexdigest()
    )
    assert saved['reference_sha256'] == ref.RECEIPT
    assert set(saved['cases']) == set(original['cases']) == set(ref.CASES)
    for name, baseline in original['cases'].items():
        solver = FaceJoin(ref.model(name))
        assert (solver.a, solver.b) == study._read_points(baseline)
        result = solver.search(study.WIDTH)
        assert result['trials'] == baseline['search']['trials'][1:]
        current = saved['cases'][name]
        assert result == current['search']
        assert current['reference'] == baseline['reference']
        assert current['model'] == solver.model.digest
        assert current['anchors_nm'] == baseline['anchors_nm']
        assert current['path_nm'] == baseline['path_nm']
        for key, expected in study.ENDS.items():
            receipt = current['reference'][key]
            anchors = receipt['locations']
            assert receipt['regions'] == (1 if expected else 2)
            assert (anchors['a']['region'] == anchors['b']['region']) == expected
        path = [point(list(map(F, p))) for p in current['path_nm']]
        assert (path[0], path[-1]) == (solver.a, solver.b)
        assert min(p[2] for p in path) == F(result['connected_nm'])
        assert all(segment_is_free(solver.model, a, b) for a, b in zip(path, path[1:]))
        for t in result['trials'][1:]:
            assert t['method'] in ('path', 'barrier')
            assert solver.spatial(F(t['floor_nm'])) == t['connected']
        for field in ('connected_nm', 'separate_nm'):
            assert result[field] == baseline['search'][field]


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

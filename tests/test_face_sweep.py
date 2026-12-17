"""Check entire top-face partitions and distinguish ties from close transitions."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations

import pytest

from devtools.benchlab import lattice_sweep as study
from devtools.benchlab.face_join import FaceJoin
from devtools.benchlab.face_sweep import FaceSweep
from devtools.benchlab.simple_cubic_lattice import model_at
from devtools.benchlab.slab_exits import SlabExits
from devtools.reference_validator.model import Box, Model, point

EPS = F(1, 10**9)
COARSE = F(1, 64)
GATE = F(3, 16)
SINGLES = [[0], [1], [2], [3]]
CYCLE = [[0, 1], [0, 2], [1, 3], [2, 3]]


@pytest.mark.parametrize('step,n', [(1, 1), (4, 0), (5, 0)])
def test_no_pair_is_not_a_zero_depth_event(step, n):
    solver = FaceSweep(model_at(step))
    result = solver.search(EPS)
    assert len(solver.anchors) == n
    assert result['events'] == result['disconnected'] == []
    assert len(result['trials']) == 1


@pytest.mark.parametrize('step,gate', [(2, F(0)), (3, GATE)])
def test_one_partition_change_and_two_indirect_diagonals(step, gate):
    solver = FaceSweep(model_at(step))
    assert solver.partition(gate)['groups'] == SINGLES
    deeper = solver.partition(gate + EPS)
    assert deeper['groups'] == [[0, 1, 2, 3]]
    assert deeper['paths'] == CYCLE
    result = solver.search(EPS)
    assert result['status'] == 'resolved'
    assert not result['disconnected']
    assert len(result['trials']) == 31
    (event,) = result['events']
    assert event['pairs'] == list(map(list, combinations(range(4), 2)))
    assert F(event['separate_nm']) == gate
    assert 0 < F(event['connected_nm']) - gate <= EPS
    assert event['before'] == SINGLES and event['after'] == [[0, 1, 2, 3]]


def test_two_different_depths_can_hide_in_one_coarse_interval():
    solver = FaceSweep(study.compressed())
    assert len(solver.search(COARSE)['events']) == 1
    first, second = solver.search(EPS)['events']
    assert first['pairs'] == [[0, 2], [1, 3]]
    assert first['after'] == second['before'] == first['pairs']
    assert second['pairs'] == [[0, 1], [0, 3], [1, 2], [2, 3]]
    assert F(first['separate_nm']) == GATE
    assert F(first['connected_nm']) < F(second['separate_nm'])
    gate_squared = F(5, 16) ** 2 - F(63, 256) ** 2
    assert (
        F(second['separate_nm']) ** 2 <= gate_squared < F(second['connected_nm']) ** 2
    )


def _toy(x, z, radius):
    return Model.from_spheres(
        [[x, 0, z]],
        [radius],
        F(1, 8),
        domain=Box(point([-1, F(-1, 4), 0]), point([1, F(1, 4), 1])),
    )


def test_open_midplane_is_inconclusive_and_needs_spatial_check():
    solver = FaceSweep(_toy(F(1, 4), 1, F(3, 16)))
    result = solver.partition(GATE)
    assert result['groups'] == [[0], [1]]
    assert result['method'] == 'slab'
    assert solver.partition(GATE + EPS)['groups'] == [[0, 1]]


def test_persistent_separation_and_exhausted_budget_are_distinct():
    solver = FaceSweep(_toy(0, F(1, 2), F(1, 2)))
    for steps in (0, 8):
        result = solver.search(EPS, max_steps=steps)
        assert result['disconnected'] == [[0, 1]]
        assert not result['events']
    partial = FaceSweep(_toy(0, 1, F(3, 16))).search(EPS, max_steps=0)
    assert partial['status'] == 'unresolved'
    assert not partial['disconnected']
    assert F(partial['events'][0]['connected_nm']) == 1
    with pytest.raises(ValueError, match='budget'):
        solver.search(EPS, max_steps=-1)
    with pytest.raises(ValueError, match='width'):
        solver.search(F(0))
    with pytest.raises(ValueError, match='depth'):
        solver.partition(F(2))


def test_certify_groups_checks_identity_even_when_counts_match():
    solver = FaceSweep(study.compressed())
    sample = solver.partition(GATE + EPS)
    assert study.certify(solver, sample)['regions'] == 2
    with pytest.raises(ArithmeticError, match='partition'):
        study.certify(solver, dict(sample, groups=[[0, 1], [2, 3]]))


def test_public_owner_keeps_four_physical_openings_and_no_mouth_children():
    solver = FaceSweep(model_at(3))
    row = study.original(solver)
    assert row['public'] == {'percolating': 1}
    assert row['reference']['openings'] == 24
    assert len({entry['opening'] for entry in row['selected']}) == 4
    for entry in row['selected']:
        assert entry['patches']
        assert entry['parent'] == 'PRC-1'
        assert entry['mouth_id'] is None


def test_prediction_guard_rejects_a_fictitious_early_diagonal():
    solver = FaceSweep(study.compressed())
    results = study.estimate(solver)
    study.check_predictions(solver, results)
    results['fine']['events'][0]['pairs'].append([0, 3])
    with pytest.raises(ArithmeticError, match='pair'):
        study.check_predictions(solver, results)


def test_six_individual_searches_have_the_same_bounds_as_one_sweep():
    for model in (model_at(3), study.compressed()):
        solver = FaceSweep(model)
        result = solver.search(EPS)
        for i, j in combinations(range(4), 2):
            pair = FaceJoin(model, solver.anchors[i], solver.anchors[j]).search(EPS)
            (event,) = (e for e in result['events'] if [i, j] in e['pairs'])
            for bound in ('separate_nm', 'connected_nm'):
                assert F(event[bound]) == solver.top - F(pair[bound])


def test_frozen_search_replays_all_six_cases_and_every_spatial_decision():
    raw = (study.CASE / 'sweep_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '4ec53775e52b2680d13d729c02d949e727fd77c2fb83c36c7a15fdb8ec5a80c0'
    )
    saved = json.loads(gzip.decompress(raw))
    assert (
        saved['protocol_sha256']
        == sha256((study.CASE / 'sweep_protocol.md').read_bytes()).hexdigest()
        == study.PLAN
    )
    assert saved['input_sha256'] == study.INPUT
    assert set(saved['cases']) == {'1', '2', '3', '4', '5', 'compressed'}
    for name, case in saved['cases'].items():
        model = study.compressed() if name == 'compressed' else model_at(int(name))
        assert case['model'] == model.digest
        solver = FaceSweep(model)
        search = study.estimate(solver)
        assert search == case['search']
        assert study.check_predictions(solver, search) == case['threshold_squared_nm2']
        original = case['original']
        expected = {'4': {'void': 8}, '5': {}}.get(name, {'percolating': 1})
        assert original['public'] == expected
        assert original['reference']['openings'] == {'1': 1, '4': 0, '5': 0}.get(
            name, 24
        )
        assert len(original['selected']) == len(solver.anchors)
        assert all(p['mouth_id'] is None for p in original['selected'])
        endpoints = {
            event[bound]
            for result in search.values()
            for event in result['events']
            for bound in ('separate_nm', 'connected_nm')
            if F(event[bound])
        }
        assert set(case['slabs']) == endpoints
        if not endpoints:
            continue
        slab = SlabExits(model)
        for trial in search['fine']['trials'][1:]:
            floor = solver.top - F(trial['depth_nm'])
            labels = slab.above(dict(enumerate(solver.anchors)), floor)
            expected_groups = sorted(
                sorted(i for i, v in labels.items() if v == group)
                for group in set(labels.values())
            )
            assert trial['groups'] == expected_groups

"""Depth superlevel trees and their count-preserving display on the original DFN."""

import gzip
import json
from itertools import pairwise

import pytest

from devtools.benchlab.bottom_up import bottom_up


def graph(*paths):
    adj = {}
    for path in paths:
        for a, b in pairwise(path):
            adj.setdefault(a, set()).add(b)
            adj.setdefault(b, set()).add(a)
    return adj


def events(tree):
    return [
        (row['depth'], g['event'], g['peaks'])
        for row in tree['levels']
        for g in row['groups']
        if g['event'] != 'grow'
    ]


def test_two_deep_arms_grow_and_join_at_eight():
    adj = graph(range(15), [8, 15, 16, 17, 18])
    tree = bottom_up(adj, {0})
    assert [row['depth'] for row in tree['levels']] == list(range(15, -1, -1))
    assert tree['levels'][0]['groups'] == []
    assert events(tree) == [
        (14, 'birth', [14]),
        (12, 'birth', [18]),
        (8, 'merge', [14, 18]),
    ]
    order = tree['region_order']
    assert set(order) == set(adj) and len(order) == len(adj)
    for row in tree['levels']:
        active = [v for v, d in tree['depths'].items() if d >= row['depth']]
        assert sorted(v for g in row['groups'] for v in g['region_ids']) == sorted(
            active
        )
        for g in row['groups']:
            slots = sorted(order.index(v) for v in g['region_ids'])
            assert slots == list(range(slots[0], slots[-1] + 1))


def test_equal_peaks_parallel_passes_and_a_same_level_nonjoining_plateau():
    adj = graph(
        [0, 1, 4, 5], [0, 2, 4], [0, 1, 6], [0, 2, 6], [0, 3, 5], [0, 7, 8], [5, 8]
    )
    tree = bottom_up(adj, {0})
    births = tree['levels'][1]['groups']
    assert sorted(g['region_ids'] for g in births) == [[4, 5, 8], [6]]
    (merge,) = tree['levels'][2]['groups']
    assert merge['event'] == 'merge' and merge['peaks'] == [4, 6]
    passes = [p['region_ids'] for p in merge['plateaus'] if len(p['contacts']) >= 2]
    assert passes == [[1], [2]]
    assert merge['plateaus'][0]['contacts'] == {4: [[1, 4]], 6: [[1, 6]]}
    assert bottom_up(dict(reversed(adj.items())), {0}) == tree


def test_mouths_are_zero_distance_and_an_enclosed_component_has_undefined_depth():
    adj = graph(range(5))
    assert bottom_up(adj, {0, 4})['depths'] == {0: 0, 1: 1, 2: 2, 3: 1, 4: 0}
    sealed = bottom_up(adj, set())
    assert (
        sealed['status'] == 'enclosed'
        and sealed['depths'] is None
        and sealed['levels'] is None
    )
    assert events(bottom_up({7: set()}, {7})) == [(0, 'birth', [7])]
    with pytest.raises(ValueError):
        bottom_up(adj, {8})


def test_a_simultaneous_three_way_join_keeps_one_event_and_all_tied_maxima():
    tree = bottom_up(graph([0, 1, 2], [1, 3], [1, 4]), {0})
    assert events(tree) == [
        (2, 'birth', [2]),
        (2, 'birth', [3]),
        (2, 'birth', [4]),
        (1, 'merge', [2, 3, 4]),
    ]


def test_frozen_study_compares_complete_side_groups_after_the_sweep():
    from devtools.benchlab.bottom_up_study import OUTPUT, study

    record = study()
    saved = json.loads(gzip.decompress(OUTPUT.read_bytes()))
    assert json.loads(json.dumps(record)) == saved
    for case, size, depth, merge in [
        ('blind', 20, 7, 6),
        ('rejoined_left_blocked', 21, 6, 5),
    ]:
        row = record['cases'][case]['components'][0]
        (piece,) = row['through_route_complement']
        assert len(piece['region_ids']) == size and piece['matching_depths'] == [depth]
        below = next(cut for cut in row['tree']['levels'] if cut['depth'] == merge)
        assert any(
            g['event'] == 'merge' and set(piece['region_ids']) < set(g['region_ids'])
            for g in below['groups']
        )
    (sealed,) = [
        c
        for c in record['cases']['blind_left_blocked']['components']
        if not c['mouths']
    ]
    assert sealed['tree']['status'] == 'enclosed'
    assert sealed['anchors']['distal']['whole_group_depth'] is None
    assert not record['cases']['rejoined']['components'][0]['through_route_complement']
    for row in record['cases'].values():
        assert row['input_attribution']['references']
        for comp in row['components']:
            tree = comp['tree']
            if tree['status'] == 'enclosed':
                continue
            position = {v: i for i, v in enumerate(tree['region_order'])}
            assert sorted(position) == comp['region_ids']
            for cut in tree['levels']:
                members = [v for g in cut['groups'] for v in g['region_ids']]
                assert sorted(members) == sorted(
                    v for v, d in tree['depths'].items() if d >= cut['depth']
                )
                for group in cut['groups']:
                    slots = [position[v] for v in group['region_ids']]
                    assert max(slots) - min(slots) + 1 == len(slots)


def test_offline_sweep_preserves_prior_credit_without_executing_a_native_query():
    from devtools.benchlab.bottom_up_study import study

    ackredit = pytest.importorskip('ackredit')
    with ackredit.session('read and group a saved DFN'):
        profile = study()['cases']['blind']
        assert 'networkx:article:2008' in {
            v['item']['id'] for v in profile['through_route_attribution']['references']
        }
        assert not ackredit.get_attribution().to_dict()['items']

"""Three sources must recompute orientation and support on the same original IDs."""

import json

from devtools.benchlab.pruned_route_frontier import FOLDER
from devtools.benchlab.three_entry_frontiers import compare_entries, replay


def test_an_ideal_y_recovers_its_unique_join_and_every_noncentral_arm():
    edges = [(0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6)]
    exits = [(2, 11), (4, 12), (6, 13)]
    comparison, runs = compare_entries(edges, exits, count=50, seed_base=19)
    assert comparison['common_boundary'] == comparison['direct_choice_for_all'] == [0]
    assert comparison['agreed_arms'] == {11: [1, 2], 12: [3, 4], 13: [5, 6]}
    assert comparison['consensus_cut']['separates_all_mouths']
    assert comparison['consensus_cut']['residual'] == [[1, 2], [3, 4], [5, 6]]
    assert (
        comparison['unassigned_survivors'] == [0]
        and comparison['missing_in_some_entries'] == []
    )
    assert runs[11]['depth'][2] == runs[12]['depth'][4] == runs[13]['depth'][6] == 0
    assert all(sum(r['batch']['exited'].values()) == 50 for r in runs.values())


def test_frozen_y_preserves_the_choice_at_55_and_identifies_three_connected_arms():
    result = replay()
    comparison, runs = result['comparison'], result['entries']
    assert json.loads(json.dumps(result)) == json.loads(
        (FOLDER / 'three_entries.json').read_bytes()
    )
    assert {s: r['batch']['exited'] for s, r in runs.items()} == {
        1: {2: 9627, 3: 373},
        2: {1: 9675, 3: 325},
        3: {1: 4913, 2: 5087},
    }
    arms = comparison['agreed_arms']
    assert {m: len(ids) for m, ids in arms.items()} == {1: 24, 2: 13, 3: 10}
    assert {tuple(a) for a in arms.values()} == {
        tuple(g) for g in comparison['consensus_cut']['residual']
    }
    assert comparison['consensus_cut']['separates_all_mouths']
    assert comparison['common_boundary'] == comparison['direct_choice_for_all'] == [55]
    assert comparison['unassigned_survivors'] == [55]
    assert len(comparison['missing_in_some_entries']) == 37
    assert [r['cuts']['original']['separates_all_mouths'] for r in runs.values()] == [
        True,
        False,
        False,
    ]
    for source, r in runs.items():
        assert sum(r['batch']['exited'].values()) == r['batch']['injected'] == 10_000
        assert not r['batch']['missing_memberships'] and r['endpoints_for_both'] == [55]
        assert r['cuts']['retained']['separates_all_mouths']
        for dest, boundary in r['boundaries'].items():
            assert all(e['walkers'] > 0 for e in boundary['crossings'])
            targets = [
                e['to_region'] for e in boundary['crossings'] if e['from_region'] == 55
            ]
            assert targets == [{1: 57, 2: 53, 3: 54}[dest]] and targets[0] in arms[dest]
    for name, source in result['mouth_names'].items():
        (distal,) = result['landmarks'][name]
        assert distal in arms[source]
    (origin,) = result['landmarks']['origin']
    assert origin in runs[1]['exclusive'][2] and origin in runs[2]['exclusive'][1]
    assert origin not in runs[3]['depth']

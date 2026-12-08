"""Check shared and exclusive supports before interpreting them as a fork."""

from devtools.benchlab.pruned_route_frontier import route_frontier


def test_ideal_tree_has_one_branch_node_and_complete_integer_crossing_counts():
    result = route_frontier(
        [(0, 1), (1, 2), (1, 3)],
        [(0, 10), (2, 11), (3, 12)],
        10,
        {0: 0, 1: 1, 2: 2, 3: 2},
        count=100,
        seed=11,
    )
    assert result['shared'] == [0, 1] and result['exclusive'] == {11: [2], 12: [3]}
    assert result['common_endpoints'] == result['endpoints_for_both'] == [1]
    for m, v in [(11, 2), (12, 3)]:
        (edge,) = result['boundaries'][m]['crossings']
        assert (edge['from_region'], edge['to_region'], edge['walkers']) == (
            1,
            v,
            result['batch']['exited'][m],
        )
    assert result['cuts']['original']['separates_all_mouths']


def test_a_reversible_level_is_shared_and_one_walk_can_miss_valid_destinations():
    # Two shared regions at depth one can visit each other. Each has a
    # different place to commit. The first region has two patches to its exit.
    edges = [(0, 1), (0, 2), (1, 2), (1, 3), (1, 3), (2, 4)]
    result = route_frontier(
        edges,
        [(0, 10), (3, 11), (4, 12)],
        10,
        {0: 0, 1: 1, 2: 1, 3: 2, 4: 2},
        count=1,
        seed=2,
    )
    assert result['shared'] == [0, 1, 2] and result['endpoints_for_both'] == []
    assert result['boundaries'][11]['crossings'][0]['crossing_patches'] == 2
    assert result['boundaries'][12]['crossings'][0]['from_region'] == 2
    assert result['batch']['missing_memberships']
    assert (
        sum(r['walkers'] for b in result['boundaries'].values() for r in b['crossings'])
        == 1
    )


def test_absorbing_from_a_shared_region_and_starting_exclusive_are_accounted_for():
    result = route_frontier(
        [(0, 1), (2, 1)],
        [(0, 10), (2, 10), (0, 11), (1, 12)],
        10,
        {0: 0, 2: 0, 1: 1},
        count=100,
        seed=9,
    )
    assert result['shared'] == [0] and result['exclusive'] == {11: [], 12: [1, 2]}
    assert (
        result['boundaries'][11]['absorbed_from_shared'][0]
        == result['batch']['exited'][11]
    )
    assert result['boundaries'][12]['started_exclusive'] > 0


def test_all_eastern_memberships_and_boundary_counts_replay_from_the_saved_input():
    import json

    from devtools.benchlab.pruned_route_frontier import FOLDER, replay

    result = replay()
    assert json.loads(json.dumps(result)) == json.loads(
        (FOLDER / 'results.json').read_bytes()
    )
    assert len(result['shared']) == 25
    assert {m: len(ids) for m, ids in result['exclusive'].items()} == {2: 36, 3: 10}
    assert result['batch']['missing_memberships'] == {}
    assert result['batch']['exited'] == {2: 9627, 3: 373}
    assert result['endpoints_for_both'] == [55]
    assert result['common_endpoints'] == [23, 55, 56, 57, 81, 83]
    assert result['common_endpoint_groups'] == [[23], [55, 56, 57], [81, 83]]
    assert result['endpoint_subset_checks']['original'] == {
        'tested': 64,
        'separating': [[23, 55, 56, 57, 81, 83]],
    }
    for m, row in result['boundaries'].items():
        assert all(
            e['walkers'] and len(e['patch_ids']) == e['crossing_patches']
            for e in row['crossings']
        )
        assert (
            sum(e['walkers'] for e in row['crossings']) == result['batch']['exited'][m]
        )
    (gamma,) = result['boundaries'][3]['crossings']
    assert (gamma['from_region'], gamma['to_region'], gamma['walkers']) == (55, 54, 373)
    assert result['landmarks']['origin'] == [20] and 20 in result['exclusive'][2]

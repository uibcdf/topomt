"""Controls for the east-entry walk with pruning and reversible level steps."""

from devtools.benchlab.pruned_outward_walk import compare_pruning


def test_local_pruning_can_retain_a_closed_pair_and_strip_an_entire_dead_branch():
    edges = [(0, 1), (0, 2), (1, 2), (0, 3), (3, 4), (3, 5), (0, 6), (6, 7)]
    exits = [(0, 10), (4, 11), (5, 12)]
    result = compare_pruning(edges, exits, 10, count=1000, seed=71)
    local = result['with_exit_patches']
    assert local['removed_rounds'] == [[7], [6]]
    assert local['closed_groups'] == [[1, 2]]
    assert local['all_exit_reachable'] is False
    assert 600 < local['batch']['trapped'] < 730
    assert local['batch']['trapped'] + sum(local['batch']['exited'].values()) == 1000
    assert result['interior_only']['batch']['trapped'] == 1000
    control = result['exit_reachable_control']
    assert control['closed_groups'] == []
    assert control['surviving_regions'] == [0, 3, 4, 5]
    assert control['batch']['trapped'] == 0
    assert sum(control['batch']['exited'].values()) == 1000


def test_a_level_with_an_outlet_allows_arbitrarily_many_steps_and_eventual_escape():
    edges = [(0, 1), (0, 2), (1, 2), (2, 3), (3, 4)]
    exits = [(0, 10), (4, 11), (4, 11), (4, 12)]
    result = compare_pruning(edges, exits, 10, count=1000, seed=27)
    local = result['with_exit_patches']
    assert local['all_exit_reachable'] and local['closed_groups'] == []
    assert local['batch']['trapped'] == 0
    assert local['batch']['max_interior_steps'] > len(local['surviving_regions'])
    assert 600 < local['batch']['exited'][11] < 730
    assert result['exit_reachable_control'] is None


def test_frozen_east_entry_replays_all_counts_and_verifies_the_three_quarter_trap():
    import json
    from collections import Counter

    from devtools.benchlab.graph_arms_study import _graph
    from devtools.benchlab.junction_walk_study import SOURCE, _crossings
    from devtools.benchlab.outward_walk import route_costs
    from devtools.benchlab.pruned_outward_walk import FOLDER, replay

    result = replay()
    saved = json.loads((FOLDER / 'results.json').read_bytes())
    assert json.loads(json.dumps(result)) == saved
    local = result['with_exit_patches']
    assert [len(row) for row in local['removed_rounds']] == [3, 4, 3, 1]
    assert local['closed_groups'] == [[78, 79]]
    assert local['regions_without_exit'] == [78, 79, 80]
    assert local['batch']['trapped'] == 7508
    assert local['batch']['exited'] == {2: 2376, 3: 116}
    bare = result['interior_only']
    assert len(bare['surviving_regions']) == 61 and bare['batch']['trapped'] == 10000
    assert bare['surviving_patch_counts'] == {1: 1, 2: 0, 3: 0}
    corrected = result['exit_reachable_control']
    assert len(corrected['surviving_regions']) == 71 and not corrected['closed_groups']
    assert (
        corrected['batch']['exited'] == {2: 9627, 3: 373}
        and not corrected['batch']['trapped']
    )
    assert (
        local['surviving_patch_counts']
        == corrected['surviving_patch_counts']
        == result['original_patch_counts']
    )

    # Recompute reachability on the original graph with the earlier independent
    # minimum-retreat algorithm. Verify that its zero-retreat set agrees exactly.
    graph = json.loads(SOURCE.read_bytes())['cases']['branched_tube_y']['graph']
    comp = next(
        c for c in graph['components'] if c['component_id'] == result['component_id']
    )
    edges, exits = _crossings(graph, comp)
    adj, mouths = _graph(edges, exits)
    depth = result['depth']
    costs, _ = route_costs(adj, depth, mouths[2] | mouths[3])
    assert {v for v, cost in costs.items() if cost[0] == 0} == set(
        corrected['surviving_regions']
    )

    # The only escape from the entry level {17,18} reaches 76. From 76 the
    # route through 80 traps immediately downstream, as does half the flow via 77.
    # After the alternative move to 74 a return to the only trap entrances
    # (77 and 80 at level 3) would require decreasing the distance.
    live = set(local['surviving_regions'])
    assert [v for v, m in exits if m == result['source']] == [16]
    for v, expected in {
        16: [17, 18],
        17: [18, 76],
        18: [17],
        76: [77, 80],
        80: [79],
        77: [74, 78],
        78: [79],
        79: [78],
    }.items():
        votes = Counter(
            u
            for e in edges
            if v in e
            for u in e
            if u != v and u in live and depth[u] >= depth[v]
        )
        assert votes == Counter(expected)
    assert (adj[78] | adj[79]) & live == {77, 78, 79, 80}
    assert depth[74] == 4 and depth[77] == depth[80] == 3

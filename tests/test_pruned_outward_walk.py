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

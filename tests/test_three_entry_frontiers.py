"""Three sources must recompute orientation and support on the same original IDs."""

from devtools.benchlab.pruned_route_frontier import compare_entries


def test_an_ideal_y_recovers_its_unique_join_and_every_noncentral_arm():
    edges = [(0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6)]
    exits = [(2, 11), (4, 12), (6, 13)]
    comparison, runs = compare_entries(edges, exits, count=50, seed_base=19)
    assert comparison['common_boundary'] == comparison['direct_choice_for_all'] == [0]
    assert comparison['agreed_arms'] == {11: [1, 2], 12: [3, 4], 13: [5, 6]}
    assert (
        comparison['unassigned_survivors'] == [0]
        and comparison['missing_in_some_entries'] == []
    )
    assert runs[11]['depth'][2] == runs[12]['depth'][4] == runs[13]['depth'][6] == 0
    assert all(sum(r['batch']['exited'].values()) == 50 for r in runs.values())

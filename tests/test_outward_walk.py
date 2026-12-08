"""Check directed first passage, trapped mass and the two definitions of contact."""

from fractions import Fraction as F

from devtools.benchlab.outward_walk import outward_walk


def test_three_entries_recover_the_same_branch_on_an_ideal_tree():
    edges = [(0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6)]
    exits = [(2, 11), (4, 12), (6, 13)]
    for source in (11, 12, 13):
        row = outward_walk(edges, exits, source)
        assert list(row['exit_mass'].values()) == [F(1, 2), F(1, 2)]
        assert row['trapped_mass'] == 0 and row['shared_front'] == [0]
        assert set(row['regions'][0]['destinations']) == set(row['exit_mass'])
        for j, front in row['boundaries'].items():
            assert len(front['all_contacts']) == len(front['flowing']) == 1
            assert front['flowing'][0]['successful_flux'] == row['exit_mass'][j]


def test_trap_parallel_crossings_and_unused_same_depth_contact():
    # 0 -> 1 or 2. Region 1 can send one vote to B or C. Region 2
    # sends two votes to B and one to a blind branch. Edge 1--2 is level.
    edges = [(0, 1), (0, 2), (1, 3), (1, 4), (2, 3), (2, 3), (2, 5), (1, 2)]
    exits = [(0, 10), (3, 11), (4, 12)]
    row = outward_walk(edges, exits, 10)
    assert row['exit_mass'] == {11: F(7, 12), 12: F(1, 4)}
    assert row['traps'] == {5: F(1, 6)}
    assert row['exit_given_success'] == {11: F(7, 10), 12: F(3, 10)}
    assert row['regions'][2]['destinations'] == [11]
    assert row['regions'][2]['through'][11] == F(1, 3)
    assert row['regions'][2]['through_trapped'] == F(1, 6)
    assert [1, 2] in row['boundaries'][11]['all_contacts']
    assert not any(
        {edge['from'], edge['to']} == {1, 2}
        for edge in row['boundaries'][11]['flowing']
    )


def test_arrival_and_exit_at_a_patch_are_distinct_boundary_rules():
    e = [(0, 1), (1, 2)]
    sinks = [(0, 5), (1, 6), (2, 7)]
    walk = outward_walk(e, sinks, 5)
    assert walk['exit_mass'] == {6: F(1, 2), 7: F(1, 2)}
    assert walk['boundaries'][6]['shared_absorption'] == {1: F(1, 2)}
    arrived = outward_walk(e, sinks, 5, first_touch=True)
    assert arrived['exit_mass'] == {6: F(1), 7: F(0)}
    assert arrived['regions'][2]['visit'] == 0


def test_diagnostic_distinguishes_a_level_step_from_a_necessary_retreat():
    from devtools.benchlab.outward_walk import route_costs

    links = {0:{1,2,3}, 1:{0,2}, 2:{0,1,4}, 3:{0}, 4:{2}}
    depths = {0:0,1:1,2:1,3:1,4:2}
    costs, towards_mouth = route_costs(links, depths, {4})
    assert costs[0] == (0,0,2) and costs[4] == (0,0,0)
    assert costs[1] == (0,1,2) and towards_mouth[1] == 2
    assert costs[3] == (1,0,3) and towards_mouth[3] == 0

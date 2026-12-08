"""Downhill paths must terminate and reverse the admissible uphill supports."""

from devtools.benchlab.fugitive_walk import downhill_batches


def test_equal_depth_cycle_has_an_exit_and_other_hull_patches_are_reflecting():
    edges = [(0, 1), (0, 2), (1, 2), (1, 3), (2, 4), (1, 5), (5, 6)]
    exits = [(0, 10), (3, 11), (3, 11), (4, 12)]
    out = downhill_batches(edges, exits, 10, count=250, seed_base=41)
    assert out['all_reach_target'] and out['original_regions'] == 7
    assert out['shared'] == [0, 1, 2]
    for m, own in ((11, 3), (12, 4)):
        run = out['batches'][m]
        assert run['absorbed'] == 250 and run['trapped'] == 0
        assert set(run['possible_regions']) == {0, 1, 2, own}
        assert sum(run['length_histogram'].values()) == 250
        assert max(run['length_histogram']) > 2
        assert run['reverses_uphill_support']


def test_coincident_hull_support_can_absorb_without_an_interior_step():
    out = downhill_batches([], [(0, 1), (0, 2), (0, 3)], 1, count=5, seed_base=0)
    assert out['shared'] == [0]
    assert all(r['length_histogram'] == {0: 5} for r in out['batches'].values())

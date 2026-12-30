from devtools.benchlab import bent_trench_transverse_support as support


def test_section_persistence_keeps_a_lateral_piece_and_leaves_a_short_branch():
    witnesses = [{1, 2, 8}, {1, 2}, {1, 2, 9}]
    assert support.select_parts(witnesses, every=False) == {1, 2, 8, 9}
    assert support.select_parts(witnesses, every=True) == {1, 2}


def test_reachability_stays_inside_the_selected_parts():
    edges = [(1, 2), (2, 8), (8, 3)]
    assert support.reached({1}, {1, 2, 3}, edges) == {1, 2}
    assert support.reached({1, 3}, {1, 2, 3}, edges) == {1, 2, 3}

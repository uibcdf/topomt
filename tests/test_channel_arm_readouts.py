"""Check the independent readouts of the arms inferred on the synthetic Y."""

import json
from fractions import Fraction

from devtools.benchlab.channel_arm_readouts import FOLDER, _shortest_support, replay


def test_shortest_support_includes_both_equal_paths_and_reports_a_disconnection():
    graph = {0: {1, 2}, 1: {0, 3}, 2: {0, 3}, 3: {1, 2}, 4: set()}
    assert _shortest_support(graph, {0}, {3}) == (2, {0, 1, 2, 3})
    assert _shortest_support(graph, {0}, {4}) == (None, set())


def test_y_arm_distances_splitting_probabilities_volumes_and_bypasses():
    result = replay()
    assert result == json.loads((FOLDER / 'arm_readouts.json').read_bytes())
    north = result['arms']['north']
    assert north['remote_pair'] == ['east', 'west'] and north['hop_difference'] == [
        5,
        5,
    ]
    assert [round(100 * q, 2) for q in north['conditional_first_exit']] == [
        44.28,
        44.32,
    ]
    for name, expected in [('east', 30.532), ('north', 10.158), ('west', 10.795)]:
        bounds = result['arms'][name]['volume_A3']
        assert [round(float(Fraction(v)), 3) for v in bounds] == [expected, expected]
    actual = {
        tuple(row['mouths']): (row['original_hops'], row['bypass_hops'])
        for row in result['pairs']
    }
    assert actual == {
        ('east', 'north'): (26, 28),
        ('east', 'west'): (30, 30),
        ('north', 'west'): (21, 25),
    }
    assert all(row['outside_consensus_on_shortest_bypasses'] for row in result['pairs'])
    assert all(not row['origin_on_shortest_bypass'] for row in result['pairs'])

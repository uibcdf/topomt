from fractions import Fraction

import numpy as np
import pytest

from devtools.benchlab.junction_walk import analyze_network


def _star(lengths):
    edges = []
    exits = []
    next_id = 1
    for opening, length in enumerate(lengths, 1):
        tip = 0
        for _ in range(length - 1):
            edges.append((tip, next_id))
            tip = next_id
            next_id += 1
        exits.append((tip, opening))
    return analyze_network(edges, exits)


@pytest.mark.parametrize('lengths', [(4, 4, 4), (2, 6, 8)])
def test_probabilities_and_directed_fronts_on_a_tree(lengths):
    result = _star(lengths)
    weights = [Fraction(1, i) for i in lengths]
    expected = [float(w / sum(weights)) for w in weights]
    np.testing.assert_allclose(result['fine']['q'][0], expected, atol=1e-12)
    fronts = result['fronts']
    assert fronts['band_ids'] == [0] and fronts['separates']
    assert all(f['level'] == length - 1 for f, length in zip(fronts['roots'], lengths))
    if len(set(lengths)) == 1:
        assert result['fine']['entropy_max_ids'] == [0]
    else:
        assert 0 not in result['fine']['entropy_max_ids']


def test_distinguish_lumpability_from_parallel_crossings_and_check_visits():
    edges = [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)]
    exits = [(0, 10), (3, 20)]
    exact = analyze_network(edges, exits)
    assert [1, 2] in exact['groups']
    assert not exact['nonlumpable_groups']
    assert exact['max_lift_error'] < 1e-12
    biased = analyze_network([*edges, (0, 1)], exits)
    assert biased['nonlumpable_groups'] == [[1, 2]]
    assert biased['max_lift_error'] > 0
    fine = biased['fine']
    np.testing.assert_allclose(fine['visits']['all'], np.array([4, 4, 3, 3]) / 14)
    assert fine['visits']['10'][0] > fine['visits']['20'][0]
    assert fine['propagation_error'] < 1e-10
    assert biased['fronts']['status'] == 'requires_three_openings'


def test_a_mouth_can_disappear_before_the_other_two_split():
    result = analyze_network([(0, 1), (1, 2)], [(0, 1), (1, 2), (2, 3)])
    assert not result['fronts']['separates']
    assert any(f['level'] is None for f in result['fronts']['roots'])
    isolated = analyze_network([], [(6, 1), (6, 1), (6, 2)])
    np.testing.assert_allclose(isolated['fine']['q'][0], [2 / 3, 1 / 3])


def test_component_receiving_keeps_parallel_patches_and_rejects_unqualified_seams():
    from devtools.benchlab.junction_walk_study import _crossings

    graph = dict(
        openings=[dict(id=9, component_id=1, patch_ids=[3])],
        patches=[dict(id=i, on_hull=False, region_ids=[4, 8]) for i in (1, 2)]
        + [dict(id=3, on_hull=True, region_ids=[4])],
        seams=[],
    )
    comp = dict(component_id=1, nearest_depth={'4': 0, '8': 1}, opening_ids=[9])
    assert _crossings(graph, comp) == ([(4, 8), (4, 8)], [(4, 9)])
    graph['seams'].append(dict(region_ids=[4, 8]))
    with pytest.raises(ValueError, match='seam'):
        _crossings(graph, comp)

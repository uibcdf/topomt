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


def test_other_exit_odds_are_constant_along_a_tree_arm_with_one_gateway():
    lengths = (2, 6, 8)
    fine = _star(lengths)['fine']
    q = np.asarray(fine['q'])
    start = 1
    for mouth, length in enumerate(lengths):
        other = [j for j in range(3) if j != mouth]
        arm = q[start : start + length - 1, other]
        conditional = arm[:, 0] / arm.sum(axis=1)
        junction = q[0, other]
        np.testing.assert_allclose(
            conditional, junction[0] / junction.sum(), atol=1e-12
        )
        start += length - 1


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


def test_frozen_y_and_bend_separate_exit_balance_from_junction_geometry():
    import json

    from devtools.benchlab.junction_walk_study import CASE, replay

    saved = json.loads((CASE / 'junction_walk_v1/first_exit_results.json').read_bytes())
    result = replay()
    assert result['protocol_sha256'] == saved['protocol_sha256']
    for name, case in result['cases'].items():
        for key, c in case['components'].items():
            original = saved['cases'][name]['components'][key]
            assert (
                c['groups'] == original['groups'] and c['fronts'] == original['fronts']
            )
            for model in ('fine', 'macro'):
                for field in ('q', 'entropy_nats'):
                    np.testing.assert_allclose(
                        c[model][field], original[model][field], atol=1e-10, rtol=0
                    )
                for source, visits in c[model]['visits'].items():
                    np.testing.assert_allclose(
                        visits, original[model]['visits'][source], atol=1e-10, rtol=0
                    )
                assert c[model]['entropy_max_ids'] == original[model]['entropy_max_ids']
    y = result['cases']['branched_tube_y']['components']['1']
    assert [len(y['fine']['ids']), len(y['groups']), len(y['nonlumpable_groups'])] == [
        85,
        71,
        13,
    ]
    assert y['fine']['entropy_max_ids'] == [50] and y['macro']['entropy_max_ids'] == [
        82
    ]
    assert 0.032 < y['max_lift_error'] < 0.033
    f = y['fronts']
    assert not f['separates'] and f['distinct_terminals_after_removal']
    assert len(f['band_ids']) == 17 and len(f['connected_pieces']) == 5
    evaluation = y['evaluation']
    assert evaluation['front_contains_reference']
    assert 1.06 < evaluation['fine_best_witness_distances_A'][0] < 1.07
    assert 0.87 < evaluation['macro_best_witness_distances_A'][0] < 0.89
    for arm in evaluation['distal_arms'].values():
        assert arm['in_own_residual_component']
        i = y['fine']['ids'].index(arm['region_ids'][0])
        assert y['fine']['q'][i][y['openings'].index(arm['opening'])] > 0.5
    bend = result['cases']['curved_tube_120']['components']
    assert len(bend['1']['openings']) == 2 and len(bend['2']['openings']) == 1
    assert all(
        c['fronts']['status'] == 'requires_three_openings' for c in bend.values()
    )

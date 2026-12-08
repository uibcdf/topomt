"""Check junction extent on authored geometries independent of the estimator."""

import json

import pytest

from devtools.benchlab.atomic_junction_reference import LAB
from devtools.benchlab.atomic_junction_study import observe
from devtools.benchlab.channel_junction_extent import extent
from devtools.benchlab.graph_arms_study import _graph


@pytest.mark.parametrize(
    'edges, expected',
    [
        ([(0, 1), (0, 2), (0, 3), (0, 4)], [[0]]),
        ([(0, 1), (0, 2), (0, 5), (5, 6), (6, 3), (6, 4)], [[0], [6]]),
    ],
)
def test_triplet_bands_and_reported_corridors_on_known_trees(edges, expected):
    graph, mouths = _graph(edges, [(v, v) for v in (1, 2, 3, 4)])
    result = extent(graph, mouths)
    assert result['first_width'] == 0 and result['cores'] == expected
    for order in result['thinned'].values():
        assert order['zones'] == expected
        assert order['degrees'] == ([4] if len(expected) == 1 else [3, 3])


@pytest.mark.parametrize(
    'case,regions,width,degrees',
    [('four_arm_crossing', 49, 0, [4]), ('paired_channel_junctions', 52, 2, [3, 3])],
)
def test_atomic_inventory_degree_terminal_identity_and_extent(
    case, regions, width, degrees
):
    observed = json.loads(json.dumps(observe(case)))
    saved = json.loads((LAB / case / 'dfnd_v1.json').read_bytes())
    # Attribution records the installation that actually produced each run.
    for run in (observed, saved):
        assert run.pop('input_attribution')['references']
    assert observed == saved
    assert observed['reference_inventory_matches'] and observed['openings'] == 4
    assert observed['finite_components'] == 1 and observed['region_count'] == regions
    component = observed['components'][0]
    inference = component['inference']
    assert inference['first_width'] == width
    for name, cut in inference['thinned'].items():
        assert cut['degrees'] == degrees
        assert len(cut['internal_corridors']) == len(degrees) - 1
        evaluation = component['evaluation'][name]
        assert all(evaluation['distal_in_own_arm'].values())
        for zone in evaluation['zones']:
            (match,) = [c for c in zone['comparison'] if c['matches_terminal_arms']]
            assert len(match['reference_region_ids']) == zone['region_count'] == 4
            assert match['witness_half_width_A'] == 1.25
            assert match['carrier_half_width_A'] == 2.5
    if len(degrees) == 2:
        assert [x['degrees'] for x in inference['widths'] if x['valid']] == [
            [3, 3],
            [3, 3],
            [4],
            [4],
        ]


def test_y_cut_preserves_three_distal_arms_but_misses_the_spatial_landmark():
    case = 'branched_tube_y'
    record = json.loads(json.dumps(observe(case)))
    saved = LAB / case / 'fugitive_walk_v1/extent.json'
    assert record == json.loads(saved.read_bytes())
    inference = record['inference']
    assert inference['first_width'] == 7 and len(inference['initial']['zones'][0]) == 31
    cuts = [set(c['zones'][0]) for c in inference['thinned'].values()]
    assert sorted(map(len, cuts)) == [7, 8] and len(set.intersection(*cuts)) == 6
    for name in inference['thinned']:
        evaluation = record['evaluation'][name]
        assert all(evaluation['distal_in_own_arm'].values())
        match = evaluation['zones'][0]['comparison'][0]
        assert not match['reference_region_ids']
        assert match['farthest_witness_A'] > record['witness_tolerance_A']

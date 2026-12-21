"""Guard the junction comparison against choosing by reference agreement."""

import gzip
import json
from pathlib import Path

from devtools.benchlab.junction_decision import (
    choose_three,
    common_extent_groups,
    four_mouth_support,
    two_mouth_support,
)


def _candidate(x):
    return {
        'status': 'localized',
        'center_nm': [str(x), '0', '0'],
        'routes': {str(i): {'clear': True} for i in (1, 2, 3)},
    }


def _report(*names):
    return {
        'opening_ids': [1, 2, 3],
        'overlay': {'portals': {i: {'part_ids': [0, i]} for i in (1, 2, 3)}},
        'candidates': {
            name + '/near': {
                'status': 'separating',
                'anchors': {name: 0, 'construction': 1},
                'blocked_portals': [1, 2, 3],
                'pieces': [{'part_ids': [0], 'opening_ids': []}]
                + [{'part_ids': [i], 'opening_ids': [i]} for i in (1, 2, 3)],
            }
            for name in names
        },
        'part_volumes': {0: ['1', '1']},
        'volume_unit': 'nm**3',
    }


def test_uses_wall_fit_with_eligible_extent_even_if_reference_is_outside():
    chosen = choose_three(
        {'deep': _candidate(1)},
        _report('deep'),
        {'3-1': _candidate(2)},
        _report('3-1'),
    )
    assert chosen['method'] == 'wall'
    assert chosen['positions']['deep']['extent']['volumes']['common'] == ['1', '1']


def test_falls_back_to_turns_and_never_uses_a_replayed_fixed_cut():
    turns = _report('3-1')
    turns['candidates']['fixed/3-1/near'] = turns['candidates']['3-1/near']
    out = choose_three({'deep': _candidate(1)}, {}, {'3-1': _candidate(2)}, turns)
    assert out['method'] == 'turn'
    assert list(out['positions']['3-1']['extent']['candidates']) == ['3-1/near']


def test_four_mouths_preserve_first_valid_topology_and_a_broader_merge():
    def band(width, topology, valid=True):
        return {'extra_hops': width, 'valid': valid, **topology}

    pair = {
        'zones': [[3], [4]],
        'degrees': [3, 3],
        'terminal_arms': [[1, 2], [3, 4]],
        'internal_corridors': [[0, 1]],
    }
    merge = {
        'zones': [[3, 4]],
        'degrees': [4],
        'terminal_arms': [[1, 2, 3, 4]],
        'internal_corridors': [],
    }
    out = four_mouth_support(
        {
            'first_width': 1,
            'widths': [band(0, pair, False), band(1, pair), band(2, merge)],
            'thinned': {'ascending': merge, 'descending': pair},
        }
    )
    assert out['selected']['degrees'] == [3, 3]
    assert set(out['supports']) == {'width_1', 'descending'}
    assert out['broader_widths']['width_2']['degrees'] == [4]


def test_two_mouth_decision_needs_a_single_attachment_or_a_supported_bypass():
    group = {'region_ids': [7, 9], 'transit_neighbors': [1]}
    assert two_mouth_support([group])['classification'] == 'single_attachment'
    assert two_mouth_support([])['classification'] == 'unresolved'
    assert (
        two_mouth_support([], cut_status='bypass')['classification'] == 'checked_bypass'
    )


def test_common_support_respects_each_blocked_portal():
    report = {
        'overlay': {'portals': {'1': {'part_ids': [0, 1]}, '2': {'part_ids': [1, 2]}}},
        'candidates': {
            'near': {'blocked_portals': []},
            'far': {'blocked_portals': [2]},
        },
    }
    extent = {'common_parts': [0, 1, 2], 'candidates': ['near', 'far']}
    assert common_extent_groups(extent, report) == [[0, 1], [2]]


def test_frozen_panel_distinguishes_supported_extent_from_graph_support():
    path = (
        Path(__file__).parents[1]
        / 'docs/content/benchlab/synthetic/branched_tube_y'
        / 'junction_decision_v1.json.gz'
    )
    panel = json.loads(gzip.decompress(path.read_bytes()))['results']
    assert len(panel) == 10
    assert all(row['assessment']['status'] == 'passed' for row in panel.values())
    for case, method in {
        'y235': 'wall',
        'y240': 'wall',
        'dogleg': 'turn',
        'north_dogleg': 'turn',
        'dogleg_larger': 'turn',
    }.items():
        row = panel[case]
        assert row['decision']['method'] == method
        (extent,) = row['common_extent_groups'].values()
        assert len(extent) == 1
    assert panel['four_arm_crossing']['decision']['selected']['degrees'] == [4]
    pair = panel['paired_channel_junctions']
    assert pair['decision']['selected']['internal_corridors'] == [[0, 1]]
    assert pair['decision']['broader_widths']['width_4']['degrees'] == [4]
    for case in ('paired_channel_junctions', 'four_arm_crossing', 'blind', 'rejoined'):
        assert (
            panel[case]['assessment']['extent_status'] == 'unresolved_physical_boundary'
        )

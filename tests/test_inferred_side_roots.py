"""Check the incidence and area decision for a two-mouth branch."""

import gzip
import json
from fractions import Fraction as F
from pathlib import Path

from devtools.benchlab.inferred_side_roots import area_contenders, side_piece


def _cut():
    return {
        'status': 'separating',
        'pieces': [
            {'opening_ids': [3, 4], 'part_ids': [1, 2]},
            {'opening_ids': [], 'part_ids': [7, 8]},
        ],
        'anchors': {'far-0': 1, 'far-1': 1},
        'blocked_portals': [3, 9],
    }


def test_returns_one_distal_piece_when_both_attachments_join_it():
    cut = _cut()
    portals = {3: {'part_ids': [1, 7]}, 9: {'part_ids': [2, 8]}}
    answer = side_piece(cut, portals, [3, 4], ['far-0', 'far-1'])
    assert answer['status'] == 'admitted'
    assert answer['side_parts'] == [7, 8]


def test_refuses_a_portal_that_only_changes_the_inside_of_the_through_piece():
    cut = _cut()
    portals = {3: {'part_ids': [1, 7]}, 9: {'part_ids': [1, 2]}}
    assert side_piece(cut, portals, [3, 4], ['far-0'])['status'] == 'wrong_attachment'


def test_unresolved_area_order_keeps_all_possible_minima():
    assert area_contenders(
        {
            'narrow': ['13/10', '3/2'],
            'near': ['7/5', '8/5'],
            'wide': ['8/5', '2'],
        }
    ) == ['narrow', 'near']


def test_controls_locate_the_opposite_root_and_preserve_the_separate_void():
    base = Path(__file__).parents[1] / 'docs/content/benchlab/synthetic'
    blind = 'channel_with_blind_side_arm'
    rejoin = 'channel_with_rejoining_side_arm'
    for path, expected in {
        f'{blind}/inferred_roots_v1.json.gz': [-F(1, 4)],
        f'{rejoin}/inferred_roots_v1.json.gz': [-F(1, 4), F(1, 4)],
        f'{rejoin}/inferred_roots_left_closed_v1.json.gz': [F(1, 4)],
        f'{blind}/inferred_roots_closed_v1.json.gz': [],
        'matched_lattice_bend/inferred_side_roots_v1.json.gz': [],
    }.items():
        replay = json.loads(gzip.decompress((base / path).read_bytes()))
        result = replay['results']
        assert result['assessment']['status'] == 'passed'
        if expected:
            (name,) = result['decision']['selected']
            branch = result['assessment']['selections'][name]
            assert branch['observed_root_count'] == len(expected)
            coords = sorted(F(r['predicted_nm'][0]) for r in branch['roots'])
            assert coords == expected
            assert all(r['error_nm'] == ['0', '0'] for r in branch['roots'])
            assert branch['branch_overlap']['support'] == 'proper_superset'
        else:
            assert result['decision']['selected'] == []
    closed = json.loads(
        gzip.decompress(
            (base / blind / 'inferred_roots_closed_v1.json.gz').read_bytes()
        )
    )
    assert closed['results']['assessment']['separate_void']

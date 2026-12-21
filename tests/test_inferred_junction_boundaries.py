"""Check the physical incidence required of a linked-junction partition."""

import gzip
import json
from fractions import Fraction
from pathlib import Path

from devtools.benchlab.inferred_junction_boundaries import assign_partition


def _pair():
    openings = [[1], [2], [], [], [], [3], [4]]
    candidate = {
        'status': 'separating',
        'pieces': [
            {'part_ids': [2 * i, 2 * i + 1], 'opening_ids': mouths}
            for i, mouths in enumerate(openings)
        ],
        'anchors': {'j0': 2, 'bridge': 3, 'j1': 4},
        'blocked_portals': list(range(6)),
    }
    portals = {
        i: {'part_ids': [2 * a, 2 * b]}
        for i, (a, b) in enumerate([(0, 2), (1, 2), (2, 3), (3, 4), (4, 5), (4, 6)])
    }
    return candidate, portals


def test_partition_recovers_each_end_of_the_connector_and_its_arms():
    candidate, portals = _pair()
    result = assign_partition(candidate, portals, [[1, 2], [3, 4]], 'bridge')
    assert result['status'] == 'admitted'
    assert result['roles']['bridge'] == [6, 7]
    assert len(result['portals']) == 6


def test_distinct_pieces_alone_do_not_qualify_misassigned_arms():
    candidate, portals = _pair()
    portals[0]['part_ids'] = [0, 8]
    result = assign_partition(candidate, portals, [[1, 2], [3, 4]], 'bridge')
    assert result['status'] == 'wrong_incidence'


def test_connector_and_junction_cannot_share_the_same_piece():
    candidate, portals = _pair()
    candidate['anchors']['bridge'] = candidate['anchors']['j0']
    result = assign_partition(candidate, portals, [[1, 2], [3, 4]], 'bridge')
    assert result['status'] == 'unresolved_piece_assignment'


def test_selected_scale_preserves_the_split_and_improves_role_overlap():
    root = Path(__file__).parents[1] / 'docs/content/benchlab/synthetic'
    for name in ('paired_channel_junctions', 'four_arm_crossing'):
        path = root / name / 'inferred_boundaries_v1.json.gz'
        result = json.loads(gzip.decompress(path.read_bytes()))['results']
        accepted = result['assessment']
        assert accepted['first_admitted_offset_r'] == '5/4'
        candidates = accepted['candidates']
        fine = candidates['5/4r']
        assert fine['status'] == 'admitted'
        assert candidates['1r']['status'] == 'unresolved_piece_assignment'
        assert Fraction(fine['misplaced_nm3'][1]) < Fraction(
            candidates['2r']['misplaced_nm3'][0]
        )
        if name == 'paired_channel_junctions':
            assert result['prediction']['band']['degrees'] == [3, 3]
            assert {'bridge/j0', 'bridge/j1'} <= fine['portals'].keys()
            assert Fraction(fine['volume_nm3']['bridge'][0]) > 0
        else:
            assert result['prediction']['band']['degrees'] == [4]
            assert set(fine['roles']) == {'j0', 'm1', 'm2', 'm3', 'm4'}

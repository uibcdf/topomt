"""Check the four-mouth fixtures independently of the native graph."""

import json

import pytest

from devtools.benchlab.atomic_junction_reference import DIGESTS, LAB, reference


@pytest.mark.parametrize('case', DIGESTS)
def test_global_inventory_and_local_corridors_are_witnessed(case):
    record = reference(case)
    assert record == json.loads((LAB / case / 'reference_v1.json').read_bytes())
    assert (record['regions'], record['openings'], record['atoms']) == (1, 4, 94)
    assert len(set(record['anchor_region'].values())) == 1
    assert None not in record['mouth_openings'].values()
    assert len(set(record['mouth_openings'].values())) == 4
    assert record['free_axial_segments'] == 10
    parts = record['cut_pieces']
    branches = [
        sorted(m for p in parts if i in p['junctions'] for m in p['mouths'])
        for i in range(1 if case == 'four_arm_crossing' else 2)
    ]
    assert (
        branches
        == json.loads((LAB / case / 'input_v1.json').read_bytes())[
            'expected_terminal_groups'
        ]
    )
    assert [p['junctions'] for p in parts if not p['mouths']] == (
        [] if case == 'four_arm_crossing' else [[0, 1]]
    )

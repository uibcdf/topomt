"""Acceptance checks for dry relief and molecular wall evidence."""

from devtools.benchlab.folded_dry_relief import study_relief
from devtools.benchlab.fused_bank_participants import study_participants


def test_inferred_folded_reference_and_localized_extent():
    result = study_relief()
    assert result['unraised']['candidates'] == []
    assert result['ridge']['height_nm'] == result['offset']['height_nm'] == '1/2'
    assert result['ridge']['volume_nm3'] == '2/3'
    assert result['offset']['volume_nm3'] == '1/2'
    assert len(result['ridge']['reference_support_planes']) == 2
    assert result['ridge']['retained_dry_carriers']
    assert result['source_remap_and_saved_readback']


def test_single_bank_keeps_molecular_wall_groups_and_capture_boundaries():
    report = study_participants()
    assert report['source_atom_indices'] == [0, 1, 3, 4, 5]
    assert report['dry_banks'] == [[0, 1, 3, 5]]
    assert report['wall_by_chain'] == {'A': [0, 1], 'B': [3, 4, 5]}
    assert report['local_wall_by_chain'] == {'A': [0, 1], 'B': [3, 5]}
    assert report['local_status'] == 'supported_wall_contributions'
    assert report['unrepresented_endpoint_status'] == 'insufficient_local_wall_evidence'
    assert all(report['endpoint_checks'].values())

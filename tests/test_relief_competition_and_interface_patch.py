"""Check competing dry volumes and an exact planar interface realization."""

import pytest

from devtools.benchlab.competing_dry_relief import study_competition
from devtools.benchlab.planar_interface_patch import study_patches


def test_joint_relief_and_competing_support_are_distinct():
    rows = study_competition()
    pair, plateau = rows['pair'], rows['plateau']
    assert pair['joint_nm3'] == plateau['joint_nm3'] == '5/6'
    assert pair['candidate_nm3'] == ['1/6', '1/6']
    assert pair['overlap_nm3'] == '1/54'
    assert pair['outside_both_candidates_nm3'] == '14/27'
    assert plateau['candidate_nm3'] == ['1/12', '1/12']
    assert plateau['overlap_nm3'] == '0'
    assert plateau['outside_both_candidates_nm3'] == '2/3'
    assert not pair['individual_partition_complete']
    assert not plateau['individual_partition_complete']


@pytest.fixture(scope='module')
def patches():
    return study_patches()


def test_patch_area_and_dimension_agree_with_registered_sources(patches):
    frames = patches['frames']
    assert [r['projected_area_nm2'] for r in frames] == [
        '1/4',
        '1/8',
        '0',
        '0',
        '1/4',
        '0',
    ]
    assert [r['projection_dimension'] for r in frames] == [2, 2, 1, 0, 2, None]
    assert [r['patch_status'] for r in frames] == [
        'measured',
        'measured',
        'zero_area',
        'zero_area',
        'gap_excluded',
        'empty',
    ]
    assert len(frames[1]['dry_section_pieces']) > 1
    assert [r['patch_area_nm2'] for r in frames] == ['1/4', '1/8', '0', '0', None, None]
    assert frames[1]['qualifying_atom_pairs'] == 0
    assert frames[2]['qualifying_atom_pairs'] == 2
    assert frames[5]['qualifying_atom_pairs'] == 2


def test_declaration_and_geometric_assessment_keep_separate_capture_state(patches):
    report = patches['declared_negative']
    assert report['association']['origin'] == 'declared'
    assert report['assessment']['patch_status'] == 'gap_excluded'
    assert report['assessment']['qualifying_atom_pairs'] == 0
    assert all(patches['capture_checks'].values())

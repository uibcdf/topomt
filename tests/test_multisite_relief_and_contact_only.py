"""Directed guards for grouped dry relief and interfaces without wet space."""

import pytest

from devtools.benchlab.contact_only_interface import study_contacts
from devtools.benchlab.multisite_dry_relief import study_multisite


def test_grouped_relief_recovers_coplanar_members_and_exact_extent():
    row = study_multisite()
    assert row['unraised']['groups'] == []
    assert row['pair']['members'] == [14, 15]
    assert row['plateau']['members'] == [14, 15, 16]
    assert row['pair']['volume_nm3'] == row['plateau']['volume_nm3'] == '5/6'
    assert row['pair']['leave_one_out_loss_nm3'] == {'14': '1/6', '15': '1/6'}
    assert row['plateau']['leave_one_out_loss_nm3']['15'] == '0'
    assert row['plateau']['projected_footprint_nm2'] == '4'
    assert row['reversed_and_restored']


@pytest.fixture(scope='module')
def contact_study():
    return study_contacts()


def test_contact_only_criterion_boundary_and_replay(contact_study):
    row = contact_study
    frames = row['contact_only_frames']
    assert [r['minimum_squared_nm2'] for r in frames] == ['1/16', '9/64', '1/4']
    assert [len(r['pairs']) for r in frames] == [4, 4, 0]
    assert [r['n_wet_features'] for r in frames] == [0, 0, 0]
    assert [r['criterion_status'] for r in frames] == ['met', 'met', 'not_met']
    assert 'volume_nm3' not in frames[0]
    assert all(row['capture_checks'].values())


def test_same_pair_rule_retains_a_separate_wet_wall_result(contact_study):
    row = contact_study['fused_bank']
    assert len(row['pairs']) == 2
    assert row['wet_wall']['local_wall_by_chain'] == {'A': [0, 1], 'B': [3, 5]}
    assert row['dry_banks'] == 1
    assert row['restricted_participant']['pairs'] == []
    assert (
        row['restricted_participant']['wet_wall']['local_status']
        == 'insufficient_local_wall_evidence'
    )

"""Directed checks for the next DFND-to-Topography study."""

from fractions import Fraction as F

import pytest

from devtools.benchlab.bounded_feature_ownership import study_wet
from devtools.benchlab.dry_relief_control import study_dry


@pytest.fixture(scope='module')
def wet_results():
    return study_wet()


def test_gate_contact_roles_and_source_scope(wet_results):
    row = wet_results['gates']
    a, b = row['negative_x'], row['positive_x']
    assert a['wall_atom_indices'] == [0, 1, 2, 3]
    assert b['wall_atom_indices'] == [0, 1, 4, 5]
    assert len(set(a['carrier_ids']) & set(b['carrier_ids'])) == 2
    assert len(set(a['carrier_ids']) - set(b['carrier_ids'])) == 1
    assert len(set(b['carrier_ids']) - set(a['carrier_ids'])) == 1
    assert row['inner_walls'] == [[0, 1], [0, 1]]
    assert row['blocked_components'] == 0
    assert row['saved_and_renamed'] and row['wrong_parent_rejected']
    first, second = row['original_support']
    assert first['parent']['key'] != second['parent']['key']
    assert first['opening']['key'] != second['opening']['key']
    assert first['parent']['context'] == second['opening']['context']
    assert row['different_capture_rejected']
    assert row['reversed_source_ids_preserved']
    assert row['dry_bank_count'] == 0
    assert row['participant_wall_atoms'] == [
        {'A': [0, 1, 2, 3]},
        {'A': [0, 1], 'B': [4, 5]},
    ]
    assert row['inner_participant_wall_atoms'] == [{'A': [0, 1]}, {'A': [0, 1]}]
    assert row['overlapping_participant_wall_atoms'] == [
        {'A': [0, 1, 2, 3], 'B': [1]},
        {'A': [0, 1], 'B': [1, 4, 5]},
    ]


def test_tied_contacts_keep_dimension_on_a_bounded_cut(wet_results):
    results = wet_results
    assert results['tip']['dimensions'] == [2, 0, None]
    assert results['tip']['limit_nm'] == ['0', '0', '15/64']
    assert results['belt']['dimensions'] == [None, 1, 2]


def test_dry_relief_and_buried_cell_have_different_geometric_support():
    result = study_dry()
    assert F(result['raised']['volume_nm3']) == F(2, 3)
    assert F(result['unraised']['volume_nm3']) == 0
    assert F(result['raised']['height_nm']) == F(1, 2)
    assert F(result['buried']['volume_nm3']) == F(1, 192)
    assert result['buried']['hull_faces'] == 0
    assert result['buried']['dry_face_neighbors'] > 0

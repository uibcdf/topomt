"""Tests for bounded atom-role evidence, separate from feature promotion."""

from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab.folded_course_transfer import ROOT, _read
from devtools.benchlab.local_atom_roles import SHAPE, measure_contacts
from devtools.reference_validator.model import Atom, Box, Model


def test_box_roles_distinguish_walls_tangencies_and_nearby_noncontacts():
    box = Box((0, 0, 0), (4, 2, 2))
    model = Model(
        (
            Atom(40, (0, 1, 1), F(1, 2)),
            Atom(25, (3, 3, 1), F(1, 2)),
            Atom(72, (3, -2, 1), F(1, 2)),
        ),
        F(1, 2),
        box,
        '0' * 64,
    )

    contacts = measure_contacts(model, box)
    assert {i: hit['dimension'] for i, hit in contacts.items()} == {25: 0, 40: 2}
    assert contacts[25]['limit_nm'] == ['3', '2', '1']
    assert 'chord_nm' in contacts[40]


@pytest.mark.parametrize(
    ('case', 'wall_count', 'walls_outside_carriers', 'carriers_without_contact'),
    [('stepped_floor', 33, 8, 0), ('covered_groove', 6, 0, 6)],
)
def test_receipt_keeps_role_and_capture_scopes_separate(
    case, wall_count, walls_outside_carriers, carriers_without_contact
):
    result = _read(ROOT / f'local_atom_roles_{case}_v1.json.gz')
    original, reversed_order = result['original'], result['reversed_source_order']
    walls = set(original['wall_atom_indices'])
    support = set(original['support_atom_indices'])
    assert result['shape_receipt_sha256'] == sha256(SHAPE.read_bytes()).hexdigest()
    assert original['parent_support'] != reversed_order['parent_support']
    assert original['pm_roundtrip'] and reversed_order['pm_roundtrip']
    assert original['contactable_atom_indices'] == original['wall_atom_indices']
    assert original['wall_atom_indices'] == reversed_order['wall_atom_indices']
    assert (
        original['contactable_atom_indices']
        == reversed_order['contactable_atom_indices']
    )
    assert support != set(reversed_order['support_atom_indices'])
    assert len(walls) == wall_count
    assert len(walls - support) == walls_outside_carriers
    assert len(support - walls) == carriers_without_contact

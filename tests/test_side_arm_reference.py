"""Check the independent physical controls before interpreting DFND."""

import json

import pytest

from devtools.benchlab.side_arm_reference import BLIND, REJOINED, fixture, reference


def test_matched_interventions_preserve_all_retained_atom_ids_and_radii():
    records = {}
    for state in ('blind', 'rejoined', 'blind_left_blocked', 'rejoined_left_blocked'):
        model, _, _ = fixture(state)
        records[state] = {a.source_id: (a.center, a.radius) for a in model.atoms}
    assert [len(x) for x in records.values()] == [136, 135, 137, 136]
    opened = records['rejoined'].items()
    closed = records['blind_left_blocked'].items()
    assert opened < records['blind'].items() < closed
    assert opened < records['rejoined_left_blocked'].items() < closed
    assert records['blind'].items() & records['rejoined_left_blocked'].items() == opened


@pytest.mark.parametrize(
    'state,windows,connected,regions',
    [
        ('blind', ['left'], True, 1),
        ('rejoined', ['left', 'right'], True, 1),
        ('blind_left_blocked', [], False, 2),
        ('rejoined_left_blocked', ['right'], True, 1),
    ],
)
def test_all_atom_inventory_sections_and_named_routes(
    state, windows, connected, regions
):
    ref = reference(state)
    folder = REJOINED if state.startswith('rejoined') else BLIND
    name = (
        'left_blocked_reference_v1.json'
        if state.endswith('_blocked')
        else 'reference_v1.json'
    )
    assert ref == json.loads((folder / name).read_bytes())
    assert ref['regions'] == regions and ref['openings'] == 2
    assert ref['plane']['windows'] == windows
    assert len(ref['plane']['covered_tile_atoms']) + len(windows) == 21
    ends = [ref['locations'][n]['boundary_patch_id'] for n in ('west', 'east')]
    assert None not in ends and len(set(ends)) == 2
    assert ref['connected'] == {
        'west_east': True,
        'distal_west': connected,
        'distal_east': connected,
    }
    assert ref['paths']['direct'] and ref['paths']['side'] == (state == 'rejoined')
    assert ref['winding'] == (1 if state == 'rejoined' else None)
    assert ref['locations']['distal']['region_id'] is not None
    if state == 'blind':
        assert sorted((len(p['mouths']), p['distal']) for p in ref['cut_pieces']) == [
            (0, True),
            (1, False),
            (1, False),
        ]
    if state == 'rejoined':
        assert [p['roots'] for p in ref['cut_pieces'] if not p['mouths']] == [
            ['left', 'right'],
            ['left', 'right'],
        ]

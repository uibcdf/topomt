"""Controls for separating steric access, dry banks and participant identity."""

import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import catalogue_relief_interfaces as study
from devtools.reference_validator.model import record_digest

RECEIPTS = {
    'tetrahedron_spike': 'ca67879361cea099bc87f3693ae98659199dd92825a4af583d85d2e40b22da94',
    'tetrahedron_spike_2': 'ea8f788f9be4da0f55d10e805a82b899503d8ed83778827184396c9132b93a90',
    'two_blocks_fused': 'c9b7d818a479c0f02a0a4556834b5f5ead52deb1c834082c0d47e4f35413420b',
    'two_blocks_interface': '20f4839b65599fb54fafa8defce827baba76fc1988fa12632ac5ea3d6f95e083',
    'two_blocks_interface_slabs': '0502198adf0a3736d3312a897f9d6f03a3c0bcc185e320c16ee1e95f1eb837dd',
    'two_blocks_interface_wide_gap': 'c43a19db32d245386ca68aaa2bd6d6e417ef04c1ea2d1f2270a99e94c8d4759c',
    'three_blocks_interface': 'c681748a0871466c8bd23c47783ae865a06935e9f11fd4a3dbd471c3d10800a8',
    'interface_pocket': 'b506444974a07ed52ea3c70cc9b309c94ec853d86e988740b69864c84e85d4f6',
    'interface_pocket_open': '45f152b6da4f816f719345fd08b46a0e5a9eb0e0fee0d59344b4f411b6c2c4f3',
}


@pytest.mark.parametrize('case', study.SPIKES)
def test_tip_has_a_planar_reference_and_an_analytically_free_interior(case):
    decimal, received = study.models_for(case)
    for model in (decimal, received):
        relief = study.tip_geometry(model)
        assert relief['retained_rank'] == 2
        assert relief['tip'] == 3
        assert relief['interior_clear_at_nominal_probe']
        assert F(relief['center_hull_volume_nm3']) > 0


def test_fused_and_wide_gaps_have_different_overlap_bounds():
    for case, vdw, expanded in (
        ('two_blocks_fused', True, True),
        ('two_blocks_interface', False, True),
        ('two_blocks_interface_wide_gap', False, False),
    ):
        decimal, received = study.models_for(case)
        groups = study.participant_groups(case, decimal)
        assert list(map(len, groups)) == [125, 125]
        result = study.gap_observations(received, groups)
        assert [r['vdw_overlap'] for r in result] == [vdw]
        assert [r['expanded_overlap'] for r in result] == [expanded]


def test_three_groups_cover_the_source_and_only_adjacent_pairs_are_selected():
    decimal, received = study.models_for('three_blocks_interface')
    groups = study.participant_groups('three_blocks_interface', decimal)
    assert [len(g) for g in groups] == [64, 64, 64]
    assert sorted(i for g in groups for i in g) == list(range(192))
    assert [r['participants'] for r in study.gap_observations(received, groups)] == [
        [0, 1],
        [1, 2],
    ]


def test_local_dry_certificate_rejects_a_tetrahedron_with_a_free_point():
    from dataclasses import replace

    _, received = study.models_for('tetrahedron_spike')
    assert study.dry_cover(received, (0, 1, 2, 3)) is None
    expanded = replace(received, probe=study.probe_nm(received, 4.0))
    proof = study.dry_cover(expanded, (0, 1, 2, 3))
    assert proof is not None
    assert proof['obstacles'] == [0, 1, 2, 3]


@pytest.mark.parametrize('case', study.CASES)
def test_frozen_receipts_keep_every_region_opening_and_original_identity(case):
    row = study.read(case)
    assert record_digest(row) == RECEIPTS[case]
    _, model = study.models_for(case)
    assert row['pdb_sha256'] == model.source_sha256
    for cut, result in zip(row['cuts'], row['observed'], strict=True):
        assert len(cut['regions']) == result['regions'] == len(result['parents'])
        assert sum(len(r['openings']) for r in cut['regions']) == result['openings']
        for r, p in zip(cut['regions'], result['parents'], strict=True):
            assert len(p['mouth_ids']) == len(p['opening_ids']) == len(r['openings'])
        if case in study.SPIKES:
            assert result['relief']['discovery'] == 'unsupported_geometry'
        else:
            assert len(result['associations']) == len(row['groups']) - 1
            assert all(a['origin'] == 'declared' for a in result['associations'])


def test_dry_bridge_vanishes_when_the_midplane_is_wholly_free():
    middle = study.read('two_blocks_interface')
    (bridge,) = middle['observed'][0]['bridge_paths']
    assert bridge['fully_certified'] and len(bridge['support']) == 5
    assert middle['observed'][0]['openings'] == 15
    wide = study.read('two_blocks_interface_wide_gap')
    assert wide['geometry']['received'][0]['uniformly_free_midplane']
    result = wide['observed'][0]
    assert result['openings'] == 1
    assert result['bridge_paths'] == []
    assert [r['mixed_cells'] for r in result['banks']] == [0, 0]


def test_the_same_wall_atoms_survive_cropping_and_a_change_of_dry_banks():
    full_case, slab_case = 'two_blocks_interface', 'two_blocks_interface_slabs'
    full_record = study.read(full_case)
    slab_record = study.read(slab_case)
    _, original = study.models_for(full_case)
    _, cropped = study.models_for(slab_case)
    original_indices = {a.center: a.source_id for a in original.atoms}
    into_original = {a.source_id: original_indices[a.center] for a in cropped.atoms}
    full_wall = full_record['cuts'][0]['regions'][0]['wall_sites']
    slab_wall = slab_record['cuts'][0]['regions'][0]['wall_sites']
    assert {into_original[i] for i in slab_wall} == set(full_wall)
    full, slabs = full_record['observed'][0], slab_record['observed'][0]
    assert [len(r['banks']) for r in (full, slabs)] == [1, 2]
    for result in (full, slabs):
        (parent,) = result['parents']
        assert parent['participant_wall_counts'] == [25, 25]
        assert len(parent['opening_ids']) == 15


def test_spike_replays_wet_and_dry_results_with_planar_reference():
    row = study.read('tetrahedron_spike_2')
    assert study.replay(row) == row['observed']


@pytest.mark.parametrize(
    'case,digest',
    [
        (
            'interface_pocket',
            'dcde355f7bb4bed45602c2749d66ee771c2741c1e0c8d9660ab65fe0ee3a4466',
        ),
        (
            'interface_pocket_open',
            '41f052eea171fe5d9af189a2d27eb234c460deb5d3e09a398d710cd9614d7bc3',
        ),
    ],
)
def test_public_contact_roles_account_for_both_reference_walls(case, digest):
    record = study.read(case)
    raw = (study.STUDIES / case / 'contacts_v1.json').read_bytes()
    assert sha256(raw).hexdigest() == digest
    data = json.loads(raw)['roles_by_participant']
    cut = record['cuts'][0]
    (origin,) = [mark for mark in cut['landmarks'] if mark['position_nm'] == ['0'] * 3]
    reference = cut['regions'][origin['region']]['wall_sites']
    for group, wall, reachable in zip(
        record['groups'], data['wall'], data['contactable'], strict=True
    ):
        assert wall and set(wall) == set(reference).intersection(group)
        assert set(wall) <= set(reachable) <= set(group)

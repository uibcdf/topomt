"""Reuse only verified reference geometry across distinct participant poses."""

import pickle

import pytest

import topomt as tpm
from tests.test_chamber_pose import _tube
from tests.test_feature_face_contacts import _result
from tests.test_feature_pose import _box
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import feature_pose


def _args(x, atom=18):
    return dict(
        pose_coordinates=puw.quantity([[x, 0, 0]], 'nm'),
        pose_radii=puw.quantity([0.125], 'nm'),
        pose_id='candidate',
        pose_structure_index=3,
        pose_atom_indices=[atom],
        cutoff=puw.quantity(0.58, 'nm'),
        participants={'A': [atom]},
    )


def _same(a, b):
    for key in (
        'feature_id',
        'feature_type',
        'component_key',
        'mesh_key',
        'result_key',
        'part_of',
        'source_id',
        'probe_radius',
        'contacts',
        'occupancy',
        'allow_shared_carriers',
    ):
        assert a[key] == b[key]
    assert a['pose']['key'] == b['pose']['key']
    assert a['source_attribution'] == b['source_attribution']
    assert a['reference_input'].source_id == b['reference_input'].source_id


def _fail(*args, **kwargs):
    pytest.fail('Repeated fixed reference calculation')


def test_evaluator_reuses_parent_and_keeps_only_the_reference(monkeypatch):
    topo, channel, _, _, _ = _tube('original')
    poses = [_args(x) for x in (-0.3125, 0.3125, 1.0)]
    overlap = _args(0)
    overlap.update(
        pose_coordinates=puw.quantity([[0.125, 0, 0], [0, 0, 0]], 'nm'),
        pose_radii=puw.quantity([0.125, 0.125], 'nm'),
        pose_atom_indices=[18, 7],
        participants={'A': [18], 'B': [7, 18]},
    )
    poses.append(overlap)
    baseline = [topo.evaluate_feature_pose(channel, **args) for args in poses]
    reader = topo.get_feature_pose_evaluator(channel)
    assert (
        reader.feature_id == channel
        and reader.source_id == topo.input_context.source_id
    )
    credit = tpm.get_attribution(reader)
    assert credit and credit['references']
    monkeypatch.setattr(feature_pose, '_measure', _fail)
    monkeypatch.setattr(feature_pose, '_prepare_domain', _fail)
    original = feature_pose._free_carrier_volume

    def check(atlas, ids):
        assert len(atlas.xyz) > 12
        return original(atlas, ids)

    monkeypatch.setattr(feature_pose, '_free_carrier_volume', check)
    for i in (0, 3, 1, 2, 0):
        row = reader.evaluate(**poses[i])
        _same(row, baseline[i])
        assert row['reference_attribution'] == tpm.get_attribution(reader)
        assert row['scientific_attribution']['references']
        row['reference_attribution'].clear()
        row['contacts']['by_participant'].clear()
        row['pose']['coordinates'][0, 0] = puw.quantity(200, 'nm')
        row['occupancy'].clear()
    assert baseline[0]['contacts']['pairs'] != baseline[1]['contacts']['pairs']


def test_saved_chamber_is_independent_of_edits_units_and_recording(monkeypatch):
    topo, channel, left, _, _ = _tube('buried')
    args = _args(0.0625)
    args['pose_radii'] = puw.quantity([0.1], 'nm')
    baseline = topo.evaluate_feature_pose(left, **args)
    reader = topo.get_feature_pose_evaluator(left)
    topo.rename_feature(channel, 'different')
    topo.remove_feature(left)
    assert reader.feature_id == left
    with pytest.raises(ValueError, match='not in the topography'):
        topo.get_feature_pose_evaluator(left)
    saved = pickle.dumps(reader)
    monkeypatch.setattr(feature_pose, '_measure', _fail)
    monkeypatch.setattr(feature_pose, '_prepare_domain', _fail)
    monkeypatch.setattr(tpm._ackredit, 'backend', lambda: None)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        row = pickle.loads(saved).evaluate(**args)
    _same(row, baseline)
    assert row['part_of'].parent_id == channel
    assert row['scientific_attribution']['status'] == 'unavailable'
    assert row['reference_attribution']['references']


def test_contact_only_keeps_map_and_cutoff_validation_without_integrals(monkeypatch):
    topo, fid = _box()
    monkeypatch.setattr(feature_pose, '_prepare_domain', _fail)
    reader = topo.get_feature_pose_evaluator(fid, include_occupancy=False)
    args = _args(0, 23)
    args['pose_coordinates'] = puw.quantity([[-1, -1, -1]], 'nm')
    args['cutoff'] = puw.quantity(0, 'nm')
    row = reader.evaluate(**args)
    assert row['occupancy']['status'] == 'not_computed'
    assert row['contacts']['pairs'] == ((23, 23),)
    assert not reader.evaluate(**args, reference_atom_map={23: 23})['contacts']['pairs']
    with pytest.raises(ValueError, match='Mapped'):
        reader.evaluate(**_args(0, 23), reference_atom_map={23: 23})
    with pytest.raises(ArgumentError):
        reader.evaluate(**args, pbc=True)
    with pytest.raises(ArgumentError):
        topo.get_feature_pose_evaluator(fid, include_occupancy=1)


def test_exclusive_parent_reader_can_decline_with_contacts():
    topo = _result(1.4)
    fid = next(k for k in topo if topo[k].feature_type == 'pocket')
    reader = topo.get_feature_pose_evaluator(fid, allow_shared_carriers=False)
    row = reader.evaluate(**_args(0))
    assert row['occupancy']['status'] == 'unsupported'
    assert len(row['occupancy']['shared_tetrahedron_ids']) == 2
    _same(row, topo.evaluate_feature_pose(fid, allow_shared_carriers=False, **_args(0)))

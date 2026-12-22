"""Spatial references are owned by the receiving registry and capture."""

import pickle
from dataclasses import FrozenInstanceError

import pytest

from devtools.benchlab.motif_qualification import _capture
from devtools.benchlab.tube_core_fields import fixture
from tests.test_dfnd_input_context import trajectory as trajectory
from tests.test_saved_provider_workflows import _archived_pocketeer, _forbid_execution
from topomt import Topography
from topomt import pyunitwizard as puw
from topomt.dfnd.api import _topography_from_dfnd_result, dfnd_to_topography
from topomt.third_party.pocketeer import files


@pytest.fixture(scope='module')
def tube():
    topo, _, (channel,), _ = _capture(fixture(0.215, 'buried'), 'python')
    return topo, channel.feature_id


def test_channel_and_mouth_retain_distinct_physical_support(tube):
    original, channel_id = tube
    topo = original.copy()
    channel = topo[channel_id]
    mouths = sorted(topo.children_of(channel_id), key=lambda f: f.feature_id)
    region = topo.get_feature_spatial_support(channel_id)
    a, b = (topo.get_feature_spatial_support(f.feature_id) for f in mouths)
    assert region.status == a.status == b.status == 'available'
    assert region.kind == 'probe_center_region'
    assert a.kind == b.kind == 'probe_center_opening'
    assert (region.dimension, a.dimension, b.dimension) == (3, 2, 2)
    assert len({region, a, b}) == 3
    assert region.context is a.context is b.context
    assert region.context.source_id == topo.input_context.source_id
    assert region.context.structure_index is None
    assert region.context.probe_radius_nm == 0.215
    assert region.context.result_key == topo.dfnd.dfn.parameters['result_key']
    with pytest.raises(FrozenInstanceError):
        a.key = b.key
    with pytest.raises(FrozenInstanceError):
        a.context.probe_radius_nm = 0.2

    # Legacy atom and classification fields may be edited by consumers.
    # Equal lining does not turn separate structural openings into one support.
    mouths[0].atom_indices = mouths[1].atom_indices.copy()
    mouths[0].source_id = mouths[1].source_id
    channel.classification['name'] = 'custom annotation'
    assert topo.get_feature_spatial_support(mouths[0].feature_id) == a
    assert topo.get_feature_spatial_support(mouths[1].feature_id) == b
    assert topo.get_feature_spatial_support(channel_id) == region


def test_axial_support_records_the_clipped_regions_in_the_parent_context(tube):
    topo, channel_id = tube
    support = topo.get_feature_spatial_support(channel_id)
    readback = topo.get_feature_axial_capacity(channel_id, include_chambers=True)
    a, b = readback['chambers']['motifs']
    assert set(a['regions']) & set(b['regions'])
    left, right = a['spatial_support'], b['spatial_support']
    assert left.context is right.context is support.context
    assert readback['mesh_key'] == support.context.geometry_key
    assert left.kind == right.kind == support.kind
    assert len({left, right, support}) == 3
    renamed = topo.copy(deep=False)
    renamed.rename_feature(channel_id, 'renamed-tube')
    changed = renamed.get_feature_axial_capacity('renamed-tube', include_chambers=True)
    assert [m['spatial_support'] for m in changed['chambers']['motifs']] == [
        left,
        right,
    ]


def test_reprobe_and_new_occurrence_have_distinct_contexts(tube):
    topo, channel_id = tube
    base = topo.get_feature_spatial_support(channel_id)
    network = topo.dfnd.network
    query = topo.dfnd.dfn.query
    filtered = network.get_topography(query=query, min_size=1, backend='python')
    other = _topography_from_dfnd_result(None, network, filtered)
    assert other.get_feature_spatial_support(channel_id) == base
    requery = network.get_topography(
        query=query.replace(probe_radius=0.214), backend='python'
    )
    reused = _topography_from_dfnd_result(None, network, requery)
    (channel,) = reused.get_features(by='type', value='channel')
    probe = reused.get_feature_spatial_support(channel.feature_id)
    assert probe.context.source_id == base.context.source_id
    assert probe.context.geometry_key == base.context.geometry_key
    assert probe.context.result_key != base.context.result_key
    assert probe.context.probe_radius_nm == 0.214

    independent, _, (channel,), _ = _capture(fixture(0.215, 'buried'), 'python')
    new = independent.get_feature_spatial_support(channel.feature_id)
    assert new.key == base.key and new.context.geometry_key == base.context.geometry_key
    assert new.context.result_key == base.context.result_key
    assert new.context.source_id != base.context.source_id
    assert new != base


def test_spatial_reference_resolves_selected_input_frame_and_atom_axis(trajectory):
    source, indices = trajectory

    def analyze(frame):
        return dfnd_to_topography(
            source,
            selection=indices,
            structure_indices=frame,
            probe_radius=puw.quantity(1.55, 'angstroms'),
            connectivity_policy='shared_faces',
            backend='python',
        )

    first, second = analyze(1), analyze(2)
    (a,), (b,) = tuple(first), tuple(second)
    ctx = first.input_context
    ref = first.get_feature_spatial_support(a)
    other = second.get_feature_spatial_support(b)
    assert ref.context.source_id == ctx.source_id
    assert ref.context.structure_index == 1 and other.context.structure_index == 2
    assert ref.context.geometry_key != other.context.geometry_key
    assert ref.context.result_key != other.context.result_key
    assert ctx.selection == tuple(indices) and list(ctx.atom_indices) == sorted(indices)
    assert ctx.local_atom_indices([6, 1], source_id=ref.context.source_id) == [3, 0]
    with pytest.raises(ValueError, match='source'):
        ctx.local_atom_indices([6, 1], source_id=other.context.source_id)


@pytest.mark.parametrize(
    'restore',
    [
        lambda t: t.copy(False),
        lambda t: t.copy(),
        lambda t: pickle.loads(pickle.dumps(t)),
    ],
    ids=['shallow-copy', 'deep-copy', 'pickle'],
)
def test_registry_lifecycle_cannot_inherit_stale_support(tube, restore):
    original, channel_id = tube
    before = original.get_feature_spatial_support(channel_id)
    topo = restore(original)
    with pytest.raises(TypeError):
        topo.features[channel_id] = topo[channel_id].copy()
    assert topo.get_feature_spatial_support(channel_id) == before
    topo.rename_feature(channel_id, 'tube')
    assert topo.get_feature_spatial_support('tube') == before
    with pytest.raises(KeyError, match=channel_id):
        topo.get_feature_spatial_support(channel_id)
    with pytest.raises(ValueError, match='Replacement'):
        topo.replace_feature('tube', original[channel_id].copy())
    assert topo.get_feature_spatial_support('tube') == before
    replacement = topo['tube'].copy()
    topo.replace_feature('tube', replacement)
    assert topo.get_feature_spatial_support('tube').reason == 'not_captured'
    chamber_rows = topo.get_feature_axial_capacity('tube', include_chambers=True)[
        'chambers'
    ]
    assert chamber_rows['status'] == 'resolved'
    assert all(
        m['spatial_support'].reason == 'not_captured' for m in chamber_rows['motifs']
    )
    mouth = next(iter(topo.children_of('tube')))
    assert topo.get_feature_spatial_support(mouth.feature_id).status == 'available'
    topo.add_feature(topo.remove_feature(mouth.feature_id))
    assert topo.get_feature_spatial_support(mouth.feature_id).reason == 'not_captured'
    assert original.get_feature_spatial_support(channel_id) == before


def test_old_persisted_registry_reports_absent_capture():
    topo = Topography()
    feature_id = topo.add_new_feature('pocket')
    del topo._spatial_supports  # Simulate the state before this contract.
    restored = pickle.loads(pickle.dumps(topo))
    missing = restored.get_feature_spatial_support(feature_id)
    assert missing.reason == 'not_captured' and missing.status == 'unavailable'
    restored.rename_feature(feature_id, 'site')
    assert restored.get_feature_spatial_support('site') == missing


def test_frozen_pocketeer_keeps_original_evidence_without_a_recovered_region(
    tmp_path, monkeypatch
):
    archived = _archived_pocketeer(tmp_path)
    # Inspect the adapter's Topography before the existing output projection.
    monkeypatch.setattr(files, '_from_topography', lambda topo, _: topo)
    _forbid_execution(monkeypatch)
    topo = files.load_output(archived['source'], bundle_file=archived['bundle'])
    pocket = next(p for p in topo.values() if p.source_id == 'pocketeer:0')
    receipt = topo.get_feature_spatial_support(pocket.feature_id)
    assert (
        receipt.status == 'unavailable' and receipt.reason == 'region_not_recoverable'
    )
    assert receipt.method == 'pocketeer' and receipt.source_record_id == 'pocketeer:0'
    assert topo.provider_runs[receipt.provider_run_id].run_id == pocket.provider_run_id
    assert topo.input_context is None
    assert len(pocket.alpha_sphere_ids) == 44
    assert puw.get_value(pocket.volume, to_unit='nm**3') > 0

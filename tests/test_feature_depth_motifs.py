"""Trace depth plateaus and saddle crossings back to a registered parent."""

import pytest

import topomt as tpm
from devtools.benchlab import side_arm_reference, tube_core_fields
from devtools.benchlab.boundary_alternatives_study import _state
from devtools.benchlab.motif_qualification import _capture
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends
from topomt.dfnd._anchor import locate_anchor


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('mesh,depth,count', [('original', 2, 4), ('buried', 3, 1)])
def test_depth_core_resolves_on_both_meshes(mesh, depth, count, backend):
    model = tube_core_fields.fixture(0.215, mesh)
    topo, _, (channel,), _ = _capture(model, backend)
    before = _state(topo), topo.to_records()
    result = topo.get_feature_depth_motifs(channel.feature_id, depth_cut_hops=depth)
    assert result['status'] == 'resolved'
    (core,) = result['cores']
    assert core['depth_hops'] == depth and core['first_join_depth_hops'] is None
    assert len(core['plateau_region_ids']) == count
    assert result['saddles'] == []
    assert result['cut']['groups'] == [
        {'region_ids': core['plateau_region_ids'], 'core_ids': [core['core_id']]}
    ]
    hit = locate_anchor(topo.dfnd, puw.quantity([0, 0, 0], 'nm'))
    assert set(hit['region_ids']) <= set(core['plateau_region_ids'])
    assert {v['mouth_id'] for v in result['openings'].values()} == {
        mouth.feature_id for mouth in topo.children_of(channel.feature_id)
    }
    assert (_state(topo), topo.to_records()) == before


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_blind_arm_keeps_both_tied_passes_and_evidence_for_each_crossing(backend):
    model, _, _ = side_arm_reference.fixture('blind')
    topo, _, (channel,), _ = _capture(model, backend)
    report = topo.get_feature_depth_motifs(channel.feature_id, depth_cut_hops=7)
    assert [s['depth_hops'] for s in report['saddles']] == [11, 7, 6]
    tied = report['saddles'][1]
    assert tied['joining_core_groups'] == [[1], [2]]
    assert [p['region_ids'] for p in tied['passes']] == [[3], [10, 11]]
    assert sorted(c['core_id'] for c in report['cores'] if c['depth_hops'] == 8) == [
        1,
        2,
    ]
    assert all(
        c['first_join_depth_hops'] == 7 for c in report['cores'] if c['depth_hops'] == 8
    )
    assert [g['core_ids'] for g in report['cut']['groups']] == [[16, 32], [1, 2]]
    graph = topo.dfnd.dfn.region_graph
    for p in tied['passes']:
        assert {tuple(row['core_ids']) for row in p['contacts']} == {(1,), (2,)}
        for contact in p['contacts']:
            for crossing in contact['crossings']:
                origin, dest = crossing['region_ids']
                assert [report['regions'][i]['depth_hops'] for i in (origin, dest)] == [
                    7,
                    8,
                ]
                assert origin in p['region_ids']
                assert crossing['patch_ids'] or crossing['seam_ids']
                for seam in crossing['seam_ids']:
                    assert set(graph['seams'][seam]['region_ids']) == {origin, dest}


def test_enclosed_parent_has_undefined_depth_and_no_cut_groups():
    topo, _, voids, _ = _capture(tube_core_fields.fixture(0.285, 'original'), 'python')
    assert len(voids) == 2
    for void in voids:
        result = topo.get_feature_depth_motifs(void.feature_id, depth_cut_hops=0)
        assert result['status'] == 'enclosed'
        assert result['cut'] is None and not result['cores'] and not result['saddles']
        assert result['openings'] == {}
        assert all(row['depth_hops'] is None for row in result['regions'].values())


def test_validates_the_capture_and_credits_the_completed_analysis():
    ackredit = pytest.importorskip('ackredit')
    topo, _, (channel,), _ = _capture(
        tube_core_fields.fixture(0.215, 'original'), 'python'
    )
    topo.rename_feature(channel.feature_id, 'tube')
    with (
        ackredit.session('depth-motifs'),
        puw.context(standard_units=['pm', 'fs', 'radians']),
    ):
        result = topo.get_feature_depth_motifs('tube', depth_cut_hops=20)
    assert result['feature_id'] == 'tube'
    assert result['cut'] == {'depth_hops': 20, 'groups': []}
    assert result['source_attribution'] == topo.dfnd.attribution
    assert result['scientific_attribution']['status'] == 'recorded'
    assert {
        r['context']['method'] for r in result['scientific_attribution']['references']
    } == {'component_analysis'}
    with pytest.raises(ArgumentError, match='depth_cut_hops'):
        topo.get_feature_depth_motifs('tube', depth_cut_hops=True)
    registry = tpm.Topography()
    feature_id = registry.add_new_feature('channel')
    with pytest.raises(ValueError, match='shared_faces'):
        registry.get_feature_depth_motifs(feature_id)

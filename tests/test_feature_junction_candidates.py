"""Keep multiple incidence-compatible hypotheses attached to the parent."""

import pytest

from devtools.benchlab.atomic_junction_reference import atomic_fixture
from devtools.benchlab.buried_split_reference import fixture
from devtools.benchlab.probe_access_volumes import native_result
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends
from topomt.dfnd.api import _topography_from_dfnd_result


def captured(model, backend='python'):
    return _topography_from_dfnd_result(None, *native_result(model, backend=backend))


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_paired_forks_and_crossing_have_distinct_candidate_topologies(backend):
    for case, expected in (
        ('paired_channel_junctions', {((3, 3), 1), ((4,), 0)}),
        ('four_arm_crossing', {((4,), 0)}),
    ):
        model, _, _ = atomic_fixture(case)
        topo = captured(model, backend)
        (channel,) = topo.get_features(by='type', value='channel')
        before = topo.to_records()
        result = topo.get_feature_junction_candidates(channel.feature_id)
        assert result['status'] == 'candidates'
        assert result['result_key'] == topo.dfnd.dfn.parameters['result_key']
        assert result['topology_status'] == (
            'ambiguous' if len(expected) > 1 else 'consistent'
        )
        assert {
            (tuple(r['degrees']), r['corridor_count']) for r in result['topologies']
        } == expected
        assert {o['mouth_id'] for o in result['openings'].values()} == {
            child.feature_id for child in topo.children_of(channel.feature_id)
        }
        assert set(result['regions']) == set(channel.region_ids)
        assert all(r['witness_nm'] for r in result['regions'].values())
        assert topo.to_records() == before


def test_two_mouth_parent_has_no_requested_junction_candidate():
    topo = captured(fixture('throat_first'))
    (channel,) = topo.get_features(by='type', value='channel')
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        out = topo.get_feature_junction_candidates(channel.feature_id)
    assert out['status'] == 'unavailable'
    assert out['reason'] == 'requires_three_or_four_openings'
    mouth = next(iter(topo.children_of(channel.feature_id)))
    with pytest.raises(ValueError, match='registered DFND shared_faces parent'):
        topo.get_feature_junction_candidates(mouth.feature_id)


def test_junction_query_preserves_detection_credit_and_records_the_analysis():
    ackredit = pytest.importorskip('ackredit')
    model, _, _ = atomic_fixture('four_arm_crossing')
    topo = captured(model)
    (channel,) = topo.get_features(by='type', value='channel')
    topo.rename_feature(channel.feature_id, 'crossing')
    with ackredit.session('junction-candidates'):
        result = topo.get_feature_junction_candidates('crossing')
    assert result['feature_id'] == 'crossing'
    assert result['source_attribution'] == topo.dfnd.attribution
    assert result['scientific_attribution']['status'] == 'recorded'

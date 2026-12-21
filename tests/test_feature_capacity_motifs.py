"""Scope sampled probe-capacity births and joins to one registered wet parent."""

from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab import tube_core_fields
from devtools.benchlab.boundary_alternatives_study import _state
from devtools.benchlab.motif_qualification import _capture
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends


def _tube(mesh, backend):
    topo, _, (channel,), _ = _capture(tube_core_fields.fixture(0.215, mesh), backend)
    return topo, channel.feature_id


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('mesh', ['original', 'buried'])
def test_tube_separates_core_births_escape_and_interior_join(mesh, backend):
    topo, channel_id = _tube(mesh, backend)
    before = _state(topo), topo.to_records()
    result = topo.get_feature_capacity_motifs(
        channel_id,
        puw.quantity([0.220, 0.309, 0.308, 0.285, 0.278], 'nm'),
        backend=backend,
    )
    assert result['status'] == 'resolved'
    levels = result['levels']
    assert [row['probe_radius_nm'] for row in levels] == [
        0.309,
        0.308,
        0.285,
        0.278,
        0.220,
        0.215,
    ]
    assert [(len(row['regions']), len(row['openings'])) for row in levels] == [
        (0, 0),
        (2, 0),
        (2, 0),
        (2, 2),
        (2, 2),
        (1, 2),
    ]
    assert len(result['cores']) == 2
    reference = tube_core_fields.analytic_reference()
    peak = float(F(reference['peak_clearance_nm'][0]))
    throat = float(F(reference['throat_clearance_nm'][0]))
    for core in result['cores']:
        assert core['capacity_interval_nm'] == (0.308, 0.309)
        assert core['first_join_interval_nm'] == (0.215, 0.220)
        lo, hi = core['prominence_interval_nm']
        assert lo <= peak - throat <= hi
    opening_interval = result['intervals'][2]
    assert len(opening_interval['escapes']) == 2
    assert len(opening_interval['openings']['first_seen_ids']) == 2
    assert opening_interval['regions']['joins'] == []
    joined = result['intervals'][-1]
    (crossing,) = joined['join_witnesses']
    assert joined['intermediate_topology'] == 'unmeasured'
    assert joined['openings']['joins'] == []
    (route,) = crossing['routes']
    links = {row['larger_id']: row for row in joined['regions']['links']}
    left, right = route['larger_component_ids']
    assert route['region_ids'][0] in links[left]['receiving_region_ids']
    assert route['region_ids'][-1] in links[right]['receiving_region_ids']
    assert len(route['crossings']) + 1 == len(route['region_ids'])
    assert set(route['region_ids']) <= set(topo[channel_id].region_ids)
    assert levels[-1]['from_capture']
    assert levels[-1]['result_key'] == result['result_key']
    assert (_state(topo), topo.to_records()) == before


def test_parent_scope_excludes_other_pocket_and_validates_probe_vector():
    topo = tpm.get_topography(
        str(tpm.systems['separated_gates']['separated_gates.pdb']),
        method='dfnd',
        connectivity_policy='shared_faces',
        probe_radius=puw.quantity(1.4, 'angstroms'),
        backend='python',
    )
    parent, sibling = sorted(
        topo.get_features(by='type', value='pocket'), key=lambda f: f.feature_id
    )
    result = topo.get_feature_capacity_motifs(
        parent.feature_id, puw.quantity([1.4, 1.41], 'angstroms'), backend='python'
    )
    assert len(result['levels']) == 2
    (final,) = result['levels'][-1]['regions']
    assert final['region_ids'] == parent.region_ids
    assert set(final['region_ids']).isdisjoint(sibling.region_ids)
    assert set(result['openings']) == set(final['opening_ids'])
    with pytest.raises(ValueError, match='captured probe'):
        topo.get_feature_capacity_motifs(
            parent.feature_id, puw.quantity([1.0], 'angstroms')
        )
    with pytest.raises(ArgumentError, match='probe_radii'):
        topo.get_feature_capacity_motifs(parent.feature_id, [1.4, 1.41])


def test_separate_captured_lobe_leaves_interior_join_unobserved():
    topo, _, lobes, _ = _capture(tube_core_fields.fixture(0.220, 'original'), 'python')
    assert len(lobes) == 2
    result = topo.get_feature_capacity_motifs(
        lobes[0].feature_id, puw.quantity([0.308, 0.309], 'nm'), backend='python'
    )
    (core,) = result['cores']
    assert core['capacity_interval_nm'] == (0.308, 0.309)
    assert core['first_join_interval_nm'] is None
    assert core['prominence_interval_nm'] is None
    assert all(not interval['regions']['joins'] for interval in result['intervals'])
    assert result['levels'][-1]['regions'][0]['region_ids'] == lobes[0].region_ids


def test_truncated_sweep_keeps_one_sided_birth_bound_and_visibility(monkeypatch):
    from topomt.dfnd import _radius_lineage

    topo, channel_id = _tube('original', 'python')
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        report = topo.get_feature_capacity_motifs(
            channel_id, puw.quantity([0.220], 'nm'), backend='python'
        )
    assert {tuple(c['capacity_interval_nm']) for c in report['cores']} == {
        (0.220, None)
    }
    original = _radius_lineage.locate_anchor

    def missing(data, position, *, backend):
        hit = original(data, position, backend=backend)
        if data.dfn.query.probe_radius == 0.215:
            hit.update(
                access='unresolved',
                component_id=None,
                region_ids=[],
                patch_ids=[],
                openings=None,
                reason='missing test incidence',
            )
        return hit

    monkeypatch.setattr(_radius_lineage, 'locate_anchor', missing)
    result = topo.get_feature_capacity_motifs(
        channel_id, puw.quantity([0.220], 'nm'), backend='python'
    )
    assert result['status'] == 'unresolved'
    assert result['cores'] is None
    high, base = result['levels']
    assert not high['membership_complete']
    assert base['from_capture'] and base['regions']
    (interval,) = result['intervals']
    assert interval['regions']['joins'] is None
    assert interval['join_witnesses'] is None
    assert len(high['unplaced_region_links']) == 2


def test_capacity_motifs_keep_capture_credit_and_require_a_registered_parent():
    ackredit = pytest.importorskip('ackredit')
    topo, channel_id = _tube('original', 'python')
    topo.rename_feature(channel_id, 'tube')
    with ackredit.session('capacity-motifs'):
        report = topo.get_feature_capacity_motifs(
            'tube', puw.quantity([2.2], 'angstroms'), backend='python'
        )
    assert report['feature_id'] == 'tube'
    assert report['source_attribution'] == topo.dfnd.attribution
    assert report['scientific_attribution']['status'] == 'recorded'
    assert 'component_analysis' in {
        r['context']['method'] for r in report['scientific_attribution']['references']
    }
    registry = tpm.Topography()
    channel = registry.add_new_feature('channel')
    with pytest.raises(ValueError, match='shared_faces'):
        registry.get_feature_capacity_motifs(channel, puw.quantity([2.2], 'angstroms'))

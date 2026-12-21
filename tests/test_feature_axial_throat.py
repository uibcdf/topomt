"""Read an independently checked axial neck from a strict parent feature ID."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab import buried_split_reference, mouth_competition
from devtools.benchlab.corridor_path import measure
from devtools.benchlab.probe_access_volumes import native_result
from devtools.reference_validator.verify.geometry import point_is_free, segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd import available_dfnd_backends
from topomt.dfnd._anchor import locate_anchor
from topomt.dfnd.api import _topography_from_dfnd_result


def _captured(model, backend):
    topo = _topography_from_dfnd_result(None, *native_result(model, backend=backend))
    (parent,) = [p for p in topo.values() if p.feature_type != 'mouth']
    return topo, parent


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_axial_throat_survives_subdivision(backend):
    results = []
    for factory in (mouth_competition.fixture, buried_split_reference.fixture):
        model = factory('throat_first')
        topo, parent = _captured(model, backend)
        before = topo.to_records()
        result = topo.get_feature_axial_throat(parent.feature_id)
        assert topo.to_records() == before
        assert result['status'] == 'located'
        assert result['component_key'] == parent.component_key
        assert len(result['opening_ids']) == 2
        throat = result['throat']
        assert throat['position_nm'] == ['-1/4', '0', '0']
        assert len(throat['support_atom_indices']) == 4
        assert throat['extent']['outer_endpoints_nm'] != [throat['position_nm']] * 2
        axis = [tuple(map(F, p)) for p in result['axis_nm']]
        reference = measure(model, axis)
        expected_lo, expected_hi = map(F, reference['capacity_nm'])
        actual_lo, actual_hi = [
            F(puw.get_value(q, to_unit='nm')) for q in throat['probe_capacity_interval']
        ]
        assert max(expected_lo, actual_lo) <= min(expected_hi, actual_hi)
        extent = throat['extent']
        larger = replace(
            model,
            probe=F(extent['comparison_probe_radius_nm']),
            interpretation='exact_rational_nm',
        )
        assert all(
            not point_is_free(larger, tuple(map(F, p)))
            for p in extent['inner_endpoints_nm']
        )
        for start, bound in zip(axis, extent['outer_endpoints_nm'], strict=True):
            exterior = tuple((a + F(b)) / 2 for a, b in zip(start, bound, strict=True))
            assert segment_is_free(larger, start, exterior)
        assert result['scientific_attribution']['references']
        results.append(throat)
    assert results[0] == results[1]


def test_disconnected_chambers_report_unavailable_throats():
    model = replace(mouth_competition.fixture('throat_first'), probe=F(7, 32))
    topo = _topography_from_dfnd_result(None, *native_result(model, backend='python'))
    parents = [p for p in topo.values() if p.feature_type != 'mouth']
    assert len(parents) == 2
    for parent in parents:
        row = topo.get_feature_axial_throat(parent.feature_id)
        assert (row['status'], row['reason'], row['throat']) == (
            'unavailable',
            'requires_two_openings',
            None,
        )


def test_tube_with_nonplanar_ends_proposes_an_axis_on_its_real_openings():
    topo = tpm.get_topography(
        str(tpm.demo['synthetic']['thin_tube_r35.pdb']),
        method='dfnd',
        connectivity_policy='shared_faces',
        probe_radius=puw.quantity(1.4, 'angstroms'),
    )
    (channel,) = topo.get_features(by='type', value='channel')
    row = topo.get_feature_axial_throat(channel.feature_id)
    assert row['axis_nm'] is not None
    assert row['axis_sources'] == ['patch_witness', 'patch_witness']
    assert (row['status'], row['reason']) == ('unavailable', 'blocked_chord')
    graph = topo.dfnd.dfn.region_graph
    for position, oid in zip(row['axis_nm'], row['opening_ids'], strict=True):
        hit = locate_anchor(topo.dfnd, puw.quantity(list(map(F, position)), 'nm'))
        assert hit['component_id'] == row['component_id']
        assert set(hit['patch_ids']) & set(graph['openings'][oid - 1]['patch_ids'])


def test_reused_parent_throat_keeps_units_and_scientific_attribution():
    ackredit = pytest.importorskip('ackredit')
    topo, parent = _captured(mouth_competition.fixture('throat_first'), 'python')
    reference = topo.get_feature_axial_throat(parent.feature_id)
    topo.rename_feature(parent.feature_id, 'passage')
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        with ackredit.session('axial-throat'):
            row = topo.get_feature_axial_throat('passage')
            mouth_id = next(iter(topo.children_of('passage'))).feature_id
            with pytest.raises(ValueError, match='registered DFND shared_faces parent'):
                topo.get_feature_axial_throat(mouth_id)
    assert row['feature_id'] == 'passage'
    assert row['source_attribution'] == topo.dfnd.attribution
    assert row['scientific_attribution']['status'] == 'recorded'
    assert row['throat']['position_nm'] == reference['throat']['position_nm']
    for current, original in zip(
        row['throat']['extent']['length_interval'],
        reference['throat']['extent']['length_interval'],
        strict=True,
    ):
        assert puw.get_value(current, to_unit='angstroms') == puw.get_value(
            original, to_unit='angstroms'
        )

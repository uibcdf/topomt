"""Verify the physical junction evaluator on captured public features."""

from fractions import Fraction as F

import pytest

from devtools.benchlab.junction_decision_study import _frame
from devtools.benchlab.public_junction_evaluation import captured_proposal
from topomt import Topography
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_dogleg_has_same_physical_extent_and_openings_as_the_verified_panel(backend):
    topo, _, _ = _frame('dogleg', backend)
    (channel,) = topo.get_features(by='type', value='channel')
    center, alternatives, saved, expected = captured_proposal('dogleg')
    before = topo.to_records()
    report = topo.evaluate_feature_junction(
        channel.feature_id, center, alternatives, include_volumes=True
    )
    assert report['status'] == 'supported'
    assert report['extent_status'] == 'multiple_extents'
    assert report['result_key'] == saved['result_key']
    assert len(report['extents']) == len(expected['extents'])
    assert report['common_extent_groups'] == next(
        iter(saved['common_extent_groups'].values())
    )
    assert {row['mouth_id'] for row in report['openings'].values()} == {
        m.feature_id for m in topo.children_of(channel.feature_id)
    }
    for key, volume in report['volume_intervals'].items():
        assert [puw.get_value(x, to_unit='nm**3') for x in volume] == pytest.approx(
            [float(F(x)) for x in expected['volumes'][key]], abs=1e-12
        )
    assert topo.to_records() == before


def test_unavailable_alternative_does_not_discard_valid_support():
    topo, _, _ = _frame('dogleg', 'python')
    (channel,) = topo.get_features(by='type', value='channel')
    center, alternatives, _, _ = captured_proposal('dogleg')
    (sections,) = list(alternatives.values())[:1]
    bad = [(puw.quantity([50, 0, 0], 'nm'), sections[0][1]), *sections[1:]]
    result = topo.evaluate_feature_junction(
        channel.feature_id,
        center,
        {
            'valid': sections,
            'outside': bad,
        },
    )
    assert result['status'] == 'supported'
    assert result['extent_status'] == 'single_extent'
    assert result['alternatives']['outside']['unavailable_sections'] == [0]
    assert result['volume_intervals'] is None


def test_two_opening_channel_and_malformed_candidates_are_distinct():
    topo, _, _ = _frame('bend', 'python')
    (channel,) = topo.get_features(by='type', value='channel')
    center, alternatives, _, _ = captured_proposal('dogleg')
    outcome = topo.evaluate_feature_junction(channel.feature_id, center, alternatives)
    assert outcome['status'] == 'unavailable'
    assert outcome['reason'] == 'requires_three_opening_channel'
    with pytest.raises(ArgumentError, match='alternatives'):
        topo.evaluate_feature_junction(channel.feature_id, center, {'bad': []})


def test_an_anchor_on_the_selected_patch_cannot_certify_the_center():
    topo, _, _ = _frame('dogleg', 'python')
    (channel,) = topo.get_features(by='type', value='channel')
    _, alternatives, _, _ = captured_proposal('dogleg')
    sections = next(iter(alternatives.values()))
    center = sections[0][0]
    result = topo.evaluate_feature_junction(
        channel.feature_id, center, {'on patch': sections}
    )
    assert result['status'] == 'unresolved'
    assert result['alternatives']['on patch']['reason'] == 'center_on_selected_patch'
    assert not result['extents'] and result['volume_intervals'] is None


def test_registry_without_geometry_cannot_evaluate_a_motif():
    topo = Topography()
    feature_id = topo.add_new_feature('channel')
    center, alternatives, _, _ = captured_proposal('dogleg')
    out = topo.evaluate_feature_junction(feature_id, center, alternatives)
    assert out['status'] == 'unavailable'
    assert out['reason'] == 'requires_captured_strict_dfnd'
    assert out['result_key'] is None and out['extents'] == []
    assert out['scientific_attribution'] is None


def test_equivalent_cuts_stay_one_extent_and_preserve_attribution_on_renamed_parent():
    ackredit = pytest.importorskip('ackredit')
    topo, _, _ = _frame('dogleg', 'python')
    (channel,) = topo.get_features(by='type', value='channel')
    center, alternatives, _, _ = captured_proposal('dogleg')
    first = next(iter(alternatives.values()))
    reverse = [(p, tuple(-x for x in normal)) for p, normal in reversed(first)]
    topo.rename_feature(channel.feature_id, 'crooked-channel')
    with (
        ackredit.session('junction-evaluation'),
        puw.context(standard_units=['pm', 'fs', 'radians']),
    ):
        result = topo.evaluate_feature_junction(
            'crooked-channel',
            center,
            {'a': first, 'b': reverse},
        )
    assert result['feature_id'] == 'crooked-channel'
    assert result['source_attribution'] == topo.dfnd.attribution
    assert result['scientific_attribution']['status'] == 'recorded'
    assert result['extent_status'] == 'single_extent'
    (extent,) = result['extents']
    assert extent['alternatives'] == ['a', 'b']

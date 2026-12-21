"""Check inferred channel motifs through the public parent query."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import side_arm_reference
from devtools.benchlab.atomic_junction_reference import atomic_fixture
from devtools.benchlab.junction_decision_study import _frame
from devtools.benchlab.public_junction_evaluation import captured_proposal
from devtools.benchlab.section_partition_study import _capture
from topomt import Topography
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError


@pytest.mark.parametrize(
    ('case', 'strategy'), [('y235', 'wall'), ('dogleg', 'turning_routes')]
)
def test_automatic_three_mouth_decision(case, strategy):
    topo, _, _ = _frame(case, 'python')
    (channel,) = topo.get_features(by='type', value='channel')
    before = topo.to_records()
    reference, _, _, expected = captured_proposal(case)
    report = topo.get_feature_channel_motifs(channel.feature_id)
    assert report['status'] == 'supported'
    assert report['strategy'] == strategy
    (motif,) = report['motifs']
    assert motif['center_nm'] == list(map(str, puw.get_value(reference, to_unit='nm')))
    assert len(motif['extents']) == len(expected['extents'])
    assert len(motif['common_extent_groups']) == 1
    assert sorted(motif['routes_nm']) == sorted(report['openings'])
    assert all(
        motif['routes_nm'][oid][-1] == motif['center_nm'] for oid in report['openings']
    )
    assert motif['volume_intervals'] is None
    assert topo.to_records() == before


def test_matched_bend_abstains():
    topo, _, _ = _frame('bend', 'python')
    (channel,) = topo.get_features(by='type', value='channel')
    report = topo.get_feature_channel_motifs(channel.feature_id)
    assert report['status'] == 'unresolved'
    assert not report['motifs']
    assert len(report['openings']) == 2


def test_renamed_channel_keeps_source_credit_under_an_alternate_unit_system():
    ackredit = pytest.importorskip('ackredit')
    model, _, _ = side_arm_reference.fixture('blind')
    topo, _, (channel,) = _capture(model, 'python')
    new = 'renamed-channel'
    topo.rename_feature(channel.feature_id, new)
    before = topo.to_records()
    with (
        ackredit.session('channel-motifs'),
        puw.context(standard_units=['pm', 'fs', 'radians']),
    ):
        result = topo.get_feature_channel_motifs(new, include_volumes=True)
    assert result['feature_id'] == new
    assert len(result['openings']) == 2
    assert result['source_attribution'] == topo.dfnd.attribution
    assert result['scientific_attribution']['status'] == 'recorded'
    (side,) = result['motifs']
    a, b = [puw.get_value(v, to_unit='nm**3') for v in side['volume_interval']]
    assert 0.00756 < a <= b < 0.00757
    assert topo.to_records() == before


def test_registry_only_channel_reports_missing_analysis():
    registry = Topography()
    channel = registry.add_new_feature('channel')
    result = registry.get_feature_channel_motifs(channel)
    assert result['status'] == 'unavailable'
    assert result['reason'] == 'requires_captured_strict_dfnd'
    assert result['scientific_attribution'] is None
    with pytest.raises(ArgumentError, match='include_volumes'):
        registry.get_feature_channel_motifs(channel, include_volumes='yes')


@pytest.mark.parametrize(
    ('case', 'degrees', 'has_connector'),
    [('four_arm_crossing', [4], False), ('paired_channel_junctions', [3, 3], True)],
)
def test_four_mouth_partition_distinguishes_linked_junctions(
    case, degrees, has_connector
):
    model, _, _ = atomic_fixture(case)
    topo, _, (channel,) = _capture(model, 'python')
    report = topo.get_feature_channel_motifs(channel.feature_id)
    assert report['status'] == 'supported'
    assert report['evidence']['selected_alternative'] == '5/4r'
    assert (
        report['evidence']['alternatives']['1r']['status']
        == 'unresolved_piece_assignment'
    )
    assert [m['degree'] for m in report['motifs'] if m['kind'] == 'junction'] == degrees
    assert any(m['kind'] == 'connector' for m in report['motifs']) == has_connector


@pytest.mark.parametrize(
    ('case', 'roots'),
    [
        ('blind', [-F(1, 4)]),
        ('rejoined', [-F(1, 4), F(1, 4)]),
        ('rejoined_left_blocked', [F(1, 4)]),
        ('blind_left_blocked', []),
    ],
)
def test_inferred_side_arm_roots_and_the_separate_void(case, roots):
    model, _, _ = side_arm_reference.fixture(case)
    topo, _, _ = _capture(model, 'python')
    (channel,) = topo.get_features(by='type', value='channel')
    report = topo.get_feature_channel_motifs(channel.feature_id)
    if roots:
        assert report['status'] == 'supported'
        (side,) = report['motifs']
        assert side['kind'] == ('blind_arm' if len(roots) == 1 else 'returning_arm')
        assert sorted(F(row['root_nm'][0]) for row in side['roots']) == roots
        assert report['evidence']['selected_alternatives'] == ['5/2r']
    else:
        assert report['status'] == 'unresolved'
        assert report['reason'] == 'no_side_excursion'
        assert not report['motifs']
        assert len(topo.get_features(by='type', value='void')) == 1

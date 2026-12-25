"""Directional matching retains all positive intersections in one capture."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.directional_dry_relief import study_directional_matches
from devtools.benchlab.local_dry_relief import _fixture as wet_neighbor_fixture
from devtools.benchlab.multisite_dry_relief import _model
from devtools.benchlab.wet_route_and_lineage import _restore


def test_competing_subsets_keep_both_links_to_the_whole_group():
    topo = _capture(_model('pair'))
    whole = topo.discover_dry_reliefs(axis='z')
    two = tuple(topo.evaluate_dry_relief((i,), axis='z') for i in (14, 15))
    alternatives = replace(whole, candidates=two)
    result = whole.compare_candidates(alternatives)
    assert [(link.first_index, link.second_index) for link in result.links] == [
        (0, 0),
        (0, 1),
    ]
    assert [link.extents.intersection_nm3 for link in result.links] == [F(1, 6)] * 2
    (group,) = result.groups
    assert group.first_indices == (0,) and group.second_indices == (0, 1)
    assert not result.first_without_overlap and not result.second_without_overlap
    assert _restore(whole).compare_candidates(_restore(alternatives)) == result


def test_discoveries_from_independent_captures_require_extent_comparison():
    first, second = [
        _capture(_model('pair')).discover_dry_reliefs(axis='z') for _ in range(2)
    ]
    with pytest.raises(ValueError, match='same captured query'):
        first.compare_candidates(second)


def test_directed_pair_controls_distinguish_shared_and_unmatched_caps():
    report = study_directional_matches()
    assert report['both_views']['positive_overlaps'] == [[0, 0, '1/12'], [1, 1, '1/12']]
    assert report['steeper_left']['positive_overlaps'] == [[1, 0, '1/12']]
    assert report['steeper_left']['only_in_z'] == [0]


def test_unqualified_candidate_is_not_counted_as_a_measured_unmatched_cap():
    topo = _capture(wet_neighbor_fixture(F(1)))
    z = topo.discover_dry_reliefs(axis='z')
    x = topo.discover_dry_reliefs(axis='x')
    report = z.compare_candidates(x)
    assert z.candidates[0].status == 'wet_carrier'
    assert report.first_unqualified == (0,)
    assert report.first_without_overlap == ()
    assert report.links == report.groups == ()


def test_matching_retains_completed_method_attribution():
    ackredit = pytest.importorskip('ackredit')
    topo = _capture(_model('pair'))
    z = topo.discover_dry_reliefs(axis='z')
    with ackredit.session('directional-relief-correspondence'):
        report = z.compare_candidates(z)
    assert {
        r['context']['method'] for r in tpm.get_attribution(report)['references']
    } == {'component_analysis'}

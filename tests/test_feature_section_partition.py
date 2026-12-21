"""Block one physical section and retain a distinct crossing in its plane."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import (
    buried_split_reference,
    mouth_competition,
    side_arm_reference,
)
from devtools.benchlab.probe_access_volumes import native_result
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends
from topomt.dfnd.api import _topography_from_dfnd_result


def _received(model, backend):
    topo = _topography_from_dfnd_result(None, *native_result(model, backend=backend))
    (parent,) = topo.get_features(by='type', value='channel')
    return topo, parent


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize(
    'state, expected', [('blind', 'separating'), ('rejoined', 'bypass')]
)
def test_block_only_the_selected_planar_piece(backend, state, expected):
    model, _, _ = side_arm_reference.fixture(state)
    topo, parent = _received(model, backend)
    before = topo.to_records()
    report = topo.get_feature_section_partition(
        parent.feature_id, puw.quantity([0, 0, 0], 'nm'), (1, 0, 0)
    )
    assert report['status'] == expected
    assert len(report['portals']) == 2
    assert len(report['remaining_components']) == (1 if state == 'rejoined' else 2)
    opening_counts = sorted(
        len(s['opening_ids']) for s in report['remaining_components']
    )
    assert opening_counts == ([2] if state == 'rejoined' else [1, 1])
    assert topo.to_records() == before


def test_observed_section_volumes_include_two_fractions_of_one_wet_node():
    results = []
    for fixture in (mouth_competition.fixture, buried_split_reference.fixture):
        topo, parent = _received(fixture('throat_first'), 'python')
        with puw.context(standard_units=['pm', 'fs', 'radians']):
            report = topo.get_feature_section_partition(
                parent.feature_id,
                puw.quantity([F(-1, 4), 0, 0], 'nm'),
                (1, 0, 0),
                include_volumes=True,
            )
        assert report['status'] == 'separating'
        left, right = report['parts'].values()
        shared = left['regions'].keys() & right['regions'].keys()
        if fixture is buried_split_reference.fixture:
            (rid,) = shared
            assert [
                puw.get_value(part['regions'][rid][0], to_unit='nm**3')
                for part in (left, right)
            ] == pytest.approx([3.52618017e-5] * 2)
        else:
            assert not shared
        results.append(
            [
                tuple(
                    puw.get_value(v, to_unit='nm**3') for v in part['volume_interval']
                )
                for part in (left, right)
            ]
        )
    for a, b in zip(*results, strict=True):
        assert max(a[0], b[0]) <= min(a[1], b[1])


def test_section_query_validates_its_geometry_and_records_completed_analysis():
    ackredit = pytest.importorskip('ackredit')
    topo, parent = _received(mouth_competition.fixture('throat_first'), 'python')
    position = puw.quantity([F(-1, 4), 0, 0], 'nm')
    for normal in (('1', 0, 0), (0, 0, 0), (float('inf'), 0, 1), None):
        with pytest.raises(ArgumentError, match='normal'):
            topo.get_feature_section_partition(parent.feature_id, position, normal)
    with pytest.raises(ArgumentError, match='include_volumes'):
        topo.get_feature_section_partition(
            parent.feature_id, position, (1, 0, 0), include_volumes=1
        )
    topo.rename_feature(parent.feature_id, 'passage')
    with ackredit.session('section-partition'):
        report = topo.get_feature_section_partition('passage', position, (1, 0, 0))
    assert report['feature_id'] == 'passage'
    assert report['source_attribution'] == topo.dfnd.attribution
    assert report['scientific_attribution']['status'] == 'recorded'

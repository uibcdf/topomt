"""Check a supplied polyline against its strict parent and all atom spheres."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import bend_section_study, mouth_competition
from devtools.benchlab.catalog_topology import run
from devtools.benchlab.probe_access_volumes import native_result
from topomt import pyunitwizard as puw
from topomt.dfnd.api import _topography_from_dfnd_result


def test_supplying_a_vertex_at_the_throat_keeps_one_minimum():
    model = mouth_competition.fixture('throat_first')
    topo = _topography_from_dfnd_result(None, *native_result(model, backend='python'))
    (parent,) = topo.get_features(by='type', value='channel')
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        row = topo.get_feature_route_clearance(
            parent.feature_id,
            puw.quantity([[-0.75, 0, 0], [-0.25, 0, 0], [0.75, 0, 0]], 'nm'),
        )
        straight = topo.get_feature_axial_throat(parent.feature_id)
    assert row['status'] == 'measured'
    (neck,) = row['limiting_positions']
    assert neck['position_nm'] == ['-1/4', '0', '0']
    assert neck['route_parameter'] == '1'
    assert not neck['terminal']
    assert neck['atom_indices'] == straight['throat']['support_atom_indices']
    for r, s in zip(
        row['capacity_interval'], straight['throat']['probe_capacity_interval']
    ):
        assert puw.get_value(r, to_unit='nm') == puw.get_value(s, to_unit='nm')


def test_curved_route_matches_the_frozen_all_atom_clearance():
    _, archived, _ = bend_section_study.inputs()
    topo = run('curved_tube_120', 1.4, backend='python')
    (parent,) = topo.get_features(by='type', value='channel')
    path = bend_section_study.center._path(archived['metrics'])
    row = topo.get_feature_route_clearance(
        parent.feature_id, puw.quantity([list(p) for p in path], 'nm')
    )
    assert row['status'] == 'measured'
    lower, upper = [
        F(puw.get_value(bound, to_unit='nm')) for bound in row['capacity_interval']
    ]
    expected_lo, expected_hi = map(F, archived['metrics']['capacity_nm'])
    assert max(lower, expected_lo) <= min(upper, expected_hi)
    assert {i for p in row['limiting_positions'] for i in p['atom_indices']} == {
        int(i) for i in archived['metrics']['atoms']
    }
    rejected = topo.get_feature_route_clearance(
        parent.feature_id, puw.quantity([list(path[0]), list(path[-1])], 'nm')
    )
    assert (rejected['status'], rejected['reason']) == ('unavailable', 'blocked_route')
    with pytest.raises(ValueError, match='explicit length'):
        topo.get_feature_route_clearance(parent.feature_id, path)

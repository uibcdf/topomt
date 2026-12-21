"""Recover original openings from connected planes and finite slabs."""

from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab.lattice_lanes import LANES
from devtools.benchlab.motif_qualification import _capture
from devtools.benchlab.public_section_exits import _snapshot
from devtools.benchlab.route_escape_study import inputs
from devtools.benchlab.simple_cubic_lattice import model_at
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends


def _at(p):
    return puw.quantity(list(p), 'nm')


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_plane_recovers_both_turns_missed_by_every_ray(backend):
    model, _, _ = inputs('four_arm_crossing')
    topo, _, (parent,), _ = _capture(model, backend)
    before = _snapshot(topo)
    point = _at((F('.032'), 0, 0))
    normal = (1, 0, 0)
    rays = topo.get_feature_section_exits(
        parent.feature_id, [(point, normal)], backend=backend
    )
    assert rays['stations'][0]['status'] == 'unresolved'
    answer = topo.get_feature_section_access(
        parent.feature_id, point, normal, backend=backend
    )
    assert answer['status'] == 'reaches_hull'
    selected = answer['pieces'][answer['selected_piece_id']]
    assert len(selected['openings']) == 2
    assert selected['caps_reached'] == []
    assert all(o['mouth_id'] for o in selected['openings'].values())
    assert _snapshot(topo) == before


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_wider_slab_recovers_exit_and_retains_virtual_caps(backend):
    model, _, _ = inputs('four_arm_crossing')
    topo, _, (parent,), _ = _capture(model, backend)
    point = _at((F('.04'), 0, 0))
    answer = topo.get_feature_section_access(parent.feature_id, point, (1, 0, 0))
    assert answer['status'] == 'no_hull_access'
    for lower, expected in (('.039', 'no_hull_access'), ('.030', 'reaches_hull')):
        limits = _at((F(lower), 0, 0)), _at((F('.050'), 0, 0))
        result = topo.get_feature_section_access(
            parent.feature_id,
            point,
            (1, 0, 0),
            slab_limits=limits,
            backend=backend,
        )
        assert result['status'] == expected
        selected = result['pieces'][result['selected_piece_id']]
        assert selected['caps_reached'] == ['lower', 'upper']
        assert len(selected['openings']) == (2 if expected == 'reaches_hull' else 0)
        assert F(result['slab']['thickness_squared_nm2']) == (F('.050') - F(lower)) ** 2


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_lattice_keeps_four_pieces_at_tangency(backend):
    topo, _, (parent,), _ = _capture(model_at(3), backend)
    y, z = LANES['++']
    station = _at((0, y, z))
    for n, count, exits in ((5, 4, 0), (6, 4, 0), (7, 1, 16)):
        limits = tuple(_at((F(s * n, 32), 0, 0)) for s in (-1, 1))
        result = topo.get_feature_section_access(
            parent.feature_id,
            station,
            (-2, 0, 0),
            slab_limits=limits,
            backend=backend,
        )
        assert len(result['pieces']) == count
        assert result['status'] == ('reaches_hull' if exits else 'no_hull_access')
        selected = result['pieces'][result['selected_piece_id']]
        assert len(selected['openings']) == exits
        assert all(
            p['caps_reached'] == ['lower', 'upper'] for p in result['pieces'].values()
        )


def test_section_access_validates_shape_and_rejects_unsupported_stations():
    absent = tpm.Topography()
    fid = absent.add_new_feature('channel')
    station = _at((0, 0, 0))
    with pytest.raises(ValueError, match='shared_faces'):
        absent.get_feature_section_access(fid, station, (1, 0, 0))
    with pytest.raises(ArgumentError, match='slab_limits'):
        absent.get_feature_section_access(
            fid, station, (1, 0, 0), slab_limits=[station]
        )

    topo, _, (parent,), _ = _capture(model_at(3), 'python')
    outside = _at((1, 1, 1))
    result = topo.get_feature_section_access(parent.feature_id, outside, (1, 0, 0))
    assert result['status'] == 'unavailable' and result['selected_piece_id'] is None
    with pytest.raises(ValueError, match='opposite sides'):
        topo.get_feature_section_access(
            parent.feature_id,
            _at((0, F(1, 4), F(1, 4))),
            (1, 0, 0),
            slab_limits=(_at((F(1, 10), 0, 0)), _at((F(1, 5), 0, 0))),
        )


def test_reversing_normal_swaps_cap_positions_and_keeps_original_exit_ownership():
    model, _, _ = inputs('four_arm_crossing')
    topo, _, (parent,), _ = _capture(model, 'python')
    station = _at((F('.04'), 0, 0))
    limits = _at((F('.030'), 0, 0)), _at((F('.050'), 0, 0))
    forwards, backwards = [
        topo.get_feature_section_access(
            parent.feature_id, station, n, slab_limits=limits, backend='python'
        )
        for n in ((1, 0, 0), (-2, 0, 0))
    ]
    assert (
        forwards['slab']['lower_plane_point_nm']
        == backwards['slab']['upper_plane_point_nm']
    )
    assert (
        forwards['slab']['thickness_squared_nm2']
        == backwards['slab']['thickness_squared_nm2']
    )
    assert forwards['pieces'] == backwards['pieces']


def test_connected_reader_credits_the_analysis_and_retains_original_capture():
    ackredit = pytest.importorskip('ackredit')
    topo, _, (parent,), _ = _capture(model_at(3), 'python')
    with ackredit.session('connected section access'):
        result = topo.get_feature_section_access(
            parent.feature_id,
            _at((0, *LANES['++'])),
            (1, 0, 0),
            backend='python',
        )
    assert result['source_attribution'] == topo.dfnd.attribution
    credit = result['scientific_attribution']
    assert credit['status'] == 'recorded'
    assert 'component_analysis' in {
        row['context']['method'] for row in credit['references']
    }

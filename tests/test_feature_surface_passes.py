"""Verify wall passes independently of finite interior graph connectivity."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab import interior_wall_join, raised_wall_pass, surface_wall_sweep
from devtools.benchlab.motif_qualification import _capture, _state
from devtools.reference_validator.model import Box
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends


def _floor(model):
    return [a.source_id for a in model.atoms if a.center[2] == 0]


@pytest.mark.parametrize('backend', available_dfnd_backends())
@pytest.mark.parametrize('case', ['symmetric', 'asymmetric'])
def test_keeps_every_first_surface_pass_on_the_declared_chart(case, backend):
    model, _, _ = surface_wall_sweep.fixture(case)
    topo, captured, (parent,), _ = _capture(model, backend)
    before = _state(topo, captured), topo.to_records()
    answer = topo.get_feature_surface_passes(
        parent.feature_id, list(reversed(_floor(model))), backend=backend
    )
    expected = surface_wall_sweep.oracle(case)
    assert answer['status'] == 'connected'
    assert answer['interior']['status'] == 'connected'
    assert answer['first_join_height2_nm2'] == expected['first_join_height2_nm2']
    assert [p['xy_nm'] for p in answer['passes']] == expected['first_passes_xy_nm']
    assert [b['vertices_xy_nm'] for b in answer['basins']] == [
        [p] for p in expected['basins_xy_nm']
    ]
    for p in answer['passes']:
        assert p['support_edges']
        attached = p['witness']['regions_by_atom']
        assert attached.keys() == set(p['limiting_atoms'])
        assert all(
            set(ids) <= set(parent.region_ids) and ids for ids in attached.values()
        )
    assert (_state(topo, captured), topo.to_records()) == before


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_detached_walls_are_separate_despite_a_finite_interior_join(backend):
    model, _, _ = interior_wall_join.fixture()
    topo, _, (parent,), _ = _capture(model, backend)
    answer = topo.get_feature_surface_passes(
        parent.feature_id,
        _floor(model),
        layer_thickness=puw.quantity(F(1, 20), 'nm'),
        backend=backend,
    )
    assert answer['status'] == 'separate'
    assert answer['passes'] == [] and answer['first_join_height2_nm2'] is None
    assert answer['interior']['status'] == 'connected'
    assert len(answer['interior']['route']['crossings']) == 5
    assert answer['interior']['depth_join']['depth_hops'] == 0
    assert answer['interior']['depth_join']['endpoint_depths_hops'] == [[1], [1]]
    layer = answer['layer_separation']
    assert layer['thickness_nm'] == '1/20'
    assert layer['status'] == 'separate'
    assert set(layer['endpoint_groups'][0]).isdisjoint(layer['endpoint_groups'][1])
    assert sorted(i for group in layer['ball_groups'] for i in group) == [
        a.source_id for a in model.atoms
    ]


def test_layer_tangency_remains_unresolved_and_uses_received_units():
    model, _, _ = interior_wall_join.fixture()
    topo, _, (parent,), _ = _capture(model, 'python')
    answer = topo.get_feature_surface_passes(
        parent.feature_id,
        _floor(model),
        layer_thickness=puw.quantity(0.625, 'angstroms'),
        backend='python',
    )
    assert answer['status'] == 'unresolved'
    assert answer['layer_separation']['thickness_nm'] == '1/16'
    assert answer['layer_separation']['status'] == 'unresolved'
    assert answer['interior']['status'] == 'connected'


def test_obstructed_chart_abstains_and_does_not_register_a_surface_pass():
    model, _ = raised_wall_pass.fixture()
    topo, _, (parent,), _ = _capture(model, 'python')
    before = topo.to_records()
    answer = topo.get_feature_surface_passes(parent.feature_id, _floor(model))
    assert answer['status'] == 'unresolved'
    assert not answer['passes']
    assert answer['interior'] is None
    assert topo.to_records() == before


def test_chart_on_the_high_x_face_preserves_capture_and_reached_credit():
    ackredit = pytest.importorskip('ackredit')
    source, _, _ = surface_wall_sweep.fixture('symmetric')
    selected = _floor(source)
    model = replace(
        source,
        atoms=tuple(
            replace(a, center=(1 - a.center[2], *a.center[:2])) for a in source.atoms
        ),
        domain=Box((F(1, 4), F(-1, 2), F(-1, 4)), (F(1), F(1, 2), F(1, 4))),
    )
    topo, _, (parent,), _ = _capture(model, 'python')
    topo.rename_feature(parent.feature_id, 'wall-feature')
    with ackredit.session('wall-passes'):
        answer = topo.get_feature_surface_passes('wall-feature', selected)
    assert answer['status'] == 'connected'
    assert answer['frame'] == dict(
        chart_axes=[1, 2], normal_axis=0, normal_sign=-1, plane_coordinate_nm='1'
    )
    assert answer['first_join_height2_nm2'] == '21/256'
    assert answer['feature_id'] == 'wall-feature'
    assert answer['source_attribution'] == topo.dfnd.attribution
    credit = answer['scientific_attribution']
    assert credit['status'] == 'recorded'
    methods = {row['context']['method'] for row in credit['references']}
    assert {'component_analysis', 'networkx'} <= methods


def test_requires_strict_parent_and_dimensioned_thickness():
    topo = tpm.Topography()
    parent = topo.add_new_feature('channel')
    with pytest.raises(ValueError, match='shared_faces'):
        topo.get_feature_surface_passes(parent, [0, 1, 2])
    for inputs in ([], [0, 1, 1]):
        with pytest.raises(ArgumentError, match='wall_atom_indices'):
            topo.get_feature_surface_passes(parent, inputs)
    with pytest.raises(ArgumentError, match='layer_thickness'):
        topo.get_feature_surface_passes(parent, [0, 1, 2], layer_thickness=0.1)

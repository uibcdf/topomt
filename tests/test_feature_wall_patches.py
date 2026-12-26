"""Surface connectivity is stricter than a list of atoms or sphere overlaps."""

import pickle
from fractions import Fraction as F
from itertools import product

import pytest

import topomt as tpm
from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.tube_core_fields import fixture
from tests.test_feature_face_contacts import _result
from tests.test_feature_opening_areas import _bounds, _overlap, _sum
from tests.test_limiting_contacts import _belt
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import DelaunayFlowNetwork, DFNDQuery
from topomt.dfnd.api import _topography_from_dfnd_result


def _one(topo):
    (fid,) = [k for k in topo if topo[k].feature_type != 'mouth']
    return fid


def _check_areas(topo, fid, surface):
    walls = topo.get_feature_wall_areas(fid)
    pieces = surface['pieces']
    assert walls['result_key'] == surface['result_key']
    assert walls['mesh_key'] == surface['mesh_key']
    assert surface['source_id'] == topo.input_context.source_id
    selected = set(surface['selected_atom_indices'])
    assert {p['atom_index'] for p in pieces.values()} == walls[
        'atoms'
    ].keys() & selected
    assert sorted(i for p in surface['patches'] for i in p['piece_ids']) == sorted(
        pieces
    )
    for kind in ('wall', 'contact'):
        for i in walls['atoms'].keys() & selected:
            _overlap(
                _bounds(walls['atoms'][i][kind]),
                _sum(_bounds(p[kind]) for p in pieces.values() if p['atom_index'] == i),
            )
        _overlap(
            _bounds(surface[kind]), _sum(_bounds(p[kind]) for p in surface['patches'])
        )


def test_equal_area_adjacent_and_diagonal_pairs_on_both_chambers():
    topo = _capture(fixture(0.215, 'original'))
    children = topo.register_axial_chambers(_one(topo), backend='python')
    for fid in children:
        edge = topo.get_feature_wall_patches(fid, [5, 4])
        diagonal = topo.get_feature_wall_patches(fid, [4, 7])
        assert edge['part_of'].child_id == fid
        assert [p['atom_indices'] for p in edge['patches']] == [(4, 5)]
        assert [p['atom_indices'] for p in diagonal['patches']] == [(4,), (7,)]
        assert len(edge['joins']) == 1 and not diagonal['joins']
        for kind in ('wall', 'contact'):
            _overlap(_bounds(edge[kind]), _bounds(diagonal[kind]))
        _check_areas(topo, fid, edge)
        _check_areas(topo, fid, diagonal)


@pytest.mark.parametrize(
    'radius,connected', [(F(31, 8), True), (F(4), True), (F(33, 8), False)]
)
def test_a_third_sphere_can_hide_the_arc_without_moving_the_outer_atoms(
    radius, connected
):
    _, data = _belt(radius)
    network = data.network
    raw = network.get_topography(query=data.dfn.query, backend='python', min_size=0)
    topo = _topography_from_dfnd_result(None, network, raw)
    fid = _one(topo)
    # The two outer spheres meet along a quarter-circle of radius 4.
    # At equality the central sphere has only a curve and cannot split them.
    surface = topo.get_feature_wall_patches(fid, [0, 2])
    assert len(surface['patches']) == (1 if connected else 2)
    _check_areas(topo, fid, surface)


def _box(sites, radius):
    points = [*sites, *product((-2, 2), repeat=3)]
    network = DelaunayFlowNetwork.from_coordinates_and_radii(
        puw.quantity(points, 'nm'),
        puw.quantity([radius - 0.125] * len(sites) + [0.125] * 8, 'nm'),
    )
    raw = network.get_topography(
        query=DFNDQuery(
            probe_radius=0.125,
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
        ),
        backend='python',
        workers=1,
        min_size=0,
    )
    return _topography_from_dfnd_result(None, network, raw)


def test_a_single_atom_can_face_one_component_in_two_disconnected_pieces():
    # The central power cell has |y|,|z| <= 3/8. Its sphere of radius
    # 5/8 covers the entire x=0 section and both ends remain in one wet parent.
    topo = _box(
        [(0, 0, 0), (0, 0.75, 0), (0, -0.75, 0), (0, 0, 0.75), (0, 0, -0.75)], 0.625
    )
    fid = _one(topo)
    surface = topo.get_feature_wall_patches(fid, [0])
    assert [p['atom_indices'] for p in surface['patches']] == [(0,), (0,)]
    a, b = surface['patches']
    _overlap(_bounds(a['wall']), _bounds(b['wall']))
    _check_areas(topo, fid, surface)


@pytest.mark.parametrize('radius,n', [(0.5, 2), (0.5000000000000001, 1)])
def test_exact_tangency_does_not_join_surfaces(radius, n):
    topo = _box([(-0.5, 0, 0), (0.5, 0, 0)], radius)
    surface = topo.get_feature_wall_patches(_one(topo), [0, 1])
    assert len(surface['patches']) == n
    assert tpm.get_attribution(pickle.loads(pickle.dumps(surface)))['references']


def test_shared_carriers_keep_only_the_patches_of_the_queried_pocket():
    topo = _result(1.4)
    pockets = [fid for fid in topo if topo[fid].feature_type == 'pocket']
    assert len(pockets) == 2
    for fid in pockets:
        surface = topo.get_feature_wall_patches(fid)
        _check_areas(topo, fid, surface)
        assert len(surface['pieces']) == 4
    assert not topo.get_feature_wall_patches(fid, [])['patches']
    with pytest.raises(ValueError, match='source'):
        topo.get_feature_wall_patches(fid, [0], source_id='foreign')
    with pytest.raises(ValueError, match='source'):
        topo.get_feature_wall_patches(fid, [42])
    with pytest.raises(ArgumentError):
        topo.get_feature_wall_patches(fid, [2, 2])

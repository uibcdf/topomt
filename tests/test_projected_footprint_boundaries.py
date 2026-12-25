"""Boundary and hole geometry recovered from a supplied footprint union."""

from fractions import Fraction as F

import molsysmt as msm
import numpy as np
import pytest

import topomt as tpm
from devtools.benchlab.local_polygonal_interface import FOOTPRINT_GAP, B, capture
from devtools.benchlab.wet_route_and_lineage import _restore
from topomt import pyunitwizard as puw


def _patch(name, chains):
    topo = capture(FOOTPRINT_GAP.with_name(f'{name}.pdb'), probe=1.5)
    aid = topo.declare_interface('chain_id != "B"', B)
    fid = topo.register_projected_interface(
        aid,
        axis='x',
        maximum_gap=puw.quantity(0.25, 'nm'),
        subfootprints=[f'chain_id == "{c}"' for c in (*chains, 'B')],
    )
    return topo.get_feature_interface_patch(fid)


def test_two_holes_keep_the_island_as_an_inner_contour():
    patch = _patch('footprint_two_holes', 'ACDEFG')
    result = patch.get_footprint_boundaries()
    assert len(result.walks_nm) == 4
    assert patch.get_footprint_topology().hole_count == len(result.holes) == 2
    first, second = sorted(result.holes, key=lambda h: h.area_nm2)
    assert first.area_nm2 == F(11, 128)
    assert first.area_squared_nm4 == F(121, 16384)
    assert len(first.islands_nm) == 1
    assert (
        min(p[1] for p in first.boundary_nm),
        max(p[1] for p in first.boundary_nm),
    ) == (-F(1, 4), -F(1, 16))
    assert second.area_nm2 == F(3, 32)
    assert second.islands_nm == ()
    assert _restore(patch).get_footprint_boundaries() == result


def test_point_contact_has_no_hole():
    patch = _patch('footprint_point_contact', 'AC')
    result = patch.get_footprint_boundaries()
    assert len(result.walks_nm) == 1
    assert result.walks_nm[0].count((F(0), F(0), F(0))) == 2
    assert result.holes == ()


def test_oblique_boundary_area_squares_remain_exact():
    path = FOOTPRINT_GAP.with_name('footprint_ring.pdb')
    source = msm.convert(str(path), to_form='molsysmt.MolSys')
    x, y, z = np.moveaxis(
        puw.get_value(source.structures.coordinates, to_unit='nm'), -1, 0
    )
    source.structures.coordinates = puw.quantity(
        np.stack((z, x - y, x + y), axis=-1), 'nm'
    )
    topo = tpm.get_topography(
        source,
        method='dfnd',
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
        backend='python',
        workers=1,
        probe_radius=puw.quantity(2.0, 'nm'),
    )
    aid = topo.declare_interface('chain_id != "B"', B)
    patch = topo.evaluate_projected_interface(
        aid,
        normal=(0, 1, 1),
        maximum_gap=puw.quantity(0.5, 'nm'),
        subfootprints=[f'chain_id == "{c}"' for c in 'ACDEB'],
    )
    (hole,) = patch.get_footprint_boundaries().holes
    assert patch.status == 'measured'
    assert hole.area_squared_nm4 == F(1, 8)
    assert hole.area_nm2 == pytest.approx(0.125**0.5)


def test_boundary_analysis_keeps_completed_method_attribution():
    ackredit = pytest.importorskip('ackredit')
    patch = _patch('footprint_ring', 'ACDE')
    with ackredit.session('projected-boundaries'):
        boundaries = patch.get_footprint_boundaries()
    assert {
        r['context']['method'] for r in tpm.get_attribution(boundaries)['references']
    } == {'component_analysis'}

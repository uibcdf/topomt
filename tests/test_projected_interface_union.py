"""Exact union of supplied footprints and its captured interface evidence."""

from fractions import Fraction as F

import molsysmt as msm
import numpy as np
import pytest

import topomt as tpm
from devtools.benchlab.local_polygonal_interface import (
    FOOTPRINT_GAP,
    SEAM,
    A,
    B,
    capture,
)
from devtools.benchlab.wet_route_and_lineage import _restore
from topomt import pyunitwizard as puw

C = 'chain_id == "C"'
GAP = puw.quantity(0.25, 'nm')


def test_union_preserves_gap_and_has_its_own_realization():
    topo = capture(FOOTPRINT_GAP, probe=1.5)
    aid = topo.declare_interface('chain_id != "B"', B)
    line = dict(axis='x', maximum_gap=GAP)
    convex = topo.register_projected_interface(aid, **line)
    union = topo.register_projected_interface(aid, subfootprints=(C, B, A), **line)
    assert (
        topo.register_projected_interface(aid, subfootprints=(A, B, C), **line) == union
    )
    assert union != convex
    patch = topo.get_feature_interface_patch(union)
    assert patch.area_nm2 == patch.projected_area_nm2 == F(1, 4)
    assert patch.area_squared_nm4 == F(1, 16)
    assert len(patch.polygons_nm) == 2 and patch.polygon_nm == ()
    assert sum(p.area_nm2 for p in patch.carriers) == F(1, 4)
    assert all(
        max(p[1] for p in polygon) <= -F(1, 4) or min(p[1] for p in polygon) >= F(1, 4)
        for polygon in patch.polygons_nm
    )
    assert patch.subfootprint_atom_indices == (
        ((0, 1, 2, 3), (4, 5, 6, 7)),
        ((8, 9, 10, 11),),
    )
    assert topo.get_feature_interface_patch(convex).area_nm2 == F(1, 2)
    restored = _restore(topo)
    restored.rename_feature(union, 'split')
    assert restored.get_interface_realization('split').patch == patch
    assert len(restored.get_interface_realizations(aid)) == 2
    restored.remove_feature('split')
    assert restored.get_interface_realizations(aid)[0].feature_id == convex


def test_overlapping_subfootprints_count_their_intersection_once():
    topo = capture(FOOTPRINT_GAP.with_name('footprint_overlap.pdb'), probe=1.5)
    aid = topo.declare_interface('chain_id != "B"', B)
    patch = topo.evaluate_projected_interface(
        aid, axis='x', maximum_gap=GAP, subfootprints=(A, B, C)
    )
    assert patch.status == 'measured'
    assert patch.area_nm2 == F(1, 2) and patch.area_squared_nm4 == F(1, 4)
    assert sum(p.area_nm2 for p in patch.carriers) == F(1, 2)
    assert len(patch.polygons_nm) == 2


def test_union_area_squared_is_exact_on_an_oblique_plane():
    source = msm.convert(str(FOOTPRINT_GAP), to_form='molsysmt.MolSys')
    coords = puw.get_value(source.structures.coordinates, to_unit='nm')
    x, y, z = np.moveaxis(coords, -1, 0)
    source.structures.coordinates = puw.quantity(
        np.stack((x - y, x + y, z), axis=-1), 'nm'
    )
    topo = tpm.get_topography(
        source,
        method='dfnd',
        connectivity_policy='shared_faces',
        dry_adjacency='positive_area',
        backend='python',
        workers=1,
        probe_radius=puw.quantity(1.5, 'nm'),
    )
    aid = topo.declare_interface('chain_id != "B"', B)
    patch = topo.evaluate_projected_interface(
        aid,
        normal=(1, 1, 0),
        maximum_gap=puw.quantity(0.5, 'nm'),
        subfootprints=(A, C, B),
    )
    assert patch.status == 'measured'
    assert len(patch.polygons_nm) == 2 and patch.area_squared_nm4 == F(1, 8)
    assert patch.gap_squared_nm2 == F(1, 8)


def test_wet_and_gap_rejections_keep_union_geometry_and_no_live_support():
    topo = capture(FOOTPRINT_GAP, probe=1.5)
    aid = topo.declare_interface('chain_id != "B"', B)
    excluded = topo.evaluate_projected_interface(
        aid, axis='x', maximum_gap=puw.quantity(0.125, 'nm'), subfootprints=(A, B, C)
    )
    assert excluded.status == 'gap_excluded'
    assert excluded.area_nm2 is None and excluded.projected_area_nm2 == F(1, 4)
    wet = capture(SEAM, probe=0.0625)
    aid = wet.declare_interface(A, B)
    params = dict(axis='x', maximum_gap=GAP, subfootprints=(A, B))
    report = wet.evaluate_projected_interface(aid, **params)
    assert report.status == 'wet_carrier' and len(report.wet_carrier_ids) == 2
    assert report.polygons_nm and report.support is None
    with pytest.raises(ValueError, match='wet_carrier'):
        wet.register_projected_interface(aid, **params)


@pytest.mark.parametrize(
    'choices',
    [A, (), (A, B), (A, A, B, C), ('all',), (A, B, 'atom_index in [4, 5]')],
)
def test_subfootprints_must_partition_the_declared_atom_sets(choices):
    topo = capture(FOOTPRINT_GAP, probe=1.5)
    aid = topo.declare_interface('chain_id != "B"', B)
    with pytest.raises(ValueError, match='[Ss]ubfootprint'):
        topo.evaluate_projected_interface(
            aid, axis='x', maximum_gap=GAP, subfootprints=choices
        )
    assert topo.get_interface_realizations(aid) == ()

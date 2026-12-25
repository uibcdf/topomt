"""Scientifically bounded admission of local polygonal interface patches."""

from fractions import Fraction as F

import pytest

from devtools.benchlab.local_polygonal_interface import (
    INPUT,
    SEAM,
    A,
    B,
    capture,
    study_footprint_gap,
)
from devtools.benchlab.wet_route_and_lineage import _restore
from topomt import pyunitwizard as puw
from topomt.features import Feature2D

GAP = puw.quantity(0.25, 'nm')


def test_convex_interface_includes_the_known_gap_between_supplied_footprints():
    control = study_footprint_gap()
    assert control['convex_area_nm2'] == '1/2'
    assert control['supplied_disjoint_areas_nm2'] == ['1/8', '1/8']
    assert control['gap_filled_by_convex_envelope_nm2'] == '1/4'


def test_triangle_overlap_in_a_wet_capture_keeps_spectator_roles_separate():
    topo = capture()
    aid = topo.declare_interface(A, B)
    prior = tuple(topo)
    assert topo.dfnd.dfn.region_graph['components'] and prior
    fid = topo.register_projected_interface(aid, axis='x', maximum_gap=GAP)
    patch = topo.get_feature_interface_patch(fid)
    assert patch.area_nm2 == F(9, 128)
    assert set(patch.polygon_nm) == {
        (F(0), F(1, 8), F(0)),
        (F(0), F(1, 2), F(0)),
        (F(0), F(1, 8), F(3, 8)),
    }
    assert len(patch.carriers) == 5
    assert sum(p.area_nm2 for p in patch.carriers) == patch.area_nm2
    assert any(7 in p.atom_indices for p in patch.carriers)
    assert sorted(topo[fid].atom_indices) == list(range(6))
    assert tuple(i for i in topo if i != fid) == prior
    assert patch.opposite_face_contacts == ()
    including_spectator = topo.declare_interface(
        A, 'chain_id == "B" or atom_index == 7'
    )
    expanded = topo.evaluate_projected_interface(
        including_spectator, axis='x', maximum_gap=GAP
    )
    assert expanded.polygon_nm == patch.polygon_nm
    assert expanded.carriers == patch.carriers
    assert topo.get_interface_association(including_spectator).participants[
        1
    ].atom_indices == (3, 4, 5, 7)


def test_wet_carriers_and_nonplanar_endpoints_leave_declarations_intact():
    topo = capture(INPUT, probe=0.0625)
    aid = topo.declare_interface(A, B)
    prior = tuple(topo)
    wet = topo.evaluate_projected_interface(aid, axis='x', maximum_gap=GAP)
    assert wet.status == 'wet_carrier' and wet.wet_carrier_ids
    assert wet.projected_area_nm2 == F(9, 128)
    assert wet.support is None and wet.area_nm2 is None
    with pytest.raises(ValueError, match='wet_carrier'):
        topo.register_projected_interface(aid, axis='x', maximum_gap=GAP)
    for selection in ('chain_id != "B"', 'atom_index in [0, 1]'):
        other = topo.declare_interface(selection, B)
        assert (
            topo.evaluate_projected_interface(other, axis='x', maximum_gap=GAP).status
            == 'unsupported_geometry'
        )
        assert topo.get_interface_realizations(other) == ()
    assert topo.get_interface_realizations(aid) == ()
    assert tuple(topo) == prior


def test_midplane_face_support_is_counted_once_with_both_sides_checked():
    topo = capture(SEAM)
    aid = topo.declare_interface(A, B)
    patch = topo.evaluate_projected_interface(aid, axis='x', maximum_gap=GAP)
    assert patch.status == 'measured'
    assert patch.area_nm2 == F(9, 128)
    assert len(patch.carriers) == len(patch.opposite_face_contacts) == 1
    (owner,), (contact,) = patch.carriers, patch.opposite_face_contacts
    assert owner.tetrahedron_id != contact.tetrahedron_id
    assert owner.polygon_nm == contact.polygon_nm
    assert owner.area_nm2 == contact.area_nm2 == patch.area_nm2
    wet = capture(SEAM, probe=0.0625)
    negative = wet.evaluate_projected_interface(
        wet.declare_interface(A, B), axis='x', maximum_gap=GAP
    )
    assert negative.status == 'wet_carrier'
    assert set(negative.wet_carrier_ids) == {
        owner.tetrahedron_id,
        contact.tetrahedron_id,
    }


def test_typed_realization_follows_the_registry_and_saved_feature_id():
    from topomt.topography.relations import InterfaceRealization

    topo = capture()
    aid = topo.declare_interface(A, B)
    assert topo.get_interface_realizations(aid) == ()
    fid = topo.register_projected_interface(aid, axis='x', maximum_gap=GAP)
    rel = topo.get_interface_realization(fid)
    assert isinstance(rel, InterfaceRealization)
    assert rel.kind == 'realizes' and rel.feature_id == fid
    assert rel.association == topo.get_interface_association(aid)
    assert rel.patch == topo.get_feature_interface_patch(fid)
    assert rel.support == topo.get_feature_spatial_support(fid)
    assert topo.get_interface_realizations(aid) == (rel,)
    with pytest.raises(KeyError):
        capture().get_interface_realizations(aid)
    restored = _restore(topo)
    assert restored.get_interface_realizations(aid) == (rel,)
    cloned = restored.copy(deep=False)
    cloned.rename_feature(fid, 'triangle')
    assert cloned.get_interface_realization('triangle').association == rel.association
    assert cloned.get_interface_realizations(aid)[0].feature_id == 'triangle'
    with pytest.raises(KeyError):
        cloned.get_interface_realization(fid)
    with pytest.raises(ValueError, match='Remove'):
        cloned.remove_interface_association(aid)
    cloned.replace_feature(
        'triangle', Feature2D(feature_id='triangle', feature_type='interface')
    )
    assert cloned.get_interface_realizations(aid) == ()
    assert cloned.remove_interface_association(aid) == rel.association
    assert topo.get_interface_realizations(aid) == (rel,)

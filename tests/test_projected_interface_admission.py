"""Public projected interface admission and a bounded dry alternative record."""

from fractions import Fraction as F
from math import sqrt

import molsysmt as msm
import numpy as np
import pytest

import topomt as tpm
from devtools.benchlab.dry_relief_admission import study_admission
from devtools.benchlab.oblique_interface_patch import oblique_source, study_oblique
from devtools.benchlab.planar_interface_patch import INPUT, _capture
from devtools.benchlab.wet_route_and_lineage import _restore
from topomt import pyunitwizard as puw
from topomt.features import Feature2D

_A = 'chain_id == "A"'
_B = 'chain_id == "B"'


@pytest.fixture(scope='module')
def source():
    return msm.convert(str(INPUT), to_form='molsysmt.MolSys')


@pytest.fixture(scope='module')
def oblique():
    return oblique_source()


def test_oblique_patch_exact_measures_carriers_and_registry(oblique):
    topo = _capture(oblique, 1)
    aid = topo.declare_interface(_A, _B)
    gap = puw.quantity(0.5625, 'nm')
    patch = topo.evaluate_projected_interface(aid, normal=(1, 1, 0), maximum_gap=gap)
    assert patch.status == 'measured'
    assert patch.normal == (1, 1, 0) and patch.axis is None
    assert patch.gap_squared_nm2 == F(9, 32)
    assert patch.area_squared_nm4 == F(1, 32)
    assert patch.area_nm2 == pytest.approx(sqrt(2) / 8)
    assert patch.projected_area_squared_nm4 == patch.area_squared_nm4
    assert len(patch.carriers) == 6
    assert all(piece.area_squared_nm4 > 0 for piece in patch.carriers)
    independent = study_oblique()
    assert {p.tetrahedron_id: str(p.area_squared_nm4) for p in patch.carriers} == {
        row['tetrahedron_id']: row['area_squared_nm4']
        for row in independent['dry_sections']
    }
    assert sum(piece.area_nm2 for piece in patch.carriers) == pytest.approx(
        patch.area_nm2
    )
    assert {x + y for x, y, _ in patch.polygon_nm} == {F(1, 8)}
    fid = topo.register_projected_interface(aid, normal=(-2, -2, 0), maximum_gap=gap)
    assert topo.get_feature_interface_patch(fid) == patch
    assert (
        topo.register_projected_interface(aid, normal=(1, 1, 0), maximum_gap=gap) == fid
    )
    restored = _restore(topo)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        assert restored.get_feature_interface_patch(fid) == patch
        assert restored.get_feature_spatial_support(fid) == patch.support


@pytest.mark.parametrize(
    'frame,normal,limit,status,dimension,square',
    [
        (1, (1, 1, 0), F(1, 2), 'gap_excluded', 2, F(1, 32)),
        (2, (1, 1, 0), F(1, 2), 'zero_area', 1, F(0)),
        (3, (1, 1, 0), F(1, 2), 'zero_area', 0, F(0)),
        (5, (1, 1, 0), F(1, 2), 'empty', None, F(0)),
        (1, (1, -1, 0), F(1, 2), 'unsupported_geometry', None, None),
    ],
)
def test_oblique_negative_assessments(
    oblique, frame, normal, limit, status, dimension, square
):
    topo = _capture(oblique, frame)
    aid = topo.declare_interface(_A, _B)
    params = dict(normal=normal, maximum_gap=puw.quantity(float(limit), 'nm'))
    result = topo.evaluate_projected_interface(aid, **params)
    assert result.status == status and result.projection_dimension == dimension
    assert result.projected_area_squared_nm4 == square
    assert result.area_squared_nm4 == (F(0) if status == 'zero_area' else None)
    if dimension != 2:
        assert result.get_footprint_topology() is None
        assert result.get_footprint_boundaries() is None
    with pytest.raises(ValueError, match=status):
        topo.register_projected_interface(aid, **params)
    assert len(topo) == 0
    assert topo.get_interface_association(aid)


def test_axis_and_equal_normal_reuse_the_cartesian_patch(source):
    topo = _capture(source, 0)
    aid = topo.declare_interface(_A, _B)
    gap = puw.quantity(0.25, 'nm')
    fid = topo.register_projected_interface(aid, axis='x', maximum_gap=gap)
    assert (
        topo.register_projected_interface(aid, normal=(-3, 0, 0), maximum_gap=gap)
        == fid
    )
    report = topo.get_feature_interface_patch(fid)
    assert report.gap_squared_nm2 == F(1, 16)
    assert report.area_squared_nm4 == F(1, 16)
    for args in ({}, {'axis': 'x', 'normal': (1, 0, 0)}, {'normal': (0, 0, 0)}):
        with pytest.raises(ValueError, match='normal'):
            topo.evaluate_projected_interface(aid, maximum_gap=gap, **args)
    legacy = type(report).__new__(type(report))
    legacy.__setstate__(report.__getstate__()[:-6])
    assert legacy == report
    assert legacy.normal == (1, 0, 0)
    assert legacy.gap_squared_nm2 == report.gap_squared_nm2


def test_oblique_gap_on_exact_inclusive_limit(source):
    rotated = msm.copy(source)
    coords = puw.get_value(rotated.structures.coordinates, to_unit='nm')
    x, y, z = np.moveaxis(coords, -1, 0)
    rotated.structures.coordinates = puw.quantity(
        np.stack((0.75 * x - y, x + 0.75 * y, z), axis=-1), 'nm'
    )
    topo = _capture(rotated, 1)
    aid = topo.declare_interface(_A, _B)
    threshold = 15 / 32
    result = topo.evaluate_projected_interface(
        aid, normal=(3, 4, 0), maximum_gap=puw.quantity(threshold, 'nm')
    )
    before = topo.evaluate_projected_interface(
        aid,
        normal=(3, 4, 0),
        maximum_gap=puw.quantity(np.nextafter(threshold, 0), 'nm'),
    )
    assert result.status == 'measured' and result.gap_nm == F(15, 32)
    assert result.area_nm2 == F(5, 32)
    assert before.status == 'gap_excluded'


def test_positive_area_admits_a_projected_interface_and_no_cavity(source):
    topo = _capture(source, 1)
    association = topo.declare_interface(_A, _B)
    assert topo.declare_interface(_B, _A) == association
    record = topo.get_interface_association(association)
    assert tuple(p.atom_indices for p in record.participants) == (
        (0, 1, 2, 3),
        (5, 6, 7, 8),
    )
    assert len(topo) == 0
    gap = puw.quantity(3.75, 'angstroms')
    patch = topo.evaluate_projected_interface(association, axis='x', maximum_gap=gap)
    assert patch.area_nm2 == F(1, 8)
    assert len(patch.carriers) > 1
    assert sum(c.area_nm2 for c in patch.carriers) == patch.area_nm2
    fid = topo.register_projected_interface(association, axis='x', maximum_gap=gap)
    assert (
        topo.register_projected_interface(association, axis='x', maximum_gap=gap) == fid
    )
    assert topo[fid].feature_type == 'interface'
    assert topo.get_feature_interface_patch(fid) == patch
    assert topo.get_feature_spatial_support(fid).kind == 'projected_interface_patch'
    assert topo.get_feature_spatial_support(fid).dimension == 2
    assert topo[fid].solvent_accessible_volume is None
    assert topo[fid].molecular_surface_area is None

    saved = _restore(topo)
    saved.rename_feature(fid, 'patch')
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        assert saved.get_feature_interface_patch('patch') == patch
    for registry in (saved, topo.copy(deep=False), topo.copy()):
        (key,) = tuple(registry)
        with pytest.raises(ValueError, match='Remove'):
            registry.remove_interface_association(association)
        registry.remove_feature(key)
        assert registry.remove_interface_association(association) == record
    assert topo.get_feature_interface_patch(fid) == patch


@pytest.mark.parametrize(
    'frame,status,area',
    [(2, 'zero_area', F(0)), (4, 'gap_excluded', None), (5, 'empty', None)],
)
def test_declaration_survives_negative_assessment_without_registered_geometry(
    source, frame, status, area
):
    topo = _capture(source, frame)
    association = topo.declare_interface(_A, _B)
    gap = puw.quantity(3.75, 'angstroms')
    patch = topo.evaluate_projected_interface(association, axis='x', maximum_gap=gap)
    assert patch.status == status and patch.area_nm2 == area and patch.support is None
    with pytest.raises(ValueError, match=status):
        topo.register_projected_interface(association, axis='x', maximum_gap=gap)
    assert len(topo) == 0
    assert topo.get_interface_association(association).origin == 'declared'


def test_association_rejects_overlap_and_an_independent_capture(source):
    topo, other = _capture(source, 0), _capture(source, 0)
    with pytest.raises(ValueError, match='disjoint'):
        topo.declare_interface(_A, 'all')
    a, b = (item.declare_interface(_A, _B) for item in (topo, other))
    assert a != b
    with pytest.raises(KeyError):
        other.get_interface_association(a)


@pytest.mark.parametrize('axis,order', [('y', (1, 0, 2)), ('z', (1, 2, 0))])
def test_projected_area_and_support_on_permuted_cartesian_axes(source, axis, order):
    rotated = msm.copy(source)
    coords = puw.get_value(rotated.structures.coordinates, to_unit='nm')
    rotated.structures.coordinates = puw.quantity(coords[..., list(order)], 'nm')
    topo = _capture(rotated, 1)
    aid = topo.declare_interface(_A, _B)
    patch = topo.evaluate_projected_interface(
        aid, axis=axis, maximum_gap=puw.quantity(3.75, 'angstroms')
    )
    assert patch.area_nm2 == F(1, 8)
    assert len({p['xyz'.index(axis)] for p in patch.polygon_nm}) == 1


def test_replacement_discards_the_certified_patch_and_keeps_declaration(source):
    topo = _capture(source, 0)
    aid = topo.declare_interface(_A, _B)
    gap = puw.quantity(3.75, 'angstroms')
    fid = topo.register_projected_interface(aid, axis='x', maximum_gap=gap)
    detached = topo[fid].copy()
    topo.replace_feature(fid, Feature2D(feature_id=fid, feature_type='interface'))
    assert topo.get_feature_spatial_support(fid).reason == 'not_captured'
    with pytest.raises(KeyError):
        topo.get_feature_interface_patch(fid)
    with pytest.raises(ValueError, match='Register'):
        topo.copy().add_feature(detached)
    assert topo.remove_interface_association(aid).origin == 'declared'


def test_optional_attribution_survives_saved_interface_read(source):
    ackredit = pytest.importorskip('ackredit')
    topo = _capture(source, 0)
    aid = topo.declare_interface(_A, _B)
    with ackredit.session('projected-interface'):
        fid = topo.register_projected_interface(
            aid, axis='x', maximum_gap=puw.quantity(3.75, 'angstroms')
        )
    attribution = tpm.get_attribution(_restore(topo).get_feature_interface_patch(fid))
    assert {r['context']['method'] for r in attribution['references']} == {
        'component_analysis'
    }


def test_unsupported_plane_keeps_declaration_and_reports_no_area(source):
    topo = _capture(source, 0)
    aid = topo.declare_interface(_A, _B)
    gap = puw.quantity(3.75, 'angstroms')
    report = topo.evaluate_projected_interface(aid, axis='y', maximum_gap=gap)
    assert report.status == 'unsupported_geometry'
    assert report.area_nm2 is None and report.support is None
    assert topo.get_interface_association(aid).origin == 'declared'
    with pytest.raises(ValueError, match='quantity'):
        topo.evaluate_projected_interface(aid, axis='x', maximum_gap=3.75)


def test_pickle_without_interface_registry_can_register_on_its_retained_input(source):
    topo = _capture(source, 0)
    del topo._interface_associations, topo._interface_patches
    restored = _restore(topo)
    aid = restored.declare_interface(_A, _B)
    with pytest.raises(ValueError, match='Register'):
        restored.add_new_feature('interface')
    fid = restored.register_projected_interface(
        aid, axis='x', maximum_gap=puw.quantity(3.75, 'angstroms')
    )
    assert restored.get_feature_interface_patch(fid).area_nm2 == F(1, 4)


def test_projected_area_survives_an_unavailable_optional_recorder(source, monkeypatch):
    from topomt import _ackredit

    topo = _capture(source, 0)
    aid = topo.declare_interface(_A, _B)
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    assessment = topo.evaluate_projected_interface(
        aid, axis='x', maximum_gap=puw.quantity(3.75, 'angstroms')
    )
    assert assessment.area_nm2 == F(1, 4)
    assert tpm.get_attribution(assessment)['status'] == 'unavailable'


def test_dry_admission_keeps_the_group_and_its_unresolved_individual_hypotheses():
    check = study_admission()
    assert check['group_volume_nm3'] == '5/6'
    assert check['individual_status'] == 'unresolved'
    assert check['overlap_nm3'] == '1/54'
    assert check['unassigned_nm3'] == '14/27'
    assert check['foreign_capture_rejected'] and check['saved_evidence_preserved']

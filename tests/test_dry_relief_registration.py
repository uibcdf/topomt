"""Certified dry relief readback and independence of its tentative split."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.local_dry_relief import study_local_relief
from devtools.benchlab.multisite_dry_relief import _model
from devtools.benchlab.oblique_interface_patch import study_oblique
from devtools.benchlab.wet_route_and_lineage import _restore
from topomt import pyunitwizard as puw
from topomt.features import Feature2D

_TIPS = (14, 15)
_HYPOTHESES = ((14,), (15,))


def test_register_whole_relief_and_retain_unresolved_tip_attribution():
    topo = _capture(_model('pair'))
    measured = topo.evaluate_dry_relief(_TIPS, axis='z', hypotheses=_HYPOTHESES)
    assert measured.status == 'measured' and measured.volume_nm3 == F(5, 6)
    assert sum(p.volume_nm3 for p in measured.carriers) == measured.volume_nm3
    assert measured.partition.status == 'unresolved'
    assert measured.partition.overlap_nm3 == F(1, 54)
    assert measured.partition.unassigned_nm3 == F(14, 27)
    assert len(topo) == 0
    fid = topo.register_dry_relief(_TIPS, axis='z', hypotheses=_HYPOTHESES)
    assert (
        topo.register_dry_relief((15, 14), axis='z', hypotheses=((15,), (14,))) == fid
    )
    assert topo[fid].feature_type == 'protrusion'
    assert tuple(topo) == (fid,)
    assert topo[fid].shape_type == 'convexity'
    assert topo.get_feature_dry_relief(fid) == measured
    support = topo.get_feature_spatial_support(fid)
    assert support.kind == 'dry_relief_volume' and support.dimension == 3
    with pytest.raises(ValueError, match='hypotheses'):
        topo.register_dry_relief(_TIPS, axis='z')

    saved = _restore(topo)
    saved.rename_feature(fid, 'crest')
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        assert saved.get_feature_dry_relief('crest') == measured
    saved.replace_feature(
        'crest', Feature2D(feature_id='crest', feature_type='protrusion')
    )
    with pytest.raises(KeyError):
        saved.get_feature_dry_relief('crest')
    assert saved.get_feature_spatial_support('crest').reason == 'not_captured'
    clone = topo.copy(deep=False)
    clone.remove_feature(fid)
    assert topo.get_feature_dry_relief(fid) == measured


def test_coplanar_site_preserves_the_extent_and_source_order():
    model = _model('plateau')
    reports = [
        _capture(case).evaluate_dry_relief(
            (14, 15, 16), axis='z', hypotheses=((14,), (16,))
        )
        for case in (model, replace(model, atoms=model.atoms[::-1]))
    ]
    first, reversed_report = reports
    assert first.reference_planes == reversed_report.reference_planes
    assert first.volume_nm3 == reversed_report.volume_nm3 == F(5, 6)
    assert first.partition == reversed_report.partition
    assert first.partition.overlap_nm3 == 0
    assert first.partition.unassigned_nm3 == F(2, 3)
    assert first.partition.status == 'unresolved'
    assert first.context.source_id != reversed_report.context.source_id


def test_registration_after_legacy_restore_checks_input_and_records_methods():
    ackredit = pytest.importorskip('ackredit')
    topo = _capture(_model('pair'))
    del topo._dry_reliefs
    topo = _restore(topo)
    with pytest.raises(ValueError, match='outside the selected'):
        topo.evaluate_dry_relief([15, 99], axis='z')
    with pytest.raises(ValueError, match='integer'):
        topo.evaluate_dry_relief([True, 15], axis='z')
    with pytest.raises(ValueError, match='distinct'):
        topo.evaluate_dry_relief([15, 15], axis='z')
    with pytest.raises(ValueError, match='Register'):
        topo.add_new_feature('protrusion')
    assert len(topo) == 0
    with ackredit.session('dry-relief'):
        fid = topo.register_dry_relief(_TIPS, axis='z')
    saved = _restore(topo).get_feature_dry_relief(fid)
    assert {
        r['context']['method'] for r in tpm.get_attribution(saved)['references']
    } == {
        'component_analysis',
        'qhull',
        'scipy',
    }


def test_flat_group_and_wrong_projection_leave_the_registry_empty():
    topo = _capture(_model('unraised'))
    report = topo.evaluate_dry_relief((14, 15, 16), axis='z')
    assert report.status == 'no_relief' and report.support is None
    raised = _capture(_model('pair'))
    with pytest.raises(ValueError, match='unsupported_geometry'):
        raised.register_dry_relief(_TIPS, axis='x')
    assert len(topo) == len(raised) == 0


def test_oblique_patch_area_and_frame_are_certified_in_the_dry_mesh():
    result = study_oblique()
    assert result['normal'] == [1, 1, 0]
    assert result['area_squared_nm4'] == '1/32'
    assert result['carrier_count'] > 1
    assert result['saved_readback']
    assert result['foreign_frame_rejected']


def test_local_dry_cap_with_wet_neighbors_and_negative_control():
    evidence = study_local_relief()
    dry, wet = evidence['dry_cap'], evidence['wet_cap']
    assert dry['volume_nm3'] == '2/3'
    assert dry['feature_type'] == 'protrusion'
    assert dry['carrier_count'] == dry['shore_count'] == 6
    assert dry['existing_features_preserved'] and dry['saved_readback']
    assert wet['status'] == 'wet_carrier' and wet['registration_rejected']
    assert wet['existing_features_preserved']

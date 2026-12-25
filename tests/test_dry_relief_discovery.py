"""Directional candidate discovery conserves bounded dry-relief evidence."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.directional_dry_relief import (
    separated_roof,
    study_directional_relief,
    study_directional_sensitivity,
)
from devtools.benchlab.local_dry_relief import _fixture as wet_neighbor_fixture
from devtools.benchlab.multisite_dry_relief import _model
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.model import Box, Model
from topomt import pyunitwizard as puw


def test_directional_controls_distinguish_remeshing_from_boundary_motion():
    cases = study_directional_sensitivity()['cases']
    assert cases['side_view']['status'] == 'no_candidates'
    assert cases['side_view']['mesh_key'] == cases['original']['mesh_key']
    assert (
        cases['original']['section_bounds_xy_nm']
        == cases['resampled']['section_bounds_xy_nm']
    )
    assert cases['original']['mesh_key'] != cases['resampled']['mesh_key']
    assert cases['original']['candidates'][0]['atom_indices'] == [12]
    assert cases['resampled']['candidates'][0]['atom_indices'] == [12, 13]
    assert (
        cases['original']['candidates'][0]['volume_nm3']
        == cases['laterally_shifted']['candidates'][0]['volume_nm3']
    )
    assert (
        cases['original']['section_bounds_xy_nm']
        != cases['laterally_shifted']['section_bounds_xy_nm']
    )
    assert cases['raised']['candidates'][0]['volume_nm3'] == '3/4'


def test_connected_tips_preserve_the_unresolved_split_without_registering():
    topo = _capture(_model('pair'))
    report = topo.discover_dry_reliefs(axis='z')
    assert report.status == 'assessed' and not topo.features
    (cap,) = report.candidates
    assert cap.context == report.context
    assert cap.atom_indices == (14, 15) and cap.volume_nm3 == F(5, 6)
    assert cap.partition.hypotheses == ((14,), (15,))
    assert cap.partition.overlap_nm3 == F(1, 54)
    assert cap.partition.unassigned_nm3 == F(14, 27)
    assert cap.partition.status == 'unresolved'
    fid = topo.register_dry_relief(
        cap.atom_indices, axis='z', hypotheses=cap.partition.hypotheses
    )
    assert topo.get_feature_dry_relief(fid) == cap


def test_coplanar_site_and_source_ids_survive_discovery_and_restore():
    model = _model('plateau')
    topo = _capture(replace(model, atoms=model.atoms[::-1]))
    report = topo.discover_dry_reliefs(axis='z')
    (cap,) = report.candidates
    assert cap.atom_indices == (14, 15, 16) and cap.volume_nm3 == F(5, 6)
    assert cap.partition.hypotheses == ((14,), (16,))
    assert cap.partition.overlap_nm3 == 0
    assert cap.partition.unassigned_nm3 == F(2, 3)
    restored = _restore(topo)
    with puw.context(standard_units=['pm', 'fs', 'radians']):
        assert restored.discover_dry_reliefs(axis='z') == report


def test_flat_control_has_no_candidates_and_wet_candidate_stays_unavailable():
    flat = _capture(_model('unraised'))
    report = flat.discover_dry_reliefs(axis='z')
    assert report.status == 'no_candidates' and report.candidates == ()
    covered = _capture(wet_neighbor_fixture(F(45, 32)))
    (dry,) = covered.discover_dry_reliefs(axis='z').candidates
    assert covered.dfnd.dfn.region_graph['components']
    assert dry.atom_indices == (12,) and dry.volume_nm3 == F(2, 3)
    topo = _capture(wet_neighbor_fixture(F(1)))
    before = tuple(topo)
    (wet,) = topo.discover_dry_reliefs(axis='z').candidates
    assert wet.atom_indices == (12,) and wet.status == 'wet_carrier'
    assert wet.support is None and tuple(topo) == before
    with pytest.raises(ValueError, match='wet_carrier'):
        topo.register_dry_relief(wet.atom_indices, axis='z')


def test_discovery_attributes_the_completed_method():
    ackredit = pytest.importorskip('ackredit')
    topo = _capture(_model('pair'))
    with ackredit.session('dry-relief-discovery'):
        report = topo.discover_dry_reliefs(axis='z')
    assert {
        r['context']['method'] for r in tpm.get_attribution(report)['references']
    } == {
        'component_analysis',
        'qhull',
        'scipy',
    }


def test_separated_roof_recovers_two_candidates_without_split_or_overlap():
    summary = study_directional_relief()['separated']
    assert [c['volume_nm3'] for c in summary['candidates']] == ['1/6', '1/6']
    assert all(c['split'] is None for c in summary['candidates'])
    assert summary['overlaps'] == []
    topo = _capture(separated_roof())
    assert topo.evaluate_dry_relief((10, 11), axis='z').status == 'disconnected'


def test_candidate_discovery_abstains_when_removing_the_apex_flattens_the_reference():
    model = Model.from_spheres(
        [(-1, -1, 0), (-1, 1, 0), (1, -1, 0), (1, 1, 0), (0, 0, F(1, 2))],
        [4] * 5,
        F(1, 8),
        domain=Box((-1, -1, 0), (1, 1, 1)),
    )
    report = _capture(model).discover_dry_reliefs(axis='z')
    assert report.status == 'unsupported_geometry'
    assert report.candidates == ()


def test_overlapping_qualified_subsets_preserve_the_exact_candidate_intersection():
    from devtools.benchlab.local_atom_roles import _atlas
    from topomt.dfnd.core.section_partition import _hull
    from topomt.dfnd.dry_relief import _overlaps

    model = _model('pair')
    topo = _capture(model)
    subsets = [topo.evaluate_dry_relief((i,), axis='z') for i in (14, 15)]
    atlas = _atlas(model)
    shell = _hull(topo.dfnd.network, atlas)[1]
    (overlap,) = _overlaps(subsets, shell, atlas)
    assert overlap.atom_groups == ((14,), (15,))
    assert overlap.volume_nm3 == F(1, 54)

"""Exact intersections between qualified dry extents on aligned captures."""

from dataclasses import replace
from fractions import Fraction as F

import pytest

import topomt as tpm
from devtools.benchlab.bounded_feature_ownership import _capture
from devtools.benchlab.directional_dry_relief import study_extent_comparison
from devtools.benchlab.dry_relief_control import _model
from devtools.benchlab.wet_route_and_lineage import _restore
from devtools.reference_validator.model import Atom


def test_resampled_and_shifted_extents_are_measured_in_common_coordinates():
    base = _model(True)
    tip = base.atoms[-1]
    resampled = replace(
        base, atoms=(*base.atoms, Atom(13, (F(1, 2), 0, F(5, 4)), tip.radius))
    )
    shifted = replace(
        base, atoms=(*base.atoms[:-1], replace(tip, center=(F(1, 16), 0, F(3, 2))))
    )

    def cap(model):
        return _capture(model).discover_dry_reliefs(axis='z').candidates[0]

    original, remeshed, moved = [cap(model) for model in (base, resampled, shifted)]
    shared = original.compare_extent(remeshed)
    assert (
        shared.first_support.context.geometry_key
        != shared.second_support.context.geometry_key
    )
    assert shared.intersection_nm3 == F(2, 3)
    assert shared.symmetric_difference_nm3 == 0
    change = original.compare_extent(moved)
    assert change.intersection_nm3 == F(2144, 3267)
    assert change.symmetric_difference_nm3 == F(68, 3267)
    assert change.first_only_nm3 == change.second_only_nm3 == F(34, 3267)
    assert moved.compare_extent(original).intersection_nm3 == change.intersection_nm3
    assert _restore(original).compare_extent(_restore(moved)) == change


def test_comparison_requires_two_qualified_volumes():
    measured = _capture(_model(True)).discover_dry_reliefs(axis='z').candidates[0]
    rejected = _capture(_model(True)).evaluate_dry_relief((12,), axis='x')
    with pytest.raises(ValueError, match='qualified'):
        measured.compare_extent(rejected)


def test_two_supported_directions_find_the_same_tilted_cap():
    study = study_extent_comparison()
    same = study['two_directions']
    assert same['directions'] == ['x', 'z']
    assert same['source_atom_indices'] == [12]
    assert same['intersection_nm3'] == '4/3' and same['symmetric_difference_nm3'] == '0'
    assert study['cross_mesh_comparisons']['raised']['second_only_nm3'] == '1/12'


def test_extent_comparison_reports_the_completed_component_analysis():
    ackredit = pytest.importorskip('ackredit')
    (cap,) = _capture(_model(True)).discover_dry_reliefs(axis='z').candidates
    with ackredit.session('dry-relief-comparison'):
        comparison = cap.compare_extent(cap)
    assert {
        r['context']['method'] for r in tpm.get_attribution(comparison)['references']
    } == {'component_analysis'}

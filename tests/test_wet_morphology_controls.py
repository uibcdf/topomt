"""Guard the synthetic evidence for transferring wet morphology."""

import gzip
import json
from fractions import Fraction as F

from devtools.benchlab.catalog_topology import STUDIES
from devtools.benchlab.wet_morphology_controls import (
    development_shape,
    rectangle_distance_squared,
)
from devtools.reference_validator.model import point


def test_orthogonal_rectangle_distance_uses_its_interior():
    a, b, c = (point(p) for p in ((0, 0, 0), (2, 0, 0), (0, 0, 2)))
    assert rectangle_distance_squared(point((1, 0, 1)), a, b, c) == 0
    assert rectangle_distance_squared(point((3, 2, 1)), a, b, c) == 5


def test_trial_shape_requires_supported_separation_on_both_sides_of_unity():
    assert development_shape((F(1), F(2)), (F(3), F(4)), True) == 'groove_candidate'
    assert development_shape((F(5), F(6)), (F(3), F(4)), True) == 'cleft_candidate'
    assert development_shape((F(3), F(5)), (F(4), F(6)), True) == 'unresolved'
    assert development_shape((F(5), F(6)), (F(3), F(4)), False) == 'unresolved'


def _read(name):
    with gzip.open(STUDIES / 'wet_morphology_controls' / name, 'rt') as stream:
        return json.load(stream)


def test_held_out_shape_results_and_mixed_support():
    observations = _read('controls_v1.json.gz')
    records = observations['models']
    for name, expected in (
        ('wide', {'groove_candidate'}),
        ('narrow', {'cleft_candidate'}),
        ('compact', {'unresolved'}),
        ('transition', {'unresolved'}),
        ('stepped_floor', {'groove_candidate', 'cleft_candidate'}),
    ):
        assert len({row['result_key'] for row in records[name]}) == 2
        for record in records[name]:
            assert {strip['trial_shape'] for strip in record['strips']} == expected
            assert record['strict_feature_types'] == ['mouth', 'pocket']
            assert all(F(s['volume_nm3']) > 0 for s in record['strips'])
    assert all(row['same_parent'] for row in records['stepped_floor'])
    spans = observations['controlled_paired_lengths_nm']
    assert F(spans['aligned'][0]) > 1
    assert spans['staggered'] == ['0', '0']


def test_the_deep_course_retains_geometry_through_a_continuous_depth_band():
    route = _read('route_and_lineage_v1.json.gz')['deep_route']
    assert F(route['depth_nm']) == 10 * F(route['probe_nm'])
    assert F(route['ribbon_margin_nm2']) > 0
    assert route['inner_route_status'] == 'measured'
    assert min(F(lo) for lo, _ in route['coverage_at_one_radius']) > F(97, 100)


def test_trapping_and_public_identities_are_scoped_to_each_capture():
    view = _read('route_and_lineage_v1.json.gz')
    assert view['wells']['uniform']['middle']['enclosed_fraction'][1] == '0'
    assert F(view['wells']['collar']['middle']['enclosed_fraction'][0]) > F(18, 100)
    assert view['wells']['collar']['later']['enclosed_components'] == 2
    assert view['public_readback']['snapshot_preserves_support']
    assert view['public_readback']['snapshot_preserves_route']
    assert view['public_readback']['result_key']
    assert view['registered_child_readback']['part_of_preserved']
    relations = view['registered_child_readback']['relations']
    assert len({relation['support_key'] for relation in relations}) == 2

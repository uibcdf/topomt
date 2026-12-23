"""Guard the comparison of certified shape footprints over observed settings."""

import gzip
import json
from fractions import Fraction as F
from itertools import product

from devtools.benchlab.catalog_topology import STUDIES
from devtools.benchlab.wet_shape_stability import _sealed_corners, stable_footprint


def test_a_clipped_cube_can_still_enclose_its_center():
    corners = tuple(product((0, 1), repeat=3))
    assert _sealed_corners(corners)
    assert _sealed_corners(corners[1:])
    assert not _sealed_corners(corners[:4])


def test_a_common_core_excludes_possible_competing_shapes():
    observations = [
        {
            'groove_candidate': ([(F(1, 10), F(3, 5))], [(F(0), F(7, 10))]),
            'cleft_candidate': ([], [(F(11, 20), F(9, 10))]),
        },
        {
            'groove_candidate': ([(F(3, 10), F(3, 4))], [(F(1, 4), F(4, 5))]),
            'cleft_candidate': ([], [(F(0), F(2, 5))]),
        },
    ]
    core, observed = stable_footprint(observations, 'groove_candidate')
    assert core == [(F(2, 5), F(11, 20))]
    assert observed == [(F(0), F(4, 5))]
    assert stable_footprint([*observations, {}], 'groove_candidate') == ([], observed)


def test_stability_receipt_covers_fixed_depth_and_fixed_radius_comparisons():
    path = STUDIES / 'wet_morphology_controls' / 'shape_stability_v1.json.gz'
    with gzip.open(path, 'rt') as handle:
        records = json.load(handle)
    by_case = {row['case']: row for row in records['cases']}
    assert len(by_case) == 7
    for row in by_case.values():
        assert set(row['comparisons']) == {'radii', 'depths', 'all'}
        assert len({s['result_key'] for s in row['settings'].values()}) == 3
        assert len(row['settings']) == 5
        for comparison in row['comparisons'].values():
            for shape in comparison['shapes'].values():
                assert (
                    F(0)
                    <= F(shape['common_fraction'])
                    <= F(shape['observed_upper_fraction'])
                    <= F(1)
                )
    step = by_case['stepped_floor']
    assert all(len(row['runs']) == 2 for row in step['settings'].values())
    groove = 'groove_candidate'
    assert F(step['comparisons']['radii']['shapes'][groove]['common_fraction']) > F(
        2, 5
    )
    assert step['comparisons']['depths']['shapes'][groove]['common_fraction'] == '0'
    for name, expected in (('shallow', 411), ('deep', 255)):
        proof = by_case[name]['settings']['r13']['interstitial_voids']
        assert proof['certified'] == len(proof['centers']) == expected
        assert proof['clipped_cubes'] == 15


def test_the_certified_transfers_keep_the_original_public_owner():
    path = STUDIES / 'wet_morphology_controls' / 'shape_section_transfer_v1.json.gz'
    with gzip.open(path, 'rt') as handle:
        cases = {row['case']: row for row in json.load(handle)['cases']}
    assert set(cases) == {'stepped_floor', 'shallow', 'deep'}
    for row in cases.values():
        assert all(
            edge['contained'] and F(edge['squared_margin_nm2']) > 0
            for edge in row['edges']
        )
        assert row['public_route']['status'] == 'measured'

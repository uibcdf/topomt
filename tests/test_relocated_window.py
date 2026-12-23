"""Guards for the prospective diameter-scale chamber-window experiment."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

from devtools.benchlab.elbow_evaluation import changed_balls_clear_box
from devtools.benchlab.relocated_window import (
    PROTOCOL,
    PROTOCOL_PATH,
    diameter_evidence,
    geometry,
)


def test_diameter_contrast_requires_a_local_minimum_and_positive_volume():
    shoulders = [((4, 5), (4, 6)), ((6, 7), (6, 7))]
    assert diameter_evidence((2, 3), shoulders, (8, 10), (6, 7)) == 'supported'
    assert diameter_evidence((2, 3), shoulders, (6, 8), (6, 7)) == 'unresolved'
    assert diameter_evidence((2, 3), shoulders, (5, 6), (6, 7)) == 'excluded'
    assert (
        diameter_evidence((2, 3), [*shoulders, ((1, 2), (4, 6))], (8, 10), (6, 7))
        == 'excluded'
    )


def test_distal_edit_keeps_the_moved_reference_box_clear():
    models, paths, box, windows = geometry()
    before, after = models['moved_window'], models['moved_window_tight_neck']
    assert paths['turned'][1] == (F(1), F(0), F(0))
    assert windows['east'] == (F(1, 2), F(0), F(0))
    assert box.upper[0] == F(1, 2)
    assert changed_balls_clear_box(before, after, box)['certified']
    changed = [(a, b) for a, b in zip(before.atoms, after.atoms, strict=True) if a != b]
    assert len(changed) == 4
    assert all(
        a.center == b.center
        and a.center[0] == F(3, 4)
        and a.radius == F(1, 8)
        and b.radius == F(19, 128)
        for a, b in changed
    )


def test_frozen_rule_excludes_distal_neck_and_keeps_the_two_proximal_choices():
    payload = (
        PROTOCOL_PATH.parent / 'relocated_window_predictions_v1.json.gz'
    ).read_bytes()
    assert sha256(payload).hexdigest() == (
        '3ae633ab25fa1a6d962b09d8cedd2b6a3cb6f6ef154ff560529353d2ba678b57'
    )
    data = json.loads(gzip.decompress(payload))
    assert data['protocol_sha256'] == PROTOCOL
    models, *_ = geometry()
    for name, source in models.items():
        case = data['cases'][name]
        assert case['source_sha256'] == source.digest
        assert case['possible_nm'] == ['1/4', '1/2']
        assert case['selected_nm'] is None
        rows = {row['position_nm']: row for row in case['stations']}
        assert rows['3/4']['status'] == 'excluded'
        assert F(rows['3/4']['inward_minus_outward_nm3'][1]) < 0
        assert F(rows['1/4']['inward_minus_outward_nm3'][0]) > F(
            rows['1/2']['inward_minus_outward_nm3'][1]
        )
    assert data['cases']['moved_window_tight_neck']['minimum_area_nm'] == ['3/4']
    assert data['cases']['uniform_tube']['selected_nm'] is None


def test_checked_cuts_preserve_mouths_but_change_the_chamber_extent():
    payload = (PROTOCOL_PATH.parent / 'relocated_window_checks_v1.json.gz').read_bytes()
    assert sha256(payload).hexdigest() == (
        'd600b3451bf8d10dfc3aa7f67f222fc9a500f9dc835c0936beb2e8d209d43687'
    )
    data = json.loads(gzip.decompress(payload))
    predictions = (
        PROTOCOL_PATH.parent / 'relocated_window_predictions_v1.json.gz'
    ).read_bytes()
    assert data['prediction_sha256'] == sha256(predictions).hexdigest()
    assert data['backends'] == ['python', 'rust']
    assert data['same_reference_box']['certified']
    assert data['negative_abstains']
    assert not data['meets_panel_criterion']
    for case in data['cases'].values():
        former, moved, distal = case['candidates']
        assert [row['east_plane_nm'] for row in (former, moved, distal)] == [
            '1/4',
            '1/2',
            '3/4',
        ]
        assert case['envelope']['status'] == 'ambiguous_boundary'
        assert case['matches_reference'] is None
        for row in (former, moved, distal):
            assert row['checked_topology']['surviving_components'] == 5
            assert sorted(part[0] for part in row['part_openings'] if part) == [
                1,
                2,
                3,
                4,
            ]
        assert F(former['missed_nm3'][0]) > F(6, 1000)
        assert moved['missed_nm3'] == moved['excess_nm3'] == ['0', '0']
        assert F(distal['excess_nm3'][0]) > F(1, 1000)

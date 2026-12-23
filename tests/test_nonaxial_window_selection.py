"""Check the window selector's conservative interval decisions."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

from devtools.benchlab.nonaxial_window_selection import (
    PROTOCOL,
    PROTOCOL_PATH,
    evidence,
    held_out_model,
    select,
)


def test_window_evidence_requires_a_local_minimum_and_inward_volume():
    assert evidence((2, 3), (4, 5), (4, 6), (8, 10), (6, 7)) == 'supported'
    assert evidence((2, 3), (3, 5), (4, 6), (8, 10), (6, 7)) == 'unresolved'
    assert evidence((2, 3), (1, 2), (4, 6), (8, 10), (6, 7)) == 'excluded'
    assert evidence((2, 3), (4, 5), (4, 6), (6, 7), (7, 8)) == 'excluded'


def test_unique_window_requires_evidence_at_both_lengths():
    rows = {
        F(1, 4): ['supported', 'supported'],
        F(1, 2): ['excluded', 'unresolved'],
    }
    assert select(rows) == dict(
        status='selected', possible_nm=['1/4'], selected_nm='1/4'
    )
    assert select({F(1, 4): ['supported', 'unresolved']}) == dict(
        status='unresolved', possible_nm=['1/4'], selected_nm=None
    )
    assert select(rows | {F(1, 2): ['supported', 'unresolved']}) == dict(
        status='ambiguous', possible_nm=['1/4', '1/2'], selected_nm=None
    )
    assert select({F(1, 4): ['excluded', 'supported']}) == dict(
        status='no_supported_boundary', possible_nm=[], selected_nm=None
    )


def test_frozen_competing_neck_keeps_both_extents_and_their_original_mouths():
    folder = PROTOCOL_PATH.parent
    assert sha256(PROTOCOL_PATH.read_bytes()).hexdigest() == PROTOCOL
    prediction = (
        folder / 'nonaxial_window_selection_predictions_v1.json.gz'
    ).read_bytes()
    check = (folder / 'nonaxial_window_selection_checks_v1.json.gz').read_bytes()
    assert sha256(check).hexdigest() == (
        '37c2d809579071af34db96631fb41ae8a976bb902e15a4a27b2c9d050121a0a9'
    )
    verified = json.loads(gzip.decompress(check))
    assert sha256(prediction).hexdigest() == verified['prediction_sha256']
    measurements = json.loads(gzip.decompress(prediction))['cases']
    held_out = measurements['distal_neck']
    assert held_out['source_sha256'] == held_out_model()[1].digest
    assert held_out['minimum_area_nm'] == ['1/2']
    assert held_out['possible_nm'] == ['1/4', '1/2']
    assert held_out['status'] == 'ambiguous'
    assert held_out['selected_nm'] is None
    reference, competitor = verified['candidates']
    original_mouths = set(verified['original_mouths'].values())
    assert verified['backends'] == ['python', 'rust']
    assert verified['same_reference_box']['certified']
    assert all(verified['paths_free'].values()) and not verified['chord_free']
    for record in (reference, competitor):
        assert record['checked_topology']['surviving_components'] == 5
        assert record['checked_topology']['blocked'] == 4
        assert {i for ids in record['part_openings'] for i in ids} == original_mouths
        assert sorted(map(len, record['part_openings'])) == [0, 1, 1, 1, 1]
    assert reference['east_plane_nm'] == '1/4'
    assert competitor['east_plane_nm'] == '1/2'
    assert F(competitor['excess_nm3'][0]) > F(12, 10_000)
    assert verified['envelope']['status'] == 'ambiguous_boundary'
    assert verified['negative_abstains']


def test_short_sleeves_alias_and_diameter_diagnostic_separates_the_held_out_pair():
    folder = PROTOCOL_PATH.parent
    record = json.loads(
        gzip.decompress(
            (folder / 'nonaxial_window_selection_predictions_v1.json.gz').read_bytes()
        )
    )
    near, tube = (record['cases'][name] for name in ('near_elbow', 'uniform_tube'))
    short_models = [
        station['scales'][0]['sleeve_model_sha256']
        for case in (near, tube)
        for station in case['stations']
        if station['position_nm'] == '1/4'
    ]
    assert len(short_models) == 2
    assert len({digest for pair in short_models for digest in pair}) == 1
    verified = json.loads(
        gzip.decompress(
            (folder / 'nonaxial_window_selection_checks_v1.json.gz').read_bytes()
        )
    )
    assert verified['diameter_diagnostic_nm'] == '3/16'
    window, distal = verified['diameter_diagnostic']['distal_neck']
    assert window['position_nm'] == '1/4'
    assert distal['position_nm'] == '1/2'
    assert F(window['inward_minus_outward_nm3'][0]) > 0
    assert F(distal['inward_minus_outward_nm3'][1]) < 0
    for station in verified['diameter_diagnostic']['uniform_tube']:
        lo, hi = map(F, station['inward_minus_outward_nm3'])
        assert lo <= 0 <= hi

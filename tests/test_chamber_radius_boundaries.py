import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path

from devtools.benchlab.chamber_radius_boundaries import _blocking_sections, _first_loss

CASE = (
    Path(__file__).resolve().parents[1]
    / 'docs/content/benchlab/synthetic/chamber_with_wide_window_and_distal_neck'
)


def test_blocking_plane_separates_occupied_and_excluded_span_witnesses():
    assert _blocking_sections(['center', 'center', 'other'], [True, True]) == [
        {'index': 1, 'following': 'separate_free'}
    ]
    assert _blocking_sections(['center', 'excluded', 'other'], [True, True]) == [
        {'index': 0, 'following': 'excluded'}
    ]


def test_only_a_covered_plane_with_a_center_side_witness_qualifies():
    assert not _blocking_sections(['center', 'other', 'other'], [False, True])
    assert not _blocking_sections(['center', 'center'], [True])


def test_first_loss_follows_probe_radius_even_after_sorting_the_archive():
    cuts = {
        'early': {'probe_nm': '29/256'},
        'late': {'probe_nm': '17/128'},
        'lateral': {'probe_nm': '65/512'},
    }
    states = {
        'early': {'east_mouth': 'center'},
        'late': {'east_mouth': 'excluded'},
        'lateral': {'east_mouth': 'other'},
    }
    assert _first_loss(states, cuts) == 'lateral'


def test_archived_cuts_distinguish_mouth_loss_and_chamber_window_closure():
    predictions = (CASE / 'predictions_v1.json.gz').read_bytes()
    with gzip.open(CASE / 'evaluation_v1.json.gz', 'rt') as archive:
        evaluation = json.load(archive)
    assert evaluation['predictions_sha256'] == hashlib.sha256(predictions).hexdigest()
    cases = evaluation['cases']
    assert Counter(case['first_loss_score'] for case in cases.values()) == {
        'matched': 2,
        'misplaced': 3,
    }
    assert Counter(case['cuts']['lateral']['score'] for case in cases.values()) == {
        'matched': 4,
        'misplaced': 1,
    }
    cuts = [cut for case in cases.values() for cut in case['cuts'].values()]
    assert len(cuts) == 12
    assert all(cut['native_agrees'] for cut in cuts)
    assert cases['nearby']['cuts']['lateral']['choice']['following'] == 'excluded'
    assert cases['moved']['first_sampled_loss'] == 'lateral'
    assert cases['moved']['cuts']['late']['score'] == 'misplaced'

    wide = cases['wide']
    assert wide['qualified_geometry']['qualified_geometry']
    assert wide['lateral_path_past_window_free']
    assert wide['cuts']['lateral']['score'] == 'misplaced'
    assert wide['cuts']['late']['score'] == 'matched'
    assert wide['east_contact_nm'] == {
        'distal': '7/64',
        'intermediate': '1/8',
        'window': '17/128',
    }

import gzip
import json
from fractions import Fraction
from hashlib import sha256

import pytest

from devtools.benchlab.span_history import CASE, _classify, _first_sequence, _summarize


def test_access_classes_track_the_selected_face_separately_from_the_center():
    assert _classify(1, 1, {1, 2}) == 'both'
    assert _classify(1, 1, {2}) == 'center_only'
    assert _classify(2, 1, {2}) == 'mouth_only'
    assert _classify(3, 1, {2}) == 'neither'


def test_summary_counts_each_clipped_piece_once():
    pieces = [
        {'state': 'both', 'volume_nm3': ['1/8', '1/7']},
        {'state': 'center_only', 'volume_nm3': ['1/4', '1/3']},
        {'state': 'center_only', 'volume_nm3': ['1/2', '3/5']},
    ]
    totals = _summarize(pieces)
    assert totals['center_only'] == ['3/4', '14/15']
    assert totals['mouth_only'] == ['0', '0']
    assert totals['free'] == ['7/8', '113/105']


def test_retained_sequence_requires_the_same_surviving_volume():
    volume = ['1/8', '1/7']
    start = {'a': {'state': 'both', 'volume_nm3': volume}}
    middle = {
        'b': {'state': 'center_only', 'parent': 'a', 'volume_nm3': volume},
        'c': {'state': 'neither', 'parent': 'a', 'volume_nm3': volume},
    }
    end = {'d': {'state': 'neither', 'parent': 'c', 'volume_nm3': volume}}
    cuts = [(Fraction(i, 10), row) for i, row in enumerate((start, middle, end), 1)]
    assert _first_sequence(cuts) is None
    end['d']['parent'] = 'b'
    assert _first_sequence(cuts) == {
        'mouth_loss_nm': ['1/10', '1/5'],
        'center_loss_nm': ['1/5', '3/10'],
        'child_volume_nm3': volume,
    }
    end['d']['state'] = 'both'
    with pytest.raises(ArithmeticError, match='monotone'):
        _first_sequence(cuts)


def test_span_history_preserves_the_east_counterexamples_and_terminal_opening():
    history_path = CASE / 'span_history_v1.json.gz'
    raw = history_path.read_bytes()
    history = json.loads(gzip.decompress(raw))
    with gzip.open(CASE / 'span_history_reference_v1.json.gz', 'rt') as archive:
        reference = json.load(archive)
    assert reference['history_sha256'] == sha256(raw).hexdigest()
    assert len(history['radii_nm']) == 8
    assert len(reference['cuts']) == 3
    assert sum(len(row['witness_states']) for row in reference['cuts'].values()) == 15
    assert all(row['native_agrees'] for row in reference['cuts'].values())
    assert reference['sequences']['north_1'] == {
        'inside_chamber': True,
        'reproduced': True,
    }
    for key in ('east_1', 'east_2'):
        assert reference['sequences'][key] == {
            'inside_chamber': False,
            'reproduced': True,
        }
    assert reference['cuts']['29/256']['selected_faces_open']['east']
    assert reference['cuts']['29/256']['witness_states']['east_3:REG-1'] == 'mouth_only'
    assert history['cuts']['65/512']['mouth_components']['north'] == []
    late = history['cuts']['5/32']['spans']
    assert Fraction(late['east_1']['totals_nm3']['free'][0]) > 0
    assert late['north_1']['totals_nm3']['free'] == ['0', '0']

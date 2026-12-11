import gzip
import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256

from devtools.benchlab.chamber_local_support import (
    CASE,
    _scaled_references,
    _smaller_interval,
)


def test_the_two_rules_scale_different_parts_of_the_local_profile():
    assert _scaled_references((F(2), F(5, 2)), (F(1), F(3, 2))) == {
        'preceding': (F(1), F(5, 4)),
        'both_spans': (F(9, 10), F(27, 20)),
    }


def test_lower_and_upper_for_smaller_of_two_means_are_independent():
    assert _smaller_interval((F(1), F(3)), (F(2), F(5, 2))) == (F(1), F(5, 2))


def test_preceding_support_transfers_and_two_sided_support_misplaces_the_window():
    raw = (CASE / 'evaluation_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '948828b9694e1cb37b5af0b51c9534468a7218eb409adb4e07b129ca39aa8bb0'
    )
    verdict = json.loads(gzip.decompress(raw))
    predicted = (CASE / 'predictions_v1.json.gz').read_bytes()
    assert sha256(predicted).hexdigest() == verdict['predictions_sha256']
    comparisons = [
        p for row in verdict['cases'].values() for p in row['phases'].values()
    ]
    assert Counter(p['preceding'] for p in comparisons) == {'matched': 24}
    assert Counter(p['both_spans'] for p in comparisons) == {
        'matched': 21,
        'misplaced': 3,
    }
    assert verdict['cases']['nearby']['expected_nm'] == '1/4'
    factor = verdict['panel_factor_ranges']['preceding']
    assert F(factor['lower_inclusive']) <= F(1, 2) < F(factor['upper_exclusive'])
    assert not verdict['panel_factor_ranges']['both_spans']['has_solution']
    assert (
        verdict['held_out']['qualified_geometry']
        and verdict['held_out']['native_agrees']
    )
    hull = verdict['held_out_components']
    assert hull['all_components_match']
    assert sum(c['witnesses'] for c in hull['matches']) == 87
    assert sorted(c['openings'] for c in hull['matches']) == [0, 0, 0, 0, 4]

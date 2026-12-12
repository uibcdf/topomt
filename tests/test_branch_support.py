"""Reconcile the fixed boxes with all projected starts and targets."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab import branch_support as study
from devtools.reference_validator.verify._interval import _exact, _Interval


def test_partial_contributions_and_none_of_the_footprints():
    total = {i: _exact(3) for i in range(3)}
    inside = {i: _exact(i + 1) for i in range(3)}
    row = study.overlap(total, inside, {'a': {0}, 'b': {1}}, 'a')
    assert row['shared'] == ['1', '1']
    assert row['outside'] == ['2', '2']
    assert row['missed'] == ['5', '5']
    assert row['other'] == ['2', '2']
    assert row['none'] == ['3', '3']
    with pytest.raises(ValueError, match='overlap'):
        study.overlap(total, inside, {'a': {1}, 'b': {1}}, 'b')


def test_frozen_measurements():
    raw = (study.CASE / 'branch_support_v1.json.gz').read_bytes()
    assert (
        sha256(raw).hexdigest()
        == '0d1fa624759688cae8ae54fc6a9e4c8b800689ab3a82292fece6849ebd249346'
    )
    data = json.loads(gzip.decompress(raw))
    assert set(data['cases']) == set(study.check.results()['cases'])
    for name, row in data['cases'].items():
        walk = study.check.results()['cases'][name]['walk']
        assert row['key'] == walk['open_result_key']
        groups = study.footprints(walk)
        total = {int(i): study_interval(v) for i, v in row['nodes_nm3'].items()}
        assert all(v.lower > 0 for v in total.values())
        assert study._matches(
            row['whole_nm3'], study._record(study._sum(total.values()))
        )
        assert row['scientific_attribution']['references']
        assert study._matches(data['hull']['volume_nm3'], row['whole_nm3'])
        assert len(row['coverage']) == 5
        for k, c in row['coverage'].items():
            parts = row['sections_nm3'][k]
            inside = {i: study_interval(parts.get(str(i), ('0', '0'))) for i in total}
            for field, value in study.overlap(total, inside, groups, k).items():
                assert study._matches(c[field], value)
            shared, missed, other, none, outside = (
                list(map(F, c[v]))
                for v in ('shared', 'missed', 'other', 'none', 'outside')
            )
            assert shared[0] > 0 and outside[0] >= 0
            assert other[0] + none[0] <= missed[1] and other[1] + none[1] >= missed[0]
            lower, upper = map(F, data['boxes'][k]['volume_nm3'])
            assert shared[0] + missed[0] <= upper and shared[1] + missed[1] >= lower


def study_interval(pair):
    return _Interval(*map(F, pair))

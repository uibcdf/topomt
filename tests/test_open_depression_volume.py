"""Guard physical opening ancestry and the scientific BenchLab receipt."""

import gzip
import json
from fractions import Fraction as F
from types import SimpleNamespace

import pytest

from devtools.benchlab.open_depression_volume import (
    CASES,
    PROTOCOL,
    REFERENCE_BITS,
    _checked_opening_links,
)
from devtools.benchlab.single_opening import GROOVE, STUDIES, WELL


def test_distinct_openings_inherit_the_same_original_mouth():
    original = [{'id': 8, 'witness_nm': ['0', '0', '1']}]
    later = [
        {'id': 8, 'witness_nm': ['1', '0', '1']},
        {'id': 9, 'witness_nm': ['-1', '0', '1']},
    ]
    inclusion = {
        'complete': True,
        'links': [{'larger_id': i, 'smaller_id': 8} for i in (8, 9)],
    }

    def checker(key):
        def query_anchors(*, anchors, pairs):
            return {
                'locations': {
                    name: {'point_state': 'free', 'boundary_patch_id': key(p[0])}
                    for name, p in anchors.items()
                }
            }

        return SimpleNamespace(query_anchors=query_anchors)

    low = checker(lambda x: 'left' if x == -1 else 'whole')
    high = checker(lambda x: 'right' if x == 1 else 'left')
    with pytest.raises(ArithmeticError, match='boundary ancestry'):
        _checked_opening_links(original, later, inclusion, low, high)

    low = checker(lambda _: 'whole')
    result = _checked_opening_links(original, later, inclusion, low, high)
    assert [
        (row['larger_reference_id'], row['smaller_reference_id']) for row in result
    ] == [
        ('right', 'whole'),
        ('left', 'whole'),
    ]
    assert F(result[0]['witness_nm'][0]) == 1

    inclusion['links'].pop()
    with pytest.raises(ValueError, match='incomplete'):
        _checked_opening_links(original, later, inclusion, low, high)


@pytest.mark.parametrize(
    ('case', 'open_fraction', 'openings'),
    [(GROOVE, (F('0.38'), F('0.39')), 1), (WELL, (F('0.02'), F('0.03')), 2)],
)
def test_retained_open_volume_has_checked_mouth_ancestry(case, open_fraction, openings):
    receipt = STUDIES / GROOVE / f'{case}_open_volume_v1.json.gz'
    with gzip.open(receipt, 'rt') as stream:
        data = json.load(stream)
    assert case in CASES and data['case'] == case
    assert data['protocol_sha256'] == PROTOCOL
    assert data['backends'] == ['python', 'rust']
    assert data['reference_bits'] == REFERENCE_BITS[case]
    assert data['no_trapping_cover']['status'] == 'no_trapping'
    assert data['no_trapping_cover']['unresolved'] == 0
    earlier = data['selected']['root_result_key']
    assert data['reference'][data['selected']['root_probe_nm']]['openings'] == 1
    last_open = F(2)
    cuts = data['selected']['cuts']
    assert [data['reference'][cut['probe_nm']]['openings'] for cut in cuts] == [
        1,
        1,
        openings,
    ]
    for cut in cuts:
        reference = data['reference'][cut['probe_nm']]
        lo_ref, hi_ref = map(F, reference['volume_nm3'])
        assert 0 <= hi_ref - lo_ref <= F(1, 10**9)
        assert (
            cut['volume_nm3']['enclosed']
            == cut['reference_nm3']['enclosed']
            == [
                '0',
                '0',
            ]
        )
        parts = [list(map(F, pair)) for pair in cut['starting_fraction'].values()]
        assert sum(p[0] for p in parts) <= 1 <= sum(p[1] for p in parts)
        lo, hi = map(F, cut['starting_fraction']['open'])
        assert 0 < lo <= hi < last_open
        last_open = lo
    (first, second) = reversed(data['opening_lineage'])
    assert first['smaller_result_key'] == earlier
    assert first['larger_result_key'] == second['smaller_result_key']
    parents = {
        link['larger_reference_id']: link['smaller_reference_id']
        for link in first['links']
    }
    assert len({parents[link['smaller_reference_id']] for link in second['links']}) == 1
    assert len({link['larger_reference_id'] for link in second['links']}) == openings
    assert open_fraction[0] < last_open < open_fraction[1]

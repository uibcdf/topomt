"""Test selection-scoped reprobe ancestry before measuring whole features."""

import gzip
import json
from fractions import Fraction as F
from hashlib import sha256

import pytest

from devtools.benchlab.well_collar import CASE
from devtools.benchlab.well_volume_partition import PROTOCOL, descendant_ids


def _two_roots():
    return {
        'levels': [
            {'result_key': 'high', 'regions': [{'id': 3}, {'id': 4}]},
            {'result_key': 'middle', 'regions': [{'id': 5}]},
            {'result_key': 'base', 'regions': [{'id': 1}, {'id': 2}]},
        ],
        'intervals': [
            {
                'larger_result_key': 'high',
                'smaller_result_key': 'middle',
                'regions': {
                    'complete': True,
                    'links': [
                        {'larger_id': 3, 'smaller_id': 5},
                        {'larger_id': 4, 'smaller_id': 5},
                    ],
                },
            },
            {
                'larger_result_key': 'middle',
                'smaller_result_key': 'base',
                'regions': {
                    'complete': True,
                    'links': [{'larger_id': 5, 'smaller_id': 2}],
                },
            },
        ],
    }


def test_descendant_selection_survives_a_split_without_pooling_a_sibling():
    tree = _two_roots()
    assert descendant_ids(tree, 'base', 2) == {
        'base': {2},
        'middle': {5},
        'high': {3, 4},
    }
    assert descendant_ids(tree, 'base', 1) == {
        'base': {1},
        'middle': set(),
        'high': set(),
    }


def test_missing_inclusion_cannot_certify_a_complete_volume_partition():
    tree = _two_roots()
    tree['intervals'][0]['regions']['links'].pop()
    with pytest.raises(ValueError, match='inclusion'):
        descendant_ids(tree, 'base', 2)


@pytest.mark.parametrize(
    ('case', 'digest', 'mid_access'),
    [
        (
            'uniform',
            'e0872af38cf7e04da04aafb6b4586af4d0a80e794d1ea06c9e4151c3d7cfe1ba',
            'open',
        ),
        (
            'collar',
            '9432e42ac2b7adf9cf042bd25f4366a1ea439ba516f88eba9053a449d4315132',
            'enclosed',
        ),
    ],
)
def test_checked_fraction_preserves_denominator_and_selected_ancestry(
    case, digest, mid_access
):
    payload = (CASE / f'{case}_volume_partition_v1.json.gz').read_bytes()
    assert sha256(payload).hexdigest() == digest
    data = json.loads(gzip.decompress(payload))
    assert data['protocol_sha256'] == PROTOCOL
    assert data['backends'] == ['python', 'rust']
    assert len({c['mesh_key'] for c in data['captures'].values()}) == 1
    initial = data['selections']['initial_pocket']
    assert initial['root_feature_id'] == 'POC-1'
    for selected in data['selections'].values():
        for cut in selected['cuts']:
            lo, hi = [
                sum(values)
                for values in zip(
                    *(map(F, pair) for pair in cut['starting_fraction'].values()),
                    strict=True,
                )
            ]
            assert lo <= 1 <= hi
            assert cut['result_key'] in data['captures']
    middle = next(row for row in initial['cuts'] if row['probe_nm'] == '15/128')
    assert F(middle['volume_nm3'][mid_access][0]) > 0
    assert middle['volume_nm3']['enclosed' if mid_access == 'open' else 'open'] == [
        '0',
        '0',
    ]
    high = next(row for row in initial['cuts'] if row['probe_nm'] == '19/128')
    upper = data['selections']['upper_void']
    high_upper = next(row for row in upper['cuts'] if row['probe_nm'] == '19/128')
    assert F(high['volume_nm3']['enclosed'][0]) > 0
    if case == 'collar':
        assert [c['feature_id'] for c in high['components']] == [
            upper['root_feature_id']
        ]
        assert high_upper['components'] == []
        assert high_upper['volume_nm3']['enclosed'] == ['0', '0']
        assert high_upper['volume_nm3']['lost_fit'] == upper['root_volume_nm3']
    else:
        assert len(high['components']) == 2 and len(high_upper['components']) == 1
        assert F(high_upper['volume_nm3']['enclosed'][0]) > 0
        assert F(high_upper['volume_nm3']['enclosed'][1]) < F(
            high['volume_nm3']['enclosed'][0]
        )

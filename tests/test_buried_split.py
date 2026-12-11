"""The same physical re-entrant tube in two different Delaunay meshes."""

import gzip
import json
from collections import Counter
from copy import deepcopy
from hashlib import sha256

import pytest

from devtools.benchlab import buried_split as study
from devtools.benchlab import region_transfer as lineage


@pytest.fixture(scope='module')
def replay():
    return study.run()


@pytest.mark.parametrize(
    'name,extra,status',
    [
        ('throat_first', 0, 'separate'),
        ('narrow_interval', 4, 'throat_first'),
        ('reverse', 3, 'mouth_first'),
        ('simultaneous', 8, 'exhausted'),
    ],
)
def test_terminal_history_is_independent_of_the_interior_mesh(
    replay, name, extra, status
):
    result = replay['cases'][name]['prediction']
    assert len({s['probe_nm'] for s in result['samples']}) == 20 + extra
    assert result['status'] == status
    assert result['second']['count'] == extra
    assert (result['selected'] is not None) == (
        name in ('throat_first', 'narrow_interval')
    )
    study.compare_history(result, study.original(name))


def test_interchanged_terminal_owners_are_rejected(replay):
    raw = deepcopy(replay['cases']['narrow_interval']['checks']['upper'])
    a, b = raw['incidence']['native']['openings']
    a['component_id'], b['component_id'] = b['component_id'], a['component_id']
    with pytest.raises(ArithmeticError, match='owner'):
        study.verify_terminal_owners(raw['incidence'])


def test_frozen_transitions_and_independent_local_evidence(replay):
    raw = (study.CASE / 'buried_split_results_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == (
        '6824fb40ca5bd727aa14f4d3df1dec7da04d5c903c4a1d304d1e5fb9c484876b'
    )
    records = json.loads(gzip.decompress(raw))
    current = json.loads(json.dumps(replay))
    for data in (current, records):
        for row in data['cases'].values():
            refs = row.pop('scientific_attribution')['references']
            assert any(r['context']['method'] == 'dfnd' for r in refs)
    assert records == current
    for name, row in records['cases'].items():
        assert row['legacy']['selected'] is None
        assert row['legacy']['status'] == 'ambiguous'
        assert row['legacy']['split_carriers'] == [[16, 17, 18, 19]]
        for check in row['checks'].values():
            study.verify_terminal_owners(check['incidence'])
        if name in ('reverse', 'simultaneous'):
            assert 'transfer' not in row
            continue
        transfer = row['transfer']
        lineage.check_pairs(transfer, row['references'][0], 1)
        (middle,) = [n for n in transfer['nodes'] if n['carrier'] == '16-17-18-19']
        assert middle['status'] == 'transition'
        assert len(middle['owners']) == len(middle['children']) == 2
        assert row['cuts']['original'] and not row['cuts']['after_cut']
        assert row['cuts']['after_one_removal'] == {str(middle['id']): False}
        assert row['cuts']['after_restoring_one'] == {str(middle['id']): True}
        assert row['via_lower'] == transfer['pairs']
        assert sorted(row['reached_ends'].values()) == ['left', 'right']


@pytest.mark.parametrize('name', ['throat_first', 'narrow_interval'])
def test_projection_keeps_every_crossing_but_loses_the_split(replay, name):
    row = replay['cases'][name]
    transfer = row['transfer']
    parent = dict(transfer['pairs'])
    before = [e for links in transfer['links'].values() for e in links]
    projected = []
    for i, j, weight in transfer['later_links']:
        assert row['child_ends'][str(i)] == row['child_ends'][str(j)]
        projected.append([*sorted((parent[i], parent[j])), weight])
    assert sorted(projected) == sorted(before)
    assert len(before) == 26 and len(parent) == 23
    assert len(transfer['links']['transition']) == 4
    assert not transfer['links']['direct'] and not transfer['links']['extinction']
    assert Counter(row['child_ends'].values()) == {'left': 9, 'right': 14}
    assert all(
        len(ref['local']) == 42 and len(ref['flat']) == 2 for ref in row['references']
    )

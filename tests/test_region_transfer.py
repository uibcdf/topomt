"""Test inclusion across split carriers and distinguish extinction from a mixed parent."""

import gzip
import json
from copy import deepcopy
from hashlib import sha256

import pytest

from devtools.benchlab import region_transfer as study


@pytest.fixture(scope='module')
def replay():
    return study.run()


def test_descendants_can_agree_on_the_same_component():
    assert study.disposition([]) == 'extinct'
    assert study.disposition([5, 5]) == 'unique'
    assert study.disposition([5, 6]) == 'transition'


def test_two_alternative_transition_cells_are_not_sides(replay):
    gates = replay['gates']
    row = gates['direct']
    assert [r['hull']['regions'] for r in gates['checks']] == [1, 2, 2]
    labels = {n['id']: n['carrier'] for n in row['nodes']}
    groups = {n['carrier']: n for n in row['nodes']}
    assert groups['A']['owners'] != groups['C']['owners']
    for name in ('A', 'C'):
        assert groups[name]['status'] == 'unique'
    for name in ('B', 'D'):
        assert groups[name]['status'] == 'transition'
        assert len(groups[name]['children']) == len(groups[name]['owners']) == 2
    assert not row['links']['direct'] and not row['links']['extinction']
    assert {
        ''.join(sorted((labels[a], labels[b])))
        for a, b, _ in row['links']['transition']
    } == {'AB', 'BC', 'AD', 'CD'}


def test_distinct_roots_inside_the_same_tetrahedron(replay):
    gates = replay['gates']
    final = gates['last']
    assert all(n['status'] == 'unique' for n in final['nodes'])
    for carrier in ('B', 'D'):
        owners = [n['owners'][0] for n in final['nodes'] if n['carrier'] == carrier]
        assert len(set(owners)) == 2
    first, last = dict(gates['first']['pairs']), dict(final['pairs'])
    assert {child: first[parent] for child, parent in last.items()} == dict(
        gates['direct']['pairs']
    )


def test_all_four_parent_adjacencies_survive_but_neither_route_does(replay):
    row = replay['gates']['direct']
    parents = dict(row['pairs'])
    projected = sorted(
        [*sorted((parents[a], parents[b])), n] for a, b, n in row['later_links']
    )
    assert projected == sorted(row['links']['transition'])
    for node in row['nodes']:
        if node['status'] == 'transition':
            # Each child now leads to just one of its former neighbors.
            for child in node['children']:
                assert sum(child in (a, b) for a, b, _ in row['later_links']) == 1


def test_a_swap_in_the_same_carrier_fails_the_independent_check(replay):
    gates = replay['gates']
    row = deepcopy(gates['last'])
    children = [n['children'][0] for n in row['nodes'] if n['carrier'] == 'B']
    a, b = [p for p in row['pairs'] if p[0] in children]
    a[1], b[1] = b[1], a[1]
    with pytest.raises(ArithmeticError, match='local parent'):
        study.check_pairs(row, gates['checks'][1], 2)


def test_late_tube_keeps_the_lost_node_and_all_incident_links_separate(replay):
    late = replay['late']
    assert [n['carrier'] for n in late['nodes'] if n['status'] == 'extinct'] == ['15']
    assert len([n for n in late['nodes'] if n['status'] == 'unique']) == 17
    assert not late['links']['transition']
    assert len(late['links']['extinction']) == 2
    assert len(late['links']['direct']) == 1
    assert [r['local']['15']['regions'] for r in late['checks']] == [1, 0]
    assert all(len(r['local']) == 18 and len(r['flat']) == 2 for r in late['checks'])


def test_region_replay(replay):
    raw = (study.CASE / 'region_transfer_results_v1.json.gz').read_bytes()
    assert sha256(raw).hexdigest() == (
        '039097713a54df7715d2ecc067923e40b737ebfef56b8b8288369cb730539080'
    )
    saved = json.loads(gzip.decompress(raw))
    actual = json.loads(json.dumps(replay))
    for data in (saved, actual):
        refs = data.pop('scientific_attribution')['references']
        assert any(r['context']['method'] == 'dfnd' for r in refs)
    assert saved == actual

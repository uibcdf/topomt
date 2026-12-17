"""Track the four-window interior through closure without trusting feature IDs."""

import gzip
import json
from collections import Counter
from copy import deepcopy
from dataclasses import replace

import pytest

from devtools.benchlab import wet_window_baseline as study
from devtools.benchlab.offset_window import model
from devtools.benchlab.wet_feature_baseline import _native, reference
from devtools.benchlab.wet_passage import check_passage
from devtools.benchlab.wet_readback import read_registry, transfer_errors
from topomt import pyunitwizard as puw
from topomt import systems
from topomt.dfnd import available_dfnd_backends


@pytest.fixture(scope='module', params=['straight', 'offset'])
def panel(request):
    state = request.param
    record = json.loads(gzip.decompress(study.archive(state).read_bytes()))
    assert record['query']['entry'] == 'adapter'
    assert record['query']['dry_adjacency'] == 'positive_area'
    assert record['state'] == state
    assert [r['probe']['value'] for r in record['profiles']] == [
        0.9375,
        1.328125,
        1.40625,
    ]
    return state, record['profiles']


def test_four_openings_and_one_central_owner_survive_the_adapter(panel):
    state, rows = panel
    expected = [1, 8, 8] if state == 'straight' else [3, 9, 7]
    for index, (cut, row) in enumerate(zip(study.cuts(state), rows, strict=True)):
        source = model(state, cut['probe_nm'])
        assert (
            source.digest
            == row['reference']['model_sha256']
            == cut['hull']['model_sha256']
        )
        assert row['reference']['certificate_sha256'] == cut['hull']['topology_sha256']
        assert row['witnesses']['reference_regions'] == expected[index]
        assert not row['errors']
        assert row['coverage']['morphology'] == 'pending'
        assert row['coverage']['landmarks'] == 'pass'
        assert row['coverage']['passage_checks'] == (
            'not applicable' if index else 'pass'
        )
        assert row['coverage']['inclusion'] == ('pass' if index else 'not applicable')
        names = Counter(p['type'] for p in row['public'])
        center = row['matches']['center']
        if index == 0:
            assert names == Counter(channel=1, mouth=4, void=expected[index] - 1)
            channel = next(p for p in row['public'] if p['type'] == 'channel')
            assert center == channel['id']
            ends = row['matches']['mouths']
            assert set(ends) == {'east', 'west', 'north', 'south'}
            assert set(ends.values()) == set(channel['children'])
        else:
            assert names == Counter(void=expected[index])
            assert not row['matches']['mouths']
            assert row['from_previous'][center] == rows[index - 1]['matches']['center']
            assert set(row['from_previous']) == {p['id'] for p in row['public']}
        with puw.context(standard_units=['nm', 'ps', 'radians']):
            for backend in available_dfnd_backends():
                topo, _ = study.query(source, backend)
                public = read_registry(topo)
                data = getattr(topo, 'dfnd')
                study.check_input(data, source)
                native = _native(data)
                assert native == row['native']
                assert not transfer_errors(public, native)
                assert (
                    study.match(public, row['assignment'], cut['hull'])
                    == row['matches']
                )
                if not index:
                    assert (
                        check_passage(public, data.dfn.region_graph, source, 4)
                        == row['passage_checks']
                    )
                observed = deepcopy(row['public'])
                for item in observed:
                    for region in item.get('passage', {}).get('regions', []):
                        for route in region['mouths'].values():
                            q = route['first_exit_probability']
                            route['first_exit_probability'] = pytest.approx(
                                q, abs=1e-11, rel=0
                            )
                assert public == observed


def test_follow_physical_inclusion_across_local_id_reuse(panel):
    state, (opened, middle, final) = panel
    assert set(middle['from_previous'].values()) == {opened['matches']['center']}
    assert opened['matches']['center'] == 'CHA-1'
    assert middle['matches']['center'] == final['matches']['center'] == 'VOI-1'
    for old, new in ((opened, middle), (middle, final)):
        previous = old['matches']['owners']
        current = new['matches']['owners']
        assert new['from_previous'] == {
            current[k]: previous[v] for k, v in new['reference']['inclusion'].items()
        }
    lost = set(middle['matches']['owners'].values()) - set(
        final['from_previous'].values()
    )
    if state == 'offset':
        assert lost == {'VOI-7', 'VOI-8'}
        assert final['from_previous']['VOI-7'] == 'VOI-9'
    else:
        assert not lost


def test_inclusion_requires_increasing_probe_on_one_fixed_model():
    pdb = systems['regular_tetrahedron']['regular_tetrahedron.pdb']
    smaller, larger = reference(pdb, 1.2), reference(pdb, 1.4)
    assert study._inclusion(smaller, larger) == {'REG-1': 'REG-1'}
    with pytest.raises(ValueError, match='increasing'):
        study._inclusion(larger, smaller)
    other = reference(systems['separated_gates']['separated_gates.pdb'], 1.4)
    with pytest.raises(ValueError, match='fixed obstacles'):
        study._inclusion(smaller, other)


def test_assignments_reject_a_mixed_region_and_repeated_window(panel):
    state, rows = panel
    open_cut, closed, _ = study.cuts(state)
    wrong = deepcopy(rows[0]['assignment'])
    keys = list(wrong['patches'])
    wrong['patches'][keys[0]] = next(
        v for v in wrong['patches'].values() if v != wrong['patches'][keys[0]]
    )
    with pytest.raises(ValueError):
        study.match(rows[0]['public'], wrong, open_cut['hull'])
    wrong = deepcopy(rows[1]['assignment'])
    first = next(iter(wrong['regions']))
    wrong['regions'][first] = 'foreign'
    with pytest.raises(ValueError):
        study.match(rows[1]['public'], wrong, closed['hull'])


def test_changed_seam_or_probe_is_detected():
    source = model('straight', 0.09375)
    with puw.context(standard_units=['nm', 'ps', 'radians']):
        topo, _ = study.query(source, 'python')
        public = read_registry(topo)
    data = getattr(topo, 'dfnd')
    with pytest.raises(ValueError, match='probe'):
        study.check_input(data, replace(source, probe=source.probe * 2))
    graph = deepcopy(data.dfn.region_graph)
    assert len(graph['seams']) == 20
    seam = graph['seams'][0]
    graph['patches'][seam['patch_ids'][0]]['seam_ids'].remove(seam['id'])
    with pytest.raises(ValueError, match='seam'):
        check_passage(public, graph, source, 4)

from collections import Counter
from fractions import Fraction as F

import pytest

from devtools.benchlab import branch_attachment as study
from devtools.reference_validator.verify._interval import _Interval


def test_first_hit_counts_parallel_crossings_and_ocean_escape():
    edges = {0: Counter({1: 2}), 1: Counter({0: 2, 2: 1}), 2: Counter({1: 1})}
    q = study.first_hits(edges, Counter({1: 1}), {0}, {2})
    assert q[1] == (F(1, 2), F(1, 4), F(1, 4))
    with pytest.raises(ValueError, match='disjoint'):
        study.first_hits(edges, Counter(), {0, 2}, {2})


def test_first_hit_stops_at_the_first_target_and_preserves_branches():
    # The center cuts off node 0 from the other target. A loop-free
    # side branch at 4 changes return times but not the hitting odds.
    edges = {i: Counter() for i in range(6)}
    for a, b in [(0, 1), (1, 2), (2, 3), (2, 4), (3, 5)]:
        edges[a][b] += 1
        edges[b][a] += 1
    q = study.first_hits(edges, Counter(), {1}, {5})
    assert q[0] == (1, 0, 0)
    assert q[2] == q[4] == (F(2, 3), F(1, 3), 0)
    assert q[3] == (F(1, 3), F(2, 3), 0)
    assert all(sum(v) == 1 for v in q.values())


def test_closed_transient_component_has_no_unique_first_hit_solution():
    edges = {0: Counter({1: 1}), 1: Counter({0: 1}), 2: Counter(), 3: Counter()}
    with pytest.raises(ValueError, match='Unreachable'):
        study.first_hits(edges, Counter(), {2}, {3})


def test_launch_distribution_preserves_ties_and_volume_uncertainty():
    q = {0: (F(3, 4), F(1, 4), F(0)), 1: (F(1, 4), F(3, 4), F(0))}
    law = study.summarize(q, {0: _Interval(F(2), F(3)), 1: _Interval(F(1), F(1))})
    assert law['uniform']['preference'] == 'unresolved'
    assert law['volume']['preference'] == 'inward'
    assert law['preference'] == 'unresolved'
    assert (
        study.summarize(q, {0: _Interval(F(1), F(2)), 1: _Interval(F(1), F(2))})[
            'volume'
        ]['preference']
        == 'unresolved'
    )


def test_repeated_carrier_ownership_prevents_volume_assignment():
    graph = dict(
        nodes=[dict(id=1, tetrahedron_id=2), dict(id=3, tetrahedron_id=2)],
        cells=[dict(tetrahedron_id=2, atom_indices=[1, 2, 3, 4])],
    )
    with pytest.raises(ValueError, match='split'):
        study._carriers(graph)


def test_overlap_between_projected_branches_stays_unresolved():
    supports = {'center': {1}, 'first': {1, 2}, 'outer': {3}}
    assert study._walk(supports, {}, Counter(), {})['status'] == 'overlap'


def test_native_checks_reject_a_volume_from_the_wrong_branch():
    cells = {1: _Interval(F(1), F(1)), 2: _Interval(F(0), F(0))}
    assert study._launch(cells, {1: 0, 2: 1}, {1}) == {0: _Interval(F(1), F(1))}
    with pytest.raises(ValueError, match='branch'):
        study._launch(cells, {1: 0, 2: 1}, {2})


def test_reference_requires_one_owner_per_component_and_conserved_volume():
    assert study._matches(['1/2', '2/3'], ['2/3', '3/4'])
    assert not study._matches(['1/2', '2/3'], ['3/4', '4/5'])
    assert study._partition_matches([1, 1, 2], ['x', 'x', 'y'], {'x', 'y'})
    assert not study._partition_matches([1, 1, 2], ['x', 'y', 'y'], {'x', 'y'})
    assert not study._partition_matches([1, 2], ['x', 'x'], {'x'})
    assert not study._partition_matches([1, 2], ['x', 'y'], {'x', 'y', 'z'})


def _archives():
    import gzip
    import json
    from hashlib import sha256

    raw = (study.CASE / 'branch_attachment_v1.json.gz').read_bytes()
    data = json.loads(gzip.decompress(raw))
    with gzip.open(study.CASE / 'branch_attachment_reference_v1.json.gz') as f:
        ref = json.load(f)
    assert ref['predictions_sha256'] == sha256(raw).hexdigest()
    assert data['protocol_sha256'] == study.PROTOCOL
    assert data['trees_sha256'] == study.TREES
    return data['cuts'], ref


def test_archives_replay_all_exact_walks_with_their_own_provenance():
    cuts, ref = _archives()
    assert set(cuts) == set(ref['checks']) == {k for k, _, _ in study._records()}
    for key, name, n in study._records():
        row = cuts[key]
        base, model = study._model(name, n)
        proof = ref['checks'][key]
        assert proof['native_agrees']
        assert proof['hull']['model_sha256'] == model.digest == row['model_sha256']
        assert base.digest == row['open_model_sha256']
        assert len(row['regions']) == len(proof['large_region_owners']) == 53
        assert proof['hull']['regions'] == 9
        assert proof['hull']['openings'] == int(name == 'edited')
        assert {'topomt.scipy', 'topomt.qhull'} <= {
            r['target'] for r in row['scientific_attribution']['references']
        }
        edges = {
            int(i): Counter({int(v): c for v, c in counts.items()})
            for i, counts in row['edges'].items()
        }
        ocean = Counter({int(v): c for v, c in row['ocean'].items()})
        for arm, span in row['arms'].items():
            groups = {k: set(v) for k, v in span['footprints'].items()}
            q = study.first_hits(edges, ocean, groups['center'], groups['outer'])
            starts = span['starts']
            assert set(map(int, starts)) == groups['first']
            assert all(tuple(map(F, s['hits'])) == q[int(i)] for i, s in starts.items())
            assert all(F(s['hits'][2]) == 0 for s in starts.values())
            assert study._matches(proof['clips'][arm]['volume_nm3'], span['volume_nm3'])
            assert span['area_preference'] == 'inward'


def test_geometry_controls_keep_the_same_open_graph_and_target_sets():
    cuts, _ = _archives()
    original = cuts['original_137']
    for row in cuts.values():
        assert row['edges'] == original['edges']
        assert row['ocean'] == original['ocean']
        for arm in study.ARMS:
            assert row['arms'][arm]['footprints'] == original['arms'][arm]['footprints']


def test_east_tie_and_north_inward_bias_survive_both_controls():
    cuts, ref = _archives()
    assert ref['scores']['east'] == dict(
        correct=None, inside_chamber=False, preference='unresolved'
    )
    assert ref['scores']['north'] == dict(
        correct=True, inside_chamber=True, preference='inward'
    )
    for row in cuts.values():
        east, north = row['arms']['east'], row['arms']['north']
        assert east['direct'] == {'center': 2, 'outer': 2}
        assert north['direct'] == {'center': 4, 'outer': 1}
        assert east['uniform']['center'] == ['1/2', '1/2']
        lo, hi = map(F, north['uniform']['center'])
        assert lo <= F(22, 35) <= hi
        assert (
            F(1, 2) < F(east['volume']['center'][0]) < F(north['volume']['center'][0])
        )
        assert east['preference'] == 'unresolved' and north['preference'] == 'inward'
    for n in (137, 139):
        original = cuts[f'original_{n}']
        edited = cuts[f'edited_{n}']
        assert original['arms'] == edited['arms']
    assert (
        cuts['wide_inside_139']['arms']['east'] == cuts['original_139']['arms']['east']
    )


def test_archived_score_requires_every_registered_observation():
    cuts, ref = _archives()
    del cuts['original_137']
    with pytest.raises(ValueError, match='complete'):
        study._score('unused', {'cuts': cuts}, ref['checks'])


def test_live_branch_replay_matches_archive_and_credits_executed_methods():
    ackredit = pytest.importorskip('ackredit')
    archived, _ = _archives()
    with ackredit.session('branch study'), ackredit.capture('walk') as log:
        result = study.observe('original', 137)
    credit = result['scientific_attribution']
    assert credit['status'] == 'recorded'
    reached = {entry['id'] for entry in log.attribution.to_dict()['items']}
    assert {r['item']['id'] for r in credit['references']} <= reached
    assert {'topomt.scipy', 'topomt.qhull'} <= {
        r['target'] for r in credit['references']
    }
    for arm in study.ARMS:
        actual = result['arms'][arm]
        expected = archived['original_137']['arms'][arm]
        assert actual['uniform'] == expected['uniform']
        assert actual['volume'] == expected['volume']
        assert sorted(r['hits'] for r in actual['starts'].values()) == sorted(
            r['hits'] for r in expected['starts'].values()
        )

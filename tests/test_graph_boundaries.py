from collections import Counter
from fractions import Fraction
from itertools import product

import pytest

from devtools.benchlab import graph_boundaries as study
from topomt import _ackredit


def _graph(*links):
    graph: dict[int, Counter] = {}
    for i, j, count in links:
        graph.setdefault(i, Counter())[j] = count
        graph.setdefault(j, Counter())[i] = count
    return graph


def _enumerate(graph, a, b):
    """Independent exhaustive reference for small graphs only."""
    free = sorted(graph.keys() - a - b)
    cuts = []
    for bits in product((0, 1), repeat=len(free)):
        side = a.union(v for v, bit in zip(free, bits, strict=True) if bit)
        size = sum(n for v in side for u, n in graph[v].items() if u not in side)
        cuts.append((size, side))
    best = min(size for size, _ in cuts)
    winners = [s for size, s in cuts if size == best]
    return best, set.intersection(*winners), graph.keys() - set.union(*winners)


@pytest.mark.parametrize(
    'links,a,b',
    [
        ([(0, 1, 1), (1, 2, 1), (2, 3, 1)], {0}, {3}),
        ([(0, 1, 3), (1, 2, 1), (2, 3, 2)], {0}, {3}),
        ([(0, 1, 1), (1, 3, 2), (0, 2, 2), (2, 3, 1), (1, 2, 1)], {0}, {3}),
        ([(0, 2, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1), (3, 5, 1)], {0, 1}, {4, 5}),
        ([(0, 1, 3)], {0}, {1}),
    ],
)
def test_both_extremes_match_every_minimum_cut(links, a, b):
    graph = _graph(*links)
    minimum, fixed_a, fixed_b = _enumerate(graph, a, b)
    result = study.compare(graph, a, b)['cut']
    assert result['capacity'] == minimum
    assert result['a'] == sorted(fixed_a)
    assert result['b'] == sorted(fixed_b)
    assert result['tie'] == sorted(graph.keys() - fixed_a - fixed_b)


def test_unit_chain_retains_all_optimal_boundaries_and_an_exact_tie():
    graph = _graph((0, 1, 1), (1, 2, 1), (2, 3, 1), (3, 4, 1))
    data = study.compare(graph, {0}, {4})
    assert data['cut']['tie'] == [1, 2, 3]
    assert data['flood']['tie'] == data['current']['tie'] == [2]
    assert data['current']['resistance'] == '4'
    assert data['current']['voltage'][1] == '3/4'
    assert data['current']['total'] == '1/4'


def test_parallel_crossings_affect_flow_but_leave_hop_ties():
    graph = _graph((0, 1, 2), (1, 2, 1), (1, 3, 1))
    data = study.compare(graph, {0}, {2})
    assert data['flood']['tie'] == [1, 3]
    assert data['cut']['a'] == data['current']['a'] == [0, 1, 3]
    assert data['current']['resistance'] == '3/2'
    assert data['current']['links'] == [[0, 1, '2/3'], [1, 2, '2/3'], [1, 3, '0']]


def test_switching_terminals_and_relabeling_reverses_the_fields():
    graph = _graph((0, 1, 1), (1, 3, 2), (0, 2, 2), (2, 3, 1), (1, 2, 1))
    f = {0: 8, 1: 3, 2: 5, 3: 0}
    rev = {f[i]: Counter({f[j]: n for j, n in row.items()}) for i, row in graph.items()}
    direct = study.compare(graph, {0}, {3})
    back = study.compare(rev, {f[3]}, {f[0]})
    for method in study.METHODS:
        for x, y in [('a', 'b'), ('b', 'a'), ('tie', 'tie')]:
            assert sorted(f[v] for v in direct[method][x]) == back[method][y]
    for v, voltage in direct['current']['voltage'].items():
        assert Fraction(voltage) + Fraction(back['current']['voltage'][f[v]]) == 1


def test_comparison_requires_a_connected_graph_and_disjoint_terminals():
    graph = _graph((0, 1, 1), (2, 3, 1))
    with pytest.raises(ValueError, match='connected'):
        study.compare(graph, {0}, {3})
    with pytest.raises(ValueError, match='terminal'):
        study.compare(graph, {0}, {0, 1})
    with pytest.raises(ValueError, match='crossing'):
        study.compare({0: {1: 2}, 1: {0: 1}}, {0}, {1})


def test_attribution_reports_the_reached_solvers_and_survives_absence(monkeypatch):
    ackredit = pytest.importorskip('ackredit')
    graph = _graph((0, 1, 1), (1, 2, 2))
    with ackredit.session('graph analysis'), ackredit.capture('solve') as log:
        result = study.compare(graph, {0}, {2})
    refs = result.pop('scientific_attribution')['references']
    assert {'topomt.scipy', 'topomt.networkx'} <= {r['target'] for r in refs}
    assert {r['item']['id'] for r in refs} <= {
        i['id'] for i in log.attribution.to_dict()['items']
    }
    monkeypatch.setattr(_ackredit, 'backend', lambda: None)
    replay = study.compare(graph, {0}, {2})
    assert replay.pop('scientific_attribution')['status'] != 'recorded'
    assert result == replay


def test_preparation_passes_only_counts_and_terminal_ids_to_estimator(monkeypatch):
    from devtools.benchlab import graph_boundary_study as experiment

    calls = []

    def inspect(edges, a, b):
        assert all(type(v) is int for v in edges)
        assert all(type(n) is int for row in edges.values() for n in row.values())
        assert a and b and a.isdisjoint(b) and (a | b) <= edges.keys()
        calls.append(len(edges))
        return study.compare(edges, a, b)

    monkeypatch.setattr(experiment, 'compare', inspect)
    data = experiment.run()
    assert sorted(calls).count(72) == 2 and len(calls) == 3
    assert data['tube']['reference']['n_regions'] == 1
    assert data['tube']['reference']['n_openings'] == 2
    for arm, label in [('east', 'b'), ('north', 'a')]:
        row = data['chamber']['arms'][arm]
        assert row['expected'] == label
        assert row['walk_matched']
        for method in study.METHODS:
            assert set().union(*row['scores'][method].values()) == set(row['first'])


def test_score_keeps_mixed_and_ambiguous_spans_separate():
    from devtools.benchlab import graph_boundary_study as experiment

    scores = experiment.score(dict(a=[1], b=[2], tie=[3]), {1: 'a', 2: 'a', 3: 'b'})
    assert scores == dict(correct=[1], wrong=[2], undecided=[3])
    with pytest.raises(ValueError, match='partition'):
        experiment.score(dict(a=[1], b=[1], tie=[]), {1: 'a'})


def test_protecting_one_span_can_change_the_minimum_cost():
    # An unconstrained cut breaks the middle link. Keep 1 and 2 together
    # and compare attachment to either complete terminal.
    graph = _graph((0, 1, 4), (1, 2, 1), (2, 3, 3))
    blocked = study.keep_together(graph, {0}, {3}, {1, 2})
    assert blocked['a'] == 3 and blocked['b'] == 4
    assert 'topomt.networkx' in {
        r['target'] for r in blocked['scientific_attribution']['references']
    }
    with pytest.raises(ValueError, match='span'):
        study.keep_together(graph, {0}, {3}, {0, 1})


def test_saved_graphs_match_a_fresh_run_and_retain_scope():
    import json

    from devtools.benchlab import graph_boundary_study as experiment

    data = experiment.load_results()

    def science(row):
        if isinstance(row, dict):
            return {
                k: science(v)
                for k, v in row.items()
                if k not in {'scientific_attribution', 'input_attribution'}
            }
        return row

    assert science(data) == science(json.loads(json.dumps(experiment.run())))
    tube = data['tube']
    assert tube['middle'] == dict(capacity=2, minimum=True, unique_minimum=False)
    assert not tube['straddling']
    assert len(tube['cut']['tie']) == 8
    assert (
        len(tube['scores']['flood']['correct'])
        == len(tube['scores']['current']['correct'])
        == 12
    )
    for name, inward, outward in (('east', 3, 3), ('north', 3, 4)):
        row = data['chamber']['arms'][name]
        assert row['cut']['capacity'] == 2 and row['current']['resistance'] == '7/4'
        assert row['exploratory_cost']['a'] == inward
        assert row['exploratory_cost']['b'] == outward
        assert all(row['scores'][method]['wrong'] for method in study.METHODS)
        assert row['scores']['cut'] == row['scores']['flood']
    for source in [tube, data['chamber']]:
        assert source['input_attribution']['references']
    assert data['chamber']['arms']['north']['scores']['current']['wrong'] == [20]


def test_archive_reading_and_timing_are_separate_operations():
    from devtools.benchlab import graph_boundary_study as experiment

    ackredit = pytest.importorskip('ackredit')
    with ackredit.session('stored graph'):
        records = experiment.load_results()
        assert not ackredit.get_attribution().to_dict()['items']
        timings = experiment.timings(records, repeats=1)
        assert set(timings['median_ms']) == {'east', 'north', 'tube'}
        for report in timings['median_ms'].values():
            assert set(report) == set(study.METHODS)
            assert min(report.values()) > 0

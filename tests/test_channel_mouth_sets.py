"""Freeze the expected local choices before qualifying multi-mouth channels."""

import json

import pytest

from devtools.benchlab.channel_mouth_sets import directed_mouth_sets
from devtools.benchlab.graph_arms_study import _graph, _source
from devtools.benchlab.junction_walk_study import SOURCE, SOURCE_SHA, _crossings
from devtools.benchlab.pruned_route_frontier import FOLDER


@pytest.mark.parametrize(
    'edges, degrees',
    [
        ([(1, 0), (2, 0), (3, 0), (4, 0)], {0: 4}),
        ([(1, 0), (2, 0), (0, 5), (5, 6), (6, 3), (6, 4)], {0: 3, 6: 3}),
    ],
)
def test_local_choices_distinguish_the_two_four_mouth_trees_from_every_entry(
    edges, degrees
):
    graph, mouths = _graph(edges, [(i, i) for i in (1, 2, 3, 4)])
    for entry in mouths:
        labels, choices = directed_mouth_sets(graph, mouths, entry)
        # Only on these trees, one incoming corridor plus the distinct
        # outgoing destination groups gives the degree of a junction.
        assert {
            v: 1 + len(parts) for v, parts in choices.items() if len(parts) >= 2
        } == degrees
        assert labels[entry] == frozenset(mouths.keys() - {entry})
        if entry == 1 and 6 in graph:
            assert choices[0] == {frozenset({2}), frozenset({3, 4})}
            assert choices[6] == {frozenset({3}), frozenset({4})}


def test_a_level_can_share_exits_without_an_individual_two_way_commitment():
    graph, mouths = _graph(
        [(0, 1), (0, 2), (1, 2), (1, 3), (2, 4)], [(0, 10), (3, 11), (4, 12)]
    )
    labels, choices = directed_mouth_sets(graph, mouths, 10)
    assert labels[1] == labels[2] == {11, 12}
    assert choices[1] == {frozenset({11})} and choices[2] == {frozenset({12})}


def test_two_ended_passage_with_a_blind_tip_and_two_mouths_on_one_region():
    graph, mouths = _graph([(0, 1), (1, 2), (1, 3)], [(0, 10), (2, 11)])
    for source in mouths:
        labels, choices = directed_mouth_sets(graph, mouths, source)
        assert not labels[3] and not any(choices.values())
    graph, mouths = _graph([(0, 1)], [(0, 10), (1, 11), (1, 12)])
    labels, choices = directed_mouth_sets(graph, mouths, 10)
    assert labels[1] == {11, 12} and choices[1] == {frozenset({11}), frozenset({12})}


def test_all_reachability_sets_match_the_independently_frozen_atomic_y():
    saved = json.loads((FOLDER / 'three_entries.json').read_bytes())
    graph = _source(SOURCE, SOURCE_SHA)['cases'][saved['case']]['graph']
    component = next(
        c for c in graph['components'] if c['component_id'] == saved['component_id']
    )
    adjacency, mouths = _graph(*_crossings(graph, component))
    for source, run in saved['entries'].items():
        labels, choices = directed_mouth_sets(adjacency, mouths, int(source))
        expected = {v: set() for v in adjacency}
        for m, exclusive in run['exclusive'].items():
            for v in run['shared'] + exclusive:
                expected[v].add(int(m))
        assert labels == expected
        assert (
            sorted(v for v, options in choices.items() if len(options) == 2)
            == run['endpoints_for_both']
        )


def test_frozen_bent_channel_keeps_its_two_mouths_separate_from_the_neighboring_pocket():
    graph = _source(SOURCE, SOURCE_SHA)['cases']['curved_tube_120']['graph']
    component = next(c for c in graph['components'] if len(c['opening_ids']) == 2)
    adjacency, mouths = _graph(*_crossings(graph, component))
    assert len(adjacency) == 120 and len(graph['openings']) == 3
    for source in mouths:
        labels, choices = directed_mouth_sets(adjacency, mouths, source)
        assert frozenset().union(*labels.values()) == mouths.keys() - {source}
        assert not any(choices.values())


def test_invalid_mouth_support_and_disconnected_components_are_rejected():
    with pytest.raises(ValueError, match='support'):
        directed_mouth_sets({0: set()}, {1: {0}, 2: {3}}, 1)
    with pytest.raises(ValueError, match='connected component'):
        directed_mouth_sets({0: set(), 3: set()}, {1: {0}, 2: {3}}, 1)

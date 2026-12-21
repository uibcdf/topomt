"""Check the enclosed part of a route at explicitly supplied slab scales."""

from fractions import Fraction as F

import pytest

from devtools.benchlab.motif_qualification import _capture
from devtools.benchlab.public_section_exits import _snapshot
from devtools.benchlab.route_escape_study import inputs
from devtools.benchlab.simple_cubic_lattice import model_at
from topomt import pyunitwizard as puw
from topomt._private.smonitor import ArgumentError
from topomt.dfnd import available_dfnd_backends


def _route(points):
    return puw.quantity([list(p) for p in points], 'nm')


def _bounds(pair):
    return [F(puw.get_value(q, to_unit='nm')) for q in pair]


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_crossing_distinguishes_the_two_scales_on_the_same_route(backend):
    model, _, _ = inputs('four_arm_crossing')
    topo, _, (parent,), _ = _capture(model, backend)
    path = _route(((F(-1, 20), 0, 0), (F(1, 20), 0, 0)))
    before = _snapshot(topo)
    result = topo.get_feature_route_access(
        parent.feature_id,
        path,
        intervals=[(0, F(89, 100), 1), (0, F(4, 5), 1)],
        include_boundary=True,
        backend=backend,
    )
    assert result['status'] == 'measured'
    assert result['endpoint_opening_ids'] == [[], []]
    wide, narrow = result['intervals']
    assert wide['status'] == 'reaches_hull'
    assert narrow['status'] == 'no_hull_access'
    assert len(wide['openings']) == 2 and narrow['openings'] == {}
    assert len(wide['boundary']['wall']['atoms']) == 14
    assert len(narrow['boundary']['wall']['atoms']) == 8
    observed = result['length_intervals']
    for field, value in (
        ('route', F('.10')),
        ('sampled', F('.020')),
        ('no_hull_access', F('.011')),
        ('reaches_hull', F('.020')),
    ):
        lo, hi = _bounds(observed[field])
        assert lo <= value <= hi
    assert result['source_attribution'] == topo.dfnd.attribution
    methods = [
        r['context']['method'] for r in result['scientific_attribution']['references']
    ]
    assert methods.count('component_analysis') == 1
    assert _snapshot(topo) == before


@pytest.mark.parametrize('backend', available_dfnd_backends())
def test_lattice_route_counts_nested_enclosed_windows_once(backend):
    topo, _, (parent,), _ = _capture(model_at(3), backend)
    path = _route(((F(-1, 2), F(1, 4), F(1, 4)), (F(1, 2), F(1, 4), F(1, 4))))
    intervals = [(0, F(1, 2) - F(i, 32), F(1, 2) + F(i, 32)) for i in (5, 6, 7)]
    result = topo.get_feature_route_access(
        parent.feature_id,
        path,
        intervals=[*intervals, intervals[0]],
        backend=backend,
    )
    assert len(result['intervals']) == 3
    assert all(len(x) == 1 for x in result['endpoint_opening_ids'])
    assert result['endpoint_opening_ids'][0] != result['endpoint_opening_ids'][1]
    broad, middle, narrow = result['intervals']
    assert [r['piece_count'] for r in (broad, middle, narrow)] == [1, 4, 4]
    assert len(broad['openings']) == 16
    assert not middle['openings'] and not narrow['openings']
    assert _bounds(result['length_intervals']['no_hull_access']) == [F(3, 8)] * 2
    assert _bounds(result['length_intervals']['sampled']) == [F(7, 16)] * 2


def test_route_rejects_a_blocked_chord_and_invalid_interval_specifications():
    topo, _, (parent,), _ = _capture(model_at(3), 'python')
    q = F(1, 4)
    # Both endpoints are free in the original parent. The chord crosses an atom.
    blocked = _route(((0, q, q), (0, -q, -q)))
    result = topo.get_feature_route_access(parent.feature_id, blocked)
    assert result['status'] == 'unavailable'
    assert result['reason'] == 'blocked_route_segment'
    assert result['intervals'] == []
    path = _route(((0, q, q), (F(1, 4), q, q)))
    with pytest.raises(ArgumentError, match='intervals'):
        topo.get_feature_route_access(parent.feature_id, path, intervals=[(0, 1, 0)])
    with pytest.raises(ValueError, match='segment'):
        topo.get_feature_route_access(parent.feature_id, path, intervals=[(1, 0, 1)])


def test_retraced_segments_keep_their_own_arclength_and_default_intervals():
    topo, _, (parent,), _ = _capture(model_at(3), 'python')
    a, b = (0, F(1, 4), F(1, 4)), (F(1, 8), F(1, 4), F(1, 4))
    result = topo.get_feature_route_access(parent.feature_id, _route((a, b, a)))
    first, second = result['intervals']
    assert first['segment_index'] == 0 and second['segment_index'] == 1
    assert _bounds(first['arc_end']) == _bounds(second['arc_start']) == [F(1, 8)] * 2
    assert _bounds(result['length_intervals']['sampled']) == [F(1, 4)] * 2


def test_route_on_the_hull_reports_an_unavailable_station():
    topo, _, (parent,), _ = _capture(model_at(3), 'python')
    path = _route(((F(-1, 2), F(7, 32), F(1, 4)), (F(-1, 2), F(9, 32), F(1, 4))))
    result = topo.get_feature_route_access(parent.feature_id, path)
    assert result['status'] == 'measured'
    assert all(result['endpoint_opening_ids'])
    (interval,) = result['intervals']
    assert interval['status'] == 'unavailable'
    assert interval['reason'] == 'requires_free_interior_station_on_parent'
    assert _bounds(result['length_intervals']['unresolved']) == [F(1, 16)] * 2
    assert _bounds(result['length_intervals']['no_hull_access']) == [0, 0]

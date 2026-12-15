"""Distinguish graph cycles, physical winding and blocked controls."""

from fractions import Fraction as F

import pytest

from devtools.benchlab import helical_paths as paths
from devtools.benchlab import toroidal_circuit as circuit
from devtools.reference_validator.model import Box, Model, point


def test_nonzero_cycle_beyond_a_stem_and_a_local_cycle():
    # One local triangle, one winding square and an isolated vertex.
    edges = [
        (0, 1, 1),
        (1, 2, 0),
        (2, 3, -1),
        (3, 1, 1),
        (2, 4, 0),
        (4, 5, 0),
        (5, 6, 1),
        (6, 7, 0),
        (7, 4, 0),
    ]
    result = circuit.inventory(range(9), edges)
    assert result['components'] == 2 and result['rank'] == 2
    (loop,) = result['loops']
    assert loop[0] == loop[-1] and len(loop) == 5
    assert set(loop) == {4, 5, 6, 7}
    weights = {(i, j): k for i, j, k in edges} | {(j, i): -k for i, j, k in edges}
    assert sum(weights[i, j] for i, j in zip(loop, loop[1:])) == 1
    with pytest.raises(ValueError):
        circuit.inventory(range(7), edges)


def test_threshold_excludes_all_equal_capacity_edges_and_keeps_isolated_sites():
    # Two eligible rings coexist below 4, including a weaker one at 2.
    edges = [
        (i + k, (i + 1) % 4 + k, int(i == 0), F(d))
        for k, d in [(0, 2), (4, 4)]
        for i in range(4)
    ]
    graph = circuit.Skeleton([F(5)] * 9, edges)
    assert graph.at(F(4))['components'] == 9
    assert len(graph.at(F(1))['loops']) == 2
    bound, path = graph.widest()
    assert bound == 4 and set(path) == {4, 5, 6, 7}
    assert graph.at(bound)['loops'] == []
    with pytest.raises(ValueError):
        circuit.Skeleton([F(5)] * 9, edges[:3]).widest()


def test_circuit_requires_closure_and_has_no_chord_tortuosity():
    model = Model.from_spheres(
        [(0, 0, 0)],
        [F(1, 2)],
        F(1, 4),
        domain=Box(point((-3, -3, -3)), point((3, 3, 3))),
    )
    sites = paths.Sites(model)
    path = list(map(point, [(2, 0, 0), (0, 2, 0), (-2, 0, 0), (0, -2, 0), (2, 0, 0)]))
    with pytest.raises(ValueError):
        sites.measure(path)
    with pytest.raises(ValueError):
        sites.measure(path[:-1], closed=True)
    result = sites.measure(path, closed=True)
    assert result['tortuosity'] is None and result['clear']
    assert result['projection']['crossings'] == 1
    assert sites.measure(path[::-1], closed=True)['projection']['crossings'] == -1


def test_coverage_needs_one_ball_over_each_whole_piece():
    square = Box(point((-1, -1, -1)), point((1, 1, 1)))
    model = Model.from_spheres(
        [(0, 0, -1), (0, 0, 1)], [F(1, 2)] * 2, F(1, 2), domain=square
    )
    assert circuit.cover(model, plane=False) == [None, 0, 1]
    with pytest.raises(ValueError, match='uncovered'):
        circuit.cover(model, plane=True)
    with pytest.raises(ValueError, match='budget'):
        circuit.cover(model, plane=False, budget=1)


def test_reject_unobstructed_axis():
    model = Model.from_spheres(
        [(0, 1, 0)],
        [F(1, 4)],
        F(1, 4),
        domain=Box(point((-2, -2, -2)), point((2, 2, 2))),
    )
    with pytest.raises(ValueError, match='axis'):
        circuit.score(
            paths.Sites(model), [point((-1, 0, 0)), point((1, 0, 0))], [(0, 1)]
        )


def test_closed_loop_meets_contact_between_adjacent_binary64_probes():
    from dataclasses import replace
    from math import inf, nextafter, sqrt

    from devtools.benchlab.asymmetric_chamber import _read
    from devtools.benchlab.centering_study import _path
    from devtools.reference_validator.verify.geometry import segment_is_free

    record = _read(
        circuit.CASE / 'circuit_v1.json.gz',
        'ac5ad99f09aafe7293f87657f59e4dba81ce458f321e8bc6ec0929b227e56e85',
    )
    receipt, (model, high) = circuit.inputs()
    assert record['models'] == [model.digest, high.digest]
    assert record['protocol_sha256'] == circuit.PROTOCOL
    assert record['reference_sha256'] == circuit.REFERENCE
    for profile, row in zip(receipt['profiles'], record['profiles'], strict=True):
        assert row['components'] == profile['reference_regions']
    assert record['strict']['rank'] > 0 and not record['strict']['loops']
    selected = record['selected']
    assert selected['projection']['crossings'] == 1
    assert (
        selected['d2_nm2'] == record['bound']['d2_nm2'] == record['original']['d2_nm2']
    )
    path = _path(selected)
    d2 = F(selected['d2_nm2'])
    r = model.atoms[0].radius
    x = sqrt(float(d2)) - float(r)
    while (F(x) + r) ** 2 >= d2:
        x = nextafter(x, -inf)
    while (F(nextafter(x, inf)) + r) ** 2 < d2:
        x = nextafter(x, inf)
    for probe, expected in [(x, True), (nextafter(x, inf), False)]:
        received = replace(model, probe=F(probe))
        assert (
            all(segment_is_free(received, a, b) for a, b in zip(path, path[1:]))
            is expected
        )

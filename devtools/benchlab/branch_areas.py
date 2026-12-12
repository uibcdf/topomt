"""Test first passage and minimum separating area on the registered chamber meshes."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path

from devtools.benchlab import branch_attachment as branch
from devtools.benchlab import branch_mesh_check as check
from devtools.benchlab import branch_support as support
from devtools.benchlab.crossing_area import inventory
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.graph_boundaries import _cut
from devtools.benchlab.graph_boundary_study import _counts
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.unequal_necks import _bounds
from devtools.reference_validator.verify._interval import _exact, _Interval, _outward
from topomt._ackredit import attributed

ZERO = _exact(0)
ONE = _exact(1)
SCALE = 10**15


def network(graph: dict, patches: dict, seams: dict) -> tuple[dict, dict]:
    """Sum parallel conductances once, using seam overlaps in place of their sides."""
    edges: dict[int, dict] = {v['id']: {} for v in graph['nodes']}
    ocean: dict[int, _Interval] = {}
    for kind, weights in (('patches', patches), ('seams', seams)):
        for record in graph[kind]:
            w = weights[record['id']]
            if w.lower <= 0:
                raise ValueError('Unresolved crossing')
            ids = record['region_ids']
            if record.get('on_hull'):
                (v,) = ids
                ocean[v] = ocean.get(v, ZERO) + w
            elif not record.get('seam_ids'):
                i, j = ids
                edges[i][j] = edges[j][i] = edges[i].get(j, ZERO) + w
    return edges, ocean


def bounds(edges: dict, ocean: dict, center: set, outer: set) -> dict:
    """Enclose first hits by eliminating transient vertices with positive operations.

    Removing v puts conductance w_iv w_vj / degree_v between each
    pair of its neighbors. Returns to i cancel. Save each equation for
    reverse substitution and round new conductances outwards.
    """
    if (
        not center
        or not outer
        or center & outer
        or not (center | outer) <= edges.keys()
    ):
        raise ValueError('Require separate populated targets')
    rows = {}
    boundary = {}
    for v in edges.keys() - center - outer:
        rows[v] = {u: w for u, w in edges[v].items() if u not in center | outer}
        boundary[v] = [
            _sum(w for u, w in edges[v].items() if u in target)
            for target in (center, outer)
        ]
        boundary[v].append(ocean.get(v, ZERO))
    stack = []
    while rows:
        v = min(rows, key=lambda i: (len(rows[i]), i))
        row = rows.pop(v)
        exits = boundary.pop(v)
        degree = _sum(row.values()) + _sum(exits)
        if degree.lower <= 0:
            raise ValueError('Unreachable absorbing boundary')
        stack.append((v, row, exits, degree))
        for i, w in row.items():
            if rows[i].pop(v) != w:
                raise ValueError('Asymmetric conductance')
            boundary[i] = [
                _outward(x + w * y / degree, 128)
                for x, y in zip(boundary[i], exits, strict=True)
            ]
        for i, j in combinations(row, 2):
            updated = rows[i].get(j, ZERO) + row[i] * row[j] / degree
            rows[i][j] = rows[j][i] = _outward(updated, 128)
    solved: dict[int, tuple] = {}
    for v, row, exits, degree in reversed(stack):
        values = []
        for k, x in enumerate(exits):
            p = (x + _sum(w * solved[u][k] for u, w in row.items())) / degree
            values.append(p.clip(Fraction(), Fraction(1)))
        solved[v] = tuple(values)
    return solved


def _integer(value):
    scaled = value * SCALE
    if scaled.denominator != 1:
        raise ArithmeticError('Conductance off the recorded grid')
    return int(scaled)


def _capacities(edges, endpoint):
    return {
        v: Counter({i: _integer(endpoint(w)) for i, w in row.items()})
        for v, row in edges.items()
    }


def cuts(edges: dict, center: set, outer: set, first: set) -> dict:
    """Enclose all three optimum costs by monotonicity in the capacities."""
    limits = []
    for endpoint in (lambda w: w.lower, lambda w: w.upper):
        c = _capacities(edges, endpoint)
        costs = check.study.enumerate_costs(c, center, outer, first)
        for k, a, b in [
            ('free', center, outer),
            ('a', center | first, outer),
            ('b', center, outer | first),
        ]:
            if _cut(c, a, b)['capacity'] != costs[k]:
                raise ArithmeticError(
                    'Separating areas disagree with direct enumeration'
                )
        limits.append(costs)
    values = {
        k: _Interval(*(Fraction(row[k], SCALE) for row in limits))
        for k in ('free', 'a', 'b')
    }
    # A lower cost for a wins the inward assignment.
    return dict(
        preference=branch._preference(values['b'], values['a']),
        **{k: support._record(w) for k, w in values.items()},
    )


def _averages(fields, weights):
    mass = _sum(weights.values())
    values = [
        (_sum(w * fields[v][i] for v, w in weights.items()) / mass).clip(
            Fraction(), Fraction(1)
        )
        for i in range(3)
    ]
    return dict(
        preference=branch._preference(*values[:2]),
        **{k: support._record(p) for k, p in zip(branch.OUTCOMES, values, strict=True)},
    )


def checked_bounds(edges: dict, ocean: dict, center: set, outer: set) -> dict:
    """Bound first hits and check the simultaneous midpoint solution."""
    fields = bounds(edges, ocean, center, outer)

    # The sum of endpoints is twice the midpoint. The common factor
    # cancels from the walk. Check exact rational and sparse solves.
    def doubled(w):
        return w.lower + w.upper

    mid = branch.first_hits(
        _capacities(edges, doubled),
        Counter({i: _integer(doubled(w)) for i, w in ocean.items()}),
        center,
        outer,
    )
    for v, p in fields.items():
        if any(not x.lower <= y <= x.upper for x, y in zip(p, mid[v], strict=True)):
            raise ArithmeticError('Midpoint solve outside the enclosure')
    if all(
        w.lower == w.upper for row in (*edges.values(), ocean) for w in row.values()
    ):
        return {v: tuple(map(_exact, p)) for v, p in mid.items()}
    return fields


def _arm(edges, ocean, arm, count_edges, count_ocean):
    center, first, outer = (
        set(arm['footprints'][k]) for k in ('center', 'first', 'outer')
    )
    starts = {
        int(i): _Interval(*map(Fraction, s['volume_nm3']))
        for i, s in arm['starts'].items()
    }
    baseline = branch.first_hits(count_edges, count_ocean, center, outer)
    if any(
        list(map(str, baseline[int(i)])) != s['hits'] for i, s in arm['starts'].items()
    ):
        raise ArithmeticError('Changed equal-crossing walk')
    for law, result in branch.summarize(baseline, starts).items():
        if law != 'preference' and any(
            not branch._matches(result[k], arm[law][k]) for k in branch.OUTCOMES
        ):
            raise ArithmeticError('Changed launch preparation')

    fields = checked_bounds(edges, ocean, center, outer)
    uniform = _averages(fields, dict.fromkeys(starts, ONE))
    volume = _averages(fields, starts)
    return dict(
        uniform=uniform,
        volume=volume,
        preference=uniform['preference']
        if uniform['preference'] == volume['preference']
        else 'unresolved',
        starts={v: [support._record(x) for x in fields[v]] for v in starts},
        cuts_nm2=cuts(edges, center, outer, first),
    )


@attributed('dfnd', route='benchlab')
def measure(name: str) -> dict:
    """Check the frozen graph before comparing count and area conductances."""
    model, graph, walk = support.receive(name)
    check.verify_launch(walk, check.parent_check())
    patches, seams = inventory(model, graph)
    counts, exits = network(
        graph, dict.fromkeys(patches, ONE), dict.fromkeys(seams, ONE)
    )
    counted = _counts(walk['edges'])
    if counts != {
        i: {j: _exact(w) for j, w in row.items()} for i, row in counted.items()
    } or exits != {int(i): _exact(w) for i, w in walk['ocean'].items()}:
        raise ValueError('Changed passage counts or hull incidence')
    ocean = Counter({int(i): w for i, w in walk['ocean'].items()})

    def rounded(weights):
        return {
            k: _Interval(*map(Fraction, _bounds(v.lower, v.upper)))
            for k, v in weights.items()
        }

    edges, escape = network(graph, rounded(patches), rounded(seams))
    return dict(
        key=walk['open_result_key'],
        patches_nm2={i: support._record(v) for i, v in patches.items()},
        seams_nm2={i: support._record(v) for i, v in seams.items()},
        arms={
            k: _arm(edges, escape, a, counted, ocean) for k, a in walk['arms'].items()
        },
    )


def run() -> dict:
    """Record the five complete inventories and ten comparisons."""
    return dict(
        schema='topomt.benchlab.branch-areas/1',
        protocol_sha256=support.PROTOCOL,
        results_sha256=check.RESULTS,
        cases={k: measure(k) for k in check.results()['cases']},
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    _write(args.output, run())

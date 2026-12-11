"""Compare two-terminal boundaries using only finite DFN crossing counts."""

from collections import Counter
from fractions import Fraction

import networkx as nx  # type: ignore[import-untyped]

from devtools.benchlab.branch_attachment import first_hits
from topomt._ackredit import attributed, scientific_call
from topomt.dfnd._component_graph import _distances

METHODS = ('flood', 'cut', 'current')


def _sides(values):
    return dict(
        a=sorted(v for v, x in values.items() if x > 0),
        b=sorted(v for v, x in values.items() if x < 0),
        tie=sorted(v for v, x in values.items() if x == 0),
    )


def _flood(edges, a, b):
    da, db = _distances(edges, a), _distances(edges, b)
    margin = {v: db[v] - da[v] for v in edges}
    return dict(**_sides(margin), hops_a=da, hops_b=db)


def _capacity(edges, side):
    return sum(n for v in side for u, n in edges[v].items() if u not in side)


def _cut(edges, a, b):
    graph = nx.DiGraph()
    for v, row in edges.items():
        for u, n in row.items():
            graph.add_edge(v, u, capacity=n)
    # Any finite cut costs less than breaking a terminal set.
    protected = 1 + sum(sum(row.values()) for row in edges.values()) // 2
    for v in a:
        graph.add_edge('source', v, capacity=protected)
    for v in b:
        graph.add_edge(v, 'sink', capacity=protected)
    residual = scientific_call(
        'networkx', nx.algorithms.flow.edmonds_karp, graph, 'source', 'sink'
    )
    limit = residual.graph['flow_value']
    # No residual arc can leave the source side of any minimum cut.
    # Forward reachability and reverse reachability therefore give
    # the smallest possible source and sink sides respectively.
    forward: dict[int | str, list] = {v: [] for v in residual}
    backward: dict[int | str, list] = {v: [] for v in residual}
    for i, j, arc in residual.edges(data=True):
        if arc['capacity'] > arc['flow']:
            forward[i].append(j)
            backward[j].append(i)
    left = edges.keys() & _distances(forward, ['source']).keys()
    right = edges.keys() & _distances(backward, ['sink']).keys()
    if not (a <= left and b <= right and left.isdisjoint(right)) or any(
        _capacity(edges, side) != limit for side in (left, right)
    ):
        raise ArithmeticError('Both extreme cuts must match the maximum flow')
    return dict(
        a=sorted(left),
        b=sorted(right),
        tie=sorted(edges.keys() - left - right),
        capacity=limit,
    )


def _current(edges: dict, a: set[int], b: set[int]) -> dict:
    # No ocean shunt. The graph's terminals alone fix the potentials.
    hits = first_hits(edges, Counter(), a, b)
    voltage = {v: fields[0] for v, fields in hits.items()}
    voltage.update(dict.fromkeys(a, Fraction(1)))
    voltage.update(dict.fromkeys(b, Fraction(0)))
    net = dict.fromkeys(edges, Fraction(0))
    links = []
    for v in sorted(edges):
        for u, n in sorted(edges[v].items()):
            if v < u:
                flow = n * (voltage[v] - voltage[u])
                net[v] += flow
                net[u] -= flow
                links.append([v, u, str(flow)])
    total = sum(net[v] for v in a)
    if total <= 0 or any(net[v] for v in hits) or total != -sum(net[v] for v in b):
        raise ArithmeticError('Unbalanced current')
    return dict(
        **_sides({v: 2 * x - 1 for v, x in voltage.items()}),
        voltage={v: str(x) for v, x in voltage.items()},
        links=links,
        total=str(total),
        resistance=str(1 / total),
    )


def _validate(edges, a, b):
    if not a or not b or a & b or not (a | b) <= edges.keys():
        raise ValueError('Require two disjoint nonempty terminal sets')
    for v, row in edges.items():
        for u, n in row.items():
            if v == u or type(n) is not int or n <= 0 or edges.get(u, {}).get(v) != n:
                raise ValueError('Require symmetric positive integer crossing counts')
    if len(_distances(edges, [min(a)])) != len(edges):
        raise ValueError('Require one connected finite graph')


@attributed('dfnd', route='benchlab')
def compare(edges: dict, a: set[int], b: set[int]) -> dict:
    """Compare fronts, minimum cuts and voltages without spatial information."""
    _validate(edges, a, b)
    return dict(
        flood=_flood(edges, a, b), cut=_cut(edges, a, b), current=_current(edges, a, b)
    )


@attributed('dfnd', route='benchlab')
def keep_together(edges: dict, a: set[int], b: set[int], span: set[int]) -> dict:
    """Explore the cost of requiring all span members on one side at a time."""
    _validate(edges, a, b)
    if not span or span & (a | b) or not span <= edges.keys():
        raise ValueError('The span must be distinct from both terminals')
    return dict(
        a=_cut(edges, a | span, b)['capacity'], b=_cut(edges, a, b | span)['capacity']
    )

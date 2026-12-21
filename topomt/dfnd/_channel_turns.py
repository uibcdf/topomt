"""Find turning routes through the strictly free channel center space."""

from collections import defaultdict
from fractions import Fraction as F
from heapq import heappop, heappush
from itertools import combinations, pairwise, product
from math import isqrt

from ._channel_geometry import length_upper, ray, squared, witness
from .core._homogeneous import cartesian, homogeneous, power_numerator
from .core.probe_regions import sub

COST_SCALE = 1 << 36
SCALES = (3, 6)
TURN_CUTS_NM = {'near': F(3, 32), 'far': F(9, 32)}


def _distances(edges, start, sinks):
    costs = {start: 0}
    previous = {}
    queue = [(0, start)]
    while queue:
        cost, u = heappop(queue)
        if cost != costs[u] or u in sinks:
            continue
        for v, length in edges[u]:
            arrival = cost + length
            if v not in costs or arrival < costs[v]:
                costs[v] = arrival
                previous[v] = u
                heappush(queue, (arrival, v))
    return costs, previous


def choose_junction(edges: dict, terminals: list[int]) -> dict:
    """Minimize the maximum terminal-pair detour on a finite physical graph.

    Every edge weight must be a positive length at a common scale. A
    terminal can receive routes but only the start of a search can
    generate outgoing routes. Return all equally ranked interior vertices.
    """
    if len(terminals) != 3 or len(set(terminals)) != 3:
        raise ValueError('Expected three distinct terminal vertices')
    searches = {i: _distances(edges, i, set(terminals) - {i}) for i in terminals}
    all_costs = [costs for costs, _ in searches.values()]
    common = set.intersection(*(set(c) for c in all_costs)) - set(terminals)
    if not common:
        return dict(status='insufficient_routes', centers={})
    pairs = list(combinations(terminals, 2))
    between = {(i, j): searches[i][0][j] for i, j in pairs}

    def score(k):
        lengths = {i: costs[k] for i, (costs, _) in searches.items()}
        excess = max(lengths[i] + lengths[j] - between[i, j] for i, j in pairs)
        return excess, sum(lengths.values())

    minimum = min(map(score, common))
    centers = {}
    for k in sorted(v for v in common if score(v) == minimum):
        paths = {}
        for i, (_, previous) in searches.items():
            u = k
            sequence = [u]
            while u != i:
                u = previous[u]
                sequence.append(u)
            paths[i] = sequence
        centers[k] = paths
    return dict(status='localized', maximum_detour=minimum[0], centers=centers)


def _vertices(geometry, graph, component):
    atlas = geometry.atlas
    original = set(component['region_ids'])
    candidates = {witness(n) for n in graph['nodes'] if n['id'] in original}
    candidates.update(
        witness(p)
        for p in graph['patches']
        if not p['on_hull'] and original.intersection(p['region_ids'])
    )
    power_edges = set()
    for site, faces in geometry.sections.cells.items():
        available = {}
        for h in {p for face in faces for p in face}:
            if power_numerator(h, atlas.xyz[site], atlas.weights[site]) > 0:
                p = tuple(F(x, atlas.scale) for x in cartesian(h))
                if geometry.interior(p):
                    available[h] = p
        candidates.update(available.values())
        for face in faces:
            for a, b in pairwise(face + face[:1]):
                if a in available and b in available:
                    power_edges.add(tuple(sorted((available[a], available[b]))))
    return {p for p in candidates if geometry.interior(p)}, power_edges


def _edge_lengths(geometry, coordinates, native, terminals):
    radius = geometry.probe * max(SCALES)
    offsets = tuple(product((-1, 0, 1), repeat=3))
    bins = defaultdict(list)
    for i, p in enumerate(coordinates):
        bins[tuple(x // radius for x in p)].append(i)
    proposed = native.copy()
    for cell, items in bins.items():
        adjacent = [
            j
            for offset in offsets
            for j in bins.get(
                tuple(a + b for a, b in zip(cell, offset, strict=True)), ()
            )
        ]
        for i in items:
            for j in adjacent:
                if i < j and squared(coordinates[i], coordinates[j]) <= radius**2:
                    proposed.add((i, j))
    points = [homogeneous(geometry.scaled(p)) for p in coordinates]
    for i, j in sorted(proposed):
        a, b = coordinates[i], coordinates[j]
        if (
            i in terminals
            and j in terminals
            and not geometry.interior(ray(a, sub(b, a), F(1, 2)))
        ):
            continue
        if geometry.clear_edge(points[i], points[j]):
            d2 = squared(a, b)
            cost = isqrt((d2.numerator * COST_SCALE**2 - 1) // d2.denominator) + 1
            yield i, j, d2, cost, (i, j) in native


def turning_fits(geometry, graph, component):
    seeds = {geometry.seed(graph, i)[1]: i for i in component['opening_ids']}
    interior, base = _vertices(geometry, graph, component)
    coordinates = sorted(interior | seeds.keys())
    indices = {p: i for i, p in enumerate(coordinates)}
    terminals = {indices[p]: i for p, i in seeds.items()}
    if len(terminals) != len(component['opening_ids']):
        return {}
    native = {tuple(indices[p] for p in pair) for pair in base}
    edges = list(_edge_lengths(geometry, coordinates, native, terminals))
    fits = {}
    for scale in SCALES:
        maximum = (scale * geometry.probe) ** 2
        adjacency = {i: [] for i in range(len(coordinates))}
        for i, j, d2, cost, retained in edges:
            if retained or d2 <= maximum:
                adjacency[i].append((j, cost))
                adjacency[j].append((i, cost))
        result = choose_junction(adjacency, list(terminals))
        for count, (i, paths) in enumerate(result['centers'].items(), 1):
            fits[f'{scale}-{count}'] = dict(
                center=coordinates[i],
                routes={
                    terminals[t]: [coordinates[k] for k in reversed(path)]
                    for t, path in paths.items()
                },
                maximum_detour_nm=str(F(result['maximum_detour'], COST_SCALE)),
            )
    return fits


def _station(path, distance):
    for a, b in pairwise(path):
        direction = sub(b, a)
        length = length_upper(squared(a, b))
        if 0 <= distance < length:
            return ray(a, direction, distance / length), direction
        distance -= length
    return None


def turning_stations(fit, distance):
    cuts = [_station(reversed(path), distance) for path in fit['routes'].values()]
    return None if any(x is None for x in cuts) else cuts

"""Localize a terminal junction on a finite graph of clear physical segments."""

from collections import defaultdict
from fractions import Fraction as F
from heapq import heappop, heappush
from itertools import combinations, pairwise, product
from math import isqrt

from devtools.benchlab import corridor_path as route
from devtools.benchlab.corridor_core import _record
from devtools.benchlab.shape_study import locate
from devtools.benchlab.wall_rays import along
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import _squared
from devtools.reference_validator.verify.polytope import _evaluate, _integer_coordinates
from devtools.reference_validator.verify.power_cells import _edge_clear
from topomt.dfnd.core._homogeneous import cartesian, power_numerator
from topomt.dfnd.core.section_partition import SectionAtlas
from topomt.dfnd.feature_depth import _parent

COST_SCALE = 1 << 36
SCALES = (3, 6)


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


def station(path: list[tuple], distance: F) -> tuple | None:
    """Locate an outward arc-length station and its outgoing segment in nm."""
    if distance <= 0:
        raise ValueError('A cut station needs positive distance from its center')
    distance = F(distance)
    for a, b in pairwise(path):
        length = _sqrt(_squared(a, b), 64).upper
        if 0 <= distance < length:
            v = point([y - x for x, y in zip(a, b, strict=True)])
            return along(a, v, distance / length), v
        distance -= length
    return None


def _interior(p, hull):
    return all(_evaluate(h, p) < 0 for h in hull)


def _vertices(geometry, graph, component, hull):
    atlas = geometry.atlas
    original = set(component['region_ids'])
    candidates = {route._witness(n) for n in graph['nodes'] if n['id'] in original} | {
        route._witness(p)
        for p in graph['patches']
        if not p['on_hull'] and original.intersection(p['region_ids'])
    }
    power_edges = set()
    for site, faces in geometry.cells.items():
        available = {}
        for h in {p for face in faces for p in face}:
            if power_numerator(h, atlas.xyz[site], atlas.weights[site]) > 0:
                p = point([F(x, atlas.scale) for x in cartesian(h)])
                if _interior(p, hull):
                    available[h] = p
        candidates.update(available.values())
        for face in faces:
            for a, b in pairwise(face + face[:1]):
                if a in available and b in available:
                    power_edges.add(tuple(sorted((available[a], available[b]))))
    return {p for p in candidates if _interior(p, hull)}, power_edges


def _edge_lengths(model, coordinates, indices, base, terminals, hull):
    radius = model.probe * max(SCALES)
    offsets = list(product((-1, 0, 1), repeat=3))
    bins = defaultdict(list)
    for i, p in enumerate(coordinates):
        bins[tuple(x // radius for x in p)].append(i)
    native_edges = {tuple(indices[p] for p in pair) for pair in base}
    proposed = native_edges.copy()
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
                if i < j and _squared(coordinates[i], coordinates[j]) <= radius**2:
                    proposed.add((i, j))
    integer = [_integer_coordinates(p) for p in coordinates]
    balls = [
        _integer_coordinates((*a.center, a.radius + model.probe)) for a in model.atoms
    ]
    ends = set(terminals)
    edges = []
    for i, j in sorted(proposed):
        a, b = coordinates[i], coordinates[j]
        if (
            i in ends
            and j in ends
            and not _interior(
                along(a, tuple(y - x for x, y in zip(a, b, strict=True)), F(1, 2)), hull
            )
        ):
            continue
        if not _edge_clear(integer[i], integer[j], balls):
            continue
        d2 = _squared(a, b)
        units = isqrt((d2.numerator * COST_SCALE**2 - 1) // d2.denominator) + 1
        edges.append((i, j, d2, units, (i, j) in native_edges))
    return edges


def localize_turns(model: Model, data, feature) -> dict:
    """Propose a center by physical paths that can turn before entering the core.

    Builds the proposed roadmap from native geometry only. The caller
    owns the independent validation of terminals and cut topology.
    All paths stay in the open hull apart from their own mouth seed.
    """
    graph, component = _parent(data, feature)
    openings = component['opening_ids']
    context = dict(
        opening_ids=openings,
        result_key=data.dfn.parameters['result_key'],
        model_sha256=model.digest,
    )
    if len(openings) != 3:
        return dict(context, status='requires_three_openings', scales={})
    seeds = {
        oid: route._witness(graph['patches'][route._terminal(model, graph, oid)])
        for oid in openings
    }
    for oid, p in seeds.items():
        hit = locate(data, p)
        if hit['component_id'] != component['id'] or route._opening(graph, hit) != oid:
            raise ArithmeticError('The seed is outside the identified opening')
    geometry = SectionAtlas(data.network, data.dfn.query.probe_radius)
    hull = domain_planes(model)
    interior, base = _vertices(geometry, graph, component, hull)
    coordinates = sorted(interior | set(seeds.values()))
    indices = {p: i for i, p in enumerate(coordinates)}
    terminal_by_id = {indices[p]: i for i, p in seeds.items()}
    edges = _edge_lengths(model, coordinates, indices, base, terminal_by_id, hull)
    summary = {}
    for n in SCALES:
        maximum = (n * model.probe) ** 2
        valid: dict[int, list[tuple[int, int]]] = {
            i: [] for i in range(len(coordinates))
        }
        for i, j, d2, cost, native in edges:
            if native or d2 <= maximum:
                valid[i].append((j, cost))
                valid[j].append((i, cost))
        result = choose_junction(valid, list(terminal_by_id))
        found = []
        for i, ways in result['centers'].items():
            p = coordinates[i]
            if locate(data, p)['component_id'] != component['id']:
                raise ArithmeticError(
                    'A geometric route reaches a different native owner'
                )
            routes = {
                terminal_by_id[t]: route.measure(
                    model, [coordinates[k] for k in reversed(path)]
                )
                for t, path in ways.items()
            }
            if not all(row['clear'] for row in routes.values()):
                raise ArithmeticError(
                    'An accepted roadmap route fails segment validation'
                )
            found.append(dict(center_nm=_record(p), routes=routes))
        summary[str(n)] = dict(
            status=result['status'],
            centers=found,
            max_detour_nm=str(F(result['maximum_detour'], COST_SCALE))
            if found
            else None,
            active_edges=sum(map(len, valid.values())) // 2,
            chord_budget_nm=str(n * model.probe),
        )
    return dict(
        context,
        scales=summary,
        seeds_nm={j: _record(p) for j, p in seeds.items()},
        roadmap_vertices=len(coordinates),
        available_edges=len(edges),
        status='localized'
        if any(r['centers'] for r in summary.values())
        else 'insufficient_routes',
    )

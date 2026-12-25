"""Exact incidence topology of a covered planar footprint."""

import json
from collections import defaultdict
from dataclasses import replace
from fractions import Fraction as F
from itertools import pairwise

from topomt._ackredit import _payload, operation
from topomt.topography.interface_support import (
    PolygonNM,
    ProjectedFootprintBoundaries,
    ProjectedFootprintHole,
    ProjectedFootprintTopology,
)

from .core.probe_regions import Partition, cross, sub


def _incidence(polygons):
    vertices = sorted({point for polygon in polygons for point in polygon})
    at_vertex: dict[tuple, set[int]] = defaultdict(set)
    along_edge: dict[tuple, dict[int, bool]] = defaultdict(dict)
    for owner, polygon in enumerate(polygons):
        for a, b in pairwise(polygon + polygon[:1]):
            lo, hi = sorted((a, b))
            direction = sub(hi, lo)
            # In a subdivision with disjoint interiors, boundary
            # intersections are shared edges or vertices. Splitting each
            # segment at all incident vertices resolves T junctions.
            split = [
                p
                for p in vertices
                if lo <= p <= hi and not any(cross(direction, sub(p, lo)))
            ]
            for p in split:
                at_vertex[p].add(owner)
            for edge in pairwise(split):
                along_edge[edge][owner] = a == lo
    for owners in along_edge.values():
        if len(owners) > 2 or (len(owners) == 2 and len(set(owners.values())) == 1):
            raise ArithmeticError(
                'The projected subdivision has inconsistent edge incidence.'
            )
    return at_vertex, along_edge


def _components(count, incidence):
    partition = Partition(range(count))
    for owners in incidence.values():
        for a, b in pairwise(sorted(owners)):
            partition.join(a, b)
    return tuple(sorted(tuple(part) for part in partition.groups()))


def _hole_count(number_of_parts, vertices, edges, closed_count):
    euler = len(vertices) - len(edges) + number_of_parts
    holes = closed_count - euler
    if holes < 0:
        raise ArithmeticError(
            'The projected footprint has inconsistent planar incidence.'
        )
    return holes


def _footprint_topology(polygons: tuple[PolygonNM, ...]) -> ProjectedFootprintTopology:
    with operation(
        'component_analysis',
        target='topomt.ProjectedInterfaceAssessment.get_footprint_topology',
    ) as state:
        vertices, edges = _incidence(polygons)
        closed = _components(len(polygons), vertices)
        area = _components(len(polygons), edges)
        holes = _hole_count(len(polygons), vertices, edges, len(closed))
        report = ProjectedFootprintTopology(closed, area, holes)
        state['result'] = report
    return replace(report, attribution_json=json.dumps(_payload(state), sort_keys=True))


def _angle_key(origin, end, axes):
    i, j = axes
    x, y = end[i] - origin[i], end[j] - origin[j]
    # Within each half-plane this rational coordinate increases with
    # counterclockwise angle. The sign and order remain exact at a pinch.
    half = int(y < 0 or (y == 0 and x < 0))
    return half, F(x if half else -x, abs(x) + abs(y))


def _boundary_walks(edges, axes):
    rays = defaultdict(list)
    for (lo, hi), owners in edges.items():
        if len(owners) == 1:
            start, end = (lo, hi) if next(iter(owners.values())) else (hi, lo)
            rays[start].append((end, True))
            rays[end].append((start, False))
    successor = {}
    for point, incidence in rays.items():
        ordered = sorted(incidence, key=lambda item: _angle_key(point, item[0], axes))
        for (start, outgoing), (end, follows_out) in pairwise(ordered + ordered[:1]):
            if outgoing:
                continue
            # Sweep from the reversed incoming ray through the sector
            # to its left, which is the complement of the incoming edge.
            if not follows_out:
                raise ArithmeticError('The projected boundary rays do not alternate.')
            successor[(start, point)] = (point, end)
    walks = []
    for initial in sorted(successor):
        if initial not in successor:
            continue
        walk = []
        edge = initial
        while True:
            walk.append(edge[0])
            edge = successor.pop(edge)
            if edge == initial:
                break
        walks.append(tuple(walk))
    return tuple(walks)


def _signed_twice_area(walk, axes):
    i, j = axes
    return sum(a[i] * b[j] - a[j] * b[i] for a, b in pairwise(walk + walk[:1]))


def _contains(walk, point, axes):
    i, j = axes
    winding = 0
    for a, b in pairwise(walk + walk[:1]):
        turn = (b[i] - a[i]) * (point[j] - a[j]) - (b[j] - a[j]) * (point[i] - a[i])
        if a[j] <= point[j] < b[j] and turn > 0:
            winding += 1
        elif b[j] <= point[j] < a[j] and turn < 0:
            winding -= 1
    return winding != 0


def _holes(walks, axes):
    areas = {walk: _signed_twice_area(walk, axes) for walk in walks}
    if not all(areas.values()):
        raise ArithmeticError('A projected boundary walk has zero signed area.')
    bounded = {walk: [] for walk, area in areas.items() if area < 0}
    for walk, area in areas.items():
        if area < 0:
            continue
        # A midpoint of an atomic boundary segment stays away from
        # contacts with another walk, which can only share vertices.
        witness = tuple((a + b) / 2 for a, b in zip(walk[0], walk[1], strict=True))
        parents = [outer for outer in bounded if _contains(outer, witness, axes)]
        if parents:
            bounded[min(parents, key=lambda outer: abs(areas[outer]))].append(walk)
    return tuple(
        ProjectedFootprintHole(walk, tuple(islands))
        for walk, islands in bounded.items()
    )


def _footprint_boundaries(
    polygons: tuple[PolygonNM, ...], normal: tuple[int, int, int]
) -> ProjectedFootprintBoundaries:
    with operation(
        'component_analysis',
        target='topomt.ProjectedInterfaceAssessment.get_footprint_boundaries',
    ) as state:
        omit = max(range(3), key=lambda i: abs(normal[i]))
        axes = tuple(i for i in range(3) if i != omit)
        vertices, edges = _incidence(polygons)
        walks = _boundary_walks(edges, axes)
        holes = _holes(walks, axes)
        count = _hole_count(
            len(polygons), vertices, edges, len(_components(len(polygons), vertices))
        )
        if len(holes) != count:
            raise ArithmeticError(
                'Projected boundary walks disagree with the Euler hole count.'
            )
        report = ProjectedFootprintBoundaries(walks, holes)
        state['result'] = report
    return replace(report, attribution_json=json.dumps(_payload(state), sort_keys=True))

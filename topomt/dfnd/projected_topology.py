"""Exact incidence topology of a covered planar footprint."""

import json
from collections import defaultdict
from dataclasses import replace
from itertools import pairwise

from topomt._ackredit import _payload, operation
from topomt.topography.interface_support import PolygonNM, ProjectedFootprintTopology

from .core.probe_regions import Partition, cross, sub


def _incidence(polygons):
    vertices = sorted({point for polygon in polygons for point in polygon})
    at_vertex: dict[tuple, set[int]] = defaultdict(set)
    along_edge: dict[tuple, set[int]] = defaultdict(set)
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
                along_edge[edge].add(owner)
    return at_vertex, along_edge


def _components(count, incidence):
    partition = Partition(range(count))
    for owners in incidence.values():
        for a, b in pairwise(sorted(owners)):
            partition.join(a, b)
    return tuple(sorted(tuple(part) for part in partition.groups()))


def _footprint_topology(polygons: tuple[PolygonNM, ...]) -> ProjectedFootprintTopology:
    with operation(
        'component_analysis',
        target='topomt.ProjectedInterfaceAssessment.get_footprint_topology',
    ) as state:
        vertices, edges = _incidence(polygons)
        if any(len(owners) > 2 for owners in edges.values()):
            raise ArithmeticError('A planar subdivision edge has more than two owners.')
        closed = _components(len(polygons), vertices)
        area = _components(len(polygons), edges)
        euler = len(vertices) - len(edges) + len(polygons)
        holes = len(closed) - euler
        if holes < 0:
            raise ArithmeticError(
                'The projected footprint has inconsistent planar incidence.'
            )
        report = ProjectedFootprintTopology(closed, area, holes)
        state['result'] = report
    return replace(report, attribution_json=json.dumps(_payload(state), sort_keys=True))

"""Slice independently verified 3D power cells to check in-plane escape."""

from itertools import pairwise

from devtools.reference_validator.model import Model, decode_point, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.context import CheckedTopology
from devtools.reference_validator.verify.geometry import contains
from devtools.reference_validator.verify.polytope import (
    _dot,
    _face_order,
    _integer_coordinates,
)
from devtools.reference_validator.verify.power_cells import _edge_clear, _parts


def _intersections(vertices, edges, heights):
    # Retain the original edge to identify the 3D owner of each new vertex.
    hits: dict[tuple, tuple] = {p: (p,) for p in vertices if not heights[p]}
    for i, j in edges:
        a, b = vertices[i], vertices[j]
        u, v = heights[a], heights[b]
        if u * v < 0:
            hits[
                point([(u * y - v * x) / (u - v) for x, y in zip(a, b, strict=True)])
            ] = (a, b)
    return hits


class CheckedCut:
    """Free vertices, their section connectivity and physical 3D owners."""

    def __init__(self, solver, origin, normal, offset, vertices, edges):
        self.solver = solver
        self.p, self.n = origin, normal
        self.offset = offset
        labels = sorted(vertices)
        index = {p: i for i, p in enumerate(labels)}
        groups = _parts(
            list(range(len(labels))), [(index[a], index[b]) for a, b in edges]
        )
        self.parts = []
        self.groups = []
        for group in groups:
            points = [labels[i] for i in group]
            (region,) = {vertices[p][0] for p in points}
            patches = sorted(
                {vertices[p][1] for p in points if vertices[p][1] is not None}
            )
            self.parts.append(
                dict(
                    region=region,
                    openings=patches,
                    witness_nm=list(map(str, points[0])),
                )
            )
            self.groups.append([_integer_coordinates(p) for p in points])

    def locate(self, position: tuple) -> int:
        """Return the unique section piece of a strictly free planar point."""
        p = point(position)
        if _dot(self.n, p) != self.offset or not contains(self.solver.model.domain, p):
            raise ValueError('Point outside the section')
        # At least one vertex of the containing cell is visible along a
        # supporting direction. Any other visible vertex must agree.
        q = _integer_coordinates(p)
        (owner,) = [
            i
            for i, g in enumerate(self.groups)
            if any(_edge_clear(q, v, self.solver.balls) for v in g)
        ]
        return owner


class CellSections:
    """Reuse one verified power-cell proof for a series of exact planar cuts."""

    def __init__(self, model: Model, proof: dict):
        self.checker = CheckedTopology(model, proof)
        checked = self.checker.result
        self.model = model
        self.planes = domain_planes(model)
        self.balls = [
            _integer_coordinates((*a.center, a.radius + model.probe))
            for a in model.atoms
        ]
        nodes = [decode_point(v) for v in checked['nodes']]
        self.regions = {
            nodes[i]: r['region_id'] for r in checked['regions'] for i in r['node_ids']
        }
        self.outlets = {
            nodes[i]: r['patch_id']
            for r in checked['boundary_patches']
            for i in r['node_ids']
        }
        self.cells = [
            ([decode_point(v) for v in c['vertices']], tuple(map(tuple, c['edges'])))
            for c in proof['cells']
        ]
        self.vertices = {v for vertices, _ in self.cells for v in vertices}

    def _label(self, q, parents):
        # A free point on a checked edge can reach at least one free
        # endpoint. At a hull point the full parent edge lies on the hull.
        xyz, d = q
        boundary = any(_dot(h[:3], xyz) == h[3] * d for h in self.planes)
        owners = {
            (self.regions[p], self.outlets[p] if boundary else None)
            for p in parents
            if p in self.regions and _edge_clear(q, _integer_coordinates(p), self.balls)
        }
        (owner,) = owners
        return owner

    def cut(self, origin: tuple, normal: tuple) -> CheckedCut:
        """Reconstruct the planar free skeleton from the clipped 3D cells."""
        if not any(normal):
            raise ValueError('Zero section normal')
        n = point(normal)
        offset = _dot(n, point(origin))
        heights = {p: _dot(n, p) - offset for p in self.vertices}
        if not min(heights.values()) < 0 < max(heights.values()):
            raise ValueError('Expected a plane through the interior')
        vertices = {}
        edges = set()
        checked = {}
        for points, links in self.cells:
            hits = _intersections(points, links, heights)
            if not hits:
                continue
            polygon = tuple(hits)
            for p, parents in hits.items():
                if p in checked:
                    continue
                q = _integer_coordinates(p)
                checked[p] = q
                if _edge_clear(q, q, self.balls):
                    vertices[p] = self._label(q, parents)
            if len(polygon) < 2:
                continue
            order = _face_order(polygon, list(range(len(polygon))), normal)
            for i, j in pairwise(order + order[:1]):
                a, b = polygon[i], polygon[j]
                if (
                    a in vertices
                    and b in vertices
                    and _edge_clear(checked[a], checked[b], self.balls)
                ):
                    edges.add((min(a, b), max(a, b)))
        return CheckedCut(self, point(origin), n, offset, vertices, edges)

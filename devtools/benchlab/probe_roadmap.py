"""Cartesian path proposals with exact all-atom and inside-hull verification."""

from fractions import Fraction as F
from itertools import pairwise
from math import prod

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import ConvexHull, cKDTree

from devtools.benchlab.folded_course_transfer import triangle_distance2
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify.polytope import (
    _cross,
    _det,
    _dot,
    _integer_coordinates,
)
from devtools.reference_validator.verify.power_cells import _edge_clear


def _delta(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def crosses_triangle(start, end, triangle) -> bool:
    """Detect closed-triangle contacts, conservatively rejecting coplanar overlaps."""
    for axis in range(3):
        values = [p[axis] for p in triangle]
        if min(start[axis], end[axis]) > max(values) or max(
            start[axis], end[axis]
        ) < min(values):
            return False
    a, b, c = triangle
    normal = _cross(_delta(b, a), _delta(c, a))
    u = _dot(normal, _delta(start, a))
    v = _dot(normal, _delta(end, a))
    if u == v:
        return u == 0
    fraction = u / (u - v)
    if not 0 <= fraction <= 1:
        return False
    intersection = point(
        [x + fraction * (y - x) for x, y in zip(start, end, strict=True)]
    )
    return triangle_distance2(intersection, *triangle) == 0


class ProbeRoadmap:
    """Propose paths on a bounded lattice independently of both detector graphs."""

    def __init__(self, model: Model, spacing: F):
        self.spacing = spacing
        self.centers = tuple(atom.center for atom in model.atoms)
        self.balls = [
            _integer_coordinates((*atom.center, atom.radius + model.probe))
            for atom in model.atoms
        ]
        self.centroid = point(
            [sum(axis) / len(self.centers) for axis in zip(*self.centers, strict=True)]
        )
        centers = np.array(self.centers, dtype=float)
        hull = ConvexHull(centers)
        self.fans = [
            tuple(_delta(self.centers[int(i)], self.centroid) for i in row)
            for row in hull.simplices
        ]
        # A positive weight for the centroid proves strict interior membership.
        fans_nm = np.array(self.fans, dtype=float)
        self.fan_inv = np.linalg.inv(fans_nm.transpose(0, 2, 1))
        self.fan_determinants = [_det(*edges) for edges in self.fans]

        lower = np.ceil(centers.min(axis=0) / float(spacing)).astype(int)
        upper = np.floor(centers.max(axis=0) / float(spacing)).astype(int)
        shape = tuple(upper - lower + 1)
        if prod(shape) > 700_000:
            raise ValueError('Cartesian search exceeds the registered lattice budget')
        grid = np.indices(shape).reshape(3, -1).T + lower
        vertices = grid * float(spacing)
        inside = np.ones(len(grid), dtype=bool)
        for a, b, c, d in hull.equations:
            inside &= (
                a * vertices[:, 0] + b * vertices[:, 1] + c * vertices[:, 2] + d
                < -1e-12
            )
        grid = grid[inside]
        vertices = vertices[inside]

        radii = np.array([float(atom.radius + model.probe) for atom in model.atoms])
        groups = [(cKDTree(centers[radii == r]), r) for r in sorted(set(radii))]

        def free(positions):
            return np.logical_and.reduce(
                [tree.query(positions)[0] > r + 1e-6 for tree, r in groups]
            )

        available = free(vertices)
        self.vertices = vertices[available]
        self.grid = grid[available]
        self.tree = cKDTree(self.vertices)
        pairs = self.tree.query_pairs(float(spacing) * 1.74, output_type='ndarray')
        midpoints = self.vertices[pairs].mean(axis=1)
        self.pairs = pairs[free(midpoints)]

    def inside(self, position) -> bool:
        """Certify a positive barycentric weight on the centroid in a source fan."""
        rhs = _delta(position, self.centroid)
        weights = self.fan_inv @ np.asarray(rhs, dtype=float)
        score = np.minimum(weights.min(axis=1), 1.0 - weights.sum(axis=1))
        for index in np.argsort(-score, kind='stable'):
            u, v, w = self.fans[index]
            det = self.fan_determinants[index]
            exact = (
                _det(rhs, v, w) / det,
                _det(u, rhs, w) / det,
                _det(u, v, rhs) / det,
            )
            if min(exact) >= 0 and sum(exact) < 1:
                return True
        return False

    def path(self, start, end, *, avoid=()):
        """Return a certified polyline, or leave the question unresolved."""
        if not self.inside(start) or not self.inside(end):
            raise ValueError(
                'An interior route terminal lies outside the exact source hull'
            )

        def valid(a, b):
            return (
                not any(crosses_triangle(a, b, triangle) for triangle in avoid)
                and _edge_clear(
                    _integer_coordinates(a), _integer_coordinates(b), self.balls
                )
                and self.inside(a)
                and self.inside(b)
            )

        if valid(start, end):
            return [start, end]
        vertices = np.vstack(
            [self.vertices, tuple(map(float, start)), tuple(map(float, end))]
        )
        first, last = len(vertices) - 2, len(vertices) - 1
        pairs = [self.pairs]
        for terminal in (first, last):
            near = sorted(
                self.tree.query_ball_point(
                    vertices[terminal], 2.6 * float(self.spacing)
                )
            )
            pairs.append(
                np.asarray([(i, terminal) for i in near], dtype=int).reshape(-1, 2)
            )
        candidate = np.concatenate(pairs)
        costs = np.linalg.norm(
            vertices[candidate[:, 0]] - vertices[candidate[:, 1]], axis=1
        )
        active = np.ones(len(candidate), dtype=bool)
        ids = {tuple(pair): index for index, pair in enumerate(candidate)}
        points = {first: start, last: end}

        def position(i):
            if i not in points:
                points[i] = point([int(k) * self.spacing for k in self.grid[i]])
            return points[i]

        for _ in range(64):
            rows, cols = candidate[active].T
            graph = coo_matrix(
                (np.maximum(costs[active], 1e-12), (rows, cols)),
                shape=(len(vertices), len(vertices)),
            ).tocsr()
            distance, previous = dijkstra(
                graph, directed=False, indices=first, return_predecessors=True
            )
            if not np.isfinite(distance[last]):
                return None
            route = [last]
            while route[-1] != first:
                route.append(int(previous[route[-1]]))
            route.reverse()
            rejected = [
                ids[min(a, b), max(a, b)]
                for a, b in pairwise(route)
                if not valid(position(a), position(b))
            ]
            if not rejected:
                result = [start]
                i = 0
                while i < len(route) - 1:
                    i, end_point = next(
                        (j, position(route[j]))
                        for j in range(len(route) - 1, i, -1)
                        if valid(result[-1], position(route[j]))
                    )
                    result.append(end_point)
                return result
            active[rejected] = False
        return None

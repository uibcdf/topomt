"""Test probe connectivity on a fixed hull and inside selected tetrahedra.

The reference reader supplies the checked power cells. Intersecting them
with another conforming tetrahedral complex changes the reporting boundary
while preserving all atomic exclusions. This module reads no DFND geometry.
"""

from collections import Counter, defaultdict
from dataclasses import replace
from fractions import Fraction
from itertools import combinations

import numpy as np

from devtools.reference_validator.hull_model import HullLimits
from devtools.reference_validator.model import Model, Tetrahedron, decode_point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify.geometry import _squared
from devtools.reference_validator.verify.polytope import (
    _dot,
    _integer_coordinates,
    _vertices,
)
from devtools.reference_validator.verify.power_cells import (
    _edge_clear,
    _geometric_edges,
    _parts,
)


def _balls(model):
    return [
        _integer_coordinates((*a.center, a.radius + model.probe)) for a in model.atoms
    ]


def _height(plane, scaled):
    xyz, denominator = scaled
    return _dot(plane, xyz) - plane[3] * denominator


def cover_triangle(model: Model, triangle: tuple, probe: Fraction) -> int:
    """Certify a fully excluded triangle at a smaller probe by convexity.

    Every leaf must fit in one expanded ball. Limiting the candidate
    list and recursion depth can only lead to an inconclusive attempt.
    """
    if not 0 <= probe < model.probe:
        raise ValueError('Expected a smaller nonnegative probe')
    centers = {a.source_id: a.center for a in model.atoms}
    vertices = [centers[i] for i in triangle]
    center = tuple(sum(xs) / 3 for xs in zip(*vertices, strict=True))
    nearby = sorted(model.atoms, key=lambda a: _squared(a.center, center))[:16]
    balls = [(a.center, (a.radius + probe) ** 2) for a in nearby]

    def visit(tri, depth):
        a, b, c = tri
        if any(all(_squared(x, v) <= r2 for v in (a, b, c)) for x, r2 in balls):
            return 1
        if not depth:
            raise ValueError('No complete triangle cover within budget')
        d, e, f = [
            tuple((i + j) / 2 for i, j in zip(u, v, strict=True))
            for u, v in ((a, b), (b, c), (c, a))
        ]
        return sum(
            visit(t, depth - 1) for t in ((a, d, f), (b, e, d), (c, f, e), (d, e, f))
        )

    return visit(vertices, 6)


class ReferenceMap:
    """Locate a point by a verified bridge to a checked reference vertex."""

    def __init__(self, model: Model, checked: dict):
        self.balls = _balls(model)
        self.planes = domain_planes(model)
        vertices = [decode_point(row) for row in checked['nodes']]
        self.xyz = np.array(vertices, dtype=float)
        self.vertices = list(map(_integer_coordinates, vertices))
        self.regions = {
            i: r['region_id'] for r in checked['regions'] for i in r['node_ids']
        }
        self.exits = {
            i: p['patch_id'] for p in checked['boundary_patches'] for i in p['node_ids']
        }

    def locate(
        self, position: tuple, *, surface: bool = False
    ) -> tuple[str, str | None, int]:
        """Return reference identities only after an exact all-atom segment test."""
        p = _integer_coordinates(position)
        signs = [_height(f, p) for f in self.planes]
        faces = [f for f, s in zip(self.planes, signs, strict=True) if s == 0]
        if max(signs) > 0 or (surface and not faces):
            raise ValueError('Point is outside the requested hull or surface')
        # Floating distances choose the search order only. Two endpoints on
        # a common supporting plane keep their whole segment on the hull.
        order = np.argsort(
            np.sum((self.xyz - np.array(position, dtype=float)) ** 2, axis=1),
            kind='stable',
        )
        for index in order:
            i = int(index)
            v = self.vertices[i]
            if surface and not any(_height(f, v) == 0 for f in faces):
                continue
            if _edge_clear(p, v, self.balls):
                return self.regions[i], self.exits[i] if surface else None, i
        raise ValueError('No certified free bridge to a reference vertex')


def boundaries(model: Model, carriers: list) -> list:
    """Verify common faces, returning the exterior triangles of each carrier."""
    # The largest local boundary in the matched panel is the 82-cell
    # streptavidin pocket. Pairwise face checks are quadratic.
    if not 1 <= len(carriers) <= 82:
        raise ValueError('Expected a bounded carrier complex')
    centers = {a.source_id: a.center for a in model.atoms}
    rows = []
    counts: Counter = Counter()
    for ids in carriers:
        ids = tuple(sorted(ids))
        domain = Tetrahedron(tuple(centers[i] for i in ids))
        planes = domain_planes(replace(model, domain=domain))
        scaled = [_integer_coordinates(x) for x in domain.vertices]
        faces = {
            plane: tuple(
                i for i, x in zip(ids, scaled, strict=True) if not _height(plane, x)
            )
            for plane in planes
        }
        counts.update(faces.values())
        rows.append((ids, planes, faces, scaled))
    # An intersection can contain only the shared simplex. This also
    # rejects overlapping interiors and mismatched face subdivisions.
    for (a, pa, _, _), (b, pb, _, _) in combinations(rows, 2):
        common = {centers[i] for i in set(a) & set(b)}
        if a == b or set(_vertices(pa + pb, HullLimits())) != common:
            raise ValueError('Carriers do not meet in a single common simplex')
    return [
        (planes, {p: f for p, f in faces.items() if counts[f] == 1}, scaled)
        for _, planes, faces, scaled in rows
    ]


def restrict(model: Model, cells: list, carriers: list) -> dict:
    """Compute free regions and connected patches of the carrier union boundary.

    The caller supplies the complete cell list returned by the topology
    reader on this model. A cell without free vertices is wholly covered
    by one convex ball. Each remaining intersection is a convex polytope
    with the same minimizing owner. Glue its strict free skeleton by
    rational vertex equality, retaining boundary edges in a separate graph.
    """
    balls = _balls(model)
    vertices: dict = {}
    edges = set()
    surface = defaultdict(set)
    links = set()
    candidates = [
        (c['support_planes'], list(map(_integer_coordinates, c['vertices'])))
        for c in cells
        if c['free_vertices']
    ]
    budget = HullLimits(max_facets=52)
    for planes, outer, corners in boundaries(model, carriers):
        for support, points in candidates:
            if any(all(_height(f, v) > 0 for v in points) for f in planes):
                continue
            if any(all(_height(f, v) > 0 for v in corners) for f in support):
                continue
            cuts = (*planes, *support)
            local = _vertices(cuts, budget)
            if not local:
                continue
            scaled = list(map(_integer_coordinates, local))
            ids = {}
            faces = {}
            for i, v in enumerate(scaled):
                if not _edge_clear(v, v, balls):
                    continue
                ids[i] = vertices.setdefault(local[i], len(vertices))
                faces[i] = {face for f, face in outer.items() if _height(f, v) == 0}
                if faces[i]:
                    surface[ids[i]].update(faces[i])
            for i, j in _geometric_edges(scaled, cuts):
                if i in ids and j in ids and _edge_clear(scaled[i], scaled[j], balls):
                    pair = (ids[i], ids[j])
                    edges.add(pair)
                    if faces[i] & faces[j]:
                        links.add(pair)
    positions = list(vertices)
    regions = _parts(list(range(len(vertices))), sorted(edges))
    owner = {i: k for k, group in enumerate(regions) for i in group}
    openings = []
    for group in _parts(sorted(surface), sorted(links)):
        (region,) = {owner[i] for i in group}
        openings.append(
            dict(region=region, faces=sorted(set.union(*(surface[i] for i in group))))
        )
    return dict(regions=[positions[g[0]] for g in regions], openings=openings)

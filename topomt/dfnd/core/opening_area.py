"""Bound the free area belonging to each connected patch of one hull face."""

from fractions import Fraction as F
from math import ceil, floor

from .mesh_seams import _area
from .probe_regions import _cap, cross, dot, sub
from .region_volume import _SCALE, _add_vector, _atan_root, _root, _scaled


def _primitive(q, a, s2, disk2):
    """Bound the primitive on the positive branch of the edge coordinate."""
    if not q:
        return F(0), F(0)
    lo, hi = _root(q * s2 / (a * a))
    if disk2:
        low, high = _atan_root(q / s2)
        lo -= disk2 * high
        hi -= disk2 * low
    return F(floor(lo * _SCALE / 2), _SCALE), F(ceil(hi * _SCALE / 2), _SCALE)


def _edge_area(left, right, normal, disk2):
    """Assign each signed flux to the free endpoint along that branch."""
    edge = sub(right, left)
    orientation = dot(cross(left, edge), normal)
    if not orientation:
        return
    a, b = dot(edge, edge), dot(left, edge)
    s2 = orientation**2 / dot(normal, normal)
    cut = max(F(0), a * disk2 - s2)
    origin = _primitive(cut, a, s2, disk2)
    for endpoint, v, sign in ((0, b, -1), (1, b + a, 1)):
        if v * v <= cut:
            continue
        lower, upper = _primitive(v * v, a, s2, disk2)
        lo, hi = lower - origin[1], upper - origin[0]
        if sign * v * orientation < 0:
            lo, hi = -hi, -lo
        yield endpoint, lo, hi


def _patch_areas(atlas, face, support):
    """Integrate each labelled free part of one planar power partition in nm²."""
    corners = tuple(atlas.xyz[i] for i in face)
    return _planar_integrals(atlas, corners, support)[0]


def _moment_weight(v2, a, d):
    if not v2:
        return F(0), F(0)
    return _scaled(_root(v2), (v2 / (3 * a) + d) / (2 * a))


def _edge_first_moment(left, right, normal, radius2):
    """Integrate half the positive power against the outward unit normal."""
    edge = sub(right, left)
    outward = cross(edge, normal)
    a, b = dot(edge, edge), dot(left, edge)
    d = dot(left, left) - b * b / a - radius2
    cut = max(F(0), -a * d)
    base = _moment_weight(cut, a, d)
    unit = _root(F(1) / dot(normal, normal))
    for endpoint, v, sign in ((0, b, -1), (1, b + a, 1)):
        if v * v <= cut:
            continue
        lo, hi = _moment_weight(v * v, a, d)
        values = tuple(x * y for x in (lo - base[1], hi - base[0]) for y in unit)
        yield (
            endpoint,
            outward,
            _scaled((min(values), max(values)), sign if v > 0 else -sign),
        )


def _planar_integrals(atlas, corners, support, *, first=False):
    """Return nm² area and optional Cartesian first moments in nm³."""
    p, q, r = corners[:3]
    normal = cross(sub(q, p), sub(r, p))
    if not any(normal):
        raise ValueError('A planar integral requires a nondegenerate polygon')
    omit = max(range(3), key=lambda i: abs(normal[i]))
    axes = tuple(i for i in range(3) if i != omit)
    bounds = {key: (F(0), F(0)) for key in support.pieces}
    moments = {key: [(F(0), F(0))] * 3 for key in bounds} if first else {}
    covered = set()
    for i, vertices in support.cells.items():
        polygon = _cap(vertices, normal)
        # A bisector coincident with the plane yields identical disks and cells.
        if len(polygon) < 3 or polygon in covered:
            continue
        covered.add(polygon)
        center = atlas.xyz[i]
        relative = {
            v: tuple(F(x, atlas.scale) for x in sub(v, center)) for v in polygon
        }
        # The convex cycle fixes the orientation even for reversed source faces.
        u, v, w = polygon[:3]
        n = cross(sub(v, u), sub(w, u))
        h2 = dot(relative[u], n) ** 2 / dot(n, n)
        radius2 = F(atlas.radii[i], atlas.scale) ** 2
        disk2 = radius2 - h2
        if first:
            projection = dot(relative[u], n) / dot(n, n)
            origin = [
                F(x, atlas.scale) + projection * y
                for x, y in zip(center, n, strict=True)
            ]
        for a, b in zip(polygon, polygon[1:] + polygon[:1], strict=True):
            if a not in support.labels and b not in support.labels:
                continue
            for end, lo, hi in _edge_area(
                relative[a], relative[b], n, max(F(0), disk2)
            ):
                key = support.labels[(a, b)[end]]
                lower, upper = bounds[key]
                bounds[key] = lower + lo, upper + hi
                if first:
                    _add_vector(moments[key], origin, (lo, hi))
            if first:
                for end, direction, weight in _edge_first_moment(
                    relative[a], relative[b], n, radius2
                ):
                    _add_vector(moments[support.labels[(a, b)[end]]], direction, weight)
    if sum(_area(poly, axes) for poly in covered) != _area(corners, axes):
        raise ArithmeticError('Power cells do not cover the planar polygon')
    if any(hi <= 0 for _, hi in bounds.values()):
        raise ArithmeticError('Nonpositive upper area for a strict free patch')
    return bounds, moments

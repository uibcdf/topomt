"""Bound the free area belonging to each connected patch of one hull face."""

from fractions import Fraction as F
from math import ceil, floor

from .mesh_seams import _area
from .probe_regions import _cap, cross, dot, sub
from .region_volume import _SCALE, _atan_root, _root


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
    p, q, r = corners
    normal = cross(sub(q, p), sub(r, p))
    if not any(normal):
        raise ValueError('An opening requires a full triangle')
    omit = max(range(3), key=lambda i: abs(normal[i]))
    axes = tuple(i for i in range(3) if i != omit)
    bounds = {key: (F(0), F(0)) for key in support.pieces}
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
        disk2 = max(F(0), F(atlas.radii[i], atlas.scale) ** 2 - h2)
        for a, b in zip(polygon, polygon[1:] + polygon[:1], strict=True):
            if a not in support.labels and b not in support.labels:
                continue
            for end, lo, hi in _edge_area(relative[a], relative[b], n, disk2):
                key = support.labels[(a, b)[end]]
                lower, upper = bounds[key]
                bounds[key] = lower + lo, upper + hi
    if sum(_area(poly, axes) for poly in covered) != _area(corners, axes):
        raise ArithmeticError('Power cells do not cover the opening triangle')
    if any(hi <= 0 for _, hi in bounds.values()):
        raise ArithmeticError('Nonpositive upper area for a strict free patch')
    return bounds

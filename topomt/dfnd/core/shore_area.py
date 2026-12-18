"""Bound probe coverage on a shared partition of one convex shore.

Coordinates and distances here are in ProbeAtlas lattice units. Source
proofs form a tree. Only target triangles contribute additive measure.
"""

from dataclasses import dataclass
from fractions import Fraction as F
from math import floor, lcm

from .beach import _corners, _distance2
from .probe_regions import _clip, cross, dot, sub
from .region_volume import _root
from .shore_reach import _GRID, _box, _envelope, _projectable, _separated, _separation2


@dataclass(frozen=True)
class _Cloud:
    inner: tuple
    outer: tuple
    children: tuple = ()


def _source(atlas, part, rid, polygon, radius, depth):
    """Bracket one owner's centers, refining the actual clipped power cell."""
    i, original, facets, labels, _ = part
    target, target_box = _projectable(polygon), _box(polygon)

    def owner(x):
        if x in labels:
            return labels[x]
        if atlas.power(x, i) <= 0:
            return None
        # Power cannot decrease along the segment to the radial maximum.
        # Look up the original label even after several clipping steps.
        radial = sub(x, atlas.xyz[i])
        return labels[max(original, key=lambda v: dot(v, radial))]

    def visit(faces, remaining):
        vertices = _corners(faces)
        owners = {x: owner(x) for x in vertices}
        if rid not in owners.values():
            return None
        extent, outer, free = _envelope(atlas, [(i, vertices, faces, owners, ())], rid)
        if _separation2(extent, target_box) >= radius**2 or _separated(
            outer, target, radius**2
        ):
            return None
        inner = _projectable(free)
        axis = max(range(3), key=lambda k: extent[k][1] - extent[k][0])
        lo, hi = extent[axis]
        if not remaining or lo == hi:
            return _Cloud(inner, outer)
        midpoint = F(lo + hi, 2)
        children = []
        for sign in (1, -1):
            normal = tuple(sign if k == axis else 0 for k in range(3))
            child = visit(_clip(faces, (normal, sign * midpoint), True), remaining - 1)
            if child is not None:
                children.append(child)
        if not children:
            return None
        return _Cloud(inner, outer, tuple(children))

    return visit([face for _, face in facets], depth)


def _classify(points, candidates, inside2, radius2):
    """Return True for certain coverage or the remaining possible sources."""
    if candidates is True:
        return True
    pending = []
    for cloud in candidates:
        # A single admissible center must cover all three vertices.
        if any(all(_distance2(x, y) < inside2 for y in points) for x in cloud.inner):
            return True
        if _separated(cloud.outer, points, radius2):
            continue
        if cloud.children:
            child = _classify(points, cloud.children, inside2, radius2)
            if child is True:
                return True
            if not child:
                continue
            cloud = _Cloud(cloud.inner, cloud.outer, child)
        pending.append(cloud)
    return tuple(pending)


def _fan(polygon):
    """Give both orientations the same fan and bisect tied edges consistently."""
    if len(set(polygon)) != len(polygon) or len(polygon) < 3:
        raise ValueError('Expected distinct vertices of a DFND shore')
    start = polygon.index(min(polygon))
    ordered = polygon[start:] + polygon[:start]
    a = ordered[0]
    tail = min(ordered[1:], ordered[:0:-1])
    fan = [(a, b, c) for b, c in zip(tail, tail[1:])]
    normals = [cross(sub(b, a), sub(c, a)) for _, b, c in fan]
    n = tuple(map(sum, zip(*normals)))
    squared = dot(n, n)
    if not squared or any(dot(n, sub(p, a)) for p in polygon):
        raise ValueError('Expected a planar DFND shore of positive area')
    cycle = [a, *tail]
    for u, v in zip(cycle, cycle[1:] + cycle[:1]):
        if any(dot(n, cross(sub(v, u), sub(x, u))) < 0 for x in cycle):
            raise ValueError('Expected a convex DFND shore')
    area2 = F(squared, 4)
    lo, hi = _root(area2)
    total = (lo, lo if lo**2 == area2 else hi)
    parts = [(t, F(dot(n, m), squared)) for t, m in zip(fan, normals) if any(m)]
    if any(w <= 0 for _, w in parts):
        raise ValueError('Inconsistent DFND shore orientation')
    return total, parts


def _halve(triangle):
    i, j = max(
        ((0, 1), (0, 2), (1, 2)),
        key=lambda ij: _distance2(triangle[ij[0]], triangle[ij[1]]),
    )
    mid = tuple((x + y) // 2 for x, y in zip(triangle[i], triangle[j]))
    for k in (i, j):
        yield triangle[:k] + (mid,) + triangle[k + 1 :]


def _integrate(polygon, radius, groups, depth):
    """Bound the four areas on one adaptive subdivision, in lattice units²."""
    total, parts = _fan(polygon)
    # Longest-edge bisections stay exact. Only the projections used by
    # the two sufficient tests are rounded down, on a depth-independent grid.
    scale = lcm(*(x.denominator for p in polygon for x in p)) << depth
    exact = {p: tuple(int(x * scale) for x in p) for p in polygon}
    # The error in each coordinate difference is less than a grid step.
    # Two steps exceed the Euclidean rounding error in three dimensions.
    inside2 = max(0, floor(radius * _GRID) - 2) ** 2
    radius2 = radius**2
    names = ('local', 'remote', 'union', 'overlap')
    lower, upper = [F(0)] * 4, [F(0)] * 4
    leaves = 0
    for tri, weight in parts:
        stack = [(tuple(exact[p] for p in tri), depth, groups)]
        while stack:
            triangle, left, sources = stack.pop()
            points = tuple(tuple(v * _GRID // scale for v in p) for p in triangle)
            states = tuple(_classify(points, g, inside2, radius2) for g in sources)
            if left and any(s and s is not True for s in states):
                stack.extend((child, left - 1, states) for child in _halve(triangle))
                continue
            leaves += 1
            fraction = weight / (1 << (depth - left))
            for counts, (a, b) in (
                (lower, tuple(s is True for s in states)),
                (upper, tuple(map(bool, states))),
            ):
                for k, include in enumerate((a, b, a or b, a and b)):
                    if include:
                        counts[k] += fraction
    return dict(
        total=total,
        leaves=leaves,
        **{
            key: (lo * total[0], hi * total[1])
            for key, lo, hi in zip(names, lower, upper)
        },
    )

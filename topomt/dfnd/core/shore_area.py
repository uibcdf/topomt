"""Bound probe coverage on a shared partition of one convex shore.

Coordinates and distances here are in ProbeAtlas lattice units. Source
proofs form a tree. Only target triangles contribute additive measure.
"""

from fractions import Fraction as F

from .body_sweep import _leaves
from .probe_regions import cross, dot, sub
from .region_volume import _root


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


def _integrate(polygon, radius, groups, depth):
    """Bound the four areas on one adaptive subdivision, in lattice units²."""
    total, parts = _fan(polygon)
    names = ('local', 'remote', 'union', 'overlap')
    lower, upper = [F(0)] * 4, [F(0)] * 4
    leaves = 0
    for tri, weight in parts:
        for _, left, states in _leaves(tri, radius, groups, depth):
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

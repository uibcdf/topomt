"""Shared source enclosures and adaptive targets for probe-body measures."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from math import floor, lcm

from .beach import _corners, _distance2
from .probe_regions import _clip, dot, sub
from .shore_reach import _GRID, _box, _envelope, _projectable, _separated, _separation2


@dataclass(frozen=True)
class _Cloud:
    inner: tuple
    outer: tuple
    children: tuple = ()


def _source(atlas, part, rid, target_vertices, radius, depth):
    """Bracket one owner's centers, refining the actual clipped power cell."""
    i, original, facets, labels, _ = part
    # A whole-component query reuses one tree for many target cells.
    if target_vertices is not None:
        target, target_box = _projectable(target_vertices), _box(target_vertices)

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
        if target_vertices is not None and (
            _separation2(extent, target_box) >= radius**2
            or _separated(outer, target, radius**2)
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
        # A single admissible center must cover every vertex.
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


def _halve(simplex):
    i, j = max(
        combinations(range(len(simplex)), 2),
        key=lambda ij: _distance2(simplex[ij[0]], simplex[ij[1]]),
    )
    mid = tuple((x + y) // 2 for x, y in zip(simplex[i], simplex[j]))
    for k in (i, j):
        yield simplex[:k] + (mid,) + simplex[k + 1 :]


def _leaves(vertices, radius, groups, depth):
    """Partition one triangle or tetrahedron without overlap of interiors."""
    scale = lcm(*(x.denominator for p in vertices for x in p)) << depth
    exact = tuple(tuple(int(x * scale) for x in p) for p in vertices)
    # Bisections stay exact. Rounding the target and source down introduces
    # less than one grid step per coordinate of their difference.
    inside2 = max(0, floor(radius * _GRID) - 2) ** 2
    radius2 = radius**2
    stack = [(exact, depth, groups)]
    while stack:
        simplex, left, sources = stack.pop()
        points = tuple(tuple(v * _GRID // scale for v in p) for p in simplex)
        states = tuple(_classify(points, g, inside2, radius2) for g in sources)
        if left and any(s and s is not True for s in states):
            stack.extend((child, left - 1, states) for child in _halve(simplex))
        else:
            yield points, left, states

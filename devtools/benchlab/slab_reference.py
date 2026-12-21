"""Check slab connectivity using a verified spatial skeleton and two planar cuts."""

from fractions import Fraction as F
from itertools import pairwise

from devtools.benchlab.bend_section_reference import CellSections
from devtools.reference_validator.model import point
from devtools.reference_validator.verify.geometry import contains
from devtools.reference_validator.verify.polytope import _dot, _integer_coordinates
from devtools.reference_validator.verify.power_cells import _edge_clear, _parts


def _interval_fragment(a, b, u, v, lower, upper):
    # Intersect the segment with the two parallel planes in edge coordinates.
    if min(u, v) > upper or max(u, v) < lower:
        return None
    if u == v:
        return a, b

    def clip(t):
        f = (min(upper, max(lower, t)) - u) / (v - u)
        return point([x + f * (y - x) for x, y in zip(a, b, strict=True)])

    return clip(u), clip(v)


def _partition(solver, p, n, w):
    return interval_partition(solver, p, n, -w, w)


def interval_partition(solver, p, n, lower, upper, *, caps=None):
    """Connect clipped original edges with independently verified cap pieces."""
    height = {v: _dot(n, v) - _dot(n, p) for v in solver.vertices}
    ids = {
        _integer_coordinates(v): i
        for i, v in enumerate(
            sorted(v for v in solver.regions if lower <= height[v] <= upper)
        )
    }
    labels = {
        _integer_coordinates(v): {oid}
        for v, oid in solver.outlets.items()
        if lower <= height[v] <= upper
    }
    links: list[tuple[int, int]] = []
    # A clipped polytope edge lies on an original edge or on a cap.
    # On each cap retain a spanning connection within every checked part.
    for level in sorted({lower, upper}):
        if not min(height.values()) < level < max(height.values()):
            continue
        if caps is not None and level in caps:
            plane = caps[level]
        else:
            shift = level / _dot(n, n)
            plane = solver.cut(
                point([a + shift * b for a, b in zip(p, n, strict=True)]), n
            )
        for group, part in zip(plane.groups, plane.parts, strict=True):
            links.extend(pairwise(ids.setdefault(q, len(ids)) for q in group))
            labels.setdefault(group[0], set()).update(part['openings'])
    if lower < upper:
        seen = set()
        for points, edges in solver.cells:
            for i, j in edges:
                a, b = points[i], points[j]
                if (a, b) in seen:
                    continue
                seen.add((a, b))
                ends = _interval_fragment(a, b, height[a], height[b], lower, upper)
                if ends is None:
                    continue
                x, y = map(_integer_coordinates, ends)
                if x != y and _edge_clear(x, y, solver.balls):
                    links.append((ids[x], ids[y]))
    index = list(ids)
    groups = [[index[i] for i in g] for g in _parts(list(range(len(index))), links)]
    return [(g, set().union(*(labels.get(q, set()) for q in g))) for g in groups]


def verify(
    solver: CellSections, stations: dict, n: tuple, w: F, row: dict, patches: dict
) -> None:
    """Compare the complete partition, physical exits and station membership."""
    p = next(iter(stations.values()))
    n = point(n)
    groups = _partition(solver, p, n, w)

    def locate(v):
        if not contains(solver.model.domain, v) or abs(_dot(n, v) - _dot(n, p)) > w:
            raise ValueError('Point outside restricted support')
        q = _integer_coordinates(v)
        (label,) = [
            i
            for i, (g, _) in enumerate(groups)
            if any(_edge_clear(q, a, solver.balls) for a in g)
        ]
        return label

    order = [locate(point(list(map(F, r['point_nm'])))) for r in row['parts']]
    if sorted(order) != list(range(len(groups))):
        raise ValueError('Different slab partition')
    for k, r in zip(order, row['parts'], strict=True):
        if {patches[i] for i in r['openings']} != groups[k][1]:
            raise ValueError('Different physical openings')
    for key, v in stations.items():
        i = locate(v)
        if (
            order[row['stations'][key]] != i
            or {patches[o] for o in row['reachable'][key]} != groups[i][1]
        ):
            raise ValueError('Different station assignment')

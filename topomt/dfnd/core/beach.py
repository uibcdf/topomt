"""Strict probe-body reach on clipped DFND power cells.

Points stay on the rational scale of ProbeAtlas until a decision is
returned. Supporting planes enclose the Euclidean offset of the shore.
Their vertices supply trials, never approximate contact decisions.
"""

from fractions import Fraction as F
from math import isqrt

from ._homogeneous import clear_between_free_ends, homogeneous, power_numerator
from .probe_regions import _clip, along, cross, dot, height, sub


def _distance2(a, b):
    d = sub(a, b)
    return dot(d, d)


def _nearest(x, polygon, normal):
    """Project onto the common polygon, clamping to its closest edge if needed."""
    t = F(dot(normal, sub(x, polygon[0])), dot(normal, normal))
    foot = tuple(a - t * n for a, n in zip(x, normal))
    edges = list(zip(polygon, polygon[1:] + polygon[:1]))
    sides = [dot(normal, cross(sub(b, a), sub(foot, a))) for a, b in edges]
    if min(sides) >= 0 or max(sides) <= 0:
        return foot

    def closest(a, b):
        edge = sub(b, a)
        t = F(dot(sub(x, a), edge), dot(edge, edge))
        return along(a, b, max(0, min(t, 1)))

    return min((closest(a, b) for a, b in edges), key=lambda q: _distance2(x, q))


def _offset(polygon, direction, distance):
    """Round only the support outwards, preserving exact square roots."""
    squared = dot(direction, direction) << 160
    root = isqrt(squared)
    length = F(root + (root * root < squared), 1 << 80)
    return direction, max(dot(direction, x) for x in polygon) + distance * length


def _mean(points):
    return tuple(F(sum(axis), len(points)) for axis in zip(*points))


def _free_step(atlas, start, end):
    """Certify a displacement from a free point, including all bisectors."""
    a, b = homogeneous(end), homogeneous(start)
    return all(
        (power := power_numerator(a, atlas.xyz[i], atlas.weights[i])) > 0
        and clear_between_free_ends(a, b, atlas.xyz[i], power)
        for i in atlas.sites
    )


def _placement(atlas, means, radius, x, q, remote):
    """Produce strict interior witnesses even for a trial close to the offset."""
    wet, polygon, dry = means
    target = q
    if remote is not None:
        # A step toward the polygon may leave the source tetrahedron.
        # Minimize the directional derivative over its four vertices.
        radial = sub(x, q)
        target = min(remote, key=lambda v: dot(radial, v))
    for k in (8, 16, 32, 64, 128):
        step = F(1, 1 << k)
        weight = step**2
        center = along(along(x, target, step), wet, weight)
        beach = along(q, polygon, weight)
        beyond = along(beach, dry, weight)
        if max(_distance2(center, beach), _distance2(center, beyond)) >= radius**2:
            continue
        # x is free in the requested region. The entire perturbation must
        # stay there, including where it crosses a power bisector.
        if _free_step(atlas, x, center):
            return dict(
                status='reached',
                center_nm=atlas.witnesses_nm(center),
                beach_nm=atlas.witnesses_nm(beach),
                past_beach_nm=atlas.witnesses_nm(beyond),
            )
    return None


def _corners(facets):
    return sorted({v for face in facets for v in face})


def _cell_test(atlas, part, rid, polygon, normal, means, radius, max_cuts, remote):
    """Check a single owner, proving negative results by convex clipping."""
    i, vertices, facets, labels, _ = part
    site = atlas.xyz[i]
    original = [face for _, face in facets]

    def belongs(x):
        # The straight segment to the radial maximum stays in the cell.
        # Power cannot decrease along it. Use the original vertex labels.
        radial = sub(x, site)
        v = max(vertices, key=lambda y: dot(radial, y))
        return labels[v] == rid

    directions = []
    clipped = original
    if remote is not None:
        # A different carrier can straddle the plane of the shore.
        directions.append(tuple(-x for x in normal))
        clipped = _clip(original, _offset(polygon, directions[0], radius), True)
    directions.append(normal)
    for step in range(max_cuts + 1):
        if clipped:
            clipped = _clip(clipped, _offset(polygon, directions[-1], radius), True)
        outside = []
        limit = None
        for x in _corners(clipped):
            power = atlas.power(x, i)
            if power < 0 or (power > 0 and not belongs(x)):
                continue
            q = _nearest(x, polygon, normal)
            d2 = _distance2(x, q)
            if power == 0:
                # A blocked extremum establishes equality only if it is
                # approached by a free segment of this very region.
                if d2 == radius**2:
                    for v in vertices:
                        if labels.get(v) == rid and dot(sub(x, site), sub(v, x)) >= 0:
                            limit = dict(
                                limit_nm=atlas.witnesses_nm(x),
                                approach_nm=atlas.witnesses_nm(v),
                            )
                            break
                continue
            pose = _placement(atlas, means, radius, x, q, remote)
            if pose is not None:
                return pose
            outside.append((d2, x, q))
        if not outside:
            lower = str(radius / atlas.scale)
            if limit:
                return dict(status='threshold', distance_lower_nm=lower, **limit)
            # Widen the search alone. The region and expanded atoms stay fixed.
            wider = radius * F(65537, 65536)
            enlarged = original
            for n in directions:
                enlarged = _clip(enlarged, _offset(polygon, n, wider), True)
                if not enlarged:
                    break
            if any(atlas.power(x, i) > 0 and belongs(x) for x in _corners(enlarged)):
                return dict(status='excluded', distance_lower_nm=lower)
            return dict(status='gap', distance_lower_nm=str(wider / atlas.scale))
        if step == max_cuts:
            break
        _, x, q = max(outside)
        delta = sub(x, q)
        scale = max(map(abs, delta))
        if not scale:
            break
        # Rounding the direction is safe because we recompute its support.
        direction = tuple(round(F(v * 2**32, scale)) for v in delta)
        if direction in directions:
            break
        directions.append(direction)
    return dict(status='unresolved')


def _shore_normal(atlas, wet, dry, polygon):
    planes = atlas.planes(wet)
    face = [p for p in planes.values() if all(height(p, q) == 0 for q in polygon)]
    if len(face) != 1 or any(
        height(p, q) > 0
        for p in (*planes.values(), *atlas.planes(dry).values())
        for q in polygon
    ):
        raise ValueError('Inconsistent DFND shore polygon')
    return tuple(-n for n in face[0][0])


def _combine(results):
    """Reach needs one witness. Exclusion requires every source."""
    order = ('reached', 'unresolved', 'threshold', 'excluded', 'gap')
    return min(results, key=lambda r: order.index(r['status']))


def _decide(atlas, wet, dry, polygon, parts, rid, probe, max_cuts, *, source=None):
    """Test a region in the incident cell or another specified carrier."""
    normal = _shore_normal(atlas, wet, dry, polygon)
    remote = None if source is None else [atlas.xyz[i] for i in source]
    means = (
        _mean(remote if remote is not None else [atlas.xyz[i] for i in wet]),
        _mean(polygon),
        _mean([atlas.xyz[i] for i in dry]),
    )
    results = []
    for part in parts:
        _, vertices, _, labels, _ = part
        if not any(labels.get(x) == rid for x in vertices):
            continue
        row = _cell_test(
            atlas,
            part,
            rid,
            polygon,
            normal,
            means,
            F(probe) * atlas.scale,
            max_cuts,
            remote,
        )
        if row['status'] == 'reached':
            return row
        results.append(row)
    if not results:
        raise ValueError('No power cell supports the requested DFND region')
    return _combine(results)

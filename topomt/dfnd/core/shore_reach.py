"""Reach and shared placements from distinct carriers of a strict component."""

from fractions import Fraction as F
from itertools import chain
from math import floor, lcm

from .beach import (
    _combine,
    _decide,
    _distance2,
    _free_step,
    _mean,
    _nearest,
    _shore_normal,
)
from .probe_regions import along, dot, sub


def _box(vertices):
    return tuple((min(axis), max(axis)) for axis in zip(*vertices))


def _separation2(a, b):
    return sum(max(0, x - v, u - y) ** 2 for (x, y), (u, v) in zip(a, b))


_GRID = 1 << 40


def _projectable(points):
    """Round both sets down on the same fine lattice for support queries."""
    return tuple(tuple(floor(v * _GRID) for v in point) for point in points)


def _separated(source, target, cutoff2):
    """Accept only a proved separation of the original convex hulls.

    Each difference of two rounded coordinates has error below one grid
    step. Subtract the full projected error before comparing with the
    offset. The direction search affects speed alone.
    """
    limit = cutoff2 * _GRID**2
    direction = sub(source[0], target[0])
    for _ in range(8):

        def project(x):
            return dot(direction, x)

        support = sub(min(source, key=project), max(target, key=project))
        lower = project(support) - sum(map(abs, direction))
        if lower > 0 and lower**2 >= limit * dot(direction, direction):
            return True
        if dot(support, support) <= limit:
            break
        # Try the point closest to zero along the current support chord.
        edge = sub(support, direction)
        norm2 = dot(edge, edge)
        step = min(norm2, -project(edge))
        if step <= 0:
            break
        direction = tuple(x + y * step // norm2 for x, y in zip(direction, edge))
    return False


def _bracket(atlas, i, x, y):
    """Bracket first contact on a chord starting from a free vertex."""
    d = sub(y, x)
    a = dot(d, d)
    b = dot(d, sub(atlas.xyz[i], x))
    if b <= 0:
        return None
    c = atlas.power(x, i)
    end = min(F(1), F(b, a))
    if c + end * (a * end - 2 * b) > 0:
        return None
    # The power decreases up to end. Keep the strictly free side even
    # at a tangent, where the chord has two separate free segments.
    aa, bb = a * end**2, 2 * b * end
    scale = lcm(aa.denominator, bb.denominator, c.denominator)
    n = 1 << 40
    u, v, w = int(aa * scale), int(bb * scale) * n, int(c * scale) * n * n
    lo, hi = 0, n
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if (u * mid - v) * mid + w > 0:
            lo = mid
        else:
            hi = mid
    return along(x, y, end * lo / n), along(x, y, end * hi / n)


def _envelope(atlas, parts, rid):
    """Bound the support of a single owner, keeping its free trial points.

    Any coordinate extremum of the free set can be approached on an
    original edge. Clip by a coordinate halfspace and follow increasing
    power to a clipped vertex. This is an original vertex or an edge
    point connected to a free endpoint of this owner. All chords include
    those edges. Use only the blocked bracket for the outer bound.
    """
    free = dict.fromkeys(
        x
        for _, vertices, _, labels, _ in parts
        for x in vertices
        if labels.get(x) == rid
    )
    outer = set(free)
    for i, vertices, _, labels, _ in parts:
        for x in vertices:
            if labels.get(x) != rid:
                continue
            for y in vertices:
                ends = _bracket(atlas, i, x, y)
                if ends is not None:
                    inside, blocked = ends
                    free[inside] = None
                    outer.add(blocked)
    if not outer:
        raise ValueError('Empty power support for a DFND source region')
    return _box(outer), _projectable(sorted(outer)), tuple(free)


def _common_point(a, b, radius2):
    """Look for a common point along the segment between two covered points."""
    _, x, q = a
    _, y, r = b
    dq, dr = (_distance2(x, p) - _distance2(y, p) for p in (q, r))
    if dq <= 0 and dr <= 0:
        z = r
    elif dq >= 0 and dr >= 0:
        z = q
    else:
        # Squared distance difference is affine along this segment.
        z = along(q, r, F(dq, dq - dr))
    if max(_distance2(c, z) for c in (x, y)) < radius2:
        return z
    return None


def _shared(atlas, sources, polygon, dry, radius2, a, b):
    q = _common_point(a, b, radius2)
    if q is None:
        return None
    # A candidate may be a shared boundary center. Give each placement
    # positive barycentric weights in its own tetrahedron before reporting.
    for k in (12, 24, 48, 96, 192):
        step = F(1, 1 << k)
        beach = along(q, _mean(polygon), step)
        beyond = along(beach, _mean(dry), step)
        poses = []
        for rid, x, _ in (a, b):
            center = along(x, _mean(sources[rid].corners), step)
            if max(
                _distance2(center, p) for p in (beach, beyond)
            ) >= radius2 or not _free_step(atlas, x, center):
                break
            poses.append(dict(region_id=rid, center_nm=atlas.witnesses_nm(center)))
        if len(poses) == 2:
            return dict(
                status='witnessed',
                local=poses[0],
                remote=poses[1],
                beach_nm=atlas.witnesses_nm(beach),
                past_beach_nm=atlas.witnesses_nm(beyond),
            )
    return None


def _overlap(atlas, sources, polygon, dry, normal, radius2, local, remote, nearby):
    """Try the recorded poses first. Two hits alone do not imply overlap."""

    def point(row, key):
        return tuple(F(x) * atlas.scale for x in row[key])

    def trials(rows, ids):
        for rid, row in rows.items():
            if row['status'] == 'reached':
                yield rid, point(row, 'center_nm'), point(row, 'beach_nm')
        box = _box(polygon)
        for rid in ids:
            for x in sources[rid].trials:
                if _separation2(_box([x]), box) >= radius2:
                    continue
                q = _nearest(x, polygon, normal)
                if _distance2(x, q) < radius2:
                    yield rid, x, q

    others: list[tuple] = []
    candidates = trials({remote['region_id']: remote}, nearby)
    for j, a in enumerate(trials(local, local)):
        for b in candidates if not j else others:
            if not j:
                others.append(b)
            witness = _shared(atlas, sources, polygon, dry, radius2, a, b)
            if witness:
                return witness
    return dict(status='unresolved')


def _remote(atlas, sources, nearby, wet, dry, polygon, probe, max_cuts):
    results = []
    if not nearby:
        return dict(status='gap', distance_lower_nm=str(F(probe) * F(65537, 65536)))
    for rid in nearby:
        source = sources[rid]
        row = _decide(
            atlas,
            wet,
            dry,
            polygon,
            source.parts,
            rid,
            probe,
            max_cuts,
            source=source.ids,
        )
        if row['status'] == 'reached':
            return dict(row, region_id=rid)
        if row['status'] == 'threshold':
            row['region_id'] = rid
        results.append(row)
    return _combine(results)


def _extend(atlas, sources, shore, wet, dry, polygon, probe, max_cuts):
    """Keep all local rows, adding one answer per nonempty source group."""
    local = shore['regions']
    local_status = _combine(local.values())['status']
    shore.update(
        local_status=local_status, status=local_status, remote=None, overlap=None
    )
    if len(sources) == len(local):
        return
    radius = F(probe) * atlas.scale
    box = _box(polygon)
    # Region boxes outside the wider offset have a certified positive gap.
    cutoff = (radius * F(65537, 65536)) ** 2
    distances = [
        (_separation2(box, s.box), rid)
        for rid, s in sources.items()
        if rid not in local
    ]
    target = _projectable(polygon)
    nearby = [
        rid
        for distance, rid in sorted(distances)
        if distance < cutoff and not _separated(sources[rid].outer, target, cutoff)
    ]
    remote = _remote(atlas, sources, nearby, wet, dry, polygon, probe, max_cuts)
    shore['remote'] = remote
    shore['status'] = _combine(chain(local.values(), [remote]))['status']
    states = {local_status, remote['status']}
    if states == {'reached'}:
        normal = _shore_normal(atlas, wet, dry, polygon)
        shore['overlap'] = _overlap(
            atlas,
            sources,
            polygon,
            [atlas.xyz[i] for i in dry],
            normal,
            radius**2,
            local,
            remote,
            nearby,
        )
    elif states.intersection(('excluded', 'threshold', 'gap')):
        shore['overlap'] = dict(status='excluded')
    else:
        shore['overlap'] = dict(status='unresolved')

"""Sufficient all-level connectivity tests on checked power-cell sections."""

from fractions import Fraction as F
from itertools import combinations, permutations

from devtools.benchlab.bend_section_reference import CellSections, _intersections
from devtools.reference_validator.model import point, scalar
from devtools.reference_validator.verify.edge_volume import _closest
from devtools.reference_validator.verify.geometry import (
    _squared,
    point_is_free,
    segment_is_free,
)
from devtools.reference_validator.verify.power_cells import _parts
from topomt.dfnd.core.probe_regions import along, dot, sub


def _at(p, n, h):
    return tuple(x + (h - dot(p, n)) * v for x, v in zip(p, n, strict=True))


def _edges(checked, n, lo, hi):
    # An edge of a checked power cell with no free endpoint lies entirely
    # inside its owner's ball. Keep parallel and endpoint-only intersections.
    seen = set()
    for vertices, edges in checked.cells:
        for i, j in edges:
            a, b = vertices[i], vertices[j]
            if a not in checked.regions and b not in checked.regions:
                continue
            key = tuple(sorted((a, b)))
            if key in seen:
                continue
            seen.add(key)
            u, v = dot(a, n), dot(b, n)
            if u > v:
                a, b, u, v = b, a, v, u
            if v < lo or u > hi:
                continue
            yield (
                a if u >= lo else along(a, b, (lo - u) / (v - u)),
                b if v <= hi else along(a, b, (hi - u) / (v - u)),
            )


def _clear_or_retreat(a, b, p, q, c, r2):
    # The derivative towards the common line is concave along the
    # fragment. If nonnegative at both ends, moving from any free
    # edge point in this direction can only increase its clearance.
    if dot(sub(a, c), sub(p, a)) >= 0 and dot(sub(b, c), sub(q, b)) >= 0:
        return True
    # A separating plane can certify the entire convex hull of the
    # four endpoints, including every intermediate transverse segment.
    m = along(a, b, F(1, 2))
    t = along(p, q, F(1, 2))
    near = m if m == t else _closest(c, m, t)
    normal = sub(near, c)
    gap = min(dot(sub(x, c), normal) for x in (a, b, p, q))
    return gap > 0 and gap * gap > r2 * dot(normal, normal)


def _fan(a, b, p, q, balls, budget):
    pending = []
    for c, r2 in balls:
        if _squared(a, c) <= r2 and _squared(b, c) <= r2:
            return True
        if not _clear_or_retreat(a, b, p, q, c, r2):
            pending.append((c, r2))
    if not pending:
        return True
    if not budget or a == b:
        return False
    m, t = along(a, b, F(1, 2)), along(p, q, F(1, 2))
    return _fan(a, m, p, t, pending, budget - 1) and _fan(
        m, b, t, q, pending, budget - 1
    )


def _prove(checked, n, lo, hi, spine):
    model = checked.model
    if not segment_is_free(model, _at(spine, n, lo), _at(spine, n, hi)):
        return None
    balls = [(a.center, (a.radius + model.probe) ** 2) for a in model.atoms]
    count = 0
    for a, b in _edges(checked, n, lo, hi):
        p, q = _at(spine, n, dot(a, n)), _at(spine, n, dot(b, n))
        if not _fan(a, b, p, q, balls, 8):
            return None
        count += 1
    if not count:
        raise ArithmeticError('Missing section edges around a verified free segment')
    return dict(
        lo_nm=str(lo), hi_nm=str(hi), spine_nm=list(map(str, spine)), edges=count
    )


def _interval(checked, axis, lo, hi):
    lo, hi = scalar(lo), scalar(hi)
    if len(axis) != 3 or any(type(x) is not int for x in axis) or dot(axis, axis) != 1:
        raise ValueError('Expected a signed coordinate axis')
    levels = [dot(v, axis) for v in checked.vertices]
    if not min(levels) < lo < hi < max(levels):
        raise ValueError('Expected a nonempty interior interval')
    return lo, hi


def throughout(checked: CellSections, axis: tuple, lo: F, hi: F) -> dict:
    """Check one connected free piece at every signed level in a closed interval.

    Parameters
    ----------
    checked
        Independently verified power cells on the original convex hull.
    axis
        Signed Cartesian unit vector.
    lo, hi
        Increasing projections in nm, strictly inside the hull range.

    Returns
    -------
    dict
        A continuous cover by proved blocks, a failed section, or an
        unresolved interval when the sufficient test runs out of depth.
    """
    lo, hi = _interval(checked, axis, lo, hi)
    for h in (lo, hi):
        pieces = len(checked.cut(point([h * x for x in axis]), axis).parts)
        if pieces != 1:
            return dict(
                status='counterexample', level_nm=str(h), pieces=pieces, blocks=[]
            )
    blocks: list[dict] = []
    pending = [(lo, hi, 6)]
    while pending:
        a, b, budget = pending.pop()
        h = (a + b) / 2
        section = checked.cut(point([h * x for x in axis]), axis)
        if len(section.parts) != 1:
            return dict(
                status='counterexample',
                level_nm=str(h),
                pieces=len(section.parts),
                blocks=blocks,
            )
        # Rounding only proposes a line. Its complete segment and all
        # connections to it still have to pass the rational checks.
        vertices = section.groups[0]
        scale = 1 << 40
        spine = point(
            [
                F(
                    round(sum(F(p[i], d) for p, d in vertices) * scale / len(vertices)),
                    scale,
                )
                for i in range(3)
            ]
        )
        proof = _prove(checked, axis, a, b, spine)
        if proof is not None:
            blocks.append(proof)
        elif not budget:
            return dict(status='unresolved', lo_nm=str(a), hi_nm=str(b), blocks=blocks)
        else:
            pending.extend(((h, b, budget - 1), (a, h, budget - 1)))
    return dict(status='proved', blocks=blocks)


def _blocked_sheet(checked, axis, lo, hi, j, level):
    # Clip each checked power cell by x[j] = level and the two bounds.
    # All polygon vertices survive or occur on chords between sheet hits.
    # A blocked vertex is covered by the owner, so convexity covers the
    # whole clipped polygon, including lower-dimensional intersections.
    heights = {p: p[j] - level for p in checked.vertices}
    vertices: set[tuple] = set()
    for points, edges in checked.cells:
        hits = _intersections(points, edges, heights)
        depths = {p: dot(p, axis) for p in hits}
        vertices.update(p for p, h in depths.items() if lo <= h <= hi)
        for a, b in combinations(hits, 2):
            u, v = depths[a], depths[b]
            for h in (lo, hi):
                if min(u, v) < h < max(u, v):
                    vertices.add(along(a, b, (h - u) / (v - u)))
    if any(point_is_free(checked.model, p) for p in vertices):
        return 0
    return len(vertices)


def prove_split(checked: CellSections, axis: tuple, lo: F, hi: F) -> dict:
    """Seek two free tracks on opposite sides of a covered sheet at all levels."""
    lo, hi = _interval(checked, axis, lo, hi)
    ends = []
    for h in (lo, hi):
        parts = checked.cut(point([h * x for x in axis]), axis).parts
        if len(parts) != 2:
            return dict(status='unresolved')
        ends.append([point(list(map(F, p['witness_nm']))) for p in parts])
    for pair in permutations(ends[1]):
        tracks = list(zip(ends[0], pair, strict=True))
        if not all(segment_is_free(checked.model, a, b) for a, b in tracks):
            continue
        for j, x in enumerate(axis):
            if x:
                continue
            left, right = sorted([sorted((a[j], b[j])) for a, b in tracks])
            if left[1] >= right[0]:
                continue
            level = (left[1] + right[0]) / 2
            count = _blocked_sheet(checked, axis, lo, hi, j, level)
            if count:
                return dict(
                    status='proved',
                    coordinate=j,
                    level_nm=str(level),
                    vertices=count,
                    segments_nm=[
                        [list(map(str, p)) for p in track] for track in tracks
                    ],
                )
    return dict(status='unresolved')


def _blocked_link(first, second, balls):
    # At fixed chord fraction t, the obstacle point varies linearly
    # with height. One ball containing both ends blocks every chord.
    a, b = first
    p, q = second
    for c, r2 in balls:
        for u, v in ((b, q), (a, p)):
            if u == v:
                continue
            d = sub(v, u)
            t = dot(sub(c, u), d) / dot(d, d)
            if 0 < t < 1 and all(
                _squared(along(x, y, t), c) <= r2 for x, y in ((a, p), (b, q))
            ):
                return True
    return False


def _free_link(first, second, balls):
    # A separating plane for each ball proves clearance on the convex
    # hull. Endpoint chords handle a narrow gap opening at either end.
    a, b = first
    p, q = second
    for c, r2 in balls:
        for x, y in ((a, p), (b, q), (along(a, b, F(1, 2)), along(p, q, F(1, 2)))):
            near = x if x == y else _closest(c, x, y)
            normal = sub(near, c)
            gap = min(dot(sub(v, c), normal) for v in (a, b, p, q))
            if gap > 0 and gap * gap > r2 * dot(normal, normal):
                break
        else:
            return False
    return True


def _edge_block(checked, n, lo, hi, mode):
    model = checked.model
    balls = [(a.center, (a.radius + model.probe) ** 2) for a in model.atoms]
    tracks = []
    for a, b in _edges(checked, n, lo, hi):
        if any(_squared(a, c) <= r and _squared(b, c) <= r for c, r in balls):
            continue
        # A common parameter must denote the same height on all tracks.
        if dot(a, n) != lo or dot(b, n) != hi or not segment_is_free(model, a, b):
            return None
        tracks.append((a, b))
    if not tracks:
        return None
    links = []
    for i, j in combinations(range(len(tracks)), 2):
        if mode == 'split':
            retain = not _blocked_link(tracks[i], tracks[j], balls)
        else:
            retain = _free_link(tracks[i], tracks[j], balls)
        if retain:
            links.append((i, j))
    groups = _parts(list(range(len(tracks))), links)
    if (len(groups) > 1) != (mode == 'split'):
        return None
    return dict(
        lo_nm=str(lo), hi_nm=str(hi), tracks=len(tracks), links=links, groups=groups
    )


def edge_cover(checked: CellSections, axis: tuple, lo: F, hi: F, mode: str) -> dict:
    """Bound the free section graph between certain and possible chord graphs."""
    lo, hi = _interval(checked, axis, lo, hi)
    if mode not in ('split', 'connected'):
        raise ValueError('Expected split or connected')
    blocks = []
    pending = [(lo, hi, 6)]
    while pending:
        a, b, budget = pending.pop()
        proof = _edge_block(checked, axis, a, b, mode)
        if proof:
            blocks.append(proof)
        elif budget:
            h = (a + b) / 2
            pending.extend(((h, b, budget - 1), (a, h, budget - 1)))
        else:
            return dict(status='unresolved', lo_nm=str(a), hi_nm=str(b), blocks=blocks)
    return dict(status='proved', blocks=blocks)

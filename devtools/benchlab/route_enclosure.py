"""Bound lateral escape along one straight chord in a right prism."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations

from devtools.benchlab.corridor_path import _opening
from devtools.benchlab.crossing_area import _outside
from devtools.benchlab.opening_bands import _by_patch
from devtools.benchlab.opening_points import _mouth, position
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.shape_study import locate
from devtools.benchlab.wall_rays import along
from devtools.reference_validator.model import Model
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _exact, _Interval, _sqrt
from devtools.reference_validator.verify.geometry import (
    _squared,
    contains,
    segment_is_free,
)
from devtools.reference_validator.verify.polytope import _evaluate
from topomt._ackredit import attributed
from topomt.dfnd.core.probe_regions import cross, dot, sub
from topomt.dfnd.data import DFNDData


def _union(spans):
    # Meeting at a single blocked station does not join open intervals.
    merged: list[tuple[F, F]] = []
    for left, right in sorted(spans):
        if not merged or left >= merged[-1][1]:
            merged.append((left, right))
        else:
            merged[-1] = (merged[-1][0], max(right, merged[-1][1]))
    return merged


def _gaps(covered):
    last = F(0)
    for left, right in sorted(covered):
        if left > last:
            yield last, left
        last = max(last, right)
    if last < 1:
        yield last, F(1)


def _terminals(model, data, graph):
    planes = domain_planes(model)
    centers = {a.source_id: a.center for a in model.atoms}
    candidates = []
    for opening in graph['openings']:
        ids = {
            i
            for pid in opening['patch_ids']
            for i in graph['patches'][pid]['atom_indices']
        }
        support = [h for h in planes if all(_evaluate(h, centers[i]) == 0 for i in ids)]
        if len(support) != 1:
            continue
        result = _mouth(model, data, graph, opening)
        points = [position(c) for c in result['candidates'] if c['attains']]
        if len(points) == 1 and all(
            _evaluate(h, points[0]) < 0 for h in planes if h != support[0]
        ):
            candidates.append((points[0], opening['id'], support[0][:3]))
    pairs = []
    for (a, i, n), (b, j, m) in combinations(sorted(candidates), 2):
        v = sub(b, a)
        if dot(n, m) >= 0 or any(cross(n, v)) or any(cross(m, v)):
            continue
        if any(dot(p, v) and any(cross(p, v)) for p in planes):
            continue
        if segment_is_free(model, a, b):
            pairs.append((_squared(a, b), a, b, i, j))
    pairs.sort(reverse=True)
    if not pairs or (len(pairs) > 1 and pairs[0][0] == pairs[1][0]):
        raise ValueError('No unique longest supported prism axis')
    _, a, b, i, j = pairs[0]
    axis = sub(b, a)
    for opening in graph['openings']:
        if opening['id'] in (i, j):
            continue
        for pid in opening['patch_ids']:
            ids = graph['patches'][pid]['atom_indices']
            if any(
                all(dot(axis, sub(centers[k], cap)) == 0 for k in ids) for cap in (a, b)
            ):
                raise ValueError('Multiple openings on a terminal plane')
    return a, b, [i, j]


def _projection_limits(pieces, start, axis):
    # Slice a triangle by a plane of constant axial coordinate. If any
    # point of the slice is free, convex squared distance puts a free
    # point at one of its ends. The edges therefore suffice for extrema.
    bounds: list[_Interval] = []
    norm = dot(axis, axis)
    for triangle, center, weight in pieces:
        for a, b in combinations(triangle, 2):
            edge = sub(b, a)
            size = dot(edge, edge)
            if not size:
                continue
            delta = sub(a, center)
            base = dot(delta, edge)
            cut2 = base**2 + size * (weight - dot(delta, delta))
            origin = _exact(dot(sub(a, start), axis) / norm)
            slope = _exact(dot(edge, axis) / (size * norm))
            for pair in _outside(base, base + size, cut2):
                bounds.extend(origin + slope * (v - _exact(base)) for v in pair)
    if not bounds:
        raise ValueError('Empty physical opening')
    return (
        _Interval(min(z.lower for z in bounds), min(z.upper for z in bounds)),
        _Interval(max(z.lower for z in bounds), max(z.upper for z in bounds)),
    )


def _project(pieces, start, axis):
    low, high = _projection_limits(pieces, start, axis)
    return max(F(0), low.lower), min(F(1), high.upper)


def _directions(model, start, axis, corners):
    if corners:
        for vertex in model.domain.vertices:
            w = sub(vertex, start)
            if not dot(w, axis):
                yield w
        return
    for plane in domain_planes(model):
        n = plane[:3]
        if dot(n, axis):
            continue
        distance = -_evaluate(plane, start) / dot(n, n)
        foot = along(start, n, distance)
        if contains(model.domain, foot):
            yield sub(foot, start)


def _clear_spans(model, start, axis, w):
    # x(t,u) = start + t*axis + u*w. Orthogonality makes the nearest
    # u to each atom independent of t. Keep tangencies in the blocked set.
    if dot(w, axis) or not dot(w, w):
        raise ValueError('Transverse displacement required')
    blocked = []
    norm = dot(axis, axis)
    for atom in model.atoms:
        delta = sub(atom.center, start)
        u = max(F(0), min(F(1), dot(delta, w) / dot(w, w)))
        t = dot(delta, axis) / norm
        closest = along(along(start, w, u), axis, t)
        disc = (
            (atom.radius + model.probe) ** 2 - _squared(atom.center, closest)
        ) / norm
        if disc < 0:
            continue
        spread = _sqrt(disc, 128).upper
        left, right = max(F(0), t - spread), min(F(1), t + spread)
        if left <= right:
            blocked.append((left, right))
    return list(_gaps(blocked))


def _witnesses(model, data, start, axis, projected, corners):
    for w in _directions(model, start, axis, corners):
        base = along(start, w, 1)
        if not contains(model.domain, base) or not contains(
            model.domain, along(base, axis, 1)
        ):
            raise ValueError('Transverse target leaves the prism')
        for a, b in _clear_spans(model, start, axis, w):
            mid = (a + b) / 2
            endpoint = along(base, axis, mid)
            if not segment_is_free(model, along(start, axis, mid), endpoint):
                raise ArithmeticError('Obstructed transverse segment')
            oid = _opening(data.dfn.region_graph, locate(data, endpoint))
            if oid not in projected or not (
                projected[oid][0] <= a < b <= projected[oid][1]
            ):
                raise ArithmeticError('Transverse route outside its opening projection')
            yield oid, (a, b), w


def _store(spans):
    return [[str(a), str(b)] for a, b in spans]


def _summary(length, possible, witnesses):
    certain = _union(interval for rows in witnesses.values() for interval in rows)

    def closed(rows):
        return 1 - sum((b - a for a, b in rows), F(0))

    def bounds(lo, hi):
        return [str(lo * length.lower), str(hi * length.upper)]

    def first(rows):
        return rows[0][0] if rows else F(1)

    def last(rows):
        return 1 - rows[-1][1] if rows else F(1)

    mid = F(1, 2)
    state = 'enclosed'
    if any(a <= mid <= b for a, b in possible):
        state = 'escape' if any(a < mid < b for a, b in certain) else 'unresolved'
    return dict(
        entry_nm=bounds(first(possible), first(certain)),
        exit_nm=bounds(last(possible), last(certain)),
        closed_nm=bounds(closed(possible), closed(certain)),
        midpoint=state,
        by_opening={str(oid): _store(_union(rows)) for oid, rows in witnesses.items()},
        escape_t=_store(certain),
        unresolved_t=_store(_gaps(certain + list(_gaps(possible)))),
    )


@attributed('geometry', route='benchlab', retain=False)
def profile(model: Model, data: DFNDData) -> dict:
    """Bracket axial lengths with lateral exit projections and checked paths.

    Requires a single strict component and opposing, uniquely centered
    planar openings in a right prism. Intervals in t are open and run
    from 0 to 1 along the selected chord. Complementary evidence can
    leave unresolved gaps. Lengths in nm include outward rounding.
    """
    _check_model(data, model)
    graph = data.dfn.region_graph
    if graph is None or len(graph['components']) != 1:
        raise ValueError('One strict component required')
    start, end, terminals = _terminals(model, data, graph)
    axis = sub(end, start)
    length = _sqrt(dot(axis, axis), 128)
    pieces = _by_patch(model, graph)
    projected = {}
    for opening in graph['openings']:
        if opening['id'] not in terminals:
            parts = (t for pid in opening['patch_ids'] for t in pieces[pid])
            projected[opening['id']] = _project(parts, start, axis)
    possible = _union(projected.values())
    found = defaultdict(list)
    segments = []
    summaries = {}
    for corners, label in ((False, 'normals'), (True, 'with_corners')):
        for oid, span, w in _witnesses(model, data, start, axis, projected, corners):
            found[oid].append(span)
            segments.append(
                dict(
                    opening=oid,
                    direction='corner' if corners else 'normal',
                    displacement_nm=list(map(str, w)),
                    span_t=list(map(str, span)),
                )
            )
        summaries[label] = _summary(length, possible, found)
    return dict(
        terminals=terminals,
        axis_nm=[list(map(str, p)) for p in (start, end)],
        projected={str(i): list(map(str, z)) for i, z in projected.items()},
        enclosed_t=_store(_gaps(possible)),
        segments=segments,
        **summaries,
    )

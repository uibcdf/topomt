"""Propose wall-centered approaches and junctions from strict openings."""

from fractions import Fraction as F

from topomt import pyunitwizard as puw

from ._anchor import locate_anchor
from ._channel_geometry import ray, rounded, squared, unit
from .core.probe_regions import cross, dot, height, sub


def _fit_lines(lines):
    matrix = [[F(0)] * 3 for _ in range(3)]
    rhs = [F(0)] * 3
    for anchor, v in lines:
        length = dot(v, v)
        if not length:
            return None
        for i in range(3):
            row = [int(i == j) - v[i] * v[j] / length for j in range(3)]
            matrix[i] = [a + b for a, b in zip(matrix[i], row, strict=True)]
            rhs[i] += dot(row, anchor)
    a, b, c = matrix
    cofactors = (cross(b, c), cross(c, a), cross(a, b))
    determinant = dot(a, cofactors[0])
    if not determinant:
        return None
    return tuple(dot(col, rhs) / determinant for col in zip(*cofactors, strict=True))


def _visible_patch(geometry, cut, origin, normal, previous):
    support, areas, moments = cut
    projected = None
    if geometry.free(origin) and geometry.path_is_clear((previous, origin)):
        projected = support.locate_free(geometry.scaled(origin))
    visible = []
    for key in (projected,) if projected is not None else support.pieces:
        p = geometry.patch_center(
            support, key, origin, normal, areas[key], moments[key]
        )
        if p is not None and geometry.path_is_clear((previous, p)):
            visible.append((key, p))
    return visible[0] if len(visible) == 1 else None


def approach_openings(geometry, graph, opening_ids):
    """Build checked inward paths through three wall-centered section stations."""
    return {i: _approach(geometry, graph, i) for i in opening_ids}


def _approach(geometry, graph, opening):
    frame = geometry.mouth_frame(graph, opening)
    if frame is None:
        return dict(status='unresolved_mouth_frame')
    pid, seed, normal = frame
    direction = unit(normal)
    points = [seed]
    result = dict(mouth_patch_id=pid, points=points)
    for depth in (F(1, 2), 1, 2):
        origin = ray(seed, direction, depth * geometry.probe)
        if not geometry.interior(origin):
            return dict(result, status='section_outside_hull')
        cut = geometry.section(origin, normal)
        visible = _visible_patch(geometry, cut, origin, normal, points[-1])
        if visible is None:
            return dict(result, status='unresolved_station')
        key, point = visible
        support = cut[0]
        if any(
            patch == key
            and any(
                height(plane, vertex) == 0 for plane in geometry.sections.hull_planes
            )
            for vertex, patch in support.labels.items()
        ):
            return dict(result, status='section_reaches_hull')
        points.append(point)
    return dict(result, status='checked')


def fit_approaches(geometry, data, component, approaches, depth):
    """Fit bounded approach lines, then verify the connecting segments."""
    lines = [
        (path[depth], sub(path[depth + 1], path[depth])) for path in approaches.values()
    ]
    exact = _fit_lines(lines)
    if exact is None:
        return dict(status='unresolved_fit')
    for origin, direction in lines:
        delta = sub(exact, origin)
        residual = dot(delta, delta) - dot(delta, direction) ** 2 / dot(
            direction, direction
        )
        if residual > (geometry.probe / 2) ** 2:
            return dict(status='approaches_do_not_converge')
    center = rounded(exact)
    if not geometry.interior(center) or not geometry.free(center):
        return dict(status='blocked_center')
    hit = locate_anchor(data, puw.quantity(list(center), 'nm'))
    if hit['component_id'] != component['id'] or hit['hull'] != 'interior':
        return dict(status='wrong_center_owner')
    routes = {}
    for (opening, path), (_, direction) in zip(approaches.items(), lines, strict=True):
        if dot(sub(center, path[-1]), direction) <= 0:
            return dict(status='backward_extrapolation', opening_id=opening)
        if not geometry.path_is_clear((path[-1], center)):
            return dict(status='obstructed_approach', opening_id=opening)
        routes[opening] = [*path, center]
    return dict(
        status='localized', center=center, routes=routes, region_ids=hit['region_ids']
    )


def wall_stations(fit, offset):
    center = fit['center']
    stations = []
    for path in fit['routes'].values():
        last = path[-2]
        if squared(center, last) <= offset**2:
            return None
        direction = sub(last, center)
        stations.append((ray(center, unit(direction), offset), direction))
    return stations

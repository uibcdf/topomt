"""Propose checked local sections on a single rectangular physical opening."""

from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction as F
from itertools import pairwise
from math import acos, degrees, dist, hypot, pi, sqrt

import networkx as nx  # type: ignore[import-untyped]

from devtools.benchlab.crossing_area import _partition, _triangle
from devtools.benchlab.open_depression_depth import _event
from devtools.benchlab.probe_access_volumes import _sum
from devtools.benchlab.wall_rays import along
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.edge_volume import _closest
from devtools.reference_validator.verify.geometry import _squared, segment_is_free
from devtools.reference_validator.verify.polytope import _evaluate
from topomt.dfnd.core.probe_regions import ProbeAtlas, _cap


def transverse(tangent: tuple[F, F, F], axes: tuple[int, int]) -> tuple[F, F, F]:
    """Return an exact rational unit normal near the secant's planar normal."""
    i, j = axes
    x, y = -float(tangent[j]), float(tangent[i])
    length = hypot(x, y)
    if length == 0:
        raise ValueError('Expected a nonzero secant in the opening plane')
    if x < 0:
        x, y = -x, -y
    parameter = F(y / (length + x)).limit_denominator(2**20)
    scale = 1 + parameter**2
    result = [F(0)] * 3
    result[i], result[j] = (1 - parameter**2) / scale, 2 * parameter / scale
    return point(result)


def _rectangular_face(model, graph, ids):
    atoms = {a.source_id: a.center for a in model.atoms}
    vertices = {
        atoms[a] for p in graph['patches'] if p['id'] in ids for a in p['atom_indices']
    }
    if not vertices:
        raise ValueError('The physical opening has no boundary carriers')
    faces = [
        plane
        for plane in domain_planes(model)
        if all(_evaluate(plane, p) == 0 for p in vertices)
    ]
    if len(faces) != 1:
        return None
    (plane,) = faces
    normal_axes = [i for i in range(3) if plane[i]]
    if len(normal_axes) != 1:
        return None
    (axis,) = normal_axes
    axes = tuple(i for i in range(3) if i != axis)
    level = F(plane[3], plane[axis])
    involved = {p for p in model.domain.vertices if p[axis] == level}
    if len(involved) != 4:
        return None
    i, j = axes
    x0, x1 = min(p[i] for p in involved), max(p[i] for p in involved)
    y0, y1 = min(p[j] for p in involved), max(p[j] for p in involved)

    def at(x, y):
        xyz = [level] * 3
        xyz[i], xyz[j] = x, y
        return point(xyz)

    corners = (at(x0, y0), at(x1, y0), at(x1, y1), at(x0, y1))
    if set(corners) != involved:
        return None
    inward = point(
        [(-1 if plane[axis] > 0 else 1) if k == axis else 0 for k in range(3)]
    )
    return corners, axes, inward


def _internal_edges(atlas, support, normal):
    incident = defaultdict(list)
    for owner, polygon in support.cells.items():
        cycle = _cap(polygon, normal)
        if len(cycle) < 3:
            continue
        for a, b in pairwise((*cycle, cycle[0])):
            incident[tuple(sorted((a, b)))].append(owner)
    graph = nx.Graph()
    for (a, b), owners in sorted(incident.items()):
        if (
            len(owners) >= 2
            and a in support.labels
            and b in support.labels
            and atlas.clear_segment(a, b, owners[0])
        ):
            graph.add_edge(a, b, length=dist(a, b) / atlas.scale)
    return graph


def _along_path(points, cumulative, distance):
    i = min(bisect_right(cumulative, distance) - 1, len(points) - 2)
    fraction = F(
        (distance - cumulative[i]) / (cumulative[i + 1] - cumulative[i])
    ).limit_denominator(10**9)
    return along(
        points[i],
        point([b - a for a, b in zip(points[i], points[i + 1], strict=True)]),
        fraction,
    )


def _angle(a, b):
    return degrees(
        acos(min(1.0, abs(float(sum(x * y for x, y in zip(a, b, strict=True))))))
    )


def _supported_chord(model, points, cumulative, stations):
    candidates = []
    for i, start in enumerate(points):
        if cumulative[i] > stations[0]:
            break
        for j in range(i + 1, len(points)):
            if cumulative[j] < stations[-1]:
                continue
            end = points[j]
            max_distance2 = max(
                _squared(p, _closest(p, start, end)) for p in points[i : j + 1]
            )
            if max_distance2 <= model.probe**2:
                span = cumulative[j] - cumulative[i]
                candidates.append((max_distance2, -span, i, j))
    for distance2, span, i, j in sorted(candidates):
        if segment_is_free(model, points[i], points[j]):
            distance = _sqrt(distance2, 64)
            return dict(
                start_nm=list(map(str, points[i])),
                end_nm=list(map(str, points[j])),
                path_fraction=-span / cumulative[-1],
                max_displacement_nm=[str(distance.lower), str(distance.upper)],
            )
    return None


def _section(model, points, cumulative, station, inward, axes, chord_normal):
    pivot = _along_path(points, cumulative, station)
    normals = []
    for steps in (1, 2):
        half = steps * float(model.probe)
        left = _along_path(points, cumulative, max(0.0, station - half))
        right = _along_path(points, cumulative, min(cumulative[-1], station + half))
        normals.append(
            transverse(point([b - a for a, b in zip(left, right, strict=True)]), axes)
        )
    delta = _angle(*normals)
    normal = normals[-1] if chord_normal is None else chord_normal
    record = dict(
        roof_nm=list(map(str, pivot)),
        normal=list(map(str, normal)),
        short_window_normal=list(map(str, normals[0])),
        wide_window_normal=list(map(str, normals[-1])),
        secant_difference_deg=delta,
    )
    if chord_normal is None and delta > 20:
        return dict(record, status='unstable_direction')
    first = _event(model, pivot, inward)
    below = 2 * model.probe
    if first['kind'] != 'wall' or F(first['distance_nm'][0]) <= below:
        return dict(record, status='insufficient_entry_depth', roof_event=first)
    inside = along(pivot, inward, below)
    walls = [
        _event(model, inside, ray) for ray in (point([-n for n in normal]), normal)
    ]
    if any(event['kind'] != 'wall' for event in walls):
        return dict(record, status='open_transverse_side', walls=walls)
    widths = [
        sum(map(F, pair))
        for pair in zip(*(w['distance_nm'] for w in walls), strict=True)
    ]
    lower, upper = map(F, first['distance_nm'])
    return dict(
        record,
        status='accepted',
        inside_nm=list(map(str, inside)),
        depth_nm=first['distance_nm'],
        floor_atoms=first['atoms'],
        opposing_walls=walls,
        width_nm=list(map(str, widths)),
        depth_over_width=[str(lower / widths[1]), str(upper / widths[0])],
    )


def infer_frame(model: Model, graph: dict, opening: int) -> dict:
    """Trace a candidate axis and exact section rays using the captured aperture."""
    placed = [o for o in graph['openings'] if o['id'] == opening]
    (owner,) = placed
    if len(graph['openings']) != 1:
        return dict(status='multiple_openings', opening=opening)
    face = _rectangular_face(model, graph, owner['patch_ids'])
    if face is None:
        return dict(status='unsupported_opening_plane', opening=opening)
    corners, axes, inward = face
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    support, triangles = _partition(
        atlas, tuple(tuple(x * atlas.scale for x in p) for p in corners)
    )
    if len(support.pieces) != 1:
        raise ArithmeticError(
            'The complete opening has a different planar connectivity'
        )
    area = _sum(
        _triangle(triangle, atlas.xyz[i], atlas.weights[i])
        for _, triangle, i in triangles
    )
    area_nm2 = (area.lower / atlas.scale**2, area.upper / atlas.scale**2)
    center = _internal_edges(atlas, support, inward)
    source = dict(
        opening=opening,
        inward=list(map(str, inward)),
        opening_area_nm2=list(map(str, area_nm2)),
        skeleton_vertices=len(center),
    )
    if len(center) < 2:
        return dict(source, status='no_longitudinal_route')
    if len(center) > 512 or not nx.is_connected(center):
        return dict(source, status='unresolved_longitudinal_route')
    length, start, end = max(
        (value, left, right)
        for left, row in nx.all_pairs_dijkstra_path_length(center, weight='length')
        for right, value in row.items()
        if left < right
    )
    chord = dist(start, end) / atlas.scale
    aspect = chord * sqrt(pi / (4 * float(sum(area_nm2) / 2)))
    points = [
        point([F(x, atlas.scale) for x in p])
        for p in nx.shortest_path(center, start, end, weight='length')
    ]
    if not all(segment_is_free(model, a, b) for a, b in pairwise(points)):
        raise ArithmeticError('The inferred path lacks an all-atom clearance witness')
    cumulative = [0.0]
    for a, b in pairwise(points):
        cumulative.append(cumulative[-1] + dist(a, b))
    stations = tuple(fraction * cumulative[-1] for fraction in (0.2, 0.5, 0.8))
    straight = _supported_chord(model, points, cumulative, stations)
    normal = None
    if straight is not None:
        chord_start, chord_end = (
            list(map(F, straight[k])) for k in ('start_nm', 'end_nm')
        )
        normal = transverse(
            point([b - a for a, b in zip(chord_start, chord_end, strict=True)]), axes
        )
    return dict(
        source,
        status='inferred',
        length_nm=length,
        chord_nm=chord,
        chord_over_equivalent_diameter=aspect,
        passes_chord_screen=aspect >= 1.5,
        endpoint_chord_free=segment_is_free(model, points[0], points[-1]),
        supported_chord=straight,
        path_nm=[list(map(str, p)) for p in points],
        sections=[
            _section(model, points, cumulative, station, inward, axes, normal)
            for station in stations
        ],
    )

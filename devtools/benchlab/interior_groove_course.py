"""Recover and check an interior course on the matched partial-roof control."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from itertools import accumulate, pairwise
from math import dist
from pathlib import Path

import networkx as nx  # type: ignore[import-untyped]
import numpy as np
from scipy.spatial import cKDTree  # type: ignore[import-untyped]

from devtools.benchlab.corridor_path import measure
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.mouth_frame import _rectangular_face, infer_frame
from devtools.benchlab.open_depression_depth import _event
from devtools.benchlab.partly_covered_groove import (
    PROBES,
    RIGHT,
    _stations,
    fixture,
)
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.wall_extent import _intersect, _union
from devtools.benchlab.wall_rays import along
from devtools.benchlab.well_collar import build_network
from devtools.benchlab.well_collar import fixture as compact_fixture
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.edge_volume import _closest
from devtools.reference_validator.verify.geometry import contains, segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd import DFNDQuery
from topomt.dfnd._channel_geometry import ChannelGeometry, squared, witness
from topomt.dfnd.api import _topography_from_dfnd_result
from topomt.dfnd.core._homogeneous import homogeneous
from topomt.dfnd.core.probe_regions import cross, dot, sub

SCALES = (2, 3, 4)
Point = tuple[F, F, F]
Span = tuple[F, F]


def _blockers(
    model: Model, a: Point, direction: Point, ray: Point
) -> tuple[list[Span], list[Span]]:
    """Bound the expanded-atom shadows cast by a bounded transverse ray."""
    size = dot(direction, direction)
    width = dot(ray, ray)
    inner, outer = [], []
    for atom in model.atoms:
        offset = sub(atom.center, a)
        s = dot(offset, direction) / size
        t = max(F(0), min(F(1), dot(offset, ray) / width))
        nearest = along(along(a, direction, s), ray, t)
        hit = ((atom.radius + model.probe) ** 2 - squared(atom.center, nearest)) / size
        if hit < 0:
            continue
        radius = _sqrt(hit, 96)
        inner.append((max(F(0), s - radius.lower), min(F(1), s + radius.lower)))
        outer.append((max(F(0), s - radius.upper), min(F(1), s + radius.upper)))
    return _union(inner), _union(outer)


def paired_spans(
    model: Model, a: Point, b: Point, ray: Point
) -> tuple[list[Span], list[Span]]:
    """Enclose course parameters with a contact on both sides of a free edge."""
    axis = sub(b, a)
    if not any(axis) or not any(ray) or dot(axis, ray):
        raise ValueError('Expected a nonzero transverse displacement for a course edge')
    other = point([-x for x in ray])
    if not all(
        contains(model.domain, along(p, d, F(1))) for p in (a, b) for d in (ray, other)
    ):
        raise ValueError('The requested transverse rays leave the hull')
    if not segment_is_free(model, a, b):
        raise ValueError('The course edge lacks positive clearance')
    positive = _blockers(model, a, axis, ray)
    negative = _blockers(model, a, axis, other)
    return _intersect(positive[0], negative[0]), _intersect(positive[1], negative[1])


def _visibility(
    geometry, points: list[Point], progress: np.ndarray, probe: F
) -> tuple[list[int], list[dict]]:
    """Find a connected witness path that spans the sampled longitudinal axis."""
    xyz = np.asarray(points, dtype=float)
    pairs = cKDTree(xyz).query_pairs(float(SCALES[-1] * probe), output_type='ndarray')
    vertices = [homogeneous(geometry.scaled(p)) for p in points]
    edges = [
        (int(i), int(j), squared(points[i], points[j]))
        for i, j in sorted(map(tuple, pairs))
        if geometry.clear_edge(vertices[i], vertices[j])
    ]
    graph = nx.Graph()
    graph.add_nodes_from(range(len(points)))
    total = float(progress.max() - progress.min())
    trials = []
    selected: list[int] = []
    for scale in SCALES:
        graph.add_weighted_edges_from(
            (i, j, float(d2) ** 0.5) for i, j, d2 in edges if d2 <= (scale * probe) ** 2
        )
        spans = []
        for group in nx.connected_components(graph):
            lo, hi = (
                min(group, key=lambda i: (progress[i], i)),
                max(group, key=lambda i: (progress[i], i)),
            )
            spans.append((float(progress[hi] - progress[lo]), lo, hi))
        span, start, end = max(spans)
        trials.append(
            dict(
                reach_in_probe_radii=scale,
                fragment_count=len(spans),
                span_fraction=span / total,
            )
        )
        if not selected and span >= 0.95 * total and start != end:
            selected = nx.shortest_path(graph, start, end, weight='weight')
    return selected, trials


def _simplify(
    path: list[Point], geometry, *, max_displacement: F | None = None
) -> list[Point]:
    kept = [path[0]]
    i = 0
    while i < len(path) - 1:
        # Distance to a closed chord is convex. A bound at every vertex
        # also bounds the displacement from every intervening trace edge.
        i = next(
            j
            for j in range(len(path) - 1, i, -1)
            if max_displacement is None
            or all(
                squared(p, _closest(p, path[i], path[j])) <= max_displacement**2
                for p in path[i + 1 : j]
            )
            if geometry.path_is_clear([kept[-1], path[j]])
        )
        kept.append(path[i])
    return kept


def infer_course(
    model: Model, geometry, graph: dict, component: dict, *, retain_trace: bool = False
) -> tuple[list[Point], Point | None, dict]:
    """Propose a longitudinal route using only strict interior DFN witnesses."""
    (opening_id,) = component['opening_ids']
    opening = graph['openings'][opening_id - 1]
    face = _rectangular_face(model, graph, opening['patch_ids'])
    if face is None:
        return [], None, dict(status='unsupported_opening_plane')
    corners, axes, inward = face
    ids = set(component['region_ids'])
    candidates = {witness(graph['nodes'][i]) for i in ids}
    candidates.update(
        witness(p)
        for p in graph['patches']
        if not p['on_hull'] and ids.intersection(p['region_ids'])
    )
    points = sorted(
        p
        for p in candidates
        if dot(sub(p, corners[0]), inward) >= model.probe / 2 and geometry.interior(p)
    )
    if len(points) < 3:
        return (
            [],
            inward,
            dict(status='insufficient_interior_witnesses', vertices=len(points)),
        )
    if len(points) > 512:
        return [], inward, dict(status='witness_budget', vertices=len(points))
    planar = np.asarray(points, dtype=float)[:, axes]
    values, directions = np.linalg.eigh(np.cov(planar.T))
    if values[-1] <= 0 or values[-1] < 2 * values[0]:
        return [], inward, dict(status='no_planar_direction', vertices=len(points))
    axis = directions[:, -1]
    if axis[np.argmax(abs(axis))] < 0:
        axis = -axis
    selected, trials = _visibility(geometry, points, planar @ axis, model.probe)
    if not selected:
        return (
            [],
            inward,
            dict(
                status='unresolved_witness_graph', vertices=len(points), trials=trials
            ),
        )
    trace = [points[i] for i in selected]
    route = _simplify(trace, geometry)
    intermediate = (
        {'witness_trace_nm': [list(map(str, p)) for p in trace]} if retain_trace else {}
    )
    return (
        route,
        inward,
        dict(
            status='checked',
            vertices=len(points),
            planar_axis=list(map(float, axis)),
            trials=trials,
            witness_path_nodes=len(selected),
            **measure(model, route),
            **intermediate,
        ),
    )


def _connect_mouth(
    model: Model,
    graph: dict,
    component: dict,
    route: list[Point],
    geometry,
    topo,
    feature: str,
) -> dict:
    (opening,) = component['opening_ids']
    endpoint_points = [
        witness(graph['patches'][i])
        for i in graph['openings'][opening - 1]['patch_ids']
    ]
    sampled = [route[0]]
    for a, b in pairwise(route):
        sampled.extend((point(along(a, sub(b, a), F(1, 2))), b))
    cumulative = list(
        accumulate((dist(a, b) for a, b in pairwise(sampled)), initial=0.0)
    )
    options = sorted(
        (cumulative[i] + dist(p, q), i, q)
        for i, p in enumerate(sampled)
        for q in endpoint_points
    )
    for _, i, q in options:
        if geometry.path_is_clear([sampled[i], q]):
            path = [*sampled[: i + 1], q]
            if not all(segment_is_free(model, a, b) for a, b in pairwise(path)):
                raise ArithmeticError(
                    'The reconstructed escape disagrees with the atom model'
                )
            public = topo.get_feature_route_clearance(feature, puw.quantity(path, 'nm'))
            if public['status'] != 'measured' or public['endpoint_opening_ids'][-1] != [
                opening
            ]:
                raise ArithmeticError(
                    'The recovered route does not reach the original public opening'
                )
            return dict(
                public_status=public['status'],
                opening=opening,
                route_nm=[list(map(str, p)) for p in path],
            )
    return dict(public_status='unresolved')


def _left_span(a: Point, b: Point) -> list[Span]:
    """Restrict a route edge to the registered roof band for validation."""
    if max(a[0], b[0]) <= RIGHT:
        return [(F(0), F(1))]
    if min(a[0], b[0]) >= RIGHT:
        return []
    crossing = (RIGHT - a[0]) / (b[0] - a[0])
    return [(F(0), crossing) if a[0] < RIGHT else (crossing, F(1))]


def _coverage(model: Model, path: list[Point], inward: Point, outer: dict) -> dict:
    mouth = [F(p[0]) for p in outer['path_nm']]
    start, stop = min(p[0] for p in path), max(p[0] for p in path)
    total = [F(0), F(0)]
    blocked_by_hull = 0
    for a, b in pairwise(path):
        direction = sub(b, a)
        normal = cross(direction, inward)
        if not any(normal):
            continue
        unit_upper = _sqrt(dot(normal, normal), 96).upper
        ray = point([3 * model.probe * x / unit_upper for x in normal])
        other = point([-x for x in ray])
        if not all(
            contains(model.domain, along(p, d, F(1)))
            for p in (a, b)
            for d in (ray, other)
        ):
            blocked_by_hull += 1
            continue
        shadow = paired_spans(model, a, b, ray)
        length = _sqrt(dot(direction, direction), 96)
        for i, scale in enumerate((length.lower, length.upper)):
            total[i] += scale * sum(
                (hi - lo for lo, hi in _intersect(shadow[i], _left_span(a, b))), F(0)
            )
    return dict(
        mouth_x_nm=list(map(str, (min(mouth), max(mouth)))),
        course_x_nm=list(map(str, (start, stop))),
        new_left_span_nm=str(max(F(0), min(mouth) - start)),
        wall_pair_below_roof_length_nm=list(map(float, total)),
        out_of_hull_transverse_segments=blocked_by_hull,
    )


def _observe(network, model: Model, *, compact: bool = False) -> dict:
    raw = network.get_topography(
        query=DFNDQuery(
            probe_radius=float(model.probe),
            connectivity_policy='shared_faces',
            dry_adjacency='positive_area',
        ),
        min_size=0,
        workers=1,
        backend='python',
    )
    topo = _topography_from_dfnd_result(None, network, raw)
    data = getattr(topo, 'dfnd')
    _check_model(data, model)
    graph = data.dfn.region_graph
    (component,) = graph['components']
    (opening,) = component['opening_ids']
    (feature,) = [
        feature for feature in topo.values() if feature.feature_type == 'pocket'
    ]
    geometry = ChannelGeometry(data)
    route, inward, course = infer_course(model, geometry, graph, component)
    record = dict(
        model_sha256=model.digest,
        probe_nm=str(model.probe),
        feature=feature.feature_id,
        result_key=data.dfn.parameters['result_key'],
        course=course,
    )
    if compact:
        return record
    if not route or inward is None:
        raise ArithmeticError('The matched groove requires a resolved trial route')
    face_only = infer_frame(model, graph, opening)
    if face_only['status'] != 'inferred':
        raise ArithmeticError('The mouth frame is unresolved on a matched groove')
    # The roof cutoff and the target station enter only after path inference.
    station = _stations(model)['covered_station']
    nearest = min(
        (_closest(station, a, b) for a, b in pairwise(route)),
        key=lambda p: squared(p, station),
    )
    reached = squared(nearest, station) <= model.probe**2 and segment_is_free(
        model, nearest, station
    )
    return record | dict(
        coverage=_coverage(model, route, inward, face_only),
        control=dict(
            station_nm=list(map(str, station)),
            station_direct=_event(model, station, point([-v for v in inward]))['kind']
            == 'hull',
            station_reached=reached,
            nearest_distance_nm=float(_sqrt(squared(nearest, station), 96).upper),
        ),
        mouth_route=_connect_mouth(
            model, graph, component, route, geometry, topo, feature.feature_id
        ),
    )


def study() -> dict:
    """Replay the two matched groove variants and the compact control."""
    records = {}
    for label, source in zip(('open', 'covered'), fixture(), strict=True):
        network = build_network(source)
        records[label] = [
            _observe(network, replace(source, probe=probe)) for probe in PROBES
        ]
    compact = compact_fixture('uniform')
    return dict(
        schema='topomt.benchlab.interior-groove-course/1',
        **records,
        compact=_observe(build_network(compact), compact, compact=True),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())

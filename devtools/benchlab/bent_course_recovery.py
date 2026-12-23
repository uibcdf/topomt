"""Compare interior and aperture routes with the known course of a bent cut."""

import argparse
import gzip
import json
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

from devtools.benchlab import curved_depressions as bends
from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.benchlab.catalog_topology import (
    PDBS,
    _check_public,
    _component_openings,
    read_reference,
)
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.inferred_mouth_frame import CASE
from devtools.benchlab.interior_groove_course import (
    _connect_mouth,
    _simplify,
    infer_course,
)
from devtools.benchlab.probe_access_volumes import _check_model
from devtools.benchlab.wall_extent import _union
from devtools.benchlab.well_collar import build_network
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt.dfnd import DFNDQuery
from topomt.dfnd._channel_geometry import ChannelGeometry
from topomt.dfnd.api import _topography_from_dfnd_result

SOURCE = CASE / 'inferred_frame_v1.json.gz'
Pair = tuple[F, F]
Coordinate = tuple[F, F, F]


def _dot2(a: Pair, b: Pair) -> F:
    return a[0] * b[0] + a[1] * b[1]


def _delta2(a: Pair, b: Pair) -> Pair:
    return a[0] - b[0], a[1] - b[1]


def _path_parameters(
    start: Pair, axis: Pair, first: Pair, last: Pair, tolerance: F
) -> tuple[list[Pair], list[Pair]]:
    # The projection onto the candidate line changes affinely as t varies.
    # Split where its closest point switches between an end and the interior.
    gap = _delta2(start, first)
    edge = _delta2(last, first)
    size = _dot2(edge, edge)
    origin = _dot2(gap, edge) / size if size else F(0)
    slope = _dot2(axis, edge) / size if size else F(0)
    cuts = {F(0), F(1)}
    if slope:
        cuts.update(t for end in (0, 1) if 0 < (t := (end - origin) / slope) < 1)
    inner: list[Pair] = []
    outer: list[Pair] = []
    for lo, hi in pairwise(sorted(cuts)):
        probe = origin + slope * (lo + hi) / 2
        if 0 < probe < 1:
            delta = (gap[0] - origin * edge[0], gap[1] - origin * edge[1])
            velocity = (axis[0] - slope * edge[0], axis[1] - slope * edge[1])
        else:
            delta = _delta2(start, last if probe >= 1 else first)
            velocity = axis
        speed2 = _dot2(velocity, velocity)
        offset2 = _dot2(delta, delta) - tolerance**2
        if not speed2:
            if offset2 <= 0:
                inner.append((lo, hi))
                outer.append((lo, hi))
            continue
        drift = _dot2(delta, velocity)
        reach2 = (drift**2 - speed2 * offset2) / speed2**2
        if reach2 < 0:
            continue
        midpoint = -drift / speed2
        width = _sqrt(reach2, 96)
        inner.append((max(lo, midpoint - width.lower), min(hi, midpoint + width.lower)))
        outer.append((max(lo, midpoint - width.upper), min(hi, midpoint + width.upper)))
    return inner, outer


def coverage(leg: list[Pair], course: list[Pair], tolerance: F) -> list[F]:
    """Bound the fraction of a straight leg within planar distance of a route."""
    first, last = leg
    if first == last or len(course) < 2 or tolerance < 0:
        raise ValueError('Expected a nonzero leg, a route and a nonnegative tolerance')
    axis = _delta2(last, first)
    inner: list[Pair] = []
    outer: list[Pair] = []
    for a, b in pairwise(course):
        low, high = _path_parameters(first, axis, a, b, tolerance)
        inner.extend(low)
        outer.extend(high)
    return [sum((b - a for a, b in _union(spans)), F(0)) for spans in (inner, outer)]


def _fractions(path: list[Coordinate], probe: F) -> dict:
    planar = [(x, y) for x, y, _ in path]
    construction = [(x, y) for x, y in bends.COURSE]
    return {
        str(scale): [
            list(map(str, coverage([a, b], planar, scale * probe)))
            for a, b in pairwise(construction)
        ]
        for scale in (1, 2)
    }


def _receive(network, model: Model):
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
    families = _check_public(topo, graph)
    if families != {'pocket': 1, 'mouth': 1}:
        raise ArithmeticError(
            'The selected DFND output differs from the reference family'
        )
    (component,) = graph['components']
    return topo, data, graph, component, families


def _record_cut(network, model: Model, cut: dict) -> dict:
    topo, data, graph, component, families = _receive(network, model)
    geom = ChannelGeometry(data)
    route, _, observed = infer_course(model, geom, graph, component, retain_trace=True)
    if model.digest != cut['model_sha256']:
        raise ValueError('The frozen aperture route has a different atomic model')
    mouth = [point(list(map(F, p))) for p in cut['frame']['path_nm']]
    if not all(segment_is_free(model, a, b) for a, b in pairwise(mouth)):
        raise ArithmeticError('The aperture route disagrees with the all-atom segments')
    mouth_record = dict(
        chord_free=segment_is_free(model, mouth[0], mouth[-1]),
        legs_by_probe_radii=_fractions(mouth, model.probe),
    )
    if route:
        trace = [point(list(map(F, p))) for p in observed['witness_trace_nm']]
        constrained = _simplify(trace, geom, max_displacement=model.probe / 2)
        if not all(
            segment_is_free(model, a, b)
            for candidate in (trace, constrained)
            for a, b in pairwise(candidate)
        ):
            raise ArithmeticError('A witness route disagrees with the all-atom test')
        (parent,) = [f for f in topo.values() if f.feature_type == 'pocket']
        access = _connect_mouth(
            model, graph, component, route, geom, topo, parent.feature_id
        )
        observed.update(
            chord_free=segment_is_free(model, route[0], route[-1]),
            legs_by_probe_radii=_fractions(route, model.probe),
            trace_legs_by_probe_radii=_fractions(trace, model.probe),
            constrained_legs_by_probe_radii=_fractions(constrained, model.probe),
            constrained_points_nm=[list(map(str, p)) for p in constrained],
            route_status=access['public_status'],
        )
    return dict(
        families=families,
        model_sha256=model.digest,
        probe_nm=str(model.probe),
        mouth=mouth_record,
        interior=observed,
    )


def _corner() -> list[dict]:
    reference = read_reference('edge_cavity')
    records = []
    for profile in reference['profiles']:
        source = catalog_hull_model(PDBS['edge_cavity'], reference, profile)
        topo, data, graph, branch, families = _receive(build_network(source), source)
        incidence = _component_openings(graph, source, profile)
        ((signature, count),) = incidence.items()
        if count != 1 or len(signature) != 1:
            raise ArithmeticError(
                'The reference requires one connected physical opening'
            )
        _, _, trial = infer_course(source, ChannelGeometry(data), graph, branch)
        records.append(
            dict(
                probe_angstrom=profile['probe_angstroms'],
                model_sha256=source.digest,
                families=families,
                opening_hull_planes=len(signature[0]),
                status=trial['status'],
            )
        )
    return records


def study() -> dict:
    """Replay both matched bends and an independently checked corner mouth."""
    with gzip.open(SOURCE, 'rt') as stream:
        frames = json.load(stream)['models']
    records = {}
    for name in ('shallow', 'deep'):
        source = bends.fixture(name)
        network = build_network(source)
        records[name] = [
            _record_cut(network, replace(source, probe=r), frames[name]['cuts'][str(r)])
            for r in bends.PROBES
        ]
    return dict(
        schema='topomt.benchlab.bent-course-recovery/1',
        frame_archive_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        bends=records,
        corner=_corner(),
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())

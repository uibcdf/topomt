"""Try routes sampled on exact inset sections of the shallow bent groove."""

import argparse
from dataclasses import replace
from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path

import networkx as nx  # type: ignore[import-untyped]

from devtools.benchlab import curved_depressions as bends
from devtools.benchlab.bent_course_recovery import _fractions, _receive
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.mouth_frame import _internal_edges, _rectangular_face
from devtools.benchlab.wall_rays import along
from devtools.benchlab.well_collar import build_network
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd.core.probe_regions import ProbeAtlas

DEPTHS = (F(1, 2), F(1), F(3, 2), F(2), F(5, 2))


def _section(atlas: ProbeAtlas, corners: tuple, inward: tuple, depth: F) -> tuple:
    polygon = tuple(along(p, inward, depth) for p in corners)
    return _course_on_polygon(atlas, polygon, inward)


def _course_on_polygon(atlas: ProbeAtlas, polygon: tuple, normal: tuple) -> tuple:
    """Read a checked course on the full finite inset polygon."""
    support = atlas.polygon(tuple(tuple(x * atlas.scale for x in p) for p in polygon))
    edges = _internal_edges(atlas, support, normal)
    if len(support.pieces) != 1 or len(edges) < 2 or not nx.is_connected(edges):
        return [], len(support.pieces), len(edges)
    _, a, b = max(
        (distance, start, end)
        for start, distances in nx.all_pairs_dijkstra_path_length(
            edges, weight='length'
        )
        for end, distance in distances.items()
        if start < end
    )
    path = [
        point([F(x, atlas.scale) for x in p])
        for p in nx.shortest_path(edges, a, b, weight='length')
    ]
    return path, len(support.pieces), len(edges)


def _profile(network, model: Model) -> dict:
    topo, _, graph, component, families = _receive(network, model)
    (oid,) = component['opening_ids']
    opening = graph['openings'][oid - 1]
    frame = _rectangular_face(model, graph, opening['patch_ids'])
    if frame is None:
        raise ValueError('The shallow trial requires its rectangular support')
    corners, _, inward = frame
    (parent,) = [f for f in topo.values() if f.feature_type == 'pocket']
    atlas = ProbeAtlas(
        [a.center for a in model.atoms], [a.radius for a in model.atoms], model.probe
    )
    rows = []
    for scale in DEPTHS:
        route, pieces, vertices = _section(atlas, corners, inward, scale * model.probe)
        row = dict(
            depth_in_probe_radii=str(scale),
            depth_nm=str(scale * model.probe),
            free_section_pieces=pieces,
            vertices=vertices,
            route_status='unresolved',
        )
        if route:
            if not all(segment_is_free(model, a, b) for a, b in pairwise(route)):
                raise ArithmeticError('The section route failed the all-atom check')
            public = topo.get_feature_route_clearance(
                parent.feature_id, puw.quantity(route, 'nm')
            )
            if public['status'] != 'measured' or public['endpoint_opening_ids'] != [
                [],
                [],
            ]:
                raise ArithmeticError(
                    'The section route lacks original interior ownership'
                )
            row.update(
                route_status=public['status'],
                path_nm=[list(map(str, p)) for p in route],
                legs_by_probe_radii=_fractions(route, model.probe),
            )
        rows.append(row)
    return dict(
        probe_nm=str(model.probe),
        model_sha256=model.digest,
        families=families,
        sections=rows,
    )


def study() -> dict:
    """Replay the fixed offset series at 1.4 and 1.6 Å on the shallow cut."""
    source = bends.fixture('shallow')
    network = build_network(source)
    return dict(
        schema='topomt.benchlab.shallow-section-routes/1',
        profiles=[_profile(network, replace(source, probe=p)) for p in bends.PROBES],
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())

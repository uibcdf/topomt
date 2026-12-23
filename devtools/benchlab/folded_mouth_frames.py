"""Build exact face frames and certify transitions across a folded mouth."""

import argparse
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, pairwise
from math import dist
from pathlib import Path

import networkx as nx  # type: ignore[import-untyped]

from devtools.benchlab.bent_course_recovery import _receive
from devtools.benchlab.catalog_reference import catalog_hull_model
from devtools.benchlab.catalog_topology import PDBS, _component_openings, read_reference
from devtools.benchlab.crossing_area import areas
from devtools.benchlab.geometric_votes import _write
from devtools.benchlab.wall_extent import _gaps
from devtools.benchlab.well_collar import build_network
from devtools.reference_validator.model import Model, point
from devtools.reference_validator.power_contracts import domain_planes
from devtools.reference_validator.verify._interval import _sqrt
from devtools.reference_validator.verify.geometry import segment_is_free
from topomt import pyunitwizard as puw
from topomt.dfnd._anchor import _AnchorLookup
from topomt.dfnd._channel_geometry import squared, witness
from topomt.dfnd.core.probe_regions import ProbeAtlas, along, cross, dot, sub

Point = tuple[F, F, F]
Span = tuple[F, F]


@dataclass(frozen=True)
class FaceFrame:
    """A rational chart with an explicit Euclidean metric in its plane."""

    origin: Point
    tangent: Point
    transverse: Point
    normal: Point

    @classmethod
    def from_face(
        cls, plane: tuple, triangle: tuple[Point, Point, Point]
    ) -> 'FaceFrame':
        """Choose a tangent from the carrier and keep the exact hull normal."""
        n = point(plane[:3])
        if not any(n) or any(dot(n, p) != plane[3] for p in triangle):
            raise ValueError('The carrier must lie in a supporting plane')
        first, second, third = triangle
        if not any(cross(sub(second, first), sub(third, first))):
            raise ValueError('A frame needs a positive-area carrier')
        _, a, b = max(
            (squared(a, b), a, b) for a, b in combinations(sorted(triangle), 2)
        )
        u = point(sub(b, a))
        v = point(cross(n, u))
        return cls(triangle[0], u, v, n)

    def project(self, p: Point) -> Span:
        """Return rational coordinates for a point of the chart."""
        offset = sub(p, self.origin)
        if dot(offset, self.normal):
            raise ValueError('The point is outside this plane')
        return (
            dot(offset, self.tangent) / dot(self.tangent, self.tangent),
            dot(offset, self.transverse) / dot(self.transverse, self.transverse),
        )

    def lift(self, q: Span) -> Point:
        """Reconstruct a Cartesian point without rounding."""
        return point(
            [
                p + q[0] * u + q[1] * v
                for p, u, v in zip(
                    self.origin, self.tangent, self.transverse, strict=True
                )
            ]
        )

    def distance_squared(self, a: Span, b: Span) -> F:
        """Measure squared Cartesian distance from intrinsic coordinates."""
        return (b[0] - a[0]) ** 2 * dot(self.tangent, self.tangent) + (
            b[1] - a[1]
        ) ** 2 * dot(self.transverse, self.transverse)


def free_edge(model: Model, a: Point, b: Point) -> tuple[list[Span], list[Span]]:
    """Bound the free parameter intervals after subtracting all atom shadows."""
    d = sub(b, a)
    length2 = dot(d, d)
    if not length2:
        raise ValueError('Expected a nonzero carrier edge')
    inner, outer = [], []
    for atom in model.atoms:
        w = sub(a, atom.center)
        shift = dot(w, d) / length2
        radius2 = ((atom.radius + model.probe) ** 2 - dot(w, w)) / length2 + shift**2
        if radius2 < 0:
            continue
        root = _sqrt(radius2, 96)
        outer.append((max(F(0), -shift - root.upper), min(F(1), -shift + root.upper)))
        inner.append((max(F(0), -shift - root.lower), min(F(1), -shift + root.lower)))
    return _gaps(outer, F(1)), _gaps(inner, F(1))


def _face_inventory(model: Model, patches: list[dict]) -> tuple[dict, dict]:
    centers = {a.source_id: a.center for a in model.atoms}
    hull = domain_planes(model)
    near = defaultdict(list)
    assignment = {}
    for patch in patches:
        points = tuple(centers[i] for i in patch['atom_indices'])
        (plane,) = [h for h in hull if all(dot(h[:3], x) == h[3] for x in points)]
        pid = patch['id']
        assignment[pid] = (plane, points)
        near[plane].append(pid)
    return assignment, near


def _clearance(model: Model, p: Point) -> F:
    return min(
        _sqrt(squared(p, a.center), 96).lower - a.radius - model.probe
        for a in model.atoms
    )


def _nearby(p: Point, q: Point, margin: F) -> Point:
    scale = min(F(1, 2), margin / (4 * _sqrt(squared(p, q), 96).upper))
    return point(along(p, q, scale))


def _positive_support(
    model: Model, a: Point, b: Point, p: Point, faces: list[tuple]
) -> dict:
    margin = _clearance(model, p)
    if margin <= 0:
        raise ArithmeticError('A transition has no positive clearance witness')
    ends = [_nearby(p, e, margin) for e in (a, b)]
    samples = []
    lower_area = []
    for triangle in faces:
        centroid = point([sum(xs) / 3 for xs in zip(*triangle, strict=True)])
        q = _nearby(p, centroid, margin)
        samples.append(q)
        normal = cross(sub(ends[0], q), sub(ends[1], q))
        lower_area.append(_sqrt(dot(normal, normal), 96).lower / 2)
    if min(lower_area) <= 0 or not segment_is_free(model, *samples):
        raise ArithmeticError(
            'The fold did not admit a bilateral triangle and clear chord'
        )
    length = _sqrt(squared(*ends), 96)
    if length.lower <= 0:
        raise ArithmeticError('A blocked or zero-length hull edge cannot join frames')
    return dict(
        edge_ends_nm=[list(map(str, e)) for e in ends],
        certified_length_nm=list(map(str, (length.lower, length.upper))),
        area_lower_nm2=list(map(str, lower_area)),
        face_points_nm=[list(map(str, q)) for q in samples],
        clearance_lower_nm=str(margin),
    )


def _openings_between_faces(
    model: Model, patches: list[dict], inventory: dict, lookup, cid: int
) -> list[dict]:
    carriers = defaultdict(set)
    for item in patches:
        triangle = tuple(item['atom_indices'])
        for edge in combinations(sorted(triangle), 2):
            carriers[edge].add(triangle)
    source = {a.source_id: a.center for a in model.atoms}
    transitions = []
    for edge, sides in sorted(carriers.items()):
        if len(sides) != 2:
            continue
        a, b = (source[i] for i in edge)
        guaranteed, _ = free_edge(model, a, b)
        for lo, hi in guaranteed:
            p = point(along(a, b, (lo + hi) / 2))
            loc = lookup.locate(p)
            pid = sorted(set(loc['patch_ids']) & inventory.keys())
            if len(pid) != 2 or loc['hull'] != 'boundary' or loc['component_id'] != cid:
                raise ArithmeticError(
                    'The two local patches disagree with the gate location'
                )
            first, second = (inventory[i] for i in pid)
            if {tuple(sorted(first[1])), tuple(sorted(second[1]))} != {
                tuple(sorted(source[i] for i in triangle)) for triangle in sides
            }:
                raise ArithmeticError('A transition reached the wrong carriers')
            faces = [first[1], second[1]]
            record = _positive_support(
                model, point(along(a, b, lo)), point(along(a, b, hi)), p, faces
            )
            transitions.append(
                dict(
                    patch_ids=pid,
                    edge_atoms=list(edge),
                    witness_nm=list(map(str, p)),
                    fold=first[0] != second[0],
                    **record,
                )
            )
    return transitions


def _archive_path(topo, feature: str, opening: int, path: list[Point]) -> dict:
    clean = [path[0]]
    for p in path[1:]:
        if p != clean[-1]:
            clean.append(p)
    query = topo.get_feature_route_clearance(feature, puw.quantity(clean, 'nm'))
    if query['status'] != 'measured' or query['endpoint_opening_ids'] != [
        [opening],
        [opening],
    ]:
        raise ArithmeticError('The chart route lost its original public opening')
    return dict(
        public_status=query['status'], path_nm=[list(map(str, p)) for p in clean]
    )


def _checked_patch_points(
    model: Model, atlas: ProbeAtlas, item: dict, gates: list[Point]
) -> set[Point]:
    index = {atom.source_id: i for i, atom in enumerate(model.atoms)}
    support = atlas.support(tuple(sorted(index[i] for i in item['atom_indices'])))
    base = tuple(x * atlas.scale for x in witness(item))
    key = support.locate_free(base)
    candidates = {
        point([F(t, atlas.scale) for t in p])
        for p, label in support.labels.items()
        if label == key
    }
    candidates.update([witness(item), *gates])
    return candidates


def _surface_route(
    model: Model,
    atlas: ProbeAtlas,
    patches: list[dict],
    joins: list[dict],
    planes: dict,
    topo,
    feature: str,
    oid: int,
) -> dict:
    if len(set(planes.values())) == 1:
        return dict(status='single_plane')
    gate_points = defaultdict(list)
    graph = nx.Graph()
    for join in joins:
        a, b = join['patch_ids']
        p = point(list(map(F, join['witness_nm'])))
        gate_points[a].append(p)
        gate_points[b].append(p)
        graph.add_edge((a, p), (b, p), length=0)
    terminals = []
    for patch in patches:
        pid = patch['id']
        points = _checked_patch_points(model, atlas, patch, gate_points[pid])
        seed = (pid, witness(patch))
        terminals.append(seed)
        graph.add_node(seed)
        for a, b in combinations(sorted(points), 2):
            if segment_is_free(model, a, b):
                graph.add_edge((pid, a), (pid, b), length=dist(a, b))
    paths = []
    for a, b in combinations(terminals, 2):
        path = nx.shortest_path(graph, a, b, weight='length')
        order = [planes[pid] for pid, _ in path]
        paths.append((len(set(order)), path, order))
    traversed, selected, order = max(paths, key=lambda row: row[0])
    if traversed != len(set(planes.values())):
        raise ArithmeticError(
            'The chosen chart route does not span the corner controls'
        )
    path_nm = [p for _, p in selected]
    return dict(
        status='checked',
        plane_order=[order[0], *(b for a, b in pairwise(order) if a != b)],
        **_archive_path(topo, feature, oid, path_nm),
    )


def _record(model: Model, expected: dict) -> dict:
    topo, data, graph, component, families = _receive(build_network(model), model)
    ((signature, count),) = _component_openings(graph, model, expected).items()
    if count != 1 or len(signature) != 1:
        raise ArithmeticError('The folded control requires one physical opening')
    (oid,) = component['opening_ids']
    patches = [graph['patches'][i] for i in graph['openings'][oid - 1]['patch_ids']]
    (parent,) = [f for f in topo.values() if f.feature_type == 'pocket']
    assignment, by_plane = _face_inventory(model, patches)
    atlas = ProbeAtlas(
        [a.center for a in model.atoms],
        [a.radius for a in model.atoms],
        model.probe,
    )
    lookup = _AnchorLookup(data, graph, atlas)
    plane_ids, frames = {}, []
    for i, (plane, members) in enumerate(sorted(by_plane.items())):
        corners = assignment[members[0]][1]
        frame = FaceFrame.from_face(plane, corners)
        local = {}
        for pid in members:
            plane_ids[pid] = i
            triangle = assignment[pid][1]
            p = witness(graph['patches'][pid])
            for a, b in combinations((*triangle, p), 2):
                if frame.lift(frame.project(a)) != a or frame.distance_squared(
                    frame.project(a), frame.project(b)
                ) != squared(a, b):
                    raise ArithmeticError('The intrinsic chart distorted geometry')
            scaled = tuple(tuple(v * atlas.scale for v in x) for x in triangle)
            free = areas(atlas, scaled)[tuple(v * atlas.scale for v in p)]
            local[pid] = dict(
                area_nm2=list(map(str, (free.lower, free.upper))),
                witness_uv=list(map(str, frame.project(p))),
            )
        frames.append(
            dict(
                id=i,
                plane=list(map(str, plane)),
                patches=local,
                origin_nm=list(map(str, frame.origin)),
                basis=[list(map(str, x)) for x in (frame.tangent, frame.transverse)],
            )
        )
    joins = _openings_between_faces(model, patches, assignment, lookup, component['id'])
    folds = [join for join in joins if join['fold']]
    for row in folds:
        points = [point(list(map(F, p))) for p in row['face_points_nm']]
        left, right = points
        mid = point(along(left, right, F(1, 2)))
        if any(dot(h[:3], mid) >= h[3] for h in domain_planes(model)):
            raise ArithmeticError(
                'The chord across a fold must enter the hull interior'
            )
        row['interior_chord'] = True
        row.update(_archive_path(topo, parent.feature_id, oid, points))
    return dict(
        probe_angstrom=expected['probe_angstroms'],
        model_sha256=model.digest,
        families=families,
        opening=oid,
        planes=frames,
        folds=folds,
        surface_route=_surface_route(
            model, atlas, patches, joins, plane_ids, topo, parent.feature_id, oid
        ),
    )


def study() -> dict:
    """Replay the independently checked corner cavity at its two probe radii."""
    reference = read_reference('edge_cavity')
    return dict(
        schema='topomt.benchlab.folded-mouth-frames/1',
        profiles=[
            _record(
                catalog_hull_model(PDBS['edge_cavity'], reference, profile), profile
            )
            for profile in reference['profiles']
        ],
    )


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Use a new output path')
    _write(args.output, study())

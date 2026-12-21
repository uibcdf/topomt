"""Independently replay simultaneous cut topology from verified spatial cells."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache

from devtools.benchlab.bend_section_reference import _intersections
from devtools.benchlab.section_partition_reference import _point
from devtools.reference_validator.power_contracts import proposed_planes
from devtools.reference_validator.verify.polytope import (
    _canonical,
    _dimension,
    _dot,
    _evaluate,
    _integer_coordinates,
)
from devtools.reference_validator.verify.power_cells import (
    _edge_clear,
    _geometric_edges,
    _parts,
)


def _clip(cell, plane):
    vertices, edges, support = cell
    heights = {p: _evaluate(plane, p) for p in vertices}
    if min(heights.values()) >= 0:
        return None
    if max(heights.values()) <= 0:
        return cell
    vertices = tuple(
        sorted(
            {
                *[p for p, h in heights.items() if h < 0],
                *_intersections(vertices, edges, heights),
            }
        )
    )
    support = tuple(sorted({*support, plane}))
    edges = _geometric_edges(list(map(_integer_coordinates, vertices)), support)
    return vertices, edges, support


def _sectors(solver, proof, planes):
    atoms = {a.source_id: a for a in solver.model.atoms}
    full = []
    for record, (vertices, edges) in zip(proof['cells'], solver.cells, strict=True):
        if not vertices:
            continue
        declared = proposed_planes(solver.model, atoms.get(record['atom_id']))
        full.append((vertices, edges, tuple(declared[i] for i in record['support'])))
    sectors = {(): (full, ())}
    for plane in planes:
        next_sectors = {}
        for signs, (cells, cuts) in sectors.items():
            for sign in (-1, 1):
                cut = tuple(-sign * v for v in plane)
                pieces = [part for cell in cells if (part := _clip(cell, cut))]
                if pieces:
                    next_sectors[(*signs, sign)] = (pieces, (*cuts, cut))
        sectors = next_sectors
    return sectors


class _FreeSkeleton:
    def __init__(self, solver):
        self.coordinate = cache(_integer_coordinates)
        self.clear = cache(
            lambda a, b: _edge_clear(
                self.coordinate(a), self.coordinate(b), solver.balls
            )
        )

    @staticmethod
    def face(cells, plane, cuts=()):
        for vertices, edges, support in cells:
            points = [p for p in vertices if _evaluate(plane, p) == 0]
            if len(points) < 3 or _dimension(tuple(points)) != 2:
                continue
            if any(all(_evaluate(cut, p) == 0 for p in points) for cut in cuts):
                continue
            positions = {p: i for i, p in enumerate(points)}
            links = [
                (positions[vertices[a]], positions[vertices[b]])
                for a, b in edges
                if vertices[a] in positions and vertices[b] in positions
            ]
            yield points, links, support

    def groups(self, cells):
        nodes = {}
        links = set()
        for vertices, edges, _ in cells:
            local = {
                i: nodes.setdefault(p, len(nodes))
                for i, p in enumerate(vertices)
                if self.clear(p, p)
            }
            for a, b in edges:
                if (
                    a in local
                    and b in local
                    and self.clear(*sorted((vertices[a], vertices[b])))
                ):
                    links.add((local[a], local[b]))
        by_id = list(nodes)
        return [
            tuple(by_id[i] for i in g)
            for g in _parts(list(range(len(nodes))), sorted(links))
        ]

    def locate(self, p, groups):
        (index,) = [
            i
            for i, group in enumerate(groups)
            if any(self.clear(*sorted((p, q))) for q in group)
        ]
        return index


def _hull_openings(solver, skeleton, cells, cuts):
    outlets = defaultdict(set)
    for plane in solver.planes:
        anchors = [
            (p, label)
            for p, label in solver.outlets.items()
            if _evaluate(plane, p) == 0
        ]
        if not anchors:
            continue
        for vertices, _, _ in skeleton.face(cells, plane, cuts):
            for p in vertices:
                if skeleton.clear(p, p):
                    (label,) = {
                        oid for q, oid in anchors if skeleton.clear(*sorted((p, q)))
                    }
                    outlets[p].add(label)
    return outlets


def verify_joint(solver, proof, observed, openings, *, alternatives=None):
    """Match exact free parts, cap fragments, inherited mouths and combined cuts."""
    planes, caps, selected = [], [], []
    for row in observed['planes']:
        stations = [_point(p) for p in row['stations_nm']]
        n = _point(row['normal'])
        planes.append(_canonical((*n, F(row['offset_nm']))))
        cap = solver.cut(stations[0], n)
        caps.append(cap)
        selected.append({cap.locate(p) for p in stations})
    sectors = _sectors(solver, proof, planes)
    skeleton = _FreeSkeleton(solver)
    sector_groups, ids, mouth_labels = {}, {}, {}
    for signs, (cells, cuts) in sectors.items():
        groups = skeleton.groups(cells)
        sector_groups[signs] = groups
        hull = _hull_openings(solver, skeleton, cells, cuts)
        for i, group in enumerate(groups):
            index = ids[signs, i] = len(ids)
            mouth_labels[index] = {openings[o] for p in group for o in hull[p]}

    def locate(p, signs):
        return ids[signs, skeleton.locate(p, sector_groups[signs])]

    edges, section_groups = {}, {}
    for signs, (cells, _) in sectors.items():
        for i, plane in enumerate(planes):
            other = (*signs[:i], 1, *signs[i + 1 :])
            if signs[i] > 0 or other not in sectors:
                continue
            groups = skeleton.groups(skeleton.face(cells, plane))
            section_groups[signs, i] = groups
            for j, group in enumerate(groups):
                p = group[0]
                edges[signs, i, j] = (
                    locate(p, signs),
                    locate(p, other),
                    caps[i].locate(p) in selected[i],
                )

    native = {}
    for pid, row in observed['parts'].items():
        label = native[pid] = locate(_point(row['witness_nm']), tuple(row['sector']))
        if mouth_labels[label] != set(row['opening_ids']):
            raise ArithmeticError('Independent clipped opening incidence disagrees')
    connected = _parts(list(mouth_labels), [(a, b) for a, b, _ in edges.values()])
    first = next(iter(native.values()))
    (parent,) = [g for g in connected if first in g]
    if sorted(native.values()) != parent:
        raise ArithmeticError('Independent clipped components disagree')
    expected = {k: link for k, link in edges.items() if link[0] in parent}
    native_edges, portal_ids, patch_ids = {}, {}, {}
    for portal, row in observed['portals'].items():
        a, b = row['part_ids']
        signs = tuple(observed['parts'][a]['sector'])
        i = row['plane_id']
        p = _point(row['witness_nm'])
        j = skeleton.locate(p, section_groups[signs, i])
        key = signs, i, j
        if key in native_edges:
            raise ArithmeticError(
                'Multiple native fragments match one reference portal'
            )
        native_edges[key] = native[a], native[b], row['blocked']
        if alternatives is not None:
            portal_ids[key] = portal
            patch_ids[key] = i, caps[i].locate(p)
    if expected != native_edges:
        raise ArithmeticError('Independent cap fragments or selected patches disagree')
    groups = _parts(parent, [(a, b) for a, b, cut in expected.values() if not cut])
    surviving = sorted(
        sorted(native[i] for i in g['part_ids'])
        for g in observed['remaining_components']
    )
    if groups != surviving:
        raise ArithmeticError('Independent surviving components disagree')
    result = dict(
        parts=len(parent),
        portals=len(expected),
        blocked=sum(cut for _, _, cut in expected.values()),
        surviving_components=len(groups),
        certificate_sha256=solver.checker.result['certificate_sha256'],
    )
    if alternatives is not None:
        result['alternative_components'] = {}
        for name, (stations, comparison) in alternatives.items():
            chosen = set()
            for p, n in stations:
                plane = _canonical((*n, _dot(n, p)))
                if next(v for v in plane[:3] if v) < 0:
                    plane = tuple(-v for v in plane)
                i = planes.index(plane)
                chosen.add((i, caps[i].locate(p)))
            blocked = {k for k, hit in patch_ids.items() if hit in chosen}
            groups = _parts(
                parent,
                [(a, b) for k, (a, b, _) in expected.items() if k not in blocked],
            )
            actual = sorted(
                sorted(native[i] for i in g['part_ids']) for g in comparison['pieces']
            )
            if groups != actual or {portal_ids[k] for k in blocked} != set(
                comparison['blocked_portals']
            ):
                raise ArithmeticError(
                    f'Independent alternative partition disagrees: {name}'
                )
            result['alternative_components'][name] = len(groups)
    return result

"""Qualify exact whole-group relief on dry carriers of a captured center hull."""

import json
from collections import defaultdict
from dataclasses import replace
from fractions import Fraction as F
from itertools import combinations, pairwise
from typing import Literal

from scipy.spatial import ConvexHull, QhullError  # type: ignore[import-untyped]

from topomt._ackredit import _payload, operation, scientific_call
from topomt.topography.dry_relief_support import (
    DryReliefAssessment,
    DryReliefCarrier,
    DryReliefDiscovery,
    DryReliefOverlap,
    DryReliefPartition,
    DryReliefPiece,
)
from topomt.topography.spatial_support import SpatialContext, SpatialSupport

from .core._homogeneous import cartesian, homogeneous
from .core.probe_regions import Partition, ProbeAtlas, _cap, cross, dot, height, sub
from .core.section_partition import _hull, integer_plane, opposite, solid_clip
from .data import DFNDData
from .face_contacts import _checked_graph
from .identity import _digest


class _UnavailableReference(ValueError):
    """The retained centers did not provide a full-dimensional reference."""


def _clipped(shell, planes):
    for plane in planes:
        shell = solid_clip(shell, plane)
        if not shell:
            break
    return shell


def _vertex_mean(vertices):
    return tuple(F(sum(coord), len(vertices)) for coord in zip(*vertices, strict=True))


def _oriented_face_vertices(shell, center):
    by_plane: dict[tuple, set] = defaultdict(set)
    for face in shell:
        a, *others = [cartesian(p) for p in face]
        for b, c in pairwise(others):
            normal = cross(sub(b, a), sub(c, a))
            if any(normal):
                plane = integer_plane(normal, dot(normal, a))
                if height(plane, center) > 0:
                    plane = opposite(plane)
                by_plane[plane].update((a, *others))
                break
    return by_plane


def _convex_piece(shell):
    """Recover extreme face polygons and exact volume in the clipping frame."""
    vertices = {cartesian(p) for face in shell for p in face}
    if len(vertices) < 4:
        return (), F(0)
    center = _vertex_mean(vertices)
    by_plane = _oriented_face_vertices(shell, center)
    polygons = tuple(_cap(by_plane[p], p[0]) for p in sorted(by_plane))
    # Each boundary triangle spans a nonoverlapping pyramid to the interior
    # mean. Absolute determinants avoid assumptions about cyclic winding.
    volume = F(0)
    for a, *others in polygons:
        for b, c in pairwise(others):
            volume += (
                abs(dot(sub(a, center), cross(sub(b, center), sub(c, center)))) / 6
            )
    return polygons, volume


def _reference(full_hull, network, atlas, removed):
    """Propose reference faces with Qhull and verify their exact intersection."""
    retained = [
        i
        for i, source in enumerate(network.atom_indices_map)
        if int(source) not in removed
    ]
    if len(retained) < 4:
        raise _UnavailableReference(
            'A full-dimensional reference needs at least four retained centers.'
        )
    try:
        candidate = scientific_call('qhull', ConvexHull, network.atom_coords[retained])
    except QhullError as exc:
        raise _UnavailableReference(
            'Unable to construct a full-dimensional reference hull.'
        ) from exc
    points = [atlas.xyz[i] for i in retained]
    planes = set()
    for ia, ib, ic in candidate.simplices:
        a, b, c = points[ia], points[ib], points[ic]
        normal = cross(sub(b, a), sub(c, a))
        if not any(normal):
            raise ValueError('Reference hull has a degenerate supporting face.')
        plane = integer_plane(normal, dot(normal, a))
        signs = [height(plane, p) for p in points]
        if min(signs) >= 0:
            plane, signs = opposite(plane), [-x for x in signs]
        if max(signs) > 0 or min(signs) >= 0:
            raise ValueError(
                'A proposed reference face is not supported by its retained centers.'
            )
        planes.add(plane)
    ordered = tuple(sorted(planes))
    polygons, volume = _convex_piece(_clipped(full_hull, ordered))
    # Both inclusions are exact: all retained centers pass the supporting
    # inequalities, and all extreme vertices of the intersection are centers.
    if not volume or not set().union(*polygons) <= set(points):
        raise ValueError('Unable to certify equality to the retained center hull.')
    return ordered, volume


def _flatten(point, axis):
    return tuple(0 if i == axis else x for i, x in enumerate(point))


def _outline(points, axis):
    normal = tuple(int(i == axis) for i in range(3))
    return _cap({_flatten(p, axis) for p in points}, normal)


def _inside_outline(hull, p, axis):
    along = [i for i in range(3) if i != axis]
    # The canonical hull winds counterclockwise in the two retained axes.
    return len(hull) >= 3 and all(
        (b[along[0]] - a[along[0]]) * (p[along[1]] - a[along[1]])
        > (b[along[1]] - a[along[1]]) * (p[along[0]] - a[along[0]])
        for a, b in pairwise((*hull, hull[0]))
    )


def _connected(shell, displaced):
    cuts = [solid_clip(shell, opposite(p)) for p in displaced]
    groups = Partition(range(len(cuts)))
    for i, j in combinations(range(len(cuts)), 2):
        if solid_clip(cuts[i], opposite(displaced[j])):
            groups.join(i, j)
    return len(groups.groups()) == 1


def _carriers(data, atlas, inventory, cuts):
    carriers = []
    for tid, cell in inventory['cells'].items():
        corners = [atlas.xyz[i] for i in data.network.tetra_atoms[tid]]
        if not any(height(plane, p) > 0 for plane in cuts for p in corners):
            continue
        remaining = tuple(combinations(map(homogeneous, corners), 3))
        pieces = []
        for plane in cuts:
            faces, volume = _convex_piece(solid_clip(remaining, opposite(plane)))
            if volume:
                physical_faces = tuple(
                    tuple(tuple(F(x, atlas.scale) for x in p) for p in polygon)
                    for polygon in faces
                )
                pieces.append(DryReliefPiece(physical_faces, volume / atlas.scale**3))
            remaining = solid_clip(remaining, plane)
            if not remaining:
                break
        if pieces:
            carriers.append(
                DryReliefCarrier(tid, tuple(cell['atom_indices']), tuple(pieces))
            )
    return tuple(carriers)


def _partition(shell, network, atlas, hypotheses, whole, residual):
    a, b = [_reference(shell, network, atlas, set(ids)) for ids in hypotheses]
    common_inside = _convex_piece(_clipped(shell, (*a[0], *b[0])))[1]
    overlap = whole - a[1] - b[1] + common_inside
    outside_a, outside_b = whole - a[1], whole - b[1]
    unassigned = common_inside - residual
    if (
        not 0 <= overlap <= min(outside_a, outside_b)
        or unassigned < 0
        or outside_a + outside_b - overlap + unassigned != whole - residual
    ):
        raise ArithmeticError(
            'The exact alternative volumes do not conserve their group extent.'
        )
    scale = atlas.scale**3
    return DryReliefPartition(
        hypotheses,
        (outside_a / scale, outside_b / scale),
        overlap / scale,
        unassigned / scale,
        'complete_fixed_partition' if overlap == unassigned == 0 else 'unresolved',
    )


def _context(data):
    _, key = _checked_graph(data)
    network = data.network
    query = data.dfn.query
    source = data.input_context
    mesh = _digest('mesh', (network.substrate_key, network.tetra_atoms))
    return SpatialContext(
        source.source_id, source.structure_index, mesh, key, query.probe_radius
    )


def _assess(data, report, atlas, shell, hypotheses, inventory=None):
    network = data.network
    removed = set(report.atom_indices)
    planes, residual = _reference(shell, network, atlas, removed)
    whole = _convex_piece(shell)[1]
    cap = whole - residual
    if cap < 0:
        raise ArithmeticError(
            'The reference hull has more volume than the captured hull.'
        )
    if not cap:
        return replace(report, status='no_relief', volume_nm3=F(0))
    raised, retained = [], []
    for i, p in zip(network.atom_indices_map, atlas.xyz, strict=True):
        (raised if int(i) in removed else retained).append(p)
    axis_index = 'xyz'.index(report.axis)
    outline = _outline(retained, axis_index)
    displaced = tuple(p for p in planes if any(height(p, v) > 0 for v in raised))
    if (
        any(p[0][axis_index] <= 0 for p in displaced)
        or not all(any(height(p, v) > 0 for p in displaced) for v in raised)
        or not all(_inside_outline(outline, v, axis_index) for v in raised)
    ):
        return report
    if not _connected(shell, displaced):
        return replace(report, status='disconnected')
    if inventory is None:
        inventory = data.get_face_contacts()
    carriers = _carriers(data, atlas, inventory, displaced)
    volume = cap / atlas.scale**3
    if sum(piece.volume_nm3 for piece in carriers) != volume:
        raise ArithmeticError(
            'The carrier measure differs from the exact hull difference.'
        )
    carrier_ids = {c.tetrahedron_id for c in carriers}
    if any(inventory['cells'][tid]['state'] != 'dry' for tid in carrier_ids):
        return replace(report, status='wet_carrier')
    if not any(
        carrier_ids.issubset(bank.node_indices) for bank in data.dfn.components.dry
    ):
        return report
    # The union of the exterior pieces needs every displaced halfspace.
    reference_planes = tuple((n, F(b, atlas.scale)) for n, b in displaced)
    support_key = _digest(
        'dry-relief',
        (report.atom_indices, report.axis, [(n, str(b)) for n, b in reference_planes]),
    )
    support = SpatialSupport('dfnd', report.context, 'dry_relief_volume', support_key)
    partition = (
        None
        if hypotheses is None
        else _partition(shell, network, atlas, hypotheses, whole, residual)
    )
    return replace(
        report,
        status='measured',
        reference_planes=reference_planes,
        volume_nm3=volume,
        carriers=carriers,
        partition=partition,
        support=support,
    )


def _evaluate(data, ids, axis, hypotheses):
    context = _context(data)
    report = DryReliefAssessment(context, ids, axis, 'unsupported_geometry')
    if data.dfn.query.dry_adjacency != 'positive_area':
        return report
    network = data.network
    atlas = ProbeAtlas(network.atom_coords, network.atom_radii, context.probe_radius_nm)
    return _assess(data, report, atlas, _hull(network, atlas)[1], hypotheses)


def _positive_faces(network, atlas, inventory, direction):
    """Read the exposed mesh triangles with a positive outward component."""
    for row in inventory['pieces'].values():
        if row['kind'] not in ('dry_hull', 'wet_hull'):
            continue
        (side,) = row['sides']
        tid, slot = side['tetrahedron_id'], side['local_face_index']
        face = tuple(sorted(map(int, network.face_atom_keys_per_tet_face[tid, slot])))
        tetrahedron = tuple(sorted(map(int, network.tetra_atoms[tid])))
        normal, offset = atlas.planes(tetrahedron)[face]
        if normal[direction] > 0:
            yield (
                side['atom_indices'],
                tuple(atlas.xyz[i] for i in face),
                (normal, offset),
            )


def _on_triangle(p, triangle, plane):
    if height(plane, p) != 0:
        return False
    normal = plane[0]
    # The triangle's edge signs may all be positive or all negative,
    # depending on the order of its captured vertices.
    signs = [
        dot(normal, cross(sub(b, a), sub(p, a)))
        for a, b in pairwise(triangle + triangle[:1])
    ]
    return min(signs) >= 0 or max(signs) <= 0


def _roof_groups(raised, positions, faces):
    groups = Partition(sorted(raised))
    vertices = {i for ids, _, _ in faces for i in ids}
    unused = raised - vertices
    for ids, triangle, plane in faces:
        # Check exact coplanar sites that the triangulation omitted as vertices.
        members = sorted(
            raised.intersection(ids)
            | {i for i in unused if _on_triangle(positions[i], triangle, plane)}
        )
        for a, b in pairwise(members):
            groups.join(a, b)
    return tuple(sorted(tuple(g) for g in groups.groups()))


def _tip_hypotheses(group, positions, direction):
    """The two extrema of a collinear projected set define an optional split."""
    by_position = defaultdict(list)
    for i in group:
        by_position[_flatten(positions[i], direction)].append(i)
    extremes = _outline(by_position, direction)
    if len(extremes) == 2 and all(len(by_position[p]) == 1 for p in extremes):
        a, b = sorted(by_position[p][0] for p in extremes)
        return (a,), (b,)
    return None


def _overlaps(candidates, shell, atlas):
    """Measure candidate intersections only when there is a shared carrier."""
    measured = [
        (candidate, {c.tetrahedron_id for c in candidate.carriers})
        for candidate in candidates
        if candidate.volume_nm3 is not None and candidate.support is not None
    ]
    if len(measured) < 2:
        return ()
    conflicts = []
    whole = _convex_piece(shell)[1] / atlas.scale**3
    for (a, a_carriers), (b, b_carriers) in combinations(measured, 2):
        if not a_carriers.intersection(b_carriers):
            continue
        common_inside = (
            _convex_piece(
                _clipped(
                    shell,
                    [
                        integer_plane(n, offset * atlas.scale)
                        for n, offset in (*a.reference_planes, *b.reference_planes)
                    ],
                )
            )[1]
            / atlas.scale**3
        )
        volume = a.volume_nm3 + b.volume_nm3 - whole + common_inside
        if not 0 <= volume <= min(a.volume_nm3, b.volume_nm3):
            raise ArithmeticError(
                'Candidate overlap does not conserve the dry relief extents.'
            )
        if volume:
            conflicts.append(DryReliefOverlap((a.atom_indices, b.atom_indices), volume))
    return tuple(conflicts)


def _discover(data, axis):
    context = _context(data)
    if data.dfn.query.dry_adjacency != 'positive_area':
        return DryReliefDiscovery(context, axis, 'unsupported_geometry')
    network = data.network
    atlas = ProbeAtlas(network.atom_coords, network.atom_radii, context.probe_radius_nm)
    planes, shell = _hull(network, atlas)
    positions = dict(zip(map(int, network.atom_indices_map), atlas.xyz, strict=True))
    direction = 'xyz'.index(axis)
    outline = _outline(positions.values(), direction)
    upper = [plane for plane in planes if plane[0][direction] > 0]
    interior = {
        i
        for i, p in positions.items()
        if _inside_outline(outline, p, direction)
        and any(height(plane, p) == 0 for plane in upper)
    }
    if not interior:
        return DryReliefDiscovery(context, axis, 'no_candidates')
    try:
        retained, _ = _reference(shell, network, atlas, interior)
    except _UnavailableReference:
        return DryReliefDiscovery(context, axis, 'unsupported_geometry')
    raised = {
        i
        for i in interior
        if any(
            height(plane, positions[i]) > 0
            for plane in retained
            if plane[0][direction] > 0
        )
    }
    if not raised:
        return DryReliefDiscovery(context, axis, 'no_candidates')
    inventory = data.get_face_contacts()
    faces = tuple(_positive_faces(network, atlas, inventory, direction))
    candidates = tuple(
        _assess(
            data,
            DryReliefAssessment(context, group, axis, 'unsupported_geometry'),
            atlas,
            shell,
            _tip_hypotheses(group, positions, direction),
            inventory,
        )
        for group in _roof_groups(raised, positions, faces)
    )
    return DryReliefDiscovery(
        context, axis, 'assessed', candidates, _overlaps(candidates, shell, atlas)
    )


def _discover_dry_reliefs(
    data: DFNDData,
    axis: Literal['x', 'y', 'z'],
) -> DryReliefDiscovery:
    with operation(
        'component_analysis', target='topomt.Topography.discover_dry_reliefs'
    ) as state:
        report = _discover(data, axis)
        state['result'] = report
    return replace(report, attribution_json=json.dumps(_payload(state), sort_keys=True))


def _dry_relief(
    data: DFNDData,
    ids: tuple[int, ...],
    axis: Literal['x', 'y', 'z'],
    hypotheses: tuple[tuple[int, ...], tuple[int, ...]] | None,
) -> DryReliefAssessment:
    with operation(
        'component_analysis', target='topomt.Topography.evaluate_dry_relief'
    ) as state:
        report = _evaluate(data, ids, axis, hypotheses)
        state['result'] = report
    return replace(report, attribution_json=json.dumps(_payload(state), sort_keys=True))

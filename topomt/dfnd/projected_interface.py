"""Exact projected supports on the qualified two-rectangle dry geometry."""

import json
from dataclasses import replace
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from typing import Literal

from topomt._ackredit import _payload, operation
from topomt.topography.interface_support import (
    InterfaceAssociation,
    InterfaceSectionPiece,
    ProjectedInterfaceAssessment,
)
from topomt.topography.spatial_support import SpatialContext, SpatialSupport

from .core._homogeneous import homogeneous
from .core.probe_regions import ProbeAtlas, _cap, _clip, cross, dot, sub
from .core.section_partition import face_polygon, integer_plane, solid_clip
from .data import DFNDData
from .face_contacts import _checked_graph
from .identity import _digest


def _rectangle(points, axis):
    tangent = [k for k in range(3) if k != axis]
    heights = {p[axis] for p in points}
    footprint = {(p[tangent[0]], p[tangent[1]]) for p in points}
    a, b = (sorted(set(values)) for values in zip(*footprint, strict=True))
    if len(heights) != 1 or len(a) != 2 or len(b) != 2 or len(footprint) != 4:
        return None
    return heights.pop(), (a, b)


def _projection(first, second, axis, normal):
    height_a, bounds_a = first
    height_b, bounds_b = second
    gap = abs(height_a - height_b)
    middle = (height_a + height_b) / 2
    tangent = [k for k in range(3) if k != axis]
    limits = [
        (max(a[0], b[0]), min(a[1], b[1]))
        for a, b in zip(bounds_a, bounds_b, strict=True)
    ]
    widths = [hi - lo for lo, hi in limits]
    if min(widths) < 0:
        return gap, middle, None, (), F(0)
    points = set()
    for u, v in product(*limits):
        xyz = [middle] * 3
        xyz[tangent[0]], xyz[tangent[1]] = u, v
        points.add(tuple(xyz))
    polygon = _cap(points, normal)
    dimension = sum(w > 0 for w in widths)
    return gap, middle, dimension, polygon, widths[0] * widths[1]


def _intersect(subject, boundary, normal):
    for a, b in pairwise((*boundary, boundary[0])):
        n = cross(sub(b, a), normal)
        clipped = _clip([subject], (n, dot(n, a)), False)
        if not clipped:
            return ()
        (subject,) = clipped
    return subject


def _area(polygon, axis):
    if len(polygon) < 3:
        return F(0)
    return abs(sum(cross(a, b)[axis] for a, b in pairwise((*polygon, polygon[0])))) / 2


def _dry_section(data, inventory, middle, polygon, normal, axis, area):
    network = data.network
    atlas = ProbeAtlas(
        network.atom_coords, network.atom_radii, data.dfn.query.probe_radius
    )
    section = integer_plane(normal, normal[axis] * middle * atlas.scale)
    pieces = []
    for tid, cell in inventory['cells'].items():
        corners = [homogeneous(atlas.xyz[i]) for i in network.tetra_atoms[tid]]
        shell = tuple(combinations(corners, 3))
        face = face_polygon(solid_clip(shell, section), section)
        physical = tuple(tuple(F(x, atlas.scale) for x in p) for p in face)
        if not _area(physical, axis):
            continue
        inside = _intersect(physical, polygon, normal)
        area_inside = _area(inside, axis)
        if area_inside:
            pieces.append(
                InterfaceSectionPiece(
                    tid, tuple(cell['atom_indices']), inside, area_inside
                )
            )
    if sum(p.area_nm2 for p in pieces) != area or any(
        _area(_intersect(a.polygon_nm, b.polygon_nm, normal), axis)
        for a, b in combinations(pieces, 2)
    ):
        raise ArithmeticError(
            'The captured dry section does not cover the projected patch once.'
        )
    return tuple(pieces)


def _evaluate(
    data: DFNDData,
    association: InterfaceAssociation,
    axis: Literal['x', 'y', 'z'],
    maximum_gap_nm: F,
) -> ProjectedInterfaceAssessment:
    graph, result = _checked_graph(data)
    source = data.input_context
    if (
        source is None
        or source.source_id != association.source_id
        or source.structure_index != association.structure_index
    ):
        raise ValueError('The declaration belongs to a different captured input.')
    mesh = _digest('mesh', (data.network.substrate_key, data.network.tetra_atoms))
    context = SpatialContext(
        source.source_id,
        source.structure_index,
        mesh,
        result,
        data.dfn.query.probe_radius,
    )
    report = ProjectedInterfaceAssessment(
        association.association_id,
        context,
        axis,
        maximum_gap_nm,
        'unsupported_geometry',
    )
    participants = [p.atom_indices for p in association.participants]
    if (
        any(len(ids) != 4 for ids in participants)
        or set().union(*participants) != set(map(int, source.atom_indices))
        or graph['components']
        or data.dfn.query.dry_adjacency != 'positive_area'
        or len(data.dfn.components.dry) != 1
    ):
        return report
    axis_index = 'xyz'.index(axis)
    # _cap orders the two remaining axes in increasing index order, so
    # the oriented normal is negative for an xz polygon.
    normal = tuple(
        (-1 if axis_index == 1 else 1) if i == axis_index else 0 for i in range(3)
    )
    xyz = {
        int(i): tuple(map(F, p))
        for i, p in zip(
            data.network.atom_indices_map, data.network.atom_coords, strict=True
        )
    }
    a, b = (_rectangle([xyz[i] for i in ids], axis_index) for ids in participants)
    if a is None or b is None or a[0] == b[0]:
        return report
    gap, middle, dimension, polygon, area = _projection(a, b, axis_index, normal)
    report = replace(
        report,
        gap_nm=gap,
        projection_dimension=dimension,
        polygon_nm=polygon,
        projected_area_nm2=area,
    )
    if gap > maximum_gap_nm:
        return replace(report, status='gap_excluded')
    if dimension is None:
        return replace(report, status='empty')
    if dimension < 2:
        return replace(report, status='zero_area', area_nm2=F(0))
    inventory = data.get_face_contacts()
    if any(row['state'] != 'dry' for row in inventory['cells'].values()):
        return report
    pieces = _dry_section(data, inventory, middle, polygon, normal, axis_index, area)
    key = _digest(
        'interface-patch',
        (association.association_id, axis, [[str(x) for x in p] for p in polygon]),
    )
    support = SpatialSupport('dfnd', context, 'projected_interface_patch', key)
    return replace(
        report, status='measured', area_nm2=area, carriers=pieces, support=support
    )


def _projected_interface(
    data: DFNDData,
    association: InterfaceAssociation,
    axis: Literal['x', 'y', 'z'],
    maximum_gap_nm: F,
) -> ProjectedInterfaceAssessment:
    with operation(
        'component_analysis', target='topomt.Topography.evaluate_projected_interface'
    ) as state:
        assessment = _evaluate(data, association, axis, maximum_gap_nm)
        state['result'] = assessment
    return replace(
        assessment, attribution_json=json.dumps(_payload(state), sort_keys=True)
    )

"""Exact projected supports of captured planar participant footprints."""

import json
from collections.abc import Iterable
from dataclasses import replace
from fractions import Fraction as F
from itertools import combinations, pairwise, product
from math import isqrt, sqrt
from typing import Literal

from topomt._ackredit import _payload, operation
from topomt.topography.interface_support import (
    InterfaceAssociation,
    InterfaceSectionPiece,
    ProjectedInterfaceAssessment,
    SubfootprintGroups,
)
from topomt.topography.spatial_support import SpatialContext, SpatialSupport

from .core._homogeneous import homogeneous
from .core.probe_regions import ProbeAtlas, _cap, _clip, cross, dot, sub
from .core.section_partition import face_polygon, integer_plane, plane_value, solid_clip
from .data import DFNDData
from .face_contacts import _checked_graph
from .feature_section_partition import _normal
from .identity import _digest


def _direction(axis, normal):
    axes = ('x', 'y', 'z')
    if (axis is None) == (normal is None):
        raise ValueError('Supply exactly one projection axis or normal.')
    if axis is not None:
        if axis not in axes:
            raise ValueError("The projection axis must be 'x', 'y' or 'z'.")
        return axis, tuple(int(a == axis) for a in axes)
    try:
        direction, _ = integer_plane(_normal(normal), F(0))
    except (TypeError, ValueError) as exc:
        raise ValueError(
            'Expected a nonzero, finite normal with three components.'
        ) from exc
    if next(v for v in direction if v) < 0:
        direction = tuple(-v for v in direction)
    # A Cartesian vector and its named axis describe the same patch identity.
    matching = [name for name, value in zip(axes, direction, strict=True) if value]
    return (matching[0] if len(matching) == 1 else None), direction


def _root(square):
    n, d = isqrt(square.numerator), isqrt(square.denominator)
    if n * n == square.numerator and d * d == square.denominator:
        return F(n, d)
    return sqrt(square)


def _footprint(points, normal):
    heights = {dot(normal, p) for p in points}
    if len(heights) != 1:
        return None
    footprint = _cap(set(points), normal)
    if len(footprint) < 3:
        return None
    return heights.pop(), footprint


def _footprints(groups, xyz, normal):
    footprints = [_footprint([xyz[i] for i in group], normal) for group in groups]
    if any(part is None for part in footprints):
        return None
    heights, polygons = zip(*footprints, strict=True)
    if len(set(heights)) != 1:
        return None
    return heights[0], polygons


def _projection(first, second, normal, axis):
    height_a, footprint_a = first
    height_b, footprint_b = second
    norm_squared = dot(normal, normal)
    gap_squared = (height_a - height_b) ** 2 / norm_squared
    middle = (height_a + height_b) / 2

    def translated(footprint, height):
        shift = (middle - height) / norm_squared
        return tuple(
            tuple(x + shift * n for x, n in zip(p, normal, strict=True))
            for p in footprint
        )

    intersections = (
        _intersect(a, b, normal)
        for a, b in product(
            [translated(polygon, height_a) for polygon in footprint_a],
            [translated(polygon, height_b) for polygon in footprint_b],
        )
    )
    return gap_squared, middle, _disjoint_projection(intersections, normal, axis)


def _intersect(subject, boundary, normal):
    for a, b in pairwise((*boundary, boundary[0])):
        n = cross(sub(b, a), normal)
        clipped = _clip([subject], (n, dot(n, a)), False)
        if not clipped:
            return ()
        (subject,) = clipped
    return _cap(set(subject), normal)


def _area(polygon, axis):
    if len(polygon) < 3:
        return F(0)
    return abs(sum(cross(a, b)[axis] for a, b in pairwise((*polygon, polygon[0])))) / 2


def _subtract(subject, boundary, normal, axis):
    """Yield the convex parts of subject outside a convex boundary."""
    if not _area(_intersect(subject, boundary, normal), axis):
        yield subject
        return
    for a, b in pairwise(boundary + boundary[:1]):
        n = cross(sub(b, a), normal)
        offset = dot(n, a)
        # Only the inside passes to the next edge, so outside pieces
        # have disjoint interiors even when two boundary edges intersect them.
        outside = _clip([subject], (tuple(-v for v in n), -offset), False)
        if outside:
            (polygon,) = outside
            polygon = _cap(set(polygon), normal)
            if _area(polygon, axis):
                yield polygon
        inside = _clip([subject], (n, offset), False)
        if not inside:
            break
        (subject,) = inside


def _disjoint_projection(intersections, normal, axis):
    fragments = sorted({p for p in intersections if p})
    parts = []
    for polygon in fragments:
        if not _area(polygon, axis):
            continue
        remaining = [polygon]
        for covered in parts:
            remaining = [
                piece
                for region in remaining
                for piece in _subtract(region, covered, normal, axis)
            ]
            if not remaining:
                break
        parts.extend(remaining)
    return tuple(sorted(parts) if parts else fragments)


def _section_cover(data, inventory, middle, polygons, normal, axis, area):
    network = data.network
    atlas = ProbeAtlas(
        network.atom_coords, network.atom_radii, data.dfn.query.probe_radius
    )
    section = integer_plane(normal, middle * atlas.scale)
    area_factor_squared = F(dot(normal, normal), normal[axis] ** 2)
    pieces = []
    opposite_contacts = []
    wet_carriers = set()
    covered = F(0)
    for tid, cell in inventory['cells'].items():
        corners = [homogeneous(atlas.xyz[i]) for i in network.tetra_atoms[tid]]
        signed = [plane_value(section, p) for p in corners]
        low, high = min(signed), max(signed)
        if low > 0 or high < 0:
            continue
        shell = tuple(combinations(corners, 3))
        # For an entire face on the plane, only the negative side owns
        # area. The positive side still contributes to dry qualification.
        face = face_polygon(solid_clip(shell, section) if low < 0 else shell, section)
        physical = tuple(tuple(F(x, atlas.scale) for x in p) for p in face)
        if not _area(physical, axis):
            continue
        for polygon in polygons:
            inside = _intersect(physical, polygon, normal)
            area_inside = _area(inside, axis)
            if not area_inside:
                continue
            if cell['state'] == 'wet':
                wet_carriers.add(tid)
            piece = InterfaceSectionPiece(
                tid,
                tuple(cell['atom_indices']),
                inside,
                _root(area_inside**2 * area_factor_squared),
            )
            if low < 0:
                covered += area_inside
                pieces.append(piece)
            else:
                opposite_contacts.append(piece)
    if covered != area or any(
        _area(_intersect(a.polygon_nm, b.polygon_nm, normal), axis)
        for a, b in combinations(pieces, 2)
    ):
        raise ArithmeticError(
            'The captured section does not cover the projected patch once.'
        )
    return tuple(pieces), tuple(opposite_contacts), tuple(sorted(wet_carriers))


def _evaluate(
    data: DFNDData,
    association: InterfaceAssociation,
    axis: Literal['x', 'y', 'z'] | None,
    normal: tuple[int, int, int],
    maximum_gap_nm: F,
    subfootprints: SubfootprintGroups,
) -> ProjectedInterfaceAssessment:
    _, result = _checked_graph(data)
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
        _normal=normal if axis is None else None,
        subfootprint_atom_indices=subfootprints,
    )
    participants = [p.atom_indices for p in association.participants]
    if (
        any(len(ids) < 3 for ids in participants)
        or not set().union(*participants).issubset(map(int, source.atom_indices))
        or data.dfn.query.dry_adjacency != 'positive_area'
    ):
        return report
    axis_index = max(range(3), key=lambda i: abs(normal[i]))
    # The planar hull winds counterclockwise in the retained ordered axes.
    oriented = (
        normal
        if normal[axis_index] * (-1) ** axis_index > 0
        else tuple(-v for v in normal)
    )
    xyz = {
        int(i): tuple(map(F, p))
        for i, p in zip(
            data.network.atom_indices_map, data.network.atom_coords, strict=True
        )
    }
    groups = subfootprints or tuple((ids,) for ids in participants)
    a, b = (_footprints(parts, xyz, oriented) for parts in groups)
    if a is None or b is None or a[0] == b[0]:
        return report
    gap_squared, middle, polygons = _projection(a, b, oriented, axis_index)
    vertices = max(map(len, polygons), default=0)
    dimension: Literal[0, 1, 2] | None = None
    if vertices:
        dimension = 2 if vertices > 2 else (1 if vertices == 2 else 0)
    component_area = sum((_area(p, axis_index) for p in polygons), F(0))
    area = _root(component_area**2 * F(dot(normal, normal), normal[axis_index] ** 2))
    polygon = polygons[0] if len(polygons) == 1 else ()
    report = replace(
        report,
        gap_nm=_root(gap_squared),
        _gap_squared_nm2=gap_squared if axis is None else None,
        projection_dimension=dimension,
        polygon_nm=polygon,
        projected_area_nm2=area,
        _polygon_parts_nm=polygons if subfootprints else (),
    )
    if gap_squared > maximum_gap_nm**2:
        return replace(report, status='gap_excluded')
    if dimension is None:
        return replace(report, status='empty')
    if dimension < 2:
        return replace(report, status='zero_area', area_nm2=F(0))
    inventory = data.get_face_contacts()
    pieces, contacts, wet_carriers = _section_cover(
        data, inventory, middle, polygons, oriented, axis_index, component_area
    )
    if wet_carriers:
        return replace(report, status='wet_carrier', wet_carrier_ids=wet_carriers)
    incident = {piece.tetrahedron_id for piece in (*pieces, *contacts)}
    if not any(
        incident.issubset(bank.node_indices) for bank in data.dfn.components.dry
    ):
        return report
    identity = (association.association_id, axis or normal)
    if subfootprints:
        key = _digest(
            'interface-patch',
            (
                *identity,
                subfootprints,
                [[[str(x) for x in p] for p in part] for part in polygons],
            ),
        )
    else:
        key = _digest(
            'interface-patch', (*identity, [[str(x) for x in p] for p in polygon])
        )
    support = SpatialSupport('dfnd', context, 'projected_interface_patch', key)
    return replace(
        report,
        status='measured',
        area_nm2=area,
        carriers=pieces,
        opposite_face_contacts=contacts,
        support=support,
    )


def _projected_interface(
    data: DFNDData,
    association: InterfaceAssociation,
    axis: Literal['x', 'y', 'z'] | None,
    normal: Iterable[float | F] | None,
    maximum_gap_nm: F,
    subfootprints: SubfootprintGroups = (),
) -> ProjectedInterfaceAssessment:
    named_axis, direction = _direction(axis, normal)
    with operation(
        'component_analysis', target='topomt.Topography.evaluate_projected_interface'
    ) as state:
        assessment = _evaluate(
            data, association, named_axis, direction, maximum_gap_nm, subfootprints
        )
        state['result'] = assessment
    return replace(
        assessment, attribution_json=json.dumps(_payload(state), sort_keys=True)
    )

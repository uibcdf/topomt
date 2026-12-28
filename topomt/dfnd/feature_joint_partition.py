"""Evaluate simultaneous planar boundaries of a captured strict DFND parent."""

from collections import defaultdict
from fractions import Fraction as F

from topomt._ackredit import attributed

from ._anchor import _coordinates_nm, locate_anchor
from ._component_graph import _partition
from .core.opening_area import _planar_integrals
from .core.probe_regions import dot
from .core.section_partition import SectionAtlas, face_polygon, integer_plane, opposite
from .face_contacts import _checked_graph
from .feature_depth import _parent
from .feature_section_partition import (
    _normal,
    _original_locator,
    _parts,
    _quantity,
    _with_volumes,
)
from .identity import _digest
from .opening_areas import _measurement


def _section_plane(atlas, position, normal):
    scaled = tuple(v * atlas.scale for v in position)
    plane = integer_plane(normal, dot(normal, scaled))
    return (opposite(plane) if next(v for v in plane[0] if v) < 0 else plane), scaled


def _selected_planes(geometry, stations):
    atlas = geometry.atlas
    selected = defaultdict(set)
    for p, n in stations:
        plane, scaled = _section_plane(atlas, p, n)
        selected[plane].add(scaled)
    planes = sorted(selected)
    supports = [geometry.plane_support(plane) for plane in planes]
    blocked = [
        {support.locate_free(p) for p in selected[plane]}
        for plane, support in zip(planes, supports, strict=True)
    ]
    records = [
        dict(
            normal=list(plane[0]),
            offset_nm=str(F(plane[1], atlas.scale)),
            stations_nm=[atlas.witnesses_nm(p) for p in sorted(selected[plane])],
            blocked_patch_witnesses_nm=[atlas.witnesses_nm(p) for p in sorted(patches)],
        )
        for plane, patches in zip(planes, blocked, strict=True)
    ]
    return planes, supports, blocked, records


def _arrangement_parts(geometry, sectors, planes, locate, component):
    parts, owners, offsets = {}, {}, {}
    clipped = []
    offset = 0
    for signs, (_, side) in sectors.items():
        constraints = tuple(
            plane if sign < 0 else opposite(plane)
            for sign, plane in zip(signs, planes, strict=True)
        )
        rows, membership = _parts(
            geometry,
            side,
            constraints,
            locate,
            component['id'],
            offset,
            {'sector': list(signs)},
        )
        offsets[signs] = offset
        offset += len(side.groups)
        clipped.append((constraints, side, offsets[signs]))
        parts.update(rows)
        owners.update(membership)
    if {i for row in parts.values() for i in row['opening_ids']} != set(
        component['opening_ids']
    ):
        raise ArithmeticError('Arranged pieces omit an original opening')
    return parts, owners, offsets, clipped


def _portals(
    geometry,
    sectors,
    offsets,
    owners,
    parts,
    planes,
    supports,
    blocked,
    *,
    include_areas=False,
):
    portals: dict[int, dict] = {}
    seen: list[set[tuple]] = [set() for _ in blocked]
    for signs, (facets, side) in sectors.items():
        for i, plane in enumerate(planes):
            if signs[i] > 0:
                continue
            other = (*signs[:i], 1, *signs[i + 1 :])
            if other not in sectors:
                continue
            polygon = face_polygon(facets, plane)
            if len(polygon) < 3:
                continue
            surface = geometry.atlas.polygon(polygon)
            areas = None
            neighbor = sectors[other][1]
            for p in surface.pieces:
                a = side.locate(p) + offsets[signs]
                b = neighbor.locate(p) + offsets[other]
                if owners[a] != owners[b]:
                    raise ArithmeticError(
                        'A sector interface crosses original component ownership'
                    )
                if a not in parts:
                    continue
                whole_patch = supports[i].locate_free(p)
                seen[i].add(whole_patch)
                portal = dict(
                    plane_id=i,
                    part_ids=[a, b],
                    witness_nm=geometry.atlas.witnesses_nm(p),
                    blocked=whole_patch in blocked[i],
                )
                if include_areas:
                    # Integrate the actual interface once. A second plane may
                    # have clipped the polygon of the original whole patch.
                    if areas is None:
                        areas, _ = _planar_integrals(geometry.atlas, polygon, surface)
                    portal['area_interval'] = _measurement(areas[p])['interval']
                portals[len(portals)] = portal
    if any(not chosen <= found for chosen, found in zip(blocked, seen, strict=True)):
        raise ArithmeticError('A selected patch has no incident sector interface')
    return portals


def _remaining(parts, portals, measured):
    adjacency: dict[int, set[int]] = {i: set() for i in parts}
    for portal in portals.values():
        if not portal['blocked']:
            a, b = portal['part_ids']
            adjacency[a].add(b)
            adjacency[b].add(a)
    groups = _partition(adjacency, adjacency)
    membership = {p: i for i, group in enumerate(groups) for p in group}
    boundary = defaultdict(list)
    for k, portal in portals.items():
        if portal['blocked']:
            a, b = portal['part_ids']
            adjacency[a].add(b)
            adjacency[b].add(a)
            if membership[a] != membership[b]:
                boundary[membership[a]].append(k)
                boundary[membership[b]].append(k)
    if len(_partition(adjacency, adjacency)) != 1:
        raise ArithmeticError(
            'Restoring every selected patch does not recover the parent'
        )
    results = []
    for i, group in enumerate(groups):
        origins = defaultdict(list)
        for pid in group:
            for rid, pair in measured.get(pid, {}).items():
                origins[rid].append(pair)
        totals = {k: tuple(map(sum, zip(*p))) for k, p in sorted(origins.items())}
        results.append(
            dict(
                part_ids=group,
                opening_ids=sorted({o for p in group for o in parts[p]['opening_ids']}),
                boundary_portal_ids=boundary[i],
                regions={rid: _quantity(pair) for rid, pair in totals.items()},
                volume_interval=_quantity(tuple(map(sum, zip(*totals.values()))))
                if totals
                else None,
            )
        )
    return results


@attributed('component_analysis')
def _feature_joint_partition(
    data,
    feature,
    sections,
    include_volumes,
    *,
    include_portal_areas=False,
    backend='auto',
):
    graph, key = _checked_graph(data)
    _, component = _parent(data, feature)
    network = data.network
    probe = data.dfn.query.probe_radius
    summary = dict(
        feature_id=feature.feature_id,
        component_id=component['id'],
        component_key=component['component_key'],
        result_key=key,
        mesh_key=_digest('mesh', (network.substrate_key, network.tetra_atoms)),
        structure_index=getattr(data.input_context, 'structure_index', None),
        probe_radius_nm=probe,
        method='strict_joint_plane_patches',
        partition_key=None,
        unavailable_sections=[],
        planes=[],
        parts={},
        portals={},
        blocked_portals=[],
        remaining_components=[],
        source_attribution=data.attribution,
    )
    if not sections:
        raise ValueError('At least one section is required')
    stations = []
    for i, (p, normal) in enumerate(sections):
        stations.append((_coordinates_nm(p), _normal(normal)))
        hit = locate_anchor(data, p, backend=backend)
        if hit['component_id'] != component['id'] or hit['hull'] != 'interior':
            summary['unavailable_sections'].append(i)
    if summary['unavailable_sections']:
        return dict(
            summary, status='unavailable', reason='requires_free_interior_stations'
        )

    geometry = SectionAtlas(network, probe)
    planes, supports, blocked, records = _selected_planes(geometry, stations)
    sectors = geometry.arrangement(planes)
    locate = _original_locator(data, graph, geometry.atlas, backend=backend)
    parts, owners, offsets, clipped = _arrangement_parts(
        geometry, sectors, planes, locate, component
    )
    portals = _portals(
        geometry,
        sectors,
        offsets,
        owners,
        parts,
        planes,
        supports,
        blocked,
        include_areas=include_portal_areas,
    )
    measured = (
        _with_volumes(geometry, data, graph, component, parts, clipped)
        if include_volumes
        else {}
    )
    remaining = _remaining(parts, portals, measured)
    identity = [
        {k: v for k, v in record.items() if k != 'stations_nm'} for record in records
    ]
    return dict(
        summary,
        status='bypass' if len(remaining) == 1 else 'separating',
        reason=None,
        partition_key=_digest(
            'section-partition', (component['component_key'], identity)
        ),
        planes=records,
        parts=parts,
        portals=portals,
        blocked_portals=[i for i, row in portals.items() if row['blocked']],
        remaining_components=remaining,
    )

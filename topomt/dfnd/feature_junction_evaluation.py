"""Evaluate supplied physical junction extents on a captured strict channel."""

from collections import defaultdict
from fractions import Fraction as F

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._anchor import _coordinates_nm, locate_anchor
from ._component_graph import _incidence, _partition
from .core.probe_regions import dot
from .core.section_partition import SectionAtlas
from .face_contacts import _checked_graph
from .feature_depth import _openings, _parent
from .feature_joint_partition import (
    _arrangement_parts,
    _portals,
    _remaining,
    _section_plane,
    _selected_planes,
)
from .feature_junctions import _fan_incidence
from .feature_section_partition import (
    _normal,
    _original_locator,
    _quantity,
    _with_volumes,
)
from .identity import _digest


def _preflight(data, component, alternatives):
    available, rejected = {}, {}
    for name, sections in sorted(alternatives.items()):
        received, invalid = [], []
        for i, (position, normal) in enumerate(sections):
            point = _coordinates_nm(position)
            hit = locate_anchor(data, position)
            if hit['hull'] != 'interior' or hit['component_id'] != component['id']:
                invalid.append(i)
            received.append((point, _normal(normal)))
        if invalid:
            rejected[name] = dict(
                status='unavailable',
                reason='requires_free_interior_stations',
                unavailable_sections=invalid,
            )
        else:
            available[name] = received
    return available, rejected


def _center_parts(scaled, offsets, sectors, heights):
    incident = {
        side.locate(scaled) + offsets[signs]
        for signs, (_, side) in sectors.items()
        if all(sign * height >= 0 for sign, height in zip(signs, heights, strict=True))
    }
    if not incident:
        raise ArithmeticError('The free junction center has no incident sector')
    return incident


def _evaluate_candidate(opening_ids, parts, portals, blocked, incident, on_cut):
    blocked_view = {i: row | {'blocked': i in blocked} for i, row in portals.items()}
    pieces = _remaining(parts, blocked_view, {})
    fan = _fan_incidence(
        set(opening_ids),
        {'status': 'separating', 'pieces': pieces, 'blocked_portals': sorted(blocked)},
        portals,
    )
    evidence = dict(blocked_portal_ids=sorted(blocked), incidence=fan)
    if on_cut:
        return dict(evidence, status='unresolved', reason='center_on_selected_patch')
    if fan['status'] != 'admitted':
        return dict(evidence, status='unresolved', reason=fan['status'])
    (core,) = fan['centers']
    if not incident <= set(core['parts']):
        return dict(
            evidence, status='unresolved', reason='center_outside_junction_piece'
        )
    return dict(
        evidence,
        status='admitted',
        reason=None,
        part_ids=core['parts'],
        arms=fan['arms'],
        separating_portals=core['separating_portals'],
        unassigned_pieces=fan['unassigned_pieces'],
    )


def _evaluate_all(
    atlas,
    planes,
    supports,
    portals,
    offsets,
    sectors,
    choices,
    center,
    opening_ids,
    parts,
):
    by_plane = {plane: i for i, plane in enumerate(planes)}
    patch_of_portal = {}
    for pid, row in portals.items():
        plane_id = row['plane_id']
        point = tuple(F(x) * atlas.scale for x in row['witness_nm'])
        patch_of_portal[pid] = (plane_id, supports[plane_id].locate_free(point))
    scaled = tuple(x * atlas.scale for x in center)
    heights = tuple(dot(n, scaled) - offset for n, offset in planes)
    incident = _center_parts(scaled, offsets, sectors, heights)
    center_patches = {
        (i, supports[i].locate_free(scaled)) for i, h in enumerate(heights) if h == 0
    }
    results = {}
    for label, stations in choices.items():
        chosen = set()
        for point, direction in stations:
            plane, station = _section_plane(atlas, point, direction)
            i = by_plane[plane]
            chosen.add((i, supports[i].locate_free(station)))
        blocked = {p for p, key in patch_of_portal.items() if key in chosen}
        results[label] = _evaluate_candidate(
            opening_ids,
            parts,
            portals,
            blocked,
            incident,
            not chosen.isdisjoint(center_patches),
        )
    return results


def _extent_summary(results, portals, measured):
    extents = defaultdict(list)
    blocked = set()
    for name, row in results.items():
        if row['status'] == 'admitted':
            extents[tuple(row['part_ids'])].append(name)
            blocked.update(row['blocked_portal_ids'])
    if not extents:
        return dict(status='unresolved', reason='no_incidence_preserving_extent')

    supports = list(map(set, extents))
    common = set.intersection(*supports)
    possible = set.union(*supports)
    disputed = possible - common
    adjacency: dict[int, set[int]] = {i: set() for i in common}
    for i, portal in portals.items():
        a, b = portal['part_ids']
        if i not in blocked and a in adjacency and b in adjacency:
            adjacency[a].add(b)
            adjacency[b].add(a)

    def volume(ids):
        pairs = [pair for part in ids for pair in measured[part].values()]
        return (
            _quantity(tuple(map(sum, zip(*pairs))))
            if pairs
            else _quantity((F(0), F(0)))
        )

    return dict(
        status='supported',
        reason=None,
        extent_status='single_extent' if len(extents) == 1 else 'multiple_extents',
        extents=[
            dict(
                part_ids=list(ids),
                alternatives=names,
                volume_interval=volume(ids) if measured else None,
            )
            for ids, names in sorted(extents.items())
        ],
        common_part_ids=sorted(common),
        common_extent_groups=_partition(adjacency, common),
        possible_part_ids=sorted(possible),
        disputed_part_ids=sorted(disputed),
        volume_intervals={
            'common': volume(common),
            'possible': volume(possible),
            'disputed': volume(disputed),
        }
        if measured
        else None,
    )


def _evaluate_feature_junction(topo, feature, center, alternatives, include_volumes):
    received = _coordinates_nm(center)
    data = getattr(topo, 'dfnd', None)
    out = dict(
        feature_id=feature.feature_id,
        component_id=None,
        component_key=None,
        result_key=None,
        mesh_key=None,
        structure_index=None,
        probe_radius_nm=None,
        method='three_mouth_section_evaluation',
        center_nm=list(map(str, received)),
        center_region_ids=[],
        openings={},
        alternatives={},
        planes=[],
        parts={},
        portals={},
        extent_status=None,
        extents=[],
        common_part_ids=[],
        common_extent_groups=[],
        possible_part_ids=[],
        disputed_part_ids=[],
        volume_intervals=None,
        source_attribution=None,
    )
    if data is None or not data.dfn.region_graph or feature.source != 'dfnd':
        return dict(
            out,
            status='unavailable',
            reason='requires_captured_strict_dfnd',
            scientific_attribution=None,
        )
    return _evaluate_captured(
        topo, feature, received, alternatives, include_volumes, out
    )


@attributed('component_analysis')
def _evaluate_captured(topo, feature, received, alternatives, include_volumes, out):
    data = topo.dfnd
    graph, key = _checked_graph(data)
    _, component = _parent(data, feature)
    network = data.network
    _, _, terminals = _incidence(graph, component)
    opening_ids = component['opening_ids']
    out.update(
        component_id=component['id'],
        component_key=component['component_key'],
        result_key=key,
        mesh_key=_digest('mesh', (network.substrate_key, network.tetra_atoms)),
        structure_index=getattr(data.input_context, 'structure_index', None),
        probe_radius_nm=data.dfn.query.probe_radius,
        openings=_openings(topo, feature, graph, component, terminals),
        source_attribution=data.attribution,
    )
    if feature.feature_type != 'channel' or len(opening_ids) != 3:
        return dict(out, status='unavailable', reason='requires_three_opening_channel')
    hit = locate_anchor(data, puw.quantity(list(received), 'nm'))
    if hit['hull'] != 'interior' or hit['component_id'] != component['id']:
        return dict(out, status='unavailable', reason='requires_free_interior_center')
    out['center_region_ids'] = hit['region_ids']

    available, rejected = _preflight(data, component, alternatives)
    if not available:
        return dict(
            out,
            alternatives=rejected,
            status='unavailable',
            reason='no_available_sections',
        )
    geometry = SectionAtlas(network, data.dfn.query.probe_radius)
    planes, supports, blocked, records = _selected_planes(
        geometry, [station for rows in available.values() for station in rows]
    )
    sectors = geometry.arrangement(planes)
    locate = _original_locator(data, graph, geometry.atlas)
    parts, owners, offsets, clipped = _arrangement_parts(
        geometry, sectors, planes, locate, component
    )
    portals = _portals(
        geometry, sectors, offsets, owners, parts, planes, supports, blocked
    )
    results = _evaluate_all(
        geometry.atlas,
        planes,
        supports,
        portals,
        offsets,
        sectors,
        available,
        received,
        opening_ids,
        parts,
    )
    measured = (
        _with_volumes(geometry, data, graph, component, parts, clipped)
        if include_volumes
        and any(row['status'] == 'admitted' for row in results.values())
        else {}
    )
    return dict(
        out,
        planes=records,
        parts=parts,
        alternatives=results | rejected,
        portals={
            i: {k: v for k, v in p.items() if k != 'blocked'}
            for i, p in portals.items()
        },
        **_extent_summary(results, portals, measured),
    )

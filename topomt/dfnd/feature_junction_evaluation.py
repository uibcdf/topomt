"""Evaluate supplied junction and chamber extents on a captured strict channel."""

from collections import defaultdict
from fractions import Fraction as F

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed
from topomt.topography.spatial_support import SpatialSupport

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


def _evaluate_candidate(
    opening_ids, parts, portals, blocked, incident, on_cut, outside_reason
):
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
        return dict(evidence, status='unresolved', reason=outside_reason)
    return dict(
        evidence,
        status='admitted',
        reason=None,
        part_ids=core['parts'],
        arms=fan['arms'],
        separating_portals=core['separating_portals'],
        unassigned_pieces=fan['unassigned_pieces'],
    )


class _ChannelCuts:
    """Compare named cut sets on one disjoint arrangement of the parent."""

    def __init__(self, geometry, data, graph, component, choices):
        self.geometry = geometry
        self.data, self.graph, self.component = data, graph, component
        self.atlas = geometry.atlas
        self.planes, self.supports, blocked, self.records = _selected_planes(
            geometry, [station for rows in choices.values() for station in rows]
        )
        self.sectors = geometry.arrangement(self.planes)
        locate = _original_locator(data, graph, self.atlas)
        self.parts, owners, self.offsets, self.clipped = _arrangement_parts(
            geometry, self.sectors, self.planes, locate, component
        )
        self.portals = _portals(
            geometry,
            self.sectors,
            self.offsets,
            owners,
            self.parts,
            self.planes,
            self.supports,
            blocked,
        )
        self._measured = None
        self._portal_patches = {}
        for pid, row in self.portals.items():
            i = row['plane_id']
            point = tuple(F(x) * self.atlas.scale for x in row['witness_nm'])
            self._portal_patches[pid] = (i, self.supports[i].locate_free(point))
        by_plane = {plane: i for i, plane in enumerate(self.planes)}
        self.patch_sets = {}
        for name, stations in choices.items():
            selected = set()
            for point, direction in stations:
                plane, p = _section_plane(self.atlas, point, direction)
                i = by_plane[plane]
                selected.add((i, self.supports[i].locate_free(p)))
            self.patch_sets[name] = selected
        self.blocked_sets = {
            name: {
                pid for pid, patch in self._portal_patches.items() if patch in selected
            }
            for name, selected in self.patch_sets.items()
        }

    def incident(self, point):
        scaled = tuple(x * self.atlas.scale for x in point)
        heights = tuple(dot(n, scaled) - offset for n, offset in self.planes)
        return (
            _center_parts(scaled, self.offsets, self.sectors, heights),
            {
                (i, self.supports[i].locate_free(scaled))
                for i, h in enumerate(heights)
                if h == 0
            },
        )

    def fan(self, center, *, outside_reason='center_outside_junction_piece'):
        incident, center_patches = self.incident(center)
        return {
            label: _evaluate_candidate(
                self.component['opening_ids'],
                self.parts,
                self.portals,
                blocked,
                incident,
                not self.patch_sets[label].isdisjoint(center_patches),
                outside_reason,
            )
            for label, blocked in self.blocked_sets.items()
        }

    def remaining(self, label):
        blocked = self.blocked_sets[label]
        return _remaining(
            self.parts,
            {i: row | {'blocked': i in blocked} for i, row in self.portals.items()},
            {},
        )

    def partition(self, label, anchors):
        """Associate proposed anchors with parts remaining after one cut set."""
        pieces = self.remaining(label)
        owners = {part: i for i, row in enumerate(pieces) for part in row['part_ids']}
        locations = {}
        for name, (incident, patches) in anchors.items():
            candidates = {owners[part] for part in incident}
            if len(candidates) == 1 and self.patch_sets[label].isdisjoint(patches):
                locations[name] = candidates.pop()
        return dict(
            status='separating' if len(pieces) > 1 else 'bypass',
            pieces=pieces,
            blocked_portals=sorted(self.blocked_sets[label]),
            anchors=locations,
        )

    def measured(self):
        if self._measured is None:
            self._measured = _with_volumes(
                self.geometry,
                self.data,
                self.graph,
                self.component,
                self.parts,
                self.clipped,
            )
        return self._measured

    def overlay(self):
        return dict(
            planes=self.records,
            parts=self.parts,
            portals={
                i: {k: v for k, v in p.items() if k != 'blocked'}
                for i, p in self.portals.items()
            },
        )


def _parts_volume(ids, measured):
    pairs = [pair for part in ids for pair in measured[part].values()]
    return _quantity(tuple(map(sum, zip(*pairs)))) if pairs else _quantity((F(0), F(0)))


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

    return dict(
        status='supported',
        reason=None,
        extent_status='single_extent' if len(extents) == 1 else 'multiple_extents',
        extents=[
            dict(
                part_ids=list(ids),
                alternatives=names,
                volume_interval=_parts_volume(ids, measured) if measured else None,
            )
            for ids, names in sorted(extents.items())
        ],
        common_part_ids=sorted(common),
        common_extent_groups=_partition(adjacency, common),
        possible_part_ids=sorted(possible),
        disputed_part_ids=sorted(disputed),
        volume_intervals={
            'common': _parts_volume(common, measured),
            'possible': _parts_volume(possible, measured),
            'disputed': _parts_volume(disputed, measured),
        }
        if measured
        else None,
    )


def _evaluate_feature_sections(
    topo, feature, center, alternatives, include_volumes, *, chamber=False
):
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
        method='chamber_section_evaluation'
        if chamber
        else 'three_mouth_section_evaluation',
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
    if chamber:
        out['source_id'] = None
    if data is None or not data.dfn.region_graph or feature.source != 'dfnd':
        return dict(
            out,
            status='unavailable',
            reason='requires_captured_strict_dfnd',
            scientific_attribution=None,
        )
    return _evaluate_captured(
        topo, feature, received, alternatives, include_volumes, out, chamber
    )


@attributed('component_analysis')
def _evaluate_captured(
    topo, feature, received, alternatives, include_volumes, out, chamber
):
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
    if chamber:
        support = topo.get_feature_spatial_support(feature.feature_id)
        if (
            not isinstance(support, SpatialSupport)
            or support.context.source_id != data.input_context.source_id
            or support.context.result_key != key
            or support.context.geometry_key != out['mesh_key']
            or support.key != component['component_key']
        ):
            return dict(out, status='unavailable', reason='requires_matching_capture')
        out['source_id'] = support.context.source_id
        if feature.feature_type != 'channel' or len(opening_ids) < 2:
            return dict(
                out, status='unavailable', reason='requires_multiopening_channel'
            )
    elif feature.feature_type != 'channel' or len(opening_ids) != 3:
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
    cuts = _ChannelCuts(geometry, data, graph, component, available)
    results = (
        cuts.fan(received, outside_reason='center_outside_chamber_piece')
        if chamber
        else cuts.fan(received)
    )
    measured = (
        cuts.measured()
        if include_volumes
        and any(row['status'] == 'admitted' for row in results.values())
        else {}
    )
    return dict(
        out,
        **cuts.overlay(),
        alternatives=results | rejected,
        **_extent_summary(results, cuts.portals, measured),
    )

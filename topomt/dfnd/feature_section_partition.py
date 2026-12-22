"""Measure the pieces and bypasses left by blocking one free planar patch."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from numbers import Real

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._anchor import _coordinates_nm, locate_anchor
from ._component_graph import _partition
from .core._homogeneous import cartesian, homogeneous
from .core.opening_area import _planar_integrals
from .core.probe_regions import _cap
from .core.region_volume import _facets, _partition_integrals, _power_parts
from .core.section_partition import SectionAtlas, plane_value, solid_clip
from .face_contacts import _checked_graph
from .feature_depth import _parent
from .feature_volume import _outward, _wet_carriers
from .identity import _digest
from .opening_areas import _measurement


def _normal(normal):
    values = tuple(normal)
    if len(values) != 3 or any(
        isinstance(x, bool) or not isinstance(x, Real) for x in values
    ):
        raise ValueError('Expected a nonzero, finite normal with three components')
    try:
        values = tuple(map(F, values))
    except (OverflowError, ValueError) as exc:
        raise ValueError(
            'Expected a nonzero, finite normal with three components'
        ) from exc
    if not any(values):
        raise ValueError('Expected a nonzero, finite normal with three components')
    return values


def _parts(geometry, side, planes, locate, component, first, part_fields):
    result = {}
    owners = {}
    for i, group in enumerate(side.groups, start=first):
        witness = cartesian(group[0])
        info = locate(witness)
        owners[i] = info['component_id']
        if owners[i] == component:
            result[i] = dict(
                **part_fields,
                witness_nm=geometry.atlas.witnesses_nm(witness),
                opening_ids=[],
                regions={},
                volume_interval=None,
            )
    openings = defaultdict(set)
    for corners in side.cells.values():
        for face in geometry.hull_planes:
            # A free corner has an inward neighborhood on this hull facet.
            # A facet that only touches the split plane has no such area here.
            boundary = [p for p in corners if plane_value(face, p) == 0]
            if (
                len(boundary) < 3
                or any(
                    not any(plane_value(plane, p) < 0 for p in boundary)
                    for plane in planes
                )
                or len(_cap({cartesian(p) for p in boundary}, face[0])) < 3
            ):
                continue
            for p in boundary:
                if p in side.labels and (i := side.labels[p] + first) in result:
                    openings[i].update(locate(cartesian(p))['opening_ids'])
    for i, row in result.items():
        row['opening_ids'] = sorted(openings[i])
    return result, owners


def _quantity(pair):
    return tuple(puw.quantity(v, 'nm**3') for v in _outward(*pair))


def _intersection(expected, measured):
    lo = max(F(0), expected[0], sum((v[0] for v in measured), F(0)))
    hi = min(expected[1], sum((v[1] for v in measured), F(0)))
    if lo > hi:
        raise ArithmeticError('Clipped volumes do not conserve the original wet region')


def _with_volumes(geometry, data, graph, component, parts, sectors):
    atlas = geometry.atlas
    selected = set(component['region_ids'])
    measured = defaultdict(dict)
    for _, ids, _, members in _wet_carriers(data.network, graph, component):
        support = atlas.support(ids)
        powers = list(_power_parts(atlas, ids, graph, members, support=support))
        whole, _ = _partition_integrals(atlas, powers, members)
        old_owners = {
            support.locate(
                tuple(F(v) * atlas.scale for v in graph['nodes'][rid]['witness_nm'])
            ): rid
            for rid in members
        }
        by_region = defaultdict(list)
        for planes, side, first in sectors:
            clipped = []
            labels_seen = set()
            for site, _, facets, _, _ in powers:
                faces = [tuple(homogeneous(p) for p in face) for _, face in facets]
                rings = faces
                for plane in planes:
                    rings = solid_clip(rings, plane)
                    if not rings:
                        break
                if not rings:
                    continue
                vertices = {cartesian(p) for face in rings for p in face}
                labels = {
                    p: (
                        old_owners[support.locate_free(p)],
                        side.locate(p, site) + first,
                    )
                    for p in vertices
                    if atlas.power(p, site) > 0
                }
                labels_seen.update(labels.values())
                cut_facets = list(
                    _facets(vertices, [p for p, _ in facets] + list(planes))
                )
                clipped.append((site, vertices, cut_facets, labels, []))
            bounds, _ = _partition_integrals(atlas, clipped, labels_seen)
            for (rid, part), pair in bounds.items():
                if rid in selected:
                    if part not in parts or rid in measured[part]:
                        raise ArithmeticError(
                            'Clipped volume has incompatible wet ownership'
                        )
                    measured[part][rid] = max(F(0), pair[0]), pair[1]
                    by_region[rid].append(pair)
        for rid in selected.intersection(members):
            _intersection(whole[rid], by_region[rid])
    for key, row in parts.items():
        if not measured[key]:
            raise ArithmeticError('A clipped component has no measured wet volume')
        row['regions'] = {i: _quantity(p) for i, p in sorted(measured[key].items())}
        row['volume_interval'] = _quantity(
            tuple(map(sum, zip(*measured[key].values())))
        )
    return measured


def _original_locator(data, graph, atlas, *, backend='auto'):
    opening_by_patch = {
        pid: opening['id']
        for opening in graph['openings']
        for pid in opening['patch_ids']
    }

    @cache
    def locate(point):
        hit = locate_anchor(
            data,
            puw.quantity([F(v, atlas.scale) for v in point], 'nm'),
            backend=backend,
        )
        if hit['component_id'] is None:
            raise ArithmeticError('A clipped witness has no unique original DFND owner')
        hit['opening_ids'] = {
            opening_by_patch[pid] for pid in hit['patch_ids'] if pid in opening_by_patch
        }
        return hit

    return locate


@attributed('component_analysis')
def _feature_section_partition(
    data,
    feature,
    position,
    normal,
    include_volumes,
    *,
    include_portal_area=False,
    backend='auto',
):
    graph, key = _checked_graph(data)
    _, component = _parent(data, feature)
    p, normal = _coordinates_nm(position), _normal(normal)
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
        position_nm=list(map(str, p)),
        normal=list(map(str, normal)),
        method='strict_plane_patch',
        parts={},
        portals={},
        selected_portal=None,
        remaining_components=[],
        source_attribution=data.attribution,
    )
    anchor = locate_anchor(data, position, backend=backend)
    if anchor['component_id'] != component['id'] or anchor['hull'] != 'interior':
        return dict(
            summary, status='unavailable', reason='requires_free_interior_station'
        )

    geometry = SectionAtlas(network, probe)
    atlas = geometry.atlas
    scaled = tuple(v * atlas.scale for v in p)
    planes, sides, section = geometry.cut(scaled, normal)
    offsets = (0, len(sides[0].groups))
    locate = _original_locator(data, graph, atlas, backend=backend)

    parts, owners = {}, {}
    for side, plane, first, label in zip(
        sides, planes, offsets, ('negative', 'positive'), strict=True
    ):
        rows, membership = _parts(
            geometry, side, (plane,), locate, component['id'], first, {'side': label}
        )
        parts.update(rows)
        owners.update(membership)
    if {oid for row in parts.values() for oid in row['opening_ids']} != set(
        component['opening_ids']
    ):
        raise ArithmeticError('The clipped pieces do not recover all original openings')

    portals = {}
    selected = None
    selected_witness = section.locate_free(scaled)
    adjacency = {i: set() for i in parts}
    for i, witness in enumerate(section.pieces):
        a, b = (
            side.locate(witness) + off for side, off in zip(sides, offsets, strict=True)
        )
        if owners[a] != owners[b]:
            raise ArithmeticError(
                'A planar piece connects different original components'
            )
        if a not in parts:
            continue
        portals[i] = dict(part_ids=[a, b], witness_nm=atlas.witnesses_nm(witness))
        if witness == selected_witness:
            selected = i
        else:
            adjacency[a].add(b)
            adjacency[b].add(a)
    if selected is None:
        raise ArithmeticError(
            'The interior station has no selected piece of the section'
        )
    remaining = _partition(adjacency, adjacency)
    a, b = portals[selected]['part_ids']
    adjacency[a].add(b)
    adjacency[b].add(a)
    if len(_partition(adjacency, adjacency)) != 1:
        raise ArithmeticError(
            'Restoring the selected section does not recover the parent'
        )
    if include_portal_area:
        polygon = geometry.plane_polygon(planes[0])
        areas, _ = _planar_integrals(atlas, polygon, section)
        portals[selected]['area_interval'] = _measurement(areas[selected_witness])[
            'interval'
        ]
    if include_volumes:
        _with_volumes(
            geometry,
            data,
            graph,
            component,
            parts,
            [
                ((plane,), side, first)
                for plane, side, first in zip(planes, sides, offsets, strict=True)
            ],
        )
    return dict(
        summary,
        status='bypass' if len(remaining) == 1 else 'separating',
        reason=None,
        parts=parts,
        portals=portals,
        selected_portal=selected,
        remaining_components=[
            dict(
                part_ids=ids,
                opening_ids=sorted({o for i in ids for o in parts[i]['opening_ids']}),
            )
            for ids in remaining
        ],
    )

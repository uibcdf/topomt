"""Resolve the oriented support of a chamber within a captured channel."""

from fractions import Fraction as F

from topomt import pyunitwizard as puw
from topomt.topography.spatial_support import SpatialSupport, UnavailableSpatialSupport

from .core.probe_regions import dot, height, sub
from .core.section_partition import integer_plane, opposite
from .feature_section_partition import _feature_section_partition
from .identity import _digest


def _chamber_key(parent_key, half_space):
    return _digest('axial-chamber-v1', (parent_key, half_space))


def _chamber_plane(portal):
    """Recover the oriented half-space in nm before choosing a lattice."""
    normal = tuple(map(F, portal.normal))
    plane = integer_plane(normal, dot(normal, tuple(map(F, portal.position_nm))))
    return opposite(plane) if portal.side == 'positive' else plane


def _chamber_support_key(parent_key, planes):
    if len(planes) == 1:
        return _chamber_key(parent_key, planes[0])
    return _digest('axial-chamber-slab-v1', (parent_key, planes))


def _lattice_cuts(planes_nm, atlas):
    """Scale each offset on the lattice used for this particular measurement."""
    return tuple((n, d * atlas.scale) for n, d in planes_nm) or None


def _chamber_clip(topo, child, result_key, mesh_key):
    """Recover the bounding half-spaces admitted for this occurrence."""
    links = topo.get_part_of_relations(child.feature_id)
    if len(links) != 1 or links[0].child_id != child.feature_id:
        raise ValueError('A chamber needs one captured containment relation')
    (link,) = links
    parent = topo.get_feature_by_id(link.parent_id)
    context = link.child_support.context
    data = topo.dfnd
    endpoints = [
        (link.child_id, link.child_support),
        (link.parent_id, link.parent_support),
    ]
    if link.mouth_id is not None:
        endpoints.append((link.mouth_id, link.mouth_support))
    if (
        data.input_context is None
        or context.source_id != data.input_context.source_id
        or context.structure_index != data.input_context.structure_index
        or context.geometry_key != mesh_key
        or context.result_key != result_key
        or context.probe_radius_nm != data.dfn.query.probe_radius
        or child.source_id != link.child_support.key
        or parent.source_id != link.parent_support.key
        or parent.feature_type != 'channel'
        or any(
            support is None
            or support.context != context
            or topo.get_feature_spatial_support(fid) != support
            for fid, support in endpoints
        )
    ):
        raise ValueError('The chamber and channel must share the captured support')
    planes = tuple(_chamber_plane(portal) for portal in link.portals)
    witness = tuple(map(F, link.core_witness_nm))
    expected_key = _chamber_support_key(link.parent_support.key, planes)
    if expected_key != link.child_support.key or any(
        height(plane, witness) >= 0 for plane in planes
    ):
        raise ValueError('The oriented cut disagrees with the chamber support')
    return parent, link, planes


def _unmeasured_axial_chambers(reason):
    return dict(
        status='unavailable',
        reason=reason,
        section=None,
        portal=None,
        motifs=[],
        shared_region_ids=[],
    )


def _axial_chambers(access, axis, capacity, backend):
    if len(capacity['throats']) != 1:
        return _unmeasured_axial_chambers('requires_one_axial_throat')
    (throat,) = capacity['throats']
    position = tuple(map(F, throat['position_nm']))
    normal = sub(axis[1], axis[0])
    cut = _feature_section_partition(
        access.data,
        access.feature,
        puw.quantity(list(position), 'nm'),
        normal,
        include_volumes=True,
        include_portal_area=True,
        backend=backend,
    )
    out = _unmeasured_axial_chambers('requires_two_parts_joined_by_one_portal')
    out['section'] = dict(
        position_nm=cut['position_nm'],
        normal=cut['normal'],
        status=cut['status'],
        part_count=len(cut['parts']),
        portal_count=len(cut['portals']),
    )
    if (
        cut['status'] != 'separating'
        or len(cut['parts']) != 2
        or len(cut['portals']) != 1
    ):
        return out
    ((portal_id, portal),) = cut['portals'].items()
    part_by_side = {row['side']: (i, row) for i, row in cut['parts'].items()}
    if set(part_by_side) != {'negative', 'positive'}:
        return out
    out['portal'] = dict(
        part_ids=portal['part_ids'],
        witness_nm=portal['witness_nm'],
        area_interval=portal['area_interval'],
        portal_id=portal_id,
        core_ids=list(throat['core_ids']),
        limiting_atom_indices=list(throat['atom_indices']),
    )
    if puw.get_value(portal['area_interval'][0], to_unit='nm**2') <= 0:
        return dict(out, status='unresolved', reason='uncertain_portal_area')

    openings = access.openings
    support = access.topo.get_feature_spatial_support(access.feature.feature_id)
    # A legacy or replaced feature can reach this calculation through valid
    # native labels. Only a captured parent gives its parts public references.
    context = (
        support.context
        if isinstance(support, SpatialSupport)
        and support.key == access.parent['component_key']
        and support.context.source_id == access.data.input_context.source_id
        and support.context.result_key == access.context['result_key']
        and support.context.geometry_key == access.context['mesh_key']
        else None
    )
    plane = integer_plane(normal, dot(normal, position))
    motifs = []
    for side, sign, core, opening_id in zip(
        ('negative', 'positive'),
        (-1, 1),
        capacity['cores'],
        capacity['opening_ids'],
        strict=True,
    ):
        part_id, row = part_by_side[side]
        witness = tuple(map(F, core['witness_nm']))
        if sign * dot(normal, sub(witness, position)) <= 0 or row['opening_ids'] != [
            opening_id
        ]:
            return dict(
                out, status='unresolved', reason='chamber_core_or_mouth_unassigned'
            )
        volume = row['volume_interval']
        if puw.get_value(volume[0], to_unit='nm**3') <= 0:
            return dict(out, status='unresolved', reason='uncertain_chamber_volume')
        half_space = plane if sign == -1 else opposite(plane)
        spatial_support = (
            SpatialSupport(
                'dfnd',
                context,
                'probe_center_region',
                _chamber_key(access.parent['component_key'], half_space),
            )
            if context is not None
            else UnavailableSpatialSupport(reason='not_captured')
        )
        motifs.append(
            dict(
                kind='chamber',
                part_id=part_id,
                core_id=core['core_id'],
                side=side,
                witness_nm=row['witness_nm'],
                core_witness_nm=core['witness_nm'],
                opening_id=opening_id,
                mouth_id=openings[opening_id]['mouth_id'],
                volume_interval=volume,
                regions=row['regions'],
                spatial_support=spatial_support,
            )
        )
    a, b = motifs
    return dict(
        out,
        status='resolved',
        reason=None,
        motifs=motifs,
        shared_region_ids=sorted(a['regions'].keys() & b['regions'].keys()),
    )

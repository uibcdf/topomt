"""Prepare a complete set of certified containment records before insertion."""

from fractions import Fraction as F

from topomt import pyunitwizard as puw
from topomt.topography.relations import ChamberPortal, PartOf
from topomt.topography.spatial_support import SpatialSupport

from .core.probe_regions import height, sub
from .feature_axial_chambers import _chamber_plane, _chamber_support_key


def _bounds(interval, unit):
    lo, hi = (float(puw.get_value(v, to_unit=unit)) for v in interval)
    if not 0 < lo <= hi:
        raise ValueError('Chamber registration requires positive volume and area.')
    return lo, hi


def _incident_portals(room, rows, normal):
    result = []
    for index, side in sorted(room['portal_sides'].items()):
        row = rows[index]
        if (
            row['throat_index'] != index
            or row['part_ids'][int(side == 'positive')] != room['part_id']
        ):
            raise ValueError('The chamber and portal incidences disagree.')
        result.append(
            ChamberPortal(
                portal_id=index,
                side=side,
                position_nm=tuple(row['position_nm']),
                normal=normal,
                area_interval_nm2=_bounds(row['area_interval'], 'nm**2'),
            )
        )
    return tuple(result)


def _chain_relations(topo, feature_id, backend) -> list[PartOf]:
    parent = topo.get_feature_by_id(feature_id)
    support = topo.get_feature_spatial_support(feature_id)
    if parent.feature_type != 'channel' or not isinstance(support, SpatialSupport):
        raise ValueError('An axial chamber chain requires a captured Channel.')
    report = topo.get_feature_axial_capacity(
        feature_id, backend=backend, include_chamber_chain=True
    )
    chain = report['chamber_chain']
    if chain['status'] != 'resolved':
        raise ValueError(
            f'Cannot certify the complete chamber chain ({chain["reason"]}).'
        )
    ctx = support.context
    data = topo.dfnd
    if (
        data.input_context is None
        or topo.input_context is None
        or data.input_context.source_id != ctx.source_id
        or topo.input_context.source_id != ctx.source_id
        or support.key != report['component_key']
        or ctx.result_key != report['result_key']
        or ctx.geometry_key != report['mesh_key']
        or ctx.structure_index != report['structure_index']
        or ctx.probe_radius_nm != report['probe_radius_nm']
    ):
        raise ValueError('The chain and channel must share the captured support.')

    start, end = (tuple(map(F, p)) for p in report['axis_nm'])
    # Preserve the directed chord convention of the original pair, including
    # its scale. The joint partition can encode each normal at a different scale.
    normal = tuple(map(str, sub(end, start)))
    existing = {r.child_support: r for r in topo.get_part_of_relations(feature_id)}
    relations: list[PartOf] = []
    seen: set[SpatialSupport] = set()
    for i, room in enumerate(chain['rooms']):
        portals = _incident_portals(room, chain['portals'], normal)
        terminal = i == 0 or i == len(chain['rooms']) - 1
        if len(portals) != (1 if terminal else 2):
            raise ValueError('Incomplete chamber chain.')
        planes = tuple(map(_chamber_plane, portals))
        core = report['cores'][room['core_id']]
        witness = tuple(map(F, core['witness_nm']))
        child = SpatialSupport(
            'dfnd',
            ctx,
            'probe_center_region',
            _chamber_support_key(support.key, planes),
        )
        if (
            child in seen
            or child == support
            or any(height(p, witness) >= 0 for p in planes)
        ):
            raise ValueError(
                'Chamber supports must be distinct and contain their cores.'
            )
        seen.add(child)
        mouth_id = opening_id = mouth = None
        if terminal:
            (opening_id,) = room['opening_ids']
            (mouth_id,) = room['mouth_ids']
            if mouth_id is None:
                raise ValueError('Each terminal chamber requires an original Mouth.')
            mouth = topo.get_feature_spatial_support(mouth_id)
            if (
                not isinstance(mouth, SpatialSupport)
                or mouth.context != ctx
                or mouth.kind != 'probe_center_opening'
            ):
                raise ValueError(
                    'The chamber Mouth must belong to the captured support.'
                )
        elif room['opening_ids'] or room['mouth_ids']:
            raise ValueError('An interior chamber cannot have an exterior opening.')

        prior = existing.get(child)
        child_id = (
            prior.child_id
            if prior
            else topo._make_next_feature_id(
                'chamber', reserved=tuple(r.child_id for r in relations)
            )
        )
        only = portals[0] if terminal else None
        link = PartOf(
            child_id=child_id,
            parent_id=feature_id,
            child_support=child,
            parent_support=support,
            mouth_id=mouth_id,
            mouth_support=mouth,
            opening_id=opening_id,
            portal_id=only.portal_id if only else None,
            side=only.side if only else None,
            position_nm=only.position_nm if only else None,
            normal=only.normal if only else None,
            core_witness_nm=tuple(core['witness_nm']),
            volume_interval_nm3=_bounds(room['volume_interval'], 'nm**3'),
            portal_area_interval_nm2=only.area_interval_nm2 if only else None,
            _interior_portals=() if terminal else portals,
        )
        if prior and (
            link != prior or topo.get_feature_spatial_support(child_id) != child
        ):
            raise ValueError('Existing chamber evidence disagrees with the chain.')
        relations.append(link)
    if existing.keys() - seen:
        raise ValueError('An existing chamber falls outside the certified chain.')
    return relations

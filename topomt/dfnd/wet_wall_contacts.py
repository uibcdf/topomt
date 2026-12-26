"""Certify a positive-area subset of an incident wet–dry shore."""

import json
from fractions import Fraction
from itertools import pairwise

from topomt.topography._face_contacts import FeatureLocalBeaches
from topomt.topography.relations import WetWallContact
from topomt.topography.spatial_support import SpatialSupport

from .core.probe_regions import cross, dot, sub
from .data import DFNDData
from .identity import _digest


def _disk_radius_squared(polygon, point, center, probe):
    sides = tuple(pairwise((*polygon, polygon[0])))
    normal = cross(sub(polygon[1], polygon[0]), sub(polygon[2], polygon[0]))
    if not any(normal) or dot(normal, sub(point, polygon[0])):
        raise ValueError('The shore witness is off its support plane')
    signed = [dot(normal, cross(sub(b, a), sub(point, a))) for a, b in sides]
    if not (min(signed) > 0 or max(signed) < 0):
        raise ValueError('The shore witness must be strictly inside its polygon')
    distances = []
    for a, b in sides:
        edge = sub(b, a)
        perpendicular = cross(edge, sub(point, a))
        distances.append(dot(perpendicular, perpendicular) / dot(edge, edge))

    offset = sub(point, center)
    margin = probe**2 - dot(offset, offset)
    if margin <= 0:
        raise ValueError('The shore witness must lie strictly inside the probe')
    # The distance to the sphere is at least (r² - |q-x|²)/(2r).
    return min(min(distances) / 4, (margin / (2 * probe)) ** 2)


def _wet_wall_contact(
    data: DFNDData,
    feature_support: SpatialSupport,
    report: FeatureLocalBeaches,
    piece_id: int,
    region_id: int,
) -> WetWallContact:
    context = feature_support.context
    source = data.input_context
    if (
        source is None
        or context.source_id != source.source_id
        or context.geometry_key != report['mesh_key']
        or context.result_key != report['result_key']
        or context.structure_index != report['structure_index']
        or context.probe_radius_nm != report['probe_radius_nm']
        or feature_support.key != report['component_key']
    ):
        raise ValueError('The shore and wet feature must share a captured query')
    shore = report['shores'][piece_id]
    reach = shore['regions'][region_id]
    if reach['status'] != 'reached':
        raise ValueError(f'Local probe-body reach is {reach["status"]}')

    dry_id = shore['dry_tetrahedron_id']
    bank_keys = [
        bank.component_key
        for bank in data.dfn.components.dry
        if dry_id in bank.node_indices
    ]
    if len(bank_keys) != 1 or not bank_keys[0]:
        raise ValueError('The incident dry carrier needs one captured dry bank')
    polygon = tuple(tuple(map(Fraction, p)) for p in shore['polygon_nm'])
    x, q, y = (
        tuple(map(Fraction, reach[key]))
        for key in ('center_nm', 'beach_nm', 'past_beach_nm')
    )
    radius_squared = _disk_radius_squared(
        polygon, q, x, Fraction(context.probe_radius_nm)
    )
    key = _digest(
        'shore-disk',
        (
            context.result_key,
            piece_id,
            region_id,
            tuple(map(str, q)),
            str(radius_squared),
        ),
    )
    return WetWallContact(
        feature_id=report['feature_id'],
        feature_support=feature_support,
        support=SpatialSupport('dfnd', context, 'reachable_shore_disk', key),
        piece_id=piece_id,
        region_id=region_id,
        wet_tetrahedron_id=shore['wet_tetrahedron_id'],
        dry_tetrahedron_id=dry_id,
        dry_component_key=bank_keys[0],
        wet_atom_indices=tuple(shore['wet_atom_indices']),
        dry_atom_indices=tuple(shore['dry_atom_indices']),
        shore_polygon_nm=polygon,
        probe_center_nm=x,
        shore_point_nm=q,
        past_beach_nm=y,
        radius_squared_nm2=radius_squared,
        source_attribution_json=json.dumps(
            report['source_attribution'], sort_keys=True
        ),
        attribution_json=json.dumps(report['scientific_attribution'], sort_keys=True),
    )

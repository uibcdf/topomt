"""Resolve a side branch on a verified straight two-mouth corridor."""

from fractions import Fraction as F

from topomt import pyunitwizard as puw

from ._anchor import locate_anchor
from ._channel_geometry import ray, unit, witness
from ._channel_roles import side_piece
from .core.probe_regions import cross, dot, sub
from .feature_junction_evaluation import _ChannelCuts, _parts_volume


def _straight_axis(geometry, approaches):
    if any(row['status'] != 'checked' for row in approaches.values()):
        return dict(status='unresolved_approach')
    left, right = (row['points'] for row in approaches.values())
    a, b = left[-1], right[-1]
    chord = sub(b, a)
    u, v = sub(a, left[-2]), sub(b, right[-2])
    if not any(chord) or any(cross(chord, u)) or any(cross(chord, v)):
        return dict(status='unresolved_main_axis')
    if dot(chord, u) <= 0 or dot(chord, v) >= 0:
        return dict(status='unresolved_main_axis')
    if not geometry.path_is_clear((a, b)):
        return dict(status='obstructed_main_axis')
    return dict(status='straight', origin=ray(a, chord, F(1, 2)), ends=(a, b))


def _lateral_direction(geometry, axis, points):
    origin = axis['origin']
    a, b = axis['ends']
    chord = sub(b, a)
    normals = {unit(n) for n, _ in geometry.sections.hull_planes if dot(n, chord) == 0}
    if not normals:
        return dict(status='unresolved_lateral_direction')
    reaches = {n: [(dot(sub(p, origin), n), p) for p in points] for n in normals}
    maximum = max(x for profile in reaches.values() for x, _ in profile)
    if maximum < 2 * geometry.probe:
        return dict(status='no_side_excursion', excursion_nm=str(maximum))
    choices = [
        n for n, profile in reaches.items() if any(d == maximum for d, _ in profile)
    ]
    if len(choices) != 1:
        return dict(status='unresolved_lateral_direction', excursion_nm=str(maximum))
    (normal,) = choices
    return dict(
        status='supported',
        normal=normal,
        maximum=maximum,
        witnesses=sorted({p for d, p in reaches[normal] if d == maximum}),
    )


def _gate_patches(data, component, geometry, station, normal, ends):
    if not geometry.interior(station):
        return dict(status='section_outside_hull')
    support, areas, moments = geometry.section(station, normal)
    a, b = ends
    direction = sub(b, a)
    gates = []
    for piece, area in areas.items():
        position = [F(x, geometry.atlas.scale) for x in piece]
        hit = locate_anchor(data, puw.quantity(position, 'nm'))
        if hit['component_id'] != component['id']:
            continue
        center = geometry.patch_center(
            support, piece, station, normal, area, moments[piece]
        )
        if center is None:
            return dict(status='unverified_aperture_center')
        z = dot(sub(center, a), direction) / dot(direction, direction)
        root = ray(a, direction, z)
        if not 0 < z < 1 or not geometry.path_is_clear((root, center)):
            return dict(status='unverified_root_segment')
        gates.append(dict(center=center, root=root, area=area))
    if not gates:
        return dict(status='no_channel_patch')
    return dict(
        status='measured',
        gates=gates,
        area=tuple(map(sum, zip(*(row['area'] for row in gates), strict=True))),
    )


def two_mouths(data, graph, component, geometry, approaches, include_volumes):
    """Find a distal space bounded by one or more apertures off a through route."""
    axis = _straight_axis(geometry, approaches)
    evidence = dict(
        approaches={i: row['status'] for i, row in approaches.items()},
        axis_status=axis['status'],
    )
    if axis['status'] != 'straight':
        return dict(status='unresolved', reason=axis['status'], evidence=evidence)
    evidence['main_axis_nm'] = [list(map(str, p)) for p in axis['ends']]
    points = [witness(graph['nodes'][i]) for i in component['region_ids']]
    lateral = _lateral_direction(geometry, axis, points)
    if lateral['status'] != 'supported':
        return dict(
            status='unresolved',
            reason=lateral['status'],
            evidence=evidence | {k: v for k, v in lateral.items() if k != 'status'},
        )
    evidence['excursion_nm'] = str(lateral['maximum'])
    evidence['lateral_normal'] = list(map(str, lateral['normal']))
    choices, scans = {}, {}
    normal = lateral['normal']
    offset = F(1)
    while offset * geometry.probe <= lateral['maximum'] / 2:
        name = f'{offset}r'
        station = ray(axis['origin'], normal, offset * geometry.probe)
        scans[name] = row = _gate_patches(
            data, component, geometry, station, normal, axis['ends']
        )
        if row['status'] == 'measured':
            if len(row['gates']) in (1, 2):
                choices[name] = [(gate['center'], normal) for gate in row['gates']]
            else:
                row['status'] = 'unsupported_attachment_count'
        offset += F(1, 2)
    evidence['scans'] = {name: row['status'] for name, row in scans.items()}
    if not choices:
        return dict(
            status='unresolved', reason='unresolved_sections', evidence=evidence
        )
    cuts = _ChannelCuts(geometry.sections, data, graph, component, choices)
    distal = {
        f'distal-{i}': cuts.incident(p) for i, p in enumerate(lateral['witnesses'])
    }
    decisions = {
        name: side_piece(
            cuts.partition(name, distal),
            cuts.portals,
            component['opening_ids'],
            list(distal),
        )
        for name in choices
    }
    evidence['alternatives'] = decisions
    accepted = {
        name: row for name, row in decisions.items() if row['status'] == 'admitted'
    }
    if not accepted:
        return dict(
            status='unresolved',
            reason='no_verified_side_arm',
            evidence=evidence,
            overlay=cuts.overlay(),
        )
    upper = min(scans[name]['area'][1] for name in accepted)
    chosen = [name for name in accepted if scans[name]['area'][0] <= upper]
    evidence['selected_alternatives'] = chosen
    measured = cuts.measured() if include_volumes else None
    motifs = []
    for name, row in accepted.items():
        gates = scans[name]['gates']
        row['roots'] = [
            dict(
                root_nm=list(map(str, gate['root'])),
                section_nm=list(map(str, gate['center'])),
                area_interval_nm2=list(map(str, gate['area'])),
            )
            for gate in gates
        ]
        row['area_interval_nm2'] = list(map(str, scans[name]['area']))
        if measured is not None:
            row['volume_interval'] = _parts_volume(row['side_parts'], measured)
        if name in chosen:
            motifs.append(
                dict(
                    kind='blind_arm' if len(gates) == 1 else 'returning_arm',
                    proposal=name,
                    roots=row['roots'],
                    part_ids=row['side_parts'],
                    volume_interval=row.get('volume_interval'),
                )
            )
    return dict(
        status='supported',
        reason=None,
        strategy='side_arm_sections',
        motifs=motifs,
        evidence=evidence,
        overlay=cuts.overlay(),
    )

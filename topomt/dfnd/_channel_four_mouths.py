"""Resolve a four-way crossing or two forks with a straight connector."""

from fractions import Fraction as F

from ._channel_approaches import fit_approaches, wall_stations
from ._channel_geometry import ray, squared, unit
from ._channel_roles import assign_partition
from ._junction_extent import extent
from .core.probe_regions import sub
from .feature_junction_evaluation import _ChannelCuts, _parts_volume


def _stations(geometry, fits, bridge, offset):
    sections = []
    for fit in fits:
        if not (cuts := wall_stations(fit, offset)):
            return None
        sections.extend(cuts)
    if bridge:
        a, b = (fit['center'] for fit in fits)
        if squared(a, b) <= (2 * offset) ** 2:
            return None
        for p, q in ((a, b), (b, a)):
            direction = sub(q, p)
            sections.append((ray(p, unit(direction), offset), direction))
    return sections


def four_mouths(
    data, graph, component, geometry, approaches, adjacency, terminals, include_volumes
):
    """Verify the arm incidence and physical role of every clipped piece."""
    prediction = extent(adjacency, terminals)
    band = prediction['initial']
    if band is None:
        return dict(status='unresolved', reason='unresolved_graph')
    evidence = dict(
        first_width=prediction['first_width'],
        degrees=band['degrees'],
        terminal_arms=band['terminal_arms'],
        connectors=band['internal_corridors'],
        broader_degrees={
            row['extra_hops']: row['degrees']
            for row in prediction['widths']
            if row['valid'] and row['extra_hops'] > prediction['first_width']
        },
    )
    bridge = band['internal_corridors'] == [[0, 1]] and band['degrees'] == [3, 3]
    if not bridge and band['degrees'] != [4]:
        return dict(
            status='unresolved', reason='unsupported_graph_topology', evidence=evidence
        )
    if any(row['status'] != 'checked' for row in approaches.values()):
        evidence['approaches'] = {i: row['status'] for i, row in approaches.items()}
        return dict(
            status='unresolved', reason='unresolved_approach', evidence=evidence
        )
    fits = [
        fit_approaches(
            geometry, data, component, {i: approaches[i]['points'] for i in ids}, 2
        )
        for ids in band['terminal_arms']
    ]
    if any(
        fit['status'] != 'localized' or not set(fit['region_ids']).intersection(zone)
        for fit, zone in zip(fits, band['zones'], strict=True)
    ):
        evidence['fits'] = [fit['status'] for fit in fits]
        return dict(
            status='unresolved', reason='unresolved_local_fit', evidence=evidence
        )
    anchors = {f'j{i}': fit['center'] for i, fit in enumerate(fits)}
    if bridge:
        a, b = anchors['j0'], anchors['j1']
        if not geometry.path_is_clear((a, b)):
            return dict(
                status='unresolved',
                reason='obstructed_connector_chord',
                evidence=evidence,
            )
        anchors['bridge'] = ray(a, sub(b, a), F(1, 2))
    choices = {
        f'{multiple}r': sections
        for multiple in (F(i, 4) for i in range(4, 9))
        if (sections := _stations(geometry, fits, bridge, multiple * geometry.probe))
    }
    if not choices:
        return dict(
            status='unresolved', reason='no_candidate_sections', evidence=evidence
        )
    cuts = _ChannelCuts(geometry.sections, data, graph, component, choices)
    incident = {name: cuts.incident(p) for name, p in anchors.items()}
    decisions = {
        name: assign_partition(
            cuts.partition(name, incident),
            cuts.portals,
            band['terminal_arms'],
            'bridge' if bridge else None,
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
            reason='no_incidence_preserving_extent',
            evidence=evidence,
            overlay=cuts.overlay(),
        )
    first = next(iter(accepted))
    evidence['selected_alternative'] = first
    measured = cuts.measured() if include_volumes else None
    if measured is not None:
        for row in accepted.values():
            row['volume_intervals'] = {
                role: _parts_volume(ids, measured) for role, ids in row['roles'].items()
            }
    motifs = []
    for i, fit in enumerate(fits):
        role = f'j{i}'
        motifs.append(
            dict(
                kind='junction',
                role=role,
                degree=band['degrees'][i],
                part_ids=accepted[first]['roles'][role],
                center_nm=list(map(str, fit['center'])),
                center_region_ids=fit['region_ids'],
                routes_nm={
                    j: [list(map(str, p)) for p in path]
                    for j, path in fit['routes'].items()
                },
                opening_ids=band['terminal_arms'][i],
            )
        )
    if bridge:
        motifs.append(
            dict(
                kind='connector',
                role='bridge',
                junction_roles=['j0', 'j1'],
                part_ids=accepted[first]['roles']['bridge'],
                route_nm=[list(map(str, anchors[k])) for k in ('j0', 'j1')],
            )
        )
    return dict(
        status='supported',
        reason=None,
        strategy='wall_and_graph',
        evidence=evidence,
        motifs=motifs,
        overlay=cuts.overlay(),
    )

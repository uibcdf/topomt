"""Infer spatial motifs on a captured strict parent Channel."""

from topomt import pyunitwizard as puw
from topomt._ackredit import attributed

from ._anchor import locate_anchor
from ._channel_approaches import approach_openings, fit_approaches, wall_stations
from ._channel_four_mouths import four_mouths
from ._channel_geometry import ChannelGeometry
from ._channel_side_arms import two_mouths
from ._channel_turns import TURN_CUTS_NM, turning_fits, turning_stations
from ._component_graph import _incidence
from .face_contacts import _checked_graph
from .feature_depth import _openings, _parent
from .feature_junction_evaluation import _ChannelCuts, _extent_summary
from .identity import _digest


def _readable_fit(fit):
    return dict(
        center_nm=list(map(str, fit['center'])),
        routes_nm={
            i: [list(map(str, p)) for p in path] for i, path in fit['routes'].items()
        },
    )


def _three_mouth_result(
    data, graph, component, geometry, fits, choices, priorities, include_volumes
):
    if not choices:
        return None
    cuts = _ChannelCuts(geometry.sections, data, graph, component, choices)
    results = {}
    for name, fit in fits.items():
        if 'center' not in fit:
            continue
        accepted = cuts.fan(fit['center'])
        if any(row['status'] == 'admitted' for row in accepted.values()):
            results[name] = accepted
    for priority in priorities:
        names = [name for name in results if name.split('-')[0] == priority]
        if not names:
            continue
        measured = cuts.measured() if include_volumes else {}
        motifs = []
        for name in names:
            fit = fits[name]
            hit = locate_anchor(data, puw.quantity(list(fit['center']), 'nm'))
            if hit['component_id'] != component['id'] or hit['hull'] != 'interior':
                raise ArithmeticError(
                    'Inferred center does not match the strict parent'
                )
            decisions = results[name]
            motifs.append(
                dict(
                    **_readable_fit(fit),
                    **_extent_summary(decisions, cuts.portals, measured),
                    proposal=name,
                    kind='junction',
                    center_region_ids=hit['region_ids'],
                    degree=3,
                    alternatives=decisions,
                )
            )
        return dict(
            status='supported', reason=None, motifs=motifs, overlay=cuts.overlay()
        )
    return None


def _three_mouths(data, graph, component, geometry, approaches, include_volumes):
    fits, proposed = {}, {}
    if all(row['status'] == 'checked' for row in approaches.values()):
        paths = {i: row['points'] for i, row in approaches.items()}
        for name, depth in (('shallow', 1), ('deep', 2)):
            fit = fits[name] = fit_approaches(geometry, data, component, paths, depth)
            if fit['status'] == 'localized':
                for offset in (1, 2):
                    if cut := wall_stations(fit, geometry.probe * offset):
                        proposed[f'{name}/{offset}r'] = cut
    wall = _three_mouth_result(
        data,
        graph,
        component,
        geometry,
        fits,
        proposed,
        ('deep', 'shallow'),
        include_volumes,
    )
    evidence = dict(
        approaches={i: row['status'] for i, row in approaches.items()},
        wall_fits={name: fit['status'] for name, fit in fits.items()},
    )
    if wall is not None:
        return dict(wall, strategy='wall', evidence=evidence)
    turns = turning_fits(geometry, graph, component)
    proposed = {
        f'{name}/{offset}': cut
        for name, fit in turns.items()
        for offset, distance in TURN_CUTS_NM.items()
        if (cut := turning_stations(fit, distance)) is not None
    }
    turning = _three_mouth_result(
        data, graph, component, geometry, turns, proposed, ('3', '6'), include_volumes
    )
    if turning is not None:
        return dict(turning, strategy='turning_routes', evidence=evidence)
    return dict(
        status='unresolved', reason='no_supported_junction_cuts', evidence=evidence
    )


def _channel_motifs(topo, feature, include_volumes):
    data = getattr(topo, 'dfnd', None)
    base = dict(
        feature_id=feature.feature_id,
        component_id=None,
        component_key=None,
        result_key=None,
        mesh_key=None,
        structure_index=None,
        probe_radius_nm=None,
        openings={},
        evidence={},
        motifs=[],
        strategy=None,
        overlay=None,
        source_attribution=None,
        scientific_attribution=None,
    )
    if data is None or not data.dfn.region_graph or feature.source != 'dfnd':
        return dict(base, status='unavailable', reason='requires_captured_strict_dfnd')
    if feature.feature_type != 'channel':
        return dict(base, status='unavailable', reason='requires_channel')
    return _captured_motifs(topo, feature, include_volumes, base)


@attributed('component_analysis')
def _captured_motifs(topo, feature, include_volumes, base):
    data = topo.dfnd
    graph, key = _checked_graph(data)
    _, component = _parent(data, feature)
    adjacency, _, terminals = _incidence(graph, component)
    network = data.network
    base.update(
        component_id=component['id'],
        component_key=component['component_key'],
        result_key=key,
        mesh_key=_digest('mesh', (network.substrate_key, network.tetra_atoms)),
        structure_index=getattr(data.input_context, 'structure_index', None),
        probe_radius_nm=data.dfn.query.probe_radius,
        openings=_openings(topo, feature, graph, component, terminals),
        source_attribution=data.attribution,
    )
    count = len(terminals)
    if count not in (2, 3, 4):
        return dict(base, status='unavailable', reason='unsupported_opening_count')
    geometry = ChannelGeometry(data)
    approaches = approach_openings(geometry, graph, component['opening_ids'])
    if count == 2:
        result = two_mouths(
            data, graph, component, geometry, approaches, include_volumes
        )
    elif count == 3:
        result = _three_mouths(
            data, graph, component, geometry, approaches, include_volumes
        )
    else:
        result = four_mouths(
            data,
            graph,
            component,
            geometry,
            approaches,
            adjacency,
            terminals,
            include_volumes,
        )
    return base | result

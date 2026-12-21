"""Return junction hypotheses with their captured DFND support and mouths."""

from collections import defaultdict

from topomt._ackredit import attributed

from ._component_graph import _incidence
from ._junction_extent import extent
from .face_contacts import _checked_graph
from .feature_depth import _openings, _parent
from .identity import _digest


def _fan_incidence(original, outcome, portals):
    """Locate every mouthless piece directly incident to all distinct arms."""
    if outcome['status'] == 'unavailable':
        return dict(status='unavailable', sections=outcome['unavailable_sections'])
    regions = [row['part_ids'] for row in outcome['pieces']]
    members = {part: i for i, group in enumerate(regions) for part in group}
    owners = defaultdict(list)
    for i, piece in enumerate(outcome['pieces']):
        for mouth in piece['opening_ids']:
            owners[mouth].append(i)
    grouped = [
        row['opening_ids'] for row in outcome['pieces'] if len(row['opening_ids']) > 1
    ]
    divided = sorted(oid for oid, pieces in owners.items() if len(pieces) > 1)
    if set(owners) != original or divided or grouped:
        return dict(
            status='merged_or_split_openings',
            grouped_openings=grouped,
            divided_openings=divided,
            missing_openings=sorted(original - owners.keys()),
            unexpected_openings=sorted(owners.keys() - original),
        )

    arms = {oid: indices[0] for oid, indices in sorted(owners.items())}
    other = set(range(len(regions))) - set(arms.values())
    adjacency = defaultdict(lambda: defaultdict(list))
    for pid in outcome['blocked_portals']:
        a, b = (members[part] for part in portals[pid]['part_ids'])
        if a != b:
            adjacency[a][b].append(pid)
            adjacency[b][a].append(pid)
    centers = {
        i: {o: adjacency[i][a] for o, a in arms.items()}
        for i in sorted(other)
        if set(arms.values()) <= adjacency[i].keys()
    }
    if not centers:
        return dict(
            status='no_direct_center',
            enclosed=[
                dict(
                    parts=regions[i],
                    adjacent_openings=[
                        mouth for mouth, arm in arms.items() if arm in adjacency[i]
                    ],
                )
                for i in sorted(other)
            ],
        )
    return dict(
        status='admitted' if len(centers) == 1 else 'multiple_centers',
        centers=[
            dict(parts=regions[i], separating_portals=separators)
            for i, separators in centers.items()
        ],
        arms={oid: regions[i] for oid, i in arms.items()},
        unassigned_pieces=[regions[i] for i in sorted(other - centers.keys())],
    )


def _topologies(cuts):
    topologies = {}
    for name, cut in cuts.items():
        groups = [tuple(arms) for arms in cut['terminal_arms']]
        branches = tuple(sorted(zip(groups, cut['degrees'], strict=True)))
        corridors = tuple(
            sorted(
                tuple(sorted((groups[i], groups[j])))
                for i, j in cut['internal_corridors']
            )
        )
        key = branches, corridors
        row = topologies.setdefault(
            key,
            dict(
                degrees=sorted(cut['degrees']),
                corridor_count=len(corridors),
                terminal_groups=[list(g) for g, _ in branches],
                corridors_between_groups=[[list(a), list(b)] for a, b in corridors],
                alternatives=[],
            ),
        )
        row['alternatives'].append(name)
    return list(topologies.values())


@attributed('component_analysis')
def _feature_junction_candidates(topo, feature):
    data = getattr(topo, 'dfnd', None)
    graph, key = _checked_graph(data)
    _, component = _parent(data, feature)
    adjacent, crossings, terminals = _incidence(graph, component)
    openings = _openings(topo, feature, graph, component, terminals)
    network = data.network
    result = dict(
        feature_id=feature.feature_id,
        component_id=component['id'],
        component_key=component['component_key'],
        result_key=key,
        mesh_key=_digest('mesh', (network.substrate_key, network.tetra_atoms)),
        structure_index=getattr(data.input_context, 'structure_index', None),
        probe_radius_nm=data.dfn.query.probe_radius,
        method='terminal_triple_hops',
        openings=openings,
        regions={},
        crossings=[],
        topologies=[],
        topology_status=None,
        inference=None,
        source_attribution=data.attribution,
    )
    if len(terminals) not in (3, 4):
        return dict(
            result, status='unavailable', reason='requires_three_or_four_openings'
        )
    prediction = extent(adjacent, terminals)
    cuts = {
        f'width_{row["extra_hops"]}': row
        for row in prediction['widths']
        if row['valid']
    } | prediction['thinned']
    topologies = _topologies(cuts)
    regions = {}
    for rid in adjacent:
        node = graph['nodes'][rid]
        regions[rid] = dict(
            tetrahedron_id=node['tetrahedron_id'],
            support_key=node['support_key'],
            atom_indices=list(graph['cells'][node['tetrahedron_id']]['atom_indices']),
            witness_nm=list(node['witness_nm']),
        )
    if not topologies:
        topology = None
    else:
        topology = 'consistent' if len(topologies) == 1 else 'ambiguous'
    return dict(
        result,
        status='candidates' if topologies else 'unresolved',
        reason=None if topologies else 'no_incidence_preserving_cut',
        topology_status=topology,
        topologies=topologies,
        inference=prediction,
        regions=regions,
        crossings=list(crossings.values()),
    )

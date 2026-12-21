"""Read core plateaus and joining passes of a captured parent depth tree."""

from copy import deepcopy

from topomt._ackredit import attributed

from ._component_graph import _incidence, bottom_up
from .face_contacts import _checked_graph
from .feature_depth import _openings, _parent
from .identity import _digest


def _depth_motifs(tree, edges, depth_cut_hops):
    if tree['status'] == 'enclosed':
        return [], [], None

    cores: dict[int, dict] = {}
    saddles = []
    cut = None if depth_cut_hops is None else dict(depth_hops=depth_cut_hops, groups=[])
    previous = {}
    for level in tree['levels']:
        depth = level['depth']
        groups = level['groups']
        if cut is not None and depth == depth_cut_hops:
            cut['groups'] = [
                dict(region_ids=list(g['region_ids']), core_ids=list(g['peaks']))
                for g in groups
            ]
        for group in groups:
            if group['event'] == 'birth':
                core_id = group['id']
                cores[core_id] = dict(
                    core_id=core_id,
                    depth_hops=depth,
                    plateau_region_ids=list(group['region_ids']),
                    first_join_depth_hops=None,
                )
            elif group['event'] == 'merge':
                for peak in group['peaks']:
                    if cores[peak]['first_join_depth_hops'] is None:
                        cores[peak]['first_join_depth_hops'] = depth
                saddles.append(
                    dict(
                        depth_hops=depth,
                        joining_core_groups=[
                            list(previous[i]) for i in group['higher_group_ids']
                        ],
                        passes=[
                            _pass(plateau, previous, edges)
                            for plateau in group['plateaus']
                            if len(plateau['contacts']) > 1
                        ],
                    )
                )
        previous = {g['id']: g['peaks'] for g in groups}
    return list(cores.values()), saddles, cut


def _pass(plateau, previous, edges):
    contacts = []
    for group, transitions in plateau['contacts'].items():
        crossings = []
        for low, high in transitions:
            edge = edges[tuple(sorted((low, high)))]
            crossings.append(
                dict(
                    region_ids=[low, high],
                    patch_ids=list(edge['patch_ids']),
                    seam_ids=list(edge['seam_ids']),
                )
            )
        contacts.append(dict(core_ids=list(previous[group]), crossings=crossings))
    contacts.sort(key=lambda row: row['core_ids'])
    return dict(region_ids=list(plateau['region_ids']), contacts=contacts)


@attributed('component_analysis')
def _feature_depth_motifs(topo, feature, depth_cut_hops):
    data = getattr(topo, 'dfnd', None)
    graph, key = _checked_graph(data)
    _, component = _parent(data, feature)
    adjacency, edges, boundary = _incidence(graph, component)
    openings = _openings(topo, feature, graph, component, boundary)
    tree = bottom_up(adjacency, set().union(*boundary.values()))
    cores, saddles, cut = _depth_motifs(tree, edges, depth_cut_hops)

    carriers = {c['tetrahedron_id']: c['atom_indices'] for c in graph['cells']}
    depths = tree['depths'] or {}
    regions = {}
    for rid in component['region_ids']:
        node = graph['nodes'][rid]
        carrier = node['tetrahedron_id']
        regions[rid] = dict(
            tetrahedron_id=carrier,
            atom_indices=list(carriers[carrier]),
            witness_nm=list(node['witness_nm']),
            depth_hops=depths.get(rid),
        )
    network = data.network
    return dict(
        feature_id=feature.feature_id,
        feature_type=feature.feature_type,
        component_id=component['id'],
        component_key=component['component_key'],
        result_key=key,
        mesh_key=_digest('mesh', (network.substrate_key, network.tetra_atoms)),
        structure_index=getattr(data.input_context, 'structure_index', None),
        length_unit='nm',
        probe_radius_nm=data.dfn.query.probe_radius,
        distance_unit='interior_crossings',
        method='nearest_opening_bottom_up',
        status=tree['status'],
        openings=openings,
        regions=regions,
        cores=cores,
        saddles=saddles,
        cut=cut,
        source_attribution=deepcopy(data.attribution),
    )
